"""Genome-wide placement of single reads (discordant mates, clip mates, their anchors) on hs1.

minimap2 short-read index (`prepared/hs1.sr.mmi`, built by `python -m insertion_review build-mmi`), used
in-process through mappy. It is loaded once in a background thread (several GB of RAM); `map_read` waits
for that load and returns None when there is no index.

Uniqueness: minimap2's MAPQ (>= UNIQUE_MAPQ = unique) plus the secondary alignments it reports
(best_n); a secondary whose matching bases reach ALT_FRAC of the primary's is an equally good placement.
"""
from __future__ import annotations

import subprocess
import os
import threading
import time
from pathlib import Path

from . import config

UNIQUE_MAPQ = 20
ALT_FRAC = 0.95          # secondary mlen >= 95% of the primary's = an equally good placement
MIN_QCOV = 0.5           # aligned fraction below this = "partial" (chimeric / mostly unplaced)
SITE_BP = 1000           # a hit within this distance of the insertion site counts as "at site"
CLUSTER_BP = 2000        # unique distal hits closer than this are one cluster

_aligner = None
_state = "idle"          # idle | loading | ready | missing | error
_error = None
_ready = threading.Event()
_lock = threading.Lock()


def mmi_path(cfg=config.DEFAULT) -> Path:
    return cfg.prepared_dir / "hs1.sr.mmi"


def start_loading(cfg=config.DEFAULT) -> None:
    """Load the index in a daemon thread (idempotent)."""
    global _state
    with _lock:
        if _state != "idle":
            return
        if os.environ.get("IR_GENOME_MAP", "1") == "0":      # e.g. a second (test) server next to the main one
            _state = "missing"
            _ready.set()
            print("genome mapping off: IR_GENOME_MAP=0", flush=True)
            return
        if not mmi_path(cfg).exists():
            _state = "missing"
            _ready.set()
            print(f"genome mapping off: no {mmi_path(cfg)} (python -m insertion_review build-mmi)", flush=True)
            return
        _state = "loading"
    threading.Thread(target=_load, args=(cfg,), daemon=True, name="mmi-load").start()


def _load(cfg):
    global _aligner, _state, _error
    t = time.time()
    try:
        import mappy
        a = mappy.Aligner(str(mmi_path(cfg)), preset="sr", best_n=20)
        if not a:
            raise RuntimeError("mappy could not open the index")
        _aligner, _state = a, "ready"
        print(f"genome mapping: hs1 minimap2 index loaded in {time.time() - t:.0f}s", flush=True)
    except Exception as e:  # noqa: BLE001 - reported in the locus JSON
        _state, _error = "error", f"{type(e).__name__}: {e}"
        print(f"genome mapping off: {_error}", flush=True)
    finally:
        _ready.set()


def status() -> dict:
    return {"state": _state, "error": _error}


def available(timeout=600) -> bool:
    """True once the index is loaded; waits for a load in progress (a locus built meanwhile would be
    cached without its mappings)."""
    if _state == "idle":
        return False
    _ready.wait(timeout)
    return _state == "ready"


def map_read(seq: str, site=None) -> dict | None:
    """Placement of one hs1-site-forward read. site = (contig, pos) of the insertion on hs1 or None.

    {"status": "unique"|"multi"|"partial"|"unmapped", "contig","start","end","strand","mapq","nm",
     "q_start","q_end","qlen","identity","n_equal": equally good placements incl. the primary,
     "alts": [{"contig","start","end","strand"}] (<= 5), "at_site": bool, "site_dist": int|None}
    None = no index."""
    if _aligner is None or not seq:
        return None
    hits = list(_aligner.map(seq))
    qlen = len(seq)
    if not hits:
        return {"status": "unmapped", "qlen": qlen, "n_equal": 0}
    prim = next((x for x in hits if x.is_primary), hits[0])
    eq = [x for x in hits if x is not prim and x.mlen >= ALT_FRAC * prim.mlen]
    qcov = (prim.q_en - prim.q_st) / qlen if qlen else 0
    st = "partial" if qcov < MIN_QCOV else "unique" if prim.mapq >= UNIQUE_MAPQ and not eq else "multi"
    d = {"status": st, "contig": prim.ctg, "start": prim.r_st, "end": prim.r_en,
         "strand": "+" if prim.strand > 0 else "-", "mapq": prim.mapq, "nm": prim.NM,
         "q_start": prim.q_st, "q_end": prim.q_en, "qlen": qlen,
         "identity": round(prim.mlen / prim.blen, 4) if prim.blen else None,
         "n_equal": 1 + len(eq),
         "alts": [{"contig": x.ctg, "start": x.r_st, "end": x.r_en, "strand": "+" if x.strand > 0 else "-"}
                  for x in eq[:5]]}
    d["at_site"], d["site_dist"] = False, None
    if site and site[0] == prim.ctg and site[1] is not None:
        dist = 0 if prim.r_st <= site[1] < prim.r_en else min(abs(prim.r_st - site[1]), abs(prim.r_en - site[1]))
        d["site_dist"], d["at_site"] = dist, dist <= SITE_BP
    return d


def clusters(rows, key="mate_map") -> list[dict]:
    """Unique placements AWAY from the site, clustered by position: where the mates point to.
    [{"contig","start","end","n","strands":{"+":n,"-":n},"sides":{"R":n,"L":n},"samples":n}] largest first."""
    pts = sorted(((r[key], r) for r in rows if (r.get(key) or {}).get("status") == "unique"
                  and not r[key].get("at_site")), key=lambda x: (x[0]["contig"], x[0]["start"]))
    out = []
    for m, r in pts:
        c = out[-1] if out else None
        if c and c["contig"] == m["contig"] and m["start"] - c["end"] <= CLUSTER_BP:
            c["end"] = max(c["end"], m["end"])
        else:
            c = {"contig": m["contig"], "start": m["start"], "end": m["end"], "n": 0,
                 "strands": {}, "sides": {}, "_samples": set()}
            out.append(c)
        c["n"] += 1
        c["strands"][m["strand"]] = c["strands"].get(m["strand"], 0) + 1
        c["sides"][r["side"]] = c["sides"].get(r["side"], 0) + 1
        c["_samples"].add(r.get("sample"))
    for c in out:
        c["samples"] = len(c.pop("_samples"))
    return sorted(out, key=lambda c: -c["n"])


def build_mmi(cfg=config.DEFAULT, threads=8) -> Path:
    """hs1.2bit -> FASTA (temporary) -> minimap2 -x sr index in cfg.prepared_dir."""
    import py2bit
    out = mmi_path(cfg)
    fa = cfg.prepared_dir / "hs1.tmp.fa"
    tb = py2bit.open(str(cfg.hs1_2bit))
    with open(fa, "w") as fh:
        for c, n in tb.chroms().items():
            fh.write(f">{c}\n")
            for i in range(0, n, 10_000_000):
                s = tb.sequence(c, i, min(n, i + 10_000_000))
                fh.writelines(s[j:j + 80] + "\n" for j in range(0, len(s), 80))
    try:
        subprocess.run(["minimap2", "-t", str(threads), "-x", "sr", "-d", str(out), str(fa)], check=True)
    finally:
        fa.unlink(missing_ok=True)
    return out
