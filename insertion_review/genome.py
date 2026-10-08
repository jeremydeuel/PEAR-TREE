"""hs1 genome access, liftover, and tabix-backed RepeatMasker / transcript queries."""
import gzip
import json
import os
import re
import subprocess
import tempfile
import threading
import time
from pathlib import Path

import py2bit
import pysam
from pyliftover import LiftOver

from . import config

RMSK_NAME = "hs1.rmsk.bed.gz"
TX_NAME = "hs1.transcripts.bed.gz"
_ATTR = re.compile(r'(\w+) "([^"]*)"')
_LO_CACHE = {}
_LO_LOCK = threading.Lock()


def _paths(cfg):
    d = Path(cfg.prepared_dir)
    return d / RMSK_NAME, d / TX_NAME


def _fresh(out, inputs):
    out = Path(out)
    if not (out.exists() and Path(str(out) + ".tbi").exists()):
        return False
    return all(out.stat().st_mtime >= Path(i).stat().st_mtime for i in inputs)


def _sort_and_index(tmp_path, out_path):
    """Sort a plain BED-like file, then bgzip + tabix it to out_path."""
    sorted_path = str(tmp_path) + ".sorted"
    env = dict(os.environ, LC_ALL="C")
    subprocess.run(["sort", "-t", "\t", "-k1,1", "-k2,2n", "-k3,3n", "-o", sorted_path, str(tmp_path)],
                   check=True, env=env)
    os.unlink(tmp_path)
    out_path = Path(out_path)
    for p in (out_path, Path(str(out_path) + ".tbi")):
        if p.exists():
            p.unlink()
    # tabix_index bgzips in place (appends .gz) when given a non-.gz file
    plain = str(out_path)[:-3]
    os.replace(sorted_path, plain)
    pysam.tabix_index(plain, preset="bed", force=True, keep_original=False)


def _prep_rmsk(cfg):
    out, _ = _paths(cfg)
    tmp = tempfile.NamedTemporaryFile("w", dir=cfg.prepared_dir, suffix=".rmsk.tmp", delete=False)
    n = 0
    with gzip.open(cfg.rmsk_out, "rt") as fh, tmp as w:
        for line in fh:
            t = line.split()
            if len(t) < 15 or not t[0].isdigit():
                continue  # header lines / blanks
            div = float(t[1])
            chrom, qs, qe = t[4], int(t[5]) - 1, int(t[6])
            strand = "-" if t[8] == "C" else "+"
            name = t[9]
            cf = t[10]
            cls, _, fam = cf.partition("/")
            a, b, c = (int(x.strip("()")) for x in t[11:14])
            if strand == "+":   # begin end (left)
                rs, re_, rl = a, b, c
            else:               # (left) end begin
                rl, re_, rs = a, b, c
            w.write("\t".join(map(str, [chrom, qs, qe, strand, name, cls, fam, div, rs, re_, rl, t[14]])) + "\n")
            n += 1
    _sort_and_index(tmp.name, out)
    return n


def _prep_transcripts(cfg):
    _, out = _paths(cfg)
    tx = {}
    with gzip.open(cfg.gtf, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("exon", "CDS", "transcript"):
                continue
            attrs = dict(_ATTR.findall(f[8]))
            tid = attrs.get("transcript_id")
            if not tid:
                continue
            r = tx.setdefault(tid, {"chrom": f[0], "strand": f[6], "gene": "", "exons": [], "cds": []})
            r["gene"] = attrs.get("gene_name") or attrs.get("gene_id") or r["gene"]
            s, e = int(f[3]) - 1, int(f[4])
            if f[2] == "exon":
                r["exons"].append([s, e])
            elif f[2] == "CDS":
                r["cds"].append([s, e])
            else:
                r.setdefault("tstart", s); r["tend"] = e
    biot = {"NM": "mRNA", "NR": "ncRNA", "XM": "predicted_mRNA", "XR": "predicted_ncRNA"}
    tmp = tempfile.NamedTemporaryFile("w", dir=cfg.prepared_dir, suffix=".tx.tmp", delete=False)
    n = 0
    with tmp as w:
        for tid, r in tx.items():
            if not r["exons"]:
                continue
            ex = sorted(r["exons"])
            start = min(e[0] for e in ex); end = max(e[1] for e in ex)
            cds = [min(c[0] for c in r["cds"]), max(c[1] for c in r["cds"])] if r["cds"] else None
            b = biot.get(tid[:2], "unknown")
            w.write("\t".join([r["chrom"], str(start), str(end), tid, r["gene"], r["strand"], b,
                               json.dumps({"exons": ex, "cds": cds}, separators=(",", ":"))]) + "\n")
            n += 1
    _sort_and_index(tmp.name, out)
    return n


def prep_refs(cfg=config.DEFAULT, force=False):
    """bgzip+tabix the RepeatMasker table and a one-row-per-transcript table. Idempotent."""
    Path(cfg.prepared_dir).mkdir(parents=True, exist_ok=True)
    rpath, tpath = _paths(cfg)
    if force or not _fresh(rpath, [cfg.rmsk_out]):
        t = time.time(); n = _prep_rmsk(cfg)
        print(f"rmsk: {n} rows in {time.time() - t:.0f}s -> {rpath}", flush=True)
    else:
        print(f"rmsk: up to date ({rpath})", flush=True)
    if force or not _fresh(tpath, [cfg.gtf]):
        t = time.time(); n = _prep_transcripts(cfg)
        print(f"transcripts: {n} rows in {time.time() - t:.0f}s -> {tpath}", flush=True)
    else:
        print(f"transcripts: up to date ({tpath})", flush=True)


def _liftover(path):
    path = str(path)
    with _LO_LOCK:
        if path not in _LO_CACHE:
            _LO_CACHE[path] = LiftOver(path)
        return _LO_CACHE[path]


def _chr37(contig):
    c = str(contig)
    if c.startswith("chr"):
        return "chrM" if c in ("chrMT", "chrM") else c
    return "chrM" if c == "MT" else "chr" + c


class Genome:
    def __init__(self, cfg=config.DEFAULT):
        self.cfg = cfg
        self._tb = None
        self._lock = threading.Lock()
        self._rm = None
        self._tx = None
        self._lens = None

    # py2bit / tabix handles are not thread-safe: guard with a lock
    def _tbit(self):
        if self._tb is None:
            self._tb = py2bit.open(str(self.cfg.hs1_2bit))
        return self._tb

    def contig_length(self, contig):
        with self._lock:
            if self._lens is None:
                self._lens = self._tbit().chroms()
            return self._lens[contig]

    def fetch(self, contig, start, end):
        L = self.contig_length(contig)
        s, e = max(0, int(start)), min(L, int(end))
        if e <= s:
            return ""
        with self._lock:
            return self._tbit().sequence(contig, s, e).upper()

    def lift(self, contig, pos0, assembly):
        if assembly == "hs1":
            return {"contig": contig, "pos": int(pos0), "strand": "+"}
        if assembly not in self.cfg.chains:
            raise ValueError(f"unknown assembly {assembly!r}")
        c = _chr37(contig) if assembly == "GRCh37" else (contig if str(contig).startswith("chr") else "chr" + str(contig))
        res = _liftover(self.cfg.chains[assembly]).convert_coordinate(c, int(pos0))
        if not res:
            return None
        ch, pos, strand = res[0][:3]
        return {"contig": ch, "pos": int(pos), "strand": strand}

    def _lift_nudged(self, contig, pos, assembly):
        """Lift pos; if unmappable try +-1..50. Returns (lifted|None, offset_used)."""
        r = self.lift(contig, pos, assembly)
        if r:
            return r, 0
        for d in range(1, 51):
            for sgn in (1, -1):
                r = self.lift(contig, pos + sgn * d, assembly)
                if r:
                    # shift result back by the nudge in the direction of travel
                    shift = -sgn * d if r["strand"] == "+" else sgn * d
                    return dict(r, pos=r["pos"] + shift), sgn * d
        return None, 0

    def lift_interval(self, contig, start, end, assembly):
        """Lift the two breakpoints of a locus separately. start or end may be None (one-sided)."""
        out = {"ok": False, "contig": None, "start": None, "end": None, "strand": None, "note": ""}
        notes = []
        pts = {}
        for key, pos in (("start", start), ("end", end)):
            if pos is None:
                continue
            r, off = self._lift_nudged(contig, pos, assembly)
            if r is None:
                notes.append(f"{key} {contig}:{pos} not liftable to hs1")
                continue
            if off:
                notes.append(f"{key} lifted via {off:+d} bp nudge")
            pts[key] = r
        if not pts:
            out["note"] = "; ".join(notes)
            return out
        first = next(iter(pts.values()))
        out.update(contig=first["contig"], strand=first["strand"])
        out["start"] = pts["start"]["pos"] if "start" in pts else None
        out["end"] = pts["end"]["pos"] if "end" in pts else None
        if start is None:
            out["start"] = out["end"]
        if end is None:
            out["end"] = out["start"]
        if len(pts) < 2 and start is not None and end is not None:
            out["note"] = "; ".join(notes)
            return out  # one breakpoint failed: ok=False, views centre on the one that lifted
        if len(pts) == 2:
            a, b = pts["start"], pts["end"]
            if a["contig"] != b["contig"] or a["strand"] != b["strand"]:
                notes.append("breakpoints lift to different contigs/strands")
                out["note"] = "; ".join(notes)
                return out
            if abs(a["pos"] - b["pos"]) > abs(end - start) + 50:
                notes.append(f"lifted breakpoints {abs(a['pos'] - b['pos'])} bp apart (expected ~{abs(end - start)})")
                out["note"] = "; ".join(notes)
                return out
        out["ok"] = True
        out["note"] = "; ".join(notes)
        return out

    def _open(self, which):
        rpath, tpath = _paths(self.cfg)
        p = rpath if which == "rm" else tpath
        if not Path(str(p) + ".tbi").exists():
            raise FileNotFoundError(f"{p} missing: run `python -m insertion_review prep-refs`")
        return pysam.TabixFile(str(p))

    def _rows(self, which, contig, start, end):
        with self._lock:
            attr = "_rm" if which == "rm" else "_tx"
            if getattr(self, attr) is None:
                setattr(self, attr, self._open(which))
            tf = getattr(self, attr)
            if contig not in tf.contigs:
                return []
            return [l.split("\t") for l in tf.fetch(contig, max(0, int(start)), max(0, int(end)))]

    def rmsk(self, contig, start, end):
        out = []
        for f in self._rows("rm", contig, start, end):
            out.append({"start": int(f[1]), "end": int(f[2]), "strand": f[3], "name": f[4], "class": f[5],
                        "family": f[6], "div": float(f[7]), "rep_start": int(f[8]), "rep_end": int(f[9]),
                        "rep_left": int(f[10]), "id": f[11]})
        return out

    def transcripts(self, contig, start, end):
        out = []
        for f in self._rows("tx", contig, start, end):
            j = json.loads(f[7])
            out.append({"id": f[3], "gene": f[4], "strand": f[5], "start": int(f[1]), "end": int(f[2]),
                        "exons": j["exons"], "cds": j["cds"], "biotype": f[6]})
        return out
