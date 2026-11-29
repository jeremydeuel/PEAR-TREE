"""Patient results dir -> SQLite cache -> raw per-locus records (DISCOVERY orientation).

``Dataset(results_dir)`` opens (building on first use) ``<results_dir>/.review/<P>.sqlite``;
reviews live in a separate ``<P>.reviews.sqlite`` next to it that a re-prep never touches.

Reviewable set = the rows of ``<P>.annotated.csv.gz`` (file order = ``sort="order"``);
``get()`` works for every locus of ``<P>.combined.txt.gz``.

LEFT/RIGHT <-> :L/:R (verified on PD51635, GRCh38, all 63,939 combined loci)
---------------------------------------------------------------------------
The evidence/reads ``side`` names the clipped side of the read and is the SAME thing as the
combined record suffix:

* evidence ``LEFT`` == combined ``:L`` -- ``clip + ALIGNED``: lowercase insert first, then the
  DOWNSTREAM reference flank that starts at ``start``;
* evidence ``RIGHT`` == combined ``:R`` -- ``ALIGNED + clip``: UPSTREAM flank ending at ``end``,
  then the lowercase insert.

Check (``verify_sides()``, run in tests/test_data.py) on PD51635: of 86,096 evidence sides with a
reference flank, the first 30 flank bases agree with the same-named combined record in 86,086
(99.99 %; the 10 misses are poly-A homopolymer boundary shifts of a few bp at one-sided loci) and with
the opposite record in 3 (swapped hypothesis rejected). Every evidence consensus that has a clip has
the matching case pattern (82,901/82,901: LEFT lowercase-first, RIGHT uppercase-first); 3,195 are
all-uppercase (no clip, flank only) and are kept verbatim. One-sided loci with a token in
``end`` (``chrN:123-oneside_123``) carry only ``:L`` / ``LEFT``; a token in ``start`` only ``:R``.
In the dict returned by ``get()`` everything is keyed by ``"L"`` / ``"R"`` (LEFT->L, RIGHT->R).
Reads (``reads.fa.gz``) are allele-forward = discovery + strand.
"""
from __future__ import annotations

import fcntl
import gzip
import json
import math
import os
import re
import shutil
import sqlite3
import subprocess
import sys
import threading
import time
import zlib
from pathlib import Path

SCHEMA_VERSION = 5        # 5: the cache holds only the loci of <P>.somatic.xlsx
SIDE = {"LEFT": "L", "RIGHT": "R", "L": "L", "R": "R"}
ONE_SIDED_PREFIXES = ("polyA_", "disc_", "oneside_")
_TOKEN_RE = re.compile(r"^(polyA|disc|oneside)_(\d+)$")


# --------------------------------------------------------------------------- helpers

def parse_locus_id(locus_id: str) -> dict:
    """``chr5:75418-75446`` -> contig/start/end/gap/kind/one_sided_token (discovery coords).

    Contig may itself contain ':' (HLA alts) -> split on the LAST ':'. One-sided tokens replace a
    coordinate; the numeric position inside the token is used for that coordinate.
    kind: TSD (end>start), BLUNT (==), DELETION (end<start), ONE_SIDED (token)."""
    contig, coords = locus_id.rsplit(":", 1)
    a, b = coords.split("-", 1)
    token = None
    vals = []
    for x in (a, b):
        m = _TOKEN_RE.match(x)
        if m:
            token = x
            vals.append(int(m.group(2)))
        else:
            vals.append(int(x))
    start, end = vals
    if token is not None:
        kind, gap = "ONE_SIDED", None
        token_on = "start" if _TOKEN_RE.match(a) else "end"
    else:
        gap = end - start
        kind = "TSD" if gap > 0 else ("BLUNT" if gap == 0 else "DELETION")
        token_on = None
    return {"id": locus_id, "contig": contig, "start": start, "end": end, "gap": gap,
            "kind": kind, "one_sided_token": token, "token_on": token_on}


# Current discovery pairing bounds (rust/peartree-discovery: TSD_MAX = 40, max_target_site_deletion
# = 30). Older runs paired far wider (huge "TSDs" / target-site deletions); the pipeline no longer
# calls those, so the app never shows them: every listing, count, page and export skips them.
MAX_TSD = 40
MAX_DELETION = 30
_GAP_OK = f"(l.gap IS NULL OR l.gap BETWEEN {-MAX_DELETION} AND {MAX_TSD})"


def gap_ok(gap) -> bool:
    """True when a locus gap (end - start; None = one-sided) is one the current pipeline can call."""
    return gap is None or -MAX_DELETION <= gap <= MAX_TSD


def locus_ok(locus_id) -> bool:
    try:
        return gap_ok(parse_locus_id(locus_id)["gap"])
    except (ValueError, AttributeError):
        return True


def _num(v):
    """'' -> None, numeric strings -> int/float (finite only), else the string."""
    if v is None or v == "":
        return None
    try:
        return int(v)
    except ValueError:
        pass
    try:
        f = float(v)
        return f if math.isfinite(f) else v
    except ValueError:
        return v


def _open_text(path):
    """Stream a .gz as text lines, via pigz when present (2-3x faster on the 269 MB reads file)."""
    pigz = shutil.which("pigz")
    if pigz and str(path).endswith(".gz"):
        p = subprocess.Popen([pigz, "-dc", str(path)], stdout=subprocess.PIPE, bufsize=1 << 20)
        return p.stdout, p
    if str(path).endswith(".gz"):
        return gzip.open(path, "rb"), None
    return open(path, "rb"), None


def _split_case(seq: str, side: str):
    """combined/evidence record -> (insert lowercase part, flank uppercase part)."""
    if side == "R":                       # ALIGNED + clip
        i = len(seq)
        while i > 0 and seq[i - 1].islower():
            i -= 1
        return seq[i:], seq[:i]
    i = 0                                 # L: clip + ALIGNED
    while i < len(seq) and seq[i].islower():
        i += 1
    return seq[:i], seq[i:]


def _natkey(contig):
    c = contig[3:] if contig.startswith("chr") else contig
    if c.isdigit():
        return (0, int(c), "")
    return (1, {"X": 0, "Y": 1, "M": 2, "MT": 2}.get(c, 9), c)


def find_patient(results_dir: Path) -> str:
    hits = sorted(Path(results_dir).glob("*.combined.txt.gz"))
    if not hits:
        raise FileNotFoundError(f"no *.combined.txt.gz in {results_dir}")
    return hits[0].name[: -len(".combined.txt.gz")]


# --------------------------------------------------------------------------- prep

def _log(msg, t0):
    print(f"[prep {time.time() - t0:6.1f}s] {msg}", file=sys.stderr, flush=True)


def _sources(rd: Path, P: str) -> dict:
    return {
        "combined": rd / f"{P}.combined.txt.gz",
        "annotated": rd / f"{P}.annotated.csv.gz",
        "evidence": rd / f"{P}.insertions.evidence.tsv.gz",
        "reads": rd / f"{P}.insertions.reads.fa.gz",
        "farm_bam": rd / f"{P}.insertionsonly.bam",
        "full_bam": rd / f"{P}.bam",
        "genotypes": rd / f"{P}.genotypes.csv.gz",
        "joint": rd / f"{P}.joint.tsv",
        "somatic_xlsx": rd / f"{P}.somatic.xlsx",
    }


def _fingerprint(src: dict) -> str:
    fp = {"schema": SCHEMA_VERSION}
    for k, p in src.items():
        fp[k] = [p.stat().st_size, int(p.stat().st_mtime)] if p.exists() else None
    return json.dumps(fp, sort_keys=True)


SCHEMA = """
CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE loci (
  id TEXT PRIMARY KEY, ord INTEGER, pos_ord INTEGER, contig TEXT, start INTEGER, "end" INTEGER,
  gap INTEGER, kind TEXT, token TEXT,
  class TEXT, conclusion TEXT, element TEXT, tprt_call TEXT, tprt_score REAL, joint_best TEXT,
  n_carriers INTEGER,
  ann_json TEXT, rec_json TEXT, ev_json TEXT, farm_json TEXT, full_json TEXT,
  joint_json TEXT, geno_json TEXT);
CREATE TABLE reads (locus TEXT, blob BLOB);
"""


_RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _rc(x):
    return x.translate(_RC)[::-1]


def _bam_hits(path: Path, keep: set, recs: dict, which: str, t0=None) -> dict:
    """Primary hits per (locus, side) from insertionsonly.bam (which="clip") or <P>.bam ("full").

    <P>.fq.gz (the insertionsonly.bam input) has duplicate qnames (several clip pieces per side;
    14,699 of 107,848 on PD51635); we keep the record whose query equals the combined clip
    (else the best AS), and report ``n_records``.

    QUERY ORIENTATION (verified on PD51635): in <P>.fq.gz the ``:R`` clip is the combined lowercase
    clip as is (35,847 same / 0 rc), the ``:L`` clip is its REVERSE COMPLEMENT (38,811 rc / 6 same);
    the remaining records are the extra clip pieces. Every BAM record's query (un-reversed when the
    0x10 flag is set) equals one of its fq records. Hence ``query_is_rc_of_clip`` is True for
    insertionsonly ``:L`` hits: the strand of the DISCOVERY-site-forward clip is the flipped BAM
    strand. <P>.bam full records are the combined records as is (``query_is_rc_of_clip`` False).
    ``seq`` is the BAM query_sequence (hs1 + strand)."""
    import pysam
    out = {}
    if not path.exists():
        return out
    stats = {}
    with pysam.AlignmentFile(str(path), "rb", check_sq=False) as b:
        for r in b.fetch(until_eof=True):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            q = r.query_name
            locus, _, side = q.rpartition(":")
            if locus not in keep or side not in ("L", "R"):
                continue
            rec = (recs.get(locus) or {}).get(side)
            qs = r.query_sequence or ""
            q0 = _rc(qs) if r.is_reverse else qs          # as fed to the mapper
            rc_flag = which == "clip" and side == "L"
            if rec:
                want = rec["insert"].upper() if which == "clip" else (rec["insert"] + rec["flank"]).upper() \
                    if side == "L" else (rec["flank"] + rec["insert"]).upper()
                if rc_flag:
                    want = _rc(want)
                match = q0.upper() == want
            else:
                match = False
            k = (side, "match" if match else ("rc" if rec and q0.upper() == _rc(want) else "other"))
            stats[k] = stats.get(k, 0) + 1
            tags = dict(r.get_tags())
            cig = r.cigartuples or []
            hit = {
                "contig": r.reference_name, "pos": r.reference_start, "end": r.reference_end,
                "strand": "-" if r.is_reverse else "+", "mapq": r.mapping_quality,
                "as": tags.get("AS"), "xs": tags.get("XS"), "nm": tags.get("NM"),
                "cigar": r.cigarstring, "seq": qs, "qlen": r.query_length,
                "clip_left": cig[0][1] if cig and cig[0][0] == 4 else 0,
                "clip_right": cig[-1][1] if cig and cig[-1][0] == 4 else 0,
                "query_is_rc_of_clip": rc_flag, "matches_record": match, "n_records": 1,
            }
            d = out.setdefault(locus, {})
            old = d.get(side)
            if old is None:
                d[side] = hit
                continue
            n = old["n_records"] + 1
            better = (match and not old["matches_record"]) or (
                match == old["matches_record"] and (hit["as"] or -10**9) > (old["as"] or -10**9))
            if better:
                d[side] = hit
            d[side]["n_records"] = n
    if t0 is not None:
        _log(f"{path.name}: query vs combined record orientation {sorted(stats.items())}", t0)
    return out


def build_cache(results_dir, db_path: Path, P: str, src: dict, only: set | None = None) -> None:
    """Locus cache. ``only`` = the loci to keep (the somatic xlsx rows); None keeps every combined locus.
    Everything else is dropped while streaming, so memory and the file scale with the somatic set."""
    t0 = time.time()
    tmp = db_path.with_suffix(".sqlite.tmp")
    if tmp.exists():
        tmp.unlink()
    con = sqlite3.connect(str(tmp))
    con.executescript("PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF;" + SCHEMA)
    _log(f"building {db_path} for {P}", t0)

    # combined records ----------------------------------------------------------
    recs: dict[str, dict] = {}
    fh, proc = _open_text(src["combined"])
    with fh:
        while True:
            h = fh.readline()
            if not h:
                break
            seq = fh.readline().decode().rstrip("\n")
            fh.readline()
            fh.readline()
            name = h.decode()[1:].rstrip("\n")
            locus, _, side = name.rpartition(":")
            if only is not None and locus not in only:
                continue
            ins, flank = _split_case(seq, side)
            recs.setdefault(locus, {"L": None, "R": None}).setdefault(side, None)
            if recs[locus].get(side) is None:
                recs[locus][side] = {"insert": ins, "flank": flank}
    if proc:
        proc.wait()
    keep = set(recs)
    _log(f"combined: {len(keep):,} loci" + ("" if only is None else f" of {len(only):,} somatic"), t0)

    # annotated -----------------------------------------------------------------
    ann: dict[str, dict] = {}
    order: dict[str, int] = {}
    with gzip.open(src["annotated"], "rt") as fh:
        cols = fh.readline().rstrip("\n").split("\t")
        for i, line in enumerate(fh):
            v = line.rstrip("\n").split("\t")
            order[v[0]] = i
            if only is not None and v[0] not in only:
                continue
            row = {c: _num(x) for c, x in zip(cols, v)}
            row["locus"] = v[0]
            ann[v[0]] = row
    missing = [k for k in ann if k not in keep]
    if missing:
        _log(f"WARNING {len(missing)} annotated loci not in combined (kept anyway, no records)", t0)
        for k in missing:
            recs[k] = {"L": None, "R": None}
        keep |= set(missing)
    if only is not None:          # somatic rows in neither file still get a (record-less) locus
        for k in only - keep:
            recs[k] = {"L": None, "R": None}
        keep |= only
    _log(f"annotated: {len(ann):,} rows", t0)

    # evidence ------------------------------------------------------------------
    ev: dict[str, dict] = {}
    with gzip.open(src["evidence"], "rt") as fh:
        cols = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            v = line.rstrip("\n").split("\t")
            if v[0] not in keep:
                continue
            s = SIDE.get(v[1])
            if s is None:
                continue
            d = ev.setdefault(v[0], {})
            if s not in d:
                row = {c: _num(x) for c, x in zip(cols, v)}
                row["clip_consensus"] = v[cols.index("clip_consensus")]
                d[s] = row
    _log(f"evidence: {len(ev):,} loci", t0)

    # BAMs ------------------------------------------------------------------------
    farm = _bam_hits(src["farm_bam"], keep, recs, "clip", t0)
    full = _bam_hits(src["full_bam"], keep, recs, "full", t0)
    _log(f"bams: insertionsonly {len(farm):,} loci, full {len(full):,} loci", t0)

    # joint -----------------------------------------------------------------------
    joint: dict[str, dict] = {}
    if src["joint"].exists():
        with open(src["joint"]) as fh:
            cols = fh.readline().rstrip("\n").split("\t")
            idx = [i for i, c in enumerate(cols) if not c.startswith("p_")]
            for line in fh:
                v = line.rstrip("\n").split("\t")
                if v[0] not in keep:
                    continue
                row = {cols[i]: _num(v[i]) if i < len(v) else None for i in idx}
                row["locus"] = v[0]
                c = v[cols.index("carriers")] if "carriers" in cols else ""
                row["carriers"] = [x for x in c.split(",") if x and x != "."]
                joint[v[0]] = row
    _log(f"joint: {len(joint):,} loci", t0)

    # genotypes -------------------------------------------------------------------
    geno: dict[str, str] = {}
    if src["genotypes"].exists():
        with gzip.open(src["genotypes"], "rt") as fh:
            cols = fh.readline().rstrip("\n").split(";")[1:]
            for line in fh:
                v = line.rstrip("\n").split(";")
                if v[0] not in keep:
                    continue
                geno[v[0]] = json.dumps({c: _num(x) for c, x in zip(cols, v[1:])})
    _log(f"genotypes: {len(geno):,} loci", t0)

    # loci rows -------------------------------------------------------------------
    parsed = {k: parse_locus_id(k) for k in keep}
    by_pos = sorted(keep, key=lambda k: (_natkey(parsed[k]["contig"]), parsed[k]["contig"],
                                         parsed[k]["start"], parsed[k]["end"], k))
    pos_ord = {k: i for i, k in enumerate(by_pos)}
    rows = []
    for k in keep:
        p, a, j = parsed[k], ann.get(k), joint.get(k)
        n_car = None
        if a and isinstance(a.get("joint_n_carriers"), int):
            n_car = a["joint_n_carriers"]
        elif j and isinstance(j.get("n_carriers"), int):
            n_car = j["n_carriers"]
        jb = (a or {}).get("joint_best")
        if jb in (None, ".") and j:
            jb = j.get("best")
        ts = (a or {}).get("tprt_score")
        rows.append((
            k, order.get(k), pos_ord[k], p["contig"], p["start"], p["end"], p["gap"], p["kind"],
            p["one_sided_token"],
            (a or {}).get("class"), (a or {}).get("conclusion"), (a or {}).get("element"),
            (a or {}).get("tprt_call"), ts if isinstance(ts, (int, float)) else None, jb, n_car,
            json.dumps(a) if a else None, json.dumps(recs.get(k)), json.dumps(ev.get(k)) if k in ev else None,
            json.dumps(farm.get(k)) if k in farm else None, json.dumps(full.get(k)) if k in full else None,
            json.dumps(j) if j else None, geno.get(k)))
    con.executemany("INSERT INTO loci VALUES (" + ",".join("?" * 23) + ")", rows)
    con.commit()
    del rows, ev, farm, full, joint, geno
    _log("loci table written", t0)

    # reads -------------------------------------------------------------------------
    # The file is grouped by locus but not perfectly contiguous -> one blob per contiguous run;
    # get() fetches all runs of a locus with one indexed query.
    fh, proc = _open_text(src["reads"])
    keep_b = {k.encode() for k in keep}
    batch, buf, cur, n_reads, n_blobs = [], [], None, 0, 0

    def flush():
        nonlocal buf, n_blobs
        if cur is not None and buf:
            batch.append((cur.decode(), zlib.compress(b"".join(buf), 3)))
            n_blobs += 1
        buf = []

    with fh:
        header = None
        for line in fh:
            if line[:1] == b">":
                header = line[1:-1]
                continue
            if header is None:
                continue
            parts = header.split(b"|")
            header = None
            locus = parts[0]
            if locus != cur:
                flush()
                cur = locus
                if len(batch) >= 2000:
                    con.executemany("INSERT INTO reads VALUES (?,?)", batch)
                    batch.clear()
            if locus not in keep_b or len(parts) < 6:
                continue
            side = b"L" if parts[1] == b"LEFT" else (b"R" if parts[1] == b"RIGHT" else parts[1])
            buf.append(b"\t".join((side, parts[2], parts[3], parts[4], parts[5], line.rstrip(b"\n"))) + b"\n")
            n_reads += 1
            if n_reads % 2_000_000 == 0:
                _log(f"reads: {n_reads:,}", t0)
        flush()
    if batch:
        con.executemany("INSERT INTO reads VALUES (?,?)", batch)
    if proc:
        proc.wait()
    _log(f"reads: {n_reads:,} kept in {n_blobs:,} blobs", t0)
    con.execute("CREATE INDEX reads_locus ON reads(locus)")
    con.execute("CREATE INDEX loci_ord ON loci(ord)")
    con.execute("CREATE INDEX loci_pos ON loci(pos_ord)")
    assembly = "GRCh38" if all(parsed[k]["contig"].startswith("chr") for k in list(keep)[:200]) else "GRCh37"
    con.executemany("INSERT INTO meta VALUES (?,?)", [
        ("patient", P), ("assembly", assembly), ("fingerprint", _fingerprint(src)),
        ("built", time.strftime("%Y-%m-%d %H:%M:%S")), ("schema", str(SCHEMA_VERSION))])
    con.commit()
    con.close()
    os.replace(tmp, db_path)
    _log(f"done: {db_path} ({db_path.stat().st_size / 1e6:.0f} MB)", t0)


# --------------------------------------------------------------------------- Dataset

REVIEW_SCHEMA = """CREATE TABLE IF NOT EXISTS reviews (
  locus TEXT PRIMARY KEY, verdict TEXT NOT NULL DEFAULT '', note TEXT NOT NULL DEFAULT '',
  updated TEXT)"""
# reviewer annotation override (added later; migrated in place by ALTER TABLE, old files keep working).
# ann_class '' = no override; the pipeline's annotation (<P>.annotated.csv.gz) is never modified.
REVIEW_MIGRATIONS = {"ann_class": "TEXT NOT NULL DEFAULT ''", "ann_note": "TEXT NOT NULL DEFAULT ''",
                     "ann_updated": "TEXT",
                     # second sign-off (secondary review, /somatic): see second_required() / final_verdict()
                     "verdict2": "TEXT NOT NULL DEFAULT ''", "note2": "TEXT NOT NULL DEFAULT ''",
                     "updated2": "TEXT"}


def rte_family(cls) -> str | None:
    """'L1' / 'Alu' / 'SVA' for a LINE, ALU or SVA class (pipeline or reviewer wording), else None.
    Same rule as elementKey() in static/util.js. PROVIRUS_LTR, pseudogenes, SVs, ... are not in it."""
    n = str(cls or "").upper()
    if n.startswith("L1") or "LINE" in n:
        return "L1"
    if n.startswith("ALU"):
        return "Alu"
    if n.startswith("SVA"):
        return "SVA"
    return None


def second_required(verdict, cls) -> bool:
    """A first-pass TP on a LINE / ALU / SVA call needs a second sign-off (cls = effective class:
    the reviewer class when set, else the pipeline class)."""
    return verdict == "TP" and rte_family(cls) is not None


def final_verdict(verdict, verdict2, cls) -> str:
    """The verdict that counts: '' / 'FP' / 'unsure' / 'TP' / 'pending'.
    LINE / ALU / SVA: only TP + TP is a genuine 'TP'; a first TP without a second verdict is 'pending',
    with a second FP / unsure it is 'FP' / 'unsure'. Every other class: the first verdict stands."""
    if not second_required(verdict, cls):
        return verdict or ""
    return {"TP": "TP", "FP": "FP", "unsure": "unsure"}.get(verdict2 or "", "pending")


def _review_dict(verdict, note, verdict2, note2, cls, updated=None, updated2=None) -> dict:
    return {"verdict": verdict or "", "note": note or "", "updated": updated,
            "verdict2": verdict2 or "", "note2": note2 or "", "updated2": updated2,
            "second_required": second_required(verdict, cls),
            "final": final_verdict(verdict, verdict2, cls)}
# offered first in the reviewer-class dropdown; the run's own annotated classes follow, then free text
ANNOTATION_CLASSES = ["LINE1", "ALU", "SVA", "ERV/LTR", "processed_pseudogene", "TPRT-related SV",
                      "SV (non-TPRT)", "tandem/small duplication", "templated_insertion", "microsatellite",
                      "artefact", "unknown"]
_NOW = "strftime('%Y-%m-%dT%H:%M:%fZ','now')"     # ms resolution: the multi-tab conflict check compares it
_UNCHECKED = object()


class StaleAnnotation(Exception):
    """set_annotation(expected_updated=...) lost a race: another tab saved first. .current = stored state."""

    def __init__(self, current):
        super().__init__("annotation was changed elsewhere (another tab?); reload the locus")
        self.current = current


def _clean_class(v) -> str:
    v = " ".join(str(v or "").split())          # no tabs/newlines: it goes into the TSV export
    if len(v) > 100:
        raise ValueError("reviewer class longer than 100 characters")
    return v


def _migrate_reviews(path) -> None:
    con = sqlite3.connect(str(path), timeout=10)
    with con:
        con.execute(REVIEW_SCHEMA)
        have = {r[1] for r in con.execute("PRAGMA table_info(reviews)")}
        for col, decl in REVIEW_MIGRATIONS.items():
            if col not in have:
                con.execute(f"ALTER TABLE reviews ADD COLUMN {col} {decl}")
    con.close()

SORTS = {
    "order": "l.ord",
    "position": "l.pos_ord",
    "carriers": "l.n_carriers DESC, l.ord",
    "-carriers": "l.n_carriers ASC, l.ord",
    "tprt_score": "l.tprt_score DESC, l.ord",
    "tprt": "l.tprt_score DESC, l.ord",
    "-tprt_score": "l.tprt_score ASC, l.ord",
    "class": "l.class, l.ord",
    "gap": "l.gap DESC, l.ord",
    "tier": "s.tier, s.row",
    "excel": "s.row",
}

# list columns: annotated value, else the somatic xlsx's (52/102 PD51635 somatic loci are combined-only)
_COLS = {"class": "COALESCE(l.class, s.class)", "conclusion": "COALESCE(l.conclusion, s.conclusion)",
         "element": "COALESCE(l.element, s.element)", "tprt_call": "COALESCE(l.tprt_call, s.tprt_call)",
         "tprt_score": "COALESCE(l.tprt_score, s.tprt_score)", "joint_best": "COALESCE(l.joint_best, s.joint_best)",
         "n_carriers": "COALESCE(s.n_carriers, l.n_carriers)",
         "kind": "COALESCE(json_extract(s.row_json, '$.kind'), l.kind)"}


def _somatic_tiers(somatic):
    """None = no somatic filter; [] = every somatic row; ['B','C'] = those tiers ('BC', 'B,C' or 'B')."""
    if somatic in (None, "", "0", "no", "false"):
        return None
    v = str(somatic).strip()
    if v.lower() in ("1", "yes", "true", "all"):
        return []
    return sorted({t for t in v.upper() if t.isalpha()})


def _order(sort, somatic=None):
    if (sort or "order") == "order":
        return SORTS["excel"]      # the xlsx order (tier, then its own ranking)
    return SORTS.get(sort, SORTS["excel"])


SOMATIC_SCHEMA = """CREATE TABLE somatic (
  locus TEXT PRIMARY KEY, row INTEGER, tier TEXT, tier_note TEXT, class TEXT, conclusion TEXT,
  element TEXT, tprt_call TEXT, tprt_score REAL, joint_best TEXT, n_carriers INTEGER, row_json TEXT)"""


def somatic_loci(somatic_path) -> set:
    """Locus ids of the somatic sidecar (= the loci the app shows)."""
    con = sqlite3.connect(f"file:{somatic_path}?mode=ro", uri=True)
    try:
        return {r[0] for r in con.execute("SELECT locus FROM somatic")}
    finally:
        con.close()


def find_somatic_xlsx(results_dir, patient):
    p = Path(results_dir) / f"{patient}.somatic.xlsx"
    return p if p.exists() else None


def build_somatic(results_dir, patient, out_path):
    """Sidecar sqlite of <P>.somatic.xlsx sheet 'somatic' (cluster/somatic_table.py), rebuilt when the
    xlsx changes. Empty table when there is no xlsx, so the somatic filter just lists nothing."""
    out_path = Path(out_path)
    xlsx = find_somatic_xlsx(results_dir, patient)
    stamp = f"{xlsx.stat().st_size}:{xlsx.stat().st_mtime_ns}" if xlsx else "none"
    if out_path.exists():
        try:
            con = sqlite3.connect(str(out_path))
            ok = con.execute("SELECT value FROM meta WHERE key='stamp'").fetchone() == (stamp,)
            con.close()
            if ok:
                return
        except sqlite3.Error:
            pass
    rows = []
    if xlsx:
        import openpyxl
        wb = openpyxl.load_workbook(str(xlsx), read_only=True, data_only=True)
        it = wb["somatic"].iter_rows(values_only=True)
        header = [str(h) if h is not None else "" for h in next(it)]
        for i, vals in enumerate(it):
            d = {h: v for h, v in zip(header, vals) if h}
            if not d.get("locus"):
                continue
            num = lambda k: d.get(k) if isinstance(d.get(k), (int, float)) else None
            rows.append((str(d["locus"]), i, d.get("tier"), d.get("tier_note"), d.get("element_class"),
                         d.get("conclusion"), d.get("element"), d.get("tprt_call"), num("tprt_score"),
                         d.get("joint_best"), num("n_carriers"), json.dumps(d, default=str)))
    tmp = out_path.with_suffix(".tmp")
    tmp.unlink(missing_ok=True)
    con = sqlite3.connect(str(tmp))
    con.execute(SOMATIC_SCHEMA)
    con.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)")
    con.execute("INSERT INTO meta VALUES ('stamp', ?)", (stamp,))
    con.executemany("INSERT OR IGNORE INTO somatic VALUES (?,?,?,?,?,?,?,?,?,?,?,?)", rows)
    con.commit()
    con.close()
    tmp.replace(out_path)


class Dataset:
    """Read-only view of one patient results dir (+ the writable reviews file).

    list_loci filters (all optional, AND-ed):
      q            substring (case-insensitive) of id, class, conclusion, element, tprt_call or the
                   reviewer annotation (class / note)
      cls          exact annotated ``class``
      call         exact ``tprt_call`` (TPRT, LIKELY_TPRT, UNCERTAIN, ...)
      min_carriers ``n_carriers >= min_carriers`` (annotated joint_n_carriers, else joint n_carriers)
      reviewed     "yes"/"1"/"true" = any verdict, "no"/"0"/"false" = no verdict,
                   or a verdict "TP"/"FP"/"unsure" = exactly that verdict
      sort         one of SORTS: order (annotated file order, default), position, carriers,
                   -carriers, tprt (= tprt_score, descending), tprt_score, -tprt_score, class, gap
    """

    def __init__(self, results_dir, cache_dir=None, rebuild=False):
        self.results_dir = Path(results_dir).resolve()
        self.patient = find_patient(self.results_dir)
        self.cache_dir = Path(cache_dir) if cache_dir else self.results_dir / ".review"
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.db_path = self.cache_dir / f"{self.patient}.sqlite"
        self.reviews_path = self.cache_dir / f"{self.patient}.reviews.sqlite"
        self.sources = _sources(self.results_dir, self.patient)
        # one read connection per thread, closed explicitly once its thread has exited: the
        # threaded dev server runs every request on a fresh thread, and a thread-local connection
        # is only freed by the cyclic GC -- with ~8 runs x 3 files each, /api/patients polling
        # ran the process into macOS's 256-fd limit (EMFILE) long before a gen-2 collection
        self._cons, self._cons_lock = {}, threading.Lock()
        self._meta = None
        self.somatic_path = self.cache_dir / f"{self.patient}.somatic.sqlite"
        # one builder per cache dir across processes (a `prep` and a server, or two servers on one
        # root): the second waits, then finds the cache fresh instead of racing on the .tmp file
        with open(self.cache_dir / ".build.lock", "w") as lk:
            fcntl.flock(lk, fcntl.LOCK_EX)
            build_somatic(self.results_dir, self.patient, self.somatic_path)
            if rebuild or not self._fresh():
                build_cache(self.results_dir, self.db_path, self.patient, self.sources,
                            only=somatic_loci(self.somatic_path))
            _migrate_reviews(self.reviews_path)
        con = self._con()
        meta = dict(con.execute("SELECT key, value FROM meta"))
        self.assembly = meta["assembly"]
        self.n_loci = con.execute(f"SELECT COUNT(*) {self._FROM} WHERE s.locus IS NOT NULL AND {_GAP_OK}").fetchone()[0]

    def _fresh(self) -> bool:
        if not self.db_path.exists():
            return False
        try:
            con = sqlite3.connect(str(self.db_path))
            fp = con.execute("SELECT value FROM meta WHERE key='fingerprint'").fetchone()
            con.close()
        except sqlite3.Error:
            return False
        return bool(fp) and fp[0] == _fingerprint(self.sources)

    def _con(self) -> sqlite3.Connection:
        me = threading.current_thread()
        with self._cons_lock:
            con = self._cons.get(me)
            dead = [t for t in self._cons if not t.is_alive()]
            for t in dead:
                self._cons.pop(t).close()
        if con is None:
            con = sqlite3.connect(f"file:{self.db_path}?mode=ro", uri=True, check_same_thread=False)
            con.execute("ATTACH DATABASE ? AS rv", (str(self.reviews_path),))
            con.execute("ATTACH DATABASE ? AS so", (str(self.somatic_path),))
            con.create_function("locus_ok", 1, locus_ok, deterministic=True)
            con.row_factory = sqlite3.Row
            with self._cons_lock:
                self._cons[me] = con
        return con

    # ---- listing
    def meta(self) -> dict:
        """Run summary. Static for the life of the Dataset (the locus cache is read-only and the
        somatic table is built in __init__), so computed once: the run overview asks every run."""
        if self._meta is None:
            self._meta = self._compute_meta()
        return self._meta

    def n_reviewed(self) -> int:
        return self._con().execute(
            "SELECT COUNT(*) FROM rv.reviews r JOIN so.somatic s ON s.locus = r.locus "
            "WHERE r.verdict != '' AND locus_ok(r.locus)").fetchone()[0]

    def _compute_meta(self) -> dict:
        con = self._con()
        def top(col):
            return [r[0] for r in con.execute(
                f"SELECT {_COLS[col]} v, COUNT(*) n {self._FROM} WHERE s.locus IS NOT NULL AND v IS NOT NULL "
                f"AND {_GAP_OK} GROUP BY v ORDER BY n DESC")]
        cls, calls = top("class"), top("tprt_call")
        tiers = {r[0]: r[1] for r in con.execute(
            "SELECT tier, COUNT(*) FROM so.somatic WHERE locus_ok(locus) GROUP BY tier ORDER BY tier")}
        return {"patient": self.patient, "assembly": self.assembly, "n_loci": self.n_loci,
                "classes": cls, "calls": calls,
                "somatic": {"n": sum(tiers.values()), "tiers": tiers} if tiers else None}

    def _where(self, q=None, cls=None, call=None, min_carriers=None, reviewed=None, somatic=None):
        # somatic only: every listing is the rows of the somatic xlsx (annotated or combined-only),
        # optionally narrowed to some tiers; non-somatic loci are not in the cache at all
        tiers = _somatic_tiers(somatic)
        if tiers:
            w, a = [f"s.tier IN ({','.join('?' * len(tiers))})"], list(tiers)
        else:
            w, a = ["s.locus IS NOT NULL"], []
        w.append(_GAP_OK)
        if q:
            w.append(f"(l.id LIKE ? OR {_COLS['class']} LIKE ? OR {_COLS['conclusion']} LIKE ? "
                     f"OR {_COLS['element']} LIKE ? OR {_COLS['tprt_call']} LIKE ? OR r.ann_class LIKE ? "
                     "OR r.ann_note LIKE ?)")
            a += [f"%{q}%"] * 7
        if cls:
            w.append(f"{_COLS['class']} = ?")
            a.append(cls)
        if call:
            w.append(f"{_COLS['tprt_call']} = ?")
            a.append(call)
        if min_carriers not in (None, ""):
            w.append(f"{_COLS['n_carriers']} >= ?")
            a.append(int(min_carriers))
        if reviewed not in (None, ""):
            r = str(reviewed)
            if r.lower() in ("yes", "1", "true"):
                w.append("COALESCE(r.verdict,'') != ''")
            elif r.lower() in ("no", "0", "false"):
                w.append("COALESCE(r.verdict,'') = ''")
            else:
                w.append("r.verdict = ?")
                a.append(r)
        return " AND ".join(w), a

    _FROM = ("FROM loci l LEFT JOIN rv.reviews r ON r.locus = l.id "
             "LEFT JOIN so.somatic s ON s.locus = l.id")

    def list_loci(self, q=None, cls=None, call=None, min_carriers=None, reviewed=None,
                  sort="order", offset=0, limit=100, somatic=None):
        where, args = self._where(q, cls, call, min_carriers, reviewed, somatic)
        con = self._con()
        total = con.execute(f"SELECT COUNT(*) {self._FROM} WHERE {where}", args).fetchone()[0]
        order = _order(sort, somatic)
        cols = ", ".join(f"{_COLS.get(k, 'l.' + k)} AS {k}" for k in
                         ("class", "conclusion", "kind", "gap", "tprt_call", "tprt_score", "joint_best",
                          "n_carriers", "element"))
        cur = con.execute(
            f"SELECT l.id, {cols}, s.tier, s.tier_note, r.verdict, r.note, r.verdict2, r.note2, "
            "r.ann_class, r.ann_note, r.ann_updated "
            f"{self._FROM} WHERE {where} "
            f"ORDER BY {order} LIMIT ? OFFSET ?", args + [int(limit), int(offset)])
        rows = []
        for r in cur:
            d = {k: r[k] for k in ("id", "class", "conclusion", "kind", "gap", "tprt_call", "tprt_score",
                                   "joint_best", "n_carriers", "element", "tier", "tier_note")}
            d["review"] = (_review_dict(r["verdict"], r["note"], r["verdict2"], r["note2"],
                                        r["ann_class"] or r["class"]) if r["verdict"] is not None else None)
            d["annotation_override"] = _override(r["ann_class"], r["ann_note"], r["ann_updated"])
            rows.append(d)
        return total, rows

    def neighbours(self, locus_id, sort="order", **filters):
        """(prev_id, next_id, index, total) in the filtered+sorted list; index is 0-based or None."""
        filters.pop("offset", None)
        filters.pop("limit", None)
        where, args = self._where(**filters)
        order = _order(sort, filters.get("somatic"))
        con = self._con()
        ids = [r[0] for r in con.execute(f"SELECT l.id {self._FROM} WHERE {where} ORDER BY {order}", args)]
        try:
            i = ids.index(locus_id)
        except ValueError:
            return (None, ids[0] if ids else None, None, len(ids))
        return (ids[i - 1] if i > 0 else None, ids[i + 1] if i + 1 < len(ids) else None, i, len(ids))

    def reviews(self, verdicts=None) -> list[dict]:
        """Reviewed loci, oldest first, filtered on the FINAL verdict (final_verdict(): 'TP' = genuine,
        i.e. double-TP for LINE / ALU / SVA; 'pending' = first TP awaiting the second sign-off; 'FP';
        'unsure'); default any. Each row carries ``verdict`` (first), ``verdict2`` / ``note2``, ``final``,
        ``second_required`` and ``ann_class`` / ``ann_note`` (reviewer annotation, '' = none)."""
        con = self._con()
        rows = con.execute("SELECT r.locus, r.verdict, r.note, r.updated, r.verdict2, r.note2, r.updated2, "
                           f"r.ann_class, r.ann_note, {_COLS['class']} AS class FROM rv.reviews r "
                           "JOIN so.somatic s ON s.locus = r.locus JOIN loci l ON l.id = r.locus "
                           "WHERE r.verdict != '' AND locus_ok(r.locus) ORDER BY r.updated").fetchall()
        out = []
        for r in rows:
            d = dict(r)
            cls = d.pop("class")
            d["second_required"] = second_required(d["verdict"], d["ann_class"] or cls)
            d["final"] = final_verdict(d["verdict"], d["verdict2"], d["ann_class"] or cls)
            if not verdicts or d["final"] in verdicts:
                out.append(d)
        return out

    EXPORT_COLUMNS = ("locus", "verdict", "review_note", "review_updated", "second_required", "verdict2",
                      "review2_note", "review2_updated", "verdict_final", "class_pipeline",
                      "element_pipeline", "conclusion_pipeline", "tprt_call_pipeline", "class_reviewer",
                      "annotation_note", "annotation_updated", "class_effective")

    def export_reviews(self) -> list[dict]:
        """Every locus with a verdict or a reviewer annotation, pipeline AND reviewer columns
        (EXPORT_COLUMNS), in run order. class_effective = class_reviewer if set, else class_pipeline.
        verdict_final = final_verdict(): only it says whether a LINE / ALU / SVA call is a genuine TP."""
        cols = ", ".join(f"{_COLS[k]} AS {k}" for k in ("class", "element", "conclusion", "tprt_call"))
        rows = self._con().execute(
            f"SELECT r.locus, r.verdict, r.note, r.updated, r.verdict2, r.note2, r.updated2, "
            f"r.ann_class, r.ann_note, r.ann_updated, {cols} "
            "FROM rv.reviews r LEFT JOIN loci l ON l.id = r.locus LEFT JOIN so.somatic s ON s.locus = r.locus "
            "WHERE (r.verdict != '' OR r.ann_class != '' OR r.ann_note != '') AND locus_ok(r.locus) "
            "ORDER BY l.ord IS NULL, l.ord, r.locus").fetchall()
        return [{"locus": r["locus"], "verdict": r["verdict"], "review_note": r["note"],
                 "review_updated": r["updated"],
                 "second_required": "yes" if second_required(r["verdict"], r["ann_class"] or r["class"]) else "",
                 "verdict2": r["verdict2"], "review2_note": r["note2"], "review2_updated": r["updated2"],
                 "verdict_final": final_verdict(r["verdict"], r["verdict2"], r["ann_class"] or r["class"]),
                 "class_pipeline": r["class"], "element_pipeline": r["element"],
                 "conclusion_pipeline": r["conclusion"], "tprt_call_pipeline": r["tprt_call"],
                 "class_reviewer": r["ann_class"], "annotation_note": r["ann_note"],
                 "annotation_updated": r["ann_updated"] if (r["ann_class"] or r["ann_note"]) else None,
                 "class_effective": r["ann_class"] or r["class"]} for r in rows]

    def annotation_classes(self) -> list[str]:
        """Reviewer-class dropdown: ANNOTATION_CLASSES, then this run's other annotated classes."""
        seen = {c.lower() for c in ANNOTATION_CLASSES}
        return ANNOTATION_CLASSES + [c for c in self.meta()["classes"] if c.lower() not in seen]

    def get_somatic(self, locus_id) -> dict | None:
        """The locus's row of <P>.somatic.xlsx (all columns), or None."""
        r = self._con().execute("SELECT row_json FROM so.somatic WHERE locus=?", (locus_id,)).fetchone()
        return json.loads(r[0]) if r else None

    # ---- one locus
    def has(self, locus_id) -> bool:
        return locus_ok(locus_id) and self._con().execute(
            "SELECT 1 FROM loci l JOIN so.somatic s ON s.locus = l.id WHERE l.id=?", (locus_id,)).fetchone() is not None

    def get(self, locus_id) -> dict:
        con = self._con()
        r = con.execute("SELECT * FROM loci WHERE id=?", (locus_id,)).fetchone()
        if r is None or not locus_ok(locus_id):
            raise KeyError(locus_id)
        p = parse_locus_id(locus_id)
        lr = {"L": None, "R": None}

        def js(col, default=None):
            return json.loads(r[col]) if r[col] else default

        recs = {**lr, **js("rec_json", {})}
        reads = []
        for (blob,) in con.execute("SELECT blob FROM reads WHERE locus=? ORDER BY rowid", (locus_id,)):
            for line in zlib.decompress(blob).decode().splitlines():
                side, role, sample, frag, r12, seq = line.split("\t")
                reads.append({"side": side, "role": role, "sample": sample, "frag": frag,
                              "r12": int(r12) if r12.isdigit() else r12, "seq": seq})
        return {
            **p,
            "annotation": js("ann_json", {}),
            "annotated": r["ord"] is not None,
            "index": r["ord"],
            "joint": js("joint_json"),
            "genotypes": js("geno_json"),
            "records": recs,
            "evidence": {**lr, **js("ev_json", {})},
            "reads": reads,
            "farm_hits": {**lr, **js("farm_json", {})},
            "full_hits": {**lr, **js("full_json", {})},
        }

    # ---- reviews
    def get_review(self, locus_id):
        """{"verdict","note","updated","verdict2","note2","updated2","second_required","final"} or None."""
        r = self._con().execute(
            "SELECT r.verdict, r.note, r.updated, r.verdict2, r.note2, r.updated2, r.ann_class, "
            "(SELECT COALESCE(l.class, s.class) FROM (SELECT 1) LEFT JOIN loci l ON l.id = r.locus "
            " LEFT JOIN so.somatic s ON s.locus = r.locus) AS class "
            "FROM rv.reviews r WHERE r.locus=?", (locus_id,)).fetchone()
        if not r:
            return None
        return _review_dict(r["verdict"], r["note"], r["verdict2"], r["note2"], r["ann_class"] or r["class"],
                            r["updated"], r["updated2"])

    def get_annotation(self, locus_id) -> dict:
        """Reviewer annotation {"class","note","updated"}; class/note '' and updated None when never set.
        ``updated`` is also the version token for set_annotation(expected_updated=...)."""
        r = self._con().execute("SELECT ann_class, ann_note, ann_updated FROM rv.reviews WHERE locus=?",
                                (locus_id,)).fetchone()
        return {"class": r[0], "note": r[1], "updated": r[2]} if r else {"class": "", "note": "", "updated": None}

    def set_annotation(self, locus_id, cls, note, expected_updated=_UNCHECKED) -> dict:
        """Set (or, with cls and note both '', clear) the reviewer annotation; never touches the verdict.
        One IMMEDIATE transaction (atomic; concurrent writers serialise on the SQLite lock). When
        ``expected_updated`` is given and the stored ``updated`` differs, raises StaleAnnotation."""
        cls, note = _clean_class(cls), str(note or "").strip()
        if len(note) > 5000:
            raise ValueError("annotation note longer than 5000 characters")
        con = sqlite3.connect(str(self.reviews_path), timeout=10, isolation_level=None)
        try:
            con.execute("BEGIN IMMEDIATE")
            r = con.execute("SELECT ann_class, ann_note, ann_updated FROM reviews WHERE locus=?",
                            (locus_id,)).fetchone()
            cur = {"class": r[0], "note": r[1], "updated": r[2]} if r else {"class": "", "note": "", "updated": None}
            if expected_updated is not _UNCHECKED and (expected_updated or None) != cur["updated"]:
                con.execute("ROLLBACK")
                raise StaleAnnotation(cur)
            con.execute(
                f"INSERT INTO reviews(locus, ann_class, ann_note, ann_updated) VALUES (?,?,?,{_NOW}) "
                "ON CONFLICT(locus) DO UPDATE SET ann_class=excluded.ann_class, ann_note=excluded.ann_note, "
                "ann_updated=excluded.ann_updated", (locus_id, cls, note))
            new = con.execute("SELECT ann_class, ann_note, ann_updated FROM reviews WHERE locus=?",
                              (locus_id,)).fetchone()
            con.execute("COMMIT")
        except BaseException:
            if con.in_transaction:
                con.execute("ROLLBACK")
            raise
        finally:
            con.close()
        return {"class": new[0], "note": new[1], "updated": new[2]}

    def set_review(self, locus_id, verdict, note) -> None:
        """First-pass verdict. CHANGING the verdict withdraws a second sign-off given on the old one
        (verdict2 -> '', its note stays); re-saving the same verdict (a note edit) leaves it alone."""
        if verdict not in ("TP", "FP", "unsure", ""):
            raise ValueError(f"bad verdict {verdict!r}")
        con = sqlite3.connect(str(self.reviews_path), timeout=10)
        with con:
            con.execute(
                "INSERT INTO reviews(locus, verdict, note, updated) VALUES (?,?,?,datetime('now')) "
                "ON CONFLICT(locus) DO UPDATE SET "
                "verdict2 = CASE WHEN reviews.verdict = excluded.verdict THEN reviews.verdict2 ELSE '' END, "
                "updated2 = CASE WHEN reviews.verdict = excluded.verdict THEN reviews.updated2 ELSE NULL END, "
                "verdict=excluded.verdict, note=excluded.note, "
                "updated=excluded.updated", (locus_id, verdict, note or ""))
        con.close()

    def set_review2(self, locus_id, verdict, note) -> None:
        """Second sign-off. Only on a locus whose first verdict is TP and whose effective class is
        LINE / ALU / SVA (second_required); '' clears it."""
        if verdict not in ("TP", "FP", "unsure", ""):
            raise ValueError(f"bad verdict {verdict!r}")
        cur = self.get_review(locus_id)
        if not cur or not cur["second_required"]:
            raise ValueError("a second sign-off needs a first-pass TP on a LINE / ALU / SVA call")
        con = sqlite3.connect(str(self.reviews_path), timeout=10)
        with con:
            con.execute("UPDATE reviews SET verdict2=?, note2=?, updated2=datetime('now') "
                        "WHERE locus=? AND verdict='TP'", (verdict, note or "", locus_id))
        con.close()


def _override(cls, note, updated):
    """List-row form of the reviewer annotation: None unless a reviewer class is set."""
    return {"class": cls, "note": note or "", "updated": updated} if cls else None


# --------------------------------------------------------------------------- verification

def verify_sides(ds: Dataset, limit=None) -> dict:
    """Count how often evidence LEFT/RIGHT agrees with combined :L/:R (case pattern + flank),
    under the direct hypothesis (LEFT==:L) and the swapped one (LEFT==:R)."""
    con = ds._con()
    stats = {"compared": 0, "direct": 0, "swapped": 0, "with_clip": 0, "case_ok": 0}
    q = "SELECT rec_json, ev_json FROM loci WHERE ev_json IS NOT NULL"
    if limit:
        q += f" LIMIT {int(limit)}"

    def agree(ev_seq, rec, side):
        ins, flank = _split_case(ev_seq, side)
        if not flank or not rec or not rec["flank"]:
            return False
        k = min(len(flank), len(rec["flank"]), 30)
        if side == "L":
            return flank[:k] == rec["flank"][:k]
        return flank[-k:] == rec["flank"][-k:]

    for rj, ej in con.execute(q):
        recs, ev = json.loads(rj), json.loads(ej)
        for s, row in ev.items():
            seq = row.get("clip_consensus") or ""
            if not seq or not recs.get(s) and not recs.get("L" if s == "R" else "R"):
                continue
            if not any(c.isupper() for c in seq):
                continue
            stats["compared"] += 1
            if any(c.islower() for c in seq):
                stats["with_clip"] += 1
            other = "L" if s == "R" else "R"
            lower_first = seq[0].islower()
            if any(c.islower() for c in seq):
                stats["case_ok"] += (lower_first == (s == "L"))
            stats["direct"] += agree(seq, recs.get(s), s)
            stats["swapped"] += agree(seq, recs.get(other), other)
    return stats
