#!/usr/bin/env python3
"""Recompute the per-junction expectations of the p3 parity fixture (expected.json.gz) from its
rows (rows.tsv.gz) with the python reference src/combine_insertions_evidence.py.

    python rust/peartree-combine/src/evidence/testdata/p3/regen_expected.py            # check only
    python rust/peartree-combine/src/evidence/testdata/p3/regen_expected.py --write    # rewrite

Run it after changing the dedup / junction logic of the python reference, then make the Rust port
pass `cargo test` against the rewritten file. Only doc["junctions"][*][A|B|C] is recomputed; the
other sections (seq_close, row_cases, cigars, fetch) are kept, and a reference fetch python did
not make when the fixture was built is an error. Needs `edlib` (pip) importable.
"""
import gzip
import json
import os
import struct
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, *[".."] * 6))
sys.path.insert(0, os.path.join(REPO, "test"))
sys.path.insert(0, os.path.join(REPO, "src"))
from _combine_shim import TEST_CONFIG  # noqa: E402,F401  (registers the in-memory config)
import combine_insertions_evidence as ev  # noqa: E402

FNV_OFFSET, FNV_PRIME, MASK = 0xcbf29ce484222325, 0x100000001b3, (1 << 64) - 1


def digest(reads):
    """= junction.rs tests::digest: FNV-1a over (seq|quals|group|weight bits|anchored;)*"""
    h = FNV_OFFSET
    for r in reads:
        bits = struct.unpack("<Q", struct.pack("<d", float(r.weight)))[0]
        s = f"{r.seq}|{','.join(str(q) for q in r.qual)}|{r.group}|{bits}|{int(bool(r.anchored))};"
        for b in s.encode():
            h = ((h ^ b) * FNV_PRIME) & MASK
    return f"{h:016x}"


def cres(c):
    return {"seq": c.seq, "depth": list(c.depth), "score": list(c.score), "stop_reason": c.stop_reason,
            "polya_base": c.polya_base, "polya_start": c.polya_start, "polya_len_median": c.polya_len_median,
            "polya_len_min": c.polya_len_min, "polya_len_max": c.polya_len_max, "beyond_polya": c.beyond_polya,
            "beyond_start": c.beyond_start, "beyond_polya_support": c.beyond_polya_support}


def evaluate(locus, side, rows, cfg, fetch, aligned):
    calls, shorts = [], []
    real_cons, real_short = ev.indel_aware_consensus, ev._short_overhang_check

    def cons(reads, min_depth=2, polya_min_len=8):
        res = real_cons(reads, min_depth=min_depth, polya_min_len=polya_min_len)
        calls.append({"n": len(reads), "digest": digest(reads), "min_depth": min_depth,
                      "polya_min_len": polya_min_len, "result": cres(res)})
        return res

    def short(r, side_, vcons, has_clip, cfg_, ref_fetch):
        reason = real_short(r, side_, vcons, has_clip, cfg_, ref_fetch)
        shorts.append({"frag": r.frag, "sample": r.sample, "r12": r.r12, "cons": vcons, "has_clip": has_clip,
                       "reason": reason})
        return reason

    def ref_fetch(contig, start, end):
        return fetch[f"{contig}:{start}:{end}"]

    ev.indel_aware_consensus, ev._short_overhang_check = cons, short
    try:
        rec = ev.evaluate_junction(locus, side, list(rows), cfg, ref_fetch)
        frags = ev.collapse_fragments(rows)
        ix = {id(f): i for i, f in enumerate(frags)}
        st = {}
        clusters, n_dup, n_cross = ev.independent_clusters(frags, ev.DedupParams.from_cfg(cfg), st)
    finally:
        ev.indel_aware_consensus, ev._short_overhang_check = real_cons, real_short
    rec.aligned = aligned      # the reference part is set by the caller in production: kept as stored
    return {"clusters": [[ix[id(f)] for f in g] for g in clusters], "n_dup": n_dup, "n_cross": n_cross,
            "n_dup_coord": st.get("n_dup_coord", 0), "n_dup_seq": st.get("n_dup_seq", 0),
            "calls": calls, "shorts": shorts, "tsv": rec.tsv(), "reads": ev._render_reads(locus, rec),
            "short_reasons": [[k, v] for k, v in rec.short_reasons.items()],
            "combined": cres(rec.combined_consensus), "aligned": aligned}


def main():
    path = os.path.join(HERE, "expected.json.gz")
    doc = json.load(gzip.open(path))
    files = [ev.sample_name(f) for f in doc["files"]]
    junc, order = {}, []
    with gzip.open(os.path.join(HERE, "rows.tsv.gz"), "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            fi, *v = line.rstrip("\n").split("\t")
            r = ev.EvidenceRow(files[int(fi)], dict(zip(hdr, v)))
            k = (r.locus, r.side)
            if k not in junc:
                junc[k] = []
                order.append(k)
            junc[k].append(r)
    changed = 0
    for j, k in zip(doc["junctions"], order):
        assert (j["locus"], j["side"]) == k
        for c in "ABC":
            got = evaluate(k[0], k[1], junc[k], doc["cfgs"][c], doc["fetch"], j[c]["aligned"])
            if got != j[c]:
                changed += 1
                keys = [x for x in got if got[x] != j[c].get(x)]
                print(f"changed: {k[0]} {k[1]} cfg {c}: {', '.join(keys)}")
                j[c] = got
    print(f"{len(order) * 3 - changed} entries identical, {changed} changed")
    if changed and "--write" in sys.argv:
        with gzip.GzipFile(path, "wb", mtime=0) as fh:
            fh.write(json.dumps(doc, separators=(",", ":")).encode())
        print(f"rewrote {path}")
    return 0 if not changed or "--write" in sys.argv else 1


if __name__ == "__main__":
    sys.exit(main())
