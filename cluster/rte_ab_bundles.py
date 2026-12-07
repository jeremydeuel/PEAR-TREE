#!/usr/bin/env python3
"""Replay ONLY the RTE step (rust/peartree-rte) on review bundles with two binaries and diff the calls.

    rte_ab_bundles.py --bundles DIR_WITH_<U>.review.zip --bin-a OLD/peartree-rte --bin-b NEW/peartree-rte \
        --out OUTDIR [--genome GRCh37=/path/hg19.2bit --genome GRCh38=/path/hg38.2bit] [--only O208,PD37590]

Per bundle (cluster/review_bundle.sh output: combined junctions, evidence, reads of the somatic loci) the
inputs are rebuilt from <U>.combined.txt.gz: junction strings, legacy class from the annotated conclusion
(text before "; RTE:"). No Dfam / bowtie2 / exon evidence, so pseudogene candidates and the SV subtype
are empty: the absolute calls can differ from the production run, but A and B see identical inputs, so
<OUTDIR>/ab_diff.tsv isolates what changed between the two binaries. A bundle whose assembly has no
--genome runs genome-free (no TSD / EN / slippage context) -- again identical for A and B.

Writes <OUTDIR>/<U>/{A,B}.rte.tsv.gz and <OUTDIR>/ab_diff.tsv (one row per locus whose tprt_call,
tprt_score, beyond_polya_support or beyond_polya changes).
"""
from __future__ import annotations

import argparse
import csv
import gzip
import importlib.util
import json
import os
import subprocess
import sys
import types
import zipfile

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def element_class_fn():
    """annotate_v2.element_class without its runtime dependencies (same trick as test_rte_score)."""
    sys.path.insert(0, REPO)
    try:
        import pysam  # noqa: F401
    except Exception:
        sys.modules["pysam"] = types.ModuleType("pysam")
    if "src.config" not in sys.modules:
        try:
            import src.config  # noqa: F401
        except Exception:
            cfg = types.ModuleType("src.config")
            cfg.CONFIG = {"annotate": {}, "combine_insertions": {}}
            sys.modules["src.config"] = cfg
    spec = importlib.util.spec_from_file_location("annotate_v2_ab", os.path.join(REPO, "tools", "annotate_v2.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m.VariantAnnotationContainer.element_class


def read_combined(path):
    sides = {}
    with gzip.open(path, "rt") as fh:
        while True:
            h = fh.readline().strip()
            if not h:
                break
            seq = fh.readline().strip()
            fh.readline()
            fh.readline()
            title, side = h[1:-2], h[-1]
            sides.setdefault(title, {})[side] = seq
    return sides


def read_conclusions(path):
    with gzip.open(path, "rt") as fh:
        head = fh.readline()
        fh.seek(0)
        rd = csv.DictReader(fh, delimiter="\t" if "\t" in head else ",")
        return {r["locus"]: r.get("conclusion", "") for r in rd}


def read_rte(path):
    out = {}
    with gzip.open(path, "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            det = dict(kv.split("=", 1) for kv in r["rte_detail"].split(";") if "=" in kv)
            r["beyond_polya_support"] = det.get("beyond_polya_support", "0")
            out[r["locus"]] = r
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bundles", required=True)
    ap.add_argument("--bin-a", required=True)
    ap.add_argument("--bin-b", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--genome", action="append", default=[], help="ASSEMBLY=/path/genome.2bit (repeatable)")
    ap.add_argument("--only", default="", help="comma-separated bundle units")
    ap.add_argument("--threads", default="4")
    a = ap.parse_args()
    genomes = dict(g.split("=", 1) for g in a.genome)
    only = {x for x in a.only.split(",") if x}
    eclass = element_class_fn()
    os.makedirs(a.out, exist_ok=True)
    diff_rows = []
    keys = ("tprt_call", "tprt_score", "beyond_polya_support", "beyond_polya")
    for z in sorted(os.listdir(a.bundles)):
        if not z.endswith(".review.zip"):
            continue
        unit = z[: -len(".review.zip")]
        if only and unit not in only:
            continue
        wd = os.path.join(a.out, unit)
        os.makedirs(wd, exist_ok=True)
        with zipfile.ZipFile(os.path.join(a.bundles, z)) as zf:
            zf.extractall(wd)
        bd = os.path.join(wd, unit)
        meta = json.load(open(os.path.join(bd, "review_bundle.json")))
        asm = meta.get("assembly", "")
        comb = read_combined(os.path.join(bd, f"{unit}.combined.txt.gz"))
        concl = read_conclusions(os.path.join(bd, f"{unit}.annotated.csv.gz"))
        inp = os.path.join(wd, "inputs.jsonl.gz")
        with gzip.open(inp, "wt") as fh:
            for loc, s in comb.items():
                head = concl.get(loc, "").split("; RTE:", 1)[0]
                fh.write(json.dumps({"locus": loc, "left_seq": s.get("L", ""), "right_seq": s.get("R", ""),
                                     "pseudogene_genes": [], "legacy_class": eclass(head) if head else None,
                                     "sv": None}) + "\n")
        conf = os.path.join(wd, "config.json")
        json.dump({"rte_library": os.path.join(REPO, "resources", "rte_library"), "polya_min_len": 12,
                   "genome_2bit": genomes.get(asm), "remap_2bit": None}, open(conf, "w"), indent=1)
        res = {}
        for arm, binary in (("A", a.bin_a), ("B", a.bin_b)):
            out = os.path.join(wd, f"{arm}.rte.tsv.gz")
            cmd = [binary, "annotate", "--config", conf, "--inputs", inp, "--out", out, "--tmp-dir", wd,
                   "--threads", a.threads,
                   "--evidence", os.path.join(bd, f"{unit}.insertions.evidence.tsv.gz"),
                   "--reads", os.path.join(bd, f"{unit}.insertions.reads.fa.gz")]
            r = subprocess.run(cmd, capture_output=True, text=True)
            if r.returncode != 0:
                sys.exit(f"{unit} {arm}: exit {r.returncode}\n{r.stderr[-2000:]}")
            res[arm] = read_rte(out)
        n = 0
        for loc, ra in res["A"].items():
            rb = res["B"].get(loc, {})
            if any(ra.get(k) != rb.get(k) for k in keys):
                n += 1
                diff_rows.append([unit, asm, loc] + [ra.get(k, "") for k in keys] + [rb.get(k, "") for k in keys]
                                 + [ra.get("tprt_points", ""), rb.get("tprt_points", "")])
        print(f"{unit}\t{asm or '?'}\tgenome={'yes' if genomes.get(asm) else 'no'}\t{len(res['A'])} loci\t{n} changed",
              flush=True)
    with open(os.path.join(a.out, "ab_diff.tsv"), "w") as fh:
        fh.write("\t".join(["unit", "assembly", "locus"] + [f"A_{k}" for k in keys] + [f"B_{k}" for k in keys]
                           + ["A_points", "B_points"]) + "\n")
        for r in diff_rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print(f"{len(diff_rows)} changed loci -> {os.path.join(a.out, 'ab_diff.tsv')}")


if __name__ == "__main__":
    main()
