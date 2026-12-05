#!/usr/bin/env python3
"""Build resources/rte_library_mm10/ -- the mouse (GRCm38/mm10) RTE library.

The human library (resources/rte_library/) is built from intact hg38/hs1 copies, L1Base and the
published transduction catalogues; none of that exists for mouse. The mouse library is therefore
the minimal one both consumers accept:

  * consensus.fa   Dfam curated consensi of the families that are ACTIVE in Mus musculus
                   (sense; trailing poly-A removed, as in the human consensus.fa):
                     L1   L1MdTf_I/II/III, L1MdGf_I/II, L1MdA_I/II/III -- Dfam splits each into
                          5end / orf2 / 3end models; the pieces are shipped as they are (a
                          concatenation would invent the junctions)
                     SINE B1_Mm, B1_Mus1, B1_Mus2, B2_Mm1a, B2_Mm1t, B2_Mm2
                     ERVK IAPEz-int + IAPLTR1(a)_Mm / IAPLTR2_Mm, ETnERV/2/3 + MMETn-int +
                          RLTRETN_Mm, MMERVK10C (MusD)
  * manifest.tsv   accession, Dfam version, length, md5 of every record.

Consumers:
  * Rust combine (LibraryMatcher: consensus.fa + optional flanks) -- the slippage / far-pair
    "carries element sequence" tests.
  * Rust peartree-rte (RteLibrary: consensus.fa required, every other file optional). Element
    class comes from the record name: L1* -> L1, everything else OTHER (no ALU/SVA verdicts).
    There are no intact copies, landmarks or transduction sources: rte's transduction and
    structure calls stay empty for mouse; annotate_v2 (Dfam + rmsk) carries the classification.

Usage (needs network; Dfam REST API, CC0 data):
    python3 tools/rte_library/build_mm10.py resources/rte_library_mm10
"""
import hashlib
import json
import os
import re
import sys
import subprocess

API = "https://dfam.org/api/families"

FAMILIES = (
    # (Dfam name, group)
    *[(f"L1MdTf_{s}_{p}", "L1") for s in ("I", "II", "III") for p in ("5end", "orf2", "3end")],
    *[(f"L1MdGf_{s}_{p}", "L1") for s in ("I", "II") for p in ("5end", "orf2", "3end")],
    *[(f"L1MdA_{s}_{p}", "L1") for s in ("I", "II", "III") for p in ("5end", "orf2", "3end")],
    ("B1_Mm", "B1"), ("B1_Mus1", "B1"), ("B1_Mus2", "B1"),
    ("B2_Mm1a", "B2"), ("B2_Mm1t", "B2"), ("B2_Mm2", "B2"),
    ("IAPEz-int", "ERVK"), ("IAPLTR1_Mm", "ERVK"), ("IAPLTR1a_Mm", "ERVK"), ("IAPLTR2_Mm", "ERVK"),
    ("ETnERV", "ERVK"), ("ETnERV2", "ERVK"), ("ETnERV3", "ERVK"), ("MMETn-int", "ERVK"),
    ("RLTRETN_Mm", "ERVK"), ("MMERVK10C", "ERVK"),
)

# a trailing poly-A, allowing the 1-2 interruptions Dfam consensi carry (B1_Mus1 ends AAAAAACAAAA)
POLYA = re.compile(r"(?:A{2,}[CGT]){0,2}A{3,}$")


def get(url):
    # curl, not urllib: it uses the system CA store (python.org builds on macOS ship none)
    return subprocess.run(["curl", "-fsSL", "--retry", "3", "-m", "120", url],
                          check=True, capture_output=True, text=True).stdout


def lookup(name):
    d = json.loads(get(f"{API}?format=summary&name={name}&limit=50"))
    hits = [r for r in d["results"] if r["name"] == name]
    if len(hits) != 1:
        raise SystemExit(f"Dfam: expected exactly one family named {name}, got {len(hits)}")
    return hits[0]["accession"]


def sequence(acc):
    fa = get(f"{API}/{acc}/sequence?format=fasta").splitlines()
    head = fa[0][1:].split()[0]                     # DF000001734.1
    return head, "".join(fa[1:]).upper()


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "resources/rte_library_mm10"
    os.makedirs(out, exist_ok=True)
    recs, man = [], []
    for name, group in FAMILIES:
        acc = lookup(name)
        ver, seq = sequence(acc)
        if not re.fullmatch(r"[ACGTN]+", seq):
            raise SystemExit(f"{name}: unexpected characters in the Dfam consensus")
        trimmed = POLYA.sub("", seq) if not name.endswith(("5end", "orf2")) else seq
        recs.append((name, trimmed))
        man.append((name, group, ver, len(seq), len(trimmed), hashlib.md5(trimmed.encode()).hexdigest()))
    with open(os.path.join(out, "consensus.fa"), "w") as f:
        for name, seq in recs:
            f.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                f.write(seq[i:i + 60] + "\n")
    with open(os.path.join(out, "manifest.tsv"), "w") as f:
        f.write("name\tgroup\tdfam\tdfam_len\tshipped_len\tmd5\n")
        for r in man:
            f.write("\t".join(map(str, r)) + "\n")
    print(f"wrote {len(recs)} consensi -> {out}/consensus.fa")


if __name__ == "__main__":
    main()
