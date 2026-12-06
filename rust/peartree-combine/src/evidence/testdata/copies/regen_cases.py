#!/usr/bin/env python3
"""Write cases.tsv: the PD41048 duplicate cases of test/test_independence.py (failed mate, stutter
mate, CLIP + error-laden DISC copy) as sidecar rows with python's independent-fragment count, for
the Rust port (dedup.rs tests::sequence_only_copies_match_python).

    python rust/peartree-combine/src/evidence/testdata/copies/regen_cases.py

Columns: case, python n_independent, then the sidecar columns. Needs `edlib` and `pysam`."""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, *[".."] * 6))
sys.path.insert(0, os.path.join(REPO, "test"))
import test_independence as t  # noqa: E402

BAD = "ACGTTGCAGGTCCATGAT" * 8
CASES = [
    ("junk_unmapped", t._junk_mate_pair()),
    ("junk_mapq0", t._junk_mate_pair(True)),
    ("junk_other_start", t._junk_mate_pair(d_outer=2)),
    ("junk_real_other_mate", t._junk_mate_pair(mate2=BAD)),
    ("stutter", t._stutter_mate_pair()),
    ("stutter_shifted_read", t._stutter_mate_pair(mate2=("ACGTTGCA" + t._M1A)[:151])),
    ("stutter_other_mate", t._stutter_mate_pair(mate2=BAD)),
    ("clip_disc", t._clip_disc_twin()),
    ("clip_disc_revcomp", t._clip_disc_twin(disc_mate=t.revcomp(t._C1_COPY))),
    ("clip_disc_anchor_off", t._clip_disc_twin(disc_pos=12647876)),
    ("clip_disc_other_mate", t._clip_disc_twin(disc_mate=BAD)),
    ("clip_disc_other_start", t._clip_disc_twin(disc_mate=t._C1_COPY[9:] + "ACGTTGCAG")),
]
COLS = ["locus", "side", "role", "frag", "r12", "flag", "ref", "pos", "strand", "outer", "mref", "mpos",
        "mstrand", "tlen", "mapq", "cigar", "clip_at", "seq", "qual"]
with open(os.path.join(HERE, "cases.tsv"), "w") as fh:
    fh.write("case\tn_independent\t" + "\t".join(COLS) + "\n")
    for name, rows in CASES:
        n = t.n_ind(rows)
        for r in rows:
            fh.write(f"{name}\t{n}\t" + "\t".join(str(getattr(r, c)) for c in COLS) + "\n")
        print(name, n)
