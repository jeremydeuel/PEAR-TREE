"""Synthetic checks of insertion_review.reconstruct (no patient data): run with
venv/bin/python tests/test_reconstruct.py"""
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from insertion_review import align as A  # noqa: E402
from insertion_review import reconstruct as RC  # noqa: E402
from insertion_review.rte import get_library  # noqa: E402

rng = random.Random(7)
LIB = get_library()
CONS = RC.Consensus(LIB)


def rand(n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def reads_of(seq, n=60, L=150):
    return [seq[i:i + L] for i in (rng.randrange(0, len(seq) - L) for _ in range(n))]


def test_homopolymer_runs():
    r = RC.homopolymer_runs("ACG" + "A" * 20 + "GT" + "T" * 9 + "C")
    assert r == [(3, 23, "A"), (24, 34, "T")], r


def test_extend_and_close():
    up, down = rand(600), rand(600)
    alu = CONS.by_name["ALU_YA5"]["seq"]
    insert = A.revcomp(alu + "A" * 20)                       # antisense Alu: R side sees the poly-T
    allele = up + insert + down
    reads = [A._Prepared(s) for s in reads_of(allele, 400)]
    seed = up[-RC.SEED_FLANK:] + insert[:40]
    C, n, at = RC.extend_right(seed, reads, RC.MAX_INSERT, RC._closer(down, len(seed)))
    assert at is not None, "contig did not reach the downstream flank"
    assert C[RC.SEED_FLANK:at] == insert, "reconstructed insert differs"


def test_join_over_polya():
    r_ins = "T" * 30
    l_ins = "T" * 40 + "GAGACGGAGTCTCGCTCTG"
    assert RC._join_homopolymer(r_ins, l_ins) == "T" * 40 + "GAGACGGAGTCTCGCTCTG"


def test_merge_overlap():
    ins = rand(400)
    assert RC.merge_inserts(ins[:250], ins[180:]) == ins


def test_inversion_event():
    l1 = CONS.by_name["L1HS"]
    inv = A.revcomp(l1["seq"][5200:5400])                  # 5' inverted arm (antisense)
    body = l1["seq"][5420:6019] + "A" * 25                   # sense body + poly-A, 20 bp deleted at the junction
    seq = inv + body
    segs = RC.chain(seq, l1, [(a, b) for a, b, _ in RC.homopolymer_runs(seq)])
    strands = [s["strand"] for s in segs]
    assert strands[:2] == ["-", "+"], segs
    for s in segs:
        s.update(type="element", element="L1HS", start=s["q_start"], end=s["q_end"], observed=True)
    ev = RC._events(segs, l1, "+", {}, {"kind": "TSD", "gap": 12}, {"merged": True})
    assert any(e["type"] == "inversion" for e in ev), [e["text"] for e in ev]


if __name__ == "__main__":
    A.warmup()
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok   ", name)
