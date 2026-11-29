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



def test_polya_runs_keep_element_terminus():
    # antisense L1 3' end as seen from the R junction: poly-T, then revcomp(...GAGTATAAT)
    s = "T" * 28 + "ATTATACTCTAAGTTTCAGG"
    a, b, base = RC.polya_runs(s)[0]
    assert (a, b, base) == (0, 28, "T"), RC.polya_runs(s)
    assert RC.homopolymer_runs(s)[0][1] > 28        # the tolerant run swallows ATTAT


def test_readthrough_past_polyt():
    """PD49227 7:93332958: majority extension stalls at the poly-T because the 3 reads that cross it
    carry 3 different tails (only one is the element; the others are post-homopolymer noise)."""
    up = rand(400)
    l1 = CONS.by_name["L1HS"]["seq"]
    tail_el = A.revcomp(l1[5940:6019])                 # antisense L1HS 3' end
    seed = up[-RC.SEED_FLANK:] + "T" * 24 + "ATTT"     # clip consensus: poly-T + junk
    reads = [A._Prepared(up[-60:] + "T" * 26 + tail_el[:40]),
             A._Prepared(up[-60:] + "T" * 36 + rand(40)),
             A._Prepared(up[-60:] + "T" * 32 + "ATTTTAAAAAATAAAAAATTAAAATTGTTTTATTATAATG")]
    C, n, at = RC.extend_right(seed, reads)
    assert tail_el[:20] not in C                      # the old behaviour: stuck at the run
    C, n, at, info = RC.extend_through(seed, reads, RC.MAX_INSERT, None, CONS.entries)
    assert tail_el[:40] in C, C
    assert info and info[0]["guide"]["element"] == "L1HS" and info[0]["crossing"] == 3, info
    # no consensus hit and no majority: no read-through
    noise = [A._Prepared(up[-60:] + "T" * 30 + rand(40)) for _ in range(3)]
    assert RC._readthrough(seed, noise, CONS.entries) is None



def test_readthrough_unanchored_transduction():
    """PD53374 X:19337972: the poly-A next to the flank (>= 57 bp) is longer than any read can cross
    with an anchor; mates starting inside it carry a 27-bp 3' transduction, the element's own
    poly-A and the L1HS 3' end. Seen from the L contig (reverse-complemented): flank | T... | tail."""
    flank = rand(400)
    l1 = CONS.by_name["L1HS"]["seq"]
    td = "TAACAATAAAATGAGATAAAATCTACT"
    allele_3p = l1[5800:6019] + "A" * 20 + td + "A" * 60      # sense element end, as on the allele
    tail = A.revcomp(allele_3p)                                  # contig orientation: T60 + rc(td) + T20 + rc(L1)
    seed = flank[-RC.SEED_FLANK:] + "T" * 57
    reads = [A._Prepared(flank[-70:] + "T" * 60),                             # anchored, ends inside the run
             A._Prepared(tail[40:40 + 130]), A._Prepared(tail[44:44 + 130]),  # start inside the run
             A._Prepared(tail[70:70 + 150]), A._Prepared(tail[100:100 + 150])]
    C, n, at, info = RC.extend_through(seed, reads, RC.MAX_INSERT, None, CONS.entries)
    assert A.revcomp(td) in C and A.revcomp(l1[5950:6019]) in C, C
    assert info and info[0]["anchored"] is False and info[0]["guide"]["element"] == "L1HS", info
    # a single inside read, or a tail that never reaches a consensus 3' end: nothing joined
    assert RC._readthrough(seed, reads[1:2], CONS.entries) is None
    junk = [A._Prepared("T" * 15 + rand(100)) for _ in range(3)]
    assert RC._readthrough(seed, junk, CONS.entries) is None

def test_main_strand_follows_3p_end():
    l1 = CONS.by_name["L1HS"]
    segs = [{"strand": "-", "q_start": 0, "q_end": 37, "cons_start": 5982, "cons_end": 6019},
            {"strand": "+", "q_start": 100, "q_end": 316, "cons_start": 2976, "cons_end": 3192}]
    assert RC._main_strand([segs]) == "+"            # longest arm
    assert RC._main_strand([segs], l1) == "-"        # the arm at the 3' end fixes the orientation

if __name__ == "__main__":
    A.warmup()
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok   ", name)
