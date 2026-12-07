"""Tests for insertion_review.align / insertion_review.rte.

Runs under pytest, or as a plain script (no pytest in the venv):
    venv/bin/python tests/test_align.py
"""
import gzip
import random
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from insertion_review import align as A  # noqa: E402
from insertion_review import rte as R  # noqa: E402
from insertion_review.config import DEFAULT  # noqa: E402

A.warmup()
_rng = random.Random(42)
REF = "".join(_rng.choice("ACGT") for _ in range(20_000))
CONS = {n: s for n, _, s in R.read_fasta(DEFAULT.rte_library / "consensus.fa")}
PD51635_FQ = Path("/Users/jeremy/Documents/hsc_results/PD51635/PD51635.fq.gz")


def _mutate(seq, every=25):
    out = list(seq)
    for i in range(7, len(out), every):
        out[i] = {"A": "C", "C": "G", "G": "T", "T": "A"}.get(out[i], "A")
    return "".join(out)


def test_exact():
    q = REF[5000:5150]
    a = A.sw_align(q, REF)
    assert (a.r_start, a.r_end, a.q_start, a.q_end, a.strand) == (5000, 5150, 0, 150, "+")
    assert a.cigar == "150=" and a.identity == 1.0 and a.score == 300
    assert a.match == "|" * 150 and a.q_aln == a.r_aln == q


def test_mismatch():
    q = REF[3000:3100]
    q = q[:50] + {"A": "C", "C": "A", "G": "T", "T": "G"}[q[50]] + q[51:]
    a = A.sw_align(q, REF)
    assert a.cigar == "50=1X49=" and a.mismatches == 1 and a.match[50] == "."
    assert a.score == 99 * 2 - 3 and abs(a.identity - 0.99) < 1e-9


def test_deletion_and_insertion():
    q = REF[8000:8050] + REF[8053:8150]          # 3 bp deleted from the query
    a = A.sw_align(q, REF)
    assert a.cigar == "50=3D97=" and a.gaps == 3 and a.r_start == 8000 and a.r_end == 8150
    assert a.q_aln[50:53] == "---"
    q2 = REF[8000:8050] + "GT" + REF[8050:8150]  # 2 bp inserted
    b = A.sw_align(q2, REF)
    assert "2I" in b.cigar and b.r_aln.count("-") == 2 and b.q_end - b.q_start == 152


def test_reverse_strand():
    q = A.revcomp(REF[12000:12120])
    a = A.sw_align(q, REF)
    assert a.strand == "-" and (a.r_start, a.r_end) == (12000, 12120)
    assert (a.q_start, a.q_end) == (0, 120) and a.q_aln == REF[12000:12120]
    # partial reverse hit: q coords are on the ORIGINAL query
    junk = "".join(_rng.choice("ACGT") for _ in range(40))
    a2 = A.sw_align(junk + q, REF)
    assert a2.strand == "-" and a2.q_start >= 35 and a2.q_end == 160
    assert A.sw_align(q, REF, both_strands=False).score < a.score


def test_N_handling():
    q = REF[1000:1080]
    q = q[:40] + "N" + q[41:]
    a = A.sw_align(q, REF)
    assert a.cigar == "40=1X39=" and a.score == 79 * 2 + A.N_SCORE


def test_glocal_vs_local():
    junk = "GGGGGGGGCC"
    q = junk + REF[6000:6060] + junk
    loc = A.sw_align(q, REF, mode="local")
    glo = A.sw_align(q, REF, mode="glocal")
    assert loc.q_start >= 4 and loc.q_end <= 76 and abs(loc.r_start - 6000) <= 6
    assert glo.q_start == 0 and glo.q_end == len(q)          # query end-to-end
    assert glo.score < loc.score
    cols = sum(1 for c in glo.q_aln if c != "-")
    assert cols == len(q)


def test_map_to_window_unique_and_duplicate():
    q = REF[4000:4150]
    hits = A.map_to_window(q, REF, 100_000)
    assert hits[0]["start"] == 104_000 and hits[0]["end"] == 104_150
    assert hits[0]["second_best_score"] < 60          # random sequence: no alternative
    dup = REF[:15000] + A.revcomp(_mutate(q, 30)) + REF[15000:]
    hits = A.map_to_window(q, dup, 0)
    assert len(hits) >= 2
    assert hits[0]["start"] == 4000 and hits[1]["strand"] == "-" and hits[1]["start"] == 15000
    assert hits[0]["second_best_score"] == hits[1]["score"]
    # hits are non-overlapping
    iv = sorted((h["start"], h["end"]) for h in hits)
    assert all(a[1] <= b[0] for a, b in zip(iv, iv[1:]))
    # identity filter
    assert all(h["identity"] >= 0.85 for h in hits)


def test_map_to_window_speed():
    q = REF[9000:9150]
    times = []
    for _ in range(10):
        t = time.perf_counter()
        A.map_to_window(q, REF, 0)
        times.append(time.perf_counter() - t)
    times.sort()
    assert times[5] < 0.06, times                       # target ~20 ms; loose for CI noise


LIB = R.get_library()


def test_rte_l1hs_slice():
    q = _mutate(CONS["L1HS"][3000:3200], 40)
    for rc in (False, True):
        b = LIB.best_fit(A.revcomp(q) if rc else q)
        c = b["consensus"]
        assert b["family"] == "L1"
        assert c["name"] == "L1HS" and c["strand"] == ("-" if rc else "+")
        assert abs(c["ref_start"] - 3000) <= 3 and abs(c["ref_end"] - 3200) <= 3
        assert any(lm["name"] == "ORF2" for lm in c["landmarks"])
        assert c["identity"] > 0.95


def test_rte_aluya5_slice():
    q = CONS["ALU_YA5"][120:281] + "A" * 30
    b = LIB.best_fit(q)
    assert b["family"] == "Alu" and b["strand"] == "+"
    assert b["consensus"]["name"] == "ALU_YA5" and b["consensus"]["ref_start"] == 120
    assert b["polyA"] and b["polyA"]["base"] == "A" and b["polyA"]["end"] == "end"
    b2 = LIB.best_fit(A.revcomp(q))
    assert b2["strand"] == "-" and b2["consensus"]["name"] == "ALU_YA5"
    assert b2["polyA"]["base"] == "T" and b2["local"]["q_start"] >= 28
    # display alignment is glocal: the whole clip, poly-T included
    assert b2["mode"] == "glocal" and b2["q_start"] == 0 and b2["q_end"] == len(q)


def test_rte_polya_clip():
    b = LIB.best_fit("A" * 30 + "G" + "A" * 25)
    assert b["library"] == "polyA" and b["strand"] == "+"
    b = LIB.best_fit("T" * 45)
    assert b["library"] == "polyA" and b["strand"] == "-"


def test_rte_no_hit():
    junk = "".join(random.Random(3).choice("ACGT") for _ in range(120))
    assert LIB.best_fit(junk) is None


def test_rte_speed():
    q = _mutate(CONS["L1HS"][5000:5200], 30)
    t = time.perf_counter()
    LIB.best_fit(q)
    assert time.perf_counter() - t < 1.0
    q150 = _mutate(CONS["ALU_Y"][10:160], 30)
    t = time.perf_counter()
    b = LIB.best_fit(q150, top=1, fast=True)
    assert time.perf_counter() - t < 0.1 and b["family"] == "Alu"


def test_rte_real_clip():
    """PD51635 chr1:80885843-80885852 :R clip — pipeline calls 'polyA <- AluYa5 +'."""
    if not PD51635_FQ.exists():
        return
    seq = None
    with gzip.open(PD51635_FQ, "rt") as fh:
        for line in fh:
            if line.startswith("@chr1:80885843-80885852:R"):
                seq = next(fh).strip()
                break
    assert seq
    b = LIB.best_fit(seq)
    assert b["family"] == "Alu" and b["consensus"]["name"] == "ALU_YA5"
    assert b["identity"] > 0.95 and b["confident"]


if __name__ == "__main__":
    fails = 0
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            t = time.perf_counter()
            try:
                fn()
                print(f"ok    {name}  ({(time.perf_counter() - t) * 1000:.0f} ms)")
            except Exception as e:  # noqa: BLE001
                fails += 1
                print(f"FAIL  {name}: {type(e).__name__}: {e}")
    sys.exit(1 if fails else 0)
