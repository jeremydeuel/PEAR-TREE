"""cluster/somatic_table.py local-rearrangement rule: the whole clip is nearby reference (template switch)."""
import os
import random
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "cluster"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from somatic_table import local_rearrangement, revcomp  # noqa: E402
from tools.rte.genome import FastaGenome  # noqa: E402

rng = random.Random(11)
REF = "".join(rng.choice("ACGT") for _ in range(30000))
GENOME = FastaGenome(records={"chr1": REF})
SITE = 15000                                   # 1-based site chr1:15000-15010
LOC = f"chr1:{SITE}-{SITE + 10}"
FAR = "".join(rng.choice("ACGT") for _ in range(80))   # foreign sequence


def run(lclip, rclip, polya=0):
    cons = {(LOC, "L"): lclip.lower() + REF[SITE - 1:SITE + 30], (LOC, "R"): REF[SITE - 30:SITE + 9] + rclip.lower()}
    return local_rearrangement(LOC, cons, {}, GENOME, polya)


class LocalRearrangement(unittest.TestCase):
    def test_inverted_local_copies_excluded(self):
        l = revcomp(REF[17600:17667])           # 2.6 kb away, minus strand
        r = revcomp(REF[2400:2462])             # 12.6 kb away
        self.assertIn("local rearrangement", run(l, r))

    def test_one_mismatch_still_local(self):
        l = REF[12000:12120]                    # 1 / 120 bp = 0.8 % <= LR_MAX_MM
        l = l[:40] + ("A" if l[40] != "A" else "C") + l[41:]
        self.assertTrue(run(l, ""))

    def test_foreign_piece_keeps_it(self):
        self.assertEqual(run(REF[12000:12080], FAR), "")

    def test_junction_flank_only_is_not_enough(self):
        self.assertEqual(run(REF[SITE - 60:SITE - 1], ""), "")      # TSD / flank right at the site

    def test_beyond_window(self):
        g = FastaGenome(records={"chr1": REF + "".join(rng.choice("ACGT") for _ in range(30000))})
        cons = {(LOC, "L"): REF[29000:29080].lower()}
        self.assertTrue(local_rearrangement(LOC, cons, {}, g, 0))   # 14 kb: inside
        far = f"chr1:{SITE - 9000}-{SITE - 8990}"
        cons = {(far, "L"): REF[29000:29080].lower()}
        self.assertEqual(local_rearrangement(far, cons, {}, g, 0), "")   # 23 kb: outside

    def test_long_polya_and_mismatch_rate_exempt(self):
        self.assertEqual(run(REF[12000:12080], "", polya=45), "")
        noisy = "".join(("G" if c != "G" else "T") if i % 30 == 5 else c for i, c in enumerate(REF[12000:12120]))
        self.assertEqual(run(noisy, ""), "")    # ~3 % mismatch: a paralog, not a copy

    def test_well_supported_local_sv_kept(self):
        l, r = revcomp(REF[17600:17667]), revcomp(REF[2400:2462])
        cons = {(LOC, "L"): l.lower(), (LOC, "R"): r.lower()}
        self.assertTrue(local_rearrangement(LOC, cons, {}, GENOME, 0, 3))
        self.assertEqual(local_rearrangement(LOC, cons, {}, GENOME, 0, 4), "")

    def test_short_or_homopolymer_clip_ignored(self):
        self.assertEqual(run(REF[12000:12025], ""), "")      # 25 bp < LR_MIN_BP
        self.assertEqual(run("A" * 30, ""), "")


if __name__ == "__main__":
    unittest.main()
