"""cluster/somatic_table.py homopolymer-site rule: a breakpoint inside a reference single-base run."""
import os
import random
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "cluster"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from somatic_table import HOMO_MIN, HOMO_WINDOW, homopolymer_site  # noqa: E402
from tools.rte.genome import FastaGenome  # noqa: E402

rng = random.Random(11)


def flank(n):
    s = "".join(rng.choice("ACGT") for _ in range(n))
    for b in "ACGT":                       # no run >= 4 by chance
        s = s.replace(b * 4, b * 2 + ("A" if b != "A" else "C") + b)
    return s


UP, DOWN = flank(300), flank(300)
UP, DOWN = UP[:-1] + "C", "G" + DOWN[1:]
OFF = 1000
# reference: flank | T14 | flank; the run is 0-based [1300, 1314)
GENOME = FastaGenome(records={f"chr1:{OFF}-{OFF + 614}": UP + "T" * 14 + DOWN})


class Homopolymer(unittest.TestCase):
    def test_breakpoint_on_the_run(self):
        note = homopolymer_site("chr1:1305-1310", GENOME)
        self.assertIn("T14", note)
        self.assertIn("chr1:1301-1314", note)

    def test_run_next_to_a_breakpoint(self):
        # the run starts 4 bp right of the right breakpoint: 11 of its bp are inside the window
        self.assertTrue(homopolymer_site("chr1:1280-1296", GENOME))
        # a deletion-type locus (start > end) is judged the same way
        self.assertTrue(homopolymer_site("chr1:1296-1280", GENOME))

    def test_run_mostly_outside_the_window(self):
        # the right breakpoint 6 bp left of the run: only 15 - 6 = 9 run bp in the window
        self.assertEqual(homopolymer_site("chr1:1250-1294", GENOME), "")
        self.assertEqual(homopolymer_site("chr1:1200-1220", GENOME), "")

    def test_short_run_ignored(self):
        g = FastaGenome(records={f"chr1:{OFF}-{OFF + 600 + HOMO_MIN - 1}": UP + "A" * (HOMO_MIN - 1) + DOWN})
        self.assertEqual(homopolymer_site("chr1:1302-1304", g), "")

    def test_no_genome_or_bad_locus(self):
        self.assertEqual(homopolymer_site("chr1:1305-1310", None), "")
        self.assertEqual(homopolymer_site("not-a-locus", GENOME), "")
        self.assertEqual(HOMO_WINDOW, 15)


if __name__ == "__main__":
    unittest.main()
