"""cluster/somatic_table.py fold-back rule: both clips begin with an inverted copy of the flank."""
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "cluster"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from somatic_table import foldback_ends, revcomp  # noqa: E402
from tools.rte.genome import FastaGenome  # noqa: E402

# hg38 chr2:124777166-124777285 (1-based), PD41048b_lo0095: the 18-bp inverted repeat
# AATGTTT GAAA AAACATT; LEFT junction 124777237, RIGHT 124777233
SITE = ("AGAACACCTGGGTTTGTCCCTAGCACCAGTGATCCACAAAATCAGGTTCTTGTAGCTTGAAAATGTTTGAAAAAACATTGGTTCTGTTTTTATATTCAGG"
        "AAAAGTGAGTGATTAAATCA")
OFF = 124777165
GENOME = FastaGenome(records={"chr2": "G" * OFF + SITE + "C" * 300})
LOC = "chr2:124777237-124777233"
L_REF = "AAACATTGGTTCTGTTTTTATATTCAGG"            # reference right of the LEFT junction (first aligned base 124777238)
R_REF = "CAGGTTCTTGTAGCTTGAAAATGTTT"              # reference left of the RIGHT junction


def run(lclip, rclip):
    cons = {(LOC, "L"): lclip.lower() + L_REF, (LOC, "R"): R_REF + rclip.lower()}
    return foldback_ends(LOC, cons, {}, GENOME)


class Foldback(unittest.TestCase):
    def test_site_is_where_the_test_thinks(self):
        self.assertEqual(GENOME.fetch("chr2", 124777237, 124777237 + len(L_REF)), L_REF)
        self.assertEqual(GENOME.fetch("chr2", 124777233 - len(R_REF), 124777233), R_REF)

    def test_pd41048_both_ends(self):
        # combined.txt.gz verbatim: the R consensus runs on into 8 bases of a third read
        self.assertEqual(run("accaatgttttttc", "tttcaaacattttctctgtttt"), {"L": 14, "R": 14})

    def test_left_prefix_is_the_clip_end(self):
        self.assertEqual(run("ggccgggcgc" + "accaatgttttttc", ""), {"L": 14})

    def test_real_clips_and_direct_copies_kept(self):
        alu = "GGCCGGGCGCGGTGGCTCACGCCTGTAATCC"
        self.assertEqual(run(revcomp(alu), alu), {})
        self.assertEqual(run("", "GAAAATGTTTGAAA" + alu), {}, "direct (tandem) copy of the flank")
        self.assertEqual(run("", "tttcaaacatt" + alu), {}, "11 bp: below FOLDBACK_MIN_BP")

    def test_low_complexity_never_judged(self):
        g = FastaGenome(records={"chr2": "G" * OFF + "ACGT" * 10 + "T" * 30 + "ACGT" * 10 + "C" * 50})
        loc = f"chr2:{OFF + 60}-{OFF + 60}"
        cons = {(loc, "R"): "ACGTACGT" + "a" * 20}
        self.assertEqual(foldback_ends(loc, cons, {}, g), {})

    def test_no_genome(self):
        self.assertEqual(foldback_ends(LOC, {(LOC, "R"): R_REF + "tttcaaacattttc"}, {}, None), {})


if __name__ == "__main__":
    unittest.main()
