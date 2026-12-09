"""cluster/somatic_table.py Alu colinear-junction rule: reference anchor + clip = one contiguous Alu stretch."""
import os
import random
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "cluster"))
from somatic_table import alu_colinear, junction_halves, revcomp, rte_index, sw_local, sw_local_span  # noqa: E402

LIB = rte_index(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "resources", "rte_library"))
ALU = dict((n.split()[0], s) for n, s, _ in LIB)["ALU_Y"].rstrip("A")
rng = random.Random(11)
FLANK = "".join(rng.choice("ACGT") for _ in range(80))


def mutate(s, every):
    """one substitution every `every` bp (a diverged Alu copy)"""
    return "".join(({"A": "C", "C": "G", "G": "T", "T": "A"}[c] if i % every == every // 2 else c)
                   for i, c in enumerate(s))


def call(lclip="", lanchor="", rclip="", ranchor=""):
    loc = "chr1:1000-1010"
    return alu_colinear(loc, {(loc, "L"): lclip.lower() + lanchor, (loc, "R"): ranchor + rclip.lower()}, {}, LIB)


class AluColinear(unittest.TestCase):
    def test_clip_continues_resident_alu(self):
        # L: clip = Alu 40-100, reference anchor = a diverged Alu 100-160 -> one contiguous Alu stretch
        self.assertIn("Alu colinear junction: L", call(lclip=ALU[40:100], lanchor=mutate(ALU[100:160], 9)))

    def test_minus_strand_right_end(self):
        # R end of a minus-strand resident Alu: anchor = revcomp(Alu 150-210), clip = revcomp(Alu 100-150)
        r = call(ranchor=revcomp(mutate(ALU[150:210], 8)), rclip=revcomp(ALU[100:150]))
        self.assertIn("Alu colinear junction: R", r)
        self.assertIn(", -)", r)

    def test_real_insertions_pass(self):
        # unique flank + the insert's 5' start
        self.assertEqual(call(lclip=ALU[:60], lanchor=FLANK[:60]), "")
        # Alu-in-Alu: insert 5' start joined to a resident Alu at an unrelated consensus position
        self.assertEqual(call(lclip=ALU[:60], lanchor=mutate(ALU[200:260], 9)), "")
        # the insert's poly-A against the resident Alu's own 3' end: the consensus carries no poly-A
        self.assertEqual(call(ranchor=FLANK[:60], rclip="A" * 30 + FLANK[40:70]), "")

    def test_short_overhang_needs_identity_on_its_own(self):
        # 14 bp of clip, only half of it Alu: the alignment may run on, but that side is < ALU_COL_ID
        self.assertEqual(call(lclip=mutate(ALU[86:100], 2), lanchor=ALU[100:160]), "")
        self.assertEqual(call(lclip=ALU[90:100], lanchor=ALU[100:160]), "")     # < ALU_COL_SIDE

    def test_junction_halves_and_sw_span(self):
        loc = "x:1-2"
        self.assertEqual(junction_halves({(loc, "L"): "acgtACGGT"}, {}, loc, "L"), ("ACGGT", "ACGT"))
        self.assertEqual(junction_halves({(loc, "R"): "TTGCAcc"}, {}, loc, "R"), ("TTGCA", "CC"))
        self.assertEqual(junction_halves({}, {}, loc, "R"), ("", ""))
        _, qs, qe, ident, path = sw_local_span("GGGG" + ALU[50:90] + "CCCC", ALU)
        self.assertEqual((qs, qe, ident), (4, 44, 1.0))
        self.assertEqual(sw_local("GGGG" + ALU[50:90], ALU)[1:], (40, 1.0))


if __name__ == "__main__":
    unittest.main()
