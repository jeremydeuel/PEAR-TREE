"""cluster/somatic_table.py poly-A tract rule: a 'TSD' that is a reference homopolymer (read-through)."""
import os
import random
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "cluster"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from somatic_table import alu_tail, revcomp, rich_tract, rte_clip, rte_index, tract_tsd  # noqa: E402
from tools.rte.genome import FastaGenome  # noqa: E402

LIB = rte_index(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "resources", "rte_library"))
ALU = dict((n, s) for n, s, _ in LIB)["ALU_Y"]
rng = random.Random(7)
UP = "".join(rng.choice("ACGT") for _ in range(300))     # unique flanks (no long runs by chance)
DOWN = "".join(rng.choice("ACGT") for _ in range(300))
UP, DOWN = UP.replace("AAAA", "ACGA").replace("TTTT", "TGCT"), DOWN.replace("AAAA", "ACGA").replace("TTTT", "TGCT")
UP, DOWN = UP[:-1] + "C", "G" + DOWN[1:]          # the tract is exactly A18
OFF = 1000
# reference: flank | A18 | flank; the tract is 0-based [1300, 1318)
GENOME = FastaGenome(records={f"chr1:{OFF}-{OFF + 618}": UP + "A" * 18 + DOWN})


def case(lo, hi, lclip, rclip):
    loc = f"chr1:{lo}-{hi}"
    cons = {(loc, "L"): lclip.lower() + "ACGT", (loc, "R"): "ACGT" + rclip.lower()}
    return tract_tsd(loc, cons, {}, GENOME, LIB)


class Tract(unittest.TestCase):
    def test_tsd_is_tract_capped(self):
        v, note = case(1300, 1318, "TGTTCTTCCCCCCC", "AAAAAAAAGGGGGG")
        self.assertEqual(v, "cap")
        self.assertIn("A18", note)

    def test_tolerance_and_one_end_flag(self):
        self.assertEqual(case(1302, 1316, "CCCCCC", "GGGGG")[0], "cap")
        self.assertEqual(case(1300, 1330, "CCCCCC", "GGGGG")[0], "flag")
        self.assertEqual(case(1250, 1270, "CCCCCC", "GGGGG")[0], "")

    def test_rte_clip_exempts(self):
        # a genuine Alu: one clip is the young-Alu 5' head, the other its poly-A
        self.assertEqual(case(1300, 1318, ALU[:120], "AAAAAAAAAAAA")[0], "")
        # an Alu tail that only starts after extra tract bases still counts (the tract run is stripped)
        self.assertEqual(case(1300, 1318, "CCCCCC", "A" * 6 + ALU[150:280])[0], "")

    def test_short_tract_ignored(self):
        g = FastaGenome(records={f"chr1:{OFF}-{OFF + 608}": UP + "A" * 8 + DOWN})
        loc = "chr1:1300-1308"
        self.assertEqual(tract_tsd(loc, {}, {}, g, LIB)[0], "")

    def test_rte_clip(self):
        self.assertTrue(rte_clip(ALU[40:140], LIB).startswith("ALU"))
        mut = "".join(("G" if c == "A" else c) if i % 9 == 0 else c for i, c in enumerate(ALU[40:140]))
        self.assertTrue(rte_clip(mut, LIB))                       # ~90 % identity still RTE
        self.assertEqual(rte_clip(UP[:100], LIB), "")
        self.assertEqual(rte_clip(ALU[40:60], LIB), "")             # < 25 bp


# reference for the Alu-tail rule: flank | Alu body (old copy, ~12 % diverged) | interrupted A-tract | flank
BODY = "".join(("G" if c == "A" else "A") if i % 8 == 3 else c for i, c in enumerate(ALU.rstrip("A")[:280]))
TAIL = "A" * 8 + "G" + "A" * 12                    # A8GA12: not one homopolymer, tract_tsd() sees only A12
ALU_REF = UP + BODY + TAIL + DOWN                  # tract 0-based [OFF + 580, OFF + 601)
T0, T1 = OFF + 300 + len(BODY), OFF + 300 + len(BODY) + len(TAIL)
ALU_G = FastaGenome(records={f"chr1:{OFF}-{OFF + len(ALU_REF)}": ALU_REF})


class AluTail(unittest.TestCase):
    def test_rich_tract_bridges_interruptions(self):
        self.assertEqual(rich_tract("CC" + TAIL + "CC", 2, 23, "A"), (2, 23))
        self.assertIsNone(rich_tract("CC" + "AAAA" + "CC", 2, 6, "A"))            # no 5-bp seed

    def test_breakpoint_on_tract_end(self):
        self.assertIn("Alu 3' end read-through", alu_tail(f"chr1:{T0}-{T1}", ALU_G, LIB))   # TSD = tract
        self.assertTrue(alu_tail(f"chr1:{T0 - 15}-{T1 + 3}", ALU_G, LIB))                 # right end only, 3 bp off
        self.assertEqual(alu_tail(f"chr1:{T1 + 20}-{T1 + 30}", ALU_G, LIB), "")           # off the tract

    def test_needs_alu_body_upstream(self):
        g = FastaGenome(records={f"chr1:{OFF}-{OFF + len(ALU_REF)}": UP + DOWN[:280] + TAIL + DOWN})
        self.assertEqual(alu_tail(f"chr1:{T0}-{T1}", g, LIB), "")

    def test_t_tract_of_minus_strand_alu(self):
        ref = revcomp(ALU_REF)
        g = FastaGenome(records={f"chr1:{OFF}-{OFF + len(ref)}": ref})
        n = len(ref)
        lo, hi = OFF + n - (T1 - OFF), OFF + n - (T0 - OFF)
        self.assertIn("T-rich", alu_tail(f"chr1:{lo}-{hi}", g, LIB))


if __name__ == "__main__":
    unittest.main()
