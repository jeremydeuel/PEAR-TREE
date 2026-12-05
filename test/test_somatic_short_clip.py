"""cluster/somatic_table.py short-clip cap and the low-allele-fraction exemption (reviewed calls, 2026-12-05)."""
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "cluster"))
from apply_short_clip import retier  # noqa: E402
from somatic_table import het_exempt, short_clip_cap  # noqa: E402


class ShortClip(unittest.TestCase):
    def test_under_15_any_class_any_carriers(self):
        self.assertIn("< 15", short_clip_cap("PROVIRUS_LTR", 14, 200, 1, False))
        self.assertIn("< 15", short_clip_cap("LINE1", 300, 0, 12, True))
        self.assertEqual(short_clip_cap("PROVIRUS_LTR", 15, 200, 1, False), "")

    def test_no_element_class_under_50(self):
        for cls in ("", "unknown", "templated_insertion", "non_RTE_SV", "artefact", "microsatellite"):
            self.assertIn("< 50", short_clip_cap(cls, 49, 120, 1, False), cls)
            self.assertEqual(short_clip_cap(cls, 50, 120, 1, False), "", cls)
        self.assertIn("not annotated", short_clip_cap("", 30, 30, 2, False))
        # other classes are only held to the 15 bp floor
        for cls in ("PROVIRUS_LTR", "SV_DUPLICATION", "SV_INVERSION", "processed_pseudogene"):
            self.assertEqual(short_clip_cap(cls, 20, 20, 1, False), "", cls)

    def test_rte_without_polya_under_30(self):
        self.assertIn("< 30", short_clip_cap("ALU", 29, 80, 1, False))
        self.assertEqual(short_clip_cap("ALU", 30, 80, 1, False), "")
        self.assertEqual(short_clip_cap("ALU", 20, 80, 1, True), "")        # a poly-A exempts
        self.assertEqual(short_clip_cap("LINE1", 18, 20, 1, True), "")

    def test_clade_calls_only_held_to_the_floor(self):
        # PD42191 6:32632447 (10 carriers, clips 23/33, class unknown) and PD44887 chr2:81118431 (6 carriers, LINE1 25/28)
        self.assertEqual(short_clip_cap("unknown", 23, 33, 10, False), "")
        self.assertEqual(short_clip_cap("LINE1", 25, 28, 6, False), "")
        self.assertIn("< 50", short_clip_cap("unknown", 23, 33, 2, False))
        self.assertIn("< 15", short_clip_cap("unknown", 10, 33, 10, False))


class HetExempt(unittest.TestCase):
    def test_both_clips_long_and_enough_alt(self):
        self.assertTrue(het_exempt(50, 300, 5))
        self.assertFalse(het_exempt(49, 300, 5))
        self.assertFalse(het_exempt(50, 300, 4))
        self.assertFalse(het_exempt(0, 0, 40))        # no --insertions-dir: never exempt


HETN = "allele fraction 9/22 below heterozygous (expected 0.62, rho = 0.005, p = 0.042)"


class Retier(unittest.TestCase):
    """cluster/apply_short_clip.py on an existing table row: (tier, note, class, L, R, carriers, polyA, alt)"""

    def test_cap_a_passing_row_keeping_its_flags(self):
        t, n, w = retier("C", "flag: one breakpoint on a reference T12 tract", "unknown", 30, 90, 1, False, 6)
        self.assertEqual((t, w), ("D", "capped"))
        self.assertTrue(n.startswith("tier C -> D; short clip: L30/R90 bp"))
        self.assertTrue(n.endswith("flag: one breakpoint on a reference T12 tract"))
        self.assertEqual(retier(t, n, "unknown", 30, 90, 1, False, 6), (t, n, ""))          # idempotent

    def test_het_only_cap_released(self):
        t, n, w = retier("D", "tier C -> D; " + HETN, "PROVIRUS_LTR", 289, 224, 1, False, 9)
        self.assertEqual((t, w), ("C", "released"))
        self.assertTrue(n.startswith("flag: " + HETN + ", not capped"))
        self.assertEqual(retier(t, n, "PROVIRUS_LTR", 289, 224, 1, False, 9), (t, n, ""))

    def test_het_with_another_cap_stays_d(self):
        note = "tier B -> D; alt reads in 7 non-carrier colonies; " + HETN
        t, n, w = retier("D", note, "LINE1", 80, 90, 1, True, 9)
        self.assertEqual((t, w), ("D", "noted"))
        self.assertTrue(n.startswith("tier B -> D; alt reads in 7 non-carrier colonies; flag: "))

    def test_het_kept_when_not_exempt(self):
        self.assertEqual(retier("D", "tier C -> D; " + HETN, "PROVIRUS_LTR", 40, 224, 1, False, 9)[2], "")
        self.assertEqual(retier("D", "tier C -> D; " + HETN, "PROVIRUS_LTR", 289, 224, 1, False, 4)[2], "")

    def test_originally_d_and_tier_a(self):
        t, n, w = retier("D", "", "", 5, 60, 1, False, 3)
        self.assertEqual((t, w), ("D", "noted"))
        self.assertTrue(n.startswith("short clip: "))
        self.assertEqual(retier("D", HETN, "LINE1", 100, 100, 3, True, 9)[0], "D")          # was D before the cap
        self.assertEqual(retier("A", "", "unknown", 0, 0, 1, False, 1), ("A", "", ""))

    def test_local_origin_note_with_semicolons(self):
        note = "tier C -> D; local origin: L clip 18bp = ref 19:27753476(+, 0 mm, 0 bp away); 5/5 mates within 5000 bp"
        t, n, w = retier("D", note, "SV_DELETION", 18, 60, 2, False, 8)
        self.assertEqual((t, n, w), ("D", note, ""))


if __name__ == "__main__":
    unittest.main()
