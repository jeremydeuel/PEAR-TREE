"""cluster/somatic_table.py independent junction fragments: one molecule is one fragment, however it is stored."""
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "cluster"))
from somatic_table import junction_support  # noqa: E402
from apply_junction_fragments import TAG, fragment_reasons, retier  # noqa: E402

# PD40315gf 17:8252866-8252839, LEFT end: the junction read of one molecule, stored as a CLIP fragment and
# (2 sequencing errors later, aligned elsewhere) as the MATE of a DISC fragment; the other reads are identical
JUNCTION = ("GCCTCCCAAGTAGCTGGGACTGCAAGCGCCCACTGCCATGCCTGGCTAATTTTTGTATTTTTAGTAGAGACGGGGTTTCACAATGTTGGCTGGAGTGCAATGG"
            "TGAGATCTTAGGTCACTGCAATCTCTGCCTCCTGGGTTCAAGCGATTC")
JUNCTION_COPY = JUNCTION.replace("GCAATGGTGAG", "GCAATTGTGAG").replace("CTGGGTTCAAG", "CTGGGGTCAAG")
ANCHOR = ("TGCCTCCTGGGTTCAAGCGATTCTCCTGCCTCAGCCTCCCGAGTAGCTGGGATTACAGGTGTGTGCCTCCATGCCCGGCTGATTTTTTGTATTTTTAGTAGAGACG"
          "GGGTTTCACCATCTTGGTCAGGCTGGTCTTGAACCTCTGACCTCA")
LOC = "17:8252866-8252839"
CONS = {(LOC, "L"): JUNCTION[:87].lower() + JUNCTION[87:]}

# PD44887g_lo0002 chr6:98497538-98497543, LEFT end: poly-A clips of two molecules (A45 / A62, 17 bp apart),
# read 2 of both is poly-G (no signal)
TAIL = "GAAAATTACTGAAGAAAGTAAAAGACTCTCAATTTGTGATAGTGAATTCTCTATTCCTATCATCTGAAAATTTTACAAGTGAACTTGCCACCCCCTTGGCAGCATC"
POLYA_1 = "A" * 45 + TAIL
POLYA_2 = ("A" * 62 + TAIL)[:151]


def reads(*frags):
    """frags: (role, frag, read, mate) at the LEFT end of colony c1"""
    out = []
    for role, frag, read, mate in frags:
        out.append(("LEFT", role, "c1", frag, "1", read))
        if mate:
            out.append(("LEFT", "MATE", "c1", frag, "2", mate))
    return out


class JunctionFragments(unittest.TestCase):
    def test_clip_and_disc_copy_of_one_molecule(self):
        r = reads(("CLIP", "f1", JUNCTION, ANCHOR), ("DISC", "f2", ANCHOR, JUNCTION_COPY))
        self.assertEqual(junction_support(r, CONS, LOC)["c1"][0], 1)

    def test_disc_of_a_second_molecule_counts(self):
        other = ANCHOR[40:] + "ACGTTGCA" * 5                     # another fragment end: not the same molecule
        r = reads(("CLIP", "f1", JUNCTION, ANCHOR), ("DISC", "f2", other, JUNCTION_COPY))
        self.assertEqual(junction_support(r, CONS, LOC)["c1"][0], 2)

    def test_polya_clips_with_blank_mates_stay_two(self):
        g = "G" * 151
        r = reads(("CLIP", "a", POLYA_1, g), ("CLIP", "b", POLYA_2, g), ("CLIP", "c", POLYA_2, g))
        loc = "chr6:98497538-98497543"
        self.assertEqual(junction_support(r, {(loc, "L"): "a" * 45 + TAIL}, loc)["c1"][0], 2)

    def test_failed_mate_is_unknown_not_a_second_molecule(self):
        # PD41048b_lo0090 chr8:144027970-144027956 LEFT: byte-identical junction reads; read 2 of one copy
        # is poly-G but still has 30 bp of real sequence at its start
        junction = ("GGATTAAATAATCTTTTTTTTTTTGACAGAGCGAGACTCTATCAAAAAAAAAAAGATTATTTTATCAATTGAAACTCGACCCCTTAAACCTTACAC"
                    "AAAAATTAACTCAAGATGGATTAAATACTTAAATGTAAAACCCCAAACAATAAAA")
        mate = ("TATTTTATCAATTGAAACTCGACCCCTTAAACCTTACACAAAAATTAACTCAAGATGGATTAAATAATCTTTTTTTTTTTGACAGAGAGAAACTCT"
                "ATCAAAAAAAAAACGATTATTTTATCAATGTAAACTCGACTGTTTAAACCTTACA")
        junk = ("TATTTTCTCACCCGACACCCCCCCCCCCCCACCCTCCCCCACCCCCAACTCCACACCCATCCAATCCCCCCCCCCCCCTCCCCCCCCCCCCCCCCC"
                "CCCCCACACCCACCCCCCCCCCCCCCCCCCCCCACCCCCCCCCCCCCCCCCCCCC")
        loc = "chr8:144027970-144027956"
        cons = {(loc, "L"): junction[:23].lower() + junction[23:]}
        r = reads(("CLIP", "f1", junction, mate), ("CLIP", "f2", junction, junk))
        self.assertEqual(junction_support(r, cons, loc)["c1"][0], 1)
        other = junction[:23] + junction[30:] + "ACGTTGC"            # a junction read starting 7 bp further in
        r = reads(("CLIP", "f1", junction, mate), ("CLIP", "f2", other, junk))
        self.assertEqual(junction_support(r, cons, loc)["c1"][0], 2)

    def test_mate_with_stutter_indel_is_the_same_mate(self):
        # PD41048b_lo0169 chr1:12648128-12648160 LEFT: read 2 of the two copies differs by an 8-bp (TTCC)n
        # stutter next to its 5' end (right-hand end here); the junction reads differ by one base
        junction = ("GGATCACAAGGTCAGGAGATCAAGACCATCCTGGCTAATTTTTTGTATTTTTAGTAGAGATGGGGTTTCACCATGTTAGCCAGGATGGTCTTGATC"
                    "TCCTGACCTTGTGATCCGCCTGCCTCGGCCTCCCAAAGTGCTGGGATTGCAGGCA")
        m1 = ("GGACTGCTTTTCTTTTAAAGGGCAAATGATGCAATATTTGTCAAGGAGTTTCAACAGCTATTTAAAATTCTGGACCTCAGATCCTTCCTTCCTTCCTT"
              "CCTTCCTTCCTTCCTTCCTTCCTTTCTTTCCTTCTTTCCTTTTTTTTGA")
        m2 = ("CCGCAGCCGGACTGCTTTTCTTTTAAAGGGCAAATGATGCAATATTTGTCAAGGAGTTTCAACAGCTATTTAAAATTCTGGACCTCAGATCCTTCCTT"
              "CCTTCCTTCCTTCCTTCCTTCCTTCCTTCCTTCCTTTCTTTCCTTTTTTTTGA")
        loc = "chr1:12648128-12648160"
        cons = {(loc, "L"): junction[:29].lower() + junction[29:]}
        copy = junction[:11] + "G" + junction[12:]
        r = reads(("CLIP", "f1", junction, m1), ("CLIP", "f2", copy, m2))
        self.assertEqual(junction_support(r, cons, loc)["c1"][0], 1)
        shifted = ("ACGTTGCA" + m1)[:151]                            # a second molecule ending 8 bp away
        r = reads(("CLIP", "f1", junction, m1), ("CLIP", "f2", copy, shifted))
        self.assertEqual(junction_support(r, cons, loc)["c1"][0], 2)

    def test_reason_and_cap(self):
        r = reads(("CLIP", "f1", JUNCTION, ANCHOR), ("DISC", "f2", ANCHOR, JUNCTION_COPY))
        r += [("RIGHT", "CLIP", "c1", f"r{i}", "1", "ACGT" * 10 + "TTAGCA"[i:] + "GATTACA" * 8) for i in range(2)]
        reason, txt = fragment_reasons([LOC, "1:5-9"], CONS, {LOC: r})[LOC]
        self.assertTrue(reason.startswith(TAG))
        self.assertEqual(txt.split(": ")[1][:2], "L1")
        self.assertEqual(retier("B", None, reason)[::2], ("D", "capped"))
        self.assertTrue(retier("B", None, reason)[1].startswith("tier B -> D; " + TAG))
        self.assertEqual(retier("D", "tier C -> D; short clip", reason)[2], "noted")
        self.assertEqual(retier("A", None, reason), ("A", None, ""))


if __name__ == "__main__":
    unittest.main()
