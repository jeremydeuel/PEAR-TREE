"""cluster/somatic_table.py independent junction fragments: one molecule is one fragment, however it is stored."""
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "cluster"))
import somatic_table  # noqa: E402
from somatic_table import clips_agree, fragments_ok, junction_clip, junction_support, shows_more_than_polya  # noqa: E402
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

    def test_disc_of_a_second_molecule_never_counts(self):
        # Jeremy 2026-12-06: no read of a discordant pair crosses the junction, so it is not a fragment,
        # even when it is another molecule and its inside mate agrees with the clip's insert
        other = ANCHOR[40:] + "ACGTTGCA" * 5                     # another fragment end ...
        inside = JUNCTION_COPY[9:96] + "TGCAACGT" * 8            # ... and a mate that starts elsewhere in the insert
        r = reads(("CLIP", "f1", JUNCTION, ANCHOR), ("DISC", "f2", other, inside))
        self.assertEqual(junction_support(r, CONS, LOC)["c1"][0], 1)
        r = reads(("DISC", "f1", ANCHOR, JUNCTION_COPY), ("DISC", "f2", other, inside))
        self.assertEqual(junction_support(r, CONS, LOC).get("c1", (0, 0))[0], 0)

    def test_one_shared_molecule_end_is_one_molecule(self):
        # Pair41 PD45812b_lo0130 14:89861549 LEFT: byte-identical junction reads with different mates (the
        # copy was joined to another molecule in PCR); and the DISC whose mate starts where the junction
        # read starts, with another fragment end behind it
        other = ANCHOR[40:] + "ACGTTGCA" * 5
        r = reads(("CLIP", "f1", JUNCTION, ANCHOR), ("CLIP", "f2", JUNCTION, other))
        self.assertEqual(junction_support(r, CONS, LOC)["c1"][0], 1)
        r = reads(("CLIP", "f1", JUNCTION, ANCHOR), ("DISC", "f2", other, JUNCTION_COPY))
        self.assertEqual(junction_support(r, CONS, LOC)["c1"][0], 1)

    def test_chimeric_copy_shares_both_ends_not_the_middle(self):
        # Pair41 PD45812b_lo0068 5:24911588 LEFT: the DISC mate starts like the junction read (33 bp) and
        # the DISC read ends like the junction read's mate (2 bp shifted); between the ends the copy carries
        # another Alu (template switch)
        middle = "CATGGCTCACTACAGCCTCGACCTCCTGGGTTCAAGCAATCCTCCCACTTCAGCCTCCCAAGTAGCAGAGACAGGCGCATGCCACCATGCACAGCTAA"
        chimera = (JUNCTION[3:36] + middle + JUNCTION[-30:])[:151]
        anchor_copy = "TTGACCA" * 9 + ANCHOR[66:-2]
        r = reads(("CLIP", "f1", JUNCTION, ANCHOR), ("DISC", "f2", anchor_copy, chimera))
        self.assertEqual(junction_support(r, CONS, LOC)["c1"][0], 1)

    def test_polya_only_end_counts_its_agreeing_molecules(self):
        # Jeremy 2026-12-07: poly-A bases count -- two molecules that reach only into the poly-A tail
        # (A45 and A62, 17 bp apart) agree on 12 bases; the 2 + 1 variant counted such an end once
        g = "G" * 151
        r = reads(("CLIP", "a", POLYA_1, g), ("CLIP", "b", POLYA_2, g), ("CLIP", "c", POLYA_2, g))
        loc = "chr6:98497538-98497543"
        self.assertEqual(junction_support(r, {(loc, "L"): "a" * 45 + TAIL}, loc)["c1"][0], 2)
        somatic_table.POLYA_ONLY_END_IS_ONE = True
        try:
            self.assertEqual(junction_support(r, {(loc, "L"): "a" * 45 + TAIL}, loc)["c1"][0], 1)
        finally:
            somatic_table.POLYA_ONLY_END_IS_ONE = False

    def test_fragments_must_agree_on_twelve_bases(self):
        second = ("ACGTTGCAT" + ANCHOR)[:151]                         # another molecule: both ends elsewhere
        r = reads(("CLIP", "f1", JUNCTION, ANCHOR), ("CLIP", "f2", JUNCTION[9:] + "TCTCCTGCC", second))
        self.assertEqual(junction_support(r, CONS, LOC)["c1"][0], 2)
        # two mismatches and a 1-bp shorter poly-less clip still agree; a clip of other sequence does not
        self.assertTrue(clips_agree("GATTACAGCTTGACCGTTAGC", "GATTACAGGTTGACCCTTAGC"))
        self.assertTrue(clips_agree("GATTACAGCTTGACCGTTAGC", "GATACAGCTTGACCGATAGC"))
        self.assertFalse(clips_agree("GATTACAGCTTGACCGTTAGC", "CTGAATGCCAGTTAGGACTTA"))
        # a clip shorter than 12 bases agrees when all of it matches the longer clip from the junction on
        self.assertTrue(clips_agree("GATTACAGCTT", "GATTACAGCTTGACCGTTAGC"))
        self.assertTrue(clips_agree("GATTA", "GATTACAGCTT"))
        self.assertFalse(clips_agree("GATTTCAGCTT", "GATTACAGCTTGACCGTTAGC"))             # one mismatch
        self.assertFalse(clips_agree("GATT", "GATTACAGCTTGACCGTTAGC"))                    # < 5 bases
        self.assertTrue(clips_agree("A" * 30, "A" * 30))                                 # poly-A bases count ...
        self.assertFalse(shows_more_than_polya("A" * 30))                                # ... but not as an end
        # the tail may differ in length (stutter) when real sequence follows it
        self.assertTrue(clips_agree("A" * 20 + "GATTACAGCTTGACCGTTAGC", "A" * 26 + "GATTACAGCTTGACCGTTAGC"))
        other = JUNCTION[:87].replace("G", "T")[::-1] + JUNCTION[87:]   # same flank, another clip
        r = reads(("CLIP", "f1", JUNCTION, ANCHOR), ("CLIP", "f2", other[9:] + "TCTCCTGCC", second))
        self.assertEqual(junction_support(r, CONS, LOC)["c1"][0], 1)

    def test_polya_counts_once_the_end_shows_more(self):
        # Jeremy 2026-12-07: a second fragment that reaches only into the poly-A tail still counts when
        # another clip of the end shows real sequence behind the tail
        tail = "TTAGGCATCGATTGCA"
        loc = "chr6:98497538-98497543"
        cons = {(loc, "L"): "a" * 45 + TAIL}
        g = "G" * 151
        long_clip = (tail + "A" * 45 + TAIL)[:151]
        r = reads(("CLIP", "a", long_clip, g), ("CLIP", "b", ("A" * 30 + TAIL + "CCGGTTAACC")[:151], g))
        self.assertEqual(junction_support(r, cons, loc)["c1"][0], 2)

    def test_clip_is_found_at_the_junction_in_a_tandem_repeat(self):
        # OO13 chr20:62058926-62058925 RIGHT: the flank is a 60-bp tandem repeat, so its last 15-mer
        # occurs twice in the read; the clip is what follows the LAST copy, not the reference in between
        unit = "TCAGCAAGACCTCAGGAAGGACGGACACAGGTCTACACACCAGGCCACAGACAATGGGGCTCGGGGGCCAACC"
        record = unit[5:] + unit + "caccccccctcc"
        read = unit[20:] + unit + "CCCCCAGTCCCCCACC"
        self.assertEqual(junction_clip(read, "R", record), "CCCCCAGTCCCCCACC")
        noisy = unit[20:] + unit[:20] + "T" + unit[21:40] + "A" + unit[41:] + "CCCCCAGTCCCCCACC"   # read errors
        self.assertEqual(junction_clip(noisy, "R", record), "CCCCCAGTCCCCCACC")
        # and mirrored: an L clip sits in front of the FIRST copy
        record = "ggtgggggactgg" + unit + unit[:-5]
        read = "GGTGGGGGACTGGGGG" + unit + unit[:40]
        self.assertEqual(junction_clip(read, "L", record), "GGTGGGGGACTGGGGG"[::-1])

    def test_cap_is_lifted_when_the_locus_passes(self):
        reason = TAG + " (best c1: L1/R2)"
        self.assertEqual(retier("D", "tier B -> D; " + reason, "", True), ("B", None, "uncapped"))
        self.assertEqual(retier("D", "tier C -> D; " + reason + "; flag: x", "", True), ("C", "flag: x", "uncapped"))
        # another cap keeps the row at D, only this reason goes
        self.assertEqual(retier("D", "tier B -> D; phylo_violating; " + reason, "", True),
                         ("D", "tier B -> D; phylo_violating", "unnoted"))
        self.assertEqual(retier("D", reason, "", True), ("D", None, "unnoted"))
        # not counted (no reads) or still failing: untouched
        self.assertEqual(retier("D", "tier B -> D; " + reason, "", False)[2], "")
        self.assertEqual(retier("D", "tier B -> D; " + reason, reason, False)[2], "")

    def test_two_on_each_end(self):
        self.assertTrue(fragments_ok(2, 2) and fragments_ok(2, 3))
        self.assertFalse(fragments_ok(2, 1) or fragments_ok(4, 0))

    def test_lone_fragment_needs_a_strong_other_end(self):
        """k = 3 (Jeremy, 2026-12-09): a single fragment on one end passes only beside >= 3 on the other.
        Measured over the six SCD donors' validated provirus insertions (1 + 2 .. 1 + 12) against the
        transplant Pairs' ligation artefacts (73 of 77 are exactly 1 + 2)."""
        self.assertEqual(somatic_table.LONE_END_STRONG, 3)
        self.assertTrue(fragments_ok(1, 3) and fragments_ok(3, 1) and fragments_ok(1, 12))
        self.assertFalse(fragments_ok(1, 2) or fragments_ok(2, 1))
        self.assertFalse(fragments_ok(0, 5) or fragments_ok(1, 1))
        try:                                   # 0 = off: the plain both-ends rule
            somatic_table.LONE_END_STRONG = 0
            self.assertFalse(fragments_ok(1, 3))
        finally:
            somatic_table.LONE_END_STRONG = 3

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
        # a junction read starting 7 bp further in is a second molecule; its 16-bp clip is poly-T plus 6
        # bases and agrees with the other clip on 12 bases (poly-T counts, the end shows more than poly-T)
        r = reads(("CLIP", "f1", junction, mate), ("CLIP", "f2", junction[7:] + "ACGTTGC", junk))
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
        shifted = ("ACGTTGCA" + m1)[:151]                            # a second molecule: both ends 8 bp away
        r = reads(("CLIP", "f1", junction, m1), ("CLIP", "f2", "TGCAACGT" + copy[:143], shifted))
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
