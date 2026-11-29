# PEAR-TREE - balanced rearrangement seen from ONE breakpoint (Insertion._balanced_breakpoint_sv)
#
# At a breakpoint of a reciprocal exchange both junctions sit a few bp apart, so discovery pairs
# them into one two-sided "insertion". Its clips are the two SIDES of the partner breakpoint:
# left clip + right clip read as one contiguous stretch of the partner reference. An inserted
# segment is the opposite arrangement (right clip = its start, left clip = its end).
#
# Fixtures are real: PD47703 13:26476066-26476063, a somatic t(9;13) in colony lo0086 that was
# typed `templated/complex insertion (source 9:99742536); RTE: ALU_Y` (Jeremy 2026-11-29), with
# the hs1 chr9 reference around the partner breakpoint; and PD49226 12:3468232-3468234, a
# balanced 374 kb inversion typed as a plain Alu (both partner probes lie in an AluYi6/AluYm1
# pair). No nhmmscan / bowtie2 / pysam / py2bit runtime.
#
# Run with:  python test/test_annotate_balanced_sv.py     (from the repo root)
#        or:  pytest test/test_annotate_balanced_sv.py

import os
import sys
import types
import importlib.util

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, REPO)

try:
    import pysam  # noqa: F401
except Exception:
    sys.modules["pysam"] = types.ModuleType("pysam")

_spec = importlib.util.spec_from_file_location(
    "annotate_v2", os.path.join(REPO, "tools", "annotate_v2.py"))
annotate_v2 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(annotate_v2)
Insertion = annotate_v2.Insertion
VAC = annotate_v2.VariantAnnotationContainer
Insertion._REMAP_LIFT = None        # fixture partner coordinates are used as they are


def _rc(s):
    return s.upper().translate(str.maketrans("ACGT", "TGCA"))[::-1]


class _Genome:
    """Regions {contig: (0-based offset, sequence)}, N around them, '' for an unknown contig."""

    def __init__(self, **regions):
        self.regions = regions

    def fetch(self, contig, start, end):
        contig = contig[3:] if contig.startswith("chr") else contig
        if contig not in self.regions:
            return ""
        off, seq = self.regions[contig]
        start = max(0, start)
        return ''.join(seq[i - off] if off <= i < off + len(seq) else 'N' for i in range(start, end))


def _with_genome(genome, fn):
    saved = Insertion._GENOME
    Insertion._GENOME = genome
    try:
        return fn()
    finally:
        Insertion._GENOME = saved


def _map(pos, mapq, strand):
    return (pos, mapq, [], strand)


# hs1 chr9:106577350-106577650 (0-based start). The breakpoint is ...CCAGAAATAAAA | ACTC |
# ATAAGTTTTAAG...: the left clip ends at ...AAATAAAA, the right clip starts ATAAGTTTT, 4 bp lost.
CHR9 = ("TATAGTTTTCTTGTAGTGTCTTTGTCTGGCTTTTTTAGAGTATGGCAGTACTCCCTGATCTGTGATTTTGCTCTCTGTGGTTTTGCTTTC"
        "CATGGTTTCAGTTACCCGAAGTGGGCTGAGGTTTGATAATCCTAAGTGGAAAATTCCAGAAATAAAAACTCATAAGTTTTAAGTTACAC"
        "GTCACATTCTGAGTAGTGTGATGAAATATTTTGCCATCTTCATCTTGCTCCATTCCTTCGTCCAGCATTTACACTCTATATGCTGCCCA"
        "TCTGTTAGTCAGTCAGCCATCAGTTATCGGAT")
CHR9_OFF = 106577350

T913_LEFT = ("tgggctgaggtttgataatcctaaatggaaaattccagaaataaaa"
             "ATGTACAGCGTATCAATATTAGCTGACCTACCAAATCTGAAAATGCTTAAGTAAAGATAATACACAATAATCTAGTTATATTAAGC"
             "TATATTCGGGATCCATTAAGTAGCCTCATAGTTATAGAAAAGGATAACAAAAAAATTT")
T913_RIGHT = ("CCTGTTGGCTGGGAAACTATCTCTAAACAGGATGTGGTGATTATTTGTGAATGATCATTACTCATTCTGACAACAGATCCTCACTG"
              "CATGCCCAAGGGGACATCCCCTTTTAAACATGCGTATAAAGATGACTCAAGTACGAATAT"
              "ataagttttaagttacacgtcacattctgagtagtgtgatgaaatattttgccatcttcatcttgctccatt")


def _t913(left_maps=(), right_maps=()):
    ins = Insertion("13:26476066-26476063", T913_LEFT, T913_RIGHT)
    ins.left_maps, ins.right_maps = list(left_maps), list(right_maps)
    return ins


def test_pd47703_t_9_13_is_a_balanced_translocation():
    # as annotated: bowtie2 put the LEFT clip on the inverted paralog 2.6 Mb away (not in the
    # fixture) and the RIGHT clip here -- the two remaps alone never look like one breakpoint
    ins = _t913(left_maps=[_map("chr9:109152080-", 31, "-")],
                right_maps=[_map("chr9:106577583+", 33, "+")])
    c = _with_genome(_Genome(**{"9": (CHR9_OFF, CHR9)}), ins.conclusion)
    assert c.startswith("SV_TRANSLOCATION: balanced translocation t(9;13) -> 9:106577512(+)"), c
    assert "4 bp lost at partner" in c and "3 bp lost at site" in c, c
    assert VAC.element_class(c) == "SV_TRANSLOCATION", c


def test_one_remap_is_enough_and_low_mapq_is_noted():
    ins = _t913(right_maps=[_map("chr9:106577583+", 1, "+")])
    c = _with_genome(_Genome(**{"9": (CHR9_OFF, CHR9)}), ins.conclusion)
    assert c.startswith("SV_TRANSLOCATION: balanced translocation t(9;13)"), c
    assert "partner remap MAPQ 1" in c, c


def test_reverse_oriented_partner():
    # the same partner, reverse-complemented in the reference: still a translocation, (-)
    rc = _rc(CHR9)
    ins = _t913(right_maps=[_map("chr9:106577583-", 33, "-")])
    c = _with_genome(_Genome(**{"9": (CHR9_OFF, rc)}), ins.conclusion)
    assert c.startswith("SV_TRANSLOCATION: balanced translocation t(9;13) -> 9:"), c
    assert "(-)" in c, c


def test_same_contig_reverse_is_a_balanced_inversion():
    rc = _rc(CHR9)
    ins = _t913(right_maps=[_map("chr13:106577583-", 33, "-")])
    c = _with_genome(_Genome(**{"13": (CHR9_OFF, rc)}), ins.conclusion)
    assert c.startswith("SV_INVERSION: balanced inversion breakpoint -> 13:"), c
    assert VAC.element_class(c) == "SV_INVERSION", c


def test_local_partner_is_not_called():
    # same contig, within sv_min_distance of the site: left to the local del / dup tests
    ins = _t913(right_maps=[_map("chr13:26476400+", 33, "+")])
    g = _Genome(**{"13": (26476066 - 150, CHR9)})
    assert _with_genome(g, ins._balanced_breakpoint_sv) is None


def test_inserted_segment_is_not_a_breakpoint():
    # a templated insertion of chr9 sequence: the RIGHT clip is the segment's start and the LEFT
    # clip its end, so the clips point into the segment instead of away from one breakpoint
    seg = CHR9[60:260]
    ins = Insertion("13:26476066-26476063",
                    seg[-60:].lower() + T913_LEFT[46:], T913_RIGHT[:146] + seg[:60].lower())
    ins.right_maps = [_map("chr9:106577500+", 60, "+")]
    c = _with_genome(_Genome(**{"9": (CHR9_OFF, CHR9)}), ins.conclusion)
    assert "SV_TRANSLOCATION" not in c and "SV_INVERSION" not in c, c


def test_short_insertion_inside_a_repeat_is_not_a_breakpoint():
    # PD47703 3:48131151-48131152: a germline 14 bp indel inside a reference AluSz. Each clip is
    # the insert plus the OPPOSITE flank, and a paralogous Alu (chr7) carries the 14 bp, so
    # there "left clip + right clip" is contiguous. The clips share the site's own flanks.
    left = ("ccagcactctggaaggccgaggcgggtggat"
            "CACTTGAGGTCCGGAGTTCGAGACCACCCTGACCAACATGGTGAAACTTCGTCTCTACTAAAAATACAAAAATTAGCC")
    right = ("GGTTAACTAAGAAATATTGAGGCCGGGCGCGGTGGCTCACGCCTGTAATCCCAGCACTCTGGAAGGC"
             "cgaggcgggtggatcacttgaggtccggagttcgag")
    chr7 = ("TTCTCACTTGAAATTAAAAGCTTGTTTACTGCTGGCCAGGTGTGGTGGCTCACACCTGTAATCCCAGCACTCTGGAAGGCCGAGGC"
            "GGGTGGATCACCTGAGGTCAGGAGTTCGAGACCAGCCCGGCCAACATGGTGACACCCCATCTCTACTGAAAATA")
    ins = Insertion("3:48131151-48131152", left, right)
    ins.left_maps = [_map("chr7:142568590+", 60, "+")]
    g = _Genome(**{"7": (142568527, chr7)})
    assert _with_genome(g, ins._balanced_breakpoint_sv) is None


# PD49226 12:3468232-3468234 (GRCh37; fixture partner in hs1 remap coordinates, identity lift).
# Partner reference chr12:2991327-2991448 (0-based start) read on the MINUS strand is left clip
# then right clip.
INV_RCLIP = ("GCCTCCTGAGCAGCTGGGACTACAGGTGCCTGCCACCACGACTGGCTAGTTTTTTTGTATTTTTAGTAGAGACAGGGTTTCACCA")
INV_LCLIP = "CTCCACCTCCCAGGCTCATGCCATTCTCCTGCCTCT"
_PAD5 = "GATTACAGCTTGACCGTTAGCATGCAAGTCCGATTGCAGTACCGGTTAACTGGCATGCTAGCTAAGGCTTACGATCGA"
_PAD3 = "TCGGATTCAAGGCTAGCATTCGGAACTTGACGGTCATAGCCTAGGATCGTTACAGGCTAACGTTAGCCAATGGCTTAA"
INV_PARTNER = _PAD5 + _rc(INV_LCLIP + INV_RCLIP) + _PAD3      # forward strand of the partner
_FLANK_L = "ACGTGCATTGCAAGTCCATGGATCTAGGCATTCAGGTCAACTGAGTCCATGACTGA"
_FLANK_R = "TGGCAATCCGTTAGGCTTAACCGGATACTTGCAGGATCCATTGGCAAGTCTAGGAC"


def test_pd49226_balanced_inversion_with_alu_partner():
    ins = Insertion("12:3468232-3468234", INV_LCLIP.lower() + _FLANK_R, _FLANK_L + INV_RCLIP.lower())
    ins.left_maps = [_map("chr12:2991482-", 1, "-")]
    ins.right_maps = [_map("chr12:2991296-", 32, "-")]
    off = 2991327 - len(_PAD5)          # right clip = 0-based [2991327, 2991412) reversed
    c = _with_genome(_Genome(**{"12": (off, INV_PARTNER)}), ins.conclusion)
    assert c.startswith("SV_INVERSION: balanced inversion breakpoint -> 12:2991412(-), 477 kb"), c
    assert VAC.element_class(c) == "SV_INVERSION", c


def test_no_genome_or_no_remap_is_a_noop():
    ins = _t913(right_maps=[_map("chr9:106577583+", 33, "+")])
    assert _with_genome(None, ins._balanced_breakpoint_sv) is None
    assert _with_genome(_Genome(**{"9": (CHR9_OFF, CHR9)}), _t913()._balanced_breakpoint_sv) is None


def test_tandem_repeat_partner_decides_nothing():
    # both probes place more than once in the window (a duplicated partner block)
    ins = _t913(right_maps=[_map("chr9:106577583+", 33, "+")])
    g = _Genome(**{"9": (CHR9_OFF, CHR9 + CHR9)})
    assert _with_genome(g, ins._balanced_breakpoint_sv) is None


if __name__ == "__main__":
    fails = 0
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            try:
                fn()
                print(f"PASS {name}")
            except AssertionError as e:
                fails += 1
                print(f"FAIL {name}: {e}")
    sys.exit(1 if fails else 0)
