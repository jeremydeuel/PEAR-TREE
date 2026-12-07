"""Beyond-poly-A support counts only EXPLAINED sequence before the 3' poly-A (tools/rte/annotator.py
_beyond_polya), and combine's `beyond_polya` (the poly-A -> flank seam) never feeds the hallmark.

O208 chrX:128433207 (L1HS, + strand): reads 711d.. and the mate 16788be.. carry the L1 3' end
before the poly-A; read 291833.. carries 58 bp of A-rich noise after a 31-A run (UNKNOWN). The
old rule counted all three, and max()'d with combine's seam `gaattg` at depth 3."""
from types import SimpleNamespace

from tools.rte.annotator import RteAnnotator


def seg(kind, q_st, q_en):
    return SimpleNamespace(kind=kind, q_st=q_st, q_en=q_en, qlen=q_en - q_st)


def lay(frag, segs, role="CLIP", seq="ACGT" * 60):
    return SimpleNamespace(role=role, frag_key=frag, segments=segs, seq=seq)


def test_unknown_piece_before_polya_does_not_count():
    layouts = [
        lay(("s", "711d"), [seg("ELEMENT", 0, 30), seg("POLYA", 30, 53), seg("REF", 53, 151)]),
        lay(("s", "16788be"), [seg("ELEMENT", 0, 50), seg("POLYA", 50, 70), seg("REF", 70, 151)], role="MATE"),
        lay(("s", "291833"), [seg("UNKNOWN", 0, 58), seg("POLYA", 58, 89), seg("REF", 89, 151)]),
    ]
    bseq, bsup = RteAnnotator._beyond_polya(SimpleNamespace(layouts=layouts))
    assert bsup == 2
    assert bseq == layouts[0].seq[0:30]


def test_transduced_flank_counts_unknown_alone_gives_nothing():
    td = [lay(("s", "a"), [seg("ELEMENT", 0, 40), seg("FLANK3P", 40, 80), seg("POLYA", 80, 100), seg("REF", 100, 151)])]
    assert RteAnnotator._beyond_polya(SimpleNamespace(layouts=td))[1] == 1
    import random
    rng = random.Random(1)
    junk = [lay(("s", f"r{i}"), [seg("UNKNOWN", 0, 40), seg("POLYA", 40, 70), seg("REF", 70, 151)],
                seq="".join(rng.choice("ACGT") for _ in range(40)) + "A" * 30 + "C" * 81) for i in range(3)]
    assert RteAnnotator._beyond_polya(SimpleNamespace(layouts=junk)) == ("", 0)


def test_unknown_tag_shared_by_two_fragments_counts():
    tag = "GATTACAGGCTTACCGTAGGCATCCTAGGACTTAGC"            # a novel-source 3' transduction tag
    mk = lambda f, pre: lay(("s", f), [seg("UNKNOWN", 0, len(pre)), seg("POLYA", len(pre), len(pre) + 25),
                                       seg("REF", len(pre) + 25, len(pre) + 80)], seq=pre + "A" * 25 + "C" * 55)
    two = [mk("a", tag), mk("b", tag[4:])]
    assert RteAnnotator._beyond_polya(SimpleNamespace(layouts=two))[1] == 2
    noise = [mk("a", tag), mk("b", "AAAAAAATAAAAAATATAAATAAACAAGAAGAAAGTGAAAGAATACACTTAAAAGGAG")]
    assert RteAnnotator._beyond_polya(SimpleNamespace(layouts=noise)) == ("", 0)
