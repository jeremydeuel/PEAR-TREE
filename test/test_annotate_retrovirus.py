# PEAR-TREE - retroviral-integration annotation test
#
# Covers tools/rte/retrovirus.py and its hook in tools/annotate_v2.py: exogenous retroviruses
# (HIV-1/2, HTLV-1..4) and named HERV-K (HML-2) proviruses (K108/K113/K103).
#
# The panel used here is SYNTHETIC - deterministic pseudo-random "provirus" sequences, not real
# viral genomes - because what is being tested is the gating logic (terminus anchoring, TSD
# length, identity floors, the naming margin), which is sequence-agnostic. The one piece of real
# sequence is an SVA clip from the 9x10 benchmark, used as a negative control: SVA's SINE-R
# region is HERV-K-LTR-derived and really does score LTR5_Hs in Dfam (see the fixture in
# test_annotate_sva.py), so "a clip with HERV-K-ish homology must NOT be called HERV-K" is the
# exact false-positive this channel could cause - and because _retrovirus_conclusion() runs
# BEFORE _sva_conclusion(), such a false positive would silently steal SVA calls from the frozen
# 9x10 benchmark.
#
# Run with:  python test/test_annotate_retrovirus.py     (from the repo root)
#        or:  pytest test/test_annotate_retrovirus.py

import os
import random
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
CONFIG = annotate_v2.CONFIG

from tools.rte import retrovirus as RV   # noqa: E402


# --------------------------------------------------------------------------- synthetic panel
def _seq(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


# Two exogenous viruses with different integrase TSD lengths, plus three mutually-similar HML-2
# proviruses: K113 and K108 differ from each other by scattered substitutions (so a short clip
# cannot tell them apart - exactly the real situation), K103 is a distinct sequence.
HIV1 = _seq(2000, 1)
HTLV1 = _seq(2000, 2)
K113 = _seq(2000, 3)


def _mutate(s, every, seed):
    """Substitute every `every`-th base - a mutually-similar paralogue."""
    r = random.Random(seed)
    out = list(s)
    for i in range(0, len(out), every):
        out[i] = r.choice([b for b in "ACGT" if b != out[i]])
    return "".join(out)


K108 = _mutate(K113, 40, 4)        # ~97.5% identical to K113 over its whole length
K103 = _seq(2000, 5)

PANEL_FA = "\n".join([
    f">HIV-1|K03455|kind=exogenous|tsd=5|desc=HIV-1 test\n{HIV1}",
    f">HTLV-1|J02029|kind=exogenous|tsd=6|desc=HTLV-1 test\n{HTLV1}",
    f">HERVK-K113|AY037928|kind=hervk|tsd=6|desc=K113 test\n{K113}",
    f">HERVK-K108|AF164610|kind=hervk|tsd=6|desc=K108 test\n{K108}",
    f">HERVK-K103|AF164614|kind=hervk|tsd=6|desc=K103 test\n{K103}",
])
PANEL = RV.Panel(RV.parse_panel(PANEL_FA), seed=RV.DEFAULTS["seed"])


def _rc(s):
    return RV.rc(s)


def _junctions(provirus, tsd=5, left_bp=60, right_bp=60, contig="chr1", pos=1000):
    """A junction pair for an integration of `provirus`, in the combined.txt.gz case encoding.

    Coordinate model (tools/rte/hallmarks.py): the LEFT junction string is clip(lower) +
    reference(UPPER) from L, the RIGHT is reference(UPPER) to R then clip(lower), and
    `allele = ref[..R) + INSERT + ref[L..)`, so a target-site duplication is R - L and the title
    is contig:L-R with R - L = tsd.

    Follow that model carefully, because it is the opposite of the intuitive reading: the RIGHT
    junction read runs ref[..R) into the START of the insert, so the right clip is the provirus
    5' terminus; the LEFT junction read runs the END of the insert into ref[L..), so the left
    clip is the provirus 3' terminus. Either way the two clips anchor at DIFFERENT termini of
    the same reference, which is the two-junction signature classify() looks for -- and because
    classify() matches both orientations against both termini it is insensitive to this
    convention, which is deliberate (the fold-back and SPEC-8 gates both shipped bugs from
    assuming it). _provirus_conclusion()'s motif test is NOT insensitive to it, so getting it
    right here is what lets the precedence test exercise both detectors."""
    flank = _seq(60, 99)
    left = provirus[-left_bp:].lower() + flank.upper()     # insert END  -> 3' terminus
    right = flank.upper() + provirus[:right_bp].lower()    # insert START -> 5' terminus
    title = f"{contig}:{pos}-{pos + tsd}"
    return title, left, right


def _make(title, left, right, panel=PANEL):
    ins = Insertion(title, left, right)
    Insertion.retrovirus = panel
    return ins


def _conclusion(ins):
    return ins.conclusion()


def _cls(concl):
    return annotate_v2.VariantAnnotationContainer.element_class(concl)


# --------------------------------------------------------------------------- the tests
def test_hiv1_two_junction_integration():
    """A clean HIV-1 integration: both termini anchored, 5 bp TSD -> ERV_exogenous."""
    c = _conclusion(_make(*_junctions(HIV1, tsd=5)))
    assert c.startswith("exogenous retrovirus HIV-1 ("), c
    assert "both junctions" in c, c
    assert "TSD 5 bp" in c, c
    assert _cls(c) == "ERV_exogenous", c


def test_htlv1_six_bp_tsd():
    """HTLV-1 integrase duplicates 6 bp, and the panel's per-virus tsd= is what is enforced."""
    c = _conclusion(_make(*_junctions(HTLV1, tsd=6)))
    assert c.startswith("exogenous retrovirus HTLV-1 ("), c
    assert _cls(c) == "ERV_exogenous", c


def test_wrong_tsd_length_is_rejected():
    """The same HIV-1 clips with a 40 bp site duplication are not an HIV integration: the
    integrase's TSD length is a hallmark, not decoration. Falls through to the ordinary logic."""
    c = _conclusion(_make(*_junctions(HIV1, tsd=40)))
    assert "retrovirus" not in c, c
    assert _cls(c) != "ERV_exogenous", c


def test_internal_match_is_rejected():
    """A clip from the MIDDLE of the provirus is not an integration junction - that is a
    contaminating viral read or a chimeric library artefact. Only a terminus-anchored clip
    counts, which is the gate doing most of the specificity work."""
    mid = HIV1[800:860]
    flank = _seq(60, 98)
    title = "chr1:1000-1005"
    left = mid.lower() + flank.upper()
    right = flank.upper() + HIV1[900:960].lower()
    c = _conclusion(_make(title, left, right))
    assert "retrovirus" not in c, c


def test_one_sided_integration_is_called_and_labelled():
    """Only one junction produced a usable clip (the common real-data case). Allowed by default,
    but the label says so rather than implying both breakpoints were seen."""
    title, left, right = _junctions(HIV1, tsd=5)
    right = _seq(60, 97).upper() + _seq(40, 96).lower()   # unrelated clip on the right
    c = _conclusion(_make(title, left, right))
    assert c.startswith("exogenous retrovirus HIV-1 ("), c
    assert "both junctions" not in c, c


def test_one_sided_can_be_switched_off():
    title, left, right = _junctions(HIV1, tsd=5)
    right = _seq(60, 97).upper() + _seq(40, 96).lower()
    conf = dict(CONFIG['annotate'].get('retrovirus') or {})
    conf['allow_one_sided'] = False
    call = RV.classify(Insertion._split_inserts(left, right)[0],
                       Insertion._split_inserts(left, right)[1], 5, PANEL, conf)
    assert call is None


def _mutate_random(s, rate, seed):
    """Substitute bases at independent random positions - how a quasi-species actually diverges
    from the reference isolate (unlike _mutate's periodic substitution, which is the adversarial
    worst case for a k-mer seed: at period k no exact seed survives anywhere)."""
    r = random.Random(seed)
    out = list(s)
    for i in range(len(out)):
        if r.random() < rate:
            out[i] = r.choice([b for b in "ACGT" if b != out[i]])
    return "".join(out)


def test_diverged_isolate_still_called():
    """The patient's virus is a quasi-species, not the reference isolate: ~6% divergence over
    the anchor must still be called (the exogenous identity floor is deliberately loose)."""
    div = _mutate_random(HIV1, 0.06, 7)
    title, left, right = _junctions(div, tsd=5)
    c = _conclusion(_make(title, left, right))
    assert c.startswith("exogenous retrovirus HIV-1 ("), c


def test_periodic_worst_case_divergence_documented():
    """The adversarial case the seed length cannot cover: substitutions at exactly the seed
    period leave no exact seed anywhere, so the clip is missed. Pinned as a KNOWN LIMIT rather
    than silently tolerated - a seed-and-extend matcher cannot see through it, and the fix if it
    ever matters in real data is a gapped aligner, not a shorter seed."""
    div = _mutate(HIV1, RV.DEFAULTS['seed'], 7)
    assert PANEL.match(div[:60]) == []


def test_unrelated_sequence_is_not_called():
    """A high-complexity insertion that is not viral at all must not be called. It keeps its
    ordinary conclusion (here: an unmapped complex insertion)."""
    title, left, right = _junctions(_seq(2000, 42), tsd=5)
    c = _conclusion(_make(title, left, right))
    assert "retrovirus" not in c and "HERV-K" not in c, c


def test_hervk_near_identical_clip_is_named():
    """A long, essentially exact clip of K103 - which is NOT similar to the other two panel
    proviruses - can be named."""
    title, left, right = _junctions(K103, tsd=6, left_bp=150, right_bp=150)
    c = _conclusion(_make(title, left, right))
    assert c.startswith("HERV-K HML-2 HERVK-K103 ("), c
    assert _cls(c) == "HERVK_HML2", c


def test_hervk_indistinguishable_copies_stay_unnamed():
    """K113 and K108 differ by scattered substitutions. A SHORT clip spanning too few of the
    distinguishing positions cannot single one out, so the call must degrade to `unnamed`
    instead of guessing - the honest outcome, and the reason a named call is rare."""
    title, left, right = _junctions(K113, tsd=6, left_bp=30, right_bp=30)
    c = _conclusion(_make(title, left, right))
    assert c.startswith("HERV-K HML-2 unnamed ("), c
    assert "copies indistinguishable here" in c, c
    assert _cls(c) == "HERVK_HML2", c


def test_hervk_sub_99_identity_is_not_named():
    """Above the HML-2 floor but below the naming bar: called as HML-2, never named. `exact` was
    the explicit requirement for a named provirus."""
    div = _mutate(K103, 50, 8)       # ~2% divergence: >95% (called) but <99% (not named)
    title, left, right = _junctions(div, tsd=6, left_bp=150, right_bp=150)
    c = _conclusion(_make(title, left, right))
    assert c.startswith("HERV-K HML-2 unnamed ("), c


# --- the false positive that would actually hurt: a real SVA clip ---------------------------
# SVA's 3' SINE-R region is derived from a HERV-K LTR and scores LTR5_Hs in Dfam (32.7 bits on
# this very clip, per test_annotate_sva.py's fixture). Because _retrovirus_conclusion() is
# consulted BEFORE _sva_conclusion(), a loose HERV-K matcher here would silently convert real
# SVA calls into HERV-K ones and regress the frozen 9x10 benchmark. This is the guard.
SVA_LEFT = (
    "gaacaaaggtctctggttttcctaggcagaggaccctgcggccttggccttccgcagtgtttgtgtccctg"
    "GGTGGGTTTTTCTTTTAAACCCTCTGATTCACAAGTACTGAAGCCAGGAGAGTTTGCTCTGACCTTAGTCC"
    "TTCCCCCAACCCCCAGAGCACCATGCCCGGCTCTGTCCCTTTGCCAATTCAAAGCACCTGCCGCAACAGATGGCA")
SVA_RIGHT = (
    "GCTTCCCGGAAGCACTCCATGCACACCGCCGTCAGCTTCACCACGCTCTCGGCCAGCGGCACCAGGTTCAGG"
    "ATGGCCCCAAATGGCTGCGCTCCCATGGAAAGACAGAGGGCGCTCAGCCACCTTACCAGGTGGGTTTTTCTTTT"
    "tttttttttttttttttttttacggggggaagttttatttcaggaaat")


def test_real_sva_clip_is_not_called_hervk():
    """With the panel loaded, a real SVA junction still classifies as SVA."""
    ins = _make("chr17:78175213-78175219", SVA_LEFT, SVA_RIGHT)
    ins.left_dfams = [_dfam("SVA_E", 61.6, "-"), _dfam("LTR5_Hs", 32.7, "-")]
    c = ins.conclusion()
    assert _cls(c) == "SVA", c
    assert "HERV-K" not in c, c


def _dfam(model, bits, strand="-"):
    line = [model, "ACC", "target", str(bits), "1e-10", "0.0",
            "1", "100", strand, "1", "100", "1", "100", "1400", "desc"]
    return annotate_v2.Dfam_Annotation(line)


def test_provirus_and_its_solo_ltr_pool_under_one_identity():
    """Regression: the builder emits a provirus AND its solo LTR, and a provirus starts with its
    5' LTR / ends with its 3' LTR -- so an integration junction matches both records with an
    IDENTICAL score. Grouping by record let the solo LTR win the tie and the call read
    `exogenous retrovirus HIV-1-LTR`. They must pool under the virus, and the label must name
    the virus."""
    fa = (f">HIV-1|K03455|kind=exogenous|tsd=5|desc=p\n{HIV1}\n"
          f">HIV-1-LTR|K03455|kind=exogenous|tsd=5|desc=l\n{HIV1[:600]}")
    panel = RV.Panel(RV.parse_panel(fa), seed=RV.DEFAULTS['seed'])
    c = _conclusion(_make(*_junctions(HIV1, tsd=5), panel=panel))
    assert c.startswith("exogenous retrovirus HIV-1 ("), c
    assert "HIV-1-LTR" not in c, c


def test_solo_ltr_only_match_is_labelled():
    """When ONLY the solo-LTR reference matched (the LTR-LTR-recombinant HERV-K configuration),
    the label says so rather than implying a whole provirus was seen."""
    solo = _seq(900, 11)
    fa = f">HERVK-K103-LTR|AF164614|kind=hervk|tsd=6|desc=l\n{solo}"
    panel = RV.Panel(RV.parse_panel(fa), seed=RV.DEFAULTS['seed'])
    c = _conclusion(_make(*_junctions(solo, tsd=6, left_bp=150, right_bp=150), panel=panel))
    assert c.startswith("HERV-K HML-2 HERVK-K103 ("), c
    assert "solo LTR" in c, c


def test_motif_detector_takes_precedence_over_the_panel():
    """PRECEDENCE, pinned. There are two retroviral detectors: _provirus_conclusion() matches
    hard-coded HIV-1 HXB2 LTR motifs (no reference files, and it reads the U3 state to tell a
    SIN therapeutic vector from a wild-type provirus), and this panel channel covers what those
    motifs cannot see (HIV-2, HTLV-1..4, HERV-K naming). For HIV-1 itself the motif detector is
    cheaper AND more informative, so it must win.

    The ordering is currently a consequence of WHICH function each detector lives in
    (_conclusion_no_site vs _element_conclusion), which a future edit could silently invert --
    hence this test. A junction that BOTH detectors can explain must come out as the motif
    detector's call."""
    # a "provirus" whose 5' terminus is the real HXB2 U3 start, so the motif detector fires,
    # and which is also in the panel, so the panel channel would fire too
    prov = Insertion._LTR_U3_5P + _seq(2000, 77) + Insertion._LTR_U5_3P
    fa = f">HIV-1|K03455|kind=exogenous|tsd=5|desc=p\n{prov}"
    panel = RV.Panel(RV.parse_panel(fa), seed=RV.DEFAULTS['seed'])
    title, left, right = _junctions(prov, tsd=5)
    # both detectors can see this junction
    ins_panel_only = _make(title, left, right, panel=panel)
    assert RV.classify(*Insertion._split_inserts(left, right), 5, panel) is not None, \
        "panel channel should be able to explain this junction"
    assert ins_panel_only._provirus_conclusion() is not None, \
        "motif detector should be able to explain this junction"
    c = ins_panel_only.conclusion()
    assert c.startswith("proviral LTR"), f"motif detector must win, got: {c}"
    assert _cls(c) == "PROVIRUS_LTR", c


# --- REAL DATA: the one locus the built panel claims in all of PD49229 --------------------
# Running the real 9-virus panel over all 119,718 junction pairs of PD49229.combined.txt.gz
# changed exactly ONE locus (everything else byte-identical, including all 214 PROVIRUS_LTR
# calls). This is it, verbatim from the combined evidence. Its hallmarks are textbook:
#   left  clip ends ...CCCCTACA  -> anchors the HML-2 3' LTR terminus (83 bp, 4 mm, 95.2%)
#   right clip starts GTGGGGAAAAGC -> anchors the 5' terminus (85 bp, 4 mm, 95.3%), the missing
#         leading T absorbed by terminus_tol
#   same orientation, opposite termini, 6 bp TSD (title 44313656-44313662)
# so the two junctions read ...CA | TSD | (T)G..., the integrated-provirus signature.
# It is NOT in PD49229's somatic table and was never reviewed, which is what a GERMLINE
# polymorphic HML-2 insertion should look like (HML-2 insertional polymorphisms are common;
# K113 itself sits at ~30% population frequency). Kept as a fixture because it is a real
# junction, not a synthetic one -- but note it is unvalidated: nothing here proves it is a true
# insertion rather than a reference-HERV-K artefact at that locus.
PD49229_HERVK_TITLE = "12:44313656-44313662"
PD49229_HERVK_L = (
    "tttaatttgtctctgtgtcttgtttctttttcttttccaaatctctcgtcccaccttacgagaaacacccacaggtgtgtagggg"
    "caacccacccctaca"
    "GTGGTTTTGATTTTCATGTTCTTTCTTTTGGTGACTTTATTCTCAAGAATTGACTGATCAGGTCTAAATTGATGCAATTCGTATT"
    "TATATCTCTAGGTCCAGCATCACTCATGATATTTTCATCTCTCTTTAGGACCCCATCA")
PD49229_HERVK_R = (
    "CCTCCACACTGACACAGTGGCAGCACCATTTTTTATTCTCATCAGTAGTGTGTAAGGATTCCAGTTTCTCCACATCCTTTCCAAC"
    "ACTTTTTGTTGTTGTTGTTAATTGCCATTCTGACAGGTGTGAGGTGATATCTCATTGTGGTT"
    "gtggggaaaagcgagagagatcagattgttactgtgtctgtgtagaaagaagtagacataggagactccaatatgttatctacta")


def _real_panel():
    """The panel built from the real GenBank records, or None when it has not been built (the
    repo may ship it; a fresh checkout that has not run the builder will not have it)."""
    return RV.load_panel("resources/rte_library/retrovirus_panel.fa",
                         seed=RV.DEFAULTS["seed"], repo_root=REPO)


def test_real_pd49229_hervk_locus():
    """Regression on real sequence, with the real panel. Skipped when the panel is absent."""
    panel = _real_panel()
    if panel is None:
        print("   (skipped: resources/rte_library/retrovirus_panel.fa not built)")
        return
    ins = _make(PD49229_HERVK_TITLE, PD49229_HERVK_L, PD49229_HERVK_R, panel=panel)
    c = ins.conclusion()
    assert _cls(c) == "HERVK_HML2", c
    assert c.startswith("HERV-K HML-2 unnamed ("), c
    assert "both junctions" in c and "TSD 6 bp" in c, c
    # and it must stay unnamed: see test_named_proviruses_are_identical_over_a_short_clip
    assert "copies indistinguishable here" in c, c


def test_named_proviruses_are_identical_over_a_short_clip():
    """WHY a named K108/K113/K103 call is expected to be vanishingly rare, measured on the real
    records rather than asserted: the first 100 bp of all three proviruses are 100% IDENTICAL to
    one another, and they only reach ~98.6% identity overall. A terminus-anchored clip shorter
    than ~200 bp therefore carries NO information that could separate them -- which is a
    property of the sequences, not a limitation of the matcher -- and the naming rule
    (>= 99% identity AND >= 2 fewer mismatches than every other HML-2 record) correctly cannot
    fire. Short-read clips are ~30-150 bp, so in practice naming needs a long/assembled clip."""
    panel = _real_panel()
    if panel is None:
        print("   (skipped: resources/rte_library/retrovirus_panel.fa not built)")
        return
    seqs = {r.id: r.seq for r in panel.records if not r.is_solo_ltr
            and r.id.startswith("HERVK-")}
    if len(seqs) < 3:
        print("   (skipped: fewer than 3 HERV-K records in the panel)")
        return
    import itertools
    for a, b in itertools.combinations(sorted(seqs), 2):
        x, y = seqs[a][:100], seqs[b][:100]
        assert x == y, f"{a} vs {b} differ within the first 100 bp -- naming may now be possible " \
                       f"from a short clip, so revisit name_min_mismatch_margin"


def test_channel_is_inert_without_a_panel():
    """The whole point of the default: with no panel configured, every conclusion is exactly
    what it was before this feature existed."""
    title, left, right = _junctions(HIV1, tsd=5)
    with_panel = _conclusion(_make(title, left, right, panel=PANEL))
    Insertion.retrovirus = None
    without = _conclusion(Insertion(title, left, right))
    assert with_panel != without
    assert "retrovirus" not in without, without


def test_tsd_range_parsing():
    """`tsd=` accepts a single length or an inclusive range. A range is needed because the
    measurements ARE ranges -- HTLV-1 shows 4-6 bp direct repeats in vivo and HML-2 is published
    as 5 OR 6 bp -- and a single value plus +/-1 slack cannot express either."""
    assert RV._parse_tsd("5") == (5, 5)
    assert RV._parse_tsd("4-6") == (4, 6)
    assert RV._parse_tsd("6-4") == (4, 6)       # normalised
    assert RV._parse_tsd("?") is None
    assert RV._parse_tsd("") is None


def test_tsd_range_is_used_as_given_and_single_value_gets_slack():
    """A single published length gets +/-1 for breakpoint ambiguity; an explicit range does not
    get widened further, because the range already IS the measured spread."""
    single = RV.Panel(RV.parse_panel(f">V|A|kind=exogenous|tsd=5\n{HIV1}"),
                      seed=RV.DEFAULTS['seed'])
    rng = RV.Panel(RV.parse_panel(f">V|A|kind=exogenous|tsd=4-6\n{HIV1}"),
                   seed=RV.DEFAULTS['seed'])
    li, ri = Insertion._split_inserts(*_junctions(HIV1, tsd=5)[1:])

    # single value 5, slack 1 -> 4,5,6 accepted; 7 rejected
    assert [RV.classify(li, ri, n, single) is not None for n in (4, 5, 6, 7)] \
        == [True, True, True, False]
    # explicit range 4-6 -> exactly 4,5,6; 3 and 7 rejected (not widened by the slack)
    assert [RV.classify(li, ri, n, rng) is not None for n in (3, 4, 6, 7)] \
        == [False, True, True, False]


def test_hervk_five_or_six_bp_tsd_both_accepted():
    """HML-2 is published as 5 OR 6 bp (Turner 2001 measured 6 bp at K113; Shin 2017 reports
    'typically 5 or 6'), so hard-coding 6 would drop the 5 bp half of the real distribution."""
    fa = f">HERVK-K103|AF164611|kind=hervk|tsd=5-6|desc=k103\n{K103}"
    panel = RV.Panel(RV.parse_panel(fa), seed=RV.DEFAULTS['seed'])
    for n in (5, 6):
        c = _conclusion(_make(*_junctions(K103, tsd=n, left_bp=150, right_bp=150), panel=panel))
        assert c.startswith("HERV-K HML-2 HERVK-K103 ("), f"tsd={n}: {c}"
        assert f"TSD {n} bp" in c, c


def test_hervk_tsd_slack_applies_to_endogenous_records_only():
    """`hervk_tsd_slack` (default 1) widens the window of a kind=hervk record in either form,
    because an ancient germline duplication may have drifted and our R - L carries ~1 bp of
    breakpoint ambiguity. A fresh exogenous integration gets no such slack."""
    exo = RV.Panel(RV.parse_panel(f">V|A|kind=exogenous|tsd=4-6\n{HIV1}"),
                   seed=RV.DEFAULTS['seed'])
    endo = RV.Panel(RV.parse_panel(f">HERVK-K113|AY037928|kind=hervk|tsd=5-6\n{K113}"),
                    seed=RV.DEFAULTS['seed'])
    li, ri = Insertion._split_inserts(*_junctions(HIV1, tsd=5)[1:])
    kli, kri = Insertion._split_inserts(
        *_junctions(K113, tsd=5, left_bp=150, right_bp=150)[1:])

    # exogenous: the published range stays exact, with or without the knob
    assert [RV.classify(li, ri, n, exo) is not None for n in (3, 4, 6, 7)] \
        == [False, True, True, False]
    # endogenous 5-6: the default slack admits 4 and 7, not 3 or 8
    assert [RV.classify(kli, kri, n, endo) is not None for n in (3, 4, 7, 8)] \
        == [False, True, True, False]
    # and the knob can switch it off, restoring the exact published window
    off = {'hervk_tsd_slack': 0}
    assert [RV.classify(kli, kri, n, endo, off) is not None for n in (4, 5, 6, 7)] \
        == [False, True, True, False]


def test_hervk_four_bp_tsd_is_called_by_default():
    """The real case the slack exists for: reviewed germline HML-2 solo LTRs in PD42191 and
    PD57332 (the same site in both donors) measure a 4 bp gap against a published 5-6 bp window,
    and without the slack the TSD gate drops them -- back to the wrong SVA_D TPRT call."""
    fa = f">HERVK-K113|AY037928|kind=hervk|tsd=5-6|desc=k113\n{K113}"
    panel = RV.Panel(RV.parse_panel(fa), seed=RV.DEFAULTS['seed'])
    li, ri = Insertion._split_inserts(
        *_junctions(K113, tsd=4, left_bp=150, right_bp=150)[1:])
    call = RV.classify(li, ri, 4, panel)
    assert call is not None and call.cls == 'HERVK_HML2', call
    assert 'TSD 4 bp' in call.label, call.label
    assert RV.classify(li, ri, 4, panel, {'hervk_tsd_slack': 0}) is None


def test_channel_is_on_by_default():
    """src/config.py is deployment-local and untracked, so the panel must default to the
    committed resource: an opt-in default left every existing deployment miscalling HML-2
    integrations as SVA. An explicit 'panel': None is still the way to turn it off."""
    import copy
    saved = CONFIG['annotate'].get('retrovirus', '<<absent>>')
    try:
        CONFIG['annotate'].pop('retrovirus', None)          # a deployment that never heard of it
        C = annotate_v2.VariantAnnotationContainer
        ann = C.__new__(C)
        C.read_retrovirus_panel(ann)
        assert Insertion.retrovirus is not None, "channel inert with no config"
        kinds = {r.kind for r in Insertion.retrovirus.records}
        assert {'exogenous', 'hervk'} <= kinds, kinds
        CONFIG['annotate']['retrovirus'] = {'panel': None}   # explicit off
        C.read_retrovirus_panel(ann)
        assert Insertion.retrovirus is None, "'panel': None did not turn the channel off"
    finally:
        if saved == '<<absent>>':
            CONFIG['annotate'].pop('retrovirus', None)
        else:
            CONFIG['annotate']['retrovirus'] = copy.deepcopy(saved)
        Insertion.retrovirus = None


def test_panel_header_parsing():
    recs = {r.id: r for r in RV.parse_panel(PANEL_FA)}
    assert recs["HIV-1"].tsd == (5, 5) and recs["HIV-1"].kind == "exogenous"
    assert recs["HTLV-1"].tsd == (6, 6)
    assert recs["HERVK-K113"].kind == "hervk"
    assert recs["HERVK-K113"].accession == "AY037928"
    # unknown tsd -> None, and then the generic 4-6 bp window applies
    r = RV.parse_panel(">X|ACC|kind=exogenous|tsd=?\nACGTACGTAC")[0]
    assert r.tsd is None


def test_reverse_orientation_clip_matches():
    """Clip storage orientation is a known trap in this codebase (the fold-back and SPEC-8
    gates both shipped bugs from assuming it), so a reverse-complemented clip must match just
    as well and report strand '-'."""
    hits = PANEL.match(_rc(HIV1[:60]))
    assert hits, "reverse-complemented terminus clip did not match"
    assert hits[0].record.id == "HIV-1"
    assert hits[0].strand == "-"


def test_short_clip_below_min_anchor_is_ignored():
    hits = PANEL.match(HIV1[:18])
    assert hits == []


if __name__ == "__main__":
    fails = 0
    for name, fn in sorted(list(globals().items())):
        if name.startswith("test_") and callable(fn):
            Insertion.retrovirus = PANEL
            try:
                fn()
                print(f"ok   {name}")
            except AssertionError as exc:
                fails += 1
                print(f"FAIL {name}: {exc}")
            except Exception as exc:
                fails += 1
                print(f"ERROR {name}: {type(exc).__name__}: {exc}")
    Insertion.retrovirus = None
    print(f"\n{'FAILED' if fails else 'all passed'} ({fails} failure(s))")
    sys.exit(1 if fails else 0)
