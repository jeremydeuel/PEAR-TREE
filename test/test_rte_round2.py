# PEAR-TREE - tools/rte "annotate round 2" regression tests (plans/tprt_hallmarks/E2E_REPORT.md,
# section "Annotate round 2"). One test per fix found on the E2E's combined TPs:
#   L1_INV_SWITCH (sense 5' piece -> inverted piece), SVA 5' transduction longer than a fragment,
#   local pre-mRNA without a gene model, fold-back of the 5' flank, poly-A noise is not a TD3P,
#   TD3P needs a complex >= 30 bp piece before the TAIL poly-A, pseudogene proof beats an Alu
#   piece inside the mRNA (+ 5' structure from the transcript), EN_INDEPENDENT with a blunt 1 bp
#   "TSD", orphan TD carries TD3P, annotate_v2 counts the genotyper's `insertion` call in TPRT
#   mode, build_gene_model reads the UCSC RefSeq GTF.
#
# Run:  pytest test/test_rte_round2.py
import gzip
import importlib.util
import os
import random
import subprocess
import sys
import types

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, REPO)
import rte_sim  # noqa: E402
from tools.rte.annotator import RteAnnotator  # noqa: E402
from tools.rte.assembly import Assembler, ReadLayout, Segment, SiteContext  # noqa: E402
from tools.rte.genome import FastaGenome  # noqa: E402
from tools.rte.pseudogene import ExonJunctionIndex  # noqa: E402
from tools.rte.sequtil import low_complexity, rc  # noqa: E402
from tools.rte.structure import DEFAULTS, _foldback_5p, _local_templates  # noqa: E402

LIB = rte_sim.library()
L1 = LIB.consensus["L1HS"]
CEND = LIB.cons_end["L1HS"]
A = "A" * 25


def annotate(insert, ann_kw=None, inp_kw=None, cfg=None, **kw):
    inp, ev, genome, info = rte_sim.build(insert, **kw)
    for k, v in (inp_kw or {}).items():
        setattr(inp, k, v)
    c = {"rte_library": rte_sim.FIX}
    c.update(cfg or {})
    ann = RteAnnotator(c, genome=genome, **(ann_kw or {}))
    return ann.annotate(inp, ev)


# ------------------------------------------------------------------------- structure
def test_inverted_switch_sense_piece_first():
    # catalogue 13 as simulated: L1_SWITCH (sense) | L1_INV (anti, further 3') | L1 | polyA
    ins = L1[3000:3250] + rc(L1[3600:4300]) + L1[4300:CEND] + A
    r = annotate(ins)
    assert r.element == "L1"
    assert r.structure == "INVERTED_5P_SWITCH"
    assert "switch" in r.detail


def test_plain_truncation_is_not_a_switch():
    r = annotate(L1[4000:CEND] + A)
    assert r.structure == "TRUNCATED_5P"
    assert "switch" not in r.detail


def test_sva_long_5p_transduction_is_full_length():
    f5 = list(rte_sim.fasta("flanks_5p_sva.fa").values())[0]
    s = LIB.consensus["SVA_F"][:LIB.cons_end["SVA_F"]]
    r = annotate(f5[-900:] + s + A)              # 5' TD longer than a fragment: no read chains it
    assert r.element == "SVA"
    assert r.structure == "FULL_LENGTH"
    assert "TD5P" in r.tags
    assert any(t.startswith("TD5P_SOURCE=") for t in r.tags)


def test_en_independent_blunt_1bp_and_short_3p_end():
    r = annotate(L1[3000:CEND - 40], tsd=1, motif=None)
    assert "EN_INDEPENDENT" in r.tags


# ------------------------------------------------------------------------- tags
def test_polya_noise_is_not_a_transduction():
    # junk between two poly-A runs (SBS jitter / low-quality tail) must not read as a TD3P
    r = annotate(L1[5600:CEND] + "A" * 30 + "GTCAGTTCAG" + "A" * 30)
    assert "TD3P" not in r.tags
    assert "TEMPLATED_LOCAL" not in r.tags


def test_unexplained_tail_before_polya_is_td3p():
    rng = random.Random(3)
    tag = "".join(rng.choice("ACGT") for _ in range(80))
    r = annotate(L1[5600:CEND] + tag + A)
    assert "TD3P" in r.tags
    assert r.detail.get("td_frags", 0) >= 2


def test_orphan_td_carries_td3p():
    fl = rte_sim.fasta("flanks_3p.fa")["TD_UID-5"]
    r = annotate(fl[500:900] + A)
    assert r.element == "ORPHAN_TD"
    assert "TD3P" in r.tags and "TD3P_SOURCE=TD_UID-5" in r.tags
    assert abs(r.detail["td_end"] - 900) <= 5


def test_local_premrna_without_gene_model():
    kw = dict(glen=40000, site=20000)
    _, _, _, info = rte_sim.build(L1[5000:CEND] + A, **kw)
    templ = info["ref"][21500:21800]              # 1.5 kb from the site: beyond templated range
    r = annotate(templ + L1[5000:CEND] + A, **kw)
    assert "PREMRNA_COINSERT" in r.tags
    assert r.detail["premrna"].startswith("local:")
    assert "TEMPLATED_LOCAL" not in r.tags
    assert "L1_MED_DUPLICATION" not in r.tags and "L1_MED_DELETION" not in r.tags


def test_foldback_of_the_5p_flank():
    _, _, _, info = rte_sim.build(L1[5000:CEND] + A)
    R = info["R"]
    fb = rc(info["ref"][R - 3 - 45:R - 3])        # inverted copy of the 45 bp right before the site
    r = annotate(fb + L1[5000:CEND] + A)
    assert "FOLDBACK_INVDUP_5P" in r.tags
    assert "TEMPLATED_LOCAL" not in r.tags


def test_templated_local_still_found():
    _, _, _, info = rte_sim.build(L1[5000:CEND] + A)
    L = info["L"]
    r = annotate(info["ref"][L + 120:L + 160] + L1[5000:CEND] + A)
    assert "TEMPLATED_LOCAL" in r.tags
    assert r.detail["templated_frags"] >= 2


# ------------------------------------------------------------------------- helpers (unit)
def test_low_complexity():
    assert low_complexity("AAAAAAAAAAAGAAAAAAAAAT")
    assert low_complexity("CACACACACACACACACACA")
    assert not low_complexity("ACGTTGCAGTCCATGACGTA")


def _ctx():
    return SiteContext("chrS:1000-1015", "chrS", 1000, 1015, window_start=400, window_seq="N" * 1200)


# PD43294 20:60896842 (hg19): poly-G mates (NovaSeq dark cycles) at the right edge of a 657 bp
# G-rich minisatellite (TRF 17-mer GGTGGGGCCAGTGGAGG x38.6). With the site window claiming the
# minisatellite part, their leftover 22-27 bp G runs aligned to the SVA_E hexamer (t8-31, -),
# the SVA_E VNTR (t1056-1079) and G-rich source flanks -> "SVA_E, full-length", LIKELY_TPRT.
def _pd43294_polyg():
    recs, name = {}, None
    with open(os.path.join(HERE, "fixtures", "rte_regression", "pd43294_polyg_minisat.fa")) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                recs[name] = ""
            else:
                recs[name] += line
    win = recs.pop("hg19_chr20_60896242")
    ctx = SiteContext("20:60896842-60896855", "20", 60896842, 60896855,
                      window_start=60896242, window_seq=win)
    return ctx, list(recs.values())


def test_dust_like_segments_name_no_element():
    from tools.rte.assembly import _dust_like
    assert _dust_like("G" * 23, 0.25)
    assert _dust_like("GGAGGAGGGGGGGCGGGGGGGG", 0.25)          # the SVA_E VNTR "hit"
    assert not _dust_like(L1[1000:1030], 0.25)
    assert not _dust_like("G" * 23, 1.0)                        # >= 1 disables
    ctx, mates = _pd43294_polyg()

    from tools.rte.library import RteLibrary
    lib = RteLibrary(os.path.join(REPO, "resources", "rte_library"))

    def hits(cfg):
        asm = Assembler(lib, cfg)
        return [(s.kind, s.target) for m in mates
                for s in asm.layout(m, ctx, side="RIGHT", role="MATE", rescue_flanks=True).segments
                if s.kind in ("ELEMENT", "FLANK3P", "FLANK5P")]
    assert ("ELEMENT", "SVA_E") in hits({"max_segment_dust": 1.0})     # the old behaviour
    assert hits({}) == []
    # a genuine element piece still is one
    lay = Assembler(LIB).layout(L1[2000:2120], _ctx())
    assert [s.target for s in lay.segments if s.kind == "ELEMENT"] == ["L1HS"]


def test_tandem_consensus_pieces_name_no_element():
    # the SVA hexamer + VNTR are tandem repeats of the consensus itself: a read piece matching
    # only there is as well explained by any G/C-rich minisatellite (PD43294 20:60893296 and
    # 11:97704638, germline GA-repeat junk promoted to SVA once the poly-G end was filtered)
    from tools.rte.assembly import _tandem_mask
    from tools.rte.library import RteLibrary
    lib = RteLibrary(os.path.join(REPO, "resources", "rte_library"))
    assert sum(_tandem_mask(lib.consensus["L1HS"])) == 0
    sva = lib.consensus["SVA_E"]
    m = _tandem_mask(sva)
    assert all(m[10:30]) and sum(m[700:1000]) > 200 and not any(m[1600:1700])
    asm = Assembler(lib)
    vntr = [s.target for s in asm.layout(sva[1070:1190], _ctx()).segments if s.kind == "ELEMENT"]
    assert vntr == []
    assert "SVA_E" in [s.target for s in Assembler(lib, {"max_tandem_frac": 1.1}).layout(
        sva[1070:1190], _ctx()).segments if s.kind == "ELEMENT"]                 # the old behaviour
    siner = [s.target for s in asm.layout(sva[1600:1720], _ctx()).segments if s.kind == "ELEMENT"]
    assert siner == ["SVA_E"]


def test_local_template_needs_two_fragments_and_complexity():
    c = dict(DEFAULTS)
    seq = "ACGTTGCAGTCCATGACGTAGGCATTCAGG"
    one = ReadLayout("r1", "RIGHT", "CLIP", ("S1", "a"), seq,
                     [Segment(0, 30, "LOCAL", "site", 700, 730, 1, 1.0, 30)])
    assert _local_templates([one], _ctx(), c) == {}
    two = ReadLayout("r2", "RIGHT", "CLIP", ("S1", "b"), seq,
                     [Segment(0, 30, "LOCAL", "site", 702, 732, 1, 1.0, 30)])
    out = _local_templates([one, two], _ctx(), c)
    assert out["templated"][1] == 2 and out["templated"][0] <= 250
    polya = ReadLayout("r3", "LEFT", "CLIP", ("S1", "c"), "A" * 28 + "GA",
                       [Segment(0, 30, "LOCAL", "site", 700, 730, 1, 1.0, 30)])
    polyb = ReadLayout("r4", "LEFT", "CLIP", ("S1", "d"), "A" * 28 + "GA",
                       [Segment(0, 30, "LOCAL", "site", 700, 730, 1, 1.0, 30)])
    assert _local_templates([polya, polyb], _ctx(), c) == {}


def test_foldback_helper_geometry():
    c = dict(DEFAULTS)
    lays = []
    for k in "ab":
        lays.append(ReadLayout(k, "RIGHT", "CLIP", ("S1", k), "N" * 150,
                               [Segment(0, 100, "REF", "site", 500, 600, 1, 1.0, 100),
                                Segment(100, 130, "LOCAL", "site", 565, 595, -1, 1.0, 30)]))
    assert len(_foldback_5p(lays, c)) == 2
    # same strand as the flank = not a fold-back
    for lay in lays:
        lay.segments[1].strand = 1
    assert _foldback_5p(lays, c) == []


def test_polya_smoothing_merges_jittered_tail():
    asm = Assembler(LIB)
    lay = ReadLayout("r", "LEFT", "CLIP", ("S1", "a"), "A" * 30 + "GTCAGTTCAG" + "A" * 30 + "C" * 40,
                     [Segment(0, 30, "POLYA", "A", strand=1), Segment(30, 40, "UNKNOWN"),
                      Segment(40, 70, "POLYA", "A", strand=1),
                      Segment(70, 110, "REF", "site", 600, 640, 1, 1.0, 40)])
    asm._smooth_polya(lay)
    assert [s.kind for s in lay.segments] == ["POLYA", "REF"]
    assert lay.segments[0].q_en == 70


def test_split_flank_is_merged_not_templated():
    lay = ReadLayout("r", "RIGHT", "CLIP", ("S1", "a"), "N" * 151,
                     [Segment(0, 22, "REF", "site", 531, 553, 1, 1.0, 22),
                      Segment(22, 30, "POLYA", "A", strand=1),
                      Segment(30, 84, "REF", "site", 561, 615, 1, 1.0, 54),
                      Segment(84, 151, "ELEMENT", "L1HS", 5000, 5067, 1, 1.0, 67)])
    Assembler._mark_local(lay, None)
    assert [s.kind for s in lay.segments] == ["REF", "ELEMENT"]


# ------------------------------------------------------------------------- pseudogene
def _gene():
    rng = random.Random(11)
    g = "".join(rng.choice("ACGT") for _ in range(6000))
    exons = [(500, 700), (1500, 1650), (2800, 3100)]
    remap = FastaGenome(records={"chrG": g})
    return remap, {"PGENE": [("chrG", s, e) for s, e in exons]}, "".join(g[s:e] for s, e in exons)


def test_pseudogene_beats_an_alu_piece_inside_the_mrna():
    remap, exons, mrna = _gene()
    alu = LIB.consensus["ALU_YA5"][:LIB.cons_end["ALU_YA5"]]
    m = mrna[:400] + alu[100:250] + mrna[400:]    # an Alu in the 3' UTR-like part
    r = annotate(m + A, ann_kw={"remap_genome": remap, "exons_by_gene": exons},
                 inp_kw={"pseudogene_genes": ["PGENE"]})
    assert r.element == "PSEUDOGENE"
    assert "EXON_JUNCTION" in r.tags
    assert r.structure == "FULL_LENGTH"
    assert not any(t.startswith("TD3P") for t in r.tags)


def test_pseudogene_5p_truncated_structure():
    remap, exons, mrna = _gene()
    r = annotate(mrna[120:] + A, ann_kw={"remap_genome": remap, "exons_by_gene": exons},
                 inp_kw={"pseudogene_genes": ["PGENE"]})
    assert r.element == "PSEUDOGENE"
    assert r.structure == "TRUNCATED_5P"


def test_exon_index_structure_minus_strand():
    remap, exons, mrna = _gene()
    idx = ExonJunctionIndex(exons, remap, strands={"PGENE": "-"})
    tx = rc(mrna)
    assert idx.mrna("PGENE") == tx
    assert idx.structure(["PGENE"], [tx[:40]]) == "FULL_LENGTH"
    assert idx.structure(["PGENE"], [tx[200:240]]) == "TRUNCATED_5P"
    assert idx.structure(["PGENE"], ["ACGT" * 10]) is None


# ------------------------------------------------------------------------- annotate_v2 genotypes
def _annotate_v2():
    try:
        import pysam  # noqa: F401
    except Exception:
        sys.modules["pysam"] = types.ModuleType("pysam")
    try:
        import src.config  # noqa: F401   (deployment file, untracked)
    except Exception:
        import src
        stub = types.ModuleType("src.config")
        stub.CONFIG = {"annotate": {}}
        sys.modules["src.config"] = stub
        src.config = stub
    spec =importlib.util.spec_from_file_location("annotate_v2_r2", os.path.join(REPO, "tools", "annotate_v2.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_insertion_call_counts_as_carrier_only_in_tprt_mode(tmp_path):
    m = _annotate_v2()
    gt = tmp_path / "P.genotypes.csv.gz"
    with gzip.open(gt, "wt") as fh:
        fh.write("insertion;S1;S2;S3\n")
        fh.write("chr22:100-oneside_100;insertion;wild-type;wild-type\n")
        fh.write("chr22:oneside_500-500;heterozygous;insertion;wild-type\n")
        fh.write("chr22:900-40900;insertion;insertion;wild-type\n")
    A_ = m.CONFIG["annotate"]
    saved = {k: A_.get(k) for k in ("rte_library", "count_insertion_call")}

    def run():
        v = object.__new__(m.VariantAnnotationContainer)
        v.genotyping_file = str(gt)
        v.insertions = {t: m.Insertion(t, "", "acgt") for t in
                        ("chr22:100-oneside_100", "chr22:oneside_500-500", "chr22:900-40900")}
        v.read_genotyping()
        return {k: i.nins for k, i in v.insertions.items()}
    try:
        A_.pop("count_insertion_call", None)
        A_["rte_library"] = None                  # legacy: byte-identical behaviour
        assert run() == {"chr22:oneside_500-500": 1}
        A_["rte_library"] = "resources/rte_library"
        assert run() == {"chr22:100-oneside_100": 1, "chr22:oneside_500-500": 2, "chr22:900-40900": 2}
        A_["count_insertion_call"] = False
        assert run() == {"chr22:oneside_500-500": 1}
    finally:
        for k, v in saved.items():
            if v is None:
                A_.pop(k, None)
            else:
                A_[k] = v


def test_numeric_matrix_and_joint_table(tmp_path):
    """genotype2 joint matrix (P(carrier), empty first header cell, empty = no data): carrier at
    >= 0.9, wild-type at <= 0.1, nart 0; `<P>.joint.tsv` beside it is attached per locus."""
    m = _annotate_v2()
    gt = tmp_path / "P.genotypes.csv.gz"
    with gzip.open(gt, "wt") as fh:
        fh.write(";S1;S2;S3\n")
        fh.write("chr22:100-120;0.9500;;0.0100\n")       # 1 carrier, 1 wt, 1 no data
        fh.write("chr22:500-520;0.5000;0.0500;0.0000\n")  # no carrier -> dropped
        fh.write("chr22:900-920;1.0000;0.9000;0.1000\n")  # 2 carriers, 1 wt

    def run():
        v = object.__new__(m.VariantAnnotationContainer)
        v.genotyping_file = str(gt)
        v.insertions = {t: m.Insertion(t, "", "acgt") for t in ("chr22:100-120", "chr22:500-520", "chr22:900-920")}
        v.read_genotyping()
        return v
    v = run()
    assert {k: (i.nins, i.nwt, i.nart) for k, i in v.insertions.items()} == {
        "chr22:100-120": (1, 1, 0), "chr22:900-920": (2, 1, 0)}
    assert not v.joint and v.insertions["chr22:900-920"].joint is None
    with open(tmp_path / "P.joint.tsv", "w") as fh:
        fh.write("locus\tbest\tcarriers\tn_carriers\tlog10_bf_tree\n")
        fh.write("chr22:900-920\tN3\tS1,S2\t2\t2.5\n")
    v = run()
    assert v.insertions["chr22:900-920"].joint["best"] == "N3"
    assert v.insertions["chr22:100-120"].joint is None


# ------------------------------------------------------------------------- build_gene_model
def test_build_gene_model_reads_ucsc_refseq_gtf(tmp_path):
    gtf = tmp_path / "hs1.ncbiRefSeq.gtf"
    rows = [
        ("chr1", 101, 200, "+", 'gene_id "GA"; transcript_id "NM_1.1"; gene_name "GA";'),
        ("chr1", 301, 400, "+", 'gene_id "GA"; transcript_id "NM_1.1"; gene_name "GA";'),
        ("chr2", 501, 600, "-", 'gene_id "GB"; transcript_id "XM_2.1"; gene_name "GB";'),
        ("chrUn_x", 1, 50, "+", 'gene_id "GC"; transcript_id "NM_3.1"; gene_name "GC";'),
    ]
    with open(gtf, "w") as fh:
        for c, s, e, st, at in rows:
            fh.write(f"{c}\tncbiRefSeq\texon\t{s}\t{e}\t.\t{st}\t.\t{at}\n")
    out = tmp_path / "gm.tsv"
    subprocess.run([sys.executable, os.path.join(REPO, "tools", "build_gene_model.py"), "--curated",
                    str(gtf), str(out)], check=True, capture_output=True)
    got = [l.split("\t") for l in open(out).read().splitlines()]
    assert got == [["chr1", "100", "200", "GA", "+"], ["chr1", "300", "400", "GA", "+"]]
    subprocess.run([sys.executable, os.path.join(REPO, "tools", "build_gene_model.py"),
                    str(gtf), str(out)], check=True, capture_output=True)
    assert any(l.startswith("chr2\t500\t600\tGB\t-") for l in open(out).read().splitlines())
