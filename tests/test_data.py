"""Tests for insertion_review.data.

Run:  venv/bin/python tests/test_data.py          (plain asserts; pytest also works if installed)
The PD51635 / PD37580 tests are skipped when those results dirs are absent.
"""
import gzip
import os
import sys
import tempfile
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from insertion_review.data import Dataset, StaleAnnotation, parse_locus_id, verify_sides  # noqa: E402

PD51635 = Path("/Users/jeremy/Documents/hsc_results/PD51635")
PD37580 = Path("/Users/jeremy/Documents/hsc_results/PD37580")


class Skip(Exception):
    pass


# --------------------------------------------------------------------------- tiny fixture

def _write_gz(path, text):
    with gzip.open(path, "wt") as fh:
        fh.write(text)


def write_somatic_xlsx(path, rows):
    """rows = [(locus, tier), ...] -> sheet 'somatic' as cluster/somatic_table.py writes it."""
    import openpyxl
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "somatic"
    ws.append(["locus", "tier", "tier_note", "element_class", "carriers"])
    for locus, tier in rows:
        ws.append([locus, tier, None, None, None])
    wb.save(str(path))


# chr2:700-700 is deliberately NOT somatic: the app must never show it
SOMATIC = [("chr1:2000-1995", "A"), ("chr1:1000-1010", "B"), ("chr2:500-oneside_500", "C")]


def make_fixture(d: Path, extra_somatic=()) -> Path:
    import pysam
    P = "PDTEST"
    loci = ["chr1:1000-1010", "chr1:2000-1995", "chr2:500-oneside_500", "chr2:700-700"]
    comb = []
    # chr1:1000-1010 TSD both sides
    comb += ["@chr1:1000-1010:L", "ggggttttACGTACGTAC", "+", "I" * 18]
    comb += ["@chr1:1000-1010:R", "TTTTGGGGCCaaaaaaaa", "+", "I" * 18]
    comb += ["@chr1:2000-1995:L", "ccccGGGGAAAA", "+", "I" * 12]
    comb += ["@chr1:2000-1995:R", "AAAACCCCgggg", "+", "I" * 12]
    comb += ["@chr2:500-oneside_500:L", "aaaaaaCCCCGGGG", "+", "I" * 14]
    comb += ["@chr2:700-700:R", "ACGTACGTtttt", "+", "I" * 12]
    _write_gz(d / f"{P}.combined.txt.gz", "\n".join(comb) + "\n")
    cols = ["locus", "class", "conclusion", "n_ins", "element", "tprt_score", "tprt_call",
            "joint_best", "joint_n_carriers", "joint_log10_bf_tree"]
    ann = ["\t".join(cols),
           "\t".join(["chr1:2000-1995", "ALU", "polyA <- AluY", "3", "ALU", "9.5", "TPRT", "ROOT", "3", "1.2"]),
           "\t".join(["chr1:1000-1010", "LINE1", "L1 thing", "2", "LINE1", ".", "UNCERTAIN", "c1", "1", "."])]
    _write_gz(d / f"{P}.annotated.csv.gz", "\n".join(ann) + "\n")
    ev = ["insertion_id\tside\tn_reads\tn_fragments\tclip_consensus\tpolya_len_median",
          "chr1:1000-1010\tLEFT\t5\t4\tggggttttACGTACGTAC\t",
          "chr1:1000-1010\tRIGHT\t3\t3\tTTTTGGGGCCaaaaaaaa\t8",
          "chr2:500-oneside_500\tLEFT\t2\t2\taaaaaaCCCCGGGG\t6",
          "chr9:1-2\tLEFT\t1\t1\tacGT\t"]                      # not in combined -> dropped
    _write_gz(d / f"{P}.insertions.evidence.tsv.gz", "\n".join(ev) + "\n")
    rd = [">chr1:1000-1010|LEFT|CLIP|PDTESTa_lo0001|f1|1", "GGGGTTTTACGTACGT",
          ">chr1:1000-1010|LEFT|MATE|PDTESTa_lo0001|f1|2", "CCCCAAAA",
          ">chr1:2000-1995|RIGHT|DISC|PDTESTa_lo0002|f2|1", "ACACACAC",
          ">chr1:1000-1010|RIGHT|CLIP|PDTESTa_lo0002|f3|1", "TTGGGGCCAAAA",   # non-contiguous run
          ">chr9:1-2|LEFT|CLIP|x|y|1", "AAAA"]
    _write_gz(d / f"{P}.insertions.reads.fa.gz", "\n".join(rd) + "\n")
    hdr = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 100000}, {"SN": "chr2", "LN": 100000}]}
    for name, qn in ((f"{P}.insertionsonly.bam", "chr1:1000-1010:R"), (f"{P}.bam", "chr1:2000-1995:L")):
        with pysam.AlignmentFile(str(d / name), "wb", header=hdr) as out:
            a = pysam.AlignedSegment(out.header)
            a.query_name, a.query_sequence = qn, "ACGTACGTAA"
            a.reference_id, a.reference_start, a.cigarstring = 0, 5000, "2S8M"
            a.flag, a.mapping_quality = 16, 7
            a.query_qualities = pysam.qualitystring_to_array("I" * 10)
            a.set_tags([("AS", 16), ("XS", 16)])
            out.write(a)
    _write_gz(d / f"{P}.genotypes.csv.gz",
              ";PDTESTa_lo0001;PDTESTa_lo0002\nchr1:2000-1995;0.9900;\nchr1:1000-1010;0.0000;1.0000\n")
    (d / f"{P}.joint.tsv").write_text(
        "locus\tlocus_kind\tbest\tcarriers\tn_carriers\tp_PDTESTa_lo0001\n"
        "chr1:2000-1995\tTSD_DELETION\tROOT\tPDTESTa_lo0001,PDTESTa_lo0002\t2\t0.99\n")
    write_somatic_xlsx(d / f"{P}.somatic.xlsx", SOMATIC + list(extra_somatic))
    return d


# --------------------------------------------------------------------------- tests

def test_parse_locus_id():
    p = parse_locus_id("chr5:75418-75446")
    assert (p["contig"], p["start"], p["end"], p["gap"], p["kind"]) == ("chr5", 75418, 75446, 28, "TSD")
    assert parse_locus_id("chr1:181600-181596")["kind"] == "DELETION"
    assert parse_locus_id("chr1:181600-181596")["gap"] == -4
    assert parse_locus_id("chr2:700-700")["kind"] == "BLUNT"
    for tok in ("polyA_", "disc_", "oneside_"):
        p = parse_locus_id(f"chr5:123-{tok}123")
        assert p["kind"] == "ONE_SIDED" and p["one_sided_token"] == f"{tok}123" and p["token_on"] == "end"
        assert p["start"] == p["end"] == 123 and p["gap"] is None
    p = parse_locus_id("chr5:polyA_99-123")
    assert p["token_on"] == "start" and p["start"] == 99
    p = parse_locus_id("HLA-A*01:01:01:01:10-20")
    assert p["contig"] == "HLA-A*01:01:01:01" and p["gap"] == 10
    assert parse_locus_id("8:3626960-3626974")["contig"] == "8"


def test_fixture():
    with tempfile.TemporaryDirectory() as td:
        d = make_fixture(Path(td))
        ds = Dataset(d)
        assert ds.patient == "PDTEST" and ds.assembly == "GRCh38" and ds.n_loci == 3
        total, rows = ds.list_loci()
        assert total == 3 and [r["id"] for r in rows] == ["chr1:2000-1995", "chr1:1000-1010", "chr2:500-oneside_500"]
        assert [r["tier"] for r in rows] == ["A", "B", "C"]
        assert ds.list_loci(somatic="B")[1][0]["id"] == "chr1:1000-1010"
        assert not ds.has("chr2:700-700")                       # non-somatic: not cached, not listed
        import sqlite3
        n = sqlite3.connect(str(d / ".review" / "PDTEST.sqlite")).execute("SELECT COUNT(*) FROM loci").fetchone()[0]
        assert n == 3, n
        assert rows[0]["kind"] == "DELETION" and rows[0]["gap"] == -5 and rows[0]["tprt_score"] == 9.5
        assert rows[1]["tprt_score"] is None
        assert ds.list_loci(sort="position")[1][0]["id"] == "chr1:1000-1010"
        assert ds.list_loci(cls="ALU")[0] == 1
        assert ds.list_loci(call="UNCERTAIN")[1][0]["id"] == "chr1:1000-1010"
        assert ds.list_loci(min_carriers=2)[0] == 1
        assert ds.list_loci(q="aluy")[0] == 1
        assert ds.neighbours("chr1:2000-1995")[:2] == (None, "chr1:1000-1010")

        g = ds.get("chr1:1000-1010")
        assert g["records"]["L"] == {"insert": "ggggtttt", "flank": "ACGTACGTAC"}
        assert g["records"]["R"] == {"insert": "aaaaaaaa", "flank": "TTTTGGGGCC"}
        assert g["evidence"]["L"]["n_reads"] == 5 and g["evidence"]["R"]["polya_len_median"] == 8
        assert g["evidence"]["L"]["clip_consensus"] == "ggggttttACGTACGTAC"
        assert len(g["reads"]) == 3                            # two blobs, one query
        assert {r["side"] for r in g["reads"]} == {"L", "R"}
        assert g["reads"][0] == {"side": "L", "role": "CLIP", "sample": "PDTESTa_lo0001", "frag": "f1",
                                 "r12": 1, "seq": "GGGGTTTTACGTACGT"}
        fh = g["farm_hits"]["R"]
        assert fh["strand"] == "-" and fh["pos"] == 5000 and fh["end"] == 5008 and fh["as"] == 16
        assert fh["xs"] == 16 and fh["mapq"] == 7 and fh["clip_left"] == 2 and g["farm_hits"]["L"] is None
        assert g["genotypes"] == {"PDTESTa_lo0001": 0.0, "PDTESTa_lo0002": 1.0}
        assert g["joint"] is None and g["annotated"] and g["index"] == 1

        g = ds.get("chr1:2000-1995")
        assert g["joint"]["carriers"] == ["PDTESTa_lo0001", "PDTESTa_lo0002"]
        assert "p_PDTESTa_lo0001" not in g["joint"]
        assert g["genotypes"]["PDTESTa_lo0002"] is None
        assert g["full_hits"]["L"]["cigar"] == "2S8M" and g["evidence"]["L"] is None

        g = ds.get("chr2:500-oneside_500")                      # not annotated, still gettable
        assert not g["annotated"] and g["kind"] == "ONE_SIDED" and g["records"]["R"] is None
        assert g["records"]["L"]["insert"] == "aaaaaa"
        for missing in ("chr9:1-2", "chr2:700-700"):
          try:
            ds.get(missing)
            raise AssertionError("expected KeyError")
          except KeyError:
            pass

        # reviews: separate file, survive a rebuild
        ds.set_review("chr1:1000-1010", "TP", "nice TSD")
        assert ds.get_review("chr1:1000-1010")["verdict"] == "TP"
        assert ds.list_loci(reviewed="yes")[0] == 1 and ds.list_loci(reviewed="no")[0] == 2
        assert ds.list_loci(reviewed="TP")[1][0]["review"]["note"] == "nice TSD"
        ds2 = Dataset(d, rebuild=True)
        assert ds2.get_review("chr1:1000-1010")["note"] == "nice TSD"
        ds2.set_review("chr1:1000-1010", "", "")
        assert ds2.list_loci(reviewed="yes")[0] == 0
        try:
            ds2.set_review("chr1:1000-1010", "maybe", "")
            raise AssertionError("expected ValueError")
        except ValueError:
            pass
        assert (d / ".review" / "PDTEST.reviews.sqlite").exists()

        # reviewer annotation override: same reviews file, independent of the verdict
        ds2.set_review("chr1:1000-1010", "unsure", "looks odd")
        assert ds2.get_annotation("chr1:1000-1010") == {"class": "", "note": "", "updated": None}
        cur = ds2.set_annotation("chr1:1000-1010", "TPRT-related SV", "template switch", expected_updated=None)
        assert cur["class"] == "TPRT-related SV" and cur["updated"].endswith("Z")
        assert ds2.get_review("chr1:1000-1010")["verdict"] == "unsure"            # verdict untouched
        assert ds2.get("chr1:1000-1010")["annotation"]["class"] == "LINE1"           # pipeline untouched
        row = [r for r in ds2.list_loci()[1] if r["id"] == "chr1:1000-1010"][0]
        assert row["class"] == "LINE1" and row["annotation_override"]["class"] == "TPRT-related SV"
        assert ds2.list_loci(q="tprt-related")[0] == 1 and ds2.list_loci(q="template switch")[0] == 1
        assert [r for r in ds2.list_loci()[1] if r["id"] == "chr1:2000-1995"][0]["annotation_override"] is None
        # a stale tab (old version token) is refused and learns the stored state
        try:
            ds2.set_annotation("chr1:1000-1010", "LINE1", "", expected_updated=None)
            raise AssertionError("expected StaleAnnotation")
        except StaleAnnotation as e:
            assert e.current["class"] == "TPRT-related SV"
        cur = ds2.set_annotation("chr1:1000-1010", "my  free\ttext class", "", expected_updated=cur["updated"])
        assert cur["class"] == "my free text class"                                 # whitespace normalised
        ex = ds2.export_reviews()
        assert [e["locus"] for e in ex] == ["chr1:1000-1010"] and set(ex[0]) == set(Dataset.EXPORT_COLUMNS)
        assert ex[0]["class_pipeline"] == "LINE1" and ex[0]["class_reviewer"] == "my free text class"
        assert ex[0]["class_effective"] == "my free text class" and ex[0]["verdict"] == "unsure"
        assert ds2.reviews()[0]["ann_class"] == "my free text class"
        assert ds2.annotation_classes()[:2] == ["LINE1", "ALU"] and "TPRT-related SV" in ds2.annotation_classes()
        ds3 = Dataset(d, rebuild=True)                                             # survives a re-prep
        assert ds3.get_annotation("chr1:1000-1010")["class"] == "my free text class"
        ds3.set_annotation("chr1:1000-1010", "", "")                               # clear
        assert ds3.get_annotation("chr1:1000-1010")["class"] == ""
        assert all(r["annotation_override"] is None for r in ds3.list_loci()[1])
        assert ds3.get_review("chr1:1000-1010")["note"] == "looks odd"
        try:
            ds3.set_annotation("chr1:1000-1010", "x" * 101, "")
            raise AssertionError("expected ValueError")
        except ValueError:
            pass


def test_out_of_window_gaps_hidden():
    """Old-pipeline loci with TSD > MAX_TSD or deletion > MAX_DELETION are never surfaced."""
    from insertion_review.data import gap_ok, locus_ok, MAX_TSD, MAX_DELETION
    assert gap_ok(None) and gap_ok(MAX_TSD) and gap_ok(-MAX_DELETION) and gap_ok(0)
    assert not gap_ok(MAX_TSD + 1) and not gap_ok(-MAX_DELETION - 1)
    assert locus_ok("chr2:500-oneside_500") and not locus_ok("chr3:100-160")
    with tempfile.TemporaryDirectory() as td:
        big = ["chr3:100-160", "chr3:900-855"]                  # 60-bp "TSD", 45-bp deletion
        d = make_fixture(Path(td), extra_somatic=[(k, "A") for k in big])
        P = "PDTEST"
        comb = gzip.open(d / f"{P}.combined.txt.gz", "rt").read()
        comb += "".join(f"@{k}:L\naaaaCCCCGGGG\n+\n{'I' * 12}\n" for k in big)
        _write_gz(d / f"{P}.combined.txt.gz", comb)
        ann = gzip.open(d / f"{P}.annotated.csv.gz", "rt").read()
        ann += "".join("\t".join([k, "ALU", "x", "1", "ALU", "1", "TPRT", "c1", "1", "."]) + "\n" for k in big)
        _write_gz(d / f"{P}.annotated.csv.gz", ann)
        ds = Dataset(d)
        assert ds.n_loci == 3 and ds.list_loci()[0] == 3 and ds.list_loci(cls="ALU")[0] == 1
        for k in big:
            assert not ds.has(k)
            ds.set_review(k, "TP", "")
        ds.set_review("chr1:1000-1010", "TP", "")
        assert [r["locus"] for r in ds.reviews()] == ["chr1:1000-1010"]
        assert [r["locus"] for r in ds.export_reviews()] == ["chr1:1000-1010"]
        assert ds.list_loci(reviewed="TP")[0] == 1


def test_review_migration():
    """A reviews file from before the annotation override gains the ann_* columns, rows intact."""
    import sqlite3
    with tempfile.TemporaryDirectory() as td:
        d = make_fixture(Path(td))
        (d / ".review").mkdir()
        con = sqlite3.connect(str(d / ".review" / "PDTEST.reviews.sqlite"))
        con.execute("CREATE TABLE reviews (locus TEXT PRIMARY KEY, verdict TEXT NOT NULL DEFAULT '', "
                    "note TEXT NOT NULL DEFAULT '', updated TEXT)")
        con.execute("INSERT INTO reviews VALUES ('chr1:2000-1995', 'TP', 'old', '2026-10-01 10:00:00')")
        con.commit()
        con.close()
        ds = Dataset(d)
        assert ds.get_review("chr1:2000-1995")["note"] == "old"
        assert ds.get_annotation("chr1:2000-1995") == {"class": "", "note": "", "updated": None}
        ds.set_annotation("chr1:2000-1995", "artefact", "")
        assert ds.list_loci(reviewed="TP")[1][0]["annotation_override"]["class"] == "artefact"


def test_pd51635():
    if not PD51635.exists():
        raise Skip("PD51635 absent")
    from insertion_review.data import somatic_loci, locus_ok
    ds = Dataset(PD51635)
    som = {k for k in somatic_loci(ds.somatic_path) if locus_ok(k)}
    assert ds.patient == "PD51635" and ds.assembly == "GRCh38" and ds.n_loci == len(som) > 0
    total, rows = ds.list_loci(limit=5)
    assert total == len(som) and {r["id"] for r in rows} <= som
    t = time.time()
    g = ds.get(rows[0]["id"])
    assert time.time() - t < 0.5
    assert g["records"]["L"] or g["records"]["R"] or not g["annotated"]
    s = verify_sides(ds)
    if s["compared"]:
        assert s["direct"] / s["compared"] > 0.99, s
    prev, nxt, idx, tot = ds.neighbours(rows[1]["id"])
    assert (prev, nxt, idx, tot) == (rows[0]["id"], rows[2]["id"], 1, len(som))


def test_pd37580_grch37():
    if not PD37580.exists():
        raise Skip("PD37580 absent")
    ds = Dataset(PD37580)
    assert ds.assembly == "GRCh37"
    total, rows = ds.list_loci(limit=3)
    assert total > 0 and not rows[0]["id"].startswith("chr")
    g = ds.get(rows[0]["id"])
    assert g["contig"] == rows[0]["id"].split(":")[0] and g["records"]["L"] is not None


if __name__ == "__main__":
    failed = 0
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            t = time.time()
            try:
                fn()
                print(f"PASS {name} ({time.time() - t:.1f}s)")
            except Skip as e:
                print(f"SKIP {name}: {e}")
            except Exception as e:  # noqa: BLE001
                failed += 1
                import traceback
                traceback.print_exc()
                print(f"FAIL {name}: {e!r}")
    sys.exit(1 if failed else 0)
