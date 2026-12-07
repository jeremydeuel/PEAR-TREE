"""Run: venv/bin/python tests/test_genome.py  (or pytest if installed). Needs prep_refs() done."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import py2bit
from pyliftover import LiftOver

from insertion_review import config
from insertion_review.genome import Genome, prep_refs

G = Genome()


def test_fetch_matches_2bit():
    tb = py2bit.open(str(config.DEFAULT.hs1_2bit))
    for c, s, e in [("chr5", 65900, 65960), ("chr17", 1_000_000, 1_000_100)]:
        assert G.fetch(c, s, e) == tb.sequence(c, s, e).upper()
    L = G.contig_length("chr5")
    assert G.fetch("chr5", L - 10, L + 100) == tb.sequence("chr5", L - 10, L).upper()
    assert len(G.fetch("chr5", -50, 10)) == 10
    assert G.fetch("chr5", 10, 10) == ""


def test_lift_hg38_roundtrip():
    r = G.lift("chr5", 1_000_000, "GRCh38")
    assert r and r["contig"] == "chr5" and r["strand"] in "+-"
    back = LiftOver(str(Path.home() / ".pyliftover" / "hs1ToHg38.over.chain.gz")).convert_coordinate(r["contig"], r["pos"])
    assert back and back[0][0] == "chr5" and back[0][1] == 1_000_000


def test_lift_grch37_and_hs1():
    r = G.lift("5", 1_000_000, "GRCh37")
    assert r and r["contig"] == "chr5"
    assert G.lift("chr5", 123, "hs1") == {"contig": "chr5", "pos": 123, "strand": "+"}
    assert G.lift("chrUnknown", 5, "GRCh38") is None


def test_lift_interval():
    r = G.lift_interval("chr5", 1_000_000, 1_000_028, "GRCh38")
    assert r["ok"] and abs((r["end"] - r["start"]) - 28) <= 5 and r["contig"] == "chr5"
    d = G.lift_interval("chr5", 1_000_028, 1_000_000, "GRCh38")  # deletion: start > end
    assert d["ok"]


def test_rmsk_minus_strand():
    rows = G.rmsk("chr1", 0, 5_000_000)
    assert rows
    minus = [x for x in rows if x["strand"] == "-" and x["class"] in ("SINE", "LINE")]
    plus = [x for x in rows if x["strand"] == "+" and x["class"] in ("SINE", "LINE")]
    assert minus and plus
    for x in minus + plus:
        assert x["start"] < x["end"] and x["rep_start"] >= 0
        assert x["rep_start"] <= x["rep_end"] + 1, x  # RM emits a few 1-off fragments
        assert x["rep_left"] >= 0
    assert all(set(x) >= {"start", "end", "strand", "name", "class", "family", "div",
                          "rep_start", "rep_end", "rep_left", "id"} for x in rows[:5])
    assert {x["class"] for x in rows} >= {"SINE", "LINE", "Simple_repeat"}
    # interval query returns only overlapping rows
    mid = rows[len(rows) // 2]
    sub = G.rmsk("chr1", mid["start"], mid["end"])
    assert all(x["start"] < mid["end"] and x["end"] > mid["start"] for x in sub) and mid["id"] in {x["id"] for x in sub}


def test_rmsk_C_parsing_raw():
    """Cross-check one 'C' line of the raw .out against the prepared row."""
    import gzip
    with gzip.open(config.DEFAULT.rmsk_out, "rt") as fh:
        for line in fh:
            t = line.split()
            if len(t) > 14 and t[8] == "C" and t[4] == "chrM" and t[9].startswith("tRNA-Gln"):
                break
    rows = [x for x in G.rmsk("chrM", int(t[5]) - 1, int(t[6])) if x["id"] == t[14]]
    assert len(rows) == 1
    x = rows[0]
    assert x["strand"] == "-" and x["rep_left"] == 3 and x["rep_end"] == 72 and x["rep_start"] == 1
    assert x["start"] == int(t[5]) - 1 and x["end"] == int(t[6]) and x["class"] == "tRNA"


def test_tp53():
    tp = [t for t in G.transcripts("chr17", 0, G.contig_length("chr17")) if t["gene"] == "TP53"]
    assert tp
    nm = [t for t in tp if t["id"].startswith("NM_")]
    assert nm
    for t in nm:
        assert t["strand"] == "-" and len(t["exons"]) >= 7 and t["cds"] and t["cds"][0] < t["cds"][1]
        assert t["start"] <= t["cds"][0] and t["cds"][1] <= t["end"]
        assert t["exons"] == sorted(t["exons"]) and t["biotype"] == "mRNA"
    assert any(t["id"] == "NM_000546.6" and len(t["exons"]) == 11 for t in nm)
    # interval query finds it
    t0 = nm[0]
    assert t0["id"] in {t["id"] for t in G.transcripts("chr17", t0["start"] + 100, t0["start"] + 200)}


def test_prep_idempotent():
    import io, contextlib
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        prep_refs()
    assert buf.getvalue().count("up to date") == 2


if __name__ == "__main__":
    for k, v in list(globals().items()):
        if k.startswith("test_"):
            v(); print("ok", k)
