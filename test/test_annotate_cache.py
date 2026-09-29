# PEAR-TREE - annotate_v2 tmp-cache regression test
#
# annotate_v2 caches its clip fasta and the dfam / bowtie2 outputs derived from it under
# CONFIG['annotate']['tmp'], keyed only by sample name. It used to reuse any non-empty cached
# file, so a leftover from an EARLIER discovery run of the same sample was silently read against
# a new candidate set: in the MPN trees only ~1% of candidates got a Dfam hit or a mapping, every
# other candidate fell through to 'artefact', and the surviving calls all sat near chromosome
# starts (the region the earlier partial run had covered). This test locks in that
#   * a cached fasta is reused only when it matches the current insertions exactly,
#   * otherwise it is rewritten and the derived dfam/sam files are discarded,
#   * a dfam/sam file naming insertions outside the current list is a hard error,
#   * the left/right Dfam counters are not swapped.
#
# Run with:  python test/test_annotate_cache.py     (from the repo root)
#        or:  pytest test/test_annotate_cache.py

import contextlib
import gzip
import io
import os
import sys
import tempfile
import types
import importlib.util

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, REPO)

# annotate_v2 imports pysam at module load; the paths tested here do not use it.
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

# clipped (inserted) sequence is lower case: at the start of the left read, the end of the right read
LEFT = "ggccgggcgcggtggctcacgaaaaaaaaaaGATTACAGATTACAGATTACA"
RIGHT = "TGTACATGTACATGTACAggccgggcgcggtggctcacgcctgtaatccc"


def _container(workdir, names):
    c = object.__new__(VAC)  # skip __init__: no insertions/genotyping files needed
    c.sample = "PDTEST"
    c.fasta_file = os.path.join(workdir, "PDTEST.fa.gz")
    c.dfam_file = os.path.join(workdir, "PDTEST.dfam")
    c.sam_file = os.path.join(workdir, "PDTEST.sam")
    c.local_sam_file = os.path.join(workdir, "PDTEST.local.sam")
    c.insertions = {n: Insertion(n, LEFT, RIGHT) for n in names}
    return c


def _touch_derived(c):
    for p in (c.dfam_file, c.sam_file, c.local_sam_file):
        with open(p, "w") as fh:
            fh.write("cached\n")


def _quiet(fn):
    with contextlib.redirect_stdout(io.StringIO()) as out:
        fn()
    return out.getvalue()


def _dfam_line(seqname, model="AluY", strand="+"):
    return f"{model} DF000000001 {seqname} 50.0 1e-10 0.1 1 100 {strand} 1 30 1 30 311 test element\n"


def test_stale_fasta_is_regenerated_and_derived_files_dropped():
    with tempfile.TemporaryDirectory() as d:
        old = _container(d, ["9:1000-1010", "9:2000-2010"])
        _quiet(old.generate_fasta_file)
        _touch_derived(old)
        new = _container(d, ["9:1000-1010", "1:150000000-150000010"])
        _quiet(new.generate_fasta_file)
        with gzip.open(new.fasta_file, "rt") as fh:
            fasta = fh.read()
        assert ">1:150000000-150000010:R" in fasta
        assert "9:2000-2010" not in fasta
        for p in (new.dfam_file, new.sam_file, new.local_sam_file):
            assert not os.path.exists(p), f"stale {p} was kept"


def test_matching_fasta_keeps_cached_derived_files():
    with tempfile.TemporaryDirectory() as d:
        c = _container(d, ["9:1000-1010", "9:2000-2010"])
        _quiet(c.generate_fasta_file)
        _touch_derived(c)
        out = _quiet(_container(d, ["9:1000-1010", "9:2000-2010"]).generate_fasta_file)
        assert "reusing cached fasta" in out
        for p in (c.dfam_file, c.sam_file, c.local_sam_file):
            assert os.path.exists(p), f"valid cached {p} was deleted"


def test_truncated_fasta_is_regenerated():
    with tempfile.TemporaryDirectory() as d:
        c = _container(d, ["9:1000-1010"])
        _quiet(c.generate_fasta_file)
        with open(c.fasta_file, "rb") as fh:
            data = fh.read()
        with open(c.fasta_file, "wb") as fh:
            fh.write(data[: len(data) // 2])  # interrupted write
        _touch_derived(c)
        _quiet(c.generate_fasta_file)
        with gzip.open(c.fasta_file, "rt") as fh:
            assert ">9:1000-1010:L" in fh.read()
        assert not os.path.exists(c.dfam_file)


def test_dfam_with_foreign_insertion_is_an_error():
    with tempfile.TemporaryDirectory() as d:
        c = _container(d, ["9:1000-1010"])
        with open(c.dfam_file, "w") as fh:
            fh.write(_dfam_line("9:1000-1010:L"))
            fh.write(_dfam_line("12:108422219-108422236:R"))  # from another run
        try:
            _quiet(c.read_dfam)
        except RuntimeError as e:
            assert "12:108422219-108422236" in str(e)
        else:
            raise AssertionError("read_dfam accepted a dfam file from a different candidate set")


def test_dfam_left_right_counts_not_swapped():
    with tempfile.TemporaryDirectory() as d:
        c = _container(d, ["9:1000-1010"])
        with open(c.dfam_file, "w") as fh:
            fh.write(_dfam_line("9:1000-1010:L"))
            fh.write(_dfam_line("9:1000-1010:L", model="AluSx"))
            fh.write(_dfam_line("9:1000-1010:R"))
        out = _quiet(c.read_dfam)
        assert len(c.insertions["9:1000-1010"].left_dfams) == 2
        assert "found 2 dfam annotations left and 1 dfam annotations right" in out, out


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
