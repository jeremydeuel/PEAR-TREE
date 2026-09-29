# PEAR-TREE - annotate_v2 parallel Dfam scan + germline pre-filter test
#
# The Dfam step scans every clip against the whole model library (1401 curated human models),
# which made annotate unusably slow on the MPN patients. annotate_v2 now splits the clip fasta
# into residue-balanced chunks scanned in parallel, and can skip candidates carried by (nearly)
# every colony (CONFIG['annotate']['min_wt_colonies']). This test locks in that
#   * chunking keeps every record exactly once and balances residues,
#   * the worker count follows dfam_workers, then the LSF allocation,
#   * the chunked scan returns exactly the hits of one unchunked nhmmscan (if HMMER is installed),
#   * min_wt_colonies drops only candidates with too few wild-type colonies (0 keeps all).
#
# Run with:  python test/test_annotate_dfam_parallel.py     (from the repo root)
#        or:  pytest test/test_annotate_dfam_parallel.py

import contextlib
import gzip
import io
import os
import random
import shutil
import subprocess
import sys
import tempfile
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
CONFIG = annotate_v2.CONFIG
VAC = annotate_v2.VariantAnnotationContainer

ALU = ("GGCCGGGCGCGGTGGCTCACGCCTGTAATCCCAGCACTTTGGGAGGCCGAGGCGGGCGGATCACGAGGTCAGGAGATCGAGACC"
       "ATCCCGGCTAAAACGGTGAAACCCCGTCTCTACTAAAAATACAAAAAATTAGCCGGGCGTGGTGGCGGGCGCCTGTAGTCCCAGC"
       "TACTCGGGAGGCTGAGGCAGGAGAATGGCGTGAACCCGGGAGGCGGAGCTTGCAGTGAGCCGAGATCGCGCCACTGCACTCCAGCC")


def _quiet(fn):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn()


def _records(n, seed=0):
    rnd = random.Random(seed)
    recs = []
    for i in range(n):
        if i % 3 == 0:  # Alu fragment, so a real hit exists
            a = rnd.randint(0, len(ALU) - 60)
            seq = ALU[a:a + rnd.randint(40, len(ALU) - a)]
        else:
            seq = "".join(rnd.choice("ACGT") for _ in range(rnd.randint(10, 150)))
        recs.append((f"{rnd.randint(1, 22)}:{i * 1000}-{i * 1000 + 15}:{'LR'[i % 2]}", seq))
    return recs


def _write_fasta_gz(path, recs):
    with gzip.open(path, "wt") as fh:
        for name, seq in recs:
            fh.write(f">{name}\n{seq}\n")


def _read_fasta(path):
    out, name = [], None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:]
            elif name is not None:
                out.append((name, line))
                name = None
    return out


def test_chunks_keep_every_record_once_and_balance():
    with tempfile.TemporaryDirectory() as d:
        recs = _records(500)
        _write_fasta_gz(os.path.join(d, "q.fa.gz"), recs)
        os.makedirs(os.path.join(d, "c"))
        paths = annotate_v2.write_fasta_chunks(os.path.join(d, "q.fa.gz"), os.path.join(d, "c"), 16)
        assert len(paths) == 16
        got = [r for p in paths for r in _read_fasta(p)]
        assert sorted(got) == sorted(recs)
        loads = [sum(len(s) for _, s in _read_fasta(p)) for p in paths]
        assert max(loads) - min(loads) <= max(len(s) for _, s in recs), loads


def test_more_chunks_than_records():
    with tempfile.TemporaryDirectory() as d:
        _write_fasta_gz(os.path.join(d, "q.fa.gz"), _records(3))
        os.makedirs(os.path.join(d, "c"))
        assert len(annotate_v2.write_fasta_chunks(os.path.join(d, "q.fa.gz"), os.path.join(d, "c"), 64)) == 3


def test_worker_count_sources():
    old_cfg, old_env = CONFIG['annotate'].get('dfam_workers'), os.environ.pop('LSB_DJOB_NUMPROC', None)
    try:
        CONFIG['annotate']['dfam_workers'] = None
        os.environ['LSB_DJOB_NUMPROC'] = '12'
        assert annotate_v2.dfam_worker_count() == 12
        CONFIG['annotate']['dfam_workers'] = 3
        assert annotate_v2.dfam_worker_count() == 3
        CONFIG['annotate']['dfam_workers'] = None
        del os.environ['LSB_DJOB_NUMPROC']
        assert annotate_v2.dfam_worker_count() >= 1
    finally:
        CONFIG['annotate']['dfam_workers'] = old_cfg
        os.environ.pop('LSB_DJOB_NUMPROC', None)
        if old_env is not None:
            os.environ['LSB_DJOB_NUMPROC'] = old_env


def test_chunked_scan_equals_single_nhmmscan():
    if not (shutil.which("nhmmscan") and shutil.which("hmmbuild") and shutil.which("hmmpress")):
        print("  (skipped: HMMER not installed)")
        return
    saved = {k: CONFIG['annotate'].get(k) for k in ('hmm', 'dfamscan', 'hmmer', 'dfam_workers')}
    with tempfile.TemporaryDirectory() as d:
        try:
            with open(os.path.join(d, "alu.fa"), "w") as fh:
                fh.write(f">AluTest\n{ALU}\n")
            hmm = os.path.join(d, "lib.hmm")
            subprocess.run(["hmmbuild", "--dna", "-n", "AluTest", hmm, os.path.join(d, "alu.fa")],
                           stdout=subprocess.DEVNULL, check=True)
            subprocess.run(["hmmpress", "-f", hmm], stdout=subprocess.DEVNULL, check=True)
            CONFIG['annotate'].update(hmm=hmm, dfamscan=None, hmmer=None, dfam_workers=4)
            recs = _records(300, seed=1)
            c = object.__new__(VAC)
            c.sample = "PDTEST"
            c.fasta_file = os.path.join(d, "q.fa.gz")
            c.dfam_file = os.path.join(d, "q.dfam")
            _write_fasta_gz(c.fasta_file, recs)
            _quiet(c.generate_dfam_file)
            with open(os.path.join(d, "q.fa"), "w") as fh:
                fh.writelines(f">{n}\n{s}\n" for n, s in recs)
            subprocess.run(["nhmmscan", "--cpu", "1", "--dfamtblout", os.path.join(d, "ref.dfam"), hmm,
                            os.path.join(d, "q.fa")], stdout=subprocess.DEVNULL, check=True)
            rows = lambda p: sorted(l.split()[:14] for l in open(p) if l.strip() and not l.startswith("#"))
            ref = rows(os.path.join(d, "ref.dfam"))
            assert ref, "sanity: the Alu fragments should hit"
            assert rows(c.dfam_file) == ref
            assert not os.path.exists(c.dfam_file + ".chunks") and not os.path.exists(c.dfam_file + ".part")
        finally:
            CONFIG['annotate'].update(saved)


def test_min_wt_colonies_prefilter():
    old = CONFIG['annotate'].get('min_wt_colonies')
    with tempfile.TemporaryDirectory() as d:
        g = os.path.join(d, "g.csv.gz")
        with gzip.open(g, "wt") as fh:
            fh.write(";c1;c2;c3;c4\n")
            fh.write("1:10-20;heterozygous;heterozygous;heterozygous;heterozygous\n")  # germline
            fh.write("1:30-40;heterozygous;heterozygous;heterozygous;wild-type\n")     # 1 wt
            fh.write("1:50-60;heterozygous;wild-type;wild-type;wild-type\n")           # somatic-like
            fh.write("1:70-80;wild-type;wild-type;wild-type;wild-type\n")              # no carrier
        try:
            for min_wt, expect in ((0, {"1:10-20", "1:30-40", "1:50-60"}), (2, {"1:50-60"})):
                CONFIG['annotate']['min_wt_colonies'] = min_wt
                c = object.__new__(VAC)
                c.genotyping_file = g
                c.insertions = {k: annotate_v2.Insertion(k, "aaaaaaCGT", "ACGtttttt")
                                for k in ("1:10-20", "1:30-40", "1:50-60", "1:70-80")}
                _quiet(c.read_genotyping)
                assert set(c.insertions) == expect, (min_wt, set(c.insertions))
        finally:
            CONFIG['annotate']['min_wt_colonies'] = old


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
