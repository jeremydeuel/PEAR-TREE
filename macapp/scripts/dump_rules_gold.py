#!/usr/bin/env python3
"""Gold cases for the PTRules (Swift) port of annotate_v2's classification rules.

Runs the PINNED Python (main 9edde22: tools/annotate_v2.py, tools/rte/locus_class.py) from a
`git archive` of the repo -- the repo itself is only read -- and writes JSON cases
{kind, id, group, config, evidence, expect} to macapp/.fixtures/gold_rules/:

  tests.json      every Insertion / GeneModel / locus_class / element_class call the 9edde22
                  test files make (test_annotate_*.py, test_rte_locus_class.py), driven by the
                  tests' own fixtures (instrumented at module load, no test code changed)
  synthetic.json  thousands of mutants of those scenarios + targeted random generators
  real.json       fixture-run loci (macapp/.fixtures/runs): combined.txt.gz junctions, evidence
                  clips, splice rows, annotated.csv maps (MAPQ unknown) and RTE columns
  coverage.json   which `return` lines of _conclusion_no_site / _element_conclusion were hit

Evidence is serialised in PTRules.RuleEvidence's JSON shape. Lazily fetched resources are
captured by RECORDING proxies around the lift-over and the discovery genome while the expected
values are computed, so each case carries exactly the lifts / windows the Python asked for.

Run:  /Users/jeremy/Documents/PEAR_TREE-review/venv/bin/python macapp/scripts/dump_rules_gold.py
"""
import argparse
import copy
import csv
import gzip
import importlib.machinery as IM
import importlib.util
import inspect
import io
import json
import os
import random
import subprocess
import sys
import tempfile
import types
from collections import Counter, defaultdict

REPO = "/Users/jeremy/Documents/PEAR_TREE"
PIN = "9edde22"
HERE = os.path.dirname(os.path.abspath(__file__))
MACAPP = os.path.dirname(HERE)
OUT = os.path.join(MACAPP, ".fixtures", "gold_rules")
RUNS = os.path.join(MACAPP, ".fixtures", "runs")

# CONFIG['annotate'] keys the rules read, with the code defaults (mirrors PTRules.RuleConfig)
DEFAULTS = {
    'polya_min_len': 12, 'require_polya_hallmark': False, 'sva_min_bits': 5.0,
    'pseudogene_require_exon_junction': False, 'sv_min_mapq': 30, 'sv_min_distance': 1000,
    'sv_clip_min_len': 25, 'sv_clip_min_entropy': 1.9, 'sv_clip_max_at': 0.72,
    'complex_ins_min_len': 20, 'complex_ins_min_entropy': 1.6, 'str_min_run': 14,
    'dup_min_match': 18, 'dup_min_entropy': 1.7, 'sv_adj_min_clip': 8, 'sv_adj_min_total': 15,
    'sv_adj_max_microhomology': 10, 'sv_adj_max_seam': 6, 'sv_adj_end_trim': 2,
    'sv_adj_min_entropy': 1.2, 'sv_balanced': True, 'sv_bal_min_clip': 25, 'sv_bal_probe': 60,
    'sv_bal_min_mapq': 0, 'sv_bal_min_entropy': 1.5, 'sv_bal_max_mismatch': 0.04,
    'sv_bal_max_loss': 100, 'sv_bal_max_dup': 20, 'sv_bal_window': 600, 'sv_bal_flank_near': 50,
    'sv_bal_flank_near_match': 10, 'sv_bal_flank_match': 14, 'flankleak_min': 30,
    'partner_clip_min_len': 25, 'partner_clip_min_entropy': 1.5, 'partner_clip_max_at': 0.8,
    'partner_max_span': 10000, 'local_min_mapq': 20, 'local_min_qcov': 20, 'gt_core_min_len': 30,
    'gt_core_max_queries': 20, 'gt_core_min_support': 2, 'rte_remap_assembly': 'hs1',
    'splice_donor_window': 6, 'splice_acceptor_window': 3, 'splice_ppt_window': 17,
    'splice_branch_window': 45, 'promoter_core_up': 250, 'promoter_core_down': 250,
    'promoter_up': 2000, 'promoter_down': 500, 'dfam_pad_len': 50, 'dfam_pad_min_len': 30,
    'dfam_pad_max_polya_frac': 0.9,
}
BOOL_KEYS = {'require_polya_hallmark', 'pseudogene_require_exon_junction', 'sv_balanced'}
FLOAT_KEYS = {k for k, v in DEFAULTS.items() if isinstance(v, float)}
GM_KEYS = {'splice_donor_window': 'donor_window', 'splice_acceptor_window': 'acceptor_window',
           'splice_ppt_window': 'ppt_window', 'splice_branch_window': 'branch_window',
           'promoter_core_up': 'prom_core_up', 'promoter_core_down': 'prom_core_down',
           'promoter_up': 'prom_up', 'promoter_down': 'prom_down'}

CASES = []            # all recorded cases (dicts), in order
SEEN = set()          # dedupe key
CURRENT = ["-"]       # current test id
DEPTH = [0]
ELEMENT_STRINGS = set()
COVER = Counter()     # (func, line) over every call while computing expectations
POOL = []             # (module, Insertion deep copy, genome, lift, gene_model) for mutation
MODULES = []          # instrumented annotate_v2 modules


# ------------------------------------------------------------------ recording proxies
class RecLift:
    def __init__(self, inner):
        self.inner, self.log = inner, {}

    def convert_coordinate(self, c, p, s='+'):
        hits = self.inner.convert_coordinate(c, p, s)
        h = hits[0] if hits else None
        self.log[(c, int(p), s)] = None if h is None else (h[0], int(h[1]), h[2])
        return hits


class RecGenome:
    def __init__(self, inner):
        self.inner, self.log = inner, {}

    def fetch(self, c, s, e):
        try:
            r = self.inner.fetch(c, s, e)
        except Exception:
            self.log[(c, int(s), int(e))] = ''
            raise
        self.log[(c, int(s), int(e))] = r if isinstance(r, str) else str(r)
        return r


class ShiftLift:
    """pyliftover stand-in: `contigs` lift by a fixed offset (optionally strand-flipping)."""
    def __init__(self, offset, contigs=None, flip=False, rename=None):
        self.offset, self.contigs, self.flip, self.rename = offset, contigs, flip, rename

    def convert_coordinate(self, c, p, s='+'):
        if self.contigs is not None and c not in self.contigs:
            return []
        s2 = {'+': '-', '-': '+'}.get(s, s) if self.flip else s
        return [((self.rename or {}).get(c, c), p + self.offset, s2, 1)]


class HashGenome:
    """Deterministic pseudo-random genome (any contig / coordinate), plus planted regions."""
    def __init__(self, seed=0, regions=None):
        self.seed, self.regions = seed, regions or {}

    def fetch(self, contig, start, end):
        bare = contig[3:] if contig.startswith('chr') else contig
        start = max(0, start)
        out = []
        for i in range(start, end):
            ch = None
            for off, seq in self.regions.get(bare, ()):
                if off <= i < off + len(seq):
                    ch = seq[i - off]
                    break
            if ch is None:
                ch = "ACGT"[(hash((self.seed, bare, i // 7)) ^ (i * 2654435761)) >> 3 & 3]
            out.append(ch)
        return ''.join(out)


# ------------------------------------------------------------------ serialisation
def cfg_dict(A, gm=None):
    a = A.CONFIG['annotate']
    out = {}
    for k, d in DEFAULTS.items():
        v = a.get(k, d)
        if k in BOOL_KEYS:
            v = bool(v)
        elif k in FLOAT_KEYS:
            v = float(v)
        elif isinstance(d, int):
            v = int(v)
        out[k] = v
    if gm is not None:
        for k, attr in GM_KEYS.items():
            out[k] = int(getattr(gm, attr))
    return out


def ser_dfam(m):
    return dict(model=m.model, bits=float(m.bits), hmmStart=int(m.hmm_start), hmmEnd=int(m.hmm_end),
                strand=m.strand, aliStart=int(m.ali_start), aliEnd=int(m.ali_end),
                modelLength=int(m.model_length), source='pipeline')


def ser_rmsk(r):
    cls = r.repClass
    if isinstance(cls, list):
        assert r.repFamily is None
        cls = cls[0]
    else:
        assert r.repFamily is not None
    return dict(repName=r.repName, repClass=cls, repFamily=r.repFamily, strand=r.strand, source='pipeline')


def ser_map(t):
    pos, q, rmsks, strand = t
    return dict(pos=pos, mapq=None if q is None else int(q), strand=strand or '',
                rmsk=[ser_rmsk(r) for r in (rmsks or [])], source='pipeline')


def ser_local(t):
    c, p, s, qcov, q = t
    return dict(contig=c, pos=int(p), strand=s or '', qcov=int(qcov), mapq=None if q is None else int(q),
                source='pipeline')


def ser_evidence(ins, lift_log, genome_log, has_lift, has_genome, gm):
    ev = dict(
        title=ins.title, leftSeq=ins.left_seq or '', rightSeq=ins.right_seq or '',
        evidenceLeft=ins.evidence_left or '', evidenceRight=ins.evidence_right or '',
        nIns=int(ins.nins), nWt=int(ins.nwt), nArt=int(ins.nart),
        leftDfams=[ser_dfam(m) for m in ins.left_dfams], rightDfams=[ser_dfam(m) for m in ins.right_dfams],
        flankLeakDemoted=True,
        leftMaps=[ser_map(t) for t in ins.left_maps], rightMaps=[ser_map(t) for t in ins.right_maps],
        leftLocalMaps=[ser_local(t) for t in ins.left_local_maps],
        rightLocalMaps=[ser_local(t) for t in ins.right_local_maps],
        leftExons=[dict(gene=g, start=int(s), end=int(e), source='pipeline') for g, s, e in ins.left_exons],
        rightExons=[dict(gene=g, start=int(s), end=int(e), source='pipeline') for g, s, e in ins.right_exons],
        spliceHits=[dict(gene=g, side=sd, nExons=int(n), source='pipeline') for g, sd, n in ins.splice_hits],
        reciprocalPartner=ins.reciprocal_partner,
        exonJunctionProven=ins.exon_junction_proven,
        gtQueries=int(ins.gt_queries),
        gtDfams=[dict(side=s, query=int(q), hit=ser_dfam(m)) for s, q, m in ins.gt_dfams],
        gtLeftMaps=[ser_map(t) for t in ins.gt_left_maps], gtRightMaps=[ser_map(t) for t in ins.gt_right_maps],
        remapLift=None, discoveryGenome=None, siteGenes=None, rte=None,
        provenance={'leftSeq': 'pipeline', 'rightSeq': 'pipeline'},
    )
    if has_lift:
        ev['remapLift'] = dict(source='pipeline', lifts=[
            dict(contig=c, pos=p, strand=s, result=None if r is None else dict(contig=r[0], pos=r[1], strand=r[2]))
            for (c, p, s), r in sorted(lift_log.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2]))])
    if has_genome:
        ev['discoveryGenome'] = dict(source='pipeline', windows=[
            dict(contig=c, start=s, end=e, seq=q) for (c, s, e), q in sorted(genome_log.items())])
    if gm is not None:
        loc = ins._parse_locus()
        genes = []
        if loc is not None:
            cands = gm._candidates(loc[0], (loc[1] + loc[2]) // 2) or []
            genes = [dict(name=n, strand=st, exons=[[int(a), int(b)] for a, b in ex]) for gs, ge, n, st, ex in cands]
        ev['siteGenes'] = genes
    return ev


def make_tracer(A):
    nosite, elem = A.Insertion._conclusion_no_site.__code__, A.Insertion._element_conclusion.__code__
    first = {}

    def local(name):
        def lt(frame, event, arg):
            if event == 'return':
                COVER[(name, frame.f_lineno)] += 1
                first.setdefault(name, frame.f_lineno)
            return lt
        return lt

    def tracer(frame, event, arg):
        if event == 'call':
            if frame.f_code is nosite:
                return local('_conclusion_no_site')
            if frame.f_code is elem:
                return local('_element_conclusion')
        return None
    return tracer, first


def snapshot(A, ins, case_id, group, orig):
    """Serialise `ins` and compute the expected values with recording proxies in place."""
    I = A.Insertion
    lift0 = I._remap_lifter()
    genome0 = I._discovery_genome()
    rl = RecLift(lift0) if lift0 is not None else None
    rg = RecGenome(genome0) if genome0 is not None else None
    saved = (I._REMAP_LIFT, I._GENOME)
    I._REMAP_LIFT, I._GENOME = rl, rg
    gm = getattr(ins, 'gene_model', None)
    DEPTH[0] += 1
    tracer, first = make_tracer(A)
    try:
        c = copy.copy(ins)
        sys.settrace(tracer)
        try:
            concl = orig['conclusion'](c)
        finally:
            sys.settrace(None)
        expect = dict(
            conclusion=concl,
            elementClass=A.VariantAnnotationContainer.element_class(concl),
            gtCore=c.gt_core,
            hasLeftPolyA=bool(c.has_left_polyA()), hasRightPolyA=bool(c.has_right_polyA()),
            partnerConflict=orig['_partner_conflict'](copy.copy(ins)),
            breakpointSv=orig['_breakpoint_sv_subtype'](copy.copy(ins)),
            balancedSv=orig['_balanced_breakpoint_sv'](copy.copy(ins)),
            provirus=orig['_provirus_conclusion'](copy.copy(ins)),
            flankLeakLeft=[bool(orig['_dfam_is_flank_leak'](ins, d, 'left')) for d in ins.left_dfams],
            flankLeakRight=[bool(orig['_dfam_is_flank_leak'](ins, d, 'right')) for d in ins.right_dfams],
            site=(lambda s: None if s is None else list(s))(copy.copy(ins).site()),
            noSiteBranchLine=first.get('_conclusion_no_site'),
            elementBranchLine=first.get('_element_conclusion'),
        )
        ev = ser_evidence(ins, rl.log if rl else {}, rg.log if rg else {}, rl is not None, rg is not None, gm)
    finally:
        DEPTH[0] -= 1
        I._REMAP_LIFT, I._GENOME = saved
    case = dict(kind='insertion', id=case_id, group=group, config=cfg_dict(A, gm), evidence=ev, expect=expect)
    add_case(case)
    return case


def add_case(case):
    key = json.dumps({k: v for k, v in case.items() if k not in ('id', 'group')}, sort_keys=True)
    if key in SEEN:
        return False
    SEEN.add(key)
    CASES.append(case)
    return True


# ------------------------------------------------------------------ instrumentation
def instrument(A):
    I, VAC, GM = A.Insertion, A.VariantAnnotationContainer, A.GeneModel
    orig = {n: getattr(I, n) for n in ('conclusion', '_partner_conflict', '_breakpoint_sv_subtype',
                                       '_balanced_breakpoint_sv', '_provirus_conclusion',
                                       '_dfam_is_flank_leak', 'gt_query_seqs')}
    A._gold_orig = orig
    MODULES.append(A)

    def entry(name):
        f = orig[name]

        def w(self, *a, **k):
            if DEPTH[0] == 0:
                cid = f"{CURRENT[0]}#{len(CASES)}"
                snapshot(A, self, cid, 'tests', orig)
                POOL.append((A, copy.deepcopy(self), I._REMAP_LIFT, I._GENOME, getattr(self, 'gene_model', None),
                             copy.deepcopy(A.CONFIG['annotate'])))
            return f(self, *a, **k)
        return w
    for n in ('conclusion', '_partner_conflict', '_breakpoint_sv_subtype', '_balanced_breakpoint_sv',
              '_provirus_conclusion', '_dfam_is_flank_leak'):
        setattr(I, n, entry(n))

    def gtq(self, reads):
        out = orig['gt_query_seqs'](self, reads)
        if DEPTH[0] == 0:
            add_case(dict(kind='gt_query', id=f"{CURRENT[0]}#{len(CASES)}", group='tests', config=cfg_dict(A),
                          leftSeq=self.left_seq, rightSeq=self.right_seq,
                          reads=[list(r) for r in reads], expect=[list(x) for x in out]))
        return out
    I.gt_query_seqs = gtq

    ec = VAC.element_class

    def ecw(conclusion):
        ELEMENT_STRINGS.add(conclusion)
        return ec(conclusion)
    VAC.element_class = staticmethod(ecw)

    link = VAC.link_reciprocal_translocations

    def linkw(self, window=100000):
        if DEPTH[0] > 0:
            return link(self, window)
        keys = list(self.insertions)
        grp = 'synthetic' if CURRENT[0].startswith('synthetic') else 'tests'
        pre = {k: snapshot(A, self.insertions[k], f"{CURRENT[0]}#link-{k}", grp, orig) for k in keys}
        link(self, window)
        DEPTH[0] += 1
        try:
            post = {k: orig['conclusion'](copy.copy(self.insertions[k])) for k in keys}
        finally:
            DEPTH[0] -= 1
        add_case(dict(kind='reciprocal', id=f"{CURRENT[0]}#{len(CASES)}", group=grp, config=cfg_dict(A),
                      window=window, evidences=[pre[k]['evidence'] for k in keys],
                      expect=[dict(partner=self.insertions[k].reciprocal_partner, conclusion=post[k]) for k in keys]))
    VAC.link_reciprocal_translocations = linkw

    ann = GM.annotate

    def annw(self, contig, lo, hi):
        out = ann(self, contig, lo, hi)
        if DEPTH[0] == 0:
            cands = self._candidates(contig, (lo + hi) // 2) or []
            cfg = cfg_dict(A, self)
            add_case(dict(kind='site', id=f"{CURRENT[0]}#{len(CASES)}", group='tests', config=cfg,
                          contig=contig, lo=lo, hi=hi,
                          genes=[dict(name=n, strand=st, exons=[[a, b] for a, b in ex]) for gs, ge, n, st, ex in cands],
                          expect=list(out)))
        return out
    GM.annotate = annw


def ser_rte_record(rec):
    def dv(v):
        return dict(text=str(v), truthy=bool(v), noneOrEmpty=(v is None or v == ""))
    return dict(element=rec.element, structure=rec.structure, tags=list(rec.tags), consensus=rec.consensus or '',
                tprtCall=rec.tprt_call, detail={str(k): dv(v) for k, v in rec.detail.items()}, source='pipeline')


def ser_sources(lib, sids):
    out = []
    for sid in sids:
        src = lib.sources.get(sid) if lib is not None else None
        if src:
            out.append(dict(id=sid, fields={str(k): str(v) for k, v in src.items() if v is not None}))
    return out


def instrument_lc(M):
    f = M.locus_class

    def w(legacy_class, rec=None, lib=None, templated_source=None, assembly="hs1"):
        out = f(legacy_class, rec, lib, templated_source, assembly)
        sids = []
        if rec is not None:
            sid = next((t.split("=", 1)[1] for t in rec.tags if t.startswith("TD3P_SOURCE=")), None)
            if sid:
                sids.append(sid)
        hit = None
        if legacy_class == "templated_insertion" and templated_source is not None:
            hit = M.flank_source_at(lib, templated_source[0], templated_source[1], assembly)
            if hit:
                sids.append(hit[0])
        add_case(dict(kind='rte_locus_class', id=f"{CURRENT[0]}#{len(CASES)}", group='tests',
                      legacy=legacy_class, record=None if rec is None else ser_rte_record(rec),
                      sources=ser_sources(lib, sids), flankHit=None if hit is None else [hit[0], int(hit[1])],
                      expect=list(out)))
        return out
    M.locus_class = w

    fsa = M.flank_source_at

    def fw(lib, contig, pos, assembly="hs1", max_masked=0.5, pad=25):
        out = fsa(lib, contig, pos, assembly, max_masked, pad)
        if lib is not None and str(CURRENT[0]).startswith('test_'):
            srcs, flanks = [], {}
            for sid, src in lib.sources.items():
                if src.get(f"{assembly}_chrom") == contig:
                    srcs.append(dict(id=sid, fields={str(k): str(v) for k, v in src.items() if v is not None}))
                    fk = src.get("flank_3p") or sid
                    if fk in lib.flanks3:
                        flanks[fk] = lib.flanks3[fk]
            add_case(dict(kind='flank_source', id=f"{CURRENT[0]}#{len(CASES)}", group='tests', contig=contig,
                          pos=pos, assembly=assembly, sources=srcs, flanks=flanks,
                          expect=None if out is None else [out[0], int(out[1])]))
        return out
    M.flank_source_at = fw


_orig_exec = IM.SourceFileLoader.exec_module


def _exec_module(self, module):
    _orig_exec(self, module)
    f = (getattr(module, '__file__', '') or '').replace(os.sep, '/')
    if f.endswith('tools/annotate_v2.py'):
        instrument(module)
    elif f.endswith('tools/rte/locus_class.py'):
        instrument_lc(module)


# ------------------------------------------------------------------ (a) the test files
def install_pytest_stub():
    pt = types.ModuleType('pytest')

    class _Mark:
        def parametrize(self, names, values, **kw):
            def deco(fn):
                fn._gold_params = ([n.strip() for n in names.split(',')], list(values))
                return fn
            return deco

        def __getattr__(self, name):
            return lambda *a, **k: (lambda fn: fn)
    pt.mark = _Mark()
    pt.fixture = lambda *a, **k: (a[0] if a and callable(a[0]) else (lambda fn: fn))

    class _Raises:
        def __init__(self, exc, *a, **k):
            self.exc = exc

        def __enter__(self):
            return self

        def __exit__(self, t, v, tb):
            return t is not None and issubclass(t, self.exc)
    pt.raises = _Raises
    pt.approx = lambda x, **k: x
    sys.modules['pytest'] = pt


def run_tests(root):
    import pathlib
    files = sorted(f for f in os.listdir(os.path.join(root, 'test'))
                   if (f.startswith('test_annotate_') or f == 'test_rte_locus_class.py') and f.endswith('.py'))
    report = {}
    for fn in files:
        path = os.path.join(root, 'test', fn)
        base = fn[:-3]
        CURRENT[0] = f"{base}:<module>"
        try:
            spec = importlib.util.spec_from_file_location(f"gold_{base}", path)
            mod = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(mod)
        except SystemExit as e:
            report[f"{base}:<module>"] = f"exit {e.code}"
            continue
        for name, f in sorted(vars(mod).items()):
            if not (name.startswith('test_') and callable(f)):
                continue
            CURRENT[0] = f"{base}:{name}"
            params = getattr(f, '_gold_params', None)
            runs = [()] if params is None else [tuple(v) if isinstance(v, (tuple, list)) else (v,) for v in params[1]]
            for args in runs:
                kw = {}
                if 'tmp_path' in inspect.signature(f).parameters:
                    kw['tmp_path'] = pathlib.Path(tempfile.mkdtemp())
                try:
                    f(*args, **kw)
                    report[CURRENT[0]] = 'pass'
                except Exception as e:      # the 9edde22 tests should pass; record if not
                    report[CURRENT[0]] = f"FAIL {type(e).__name__}: {e}"
    return report


# ------------------------------------------------------------------ (b) synthetic cases
MODELS = ["AluY", "AluSx", "AluYa5", "AluJb", "L1HS_3end", "L1HS_5end", "L1PA2_3end", "L1PA3", "L1MC4_3end",
          "SVA_E", "SVA_F", "SVA_D", "MIR", "MER41B", "HERVK", "LTR12C", "L2a"]
RMSKS = [("AluY", "SINE/Alu"), ("AluSz", "SINE/Alu"), ("L1PA2", "LINE/L1"), ("L1HS", "LINE/L1"),
         ("L1MC4", "LINE/L1"), ("MIR", "SINE/MIR"), ("MER41B", "LTR/ERV1"), ("(AC)n", "Simple_repeat"),
         ("SVA_E", "Retroposon/SVA"), ("L2a", "LINE/L2"), ("A-rich", "Low_complexity"), ("ALR", "Satellite")]
CONTIGS = ["chr1", "chr2", "chr5", "chr9", "chr13", "chrX", "1", "9", "13"]


def rnd(rng, n, alpha="ACGT"):
    return ''.join(rng.choice(alpha) for _ in range(n))


def split_junction(seq, side):
    """(insert, flank) of a junction string."""
    if side == 'L':
        i = next((k for k, ch in enumerate(seq) if ch.isupper()), len(seq))
        return seq[:i], seq[i:]
    i = next((k for k, ch in enumerate(seq) if ch.islower()), len(seq))
    return seq[i:], seq[:i]


def join_junction(ins, flank, side):
    return ins + flank if side == 'L' else flank + ins


def mk_dfam(A, rng, model=None, clip_len=60, strand=None):
    m = model or rng.choice(MODELS)
    st = strand or rng.choice("+-")
    a, b = sorted(rng.sample(range(1, max(3, clip_len + 5)), 2))
    if st == '-' and rng.random() < 0.7:
        a, b = b, a
    hs = rng.randint(1, 6000)
    line = [m, "ACC", "q", f"{rng.choice([0.5, 3, 4.9, 5, 5.1, 12, 25.5, 40, 61.6, 90])}", "1e-10", "0.0",
            str(hs), str(hs + rng.randint(10, 300)), st, str(a), str(b), str(a), str(b),
            str(rng.choice([312, 1400, 2000, 6000])), "desc"]
    return A.Dfam_Annotation(line)


def mk_rmsk(A, rng):
    name, cls = rng.choice(RMSKS)
    return A.RepeatMasker_Annotation(["100", "0", "0", "0", "chr1", "1", "300", "300", rng.choice("+-C"), name, cls,
                                      "1", "300", "1"])


def mk_map(A, rng, ins, near=False):
    loc = ins._parse_locus()
    if loc and (near or rng.random() < 0.4):
        c = rng.choice([loc[0], "chr" + loc[0] if not loc[0].startswith("chr") else loc[0]])
        p = max(1, loc[1] + rng.choice([-1, 1]) * rng.choice([5, 200, 999, 1000, 1500, 50000, 2_500_000]))
    else:
        c, p = rng.choice(CONTIGS), rng.randint(1000, 200_000_000)
    st = rng.choice("+-")
    q = rng.choice([None, 0, 1, 19, 20, 29, 30, 42, 60])
    rm = [mk_rmsk(A, rng) for _ in range(rng.choice([0, 0, 1, 1, 2]))]
    return (f"{c}:{p}{st}", q, rm, st)


def mk_local(rng, ins):
    loc = ins._parse_locus()
    if loc and rng.random() < 0.5:
        c, p = loc[0], loc[1] + rng.choice([-1, 1]) * rng.choice([3, 500, 999, 5000])
    else:
        c, p = rng.choice(CONTIGS), rng.randint(1000, 1_000_000)
    return (c, max(0, p), rng.choice("+-"), rng.choice([10, 19, 20, 40]), rng.choice([None, 5, 19, 20, 24, 40]))


def mutate_seq(rng, seq, side):
    ins, flank = split_junction(seq, side)
    op = rng.randrange(6)
    if op == 0 and ins:                                   # point mutation in the clip
        k = rng.randrange(len(ins))
        ins = ins[:k] + rng.choice("acgt") + ins[k + 1:]
    elif op == 1:                                         # truncate / extend the clip
        ins = ins[:rng.randint(0, len(ins))] if rng.random() < 0.5 else ins + rnd(rng, rng.randint(1, 30)).lower()
        if side == 'L' and rng.random() < 0.5:
            ins = ins[::-1]
    elif op == 2:                                         # poly-A / poly-T flush to the flank
        n = rng.choice([5, 11, 12, 13, 20, 30])
        ins = (ins + 'a' * n) if side == 'L' else ('t' * n + ins)
    elif op == 3:                                         # strip a poly-A
        ins = ins.rstrip('a') if side == 'L' else ins.lstrip('t')
    elif op == 4 and flank:                               # mutate / shorten the flank
        k = rng.randrange(len(flank))
        flank = flank[:k] + rng.choice("ACGT") + flank[k + 1:]
        if rng.random() < 0.3:
            flank = flank[:max(0, len(flank) - rng.randint(1, 20))] if side == 'L' else flank[rng.randint(0, min(20, len(flank))):]
    else:                                                 # hexamer / STR motif inside the clip
        motif = rng.choice(["ccctctccctct", "agagggagaggg", "ccctct", "cacacacacacacacaca", "tcatcatcatcatca"])
        k = rng.randint(0, len(ins))
        ins = ins[:k] + motif + ins[k:]
    return join_junction(ins, flank, side)


def mutate(A, rng, ins):
    ops = rng.sample(range(14), rng.choice([1, 1, 2, 3]))
    for op in ops:
        if op == 0:
            ins.left_seq = mutate_seq(rng, ins.left_seq, 'L')
        elif op == 1:
            ins.right_seq = mutate_seq(rng, ins.right_seq, 'R')
        elif op == 2:
            side = rng.choice(['left_dfams', 'right_dfams'])
            lst = getattr(ins, side)
            if lst and rng.random() < 0.4:
                lst.pop(rng.randrange(len(lst)))
            else:
                lst.append(mk_dfam(A, rng))
        elif op == 3:
            for lst in (ins.left_dfams, ins.right_dfams):
                for m in lst:
                    if rng.random() < 0.5:
                        m.strand = '+' if m.strand == '-' else '-'
                    if rng.random() < 0.3:
                        m.model = rng.choice(MODELS)
                    if rng.random() < 0.3:
                        m.bits = rng.choice([1.0, 5.0, 30.0, 80.0])
        elif op == 4:
            side = rng.choice(['left_maps', 'right_maps'])
            lst = getattr(ins, side)
            if lst and rng.random() < 0.4:
                lst.pop(rng.randrange(len(lst)))
            else:
                lst.append(mk_map(A, rng, ins))
        elif op == 5:
            for side in ('left_maps', 'right_maps'):
                setattr(ins, side, [(p, rng.choice([q, None, 0, 30, 60]), r, s) for p, q, r, s in getattr(ins, side)])
        elif op == 6:
            getattr(ins, rng.choice(['left_local_maps', 'right_local_maps'])).append(mk_local(rng, ins))
        elif op == 7:
            g = rng.choice(["GAPDH", "RPL3", "TDG"])
            for _ in range(rng.randint(1, 3)):
                s = rng.randint(0, 10) * 1000
                getattr(ins, rng.choice(['left_exons', 'right_exons'])).append((g, s, s + 200))
        elif op == 8:
            ins.splice_hits.append((rng.choice(["UQCR10", "TDG"]), rng.choice(["LEFT", "RIGHT"]), rng.randint(1, 4)))
        elif op == 9:
            ins.reciprocal_partner = rng.choice([None, "chr2:1000", "9:5000"])
        elif op == 10:
            ins.gt_queries = rng.randint(0, 5)
            ins.gt_dfams = [(rng.choice(['left', 'right']), rng.randint(0, 3),
                             mk_dfam(A, rng, model=rng.choice(["AluY", "AluSx", "L1HS_5end", "L1PA2_3end", "SVA_E", "MER41B"])))
                            for _ in range(rng.randint(0, 5))]
            if rng.random() < 0.3:
                ins.gt_right_maps = [mk_map(A, rng, ins)]
        elif op == 11:
            side = rng.choice(['L', 'R'])
            src = ins.left_seq if side == 'L' else ins.right_seq
            ev = mutate_seq(rng, src, side) if rng.random() < 0.7 else ''
            if side == 'L':
                ins.evidence_left = ev
            else:
                ins.evidence_right = ev
        elif op == 12:
            ins.exon_junction_proven = rng.choice([None, True, False])
        elif op == 13:
            loc = ins._parse_locus()
            if loc and rng.random() < 0.5:
                d = rng.choice([-25, -5, -2, 0, 1, 3, 10, 13])
                ins.title = f"{loc[0]}:{loc[1]}-{loc[1] + d}"
            else:
                ins.title = rng.choice(["chr7:5000-5003", "1:109660358-109660367", "chr2:99670833-99670814",
                                        "13:26476066-26476063", "test"])
    return ins


CONFIG_VARIANTS = [
    {}, {'require_polya_hallmark': True}, {'polya_min_len': 6}, {'polya_min_len': 20},
    {'sva_min_bits': 30}, {'pseudogene_require_exon_junction': True}, {'sv_balanced': False},
    {'sv_min_mapq': 20}, {'sv_bal_min_mapq': 30}, {'gt_core_min_support': 1}, {'sv_min_distance': 100},
]


def with_context(A, genome, lift, cfg, fn):
    I = A.Insertion
    saved = (I._REMAP_LIFT, I._GENOME, dict(A.CONFIG['annotate']))
    I._REMAP_LIFT, I._GENOME = lift, genome
    A.CONFIG['annotate'].clear()
    A.CONFIG['annotate'].update(cfg)
    try:
        return fn()
    finally:
        I._REMAP_LIFT, I._GENOME = saved[0], saved[1]
        A.CONFIG['annotate'].clear()
        A.CONFIG['annotate'].update(saved[2])


def synth_gene_model(A, rng, ins):
    loc = ins._parse_locus()
    gm = A.GeneModel(None, {})
    if loc is None:
        return gm
    c, s = loc[0], loc[1]
    genes = []
    for k in range(rng.randint(0, 3)):
        gs = s + rng.randint(-3000, 300)
        exons, p = [], gs
        for _ in range(rng.randint(1, 4)):
            ln = rng.randint(50, 400)
            exons.append((p, p + ln))
            p += ln + rng.randint(1, 900)
        genes.append((exons[0][0], exons[-1][1], f"G{k}", rng.choice("+-"), tuple(exons)))
    if genes:
        gm.genes[c] = sorted(genes)
        gm._maxspan[c] = max(ge - gs for gs, ge, *_ in genes)
    return gm


def gen_balanced(A, rng):
    """A partner breakpoint read across: left clip = partner ref ending at bp, right = starting."""
    P = rnd(rng, 400)
    bp = 200
    loss = rng.choice([0, 0, 4, 15, -6, 130])
    L = P[bp - rng.randint(25, 70):bp]
    R = P[bp + max(0, loss):bp + max(0, loss) + rng.randint(25, 70)] if loss >= 0 else P[bp + loss:bp + loss + 50]
    if rng.random() < 0.3:                                  # untemplated seam
        seam = rnd(rng, rng.randint(1, 3))
        L, R = L + seam, R
    if rng.random() < 0.2:
        k = rng.randrange(len(L))
        L = L[:k] + rng.choice("ACGT") + L[k + 1:]
    orient = rng.choice("+-")
    pc = rng.choice(["9", "13", "2"])
    poff = rng.choice([1_000_000, 26_000_000])
    seq = P if orient == '+' else A.Insertion._rc(P)
    genome = HashGenome(rng.randint(0, 9), {pc: [(poff, seq)]})
    title = f"13:{26476066}-{26476066 + rng.choice([-3, 0, 2])}"
    ins = A.Insertion(title, L.lower() + rnd(rng, 60), rnd(rng, 60) + R.lower())
    anchor = poff + (bp if orient == '+' else len(P) - bp)
    ins.right_maps = [(f"chr{pc}:{anchor + rng.randint(-30, 30)}{orient}", rng.choice([1, 33, 60]), [], orient)]
    if rng.random() < 0.3:
        ins.left_local_maps = [(f"chr{pc}", anchor, orient, 30, 20)]
    return ins, genome


def gen_adjacent(A, rng):
    """Plain deletion / tandem duplication: clips are the reference across the breakpoint."""
    G = rnd(rng, 300)
    x = 150
    d = rng.choice([-21, -10, -5, 10, 13, 30])
    mh = rng.choice([0, 0, 2])
    seam = rnd(rng, rng.choice([0, 0, 2])).lower()
    if d < 0:          # deletion of G[x:x-d]
        left_flank, right_flank = G[x - d:x - d + 80], G[x - 80:x]
    else:              # duplication of G[x-d:x]
        left_flank, right_flank = G[x - d:x - d + 80], G[x - 80 + d:x + d] if False else G[x - 80:x]
    lclip = right_flank[-rng.randint(8, 30):].lower() + seam
    rclip = seam + left_flank[:rng.randint(8, 30)].lower()
    start = 10_000
    title = f"chr{rng.randint(1, 5)}:{start}-{start + d + mh}"
    ins = A.Insertion(title, lclip + left_flank, right_flank + rclip)
    genome = HashGenome(1, {}) if rng.random() < 0.5 else None
    return ins, genome


def gen_provirus(A, rng):
    I = A.Insertion
    U3, U5 = I._LTR_U3_EXT, I._LTR_U5_3P
    body = rnd(rng, rng.choice([20, 40, 200]))
    sin = rng.random() < 0.5
    ltr5 = U3[:rng.choice([23, 30])] + ("" if sin else rnd(rng, 300)) + I._LTR_R_5P + rnd(rng, 30)
    prov = ltr5 + body + U5
    if rng.random() < 0.5:
        prov = I._revcomp(prov)
    nib = rng.choice([0, 0, 1, 2, 12, 18, 30])
    lclip = prov[-rng.randint(25, 120):]
    if nib:
        lclip = lclip[:-nib]
    rclip = prov[:rng.randint(25, 120)]
    if rng.random() < 0.3:
        k = rng.randrange(20)
        rclip = rclip[:k] + rng.choice("ACGT") + rclip[k + 1:]
    left = lclip.lower() + rnd(rng, 50)
    right = rnd(rng, 50) + (rclip.lower() if rng.random() < 0.8 else rnd(rng, 30).lower())
    return A.Insertion(f"chr{rng.randint(1, 9)}:{rng.randint(1, 10**8)}-{rng.randint(1, 10**8)}", left, right), None


def gen_random(A, rng):
    """Random element-ish junction with random evidence."""
    lclip = rnd(rng, rng.randint(0, 80)).lower()
    rclip = rnd(rng, rng.randint(0, 80)).lower()
    if rng.random() < 0.4:
        lclip += 'a' * rng.choice([6, 12, 25])
    if rng.random() < 0.4:
        rclip = 't' * rng.choice([6, 12, 25]) + rclip
    s = rng.randint(1000, 10**8)
    ins = A.Insertion(f"{rng.choice(CONTIGS)}:{s}-{s + rng.randint(-5, 20)}",
                      lclip + rnd(rng, rng.randint(10, 80)), rnd(rng, rng.randint(10, 80)) + rclip)
    for _ in range(rng.choice([0, 1, 2])):
        getattr(ins, rng.choice(['left_dfams', 'right_dfams'])).append(mk_dfam(A, rng))
    for _ in range(rng.choice([0, 0, 1, 2])):
        getattr(ins, rng.choice(['left_maps', 'right_maps'])).append(mk_map(A, rng, ins))
    if rng.random() < 0.2:
        ins.left_local_maps.append(mk_local(rng, ins))
    return ins, None


def gen_l1_rmsk(A, rng):
    """Mapped-only RTE paths (rmsk annotations without Dfam) with poly-A permutations."""
    s = rng.randint(1000, 10**8)
    lclip = rnd(rng, 40).lower() + ('a' * 15 if rng.random() < 0.4 else '')
    rclip = ('t' * 15 if rng.random() < 0.4 else '') + rnd(rng, 40).lower()
    ins = A.Insertion(f"chr3:{s}-{s + 12}", lclip + rnd(rng, 40), rnd(rng, 40) + rclip)
    for side in ('left_maps', 'right_maps'):
        if rng.random() < 0.8:
            st = rng.choice("+-")
            rm = [A.RepeatMasker_Annotation(["100", "0", "0", "0", "chr1", "1", "300", "300", rng.choice("+-"),
                                             nm, cl, "1", "300", "1"])
                  for nm, cl in rng.sample(RMSKS[:6], rng.randint(1, 2))]
            getattr(ins, side).append((f"chr4:{rng.randint(1, 10**8)}{st}", rng.choice([0, 1, 60]), rm, st))
    if rng.random() < 0.5:
        getattr(ins, rng.choice(['left_dfams', 'right_dfams'])).append(
            mk_dfam(A, rng, model=rng.choice(["AluY", "L1HS_3end", "L1PA2", "AluSx"])))
    return ins, None


def gen_dfam_rmsk(A, rng):
    """Dfam x rmsk x poly-A x strand permutations (the strand-gated Alu / L1 acceptance paths)."""
    s = rng.randint(1000, 10**8)
    lclip = rnd(rng, rng.randint(30, 60)).lower() + ('a' * 15 if rng.random() < 0.4 else '')
    rclip = ('t' * 15 if rng.random() < 0.4 else '') + rnd(rng, rng.randint(30, 60)).lower()
    ins = A.Insertion(f"chr3:{s}-{s + 12}", lclip + rnd(rng, 40), rnd(rng, 40) + rclip)
    names = [("AluY", "SINE/Alu"), ("AluSx", "SINE/Alu"), ("L1PA2", "LINE/L1"), ("L1HS", "LINE/L1"), ("MIR", "SINE/MIR")]
    for side in ('left_maps', 'right_maps'):
        for _ in range(rng.choice([0, 1, 1, 2])):
            st = rng.choice("+-")
            rm = [A.RepeatMasker_Annotation(["100", "0", "0", "0", "chr1", "1", "300", "300", rng.choice("+-"),
                                             nm, cl, "1", "300", "1"])
                  for nm, cl in rng.sample(names, rng.choice([0, 1, 1, 2]))]
            getattr(ins, side).append((f"chr4:{rng.randint(1, 10**8)}{st}", rng.choice([0, 1, 60]), rm, st))
    for side in ('left_dfams', 'right_dfams'):
        for _ in range(rng.choice([0, 1, 1, 2])):
            getattr(ins, side).append(mk_dfam(A, rng, model=rng.choice(["AluY", "AluSx", "L1HS_3end", "L1PA2", "MIR"])))
    return ins, None


def run_synthetic(A, n_mut, seed):
    rng = random.Random(seed)
    orig = A._gold_orig
    base_cfg = dict(A.CONFIG['annotate'])
    made = 0
    pool = list(POOL)
    for i in range(n_mut):
        tag = 'mut'
        if pool and rng.random() < 0.5:
            mod, ins0, lift, genome, gm, cfg = pool[rng.randrange(len(pool))]
            ins = mutate(mod, rng, copy.deepcopy(ins0))
            if rng.random() < 0.15:
                lift = rng.choice([None, ShiftLift(0), ShiftLift(509857, {"chr1"}), ShiftLift(0, flip=True),
                                   ShiftLift(-2000, rename={"chr4": "chr9"})])
            if rng.random() < 0.15:
                genome = rng.choice([None, HashGenome(rng.randint(0, 99))])
            if rng.random() < 0.1:
                gm = synth_gene_model(mod, rng, ins)
            cfg = dict(cfg)
        else:
            mod = A
            tag = 'gen'
            gen = rng.choice([gen_balanced, gen_balanced, gen_adjacent, gen_provirus, gen_random, gen_random,
                              gen_l1_rmsk, gen_dfam_rmsk, gen_dfam_rmsk, gen_dfam_rmsk])
            ins, genome = gen(A, rng)
            lift = rng.choice([None, None, ShiftLift(0), ShiftLift(0, flip=True)])
            gm = synth_gene_model(A, rng, ins) if rng.random() < 0.15 else None
            cfg = dict(base_cfg)
        cfg.update(rng.choice(CONFIG_VARIANTS) if rng.random() < 0.35 else {})
        ins.gene_model = gm
        with_context(mod, genome, lift, cfg,
                     lambda: snapshot(mod, ins, f"synthetic-{tag}#{i}", 'synthetic', mod._gold_orig))
        made += 1
    return made


def run_reciprocal_synthetic(A, n, seed):
    rng = random.Random(seed)
    for i in range(n):
        inss = []
        for k in range(rng.randint(2, 4)):
            ca, cb = rng.sample(["chr1", "chr2", "chr7", "chr13"], 2)
            pa = rng.randint(10_000, 1_000_000)
            ins = A.Insertion(f"{ca}:{pa}-{pa + 10}", "gcattgacctaggtcaagcttgaccatgca" + "TGCAGTCAGTCTGACAGTCA",
                              "TGCAGTCAGTCTGACAGTCA" + "ttcaggcatactgacatctgagctacatgc")
            pb = rng.randint(10_000, 1_000_000)
            ins.left_maps = [(f"{cb}:{pb}+", rng.choice([30, 60]), [], "+")]
            inss.append(ins)
        # plant reciprocal pairs
        if len(inss) >= 2 and rng.random() < 0.8:
            a, b = inss[0], inss[1]
            la = a._parse_locus()
            lb = b._parse_locus()
            a.left_maps = [(f"{lb[0]}:{lb[1] + rng.randint(-50_000, 50_000)}+", 60, [], "+")]
            b.left_maps = [(f"{la[0]}:{la[1] + rng.choice([5, 99_000, 150_000])}+", 60, [], "+")]
        cont = A.VariantAnnotationContainer.__new__(A.VariantAnnotationContainer)
        cont.insertions = {f"k{k}": x for k, x in enumerate(inss)}
        CURRENT[0] = f"synthetic-gen-reciprocal#{i}"
        with_context(A, None, None, {}, lambda: cont.link_reciprocal_translocations())


# ------------------------------------------------------------------ (c) real fixture loci
def read_combined(path):
    sides = {}
    with gzip.open(path, 'rt') as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            h = h.strip()
            if not h:
                continue
            seq = fh.readline().strip()
            fh.readline()
            fh.readline()
            sides.setdefault(h[1:-2], {})[h[-1]] = seq
    return sides


def run_real(A, lib, flank_source_at):
    from tools.rte.record import RteRecord
    VAC = A.VariantAnnotationContainer
    n = 0
    for P in sorted(os.listdir(RUNS)) if os.path.isdir(RUNS) else []:
        d = os.path.join(RUNS, P)
        comb = os.path.join(d, f"{P}.combined.txt.gz")
        ann = os.path.join(d, f"{P}.annotated.csv.gz")
        if not (os.path.exists(comb) and os.path.exists(ann)):
            continue
        sides = read_combined(comb)
        ev = {}
        evp = os.path.join(d, f"{P}.insertions.evidence.tsv.gz")
        if os.path.exists(evp):
            with gzip.open(evp, 'rt') as fh:
                for r in csv.DictReader((l for l in fh if l.strip()), delimiter="\t"):
                    ev.setdefault(r.get("insertion_id") or "", {})[(r.get("side") or "").upper()] = \
                        (r.get("clip_consensus") or "").strip(".")
        splice = defaultdict(list)
        sp = os.path.join(d, f"{P}.combined.splice.tsv")
        if os.path.exists(sp):
            with open(sp) as fh:
                fh.readline()
                for line in fh:
                    p = line.rstrip("\n").split("\t")
                    if len(p) >= 4 and p[3].isdigit():
                        splice[p[0]].append((p[1], p[2], int(p[3])))
        with gzip.open(ann, 'rt') as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        for row in rows:
            key = row['locus']
            if key not in sides:
                continue
            for variant in ('seqs', 'maps'):
                ins = A.Insertion(key, sides[key].get('L', ''), sides[key].get('R', ''))
                ins.evidence_left = ev.get(key, {}).get('LEFT', '')
                ins.evidence_right = ev.get(key, {}).get('RIGHT', '')
                ins.splice_hits = list(splice.get(key, []))
                ins.nins, ins.nwt, ins.nart = int(row['n_ins']), int(row['n_wt']), int(row['n_art'])
                if variant == 'maps':
                    for col, attr in (('left_map', 'left_maps'), ('right_map', 'right_maps')):
                        v = row[col]
                        if v in ('.', ''):
                            continue
                        parts = v.split(',')
                        if len(v) >= 80:
                            parts = parts[:-1]           # truncated at 80 chars
                        for p in parts:
                            st = p[-1] if p[-1] in '+-' else ''
                            getattr(ins, attr).append((p, None, [], st))
                    if not (ins.left_maps or ins.right_maps):
                        continue
                ins.gene_model = None
                case = with_context(A, None, None, {}, lambda: snapshot(A, ins, f"{P}:{key}:{variant}", 'real', A._gold_orig))
                # tools/rte record from the RTE columns -> the container's locus_class
                rec = None
                if row.get('element', '.') not in ('.', ''):
                    detail = {}
                    if row.get('rte_detail', '.') not in ('.', ''):
                        for kv in row['rte_detail'].split(';'):
                            if kv:
                                k, _, v = kv.partition('=')
                                detail[k] = v
                    rec = RteRecord(key, element=row['element'], structure=row['structure'],
                                    tags=[] if row['tags'] in ('.', '') else row['tags'].split(','),
                                    consensus=detail.get('consensus', ''), tprt_call=row['tprt_call'])
                    rec.detail = detail
                cont = VAC.__new__(VAC)
                cont.rte_records = {key: rec} if rec is not None else {'__other__': object()}
                cont.rte_lib = lib
                concl = case['expect']['conclusion']
                cls, lconcl = cont.locus_class(key, concl)
                m = VAC._TEMPLATED_SOURCE.search(concl)
                sids, hits = [], []
                if rec is not None:
                    sid = next((t.split("=", 1)[1] for t in rec.tags if t.startswith("TD3P_SOURCE=")), None)
                    if sid:
                        sids.append(sid)
                if m:
                    h = flank_source_at(lib, m.group(1), int(m.group(2)), 'hs1')
                    hits.append(dict(contig=m.group(1), pos=int(m.group(2)),
                                     sourceId=h[0] if h else None, offset=int(h[1]) if h else None))
                    if h:
                        sids.append(h[0])
                case['evidence']['rte'] = dict(record=None if rec is None else ser_rte_record(rec),
                                               sources=ser_sources(lib, sids), templatedFlankHits=hits)
                case['expect']['cls'] = cls
                case['expect']['locusConclusion'] = lconcl
                case['expect']['pipelineClass'] = row['class']
                case['expect']['pipelineConclusion'] = row['conclusion']
                n += 1
    return n


# ------------------------------------------------------------------ committed subset
RTE_UNIT_TESTS = ("test_positive_legacy_classes_are_kept", "test_unconfident_rte_does_not_override",
                  "test_orphan_td_needs_credible_source", "test_pseudogene_needs_exon_junction",
                  "test_templated_source_in_unmasked_l1_flank_without_rte_record")


def write_subset(cases):
    """~60 cases covering every branch hit, SYNTHETIC sequences only (generator cases, the
    synthetic gene model / RTE-record unit tests, RNG-built genotyping reads): no patient data."""
    out, per = [], Counter()
    for c in cases:
        cid = c['id']
        if c['kind'] == 'insertion' and cid.startswith('synthetic-gen#'):
            e = c['expect']
            k = (e['noSiteBranchLine'], e['elementBranchLine'])
            if per[k] < 1:
                per[k] += 1
                out.append(c)
        elif c['kind'] == 'reciprocal' and cid.startswith('synthetic-gen') and per['recip'] < 3 \
                and any(x['partner'] for x in c['expect']):
            per['recip'] += 1
            out.append(c)
        elif c['kind'] == 'site' and cid.startswith('test_annotate_site') and per['site'] < 6:
            per['site'] += 1
            out.append(c)
        elif c['kind'] == 'rte_locus_class' and any(t in cid for t in RTE_UNIT_TESTS) and per['rte'] < 8:
            per['rte'] += 1
            out.append(c)
        elif c['kind'] == 'gt_query' and cid.startswith('test_annotate_gt_core') and per['gtq'] < 3:
            per['gtq'] += 1
            out.append(c)
    dst = os.path.join(MACAPP, 'Tests', 'PTRulesTests', 'GoldSubset.json')
    with open(dst, 'w') as o:
        json.dump(out, o, indent=0, separators=(',', ':'))
    print(f"subset: {len(out)} cases -> {dst}")


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--synthetic', type=int, default=4000)
    ap.add_argument('--seed', type=int, default=20261130)
    ap.add_argument('--no-real', action='store_true')
    args = ap.parse_args()
    root = tempfile.mkdtemp(prefix='ptrules_gold_')
    subprocess.run(f"git -C {REPO} archive {PIN} tools src test resources | tar -x -C {root}", shell=True, check=True)
    with open(os.path.join(root, 'src', 'config.py'), 'w') as o:      # gitignored: a minimal stub
        o.write("CONFIG = {'annotate': {}, 'combine_insertions': {}}\n")
    sys.path.insert(0, root)
    sys.path.insert(0, os.path.join(root, 'test'))
    os.chdir(root)
    IM.SourceFileLoader.exec_module = _exec_module
    install_pytest_stub()
    os.environ.setdefault('TMPDIR', tempfile.gettempdir())

    report = run_tests(root)
    n_tests = len(CASES)
    for s in sorted(ELEMENT_STRINGS):
        add_case(dict(kind='element_class', id=f"element_class#{len(CASES)}", group='tests', conclusion=s,
                      expect=MODULES[0].VariantAnnotationContainer.element_class(s)))
    tests = CASES[:]
    print(f"tests: {len(tests)} cases ({n_tests} recorded calls); test results: "
          f"{sum(1 for v in report.values() if v == 'pass')} pass, "
          f"{[k for k, v in report.items() if v != 'pass']} not")

    # a fresh, instrumented module for synthetic / real cases
    spec = importlib.util.spec_from_file_location("gold_annotate_v2", os.path.join(root, 'tools', 'annotate_v2.py'))
    A = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(A)
    A.Insertion._REMAP_LIFT = None
    A.Insertion._GENOME = None
    start = len(CASES)
    run_synthetic(A, args.synthetic, args.seed)
    run_reciprocal_synthetic(A, 60, args.seed + 1)
    synthetic = CASES[start:]
    print(f"synthetic: {len(synthetic)} cases")

    real = []
    if not args.no_real:
        from tools.rte.library import RteLibrary
        from tools.rte.locus_class import flank_source_at
        lib = RteLibrary(os.path.join(root, 'resources', 'rte_library'))
        start = len(CASES)
        COVER_before = Counter(COVER)
        run_real(A, lib, flank_source_at)
        real = CASES[start:]
        print(f"real: {len(real)} cases")

    os.makedirs(OUT, exist_ok=True)
    for name, cases in (('tests', tests), ('synthetic', synthetic), ('real', real)):
        with open(os.path.join(OUT, f"{name}.json"), 'w') as o:
            json.dump(cases, o, separators=(',', ':'))
    # branch coverage of the Python side: return lines of the two decision functions
    import ast
    src = open(os.path.join(root, 'tools', 'annotate_v2.py')).read()
    tree = ast.parse(src)
    ret_lines = {}
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef) and node.name in ('_conclusion_no_site', '_element_conclusion'):
            ret_lines[node.name] = sorted({n.lineno for n in ast.walk(node) if isinstance(n, ast.Return)})
    cov = {fn: {str(l): COVER.get((fn, l), 0) for l in lines} for fn, lines in ret_lines.items()}
    by_group = {g: Counter() for g in ('tests', 'synthetic', 'real')}
    for c in CASES:
        if c['kind'] == 'insertion':
            e = c['expect']
            by_group[c['group']][('_conclusion_no_site', e['noSiteBranchLine'])] += 1
            if e['elementBranchLine']:
                by_group[c['group']][('_element_conclusion', e['elementBranchLine'])] += 1
    cov_first = {g: {f"{fn}:{l}": n for (fn, l), n in sorted(cnt.items(), key=lambda kv: (kv[0][0], kv[0][1] or 0))}
                 for g, cnt in by_group.items()}
    unhit = {fn: [l for l in lines if COVER.get((fn, l), 0) == 0] for fn, lines in ret_lines.items()}
    with open(os.path.join(OUT, 'coverage.json'), 'w') as o:
        json.dump(dict(all_calls=cov, first_call_by_group=cov_first, unhit=unhit, test_report=report), o, indent=1)
    print("unhit return lines:", unhit)
    write_subset(CASES)
    print(f"wrote {OUT}")


if __name__ == '__main__':
    main()
