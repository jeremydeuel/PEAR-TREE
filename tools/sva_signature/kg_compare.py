#!/usr/bin/env python3
"""Local 1kG A/B for the SVA rules: what would 'poly-A required for class SVA' and the
end-signature do to known germline MEIs, in every local run folder.

Truth: 1000 Genomes MEI sites, matched by position (+/- WINDOW bp) to annotated loci.
  GRCh38 runs : 1KGP 30x GATK-SV/MELT sites   (tools/fetch_1kg_mei_grch38.sh)
  GRCh37 runs : 1000G phase-3 integrated SV map, SVTYPE ALU / LINE1 / SVA (hs37d5)
This scores GERMLINE recall only. Never read non-overlap with 1kG as evidence about a somatic
call.

Per run it reads <P>.annotated.csv.gz (class, left_polyA / right_polyA) and
<P>.insertions.evidence.tsv.gz (clip consensus). The signature is clip-only (no contigs
outside the review documents) and only evaluable where both junctions have a clip and flank.

Usage:
  python3 tools/sva_signature/kg_compare.py --runs /Users/jeremy/Documents/hsc_results \
      --truth38 analysis/sva_signature/truth/1kg.mei.grch38.sites.vcf.gz \
      --truth37 analysis/sva_signature/truth/1kg.phase3.mei.hs37d5.sites.vcf.gz
"""
import argparse
import bisect
import collections
import csv
import glob
import gzip
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sva_signature as S  # noqa: E402

csv.field_size_limit(10 ** 9)
WINDOW = 50


def load_truth(path):
    """{chrom(no 'chr'): sorted [(pos, type, af)]}"""
    d = collections.defaultdict(list)
    with gzip.open(path, 'rt') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            info, alt = f[7], f[4]
            m = re.search(r'SVTYPE=([A-Z0-9]+)', info)
            t = None
            for key in ('ALU', 'LINE1', 'SVA'):
                if key in alt or (m and m.group(1) == key):
                    t = key
            if t is None:
                continue
            m = re.search(r'(?:^|;)AF=([0-9.eE+-]+)', info)
            af = float(m.group(1)) if m else float('nan')
            d[f[0].replace('chr', '')].append((int(f[1]), t, af))
    for c in d:
        d[c].sort()
    return d


def match(truth, chrom, start, end):
    lst = truth.get(chrom.replace('chr', ''))
    if not lst:
        return None
    lo, hi = min(start, end) - WINDOW, max(start, end) + WINDOW
    i = bisect.bisect_left(lst, (lo, '', 0.0))
    best = None
    while i < len(lst) and lst[i][0] <= hi:
        if best is None or lst[i][1] == 'SVA':
            best = lst[i]
        i += 1
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--runs', default='/Users/jeremy/Documents/hsc_results')
    ap.add_argument('--truth38', required=True)
    ap.add_argument('--truth37', required=True)
    ap.add_argument('--assemblies', default=os.path.join(S.REPO, 'analysis', 'sva_signature',
                                                         'out', 'loci_scored.tsv'),
                    help='loci_scored.tsv from sva_signature.py (patient -> assembly)')
    ap.add_argument('--out', default=os.path.join(S.REPO, 'analysis', 'sva_signature', 'out'))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    lib = S.Library(os.path.join(S.REPO, 'resources', 'rte_library', 'consensus.fa'),
                    os.path.join(S.HERE, 'mast2_exon1_cap.fa'))
    truth = {'GRCh38': load_truth(a.truth38), 'GRCh37': load_truth(a.truth37)}
    for k, t in truth.items():
        c = collections.Counter(x[1] for v in t.values() for x in v)
        sys.stderr.write('%s truth: %s\n' % (k, dict(c)))
    asm = {}
    if os.path.exists(a.assemblies):
        with open(a.assemblies) as fh:
            for r in csv.DictReader(fh, delimiter='\t'):
                asm[r['patient']] = r['assembly']

    rows = []
    per_patient = []
    for ann_path in sorted(glob.glob(os.path.join(a.runs, '*', '*.annotated.csv.gz'))):
        p = os.path.basename(os.path.dirname(ann_path))
        ev_path = os.path.join(a.runs, p, p + '.insertions.evidence.tsv.gz')
        if not os.path.exists(ev_path):
            sys.stderr.write('%s: no evidence table, skipped\n' % p)
            continue
        ann = []
        with gzip.open(ann_path, 'rt') as fh:
            for r in csv.DictReader(fh, delimiter='\t'):
                ann.append(r)
        if not ann:
            continue
        assembly = asm.get(p) or ('GRCh38' if ann[0]['locus'].startswith('chr') else 'GRCh37')
        T = truth[assembly]
        todo = []
        n1kg = collections.Counter()
        for r in ann:
            try:
                chrom, span = r['locus'].rsplit(':', 1)
                s, e = (int(x) for x in span.split('-'))
            except ValueError:
                continue
            m = match(T, chrom, s, e)
            if m:
                n1kg[m[1]] += 1
            if m or r['class'] == 'SVA':
                todo.append((r, e - s, m))
        need = {r['locus'] for r, _, _ in todo}
        clips = collections.defaultdict(dict)
        with gzip.open(ev_path, 'rt') as fh:
            for r in csv.DictReader(fh, delimiter='\t'):
                if r['insertion_id'] in need:
                    clips[r['insertion_id']][r['side']] = r['clip_consensus']
        for r, gap, m in todo:
            c = clips.get(r['locus'], {})
            lclip, lflank = S.split_clip(c.get('LEFT', ''), 'L')
            rclip, rflank = S.split_clip(c.get('RIGHT', ''), 'R')
            evaluable = (min(len(lclip), len(rclip)) >= 15 and min(len(lflank), len(rflank)) >= 15)
            level, call, five = 'not_evaluable', False, ''
            if evaluable:
                tsd_ok = S.TSD_RANGE[0] <= gap <= S.TSD_RANGE[1]
                in_ref = S.flank_is_sva(lflank, lib) or S.flank_is_sva(rflank, lib)
                res = S.classify([rclip], [lclip], lib, tsd_ok, in_ref)
                level = (res['level'] or '-') + ('+veto' if res['veto'] else '')
                call, five = res['call'], res['five_feat']
            # poly-A as the pipeline records it, and as measured on whatever clip exists
            ann_pa = r.get('left_polyA') == 'Y' or r.get('right_polyA') == 'Y'
            clip_pa = max(S.polya_suffix(lclip) if lclip else 0,
                          S.polya_suffix(S.rc(rclip)) if rclip else 0)
            src = ('composite' if r['conclusion'].startswith('SVA (composite') else
                   'RTE-promoted' if r['class'] == 'SVA' else '')
            rows.append(dict(patient=p, assembly=assembly, locus=r['locus'], cls=r['class'],
                             conclusion=r['conclusion'], element=r['element'],
                             structure=r['structure'], tprt_call=r['tprt_call'],
                             germline=r.get('joint_best') == 'ROOT', kg=m[1] if m else '',
                             kg_af=m[2] if m else '', ann_polyA=ann_pa, clip_polyA=clip_pa,
                             evaluable=evaluable, sig_level=level, sig_call=call,
                             five_feat=five, sva_src=src,
                             rte_polya_len=r.get('polya_len') or '0',
                             tprt_score=r.get('tprt_score') or ''))
        per_patient.append((p, assembly, len(ann), dict(n1kg)))
        sys.stderr.write('%s %s: %d loci, 1kG matches %s, scored %d\n' % (
            p, assembly, len(ann), dict(n1kg), len(todo)))

    cols = list(rows[0].keys())
    with open(os.path.join(a.out, 'kg_loci.tsv'), 'w') as fh:
        fh.write('\t'.join(cols) + '\n')
        for r in rows:
            fh.write('\t'.join(str(r[c]) for c in cols) + '\n')

    out = []
    w = out.append
    w('# 1kG germline A/B for the SVA rules (generated by kg_compare.py)\n')
    w('Match window +/- %d bp. Germline recall only.\n' % WINDOW)
    for assembly in ('GRCh38', 'GRCh37', 'all'):
        R = [r for r in rows if assembly == 'all' or r['assembly'] == assembly]
        npat = len({r['patient'] for r in R})
        if not R:
            continue
        w('\n## %s (%d runs)\n' % (assembly, npat))
        w('### 1kG-matched loci by truth type and current class\n')
        w('| 1kG type | n | class SVA | class ALU | class LINE1 | unknown | other |')
        w('|---|---|---|---|---|---|---|')
        for t in ('SVA', 'ALU', 'LINE1'):
            sub = [r for r in R if r['kg'] == t]
            c = collections.Counter(r['cls'] for r in sub)
            other = len(sub) - c['SVA'] - c['ALU'] - c['LINE1'] - c['unknown']
            w('| %s | %d | %d | %d | %d | %d | %d |' % (t, len(sub), c['SVA'], c['ALU'],
                                                       c['LINE1'], c['unknown'], other))

        def block(title, sub):
            n = len(sub)
            if not n:
                w('\n%s: none\n' % title)
                return
            ev = [r for r in sub if r['evaluable']]
            w('\n**%s**: n=%d (%.1f per run)\n' % (title, n, n / npat))
            w('- pipeline poly-A flag (left_polyA or right_polyA = Y): %d (%.1f%%); without: %d'
              % (sum(r['ann_polyA'] for r in sub), 100.0 * sum(r['ann_polyA'] for r in sub) / n,
                 sum(not r['ann_polyA'] for r in sub)))
            w('- poly-A >= %d bp at a junction in the clip consensus: %d (%.1f%%)' % (
                S.POLYA_MIN, sum(r['clip_polyA'] >= S.POLYA_MIN for r in sub),
                100.0 * sum(r['clip_polyA'] >= S.POLYA_MIN for r in sub) / n))
            w('- neither poly-A measure: %d (%.1f%%)' % (
                sum(not r['ann_polyA'] and r['clip_polyA'] < S.POLYA_MIN for r in sub),
                100.0 * sum(not r['ann_polyA'] and r['clip_polyA'] < S.POLYA_MIN
                            for r in sub) / n))
            lv = collections.Counter(r['sig_level'] for r in ev)
            w('- signature evaluable: %d; called %d (%.1f%% of evaluable): %s' % (
                len(ev), sum(r['sig_call'] for r in ev),
                100.0 * sum(r['sig_call'] for r in ev) / len(ev) if ev else 0,
                ', '.join('%s=%d' % kv for kv in lv.most_common())))
            s = collections.Counter((r['sva_src'], r['tprt_call']) for r in sub if r['sva_src'])
            if s:
                w('- how it became SVA: ' + ', '.join('%s/%s=%d' % (k[0], k[1], v)
                                                      for k, v in s.most_common(8)))

        w('\n### Effect on class SVA\n')
        block('class SVA and 1kG SVA (the recall to hold)',
              [r for r in R if r['cls'] == 'SVA' and r['kg'] == 'SVA'])
        block('class SVA and 1kG ALU/LINE1 (wrong family by 1kG)',
              [r for r in R if r['cls'] == 'SVA' and r['kg'] in ('ALU', 'LINE1')])
        block('class SVA, germline (ROOT), not in 1kG',
              [r for r in R if r['cls'] == 'SVA' and not r['kg'] and r['germline']])
        block('class SVA, not germline, not in 1kG',
              [r for r in R if r['cls'] == 'SVA' and not r['kg'] and not r['germline']])
        w('\n### Signature on 1kG loci that are not class SVA\n')
        block('1kG SVA, other class (possible gains)',
              [r for r in R if r['cls'] != 'SVA' and r['kg'] == 'SVA'])
        block('1kG ALU, class not SVA (false-SVA control)',
              [r for r in R if r['cls'] != 'SVA' and r['kg'] == 'ALU'])
        block('1kG LINE1, class not SVA (false-SVA control)',
              [r for r in R if r['cls'] != 'SVA' and r['kg'] == 'LINE1'])
        # AF split of the 1kG SVA loci that the poly-A requirement would drop
        lost = [r for r in R if r['cls'] == 'SVA' and r['kg'] == 'SVA' and not r['ann_polyA']
                and r['clip_polyA'] < S.POLYA_MIN]
        if lost:
            af = [r['kg_af'] for r in lost if r['kg_af'] == r['kg_af']]
            w('\n1kG SVA, class SVA, no poly-A by either measure: %d loci (%d distinct sites); AF '
              '>=0.5: %d, 0.1-0.5: %d, <0.1: %d' % (
                  len(lost), len({(r['assembly'], r['locus']) for r in lost}),
                  sum(x >= 0.5 for x in af), sum(0.1 <= x < 0.5 for x in af),
                  sum(x < 0.1 for x in af)))
    w('\n## Candidate rules for keeping class SVA (all runs)\n')
    w('poly-A = pipeline flag, or >= %d bp in the clip consensus, or RTE polya_len >= %d. '
      'Loci outside 1kG are NOT all false: 1kG is incomplete, most of all phase 3.\n'
      % (S.POLYA_MIN, S.POLYA_MIN))

    def pa(r):
        try:
            rte = float(r['rte_polya_len'])
        except ValueError:
            rte = 0
        return r['ann_polyA'] or r['clip_polyA'] >= S.POLYA_MIN or rte >= S.POLYA_MIN

    rules = [
        ('current', lambda r: True),
        ('poly-A required', pa),
        ('tprt_call == TPRT', lambda r: r['tprt_call'] == 'TPRT'),
        ('RTE-promoted needs TPRT; composite unchanged',
         lambda r: r['sva_src'] == 'composite' or r['tprt_call'] == 'TPRT'),
        ('TPRT or poly-A', lambda r: r['tprt_call'] == 'TPRT' or pa(r)),
        ('TPRT and poly-A', lambda r: r['tprt_call'] == 'TPRT' and pa(r)),
        ('RTE-promoted needs TPRT and poly-A; composite needs TPRT or poly-A',
         lambda r: (r['tprt_call'] == 'TPRT' or pa(r)) if r['sva_src'] == 'composite'
         else (r['tprt_call'] == 'TPRT' and pa(r))),
        ('poly-A or end-signature', lambda r: pa(r) or r['sig_call']),
    ]
    groups = [('1kG SVA (keep)', lambda r: r['kg'] == 'SVA'),
              ('germline, not in 1kG', lambda r: not r['kg'] and r['germline']),
              ('not germline, not in 1kG', lambda r: not r['kg'] and not r['germline'])]
    sva = [r for r in rows if r['cls'] == 'SVA']
    w('| rule | ' + ' | '.join(g[0] for g in groups) + ' |')
    w('|---|' + '---|' * len(groups))
    for name, f in rules:
        cells = []
        for _, gf in groups:
            sub = [r for r in sva if gf(r)]
            k = sum(1 for r in sub if f(r))
            cells.append('%d / %d (%.1f%%)' % (k, len(sub), 100.0 * k / len(sub) if sub else 0))
        w('| %s | ' % name + ' | '.join(cells) + ' |')
    w('\n## Per run\n')
    w('| run | assembly | loci | 1kG ALU | 1kG LINE1 | 1kG SVA |')
    w('|---|---|---|---|---|---|')
    for p, assembly, n, c in per_patient:
        w('| %s | %s | %d | %d | %d | %d |' % (p, assembly, n, c.get('ALU', 0),
                                              c.get('LINE1', 0), c.get('SVA', 0)))
    with open(os.path.join(a.out, 'kg_numbers.md'), 'w') as fh:
        fh.write('\n'.join(out) + '\n')
    print('\n'.join(out))


if __name__ == '__main__':
    main()
