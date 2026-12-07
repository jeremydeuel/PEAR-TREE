#!/usr/bin/env python3
"""Sensitivity / cross-family check of the SVA end-signature on GERMLINE loci of local run
outputs (clip consensus only -- there is no junction contig outside the review documents).

The review documents hold somatic candidates only, so they contain a handful of real SVAs.
Every run folder under hsc_results also has <P>.annotated.csv.gz (class per locus, germline
included) and <P>.insertions.evidence.tsv.gz (clip consensus per side). Germline = joint_best
ROOT. There is NO independent truth here (no 1kG VCF on this machine): the comparison is
signature vs the CURRENT class, which is the thing under test for SVA but a fair negative
control for ALU / LINE1.

Usage:
  python3 tools/sva_signature/germline_check.py --runs /Users/jeremy/Documents/hsc_results \
      --patients PD40667,PD48402,PD45534,PD43294,PD45887,PD49227
"""
import argparse
import collections
import csv
import gzip
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sva_signature as S  # noqa: E402

csv.field_size_limit(10 ** 9)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--runs', default='/Users/jeremy/Documents/hsc_results')
    ap.add_argument('--patients', default='PD40667,PD48402,PD45534,PD43294,PD45887,PD49227')
    ap.add_argument('--out', default=os.path.join(S.REPO, 'analysis', 'sva_signature', 'out'))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    lib = S.Library(os.path.join(S.REPO, 'resources', 'rte_library', 'consensus.fa'),
                    os.path.join(S.HERE, 'mast2_exon1_cap.fa'))
    tab = collections.Counter()
    feat = collections.Counter()
    rows = []
    skipped = collections.Counter()
    bysrc = collections.Counter()
    for p in a.patients.split(','):
        ann = {}
        with gzip.open(os.path.join(a.runs, p, p + '.annotated.csv.gz'), 'rt') as fh:
            for r in csv.DictReader(fh, delimiter='\t'):
                ann[r['locus']] = r
        clips = collections.defaultdict(dict)
        with gzip.open(os.path.join(a.runs, p, p + '.insertions.evidence.tsv.gz'), 'rt') as fh:
            for r in csv.DictReader(fh, delimiter='\t'):
                clips[r['insertion_id']][r['side']] = r['clip_consensus']
        n = 0
        for locus, r in ann.items():
            if r.get('joint_best') != 'ROOT':
                continue
            c = clips.get(locus, {})
            lclip, lflank = S.split_clip(c.get('LEFT', ''), 'L')
            rclip, rflank = S.split_clip(c.get('RIGHT', ''), 'R')
            # evaluable = both junctions have a parseable clip + reference flank
            if min(len(lclip), len(rclip)) < 15 or min(len(lflank), len(rflank)) < 15:
                skipped[r['class']] += 1
                continue
            try:
                s, e = locus.rsplit(':', 1)[1].split('-')
                gap = int(e) - int(s)
            except ValueError:
                gap = None
            tsd_ok = gap is not None and S.TSD_RANGE[0] <= gap <= S.TSD_RANGE[1]
            in_ref = S.flank_is_sva(lflank, lib) or S.flank_is_sva(rflank, lib)
            res = S.classify([rclip], [lclip], lib, tsd_ok, in_ref)
            cls = r['class']
            level = (res['level'] or '-') + ('+veto' if res['veto'] else '')
            tab[(cls, level)] += 1
            if cls == 'SVA':
                src = ('annotate composite rule' if r['conclusion'].startswith('SVA (composite')
                       else 'RTE-promoted (' + r['conclusion'].split(';')[0].split(' (')[0] + ')')
                bysrc[(src, r['tprt_call'], bool(res['call']))] += 1
                why = []
                if res['t3_pa'] < S.POLYA_MIN:
                    why.append('no_polyA_in_clip')
                elif res['t3_upstream'] < 12:
                    why.append('3p_clip_all_polyA')
                elif not res['t3_tail_ok']:
                    why.append('3p_upstream_Alu_L1' if res['tail_conflict'] else '3p_upstream_unmatched')
                if not res['five_feat']:
                    why.append('no_5p_feature')
                if not tsd_ok:
                    why.append('no_TSD')
                if in_ref:
                    why.append('flank_is_SVA')
                if res['f5_five_polya']:
                    why.append('polyA_both_ends')
                feat[(bool(res['call']), '+'.join(why) or 'all_present')] += 1
            if res['call'] != (cls == 'SVA'):
                rows.append([p, locus, cls, r['conclusion'], r['element'], r['structure'],
                             r['tprt_call'], level, res['strand'], res['five_feat'],
                             res['t3_pa'], res['t3_tail_aln'], res['t3_tail_id'], gap,
                             c.get('LEFT', ''), c.get('RIGHT', '')])
            n += 1
        sys.stderr.write('%s: %d germline (ROOT) loci\n' % (p, n))
    with open(os.path.join(a.out, 'germline_discordant.tsv'), 'w') as fh:
        fh.write('\t'.join(['patient', 'locus', 'class', 'conclusion', 'element', 'structure',
                            'tprt_call', 'sig_level', 'sig_strand', 'five_feat', 'polyA',
                            'tail_aln', 'tail_id', 'gap', 'left_clip', 'right_clip']) + '\n')
        for r in rows:
            fh.write('\t'.join(str(x) for x in r) + '\n')
    levels = sorted({k[1] for k in tab})
    classes = sorted({k[0] for k in tab}, key=lambda c: -sum(tab[(c, L)] for L in levels))
    out = ['# Germline (joint_best ROOT) loci, clip-only signature vs current class\n',
           'Patients: %s\n' % a.patients,
           '| class | n | ' + ' | '.join(levels) + ' | called |', '|---|---|' + '---|' * (len(levels) + 1)]
    for c in classes:
        n = sum(tab[(c, L)] for L in levels)
        called = sum(tab[(c, L)] for L in levels if L != '-' and not L.endswith('+veto'))
        out.append('| %s | %d | ' % (c, n) + ' | '.join(str(tab[(c, L)]) for L in levels)
                   + ' | %d (%.1f%%) |' % (called, 100.0 * called / n if n else 0))
    out.append('\nNot evaluable (a junction without a >=15 bp clip and >=15 bp flank in the clip '
               'consensus), excluded above: ' + ', '.join('%s=%d' % kv for kv in skipped.most_common()))
    out.append('\n## Class-SVA germline loci by how they became SVA\n')
    out.append('| source of the SVA class | tprt_call | n | signature calls |')
    out.append('|---|---|---|---|')
    for src, tc in sorted({k[:2] for k in bysrc}, key=lambda k: -(bysrc[k + (True,)] + bysrc[k + (False,)])):
        y, n = bysrc[(src, tc, True)], bysrc[(src, tc, False)]
        out.append('| %s | %s | %d | %d (%.0f%%) |' % (src, tc, y + n, y, 100.0 * y / (y + n)))
    out.append('\n## Class-SVA germline loci: which signature parts are missing\n')
    out.append('| signature call | missing | n |')
    out.append('|---|---|---|')
    for (call, why), n in sorted(feat.items(), key=lambda kv: (-kv[0][0], -kv[1])):
        out.append('| %s | %s | %d |' % ('yes' if call else 'no', why, n))
    with open(os.path.join(a.out, 'germline_numbers.md'), 'w') as fh:
        fh.write('\n'.join(out) + '\n')
    print('\n'.join(out))


if __name__ == '__main__':
    main()
