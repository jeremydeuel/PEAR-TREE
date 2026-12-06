#!/usr/bin/env python3
"""SVA end-signature prototype (analysis only -- changes no pipeline behaviour).

Scores every locus of the reviewed .peartree documents on BOTH junctions jointly:

  3' junction : poly-A at the junction, immediately preceded by the SINE-R tail of SVA_D/E/F
  5' junction : (CCCTCT)n hexamer cap with a period-6 check | MAST2 exon-1 cap (SVA_F1)
                | SVA body (Alu-like / VNTR / SINE-R truncation point), SVA must beat Alu and L1
  consistency : both ends on one strand, no poly-A at the 5' junction, TSD, and the reference
                flank itself must not be SVA (clips inside a reference SVA are VNTR slippage)

Two sequence sources are scored separately:
  clip : the clip consensus (what annotate_v2.conclusion() sees: leftSeq / rightSeq)
  ext  : clip, or the reconstructed junction contig (l_insert / r_insert) when that scores better

Orientation convention (reference orientation throughout):
  rightSeq = REF upper + clip lower  -> the insert's LEFT end  (clip starts at the junction)
  leftSeq  = clip lower + REF upper  -> the insert's RIGHT end (clip ends at the junction)
For a '+' element the 5' end is the insert's left end; for '-' everything is reverse-complemented.

Usage:
  python3 tools/sva_signature/sva_signature.py \
      --docs /Users/jeremy/Documents/peartree_documents --out analysis/sva_signature/out
"""
import argparse
import collections
import glob
import json
import os
import re
import sqlite3
import sys
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
_RC = str.maketrans('ACGTNacgtn', 'TGCANtgcan')

# ---- thresholds (fixed before looking at the verdicts; see REPORT.md) -----------------------
POLYA_MIN = 10          # poly-A length at the 3' junction
POLYA_PURITY = 0.85
TAIL_MIN_ALN = 15       # SINE-R tail alignment adjacent to the poly-A
TAIL_MIN_ID = 0.88
TAIL_LONG_ALN = 30       # ... or a longer, noisier alignment (clip-consensus far ends are
TAIL_LONG_ID = 0.80      #     low depth and error-rich)
TAIL_MAX_AT = 0.75      # aligned tail segment must not be A/T-rich ((AAATA)n mimics the SVA_F end)
CONFLICT_MIN_SCORE = 40  # Alu/L1 SW score of the 3' upstream segment that contradicts SVA
TAIL_WINDOW = 150       # last bp of each SVA consensus used as the 3' template
TAIL_END_SLACK = 45     # the alignment must end within this many bp of the consensus 3' end
HEX_MIN_ALN = 18
HEX_MIN_ID = 0.85
HEX_MAX_OFFSET = 10     # hexamer must start within this many bp of the junction
HEX_MIN_PERIOD6 = 0.65  # fraction of positions with s[i] == s[i+6] (real caps carry GGGAGACG
                        # interruptions every ~20 bp: 0.73 on AX001 chr17:65435349)
BODY_MIN_ALN = 25
BODY_MIN_ID = 0.90
BODY_MAX_OFFSET = 5     # body alignment must start at the junction
BODY_MARGIN = 6         # SVA SW score must beat the best Alu/L1 score by this much
FLANK_MIN_ALN = 25
FLANK_MIN_ID = 0.85
TSD_RANGE = (2, 40)
MATCH, MISMATCH, GAP = 2, -3, -4


def rc(s):
    return s.translate(_RC)[::-1]


def read_fasta(path):
    out, name = collections.OrderedDict(), None
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                name = line[1:].split()[0]
                out[name] = []
            elif name:
                out[name].append(line.strip().upper())
    return {k: ''.join(v) for k, v in out.items()}


def sw(q, t):
    """Local Smith-Waterman (linear gaps). Returns dict(score,qs,qe,ts,te,match,aln) or None."""
    n, m = len(q), len(t)
    if not n or not m:
        return None
    H = [[0] * (m + 1) for _ in range(n + 1)]
    best, bi, bj = 0, 0, 0
    for i in range(1, n + 1):
        qi, Hi, Hp = q[i - 1], H[i], H[i - 1]
        for j in range(1, m + 1):
            v = Hp[j - 1] + (MATCH if qi == t[j - 1] else MISMATCH)
            u = Hp[j] + GAP
            if u > v:
                v = u
            u = Hi[j - 1] + GAP
            if u > v:
                v = u
            if v > 0:
                Hi[j] = v
                if v > best:
                    best, bi, bj = v, i, j
    if best == 0:
        return None
    i, j, match, aln = bi, bj, 0, 0
    while i > 0 and j > 0 and H[i][j] > 0:
        h = H[i][j]
        if h == H[i - 1][j - 1] + (MATCH if q[i - 1] == t[j - 1] else MISMATCH):
            match += q[i - 1] == t[j - 1]
            i, j = i - 1, j - 1
        elif h == H[i - 1][j] + GAP:
            i -= 1
        else:
            j -= 1
        aln += 1
    return dict(score=best, qs=i, qe=bi, ts=j, te=bj, match=match, aln=aln,
                ident=match / aln if aln else 0.0)


class Target:
    """k-mer seeded, windowed SW against one sequence."""
    K = 10

    def __init__(self, name, seq):
        self.name, self.seq = name, seq
        self.idx = collections.defaultdict(list)
        for i in range(len(seq) - self.K + 1):
            self.idx[seq[i:i + self.K]].append(i)

    def best(self, q, ndiag=2):
        diags = collections.Counter()
        for i in range(len(q) - self.K + 1):
            for p in self.idx.get(q[i:i + self.K], ()):
                diags[(p - i) // 12] += 1
        best = None
        for d, n in diags.most_common(ndiag):
            if n < 2:
                continue
            lo = max(0, d * 12 - 20)
            hi = min(len(self.seq), d * 12 + len(q) + 32)
            a = sw(q, self.seq[lo:hi])
            if a and (best is None or a['score'] > best['score']):
                a['ts'] += lo
                a['te'] += lo
                best = a
        if best:
            best['target'] = self.name
        return best


class Library:
    def __init__(self, consensus_fa, mast2_fa):
        cons = read_fasta(consensus_fa)
        self.sva = [Target(n, s) for n, s in cons.items() if n.startswith('SVA')]
        self.other = [Target(n, s) for n, s in cons.items() if not n.startswith('SVA')]
        self.tails = [(n, s[-TAIL_WINDOW:], len(s)) for n, s in cons.items() if n.startswith('SVA')]
        self.mast2 = [Target(n, s) for n, s in read_fasta(mast2_fa).items()]
        self.hex = 'CCCTCT' * 25
        # consensus landmarks, derived from the sequences themselves
        self.regions = {}
        for n, s in cons.items():
            if not n.startswith('SVA'):
                continue
            m = re.search(r'TCT[GA]GGA[AT]GTGAGGAG', s)       # first VNTR unit
            vntr = (m.start() - 20) if m else 430
            m = re.search(r'GGGCCA[TG]GATGACAATGG', s)       # SINE-R start
            siner = m.start() - 30 if m else len(s) - 490
            hexend = 0
            for mm in re.finditer(r'(?:C{2,}T?CT?){3,}', s[:90]):
                hexend = max(hexend, mm.end())
            self.regions[n] = (hexend, vntr, siner)

    def region(self, name, pos):
        h, v, s = self.regions[name]
        return 'HEXAMER' if pos < h else 'ALU_LIKE' if pos < v else 'VNTR' if pos < s else 'SINE_R'

    def best_sva(self, q):
        hits = [t.best(q) for t in self.sva]
        hits = [h for h in hits if h]
        return max(hits, key=lambda h: h['score']) if hits else None

    def best_other(self, q):
        """Best Alu / L1 score for q on either strand (competitor)."""
        best = 0
        r = rc(q)
        for t in self.other:
            for s in (q, r):
                h = t.best(s, ndiag=1)
                if h and h['score'] > best:
                    best = h['score']
        return best


_HEX_ROT = {('CCCTCT' * 2)[i:i + 6] for i in range(6)}


def polya_suffix(s):
    """Longest A-rich suffix (purity >= POLYA_PURITY, begins and ends with A). Returns length."""
    best, a = 0, 0
    n = len(s)
    for L in range(1, n + 1):
        if s[n - L] == 'A':
            a += 1
        if L - a > 3 and a / L < 0.6:
            break
        if s[n - L] == 'A' and s[-1] == 'A' and a / L >= POLYA_PURITY:
            best = L
    return best


def score_three(three, lib):
    """three: sequence in element sense that ENDS at the 3' junction."""
    out = dict(pa=0, tail_aln=0, tail_id=0.0, tail_ok=False, tail_name='', tail_other=0,
               upstream=0, tail_at=0.0)
    # the clip may run a few bases past the junction-side end of the poly-A; allow 2 bp
    pa = max((polya_suffix(three[:len(three) - k]), -k) for k in range(0, 3))
    pa_len, k = pa[0], -pa[1]
    out['pa'] = pa_len
    if pa_len < POLYA_MIN:
        return out
    up = three[:len(three) - k - pa_len][-90:]
    out['upstream'] = len(up)
    if len(up) < 12:
        return out
    best = None
    for name, tail, _full in lib.tails:
        a = sw(up, tail)
        if a and (best is None or a['score'] > best['score']):
            best = dict(a, name=name, tlen=len(tail))
    if best:
        out.update(tail_aln=best['aln'], tail_id=round(best['ident'], 3), tail_name=best['name'])
        seg = up[best['qs']:best['qe']]
        at = (seg.count('A') + seg.count('T')) / max(1, len(seg))
        out['tail_at'] = round(at, 2)
        out['tail_ok'] = (((best['aln'] >= TAIL_MIN_ALN and best['ident'] >= TAIL_MIN_ID)
                           or (best['aln'] >= TAIL_LONG_ALN and best['ident'] >= TAIL_LONG_ID))
                          and at <= TAIL_MAX_AT
                          and len(up) - best['qe'] <= 4
                          and best['tlen'] - best['te'] <= TAIL_END_SLACK)
    out['tail_other'] = lib.best_other(up)
    return out


def score_five(five, lib):
    """five: sequence in element sense that STARTS at the 5' junction."""
    out = dict(hex_aln=0, hex_id=0.0, hex_off=-1, hex_p6=0.0, hex_ok=False,
               body_aln=0, body_id=0.0, body_region='', body_name='', body_pos=-1,
               body_ok=False, body_other=0, mast2_aln=0, mast2_ok=False, five_polya=False)
    q = five[:100]
    if len(q) < 12:
        return out
    head = q[:14]
    out['five_polya'] = max(head.count('A'), head.count('T')) >= 12
    # --- hexamer cap, period 6 ---
    nhex = sum(q[i:i + 6] in _HEX_ROT for i in range(len(q) - 5))
    if nhex >= 6:
        a = sw(q, lib.hex)
        if a:
            seg = q[a['qs']:a['qe']]
            p6 = (sum(seg[i] == seg[i + 6] for i in range(len(seg) - 6)) / (len(seg) - 6)
                  if len(seg) > 6 else 0.0)
            p1 = (sum(seg[i] == seg[i + 1] for i in range(len(seg) - 1)) / (len(seg) - 1)
                  if len(seg) > 1 else 1.0)
            out.update(hex_aln=a['aln'], hex_id=round(a['ident'], 3), hex_off=a['qs'],
                       hex_p6=round(p6, 3))
            out['hex_ok'] = (a['aln'] >= HEX_MIN_ALN and a['ident'] >= HEX_MIN_ID
                             and a['qs'] <= HEX_MAX_OFFSET and p6 >= HEX_MIN_PERIOD6
                             and p1 < 0.75)
    # --- SVA body (truncation point), competitive against Alu / L1 ---
    a = lib.best_sva(q)
    if a:
        other = lib.best_other(q)
        out.update(body_aln=a['aln'], body_id=round(a['ident'], 3), body_name=a['target'],
                   body_pos=a['ts'], body_region=lib.region(a['target'], a['ts']),
                   body_other=other)
        out['body_ok'] = (a['aln'] >= BODY_MIN_ALN and a['ident'] >= BODY_MIN_ID
                          and a['qs'] <= BODY_MAX_OFFSET and a['score'] >= other + BODY_MARGIN)
    # --- MAST2 exon-1 cap (SVA_F1) ---
    for t in lib.mast2:
        m = t.best(q)
        if m:
            out['mast2_aln'] = m['aln']
            out['mast2_ok'] = (m['aln'] >= BODY_MIN_ALN and m['ident'] >= BODY_MIN_ID
                               and m['qs'] <= BODY_MAX_OFFSET)
    return out


def flank_is_sva(flank, lib):
    """Reference flank next to the junction aligns to SVA (either strand) and SVA beats Alu/L1
    (the SVA Alu-like region otherwise matches every reference Alu the insertion sits in)."""
    if len(flank) < FLANK_MIN_ALN:
        return False
    other = None
    for s in (flank, rc(flank)):
        a = lib.best_sva(s)
        if a and a['aln'] >= FLANK_MIN_ALN and a['ident'] >= FLANK_MIN_ID:
            if other is None:
                other = lib.best_other(flank)
            if a['score'] >= other + BODY_MARGIN:
                return True
    return False


def split_clip(seq, side):
    """Return (clip, flank) from a mixed-case junction sequence. side 'L': clip lower first."""
    if not seq:
        return '', ''
    if side == 'L':
        m = re.match(r'^([a-z]*)(.*)$', seq)
        return m.group(1).upper(), m.group(2).upper()[:60]
    m = re.match(r'^(.*?)([a-z]*)$', seq)
    return m.group(2).upper(), m.group(1).upper()[-60:]


def classify(ins_left, ins_right, lib, tsd_ok, in_ref_sva):
    """ins_left: insert sequence(s) starting at the left junction; ins_right: ending at the right
    junction (each a list of alternative sequences -- clip and/or contig). Returns best call."""
    best = None
    for strand in '+-':
        if strand == '+':
            fives, threes = ins_left, ins_right
        else:
            fives, threes = [rc(s) for s in ins_right], [rc(s) for s in ins_left]
        t3 = max((score_three(s, lib) for s in threes if s),
                 key=lambda d: (d['tail_ok'], d['pa'] >= POLYA_MIN, d['tail_aln'], d['pa']),
                 default=score_three('', lib))
        f5 = max((score_five(s, lib) for s in fives if s),
                 key=lambda d: (d['hex_ok'] or d['mast2_ok'], d['body_ok'], d['hex_aln'],
                                d['body_aln']),
                 default=score_five('', lib))
        A3 = t3['pa'] >= POLYA_MIN
        T3 = t3['tail_ok']
        five_feat = ('HEXAMER' if f5['hex_ok'] else 'MAST2' if f5['mast2_ok']
                     else f5['body_region'] if f5['body_ok'] else '')
        # a 3' clip whose sequence upstream of the poly-A is positively Alu / L1 contradicts SVA.
        # (Merely failing to match SINE-R does not: the far end of a clip consensus is low depth.)
        tail_conflict = A3 and not T3 and t3['tail_other'] >= CONFLICT_MIN_SCORE
        level = ''
        if not f5['five_polya']:
            if T3 and five_feat:
                level = 'BOTH_ENDS'
            elif T3 and tsd_ok:
                level = '3P_TAIL'
            elif A3 and five_feat and tsd_ok and not tail_conflict:
                level = '5P_' + ('CAP' if five_feat in ('HEXAMER', 'MAST2') else 'BODY')
        veto = []
        if level and in_ref_sva:
            veto.append('flank_is_SVA')
        points = (3 * T3 + 1 * A3 + (3 if five_feat in ('HEXAMER', 'MAST2') else
                                     2 if five_feat in ('ALU_LIKE', 'SINE_R') else
                                     1 if five_feat else 0)
                  + tsd_ok - 3 * tail_conflict - 3 * f5['five_polya'] - 3 * in_ref_sva)
        res = dict(strand=strand, level=level, veto=','.join(veto), points=points,
                   five_feat=five_feat, tail_conflict=tail_conflict, call=bool(level and not veto),
                   **{'t3_' + k: v for k, v in t3.items()}, **{'f5_' + k: v for k, v in f5.items()})
        rank = (res['call'], bool(level), points)
        if best is None or rank > best[0]:
            best = (rank, res)
    return best[1]


def inflate(b):
    return json.loads(zlib.decompress(b, -15)) if b else {}


def load_loci(docs):
    """One row per (patient, locus); a reviewed copy wins over an unreviewed duplicate document."""
    rows = {}
    files = sorted(f for f in glob.glob(os.path.join(docs, '*', '*.peartree'))
                   if 'backup' not in f)
    for f in files:
        con = sqlite3.connect('file:' + f + '?mode=ro', uri=True)
        meta = dict(con.execute("select key,value from meta where key in ('patient','assembly')"))
        cur = con.execute(
            "select l.id,l.class,l.conclusion,l.element,l.tprt_call,l.kind,l.gap,l.tier,"
            "l.re_class,l.re_conclusion,l.somatic_json,r.verdict,r.verdict2,r.ann_class,r.note,"
            "(select data from blobs b where b.locus=l.id and b.kind='evidence'),"
            "(select data from blobs b where b.locus=l.id and b.kind='reconstruct'),"
            "(select data from blobs b where b.locus=l.id and b.kind='detail') "
            "from loci l left join reviews r on r.locus=l.id")
        for (lid, cls, concl, element, tprt, kind, gap, tier, re_cls, re_concl, sj, v, v2, ann,
             note, ev, rec, det) in cur:
            ev, rec = inflate(ev), inflate(rec)
            sj = json.loads(sj) if sj else {}
            det = inflate(det)
            mates = collections.Counter()
            for m in det.get('clip_mates', []) or []:
                fam = (m.get('mate_rte') or {}).get('family')
                if fam:
                    mates[fam] += 1
            cg = rec.get('contigs', {}) or {}
            row = dict(
                doc=os.path.relpath(f, docs), patient=meta.get('patient', ''),
                assembly=meta.get('assembly', ''), locus=lid, cls=cls or '', conclusion=concl or '',
                element=element or '', tprt_call=tprt or '', kind=kind or '', gap=gap,
                tier=tier or '', re_class=re_cls or '', re_conclusion=re_concl or '',
                structure=sj.get('structure') or '', rte_detail=sj.get('rte_detail') or '',
                verdict=v or '', verdict2=v2 or '', ann_class=ann or '', note=note or '',
                leftSeq=ev.get('leftSeq') or sj.get('L_clip_consensus') or '',
                rightSeq=ev.get('rightSeq') or sj.get('R_clip_consensus') or '',
                l_insert=(cg.get('l_insert') or '').upper(),
                r_insert=(cg.get('r_insert') or '').upper(),
                mates=';'.join('%s:%d' % kv for kv in sorted(mates.items())))
            key = (row['patient'], lid)
            if key not in rows or (row['verdict'] and not rows[key]['verdict']):
                rows[key] = row
    return list(rows.values())


def mentions_sva(r):
    return 'SVA' in ' '.join((r['cls'], r['conclusion'], r['re_class'], r['re_conclusion'])).upper()


def truth(r):
    """SVA truth label from the review. A TP verdict says 'real somatic event', not 'SVA': a TP
    whose reviewer class is something else (e.g. 'SV (non-TPRT)') is NOT an SVA positive."""
    v, ann = r['verdict'], r['ann_class']
    if not v:
        return 'unreviewed'
    if v == 'unsure':
        return 'unsure'
    is_sva_called = r['cls'] == 'SVA' or 'SVA' in ann.upper()
    if v == 'TP':
        if 'SVA' in ann.upper() or (r['cls'] == 'SVA' and not ann):
            return 'SVA_TP'
        return 'nonSVA_TP'
    return 'SVA_FP' if (is_sva_called or mentions_sva(r)) else 'nonSVA_FP'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--docs', default='/Users/jeremy/Documents/peartree_documents')
    ap.add_argument('--out', default=os.path.join(REPO, 'analysis', 'sva_signature', 'out'))
    ap.add_argument('--consensus', default=os.path.join(REPO, 'resources', 'rte_library',
                                                        'consensus.fa'))
    ap.add_argument('--mast2', default=os.path.join(HERE, 'mast2_exon1_cap.fa'))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    lib = Library(a.consensus, a.mast2)
    loci = load_loci(a.docs)
    sys.stderr.write('%d loci (deduplicated) from %s\n' % (len(loci), a.docs))
    sys.stderr.write('SVA regions (hexamer end, VNTR start, SINE-R start): %s\n' % lib.regions)

    for n, r in enumerate(loci):
        lclip, lflank = split_clip(r['leftSeq'], 'L')     # insert's RIGHT end
        rclip, rflank = split_clip(r['rightSeq'], 'R')    # insert's LEFT end
        gap = r['gap']
        tsd_ok = gap is not None and TSD_RANGE[0] <= gap <= TSD_RANGE[1]
        in_ref = flank_is_sva(lflank, lib) or flank_is_sva(rflank, lib)
        r['tsd_ok'], r['flank_is_sva'] = tsd_ok, in_ref
        r['truth'] = truth(r)
        r['sva_mention'] = mentions_sva(r)
        c = classify([rclip], [lclip], lib, tsd_ok, in_ref)
        e = classify([rclip, r['r_insert']], [lclip, r['l_insert']], lib, tsd_ok, in_ref)
        for tag, res in (('clip', c), ('ext', e)):
            for k, v in res.items():
                r['%s_%s' % (tag, k)] = v
        if n % 1000 == 0:
            sys.stderr.write('  scored %d\n' % n)

    cols = ['doc', 'patient', 'assembly', 'locus', 'cls', 'conclusion', 'element', 'tprt_call',
            'structure', 'kind', 'gap', 'tier', 're_class', 'verdict', 'verdict2', 'ann_class',
            'truth', 'sva_mention', 'tsd_ok', 'flank_is_sva', 'mates']
    cols += sorted(k for k in loci[0] if k.startswith(('clip_', 'ext_')))
    cols += ['rte_detail', 'leftSeq', 'rightSeq', 'l_insert', 'r_insert', 'note']
    with open(os.path.join(a.out, 'loci_scored.tsv'), 'w') as fh:
        fh.write('\t'.join(cols) + '\n')
        for r in loci:
            fh.write('\t'.join(str(r.get(c, '')).replace('\t', ' ').replace('\n', ' ')
                               for c in cols) + '\n')

    out = []
    w = out.append
    w('# SVA end-signature: numbers (generated by sva_signature.py)\n')
    w('%d loci after de-duplication; %d reviewed.\n' % (
        len(loci), sum(1 for r in loci if r['verdict'])))
    tr = collections.Counter(r['truth'] for r in loci)
    w('Truth labels: ' + ', '.join('%s=%d' % kv for kv in sorted(tr.items())) + '\n')

    order = ['SVA_TP', 'SVA_FP', 'unsure', 'nonSVA_TP', 'nonSVA_FP', 'unreviewed']
    for tag in ('clip', 'ext'):
        w('\n## Signature (%s) vs review, split by current class\n' % tag)
        w('Rows: current class is SVA / mentions SVA elsewhere / no SVA mention. '
          'Cells: signature call / total.\n')
        w('| current | ' + ' | '.join(order) + ' |')
        w('|---|' + '---|' * len(order))
        for name, pred in (('class == SVA', lambda r: r['cls'] == 'SVA'),
                           ('SVA mentioned, other class',
                            lambda r: r['cls'] != 'SVA' and r['sva_mention']),
                           ('no SVA mention', lambda r: not r['sva_mention'] and r['cls'] != 'SVA')):
            cells = []
            for t in order:
                sub = [r for r in loci if pred(r) and r['truth'] == t]
                cells.append('%d / %d' % (sum(r[tag + '_call'] for r in sub), len(sub)))
            w('| %s | ' % name + ' | '.join(cells) + ' |')
        w('\nSignature level by truth (%s):\n' % tag)
        lv = collections.Counter((r[tag + '_level'] + ('+veto' if r[tag + '_veto'] else '')
                                  or '-', r['truth']) for r in loci)
        levels = sorted({k[0] for k in lv})
        w('| level | ' + ' | '.join(order) + ' |')
        w('|---|' + '---|' * len(order))
        for L in levels:
            w('| %s | ' % L + ' | '.join(str(lv[(L, t)]) for t in order) + ' |')
        w('\nSignature calls by current class (%s), reviewed loci only:\n' % tag)
        cc = collections.Counter((r['cls'], r['verdict']) for r in loci
                                 if r[tag + '_call'] and r['verdict'])
        for k, v in sorted(cc.items()):
            w('- %s / %s: %d' % (k[0], k[1], v))

    def show(r, tag='ext'):
        w('\n**%s %s** (%s) — class `%s`, element `%s` %s, structure `%s`, gap %s, tier %s; '
          'verdict **%s**%s%s' % (
              r['patient'], r['locus'], r['assembly'], r['cls'], r['element'], r['tprt_call'],
              r['structure'], r['gap'], r['tier'], r['verdict'] or 'unreviewed',
              ('/' + r['verdict2']) if r['verdict2'] else '',
              (', reviewer class `%s`' % r['ann_class']) if r['ann_class'] else ''))
        w('- conclusion: %s' % r['conclusion'])
        for t in ('clip', 'ext'):
            w('- %s: level `%s`%s strand %s, points %s; 3\' polyA %s, tail %s bp @%s id (%s), '
              'tail_conflict %s; 5\' feature `%s` (hex %s bp id %s p6 %s off %s; body %s bp id %s '
              '%s %s@%s vs Alu/L1 %s); flank_is_SVA %s' % (
                  t, r[t + '_level'] or '-', (' VETO ' + r[t + '_veto']) if r[t + '_veto'] else '',
                  r[t + '_strand'], r[t + '_points'], r[t + '_t3_pa'], r[t + '_t3_tail_aln'],
                  r[t + '_t3_tail_id'], r[t + '_t3_tail_name'], r[t + '_tail_conflict'],
                  r[t + '_five_feat'], r[t + '_f5_hex_aln'], r[t + '_f5_hex_id'],
                  r[t + '_f5_hex_p6'], r[t + '_f5_hex_off'], r[t + '_f5_body_aln'],
                  r[t + '_f5_body_id'], r[t + '_f5_body_region'], r[t + '_f5_body_name'],
                  r[t + '_f5_body_pos'], r[t + '_f5_body_other'], r['flank_is_sva']))
        if r['mates']:
            w('- mates by RTE family: %s' % r['mates'])
        w('- rte: %s' % r['rte_detail'])
        w('- L (insert right end): `%s`' % r['leftSeq'])
        w('- R (insert left end): `%s`' % r['rightSeq'])
        if r['l_insert'] or r['r_insert']:
            w('- contig l_insert: `%s`' % r['l_insert'])
            w('- contig r_insert: `%s`' % r['r_insert'])

    w('\n## A. Every locus that is class SVA or mentions SVA (the SVA truth set)\n')
    for t in order:
        sub = [r for r in loci if (r['cls'] == 'SVA' or r['sva_mention']
                                   or 'SVA' in r['ann_class'].upper()) and r['truth'] == t]
        w('\n### %s (n=%d; signature ext calls %d, clip calls %d)\n' % (
            t, len(sub), sum(r['ext_call'] for r in sub), sum(r['clip_call'] for r in sub)))
        for r in sub:
            show(r)

    w('\n## B. Loci NOT classed SVA that the signature (ext) would newly call SVA\n')
    sub = [r for r in loci if r['ext_call'] and r['cls'] != 'SVA']
    w('n=%d\n' % len(sub))
    for r in sorted(sub, key=lambda r: (order.index(r['truth']), r['patient'])):
        show(r)

    w('\n## C. Loci classed SVA that the signature (ext) would NOT call\n')
    sub = [r for r in loci if not r['ext_call'] and r['cls'] == 'SVA']
    w('n=%d: %s\n' % (len(sub), ', '.join('%s %s [%s]' % (r['patient'], r['locus'],
                                                         r['verdict'] or 'unreviewed')
                                          for r in sub)))
    with open(os.path.join(a.out, 'numbers.md'), 'w') as fh:
        fh.write('\n'.join(out) + '\n')
    sys.stderr.write('wrote %s and %s\n' % (os.path.join(a.out, 'loci_scored.tsv'),
                                            os.path.join(a.out, 'numbers.md')))


if __name__ == '__main__':
    main()
