"""Insertion reconstruction (somatic review tool): assemble as much of the inserted sequence as the
reads allow, lay it out against the young-element consensuses (L1HS, L1PA2, L1PA3, AluY/Ya5/Yb8,
SVA_D/E/F = ``consensus.fa``) and place every read and mate on the reconstructed allele.

Orientation: everything is hs1-site-forward (see locus.py): the allele reads
``up flank (hs1 ..end) + insert + down flank (hs1 start..)``; R = upstream junction, L = downstream.
All read sequences in ``<P>.insertions.reads.fa.gz`` are allele-forward, so a correctly placed read
or mate aligns to the model on ``+``.

Steps
1. Junction contigs. R: seed = last 50 bp of the up flank + the R clip; extended to the right by
   column-majority voting over every read whose left part overlaps the contig end (>= 25 bp,
   >= 90 % identity, not a homopolymer overlap). L: the same on the reverse complement. A contig
   that runs into the other flank closes the allele; otherwise the R and L inserts are merged if
   they overlap (>= 20 bp).
2. Element choice: every consensus is chained against the observed insert (iterative local SW on
   both strands, masking each accepted hit; poly-A/T runs >= 10 bp masked first); the best total
   chain score wins.
3. Unresolved middle: if R and L do not meet, the gap is filled with the consensus between the two
   facing element segments (``inferred``) when they are colinear, else an N spacer (``gap``).
4. Segments + events: element segments (strand, consensus interval, per-base alignment), poly-A,
   unmatched pieces (mapped near the site / genome-wide -> transduction / filler), inversion,
   duplication, internal deletion, 5' truncation, 3' end.
5. Reads (clip reads, discordant anchors, all mates) are aligned to the model (``+`` and ``-``),
   inferred bases are polished with the read majority, reads are realigned; every substitution,
   insertion and deletion is reported per read; pairs are checked for orientation and span; mates
   that do not fit the model are placed on the consensus and genome-wide.
"""
from __future__ import annotations

import time

from . import align as A
from . import gmap
from .locus import _pool, revcomp

FLANK = 600            # flank on each side of the model (discordant anchors sit up to ~insert size out)
SEED_FLANK = 50        # flank bases kept in the extension seeds
EXT_MIN_OVL = 25
EXT_MIN_ID = 0.90
EXT_STEP = 80          # max bases added per extension round
MAX_INSERT = 8000
MAX_READS = 700
PAIR_MAX_SPAN = 1200
SEG_MIN = 25           # min aligned bases for an element segment
SEG_MIN_ID = 0.78
SEG_MIN_SCORE = 40
POLYA_MIN = 10
LOCAL_BP = 5000        # unmatched pieces are first searched in hs1 site +- this
FAMILY = {"L1HS": "L1", "L1PA2": "L1", "L1PA3": "L1", "ALU_Y": "Alu", "ALU_YA5": "Alu", "ALU_YB8": "Alu",
          "SVA_D": "SVA", "SVA_E": "SVA", "SVA_F": "SVA"}
PAR = A.DEFAULT_PARAMS


def _aln(q, ref_s, ref_c, strands=("+",), glocal=False):
    return A._best(A._Prepared(q), ref_s, ref_c, glocal, strands, PAR)


def _lowcx(s):
    s = s.upper()
    return not s or max(s.count(b) for b in "ACGT") / len(s) > 0.75


def _informative(seq, a, b, need=18):
    """>= `need` bases of seq[a:b] outside A/T homopolymer runs (a poly-A overlap places nothing)."""
    runs = homopolymer_runs(seq, 8)
    n = b - a
    for x, y, _ in runs:
        n -= max(0, min(b, y) - max(a, x))
    return n >= need and not _lowcx(seq[a:b])


def homopolymer_runs(seq, min_len=POLYA_MIN):
    """A/T runs >= min_len (<= 1 other base per 8) -> [(start, end, base)]."""
    s, n, out = seq.upper(), len(seq), []
    i = 0
    while i < n:
        b = s[i]
        if b not in "AT":
            i += 1
            continue
        j, bad, last = i, 0, i
        while j < n:
            if s[j] == b:
                last = j + 1
            else:
                bad += 1
                if bad > (j - i + 1) // 8:
                    break
            j += 1
        if last - i >= min_len:
            out.append((i, last, b))
            i = last
        else:
            i += 1
    return out


def polya_runs(seq, min_len=POLYA_MIN, edge=6):
    """homopolymer_runs with the edges pulled in to the first / last `edge` pure bases: the run's
    impurity tolerance otherwise swallows the element's own A/T-rich terminus (L1 ...GTATAAT|AAAA
    read as poly-T: TTTT|ATTATAC) into the poly-A."""
    s, out = seq.upper(), []
    for a, b, base in homopolymer_runs(seq, min_len):
        pure = base * edge
        while b - a >= min_len and s[b - edge:b] != pure:
            b -= 1
        while b - a >= min_len and s[a:a + edge] != pure:
            a += 1
        if b - a >= min_len:
            out.append((a, b, base))
    return out


# --------------------------------------------------------------------------- 1. contigs

def _hp_mask(seq, min_len=8):
    m = [False] * len(seq)
    for a, b, _ in homopolymer_runs(seq, min_len):
        for i in range(a, b):
            m[i] = True
    return m


def _inf_identity(a, mask):
    """Identity of an alignment over the columns whose REFERENCE base lies outside A/T runs
    (poly-A length differences and R2 junk inside the run do not count against a read)."""
    j, n, ok = a.r_start, 0, 0
    for x, y in zip(a.q_aln, a.r_aln):
        if y == "-":
            inside = 0 < j < len(mask) and mask[j - 1] and mask[min(j, len(mask) - 1)]
        else:
            inside = mask[j]
            j += 1
        if inside:
            continue
        n += 1
        ok += x == y
    return ok / n if n else 0.0


def trim_seed(seed, reads, keep, min_support=2):
    """Cut the distal end of a seed (flank + clip consensus) back to its last base matched by
    >= min_support reads (the far end of a clip consensus rests on few, low-quality bases)."""
    if len(seed) <= keep:
        return seed, 0
    mask = _hp_mask(seed)
    sc = A.encode(seed)
    sup = [0] * len(seed)
    for pq in reads:
        a = A._best(pq, seed, sc, False, ("+",), PAR)
        if a is None or a.r_end <= keep or not _informative(seed, a.r_start, a.r_end):
            continue
        if _inf_identity(a, mask) < EXT_MIN_ID:
            continue
        j = a.r_start
        for x, y in zip(a.q_aln, a.r_aln):
            if y == "-":
                continue
            if x == y:
                sup[j] += 1
            j += 1
    e = len(seed)
    while e > keep and sup[e - 1] < min_support:
        e -= 1
    for a, b, base in homopolymer_runs(seed):
        if a < e < b:          # never cut inside a poly-A/T: its length comes from the clip reads
            while e < len(seed) and seed[e] == base:
                e += 1
    if e == len(seed) or max(sup[keep:] or [0]) == 0:
        return seed, 0
    return seed[:e], len(seed) - e

def extend_right(seed, reads, max_len=MAX_INSERT, stop=None):
    """Greedy majority extension of `seed` to the right with allele-forward `reads` (prepared).
    stop(contig) -> int|None: position where the contig hit the far flank (closes it).
    -> (contig, n_supporting_reads, closed_at|None)."""
    C = seed
    done = set()
    support = set()
    for _ in range(max_len // 20):
        tl = min(len(C), 250)
        tail = C[-tl:]
        tc = A.encode(tail)
        mask = _hp_mask(tail)
        hp = homopolymer_runs(tail[-12:], 8)
        hp_base = hp[-1][2] if hp and hp[-1][1] == 12 else None    # contig ends in a poly-A/T
        votes = []
        for k, pq in enumerate(reads):
            if k in done:
                continue
            a = A._best(pq, tail, tc, False, ("+",), PAR)
            if a is None or a.q_end - a.q_start < EXT_MIN_OVL:
                continue
            if a.r_end < tl - 2 or (a.q_start > 2 and a.r_start > 2):
                continue
            if not _informative(tail, a.r_start, a.r_end) or _inf_identity(a, mask) < EXT_MIN_ID:
                continue
            trim = tl - a.r_end
            ext = pq.seq[a.q_end + trim:]
            if hp_base:
                ext = ext.lstrip(hp_base)        # poly-A length differs per read: vote after the run
            support.add(k)
            if not ext:
                if a.q_start <= 2:
                    done.add(k)          # fully contained: never useful again
                continue
            votes.append(ext)
        if not votes:
            break
        add = []
        for i in range(EXT_STEP):
            col = [v[i] for v in votes if i < len(v)]
            if not col:
                break
            best = max("ACGT", key=col.count)
            if len(col) >= 2 and col.count(best) / len(col) < 0.6:
                break
            add.append(best)
        if not add:
            break
        C += "".join(add)
        if stop:
            at = stop(C)
            if at is not None:
                return C, len(support), at
        if len(C) - len(seed) > max_len:
            break
    return C, len(support), None


def _closer(far_flank, start_after):
    """stop() for extend_right: the far flank's first 60 bp found in the contig (after the seed)."""
    probe = far_flank[:60]
    pq = A._Prepared(probe)

    def stop(C):
        if len(probe) < 30:
            return None
        w0 = max(start_after, len(C) - 400)
        win = C[w0:]
        a = A._best(pq, win, A.encode(win), False, ("+",), PAR)
        if a and a.q_start <= 3 and a.q_end - a.q_start >= 30 and a.identity >= 0.92:
            return w0 + a.r_start - a.q_start
        return None
    return stop


RT_ANCHOR = 30         # informative contig bases before the run that a read-through read must match
RT_MIN_TAIL = 15       # min bases a read must carry beyond the run
RT_CLUSTER_ID = 0.8    # tails agree over their first 20 bp
RT_EL_MIN = 25         # consensus hit on a read-through tail: >= this many bases ...
RT_EL_ID = 0.9         # ... at >= this identity
RT_TD_MAX = 120        # unanchored read-through: consensus 3' end within this many tail bases


def _strip_run(s, base):
    """Skip a poly-`base` run at the start of s, tolerating isolated impurities that are followed by
    more run (TTTTATTTTT...): -> index of the first base after the run."""
    i = 0
    while True:
        while i < len(s) and s[i] == base:
            i += 1
        nxt = s[i + 1:i + 11]
        if i < len(s) and len(nxt) == 10 and nxt.count(base) >= 8:
            i += 1
            continue
        return i


def _tail_clusters(tails):
    clusters = []                      # [[(run_len, tail), ...], ...]
    for t in sorted(tails, key=lambda x: -len(x[1])):
        for cl in clusters:
            ref = cl[0][1]
            n = min(20, len(t[1]), len(ref))
            if sum(x == y for x, y in zip(t[1][:n], ref[:n])) / n >= RT_CLUSTER_ID:
                cl.append(t)
                break
        else:
            clusters.append([t])
    return clusters


def _tail_consensus(cl):
    out = []
    for i in range(max(len(t) for _, t in cl)):
        col = [t[i] for _, t in cl if i < len(t)]
        out.append(max("ACGT", key=col.count))
    return "".join(out)


def _guide(tail, cons_entries, at_3p=False):
    """Best young-element consensus hit of a post-run tail (>= RT_EL_MIN bp at >= RT_EL_ID) or None.
    at_3p: the hit must reach the consensus 3' end within the first RT_TD_MAX tail bases (the run is
    the element's poly-A, possibly behind a short 3' transduction + inner poly-A:
    TTTT | transduced | TTTT | revcomp(element 3' end))."""
    hit = None
    for ent in cons_entries:
        h = A._best(A._Prepared(tail), ent["seq"], ent["codes"], False, ("+", "-"), PAR)
        if not h or h.q_end - h.q_start < RT_EL_MIN or h.identity < RT_EL_ID:
            continue
        if at_3p and (h.q_start > RT_TD_MAX or h.r_end < ent["len"] - 10):
            continue
        if hit is None or h.score > hit[1].score:
            hit = (ent["name"], h)
    return hit


def _readthrough(C, reads, cons_entries, min_start=0):
    """The contig ends in (or just after) a poly-A/T and majority extension stalled there.

    Anchored mode: the sequence read right after a long homopolymer is noisy (phasing), so the few
    reads that cross it carry different tails and no column reaches a majority. Collect every read
    that matches the contig just before the run and crosses it, cluster their post-run tails, and
    continue with the tail that (a) aligns to a young-element consensus (>= RT_EL_MIN bp at
    >= RT_EL_ID; most reads, then best score, wins) or else (b) holds >= 2 reads and >= 60 % of
    all crossing tails.

    Unanchored mode (no read crosses from the contig through the run: a poly-A longer than a read
    minus its anchor): reads that start INSIDE the run and leave it (mates of the discordant
    anchors) carry the element's 3' end; take their tail cluster if >= 2 reads agree and it reaches a
    consensus 3' end within RT_TD_MAX bases (allowing a short 3' transduction before the element). The two pieces are joined inside
    the run, whose length is then only a lower bound.
    -> (new contig, info dict) or None."""
    runs = [r for r in homopolymer_runs(C, 12) if r[1] >= len(C) - 8 and r[0] >= min_start + RT_ANCHOR]
    if not runs:
        return None
    a0, a1, base = runs[-1]
    anchor = C[a0 - RT_ANCHOR:a0]
    if not _informative(anchor, 0, len(anchor), 20):
        return None
    ac = A.encode(anchor)
    tails, inside = [], []
    for pq in reads:
        a = A._best(pq, anchor, ac, False, ("+",), PAR)
        if a is not None and a.q_end - a.q_start >= 20 and a.identity >= EXT_MIN_ID and a.r_end >= len(anchor) - 1:
            s = pq.seq[a.q_end + (len(anchor) - a.r_end):]
            k = _strip_run(s, base)
            if k >= 8 and len(s) - k >= RT_MIN_TAIL:
                tails.append((k, s[k:]))
            continue                   # anchored reads that end inside the run carry nothing
        r = [x for x in homopolymer_runs(pq.seq, 12) if x[2] == base and x[0] <= 3]
        if r:                          # read starts inside the run
            k = _strip_run(pq.seq, base)
            if k >= 12 and len(pq.seq) - k >= RT_EL_MIN:
                inside.append((k, pq.seq[k:]))
    pick = None
    if tails:
        best = None
        for cl in _tail_clusters(tails):
            tail = _tail_consensus(cl)
            hit = _guide(tail, cons_entries)
            key = (hit is not None, len(cl), hit[1].score if hit else 0)
            if best is None or key > best[0]:
                best = (key, cl, tail, hit)
        (has_hit, n, _), cl, tail, hit = best
        if has_hit or (n >= 2 and n / len(tails) >= 0.6):
            pick = dict(cl=cl, tail=tail, hit=hit, crossing=len(tails), competing=len(_tail_clusters(tails)) - 1,
                        anchored=True, run=max(a1 - a0, sorted(k for k, _ in cl)[len(cl) // 2]))
    if pick is None and inside:
        best = None
        for cl in _tail_clusters(inside):
            if len(cl) < 2:
                continue
            tail = _tail_consensus(cl)
            hit = _guide(tail, cons_entries, at_3p=True)
            if hit and (best is None or (len(cl), hit[1].score) > best[0]):
                best = ((len(cl), hit[1].score), cl, tail, hit)
        if best:
            _, cl, tail, hit = best
            pick = dict(cl=cl, tail=tail, hit=hit, crossing=len(inside), competing=len(_tail_clusters(inside)) - 1,
                        anchored=False, run=max(a1 - a0, max(k for k, _ in cl)))
    if pick is None:
        return None
    tail, hit = pick["tail"], pick["hit"]
    info = {"base": base, "at": max(a0, min_start + SEED_FLANK), "run": pick["run"], "reads": len(pick["cl"]),
            "crossing": pick["crossing"], "competing": pick["competing"], "tail_len": len(tail),
            "anchored": pick["anchored"], "guide": None}
    if hit:
        h = hit[1]
        info["guide"] = {"element": hit[0], "strand": h.strand, "cons": [h.r_start, h.r_end],
                         "identity": round(h.identity, 4), "len": h.q_end - h.q_start}
    return C[:a0] + base * pick["run"] + tail, info


def extend_through(seed, reads, max_len=MAX_INSERT, stop=None, cons_entries=(), min_start=0):
    """extend_right, and when it stalls at a poly-A/T, continue with _readthrough's tail.
    -> (contig, n_supporting_reads, closed_at|None, [read-through info])."""
    C, n, at = extend_right(seed, reads, max_len, stop)
    info = []
    for _ in range(2):
        if at is not None or not cons_entries:
            break
        rt = _readthrough(C, reads, cons_entries, min_start)
        if rt is None:
            break
        C2, inf = rt
        info.append(inf)
        if stop:
            at = stop(C2)
            if at is not None:
                C = C2
                break
        C, n2, at = extend_right(C2, reads, max_len, stop)
        n = max(n, n2)
    return C, n, at, info


def _join_homopolymer(r_ins, l_ins):
    """One contig is nothing but a poly-A/T and the other starts (ends) with the same run: they
    meet inside the run, whose true length is unknown (reads cannot span it)."""
    def whole(x):
        h = homopolymer_runs(x, 8)
        return h[0][2] if len(h) == 1 and h[0][0] <= 2 and h[0][1] >= len(x) - 2 else None
    rb, lb = whole(r_ins), whole(l_ins)
    if rb:
        h = [x for x in homopolymer_runs(l_ins, 8) if x[0] <= 2 and x[2] == rb]
        if h:
            n = max(len(r_ins), h[0][1])
            return rb * n + l_ins[h[0][1]:]
    if lb:
        h = [x for x in homopolymer_runs(r_ins, 8) if x[1] >= len(r_ins) - 2 and x[2] == lb]
        if h:
            n = max(len(l_ins), h[-1][1] - h[-1][0])
            return r_ins[:h[-1][0]] + lb * n
    return None


def merge_inserts(r_ins, l_ins):
    """R insert suffix overlapping the L insert prefix -> merged insert or None."""
    if not r_ins or not l_ins:
        return None
    q = l_ins[:300]
    rt0 = max(0, len(r_ins) - 600)
    rt = r_ins[rt0:]
    a = A._best(A._Prepared(q), rt, A.encode(rt), False, ("+",), PAR)
    if a is None or a.q_end - a.q_start < 20 or _inf_identity(a, _hp_mask(rt)) < 0.9:
        return None
    if a.q_start > 3 and not all(_hp_mask(q)[:a.q_start]):     # only a poly-A/T may precede the overlap
        return None
    if a.r_end < len(rt) - 3 and a.q_end < len(q) - 3:
        return None
    if not _informative(rt, a.r_start, a.r_end, 15):
        return None
    return r_ins[:rt0 + a.r_start] + l_ins[a.q_start:]


# --------------------------------------------------------------------------- 2. element chains

class Consensus:
    def __init__(self, rte_lib):
        self.entries = []
        for i, e in enumerate(rte_lib.entries):
            if e["library"] == "consensus" and e["name"] in FAMILY:
                self.entries.append({"name": e["name"], "family": FAMILY[e["name"]], "seq": rte_lib.seqs[i],
                                     "codes": rte_lib.codes[i], "len": len(rte_lib.seqs[i]),
                                     "landmarks": rte_lib.landmarks.get(e["name"], [])})
        self.by_name = {e["name"]: e for e in self.entries}


def chain(seq, ent, masked=None, max_segs=10):
    """Iterative local alignment of `seq` to consensus `ent` on both strands.
    masked: list of (start, end) already explained (poly-A...). -> list of segment dicts (query coords)."""
    s = list(seq.upper())
    for a, b in masked or []:
        for i in range(a, b):
            s[i] = "N"
    segs = []
    for _ in range(max_segs):
        q = "".join(s)
        if sum(c != "N" for c in q) < SEG_MIN:
            break
        a = A._best(A._Prepared(q), ent["seq"], ent["codes"], False, ("+", "-"), PAR)
        if a is None or a.q_end - a.q_start < SEG_MIN or a.score < SEG_MIN_SCORE:
            break
        # identity on the unmasked bases only
        cols = [(x, y) for x, y in zip(a.q_aln, a.r_aln) if x != "N"]
        ident = sum(x == y for x, y in cols) / max(1, len(cols))
        for i in range(a.q_start, a.q_end):
            s[i] = "N"
        if ident < SEG_MIN_ID:
            continue
        segs.append({"q_start": a.q_start, "q_end": a.q_end, "strand": a.strand, "cons_start": a.r_start,
                     "cons_end": a.r_end, "score": a.score, "identity": round(ident, 4),
                     "mismatches": a.mismatches, "gaps": a.gaps,
                     "aln": {"q": a.q_aln, "m": a.match, "r": a.r_aln}})
    return sorted(segs, key=lambda x: x["q_start"])


def _uncovered(n, ivs, min_len):
    out, pos = [], 0
    for a, b in sorted(ivs):
        if a - pos >= min_len:
            out.append((pos, a))
        pos = max(pos, b)
    if n - pos >= min_len:
        out.append((pos, n))
    return out


# --------------------------------------------------------------------------- 5. reads on the model

def _ops(a):
    """Alignment -> (list of [model_pos, 'X'|'I'|'D', bases]) in model coordinates."""
    ops, j = [], a.r_start
    for x, y in zip(a.q_aln, a.r_aln):
        if x != "-" and y != "-":
            if x != y:
                ops.append([j, "X", x])
            j += 1
        elif x == "-":
            if ops and ops[-1][1] == "D" and ops[-1][0] + len(ops[-1][2]) == j:
                ops[-1][2] += y
            else:
                ops.append([j, "D", y])
            j += 1
        else:
            if ops and ops[-1][1] == "I" and ops[-1][0] == j:
                ops[-1][2] += x
            else:
                ops.append([j, "I", x])
    return ops


def place(seq, model, mcodes):
    """Best placement of one read on the model (both strands) + a split part for a long unaligned end."""
    pq = A._Prepared(seq)
    a = A._best(pq, model, mcodes, False, ("+", "-"), PAR)
    if a is None or a.q_end - a.q_start < 20:
        return None
    d = {"start": a.r_start, "end": a.r_end, "strand": a.strand, "q_start": a.q_start, "q_end": a.q_end,
         "qlen": a.qlen, "identity": round(a.identity, 4), "mismatches": a.mismatches, "gaps": a.gaps,
         "score": a.score, "ops": _ops(a), "aln": {"q": a.q_aln, "m": a.match, "r": a.r_aln}}
    # largest unaligned end >= 20 bp: second (split / supplementary) placement
    left, right = a.q_start, a.qlen - a.q_end
    if max(left, right) >= 20:
        sub = seq[:a.q_start] if left >= right else seq[a.q_end:]
        off = 0 if left >= right else a.q_end
        b = A._best(A._Prepared(sub), model, mcodes, False, ("+", "-"), PAR)
        if b is not None and b.q_end - b.q_start >= 20 and b.identity >= 0.85:
            d["split"] = {"start": b.r_start, "end": b.r_end, "strand": b.strand, "q_start": off + b.q_start,
                          "q_end": off + b.q_end, "identity": round(b.identity, 4), "ops": _ops(b)}
    return d


# --------------------------------------------------------------------------- driver

class Reconstructor:
    def __init__(self, builder):
        self.b = builder
        self.cons = Consensus(builder.rte)

    def _reads(self, d, minus, smap):
        fw = revcomp if minus else (lambda s: s)
        keep = ("CLIP", "DISC", "MATE", "POLYA", "SPAN")
        rows = [r for r in d["reads"] if r["role"] in keep and r["seq"]]
        if len(rows) > MAX_READS:       # spread over sides/roles: keep every anchor that has a mate
            rows = sorted(rows, key=lambda r: (r["role"] not in ("CLIP", "MATE"), r["sample"]))[:MAX_READS]
        out = []
        for i, r in enumerate(rows):
            out.append({"i": i, "role": r["role"], "side": smap.get(r["side"], r["side"]), "sample": r["sample"],
                        "frag": r["frag"], "r12": r["r12"], "seq": fw(r["seq"]).upper()})
        return out

    def run(self, locus_id, L):
        t0 = time.time()
        tm = {}
        d = self.b.ds.get(locus_id)
        lift = L["lift"]
        out = {"id": locus_id, "patient": L.get("patient"), "lift": lift, "discovery": L.get("discovery"),
               "annotation_class": (L.get("annotation") or {}).get("class"),
               "families": [e["name"] for e in self.cons.entries]}
        if not lift.get("contig") or lift.get("start") is None:
            out["error"] = "locus not liftable to hs1: nothing to reconstruct against"
            return out
        minus = lift["strand"] == "-"
        smap = {"L": "R", "R": "L"} if minus else {"L": "L", "R": "R"}
        c, hs, he = lift["contig"], lift["start"], lift["end"]
        up = self.b.g.fetch(c, max(0, he - FLANK), he)
        down = self.b.g.fetch(c, hs, hs + FLANK)
        clips = {x["side"]: x.get("seq") or "" for x in L.get("clips") or []}
        reads = self._reads(d, minus, smap)
        tm["reads_ms"] = ms(t0)

        # ---- 1. contigs
        pq_f = [A._Prepared(r["seq"]) for r in reads]
        pq_r = [A._Prepared(revcomp(r["seq"])) for r in reads]
        has_r, has_l = bool(clips.get("R")), bool(clips.get("L"))
        r_seed, rt = trim_seed(up[-SEED_FLANK:] + clips.get("R", ""), pq_f, SEED_FLANK + 1) if has_r else ("", 0)
        l_seed, lt = trim_seed(revcomp(clips.get("L", "") + down[:SEED_FLANK]), pq_r, SEED_FLANK + 1) if has_l else ("", 0)
        seed_trim = {"R": rt, "L": lt}
        jobs = {}
        if has_r:
            jobs["R"] = _pool().submit(extend_through, r_seed, pq_f, MAX_INSERT, _closer(down, len(r_seed)), self.cons.entries)
        if has_l:
            jobs["L"] = _pool().submit(extend_through, l_seed, pq_r, MAX_INSERT, _closer(revcomp(up), len(l_seed)), self.cons.entries)
        contigs = {}
        r_ins = l_ins = ""
        closed = None
        out["seed_trim"] = seed_trim
        if "R" in jobs:
            C, nsup, at, rthr = jobs["R"].result()
            r_ins = C[SEED_FLANK:at] if at is not None else C[SEED_FLANK:]
            contigs["R"] = {"clip_len": len(clips["R"]), "len": len(r_ins), "extended": len(r_ins) - (len(clips["R"]) - rt), "trimmed": rt,
                            "reads": nsup, "closed": at is not None,
                            "readthrough": [dict(x, at=x["at"] - SEED_FLANK) for x in rthr]}
            if at is not None:
                closed = "R"
        if "L" in jobs:
            C, nsup, at, rthr = jobs["L"].result()
            C = revcomp(C)
            cut = len(C) - SEED_FLANK
            if at is not None:
                start = len(C) - at
                l_ins = C[start:cut]
            else:
                l_ins = C[:cut]
            contigs["L"] = {"clip_len": len(clips["L"]), "len": len(l_ins), "extended": len(l_ins) - (len(clips["L"]) - lt), "trimmed": lt,
                            "reads": nsup, "closed": at is not None,
                            # read-through positions in l_ins coordinates (the L contig is built reverse-complemented)
                            "readthrough": [dict(x, at=len(l_ins) - (x["at"] - SEED_FLANK)) for x in rthr]}
            if at is not None and closed is None:
                closed = "L"
        tm["contigs_ms"] = ms(t0)

        merged = None
        how = None
        conflict = None
        if closed == "R" and has_l and len(l_ins) > len(r_ins) + 10:
            conflict = (f"the R contig reaches the downstream flank after {len(r_ins)} bp, but the L contig "
                        f"holds {len(l_ins)} bp of insert: the two junctions disagree")
        elif closed == "L" and has_r and len(r_ins) > len(l_ins) + 10:
            conflict = (f"the L contig reaches the upstream flank after {len(l_ins)} bp, but the R contig "
                        f"holds {len(r_ins)} bp of insert: the two junctions disagree")
        if closed == "R":
            merged, how = r_ins, "R contig reached the downstream flank"
        elif closed == "L":
            merged, how = l_ins, "L contig reached the upstream flank"
        else:
            merged = merge_inserts(r_ins, l_ins)
            how = "R and L contigs overlap" if merged is not None else None
            if merged is None:
                merged = _join_homopolymer(r_ins, l_ins)
                how = ("R and L contigs meet inside the poly-A/T (its length is a lower bound: no read spans it)"
                       if merged is not None else None)
            if merged is None and r_ins and l_ins:
                # sequence right after a long poly-A/T is notoriously poor (phasing); if dropping a short
                # stretch after the run lets the contigs meet, the other contig's clean read-through wins
                rr = homopolymer_runs(r_ins, 15)
                lr = homopolymer_runs(l_ins, 15)
                if rr and 0 < len(r_ins) - rr[-1][1] <= 60:
                    cut = r_ins[:rr[-1][1]]
                    m_ = merge_inserts(cut, l_ins) or _join_homopolymer(cut, l_ins)
                    if m_:
                        merged, how = m_, (f"R and L contigs meet after dropping {len(r_ins) - len(cut)} bp that followed "
                                           f"the R contig's poly-{rr[-1][2]} (not supported by the L contig)")
                if merged is None and lr and 0 < lr[0][0] <= 60:
                    cut = l_ins[lr[0][0]:]
                    m_ = merge_inserts(r_ins, cut) or _join_homopolymer(r_ins, cut)
                    if m_:
                        merged, how = m_, (f"R and L contigs meet after dropping {lr[0][0]} bp before the L contig's "
                                           f"poly-{lr[0][2]} (not supported by the R contig)")
        out["contigs"] = dict(contigs, merged=merged is not None, how=how, conflict=conflict,
                              r_insert=r_ins, l_insert=l_ins)

        # observed pieces in insert order, polished by the reads (clip consensus errors)
        pieces = [merged] if merged is not None else [p for p in (r_ins, l_ins)]
        pieces, n_pol = self._polish_pieces(up, down, pieces, reads)
        out["contigs"]["polished"] = n_pol
        tm["polish_ms"] = ms(t0)

        # ---- 2. element choice
        masks = [[(a, b) for a, b, _ in polya_runs(p)] for p in pieces]
        scored = []
        for ent in self.cons.entries:
            ch = [chain(p, ent, m) for p, m in zip(pieces, masks)]
            tot = sum(s["score"] for segs in ch for s in segs)
            aligned = sum(s["q_end"] - s["q_start"] for segs in ch for s in segs)
            scored.append((tot, aligned, ent, ch))
        scored.sort(key=lambda x: -x[0])
        tm["chain_ms"] = ms(t0)
        best = scored[0] if scored and scored[0][0] > 0 else None
        out["alternatives"] = [{"name": e["name"], "family": e["family"], "score": s, "aligned": al}
                               for s, al, e, _ in scored[:6]]
        ent = best[2] if best else None
        chains = best[3] if best else [[] for _ in pieces]
        for c_ in chains:
            for sg in c_:
                sg["element"] = ent["name"]
        # pieces the main element does not explain: chimeric / second element (best other consensus)
        if ent is not None:
            for k, p in enumerate(pieces):
                ivs = masks[k] + [(x["q_start"], x["q_end"]) for x in chains[k]]
                for a, b in _uncovered(len(p), ivs, SEG_MIN):
                    cand = []
                    for e2 in self.cons.entries:
                        if e2["family"] == ent["family"]:
                            continue
                        segs2 = chain(p[a:b], e2, max_segs=3)
                        if segs2:
                            cand.append((sum(x["score"] for x in segs2), e2, segs2))
                    if cand:
                        sc2, e2, segs2 = max(cand, key=lambda x: x[0])
                        for x in segs2:
                            x.update(q_start=x["q_start"] + a, q_end=x["q_end"] + a, element=e2["name"],
                                     secondary=True)
                            chains[k].append(x)
                chains[k].sort(key=lambda x: x["q_start"])
        out["secondary_elements"] = sorted({x["element"] for c_ in chains for x in c_ if x.get("secondary")})

        # ---- 3. model: up + pieces (+ fill) + down
        segs = []          # model-coordinate segments
        prov = []          # [start, end, kind]
        model = up
        prov.append([0, len(up), "flank"])
        segs.append({"type": "flank", "side": "up", "start": 0, "end": len(up),
                     "hs1": [c, he - len(up), he], "label": f"upstream flank hs1 {c}:{he - len(up):,}-{he:,}"})
        piece_off = []
        main_strand = _main_strand(chains, ent)
        for k, p in enumerate(pieces):
            if k == 1 and merged is None:
                fill, fmeta = self._fill(ent, chains, main_strand, has_r, has_l, r_ins, l_ins)
                if fill:
                    s0 = len(model)
                    model += fill
                    prov.append([s0, len(model), fmeta["kind"]])
                    segs.append(dict(fmeta, start=s0, end=len(model)))
            s0 = len(model)
            piece_off.append(s0)
            model += p
            if p:
                prov.append([s0, len(model), "observed"])
        insert_span = [len(up), len(model)]
        model += down
        prov.append([len(model) - len(down), len(model), "flank"])
        down_seg = {"type": "flank", "side": "down", "start": len(model) - len(down), "end": len(model),
                    "hs1": [c, hs, hs + len(down)], "label": f"downstream flank hs1 {c}:{hs:,}-{hs + len(down):,}"}

        # ---- 4. segments of the observed pieces
        site = (c, lift.get("site"))
        local = self.b.g.fetch(c, max(0, hs - LOCAL_BP), he + LOCAL_BP)
        local0 = max(0, hs - LOCAL_BP)
        local_c = A.encode(local)
        gm_on = gmap.available()        # waits for an index still loading (results are cached)
        for k, p in enumerate(pieces):
            off = piece_off[k]
            ivs = []
            for a, b, base in polya_runs(p):
                segs.append({"type": "polyA", "start": off + a, "end": off + b, "base": base,
                             "label": f"poly-{base} {b - a} bp"})
                ivs.append((a, b))
            for sg in chains[k]:
                segs.append(dict(sg, type="element", start=off + sg["q_start"],
                                 end=off + sg["q_end"], observed=True))
                ivs.append((sg["q_start"], sg["q_end"]))
            for a, b in _uncovered(len(p), ivs, 8):
                sub = p[a:b]
                row = {"type": "unmatched", "start": off + a, "end": off + b, "seq": sub}
                if b - a >= 20:
                    la = A._best(A._Prepared(sub), local, local_c, False, ("+", "-"), PAR)
                    if la and la.q_end - la.q_start >= 0.8 * (b - a) and la.identity >= 0.9:
                        row.update(type="local", hs1=[c, local0 + la.r_start, local0 + la.r_end],
                                   strand=la.strand, identity=round(la.identity, 4),
                                   dist=_dist(local0 + la.r_start, local0 + la.r_end, hs, he),
                                   aln={"q": la.q_aln, "m": la.match, "r": la.r_aln})
                    elif b - a >= 25 and gm_on:
                        gm = gmap.map_read(sub, site)
                        if gm and gm.get("status") in ("unique", "multi"):
                            row.update(type="genomic", genome_map=gm)
                        else:
                            row["genome_map"] = gm
                segs.append(row)
        segs.append(down_seg)
        segs.sort(key=lambda x: (x["start"], x["end"]))
        out["element"] = None if ent is None else {
            "name": ent["name"], "family": ent["family"], "len": ent["len"], "strand": main_strand,
            "landmarks": ent["landmarks"]}
        tm["segments_ms"] = ms(t0)

        # ---- 5. reads on the model (twice: polish inferred bases between)
        placed = self._place_all(reads, model)
        model, polished = _polish(model, prov, placed)
        if polished:
            placed = self._place_all(reads, model)
        for sg in segs:
            if sg["type"] == "element" and not sg.get("observed") and ent is not None:
                _realign_fill(sg, model, ent)
            if sg["type"] == "element" and sg.get("aln"):
                sg["cons_track"], sg["cons_missing"] = _cons_track(sg)
        tm["reads_place_ms"] = ms(t0)

        out["model"] = {"seq": model, "len": len(model), "prov": prov, "insert": insert_span,
                        "flank": FLANK, "polished": polished,
                        "tsd": _tsd(lift, d, insert_span, len(up))}
        out["segments"] = segs
        out["events"] = _events(segs, ent, main_strand, lift, d, out["contigs"])
        out["reads"] = []
        for r, pl in zip(reads, placed):
            out["reads"].append({"i": r["i"], "role": r["role"], "side": r["side"], "sample": r["sample"],
                                 "frag": r["frag"], "r12": r["r12"], "len": len(r["seq"]), "seq": r["seq"],
                                 "place": pl})
        out["pairs"] = self._pairs(out["reads"], ent, site, gm_on)
        out["coverage"], out["disagree"] = _pileup(model, placed)
        out["diagnostics"] = _diagnostics(segs, ent, model)
        tm["total_ms"] = ms(t0)
        out["timings"] = tm
        return out

    # -- helpers
    def _polish_pieces(self, up, down, pieces, reads):
        """Substitutions only: a contig base that >= 3 covering reads contradict with >= 70 % agreement."""
        spacer = "N" * 30
        model, offs = up, []
        for p in pieces:
            offs.append(len(model))
            model += p + spacer
        model = model[:-len(spacer)] + down if pieces else model + down
        placed = self._place_all(reads, model)
        votes = {}
        for p in placed:
            if not p or p["strand"] != "+" or p["identity"] < 0.85:
                continue
            j = p["start"]
            for x, y in zip(p["aln"]["q"], p["aln"]["r"]):
                if y == "-":
                    continue
                if x != "-":
                    votes.setdefault(j, []).append(x)
                j += 1
        out, n = [], 0
        for p, o in zip(pieces, offs):
            q = list(p)
            for i in range(len(q)):
                v = votes.get(o + i)
                if not v or len(v) < 3:
                    continue
                b = max("ACGT", key=v.count)
                if b != q[i].upper() and v.count(b) >= 0.7 * len(v):
                    q[i] = b
                    n += 1
            out.append("".join(q))
        return out, n

    def _place_all(self, reads, model):
        mu = model.upper()
        mc = A.encode(mu)
        return list(_pool().map(lambda r: place(r["seq"], mu, mc), reads))

    def _fill(self, ent, chains, strand, has_r, has_l, r_ins, l_ins):
        """Consensus between the R piece's last and the L piece's first element segment."""
        gap = {"type": "gap", "kind": "gap", "label": "unresolved: R and L contigs do not meet"}
        if ent is None or strand is None or not (has_r and has_l):
            return "N" * 100, dict(gap, label="unresolved gap (no element model / one-sided)")
        R = [s for s in chains[0] if s["strand"] == strand and not s.get("secondary")]
        Lc = [s for s in chains[1] if s["strand"] == strand and not s.get("secondary")]
        n = ent["len"]
        if strand == "+":
            p1 = max(R, key=lambda s: s["q_end"])["cons_end"] if R else None
            p2 = min(Lc, key=lambda s: s["q_start"])["cons_start"] if Lc else n
        else:
            p1 = max(R, key=lambda s: s["q_end"])["cons_start"] if R else n
            p2 = min(Lc, key=lambda s: s["q_start"])["cons_end"] if Lc else None
        if p1 is None or p2 is None:
            return "N" * 100, gap
        lo, hi = (p1, p2) if strand == "+" else (p2, p1)
        if hi - lo < 0:
            return "N" * 20, dict(gap, label=f"unresolved: facing segments overlap by {lo - hi} bp in "
                                         f"{ent['name']} but the sequences do not merge")
        if hi - lo == 0:
            return "", None
        f = ent["seq"][lo:hi]
        if strand == "-":
            f = revcomp(f)
        return f.lower(), {"type": "element", "kind": "inferred", "element": ent["name"], "strand": strand,
                           "cons_start": lo, "cons_end": hi, "observed": False, "identity": None,
                           "label": f"inferred from {ent['name']} consensus {lo + 1}-{hi} (not covered by the contigs)"}

    def _pairs(self, reads, ent, site, gm_on):
        mates = {(r["side"], r["sample"], r["frag"]): r for r in reads if r["role"] == "MATE"}
        out, seen = [], set()
        for r in reads:
            if r["role"] not in ("DISC", "CLIP", "POLYA"):
                continue
            key = (r["role"], r["side"], r["sample"], r["frag"])
            m = mates.get(key[1:])
            if m is None or key in seen:
                continue
            seen.add(key)
            a, b = r["place"], m["place"]
            row = {"anchor": r["i"], "mate": m["i"], "kind": "discordant" if r["role"] == "DISC" else "clip",
                   "side": r["side"], "sample": r["sample"]}
            good = lambda p, n: p is not None and (p["q_end"] - p["q_start"]) >= 0.7 * n
            if not good(b, m["len"]):
                row["status"] = "mate_off_model"
                if ent is not None:
                    x = A._best(A._Prepared(m["seq"]), ent["seq"], ent["codes"], False, ("+", "-"), PAR)
                    if x and x.q_end - x.q_start >= 30 and x.identity >= 0.8:
                        row["mate_cons"] = {"element": ent["name"], "start": x.r_start, "end": x.r_end,
                                            "strand": x.strand, "identity": round(x.identity, 4),
                                            "q_start": x.q_start, "q_end": x.q_end}
                if gm_on:
                    row["mate_genome"] = gmap.map_read(m["seq"], site)
            elif not good(a, r["len"]):
                row["status"] = "anchor_off_model"
            elif a["strand"] != "+" or b["strand"] != "+":
                row["status"] = "wrong_orientation"
            else:
                span = max(a["end"], b["end"]) - min(a["start"], b["start"])
                row["span"] = span
                row["status"] = "ok" if span <= PAIR_MAX_SPAN else "too_far"
            out.append(row)
        return out


def ms(t0):
    return round((time.time() - t0) * 1000)


def _dist(a, b, hs, he):
    lo, hi = min(hs, he), max(hs, he)
    if b < lo:
        return b - lo
    if a > hi:
        return a - hi
    return 0


def _main_strand(chains, ent=None):
    """The element's orientation along the allele: the strand of the segment that reaches the
    consensus 3' end (the poly-A side fixes it: a 5'-inverted L1's inverted arm can be the longer
    one), else the strand covering the most bases."""
    if ent is not None:
        ends = {s["strand"] for segs in chains for s in segs
                if not s.get("secondary") and s["cons_end"] >= ent["len"] - 20}
        if len(ends) == 1:
            return ends.pop()
    w = {"+": 0, "-": 0}
    for segs in chains:
        for s in segs:
            if not s.get("secondary"):
                w[s["strand"]] += s["q_end"] - s["q_start"]
    if not (w["+"] or w["-"]):
        return None
    return "+" if w["+"] >= w["-"] else "-"


def _polish(model, prov, placed):
    """Replace inferred (consensus) bases by the read majority where >= 1 read covers them."""
    inferred = [(a, b) for a, b, k in prov if k == "inferred"]
    if not inferred:
        return model, 0
    votes = {}
    for p in placed:
        if not p or p["strand"] != "+":
            continue
        j = p["start"]
        for x, y in zip(p["aln"]["q"], p["aln"]["r"]):
            if y == "-":
                continue
            if x != "-":
                votes.setdefault(j, []).append(x.upper())
            j += 1
    s = list(model)
    n = 0
    for a, b in inferred:
        for j in range(a, b):
            v = votes.get(j)
            if v:
                base = max("ACGT", key=v.count)
                if v.count(base) * 2 > len(v):
                    if base != s[j].upper():
                        n += 1
                    s[j] = base           # uppercase = read-supported
    return "".join(s), n


def _realign_fill(sg, model, ent):
    q = model[sg["start"]:sg["end"]]
    a = A._best(A._Prepared(q), ent["seq"], ent["codes"], True, (sg["strand"],), PAR)
    if a:
        sg.update(identity=round(a.identity, 4), mismatches=a.mismatches, gaps=a.gaps,
                  aln={"q": a.q_aln, "m": a.match, "r": a.r_aln})


def _pileup(model, placed):
    n = len(model)
    cov = [0] * n
    cnt = {}
    for p in placed:
        if not p or p["strand"] != "+":
            continue
        for j in range(p["start"], p["end"]):
            cov[j] += 1
        for pos, op, b in p["ops"]:
            if op == "X":
                cnt.setdefault(pos, {}).setdefault(b, 0)
                cnt[pos][b] += 1
    dis = []
    for pos, d in cnt.items():
        k = sum(d.values())
        if k >= 2 and cov[pos] and k / cov[pos] >= 0.3:
            dis.append({"pos": pos, "model": model[pos].upper(), "alt": d, "cov": cov[pos]})
    return cov, sorted(dis, key=lambda x: x["pos"])


def _tsd(lift, d, insert_span, up_len):
    gap = d.get("gap")
    kind = d.get("kind")
    if kind == "TSD" and gap:
        return {"kind": "TSD", "len": abs(gap),
                "up": [up_len - abs(gap), up_len], "down": [insert_span[1], insert_span[1] + abs(gap)]}
    if kind == "DELETION" and gap:
        return {"kind": "DELETION", "len": abs(gap)}
    return {"kind": kind, "len": 0}


def _events(segs, ent, strand, lift, d, contigs):
    ev = []
    for s2 in segs:
        if s2["type"] == "element" and s2.get("secondary"):
            ev.append({"type": "second_element", "pos": s2["start"], "len": s2["end"] - s2["start"],
                       "text": f"second element: {s2['element']} {s2['cons_start'] + 1}-{s2['cons_end']} "
                               f"({s2['strand']}, {s2['identity']:.0%}) at model {s2['start']}-{s2['end']}"})
    el = [s for s in segs if s["type"] == "element" and not s.get("secondary")]
    if ent is None:
        ev.append({"type": "no_element", "text": "no L1HS/L1PA2/L1PA3/AluY/SVA segment in the reconstructed insert"})
    gap = d.get("gap")
    if d.get("kind") == "TSD":
        ev.append({"type": "tsd", "text": f"target-site duplication {abs(gap)} bp"})
    elif d.get("kind") == "DELETION":
        ev.append({"type": "deletion_site", "text": f"target-site deletion {abs(gap)} bp"})
    if not el:
        return ev
    gaps = [s for s in segs if s["type"] == "gap"]

    def gap_note(a, b):
        if any(a["end"] <= g["start"] and g["end"] <= b["start"] for g in gaps):
            return " — across the unresolved middle (the two contigs never met), so not proven by a read"
        return ""

    for a, b in zip(el, el[1:]):
        pos = a["end"]
        if a["strand"] != b["strand"]:
            # inverted junction: do the two arms overlap in the consensus? (twin priming: small dup/del)
            ov = min(a["cons_end"], b["cons_end"]) - max(a["cons_start"], b["cons_start"])
            arms = f"{a['element']} {a['cons_start'] + 1}-{a['cons_end']} ({a['strand']}) | " \
                   f"{b['cons_start'] + 1}-{b['cons_end']} ({b['strand']})"
            if ov > 0:
                extra = f"; arms overlap by {ov} bp (inverted duplication)"
            else:
                extra = f"; {-ov} bp of consensus between the arms not present"
            ev.append({"type": "inversion", "pos": pos, "text": f"inversion junction at model {pos}: {arms}{extra}{gap_note(a, b)}",
                       "cons": [min(a["cons_start"], b["cons_start"]), max(a["cons_end"], b["cons_end"])]})
            continue
        # colinear: expected b to continue a in consensus space
        if a["strand"] == "+":
            delta = b["cons_start"] - a["cons_end"]
        else:
            delta = a["cons_start"] - b["cons_end"]
        if delta > 15:
            lo, hi = (a["cons_end"], b["cons_start"]) if a["strand"] == "+" else (b["cons_end"], a["cons_start"])
            ev.append({"type": "deletion", "pos": pos, "len": delta, "cons": [lo, hi],
                       "text": f"internal deletion: {a['element']} {lo + 1}-{hi} ({delta} bp) missing at model {pos}"
                               + gap_note(a, b)})
        elif delta < -15:
            lo = max(a["cons_start"], b["cons_start"])
            hi = min(a["cons_end"], b["cons_end"])
            ov = max(0, hi - lo)
            ends = (a["cons_end"], b["cons_start"] + 1) if a["strand"] == "+" else (a["cons_start"] + 1, b["cons_end"])
            txt = (f"rearrangement: {a['element']} jumps back {-delta} bp at model {pos} "
                   f"(… {ends[0]} → {ends[1]} …, {a['strand']} strand)")
            if ov:
                txt += f"; {lo + 1}-{hi} ({ov} bp) present twice (tandem duplication)"
            ev.append({"type": "duplication" if ov else "rearrangement", "pos": pos, "len": ov or -delta,
                       "cons": [lo, hi] if ov else [min(ends) - 1, max(ends)], "text": txt + gap_note(a, b)})
    # duplications between non-adjacent segments
    for i, a in enumerate(el):
        for b in el[i + 2:]:
            ov = min(a["cons_end"], b["cons_end"]) - max(a["cons_start"], b["cons_start"])
            if ov > 20:
                ev.append({"type": "duplication", "pos": b["start"], "len": ov,
                           "cons": [max(a["cons_start"], b["cons_start"]), min(a["cons_end"], b["cons_end"])],
                           "text": f"duplication: consensus {max(a['cons_start'], b['cons_start']) + 1}-"
                                   f"{min(a['cons_end'], b['cons_end'])} ({ov} bp) occurs in two segments"
                                   f" ({a['strand']}/{b['strand']})"})
    # truncation / 3' end (main strand segments)
    ms_ = [s for s in el if s["strand"] == strand] or el
    lo = min(s["cons_start"] for s in el)
    hi = max(s["cons_end"] for s in ms_)
    five_known = _five_end_observed(segs, strand)
    if lo > 0:
        txt = f"5′ end at {ent['name']} position {lo + 1} of {ent['len']} ({lo} bp 5′ truncated)"
        if not five_known:
            txt += " — the 5′ junction is not covered by an observed contig, so this is a lower bound"
        ev.append({"type": "truncation5", "cons": [0, lo], "len": lo, "text": txt, "observed": five_known})
    else:
        ev.append({"type": "full5", "text": f"reaches the {ent['name']} 5′ end (full-length 5′)"})
    ev.append({"type": "end3", "cons": [hi, ent["len"]],
               "text": f"element 3′ end at {hi} of {ent['len']}" + ("" if ent["len"] - hi <= 10 else
                                                                   f" ({ent['len'] - hi} bp of the 3′ end missing)")})
    # poly-A / transduction on the 3' side
    pa = [s for s in segs if s["type"] == "polyA"]
    for p in pa:
        ev.append({"type": "polyA", "pos": p["start"], "len": p["end"] - p["start"], "text": p["label"] +
                   f" at model {p['start']}-{p['end']}"})
    three = [s for s in segs if s["type"] in ("unmatched", "genomic", "local")]
    if strand and el:
        last = max(e["end"] for e in el) if strand == "+" else min(e["start"] for e in el)
        for u in three:
            beyond = u["start"] >= last if strand == "+" else u["end"] <= last
            between_pa = any(abs(p["end"] - u["start"]) <= 3 or abs(u["end"] - p["start"]) <= 3 for p in pa)
            if beyond and (between_pa or u["type"] != "unmatched"):
                where = ""
                if u.get("genome_map") and u["genome_map"].get("contig"):
                    g = u["genome_map"]
                    where = f" — maps {g['status']} to {g['contig']}:{g['start']:,}-{g['end']:,} ({g['strand']})"
                elif u.get("hs1"):
                    where = f" — matches hs1 {u['hs1'][0]}:{u['hs1'][1]:,}-{u['hs1'][2]:,}, {u['dist']:+,} bp from the site"
                ev.append({"type": "transduction", "pos": u["start"], "len": u["end"] - u["start"],
                           "text": f"3′ non-element sequence {u['end'] - u['start']} bp after the element 3′ end "
                                   f"(3′ transduction candidate){where}"})
            elif u["type"] in ("unmatched", "genomic", "local"):
                kind = {"unmatched": "unexplained", "genomic": "genome-derived", "local": "site-derived"}[u["type"]]
                ev.append({"type": "filler", "pos": u["start"], "len": u["end"] - u["start"],
                           "text": f"{kind} sequence {u['end'] - u['start']} bp at model {u['start']}-{u['end']}"})
    if contigs.get("conflict"):
        ev.append({"type": "conflict", "text": contigs["conflict"]})
    if not contigs.get("merged"):
        ev.append({"type": "unresolved", "text": "R and L contigs do not overlap: the middle of the insert is inferred "
                                                 "from the consensus (or unknown) — see the hatched region"})
    return ev


def _five_end_observed(segs, strand):
    el = [s for s in segs if s["type"] == "element" and not s.get("secondary")]
    if not el:
        return False
    return bool(min(el, key=lambda s: s["cons_start"]).get("observed"))


def _diagnostics(segs, ent, model):
    """Bases at the consensus diagnostic sites (e.g. L1 Ta) where an element segment covers them."""
    if ent is None:
        return []
    out = []
    for lm in ent["landmarks"]:
        if lm["name"] != "TA_DIAGNOSTIC":
            continue
        p = lm["start"]
        for sg in segs:
            if sg["type"] != "element" or not (sg["cons_start"] <= p < sg["cons_end"]) or "aln" not in sg:
                continue
            base = _base_at(sg, p)
            if base:
                mpos = base[2]
                supported = sg.get("observed", False) or (0 <= mpos < len(model) and model[mpos].isupper())
                out.append({"site": p + 1, "note": lm.get("note", ""), "base": base[0], "cons": base[1],
                            "pos": mpos, "observed": supported})
    return out


_COMP1 = str.maketrans("ACGTNacgtn-", "TGCANtgcan-")


def _cons_track(sg):
    """Consensus base aligned to each model position of an element segment, in ALLELE orientation
    (complemented for '-' segments): '' = model base not aligned ('-' = inserted in the model),
    and {model_pos: consensus bases missing from the model right before/after that position}."""
    q, r = sg["aln"]["q"], sg["aln"]["r"]
    n = sg["end"] - sg["start"]
    track = ["-"] * n
    ins = {}
    qi = 0
    plus = sg["strand"] == "+"
    for x, y in zip(q, r):
        mpos = sg["start"] + qi if plus else sg["end"] - 1 - qi
        if x == "-":                     # consensus base absent from the model
            key = mpos if plus else mpos + 1
            ins[key] = ins.get(key, "") + (y if plus else y.translate(_COMP1))
            continue
        if 0 <= mpos - sg["start"] < n:
            track[mpos - sg["start"]] = "-" if y == "-" else (y if plus else y.translate(_COMP1))
        qi += 1
    if not plus:
        ins = {k: v[::-1] for k, v in ins.items()}
    return "".join(track).upper(), ins


def _base_at(sg, cons_pos):
    """Query base aligned to consensus position cons_pos in a segment alignment (element sense)."""
    q, r = sg["aln"]["q"], sg["aln"]["r"]
    j, qi = sg["cons_start"], 0
    for x, y in zip(q, r):
        if y != "-":
            if j == cons_pos and x != "-":
                mpos = sg["start"] + qi if sg["strand"] == "+" else sg["end"] - 1 - qi
                return (x.upper(), y.upper(), mpos)
            j += 1
        if x != "-":
            qi += 1
    return None
