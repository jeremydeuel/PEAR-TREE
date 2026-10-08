"""Smith-Waterman / Gotoh pairwise alignment (numba), used to place clips and mates.

Conventions (see SPEC.md "align.py + rte.py"):

* Scoring: match ``+2``, mismatch ``-3``, ``N`` against anything ``-1``; affine gaps where
  a gap of length k costs ``gap_open + (k-1) * gap_extend`` (defaults ``-5`` / ``-2``,
  so a 1 bp indel costs -5, a 3 bp indel -9).
* Modes: ``"local"`` (Smith-Waterman, both ends free) and ``"glocal"`` (the query is
  aligned end-to-end, the reference locally, i.e. free leading/trailing reference).
* ``strand``: strand of the QUERY relative to the reference. For ``"-"`` the reverse
  complement of the query was aligned; ``q_aln`` then shows that reverse-complemented
  query as it reads along the reference ``+`` strand, while ``q_start``/``q_end`` are
  coordinates in the ORIGINAL (as passed) query, 0-based half-open.
* ``r_start``/``r_end``: 0-based half-open, relative to the ``ref`` string passed in.
* CIGAR uses the extended alphabet ``=`` (match), ``X`` (mismatch), ``I`` (base in query
  only), ``D`` (base in reference only), in reference order; for ``"-"`` hits it describes
  the reverse-complemented query. No soft clips are written (use q_start/q_end/qlen).
* ``match`` line: ``|`` identical, ``.`` mismatch (any N counts as mismatch), `` `` gap.
* ``identity`` = identical columns / alignment columns (gaps count as columns);
  ``mismatches`` = X columns; ``gaps`` = I + D columns.

Memory: the search pass keeps O(len(query)) DP state and records, for every reference
column, the best score of an alignment ending there AND that alignment's start column
(start propagation through H/E/F). The traceback is then re-run with a full direction
matrix only on the small reference slice ``[start - pad, end)``; a 20 kb window never
gets a 20 kb x |query| traceback matrix.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np
from numba import njit

MATCH = 2
MISMATCH = -3
N_SCORE = -1
GAP_OPEN = -5
GAP_EXTEND = -2

_NEG = -(1 << 28)

# base -> code (A0 C1 G2 T3, anything else 4 = N); case-insensitive
_ENC = np.full(256, 4, dtype=np.uint8)
for _c, _v in zip(b"ACGTacgt", (0, 1, 2, 3, 0, 1, 2, 3)):
    _ENC[_c] = _v
_COMP = str.maketrans("ACGTNacgtnRYKMrykmBVDHbvdh", "TGCANtgcanYRMKyrmkVBHDvbhd")


def revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def encode(seq: str) -> np.ndarray:
    """uint8 codes A0 C1 G2 T3 N4 (any non-ACGT is N)."""
    return _ENC[np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)]


@dataclass
class Alignment:
    score: int
    q_start: int
    q_end: int
    r_start: int
    r_end: int
    strand: str
    cigar: str
    q_aln: str
    match: str
    r_aln: str
    identity: float
    mismatches: int
    gaps: int
    qlen: int

    def to_dict(self) -> dict:
        return asdict(self)


# --------------------------------------------------------------------------- kernels
@njit(cache=True, nogil=True)
def _sub(a, b, ma, mm, ns):
    if a == 4 or b == 4:
        return ns
    return ma if a == b else mm


@njit(cache=True, nogil=True)
def _profile(q, ma, mm, ns):
    """prof[c, i] = score of query base i against reference code c."""
    m = q.size
    prof = np.empty((5, m), np.int32)
    for c in range(5):
        for i in range(m):
            prof[c, i] = _sub(q[i], c, ma, mm, ns)
    return prof


@njit(cache=True, nogil=True)
def _score_pass(q, r, glocal, ma, mm, ns, go, ge, colscore, colstart):
    """Fill colscore[j]/colstart[j] (j = 1..n, exclusive end on r) with the best score of an
    alignment ending at reference column j and that alignment's reference start."""
    m = q.size
    n = r.size
    NEG = -(1 << 28)
    prof = _profile(q, ma, mm, ns)
    H = np.empty(m + 1, np.int32)
    SH = np.zeros(m + 1, np.int32)
    E = np.full(m + 1, NEG, np.int32)
    SE = np.zeros(m + 1, np.int32)
    H[0] = 0
    for i in range(1, m + 1):
        H[i] = go + ge * (i - 1) if glocal else 0
    colscore[0] = H[m] if glocal else 0
    colstart[0] = 0
    for j in range(1, n + 1):
        pr = prof[r[j - 1]]
        diag = 0
        sdiag = j - 1
        hup = 0
        shup = j
        H[0] = 0
        SH[0] = j
        F = NEG
        SF = 0
        best = 0
        bests = j
        for i in range(1, m + 1):
            hleft = H[i]
            sleft = SH[i]
            e = E[i] + ge
            se = SE[i]
            if hleft + go >= e:
                e = hleft + go
                se = sleft
            E[i] = e
            SE[i] = se
            F += ge
            if hup + go >= F:
                F = hup + go
                SF = shup
            h = diag + pr[i - 1]
            sh = sdiag
            if e > h:
                h = e
                sh = se
            if F > h:
                h = F
                sh = SF
            if not glocal:
                if h <= 0:
                    h = 0
                    sh = j
                elif h > best:
                    best = h
                    bests = sh
            diag = hleft
            sdiag = sleft
            H[i] = h
            SH[i] = sh
            hup = h
            shup = sh
        if glocal:
            colscore[j] = H[m]
            colstart[j] = SH[m]
        else:
            colscore[j] = best
            colstart[j] = bests


@njit(cache=True, nogil=True)
def _score_pass2(qa, qb, r, glocal, ma, mm, ns, go, ge, colscore, colstart):
    """Two equal-length queries (forward and reverse complement) in one sweep over r; the
    two independent recurrences are interleaved for instruction-level parallelism.
    colscore/colstart: (2, n+1)."""
    m = qa.size
    n = r.size
    NEG = -(1 << 28)
    pa = _profile(qa, ma, mm, ns)
    pb = _profile(qb, ma, mm, ns)
    Ha = np.empty(m + 1, np.int32)
    Hb = np.empty(m + 1, np.int32)
    SHa = np.zeros(m + 1, np.int32)
    SHb = np.zeros(m + 1, np.int32)
    Ea = np.full(m + 1, NEG, np.int32)
    Eb = np.full(m + 1, NEG, np.int32)
    SEa = np.zeros(m + 1, np.int32)
    SEb = np.zeros(m + 1, np.int32)
    Ha[0] = 0
    Hb[0] = 0
    for i in range(1, m + 1):
        v = go + ge * (i - 1) if glocal else 0
        Ha[i] = v
        Hb[i] = v
    colscore[0, 0] = Ha[m] if glocal else 0
    colscore[1, 0] = colscore[0, 0]
    colstart[0, 0] = 0
    colstart[1, 0] = 0
    for j in range(1, n + 1):
        c = r[j - 1]
        pra = pa[c]
        prb = pb[c]
        da = 0
        db = 0
        sda = j - 1
        sdb = j - 1
        ua = 0
        ub = 0
        sua = j
        sub_ = j
        Fa = NEG
        Fb = NEG
        SFa = 0
        SFb = 0
        besta = 0
        bestb = 0
        bsa = j
        bsb = j
        for i in range(1, m + 1):
            la = Ha[i]
            lb = Hb[i]
            sla = SHa[i]
            slb = SHb[i]
            ea = Ea[i] + ge
            eb = Eb[i] + ge
            sea = SEa[i]
            seb = SEb[i]
            if la + go >= ea:
                ea = la + go
                sea = sla
            if lb + go >= eb:
                eb = lb + go
                seb = slb
            Ea[i] = ea
            Eb[i] = eb
            SEa[i] = sea
            SEb[i] = seb
            Fa += ge
            Fb += ge
            if ua + go >= Fa:
                Fa = ua + go
                SFa = sua
            if ub + go >= Fb:
                Fb = ub + go
                SFb = sub_
            ha = da + pra[i - 1]
            hb = db + prb[i - 1]
            sha = sda
            shb = sdb
            if ea > ha:
                ha = ea
                sha = sea
            if eb > hb:
                hb = eb
                shb = seb
            if Fa > ha:
                ha = Fa
                sha = SFa
            if Fb > hb:
                hb = Fb
                shb = SFb
            if not glocal:
                if ha <= 0:
                    ha = 0
                    sha = j
                elif ha > besta:
                    besta = ha
                    bsa = sha
                if hb <= 0:
                    hb = 0
                    shb = j
                elif hb > bestb:
                    bestb = hb
                    bsb = shb
            da = la
            db = lb
            sda = sla
            sdb = slb
            Ha[i] = ha
            Hb[i] = hb
            SHa[i] = sha
            SHb[i] = shb
            ua = ha
            ub = hb
            sua = sha
            sub_ = shb
        if glocal:
            colscore[0, j] = Ha[m]
            colscore[1, j] = Hb[m]
            colstart[0, j] = SHa[m]
            colstart[1, j] = SHb[m]
        else:
            colscore[0, j] = besta
            colscore[1, j] = bestb
            colstart[0, j] = bsa
            colstart[1, j] = bsb


@njit(cache=True, nogil=True)
def _traceback(q, r, glocal, ma, mm, ns, go, ge):
    """Full Gotoh DP of q vs r with direction matrix; the alignment is forced to END at the
    last column of r (r is a slice ending at the hit end). Returns
    (score, q_start, q_end, r_start, ops) where ops (reversed order is fixed here) are
    0 '=' 1 'X' 2 'I' 3 'D'."""
    m = q.size
    n = r.size
    NEG = -(1 << 28)
    tb = np.zeros((m + 1, n + 1), np.uint8)
    H = np.empty(m + 1, np.int32)
    E = np.full(m + 1, NEG, np.int32)
    H[0] = 0
    for i in range(1, m + 1):
        if glocal:
            H[i] = go + ge * (i - 1)
            tb[i, 0] = 3 | (8 if i > 1 else 0)
        else:
            H[i] = 0
    lastH = np.empty(m + 1, np.int32)
    for j in range(1, n + 1):
        rc = r[j - 1]
        diag = H[0]
        H[0] = 0
        F = NEG
        for i in range(1, m + 1):
            hleft = H[i]
            code = 0
            e1 = hleft + go
            e2 = E[i] + ge
            if e1 >= e2:
                E[i] = e1
            else:
                E[i] = e2
                code |= 4
            f1 = H[i - 1] + go
            f2 = F + ge
            if f1 >= f2:
                F = f1
            else:
                F = f2
                code |= 8
            h = diag + _sub(q[i - 1], rc, ma, mm, ns)
            src = 1
            if E[i] > h:
                h = E[i]
                src = 2
            if F > h:
                h = F
                src = 3
            if not glocal and h <= 0:
                h = 0
                src = 0
            tb[i, j] = code | src
            diag = hleft
            H[i] = h
        if j == n:
            for i in range(m + 1):
                lastH[i] = H[i]
    if n == 0:
        for i in range(m + 1):
            lastH[i] = H[i]
    # end cell
    if glocal:
        bi = m
    else:
        bi = 0
        bs = 0
        for i in range(1, m + 1):
            if lastH[i] > bs:
                bs = lastH[i]
                bi = i
    score = lastH[bi]
    ops = np.empty(m + n + 2, np.int8)
    k = 0
    i = bi
    j = n
    state = 0  # 0 H, 1 E (D: consume ref), 2 F (I: consume query)
    while i > 0:
        if j == 0:
            if glocal:
                ops[k] = 2
                k += 1
                i -= 1
                continue
            break
        c = tb[i, j]
        if state == 0:
            src = c & 3
            if src == 0:
                break
            if src == 1:
                ops[k] = 0 if (q[i - 1] == r[j - 1] and q[i - 1] != 4) else 1
                k += 1
                i -= 1
                j -= 1
            elif src == 2:
                state = 1
            else:
                state = 2
        elif state == 1:
            ops[k] = 3
            k += 1
            if not (c & 4):
                state = 0
            j -= 1
        else:
            ops[k] = 2
            k += 1
            if not (c & 8):
                state = 0
            i -= 1
    out = ops[:k][::-1].copy()
    return score, i, bi, j, out


@njit(cache=True, nogil=True)
def _pick_nonoverlapping(scores, starts, nstrand, maxk, floor):
    """Greedy: repeatedly take the best column whose interval [start, end) does not overlap
    any accepted interval. scores/starts: (nstrand, n+1). Returns array (k, 4):
    strand_idx, end, start, score."""
    n1 = scores.shape[1]
    acc = np.zeros((maxk, 4), np.int64)
    k = 0
    while k < maxk:
        bs = floor - 1
        bst = -1
        bj = -1
        for s in range(nstrand):
            for j in range(1, n1):
                sc = scores[s, j]
                if sc <= bs:
                    continue
                st = starts[s, j]
                ok = True
                for t in range(k):
                    if st < acc[t, 1] and j > acc[t, 2]:
                        ok = False
                        break
                if ok:
                    bs = sc
                    bst = s
                    bj = j
        if bj < 0:
            break
        acc[k, 0] = bst
        acc[k, 1] = bj
        acc[k, 2] = starts[bst, bj]
        acc[k, 3] = bs
        k += 1
    return acc[:k]


# --------------------------------------------------------------------------- python side
_OPCH = "=XID"


def _build(qs: str, rs: str, score: int, qi0: int, qi1: int,
           r_off: int, rj0: int, rj1: int, ops: np.ndarray, strand: str, qlen: int) -> Alignment:
    """qs: query string in the aligned orientation; rs: ref slice string."""
    qa, ml, ra, cig = [], [], [], []
    i, j = qi0, rj0
    nm = nx = ng = 0
    last, run = -1, 0
    for o in ops.tolist():
        if o == 0 or o == 1:
            qa.append(qs[i]); ra.append(rs[j]); ml.append("|" if o == 0 else ".")
            i += 1; j += 1
            if o == 0:
                nm += 1
            else:
                nx += 1
        elif o == 2:
            qa.append(qs[i]); ra.append("-"); ml.append(" "); i += 1; ng += 1
        else:
            qa.append("-"); ra.append(rs[j]); ml.append(" "); j += 1; ng += 1
        if o == last:
            run += 1
        else:
            if run:
                cig.append(f"{run}{_OPCH[last]}")
            last, run = o, 1
    if run:
        cig.append(f"{run}{_OPCH[last]}")
    ncol = len(ops)
    if strand == "+":
        q_start, q_end = qi0, qi1
    else:
        q_start, q_end = qlen - qi1, qlen - qi0
    return Alignment(score=int(score), q_start=int(q_start), q_end=int(q_end),
                     r_start=int(r_off + rj0), r_end=int(r_off + rj1), strand=strand,
                     cigar="".join(cig), q_aln="".join(qa), match="".join(ml), r_aln="".join(ra),
                     identity=(nm / ncol) if ncol else 0.0, mismatches=nx, gaps=ng, qlen=qlen)


class _Prepared:
    """A query encoded on both strands (strings kept for building gapped output)."""
    __slots__ = ("seq", "rc", "fwd", "rev", "qlen")

    def __init__(self, seq: str):
        self.seq = seq.upper()
        self.rc = revcomp(self.seq)
        self.fwd = encode(self.seq)
        self.rev = encode(self.rc)
        self.qlen = len(seq)


def _params(match, mismatch, n_score, gap_open, gap_extend):
    return (np.int32(match), np.int32(mismatch), np.int32(n_score),
            np.int32(gap_open), np.int32(gap_extend))


def _scan(pq: _Prepared, rcodes: np.ndarray, glocal: bool, strands, par):
    n = rcodes.size
    sc = np.empty((len(strands), n + 1), np.int32)
    st = np.empty((len(strands), n + 1), np.int32)
    if len(strands) == 2:
        _score_pass2(pq.fwd, pq.rev, rcodes, glocal, *par, sc, st)
    else:
        _score_pass(pq.fwd if strands[0] == "+" else pq.rev, rcodes, glocal, *par, sc[0], st[0])
    return sc, st


def _trace(pq: _Prepared, rstr: str, rcodes: np.ndarray, glocal: bool, strand: str,
           start: int, end: int, par, pad: int = 6) -> Alignment:
    s0 = max(0, start - pad)
    qc = pq.fwd if strand == "+" else pq.rev
    score, qi0, qi1, rj0, ops = _traceback(qc, rcodes[s0:end], glocal, *par)
    qs = pq.seq if strand == "+" else pq.rc
    return _build(qs, rstr[s0:end], score, qi0, qi1, s0, rj0, end - s0, ops, strand, pq.qlen)


def sw_align(query: str, ref: str, *, mode: str = "local", both_strands: bool = True,
             match: int = MATCH, mismatch: int = MISMATCH, n_score: int = N_SCORE,
             gap_open: int = GAP_OPEN, gap_extend: int = GAP_EXTEND,
             strand: str | None = None) -> Alignment | None:
    """Best alignment of ``query`` against ``ref`` (see module docstring for conventions).
    ``strand`` ("+"/"-") restricts to one strand (overrides both_strands)."""
    if not query or not ref:
        return None
    glocal = _mode(mode)
    par = _params(match, mismatch, n_score, gap_open, gap_extend)
    strands = (strand,) if strand else (("+", "-") if both_strands else ("+",))
    rstr = ref.upper()
    return _best(_Prepared(query), rstr, encode(rstr), glocal, strands, par)


def _best(pq: _Prepared, rstr: str, rcodes: np.ndarray, glocal: bool, strands, par,
          min_score: int = 1) -> Alignment | None:
    """Best alignment of a prepared query vs an upper-case ref and its codes."""
    if rcodes.size == 0 or pq.qlen == 0:
        return None
    sc, st = _scan(pq, rcodes, glocal, strands, par)
    flat = int(np.argmax(sc[:, 1:]))
    k, j = divmod(flat, sc.shape[1] - 1)
    j += 1
    if not glocal and int(sc[k, j]) < min_score:
        return None
    return _trace(pq, rstr, rcodes, glocal, strands[k], int(st[k, j]), int(j), par)


DEFAULT_PARAMS = _params(MATCH, MISMATCH, N_SCORE, GAP_OPEN, GAP_EXTEND)


def _mode(mode: str) -> bool:
    if mode not in ("local", "glocal"):
        raise ValueError(f"mode must be 'local' or 'glocal', not {mode!r}")
    return mode == "glocal"


def map_to_window(query: str, ref: str, offset: int = 0, *, min_identity: float = 0.85,
                  min_aligned: int = 20, max_hits: int = 5, mode: str = "local",
                  match: int = MATCH, mismatch: int = MISMATCH, n_score: int = N_SCORE,
                  gap_open: int = GAP_OPEN, gap_extend: int = GAP_EXTEND) -> list[dict]:
    """All non-overlapping hits of ``query`` in ``ref`` (both strands), best first.

    Each hit is ``Alignment.to_dict()`` plus absolute ``start``/``end`` (= r_start/r_end +
    offset). The first hit also carries ``second_best_score``: the score of the best
    alternative placement anywhere in the window whose reference interval does not overlap
    the best hit (either strand, NOT subject to min_identity/min_aligned; 0 if none) —
    best == second_best means the query is not uniquely placed within the window.
    Hits must pass ``min_identity`` and have ``q_end - q_start >= min_aligned``."""
    if not query or not ref:
        return []
    glocal = _mode(mode)
    par = _params(match, mismatch, n_score, gap_open, gap_extend)
    pq = _Prepared(query)
    rstr = ref.upper()
    rc = encode(rstr)
    strands = ("+", "-")
    sc, st = _scan(pq, rc, glocal, strands, par)
    floor = 1 if not glocal else _NEG + 1
    picks = _pick_nonoverlapping(sc, st, 2, max(2, 3 * max_hits), np.int32(floor))
    hits: list[dict] = []
    first_pick = -1
    for p_idx, (s_idx, end, start, _score) in enumerate(picks.tolist()):
        if len(hits) >= max_hits:
            break
        aln = _trace(pq, rstr, rc, glocal, strands[s_idx], int(start), int(end), par)
        if aln.identity < min_identity or (aln.q_end - aln.q_start) < min_aligned:
            continue
        d = aln.to_dict()
        d["start"] = aln.r_start + offset
        d["end"] = aln.r_end + offset
        if not hits:
            first_pick = p_idx
        hits.append(d)
    if hits:
        # best alternative placement = best pick other than the one reported first
        others = [int(picks[k, 3]) for k in range(len(picks)) if k != first_pick]
        hits[0]["second_best_score"] = max(others) if others else 0
    return hits


def warmup() -> None:
    """Compile (or load cached) numba kernels."""
    q = "ACGTACGTTAGCATCGATCGGATCGATTACG"
    r = "TTTTT" + q[:10] + "A" + q[10:] + "GGGGG"
    sw_align(q, r, mode="local")
    sw_align(q, r, mode="glocal")
    sw_align(q, r, strand="-")
    map_to_window(q, r * 3, 0)
