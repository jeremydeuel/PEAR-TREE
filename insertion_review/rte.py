"""Best-fit of a clip / mate sequence against the RTE reference library.

Library (``resources/rte_library/``, see its README): ``consensus.fa`` (9 class consensuses,
landmarks from ``consensus_landmarks.tsv`` converted 1-based inclusive -> 0-based
half-open), ``l1_intact.fa`` (L1Base FLI-L1; ``active`` = listed in ``active.tsv``),
``alu_y_intact.fa``, ``sva_intact.fa``, ``dfam_young.fa``. All sequences are element sense.

``best_fit(seq)``:
1. poly-A / poly-T awareness: a terminal A/T run (>= 8 bp, <= 1 non-A/T per 8) is reported
   in ``"polyA"`` and trimmed before alignment; a clip that is >= 80 % A (or T), or whose
   remainder after trimming is < 20 bp, returns a ``library="polyA"`` result
   (``strand "+"`` for poly-A = element sense along the query, ``"-"`` for poly-T) instead of a
   junk alignment.
2. 11-mer prefilter (both strands, homopolymer-rich k-mers ignored) ranks (sequence, strand)
   pairs by shared k-mers; the top ``n_candidates`` are aligned (local SW, align.py).
3. The class consensus field always comes from aligning all 9 consensuses (cheap, 26 kb)
   unless ``fast=True`` (then only the k-mer-best consensus).

Strands: ``strand`` is the strand of the QUERY relative to the element (sense) sequence;
``"-"`` = the element is antisense in the query's orientation. ``ref_start``/``ref_end`` are
0-based half-open on the library sequence (element sense), ``q_start``/``q_end`` on the query
as passed.
"""
from __future__ import annotations

import csv
import threading
from pathlib import Path

import numpy as np

from . import align as A
from .config import DEFAULT

K = 11
_MASK = (1 << (2 * K)) - 1
LIBRARIES = ("consensus", "l1_intact", "alu_y_intact", "sva_intact", "dfam_young")


def read_fasta(path: Path):
    name, desc, buf = None, "", []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    yield name, desc, "".join(buf)
                head = line[1:].split(None, 1)
                name, desc, buf = head[0], (head[1] if len(head) > 1 else ""), []
            elif line:
                buf.append(line)
    if name is not None:
        yield name, desc, "".join(buf)


def _read_tsv(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def family_of(name: str) -> str:
    u = name.upper()
    if u.startswith("L1"):
        return "L1"
    if u.startswith("ALU"):
        return "Alu"
    if u.startswith("SVA"):
        return "SVA"
    return "other"


def _kmer_codes(codes: np.ndarray) -> np.ndarray:
    """All valid (N-free) 11-mer codes of a uint8 code array, with low-complexity k-mers
    (>= 9 identical bases) removed. Returns unique codes (int64)."""
    n = codes.size
    if n < K:
        return np.empty(0, np.int64)
    c = codes.astype(np.int64)
    bad = (c == 4)
    c = np.where(bad, 0, c)
    win = np.lib.stride_tricks.sliding_window_view(c, K)
    w = (4 ** np.arange(K - 1, -1, -1, dtype=np.int64))
    kc = win @ w
    badw = np.lib.stride_tricks.sliding_window_view(bad, K).any(axis=1)
    cnt = np.stack([(win == b).sum(axis=1) for b in range(4)], axis=1).max(axis=1)
    keep = ~badw & (cnt < 9)
    return np.unique(kc[keep])


def polya_status(seq: str, min_len: int = 8) -> dict | None:
    """Longest terminal poly-A or poly-T run (tolerating 1 non-matching base per 8)."""
    s = seq.upper()
    best = None
    for base in "AT":
        for end in ("start", "end"):
            t = s if end == "start" else s[::-1]
            bad = 0
            last_good = 0
            for i, ch in enumerate(t):
                if ch == base:
                    last_good = i + 1
                else:
                    bad += 1
                    if bad > (i + 1) // 8:
                        break
            length = last_good
            if length >= min_len and (best is None or length > best["length"]):
                best = {"base": base, "length": length, "end": end}
    if best is not None:
        best["frac_seq"] = round(max(s.count("A"), s.count("T")) / max(1, len(s)), 3)
    return best


class RteLibrary:
    def __init__(self, lib_dir: Path | str = DEFAULT.rte_library, n_candidates: int = 30):
        lib_dir = Path(lib_dir)
        self.lib_dir = lib_dir
        self.n_candidates = n_candidates
        self.entries: list[dict] = []   # name, library, subfamily, family, active, meta
        self.seqs: list[str] = []
        self.codes: list[np.ndarray] = []

        meta = {
            "l1_intact": {r["id"]: r for r in _read_tsv(lib_dir / "l1_intact.tsv")},
            "alu_y_intact": {r["id"]: r for r in _read_tsv(lib_dir / "alu_y_intact.tsv")},
            "sva_intact": {r["id"]: r for r in _read_tsv(lib_dir / "sva_intact.tsv")},
        }
        self.active = {r["id"]: r for r in _read_tsv(lib_dir / "active.tsv")}
        self.landmarks: dict[str, list[dict]] = {}
        for r in _read_tsv(lib_dir / "consensus_landmarks.tsv"):
            self.landmarks.setdefault(r["consensus"], []).append(
                {"name": r["feature"], "start": int(r["start"]) - 1, "end": int(r["end"]),
                 "note": r.get("note", "")})

        for lib in LIBRARIES:
            path = lib_dir / f"{lib}.fa"
            if not path.exists():
                continue
            for name, desc, seq in read_fasta(path):
                seq = seq.upper()
                m = meta.get(lib, {}).get(name, {})
                if lib == "l1_intact":
                    sub = m.get("subfamily_call") or m.get("subfamily") or desc.split()[0]
                    ta = m.get("ta_status")
                    if sub == "L1HS" and ta and ta not in (".", "nonTa"):
                        sub = f"L1HS ({ta})"
                elif lib in ("alu_y_intact", "sva_intact"):
                    sub = m.get("subfamily") or (desc.split()[0] if desc else name)
                else:
                    sub = name
                act = self.active.get(name) if lib == "l1_intact" else None
                info = {}
                if act:
                    info = {k: act.get(k) for k in ("tier", "hotness", "n_daughters", "source_id")}
                elif m:
                    info = {k: m[k] for k in ("hs1_chrom", "hs1_start", "hs1_end", "hs1_strand",
                                              "milli_div", "ta_status") if k in m}
                self.entries.append({"library": lib, "name": name, "subfamily": sub,
                                     "family": family_of(sub if lib != "consensus" else name),
                                     "active": bool(act), "info": info})
                self.seqs.append(seq)
                self.codes.append(A.encode(seq))
        self.is_consensus = np.array([e["library"] == "consensus" for e in self.entries])
        self._build_index()

    # ------------------------------------------------------------------ k-mer index
    def _build_index(self) -> None:
        ks, ids = [], []
        for i, c in enumerate(self.codes):
            u = _kmer_codes(c)
            ks.append(u)
            ids.append(np.full(u.size, i, np.int32))
        allk = np.concatenate(ks)
        allid = np.concatenate(ids)
        order = np.argsort(allk, kind="stable")
        self._kid = allid[order]
        counts = np.bincount(allk, minlength=4 ** K)
        self._off = np.zeros(4 ** K + 1, np.int64)
        np.cumsum(counts, out=self._off[1:])

    def _kmer_counts(self, codes: np.ndarray) -> np.ndarray:
        q = _kmer_codes(codes)
        out = np.zeros(len(self.entries), np.int32)
        if q.size == 0:
            return out
        lo = self._off[q]
        hi = self._off[q + 1]
        lens = hi - lo
        tot = int(lens.sum())
        if tot == 0:
            return out
        idx = np.repeat(lo - np.cumsum(np.r_[0, lens[:-1]]), lens) + np.arange(tot)
        np.add.at(out, self._kid[idx], 1)
        return out

    # ------------------------------------------------------------------ alignment
    def _hit(self, i: int, aln: A.Alignment, qlen: int) -> dict:
        e = self.entries[i]
        d = {"library": e["library"], "name": e["name"], "subfamily": e["subfamily"],
             "family": e["family"], "active": e["active"], "info": e["info"],
             "strand": aln.strand, "ref_start": aln.r_start, "ref_end": aln.r_end,
             "ref_len": len(self.seqs[i]), "identity": round(aln.identity, 4),
             "score": aln.score, "q_start": aln.q_start, "q_end": aln.q_end,
             "qcov": round((aln.q_end - aln.q_start) / qlen, 4) if qlen else 0.0,
             "cigar": aln.cigar,
             "alignment": {"q": aln.q_aln, "m": aln.match, "r": aln.r_aln},
             "landmarks": []}
        if e["library"] == "consensus":
            d["landmarks"] = [lm for lm in self.landmarks.get(e["name"], [])
                              if lm["start"] < aln.r_end and lm["end"] > aln.r_start]
        return d

    def _glocal_view(self, d: dict, i: int, seq: str, strand: str) -> dict:
        """Replace the display alignment of hit dict `d` (entry i) by a glocal one: the WHOLE clip
        end-to-end (incl. a trimmed poly-A) against the element, so unmatched clip bases show up as
        mismatches/gaps. The local hit is kept under d['local'] (it drives ranking/confidence)."""
        g = A._best(A._Prepared(seq), self.seqs[i], self.codes[i], True, (strand,), A.DEFAULT_PARAMS)
        if g is None:
            return d
        d["local"] = {k: d[k] for k in ("identity", "score", "q_start", "q_end", "ref_start", "ref_end", "cigar")}
        d.update(identity=round(g.identity, 4), score=g.score, q_start=g.q_start, q_end=g.q_end,
                 ref_start=g.r_start, ref_end=g.r_end, cigar=g.cigar, mode="glocal",
                 alignment={"q": g.q_aln, "m": g.match, "r": g.r_aln})
        if self.entries[i]["library"] == "consensus":
            d["landmarks"] = [lm for lm in self.landmarks.get(self.entries[i]["name"], [])
                              if lm["start"] < g.r_end and lm["end"] > g.r_start]
        return d

    def fit_to(self, library: str, name: str, seq: str, strands=("+", "-"), n_shuffle: int = 200) -> dict | None:
        """Glocal fit of `seq` to one named library entry (e.g. the element the OTHER clip suggests),
        with a composition-preserving shuffle baseline: p_shuffle = fraction of shuffled clips that
        score >= the real one on either strand (small = better than chance)."""
        idx = [i for i, e in enumerate(self.entries) if e["library"] == library and e["name"] == name]
        if not idx or not seq:
            return None
        i, seq = idx[0], seq.upper()
        g = A._best(A._Prepared(seq), self.seqs[i], self.codes[i], True, tuple(strands), A.DEFAULT_PARAMS)
        if g is None:
            return None
        rng = np.random.default_rng(len(seq) * 7919 + sum(map(ord, seq)))
        beat = 0
        for _ in range(n_shuffle):
            sh = "".join(rng.permutation(list(seq)))
            r = A._best(A._Prepared(sh), self.seqs[i], self.codes[i], True, tuple(strands), A.DEFAULT_PARAMS)
            beat += r is not None and r.score >= g.score
        d = self._hit(i, g, len(seq))
        d.update(mode="glocal", mismatches=g.mismatches, gaps=g.gaps, qlen=len(seq),
                 p_shuffle=round(beat / n_shuffle, 3), n_shuffle=n_shuffle)
        return d

    def _align(self, pq, i: int, strands) -> A.Alignment | None:
        return A._best(pq, self.seqs[i], self.codes[i], False, strands, A.DEFAULT_PARAMS)

    def best_fit(self, seq: str, top: int = 5, fast: bool = False,
                 min_score: int = 40, min_aligned: int = 25) -> dict | None:
        """See module docstring. ``top`` = number of alternatives (distinct library+subfamily
        other than the best); ``fast`` aligns only the top few k-mer candidates."""
        if not seq:
            return None
        seq = seq.upper()
        qlen = len(seq)
        pa = polya_status(seq)
        q_off, core = 0, seq
        if pa:
            if pa["end"] == "start":
                q_off, core = pa["length"], seq[pa["length"]:]
            else:
                core = seq[:qlen - pa["length"]]
        frac = max(seq.count("A"), seq.count("T")) / qlen
        if (pa and len(core) < min_aligned) or frac >= 0.8:
            base = "A" if seq.count("A") >= seq.count("T") else "T"
            return {"library": "polyA", "name": f"poly-{base}", "subfamily": None,
                    "family": "polyA", "active": False, "info": {},
                    "strand": "+" if base == "A" else "-", "ref_start": 0, "ref_end": 0,
                    "ref_len": 0, "identity": round(frac, 4), "score": 0, "q_start": 0,
                    "q_end": qlen, "qcov": 1.0, "cigar": "", "alignment": None,
                    "landmarks": [], "consensus": None, "alternatives": [], "polyA": pa or
                    {"base": base, "length": max(seq.count(base), 0), "end": "whole",
                     "frac_seq": round(frac, 3)}}

        pq = A._Prepared(core)
        cf = self._kmer_counts(pq.fwd)
        cr = self._kmer_counts(pq.rev)
        n_cand = 4 if fast else self.n_candidates
        both = np.maximum(cf, cr)
        cand = [int(i) for i in np.argsort(-both, kind="stable")[:n_cand] if both[i] > 0]

        def strands_for(i):
            f, r = cf[i], cr[i]
            if f >= 3 * max(r, 1) or (r == 0 and f > 0):
                return ("+",)
            if r >= 3 * max(f, 1) or (f == 0 and r > 0):
                return ("-",)
            return ("+", "-")

        results: dict[int, A.Alignment] = {}
        for i in cand:
            aln = self._align(pq, i, strands_for(i))
            if aln is not None:
                results[i] = aln
        cons_idx = np.flatnonzero(self.is_consensus)
        if fast:
            cc = [int(i) for i in cons_idx if both[i] > 0]
            cc = sorted(cc, key=lambda i: -both[i])[:1]
        else:
            cc = [int(i) for i in cons_idx]
        for i in cc:
            if i not in results:
                aln = self._align(pq, i, strands_for(i) if both[i] > 0 else ("+", "-"))
                if aln is not None:
                    results[i] = aln
        if not cand and not fast:
            # nothing shares an 11-mer: try the small Dfam set too (divergent / short clips)
            for i, e in enumerate(self.entries):
                if e["library"] == "dfam_young":
                    aln = self._align(pq, i, ("+", "-"))
                    if aln is not None:
                        results[i] = aln

        def shift(aln):  # query coords back onto the untrimmed clip
            if q_off:
                aln.q_start += q_off
                aln.q_end += q_off
            aln.qlen = qlen
            return aln

        # short clips (< min_aligned, e.g. a 23 bp Alu end) can never reach the long-clip floors;
        # accept them only as a near-exact end-to-end match (>= 15 bp, >= 95 % identity, >= 90 %
        # of the clip) and flag them: such a k-mer sits in thousands of copies (family-level only)
        short = len(core) < min_aligned

        def keep(a):
            n = a.q_end - a.q_start
            if short:
                return n >= max(15, 0.9 * len(core)) and a.identity >= 0.95
            # random 100-200 bp sequences reach score ~40 at ~80 % identity over ~1/3 of the
            # query against the k-mer candidates; demand high identity, or a long divergent
            # hit (old elements, e.g. L1PB at ~76 % over most of the clip)
            if a.score < min_score or n < min_aligned:
                return False
            return a.identity >= 0.85 or (a.score >= 60 and n >= 0.6 * len(core))

        good = [(i, shift(a)) for i, a in results.items() if keep(a)]
        if not good:
            if pa:
                return {"library": "polyA", "name": f"poly-{pa['base']}", "subfamily": None,
                        "family": "polyA", "active": False, "info": {},
                        "strand": "+" if pa["base"] == "A" else "-", "ref_start": 0,
                        "ref_end": 0, "ref_len": 0, "identity": 0.0, "score": 0,
                        "q_start": 0, "q_end": qlen, "qcov": round(pa["length"] / qlen, 4),
                        "cigar": "", "alignment": None, "landmarks": [], "consensus": None,
                        "alternatives": [], "polyA": pa}
            return None
        # rank: score, then identity, then prefer consensus on ties (stable, documented)
        good.sort(key=lambda t: (-t[1].score, -t[1].identity, not self.is_consensus[t[0]], t[0]))
        bi, ba = good[0]
        out = self._glocal_view(self._hit(bi, ba, qlen), bi, seq, ba.strand)
        out["confident"] = bool(ba.identity >= 0.85 and out["qcov"] >= 0.5 and not short)
        out["short_clip"] = short
        out["qlen"] = qlen
        # distinct subfamilies sharing the best score: > 1 = the clip cannot tell them apart
        out["n_tied_subfamilies"] = len({self.entries[i]["subfamily"] for i, a in good
                                         if a.score == ba.score})
        cons = [(i, a) for i, a in good if self.is_consensus[i]]
        if cons:
            ci, ca = cons[0]
            out["consensus"] = self._glocal_view(self._hit(ci, ca, qlen), ci, seq, ca.strand)
        else:
            out["consensus"] = None
        alts, seen = [], {(self.entries[bi]["library"], self.entries[bi]["subfamily"])}
        for i, a in good[1:]:
            key = (self.entries[i]["library"], self.entries[i]["subfamily"])
            if key in seen:
                continue
            seen.add(key)
            e = self.entries[i]
            alts.append({"library": e["library"], "name": e["name"], "subfamily": e["subfamily"],
                         "identity": round(a.identity, 4), "score": a.score, "strand": a.strand,
                         "qcov": round((a.q_end - a.q_start) / qlen, 4),
                         "ref_start": a.r_start, "ref_end": a.r_end})
            if len(alts) >= top:
                break
        out["alternatives"] = alts
        out["polyA"] = pa
        return out


_LIB: RteLibrary | None = None
_LOCK = threading.Lock()


def get_library(lib_dir: Path | str | None = None) -> RteLibrary:
    """Process-wide lazily loaded library (thread-safe)."""
    global _LIB
    if _LIB is None:
        with _LOCK:
            if _LIB is None:
                _LIB = RteLibrary(lib_dir or DEFAULT.rte_library)
    return _LIB
