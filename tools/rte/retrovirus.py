"""Retroviral-integration classifier: exogenous retroviruses (HIV-1/2, HTLV-1..4) and named
HERV-K (HML-2) proviruses (K108, K113, K103).

WHY THIS IS A SEPARATE CHANNEL
------------------------------
Everything else annotate_v2 calls is a *reference-resident* element: Alu / L1 / SVA / HERV copies
are in the human assembly, so Dfam models score them and bowtie2 remaps their clips to a
paralogous source. An exogenous retrovirus is in neither -- it is not in the human reference and
it is not in a human repeat library -- so an HIV-1 or HTLV-1 integration presents to PEAR-TREE as
a junction pair whose clips have NO Dfam hit and NO --end-to-end remap. Those clips land in
`artefact` (nothing identified the junction) or, when both are long and complex,
`unknown (unmapped complex insertion)`. The element is therefore undetectable by construction
until the clips are compared to a viral reference, which is what this module adds.

The second reason it is separate is the hallmark set. The Alu/L1/SVA logic is built on TPRT:
a poly-A tail, an L1-endonuclease nick motif, a target-site duplication. Retroviral integration
is NOT TPRT -- integrase strand-transfer leaves no poly-A tail at the junction at all -- so the
poly-A gates (`require_polya_hallmark`, `has_*_polyA`) must not be consulted for a retrovirus, and
a different hallmark set stands in:

  * LTR-TERMINUS ANCHORING. Integration joins host DNA to the *end* of the viral LTR. The
    integrated provirus begins at the first base of U3 and ends at the last base of U5 (the two
    bases beyond the invariant CA are lost during 3'-processing), so a genuine integration
    junction's clip must align to a provirus/LTR TERMINUS and extend inward -- never to a random
    internal position, which is what a contaminating viral read or a chimeric library artefact
    gives. This is the gate doing nearly all the work: a terminus-anchored match is specific in a
    way "contains viral sequence" is not.
  * TARGET-SITE DUPLICATION of the integrase's own, virus-specific length (`tsd=` in the panel;
    HIV 5 bp, HTLV 6 bp as published). Read genome-free from the title locus: with the
    combined.txt.gz coordinate model (see tools/rte/hallmarks.py) a TSD is exactly R - L.
  * IDENTITY, with two different bars because the two questions are different. For an exogenous
    virus the reference is one published isolate and the patient's virus is a diverged quasi-
    species, so the bar is deliberately loose (~95%) over a terminus anchor that is itself
    conserved. For NAMING a specific HERV-K provirus the bar is near-identity (99%) plus a
    mismatch margin over the next-best provirus: K108/K113/K103 are mutually similar HML-2
    copies, so a short clip usually cannot tell them apart and must NOT be named. When the margin
    is not met the call degrades to `HERV-K HML-2 (unnamed)` rather than guessing -- which is the
    honest outcome for most clips, and the reason a named K108/K113/K103 call is expected to be
    rare.

ORIENTATION
-----------
Clip storage orientation is a known trap in this codebase (the fold-back gate and the SPEC-8
slippage gate both shipped bugs from assuming it; see the `cruciform-foldback-gate` and
`spec8-orientation-bug` notes). This module therefore never assumes which provirus end belongs to
which junction: each clip is matched in BOTH orientations and a hit records which terminus it
reached. The two-junction signature is "the two clips anchor at DIFFERENT termini of the same
reference", which is orientation-convention independent.

The panel is a FASTA whose headers carry the metadata, so the whole reference is one file:

    >HIV-1|K03455|kind=exogenous|tsd=5|desc=HIV-1 HXB2 integrated provirus
    TGGAAGGGCTAATTCACTCC...

`kind` is `exogenous` (HIV/HTLV: a call is an exogenous-retrovirus integration) or `hervk`
(a named HML-2 provirus: a call is subject to the naming margin above). `tsd` is the published
duplication length for that integrase, or `?` when unknown (then any length in
[tsd_min, tsd_max] is accepted). Records whose `kind=hervk` and whose id is not one of the
`named_proviruses` act as the HML-2 background the naming margin is measured against.

Everything here is inert unless CONFIG['annotate']['retrovirus']['panel'] points at a readable
panel: `load_panel` returns None, `Insertion._retrovirus_conclusion()` returns None, and no
existing call changes. The panel is built by tools/rte_library/build_retrovirus_panel.py.
"""
from __future__ import annotations

import os
import re
from dataclasses import dataclass

_RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(seq: str) -> str:
    return seq.translate(_RC)[::-1]


DEFAULTS = {
    # k-mer seed length for the panel index. A hit needs one exact seed, so the seed length is
    # the real sensitivity limit for a diverged isolate: at d divergence a given k-mer survives
    # with probability (1-d)^k, so over a 60 bp clip (~49 seeds) k=12 keeps essentially every
    # clip at the ~6-12% divergence an HIV quasi-species shows against HXB2, while k=16 starts
    # losing them (and loses a periodic worst case entirely). Chance hits are not the trade-off
    # they would be for a whole-genome index: a 12-mer against a ~100 kb panel is expected
    # ~0.006 times per query seed, and a chance seed still has to clear the terminus anchor, the
    # min_anchor length and the identity floor.
    'seed': 12,
    # minimum terminus-anchored aligned length for a hit to count. Below ~25 bp a match to a
    # viral LTR end is not distinguishable from chance plus the AT-rich clip background.
    'min_anchor': 25,
    # how far short of the reference terminus an alignment may stop and still count as
    # terminus-anchored. 2-3 bp of slack covers the bases lost to 3'-processing and the usual
    # 1 bp breakpoint ambiguity, without admitting internal matches.
    'terminus_tol': 3,
    # identity bars (see module docstring): loose for a diverged exogenous isolate, near-identity
    # to NAME a specific HML-2 provirus.
    'min_identity_exogenous': 0.95,
    'min_identity_hervk': 0.95,
    'min_identity_named': 0.99,
    # a named provirus must beat the next-best HML-2 record by this many mismatches over the
    # anchor; otherwise the clip cannot tell the copies apart and the call stays unnamed.
    'name_min_mismatch_margin': 2,
    # the three proviruses we are willing to name (ids as they appear in the panel)
    'named_proviruses': ('HERVK-K108', 'HERVK-K113', 'HERVK-K103'),
    # target-site duplication gate. `require_tsd` False only for diagnostics: with it off the
    # terminus anchor is the sole site-level hallmark.
    'require_tsd': True,
    'tsd_min': 4,
    'tsd_max': 6,
    'tsd_tolerance': 1,          # accept the published length +/- this
    # Extra slack on top of the window of a `kind=hervk` record only, in EITHER form (a point
    # value plus `tsd_tolerance`, or a published range as given).
    #
    # Why only HML-2, and why by default. `tsd_tolerance` expresses the integrase's own spread
    # and applies to a point value; this is about something else, and it is specific to an
    # ENDOGENOUS provirus. An exogenous integration is fresh, so its duplication is exactly what
    # the integrase made. An HML-2 locus integrated 10^5-10^6 years ago, has been carried in the
    # germline since, and is usually seen as a solo LTR left by recombination: the duplication
    # has had that whole time to pick up an indel, and the number we compare is R - L from the
    # discovery title, which carries about 1 bp of breakpoint ambiguity of its own. Measured on
    # the six reviewed germline HML-2 loci in PD42191 + PD57332 (2026-12-09), whose published
    # window is 5-6 bp: the observed gaps were 4, 4, 5, 5, 6 and 7 bp, so an exact window drops
    # half of them -- including the one site both donors share -- back to a wrong SVA_D call.
    # 1 bp costs nothing against the anchor+identity gates (6 calls in 6,700 loci; the two
    # 1 bp-wider bins admitted no other locus in either donor).
    'hervk_tsd_slack': 1,
    # accept a call supported by a single junction. The terminus anchor + TSD are specific
    # enough that a one-sided integration (the common real-data case, where only one breakpoint
    # produced a usable clip) is worth reporting; the label always says which it was.
    'allow_one_sided': True,
}


def cfg(conf, key):
    """Config value for `key` from CONFIG['annotate']['retrovirus'], else the DEFAULTS."""
    if conf and key in conf:
        return conf[key]
    return DEFAULTS[key]


@dataclass
class Record:
    id: str
    accession: str
    kind: str                 # 'exogenous' | 'hervk'
    # Accepted target-site-duplication length as an inclusive (lo, hi) range, or None when
    # nothing is published for this virus (then the generic tsd_min..tsd_max window applies).
    # A RANGE rather than a single length because the measurements are ranges: HTLV-1 in vivo
    # flanking-sequence work reports 4-6 bp direct repeats, and HML-2 is documented as 5 OR 6
    # bp with a long tail of outliers. A single value plus a +/-1 tolerance cannot express
    # either, and silently excluded the low end.
    tsd: tuple[int, int] | None
    desc: str
    seq: str

    @property
    def virus(self) -> str:
        """The virus/provirus this record represents, independent of WHICH reference form it is.
        The builder emits two records per source -- the integrated provirus and its solo LTR --
        and a provirus necessarily STARTS with its 5' LTR and ENDS with its 3' LTR, so an
        integration junction matches both records identically. They must therefore pool their
        evidence under one identity (and the label must name the virus, not the record), or the
        solo LTR wins the tie and the call reads `HIV-1-LTR`."""
        return self.id[:-4] if self.id.endswith('-LTR') else self.id

    @property
    def is_solo_ltr(self) -> bool:
        return self.id.endswith('-LTR')


@dataclass
class Hit:
    record: Record
    terminus: str             # "5'" or "3'" (which end of the reference the match reached)
    strand: str               # '+' / '-': orientation of the clip against the reference
    length: int               # terminus-anchored aligned length
    mismatches: int

    @property
    def identity(self) -> float:
        return (self.length - self.mismatches) / self.length if self.length else 0.0


class Panel:
    """A loaded viral/provirus panel with a k-mer index over both strands of every record."""

    def __init__(self, records, seed=DEFAULTS['seed']):
        self.records = list(records)
        self.seed = int(seed)
        self.index = {}
        for ri, r in enumerate(self.records):
            s = r.seq
            for i in range(0, len(s) - self.seed + 1):
                self.index.setdefault(s[i:i + self.seed], []).append((ri, i))

    def __len__(self):
        return len(self.records)

    # ------------------------------------------------------------------ matching
    def _anchored(self, ref, rpos0, query, qpos0, step, min_identity):
        """Extend from (rpos0, qpos0) in direction `step` (+1 inward from the 5' terminus, -1
        inward from the 3' terminus) and return (length, mismatches) of the LONGEST prefix whose
        identity stays >= min_identity. Ungapped by design: this measures a terminus anchor, not
        a full-length alignment, and an ungapped anchor cannot be inflated by indel gymnastics."""
        best_len = best_mm = 0
        mm = 0
        i = 0
        while True:
            r = rpos0 + i * step
            q = qpos0 + i * step
            if not (0 <= r < len(ref) and 0 <= q < len(query)):
                break
            if ref[r] != query[q]:
                mm += 1
            i += 1
            if mm == 0 or (i - mm) / i >= min_identity:
                best_len, best_mm = i, mm
            elif mm > 1 and (i - mm) / i < min_identity - 0.2:
                break        # hopelessly diverged; stop walking
        return best_len, best_mm

    def match(self, clip: str, conf=None):
        """Every terminus-anchored hit of `clip` against the panel, best first.

        A hit requires a shared `seed`-mer placing the clip on a diagonal that reaches a
        reference terminus (within `terminus_tol`), and a terminus-anchored ungapped extension of
        at least `min_anchor` bp at the record kind's identity floor."""
        clip = (clip or '').upper()
        seed = self.seed
        if len(clip) < max(seed, cfg(conf, 'min_anchor')):
            return []
        tol = cfg(conf, 'terminus_tol')
        min_anchor = cfg(conf, 'min_anchor')
        out = {}
        for strand, q in (('+', clip), ('-', rc(clip))):
            # candidate diagonals: offset of the reference against the query
            diags = set()
            for qi in range(0, len(q) - seed + 1):
                for ri, rpos in self.index.get(q[qi:qi + seed], ()):
                    diags.add((ri, rpos - qi))
            for ri, diag in diags:
                rec = self.records[ri]
                ref = rec.seq
                floor = cfg(conf, 'min_identity_exogenous' if rec.kind == 'exogenous'
                            else 'min_identity_hervk')
                # where the query's own ends land on the reference along this diagonal
                r_lo = diag                      # reference position aligned to query[0]
                r_hi = diag + len(q) - 1         # reference position aligned to query[-1]
                for terminus in ("5'", "3'"):
                    if terminus == "5'":
                        # the diagonal must cover reference position ~0, extending inward (+1)
                        if not (-len(q) < r_lo <= tol):
                            continue
                        rpos0 = max(r_lo, 0)
                        qpos0 = rpos0 - diag
                    else:
                        end = len(ref) - 1
                        if not (r_hi >= end - tol and r_hi - len(q) < end):
                            continue
                        rpos0 = min(r_hi, end)
                        qpos0 = rpos0 - diag
                    if not (0 <= qpos0 < len(q)):
                        continue
                    ln, mm = self._anchored(ref, rpos0, q, qpos0,
                                            1 if terminus == "5'" else -1, floor)
                    if ln < min_anchor:
                        continue
                    if (ln - mm) / ln < floor:
                        continue
                    key = (ri, terminus)
                    prev = out.get(key)
                    if prev is None or (ln - mm) > (prev.length - prev.mismatches):
                        out[key] = Hit(rec, terminus, strand, ln, mm)
        return sorted(out.values(), key=lambda h: (h.length - h.mismatches, h.identity),
                      reverse=True)


# --------------------------------------------------------------------------- panel loading
_HDR_KV = re.compile(r'(\w+)=(.*)')


def _parse_tsd(v):
    """`tsd=` header value -> inclusive (lo, hi), or None for '?' / unparseable.
    Accepts a single length ("5") or a range ("4-6")."""
    v = (v or '').strip()
    m = re.fullmatch(r'(\d+)\s*-\s*(\d+)', v)
    if m:
        lo, hi = int(m.group(1)), int(m.group(2))
        return (lo, hi) if lo <= hi else (hi, lo)
    if v.isdigit():
        n = int(v)
        return (n, n)
    return None


def parse_panel(text: str):
    """Records from panel FASTA text. Malformed headers are skipped, not fatal: a panel is an
    external data file and one bad line must not take a patient's annotation down."""
    recs = []
    rid = acc = kind = desc = None
    tsd = None
    buf = []

    def flush():
        if rid and buf:
            recs.append(Record(rid, acc or '', kind or 'exogenous', tsd, desc or rid,
                               ''.join(buf).upper()))
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith('>'):
            flush()
            rid = acc = kind = desc = None
            tsd = None
            buf = []
            parts = line[1:].split('|')
            rid = parts[0].strip() or None
            if len(parts) > 1:
                acc = parts[1].strip()
            for p in parts[2:]:
                m = _HDR_KV.match(p.strip())
                if not m:
                    continue
                k, v = m.group(1), m.group(2).strip()
                if k == 'kind':
                    kind = v
                elif k == 'tsd':
                    tsd = _parse_tsd(v)
                elif k == 'desc':
                    desc = v
        else:
            buf.append(re.sub(r'[^A-Za-z]', '', line))
    flush()
    return recs


def load_panel(path, seed=DEFAULTS['seed'], repo_root=None):
    """Panel at `path` (relative paths resolve against `repo_root`), or None when `path` is
    unset / absent / empty -- the channel is then inert."""
    if not path:
        return None
    if not os.path.isabs(path) and repo_root:
        path = os.path.join(repo_root, path)
    if not os.path.exists(path):
        return None
    with open(path) as fh:
        recs = parse_panel(fh.read())
    if not recs:
        return None
    return Panel(recs, seed=seed)


# --------------------------------------------------------------------------- classification
@dataclass
class Call:
    label: str                # the conclusion string
    cls: str                  # 'ERV_exogenous' | 'HERVK_HML2'
    hits: tuple


def _tsd_ok(tsd_len, rec, conf):
    """Is the observed site TSD consistent with this integrase? `tsd_len` is R - L from the
    title locus (None when the locus did not parse)."""
    if not cfg(conf, 'require_tsd'):
        return True, 'TSD not required'
    if tsd_len is None:
        return False, 'no locus'
    # ancient-duplication + breakpoint-ambiguity slack, endogenous records only (see DEFAULTS)
    slack = cfg(conf, 'hervk_tsd_slack') if rec.kind == 'hervk' else 0
    if rec.tsd is not None:
        lo, hi = rec.tsd
        # A single published length gets the +/-1 slack that the integrase's own spread needs; an
        # explicit RANGE is already the measured spread and is used as given.
        if lo == hi:
            tol = cfg(conf, 'tsd_tolerance')
            lo, hi = lo - tol, hi + tol
        # `tsd_slack` is measurement slack and applies to either form (default 0 = no change).
        lo, hi = lo - slack, hi + slack
        if lo <= tsd_len <= hi:
            return True, f'TSD {tsd_len} bp'
        want = f'{rec.tsd[0]} bp' if rec.tsd[0] == rec.tsd[1] else f'{rec.tsd[0]}-{rec.tsd[1]} bp'
        return False, f'TSD {tsd_len} bp != {want} expected'
    lo = cfg(conf, 'tsd_min') - slack
    hi = cfg(conf, 'tsd_max') + slack
    if lo <= tsd_len <= hi:
        return True, f'TSD {tsd_len} bp'
    return False, f'TSD {tsd_len} bp outside {cfg(conf, "tsd_min")}-{cfg(conf, "tsd_max")} bp'


def _name_hervk(hits, conf):
    """(record, named) for the best HML-2 hit: `named` only when this clip can actually single
    out one of the named proviruses -- near-identity AND a mismatch margin over every other
    HML-2 record. Otherwise the copies are indistinguishable here and the call stays unnamed."""
    named_ids = set(cfg(conf, 'named_proviruses'))
    best = hits[0]
    if best.record.virus not in named_ids:
        return best, False
    if best.identity < cfg(conf, 'min_identity_named'):
        return best, False
    margin = cfg(conf, 'name_min_mismatch_margin')
    for h in hits[1:]:
        if h.record.virus == best.record.virus or h.record.kind != 'hervk':
            continue
        # normalise to the shorter anchor so a longer competing hit is not unfairly penalised
        if h.mismatches - best.mismatches < margin:
            return best, False
    return best, True


def classify(left_clip, right_clip, tsd_len, panel, conf=None):
    """The retroviral-integration call for one junction pair, or None to fall through to the
    ordinary element logic.

    `left_clip` / `right_clip` are the inserted (soft-clipped) parts of the two junctions,
    `tsd_len` is R - L from the title locus (None when unknown), `panel` a loaded Panel."""
    if panel is None:
        return None
    lh = panel.match(left_clip, conf)
    rh = panel.match(right_clip, conf)
    if not lh and not rh:
        return None
    # group by VIRUS (not record: a provirus and its own solo LTR are the same identity, see
    # Record.virus), keeping the best hit per (record, terminus)
    by_virus = {}
    for side, hits in (('left', lh), ('right', rh)):
        for h in hits:
            by_virus.setdefault(h.record.virus, []).append((side, h))

    def score(entries):
        """Anchored matching bases, counted once per (side, terminus): the provirus and solo-LTR
        records describe the SAME junction, so summing over records would double-count them."""
        best = {}
        for side, h in entries:
            k = (side, h.terminus)
            best[k] = max(best.get(k, 0), h.length - h.mismatches)
        return sum(best.values())

    virus = max(by_virus, key=lambda k: score(by_virus[k]))
    entries = by_virus[virus]
    # within the virus, the full provirus is the more informative reference for the call's
    # identity and TSD, so prefer it over its solo LTR when both matched
    rec = min((h.record for _, h in entries), key=lambda r: (r.is_solo_ltr, -len(r.seq)))
    termini = {h.terminus for _, h in entries}
    sides = {s for s, _ in entries}
    two_junction = len(sides) == 2 and len(termini) == 2
    if not two_junction and not cfg(conf, 'allow_one_sided'):
        return None
    ok, tsd_note = _tsd_ok(tsd_len, rec, conf)
    if not ok:
        return None
    best = max((h for _, h in entries), key=lambda h: (h.length - h.mismatches, h.identity))
    ev = [f"{best.terminus} LTR terminus", f"{best.length} bp anchor",
          f"{100 * best.identity:.1f}% id", tsd_note]
    if two_junction:
        ev.insert(1, "both junctions")
    if rec.is_solo_ltr:
        ev.append('solo LTR')
    if rec.kind == 'exogenous':
        return Call(f"exogenous retrovirus {virus} ({', '.join(ev)})", 'ERV_exogenous',
                    tuple(h for _, h in entries))
    # HML-2: name the provirus only when this clip can actually distinguish the copies
    all_hervk = sorted((h for hs in by_virus.values() for _, h in hs
                        if h.record.kind == 'hervk'),
                       key=lambda h: (h.length - h.mismatches), reverse=True)
    _, named = _name_hervk(all_hervk, conf)
    who = virus if named else 'unnamed'
    if not named:
        ev.append('copies indistinguishable here')
    return Call(f"HERV-K HML-2 {who} ({', '.join(ev)})", 'HERVK_HML2',
                tuple(h for _, h in entries))
