"""Build the LOCUS JSON (SPEC.md) from Dataset (discovery orientation) + Genome + align/rte.

Orientation
-----------
* The two breakpoints are lifted to hs1 BASE-wise: the downstream flank's first base
  (discovery ``start``) and the upstream flank's last base (discovery ``end-1``).
  On a ``+`` chain: hs1 ``start = lift(start)``, ``end = lift(end-1)+1``.
  On a ``-`` chain the flanks swap ends: hs1 ``start = lift(end-1)``, ``end = lift(start)+1``.
  Either way hs1 ``end - start`` keeps the sign/size of the discovery gap
  (TSD = hs1[start:end), deletion = hs1[end:start)).
* Every sequence from the discovery genome (clips, records, reads, mates) is reverse-complemented
  when ``lift.strand == "-"`` so it is hs1-site-forward.
* Side labels are by hs1 GENOMIC POSITION, after that flip: ``R`` = upstream-flank junction
  (hs1 flank ends at hs1 ``end``, insert follows), ``L`` = downstream-flank junction (insert,
  then hs1 flank from hs1 ``start``). On a ``-`` chain the discovery ``:L`` record therefore
  becomes hs1 side ``R`` and vice versa; ``discovery_side`` keeps the original label.
* The insertionsonly.bam / <P>.bam hits are already on hs1. ``genome_hit.strand`` is the strand of
  the hs1-site-forward clip: the BAM strand, flipped for insertionsonly ``:L`` hits (their query is
  the reverse complement of the clip, see data._bam_hits) and flipped again on a ``-`` chain.
"""
from __future__ import annotations

import os
import time
from concurrent.futures import ThreadPoolExecutor

from . import config, gmap

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
LABELS = {"R": "5' junction (upstream flank, reads into insert)",
          "L": "3' junction (insert, then downstream flank)"}
MAX_MATES = 200          # total mates (discordant + clip) mapped/RTE-fitted per locus
JUNCTION_BP = 40
PREFILTER_K = 12          # mates must share >= PREFILTER_MIN k-mers with a window before SW runs
PREFILTER_MIN = 2


def _kmer_set(seq, k=PREFILTER_K):
    s = seq.upper()
    out = {s[i:i + k] for i in range(len(s) - k + 1)}
    r = revcomp(s)
    out.update(r[i:i + k] for i in range(len(r) - k + 1))
    out = {x for x in out if "N" not in x}
    return out


def _shares(seq, kset, k=PREFILTER_K, need=PREFILTER_MIN, step=3):
    n = 0
    for i in range(0, len(seq) - k + 1, step):
        if seq[i:i + k] in kset:
            n += 1
            if n >= need:
                return True
    return False


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1] if s else s


def _flip(strand):
    return {"+": "-", "-": "+"}.get(strand, strand)


def _site_strand(hit, minus):
    """BAM strand -> strand of the hs1-site-forward clip. insertionsonly ``:L`` queries are the
    reverse complement of the clip (see data._bam_hits) -> flip; a ``-`` chain flips again."""
    s = hit["strand"]
    if hit.get("query_is_rc_of_clip"):
        s = _flip(s)
    return _flip(s) if minus else s


def _multi(as_, xs):
    if xs is None:
        return "unique"
    if as_ is not None and xs >= as_:
        return "multi (XS==AS)"
    return "multi (XS<AS)"


# --------------------------------------------------------------------------- lift

def _lift_base(genome, contig, pos, assembly, nudge=50):
    """Lift one base; if unliftable try +-1..nudge and shift back. -> (dict|None, offset)."""
    r = genome.lift(contig, pos, assembly)
    if r:
        return r, 0
    for d in range(1, nudge + 1):
        for sgn in (1, -1):
            r = genome.lift(contig, pos + sgn * d, assembly)
            if r:
                back = -sgn * d if r["strand"] == "+" else sgn * d
                return dict(r, pos=r["pos"] + back), sgn * d
    return None, 0


def lift_locus(genome, d: dict, assembly: str) -> dict:
    """discovery locus -> {"ok","contig","start","end","strand","note","site"} (hs1, half-open)."""
    out = {"ok": False, "contig": None, "start": None, "end": None, "strand": None, "note": "", "site": None}
    notes = []
    tok = d.get("token_on")
    a = b = None   # a: base `start` (downstream flank first base), b: base `end-1` (upstream flank last)
    if tok != "start":
        a, off = _lift_base(genome, d["contig"], d["start"], assembly)
        if a is None:
            notes.append(f"start {d['contig']}:{d['start']} not liftable")
        elif off:
            notes.append(f"start lifted via {off:+d} bp nudge")
    if tok != "end":
        b, off = _lift_base(genome, d["contig"], d["end"] - 1, assembly)
        if b is None:
            notes.append(f"end {d['contig']}:{d['end']} not liftable")
        elif off:
            notes.append(f"end lifted via {off:+d} bp nudge")
    if a is None and b is None:
        out["note"] = "; ".join(notes) or "not liftable"
        return out
    ref = a or b
    strand = ref["strand"]
    out.update(contig=ref["contig"], strand=strand)
    plus = strand == "+"
    s_from_a = (a["pos"] if plus else a["pos"] + 1) if a else None   # hs1 coordinate of discovery start bp
    e_from_b = (b["pos"] + 1 if plus else b["pos"]) if b else None   # hs1 coordinate of discovery end bp
    if plus:
        hs, he = s_from_a, e_from_b
    else:
        hs, he = e_from_b, s_from_a
    if a and b and (a["contig"] != b["contig"] or a["strand"] != b["strand"]):
        notes.append("breakpoints lift to different contigs/strands")
        he = hs = s_from_a
        out.update(start=hs, end=he, site=hs, note="; ".join(notes))
        return out
    if hs is None:
        hs = he
    if he is None:
        he = hs
    out.update(start=hs, end=he)
    out["site"] = s_from_a if s_from_a is not None else e_from_b
    gap = d.get("gap")
    if a and b and gap is not None and abs(he - hs) > abs(gap) + 50:
        notes.append(f"lifted breakpoints {abs(he - hs)} bp apart (expected ~{abs(gap)})")
        out["note"] = "; ".join(notes)
        return out
    out["ok"] = not (tok is None and (a is None or b is None))
    out["note"] = "; ".join(notes)
    return out


# --------------------------------------------------------------------------- builder

class LocusBuilder:
    def __init__(self, dataset, genome, align_mod, rte_lib, cfg=config.DEFAULT):
        self.ds, self.g, self.A, self.rte, self.cfg = dataset, genome, align_mod, rte_lib, cfg

    # ---- small helpers
    def _fetch(self, contig, start, end):
        try:
            L = self.g.contig_length(contig)
        except KeyError:
            return None, start, end
        s, e = max(0, start), min(L, end)
        return self.g.fetch(contig, s, e), s, e

    def _annot(self, contig, s, e, tx=True):
        out = {"rmsk": self.g.rmsk(contig, s, e)}
        if tx:
            out["transcripts"] = self.g.transcripts(contig, s, e)
        return out

    def _fit(self, h):
        return {"q": h["q_aln"], "m": h["match"], "r": h["r_aln"], "r_start": h["start"], "r_end": h["end"],
                "strand": h["strand"], "identity": h["identity"], "score": h["score"],
                "second_best_score": h.get("second_best_score"), "cigar": h["cigar"],
                "q_start": h["q_start"], "q_end": h["q_end"], "qlen": h["qlen"]}

    def _glocal_fit(self, qseq, wseq, ws, h):
        """Display alignment for a window hit: the WHOLE clip end-to-end (glocal) against the hit
        region (+/- qlen+20 bp) on the hit's strand, so unmatched clip bases are visible. `score` and
        `second_best_score` stay local (placement / uniqueness); identity is over the whole clip."""
        fit = self._fit(h)
        pad = len(qseq) + 20
        a0, a1 = max(0, h["start"] - ws - pad), min(len(wseq), h["end"] - ws + pad)
        g = self.A.sw_align(qseq, wseq[a0:a1], mode="glocal", strand=h["strand"])
        if g is None:
            return fit
        fit["local"] = {k: fit[k] for k in ("identity", "q_start", "q_end", "r_start", "r_end", "cigar")}
        fit.update(q=g.q_aln, m=g.match, r=g.r_aln, r_start=ws + a0 + g.r_start, r_end=ws + a0 + g.r_end,
                   identity=g.identity, cigar=g.cigar, q_start=g.q_start, q_end=g.q_end, qlen=g.qlen,
                   glocal_score=g.score, mismatches=g.mismatches, gaps=g.gaps, mode="glocal")
        return fit

    @staticmethod
    def _hit_row(h, query, side, sample=None, frag=None):
        return {"query": query, "side": side, "sample": sample, "frag": frag, "start": h["start"], "end": h["end"],
                "strand": h["strand"], "identity": h["identity"], "score": h["score"], "q_start": h["q_start"],
                "q_end": h["q_end"], "qlen": h["qlen"], "second_best_score": h.get("second_best_score")}

    @staticmethod
    def _rte_small(fit):
        if not fit:
            return None
        return {k: fit.get(k) for k in ("library", "name", "subfamily", "family", "strand", "identity", "qcov",
                                        "ref_start", "ref_end", "ref_len")}

    # ---- main
    def build(self, locus_id: str) -> dict:
        t0 = time.time()
        tm = {}
        d = self.ds.get(locus_id)
        tm["data_ms"] = round((time.time() - t0) * 1000)
        lift = lift_locus(self.g, d, self.ds.assembly)
        minus = lift["strand"] == "-"
        # discovery side -> hs1 side
        smap = {"L": "R", "R": "L"} if minus else {"L": "L", "R": "R"}
        fw = revcomp if minus else (lambda s: s)

        out = {
            "id": locus_id, "patient": self.ds.patient,
            "discovery": {"assembly": self.ds.assembly, "contig": d["contig"], "start": d["start"],
                          "end": d["end"], "gap": d["gap"], "kind": d["kind"],
                          "one_sided_token": d["one_sided_token"], "token_on": d["token_on"]},
            "lift": {k: lift[k] for k in ("ok", "contig", "start", "end", "strand", "note")},
            "annotation": d["annotation"],
            "annotated": d["annotated"],
            "review": self.ds.get_review(locus_id) or {"verdict": "", "note": ""},
        }
        j, gt = d["joint"] or {}, d["genotypes"]
        out["genotype"] = {
            "n_carriers": (d["annotation"] or {}).get("joint_n_carriers", j.get("n_carriers")),
            "joint_best": (d["annotation"] or {}).get("joint_best", j.get("best")),
            "carriers": j.get("carriers", []),
            "n_colonies": j.get("n_colonies_data", len(gt) if gt else None),
            "joint": {k: v for k, v in j.items() if k != "carriers"} or None,
            "p_carrier": gt,
        }

        # ---- per hs1 side: clip sequences
        clips_seq = {}
        for ds_side in ("L", "R"):
            ev, rec = d["evidence"].get(ds_side), d["records"].get(ds_side)
            seq, src = "", None
            if ev and ev.get("clip_consensus"):
                ins = "".join(c for c in ev["clip_consensus"] if c.islower())
                if ins:
                    seq, src = ins, "evidence"
            if not seq and rec and rec["insert"]:
                seq, src = rec["insert"], "combined"
            if seq:
                clips_seq[smap[ds_side]] = (fw(seq).upper(), src, ds_side)

        # ---- views
        if lift["contig"] and lift["start"] is not None:
            c, hs, he = lift["contig"], lift["start"], lift["end"]
            centre = (hs + he) // 2
            half = self.cfg.view400 // 2
            seq, vs, ve = self._fetch(c, centre - half, centre + half)
            hl = []
            if d["kind"] == "TSD":
                hl.append({"start": min(hs, he), "end": max(hs, he), "type": "TSD", "label": f"TSD {abs(he - hs)} bp"})
            elif d["kind"] == "DELETION":
                hl.append({"start": min(hs, he), "end": max(hs, he), "type": "DELETION",
                           "label": f"target-site deletion {abs(he - hs)} bp"})
            else:
                hl.append({"start": lift["site"], "end": lift["site"], "type": "BREAKPOINT",
                           "label": "blunt" if d["kind"] == "BLUNT" else f"one-sided ({d['one_sided_token']})"})
            junctions = []
            for side in ("R", "L"):
                if side not in clips_seq:
                    continue
                s = clips_seq[side][0]
                if side == "R":
                    junctions.append({"side": "R", "flank_end": he, "insert_head": s[:JUNCTION_BP]})
                else:
                    junctions.append({"side": "L", "flank_start": hs, "insert_tail": s[-JUNCTION_BP:]})
            out["view400"] = None if seq is None else {
                "contig": c, "start": vs, "end": ve, "seq": seq, "highlights": hl,
                "rmsk": self.g.rmsk(c, vs, ve), "junctions": junctions}
            h40 = self.cfg.view40k // 2
            _, ws, we = self._fetch(c, centre - h40, centre + h40) if seq is not None else (None, None, None)
            out["view40k"] = None if seq is None else {"contig": c, "start": ws, "end": we, "site": lift["site"],
                                                       **self._annot(c, ws, we)}
        else:
            out["view400"] = out["view40k"] = None
        tm["views_ms"] = round((time.time() - t0) * 1000)

        # ---- reads: pairs (discordant / clip mates)
        reads = d["reads"]
        mates = {}
        for r in reads:
            if r["role"] == "MATE":
                mates.setdefault((r["side"], r["sample"], r["frag"]), r)
        pairs = {"DISC": [], "CLIP": []}
        seen = set()
        for r in reads:
            if r["role"] in pairs:
                key = (r["side"], r["sample"], r["frag"])
                m = mates.get(key)
                if m is None or (r["role"], key) in seen:
                    continue
                seen.add((r["role"], key))
                pairs[r["role"]].append((r, m))
        n_total = {k: len(v) for k, v in pairs.items()}
        # cap: spread over samples (round robin) so a single colony does not eat the budget
        budget = {"DISC": min(n_total["DISC"], MAX_MATES // 2), "CLIP": min(n_total["CLIP"], MAX_MATES // 2)}
        spare = MAX_MATES - budget["DISC"] - budget["CLIP"]
        for k in ("DISC", "CLIP"):
            extra = min(spare, n_total[k] - budget[k])
            budget[k] += extra
            spare -= extra
        for k in pairs:
            pairs[k] = _round_robin(pairs[k], budget[k])

        # ---- clips: genome hit, window, fits
        clips = []
        windows = {}
        kmers = {}
        for side in ("R", "L"):
            if side not in clips_seq and not d["farm_hits"].get({v: k for k, v in smap.items()}[side]):
                continue
            ds_side = {v: k for k, v in smap.items()}[side]
            seq, src, _ = clips_seq.get(side, ("", None, ds_side))
            ev = d["evidence"].get(ds_side) or {}
            fh = d["farm_hits"].get(ds_side)
            full = d["full_hits"].get(ds_side)
            clip = {"side": side, "discovery_side": ds_side, "label": LABELS[side], "seq": seq, "len": len(seq),
                    "source": src, "n_reads": ev.get("n_reads"), "n_fragments": ev.get("n_fragments"),
                    "n_independent": ev.get("n_independent"), "n_samples": ev.get("n_samples"),
                    "polya_len": ev.get("polya_len_median"), "genome_hit": None, "full_hit": None,
                    "window": None, "fit": None, "rte": None}
            if fh:
                clip["genome_hit"] = {"contig": fh["contig"], "start": fh["pos"], "end": fh["end"],
                                      "strand": _site_strand(fh, minus), "mapq": fh["mapq"],
                                      "as": fh["as"], "xs": fh["xs"], "multi": _multi(fh["as"], fh["xs"]),
                                      "cigar": fh["cigar"], "qlen": fh.get("qlen"), "source": "insertionsonly.bam"}
            if full:
                clip["full_hit"] = {"contig": full["contig"], "start": full["pos"], "end": full["end"],
                                    "strand": _site_strand(full, minus),
                                    "mapq": full["mapq"], "as": full["as"], "xs": full["xs"],
                                    "cigar": full["cigar"], "source": f"{self.ds.patient}.bam"}
            if fh:
                ctr = (fh["pos"] + fh["end"]) // 2
                half = self.cfg.clip_window // 2
                wseq, ws, we = self._fetch(fh["contig"], ctr - half, ctr + half)
                if wseq:
                    win = {"contig": fh["contig"], "start": ws, "end": we, "centre": ctr,
                           **self._annot(fh["contig"], ws, we), "hits": [],
                           "site_in_window": bool(lift["contig"] == fh["contig"] and lift["site"] is not None
                                                  and ws <= lift["site"] < we)}
                    windows[side] = (wseq, ws, win)
                    kmers[side] = _kmer_set(wseq)
            if seq:
                clip["rte"] = self.rte.best_fit(seq, top=5)
            clips.append(clip)
        tm["rte_clips_ms"] = round((time.time() - t0) * 1000)

        # map both clips into each window
        for side, (wseq, ws, win) in windows.items():
            for qside, (qseq, _, _) in clips_seq.items():
                hits = self.A.map_to_window(qseq, wseq, ws)
                for i, h in enumerate(hits):
                    win["hits"].append(self._hit_row(h, f"{qside} clip", qside))
                if qside == side and hits:
                    for c in clips:
                        if c["side"] == side:
                            # prefer the window hit that overlaps the bowtie2 hit (window centre)
                            gh = c["genome_hit"]
                            ov = [h for h in hits if h["start"] < gh["end"] and gh["start"] < h["end"]]
                            best = ov[0] if ov else hits[0]
                            c["fit"] = self._glocal_fit(qseq, wseq, ws, best)
                            c["fit"]["second_best_score"] = hits[0].get("second_best_score") \
                                if best is hits[0] else hits[0]["score"]
                            c["fit"]["overlaps_genome_hit"] = bool(ov)
        for c in clips:
            if c["side"] in windows:
                c["window"] = windows[c["side"]][2]
        # a clip without a confident RTE fit of its own (e.g. 14 bp): does it fit the element the
        # OTHER clip suggests? glocal against that same library entry + shuffle baseline
        for c in clips:
            o = next((x for x in clips if x is not c), None)
            orte = (o or {}).get("rte") or {}
            if not c.get("seq") or (c.get("rte") or {}).get("confident") or orte.get("library") in (None, "polyA"):
                continue
            pf = self.rte.fit_to(orte["library"], orte["name"], c["seq"])
            if pf:
                pf.update(partner_side=o["side"], partner_strand=orte.get("strand"),
                          strand_consistent=pf["strand"] == orte.get("strand"))
                c["rte_partner"] = pf
        tm["clip_windows_ms"] = round((time.time() - t0) * 1000)

        # mates
        def one_mate(pair):
            anchor, mate = pair
            label = "mate (discordant)" if anchor["role"] == "DISC" else "mate (clip)"
            mseq = fw(mate["seq"]).upper()
            row = {"side": smap.get(anchor["side"], anchor["side"]), "discovery_side": anchor["side"],
                   "sample": anchor["sample"], "frag": anchor["frag"], "anchor_seq": fw(anchor["seq"]).upper(),
                   "anchor_r12": anchor["r12"], "mate_seq": mseq, "mate_len": len(mseq), "window_hits": []}
            raw = []
            for side, (wseq, ws, win) in windows.items():
                if not _shares(mseq, kmers[side]):
                    continue
                hs_ = self.A.map_to_window(mseq, wseq, ws, max_hits=1)
                if hs_:
                    h = hs_[0]
                    raw.append((side, h, label))
                    row["window_hits"].append({"clip_side": side, "start": h["start"], "end": h["end"],
                                               "strand": h["strand"], "identity": h["identity"],
                                               "score": h["score"], "q_start": h["q_start"],
                                               "q_end": h["q_end"], "qlen": h["qlen"]})
            row["mate_rte"] = self._rte_small(self.rte.best_fit(mseq, top=1, fast=True))
            if gmap_on:
                row["anchor_map"] = gmap.map_read(row["anchor_seq"], site)
                row["mate_map"] = gmap.map_read(mseq, site)
            return row, raw

        def mate_rows(kind):
            rows = []
            for row, raw in _pool().map(one_mate, pairs[kind]):   # numba kernels are nogil
                for side, h, label in raw:
                    windows[side][2]["hits"].append(
                        self._hit_row(h, label, row["side"], row["sample"], row["frag"]))
                rows.append(row)
            return rows

        gmap_on = gmap.available()
        site = (lift["contig"], lift["site"]) if lift.get("contig") else None
        out["discordant_pairs"] = mate_rows("DISC")
        out["clip_mates"] = mate_rows("CLIP")
        out["genome_map"] = dict(gmap.status(), unique_mapq=gmap.UNIQUE_MAPQ, site_bp=gmap.SITE_BP,
                                 mate_clusters=gmap.clusters(out["discordant_pairs"]) if gmap_on else [],
                                 clip_mate_clusters=gmap.clusters(out["clip_mates"]) if gmap_on else [])
        out["mates_total"] = {"discordant_pairs": n_total["DISC"], "clip_mates": n_total["CLIP"],
                              "shown_cap": MAX_MATES}
        tm["mates_ms"] = round((time.time() - t0) * 1000)
        out["clips"] = clips
        rs = {}
        for r in reads:
            k = f"{smap.get(r['side'], r['side'])}:{r['role']}"
            rs[k] = rs.get(k, 0) + 1
        out["reads_summary"] = rs
        tm["total_ms"] = round((time.time() - t0) * 1000)
        out["timings"] = tm
        return out


_POOL = None


def _pool():
    global _POOL
    if _POOL is None:
        _POOL = ThreadPoolExecutor(max_workers=min(8, os.cpu_count() or 2), thread_name_prefix="mates")
    return _POOL


def _round_robin(items, n):
    if len(items) <= n:
        return items
    by = {}
    for it in items:
        by.setdefault(it[0]["sample"], []).append(it)
    out, lists = [], list(by.values())
    i = 0
    while len(out) < n:
        progressed = False
        for lst in lists:
            if i < len(lst) and len(out) < n:
                out.append(lst[i])
                progressed = True
        if not progressed:
            break
        i += 1
    return out
