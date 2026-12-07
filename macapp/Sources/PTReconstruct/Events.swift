// reconstruct._events: inversion / duplication / deletion / truncation / 3' end / poly-A / transduction /
// filler / conflict / unresolved events from the final segments.
import Foundation
import PTModels

func events(_ segs: [ReconSegment], entName: String?, entLen: Int, strand: String?, kind: String, gap: Int?,
            contigs: ReconContigs, ltr: ReconLtr? = nil) -> [ReconEvent] {
    var ev: [ReconEvent] = []
    // the LTR overlay first: for a provirus it is the identity of the insert, and the `no_element`
    // event below (no TPRT element) is then only the absence of a retrotransposon
    if let l = ltr {
        let orient = l.strand.map { " \($0) strand" } ?? ""
        ev.append(ReconEvent(type: "ltr",
                             text: "\(l.label): \(l.name) \(l.aligned) bp of \(l.len) aligned (\(pct0(l.identity)))\(orient)",
                             len: l.aligned))
    }
    for s2 in segs where s2.type == "element" && (s2.secondary ?? false) {
        ev.append(ReconEvent(type: "second_element",
                             text: "second element: \(s2.element!) \(s2.consStart! + 1)-\(s2.consEnd!) (\(s2.strand!), \(pct0(s2.identity!))) at model \(s2.start)-\(s2.end)",
                             pos: s2.start, len: s2.end - s2.start))
    }
    let el = segs.filter { $0.type == "element" && !($0.secondary ?? false) }
    if entName == nil {
        ev.append(ReconEvent(type: "no_element", text: "no L1HS/L1PA2/L1PA3/AluY/SVA segment in the reconstructed insert"))
    }
    let g = abs(gap ?? 0)
    if kind == "TSD" {
        ev.append(ReconEvent(type: "tsd", text: "target-site duplication \(g) bp"))
    } else if kind == "DELETION" {
        ev.append(ReconEvent(type: "deletion_site", text: "target-site deletion \(g) bp"))
    }
    if el.isEmpty { return ev }
    let name = entName!
    let gaps = segs.filter { $0.type == "gap" }
    func gapNote(_ a: ReconSegment, _ b: ReconSegment) -> String {
        gaps.contains { a.end <= $0.start && $0.end <= b.start }
            ? " — across the unresolved middle (the two contigs never met), so not proven by a read" : ""
    }
    for (a, b) in zip(el, el.dropFirst()) {
        let pos = a.end
        let acs = a.consStart!, ace = a.consEnd!, bcs = b.consStart!, bce = b.consEnd!
        if a.strand != b.strand {
            let ov = min(ace, bce) - max(acs, bcs)
            let arms = "\(a.element!) \(acs + 1)-\(ace) (\(a.strand!)) | \(bcs + 1)-\(bce) (\(b.strand!))"
            let extra = ov > 0 ? "; arms overlap by \(ov) bp (inverted duplication)"
                               : "; \(-ov) bp of consensus between the arms not present"
            ev.append(ReconEvent(type: "inversion", text: "inversion junction at model \(pos): \(arms)\(extra)\(gapNote(a, b))",
                                 pos: pos, cons: [min(acs, bcs), max(ace, bce)]))
            continue
        }
        let delta = a.strand == "+" ? bcs - ace : acs - bce
        if delta > 15 {
            let (lo, hi) = a.strand == "+" ? (ace, bcs) : (bce, acs)
            ev.append(ReconEvent(type: "deletion",
                                 text: "internal deletion: \(a.element!) \(lo + 1)-\(hi) (\(delta) bp) missing at model \(pos)" + gapNote(a, b),
                                 pos: pos, len: delta, cons: [lo, hi]))
        } else if delta < -15 {
            let lo = max(acs, bcs), hi = min(ace, bce)
            let ov = max(0, hi - lo)
            let ends = a.strand == "+" ? (ace, bcs + 1) : (acs + 1, bce)
            var txt = "rearrangement: \(a.element!) jumps back \(-delta) bp at model \(pos) (… \(ends.0) → \(ends.1) …, \(a.strand!) strand)"
            if ov != 0 { txt += "; \(lo + 1)-\(hi) (\(ov) bp) present twice (tandem duplication)" }
            ev.append(ReconEvent(type: ov != 0 ? "duplication" : "rearrangement", text: txt + gapNote(a, b), pos: pos,
                                 len: ov != 0 ? ov : -delta,
                                 cons: ov != 0 ? [lo, hi] : [min(ends.0, ends.1) - 1, max(ends.0, ends.1)]))
        }
    }
    // duplications between non-adjacent segments
    for i in 0..<el.count {
        let a = el[i]
        for b in el.dropFirst(i + 2) {
            let ov = min(a.consEnd!, b.consEnd!) - max(a.consStart!, b.consStart!)
            if ov > 20 {
                let lo = max(a.consStart!, b.consStart!), hi = min(a.consEnd!, b.consEnd!)
                ev.append(ReconEvent(type: "duplication",
                                     text: "duplication: consensus \(lo + 1)-\(hi) (\(ov) bp) occurs in two segments (\(a.strand!)/\(b.strand!))",
                                     pos: b.start, len: ov, cons: [lo, hi]))
            }
        }
    }
    // truncation / 3' end (main strand segments)
    let msm = el.filter { $0.strand == strand }
    let ms = msm.isEmpty ? el : msm
    let lo = el.map { $0.consStart! }.min()!
    let hi = ms.map { $0.consEnd! }.max()!
    var minSeg = el[0]
    for s in el.dropFirst() where s.consStart! < minSeg.consStart! { minSeg = s }
    let fiveKnown = minSeg.observed ?? false
    if lo > 0 {
        var txt = "5′ end at \(name) position \(lo + 1) of \(entLen) (\(lo) bp 5′ truncated)"
        if !fiveKnown { txt += " — the 5′ junction is not covered by an observed contig, so this is a lower bound" }
        ev.append(ReconEvent(type: "truncation5", text: txt, len: lo, cons: [0, lo], observed: fiveKnown))
    } else {
        ev.append(ReconEvent(type: "full5", text: "reaches the \(name) 5′ end (full-length 5′)"))
    }
    ev.append(ReconEvent(type: "end3", text: "element 3′ end at \(hi) of \(entLen)" +
                         (entLen - hi <= 10 ? "" : " (\(entLen - hi) bp of the 3′ end missing)"), cons: [hi, entLen]))
    // poly-A / transduction on the 3' side
    let pa = segs.filter { $0.type == "polyA" }
    for p in pa {
        ev.append(ReconEvent(type: "polyA", text: p.label! + " at model \(p.start)-\(p.end)", pos: p.start, len: p.end - p.start))
    }
    let three = segs.filter { $0.type == "unmatched" || $0.type == "genomic" || $0.type == "local" }
    if let strand {
        let last = strand == "+" ? el.map(\.end).max()! : el.map(\.start).min()!
        for u in three {
            let beyond = strand == "+" ? u.start >= last : u.end <= last
            let betweenPa = pa.contains { abs($0.end - u.start) <= 3 || abs(u.end - $0.start) <= 3 }
            if beyond && (betweenPa || u.type != "unmatched") {
                var whereTxt = ""
                if let gm = u.genomeMap, let gc = gm.contig {
                    whereTxt = " — maps \(gm.status) to \(gc):\(comma(gm.start!))-\(comma(gm.end!)) (\(gm.strand!))"
                } else if let h = u.hs1 {
                    whereTxt = " — matches hs1 \(h.contig):\(comma(h.start))-\(comma(h.end)), \(signedComma(u.dist!)) bp from the site"
                }
                ev.append(ReconEvent(type: "transduction",
                                     text: "3′ non-element sequence \(u.end - u.start) bp after the element 3′ end (3′ transduction candidate)\(whereTxt)",
                                     pos: u.start, len: u.end - u.start))
            } else {
                let k = ["unmatched": "unexplained", "genomic": "genome-derived", "local": "site-derived"][u.type]!
                ev.append(ReconEvent(type: "filler", text: "\(k) sequence \(u.end - u.start) bp at model \(u.start)-\(u.end)",
                                     pos: u.start, len: u.end - u.start))
            }
        }
    }
    if let c = contigs.conflict, !c.isEmpty { ev.append(ReconEvent(type: "conflict", text: c)) }
    if !contigs.merged {
        ev.append(ReconEvent(type: "unresolved", text: "R and L contigs do not overlap: the middle of the insert is inferred from the consensus (or unknown) — see the hatched region"))
    }
    return ev
}
