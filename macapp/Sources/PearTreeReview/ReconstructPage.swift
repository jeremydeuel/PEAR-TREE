// Insert reconstruction page (port of reconstruct.js). Everything is drawn along the reconstructed ALLELE,
// hs1-site-forward: upstream flank | insert | downstream flank. Element strand "-" = antisense along hs1 +.
import SwiftUI
import AppKit
import PTBase
import PTModels

private func famOf(_ name: String?) -> String {
    let n = (name ?? "").uppercased()
    return n.hasPrefix("L1") ? "L1" : n.hasPrefix("ALU") ? "Alu" : n.hasPrefix("SVA") ? "SVA" : "other"
}
private let segCol: [String: NSColor] = ["flank": P.repeatColor("simple"), "polyA": NSColor.dyn(0x000000, 0xd7dce2),
                                         "unmatched": P.bad, "genomic": P.repeatColor("ERV"), "local": P.repeatColor("LTR"),
                                         "gap": P.muted, "ltr": P.repeatColor("provirus")]
private func segColor(_ s: ReconSegment) -> NSColor {
    s.type == "element" ? (["L1", "Alu", "SVA"].contains(famOf(s.element)) ? P.repeatColor(famOf(s.element)) : P.repeatColor("other"))
        : segCol[s.type] ?? P.repeatColor("other")
}
private let roleCol: [String: NSColor] = ["CLIP": P.hThis, "DISC": P.hOther, "MATE": P.hMate, "POLYA": P.ok, "SPAN": P.repeatColor("simple")]
private let pairTxt: [String: String] = [
    "ok": "pair consistent with the model (both reads +, span ≤ 1.2 kb)",
    "too_far": "both reads on the model but the fragment would be longer than 1.2 kb",
    "wrong_orientation": "a read of the pair aligns to the model on − : same-strand pair (inversion / fold-back?)",
    "mate_off_model": "mate does not fit the reconstructed allele",
    "anchor_off_model": "anchor read does not fit the model (beyond the 600 bp flank?)",
]

/// Piecewise x scale: each flank gets a fixed share of the width, the insert the rest.
struct XScale {
    let a: Int, b: Int, n: Int, left: CGFloat, pw: CGFloat, wf: CGFloat, ins: CGFloat
    init(_ m: ReconModel, width W: CGFloat, left: CGFloat = 70, right: CGFloat = 12) {
        n = m.len; a = m.insert.first ?? 0; b = m.insert.count > 1 ? m.insert[1] : m.len
        self.left = left; pw = W - left - right
        ins = CGFloat(max(1, b - a))
        wf = min(0.16 * pw, pw * 0.5 * (CGFloat(a) / (CGFloat(a) + ins)) + 40)
    }
    func callAsFunction(_ p: Int) -> CGFloat { x(CGFloat(p)) }
    func x(_ p: CGFloat) -> CGFloat {
        if p <= CGFloat(a) { return left + (a > 0 ? (p / CGFloat(a)) * wf : 0) }
        if p <= CGFloat(b) { return left + wf + ((p - CGFloat(a)) / ins) * (pw - 2 * wf) }
        return left + pw - wf + ((p - CGFloat(b)) / CGFloat(max(1, n - b))) * wf
    }
    var right: CGFloat { left + pw }
}

private func posTxt(_ R: Reconstruction, _ p: Int) -> String {
    guard let m = R.model, m.insert.count == 2 else { return "\(p)" }
    let a = m.insert[0], b = m.insert[1]
    if p < a { return "upstream flank −\(a - p) (hs1 \(F.int((R.lift.end ?? 0) - (a - p))))" }
    if p >= b { return "downstream flank +\(p - b + 1) (hs1 \(F.int((R.lift.start ?? 0) + (p - b))))" }
    return "insert bp \(p - a + 1)"
}

private func segTip(_ R: Reconstruction, _ sg: ReconSegment) -> String {
    let len = sg.end - sg.start
    let wh = "allele \(sg.start)-\(sg.end) (\(len) bp; \(posTxt(R, sg.start)) → \(posTxt(R, sg.end - 1)))"
    switch sg.type {
    case "flank", "polyA", "gap": return "\(sg.label ?? sg.type)\n\(wh)"
    case "element":
        return "\(sg.element ?? "?") \((sg.consStart ?? 0) + 1)-\(sg.consEnd ?? 0) (\(sg.strand == "-" ? "antisense ←" : "sense →"))" +
            (sg.observed == false ? "\nINFERRED from the consensus — not covered by the junction contigs" : "") +
            (sg.secondary == true ? "\nsecond element (best other consensus for a piece the main element does not explain)" : "") +
            "\nidentity \(sg.identity.map { F.pct($0) } ?? "?") · \(sg.mismatches.map(String.init) ?? "?") mismatches · \(sg.gaps.map(String.init) ?? "?") gap columns\n\(wh)"
    case "ltr":
        return "\(sg.label ?? "retroviral LTR")" +
            "\nidentity \(sg.identity.map { F.pct($0) } ?? "?") · \(sg.mismatches.map(String.init) ?? "?") mismatches · \(sg.gaps.map(String.init) ?? "?") gap columns" +
            "\nLTR model, not a TPRT element: no poly-A / TSD hallmark is expected\n\(wh)"
    case "local":
        let h = sg.hs1
        return "matches hs1\(h?.contig ?? "?"):\(F.int(h?.start))-\(F.int(h?.end)) (\(sg.strand ?? "?")), \((sg.dist ?? 0) >= 0 ? "+" : "")\(F.int(sg.dist)) bp from the site, \(F.pct(sg.identity))\n\(wh)"
    case "genomic":
        let g = sg.genomeMap
        return "maps \(g?.status ?? "?") to \(g?.contig ?? "?"):\(F.int(g?.start))-\(F.int(g?.end)) (\(g?.strand ?? "?")) MAPQ \(g?.mapq.map(String.init) ?? "?")\n\(wh)"
    default:
        return "unmatched: no consensus / genome placement\(sg.genomeMap.map { " (genome: \($0.status))" } ?? "")\n\(sg.seq ?? "")\n\(wh)"
    }
}

/// Diagonal hatch fill (consensus-inferred element bases).
private func hatch(_ g: Gfx, _ r: CGRect, _ c: NSColor) {
    g.ctx.saveGState()
    g.ctx.clip(to: r)
    g.ctx.setStrokeColor(c.cgColor); g.ctx.setLineWidth(2.2)
    var x = r.minX - r.height
    while x < r.maxX {
        g.ctx.move(to: CGPoint(x: x, y: r.maxY)); g.ctx.addLine(to: CGPoint(x: x + r.height, y: r.minY))
        x += 6
    }
    g.ctx.strokePath()
    g.ctx.restoreGState()
}

private func rcChevrons(_ g: Gfx, _ x0: CGFloat, _ x1: CGFloat, _ y: CGFloat, _ strand: String?) {
    let step: CGFloat = 14, r: CGFloat = 3.5
    var p = x1 - x0 < step ? (x0 + x1) / 2 : x0 + step / 2
    g.strokePath(.white.alpha(0.9), 1.4) { path in
        while p < x1 - 1.5 {
            if strand == "-" {
                path.move(to: CGPoint(x: p + r / 2, y: y - r)); path.addLine(to: CGPoint(x: p - r / 2, y: y)); path.addLine(to: CGPoint(x: p + r / 2, y: y + r))
            } else {
                path.move(to: CGPoint(x: p - r / 2, y: y - r)); path.addLine(to: CGPoint(x: p + r / 2, y: y)); path.addLine(to: CGPoint(x: p - r / 2, y: y + r))
            }
            p += step
        }
    }
}

private func modelRuler(_ g: Gfx, _ m: ReconModel, _ x: XScale, _ y: CGFloat, height: CGFloat) {
    let a = x.a, b = x.b, ins = b - a
    let f = NSFont.systemFont(ofSize: 9.5)
    g.line(x(a), y - 6, x(a), min(height, y + 160), P.bp.alpha(0.7), 1, dash: [3, 3])
    g.line(x(b), y - 6, x(b), min(height, y + 160), P.bp.alpha(0.7), 1, dash: [3, 3])
    g.text("R junction", x(a) - 3, y, font: f, color: P.muted, anchor: .right)
    g.text("L junction", x(b) + 3, y, font: f, color: P.muted)
    let step = ins > 3000 ? 1000 : ins > 1200 ? 500 : ins > 400 ? 100 : 50
    var t = step
    while t < ins {
        if !(x(a + t) - x(a) < 50 || x(b) - x(a + t) < 30) { g.text(F.int(t), x(a + t), y, font: f, color: P.muted, anchor: .center) }
        t += step
    }
}

// MARK: - structure

final class StructurePainter: Painter {
    let R: Reconstruction
    let m: ReconModel
    let x: XScale
    /// The element model is drawn 3′ (left) -> 5′ (right) when that untangles the ribbons (see `shouldFlip`).
    let flip: Bool
    /// Reference repeats (RepeatMasker + poly-A/T tracts) on the two flanks, in allele coordinates, packed in rows.
    let flankRep: [FlankRepeat]
    let repRows: Int
    static let repY: CGFloat = 48, repH: CGFloat = 11
    /// Height of the flank-repeat strip under the allele (0 when there is nothing to draw).
    var repBand: CGFloat { repRows == 0 ? 0 : CGFloat(repRows) * (Self.repH + 2) + 4 }
    init(_ R: Reconstruction, model m: ReconModel, width W: CGFloat, rmsk: [RmskHit] = []) {
        self.R = R; self.m = m; x = XScale(m, width: W)
        flip = Self.shouldFlip(R, x)
        var fr = Self.flankRepeats(R, m, rmsk)
        let pk = pack(fr, start: { Double($0.a) }, end: { Double($0.b) }, gap: 1, maxRows: 3)
        for i in fr.indices { fr[i].row = pk.rows[i] }
        flankRep = fr
        repRows = fr.isEmpty ? 0 : pk.n
        super.init()
        let yS: CGFloat = 26, hS: CGFloat = 18, hC: CGFloat = 12
        let yC: CGFloat = 118 + repBand
        size = CGSize(width: W, height: (R.element != nil ? 182 : 70) + repBand)
        for f in flankRep {
            let x0 = x(f.a), x1 = max(x(f.b), x0 + 1.5)
            regions.add(CGRect(x: x0, y: Self.repY + CGFloat(f.row) * (Self.repH + 2), width: x1 - x0, height: Self.repH),
                        tip: f.tip)
        }
        if let tsd = Optional(m.tsd), tsd.kind == "TSD", let up = tsd.up, let dn = tsd.down {
            for s in [up, dn] where s.count == 2 {
                regions.add(CGRect(x: x(s[0]), y: yS - 4, width: max(2, x(s[1]) - x(s[0])), height: hS + 8), tip: "TSD \(tsd.len) bp")
            }
        }
        for sg in R.segments ?? [] {
            let x0 = x(sg.start), x1 = max(x(sg.end), x0 + 1.5)
            regions.add(CGRect(x: x0, y: yS, width: x1 - x0, height: hS), tip: segTip(R, sg),
                        copy: sg.seq.map { [("Copy segment sequence", $0)] })
        }
        if let el = R.element {
            let cx = consX(el.len)
            regions.add(CGRect(x: x.left, y: yC, width: x.right - x.left, height: hC),
                        tip: "\(el.name) consensus 1-\(el.len), " + (flip ? "drawn reversed: 3′ left → 5′ right (untangles the ribbons)" : "sense 5′→3′"))
            for lm in el.landmarks where !ElementSchematicPainter.isMinor(lm.name) {
                let x0 = min(cx(lm.start), cx(lm.end)), x1 = max(max(cx(lm.start), cx(lm.end)), x0 + 1)
                regions.add(CGRect(x: x0, y: yC, width: x1 - x0, height: hC), tip: "\(lm.name) \(lm.start + 1)-\(lm.end)")
            }
            for e in R.events ?? [] where e.cons != nil && ["deletion", "duplication", "inversion", "rearrangement"].contains(e.type) {
                let c = e.cons!
                guard c.count == 2 else { continue }
                let x0 = min(cx(c[0]), cx(c[1])), x1 = max(max(cx(c[0]), cx(c[1])), x0 + 2)
                regions.add(CGRect(x: x0, y: yC + hC + 18, width: x1 - x0, height: 5), tip: e.text)
            }
        }
    }

    override func draw(_ g: Gfx, dirty: CGRect) {
        let yS: CGFloat = 26, hS: CGFloat = 18, hC: CGFloat = 12
        let yC: CGFloat = 118 + repBand
        let lab = NSFont.systemFont(ofSize: 10.5)
        modelRuler(g, m, x, 12, height: size.height)
        g.text("allele", 4, yS + 13, font: lab, color: P.muted)
        if m.tsd.kind == "TSD", let up = m.tsd.up, let dn = m.tsd.down {
            for s in [up, dn] where s.count == 2 {
                g.fill(CGRect(x: x(s[0]), y: yS - 4, width: max(2, x(s[1]) - x(s[0])), height: hS + 8), P.tsd.alpha(0.8))
            }
        }
        for sg in R.segments ?? [] {
            let x0 = x(sg.start), x1 = max(x(sg.end), x0 + 1.5)
            let r = CGRect(x: x0, y: yS, width: x1 - x0, height: hS)
            let inferred = sg.type == "element" && sg.observed == false
            if inferred {
                hatch(g, r, segColor(sg)); g.stroke(r, P.muted, 1, dash: [3, 2])
            } else if sg.type == "gap" {
                g.stroke(r, P.fg, 1, dash: [2, 2])
                g.text("?", (x0 + x1) / 2, yS + 13, font: lab, color: P.muted, anchor: .center)
            } else {
                g.fill(r, segColor(sg)); g.stroke(r, P.card, 0.5)
            }
            if sg.type == "element" && x1 - x0 > 14 { rcChevrons(g, x0, x1, yS + hS / 2, sg.strand) }
            if sg.type == "polyA" && x1 - x0 >= 5 { rcChevrons(g, x0, x1, yS + hS / 2, sg.base == "T" ? "-" : "+") }
        }
        drawFlankRepeats(g)
        guard let el = R.element else { return }
        let cx = consX(el.len)
        g.text(el.name, 4, yC + 10, font: lab, color: P.muted)
        if flip { g.text("reversed", 4, yC + 23, font: .systemFont(ofSize: 9.5), color: P.muted) }
        let body = CGRect(x: x.left, y: yC, width: x.right - x.left, height: hC)
        g.fill(body, P.line2); g.stroke(body, P.muted, 0.7)
        g.text(flip ? "3′" : "5′", x.left - 2, yC - 3, font: lab, color: P.muted)
        g.text(flip ? "5′" : "3′", x.right - 10, yC - 3, font: lab, color: P.muted)
        var i = 0
        for lm in el.landmarks where !ElementSchematicPainter.isMinor(lm.name) {
            let x0 = min(cx(lm.start), cx(lm.end)), x1 = max(max(cx(lm.start), cx(lm.end)), x0 + 1)
            let r = CGRect(x: x0, y: yC, width: x1 - x0, height: hC)
            g.fill(r, ElementSchematicPainter.lmColors[i % 4]); g.stroke(r, P.muted, 0.5)
            if x1 - x0 > CGFloat(lm.name.count) * 5.5 + 4 { g.text(lm.name, (x0 + x1) / 2, yC + 9, font: .systemFont(ofSize: 9.5), anchor: .center) }
            i += 1
        }
        let ticks = el.len > 2000 ? 1000 : el.len > 500 ? 250 : 50
        var t = 0
        while t <= el.len {
            g.line(cx(t), yC + hC, cx(t), yC + hC + 4, P.muted)
            g.text(F.int(t), cx(t), yC + hC + 14, font: .systemFont(ofSize: 9.5), color: P.muted, anchor: .center)
            t += ticks
        }
        // ribbons: allele segment -> consensus interval (crossed = opposite orientation to the model as drawn)
        let y0 = yS + hS, y1 = yC
        for sg in R.segments ?? [] where sg.type == "element" && sg.secondary != true {
            guard let cs = sg.consStart, let ce = sg.consEnd else { continue }
            let a0 = x(sg.start), a1 = x(sg.end), c0 = cx(cs), c1 = cx(ce)
            let pts = sg.strand == "-" ? [(a0, y0), (a1, y0), (c0, y1), (c1, y1)] : [(a0, y0), (a1, y0), (c1, y1), (c0, y1)]
            let alpha: CGFloat = sg.observed == false ? 0.12 : sg.strand == "-" ? 0.38 : 0.28
            g.fillPath(segColor(sg).alpha(alpha)) { p in
                p.move(to: CGPoint(x: pts[0].0, y: pts[0].1))
                for q in pts.dropFirst() { p.addLine(to: CGPoint(x: q.0, y: q.1)) }
                p.closeSubpath()
            }
        }
        for e in R.events ?? [] where e.cons != nil && ["deletion", "duplication", "inversion", "rearrangement"].contains(e.type) {
            let c = e.cons!
            guard c.count == 2 else { continue }
            let x0 = min(cx(c[0]), cx(c[1])), x1 = max(max(cx(c[0]), cx(c[1])), x0 + 2)
            let col: NSColor = e.type == "deletion" ? P.bad : e.type == "duplication" ? P.warn : e.type == "inversion" ? P.accent : P.repeatColor("ERV")
            g.fill(CGRect(x: x0, y: yC + hC + 18, width: x1 - x0, height: 5), col.alpha(0.85))
        }
    }
}

/// A reference repeat (RepeatMasker record or poly-A/T tract) clipped to a flank, in allele coordinates.
struct FlankRepeat {
    var a: Int, b: Int, hit: RmskHit, row = 0
    var tip: String {
        let shown = b - a, full = hit.end - hit.start
        if hit.class == "polyA" {
            return "reference \(hit.family) tract \(hit.name), \(full) bp (\(F.num(100 - hit.div))% \(hit.name == "(A)n" ? "A" : "T"))\nhs1 \(F.int(hit.start))-\(F.int(hit.end))"
        }
        return "\(hit.name) [\(hit.class)/\(hit.family)] strand \(F.strand(hit.strand)) · div \(F.num(hit.div))%\n" +
            "hs1 \(F.int(hit.start))-\(F.int(hit.end)) (\(full) bp" + (shown < full ? ", \(shown) bp inside the drawn flank)" : ")") +
            "\nconsensus \(hit.repStart)-\(hit.repEnd), \(hit.repLeft) bp left"
    }
}

extension StructurePainter {
    /// RepeatMasker records + poly-A/T tracts of the flank sequence, mapped onto the allele's two hs1 flanks
    /// (the model is hs1-site-forward: allele p in a flank = hs1 start + (p - flank start)).
    static func flankRepeats(_ R: Reconstruction, _ m: ReconModel, _ rmsk: [RmskHit]) -> [FlankRepeat] {
        var out: [FlankRepeat] = []
        var seen = Set<String>()
        let seq = Array(m.seq)
        for sg in R.segments ?? [] where sg.type == "flank" {
            guard let h = sg.hs1, h.end - h.start == sg.end - sg.start, sg.end <= seq.count else { continue }
            let tracts = ReferenceTracts.polyA(String(seq[sg.start..<sg.end]), offset: h.start)
            for r in rmsk + tracts where r.end > h.start && r.start < h.end {
                guard seen.insert("\(sg.side ?? "")|\(r.id)|\(r.start)|\(r.name)").inserted else { continue }
                out.append(FlankRepeat(a: sg.start + max(r.start, h.start) - h.start,
                                       b: sg.start + min(r.end, h.end) - h.start, hit: r))
            }
        }
        return out.sorted { $0.a < $1.a }
    }

    func drawFlankRepeats(_ g: Gfx) {
        guard !flankRep.isEmpty else { return }
        g.text("repeats", 4, Self.repY + 9, font: .systemFont(ofSize: 9.5), color: P.muted)
        for f in flankRep {
            let x0 = x(f.a), x1 = max(x(f.b), x0 + 1.5)
            let yy = Self.repY + CGFloat(f.row) * (Self.repH + 2)
            let key = Keys.repeatKey(f.hit)
            let rr = CGRect(x: x0, y: yy, width: x1 - x0, height: Self.repH)
            g.ctx.setFillColor(P.repeatColor(key).alpha(0.9).cgColor)
            g.ctx.addPath(CGPath(roundedRect: rr, cornerWidth: 2, cornerHeight: 2, transform: nil)); g.ctx.fillPath()
            let nm = " \(f.hit.name) "
            let nmW = (nm as NSString).size(withAttributes: [.font: NSFont.systemFont(ofSize: 9)]).width
            let ink: NSColor = key == "polyA" ? P.card : .white
            if x1 - x0 > nmW + 16 {
                g.text(nm, (x0 + x1) / 2, yy + 8.5, font: .systemFont(ofSize: 9), color: ink, anchor: .center)
            } else if x1 - x0 >= 8 {
                g.chevronRow(x0 + 1, x1 - 1, yy + Self.repH / 2, 2.5, strand: f.hit.strand == "-" ? "-" : "+", ink.alpha(0.85), every: 8)
            }
        }
    }

}

extension StructurePainter {
    /// Consensus position -> x on the element row (mirrored when `flip`).
    func consX(_ len: Int) -> (Int) -> CGFloat {
        let l = x.left, w = x.right - x.left, n = CGFloat(max(1, len)), f = flip
        return { c in f ? l + w - CGFloat(c) / n * w : l + CGFloat(c) / n * w }
    }

    /// Draw the model reversed when that clearly untangles the allele -> consensus ribbons: cost = horizontal travel of
    /// each ribbon's centre + the width of every twisted (crossed) ribbon; flip when the mirrored cost is < 80 %.
    /// A plain antisense insertion flips (its one ribbon untwists); so does an allele whose element pieces run
    /// 3′ part first, 5′ part last (chr22:23292590-23292576 in PD57335).
    static func shouldFlip(_ R: Reconstruction, _ x: XScale) -> Bool {
        guard let el = R.element, el.len > 0 else { return false }
        let l = x.left, w = x.right - x.left, n = CGFloat(el.len)
        func cost(_ flipped: Bool) -> CGFloat {
            func cx(_ c: Int) -> CGFloat { flipped ? l + w - CGFloat(c) / n * w : l + CGFloat(c) / n * w }
            var t: CGFloat = 0
            for sg in R.segments ?? [] where sg.type == "element" && sg.secondary != true && sg.observed != false && sg.element == el.name {
                guard let cs = sg.consStart, let ce = sg.consEnd else { continue }
                let a0 = x(sg.start), a1 = x(sg.end), c0 = cx(cs), c1 = cx(ce)
                t += abs((a0 + a1) / 2 - (c0 + c1) / 2)
                // the ribbon is twisted when the allele's left end meets the consensus end drawn on the right
                let leftEndCons = sg.strand == "-" ? c1 : c0, rightEndCons = sg.strand == "-" ? c0 : c1
                if leftEndCons > rightEndCons { t += min(a1 - a0, abs(c1 - c0)) }
            }
            return t
        }
        let plain = cost(false)
        return plain > 0 && cost(true) < 0.8 * plain
    }
}

// MARK: - reads

private func unal(_ r: ReconRead) -> (Int, Int) {
    guard let p = r.place else { return (0, 0) }
    return p.strand == "-" ? (r.len - p.qEnd, p.qStart) : (p.qStart, r.len - p.qEnd)
}
private func ext(_ r: ReconRead) -> (Int, Int) {
    let p = r.place!, u = unal(r)
    return (p.start - u.0, p.end + u.1)
}

final class ReadsPainter: Painter {
    let R: Reconstruction
    let m: ReconModel
    let x: XScale
    private struct Unit { var pair: ReconPair?; var reads: [ReconRead]; var start: Int; var end: Int; var y: CGFloat }
    private var units: [Unit] = []
    static let RH: CGFloat = 7, top: CGFloat = 74

    init(_ R: Reconstruction, model m: ReconModel, width W: CGFloat, onClick: @escaping (Int) -> Void) {
        self.R = R; self.m = m; x = XScale(m, width: W)
        super.init()
        let reads = R.reads ?? []
        var byI: [Int: ReconRead] = [:]
        for r in reads { byI[r.i] = r }
        var placedPair = Set<Int>()
        var us: [Unit] = []
        for p in R.pairs ?? [] {
            if let a = byI[p.anchor], let mt = byI[p.mate], a.place != nil, mt.place != nil {
                us.append(Unit(pair: p, reads: [a, mt], start: min(ext(a).0, ext(mt).0), end: max(ext(a).1, ext(mt).1), y: 0))
                placedPair.insert(a.i); placedPair.insert(mt.i)
            }
        }
        for r in reads where r.place != nil && !placedPair.contains(r.i) {
            us.append(Unit(pair: nil, reads: [r], start: ext(r).0, end: ext(r).1, y: 0))
        }
        us.sort { $0.start < $1.start }
        let xs = x
        let pk = pack(us, start: { Double(xs($0.start)) }, end: { Double(xs($0.end)) }, gap: 3, maxRows: 400)
        for i in us.indices { us[i].y = Self.top + CGFloat(pk.rows[i]) * Self.RH }
        units = us
        size = CGSize(width: W, height: Self.top + CGFloat(pk.n) * Self.RH + 8)
        // hit regions: pair lines first (below), reads on top
        for u in units {
            if let p = u.pair, u.reads.count == 2 {
                let (l, r) = u.reads[0].place!.start <= u.reads[1].place!.start ? (u.reads[0], u.reads[1]) : (u.reads[1], u.reads[0])
                let x0 = x(l.place!.end), x1 = x(r.place!.start)
                if x1 > x0 {
                    regions.add(CGRect(x: x0, y: u.y, width: x1 - x0, height: 5),
                                tip: "\(p.kind) pair \(p.sample) · \(p.status)\(p.span.map { " · span \($0) bp" } ?? "")\n\(pairTxt[p.status] ?? "")")
                }
            }
            for rd in u.reads {
                let pl = rd.place!
                let x0 = x(pl.start), x1 = max(x(pl.end), x0 + 1)
                let i = rd.i
                regions.add(CGRect(x: x0, y: u.y - 1, width: x1 - x0, height: 7), tip: readTip(rd, u.pair),
                            action: { onClick(i) }, copy: [("Copy read sequence", rd.seq)])
                if let sp = pl.split {
                    let s0 = x(sp.start), s1 = max(x(sp.end), s0 + 1)
                    regions.add(CGRect(x: s0, y: u.y - 1, width: s1 - s0, height: 7),
                                tip: "split part of \(rd.role) read \(rd.sample): read \(sp.qStart)-\(sp.qEnd) → allele \(sp.start)-\(sp.end) (\(sp.strand)), \(F.pct(sp.identity))",
                                action: { onClick(i) })
                }
            }
        }
        if let cov = R.coverage, !cov.isEmpty { regions.add(CGRect(x: x.left, y: 30, width: x.right - x.left, height: 38), tip: nil) }
        for d in R.disagree ?? [] {
            regions.add(CGRect(x: x(d.pos) - 1.5, y: 30, width: 3, height: 38),
                        tip: "allele \(d.pos) (\(posTxt(R, d.pos))): model \(d.model), reads \(d.alt.sorted { $0.key < $1.key }.map { "\($0.key)×\($0.value)" }.joined(separator: " ")) of \(d.cov)")
        }
    }

    private func readTip(_ rd: ReconRead, _ pair: ReconPair?) -> String {
        let p = rd.place!
        let u = unal(rd)
        let nx = p.ops.filter { $0.op == "X" }.count, ni = p.ops.filter { $0.op == "I" }.count, nd = p.ops.filter { $0.op == "D" }.count
        return "\(rd.role) · \(rd.side) side · \(rd.sample) · r\(rd.r12.display) · \(rd.len) bp\n" +
            "allele \(p.start)-\(p.end) (\(posTxt(R, p.start)) → \(posTxt(R, p.end - 1))) on \(p.strand)\n" +
            "identity \(F.pct(p.identity)) · \(nx) mismatches · \(ni) insertions · \(nd) deletions" +
            (u.0 > 0 || u.1 > 0 ? " · unaligned \(u.0) bp left / \(u.1) bp right" : "") +
            (pair.map { "\npair: \($0.status)\($0.span.map { ", span \($0) bp" } ?? "")" } ?? "") + "\n(click: alignment)"
    }

    override func draw(_ g: Gfx, dirty: CGRect) {
        if dirty.minY < Self.top {
            modelRuler(g, m, x, 12, height: size.height)
            for sg in R.segments ?? [] {
                let x0 = x(sg.start), x1 = max(x(sg.end), x0 + 1)
                let r = CGRect(x: x0, y: 20, width: x1 - x0, height: 5)
                if sg.type == "element" && sg.observed == false { hatch(g, r, segColor(sg)) } else { g.fill(r, segColor(sg).alpha(0.85)) }
            }
            if let cov = R.coverage, !cov.isEmpty {
                let mx = CGFloat(max(1, cov.max() ?? 1))
                let step = max(1, Int(Double(cov.count) / Double(size.width * 1.5)))
                let path = CGMutablePath()
                path.move(to: CGPoint(x: x(0), y: 66))
                var i = 0
                while i < cov.count { path.addLine(to: CGPoint(x: x(i), y: 66 - CGFloat(cov[i]) / mx * 34)); i += step }
                path.addLine(to: CGPoint(x: x(cov.count), y: 66)); path.closeSubpath()
                g.ctx.setFillColor(P.accent.alpha(0.22).cgColor); g.ctx.addPath(path); g.ctx.fillPath()
                g.ctx.setStrokeColor(P.accent.cgColor); g.ctx.setLineWidth(0.8); g.ctx.addPath(path); g.ctx.strokePath()
                g.text("cov ≤\(Int(mx))", 4, 40, font: .systemFont(ofSize: 10.5), color: P.muted)
            }
            for d in R.disagree ?? [] { g.line(x(d.pos), 30, x(d.pos), 68, P.warn, 1.5) }
        }
        let RH = Self.RH
        for u in units where u.y + RH >= dirty.minY && u.y - 1 <= dirty.maxY {
            let y = u.y
            if let p = u.pair, u.reads.count == 2 {
                let (l, r) = u.reads[0].place!.start <= u.reads[1].place!.start ? (u.reads[0], u.reads[1]) : (u.reads[1], u.reads[0])
                if x(r.place!.start) > x(l.place!.end) {
                    let ok = p.status == "ok"
                    g.line(x(l.place!.end), y + 2.5, x(r.place!.start), y + 2.5, ok ? P.muted : P.bad, ok ? 1 : 1.4)
                }
            }
            for rd in u.reads { drawRead(g, rd, y) }
        }
    }

    private func drawRead(_ g: Gfx, _ rd: ReconRead, _ y: CGFloat) {
        let p = rd.place!, u = unal(rd)
        let x0 = x(p.start), x1 = max(x(p.end), x0 + 1)
        let unalC = P.bad.alpha(0.45)
        if u.0 > 0 { g.fill(CGRect(x: x(p.start - u.0), y: y, width: max(1, x0 - x(p.start - u.0)), height: 5), unalC) }
        if u.1 > 0 { g.fill(CGRect(x: x1, y: y, width: max(1, x(p.end + u.1) - x1), height: 5), unalC) }
        let bar = CGRect(x: x0, y: y, width: x1 - x0, height: 5)
        g.fill(bar, roleCol[rd.role] ?? P.repeatColor("other"))
        if p.strand == "-" { g.stroke(bar, P.bad, 1.2, dash: [2, 1]) }
        let bw = max(1.2, x(p.start + 1) - x(p.start))
        for o in p.ops {
            switch o.op {
            case "X": g.fill(CGRect(x: x(o.pos), y: y - 0.5, width: bw, height: 6), P.base[o.bases.first.map { Character($0.uppercased()) } ?? "N"] ?? P.bad)
            case "I": g.fill(CGRect(x: x(o.pos) - 0.6, y: y - 1, width: 1.6, height: 7), P.ins)
            default: g.fill(CGRect(x: x(o.pos), y: y + 2, width: max(1, x(o.pos + o.bases.count) - x(o.pos)), height: 1.4), P.fg)
            }
        }
        if let sp = p.split {
            let s0 = x(sp.start), s1 = max(x(sp.end), s0 + 1)
            let r = CGRect(x: s0, y: y, width: s1 - s0, height: 5)
            g.fill(r, (roleCol[rd.role] ?? P.repeatColor("other")).alpha(0.65))
            if sp.strand == "-" { g.stroke(r, P.bad, 1.2, dash: [2, 1]) }
            g.line((x0 + x1) / 2, y + 2.5, (s0 + s1) / 2, y + 2.5, P.fg, 1, dash: [1, 2])
        }
    }
}

// MARK: - base-by-base panel

final class BasesPainter: Painter {
    let R: Reconstruction
    let m: ReconModel
    private let seq: [Character]
    private var segAt: [ReconSegment?]
    private var cons: [Character?]
    private var missing: [Int: String] = [:]
    private var dis: [Int: Disagreement] = [:]
    private var prov: [String]
    private let lo: Int, hi: Int, a: Int, b: Int
    private let cw: CGFloat
    private let font = NSFont.monospacedSystemFont(ofSize: 12, weight: .regular)
    private let bold = NSFont.monospacedSystemFont(ofSize: 12, weight: .bold)
    static let W = 100, lineH: CGFloat = 16, labW = 7
    private(set) var nmm = 0
    private var rowStarts: [Int] = []

    init(_ R: Reconstruction, model m: ReconModel, flank: Int = 40) {
        self.R = R; self.m = m
        seq = Array(m.seq)
        let n = seq.count
        a = m.insert.first ?? 0; b = m.insert.count > 1 ? m.insert[1] : n
        lo = max(0, a - flank); hi = min(n, b + flank)
        segAt = [ReconSegment?](repeating: nil, count: n)
        cons = [Character?](repeating: nil, count: n)
        prov = [String](repeating: "", count: n)
        cw = ("A" as NSString).size(withAttributes: [.font: NSFont.monospacedSystemFont(ofSize: 12, weight: .regular)]).width
        super.init()
        for sg in R.segments ?? [] {
            for i in max(0, sg.start)..<min(n, max(sg.start, sg.end)) where segAt[i] == nil || sg.type == "element" { segAt[i] = sg }
            if let ct = sg.consTrack { for (k, c) in ct.enumerated() where sg.start + k < n && sg.start + k >= 0 { cons[sg.start + k] = c } }
            for (k, v) in sg.consMissing ?? [:] { if let i = Int(k) { missing[i] = v } }
        }
        for d in R.disagree ?? [] { dis[d.pos] = d }
        for p in m.prov { for i in max(0, p.start)..<min(n, max(p.start, p.end)) { prov[i] = p.kind } }
        for i in lo..<hi { if let c = cons[i], c != "-", String(c) != String(seq[i]).uppercased() { nmm += 1 } }
        var s0 = lo
        while s0 < hi { rowStarts.append(s0); s0 += Self.W }
        size = CGSize(width: CGFloat(Self.labW + 1 + Self.W) * cw + 16, height: CGFloat(rowStarts.count) * (3 * Self.lineH + 8) + 4)
        let fasta = ">\(R.id)_reconstructed_allele\n\(m.seq)"
        let insert = ">\(R.id)_insert\n\(String(seq[a..<b]))"
        regions.add(CGRect(origin: .zero, size: size), tip: nil, copy: [("Copy allele FASTA", fasta), ("Copy insert FASTA", insert),
                                                                         ("Copy insert sequence", String(seq[a..<b]))])
    }

    private func label(_ s0: Int) -> String {
        let l = s0 < a ? "−\(a - s0)" : s0 >= b ? "+\(s0 - b + 1)" : String(s0 - a + 1)
        return String(repeating: " ", count: max(0, 6 - l.count)) + l + " "
    }

    private func pos(at p: CGPoint) -> Int? {
        let rowH = 3 * Self.lineH + 8
        let r = Int((p.y - 2) / rowH)
        guard r >= 0, r < rowStarts.count else { return nil }
        let k = Int(floor((p.x - 4) / cw)) - (Self.labW)
        guard k >= 0, k < Self.W else { return nil }
        let i = rowStarts[r] + k
        return i < hi ? i : nil
    }

    override func tooltip(at p: CGPoint) -> String? {
        guard let i = pos(at: p) else { return nil }
        let sg = segAt[i], d = dis[i], c = cons[i], base = seq[i]
        var s = "\(posTxt(R, i)) · allele \(i) · \(base)"
        if prov[i] == "inferred" { s += base.isUppercase ? " (inferred region, base from the reads)" : " (consensus-inferred, no read)" }
        if let sg { s += "\n" + (sg.type == "element" ? "\(sg.element ?? "?") \(sg.strand ?? "")" : sg.type) }
        if let c, c != "-" { s += "\nconsensus: \(c)\(String(c) != String(base).uppercased() ? "  ← MISMATCH" : "")" }
        else if c == "-" { s += "\nbase not in the consensus (insertion)" }
        if let ms = missing[i] { s += "\nconsensus bases missing here: \(ms)" }
        if let d { s += "\nreads disagree: \(d.alt.sorted { $0.key < $1.key }.map { "\($0.key)×\($0.value)" }.joined(separator: " ")) of \(d.cov)" }
        return s
    }

    private func bg(_ i: Int) -> NSColor? {
        guard let sg = segAt[i] else { return nil }
        switch sg.type {
        case "element":
            let f = famOf(sg.element)
            return ["L1", "Alu", "SVA"].contains(f) ? P.repeatColor(f).alpha(f == "L1" ? 0.16 : 0.18) : nil
        case "polyA": return P.ok.alpha(0.2)
        case "unmatched": return P.bad.alpha(0.22)
        case "ltr": return P.repeatColor("provirus").alpha(0.22)
        case "genomic": return P.repeatColor("ERV").alpha(0.22)
        case "local": return P.repeatColor("LTR").alpha(0.28)
        default: return nil
        }
    }

    override func draw(_ g: Gfx, dirty: CGRect) {
        let rowH = 3 * Self.lineH + 8
        for (r, s0) in rowStarts.enumerated() {
            let y = 2 + CGFloat(r) * rowH
            if y > dirty.maxY || y + rowH < dirty.minY { continue }
            let e0 = min(hi, s0 + Self.W)
            let lab = [label(s0), "  cons ", " reads "]
            for (k, t) in lab.enumerated() {
                g.text(t, 4, y + CGFloat(k) * Self.lineH + 12, font: font, color: P.muted)
            }
            for i in s0..<e0 {
                let xx = 4 + CGFloat(Self.labW + (i - s0)) * cw
                let c = cons[i], base = seq[i]
                let mm = c != nil && c != "-" && String(c!) != String(base).uppercased()
                let cell = CGRect(x: xx, y: y, width: cw, height: Self.lineH)
                if mm { g.fill(cell, P.bad) } else if let b = bg(i) { g.fill(cell, b) }
                if missing[i] != nil { g.fill(CGRect(x: xx, y: y, width: 2, height: Self.lineH), P.ins) }
                let col: NSColor = mm ? .white : (segAt[i]?.type == "flank" || prov[i] == "inferred") ? P.muted : P.fg
                g.text(String(base), xx, y + 12, font: mm ? bold : font, color: col)
                if dis[i] != nil { g.strokePath(P.warn, 1) { p in
                    p.move(to: CGPoint(x: xx, y: y + 14.5)); p.addLine(to: CGPoint(x: xx + cw / 2, y: y + 15.5)); p.addLine(to: CGPoint(x: xx + cw, y: y + 14.5))
                } }
                // consensus row
                if let c {
                    let txt = c == "-" ? "^" : mm ? String(c) : "·"
                    g.text(txt, xx, y + Self.lineH + 12, font: (c == "-" || mm) ? bold : font,
                           color: c == "-" ? P.ins : mm ? P.bad : P.muted)
                }
                if dis[i] != nil { g.text("*", xx, y + 2 * Self.lineH + 12, font: bold, color: P.warn) }
            }
        }
    }
}

// MARK: - page

struct ReconstructPage: View {
    @Bindable var model: DocumentModel
    let R: Reconstruction
    let width: CGFloat
    /// Reference RepeatMasker records around the site (hs1; the locus' 40 kb + 400 bp views), drawn on the flanks.
    private var flankRmsk: [RmskHit] {
        guard let d = model.detail, d.id == R.id else { return [] }
        return (d.view40k?.rmsk ?? []) + (d.view400?.rmsk ?? [])
    }

    var body: some View {
        let w = max(500, width - 52)
        ScrollViewReader { proxy in
            ScrollView {
                VStack(alignment: .leading, spacing: 10) {
                    if let err = R.error {
                        Card(title: "Reconstruction") { NA(text: err) }
                    } else if let m = R.model {
                        SummaryCard(R: R, m: m).id("rc-summary")
                        Card(title: "Structure of the reconstructed allele") {
                            StructureLegend()
                            PainterHost(painter: StructurePainter(R, model: m, width: w, rmsk: flankRmsk))
                        }.id("rc-structure")
                        ReadsCard(model: model, R: R, m: m, width: w).id("rc-reads")
                        BasesCard(R: R, m: m).id("rc-bases")
                        SegmentsCard(R: R, m: m).id("rc-segments")
                        PairsCard(R: R).id("rc-pairs")
                        ContigsCard(R: R).id("rc-contigs")
                    } else {
                        Card(title: "Reconstruction") { NA(text: "no allele model") }
                    }
                }
                .padding(.horizontal, 14).padding(.vertical, 10)
            }
            .onChange(of: model.scrollTarget) { _, t in
                if let t { proxy.scrollTo(t, anchor: .top); model.scrollTarget = nil }
            }
            .onAppear {
                if let t = model.scrollTarget {
                    DispatchQueue.main.asyncAfter(deadline: .now() + 0.3) { proxy.scrollTo(t, anchor: .top); model.scrollTarget = nil }
                }
            }
        }
    }
}

private struct StructureLegend: View {
    var body: some View {
        FlowLayout(spacing: 12) {
            Swatch(color: P.repeatColor("simple"), label: "hs1 flank")
            Swatch(color: P.repeatColor("L1"), label: "L1"); Swatch(color: P.repeatColor("Alu"), label: "Alu")
            Swatch(color: P.repeatColor("SVA"), label: "SVA")
            Swatch(color: P.repeatColor("L1"), label: "consensus-inferred (not observed)", dashed: true)
            Swatch(color: segCol["polyA"]!, label: "poly-A/T"); Swatch(color: P.bad, label: "unmatched")
            Swatch(color: P.repeatColor("provirus"), label: "retroviral LTR (vector / HERV-K)")
            Swatch(color: P.repeatColor("ERV"), label: "genome elsewhere"); Swatch(color: P.repeatColor("LTR"), label: "near the site")
            Muted("chevrons = element 5′→3′ (poly-A →, poly-T ←) · crossed ribbons = opposite orientation to the element model as drawn (the model is drawn reversed, 3′ left, when that untangles them)")
        }
    }
}

private let evIcon: [String: String] = ["inversion": "⇄", "duplication": "⧉", "rearrangement": "↺", "deletion": "✂", "transduction": "⇢",
                                        "truncation5": "◁", "full5": "◀", "end3": "▷", "polyA": "A", "tsd": "⊓", "deletion_site": "⊔",
                                        "unresolved": "?", "conflict": "⚠", "filler": "∗", "second_element": "+", "no_element": "∅",
                                        "ltr": "⊂"]
private func evColor(_ t: String) -> Color? {
    switch t {
    case "inversion", "duplication", "rearrangement", "deletion": return Color(P.accent)
    case "transduction", "second_element", "ltr": return Color(P.repeatColor("ERV"))
    case "conflict", "no_element": return Color(P.bad)
    case "unresolved", "filler": return Color(P.warn)
    default: return nil
    }
}

private struct SummaryCard: View {
    let R: Reconstruction
    let m: ReconModel
    var body: some View {
        let el = R.element, c = R.contigs
        let pairs = R.pairs ?? []
        let nOk = pairs.filter { $0.status == "ok" }.count
        Card(title: "Insert reconstruction", trailing: AnyView(HStack(spacing: 6) {
            if let el { ClassPill(cls: el.name).overlay(EmptyView()) ; Text(el.strand == "-" ? "(− antisense)" : "(+ sense)").font(.system(size: 11)) }
            else if let l = R.ltr { Pill(text: "\(l.label) · \(l.name)", bg: P.repeatColor("provirus")) }
            else { Pill(text: "no young-element match", bg: P.bad) }
            if let l = R.ltr, el != nil { Pill(text: "+ \(l.name)", bg: P.repeatColor("provirus")) }
            Muted("\(R.families.joined(separator: " · ")) consensus library")
        })) {
            if let el {
                Muted(el.strand == "-"
                      ? "The element is antisense along hs1 +: the R (upstream) junction is the element's 3′ end / poly-A (seen as poly-T), the L (downstream) junction its 5′ end."
                      : "The element is sense along hs1 +: the R (upstream) junction is the element's 5′ end, the L (downstream) junction its 3′ end / poly-A.")
            }
            let insLen = (m.insert.count == 2 ? m.insert[1] - m.insert[0] : 0)
            VStack(alignment: .leading, spacing: 3) {
                KV(k: "allele model", v: "\(F.int(m.len)) bp = \(m.flank) bp flank + \(F.int(insLen)) bp insert + \(m.flank) bp flank")
                ContigLine(side: "R", label: "R contig (5′ of allele)", c: c?.R)
                ContigLine(side: "L", label: "L contig (3′ of allele)", c: c?.L)
                HStack(spacing: 5) {
                    Text("insert").font(.system(size: 11)).foregroundStyle(.secondary)
                    if c?.merged == true { Pill(text: "fully reconstructed — \(c?.how ?? "")", bg: P.ok) }
                    else { Pill(text: "not closed: middle inferred", bg: P.warn, help: "the middle is consensus-inferred (hatched) or an N gap") }
                }
                KV(k: "reads / pairs", v: "\((R.reads ?? []).filter { $0.place != nil }.count) / \((R.reads ?? []).count) reads placed · \(nOk) / \(pairs.count) pairs consistent")
                if (c?.polished ?? 0) > 0 || m.polished > 0 {
                    KV(k: "polished", v: [(c?.polished ?? 0) > 0 ? "\(c!.polished!) contig bases corrected by the read majority" : nil,
                                          m.polished > 0 ? "\(m.polished) consensus-inferred bases replaced by read bases" : nil].compactMap { $0 }.joined(separator: " · "))
                }
            }
            let evs = R.events ?? []
            if !evs.isEmpty {
                VStack(alignment: .leading, spacing: 2) {
                    ForEach(Array(evs.enumerated()), id: \.offset) { _, e in
                        HStack(alignment: .firstTextBaseline, spacing: 4) {
                            Text(evIcon[e.type] ?? "•").font(.system(size: 12, weight: .bold)).foregroundStyle(.secondary).frame(width: 18)
                            Text(e.text).font(.system(size: 12, weight: evColor(e.type) != nil ? .semibold : .regular))
                                .foregroundStyle(evColor(e.type) ?? .primary).textSelection(.enabled)
                        }
                    }
                }.padding(.vertical, 4)
            }
            if let ds = R.diagnostics, !ds.isEmpty, let el {
                FlowLayout(spacing: 5) {
                    Text("diagnostic sites:").font(.system(size: 11.5, weight: .bold))
                    ForEach(Array(ds.enumerated()), id: \.offset) { _, d in
                        Pill(text: "\(el.name) \(d.site): \(d.base)\(d.observed ? "" : " (consensus — not read-supported)")",
                             bg: d.base == d.cons ? P.line2 : P.warn, help: d.note)
                    }
                }
            }
            if let alts = R.alternatives, !alts.isEmpty {
                DisclosureGroup("element choice (chain score per consensus)") {
                    Grid(alignment: .leading, horizontalSpacing: 14, verticalSpacing: 2) {
                        GridRow { Text("consensus").foregroundStyle(.secondary); Text("chain score").foregroundStyle(.secondary); Text("aligned bp").foregroundStyle(.secondary) }
                        ForEach(Array(alts.enumerated()), id: \.offset) { i, a in
                            GridRow { Text(a.name).fontWeight(i == 0 ? .bold : .regular); Text("\(a.score)"); Text("\(a.aligned)") }
                        }
                    }
                    if let s = R.secondaryElements, !s.isEmpty { Text("second element(s) in unexplained pieces: \(s.joined(separator: ", "))") }
                }.font(.system(size: 11.5))
            }
        }
    }
}

private struct ContigLine: View {
    let side: String
    let label: String
    let c: ContigInfo?
    var body: some View {
        HStack(alignment: .firstTextBaseline, spacing: 5) {
            Text(label).font(.system(size: 11)).foregroundStyle(.secondary)
            if let x = c {
                Text("\(F.int(x.len)) bp (clip \(F.int(x.clipLen))\(x.trimmed > 0 ? " − \(x.trimmed) unsupported" : "") + \(F.int(x.extended)) extended by reads; \(x.reads) reads)")
                    .font(.system(size: 12))
                if x.closed { Pill(text: "reached the far flank", bg: P.ok) }
                ForEach(Array(x.readthrough.enumerated()), id: \.offset) { _, t in
                    Pill(text: "\(t.anchored ? "read through" : "joined across") the poly-\(t.base): \(t.tailLen) bp from \(t.reads)/\(t.crossing) reads" +
                         (t.guide.map { " (\($0.element) \(($0.cons.first ?? 0) + 1)-\($0.cons.last ?? 0), \(Int(($0.identity * 100).rounded()))%)" } ?? ""),
                         bg: P.warn,
                         help: t.anchored ? "the reads crossing the poly-\(t.base) disagree after it (sequencing after a long homopolymer is noisy): \(t.crossing) crossing read(s) in \(t.competing + 1) tail(s); the contig continues with the tail \(t.guide.map { "that matches the \($0.element) consensus" } ?? "carried by the read majority")"
                            : "no read spans the poly-\(t.base) from the junction; \(t.reads) of \(t.crossing) read(s) that start inside it leave it with the same tail, which reaches the \(t.guide?.element ?? "?") 3′ end — joined inside the run, so its \(t.run) bp length is a lower bound")
                }
            } else { NA(text: "no \(side) clip") }
        }
    }
}

private struct ReadsCard: View {
    @Bindable var model: DocumentModel
    let R: Reconstruction
    let m: ReconModel
    let width: CGFloat
    var body: some View {
        let reads = R.reads ?? []
        let unplaced = reads.filter { $0.place == nil }.count
        let painter = ReadsPainter(R, model: m, width: width) { [weak model] i in model?.selectedRead = i }
        Card(title: "Reads on the reconstructed allele (\(reads.count - unplaced) placed\(unplaced > 0 ? ", \(unplaced) not placed" : ""))") {
            FlowLayout(spacing: 12) {
                Swatch(color: P.hThis, label: "junction (clip) read"); Swatch(color: P.hOther, label: "discordant anchor")
                Swatch(color: P.hMate, label: "mate"); Swatch(color: P.ok, label: "poly-A read")
                Swatch(color: P.bad, label: "mismatch base (colour = read base A/C/G/T)")
                Swatch(color: P.bad.alpha(0.45), label: "unaligned read part (entire mismatch)")
                Swatch(color: P.bad, label: "read on − (wrong orientation)", dashed: true)
                Muted("line between mates: grey = consistent pair, red = not")
            }
            ScrollPainterHost(painter: painter, maxHeight: 620)
                .frame(height: min(620, painter.size.height))
                .overlay(RoundedRectangle(cornerRadius: 4).strokeBorder(Color(P.line2)))
            if let i = model.selectedRead, let rd = reads.first(where: { $0.i == i }) {
                ReadDetail(R: R, rd: rd)
            } else {
                Muted("click a read for its alignment to the reconstructed allele")
            }
        }
    }
}

private struct ReadDetail: View {
    let R: Reconstruction
    let rd: ReconRead
    var body: some View {
        if let p = rd.place {
            let u = unal(rd)
            VStack(alignment: .leading, spacing: 3) {
                HStack(spacing: 4) {
                    Text("\(rd.role) \(rd.sample) r\(rd.r12.display) (\(rd.side) side)").font(.system(size: 12, weight: .bold))
                    Text("→ allele \(p.start)-\(p.end) on \(p.strand), identity \(F.pct(p.identity))").font(.system(size: 12))
                    if u.0 > 0 || u.1 > 0 { Text("· unaligned \(u.0) bp left / \(u.1) bp right").foregroundStyle(Color(P.warn)).font(.system(size: 12, weight: .semibold)) }
                    CopyButton(label: "copy read") { rd.seq }
                }
                AlignmentView(text: alignmentAttributed(q: p.aln.q, m: p.aln.m, r: p.aln.r, qStart: p.qStart, qEnd: p.qEnd, qStrand: p.strand,
                                                        rStart: p.start, qName: "read", rName: "allele", width: 100),
                              copy: "\(p.aln.q)\n\(p.aln.m)\n\(p.aln.r)")
                if let sp = p.split {
                    Text("split part: read \(sp.qStart)-\(sp.qEnd) → allele \(sp.start)-\(sp.end) (\(sp.strand)), \(F.pct(sp.identity))").font(.system(size: 11.5))
                }
            }
        } else { NA(text: "not placed on the model") }
    }
}

private struct BasesCard: View {
    let R: Reconstruction
    let m: ReconModel
    var body: some View {
        let painter = BasesPainter(R, model: m)
        let a = m.insert.first ?? 0, b = m.insert.count > 1 ? m.insert[1] : m.len
        let seq = Array(m.seq)
        Card(title: "Reconstructed sequence, base by base", trailing: AnyView(HStack(spacing: 6) {
            Muted("insert ± 40 bp · \(painter.nmm) mismatches vs the consensus · \((R.disagree ?? []).count) read-disagreement columns")
            CopyButton(label: "copy allele FASTA") { ">\(R.id)_reconstructed_allele\n\(m.seq)" }
            CopyButton(label: "copy insert") { ">\(R.id)_insert\n\(String(seq[max(0, a)..<min(seq.count, b)]))" }
        })) {
            FlowLayout(spacing: 12) {
                Swatch(color: P.bad, label: "base ≠ consensus (cons row shows the consensus base)")
                Muted("grey / lower case = consensus-inferred, no read")
                HStack(spacing: 3) { Text("^").foregroundStyle(Color(P.ins)).bold(); Muted("base absent from the consensus") }
                Swatch(color: P.ins, label: "consensus bases missing next to it (left bar)")
                HStack(spacing: 3) { Text("*").foregroundStyle(Color(P.warn)).bold(); Muted("≥30% of the reads disagree") }
            }
            ScrollView(.horizontal) {
                ScrollPainterHost(painter: painter, maxHeight: 640).frame(width: painter.size.width, height: min(640, painter.size.height))
            }
        }
    }
}

private struct SegmentsCard: View {
    let R: Reconstruction
    let m: ReconModel
    var body: some View {
        let rows = (R.segments ?? []).filter { $0.type != "flank" }
        let a = m.insert.first ?? 0
        Card(title: "Segments of the insert") {
            Grid(alignment: .leading, horizontalSpacing: 10, verticalSpacing: 3) {
                GridRow { ForEach(["", "insert bp", "len", "type", "element / placement", "strand", "identity", "mm / gaps"], id: \.self) { Text($0).foregroundStyle(.secondary).font(.system(size: 11, weight: .semibold)) } }
                ForEach(Array(rows.enumerated()), id: \.offset) { _, sg in
                    GridRow(alignment: .top) {
                        RoundedRectangle(cornerRadius: 2).fill(Color(segColor(sg))).frame(width: 13, height: 9)
                        Text("\(sg.start - a + 1)-\(sg.end - a)").font(.system(size: 11, design: .monospaced))
                        Text("\(sg.end - sg.start)")
                        Text(sg.type == "element" && sg.observed == false ? "element (inferred)" : sg.type)
                        VStack(alignment: .leading) {
                            Text(desc(sg)).font(sg.type == "unmatched" ? .system(size: 11, design: .monospaced) : .system(size: 11.5))
                                .textSelection(.enabled).fixedSize(horizontal: false, vertical: true)
                            if let aln = sg.aln {
                                DisclosureGroup("alignment") {
                                    Muted(sg.type == "element" ? "element-sense orientation (\(sg.strand == "-" ? "insert reverse-complemented" : "as on the allele")); r = \(sg.element ?? "") consensus" : "r = hs1")
                                    AlignmentView(text: alignmentAttributed(q: aln.q, m: aln.m, r: aln.r, qStart: 0, qEnd: nil, qStrand: nil,
                                                                            rStart: sg.type == "element" ? (sg.consStart ?? 0) : (sg.hs1?.start ?? 0),
                                                                            qName: "ins", rName: sg.type == "element" ? "cons" : "hs1", width: 100),
                                                  copy: "\(aln.q)\n\(aln.m)\n\(aln.r)")
                                }.font(.system(size: 11))
                            }
                        }
                        Text(sg.strand.map { $0 == "-" ? "− ←" : "+ →" } ?? "")
                        Text(sg.identity.map { F.pct($0) } ?? "")
                        Text(sg.type == "element" || sg.type == "ltr" ? "\(sg.mismatches.map(String.init) ?? "?") / \(sg.gaps.map(String.init) ?? "?")" : "")
                    }
                    .font(.system(size: 11.5))
                }
            }
        }
    }
    private func desc(_ sg: ReconSegment) -> String {
        switch sg.type {
        case "element": return "\(sg.element ?? "?") \((sg.consStart ?? 0) + 1)-\(sg.consEnd ?? 0)\(sg.observed == false ? " (inferred)" : "")\(sg.secondary == true ? " (2nd element)" : "")"
        case "ltr": return "\(sg.element ?? "?") \((sg.consStart ?? 0) + 1)-\(sg.consEnd ?? 0) (LTR model)"
        case "genomic": let g = sg.genomeMap; return "\(g?.contig ?? "?"):\(F.int(g?.start))-\(F.int(g?.end)) \(g?.status ?? "") MAPQ \(g?.mapq.map(String.init) ?? "?")"
        case "local": return "hs1 \(sg.hs1?.contig ?? "?"):\(F.int(sg.hs1?.start))-\(F.int(sg.hs1?.end)) (\((sg.dist ?? 0) >= 0 ? "+" : "")\(F.int(sg.dist)) bp from site)"
        case "unmatched": return sg.seq ?? ""
        default: return sg.label ?? ""
        }
    }
}

private struct PairRowItem: Identifiable { let id: Int; let p: ReconPair }

private struct PairsCard: View {
    let R: Reconstruction
    var body: some View {
        let pairs = R.pairs ?? []
        var byI: [Int: ReconRead] = [:]
        for r in R.reads ?? [] { byI[r.i] = r }
        let order = ["mate_off_model": 0, "wrong_orientation": 1, "too_far": 2, "anchor_off_model": 3, "ok": 4]
        let sorted = pairs.enumerated().sorted { (order[$0.element.status] ?? 9, $0.offset) < (order[$1.element.status] ?? 9, $1.offset) }
            .map { PairRowItem(id: $0.offset, p: $0.element) }
        var cnt: [String: Int] = [:]
        for p in pairs { cnt[p.status, default: 0] += 1 }
        let lookup = byI
        return Card(title: "Mate matching", trailing: AnyView(Muted(cnt.sorted { $0.key < $1.key }.map { "\($0.key) \($0.value)" }.joined(separator: " · ")))) {
            Muted("Every read is allele-forward, so a consistent pair has both reads on + within ~1.2 kb. Mates that do not fit the model are placed on the consensus and genome-wide (hs1 minimap2).")
            if sorted.isEmpty { NA(text: "no pairs") } else {
                Table(sorted) {
                    TableColumn("status") { it in
                        Pill(text: it.p.status.replacingOccurrences(of: "_", with: " "),
                             bg: it.p.status == "ok" ? P.ok : it.p.status == "too_far" ? P.warn : P.bad, help: pairTxt[it.p.status])
                    }.width(min: 90, ideal: 120)
                    TableColumn("kind") { it in Text(it.p.kind) }.width(70)
                    TableColumn("side") { it in Text(it.p.side) }.width(34)
                    TableColumn("sample") { it in Text(it.p.sample).font(.system(size: 11, design: .monospaced)) }.width(min: 80, ideal: 120)
                    TableColumn("anchor") { it in Text(whereTxt(lookup[it.p.anchor])).font(.system(size: 11)) }.width(min: 120, ideal: 220)
                    TableColumn("mate") { it in Text(whereTxt(lookup[it.p.mate])).font(.system(size: 11)) }.width(min: 120, ideal: 220)
                    TableColumn("span") { it in Text(it.p.span.map(String.init) ?? "") }.width(50)
                    TableColumn("mate elsewhere") { it in Text(elsewhere(it.p)).font(.system(size: 11)).help(elsewhere(it.p)) }.width(min: 120, ideal: 260)
                }
                .frame(height: min(420, CGFloat(sorted.count) * 24 + 32))
            }
        }
    }
    private func whereTxt(_ r: ReconRead?) -> String {
        guard let r, let p = r.place else { return "not placed" }
        return "\(posTxt(R, p.start)) (\(p.strand), \(F.pct(p.identity)))"
    }
    private func elsewhere(_ p: ReconPair) -> String {
        [p.mateCons.map { "\($0.element) \($0.start + 1)-\($0.end) (\($0.strand), \(F.pct($0.identity)))" },
         p.mateGenome.map { g in g.contig != nil ? "\(g.status) \(g.contig!):\(F.int(g.start))-\(F.int(g.end)) (\(g.strand ?? "?")) MAPQ \(g.mapq ?? 0)\(g.atSite == true ? " at site" : "")" : "genome: \(g.status)" }]
            .compactMap { $0 }.joined(separator: " · ")
    }
}

private struct ContigsCard: View {
    let R: Reconstruction
    var body: some View {
        let c = R.contigs
        Card(title: "Junction contigs (allele orientation)") {
            row("R contig insert (from the upstream junction):", c?.rInsert)
            row("L contig insert (up to the downstream junction):", c?.lInsert)
            if let cf = c?.conflict { Text(cf).foregroundStyle(Color(P.warn)).fontWeight(.semibold) }
        }
    }
    @ViewBuilder private func row(_ k: String, _ s: String?) -> some View {
        if let s, !s.isEmpty {
            VStack(alignment: .leading, spacing: 2) {
                HStack { Text(k).bold(); Text("\(s.count) bp"); CopyButton { s } }
                Text(s).font(.system(size: 11, design: .monospaced)).textSelection(.enabled).fixedSize(horizontal: false, vertical: true)
            }
        }
    }
}
