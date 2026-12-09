// Insert reconstruction page (port of reconstruct.js). Everything is drawn along the reconstructed ALLELE,
// hs1-site-forward: upstream flank | insert | downstream flank. Element strand "-" = antisense along hs1 +.
import SwiftUI
import AppKit
import PTBase
import PTModels

/// TPRT element family of a consensus name: human L1 / Alu / SVA, mouse L1Md (-> L1) / B1 / B2.
private func famOf(_ name: String?) -> String {
    let n = (name ?? "").uppercased()
    return n.hasPrefix("L1") ? "L1" : n.hasPrefix("ALU") ? "Alu" : n.hasPrefix("SVA") ? "SVA"
        : n.hasPrefix("B1_") ? "B1" : n.hasPrefix("B2_") ? "B2" : "other"
}
private let elementFamilies: Set<String> = ["L1", "Alu", "SVA", "B1", "B2"]
/// The allele colours: L1 / Alu / SVA reds, poly-A black, flank grey, unmapped purple, genome elsewhere green
/// (unique dark, non-unique light; "near the site" is a unique placement).
func segColor(_ s: ReconSegment) -> NSColor {
    switch s.type {
    case "element": return elementFamilies.contains(famOf(s.element)) ? P.repeatColor(famOf(s.element)) : P.elAlu
    case "ltr": return P.provirus
    case "flank": return P.flank
    case "polyA": return P.polyA
    case "unmatched": return P.unmapped
    case "genomic": return s.genomeMap?.status == "unique" ? P.genomeUnique : P.genomeMulti
    case "local": return P.genomeUnique
    default: return P.muted
    }
}
/// Short name of a segment kind (read detail, legends).
private func segName(_ s: ReconSegment) -> String {
    switch s.type {
    case "element": return (s.element ?? "element") + (s.observed == false ? " (inferred)" : "")
    case "flank": return s.side == "up" ? "upstream flank" : s.side == "down" ? "downstream flank" : "flank"
    case "polyA": return "poly-\(s.base ?? "A")"
    case "ltr": return (s.element ?? "LTR") + " (retroviral LTR)"
    case "unmatched": return "unmapped insert"
    case "genomic": return s.genomeMap?.status == "unique" ? "genome elsewhere (unique)" : "genome elsewhere (non-unique)"
    case "local": return "genome near the site"
    case "gap": return "unresolved gap"
    default: return s.type
    }
}
private let pairTxt: [String: String] = [
    "ok": "pair consistent with the model (both reads +, span ≤ 1.2 kb)",
    "too_far": "both reads on the model but the fragment would be longer than 1.2 kb",
    "wrong_orientation": "a read of the pair aligns to the model on − : same-strand pair (inversion / fold-back?)",
    "mate_off_model": "mate does not fit the reconstructed allele",
    "anchor_off_model": "anchor read does not fit the model (beyond the 600 bp flank?)",
]

/// Piecewise x scale: each flank gets a share of the width, the insert the rest.
/// A short insert takes only 3 px per bp (min 30), the flanks get what it leaves; an allele with NO insert is flank |
/// flank, and when it is a deletion the missing reference bases get a gap of their own between the two junctions.
/// `x(p)` maps an interval END (p == a stays left of the gap), `s(p)` an interval START / a base (p == b is right of it).
struct XScale {
    let a: Int, b: Int, n: Int, left: CGFloat, pw: CGFloat, wf: CGFloat, ins: CGFloat
    let insW: CGFloat, gapW: CGFloat
    /// Reference bases missing between the junctions (pure deletion: nothing inserted), else 0.
    let deleted: Int
    init(_ m: ReconModel, width W: CGFloat, left: CGFloat = 70, right: CGFloat = 12) {
        n = m.len; a = m.insert.first ?? 0; b = m.insert.count > 1 ? m.insert[1] : m.len
        self.left = left; pw = W - left - right
        ins = CGFloat(max(1, b - a))
        let wfBase = min(0.16 * pw, pw * 0.5 * (CGFloat(a) / (CGFloat(a) + ins)) + 40)
        insW = b == a ? 0 : min(pw - 2 * wfBase, max(30, 3 * ins))
        deleted = b == a && m.tsd.kind == "DELETION" ? m.tsd.len : 0
        gapW = deleted > 0 ? min(0.25 * pw, max(70, CGFloat(deleted) * pw / CGFloat(max(1, m.len)))) : 0
        wf = (pw - insW - gapW) / 2
    }
    func callAsFunction(_ p: Int) -> CGFloat { x(CGFloat(p)) }
    func x(_ p: CGFloat) -> CGFloat {
        if p <= CGFloat(a) { return left + (a > 0 ? (p / CGFloat(a)) * wf : 0) }
        if p <= CGFloat(b) { return left + wf + ((p - CGFloat(a)) / ins) * insW }
        return left + wf + insW + gapW + ((p - CGFloat(b)) / CGFloat(max(1, n - b))) * wf
    }
    func s(_ p: Int) -> CGFloat { gapW > 0 && p >= b ? x(CGFloat(p) + 0.001) : x(CGFloat(p)) }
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

private func rcChevrons(_ g: Gfx, _ x0: CGFloat, _ x1: CGFloat, _ y: CGFloat, _ strand: String?, color: NSColor = .white.alpha(0.9)) {
    let step: CGFloat = 14, r: CGFloat = 3.5
    var p = x1 - x0 < step ? (x0 + x1) / 2 : x0 + step / 2
    g.strokePath(color, 1.4) { path in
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
    g.line(x.s(b), y - 6, x.s(b), min(height, y + 160), P.bp.alpha(0.7), 1, dash: [3, 3])
    g.text("R junction", x(a) - 3, y, font: f, color: P.muted, anchor: .right)
    g.text("L junction", x.s(b) + 3, y, font: f, color: P.muted)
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
            let x0 = x.s(f.a), x1 = max(x(f.b), x0 + 1.5)
            regions.add(CGRect(x: x0, y: Self.repY + CGFloat(f.row) * (Self.repH + 2), width: x1 - x0, height: Self.repH),
                        tip: f.tip)
        }
        if let tsd = Optional(m.tsd), tsd.kind == "TSD", let up = tsd.up, let dn = tsd.down, !isDuplication {
            for s in [up, dn] where s.count == 2 {
                regions.add(CGRect(x: x.s(s[0]), y: yS - 4, width: max(2, x(s[1]) - x.s(s[0])), height: hS + 8), tip: "TSD \(tsd.len) bp")
            }
        }
        for sg in R.segments ?? [] {
            let x0 = x.s(sg.start), x1 = max(x(sg.end), x0 + 1.5)
            regions.add(CGRect(x: x0, y: yS, width: x1 - x0, height: hS), tip: segTip(R, sg),
                        copy: sg.seq.map { [("Copy segment sequence", $0)] })
        }
        // after the segments: the last region added wins the hit test
        for (k, c) in dupCopies.enumerated() {
            let sq = String(Array(m.seq)[max(0, c.0)..<min(m.len, c.1)])
            regions.add(CGRect(x: x.s(c.0), y: yS - 4, width: max(3, x(c.1) - x.s(c.0)), height: hS + 8),
                        tip: "duplicated sequence, copy \(k + 1) of 2 (\(c.1 - c.0) bp, same direction → : tandem)\n\(sq)\n\(posTxt(R, c.0)) → \(posTxt(R, c.1 - 1))",
                        copy: [("Copy duplicated sequence", sq)])
        }
        if x.gapW > 0 {
            regions.add(CGRect(x: x(x.a), y: yS - 4, width: x.gapW, height: hS + 8), tip: deletionTip)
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
        let yC: CGFloat = 118 + repBand, yLab = yS + hS + 17 + repBand
        let lab = NSFont.systemFont(ofSize: 10.5)
        // junction lines belong to the allele row only: they must not run on into the element schematic below
        modelRuler(g, m, x, 12, height: yS + hS + 6)
        g.text("allele", 4, yS + 13, font: lab, color: P.muted)
        if m.tsd.kind == "TSD", let up = m.tsd.up, let dn = m.tsd.down, !isDuplication {
            for s in [up, dn] where s.count == 2 {
                g.fill(CGRect(x: x.s(s[0]), y: yS - 4, width: max(2, x(s[1]) - x.s(s[0])), height: hS + 8), P.tsd.alpha(0.8))
            }
        }
        for sg in R.segments ?? [] {
            let x0 = x.s(sg.start), x1 = max(x(sg.end), x0 + 1.5)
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
            // genome-placed insert pieces: direction along the reference they map to (← = inverted against hs1 +)
            if sg.type == "genomic", x1 - x0 >= 8, let st = sg.genomeMap?.strand {
                rcChevrons(g, x0, x1, yS + hS / 2, st, color: sg.genomeMap?.status == "unique" ? .white.alpha(0.9) : P.fg.alpha(0.75))
            }
            if sg.type == "local", x1 - x0 >= 8, let st = sg.strand { rcChevrons(g, x0, x1, yS + hS / 2, st) }
        }
        // tandem duplication: the two copies of the duplicated reference sequence, on top of the flanks
        for c in dupCopies {
            let r = CGRect(x: x.s(c.0), y: yS - 4, width: max(3, x(c.1) - x.s(c.0)), height: hS + 8)
            g.fill(r, P.tsd); g.stroke(r, P.tsdFg, 1)
            rcChevrons(g, r.minX, r.maxX, yS + hS / 2, "+", color: P.tsdFg)
        }
        if let f = dupCopies.first, let l = dupCopies.last, dupCopies.count == 2 {
            g.text("duplicated \(f.1 - f.0) bp × 2 →→", (x.s(f.0) + x(l.1)) / 2, yLab, font: lab, color: P.tsdFg, anchor: .center)
        }
        // deletion: the reference bases this allele lacks, between the two junctions
        if x.gapW > 0 {
            let r = CGRect(x: x(x.a) + 1, y: yS + 3, width: x.gapW - 2, height: hS - 6)
            hatch(g, r, P.flank.alpha(0.35)); g.stroke(r, P.contra, 1, dash: [3, 2])
            g.text("\(x.deleted) bp deleted", r.midX, yLab, font: lab, color: P.contra, anchor: .center)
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
            let a0 = x.s(sg.start), a1 = x(sg.end), c0 = cx(cs), c1 = cx(ce)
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
            g.fill(CGRect(x: x0, y: yC + hC + 18, width: x1 - x0, height: 5), P.fg.alpha(0.7))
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
            let x0 = x.s(f.a), x1 = max(x(f.b), x0 + 1.5)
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
                rcChevrons(g, x0, x1, yy + Self.repH / 2, f.hit.strand == "-" ? "-" : "+", color: ink.alpha(0.85))
            }
        }
    }

    /// No element and a duplicated target site: the allele IS a tandem duplication (with or without a seam).
    var isDuplication: Bool { R.element == nil && m.tsd.kind == "TSD" && m.tsd.len > 0 }
    /// The two copies of the duplicated sequence in allele coordinates.
    var dupCopies: [(Int, Int)] {
        guard isDuplication, let up = m.tsd.up, let dn = m.tsd.down, up.count == 2, dn.count == 2 else { return [] }
        return [(up[0], up[1]), (dn[0], dn[1])]
    }
    var deletionTip: String {
        let segs = R.segments ?? []
        let u = segs.first { $0.type == "flank" && $0.side == "up" }?.hs1, d = segs.first { $0.type == "flank" && $0.side == "down" }?.hs1
        var t = "\(x.deleted) bp of the reference are missing on this allele (deletion): the two junctions join directly"
        if let u, let d { t += "\nhs1 \(u.contig):\(F.int(u.end + 1))-\(F.int(d.start))" }
        return t
    }
    /// Consensus position -> x on the element row (mirrored when `flip`).
    func consX(_ len: Int) -> (Int) -> CGFloat {
        let l = x.left, w = x.right - x.left, n = CGFloat(max(1, len)), f = flip
        return { c in f ? l + w - CGFloat(c) / n * w : l + CGFloat(c) / n * w }
    }

    /// Draw the model reversed (3′ left) only when MORE of the observed element lies antisense than sense along the
    /// allele: then the reversed model untwists the ribbons. A sense insertion is never drawn reversed.
    /// (The old rule also weighed how far each ribbon travels sideways; a heavily 5′-truncated SENSE L1 sits at the
    /// left of the allele while its consensus 3′ end is at the far right, so it was flipped although inserted
    /// forward: PD37590 chr10:115802225-115802229, chr12:81091797-81091794.) With equal sense and antisense bp
    /// (inversion arms of the same size) the ribbon travel decides, as before.
    static func shouldFlip(_ R: Reconstruction, _ x: XScale) -> Bool {
        guard let el = R.element, el.len > 0 else { return false }
        let l = x.left, w = x.right - x.left, n = CGFloat(el.len)
        func cost(_ flipped: Bool) -> CGFloat {
            func cx(_ c: Int) -> CGFloat { flipped ? l + w - CGFloat(c) / n * w : l + CGFloat(c) / n * w }
            var t: CGFloat = 0
            for sg in R.segments ?? [] where sg.type == "element" && sg.secondary != true && sg.observed != false && sg.element == el.name {
                guard let cs = sg.consStart, let ce = sg.consEnd else { continue }
                let a0 = x.s(sg.start), a1 = x(sg.end), c0 = cx(cs), c1 = cx(ce)
                t += abs((a0 + a1) / 2 - (c0 + c1) / 2)
                // the ribbon is twisted when the allele's left end meets the consensus end drawn on the right
                let leftEndCons = sg.strand == "-" ? c1 : c0, rightEndCons = sg.strand == "-" ? c0 : c1
                if leftEndCons > rightEndCons { t += min(a1 - a0, abs(c1 - c0)) }
            }
            return t
        }
        var sense = 0, anti = 0
        for sg in R.segments ?? [] where sg.type == "element" && sg.secondary != true && sg.observed != false && sg.element == el.name {
            if sg.strand == "-" { anti += sg.end - sg.start } else { sense += sg.end - sg.start }
        }
        if anti != sense { return anti > sense }
        let plain = cost(false)
        return plain > 0 && cost(true) < 0.8 * plain
    }
}

// MARK: - reads

private func unal(_ r: ReconRead) -> (Int, Int) {
    guard let p = r.place else { return (0, 0) }
    return p.strand == "-" ? (r.len - p.qEnd, p.qStart) : (p.qStart, r.len - p.qEnd)
}
/// Drawn extent of a placed read incl. its unaligned tails. A tail is cut where it meets an
/// unresolved gap (N placeholder of arbitrary length): projecting it across would suggest the
/// read covers, and mismatches, bases that no read built.
private func ext(_ r: ReconRead, gaps: [(Int, Int)]) -> (Int, Int) {
    let p = r.place!, u = unal(r)
    var lo = p.start - u.0, hi = p.end + u.1
    for (a, b) in gaps {
        if b <= p.start && b > lo { lo = b }
        if a >= p.end && a < hi { hi = a }
    }
    return (lo, hi)
}

/// Mates whose placements overlap on the allele are one fragment: drawn as one joined bar.
private func mateOverlap(_ a: ReconRead, _ b: ReconRead) -> (Int, Int)? {
    guard let pa = a.place, let pb = b.place else { return nil }
    let lo = max(pa.start, pb.start), hi = min(pa.end, pb.end)
    return hi > lo ? (lo, hi) : nil
}

final class ReadsPainter: Painter {
    let R: Reconstruction
    let m: ReconModel
    let x: XScale
    private struct Unit { var pair: ReconPair?; var reads: [ReconRead]; var start: Int; var end: Int; var y: CGFloat; var overlap: (Int, Int)? }
    private var units: [Unit] = []
    private let gaps: [(Int, Int)]
    private let selected: Int?
    private func ext(_ r: ReconRead) -> (Int, Int) { PearTreeReview.ext(r, gaps: gaps) }
    static let RH: CGFloat = 8, top: CGFloat = 74

    init(_ R: Reconstruction, model m: ReconModel, width W: CGFloat, selected: Int?, onClick: @escaping (Int) -> Void) {
        self.R = R; self.m = m; x = XScale(m, width: W); self.selected = selected
        gaps = (R.segments ?? []).filter { $0.type == "gap" }.map { ($0.start, $0.end) }
        super.init()
        let reads = R.reads ?? []
        var byI: [Int: ReconRead] = [:]
        for r in reads { byI[r.i] = r }
        var placedPair = Set<Int>()
        var us: [Unit] = []
        for p in R.pairs ?? [] {
            if let a = byI[p.anchor], let mt = byI[p.mate], a.place != nil, mt.place != nil {
                us.append(Unit(pair: p, reads: [a, mt], start: min(ext(a).0, ext(mt).0), end: max(ext(a).1, ext(mt).1), y: 0,
                               overlap: mateOverlap(a, mt)))
                placedPair.insert(a.i); placedPair.insert(mt.i)
            }
        }
        for r in reads where r.place != nil && !placedPair.contains(r.i) {
            us.append(Unit(pair: nil, reads: [r], start: ext(r).0, end: ext(r).1, y: 0, overlap: nil))
        }
        us.sort { $0.start < $1.start }
        let xs = x
        let pk = pack(us, start: { Double(xs.s($0.start)) }, end: { Double(xs($0.end)) }, gap: 3, maxRows: 400)
        for i in us.indices { us[i].y = Self.top + CGFloat(pk.rows[i]) * Self.RH }
        units = us
        size = CGSize(width: W, height: Self.top + CGFloat(pk.n) * Self.RH + 8)
        // hit regions: pair lines first (below), reads on top
        for u in units {
            if let p = u.pair, u.reads.count == 2 {
                let (l, r) = u.reads[0].place!.start <= u.reads[1].place!.start ? (u.reads[0], u.reads[1]) : (u.reads[1], u.reads[0])
                let x0 = x(l.place!.end), x1 = x.s(r.place!.start)
                if x1 > x0 {
                    regions.add(CGRect(x: x0, y: u.y, width: x1 - x0, height: 5),
                                tip: "\(p.kind) pair \(p.sample) · \(p.status)\(p.span.map { " · span \($0) bp" } ?? "")\n\(pairTxt[p.status] ?? "")")
                }
            }
            for rd in u.reads {
                let pl = rd.place!
                let x0 = x.s(pl.start), x1 = max(x(pl.end), x0 + 1)
                let i = rd.i
                regions.add(CGRect(x: x0, y: u.y - 1, width: x1 - x0, height: 7), tip: readTip(rd, u),
                            action: { onClick(i) }, copy: [("Copy read sequence", rd.seq)])
                if let sp = pl.split {
                    let s0 = x.s(sp.start), s1 = max(x(sp.end), s0 + 1)
                    regions.add(CGRect(x: s0, y: u.y - 1, width: s1 - s0, height: 7),
                                tip: "split part of \(rd.role) read \(rd.sample): read \(sp.qStart)-\(sp.qEnd) → allele \(sp.start)-\(sp.end) (\(sp.strand)), \(F.pct(sp.identity))",
                                action: { onClick(i) })
                }
            }
            if let ov = u.overlap {       // the overlap belongs to both mates: its own tip, click = the anchor read
                let i = u.reads[0].i
                regions.add(CGRect(x: x.s(ov.0), y: u.y - 1, width: max(1, x(ov.1) - x.s(ov.0)), height: 7),
                            tip: "mates overlap \(ov.1 - ov.0) bp (allele \(ov.0)-\(ov.1)): one fragment, drawn joined\n" +
                                readTip(u.reads[0], u) + "\n" + readTip(u.reads[1], u), action: { onClick(i) })
            }
        }
        if let cov = R.coverage, !cov.isEmpty { regions.add(CGRect(x: x.left, y: 30, width: x.right - x.left, height: 38), tip: nil) }
        for d in R.disagree ?? [] {
            regions.add(CGRect(x: x.s(d.pos) - 1.5, y: 30, width: 3, height: 38),
                        tip: "allele \(d.pos) (\(posTxt(R, d.pos))): model \(d.model), reads \(d.alt.sorted { $0.key < $1.key }.map { "\($0.key)×\($0.value)" }.joined(separator: " ")) of \(d.cov)")
        }
    }

    private func readTip(_ rd: ReconRead, _ u: Unit) -> String {
        let p = rd.place!
        let un = unal(rd)
        let nx = p.ops.filter { $0.op == "X" }.count, ni = p.ops.filter { $0.op == "I" }.count, nd = p.ops.filter { $0.op == "D" }.count
        return "\(rd.role) · \(rd.side) side · \(rd.sample) · r\(rd.r12.display) · \(rd.len) bp\n" +
            "allele \(p.start)-\(p.end) (\(posTxt(R, p.start)) → \(posTxt(R, p.end - 1))) on \(p.strand)\n" +
            "identity \(F.pct(p.identity)) · \(nx) mismatches · \(ni) insertions · \(nd) deletions" +
            (un.0 > 0 || un.1 > 0 ? " · unaligned \(un.0) bp left / \(un.1) bp right" : "") +
            (p.lowQ.map { "\ngrey \($0[0])-\($0[1]): read after a long homopolymer (dephasing noise), \(p.lowQOps?.count ?? 0) differences not counted" } ?? "") +
            (u.pair.map { "\npair: \($0.status)\($0.span.map { ", span \($0) bp" } ?? "")" } ?? "") + "\n(click: alignment)"
    }

    override func draw(_ g: Gfx, dirty: CGRect) {
        if dirty.minY < Self.top {
            modelRuler(g, m, x, 12, height: size.height)
            for sg in R.segments ?? [] {
                let x0 = x.s(sg.start), x1 = max(x(sg.end), x0 + 1)
                let r = CGRect(x: x0, y: 20, width: x1 - x0, height: 5)
                if sg.type == "element" && sg.observed == false { hatch(g, r, segColor(sg)) }
                else if sg.type == "gap" {   // N placeholder: no read built it, its length is arbitrary
                    g.stroke(r, P.fg, 1, dash: [2, 2])
                } else { g.fill(r, segColor(sg)) }
            }
            if x.gapW > 0 {      // deletion: the reference bases the allele lacks; reads crossing it are drawn split
                g.stroke(CGRect(x: x(x.a) + 1, y: 20, width: x.gapW - 2, height: 5), P.contra, 1, dash: [3, 2])
                g.fill(CGRect(x: x(x.a), y: Self.top - 4, width: x.gapW, height: size.height - Self.top + 4), P.contra.alpha(0.05))
                g.text("\(x.deleted) bp deleted", x(x.a) + x.gapW / 2, 12, font: .systemFont(ofSize: 9.5), color: P.contra, anchor: .center)
            }
            if let cov = R.coverage, !cov.isEmpty {
                let mx = CGFloat(max(1, cov.max() ?? 1))
                let step = max(1, Int(Double(cov.count) / Double(size.width * 1.5)))
                let path = CGMutablePath()
                path.move(to: CGPoint(x: x(0), y: 66))
                var i = 0
                while i < cov.count { path.addLine(to: CGPoint(x: x.s(i), y: 66 - CGFloat(cov[i]) / mx * 34)); i += step }
                path.addLine(to: CGPoint(x: x(cov.count), y: 66)); path.closeSubpath()
                g.ctx.setFillColor(P.rdDisc.alpha(0.35).cgColor); g.ctx.addPath(path); g.ctx.fillPath()
                g.ctx.setStrokeColor(P.rdClip.cgColor); g.ctx.setLineWidth(0.8); g.ctx.addPath(path); g.ctx.strokePath()
                g.text("cov ≤\(Int(mx))", 4, 40, font: .systemFont(ofSize: 10.5), color: P.muted)
            }
            for d in R.disagree ?? [] { g.line(x.s(d.pos), 30, x.s(d.pos), 68, P.contra, 1.5) }
        }
        let RH = Self.RH
        for u in units where u.y + RH >= dirty.minY && u.y - 2 <= dirty.maxY {
            let y = u.y
            let isSel = selected != nil && u.reads.contains { $0.i == selected }
            if let p = u.pair, u.reads.count == 2 {
                let (l, r) = u.reads[0].place!.start <= u.reads[1].place!.start ? (u.reads[0], u.reads[1]) : (u.reads[1], u.reads[0])
                if x.s(r.place!.start) > x(l.place!.end) {
                    let ok = p.status == "ok"
                    g.line(x(l.place!.end), y + 2.5, x.s(r.place!.start), y + 2.5, ok ? P.rdDisc : P.contra, ok ? 1 : 1.4)
                }
            }
            if let ov = u.overlap {
                // joined fragment: one bar over both mates (anchor colour), the overlap marked when selected
                let a = u.reads[0], b = u.reads[1]
                let lo = min(a.place!.start, b.place!.start), hi = max(a.place!.end, b.place!.end)
                for rd in u.reads { drawTails(g, rd, y) }
                fillBar(g, lo, hi, y, P.readColor(a.role))
                if isSel {
                    let o = CGRect(x: x.s(ov.0), y: y - 1.5, width: max(1.5, x(ov.1) - x.s(ov.0)), height: 8)
                    g.fill(o, P.rdPolyA); g.stroke(o, P.card, 0.8)
                }
                for rd in u.reads {
                    if rd.place!.strand == "-" {
                        let p = rd.place!
                        g.stroke(CGRect(x: x.s(p.start), y: y, width: max(1, x(p.end) - x.s(p.start)), height: 5), P.contra, 1.2, dash: [2, 1])
                    }
                    drawLowQ(g, rd, y); drawOps(g, rd, y); drawSplit(g, rd, y)
                }
            } else {
                for rd in u.reads {
                    drawTails(g, rd, y)
                    let p = rd.place!
                    let x0 = x.s(p.start), x1 = max(x(p.end), x0 + 1)
                    let bar = CGRect(x: x0, y: y, width: x1 - x0, height: 5)
                    fillBar(g, p.start, p.end, y, P.readColor(rd.role))
                    if p.strand == "-" { g.stroke(bar, P.contra, 1.2, dash: [2, 1]) }
                    drawLowQ(g, rd, y); drawOps(g, rd, y); drawSplit(g, rd, y)
                }
            }
            if isSel {
                let r = CGRect(x: x.s(u.start) - 2, y: y - 2.5, width: x(u.end) - x.s(u.start) + 4, height: 10)
                g.stroke(r, P.fg, 1)
            }
        }
    }

    /// A read (or joined fragment) bar. Across a deletion gap it is two pieces joined by a thin line: the read holds
    /// the bases on both sides and none of the missing ones.
    private func fillBar(_ g: Gfx, _ lo: Int, _ hi: Int, _ y: CGFloat, _ c: NSColor) {
        if x.gapW > 0 && lo < x.a && hi > x.b {
            g.fill(CGRect(x: x.s(lo), y: y, width: max(1, x(x.a) - x.s(lo)), height: 5), c)
            g.fill(CGRect(x: x.s(x.b), y: y, width: max(1, x(hi) - x.s(x.b)), height: 5), c)
            g.line(x(x.a), y + 2.5, x.s(x.b), y + 2.5, c, 1)
        } else {
            g.fill(CGRect(x: x.s(lo), y: y, width: max(1, x(hi) - x.s(lo)), height: 5), c)
        }
    }

    /// Unaligned read ends: the read says something else than the allele there (red).
    private func drawTails(_ g: Gfx, _ rd: ReconRead, _ y: CGFloat) {
        let p = rd.place!, e = ext(rd)
        let x0 = x.s(p.start), x1 = max(x(p.end), x0 + 1)
        let c = P.contra.alpha(0.55), grey = P.muted.alpha(0.45)
        let lq = p.lowQ ?? [0, 0]
        if e.0 < p.start { g.fill(CGRect(x: x.s(e.0), y: y + 1, width: max(1, x0 - x.s(e.0)), height: 3), lq[1] > lq[0] && lq[0] <= p.start && lq[1] >= p.start ? grey : c) }
        if e.1 > p.end { g.fill(CGRect(x: x1, y: y + 1, width: max(1, x(e.1) - x1), height: 3), lq[1] > lq[0] && lq[1] >= p.end && lq[0] <= p.end ? grey : c) }
    }

    /// Bases read after a long homopolymer (ReadPlacement.lowQ): grey, their differences not drawn.
    private func drawLowQ(_ g: Gfx, _ rd: ReconRead, _ y: CGFloat) {
        guard let lq = rd.place?.lowQ, lq.count == 2, lq[1] > lq[0] else { return }
        let r = CGRect(x: x.s(lq[0]), y: y, width: max(1, x(lq[1]) - x.s(lq[0])), height: 5)
        g.fill(r, P.card.alpha(0.72)); g.stroke(r, P.muted, 0.6)
    }

    /// Mismatches / insertions / deletions against the allele: red.
    private func drawOps(_ g: Gfx, _ rd: ReconRead, _ y: CGFloat) {
        let p = rd.place!
        let bw = max(1.2, x(p.start + 1) - x.s(p.start))
        for o in p.ops {
            switch o.op {
            case "X": g.fill(CGRect(x: x.s(o.pos), y: y - 0.5, width: bw, height: 6), P.contra)
            case "I": g.fill(CGRect(x: x.s(o.pos) - 0.6, y: y - 1.5, width: 1.6, height: 8), P.contra)
            default: g.fill(CGRect(x: x.s(o.pos), y: y + 1.8, width: max(1, x(o.pos + o.bases.count) - x.s(o.pos)), height: 1.4), P.contra)
            }
        }
    }

    private func drawSplit(_ g: Gfx, _ rd: ReconRead, _ y: CGFloat) {
        let p = rd.place!
        guard let sp = p.split else { return }
        let x0 = x.s(p.start), x1 = max(x(p.end), x0 + 1)
        let s0 = x.s(sp.start), s1 = max(x(sp.end), s0 + 1)
        let r = CGRect(x: s0, y: y, width: s1 - s0, height: 5)
        g.fill(r, P.readColor(rd.role).alpha(0.65))
        if sp.strand == "-" { g.stroke(r, P.contra, 1.2, dash: [2, 1]) }
        g.line((x0 + x1) / 2, y + 2.5, (s0 + s1) / 2, y + 2.5, P.rdDisc, 1, dash: [1, 2])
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
        case "element": return segColor(sg).alpha(famOf(sg.element) == "SVA" ? 0.35 : 0.2)
        case "polyA": return P.polyA.alpha(0.16)
        case "unmatched", "genomic", "local", "ltr": return segColor(sg).alpha(0.25)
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
                if mm { g.fill(cell, P.contra) } else if let b = bg(i) { g.fill(cell, b) }
                if missing[i] != nil { g.fill(CGRect(x: xx, y: y, width: 2, height: Self.lineH), P.contra) }
                let col: NSColor = mm ? .white : (segAt[i]?.type == "flank" || prov[i] == "inferred") ? P.muted : P.fg
                g.text(String(base), xx, y + 12, font: mm ? bold : font, color: col)
                if dis[i] != nil { g.strokePath(P.contra, 1) { p in
                    p.move(to: CGPoint(x: xx, y: y + 14.5)); p.addLine(to: CGPoint(x: xx + cw / 2, y: y + 15.5)); p.addLine(to: CGPoint(x: xx + cw, y: y + 14.5))
                } }
                // consensus row
                if let c {
                    let txt = c == "-" ? "^" : mm ? String(c) : "·"
                    g.text(txt, xx, y + Self.lineH + 12, font: (c == "-" || mm) ? bold : font,
                           color: c == "-" ? P.contra : mm ? P.contra : P.muted)
                }
                if dis[i] != nil { g.text("*", xx, y + 2 * Self.lineH + 12, font: bold, color: P.contra) }
            }
        }
    }
}

// MARK: - page

/// The reconstruction cards (no scroll view of their own: they are a section of the single locus view).
struct ReconstructSections: View {
    @Bindable var model: DocumentModel
    let R: Reconstruction
    let width: CGFloat
    /// Reference RepeatMasker records around the site (hs1; the locus' 40 kb + 400 bp views), drawn on the flanks.
    var rmsk: [RmskHit] = []

    var body: some View {
        let w = max(500, width - 52)
        if let err = R.error {
            Card(title: "Reconstruction") { NA(text: err) }
        } else if let m = R.model {
            Card(title: "Structure of the reconstructed allele") {
                StructureLegend()
                PainterHost(painter: StructurePainter(R, model: m, width: w, rmsk: rmsk))
            }.id("rc-structure")
            ReadsCard(model: model, R: R, m: m, width: w).id("rc-reads")
            SummaryCard(R: R, m: m).id("rc-summary")
            BasesCard(R: R, m: m).id("rc-bases")
            SegmentsCard(R: R, m: m).id("rc-segments")
            PairsCard(R: R).id("rc-pairs")
            ContigsCard(R: R).id("rc-contigs")
        } else {
            Card(title: "Reconstruction") { NA(text: "no allele model") }
        }
    }
}

private struct StructureLegend: View {
    var body: some View {
        FlowLayout(spacing: 12) {
            Swatch(color: P.flank, label: "hs1 flank")
            Swatch(color: P.elL1, label: "L1 / L1Md"); Swatch(color: P.elAlu, label: "Alu / B1"); Swatch(color: P.elSVA, label: "SVA")
            Swatch(color: P.elB2, label: "B2"); Swatch(color: P.provirus, label: "retroviral LTR / ERV (HIV-1, vector, HERV-K, IAP, ETn, MuLV)")
            Swatch(color: P.elL1, label: "consensus-inferred (not observed)", dashed: true)
            Swatch(color: P.polyA, label: "poly-A/T"); Swatch(color: P.unmapped, label: "unmapped")
            Swatch(color: P.genomeUnique, label: "genome elsewhere, unique")
            Swatch(color: P.genomeMulti, label: "genome elsewhere, non-unique")
            Swatch(color: P.fg, label: "unresolved gap (N placeholder)", dashed: true)
            Swatch(color: P.tsd, label: "duplicated sequence (tandem duplication: both copies)")
            Swatch(color: P.contra, label: "deleted reference bases", dashed: true)
            Muted("chevrons = element 5′→3′ (poly-A →, poly-T ←); on green = direction along the reference it maps to (← = inverted) · crossed ribbons = opposite orientation to the element model as drawn (the model is drawn reversed, 3′ left, when that untangles them)")
        }
    }
}

private let evIcon: [String: String] = ["inversion": "⇄", "duplication": "⧉", "rearrangement": "↺", "deletion": "✂", "transduction": "⇢",
                                        "truncation5": "◁", "full5": "◀", "end3": "▷", "polyA": "A", "tsd": "⊓", "deletion_site": "⊔",
                                        "unresolved": "?", "conflict": "⚠", "filler": "∗", "second_element": "+", "no_element": "∅",
                                        "ltr": "⊂"]
private func evColor(_ t: String) -> Color? {
    switch t {
    case "inversion", "duplication", "rearrangement", "deletion", "transduction", "second_element": return Color(P.fg)
    case "ltr": return Color(P.provirus)
    case "conflict", "no_element", "unresolved", "filler": return Color(P.contra)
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
            else if let l = R.ltr { Pill(text: "\(l.label) · \(l.name)", bg: P.provirus) }
            else { Pill(text: "no young-element match", bg: P.contra) }
            if let l = R.ltr, el != nil { Pill(text: "+ \(l.name)", bg: P.provirus) }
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
                    if c?.merged == true { Pill(text: "fully reconstructed — \(c?.how ?? "")", bg: P.rdClip) }
                    else { Pill(text: "not closed: middle inferred", bg: P.muted, help: "the middle is consensus-inferred (hatched) or an N gap") }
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
                             bg: d.base == d.cons ? P.line2 : P.contra, help: d.note)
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
                if x.closed { Pill(text: "reached the far flank", bg: P.rdClip) }
                ForEach(Array(x.readthrough.enumerated()), id: \.offset) { _, t in
                    Pill(text: "\(t.anchored ? "read through" : "joined across") the poly-\(t.base): \(t.tailLen) bp from \(t.reads)/\(t.crossing) reads" +
                         (t.guide.map { " (\($0.element) \(($0.cons.first ?? 0) + 1)-\($0.cons.last ?? 0), \(Int(($0.identity * 100).rounded()))%)" } ?? ""),
                         bg: P.muted,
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
        let painter = ReadsPainter(R, model: m, width: width, selected: model.selectedRead) { [weak model] i in
            model?.selectedRead = model?.selectedRead == i ? nil : i
        }
        Card(title: "Reads on the reconstructed allele (\(reads.count - unplaced) placed\(unplaced > 0 ? ", \(unplaced) not placed" : ""))") {
            FlowLayout(spacing: 12) {
                Muted("supports the allele:")
                Swatch(color: P.rdClip, label: "junction (clip) read"); Swatch(color: P.rdMate, label: "mate")
                Swatch(color: P.rdDisc, label: "discordant anchor"); Swatch(color: P.rdPolyA, label: "poly-A read")
                Muted("· overlapping mates are drawn joined as one fragment")
            }
            FlowLayout(spacing: 12) {
                Muted("contradicts the allele:")
                Swatch(color: P.contra, label: "mismatch / insertion / deletion")
                Swatch(color: P.contra.alpha(0.55), label: "read part that does not align (cut at a gap)")
                Swatch(color: P.contra, label: "read on − (wrong orientation)", dashed: true)
                Muted("· red line between mates = pair does not fit")
            }
            ScrollPainterHost(painter: painter, maxHeight: 620)
                .frame(height: min(620, painter.size.height))
                .overlay(RoundedRectangle(cornerRadius: 4).strokeBorder(Color(P.line2)))
            if let i = model.selectedRead, let rd = reads.first(where: { $0.i == i }) {
                let mate = partner(of: rd, reads)
                if let mate, let ov = mateOverlap(rd, mate) {
                    let lo = min(rd.place!.start, mate.place!.start), hi = max(rd.place!.end, mate.place!.end)
                    Text("Joined fragment \(rd.sample): allele \(lo)-\(hi) (\(hi - lo) bp); the mates overlap \(ov.1 - ov.0) bp at allele \(ov.0)-\(ov.1) (underlined below)")
                        .font(.system(size: 12, weight: .semibold))
                    ReadDetail(R: R, rd: rd, overlap: ov)
                    ReadDetail(R: R, rd: mate, overlap: ov)
                } else {
                    ReadDetail(R: R, rd: rd, overlap: nil)
                }
            } else {
                Muted("click a read for its alignment to the reconstructed allele")
            }
        }
    }
    private func partner(of rd: ReconRead, _ reads: [ReconRead]) -> ReconRead? {
        for p in R.pairs ?? [] {
            if p.anchor == rd.i { return reads.first { $0.i == p.mate && $0.place != nil } }
            if p.mate == rd.i { return reads.first { $0.i == p.anchor && $0.place != nil } }
        }
        return nil
    }
}

/// Segment under each allele position (for the junction colours of a read's alignment).
private func segmentLookup(_ R: Reconstruction) -> (Int) -> ReconSegment? {
    let segs = (R.segments ?? []).sorted { $0.start < $1.start }
    return { pos in
        var best: ReconSegment? = nil
        for sg in segs where sg.start <= pos && pos < sg.end { if best == nil || sg.type == "element" { best = sg } }
        return best
    }
}

/// A read's alignment to the allele with every column tinted by WHERE it lies: outside the junction (flank,
/// grey) or inside (element red / poly-A black / unmapped purple / genome green). Mismatch and gap columns
/// are red; columns shared with the overlapping mate are underlined.
private func readAlignmentAttributed(R: Reconstruction, p: ReadPlacement, overlap: (Int, Int)?, width: Int = 100) -> AttributedString {
    let qa = Array(p.aln.q), ra = Array(p.aln.r), ma = Array(p.aln.m)
    let L = min(qa.count, ra.count)
    let seg = segmentLookup(R)
    var pos = [Int](repeating: p.start, count: L)
    var cur = p.start
    for i in 0..<L { pos[i] = cur; if ra[i] != "-" { cur += 1 } }
    let desc = p.strand == "-"
    var qp = desc ? p.qEnd : p.qStart + 1
    var rp = p.start + 1
    let nw = String(max(qp + L, rp + L)).count + 1
    func pad(_ v: Int) -> String { String(repeating: " ", count: max(0, nw - String(v).count)) + String(v) }
    let font = Font.system(size: 11.5, design: .monospaced), bold = Font.system(size: 11.5, weight: .bold, design: .monospaced)
    var out = AttributedString()
    func plain(_ s: String) { var a = AttributedString(s); a.font = font; a.foregroundColor = .secondary; out += a }
    func cols(_ chars: [Character], _ a: Int, _ b: Int, tint: Bool) {
        for i in a..<b {
            var s = AttributedString(String(i < chars.count ? chars[i] : " "))
            let bad = qa[i] == "-" || ra[i] == "-" || qa[i].uppercased() != ra[i].uppercased()
            s.font = bad ? bold : font
            if tint, let sg = seg(pos[i]) {
                let c = segColor(sg)
                s.backgroundColor = Color(c.alpha(sg.type == "flank" ? 0.22 : sg.type == "polyA" ? 0.2 : 0.3))
            }
            if bad { s.foregroundColor = Color(P.contra) }
            if let ov = overlap, pos[i] >= ov.0, pos[i] < ov.1 { s.underlineStyle = .single }
            out += s
        }
    }
    var a = 0
    while a < L {
        let b = min(L, a + width)
        let qn = qa[a..<b].filter { $0 != "-" }.count, rn = ra[a..<b].filter { $0 != "-" }.count
        let qE = desc ? qp - qn + 1 : qp + qn - 1, rE = rp + rn - 1
        plain("read  \(pad(qp)) "); cols(qa, a, b, tint: true); plain(" \(qE)\n")
        plain("      \(String(repeating: " ", count: nw)) "); cols(Array(String(ma).padding(toLength: L, withPad: " ", startingAt: 0)), a, b, tint: false); plain("\n")
        plain("allele\(pad(rp)) "); cols(ra, a, b, tint: true); plain(" \(rE)\n\n")
        qp = desc ? qE - 1 : qE + 1; rp = rE + 1
        a = b
    }
    return out
}

private struct ReadPart: Identifiable { let id: Int; let name: String; let color: NSColor; let bp: Int; let inside: Bool }

private struct ReadDetail: View {
    let R: Reconstruction
    let rd: ReconRead
    let overlap: (Int, Int)?

    /// Consecutive stretches of the aligned read by the allele segment they lie on.
    private func parts(_ p: ReadPlacement) -> [ReadPart] {
        let seg = segmentLookup(R)
        var out: [ReadPart] = []
        var pos = p.start
        for c in p.aln.r where c != "-" {
            if let sg = seg(pos) {
                let nm = segName(sg)
                if let l = out.last, l.name == nm { out[out.count - 1] = ReadPart(id: l.id, name: nm, color: l.color, bp: l.bp + 1, inside: l.inside) }
                else { out.append(ReadPart(id: out.count, name: nm, color: segColor(sg), bp: 1, inside: sg.type != "flank")) }
            }
            pos += 1
        }
        return out
    }

    var body: some View {
        if let p = rd.place {
            let u = unal(rd)
            let ps = parts(p)
            let nIn = ps.filter(\.inside).reduce(0) { $0 + $1.bp }, nOut = ps.filter { !$0.inside }.reduce(0) { $0 + $1.bp }
            VStack(alignment: .leading, spacing: 3) {
                HStack(spacing: 4) {
                    Text("\(rd.role) \(rd.sample) r\(rd.r12.display) (\(rd.side) side)").font(.system(size: 12, weight: .bold))
                    Text("→ allele \(p.start)-\(p.end) on \(p.strand), identity \(F.pct(p.identity))").font(.system(size: 12))
                    CopyButton(label: "copy read") { rd.seq }
                }
                FlowLayout(spacing: 10) {
                    Text("\(nOut) bp outside the junction · \(nIn) bp inside:").font(.system(size: 11.5, weight: .semibold))
                    ForEach(ps) { part in Swatch(color: part.color, label: "\(part.name) \(part.bp) bp") }
                    if u.0 > 0 || u.1 > 0 {
                        Text("· \(u.0 + u.1) bp of the read do not align (\(u.0) left / \(u.1) right)")
                            .font(.system(size: 11.5, weight: .semibold)).foregroundStyle(Color(P.contra))
                    }
                }
                ScrollView(.horizontal) {
                    Text(readAlignmentAttributed(R: R, p: p, overlap: overlap)).textSelection(.enabled).fixedSize().padding(.vertical, 2)
                }
                .contextMenu { Button("Copy alignment") { copyToPasteboard("\(p.aln.q)\n\(p.aln.m)\n\(p.aln.r)") } }
                if p.strand != "-", u.0 > 0 || u.1 > 0 {
                    let s = Array(rd.seq)
                    if u.0 > 0 { unalignedLine("read bases before the alignment (\(u.0) bp)", String(s[0..<min(s.count, p.qStart)])) }
                    if u.1 > 0 { unalignedLine("read bases after the alignment (\(u.1) bp)", String(s[min(s.count, p.qEnd)...])) }
                }
                if let sp = p.split {
                    Text("split part: read \(sp.qStart)-\(sp.qEnd) → allele \(sp.start)-\(sp.end) (\(sp.strand)), \(F.pct(sp.identity))").font(.system(size: 11.5))
                }
            }
        } else { NA(text: "not placed on the model") }
    }

    private func unalignedLine(_ k: String, _ seq: String) -> some View {
        VStack(alignment: .leading, spacing: 1) {
            Muted(k + " — not on the reconstructed allele:")
            Text(seq).font(.system(size: 11.5, design: .monospaced)).foregroundStyle(Color(P.contra)).textSelection(.enabled)
                .fixedSize(horizontal: false, vertical: true)
        }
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
                Swatch(color: P.contra, label: "base ≠ consensus (cons row shows the consensus base)")
                Muted("grey / lower case = consensus-inferred, no read · background = segment colour of the structure panel")
                HStack(spacing: 3) { Text("^").foregroundStyle(Color(P.contra)).bold(); Muted("base absent from the consensus") }
                Swatch(color: P.contra, label: "consensus bases missing next to it (left bar)")
                HStack(spacing: 3) { Text("*").foregroundStyle(Color(P.contra)).bold(); Muted("≥30% of the reads disagree") }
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
                             bg: it.p.status == "ok" ? P.rdClip : P.contra, help: pairTxt[it.p.status])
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
            if let cf = c?.conflict { Text(cf).foregroundStyle(Color(P.contra)).fontWeight(.semibold) }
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
