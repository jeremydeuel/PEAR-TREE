// A balanced SV proven by its two breakpoints (two loci of the list in the same tips, PTModels.BalancedSV):
// summary card with the rearrangement graph — reference on top, the derived arrangement below, ribbons between.
import AppKit
import SwiftUI
import PTBase
import PTModels

/// Reference segments (top) vs the derived chromosome(s) (bottom). A translocation puts the two chromosomes side
/// by side; an inversion is one row. Breakpoints are clickable (open that locus).
final class RearrangementPainter: Painter {
    private struct Placed {
        var piece: SVStructure.Piece
        var x0: CGFloat, x1: CGFloat, y: CGFloat
    }
    private struct Mark { var x: CGFloat; var y: CGFloat; var n: Int; var id: String; var current: Bool }
    private struct JLabel { var x: CGFloat; var y: CGFloat; var text: String }

    private let pair: BalancedSVPair
    private let st: SVStructure
    private var names: [(String, CGFloat, CGFloat, Bool)] = []          // text, x, baseline, right-anchored
    private var ref: [[Placed]] = []
    private var der: [[Placed]] = []
    private var marks: [Mark] = []
    private var jlabels: [JLabel] = []
    private var ribbons = false
    private let h: CGFloat = 16
    private let font = NSFont.systemFont(ofSize: 10.5)
    private let mono = NSFont.monospacedDigitSystemFont(ofSize: 10.5, weight: .regular)

    init(pair: BalancedSVPair, current: String?, width: CGFloat, open: @escaping (String) -> Void) {
        self.pair = pair
        st = SVStructure(pair)
        super.init()
        let W = max(520, width)
        let twoCols = pair.kind == .translocation
        let gutter: CGFloat = twoCols ? 0 : 104
        let colGap: CGFloat = 36
        let nCols: CGFloat = twoCols ? 2 : 1
        let colW = (W - gutter - 8 - (nCols - 1) * colGap) / nCols
        func place(_ row: SVStructure.Row, x: CGFloat, y: CGFloat) -> [Placed] {
            // the segment between the breakpoints gets more room than a flank
            let wts = row.pieces.map { st.segments[$0.segment].tone == 1 && !twoCols ? 2.2 : 1.0 }
            let total = wts.reduce(0, +)
            var out: [Placed] = [], xx = x
            for (p, wt) in zip(row.pieces, wts) {
                let w = colW * CGFloat(wt / total)
                out.append(Placed(piece: p, x0: xx, x1: xx + w, y: y)); xx += w
            }
            return out
        }
        let top: CGFloat = twoCols ? 32 : 20            // breakpoint labels (and the column names) above the reference
        let yRef = top
        let yDer = yRef + h + 16 + 44                    // segment labels, then the ribbons
        for (i, row) in st.reference.enumerated() {
            let x = gutter + CGFloat(twoCols ? i : 0) * (colW + colGap)
            ref.append(place(row, x: x, y: yRef))
            if twoCols { names.append((row.name, x, yRef - 18, false)) } else { names.append((row.name, gutter - 8, yRef + 12, true)) }
        }
        ribbons = pair.kind != .exchange
        var bottom = yDer
        for (i, row) in st.derived.enumerated() {
            let x = gutter + CGFloat(twoCols ? i : 0) * (colW + colGap)
            let y = yDer + (twoCols ? 0 : CGFloat(i) * (h + 30))
            der.append(place(row, x: x, y: y))
            if twoCols { names.append((row.name, x, y + h + 28, false)) } else { names.append((row.name, gutter - 8, y + 12, true)) }
            bottom = max(bottom, y)
        }
        size = CGSize(width: W, height: bottom + h + (twoCols ? 36 : 22))

        // breakpoints on the reference: the boundary behind the first segment of each chromosome (and, on one
        // chromosome, behind the middle segment) -> the two loci
        let lastOfA = 0, lastOfB = twoCols ? 2 : 1
        for row in ref {
            for p in row.dropLast() {
                let m = p.piece.segment == lastOfA ? (1, pair.a) : p.piece.segment == lastOfB ? (2, pair.b) : nil
                guard let (n, mem) = m else { continue }
                marks.append(Mark(x: p.x1, y: p.y, n: n, id: mem.id, current: mem.id == current))
                let tip = "breakpoint \(n): \(mem.id)" + (mem.id == current ? " (this locus)" : " — click to open")
                    + (mem.breakpoint.notes.isEmpty ? "" : "\n" + mem.breakpoint.notes.joined(separator: "; "))
                let id = mem.id
                regions.add(CGRect(x: p.x1 - 70, y: p.y - 16, width: 140, height: h + 20), tip: tip,
                            action: mem.id == current ? nil : { open(id) }, copy: [("Copy locus id", mem.id)])
            }
        }
        // junctions of the derived rows: which two reference bases are now neighbours
        func edge(_ p: SVStructure.Piece, leading: Bool) -> String {
            let s = st.segments[p.segment]
            let v = (leading != p.reversed) ? s.from : s.to
            return v.map { "\(BalancedSV.bare(s.contig)):\(F.int($0))" } ?? "\(BalancedSV.bare(s.contig)) end"
        }
        var j = 0
        for row in der {
            for (l, r) in zip(row, row.dropFirst()) {
                j += 1
                let text = "\(edge(l.piece, leading: false)) | \(edge(r.piece, leading: true))"
                jlabels.append(JLabel(x: l.x1, y: l.y, text: text))
                regions.add(CGRect(x: l.x1 - 80, y: l.y - 4, width: 160, height: h + 20),
                            tip: "junction \(j): \(edge(l.piece, leading: false)) is joined to \(edge(r.piece, leading: true))"
                                + (r.piece.reversed || l.piece.reversed ? " (one side reverse-complemented)" : "")
                                + "\nread across at BOTH breakpoints (\(pair.a.id) and \(pair.b.id))",
                            copy: [("Copy junction", text)])
            }
        }
        for row in ref + der {
            for p in row {
                let s = st.segments[p.piece.segment]
                regions.add(CGRect(x: p.x0, y: p.y, width: p.x1 - p.x0, height: h),
                            tip: "\(s.contig) \(s.from.map { F.int($0) } ?? "…")–\(s.to.map { F.int($0) } ?? "…")"
                                + (p.piece.reversed ? " — reverse-complemented in this clone" : ""))
            }
        }
    }

    private func color(_ p: SVStructure.Piece) -> NSColor { st.segments[p.segment].tone == 1 ? P.genomeUnique : P.flank }

    override func draw(_ g: Gfx, dirty: CGRect) {
        for (t, x, y, right) in names { g.text(t, x, y, font: font, color: P.muted, anchor: right ? .right : .left) }
        // ribbons: each reference segment to where it sits in the derived arrangement (crossed when reversed)
        if ribbons {
            let refFlat = ref.flatMap { $0 }
            for d in der.flatMap({ $0 }) {
                guard let r = refFlat.first(where: { $0.piece.segment == d.piece.segment }) else { continue }
                let y0 = r.y + h + 15, y1 = d.y - 2
                let (a, b) = d.piece.reversed ? (d.x1, d.x0) : (d.x0, d.x1)
                g.fillPath(color(d.piece).alpha(0.16)) { p in
                    p.move(to: CGPoint(x: r.x0 + 1, y: y0)); p.addLine(to: CGPoint(x: r.x1 - 1, y: y0))
                    p.addLine(to: CGPoint(x: b + (d.piece.reversed ? 1 : -1), y: y1))
                    p.addLine(to: CGPoint(x: a + (d.piece.reversed ? -1 : 1), y: y1)); p.closeSubpath()
                }
            }
        }
        for row in ref {
            for p in row {
                g.arrow(p.x0 + 1, p.x1 - 1, p.y, h, strand: "+", color(p.piece))
                g.text(st.segments[p.piece.segment].label, (p.x0 + p.x1) / 2, p.y + h + 11, font: mono, color: P.muted, anchor: .center)
            }
        }
        for row in der {
            for p in row {
                g.arrow(p.x0 + 1, p.x1 - 1, p.y, h, strand: p.piece.reversed ? "-" : "+", color(p.piece),
                        outline: p.piece.reversed ? P.bp : nil)
            }
        }
        for m in marks {
            let c = m.current ? P.accent : P.bp
            g.line(m.x, m.y - 4, m.x, m.y + h + 3, c, m.current ? 2 : 1.4, dash: m.current ? nil : [3, 2])
            g.text("\(m.n == 1 ? "①" : "②") \(m.id)", m.x, m.y - 7, font: mono, color: c, anchor: .center, bold: m.current)
        }
        for jl in jlabels {
            g.line(jl.x, jl.y - 3, jl.x, jl.y + h + 3, P.bad, 1.6)
            g.text(jl.text, jl.x, jl.y + h + 14, font: mono, color: P.fg, anchor: .center)
        }
    }
}

/// The summary of one balanced SV: what it is, the graph, the two breakpoints (click to open), the tips.
struct BalancedSVCard: View {
    @Bindable var model: DocumentModel
    let pair: BalancedSVPair
    /// the locus the page shows (nil on the overview page)
    let current: String?
    let width: CGFloat

    var body: some View {
        let n = pair.sharedCarriers.count
        Card(title: "\(pair.kind.title) \(pair.name) — both breakpoints found in the same \(n == 1 ? "colony" : "\(n) colonies")") {
            Text(SVStructure(pair).summary + ".").font(.system(size: 12)).textSelection(.enabled)
                .fixedSize(horizontal: false, vertical: true)
            PainterHost(painter: RearrangementPainter(pair: pair, current: current, width: max(420, width - 40) - 24) { [weak model] id in
                model?.open(id)
            })
            Grid(alignment: .leadingFirstTextBaseline, horizontalSpacing: 8, verticalSpacing: 3) {
                row(1, pair.a)
                row(2, pair.b)
            }
            HStack(alignment: .firstTextBaseline, spacing: 5) {
                Text(n == 1 ? "colony" : "colonies").font(.system(size: 11)).foregroundStyle(.secondary)
                Text(pair.sharedCarriers.joined(separator: ", ")).font(.system(size: 11.5, design: .monospaced))
                    .textSelection(.enabled).lineLimit(3)
            }
            if !pair.onlyA.isEmpty || !pair.onlyB.isEmpty {
                Text("not at both breakpoints: "
                     + [pair.onlyA.isEmpty ? nil : "① only " + pair.onlyA.joined(separator: ", "),
                        pair.onlyB.isEmpty ? nil : "② only " + pair.onlyB.joined(separator: ", ")].compactMap { $0 }.joined(separator: " · "))
                    .font(.system(size: 11)).foregroundStyle(Color(P.warn)).textSelection(.enabled)
            }
            Muted(current == nil
                  ? "Each junction of the derived arrangement is read across at both breakpoints. Click a breakpoint to open it."
                  : "Each junction of the derived arrangement is read across at both breakpoints: nothing is inserted at either. "
                    + "The reconstruction below still draws this locus' R and L clips as the two ends of one insert with an "
                    + "unresolved middle; read them as the two junctions above.")
        }
    }

    @ViewBuilder private func row(_ n: Int, _ m: BalancedSVPair.Member) -> some View {
        let s = model.summary(m.id)
        GridRow {
            Text(n == 1 ? "①" : "②").font(.system(size: 12))
            if m.id == current {
                Text(m.id).font(.system(size: 12, weight: .bold, design: .monospaced)).textSelection(.enabled)
            } else {
                Button { model.open(m.id) } label: { Text(m.id).font(.system(size: 12, design: .monospaced)) }
                    .buttonStyle(.link).help("open this breakpoint")
            }
            HStack(spacing: 4) {
                if m.id == current { Text("this locus").font(.system(size: 10.5)).foregroundStyle(.secondary) }
                if let s {
                    ClassCell(pipeline: s.class, override: s.annotationOverride)
                    if s.tier != nil { TierPill(tier: s.tier, note: s.tierNote) }
                    VerdictPill(review: s.review)
                }
            }
            Text((["→ \(m.breakpoint.hs1 ? "hs1 " : "")\(m.breakpoint.partnerContig):\(F.int(m.breakpoint.partnerPos))(\(m.breakpoint.partnerStrand))"]
                  + m.breakpoint.notes).joined(separator: " · "))
                .font(.system(size: 11)).foregroundStyle(.secondary).textSelection(.enabled).lineLimit(2)
        }
    }
}
