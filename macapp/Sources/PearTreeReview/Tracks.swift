// Genome-browser tracks (port of tracks.js), the RTE element schematic, and the 400 bp site view (views.js site400).
// All coordinates hs1, 0-based half-open, drawn on the hs1 + strand (left → right).
import AppKit
import PTModels

struct TrackHit {
    var start: Int, end: Int
    var strand: String
    /// this | other | mate | cmate
    var colour: String
    var tip: String
    var copy: [(String, String)]? = nil
}

struct TrackMarker {
    var start: Int
    var end: Int?
    /// site | centre
    var kind: String
    var label: String
}

func hitColour(_ k: String) -> NSColor {
    switch k { case "this": return P.hThis; case "other": return P.hOther; case "mate": return P.hMate.alpha(0.85)
    default: return P.hCmate.alpha(0.7) }
}

private func rmskTip(_ r: RmskHit) -> String {
    let len = r.end - r.start
    let cons = "\nconsensus \(r.repStart)-\(r.repEnd) (left \(r.repLeft))"
    return "\(r.name)  [\(r.class)\(!r.family.isEmpty && r.family != r.class ? "/" + r.family : "")]\n" +
        "strand \(F.strand(r.strand)) (\(r.strand == "-" ? "element runs right→left on hs1" : "element runs left→right on hs1"))\n" +
        "\(F.int(r.start))-\(F.int(r.end)) (\(F.len(len)))\ndiv \(F.num(r.div))%" + cons
}

/// One gene (collapsed transcripts) or a transcript.
private struct TxItem {
    var id: String, gene: String, strand: String, start: Int, end: Int
    var exons: [[Int]], cds: [Int]?, biotype: String, n: Int
}

private func collapseGenes(_ txs: [Transcript]) -> [TxItem] {
    var order: [String] = []
    var by: [String: TxItem] = [:]
    var ids: [String: [String]] = [:]
    for t in txs {
        let k = (t.gene.isEmpty ? t.id : t.gene) + "|" + t.strand
        if by[k] == nil {
            order.append(k)
            by[k] = TxItem(id: "", gene: t.gene.isEmpty ? t.id : t.gene, strand: t.strand, start: t.start, end: t.end,
                           exons: [], cds: nil, biotype: t.biotype, n: 0)
        }
        var G = by[k]!
        ids[k, default: []].append(t.id)
        G.start = min(G.start, t.start); G.end = max(G.end, t.end)
        G.exons += t.exons
        if let c = t.cds, c.count == 2 { G.cds = G.cds.map { [min($0[0], c[0]), max($0[1], c[1])] } ?? c }
        by[k] = G
    }
    return order.map { k in
        var G = by[k]!
        var m: [[Int]] = []
        for e in G.exons.sorted(by: { $0[0] < $1[0] }) where e.count == 2 {
            if let last = m.last, e[0] <= last[1] { m[m.count - 1][1] = max(last[1], e[1]) } else { m.append(e) }
        }
        G.exons = m; G.n = ids[k]!.count; G.id = ids[k]!.joined(separator: ", ")
        return G
    }
}

final class GenomeTracksPainter: Painter {
    static let gutter: CGFloat = 84, mr: CGFloat = 10
    private var ops: [(Gfx) -> Void] = []

    init(contig: String, start: Int, end: Int, width: CGFloat, rmsk: [RmskHit], transcripts: [Transcript],
         collapse: Bool, markers: [TrackMarker], hits: [TrackHit]?) {
        super.init()
        let W = max(360, floor(width))
        let span = Double(max(1, end - start))
        let plotW = W - Self.gutter - Self.mr
        let G = Self.gutter, MR = Self.mr
        func x(_ p: Int) -> CGFloat { G + CGFloat(Double(p - start) / span) * plotW }
        func clampX(_ p: Int) -> CGFloat { min(W - MR, max(G, x(p))) }
        let small = NSFont.systemFont(ofSize: 10.5), tiny = NSFont.systemFont(ofSize: 9.5)
        var y: CGFloat = 0

        // ---- ruler
        do {
            let y0 = y
            let step = F.niceStep(span, max(4, floor((W - G) / 110)))
            ops.append { g in
                g.text(contig, 4, y0 + 10, font: small, color: P.muted)
                g.line(x(start), y0 + 13, x(end), y0 + 13, P.muted)
                var p = ceil(Double(start) / step) * step
                while p <= Double(end) {
                    let xx = x(Int(p))
                    g.line(xx, y0 + 9, xx, y0 + 13, P.muted)
                    let lab = F.int(Int(p)), half = CGFloat(lab.count) * 2.8
                    if xx - half >= G - 4 && xx + half <= W - 2 { g.text(lab, xx, y0 + 7, font: tiny, color: P.muted, anchor: .center) }
                    p += step
                }
                g.text("\(F.len(Int(span))) window · hs1 + strand →", W - MR, y0 + 24, font: tiny, color: P.muted, anchor: .right)
            }
            y += 26
        }

        // ---- hits
        if let hits0 = hits {
            y += 4
            let order = ["this": 0, "other": 1, "mate": 2, "cmate": 3]
            let hs = hits0.sorted { (order[$0.colour] ?? 3, $0.start) < (order[$1.colour] ?? 3, $1.start) }
            let pk = pack(hs, start: { Double(x($0.start)) }, end: { Double(max(x($0.end), x($0.start) + 9)) }, gap: 3, maxRows: 12)
            let rowH: CGFloat = 11, n = max(1, pk.n), y0 = y
            ops.append { g in
                g.text("clip / mate hits", 4, y0 + 8, font: small, color: P.muted)
                if hs.isEmpty { g.text("no hits in window", G + 4, y0 + 9, font: small, color: P.muted) }
                for (i, d) in hs.enumerated() {
                    let yy = y0 + CGFloat(pk.rows[i]) * rowH
                    g.arrow(clampX(d.start), clampX(d.end), yy + 1, rowH - 3, strand: d.strand, hitColour(d.colour))
                }
            }
            for (i, d) in hs.enumerated() {
                let yy = y0 + CGFloat(pk.rows[i]) * rowH
                let x0 = clampX(d.start), x1 = max(clampX(d.end), x0 + 2)
                regions.add(CGRect(x: x0, y: yy + 1, width: x1 - x0, height: rowH - 3), tip: d.tip, copy: d.copy)
            }
            y += CGFloat(n) * rowH + 4
        }

        // ---- RepeatMasker
        y += 4
        do {
            let items = rmsk.filter { $0.end > start && $0.start < end }
            let y0 = y
            if items.isEmpty {
                ops.append { g in
                    g.text("RepeatMasker", 4, y0 + 9, font: small, color: P.muted)
                    g.text("no repeats", G + 4, y0 + 9, font: small, color: P.muted)
                }
                y += 14
            } else {
                let pk = pack(items, start: { Double(clampX($0.start)) }, end: { Double(clampX($0.end) + 1) }, gap: 1, maxRows: 4)
                let rowH: CGFloat = 13
                let nameFont = NSFont.systemFont(ofSize: 8.5, weight: .semibold)
                ops.append { g in
                    g.text("RepeatMasker", 4, y0 + 9, font: small, color: P.muted)
                    for (i, r) in items.enumerated() {
                        let yy = y0 + CGFloat(pk.rows[i]) * rowH
                        let x0 = clampX(r.start), x1 = max(clampX(r.end), x0 + 1)
                        g.arrow(x0, x1, yy, rowH - 3, strand: r.strand, P.repeatColor(Keys.repeatKey(r)))
                        if x1 - x0 > CGFloat(r.name.count) * 5.6 + 18 {
                            g.text(r.name, (x0 + x1) / 2, yy + rowH - 5.5, font: nameFont, color: .white, anchor: .center)
                        }
                    }
                }
                for (i, r) in items.enumerated() {
                    let yy = y0 + CGFloat(pk.rows[i]) * rowH
                    let x0 = clampX(r.start), x1 = max(clampX(r.end), x0 + 1)
                    regions.add(CGRect(x: x0, y: yy, width: x1 - x0, height: rowH - 3), tip: rmskTip(r),
                                copy: [("Copy position \(F.plain(contig, r.start, r.end))", F.plain(contig, r.start, r.end))])
                }
                y += CGFloat(pk.n) * rowH + 2
            }
        }

        // ---- transcripts
        y += 6
        do {
            var txs = transcripts.filter { $0.end > start && $0.start < end }.map {
                TxItem(id: $0.id, gene: $0.gene, strand: $0.strand, start: $0.start, end: $0.end, exons: $0.exons,
                       cds: $0.cds, biotype: $0.biotype, n: 1)
            }
            if collapse {
                txs = collapseGenes(transcripts.filter { $0.end > start && $0.start < end })
            }
            let y0 = y
            let label = collapse ? "genes" : "transcripts"
            if txs.isEmpty {
                ops.append { g in
                    g.text(label, 4, y0 + 9, font: small, color: P.muted)
                    g.text("no transcripts", G + 4, y0 + 9, font: small, color: P.muted)
                }
                y += 14
            } else {
                func lab(_ t: TxItem) -> String { collapse ? "\(t.gene)\(t.n > 1 ? " (\(t.n))" : "")" : "\(t.gene) \(t.id)" }
                let pk = pack(txs, start: { Double(clampX($0.start)) },
                              end: { Double(max(clampX($0.end), clampX($0.start) + CGFloat(lab($0).count) * 6) + 6) },
                              gap: 0, maxRows: 30)
                let rowH: CGFloat = 27
                let nameFont = NSFont.systemFont(ofSize: 10)
                ops.append { g in
                    g.text(label, 4, y0 + 9, font: small, color: P.muted)
                    for (i, t) in txs.enumerated() {
                        let yy = y0 + CGFloat(pk.rows[i]) * rowH, mid = yy + 18
                        let x0 = clampX(t.start), x1 = clampX(t.end)
                        g.line(x0, mid, x1, mid, P.tx)
                        g.chevronRow(x0, x1, mid, 3, strand: t.strand, P.tx, every: 16)
                        for e in t.exons where e.count == 2 && !(e[1] < start || e[0] > end) {
                            let ex0 = clampX(e[0]), ex1 = max(clampX(e[1]), ex0 + 1)
                            g.fill(CGRect(x: ex0, y: mid - 4, width: ex1 - ex0, height: 8), t.cds == nil ? P.txUtr.alpha(0.8) : P.txUtr)
                            if let c = t.cds, c.count == 2 {
                                let cs = max(e[0], c[0]), ce = min(e[1], c[1])
                                if ce > cs {
                                    let c0 = clampX(cs), c1 = max(clampX(ce), c0 + 1)
                                    g.fill(CGRect(x: c0, y: mid - 7, width: c1 - c0, height: 14), P.tx)
                                }
                            }
                        }
                        let txt = "\(t.strand == "-" ? "← " : "")\(lab(t))\(t.strand == "+" ? " →" : "")"
                        g.text(txt, x0 + 1, yy + 8, font: nameFont)
                    }
                }
                for (i, t) in txs.enumerated() {
                    let yy = y0 + CGFloat(pk.rows[i]) * rowH
                    let x0 = clampX(t.start), x1 = clampX(t.end)
                    let tip = "\(t.gene)  \(collapse ? "(\(t.n) transcript\(t.n > 1 ? "s" : ""): \(t.id))" : t.id)\n" +
                        "strand \(F.strand(t.strand)) (\(t.strand == "-" ? "transcribed right→left" : "transcribed left→right")) · \(t.biotype)\n" +
                        "\(F.int(t.start))-\(F.int(t.end)) (\(F.len(t.end - t.start))) · \(t.exons.count) exon\(t.exons.count == 1 ? "" : "s")" +
                        (t.cds.map { "\nCDS \(F.int($0.first))-\(F.int($0.last))" } ?? "\nnon-coding")
                    regions.add(CGRect(x: x0, y: yy, width: max(1, x1 - x0), height: rowH - 2), tip: tip,
                                copy: [("Copy gene name", t.gene)])
                }
                y += CGFloat(pk.n) * rowH
            }
        }

        let H = y + 6
        // ---- markers on top
        for m in markers {
            let e = m.end ?? m.start
            if e < start || m.start > end { continue }
            let x0 = clampX(m.start), x1 = max(clampX(e), x0 + 1.5)
            let kind = m.kind
            ops.append { g in
                let r = CGRect(x: x0 - 0.5, y: 14, width: x1 - x0 + 1, height: H - 14)
                if kind == "centre" {
                    g.stroke(r, P.muted, 1, dash: [3, 3])
                } else {
                    g.fill(r, P.bp.alpha(0.35)); g.stroke(r, P.bp, 0.8)
                    let cx = (x0 + x1) / 2
                    g.fillPath(P.bp) { p in
                        p.move(to: CGPoint(x: cx - 5, y: 14)); p.addLine(to: CGPoint(x: cx + 5, y: 14))
                        p.addLine(to: CGPoint(x: cx, y: 21)); p.closeSubpath()
                    }
                }
            }
            regions.add(CGRect(x: x0 - 3, y: 14, width: x1 - x0 + 6, height: kind == "centre" ? 8 : H - 14), tip: m.label)
        }
        size = CGSize(width: W, height: H)
    }

    override func draw(_ g: Gfx, dirty: CGRect) { for op in ops { op(g) } }
}

/// Legend swatches for the repeat colour keys.
let repeatLegendItems: [(NSColor, String)] = Keys.repeatLegend.map { (P.repeatColor($0.0), $0.1) }

// MARK: - RTE element schematic (tracks.js elementSchematic)

final class ElementSchematicPainter: Painter {
    private var ops: [(Gfx) -> Void] = []

    static func isMinor(_ name: String) -> Bool {
        name.range(of: "_EN|_RT|DIAGNOSTIC|SIGNAL|BOX|HEXAMER|LINKER", options: [.regularExpression, .caseInsensitive]) != nil
            && name.range(of: "MONOMER", options: .caseInsensitive) == nil
    }
    static let lmColors: [NSColor] = [P.repeatColor("L1").alpha(0.3), P.repeatColor("SVA").alpha(0.3),
                                      P.repeatColor("Alu").alpha(0.3), P.repeatColor("ERV").alpha(0.3)]

    init(name: String, refStart: Int?, refEnd: Int?, refLen: Int?, strand: String?, landmarks: [Landmark],
         width: CGFloat, clipLabel: String) {
        super.init()
        let W = max(320, width)
        let L = Double(refLen ?? max(refEnd ?? 0, landmarks.map(\.end).max() ?? 0, 1))
        let ml: CGFloat = 30, mr: CGFloat = 40, pw = W - ml - mr
        func x(_ p: Int) -> CGFloat { ml + CGFloat(Double(p) / max(1, L)) * pw }
        var major: [Landmark] = [], minor: [Landmark] = []
        for lm in landmarks { if Self.isMinor(lm.name) { minor.append(lm) } else { major.append(lm) } }
        let by: CGFloat = 22
        let f9 = NSFont.systemFont(ofSize: 9.5), f8 = NSFont.systemFont(ofSize: 8.5), f10 = NSFont.systemFont(ofSize: 10)
        let Li = Int(L)
        ops.append { g in
            g.text("\(name) · \(F.int(Li)) bp consensus", ml, 12, font: .systemFont(ofSize: 11, weight: .semibold))
            g.text("5′", ml - 4, by + 9, font: f10, color: P.muted, anchor: .right)
            g.text("3′", W - mr + 4 + 16, by + 9, font: f10, color: P.muted)
            let body = CGRect(x: x(0), y: by, width: pw, height: 12)
            g.fill(body, P.line2); g.stroke(body, P.muted, 0.7)
            g.fillPath(P.repeatColor("simple")) { p in
                let xe = x(Li)
                p.move(to: CGPoint(x: xe, y: by + 2)); p.addLine(to: CGPoint(x: xe + 10, y: by + 2))
                p.addLine(to: CGPoint(x: xe + 16, y: by + 6)); p.addLine(to: CGPoint(x: xe + 10, y: by + 10))
                p.addLine(to: CGPoint(x: xe, y: by + 10)); p.closeSubpath()
            }
            for (i, lm) in major.enumerated() {
                let x0 = x(lm.start), x1 = max(x(lm.end), x0 + 1)
                let r = CGRect(x: x0, y: by, width: x1 - x0, height: 12)
                g.fill(r, Self.lmColors[i % 4]); g.stroke(r, P.muted, 0.5)
                if x1 - x0 > CGFloat(lm.name.count) * 5.5 + 4 { g.text(lm.name, (x0 + x1) / 2, by + 9, font: f9, anchor: .center) }
            }
        }
        regions.add(CGRect(x: x(0), y: by, width: pw, height: 12), tip: "\(name) consensus 1-\(Li) (sense, 5′→3′)")
        regions.add(CGRect(x: x(Li), y: by, width: 16, height: 12), tip: "poly-A tail (not in consensus)")
        for lm in major {
            let x0 = x(lm.start), x1 = max(x(lm.end), x0 + 1)
            regions.add(CGRect(x: x0, y: by, width: x1 - x0, height: 12), tip: "\(lm.name) \(lm.start + 1)-\(lm.end)")
        }
        let pkm = pack(minor, start: { Double(x($0.start)) },
                       end: { Double(max(x($0.end), x($0.start) + 3) + CGFloat($0.name.count) * 5.2 + 4) }, gap: 0, maxRows: 3)
        for (i, lm) in minor.enumerated() {
            let yy = by + 16 + CGFloat(pkm.rows[i]) * 11
            let x0 = x(lm.start), x1 = max(x(lm.end), x0 + 2)
            ops.append { g in
                g.fill(CGRect(x: x0, y: yy, width: x1 - x0, height: 5), P.muted)
                g.text(lm.name, x1 + 2, yy + 5, font: f8, color: P.muted)
            }
            regions.add(CGRect(x: x0, y: yy, width: x1 - x0 + CGFloat(lm.name.count) * 5, height: 6), tip: "\(lm.name) \(lm.start + 1)-\(lm.end)")
        }
        var yb = by + 16 + CGFloat(max(0, pkm.n)) * 11 + 4
        if let rs = refStart, let re = refEnd {
            let x0 = x(rs), x1 = max(x(re), x0 + 3), y0 = yb
            let st = strand == "-" ? "-" : "+"
            let lt = "\(clipLabel): \(rs + 1)–\(re)  (\(st == "-" ? "← antisense" : "sense →"))"
            let tx = min(max(x0, ml), W - mr - CGFloat(lt.count) * 6)
            ops.append { g in
                g.stroke(CGRect(x: x0, y: by - 4, width: x1 - x0, height: 20), P.hThis, 1.5)
                g.arrow(x0, x1, y0, 10, strand: st, P.hThis)
                g.text(lt, tx, y0 + 22, font: .systemFont(ofSize: 10.5, weight: .semibold), color: P.hThis)
            }
            regions.add(CGRect(x: x0, y: y0, width: x1 - x0, height: 10),
                        tip: "\(clipLabel) aligned to consensus \(rs + 1)-\(re) of \(Li)\n" +
                            (st == "-" ? "clip read along hs1 + runs 3′→5′ on the element (antisense)"
                                       : "clip read along hs1 + runs 5′→3′ on the element (sense)"))
            yb += 28
        }
        size = CGSize(width: W, height: yb + 4)
    }

    override func draw(_ g: Gfx, dirty: CGRect) { for op in ops { op(g) } }
}

// MARK: - 400 bp site view (views.js site400)

final class Site400Painter: Painter {
    static let rowLen = 100
    private let v: View400
    private let cw: CGFloat
    private let font = NSFont.monospacedSystemFont(ofSize: 12.5, weight: .regular)
    private let gutter: CGFloat
    private struct Row {
        var r0: Int, rs: Int, len: Int, y: CGFloat
        var bps: [(pos: Int, side: String?, text: String?, label: String?)]
        var juncH: CGFloat, basesY: CGFloat
        var rmsk: [(r: RmskHit, row: Int)]
        var rmskRows: Int
        var height: CGFloat
    }
    private var rows: [Row] = []
    private var cls: [UInt8]           // 0 none, 1 tsd, 2 del
    private let seq: [Character]

    init(_ v: View400) {
        self.v = v
        seq = Array(v.seq)
        cw = ("A" as NSString).size(withAttributes: [.font: NSFont.monospacedSystemFont(ofSize: 12.5, weight: .regular)]).width
        gutter = ("000,000,000" as NSString).size(withAttributes: [.font: NSFont.monospacedSystemFont(ofSize: 11, weight: .regular)]).width + 10
        let n = seq.count
        cls = [UInt8](repeating: 0, count: n)
        super.init()
        for x in v.highlights {
            for p in x.start..<max(x.start, x.end) {
                let i = p - v.start
                if i >= 0 && i < n { cls[i] = x.type == "DELETION" ? 2 : x.type == "TSD" ? 1 : cls[i] }
            }
        }
        var bps: [(pos: Int, side: String?, text: String?, label: String?)] = []
        for j in v.junctions {
            if j.side == "R", let fe = j.flankEnd { bps.append((fe, "R", j.insertHead, nil)) }
            if j.side == "L", let fs = j.flankStart { bps.append((fs, "L", j.insertTail, nil)) }
        }
        for x in v.highlights where x.type == "BREAKPOINT" && !bps.contains(where: { $0.pos == x.start }) {
            bps.append((x.start, nil, nil, x.label))
        }
        // RepeatMasker + the reference poly-A/T tracts it leaves out (Alu / L1 A-tails at the site)
        let rmsk = (v.rmsk + ReferenceTracts.polyA(v.seq, offset: v.start)).filter { $0.end > v.start && $0.start < v.end }
        var y: CGFloat = 0
        var r0 = 0
        while r0 < n {
            let rs = v.start + r0, re = min(v.start + n, rs + Self.rowLen), len = re - rs
            let rowBps = bps.filter { $0.side == "R" ? ($0.pos > rs && $0.pos <= re) : ($0.pos >= rs && $0.pos < re) }
            let juncH: CGFloat = rowBps.isEmpty ? 0 : 15
            let inRow = rmsk.filter { $0.end > rs && $0.start < re }
            let pk = pack(inRow, start: { Double(max($0.start, rs)) }, end: { Double(min($0.end, re)) }, gap: 1, maxRows: 3)
            let rH = CGFloat(max(1, pk.n)) * 13
            let basesY = y + 13 + juncH
            let h = 13 + juncH + 19 + rH + 8
            rows.append(Row(r0: r0, rs: rs, len: len, y: y, bps: rowBps, juncH: juncH, basesY: basesY,
                            rmsk: inRow.enumerated().map { ($0.element, pk.rows[$0.offset]) }, rmskRows: max(1, pk.n), height: h))
            y += h
            r0 += Self.rowLen
        }
        size = CGSize(width: gutter + CGFloat(Self.rowLen) * cw + 8, height: y)
        let full = v.seq
        for row in rows {
            let rowSeq = String(seq[row.r0..<(row.r0 + row.len)])
            let span = F.plain(v.contig, row.rs, row.rs + row.len)
            regions.add(CGRect(x: 0, y: row.y, width: size.width, height: row.height), tip: nil,
                        copy: [("Copy 400 bp sequence (hs1 +)", full), ("Copy this row (\(span))", rowSeq),
                               ("Copy coordinates \(F.plain(v.contig, v.start, v.end))", F.plain(v.contig, v.start, v.end))])
        }
    }

    private func bx(_ i: Int) -> CGFloat { gutter + CGFloat(i) * cw }

    override func tooltip(at p: CGPoint) -> String? {
        guard let row = rows.first(where: { p.y >= $0.y && p.y < $0.y + $0.height }) else { return nil }
        let k = Int(floor((p.x - gutter) / cw))
        guard k >= 0, k < row.len else { return nil }
        // junction flag / breakpoint line
        for b in row.bps where abs(bx(b.pos - row.rs) - p.x) < 3 && p.y < row.basesY + 19 {
            if b.side == "R" { return "R junction: upstream flank ends at \(F.int(b.pos)); insert head (hs1-forward) follows:\n\(b.text ?? "(none)")" }
            if b.side == "L" { return "L junction: insert tail (hs1-forward) precedes downstream flank starting at \(F.int(b.pos)):\n\(b.text ?? "(none)")" }
            return b.label ?? "breakpoint"
        }
        let pos = row.rs + k
        if p.y >= row.basesY + 19 {
            if let r = row.rmsk.first(where: { pos >= $0.r.start && pos < $0.r.end && Int((p.y - row.basesY - 19) / 13) == $0.row })?.r {
                return "\(r.name) [\(r.class)/\(r.family)] strand \(F.strand(r.strand))\n\(F.int(r.start))-\(F.int(r.end)) div \(F.num(r.div))%"
            }
            return nil
        }
        let inR = rows.flatMap { $0.rmsk.map(\.r) }.filter { $0.start <= pos && $0.end > pos }.map { "\($0.name) (\(F.strand($0.strand)))" }
        let inH = v.highlights.filter { $0.start <= pos && $0.end > pos }.map { $0.label.isEmpty ? $0.type : $0.label }
        return "\(v.contig):\(F.int(pos)) (0-based)  \(seq[row.r0 + k])" + (inH.isEmpty ? "" : "\n" + inH.joined(separator: ", ")) +
            (inR.isEmpty ? "" : "\nrepeat: " + inR.joined(separator: ", "))
    }

    override func draw(_ g: Gfx, dirty: CGRect) {
        let coordFont = NSFont.monospacedSystemFont(ofSize: 11, weight: .regular)
        let tickFont = NSFont.monospacedSystemFont(ofSize: 9.5, weight: .regular)
        let flagFont = NSFont.monospacedSystemFont(ofSize: 11.5, weight: .bold)
        let flagIns = NSFont.monospacedSystemFont(ofSize: 11.5, weight: .regular)
        let bold = NSFont.monospacedSystemFont(ofSize: 12.5, weight: .bold)
        for row in rows where row.y < dirty.maxY && row.y + row.height > dirty.minY {
            let y = row.y
            // coordinate gutter
            g.text(F.int(row.rs), gutter - 10, row.basesY + 13, font: coordFont, color: P.muted, anchor: .right)
            // ruler
            g.line(gutter, y + 13, bx(row.len), y + 13, P.line)
            for i in 0..<row.len {
                let p = row.rs + i
                if p % 10 == 0 { g.line(bx(i) + 0.5, y + 9, bx(i) + 0.5, y + 13, P.muted) }
                if p % 20 == 0 && i < row.len - 4 { g.text(F.int(p), bx(i) - 1, y + 9, font: tickFont, color: P.muted) }
            }
            // highlights + bases
            var i = 0
            while i < row.len {
                var j = i
                let c = cls[row.r0 + i]
                while j < row.len && cls[row.r0 + j] == c { j += 1 }
                let r = CGRect(x: bx(i), y: row.basesY, width: CGFloat(j - i) * cw, height: 17)
                var attrs: [NSAttributedString.Key: Any] = [.font: font, .foregroundColor: P.fg]
                if c == 1 { g.fill(r, P.tsd); attrs[.foregroundColor] = P.tsdFg; attrs[.font] = bold }
                if c == 2 {
                    g.fill(r, P.del); attrs[.strikethroughStyle] = NSUnderlineStyle.single.rawValue
                    attrs[.strikethroughColor] = P.bad
                }
                let s = NSAttributedString(string: String(seq[(row.r0 + i)..<(row.r0 + j)]), attributes: attrs)
                s.draw(at: CGPoint(x: bx(i), y: row.basesY + 2))
                i = j
            }
            // rmsk ribbon
            let ry = row.basesY + 19
            for (r, k) in row.rmsk {
                let a = max(r.start, row.rs) - row.rs, b = min(r.end, row.rs + row.len) - row.rs
                let x0 = bx(a), x1 = bx(b), yy = ry + CGFloat(k) * 13
                let col = P.repeatColor(Keys.repeatKey(r)).alpha(0.9)
                let rr = CGRect(x: x0, y: yy, width: x1 - x0, height: 12)
                let path = CGPath(roundedRect: rr, cornerWidth: 2, cornerHeight: 2, transform: nil)
                g.ctx.setFillColor(col.cgColor); g.ctx.addPath(path); g.ctx.fillPath()
                let nm = " \(r.name) "
                let nmW = (nm as NSString).size(withAttributes: [.font: NSFont.systemFont(ofSize: 10)]).width
                if x1 - x0 > nmW + 30 {
                    let mid = (x0 + x1) / 2
                    g.chevronRow(x0 + 2, mid - nmW / 2, yy + 6, 2.5, strand: r.strand == "-" ? "-" : "+", .white.alpha(0.85), every: 8)
                    g.chevronRow(mid + nmW / 2, x1 - 2, yy + 6, 2.5, strand: r.strand == "-" ? "-" : "+", .white.alpha(0.85), every: 8)
                    g.text(nm, mid, yy + 10, font: .systemFont(ofSize: 10), color: .white, anchor: .center)
                } else {
                    g.chevronRow(x0 + 1, x1 - 1, yy + 6, 2.5, strand: r.strand == "-" ? "-" : "+", .white.alpha(0.85), every: 8)
                }
            }
            // breakpoints + junction flags
            for b in row.bps {
                let x0 = bx(b.pos - row.rs)
                g.fill(CGRect(x: x0 - 1, y: y + 13, width: 2, height: row.height - 13 - 8), P.bp)
                let fy = y + 13 + 12
                if b.side == "R" {
                    let room = max(6, min(28, row.len - (b.pos - row.rs) + 6))
                    let full = b.text ?? ""
                    let t = String(full.prefix(room)) + (full.count > room ? "…" : "")
                    let a = NSMutableAttributedString(string: "▸", attributes: [.font: flagFont, .foregroundColor: P.bp])
                    a.append(NSAttributedString(string: t, attributes: [.font: flagIns, .foregroundColor: P.ins,
                                                                       .backgroundColor: P.ins.alpha(0.12)]))
                    a.draw(at: CGPoint(x: x0, y: fy - flagFont.ascender))
                } else if b.side == "L" {
                    let full = b.text ?? ""
                    let room = max(6, min(28, b.pos - row.rs + 6))
                    let t = (full.count > room ? "…" : "") + String(full.suffix(room))
                    let a = NSMutableAttributedString(string: t, attributes: [.font: flagIns, .foregroundColor: P.ins,
                                                                             .backgroundColor: P.ins.alpha(0.12)])
                    a.append(NSAttributedString(string: "◂", attributes: [.font: flagFont, .foregroundColor: P.bp]))
                    a.draw(at: CGPoint(x: x0 - a.size().width, y: fy - flagFont.ascender))
                }
            }
        }
    }
}
