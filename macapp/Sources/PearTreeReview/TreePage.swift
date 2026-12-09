// Patient tree section: top-down tree (root on top), reviewed insertions on the branch above their carriers' MRCA,
// TP53 clades shaded, the clade of the locus on screen highlighted.
import SwiftUI
import AppKit
import PTModels
import PTTree

/// NSMenuItem that runs a closure (menu items keep their target weakly, so the item is its own target).
final class ClosureMenuItem: NSMenuItem {
    private let handler: () -> Void
    init(_ title: String, _ handler: @escaping () -> Void) {
        self.handler = handler
        super.init(title: title, action: #selector(run), keyEquivalent: "")
        target = self
    }
    required init(coder: NSCoder) { fatalError() }
    @objc private func run() { handler() }
}

/// The locus on screen, placed on the tree (whether or not it has a verdict).
struct TreeFocus {
    var id: String
    var cls: String?
    var carriers: [String]
    var placement: Placement
}

/// The patient tree drawn top-down: root at the top, depth (SNVs or cladogram steps) downwards, one column per
/// colony, tip names written vertically below. Reviewed insertions sit on the branch above their carriers'
/// MRCA (a branch too short for them gets one "×N" badge, click = list). The clade of the locus on screen
/// (`focus`) is highlighted in blue whether or not it is reviewed.
final class TreePainter: Painter {
    private let L: TreeLayout
    private let view: TreeView
    private let focus: TreeFocus?
    private struct Mk { var cx, cy: CGFloat; var d: TreeInsertion }
    private struct Badge { var x, y, w: CGFloat; var list: [TreeInsertion] }
    private var marks: [Mk] = []
    private var badges: [Badge] = []
    private let colW: CGFloat, left: CGFloat = 52, top: CGFloat = 30, plotH: CGFloat
    private let labH: CGFloat
    private let showLabels: Bool
    private let cladogram: Bool
    /// depth drawn as log10(1 + SBS) (phylogram only)
    private let logSBS: Bool
    /// branch-length layout whatever the drawing mode: node id -> SBS at the branch start (x0) and end (x)
    private let sbs: TreeLayout
    private let carrierTips: Set<String>, tp53Tips: Set<String>, focusTips: Set<String>
    static let minSpacing: CGFloat = 9
    private let tipFont = NSFont.monospacedSystemFont(ofSize: 9.5, weight: .regular)
    private let tipFontB = NSFont.monospacedSystemFont(ofSize: 9.5, weight: .bold)

    private func X(_ row: Double) -> CGFloat { left + (CGFloat(row) + 0.5) * colW }
    private func T(_ v: Double) -> Double { logSBS ? log10(1 + max(0, v)) : v }
    private func Y(_ depth: Double) -> CGFloat {
        let md = T(L.maxDepth)
        return top + CGFloat(T(depth) / (md == 0 ? 1 : md)) * plotH
    }
    private var tipY: CGFloat { Y(L.maxDepth) }

    init?(view: TreeView, width: CGFloat, cladogram: Bool, logSBS: Bool = false, focus: TreeFocus?,
          onOpen: @escaping (String) -> Void) {
        guard let root = view.tree else { return nil }
        self.view = view; self.focus = focus; self.cladogram = cladogram
        self.logSBS = logSBS && !cladogram
        L = TreeLayout.compute(root, cladogram: cladogram)
        sbs = cladogram ? TreeLayout.compute(root, cladogram: false) : L
        let n = max(1, L.tips.count)
        colW = min(16, max(1.2, (width - left - 14) / CGFloat(n)))
        showLabels = colW >= 9
        plotH = 340
        let ins = view.insertions ?? []
        carrierTips = Set(ins.flatMap(\.carriers))
        tp53Tips = Set((view.tp53 ?? []).flatMap(\.tips))
        focusTips = Set(focus?.carriers ?? [])
        let lay = L, fTips = Set(focus?.carriers ?? []), allLabels = showLabels
        let names = lay.tips.compactMap { lay.node($0)?.name }
        let shown = allLabels ? names : fTips.count <= 3 ? names.filter { fTips.contains($0) } : []   // many carriers in narrow columns: names would pile up
        let maxW = shown.map { ($0 as NSString).size(withAttributes: [.font: NSFont.monospacedSystemFont(ofSize: 9.5, weight: .bold)]).width }.max() ?? 0
        labH = max(16, min(150, maxW + 12))
        super.init()
        size = CGSize(width: left + CGFloat(n) * colW + 14, height: top + plotH + labH + 8)

        var byNode: [Int: [TreeInsertion]] = [:]
        for d in ins { if let nid = d.node, L.node(nid) != nil { byNode[nid, default: []].append(d) } }
        let badgeFont = NSFont.monospacedSystemFont(ofSize: 10, weight: .bold)
        for nid in byNode.keys.sorted() {
            let list = byNode[nid]!, nd = L.node(nid)!
            let ya = Y(nd.x0), yb = Y(nd.x), x = X(nd.y)
            let len = yb - ya
            let capacity = max(len >= 6 ? 1 : 0, Int((len - 4) / Self.minSpacing))
            if list.count <= capacity {
                for (j, d) in list.enumerated() {
                    marks.append(Mk(cx: x, cy: ya + len * CGFloat(j + 1) / CGFloat(list.count + 1), d: d))
                }
            } else {
                let text = "×\(list.count)"
                let w = (text as NSString).size(withAttributes: [.font: badgeFont]).width + 10
                badges.append(Badge(x: x - w / 2, y: max(ya + len / 2, top + 7) - 7, w: w, list: list))
            }
        }

        // hit regions (later = on top): tips, TP53 bands, focus, markers, badges
        for t in L.tips.compactMap({ L.node($0) }) {
            let nm = t.name ?? ""
            let what = [focusTips.contains(nm) ? "carrier of \(focus?.id ?? "this locus")" : nil,
                        tp53Tips.contains(nm) ? "TP53-mutant clade" : nil,
                        carrierTips.contains(nm) ? "carries a reviewed insertion" : nil].compactMap { $0 }
            regions.add(CGRect(x: X(t.y) - colW / 2, y: Y(t.x0), width: colW, height: tipY - Y(t.x0) + labH),
                        tip: nm + "\n" + sbsLine(t.id, prefix: "SBS: tip branch") +
                            (what.isEmpty ? "" : "\n" + what.joined(separator: " · ")), copy: [("Copy colony name", nm)])
        }
        for t in view.tp53 ?? [] {
            guard let nid = t.node, let nd = L.node(nid) else { continue }
            let tipsTxt = "\(t.tips.count) colon\(t.tips.count == 1 ? "y" : "ies")"
            regions.add(CGRect(x: X(nd.ymin) - colW / 2, y: Y(nd.x0) - 12, width: 60, height: 12),
                        tip: "\(t.gene) \(t.change) (\(t.mutationId)) · \(tipsTxt) · \(t.cladeType)" + (t.nestedIn.isEmpty ? "" : " · nested in \(t.nestedIn)"))
        }
        if let f = focus, let nid = f.placement.node, let nd = L.node(nid) {
            regions.add(CGRect(x: X(nd.y) - 7, y: Y(nd.x0), width: 14, height: max(6, Y(nd.x) - Y(nd.x0))),
                        tip: focusTip(f) + "\n" + sbsLine(nid))
        }
        for m in marks {
            let id = m.d.id
            let tip = TreeDrawing.markerTooltip(m.d)
            let line = m.d.node.map { sbsLine($0) } ?? ""
            regions.add(CGRect(x: m.cx - 6, y: m.cy - 6, width: 12, height: 12),
                        tip: line.isEmpty ? tip : tip.replacingOccurrences(of: "\nclick to open", with: "\n\(line)\nclick to open"),
                        action: { onOpen(id) }, copy: [("Copy locus id", id)])
        }
        for b in badges {
            let list = b.list
            let r = CGRect(x: b.x, y: b.y, width: b.w, height: 14)
            let line = list.first?.node.map { sbsLine($0) } ?? ""
            regions.add(r, tip: Self.listTip(list) + (line.isEmpty ? "" : "\n" + line) + "\nclick: choose a locus", action: { [weak self] in
                guard let v = self?.hostView else { return }
                let menu = NSMenu()
                for d in list {
                    let vp = TreeDrawing.verdictPill(verdict: d.verdict, final: d.final, secondRequired: d.secondRequired,
                                                     note: d.note, note2: d.note2)
                    menu.addItem(ClosureMenuItem("\(d.id)  ·  \(d.class ?? "?")  ·  \(vp.text)") { onOpen(d.id) })
                }
                menu.popUp(positioning: nil, at: CGPoint(x: r.minX, y: r.maxY + 2), in: v)
            }, copy: [("Copy locus ids", list.map(\.id).joined(separator: "\n"))])
        }
    }

    /// "SBS on this branch: 1,234 → 1,456 (+222)": the insertion arose between these mutation counts.
    private func sbsLine(_ nid: Int, prefix: String = "SBS on this branch") -> String {
        guard let n = sbs.node(nid) else { return "" }
        return "\(prefix): \(TreeDrawing.fmtInt(n.x0)) → \(TreeDrawing.fmtInt(n.x)) (+\(TreeDrawing.fmtInt(n.x - n.x0)))"
    }

    private func focusTip(_ f: TreeFocus) -> String {
        let p = f.placement
        var s = "\(f.id) · \(f.cls ?? "?") — the locus on screen\n\(f.carriers.count) carrier colon\(f.carriers.count == 1 ? "y" : "ies")"
        if let n = p.cladeSize { s += " · clade of \(n)" }
        if !p.monophyletic { s += " · NOT monophyletic (+\(p.extra?.count ?? 0) non-carrier tips in the clade)" }
        if let m = p.missing, !m.isEmpty { s += "\n\(m.count) carrier(s) not in the tree" }
        return s
    }

    static func summary(_ list: [TreeInsertion]) -> String {
        var n: [String: Int] = [:]
        for d in list { n[d.final.isEmpty ? d.verdict : d.final, default: 0] += 1 }
        return ["TP", "unsure", "FP"].compactMap { k in n[k].map { "\($0) \(k)" } }.joined(separator: ", ")
    }
    static func listTip(_ list: [TreeInsertion]) -> String {
        let lines = list.prefix(30).map { "\($0.id) · \($0.class ?? "?") · \($0.final)" }
        return "\(list.count) insertions on this branch (\(summary(list)))\n" + lines.joined(separator: "\n") +
            (list.count > 30 ? "\n… \(list.count - 30) more" : "")
    }

    override func draw(_ g: Gfx, dirty: CGRect) {
        let mono = NSFont.monospacedSystemFont(ofSize: 10, weight: .regular)
        let monoB = NSFont.monospacedSystemFont(ofSize: 10, weight: .bold)
        // narrow columns: only the carriers of this locus are named, so bands stop at the tips and leave the names clear
        let bottom = showLabels ? tipY + labH : tipY + 3
        // depth axis
        g.line(left - 8, Y(0), left - 8, tipY, P.muted, 0.8)
        if cladogram {
            g.text("root", left - 12, Y(0) + 3, font: mono, color: P.muted, anchor: .right)
            g.text("tips", left - 12, tipY + 3, font: mono, color: P.muted, anchor: .right)
        } else if logSBS {
            // 0, 1, 10, 100 … labelled; 2× and 5× minor ticks
            var ticks: [(Double, Bool)] = [(0, true)]
            var p = 1.0
            while p <= L.maxDepth * 1.0000001 {
                ticks.append((p, true))
                for m in [2.0, 5.0] where p * m <= L.maxDepth { ticks.append((p * m, false)) }
                p *= 10
            }
            var lastLabelY = -CGFloat.infinity
            for (v, major) in ticks.sorted(by: { $0.0 < $1.0 }) {
                g.line(left - (major ? 11 : 10), Y(v), left - 8, Y(v), P.muted, major ? 0.8 : 0.5)
                if major && Y(v) - lastLabelY >= 11 {
                    g.text(TreeDrawing.fmtInt(v), left - 13, Y(v) + 3.5, font: mono, color: P.muted, anchor: .right)
                    lastLabelY = Y(v)
                }
            }
            g.text("log SBS", 2, Y(0) - 12, font: mono, color: P.muted)
        } else {
            let step = TreeDrawing.niceScale(L.maxDepth / 6)
            var v = 0.0
            while v <= L.maxDepth + 1e-9 {
                g.line(left - 11, Y(v), left - 8, Y(v), P.muted, 0.8)
                g.text(TreeDrawing.fmtInt(v), left - 13, Y(v) + 3.5, font: mono, color: P.muted, anchor: .right)
                v += step
            }
            g.text("SBS", left - 13, Y(0) - 12, font: mono, color: P.muted, anchor: .right)
        }
        // TP53 clades (red bands)
        var used: [String: CGFloat] = [:]
        for t in view.tp53 ?? [] {
            guard let nid = t.node, let nd = L.node(nid) else { continue }
            let r = CGRect(x: X(nd.ymin) - colW / 2, y: Y(nd.x0), width: X(nd.ymax) - X(nd.ymin) + colW, height: bottom - Y(nd.x0))
            g.fill(r, P.bad.alpha(t.coding ? 0.10 : 0.05))
            g.stroke(r, P.bad, 1, dash: t.coding ? nil : [4, 3])
            let key = "\(Int(r.minX)),\(Int(r.minY))"
            let dx = used[key] ?? 0
            let w = g.text("\(t.gene) \(t.change)", r.minX + 2 + dx, r.minY - 3, font: monoB, color: P.bad)
            used[key] = dx + w + 10
        }
        // the clade of the locus on screen
        var focusNode: TreeLayout.Node? = nil
        if let f = focus, let nid = f.placement.node, let nd = L.node(nid) {
            focusNode = nd
            let r = CGRect(x: X(nd.ymin) - colW / 2 - 1, y: Y(nd.x0), width: X(nd.ymax) - X(nd.ymin) + colW + 2, height: bottom - Y(nd.x0))
            g.fill(r, P.rdClip.alpha(0.13))
            g.stroke(r, P.rdClip, 1.2, dash: f.placement.monophyletic ? nil : [4, 3])
        }
        // branches
        g.strokePath(P.fg, 1) { p in
            for nd in L.nodes {
                p.move(to: CGPoint(x: X(nd.y), y: Y(nd.x0))); p.addLine(to: CGPoint(x: X(nd.y), y: Y(nd.x)))
                if let f = nd.children.first, let l = nd.children.last, let fn = L.node(f), let ln = L.node(l) {
                    p.move(to: CGPoint(x: X(fn.y), y: Y(nd.x))); p.addLine(to: CGPoint(x: X(ln.y), y: Y(nd.x)))
                }
            }
        }
        if let nd = focusNode {      // the branch the insertion arose on
            g.line(X(nd.y), Y(nd.x0), X(nd.y), Y(nd.x), P.rdClip, 3.5)
        }
        // tips
        for t in L.tips.compactMap({ L.node($0) }) {
            let nm = t.name ?? ""
            let isF = focusTips.contains(nm)
            if isF { g.ctx.setFillColor(P.rdClip.cgColor); g.ctx.fillEllipse(in: CGRect(x: X(t.y) - 2.5, y: Y(t.x) - 2.5, width: 5, height: 5)) }
            guard showLabels || (isF && focusTips.count <= 3) else { continue }
            g.ctx.saveGState()
            g.ctx.translateBy(x: X(t.y) - 3.5, y: tipY + 6)
            g.ctx.rotate(by: .pi / 2)
            g.text(nm, 0, 0, font: isF || carrierTips.contains(nm) ? tipFontB : tipFont,
                   color: isF ? P.rdClip : tp53Tips.contains(nm) ? P.bad : carrierTips.contains(nm) ? P.fg : P.muted)
            g.ctx.restoreGState()
        }
        for m in marks { drawMarker(g, m.cx, m.cy, m.d) }
        for b in badges {
            let r = CGRect(x: b.x, y: b.y, width: b.w, height: 14)
            let path = CGPath(roundedRect: r, cornerWidth: 7, cornerHeight: 7, transform: nil)
            let main = Dictionary(grouping: b.list, by: { ReviewLogic.elementKey($0.class) }).max { $0.value.count < $1.value.count }?.key ?? "other"
            let hasFocus = b.list.contains { $0.id == focus?.id }
            g.ctx.setFillColor(P.card.cgColor); g.ctx.addPath(path); g.ctx.fillPath()
            g.ctx.setStrokeColor((hasFocus ? P.rdClip : P.repeatColor(main)).cgColor); g.ctx.setLineWidth(hasFocus ? 2.5 : 1.5)
            g.ctx.addPath(path); g.ctx.strokePath()
            g.text("×\(b.list.count)", r.midX, r.minY + 10.5, font: monoB, anchor: .center)
        }
        // the locus on screen when it has no marker of its own (not reviewed, or its verdict is not shown)
        if let f = focus, let nd = focusNode, !marks.contains(where: { $0.d.id == f.id }),
           !badges.contains(where: { $0.list.contains { $0.id == f.id } }) {
            let c = CGPoint(x: X(nd.y), y: (Y(nd.x0) + Y(nd.x)) / 2)
            let r = CGRect(x: c.x - 5.5, y: c.y - 5.5, width: 11, height: 11)
            g.ctx.setFillColor(P.card.cgColor); g.ctx.fillEllipse(in: r)
            g.ctx.setStrokeColor(P.rdClip.cgColor); g.ctx.setLineWidth(2.5); g.ctx.strokeEllipse(in: r)
        }
    }

    private func drawMarker(_ g: Gfx, _ cx: CGFloat, _ cy: CGFloat, _ d: TreeInsertion) {
        let col = P.repeatColor(ReviewLogic.elementKey(d.class))
        if d.id == focus?.id {
            g.ctx.setStrokeColor(P.rdClip.cgColor); g.ctx.setLineWidth(2.5)
            g.ctx.strokeEllipse(in: CGRect(x: cx - 8, y: cy - 8, width: 16, height: 16))
        }
        if d.final == "FP" {
            g.strokePath(col, 2.2) { p in
                p.move(to: CGPoint(x: cx - 4, y: cy - 4)); p.addLine(to: CGPoint(x: cx + 4, y: cy + 4))
                p.move(to: CGPoint(x: cx - 4, y: cy + 4)); p.addLine(to: CGPoint(x: cx + 4, y: cy - 4))
            }
            return
        }
        let r: CGFloat = 4.5
        let rect = CGRect(x: cx - r, y: cy - r, width: 2 * r, height: 2 * r)
        g.ctx.setFillColor(col.alpha(d.final == "unsure" ? 0.35 : 1).cgColor); g.ctx.fillEllipse(in: rect)
        g.ctx.saveGState()
        if d.final == "unsure" { g.ctx.setStrokeColor(P.fg.cgColor); g.ctx.setLineWidth(1) }
        else { g.ctx.setStrokeColor(P.card.cgColor); g.ctx.setLineWidth(1.2) }
        if !d.monophyletic { g.ctx.setStrokeColor(P.fg.cgColor); g.ctx.setLineWidth(1.6); g.ctx.setLineDash(phase: 0, lengths: [2, 1.5]) }
        g.ctx.strokeEllipse(in: rect)
        g.ctx.restoreGState()
    }
}

/// A scroll view inside the page's scroll view: wheel events it cannot use itself (nothing to scroll that way)
/// go on to the page, so the page keeps scrolling when the pointer crosses the panel.
final class PassThroughScrollView: NSScrollView {
    override func scrollWheel(with e: NSEvent) {
        let vertical = abs(e.scrollingDeltaY) >= abs(e.scrollingDeltaX)
        let docH = (documentView?.frame.height ?? 0) * magnification, docW = (documentView?.frame.width ?? 0) * magnification
        let can = vertical ? docH > contentSize.height + 1 : docW > contentSize.width + 1
        if can || e.modifierFlags.contains(.command) { super.scrollWheel(with: e) } else { nextResponder?.scrollWheel(with: e) }
    }
}

/// Zoomable (pinch / buttons) scroll view around a painter.
struct ZoomPainterHost: NSViewRepresentable {
    let painter: Painter
    @Binding var zoom: CGFloat
    final class Coordinator: NSObject {
        var parent: ZoomPainterHost
        init(_ p: ZoomPainterHost) { parent = p }
        @MainActor @objc func didZoom(_ n: Notification) {
            guard let sv = n.object as? NSScrollView else { return }
            if abs(parent.zoom - sv.magnification) > 0.001 { parent.zoom = sv.magnification }
        }
    }
    func makeCoordinator() -> Coordinator { Coordinator(self) }
    func makeNSView(context: Context) -> NSScrollView {
        let sv = PassThroughScrollView()
        sv.hasVerticalScroller = true; sv.hasHorizontalScroller = true
        sv.autohidesScrollers = true
        sv.allowsMagnification = true; sv.minMagnification = 0.2; sv.maxMagnification = 8
        sv.drawsBackground = false
        let v = PainterView(painter: painter)
        v.frame = CGRect(origin: .zero, size: painter.size)
        sv.documentView = v
        NotificationCenter.default.addObserver(context.coordinator, selector: #selector(Coordinator.didZoom(_:)),
                                               name: NSScrollView.didEndLiveMagnifyNotification, object: sv)
        return sv
    }
    func updateNSView(_ sv: NSScrollView, context: Context) {
        context.coordinator.parent = self
        if let v = sv.documentView as? PainterView {
            v.painter = painter
            v.frame = CGRect(origin: .zero, size: painter.size)
        }
        if abs(sv.magnification - zoom) > 0.001 { sv.magnification = zoom }
    }
    static func dismantleNSView(_ sv: NSScrollView, coordinator: Coordinator) {
        NotificationCenter.default.removeObserver(coordinator)
    }
}

private struct InsRow: Identifiable { let id: String; let d: TreeInsertion }

/// The tree section of the single locus view.
struct TreeSection: View {
    @Bindable var model: DocumentModel
    let d: LocusDetail?
    let width: CGFloat
    @State private var showTP53 = false

    private func focus(_ tv: TreeView) -> TreeFocus? {
        guard let d, let root = tv.tree else { return nil }
        var carriers = d.genotype.carriers
        if carriers.isEmpty, let c = d.somatic?["carriers"]?.display, !c.isEmpty {
            carriers = c.split(separator: ",").map { $0.trimmingCharacters(in: .whitespaces) }.filter { !$0.isEmpty }
        }
        guard !carriers.isEmpty else { return nil }
        let cls = ReviewLogic.effectiveClass(reviewer: d.annotationOverride?.class,
                                             pipeline: d.annotation["class"]?.display.nonEmpty ?? d.somatic?["element_class"]?.display.nonEmpty)
        return TreeFocus(id: d.id, cls: cls, carriers: carriers, placement: IndexedTree(root).place(carriers))
    }

    var body: some View {
        GroupHeader(n: "6", title: "Tree", color: P.bp,
                    sub: "root at the top, colonies along the bottom; the clade carrying this insertion is blue").id("sec-tree")
        if let tv = model.treeView {
            if let err = tv.error, tv.tree == nil {
                Card(title: "Patient tree") {
                    Text(err).foregroundStyle(Color(P.bad))
                    Text("Attach the patient's Newick tree file to place the insertions on it.").foregroundStyle(.secondary)
                    Button("Choose Tree File…") { chooseTree() }
                }
            } else {
                let f = focus(tv)
                let ins = tv.insertions ?? []
                Card(title: "\(tv.patient) · \(tv.nTips ?? 0) colonies", trailing: AnyView(HStack(spacing: 6) {
                    Text("tree: \(tv.treeFile.map { URL(fileURLWithPath: $0).lastPathComponent } ?? "embedded")" +
                         (model.treeFileInfo?.match.map { " (\($0.replacingOccurrences(of: "tips ", with: "")) tips are colonies of this run)" } ?? ""))
                        .help(tv.treeFile ?? "")
                    Button("change…") { chooseTree() }.buttonStyle(.link)
                    Button("remove") { model.detachTree() }.buttonStyle(.link)
                }.font(.system(size: 11)).foregroundStyle(.secondary))) {
                    controls
                    legend(ins, tv, f)
                    if let painter = TreePainter(view: tv, width: max(500, width - 56), cladogram: model.cladogram,
                                                 logSBS: model.treeLogSBS, focus: f,
                                                 onOpen: { [weak model] id in model?.open(id) }) {
                        ZoomPainterHost(painter: painter, zoom: $model.treeZoom)
                            .frame(maxWidth: .infinity)
                            .frame(height: min(900, painter.size.height * max(1, model.treeZoom) + 4))
                    }
                }
                Card(title: "Reviewed insertions on the tree (\(ins.count))") { tables(ins, tv) }
            }
        } else {
            Card(title: "Patient tree") { ProgressView("loading tree…") }
        }
    }

    private func chooseTree() {
        NSApp.sendAction(#selector(DocWindowController.chooseTreeFile(_:)), to: nil, from: nil)
    }

    private var controls: some View {
        HStack(spacing: 12) {
            Text("show verdicts:").foregroundStyle(.secondary)
            ForEach(["TP", "unsure", "FP"], id: \.self) { v in
                Toggle(isOn: Binding(get: { model.treeVerdicts.contains(v) },
                                     set: { on in if on { model.treeVerdicts.insert(v) } else { model.treeVerdicts.remove(v) } })) {
                    let vi = verdictInfo(Review(verdict: v))
                    Pill(text: v, bg: vi.bg, fg: vi.fg, dashed: vi.dashed)
                }
                .toggleStyle(.checkbox)
            }
            Toggle("cladogram", isOn: $model.cladogram).toggleStyle(.checkbox)
                .help("equal branch lengths (topology only); default = branch length in SBS")
            Toggle("log SBS", isOn: $model.treeLogSBS).toggleStyle(.checkbox).disabled(model.cladogram)
                .help("depth axis as log10(1 + SBS): spreads out the short early branches")
            Spacer()
            Button { model.treeZoom = max(0.2, model.treeZoom / 1.25) } label: { Image(systemName: "minus.magnifyingglass") }.help("zoom out (or pinch)")
            Text("\(Int((model.treeZoom * 100).rounded()))%").font(.system(size: 11, design: .monospaced)).frame(width: 40)
            Button { model.treeZoom = min(8, model.treeZoom * 1.25) } label: { Image(systemName: "plus.magnifyingglass") }.help("zoom in (or pinch)")
            Button("100%") { model.treeZoom = 1 }
        }
        .controlSize(.small)
    }

    private func legend(_ ins: [TreeInsertion], _ tv: TreeView, _ f: TreeFocus?) -> some View {
        let keys = Array(Set(ins.map { ReviewLogic.elementKey($0.class) })).sorted()
        return FlowLayout(spacing: 12) {
            if let f {
                Swatch(color: P.rdClip, label: f.placement.node == nil ? "this locus: carriers not in the tree"
                       : "this locus: \(f.carriers.count) carrier(s), clade of \(f.placement.cladeSize ?? 0)" +
                         (f.placement.monophyletic ? "" : " — not monophyletic (dashed)"))
            } else if d != nil {
                Muted("this locus has no carrier colonies to place")
            }
            ForEach(keys, id: \.self) { k in Swatch(color: P.repeatColor(k), label: k) }
            Muted("● TP  ◐ unsure (faint)  ✕ FP  ×N = N insertions on a short branch (click for the list) · dashed ring = carriers not monophyletic")
            if !(tv.tp53 ?? []).isEmpty { Swatch(color: P.bad.alpha(0.3), label: "TP53-mutant clade (dashed = non-coding)") }
            Muted("hover a column for the colony name, a marker for the SBS count (from → to) of its branch; click a marker to open that locus")
        }
    }

    @ViewBuilder private func tables(_ ins: [TreeInsertion], _ tv: TreeView) -> some View {
        VStack(alignment: .leading, spacing: 4) {
            if ins.isEmpty {
                Muted("no reviewed insertions with the selected verdicts yet")
            } else {
                Table(ins.map { InsRow(id: $0.id, d: $0) }) {
                    TableColumn("locus") { r in Text(r.d.id).font(.system(size: 11, design: .monospaced)) }.width(min: 140, ideal: 190)
                    TableColumn("verdict") { r in VerdictPill(review: Review(verdict: r.d.verdict, note: r.d.note, verdict2: r.d.verdict2, note2: r.d.note2,
                                                                             secondRequired: r.d.secondRequired, final: r.d.final)) }.width(90)
                    TableColumn("class") { r in
                        ClassPill(cls: r.d.class, override: r.d.classReviewer != nil,
                                  help: r.d.classReviewer != nil ? "reviewer class; pipeline: \(r.d.classPipeline ?? "?")" : nil)
                    }.width(min: 80, ideal: 120)
                    TableColumn("conclusion") { r in Text(r.d.conclusion ?? "").help(r.d.conclusion ?? "") }.width(min: 120, ideal: 280)
                    TableColumn("tier") { r in Text(r.d.tier ?? "") }.width(36)
                    TableColumn("carriers") { r in
                        Text(r.d.carriers.count > 6 ? "\(r.d.carriers.count) colonies" : r.d.carriers.joined(separator: ", "))
                            .font(.system(size: 11, design: .monospaced)).help(r.d.carriers.joined(separator: ", "))
                    }.width(min: 90, ideal: 160)
                    TableColumn("placement") { r in
                        if r.d.node == nil { Pill(text: "carriers not in tree", bg: P.bad) }
                        else if r.d.monophyletic { Text("clade of \(r.d.cladeSize ?? 0)") }
                        else { Pill(text: "not monophyletic (+\(r.d.extra.count))", bg: P.warn, help: "non-carriers in the MRCA clade: \(r.d.extra.joined(separator: ", "))") }
                    }.width(min: 100, ideal: 150)
                    TableColumn("TP53 clade") { r in
                        if !r.d.inTp53Clade.isEmpty { Pill(text: r.d.inTp53Clade.joined(separator: ", "), bg: P.bad.alpha(0.15), fg: P.bad) }
                    }.width(min: 60, ideal: 100)
                    TableColumn("note") { r in Text(r.d.note).help(r.d.note) }.width(min: 60, ideal: 160)
                }
                .contextMenu(forSelectionType: String.self) { ids in
                    Button("Open locus") { if let id = ids.first { model.open(id) } }
                    Button("Copy locus id") { copyToPasteboard(ids.sorted().joined(separator: "\n")) }
                } primaryAction: { ids in
                    if let id = ids.first { model.open(id) }
                }
                .frame(height: min(320, max(96, CGFloat(ins.count) * 24 + 50)))
            }
            if let tp = tv.tp53, !tp.isEmpty {
                DisclosureGroup("TP53 variants (\(tp.count)) — source: \(tp[0].source)", isExpanded: $showTP53) {
                    Grid(alignment: .leading, horizontalSpacing: 10, verticalSpacing: 2) {
                        GridRow { ForEach(["variant", "change", "coding", "clade", "tips", "nested in"], id: \.self) { Text($0).foregroundStyle(.secondary) } }
                        ForEach(Array(tp.enumerated()), id: \.offset) { _, t in
                            GridRow {
                                Text(t.mutationId).font(.system(size: 11, design: .monospaced)); Text(t.change); Text(t.coding ? "yes" : "no")
                                Text(t.cladeType); Text(t.tips.joined(separator: ", ")).font(.system(size: 10.5, design: .monospaced)).lineLimit(2)
                                Text(t.nestedIn)
                            }
                        }
                    }
                }
                .font(.system(size: 11.5))
            } else {
                Muted("no TP53 variants recorded for this patient")
            }
        }
    }
}
