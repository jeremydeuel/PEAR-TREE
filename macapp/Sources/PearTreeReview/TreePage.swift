// Patient tree page (treeview.js): reviewed insertions on the branch above their carriers' MRCA, TP53 clades shaded.
// Geometry comes ready-made from PTTree.TreeDrawing; this file only draws it (Core Graphics, zoomable scroll view).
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

/// Draws a PTTree.TreeDrawing (branches, tip labels, TP53 bands, scale bar) but lays the insertions out itself:
/// markers stay inside their branch (evenly spaced; a branch that cannot hold them at the minimum spacing gets
/// one "×N" badge whose click menu lists the loci), and insertion labels go into a column where every label has
/// its own row (pushed apart, connector to its marker; the figure grows downwards when needed).
final class TreePainter: Painter {
    let dr: TreeDrawing
    private struct Mk { var cx, cy: CGFloat; var d: TreeInsertion }
    private struct Badge { var x, y, w: CGFloat; var list: [TreeInsertion] }
    private struct Lab { var text: String; var x, y, ly: CGFloat; var fromX: CGFloat; var tip: String; var id: String? }
    private var marks: [Mk] = []
    private var badges: [Badge] = []
    private var labs: [Lab] = []
    private var labelX: CGFloat = 0
    private var tipX: CGFloat = 0
    static let minSpacing: CGFloat = 9, labelLine: CGFloat = 12

    init(_ dr: TreeDrawing, view: TreeView, labels: Bool, onOpen: @escaping (String) -> Void) {
        self.dr = dr
        super.init()
        let L = dr.layout
        let ins = view.insertions ?? []
        let plotW = dr.width - TreeDrawing.labW - (labels ? TreeDrawing.insLabW : 0) - 20
        let md = L.maxDepth == 0 ? 1 : L.maxDepth
        func X(_ v: Double) -> CGFloat { CGFloat(10 + (v / md) * plotW) }
        func Y(_ v: Double) -> CGFloat { CGFloat(TreeDrawing.top + v * TreeDrawing.rowH) }
        tipX = X(L.maxDepth)
        labelX = tipX + CGFloat(TreeDrawing.labW)
        let badgeFont = NSFont.monospacedSystemFont(ofSize: 10, weight: .bold)

        var byNode: [Int: [TreeInsertion]] = [:]
        for d in ins { if let n = d.node, L.node(n) != nil { byNode[n, default: []].append(d) } }
        for nid in byNode.keys.sorted() {
            let list = byNode[nid]!, n = L.node(nid)!
            let xa = X(n.x0), xb = X(n.x), y = Y(n.y)
            let len = xb - xa
            let capacity = max(len >= 6 ? 1 : 0, Int((len - 4) / Self.minSpacing))
            if list.count <= capacity {
                for (j, d) in list.enumerated() {
                    let f = CGFloat(j + 1) / CGFloat(list.count + 1)
                    marks.append(Mk(cx: xa + len * f, cy: y, d: d))
                }
            } else {
                let text = "×\(list.count)"
                let w = (text as NSString).size(withAttributes: [.font: badgeFont]).width + 10
                let cx = max(xa + len / 2, w / 2 + 2)
                badges.append(Badge(x: cx - w / 2, y: y - 7, w: w, list: list))
            }
        }

        // label column
        if labels {
            var items: [Lab] = marks.map { m in
                Lab(text: "\(m.d.id)\(m.d.class.map { " · \($0)" } ?? "")", x: m.cx, y: m.cy, ly: m.cy, fromX: m.cx + 5,
                    tip: TreeDrawing.markerTooltip(m.d), id: m.d.id)
            }
            items += badges.map { b in
                Lab(text: "×\(b.list.count) insertions (\(Self.summary(b.list)))", x: b.x + b.w / 2, y: b.y + 7, ly: b.y + 7,
                    fromX: b.x + b.w, tip: Self.listTip(b.list), id: nil)
            }
            items.sort { ($0.y, $0.x) < ($1.y, $1.x) }
            var last = -CGFloat.infinity
            for i in items.indices {
                items[i].ly = max(items[i].y, last + Self.labelLine)
                last = items[i].ly
            }
            labs = items
        }
        let lastY = labs.last.map { $0.ly + 14 } ?? 0
        size = CGSize(width: dr.width, height: max(dr.height, lastY))

        for b in dr.bands { regions.add(CGRect(x: b.x, y: b.y, width: b.width, height: b.height), tip: b.tooltip) }
        let mono = NSFont.monospacedSystemFont(ofSize: 10, weight: .regular)
        for l in labs {
            let w = (l.text as NSString).size(withAttributes: [.font: mono]).width
            if let id = l.id {
                regions.add(CGRect(x: labelX, y: l.ly - 10, width: w, height: 13), tip: l.tip, action: { onOpen(id) },
                            copy: [("Copy locus id", id)])
            }
        }
        for m in marks {
            let id = m.d.id
            regions.add(CGRect(x: m.cx - 6, y: m.cy - 6, width: 12, height: 12), tip: TreeDrawing.markerTooltip(m.d),
                        action: { onOpen(id) }, copy: [("Copy locus id", id)])
        }
        for b in badges {
            let list = b.list
            let r = CGRect(x: b.x, y: b.y, width: b.w, height: 14)
            regions.add(r, tip: Self.listTip(list) + "\nclick: choose a locus", action: { [weak self] in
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
        if labels {
            for l in labs where l.id == nil {
                let w = (l.text as NSString).size(withAttributes: [.font: mono]).width
                regions.add(CGRect(x: labelX, y: l.ly - 10, width: w, height: 13), tip: l.tip)
            }
        }
    }

    static func summary(_ list: [TreeInsertion]) -> String {
        var n: [String: Int] = [:]
        for d in list { n[d.final.isEmpty ? d.verdict : d.final, default: 0] += 1 }
        return ["TP", "pending", "unsure", "FP"].compactMap { k in n[k].map { "\($0) \(k)" } }.joined(separator: ", ")
    }
    static func listTip(_ list: [TreeInsertion]) -> String {
        let lines = list.prefix(30).map { "\($0.id) · \($0.class ?? "?") · \($0.final)" }
        return "\(list.count) insertions on this branch (\(summary(list)))\n" + lines.joined(separator: "\n") +
            (list.count > 30 ? "\n… \(list.count - 30) more" : "")
    }

    private func markerColors(_ d: TreeInsertion) -> NSColor { P.repeatColor(ReviewLogic.elementKey(d.class)) }

    override func draw(_ g: Gfx, dirty: CGRect) {
        let mono = NSFont.monospacedSystemFont(ofSize: 10, weight: .regular)
        let monoB = NSFont.monospacedSystemFont(ofSize: 10, weight: .bold)
        var used: [String: CGFloat] = [:]       // clades on the same node: labels side by side
        for b in dr.bands {
            let r = CGRect(x: b.x, y: b.y, width: b.width, height: b.height)
            g.fill(r, P.bad.alpha(b.coding ? 0.12 : 0.06))
            g.stroke(r, P.bad, 1, dash: b.coding ? nil : [4, 3])
            let key = "\(Int(b.labelX)),\(Int(b.labelY))"
            let dx = used[key] ?? 0
            let w = g.text(b.label, b.labelX + dx, b.labelY, font: monoB, color: P.bad)
            used[key] = dx + w + 10
        }
        g.strokePath(P.fg, 1) { p in
            for e in dr.edges { p.move(to: CGPoint(x: e.x1, y: e.y1)); p.addLine(to: CGPoint(x: e.x2, y: e.y2)) }
        }
        for t in dr.tipLabels where t.y > dirty.minY - 12 && t.y - 12 < dirty.maxY {
            g.text(t.name, t.x, t.y, font: t.isCarrier ? monoB : mono, color: t.isTP53 ? P.bad : t.isCarrier ? P.fg : P.muted)
        }
        // label column + leaders (under the markers)
        for l in labs {
            if tipX > l.fromX + 1 { g.line(l.fromX, l.y, tipX, l.y, P.line, 0.7, dash: [2, 2]) }
            g.line(labelX - 14, l.y, labelX - 3, l.ly - 3.5, P.muted.alpha(0.6), 0.7)
            g.text(l.text, labelX, l.ly, font: l.id == nil ? monoB : mono, color: l.id == nil ? P.muted : P.fg)
        }
        for m in marks { drawMarker(g, m.cx, m.cy, m.d) }
        for b in badges {
            let r = CGRect(x: b.x, y: b.y, width: b.w, height: 14)
            let path = CGPath(roundedRect: r, cornerWidth: 7, cornerHeight: 7, transform: nil)
            let main = Dictionary(grouping: b.list, by: { ReviewLogic.elementKey($0.class) }).max { $0.value.count < $1.value.count }?.key ?? "other"
            g.ctx.setFillColor(P.card.cgColor); g.ctx.addPath(path); g.ctx.fillPath()
            g.ctx.setStrokeColor(P.repeatColor(main).cgColor); g.ctx.setLineWidth(1.5); g.ctx.addPath(path); g.ctx.strokePath()
            g.text("×\(b.list.count)", r.midX, r.minY + 10.5, font: NSFont.monospacedSystemFont(ofSize: 10, weight: .bold), anchor: .center)
        }
        if let s = dr.scaleBar {
            g.line(s.line.x1, s.line.y1, s.line.x2, s.line.y2, P.fg, 1.5)
            g.text(s.text, s.textX, s.textY, font: mono, color: P.muted)
        }
    }

    private func drawMarker(_ g: Gfx, _ cx: CGFloat, _ cy: CGFloat, _ d: TreeInsertion) {
        let col = markerColors(d)
        if d.final == "FP" {
            g.strokePath(col, 2.2) { p in
                p.move(to: CGPoint(x: cx - 4, y: cy - 4)); p.addLine(to: CGPoint(x: cx + 4, y: cy + 4))
                p.move(to: CGPoint(x: cx - 4, y: cy + 4)); p.addLine(to: CGPoint(x: cx + 4, y: cy - 4))
            }
            return
        }
        let r: CGFloat = 4.5
        let rect = CGRect(x: cx - r, y: cy - r, width: 2 * r, height: 2 * r)
        let alpha: CGFloat = d.final == "unsure" ? 0.35 : d.final == "pending" ? 0.15 : 1
        g.ctx.setFillColor(col.alpha(alpha).cgColor); g.ctx.fillEllipse(in: rect)
        g.ctx.saveGState()
        if d.final == "pending" { g.ctx.setStrokeColor(P.ok.cgColor); g.ctx.setLineWidth(1.5); g.ctx.setLineDash(phase: 0, lengths: [2, 1.5]) }
        else if d.final == "unsure" { g.ctx.setStrokeColor(P.fg.cgColor); g.ctx.setLineWidth(1) }
        else { g.ctx.setStrokeColor(P.card.cgColor); g.ctx.setLineWidth(1.2) }
        if !d.monophyletic { g.ctx.setStrokeColor(P.warn.cgColor); g.ctx.setLineWidth(2.5); g.ctx.setLineDash(phase: 0, lengths: []) }
        g.ctx.strokeEllipse(in: rect)
        g.ctx.restoreGState()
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
        let sv = NSScrollView()
        sv.hasVerticalScroller = true; sv.hasHorizontalScroller = true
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

struct TreePage: View {
    @Bindable var model: DocumentModel
    let width: CGFloat
    @State private var showTP53 = false

    var body: some View {
        VStack(alignment: .leading, spacing: 6) {
            controls
            if let tv = model.treeView {
                if let err = tv.error, tv.tree == nil {
                    VStack(alignment: .leading, spacing: 10) {
                        Text(err).foregroundStyle(Color(P.bad))
                        Text("Attach the patient's Newick tree file to place the reviewed insertions on it.").foregroundStyle(.secondary)
                        Button("Choose Tree File…") { chooseTree() }.controlSize(.large)
                    }
                    .padding(20)
                    Spacer()
                } else if let dr = TreeDrawing.make(view: tv, width: Double(max(700, width - 40)), cladogram: model.cladogram,
                                                    labels: model.effectiveTreeLabels) {
                    let ins = tv.insertions ?? []
                    HStack(spacing: 6) {
                        Text("\(tv.patient) · \(tv.nTips ?? 0) colonies · tree: \(tv.treeFile.map { URL(fileURLWithPath: $0).lastPathComponent } ?? "embedded")" +
                             (model.treeFileInfo?.match.map { " (\($0.replacingOccurrences(of: "tips ", with: "")) tips are colonies of this run)" } ?? ""))
                            .help(tv.treeFile ?? "")
                        Button("change…") { chooseTree() }.buttonStyle(.link)
                        Button("remove") { model.detachTree() }.buttonStyle(.link)
                    }
                    .font(.system(size: 11)).foregroundStyle(.secondary).padding(.horizontal, 14)
                    legend(ins, tv)
                    VSplitView {
                        ZoomPainterHost(painter: TreePainter(dr, view: tv, labels: model.effectiveTreeLabels) { [weak model] id in model?.open(id) },
                                        zoom: $model.treeZoom)
                            .frame(maxWidth: .infinity, minHeight: 200, maxHeight: .infinity)
                        tables(ins, tv).frame(maxWidth: .infinity, minHeight: 120, idealHeight: 220, alignment: .topLeading)
                    }
                }
            } else {
                ProgressView("loading tree…").frame(maxWidth: .infinity, maxHeight: .infinity)
            }
        }
        .padding(.top, 8)
        .onAppear { if model.treeView == nil { model.buildTree() } }
    }

    private func chooseTree() {
        NSApp.sendAction(#selector(DocWindowController.chooseTreeFile(_:)), to: nil, from: nil)
    }

    private var controls: some View {
        HStack(spacing: 12) {
            Text("show verdicts:").foregroundStyle(.secondary)
            ForEach(["TP", "pending", "unsure", "FP"], id: \.self) { v in
                Toggle(isOn: Binding(get: { model.treeVerdicts.contains(v) },
                                     set: { on in if on { model.treeVerdicts.insert(v) } else { model.treeVerdicts.remove(v) } })) {
                    let vi = verdictInfo(Review(verdict: v == "pending" ? "TP" : v, secondRequired: v == "pending" ? true : nil, final: v == "pending" ? "pending" : nil))
                    Pill(text: ["TP": "TP (genuine)", "pending": "TP · 2nd pending", "unsure": "unsure", "FP": "FP"][v]!, bg: vi.bg, fg: vi.fg, dashed: vi.dashed)
                }
                .toggleStyle(.checkbox)
            }
            Toggle("cladogram", isOn: $model.cladogram).toggleStyle(.checkbox)
                .help("equal branch lengths (topology only); default = branch length in SNVs")
            Toggle("insertion labels", isOn: Binding(get: { model.effectiveTreeLabels }, set: { model.treeLabelsChoice = $0 }))
                .toggleStyle(.checkbox)
                .help("default: on up to 25 insertions shown, off above (hover / click markers instead)")
            Spacer()
            Button { model.treeZoom = max(0.2, model.treeZoom / 1.25) } label: { Image(systemName: "minus.magnifyingglass") }.help("zoom out (or pinch)")
            Text("\(Int((model.treeZoom * 100).rounded()))%").font(.system(size: 11, design: .monospaced)).frame(width: 40)
            Button { model.treeZoom = min(8, model.treeZoom * 1.25) } label: { Image(systemName: "plus.magnifyingglass") }.help("zoom in (or pinch)")
            Button("100%") { model.treeZoom = 1 }
        }
        .padding(.horizontal, 14)
        .controlSize(.small)
    }

    private func legend(_ ins: [TreeInsertion], _ tv: TreeView) -> some View {
        let keys = Array(Set(ins.map { ReviewLogic.elementKey($0.class) })).sorted()
        return FlowLayout(spacing: 12) {
            ForEach(keys, id: \.self) { k in Swatch(color: P.repeatColor(k), label: k) }
            Muted("● TP  ◐ unsure (faint)  ◌ pending (dashed)  ✕ FP  ×N = N insertions on a short branch (click for the list)")
            if !(tv.tp53 ?? []).isEmpty { Swatch(color: P.bad.alpha(0.3), label: "TP53-mutant clade (dashed = non-coding)") }
            Muted("marker sits on the branch above the carriers' MRCA; orange ring = carriers not monophyletic; click a marker to open the locus")
        }
        .padding(.horizontal, 14)
    }

    @ViewBuilder private func tables(_ ins: [TreeInsertion], _ tv: TreeView) -> some View {
        VStack(alignment: .leading, spacing: 4) {
            if ins.isEmpty {
                Muted("no reviewed insertions with the selected verdicts yet").padding(.horizontal, 14)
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
                .font(.system(size: 11.5)).padding(.horizontal, 14).padding(.bottom, 6)
            } else {
                Muted("no TP53 variants recorded for this patient").padding(.horizontal, 14)
            }
        }
    }
}
