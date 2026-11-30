// Layout maths of static/treeview.js (layout + treeSvg), as pure geometry: the SwiftUI view only draws.
import Foundation
import PTModels

/// treeview.js layout(): abstract coordinates (x in branch-length units or cladogram steps, y in tip rows).
public struct TreeLayout: Sendable {
    public struct Node: Sendable, Equatable {
        public var id: Int
        public var name: String?
        public var isTip: Bool
        /// x at the start of this node's branch (= parent's x)
        public var x0: Double
        /// x of the node itself (branch end)
        public var x: Double
        /// row (tips 0, 1, 2 …; internal = mean of first and last child)
        public var y: Double
        /// row span of the clade (tips: y)
        public var ymin: Double
        public var ymax: Double
        public var children: [Int]
    }
    /// by node id (pre-order ids are 0..<n)
    public var nodes: [Node]
    /// tip node ids, top to bottom
    public var tips: [Int]
    public var maxDepth: Double

    public static func compute(_ root: TreeNode, cladogram: Bool) -> TreeLayout {
        var nodes: [Int: Node] = [:]
        var tips: [Int] = []
        var maxDepth = 0.0
        func walk(_ n: TreeNode, _ depth: Double, isRoot: Bool) -> Node {
            let len = n.len.isFinite ? n.len : 0
            let x = depth + (cladogram ? (isRoot ? 0 : 1) : len)
            maxDepth = max(maxDepth, x)
            var node = Node(id: n.id, name: n.name, isTip: n.children.isEmpty, x0: depth, x: x, y: 0, ymin: 0, ymax: 0,
                            children: n.children.map(\.id))
            if n.children.isEmpty {
                node.y = Double(tips.count); node.ymin = node.y; node.ymax = node.y
                tips.append(n.id)
            } else {
                let kids = n.children.map { walk($0, x, isRoot: false) }
                node.y = (kids.first!.y + kids.last!.y) / 2
                node.ymin = kids.map(\.ymin).min()!
                node.ymax = kids.map(\.ymax).max()!
            }
            nodes[n.id] = node
            return node
        }
        _ = walk(root, 0, isRoot: true)
        if cladogram {                       // align tips at the right edge
            for t in tips { nodes[t]!.x = maxDepth }
        }
        let n = (nodes.keys.max() ?? -1) + 1
        var arr: [Node] = []
        arr.reserveCapacity(n)
        for i in 0..<n { if let v = nodes[i] { arr.append(v) } }
        return TreeLayout(nodes: arr, tips: tips, maxDepth: maxDepth)
    }

    public func node(_ id: Int) -> Node? { id >= 0 && id < nodes.count && nodes[id].id == id ? nodes[id] : nodes.first { $0.id == id } }
}

/// treeview.js treeSvg(): pixel geometry of the whole tree figure.
public struct TreeDrawing: Sendable {
    public struct Line: Sendable, Equatable {
        public var x1, y1, x2, y2: Double
    }
    public struct TipLabel: Sendable, Equatable {
        public var x, y: Double
        public var name: String
        public var isTP53: Bool
        public var isCarrier: Bool
    }
    public struct TP53Band: Sendable, Equatable {
        public var x, y, width, height: Double
        public var coding: Bool
        public var label: String
        public var labelX, labelY: Double
        public var tooltip: String
    }
    public enum MarkerShape: Sendable, Equatable {
        /// filled circle (TP / pending / unsure), radius 4.5
        case circle(radius: Double)
        /// "x" of two strokes (FP), half-size 4: (cx±4, cy±4)
        case cross(half: Double)
    }
    public struct Marker: Sendable, Equatable {
        /// index into the insertions passed in
        public var index: Int
        public var id: String
        public var cx, cy: Double
        public var shape: MarkerShape
        /// util.js elementKey (fill colour): L1 / Alu / SVA / ERV / other
        public var elementKey: String
        public var final: String
        /// false -> drawn as a hollow ring ("nonmono")
        public var monophyletic: Bool
        public var tooltip: String
        /// insertion label (when labels are on)
        public var label: String?
        public var labelX, labelY: Double
        /// leaders: marker -> tip end (optional), and the short tick before the label
        public var leaders: [Line]
    }
    public struct ScaleBar: Sendable, Equatable {
        public var line: Line
        public var text: String
        public var textX, textY: Double
        public var step: Double
    }

    public static let rowH = 13.0, top = 26.0, labW = 120.0, insLabW = 190.0

    public var width: Double
    public var height: Double
    public var layout: TreeLayout
    public var bands: [TP53Band]
    public var edges: [Line]
    public var tipLabels: [TipLabel]
    public var markers: [Marker]
    public var scaleBar: ScaleBar?
    /// x of the tip ends (X(maxDepth))
    public var tipX: Double

    /// `insertions` default to `view.insertions`; nil when the view has no tree.
    public static func make(view: TreeView, insertions: [TreeInsertion]? = nil, width: Double, cladogram: Bool,
                            labels: Bool) -> TreeDrawing? {
        guard let root = view.tree else { return nil }
        let ins = insertions ?? view.insertions ?? []
        let tp53 = view.tp53 ?? []
        let L = TreeLayout.compute(root, cladogram: cladogram)
        let plotW = width - labW - (labels ? insLabW : 0) - 20
        let md = L.maxDepth == 0 ? 1 : L.maxDepth
        func X(_ v: Double) -> Double { 10 + (v / md) * plotW }
        func Y(_ v: Double) -> Double { top + v * rowH }
        let H = top + Double(L.tips.count) * rowH + 30
        let tipX = X(L.maxDepth)

        var bands: [TP53Band] = []
        for t in tp53 {
            guard let nid = t.node, let n = L.node(nid) else { continue }
            let y0 = Y(n.ymin) - rowH / 2, y1 = Y(n.ymax) + rowH / 2
            let tipsTxt = "\(t.tips.count) colon\(t.tips.count == 1 ? "y" : "ies")"
            bands.append(TP53Band(x: X(n.x0), y: y0, width: tipX + labW - X(n.x0), height: y1 - y0, coding: t.coding,
                                  label: "\(t.gene) \(t.change)", labelX: X(n.x0) + 3, labelY: y0 - 2,
                                  tooltip: "\(t.gene) \(t.change) (\(t.mutationId)) · \(tipsTxt) · \(t.cladeType)" +
                                    (t.nestedIn.isEmpty ? "" : " · nested in \(t.nestedIn)")))
        }

        var edges: [Line] = []
        func walk(_ id: Int) {
            guard let n = L.node(id) else { return }
            edges.append(Line(x1: X(n.x0), y1: Y(n.y), x2: X(n.x), y2: Y(n.y)))
            if let f = n.children.first, let l = n.children.last, let fn = L.node(f), let ln = L.node(l) {
                edges.append(Line(x1: X(n.x), y1: Y(fn.y), x2: X(n.x), y2: Y(ln.y)))
                n.children.forEach(walk)
            }
        }
        walk(root.id)

        let tp53Tips = Set(tp53.flatMap(\.tips))
        let carrierTips = Set(ins.flatMap(\.carriers))
        let tipLabels = L.tips.compactMap { L.node($0) }.map { t in
            TipLabel(x: tipX + 4, y: Y(t.y) + 3.5, name: t.name ?? "", isTP53: tp53Tips.contains(t.name ?? "\u{0}"),
                     isCarrier: carrierTips.contains(t.name ?? "\u{0}"))
        }

        // insertion markers: grouped per branch, spread along the branch
        var byNode: [Int: [Int]] = [:]
        for (i, d) in ins.enumerated() { if let n = d.node, L.node(n) != nil { byNode[n, default: []].append(i) } }
        var markers: [Marker] = []
        for nid in byNode.keys.sorted() {
            let list = byNode[nid]!, n = L.node(nid)!
            let xa = X(n.x0), xb = X(n.x), y = Y(n.y)
            let k = Double(list.count)
            for (j, i) in list.enumerated() {
                let d = ins[i], jd = Double(j)
                let f = (jd + 1) / (k + 1)
                let cx = xb - xa > 14 ? xa + (xb - xa) * f : xb - 4 - jd * 9
                var leaders: [Line] = []
                var label: String? = nil
                let ly = y + jd * 11 - ((k - 1) * 11) / 2
                if labels {
                    label = "\(d.id) \(d.class.map { $0.isEmpty ? "" : "· \($0)" } ?? "")"
                    if tipX > cx + 6 { leaders.append(Line(x1: cx + 5, y1: y, x2: tipX, y2: y)) }
                    leaders.append(Line(x1: tipX + labW - 12, y1: ly, x2: tipX + labW - 3, y2: ly))
                }
                markers.append(Marker(index: i, id: d.id, cx: cx, cy: y,
                                      shape: d.final == "FP" ? .cross(half: 4) : .circle(radius: 4.5),
                                      elementKey: ReviewLogic.elementKey(d.class), final: d.final,
                                      monophyletic: d.monophyletic, tooltip: markerTooltip(d), label: label,
                                      labelX: tipX + labW, labelY: ly + 3.5, leaders: leaders))
            }
        }

        var bar: ScaleBar? = nil
        if !cladogram {
            let step = niceScale(L.maxDepth / 6)
            bar = ScaleBar(line: Line(x1: X(0), y1: H - 12, x2: X(step), y2: H - 12), text: "\(fmtInt(step)) SNVs",
                           textX: X(step) + 4, textY: H - 8, step: step)
        }
        return TreeDrawing(width: width, height: H, layout: L, bands: bands, edges: edges, tipLabels: tipLabels,
                           markers: markers, scaleBar: bar, tipX: tipX)
    }

    /// treeview.js niceScale: smallest of 1, 2, 5, 10 × 10^floor(log10 v) that is ≥ v.
    public static func niceScale(_ v: Double) -> Double {
        let vv = v == 0 || !v.isFinite ? 1 : v
        let p = pow(10, floor(log10(vv)))
        return [1.0, 2, 5, 10].map { $0 * p }.first { $0 >= v } ?? p
    }

    /// util.js fmtInt: rounded, en-US thousands separators.
    public static func fmtInt(_ v: Double) -> String {
        let n = Int((v).rounded(.toNearestOrAwayFromZero))
        let f = NumberFormatter()
        f.locale = Locale(identifier: "en_US"); f.numberStyle = .decimal; f.maximumFractionDigits = 0
        return f.string(from: NSNumber(value: n)) ?? String(n)
    }

    /// util.js verdictPill: (css class, text, tooltip) of a review.
    public static func verdictPill(verdict: String, final: String?, secondRequired: Bool, note: String,
                                   note2: String) -> (cls: String, text: String, tip: String) {
        if !secondRequired { return ("v-\(verdict)", verdict, note) }
        let f = final ?? "pending"
        let text = ["TP": "TP ✓✓", "pending": "TP · 2nd?", "FP": "TP → FP", "unsure": "TP → unsure"][f] ?? f
        let what = ["TP": "genuine TP: first review TP, second sign-off TP",
                    "pending": "first review TP — awaiting the second sign-off",
                    "FP": "first review TP, REJECTED (FP) at the second review",
                    "unsure": "first review TP, unsure at the second review"][f] ?? ""
        let tip = [what, note, note2.isEmpty ? "" : "2nd: " + note2].filter { !$0.isEmpty }.joined(separator: "\n")
        return ("v-\(f)", text, tip)
    }

    /// The marker tooltip of treeview.js.
    public static func markerTooltip(_ d: TreeInsertion) -> String {
        let vp = verdictPill(verdict: d.verdict, final: d.final, secondRequired: d.secondRequired, note: d.note, note2: d.note2)
        var s = "\(d.id) · \(vp.text)\(d.note.isEmpty ? "" : " — " + d.note)\n"
        s += "\(d.class ?? "?")\(d.classReviewer != nil ? " (reviewer; pipeline \(d.classPipeline ?? "?"))" : "") · \(d.conclusion ?? "")\n"
        s += "\(d.nCarriers) carrier(s) (\(d.carriersSource))"
        if !d.monophyletic { s += " · NOT monophyletic: clade also has \(d.extra.count) non-carrier tip(s)" }
        if !d.inTp53Clade.isEmpty { s += "\ninside TP53 clade: " + d.inTp53Clade.joined(separator: ", ") }
        return s + "\nclick to open"
    }
}
