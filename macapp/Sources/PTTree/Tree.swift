// PTTree — port of insertion_review/tree.py: Newick parsing, node indexing, MRCA placement of carrier
// sets, TP53 clades, tree-file discovery, and the TreeView builder. Pure: every input is passed in.
import Foundation
import PTBase
import PTModels

// MARK: - Newick

public enum Newick {
    /// tree.parse_newick: nested nodes; tolerant of internal labels and missing lengths (0). Node ids are
    /// assigned in pre-order (tree._index), so the result is the TreeView `tree` as is.
    public static func parse(_ text: String) throws -> TreeNode {
        var s = Array(text.trimmingCharacters(in: .whitespacesAndNewlines).utf8)
        while s.last == UInt8(ascii: ";") { s.removeLast() }
        var i = 0
        var nextID = 0
        let lp = UInt8(ascii: "("), rp = UInt8(ascii: ")"), comma = UInt8(ascii: ","), colon = UInt8(ascii: ":")

        func at(_ k: Int) throws -> UInt8 {
            guard k < s.count else { throw PTError("newick: unexpected end at \(k)") }
            return s[k]
        }
        func node() throws -> TreeNode {
            let id = nextID
            nextID += 1
            var children: [TreeNode] = []
            if try at(i) == lp {
                i += 1
                while true {
                    children.append(try node())
                    let c = try at(i)
                    if c == comma { i += 1; continue }
                    if c == rp { i += 1; break }
                    throw PTError("newick: unexpected '\(Character(UnicodeScalar(c)))' at \(i)")
                }
            }
            var j = i
            while i < s.count, s[i] != comma, s[i] != lp, s[i] != rp, s[i] != colon { i += 1 }
            var name: String? = String(decoding: s[j..<i], as: UTF8.self)
                .trimmingCharacters(in: .whitespacesAndNewlines).trimmingCharacters(in: CharacterSet(charactersIn: "'"))
            if name?.isEmpty == true { name = nil }
            var length = 0.0
            if i < s.count, s[i] == colon {
                i += 1
                j = i
                while i < s.count, s[i] != comma, s[i] != lp, s[i] != rp { i += 1 }
                let t = String(decoding: s[j..<i], as: UTF8.self).trimmingCharacters(in: .whitespacesAndNewlines)
                if !t.isEmpty {
                    guard let v = Double(t) else { throw PTError("newick: bad branch length '\(t)'") }
                    length = v
                }
            }
            return TreeNode(id: id, name: name, len: length, children: children)
        }
        return try node()
    }
}

// MARK: - Indexed tree

/// tree._index: nodes by pre-order id, parents, and tip sets. In pre-order the tips below a node are a
/// contiguous run of the tip order, so each tip set is stored as a range `[tipLo, tipHi)`.
public struct IndexedTree: Sendable {
    public let root: TreeNode
    /// nodes[id] (children included)
    public let nodes: [TreeNode]
    public let parent: [Int?]
    /// tip names in pre-order (nil = unnamed tip)
    public let tipNames: [String?]
    public let tipRange: [Range<Int>]
    private let tipIndex: [String: Int]

    public init(_ root: TreeNode) {
        var nodes: [TreeNode] = [], parent: [Int?] = [], ranges: [Range<Int>] = [], tips: [String?] = []
        func walk(_ n: TreeNode, _ par: Int?) {
            let nid = nodes.count
            nodes.append(n); parent.append(par); ranges.append(0..<0)
            let lo = tips.count
            if n.children.isEmpty { tips.append(n.name) }
            for c in n.children { walk(c, nid) }
            ranges[nid] = lo..<tips.count
        }
        walk(root, nil)
        self.root = root; self.nodes = nodes; self.parent = parent; self.tipRange = ranges; self.tipNames = tips
        var idx: [String: Int] = [:]
        for (i, t) in tips.enumerated() { if let t, idx[t] == nil { idx[t] = i } }
        tipIndex = idx
    }

    /// Distinct named tips (tree.json `n_tips` = len(tipsets[root])).
    public var tipSet: Set<String> { Set(tipIndex.keys) }
    public func contains(_ tip: String) -> Bool { tipIndex[tip] != nil }

    /// Named tips below `node` (its tip set).
    public func tips(of node: Int) -> [String] { tipNames[tipRange[node]].compactMap { $0 } }

    /// Tip set of `a` is a subset of tip set of `b`.
    public func isSubclade(_ a: Int, of b: Int) -> Bool {
        tipRange[b].lowerBound <= tipRange[a].lowerBound && tipRange[a].upperBound <= tipRange[b].upperBound
    }

    /// tree.place: smallest clade containing every in-tree carrier; `monophyletic` = no non-carrier tip in it.
    public func place(_ carriers: [String]) -> Placement {
        let inTree = Set(carriers.filter { tipIndex[$0] != nil })
        if inTree.isEmpty {
            return Placement(node: nil, monophyletic: false, extra: [], missing: carriers.sorted(), cladeSize: nil)
        }
        let idx = inTree.map { tipIndex[$0]! }
        let lo = idx.min()!, hi = idx.max()! + 1
        var best = 0
        for nid in 0..<nodes.count {      // pre-order: deeper nodes come later; keep the smallest superset
            let r = tipRange[nid]
            if r.lowerBound <= lo, hi <= r.upperBound, r.count <= tipRange[best].count { best = nid }
        }
        let clade = tips(of: best)
        let extra = Array(Set(clade).subtracting(inTree)).sorted()
        let missing = Array(Set(carriers).subtracting(inTree)).sorted()
        return Placement(node: best, monophyletic: extra.isEmpty, extra: extra, missing: missing,
                         cladeSize: Set(clade).count)
    }
}

// MARK: - TP53 clades

/// One row of `~/Documents/TP53_HSPC_trees/index.tsv` (columns used by tree.tp53_clades).
public struct TP53Row: Equatable, Sendable {
    public var pdID: String
    public var gene: String
    public var proteinChange: String
    public var mutationID: String
    public var cladeType: String
    public var coding: String
    public var nestedIn: String
    public var tips: String
    public init(pdID: String, gene: String, proteinChange: String, mutationID: String, cladeType: String,
                coding: String, nestedIn: String, tips: String) {
        self.pdID = pdID; self.gene = gene; self.proteinChange = proteinChange; self.mutationID = mutationID
        self.cladeType = cladeType; self.coding = coding; self.nestedIn = nestedIn; self.tips = tips
    }

    /// Parses the index.tsv text (csv.DictReader, tab-delimited, '"' quoting).
    public static func parse(tsv text: String) -> [TP53Row] {
        let recs = TSV.records(text)
        guard let header = recs.first else { return [] }
        var col: [String: Int] = [:]
        for (i, h) in header.enumerated() where col[h] == nil { col[h] = i }
        func get(_ r: [String], _ k: String) -> String {
            guard let i = col[k], i < r.count else { return "" }
            return r[i]
        }
        return recs.dropFirst().filter { !($0.count == 1 && $0[0].isEmpty) }.map { r in
            TP53Row(pdID: get(r, "pd_id"), gene: get(r, "gene"), proteinChange: get(r, "protein_change"),
                    mutationID: get(r, "mutation_id"), cladeType: get(r, "clade_type"), coding: get(r, "coding"),
                    nestedIn: get(r, "nested_in"), tips: get(r, "tips"))
        }
    }
}

enum TSV {
    /// Python csv.reader(delimiter='\t') records: quoted fields may hold tabs, newlines and "" escapes.
    static func records(_ text: String) -> [[String]] {
        var out: [[String]] = []
        var row: [String] = []
        var field: [UInt8] = []
        var inQuotes = false, fieldStart = true
        let b = Array(text.utf8)
        var i = 0
        func endField() { row.append(String(decoding: field, as: UTF8.self)); field.removeAll(); fieldStart = true }
        func endRow() { endField(); out.append(row); row = [] }
        while i < b.count {
            let c = b[i]
            if inQuotes {
                if c == UInt8(ascii: "\"") {
                    if i + 1 < b.count, b[i + 1] == UInt8(ascii: "\"") { field.append(c); i += 1 } else { inQuotes = false }
                } else { field.append(c) }
            } else if c == UInt8(ascii: "\"") && fieldStart {
                inQuotes = true; fieldStart = false
            } else if c == UInt8(ascii: "\t") {
                endField()
            } else if c == UInt8(ascii: "\n") || c == UInt8(ascii: "\r") {
                if c == UInt8(ascii: "\r"), i + 1 < b.count, b[i + 1] == UInt8(ascii: "\n") { i += 1 }
                endRow()
            } else {
                field.append(c); fieldStart = false
            }
            i += 1
        }
        if !field.isEmpty || !row.isEmpty { endRow() }
        return out
    }
}

// MARK: - Builder

public enum TreeBuilder {
    /// The "no tree" error message of tree.build.
    public static func noTreeError(_ patient: String) -> String {
        "no \(patient).tree in the results dir or patients/"
    }

    /// tree.find_tree: `<resultsDir>/<P>.tree`, else the first (sorted) `<dir>/*/<P>/<P>.tree` of each dir.
    public static func findTree(patient: String, resultsDir: URL?, patientsDirs: [URL]) -> URL? {
        let fm = FileManager.default
        if let rd = resultsDir {
            let p = rd.appendingPathComponent("\(patient).tree")
            if fm.fileExists(atPath: p.path) { return p }
        }
        for d in patientsDirs {
            guard let subs = try? fm.contentsOfDirectory(atPath: d.path) else { continue }
            let hits = subs.map { d.appendingPathComponent($0).appendingPathComponent(patient).appendingPathComponent("\(patient).tree") }
                .filter { fm.fileExists(atPath: $0.path) }
                .sorted { $0.path < $1.path }
            if let h = hits.first { return h }
        }
        return nil
    }

    /// Default tree search dirs (config.patients_dir + extra_patients_dirs): `<repo>/patients` (pass the repo),
    /// then ~/Documents/PEAR_TREE/patients.
    public static func defaultPatientsDirs(repo: URL? = nil) -> [URL] {
        var out: [URL] = []
        if let repo { out.append(repo.appendingPathComponent("patients")) }
        out.append(FileManager.default.homeDirectoryForCurrentUser.appendingPathComponent("Documents/PEAR_TREE/patients"))
        return out
    }

    public static let defaultTP53Index = FileManager.default.homeDirectoryForCurrentUser
        .appendingPathComponent("Documents/TP53_HSPC_trees/index.tsv")

    /// tree.tp53_clades: this patient's rows (pd_id may list several ids joined by '+' / spaces), tips limited
    /// to those in the tree, each placed on the tree. `source` = the index path shown in the UI.
    public static func tp53Clades(patient: String, rows: [TP53Row], tree: IndexedTree, source: String) -> [TP53Clade] {
        rows.compactMap { r in
            let ids = r.pdID.replacingOccurrences(of: "+", with: " ").split(whereSeparator: { $0.isWhitespace }).map(String.init)
            guard ids.contains(patient) else { return nil }
            let ts = r.tips.split(separator: ",", omittingEmptySubsequences: false)
                .map { $0.trimmingCharacters(in: .whitespacesAndNewlines) }.filter { !$0.isEmpty }
            let inTree = ts.filter { tree.contains($0) }
            let placement = inTree.isEmpty
                ? Placement(node: nil, monophyletic: false, extra: nil, missing: nil, cladeSize: nil)
                : tree.place(inTree)
            return TP53Clade(gene: r.gene.isEmpty ? "TP53" : r.gene, change: r.proteinChange, mutationId: r.mutationID,
                             cladeType: r.cladeType, coding: r.coding.lowercased() != "no", nestedIn: r.nestedIn,
                             tips: inTree, tipsMissing: ts.filter { !tree.contains($0) }, source: source,
                             placement: placement)
        }
    }

    /// Python truthiness of a pipeline value -> its text (nil for None / "" / 0 / false).
    static func truthy(_ v: JSONValue?) -> String? {
        switch v {
        case .string(let s)?: return s.isEmpty ? nil : s
        case .number(let n)?: return n == 0 ? nil : JSONValue.number(n).text
        case .bool(let b)?: return b ? "True" : nil
        default: return nil
        }
    }
    static func truthy(_ s: String?) -> String? { (s?.isEmpty ?? true) ? nil : s }

    /// Python str() of a somatic cell (used for the xlsx `carriers` column).
    static func pyStr(_ v: JSONValue) -> String {
        if case .number(let n) = v, n == n.rounded(), abs(n) < 9e15 {
            return String(Int64(n))   // xlsx ints come through as ints
        }
        return v.text
    }

    /// One insertion on the tree (tree.build's loop body).
    public static func place(_ x: TreeInsertionInput, final: String, secondRequired: Bool, tree: IndexedTree,
                             tp53: [TP53Clade]) -> TreeInsertion {
        let so = x.somatic ?? [:]
        var carriers = x.jointCarriers, src = "joint.tsv"
        if carriers.isEmpty, let c = so["carriers"], truthy(c) != nil {
            carriers = pyStr(c).split(separator: ",", omittingEmptySubsequences: false)
                .map { $0.trimmingCharacters(in: .whitespacesAndNewlines) }.filter { !$0.isEmpty }
            src = "somatic xlsx"
        }
        let p = tree.place(carriers)
        var inTP53: [String] = []
        if let pn = p.node {
            for t in tp53 { if let tn = t.node, tree.isSubclade(pn, of: tn) { inTP53.append(t.change) } }
        }
        let pipelineClass = truthy(x.annotationClass) ?? truthy(so["element_class"])
        return TreeInsertion(
            id: x.id, verdict: x.verdict, note: x.note, carriers: carriers, verdict2: x.verdict2, note2: x.note2,
            final: final, secondRequired: secondRequired, carriersSource: src,
            class: truthy(x.annClass) ?? pipelineClass, classPipeline: pipelineClass, classReviewer: truthy(x.annClass),
            element: truthy(x.annotationElement) ?? truthy(so["element"]),
            conclusion: truthy(x.annotationConclusion) ?? truthy(so["conclusion"]),
            kind: truthy(so["kind"]) ?? truthy(x.parsedKind),
            tier: so["tier"].flatMap { $0 == .null ? nil : $0.text },
            inTp53Clade: inTP53, placement: p)
    }

    /// tree.build. `inputs` in review order (oldest first; DocumentStore.treeInputs gives that order);
    /// rows whose FINAL verdict is not in `verdicts` are skipped (empty `verdicts` keeps all).
    /// `newick` nil -> the "no tree" TreeView.
    public static func build(patient: String, newick: String?, treeFile: String?, tp53Rows: [TP53Row],
                             tp53Source: String = TreeBuilder.defaultTP53Index.path,
                             inputs: [TreeInsertionInput], verdicts: [String] = ["TP"]) throws -> TreeView {
        guard let newick else {
            return TreeView(patient: patient, treeFile: nil, nTips: nil, tree: nil, tp53: nil, insertions: nil,
                            verdicts: nil, error: noTreeError(patient))
        }
        let root = try Newick.parse(newick)
        let tree = IndexedTree(root)
        let tp53 = tp53Clades(patient: patient, rows: tp53Rows, tree: tree, source: tp53Source)
        var ins: [TreeInsertion] = []
        for x in inputs where LocusID.locusOK(x.id) {
            let eff = ReviewLogic.effectiveClass(reviewer: x.annClass, pipeline: x.annotationClass)
            guard !x.verdict.isEmpty else { continue }
            let final = ReviewLogic.finalVerdict(verdict: x.verdict, verdict2: x.verdict2, cls: eff)
            if !verdicts.isEmpty && !verdicts.contains(final) { continue }
            ins.append(place(x, final: final, secondRequired: ReviewLogic.secondRequired(verdict: x.verdict, cls: eff),
                             tree: tree, tp53: tp53))
        }
        return TreeView(patient: patient, treeFile: treeFile, nTips: tree.tipSet.count, tree: root, tp53: tp53,
                        insertions: ins, verdicts: verdicts)
    }

    /// Convenience: reads the tree file + TP53 index from disk (missing index -> no TP53 clades).
    public static func build(patient: String, treeURL: URL?, tp53Index: URL = TreeBuilder.defaultTP53Index,
                             inputs: [TreeInsertionInput], verdicts: [String] = ["TP"]) throws -> TreeView {
        let newick = try treeURL.map { try String(contentsOf: $0, encoding: .utf8) }
        let rows = (try? String(contentsOf: tp53Index, encoding: .utf8)).map { TP53Row.parse(tsv: $0) } ?? []
        return try build(patient: patient, newick: newick, treeFile: treeURL?.path, tp53Rows: rows,
                         tp53Source: tp53Index.path, inputs: inputs, verdicts: verdicts)
    }
}
