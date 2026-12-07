// DocumentTree — the tree view of a document from what the import stored in `meta`
// (tree_newick, tree_file, tp53_json = this patient's TP53 index rows, tp53_source) + the reviews.
import Foundation
import PTBase
import PTModels
import PTStore
import PTTree

public enum DocumentTree {
    /// GET api/tree: `verdicts` = final verdicts to keep (the Python default is ["TP"]).
    public static func build(store: DocumentStore, verdicts: [String] = ["TP"]) throws -> TreeView {
        let rows = tp53Rows(store)
        return try TreeBuilder.build(patient: store.patient, newick: store.meta("tree_newick"),
                                     treeFile: store.meta("tree_file"), tp53Rows: rows,
                                     tp53Source: store.meta("tp53_source") ?? TreeBuilder.defaultTP53Index.path,
                                     inputs: store.treeInputs(), verdicts: verdicts)
    }

    /// The TP53 index rows stored at import (only this patient's).
    public static func tp53Rows(_ store: DocumentStore) -> [TP53Row] {
        guard let s = store.meta("tp53_json"),
              let arr = try? JSONDecoder().decode([[String: String]].self, from: Data(s.utf8)) else { return [] }
        return arr.map { d in
            TP53Row(pdID: d["pd_id"] ?? "", gene: d["gene"] ?? "", proteinChange: d["protein_change"] ?? "",
                    mutationID: d["mutation_id"] ?? "", cladeType: d["clade_type"] ?? "", coding: d["coding"] ?? "",
                    nestedIn: d["nested_in"] ?? "", tips: d["tips"] ?? "")
        }
    }

    // MARK: - tree discovery / attach

    /// A tree candidate and how well it fits the run.
    public struct TreeMatch: Sendable, Equatable {
        public var url: URL
        public var tips: Int
        public var matched: Int
        /// meta `tree_match`: "name" (found as <P>.tree, the Python rule) or "tips k/n" (tip overlap)
        public var how: String
    }

    /// Tip names of a Newick file (nil when unreadable / unparseable).
    public static func tips(of url: URL) -> [String]? {
        guard let text = try? String(contentsOf: url, encoding: .utf8), let root = try? Newick.parse(text) else { return nil }
        return Array(IndexedTree(root).tipSet)
    }

    /// Colony names of a run: the genotypes.csv.gz header (`;`-separated, first cell empty).
    public static func runColonies(runDir: URL, patient: String) -> Set<String> {
        let f = runDir.appendingPathComponent("\(patient).genotypes.csv.gz")
        guard let r = try? LineReader(path: f.path), let h = r.next() else { return [] }
        return Set(h.split(separator: ";", omittingEmptySubsequences: false).dropFirst().map(String.init).filter { !$0.isEmpty })
    }

    /// Colony names stored in a document (meta `colonies_json`, else every locus' joint carriers).
    public static func colonies(_ store: DocumentStore) -> Set<String> {
        if let s = store.meta("colonies_json"), let a = try? JSONDecoder().decode([String].self, from: Data(s.utf8)), !a.isEmpty {
            return Set(a)
        }
        return Set(store.locusRows().flatMap(\.carriers))
    }

    /// Tree of a run. Order: (1) `<run>/<P>.tree`, then `<dir>/*/<P>/<P>.tree` of each patients dir (tree.find_tree:
    /// accepted by name, `how` = "name"); (2) any other `*.tree` in `<run>/` and in `<dir>/*/<X>/` for X = P and every
    /// `PD<digits>` id inside P (pair folders such as Pair28_PD45804_PD45805): the candidate whose tips overlap the
    /// run's colonies most, accepted only when > 50% of its tips are colonies of this run (`how` = "tips k/n").
    public static func findTree(patient: String, runDir: URL?, patientsDirs: [URL], colonies: Set<String>) -> TreeMatch? {
        func score(_ u: URL, _ how: String?) -> TreeMatch? {
            guard let t = tips(of: u) else { return nil }
            let k = t.filter { colonies.contains($0) }.count
            return TreeMatch(url: u, tips: t.count, matched: k, how: how ?? "tips \(k)/\(t.count)")
        }
        if let u = TreeBuilder.findTree(patient: patient, resultsDir: runDir, patientsDirs: patientsDirs),
           let m = score(u, "name") { return m }
        let fm = FileManager.default
        var dirs: [URL] = runDir.map { [$0] } ?? []
        var names = [patient]
        if let re = try? NSRegularExpression(pattern: "PD[0-9]+") {
            let ns = patient as NSString
            for m in re.matches(in: patient, range: NSRange(location: 0, length: ns.length)) {
                let id = ns.substring(with: m.range)
                if !names.contains(id) { names.append(id) }
            }
        }
        for d in patientsDirs {
            let subs = ((try? fm.contentsOfDirectory(atPath: d.path)) ?? []).sorted()
            for s in subs { for n in names {
                let p = d.appendingPathComponent(s).appendingPathComponent(n)
                var isDir: ObjCBool = false
                if fm.fileExists(atPath: p.path, isDirectory: &isDir), isDir.boolValue { dirs.append(p) }
            } }
        }
        var seen = Set<String>()
        var best: TreeMatch? = nil
        for d in dirs {
            for f in ((try? fm.contentsOfDirectory(atPath: d.path)) ?? []).sorted() where f.hasSuffix(".tree") {
                let u = d.appendingPathComponent(f).standardizedFileURL
                guard seen.insert(u.path).inserted, let m = score(u, nil), m.tips > 0, 2 * m.matched > m.tips else { continue }
                if best == nil || m.matched > best!.matched
                    || (m.matched == best!.matched && Double(m.matched) / Double(m.tips) > Double(best!.matched) / Double(best!.tips)) {
                    best = m
                }
            }
        }
        return best
    }

    /// Stores `treeURL` as the document's tree (tree_newick / tree_file / tree_match) and refreshes tp53_json for the
    /// patient. Returns (tips, tips that are colonies of this run). Throws when the file is not a Newick tree.
    @discardableResult
    public static func attachTree(store: DocumentStore, treeURL: URL) throws -> (tips: Int, matched: Int) {
        let text = try String(contentsOf: treeURL, encoding: .utf8)
        let t = Array(IndexedTree(try Newick.parse(text)).tipSet)
        let cols = colonies(store)
        let k = t.filter { cols.contains($0) }.count
        try store.transaction {
            try store.setMeta("tree_newick", text)
            try store.setMeta("tree_file", treeURL.path)
            try store.setMeta("tree_match", "tips \(k)/\(t.count)")
            try storeTP53(store, index: URL(fileURLWithPath: store.meta("tp53_source") ?? TreeBuilder.defaultTP53Index.path))
        }
        return (t.count, k)
    }

    /// Removes the document's tree (the tree view then reports "no tree").
    public static func detachTree(store: DocumentStore) throws {
        try store.transaction {
            for k in ["tree_newick", "tree_file", "tree_match"] { try store.setMeta(k, nil) }
        }
    }

    /// tp53_json / tp53_source: this patient's rows of the TP53 index (no-op when the index is unreadable).
    static func storeTP53(_ store: DocumentStore, index: URL) throws {
        guard let text = try? String(contentsOf: index, encoding: .utf8) else { return }
        // rows of the patient, or of a donor whose PD id is part of a pair-folder name (SDS5_PD42190_PD45888 ->
        // rows "PD42190+PD45888"); stored with pd_id = the document patient so TreeBuilder.tp53Clades keeps them
        let p = store.patient
        let rows = TP53Row.parse(tsv: text).filter { rowNames(patient: p, $0) || !pdIDs(p).isDisjoint(with: rowIDs($0)) }
            .map { r -> TP53Row in var x = r; x.pdID = p; return x }
        try store.setMeta("tp53_json", String(decoding: try PTJSON.encode(rows.map(tp53Dict)), as: UTF8.self))
        try store.setMeta("tp53_source", index.path)
    }

    static func tp53Dict(_ r: TP53Row) -> [String: String] {
        ["pd_id": r.pdID, "gene": r.gene, "protein_change": r.proteinChange, "mutation_id": r.mutationID,
         "clade_type": r.cladeType, "coding": r.coding, "nested_in": r.nestedIn, "tips": r.tips]
    }

    static func rowIDs(_ r: TP53Row) -> Set<String> {
        Set(r.pdID.replacingOccurrences(of: "+", with: " ").split(whereSeparator: { $0.isWhitespace }).map(String.init))
    }

    /// `PD<digits>` ids inside a run name (a single-donor run yields just itself).
    static func pdIDs(_ patient: String) -> Set<String> {
        guard let re = try? NSRegularExpression(pattern: "PD[0-9]+") else { return [] }
        let ns = patient as NSString
        return Set(re.matches(in: patient, range: NSRange(location: 0, length: ns.length)).map { ns.substring(with: $0.range) })
    }

    /// tree.tp53_clades' patient test (pd_id may list several ids joined by '+' / spaces).
    static func rowNames(patient: String, _ r: TP53Row) -> Bool {
        r.pdID.replacingOccurrences(of: "+", with: " ").split(whereSeparator: { $0.isWhitespace }).contains { $0 == patient }
    }
}
