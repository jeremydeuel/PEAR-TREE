// Hidden CLI mode (development, until the importer exists): build a `.peartree` document from the gold JSON
// of a fixture run, as Tests/PTStoreTests GoldDoc.build does, plus reconstruct blobs and meta (tree_newick, …).
//
//   PearTreeReview --make-fixture-doc <goldDir> <reviews.sqlite|-> <treeFile|-> <out.peartree> [--rules-gold <real.json>]
//
// `--rules-gold` (macapp/.fixtures/gold_rules/real.json): stores the PTRules evidence of the loci it covers and
// their re-classification (PTRules.classify), so the re-classification UI has data.
import Foundation
import PTBase
import PTModels
import PTStore
import PTTree
import PTRules

enum FixtureDoc {
    private struct LociList: Codable { var total: Int; var rows: [LocusSummary] }

    static func run(_ args: [String]) -> Int32 {
        var a = args
        var rulesGold: String?
        if let i = a.firstIndex(of: "--rules-gold"), i + 1 < a.count { rulesGold = a[i + 1]; a.removeSubrange(i...(i + 1)) }
        guard a.count >= 4 else {
            print("usage: PearTreeReview --make-fixture-doc <goldDir> <reviews.sqlite|-> <treeFile|-> <out.peartree> [--rules-gold <real.json>]")
            return 2
        }
        do {
            try make(gold: URL(fileURLWithPath: a[0]), reviews: a[1] == "-" ? nil : URL(fileURLWithPath: a[1]),
                     tree: a[2] == "-" ? nil : URL(fileURLWithPath: a[2]), out: URL(fileURLWithPath: a[3]),
                     rulesGold: rulesGold.map { URL(fileURLWithPath: $0) })
            return 0
        } catch {
            FileHandle.standardError.write(Data("error: \(error)\n".utf8))
            return 1
        }
    }

    static func make(gold: URL, reviews: URL?, tree: URL?, out: URL, rulesGold: URL?) throws {
        let fm = FileManager.default
        let list = try PTJSON.decode(LociList.self, from: Data(contentsOf: gold.appendingPathComponent("loci.json"))).rows
        let meta = try PTJSON.decode(RunMeta.self, from: Data(contentsOf: gold.appendingPathComponent("meta.json")))
        let patient = meta.patient
        // run folder (for the annotated.csv order of the reviews export)
        var runDir: URL? = reviews?.deletingLastPathComponent().deletingLastPathComponent()
        if runDir == nil || !fm.fileExists(atPath: runDir!.appendingPathComponent("\(patient).annotated.csv.gz").path) {
            let alt = gold.deletingLastPathComponent().deletingLastPathComponent().appendingPathComponent("runs/\(patient)")
            runDir = fm.fileExists(atPath: alt.path) ? alt : nil
        }
        var annOrd: [String: Int] = [:]
        if let runDir {
            let lr = try LineReader(path: runDir.appendingPathComponent("\(patient).annotated.csv.gz").path)
            _ = lr.next()
            var i = 0
            while let l = lr.next() {
                if let k = l.split(separator: "\t", maxSplits: 1).first { annOrd[String(k)] = i }
                i += 1
            }
        }
        if fm.fileExists(atPath: out.path) { try fm.removeItem(at: out) }
        try fm.createDirectory(at: out.deletingLastPathComponent(), withIntermediateDirectories: true)
        let store = try DocumentStore.create(at: out)
        defer { store.close() }
        try store.setMeta("patient", patient)
        try store.setMeta("assembly", meta.assembly)
        var genomeMapState: String?
        var nRecon = 0
        try store.transaction {
            for (ord, g) in list.enumerated() {
                let key = g.id.replacingOccurrences(of: ":", with: "_")
                let d = try PTJSON.decode(LocusDetail.self, from: Data(contentsOf: gold.appendingPathComponent("locus/\(key).json")))
                genomeMapState = genomeMapState ?? d.genomeMap?.state
                let row = LocusRow(id: g.id, ord: ord, annOrd: annOrd[g.id], contig: d.discovery.contig,
                                   start: d.discovery.start, end: d.discovery.end, gap: d.discovery.gap, kind: g.kind,
                                   token: d.discovery.oneSidedToken, class: g.class, conclusion: g.conclusion,
                                   element: g.element, tprtCall: g.tprtCall, tprtScore: g.tprtScore,
                                   jointBest: g.jointBest, nCarriers: g.nCarriers, carriers: d.genotype.carriers,
                                   tier: g.tier, tierNote: g.tierNote, somatic: d.somatic)
                try store.putLocus(row)
                try store.putDetail(d)
                let rf = gold.appendingPathComponent("reconstruct/\(key).json")
                if fm.fileExists(atPath: rf.path) {
                    try store.putReconstruction(try PTJSON.decode(Reconstruction.self, from: Data(contentsOf: rf)))
                    nRecon += 1
                }
            }
        }
        if let reviews {
            // never touch the fixture: copy the legacy reviews file first
            let tmp = fm.temporaryDirectory.appendingPathComponent("ptfixture-\(UUID().uuidString).sqlite")
            try fm.copyItem(at: reviews, to: tmp)
            defer { try? fm.removeItem(at: tmp) }
            let n = try store.importLegacyReviews(from: tmp)
            print("\(n) legacy review rows imported")
        }
        if let tree {
            let newick = try String(contentsOf: tree, encoding: .utf8)
            try store.setMeta("tree_newick", newick)
            try store.setMeta("tree_file", tree.path)
            let it = IndexedTree(try Newick.parse(newick))
            try store.setMeta("n_colonies", String(it.tipSet.count))
            if let idx = try? String(contentsOf: TreeBuilder.defaultTP53Index, encoding: .utf8) {
                try store.setMeta("tp53_json", TP53Meta.json(TP53Row.parse(tsv: idx), patient: patient))
                try store.setMeta("tp53_source", TreeBuilder.defaultTP53Index.path)
            }
        }
        try store.setMeta("source_dir", gold.path)
        try store.setMeta("app_version", "fixture (gold JSON)")
        if let s = genomeMapState { try store.setMeta("genome_map_state", s) }
        if let ac = meta.annotationClasses, let d = try? JSONSerialization.data(withJSONObject: ac) {
            try store.setMeta("annotation_classes", String(decoding: d, as: UTF8.self))
        }
        var nRules = 0, nChanged = 0
        if let rulesGold {
            (nRules, nChanged) = try addRules(store: store, patient: patient, ids: Set(list.map(\.id)), from: rulesGold)
        }
        print("wrote \(out.path): \(list.count) loci, \(nRecon) reconstructions, tree \(tree != nil ? "yes" : "no"), " +
              "\(nRules) re-classified (\(nChanged) differ from the pipeline class)")
    }

    private struct RuleCase: Decodable { var config: RuleConfig?; var evidence: RuleEvidence? }

    /// Evidence + PTRules classification for the loci the rules gold covers (`<P>:<locus>:maps`, else `:seqs`).
    private static func addRules(store: DocumentStore, patient: String, ids: Set<String>, from url: URL) throws -> (Int, Int) {
        guard let arr = try JSONSerialization.jsonObject(with: Data(contentsOf: url)) as? [[String: Any]] else { return (0, 0) }
        var best: [String: [String: Any]] = [:]
        for e in arr where (e["kind"] as? String) == "insertion" {
            guard let id = e["id"] as? String, id.hasPrefix(patient + ":") else { continue }
            let rest = id.dropFirst(patient.count + 1)
            guard let c = rest.lastIndex(of: ":") else { continue }
            let locus = String(rest[..<c]), variant = rest[rest.index(after: c)...]
            guard ids.contains(locus), e["evidence"] != nil else { continue }
            if variant == "maps" || best[locus] == nil { best[locus] = e }
        }
        var n = 0, changed = 0
        try store.transaction {
            for (locus, e) in best {
                let data = try JSONSerialization.data(withJSONObject: e)
                let rc = try JSONDecoder().decode(RuleCase.self, from: data)
                guard let ev = rc.evidence else { continue }
                let cls = classify(ev, config: rc.config ?? .default)
                try store.putEvidence(locus, json: try JSONEncoder().encode(ev))
                try store.setReclassification(locus, class: cls.cls, conclusion: cls.conclusion, notes: cls.notes,
                                              rulesVersion: cls.rulesVersion)
                n += 1
                if cls.cls != store.locusRow(locus)?.class { changed += 1 }
            }
        }
        return (n, changed)
    }
}
