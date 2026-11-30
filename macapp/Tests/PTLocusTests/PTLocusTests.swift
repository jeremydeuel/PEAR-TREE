// PTLocus acceptance tests: import the fixture runs and compare with the Python app's gold JSON.
//   * default: PD57332 without genome map (details, list, tree, reviews.tsv; map keys ignored)
//   * PT_PARITY_FULL=1: also PD42191 without genome map
//   * PT_MINIMAP2=1: both runs WITH the minimap2 batch (~9 GB RAM for the index; never run two at once) —
//     everything incl. placements and reconstructions, and exactly one minimap2 process per import
// Skips when macapp/.fixtures or the references are absent.
import XCTest
import PTBase
import PTModels
import PTStore
import PTGenome
import PTRules
@testable import PTLocus

final class PTLocusTests: XCTestCase {
    static let macapp = URL(fileURLWithPath: #filePath).deletingLastPathComponent().deletingLastPathComponent()
        .deletingLastPathComponent()
    static let fixtures = macapp.appendingPathComponent(".fixtures")
    static let rteLib = macapp.deletingLastPathComponent().appendingPathComponent("resources/rte_library")
    static let mapKeys: Set<String> = ["anchor_map", "mate_map", "genome_map", "mate_genome"]

    var tmp: URL!

    override func setUpWithError() throws {
        guard FileManager.default.fileExists(atPath: Self.fixtures.appendingPathComponent("runs").path),
              FileManager.default.fileExists(atPath: Self.fixtures.appendingPathComponent("gold").path) else {
            throw XCTSkip("no macapp/.fixtures")
        }
        guard RefConfig.default.validateRequired().isEmpty,
              FileManager.default.fileExists(atPath: Self.rteLib.appendingPathComponent("consensus.fa").path) else {
            throw XCTSkip("references missing: \(RefConfig.default.validateRequired())")
        }
        tmp = FileManager.default.temporaryDirectory.appendingPathComponent("ptlocus-tests-\(UUID().uuidString)")
        try FileManager.default.createDirectory(at: tmp, withIntermediateDirectories: true)
    }

    override func tearDownWithError() throws {
        if let tmp { try? FileManager.default.removeItem(at: tmp) }
    }

    // MARK: - JSON comparison (drop null-valued keys both sides; floats to 1e-9)

    static func clean(_ v: Any, dropMaps: Bool) -> Any {
        if let d = v as? [String: Any] {
            var o: [String: Any] = [:]
            for (k, x) in d where !(x is NSNull) && k != "timings" && !(dropMaps && mapKeys.contains(k)) {
                o[k] = clean(x, dropMaps: dropMaps)
            }
            return o
        }
        if let a = v as? [Any] { return a.map { clean($0, dropMaps: dropMaps) } }
        return v
    }

    static func diff(_ a: Any, _ b: Any, _ path: String, _ out: inout [String]) {
        if out.count > 20 { return }
        if let x = a as? [String: Any], let y = b as? [String: Any] {
            for k in Set(x.keys).union(y.keys).sorted() {
                guard let xv = x[k] else { out.append("\(path).\(k): extra in swift"); continue }
                guard let yv = y[k] else { out.append("\(path).\(k): missing in swift"); continue }
                diff(xv, yv, "\(path).\(k)", &out)
            }
        } else if let x = a as? [Any], let y = b as? [Any] {
            if x.count != y.count { out.append("\(path): length \(x.count) vs \(y.count)"); return }
            for i in x.indices { diff(x[i], y[i], "\(path)[\(i)]", &out) }
        } else if let x = a as? NSNumber, let y = b as? NSNumber,
                  CFGetTypeID(x) != CFBooleanGetTypeID(), CFGetTypeID(y) != CFBooleanGetTypeID() {
            let d = abs(x.doubleValue - y.doubleValue)
            if d > 1e-9 * max(1, abs(x.doubleValue)) { out.append("\(path): \(x) vs \(y)") }
        } else if "\(a)" != "\(b)" || type(of: a) != type(of: b) {
            if let x = a as? NSNumber, let y = b as? NSNumber, x == y { return }
            out.append("\(path): \(String(describing: a).prefix(60)) vs \(String(describing: b).prefix(60))")
        }
    }

    static func json(_ data: Data) throws -> Any { try JSONSerialization.jsonObject(with: data, options: [.fragmentsAllowed]) }

    func assertSame(_ gold: Any, _ ours: Data, dropMaps: Bool, _ what: String, file: StaticString = #filePath,
                    line: UInt = #line) throws -> Bool {
        var d: [String] = []
        Self.diff(Self.clean(gold, dropMaps: dropMaps), Self.clean(try Self.json(ours), dropMaps: dropMaps), "", &d)
        if !d.isEmpty { XCTFail("\(what): \(d.prefix(8).joined(separator: "; "))", file: file, line: line) }
        return d.isEmpty
    }

    // MARK: - import + compare

    static func listing(_ dir: URL) -> [String] {
        let fm = FileManager.default
        var out: [String] = []
        if let e = fm.enumerator(at: dir, includingPropertiesForKeys: [.fileSizeKey, .contentModificationDateKey]) {
            for case let u as URL in e {
                let v = try? u.resourceValues(forKeys: [.fileSizeKey, .contentModificationDateKey])
                out.append("\(u.path) \(v?.fileSize ?? -1) \(v?.contentModificationDate?.timeIntervalSince1970 ?? 0)")
            }
        }
        return out.sorted()
    }

    @discardableResult
    func importAndCompare(_ P: String, genomeMap: Bool) throws -> ImportPipeline {
        let run = Self.fixtures.appendingPathComponent("runs/\(P)")
        let gold = Self.fixtures.appendingPathComponent("gold/\(P)")
        let out = tmp.appendingPathComponent("\(P).peartree")
        let before = Self.listing(run)
        let pipe = ImportPipeline(runDir: run, output: out,
                                  options: ImportOptions(rteLibrary: Self.rteLib, genomeMap: genomeMap))
        XCTAssertEqual(pipe.preflight().filter { genomeMap || !$0.hasPrefix("genome-wide") }, [])
        try pipe.run(progress: { _ in }, isCancelled: { false })
        XCTAssertEqual(Self.listing(run), before, "the import must not write into the run folder")
        XCTAssertEqual(pipe.minimap2Invocations, genomeMap ? 1 : 0)
        let store = try DocumentStore.open(at: out, readOnly: true)
        defer { store.close() }

        // loci list
        let goldLoci = try Self.json(Data(contentsOf: gold.appendingPathComponent("loci.json"))) as! [String: Any]
        let rows = store.summaries().map { r -> LocusSummary in
            var x = r; x.reClass = nil; x.reConclusion = nil; x.ord = nil; return x
        }
        struct Loci: Encodable { var total: Int; var rows: [LocusSummary] }
        _ = try assertSame(goldLoci, PTJSON.encode(Loci(total: rows.count, rows: rows)), dropMaps: false, "\(P) loci")

        // every locus (display form) and reconstruction
        var same = 0, recSame = 0, recTotal = 0
        for r in goldLoci["rows"] as! [[String: Any]] {
            let id = r["id"] as! String
            let fn = id.replacingOccurrences(of: ":", with: "_") + ".json"
            let g = try Self.json(Data(contentsOf: gold.appendingPathComponent("locus/\(fn)")))
            guard let d = try store.displayDetail(id) else { XCTFail("\(P) \(id) missing"); continue }
            if try assertSame(g, PTJSON.encode(d), dropMaps: !genomeMap, "\(P) \(id)") { same += 1 }
            let rf = gold.appendingPathComponent("reconstruct/\(fn)")
            if genomeMap, FileManager.default.fileExists(atPath: rf.path) {
                recTotal += 1
                guard let rc = try store.displayReconstruction(id) else { XCTFail("\(P) \(id) no reconstruction"); continue }
                if try assertSame(try Self.json(Data(contentsOf: rf)), PTJSON.encode(rc), dropMaps: false, "\(P) reconstruct \(id)") {
                    recSame += 1
                }
            }
            store.purgeCaches()
        }
        print("\(P): \(same)/\((goldLoci["rows"] as! [Any]).count) loci identical; reconstructions \(recSame)/\(recTotal)")

        // tree + reviews export
        let tree = try DocumentTree.build(store: store, verdicts: ["TP", "pending", "unsure", "FP"])
        _ = try assertSame(try Self.json(Data(contentsOf: gold.appendingPathComponent("tree.json"))), PTJSON.encode(tree),
                           dropMaps: false, "\(P) tree")
        XCTAssertEqual(store.exportReviewsTSV(), try String(contentsOf: gold.appendingPathComponent("reviews.tsv"), encoding: .utf8))

        // re-classification: every locus has evidence + re_class, and re-running from the blobs alone agrees
        let before2 = Dictionary(store.locusRows().map { ($0.id, $0.reClass) }, uniquingKeysWith: { a, _ in a })
        XCTAssertTrue(before2.values.allSatisfy { $0 != nil })
        store.close()
        let rw = try DocumentStore.open(at: out)
        defer { rw.close() }
        let s = try Reclassifier.reclassifyAll(store: rw, force: true)
        XCTAssertEqual(s.total, before2.count)
        XCTAssertEqual(Dictionary(rw.locusRows().map { ($0.id, $0.reClass) }, uniquingKeysWith: { a, _ in a }), before2)
        return pipe
    }

    func testPD57332WithoutGenomeMap() throws {
        try importAndCompare("PD57332", genomeMap: false)
    }

    func testPD42191WithoutGenomeMap() throws {
        guard ProcessInfo.processInfo.environment["PT_PARITY_FULL"] == "1" else { throw XCTSkip("set PT_PARITY_FULL=1") }
        try importAndCompare("PD42191", genomeMap: false)
    }

    func testBothRunsWithMinimap2() throws {
        guard ProcessInfo.processInfo.environment["PT_MINIMAP2"] == "1" else { throw XCTSkip("set PT_MINIMAP2=1 (~9 GB RAM)") }
        guard GenomeMapper().indexAvailable else { throw XCTSkip("no minimap2 index") }
        for P in ["PD57332", "PD42191"] {
            let p = try importAndCompare(P, genomeMap: true)
            print(P, p.phaseSeconds.map { "\($0.phase) \(String(format: "%.2f", $0.seconds))s" }.joined(separator: ", "))
        }
    }

    // MARK: - cancellation / failure leave nothing behind

    func testCancelRemovesPartialOutput() throws {
        let run = Self.fixtures.appendingPathComponent("runs/PD57332")
        let out = tmp.appendingPathComponent("cancel.peartree")
        let pipe = ImportPipeline(runDir: run, output: out, options: ImportOptions(rteLibrary: Self.rteLib, genomeMap: false))
        final class Flag: @unchecked Sendable { var on = false; let l = NSLock()
            func set() { l.lock(); on = true; l.unlock() }; var value: Bool { l.lock(); defer { l.unlock() }; return on } }
        let f = Flag()
        XCTAssertThrowsError(try pipe.run(progress: { p in if p.phase == "loci" { f.set() } }, isCancelled: { f.value })) {
            XCTAssertTrue($0 is ImportCancelled, "\($0)")
        }
        let left = try FileManager.default.contentsOfDirectory(atPath: tmp.path)
        XCTAssertEqual(left, [], "partial output must be removed")
    }

    func testExistingOutputIsRefused() throws {
        let out = tmp.appendingPathComponent("exists.peartree")
        FileManager.default.createFile(atPath: out.path, contents: Data("x".utf8))
        let pipe = ImportPipeline(runDir: Self.fixtures.appendingPathComponent("runs/PD57332"), output: out,
                                  options: ImportOptions(rteLibrary: Self.rteLib, genomeMap: false))
        XCTAssertFalse(pipe.preflight().isEmpty)
        XCTAssertThrowsError(try pipe.run(progress: { _ in }, isCancelled: { false }))
        XCTAssertEqual(try Data(contentsOf: out), Data("x".utf8))
    }

    // MARK: - tree discovery (oddly named trees, decoys, attach / detach)

    func testOddlyNamedTreeFoundByTipOverlap() throws {
        let fm = FileManager.default
        let real = URL(fileURLWithPath: "/Users/jeremy/Documents/PEAR_TREE/patients/peripheral_blood/PD57332/PD57332.tree")
        let decoy = URL(fileURLWithPath: "/Users/jeremy/Documents/PEAR_TREE/patients/bone_marrow/PD42191/PD42191.tree")
        guard fm.fileExists(atPath: real.path), fm.fileExists(atPath: decoy.path) else { throw XCTSkip("trees missing") }
        let pdir = tmp.appendingPathComponent("patients/some_organ/PD57332")
        try fm.createDirectory(at: pdir, withIntermediateDirectories: true)
        try fm.copyItem(at: decoy, to: pdir.appendingPathComponent("a_decoy.tree"))       // other donor: 0 tips match
        try fm.copyItem(at: real, to: pdir.appendingPathComponent("tree_odd_name_v2.tree"))
        var refs = RefConfig.default
        refs.treeDirs = [tmp.appendingPathComponent("patients").path]
        let out = tmp.appendingPathComponent("tree.peartree")
        let pipe = ImportPipeline(runDir: Self.fixtures.appendingPathComponent("runs/PD57332"), output: out,
                                  options: ImportOptions(refs: refs, rteLibrary: Self.rteLib, genomeMap: false))
        try pipe.run(progress: { _ in }, isCancelled: { false })
        let store = try DocumentStore.open(at: out)
        defer { store.close() }
        XCTAssertEqual(store.meta("tree_file"), pdir.appendingPathComponent("tree_odd_name_v2.tree").path)
        XCTAssertEqual(store.meta("tree_match"), "tips 35/35")
        // the tree view equals the gold one apart from the file path
        let tv = try DocumentTree.build(store: store, verdicts: ["TP", "pending", "unsure", "FP"])
        var g = try Self.json(Data(contentsOf: Self.fixtures.appendingPathComponent("gold/PD57332/tree.json"))) as! [String: Any]
        var o = try Self.json(PTJSON.encode(tv)) as! [String: Any]
        g["tree_file"] = nil; o["tree_file"] = nil
        _ = try assertSame(g, JSONSerialization.data(withJSONObject: o), dropMaps: false, "tree")
        // detach -> no tree; attach the decoy -> 0 matched tips reported; attach the real one back
        try DocumentTree.detachTree(store: store)
        XCTAssertNil(try DocumentTree.build(store: store).tree)
        let d = try DocumentTree.attachTree(store: store, treeURL: decoy)
        XCTAssertEqual(d.matched, 0); XCTAssertEqual(d.tips, 10)
        let r = try DocumentTree.attachTree(store: store, treeURL: real)
        XCTAssertEqual(r.tips, 35); XCTAssertEqual(r.matched, 35)
        XCTAssertEqual(store.meta("tree_file"), real.path)
        XCTAssertThrowsError(try DocumentTree.attachTree(store: store, treeURL: Self.fixtures.appendingPathComponent("gold/PD57332/meta.json")))
        // a lone non-matching tree is never picked
        try fm.removeItem(at: pdir.appendingPathComponent("tree_odd_name_v2.tree"))
        XCTAssertNil(DocumentTree.findTree(patient: "PD57332", runDir: nil, patientsDirs: [tmp.appendingPathComponent("patients")],
                                           colonies: DocumentTree.colonies(store)))
    }

    // MARK: - small pieces

    func testKmerPrefilterMatchesPythonSemantics() {
        // locus._kmer_set / _shares on a toy window: k-mers of both strands, no N, sampled every 3rd position
        let w = Array("ACGTACGGTTACCAGTNNACGATCGATCGGATCCATG".utf8)
        let ks = LocusBuilder.KmerSet(window: w)
        func py(_ seq: String) -> Bool {
            let k = 12
            let s = String(decoding: w, as: UTF8.self)
            var set = Set<String>()
            let rc = Seq.revcomp(s)
            for t in [s, rc] {
                let b = Array(t.utf8)
                if b.count >= k { for i in 0...(b.count - k) { let m = String(decoding: b[i..<(i + k)], as: UTF8.self); if !m.contains("N") { set.insert(m) } } }
            }
            var n = 0
            let q = Array(seq.utf8)
            var i = 0
            while i + k <= q.count { if set.contains(String(decoding: q[i..<(i + k)], as: UTF8.self)) { n += 1; if n >= 2 { return true } }; i += 3 }
            return false
        }
        for q in ["ACGTACGGTTACCAGT", "ACGTACGGTTACCAGTACGTACGGTTACCAGT", Seq.revcomp("ACGATCGATCGGATCCATG") + "ACGATCGATCGGATCCATG",
                  "GGGGGGGGGGGGGGGGGGG", "ACGATCGATCGGATCCATGACGATCGATCGG"] {
            XCTAssertEqual(ks.shares(Array(q.utf8)), py(q), q)
        }
    }

    func testRoundRobinSpreadsOverSamples() {
        let items = ["a1", "a2", "a3", "b1", "c1", "c2"]
        XCTAssertEqual(LocusBuilder.roundRobin(items, 4) { String($0.prefix(1)) }, ["a1", "b1", "c1", "a2"])
        XCTAssertEqual(LocusBuilder.roundRobin(items, 10) { String($0.prefix(1)) }, items)
    }
}
