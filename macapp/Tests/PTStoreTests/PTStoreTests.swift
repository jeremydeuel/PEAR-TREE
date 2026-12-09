import XCTest
import Foundation
import PTBase
import PTModels
@testable import PTStore

let fixturesDir = URL(fileURLWithPath: #filePath).deletingLastPathComponent()
    .deletingLastPathComponent().deletingLastPathComponent().appendingPathComponent(".fixtures")

func tempDir() throws -> URL {
    let d = FileManager.default.temporaryDirectory.appendingPathComponent("ptstore-\(UUID().uuidString)")
    try FileManager.default.createDirectory(at: d, withIntermediateDirectories: true)
    return d
}

struct LociList: Codable { var total: Int; var rows: [LocusSummary] }

/// A document built from the gold JSON of one fixture run + a COPY of its legacy reviews file.
struct GoldDoc {
    let patient: String
    let store: DocumentStore
    let dir: URL
    let list: [LocusSummary]
    let meta: RunMeta
    let details: [String: LocusDetail]

    static func build(_ patient: String) throws -> GoldDoc {
        let gold = fixturesDir.appendingPathComponent("gold/\(patient)")
        let run = fixturesDir.appendingPathComponent("runs/\(patient)")
        guard FileManager.default.fileExists(atPath: gold.path) else { throw XCTSkip("no .fixtures") }
        let dir = try tempDir()
        let list = try PTJSON.decode(LociList.self, from: Data(contentsOf: gold.appendingPathComponent("loci.json"))).rows
        let meta = try PTJSON.decode(RunMeta.self, from: Data(contentsOf: gold.appendingPathComponent("meta.json")))
        // annotated.csv order (Python l.ord) for the export
        var annOrd: [String: Int] = [:]
        let lr = try LineReader(path: run.appendingPathComponent("\(patient).annotated.csv.gz").path)
        _ = lr.next()
        var i = 0
        while let l = lr.next() {
            if let k = l.split(separator: "\t", maxSplits: 1).first { annOrd[String(k)] = i }
            i += 1
        }
        let store = try DocumentStore.create(at: dir.appendingPathComponent("\(patient).peartree"))
        try store.setMeta("patient", patient)
        try store.setMeta("assembly", meta.assembly)
        var details: [String: LocusDetail] = [:]
        try store.transaction {
            for (ord, g) in list.enumerated() {
                let f = gold.appendingPathComponent("locus/\(g.id.replacingOccurrences(of: ":", with: "_")).json")
                let d = try PTJSON.decode(LocusDetail.self, from: Data(contentsOf: f))
                details[g.id] = d
                let row = LocusRow(id: g.id, ord: ord, annOrd: annOrd[g.id], contig: d.discovery.contig,
                                   start: d.discovery.start, end: d.discovery.end, gap: d.discovery.gap, kind: g.kind,
                                   token: d.discovery.oneSidedToken, class: g.class, conclusion: g.conclusion,
                                   element: g.element, tprtCall: g.tprtCall, tprtScore: g.tprtScore,
                                   jointBest: g.jointBest, nCarriers: g.nCarriers, carriers: d.genotype.carriers,
                                   tier: g.tier, tierNote: g.tierNote, somatic: d.somatic)
                try store.putLocus(row)
                try store.putDetail(d)
                let rf = gold.appendingPathComponent("reconstruct/\(g.id.replacingOccurrences(of: ":", with: "_")).json")
                if FileManager.default.fileExists(atPath: rf.path) {
                    try store.putReconstruction(try PTJSON.decode(Reconstruction.self, from: Data(contentsOf: rf)))
                }
            }
        }
        // never touch the fixture: copy the legacy reviews file first
        let src = run.appendingPathComponent(".review/\(patient).reviews.sqlite")
        let copy = dir.appendingPathComponent("legacy.reviews.sqlite")
        try FileManager.default.copyItem(at: src, to: copy)
        try store.importLegacyReviews(from: copy)
        return GoldDoc(patient: patient, store: store, dir: dir, list: list, meta: meta, details: details)
    }
}

final class GoldParityTests: XCTestCase {
    let patients = ["PD57332", "PD42191"]

    func testListMetaExportNeighbours() throws {
        for p in patients {
            let g = try GoldDoc.build(p)
            defer { g.store.close(); try? FileManager.default.removeItem(at: g.dir) }
            // list rows (default order) == gold loci.json
            let mine = g.store.summaries().map { s -> LocusSummary in var s = s; s.ord = nil; return s }
            XCTAssertEqual(mine.count, g.list.count, p)
            // (the gold is the web app, which still asks for a second sign-off; this app no longer does)
            for (a, b) in zip(mine, g.list) { var b = b; if b.review?.secondRequired != nil { b.review?.secondRequired = false }; XCTAssertEqual(a, b, "\(p) \(b.id)") }
            // meta
            var m = g.store.runMeta()
            m.key = g.meta.key
            XCTAssertEqual(m, g.meta, p)
            // reviews.tsv
            let gold = try String(contentsOf: fixturesDir.appendingPathComponent("gold/\(p)/reviews.tsv"), encoding: .utf8)
            let tsv = g.store.exportReviewsTSV()
            let gl = gold.split(separator: "\n", omittingEmptySubsequences: false).enumerated().map { i, l -> Substring in
                var f = l.split(separator: "\t", omittingEmptySubsequences: false)
                if i > 0, f.count > 4 { f[4] = "" }                       // second_required: never, here
                return Substring(f.joined(separator: "\t"))
            }
            let ml = tsv.split(separator: "\n", omittingEmptySubsequences: false)
            XCTAssertEqual(ml.count, gl.count, p)
            for (a, b) in zip(ml, gl) where a != b { XCTFail("\(p) reviews.tsv\n swift: \(a)\n gold:  \(b)"); break }
            // per-locus request fields
            for (id, d) in g.details {
                let nb = g.store.neighbours(of: id)
                XCTAssertEqual(nb.prev, d.prevId, id); XCTAssertEqual(nb.next, d.nextId, id)
                XCTAssertEqual(nb.index, d.index, id); XCTAssertEqual(nb.total, d.total, id)
                var d = d; if d.review?.secondRequired != nil { d.review?.secondRequired = false }
                XCTAssertEqual(g.store.review(id) ?? .unreviewed, d.review, id)
                XCTAssertEqual(g.store.annotation(id), d.annotationOverride, id)
                var disp = try XCTUnwrap(try g.store.displayDetail(id))
                disp.timings = d.timings
                XCTAssertEqual(disp, d, id)
            }
        }
    }

    func testBlobsRoundTripAndReopen() throws {
        let g = try GoldDoc.build("PD57332")
        defer { try? FileManager.default.removeItem(at: g.dir) }
        let url = g.store.url
        g.store.close()
        XCTAssertNil(try? g.store.detail(g.list[0].id) ?? nil)
        let s = try DocumentStore.open(at: url, readOnly: true)
        defer { s.close() }
        for (id, d) in g.details {
            XCTAssertEqual(try s.detail(id), d.storable, id)
            let rf = fixturesDir.appendingPathComponent("gold/PD57332/reconstruct/\(id.replacingOccurrences(of: ":", with: "_")).json")
            if FileManager.default.fileExists(atPath: rf.path) {
                XCTAssertEqual(try s.reconstruction(id), try PTJSON.decode(Reconstruction.self, from: Data(contentsOf: rf)).storable)
            }
        }
        XCTAssertEqual(s.meta("patient"), "PD57332")
        XCTAssertNotNil(s.meta("created"))
        XCTAssertThrowsError(try s.setReview(g.list[0].id, verdict: "TP", note: ""))
        XCTAssertNil(try s.evidenceData(g.list[0].id))
        XCTAssertNil(try s.detail("chr1:1-2"))
        // no stray journal files (journal_mode=DELETE)
        let names = try FileManager.default.contentsOfDirectory(atPath: g.dir.path)
        XCTAssertFalse(names.contains { $0.hasSuffix("-wal") || $0.hasSuffix("-journal") }, "\(names)")
    }

    func testTreeInputsOrderMatchesGoldTree() throws {
        for p in patients {
            let g = try GoldDoc.build(p)
            defer { g.store.close(); try? FileManager.default.removeItem(at: g.dir) }
            let tree = try PTJSON.decode(TreeView.self, from: Data(contentsOf: fixturesDir.appendingPathComponent("gold/\(p)/tree.json")))
            let ins = g.store.treeInputs(finalVerdicts: ["TP", "pending", "unsure", "FP"])
            XCTAssertEqual(ins.map(\.id), tree.insertions!.map(\.id), p)
        }
    }

    func testLRUAndPurge() throws {
        let g = try GoldDoc.build("PD42191")
        defer { g.store.close(); try? FileManager.default.removeItem(at: g.dir) }
        let ids = g.list.map(\.id)
        for id in ids.prefix(12) { _ = try g.store.detail(id) }
        XCTAssertEqual(g.store.cachedDetailIDs, Array(ids.prefix(12).suffix(8)))
        _ = try g.store.detail(ids[5])           // hit -> most recent
        XCTAssertEqual(g.store.cachedDetailIDs.last, ids[5])
        g.store.cacheLimit = 2
        XCTAssertEqual(g.store.cachedDetailIDs.count, 2)
        g.store.purgeCaches()
        XCTAssertEqual(g.store.cachedDetailIDs, [])
    }
}

final class ReviewSemanticsTests: XCTestCase {
    var dir: URL!
    var store: DocumentStore!

    override func setUpWithError() throws {
        dir = try tempDir()
        store = try DocumentStore.create(at: dir.appendingPathComponent("t.peartree"))
        try store.setMeta("patient", "PDTEST")
        var a = try LocusRow(id: "chr1:100-115"); a.class = "ALU"; a.ord = 0; a.tier = "B"; a.nCarriers = 3
        a.tprtCall = "TPRT"; a.tprtScore = 9; a.annOrd = 1
        var b = try LocusRow(id: "chr2:200-210"); b.class = "PROVIRUS_LTR"; b.ord = 1; b.tier = "C"; b.annOrd = 0
        var c = try LocusRow(id: "chr3:300-400"); c.class = "unknown"; c.ord = 2   // gap 100: never listed
        var d = try LocusRow(id: "chrX:50-40"); d.class = "LINE1"; d.ord = 3; d.nCarriers = 1; d.tprtCall = "UNCERTAIN"
        for r in [a, b, c, d] { try store.putLocus(r) }
    }

    override func tearDownWithError() throws {
        store.close()
        try? FileManager.default.removeItem(at: dir)
    }

    /// No second sign-off any more: a TP is final at once. A second review recorded earlier still counts when
    /// it rejected the call, and goes when the verdict is set again with `clearSecond`.
    func testNoSecondSignOff() throws {
        let id = "chr1:100-115"
        XCTAssertNil(store.review(id))
        try store.setReview(id, verdict: "TP", note: "first")
        var r = try XCTUnwrap(store.review(id))
        XCTAssertEqual(r.final, "TP"); XCTAssertEqual(r.secondRequired, false)
        XCTAssertNotNil(r.updated?.range(of: #"^\d{4}-\d\d-\d\d \d\d:\d\d:\d\d$"#, options: .regularExpression))
        try store.setReview2(id, verdict: "FP", note: "second")              // a legacy rejection
        r = try XCTUnwrap(store.review(id))
        XCTAssertEqual(r.final, "FP"); XCTAssertEqual(r.note2, "second"); XCTAssertNotNil(r.updated2)
        try store.setReview(id, verdict: "TP", note: "again", clearSecond: true)
        r = try XCTUnwrap(store.review(id))
        XCTAssertEqual(r.verdict2, ""); XCTAssertNil(r.updated2); XCTAssertEqual(r.final, "TP")
        try store.setReview(id, verdict: "FP", note: "")
        XCTAssertEqual(store.review(id)?.final, "FP")
        XCTAssertThrowsError(try store.setReview2(id, verdict: "TP", note: ""))
        XCTAssertThrowsError(try store.setReview(id, verdict: "maybe", note: ""))
    }

    func testAnnotationOverrideAndStaleCheck() throws {
        let id = "chr2:200-210"
        XCTAssertEqual(store.annotation(id), .empty)
        let a = try store.setAnnotation(id, class: "  SV  (non-TPRT) ", note: " why \n", expected: .expect(nil))
        XCTAssertEqual(a.class, "SV (non-TPRT)"); XCTAssertEqual(a.note, "why")
        XCTAssertNotNil(a.updated?.range(of: #"^\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d\.\d{3}Z$"#, options: .regularExpression))
        XCTAssertNil(store.review(id)?.verdict.nilIfEmpty)
        // stale tab: expected nil / '' but something is stored
        XCTAssertThrowsError(try store.setAnnotation(id, class: "ALU", note: "", expected: .expect(""))) { e in
            XCTAssertEqual((e as? StaleAnnotationError)?.current, a)
        }
        XCTAssertEqual(store.annotation(id), a)
        Thread.sleep(forTimeInterval: 0.005)
        let b = try store.setAnnotation(id, class: "ALU", note: "", expected: .expect(a.updated))
        XCTAssertEqual(b.class, "ALU")
        // reviewer class ALU: a TP is final without a second sign-off
        try store.setReview(id, verdict: "TP", note: "")
        XCTAssertEqual(store.review(id)?.final, "TP")
        XCTAssertEqual(store.summaries(filter: LocusFilter(finalVerdicts: ["pending"])).map(\.id), [])
        XCTAssertThrowsError(try store.setAnnotation(id, class: String(repeating: "x", count: 101), note: ""))
        // clear
        let c = try store.setAnnotation(id, class: "", note: "")
        XCTAssertEqual(c.class, ""); XCTAssertNotNil(c.updated)
        XCTAssertNil(store.summaries().first { $0.id == id }?.annotationOverride)
        XCTAssertEqual(store.review(id)?.final, "TP")
    }

    func testFiltersAndSorts() throws {
        XCTAssertEqual(store.summaries().map(\.id), ["chr1:100-115", "chr2:200-210", "chrX:50-40"])
        XCTAssertEqual(store.runMeta().nLoci, 3)
        XCTAssertEqual(store.summaries(filter: .init(q: "provirus")).map(\.id), ["chr2:200-210"])
        XCTAssertEqual(store.summaries(filter: .init(cls: "ALU")).map(\.id), ["chr1:100-115"])
        XCTAssertEqual(store.summaries(filter: .init(call: "UNCERTAIN")).map(\.id), ["chrX:50-40"])
        XCTAssertEqual(store.summaries(filter: .init(minCarriers: 2)).map(\.id), ["chr1:100-115"])
        XCTAssertEqual(store.summaries(filter: .init(somatic: "B,C")).map(\.id), ["chr1:100-115", "chr2:200-210"])
        XCTAssertEqual(store.summaries(filter: .init(somatic: "all")).count, 3)
        try store.setReview("chrX:50-40", verdict: "unsure", note: "")
        try store.setAnnotation("chr1:100-115", class: "", note: "only a note")
        XCTAssertEqual(store.summaries(filter: .init(reviewed: "yes")).map(\.id), ["chrX:50-40"])
        XCTAssertEqual(store.summaries(filter: .init(reviewed: "no")).map(\.id), ["chr1:100-115", "chr2:200-210"])
        XCTAssertEqual(store.summaries(filter: .init(reviewed: "unsure")).map(\.id), ["chrX:50-40"])
        XCTAssertEqual(store.summaries(filter: .init(q: "ONLY A")).map(\.id), ["chr1:100-115"])
        XCTAssertEqual(store.summaries(filter: .init(finalVerdicts: [""])).map(\.id), ["chr1:100-115", "chr2:200-210"])
        XCTAssertEqual(store.summaries(sort: .carriers).map(\.id), ["chr1:100-115", "chrX:50-40", "chr2:200-210"])
        XCTAssertEqual(store.summaries(sort: .carriersAsc).map(\.id), ["chr2:200-210", "chrX:50-40", "chr1:100-115"])
        XCTAssertEqual(store.summaries(sort: .gap).map(\.id), ["chr1:100-115", "chr2:200-210", "chrX:50-40"])
        XCTAssertEqual(store.summaries(sort: .position).map(\.id), ["chr1:100-115", "chr2:200-210", "chrX:50-40"])
        XCTAssertEqual(store.summaries(sort: LocusSort(python: "nonsense")).map(\.id), store.summaries().map(\.id))
        let nb = store.neighbours(of: "chr2:200-210")
        XCTAssertEqual(nb.prev, "chr1:100-115"); XCTAssertEqual(nb.next, "chrX:50-40"); XCTAssertEqual(nb.index, 1)
        XCTAssertEqual(store.neighbours(of: "chr3:300-400").index, nil)
        XCTAssertFalse(store.has("chr3:300-400")); XCTAssertTrue(store.has("chr1:100-115"))
        // re-classification
        try store.setReclassification("chr2:200-210", class: "ALU", conclusion: "AluY", notes: ["r1"], rulesVersion: "v1")
        try store.setReclassification("chr1:100-115", class: "ALU", conclusion: "AluY", notes: [], rulesVersion: "v1")
        XCTAssertEqual(store.summaries(filter: .init(reclassified: true)).map(\.id), ["chr2:200-210"])
        XCTAssertEqual(store.locusRow("chr2:200-210")?.reNotes, ["r1"])
        XCTAssertNotNil(store.locusRow("chr2:200-210")?.reUpdated)
        XCTAssertEqual(store.locusRow("chr2:200-210")?.class, "PROVIRUS_LTR")
        XCTAssertEqual(store.lociNeedingReclassification(rulesVersion: "v1"), ["chr3:300-400", "chrX:50-40"])
        // export: annotated order (ann_ord), then the rest by id; annotation-only rows included
        let tsv = store.exportReviewsTSV().split(separator: "\n").map { $0.split(separator: "\t", omittingEmptySubsequences: false) }
        XCTAssertEqual(tsv.count, 3)
        XCTAssertEqual(tsv[1][0], "chr1:100-115"); XCTAssertEqual(tsv[2][0], "chrX:50-40")
        XCTAssertEqual(tsv[1][14], "only a note")
    }

    func testTransactionRollbackAndConcurrency() throws {
        XCTAssertThrowsError(try store.transaction {
            try store.setReview("chr1:100-115", verdict: "TP", note: "")
            throw PTError("boom")
        })
        XCTAssertNil(store.review("chr1:100-115"))
        let ids = (0..<200).map { "chr4:\($0 * 100)-\($0 * 100 + 10)" }
        DispatchQueue.concurrentPerform(iterations: ids.count) { i in
            do {
                try store.putLocus(try LocusRow(id: ids[i]))
                try store.setReview(ids[i], verdict: i % 2 == 0 ? "TP" : "FP", note: "n\(i)")
                _ = store.summaries()
            } catch { XCTFail("\(error)") }
        }
        XCTAssertEqual(store.reviews().count, 200)
        XCTAssertEqual(store.nReviewed(), 200)
    }

    func testEvidenceBlobAndCreateTwice() throws {
        try store.putEvidence("chr1:100-115", json: Data(#"{"a":[1,2,3]}"#.utf8))
        XCTAssertEqual(try store.evidenceData("chr1:100-115"), Data(#"{"a":[1,2,3]}"#.utf8))
        XCTAssertTrue(store.hasBlob("chr1:100-115", kind: .evidence))
        XCTAssertThrowsError(try DocumentStore.create(at: store.url))
        let notDoc = dir.appendingPathComponent("x.sqlite")
        try Data().write(to: notDoc)
        XCTAssertThrowsError(try DocumentStore.open(at: notDoc))
        try store.deleteLocus("chr1:100-115")
        XCTAssertNil(try store.evidenceData("chr1:100-115"))
        XCTAssertNil(store.locusRow("chr1:100-115"))
    }

    func testLegacyImportOldSchema() throws {
        // a pre-migration reviews file (no ann_* / verdict2 columns)
        let old = dir.appendingPathComponent("old.reviews.sqlite")
        let db = try SQLiteDB(path: old.path, flags: 6)   // READWRITE | CREATE
        try db.exec("""
            CREATE TABLE reviews (locus TEXT PRIMARY KEY, verdict TEXT NOT NULL DEFAULT '', note TEXT NOT NULL DEFAULT '', updated TEXT);
            INSERT INTO reviews VALUES ('chr1:100-115', 'TP', 'old', '2026-01-01 00:00:00');
            """)
        db.close()
        XCTAssertEqual(try store.importLegacyReviews(from: old), 1)
        let r = try XCTUnwrap(store.review("chr1:100-115"))
        XCTAssertEqual(r.verdict, "TP"); XCTAssertEqual(r.verdict2, ""); XCTAssertEqual(r.updated, "2026-01-01 00:00:00")
        XCTAssertEqual(r.final, "TP")
        try store.setReview("chr1:100-115", verdict: "FP", note: "new")
        XCTAssertEqual(try store.importLegacyReviews(from: old, overwrite: false), 0)
        XCTAssertEqual(store.review("chr1:100-115")?.verdict, "FP")
    }
}

extension String { var nilIfEmpty: String? { isEmpty ? nil : self } }
