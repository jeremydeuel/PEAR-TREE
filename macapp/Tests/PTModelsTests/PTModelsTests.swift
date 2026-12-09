import XCTest
import Foundation
import PTBase
@testable import PTModels

let fixturesDir = URL(fileURLWithPath: #filePath).deletingLastPathComponent()
    .deletingLastPathComponent().deletingLastPathComponent().appendingPathComponent(".fixtures")

func goldFiles(_ sub: String) throws -> [URL] {
    let gold = fixturesDir.appendingPathComponent("gold")
    guard FileManager.default.fileExists(atPath: gold.path) else { throw XCTSkip("no .fixtures/gold") }
    var out: [URL] = []
    for p in try FileManager.default.contentsOfDirectory(atPath: gold.path).sorted() {
        let dir = gold.appendingPathComponent(p).appendingPathComponent(sub)
        if sub.hasSuffix(".json") {
            if FileManager.default.fileExists(atPath: dir.path) { out.append(dir) }
            continue
        }
        guard let names = try? FileManager.default.contentsOfDirectory(atPath: dir.path) else { continue }
        out += names.filter { $0.hasSuffix(".json") }.sorted().map { dir.appendingPathComponent($0) }
    }
    return out
}

/// Drop null-valued object keys recursively (synthesized Codable omits nil).
func stripNulls(_ v: JSONValue) -> JSONValue {
    switch v {
    case .object(let o):
        var r: [String: JSONValue] = [:]
        for (k, x) in o where x != .null { r[k] = stripNulls(x) }
        return .object(r)
    case .array(let a): return .array(a.map(stripNulls))
    default: return v
    }
}

/// First difference between two JSON values (path), or nil.
func firstDiff(_ a: JSONValue, _ b: JSONValue, _ path: String = "$") -> String? {
    switch (a, b) {
    case (.object(let x), .object(let y)):
        for k in Set(x.keys).union(y.keys).sorted() {
            guard let xv = x[k] else { return "\(path).\(k): missing in gold, present in swift" }
            guard let yv = y[k] else { return "\(path).\(k): present in gold, missing in swift" }
            if let d = firstDiff(xv, yv, "\(path).\(k)") { return d }
        }
        return nil
    case (.array(let x), .array(let y)):
        if x.count != y.count { return "\(path): array length \(x.count) vs \(y.count)" }
        for i in 0..<x.count { if let d = firstDiff(x[i], y[i], "\(path)[\(i)]") { return d } }
        return nil
    default:
        return a == b ? nil : "\(path): \(a) vs \(b)"
    }
}

func checkGold<T: Codable & Equatable>(_ type: T.Type, _ files: [URL], file: StaticString = #filePath,
                                       line: UInt = #line) throws {
    XCTAssertFalse(files.isEmpty, file: file, line: line)
    for f in files {
        let data = try Data(contentsOf: f)
        let model: T
        do { model = try PTJSON.decode(T.self, from: data) } catch {
            XCTFail("\(f.lastPathComponent): \(error)", file: file, line: line); continue
        }
        let enc = try PTJSON.encode(model)
        let again = try PTJSON.decode(T.self, from: enc)
        XCTAssertEqual(model, again, "round trip \(f.lastPathComponent)", file: file, line: line)
        let gold = stripNulls(try PTJSON.decode(JSONValue.self, from: data))
        let mine = stripNulls(try PTJSON.decode(JSONValue.self, from: enc))
        if let d = firstDiff(gold, mine) {
            XCTFail("\(f.deletingLastPathComponent().lastPathComponent)/\(f.lastPathComponent): \(d)", file: file, line: line)
        }
    }
}

final class GoldDecodeTests: XCTestCase {
    func testLocusDetail() throws { try checkGold(LocusDetail.self, try goldFiles("locus")) }
    func testReconstruction() throws { try checkGold(Reconstruction.self, try goldFiles("reconstruct")) }
    func testTreeView() throws { try checkGold(TreeView.self, try goldFiles("tree.json")) }
    func testRunMeta() throws { try checkGold(RunMeta.self, try goldFiles("meta.json")) }

    struct LociList: Codable, Equatable { var total: Int; var rows: [LocusSummary] }
    func testLociList() throws { try checkGold(LociList.self, try goldFiles("loci.json")) }

    func testStorableStripsRequestFields() throws {
        let f = try XCTUnwrap(try goldFiles("locus").first)
        let d = try PTJSON.decode(LocusDetail.self, from: Data(contentsOf: f))
        let s = d.storable
        XCTAssertNil(s.review); XCTAssertNil(s.prevId); XCTAssertNil(s.timings); XCTAssertNil(s.somatic)
        XCTAssertEqual(s.clips, d.clips)
        let back = s.withRequestFields(prevId: d.prevId, nextId: d.nextId, index: d.index, total: d.total,
                                       review: d.review, annotationOverride: d.annotationOverride!, somatic: d.somatic)
        var dt = d; dt.timings = nil
        XCTAssertEqual(back, dt)
    }

    func testRteConsensusIsDecoded() throws {
        var found = false
        for f in try goldFiles("locus") {
            let d = try PTJSON.decode(LocusDetail.self, from: Data(contentsOf: f))
            for c in d.clips where c.rte?.consensus != nil {
                found = true
                XCTAssertFalse(c.rte!.consensus!.name.isEmpty)
                XCTAssertNil(c.rte!.consensus!.consensus)
            }
        }
        XCTAssertTrue(found)
    }
}

final class ReviewLogicTests: XCTestCase {
    func testRteFamily() {
        XCTAssertEqual(ReviewLogic.rteFamily("LINE1"), "L1")
        XCTAssertEqual(ReviewLogic.rteFamily("l1hs"), "L1")
        XCTAssertEqual(ReviewLogic.rteFamily("ALU"), "Alu")
        XCTAssertEqual(ReviewLogic.rteFamily("AluYa5"), "Alu")
        XCTAssertEqual(ReviewLogic.rteFamily("SVA_F1"), "SVA")
        XCTAssertNil(ReviewLogic.rteFamily("PROVIRUS_LTR"))
        XCTAssertNil(ReviewLogic.rteFamily(nil))
        XCTAssertNil(ReviewLogic.rteFamily("processed_pseudogene"))
        XCTAssertEqual(ReviewLogic.elementKey("ERV/LTR"), "ERV")
        XCTAssertEqual(ReviewLogic.elementKey("unknown"), "other")
    }

    func testFinalVerdict() {
        // the second sign-off was removed: one verdict is final, except that a second sign-off recorded
        // before the removal which rejected a first TP on a LINE / ALU / SVA call still counts
        XCTAssertEqual(ReviewLogic.finalVerdict(verdict: "TP", verdict2: "", cls: "ALU"), "TP")
        XCTAssertEqual(ReviewLogic.finalVerdict(verdict: "TP", verdict2: nil, cls: "LINE1"), "TP")
        XCTAssertEqual(ReviewLogic.finalVerdict(verdict: "TP", verdict2: "TP", cls: "SVA"), "TP")
        XCTAssertEqual(ReviewLogic.finalVerdict(verdict: "TP", verdict2: "FP", cls: "SVA"), "FP")
        XCTAssertEqual(ReviewLogic.finalVerdict(verdict: "TP", verdict2: "unsure", cls: "SVA"), "unsure")
        XCTAssertEqual(ReviewLogic.finalVerdict(verdict: "TP", verdict2: "FP", cls: "PROVIRUS_LTR"), "TP")
        XCTAssertEqual(ReviewLogic.finalVerdict(verdict: "FP", verdict2: "TP", cls: "ALU"), "FP")
        XCTAssertEqual(ReviewLogic.finalVerdict(verdict: nil, verdict2: nil, cls: "ALU"), "")
        XCTAssertFalse(ReviewLogic.secondRequired(verdict: "TP", cls: "ALU"))
        XCTAssertFalse(ReviewLogic.secondRequired(verdict: "unsure", cls: "ALU"))
        let r = Review.make(verdict: "TP", note: "x", verdict2: nil, note2: nil, effectiveClass: "LINE1")
        XCTAssertEqual(r.final, "TP"); XCTAssertEqual(r.secondRequired, false); XCTAssertEqual(r.verdict2, "")
    }

    func testCleanClass() throws {
        XCTAssertEqual(try ReviewLogic.cleanClass("  SV \t (non-TPRT)\n "), "SV (non-TPRT)")
        XCTAssertEqual(try ReviewLogic.cleanClass(nil), "")
        XCTAssertThrowsError(try ReviewLogic.cleanClass(String(repeating: "x", count: 101)))
        XCTAssertNoThrow(try ReviewLogic.cleanClass(String(repeating: "x", count: 100)))
        XCTAssertEqual(try ReviewLogic.cleanNote("  hi \n"), "hi")
        XCTAssertThrowsError(try ReviewLogic.cleanNote(String(repeating: "x", count: 5001)))
        XCTAssertEqual(ReviewLogic.annotationClasses(runClasses: ["unknown", "ALU", "templated_insertion", "(not annotated)"]),
                       ReviewLogic.annotationClasses + ["(not annotated)"])
    }

    func testParseLocusID() throws {
        let p = try LocusID.parse("chr5:75418-75446")
        XCTAssertEqual(p.contig, "chr5"); XCTAssertEqual(p.gap, 28); XCTAssertEqual(p.kind, "TSD")
        XCTAssertNil(p.oneSidedToken); XCTAssertNil(p.tokenOn)
        XCTAssertEqual(try LocusID.parse("1:100-100").kind, "BLUNT")
        let d = try LocusID.parse("10:16209685-16209657")
        XCTAssertEqual(d.kind, "DELETION"); XCTAssertEqual(d.gap, -28)
        let o = try LocusID.parse("chr2:123-oneside_123")
        XCTAssertEqual(o.kind, "ONE_SIDED"); XCTAssertNil(o.gap); XCTAssertEqual(o.end, 123)
        XCTAssertEqual(o.oneSidedToken, "oneside_123"); XCTAssertEqual(o.tokenOn, "end")
        let s = try LocusID.parse("chr2:polyA_77-90")
        XCTAssertEqual(s.tokenOn, "start"); XCTAssertEqual(s.start, 77)
        let h = try LocusID.parse("HLA-A*01:01:01:01:100-120")
        XCTAssertEqual(h.contig, "HLA-A*01:01:01:01"); XCTAssertEqual(h.gap, 20)
        XCTAssertThrowsError(try LocusID.parse("nonsense"))
        XCTAssertTrue(LocusID.locusOK("nonsense"))
        XCTAssertTrue(LocusID.locusOK("1:100-140"))
        XCTAssertFalse(LocusID.locusOK("1:100-141"))
        XCTAssertTrue(LocusID.locusOK("1:130-100"))
        XCTAssertFalse(LocusID.locusOK("1:131-100"))
        XCTAssertTrue(LocusID.gapOK(nil))
        XCTAssertTrue(LocusID.natKey("chr2") < LocusID.natKey("chr10"))
        XCTAssertTrue(LocusID.natKey("22") < LocusID.natKey("X"))
        XCTAssertTrue(LocusID.natKey("chrX") < LocusID.natKey("chrM"))
    }
}
