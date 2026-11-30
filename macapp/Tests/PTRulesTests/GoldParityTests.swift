// PTRules parity with the pinned Python (annotate_v2 @ 9edde22): replays the gold cases written by
// macapp/scripts/dump_rules_gold.py. Byte-identical conclusion / class required.
//  - GoldSubset.json (next to this file, synthetic sequences only): always runs.
//  - macapp/.fixtures/gold_rules/{tests,synthetic,real}.json: skipped when absent.
import XCTest
import PTBase
@testable import PTRules

struct GoldCase: Decodable {
    var kind: String
    var id: String
    var group: String?
    var config: RuleConfig?
    var evidence: RuleEvidence?
    var evidences: [RuleEvidence]?
    var window: Int?
    var expect: JSONValue
    // site
    var contig: String?
    var lo: Int?
    var hi: Int?
    var genes: [SiteGene]?
    // rte_locus_class
    var legacy: String?
    var record: RteRecordEvidence?
    var sources: [RteSource]?
    var flankHit: [JSONValue]?
    // element_class
    var conclusion: String?
    // flank_source
    var pos: Int?
    var assembly: String?
    var flanks: [String: String]?
    // gt_query
    var leftSeq: String?
    var rightSeq: String?
    var reads: [[String]]?
}

/// Replays one gold case; returns mismatch descriptions (empty = parity).
func checkGold(_ c: GoldCase) -> [String] {
    var bad: [String] = []
    func eq(_ what: String, _ got: String?, _ want: JSONValue?) {
        let w: String? = { if case .string(let s)? = want { return s }; return nil }()
        if got != w { bad.append("\(c.id) \(what):\n   got  \(got ?? "nil")\n   want \(w ?? "nil")") }
    }
    func eqB(_ what: String, _ got: Bool, _ want: JSONValue?) {
        if case .bool(let w)? = want, w == got { return }
        bad.append("\(c.id) \(what): got \(got) want \(String(describing: want))")
    }
    func eqI(_ what: String, _ got: Int?, _ want: JSONValue?) {
        let w: Int? = { if case .number(let n)? = want { return Int(n) }; return nil }()
        if got != w { bad.append("\(c.id) \(what): got \(String(describing: got)) want \(String(describing: w))") }
    }
    let cfg = c.config ?? .default
    switch c.kind {
    case "insertion":
        let ev = c.evidence!
        let e = c.expect
        let r = classify(ev, config: cfg)
        eq("conclusion", r.coreConclusion, e["conclusion"])
        eq("elementClass", r.elementClass, e["elementClass"])
        eq("gtCore", r.gtCore, e["gtCore"])
        eqB("hasLeftPolyA", r.hasLeftPolyA, e["hasLeftPolyA"])
        eqB("hasRightPolyA", r.hasRightPolyA, e["hasRightPolyA"])
        eq("partnerConflict", r.partnerConflict, e["partnerConflict"])
        eqI("noSiteBranchLine", r.noSiteBranchLine, e["noSiteBranchLine"])
        eqI("elementBranchLine", r.elementBranchLine, e["elementBranchLine"])
        let ins = InsertionRules(ev, cfg)
        eq("breakpointSv", ins.breakpointSvSubtype(), e["breakpointSv"])
        eq("balancedSv", InsertionRules(ev, cfg).balancedBreakpointSv(), e["balancedSv"])
        eq("provirus", InsertionRules(ev, cfg).provirusConclusion(), e["provirus"])
        let fl = ev.leftDfams.map { ins.dfamIsFlankLeak($0, "left") }
        let fr = ev.rightDfams.map { ins.dfamIsFlankLeak($0, "right") }
        if JSONValue.array(fl.map { .bool($0) }) != e["flankLeakLeft"] || JSONValue.array(fr.map { .bool($0) }) != e["flankLeakRight"] {
            bad.append("\(c.id) flankLeak: got \(fl) \(fr)")
        }
        let site: JSONValue = r.site.map { .array([.string($0.region), .string($0.gene), .string($0.strand), .string($0.text)]) } ?? .null
        if site != (e["site"] ?? .null) { bad.append("\(c.id) site: got \(site) want \(String(describing: e["site"]))") }
        // builder contract: every lift / window the Python asked for is enumerated by the helpers
        let lq = Set(ev.liftQueries())
        for l in ev.remapLift?.lifts ?? [] where !lq.contains(LiftQuery(contig: l.contig, pos: l.pos, strand: l.strand)) {
            bad.append("\(c.id) liftQueries() misses \(l.contig):\(l.pos)\(l.strand)")
        }
        let rq = Set(ev.refQueries(config: cfg))
        for w in ev.discoveryGenome?.windows ?? [] where !rq.contains(RefQuery(contig: w.contig, start: w.start, end: w.end)) {
            bad.append("\(c.id) refQueries() misses \(w.contig):\(w.start)-\(w.end)")
        }
        if e["cls"] != nil {
            eq("cls", r.cls, e["cls"])
            eq("locusConclusion", r.conclusion, e["locusConclusion"])
        }
    case "reciprocal":
        var evs = c.evidences!
        linkReciprocalTranslocations(&evs, config: cfg, window: c.window ?? 100000)
        for (i, ev) in evs.enumerated() {
            let want = c.expect.array![i]
            eq("partner[\(i)]", ev.reciprocalPartner, want["partner"])
            eq("conclusion[\(i)]", classify(ev, config: cfg).coreConclusion, want["conclusion"])
        }
    case "site":
        let s = GeneSiteModel(genes: c.genes!, config: cfg).annotate(contig: c.contig!, lo: c.lo!, hi: c.hi!)
        let got: JSONValue = .array([.string(s.region), .string(s.gene), .string(s.strand), .string(s.text)])
        if got != c.expect { bad.append("\(c.id) site: got \(got) want \(c.expect)") }
    case "rte_locus_class":
        var src: [String: RteSource] = [:]
        for s in c.sources ?? [] { src[s.id] = s }
        let fh: (String, Int)? = c.flankHit.flatMap { a in (a[0].string!, a[1].int!) }
        let (cls, note) = RteLocusClass.locusClass(c.legacy!, record: c.record, sources: src, flankHit: fh)
        let got: JSONValue = .array([.string(cls), .string(note)])
        if got != c.expect { bad.append("\(c.id) rte_locus_class: got \(got) want \(c.expect)") }
    case "flank_source":
        let lib = RteFlankLibrary(sources: c.sources ?? [], flanks3: c.flanks ?? [:])
        let h = RteFlankSearch.flankSourceAt(lib, contig: c.contig, pos: c.pos, assembly: c.assembly ?? "hs1")
        let got: JSONValue = h.map { .array([.string($0.0), .number(Double($0.1))]) } ?? .null
        if got != c.expect { bad.append("\(c.id) flank_source: got \(got) want \(c.expect)") }
    case "element_class":
        eq("element_class", elementClass(c.conclusion!), c.expect)
    case "gt_query":
        let cands = c.reads!.compactMap {
            GtQueries.candidate(leftSeq: c.leftSeq!, rightSeq: c.rightSeq!, side: $0[0], role: $0[1], seq: $0[2], config: cfg)
        }
        let got: JSONValue = .array(GtQueries.select(cands, config: cfg).map { .array([.string($0.side), .string($0.seq)]) })
        if got != c.expect { bad.append("\(c.id) gt_query: got \(got) want \(c.expect)") }
    default:
        bad.append("\(c.id): unknown kind \(c.kind)")
    }
    return bad
}

final class GoldParityTests: XCTestCase {
    static let here = URL(fileURLWithPath: #filePath).deletingLastPathComponent()
    static let fixtures = here.deletingLastPathComponent().deletingLastPathComponent()
        .appendingPathComponent(".fixtures/gold_rules")

    func replay(_ url: URL, file: StaticString = #filePath, line: UInt = #line) throws -> (Int, [String]) {
        let t0 = Date()
        let cases = try JSONDecoder().decode([GoldCase].self, from: Data(contentsOf: url))
        let t1 = Date()
        var bad: [String] = []
        var kinds: [String: Int] = [:]
        for c in cases {
            kinds[c.kind, default: 0] += 1
            bad += checkGold(c)
        }
        // classification alone (what Reclassifier pays per locus)
        let ins = cases.filter { $0.kind == "insertion" }
        let t2 = Date()
        for c in ins { _ = classify(c.evidence!, config: c.config ?? .default) }
        let dt = Date().timeIntervalSince(t2)
        print("PTRules gold \(url.lastPathComponent): \(cases.count) cases \(kinds.sorted { $0.key < $1.key }), \(bad.count) mismatches; "
              + "decode \(String(format: "%.1f", t1.timeIntervalSince(t0))) s, classify \(ins.count) loci in \(String(format: "%.2f", dt)) s "
              + "(\(String(format: "%.0f", ins.isEmpty ? 0 : dt / Double(ins.count) * 1e6)) us/locus)")
        for b in bad.prefix(15) { print("  MISMATCH \(b)") }
        XCTAssertEqual(bad.count, 0, "\(bad.count) mismatches in \(url.lastPathComponent); first: \(bad.first ?? "")", file: file, line: line)
        return (cases.count, bad)
    }

    func testCommittedSubset() throws {
        let (n, _) = try replay(Self.here.appendingPathComponent("GoldSubset.json"))
        XCTAssertGreaterThan(n, 40)
    }

    func fixture(_ name: String) throws -> URL {
        let u = Self.fixtures.appendingPathComponent(name)
        guard FileManager.default.fileExists(atPath: u.path) else { throw XCTSkip("no \(u.path) (run scripts/dump_rules_gold.py)") }
        return u
    }

    func testGoldTests() throws { _ = try replay(try fixture("tests.json")) }
    func testGoldSynthetic() throws { _ = try replay(try fixture("synthetic.json")) }
    func testGoldReal() throws { _ = try replay(try fixture("real.json")) }
}
