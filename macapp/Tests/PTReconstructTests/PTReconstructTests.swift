// PTReconstruct parity: replays every gold locus (165 over PD57332 + PD42191) through prepare/finish and
// compares the encoded Reconstruction with gold/<P>/reconstruct/<id>.json (per-request keys and null-valued
// keys dropped on both sides). Inputs: gold/<P>/locus/<id>.json (LOCUS JSON), gold_raw/<P>/<id>.json
// (Dataset.get: reads, gap, kind); genome fetches and gmap.map_read results recorded from the Python by
// scripts/dump_recon_gold.py into gold_recon/<P>/<id>.json.
import XCTest
import Foundation
import PTBase
import PTModels
import PTAlign
import PTReconstruct

let macappDir = URL(fileURLWithPath: #filePath).resolvingSymlinksInPath()
    .deletingLastPathComponent().deletingLastPathComponent().deletingLastPathComponent()
let fixtures = macappDir.appendingPathComponent(".fixtures")
let libDir = macappDir.deletingLastPathComponent().appendingPathComponent("resources/rte_library")

struct RawFile: Decodable {
    struct R: Decodable { var side: String; var role: String; var sample: String; var frag: String; var r12: JSONValue; var seq: String }
    var reads: [R]
    var gap: Int?
    var kind: String
}

/// Genome.fetch replayed from the Python recording.
struct ReplayContext: ReconstructionContext {
    let seqs: [String: String]
    func fetch(contig: String, start: Int, end: Int) -> String {
        guard let s = seqs["\(contig):\(start):\(end)"] else { fatalError("unrecorded fetch \(contig):\(start)-\(end)") }
        return s
    }
}

struct Case {
    let P: String, file: String
    let detail: LocusDetail
    let raw: ReconstructionRawInput
    let ctx: ReplayContext
    let maps: [(String, String?, Int?, GenomePlacement?)]
    let gold: Any
}

let perRequest: Set<String> = ["review", "somatic", "annotation_override", "timings"]

func stripNulls(_ x: Any) -> Any {
    if let d = x as? [String: Any] {
        var o: [String: Any] = [:]
        for (k, v) in d where !(v is NSNull) { o[k] = stripNulls(v) }
        return o
    }
    if let a = x as? [Any] { return a.map(stripNulls) }
    return x
}

func isBool(_ x: Any) -> Bool { (x as AnyObject) is NSNumber && CFGetTypeID(x as CFTypeRef) == CFBooleanGetTypeID() }

/// Mismatching paths (indices collapsed to []) between a and b.
func diff(_ a: Any, _ b: Any, _ path: String, _ out: inout [String]) {
    if let da = a as? [String: Any], let db = b as? [String: Any] {
        for k in Set(da.keys).union(db.keys).sorted() {
            guard let x = da[k], let y = db[k] else { out.append("\(path).\(k)(missing)"); continue }
            diff(x, y, "\(path).\(k)", &out)
        }
        return
    }
    if let la = a as? [Any], let lb = b as? [Any] {
        if la.count != lb.count { out.append("\(path)[len]"); return }
        for (x, y) in zip(la, lb) { diff(x, y, "\(path)[]", &out) }
        return
    }
    if let na = a as? NSNumber, let nb = b as? NSNumber, !(a is String), !(b is String) {
        if isBool(a) != isBool(b) || na.doubleValue != nb.doubleValue { out.append(path) }
        return
    }
    if let sa = a as? String, let sb = b as? String { if sa != sb { out.append(path) }; return }
    out.append(path + "(type)")
}

func loadCases() throws -> [Case] {
    let goldRoot = fixtures.appendingPathComponent("gold")
    guard FileManager.default.fileExists(atPath: fixtures.appendingPathComponent("gold_recon").path) else {
        throw XCTSkip(".fixtures/gold_recon absent")
    }
    var cases: [Case] = []
    for P in ["PD57332", "PD42191"] {
        let rdir = goldRoot.appendingPathComponent("\(P)/reconstruct")
        guard let files = try? FileManager.default.contentsOfDirectory(atPath: rdir.path) else { continue }
        for f in files.sorted() where f.hasSuffix(".json") {
            let detail = try PTJSON.decode(LocusDetail.self, from: Data(contentsOf: goldRoot.appendingPathComponent("\(P)/locus/\(f)")))
            let rf = try JSONDecoder().decode(RawFile.self, from: Data(contentsOf: fixtures.appendingPathComponent("gold_raw/\(P)/\(f)")))
            let raw = ReconstructionRawInput(reads: rf.reads.map {
                ReconstructionRead(side: $0.side, role: $0.role, sample: $0.sample, frag: $0.frag, r12: $0.r12, seq: $0.seq)
            }, gap: rf.gap, kind: rf.kind)
            let rec = try JSONSerialization.jsonObject(with: Data(contentsOf: fixtures.appendingPathComponent("gold_recon/\(P)/\(f)"))) as! [String: Any]
            var seqs: [String: String] = [:]
            for x in rec["fetches"] as! [[Any]] {
                seqs["\(x[0] as! String):\(x[1] as! Int):\(x[2] as! Int)"] = (x[3] as! String)
            }
            var maps: [(String, String?, Int?, GenomePlacement?)] = []
            for x in rec["maps"] as! [[Any]] {
                let gp: GenomePlacement? = x[3] is NSNull ? nil
                    : try PTJSON.decode(GenomePlacement.self, from: JSONSerialization.data(withJSONObject: x[3]))
                maps.append((x[0] as! String, x[1] as? String, x[2] as? Int, gp))
            }
            var gold = try JSONSerialization.jsonObject(with: Data(contentsOf: rdir.appendingPathComponent(f))) as! [String: Any]
            for k in perRequest { gold.removeValue(forKey: k) }
            cases.append(Case(P: P, file: f, detail: detail, raw: raw, ctx: ReplayContext(seqs: seqs), maps: maps,
                              gold: stripNulls(gold)))
        }
    }
    if cases.isEmpty { throw XCTSkip("no gold reconstructions") }
    return cases
}

final class PTReconstructTests: XCTestCase {
    func testGoldParity() throws {
        let cases = try loadCases()
        let lib = try RteLibrary(libDir: libDir)
        var identical = 0, queryMismatch = 0
        var queryMismatchIDs: [String] = []
        var fieldCounts: [String: Int] = [:]
        var differing: [String] = []
        var total = 0.0, worst = (0.0, "")
        for c in cases {
            let t0 = Date()
            // ltrOverlay off: the LTR models are the app's own addition, reconstruct.py has no counterpart
            let job = Reconstructor.prepare(detail: c.detail, raw: c.raw, library: lib, context: c.ctx,
                                            ltrOverlay: false, readObserved: false,
                                            trimPostRun: false, noisyLeadMerge: false)
            let t1 = Date()
            // the queries must be exactly the Python's map_read calls, in order
            let ok = job.genomeQueries.count == c.maps.count && zip(job.genomeQueries, c.maps).allSatisfy {
                $0.seq == $1.0 && $0.siteContig == $1.1 && $0.sitePos == $1.2
            }
            if !ok { queryMismatch += 1; queryMismatchIDs.append("\(c.P) \(c.detail.id)") }
            let t2 = Date()
            let rec = Reconstructor.finish(job, placements: ok ? c.maps.map(\.3) : job.genomeQueries.map { _ in nil })
            let dt = t1.timeIntervalSince(t0) + Date().timeIntervalSince(t2)
            total += dt
            if dt > worst.0 { worst = (dt, c.detail.id) }
            let enc = stripNulls(try JSONSerialization.jsonObject(with: PTJSON.encode(rec)))
            var d: [String] = []
            diff(enc, c.gold, "", &d)
            if d.isEmpty { identical += 1 } else {
                differing.append("\(c.P) \(c.detail.id): \(Array(Set(d)).sorted().prefix(6))")
                for p in Set(d) { fieldCounts[p, default: 0] += 1 }
            }
        }
        print("PTReconstruct parity: \(identical)/\(cases.count) loci identical; query-list mismatches \(queryMismatch)")
        for (k, v) in fieldCounts.sorted(by: { $0.key < $1.key }) { print("  field \(k): \(v) loci") }
        for x in differing.prefix(40) { print("  DIFF \(x)") }
        print(String(format: "PTReconstruct timing: %.1f ms/locus mean, worst %.1f ms (%@), total %.2f s",
                     total / Double(cases.count) * 1000, worst.0 * 1000, worst.1, total))
        // Not the Python's result, on purpose: the far flank starts INSIDE the seed's clip (nothing inserted --
        // tandem duplication / deletion, possibly with junction microhomology -- or an insert shorter than the
        // clip). This port closes the contig there (every junction read on the breakpoints); the Python never
        // looks inside the clip and builds flank + contig + N gap + contig + flank.
        let zeroInsert: Set<String> = [
            "PD42191 1:11832951-11832972", "PD42191 10:33071494-33071468", "PD42191 11:42852772-42852764",
            "PD42191 12:57286365-57286363", "PD42191 22:24407613-24407594", "PD42191 5:124277928-124277948",
            "PD42191 8:125844336-125844366", "PD42191 9:138098950-138098978", "PD42191 9:8484617-8484625",
        ]
        XCTAssertEqual(queryMismatchIDs.filter { !zeroInsert.contains($0) }, [])   // a changed model has other pieces to map
        let unexpected = differing.filter { d in !zeroInsert.contains { d.hasPrefix($0 + ":") } }
        XCTAssertEqual(unexpected, [])
        XCTAssertEqual(identical, cases.count - (differing.count - unexpected.count))
    }

    /// Different loci reconstructed concurrently give the same results as sequentially.
    func testConcurrentLoci() throws {
        let cases = Array(try loadCases().prefix(40))
        let lib = try RteLibrary(libDir: libDir)
        func one(_ c: Case) -> Data {
            let job = Reconstructor.prepare(detail: c.detail, raw: c.raw, library: lib, context: c.ctx, parallel: false,
                                            ltrOverlay: false, readObserved: false,
                                            trimPostRun: false, noisyLeadMerge: false)
            return try! PTJSON.encode(Reconstructor.finish(job, placements: job.genomeQueries.map { _ in nil }))
        }
        let seq = cases.map(one)
        let box = Box(cases.count)
        DispatchQueue.concurrentPerform(iterations: cases.count) { i in box.set(i, one(cases[i])) }
        for i in 0..<cases.count { XCTAssertEqual(box.v[i], seq[i], cases[i].detail.id) }
    }

    func testNotLiftable() throws {
        let c = try loadCases()[0]
        var d = c.detail
        d.lift = Lift(ok: false, contig: nil, start: nil, end: nil, strand: nil, note: "x")
        let lib = try RteLibrary(libDir: libDir)
        let r = Reconstructor.run(detail: d, raw: c.raw, library: lib, context: c.ctx)
        XCTAssertEqual(r.error, "locus not liftable to hs1: nothing to reconstruct against")
        XCTAssertNil(r.model)
        XCTAssertEqual(r.families.count, 9)
    }
}

final class Box: @unchecked Sendable {
    var v: [Data?]
    let lock = NSLock()
    init(_ n: Int) { v = Array(repeating: nil, count: n) }
    func set(_ i: Int, _ d: Data) { lock.lock(); v[i] = d; lock.unlock() }
}
