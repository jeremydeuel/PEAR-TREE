// Synthetic parity for paths the 165 gold loci never reach (scripts/dump_recon_synth.py):
// extend_through / _readthrough across poly-A runs, and _events with inversions / deletions / duplications.
import XCTest
import Foundation
import PTBase
import PTModels
import PTAlign
@testable import PTReconstruct

final class PTReconstructSyntheticTests: XCTestCase {
    func load() throws -> [String: Any] {
        let url = fixtures.appendingPathComponent("gold_recon/synthetic.json")
        guard FileManager.default.fileExists(atPath: url.path) else { throw XCTSkip("synthetic.json absent") }
        return try JSONSerialization.jsonObject(with: Data(contentsOf: url)) as! [String: Any]
    }

    func infoJSON(_ x: RTInfo) -> Any {
        let r = Reconstructor.rtOut(x, at: x.at)
        return stripNulls(try! JSONSerialization.jsonObject(with: PTJSON.encode(r)))
    }

    func testExtendThroughAndReadthrough() throws {
        let cases = try load()["extend"] as! [[String: Any]]
        let lib = try RteLibrary(libDir: libDir)
        let cons = consensusEntries(lib)
        var ok = 0, rtOK = 0, withRT = 0
        for (i, c) in cases.enumerated() {
            let seed = Array((c["seed"] as! String).utf8)
            let pqs = (c["reads"] as! [String]).map { PreparedQuery($0) }
            let stop = (c["far"] as? String).map { Closer(farFlank: Array($0.utf8), startAfter: seed.count) }
            let (C, n, at, info) = extendThrough(seed, pqs, stop: stop, cons: cons)
            let o = c["out"] as! [String: Any]
            var d: [String] = []
            if str(C) != o["contig"] as! String { d.append("contig") }
            if n != o["n"] as! Int { d.append("n") }
            if at != o["at"] as? Int { d.append("at") }
            let pinfo = (o["info"] as! [Any]).map(stripNulls)
            if !info.isEmpty { withRT += 1 }
            var di: [String] = []
            diff(info.map(infoJSON), pinfo, "info", &di)
            d += di
            if d.isEmpty { ok += 1 } else { print("extend case \(i): \(d)") }
            // _readthrough directly on the seed
            let rt = readthrough(seed, pqs, cons)
            if let prt = c["readthrough"] as? [String: Any] {
                var dr: [String] = []
                if let rt {
                    if str(rt.0) != prt["contig"] as! String { dr.append("contig") }
                    diff(infoJSON(rt.1), stripNulls(prt["info"]!), "info", &dr)
                } else { dr.append("nil") }
                if dr.isEmpty { rtOK += 1 } else { print("readthrough case \(i): \(dr)") }
            } else if rt == nil { rtOK += 1 } else { print("readthrough case \(i): unexpected hit") }
        }
        print("synthetic extend_through: \(ok)/\(cases.count) identical (\(withRT) with read-through); _readthrough \(rtOK)/\(cases.count)")
        XCTAssertEqual(ok, cases.count)
        XCTAssertEqual(rtOK, cases.count)
    }

    func testEvents() throws {
        let cases = try load()["events"] as! [[String: Any]]
        var ok = 0
        for (i, c) in cases.enumerated() {
            let segs = try PTJSON.decode([ReconSegment].self, from: JSONSerialization.data(withJSONObject: c["segs"]!))
            let ct = c["contigs"] as! [String: Any]
            let contigs = ReconContigs(R: nil, L: nil, merged: ct["merged"] as! Bool, how: nil,
                                       conflict: ct["conflict"] as? String, rInsert: "", lInsert: "", polished: nil)
            let ev = events(segs, entName: c["ent"] as? String, entLen: c["ent_len"] as! Int, strand: c["strand"] as? String,
                            kind: c["kind"] as! String, gap: c["gap"] as? Int, contigs: contigs)
            var d: [String] = []
            diff(stripNulls(try JSONSerialization.jsonObject(with: PTJSON.encode(ev))), stripNulls(c["events"]!), "events", &d)
            if d.isEmpty { ok += 1 } else { print("events case \(i): \(Set(d))") }
        }
        print("synthetic _events: \(ok)/\(cases.count) identical")
        XCTAssertEqual(ok, cases.count)
    }

    /// The comparison itself must catch differences (negative control).
    func testDiffDetects() {
        var d: [String] = []
        diff(["a": 1.0, "b": ["x"]] as [String: Any], ["a": 1.0001, "b": ["y"]] as [String: Any], "", &d)
        XCTAssertEqual(Set(d), [".a", ".b[]"])
        d = []
        diff(["a": true] as [String: Any], ["a": 1] as [String: Any], "", &d)
        XCTAssertEqual(d, [".a"])
        d = []
        diff(["a": [1, 2]] as [String: Any], ["a": [1]] as [String: Any], "", &d)
        XCTAssertEqual(d, [".a[len]"])
    }
}
