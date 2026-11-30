// PTAlign tests: hand cases (no fixtures) + exact parity against the Python reference
// (fixtures from make_fixtures.py in macapp/.fixtures/gold_align, gold LOCUS JSON in macapp/.fixtures/gold).
import XCTest
import Foundation
@testable import PTAlign

let macappDir = URL(fileURLWithPath: #filePath).resolvingSymlinksInPath().deletingLastPathComponent().deletingLastPathComponent().deletingLastPathComponent()
let fixtureDir = macappDir.appendingPathComponent(".fixtures/gold_align")
let goldDir = macappDir.appendingPathComponent(".fixtures/gold")
let libDir = macappDir.deletingLastPathComponent().appendingPathComponent("resources/rte_library")

/// One shared library for all tests (immutable, thread-safe).
let sharedLibrary: RteLibrary? = try? RteLibrary(libDir: libDir)

func loadJSON(_ name: String) throws -> Any {
    let url = fixtureDir.appendingPathComponent(name)
    guard FileManager.default.fileExists(atPath: url.path) else { throw XCTSkip("fixture \(name) absent") }
    return try JSONSerialization.jsonObject(with: Data(contentsOf: url))
}

/// Encodable -> JSONSerialization object (NSNull for nil), so it can be compared with the Python JSON.
func jsonObject<T: Encodable>(_ v: T?) -> Any {
    guard let v else { return NSNull() }
    let d = try! JSONEncoder().encode(v)
    return try! JSONSerialization.jsonObject(with: d, options: [.fragmentsAllowed])
}

func same(_ a: Any, _ b: Any) -> Bool { (a as AnyObject).isEqual(b as AnyObject) }

func pretty(_ a: Any) -> String {
    guard JSONSerialization.isValidJSONObject(a),
          let d = try? JSONSerialization.data(withJSONObject: a, options: [.sortedKeys]) else { return "\(a)" }
    return String(decoding: d, as: UTF8.self)
}

/// Runs `n` cases concurrently (also exercises thread safety); returns indices of failing cases.
func parallelFailures(_ n: Int, _ body: (Int) -> Bool) -> [Int] {
    let lock = NSLock()
    var bad: [Int] = []
    DispatchQueue.concurrentPerform(iterations: n) { i in
        if !body(i) { lock.lock(); bad.append(i); lock.unlock() }
    }
    return bad.sorted()
}

final class PTAlignHandTests: XCTestCase {
    func testExactMatchLocal() {
        let a = Align.swAlign("ACGTACGTTAG", "GGGGACGTACGTTAGCCCC")!
        XCTAssertEqual(a.score, 22)
        XCTAssertEqual(a.rStart, 4); XCTAssertEqual(a.rEnd, 15)
        XCTAssertEqual(a.qStart, 0); XCTAssertEqual(a.qEnd, 11)
        XCTAssertEqual(a.strand, .plus); XCTAssertEqual(a.cigar, "11=")
        XCTAssertEqual(a.identity, 1.0); XCTAssertEqual(a.match, String(repeating: "|", count: 11))
    }

    func testReverseStrand() {
        let q = "ACGTTAGCATCGGAT"
        let a = Align.swAlign(q, "TTTT" + Align.revcomp(q) + "TTTT")!
        XCTAssertEqual(a.strand, .minus)
        XCTAssertEqual(a.qAln, Align.revcomp(q))
        XCTAssertEqual(a.qStart, 0); XCTAssertEqual(a.qEnd, 15)
        XCTAssertEqual(a.rStart, 4); XCTAssertEqual(a.rEnd, 19)
        XCTAssertNil(Align.swAlign(q, "TTTT" + Align.revcomp(q) + "TTTT", strand: .plus).map { $0.score > 10 ? $0 : nil } ?? nil)
    }

    func testGlocalGapAndAffineCost() {
        // 3-bp deletion in the ref: 20 matches (+40) and one 3-bp gap (-5-2-2 = -9)
        let q = "ACGTTAGCATCGGATCCATG" + "GGG" + "TTACG"
        let r = "CCCC" + "ACGTTAGCATCGGATCCATG" + "TTACG" + "CCCC"
        let a = Align.swAlign(q, r, mode: .glocal, bothStrands: false)!
        XCTAssertEqual(a.score, 25 * 2 - 9)
        XCTAssertEqual(a.cigar, "19=3I6=")   // gap shifted left over the shared G (Python identical)
        XCTAssertEqual(a.gaps, 3)
        XCTAssertEqual(a.identity, 25.0 / 28.0)
    }

    func testNScoresMinusOneAndCountsAsMismatch() {
        let a = Align.swAlign("ACGTNACGTA", "ACGTNACGTA", bothStrands: false)!
        XCTAssertEqual(a.score, 9 * 2 - 1)
        XCTAssertEqual(a.cigar, "4=1X5=")
        XCTAssertEqual(a.match, "||||.|||||")
    }

    func testMapToWindowTwoCopies() {
        let q = "GATTACAGATTACACCGTAGCTAGGCTAACG"
        let w = String(repeating: "T", count: 50) + q + String(repeating: "C", count: 40) + Align.revcomp(q) + "GGGG"
        let hits = Align.mapToWindow(q, w, offset: 1000)
        XCTAssertEqual(hits.count, 2)
        XCTAssertEqual(hits[0].start, 1050)
        XCTAssertEqual(hits[0].strand, .plus)
        XCTAssertEqual(hits[0].secondBestScore, hits[1].score)
        XCTAssertEqual(hits[1].strand, .minus)
        XCTAssertNil(hits[1].secondBestScore)
        XCTAssertEqual(Align.mapToWindow("", w).count, 0)
    }

    func testNumpyRNG() {
        let g = NPPCG64(seed: 12345)
        XCTAssertEqual(g.state, U128(hi: 0x1905e0335aae9634, lo: 0x9199b0d09775add5))
        XCTAssertEqual(g.inc, U128(hi: 0xc9c7353e6e2b1f28, lo: 0x7d761f2d4027fae7))
        var r = NPPCG64(seed: 12345)
        var a = Array("ACGTACGTAAC")
        r.shuffle(&a)
        XCTAssertEqual(String(a), "AACTTCGAGAC")
    }

    func testPyRound() {
        XCTAssertEqual(pyRound(0.12345, 4), 0.1235)   // 0.12345 is above the tie in binary
        XCTAssertEqual(pyRound(2.675, 2), 2.67)       // binary below the tie
        XCTAssertEqual(pyRound(0.5, 0), 0.0)
        XCTAssertEqual(pyRound(1.0 / 3.0, 3), 0.333)
    }

    func testPolyA() {
        let p = Rte.polyaStatus("ACGTGCATGCAAAAAAAGAAAAAAAAAA")!
        XCTAssertEqual(p.base, "A"); XCTAssertEqual(p.end, "end"); XCTAssertEqual(p.length, 18); XCTAssertEqual(p.fracSeq, 0.679)
        XCTAssertNil(Rte.polyaStatus("ACGTGCATGC"))
    }

    func testLibraryAndBestFitAluFragment() throws {
        guard let lib = sharedLibrary else { throw XCTSkip("rte_library absent") }
        XCTAssertEqual(lib.entries.count, 2346)
        let i = lib.entries.firstIndex { $0.library == "consensus" && $0.name.hasPrefix("ALU") }!
        let s = String(decoding: lib.entries[i].ref.seq[50..<200], as: UTF8.self)
        let fit = lib.bestFit(s)!
        XCTAssertEqual(fit.family, "Alu")
        XCTAssertEqual(fit.strand, .plus)
        XCTAssertEqual(fit.confident, true)
        let fitR = lib.bestFit(Align.revcomp(s) )!
        XCTAssertEqual(fitR.strand, .minus)
        XCTAssertEqual(lib.bestFit(String(repeating: "A", count: 40))?.library, "polyA")
        print("RteLibrary entries \(lib.entries.count), resident ~\(lib.residentBytes / 1024) KiB")
    }
}

final class PTAlignParityTests: XCTestCase {
    func testSwAlignParity() throws {
        let cases = try loadJSON("sw.json") as! [[String: Any]]
        let bad = parallelFailures(cases.count) { k in
            let c = cases[k]
            let mode: AlignMode = (c["mode"] as! String) == "glocal" ? .glocal : .local
            let strand = (c["strand"] as? String).flatMap { Strand(rawValue: $0) }
            let a = Align.swAlign(c["q"] as! String, c["r"] as! String, mode: mode, bothStrands: c["both"] as! Bool, strand: strand)
            return same(jsonObject(a), c["expect"]!)
        }
        for k in bad.prefix(5) {
            let c = cases[k]
            print("SW MISMATCH \(k): \(pretty(c))")
        }
        print("sw_align parity: \(cases.count) cases, \(bad.count) mismatches")
        XCTAssertEqual(bad.count, 0)
    }

    func testMapToWindowParity() throws {
        let cases = try loadJSON("map.json") as! [[String: Any]]
        let windows = try loadJSON("windows.json") as! [String: String]
        let bad = parallelFailures(cases.count) { k in
            let c = cases[k]
            let w = (c["window"] as? String).map { windows[$0]! } ?? (c["w"] as! String)
            let kw = c["kw"] as! [String: Any]
            let hits = Align.mapToWindow(c["q"] as! String, w, offset: c["offset"] as! Int,
                                         minIdentity: kw["min_identity"] as? Double ?? 0.85,
                                         minAligned: kw["min_aligned"] as? Int ?? 20,
                                         maxHits: kw["max_hits"] as? Int ?? 5,
                                         mode: (kw["mode"] as? String) == "glocal" ? .glocal : .local)
            return same(jsonObject(hits), c["expect"]!)
        }
        for k in bad.prefix(3) { print("MAP MISMATCH \(k): q=\(cases[k]["q"]!) kw=\(cases[k]["kw"]!)") }
        print("map_to_window parity: \(cases.count) cases, \(bad.count) mismatches")
        XCTAssertEqual(bad.count, 0)
    }

    func testBestFitParity() throws {
        let cases = try loadJSON("bestfit.json") as! [[String: Any]]
        guard let lib = sharedLibrary else { throw XCTSkip("rte_library absent") }
        let bad = parallelFailures(cases.count) { k in
            let c = cases[k]
            let f = lib.bestFit(c["seq"] as! String, top: c["top"] as! Int, fast: c["fast"] as! Bool)
            return same(jsonObject(f), c["expect"]!)
        }
        for k in bad.prefix(3) {
            let c = cases[k]
            let f = lib.bestFit(c["seq"] as! String, top: c["top"] as! Int, fast: c["fast"] as! Bool)
            print("BESTFIT MISMATCH \(k): seq=\(c["seq"]!) top=\(c["top"]!) fast=\(c["fast"]!)\n expect=\(pretty(c["expect"]!))\n got   =\(pretty(jsonObject(f)))")
        }
        print("best_fit parity: \(cases.count) cases, \(bad.count) mismatches")
        XCTAssertEqual(bad.count, 0)
    }

    func testFitToParity() throws {
        let cases = try loadJSON("fitto.json") as! [[String: Any]]
        guard let lib = sharedLibrary else { throw XCTSkip("rte_library absent") }
        let bad = parallelFailures(cases.count) { k in
            let c = cases[k]
            let strands = (c["strands"] as! [String]).map { Strand(rawValue: $0)! }
            let f = lib.fitTo(library: c["library"] as! String, name: c["name"] as! String, seq: c["seq"] as! String,
                              strands: strands, nShuffle: c["n_shuffle"] as! Int)
            return same(jsonObject(f), c["expect"]!)
        }
        for k in bad.prefix(3) {
            let c = cases[k]
            let f = lib.fitTo(library: c["library"] as! String, name: c["name"] as! String, seq: c["seq"] as! String,
                              strands: (c["strands"] as! [String]).map { Strand(rawValue: $0)! }, nShuffle: c["n_shuffle"] as! Int)
            print("FITTO MISMATCH \(k):\n expect=\(pretty(c["expect"]!))\n got   =\(pretty(jsonObject(f)))")
        }
        print("fit_to parity: \(cases.count) cases, \(bad.count) mismatches")
        XCTAssertEqual(bad.count, 0)
    }

    func testMiscParity() throws {
        let misc = try loadJSON("misc.json") as! [String: Any]
        for p in misc["perm"] as! [[String: Any]] {
            var r = NPPCG64(seed: UInt64(p["seed"] as! Int))
            var a = Array((p["seq"] as! String).utf8)
            r.shuffle(&a)
            XCTAssertEqual(String(decoding: a, as: UTF8.self), p["expect"] as! String, "perm seed \(p["seed"]!)")
        }
        var badPolya = 0
        for p in misc["polya"] as! [[String: Any]] {
            if !same(jsonObject(Rte.polyaStatus(p["seq"] as! String)), p["expect"]!) { badPolya += 1; print("POLYA \(p)") }
        }
        XCTAssertEqual(badPolya, 0)
        for p in misc["kmers"] as! [[String: Any]] {
            let got = Rte.kmerCodes(Align.encode(p["seq"] as! String)).map(Int.init)
            XCTAssertEqual(got, p["expect"] as! [Int])
        }
        guard let lib = sharedLibrary else { throw XCTSkip("rte_library absent") }
        let L = misc["library"] as! [String: Any]
        let ents = L["entries"] as! [[String: Any]]
        XCTAssertEqual(lib.entries.count, ents.count)
        var badEnt = 0
        for (e, x) in zip(lib.entries, ents) {
            let ok = e.library == x["library"] as! String && e.name == x["name"] as! String
                && e.subfamily == x["subfamily"] as! String && e.family == x["family"] as! String
                && e.active == x["active"] as! Bool && e.ref.count == x["len"] as! Int
                && same(e.info, x["info"]!)
            if !ok { badEnt += 1; if badEnt < 4 { print("ENTRY \(e.name) \(x)") } }
        }
        XCTAssertEqual(badEnt, 0)
        XCTAssertTrue(same(jsonObject(lib.landmarks), L["landmarks"]!))
        for p in L["kmer_counts"] as! [[String: Any]] {
            let got = lib.kmerCounts(Align.encode(Align.upper(Array((p["seq"] as! String).utf8)))).map(Int.init)
            XCTAssertEqual(got, p["expect"] as! [Int])
        }
    }

    /// The gold LOCUS JSON fields that are outputs of align/rte: clips[].rte, window.hits, clips[].fit
    /// (glocal display), discordant_pairs/clip_mates[].mate_rte and window_hits.
    func testGoldLocusParity() throws {
        guard FileManager.default.fileExists(atPath: goldDir.path) else { throw XCTSkip("gold absent") }
        guard let lib = sharedLibrary else { throw XCTSkip("rte_library absent") }
        let windows = try loadJSON("windows.json") as! [String: String]
        let files = FileManager.default.enumerator(at: goldDir, includingPropertiesForKeys: nil)!
            .compactMap { $0 as? URL }.filter { $0.path.contains("/locus/") && $0.pathExtension == "json" }
        let lock = NSLock()
        var n = [String: Int](), bad = [String: Int]()
        func count(_ k: String, _ ok: Bool) {
            lock.lock(); n[k, default: 0] += 1; if !ok { bad[k, default: 0] += 1 }; lock.unlock()
        }
        DispatchQueue.concurrentPerform(iterations: files.count) { fi in
            let d = try! JSONSerialization.jsonObject(with: Data(contentsOf: files[fi])) as! [String: Any]
            let clips = d["clips"] as! [[String: Any]]
            for c in clips {
                guard let seq = c["seq"] as? String, !seq.isEmpty else { continue }
                count("clip.rte", same(jsonObject(lib.bestFit(seq, top: 5)), c["rte"]!))
            }
            for c in clips {
                guard let w = c["window"] as? [String: Any] else { continue }
                let ws = w["start"] as! Int
                let wseq = windows["\(w["contig"]!):\(ws)-\(w["end"]!)"]!
                let side = c["side"] as! String
                var expectRows: [Any] = []
                var gotRows: [Any] = []
                // clip rows (mate rows are appended later by locus.py and checked via mate.window_hits)
                expectRows = (w["hits"] as! [[String: Any]]).filter { ($0["query"] as? String)?.hasSuffix(" clip") == true }
                for q in clips {
                    guard let qs = q["seq"] as? String, !qs.isEmpty else { continue }
                    let qside = q["side"] as! String
                    let hits = Align.mapToWindow(qs, wseq, offset: ws)
                    for h in hits {
                        gotRows.append(["query": "\(qside) clip", "side": qside, "sample": NSNull(), "frag": NSNull(),
                                        "start": h.start, "end": h.end, "strand": h.strand.rawValue,
                                        "identity": h.identity, "score": h.score, "q_start": h.qStart, "q_end": h.qEnd,
                                        "qlen": h.qlen, "second_best_score": h.secondBestScore.map { $0 as Any } ?? NSNull()])
                    }
                    if qside == side && !hits.isEmpty, let fit = c["fit"] as? [String: Any] {
                        // locus._glocal_fit on the chosen hit
                        let gh = c["genome_hit"] as! [String: Any]
                        let ov = hits.filter { $0.start < gh["end"] as! Int && (gh["start"] as! Int) < $0.end }
                        let h = ov.first ?? hits[0]
                        let pad = qs.utf8.count + 20
                        let wb = Array(wseq.utf8)
                        let a0 = max(0, h.start - ws - pad), a1 = min(wb.count, h.end - ws + pad)
                        let g = Align.swAlign(Array(qs.utf8), Array(wb[a0..<a1]), mode: .glocal, strand: h.strand)!
                        let ok = g.qAln == fit["q"] as! String && g.match == fit["m"] as! String && g.rAln == fit["r"] as! String
                            && ws + a0 + g.rStart == fit["r_start"] as! Int && ws + a0 + g.rEnd == fit["r_end"] as! Int
                            && g.identity == fit["identity"] as! Double && g.cigar == fit["cigar"] as! String
                            && g.score == fit["glocal_score"] as! Int && g.qStart == fit["q_start"] as! Int
                            && g.qEnd == fit["q_end"] as! Int && h.score == fit["score"] as! Int
                        count("clip.fit", ok)
                    }
                }
                // locus.py iterates clips_seq (dict order may put L before R): compare per query, in order
                func byQuery(_ rows: [Any]) -> [String: [Any]] {
                    Dictionary(grouping: rows, by: { (($0 as! [String: Any])["query"] as! String) })
                }
                count("window.hits", same(byQuery(gotRows) as NSDictionary, byQuery(expectRows) as NSDictionary))
            }
            let pairs = (d["discordant_pairs"] as? [[String: Any]] ?? []) + (d["clip_mates"] as? [[String: Any]] ?? [])
            for p in pairs {
                let mseq = p["mate_seq"] as! String
                let f = lib.bestFit(mseq, top: 1, fast: true)
                var small: Any = NSNull()
                if let f {
                    small = ["library": f.library, "name": f.name, "subfamily": f.subfamily.map { $0 as Any } ?? NSNull(),
                             "family": f.family, "strand": f.strand.rawValue, "identity": f.identity, "qcov": f.qcov,
                             "ref_start": f.refStart, "ref_end": f.refEnd, "ref_len": f.refLen] as [String: Any]
                }
                count("mate_rte", same(small, p["mate_rte"]!))
                for wh in p["window_hits"] as! [[String: Any]] {
                    let side = wh["clip_side"] as! String
                    guard let c = clips.first(where: { $0["side"] as? String == side }), let w = c["window"] as? [String: Any] else {
                        count("mate.window_hits", false); continue
                    }
                    let ws = w["start"] as! Int
                    let wseq = windows["\(w["contig"]!):\(ws)-\(w["end"]!)"]!
                    let h = Align.mapToWindow(mseq, wseq, offset: ws, maxHits: 1).first
                    let ok = h != nil && h!.start == wh["start"] as! Int && h!.end == wh["end"] as! Int
                        && h!.strand.rawValue == wh["strand"] as! String && h!.identity == wh["identity"] as! Double
                        && h!.score == wh["score"] as! Int && h!.qStart == wh["q_start"] as! Int
                        && h!.qEnd == wh["q_end"] as! Int && h!.qlen == wh["qlen"] as! Int
                    count("mate.window_hits", ok)
                }
            }
            for c in clips {
                guard let pf = c["rte_partner"] as? [String: Any] else { continue }
                let f = lib.fitTo(library: pf["library"] as! String, name: pf["name"] as! String, seq: c["seq"] as! String)
                var exp = pf
                for k in ["partner_side", "partner_strand", "strand_consistent"] { exp[k] = nil }
                count("clip.rte_partner", same(jsonObject(f), exp))
            }
        }
        for k in n.keys.sorted() { print("gold \(k): \(n[k]!) cases, \(bad[k] ?? 0) mismatches") }
        XCTAssertTrue(bad.isEmpty, "\(bad)")
    }
}

final class PTAlignBenchmarks: XCTestCase {
    /// Timing of the spec targets (meaningful in release: swift test -c release -Xswiftc -enable-testing).
    func testSpeed() throws {
        var g = SystemRandomNumberGenerator()
        func rs(_ n: Int) -> String { String((0..<n).map { _ in "ACGT".randomElement(using: &g)! }) }
        let w = rs(20_000)
        let q = String(w.dropFirst(9000).prefix(150))
        _ = Align.mapToWindow(q, w)
        let t0 = Date()
        let reps = 20
        for _ in 0..<reps { _ = Align.mapToWindow(rs(150), w) }
        let mapMs = Date().timeIntervalSince(t0) * 1000 / Double(reps)
        let hits = Align.mapToWindow(q, w)
        XCTAssertEqual(hits.first?.start, 9000)

        guard let lib = sharedLibrary else { throw XCTSkip("rte_library absent") }
        let i = lib.entries.firstIndex { $0.library == "l1_intact" }!
        let l1 = String(decoding: lib.entries[i].ref.seq[5000..<5200], as: UTF8.self)
        let alu = String(decoding: lib.entries.first { $0.library == "alu_y_intact" }!.ref.seq.prefix(200), as: UTF8.self)
        let rnd = rs(200)
        var times: [String] = []
        for (name, s) in [("L1 200bp", l1), ("Alu 200bp", alu), ("random 200bp", rnd)] {
            let t = Date()
            _ = lib.bestFit(s)
            let full = Date().timeIntervalSince(t) * 1000
            let t2 = Date()
            _ = lib.bestFit(s, top: 1, fast: true)
            let fast = Date().timeIntervalSince(t2) * 1000
            times.append(String(format: "%@ %.1f ms (fast %.1f ms)", name, full, fast))
        }
        let t3 = Date()
        let consI = lib.entries.firstIndex { $0.library == "consensus" && $0.name == "L1HS" }!
        _ = lib.fitTo(library: "consensus", name: "L1HS", seq: String(decoding: lib.entries[consI].ref.seq[100..<140], as: UTF8.self))
        let fitMs = Date().timeIntervalSince(t3) * 1000
        let t4 = Date()
        let fp0 = physFootprint()
        let lib2 = try RteLibrary(libDir: libDir)
        let loadMs = Date().timeIntervalSince(t4) * 1000
        print("BENCH RteLibrary phys_footprint delta after load: \((physFootprint() - fp0) / 1024) KiB (\(lib2.entries.count) entries)")
        print(String(format: "BENCH mapToWindow(150bp, 20kb): %.2f ms/call", mapMs))
        print("BENCH bestFit: " + times.joined(separator: "; "))
        print(String(format: "BENCH fitTo(40bp vs L1HS, 200 shuffles): %.1f ms; RteLibrary load %.0f ms; resident ~%d KiB; workspace %d KiB",
                     fitMs, loadMs, lib.residentBytes / 1024, Workspace.current.residentBytes / 1024))
    }
}

/// Process physical footprint (what Activity Monitor shows as Memory).
func physFootprint() -> Int {
    var info = task_vm_info_data_t()
    var count = mach_msg_type_number_t(MemoryLayout<task_vm_info_data_t>.size / MemoryLayout<integer_t>.size)
    let kr = withUnsafeMutablePointer(to: &info) {
        $0.withMemoryRebound(to: integer_t.self, capacity: Int(count)) { task_info(mach_task_self_, task_flavor_t(TASK_VM_INFO), $0, &count) }
    }
    return kr == KERN_SUCCESS ? Int(info.phys_footprint) : 0
}
