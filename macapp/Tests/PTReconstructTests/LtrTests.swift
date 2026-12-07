// The retroviral LTR overlay (Sources/PTReconstruct/Ltr.swift): a synthetic insertion of each
// ltr_models.fa model is reconstructed, segmented and named, while an AluY insertion keeps its
// element call and gets no LTR annotation.
import XCTest
import Foundation
import PTBase
import PTModels
import PTAlign
@testable import PTReconstruct

/// A synthetic chromosome: 3 kb of flank, the insert at `site`, deterministic bases.
private struct SynthContext: ReconstructionContext {
    let chrom: [UInt8]
    func fetch(contig: String, start: Int, end: Int) -> String {
        let a = max(0, start), b = min(chrom.count, end)
        return b <= a ? "" : String(decoding: chrom[a..<b], as: UTF8.self)
    }
}

/// xorshift so the flanks are fixed but not repetitive (a repetitive flank closes contigs wrongly).
private struct RNG {
    var s: UInt64 = 0x2545F4914F6CDD1D
    mutating func next() -> UInt64 { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return s }
    mutating func bases(_ n: Int) -> [UInt8] {
        let acgt: [UInt8] = [65, 67, 71, 84]
        return (0..<n).map { _ in acgt[Int(next() % 4)] }
    }
}

final class PTReconstructLtrTests: XCTestCase {
    static let models: [String: String] = {
        let url = libDir.appendingPathComponent("ltr_models.fa")
        guard let fa = try? RteLibrary.readFasta(url) else { return [:] }
        var m: [String: String] = [:]
        for (n, _, s) in fa { m[n] = s.uppercased() }
        return m
    }()

    func library() throws -> RteLibrary { try RteLibrary(libDir: libDir) }

    /// Builds one locus whose insert is `insert` with a 6 bp TSD, plus reads tiling the allele.
    private func synth(_ insert: String, tsd: Int = 6, readLen: Int = 151, step: Int = 25)
        -> (LocusDetail, ReconstructionRawInput, SynthContext) {
        var rng = RNG()
        let up = rng.bases(3000), down = rng.bases(3000)
        let ins = Array(insert.utf8)
        let site = up.count                                   // insert goes between up and down
        let chrom = up + down                                  // the REFERENCE has no insert
        // the allele: up | insert | TSD (last tsd bp of up, duplicated) | down
        let allele = up + ins + Array(up.suffix(tsd)) + down
        var reads: [ReconstructionRead] = []
        let lo = max(0, up.count - 250), hi = min(allele.count - readLen, up.count + ins.count + 250)
        var i = lo
        while i <= hi {
            reads.append(ReconstructionRead(side: i < up.count ? "R" : "L", role: "CLIP", sample: "S1",
                                            frag: "f\(i)", r12: .number(Double(i % 2 + 1)),
                                            seq: String(decoding: allele[i..<(i + readLen)], as: UTF8.self)))
            i += step
        }
        // clips: the insert as seen from each junction (hs1-site-forward, upper case)
        let clips = [Clip(side: "R", discoverySide: "R", label: "R", seq: insert, source: "combined"),
                     Clip(side: "L", discoverySide: "L", label: "L", seq: insert, source: "combined")]
        let disc = Discovery(assembly: "hs1", contig: "chrS", start: site, end: site + tsd, gap: tsd,
                            kind: "TSD", oneSidedToken: nil, tokenOn: nil)
        let detail = LocusDetail(id: "chrS:\(site)-\(site + tsd)", patient: "SYN", discovery: disc,
                                 lift: Lift(ok: true, contig: "chrS", start: site, end: site + tsd,
                                            strand: "+", note: ""),
                                 annotation: [:], annotated: false,
                                 genotype: Genotype(nCarriers: 1, jointBest: nil, carriers: ["S1"], nColonies: 1,
                                                    joint: nil, pCarrier: nil),
                                 view400: nil, view40k: nil, clips: clips, discordantPairs: [], clipMates: [],
                                 genomeMap: nil, matesTotal: MatesTotal(discordantPairs: 0, clipMates: 0),
                                 readsSummary: [:])
        return (detail, ReconstructionRawInput(reads: reads, gap: tsd, kind: "TSD"), SynthContext(chrom: chrom))
    }

    private func run(_ insert: String, ltrOverlay: Bool = true) throws -> Reconstruction {
        let (detail, raw, ctx) = synth(insert)
        let lib = try library()
        let job = Reconstructor.prepare(detail: detail, raw: raw, library: lib, context: ctx, parallel: false,
                                        ltrOverlay: ltrOverlay)
        return Reconstructor.finish(job, placements: job.genomeQueries.map { _ in nil })
    }

    func testLibraryCarriesTheLtrModels() throws {
        let lib = try library()
        let names = lib.ltrModels.map(\.name)
        XCTAssertTrue(names.contains("LTR_LENTI_SIN"), "ltr_models.fa must carry the vector LTR; got \(names)")
        XCTAssertTrue(names.contains("LTR5_HS"), "ltr_models.fa must carry the HERV-K (HML-2) LTR; got \(names)")
        XCTAssertEqual(lib.ltrModels.first { $0.name == "LTR_LENTI_SIN" }?.family, "lentivirus")
        XCTAssertEqual(lib.ltrModels.first { $0.name == "LTR5_HS" }?.family, "HERVK")
        // the models stay out of the RTE element library (they must not compete for an L1/Alu/SVA call)
        XCTAssertFalse(lib.entries.contains { $0.name.uppercased().hasPrefix("LTR") })
        XCTAssertFalse(consensusEntries(lib).contains { $0.name.uppercased().hasPrefix("LTR") })
    }

    /// The vector LTR model is the one the annotate_v2 / PTRules HIV-1 probes come from.
    func testVectorModelMatchesTheRuleProbes() throws {
        let m = try XCTUnwrap(Self.models["LTR_LENTI_SIN"])
        XCTAssertEqual(m.count, 234)
        XCTAssertTrue(m.hasPrefix("TGGAAGGGCTAATTCACTCCCAA"))                                  // U3 terminus
        XCTAssertTrue(m.hasSuffix("TGTGACTCTGGTAACTAGAGATCCCTCAGACCCTTTTAGTCAGTGTGGAAAATCTCTAGCA"))  // U5
        XCTAssertTrue(m.contains("GGTCTCTCTGGTTAGACCAGAT"))                                    // R
    }

    /// A lentiviral-vector insertion: the insert is segmented as the vector LTR, not left unmatched.
    func testVectorLtrInsertion() throws {
        let m = try XCTUnwrap(Self.models["LTR_LENTI_SIN"])
        let r = try run(m)
        let ltr = try XCTUnwrap(r.ltr, "no LTR model over a pure vector-LTR insert")
        XCTAssertEqual(ltr.name, "LTR_LENTI_SIN")
        XCTAssertEqual(ltr.family, "lentivirus")
        XCTAssertEqual(ltr.label, "lentiviral vector LTR (self-inactivating)")
        XCTAssertGreaterThan(ltr.identity, 0.98)
        XCTAssertGreaterThan(ltr.aligned, 200)
        XCTAssertNil(r.element, "a provirus must not be called a TPRT element")
        let segs = (r.segments ?? []).filter { $0.type == "ltr" }
        XCTAssertFalse(segs.isEmpty)
        XCTAssertEqual(segs.first?.element, "LTR_LENTI_SIN")
        // and the insert is no longer reported as unexplained
        let unmatched = (r.segments ?? []).filter { $0.type == "unmatched" }.reduce(0) { $0 + $1.end - $1.start }
        XCTAssertLessThan(unmatched, 30, "insert still unmatched: \(unmatched) bp")
        XCTAssertTrue((r.events ?? []).contains { $0.type == "ltr" && $0.text.contains("lentiviral vector LTR") })
    }

    /// A HERV-K (HML-2) LTR insertion: same path, a different model, told apart by sequence alone.
    func testHervkLtrInsertion() throws {
        let m = try XCTUnwrap(Self.models["LTR5_HS"])
        let r = try run(m)
        let ltr = try XCTUnwrap(r.ltr, "no LTR model over an LTR5_Hs insert")
        XCTAssertEqual(ltr.family, "HERVK")
        XCTAssertEqual(ltr.label, "HERV-K (HML-2) LTR")
        XCTAssertTrue(ltr.name.hasPrefix("LTR5"), ltr.name)
        XCTAssertGreaterThan(ltr.aligned, 600)
        XCTAssertNil(r.element)
    }

    /// The two LTRs are not confusable: neither model explains the other above the overlay's floor.
    func testVectorAndHervkDoNotCrossMatch() throws {
        let lenti = try XCTUnwrap(Self.models["LTR_LENTI_SIN"])
        let hervk = try XCTUnwrap(Self.models["LTR5_HS"])
        let lib = try library()
        let entries = ltrEntries(lib)
        func aligned(_ seq: String, _ name: String) -> Int {
            let e = entries.first { $0.name == name }!
            return chain(Array(seq.utf8), e.cons).filter { $0.identity >= LTR_MIN_ID }
                .reduce(0) { $0 + $1.qEnd - $1.qStart }
        }
        XCTAssertLessThan(aligned(lenti, "LTR5_HS"), LTR_MIN_BP)
        XCTAssertLessThan(aligned(hervk, "LTR_LENTI_SIN"), LTR_MIN_BP)
        XCTAssertEqual(try run(lenti).ltr?.name, "LTR_LENTI_SIN")
        XCTAssertTrue(try XCTUnwrap(run(hervk).ltr?.name).hasPrefix("LTR5"))
    }

    /// An ordinary AluY insertion is unaffected: it keeps its element call and gets no LTR segments.
    /// (SVA's 3' SINE-R is HERV-K-LTR-derived, so this is the regression that matters.)
    func testElementInsertionsAreUnaffected() throws {
        let lib = try library()
        for name in ["ALU_YB8", "SVA_F"] {
            let cons = consensusEntries(lib).first { $0.name == name }!
            let seq = String(decoding: cons.ref.seq, as: UTF8.self) + String(repeating: "A", count: 30)
            let r = try run(seq)
            XCTAssertEqual(r.element?.name, name, "\(name): element call changed")
            XCTAssertNil(r.ltr, "\(name): unexpected LTR overlay \(r.ltr?.name ?? "")")
            XCTAssertTrue((r.segments ?? []).allSatisfy { $0.type != "ltr" }, name)
            // and the overlay changes nothing else about the reconstruction
            let off = try run(seq, ltrOverlay: false)
            XCTAssertEqual(try PTJSON.encode(r), try PTJSON.encode(off), "\(name): overlay altered the result")
        }
    }
}
