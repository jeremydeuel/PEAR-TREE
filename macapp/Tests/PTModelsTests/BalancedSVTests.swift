import XCTest
@testable import PTModels

final class BalancedSVTests: XCTestCase {
    private func locus(_ id: String, _ carriers: [String], _ conclusion: String?, re: String? = nil) -> BalancedSVLocus {
        let p = try! LocusID.parse(id)
        return BalancedSVLocus(id: id, contig: p.contig, start: p.start, end: p.end, carriers: carriers,
                               conclusion: conclusion, reConclusion: re)
    }
    private let tail = "(left + right clip = partner reference across ONE breakpoint; 8 bp lost at partner)"

    func testParse() {
        let b = BalancedBreakpoint.parse("SV_INVERSION: balanced inversion breakpoint -> chr4:36494739(-), 6 kb "
            + "(left + right clip = partner reference across ONE breakpoint; 8 bp lost at partner; 6 bp lost at site)")!
        XCTAssertEqual(b.partnerContig, "chr4"); XCTAssertEqual(b.partnerPos, 36494739); XCTAssertEqual(b.partnerStrand, "-")
        XCTAssertFalse(b.hs1); XCTAssertEqual(b.notes, ["8 bp lost at partner", "6 bp lost at site"])
        let t = BalancedBreakpoint.parse("SV_TRANSLOCATION: balanced translocation t(5;20) -> hs1 chr20:13374015(+) \(tail)")!
        XCTAssertTrue(t.hs1); XCTAssertEqual(t.partnerContig, "chr20"); XCTAssertEqual(t.partnerStrand, "+")
        XCTAssertNil(BalancedBreakpoint.parse("SV_INVERSION: 6 bp micro-inversion (GTGGCT -> AGCCAC; clips = reference across the breakpoint)"))
        XCTAssertNil(BalancedBreakpoint.parse("inversion junction -> chr6:117985360 (14.8 Mb)"))
        XCTAssertNil(BalancedBreakpoint.parse(nil))
    }

    /// PD43974: the two ends of a 6 kb inversion in one colony.
    func testPD43974Inversion() {
        let loci = [
            locus("chr4:36494746-36494740", ["PD43974am2"], "SV_INVERSION: balanced inversion breakpoint -> chr4:36488853(-), 6 kb \(tail)",
                  re: "SV_INVERSION: balanced inversion breakpoint -> hs1 chr4:36457837(-), 6 kb \(tail)"),
            locus("chr1:1000-1001", ["PD43974am2"], "L1HS"),
            locus("chr4:36488853-36488854", ["PD43974am2"], "SV_INVERSION: balanced inversion breakpoint -> chr4:36494739(-), 6 kb \(tail)",
                  re: "SV_INVERSION: balanced inversion breakpoint -> hs1 chr4:36463723(-), 6 kb \(tail)"),
        ]
        let ps = BalancedSV.pairs(loci)
        XCTAssertEqual(ps.count, 1)
        let p = ps[0]
        XCTAssertEqual(p.kind, .inversion); XCTAssertEqual(p.a.id, "chr4:36488853-36488854"); XCTAssertEqual(p.b.id, "chr4:36494746-36494740")
        XCTAssertEqual(p.span, 5886); XCTAssertEqual(p.sharedCarriers, ["PD43974am2"]); XCTAssertFalse(p.a.breakpoint.hs1)
        XCTAssertEqual(p.partner(of: p.a.id)?.id, p.b.id)
        let s = SVStructure(p)
        XCTAssertEqual(s.derived[0].pieces, [.init(0), .init(1, reversed: true), .init(2)])
        XCTAssertEqual(BalancedSV.grouped(loci.map(\.id), pairs: ps),
                       ["chr4:36494746-36494740", "chr4:36488853-36488854", "chr1:1000-1001"])
        XCTAssertEqual(BalancedSV.grouped(["chr1:1000-1001", "chr4:36488853-36488854"], pairs: ps),
                       ["chr1:1000-1001", "chr4:36488853-36488854"])
    }

    func testDifferentTipsDoNotPair() {
        let loci = [
            locus("chr4:36494746-36494740", ["x"], "SV_INVERSION: balanced inversion breakpoint -> chr4:36488853(-), 6 kb \(tail)"),
            locus("chr4:36488853-36488854", ["y"], "SV_INVERSION: balanced inversion breakpoint -> chr4:36494739(-), 6 kb \(tail)"),
        ]
        XCTAssertTrue(BalancedSV.pairs(loci).isEmpty)
    }

    /// A clade: one colony dropped out at one breakpoint (10 of 11 shared).
    func testCladeWithDropout() {
        let c = (0..<11).map { "c\($0)" }
        let loci = [
            locus("22:23290307-23290313", c, nil, re: "SV_TRANSLOCATION: balanced translocation t(9;22) -> 9:133589270(+) \(tail)"),
            locus("9:133589268-133589260", Array(c.dropLast()), nil, re: "SV_TRANSLOCATION: balanced translocation t(9;22) -> 22:23290310(+) \(tail)"),
        ]
        let ps = BalancedSV.pairs(loci)
        XCTAssertEqual(ps.count, 1)
        XCTAssertEqual(ps[0].kind, .translocation); XCTAssertEqual(ps[0].a.contig, "9"); XCTAssertEqual(ps[0].onlyB, ["c10"])
        XCTAssertEqual(SVStructure(ps[0]).derived.map(\.pieces), [[.init(0), .init(3)], [.init(2), .init(1)]])
    }

    /// GRCh38 documents: the re-classification names the partner in hs1 coordinates (PD51632, 73.9 Mb inversion).
    func testHs1PartnersSameContig() {
        let loci = [
            locus("chr13:94449731-94449724", ["a"], "L1PA16", re: "SV_INVERSION: balanced inversion breakpoint -> hs1 chr13:19748231(-), 73.9 Mb \(tail)"),
            locus("chr13:20555064-20555069", ["a"], "inversion junction -> chr13:94449830 (73.9 Mb)",
                  re: "SV_INVERSION: balanced inversion breakpoint -> hs1 chr13:93653270(-), 73.9 Mb \(tail)"),
            // same colony, same contig, unrelated inversion
            locus("chr13:47600626-47600624", ["a"], "MIR", re: "SV_INVERSION: balanced inversion breakpoint -> hs1 chr13:46820715(-), 1 kb \(tail)"),
        ]
        let ps = BalancedSV.pairs(loci)
        XCTAssertEqual(ps.map(\.id), ["chr13:20555064-20555069|chr13:94449731-94449724"])
    }

    func testHs1TranslocationByContigAndAmbiguity() {
        var loci = [
            locus("chr5:40029918-40029916", ["a"], "L1MD", re: "SV_TRANSLOCATION: balanced translocation t(5;20) -> hs1 chr20:13374015(+) \(tail)"),
            locus("chr20:13330648-13330645", ["a"], nil, re: "SV_TRANSLOCATION: balanced translocation t(5;20) -> hs1 chr5:40280169(+) \(tail)"),
        ]
        XCTAssertEqual(BalancedSV.pairs(loci).map(\.name), ["t(5;20)"])
        loci.append(locus("chr20:50000000-50000001", ["a"], nil, re: "SV_TRANSLOCATION: balanced translocation t(5;20) -> hs1 chr5:90000000(+) \(tail)"))
        XCTAssertTrue(BalancedSV.pairs(loci).isEmpty, "two candidates on chr20, hs1 coordinates cannot tell them apart")
    }

    /// A partner in discovery coordinates that points elsewhere is not a pair, whatever the other one says.
    func testDirectMissVetoes() {
        let loci = [
            locus("4:1000-1001", ["a"], "SV_INVERSION: balanced inversion breakpoint -> 4:900000(-), 899 kb \(tail)"),
            locus("4:500000-500001", ["a"], "SV_INVERSION: balanced inversion breakpoint -> 4:1001(-), 499 kb \(tail)"),
        ]
        XCTAssertTrue(BalancedSV.pairs(loci).isEmpty)
    }

    func testInvertedTranslocationStructure() {
        let loci = [
            locus("4:61675130-61675132", ["a"], nil, re: "SV_TRANSLOCATION: balanced translocation t(4;18) -> 18:3832808(-) \(tail)"),
            locus("18:3832808-3832810", ["a"], nil, re: "SV_TRANSLOCATION: balanced translocation t(4;18) -> 4:61675130(-) \(tail)"),
        ]
        let p = BalancedSV.pairs(loci)[0]
        XCTAssertEqual(SVStructure(p).derived.map(\.pieces),
                       [[.init(0), .init(2, reversed: true)], [.init(3, reversed: true), .init(1)]])
    }
}
