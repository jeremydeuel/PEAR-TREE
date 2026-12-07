// PTRules — builder-side helpers (not covered by the gold replay).
import XCTest
@testable import PTRules

final class HelperTests: XCTestCase {
    func testDfamQueryPadding() {
        let clip = String(repeating: "ACGT", count: 10)                      // 40 bp, complex
        XCTAssertEqual(DfamHit.dfamQuery(clip), clip + String(repeating: "N", count: 10))
        XCTAssertEqual(DfamHit.dfamQuery(String(repeating: "A", count: 40)), String(repeating: "A", count: 40))
        XCTAssertEqual(DfamHit.dfamQuery("ACGT"), "ACGT")
    }

    func testSmithWatermanConversion() {
        let h = DfamHit.fromSmithWaterman(model: "AluY", reverse: true, consensusStart: 250, consensusEnd: 299,
                                          consensusLength: 312, clipStart: 1, clipEnd: 50, matches: 50,
                                          mismatches: 0, gapOpens: 0, gapExtensions: 0)
        XCTAssertEqual(h.strand, "-")
        XCTAssertEqual(h.aliStart, 50)        // dfamscan convention for '-' hits
        XCTAssertEqual(h.aliEnd, 1)
        XCTAssertEqual(h.bits, 84.1, accuracy: 0.05)
        XCTAssertEqual(h.approximate, true)
        XCTAssertEqual(h.source, .app)
    }

    func testRmskPipelineWindow() {
        func rec(_ s: Int, _ e: Int, _ n: String) -> RmskSelect.Record {
            .init(start: s, end: e, hit: RmskHit(repName: n, classColumn: "SINE/Alu", strand: "+", source: .app))
        }
        let recs = [rec(100, 50_000, "long-before-bound"), rec(9_000, 9_400, "before"), rec(9_450, 10_050, "spans"),
                    rec(10_050, 10_300, "near"), rec(10_100, 10_400, "too-far")]
        // pos 10000: the scan starts at the last record starting before 9500 ("spans"); earlier
        // records are never visited, even one that spans the position ("long-before-bound")
        XCTAssertEqual(RmskSelect.pipelineWindow(recs, pos: 10_000).map(\.repName), ["spans", "near"])
        XCTAssertTrue(RmskSelect.pipelineKeeps(RmskHit(repName: "L1HS", classColumn: "LINE/L1", strand: "C", source: .app)))
        XCTAssertFalse(RmskSelect.pipelineKeeps(RmskHit(repName: "(AC)n", classColumn: "Simple_repeat", strand: "+", source: .app)))
        XCTAssertEqual(RmskHit(repName: "(AC)n", classColumn: "Simple_repeat", strand: "+", source: .app).description,
                       "(AC)n|None|['Simple_repeat']|+")
    }

    /// Rule A (pipeline fe5414e): LIKELY_TPRT promotes a fallback class to ALU / LINE1, not to SVA.
    func testSvaPromotionNeedsFullTprt() {
        func rec(_ element: String, _ call: String, tags: String = "") -> RteRecordEvidence {
            RteRecordEvidence(element: element, structure: "FULL_LENGTH", tagsColumn: tags,
                              tprtCall: call, detailColumn: "consensus=X;strand=+")
        }
        for legacy in ["unknown", "templated_insertion"] {   // artefact: testOnlyTprtOverridesArtefact
            XCTAssertEqual(RteLocusClass.locusClass(legacy, record: rec("SVA", "TPRT"), sources: [:], flankHit: nil).0, "SVA")
            let likely = RteLocusClass.locusClass(legacy, record: rec("SVA", "LIKELY_TPRT"), sources: [:], flankHit: nil)
            XCTAssertEqual(likely.0, legacy)
            XCTAssertEqual(likely.1, "")
            XCTAssertEqual(RteLocusClass.locusClass(legacy, record: rec("ALU", "LIKELY_TPRT"), sources: [:], flankHit: nil).0, "ALU")
            XCTAssertEqual(RteLocusClass.locusClass(legacy, record: rec("L1", "LIKELY_TPRT"), sources: [:], flankHit: nil).0, "LINE1")
            // orphan 3' transduction: the source's class decides the threshold
            XCTAssertEqual(RteLocusClass.locusClass(legacy, record: rec("ORPHAN_TD", "LIKELY_TPRT", tags: "TD3P,TD3P_SOURCE=SVA_x"),
                                                    sources: [:], flankHit: nil).0, legacy)
            XCTAssertEqual(RteLocusClass.locusClass(legacy, record: rec("ORPHAN_TD", "TPRT", tags: "TD3P,TD3P_SOURCE=SVA_x"),
                                                    sources: [:], flankHit: nil).0, "SVA")
            XCTAssertEqual(RteLocusClass.locusClass(legacy, record: rec("ORPHAN_TD", "LIKELY_TPRT", tags: "TD3P,TD3P_SOURCE=L1_x"),
                                                    sources: [:], flankHit: nil).0, "LINE1")
        }
        XCTAssertEqual(RteLocusClass.locusClass("SVA", record: rec("SVA", "LIKELY_TPRT"), sources: [:], flankHit: nil).0, "SVA")
    }

    /// tools/rte/locus_class.py rule 2 (rte-lowcomplexity 8dae610): annotate's `artefact` stays unless TPRT.
    func testOnlyTprtOverridesArtefact() {
        func rec(_ element: String, _ call: String) -> RteRecordEvidence {
            RteRecordEvidence(element: element, structure: "FULL_LENGTH", tagsColumn: "",
                              tprtCall: call, detailColumn: "consensus=X;strand=+")
        }
        for element in ["SVA", "ALU", "L1"] {
            let (cls, note) = RteLocusClass.locusClass("artefact", record: rec(element, "LIKELY_TPRT"), sources: [:], flankHit: nil)
            XCTAssertEqual(cls, "artefact")
            XCTAssertFalse(note.isEmpty)
        }
        XCTAssertEqual(RteLocusClass.locusClass("artefact", record: nil, sources: [:], flankHit: nil).0, "artefact")
        XCTAssertEqual(RteLocusClass.locusClass("artefact", record: rec("SVA", "TPRT"), sources: [:], flankHit: nil).0, "SVA")
        XCTAssertEqual(RteLocusClass.locusClass("artefact", record: rec("L1", "TPRT"), sources: [:], flankHit: nil).0, "LINE1")
    }

    func testRteRecordFromColumns() {
        let r = RteRecordEvidence(element: "L1", structure: "INVERTED_5P", tagsColumn: "TSD,POLYA",
                                  tprtCall: "TPRT", detailColumn: "inv=5155-5499;consensus=L1HS;strand=+")
        XCTAssertEqual(r.consensus, "L1HS")
        XCTAssertEqual(r.tags, ["TSD", "POLYA"])
        XCTAssertEqual(RteLocusClass.describe(r, [:]), "L1HS, 5'-inverted (twin priming), inv 5155-5499")
        let (cls, note) = RteLocusClass.locusClass("unknown", record: r, sources: [:], flankHit: nil)
        XCTAssertEqual(cls, "LINE1")
        XCTAssertEqual(note, "L1HS, 5'-inverted (twin priming), inv 5155-5499")
        var ev = RuleEvidence(title: "chr1:1000-1010", leftSeq: "acgtacgtGATTACA", rightSeq: "GATTACAacgt")
        ev.rte = RteEvidence(record: r, sources: [], templatedFlankHits: [])
        let c = classify(ev)
        XCTAssertEqual(c.elementClass, "artefact")
        XCTAssertEqual(c.cls, "LINE1")
        XCTAssertEqual(c.conclusion, "artefact; RTE: L1HS, 5'-inverted (twin priming), inv 5155-5499")
        XCTAssertEqual(c.rulesVersion, rulesVersion)
    }

    func testClassifyDemotesFlankLeakForAppFits() {
        // the 30 bp left flank reappears in the right clip under an app-side Dfam fit: demoted
        let flank = "TTGCACCGATAGCATGGACAGCTTAGGCAT"
        var ev = RuleEvidence(title: "chr9:100-103", leftSeq: "acgtacgt" + flank,
                              rightSeq: "AAAACCCCGGGGTTTTACGTAC" + ("GGTTCAAGTCCATCGATCCA" + flank).lowercased())
        ev.rightDfams = [DfamHit(model: "L1MC4_3end", bits: 40, hmmStart: 1, hmmEnd: 100, strand: "+",
                                 aliStart: 21, aliEnd: 50, modelLength: 1400, source: .app, approximate: true)]
        let c = classify(ev)
        XCTAssertEqual(c.demotedDfams, ["right L1MC4_3end + (1-100|1400)"])
        ev.flankLeakDemoted = true            // pipeline hits are taken as already demoted
        XCTAssertTrue(classify(ev).demotedDfams.isEmpty)
    }

    func testEvidenceDecodesWithDefaults() throws {
        let json = #"{"title":"chr1:5-9","leftSeq":"aaaaaaaaaaaaaaaaACGT","rightSeq":"ACGT"}"#
        let ev = try JSONDecoder().decode(RuleEvidence.self, from: Data(json.utf8))
        XCTAssertEqual(classify(ev).hasLeftPolyA, true)
        let cfg = try JSONDecoder().decode(RuleConfig.self, from: Data(#"{"polya_min_len": 20}"#.utf8))
        XCTAssertEqual(cfg.polyaMinLen, 20)
        XCTAssertEqual(cfg.svMinMapq, 30)
        XCTAssertEqual(classify(ev, config: cfg).hasLeftPolyA, false)
    }
}
