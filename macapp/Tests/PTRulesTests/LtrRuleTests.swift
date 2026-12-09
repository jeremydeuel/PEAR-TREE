// The LTR terminus rules: the lentiviral vector provirus (ported from annotate_v2) and the app's own
// HERV-K (HML-2) call, plus the probe pinning to resources/rte_library/ltr_models.fa.
import XCTest
import Foundation
@testable import PTRules

final class LtrRuleTests: XCTestCase {
    /// One resources/rte_library FASTA, name -> sequence (upper case). PTRules cannot link PTAlign,
    /// so the tests read the files themselves.
    static func fasta(_ file: String) -> [String: String] {
        let lib = URL(fileURLWithPath: #filePath)                          // …/Tests/PTRulesTests/LtrRuleTests.swift
            .deletingLastPathComponent().deletingLastPathComponent().deletingLastPathComponent()
            .deletingLastPathComponent().appendingPathComponent("resources/rte_library/" + file)
        guard let text = try? String(contentsOf: lib, encoding: .utf8) else { return [:] }
        var out: [String: String] = [:], name: String? = nil, buf = ""
        for line in text.split(separator: "\n", omittingEmptySubsequences: false) {
            if line.hasPrefix(">") {
                if let n = name { out[n] = buf.uppercased() }
                name = String(line.dropFirst().split(whereSeparator: { $0 == " " || $0 == "\t" }).first ?? "")
                buf = ""
            } else { buf += line.trimmingCharacters(in: .whitespaces) }
        }
        if let n = name { out[n] = buf.uppercased() }
        return out
    }

    /// resources/rte_library/ltr_models.fa (human / vector / HIV-1)
    static let models: [String: String] = fasta("ltr_models.fa")
    /// resources/rte_library/ltr_models_mouse.fa (mouse ERVs)
    static let mouseModels: [String: String] = fasta("ltr_models_mouse.fa")

    /// A locus whose two junctions present the two termini of `ltr` (provirus on +). `term` = how much
    /// of the LTR each junction contig holds; the U3 / SIN call needs the U3 start AND the R region
    /// (54 bp into the vector LTR, 454 bp into a wild-type HIV-1 one), so a short contig cannot make it.
    private func evidence(_ ltr: String, flank: String = "CAGTTGACCTAGCATGGCAATCGGTACCATGGACTTAGCA",
                          term: Int = 60) -> RuleEvidence {
        let head = String(ltr.prefix(term)).lowercased(), tail = String(ltr.suffix(term)).lowercased()
        return RuleEvidence(title: "chr7:100100-100106", leftSeq: tail + flank, rightSeq: flank + head)
    }

    /// The mouse ERV probes are the mouse LTR models' own termini (ltr_models_mouse.fa).
    func testMouseErvProbesMatchTheLibrary() throws {
        let m = Self.mouseModels
        XCTAssertFalse(m.isEmpty, "resources/rte_library/ltr_models_mouse.fa not found")
        for (model, _, fivep, threep) in InsertionRules.mouseErvTermini {
            let seq = try XCTUnwrap(m[model], "no \(model) in ltr_models_mouse.fa")
            XCTAssertTrue(seq.hasPrefix(String(decoding: fivep, as: UTF8.self)), "\(model) 5' probe drifted")
            XCTAssertTrue(seq.hasSuffix(String(decoding: threep, as: UTF8.self)), "\(model) 3' probe drifted")
        }
    }

    /// A mouse ERV (IAP / ETn / MMERVK10C / MuLV) integration gets its own class, apart from the
    /// vector provirus and from HERV-K.
    func testMouseErvLtrIsItsOwnClass() throws {
        let m = Self.mouseModels
        for (name, family, _, _) in InsertionRules.mouseErvTermini {
            let c = classify(evidence(try XCTUnwrap(m[name])))
            XCTAssertEqual(c.cls, "ERV_LTR", "\(name): \(c.conclusion)")
            XCTAssertTrue(c.conclusion.hasPrefix("mouse ERV LTR (\(family);"), c.conclusion)
            XCTAssertFalse(c.conclusion.contains("HERV-K"), c.conclusion)
        }
    }

    /// A wild-type HIV-1 provirus is PROVIRUS_LTR and, once the contig reaches R, is told apart from a
    /// SIN vector by its intact U3 (454 bp of it, against the vector's 54).
    func testWildTypeHiv1IsProvirusWithIntactU3() throws {
        let hiv = try XCTUnwrap(Self.models["LTR_HIV1"], "no LTR_HIV1 in ltr_models.fa")
        let sin = try XCTUnwrap(Self.models["LTR_LENTI_SIN"])
        // a short junction contig: the terminus probes still call the provirus, the U3 is simply not covered
        let short = classify(evidence(hiv, term: 60))
        XCTAssertEqual(short.cls, "PROVIRUS_LTR")
        XCTAssertTrue(short.conclusion.contains("U3 not covered"), short.conclusion)
        // a contig that spans U3 into R: wild type
        let long = classify(evidence(hiv, term: 520))
        XCTAssertEqual(long.cls, "PROVIRUS_LTR")
        XCTAssertTrue(long.conclusion.contains("U3 intact, not a SIN vector"), long.conclusion)
        // the vector's U3 is 54 bp, so 80 bp of its terminus already show the deletion
        let vector = classify(evidence(sin, term: 80))
        XCTAssertEqual(vector.cls, "PROVIRUS_LTR")
        XCTAssertTrue(vector.conclusion.contains("U3-deleted (SIN)"), vector.conclusion)
    }

    func testProbesMatchTheLibrary() throws {
        XCTAssertFalse(Self.models.isEmpty, "resources/rte_library/ltr_models.fa not found")
        // the HML-2 probes are the models' own termini
        for (model, fivep, threep) in InsertionRules.hervkTermini {
            let key = model.uppercased().replacingOccurrences(of: "LTR5_HS", with: "LTR5_HS")
            let seq = try XCTUnwrap(Self.models[key], "no \(key) in ltr_models.fa")
            XCTAssertTrue(seq.hasPrefix(String(decoding: fivep, as: UTF8.self)), "\(model) 5' probe drifted")
            XCTAssertTrue(seq.hasSuffix(String(decoding: threep, as: UTF8.self)), "\(model) 3' probe drifted")
        }
        // and the lentiviral probes are inside the vector model, at its termini
        let v = try XCTUnwrap(Self.models["LTR_LENTI_SIN"])
        XCTAssertTrue(v.hasPrefix(String(decoding: InsertionRules.ltrU3_5p, as: UTF8.self)))
        XCTAssertTrue(v.hasSuffix(String(decoding: InsertionRules.ltrU5_3p, as: UTF8.self)))
        XCTAssertTrue(v.contains(String(decoding: InsertionRules.ltrR_5p, as: UTF8.self)))
    }

    /// A lentiviral vector integration stays PROVIRUS_LTR (unchanged behaviour).
    func testVectorIsProvirusLtr() throws {
        let c = classify(evidence(try XCTUnwrap(Self.models["LTR_LENTI_SIN"])))
        XCTAssertEqual(c.cls, "PROVIRUS_LTR")
        XCTAssertTrue(c.conclusion.hasPrefix("proviral LTR"), c.conclusion)
    }

    /// An HML-2 LTR integration is called HERV-K, separately from the vector provirus.
    func testHervkLtrIsItsOwnClass() throws {
        for name in ["LTR5_HS", "LTR5A", "LTR5B"] {
            let c = classify(evidence(try XCTUnwrap(Self.models[name])))
            XCTAssertEqual(c.cls, "HERVK_LTR", "\(name): \(c.conclusion)")
            XCTAssertTrue(c.conclusion.hasPrefix("HERV-K (HML-2) LTR (both junctions:"), c.conclusion)
            XCTAssertFalse(c.conclusion.contains("proviral LTR"), c.conclusion)
        }
    }

    /// The HERV-K rule only fires where nothing else identified the insert, carries no poly-A, and
    /// never pre-empts an element call: an SVA (whose 3' SINE-R is HERV-K-LTR-derived) is unaffected.
    func testHervkRuleDoesNotStealElementCalls() throws {
        let ltr = try XCTUnwrap(Self.models["LTR5_HS"])
        // poly-A at a junction = TPRT hallmark -> not an LTR integration
        var polya = evidence(ltr)
        polya.leftSeq = String(ltr.suffix(40)).lowercased() + String(repeating: "a", count: 25)
            + "CAGTTGACCTAGCATGGCAATCGG"
        XCTAssertTrue(InsertionRules(polya, .default).hasLeftPolyA())
        XCTAssertNil(InsertionRules(polya, .default).hervkConclusion())
        // an identified element wins: a right-side SVA Dfam hit with a left poly-A is still SVA
        var sva = evidence(ltr)
        sva.rightDfams = [DfamHit(model: "SVA_D", bits: 180, hmmStart: 900, hmmEnd: 1834, strand: "+",
                                  aliStart: 1, aliEnd: 300, modelLength: 1834, source: .pipeline, approximate: false)]
        sva.leftSeq = String(repeating: "a", count: 25) + "CAGTTGACCTAGCATGGCAATCGGTACCATGGACTTAGCA"
        XCTAssertTrue(InsertionRules(sva, .default).hasLeftPolyA())
        let c = classify(sva)
        XCTAssertEqual(c.cls, "SVA", c.conclusion)
        XCTAssertFalse(c.conclusion.contains("HERV-K"), c.conclusion)
    }
}
