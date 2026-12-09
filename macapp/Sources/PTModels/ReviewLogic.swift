// Pure review logic ported from insertion_review/data.py (and util.js elementKey).
import Foundation
import PTBase

public enum ReviewLogic {
    /// The verdict values a review accepts ('' clears).
    public static let verdicts: Set<String> = ["TP", "FP", "unsure", ""]

    /// Offered first in the reviewer-class dropdown (data.ANNOTATION_CLASSES).
    public static let annotationClasses: [String] = [
        "LINE1", "ALU", "SVA", "ERV/LTR", "processed_pseudogene", "TPRT-related SV",
        "SV (non-TPRT)", "tandem/small duplication", "templated_insertion", "microsatellite",
        "artefact", "unknown"]

    /// Dropdown = ANNOTATION_CLASSES, then the run's other classes (case-insensitive de-dup), as
    /// Dataset.annotation_classes(). `runClasses` = RunMeta.classes (most frequent first).
    public static func annotationClasses(runClasses: [String]) -> [String] {
        let seen = Set(annotationClasses.map { $0.lowercased() })
        return annotationClasses + runClasses.filter { !seen.contains($0.lowercased()) }
    }

    /// data.rte_family: "L1" / "Alu" / "SVA" for a LINE, ALU or SVA class, else nil.
    public static func rteFamily(_ cls: String?) -> String? {
        let n = (cls ?? "").uppercased()
        if n.hasPrefix("L1") || n.contains("LINE") { return "L1" }
        if n.hasPrefix("ALU") { return "Alu" }
        if n.hasPrefix("SVA") { return "SVA" }
        return nil
    }

    /// util.js elementKey (colour key): L1 / Alu / SVA / B1 / B2 / ERV / other.
    /// Mouse names map to the same keys: L1Md* -> L1 (`hasPrefix("L1")`), B1_* / B2_* their own,
    /// IAP / ETn / MuLV / MMERVK10C -> ERV with the LTR models.
    public static func elementKey(_ name: String?) -> String {
        let n = (name ?? "").uppercased()
        if n.hasPrefix("L1") || n.contains("LINE") { return "L1" }
        if n.hasPrefix("ALU") { return "Alu" }
        if n.hasPrefix("SVA") { return "SVA" }
        if n.hasPrefix("B1_") { return "B1" }
        if n.hasPrefix("B2_") { return "B2" }
        if n.contains("ERV") || n.contains("LTR") || n.hasPrefix("IAP") || n.hasPrefix("MULV")
            || n.hasPrefix("ETN") { return "ERV" }
        return "other"
    }

    /// The second sign-off for LINE / ALU / SVA calls is no longer part of the review: one verdict is final.
    /// (The web app's data.second_required was: a first TP on a LINE / ALU / SVA call.)
    public static func secondRequired(verdict: String?, cls: String?) -> Bool { false }

    /// '' / 'FP' / 'unsure' / 'TP'. One verdict decides. A second sign-off RECORDED before it was removed
    /// that rejected a first TP (FP / unsure on a LINE / ALU / SVA call) still counts, so those loci do not
    /// silently turn into true positives; setting the verdict again (DocumentStore.setReview with
    /// `clearSecond`) drops it.
    public static func finalVerdict(verdict: String?, verdict2: String?, cls: String?) -> String {
        if verdict == "TP", rteFamily(cls) != nil, let v2 = verdict2, v2 == "FP" || v2 == "unsure" { return v2 }
        return verdict ?? ""
    }

    /// Effective class = reviewer class when non-empty, else the pipeline class (Python `ann_class or cls`).
    public static func effectiveClass(reviewer: String?, pipeline: String?) -> String? {
        if let r = reviewer, !r.isEmpty { return r }
        return pipeline
    }

    /// data._clean_class: whitespace runs collapsed to one space, trimmed; > 100 characters throws.
    public static func cleanClass(_ v: String?) throws -> String {
        let s = (v ?? "").split(whereSeparator: { $0.isWhitespace }).joined(separator: " ")
        if s.unicodeScalars.count > 100 { throw PTError("reviewer class longer than 100 characters") }
        return s
    }

    /// set_annotation's note rule: trimmed; > 5000 characters throws.
    public static func cleanNote(_ v: String?) throws -> String {
        let s = (v ?? "").trimmingCharacters(in: .whitespacesAndNewlines)
        if s.unicodeScalars.count > 5000 { throw PTError("annotation note longer than 5000 characters") }
        return s
    }
}

// MARK: - Locus ids

/// data.parse_locus_id(): `chr5:75418-75446` -> discovery coordinates.
public struct ParsedLocus: Equatable, Sendable {
    public var id: String
    public var contig: String
    public var start: Int
    public var end: Int
    /// end - start; nil for one-sided loci.
    public var gap: Int?
    /// TSD (gap > 0) / BLUNT (0) / DELETION (< 0) / ONE_SIDED (token).
    public var kind: String
    /// e.g. "polyA_123" (replaces one coordinate; its number is used for that coordinate).
    public var oneSidedToken: String?
    /// "start" / "end": which coordinate the token replaces.
    public var tokenOn: String?
}

public enum LocusID {
    /// Current discovery pairing bounds (data.MAX_TSD / MAX_DELETION).
    public static let maxTSD = 40
    public static let maxDeletion = 30

    private static func token(_ x: Substring) -> Int? {
        for p in ["polyA_", "disc_", "oneside_"] where x.hasPrefix(p) {
            let num = x.dropFirst(p.count)
            if !num.isEmpty, num.allSatisfy({ $0.isASCII && $0.isNumber }) { return Int(num) }
        }
        return nil
    }

    private static func int(_ x: Substring) throws -> Int {
        guard let v = Int(x.trimmingCharacters(in: .whitespaces)) else { throw PTError("bad coordinate \(x)") }
        return v
    }

    /// Splits on the LAST ':' (HLA alt contigs contain ':'), then the first '-'. Throws on a malformed id.
    public static func parse(_ id: String) throws -> ParsedLocus {
        guard let colon = id.lastIndex(of: ":") else { throw PTError("locus id without ':': \(id)") }
        let contig = String(id[..<colon])
        let coords = id[id.index(after: colon)...]
        guard let dash = coords.firstIndex(of: "-") else { throw PTError("locus id without '-': \(id)") }
        let a = coords[..<dash], b = coords[coords.index(after: dash)...]
        var tok: String? = nil
        var vals: [Int] = []
        for x in [a, b] {
            if let v = token(x) {
                tok = String(x)
                vals.append(v)
            } else {
                vals.append(try int(x))
            }
        }
        let start = vals[0], end = vals[1]
        if let tok {
            return ParsedLocus(id: id, contig: contig, start: start, end: end, gap: nil, kind: "ONE_SIDED",
                               oneSidedToken: tok, tokenOn: token(a) != nil ? "start" : "end")
        }
        let gap = end - start
        return ParsedLocus(id: id, contig: contig, start: start, end: end, gap: gap,
                           kind: gap > 0 ? "TSD" : (gap == 0 ? "BLUNT" : "DELETION"),
                           oneSidedToken: nil, tokenOn: nil)
    }

    /// data.gap_ok: a gap the current pipeline can call (nil = one-sided).
    public static func gapOK(_ gap: Int?) -> Bool {
        guard let g = gap else { return true }
        return -maxDeletion <= g && g <= maxTSD
    }

    /// data.locus_ok: gap_ok of a locus id; a malformed id is OK (as in the Python).
    public static func locusOK(_ id: String) -> Bool {
        guard let p = try? parse(id) else { return true }
        return gapOK(p.gap)
    }

    /// data._natkey contig ordering (chr1..22, X, Y, M, then others) for the "position" sort.
    public static func natKey(_ contig: String) -> (Int, Int, String) {
        let c = contig.hasPrefix("chr") ? String(contig.dropFirst(3)) : contig
        if !c.isEmpty, c.allSatisfy({ $0.isASCII && $0.isNumber }), let n = Int(c) { return (0, n, "") }
        let special = ["X": 0, "Y": 1, "M": 2, "MT": 2]
        return (1, special[c] ?? 9, c)
    }
}
