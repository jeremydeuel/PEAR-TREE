// PTModels — Codable value types of the Python insertion_review JSON (see macapp/SPEC.md).
//
// Conventions
// - Swift properties are camelCase; the JSON keys are the Python snake_case keys (explicit CodingKeys).
// - A key the Python may omit or set to null is an Optional; synthesized encoding OMITS nil values
//   (so a re-encoded document equals the Python JSON after dropping null-valued keys).
// - Pipeline rows with arbitrary columns (annotation, somatic xlsx row, joint row, genotypes,
//   rte `info`, timings) are `[String: JSONValue]` (PTBase).
// - Use `PTJSON.decoder` / `PTJSON.encoder` (no key strategy: dictionary keys like "L:CLIP" stay verbatim).
import Foundation
import PTBase

public enum PTJSON {
    public static var decoder: JSONDecoder { JSONDecoder() }
    public static var encoder: JSONEncoder {
        let e = JSONEncoder()
        e.outputFormatting = [.sortedKeys]
        return e
    }
    public static func decode<T: Decodable>(_ type: T.Type, from data: Data) throws -> T {
        try decoder.decode(type, from: data)
    }
    public static func encode<T: Encodable>(_ value: T) throws -> Data { try encoder.encode(value) }
}

// MARK: - Indirect (recursive optional struct fields, e.g. RteFit.consensus)

/// Optional value stored out of line so a struct can hold an optional of its own type.
/// Coded exactly like an Optional property (absent key / null = nil; nil is omitted on encode).
@propertyWrapper
public struct Indirect<T: Codable & Equatable & Sendable>: Codable, Equatable, Sendable {
    private var box: [T]
    public init(wrappedValue: T?) { box = wrappedValue.map { [$0] } ?? [] }
    public var wrappedValue: T? {
        get { box.first }
        set { box = newValue.map { [$0] } ?? [] }
    }
    public init(from decoder: Decoder) throws {
        let c = try decoder.singleValueContainer()
        box = c.decodeNil() ? [] : [try c.decode(T.self)]
    }
    public func encode(to encoder: Encoder) throws {
        var c = encoder.singleValueContainer()
        if let v = box.first { try c.encode(v) } else { try c.encodeNil() }
    }
}

extension KeyedDecodingContainer {
    public func decode<T>(_ type: Indirect<T>.Type, forKey key: Key) throws -> Indirect<T> {
        Indirect(wrappedValue: try decodeIfPresent(T.self, forKey: key))
    }
}

extension KeyedEncodingContainer {
    public mutating func encode<T>(_ value: Indirect<T>, forKey key: Key) throws {
        if let v = value.wrappedValue { try encode(v, forKey: key) }
    }
}

// MARK: - Small shared types

/// Gapped alignment display strings `{q, m, r}`.
public struct AlignmentText: Codable, Equatable, Sendable {
    public var q: String
    public var m: String
    public var r: String
    public init(q: String, m: String, r: String) { self.q = q; self.m = m; self.r = r }
}

/// Consensus feature, 0-based half-open (`consensus_landmarks.tsv` is 1-based inclusive).
public struct Landmark: Codable, Equatable, Sendable {
    public var name: String
    public var start: Int
    public var end: Int
    public var note: String?
    public init(name: String, start: Int, end: Int, note: String? = nil) {
        self.name = name; self.start = start; self.end = end; self.note = note
    }
}

/// genome.rmsk() row (hs1, 0-based half-open).
public struct RmskHit: Codable, Equatable, Sendable {
    public var start: Int
    public var end: Int
    public var strand: String
    public var name: String
    public var `class`: String
    public var family: String
    public var div: Double
    public var repStart: Int
    public var repEnd: Int
    public var repLeft: Int
    public var id: String
    enum CodingKeys: String, CodingKey {
        case start, end, strand, name, `class`, family, div, id
        case repStart = "rep_start", repEnd = "rep_end", repLeft = "rep_left"
    }
    public init(start: Int, end: Int, strand: String, name: String, class cls: String, family: String,
                div: Double, repStart: Int, repEnd: Int, repLeft: Int, id: String) {
        self.start = start; self.end = end; self.strand = strand; self.name = name; self.class = cls
        self.family = family; self.div = div; self.repStart = repStart; self.repEnd = repEnd
        self.repLeft = repLeft; self.id = id
    }
}

/// genome.transcripts() row: exons `[[s, e], ...]`, cds `[s, e]` or nil.
public struct Transcript: Codable, Equatable, Sendable {
    public var id: String
    public var gene: String
    public var strand: String
    public var start: Int
    public var end: Int
    public var exons: [[Int]]
    public var cds: [Int]?
    public var biotype: String
    public init(id: String, gene: String, strand: String, start: Int, end: Int, exons: [[Int]],
                cds: [Int]?, biotype: String) {
        self.id = id; self.gene = gene; self.strand = strand; self.start = start; self.end = end
        self.exons = exons; self.cds = cds; self.biotype = biotype
    }
}

/// gmap.map_read(): genome-wide minimap2 placement of one hs1-site-forward read.
/// `status` unique|multi|partial|unmapped; an unmapped read carries only status/qlen/n_equal.
public struct GenomePlacement: Codable, Equatable, Sendable {
    public struct Alt: Codable, Equatable, Sendable {
        public var contig: String
        public var start: Int
        public var end: Int
        public var strand: String
        public init(contig: String, start: Int, end: Int, strand: String) {
            self.contig = contig; self.start = start; self.end = end; self.strand = strand
        }
    }
    public var status: String
    public var contig: String?
    public var start: Int?
    public var end: Int?
    public var strand: String?
    public var mapq: Int?
    public var nm: Int?
    public var qStart: Int?
    public var qEnd: Int?
    public var qlen: Int
    public var identity: Double?
    public var nEqual: Int
    public var alts: [Alt]?
    public var atSite: Bool?
    public var siteDist: Int?
    enum CodingKeys: String, CodingKey {
        case status, contig, start, end, strand, mapq, nm, qlen, identity, alts
        case qStart = "q_start", qEnd = "q_end", nEqual = "n_equal", atSite = "at_site", siteDist = "site_dist"
    }
    public init(status: String, contig: String? = nil, start: Int? = nil, end: Int? = nil, strand: String? = nil,
                mapq: Int? = nil, nm: Int? = nil, qStart: Int? = nil, qEnd: Int? = nil, qlen: Int,
                identity: Double? = nil, nEqual: Int, alts: [Alt]? = nil, atSite: Bool? = nil, siteDist: Int? = nil) {
        self.status = status; self.contig = contig; self.start = start; self.end = end; self.strand = strand
        self.mapq = mapq; self.nm = nm; self.qStart = qStart; self.qEnd = qEnd; self.qlen = qlen
        self.identity = identity; self.nEqual = nEqual; self.alts = alts; self.atSite = atSite; self.siteDist = siteDist
    }
}

/// The reviewer annotation override `{class, note, updated}` ('' / nil = never set).
public struct AnnotationOverride: Codable, Equatable, Sendable {
    public var `class`: String
    public var note: String
    /// UTC `YYYY-MM-DDTHH:MM:SS.mmmZ`; also the version token of `setAnnotation(expectedUpdated:)`.
    public var updated: String?
    public init(class cls: String = "", note: String = "", updated: String? = nil) {
        self.class = cls; self.note = note; self.updated = updated
    }
    public static let empty = AnnotationOverride()
    /// True when a reviewer class is set (the list-row `annotation_override` is nil otherwise).
    public var hasClass: Bool { !self.class.isEmpty }
}

/// A review state. The Python API emits either the full form
/// `{verdict, note, updated, verdict2, note2, updated2, second_required, final}` or, for a locus never
/// reviewed, just `{verdict: "", note: ""}`; the full-form keys are therefore Optional here.
/// `Review.make(...)` builds the full form with the Python logic (data._review_dict).
public struct Review: Codable, Equatable, Sendable {
    public var verdict: String
    public var note: String
    /// UTC `YYYY-MM-DD HH:MM:SS` (SQLite `datetime('now')`); nil in list rows, as in the Python list API.
    public var updated: String?
    public var verdict2: String?
    public var note2: String?
    public var updated2: String?
    public var secondRequired: Bool?
    public var final: String?
    enum CodingKeys: String, CodingKey {
        case verdict, note, updated, verdict2, note2, updated2, final
        case secondRequired = "second_required"
    }
    public init(verdict: String = "", note: String = "", updated: String? = nil, verdict2: String? = nil,
                note2: String? = nil, updated2: String? = nil, secondRequired: Bool? = nil, final: String? = nil) {
        self.verdict = verdict; self.note = note; self.updated = updated; self.verdict2 = verdict2
        self.note2 = note2; self.updated2 = updated2; self.secondRequired = secondRequired; self.final = final
    }
    /// `{verdict: "", note: ""}` — what the API returns for a never-reviewed locus.
    public static let unreviewed = Review()

    /// data._review_dict(): full form; `effectiveClass` = reviewer class if set, else pipeline class.
    public static func make(verdict: String?, note: String?, verdict2: String?, note2: String?,
                            effectiveClass: String?, updated: String? = nil, updated2: String? = nil) -> Review {
        Review(verdict: verdict ?? "", note: note ?? "", updated: updated, verdict2: verdict2 ?? "",
               note2: note2 ?? "", updated2: updated2,
               secondRequired: ReviewLogic.secondRequired(verdict: verdict, cls: effectiveClass),
               final: ReviewLogic.finalVerdict(verdict: verdict, verdict2: verdict2, cls: effectiveClass))
    }
}
