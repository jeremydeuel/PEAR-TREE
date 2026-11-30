// PTImport — value types. `RawLocus` == the dict Python `Dataset.get(locus_id)` returns (DISCOVERY orientation),
// keys spelled exactly as in that dict (snake_case via CodingKeys) so `JSONEncoder().encode(rawLocus)` can be diffed
// against `macapp/.fixtures/gold_raw/<P>/*.json`.
import Foundation
import PTBase

/// {"L": T?, "R": T?} — LEFT/RIGHT of the pipeline files are keyed "L"/"R" (see data.py module docstring).
public struct SidePair<T: Codable & Sendable & Equatable>: Codable, Sendable, Equatable {
    public var L: T?
    public var R: T?
    public init(L: T? = nil, R: T? = nil) { self.L = L; self.R = R }
    public subscript(side: String) -> T? {
        get { side == "L" ? L : (side == "R" ? R : nil) }
        set { if side == "L" { L = newValue } else if side == "R" { R = newValue } }
    }
}

/// combined.txt.gz record split by case: lower-case clip ("insert") and upper-case aligned reference ("flank").
public struct SideRecord: Codable, Sendable, Equatable {
    public var insert: String
    public var flank: String
}

public struct ReadRow: Codable, Sendable, Equatable {
    public var side: String       // "L" | "R" (LEFT/RIGHT mapped)
    public var role: String       // CLIP POLYA DISC SPAN SHORT MATE ...
    public var sample: String
    public var frag: String
    public var r12: JSONValue     // number when all digits, else the string (as data.py)
    public var seq: String        // allele-forward
}

/// Primary BAM hit of a clip piece (insertionsonly.bam) or of the full combined record (<P>.bam).
public struct BamHit: Codable, Sendable, Equatable {
    public var contig: String?
    public var pos: Int           // 0-based
    public var end: Int?
    public var strand: String     // "+" | "-"
    public var mapq: Int
    public var asScore: Int?      // tag AS
    public var xsScore: Int?      // tag XS
    public var nm: Int?
    public var cigar: String?
    public var seq: String        // BAM SEQ (hs1 + strand)
    public var qlen: Int
    public var clipLeft: Int
    public var clipRight: Int
    public var queryIsRcOfClip: Bool
    public var matchesRecord: Bool
    public var nRecords: Int

    enum CodingKeys: String, CodingKey {
        case contig, pos, end, strand, mapq, asScore = "as", xsScore = "xs", nm, cigar, seq, qlen
        case clipLeft = "clip_left", clipRight = "clip_right", queryIsRcOfClip = "query_is_rc_of_clip"
        case matchesRecord = "matches_record", nRecords = "n_records"
    }
}

/// One row of `<P>.somatic.xlsx` sheet "somatic".
public struct SomaticRow: Codable, Sendable, Equatable {
    public var locus: String
    public var row: Int                 // 0-based data-row index in the sheet = xlsx order (data.py `somatic.row`)
    public var tier: String?
    public var tierNote: String?
    public var elementClass: String?    // xlsx column `element_class` (the sidecar's `class`)
    public var conclusion: String?
    public var element: String?
    public var tprtCall: String?
    public var tprtScore: Double?
    public var jointBest: String?
    public var nCarriers: Int?
    public var values: [String: JSONValue]   // the full row (data.py get_somatic())

    enum CodingKeys: String, CodingKey {
        case locus, row, tier, tierNote = "tier_note", elementClass = "element_class", conclusion, element
        case tprtCall = "tprt_call", tprtScore = "tprt_score", jointBest = "joint_best", nCarriers = "n_carriers", values
    }
}

public struct RawLocus: Codable, Sendable, Equatable {
    public var id: String
    public var contig: String
    public var start: Int
    public var end: Int
    public var gap: Int?                       // nil = one-sided
    public var kind: String                    // TSD | DELETION | BLUNT | ONE_SIDED
    public var oneSidedToken: String?
    public var tokenOn: String?                // "start" | "end" | nil
    public var annotation: [String: JSONValue] // every annotated.csv.gz column (numeric conversion as _num); {} if not annotated
    public var annotated: Bool
    public var index: Int?                     // 0-based row of the annotated file
    public var joint: [String: JSONValue]?     // joint.tsv row without p_* columns; carriers = [string]
    public var genotypes: [String: JSONValue]? // colony -> P(carrier) (number) or call string
    public var records: SidePair<SideRecord>
    public var evidence: SidePair<[String: JSONValue]>
    public var reads: [ReadRow]
    public var farmHits: SidePair<BamHit>
    public var fullHits: SidePair<BamHit>
    public var somatic: [String: JSONValue]    // the xlsx row (data.py get_somatic())
    public var somaticIndex: Int               // xlsx order (not in the Python dict)
    public var splice: [[String: String]]      // <P>.combined.splice.tsv rows of this locus, raw string columns
                                               // (not in the Python dict)

    enum CodingKeys: String, CodingKey {
        case id, contig, start, end, gap, kind, oneSidedToken = "one_sided_token", tokenOn = "token_on"
        case annotation, annotated, index, joint, genotypes, records, evidence, reads
        case farmHits = "farm_hits", fullHits = "full_hits", somatic, somaticIndex = "somatic_index", splice
    }

    /// data.py `gap_ok`: the current pipeline cannot call gaps outside [-30, 40]; Dataset.get raises KeyError for them.
    public var gapOK: Bool { gap.map { $0 >= -30 && $0 <= 40 } ?? true }
}
