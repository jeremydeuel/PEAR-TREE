// Insert reconstruction JSON (reconstruct.py Reconstructor.run; insertion_review/SPEC.md + README).
import Foundation
import PTBase

/// `[start, end, kind]` model provenance span; kind flank | observed | inferred | gap.
public struct ProvSpan: Codable, Equatable, Sendable {
    public var start: Int
    public var end: Int
    public var kind: String
    public init(start: Int, end: Int, kind: String) { self.start = start; self.end = end; self.kind = kind }
    public init(from decoder: Decoder) throws {
        var c = try decoder.unkeyedContainer()
        start = try c.decode(Int.self); end = try c.decode(Int.self); kind = try c.decode(String.self)
    }
    public func encode(to encoder: Encoder) throws {
        var c = encoder.unkeyedContainer()
        try c.encode(start); try c.encode(end); try c.encode(kind)
    }
}

/// `[contig, start, end]` hs1 span of a flank / local segment.
public struct HS1Span: Codable, Equatable, Sendable {
    public var contig: String
    public var start: Int
    public var end: Int
    public init(contig: String, start: Int, end: Int) { self.contig = contig; self.start = start; self.end = end }
    public init(from decoder: Decoder) throws {
        var c = try decoder.unkeyedContainer()
        contig = try c.decode(String.self); start = try c.decode(Int.self); end = try c.decode(Int.self)
    }
    public func encode(to encoder: Encoder) throws {
        var c = encoder.unkeyedContainer()
        try c.encode(contig); try c.encode(start); try c.encode(end)
    }
}

/// `[model_pos, "X"|"I"|"D", bases]` alignment operation in model coordinates (reconstruct._ops).
public struct AlignOp: Codable, Equatable, Sendable {
    public var pos: Int
    public var op: String
    public var bases: String
    public init(pos: Int, op: String, bases: String) { self.pos = pos; self.op = op; self.bases = bases }
    public init(from decoder: Decoder) throws {
        var c = try decoder.unkeyedContainer()
        pos = try c.decode(Int.self); op = try c.decode(String.self); bases = try c.decode(String.self)
    }
    public func encode(to encoder: Encoder) throws {
        var c = encoder.unkeyedContainer()
        try c.encode(pos); try c.encode(op); try c.encode(bases)
    }
}

public struct ReadthroughGuide: Codable, Equatable, Sendable {
    public var element: String
    public var strand: String
    public var cons: [Int]
    public var identity: Double
    public var len: Int
    public init(element: String, strand: String, cons: [Int], identity: Double, len: Int) {
        self.element = element; self.strand = strand; self.cons = cons; self.identity = identity; self.len = len
    }
}

/// reconstruct._readthrough info (positions re-based to the insert).
public struct Readthrough: Codable, Equatable, Sendable {
    public var base: String
    public var at: Int
    public var run: Int
    public var reads: Int
    public var crossing: Int
    public var competing: Int
    public var tailLen: Int
    public var anchored: Bool
    public var guide: ReadthroughGuide?
    enum CodingKeys: String, CodingKey {
        case base, at, run, reads, crossing, competing, anchored, guide
        case tailLen = "tail_len"
    }
    public init(base: String, at: Int, run: Int, reads: Int, crossing: Int, competing: Int, tailLen: Int,
                anchored: Bool, guide: ReadthroughGuide?) {
        self.base = base; self.at = at; self.run = run; self.reads = reads; self.crossing = crossing
        self.competing = competing; self.tailLen = tailLen; self.anchored = anchored; self.guide = guide
    }
}

public struct ContigInfo: Codable, Equatable, Sendable {
    public var clipLen: Int
    public var len: Int
    public var extended: Int
    public var trimmed: Int
    public var reads: Int
    public var closed: Bool
    public var readthrough: [Readthrough]
    enum CodingKeys: String, CodingKey {
        case len, extended, trimmed, reads, closed, readthrough
        case clipLen = "clip_len"
    }
    public init(clipLen: Int, len: Int, extended: Int, trimmed: Int, reads: Int, closed: Bool, readthrough: [Readthrough]) {
        self.clipLen = clipLen; self.len = len; self.extended = extended; self.trimmed = trimmed
        self.reads = reads; self.closed = closed; self.readthrough = readthrough
    }
}

/// `contigs`: per-side contig info + how they were joined.
public struct ReconContigs: Codable, Equatable, Sendable {
    public var R: ContigInfo?
    public var L: ContigInfo?
    public var merged: Bool
    public var how: String?
    public var conflict: String?
    public var rInsert: String
    public var lInsert: String
    public var polished: Int?
    enum CodingKeys: String, CodingKey {
        case R, L, merged, how, conflict, polished
        case rInsert = "r_insert", lInsert = "l_insert"
    }
    public init(R: ContigInfo?, L: ContigInfo?, merged: Bool, how: String?, conflict: String?,
                rInsert: String, lInsert: String, polished: Int?) {
        self.R = R; self.L = L; self.merged = merged; self.how = how; self.conflict = conflict
        self.rInsert = rInsert; self.lInsert = lInsert; self.polished = polished
    }
}

public struct ElementAlternative: Codable, Equatable, Sendable {
    public var name: String
    public var family: String
    public var score: Int
    public var aligned: Int
    public init(name: String, family: String, score: Int, aligned: Int) {
        self.name = name; self.family = family; self.score = score; self.aligned = aligned
    }
}

/// The chosen consensus element; `strand` nil when no segment fixes it.
public struct ReconElement: Codable, Equatable, Sendable {
    public var name: String
    public var family: String
    public var len: Int
    public var strand: String?
    public var landmarks: [Landmark]
    public init(name: String, family: String, len: Int, strand: String?, landmarks: [Landmark]) {
        self.name = name; self.family = family; self.len = len; self.strand = strand; self.landmarks = landmarks
    }
}

/// `ltr`: the retroviral LTR model (`ltr_models.fa`) that explains the insert, when one does.
/// Orthogonal to `element` (L1/Alu/SVA): a provirus is not a TPRT element, so the element choice is
/// left untouched and the LTR is drawn as its own `ltr` segments.
public struct ReconLtr: Codable, Equatable, Sendable {
    /// model name, e.g. LTR_LENTI_SIN / LTR5_HS
    public var name: String
    /// lentivirus | HERVK
    public var family: String
    /// the model's length (bp)
    public var len: Int
    public var strand: String?
    /// insert bases the model explains
    public var aligned: Int
    public var identity: Double
    /// human label ("lentiviral vector LTR (self-inactivating)" / "HERV-K (HML-2) LTR")
    public var label: String
    public init(name: String, family: String, len: Int, strand: String?, aligned: Int, identity: Double,
                label: String) {
        self.name = name; self.family = family; self.len = len; self.strand = strand
        self.aligned = aligned; self.identity = identity; self.label = label
    }
}

public struct ReconTSD: Codable, Equatable, Sendable {
    /// TSD | DELETION | BLUNT | ONE_SIDED ...
    public var kind: String
    public var len: Int
    public var up: [Int]?
    public var down: [Int]?
    public init(kind: String, len: Int, up: [Int]? = nil, down: [Int]? = nil) {
        self.kind = kind; self.len = len; self.up = up; self.down = down
    }
}

/// `model`: allele = up flank + insert + down flank (hs1-site-forward; lower case = consensus-inferred).
public struct ReconModel: Codable, Equatable, Sendable {
    public var seq: String
    public var len: Int
    public var prov: [ProvSpan]
    /// [a, b): the insert in model coordinates.
    public var insert: [Int]
    public var flank: Int
    public var polished: Int
    public var tsd: ReconTSD
    public init(seq: String, len: Int, prov: [ProvSpan], insert: [Int], flank: Int, polished: Int, tsd: ReconTSD) {
        self.seq = seq; self.len = len; self.prov = prov; self.insert = insert; self.flank = flank
        self.polished = polished; self.tsd = tsd
    }
}

/// Model segment. `type` flank | element | polyA | unmatched | local | genomic | gap; which keys are
/// present depends on the type (flank: side/hs1/label; element: element/strand/cons_*/observed/identity/
/// aln/cons_track/cons_missing ...; polyA: base/label; unmatched/local/genomic: seq (+hs1/strand/
/// identity/dist/aln or genome_map); gap: kind/label).
public struct ReconSegment: Codable, Equatable, Sendable {
    public var type: String
    public var start: Int
    public var end: Int
    public var side: String?
    public var hs1: HS1Span?
    public var label: String?
    public var kind: String?
    public var element: String?
    public var strand: String?
    public var consStart: Int?
    public var consEnd: Int?
    public var observed: Bool?
    public var identity: Double?
    public var mismatches: Int?
    public var gaps: Int?
    public var score: Int?
    public var qStart: Int?
    public var qEnd: Int?
    public var aln: AlignmentText?
    /// consensus base per model position (allele orientation), "-" = unaligned.
    public var consTrack: String?
    /// model position (as a string key) -> consensus bases missing from the model there.
    public var consMissing: [String: String]?
    public var secondary: Bool?
    public var base: String?
    public var seq: String?
    public var dist: Int?
    public var genomeMap: GenomePlacement?
    enum CodingKeys: String, CodingKey {
        case type, start, end, side, hs1, label, kind, element, strand, observed, identity, mismatches, gaps
        case score, aln, secondary, base, seq, dist
        case consStart = "cons_start", consEnd = "cons_end", qStart = "q_start", qEnd = "q_end"
        case consTrack = "cons_track", consMissing = "cons_missing", genomeMap = "genome_map"
    }
    public init(type: String, start: Int, end: Int) { self.type = type; self.start = start; self.end = end }
}

/// `events[]`: type tsd | deletion_site | inversion | deletion | duplication | rearrangement | truncation5 |
/// full5 | end3 | polyA | transduction | filler | conflict | unresolved | second_element | no_element ...
public struct ReconEvent: Codable, Equatable, Sendable {
    public var type: String
    public var text: String
    public var pos: Int?
    public var len: Int?
    public var cons: [Int]?
    public var observed: Bool?
    public init(type: String, text: String, pos: Int? = nil, len: Int? = nil, cons: [Int]? = nil, observed: Bool? = nil) {
        self.type = type; self.text = text; self.pos = pos; self.len = len; self.cons = cons; self.observed = observed
    }
}

public struct SplitPlacement: Codable, Equatable, Sendable {
    public var start: Int
    public var end: Int
    public var strand: String
    public var qStart: Int
    public var qEnd: Int
    public var identity: Double
    public var ops: [AlignOp]
    enum CodingKeys: String, CodingKey {
        case start, end, strand, identity, ops
        case qStart = "q_start", qEnd = "q_end"
    }
    public init(start: Int, end: Int, strand: String, qStart: Int, qEnd: Int, identity: Double, ops: [AlignOp]) {
        self.start = start; self.end = end; self.strand = strand; self.qStart = qStart; self.qEnd = qEnd
        self.identity = identity; self.ops = ops
    }
}

/// reconstruct.place(): one read on the model.
public struct ReadPlacement: Codable, Equatable, Sendable {
    public var start: Int
    public var end: Int
    public var strand: String
    public var qStart: Int
    public var qEnd: Int
    public var qlen: Int
    public var identity: Double
    public var mismatches: Int
    public var gaps: Int
    public var score: Int
    public var ops: [AlignOp]
    public var aln: AlignmentText
    public var split: SplitPlacement?
    /// Allele interval [lo, hi) the read reached only after sequencing through a long homopolymer (>= 20 bp, e.g. the
    /// poly-A) and that aligns clearly worse than the other side: Illumina dephasing noise, not allele sequence. Its
    /// mismatches / gaps are not in `ops`, `mismatches`, `gaps`, `identity`, the pileup or polishing (`lowQOps` keeps them).
    public var lowQ: [Int]?
    public var lowQOps: [AlignOp]?
    enum CodingKeys: String, CodingKey {
        case start, end, strand, qlen, identity, mismatches, gaps, score, ops, aln, split
        case qStart = "q_start", qEnd = "q_end", lowQ = "low_q", lowQOps = "low_q_ops"
    }
    public init(start: Int, end: Int, strand: String, qStart: Int, qEnd: Int, qlen: Int, identity: Double,
                mismatches: Int, gaps: Int, score: Int, ops: [AlignOp], aln: AlignmentText, split: SplitPlacement? = nil) {
        self.start = start; self.end = end; self.strand = strand; self.qStart = qStart; self.qEnd = qEnd
        self.qlen = qlen; self.identity = identity; self.mismatches = mismatches; self.gaps = gaps
        self.score = score; self.ops = ops; self.aln = aln; self.split = split
    }
}

public struct ReconRead: Codable, Equatable, Sendable {
    public var i: Int
    public var role: String
    public var side: String
    public var sample: String
    public var frag: String
    public var r12: JSONValue
    public var len: Int
    public var seq: String
    public var place: ReadPlacement?
    public init(i: Int, role: String, side: String, sample: String, frag: String, r12: JSONValue, seq: String,
                place: ReadPlacement?) {
        self.i = i; self.role = role; self.side = side; self.sample = sample; self.frag = frag; self.r12 = r12
        self.len = seq.utf8.count; self.seq = seq; self.place = place
    }
}

public struct MateConsHit: Codable, Equatable, Sendable {
    public var element: String
    public var start: Int
    public var end: Int
    public var strand: String
    public var identity: Double
    public var qStart: Int
    public var qEnd: Int
    enum CodingKeys: String, CodingKey {
        case element, start, end, strand, identity
        case qStart = "q_start", qEnd = "q_end"
    }
    public init(element: String, start: Int, end: Int, strand: String, identity: Double, qStart: Int, qEnd: Int) {
        self.element = element; self.start = start; self.end = end; self.strand = strand
        self.identity = identity; self.qStart = qStart; self.qEnd = qEnd
    }
}

/// `pairs[]`: status ok | too_far | wrong_orientation | mate_off_model | anchor_off_model.
public struct ReconPair: Codable, Equatable, Sendable {
    public var anchor: Int
    public var mate: Int
    /// discordant | clip
    public var kind: String
    public var side: String
    public var sample: String
    public var status: String
    public var span: Int?
    public var mateCons: MateConsHit?
    public var mateGenome: GenomePlacement?
    enum CodingKeys: String, CodingKey {
        case anchor, mate, kind, side, sample, status, span
        case mateCons = "mate_cons", mateGenome = "mate_genome"
    }
    public init(anchor: Int, mate: Int, kind: String, side: String, sample: String, status: String,
                span: Int? = nil, mateCons: MateConsHit? = nil, mateGenome: GenomePlacement? = nil) {
        self.anchor = anchor; self.mate = mate; self.kind = kind; self.side = side; self.sample = sample
        self.status = status; self.span = span; self.mateCons = mateCons; self.mateGenome = mateGenome
    }
}

public struct Disagreement: Codable, Equatable, Sendable {
    public var pos: Int
    public var model: String
    public var alt: [String: Int]
    public var cov: Int
    public init(pos: Int, model: String, alt: [String: Int], cov: Int) {
        self.pos = pos; self.model = model; self.alt = alt; self.cov = cov
    }
}

public struct Diagnostic: Codable, Equatable, Sendable {
    /// 1-based consensus site
    public var site: Int
    public var note: String
    public var base: String
    public var cons: String
    public var pos: Int
    public var observed: Bool
    public init(site: Int, note: String, base: String, cons: String, pos: Int, observed: Bool) {
        self.site = site; self.note = note; self.base = base; self.cons = cons; self.pos = pos; self.observed = observed
    }
}

/// The reconstruct JSON. When the locus is not liftable only id/patient/lift/discovery/
/// annotationClass/families/error are set. `review`, `somatic`, `annotationOverride`, `timings` are
/// per-request (not stored in the `reconstruct` blob).
public struct Reconstruction: Codable, Equatable, Sendable {
    public var id: String
    public var patient: String?
    public var lift: Lift
    public var discovery: Discovery?
    public var annotationClass: String?
    public var families: [String]
    public var error: String?
    public var seedTrim: [String: Int]?
    public var contigs: ReconContigs?
    public var alternatives: [ElementAlternative]?
    public var secondaryElements: [String]?
    public var element: ReconElement?
    /// retroviral LTR model over the insert (vector provirus / HERV-K); nil = none
    public var ltr: ReconLtr?
    public var model: ReconModel?
    public var segments: [ReconSegment]?
    public var events: [ReconEvent]?
    public var reads: [ReconRead]?
    public var pairs: [ReconPair]?
    public var coverage: [Int]?
    public var disagree: [Disagreement]?
    public var diagnostics: [Diagnostic]?
    // per-request
    public var review: Review?
    public var annotationOverride: AnnotationOverride?
    public var somatic: [String: JSONValue]?
    public var timings: [String: JSONValue]?
    enum CodingKeys: String, CodingKey {
        case id, patient, lift, discovery, families, error, contigs, alternatives, element, ltr, model, segments
        case events, reads, pairs, coverage, disagree, diagnostics, review, somatic, timings
        case annotationClass = "annotation_class", seedTrim = "seed_trim", secondaryElements = "secondary_elements"
        case annotationOverride = "annotation_override"
    }
    public init(id: String, patient: String?, lift: Lift, discovery: Discovery?, annotationClass: String?,
                families: [String]) {
        self.id = id; self.patient = patient; self.lift = lift; self.discovery = discovery
        self.annotationClass = annotationClass; self.families = families
    }

    /// The blob form: per-request fields cleared.
    public var storable: Reconstruction {
        var r = self
        r.review = nil; r.annotationOverride = nil; r.somatic = nil; r.timings = nil
        return r
    }
}
