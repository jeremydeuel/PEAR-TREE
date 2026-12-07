// LOCUS JSON (insertion_review/SPEC.md "LOCUS JSON", built by locus.py LocusBuilder.build).
import Foundation
import PTBase

/// Discovery coordinates, verbatim from the locus id (data.parse_locus_id + run assembly).
public struct Discovery: Codable, Equatable, Sendable {
    public var assembly: String
    public var contig: String
    public var start: Int
    public var end: Int
    public var gap: Int?
    public var kind: String
    public var oneSidedToken: String?
    public var tokenOn: String?
    enum CodingKeys: String, CodingKey {
        case assembly, contig, start, end, gap, kind
        case oneSidedToken = "one_sided_token", tokenOn = "token_on"
    }
    public init(assembly: String, contig: String, start: Int, end: Int, gap: Int?, kind: String,
                oneSidedToken: String?, tokenOn: String?) {
        self.assembly = assembly; self.contig = contig; self.start = start; self.end = end; self.gap = gap
        self.kind = kind; self.oneSidedToken = oneSidedToken; self.tokenOn = tokenOn
    }
    public init(_ p: ParsedLocus, assembly: String) {
        self.init(assembly: assembly, contig: p.contig, start: p.start, end: p.end, gap: p.gap, kind: p.kind,
                  oneSidedToken: p.oneSidedToken, tokenOn: p.tokenOn)
    }
}

/// hs1 lift of the locus (locus.lift_locus): 0-based half-open; contig/start/end/strand nil when unliftable.
public struct Lift: Codable, Equatable, Sendable {
    public var ok: Bool
    public var contig: String?
    public var start: Int?
    public var end: Int?
    public var strand: String?
    public var note: String
    public init(ok: Bool, contig: String?, start: Int?, end: Int?, strand: String?, note: String) {
        self.ok = ok; self.contig = contig; self.start = start; self.end = end; self.strand = strand; self.note = note
    }
}

/// `genotype`: joint.tsv + genotypes.csv summary.
public struct Genotype: Codable, Equatable, Sendable {
    public var nCarriers: Int?
    public var jointBest: String?
    public var carriers: [String]
    public var nColonies: Int?
    /// joint.tsv row minus `carriers` and the `p_*` columns; nil when no joint row.
    public var joint: [String: JSONValue]?
    /// genotypes.csv: colony -> P(carrier) (number, call string or null); nil when no row.
    public var pCarrier: [String: JSONValue]?
    enum CodingKeys: String, CodingKey {
        case carriers, joint
        case nCarriers = "n_carriers", jointBest = "joint_best", nColonies = "n_colonies", pCarrier = "p_carrier"
    }
    public init(nCarriers: Int?, jointBest: String?, carriers: [String], nColonies: Int?,
                joint: [String: JSONValue]?, pCarrier: [String: JSONValue]?) {
        self.nCarriers = nCarriers; self.jointBest = jointBest; self.carriers = carriers
        self.nColonies = nColonies; self.joint = joint; self.pCarrier = pCarrier
    }
    public init(from decoder: Decoder) throws {
        let c = try decoder.container(keyedBy: CodingKeys.self)
        // pipeline values: tolerate text ("." / "nan") where a number is expected
        func loose(_ k: CodingKeys) -> JSONValue? { (try? c.decodeIfPresent(JSONValue.self, forKey: k)) ?? nil }
        nCarriers = loose(.nCarriers)?.int
        nColonies = loose(.nColonies)?.int
        jointBest = loose(.jointBest)?.textOrNil
        carriers = try c.decodeIfPresent([String].self, forKey: .carriers) ?? []
        joint = try c.decodeIfPresent([String: JSONValue].self, forKey: .joint)
        pCarrier = try c.decodeIfPresent([String: JSONValue].self, forKey: .pCarrier)
    }
}

extension JSONValue {
    /// String for a string, display text for a number/bool, nil for null/array/object.
    var textOrNil: String? {
        switch self {
        case .string(let s): return s
        case .number, .bool: return text
        default: return nil
        }
    }
}

// MARK: - views

public struct Highlight: Codable, Equatable, Sendable {
    public var start: Int
    public var end: Int
    /// TSD | DELETION | BREAKPOINT
    public var type: String
    public var label: String
    public init(start: Int, end: Int, type: String, label: String) {
        self.start = start; self.end = end; self.type = type; self.label = label
    }
}

/// view400 junction marker: side R carries flank_end + insert_head, side L flank_start + insert_tail.
public struct Junction: Codable, Equatable, Sendable {
    public var side: String
    public var flankEnd: Int?
    public var insertHead: String?
    public var flankStart: Int?
    public var insertTail: String?
    enum CodingKeys: String, CodingKey {
        case side
        case flankEnd = "flank_end", insertHead = "insert_head", flankStart = "flank_start", insertTail = "insert_tail"
    }
    public init(side: String, flankEnd: Int? = nil, insertHead: String? = nil, flankStart: Int? = nil,
                insertTail: String? = nil) {
        self.side = side; self.flankEnd = flankEnd; self.insertHead = insertHead
        self.flankStart = flankStart; self.insertTail = insertTail
    }
}

public struct View400: Codable, Equatable, Sendable {
    public var contig: String
    public var start: Int
    public var end: Int
    public var seq: String
    public var highlights: [Highlight]
    public var rmsk: [RmskHit]
    public var junctions: [Junction]
    public init(contig: String, start: Int, end: Int, seq: String, highlights: [Highlight], rmsk: [RmskHit],
                junctions: [Junction]) {
        self.contig = contig; self.start = start; self.end = end; self.seq = seq; self.highlights = highlights
        self.rmsk = rmsk; self.junctions = junctions
    }
}

public struct View40k: Codable, Equatable, Sendable {
    public var contig: String
    public var start: Int
    public var end: Int
    public var site: Int?
    public var rmsk: [RmskHit]
    public var transcripts: [Transcript]
    public init(contig: String, start: Int, end: Int, site: Int?, rmsk: [RmskHit], transcripts: [Transcript]) {
        self.contig = contig; self.start = start; self.end = end; self.site = site; self.rmsk = rmsk
        self.transcripts = transcripts
    }
}

// MARK: - clips

/// insertionsonly.bam (`genome_hit`, has multi/qlen) or <P>.bam (`full_hit`) primary hit; strand =
/// strand of the hs1-site-forward clip.
public struct ClipGenomeHit: Codable, Equatable, Sendable {
    public var contig: String
    public var start: Int
    public var end: Int
    public var strand: String
    public var mapq: Int
    public var `as`: Int?
    public var xs: Int?
    /// "unique" | "multi (XS==AS)" | "multi (XS<AS)" (genome_hit only)
    public var multi: String?
    public var cigar: String?
    public var qlen: Int?
    /// "insertionsonly.bam" | "<P>.bam"
    public var source: String
    public init(contig: String, start: Int, end: Int, strand: String, mapq: Int, as asScore: Int?, xs: Int?,
                multi: String?, cigar: String?, qlen: Int?, source: String) {
        self.contig = contig; self.start = start; self.end = end; self.strand = strand; self.mapq = mapq
        self.as = asScore; self.xs = xs; self.multi = multi; self.cigar = cigar; self.qlen = qlen; self.source = source
    }
}

/// One map_to_window hit in a clip window (query "R clip" / "L clip" / "mate (discordant)" / "mate (clip)").
public struct WindowHit: Codable, Equatable, Sendable {
    public var query: String
    public var side: String
    public var sample: String?
    public var frag: String?
    public var start: Int
    public var end: Int
    public var strand: String
    public var identity: Double
    public var score: Int
    public var qStart: Int
    public var qEnd: Int
    public var qlen: Int
    public var secondBestScore: Int?
    enum CodingKeys: String, CodingKey {
        case query, side, sample, frag, start, end, strand, identity, score, qlen
        case qStart = "q_start", qEnd = "q_end", secondBestScore = "second_best_score"
    }
    public init(query: String, side: String, sample: String?, frag: String?, start: Int, end: Int, strand: String,
                identity: Double, score: Int, qStart: Int, qEnd: Int, qlen: Int, secondBestScore: Int?) {
        self.query = query; self.side = side; self.sample = sample; self.frag = frag; self.start = start
        self.end = end; self.strand = strand; self.identity = identity; self.score = score; self.qStart = qStart
        self.qEnd = qEnd; self.qlen = qlen; self.secondBestScore = secondBestScore
    }
}

/// 20 kb window around the clip's genome hit.
public struct ClipWindow: Codable, Equatable, Sendable {
    public var contig: String
    public var start: Int
    public var end: Int
    public var centre: Int
    public var rmsk: [RmskHit]
    public var transcripts: [Transcript]
    public var hits: [WindowHit]
    public var siteInWindow: Bool
    enum CodingKeys: String, CodingKey {
        case contig, start, end, centre, rmsk, transcripts, hits
        case siteInWindow = "site_in_window"
    }
    public init(contig: String, start: Int, end: Int, centre: Int, rmsk: [RmskHit], transcripts: [Transcript],
                hits: [WindowHit], siteInWindow: Bool) {
        self.contig = contig; self.start = start; self.end = end; self.centre = centre; self.rmsk = rmsk
        self.transcripts = transcripts; self.hits = hits; self.siteInWindow = siteInWindow
    }
}

/// `fit.local` (the local hit kept when the display fit is glocal).
public struct LocalFit: Codable, Equatable, Sendable {
    public var identity: Double
    public var qStart: Int
    public var qEnd: Int
    public var rStart: Int
    public var rEnd: Int
    public var cigar: String
    enum CodingKeys: String, CodingKey {
        case identity, cigar
        case qStart = "q_start", qEnd = "q_end", rStart = "r_start", rEnd = "r_end"
    }
    public init(identity: Double, qStart: Int, qEnd: Int, rStart: Int, rEnd: Int, cigar: String) {
        self.identity = identity; self.qStart = qStart; self.qEnd = qEnd; self.rStart = rStart; self.rEnd = rEnd
        self.cigar = cigar
    }
}

/// Clip vs its window (locus._fit / _glocal_fit). Glocal fields are nil when only the local fit exists.
public struct ClipFit: Codable, Equatable, Sendable {
    public var q: String
    public var m: String
    public var r: String
    public var rStart: Int
    public var rEnd: Int
    public var strand: String
    public var identity: Double
    public var score: Int
    public var secondBestScore: Int?
    public var cigar: String
    public var qStart: Int
    public var qEnd: Int
    public var qlen: Int
    public var local: LocalFit?
    public var glocalScore: Int?
    public var mismatches: Int?
    public var gaps: Int?
    public var mode: String?
    public var overlapsGenomeHit: Bool?
    enum CodingKeys: String, CodingKey {
        case q, m, r, strand, identity, score, cigar, qlen, local, mismatches, gaps, mode
        case rStart = "r_start", rEnd = "r_end", secondBestScore = "second_best_score", qStart = "q_start"
        case qEnd = "q_end", glocalScore = "glocal_score", overlapsGenomeHit = "overlaps_genome_hit"
    }
    public init(q: String, m: String, r: String, rStart: Int, rEnd: Int, strand: String, identity: Double,
                score: Int, secondBestScore: Int?, cigar: String, qStart: Int, qEnd: Int, qlen: Int,
                local: LocalFit? = nil, glocalScore: Int? = nil, mismatches: Int? = nil, gaps: Int? = nil,
                mode: String? = nil, overlapsGenomeHit: Bool? = nil) {
        self.q = q; self.m = m; self.r = r; self.rStart = rStart; self.rEnd = rEnd; self.strand = strand
        self.identity = identity; self.score = score; self.secondBestScore = secondBestScore; self.cigar = cigar
        self.qStart = qStart; self.qEnd = qEnd; self.qlen = qlen; self.local = local; self.glocalScore = glocalScore
        self.mismatches = mismatches; self.gaps = gaps; self.mode = mode; self.overlapsGenomeHit = overlapsGenomeHit
    }
}

/// rte.RteLibrary best_fit / fit_to result (also `consensus` inside a best fit).
/// Keys only some producers emit are Optional: best_fit adds confident/short_clip/qlen/
/// n_tied_subfamilies/consensus/alternatives/polyA (+ local/mode when glocal); fit_to adds
/// mode/mismatches/gaps/qlen/p_shuffle/n_shuffle; locus.py adds partner_side/partner_strand/strand_consistent.
public struct RteFit: Codable, Equatable, Sendable {
    public struct Local: Codable, Equatable, Sendable {
        public var identity: Double
        public var score: Int
        public var qStart: Int
        public var qEnd: Int
        public var refStart: Int
        public var refEnd: Int
        public var cigar: String
        enum CodingKeys: String, CodingKey {
            case identity, score, cigar
            case qStart = "q_start", qEnd = "q_end", refStart = "ref_start", refEnd = "ref_end"
        }
        public init(identity: Double, score: Int, qStart: Int, qEnd: Int, refStart: Int, refEnd: Int, cigar: String) {
            self.identity = identity; self.score = score; self.qStart = qStart; self.qEnd = qEnd
            self.refStart = refStart; self.refEnd = refEnd; self.cigar = cigar
        }
    }
    public struct Alternative: Codable, Equatable, Sendable {
        public var library: String
        public var name: String
        public var subfamily: String?
        public var identity: Double
        public var score: Int
        public var strand: String
        public var qcov: Double
        public var refStart: Int
        public var refEnd: Int
        enum CodingKeys: String, CodingKey {
            case library, name, subfamily, identity, score, strand, qcov
            case refStart = "ref_start", refEnd = "ref_end"
        }
        public init(library: String, name: String, subfamily: String?, identity: Double, score: Int,
                    strand: String, qcov: Double, refStart: Int, refEnd: Int) {
            self.library = library; self.name = name; self.subfamily = subfamily; self.identity = identity
            self.score = score; self.strand = strand; self.qcov = qcov; self.refStart = refStart; self.refEnd = refEnd
        }
    }
    /// rte._polya_info: `end` is "start" / "end" / "whole".
    public struct PolyA: Codable, Equatable, Sendable {
        public var base: String
        public var length: Int
        public var end: String
        public var fracSeq: Double?
        enum CodingKeys: String, CodingKey { case base, length, end, fracSeq = "frac_seq" }
        public init(base: String, length: Int, end: String, fracSeq: Double?) {
            self.base = base; self.length = length; self.end = end; self.fracSeq = fracSeq
        }
    }

    public var library: String
    public var name: String
    public var subfamily: String?
    public var family: String
    public var active: Bool
    /// library TSV row (strings), {} for consensus / polyA.
    public var info: [String: JSONValue]
    public var strand: String
    public var refStart: Int
    public var refEnd: Int
    public var refLen: Int
    public var identity: Double
    public var score: Int
    public var qStart: Int
    public var qEnd: Int
    public var qcov: Double
    public var cigar: String
    public var alignment: AlignmentText?
    public var landmarks: [Landmark]
    public var local: Local?
    public var mode: String?
    public var confident: Bool?
    public var shortClip: Bool?
    public var qlen: Int?
    public var nTiedSubfamilies: Int?
    @Indirect public var consensus: RteFit?
    public var alternatives: [Alternative]?
    public var polyA: PolyA?
    public var mismatches: Int?
    public var gaps: Int?
    public var pShuffle: Double?
    public var nShuffle: Int?
    public var partnerSide: String?
    public var partnerStrand: String?
    public var strandConsistent: Bool?
    enum CodingKeys: String, CodingKey {
        case library, name, subfamily, family, active, info, strand, identity, score, qcov, cigar, alignment
        case landmarks, local, mode, confident, qlen, consensus, alternatives, polyA, mismatches, gaps
        case refStart = "ref_start", refEnd = "ref_end", refLen = "ref_len", qStart = "q_start", qEnd = "q_end"
        case shortClip = "short_clip", nTiedSubfamilies = "n_tied_subfamilies", pShuffle = "p_shuffle"
        case nShuffle = "n_shuffle", partnerSide = "partner_side", partnerStrand = "partner_strand"
        case strandConsistent = "strand_consistent"
    }
    public init(library: String, name: String, subfamily: String?, family: String, active: Bool,
                info: [String: JSONValue] = [:], strand: String, refStart: Int, refEnd: Int, refLen: Int,
                identity: Double, score: Int, qStart: Int, qEnd: Int, qcov: Double, cigar: String,
                alignment: AlignmentText?, landmarks: [Landmark] = []) {
        self.library = library; self.name = name; self.subfamily = subfamily; self.family = family
        self.active = active; self.info = info; self.strand = strand; self.refStart = refStart
        self.refEnd = refEnd; self.refLen = refLen; self.identity = identity; self.score = score
        self.qStart = qStart; self.qEnd = qEnd; self.qcov = qcov; self.cigar = cigar; self.alignment = alignment
        self.landmarks = landmarks
    }
}

/// One clip side of the locus (`clips[]`).
public struct Clip: Codable, Equatable, Sendable {
    /// hs1 side: "R" = upstream-flank (5') junction, "L" = downstream-flank (3') junction.
    public var side: String
    public var discoverySide: String
    public var label: String
    /// hs1-site-forward insert sequence, upper case ("" when only a BAM hit exists).
    public var seq: String
    public var len: Int
    /// "evidence" | "combined" | nil
    public var source: String?
    public var nReads: Int?
    public var nFragments: Int?
    public var nIndependent: Int?
    public var nSamples: Int?
    public var polyaLen: Double?
    public var genomeHit: ClipGenomeHit?
    public var fullHit: ClipGenomeHit?
    public var window: ClipWindow?
    public var fit: ClipFit?
    public var rte: RteFit?
    public var rtePartner: RteFit?
    enum CodingKeys: String, CodingKey {
        case side, label, seq, len, source, window, fit, rte
        case discoverySide = "discovery_side", nReads = "n_reads", nFragments = "n_fragments"
        case nIndependent = "n_independent", nSamples = "n_samples", polyaLen = "polya_len"
        case genomeHit = "genome_hit", fullHit = "full_hit", rtePartner = "rte_partner"
    }
    public init(side: String, discoverySide: String, label: String, seq: String, source: String?,
                nReads: Int? = nil, nFragments: Int? = nil, nIndependent: Int? = nil, nSamples: Int? = nil,
                polyaLen: Double? = nil, genomeHit: ClipGenomeHit? = nil, fullHit: ClipGenomeHit? = nil,
                window: ClipWindow? = nil, fit: ClipFit? = nil, rte: RteFit? = nil, rtePartner: RteFit? = nil) {
        self.side = side; self.discoverySide = discoverySide; self.label = label; self.seq = seq
        self.len = seq.utf8.count; self.source = source; self.nReads = nReads; self.nFragments = nFragments
        self.nIndependent = nIndependent; self.nSamples = nSamples; self.polyaLen = polyaLen
        self.genomeHit = genomeHit; self.fullHit = fullHit; self.window = window; self.fit = fit
        self.rte = rte; self.rtePartner = rtePartner
    }
}

// MARK: - pairs

/// locus._rte_small: best RTE fit of a mate (fast mode).
public struct MateRte: Codable, Equatable, Sendable {
    public var library: String?
    public var name: String?
    public var subfamily: String?
    public var family: String?
    public var strand: String?
    public var identity: Double?
    public var qcov: Double?
    public var refStart: Int?
    public var refEnd: Int?
    public var refLen: Int?
    enum CodingKeys: String, CodingKey {
        case library, name, subfamily, family, strand, identity, qcov
        case refStart = "ref_start", refEnd = "ref_end", refLen = "ref_len"
    }
    public init(library: String?, name: String?, subfamily: String?, family: String?, strand: String?,
                identity: Double?, qcov: Double?, refStart: Int?, refEnd: Int?, refLen: Int?) {
        self.library = library; self.name = name; self.subfamily = subfamily; self.family = family
        self.strand = strand; self.identity = identity; self.qcov = qcov; self.refStart = refStart
        self.refEnd = refEnd; self.refLen = refLen
    }
    public init(_ fit: RteFit) {
        self.init(library: fit.library, name: fit.name, subfamily: fit.subfamily, family: fit.family,
                  strand: fit.strand, identity: fit.identity, qcov: fit.qcov, refStart: fit.refStart,
                  refEnd: fit.refEnd, refLen: fit.refLen)
    }
}

/// A mate's best hit in one clip window.
public struct MateWindowHit: Codable, Equatable, Sendable {
    public var clipSide: String
    public var start: Int
    public var end: Int
    public var strand: String
    public var identity: Double
    public var score: Int
    public var qStart: Int
    public var qEnd: Int
    public var qlen: Int
    enum CodingKeys: String, CodingKey {
        case start, end, strand, identity, score, qlen
        case clipSide = "clip_side", qStart = "q_start", qEnd = "q_end"
    }
    public init(clipSide: String, start: Int, end: Int, strand: String, identity: Double, score: Int,
                qStart: Int, qEnd: Int, qlen: Int) {
        self.clipSide = clipSide; self.start = start; self.end = end; self.strand = strand
        self.identity = identity; self.score = score; self.qStart = qStart; self.qEnd = qEnd; self.qlen = qlen
    }
}

/// `discordant_pairs[]` / `clip_mates[]` row (anchor DISC/CLIP read + its MATE).
public struct PairRow: Codable, Equatable, Sendable {
    public var side: String
    public var discoverySide: String
    public var sample: String
    public var frag: String
    public var anchorSeq: String
    /// reads.fa r12: an int when numeric, else the raw text.
    public var anchorR12: JSONValue
    public var mateSeq: String
    public var mateLen: Int
    public var windowHits: [MateWindowHit]
    public var mateRte: MateRte?
    /// gmap placements; absent when the locus was built without the genome index.
    public var anchorMap: GenomePlacement?
    public var mateMap: GenomePlacement?
    enum CodingKeys: String, CodingKey {
        case side, sample, frag
        case discoverySide = "discovery_side", anchorSeq = "anchor_seq", anchorR12 = "anchor_r12"
        case mateSeq = "mate_seq", mateLen = "mate_len", windowHits = "window_hits", mateRte = "mate_rte"
        case anchorMap = "anchor_map", mateMap = "mate_map"
    }
    public init(side: String, discoverySide: String, sample: String, frag: String, anchorSeq: String,
                anchorR12: JSONValue, mateSeq: String, windowHits: [MateWindowHit] = [], mateRte: MateRte? = nil,
                anchorMap: GenomePlacement? = nil, mateMap: GenomePlacement? = nil) {
        self.side = side; self.discoverySide = discoverySide; self.sample = sample; self.frag = frag
        self.anchorSeq = anchorSeq; self.anchorR12 = anchorR12; self.mateSeq = mateSeq
        self.mateLen = mateSeq.utf8.count; self.windowHits = windowHits; self.mateRte = mateRte
        self.anchorMap = anchorMap; self.mateMap = mateMap
    }
}

/// gmap.clusters(): unique placements away from the site, clustered within 2 kb.
public struct MapCluster: Codable, Equatable, Sendable {
    public var contig: String
    public var start: Int
    public var end: Int
    public var n: Int
    public var strands: [String: Int]
    public var sides: [String: Int]
    public var samples: Int
    public init(contig: String, start: Int, end: Int, n: Int, strands: [String: Int], sides: [String: Int], samples: Int) {
        self.contig = contig; self.start = start; self.end = end; self.n = n; self.strands = strands
        self.sides = sides; self.samples = samples
    }
}

/// LOCUS JSON `genome_map`.
public struct GenomeMapInfo: Codable, Equatable, Sendable {
    public var state: String
    public var error: String?
    public var uniqueMapq: Int
    public var siteBp: Int
    public var mateClusters: [MapCluster]
    public var clipMateClusters: [MapCluster]
    enum CodingKeys: String, CodingKey {
        case state, error
        case uniqueMapq = "unique_mapq", siteBp = "site_bp", mateClusters = "mate_clusters"
        case clipMateClusters = "clip_mate_clusters"
    }
    public init(state: String, error: String?, uniqueMapq: Int = 20, siteBp: Int = 1000,
                mateClusters: [MapCluster], clipMateClusters: [MapCluster]) {
        self.state = state; self.error = error; self.uniqueMapq = uniqueMapq; self.siteBp = siteBp
        self.mateClusters = mateClusters; self.clipMateClusters = clipMateClusters
    }
}

public struct MatesTotal: Codable, Equatable, Sendable {
    public var discordantPairs: Int
    public var clipMates: Int
    public var shownCap: Int
    enum CodingKeys: String, CodingKey {
        case discordantPairs = "discordant_pairs", clipMates = "clip_mates", shownCap = "shown_cap"
    }
    public init(discordantPairs: Int, clipMates: Int, shownCap: Int = 200) {
        self.discordantPairs = discordantPairs; self.clipMates = clipMates; self.shownCap = shownCap
    }
}

// MARK: - LocusDetail

/// The LOCUS JSON. The document's `detail` blob holds it WITHOUT the per-request fields
/// (`prevId nextId index total review annotationOverride somatic timings` are nil there; the app
/// fills them from the `loci` / `reviews` tables at display time — see `withRequestFields`).
public struct LocusDetail: Codable, Equatable, Sendable {
    public var id: String
    public var patient: String
    public var discovery: Discovery
    public var lift: Lift
    /// annotated.csv row (every column); {} when the locus is not annotated.
    public var annotation: [String: JSONValue]
    public var annotated: Bool
    public var genotype: Genotype
    public var view400: View400?
    public var view40k: View40k?
    public var clips: [Clip]
    public var discordantPairs: [PairRow]
    public var clipMates: [PairRow]
    public var genomeMap: GenomeMapInfo?
    public var matesTotal: MatesTotal
    /// "<hs1 side>:<ROLE>" -> number of reads, e.g. "R:CLIP".
    public var readsSummary: [String: Int]
    // per-request (not stored in the blob)
    public var prevId: String?
    public var nextId: String?
    public var index: Int?
    public var total: Int?
    public var review: Review?
    public var annotationOverride: AnnotationOverride?
    /// somatic xlsx row (all columns).
    public var somatic: [String: JSONValue]?
    public var timings: [String: JSONValue]?
    enum CodingKeys: String, CodingKey {
        case id, patient, discovery, lift, annotation, annotated, genotype, view400, view40k, clips
        case index, total, review, somatic, timings
        case discordantPairs = "discordant_pairs", clipMates = "clip_mates", genomeMap = "genome_map"
        case matesTotal = "mates_total", readsSummary = "reads_summary", prevId = "prev_id", nextId = "next_id"
        case annotationOverride = "annotation_override"
    }
    public init(id: String, patient: String, discovery: Discovery, lift: Lift, annotation: [String: JSONValue],
                annotated: Bool, genotype: Genotype, view400: View400?, view40k: View40k?, clips: [Clip],
                discordantPairs: [PairRow], clipMates: [PairRow], genomeMap: GenomeMapInfo?,
                matesTotal: MatesTotal, readsSummary: [String: Int]) {
        self.id = id; self.patient = patient; self.discovery = discovery; self.lift = lift
        self.annotation = annotation; self.annotated = annotated; self.genotype = genotype
        self.view400 = view400; self.view40k = view40k; self.clips = clips; self.discordantPairs = discordantPairs
        self.clipMates = clipMates; self.genomeMap = genomeMap; self.matesTotal = matesTotal
        self.readsSummary = readsSummary
    }

    /// The blob form: per-request fields cleared.
    public var storable: LocusDetail {
        var d = self
        d.prevId = nil; d.nextId = nil; d.index = nil; d.total = nil; d.review = nil
        d.annotationOverride = nil; d.somatic = nil; d.timings = nil
        return d
    }

    /// The display form (what server.get_locus adds to the cached build).
    public func withRequestFields(prevId: String?, nextId: String?, index: Int?, total: Int?, review: Review?,
                                  annotationOverride: AnnotationOverride, somatic: [String: JSONValue]?) -> LocusDetail {
        var d = self
        d.prevId = prevId; d.nextId = nextId; d.index = index; d.total = total
        d.review = review ?? .unreviewed; d.annotationOverride = annotationOverride; d.somatic = somatic
        return d
    }

    public func clip(_ side: String) -> Clip? { clips.first { $0.side == side } }
}
