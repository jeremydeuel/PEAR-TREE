// PTRules — evidence, configuration and result types.
import Foundation

/// The rules this module reproduces (pinned annotator commit + Swift port revision). Stored in
/// the document's `re_rules`; a change re-runs `Reclassifier`.
// "+svaTPRT": locus_class promotes to SVA only at tprt_call TPRT (pipeline branch
// sva-rte-tprt-only, fe5414e). "+artefactTPRT": an annotate `artefact` is overridden only by a TPRT
// verdict (rte-lowcomplexity 8dae610). Changing this string makes documents re-classify.
public let rulesVersion = "annotate_v2@9edde22+svaTPRT+artefactTPRT+swift1"

/// Where an evidence item came from, so the UI can explain why a re-classification differs from
/// the pipeline: `pipeline` = read from the run's own files (combined.txt.gz, annotated.csv.gz,
/// evidence/splice sidecars, the farm's bowtie2 remaps); `app` = acquired by this app at import
/// (Smith-Waterman element fits, minimap2 placements on hs1 + rmsk / exon lookups, reference
/// windows from a local 2bit, reconstruction).
public enum EvidenceSource: String, Codable, Sendable, Equatable {
    case pipeline, app
}

// MARK: - Evidence items

/// A Dfam (nhmmscan / dfamscan.pl) hit on one clip — `annotate_v2.Dfam_Annotation`.
///
/// Fields the rules read: `model` (prefix tests `Alu`/`SVA`/`L1HS`/`L1PA`, substring `L1`, first
/// three characters), `bits` (SVA dominance vs Alu, `sva_min_bits`; best GT hit per query),
/// `strand` (`+`/`-`), `hmmStart`/`hmmEnd`/`modelLength` (printed, L1 5' extent), `aliStart`/
/// `aliEnd` (1-based query coordinates on the UNPADDED, upper-cased clip, used by the flank-leak
/// test). dfamscan.pl reports `aliStart > aliEnd` for `-` strand hits; keep that convention (it
/// makes the flank-leak test inert for `-` hits, exactly as in the pipeline).
/// `approximate` = true for a hit converted from a Smith-Waterman fit (see `DfamHit.fromSmithWaterman`).
public struct DfamHit: Codable, Sendable, Equatable {
    public var model: String
    public var bits: Double
    public var hmmStart: Int
    public var hmmEnd: Int
    public var strand: String
    public var aliStart: Int
    public var aliEnd: Int
    public var modelLength: Int
    public var source: EvidenceSource
    public var approximate: Bool?

    public init(model: String, bits: Double, hmmStart: Int, hmmEnd: Int, strand: String,
                aliStart: Int, aliEnd: Int, modelLength: Int, source: EvidenceSource, approximate: Bool? = nil) {
        self.model = model; self.bits = bits; self.hmmStart = hmmStart; self.hmmEnd = hmmEnd
        self.strand = strand; self.aliStart = aliStart; self.aliEnd = aliEnd
        self.modelLength = modelLength; self.source = source; self.approximate = approximate
    }

    /// `Dfam_Annotation.is_active`.
    public var isActive: Bool {
        model.hasPrefix("L1HS") || model.hasPrefix("L1PA") || model.hasPrefix("Alu") || model.hasPrefix("SVA")
    }

    /// `Dfam_Annotation.__str__` — appears verbatim in conclusions.
    public var description: String { "\(model) \(strand) (\(hmmStart)-\(hmmEnd)|\(modelLength))" }
}

/// A RepeatMasker record near a clip placement — `annotate_v2.RepeatMasker_Annotation`.
/// `repClass` is the part of the rmsk class before the first `/`, `repFamily` the rest (nil when
/// the class has no `/`; Python then stores the class as a one-element LIST, which never equals a
/// class name in membership tests and prints as `['Simple_repeat']` — reproduced from
/// `repFamily == nil`).
public struct RmskHit: Codable, Sendable, Equatable {
    public var repName: String
    public var repClass: String
    public var repFamily: String?
    public var strand: String
    public var source: EvidenceSource

    public init(repName: String, repClass: String, repFamily: String?, strand: String, source: EvidenceSource) {
        self.repName = repName; self.repClass = repClass; self.repFamily = repFamily
        self.strand = strand; self.source = source
    }

    /// Parses an rmsk class column (`SINE/Alu`, `LINE/L1`, `Simple_repeat`) like the Python.
    public init(repName: String, classColumn: String, strand: String, source: EvidenceSource) {
        let parts = classColumn.split(separator: "/", maxSplits: 1, omittingEmptySubsequences: false)
        self.init(repName: repName, repClass: String(parts[0]),
                  repFamily: parts.count == 2 ? String(parts[1]) : nil,
                  strand: strand == "C" ? "-" : strand, source: source)
    }

    /// `getattr(r, 'repClass')` as a member of a tuple of class names (list-valued never matches).
    var classForMembership: String? { repFamily == nil ? nil : repClass }

    /// `RepeatMasker_Annotation.__str__`.
    public var description: String {
        "\(repName)|\(repFamily ?? "None")|\(repFamily == nil ? Py.reprList1(repClass) : repClass)|\(strand)"
    }
}

/// One clip remap (`left_maps` / `right_maps` tuple `(pos, qual, rmsks, strand)`).
/// `pos` = `"<contig>:<pos><strand>"` in the REMAP genome (hs1), at the junction-near end of the
/// placement (start of a right clip mapped forward / a left clip mapped reverse, else the end;
/// 0-based `reference_start` / exclusive `reference_end` as pysam reports them). `mapq` nil =
/// unknown (Python `None`: every MAPQ-gated rule skips it). `rmsk` = the records `get_rmsk`
/// returns at that position (see `RmskSelect.pipelineWindow`).
public struct ClipMap: Codable, Sendable, Equatable {
    public var pos: String
    public var mapq: Int?
    public var strand: String
    public var rmsk: [RmskHit]
    public var source: EvidenceSource

    public init(pos: String, mapq: Int?, strand: String, rmsk: [RmskHit], source: EvidenceSource) {
        self.pos = pos; self.mapq = mapq; self.strand = strand; self.rmsk = rmsk; self.source = source
    }
}

/// A partial (bowtie2 `--local`) placement of a clip: `(contig, ref_start, strand, qcov, mapq)`.
public struct LocalMap: Codable, Sendable, Equatable {
    public var contig: String
    public var pos: Int
    public var strand: String
    public var qcov: Int
    public var mapq: Int?
    public var source: EvidenceSource

    public init(contig: String, pos: Int, strand: String, qcov: Int, mapq: Int?, source: EvidenceSource) {
        self.contig = contig; self.pos = pos; self.strand = strand; self.qcov = qcov; self.mapq = mapq; self.source = source
    }
}

/// An exon overlapping a clip placement (`left_exons` / `right_exons`: `(gene, start, end)`).
public struct ExonHit: Codable, Sendable, Equatable {
    public var gene: String
    public var start: Int
    public var end: Int
    public var source: EvidenceSource

    public init(gene: String, start: Int, end: Int, source: EvidenceSource) {
        self.gene = gene; self.start = start; self.end = end; self.source = source
    }
}

/// A discovery splice-hallmark row (`<combined>.splice.tsv`: insertion gene side n_exons).
public struct SpliceHit: Codable, Sendable, Equatable {
    public var gene: String
    public var side: String
    public var nExons: Int
    public var source: EvidenceSource

    public init(gene: String, side: String, nExons: Int, source: EvidenceSource) {
        self.gene = gene; self.side = side; self.nExons = nExons; self.source = source
    }
}

/// A Dfam hit on a genotyping-read query (`gt_dfams` tuple `(side, query index, hit)`).
public struct GtDfamHit: Codable, Sendable, Equatable {
    public var side: String          // "left" | "right"
    public var query: Int
    public var hit: DfamHit

    public init(side: String, query: Int, hit: DfamHit) { self.side = side; self.query = query; self.hit = hit }
}

/// One remap → discovery lift-over answer (`pyliftover.convert_coordinate(contig, pos, strand)[0]`).
/// `strand` of the query is the map's strand, or `+` when that is empty (Python `strand or '+'`).
public struct LiftEntry: Codable, Sendable, Equatable {
    public struct Lifted: Codable, Sendable, Equatable {
        public var contig: String
        public var pos: Int
        public var strand: String
        public init(contig: String, pos: Int, strand: String) { self.contig = contig; self.pos = pos; self.strand = strand }
    }
    public var contig: String
    public var pos: Int
    public var strand: String
    /// nil = the chain has no counterpart (the partner is dropped, as in the Python).
    public var result: Lifted?

    public init(contig: String, pos: Int, strand: String, result: Lifted?) {
        self.contig = contig; self.pos = pos; self.strand = strand; self.result = result
    }
}

/// The remap → discovery chain (`combine_insertions.bowtie2_index2_lo`) as pre-resolved answers.
public struct RemapLift: Codable, Sendable, Equatable {
    public var lifts: [LiftEntry]
    public var source: EvidenceSource
    public init(lifts: [LiftEntry], source: EvidenceSource) { self.lifts = lifts; self.source = source }
}

/// One discovery-genome fetch `genome.fetch(contig, start, end)` and its answer (as
/// `tools/rte/genome.TwoBitGenome.fetch`: chr-prefix tolerant contig, bounds clamped to
/// [0, contig length), '' for an unknown contig / empty range; case is ignored by the rules).
public struct RefWindow: Codable, Sendable, Equatable {
    public var contig: String
    public var start: Int
    public var end: Int
    public var seq: String
    public init(contig: String, start: Int, end: Int, seq: String) {
        self.contig = contig; self.start = start; self.end = end; self.seq = seq
    }
}

/// The site in hs1 coordinates (`RuleEvidence.hs1Site`).
public struct Hs1Site: Codable, Sendable, Equatable {
    public var contig: String
    public var start: Int
    public var end: Int
    public init(contig: String, start: Int, end: Int) { self.contig = contig; self.start = start; self.end = end }
}

/// The discovery genome (`CONFIG['annotate']['genome_2bit']`) as pre-fetched windows.
public struct DiscoveryGenome: Codable, Sendable, Equatable {
    public var windows: [RefWindow]
    public var source: EvidenceSource
    public init(windows: [RefWindow], source: EvidenceSource) { self.windows = windows; self.source = source }
}

/// One gene of the insertion-SITE gene model (`GeneModel`, `build_gene_model.py` track): its
/// exon intervals (0-based half-open, on the DISCOVERY genome; merged here like `_load`).
public struct SiteGene: Codable, Sendable, Equatable {
    public var name: String
    public var strand: String
    public var exons: [[Int]]           // [[start, end], ...]
    public init(name: String, strand: String, exons: [[Int]]) { self.name = name; self.strand = strand; self.exons = exons }
}

/// The tools/rte record of a locus (annotated.csv RTE columns): what `tools/rte/locus_class.py`
/// reads. `detail` = the `rte_detail` column parsed as `k=v;k=v` (values keep their text).
public struct RteRecordEvidence: Codable, Sendable, Equatable {
    public var element: String
    public var structure: String
    public var tags: [String]
    public var consensus: String
    public var tprtCall: String
    public var detail: [String: RteDetailValue]
    public var source: EvidenceSource

    public init(element: String, structure: String, tags: [String], consensus: String, tprtCall: String,
                detail: [String: RteDetailValue], source: EvidenceSource) {
        self.element = element; self.structure = structure; self.tags = tags; self.consensus = consensus
        self.tprtCall = tprtCall; self.detail = detail; self.source = source
    }

    /// From the annotated.csv row: `element`, `structure`, `tags` (comma list, `.` = none),
    /// `tprt_call`, `rte_detail` (`k=v;...`, `.` = none; `consensus=` there is the record's consensus).
    public init(element: String, structure: String, tagsColumn: String, tprtCall: String, detailColumn: String,
                source: EvidenceSource = .pipeline) {
        var d: [String: RteDetailValue] = [:]
        if detailColumn != "." && !detailColumn.isEmpty {
            for kv in detailColumn.split(separator: ";", omittingEmptySubsequences: true) {
                let p = kv.split(separator: "=", maxSplits: 1, omittingEmptySubsequences: false)
                d[String(p[0])] = RteDetailValue(text: p.count == 2 ? String(p[1]) : "")
            }
        }
        self.init(element: element, structure: structure,
                  tags: tagsColumn == "." || tagsColumn.isEmpty ? [] : tagsColumn.split(separator: ",").map(String.init),
                  consensus: d["consensus"]?.text ?? "", tprtCall: tprtCall, detail: d, source: source)
    }
}

/// A value of `RteRecord.detail`: its `str()` text plus the Python truthiness the rules test
/// (`d.get(k)` truthy; `d.get(k) not in (None, "")`). Parsed CSV values are strings, for which
/// both follow from the text; the gold harness also carries ints (0 is falsy but not empty).
public struct RteDetailValue: Codable, Sendable, Equatable {
    public var text: String
    public var truthy: Bool
    public var noneOrEmpty: Bool
    public init(text: String) { self.text = text; truthy = !text.isEmpty; noneOrEmpty = text.isEmpty }
    public init(text: String, truthy: Bool, noneOrEmpty: Bool) { self.text = text; self.truthy = truthy; self.noneOrEmpty = noneOrEmpty }
}

/// A tools/rte library source (`resources/rte_library/transduction_sources.tsv` / `active.tsv`
/// row), as its raw TSV fields (`element_class`, `class`, `band_published`, `band`, `l1base_id`,
/// `intact_id`, `alt_id`, `hs1_chrom`, `hs1_start`, `hs1_end`, `hs1_strand`, `strand`,
/// `flank_3p`, `flank_3p_len`, `flank_3p_genome`, ...).
public struct RteSource: Codable, Sendable, Equatable {
    public var id: String
    public var fields: [String: String]
    public init(id: String, fields: [String: String]) { self.id = id; self.fields = fields }
}

/// A precomputed `flank_source_at(lib, contig, pos, assembly)` answer for one candidate templated
/// source coordinate (see `RuleEvidence.templatedSourceCandidates`).
public struct FlankHit: Codable, Sendable, Equatable {
    public var contig: String
    public var pos: Int
    public var sourceId: String?       // nil = no source flank there
    public var offset: Int?
    public init(contig: String, pos: Int, sourceId: String?, offset: Int?) {
        self.contig = contig; self.pos = pos; self.sourceId = sourceId; self.offset = offset
    }
}

/// tools/rte evidence of a locus. Present (non-nil) only when the run's annotate step ran tools/rte
/// AND produced records (annotated.csv carries the RTE columns): `VariantAnnotationContainer
/// .locus_class` is then consulted; nil = exactly `element_class(conclusion)`.
public struct RteEvidence: Codable, Sendable, Equatable {
    /// nil = no record for this locus (the row's RTE columns are all `.`).
    public var record: RteRecordEvidence?
    /// Library metadata of every source id the record or the flank hits name (missing = not in the
    /// library: the class / label then fall back to the id, like the Python with `src = None`).
    public var sources: [RteSource]
    /// `flank_source_at` answers for `templatedSourceCandidates()`; a missing coordinate = None.
    public var templatedFlankHits: [FlankHit]
    public init(record: RteRecordEvidence?, sources: [RteSource], templatedFlankHits: [FlankHit]) {
        self.record = record; self.sources = sources; self.templatedFlankHits = templatedFlankHits
    }
}

// MARK: - RuleEvidence

/// Everything an `annotate_v2.Insertion` holds when `conclusion()` runs, with every lazily
/// fetched resource PRE-FETCHED, so classification is pure.
///
/// Contract for the worker who FILLS it (`PTLocus.RuleEvidenceBuilder`). Coordinates: the title
/// is on the DISCOVERY genome (GRCh38 `chr1` or GRCh37 `1`); clip maps, local maps, rmsk and exon
/// hits are on the REMAP genome (hs1). Every item carries `source`.
///
/// - `title`: `contig:start-end` exactly as in combined.txt.gz (start > end is legal: a deletion
///   at the site). A title that does not parse disables every SV / site rule (as in Python).
/// - `leftSeq` / `rightSeq`: the combined.txt.gz junction sequences WITH CASE (`@<title>:L` /
///   `:R`; '' for a missing side). Left = `insert|FLANK`, right = `FLANK|insert`.
/// - `evidenceLeft` / `evidenceRight`: insertions.evidence.tsv.gz `clip_consensus` for side
///   LEFT/RIGHT, stripped of `.` (Python `.strip(".")`), '' when absent.
/// - `leftDfams` / `rightDfams`: the Dfam hits of the clip `_insert_clips()` gives (pipeline:
///   only model NAMES survive in annotated.csv `left_dfam`/`right_dfam`, so a faithful re-run
///   needs app-side fits). For an SW element fit use `DfamHit.fromSmithWaterman` (approximation).
///   `flankLeakDemoted`: true when these lists already went through `demote_flank_leak_dfams`
///   (pipeline values; gold snapshots); false (app fits) → `classify` demotes first, as
///   annotate_v2 does between `read_dfam` and `conclusion`.
/// - `leftMaps` / `rightMaps`: clip remaps (`ClipMap`). The farm's bowtie2 hits (all records of
///   the clip, primary AND secondary, MAPQ as reported) are the pipeline source; annotated.csv
///   `left_map`/`right_map` only keeps the sorted distinct `pos` strings (truncated to 80 chars, no
///   MAPQ, no rmsk) — usable with `mapq: nil, rmsk: []`. App minimap2 placements of the clip on
///   hs1 may stand in (MAPQ scales differ: bowtie2 uniques are 23-42, minimap2 60). rmsk: as
///   `read_rmsk` only LINE/SINE/LTR records with a `class/family` column and strand +/- are
///   loaded, then `get_rmsk` picks those near the position (`RmskSelect.pipelineWindow`).
/// - `leftExons` / `rightExons`: `get_exon(pos, pad=100)` hits of each map (only if an exon track
///   was configured; the deployed config has none → []). App: hs1 exon lookups.
/// - `leftLocalMaps` / `rightLocalMaps`: bowtie2 `--local` placements (`sv_local_remap`); [] when
///   that pass did not run. `qcov` = aligned query length.
/// - `spliceHits`: `<combined>.splice.tsv` rows of this title.
/// - `reciprocalPartner`: set by `linkReciprocalTranslocations` over the whole run (nil before).
/// - `exonJunctionProven`: tools/rte exon-exon junction proof (nil = not evaluated).
/// - `gtQueries`, `gtDfams`, `gtLeftMaps`, `gtRightMaps`: genotyping-read queries
///   (`gtQueryCandidate`/`gtSelect` over genotype_reads.fa.gz GT_* reads) and their Dfam hits /
///   remaps; 0 / [] when the file is absent.
/// - `remapLift`: nil = no chain configured (identity: remap coordinates are compared as they
///   are). Otherwise one `LiftEntry` per `liftQueries()` item (hs1 → discovery lift; the
///   `strand` result flips on a reverse chain block); a missing entry = no counterpart.
/// - `discoveryGenome`: nil = no `genome_2bit` (the micro-inversion and balanced-breakpoint
///   rules are inert); otherwise one `RefWindow` per `refQueries(config:)` item (fetch AFTER
///   `remapLift` is filled: the balanced windows sit around lifted partner positions). A missing
///   window reads as '' (as a failing fetch does).
/// - `siteGenes`: nil = no `gene_model` (no `[site: ...]` note; the deployed config has none).
///   Otherwise every gene of the title's contig whose body lies within `promoter_up` of the
///   title midpoint (a superset is fine: the candidate filter is re-applied).
/// - `rte`: see `RteEvidence` (annotated.csv RTE columns + library metadata).
/// - `nIns`, `nWt`, `nArt`: display only (annotated.csv `n_ins n_wt n_art`).
public struct RuleEvidence: Codable, Sendable, Equatable {
    public var title: String
    public var leftSeq: String
    public var rightSeq: String
    public var evidenceLeft: String
    public var evidenceRight: String
    public var nIns: Int
    public var nWt: Int
    public var nArt: Int
    public var leftDfams: [DfamHit]
    public var rightDfams: [DfamHit]
    public var flankLeakDemoted: Bool
    public var leftMaps: [ClipMap]
    public var rightMaps: [ClipMap]
    public var leftLocalMaps: [LocalMap]
    public var rightLocalMaps: [LocalMap]
    public var leftExons: [ExonHit]
    public var rightExons: [ExonHit]
    public var spliceHits: [SpliceHit]
    public var reciprocalPartner: String?
    public var exonJunctionProven: Bool?
    public var gtQueries: Int
    public var gtDfams: [GtDfamHit]
    public var gtLeftMaps: [ClipMap]
    public var gtRightMaps: [ClipMap]
    public var remapLift: RemapLift?
    public var discoveryGenome: DiscoveryGenome?
    /// App only (not annotate_v2): non-nil = no discovery-genome 2bit is available locally, so the
    /// balanced-breakpoint test runs in hs1 space instead: this is the site lifted to hs1 (same strand),
    /// the clip remaps are used UNLIFTED, and `discoveryGenome` holds hs1 windows around them (and no
    /// micro-inversion window). Partner coordinates in the conclusion are then hs1.
    public var hs1Site: Hs1Site?
    public var siteGenes: [SiteGene]?
    public var rte: RteEvidence?
    /// Source of the scalar fields (`leftSeq`, `rightSeq`, `evidenceLeft`, `evidenceRight`, ...).
    public var provenance: [String: EvidenceSource]

    public init(title: String, leftSeq: String, rightSeq: String) {
        self.title = title; self.leftSeq = leftSeq; self.rightSeq = rightSeq
        evidenceLeft = ""; evidenceRight = ""; nIns = 0; nWt = 0; nArt = 0
        leftDfams = []; rightDfams = []; flankLeakDemoted = false
        leftMaps = []; rightMaps = []; leftLocalMaps = []; rightLocalMaps = []
        leftExons = []; rightExons = []; spliceHits = []
        reciprocalPartner = nil; exonJunctionProven = nil
        gtQueries = 0; gtDfams = []; gtLeftMaps = []; gtRightMaps = []
        remapLift = nil; discoveryGenome = nil; hs1Site = nil; siteGenes = nil; rte = nil
        provenance = ["leftSeq": .pipeline, "rightSeq": .pipeline]
    }

    private enum CodingKeys: String, CodingKey {
        case title, leftSeq, rightSeq, evidenceLeft, evidenceRight, nIns, nWt, nArt, leftDfams, rightDfams,
             flankLeakDemoted, leftMaps, rightMaps, leftLocalMaps, rightLocalMaps, leftExons, rightExons,
             spliceHits, reciprocalPartner, exonJunctionProven, gtQueries, gtDfams, gtLeftMaps, gtRightMaps,
             remapLift, discoveryGenome, hs1Site, siteGenes, rte, provenance
    }

    /// Tolerant decoding: every key but `title`/`leftSeq`/`rightSeq` may be omitted (empty / nil / 0).
    public init(from decoder: Decoder) throws {
        let c = try decoder.container(keyedBy: CodingKeys.self)
        title = try c.decode(String.self, forKey: .title)
        leftSeq = try c.decode(String.self, forKey: .leftSeq)
        rightSeq = try c.decode(String.self, forKey: .rightSeq)
        evidenceLeft = try c.decodeIfPresent(String.self, forKey: .evidenceLeft) ?? ""
        evidenceRight = try c.decodeIfPresent(String.self, forKey: .evidenceRight) ?? ""
        nIns = try c.decodeIfPresent(Int.self, forKey: .nIns) ?? 0
        nWt = try c.decodeIfPresent(Int.self, forKey: .nWt) ?? 0
        nArt = try c.decodeIfPresent(Int.self, forKey: .nArt) ?? 0
        leftDfams = try c.decodeIfPresent([DfamHit].self, forKey: .leftDfams) ?? []
        rightDfams = try c.decodeIfPresent([DfamHit].self, forKey: .rightDfams) ?? []
        flankLeakDemoted = try c.decodeIfPresent(Bool.self, forKey: .flankLeakDemoted) ?? false
        leftMaps = try c.decodeIfPresent([ClipMap].self, forKey: .leftMaps) ?? []
        rightMaps = try c.decodeIfPresent([ClipMap].self, forKey: .rightMaps) ?? []
        leftLocalMaps = try c.decodeIfPresent([LocalMap].self, forKey: .leftLocalMaps) ?? []
        rightLocalMaps = try c.decodeIfPresent([LocalMap].self, forKey: .rightLocalMaps) ?? []
        leftExons = try c.decodeIfPresent([ExonHit].self, forKey: .leftExons) ?? []
        rightExons = try c.decodeIfPresent([ExonHit].self, forKey: .rightExons) ?? []
        spliceHits = try c.decodeIfPresent([SpliceHit].self, forKey: .spliceHits) ?? []
        reciprocalPartner = try c.decodeIfPresent(String.self, forKey: .reciprocalPartner)
        exonJunctionProven = try c.decodeIfPresent(Bool.self, forKey: .exonJunctionProven)
        gtQueries = try c.decodeIfPresent(Int.self, forKey: .gtQueries) ?? 0
        gtDfams = try c.decodeIfPresent([GtDfamHit].self, forKey: .gtDfams) ?? []
        gtLeftMaps = try c.decodeIfPresent([ClipMap].self, forKey: .gtLeftMaps) ?? []
        gtRightMaps = try c.decodeIfPresent([ClipMap].self, forKey: .gtRightMaps) ?? []
        remapLift = try c.decodeIfPresent(RemapLift.self, forKey: .remapLift)
        discoveryGenome = try c.decodeIfPresent(DiscoveryGenome.self, forKey: .discoveryGenome)
        hs1Site = try c.decodeIfPresent(Hs1Site.self, forKey: .hs1Site)
        siteGenes = try c.decodeIfPresent([SiteGene].self, forKey: .siteGenes)
        rte = try c.decodeIfPresent(RteEvidence.self, forKey: .rte)
        provenance = try c.decodeIfPresent([String: EvidenceSource].self, forKey: .provenance) ?? [:]
    }
}

// MARK: - Result

/// The insertion-site annotation tuple of `GeneModel.annotate` (region, gene, strand, text).
public struct SiteAnnotation: Codable, Sendable, Equatable {
    public var region: String
    public var gene: String
    public var strand: String
    public var text: String
}

/// Result of `classify`. `cls` / `conclusion` are what annotate_v2 writes to the table (`class`,
/// `conclusion`, i.e. after `locus_class` and its `; RTE: ...` note); `coreConclusion` is
/// `Insertion.conclusion()` and `elementClass` its `element_class`.
public struct Classification: Codable, Sendable, Equatable {
    public var cls: String
    public var conclusion: String
    public var notes: [String]
    public var rulesVersion: String
    public var coreConclusion: String
    public var elementClass: String
    public var hasLeftPolyA: Bool
    public var hasRightPolyA: Bool
    /// `Insertion._partner_conflict()` (table column `partner_conflict`), nil = '.'.
    public var partnerConflict: String?
    /// `Insertion.gt_core` ('' when no genotyping-read queries).
    public var gtCore: String
    /// `site()` (nil = no gene model or no parseable title).
    public var site: SiteAnnotation?
    /// annotate_v2.py line of the `return` that produced `_conclusion_no_site()` / the first
    /// `_element_conclusion()` call (nil when not reached) — "which branch fired".
    public var noSiteBranchLine: Int?
    public var elementBranchLine: Int?
    /// Dfam hits removed by the flank-leak demotion inside `classify` (when evidence was not yet demoted).
    public var demotedDfams: [String]
}
