// PTRules — every CONFIG['annotate'][...] key the rules read, with the Python default
// (`CONFIG['annotate'].get(key, default)` at 9edde22). The deployed cluster/config.py.grch38.tprt
// sets only polya_min_len = 12 and require_polya_hallmark = False among these (both equal to the
// code defaults), so `.default` is the deployed behaviour. JSON keys are the Python key names.
import Foundation

public struct RuleConfig: Codable, Sendable, Equatable {
    // poly-A / RTE family calls
    public var polyaMinLen = 12                       // polya_min_len
    public var requirePolyaHallmark = false           // require_polya_hallmark
    public var svaMinBits = 5.0                       // sva_min_bits
    public var pseudogeneRequireExonJunction = false  // pseudogene_require_exon_junction (None = off)
    // distal SV partner (additive [SV:] note / non-RTE SV flag)
    public var svMinMapq = 30                         // sv_min_mapq
    public var svMinDistance = 1000                   // sv_min_distance
    public var svClipMinLen = 25                      // sv_clip_min_len
    public var svClipMinEntropy = 1.9                 // sv_clip_min_entropy
    public var svClipMaxAt = 0.72                     // sv_clip_max_at
    // uncharacterised complex insertion
    public var complexInsMinLen = 20                  // complex_ins_min_len
    public var complexInsMinEntropy = 1.6             // complex_ins_min_entropy
    // reference-free duplication / microsatellite
    public var strMinRun = 14                         // str_min_run
    public var dupMinMatch = 18                       // dup_min_match
    public var dupMinEntropy = 1.7                    // dup_min_entropy
    // plain local SV (clips = reference across the breakpoint)
    public var svAdjMinClip = 8                       // sv_adj_min_clip
    public var svAdjMinTotal = 15                     // sv_adj_min_total
    public var svAdjMaxMicrohomology = 10             // sv_adj_max_microhomology
    public var svAdjMaxSeam = 6                       // sv_adj_max_seam (also the balanced-SV seam)
    public var svAdjEndTrim = 2                       // sv_adj_end_trim
    public var svAdjMinEntropy = 1.2                  // sv_adj_min_entropy
    // balanced breakpoint SV
    public var svBalanced = true                      // sv_balanced
    public var svBalMinClip = 25                      // sv_bal_min_clip
    public var svBalProbe = 60                        // sv_bal_probe
    public var svBalMinMapq = 0                       // sv_bal_min_mapq
    public var svBalMinEntropy = 1.5                  // sv_bal_min_entropy
    public var svBalMaxMismatch = 0.04                // sv_bal_max_mismatch
    public var svBalMaxLoss = 100                     // sv_bal_max_loss
    public var svBalMaxDup = 20                       // sv_bal_max_dup
    public var svBalWindow = 600                      // sv_bal_window
    public var svBalFlankNear = 50                    // sv_bal_flank_near
    public var svBalFlankNearMatch = 10               // sv_bal_flank_near_match
    public var svBalFlankMatch = 14                   // sv_bal_flank_match
    // flank-leak Dfam demotion
    public var flankleakMin = 30                      // flankleak_min
    // two unrelated unique partners
    public var partnerClipMinLen = 25                 // partner_clip_min_len
    public var partnerClipMinEntropy = 1.5            // partner_clip_min_entropy
    public var partnerClipMaxAt = 0.8                 // partner_clip_max_at
    public var partnerMaxSpan = 10000                 // partner_max_span
    // --local split remap
    public var localMinMapq = 20                      // local_min_mapq
    public var localMinQcov = 20                      // local_min_qcov
    // genotyping reads (gt_core)
    public var gtCoreMinLen = 30                      // gt_core_min_len
    public var gtCoreMaxQueries = 20                  // gt_core_max_queries
    public var gtCoreMinSupport = 2                   // gt_core_min_support
    // tools/rte locus_class
    public var rteRemapAssembly = "hs1"               // rte_remap_assembly
    // insertion-site gene model windows (GeneModel(path, CONFIG['annotate']))
    public var spliceDonorWindow = 6                  // splice_donor_window
    public var spliceAcceptorWindow = 3               // splice_acceptor_window
    public var splicePptWindow = 17                   // splice_ppt_window
    public var spliceBranchWindow = 45                // splice_branch_window
    public var promoterCoreUp = 250                   // promoter_core_up
    public var promoterCoreDown = 250                 // promoter_core_down
    public var promoterUp = 2000                      // promoter_up
    public var promoterDown = 500                     // promoter_down
    // builder-side (Dfam query padding of short clips; not read by classify)
    public var dfamPadLen = 50                        // dfam_pad_len
    public var dfamPadMinLen = 30                     // dfam_pad_min_len
    public var dfamPadMaxPolyaFrac = 0.9              // dfam_pad_max_polya_frac

    public static let `default` = RuleConfig()

    public init() {}

    enum CodingKeys: String, CodingKey, CaseIterable {
        case polyaMinLen = "polya_min_len", requirePolyaHallmark = "require_polya_hallmark"
        case svaMinBits = "sva_min_bits", pseudogeneRequireExonJunction = "pseudogene_require_exon_junction"
        case svMinMapq = "sv_min_mapq", svMinDistance = "sv_min_distance", svClipMinLen = "sv_clip_min_len"
        case svClipMinEntropy = "sv_clip_min_entropy", svClipMaxAt = "sv_clip_max_at"
        case complexInsMinLen = "complex_ins_min_len", complexInsMinEntropy = "complex_ins_min_entropy"
        case strMinRun = "str_min_run", dupMinMatch = "dup_min_match", dupMinEntropy = "dup_min_entropy"
        case svAdjMinClip = "sv_adj_min_clip", svAdjMinTotal = "sv_adj_min_total"
        case svAdjMaxMicrohomology = "sv_adj_max_microhomology", svAdjMaxSeam = "sv_adj_max_seam"
        case svAdjEndTrim = "sv_adj_end_trim", svAdjMinEntropy = "sv_adj_min_entropy"
        case svBalanced = "sv_balanced", svBalMinClip = "sv_bal_min_clip", svBalProbe = "sv_bal_probe"
        case svBalMinMapq = "sv_bal_min_mapq", svBalMinEntropy = "sv_bal_min_entropy"
        case svBalMaxMismatch = "sv_bal_max_mismatch", svBalMaxLoss = "sv_bal_max_loss", svBalMaxDup = "sv_bal_max_dup"
        case svBalWindow = "sv_bal_window", svBalFlankNear = "sv_bal_flank_near"
        case svBalFlankNearMatch = "sv_bal_flank_near_match", svBalFlankMatch = "sv_bal_flank_match"
        case flankleakMin = "flankleak_min"
        case partnerClipMinLen = "partner_clip_min_len", partnerClipMinEntropy = "partner_clip_min_entropy"
        case partnerClipMaxAt = "partner_clip_max_at", partnerMaxSpan = "partner_max_span"
        case localMinMapq = "local_min_mapq", localMinQcov = "local_min_qcov"
        case gtCoreMinLen = "gt_core_min_len", gtCoreMaxQueries = "gt_core_max_queries"
        case gtCoreMinSupport = "gt_core_min_support", rteRemapAssembly = "rte_remap_assembly"
        case spliceDonorWindow = "splice_donor_window", spliceAcceptorWindow = "splice_acceptor_window"
        case splicePptWindow = "splice_ppt_window", spliceBranchWindow = "splice_branch_window"
        case promoterCoreUp = "promoter_core_up", promoterCoreDown = "promoter_core_down"
        case promoterUp = "promoter_up", promoterDown = "promoter_down"
        case dfamPadLen = "dfam_pad_len", dfamPadMinLen = "dfam_pad_min_len"
        case dfamPadMaxPolyaFrac = "dfam_pad_max_polya_frac"
    }

    /// Missing keys keep the Python default (a partial CONFIG['annotate'] dict decodes).
    public init(from decoder: Decoder) throws {
        let c = try decoder.container(keyedBy: CodingKeys.self)
        func i(_ k: CodingKeys, _ d: Int) throws -> Int { try c.decodeIfPresent(Int.self, forKey: k) ?? d }
        func f(_ k: CodingKeys, _ d: Double) throws -> Double { try c.decodeIfPresent(Double.self, forKey: k) ?? d }
        func b(_ k: CodingKeys, _ d: Bool) throws -> Bool { try c.decodeIfPresent(Bool.self, forKey: k) ?? d }
        let d = RuleConfig()
        polyaMinLen = try i(.polyaMinLen, d.polyaMinLen)
        requirePolyaHallmark = try b(.requirePolyaHallmark, d.requirePolyaHallmark)
        svaMinBits = try f(.svaMinBits, d.svaMinBits)
        pseudogeneRequireExonJunction = try b(.pseudogeneRequireExonJunction, d.pseudogeneRequireExonJunction)
        svMinMapq = try i(.svMinMapq, d.svMinMapq); svMinDistance = try i(.svMinDistance, d.svMinDistance)
        svClipMinLen = try i(.svClipMinLen, d.svClipMinLen); svClipMinEntropy = try f(.svClipMinEntropy, d.svClipMinEntropy)
        svClipMaxAt = try f(.svClipMaxAt, d.svClipMaxAt)
        complexInsMinLen = try i(.complexInsMinLen, d.complexInsMinLen)
        complexInsMinEntropy = try f(.complexInsMinEntropy, d.complexInsMinEntropy)
        strMinRun = try i(.strMinRun, d.strMinRun); dupMinMatch = try i(.dupMinMatch, d.dupMinMatch)
        dupMinEntropy = try f(.dupMinEntropy, d.dupMinEntropy)
        svAdjMinClip = try i(.svAdjMinClip, d.svAdjMinClip); svAdjMinTotal = try i(.svAdjMinTotal, d.svAdjMinTotal)
        svAdjMaxMicrohomology = try i(.svAdjMaxMicrohomology, d.svAdjMaxMicrohomology)
        svAdjMaxSeam = try i(.svAdjMaxSeam, d.svAdjMaxSeam); svAdjEndTrim = try i(.svAdjEndTrim, d.svAdjEndTrim)
        svAdjMinEntropy = try f(.svAdjMinEntropy, d.svAdjMinEntropy)
        svBalanced = try b(.svBalanced, d.svBalanced); svBalMinClip = try i(.svBalMinClip, d.svBalMinClip)
        svBalProbe = try i(.svBalProbe, d.svBalProbe); svBalMinMapq = try i(.svBalMinMapq, d.svBalMinMapq)
        svBalMinEntropy = try f(.svBalMinEntropy, d.svBalMinEntropy)
        svBalMaxMismatch = try f(.svBalMaxMismatch, d.svBalMaxMismatch)
        svBalMaxLoss = try i(.svBalMaxLoss, d.svBalMaxLoss); svBalMaxDup = try i(.svBalMaxDup, d.svBalMaxDup)
        svBalWindow = try i(.svBalWindow, d.svBalWindow); svBalFlankNear = try i(.svBalFlankNear, d.svBalFlankNear)
        svBalFlankNearMatch = try i(.svBalFlankNearMatch, d.svBalFlankNearMatch)
        svBalFlankMatch = try i(.svBalFlankMatch, d.svBalFlankMatch)
        flankleakMin = try i(.flankleakMin, d.flankleakMin)
        partnerClipMinLen = try i(.partnerClipMinLen, d.partnerClipMinLen)
        partnerClipMinEntropy = try f(.partnerClipMinEntropy, d.partnerClipMinEntropy)
        partnerClipMaxAt = try f(.partnerClipMaxAt, d.partnerClipMaxAt)
        partnerMaxSpan = try i(.partnerMaxSpan, d.partnerMaxSpan)
        localMinMapq = try i(.localMinMapq, d.localMinMapq); localMinQcov = try i(.localMinQcov, d.localMinQcov)
        gtCoreMinLen = try i(.gtCoreMinLen, d.gtCoreMinLen); gtCoreMaxQueries = try i(.gtCoreMaxQueries, d.gtCoreMaxQueries)
        gtCoreMinSupport = try i(.gtCoreMinSupport, d.gtCoreMinSupport)
        rteRemapAssembly = try c.decodeIfPresent(String.self, forKey: .rteRemapAssembly) ?? d.rteRemapAssembly
        spliceDonorWindow = try i(.spliceDonorWindow, d.spliceDonorWindow)
        spliceAcceptorWindow = try i(.spliceAcceptorWindow, d.spliceAcceptorWindow)
        splicePptWindow = try i(.splicePptWindow, d.splicePptWindow)
        spliceBranchWindow = try i(.spliceBranchWindow, d.spliceBranchWindow)
        promoterCoreUp = try i(.promoterCoreUp, d.promoterCoreUp); promoterCoreDown = try i(.promoterCoreDown, d.promoterCoreDown)
        promoterUp = try i(.promoterUp, d.promoterUp); promoterDown = try i(.promoterDown, d.promoterDown)
        dfamPadLen = try i(.dfamPadLen, d.dfamPadLen); dfamPadMinLen = try i(.dfamPadMinLen, d.dfamPadMinLen)
        dfamPadMaxPolyaFrac = try f(.dfamPadMaxPolyaFrac, d.dfamPadMaxPolyaFrac)
    }
}
