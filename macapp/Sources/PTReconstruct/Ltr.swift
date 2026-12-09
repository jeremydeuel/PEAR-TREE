// Retroviral LTR overlay — the app's own addition to reconstruct.py (which knows only the TPRT
// elements L1 / Alu / SVA and therefore draws a provirus insert as one unexplained block).
//
// `ltr_models.fa` (tools/rte_library/build_ltr_models.py) holds the LTR models:
//   LTR_LENTI_SIN  the self-inactivating lentiviral vector LTR of the gene-therapy donors,
//   LTR5_HS / LTR5A / LTR5B  the HERV-K (HML-2) LTRs.
// The overlay is deliberately NOT part of the element choice (`consensusEntries`): an SVA's 3' end is
// HERV-K-LTR-derived (SINE-R), so letting an LTR model compete for the element would re-label real SVA
// insertions. Instead the LTR is chained only over the parts of the insert the chosen element and the
// poly-A runs leave unexplained, and its hits become their own `ltr` segments.
import Foundation
import PTAlign
import PTModels

/// aligned insert bases a model must explain before it is reported
let LTR_MIN_BP = 40
/// per-segment identity floor (the vector LTR is a clone: real hits are >= 0.97; HML-2 copies diverge)
let LTR_MIN_ID = 0.85

struct LtrEntry {
    let cons: ConsEntry
    let family: String
    let label: String
    var name: String { cons.name }
    var len: Int { cons.len }
}

func ltrLabel(family: String, name: String) -> String {
    let internalPart = name.lowercased().hasSuffix("_int") || !name.uppercased().hasPrefix("LTR")
        && ["ETNERV", "MMERVK10C"].contains(where: { name.uppercased().hasPrefix($0) })
    switch family {
    case "lentivirus": return name.uppercased().contains("SIN") ? "lentiviral vector LTR (self-inactivating)"
                                                                : "lentiviral vector LTR"
    case "HIV1": return "HIV-1 LTR (provirus)"
    case "HERVK": return "HERV-K (HML-2) LTR"
    case "IAP": return internalPart ? "IAP provirus (internal)" : "IAP LTR"
    case "ETn": return internalPart ? "ETn / MusD provirus (internal)" : "ETn / MusD LTR"
    case "ERVK": return internalPart ? "MMERVK10C provirus (internal)" : "MMERVK10C LTR"
    case "MuLV": return internalPart ? "MuLV provirus (internal)" : "MuLV LTR"
    default: return "retroviral LTR"
    }
}

/// The models offered for a run: `species=any` (HIV-1, the lentiviral vector) always, plus the models
/// of the run's own species (HERV-K for human, IAP / ETn / MMERVK10C / MuLV for mouse).
func ltrEntries(_ lib: RteLibrary, species: RteSpecies = .human) -> [LtrEntry] {
    lib.ltrModels.filter { $0.species.offered(to: species) }.map {
        LtrEntry(cons: ConsEntry(name: $0.name, family: "LTR:" + $0.family, ref: $0.ref, landmarks: []),
                 family: $0.family, label: ltrLabel(family: $0.family, name: $0.name))
    }
}

/// The best LTR model over the pieces, chained only where `explained` (element chains + poly-A) leaves
/// room. nil when no model clears LTR_MIN_BP.
func ltrOverlayChains(_ pieces: [Bytes], explained: [[(Int, Int)]], models: [LtrEntry])
    -> (entry: LtrEntry, chains: [[ChainSeg]], info: ReconLtr)? {
    var best: (LtrEntry, [[ChainSeg]], Int, Double)? = nil      // entry, chains, aligned, identity
    for m in models {
        var ch: [[ChainSeg]] = []
        var aligned = 0, scoreSum = 0
        var idSum = 0.0
        for (k, p) in pieces.enumerated() {
            let segs = chain(p, m.cons, masked: explained[k]).filter { $0.identity >= LTR_MIN_ID }
            for s in segs {
                aligned += s.qEnd - s.qStart
                scoreSum += s.score
                idSum += s.identity * Double(s.qEnd - s.qStart)
            }
            ch.append(segs)
        }
        if aligned < LTR_MIN_BP { continue }
        let ident = pyRound(idSum / Double(max(1, aligned)), 4)
        if best == nil || scoreSum > bestScore(best!) { best = (m, ch, aligned, ident) }
    }
    guard let (m, ch, aligned, ident) = best else { return nil }
    var strands = Set<String>()
    var wp = 0, wm = 0
    for segs in ch {
        for s in segs {
            strands.insert(s.strand)
            if s.strand == "+" { wp += s.qEnd - s.qStart } else { wm += s.qEnd - s.qStart }
        }
    }
    let strand: String? = strands.count == 1 ? strands.first : (wp == wm ? nil : (wp > wm ? "+" : "-"))
    let info = ReconLtr(name: m.name, family: m.family, len: m.len, strand: strand, aligned: aligned,
                        identity: ident, label: m.label)
    return (m, ch, info)
}

/// total chain score of a candidate (ranking key; ties go to the earlier model in the file)
private func bestScore(_ c: (LtrEntry, [[ChainSeg]], Int, Double)) -> Int {
    c.1.reduce(0) { $0 + $1.reduce(0) { $0 + $1.score } }
}

// MARK: - rescan of stored reconstructions

/// Runs the LTR overlay over insert sequences alone, without re-importing a run: the same models and
/// thresholds as `prepare`, applied to the junction contigs a document already holds. Used by
/// `ptreview ltr-scan` so a document can be checked after the models change.
public struct LtrScanner {
    let models: [LtrEntry]
    public init(library: RteLibrary, species: RteSpecies = .human) {
        models = ltrEntries(library, species: species)
    }
    public init(libDir: URL, species: RteSpecies = .human) throws {
        self.init(library: try RteLibrary(libDir: libDir), species: species)
    }
    public var isEmpty: Bool { models.isEmpty }
    public var names: [String] { models.map(\.name) }

    /// The best LTR model over these insert pieces (poly-A runs masked), nil = none clears the floor.
    /// `beating`: insert bases the chosen TPRT element already explains — as in `prepare`, an LTR is
    /// reported only when it explains MORE than the element (an SVA's 3' SINE-R is HERV-K-LTR-derived).
    public func scan(_ inserts: [String], beating elementAligned: Int = 0) -> ReconLtr? {
        let pieces = inserts.filter { !$0.isEmpty }.map { upper(bytes($0)) }
        if pieces.isEmpty { return nil }
        let masks = pieces.map { p in polyaRuns(p).map { ($0.0, $0.1) } }
        guard let hit = ltrOverlayChains(pieces, explained: masks, models: models)?.info,
              hit.aligned > elementAligned else { return nil }
        return hit
    }

    /// Insert bases the stored reconstruction's element segments explain (the `beating` argument).
    public static func elementAligned(_ r: Reconstruction) -> Int {
        (r.segments ?? []).filter { $0.type == "element" && $0.secondary != true && $0.observed != false }
            .reduce(0) { $0 + $1.end - $1.start }
    }
}
