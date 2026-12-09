// PTRules — port of `annotate_v2.Insertion` (tools/annotate_v2.py @ 9edde22, lines 287-1930).
//
// Method names mirror the Python (`_sv_subtype` -> svSubtype, ...) and every branch keeps the
// Python order; the line numbers of the `return` sites of `_conclusion_no_site` and
// `_element_conclusion` are recorded so parity tests (and the UI) can name the branch that fired.
// Junction strings are bytes; their CASE is data (UPPER = aligned to the reference, lower = clipped).
import Foundation

final class InsertionRules {
    typealias Hit = DfamHit

    let cfg: RuleConfig
    let title: String
    let leftSeq: Bytes
    let rightSeq: Bytes
    let evidenceLeft: Bytes
    let evidenceRight: Bytes
    var leftDfams: [Hit]
    var rightDfams: [Hit]
    var leftMaps: [ClipMap]
    var rightMaps: [ClipMap]
    let leftLocalMaps: [LocalMap]
    let rightLocalMaps: [LocalMap]
    let leftExons: [ExonHit]
    let rightExons: [ExonHit]
    let spliceHits: [SpliceHit]
    var reciprocalPartner: String?
    let exonJunctionProven: Bool?
    let gtQueries: Int
    let gtDfams: [GtDfamHit]
    let gtLeftMaps: [ClipMap]
    let gtRightMaps: [ClipMap]
    var gtCore = ""
    // pre-fetched resources
    let liftConfigured: Bool
    let lifts: [String: LiftEntry.Lifted?]
    let genomeAvailable: Bool
    let hs1Site: Hs1Site?
    let windows: [String: String]
    let siteGenes: [SiteGene]?
    // branch trace
    var noSiteLine: Int?
    var elementLine: Int?
    private var tracingElement = true

    init(_ e: RuleEvidence, _ cfg: RuleConfig) {
        self.cfg = cfg
        title = e.title
        leftSeq = bytes(e.leftSeq); rightSeq = bytes(e.rightSeq)
        evidenceLeft = bytes(e.evidenceLeft); evidenceRight = bytes(e.evidenceRight)
        leftDfams = e.leftDfams; rightDfams = e.rightDfams
        leftMaps = e.leftMaps; rightMaps = e.rightMaps
        leftLocalMaps = e.leftLocalMaps; rightLocalMaps = e.rightLocalMaps
        leftExons = e.leftExons; rightExons = e.rightExons
        spliceHits = e.spliceHits
        reciprocalPartner = e.reciprocalPartner
        exonJunctionProven = e.exonJunctionProven
        gtQueries = e.gtQueries; gtDfams = e.gtDfams; gtLeftMaps = e.gtLeftMaps; gtRightMaps = e.gtRightMaps
        liftConfigured = e.remapLift != nil
        var l: [String: LiftEntry.Lifted?] = [:]
        for x in e.remapLift?.lifts ?? [] { l[Self.liftKey(x.contig, x.pos, x.strand)] = .some(x.result) }
        lifts = l
        genomeAvailable = e.discoveryGenome != nil
        hs1Site = e.hs1Site
        var w: [String: String] = [:]
        for x in e.discoveryGenome?.windows ?? [] { w[Self.windowKey(x.contig, x.start, x.end)] = x.seq }
        windows = w
        siteGenes = e.siteGenes
    }

    static func liftKey(_ c: String, _ p: Int, _ s: String) -> String { "\(c)\t\(p)\t\(s)" }
    static func windowKey(_ c: String, _ s: Int, _ e: Int) -> String { "\(c)\t\(s)\t\(e)" }

    // MARK: poly-A (UPPER aligned, lower clipped: a{N}[ACGT] / [ACGT]t{N} flush to the aligned part)

    func hasRightPolyA() -> Bool { Py.hasRightPolyA(rightSeq, cfg.polyaMinLen) }
    func hasLeftPolyA() -> Bool { Py.hasLeftPolyA(leftSeq, cfg.polyaMinLen) }

    // MARK: proviral LTR termini
    // An integrated provirus always presents an LTR terminus AT the junction; an unanchored match
    // is worthless (a 9-12-mer hits Alus everywhere), so the probe is anchored at the insert
    // boundary with _LTR_SHIFT bp of slack for junction microhomology.

    static let ltrU3_5p = bytes("TGGAAGGGCTAATTCACTCCCAA")
    static let ltrU5_3p = bytes("TGTGACTCTGGTAACTAGAGATCCCTCAGACCCTTTTAGTCAGTGTGGAAAATCTCTAGCA")
    static let ltrR_5p = bytes("GGTCTCTCTGGTTAGACCAGAT")
    static let ltrAnchorBp = 20, ltrMaxMM = 2, ltrShift = 3, ltrSinMaxU3Bp = 120
    static let ltrU3Ext = bytes("TGGAAGGGCTAATTCACTCCCAAAGAAGACAAGATCTGCTTTTTGCCTGTACTGGGTCTCT")
    static let ltrMaxNibble = 25

    /// `_insert_part`: the inserted (lower-case) part, preferring the evidence clip_consensus.
    func insertPart(_ side: Character) -> Bytes {
        let seq: Bytes = side == "L" ? (evidenceLeft.isEmpty ? leftSeq : evidenceLeft)
                                     : (evidenceRight.isEmpty ? rightSeq : evidenceRight)
        if seq.isEmpty { return [] }
        if side == "L" {
            let end = seq.firstIndex(where: Py.isUpper) ?? seq.count
            return Array(seq[..<end])
        }
        let start = seq.firstIndex(where: Py.isLower) ?? seq.count
        return Array(seq[start...])
    }

    typealias LtrHit = (name: String, strand: String, mm: Int, resected: Int)

    func ltrTerminus(_ side: Character) -> LtrHit? {
        let ins = Py.upper(insertPart(side))
        let L = Self.ltrAnchorBp
        if ins.count < L { return nil }
        let zone = side == "L" ? Py.slice(ins, -(L + Self.ltrShift), nil) : Py.slice(ins, nil, L + Self.ltrShift)
        var best: LtrHit? = nil
        for (name, term) in [("U3", Self.ltrU3_5p), ("U5", Self.ltrU5_3p)] {
            for (strand, probe) in [("+", term), ("-", Py.rc(term))] {
                for win in [Py.slice(probe, nil, L), Py.slice(probe, -L, nil)] {
                    if zone.count - L + 1 <= 0 { continue }
                    for i in 0..<(zone.count - L + 1) {
                        let mm = Py.mismatches(zone[i..<(i + L)], win)
                        if mm <= Self.ltrMaxMM && (best == nil || mm < best!.mm) {
                            best = (name, strand, mm, 0)
                        }
                    }
                }
            }
        }
        return best ?? ltrTerminusResected(side)
    }

    /// Resected (nibbled) terminus: orientation-aware, smallest resection that fits.
    func ltrTerminusResected(_ side: Character) -> LtrHit? {
        let ins = Py.upper(insertPart(side))
        let L = Self.ltrAnchorBp
        if ins.count < L { return nil }
        let cands: [(String, String, Bytes)] = side == "L"
            ? [("U3", "-", Py.rc(Self.ltrU3Ext)), ("U5", "+", Self.ltrU5_3p)]
            : [("U3", "+", Self.ltrU3Ext), ("U5", "-", Py.rc(Self.ltrU5_3p))]
        let seg = side == "L" ? Py.slice(ins, -L, nil) : Py.slice(ins, nil, L)
        var best: LtrHit? = nil
        for (name, strand, seq) in cands {
            for n in 1...Self.ltrMaxNibble {
                if seq.count - n < L { break }
                let win = side == "L" ? Py.slice(Py.slice(seq, nil, seq.count - n), -L, nil)
                                      : Py.slice(Py.slice(seq, n, nil), nil, L)
                let mm = Py.mismatches(seg, win)
                if mm <= Self.ltrMaxMM && (best == nil || (n, mm) < (best!.resected, best!.mm)) {
                    best = (name, strand, mm, n)
                }
            }
        }
        return best
    }

    // MARK: HERV-K (HML-2) LTR termini
    // Same anchored-terminus logic as the lentiviral probes above, against the HML-2 LTRs. The probes
    // are the first / last `ltrAnchorBp + 6` bp of the LTR5_Hs / LTR5A / LTR5B models in
    // resources/rte_library/ltr_models.fa (tools/rte_library/build_ltr_models.py; PTRules cannot link
    // PTAlign, so they are inlined — PTRulesTests.testHervkProbesMatchTheLibrary pins them to the file).
    // An HML-2 LTR is a solo LTR or a provirus terminus: it ends in the retroviral TG…CA, has no
    // poly-A and no TPRT hallmark, which is what separates it from the SVA whose 3' SINE-R is
    // HERV-K-LTR-derived — that SINE-R never presents an LTR TERMINUS at the junction.
    static let hervkTermini: [(String, Bytes, Bytes)] = [
        ("LTR5_Hs", bytes("TGTGGGGAAAAGCAAGAGAGATCAGA"), bytes("GTGTGTAGGGGCAACCCACCCCTACA")),
        ("LTR5A", bytes("TGTAGGGAAAAGAAAGAGAGATCAGA"), bytes("GTGTGGAGGGGCAGGCCACCCCTTCA")),
        ("LTR5B", bytes("TGTAGGGAAAAGAAAGAGAGATCAGA"), bytes("AGGTGTGGAGGGGCTGGCCCCCTTCA")),
    ]

    /// The HML-2 LTR terminus at one junction, anchored at the insert boundary (as `ltrTerminus`).
    /// `name` = "5'" (LTR start, TG…) or "3'" (LTR end, …CA) of the matching model.
    func hervkTerminus(_ side: Character) -> LtrHit? {
        let ins = Py.upper(insertPart(side))
        let L = Self.ltrAnchorBp
        if ins.count < L { return nil }
        let zone = side == "L" ? Py.slice(ins, -(L + Self.ltrShift), nil) : Py.slice(ins, nil, L + Self.ltrShift)
        var best: LtrHit? = nil
        for (model, fivep, threep) in Self.hervkTermini {
            for (end, term) in [("5'", fivep), ("3'", threep)] {
                for (strand, probe) in [("+", term), ("-", Py.rc(term))] {
                    for win in [Py.slice(probe, nil, L), Py.slice(probe, -L, nil)] {
                        if zone.count - L + 1 <= 0 { continue }
                        for i in 0..<(zone.count - L + 1) {
                            let mm = Py.mismatches(zone[i..<(i + L)], win)
                            if mm <= Self.ltrMaxMM && (best == nil || mm < best!.mm) {
                                best = ("\(model) \(end)", strand, mm, 0)
                            }
                        }
                    }
                }
            }
        }
        return best
    }

    // MARK: mouse ERV (IAP / ETn-MusD / MMERVK10C / MuLV) LTR termini
    // The mouse counterpart of `hervkTermini`: the active, insertionally polymorphic mouse ERVs
    // integrate as a provirus, so they present an LTR terminus at the junction and carry no poly-A /
    // TSD hallmark. Probes = the first / last 26 bp of the LTR models in
    // resources/rte_library/ltr_models_mouse.fa (tools/rte_library/build_mouse_models.py; PTRules
    // cannot link PTAlign, so they are inlined and LtrRuleTests pins them to the file). Not gated on
    // the run's species: a 26-bp probe anchored at the junction with <= 2 mismatches does not hit a
    // human insert by chance, and like the HML-2 rule this one fires only where nothing else
    // identified the insert.
    // (model, family, 5' terminus, 3' terminus)
    static let mouseErvTermini: [(String, String, Bytes, Bytes)] = [
        ("IAPLTR1_Mm", "IAP", bytes("TGTTGGGAGCCGCGCCCACATTCGCC"), bytes("CGGTCGTGAGAACGCGTCTAATAACA")),
        ("IAPLTR1a_Mm", "IAP", bytes("TGTTGGGAGCCGCGCCCACATTCGCC"), bytes("CGGGCGTGAGAACGCGTCTAATAACA")),
        ("IAPLTR2_Mm", "IAP", bytes("TGTGGGGAGCCGCCCCCACATTCGCC"), bytes("GGCCGGTCGCGAGAACGCGTGTAAGA")),
        ("RLTRETN_Mm", "ETn", bytes("TGTAGTCTCCCCTCCCCCAGCCTGAA"), bytes("TTGTGGTCTGCTGGCCGGACACAACA")),
        ("RLTR10C", "ERVK", bytes("TGTGGGAAGCCACATGTGCCGTTGCA"), bytes("CTTGCTGGCCANGTCGAGCGCGCGCA")),
        ("RLTR4_Mm", "MuLV", bytes("TGAAAGACCCCACCATNAGGCTTAGC"), bytes("TGACTACCCACCTCGGGGGTCTTTCA")),
    ]

    /// The mouse-ERV LTR terminus at one junction, anchored at the insert boundary (as `ltrTerminus`).
    /// `name` = "<model> 5'" / "<model> 3'"; the family is returned separately for the conclusion text.
    func mouseErvTerminus(_ side: Character) -> (hit: LtrHit, family: String)? {
        let ins = Py.upper(insertPart(side))
        let L = Self.ltrAnchorBp
        if ins.count < L { return nil }
        let zone = side == "L" ? Py.slice(ins, -(L + Self.ltrShift), nil) : Py.slice(ins, nil, L + Self.ltrShift)
        var best: (LtrHit, String)? = nil
        for (model, family, fivep, threep) in Self.mouseErvTermini {
            for (end, term) in [("5'", fivep), ("3'", threep)] {
                for (strand, probe) in [("+", term), ("-", Py.rc(term))] {
                    for win in [Py.slice(probe, nil, L), Py.slice(probe, -L, nil)] {
                        if zone.count - L + 1 <= 0 { continue }
                        for i in 0..<(zone.count - L + 1) {
                            let mm = Py.mismatches(zone[i..<(i + L)], win)
                            if mm <= Self.ltrMaxMM && (best == nil || mm < best!.0.mm) {
                                best = ((("\(model) \(end)"), strand, mm, 0), family)
                            }
                        }
                    }
                }
            }
        }
        return best
    }

    /// `mouse ERV LTR (...)`: an integrated mouse ERV LTR terminus at a junction. Same gates as
    /// `hervkConclusion` — no poly-A hallmark (that would mean a TPRT element) and the lentiviral /
    /// HML-2 probes take precedence where they also hit.
    func mouseErvConclusion() -> String? {
        if hasLeftPolyA() || hasRightPolyA() { return nil }
        var hits: [(Character, LtrHit, String)] = []
        for s in ["L", "R"] as [Character] { if let h = mouseErvTerminus(s) { hits.append((s, h.hit, h.family)) } }
        if hits.isEmpty { return nil }
        let strands = Set(hits.map { $0.1.strand })
        let families = Array(Set(hits.map { $0.2 })).sorted()
        let bits = hits.map { (s, h, _) -> String in
            "\(s == "L" ? "left" : "right") \(h.name)\(h.strand)" + (h.mm != 0 ? " (\(h.mm) mm)" : "")
        }.joined(separator: ", ")
        let n = hits.count == 2 ? "both junctions" : "one junction"
        let orient = strands.count == 1 ? ", provirus \(strands.first!)" : ""
        return "mouse ERV LTR (\(families.joined(separator: "/")); \(n): \(bits)\(orient))"
    }

    /// `HERV-K (HML-2) LTR (...)`: an integrated HML-2 LTR terminus at a junction. Reported only when
    /// the lentiviral probes do NOT hit (a vector is the more specific call) and no poly-A hallmark is
    /// present (a poly-A at the junction means a TPRT element — SVA's SINE-R, not an LTR integration).
    func hervkConclusion() -> String? {
        if hasLeftPolyA() || hasRightPolyA() { return nil }
        var hits: [(Character, LtrHit)] = []
        for s in ["L", "R"] as [Character] { if let h = hervkTerminus(s) { hits.append((s, h)) } }
        if hits.isEmpty { return nil }
        let strands = Set(hits.map { $0.1.strand })
        let bits = hits.map { (s, h) -> String in
            "\(s == "L" ? "left" : "right") \(h.name)\(h.strand)" + (h.mm != 0 ? " (\(h.mm) mm)" : "")
        }.joined(separator: ", ")
        let n = hits.count == 2 ? "both junctions" : "one junction"
        let orient = strands.count == 1 ? ", provirus \(strands.first!)" : ""
        return "HERV-K (HML-2) LTR (\(n): \(bits)\(orient))"
    }

    enum U3State { case none, intact, deleted, conflict }

    /// `_ltr_u3_intact`: both LTRs of one provirus share a structure, so disagreeing junctions
    /// signal pooled sources (contamination) rather than an integration.
    func ltrU3Intact() -> U3State {
        var seen = Set<Bool>()
        for side in ["L", "R"] as [Character] {
            let ins = Py.upper(insertPart(side))
            if ins.isEmpty { continue }
            for s in [ins, Py.rc(ins)] {
                let i = Py.find(s, Array(Self.ltrU3_5p[0..<18]))
                if i < 0 { continue }
                let j = Py.find(s, Array(Self.ltrR_5p[0..<16]), from: i)
                if j < 0 { continue }
                seen.insert((j - i) > Self.ltrSinMaxU3Bp)
                break
            }
        }
        if seen.count > 1 { return .conflict }
        guard let v = seen.first else { return .none }
        return v ? .intact : .deleted
    }

    func provirusConclusion() -> String? {
        var hits: [(Character, LtrHit)] = []
        for s in ["L", "R"] as [Character] { if let h = ltrTerminus(s) { hits.append((s, h)) } }
        if hits.isEmpty { return nil }
        let strands = Set(hits.map { $0.1.strand })
        let bits = hits.map { (s, h) -> String in
            "\(s == "L" ? "left" : "right") \(h.name)\(h.strand)"
                + (h.mm != 0 ? " (\(h.mm) mm)" : "")
                + (h.resected != 0 ? " (resected \(h.resected) bp)" : "")
        }.joined(separator: ", ")
        let kind: String
        switch ltrU3Intact() {
        case .conflict: kind = "U3 structure conflicts between junctions, likely contamination"
        case .deleted: kind = "lentiviral vector, U3-deleted (SIN)"
        case .intact: kind = "U3 intact, not a SIN vector"
        case .none: kind = "U3 not covered"
        }
        let n = hits.count == 2 ? "both junctions" : "one junction"
        let orient = strands.count == 1 ? ", provirus \(strands.first!)" : ""
        return "proviral LTR (\(kind); \(n): \(bits)\(orient))"
    }

    // MARK: SVA composite element
    // SVA's Alu-like region makes a real SVA score an Alu model and its poly-A may sit on either
    // junction; the (CCCTCT)n hexamer tandem is SVA-specific (Alu/L1 lack it).

    static let svaHexTandem = [bytes("CCCTCTCCCTCT"), bytes("AGAGGGAGAGGG")]
    static let svaHexAny = [bytes("CCCTCT"), bytes("AGAGGG")]

    static func bestBits(_ dfams: [Hit], _ prefix: String) -> Double? {
        dfams.filter { $0.model.hasPrefix(prefix) }.map(\.bits).max()
    }

    func svaConclusion() -> String? {
        let svaL = Self.bestBits(leftDfams, "SVA"), svaR = Self.bestBits(rightDfams, "SVA")
        let aluL = Self.bestBits(leftDfams, "Alu"), aluR = Self.bestBits(rightDfams, "Alu")
        let floor = cfg.svaMinBits
        var domSide: String? = nil
        for (sv, al, side) in [(svaL, aluL, "left"), (svaR, aluR, "right")] {
            if let sv = sv, sv >= floor, al == nil || sv >= al! { domSide = side; break }
        }
        let svaDominant = domSide != nil
        let svaBoth = (svaL ?? 0) > 0 && svaL != nil && (svaR ?? 0) > 0 && svaR != nil
        let lu = Py.upper(leftSeq), ru = Py.upper(rightSeq)
        let hexTandem = Self.svaHexTandem.contains { Py.contains(lu, $0) } || Self.svaHexTandem.contains { Py.contains(ru, $0) }
        let hexAny = Self.svaHexAny.contains { Py.contains(lu, $0) } || Self.svaHexAny.contains { Py.contains(ru, $0) }
        let polyA = hasLeftPolyA() || hasRightPolyA()
        let hallmark = polyA || svaBoth
        let fire: Bool
        if cfg.requirePolyaHallmark {
            // strict: the poly-A tail itself must be present; homology alone is not accepted
            fire = polyA && (hexTandem || svaDominant)
        } else {
            fire = (hallmark && (hexTandem || svaDominant)) || (svaDominant && hexAny)
        }
        if !fire { return nil }
        let best = [svaL, svaR].compactMap { $0 }.max() ?? 0.0
        var ev: [String] = []
        if svaDominant { ev.append("\(domSide!) SVA \(Py.fixed(best, 0))b") }
        if hexTandem { ev.append("hexamer") }
        if polyA { ev.append("polyA") } else if svaBoth { ev.append("both junctions") }
        return "SVA (composite: \(ev.joined(separator: ", ")))"
    }

    // MARK: processed pseudogene / non-RTE unique maps

    static let rteRepClasses: Set<String> = ["LINE", "SINE", "LTR", "Retroposon"]

    /// (gene, n distinct exons, has poly-A): two exons of one gene, or one exon + a poly-A tail.
    func pseudogene() -> (String, Int, Bool)? {
        var order: [String] = []
        var genes: [String: Set<[Int]>] = [:]
        for x in leftExons + rightExons {
            if genes[x.gene] == nil { order.append(x.gene); genes[x.gene] = [] }
            genes[x.gene]!.insert([x.start, x.end])
        }
        if order.isEmpty { return nil }
        var g = order[0]
        for k in order where genes[k]!.count > genes[g]!.count { g = k }
        let nexon = genes[g]!.count
        let hasPolyA = hasLeftPolyA() || hasRightPolyA()
        if nexon >= 2 { return (g, nexon, hasPolyA) }
        if nexon == 1 && hasPolyA { return (g, 1, true) }
        return nil
    }

    static func isRte(_ r: RmskHit) -> Bool { r.classForMembership.map(rteRepClasses.contains) ?? false }

    /// A clip mapping uniquely to a locus with no RTE annotation (a rearrangement partner).
    func mapsUniquelyToNonRte(_ maps: [ClipMap], minMapq: Int = 30) -> Bool {
        for m in maps {
            guard let q = m.mapq, q >= minMapq else { continue }
            if !m.rmsk.contains(where: Self.isRte) { return true }
        }
        return false
    }

    // MARK: structural variants (distal partner; additive note on element calls)

    static func fmtDist(_ d: Int) -> String {
        if d >= 1_000_000 { return "\(Py.fixed(Double(d) / 1e6, 1)) Mb" }
        return d >= 1000 ? "\(Py.fixed(Double(d) / 1000, 0)) kb" : "\(d) bp"
    }

    func parseLocus() -> (String, Int, Int)? { Py.parseLocus(title) }

    /// `_lift_partner`: remap (hs1) placement -> the title's assembly and contig naming; nil when
    /// the chain has no counterpart. No chain = identity (remap genome == discovery genome).
    func liftPartner(_ contig0: String, _ pos0: Int, _ strand0: String) -> (String, Int, String)? {
        var contig = contig0, pos = pos0, strand = strand0
        if liftConfigured {
            let key = Self.liftKey(contig, pos, strand.isEmpty ? "+" : strand)
            guard let entry = lifts[key], let hit = entry else { return nil }
            contig = hit.contig; pos = hit.pos
            if !strand.isEmpty { strand = hit.strand }
        }
        if let loc = parseLocus() {
            let bare = Py.bareContig(contig)
            contig = !loc.0.hasPrefix("chr") ? bare : "chr" + bare
        }
        return (contig, pos, strand)
    }

    /// Partner of the balanced-breakpoint test: `liftPartner`, or in hs1 space (`hs1Site`) the remap as it is.
    func balancedPartner(_ contig: String, _ pos: Int, _ strand: String) -> (String, Int, String)? {
        guard let h = hs1Site else { return liftPartner(contig, pos, strand) }
        let bare = Py.bareContig(contig)
        return (h.contig.hasPrefix("chr") ? "chr" + bare : bare, pos, strand)
    }

    /// Clip remaps trustworthy as a rearrangement partner (MAPQ >= sv_min_mapq, credible clip).
    func svPartnerMaps(allowRte: Bool) -> [(String, String, Int, String, Bool)] {
        let floor = cfg.svMinMapq
        var out: [(String, String, Int, String, Bool)] = []
        for (side, maps) in [("left", leftMaps), ("right", rightMaps)] {
            // (D) a short / AT-rich / low-entropy clip yields chance 'unique' hits
            if !clipTrustworthyForSv(side) { continue }
            for m in maps {
                guard let q = m.mapq, q >= floor else { continue }
                let isRte = m.rmsk.contains(where: Self.isRte)
                if !allowRte && isRte { continue }
                guard let (c, p) = Py.parseMap(m.pos) else { continue }
                guard let lifted = liftPartner(c, p, m.strand) else { continue }
                out.append((side, lifted.0, lifted.1, lifted.2, isRte))
            }
        }
        return out
    }

    /// (rank, description, partner contig, partner pos); inversion 0 < translocation 1 < del/dup 2.
    func svSubtype(allowRte: Bool, inversionOnly: Bool = false) -> (Int, String, String, Int)? {
        guard let (contig, s, e) = parseLocus() else { return nil }
        let mind = cfg.svMinDistance
        var best: (Int, String, String, Int)? = nil
        for (_, pc, pp, ps, isRte) in svPartnerMaps(allowRte: allowRte) {
            var rank: Int
            var desc: String
            if pc == contig {
                let dist = min(abs(pp - s), abs(pp - e))
                if dist < mind { continue }       // local micro-context, not a rearrangement
                if ps == "-" {
                    rank = 0
                    desc = "inversion junction -> \(pc):\(pp) (\(Self.fmtDist(dist)))"
                } else if inversionOnly {
                    continue
                } else {
                    rank = 2
                    desc = "intrachromosomal SV (deletion/duplication) -> \(pc):\(pp) (\(Self.fmtDist(dist)))"
                }
            } else if inversionOnly {
                continue
            } else {
                rank = 1
                if let rp = reciprocalPartner {
                    desc = "balanced translocation (reciprocal \(rp))"
                } else {
                    desc = "translocation junction -> \(pc):\(pp)"
                }
            }
            if isRte { desc += " (repeat-mediated)" }
            if best == nil || rank < best!.0 { best = (rank, desc, pc, pp) }
        }
        return best
    }

    // MARK: uncharacterised complex insertion

    /// `_insert_clips`: (left insert before the first UPPER base, right insert from the first lower).
    func insertClips() -> (Bytes, Bytes) {
        let li = leftSeq.firstIndex(where: Py.isUpper) ?? leftSeq.count
        let ri = rightSeq.firstIndex(where: Py.isLower) ?? rightSeq.count
        return (Array(leftSeq[..<li]), Array(rightSeq[ri...]))
    }

    func isComplexInsertion() -> Bool {
        let (l, r) = insertClips()
        if l.count < cfg.complexInsMinLen || r.count < cfg.complexInsMinLen { return false }
        return max(Py.shannon(l), Py.shannon(r)) >= cfg.complexInsMinEntropy
    }

    // MARK: reference-free local rearrangements (clip = copy of this locus's own flank)

    func flankUppers() -> (Bytes, Bytes) { (leftSeq.filter(Py.isUpper), rightSeq.filter(Py.isUpper)) }

    static func normUnit(_ u: Bytes) -> Bytes {
        if u.isEmpty { return u }
        var best: Bytes? = nil
        for i in 0..<u.count {
            let r = Array(u[i...] + u[..<i])
            if best == nil || r.lexicographicallyPrecedes(best!) { best = r }
        }
        return best!
    }

    /// `_STR_RUN = (([ACGT]{1,3})\2{4,})` with `re.finditer` semantics.
    static func strRuns(_ s: Bytes) -> [(start: Int, end: Int, unitLen: Int)] {
        var out: [(Int, Int, Int)] = []
        let n = s.count
        var i = 0
        while i < n {
            var matched: (Int, Int)? = nil
            for u in stride(from: 3, through: 1, by: -1) {
                if i + u > n { continue }
                var ok = true
                for k in i..<(i + u) where !Py.isACGT(s[k]) { ok = false; break }
                if !ok { continue }
                var reps = 0
                var j = i + u
                while j + u <= n && s[j..<(j + u)].elementsEqual(s[i..<(i + u)]) { reps += 1; j += u }
                if reps >= 4 { matched = (j, u); break }
            }
            if let (end, u) = matched {
                out.append((i, end, u))
                i = end
            } else {
                i += 1
            }
        }
        return out
    }

    /// A polymorphic microsatellite length change: the SAME repeat unit flush to BOTH
    /// breakpoints, each clip sharing a stretch with the opposite genomic flank.
    func microsatelliteSubtype(_ li: Bytes, _ ri: Bytes, _ lf: Bytes, _ rf: Bytes) -> String? {
        let ls = Py.upper(leftSeq), rs = Py.upper(rightSeq)
        let lb = li.count
        let rb = rs.count - ri.count
        let tol = 3
        let minRun = cfg.strMinRun
        func crossingUnit(_ seq: Bytes, _ bnd: Int) -> (Int, Bytes)? {
            var best: (Int, Bytes)? = nil
            for m in Self.strRuns(seq) {
                if m.start <= bnd + tol && m.end >= bnd - tol && (m.end - m.start) >= minRun {
                    let run = Array(seq[m.start..<m.end])
                    var p = m.unitLen
                    for q in 1...3 {
                        let unit = Py.slice(run, nil, q)
                        var rep = Bytes()
                        for _ in 0..<(run.count / q + 1) { rep += unit }
                        if run == Py.slice(rep, nil, run.count) { p = q; break }
                    }
                    let cand = (m.end - m.start, Self.normUnit(Py.slice(run, nil, p)))
                    if best == nil || cand.0 > best!.0 { best = cand }
                }
            }
            return best
        }
        guard let uL = crossingUnit(ls, lb), let uR = crossingUnit(rs, rb), uL.1 == uR.1 else { return nil }
        let share = max(Py.longestSubmatch(li, rf), Py.longestSubmatch(li, lf)) >= 10
            && max(Py.longestSubmatch(ri, lf), Py.longestSubmatch(ri, rf)) >= 10
        if !share { return nil }
        return "microsatellite (\(str(uL.1)))n length change"
    }

    /// Local duplication / STR subtype for a junction the element and SV logic could not explain.
    func reciprocalDupSubtype() -> String? {
        let (l0, r0) = insertClips()
        let li = Py.upper(l0), ri = Py.upper(r0)
        if li.isEmpty || ri.isEmpty { return nil }
        let (f0, g0) = flankUppers()
        let lf = Py.upper(f0), rf = Py.upper(g0)
        let mind = cfg.dupMinMatch
        let ment = cfg.dupMinEntropy
        if let micro = microsatelliteSubtype(li, ri, lf, rf) { return micro }
        // tandem / segmental duplication: both inserts carry a >= mind exact flank copy
        if min(Py.shannon(li), Py.shannon(ri)) >= ment {
            let mL = max(Py.longestSubmatch(li, rf), Py.longestSubmatch(li, lf))
            let mR = max(Py.longestSubmatch(ri, lf), Py.longestSubmatch(ri, rf))
            if mL >= mind && mR >= mind { return "tandem/segmental duplication (dup unit >= \(min(mL, mR)) bp)" }
            let mLrc = max(Py.longestSubmatch(li, Py.rc(rf)), Py.longestSubmatch(li, Py.rc(lf)))
            let mRrc = max(Py.longestSubmatch(ri, Py.rc(lf)), Py.longestSubmatch(ri, Py.rc(rf)))
            if mLrc >= mind && mRrc >= mind { return "inverted duplication (>= \(min(mLrc, mRrc)) bp)" }
        }
        return nil
    }

    /// `_ref_bases`: discovery-genome bases [start, end) on the title's contig, '' when unavailable.
    func refBases(_ start: Int, _ end: Int) -> Bytes {
        guard genomeAvailable, let loc = parseLocus(), end > start else { return [] }
        return Py.upper(bytes(windows[Self.windowKey(loc.0, start, end)] ?? ""))
    }

    /// Plain deletion / tandem duplication: each soft-clip is nothing but the reference on the far
    /// side of the partner breakpoint. Combined junctions first, then the evidence ones (>= 2
    /// fragments agree there, so one read's sequencing error cannot break the flank match).
    func breakpointSvSubtype() -> String? {
        var tried: [(Bytes, Bytes)] = []
        for (ls, rs) in [(leftSeq, rightSeq),
                         (evidenceLeft.isEmpty ? leftSeq : evidenceLeft, evidenceRight.isEmpty ? rightSeq : evidenceRight)] {
            if tried.contains(where: { $0.0 == ls && $0.1 == rs }) { continue }
            tried.append((ls, rs))
            if let sv = adjacentSv(ls, rs) { return sv }
        }
        return nil
    }

    func adjacentSv(_ ls: Bytes, _ rs: Bytes) -> String? {
        guard let (_, s, e) = parseLocus() else { return nil }
        let gap = e - s
        if abs(gap) <= 1 { return nil }       // clip == the adjacent reference: a mis-clip
        let minClip = cfg.svAdjMinClip, minTotal = cfg.svAdjMinTotal
        let maxMh = cfg.svAdjMaxMicrohomology, maxSeam = cfg.svAdjMaxSeam
        let trim = cfg.svAdjEndTrim, minEnt = cfg.svAdjMinEntropy
        let liEnd = ls.firstIndex(where: Py.isUpper) ?? ls.count
        let riStart = rs.firstIndex(where: Py.isLower) ?? rs.count
        let li = Py.upper(Array(ls[..<liEnd])), ri = Py.upper(Array(rs[riStart...]))
        let lf = ls.filter(Py.isUpper), rf = rs.filter(Py.isUpper)

        func matches(_ core: Bytes, _ flank: Bytes, _ atEnd: Bool) -> Int? {
            if trim < 0 { return nil }
            for t in 0...trim {
                let q = atEnd ? Py.slice(core, t, nil) : Py.slice(core, nil, core.count - t)
                if q.count < minClip { return nil }
                if maxMh < 0 { continue }
                for off in 0...maxMh {
                    if atEnd {
                        let j = flank.count - off
                        if j - q.count >= 0 && Py.slice(flank, j - q.count, j) == q { return off }
                    } else if Py.slice(flank, off, off + q.count) == q {
                        return off
                    }
                }
            }
            return nil
        }

        let useL = li.count >= minClip, useR = ri.count >= minClip
        if !(useL || useR) || (useL && useR && li.count + ri.count < minTotal)
            || (useL != useR && max(li.count, ri.count) < minTotal) { return nil }
        if (useL && Py.shannon(li) < minEnt) || (useR && Py.shannon(ri) < minEnt) { return nil }  // poly-A: chance
        if maxSeam < 0 { return nil }
        for k in 0...maxSeam {                 // smallest seam first
            let seam = useL ? Py.slice(li, li.count - k, nil) : Py.slice(ri, nil, k)
            if useL && useR && Py.slice(ri, nil, k) != seam { continue }   // both clips carry the same seam
            var offs: [Int?] = []
            if useL { offs.append(matches(Py.slice(li, nil, li.count - k), rf, true)) }
            if useR { offs.append(matches(Py.slice(ri, k, nil), lf, false)) }
            if offs.contains(where: { $0 == nil }) { continue }
            let mh = offs.map { $0! }.max()!
            let size = gap - mh
            if size == 0 || (size > 0) != (gap > 0) { continue }   // microhomology swallows the event
            var notes = ""
            if k != 0 { notes += ", +\(k) bp untemplated seam \(str(seam))" }
            if mh != 0 { notes += ", microhomology \(mh) bp" }
            if gap < 0 && k >= -gap {
                // the seam replaces the whole deleted stretch: plain reference (mis-clip) or its
                // reverse complement (a micro-inversion inside a palindrome) -- only the reference
                // tells them apart; without it, no call.
                let deleted = refBases(e, s)
                if !deleted.isEmpty && k == -gap && seam == Py.rc(deleted) {
                    return "SV_INVERSION: \(k) bp micro-inversion (\(str(deleted)) -> \(str(seam)); clips = reference across the breakpoint)"
                }
                return nil
            }
            if gap < 0 {
                return "SV_DELETION: \(-size) bp deletion (clips = reference across the breakpoint\(notes))"
            }
            return "SV_DUPLICATION: \(size) bp tandem duplication (clips = reference across the breakpoint\(notes))"
        }
        return nil
    }

    // MARK: balanced rearrangement seen from ONE partner breakpoint

    static func ungappedPlacements(_ q: Bytes, _ w: Bytes, _ maxMmFrac: Double, seed: Int = 12) -> [(Int, Int)] {
        let n = q.count
        if n < seed || w.count < n { return [] }
        let limit = Int(Double(n) * maxMmFrac)
        var out: [Int: Int] = [:]
        for off in Set([0, Py.floorDiv(n - seed, 2), n - seed]).sorted() {
            let sd = Array(q[off..<(off + seed)])
            var i = Py.find(w, sd)
            while i != -1 {
                let st = i - off
                if st >= 0 && st + n <= w.count && out[st] == nil {
                    let mm = Py.mismatches(q, w[st..<(st + n)])
                    if mm <= limit { out[st] = mm }
                }
                i = Py.find(w, sd, from: i + 1)
            }
        }
        return out.sorted { $0.key < $1.key }.map { ($0.key, $0.value) }
    }

    static func chromRankLess(_ a: String, _ b: String) -> Bool {
        func rank(_ c0: String) -> (Int, Int, String) {
            let c = Py.bareContig(c0)
            if Py.isDigitString(c) { return (0, Int(c) ?? Int.max, "") }
            return (1, 0, c)
        }
        let x = rank(a), y = rank(b)
        if x.0 != y.0 { return x.0 < y.0 }
        if x.1 != y.1 { return x.1 < y.1 }
        return x.2 < y.2
    }

    func balancedBreakpointSv() -> String? {
        guard let (tContig, ts, te) = parseLocus(), cfg.svBalanced else { return nil }
        // hs1 space: site and partner both in hs1 (no discovery 2bit locally)
        let (contig, s, e) = hs1Site.map { ($0.contig, $0.start, $0.end) } ?? (tContig, ts, te)
        let kmin = cfg.svBalMinClip, kmax = cfg.svBalProbe
        let (l0, r0) = insertClips()
        let li = Py.upper(l0), ri = Py.upper(r0)
        if li.count < kmin || ri.count < kmin { return nil }
        let floor = cfg.svBalMinMapq
        var anchors: [(String, Int, String, Int)] = []
        for maps in [leftMaps, rightMaps] {
            for m in maps {
                if let (c, p) = Py.parseMap(m.pos), let q = m.mapq, q >= floor { anchors.append((c, p, m.strand, q)) }
            }
        }
        for maps in [leftLocalMaps, rightLocalMaps] {
            for m in maps { if let q = m.mapq, q >= floor { anchors.append((m.contig, m.pos, m.strand, q)) } }
        }
        // the best-placed remap names the window first (stable sort by -MAPQ)
        anchors = anchors.enumerated().sorted { ($0.element.3, $1.offset) > ($1.element.3, $0.offset) }.map(\.element)
        if anchors.isEmpty { return nil }
        if !genomeAvailable { return nil }
        let minEnt = cfg.svBalMinEntropy, maxMm = cfg.svBalMaxMismatch, maxSeam = cfg.svAdjMaxSeam
        let maxLoss = cfg.svBalMaxLoss, maxDup = cfg.svBalMaxDup, pad = cfg.svBalWindow, mind = cfg.svMinDistance

        func probes(_ clip: Bytes, _ left: Bool) -> [(Int, Bytes)] {
            var out: [(Int, Bytes)] = []
            if maxSeam < 0 { return out }
            for t in 0...maxSeam {
                let q = left ? Py.slice(clip, max(0, clip.count - t - kmax), clip.count - t) : Py.slice(clip, t, t + kmax)
                if q.count < kmin || q.contains(78) || Py.shannon(q) < minEnt { break }
                out.append((t, q))
            }
            return out
        }
        let lprobes = probes(li, true), rprobes = probes(ri, false)
        if lprobes.isEmpty || rprobes.isEmpty { return nil }
        // A clip carrying this site's OWN flank is not a partner (short insertion / small indel
        // whose clips remap to a paralogous copy read as one contiguous stretch).
        let (f0, g0) = flankUppers()
        let lf = Py.upper(f0), rf = Py.upper(g0)
        let near = cfg.svBalFlankNear
        let kNear = cfg.svBalFlankNearMatch, kAny = cfg.svBalFlankMatch
        for q in [lprobes[0].1, rprobes[0].1] {
            for (adj, full) in [(Py.slice(lf, nil, near), lf), (Py.slice(rf, -near, nil), rf)] {
                if Py.longestSubmatch(q, adj) >= kNear || Py.longestSubmatch(q, full) >= kAny { return nil }
            }
        }
        // cand = (seamSum, |gap|, mm, contig, bp, orient, same, gap, tl, tr, mapq)
        typealias Cand = (Int, Int, Int, String, Int, String, Bool, Int, Int, Int, Int)
        var best: Cand? = nil
        var seen = Set<String>()
        for (pc, pp, ps, aq) in anchors {
            guard let lifted = balancedPartner(pc, pp, ps) else { continue }
            let c = lifted.0, p = lifted.1
            let same = Py.bareContig(c) == Py.bareContig(contig)
            let sk = "\(c)\t\(Py.floorDiv(p, pad))"
            if seen.contains(sk) { continue }
            seen.insert(sk)
            let w0 = max(0, p - pad)
            let win = Py.upper(bytes(windows[Self.windowKey(c, w0, p + pad)] ?? ""))
            if win.count < 2 * kmin { continue }
            for orient in ["+", "-"] {
                let w = orient == "+" ? win : Py.rc(win)
                var hit: (Int, Int, Int, Int, Int, Int, Int, Int)? = nil
                outer: for (tl, lq) in lprobes {
                    let lp = Self.ungappedPlacements(lq, w, maxMm)
                    if lp.count != 1 { continue }       // absent, or a tandem repeat: decides nothing
                    for (tr, rq) in rprobes {
                        let rp = Self.ungappedPlacements(rq, w, maxMm)
                        if rp.count != 1 { continue }
                        if (tl != 0 || tr != 0) && (lp[0].1 != 0 || rp[0].1 != 0) { continue }  // seam only for exact probes
                        let gap = rp[0].0 - (lp[0].0 + lq.count)
                        if -maxDup <= gap && gap <= maxLoss {
                            hit = (tl + tr, abs(gap), lp[0].1 + rp[0].1, gap, tl, tr, rp[0].0, lp[0].0 + lq.count)
                            break outer
                        }
                    }
                }
                guard let h = hit else { continue }
                // partner coordinate (1-based) of the base joined to this site's LEFT flank
                let bp = orient == "+" ? w0 + h.6 + 1 : w0 + w.count - h.6
                if same && min(abs(bp - s), abs(bp - e)) < mind { continue }   // local: other tests
                let cand: Cand = (h.0, h.1, h.2, c, bp, orient, same, h.3, h.4, h.5, aq)
                if best == nil || (cand.0, cand.1, cand.2) < (best!.0, best!.1, best!.2) { best = cand }
            }
        }
        guard let b = best else { return nil }
        let (_, _, mm, c, bp, orient, same, gap, tl, tr, aq) = b
        var notes: [String] = []
        if gap > 0 { notes.append("\(gap) bp lost at partner") } else if gap < 0 { notes.append("\(-gap) bp duplicated at partner") }
        let siteGap = te - ts
        if siteGap < 0 { notes.append("\(-siteGap) bp lost at site") } else if siteGap > 1 { notes.append("\(siteGap) bp duplicated at site") }
        if tl != 0 || tr != 0 { notes.append("untemplated seam \(tl)/\(tr) bp") }
        if mm != 0 { notes.append("\(mm) mismatches") }
        if aq < cfg.svMinMapq { notes.append("partner remap MAPQ \(aq): placement may be a paralog") }
        let tail = "left + right clip = partner reference across ONE breakpoint" + notes.map { "; " + $0 }.joined()
        let wher = (hs1Site != nil ? "hs1 " : "") + "\(c):\(bp)(\(orient))"
        if !same {
            let pair = [Py.bareContig(contig), Py.bareContig(c)]
            let sorted = Self.chromRankLess(pair[1], pair[0]) ? [pair[1], pair[0]] : pair
            return "SV_TRANSLOCATION: balanced translocation t(\(sorted[0]);\(sorted[1])) -> \(wher) (\(tail))"
        }
        let dist = Self.fmtDist(min(abs(bp - s), abs(bp - e)))
        if orient == "-" { return "SV_INVERSION: balanced inversion breakpoint -> \(wher), \(dist) (\(tail))" }
        return "SV_TRANSLOCATION: reciprocal intrachromosomal exchange -> \(wher), \(dist) (\(tail))"
    }

    // MARK: flank-leak Dfam demotion / clip trust / partner conflict

    /// A Dfam hit on clip sequence that is a long exact copy of this locus's own reference flank
    /// describes the SITE's old-repeat context, not the inserted element.
    func dfamIsFlankLeak(_ d: Hit, _ side: String) -> Bool {
        let need = cfg.flankleakMin
        let (l0, r0) = insertClips()
        let clip = Py.upper(side == "left" ? l0 : r0)
        let s = max(0, d.aliStart - 1)
        let e = min(clip.count, d.aliEnd)
        let sub = Py.slice(clip, s, e)
        if sub.count < need { return false }
        let (f0, g0) = flankUppers()
        let lf = Py.upper(f0), rf = Py.upper(g0)
        let want = min(sub.count, need)
        return Py.longestSubmatch(sub, lf) >= want || Py.longestSubmatch(sub, rf) >= want
    }

    /// A clip remap is a credible partner only if the clip can map uniquely on merit.
    func clipTrustworthyForSv(_ side: String) -> Bool {
        let (l0, r0) = insertClips()
        let clip = Py.upper(side == "left" ? l0 : r0)
        if clip.count < cfg.svClipMinLen { return false }
        if Py.shannon(clip) < cfg.svClipMinEntropy { return false }
        let at = Double(Py.count(clip, 65) + Py.count(clip, 84)) / Double(clip.count)
        if at > cfg.svClipMaxAt { return false }
        return true
    }

    static let partnerRepeatClasses: Set<String> = rteRepClasses.union(["Simple_repeat", "Low_complexity", "Satellite"])

    /// Both clips map UNIQUELY to loci that cannot be one inserted piece (two unrelated chimeric
    /// junctions paired into a fake TSD).
    func partnerConflict() -> String? {
        if !leftDfams.isEmpty || !rightDfams.isEmpty { return nil }
        let floor = cfg.svMinMapq
        let (l0, r0) = insertClips()
        let clips = ["left": Py.upper(l0), "right": Py.upper(r0)]
        var parts: [(String, Int)] = []
        for (side, maps) in [("left", leftMaps), ("right", rightMaps)] {
            let clip = clips[side]!
            if maps.isEmpty || clip.count < cfg.partnerClipMinLen
                || Py.shannon(clip) < cfg.partnerClipMinEntropy
                || Double(Py.count(clip, 65) + Py.count(clip, 84)) / Double(clip.count) > cfg.partnerClipMaxAt {
                return nil
            }
            let places = Set(maps.map(\.pos))
            if places.count != 1 || maps.contains(where: { $0.mapq == nil || $0.mapq! < floor }) { return nil }
            // _rep_class: a list-valued class reads as its single element here
            if maps.contains(where: { $0.rmsk.contains { Self.partnerRepeatClasses.contains($0.repClass) } }) { return nil }
            guard let (c, p) = Py.parseMap(places.first!) else { return nil }
            parts.append((c, p))
        }
        let (lc, lp) = parts[0], (rc, rp) = parts[1]
        if lc == rc && abs(lp - rp) <= cfg.partnerMaxSpan { return nil }
        return "left clip -> \(lc):\(lp), right clip -> \(rc):\(rp) (both unique)"
    }

    /// (E) a bowtie2 --local placement of part of a clip: distal -> templated insertion sourced
    /// there; back within this locus -> corroborated local duplication.
    func localRemapSubtype() -> String? {
        guard let (contig, s, e) = parseLocus() else { return nil }
        let floor = cfg.localMinMapq
        let near = cfg.svMinDistance
        var best: (Int, String)? = nil
        for maps in [leftLocalMaps, rightLocalMaps] {
            for m in maps {
                guard let q = m.mapq, q >= floor else { continue }
                if m.qcov < cfg.localMinQcov { continue }
                guard let lifted = liftPartner(m.contig, m.pos, m.strand) else { continue }
                let pc = lifted.0, pp = lifted.1
                let cand: (Int, String)
                if pc == contig && min(abs(pp - s), abs(pp - e)) < near {
                    cand = (2, "local duplication (confirmed by split remap)")
                } else {
                    cand = (1, "templated/complex insertion (source \(pc):\(pp))")
                }
                if best == nil || cand.0 < best!.0 { best = cand }
            }
        }
        return best?.1
    }

    func site() -> SiteAnnotation? {
        guard let genes = siteGenes, let (contig, s, e) = parseLocus() else { return nil }
        return GeneSiteModel(genes: genes, config: cfg).annotate(contig: contig, lo: s, hi: e)
    }

    // MARK: genotyping reads (supplementary evidence for unknown / artefact calls only)

    static func dfamFamily(_ model: String) -> String {
        if model.hasPrefix("SVA") { return "SVA" }
        if model.hasPrefix("Alu") { return "ALU" }
        if model.contains("L1") { return "LINE1" }
        return "RTE_other"
    }

    func gtFamilyCounts() -> [(String, Int)] {
        var order: [String] = []
        var best: [String: Hit] = [:]
        for g in gtDfams {
            let k = "\(g.side)\t\(g.query)"
            if let b = best[k] {
                if g.hit.bits > b.bits { best[k] = g.hit }
            } else {
                best[k] = g.hit; order.append(k)
            }
        }
        var corder: [String] = []
        var counts: [String: Int] = [:]
        for k in order {
            let f = Self.dfamFamily(best[k]!.model)
            if counts[f] == nil { corder.append(f) }
            counts[f, default: 0] += 1
        }
        return corder.map { ($0, counts[$0]!) }
    }

    func gtStructureNotes() -> [String] {
        var notes: [String] = []
        let l1 = gtDfams.filter { Self.dfamFamily($0.hit.model) == "LINE1" }
        if !l1.isEmpty {
            let gt5 = l1.map(\.hit.hmmStart).min()!
            let jn = (leftDfams + rightDfams).filter { Self.dfamFamily($0.model) == "LINE1" }.map(\.hmmStart)
            if jn.isEmpty || gt5 < jn.min()! {
                notes.append("L1 5' to hmm \(gt5)" + (jn.isEmpty ? "" : " (junction \(jn.min()!))"))
            }
            for side in ["left", "right"] where Set(l1.filter { $0.side == side }.map(\.hit.strand)).count == 2 {
                notes.append("L1 both strands on \(side) (inverted segment)")
            }
        }
        return notes
    }

    func gtSupplement(_ base: String) -> String {
        if gtQueries == 0 { return base }
        let cls = elementClass(base)
        let counts = gtFamilyCounts()
        let nq = gtQueries
        if counts.isEmpty && gtLeftMaps.isEmpty && gtRightMaps.isEmpty {
            gtCore = "no hits (\(nq) gt queries)"
            return base
        }
        let hits = counts.sorted { ($0.1, $1.0) > ($1.1, $0.0) }.map { "\($0.0):\($0.1)" }.joined(separator: ",")
        var dom: String? = nil
        var n = 0
        for (f, c) in counts where dom == nil || (c, f) > (n, dom!) { dom = f; n = c }
        let notes = gtStructureNotes()
        let tail = notes.isEmpty ? "" : "; \(notes.joined(separator: "; "))"
        if cls == "unknown" || cls == "artefact" {
            if let dom = dom, n >= cfg.gtCoreMinSupport {
                let saved = (leftDfams, rightDfams, leftMaps, rightMaps)
                leftDfams = saved.0 + gtDfams.filter { $0.side == "left" }.map(\.hit)
                rightDfams = saved.1 + gtDfams.filter { $0.side == "right" }.map(\.hit)
                leftMaps = saved.2 + gtLeftMaps
                rightMaps = saved.3 + gtRightMaps
                let new = elementConclusion()
                (leftDfams, rightDfams, leftMaps, rightMaps) = saved
                let ncls = elementClass(new)
                // an SVA's Alu-like segment makes its GT reads vote ALU: never adopt ALU then
                let svaSeen = gtDfams.contains { Self.dfamFamily($0.hit.model) == "SVA" }
                if ncls == "ALU" && svaSeen {
                    gtCore = "unresolved \(cls) (ALU vote but SVA hits: \(hits) in \(nq) gt reads)\(tail)"
                    return base
                }
                if ncls == dom {
                    gtCore = "resolved \(cls)->\(ncls) (\(n)/\(nq) gt reads; \(hits))\(tail)"
                    return "\(new) [gt: +\(ncls) from \(n) genotyping reads]"
                }
                gtCore = "unresolved \(cls) (\(hits) in \(nq) gt reads; no junction hallmark)\(tail)"
            } else {
                gtCore = "unresolved \(cls) (\(hits.isEmpty ? "maps only" : hits) in \(nq) gt reads; < support)\(tail)"
            }
            return base
        }
        if let dom = dom {
            gtCore = "\(dom == cls ? "concordant" : "discordant") \(cls): \(hits) in \(nq) gt reads\(tail)"
        } else {
            gtCore = "\(cls): gt maps only (\(nq) gt reads)\(tail)"
        }
        return base
    }

    // MARK: conclusion

    func conclusion() -> String {
        var out = gtSupplement(conclusionNoSite())
        if let st = site() { out = "\(out) [site: \(st.text)]" }
        return out
    }

    func conclusionNoSite() -> String {
        func ret(_ line: Int, _ s: String) -> String { noSiteLine = line; return s }
        // An integrated provirus wins over every element and SV call (a vector landing in a
        // reference Alu is not an Alu insertion).
        if let ltr = provirusConclusion() { return ret(1683, ltr) }
        if let sv = breakpointSvSubtype() ?? balancedBreakpointSv() { return ret(1686, sv) }
        let base = elementConclusion()
        // an HML-2 LTR terminus, only where nothing identified the insert (the app's own rule: the
        // pipeline has no HERV-K call, so this never overrides an element / SV / pseudogene one)
        if ["artefact", "unknown"].contains(elementClass(base)), let hk = hervkConclusion() { return ret(1684, hk) }
        // the same for the active mouse ERVs (IAP / ETn-MusD / MMERVK10C / MuLV)
        if ["artefact", "unknown"].contains(elementClass(base)), let me = mouseErvConclusion() { return ret(1685, me) }
        let cls = elementClass(base)
        if ["ALU", "LINE1", "SVA", "RTE_other"].contains(cls) {
            // additive SV note only for a trustworthy partner: a non-RTE unique locus, or a
            // repeat partner confirmed reciprocally
            let allowRte = reciprocalPartner != nil
            // transduction guard: under a poly-A hallmark only the inversion signature counts
            let polya = hasLeftPolyA() || hasRightPolyA()
            if let sub = svSubtype(allowRte: allowRte, inversionOnly: polya) { return ret(1706, "\(base) [SV: \(sub.1)]") }
        }
        return ret(1707, base)
    }

    func elementConclusion() -> String {
        let first = elementLine == nil && tracingElement
        func ret(_ line: Int, _ s: String) -> String {
            if first { elementLine = line; tracingElement = false }
            return s
        }
        let strict = cfg.requirePolyaHallmark
        // Feature B: discovery mates span >= 2 exons of one gene -- the definitive pseudogene signal
        if !spliceHits.isEmpty {
            var b = spliceHits[0]
            for h in spliceHits where h.nExons > b.nExons { b = h }
            return ret(1719, "processed pseudogene of \(b.gene) (splice: \(b.nExons) exons, discovery mates)")
        }
        if rightDfams.isEmpty && leftDfams.isEmpty && rightMaps.isEmpty && leftMaps.isEmpty {
            // nothing identified it: name a local dup / STR / templated insertion, else separate a
            // real uncharacterised (long, complex) insertion from noise
            if let dup = reciprocalDupSubtype() ?? localRemapSubtype() { return ret(1731, dup) }
            if isComplexInsertion() { return ret(1733, "unknown (unmapped complex insertion)") }
            return ret(1734, "artefact")
        }
        // SVA (composite: Alu-like body + poly-A on either side) gets first claim
        if let sva = svaConclusion() { return ret(1741, sva) }
        if !rightDfams.isEmpty {
            for m in rightDfams {
                if m.model.contains("L1") {
                    // strand ignored for LINEs (5' inversion); 1) poly-A on the other side
                    if hasLeftPolyA() { return ret(1752, "polyA < \(m.description)") }
                    if !strict {
                        // 2) L1 on the other side
                        for m2 in leftDfams where m2.model.contains("L1") {
                            return ret(1762, "\(m2.description) <- \(m.description)")
                        }
                        // 3) an L1 rmsk annotation near the other side's mapping
                        for mp in leftMaps {
                            for r in mp.rmsk where r.repFamily == "L1" {
                                return ret(1769, "\(r.description)(\(mp.strand)) <- \(m.description)")
                            }
                        }
                    }
                } else {
                    // Alus keep orientation: 1) poly-A on the other side only for a '+' element
                    if m.strand == "+" && hasLeftPolyA() { return ret(1778, "polyA <- \(m.description)") }
                    if !strict {
                        // 2) same element on the other side, same orientation
                        for m2 in leftDfams where m2.isActive && m2.model.prefix(3) == m.model.prefix(3) && m2.strand == m.strand {
                            return ret(1787, "\(m2.description) <- \(m.description)")
                        }
                        // 3) same-family rmsk near the other side's mapping, consistent strand
                        for mp in leftMaps {
                            for r in mp.rmsk where r.repName.prefix(3) == m.model.prefix(3) {
                                if ((mp.strand == "+") != (r.strand == "+")) == (m.strand == "-") {
                                    return ret(1796, "\(r.description)(\(mp.strand)) <- \(m.description)")
                                }
                            }
                        }
                    }
                }
            }
            for m in leftDfams {
                if m.model.contains("L1") {
                    if hasRightPolyA() { return ret(1806, "\(m.description) -> polyA") }
                    if !strict {
                        for mp in rightMaps {
                            for r in mp.rmsk where r.repFamily == "L1" {
                                return ret(1818, "\(m.description) -> \(r.description)(\(mp.strand))")
                            }
                        }
                    }
                } else {
                    if m.strand == "-" && hasRightPolyA() { return ret(1825, "\(m.description) -> polyA") }
                    if !strict {
                        for mp in rightMaps {
                            for r in mp.rmsk where r.repName.prefix(3) == m.model.prefix(3) {
                                if ((mp.strand == "+") != (r.strand == "+")) == (m.strand == "-") {
                                    return ret(1837, "\(m.description) -> \(r.description)(\(mp.strand))")
                                }
                            }
                        }
                    }
                }
            }
        }
        // elements only mapped, not identified by Dfam
        var l1MapCheck = false
        for mp in leftMaps {
            for r in mp.rmsk where r.repName.hasPrefix("L1") && !l1MapCheck {
                if hasRightPolyA() { return ret(1843, r.repName) }
                l1MapCheck = true
                if strict { continue }       // homology on both sides is not a TPRT hallmark
                for mp2 in rightMaps {
                    for r2 in mp2.rmsk where r2.repName.hasPrefix("L1") { return ret(1850, r.repName) }
                }
            }
        }
        if !l1MapCheck {
            outer: for mp in rightMaps {
                if l1MapCheck { break }
                for r in mp.rmsk where r.repName.hasPrefix("L1") && !l1MapCheck {
                    if hasLeftPolyA() { return ret(1857, r.repName) }
                    l1MapCheck = true
                    continue outer
                }
            }
        }
        var plus = Set<Substring>(), minus = Set<Substring>()
        for mp in leftMaps {
            for r in mp.rmsk {
                if (mp.strand == "+") != (r.strand == "+") {
                    if hasRightPolyA() { return ret(1865, r.repName) }
                    minus.insert(r.repName.prefix(3))
                } else {
                    plus.insert(r.repName.prefix(3))
                }
            }
        }
        for mp in rightMaps {
            for r in mp.rmsk {
                if (mp.strand == "+") != (r.strand == "+") {
                    if !strict && minus.contains(r.repName.prefix(3)) { return ret(1873, r.repName) }
                } else {
                    if hasLeftPolyA() { return ret(1875, r.repName) }
                    if !strict && plus.contains(r.repName.prefix(3)) { return ret(1877, r.repName) }
                }
            }
        }
        // processed pseudogene (a unique non-RTE map too, but the more specific explanation)
        var pg = pseudogene()
        if pg != nil && cfg.pseudogeneRequireExonJunction && exonJunctionProven == false { pg = nil }
        if let (gene, nexon, _) = pg {
            let detail = nexon >= 2 ? "\(nexon) exons" : "1 exon + polyA"
            return ret(1892, "processed pseudogene of \(gene) (\(detail))")
        }
        // a clip that copies THIS locus's flank is a local duplication, not a distal rearrangement
        if let dup = reciprocalDupSubtype() { return ret(1899, dup) }
        // non-RTE SV flag: no poly-A and a trustworthy clip maps uniquely to non-RTE sequence
        if !hasLeftPolyA() && !hasRightPolyA()
            && ((clipTrustworthyForSv("left") && mapsUniquelyToNonRte(leftMaps))
                || (clipTrustworthyForSv("right") && mapsUniquelyToNonRte(rightMaps))) {
            if let sub = svSubtype(allowRte: false) { return ret(1923, sub.1) }
            return ret(1924, "unknown (possible non-RTE SV, e.g. translocation)")
        }
        // (E) last resort: a split/--local placement of a chimeric clip
        if let loc = localRemapSubtype() { return ret(1928, loc) }
        return ret(1929, "unknown")
    }
}
