// Balanced structural variants seen from BOTH breakpoints.
//
// annotate_v2's balanced-breakpoint rule calls a reciprocal exchange from ONE locus ("left + right clip =
// partner reference across ONE breakpoint") and names the partner breakpoint in the conclusion. When the
// partner breakpoint was discovered too, the document holds two loci that point at each other and are carried
// by the same colonies: one rearrangement, two list rows. `BalancedSV.pairs` finds those pairs and
// `SVStructure` is the rearrangement both of them prove (reference vs derived arrangement, for the graph).
import Foundation
import PTBase

/// The partner breakpoint named in a balanced-SV conclusion.
public struct BalancedBreakpoint: Equatable, Sendable {
    public var partnerContig: String
    /// 1-based partner coordinate of the base joined to this site's LEFT flank
    public var partnerPos: Int
    /// "+" = the partner continues upward from `partnerPos`, "-" = downward (reverse complement)
    public var partnerStrand: String
    /// the partner is in hs1 coordinates (GRCh38 documents re-classified without a discovery 2bit)
    public var hs1: Bool
    /// "8 bp lost at partner", "6 bp lost at site", "untemplated seam 0/2 bp", ...
    public var notes: [String]

    private static let re = try! NSRegularExpression(pattern:
        #"(?:balanced inversion breakpoint|balanced translocation t\([^)]*\)|reciprocal intrachromosomal exchange) -> (hs1 )?([^\s:]+):(\d+)\(([+-])\)[^(]*(?:\((.*)\))?"#)

    /// nil unless `conclusion` is a balanced-breakpoint call (`Insertion.balancedBreakpointSv`).
    public static func parse(_ conclusion: String?) -> BalancedBreakpoint? {
        guard let c = conclusion, c.hasPrefix("SV_") else { return nil }
        let ns = c as NSString
        guard let m = re.firstMatch(in: c, range: NSRange(location: 0, length: ns.length)) else { return nil }
        func g(_ i: Int) -> String? { m.range(at: i).location == NSNotFound ? nil : ns.substring(with: m.range(at: i)) }
        guard let contig = g(2), let pos = g(3).flatMap({ Int($0) }), let strand = g(4) else { return nil }
        let notes = (g(5) ?? "").components(separatedBy: "; ").filter { !$0.isEmpty && !$0.hasPrefix("left + right clip") }
        return BalancedBreakpoint(partnerContig: contig, partnerPos: pos, partnerStrand: strand, hs1: g(1) != nil, notes: notes)
    }
}

/// What the pairing needs of one locus (a `loci` row).
public struct BalancedSVLocus: Equatable, Sendable {
    public var id: String
    public var contig: String
    public var start: Int
    public var end: Int
    public var carriers: [String]
    /// pipeline conclusion (partner in discovery coordinates)
    public var conclusion: String?
    /// native re-classification (partner in discovery coordinates, or hs1 when it says so)
    public var reConclusion: String?
    public init(id: String, contig: String, start: Int, end: Int, carriers: [String], conclusion: String?, reConclusion: String?) {
        self.id = id; self.contig = contig; self.start = start; self.end = end; self.carriers = carriers
        self.conclusion = conclusion; self.reConclusion = reConclusion
    }
}

public struct BalancedSVPair: Equatable, Sendable, Identifiable {
    public enum Kind: String, Sendable {
        case inversion, translocation, exchange
        public var title: String {
            switch self {
            case .inversion: "Balanced inversion"
            case .translocation: "Balanced translocation"
            case .exchange: "Reciprocal intrachromosomal exchange"
            }
        }
        public var short: String { switch self { case .inversion: "inv"; case .translocation: "t"; case .exchange: "exch" } }
    }
    public struct Member: Equatable, Sendable {
        public var id: String
        public var contig: String
        public var start: Int
        public var end: Int
        public var breakpoint: BalancedBreakpoint
        /// lower / upper reference base of the breakpoint (start and end of the id, ordered)
        public var lo: Int { min(start, end) }
        public var hi: Int { max(start, end) }
    }
    /// `a` is the first breakpoint in genome order.
    public var a: Member
    public var b: Member
    public var kind: Kind
    /// "+" / "-": orientation of the partner at both breakpoints
    public var strand: String
    public var sharedCarriers: [String]
    public var onlyA: [String]
    public var onlyB: [String]
    public var id: String { a.id + "|" + b.id }
    public func partner(of locus: String) -> Member? { locus == a.id ? b : locus == b.id ? a : nil }
    public func member(_ locus: String) -> Member? { locus == a.id ? a : locus == b.id ? b : nil }

    /// "inv(4)(36,488,853–36,494,740)", "t(5;20)" ...
    public var name: String {
        let ca = BalancedSV.bare(a.contig), cb = BalancedSV.bare(b.contig)
        switch kind {
        case .inversion: return "inv(\(ca))"
        case .translocation: return "t(\(ca);\(cb))"
        case .exchange: return "exchange(\(ca))"
        }
    }
    /// bp between the two breakpoints (same contig), nil for a translocation
    public var span: Int? { a.contig == b.contig ? max(0, b.lo - a.hi) : nil }
}

public enum BalancedSV {
    public static func bare(_ c: String) -> String { c.hasPrefix("chr") ? String(c.dropFirst(3)) : c }

    /// Carrier sets count as "the same tips" when identical, or (larger clades, genotyping dropout) when they
    /// overlap by a Jaccard index >= this.
    public static let minJaccard = 0.8
    /// |partner coordinate - the other locus' site| allowed in the SAME assembly (bp lost / duplicated, seam)
    public static let directTolerance = 150

    static func sameTips(_ x: [String], _ y: [String]) -> Bool {
        let a = Set(x), b = Set(y)
        if a.isEmpty || b.isEmpty { return false }
        if a == b { return true }
        return Double(a.intersection(b).count) / Double(a.union(b).count) >= minJaccard
    }

    /// Reciprocal pairs among `loci`. Two loci pair when
    ///  - both are balanced-breakpoint calls of the same orientation, carried by the same tips,
    ///  - each one's partner lies on the other one's contig, and
    ///  - the partner coordinate lands on the other locus: directly when it is in discovery coordinates; when
    ///    both partners are hs1 coordinates (GRCh38 documents) by the two being mirror images on one contig
    ///    (partner(A) - partner(B) = site(B) - site(A), within 0.1% of the distance) or, across contigs, by the
    ///    contig reciprocity alone.
    /// A locus is in at most one pair (best score first).
    public static func pairs(_ loci: [BalancedSVLocus]) -> [BalancedSVPair] {
        struct Cand { var l: BalancedSVLocus; var direct: BalancedBreakpoint?; var any: BalancedBreakpoint }
        var cands: [Cand] = []
        for l in loci {
            let p = BalancedBreakpoint.parse(l.conclusion), r = BalancedBreakpoint.parse(l.reConclusion)
            let direct = [p, r].compactMap { $0 }.first { !$0.hs1 }
            guard let any = direct ?? r ?? p else { continue }
            cands.append(Cand(l: l, direct: direct, any: any))
        }
        func site(_ l: BalancedSVLocus) -> Int { (l.start + l.end) / 2 }
        func hits(_ bp: BalancedBreakpoint, _ l: BalancedSVLocus) -> Int? {
            guard bare(bp.partnerContig) == bare(l.contig) else { return nil }
            let d = min(abs(bp.partnerPos - l.start), abs(bp.partnerPos - l.end))
            return d <= directTolerance ? d : nil
        }
        var edges: [(score: Int, i: Int, j: Int)] = []
        for i in cands.indices {
            for j in cands.indices where j > i {
                let x = cands[i], y = cands[j]
                guard x.any.partnerStrand == y.any.partnerStrand, sameTips(x.l.carriers, y.l.carriers) else { continue }
                guard bare(x.any.partnerContig) == bare(y.l.contig), bare(y.any.partnerContig) == bare(x.l.contig) else { continue }
                let dx = x.direct.flatMap { hits($0, y.l) }, dy = y.direct.flatMap { hits($0, x.l) }
                if dx != nil || dy != nil {
                    // a direct partner that misses the other locus vetoes the pair
                    if (x.direct != nil && dx == nil) || (y.direct != nil && dy == nil) { continue }
                    edges.append((min(dx ?? Int.max, dy ?? Int.max), i, j))
                } else if x.direct == nil && y.direct == nil {
                    if bare(x.l.contig) == bare(y.l.contig) {
                        let dist = abs(site(x.l) - site(y.l))
                        let off = abs((x.any.partnerPos - y.any.partnerPos) + (site(x.l) - site(y.l)))
                        if off <= 2000 + dist / 1000 { edges.append((1000 + off, i, j)) }
                    } else {
                        edges.append((1_000_000, i, j))
                    }
                }
            }
        }
        // a cross-assembly translocation match is by contig only: drop it when it is not unique
        var ambiguous = [Int: Int]()
        for e in edges where e.score == 1_000_000 { ambiguous[e.i, default: 0] += 1; ambiguous[e.j, default: 0] += 1 }
        edges.removeAll { $0.score == 1_000_000 && ((ambiguous[$0.i] ?? 0) > 1 || (ambiguous[$0.j] ?? 0) > 1) }
        edges.sort { ($0.score, $0.i, $0.j) < ($1.score, $1.i, $1.j) }
        var used = Set<Int>()
        var out: [BalancedSVPair] = []
        for e in edges where !used.contains(e.i) && !used.contains(e.j) {
            used.insert(e.i); used.insert(e.j)
            var x = cands[e.i], y = cands[e.j]
            let kx = LocusID.natKey(x.l.contig), ky = LocusID.natKey(y.l.contig)
            if ky < kx || (kx == ky && (y.l.contig, site(y.l)) < (x.l.contig, site(x.l))) { swap(&x, &y) }
            let same = bare(x.l.contig) == bare(y.l.contig)
            let strand = x.any.partnerStrand
            let sa = Set(x.l.carriers), sb = Set(y.l.carriers)
            func m(_ c: Cand) -> BalancedSVPair.Member {
                .init(id: c.l.id, contig: c.l.contig, start: c.l.start, end: c.l.end, breakpoint: c.direct ?? c.any)
            }
            out.append(BalancedSVPair(a: m(x), b: m(y),
                                      kind: !same ? .translocation : strand == "-" ? .inversion : .exchange,
                                      strand: strand,
                                      sharedCarriers: x.l.carriers.filter(sb.contains),
                                      onlyA: x.l.carriers.filter { !sb.contains($0) },
                                      onlyB: y.l.carriers.filter { !sa.contains($0) }))
        }
        return out.sorted { $0.id < $1.id }
    }

    /// `ids` with each pair's second member moved directly behind its first (list grouping). Members whose
    /// partner is not in `ids` (filtered out) stay where they are.
    public static func grouped(_ ids: [String], pairs: [BalancedSVPair]) -> [String] {
        var partner: [String: String] = [:]
        for p in pairs { partner[p.a.id] = p.b.id; partner[p.b.id] = p.a.id }
        let present = Set(ids)
        var placed = Set<String>()
        var out: [String] = []
        out.reserveCapacity(ids.count)
        for id in ids where !placed.contains(id) {
            out.append(id); placed.insert(id)
            if let q = partner[id], present.contains(q), !placed.contains(q) { out.append(q); placed.insert(q) }
        }
        return out
    }
}

// MARK: - the rearrangement (for the summary graph)

/// Reference segments cut at the two breakpoints and how the derived chromosome(s) join them.
public struct SVStructure: Equatable, Sendable {
    public struct Segment: Equatable, Sendable {
        public var contig: String
        /// 1-based inclusive; nil = runs on to the chromosome end
        public var from: Int?
        public var to: Int?
        /// 0 = first chromosome flank(s), 1 = second chromosome / the segment between the breakpoints
        public var tone: Int
        public var label: String
    }
    public struct Piece: Equatable, Sendable {
        public var segment: Int
        public var reversed: Bool
        public init(_ segment: Int, reversed: Bool = false) { self.segment = segment; self.reversed = reversed }
    }
    public struct Row: Equatable, Sendable {
        public var name: String
        public var pieces: [Piece]
    }
    public var segments: [Segment]
    public var reference: [Row]
    public var derived: [Row]
    /// one line: what changed
    public var summary: String

    public init(_ p: BalancedSVPair) {
        func n(_ x: Int) -> String {
            let f = NumberFormatter(); f.numberStyle = .decimal; f.groupingSeparator = ","; f.usesGroupingSeparator = true
            return f.string(from: NSNumber(value: x)) ?? String(x)
        }
        func len(_ x: Int) -> String {
            x >= 1_000_000 ? String(format: "%.1f Mb", Double(x) / 1e6) : x >= 10_000 ? String(format: "%.0f kb", Double(x) / 1e3)
                : "\(n(x)) bp"
        }
        let a = p.a, b = p.b
        let ca = BalancedSV.bare(a.contig), cb = BalancedSV.bare(b.contig)
        switch p.kind {
        case .inversion, .exchange:
            let mid = max(0, b.lo - a.hi)
            segments = [
                Segment(contig: a.contig, from: nil, to: a.lo, tone: 0, label: "… \(n(a.lo))"),
                Segment(contig: a.contig, from: a.hi, to: b.lo, tone: 1, label: len(mid)),
                Segment(contig: a.contig, from: b.hi, to: nil, tone: 0, label: "\(n(b.hi)) …"),
            ]
            reference = [Row(name: "reference chr\(ca)", pieces: [Piece(0), Piece(1), Piece(2)])]
            if p.kind == .inversion {
                derived = [Row(name: "this clone", pieces: [Piece(0), Piece(1, reversed: true), Piece(2)])]
                summary = "inv(\(ca)): the \(len(mid)) between \(a.contig):\(n(a.lo)) and \(b.contig):\(n(b.hi)) is inverted in place"
            } else {
                // flank(a) joined to the sequence above b, and flank(b) joined to the sequence above a
                derived = [Row(name: "junction 1", pieces: [Piece(0), Piece(2)]),
                           Row(name: "junction 2", pieces: [Piece(0), Piece(1), Piece(1), Piece(2)])]
                summary = "chr\(ca): reciprocal exchange between \(n(a.lo)) and \(n(b.hi)) in the same orientation — one product "
                    + "loses the \(len(mid)) between them, the other carries it twice (unequal exchange between two copies of chr\(ca))"
            }
        case .translocation:
            segments = [
                Segment(contig: a.contig, from: nil, to: a.lo, tone: 0, label: "chr\(ca) … \(n(a.lo))"),
                Segment(contig: a.contig, from: a.hi, to: nil, tone: 0, label: "\(n(a.hi)) … chr\(ca)"),
                Segment(contig: b.contig, from: nil, to: b.lo, tone: 1, label: "chr\(cb) … \(n(b.lo))"),
                Segment(contig: b.contig, from: b.hi, to: nil, tone: 1, label: "\(n(b.hi)) … chr\(cb)"),
            ]
            reference = [Row(name: "reference chr\(ca)", pieces: [Piece(0), Piece(1)]),
                         Row(name: "reference chr\(cb)", pieces: [Piece(2), Piece(3)])]
            if p.strand == "+" {
                derived = [Row(name: "derivative 1", pieces: [Piece(0), Piece(3)]),
                           Row(name: "derivative 2", pieces: [Piece(2), Piece(1)])]
            } else {
                derived = [Row(name: "derivative 1", pieces: [Piece(0), Piece(2, reversed: true)]),
                           Row(name: "derivative 2", pieces: [Piece(3, reversed: true), Piece(1)])]
            }
            summary = "t(\(ca);\(cb)): chr\(ca) broken at \(n(a.lo)) and chr\(cb) at \(n(b.lo)); the arms are exchanged"
                + (p.strand == "+" ? " in the same orientation" : " head to head / tail to tail (the chr\(cb) arms join reversed)")
        }
    }
}
