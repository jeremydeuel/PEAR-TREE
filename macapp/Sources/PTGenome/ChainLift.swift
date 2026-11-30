// PTGenome — UCSC .over.chain.gz liftover (pyliftover semantics) + locus lifting (genome.py / locus.py).
import Foundation
import PTBase

public struct LiftedPoint: Equatable, Sendable {
    public var contig: String
    public var pos: Int
    public var strand: String   // "+" | "-"
    public init(contig: String, pos: Int, strand: String) { self.contig = contig; self.pos = pos; self.strand = strand }
}

/// `{"ok","contig","start","end","strand","note"}` = the `lift` object of the LOCUS JSON. `site` is the extra
/// field `locus.lift_locus` returns (hs1 coordinate of the insertion site); it is NOT part of the JSON.
public struct LocusLift: Codable, Equatable, Sendable {
    public var ok = false
    public var contig: String?
    public var start: Int?
    public var end: Int?
    public var strand: String?
    public var note = ""
    public var site: Int?

    public init(ok: Bool = false, contig: String? = nil, start: Int? = nil, end: Int? = nil,
                strand: String? = nil, note: String = "", site: Int? = nil) {
        self.ok = ok; self.contig = contig; self.start = start; self.end = end
        self.strand = strand; self.note = note; self.site = site
    }
    enum CodingKeys: String, CodingKey { case ok, contig, start, end, strand, note }

    public init(from decoder: Decoder) throws {
        let c = try decoder.container(keyedBy: CodingKeys.self)
        ok = try c.decodeIfPresent(Bool.self, forKey: .ok) ?? false
        contig = try c.decodeIfPresent(String.self, forKey: .contig)
        start = try c.decodeIfPresent(Int.self, forKey: .start)
        end = try c.decodeIfPresent(Int.self, forKey: .end)
        strand = try c.decodeIfPresent(String.self, forKey: .strand)
        note = try c.decodeIfPresent(String.self, forKey: .note) ?? ""
    }
    /// Emits explicit nulls like the Python dict does.
    public func encode(to encoder: Encoder) throws {
        var c = encoder.container(keyedBy: CodingKeys.self)
        try c.encode(ok, forKey: .ok)
        try c.encode(contig, forKey: .contig)
        try c.encode(start, forKey: .start)
        try c.encode(end, forKey: .end)
        try c.encode(strand, forKey: .strand)
        try c.encode(note, forKey: .note)
    }
}

/// The discovery-genome locus fields `lift_locus` reads.
public struct LiftInput: Sendable {
    public var contig: String
    public var start: Int
    public var end: Int
    public var gap: Int?
    /// "start" | "end" | nil (one-sided loci: the breakpoint that is only a token)
    public var tokenOn: String?
    public init(contig: String, start: Int, end: Int, gap: Int? = nil, tokenOn: String? = nil) {
        self.contig = contig; self.start = start; self.end = end; self.gap = gap; self.tokenOn = tokenOn
    }
}

/// Result of `lift_interval` (genome.py): `{"ok","contig","start","end","strand","note"}`.
public typealias IntervalLift = LocusLift

/// A chain file parsed into flat per-contig block arrays (no object per block).
/// Query semantics = pyliftover `convert_coordinate`: every block containing the position is a candidate, candidates
/// sorted by chain score (descending, stable), the best one wins; a − strand target gives `target_size-1-pos`.
public final class ChainLift: @unchecked Sendable {
    public let assembly: Assembly
    public let path: String?

    private struct Chain { var score: Int64; var targetName: Int32; var targetSize: Int32; var minus: Bool }
    private struct Blocks {
        var s: [Int32] = [], e: [Int32] = [], t: [Int32] = [], chain: [Int32] = []
        var maxEnd: [Int32] = []         // prefix max of e, for the backwards stab scan
    }
    private var chains: [Chain] = []
    private var targetNames: [String] = []
    private var index: [String: Blocks] = [:]
    public private(set) var blockCount = 0
    public var chainCount: Int { chains.count }

    /// hs1 -> hs1 identity (no chain file).
    public init(identity: ()) { assembly = .hs1; path = nil }

    public init(path: String, assembly: Assembly) throws {
        self.assembly = assembly
        self.path = path
        try parse(path)
    }

    public convenience init(config: RefConfig, assembly: Assembly) throws {
        guard let p = config.chainPath(assembly) else { self.init(identity: ()); return }
        try self.init(path: p, assembly: assembly)
    }

    // MARK: parsing

    private struct Raw { var s: [Int32] = [], e: [Int32] = [], t: [Int32] = [], chain: [Int32] = [] }

    private func parse(_ path: String) throws {
        guard let rd = try? LineReader(path: path) else { throw PTError("cannot open chain \(path)") }
        var raw: [String: Raw] = [:]
        var nameIdx: [String: Int32] = [:]
        var sourceSize: [String: Int] = [:], targetSize: [String: Int] = [:]
        var cur: Int32 = -1
        var sfrom = 0, tfrom = 0
        var srcName = ""
        var inChain = false
        func ints(_ l: String) -> [Int] { l.split(whereSeparator: { $0 == " " || $0 == "\t" }).compactMap { Int($0) } }
        while let line = rd.next() {
            if line.isEmpty || line.hasPrefix("#") { continue }
            if line.hasPrefix("chain") {
                let f = line.split(whereSeparator: { $0 == " " || $0 == "\t" })
                guard f.count >= 12, f[4] == "+", let score = Int64(f[1]), let ssz = Int(f[3]), let ss = Int(f[5]),
                      let tsz = Int(f[8]), let ts = Int(f[10]), f[9] == "+" || f[9] == "-" else {
                    throw PTError("invalid chain header: \(line)")
                }
                srcName = String(f[2])
                let tname = String(f[7])
                if let o = sourceSize[srcName], o != ssz { throw PTError("inconsistent source size for \(srcName)") }
                sourceSize[srcName] = ssz
                if let o = targetSize[tname], o != tsz { throw PTError("inconsistent target size for \(tname)") }
                targetSize[tname] = tsz
                let ni: Int32
                if let i = nameIdx[tname] { ni = i } else { ni = Int32(targetNames.count); targetNames.append(tname); nameIdx[tname] = ni }
                chains.append(Chain(score: score, targetName: ni, targetSize: Int32(tsz), minus: f[9] == "-"))
                cur = Int32(chains.count - 1)
                sfrom = ss; tfrom = ts
                inChain = true
                continue
            }
            guard inChain else { continue }
            let v = ints(line)
            func add(_ size: Int) {
                if size > 0 {   // pyliftover ignores zero-length blocks
                    raw[srcName, default: Raw()].s.append(Int32(sfrom))
                    raw[srcName]!.e.append(Int32(sfrom + size))
                    raw[srcName]!.t.append(Int32(tfrom))
                    raw[srcName]!.chain.append(cur)
                    blockCount += 1
                }
            }
            if v.count == 3 {
                add(v[0]); sfrom += v[0] + v[1]; tfrom += v[0] + v[2]
            } else if v.count == 1 {
                add(v[0]); inChain = false
            } else { throw PTError("bad chain block line: \(line)") }
        }
        for (name, r) in raw {
            var order = Array(0..<r.s.count)
            order.sort { r.s[$0] != r.s[$1] ? r.s[$0] < r.s[$1] : $0 < $1 }
            var b = Blocks()
            b.s.reserveCapacity(order.count); b.e.reserveCapacity(order.count)
            b.t.reserveCapacity(order.count); b.chain.reserveCapacity(order.count); b.maxEnd.reserveCapacity(order.count)
            var mx: Int32 = 0
            for i in order {
                b.s.append(r.s[i]); b.e.append(r.e[i]); b.t.append(r.t[i]); b.chain.append(r.chain[i])
                mx = max(mx, r.e[i]); b.maxEnd.append(mx)
            }
            index[name] = b
        }
    }

    // MARK: querying

    /// `{contig,pos,strand}` for a position in chain-space naming (`chr`-prefixed), nil = unknown contig or unmapped.
    public func convert(_ contig: String, _ pos0: Int) -> LiftedPoint? {
        guard let b = index[contig] else { return nil }
        let x = Int32(truncatingIfNeeded: pos0)
        if pos0 < 0 || pos0 > Int(Int32.max) { return nil }
        // last block with s <= x
        var lo = 0, hi = b.s.count
        while lo < hi { let m = (lo + hi) >> 1; if b.s[m] <= x { lo = m + 1 } else { hi = m } }
        var j = lo - 1
        var best = -1, bestScore = Int64.min
        while j >= 0 && b.maxEnd[j] > x {
            if b.e[j] > x {
                let sc = chains[Int(b.chain[j])].score
                // stable: earlier file order wins ties -> lower chain index; blocks scanned in descending s
                if best < 0 || sc > bestScore || (sc == bestScore && b.chain[j] < b.chain[best]) || (sc == bestScore && b.chain[j] == b.chain[best] && j < best) {
                    best = j; bestScore = sc
                }
            }
            j -= 1
        }
        if best < 0 { return nil }
        let ch = chains[Int(b.chain[best])]
        var rp = Int(b.t[best]) + (pos0 - Int(b.s[best]))
        if ch.minus { rp = Int(ch.targetSize) - 1 - rp }
        return LiftedPoint(contig: targetNames[Int(ch.targetName)], pos: rp, strand: ch.minus ? "-" : "+")
    }

    /// `Genome.lift`: applies the discovery contig naming then converts. hs1 = identity.
    public func lift(_ contig: String, _ pos0: Int) -> LiftedPoint? {
        switch assembly {
        case .hs1: return LiftedPoint(contig: contig, pos: pos0, strand: "+")
        case .grch37: return convert(ChainLift.chr37(contig), pos0)
        case .grch38: return convert(contig.hasPrefix("chr") ? contig : "chr" + contig, pos0)
        }
    }

    /// genome.py `_chr37`
    public static func chr37(_ contig: String) -> String {
        if contig.hasPrefix("chr") { return (contig == "chrMT" || contig == "chrM") ? "chrM" : contig }
        return contig == "MT" ? "chrM" : "chr" + contig
    }

    // MARK: nudge / interval / locus

    /// `_lift_nudged(contig,pos)` / `locus._lift_base(nudge:50)`: lift; if unmappable try ±1..nudge and shift back.
    public func liftNudged(_ contig: String, _ pos: Int, nudge: Int = 50) -> (point: LiftedPoint?, offset: Int) {
        if let r = lift(contig, pos) { return (r, 0) }
        if nudge >= 1 {
            for d in 1...nudge {
                for sgn in [1, -1] {
                    if var r = lift(contig, pos + sgn * d) {
                        let back = r.strand == "+" ? -sgn * d : sgn * d
                        r.pos += back
                        return (r, sgn * d)
                    }
                }
            }
        }
        return (nil, 0)
    }

    private static func signed(_ n: Int) -> String { n >= 0 ? "+\(n)" : "\(n)" }

    /// `Genome.lift_interval`: lift the two breakpoints separately. `start`/`end` may be nil (one-sided).
    public func liftInterval(_ contig: String, start: Int?, end: Int?) -> IntervalLift {
        var out = IntervalLift()
        var notes: [String] = []
        var ps: LiftedPoint?, pe: LiftedPoint?
        for (key, pos) in [("start", start), ("end", end)] {
            guard let pos else { continue }
            let (r, off) = liftNudged(contig, pos)
            guard let r else { notes.append("\(key) \(contig):\(pos) not liftable to hs1"); continue }
            if off != 0 { notes.append("\(key) lifted via \(ChainLift.signed(off)) bp nudge") }
            if key == "start" { ps = r } else { pe = r }
        }
        guard let first = ps ?? pe else { out.note = notes.joined(separator: "; "); return out }
        out.contig = first.contig; out.strand = first.strand
        out.start = ps?.pos; out.end = pe?.pos
        if start == nil { out.start = out.end }
        if end == nil { out.end = out.start }
        if (ps == nil || pe == nil), start != nil, end != nil {
            out.note = notes.joined(separator: "; "); return out
        }
        if let a = ps, let b = pe {
            if a.contig != b.contig || a.strand != b.strand {
                notes.append("breakpoints lift to different contigs/strands")
                out.note = notes.joined(separator: "; "); return out
            }
            if abs(a.pos - b.pos) > abs(end! - start!) + 50 {
                notes.append("lifted breakpoints \(abs(a.pos - b.pos)) bp apart (expected ~\(abs(end! - start!)))")
                out.note = notes.joined(separator: "; "); return out
            }
        }
        out.ok = true
        out.note = notes.joined(separator: "; ")
        return out
    }

    /// `locus.lift_locus`: discovery locus -> hs1 `{ok,contig,start,end,strand,note}` (+`site`), half-open.
    public func liftLocus(_ d: LiftInput) -> LocusLift {
        var out = LocusLift()
        var notes: [String] = []
        let tok = d.tokenOn
        var a: LiftedPoint?, b: LiftedPoint?
        if tok != "start" {
            let (r, off) = liftNudged(d.contig, d.start)
            a = r
            if r == nil { notes.append("start \(d.contig):\(d.start) not liftable") }
            else if off != 0 { notes.append("start lifted via \(ChainLift.signed(off)) bp nudge") }
        }
        if tok != "end" {
            let (r, off) = liftNudged(d.contig, d.end - 1)
            b = r
            if r == nil { notes.append("end \(d.contig):\(d.end) not liftable") }
            else if off != 0 { notes.append("end lifted via \(ChainLift.signed(off)) bp nudge") }
        }
        if a == nil && b == nil {
            out.note = notes.isEmpty ? "not liftable" : notes.joined(separator: "; ")
            return out
        }
        let ref = a ?? b!
        out.contig = ref.contig; out.strand = ref.strand
        let plus = ref.strand == "+"
        let sFromA: Int? = a.map { plus ? $0.pos : $0.pos + 1 }
        let eFromB: Int? = b.map { plus ? $0.pos + 1 : $0.pos }
        var hs: Int?, he: Int?
        if plus { hs = sFromA; he = eFromB } else { hs = eFromB; he = sFromA }
        if let a, let b, a.contig != b.contig || a.strand != b.strand {
            notes.append("breakpoints lift to different contigs/strands")
            out.start = sFromA; out.end = sFromA; out.site = sFromA
            out.note = notes.joined(separator: "; ")
            return out
        }
        if hs == nil { hs = he }
        if he == nil { he = hs }
        out.start = hs; out.end = he
        out.site = sFromA ?? eFromB
        if a != nil, b != nil, let gap = d.gap, abs(he! - hs!) > abs(gap) + 50 {
            notes.append("lifted breakpoints \(abs(he! - hs!)) bp apart (expected ~\(abs(gap)))")
            out.note = notes.joined(separator: "; ")
            return out
        }
        out.ok = !(tok == nil && (a == nil || b == nil))
        out.note = notes.joined(separator: "; ")
        return out
    }
}
