// Port of insertion_review/align.py (Smith-Waterman / Gotoh, numba kernels). Results are identical to the
// Python reference (same scoring, tie-breaking and traceback order); Tests/PTAlignTests prove it against
// Python-generated fixtures.
//
// Conventions (align.py docstring):
// * match +2, mismatch -3, N (any non-ACGT) vs anything -1, affine gaps open -5 / extend -2
//   (a gap of length k costs open + (k-1)*extend).
// * modes: local (Smith-Waterman) and glocal (query end-to-end, reference local).
// * strand = strand of the QUERY vs the ref; for "-" the reverse complement was aligned, qAln shows it
//   along ref +, while qStart/qEnd are coordinates on the ORIGINAL query (0-based half-open).
// * CIGAR alphabet = X I D in reference order, no soft clips; match line '|' '.' ' '.
// * identity = identical columns / all columns (gap columns count).
//
// Concurrency: every function is safe to call from several threads at once. DP scratch memory lives in a
// per-thread workspace (pthread TLS) reused across calls; traceback matrices above 8 MB are allocated per
// call and freed immediately so a workspace never pins a huge buffer.
import Foundation
import PTBase

// MARK: - Public value types

public enum Strand: String, Codable, Sendable, Hashable {
    case plus = "+"
    case minus = "-"
}

public enum AlignMode: String, Sendable {
    case local, glocal
}

public struct AlignParams: Sendable, Equatable {
    public var match: Int32
    public var mismatch: Int32
    public var nScore: Int32
    public var gapOpen: Int32
    public var gapExtend: Int32
    public init(match: Int32 = 2, mismatch: Int32 = -3, nScore: Int32 = -1, gapOpen: Int32 = -5, gapExtend: Int32 = -2) {
        self.match = match; self.mismatch = mismatch; self.nScore = nScore
        self.gapOpen = gapOpen; self.gapExtend = gapExtend
    }
    /// align.DEFAULT_PARAMS
    public static let `default` = AlignParams()
}

/// align.Alignment. Coordinates relative to the ref passed in, 0-based half-open.
public struct Alignment: Codable, Equatable, Sendable {
    public var score: Int
    public var qStart: Int
    public var qEnd: Int
    public var rStart: Int
    public var rEnd: Int
    public var strand: Strand
    public var cigar: String
    public var qAln: String
    public var match: String
    public var rAln: String
    public var identity: Double
    public var mismatches: Int
    public var gaps: Int
    public var qlen: Int

    public init(score: Int, qStart: Int, qEnd: Int, rStart: Int, rEnd: Int, strand: Strand, cigar: String,
                qAln: String, match: String, rAln: String, identity: Double, mismatches: Int, gaps: Int, qlen: Int) {
        self.score = score; self.qStart = qStart; self.qEnd = qEnd; self.rStart = rStart; self.rEnd = rEnd
        self.strand = strand; self.cigar = cigar; self.qAln = qAln; self.match = match; self.rAln = rAln
        self.identity = identity; self.mismatches = mismatches; self.gaps = gaps; self.qlen = qlen
    }

    enum CodingKeys: String, CodingKey {
        case score, strand, cigar, match, identity, mismatches, gaps, qlen
        case qStart = "q_start", qEnd = "q_end", rStart = "r_start", rEnd = "r_end"
        case qAln = "q_aln", rAln = "r_aln"
    }
}

/// One `map_to_window` hit: `Alignment.to_dict()` + absolute `start`/`end` (+ `second_best_score` on the
/// first hit). Encodes flat, exactly like the Python dict; alignment fields readable directly (`hit.score`).
@dynamicMemberLookup
public struct WindowHit: Codable, Equatable, Sendable {
    public var alignment: Alignment
    public var start: Int
    public var end: Int
    /// Only set on the first hit of a `mapToWindow` result.
    public var secondBestScore: Int?

    public subscript<T>(dynamicMember kp: KeyPath<Alignment, T>) -> T { alignment[keyPath: kp] }

    enum CodingKeys: String, CodingKey { case start, end, secondBestScore = "second_best_score" }

    public init(alignment: Alignment, start: Int, end: Int, secondBestScore: Int? = nil) {
        self.alignment = alignment; self.start = start; self.end = end; self.secondBestScore = secondBestScore
    }
    public init(from decoder: Decoder) throws {
        alignment = try Alignment(from: decoder)
        let c = try decoder.container(keyedBy: CodingKeys.self)
        start = try c.decode(Int.self, forKey: .start)
        end = try c.decode(Int.self, forKey: .end)
        secondBestScore = try c.decodeIfPresent(Int.self, forKey: .secondBestScore)
    }
    public func encode(to encoder: Encoder) throws {
        try alignment.encode(to: encoder)
        var c = encoder.container(keyedBy: CodingKeys.self)
        try c.encode(start, forKey: .start)
        try c.encode(end, forKey: .end)
        try c.encodeIfPresent(secondBestScore, forKey: .secondBestScore)
    }
}

/// align._Prepared: a query upper-cased, reverse-complemented and encoded on both strands.
public struct PreparedQuery: Sendable {
    /// upper-case query (as passed)
    public let seq: [UInt8]
    /// reverse complement of `seq` (align.revcomp, IUPAC-aware)
    public let rc: [UInt8]
    public let fwd: [UInt8]
    public let rev: [UInt8]
    public var qlen: Int { seq.count }

    public init(_ s: String) { self.init(bytes: Array(s.utf8)) }
    public init(bytes: [UInt8]) {
        let up = Align.upper(bytes)
        seq = up
        rc = Align.revcomp(up)
        fwd = Align.encode(up)
        rev = Align.encode(rc)
    }
}

/// A reference sequence and its codes (encode once, align many times). `seq` is kept exactly as given
/// (align._best does not upper-case: lower-case ref bases show up in `rAln`); `swAlign`/`mapToWindow`
/// upper-case the ref first, like the Python.
public struct EncodedRef: Sendable {
    public let seq: [UInt8]
    public let codes: [UInt8]
    public var count: Int { seq.count }
    public init(_ s: String) { self.init(bytes: Array(s.utf8)) }
    public init(bytes: [UInt8]) { seq = bytes; codes = Align.encode(bytes) }
}

// MARK: - Python-compatible rounding

/// Python `round(x, ndigits)` (correctly rounded on the exact binary value, ties to even).
public func pyRound(_ x: Double, _ ndigits: Int) -> Double {
    if !x.isFinite { return x }
    return Double(String(format: "%.\(ndigits)f", x)) ?? x
}

// MARK: - Public API

public enum Align {
    static let NEG: Int32 = -(1 << 28)

    static let encTable: [UInt8] = {
        var t = [UInt8](repeating: 4, count: 256)
        for (i, c) in "ACGT".utf8.enumerated() { t[Int(c)] = UInt8(i); t[Int(c) + 32] = UInt8(i) }
        return t
    }()
    static let compTable: [UInt8] = {
        var t = [UInt8](repeating: 0, count: 256)
        for i in 0..<256 { t[i] = UInt8(i) }
        let a = Array("ACGTNacgtnRYKMrykmBVDHbvdh".utf8), b = Array("TGCANtgcanYRMKyrmkVBHDvbhd".utf8)
        for k in 0..<a.count { t[Int(a[k])] = b[k] }
        return t
    }()

    /// align.encode: A0 C1 G2 T3, anything else 4 (case-insensitive).
    public static func encode(_ s: [UInt8]) -> [UInt8] {
        encTable.withUnsafeBufferPointer { t in s.map { t[Int($0)] } }
    }
    public static func encode(_ s: String) -> [UInt8] { encode(Array(s.utf8)) }

    /// align.revcomp: IUPAC-aware reverse complement, case preserved.
    public static func revcomp(_ s: [UInt8]) -> [UInt8] {
        compTable.withUnsafeBufferPointer { t in s.reversed().map { t[Int($0)] } }
    }
    public static func revcomp(_ s: String) -> String { String(decoding: revcomp(Array(s.utf8)), as: UTF8.self) }

    /// ASCII upper-case (Python str.upper on ASCII input).
    public static func upper(_ s: [UInt8]) -> [UInt8] { s.map { ($0 >= 97 && $0 <= 122) ? $0 - 32 : $0 } }

    /// align.sw_align. `strand` restricts to one strand (overrides bothStrands). nil if either is empty
    /// or (local) nothing scores > 0.
    public static func swAlign(_ query: String, _ ref: String, mode: AlignMode = .local, bothStrands: Bool = true,
                               params: AlignParams = .default, strand: Strand? = nil) -> Alignment? {
        swAlign(Array(query.utf8), Array(ref.utf8), mode: mode, bothStrands: bothStrands, params: params, strand: strand)
    }

    public static func swAlign(_ query: [UInt8], _ ref: [UInt8], mode: AlignMode = .local, bothStrands: Bool = true,
                               params: AlignParams = .default, strand: Strand? = nil) -> Alignment? {
        if query.isEmpty || ref.isEmpty { return nil }
        let strands: [Strand] = strand.map { [$0] } ?? (bothStrands ? [.plus, .minus] : [.plus])
        return best(PreparedQuery(bytes: query), EncodedRef(bytes: upper(ref)), glocal: mode == .glocal,
                    strands: strands, params: params)
    }

    /// align._best: best alignment of a prepared query vs a ref (codes precomputed). With two strands the
    /// forward and reverse-complement queries are scanned and labelled strands[0], strands[1] (as Python,
    /// which always passes ("+", "-")). Local hits scoring below `minScore` return nil.
    public static func best(_ pq: PreparedQuery, _ ref: EncodedRef, glocal: Bool, strands: [Strand],
                            params: AlignParams = .default, minScore: Int = 1) -> Alignment? {
        if ref.count == 0 || pq.qlen == 0 || strands.isEmpty { return nil }
        let ws = Workspace.current
        let n = ref.count
        let ns = strands.count == 2 ? 2 : 1
        let sc = ws.buf(.colScore, ns * (n + 1), Int32.self)
        let st = ws.buf(.colStart, ns * (n + 1), Int32.self)
        scan(pq, ref.codes, glocal: glocal, strands: strands, p: params, sc: sc, st: st, ws: ws)
        // np.argmax over sc[:, 1:] row-major: first maximum
        var bk = 0, bj = 1, bv = sc[1]
        for k in 0..<ns {
            let row = sc + k * (n + 1)
            for j in 1...n where row[j] > bv { bv = row[j]; bk = k; bj = j }
        }
        if !glocal && Int(bv) < minScore { return nil }
        let start = Int(st[bk * (n + 1) + bj])
        return trace(pq, ref, glocal: glocal, strand: strands[bk], start: start, end: bj, p: params, ws: ws)
    }

    /// align.map_to_window: all non-overlapping hits best-first (both strands); hits must pass
    /// `minIdentity` and `qEnd - qStart >= minAligned`; the first hit carries `secondBestScore` (best
    /// other pick, not subject to the filters; 0 if none). start/end = rStart/rEnd + offset.
    public static func mapToWindow(_ query: String, _ ref: String, offset: Int = 0, minIdentity: Double = 0.85,
                                   minAligned: Int = 20, maxHits: Int = 5, mode: AlignMode = .local,
                                   params: AlignParams = .default) -> [WindowHit] {
        mapToWindow(Array(query.utf8), Array(ref.utf8), offset: offset, minIdentity: minIdentity,
                    minAligned: minAligned, maxHits: maxHits, mode: mode, params: params)
    }

    public static func mapToWindow(_ query: [UInt8], _ ref: [UInt8], offset: Int = 0, minIdentity: Double = 0.85,
                                   minAligned: Int = 20, maxHits: Int = 5, mode: AlignMode = .local,
                                   params: AlignParams = .default) -> [WindowHit] {
        if query.isEmpty || ref.isEmpty { return [] }
        return mapToWindow(PreparedQuery(bytes: query), EncodedRef(bytes: upper(ref)), offset: offset,
                           minIdentity: minIdentity, minAligned: minAligned, maxHits: maxHits, mode: mode, params: params)
    }

    /// map_to_window on a prepared query and an encoded window. The window must already be upper-case
    /// (`EncodedRef(bytes: Align.upper(...))`) for output identical to the String overload. Lets a caller map
    /// many queries into one window without re-encoding it.
    public static func mapToWindow(_ pq: PreparedQuery, _ ref: EncodedRef, offset: Int = 0, minIdentity: Double = 0.85,
                                   minAligned: Int = 20, maxHits: Int = 5, mode: AlignMode = .local,
                                   params: AlignParams = .default) -> [WindowHit] {
        if pq.qlen == 0 || ref.count == 0 { return [] }
        let glocal = mode == .glocal
        let ws = Workspace.current
        let n = ref.count
        let strands: [Strand] = [.plus, .minus]
        let sc = ws.buf(.colScore, 2 * (n + 1), Int32.self)
        let st = ws.buf(.colStart, 2 * (n + 1), Int32.self)
        scan(pq, ref.codes, glocal: glocal, strands: strands, p: params, sc: sc, st: st, ws: ws)
        let floor = glocal ? Int(NEG) + 1 : 1
        let picks = pickNonOverlapping(sc, st, n1: n + 1, nstrand: 2, maxk: max(2, 3 * maxHits), floor: floor)
        var hits: [WindowHit] = []
        var firstPick = -1
        for (pIdx, p) in picks.enumerated() {
            if hits.count >= maxHits { break }
            let aln = trace(pq, ref, glocal: glocal, strand: strands[p.strand], start: p.start, end: p.end, p: params, ws: ws)
            if aln.identity < minIdentity || (aln.qEnd - aln.qStart) < minAligned { continue }
            if hits.isEmpty { firstPick = pIdx }
            hits.append(WindowHit(alignment: aln, start: aln.rStart + offset, end: aln.rEnd + offset))
        }
        if !hits.isEmpty {
            var m: Int? = nil
            for (k, p) in picks.enumerated() where k != firstPick { m = max(m ?? Int.min, p.score) }
            hits[0].secondBestScore = m ?? 0
        }
        return hits
    }

    // MARK: - kernels

    struct Pick { var strand: Int; var end: Int; var start: Int; var score: Int }

    /// _pick_nonoverlapping: repeatedly take the best column whose [start, end) overlaps no accepted interval
    /// (strict >, so ties go to strand 0 and the smallest end).
    static func pickNonOverlapping(_ scores: UnsafeMutablePointer<Int32>, _ starts: UnsafeMutablePointer<Int32>,
                                   n1: Int, nstrand: Int, maxk: Int, floor: Int) -> [Pick] {
        var acc: [Pick] = []
        while acc.count < maxk {
            var bs = Int32(clamping: floor - 1), bst = -1, bj = -1
            for s in 0..<nstrand {
                let row = scores + s * n1, srow = starts + s * n1
                var j = 1
                while j < n1 {
                    let sc = row[j]
                    if sc > bs {
                        let stt = Int(srow[j])
                        var ok = true
                        for a in acc where stt < a.end && j > a.start { ok = false; break }
                        if ok { bs = sc; bst = s; bj = j }
                    }
                    j += 1
                }
            }
            if bj < 0 { break }
            acc.append(Pick(strand: bst, end: bj, start: Int(starts[bst * n1 + bj]), score: Int(bs)))
        }
        return acc
    }

    static func scan(_ pq: PreparedQuery, _ r: [UInt8], glocal: Bool, strands: [Strand], p: AlignParams,
                     sc: UnsafeMutablePointer<Int32>, st: UnsafeMutablePointer<Int32>, ws: Workspace) {
        let n = r.count
        r.withUnsafeBufferPointer { rb in
            if strands.count == 2 {
                pq.fwd.withUnsafeBufferPointer { qa in
                    pq.rev.withUnsafeBufferPointer { qb in
                        if glocal {
                            scorePass2Core(qa, qb, rb, true, p, sc, st, sc + (n + 1), st + (n + 1), ws)
                        } else {
                            scorePass2Core(qa, qb, rb, false, p, sc, st, sc + (n + 1), st + (n + 1), ws)
                        }
                    }
                }
            } else {
                (strands[0] == .plus ? pq.fwd : pq.rev).withUnsafeBufferPointer { q in scorePass(q, rb, glocal, p, sc, st, ws) }
            }
        }
    }

    @inline(__always)
    static func sub(_ a: UInt8, _ b: UInt8, _ p: AlignParams) -> Int32 {
        if a == 4 || b == 4 { return p.nScore }
        return a == b ? p.match : p.mismatch
    }

    static func scorePass(_ q: UnsafeBufferPointer<UInt8>, _ r: UnsafeBufferPointer<UInt8>, _ glocal: Bool, _ p: AlignParams,
                          _ colscore: UnsafeMutablePointer<Int32>, _ colstart: UnsafeMutablePointer<Int32>, _ ws: Workspace) {
        if glocal { scorePassCore(q, r, true, p, colscore, colstart, ws) } else { scorePassCore(q, r, false, p, colscore, colstart, ws) }
    }

    /// _score_pass: colscore[j]/colstart[j] (j = 1..n) = best score of an alignment ending at ref column j
    /// and that alignment's ref start (start propagation through H/E/F).
    @inline(__always)
    static func scorePassCore(_ q: UnsafeBufferPointer<UInt8>, _ r: UnsafeBufferPointer<UInt8>, _ glocal: Bool, _ p: AlignParams,
                              _ colscore: UnsafeMutablePointer<Int32>, _ colstart: UnsafeMutablePointer<Int32>, _ ws: Workspace) {
        let m = q.count, n = r.count
        let go = p.gapOpen, ge = p.gapExtend
        let NEG = Align.NEG
        let prof = ws.buf(.prof, 5 * m, Int32.self)
        for c in 0..<5 {
            for i in 0..<m { prof[c * m + i] = sub(q[i], UInt8(c), p) }
        }
        // interleaved state: (H, SH, E, SE) per query row -> one cache line stream
        let S = ws.buf(.state, 4 * (m + 1), Int32.self)
        S[0] = 0; S[1] = 0; S[2] = NEG; S[3] = 0
        for i in 1...m {
            S[4 * i] = glocal ? go &+ ge &* Int32(i - 1) : 0
            S[4 * i + 1] = 0; S[4 * i + 2] = NEG; S[4 * i + 3] = 0
        }
        colscore[0] = glocal ? S[4 * m] : 0
        colstart[0] = 0
        if n == 0 { return }
        for j in 1...n {
            let pr = prof + Int(r[j - 1]) * m - 1   // pr[i] = prof[c, i-1]
            var diag: Int32 = 0, sdiag = Int32(j - 1)
            var hup: Int32 = 0, shup = Int32(j)
            var F = NEG, SF: Int32 = 0
            var best: Int32 = 0, bests = Int32(j)
            let jj = Int32(j)
            var cell = S + 4
            for i in 1...m {
                let hleft = cell[0], sleft = cell[1]
                var e = cell[2] &+ ge, se = cell[3]
                if hleft &+ go >= e { e = hleft &+ go; se = sleft }
                cell[2] = e; cell[3] = se
                F = F &+ ge
                if hup &+ go >= F { F = hup &+ go; SF = shup }
                var h = diag &+ pr[i], sh = sdiag
                if e > h { h = e; sh = se }
                if F > h { h = F; sh = SF }
                if !glocal {
                    if h <= 0 { h = 0; sh = jj } else if h > best { best = h; bests = sh }
                }
                diag = hleft; sdiag = sleft
                cell[0] = h; cell[1] = sh
                hup = h; shup = sh
                cell += 4
            }
            if glocal { colscore[j] = S[4 * m]; colstart[j] = S[4 * m + 1] } else { colscore[j] = best; colstart[j] = bests }
        }
    }

    /// _score_pass2: forward and reverse-complement query (equal length) in one sweep over r, the two
    /// independent recurrences interleaved for instruction-level parallelism. Same results as two
    /// scorePassCore calls.
    @inline(__always)
    static func scorePass2Core(_ qa: UnsafeBufferPointer<UInt8>, _ qb: UnsafeBufferPointer<UInt8>,
                               _ r: UnsafeBufferPointer<UInt8>, _ glocal: Bool, _ p: AlignParams,
                               _ csA: UnsafeMutablePointer<Int32>, _ stA: UnsafeMutablePointer<Int32>,
                               _ csB: UnsafeMutablePointer<Int32>, _ stB: UnsafeMutablePointer<Int32>, _ ws: Workspace) {
        let m = qa.count, n = r.count
        let go = p.gapOpen, ge = p.gapExtend
        let NEG = Align.NEG
        // profile rows: [c][i] interleaved as (a, b) pairs
        let prof = ws.buf(.prof, 10 * m, Int32.self)
        for c in 0..<5 {
            for i in 0..<m {
                prof[(c * m + i) * 2] = sub(qa[i], UInt8(c), p)
                prof[(c * m + i) * 2 + 1] = sub(qb[i], UInt8(c), p)
            }
        }
        let S = ws.buf(.state, 8 * (m + 1), Int32.self)
        for i in 0...m {
            let v: Int32 = (glocal && i > 0) ? go &+ ge &* Int32(i - 1) : 0
            S[8 * i] = v; S[8 * i + 1] = 0; S[8 * i + 2] = NEG; S[8 * i + 3] = 0
            S[8 * i + 4] = v; S[8 * i + 5] = 0; S[8 * i + 6] = NEG; S[8 * i + 7] = 0
        }
        csA[0] = glocal ? S[8 * m] : 0; csB[0] = csA[0]
        stA[0] = 0; stB[0] = 0
        if n == 0 { return }
        for j in 1...n {
            let pr = prof + (Int(r[j - 1]) * m - 1) * 2   // pr[2i], pr[2i+1] = query row i (1-based)
            let jj = Int32(j)
            var da: Int32 = 0, db: Int32 = 0, sda = jj - 1, sdb = jj - 1
            var ua: Int32 = 0, ub: Int32 = 0, sua = jj, sub_ = jj
            var Fa = NEG, Fb = NEG, SFa: Int32 = 0, SFb: Int32 = 0
            var besta: Int32 = 0, bestb: Int32 = 0, bsa = jj, bsb = jj
            var cell = S + 8
            var pp = pr + 2
            for _ in 1...m {
                let la = cell[0], sla = cell[1], lb = cell[4], slb = cell[5]
                var ea = cell[2] &+ ge, sea = cell[3]
                var eb = cell[6] &+ ge, seb = cell[7]
                if la &+ go >= ea { ea = la &+ go; sea = sla }
                if lb &+ go >= eb { eb = lb &+ go; seb = slb }
                cell[2] = ea; cell[3] = sea; cell[6] = eb; cell[7] = seb
                Fa = Fa &+ ge; Fb = Fb &+ ge
                if ua &+ go >= Fa { Fa = ua &+ go; SFa = sua }
                if ub &+ go >= Fb { Fb = ub &+ go; SFb = sub_ }
                var ha = da &+ pp[0], sha = sda
                var hb = db &+ pp[1], shb = sdb
                if ea > ha { ha = ea; sha = sea }
                if eb > hb { hb = eb; shb = seb }
                if Fa > ha { ha = Fa; sha = SFa }
                if Fb > hb { hb = Fb; shb = SFb }
                if !glocal {
                    if ha <= 0 { ha = 0; sha = jj } else if ha > besta { besta = ha; bsa = sha }
                    if hb <= 0 { hb = 0; shb = jj } else if hb > bestb { bestb = hb; bsb = shb }
                }
                da = la; db = lb; sda = sla; sdb = slb
                cell[0] = ha; cell[1] = sha; cell[4] = hb; cell[5] = shb
                ua = ha; ub = hb; sua = sha; sub_ = shb
                cell += 8
                pp += 2
            }
            if glocal {
                csA[j] = S[8 * m]; stA[j] = S[8 * m + 1]
                csB[j] = S[8 * m + 4]; stB[j] = S[8 * m + 5]
            } else {
                csA[j] = besta; stA[j] = bsa; csB[j] = bestb; stB[j] = bsb
            }
        }
    }

    /// _traceback: full Gotoh DP of q vs r with a direction matrix; the alignment ENDS at the last column
    /// of r. Returns (score, qStart, qEnd, rStart, ops in forward order: 0 '=' 1 'X' 2 'I' 3 'D').
    static func traceback(_ q: UnsafeBufferPointer<UInt8>, _ r: UnsafeBufferPointer<UInt8>, _ glocal: Bool,
                          _ p: AlignParams, _ ws: Workspace) -> (Int32, Int, Int, Int, [UInt8]) {
        let m = q.count, n = r.count
        let go = p.gapOpen, ge = p.gapExtend
        let NEG = Align.NEG
        let stride = m + 1
        let tbCount = (m + 1) * (n + 1)
        let big = tbCount > Workspace.maxPersistentTB
        let tb: UnsafeMutablePointer<UInt8> = big ? .allocate(capacity: tbCount) : ws.buf(.tb, tbCount, UInt8.self)
        defer { if big { tb.deallocate() } }
        let H = ws.buf(.tH, m + 1, Int32.self), E = ws.buf(.tE, m + 1, Int32.self)
        H[0] = 0; E[0] = NEG
        for i in 1...m {
            H[i] = glocal ? go &+ ge &* Int32(i - 1) : 0
            E[i] = NEG
        }
        if n > 0 {
            for j in 1...n {
                let rc = r[j - 1]
                var diag = H[0]
                H[0] = 0
                var F = NEG
                let col = tb + j * stride
                var hprev: Int32 = 0   // H[i-1] of this column
                for i in 1...m {
                    let hleft = H[i]
                    var code: UInt8 = 0
                    let e1 = hleft &+ go, e2 = E[i] &+ ge
                    let ei: Int32
                    if e1 >= e2 { ei = e1 } else { ei = e2; code |= 4 }
                    E[i] = ei
                    let f1 = hprev &+ go, f2 = F &+ ge
                    if f1 >= f2 { F = f1 } else { F = f2; code |= 8 }
                    var h = diag &+ sub(q[i - 1], rc, p)
                    var src: UInt8 = 1
                    if ei > h { h = ei; src = 2 }
                    if F > h { h = F; src = 3 }
                    if !glocal && h <= 0 { h = 0; src = 0 }
                    col[i] = code | src
                    diag = hleft
                    H[i] = h
                    hprev = h
                }
            }
        }
        // H now holds the last column
        var bi: Int
        if glocal {
            bi = m
        } else {
            bi = 0
            var bs: Int32 = 0
            for i in 1...m where H[i] > bs { bs = H[i]; bi = i }
        }
        let score = H[bi]
        var ops: [UInt8] = []
        ops.reserveCapacity(m + n + 2)
        var i = bi, j = n, state = 0
        while i > 0 {
            if j == 0 {
                if glocal { ops.append(2); i -= 1; continue }
                break
            }
            let c = tb[j * stride + i]
            if state == 0 {
                let src = c & 3
                if src == 0 { break }
                if src == 1 {
                    ops.append((q[i - 1] == r[j - 1] && q[i - 1] != 4) ? 0 : 1)
                    i -= 1; j -= 1
                } else if src == 2 {
                    state = 1
                } else {
                    state = 2
                }
            } else if state == 1 {
                ops.append(3)
                if c & 4 == 0 { state = 0 }
                j -= 1
            } else {
                ops.append(2)
                if c & 8 == 0 { state = 0 }
                i -= 1
            }
        }
        ops.reverse()
        return (score, i, bi, j, ops)
    }

    /// _trace + _build: traceback on ref[start-pad, end) and the gapped strings.
    static func trace(_ pq: PreparedQuery, _ ref: EncodedRef, glocal: Bool, strand: Strand, start: Int, end: Int,
                      p: AlignParams, ws: Workspace, pad: Int = 6) -> Alignment {
        let s0 = max(0, start - pad)
        let qc = strand == .plus ? pq.fwd : pq.rev
        let qs = strand == .plus ? pq.seq : pq.rc
        let (score, qi0, qi1, rj0, ops) = qc.withUnsafeBufferPointer { q in
            ref.codes.withUnsafeBufferPointer { rb in
                traceback(q, UnsafeBufferPointer(rebasing: rb[s0..<end]), glocal, p, ws)
            }
        }
        return build(qs, ref.seq, s0, score: score, qi0: qi0, qi1: qi1, rj0: rj0, rj1: end - s0, ops: ops,
                     strand: strand, qlen: pq.qlen)
    }

    static let opChars: [Character] = ["=", "X", "I", "D"]

    static func build(_ qs: [UInt8], _ rfull: [UInt8], _ rOff: Int, score: Int32, qi0: Int, qi1: Int, rj0: Int, rj1: Int,
                      ops: [UInt8], strand: Strand, qlen: Int) -> Alignment {
        let k = ops.count
        var qa = [UInt8](), ml = [UInt8](), ra = [UInt8](), cig = ""
        qa.reserveCapacity(k); ml.reserveCapacity(k); ra.reserveCapacity(k)
        var i = qi0, j = rOff + rj0
        var nm = 0, nx = 0, ng = 0
        var last: UInt8 = 255, run = 0
        let BAR = UInt8(ascii: "|"), DOT = UInt8(ascii: "."), SP = UInt8(ascii: " "), DASH = UInt8(ascii: "-")
        for o in ops {
            switch o {
            case 0, 1:
                qa.append(qs[i]); ra.append(rfull[j]); ml.append(o == 0 ? BAR : DOT)
                i += 1; j += 1
                if o == 0 { nm += 1 } else { nx += 1 }
            case 2:
                qa.append(qs[i]); ra.append(DASH); ml.append(SP); i += 1; ng += 1
            default:
                qa.append(DASH); ra.append(rfull[j]); ml.append(SP); j += 1; ng += 1
            }
            if o == last { run += 1 } else {
                if run > 0 { cig += String(run); cig.append(opChars[Int(last)]) }
                last = o; run = 1
            }
        }
        if run > 0 { cig += String(run); cig.append(opChars[Int(last)]) }
        let qStart: Int, qEnd: Int
        if strand == .plus { qStart = qi0; qEnd = qi1 } else { qStart = qlen - qi1; qEnd = qlen - qi0 }
        return Alignment(score: Int(score), qStart: qStart, qEnd: qEnd, rStart: rOff + rj0, rEnd: rOff + rj1,
                         strand: strand, cigar: cig, qAln: String(decoding: qa, as: UTF8.self),
                         match: String(decoding: ml, as: UTF8.self), rAln: String(decoding: ra, as: UTF8.self),
                         identity: k > 0 ? Double(nm) / Double(k) : 0.0, mismatches: nx, gaps: ng, qlen: qlen)
    }
}

// MARK: - Per-thread DP workspace

final class Workspace {
    enum Slot: Int, CaseIterable { case colScore, colStart, prof, state, tb, tH, tE }
    /// traceback matrices larger than this are allocated per call (8 MB)
    static let maxPersistentTB = 8 << 20

    private var ptrs = [UnsafeMutableRawPointer?](repeating: nil, count: Slot.allCases.count)
    private var caps = [Int](repeating: 0, count: Slot.allCases.count)

    @inline(__always)
    func buf<T>(_ slot: Slot, _ count: Int, _: T.Type) -> UnsafeMutablePointer<T> {
        let bytes = max(1, count) * MemoryLayout<T>.stride
        let s = slot.rawValue
        if bytes > caps[s] {
            ptrs[s]?.deallocate()
            let cap = max(bytes, caps[s] * 3 / 2)
            ptrs[s] = UnsafeMutableRawPointer.allocate(byteCount: cap, alignment: 16)
            caps[s] = cap
        }
        return ptrs[s]!.assumingMemoryBound(to: T.self)
    }

    /// bytes currently held by this thread's workspace
    var residentBytes: Int { caps.reduce(0, +) }

    deinit { for p in ptrs { p?.deallocate() } }

    private static let key: pthread_key_t = {
        var k = pthread_key_t()
        pthread_key_create(&k) { p in Unmanaged<Workspace>.fromOpaque(p).release() }
        return k
    }()

    static var current: Workspace {
        if let p = pthread_getspecific(key) { return Unmanaged<Workspace>.fromOpaque(p).takeUnretainedValue() }
        let w = Workspace()
        pthread_setspecific(key, Unmanaged.passRetained(w).toOpaque())
        return w
    }
}
