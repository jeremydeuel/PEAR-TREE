// reconstruct.py steps 2 + 5: element chains, reads on the model, polishing, pileup, consensus tracks.
import Foundation
import PTAlign
import PTModels

/// One chain() segment (query coordinates).
struct ChainSeg {
    var qStart: Int, qEnd: Int
    var strand: String
    var consStart: Int, consEnd: Int
    var score: Int
    var identity: Double
    var mismatches: Int, gaps: Int
    var aln: AlignmentText
    var element: String? = nil
    var secondary = false
}

/// chain: iterative local alignment of seq to a consensus on both strands (masked = already explained).
func chain(_ seq: Bytes, _ ent: ConsEntry, masked: [(Int, Int)] = [], maxSegs: Int = 10) -> [ChainSeg] {
    var s = upper(seq)
    for (a, b) in masked { for i in a..<b { s[i] = C.N } }
    var segs: [ChainSeg] = []
    for _ in 0..<maxSegs {
        if s.reduce(0, { $0 + ($1 != C.N ? 1 : 0) }) < SEG_MIN { break }
        guard let a = best(PreparedQuery(bytes: s), ent.ref, BOTH),
              a.qEnd - a.qStart >= SEG_MIN, a.score >= SEG_MIN_SCORE else { break }
        let q = Array(a.qAln.utf8), r = Array(a.rAln.utf8)
        var n = 0, same = 0
        for k in 0..<q.count where q[k] != C.N {
            n += 1
            if q[k] == r[k] { same += 1 }
        }
        let ident = Double(same) / Double(max(1, n))
        for i in a.qStart..<a.qEnd { s[i] = C.N }
        if ident < SEG_MIN_ID { continue }
        segs.append(ChainSeg(qStart: a.qStart, qEnd: a.qEnd, strand: a.strand.rawValue, consStart: a.rStart,
                             consEnd: a.rEnd, score: a.score, identity: pyRound(ident, 4), mismatches: a.mismatches,
                             gaps: a.gaps, aln: AlignmentText(q: a.qAln, m: a.match, r: a.rAln)))
    }
    return stableSorted(segs, by: { $0.qStart })
}

/// _uncovered
func uncovered(_ n: Int, _ ivs: [(Int, Int)], _ minLen: Int) -> [(Int, Int)] {
    var out: [(Int, Int)] = []
    var pos = 0
    for (a, b) in ivs.sorted(by: { $0.0 != $1.0 ? $0.0 < $1.0 : $0.1 < $1.1 }) {
        if a - pos >= minLen { out.append((pos, a)) }
        pos = max(pos, b)
    }
    if n - pos >= minLen { out.append((pos, n)) }
    return out
}

/// _ops: alignment -> [model_pos, X|I|D, bases]
func ops(_ a: Alignment) -> [AlignOp] {
    var out: [AlignOp] = []
    var j = a.rStart
    let q = Array(a.qAln.utf8), r = Array(a.rAln.utf8)
    for k in 0..<q.count {
        let x = q[k], y = r[k]
        if x != C.dash && y != C.dash {
            if x != y { out.append(AlignOp(pos: j, op: "X", bases: str([x]))) }
            j += 1
        } else if x == C.dash {
            if let l = out.last, l.op == "D", l.pos + l.bases.utf8.count == j {
                out[out.count - 1].bases += str([y])
            } else {
                out.append(AlignOp(pos: j, op: "D", bases: str([y])))
            }
            j += 1
        } else {
            if let l = out.last, l.op == "I", l.pos == j {
                out[out.count - 1].bases += str([x])
            } else {
                out.append(AlignOp(pos: j, op: "I", bases: str([x])))
            }
        }
    }
    return out
}

/// place: best placement of one read on the model (+ split part for a long unaligned end).
/// `anchor` (CLIP reads): the read's own junction. A free placement that misses it is replaced by one pinned there.
func place(_ seq: Bytes, _ model: EncodedRef, anchor: ClipAnchor? = nil) -> ReadPlacement? {
    let pq = PreparedQuery(bytes: seq)
    var a = best(pq, model, BOTH)
    if let x = a, x.qEnd - x.qStart < 20 { a = nil }
    if let anchor, !atOwnJunction(a, anchor), let pinned = anchoredAlignment(seq, model.seq, anchor),
       a == nil || a!.identity < ANCHOR_KEEP_FREE_ID || pinned.identity >= a!.identity - 0.02 { a = pinned }
    guard let a else { return nil }
    var d = ReadPlacement(start: a.rStart, end: a.rEnd, strand: a.strand.rawValue, qStart: a.qStart, qEnd: a.qEnd,
                          qlen: a.qlen, identity: pyRound(a.identity, 4), mismatches: a.mismatches, gaps: a.gaps,
                          score: a.score, ops: ops(a), aln: AlignmentText(q: a.qAln, m: a.match, r: a.rAln))
    let left = a.qStart, right = a.qlen - a.qEnd
    if max(left, right) >= 20 {
        let sub = left >= right ? sl(seq, nil, a.qStart) : sl(seq, a.qEnd, nil)
        let off = left >= right ? 0 : a.qEnd
        if let b = best(PreparedQuery(bytes: sub), model, BOTH), b.qEnd - b.qStart >= 20, b.identity >= 0.85 {
            d.split = SplitPlacement(start: b.rStart, end: b.rEnd, strand: b.strand.rawValue, qStart: off + b.qStart,
                                     qEnd: off + b.qEnd, identity: pyRound(b.identity, 4), ops: ops(b))
        }
    }
    maskPostHomopolymer(&d)
    return d
}

// MARK: - junction-anchored placement of clip reads
//
// A CLIP read was found by the pipeline as flank sequence ending (side R) or starting (side L) exactly at its
// junction. Free local alignment loses that: in a tandem repeat a shifted register scores as well or better (PD4781
// 21:47419885-47419892: the R clips landed 66-132 bp upstream), and a clip that is itself reference sequence nearby
// pulls the whole read there (PD48402 chr7:3954506-3954527: the L clips are the flank 270 bp upstream, a repeat
// contraction, and were drawn 330+ bp from the junction they prove). Either way the junction looked uncovered.

/// The junction a CLIP read belongs to: `side` "R" = upstream flank then insert (junction = insert start),
/// "L" = insert then downstream flank (junction = insert end). Allele coordinates, read allele-forward.
struct ClipAnchor: Equatable, Sendable {
    var side: String
    var junction: Int
}

let ANCHOR_MIN = 15          // flank-side bases an anchored read must hold
let ANCHOR_SEED = 12         // flank bases at the junction searched in the read (<= 1 mismatch)
let ANCHOR_MIN_ID = 0.85     // identity of the flank side
/// A free placement at least this identical is kept unless the pinned one is as good: the read then really is that
/// sequence (PD4781 19:55967384-55967413: clips matching the hs1 flank 100 % one repeat period away, 89 % when pinned --
/// hs1 carries a different copy number than the assembly the call was made on).
let ANCHOR_KEEP_FREE_ID = 0.9

/// Does a placement already put the read's flank side on its own junction?
func atOwnJunction(_ a: Alignment?, _ c: ClipAnchor) -> Bool {
    guard let a, a.strand == .plus else { return false }
    let j = c.junction
    return c.side == "R" ? (a.rStart <= j - ANCHOR_MIN && a.rEnd >= j - 3) : (a.rStart <= j + 3 && a.rEnd >= j + ANCHOR_MIN)
}

/// One arm of a pinned alignment: q[0...] against r[0...] from a fixed origin, free end (best-scoring cell).
struct Extension {
    var score = 0, qLen = 0, rLen = 0
    var qAln: Bytes = [], rAln: Bytes = []
    var same = 0, mismatches = 0, gaps = 0
    var identity: Double { let n = qAln.count; return n > 0 ? Double(same) / Double(n) : 0 }
}

/// Affine-gap extension (align.DEFAULT_PARAMS) of q along r, both starting at the origin.
func extend(_ q: Bytes, _ r: Bytes, _ p: AlignParams = .default) -> Extension {
    let n = q.count, m = r.count
    if n == 0 || m == 0 { return Extension() }
    let w = m + 1, NEG = Int.min / 4
    let go = Int(p.gapOpen), ge = Int(p.gapExtend)
    var H = [Int](repeating: NEG, count: (n + 1) * w), E = H, F = H      // E: gap in the read, F: gap in the model
    H[0] = 0
    for j in 1...m { E[j] = go + ge * (j - 1); H[j] = E[j] }
    var bi = 0, bj = 0, bv = 0
    for i in 1...n {
        F[i * w] = go + ge * (i - 1); H[i * w] = F[i * w]
        let x = upperByte(q[i - 1])
        for j in 1...m {
            let y = upperByte(r[j - 1])
            let s = (x == C.N || y == C.N) ? Int(p.nScore) : (x == y ? Int(p.match) : Int(p.mismatch))
            let k = i * w + j
            E[k] = max(H[k - 1] + go, E[k - 1] + ge)
            F[k] = max(H[k - w] + go, F[k - w] + ge)
            H[k] = max(H[k - w - 1] + s, E[k], F[k])
            if H[k] > bv { bv = H[k]; bi = i; bj = j }
        }
    }
    var out = Extension(score: bv, qLen: bi, rLen: bj)
    var i = bi, j = bj, state = 0                                        // 0 = H, 1 = E, 2 = F
    var qa: Bytes = [], ra: Bytes = []
    while i > 0 || j > 0 {
        let k = i * w + j
        if state == 0 {
            if i > 0, j > 0 {
                let x = upperByte(q[i - 1]), y = upperByte(r[j - 1])
                let s = (x == C.N || y == C.N) ? Int(p.nScore) : (x == y ? Int(p.match) : Int(p.mismatch))
                if H[k] == H[k - w - 1] + s {
                    qa.append(q[i - 1]); ra.append(r[j - 1])
                    if x == y { out.same += 1 } else if x != C.N && y != C.N { out.mismatches += 1 }
                    i -= 1; j -= 1
                    continue
                }
            }
            state = (j > 0 && H[k] == E[k]) ? 1 : 2
        } else if state == 1 {
            qa.append(C.dash); ra.append(r[j - 1]); out.gaps += 1
            if j == 1 || E[k] == H[k - 1] + go { state = 0 }
            j -= 1
        } else {
            qa.append(q[i - 1]); ra.append(C.dash); out.gaps += 1
            if i == 1 || F[k] == H[k - w] + go { state = 0 }
            i -= 1
        }
    }
    out.qAln = qa.reversed(); out.rAln = ra.reversed()
    return out
}

/// The read aligned through its own junction: the flank side pinned to end (R) / start (L) exactly there, both arms
/// extended as far as they score. nil when the read does not hold the flank's junction bases or its flank side is
/// short or poor -- the caller then keeps the free placement.
func anchoredAlignment(_ seq: Bytes, _ model: Bytes, _ c: ClipAnchor) -> Alignment? {
    let j = c.junction, n = seq.count, isR = c.side == "R"
    guard n >= ANCHOR_MIN, isR ? (j >= ANCHOR_SEED && j <= model.count) : (j >= 0 && j + ANCHOR_SEED <= model.count)
    else { return nil }
    let seed = isR ? Array(model[(j - ANCHOR_SEED)..<j]) : Array(model[j..<(j + ANCHOR_SEED)])
    if seed.contains(where: { upperByte($0) == C.N }) { return nil }
    var bestHit: (total: Int, k: Int, l: Extension, r: Extension)? = nil
    // k = read offset of the junction
    let ks = isR ? Array(ANCHOR_SEED...n) : Array(0...(n - ANCHOR_SEED))
    for k in ks {
        let s0 = isR ? k - ANCHOR_SEED : k
        var mm = 0
        for t in 0..<ANCHOR_SEED where upperByte(seq[s0 + t]) != upperByte(seed[t]) { mm += 1; if mm > 1 { break } }
        if mm > 1 { continue }
        let pad = 20
        let l = extend(Bytes(seq[..<k].reversed()), Bytes(model[max(0, j - k - pad)..<j].reversed()))
        let r = extend(Bytes(seq[k...]), Bytes(model[j..<min(model.count, j + (n - k) + pad)]))
        let flank = isR ? l : r
        guard flank.qLen >= ANCHOR_MIN, flank.identity >= ANCHOR_MIN_ID else { continue }
        let total = l.score + r.score
        if bestHit == nil || total > bestHit!.total { bestHit = (total, k, l, r) }
    }
    guard let h = bestHit else { return nil }
    let qa = Bytes(h.l.qAln.reversed()) + h.r.qAln, ra = Bytes(h.l.rAln.reversed()) + h.r.rAln
    var m = Bytes(); m.reserveCapacity(qa.count)
    for t in 0..<qa.count {
        m.append(qa[t] == C.dash || ra[t] == C.dash ? UInt8(ascii: " ")
                 : (upperByte(qa[t]) == upperByte(ra[t]) ? UInt8(ascii: "|") : UInt8(ascii: ".")))
    }
    let same = h.l.same + h.r.same
    return Alignment(score: h.total, qStart: h.k - h.l.qLen, qEnd: h.k + h.r.qLen, rStart: j - h.l.rLen,
                     rEnd: j + h.r.rLen, strand: .plus, cigar: "", qAln: str(qa), match: str(m), rAln: str(ra),
                     identity: qa.isEmpty ? 0 : Double(same) / Double(qa.count), mismatches: h.l.mismatches + h.r.mismatches,
                     gaps: h.l.gaps + h.r.gaps, qlen: n)
}

/// Bases read after a long homopolymer are Illumina dephasing noise (AX001 chr9:19365708-19365719: mates that read
/// Alu -> 36 bp poly-A -> flank match perfectly up to the last A, then carry up to 28 mismatches, T>C / A>C / G>A,
/// while the clips reading the same flank from the other end match it exactly). reads.fa.gz is allele-forward without
/// qualities, so which side was sequenced after the run is told from the alignment: a side is masked when it holds
/// >= 3 errors at >= 6 % over its first 80 columns and at least twice the other side's rate.
func maskPostHomopolymer(_ d: inout ReadPlacement, minRun: Int = 20) {
    let q = Array(d.aln.q.utf8), r = Array(d.aln.r.utf8), n = q.count
    guard n >= minRun + 10 else { return }
    // allele position of every column (the position the column's ref base occupies, or the next one for insertions)
    var pos = [Int](repeating: 0, count: n + 1)
    var j = d.start
    for k in 0..<n { pos[k] = j; if r[k] != C.dash { j += 1 } }
    pos[n] = j
    func err(_ k: Int) -> Bool { q[k] == C.dash || r[k] == C.dash || (upperByte(q[k]) != upperByte(r[k]) && upperByte(q[k]) != C.N && upperByte(r[k]) != C.N) }
    func rate(_ cols: StrideTo<Int>) -> (Int, Int) { var e = 0, c = 0; for k in cols { c += 1; if err(k) { e += 1 } }; return (e, c) }
    var best: (lo: Int, hi: Int, e: Int)? = nil
    var k = 0
    while k < n {
        guard q[k] != C.dash, upperByte(q[k]) != C.N else { k += 1; continue }
        let b = upperByte(q[k]); var e = k, len = 0
        while e < n && (q[e] == C.dash || upperByte(q[e]) == b) { if q[e] != C.dash { len += 1 }; e += 1 }
        if len >= minRun {
            let L = rate(stride(from: k - 1, to: max(-1, k - 81), by: -1)), R = rate(stride(from: e, to: min(n, e + 80), by: 1))
            func bad(_ a: (Int, Int), _ o: (Int, Int)) -> Bool {
                a.1 >= 10 && a.0 >= 3 && Double(a.0) >= 0.06 * Double(a.1) && Double(a.0) * Double(max(1, o.1)) >= 2 * Double(o.0) * Double(a.1)
            }
            if bad(R, L), R.0 > (best?.e ?? 0) { best = (pos[e], d.end, R.0) }
            if bad(L, R), L.0 > (best?.e ?? 0) { best = (d.start, pos[k], L.0) }
        }
        k = max(e, k + 1)
    }
    if best == nil {
        // the aligner already stopped at the run: grey the unaligned tail read after it ([end, end + tail) / [start - tail, start))
        let lt = d.strand == "-" ? d.qlen - d.qEnd : d.qStart, rt = d.strand == "-" ? d.qStart : d.qlen - d.qEnd
        let runs = homopolymerRuns(Bytes(q.filter { $0 != C.dash }), minRun)
        let nq = q.filter { $0 != C.dash }.count
        if rt >= 10, let last = runs.last, last.1 >= nq - 3 { d.lowQ = [d.end, d.end + rt]; d.lowQOps = [] }
        else if lt >= 10, let first = runs.first, first.0 <= 3 { d.lowQ = [d.start - lt, d.start]; d.lowQOps = [] }
        return
    }
    guard let m = best, m.hi > m.lo else { return }
    d.lowQ = [m.lo, m.hi]
    let inside: (AlignOp) -> Bool = { $0.pos >= m.lo && $0.pos < m.hi }
    d.lowQOps = d.ops.filter(inside)
    d.ops = d.ops.filter { !inside($0) }
    var mm = 0, gp = 0, match = 0, cols = 0
    for k in 0..<n where !(pos[k] >= m.lo && pos[k] < m.hi) {
        cols += 1
        if q[k] == C.dash || r[k] == C.dash { gp += 1 } else if upperByte(q[k]) != upperByte(r[k]) { mm += 1 } else { match += 1 }
    }
    d.mismatches = mm; d.gaps = gp
    d.identity = pyRound(Double(match) / Double(max(1, cols)), 4)
}

/// _place_all (the Python maps over a thread pool; results are per read, order kept).
func placeAll(_ reads: [Bytes], _ model: Bytes, parallel: Bool, anchors: [ClipAnchor?]? = nil) -> [ReadPlacement?] {
    let mc = EncodedRef(bytes: upper(model))
    let an: (Int) -> ClipAnchor? = { i in anchors.flatMap { i < $0.count ? $0[i] : nil } }
    if !parallel || reads.count < 8 { return reads.enumerated().map { place($1, mc, anchor: an($0)) } }
    var out = [ReadPlacement?](repeating: nil, count: reads.count)
    out.withUnsafeMutableBufferPointer { buf in
        let p = buf.baseAddress!
        DispatchQueue.concurrentPerform(iterations: reads.count) { i in p[i] = place(reads[i], mc, anchor: an(i)) }
    }
    return out
}

/// Read votes per model column: for each "+" placement, the read base aligned to every model base.
func columnVotes(_ placed: [ReadPlacement?], minIdentity: Double?, upperCase: Bool) -> [Int: [UInt8]] {
    var votes: [Int: [UInt8]] = [:]
    for p in placed {
        guard let p, p.strand == "+" else { continue }
        if let mi = minIdentity, p.identity < mi { continue }
        var j = p.start
        let q = Array(p.aln.q.utf8), r = Array(p.aln.r.utf8)
        let lq = p.lowQ ?? [0, 0]
        for k in 0..<q.count {
            if r[k] == C.dash { continue }
            if q[k] != C.dash && !(j >= lq[0] && j < lq[1]) { votes[j, default: []].append(upperCase ? upperByte(q[k]) : q[k]) }
            j += 1
        }
    }
    return votes
}

/// _polish_pieces: substitutions only, a contig base that >= 3 covering reads contradict with >= 70 %.
func polishPieces(_ up: Bytes, _ down: Bytes, _ pieces: [Bytes], _ reads: [Bytes], parallel: Bool) -> ([Bytes], Int) {
    let spacer = Bytes(repeating: C.N, count: 30)
    var model = up
    var offs: [Int] = []
    for p in pieces { offs.append(model.count); model += p + spacer }
    model = pieces.isEmpty ? model + down : Array(model[..<(model.count - spacer.count)]) + down
    let placed = placeAll(reads, model, parallel: parallel)
    let votes = columnVotes(placed, minIdentity: 0.85, upperCase: false)
    var out: [Bytes] = []
    var n = 0
    for (p, o) in zip(pieces, offs) {
        var q = p
        for i in 0..<q.count {
            guard let v = votes[o + i], v.count >= 3 else { continue }
            let (b, bc) = majority(countACGT(v))
            if b != upperByte(q[i]) && Double(bc) >= 0.7 * Double(v.count) { q[i] = b; n += 1 }
        }
        out.append(q)
    }
    return (out, n)
}

/// _polish: replace inferred (consensus) bases by the read majority where >= 1 read covers them.
func polishModel(_ model: Bytes, _ prov: [ProvSpan], _ placed: [ReadPlacement?]) -> (Bytes, Int) {
    let inferred = prov.filter { $0.kind == "inferred" }
    if inferred.isEmpty { return (model, 0) }
    let votes = columnVotes(placed, minIdentity: nil, upperCase: true)
    var s = model
    var n = 0
    for sp in inferred {
        for j in sp.start..<sp.end {
            guard let v = votes[j], !v.isEmpty else { continue }
            let (b, bc) = majority(countACGT(v))
            if bc * 2 > v.count {
                if b != upperByte(s[j]) { n += 1 }
                s[j] = b
            }
        }
    }
    return (s, n)
}

/// _pileup -> (coverage, disagreements)
func pileup(_ model: Bytes, _ placed: [ReadPlacement?]) -> ([Int], [Disagreement]) {
    var cov = [Int](repeating: 0, count: model.count)
    var cnt: [Int: [String: Int]] = [:]
    var order: [Int] = []
    for p in placed {
        guard let p, p.strand == "+" else { continue }
        for j in p.start..<p.end { cov[j] += 1 }
        for o in p.ops where o.op == "X" {
            if cnt[o.pos] == nil { order.append(o.pos) }
            cnt[o.pos, default: [:]][o.bases, default: 0] += 1
        }
    }
    var dis: [Disagreement] = []
    for pos in order {
        let d = cnt[pos]!
        let k = d.values.reduce(0, +)
        if k >= 2 && cov[pos] > 0 && Double(k) / Double(cov[pos]) >= 0.3 {
            dis.append(Disagreement(pos: pos, model: str([upperByte(model[pos])]), alt: d, cov: cov[pos]))
        }
    }
    return (cov, stableSorted(dis, by: { $0.pos }))
}

/// _main_strand
func mainStrand(_ chains: [[ChainSeg]], _ ent: ConsEntry?) -> String? {
    if let ent {
        var ends = Set<String>()
        for segs in chains { for s in segs where !s.secondary && s.consEnd >= ent.len - 20 { ends.insert(s.strand) } }
        if ends.count == 1 { return ends.first }
    }
    var wp = 0, wm = 0
    for segs in chains {
        for s in segs where !s.secondary {
            if s.strand == "+" { wp += s.qEnd - s.qStart } else { wm += s.qEnd - s.qStart }
        }
    }
    if wp == 0 && wm == 0 { return nil }
    return wp >= wm ? "+" : "-"
}

/// _realign_fill
func realignFill(_ sg: inout ReconSegment, _ model: Bytes, _ ent: ConsEntry) {
    let q = sl(model, sg.start, sg.end)
    let strand: Strand = sg.strand == "-" ? .minus : .plus
    if let a = best(PreparedQuery(bytes: q), ent.ref, [strand], glocal: true) {
        sg.identity = pyRound(a.identity, 4); sg.mismatches = a.mismatches; sg.gaps = a.gaps
        sg.aln = AlignmentText(q: a.qAln, m: a.match, r: a.rAln)
    }
}

/// _cons_track -> (track, {model_pos: missing consensus bases})
func consTrack(_ sg: ReconSegment) -> (String, [String: String]) {
    let q = Array(sg.aln!.q.utf8), r = Array(sg.aln!.r.utf8)
    let n = sg.end - sg.start
    var track = Bytes(repeating: C.dash, count: max(0, n))
    var ins: [Int: Bytes] = [:]
    var qi = 0
    let plus = sg.strand == "+"
    for k in 0..<min(q.count, r.count) {
        let x = q[k], y = r[k]
        let mpos = plus ? sg.start + qi : sg.end - 1 - qi
        if x == C.dash {
            let key = plus ? mpos : mpos + 1
            ins[key, default: []].append(plus ? y : comp1(y))
            continue
        }
        if 0 <= mpos - sg.start && mpos - sg.start < n {
            track[mpos - sg.start] = y == C.dash ? C.dash : (plus ? y : comp1(y))
        }
        qi += 1
    }
    var miss: [String: String] = [:]
    for (k, v) in ins { miss[String(k)] = str(plus ? v : v.reversed()) }
    return (str(upper(track)), miss)
}

/// _base_at: query base aligned to consensus position consPos (element sense) -> (base, cons base, model pos)
func baseAt(_ sg: ReconSegment, _ consPos: Int) -> (String, String, Int)? {
    let q = Array(sg.aln!.q.utf8), r = Array(sg.aln!.r.utf8)
    var j = sg.consStart!, qi = 0
    for k in 0..<min(q.count, r.count) {
        let x = q[k], y = r[k]
        if y != C.dash {
            if j == consPos && x != C.dash {
                let mpos = sg.strand == "+" ? sg.start + qi : sg.end - 1 - qi
                return (str([upperByte(x)]), str([upperByte(y)]), mpos)
            }
            j += 1
        }
        if x != C.dash { qi += 1 }
    }
    return nil
}

/// _diagnostics: bases at the consensus diagnostic sites (L1 Ta) where an element segment covers them.
func diagnostics(_ segs: [ReconSegment], _ ent: ConsEntry?, _ model: Bytes) -> [Diagnostic] {
    guard let ent else { return [] }
    var out: [Diagnostic] = []
    for lm in ent.landmarks where lm.name == "TA_DIAGNOSTIC" {
        let p = lm.start
        for sg in segs {
            guard sg.type == "element", let cs = sg.consStart, let ce = sg.consEnd, cs <= p, p < ce, sg.aln != nil
            else { continue }
            if let (b, c, mpos) = baseAt(sg, p) {
                let supported = (sg.observed ?? false) ||
                    (0 <= mpos && mpos < model.count && model[mpos] >= 65 && model[mpos] <= 90)
                out.append(Diagnostic(site: p + 1, note: lm.note, base: b, cons: c, pos: mpos, observed: supported))
            }
        }
    }
    return out
}
