// reconstruct.py step 1: junction contigs (seed trimming, majority extension, poly-A read-through,
// R/L merging). Faithful port; see the Python docstrings for the rationale of each rule.
import Foundation
import PTAlign
import PTModels

let FLANK = 600
let SEED_FLANK = 50
let EXT_MIN_OVL = 25
let EXT_MIN_ID = 0.90
let EXT_STEP = 80
let MAX_INSERT = 8000
let MAX_READS = 700
let PAIR_MAX_SPAN = 1200
let SEG_MIN = 25
/// shortest read-covered stretch of a consensus fill that is drawn as observed (splitFillByReads)
let READ_OBS_MIN = 30
let SEG_MIN_ID = 0.78
let SEG_MIN_SCORE = 40
let LOCAL_BP = 5000

let RT_ANCHOR = 30
let RT_MIN_TAIL = 15
let RT_CLUSTER_ID = 0.8
let RT_EL_MIN = 25
let RT_EL_ID = 0.9
let RT_TD_MAX = 120

/// One young-element consensus (reconstruct.Consensus entry).
struct ConsEntry {
    let name: String
    let family: String
    let ref: EncodedRef
    var len: Int { ref.count }
    let landmarks: [RteLandmark]
}

let FAMILY: [String: String] = ["L1HS": "L1", "L1PA2": "L1", "L1PA3": "L1", "ALU_Y": "Alu", "ALU_YA5": "Alu",
                                "ALU_YB8": "Alu", "SVA_D": "SVA", "SVA_E": "SVA", "SVA_F": "SVA"]

/// The TPRT consensi offered for a run: human `consensus.fa` (L1 / Alu / SVA) or, for a mouse run,
/// `mouse_consensus.fa` (L1Md* / B1_* / B2_*, family from the name — `Rte.familyOf`). The two are never
/// mixed: a mouse L1Md and a human L1HS are ~75% identical, so offering both would let the wrong
/// species' consensus win a junction by chance and re-label the insertion.
func consensusEntries(_ lib: RteLibrary, species: RteSpecies = .human) -> [ConsEntry] {
    if species == .mouse {
        return lib.mouseConsensus.map {
            ConsEntry(name: $0.name, family: $0.family, ref: $0.ref, landmarks: lib.landmarks[$0.name] ?? [])
        }
    }
    return lib.entries.compactMap { e in
        guard e.library == "consensus", let fam = FAMILY[e.name] else { return nil }
        return ConsEntry(name: e.name, family: fam, ref: e.ref, landmarks: lib.landmarks[e.name] ?? [])
    }
}

/// trim_seed -> (seed, n trimmed)
func trimSeed(_ seed: Bytes, _ reads: [PreparedQuery], _ keep: Int, minSupport: Int = 2) -> (Bytes, Int) {
    if seed.count <= keep { return (seed, 0) }
    let mask = hpMask(seed)
    let sc = EncodedRef(bytes: seed)
    var sup = [Int](repeating: 0, count: seed.count)
    for pq in reads {
        guard let a = best(pq, sc, PLUS) else { continue }
        if a.rEnd <= keep || !informative(seed, a.rStart, a.rEnd) { continue }
        if infIdentity(a, mask) < EXT_MIN_ID { continue }
        var j = a.rStart
        let q = Array(a.qAln.utf8), r = Array(a.rAln.utf8)
        for k in 0..<q.count {
            if r[k] == C.dash { continue }
            if q[k] == r[k] { sup[j] += 1 }
            j += 1
        }
    }
    var e = seed.count
    while e > keep && sup[e - 1] < minSupport { e -= 1 }
    for (a, b, base) in homopolymerRuns(seed) where a < e && e < b {
        while e < seed.count && seed[e] == base { e += 1 }
    }
    let tailMax = sup[keep...].max() ?? 0
    if e == seed.count || tailMax == 0 { return (seed, 0) }
    return (Array(seed[..<e]), seed.count - e)
}

/// A contig extended through a long homopolymer (>= 15) carries on with whatever the reads that sequenced through it
/// say, and those reads are dephased after the run: each continues differently, and two of them can half-agree on
/// noise (PD65138 chr1:160077875-160077895: T23 then a smeared AluY 3' end held by two R clip reads, while the mates
/// that start in the run read the real "GAGACGGAGTCTCGCTCTG…"; chr7:46697325-46697339: A33 then "CAAAAAACCCCCCCCGG",
/// the flank read through). After the contig's last such run a base is kept only when a read that does NOT cross the
/// run (its alignment starts inside or after it) confirms it, or >= `minCrossing` crossing reads do; the contig is
/// cut back to the last kept base, never into the run nor into the first `keep` bases. -> (contig, bases cut)
func trimAfterRun(_ Cg: Bytes, _ reads: [PreparedQuery], keep: Int, minCrossing: Int = 3) -> (Bytes, Int) {
    guard let run = homopolymerRuns(Cg, 15).last, run.1 >= keep, run.1 < Cg.count else { return (Cg, 0) }
    let mask = hpMask(Cg)
    let sc = EncodedRef(bytes: Cg)
    var cross = [Int](repeating: 0, count: Cg.count), inside = cross
    for pq in reads {
        guard let a = best(pq, sc, PLUS), a.rEnd > run.1 else { continue }
        if !informative(Cg, a.rStart, a.rEnd) || infIdentity(a, mask) < EXT_MIN_ID { continue }
        let crosses = a.rStart < run.0
        // a base is confirmed only inside a stretch of >= 5 consecutive matches: a read that disagrees still
        // matches single bases of the noise by chance (PD65138 chr1:160077875: "AGAAGGAGCCCC" kept that way)
        var j = a.rStart, streak: [Int] = []
        let q = Array(a.qAln.utf8), r = Array(a.rAln.utf8)
        func flush() {
            if streak.count >= 5 { for x in streak { if crosses { cross[x] += 1 } else { inside[x] += 1 } } }
            streak.removeAll(keepingCapacity: true)
        }
        for k in 0..<q.count {
            if q[k] == r[k] && r[k] != C.dash { streak.append(j) } else { flush() }
            if r[k] != C.dash { j += 1 }
        }
        flush()
    }
    var e = Cg.count
    while e > run.1 && inside[e - 1] == 0 && cross[e - 1] < minCrossing { e -= 1 }
    return e == Cg.count ? (Cg, 0) : (Array(Cg[..<e]), Cg.count - e)
}

/// _closer: stop() for extend_right (far flank's first 60 bp found in the contig after the seed).
struct Closer {
    let probe: Bytes
    let pq: PreparedQuery
    let startAfter: Int
    init(farFlank: Bytes, startAfter: Int) {
        probe = sl(farFlank, nil, 60)
        pq = PreparedQuery(bytes: probe)
        self.startAfter = startAfter
    }
    func callAsFunction(_ C: Bytes) -> Int? {
        if probe.count < 30 { return nil }
        // The far flank can start INSIDE the seed's clip, where the search below never looks: right at the junction
        // when nothing is inserted (tandem duplication / deletion: the flanks ARE the allele), or a few bases in
        // when the insert is shorter than the clip (small insertion / repeat expansion). Needs 40 bp of it at
        // >= 95 %, so the reads must have carried the contig on along the flank.
        // A result BELOW SEED_FLANK means: no insert, and the allele also lacks the far flank's first
        // (SEED_FLANK - result) bases (junction microhomology: the duplicated / deleted unit is that much
        // shorter / longer than the discovery gap says). The caller trims the flank by that much.
        if C.count >= SEED_FLANK + 40, startAfter > SEED_FLANK,
           let a = best(pq, EncodedRef(bytes: sl(C, SEED_FLANK, min(C.count, startAfter + probe.count + 6))), PLUS),
           a.qEnd - a.qStart >= 40 && a.identity >= 0.95,
           a.qStart <= 3 || a.rStart <= 3 {
            return SEED_FLANK + a.rStart - a.qStart
        }
        let w0 = max(startAfter, C.count - 400)
        let win = sl(C, w0, nil)
        if let a = best(pq, EncodedRef(bytes: win), PLUS),
           a.qStart <= 3 && a.qEnd - a.qStart >= 30 && a.identity >= 0.92 {
            return w0 + a.rStart - a.qStart
        }
        return nil
    }
}

/// extend_right -> (contig, n supporting reads, closed_at)
func extendRight(_ seed: Bytes, _ reads: [PreparedQuery], maxLen: Int = MAX_INSERT, stop: Closer?) -> (Bytes, Int, Int?) {
    var Cg = seed
    var done = Set<Int>()
    var support = Set<Int>()
    for _ in 0..<(maxLen / 20) {
        let tl = min(Cg.count, 250)
        let tail = Array(Cg[(Cg.count - tl)...])
        let tc = EncodedRef(bytes: tail)
        let mask = hpMask(tail)
        let hp = homopolymerRuns(sl(tail, -12, nil), 8)
        let hpBase: UInt8? = (hp.last.map { $0.1 == 12 } ?? false) ? hp.last!.2 : nil
        var votes: [ArraySlice<UInt8>] = []
        for (k, pq) in reads.enumerated() {
            if done.contains(k) { continue }
            guard let a = best(pq, tc, PLUS), a.qEnd - a.qStart >= EXT_MIN_OVL else { continue }
            if a.rEnd < tl - 2 || (a.qStart > 2 && a.rStart > 2) { continue }
            if !informative(tail, a.rStart, a.rEnd) || infIdentity(a, mask) < EXT_MIN_ID { continue }
            let trim = tl - a.rEnd
            let from = a.qEnd + trim
            var ext: ArraySlice<UInt8> = from < pq.seq.count ? pq.seq[from...] : []
            if let hb = hpBase {
                while let f = ext.first, f == hb { ext = ext.dropFirst() }
            }
            support.insert(k)
            if ext.isEmpty {
                if a.qStart <= 2 { done.insert(k) }
                continue
            }
            votes.append(ext)
        }
        if votes.isEmpty { break }
        var add: Bytes = []
        for i in 0..<EXT_STEP {
            var col: [UInt8] = []
            for v in votes where i < v.count { col.append(v[v.startIndex + i]) }
            if col.isEmpty { break }
            let (b, bc) = majority(countACGT(col))
            if col.count >= 2 && Double(bc) / Double(col.count) < 0.6 { break }
            add.append(b)
        }
        if add.isEmpty { break }
        Cg += add
        if let stop, let at = stop(Cg) { return (Cg, support.count, at) }
        if Cg.count - seed.count > maxLen { break }
    }
    return (Cg, support.count, nil)
}

/// _strip_run
func stripRun(_ s: ArraySlice<UInt8>, _ base: UInt8) -> Int {
    let b0 = s.startIndex, n = s.count
    var i = 0
    while true {
        while i < n && s[b0 + i] == base { i += 1 }
        if i < n && i + 11 <= n {
            var c = 0
            for k in (i + 1)..<(i + 11) where s[b0 + k] == base { c += 1 }
            if c >= 8 { i += 1; continue }
        }
        return i
    }
}

typealias Tail = (k: Int, t: Bytes)

func tailClusters(_ tails: [Tail]) -> [[Tail]] {
    var clusters: [[Tail]] = []
    for t in stableSorted(tails, by: { -$0.t.count }) {
        var placed = false
        for ci in 0..<clusters.count {
            let ref = clusters[ci][0].t
            let n = min(20, t.t.count, ref.count)
            var same = 0
            for i in 0..<n where t.t[i] == ref[i] { same += 1 }
            if Double(same) / Double(n) >= RT_CLUSTER_ID {
                clusters[ci].append(t); placed = true; break
            }
        }
        if !placed { clusters.append([t]) }
    }
    return clusters
}

func tailConsensus(_ cl: [Tail]) -> Bytes {
    let m = cl.map { $0.t.count }.max() ?? 0
    var out: Bytes = []
    for i in 0..<m {
        var col: [UInt8] = []
        for x in cl where i < x.t.count { col.append(x.t[i]) }
        out.append(majority(countACGT(col)).0)
    }
    return out
}

func guide(_ tail: Bytes, _ cons: [ConsEntry], at3p: Bool = false) -> (String, Alignment)? {
    var hit: (String, Alignment)? = nil
    let pq = PreparedQuery(bytes: tail)
    for ent in cons {
        guard let h = best(pq, ent.ref, BOTH), h.qEnd - h.qStart >= RT_EL_MIN, h.identity >= RT_EL_ID else { continue }
        if at3p && (h.qStart > RT_TD_MAX || h.rEnd < ent.len - 10) { continue }
        if hit == nil || h.score > hit!.1.score { hit = (ent.name, h) }
    }
    return hit
}

/// _readthrough info (positions in contig coordinates).
struct RTInfo {
    var base: UInt8, at: Int, run: Int, reads: Int, crossing: Int, competing: Int, tailLen: Int, anchored: Bool
    var guide: ReadthroughGuide?
}

func readthrough(_ Cg: Bytes, _ reads: [PreparedQuery], _ cons: [ConsEntry], minStart: Int = 0) -> (Bytes, RTInfo)? {
    let runs = homopolymerRuns(Cg, 12).filter { $0.1 >= Cg.count - 8 && $0.0 >= minStart + RT_ANCHOR }
    guard let (a0, a1, base) = runs.last else { return nil }
    let anchor = Array(Cg[(a0 - RT_ANCHOR)..<a0])
    if !informative(anchor, 0, anchor.count, 20) { return nil }
    let ac = EncodedRef(bytes: anchor)
    var tails: [Tail] = [], inside: [Tail] = []
    for pq in reads {
        if let a = best(pq, ac, PLUS), a.qEnd - a.qStart >= 20, a.identity >= EXT_MIN_ID, a.rEnd >= anchor.count - 1 {
            let from = a.qEnd + (anchor.count - a.rEnd)
            let s: ArraySlice<UInt8> = from < pq.seq.count ? pq.seq[from...] : []
            let k = stripRun(s, base)
            if k >= 8 && s.count - k >= RT_MIN_TAIL { tails.append((k, Array(s.dropFirst(k)))) }
            continue
        }
        let r = homopolymerRuns(pq.seq, 12).contains { $0.2 == base && $0.0 <= 3 }
        if r {
            let k = stripRun(pq.seq[...], base)
            if k >= 12 && pq.seq.count - k >= RT_EL_MIN { inside.append((k, Array(pq.seq[k...]))) }
        }
    }
    struct Pick { var cl: [Tail]; var tail: Bytes; var hit: (String, Alignment)?; var crossing: Int; var competing: Int
                  var anchored: Bool; var run: Int }
    var pick: Pick? = nil
    if !tails.isEmpty {
        var bestK: (Bool, Int, Int)? = nil
        var bestV: ([Tail], Bytes, (String, Alignment)?)? = nil
        let cls = tailClusters(tails)
        for cl in cls {
            let tail = tailConsensus(cl)
            let hit = guide(tail, cons)
            let key = (hit != nil, cl.count, hit?.1.score ?? 0)
            if bestK == nil || tupleGreater(key, bestK!) { bestK = key; bestV = (cl, tail, hit) }
        }
        let (hasHit, n, _) = bestK!
        let (cl, tail, hit) = bestV!
        if hasHit || (n >= 2 && Double(n) / Double(tails.count) >= 0.6) {
            let ks = cl.map(\.k).sorted()
            pick = Pick(cl: cl, tail: tail, hit: hit, crossing: tails.count, competing: cls.count - 1,
                        anchored: true, run: max(a1 - a0, ks[cl.count / 2]))
        }
    }
    if pick == nil && !inside.isEmpty {
        var bestK: (Int, Int)? = nil
        var bestV: ([Tail], Bytes, (String, Alignment))? = nil
        let cls = tailClusters(inside)
        for cl in cls {
            if cl.count < 2 { continue }
            let tail = tailConsensus(cl)
            if let hit = guide(tail, cons, at3p: true) {
                let key = (cl.count, hit.1.score)
                if bestK == nil || key > bestK! { bestK = key; bestV = (cl, tail, hit) }
            }
        }
        if let (cl, tail, hit) = bestV {
            pick = Pick(cl: cl, tail: tail, hit: hit, crossing: inside.count, competing: cls.count - 1,
                        anchored: false, run: max(a1 - a0, cl.map(\.k).max()!))
        }
    }
    guard let p = pick else { return nil }
    var info = RTInfo(base: base, at: max(a0, minStart + SEED_FLANK), run: p.run, reads: p.cl.count,
                      crossing: p.crossing, competing: p.competing, tailLen: p.tail.count, anchored: p.anchored,
                      guide: nil)
    if let (name, h) = p.hit {
        info.guide = ReadthroughGuide(element: name, strand: h.strand.rawValue, cons: [h.rStart, h.rEnd],
                                      identity: pyRound(h.identity, 4), len: h.qEnd - h.qStart)
    }
    return (Array(Cg[..<a0]) + Bytes(repeating: base, count: p.run) + p.tail, info)
}

@inline(__always) func tupleGreater(_ a: (Bool, Int, Int), _ b: (Bool, Int, Int)) -> Bool {
    if a.0 != b.0 { return a.0 && !b.0 }
    if a.1 != b.1 { return a.1 > b.1 }
    return a.2 > b.2
}

/// extend_through -> (contig, n supporting reads, closed_at, [read-through info])
func extendThrough(_ seed: Bytes, _ reads: [PreparedQuery], maxLen: Int = MAX_INSERT, stop: Closer?,
                   cons: [ConsEntry], minStart: Int = 0) -> (Bytes, Int, Int?, [RTInfo]) {
    var (Cg, n, at) = extendRight(seed, reads, maxLen: maxLen, stop: stop)
    var info: [RTInfo] = []
    for _ in 0..<2 {
        if at != nil || cons.isEmpty { break }
        guard let (C2, inf) = readthrough(Cg, reads, cons, minStart: minStart) else { break }
        info.append(inf)
        if let stop {
            at = stop(C2)
            if at != nil { Cg = C2; break }
        }
        let (C3, n2, at2) = extendRight(C2, reads, maxLen: maxLen, stop: stop)
        Cg = C3; at = at2
        n = max(n, n2)
    }
    return (Cg, n, at, info)
}

/// _join_homopolymer
func joinHomopolymer(_ r: Bytes, _ l: Bytes) -> Bytes? {
    func whole(_ x: Bytes) -> UInt8? {
        let h = homopolymerRuns(x, 8)
        return (h.count == 1 && h[0].0 <= 2 && h[0].1 >= x.count - 2) ? h[0].2 : nil
    }
    let rb = whole(r), lb = whole(l)
    if let rb {
        let h = homopolymerRuns(l, 8).filter { $0.0 <= 2 && $0.2 == rb }
        if let h0 = h.first {
            let n = max(r.count, h0.1)
            return Bytes(repeating: rb, count: n) + sl(l, h0.1, nil)
        }
    }
    if let lb {
        let h = homopolymerRuns(r, 8).filter { $0.1 >= r.count - 2 && $0.2 == lb }
        if let hl = h.last {
            let n = max(l.count, hl.1 - hl.0)
            return sl(r, nil, hl.0) + Bytes(repeating: lb, count: n)
        }
    }
    return nil
}

/// merge_inserts: R insert suffix overlapping the L insert prefix -> merged insert or nil.
/// When the reconstruct.py rule finds no merge, two fallbacks (so every insert it merged comes out unchanged):
/// `mergeAcrossRunNoise` and `mergeSuffixPrefix`.
func mergeInserts(_ r: Bytes, _ l: Bytes, noisyLead: Bool = true) -> Bytes? {
    mergeInsertsPy(r, l) ?? mergeAcrossRunNoise(r, l) ?? mergeSuffixPrefix(r, l) ?? (noisyLead ? mergeNoisyLead(r, l) : nil)
}

/// A contig extended through a long homopolymer ends in reads' post-run dephasing noise (AX001 chr6:40959079-40959090:
/// the R contig ends AluYa5 3′ + A13 + "TTGTTGAA", the L contig, read from the flank through T29, carries an extra T and
/// a C>G in the Alu 3′ end). The overlap then never reaches the R contig's end, which the py rule requires. Accepted
/// here when R's overhang (<= 30 bp) follows a run of >= 10 that the alignment ends in or right after; the join is at
/// the END of the overlap, so the overlap comes from R, read before its run.
func mergeAcrossRunNoise(_ r: Bytes, _ l: Bytes) -> Bytes? {
    if r.isEmpty || l.isEmpty { return nil }
    let q = sl(l, nil, 300)
    let rt0 = max(0, r.count - 600)
    let rt = Array(r[rt0...])
    guard let a = best(PreparedQuery(bytes: q), EncodedRef(bytes: rt), PLUS) else { return nil }
    if a.qEnd - a.qStart < 30 || infIdentity(a, hpMask(rt)) < 0.9 { return nil }
    if a.qStart > 3 && !hpMask(q)[..<a.qStart].allSatisfy({ $0 }) { return nil }
    let over = rt.count - a.rEnd
    guard over > 3 && over <= 30,
          homopolymerRuns(rt, 10).contains(where: { $0.1 >= a.rEnd - 2 && $0.1 <= a.rEnd + 2 }) else { return nil }
    if !informative(rt, a.rStart, a.rEnd, 15) { return nil }
    return Array(r[..<(rt0 + a.rEnd)]) + sl(l, a.qEnd, nil)
}

/// R's suffix = L's prefix (>= 20 bp, <= 5 % mismatches, informative): the local alignment above can prefer a longer
/// but weaker hit elsewhere — Alu's left and right monomers are homologous (AX001 chr8:34207766-34207773: an exact
/// 20 bp overlap at AluYb8 150-169 lost to the monomer alignment).
func mergeSuffixPrefix(_ r: Bytes, _ l: Bytes, minOverlap: Int = 20) -> Bytes? {
    let ru = upper(r), lu = upper(l)
    var k = min(ru.count, lu.count, 300)
    while k >= minOverlap {
        let off = ru.count - k
        var mm = 0
        for i in 0..<k where ru[off + i] != lu[i] && ru[off + i] != C.N && lu[i] != C.N {
            mm += 1
            if mm * 20 > k { break }
        }
        if mm * 20 <= k && informative(ru, off, ru.count, 15) { return r + sl(l, k, nil) }
        k -= 1
    }
    return nil
}

/// L's first bases are the far end of its clips, held by few reads and often noise (PD65138 chr7:46697325-46697339:
/// "CCACTCCCCCCGCC…" for AluYa5 "CCACTGCACTCCAGCC…"), so the py rule's "alignment starts at L's first bases"
/// rejects a clean 50-bp overlap. Accepted here when <= `maxLead` L bases are left out, the overlap (>= 30 bp,
/// >= 90 %, informative) runs to L's end (its junction: whatever R has after it is R's read-through past the
/// insert) and R holds the bases the lead stands for. Joined at the overlap's start: R before it, L from there.
func mergeNoisyLead(_ r: Bytes, _ l: Bytes, maxLead: Int = 20) -> Bytes? {
    if r.isEmpty || l.isEmpty { return nil }
    let q = sl(l, nil, 300)
    let rt0 = max(0, r.count - 600)
    let rt = Array(r[rt0...])
    guard let a = best(PreparedQuery(bytes: q), EncodedRef(bytes: rt), PLUS) else { return nil }
    if a.qStart > maxLead || a.qEnd < l.count - 3 || a.qEnd - a.qStart < 30 { return nil }
    if infIdentity(a, hpMask(rt)) < 0.9 || !informative(rt, a.rStart, a.rEnd, 15) { return nil }
    if rt0 + a.rStart < a.qStart { return nil }
    return Array(r[..<(rt0 + a.rStart)]) + sl(l, a.qStart, nil)
}

/// reconstruct.py merge_inserts as ported.
func mergeInsertsPy(_ r: Bytes, _ l: Bytes) -> Bytes? {
    if r.isEmpty || l.isEmpty { return nil }
    let q = sl(l, nil, 300)
    let rt0 = max(0, r.count - 600)
    let rt = Array(r[rt0...])
    guard let a = best(PreparedQuery(bytes: q), EncodedRef(bytes: rt), PLUS) else { return nil }
    if a.qEnd - a.qStart < 20 || infIdentity(a, hpMask(rt)) < 0.9 { return nil }
    if a.qStart > 3 && !hpMask(q)[..<a.qStart].allSatisfy({ $0 }) { return nil }
    if a.rEnd < rt.count - 3 && a.qEnd < q.count - 3 { return nil }
    if !informative(rt, a.rStart, a.rEnd, 15) { return nil }
    return Array(r[..<(rt0 + a.rStart)]) + sl(l, a.qStart, nil)
}

/// A contig that read THROUGH the insert into the far flank without `Closer` seeing it: the far flank's first bases
/// follow a long homopolymer (the element's poly-A, or a flank that itself starts with a run), where the reads are
/// dephased, so the 60-bp probe never matches from its start (AX001 chr5:116770335-116770341: AluYa5 + A~25 + CAAAC,
/// flank "AAAAAAAACAGAGTAAAC…" read as "GCAAACAC…"). The contig then carries the flank a second time and the model
/// shows it as a 3′ transduction. Looked for with the flank's bases 20-120; accepted only when the flank start that
/// implies lies inside or <= 40 bp after a run of >= 15. Returns the insert length: the end of that run, or the implied
/// flank start when the run runs on past it.
func flankReadThrough(_ ins: Bytes, _ farFlank: Bytes, skip: Int = 20) -> Int? {
    if farFlank.count < skip + 60 || ins.count < 60 { return nil }
    let probe = sl(farFlank, skip, skip + 100)
    guard let a = best(PreparedQuery(bytes: probe), EncodedRef(bytes: ins), PLUS),
          a.qStart <= 3, a.qEnd - a.qStart >= 60, a.identity >= 0.95 else { return nil }
    let est = a.rStart - a.qStart - skip                 // where the far flank would start in `ins`
    // the run may have swallowed the flank's own first bases (a flank that starts with the same base), so it can
    // end past `est`, even a little past the hit
    guard let run = homopolymerRuns(ins, 15).last(where: { $0.0 < est && $0.1 <= a.rStart + skip && est - $0.1 <= 40 })
    else { return nil }
    return min(run.1, est)
}

/// Join an R insert that ENDS in a run with an L insert that holds the same run a few bases in (those bases are the
/// L reads' dephased copy of the element end, read after the run). The run and what follows it are taken from L,
/// which is read from the flank and so has the run's far end and any interruption in it right.
/// -> (insert, L bases dropped before its run)
func joinAtRun(_ r: Bytes, _ l: Bytes, maxLead: Int = 60) -> (Bytes, Int)? {
    guard let rr = homopolymerRuns(r, 8).last, rr.1 >= r.count - 2,
          let lr = homopolymerRuns(l, 8).first, lr.0 <= maxLead, lr.2 == rr.2 else { return nil }
    return (sl(r, nil, rr.0) + sl(l, lr.0, nil), lr.0)
}
