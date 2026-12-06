// ReadDedup — collapse PCR duplicates among a locus' reads (reads.fa.gz) at import, so the locus page, the
// reconstruction and every count see one molecule once.
//
// reads.fa.gz carries no BAM coordinates (reads are allele-forward), so a duplicate is recognised from sequence, with
// BOTH ends like Picard: two fragments of the same colony on the same side are one molecule when their junction reads
// (CLIP / POLYA / DISC, same role) start within 3 bp of each other and agree over the overlap (<= 4 mismatches, overlap
// >= the shorter read - 6 and >= 50 bp) AND, when both have a mate, their mates match the same way. Kept: the fragment
// that is also listed at the other junction, then the one with more reads, then the first in file order; every read of
// the other fragment is dropped. (PD57335 chr19:45137833-45137847: 977cc48c and daeeacb8 share the R clip start but not
// the other end -- a 150 bp vs a 409 bp fragment -- and are both kept.)
//
// A PCR copy keeps the two ENDS of the molecule it was copied from, but not always what lies between them: copies that
// switched template in a late cycle carry another Alu copy in the middle, a read can fail half-way, a homopolymer can
// slip. So (= cluster/somatic_table.py `same_ends`) two fragments are also one molecule when
//   * ONE molecule end is the same base (40 bp at a read's start or end, >= 90 % identical, not low-complexity),
//     whichever read of each fragment shows it -- junction read or mate, so a CLIP fragment and the DISC fragment whose
//     mate is the same junction read are one (Pair41 PD45812b_lo0130 14:89861549 L: byte-identical junction reads,
//     different mates); two independent molecules over one junction share an end about once in a few hundred pairs;
//   * or BOTH ends agree within 5 bp, read to read or crosswise (Pair41 PD45812b_lo0068 5:24911588 L: the CLIP read and
//     a DISC mate share their first 33 bp, their mates the last 70 bp, the middle of the DISC mate is another Alu).
// Kept first: the fragment with a CLIP / POLYA read.
import Foundation
import PTBase

public enum ReadDedup {
    static let junctionRoles: Set<String> = ["CLIP", "POLYA", "DISC"]
    static let maxShift = 3, maxMismatch = 4, minOverlap = 50, maxGroup = 400

    /// `reads` without the reads of duplicate fragments (order kept); `dropped` = fragments removed.
    public static func collapse(_ reads: [ReadRow]) -> (reads: [ReadRow], dropped: Int) {
        struct Frag {
            var key: String; var side: String; var sample: String; var frag: String; var first: Int; var n: Int
            var junction: [(String, [UInt8])]; var mates: [[UInt8]]
        }
        var frags: [String: Frag] = [:]
        var order: [String] = []
        var sides: [String: Set<String>] = [:]      // sample + frag -> junction sides it is listed at
        for (i, r) in reads.enumerated() {
            let k = r.side + "\u{1}" + r.sample + "\u{1}" + r.frag
            if frags[k] == nil {
                frags[k] = Frag(key: k, side: r.side, sample: r.sample, frag: r.frag, first: i, n: 0, junction: [], mates: [])
                order.append(k)
            }
            frags[k]!.n += 1
            sides[r.sample + "\u{1}" + r.frag, default: []].insert(r.side)
            let seq = Array(r.seq.uppercased().utf8)
            if junctionRoles.contains(r.role) { frags[k]!.junction.append((r.role, seq)) } else { frags[k]!.mates.append(seq) }
        }
        func nSides(_ f: Frag) -> Int { sides[f.sample + "\u{1}" + f.frag]?.count ?? 1 }
        // per (side, sample): best fragment first, then each later one is a duplicate if it matches a kept one
        var groups: [String: [String]] = [:]
        for k in order { let f = frags[k]!; groups[f.side + "\u{1}" + f.sample, default: []].append(k) }
        var drop = Set<String>()
        for (_, ks) in groups where ks.count > 1 && ks.count <= maxGroup {
            let sorted = ks.sorted { a, b in
                let fa = frags[a]!, fb = frags[b]!
                if nSides(fa) != nSides(fb) { return nSides(fa) > nSides(fb) }
                let ca = fa.junction.contains { $0.0 != "DISC" }, cb = fb.junction.contains { $0.0 != "DISC" }
                if ca != cb { return ca }
                return fa.n != fb.n ? fa.n > fb.n : fa.first < fb.first
            }
            var kept: [Frag] = []
            for k in sorted {
                let f = frags[k]!
                if !f.junction.isEmpty, kept.contains(where: { !$0.junction.isEmpty && isDuplicate(($0.junction, $0.mates), (f.junction, f.mates)) }) { drop.insert(k) }
                else { kept.append(f) }
            }
        }
        guard !drop.isEmpty else { return (reads, 0) }
        let out = reads.filter { !drop.contains($0.side + "\u{1}" + $0.sample + "\u{1}" + $0.frag) }
        return (out, drop.count)
    }

    static func isDuplicate(_ a: (junction: [(String, [UInt8])], mates: [[UInt8]]), _ b: (junction: [(String, [UInt8])], mates: [[UInt8]])) -> Bool {
        if sameEnds(a, b) { return true }
        var junction = false
        for (ra, sa) in a.junction { for (rb, sb) in b.junction where ra == rb && sameStart(sa, sb) { junction = true } }
        guard junction else { return false }
        if a.mates.isEmpty || b.mates.isEmpty { return true }       // one end known: as far as it can be told
        return a.mates.contains { ma in b.mates.contains { sameStart(ma, $0) } }
    }

    static let endBP = 40, endShift = 0, bothEndsShift = 5, endMinOverlap = 30, endMinIdentity = 0.9
    static let lcWindow = 12, lcMaxTrimers = 4, informativeMin = 25

    /// The fragments share one molecule end exactly, or both within `bothEndsShift` (see the file header).
    static func sameEnds(_ a: (junction: [(String, [UInt8])], mates: [[UInt8]]), _ b: (junction: [(String, [UInt8])], mates: [[UInt8]])) -> Bool {
        let ja = a.junction.map { $0.1 }, jb = b.junction.map { $0.1 }
        for x in ja + a.mates { for y in jb + b.mates where sharedEnd(x, y, tol: endShift) { return true } }
        func both(_ p: [[UInt8]], _ q: [[UInt8]], _ r: [[UInt8]], _ t: [[UInt8]]) -> Bool {
            p.contains { x in q.contains { sharedEnd(x, $0, tol: bothEndsShift) } } && r.contains { x in t.contains { sharedEnd(x, $0, tol: bothEndsShift) } }
        }
        return both(ja, jb, a.mates, b.mates) || both(ja, b.mates, a.mates, jb)
    }

    /// The reads start, or end, at the same base (+- tol) with the same sequence there.
    static func sharedEnd(_ a: [UInt8], _ b: [UInt8], tol: Int) -> Bool {
        guard a.count >= endBP, b.count >= endBP else { return false }
        let pairs = [(Array(a.prefix(endBP)), Array(b.prefix(endBP))), (Array(a.suffix(endBP)), Array(b.suffix(endBP)))]
        for (x, y) in pairs where informative(x) && informative(y) && shiftMatch(x, y, tol: tol) { return true }
        return false
    }

    /// y starts within tol bases of x (>= endMinIdentity over an overlap >= endMinOverlap).
    static func shiftMatch(_ x: [UInt8], _ y: [UInt8], tol: Int) -> Bool {
        for d in -tol...tol {
            let ix = max(0, d), iy = max(0, -d)
            let n = min(x.count - ix, y.count - iy)
            guard n >= endMinOverlap else { continue }
            var same = 0
            for j in 0..<n where x[ix + j] == y[iy + j] { same += 1 }
            if Double(same) >= endMinIdentity * Double(n) { return true }
        }
        return false
    }

    /// >= informativeMin bases outside low-complexity sequence (a 12-bp window with <= 4 distinct 3-mers: poly-A/G,
    /// di-/tri-/tetranucleotide repeats) -- such an end matches any other and proves nothing.
    static func informative(_ s: [UInt8]) -> Bool {
        let w = min(lcWindow, s.count)
        guard w >= 3 else { return false }
        var lc = [Bool](repeating: false, count: s.count)
        for st in 0...(s.count - w) {
            var tri = Set<UInt32>()
            for i in st..<(st + w - 2) { tri.insert(UInt32(s[i]) << 16 | UInt32(s[i + 1]) << 8 | UInt32(s[i + 2])) }
            if tri.count <= lcMaxTrimers { for i in st..<(st + w) { lc[i] = true } }
        }
        return lc.lazy.filter { !$0 }.count >= informativeMin
    }

    /// The two reads agree from (almost) the same first base.
    static func sameStart(_ a: [UInt8], _ b: [UInt8]) -> Bool {
        let shorter = min(a.count, b.count)
        guard shorter >= minOverlap else { return false }
        for k in -maxShift...maxShift {
            let ia = max(0, k), ib = max(0, -k)
            let o = min(a.count - ia, b.count - ib)
            guard o >= max(minOverlap, shorter - 6) else { continue }
            var mm = 0
            var j = 0
            while j < o && mm <= maxMismatch {
                if a[ia + j] != b[ib + j] && a[ia + j] != 78 && b[ib + j] != 78 { mm += 1 }   // N never counts
                j += 1
            }
            if mm <= maxMismatch { return true }
        }
        return false
    }
}
