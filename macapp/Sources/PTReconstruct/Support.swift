// Low-level helpers of the reconstruct.py port: Python slice semantics on byte strings, homopolymer runs,
// the alignment wrappers and the per-column majority vote ("max('ACGT', key=col.count)").
import Foundation
import PTAlign

typealias Bytes = [UInt8]

enum C {
    static let A = UInt8(ascii: "A"), Cc = UInt8(ascii: "C"), G = UInt8(ascii: "G"), T = UInt8(ascii: "T")
    static let N = UInt8(ascii: "N"), dash = UInt8(ascii: "-")
    static let acgt: [UInt8] = [A, Cc, G, T]
}

@inline(__always) func str(_ b: Bytes) -> String { String(decoding: b, as: UTF8.self) }
@inline(__always) func str(_ b: ArraySlice<UInt8>) -> String { String(decoding: b, as: UTF8.self) }
@inline(__always) func bytes(_ s: String) -> Bytes { Array(s.utf8) }

/// Python `s[lo:hi]` (nil = open end, negative = from the end, clamped).
func sl(_ s: Bytes, _ lo: Int?, _ hi: Int?) -> Bytes {
    let n = s.count
    func norm(_ x: Int?, _ dflt: Int) -> Int {
        guard var v = x else { return dflt }
        if v < 0 { v += n }
        return min(max(v, 0), n)
    }
    let a = norm(lo, 0), b = norm(hi, n)
    return a < b ? Array(s[a..<b]) : []
}

@inline(__always) func upperByte(_ c: UInt8) -> UInt8 { (c >= 97 && c <= 122) ? c - 32 : c }
@inline(__always) func lowerByte(_ c: UInt8) -> UInt8 { (c >= 65 && c <= 90) ? c + 32 : c }
func upper(_ s: Bytes) -> Bytes { s.map(upperByte) }

/// locus.revcomp: ACGTN (both cases) complemented, anything else kept, reversed.
private let compL: [UInt8] = {
    var t = (0..<256).map { UInt8($0) }
    let a = Array("ACGTNacgtn".utf8), b = Array("TGCANtgcan".utf8)
    for k in 0..<a.count { t[Int(a[k])] = b[k] }
    return t
}()
func revcomp(_ s: Bytes) -> Bytes { s.reversed().map { compL[Int($0)] } }

/// reconstruct._COMP1 ("ACGTNacgtn-" -> "TGCANtgcan-")
@inline(__always) func comp1(_ c: UInt8) -> UInt8 { compL[Int(c)] }

/// Python `max("ACGT", key=col.count)`: first of A,C,G,T with the highest count (A when none occur).
@inline(__always) func majority(_ counts: (Int, Int, Int, Int)) -> (UInt8, Int) {
    var best = C.A, bc = counts.0
    if counts.1 > bc { best = C.Cc; bc = counts.1 }
    if counts.2 > bc { best = C.G; bc = counts.2 }
    if counts.3 > bc { best = C.T; bc = counts.3 }
    return (best, bc)
}

func countACGT<S: Sequence>(_ col: S) -> (Int, Int, Int, Int) where S.Element == UInt8 {
    var a = 0, c = 0, g = 0, t = 0
    for x in col {
        switch x {
        case C.A: a += 1
        case C.Cc: c += 1
        case C.G: g += 1
        case C.T: t += 1
        default: break
        }
    }
    return (a, c, g, t)
}

let POLYA_MIN = 10

/// homopolymer_runs: A/T runs >= minLen (<= 1 other base per 8) -> [(start, end, base)].
func homopolymerRuns(_ seq: Bytes, _ minLen: Int = POLYA_MIN) -> [(Int, Int, UInt8)] {
    let s = upper(seq), n = s.count
    var out: [(Int, Int, UInt8)] = []
    var i = 0
    while i < n {
        let b = s[i]
        if b != C.A && b != C.T { i += 1; continue }
        var j = i, bad = 0, last = i
        while j < n {
            if s[j] == b { last = j + 1 } else {
                bad += 1
                if bad > (j - i + 1) / 8 { break }
            }
            j += 1
        }
        if last - i >= minLen {
            out.append((i, last, b))
            i = last
        } else {
            i += 1
        }
    }
    return out
}

/// polya_runs: homopolymer runs with the edges pulled in to the first / last `edge` pure bases.
func polyaRuns(_ seq: Bytes, _ minLen: Int = POLYA_MIN, edge: Int = 6) -> [(Int, Int, UInt8)] {
    let s = upper(seq)
    var out: [(Int, Int, UInt8)] = []
    func pure(_ a: Int, _ b: Int, _ base: UInt8) -> Bool {
        // s[a:b] == base * edge (Python slice, b - a may exceed bounds)
        let x = sl(s, a, b)
        return x.count == edge && x.allSatisfy { $0 == base }
    }
    for (a0, b0, base) in homopolymerRuns(seq, minLen) {
        var a = a0, b = b0
        while b - a >= minLen && !pure(b - edge, b, base) { b -= 1 }
        while b - a >= minLen && !pure(a, a + edge, base) { a += 1 }
        if b - a >= minLen { out.append((a, b, base)) }
    }
    return out
}

func lowcx(_ s0: Bytes) -> Bool {
    if s0.isEmpty { return true }
    let s = upper(s0)
    let (a, c, g, t) = countACGT(s)
    return Double(max(a, c, g, t)) / Double(s.count) > 0.75
}

/// _informative: >= need bases of seq[a:b] outside A/T homopolymer runs and not low-complexity.
func informative(_ seq: Bytes, _ a: Int, _ b: Int, _ need: Int = 18) -> Bool {
    var n = b - a
    for (x, y, _) in homopolymerRuns(seq, 8) { n -= max(0, min(b, y) - max(a, x)) }
    return n >= need && !lowcx(sl(seq, a, b))
}

func hpMask(_ seq: Bytes, _ minLen: Int = 8) -> [Bool] {
    var m = [Bool](repeating: false, count: seq.count)
    for (a, b, _) in homopolymerRuns(seq, minLen) { for i in a..<b { m[i] = true } }
    return m
}

/// _inf_identity: identity over columns whose reference base lies outside A/T runs.
func infIdentity(_ a: Alignment, _ mask: [Bool]) -> Double {
    var j = a.rStart, n = 0, ok = 0
    let q = Array(a.qAln.utf8), r = Array(a.rAln.utf8)
    for k in 0..<min(q.count, r.count) {
        let x = q[k], y = r[k]
        let inside: Bool
        if y == C.dash {
            inside = 0 < j && j < mask.count && mask[j - 1] && mask[min(j, mask.count - 1)]
        } else {
            inside = mask[j]
            j += 1
        }
        if inside { continue }
        n += 1
        if x == y { ok += 1 }
    }
    return n > 0 ? Double(ok) / Double(n) : 0.0
}

// MARK: - alignment wrappers (A._best with DEFAULT_PARAMS)

let PLUS: [Strand] = [.plus]
let BOTH: [Strand] = [.plus, .minus]

@inline(__always)
func best(_ pq: PreparedQuery, _ ref: EncodedRef, _ strands: [Strand], glocal: Bool = false) -> Alignment? {
    Align.best(pq, ref, glocal: glocal, strands: strands)
}

/// Python `sorted(xs, key=...)` / list.sort: stable.
func stableSorted<T, K: Comparable>(_ xs: [T], by key: (T) -> K) -> [T] {
    xs.enumerated().sorted { l, r in
        let a = key(l.element), b = key(r.element)
        return a < b || (!(b < a) && l.offset < r.offset)
    }.map(\.element)
}

// MARK: - Python-style number formatting

/// f"{n:,}"
func comma(_ n: Int) -> String {
    let neg = n < 0
    let d = Array(String(abs(n)))
    var out = ""
    for (i, ch) in d.enumerated() {
        if i > 0 && (d.count - i) % 3 == 0 { out.append(",") }
        out.append(ch)
    }
    return neg ? "-" + out : out
}

/// f"{n:+,}"
func signedComma(_ n: Int) -> String { n < 0 ? comma(n) : "+" + comma(n) }

/// f"{x:.0%}"
func pct0(_ x: Double) -> String { String(format: "%.0f%%", x * 100) }
