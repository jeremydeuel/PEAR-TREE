// PTRules — Python-semantics helpers for the annotate_v2 port.
//
// The rules operate on junction strings whose CASE is data (UPPER = aligned to the reference,
// lower = clipped / inserted), so everything works on raw ASCII bytes and reproduces Python's
// str semantics exactly: negative slice indices, str.find, str.upper, isupper/islower,
// Shannon entropy summed in first-occurrence order (float results feed threshold comparisons,
// so the summation order matters), %-formatting of floats.
import Foundation

typealias Bytes = [UInt8]

@inline(__always) func bytes(_ s: String) -> Bytes { Array(s.utf8) }
@inline(__always) func str(_ b: Bytes) -> String { String(decoding: b, as: UTF8.self) }

enum Py {
    // MARK: slicing / case

    @inline(__always) static func clampIndex(_ i: Int, _ n: Int) -> Int {
        i < 0 ? max(0, i + n) : min(i, n)
    }

    /// Python `a[start:end]` (either bound may be negative or out of range; nil = open).
    static func slice(_ a: Bytes, _ start: Int? = nil, _ end: Int? = nil) -> Bytes {
        let n = a.count
        let s = start.map { clampIndex($0, n) } ?? 0
        let e = end.map { clampIndex($0, n) } ?? n
        return s < e ? Array(a[s..<e]) : []
    }

    @inline(__always) static func isUpper(_ c: UInt8) -> Bool { c >= 65 && c <= 90 }
    @inline(__always) static func isLower(_ c: UInt8) -> Bool { c >= 97 && c <= 122 }
    @inline(__always) static func isACGT(_ c: UInt8) -> Bool { c == 65 || c == 67 || c == 71 || c == 84 }
    @inline(__always) static func isDigit(_ c: UInt8) -> Bool { c >= 48 && c <= 57 }

    static func upper(_ a: Bytes) -> Bytes { a.map { isLower($0) ? $0 - 32 : $0 } }

    static func count(_ a: Bytes, _ c: UInt8) -> Int {
        var n = 0
        for x in a where x == c { n += 1 }
        return n
    }

    /// Python `hay.find(needle, start)`.
    static func find(_ hay: Bytes, _ needle: Bytes, from start: Int = 0) -> Int {
        let n = hay.count, m = needle.count
        let s = start < 0 ? max(0, start + n) : start
        if s > n { return -1 }
        if m == 0 { return s }
        if m > n - s { return -1 }
        let first = needle[0]
        return hay.withUnsafeBufferPointer { h in
            needle.withUnsafeBufferPointer { nd in
                var i = s
                let last = n - m
                while i <= last {
                    if h[i] == first && memcmp(h.baseAddress! + i, nd.baseAddress!, m) == 0 { return i }
                    i += 1
                }
                return -1
            }
        }
    }

    @inline(__always) static func contains(_ hay: Bytes, _ needle: Bytes) -> Bool { find(hay, needle) >= 0 }

    /// Python `sum(x != y for x, y in zip(a, b))`.
    static func mismatches<A: Collection, B: Collection>(_ a: A, _ b: B) -> Int
        where A.Element == UInt8, B.Element == UInt8 {
        var n = 0
        for (x, y) in zip(a, b) where x != y { n += 1 }
        return n
    }

    // MARK: sequence utilities of Insertion

    /// `_shannon`: per-base entropy (bits) of the upper-cased sequence, terms summed in the
    /// order the symbols first occur (Python dict order), then negated.
    static func shannon(_ seq: Bytes) -> Double {
        if seq.isEmpty { return 0.0 }
        var order: [UInt8] = []
        var counts = [Int](repeating: 0, count: 256)
        for b0 in seq {
            let b = isLower(b0) ? b0 - 32 : b0
            if counts[Int(b)] == 0 { order.append(b) }
            counts[Int(b)] += 1
        }
        let n = Double(seq.count)
        var total = 0.0
        for b in order {
            let p = Double(counts[Int(b)]) / n
            total += p * log2(p)
        }
        return -total
    }

    /// `_longest_submatch`: length of the longest substring of `a` occurring in `b` (both
    /// upper-cased). The Python scan is exactly the longest common substring (containment is
    /// monotone in the substring length), computed here by dynamic programming.
    static func longestSubmatch(_ a0: Bytes, _ b0: Bytes) -> Int {
        let a = upper(a0), b = upper(b0)
        if a.isEmpty || b.isEmpty { return 0 }
        var prev = [Int](repeating: 0, count: b.count + 1)
        var cur = prev
        var best = 0
        for i in 0..<a.count {
            let ai = a[i]
            for j in 0..<b.count {
                if ai == b[j] {
                    let v = prev[j] + 1
                    cur[j + 1] = v
                    if v > best { best = v }
                } else {
                    cur[j + 1] = 0
                }
            }
            swap(&prev, &cur)
        }
        return best
    }

    /// `_rc` / `_revcomp`: upper-cased reverse complement (non-ACGT symbols kept, upper-cased).
    static func rc(_ a: Bytes) -> Bytes {
        var out = Bytes()
        out.reserveCapacity(a.count)
        for c0 in a.reversed() {
            let c = isLower(c0) ? c0 - 32 : c0
            switch c {
            case 65: out.append(84)
            case 67: out.append(71)
            case 71: out.append(67)
            case 84: out.append(65)
            default: out.append(c)
            }
        }
        return out
    }

    /// `re.search(r"[ACGT]t{n}", s)` (case-sensitive: an aligned base, then n clipped t).
    static func hasRightPolyA(_ s: Bytes, _ n: Int) -> Bool {
        let c = s.count
        var run = 0                       // length of the run of 't' starting at i+1
        var i = c - 1
        while i >= 0 {
            if isACGT(s[i]) && run >= n { return true }
            run = s[i] == 116 ? run + 1 : 0
            i -= 1
        }
        return false
    }

    /// `re.search(r"a{n}[ACGT]", s)`.
    static func hasLeftPolyA(_ s: Bytes, _ n: Int) -> Bool {
        var run = 0                       // length of the run of 'a' ending at i-1
        for x in s {
            if isACGT(x) && run >= n { return true }
            run = x == 97 ? run + 1 : 0
        }
        return false
    }

    // MARK: numbers / formatting

    @inline(__always) static func floorDiv(_ a: Int, _ b: Int) -> Int {
        let q = a / b
        return (a % b != 0 && ((a < 0) != (b < 0))) ? q - 1 : q
    }

    /// Python `f"{x:.<digits>f}"` (correctly rounded, ties to even on the exact binary value,
    /// as C printf does).
    static func fixed(_ x: Double, _ digits: Int) -> String { String(format: "%.\(digits)f", x) }

    /// Python `str(list_of_one_string)` for RepeatMasker's slash-less repClass, e.g. "['Simple_repeat']".
    static func reprList1(_ s: String) -> String {
        if s.contains("'") && !s.contains("\"") { return "[\"\(s)\"]" }
        return "['\(s.replacingOccurrences(of: "\\", with: "\\\\").replacingOccurrences(of: "'", with: "\\'"))']"
    }

    /// Python `int(s)` for a pure ASCII-digit string (regex `\d+` groups), nil on overflow.
    static func parseInt(_ s: Substring) -> Int? {
        var v = 0
        for c in s.utf8 {
            guard isDigit(c) else { return nil }
            let (m, o1) = v.multipliedReportingOverflow(by: 10)
            let (a, o2) = m.addingReportingOverflow(Int(c - 48))
            if o1 || o2 { return nil }
            v = a
        }
        return s.isEmpty ? nil : v
    }

    /// `_MAP_RE = ^(.+):(\d+)[+-]?$` → (contig, pos).
    static func parseMap(_ s: String) -> (String, Int)? {
        var body = Substring(s)
        if body.contains("\n") { return nil }
        if let l = body.last, l == "+" || l == "-" { body = body.dropLast() }
        guard let colon = body.lastIndex(of: ":") else { return nil }
        let contig = body[..<colon], num = body[body.index(after: colon)...]
        guard !contig.isEmpty, let p = parseInt(num) else { return nil }
        return (String(contig), p)
    }

    /// `_LOCUS_RE = ^(.+):(\d+)-(\d+)$` → (contig, start, end).
    static func parseLocus(_ s: String) -> (String, Int, Int)? {
        if s.contains("\n") { return nil }
        guard let colon = s.lastIndex(of: ":") else { return nil }
        let contig = s[..<colon], rest = s[s.index(after: colon)...]
        guard !contig.isEmpty else { return nil }
        let parts = rest.split(separator: "-", omittingEmptySubsequences: false)
        guard parts.count == 2, let a = parseInt(parts[0]), let b = parseInt(parts[1]) else { return nil }
        return (String(contig), a, b)
    }

    static func bareContig(_ c: String) -> String { c.hasPrefix("chr") ? String(c.dropFirst(3)) : c }

    /// Python `str.isdigit()` (ASCII): non-empty, all digits.
    static func isDigitString(_ s: String) -> Bool { !s.isEmpty && s.utf8.allSatisfy(isDigit) }
}
