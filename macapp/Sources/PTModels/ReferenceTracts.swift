// Reference context drawn next to RepeatMasker: poly-A / poly-T tracts in a reference sequence.
// RepeatMasker folds most Alu / L1 A-tails into the element record (or leaves them out), so a tail
// next to an insertion site is often invisible on the rmsk track. Slippage at such a tail is the
// commonest false insertion (`polya-slippage-is-the-fp-source`), so the reviewer has to see it.

public enum ReferenceTracts {
    /// Shortest tract reported, and the share of its bases that must be the tract base.
    public static let minLen = 10
    public static let minFraction = 0.85

    /// Poly-A and poly-T tracts of `seq` (reference, + strand) as RepeatMasker-like hits.
    /// `offset` = reference position of `seq[0]` (0-based; hits are 0-based half-open).
    /// A tract is a maximal-scoring segment (+1 per tract base, -3 per other base) of >= `minLen` bp
    /// with >= `minFraction` tract bases, trimmed so it starts and ends on the tract base.
    /// Hits: name `(A)n` / `(T)n`, class `polyA`, strand `+` for A, `-` for T (the A-tail of an element
    /// on the minus strand reads as T on +).
    public static func polyA(_ seq: String, offset: Int) -> [RmskHit] {
        let s = Array(seq.uppercased().utf8)
        var out: [RmskHit] = []
        for base in [UInt8(ascii: "A"), UInt8(ascii: "T")] {
            for (a, b) in segments(s, base) {
                let n = s[a..<b].filter { $0 == base }.count
                guard b - a >= minLen, Double(n) >= minFraction * Double(b - a) else { continue }
                let isA = base == UInt8(ascii: "A")
                out.append(RmskHit(start: offset + a, end: offset + b, strand: isA ? "+" : "-",
                                   name: isA ? "(A)n" : "(T)n", class: "polyA", family: isA ? "poly-A" : "poly-T",
                                   div: Double(b - a - n) / Double(b - a) * 100, repStart: 1, repEnd: b - a,
                                   repLeft: 0, id: "polyA:\(offset + a)"))
            }
        }
        return out.sorted { $0.start < $1.start }
    }

    /// Maximal-scoring segments (Ruzzo-Tompa style single pass, good enough for homopolymer runs).
    static func segments(_ s: [UInt8], _ base: UInt8) -> [(Int, Int)] {
        var out: [(Int, Int)] = []
        var cur = 0, best = 0, start = 0, bestEnd = 0
        func emit() { if best > 0 { out.append((start, bestEnd)) } }
        for (i, c) in s.enumerated() {
            if cur == 0 {
                guard c == base else { continue }
                start = i; best = 0
            }
            cur += c == base ? 1 : -3
            if cur > best { best = cur; bestEnd = i + 1 }
            if cur <= 0 { emit(); cur = 0; best = 0 }
        }
        emit()
        return out
    }
}
