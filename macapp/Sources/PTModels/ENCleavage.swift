// L1 ORF2p endonuclease cleavage site at an insertion, compared with the canonical 5′-TT|AAAA-3′.
//
// TPRT: the EN nicks the BOTTOM strand (relative to the element's sense strand); the freed 3′-OH T-tract primes on
// the poly-A. Written on the element-sense strand of the pre-insertion reference the site reads 5′-TT|AAAA-3′
// (Jurka 1997; degenerate YY|RRRR), the nick sitting where the insert's 3′ (poly-A) end meets the flank, so with a
// TSD the duplicated bases start right after the `|`.
//   element on hs1 + : nick at the downstream-flank start  -> ref[nick-2 ..< nick+4]
//   element on hs1 − : nick at the upstream-flank end      -> revcomp(ref[nick-4 ..< nick+2])
import Foundation

public struct ENCleavage: Equatable, Sendable {
    public static let canonical = "TTAAAA"
    /// bases before the nick in `canonical` / `observed`
    public static let nickOffset = 2

    /// element orientation on hs1 this candidate assumes
    public var strand: String
    /// hs1 0-based boundary of the first-strand nick
    public var nick: Int
    /// 6 reference bases around the nick, element-sense 5′→3′, upper case (N where outside the window)
    public var observed: String
    /// per base: equals the canonical TT|AAAA
    public var match: [Bool]
    public var nMatch: Int { match.filter { $0 }.count }
    /// fits the degenerate YY|RRRR
    public var degenerate: Bool

    /// One candidate from the site sequence `seq` whose first base is hs1 `seqStart`; nil when the 6-mer is not
    /// fully inside `seq`.
    public static func at(strand: String, nick: Int, seq: [Character], seqStart: Int) -> ENCleavage? {
        let minus = strand == "-"
        let a = nick - (minus ? 4 : 2) - seqStart, b = a + 6
        guard a >= 0, b <= seq.count else { return nil }
        var six = seq[a..<b].map { Character($0.uppercased()) }
        if minus { six = six.reversed().map(complement) }
        let canon = Array(canonical)
        let match = zip(six, canon).map { $0 == $1 }
        let deg = six.enumerated().allSatisfy { i, c in i < nickOffset ? (c == "C" || c == "T") : (c == "A" || c == "G") }
        return ENCleavage(strand: strand, nick: nick, observed: String(six), match: match, degenerate: deg)
    }

    static func complement(_ c: Character) -> Character {
        switch c { case "A": return "T"; case "T": return "A"; case "C": return "G"; case "G": return "C"; default: return "N" }
    }

    /// Element orientation on hs1 from the junction clips (hs1-forward insert sequence): a poly-A run where the
    /// insert meets the downstream flank (end of the L clip) = "+", a poly-T run where it meets the upstream
    /// flank (start of the R clip) = "-". nil when neither or both.
    public static func orientationFromPolyA(rClip: String?, lClip: String?, window: Int = 12, minRun: Int = 10)
        -> String? {
        func rich(_ s: Substring, _ base: Character) -> Bool {
            s.count >= minRun && s.filter { $0 == base || $0 == Character(base.lowercased()) }.count >= minRun
        }
        let plus = lClip.map { rich($0.suffix(window), "A") } ?? false
        let minus = rClip.map { rich($0.prefix(window), "T") } ?? false
        return plus == minus ? nil : (plus ? "+" : "-")
    }
}
