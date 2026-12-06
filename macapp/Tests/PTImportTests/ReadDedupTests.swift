import XCTest
import PTBase
@testable import PTImport

/// ReadDedup: PCR copies share the ENDS of their molecule, not always what lies between them.
final class ReadDedupTests: XCTestCase {
    /// deterministic pseudo-random DNA (no repeats worth mentioning)
    static func dna(_ seed: UInt64, _ n: Int) -> String {
        var x = seed &* 6364136223846793005 &+ 1442695040888963407
        var s = ""
        for _ in 0..<n {
            x = x &* 6364136223846793005 &+ 1442695040888963407
            s.append(["A", "C", "G", "T"][Int((x >> 33) % 4)])
        }
        return s
    }
    static func row(_ role: String, _ frag: String, _ seq: String) -> ReadRow {
        ReadRow(side: "L", role: role, sample: "col1", frag: frag, r12: .string("1"), seq: seq)
    }
    func kept(_ rows: [ReadRow]) -> Set<String> { Set(ReadDedup.collapse(rows).reads.map { $0.frag }) }

    func testOneSharedEndIsOneMolecule() {
        let read = Self.dna(1, 151)
        // byte-identical junction reads, mates from different places (failed / chimeric copy)
        let rows = [Self.row("CLIP", "a", read), Self.row("MATE", "a", Self.dna(2, 151)),
                    Self.row("CLIP", "b", read), Self.row("MATE", "b", Self.dna(3, 151))]
        XCTAssertEqual(kept(rows).count, 1)
    }

    func testChimericCopyStoredAsDiscIsTheClipMolecule() {
        let e1 = Self.dna(4, 45), e2 = Self.dna(5, 45)
        // CLIP: read starts with e1, mate ends with e2; DISC: the anchor ends with e2, its mate starts with e1 and
        // carries other sequence behind it (template switch)
        let rows = [Self.row("CLIP", "a", e1 + Self.dna(6, 106)), Self.row("MATE", "a", Self.dna(7, 106) + e2),
                    Self.row("DISC", "b", Self.dna(8, 106) + e2), Self.row("MATE", "b", e1 + Self.dna(9, 106))]
        XCTAssertEqual(kept(rows), ["a"], "the CLIP fragment is the one kept")
    }

    func testBothEndsWithinFiveBases() {
        let r = Self.dna(10, 160), m = Self.dna(11, 160)
        let rows = [Self.row("CLIP", "a", String(r.prefix(151))), Self.row("MATE", "a", String(m.prefix(151))),
                    Self.row("CLIP", "b", String(r.dropFirst(4).prefix(151))), Self.row("MATE", "b", String(m.dropFirst(3).prefix(151)))]
        XCTAssertEqual(kept(rows).count, 1)
        // one end 4 bp apart and the other end elsewhere: two molecules
        let two = [Self.row("CLIP", "a", String(r.prefix(151))), Self.row("MATE", "a", String(m.prefix(151))),
                   Self.row("CLIP", "b", String(r.dropFirst(4).prefix(151))), Self.row("MATE", "b", Self.dna(12, 151))]
        XCTAssertEqual(kept(two).count, 2)
    }

    func testDifferentMoleculesAndLowComplexityEndsAreKept() {
        let rows = [Self.row("CLIP", "a", Self.dna(13, 151)), Self.row("MATE", "a", Self.dna(14, 151)),
                    Self.row("CLIP", "b", Self.dna(15, 151)), Self.row("MATE", "b", Self.dna(16, 151))]
        XCTAssertEqual(kept(rows).count, 2)
        // both reads end in the same poly-A, both mates are poly-G: nothing is known about either end
        let tail = String(repeating: "A", count: 60), g = String(repeating: "G", count: 151)
        let lc = [Self.row("CLIP", "a", Self.dna(17, 91) + tail), Self.row("MATE", "a", g),
                  Self.row("CLIP", "b", Self.dna(18, 91) + tail), Self.row("MATE", "b", g)]
        XCTAssertEqual(kept(lc).count, 2)
    }
}
