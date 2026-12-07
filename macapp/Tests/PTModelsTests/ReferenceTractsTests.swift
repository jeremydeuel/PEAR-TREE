import XCTest
@testable import PTModels

final class ReferenceTractsTests: XCTestCase {
    /// PD45887 16:71821225 (hs1 chr16:77,604,318+): the AluSx4 A-tail the call sits in.
    func testAluTailAtPD45887() {
        let s = "GACTCCAGCCTGGGCAACACAGCGAGACTCTGTCTCAAAAAAAAAAAAAAAAAAAAATTAGCTGGGTGTGGTG"
        let h = ReferenceTracts.polyA(s, offset: 1000)
        XCTAssertEqual(h.count, 1)
        XCTAssertEqual(h[0].name, "(A)n")
        XCTAssertEqual(h[0].start, 1000 + 36)    // first A of the run after ...TCTC
        XCTAssertEqual(h[0].end, 1000 + 57)      // last A before TTAG
    }

    func testOneMismatchKeptShortRunsDropped() {
        let h = ReferenceTracts.polyA("GGGTTTTTTGTTTTTTGGGAAAAAGGG", offset: 0)
        XCTAssertEqual(h.map(\.name), ["(T)n"])
        XCTAssertEqual(h[0].start, 3); XCTAssertEqual(h[0].end, 16)
        XCTAssertEqual(h[0].strand, "-")
        XCTAssertTrue(ReferenceTracts.polyA("ACGTACGTAAAAAAAAACG", offset: 0).isEmpty)   // 9 bp
    }
}
