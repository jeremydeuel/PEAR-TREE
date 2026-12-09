import XCTest
@testable import PTModels

final class ENCleavageTests: XCTestCase {
    func testPlusStrand() {
        // window starts at hs1 100; nick at 110: ...TT|AAAA...
        let seq = Array("GCGCGCGCTTAAAAGCGC")
        let c = ENCleavage.at(strand: "+", nick: 110, seq: seq, seqStart: 100)!
        XCTAssertEqual(c.observed, "TTAAAA"); XCTAssertEqual(c.nMatch, 6); XCTAssertTrue(c.degenerate)
    }
    func testMinusStrandIsReverseComplemented() {
        // hs1 + reads TTTT|AA around the nick at 110 -> element sense TT|AAAA
        let seq = Array("GCGCGCTTTTAAGCGCGC")
        let c = ENCleavage.at(strand: "-", nick: 110, seq: seq, seqStart: 100)!
        XCTAssertEqual(c.observed, "TTAAAA"); XCTAssertEqual(c.nMatch, 6)
    }
    func testMismatchesAndDegenerate() {
        let c = ENCleavage.at(strand: "+", nick: 102, seq: Array("CTAGAAC"), seqStart: 100)!
        XCTAssertEqual(c.observed, "CTAGAA"); XCTAssertEqual(c.match, [false, true, true, false, true, true])
        XCTAssertTrue(c.degenerate)
        XCTAssertNil(ENCleavage.at(strand: "+", nick: 101, seq: Array("CTAGAAC"), seqStart: 100))
    }
    func testOrientation() {
        XCTAssertEqual(ENCleavage.orientationFromPolyA(rClip: "ACGTACGTACGTAC", lClip: "ACGTAAAAAAAAAAAAA"), "+")
        XCTAssertEqual(ENCleavage.orientationFromPolyA(rClip: "TTTTTTTTTTTTTGCA", lClip: "ACGTACGTACGTAC"), "-")
        XCTAssertNil(ENCleavage.orientationFromPolyA(rClip: "ACGTACGTACGTAC", lClip: nil))
    }
}
