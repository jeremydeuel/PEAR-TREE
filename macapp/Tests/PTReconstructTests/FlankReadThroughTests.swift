// A contig that reads through the insert into the far flank behind a homopolymer (AX001 chr5:116770335-116770341).
// Sequences are synthetic.
import XCTest
import PTBase
import PTAlign
@testable import PTReconstruct

final class FlankReadThroughTests: XCTestCase {
    let element = "GGAGCTTGCAGTGAGCCGAGATCCCGCCACTGCACTCCAGCCTGGGCGACAGAGCGAGACTCCGTCTC"
    // starts with a run of A, like the far flank of an insertion into an A-rich target
    let flank = "AAAAAAAACAGAGTCAGCATCTTGTCTGAAGTAGATAGATCTAACTTAGGACACTAGGTTGGGACGAATTTGGGCACTCTTGGTTAACCAAGTGAATCTTAAGTATCATAAGACAGACCACACCTTCAGGACTCTTAGACATGTTGTCGTACAGCAGT"

    func b(_ s: String) -> Bytes { Array(s.utf8) }

    func testReadThroughIsCutAtTheRun() {
        // element + A45 (tail, its interruption and the flank's A8 smeared into one run) + dephased flank start + flank
        let ins = b(element + String(repeating: "A", count: 45) + "GCAGCAC" + String(flank.dropFirst(20)))
        let cut = flankReadThrough(ins, b(flank))
        XCTAssertNotNil(cut)
        XCTAssertGreaterThanOrEqual(cut!, element.count)
        XCTAssertLessThanOrEqual(cut!, element.count + 45)
    }

    func testNoRunNoCut() {
        // the same flank copy NOT behind a homopolymer is something else (left alone)
        let ins = b(element + "GCTAGCTAGGCTAACGTCAGT" + String(flank.dropFirst(20)))
        XCTAssertNil(flankReadThrough(ins, b(flank)))
        // an insert that never reaches the flank
        XCTAssertNil(flankReadThrough(b(element + String(repeating: "A", count: 30)), b(flank)))
    }

    func testJoinAtRunTakesTheRunFromL() {
        let r = b(element + String(repeating: "A", count: 33))
        let l = b("CTCCTTCC" + String(repeating: "A", count: 25) + "CAAACAA")
        let j = joinAtRun(r, l)
        XCTAssertNotNil(j)
        XCTAssertEqual(str(j!.0), element + String(repeating: "A", count: 25) + "CAAACAA")
        XCTAssertEqual(j!.1, 8)
        XCTAssertNil(joinAtRun(b(element), l))                                                  // R does not end in a run
        XCTAssertNil(joinAtRun(r, b("CTCCTTCC" + String(repeating: "T", count: 25) + "CAAACAA")))  // different base
    }
}
