// A clip read is placed on its own junction, not wherever free local alignment scores best
// (PD4781 21:47419885-47419892, PD48402 chr7:3954506-3954527). Sequences are synthetic.
import XCTest
import PTBase
import PTAlign
@testable import PTReconstruct

final class AnchoredPlacementTests: XCTestCase {
    func b(_ s: String) -> Bytes { Array(s.utf8) }
    let unit = "GGGGGACGTGTGAGGATCAT"
    let uniqueUp = "ACTGTCAGTTCAGGCATTCGATCCGTAGGCTAATCGGATTACGCTAGTCCGATAGGCTTAACGGTCATGCA"
    let uniqueDown = "TTGACCGTAAGCTTGCATCGGATACCGTTAGCAATCGGCTAACTGGATCGTACCGATTGCAAGTCCGATA"
    let stub = "CTAGTTCAGACCA"

    /// flank = unique + 6 repeat units; the read is 3 units of flank, the insert's first bases, then junk that looks
    /// like the repeat: a free alignment slides it upstream, the anchored one ends its flank side on the junction.
    func testRClipInTandemRepeatIsPinnedToItsJunction() {
        let up = uniqueUp + String(repeating: unit, count: 6)
        let model = b(up + stub + String(repeating: "N", count: 100) + uniqueDown)
        let j = up.count
        let read = b(String(repeating: unit, count: 3) + stub + "GGGGGAGGTGTGAGGGTCATGGGGGTCGTGTGGGGATCAGGGGGGAGGGGTGAGGGTGAT")
        let mc = EncodedRef(bytes: model)
        let free = place(read, mc)
        XCTAssertNotNil(free)
        XCTAssertLessThan(free!.end, j)                                    // the bug: nowhere near the junction
        let p = place(read, mc, anchor: ClipAnchor(side: "R", junction: j))
        XCTAssertNotNil(p)
        XCTAssertEqual(p!.strand, "+")
        XCTAssertEqual(p!.start, j - 60)
        XCTAssertEqual(p!.end, j + stub.count)
        XCTAssertEqual(p!.qStart, 0); XCTAssertEqual(p!.qEnd, 60 + stub.count)
        XCTAssertEqual(p!.mismatches, 0); XCTAssertEqual(p!.gaps, 0)
        XCTAssertEqual(p!.ops, [])
    }

    /// The clip is reference sequence from further upstream (a deletion): the anchor stays on the L junction and the
    /// clip is shown as the split part where it belongs.
    func testLClipThatIsUpstreamReferenceKeepsItsJunction() {
        let model = b(uniqueUp + String(repeating: unit, count: 6) + "CC" + String(repeating: "N", count: 100) + uniqueDown)
        let j = model.count - uniqueDown.count
        let read = b(String(uniqueUp.suffix(60)) + String(uniqueDown.prefix(50)))
        let mc = EncodedRef(bytes: model)
        let free = place(read, mc)
        XCTAssertEqual(free?.start, uniqueUp.count - 60)                   // the bug: drawn in the upstream flank
        let p = place(read, mc, anchor: ClipAnchor(side: "L", junction: j))
        XCTAssertNotNil(p)
        XCTAssertLessThanOrEqual(p!.start, j); XCTAssertEqual(p!.end, j + 50)
        XCTAssertEqual(p!.qEnd, 110)
        XCTAssertEqual(p!.split?.start, uniqueUp.count - 60)
        XCTAssertEqual(p!.split?.end, uniqueUp.count)
    }

    /// A read already on its junction, and a read that does not hold the junction's flank bases, are left alone.
    func testFreePlacementIsKeptWhenItIsRightOrNoAnchorFits() {
        let up = uniqueUp + String(repeating: unit, count: 2)
        let model = b(up + stub + String(repeating: "N", count: 100) + uniqueDown)
        let mc = EncodedRef(bytes: model)
        let onJunction = b(String(up.suffix(50)) + stub)
        XCTAssertEqual(place(onJunction, mc, anchor: ClipAnchor(side: "R", junction: up.count)), place(onJunction, mc))
        let elsewhere = b(String(uniqueDown.suffix(60)))
        XCTAssertEqual(place(elsewhere, mc, anchor: ClipAnchor(side: "R", junction: up.count)), place(elsewhere, mc))
        XCTAssertNil(anchoredAlignment(elsewhere, model, ClipAnchor(side: "R", junction: up.count)))
    }

    /// A read that matches the model perfectly elsewhere is not dragged onto its junction at a worse identity.
    func testAPerfectFreePlacementBeatsAWorsePinnedOne() {
        let up = uniqueUp
        var x = Array(up.suffix(30))                                        // the junction's flank, 3 mismatches away from it
        for i in [2, 8, 14] { x[i] = x[i] == "A" ? "C" : "A" }
        let tail = "GATTCCGATAGGCATTACGGATCAGGCTTAACGGATACCG"
        let down = String(uniqueDown.prefix(20)) + String(x) + tail
        let model = b(up + stub + String(repeating: "N", count: 100) + down)
        let read = b(String(uniqueDown.prefix(20).suffix(15)) + String(x) + tail)
        let mc = EncodedRef(bytes: model)
        let anchor = ClipAnchor(side: "R", junction: up.count)
        let pinned = anchoredAlignment(read, model, anchor)
        XCTAssertNotNil(pinned)                                             // the seed is there and the flank side passes
        XCTAssertLessThan(pinned!.identity, 0.95)
        let p = place(read, mc, anchor: anchor)
        XCTAssertEqual(p, place(read, mc))
        XCTAssertEqual(p?.identity, 1)
    }

    func testExtendStopsAtTheBestCellAndTracesGaps() {
        let e = extend(b("ACGTACGTTTACGGATCCA"), b("ACGTACGTACGGATCCATTTT"))        // read carries 2 extra T
        XCTAssertEqual(e.qLen, 19); XCTAssertEqual(e.rLen, 17)
        XCTAssertEqual(e.gaps, 2); XCTAssertEqual(e.mismatches, 0); XCTAssertEqual(e.same, 17)
        XCTAssertEqual(e.score, 17 * 2 - 5 - 2)
        XCTAssertEqual(extend(b("TTTT"), b("GGGG")).qLen, 0)
    }
}
