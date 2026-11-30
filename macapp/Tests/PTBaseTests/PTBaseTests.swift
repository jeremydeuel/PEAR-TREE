import XCTest
@testable import PTBase

final class PTBaseTests: XCTestCase {
    func testRevcomp() { XCTAssertEqual(Seq.revcomp("ACGTnacg"), "cgtnACGT") }

    func testBlobRoundTrip() {
        let d = Data(String(repeating: "ACGTACGTTTGA", count: 5000).utf8)
        let c = Blob.compress(d)
        XCTAssertLessThan(c.count, d.count / 10)
        XCTAssertEqual(Blob.decompress(c), d)
    }

    func testLineReaderGzipAndSubprocess() throws {
        let dir = FileManager.default.temporaryDirectory.appendingPathComponent(UUID().uuidString)
        try FileManager.default.createDirectory(at: dir, withIntermediateDirectories: true)
        let plain = dir.appendingPathComponent("a.txt")
        let long = String(repeating: "x", count: 3_000_000)
        try Data("one\ntwo\r\n\(long)\nlast".utf8).write(to: plain)
        try Subprocess.run("/usr/bin/gzip", ["-k", plain.path])
        for p in [plain.path, plain.path + ".gz"] {
            let r = try LineReader(path: p)
            var lines = [String]()
            while let l = r.next() { lines.append(l) }
            XCTAssertEqual(lines.count, 4)
            XCTAssertEqual(lines[1], "two")
            XCTAssertEqual(lines[2].count, long.count)
            XCTAssertEqual(lines[3], "last")
        }
        var sp = Subprocess.LineSplitter(); var got = [String]()
        try Subprocess.stream("/bin/cat", [plain.path]) { sp.feed($0) { got.append(String($0.prefix(4))) } }
        sp.finish { got.append(String($0)) }
        XCTAssertEqual(got, ["one", "two\r", "xxxx", "last"])
    }

    func testJSONValue() throws {
        let v = try JSONDecoder().decode(JSONValue.self, from: Data(#"{"a":[1,2.5,"x",null,true]}"#.utf8))
        XCTAssertEqual(v["a"]?.array?[0].int, 1)
        XCTAssertEqual(v["a"]?.array?[1].text, "2.5")
    }
}
