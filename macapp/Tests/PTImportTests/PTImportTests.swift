import XCTest
import PTBase
@testable import PTImport

final class PTImportTests: XCTestCase {
    static let fixtures: URL = {
        // .../macapp/Tests/PTImportTests/PTImportTests.swift -> .../macapp/.fixtures
        URL(fileURLWithPath: #filePath).deletingLastPathComponent().deletingLastPathComponent().deletingLastPathComponent()
            .appendingPathComponent(".fixtures")
    }()

    func requireFixtures(_ p: String) throws -> RunFolder {
        let run = Self.fixtures.appendingPathComponent("runs/\(p)")
        guard FileManager.default.fileExists(atPath: run.path) else { throw XCTSkip(".fixtures absent") }
        return try RunFolder(path: run.path)
    }

    // recursive null-dropping + numeric-tolerant diff; returns mismatching paths
    static func strip(_ v: JSONValue) -> JSONValue? {
        switch v {
        case .null: return nil
        case .object(let o): return .object(o.compactMapValues { strip($0) })
        case .array(let a): return .array(a.map { strip($0) ?? .null })
        default: return v
        }
    }
    static func diff(_ a: JSONValue?, _ b: JSONValue?, _ path: String, _ out: inout [String]) {
        switch (a, b) {
        case (nil, nil): return
        case (.object(let x)?, .object(let y)?):
            for k in Set(x.keys).union(y.keys).sorted() { diff(x[k], y[k], path + "." + k, &out) }
        case (.array(let x)?, .array(let y)?):
            if x.count != y.count { out.append("\(path) count \(x.count) vs \(y.count)"); return }
            for (i, (p, q)) in zip(x, y).enumerated() { diff(p, q, "\(path)[\(i)]", &out) }
        case (.number(let x)?, .number(let y)?):
            if abs(x - y) > 1e-9 * max(1, abs(x)) { out.append("\(path) \(x) vs \(y)") }
        default:
            if a != b { out.append("\(path) \(String(describing: a).prefix(80)) vs \(String(describing: b).prefix(80))") }
        }
    }

    func parity(_ p: String, assembly: String, nLoci: Int) throws {
        let run = try requireFixtures(p)
        XCTAssertEqual(run.patient, p)
        XCTAssertEqual(run.assembly, assembly)
        let gdir = Self.fixtures.appendingPathComponent("gold_raw/\(p)")
        let idx = try JSONDecoder().decode(JSONValue.self, from: Data(contentsOf: gdir.appendingPathComponent("_index.json")))
        let goldOrder = idx["somatic_order"]!.array!.map { $0.string! }
        XCTAssertEqual(try run.somaticRows().map(\.locus), goldOrder, "xlsx order")
        XCTAssertEqual(goldOrder.count, nLoci)

        let t0 = Date()
        let loci = try run.loadRawLoci()
        print("\(p): loadRawLoci \(loci.count) loci in \(String(format: "%.2f", Date().timeIntervalSince(t0))) s")
        XCTAssertEqual(loci.count, nLoci)

        var mismatches: [String: Int] = [:], examples: [String] = [], fields = 0, extra = Set<String>()
        for id in goldOrder {
            guard let raw = loci[id] else { XCTFail("missing \(id)"); continue }
            let enc = try JSONDecoder().decode(JSONValue.self, from: JSONEncoder().encode(raw))
            let gold = try JSONDecoder().decode(JSONValue.self,
                from: Data(contentsOf: gdir.appendingPathComponent(id.replacingOccurrences(of: ":", with: "_") + ".json")))
            guard case .object(var g) = gold, case .object(var o) = enc else { XCTFail("not objects"); continue }
            for k in o.keys where g[k] == nil { extra.insert(k); o[k] = nil }
            g = g.compactMapValues { Self.strip($0) }; o = o.compactMapValues { Self.strip($0) }
            fields += g.count
            var d: [String] = []
            Self.diff(.object(g), .object(o), "", &d)
            for m in d {
                let top = String(m.dropFirst().prefix { $0 != "." && $0 != "[" && $0 != " " })
                mismatches[top, default: 0] += 1
                if examples.count < 12 { examples.append("\(id): \(m)") }
            }
        }
        print("\(p): compared \(goldOrder.count) loci, \(fields) top-level fields; mismatches \(mismatches); swift-only keys \(extra.sorted())")
        XCTAssertTrue(mismatches.isEmpty, "mismatches: \(mismatches)\n" + examples.joined(separator: "\n"))
    }

    func testParityPD57332() throws { try parity("PD57332", assembly: "GRCh38", nLoci: 10) }
    func testParityPD42191() throws { try parity("PD42191", assembly: "GRCh37", nLoci: 155) }

    /// somatic xlsx reader vs the gold `somatic` dict inside the app's gold LOCUS json
    func testSomaticXlsxAgainstLocusGold() throws {
        for p in ["PD57332", "PD42191"] {
            let run = try requireFixtures(p)
            let dir = Self.fixtures.appendingPathComponent("gold/\(p)/locus")
            var n = 0
            for r in try run.somaticRows() {
                let f = dir.appendingPathComponent(r.locus.replacingOccurrences(of: ":", with: "_") + ".json")
                guard let data = try? Data(contentsOf: f) else { continue }
                let gold = try JSONDecoder().decode(JSONValue.self, from: data)
                guard let s = gold["somatic"], s != .null else { continue }
                var d: [String] = []
                Self.diff(Self.strip(s), Self.strip(.object(r.values)), "", &d)
                XCTAssertTrue(d.isEmpty, "\(p) \(r.locus): \(d.prefix(5))")
                n += 1
            }
            XCTAssertGreaterThan(n, 0)
            print("\(p): somatic dict equal for \(n) loci")
        }
    }

    func testNumAndLocusId() throws {
        XCTAssertEqual(Text.num(""), .null)
        XCTAssertEqual(Text.num("12"), .number(12))
        XCTAssertEqual(Text.num("-0.5"), .number(-0.5))
        XCTAssertEqual(Text.num("1e3"), .number(1000))
        XCTAssertEqual(Text.num("nan"), .string("nan"))
        XCTAssertEqual(Text.num("inf"), .string("inf"))
        XCTAssertEqual(Text.num("0x10"), .string("0x10"))
        XCTAssertEqual(Text.num("4,4,4"), .string("4,4,4"))
        let p = try parseLocusID("HLA-A*01:01:01:01:100-120")
        XCTAssertEqual(p.contig, "HLA-A*01:01:01:01"); XCTAssertEqual(p.gap, 20)
        let o = try parseLocusID("chr1:polyA_500-520")
        XCTAssertEqual(o.kind, "ONE_SIDED"); XCTAssertEqual(o.tokenOn, "start"); XCTAssertNil(o.gap)
        XCTAssertEqual(try parseLocusID("1:10-5").kind, "DELETION")
    }
}
