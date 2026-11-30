import Foundation
import XCTest
@testable import PTGenome

enum Fix {
    static let testsDir = URL(fileURLWithPath: #filePath).deletingLastPathComponent()
    static let macapp = testsDir.deletingLastPathComponent().deletingLastPathComponent()
    static let gold = macapp.appendingPathComponent(".fixtures/gold")
    static let expected = testsDir.appendingPathComponent("expected")
    static let cfg = RefConfig.default

    static func need(_ paths: [String]) throws {
        for p in paths where !FileManager.default.fileExists(atPath: p) { throw XCTSkip("missing \(p)") }
    }
    static func expectedData(_ name: String) throws -> Data {
        let u = expected.appendingPathComponent(name)
        guard let d = try? Data(contentsOf: u) else { throw XCTSkip("missing \(u.path)") }
        return d
    }
    static func goldPatients() throws -> [String] {
        guard let l = try? FileManager.default.contentsOfDirectory(atPath: gold.path) else { throw XCTSkip("no .fixtures/gold") }
        let ps = l.filter { FileManager.default.fileExists(atPath: gold.appendingPathComponent($0).appendingPathComponent("locus").path) }.sorted()
        if ps.isEmpty { throw XCTSkip("no gold loci") }
        return ps
    }
    static func goldLoci(_ p: String) throws -> [GoldLocus] {
        let dir = gold.appendingPathComponent(p).appendingPathComponent("locus")
        let files = try FileManager.default.contentsOfDirectory(atPath: dir.path).filter { $0.hasSuffix(".json") }.sorted()
        return try files.map { try JSONDecoder().decode(GoldLocus.self, from: Data(contentsOf: dir.appendingPathComponent($0))) }
    }

    /// Resident set size (bytes) of this process.
    static func rss() -> Int {
        var info = mach_task_basic_info()
        var count = mach_msg_type_number_t(MemoryLayout<mach_task_basic_info>.size / MemoryLayout<natural_t>.size)
        let kr = withUnsafeMutablePointer(to: &info) {
            $0.withMemoryRebound(to: integer_t.self, capacity: Int(count)) { task_info(mach_task_self_, task_flavor_t(MACH_TASK_BASIC_INFO), $0, &count) }
        }
        return kr == KERN_SUCCESS ? Int(info.resident_size) : -1
    }
    static func mb(_ b: Int) -> String { String(format: "%.0f MB", Double(b) / 1048576) }
}

struct GoldDiscovery: Codable { var contig: String; var start: Int; var end: Int; var gap: Int?; var token_on: String? }
struct GoldView: Codable { var contig: String; var start: Int; var end: Int; var rmsk: [RmskRecord]; var transcripts: [TranscriptRecord]? }
struct GoldRow: Codable { var side: String; var sample: String?; var anchor_seq: String; var mate_seq: String
                          var anchor_map: Placement?; var mate_map: Placement? }
struct GoldGenomeMap: Codable { var mate_clusters: [PlacementCluster]; var clip_mate_clusters: [PlacementCluster] }
struct GoldLocus: Codable {
    var id: String
    var discovery: GoldDiscovery
    var lift: LocusLift
    var view400: GoldView?
    var view40k: GoldView?
    var discordant_pairs: [GoldRow]
    var clip_mates: [GoldRow]
    var genome_map: GoldGenomeMap
}
