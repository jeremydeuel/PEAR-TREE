// PTGenome — RepeatMasker / transcript queries through the `tabix` CLI (port of Genome.rmsk / Genome.transcripts).
import Foundation
import PTBase

public struct GenomeRegion: Equatable, Sendable {
    public var contig: String
    public var start: Int      // 0-based
    public var end: Int        // exclusive
    public init(_ contig: String, _ start: Int, _ end: Int) { self.contig = contig; self.start = start; self.end = end }
}

/// `{"start","end","strand","name","class","family","div","rep_start","rep_end","rep_left","id"}`
public struct RmskRecord: Codable, Equatable, Sendable {
    public var start: Int
    public var end: Int
    public var strand: String
    public var name: String
    public var cls: String
    public var family: String
    public var div: Double
    public var repStart: Int
    public var repEnd: Int
    public var repLeft: Int
    public var id: String
    enum CodingKeys: String, CodingKey {
        case start, end, strand, name, cls = "class", family, div
        case repStart = "rep_start", repEnd = "rep_end", repLeft = "rep_left", id
    }
}

/// `{"id","gene","strand","start","end","exons":[[s,e],..],"cds":[s,e]|null,"biotype"}`
public struct TranscriptRecord: Codable, Equatable, Sendable {
    public var id: String
    public var gene: String
    public var strand: String
    public var start: Int
    public var end: Int
    public var exons: [[Int]]
    public var cds: [Int]?
    public var biotype: String
    public init(id: String, gene: String, strand: String, start: Int, end: Int, exons: [[Int]], cds: [Int]?, biotype: String) {
        self.id = id; self.gene = gene; self.strand = strand; self.start = start; self.end = end
        self.exons = exons; self.cds = cds; self.biotype = biotype
    }
    enum CodingKeys: String, CodingKey { case id, gene, strand, start, end, exons, cds, biotype }
    public func encode(to encoder: Encoder) throws {
        var c = encoder.container(keyedBy: CodingKeys.self)
        try c.encode(id, forKey: .id); try c.encode(gene, forKey: .gene); try c.encode(strand, forKey: .strand)
        try c.encode(start, forKey: .start); try c.encode(end, forKey: .end); try c.encode(exons, forKey: .exons)
        try c.encode(cds, forKey: .cds)           // explicit null like the Python dict
        try c.encode(biotype, forKey: .biotype)
    }
}

public final class Annotations: @unchecked Sendable {
    private let tabix: String
    private let rmskPath: String
    private let txPath: String
    /// Max regions per tabix call (command line length).
    public var chunk = 1500

    public init(config: RefConfig = .default) throws {
        guard let t = config.tabix else { throw PTError("tabix not found") }
        tabix = t
        rmskPath = config.rmskBed
        txPath = config.transcriptsBed
        for p in [rmskPath, txPath] where !FileManager.default.fileExists(atPath: p + ".tbi") {
            throw PTError("\(p) (+.tbi) missing: run `python -m insertion_review prep-refs`")
        }
    }

    // MARK: raw batched query

    /// One tabix call per `chunk` regions; `--separate-regions` marks each region's rows with `#<region>`.
    /// Returns, per input region, the tab-split rows (empty for unknown contigs / empty regions).
    private func rows(_ file: String, _ regions: [GenomeRegion]) throws -> [[[Substring]]] {
        var result = [[[Substring]]](repeating: [], count: regions.count)
        var i = 0
        while i < regions.count {
            let j = min(regions.count, i + chunk)
            var names: [String] = []; var idxs: [Int] = []
            for k in i..<j {
                let r = regions[k]
                let s = max(0, r.start), e = max(0, r.end)
                if e <= s { continue }
                names.append("\(r.contig):\(s + 1)-\(e)"); idxs.append(k)
            }
            if !names.isEmpty {
                var next = 0          // next region (in `names` order) a header may belong to
                var cur = -1
                var splitter = Subprocess.LineSplitter()
                func onLine(_ l: Substring) {
                    if l.hasPrefix("#") {
                        let h = String(l.dropFirst())
                        var n = next
                        while n < names.count && names[n] != h { n += 1 }   // skipped regions have no header
                        if n < names.count { cur = idxs[n]; next = n + 1 } else { cur = -1 }
                    } else if cur >= 0, !l.isEmpty {
                        result[cur].append(l.split(separator: "\t", omittingEmptySubsequences: false))
                    }
                }
                try Subprocess.stream(tabix, ["--separate-regions", file] + names) { chunkData in
                    splitter.feed(chunkData, onLine)
                }
                splitter.finish(onLine)
            }
            i = j
        }
        return result
    }

    private static func rmsk(_ f: [Substring]) -> RmskRecord? {
        guard f.count >= 12, let s = Int(f[1]), let e = Int(f[2]), let d = Double(f[7]),
              let a = Int(f[8]), let b = Int(f[9]), let c = Int(f[10]) else { return nil }
        return RmskRecord(start: s, end: e, strand: String(f[3]), name: String(f[4]), cls: String(f[5]),
                          family: String(f[6]), div: d, repStart: a, repEnd: b, repLeft: c, id: String(f[11]))
    }

    private struct TxExtra: Decodable { var exons: [[Int]]; var cds: [Int]? }

    private static func transcript(_ f: [Substring]) -> TranscriptRecord? {
        guard f.count >= 8, let s = Int(f[1]), let e = Int(f[2]),
              let x = try? JSONDecoder().decode(TxExtra.self, from: Data(f[7].utf8)) else { return nil }
        return TranscriptRecord(id: String(f[3]), gene: String(f[4]), strand: String(f[5]), start: s, end: e,
                                exons: x.exons, cds: x.cds, biotype: String(f[6]))
    }

    // MARK: API

    public func rmsk(_ contig: String, _ start: Int, _ end: Int) throws -> [RmskRecord] {
        try rmsk(regions: [GenomeRegion(contig, start, end)])[0]
    }

    public func transcripts(_ contig: String, _ start: Int, _ end: Int) throws -> [TranscriptRecord] {
        try transcripts(regions: [GenomeRegion(contig, start, end)])[0]
    }

    /// Many windows in one tabix call; result i belongs to region i (same order as `Genome.rmsk` per window).
    public func rmsk(regions: [GenomeRegion]) throws -> [[RmskRecord]] {
        try rows(rmskPath, regions).map { $0.compactMap(Annotations.rmsk) }
    }

    public func transcripts(regions: [GenomeRegion]) throws -> [[TranscriptRecord]] {
        try rows(txPath, regions).map { $0.compactMap(Annotations.transcript) }
    }
}
