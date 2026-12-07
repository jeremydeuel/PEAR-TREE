// RunFolder — streaming reader of a pipeline results folder (port of the cache-building half of data.py).
//
// MEMORY: every file is scanned once with LineReader / a samtools pipe and filtered to the wanted locus set while
// scanning. Peak = the raw evidence of the WANTED loci only (all their reads, annotation rows, hits) plus one line
// buffer (1 MiB) + one 64 KiB pipe chunk; nothing else is held. `reads.fa.gz`, `joint.tsv`, the BAMs are never
// materialised. There is no per-locus cap on reads (data.py has none either).
import Foundation
import PTBase

public struct RunFolder: Sendable {
    public let path: String
    public let patient: String
    /// "GRCh38" if the (first 200) somatic loci have chr-prefixed contigs, else "GRCh37" (data.py meta.assembly).
    public let assembly: String
    /// size+mtime of every source file as JSON (data.py `_fingerprint` without the schema), for staleness checks.
    public let sourceStamp: String
    let somatic: [SomaticRow]

    enum Source: String, CaseIterable {
        case combined, annotated, evidence, reads, farm_bam, full_bam, genotypes, joint, somatic_xlsx
    }
    func file(_ s: Source) -> String {
        let suffix: [Source: String] = [
            .combined: "combined.txt.gz", .annotated: "annotated.csv.gz", .evidence: "insertions.evidence.tsv.gz",
            .reads: "insertions.reads.fa.gz", .farm_bam: "insertionsonly.bam", .full_bam: "bam", .genotypes: "genotypes.csv.gz",
            .joint: "joint.tsv", .somatic_xlsx: "somatic.xlsx"]
        return "\(path)/\(patient).\(suffix[s]!)"
    }
    var spliceFile: String { "\(path)/\(patient).combined.splice.tsv" }

    public init(path: String) throws {
        let dir = URL(fileURLWithPath: (path as NSString).expandingTildeInPath).standardizedFileURL.path
        let names = (try? FileManager.default.contentsOfDirectory(atPath: dir)) ?? []
        guard let first = names.filter({ $0.hasSuffix(".combined.txt.gz") }).sorted().first else {
            throw PTError("no *.combined.txt.gz in \(dir)")
        }
        self.path = dir
        self.patient = String(first.dropLast(".combined.txt.gz".count))
        // stamp
        var parts: [String] = []
        let fm = FileManager.default
        let probe = RunFolderPaths(dir: dir, patient: patient)
        for s in Source.allCases.sorted(by: { $0.rawValue < $1.rawValue }) {
            let f = probe.file(s)
            if let a = try? fm.attributesOfItem(atPath: f), let size = a[.size] as? NSNumber, let m = a[.modificationDate] as? Date {
                parts.append("\"\(s.rawValue)\":[\(size.int64Value),\(Int(m.timeIntervalSince1970))]")
            } else { parts.append("\"\(s.rawValue)\":null") }
        }
        self.sourceStamp = "{" + parts.joined(separator: ",") + "}"
        let rows = try Self.readSomatic(probe.file(.somatic_xlsx))
        self.somatic = rows
        self.assembly = rows.prefix(200).allSatisfy { r in
            (try? parseLocusID(r.locus))?.contig.hasPrefix("chr") ?? false
        } ? "GRCh38" : "GRCh37"
    }

    /// Rows of `<P>.somatic.xlsx` sheet "somatic" in xlsx order (empty when there is no xlsx), first row wins on a
    /// duplicate locus (data.py INSERT OR IGNORE).
    public func somaticRows() throws -> [SomaticRow] { somatic }

    // MARK: xlsx -> SomaticRow (data.py build_somatic)
    static func readSomatic(_ xlsx: String) throws -> [SomaticRow] {
        guard FileManager.default.fileExists(atPath: xlsx) else { return [] }
        let rows = try XLSX.readSheet(path: xlsx, sheet: "somatic")
        guard let hdr = rows.first else { return [] }
        let header: [String] = hdr.cells.map { v in v == .null ? "" : v.text }
        var out: [SomaticRow] = []
        var seen = Set<String>()
        for r in rows.dropFirst() {
            var d: [String: JSONValue] = [:]
            for (i, h) in header.enumerated() where i < r.cells.count && !h.isEmpty { d[h] = r.cells[i] }
            guard let lv = d["locus"], lv != .null, lv != .string(""), lv != .number(0) else { continue }
            let locus = lv.text
            guard seen.insert(locus).inserted else { continue }
            func str(_ k: String) -> String? { d[k].flatMap { $0 == .null ? nil : $0.text } }
            func dbl(_ k: String) -> Double? { d[k]?.double }
            out.append(SomaticRow(
                locus: locus, row: r.number - 2, tier: str("tier"), tierNote: str("tier_note"),
                elementClass: str("element_class"), conclusion: str("conclusion"), element: str("element"),
                tprtCall: str("tprt_call"), tprtScore: dbl("tprt_score"), jointBest: str("joint_best"),
                nCarriers: dbl("n_carriers").map { Int($0.rounded(.towardZero)) }, values: d))
        }
        return out
    }
}

/// Path helper usable before `RunFolder` is fully initialised.
struct RunFolderPaths {
    let dir: String, patient: String
    func file(_ s: RunFolder.Source) -> String {
        let suffix: [RunFolder.Source: String] = [
            .combined: "combined.txt.gz", .annotated: "annotated.csv.gz", .evidence: "insertions.evidence.tsv.gz",
            .reads: "insertions.reads.fa.gz", .farm_bam: "insertionsonly.bam", .full_bam: "bam", .genotypes: "genotypes.csv.gz",
            .joint: "joint.tsv", .somatic_xlsx: "somatic.xlsx"]
        return "\(dir)/\(patient).\(suffix[s]!)"
    }
}
