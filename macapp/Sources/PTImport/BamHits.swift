// Port of data.py `_bam_hits`: primary hits per (locus, side) from insertionsonly.bam ("clip") or <P>.bam ("full"),
// streamed from `samtools view -F 2308` (excludes unmapped / secondary / supplementary) and filtered by qname.
import Foundation
import PTBase

enum BamHits {
    enum Which { case clip, full }

    static func read(path: String, keep: Set<String>, recs: [String: SidePair<SideRecord>],
                     which: Which) throws -> [String: SidePair<BamHit>] {
        guard FileManager.default.fileExists(atPath: path) else { return [:] }
        guard let samtools = Subprocess.locate("samtools") else { throw PTError("samtools not found (needed for \(path))") }
        var out: [String: SidePair<BamHit>] = [:]
        var splitter = Subprocess.LineSplitter()
        func handle(_ line: Substring) {
            guard !line.isEmpty, line.first != "@" else { return }
            let u = line.utf8
            let tab = u.firstIndex(of: 9) ?? u.endIndex
            let qname = line[line.startIndex..<tab]
            let (locusS, side) = Text.rpartition(qname, ":")
            guard side == "L" || side == "R" else { return }
            let locus = String(locusS)
            guard keep.contains(locus) else { return }
            let f = line.split(separator: "\t", omittingEmptySubsequences: false)
            guard f.count >= 11, let flag = Int(f[1]) else { return }
            if flag & 0x904 != 0 { return }
            let isRev = flag & 0x10 != 0
            let qs = f[9] == "*" ? "" : String(f[9])
            let q0 = isRev ? Seq.revcomp(qs) : qs
            let rcFlag = which == .clip && side == "L"
            var match = false
            if let rec = recs[locus]?[String(side)] {
                var want: String
                switch which {
                case .clip: want = rec.insert.uppercased()
                case .full: want = (side == "L" ? rec.insert + rec.flank : rec.flank + rec.insert).uppercased()
                }
                if rcFlag { want = Seq.revcomp(want) }
                match = q0.uppercased() == want
            }
            // CIGAR
            let cigarStr = String(f[5])
            var refLen = 0, clipL = 0, clipR = 0
            var haveCigar = false
            if cigarStr != "*" {
                haveCigar = true
                var n = 0
                var ops: [(Int, UInt8)] = []
                for c in cigarStr.utf8 {
                    if c >= 48 && c <= 57 { n = n * 10 + Int(c - 48) } else { ops.append((n, c)); n = 0 }
                }
                for (len, op) in ops where op == 77 || op == 68 || op == 78 || op == 61 || op == 88 { refLen += len } // M D N = X
                if let first = ops.first, first.1 == 83 { clipL = first.0 }
                if let last = ops.last, last.1 == 83 { clipR = last.0 }
            }
            var tags: [String: JSONValue] = [:]
            if f.count > 11 {
                for t in f[11...] {
                    let p = t.split(separator: ":", maxSplits: 2, omittingEmptySubsequences: false)
                    guard p.count == 3 else { continue }
                    switch p[1] {
                    case "i": if let v = Int(p[2]) { tags[String(p[0])] = .number(Double(v)) }
                    case "f": if let v = Double(p[2]) { tags[String(p[0])] = .number(v) }
                    default: tags[String(p[0])] = .string(String(p[2]))
                    }
                }
            }
            let pos = (Int(f[3]) ?? 0) - 1
            var hit = BamHit(
                contig: f[2] == "*" ? nil : String(f[2]), pos: pos, end: haveCigar ? pos + refLen : nil,
                strand: isRev ? "-" : "+", mapq: Int(f[4]) ?? 0,
                asScore: tags["AS"]?.double.map { Int($0) }, xsScore: tags["XS"]?.double.map { Int($0) },
                nm: tags["NM"]?.double.map { Int($0) }, cigar: haveCigar ? cigarStr : nil, seq: qs, qlen: qs.utf8.count,
                clipLeft: clipL, clipRight: clipR, queryIsRcOfClip: rcFlag, matchesRecord: match, nRecords: 1)
            var pair = out[locus] ?? SidePair()
            let s = String(side)
            if let old = pair[s] {
                let n = old.nRecords + 1
                let newAS = (hit.asScore ?? 0) != 0 ? hit.asScore! : -1_000_000_000      // python: `x["as"] or -10**9`
                let oldAS = (old.asScore ?? 0) != 0 ? old.asScore! : -1_000_000_000
                let better = (match && !old.matchesRecord) || (match == old.matchesRecord && newAS > oldAS)
                if better { hit.nRecords = n; pair[s] = hit } else { var o = old; o.nRecords = n; pair[s] = o }
            } else {
                pair[s] = hit
            }
            out[locus] = pair
        }
        try Subprocess.stream(samtools, ["view", "-F", "2308", path]) { chunk in
            splitter.feed(chunk) { handle($0) }
        }
        splitter.finish { handle($0) }
        return out
    }
}
