import Foundation
import PTBase

extension RunFolder {
    /// Streams every source once and returns the `Dataset.get()` equivalent of each requested locus
    /// (default: all somatic loci). `ids` not in the xlsx get an empty `somatic` dict.
    /// Peak memory = the wanted loci's raw evidence (see file header). `progress` gets one line per stage.
    public func loadRawLoci(ids: Set<String>? = nil, progress: ((String) -> Void)? = nil) throws -> [String: RawLocus] {
        let t0 = Date()
        func log(_ m: String) { progress?(String(format: "[import %6.1fs] ", Date().timeIntervalSince(t0)) + m) }
        let rows = somatic
        let byLocus = Dictionary(rows.map { ($0.locus, $0) }, uniquingKeysWith: { a, _ in a })
        let keep: Set<String> = ids ?? Set(rows.map(\.locus))
        let paths = RunFolderPaths(dir: path, patient: patient)
        let fm = FileManager.default

        // combined records ---------------------------------------------------------------------------------
        var recs: [String: SidePair<SideRecord>] = [:]
        do {
            let r = try LineReader(path: paths.file(.combined))
            while let h = r.next() {
                guard let seq = r.next() else { break }
                _ = r.next(); _ = r.next()
                let name = h.dropFirst()
                let (locus, side) = Text.rpartition(name, ":")
                guard keep.contains(String(locus)) else { continue }
                let l = String(locus), s = String(side)
                var pair = recs[l] ?? SidePair()
                if (s == "L" || s == "R"), pair[s] == nil { pair[s] = Text.splitCase(seq, side: s) }
                recs[l] = pair
            }
        }
        log("combined: \(recs.count) of \(keep.count) loci")

        // annotated ----------------------------------------------------------------------------------------
        var ann: [String: [String: JSONValue]] = [:]
        var order: [String: Int] = [:]
        do {
            let r = try LineReader(path: paths.file(.annotated))
            let cols = (r.next() ?? "").split(separator: "\t", omittingEmptySubsequences: false)
            var i = 0
            while let line = r.next() {
                defer { i += 1 }
                let key = String(Text.firstField(line))
                guard keep.contains(key) else { continue }
                order[key] = i
                let v = line.split(separator: "\t", omittingEmptySubsequences: false)
                var row: [String: JSONValue] = [:]
                for (c, x) in zip(cols, v) { row[String(c)] = Text.num(x) }
                row["locus"] = .string(key)
                ann[key] = row
            }
        }
        log("annotated: \(ann.count) rows")

        // evidence -----------------------------------------------------------------------------------------
        var ev: [String: SidePair<[String: JSONValue]>] = [:]
        do {
            let r = try LineReader(path: paths.file(.evidence))
            let cols = (r.next() ?? "").split(separator: "\t", omittingEmptySubsequences: false)
            let ci = cols.firstIndex(of: "clip_consensus")
            while let line = r.next() {
                let key = String(Text.firstField(line))
                guard keep.contains(key) else { continue }
                let v = line.split(separator: "\t", omittingEmptySubsequences: false)
                guard v.count > 1 else { continue }
                let s: String
                switch v[1] { case "LEFT", "L": s = "L"; case "RIGHT", "R": s = "R"; default: continue }
                var pair = ev[key] ?? SidePair()
                if pair[s] == nil {
                    var row: [String: JSONValue] = [:]
                    for (c, x) in zip(cols, v) { row[String(c)] = Text.num(x) }
                    if let ci, ci < v.count { row["clip_consensus"] = .string(String(v[ci])) }
                    pair[s] = row
                    ev[key] = pair
                }
            }
        }
        log("evidence: \(ev.count) loci")

        // BAMs ---------------------------------------------------------------------------------------------
        let farm = try BamHits.read(path: paths.file(.farm_bam), keep: keep, recs: recs, which: .clip)
        let full = try BamHits.read(path: paths.file(.full_bam), keep: keep, recs: recs, which: .full)
        log("bams: insertionsonly \(farm.count) loci, full \(full.count) loci")

        // joint --------------------------------------------------------------------------------------------
        var joint: [String: [String: JSONValue]] = [:]
        if fm.fileExists(atPath: paths.file(.joint)) {
            let r = try LineReader(path: paths.file(.joint))
            let cols = (r.next() ?? "").split(separator: "\t", omittingEmptySubsequences: false).map(String.init)
            let idx = cols.indices.filter { !cols[$0].hasPrefix("p_") }
            let carriersIdx = cols.firstIndex(of: "carriers")
            while let line = r.next() {
                let key = String(Text.firstField(line))
                guard keep.contains(key) else { continue }
                let v = line.split(separator: "\t", omittingEmptySubsequences: false)
                var row: [String: JSONValue] = [:]
                for i in idx { row[cols[i]] = i < v.count ? Text.num(v[i]) : .null }
                row["locus"] = .string(key)
                var car: [JSONValue] = []
                if let ci = carriersIdx, ci < v.count {
                    for x in v[ci].split(separator: ",") where x != "." { car.append(.string(String(x))) }
                }
                row["carriers"] = .array(car)
                joint[key] = row
            }
        }
        log("joint: \(joint.count) loci")

        // genotypes ----------------------------------------------------------------------------------------
        var geno: [String: [String: JSONValue]] = [:]
        if fm.fileExists(atPath: paths.file(.genotypes)) {
            let r = try LineReader(path: paths.file(.genotypes))
            let cols = (r.next() ?? "").split(separator: ";", omittingEmptySubsequences: false).dropFirst()
            while let line = r.next() {
                let u = line.utf8
                let key = String(line[line.startIndex..<(u.firstIndex(of: 59) ?? u.endIndex)])
                guard keep.contains(key) else { continue }
                let v = line.split(separator: ";", omittingEmptySubsequences: false).dropFirst()
                var row: [String: JSONValue] = [:]
                for (c, x) in zip(cols, v) { row[String(c)] = Text.num(x) }
                geno[key] = row
            }
        }
        log("genotypes: \(geno.count) loci")

        // splice (raw) -------------------------------------------------------------------------------------
        var splice: [String: [[String: String]]] = [:]
        if fm.fileExists(atPath: spliceFile) {
            let r = try LineReader(path: spliceFile)
            let cols = (r.next() ?? "").split(separator: "\t", omittingEmptySubsequences: false).map(String.init)
            let ki = cols.firstIndex(of: "insertion") ?? 0
            while let line = r.next() {
                let v = line.split(separator: "\t", omittingEmptySubsequences: false)
                guard ki < v.count, keep.contains(String(v[ki])) else { continue }
                var row: [String: String] = [:]
                for (c, x) in zip(cols, v) { row[c] = String(x) }
                splice[String(v[ki]), default: []].append(row)
            }
        }

        // reads (the big one) ------------------------------------------------------------------------------
        var reads: [String: [ReadRow]] = [:]
        var nReads = 0
        do {
            let r = try LineReader(path: paths.file(.reads))
            var header: String? = nil
            while let line = r.next() {
                let u = line.utf8
                if u.first == 62 { // ">"
                    let end = u.firstIndex(of: 124) ?? u.endIndex
                    let locus = line[line.index(after: line.startIndex)..<end]
                    header = keep.contains(String(locus)) ? line : nil
                    continue
                }
                guard let h = header else { continue }
                header = nil
                let parts = h.dropFirst().split(separator: "|", omittingEmptySubsequences: false)
                guard parts.count >= 6 else { continue }
                let side = parts[1] == "LEFT" ? "L" : (parts[1] == "RIGHT" ? "R" : String(parts[1]))
                let r12s = String(parts[5])
                let r12: JSONValue = (!r12s.isEmpty && r12s.utf8.allSatisfy { $0 >= 48 && $0 <= 57 } && Int(r12s) != nil)
                    ? .number(Double(Int(r12s)!)) : .string(r12s)
                reads[String(parts[0]), default: []].append(
                    ReadRow(side: side, role: String(parts[2]), sample: String(parts[3]), frag: String(parts[4]), r12: r12, seq: line))
                nReads += 1
            }
        }
        var nDup = 0
        for (k, v) in reads {
            let (x, d) = ReadDedup.collapse(v)
            if d > 0 { reads[k] = x; nDup += d }
        }
        log("reads: \(nReads) kept, \(nDup) PCR-duplicate fragments collapsed (ReadDedup)")

        // assemble -----------------------------------------------------------------------------------------
        var out: [String: RawLocus] = [:]
        for k in keep {
            let p = try parseLocusID(k)
            let s = byLocus[k]
            out[k] = RawLocus(
                id: k, contig: p.contig, start: p.start, end: p.end, gap: p.gap, kind: p.kind,
                oneSidedToken: p.oneSidedToken, tokenOn: p.tokenOn,
                annotation: ann[k] ?? [:], annotated: order[k] != nil, index: order[k],
                joint: joint[k], genotypes: geno[k],
                records: recs[k] ?? SidePair(), evidence: ev[k] ?? SidePair(),
                reads: reads[k] ?? [], farmHits: farm[k] ?? SidePair(), fullHits: full[k] ?? SidePair(),
                somatic: s?.values ?? [:], somaticIndex: s?.row ?? -1, splice: splice[k] ?? [])
        }
        log("assembled \(out.count) loci")
        return out
    }

    /// Same data, handed out one locus at a time in xlsx order (requested ids not in the xlsx last, sorted);
    /// each locus is released after its callback returns, so a consumer that writes it away and drops it keeps the
    /// resident set shrinking. (The single pass over reads.fa.gz means everything is gathered before the first call.)
    public func forEachRawLocus(ids: Set<String>? = nil, progress: ((String) -> Void)? = nil,
                                _ body: (RawLocus) throws -> Void) throws {
        var all = try loadRawLoci(ids: ids, progress: progress)
        var seq = try somaticRows().map(\.locus).filter { all[$0] != nil }
        let have = Set(seq)
        seq += all.keys.filter { !have.contains($0) }.sorted()
        for k in seq {
            try autoreleasepool { if let l = all.removeValue(forKey: k) { try body(l) } }
        }
    }
}
