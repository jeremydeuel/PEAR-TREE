// PTGenome — genome-wide read placement with minimap2 (port of gmap.py, batch form).
import Foundation
import PTBase

public struct MapSite: Equatable, Sendable {
    public var contig: String
    public var pos: Int?
    public init(contig: String, pos: Int?) { self.contig = contig; self.pos = pos }
}

public struct PlacementAlt: Codable, Equatable, Sendable {
    public var contig: String
    public var start: Int
    public var end: Int
    public var strand: String
}

/// `gmap.map_read` result: `{"status","contig","start","end","strand","mapq","nm","q_start","q_end","qlen",
/// "identity","n_equal","alts","at_site","site_dist"}` (unmapped: only status, qlen, n_equal).
public struct Placement: Codable, Equatable, Sendable {
    public var status: String            // unique | multi | partial | unmapped
    public var contig: String?
    public var start: Int?
    public var end: Int?
    public var strand: String?
    public var mapq: Int?
    public var nm: Int?
    public var qStart: Int?
    public var qEnd: Int?
    public var qlen: Int
    public var identity: Double?
    public var nEqual: Int
    public var alts: [PlacementAlt]?
    public var atSite: Bool?
    public var siteDist: Int?

    enum CodingKeys: String, CodingKey {
        case status, contig, start, end, strand, mapq, nm
        case qStart = "q_start", qEnd = "q_end", qlen, identity
        case nEqual = "n_equal", alts, atSite = "at_site", siteDist = "site_dist"
    }

    public func encode(to encoder: Encoder) throws {
        var c = encoder.container(keyedBy: CodingKeys.self)
        try c.encode(status, forKey: .status)
        if status != "unmapped" {
            try c.encode(contig, forKey: .contig); try c.encode(start, forKey: .start); try c.encode(end, forKey: .end)
            try c.encode(strand, forKey: .strand); try c.encode(mapq, forKey: .mapq); try c.encode(nm, forKey: .nm)
            try c.encode(qStart, forKey: .qStart); try c.encode(qEnd, forKey: .qEnd)
        }
        try c.encode(qlen, forKey: .qlen)
        if status != "unmapped" { try c.encode(identity, forKey: .identity) }
        try c.encode(nEqual, forKey: .nEqual)
        if status != "unmapped" {
            try c.encode(alts, forKey: .alts); try c.encode(atSite, forKey: .atSite)
            try c.encode(siteDist, forKey: .siteDist)     // explicit null when no site on that contig
        }
    }
}

/// One alignment line of minimap2 PAF (the fields gmap.py reads from a mappy Alignment).
public struct MapHit: Equatable, Sendable {
    public var ctg: String
    public var rSt: Int, rEn: Int
    public var qSt: Int, qEn: Int
    public var plus: Bool
    public var mapq: Int
    public var nm: Int
    public var mlen: Int, blen: Int
    public var isPrimary: Bool
}

/// Input of `GenomeMapper.clusters`: one discordant-pair / clip-mate row.
public struct ClusterInput: Sendable {
    public var map: Placement?
    public var side: String
    public var sample: String?
    public init(map: Placement?, side: String, sample: String?) { self.map = map; self.side = side; self.sample = sample }
}

public struct PlacementCluster: Codable, Equatable, Sendable {
    public var contig: String
    public var start: Int
    public var end: Int
    public var n: Int
    public var strands: [String: Int]
    public var sides: [String: Int]
    public var samples: Int
}

public struct MapperPreflight: Sendable {
    public var indexBytes: Int64
    public var physicalBytes: Int64
    public var availableBytes: Int64      // free + inactive + purgeable + speculative pages
    public var needBytes: Int64           // index + 10% headroom
    public var ok: Bool
    public var message: String
}

public final class GenomeMapper: @unchecked Sendable {
    public static let uniqueMapq = 20
    public static let altFrac = 0.95
    public static let minQcov = 0.5
    public static let siteBP = 1000
    public static let clusterBP = 2000

    public let config: RefConfig
    public var threads: Int

    public init(config: RefConfig = .default, threads: Int = max(2, min(8, ProcessInfo.processInfo.activeProcessorCount))) {
        self.config = config; self.threads = threads
    }

    public var indexAvailable: Bool { FileManager.default.fileExists(atPath: config.mmi) && config.minimap2 != nil }

    // MARK: preflight

    public func preflight() -> MapperPreflight {
        let size = ((try? FileManager.default.attributesOfItem(atPath: config.mmi))?[.size] as? NSNumber)?.int64Value ?? 0
        let phys = Int64(ProcessInfo.processInfo.physicalMemory)
        var avail: Int64 = 0
        var stats = vm_statistics64_data_t()
        var count = mach_msg_type_number_t(MemoryLayout<vm_statistics64_data_t>.size / MemoryLayout<integer_t>.size)
        let rc = withUnsafeMutablePointer(to: &stats) {
            $0.withMemoryRebound(to: integer_t.self, capacity: Int(count)) { host_statistics64(mach_host_self(), HOST_VM_INFO64, $0, &count) }
        }
        if rc == KERN_SUCCESS {
            let page = Int64(vm_kernel_page_size)
            avail = Int64(stats.free_count + stats.inactive_count + stats.purgeable_count + stats.speculative_count) * page
        }
        let need = size + size / 10
        let gb = { (b: Int64) in String(format: "%.1f GB", Double(b) / 1e9) }
        var ok = true; var msg: String
        if size == 0 { ok = false; msg = "minimap2 index missing: \(config.mmi)" }
        else if config.minimap2 == nil { ok = false; msg = "minimap2 not found" }
        else if phys < need { ok = false; msg = "index \(gb(size)) does not fit in \(gb(phys)) physical memory" }
        else if avail < need { ok = false; msg = "index \(gb(size)) needs ~\(gb(need)) but only \(gb(avail)) is free/reclaimable (of \(gb(phys))) — close other apps or expect swapping" }
        else { msg = "index \(gb(size)), \(gb(avail)) free/reclaimable of \(gb(phys))" }
        return MapperPreflight(indexBytes: size, physicalBytes: phys, availableBytes: avail, needBytes: need, ok: ok, message: msg)
    }

    // MARK: classification (gmap.map_read on already-fetched hits)

    /// Port of the post-`aligner.map` part of `gmap.map_read`. `hits` in minimap2 output order.
    public static func classify(hits: [MapHit], qlen: Int, site: MapSite? = nil) -> Placement {
        guard !hits.isEmpty else {
            return Placement(status: "unmapped", qlen: qlen, nEqual: 0)
        }
        let pi = hits.firstIndex(where: { $0.isPrimary }) ?? 0
        let prim = hits[pi]
        let eq = hits.enumerated().filter { $0.offset != pi && Double($0.element.mlen) >= altFrac * Double(prim.mlen) }.map(\.element)
        let qcov = qlen > 0 ? Double(prim.qEn - prim.qSt) / Double(qlen) : 0
        let st = qcov < minQcov ? "partial" : (prim.mapq >= uniqueMapq && eq.isEmpty ? "unique" : "multi")
        var p = Placement(status: st, contig: prim.ctg, start: prim.rSt, end: prim.rEn, strand: prim.plus ? "+" : "-",
                          mapq: prim.mapq, nm: prim.nm, qStart: prim.qSt, qEnd: prim.qEn, qlen: qlen,
                          identity: prim.blen > 0 ? round4(Double(prim.mlen) / Double(prim.blen)) : nil,
                          nEqual: 1 + eq.count,
                          alts: eq.prefix(5).map { PlacementAlt(contig: $0.ctg, start: $0.rSt, end: $0.rEn, strand: $0.plus ? "+" : "-") })
        p.atSite = false; p.siteDist = nil
        if let site, site.contig == prim.ctg, let sp = site.pos {
            let dist = (prim.rSt <= sp && sp < prim.rEn) ? 0 : min(abs(prim.rSt - sp), abs(prim.rEn - sp))
            p.siteDist = dist; p.atSite = dist <= siteBP
        }
        return p
    }

    /// Python `round(x, 4)` (correctly rounded decimal).
    static func round4(_ x: Double) -> Double { Double(String(format: "%.4f", x)) ?? x }

    // MARK: batch mapping

    /// Places many reads (hs1-site-forward, upper-case) with ONE minimap2 process on the prebuilt .mmi.
    /// Result i is nil for an empty sequence (like `map_read` returning None), else the placement.
    /// Memory in this process: the temp FASTA is on disk, PAF is consumed line by line; only the results are kept.
    public func map(_ reads: [(seq: String, site: MapSite?)], progress: ((Int, Int) -> Void)? = nil) throws -> [Placement?] {
        guard let mm = config.minimap2 else { throw PTError("minimap2 not found") }
        guard FileManager.default.fileExists(atPath: config.mmi) else { throw PTError("minimap2 index missing: \(config.mmi)") }
        var out = [Placement?](repeating: nil, count: reads.count)
        let todo = reads.indices.filter { !reads[$0].seq.isEmpty }
        if todo.isEmpty { return out }

        let tmp = FileManager.default.temporaryDirectory.appendingPathComponent("ptgenome-\(UUID().uuidString).fa")
        FileManager.default.createFile(atPath: tmp.path, contents: nil)
        defer { try? FileManager.default.removeItem(at: tmp) }
        do {
            let fh = try FileHandle(forWritingTo: tmp)
            defer { try? fh.close() }
            var buf = Data(); buf.reserveCapacity(1 << 20)
            for i in todo {
                buf.append(contentsOf: Array(">r\(i)\n".utf8)); buf.append(contentsOf: Array(reads[i].seq.utf8)); buf.append(10)
                if buf.count >= 1 << 20 { fh.write(buf); buf.removeAll(keepingCapacity: true) }
            }
            fh.write(buf)
        }

        // -x sr + -N 20 = Aligner(preset="sr", best_n=20); -c = mappy always aligns (CIGAR flag);
        // --no-hash-name = mappy passes qname=NULL: no read-name hash in tie-breaking (parity with mappy);
        // --secondary=yes = mappy returns secondaries (the CLI sr preset only suppresses *printing* them).
        let args = ["-x", "sr", "-N", "20", "-c", "--secondary=yes", "--no-hash-name", "-t", String(threads), config.mmi, tmp.path]
        var curId = -1
        var curHits: [MapHit] = []
        var done = 0
        func flush() {
            guard curId >= 0 else { return }
            out[curId] = GenomeMapper.classify(hits: curHits, qlen: reads[curId].seq.utf8.count, site: reads[curId].site)
            curHits.removeAll(keepingCapacity: true); done += 1
            if done % 500 == 0 { progress?(done, todo.count) }
        }
        var splitter = Subprocess.LineSplitter()
        func onLine(_ l: Substring) {
            let f = l.split(separator: "\t", omittingEmptySubsequences: false)
            guard f.count >= 12, f[0].hasPrefix("r"), let id = Int(f[0].dropFirst()),
                  let qs = Int(f[2]), let qe = Int(f[3]), let ts = Int(f[7]), let te = Int(f[8]),
                  let ml = Int(f[9]), let bl = Int(f[10]), let mq = Int(f[11]) else { return }
            if id != curId { flush(); curId = id }
            var nm = 0, primary = true
            for t in f[12...] {
                if t.hasPrefix("NM:i:") { nm = Int(t.dropFirst(5)) ?? 0 }
                else if t.hasPrefix("tp:A:") { primary = t.dropFirst(5) != "S" }
            }
            curHits.append(MapHit(ctg: String(f[5]), rSt: ts, rEn: te, qSt: qs, qEn: qe, plus: f[4] == "+",
                                  mapq: mq, nm: nm, mlen: ml, blen: bl, isPrimary: primary))
        }
        try Subprocess.stream(mm, args) { splitter.feed($0, onLine) }
        splitter.finish(onLine)
        flush()
        // reads that produced no PAF line
        for i in todo where out[i] == nil {
            out[i] = Placement(status: "unmapped", qlen: reads[i].seq.utf8.count, nEqual: 0)
        }
        progress?(todo.count, todo.count)
        return out
    }

    // MARK: clusters

    /// `gmap.clusters`: unique placements AWAY from the site, clustered by position (<= 2 kb apart), largest first.
    public static func clusters(_ rows: [ClusterInput]) -> [PlacementCluster] {
        struct Pt { var m: Placement; var r: ClusterInput; var i: Int }
        var pts: [Pt] = []
        for (i, r) in rows.enumerated() {
            if let m = r.map, m.status == "unique", m.atSite != true { pts.append(Pt(m: m, r: r, i: i)) }
        }
        pts.sort { a, b in
            if a.m.contig! != b.m.contig! { return a.m.contig! < b.m.contig! }   // Python: str order (code points)
            if a.m.start! != b.m.start! { return a.m.start! < b.m.start! }
            return a.i < b.i
        }
        struct C { var contig: String; var start: Int; var end: Int; var n = 0; var strands: [String: Int] = [:]
                   var sides: [String: Int] = [:]; var samples: Set<String?> = [] }
        var cs: [C] = []
        for p in pts {
            let m = p.m
            if var c = cs.last, c.contig == m.contig!, m.start! - c.end <= clusterBP {
                c.end = max(c.end, m.end!); cs[cs.count - 1] = c
            } else {
                cs.append(C(contig: m.contig!, start: m.start!, end: m.end!))
            }
            cs[cs.count - 1].n += 1
            cs[cs.count - 1].strands[m.strand!, default: 0] += 1
            cs[cs.count - 1].sides[p.r.side, default: 0] += 1
            cs[cs.count - 1].samples.insert(p.r.sample)
        }
        let order = cs.indices.sorted { cs[$0].n != cs[$1].n ? cs[$0].n > cs[$1].n : $0 < $1 }
        return order.map { let c = cs[$0]; return PlacementCluster(contig: c.contig, start: c.start, end: c.end, n: c.n,
                                                                    strands: c.strands, sides: c.sides, samples: c.samples.count) }
    }
}
