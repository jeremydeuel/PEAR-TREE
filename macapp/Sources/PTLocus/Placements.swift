// gmap.py classification + clusters on PTModels.GenomePlacement.
// (Same code as PTGenome.GenomeMapper.classify / .clusters; duplicated because PTGenome's MapHit / Placement
// have no public initialisers, so a PAF parser outside PTGenome cannot feed them.)
import Foundation
import PTModels
import PTGenome

struct PafHit {
    var ctg: String
    var rSt: Int, rEn: Int, qSt: Int, qEn: Int
    var plus: Bool
    var mapq: Int, nm: Int, mlen: Int, blen: Int
    var isPrimary: Bool
}

enum Gmap {
    static let uniqueMapq = GenomeMapper.uniqueMapq
    static let altFrac = GenomeMapper.altFrac
    static let minQcov = GenomeMapper.minQcov
    static let siteBP = GenomeMapper.siteBP
    static let clusterBP = GenomeMapper.clusterBP

    static func round4(_ x: Double) -> Double { Double(String(format: "%.4f", x)) ?? x }

    /// gmap.map_read after `aligner.map` (hits in minimap2 output order).
    static func classify(_ hits: [PafHit], qlen: Int, site: MapSite?) -> GenomePlacement {
        guard !hits.isEmpty else { return GenomePlacement(status: "unmapped", qlen: qlen, nEqual: 0) }
        let pi = hits.firstIndex(where: { $0.isPrimary }) ?? 0
        let prim = hits[pi]
        let eq = hits.enumerated().filter { $0.offset != pi && Double($0.element.mlen) >= altFrac * Double(prim.mlen) }.map(\.element)
        let qcov = qlen > 0 ? Double(prim.qEn - prim.qSt) / Double(qlen) : 0
        let st = qcov < minQcov ? "partial" : (prim.mapq >= uniqueMapq && eq.isEmpty ? "unique" : "multi")
        var p = GenomePlacement(status: st, contig: prim.ctg, start: prim.rSt, end: prim.rEn, strand: prim.plus ? "+" : "-",
                                mapq: prim.mapq, nm: prim.nm, qStart: prim.qSt, qEnd: prim.qEn, qlen: qlen,
                                identity: prim.blen > 0 ? round4(Double(prim.mlen) / Double(prim.blen)) : nil,
                                nEqual: 1 + eq.count,
                                alts: eq.prefix(5).map { GenomePlacement.Alt(contig: $0.ctg, start: $0.rSt, end: $0.rEn,
                                                                             strand: $0.plus ? "+" : "-") })
        p.atSite = false; p.siteDist = nil
        if let site, site.contig == prim.ctg, let sp = site.pos {
            let dist = (prim.rSt <= sp && sp < prim.rEn) ? 0 : min(abs(prim.rSt - sp), abs(prim.rEn - sp))
            p.siteDist = dist; p.atSite = dist <= siteBP
        }
        return p
    }

    /// gmap.clusters(rows, key="mate_map").
    static func clusters(_ rows: [(map: GenomePlacement?, side: String, sample: String?)]) -> [MapCluster] {
        struct Pt { var m: GenomePlacement; var side: String; var sample: String?; var i: Int }
        var pts: [Pt] = []
        for (i, r) in rows.enumerated() {
            if let m = r.map, m.status == "unique", m.atSite != true, m.contig != nil, m.start != nil, m.end != nil {
                pts.append(Pt(m: m, side: r.side, sample: r.sample, i: i))
            }
        }
        pts.sort { a, b in
            if a.m.contig! != b.m.contig! { return a.m.contig! < b.m.contig! }
            if a.m.start! != b.m.start! { return a.m.start! < b.m.start! }
            return a.i < b.i
        }
        struct C { var contig: String; var start: Int; var end: Int; var n = 0; var strands: [String: Int] = [:]
                   var sides: [String: Int] = [:]; var samples: Set<String?> = [] }
        var cs: [C] = []
        for p in pts {
            let m = p.m
            if let c = cs.last, c.contig == m.contig!, m.start! - c.end <= clusterBP {
                cs[cs.count - 1].end = max(c.end, m.end!)
            } else {
                cs.append(C(contig: m.contig!, start: m.start!, end: m.end!))
            }
            cs[cs.count - 1].n += 1
            cs[cs.count - 1].strands[m.strand ?? "", default: 0] += 1
            cs[cs.count - 1].sides[p.side, default: 0] += 1
            cs[cs.count - 1].samples.insert(p.sample)
        }
        let order = cs.indices.sorted { cs[$0].n != cs[$1].n ? cs[$0].n > cs[$1].n : $0 < $1 }
        return order.map { let c = cs[$0]; return MapCluster(contig: c.contig, start: c.start, end: c.end, n: c.n,
                                                            strands: c.strands, sides: c.sides, samples: c.samples.count) }
    }
}
