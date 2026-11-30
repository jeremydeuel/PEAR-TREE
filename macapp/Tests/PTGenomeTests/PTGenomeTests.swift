import XCTest
import PTBase
@testable import PTGenome

final class TwoBitTests: XCTestCase {
    struct Case: Decodable { var asm: String; var contig: String?; var start: Int?; var end: Int?; var seq: String?; var lens: [String: Int]? }

    func testFetchMatchesPy2bit() throws {
        let cfg = Fix.cfg
        try Fix.need([cfg.hs1TwoBit, cfg.hg19TwoBit])
        let cases = try JSONDecoder().decode([Case].self, from: Fix.expectedData("fetch.json"))
        let rss0 = Fix.rss()
        var tbs: [String: TwoBit] = ["hs1": try TwoBit(path: cfg.hs1TwoBit), "hg19": try TwoBit(path: cfg.hg19TwoBit)]
        var n = 0, bad = 0, bases = 0
        for c in cases {
            if let lens = c.lens {
                for (k, v) in lens { XCTAssertEqual(tbs[c.asm]!.contigLength(k), v, "\(c.asm) \(k)") }
                continue
            }
            let got = tbs[c.asm]!.fetch(c.contig!, c.start!, c.end!)
            n += 1; bases += c.seq!.count
            if got != c.seq! { bad += 1; XCTFail("\(c.asm) \(c.contig!):\(c.start!)-\(c.end!) differs") }
        }
        print("TwoBit: \(n) windows (\(bases) bases), mismatches \(bad); RSS \(Fix.mb(rss0)) -> \(Fix.mb(Fix.rss())) with 1.6 GB of 2bit mapped")
        XCTAssertGreaterThanOrEqual(n, 200)
        XCTAssertEqual(bad, 0)
        // the file must not be resident: only touched pages count
        XCTAssertLessThan(Fix.rss() - rss0, 200 << 20)
        tbs.removeAll()
    }

    func testUnknownContig() throws {
        try Fix.need([Fix.cfg.hs1TwoBit])
        let t = try TwoBit(path: Fix.cfg.hs1TwoBit)
        XCTAssertEqual(t.fetch("chrNope", 0, 10), "")
        XCTAssertNil(t.contigLength("chrNope"))
        XCTAssertEqual(t.fetch("chr1", 10, 10), "")
    }
}

final class LiftTests: XCTestCase {
    struct LiftCase: Decodable { var asm: String; var contig: String; var pos: Int; var res: R? ; struct R: Decodable { var contig: String; var pos: Int; var strand: String } }

    func chains() throws -> [String: ChainLift] {
        try Fix.need([Fix.cfg.chainGRCh38, Fix.cfg.chainGRCh37])
        let r0 = Fix.rss()
        let t0 = Date()
        let a = try ChainLift(config: Fix.cfg, assembly: .grch38)
        let b = try ChainLift(config: Fix.cfg, assembly: .grch37)
        print("ChainLift: parsed hg38ToHs1 (\(a.chainCount) chains, \(a.blockCount) blocks) + hg19ToHs1 (\(b.chainCount), \(b.blockCount)) in \(String(format: "%.2f", Date().timeIntervalSince(t0))) s; RSS +\(Fix.mb(Fix.rss() - r0))")
        return ["GRCh38": a, "GRCh37": b]
    }

    func testLiftMatchesPyliftover() throws {
        let ch = try chains()
        let cases = try JSONDecoder().decode([LiftCase].self, from: Fix.expectedData("lift.json"))
        var n = 0, bad = 0, minus = 0, none = 0
        for c in cases {
            let got = ch[c.asm]!.lift(c.contig, c.pos)
            n += 1
            if let r = c.res {
                if r.strand == "-" { minus += 1 }
                if got != LiftedPoint(contig: r.contig, pos: r.pos, strand: r.strand) { bad += 1; XCTFail("\(c.asm) \(c.contig):\(c.pos) expected \(r) got \(String(describing: got))") }
            } else {
                none += 1
                if got != nil { bad += 1; XCTFail("\(c.asm) \(c.contig):\(c.pos) expected nil got \(String(describing: got))") }
            }
        }
        print("Lift: \(n) positions (\(minus) minus-strand, \(none) unliftable), mismatches \(bad)")
        XCTAssertGreaterThanOrEqual(n, 2000)
        XCTAssertEqual(bad, 0)
    }

    struct LocusCase: Decodable {
        var asm: String
        var d: D; struct D: Decodable { var contig: String; var start: Int; var end: Int; var gap: Int?; var token_on: String? }
        var lift: LocusLift
        var interval: LocusLift
        enum CodingKeys: String, CodingKey { case asm, d, lift, interval }
    }
    struct SiteCase: Decodable { var asm: String; var d: LocusCase.D; var site: Int? }

    func testLiftLocusAndIntervalMatchPython() throws {
        let ch = try chains()
        let cases = try JSONDecoder().decode([LocusCase].self, from: Fix.expectedData("liftlocus.json"))
        var bad = 0, okN = 0, minus = 0, notes = 0, ivBad = 0
        for c in cases {
            let ci = ch[c.asm]!
            let got = ci.liftLocus(LiftInput(contig: c.d.contig, start: c.d.start, end: c.d.end, gap: c.d.gap, tokenOn: c.d.token_on))
            if got.ok { okN += 1 }; if got.strand == "-" { minus += 1 }; if !got.note.isEmpty { notes += 1 }
            if got != c.lift.withSite(got.site) { bad += 1; XCTFail("liftLocus \(c.asm) \(c.d) expected \(c.lift) got \(got)") }
            let iv = ci.liftInterval(c.d.contig, start: c.d.token_on == "start" ? nil : c.d.start, end: c.d.token_on == "end" ? nil : c.d.end)
            if iv != c.interval { ivBad += 1; XCTFail("liftInterval \(c.asm) \(c.d) expected \(c.interval) got \(iv)") }
        }
        print("liftLocus: \(cases.count) synthetic loci (\(okN) ok, \(minus) minus strand, \(notes) with notes) mismatches \(bad); liftInterval mismatches \(ivBad)")
        XCTAssertEqual(bad, 0); XCTAssertEqual(ivBad, 0)
    }

    func testLiftLocusMatchesGold() throws {
        let ch = try chains()
        var n = 0
        for p in try Fix.goldPatients() {
            for l in try Fix.goldLoci(p) {
                let a: Assembly = p == "PD42191" ? .grch37 : .grch38
                let got = ch[a.rawValue]!.liftLocus(LiftInput(contig: l.discovery.contig, start: l.discovery.start, end: l.discovery.end,
                                                              gap: l.discovery.gap, tokenOn: l.discovery.token_on))
                XCTAssertEqual(got, l.lift.withSite(got.site), "\(p) \(l.id)")
                // JSON shape: the six keys, nulls explicit
                let j = try JSONSerialization.jsonObject(with: JSONEncoder().encode(got)) as! [String: Any]
                XCTAssertEqual(Set(j.keys), ["ok", "contig", "start", "end", "strand", "note"])
                n += 1
            }
        }
        print("liftLocus vs gold: \(n) loci")
        XCTAssertGreaterThan(n, 0)
    }
}

extension LocusLift { func withSite(_ s: Int?) -> LocusLift { var c = self; c.site = s; return c } }

final class AnnotationTests: XCTestCase {
    func testRmskAndTranscriptsMatchGold() throws {
        try Fix.need([Fix.cfg.rmskBed + ".tbi", Fix.cfg.transcriptsBed + ".tbi"])
        guard Fix.cfg.tabix != nil else { throw XCTSkip("no tabix") }
        let ann = try Annotations(config: Fix.cfg)
        var n400 = 0, n40k = 0, nTx = 0, recs = 0, txRecs = 0, bad = 0
        var allRegions: [GenomeRegion] = [], expRm: [[RmskRecord]] = [], expTx: [[TranscriptRecord]?] = []
        for p in try Fix.goldPatients() {
            for l in try Fix.goldLoci(p) {
                if let v = l.view400 {
                    let got = try ann.rmsk(v.contig, v.start, v.end)
                    if got != v.rmsk { bad += 1; XCTFail("\(l.id) view400.rmsk differs") }
                    n400 += 1; recs += got.count
                    allRegions.append(GenomeRegion(v.contig, v.start, v.end)); expRm.append(v.rmsk); expTx.append(nil)
                }
                if let v = l.view40k {
                    let got = try ann.rmsk(v.contig, v.start, v.end)
                    if got != v.rmsk { bad += 1; XCTFail("\(l.id) view40k.rmsk differs (\(got.count) vs \(v.rmsk.count))") }
                    n40k += 1; recs += got.count
                    let tx = try ann.transcripts(v.contig, v.start, v.end)
                    if tx != (v.transcripts ?? []) { bad += 1; XCTFail("\(l.id) view40k.transcripts differ") }
                    nTx += 1; txRecs += tx.count
                    allRegions.append(GenomeRegion(v.contig, v.start, v.end)); expRm.append(v.rmsk); expTx.append(v.transcripts ?? [])
                }
            }
        }
        // batched: the same windows (overlapping, repeated, unknown contigs mixed in) in one call
        allRegions.append(GenomeRegion("chrNope", 0, 100)); expRm.append([]); expTx.append([])
        allRegions.append(GenomeRegion("chr1", 50, 50)); expRm.append([]); expTx.append([])
        let t0 = Date()
        let bRm = try ann.rmsk(regions: allRegions), bTx = try ann.transcripts(regions: allRegions)
        let dt = Date().timeIntervalSince(t0)
        var bbad = 0
        for i in allRegions.indices { if bRm[i] != expRm[i] { bbad += 1 }; if let e = expTx[i], bTx[i] != e { bbad += 1 } }
        print("Annotations: \(n400) view400.rmsk + \(n40k) view40k.rmsk + \(nTx) view40k.transcripts (\(recs) rmsk records, \(txRecs) transcripts) mismatches \(bad); batched \(allRegions.count) regions in one call each (rmsk+tx) \(String(format: "%.2f", dt)) s, mismatches \(bbad)")
        XCTAssertEqual(bad, 0); XCTAssertEqual(bbad, 0)
        XCTAssertGreaterThan(n40k, 0)
        // chunking path
        ann.chunk = 7
        let again = try ann.rmsk(regions: allRegions)
        XCTAssertEqual(again, bRm)
    }

    func testTranscriptJSONKeepsNullCds() throws {
        let t = TranscriptRecord(id: "NR_1", gene: "G", strand: "+", start: 1, end: 5, exons: [[1, 5]], cds: nil, biotype: "ncRNA")
        let j = try JSONSerialization.jsonObject(with: JSONEncoder().encode(t)) as! [String: Any]
        XCTAssertTrue(j["cds"] is NSNull)
    }
}

final class MapperUnitTests: XCTestCase {
    func hit(_ c: String, _ s: Int, _ e: Int, mapq: Int = 60, mlen: Int = 140, primary: Bool = true) -> MapHit {
        MapHit(ctg: c, rSt: s, rEn: e, qSt: 0, qEn: 150, plus: true, mapq: mapq, nm: 1, mlen: mlen, blen: 150, isPrimary: primary)
    }
    func testClassify() {
        XCTAssertEqual(GenomeMapper.classify(hits: [], qlen: 100).status, "unmapped")
        let u = GenomeMapper.classify(hits: [hit("chr1", 1000, 1150)], qlen: 150, site: MapSite(contig: "chr1", pos: 2000))
        XCTAssertEqual(u.status, "unique"); XCTAssertEqual(u.siteDist, 850); XCTAssertEqual(u.atSite, true); XCTAssertEqual(u.identity, 0.9333)
        let m = GenomeMapper.classify(hits: [hit("chr1", 1000, 1150), hit("chr2", 5, 155, mapq: 0, mlen: 139, primary: false)], qlen: 150)
        XCTAssertEqual(m.status, "multi"); XCTAssertEqual(m.nEqual, 2); XCTAssertEqual(m.alts?.count, 1)
        let low = GenomeMapper.classify(hits: [hit("chr1", 1000, 1150, mapq: 5)], qlen: 150)
        XCTAssertEqual(low.status, "multi")
        var part = hit("chr1", 1000, 1050); part.qEn = 50
        XCTAssertEqual(GenomeMapper.classify(hits: [part], qlen: 150).status, "partial")
        let inside = GenomeMapper.classify(hits: [hit("chr1", 1000, 1150)], qlen: 150, site: MapSite(contig: "chr1", pos: 1100))
        XCTAssertEqual(inside.siteDist, 0)
        let none = GenomeMapper.classify(hits: [hit("chr1", 1000, 1150)], qlen: 150, site: MapSite(contig: "chr2", pos: 1100))
        XCTAssertEqual(none.atSite, false); XCTAssertNil(none.siteDist)
    }

    func testClustersMatchGold() throws {
        var n = 0, nc = 0
        for p in try Fix.goldPatients() {
            for l in try Fix.goldLoci(p) {
                let d = GenomeMapper.clusters(l.discordant_pairs.map { ClusterInput(map: $0.mate_map, side: $0.side, sample: $0.sample) })
                let c = GenomeMapper.clusters(l.clip_mates.map { ClusterInput(map: $0.mate_map, side: $0.side, sample: $0.sample) })
                XCTAssertEqual(d, l.genome_map.mate_clusters, "\(p) \(l.id) mate_clusters")
                XCTAssertEqual(c, l.genome_map.clip_mate_clusters, "\(p) \(l.id) clip_mate_clusters")
                n += 1; nc += d.count + c.count
            }
        }
        print("clusters vs gold: \(n) loci, \(nc) clusters")
    }

    func testPreflight() {
        let p = GenomeMapper().preflight()
        print("preflight: \(p.message) ok=\(p.ok)")
        XCTAssertGreaterThan(p.physicalBytes, 0)
    }
}

/// Heavy: loads the 9 GB minimap2 index once. Opt in with PTGENOME_MINIMAP2=1 (never run two at once).
final class MapperMinimap2Tests: XCTestCase {
    func testBatchMatchesMappy() throws {
        guard ProcessInfo.processInfo.environment["PTGENOME_MINIMAP2"] == "1" else { throw XCTSkip("set PTGENOME_MINIMAP2=1 (loads the 9 GB index)") }
        let cfg = Fix.cfg
        try Fix.need([cfg.mmi, cfg.chainGRCh38, cfg.chainGRCh37])
        guard cfg.minimap2 != nil else { throw XCTSkip("no minimap2") }
        let ch: [String: ChainLift] = ["GRCh38": try ChainLift(config: cfg, assembly: .grch38), "GRCh37": try ChainLift(config: cfg, assembly: .grch37)]
        var reads: [(seq: String, site: MapSite?)] = []
        var expect: [Placement?] = []
        var tag: [String] = []
        for p in try Fix.goldPatients() {
            for l in try Fix.goldLoci(p) {
                let a = p == "PD42191" ? "GRCh37" : "GRCh38"
                let lf = ch[a]!.liftLocus(LiftInput(contig: l.discovery.contig, start: l.discovery.start, end: l.discovery.end,
                                                    gap: l.discovery.gap, tokenOn: l.discovery.token_on))
                let site: MapSite? = lf.contig.map { MapSite(contig: $0, pos: lf.site) }
                for r in l.discordant_pairs + l.clip_mates {
                    reads.append((r.anchor_seq, site)); expect.append(r.anchor_map); tag.append("\(p) \(l.id) anchor")
                    reads.append((r.mate_seq, site)); expect.append(r.mate_map); tag.append("\(p) \(l.id) mate")
                }
            }
        }
        let gm = GenomeMapper(config: cfg)
        let pf = gm.preflight(); print("preflight: \(pf.message)")
        let t0 = Date()
        let got = try gm.map(reads)
        let dt = Date().timeIntervalSince(t0)
        var n = 0, exact = 0, statusEq = 0, coordEq = 0, skipped = 0
        var diffs: [String] = []
        for i in reads.indices {
            guard let e = expect[i] else { skipped += 1; continue }
            n += 1
            let g = got[i]!
            if g == e { exact += 1 }
            else {
                if g.status == e.status { statusEq += 1 }
                if g.contig == e.contig && g.start == e.start && g.end == e.end && g.strand == e.strand { coordEq += 1 }
                if diffs.count < 25 { diffs.append("\(tag[i]): expected \(e) got \(g)") }
            }
        }
        print("GenomeMapper: \(reads.count) reads in ONE minimap2 run, wall \(String(format: "%.1f", dt)) s; exact \(exact)/\(n); of the \(n - exact) differing: same status \(statusEq), same primary coords \(coordEq); skipped(no gold map) \(skipped)")
        for d in diffs { print("  DIFF " + d) }
        XCTAssertEqual(exact, n)
    }
}
