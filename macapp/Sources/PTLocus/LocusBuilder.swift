// LocusBuilder — port of insertion_review/locus.py (`LocusBuilder.build`), split into phases so a whole run
// shares ONE minimap2 batch and few tabix calls:
//
//   1. `draft(raw)`          per locus, CPU only (lift, 2bit windows, Smith-Waterman, RTE fits). Leaves every
//                            `rmsk` / `transcripts` list empty and no `anchor_map` / `mate_map`.
//   2. `annotationRegions`   the tabix regions a draft needs (recomputed from the draft itself, so nothing
//      `applyAnnotations`    per-locus has to be kept between the phases); batch them across loci.
//   3. `mapQueries`          the reads to place genome-wide (anchor + mate of every shown pair) with their site;
//      `applyPlacements`     join the run-wide minimap2 batch, then fill the maps + `genome_map` clusters.
//
// `build(raw, annotations:, mapper:)` runs all three for one locus (tests / single-locus use).
//
// Orientation, side relabelling on − strand chains and every cap follow locus.py exactly (see its docstring).
import Foundation
import PTBase
import PTModels
import PTAlign
import PTGenome
import PTImport

/// A read to be placed genome-wide by the run-wide minimap2 batch.
public struct MapQuery: Sendable {
    public var seq: String
    public var site: MapSite?
    public init(seq: String, site: MapSite?) { self.seq = seq; self.site = site }
}

public final class LocusBuilder: @unchecked Sendable {
    public static let labels = ["R": "5' junction (upstream flank, reads into insert)",
                                "L": "3' junction (insert, then downstream flank)"]
    public static let maxMates = 200
    public static let junctionBP = 40
    public static let prefilterK = 12
    public static let prefilterMin = 2
    public static let view400 = 400
    public static let view40k = 40_000
    public static let clipWindow = 20_000

    public let patient: String
    public let assembly: String
    public let genome: TwoBit
    public let chain: ChainLift
    public let rte: RteLibrary

    public init(patient: String, assembly: String, genome: TwoBit, chain: ChainLift, rte: RteLibrary) {
        self.patient = patient; self.assembly = assembly; self.genome = genome; self.chain = chain; self.rte = rte
    }

    /// Convenience: opens the hs1 2bit, the chain of `assembly` and the RTE library.
    public convenience init(patient: String, assembly: String, refs: RefConfig, rteLibrary: URL) throws {
        let asm = Assembly(rawValue: assembly) ?? .grch38
        self.init(patient: patient, assembly: assembly, genome: try TwoBit(path: refs.hs1TwoBit),
                  chain: try ChainLift(config: refs, assembly: asm), rte: try RteLibrary(libDir: rteLibrary))
    }

    // MARK: - small helpers

    static func flip(_ s: String) -> String { s == "+" ? "-" : (s == "-" ? "+" : s) }

    /// BAM strand -> strand of the hs1-site-forward clip (locus._site_strand).
    static func siteStrand(_ h: BamHit, minus: Bool) -> String {
        var s = h.strand
        if h.queryIsRcOfClip { s = flip(s) }
        return minus ? flip(s) : s
    }

    static func multi(_ a: Int?, _ x: Int?) -> String {
        guard let x else { return "unique" }
        if let a, x >= a { return "multi (XS==AS)" }
        return "multi (XS<AS)"
    }

    /// locus._fetch: (seq or nil when the contig is unknown, clipped start, clipped end).
    func fetch(_ contig: String, _ start: Int, _ end: Int) -> (String?, Int, Int) {
        guard let L = genome.contigLength(contig) else { return (nil, start, end) }
        let s = max(0, start), e = min(L, end)
        return (genome.fetch(contig, s, e), s, e)
    }

    static func upper(_ s: String) -> String { String(decoding: Align.upper(Array(s.utf8)), as: UTF8.self) }

    /// locus.revcomp (ACGTN only, case kept) — same table as PTBase.Seq.revcomp.
    static func revcomp(_ s: String) -> String { Seq.revcomp(s) }

    static func strand(_ s: Strand) -> String { s.rawValue }

    /// Encodes a PTAlign value and decodes it as the PTModels mirror (identical JSON keys).
    static func convert<T: Decodable, U: Encodable>(_ v: U, to: T.Type) -> T? {
        guard let d = try? JSONEncoder().encode(v) else { return nil }
        return try? JSONDecoder().decode(T.self, from: d)
    }

    static func rteFit(_ b: RteBestFit?) -> RteFit? { b.flatMap { convert($0, to: RteFit.self) } }
    static func rteFit(_ h: RteHit?) -> RteFit? { h.flatMap { convert($0, to: RteFit.self) } }

    static func hitRow(_ h: PTAlign.WindowHit, query: String, side: String, sample: String? = nil,
                       frag: String? = nil) -> PTModels.WindowHit {
        PTModels.WindowHit(query: query, side: side, sample: sample, frag: frag, start: h.start, end: h.end,
                           strand: strand(h.alignment.strand), identity: h.alignment.identity, score: h.alignment.score,
                           qStart: h.alignment.qStart, qEnd: h.alignment.qEnd, qlen: h.alignment.qlen,
                           secondBestScore: h.secondBestScore)
    }

    static func jsonInt(_ v: JSONValue?) -> Int? {
        if case .number(let n)? = v, n.isFinite { return Int(n) }
        return nil
    }
    static func jsonDouble(_ v: JSONValue?) -> Double? { v?.double }
    static func jsonText(_ v: JSONValue?) -> String? {
        switch v {
        case .string(let s)?: return s
        case .number?, .bool?: return v!.text
        default: return nil
        }
    }

    // MARK: - k-mer prefilter (locus._kmer_set / _shares)

    struct KmerSet {
        var set = Set<UInt32>()
        static let mask: UInt32 = (1 << (2 * UInt32(LocusBuilder.prefilterK))) - 1
        static func code(_ b: UInt8) -> UInt32? {
            switch b {
            case 65, 97: return 0
            case 67, 99: return 1
            case 71, 103: return 2
            case 84, 116: return 3
            default: return nil
            }
        }
        /// Every 12-mer of the window and of its reverse complement that has no N.
        init(window: [UInt8]) {
            let k = LocusBuilder.prefilterK
            set.reserveCapacity(window.count * 2)
            var fw: UInt32 = 0, rc: UInt32 = 0, valid = 0
            for b in window {
                guard let c = KmerSet.code(b) else { valid = 0; fw = 0; rc = 0; continue }
                fw = ((fw << 2) | c) & KmerSet.mask
                rc = (rc >> 2) | ((3 - c) << (2 * UInt32(k - 1)))
                valid += 1
                if valid >= k { set.insert(fw); set.insert(rc) }
            }
        }
        /// locus._shares: >= `need` window k-mers among seq[i:i+k], i = 0, 3, 6, ...
        func shares(_ seq: [UInt8], need: Int = LocusBuilder.prefilterMin, step: Int = 3) -> Bool {
            let k = LocusBuilder.prefilterK
            if seq.count < k { return false }
            var n = 0
            var i = 0
            while i <= seq.count - k {
                var code: UInt32 = 0
                var ok = true
                for j in i..<(i + k) {
                    guard let c = KmerSet.code(seq[j]) else { ok = false; break }
                    code = (code << 2) | c
                }
                if ok && set.contains(code) {
                    n += 1
                    if n >= need { return true }
                }
                i += step
            }
            return false
        }
    }

    /// locus._round_robin: at most n items, spread over samples (first-appearance order).
    static func roundRobin<T>(_ items: [T], _ n: Int, sample: (T) -> String) -> [T] {
        if items.count <= n { return items }
        var keys: [String] = []
        var by: [String: [T]] = [:]
        for it in items {
            let s = sample(it)
            if by[s] == nil { keys.append(s) }
            by[s, default: []].append(it)
        }
        var out: [T] = []
        var i = 0
        while out.count < n {
            var progressed = false
            for k in keys {
                let lst = by[k]!
                if i < lst.count && out.count < n { out.append(lst[i]); progressed = true }
            }
            if !progressed { break }
            i += 1
        }
        return out
    }

    // MARK: - phase 1: draft

    /// The LOCUS JSON without rmsk/transcripts and without genome-wide placements (`genome_map` = nil).
    /// Also returns the hs1 site used for the placements (nil when not liftable).
    public func draft(_ d: RawLocus) -> (detail: LocusDetail, site: MapSite?) {
        let lift = chain.liftLocus(LiftInput(contig: d.contig, start: d.start, end: d.end, gap: d.gap, tokenOn: d.tokenOn))
        let minus = lift.strand == "-"
        let smap: [String: String] = minus ? ["L": "R", "R": "L"] : ["L": "L", "R": "R"]
        let inv: [String: String] = minus ? ["R": "L", "L": "R"] : ["L": "L", "R": "R"]
        func fw(_ s: String) -> String { minus ? Self.revcomp(s) : s }

        // genotype
        let j = d.joint ?? [:]
        let ann = d.annotation
        let nCar: JSONValue? = ann.keys.contains("joint_n_carriers") ? ann["joint_n_carriers"] : j["n_carriers"]
        let jb: JSONValue? = ann.keys.contains("joint_best") ? ann["joint_best"] : j["best"]
        let carriers = (j["carriers"]?.array ?? []).compactMap { $0.string ?? Self.jsonText($0) }
        let nCol: Int? = j.keys.contains("n_colonies_data") ? Self.jsonInt(j["n_colonies_data"])
            : ((d.genotypes?.isEmpty ?? true) ? nil : d.genotypes!.count)
        var jointRest = j; jointRest["carriers"] = nil
        let genotype = Genotype(nCarriers: Self.jsonInt(nCar), jointBest: Self.jsonText(jb), carriers: carriers,
                                nColonies: nCol, joint: jointRest.isEmpty ? nil : jointRest, pCarrier: d.genotypes)

        // per hs1 side: clip sequences (dict order: discovery L then R, keyed by hs1 side)
        var clipsSeq: [(side: String, seq: String, src: String, dsSide: String)] = []
        for dsSide in ["L", "R"] {
            let ev = d.evidence[dsSide], rec = d.records[dsSide]
            var seq = "", src: String? = nil
            if let cc = ev?["clip_consensus"]?.string, !cc.isEmpty {
                let ins = String(cc.filter { $0.isLowercase })
                if !ins.isEmpty { seq = ins; src = "evidence" }
            }
            if seq.isEmpty, let rec, !rec.insert.isEmpty { seq = rec.insert; src = "combined" }
            if !seq.isEmpty { clipsSeq.append((smap[dsSide]!, Self.upper(fw(seq)), src!, dsSide)) }
        }
        func clipSeq(_ side: String) -> String? { clipsSeq.first { $0.side == side }?.seq }

        // views
        var view400: View400? = nil, view40k: View40k? = nil
        if let c = lift.contig, let hs = lift.start, let he = lift.end {
            let centre = Int((Double(hs + he) / 2).rounded(.down))
            let half = Self.view400 / 2
            let (seq, vs, ve) = fetch(c, centre - half, centre + half)
            var hl: [Highlight] = []
            if d.kind == "TSD" {
                hl.append(Highlight(start: min(hs, he), end: max(hs, he), type: "TSD", label: "TSD \(abs(he - hs)) bp"))
            } else if d.kind == "DELETION" {
                hl.append(Highlight(start: min(hs, he), end: max(hs, he), type: "DELETION",
                                    label: "target-site deletion \(abs(he - hs)) bp"))
            } else {
                let site = lift.site ?? 0
                hl.append(Highlight(start: site, end: site, type: "BREAKPOINT",
                                    label: d.kind == "BLUNT" ? "blunt" : "one-sided (\(d.oneSidedToken ?? "None"))"))
            }
            var junctions: [Junction] = []
            for side in ["R", "L"] {
                guard let s = clipSeq(side) else { continue }
                if side == "R" {
                    junctions.append(Junction(side: "R", flankEnd: he, insertHead: String(s.prefix(Self.junctionBP))))
                } else {
                    junctions.append(Junction(side: "L", flankStart: hs, insertTail: String(s.suffix(Self.junctionBP))))
                }
            }
            if let seq {
                view400 = View400(contig: c, start: vs, end: ve, seq: seq, highlights: hl, rmsk: [], junctions: junctions)
                let h40 = Self.view40k / 2
                let (_, ws, we) = fetch(c, centre - h40, centre + h40)
                view40k = View40k(contig: c, start: ws, end: we, site: lift.site, rmsk: [], transcripts: [])
            }
        }

        // pairs (discordant / clip mates)
        struct Key: Hashable { var side: String; var sample: String; var frag: String }
        var mates: [Key: ReadRow] = [:]
        for r in d.reads where r.role == "MATE" {
            let k = Key(side: r.side, sample: r.sample, frag: r.frag)
            if mates[k] == nil { mates[k] = r }
        }
        var pairs: [String: [(ReadRow, ReadRow)]] = ["DISC": [], "CLIP": []]
        var seen = Set<String>()
        for r in d.reads where r.role == "DISC" || r.role == "CLIP" {
            let k = Key(side: r.side, sample: r.sample, frag: r.frag)
            guard let m = mates[k] else { continue }
            let sk = "\(r.role)\u{1}\(r.side)\u{1}\(r.sample)\u{1}\(r.frag)"
            if seen.contains(sk) { continue }
            seen.insert(sk)
            pairs[r.role]!.append((r, m))
        }
        let nTotal = ["DISC": pairs["DISC"]!.count, "CLIP": pairs["CLIP"]!.count]
        var budget = ["DISC": min(nTotal["DISC"]!, Self.maxMates / 2), "CLIP": min(nTotal["CLIP"]!, Self.maxMates / 2)]
        var spare = Self.maxMates - budget["DISC"]! - budget["CLIP"]!
        for k in ["DISC", "CLIP"] {
            let extra = min(spare, nTotal[k]! - budget[k]!)
            budget[k]! += extra
            spare -= extra
        }
        for k in ["DISC", "CLIP"] { pairs[k] = Self.roundRobin(pairs[k]!, budget[k]!) { $0.0.sample } }

        // clips: genome hit, window, fits
        var clips: [Clip] = []
        struct Win { var side: String; var seq: [UInt8]; var enc: EncodedRef; var start: Int; var win: ClipWindow; var kmers: KmerSet }
        var windows: [Win] = []
        for side in ["R", "L"] {
            let dsSide = inv[side]!
            if clipSeq(side) == nil && d.farmHits[dsSide] == nil { continue }
            let seq = clipSeq(side) ?? ""
            let src = clipsSeq.first { $0.side == side }?.src
            let ev = d.evidence[dsSide] ?? [:]
            let fh = d.farmHits[dsSide], full = d.fullHits[dsSide]
            var clip = Clip(side: side, discoverySide: dsSide, label: Self.labels[side]!, seq: seq, source: src,
                            nReads: Self.jsonInt(ev["n_reads"]), nFragments: Self.jsonInt(ev["n_fragments"]),
                            nIndependent: Self.jsonInt(ev["n_independent"]), nSamples: Self.jsonInt(ev["n_samples"]),
                            polyaLen: Self.jsonDouble(ev["polya_len_median"]))
            if let fh, let c = fh.contig {
                clip.genomeHit = ClipGenomeHit(contig: c, start: fh.pos, end: fh.end ?? fh.pos,
                                               strand: Self.siteStrand(fh, minus: minus), mapq: fh.mapq,
                                               as: fh.asScore, xs: fh.xsScore, multi: Self.multi(fh.asScore, fh.xsScore),
                                               cigar: fh.cigar, qlen: fh.qlen, source: "insertionsonly.bam")
            }
            if let full, let c = full.contig {
                clip.fullHit = ClipGenomeHit(contig: c, start: full.pos, end: full.end ?? full.pos,
                                             strand: Self.siteStrand(full, minus: minus), mapq: full.mapq,
                                             as: full.asScore, xs: full.xsScore, multi: nil, cigar: full.cigar,
                                             qlen: nil, source: "\(patient).bam")
            }
            if let gh = clip.genomeHit {
                let ctr = Int((Double(gh.start + gh.end) / 2).rounded(.down))
                let half = Self.clipWindow / 2
                let (wseq, ws, we) = fetch(gh.contig, ctr - half, ctr + half)
                if let wseq, !wseq.isEmpty {
                    let siteIn = lift.contig == gh.contig && lift.site != nil && ws <= lift.site! && lift.site! < we
                    let win = ClipWindow(contig: gh.contig, start: ws, end: we, centre: ctr, rmsk: [], transcripts: [],
                                         hits: [], siteInWindow: siteIn)
                    let bytes = Array(wseq.utf8)
                    windows.append(Win(side: side, seq: bytes, enc: EncodedRef(bytes: Align.upper(bytes)), start: ws,
                                       win: win, kmers: KmerSet(window: bytes)))
                }
            }
            if !seq.isEmpty { clip.rte = Self.rteFit(rte.bestFit(seq, top: 5)) }
            clips.append(clip)
        }

        // map both clips into each window
        for wi in windows.indices {
            let w = windows[wi]
            for q in clipsSeq {
                let hits = Align.mapToWindow(PreparedQuery(q.seq), w.enc, offset: w.start)
                for h in hits { windows[wi].win.hits.append(Self.hitRow(h, query: "\(q.side) clip", side: q.side)) }
                if q.side == w.side, !hits.isEmpty, let ci = clips.firstIndex(where: { $0.side == w.side }),
                   let gh = clips[ci].genomeHit {
                    let ov = hits.enumerated().filter { $0.element.start < gh.end && gh.start < $0.element.end }
                    let bestIdx = ov.first?.offset ?? 0
                    let best = hits[bestIdx]
                    var fit = glocalFit(q.seq, w.seq, w.start, best)
                    fit.secondBestScore = bestIdx == 0 ? hits[0].secondBestScore : hits[0].alignment.score
                    fit.overlapsGenomeHit = !ov.isEmpty
                    clips[ci].fit = fit
                }
            }
        }
        for ci in clips.indices { if let w = windows.first(where: { $0.side == clips[ci].side }) { clips[ci].window = w.win } }

        // a clip without a confident RTE fit of its own: does it fit the element the OTHER clip suggests?
        for ci in clips.indices {
            let c = clips[ci]
            let o = clips.indices.first { $0 != ci }.map { clips[$0] }
            guard !c.seq.isEmpty, c.rte?.confident != true, let orte = o?.rte, orte.library != "polyA" else { continue }
            if let hit = rte.fitTo(library: orte.library, name: orte.name, seq: c.seq), var pf = Self.rteFit(hit) {
                pf.partnerSide = o!.side
                pf.partnerStrand = orte.strand
                pf.strandConsistent = pf.strand == orte.strand
                clips[ci].rtePartner = pf
            }
        }

        // mates
        func mateRow(_ pair: (ReadRow, ReadRow)) -> PairRow {
            let (anchor, mate) = pair
            let label = anchor.role == "DISC" ? "mate (discordant)" : "mate (clip)"
            let mseq = Self.upper(fw(mate.seq))
            var row = PairRow(side: smap[anchor.side] ?? anchor.side, discoverySide: anchor.side, sample: anchor.sample,
                              frag: anchor.frag, anchorSeq: Self.upper(fw(anchor.seq)), anchorR12: anchor.r12,
                              mateSeq: mseq)
            let mb = Array(mseq.utf8)
            var pq: PreparedQuery? = nil
            for wi in windows.indices {
                guard windows[wi].kmers.shares(mb) else { continue }
                if pq == nil { pq = PreparedQuery(bytes: mb) }
                if let h = Align.mapToWindow(pq!, windows[wi].enc, offset: windows[wi].start, maxHits: 1).first {
                    row.windowHits.append(MateWindowHit(clipSide: windows[wi].side, start: h.start, end: h.end,
                                                        strand: Self.strand(h.alignment.strand),
                                                        identity: h.alignment.identity, score: h.alignment.score,
                                                        qStart: h.alignment.qStart, qEnd: h.alignment.qEnd,
                                                        qlen: h.alignment.qlen))
                    windows[wi].win.hits.append(Self.hitRow(h, query: label, side: row.side, sample: row.sample,
                                                            frag: row.frag))
                }
            }
            row.mateRte = Self.rteFit(rte.bestFit(mseq, top: 1, fast: true)).map { MateRte($0) }
            return row
        }
        let disc = pairs["DISC"]!.map(mateRow)
        let clipMates = pairs["CLIP"]!.map(mateRow)
        for ci in clips.indices { if let w = windows.first(where: { $0.side == clips[ci].side }) { clips[ci].window = w.win } }

        var rs: [String: Int] = [:]
        for r in d.reads { rs["\(smap[r.side] ?? r.side):\(r.role)", default: 0] += 1 }

        let detail = LocusDetail(
            id: d.id, patient: patient,
            discovery: Discovery(assembly: assembly, contig: d.contig, start: d.start, end: d.end, gap: d.gap,
                                 kind: d.kind, oneSidedToken: d.oneSidedToken, tokenOn: d.tokenOn),
            lift: Lift(ok: lift.ok, contig: lift.contig, start: lift.start, end: lift.end, strand: lift.strand,
                       note: lift.note),
            annotation: d.annotation, annotated: d.annotated, genotype: genotype, view400: view400, view40k: view40k,
            clips: clips, discordantPairs: disc, clipMates: clipMates, genomeMap: nil,
            matesTotal: MatesTotal(discordantPairs: nTotal["DISC"]!, clipMates: nTotal["CLIP"]!, shownCap: Self.maxMates),
            readsSummary: rs)
        let site = lift.contig.map { MapSite(contig: $0, pos: lift.site) }
        return (detail, site)
    }

    /// locus._glocal_fit: the whole clip end-to-end against the hit region (+/- qlen+20) on the hit's strand.
    func glocalFit(_ q: String, _ wseq: [UInt8], _ ws: Int, _ h: PTAlign.WindowHit) -> ClipFit {
        let a = h.alignment
        var fit = ClipFit(q: a.qAln, m: a.match, r: a.rAln, rStart: h.start, rEnd: h.end, strand: Self.strand(a.strand),
                          identity: a.identity, score: a.score, secondBestScore: h.secondBestScore, cigar: a.cigar,
                          qStart: a.qStart, qEnd: a.qEnd, qlen: a.qlen)
        let pad = q.utf8.count + 20
        let a0 = max(0, h.start - ws - pad), a1 = min(wseq.count, h.end - ws + pad)
        guard a0 < a1, let g = Align.swAlign(Array(q.utf8), Array(wseq[a0..<a1]), mode: .glocal, strand: a.strand) else {
            return fit
        }
        fit.local = LocalFit(identity: fit.identity, qStart: fit.qStart, qEnd: fit.qEnd, rStart: fit.rStart,
                             rEnd: fit.rEnd, cigar: fit.cigar)
        fit.q = g.qAln; fit.m = g.match; fit.r = g.rAln
        fit.rStart = ws + a0 + g.rStart; fit.rEnd = ws + a0 + g.rEnd
        fit.identity = g.identity; fit.cigar = g.cigar; fit.qStart = g.qStart; fit.qEnd = g.qEnd; fit.qlen = g.qlen
        fit.glocalScore = g.score; fit.mismatches = g.mismatches; fit.gaps = g.gaps; fit.mode = "glocal"
        return fit
    }

    // MARK: - phase 2: rmsk / transcripts

    /// Regions a draft needs annotated: view400 (rmsk), view40k (rmsk + transcripts), each clip window
    /// (rmsk + transcripts). `withTranscripts[i]` says whether region i also needs transcripts.
    public static func annotationRegions(_ d: LocusDetail) -> [(region: GenomeRegion, transcripts: Bool)] {
        var out: [(GenomeRegion, Bool)] = []
        if let v = d.view400 { out.append((GenomeRegion(v.contig, v.start, v.end), false)) }
        if let v = d.view40k { out.append((GenomeRegion(v.contig, v.start, v.end), true)) }
        for c in d.clips { if let w = c.window { out.append((GenomeRegion(w.contig, w.start, w.end), true)) } }
        return out
    }

    static func rmskHit(_ r: RmskRecord) -> RmskHit {
        RmskHit(start: r.start, end: r.end, strand: r.strand, name: r.name, class: r.cls, family: r.family, div: r.div,
                repStart: r.repStart, repEnd: r.repEnd, repLeft: r.repLeft, id: r.id)
    }
    static func transcript(_ t: TranscriptRecord) -> Transcript {
        Transcript(id: t.id, gene: t.gene, strand: t.strand, start: t.start, end: t.end, exons: t.exons, cds: t.cds,
                   biotype: t.biotype)
    }

    /// Fills the lists in `annotationRegions` order (`transcripts[i]` ignored where not needed).
    public static func applyAnnotations(_ d: inout LocusDetail, rmsk: [[RmskRecord]], transcripts: [[TranscriptRecord]]) {
        var i = 0
        if d.view400 != nil { d.view400!.rmsk = rmsk[i].map(rmskHit); i += 1 }
        if d.view40k != nil {
            d.view40k!.rmsk = rmsk[i].map(rmskHit); d.view40k!.transcripts = transcripts[i].map(transcript); i += 1
        }
        for ci in d.clips.indices where d.clips[ci].window != nil {
            d.clips[ci].window!.rmsk = rmsk[i].map(rmskHit)
            d.clips[ci].window!.transcripts = transcripts[i].map(transcript)
            i += 1
        }
    }

    /// One tabix batch for many drafts' regions; returns the per-region results in input order.
    public static func queryAnnotations(_ regions: [(region: GenomeRegion, transcripts: Bool)], annotations: Annotations)
        throws -> (rmsk: [[RmskRecord]], transcripts: [[TranscriptRecord]]) {
        let rm = try annotations.rmsk(regions: regions.map(\.region))
        let txIdx = regions.indices.filter { regions[$0].transcripts }
        let txRes = try annotations.transcripts(regions: txIdx.map { regions[$0].region })
        var tx = [[TranscriptRecord]](repeating: [], count: regions.count)
        for (k, i) in txIdx.enumerated() { tx[i] = txRes[k] }
        return (rm, tx)
    }

    // MARK: - phase 3: genome-wide placements

    /// The reads to place, in the order `applyPlacements` consumes them: per discordant pair then per clip
    /// mate, anchor then mate (gmap.map_read(row["anchor_seq"]), map_read(mseq)).
    public static func mapQueries(_ d: LocusDetail, site: MapSite?) -> [MapQuery] {
        var out: [MapQuery] = []
        for r in d.discordantPairs + d.clipMates {
            out.append(MapQuery(seq: r.anchorSeq, site: site)); out.append(MapQuery(seq: r.mateSeq, site: site))
        }
        return out
    }

    /// The hs1 site a stored draft was mapped against: (lift contig, lift site). The site is the lifted
    /// `start` (`end` for a token on `start`); `view40k.site` carries it whenever the view exists.
    public static func site(of d: LocusDetail) -> MapSite? {
        guard let c = d.lift.contig else { return nil }
        if let v = d.view40k { return MapSite(contig: c, pos: v.site) }
        // no view (contig absent from the 2bit): recompute like lift_locus
        let pos: Int?
        if d.discovery.tokenOn == "start" { pos = d.lift.strand == "-" ? d.lift.start : d.lift.end }
        else { pos = d.lift.strand == "-" ? d.lift.end : d.lift.start }
        return MapSite(contig: c, pos: pos)
    }

    /// Fills anchor_map / mate_map (in `mapQueries` order) and `genome_map`. `placements` nil = genome
    /// mapping off: `genome_map` gets `state` (e.g. "missing") and no clusters, rows no maps (as locus.py).
    public static func applyPlacements(_ d: inout LocusDetail, placements: [GenomePlacement?]?, state: String,
                                       error: String? = nil) {
        if let placements {
            var i = 0
            for k in d.discordantPairs.indices {
                d.discordantPairs[k].anchorMap = placements[i]; d.discordantPairs[k].mateMap = placements[i + 1]; i += 2
            }
            for k in d.clipMates.indices {
                d.clipMates[k].anchorMap = placements[i]; d.clipMates[k].mateMap = placements[i + 1]; i += 2
            }
            func clusters(_ rows: [PairRow], _ maps: ArraySlice<GenomePlacement?>) -> [MapCluster] {
                Gmap.clusters(zip(rows, maps).map { ($1, $0.side, $0.sample) })
            }
            let nd = d.discordantPairs.count
            let mateMaps = stride(from: 1, to: 2 * (nd + d.clipMates.count), by: 2).map { placements[$0] }
            d.genomeMap = GenomeMapInfo(state: state, error: error, uniqueMapq: GenomeMapper.uniqueMapq,
                                        siteBp: GenomeMapper.siteBP,
                                        mateClusters: clusters(d.discordantPairs, mateMaps[0..<nd]),
                                        clipMateClusters: clusters(d.clipMates, mateMaps[nd...]))
        } else {
            d.genomeMap = GenomeMapInfo(state: state, error: error, uniqueMapq: GenomeMapper.uniqueMapq,
                                        siteBp: GenomeMapper.siteBP, mateClusters: [], clipMateClusters: [])
        }
    }

    // MARK: - all phases for one locus

    /// locus.py `build` for one locus: draft + tabix + (optional) minimap2 for its reads only.
    public func build(_ raw: RawLocus, annotations: Annotations?, mapper: GenomeMapper?) throws -> LocusDetail {
        var (d, site) = draft(raw)
        if let annotations {
            let regs = Self.annotationRegions(d)
            let (rm, tx) = try Self.queryAnnotations(regs, annotations: annotations)
            Self.applyAnnotations(&d, rmsk: rm, transcripts: tx)
        }
        if let mapper {
            let qs = Self.mapQueries(d, site: site)
            let pl = try mapper.map(qs.map { ($0.seq, $0.site) }).map { p in p.flatMap { Self.convert($0, to: GenomePlacement.self) } }
            Self.applyPlacements(&d, placements: pl, state: "ready")
        } else {
            Self.applyPlacements(&d, placements: nil, state: "missing")
        }
        return d
    }
}
