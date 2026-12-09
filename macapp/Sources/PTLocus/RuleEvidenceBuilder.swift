// RuleEvidenceBuilder — fills PTRules.RuleEvidence for one locus (the annotate_v2 `Insertion` state when
// `conclusion()` runs), following the contract on `PTRules.RuleEvidence`.
//
// What comes from where (`source`):
//   pipeline  title, junction sequences (combined.txt.gz, with case), evidence clip_consensus, n_ins/n_wt/n_art,
//             splice rows, the tools/rte record (annotated.csv RTE columns) + library sources, and the clip remaps:
//             annotate_v2.read_sam reads the PRIMARY-only clip BAM (annotated.csv left_map/right_map never hold more
//             than one position on the fixture runs), i.e. exactly insertionsonly.bam's primary hit per side with its
//             MAPQ; the position is taken at the junction-near end (`_clip_map`).
//   app       * Dfam hits: the pipeline keeps only model NAMES (annotated left_dfam), so they are re-derived by
//               Smith-Waterman of `_insert_clips()` against the young Dfam consensuses + the L1 consensuses
//               (`DfamHit.fromSmithWaterman`, approximate bits; best hit per family Alu / L1 / SVA).
//             * rmsk records of every clip map (hs1 RepeatMasker via tabix, `RmskSelect.pipelineWindow` on a superset).
//             * minimap2 placement of a clip on a side WITHOUT a pipeline map (+ hs1 exon lookups for those maps).
//             * remap lift hs1 -> discovery (~/.pyliftover/hs1ToHg19|hs1ToHg38 chains) and discovery-genome windows
//               (hg19.2bit for GRCh37; none for GRCh38: no local hg38.2bit -> the balanced/micro-inversion rules are inert).
//   absent    genotyping-read queries (genotype_reads.fa.gz GT_* reads are not imported), bowtie2 --local maps,
//             gene model (`siteGenes`), exon-junction proof.
import Foundation
import PTBase
import PTModels
import PTAlign
import PTGenome
import PTImport
import PTRules

public final class RuleEvidenceBuilder: @unchecked Sendable {
    public let assembly: String
    let rte: RteLibrary
    let remapChain: ChainLift?
    let discovery: TwoBit?
    /// hs1, used for the balanced-breakpoint windows when there is no discovery 2bit (GRCh38 locally).
    let hs1Genome: TwoBit?
    let sources: [String: RteSource]
    let sourceOrder: [String]
    let flankFasta: URL
    private lazy var flankLib: RteFlankLibrary? = loadFlanks()
    private let flankLock = NSLock()
    /// (entry index, Dfam-style model name, family) of the element models clips are fitted against.
    let models: [(Int, String, String)]

    /// Gates for an app Dfam-style hit.
    public static let dfamMinAligned = 25
    public static let dfamMinIdentity = 0.80
    /// (env PT_DFAM_MIN_BITS overrides, for calibration experiments)
    public static let dfamMinBits = ProcessInfo.processInfo.environment["PT_DFAM_MIN_BITS"].flatMap(Double.init) ?? 40.0

    /// Default hs1 -> discovery chains (the pipeline's `bowtie2_index2_lo` direction).
    public static func remapChainPath(assembly: String) -> String? {
        let home = NSHomeDirectory() + "/.pyliftover/"
        switch assembly {
        case "GRCh37": return home + "hs1ToHg19.over.chain.gz"
        case "GRCh38": return home + "hs1ToHg38.over.chain.gz"
        default: return nil
        }
    }

    public init(refs: RefConfig, assembly: String, rteLibrary: RteLibrary, rteLibraryDir: URL,
                remapChain: String? = nil) throws {
        self.assembly = assembly
        self.rte = rteLibrary
        let fm = FileManager.default
        if let p = remapChain ?? Self.remapChainPath(assembly: assembly), fm.fileExists(atPath: p) {
            self.remapChain = try ChainLift(path: p, assembly: .grch38)     // convert() only: no contig renaming
        } else { self.remapChain = nil }
        if let p = refs.discoveryTwoBit(Assembly(rawValue: assembly) ?? .grch38), assembly != "hs1",
           fm.fileExists(atPath: p) {
            discovery = try TwoBit(path: p)
        } else { discovery = nil }
        hs1Genome = discovery == nil && fm.fileExists(atPath: refs.hs1TwoBit) ? try TwoBit(path: refs.hs1TwoBit) : nil
        // tools/rte library sources (transduction_sources.tsv, keyed by id)
        var src: [String: RteSource] = [:]
        var order: [String] = []
        let ts = rteLibraryDir.appendingPathComponent("transduction_sources.tsv")
        if let text = try? String(contentsOf: ts, encoding: .utf8) {
            var lines = text.split(separator: "\n", omittingEmptySubsequences: false).map(String.init)
            while let l = lines.last, l.isEmpty { lines.removeLast() }
            if let head = lines.first {
                let cols = head.split(separator: "\t", omittingEmptySubsequences: false).map(String.init)
                for l in lines.dropFirst() where !l.isEmpty {
                    let f = l.split(separator: "\t", omittingEmptySubsequences: false).map(String.init)
                    var r: [String: String] = [:]
                    for (k, c) in cols.enumerated() where k < f.count { r[c] = f[k] }
                    if let id = r["id"], src[id] == nil { src[id] = RteSource(id: id, fields: r); order.append(id) }
                }
            }
        }
        sources = src
        sourceOrder = order
        flankFasta = rteLibraryDir.appendingPathComponent("flanks_3p.fa.gz")
        var ms: [(Int, String, String)] = []
        for (i, e) in rteLibrary.entries.enumerated() {
            if e.library == "dfam_young" {
                let fam = e.name.hasPrefix("Alu") ? "Alu" : (e.name.hasPrefix("SVA") ? "SVA" : (e.name.hasPrefix("L1") ? "L1" : "other"))
                ms.append((i, e.name, fam))
            } else if e.library == "consensus" && e.name.hasPrefix("L1") {
                ms.append((i, e.name, "L1"))      // full-length L1: region-named below (_5end / _orf2 / _3end)
            }
        }
        models = ms
    }

    // MARK: - pipeline part (+ app Dfam fits; CPU only)

    static func strip(_ s: String, _ c: Character) -> String {
        var t = Substring(s)
        while t.first == c { t = t.dropFirst() }
        while t.last == c { t = t.dropLast() }
        return String(t)
    }

    static func int(_ v: JSONValue?) -> Int { v?.int ?? 0 }
    static func text(_ v: JSONValue?) -> String {
        switch v { case .string(let s)?: return s; case .number?, .bool?: return v!.text; default: return "" }
    }

    /// `_insert_clips()`: (left insert before the first upper-case base, right insert from the first lower-case one).
    static func insertClips(_ e: RuleEvidence) -> (String, String) {
        let l = Array(e.leftSeq.utf8), r = Array(e.rightSeq.utf8)
        let li = l.firstIndex { $0 >= 65 && $0 <= 90 } ?? l.count
        let ri = r.firstIndex { $0 >= 97 && $0 <= 122 } ?? r.count
        return (String(decoding: l[..<li], as: UTF8.self), String(decoding: r[ri...], as: UTF8.self))
    }

    /// Without a discovery 2bit the balanced-breakpoint test runs in hs1 space (`RuleEvidence.hs1Site`): needs the
    /// site lifted to hs1 on the same strand.
    public func setHs1Site(_ e: inout RuleEvidence, lift: Lift) {
        e.hs1Site = nil
        guard discovery == nil, hs1Genome != nil, lift.ok, lift.strand == "+",
              let c = lift.contig, let s = lift.start, let en = lift.end else { return }
        e.hs1Site = Hs1Site(contig: c, start: s, end: en)
    }

    /// Everything read from the run's files, plus the app's Dfam-style element fits. Maps carry no rmsk yet.
    public func pipelineEvidence(_ raw: RawLocus) -> RuleEvidence {
        let lrec = raw.records.L, rrec = raw.records.R
        var e = RuleEvidence(title: raw.id, leftSeq: lrec.map { $0.insert + $0.flank } ?? "",
                             rightSeq: rrec.map { $0.flank + $0.insert } ?? "")
        e.evidenceLeft = Self.strip(Self.text(raw.evidence.L?["clip_consensus"]), ".")
        e.evidenceRight = Self.strip(Self.text(raw.evidence.R?["clip_consensus"]), ".")
        let a = raw.annotation
        e.nIns = Self.int(a["n_ins"]); e.nWt = Self.int(a["n_wt"]); e.nArt = Self.int(a["n_art"])
        e.provenance = ["leftSeq": .pipeline, "rightSeq": .pipeline, "evidenceLeft": .pipeline,
                        "evidenceRight": .pipeline, "nIns": .pipeline, "dfams": .app, "maps": .pipeline]
        for r in raw.splice {
            guard let g = r["gene"], let s = r["side"], let n = r["n_exons"], !n.isEmpty, n.allSatisfy(\.isNumber),
                  let ni = Int(n) else { continue }
            e.spliceHits.append(SpliceHit(gene: g, side: s, nExons: ni, source: .pipeline))
        }
        // clip remaps (annotate_v2 read_sam / _clip_map: one map per primary clip hit, at the junction-near end).
        // The run's insertionsonly.bam is NOT the exact file annotate_v2 read: its `:L` queries are the reverse
        // complement of what annotate_v2 mapped (on PD42191, 41/85 L sides agree after flipping strand + end; R sides
        // agree as is). So: annotated.csv left_map/right_map (what annotate_v2 recorded: `contig:pos<strand>`, no
        // MAPQ) is the authority when the locus was annotated; the BAM hit (L flipped) supplies the MAPQ where its
        // position equals the recorded one, else MAPQ is unknown (nil). Loci annotate_v2 never saw (not in
        // annotated.csv) get the BAM hit itself.
        var bamMap: [String: ClipMap] = [:]
        for side in ["L", "R"] {
            guard let h = raw.farmHits[side], let c = h.contig else { continue }
            let st = side == "L" ? (h.strand == "+" ? "-" : "+") : h.strand
            let p = RmskSelect.clipAnchor(side: Character(side), forward: st == "+", refStart: h.pos, refEnd: h.end ?? h.pos)
            bamMap[side] = ClipMap(pos: "\(c):\(p)\(st)", mapq: h.mapq, strand: st, rmsk: [], source: .pipeline)
        }
        for (col, side) in [("left_map", "L"), ("right_map", "R")] {
            var maps: [ClipMap] = []
            if raw.annotated {
                let v = Self.text(a[col])
                if !v.isEmpty && v != "." {
                    var parts = v.split(separator: ",").map(String.init)
                    if v.count >= 80 && parts.count > 1 { parts = Array(parts.dropLast()) }   // cut at 80 chars
                    for p in parts {
                        let st = p.hasSuffix("+") ? "+" : (p.hasSuffix("-") ? "-" : "")
                        maps.append(ClipMap(pos: p, mapq: bamMap[side]?.pos == p ? bamMap[side]!.mapq : nil, strand: st,
                                            rmsk: [], source: .pipeline))
                    }
                }
            } else if let m = bamMap[side] {
                maps.append(m)
            }
            if side == "L" { e.leftMaps = maps } else { e.rightMaps = maps }
        }
        // app: Dfam-style fits of the insert clips
        let (lc, rc) = Self.insertClips(e)
        e.leftDfams = dfamHits(lc)
        e.rightDfams = dfamHits(rc)
        e.flankLeakDemoted = false
        // tools/rte record
        if a.keys.contains("element") || !raw.annotated {
            var rec: RteRecordEvidence? = nil
            let el = Self.text(a["element"])
            if !el.isEmpty && el != "." {
                rec = RteRecordEvidence(element: el, structure: Self.text(a["structure"]), tagsColumn: Self.text(a["tags"]),
                                        tprtCall: Self.text(a["tprt_call"]), detailColumn: Self.text(a["rte_detail"]))
            }
            var sids: [String] = []
            if let rec, let t = rec.tags.first(where: { $0.hasPrefix("TD3P_SOURCE=") }) {
                sids.append(String(t.dropFirst("TD3P_SOURCE=".count)))
            }
            e.rte = RteEvidence(record: rec, sources: sids.compactMap { sources[$0] }, templatedFlankHits: [])
        }
        return e
    }

    /// Dfam-style hits of one clip: best Smith-Waterman fit per family (Alu / L1 / SVA), best first.
    public func dfamHits(_ clip: String) -> [DfamHit] {
        let q = Align.upper(Array(clip.utf8))
        if q.count < Self.dfamMinAligned { return [] }
        let pq = PreparedQuery(bytes: q)
        var best: [String: DfamHit] = [:]
        for (i, name, fam) in models where fam != "other" {
            let ent = rte.entries[i]
            guard let a = Align.best(pq, ent.ref, glocal: false, strands: [.plus, .minus]) else { continue }
            if a.qEnd - a.qStart < Self.dfamMinAligned || a.identity < Self.dfamMinIdentity { continue }
            var m = 0, x = 0, opens = 0, gapLen = 0
            var num = 0
            for ch in a.cigar {
                if let d = ch.wholeNumberValue { num = num * 10 + d; continue }
                switch ch {
                case "=": m += num
                case "X": x += num
                case "I", "D": opens += 1; gapLen += num
                default: break
                }
                num = 0
            }
            var model = name
            if ent.library == "consensus" {
                let L = ent.ref.count
                model = a.rStart >= L - 1000 ? "\(name)_3end" : (a.rEnd <= 1000 ? "\(name)_5end" : "\(name)_orf2")
            }
            let h = DfamHit.fromSmithWaterman(model: model, reverse: a.strand == .minus, consensusStart: a.rStart + 1,
                                              consensusEnd: a.rEnd, consensusLength: ent.ref.count,
                                              clipStart: a.qStart + 1, clipEnd: a.qEnd, matches: m, mismatches: x,
                                              gapOpens: opens, gapExtensions: gapLen - opens)
            if h.bits < Self.dfamMinBits { continue }
            if let o = best[fam], o.bits >= h.bits { continue }
            best[fam] = h
        }
        return best.values.sorted { $0.bits != $1.bits ? $0.bits > $1.bits : $0.model < $1.model }
    }

    // MARK: - app placements

    /// The insert clips as annotate_v2 fed them to the remapper (both as they read in combined.txt.gz; the map
    /// strand is then the `is_forward` of `_clip_map`). Always two queries (left, right); '' when empty.
    public func clipQueries(_ e: RuleEvidence) -> [MapQuery] {
        let (l, r) = Self.insertClips(e)
        return [MapQuery(seq: l.uppercased(), site: nil), MapQuery(seq: r.uppercased(), site: nil)]
    }

    /// Completes a chunk of evidences: app maps for sides without a pipeline map (from `placements[i]` =
    /// the two `clipQueries` placements, nil = no genome map), rmsk (+ exons for app maps) via tabix, the
    /// hs1 -> discovery lift and the discovery-genome windows.
    public func completeAppEvidence(_ evs: inout [RuleEvidence], placements: [[GenomePlacement?]?],
                                    annotations: Annotations) throws {
        // 1. app placements of the insert clips (minimap2 -x sr, primary):
        //    * as the --local pass (`read_sam_local`): every placed clip -> LocalMap (ref start, aligned length)
        //    * as the --end-to-end pass (`read_sam`): only a placement covering >= 95% of the clip, and only on a
        //      side for which the pipeline recorded no map
        for i in evs.indices {
            guard let pl = placements[i], pl.count == 2 else { continue }
            for (k, side) in ["L", "R"].enumerated() {
                guard let p = pl[k], p.status != "unmapped", let c = p.contig, let s = p.start, let en = p.end,
                      let st = p.strand, let qs = p.qStart, let qe = p.qEnd else { continue }
                let lm = LocalMap(contig: c, pos: s, strand: st, qcov: qe - qs, mapq: p.mapq, source: .app)
                if side == "L" { evs[i].leftLocalMaps.append(lm) } else { evs[i].rightLocalMaps.append(lm) }
                let have = side == "L" ? !evs[i].leftMaps.isEmpty : !evs[i].rightMaps.isEmpty
                guard !have, p.qlen > 0, Double(qe - qs) >= 0.95 * Double(p.qlen) else { continue }
                let anchor = RmskSelect.clipAnchor(side: Character(side), forward: st == "+", refStart: s, refEnd: en)
                let m = ClipMap(pos: "\(c):\(anchor)\(st)", mapq: p.mapq, strand: st, rmsk: [], source: .app)
                if side == "L" { evs[i].leftMaps.append(m) } else { evs[i].rightMaps.append(m) }
            }
        }
        // 2. rmsk (+ exons of app maps) around every map anchor: one tabix call per track for the chunk
        struct Ref { var i: Int; var side: Character; var k: Int; var contig: String; var pos: Int; var app: Bool }
        var refs: [Ref] = []
        for i in evs.indices {
            for (side, maps) in [(Character("L"), evs[i].leftMaps), (Character("R"), evs[i].rightMaps)] {
                for (k, m) in maps.enumerated() {
                    guard let (c, p) = Self.parseMap(m.pos) else { continue }
                    refs.append(Ref(i: i, side: side, k: k, contig: c, pos: p, app: m.source == .app))
                }
            }
        }
        if !refs.isEmpty {
            // superset of get_rmsk's window: records start <= pos+100 and end >= pos-100; the binary search's left
            // bound needs the last record starting before pos-500, so look back far enough for long elements
            let rm = try annotations.rmsk(regions: refs.map { GenomeRegion($0.contig, max(0, $0.pos - 20_000), $0.pos + 8_600) })
            let appIdx = refs.indices.filter { refs[$0].app }
            let tx = try annotations.transcripts(regions: appIdx.map { GenomeRegion(refs[$0].contig, max(0, refs[$0].pos - 600), refs[$0].pos + 600) })
            var txBy: [Int: [TranscriptRecord]] = [:]
            for (n, j) in appIdx.enumerated() { txBy[j] = tx[n] }
            for (j, r) in refs.enumerated() {
                var recs: [RmskSelect.Record] = []
                for x in rm[j] {
                    let h = PTRules.RmskHit(repName: x.name, classColumn: x.family.isEmpty ? x.cls : "\(x.cls)/\(x.family)",
                                            strand: x.strand, source: .app)
                    guard RmskSelect.pipelineKeeps(h) else { continue }
                    recs.append(RmskSelect.Record(start: x.start + 1, end: x.end, hit: h))   // .out begin is 1-based
                }
                recs.sort { $0.start != $1.start ? $0.start < $1.start : $0.end < $1.end }
                let hits = RmskSelect.pipelineWindow(recs, pos: r.pos)
                if r.side == "L" { evs[r.i].leftMaps[r.k].rmsk = hits } else { evs[r.i].rightMaps[r.k].rmsk = hits }
                if r.app, let txs = txBy[j] {
                    var exons: [(start: Int, end: Int, gene: String)] = []
                    for t in txs { for x in t.exons where x.count == 2 { exons.append((x[0], x[1], t.gene)) } }
                    exons.sort { ($0.start, $0.end, $0.gene) < ($1.start, $1.end, $1.gene) }
                    var seen = Set<String>()
                    exons = exons.filter { seen.insert("\($0.start)-\($0.end)-\($0.gene)").inserted }
                    let ex = RmskSelect.exonWindow(exons, pos: r.pos, source: .app)
                    if r.side == "L" { evs[r.i].leftExons += ex } else { evs[r.i].rightExons += ex }
                }
            }
        }
        // 3. remap lift + 4. discovery-genome windows
        for i in evs.indices {
            if let chain = remapChain {
                var lifts: [LiftEntry] = []
                for q in evs[i].liftQueries() {
                    let r = chain.convert(q.contig, q.pos).map { p in
                        LiftEntry.Lifted(contig: p.contig, pos: p.pos, strand: p.strand == "+" ? q.strand : (q.strand == "+" ? "-" : "+"))
                    }
                    lifts.append(LiftEntry(contig: q.contig, pos: q.pos, strand: q.strand, result: r))
                }
                evs[i].remapLift = RemapLift(lifts: lifts, source: .app)
            }
            fillTemplatedFlankHits(&evs[i])
            if discovery == nil { evs[i].discoveryGenome = nil }
            if let g = discovery ?? (evs[i].hs1Site != nil ? hs1Genome : nil) {
                var ws: [RefWindow] = []
                for q in evs[i].refQueries() {
                    ws.append(RefWindow(contig: q.contig, start: q.start, end: q.end, seq: Self.fetch(g, q.contig, q.start, q.end)))
                }
                evs[i].discoveryGenome = DiscoveryGenome(windows: ws, source: .app)
            }
        }
    }

    /// tools/rte library 3' flanks (soft-masked) for `flank_source_at`; nil when the file is absent.
    private func loadFlanks() -> RteFlankLibrary? {
        guard let r = try? LineReader(path: flankFasta.path) else { return nil }
        var flanks: [String: String] = [:]
        var name: String? = nil
        var buf: [String] = []
        while let l = r.next() {
            if l.hasPrefix(">") {
                if let n = name { flanks[n] = buf.joined() }
                name = String(l.dropFirst().split(separator: " ", maxSplits: 1).first ?? ""); buf = []
            } else { buf.append(l) }
        }
        if let n = name { flanks[n] = buf.joined() }
        return RteFlankLibrary(sources: sourceOrder.compactMap { sources[$0] }, flanks3: flanks)
    }

    /// `flank_source_at(lib, c, p, rte_remap_assembly='hs1')` for every templated-source candidate (the
    /// pipeline passes the DISCOVERY coordinates of the conclusion with assembly 'hs1', reproduced as is).
    func fillTemplatedFlankHits(_ e: inout RuleEvidence) {
        guard e.rte != nil else { return }
        let cands = e.templatedSourceCandidates()
        if cands.isEmpty { return }
        flankLock.lock(); let lib = flankLib; flankLock.unlock()
        var hits: [FlankHit] = []
        for (c, p) in cands {
            let h = RteFlankSearch.flankSourceAt(lib, contig: c, pos: p, assembly: "hs1")
            hits.append(FlankHit(contig: c, pos: p, sourceId: h?.0, offset: h?.1))
            if let sid = h?.0, let src = sources[sid], !(e.rte!.sources.contains { $0.id == sid }) { e.rte!.sources.append(src) }
        }
        e.rte!.templatedFlankHits = hits
    }

    /// tools/rte TwoBitGenome.fetch: chr-prefix tolerant contig, clamped, '' when unknown.
    static func fetch(_ g: TwoBit, _ contig: String, _ start: Int, _ end: Int) -> String {
        var c = contig
        if !g.hasContig(c) {
            if c.hasPrefix("chr"), g.hasContig(String(c.dropFirst(3))) { c = String(c.dropFirst(3)) }
            else if g.hasContig("chr" + c) { c = "chr" + c }
            else if c == "MT", g.hasContig("chrM") { c = "chrM" }
            else { return "" }
        }
        return g.fetch(c, start, end)
    }

    /// `contig:pos<strand>` -> (contig, pos).
    static func parseMap(_ s: String) -> (String, Int)? {
        guard let i = s.lastIndex(of: ":") else { return nil }
        var p = s[s.index(after: i)...]
        if let l = p.last, l == "+" || l == "-" { p = p.dropLast() }
        guard let n = Int(p) else { return nil }
        return (String(s[..<i]), n)
    }
}
