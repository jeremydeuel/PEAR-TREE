// PTRules — pure helpers for whoever BUILDS a RuleEvidence (PTLocus.RuleEvidenceBuilder) and for
// run-wide passes. Each is a port of the annotate_v2 / tools/rte code that produces the evidence
// the rules consume, so an app-built evidence matches the pipeline's construction.
import Foundation

public struct LiftQuery: Hashable, Sendable { public let contig: String; public let pos: Int; public let strand: String }
public struct RefQuery: Hashable, Sendable { public let contig: String; public let start: Int; public let end: Int }

extension RuleEvidence {
    /// Every `convert_coordinate(contig, pos, strand)` the rules may ask of the remap -> discovery
    /// chain: one per parseable clip map (junction AND genotyping-read maps), local map; strand =
    /// the map's strand, `+` when empty. Fill `remapLift.lifts` with the answers (nil = no counterpart).
    public func liftQueries() -> [LiftQuery] {
        var out: [LiftQuery] = []
        var seen = Set<LiftQuery>()
        func add(_ c: String, _ p: Int, _ s: String) {
            let q = LiftQuery(contig: c, pos: p, strand: s.isEmpty ? "+" : s)
            if seen.insert(q).inserted { out.append(q) }
        }
        for m in leftMaps + rightMaps + gtLeftMaps + gtRightMaps { if let (c, p) = Py.parseMap(m.pos) { add(c, p, m.strand) } }
        for m in leftLocalMaps + rightLocalMaps { add(m.contig, m.pos, m.strand) }
        return out
    }

    /// Every discovery-genome window the rules may fetch (call after filling `remapLift`):
    /// the deleted stretch `[end, start)` of the title contig when start > end (micro-inversion
    /// test), and `[max(0, p - sv_bal_window), p + sv_bal_window)` around each lifted anchor
    /// (`ClipMap`/`LocalMap` with MAPQ >= sv_bal_min_mapq) for the balanced-breakpoint test,
    /// on the lifted contig name. Fetch each with TwoBit semantics (chr-tolerant contig, bounds
    /// clamped to the contig, '' when unknown) and store it under the SAME key.
    public func refQueries(config: RuleConfig = .default) -> [RefQuery] {
        var out: [RefQuery] = []
        var seen = Set<RefQuery>()
        func add(_ q: RefQuery) { if seen.insert(q).inserted { out.append(q) } }
        let r = InsertionRules(self, config)
        guard let (contig, s, e) = r.parseLocus() else { return [] }
        if e < s && hs1Site == nil { add(RefQuery(contig: contig, start: e, end: s)) }
        let pad = config.svBalWindow
        var anchors: [(String, Int, String)] = []
        for m in leftMaps + rightMaps + gtLeftMaps + gtRightMaps {
            if let (c, p) = Py.parseMap(m.pos), let q = m.mapq, q >= config.svBalMinMapq { anchors.append((c, p, m.strand)) }
        }
        for m in leftLocalMaps + rightLocalMaps { if let q = m.mapq, q >= config.svBalMinMapq { anchors.append((m.contig, m.pos, m.strand)) } }
        for (c, p, st) in anchors {
            guard let l = r.balancedPartner(c, p, st) else { continue }
            add(RefQuery(contig: l.0, start: max(0, l.1 - pad), end: l.1 + pad))
        }
        return out
    }

    /// Coordinates a `templated/complex insertion (source c:p)` conclusion can name (each local
    /// map, lifted and renamed like the rules do). Fill `rte.templatedFlankHits` with
    /// `RteFlankSearch.flankSourceAt(library, c, p, assembly)` for each.
    public func templatedSourceCandidates(config: RuleConfig = .default) -> [(String, Int)] {
        let r = InsertionRules(self, config)
        var out: [(String, Int)] = []
        for m in leftLocalMaps + rightLocalMaps {
            if let l = r.liftPartner(m.contig, m.pos, m.strand), !out.contains(where: { $0 == (l.0, l.1) }) { out.append((l.0, l.1)) }
        }
        return out
    }
}

// MARK: - pipeline lookups

/// `VariantAnnotationContainer.read_rmsk` + `get_rmsk`: the rmsk records a clip placement carries.
public enum RmskSelect {
    public struct Record: Sendable {
        public var start: Int, end: Int          // RepeatMasker .out begin/end as stored by read_rmsk
        public var hit: RmskHit
        public init(start: Int, end: Int, hit: RmskHit) { self.start = start; self.end = end; self.hit = hit }
    }

    /// `read_rmsk` keeps only LINE/SINE/LTR records whose class column has a family and whose
    /// strand is +/-.
    public static func pipelineKeeps(_ h: RmskHit) -> Bool {
        h.repFamily != nil && ["SINE", "LINE", "LTR"].contains(h.repClass) && (h.strand == "+" || h.strand == "-")
    }

    /// `get_rmsk(lib, (contig, pos))` over `records` = the contig's kept records in file order
    /// (sorted by start). A superset window works if it includes the last record starting before
    /// pos - 500 (the binary search's left bound) and everything after it up to pos + 100.
    public static func pipelineWindow(_ records: [Record], pos: Int) -> [RmskHit] {
        if records.isEmpty { return [] }
        let searchPos = pos - 500
        var lpos = 0, upos = records.count
        while lpos < upos - 1 {
            let spos = lpos + (upos - lpos) / 2
            if records[spos].start < searchPos { lpos = spos } else { upos = spos }
        }
        var out: [RmskHit] = []
        for r in records[lpos...] {
            if r.start > pos + 8500 { continue }
            let ds = r.start - pos
            if ds > 100 { continue }
            let de = r.end - pos
            if de < -100 { continue }
            if de > -100 && ds < 100 { out.append(r.hit) }
        }
        return out
    }

    /// `get_exon(lib, (contig, p), pad=100)` over the contig's exons sorted by (start, end, gene).
    public static func exonWindow(_ exons: [(start: Int, end: Int, gene: String)], pos p: Int, pad: Int = 100,
                                  source: EvidenceSource) -> [ExonHit] {
        if exons.isEmpty { return [] }
        var lo = 0, hi = exons.count
        while lo < hi - 1 {
            let mid = (lo + hi) / 2
            if exons[mid].start < p - 500 { lo = mid } else { hi = mid }
        }
        var out: [ExonHit] = []
        for x in exons[lo...] {
            if x.start > p + pad { break }
            if x.end >= p - pad { out.append(ExonHit(gene: x.gene, start: x.start, end: x.end, source: source)) }
        }
        return out
    }

    /// `_clip_map` anchor: the junction-near end of a clip placement — the start of a RIGHT clip
    /// placed forward / a LEFT clip placed reverse, else the (exclusive) end; 0-based.
    public static func clipAnchor(side: Character, forward: Bool, refStart: Int, refEnd: Int) -> Int {
        ((side == "R") != forward) ? refStart : refEnd
    }
}

// MARK: - genotyping-read queries (Insertion.gt_query_candidate / gt_select)

public enum GtQueries {
    public typealias Candidate = (notMate: Bool, negLen: Int, side: String, seq: String)

    /// One read's contribution: its sort key + inserted sequence, or nil (`side` LEFT/RIGHT, `role`
    /// GT_MATE/GT_CLIP/GT_POLYA, `seq` site-forward). `leftSeq`/`rightSeq` = the junctions.
    public static func candidate(leftSeq: String, rightSeq: String, side: String, role: String, seq: String,
                                 config: RuleConfig = .default) -> Candidate? {
        guard ["GT_MATE", "GT_CLIP", "GT_POLYA"].contains(role), side == "LEFT" || side == "RIGHT" else { return nil }
        var s = Py.upper(bytes(seq))
        let k = 15
        let anchor: Bytes
        if side == "RIGHT" {
            let up = bytes(rightSeq).filter(Py.isUpper)
            anchor = up.count >= k ? Py.upper(Py.slice(up, -k, nil)) : []
        } else {
            let up = bytes(leftSeq).filter(Py.isUpper)
            anchor = up.count >= k ? Py.upper(Py.slice(up, nil, k)) : []
        }
        let p = anchor.isEmpty ? -1 : Py.find(s, anchor)
        if p >= 0 {
            s = side == "RIGHT" ? Py.slice(s, p + anchor.count, nil) : Py.slice(s, nil, p)
        } else if role != "GT_MATE" {
            return nil
        }
        if s.count < config.gtCoreMinLen || Double(max(Py.count(s, 65), Py.count(s, 84))) >= 0.8 * Double(s.count)
            || Py.shannon(s) < 1.5 { return nil }
        return (role != "GT_MATE", -s.count, side, str(s))
    }

    /// Identical sequences once, mates first, longest first; at most gt_core_max_queries.
    public static func select(_ cands: [Candidate], config: RuleConfig = .default) -> [(side: String, seq: String)] {
        let sorted = cands.sorted { a, b in
            if a.notMate != b.notMate { return !a.notMate }
            if a.negLen != b.negLen { return a.negLen < b.negLen }
            if a.side != b.side { return a.side < b.side }
            return a.seq < b.seq
        }
        var out: [(String, String)] = []
        var seen = Set<String>()
        for c in sorted {
            if seen.contains(c.seq) { continue }
            seen.insert(c.seq)
            out.append((c.side, c.seq))
            if out.count >= config.gtCoreMaxQueries { break }
        }
        return out
    }
}

// MARK: - Dfam query padding / Smith-Waterman -> Dfam-style hit

extension DfamHit {
    /// `Insertion._dfam_pad`: the Dfam query for a clip (N-padded to dfam_pad_len when short).
    public static func dfamQuery(_ clip: String, config: RuleConfig = .default) -> String {
        let n = clip.utf8.count
        if n < config.dfamPadMinLen || n >= config.dfamPadLen { return clip }
        let b = bytes(clip)
        if Double(max(Py.count(b, 65), Py.count(b, 84))) >= config.dfamPadMaxPolyaFrac * Double(n) { return clip }
        return clip + String(repeating: "N", count: config.dfamPadLen - n)
    }

    /// APPROXIMATION: a Dfam-style hit from a Smith-Waterman fit of a clip against a consensus.
    ///
    /// - `model`: the Dfam model name the consensus stands for (the rules read prefixes: `Alu*`,
    ///   `SVA*`, `L1HS*`/`L1PA*`, substring `L1`; e.g. library `ALU_Y` -> `AluY`, `L1HS` 3' part ->
    ///   `L1HS_3end`, `SVA_E` -> `SVA_E`).
    /// - `strand`: `+` when the clip aligns to the consensus as given, `-` when its reverse
    ///   complement does. `hmmStart`/`hmmEnd`: 1-based consensus span; `modelLength`: consensus length.
    /// - `aliStart`/`aliEnd`: 1-based inclusive span on the clip as submitted (upper-cased
    ///   `_insert_clips` part); for `-` they are swapped (start > end), dfamscan's convention.
    /// - `bits`: log-odds of the aligned columns under a profile emitting the consensus base with
    ///   p = 0.9 against a uniform background: match = log2(0.9/0.25) = +1.848, mismatch =
    ///   log2((0.1/3)/0.25) = -2.907, gap open -6, gap extend -1 bit, minus log2(modelLength) for
    ///   the unknown start position. A perfect 50 bp young-Alu match scores ~84 bits, close to
    ///   nhmmscan's ~60-90 bits for such clips; the SVA-vs-Alu dominance test compares two hits
    ///   scored the same way, so relative order is what matters. Not calibrated per model (no TC
    ///   cutoff): only emit fits that pass the app's own identity/length gates.
    public static func fromSmithWaterman(model: String, reverse: Bool, consensusStart: Int, consensusEnd: Int,
                                         consensusLength: Int, clipStart: Int, clipEnd: Int,
                                         matches: Int, mismatches: Int, gapOpens: Int, gapExtensions: Int) -> DfamHit {
        let bits = 1.848 * Double(matches) - 2.907 * Double(mismatches) - 6.0 * Double(gapOpens)
            - 1.0 * Double(gapExtensions) - log2(Double(max(1, consensusLength)))
        return DfamHit(model: model, bits: (bits * 10).rounded() / 10, hmmStart: consensusStart, hmmEnd: consensusEnd,
                       strand: reverse ? "-" : "+",
                       aliStart: reverse ? clipEnd : clipStart, aliEnd: reverse ? clipStart : clipEnd,
                       modelLength: consensusLength, source: .app, approximate: true)
    }
}

// MARK: - run-wide passes

/// `VariantAnnotationContainer.link_reciprocal_translocations(window=100000)`: pair junctions whose
/// interchromosomal partners point back at each other; sets `reciprocalPartner` ("contig:mid").
public func linkReciprocalTranslocations(_ evs: inout [RuleEvidence], config: RuleConfig = .default, window: Int = 100000) {
    var trans: [(Int, String, Int, String, Int)] = []
    for (i, e) in evs.enumerated() {
        var e0 = e
        e0.reciprocalPartner = nil
        let r = InsertionRules(e0, config)
        guard let loc = r.parseLocus() else { continue }
        guard let sub = r.svSubtype(allowRte: true), sub.0 == 1 else { continue }   // rank 1 = interchromosomal
        trans.append((i, loc.0, Py.floorDiv(loc.1 + loc.2, 2), sub.2, sub.3))
    }
    for (ki, lci, lmi, pci, ppi) in trans {
        for (kj, lcj, lmj, pcj, ppj) in trans where ki != kj {
            if lcj == pci && abs(lmj - ppi) <= window && pcj == lci && abs(ppj - lmi) <= window {
                evs[ki].reciprocalPartner = "\(lcj):\(lmj)"
                break
            }
        }
    }
}

/// tools/rte library sources + 3' flanks (`flanks_3p.fa`, repeats soft-masked) for `flankSourceAt`.
public struct RteFlankLibrary: Sendable {
    public var sources: [RteSource]           // in library (TSV) order
    public var flanks3: [String: String]
    public init(sources: [RteSource], flanks3: [String: String]) { self.sources = sources; self.flanks3 = flanks3 }
}

public enum RteFlankSearch {
    /// `flank_source_at(lib, contig, pos, assembly)`: the known source whose 3' flank contains
    /// contig:pos in an UNMASKED stretch (a repeat inside the flank matches many loci, names no source).
    public static func flankSourceAt(_ lib: RteFlankLibrary?, contig: String?, pos: Int?, assembly: String = "hs1",
                                     maxMasked: Double = 0.5, pad: Int = 25) -> (String, Int)? {
        guard let lib = lib, let contig = contig, let pos = pos else { return nil }
        for src in lib.sources {
            let f = src.fields
            if (f["flank_3p_genome"].flatMap { $0.isEmpty ? nil : $0 } ?? "hs1") != assembly { continue }
            if f["\(assembly)_chrom"] != contig { continue }
            guard let s0 = f["\(assembly)_start"].flatMap({ Int($0.trimmingCharacters(in: .whitespaces)) }),
                  let e0 = f["\(assembly)_end"].flatMap({ Int($0.trimmingCharacters(in: .whitespaces)) }) else { continue }
            let flenText = f["flank_3p_len"] ?? ""
            guard let flen = flenText.isEmpty ? 15000 : Int(flenText.trimmingCharacters(in: .whitespaces)) else { continue }
            let st = (f["\(assembly)_strand"].flatMap { $0.isEmpty ? nil : $0 }) ?? (f["strand"] ?? "")
            let off: Int
            if st == "+" { off = pos - e0 } else if st == "-" { off = s0 - pos } else { continue }
            if !(0 <= off && off < flen) { continue }
            let key = (f["flank_3p"].flatMap { $0.isEmpty ? nil : $0 }) ?? src.id
            let flank = bytes(lib.flanks3[key] ?? "")
            let piece = Py.slice(flank, max(0, off - pad), off + pad)
            if !piece.isEmpty && Double(piece.filter(Py.isLower).count) / Double(piece.count) >= maxMasked { continue }
            return (src.id, off)
        }
        return nil
    }
}
