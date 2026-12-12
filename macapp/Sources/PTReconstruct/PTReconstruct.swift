// PTReconstruct — port of insertion_review/reconstruct.py (Reconstructor.run). See macapp/SPEC.md.
//
// Two phases, because genome-wide placement (gmap.map_read) is only available as ONE batch minimap2 call
// per import:
//   1. `Reconstructor.prepare` runs the whole reconstruction (contigs, element chains, model, local
//      placement of unmatched pieces, reads on the model, pairs, pileup, diagnostics) and lists the
//      sequences that reconstruct.py would send to gmap.map_read, in the Python's call order.
//   2. `Reconstructor.finish` takes one placement per query (nil = no hit) and completes the result:
//      unmatched pieces placed unique/multi become `genomic` segments, `genome_map` / `mate_genome` are
//      filled, and the events (whose transduction / filler texts depend on those placements) are written.
// No Python step depends on a map_read result except those three outputs, so ONE batch suffices and the
// split does not change any result.
import Foundation
import PTBase
import PTModels
import PTAlign

/// What the importer supplies besides the LOCUS JSON (PTLocus at import time).
public protocol ReconstructionContext {
    /// genome.Genome.fetch on hs1: sequence [start, end) upper-case, clipped to the contig ("" when empty).
    func fetch(contig: String, start: Int, end: Int) -> String
}

/// One raw read of the locus (Dataset.get(id)["reads"] row — ALL of them, not the LOCUS JSON's capped
/// lists). Same fields as PTImport.ReadRow.
public struct ReconstructionRead: Sendable, Equatable {
    public var side: String
    public var role: String
    public var sample: String
    public var frag: String
    public var r12: JSONValue
    /// allele-forward sequence as stored in reads.fa.gz
    public var seq: String
    public init(side: String, role: String, sample: String, frag: String, r12: JSONValue, seq: String) {
        self.side = side; self.role = role; self.sample = sample; self.frag = frag; self.r12 = r12; self.seq = seq
    }
}

/// Raw inputs of reconstruct.py that are not in the LOCUS JSON (Dataset.get(id) = PTImport.RawLocus).
public struct ReconstructionRawInput: Sendable {
    public var reads: [ReconstructionRead]
    /// RawLocus.gap / .kind (TSD | DELETION | BLUNT | ONE_SIDED)
    public var gap: Int?
    public var kind: String
    public init(reads: [ReconstructionRead], gap: Int?, kind: String) {
        self.reads = reads; self.gap = gap; self.kind = kind
    }
}

/// A sequence reconstruct.py places genome-wide with gmap.map_read(seq, site).
/// site = (lift contig, lift["site"]); the LOCUS lift has no "site" key, so `sitePos` is always nil
/// (as in the Python: at_site false, site_dist null).
public struct GenomeQuery: Sendable, Equatable, Hashable {
    public var seq: String
    public var siteContig: String?
    public var sitePos: Int?
    public init(seq: String, siteContig: String?, sitePos: Int?) {
        self.seq = seq; self.siteContig = siteContig; self.sitePos = sitePos
    }
}

/// Intermediate state between `prepare` and `finish` (one locus; holds that locus' reads only).
public struct ReconstructionJob: Sendable {
    /// sequences for gmap.map_read, in the Python's call order (unmatched pieces, then off-model mates)
    public var genomeQueries: [GenomeQuery]
    /// the result so far (events and genome placements still missing)
    public var partial: Reconstruction
    enum Target: Sendable { case segment(Int), pair(Int) }
    var targets: [Target] = []
    var entName: String?
    var entLen: Int = 0
    var mainStrand: String?
    var kind: String
    var gap: Int?
    var ltr: ReconLtr?
}

public enum Reconstructor {
    /// Phase 1. `parallel`: place reads on the model / extend R and L concurrently (the Python uses a
    /// thread pool there); results do not depend on it.
    /// `ltrOverlay`: annotate retroviral LTR models (`ltr_models.fa`) over the insert — the app's own
    /// addition, which reconstruct.py has no counterpart for; pass false for python parity.
    public static func prepare(detail L: LocusDetail, raw: ReconstructionRawInput, library: RteLibrary,
                               context: ReconstructionContext, parallel: Bool = true,
                               ltrOverlay: Bool = true, readObserved: Bool = true,
                               trimPostRun: Bool = true, noisyLeadMerge: Bool = true) -> ReconstructionJob {
        // which species' libraries to offer: the run's discovery assembly decides (unrecognised = human)
        let species = RteSpecies.of(assembly: L.discovery.assembly) ?? .human
        let cons = consensusEntries(library, species: species)
        var out = Reconstruction(id: L.id, patient: L.patient, lift: L.lift, discovery: L.discovery,
                                 annotationClass: L.annotation["class"]?.string, families: cons.map(\.name))
        var job = ReconstructionJob(genomeQueries: [], partial: out, kind: raw.kind, gap: raw.gap)
        let lift = L.lift
        guard let c = lift.contig, let hs = lift.start, let he = lift.end else {
            job.partial.error = "locus not liftable to hs1: nothing to reconstruct against"
            return job
        }
        let minus = lift.strand == "-"
        let smap: [String: String] = minus ? ["L": "R", "R": "L"] : ["L": "L", "R": "R"]
        var up = bytes(context.fetch(contig: c, start: max(0, he - FLANK), end: he))
        var down = bytes(context.fetch(contig: c, start: hs, end: hs + FLANK))
        var upTrim = 0, downTrim = 0      // junction microhomology: far-flank bases the allele lacks (see Closer)
        var clips: [String: Bytes] = [:]
        for x in L.clips { clips[x.side] = bytes(x.seq) }

        // reads (_reads)
        let keep: Set<String> = ["CLIP", "DISC", "MATE", "POLYA", "SPAN"]
        var rows = uniquePhysicalReads(raw.reads.filter { keep.contains($0.role) && !$0.seq.isEmpty })
        if rows.count > MAX_READS {
            rows = Array(stableSorted(rows, by: { r in
                Pair(r.role != "CLIP" && r.role != "MATE" ? 1 : 0, r.sample)
            }).prefix(MAX_READS))
        }
        let rseqs: [Bytes] = rows.map { r in upper(minus ? revcomp(bytes(r.seq)) : bytes(r.seq)) }

        // ---- 1. contigs
        let pqF = rseqs.map { PreparedQuery(bytes: $0) }
        let pqR = rseqs.map { PreparedQuery(bytes: revcomp($0)) }
        let clipR = clips["R"] ?? [], clipL = clips["L"] ?? []
        let hasR = !clipR.isEmpty, hasL = !clipL.isEmpty
        let (rSeed, rt) = hasR ? trimSeed(sl(up, -SEED_FLANK, nil) + clipR, pqF, SEED_FLANK + 1) : ([], 0)
        let (lSeed, lt) = hasL ? trimSeed(revcomp(clipL + sl(down, nil, SEED_FLANK)), pqR, SEED_FLANK + 1) : ([], 0)
        var jobR: ExtResult? = nil, jobL: ExtResult? = nil
        let runR = { extendThrough(rSeed, pqF, stop: Closer(farFlank: down, startAfter: rSeed.count), cons: cons) }
        let runL = { extendThrough(lSeed, pqR, stop: Closer(farFlank: revcomp(up), startAfter: lSeed.count), cons: cons) }
        if parallel && hasR && hasL {
            let box = ResultBox()
            DispatchQueue.concurrentPerform(iterations: 2) { i in box.set(i, i == 0 ? runR() : runL()) }
            jobR = box.get(0); jobL = box.get(1)
        } else {
            if hasR { jobR = runR() }
            if hasL { jobL = runL() }
        }
        var rIns: Bytes = [], lIns: Bytes = []
        var closed: String? = nil
        var cR: ContigInfo? = nil, cL: ContigInfo? = nil
        var rOver = 0, lOver = 0
        // dephased single-read noise after a contig's last long run (open contigs only: a closed one was confirmed by
        // the far flank)
        var postRun: [String: Int] = [:]
        if trimPostRun, let j = jobR, j.2 == nil {
            let (t, n) = trimAfterRun(j.0, pqF, keep: SEED_FLANK)
            if n > 0 { jobR = (t, j.1, nil, j.3); postRun["R"] = n }
        }
        if trimPostRun, let j = jobL, j.2 == nil {
            let (t, n) = trimAfterRun(j.0, pqR, keep: SEED_FLANK)
            if n > 0 { jobL = (t, j.1, nil, j.3); postRun["L"] = n }
        }
        if let (Cg, nsup, at, rthr) = jobR {
            if let at, at < SEED_FLANK { rOver = SEED_FLANK - at }
            rIns = at != nil ? (rOver > 0 ? [] : sl(Cg, SEED_FLANK, at)) : sl(Cg, SEED_FLANK, nil)
            cR = ContigInfo(clipLen: clipR.count, len: rIns.count, extended: rIns.count - (clipR.count - rt), trimmed: rt,
                            reads: nsup, closed: at != nil, readthrough: rthr.map { rtOut($0, at: $0.at - SEED_FLANK) })
            if at != nil { closed = "R" }
        }
        if let (C0, nsup, at, rthr) = jobL {
            let Cg = revcomp(C0)
            let cut = Cg.count - SEED_FLANK
            if let at, at < SEED_FLANK { lOver = SEED_FLANK - at; lIns = [] }
            else if let at { lIns = sl(Cg, Cg.count - at, cut) } else { lIns = sl(Cg, nil, cut) }
            let li = lIns.count
            cL = ContigInfo(clipLen: clipL.count, len: li, extended: li - (clipL.count - lt), trimmed: lt,
                            reads: nsup, closed: at != nil,
                            readthrough: rthr.map { rtOut($0, at: li - ($0.at - SEED_FLANK)) })
            if at != nil && closed == nil { closed = "L" }
        }
        out.seedTrim = ["R": rt, "L": lt]

        var merged: Bytes? = nil
        var how: String? = nil, conflict: String? = nil
        if closed == "R" && hasL && lIns.count > rIns.count + 10 {
            conflict = "the R contig reaches the downstream flank after \(rIns.count) bp, but the L contig holds \(lIns.count) bp of insert: the two junctions disagree"
        } else if closed == "L" && hasR && rIns.count > lIns.count + 10 {
            conflict = "the L contig reaches the upstream flank after \(lIns.count) bp, but the R contig holds \(rIns.count) bp of insert: the two junctions disagree"
        }
        if closed == "R" {
            merged = rIns; how = "R contig reached the downstream flank"
            if rOver > 0 {
                downTrim = rOver; down = Array(down[rOver...])
                how! += " \(rOver) bp in (junction microhomology; that flank is drawn \(rOver) bp shorter)"
            }
        } else if closed == "L" {
            merged = lIns; how = "L contig reached the upstream flank"
            if lOver > 0 {
                upTrim = lOver; up = Array(up[..<(up.count - lOver)])
                how! += " \(lOver) bp in (junction microhomology; that flank is drawn \(lOver) bp shorter)"
            }
        } else {
            // a contig that read through into the far flank behind a homopolymer (Closer missed it): drop the flank copy
            var through: (side: String, n: Int)? = nil
            if let cut = flankReadThrough(rIns, down) {
                through = ("R", rIns.count - cut); rIns = Array(rIns[..<cut])
            } else if let cut = flankReadThrough(revcomp(lIns), revcomp(up)) {
                through = ("L", lIns.count - cut); lIns = Array(lIns[(lIns.count - cut)...])
            }
            // after a read-through the R contig's run is a smear of the tail, its interruptions and the flank's
            // first bases: join at the run and take it from the L contig BEFORE the generic merges, which would
            // keep the R version
            var throughHow: String? = nil
            if let t = through {
                let far = t.side == "R" ? "downstream" : "upstream"
                let note = "the \(t.side) contig read on into the \(far) flank (\(t.n) bp dropped: the flank's first bases follow a homopolymer and are dephased in those reads)"
                if t.side == "R", lIns.isEmpty { merged = rIns; throughHow = note }
                else if t.side == "L", rIns.isEmpty { merged = lIns; throughHow = note }
                else if t.side == "R", let (m, lead) = joinAtRun(rIns, lIns) {
                    merged = m
                    throughHow = note + "; the run and what follows it are taken from the L contig"
                        + (lead > 0 ? " (\(lead) bp before its run dropped: the element end, dephased after the run)" : "")
                }
            }
            if merged == nil { merged = mergeInserts(rIns, lIns, noisyLead: noisyLeadMerge) }
            how = throughHow ?? (merged != nil ? "R and L contigs overlap" : nil)
            if merged == nil {
                merged = joinHomopolymer(rIns, lIns)
                how = merged != nil ? "R and L contigs meet inside the poly-A/T (its length is a lower bound: no read spans it)" : nil
            }
            if merged == nil && !rIns.isEmpty && !lIns.isEmpty {
                let rr = homopolymerRuns(rIns, 15), lr = homopolymerRuns(lIns, 15)
                if let last = rr.last, 0 < rIns.count - last.1 && rIns.count - last.1 <= 60 {
                    let cut = Array(rIns[..<last.1])
                    if let m = mergeInserts(cut, lIns, noisyLead: noisyLeadMerge) ?? joinHomopolymer(cut, lIns) {
                        merged = m
                        how = "R and L contigs meet after dropping \(rIns.count - cut.count) bp that followed the R contig's poly-\(str([last.2])) (not supported by the L contig)"
                    }
                }
                if merged == nil, let first = lr.first, 0 < first.0 && first.0 <= 60 {
                    let cut = Array(lIns[first.0...])
                    if let m = mergeInserts(rIns, cut, noisyLead: noisyLeadMerge) ?? joinHomopolymer(rIns, cut) {
                        merged = m
                        how = "R and L contigs meet after dropping \(first.0) bp before the L contig's poly-\(str([first.2])) (not supported by the R contig)"
                    }
                }
            }
        }
        if !postRun.isEmpty {
            let note = postRun.sorted(by: { $0.key > $1.key }).map { "\($0.value) bp" + " cut from the \($0.key) contig after its last homopolymer (no read starting past the run confirms it: dephased read-through)" }.joined(separator: "; ")
            how = how.map { $0 + "; " + note } ?? note
        }
        var contigs = ReconContigs(R: cR, L: cL, merged: merged != nil, how: how, conflict: conflict,
                                   rInsert: str(rIns), lInsert: str(lIns), polished: nil)

        // observed pieces in insert order, polished by the reads
        let (pieces, nPol) = polishPieces(up, down, merged.map { [$0] } ?? [rIns, lIns], rseqs, parallel: parallel)
        contigs.polished = nPol
        out.contigs = contigs

        // ---- 2. element choice
        let masks: [[(Int, Int)]] = pieces.map { p in polyaRuns(p).map { ($0.0, $0.1) } }
        var scored: [(Int, Int, Int, [[ChainSeg]])] = []      // (total, aligned, entry index, chains)
        for (ei, ent) in cons.enumerated() {
            let ch = zip(pieces, masks).map { chain($0, ent, masked: $1) }
            let tot = ch.reduce(0) { $0 + $1.reduce(0) { $0 + $1.score } }
            let al = ch.reduce(0) { $0 + $1.reduce(0) { $0 + $1.qEnd - $1.qStart } }
            scored.append((tot, al, ei, ch))
        }
        scored = stableSorted(scored, by: { -$0.0 })
        let bestS = (scored.first.map { $0.0 > 0 } ?? false) ? scored[0] : nil
        out.alternatives = scored.prefix(6).map {
            ElementAlternative(name: cons[$0.2].name, family: cons[$0.2].family, score: $0.0, aligned: $0.1)
        }
        var ent: ConsEntry? = bestS.map { cons[$0.2] }
        var chains: [[ChainSeg]] = bestS?.3 ?? pieces.map { _ in [] }
        for k in 0..<chains.count { for i in 0..<chains[k].count { chains[k][i].element = ent?.name } }

        // ---- 2b. retroviral LTR overlay (lentiviral vector / HERV-K HML-2); see Ltr.swift.
        // An HML-2 LTR shares its ~490 bp SINE-R with SVA, so the element chooser would call an LTR
        // insertion "SVA": whichever model explains MORE of the insert decides. A real SVA (>= 1.3 kb)
        // always beats the LTR's SINE-R share, so element calls do not move.
        var ltrChains: [[ChainSeg]] = pieces.map { _ in [] }
        if ltrOverlay {
            let models = ltrEntries(library, species: species)
            if !models.isEmpty {
                let elemAligned = chains.reduce(0) { $0 + $1.reduce(0) { $0 + $1.qEnd - $1.qStart } }
                if let full = ltrOverlayChains(pieces, explained: masks, models: models),
                   full.info.aligned > elemAligned {
                    ent = nil
                    chains = pieces.map { _ in [] }
                    ltrChains = full.chains
                    out.ltr = full.info
                } else {
                    let explained = zip(masks, chains).map { m, c in m + c.map { ($0.qStart, $0.qEnd) } }
                    if let hit = ltrOverlayChains(pieces, explained: explained, models: models) {
                        ltrChains = hit.chains
                        out.ltr = hit.info
                    }
                }
            }
        }
        if let ent {
            // pieces the main element does not explain: second element (best other-family consensus)
            for (k, p) in pieces.enumerated() {
                let ivs = masks[k] + chains[k].map { ($0.qStart, $0.qEnd) }
                for (a, b) in uncovered(p.count, ivs, SEG_MIN) {
                    var cand: [(Int, ConsEntry, [ChainSeg])] = []
                    for e2 in cons where e2.family != ent.family {
                        let segs2 = chain(Array(p[a..<b]), e2, maxSegs: 3)
                        if !segs2.isEmpty { cand.append((segs2.reduce(0) { $0 + $1.score }, e2, segs2)) }
                    }
                    if var top = cand.first {
                        for x in cand.dropFirst() where x.0 > top.0 { top = x }
                        for var x in top.2 {
                            x.qStart += a; x.qEnd += a; x.element = top.1.name; x.secondary = true
                            chains[k].append(x)
                        }
                    }
                }
                chains[k] = stableSorted(chains[k], by: { $0.qStart })
            }
        }
        out.secondaryElements = Array(Set(chains.flatMap { $0 }.filter(\.secondary).compactMap(\.element))).sorted()

        // ---- 3. model: up + pieces (+ fill) + down
        var segs: [(ReconSegment, Int?)] = []      // (segment, index into genomeQueries)
        var queries: [GenomeQuery] = []
        var prov: [ProvSpan] = []
        var model = up
        prov.append(ProvSpan(start: 0, end: up.count, kind: "flank"))
        var upSeg = ReconSegment(type: "flank", start: 0, end: up.count)
        upSeg.side = "up"; upSeg.hs1 = HS1Span(contig: c, start: he - upTrim - up.count, end: he - upTrim)
        upSeg.label = "upstream flank hs1 \(c):\(comma(he - upTrim - up.count))-\(comma(he - upTrim))"
        segs.append((upSeg, nil))
        var pieceOff: [Int] = []
        let mstrand = mainStrand(chains, ent)
        for (k, p) in pieces.enumerated() {
            if k == 1 && merged == nil {
                let (fill, fseg) = makeFill(ent, chains, mstrand, hasR, hasL)
                if !fill.isEmpty, var fs = fseg {
                    let s0 = model.count
                    model += fill
                    prov.append(ProvSpan(start: s0, end: model.count, kind: fs.kind!))
                    fs.start = s0; fs.end = model.count
                    segs.append((fs, nil))
                }
            }
            pieceOff.append(model.count)
            let s0 = model.count
            model += p
            if !p.isEmpty { prov.append(ProvSpan(start: s0, end: model.count, kind: "observed")) }
        }
        let insertSpan = [up.count, model.count]
        model += down
        prov.append(ProvSpan(start: model.count - down.count, end: model.count, kind: "flank"))
        var downSeg = ReconSegment(type: "flank", start: model.count - down.count, end: model.count)
        downSeg.side = "down"; downSeg.hs1 = HS1Span(contig: c, start: hs + downTrim, end: hs + downTrim + down.count)
        downSeg.label = "downstream flank hs1 \(c):\(comma(hs + downTrim))-\(comma(hs + downTrim + down.count))"

        // ---- 4. segments of the observed pieces
        let local0 = max(0, hs - LOCAL_BP)
        let localRef = EncodedRef(bytes: bytes(context.fetch(contig: c, start: local0, end: he + LOCAL_BP)))
        for (k, p) in pieces.enumerated() {
            let off = pieceOff[k]
            var ivs: [(Int, Int)] = []
            for (a, b, base) in polyaRuns(p) {
                var s = ReconSegment(type: "polyA", start: off + a, end: off + b)
                s.base = str([base]); s.label = "poly-\(str([base])) \(b - a) bp"
                segs.append((s, nil))
                ivs.append((a, b))
            }
            for sg in chains[k] {
                var s = ReconSegment(type: "element", start: off + sg.qStart, end: off + sg.qEnd)
                s.qStart = sg.qStart; s.qEnd = sg.qEnd; s.strand = sg.strand; s.consStart = sg.consStart
                s.consEnd = sg.consEnd; s.score = sg.score; s.identity = sg.identity; s.mismatches = sg.mismatches
                s.gaps = sg.gaps; s.aln = sg.aln; s.element = sg.element; s.observed = true
                if sg.secondary { s.secondary = true }
                segs.append((s, nil))
                ivs.append((sg.qStart, sg.qEnd))
            }
            for sg in ltrChains[k] {
                var s = ReconSegment(type: "ltr", start: off + sg.qStart, end: off + sg.qEnd)
                s.qStart = sg.qStart; s.qEnd = sg.qEnd; s.strand = sg.strand; s.consStart = sg.consStart
                s.consEnd = sg.consEnd; s.score = sg.score; s.identity = sg.identity; s.mismatches = sg.mismatches
                s.gaps = sg.gaps; s.aln = sg.aln; s.element = out.ltr?.name; s.observed = true
                s.label = "\(out.ltr?.label ?? "retroviral LTR") \(out.ltr?.name ?? "") \(sg.consStart + 1)-\(sg.consEnd) (\(sg.strand))"
                segs.append((s, nil))
                ivs.append((sg.qStart, sg.qEnd))
            }
            // every base of an observed piece gets a segment: a short leftover (the 7 bp between a poly-A and the flank in
            // AX001 chr5:116770335-116770341) used to be dropped below 8 bp and was drawn as a blank in the allele
            for (a, b) in uncovered(p.count, ivs, 1) {
                let sub = Array(p[a..<b])
                var row = ReconSegment(type: "unmatched", start: off + a, end: off + b)
                row.seq = str(sub)
                var qi: Int? = nil
                if b - a >= 20 {
                    if let la = best(PreparedQuery(bytes: sub), localRef, BOTH),
                       Double(la.qEnd - la.qStart) >= 0.8 * Double(b - a) && la.identity >= 0.9 {
                        row.type = "local"
                        row.hs1 = HS1Span(contig: c, start: local0 + la.rStart, end: local0 + la.rEnd)
                        row.strand = la.strand.rawValue; row.identity = pyRound(la.identity, 4)
                        row.dist = dist(local0 + la.rStart, local0 + la.rEnd, hs, he)
                        row.aln = AlignmentText(q: la.qAln, m: la.match, r: la.rAln)
                    } else if b - a >= 25 {
                        qi = queries.count
                        queries.append(GenomeQuery(seq: str(sub), siteContig: c, sitePos: nil))
                    }
                }
                segs.append((row, qi))
            }
        }
        segs.append((downSeg, nil))
        segs = stableSorted(segs, by: { Pair($0.0.start, $0.0.end) })
        var targets = [ReconstructionJob.Target](repeating: .segment(0), count: queries.count)
        for (i, x) in segs.enumerated() { if let qi = x.1 { targets[qi] = .segment(i) } }
        var seg = segs.map(\.0)
        if let ent {
            out.element = ReconElement(name: ent.name, family: ent.family, len: ent.len, strand: mstrand,
                                       landmarks: ent.landmarks.map { Landmark(name: $0.name, start: $0.start, end: $0.end, note: $0.note) })
        }

        // ---- 5. reads on the model (twice: polish inferred bases between)
        // a clip read belongs on its own junction (see anchoredAlignment)
        let anchors: [ClipAnchor?] = rows.map { r in
            guard r.role == "CLIP" else { return nil }
            let side = smap[r.side] ?? r.side
            return side == "R" ? ClipAnchor(side: "R", junction: insertSpan[0])
                : side == "L" ? ClipAnchor(side: "L", junction: insertSpan[1]) : nil
        }
        var placed = placeAll(rseqs, model, parallel: parallel, anchors: anchors)
        let polished: Int
        (model, polished) = polishModel(model, prov, placed)
        if polished > 0 { placed = placeAll(rseqs, model, parallel: parallel, anchors: anchors) }
        // the consensus fill is "not observed" only where no read lies on it: a mate inside a full-length L1's
        // middle (PD44706 14:80721649) is direct evidence for those bases, so that stretch is observed
        if readObserved { splitFillByReads(&seg, &prov, placed) }
        for i in 0..<seg.count {
            if seg[i].type == "element" && (!(seg[i].observed ?? false) || seg[i].kind == "read"), let ent {
                realignFill(&seg[i], model, ent)
            }
            if seg[i].type == "element" && seg[i].aln != nil {
                let (t, m) = consTrack(seg[i])
                seg[i].consTrack = t; seg[i].consMissing = m
            }
        }
        out.model = ReconModel(seq: str(model), len: model.count, prov: prov, insert: insertSpan, flank: FLANK,
                               polished: polished, tsd: tsd(raw, insertSpan, up.count, trim: upTrim + downTrim))
        out.segments = seg
        var reads: [ReconRead] = []
        reads.reserveCapacity(rows.count)
        for (i, r) in rows.enumerated() {
            reads.append(ReconRead(i: i, role: r.role, side: smap[r.side] ?? r.side, sample: r.sample, frag: r.frag,
                                   r12: r.r12, seq: str(rseqs[i]), place: placed[i]))
        }
        let (pairs, pairQueries) = makePairs(reads, ent, siteContig: c)
        for (pi, q) in pairQueries { queries.append(q); targets.append(.pair(pi)) }
        out.reads = reads
        out.pairs = pairs
        let (cov, dis) = pileup(model, placed)
        out.coverage = cov; out.disagree = dis
        out.diagnostics = diagnostics(seg, ent, model)

        job.partial = out
        job.genomeQueries = queries
        job.targets = targets
        job.entName = ent?.name; job.entLen = ent?.len ?? 0
        job.mainStrand = mstrand
        job.ltr = out.ltr
        return job
    }

    /// Phase 2. `placements[i]` = gmap.map_read(job.genomeQueries[i]) (nil = map_read returned None).
    /// Pass an EMPTY array when there is no genome index: the result then equals the Python's with the
    /// index unavailable (no `genome_map` / `mate_genome`, no `genomic` segments).
    public static func finish(_ job: ReconstructionJob, placements: [GenomePlacement?]) -> Reconstruction {
        var out = job.partial
        if out.error != nil { return out }
        if !placements.isEmpty {
            precondition(placements.count == job.genomeQueries.count, "one placement per genome query")
            for (t, gm) in zip(job.targets, placements) {
                switch t {
                case .segment(let i):
                    if let gm, gm.status == "unique" || gm.status == "multi" { out.segments![i].type = "genomic" }
                    out.segments![i].genomeMap = gm
                case .pair(let i):
                    out.pairs![i].mateGenome = gm
                }
            }
        }
        out.events = events(out.segments!, entName: job.entName, entLen: job.entLen, strand: job.mainStrand,
                            kind: job.kind, gap: job.gap, contigs: out.contigs!, ltr: job.ltr)
        if let m = out.model { refineSiteEvents(&out.events!, model: m, kind: job.kind, gap: job.gap) }
        return out
    }

    /// Both phases with a synchronous placement function (nil = no genome index).
    public static func run(detail: LocusDetail, raw: ReconstructionRawInput, library: RteLibrary,
                           context: ReconstructionContext, parallel: Bool = true,
                           mapRead: ((GenomeQuery) -> GenomePlacement?)? = nil) -> Reconstruction {
        let job = prepare(detail: detail, raw: raw, library: library, context: context, parallel: parallel)
        return finish(job, placements: mapRead.map { f in job.genomeQueries.map(f) } ?? [])
    }

    // MARK: - helpers

    static func rtOut(_ x: RTInfo, at: Int) -> Readthrough {
        Readthrough(base: str([x.base]), at: at, run: x.run, reads: x.reads, crossing: x.crossing,
                    competing: x.competing, tailLen: x.tailLen, anchored: x.anchored, guide: x.guide)
    }

    /// Split each consensus-inferred element segment (and its `inferred` provenance span) at the stretches that
    /// placed reads cover: a covered stretch (>= READ_OBS_MIN bp) becomes an observed element segment with
    /// kind "read" (provenance "read"), the rest stays inferred. A covering read lies on + at >= 90% identity with
    /// >= 70% of it aligned; split reads do not count (their interval spans the gap), nor do lowQ (dephasing)
    /// intervals do not count. The fill is a consensus slice polished by substitutions only, so model and consensus
    /// coordinates stay colinear inside it.
    static func splitFillByReads(_ seg: inout [ReconSegment], _ prov: inout [ProvSpan], _ placed: [ReadPlacement?]) {
        guard seg.contains(where: { $0.type == "element" && $0.observed == false }) else { return }
        var cov: [Int: Int] = [:]         // +1 at start, -1 at end (sparse difference array)
        func add(_ a: Int, _ b: Int) { if b > a { cov[a, default: 0] += 1; cov[b, default: 0] -= 1 } }
        for p in placed {
            guard let p, p.strand == "+", p.identity >= 0.9,
                  Double(p.qEnd - p.qStart) >= 0.7 * Double(p.qlen) else { continue }
            // a split read's interval runs across its gap: it is not evidence for the bases in between
            if p.split != nil { continue }
            let parts = [(p.start, p.end)]
            for (a, b) in parts {
                if let lq = p.lowQ, lq.count == 2 {
                    add(a, min(b, lq[0])); add(max(a, lq[1]), b)
                } else { add(a, b) }
            }
        }
        // covered intervals
        var ivs: [(Int, Int)] = []
        var depth = 0, open = 0
        for k in cov.keys.sorted() {
            let was = depth
            depth += cov[k]!
            if was == 0 && depth > 0 { open = k } else if was > 0 && depth == 0 { ivs.append((open, k)) }
        }
        if ivs.isEmpty { return }
        var newSeg: [ReconSegment] = []
        for sg in seg {
            guard sg.type == "element", sg.observed == false, let cs = sg.consStart, let ce = sg.consEnd,
                  ce - cs == sg.end - sg.start else { newSeg.append(sg); continue }
            // pieces: (start, end, covered)
            var pieces: [(Int, Int, Bool)] = []
            var at = sg.start
            for (a, b) in ivs where b > sg.start && a < sg.end {
                let a2 = max(a, sg.start), b2 = min(b, sg.end)
                if b2 - a2 < READ_OBS_MIN { continue }
                if a2 > at { pieces.append((at, a2, false)) }
                pieces.append((a2, b2, true)); at = b2
            }
            if pieces.isEmpty { newSeg.append(sg); continue }
            if at < sg.end { pieces.append((at, sg.end, false)) }
            for (a, b, c) in pieces {
                var s = sg
                s.start = a; s.end = b
                s.aln = nil; s.identity = nil; s.mismatches = nil; s.gaps = nil
                if sg.strand == "-" { s.consStart = cs + (sg.end - b); s.consEnd = cs + (sg.end - a) }
                else { s.consStart = cs + (a - sg.start); s.consEnd = cs + (b - sg.start) }
                if c {
                    s.observed = true; s.kind = "read"
                    s.label = "\(sg.element ?? "element") \(s.consStart! + 1)-\(s.consEnd!) covered by reads (not by the junction contigs)"
                } else {
                    s.label = "inferred from \(sg.element ?? "element") consensus \(s.consStart! + 1)-\(s.consEnd!) (not covered by the contigs or reads)"
                }
                newSeg.append(s)
            }
            // provenance: the inferred span that is this segment, split the same way
            if let pi = prov.firstIndex(where: { $0.kind == "inferred" && $0.start == sg.start && $0.end == sg.end }) {
                prov.replaceSubrange(pi...pi, with: pieces.map { ProvSpan(start: $0.0, end: $0.1, kind: $0.2 ? "read" : "inferred") })
            }
        }
        seg = newSeg
    }

    /// _fill -> (fill bases, its segment: kind inferred | gap; nil when the facing segments abut)
    static func makeFill(_ ent: ConsEntry?, _ chains: [[ChainSeg]], _ strand: String?, _ hasR: Bool, _ hasL: Bool)
        -> (Bytes, ReconSegment?) {
        func gap(_ label: String) -> ReconSegment {
            var s = ReconSegment(type: "gap", start: 0, end: 0); s.kind = "gap"; s.label = label; return s
        }
        guard let ent, let strand, hasR && hasL else {
            return (Bytes(repeating: C.N, count: 100), gap("unresolved gap (no element model / one-sided)"))
        }
        let R = chains[0].filter { $0.strand == strand && !$0.secondary }
        let Lc = chains[1].filter { $0.strand == strand && !$0.secondary }
        let n = ent.len
        func maxQEnd(_ xs: [ChainSeg]) -> ChainSeg { var b = xs[0]; for x in xs.dropFirst() where x.qEnd > b.qEnd { b = x }; return b }
        func minQStart(_ xs: [ChainSeg]) -> ChainSeg { var b = xs[0]; for x in xs.dropFirst() where x.qStart < b.qStart { b = x }; return b }
        let p1: Int?, p2: Int?
        if strand == "+" {
            p1 = R.isEmpty ? nil : maxQEnd(R).consEnd
            p2 = Lc.isEmpty ? n : minQStart(Lc).consStart
        } else {
            p1 = R.isEmpty ? n : maxQEnd(R).consStart
            p2 = Lc.isEmpty ? nil : minQStart(Lc).consEnd
        }
        guard let p1, let p2 else {
            return (Bytes(repeating: C.N, count: 100), gap("unresolved: R and L contigs do not meet"))
        }
        let (lo, hi) = strand == "+" ? (p1, p2) : (p2, p1)
        if hi - lo < 0 {
            return (Bytes(repeating: C.N, count: 20),
                    gap("unresolved: facing segments overlap by \(lo - hi) bp in \(ent.name) but the sequences do not merge"))
        }
        if hi - lo == 0 { return ([], nil) }
        var f = Array(ent.ref.seq[lo..<hi])
        if strand == "-" { f = revcomp(f) }
        var s = ReconSegment(type: "element", start: 0, end: 0)
        s.kind = "inferred"; s.element = ent.name; s.strand = strand; s.consStart = lo; s.consEnd = hi
        s.observed = false
        s.label = "inferred from \(ent.name) consensus \(lo + 1)-\(hi) (not covered by the contigs)"
        return (f.map(lowerByte), s)
    }

    /// One record per physical read. reads.fa.gz lists a fragment once per junction it supports, so a short insert
    /// whose two reads cross the R and the L junction appears twice (L: CLIP r2 + MATE r1, R: CLIP r1 + MATE r2) and
    /// would be drawn and counted twice. Key = sample + fragment + read 1/2 (only when r12 is 1 or 2); the record with
    /// the strongest role is kept (CLIP > POLYA > DISC > SPAN > MATE), at its own position.
    static func uniquePhysicalReads(_ rows: [ReconstructionRead]) -> [ReconstructionRead] {
        let rank: [String: Int] = ["CLIP": 0, "POLYA": 1, "DISC": 2, "SPAN": 3, "MATE": 4]
        var best: [String: Int] = [:]
        var keepIdx = Set<Int>()
        for (i, r) in rows.enumerated() {
            let n: Int?
            switch r.r12 { case .number(let d): n = Int(d); case .string(let t): n = Int(t); default: n = nil }
            guard let n, n == 1 || n == 2 else { keepIdx.insert(i); continue }
            let k = r.sample + "\u{1}" + r.frag + "\u{1}" + String(n)
            if let j = best[k] {
                if (rank[r.role] ?? 9) < (rank[rows[j].role] ?? 9) { keepIdx.remove(j); keepIdx.insert(i); best[k] = i }
            } else { best[k] = i; keepIdx.insert(i) }
        }
        return keepIdx.count == rows.count ? rows : rows.indices.filter { keepIdx.contains($0) }.map { rows[$0] }
    }

    /// _pairs without the genome placement of off-model mates (returned as (pair index, query)). One pair per
    /// fragment (sample + frag): the first junction read (CLIP / POLYA / DISC) is the anchor, the fragment's other read
    /// (any role, either side) its mate, so a fragment spanning both junctions is one pair.
    static func makePairs(_ reads: [ReconRead], _ ent: ConsEntry?, siteContig: String)
        -> ([ReconPair], [(Int, GenomeQuery)]) {
        func fk(_ r: ReconRead) -> String { r.sample + "\u{1}" + r.frag }
        var byFrag: [String: [ReconRead]] = [:]
        for r in reads { byFrag[fk(r), default: []].append(r) }
        func partner(_ r: ReconRead) -> ReconRead? {
            // r12 1/2 known: the other read; unknown (not 1/2): any other record of the fragment, as before
            let known: Bool = { if case .number(let d) = r.r12 { return d == 1 || d == 2 }; return false }()
            let others = (byFrag[fk(r)] ?? []).filter { $0.i != r.i && (!known || $0.r12 != r.r12) }
            return others.first(where: { $0.role == "MATE" }) ?? others.first
        }
        var out: [ReconPair] = []
        var queries: [(Int, GenomeQuery)] = []
        var seen = Set<String>()
        func good(_ p: ReadPlacement?, _ n: Int) -> Bool { p.map { Double($0.qEnd - $0.qStart) >= 0.7 * Double(n) } ?? false }
        for r in reads {
            guard r.role == "DISC" || r.role == "CLIP" || r.role == "POLYA" else { continue }
            let key = fk(r)
            guard !seen.contains(key), let m = partner(r) else { continue }
            seen.insert(key)
            let a = r.place, b = m.place
            var row = ReconPair(anchor: r.i, mate: m.i, kind: r.role == "DISC" ? "discordant" : "clip", side: r.side,
                                sample: r.sample, status: "")
            if !good(b, m.len) {
                row.status = "mate_off_model"
                if let ent, let x = best(PreparedQuery(m.seq), ent.ref, BOTH), x.qEnd - x.qStart >= 30, x.identity >= 0.8 {
                    row.mateCons = MateConsHit(element: ent.name, start: x.rStart, end: x.rEnd, strand: x.strand.rawValue,
                                               identity: pyRound(x.identity, 4), qStart: x.qStart, qEnd: x.qEnd)
                }
                queries.append((out.count, GenomeQuery(seq: m.seq, siteContig: siteContig, sitePos: nil)))
            } else if !good(a, r.len) {
                row.status = "anchor_off_model"
            } else if a!.strand != "+" || b!.strand != "+" {
                row.status = "wrong_orientation"
            } else {
                let span = max(a!.end, b!.end) - min(a!.start, b!.start)
                row.span = span
                row.status = span <= PAIR_MAX_SPAN ? "ok" : "too_far"
            }
            out.append(row)
        }
        return (out, queries)
    }

    static func dist(_ a: Int, _ b: Int, _ hs: Int, _ he: Int) -> Int {
        let lo = min(hs, he), hi = max(hs, he)
        if b < lo { return b - lo }
        if a > hi { return a - hi }
        return 0
    }

    /// _tsd
    static func tsd(_ raw: ReconstructionRawInput, _ insertSpan: [Int], _ upLen: Int, trim: Int = 0) -> ReconTSD {
        // trim: flank bases dropped for junction microhomology -> the duplicated unit is shorter, a deletion longer
        var g = raw.gap ?? 0
        if raw.kind == "TSD" && g != 0 { g = max(0, abs(g) - trim); if g == 0 { return ReconTSD(kind: "BLUNT", len: 0) } }
        else if raw.kind == "DELETION" && g != 0 { g = abs(g) + trim }
        if raw.kind == "TSD" && g != 0 {
            return ReconTSD(kind: "TSD", len: abs(g), up: [upLen - abs(g), upLen],
                            down: [insertSpan[1], insertSpan[1] + abs(g)])
        }
        if raw.kind == "DELETION" && g != 0 { return ReconTSD(kind: "DELETION", len: abs(g)) }
        return ReconTSD(kind: raw.kind, len: 0)
    }
}

typealias ExtResult = (Bytes, Int, Int?, [RTInfo])

/// Lexicographic pair key for stable sorts.
struct Pair<A: Comparable, B: Comparable>: Comparable {
    let a: A, b: B
    init(_ a: A, _ b: B) { self.a = a; self.b = b }
    static func < (l: Pair, r: Pair) -> Bool { l.a != r.a ? l.a < r.a : l.b < r.b }
    static func == (l: Pair, r: Pair) -> Bool { l.a == r.a && l.b == r.b }
}

/// Result slots for the two concurrent contig extensions.
final class ResultBox: @unchecked Sendable {
    private var v: [ExtResult?] = [nil, nil]
    private let lock = NSLock()
    func set(_ i: Int, _ x: ExtResult) { lock.lock(); v[i] = x; lock.unlock() }
    func get(_ i: Int) -> ExtResult? { lock.lock(); defer { lock.unlock() }; return v[i] }
}
