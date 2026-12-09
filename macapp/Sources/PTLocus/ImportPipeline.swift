import Foundation
import PTBase
import PTModels
import PTGenome
import PTStore
import PTImport
import PTTree
import PTAlign
import PTRules

/// Run folder -> `.peartree` document. Imports are serialised process-wide (never two minimap2 indexes at once).
///
/// Phases (`ImportProgress.phase`):
/// - `scan`        stream the run folder (RunFolder.forEachRawLocus; gathers the somatic loci's raw evidence once)
/// - `loci`        per locus, `threads` in parallel: LocusBuilder.draft (lift, windows, Smith-Waterman, RTE fits),
///                 the rule evidence's pipeline part, the reconstruction's first phase; written to the document
///                 at once; their genome queries are streamed to a temp FASTA
/// - `map`         ONE minimap2 process for every query of the run (pair anchors + mates, clips, reconstruction pieces)
/// - `annotate`    per chunk of loci: one tabix call for rmsk, one for transcripts; placements applied; detail rewritten
/// - `reconstruct` second reconstruction phase (placements) -> `reconstruct` blob
/// - `classify`    rule evidence completed (app placements + rmsk at the junction end + discovery-genome windows),
///                 stored, PTRules.classify -> loci.re_*
/// - `finish`      meta, legacy reviews, rename into place
public final class ImportPipeline {
    public let runDir: URL
    public let output: URL
    public let options: ImportOptions

    /// Wall time per phase of the last `run` (seconds), in phase order.
    public private(set) var phaseSeconds: [(phase: String, seconds: Double)] = []
    /// minimap2 processes started by the last `run` (0 with `genomeMap == false`).
    public private(set) var minimap2Invocations = 0
    /// Somatic loci skipped because their gap is outside what the pipeline can call (data.gap_ok).
    public private(set) var skippedLoci: [String] = []

    public init(runDir: URL, output: URL, options: ImportOptions) {
        self.runDir = runDir; self.output = output; self.options = options
    }

    /// Process-wide: two imports never overlap (each may start a ~9 GB minimap2 child).
    static let importLock = NSLock()

    /// Bump when the importer's output changes meaningfully.
    public static let appVersion = "peartree-macapp 0.1 (PTLocus 1)"

    /// What an import needs and whether it is there (missing refs/tools, free memory for minimap2). Empty = ready.
    public func preflight() -> [String] {
        var out = options.refs.validateRequired()
        let fm = FileManager.default
        var isDir: ObjCBool = false
        if !fm.fileExists(atPath: runDir.path, isDirectory: &isDir) || !isDir.boolValue {
            out.append("run folder missing: \(runDir.path)")
        } else {
            let names = (try? fm.contentsOfDirectory(atPath: runDir.path)) ?? []
            if !names.contains(where: { $0.hasSuffix(".combined.txt.gz") }) { out.append("no *.combined.txt.gz in \(runDir.path)") }
            if !names.contains(where: { $0.hasSuffix(".somatic.xlsx") }) { out.append("no *.somatic.xlsx in \(runDir.path)") }
        }
        if !fm.fileExists(atPath: options.rteLibrary.appendingPathComponent("consensus.fa").path) {
            out.append("RTE library missing: \(options.rteLibrary.path)")
        }
        if fm.fileExists(atPath: output.path) { out.append("output exists: \(output.path)") }
        if options.refs.unzip == nil { out.append("tool unzip not found") }
        if options.refs.samtools == nil { out.append("tool samtools not found") }
        if options.genomeMap {
            let p = GenomeMapper(config: options.refs).preflight()
            if !p.ok { out.append("genome-wide placement: \(p.message)") }
        }
        return out
    }

    /// Blocking; call on a background queue. Writes to `output` (must not exist; a partial file is removed on
    /// failure/cancel). `progress` may be called from any thread. Throws `ImportCancelled` when `isCancelled()` turns true.
    public func run(progress: @escaping @Sendable (ImportProgress) -> Void,
                    isCancelled: @escaping @Sendable () -> Bool) throws {
        if FileManager.default.fileExists(atPath: output.path) { throw PTError("\(output.path) already exists") }
        progress(ImportProgress(phase: "scan", done: 0, total: 0, message: "waiting for another import to finish"))
        Self.importLock.lock()
        defer { Self.importLock.unlock() }
        // built under a hidden name next to the output, renamed into place when complete
        let tmp = output.deletingLastPathComponent().appendingPathComponent(".\(output.lastPathComponent).importing")
        let journal = URL(fileURLWithPath: tmp.path + "-journal")
        try? FileManager.default.removeItem(at: tmp)
        try? FileManager.default.removeItem(at: journal)
        var store: DocumentStore? = nil
        do {
            let s = try DocumentStore.create(at: tmp)
            store = s
            try runInto(s, progress: progress, isCancelled: isCancelled)
            s.close()
            store = nil
            try FileManager.default.moveItem(at: tmp, to: output)
        } catch {
            store?.close()
            try? FileManager.default.removeItem(at: tmp)
            try? FileManager.default.removeItem(at: journal)
            throw error
        }
    }

    // MARK: - the import proper

    private struct Pending {
        var id: String
        var q0 = 0, nq = 0          // pair anchors + mates (LocusBuilder.mapQueries)
        var evQ0 = 0, evNQ = 0      // clips (RuleEvidenceBuilder.clipQueries)
        var rcQ0 = 0, rcNQ = 0      // reconstruction pieces
    }

    private func runInto(_ store: DocumentStore, progress: @escaping @Sendable (ImportProgress) -> Void,
                         isCancelled: @escaping @Sendable () -> Bool) throws {
        phaseSeconds = []; minimap2Invocations = 0; skippedLoci = []
        var t = Date()
        func mark(_ phase: String) { phaseSeconds.append((phase, Date().timeIntervalSince(t))); t = Date() }
        func check() throws { if isCancelled() { throw ImportCancelled() } }

        let refs = options.refs
        let folder = try RunFolder(path: runDir.path)
        let somatic = try folder.somaticRows()
        let somaticByID = Dictionary(somatic.map { ($0.locus, $0) }, uniquingKeysWith: { a, _ in a })
        let assembly = Assembly(rawValue: folder.assembly) ?? .grch38
        let builder = LocusBuilder(patient: folder.patient, assembly: folder.assembly,
                                   genome: try TwoBit(path: refs.hs1TwoBit),
                                   chain: try ChainLift(config: refs, assembly: assembly),
                                   rte: try RteLibrary(libDir: options.rteLibrary))
        let evBuilder = try RuleEvidenceBuilder(refs: refs, assembly: folder.assembly, rteLibrary: builder.rte,
                                                rteLibraryDir: options.rteLibrary)
        let recon = ReconstructStage(builder: builder)
        try store.transaction {
            try store.setMeta("patient", folder.patient)
            try store.setMeta("assembly", folder.assembly)
            try store.setMeta("source_dir", folder.path)
            try store.setMeta("source_stamp", folder.sourceStamp)
            try store.setMeta("app_version", Self.appVersion)
        }
        let mapper: BatchMapper? = options.genomeMap ? try BatchMapper(config: refs, threads: options.threads) : nil
        defer { mapper?.cleanup() }

        // ---- scan + loci (bounded parallel) -------------------------------------------------------------------
        var pending: [Pending] = []
        let pendLock = NSLock()
        var firstError: Error? = nil
        let errLock = NSLock()
        let total = somatic.count
        var nDone = 0
        var scanned = false
        let group = DispatchGroup()
        let slots = DispatchSemaphore(value: max(1, options.threads))
        let queue = DispatchQueue(label: "ptlocus.import.loci", attributes: .concurrent)
        progress(ImportProgress(phase: "scan", done: 0, total: total, message: "reading \(folder.patient) (\(total) somatic loci)"))

        func failed() -> Bool { errLock.lock(); defer { errLock.unlock() }; return firstError != nil }
        try folder.forEachRawLocus(progress: { m in progress(ImportProgress(phase: "scan", done: 0, total: total, message: m)) }) { raw in
            if !scanned { scanned = true; mark("scan") }
            if isCancelled() || failed() { return }
            guard raw.gapOK else { skippedLoci.append(raw.id); return }
            slots.wait()
            group.enter()
            queue.async {
                defer { slots.signal(); group.leave() }
                if isCancelled() || failed() { return }
                do {
                    try autoreleasepool {
                        let (detail, site) = builder.draft(raw)
                        let row = Self.locusRow(raw, somaticByID[raw.id])
                        let qs = LocusBuilder.mapQueries(detail, site: site)
                        var ev = evBuilder.pipelineEvidence(raw)
                        evBuilder.setHs1Site(&ev, lift: detail.lift)
                        let evQs = evBuilder.clipQueries(ev)
                        let rcJob = recon.prepare(raw: raw, detail: detail)
                        let rcQs = rcJob?.queries ?? []
                        var p = Pending(id: raw.id, nq: qs.count, evNQ: evQs.count, rcNQ: rcQs.count)
                        if let mapper {
                            p.q0 = mapper.add(qs); p.evQ0 = mapper.add(evQs); p.rcQ0 = mapper.add(rcQs)
                        }
                        try store.transaction {
                            try store.putLocus(row)
                            try store.putDetail(detail)
                            try store.putEvidence(raw.id, json: PTJSON.encode(ev))
                        }
                        if let rcJob { try recon.park(raw.id, rcJob, store: store) }
                        pendLock.lock(); pending.append(p); nDone += 1; let n = nDone; pendLock.unlock()
                        progress(ImportProgress(phase: "loci", done: n, total: total, message: raw.id))
                    }
                } catch {
                    errLock.lock(); if firstError == nil { firstError = error }; errLock.unlock()
                }
            }
        }
        group.wait()
        if let e = firstError { throw e }
        try check()
        mark("loci")
        // xlsx order for the remaining phases
        let ordIndex = Dictionary(somatic.enumerated().map { ($0.element.locus, $0.offset) }, uniquingKeysWith: { a, _ in a })
        pending.sort { (ordIndex[$0.id] ?? Int.max, $0.id) < (ordIndex[$1.id] ?? Int.max, $1.id) }

        // ---- map: one minimap2 batch ------------------------------------------------------------------------
        var placements: [GenomePlacement?] = []
        var mapState = "missing", mapError: String? = nil
        if let mapper {
            progress(ImportProgress(phase: "map", done: 0, total: mapper.count, message: "minimap2: \(mapper.count) reads"))
            do {
                placements = try mapper.run(progress: { d, n in
                    progress(ImportProgress(phase: "map", done: d, total: n, message: "minimap2"))
                }, isCancelled: isCancelled)
                mapState = "ready"
            } catch let e as ImportCancelled {
                throw e
            } catch {
                mapState = "error"; mapError = "\(error)"
            }
            minimap2Invocations = mapper.invocations
        }
        try check()
        mark("map")
        func slice(_ a: Int, _ n: Int) -> [GenomePlacement?]? { mapState == "ready" ? Array(placements[a..<(a + n)]) : nil }

        // ---- annotate (tabix per chunk) + placements -----------------------------------------------------------
        let annotations = try Annotations(config: refs)
        let chunk = 64
        var k0 = 0
        while k0 < pending.count {
            try check()
            let part = Array(pending[k0..<min(pending.count, k0 + chunk)])
            try autoreleasepool {
                var details: [LocusDetail] = []
                var regions: [(region: GenomeRegion, transcripts: Bool)] = []
                var spans: [Range<Int>] = []
                for p in part {
                    guard let d = try store.detail(p.id) else { throw PTError("detail of \(p.id) vanished") }
                    let r = LocusBuilder.annotationRegions(d)
                    spans.append(regions.count..<(regions.count + r.count)); regions += r
                    details.append(d)
                }
                let (rm, tx) = try LocusBuilder.queryAnnotations(regions, annotations: annotations)
                try store.transaction {
                    for (i, p) in part.enumerated() {
                        var d = details[i]
                        LocusBuilder.applyAnnotations(&d, rmsk: Array(rm[spans[i]]), transcripts: Array(tx[spans[i]]))
                        LocusBuilder.applyPlacements(&d, placements: slice(p.q0, p.nq), state: mapState, error: mapError)
                        try store.putDetail(d)
                    }
                }
            }
            k0 += part.count
            store.purgeCaches()
            progress(ImportProgress(phase: "annotate", done: k0, total: pending.count, message: "rmsk / transcripts"))
        }
        mark("annotate")

        // ---- reconstruct (second phase) -----------------------------------------------------------------------
        for (i, p) in pending.enumerated() {
            try check()
            try autoreleasepool {
                if let r = try recon.finish(p.id, store: store, placements: slice(p.rcQ0, p.rcNQ), mapState: mapState) {
                    try store.putReconstruction(r)
                }
            }
            progress(ImportProgress(phase: "reconstruct", done: i + 1, total: pending.count, message: p.id))
        }
        store.purgeCaches()
        mark("reconstruct")

        // ---- evidence (app part) + classify ------------------------------------------------------------------
        // Evidence blobs are small (sequences + hit lists); the run-wide reciprocal-translocation pass needs all.
        var evs: [RuleEvidence] = []
        var evIDs: [String] = []
        for k in stride(from: 0, to: pending.count, by: chunk) {
            try check()
            let part = Array(pending[k..<min(pending.count, k + chunk)])
            var batch: [RuleEvidence] = []
            for p in part {
                guard let data = try store.evidenceData(p.id) else { throw PTError("evidence of \(p.id) vanished") }
                batch.append(try JSONDecoder().decode(RuleEvidence.self, from: data))
            }
            try evBuilder.completeAppEvidence(&batch, placements: part.map { slice($0.evQ0, $0.evNQ) },
                                              annotations: annotations)
            evs += batch; evIDs += part.map(\.id)
            progress(ImportProgress(phase: "classify", done: evs.count, total: pending.count, message: "evidence"))
        }
        linkReciprocalTranslocations(&evs)
        try store.transaction {
            for (i, e) in evs.enumerated() {
                try store.putEvidence(evIDs[i], json: PTJSON.encode(e))
                let c = classify(e)
                try store.setReclassification(evIDs[i], class: c.cls, conclusion: c.conclusion, notes: c.notes,
                                              rulesVersion: c.rulesVersion)
            }
        }
        progress(ImportProgress(phase: "classify", done: evs.count, total: evs.count, message: "classified"))
        evs = []
        mark("classify")

        // ---- meta, tree, legacy reviews ----------------------------------------------------------------------
        try check()
        progress(ImportProgress(phase: "finish", done: 0, total: 1, message: "tree, reviews"))
        var colonies = DocumentTree.runColonies(runDir: runDir, patient: folder.patient)
        if colonies.isEmpty { colonies = Set(store.locusRows().flatMap(\.carriers)) }
        let tree: DocumentTree.TreeMatch?
        if let f = options.treeFile {
            guard let t = DocumentTree.tips(of: f) else { throw PTError("not a Newick tree: \(f.path)") }
            tree = DocumentTree.TreeMatch(url: f, tips: t.count, matched: t.filter { colonies.contains($0) }.count, how: "")
        } else {
            tree = DocumentTree.findTree(patient: folder.patient, runDir: runDir,
                                         patientsDirs: refs.treeDirs.map { URL(fileURLWithPath: $0) }, colonies: colonies)
        }
        let nCol = try nColonies(store)
        try store.transaction {
            try store.setMeta("genome_map_state", mapState)
            if let mapError { try store.setMeta("genome_map_error", mapError) }
            try store.setMeta("n_colonies", nCol.map(String.init))
            try store.setMeta("colonies_json", String(decoding: try PTJSON.encode(colonies.sorted()), as: UTF8.self))
            if let tree, let nwk = try? String(contentsOf: tree.url, encoding: .utf8) {
                try store.setMeta("tree_newick", nwk)
                try store.setMeta("tree_file", tree.url.path)
                try store.setMeta("tree_match", tree.how.isEmpty ? "tips \(tree.matched)/\(tree.tips)" : tree.how)
            }
            try DocumentTree.storeTP53(store, index: URL(fileURLWithPath: refs.tp53Index))
            try store.setMeta("annotation_classes",
                              String(decoding: try PTJSON.encode(store.runMeta().annotationClasses ?? []), as: UTF8.self))
            try store.setMeta("skipped_loci", String(decoding: try PTJSON.encode(skippedLoci), as: UTF8.self))
            try store.setMeta("minimap2_invocations", String(minimap2Invocations))
        }
        if options.importLegacyReviews {
            let legacy = runDir.appendingPathComponent(".review/\(folder.patient).reviews.sqlite")
            if FileManager.default.fileExists(atPath: legacy.path) { try store.importLegacyReviews(from: legacy) }
        }
        progress(ImportProgress(phase: "finish", done: 1, total: 1, message: "done"))
        mark("finish")
    }

    /// Colonies of the run (genotype columns): the largest n_colonies of the first loci.
    private func nColonies(_ store: DocumentStore) throws -> Int? {
        var best: Int? = nil
        for id in store.locusIDs().prefix(20) {
            if let d = try store.detail(id), let n = d.genotype.nColonies { best = max(best ?? 0, n) }
        }
        store.purgeCaches()
        return best
    }

    // MARK: - loci row (data.build_cache loci row + data._COLS list values)

    static func locusRow(_ raw: RawLocus, _ so: SomaticRow?) -> LocusRow {
        let a = raw.annotation
        let j = raw.joint ?? [:]
        func str(_ v: JSONValue?) -> String? {
            switch v { case .string(let s)?: return s; case .number?, .bool?: return v!.text; default: return nil }
        }
        func isInt(_ v: JSONValue?) -> Int? {
            if case .number(let n)? = v, n == n.rounded(), abs(n) < 9e15 { return Int(n) }
            return nil
        }
        var nCar: Int? = isInt(a["joint_n_carriers"]) ?? isInt(j["n_carriers"])
        if let s = so?.nCarriers { nCar = s }                  // COALESCE(s.n_carriers, l.n_carriers)
        var jb = str(a["joint_best"])
        if jb == nil || jb == "." { if raw.joint != nil { jb = str(j["best"]) } }
        var ts: Double? = nil
        if case .number(let n)? = a["tprt_score"] { ts = n }
        let somKind = so?.values["kind"].flatMap { $0 == .null ? nil : $0.text }
        return LocusRow(
            id: raw.id, ord: so?.row ?? raw.somaticIndex, annOrd: raw.index, contig: raw.contig, start: raw.start,
            end: raw.end, gap: raw.gap, kind: somKind ?? raw.kind, token: raw.oneSidedToken,
            class: str(a["class"]) ?? so?.elementClass, conclusion: str(a["conclusion"]) ?? so?.conclusion,
            element: str(a["element"]) ?? so?.element, tprtCall: str(a["tprt_call"]) ?? so?.tprtCall,
            tprtScore: ts ?? so?.tprtScore, jointBest: jb ?? so?.jointBest, nCarriers: nCar,
            carriers: (j["carriers"]?.array ?? []).compactMap { str($0) }, tier: so?.tier, tierNote: so?.tierNote,
            somatic: so?.values ?? raw.somatic)
    }
}

public enum Reclassifier {
    /// Re-runs PTRules over the stored evidence blobs and updates loci.re_*; `force` = also loci already at the
    /// current rules version.
    @discardableResult
    public static func reclassifyAll(store: DocumentStore, force: Bool = false,
                                     progress: (@Sendable (Int, Int) -> Void)? = nil) throws -> ReclassSummary {
        let ids = force ? store.locusIDs() : store.lociNeedingReclassification(rulesVersion: PTRules.rulesVersion)
        // the run-wide reciprocal-translocation link is stored in the evidence (set at import); re-link here so a
        // rules change that alters SV subtypes is reflected
        var evs: [RuleEvidence] = []
        var evIDs: [String] = []
        for id in store.locusIDs() {
            guard let data = try store.evidenceData(id) else { continue }
            evs.append(try JSONDecoder().decode(RuleEvidence.self, from: data)); evIDs.append(id)
        }
        // No discovery 2bit locally (GRCh38): give the balanced-breakpoint rule its hs1-space inputs (the site in
        // hs1 + hs1 windows around the clip remaps) where a document imported before that mode lacks them.
        var upgraded = Set<String>()
        let refs = RefConfig.default
        let asm = Assembly(rawValue: store.meta("assembly") ?? "")
        if let asm, asm != .hs1, !(refs.discoveryTwoBit(asm).map { FileManager.default.fileExists(atPath: $0) } ?? false),
           FileManager.default.fileExists(atPath: refs.hs1TwoBit), let g = try? TwoBit(path: refs.hs1TwoBit) {
            for i in evs.indices where evs[i].hs1Site == nil && evs[i].discoveryGenome == nil {
                guard let lift = try store.detail(evIDs[i])?.lift, lift.ok, lift.strand == "+",
                      let c = lift.contig, let s = lift.start, let en = lift.end else { continue }
                evs[i].hs1Site = Hs1Site(contig: c, start: s, end: en)
                let ws = evs[i].refQueries().map {
                    RefWindow(contig: $0.contig, start: $0.start, end: $0.end,
                              seq: RuleEvidenceBuilder.fetch(g, $0.contig, $0.start, $0.end))
                }
                evs[i].discoveryGenome = DiscoveryGenome(windows: ws, source: .app)
                upgraded.insert(evIDs[i])
            }
        }
        linkReciprocalTranslocations(&evs)
        let want = Set(ids).union(upgraded)
        var s = ReclassSummary()
        s.rulesVersion = PTRules.rulesVersion
        try store.transaction {
            var n = 0
            for (i, e) in evs.enumerated() where want.contains(evIDs[i]) {
                if upgraded.contains(evIDs[i]) { try store.putEvidence(evIDs[i], json: PTJSON.encode(e)) }
                let c = classify(e)
                try store.setReclassification(evIDs[i], class: c.cls, conclusion: c.conclusion, notes: c.notes,
                                              rulesVersion: c.rulesVersion)
                n += 1
                progress?(n, want.count)
            }
        }
        for r in store.locusRows() where LocusID.locusOK(r.id) {
            s.total += 1
            if let rc = r.reClass, rc != r.class { s.changed += 1 }
        }
        return s
    }
}
