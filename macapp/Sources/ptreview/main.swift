// ptreview — command-line front end of the native review app (import / dump / reclassify / export).
//
//   ptreview import <runDir|U.review.zip> <out.peartree> [--no-genome-map] [--threads N] [--rte-library DIR] [--no-legacy-reviews]
//   ptreview info <doc>
//   ptreview dump locus|reconstruct|tree|loci|evidence <doc> [id]   (no id: all loci) [--verdicts TP,pending,unsure,FP] [--pretty]
//   ptreview dump svpairs <doc>     balanced SVs whose two breakpoints are both loci in the same tips (TSV)
//   ptreview reclassify <doc> [--force]
//   ptreview ltr-scan <doc> [--rte-library DIR]
//   ptreview export-reviews <doc>
import Foundation
import PTBase
import PTModels
import PTAlign
import PTStore
import PTLocus
import PTRules
import PTTree
import PTReconstruct

func fail(_ msg: String, code: Int32 = 1) -> Never {
    FileHandle.standardError.write(Data("ptreview: \(msg)\n".utf8))
    exit(code)
}

let usage = """
usage:
  ptreview import <runDir|U.review.zip> <out.peartree> [--no-genome-map] [--threads N] [--rte-library DIR] [--no-legacy-reviews] [--tree FILE]
      (a .review.zip from cluster/review_bundle.sh is unpacked to a temp folder; its bundled tree is used unless --tree)
  ptreview attach-tree <doc> <tree> | detach-tree <doc>
  ptreview info <doc>
  ptreview dump locus|reconstruct|tree|loci|evidence <doc> [id]   (no id: all loci) [--verdicts TP,pending,unsure,FP] [--pretty]
  ptreview dump svpairs <doc>
  ptreview reclassify <doc> [--force]
  ptreview ltr-scan <doc> [--rte-library DIR]   (retroviral LTR models over the stored insert contigs)
  ptreview export-reviews <doc>
"""

var args = Array(CommandLine.arguments.dropFirst())
func flag(_ name: String) -> Bool {
    if let i = args.firstIndex(of: name) { args.remove(at: i); return true }
    return false
}
func option(_ name: String) -> String? {
    guard let i = args.firstIndex(of: name) else { return nil }
    guard i + 1 < args.count else { fail("\(name) needs a value") }
    let v = args[i + 1]
    args.removeSubrange(i...(i + 1))
    return v
}

let pretty = flag("--pretty")
func emit<T: Encodable>(_ v: T) {
    let e = PTJSON.encoder
    if pretty { e.outputFormatting = [.sortedKeys, .prettyPrinted] }
    do {
        FileHandle.standardOutput.write(try e.encode(v))
        FileHandle.standardOutput.write(Data("\n".utf8))
    } catch { fail("encode: \(error)") }
}

/// RTE library: Contents/Resources/rte_library next to the executable (inside the .app), else the worktree's.
func defaultRteLibrary() -> URL {
    let exe = URL(fileURLWithPath: CommandLine.arguments[0]).resolvingSymlinksInPath()
    let bundled = exe.deletingLastPathComponent().deletingLastPathComponent()
        .appendingPathComponent("Resources/rte_library")
    if FileManager.default.fileExists(atPath: bundled.appendingPathComponent("consensus.fa").path) { return bundled }
    return URL(fileURLWithPath: "/Users/jeremy/Documents/PEAR_TREE-macapp/resources/rte_library")
}

func openDoc(_ path: String, readOnly: Bool = true) -> DocumentStore {
    do { return try DocumentStore.open(at: URL(fileURLWithPath: path), readOnly: readOnly) }
    catch { fail("\(error)") }
}

final class CancelFlag: @unchecked Sendable {
    private let l = NSLock(); private var v = false
    func set() { l.lock(); v = true; l.unlock() }
    var value: Bool { l.lock(); defer { l.unlock() }; return v }
}

final class PhaseLog: @unchecked Sendable {
    private let l = NSLock(); private var last = ""; private var lastT = Date.distantPast
    func log(_ p: ImportProgress) {
        l.lock(); defer { l.unlock() }
        let now = Date()
        if p.phase != last || now.timeIntervalSince(lastT) > 2 || p.done == p.total {
            FileHandle.standardError.write(Data("[\(p.phase)] \(p.done)/\(p.total) \(p.message)\n".utf8))
            last = p.phase; lastT = now
        }
    }
}

guard let cmd = args.first else { print(usage); exit(2) }
args.removeFirst()

switch cmd {
case "import":
    let noMap = flag("--no-genome-map")
    let noLegacy = flag("--no-legacy-reviews")
    let threads = option("--threads").map { Int($0) ?? 0 }
    let treeFile = option("--tree").map { URL(fileURLWithPath: $0) }
    let lib = option("--rte-library").map { URL(fileURLWithPath: $0) } ?? defaultRteLibrary()
    guard args.count == 2 else { fail("import needs <runDir|U.review.zip> <out.peartree>\n\(usage)") }
    var opts = ImportOptions(rteLibrary: lib, genomeMap: !noMap, importLegacyReviews: !noLegacy)
    if let threads, threads > 0 { opts.threads = threads }
    let source: RunSource
    do { source = try RunSource(URL(fileURLWithPath: args[0]), unzip: opts.refs.unzip) } catch { fail("\(error)") }
    func failImport(_ m: String, code: Int32 = 1) -> Never { source.cleanup(); fail(m, code: code) }
    opts.treeFile = treeFile ?? source.bundledTree
    if source.isBundle {
        FileHandle.standardError.write(Data("bundle: \(source.runDir.lastPathComponent), tree \(opts.treeFile?.lastPathComponent ?? "none")\n".utf8))
    }
    let pipe = ImportPipeline(runDir: source.runDir, output: URL(fileURLWithPath: args[1]), options: opts)
    let pre = pipe.preflight()
    if !pre.isEmpty {
        for p in pre { FileHandle.standardError.write(Data("preflight: \(p)\n".utf8)) }
        failImport("preflight failed")
    }
    // SIGINT -> cancel (partial output removed)
    signal(SIGINT, SIG_IGN)
    let cancelFlag = CancelFlag()
    let src = DispatchSource.makeSignalSource(signal: SIGINT, queue: .global())
    src.setEventHandler { cancelFlag.set(); FileHandle.standardError.write(Data("\ncancelling…\n".utf8)) }
    src.resume()
    let t0 = Date()
    let phaseLog = PhaseLog()
    do {
        try pipe.run(progress: { p in phaseLog.log(p) }, isCancelled: { cancelFlag.value })
        try source.stamp(document: URL(fileURLWithPath: args[1]), usedTree: opts.treeFile)
    } catch is ImportCancelled {
        failImport("cancelled (no output written)", code: 130)
    } catch { failImport("import failed: \(error)") }
    source.cleanup()
    var report: [String: JSONValue] = [
        "output": .string(args[1]), "seconds": .number((Date().timeIntervalSince(t0) * 100).rounded() / 100),
        "minimap2_invocations": .number(Double(pipe.minimap2Invocations)),
        "skipped_loci": .array(pipe.skippedLoci.map { .string($0) }),
    ]
    var phases: [String: JSONValue] = [:]
    for (k, v) in pipe.phaseSeconds { phases[k] = .number((v * 100).rounded() / 100) }
    report["phase_seconds"] = .object(phases)
    if let a = try? FileManager.default.attributesOfItem(atPath: args[1]), let n = a[.size] as? NSNumber {
        report["bytes"] = .number(n.doubleValue)
    }
    emit(report)

case "info":
    guard args.count == 1 else { fail(usage) }
    let s = openDoc(args[0])
    var m = s.allMeta()
    m["tree_newick"] = m["tree_newick"].map { "(\($0.count) chars)" }
    let rows = s.locusRows().filter { LocusID.locusOK($0.id) }
    var out: [String: JSONValue] = ["meta": .object(m.mapValues { .string($0) })]
    out["n_loci"] = .number(Double(rows.count))
    out["n_reviewed"] = .number(Double(s.nReviewed()))
    out["n_detail"] = .number(Double(rows.filter { s.hasBlob($0.id, kind: .detail) }.count))
    out["n_reconstruct"] = .number(Double(rows.filter { s.hasBlob($0.id, kind: .reconstruct) }.count))
    out["n_evidence"] = .number(Double(rows.filter { s.hasBlob($0.id, kind: .evidence) }.count))
    out["n_reclassified_changed"] = .number(Double(rows.filter { $0.reClass != nil && $0.reClass != $0.class }.count))
    if let a = try? FileManager.default.attributesOfItem(atPath: args[0]), let n = a[.size] as? NSNumber {
        out["bytes"] = .number(n.doubleValue)
    }
    emit(out)

case "ltr-scan":
    // Re-runs the LTR overlay (vector provirus / HERV-K HML-2) over the junction contigs the document
    // already holds, so a document imported before a model change can be checked without re-importing.
    let scanLib = option("--rte-library").map { URL(fileURLWithPath: $0) } ?? defaultRteLibrary()
    guard args.count == 1 else { fail("ltr-scan needs <doc>\n\(usage)") }
    let scanner: LtrScanner
    do {
        let s = openDoc(args[0])
        let sp = RteSpecies.of(assembly: s.meta("assembly") ?? "") ?? .human
        scanner = try LtrScanner(libDir: scanLib, species: sp)
    } catch { fail("\(error)") }
    if scanner.isEmpty { fail("no ltr_models.fa in \(scanLib.path)") }
    do {
        let s = openDoc(args[0])
        struct Row: Encodable { var id: String; var pipeline_class: String?; var ltr: ReconLtr? }
        var rows: [Row] = []
        var byModel: [String: Int] = [:], byClass: [String: Int] = [:]
        for i in s.summaries().map(\.id) {
            guard let r = try s.reconstruction(i) else { continue }
            let hit = scanner.scan([r.contigs?.rInsert, r.contigs?.lInsert].compactMap { $0 },
                                   beating: LtrScanner.elementAligned(r))
            if let h = hit {
                byModel[h.name, default: 0] += 1
                byClass[r.annotationClass ?? "(none)", default: 0] += 1
            }
            rows.append(Row(id: i, pipeline_class: r.annotationClass, ltr: hit))
            s.purgeCaches()
        }
        struct Out: Encodable {
            var models: [String]; var n_loci: Int; var n_with_ltr: Int
            var by_model: [String: Int]; var by_pipeline_class: [String: Int]; var rows: [Row]
        }
        emit(Out(models: scanner.names, n_loci: rows.count, n_with_ltr: rows.filter { $0.ltr != nil }.count,
                 by_model: byModel, by_pipeline_class: byClass, rows: rows))
    } catch { fail("\(error)") }

case "dump":
    let verdicts = option("--verdicts").map { $0.split(separator: ",").map(String.init) } ?? ["TP"]
    guard args.count >= 2 else { fail(usage) }
    let what = args[0]
    let s = openDoc(args[1])
    let id = args.count >= 3 ? args[2] : nil
    switch what {
    case "locus":     // no id: {id: LOCUS JSON} of every locus
        do {
            if let id {
                guard let d = try s.displayDetail(id) else { fail("no locus \(id)") }
                emit(d)
            } else {
                var all: [String: LocusDetail] = [:]
                for i in s.summaries().map(\.id) { if let d = try s.displayDetail(i) { all[i] = d }; s.purgeCaches() }
                emit(all)
            }
        } catch { fail("\(error)") }
    case "reconstruct":
        do {
            if let id {
                guard let r = try s.displayReconstruction(id) else { fail("no reconstruction for \(id)") }
                emit(r)
            } else {
                var all: [String: Reconstruction] = [:]
                for i in s.summaries().map(\.id) { if let r = try s.displayReconstruction(i) { all[i] = r }; s.purgeCaches() }
                emit(all)
            }
        } catch { fail("\(error)") }
    case "tree":
        do { emit(try DocumentTree.build(store: s, verdicts: verdicts)) } catch { fail("\(error)") }
    case "loci":
        // the Python GET api/loci shape (native extensions re_class / re_conclusion / ord dropped)
        let rows = s.summaries().map { r -> LocusSummary in
            var x = r; x.reClass = nil; x.reConclusion = nil; x.ord = nil; return x
        }
        struct Loci: Encodable { var total: Int; var rows: [LocusSummary] }
        emit(Loci(total: rows.count, rows: rows))
    case "svpairs":   // balanced SVs proven by both breakpoints: kind, name, the two loci, span, tips (TSV)
        for p in s.balancedSVPairs() {
            print([p.kind.rawValue, p.name, p.a.id, p.b.id, p.span.map(String.init) ?? "", String(p.sharedCarriers.count),
                   (p.onlyA + p.onlyB).isEmpty ? "" : "not at both: " + (p.onlyA + p.onlyB).joined(separator: ",")].joined(separator: "\t"))
        }
    case "evidence":
        struct Out: Encodable {
            var id: String; var pipeline_class: String?; var pipeline_conclusion: String?
            var classification: Classification; var evidence: RuleEvidence
        }
        let ids = id.map { [$0] } ?? s.locusIDs()
        var outs: [Out] = []
        for i in ids {
            guard let data = try? s.evidenceData(i), let e = try? JSONDecoder().decode(RuleEvidence.self, from: data) else { continue }
            let r = s.locusRow(i)
            outs.append(Out(id: i, pipeline_class: r?.class, pipeline_conclusion: r?.conclusion, classification: classify(e),
                            evidence: e))
        }
        if let id { if let o = outs.first { emit(o) } else { fail("no evidence for \(id)") } } else { emit(outs) }
    default: fail("unknown dump kind \(what)\n\(usage)")
    }

case "reclassify":
    let force = flag("--force")
    guard args.count == 1 else { fail(usage) }
    let s = openDoc(args[0], readOnly: false)
    do { emit(try Reclassifier.reclassifyAll(store: s, force: force)) } catch { fail("\(error)") }

case "attach-tree":
    guard args.count == 2 else { fail(usage) }
    let s = openDoc(args[0], readOnly: false)
    do {
        let r = try DocumentTree.attachTree(store: s, treeURL: URL(fileURLWithPath: args[1]))
        emit(["tips": r.tips, "matched": r.matched])
    } catch { fail("\(error)") }

case "detach-tree":
    guard args.count == 1 else { fail(usage) }
    do { try DocumentTree.detachTree(store: openDoc(args[0], readOnly: false)) } catch { fail("\(error)") }

case "export-reviews":
    guard args.count == 1 else { fail(usage) }
    FileHandle.standardOutput.write(Data(openDoc(args[0]).exportReviewsTSV().utf8))

default:
    print(usage); exit(2)
}
