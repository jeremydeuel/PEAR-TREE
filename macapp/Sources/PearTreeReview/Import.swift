// File ▸ Import Run Folder…: choose a results folder, choose the output `<P>.peartree`, preflight, then run
// PTLocus.ImportPipeline on a background thread with a progress window (phase, counts, cancel). Imports are
// queued and run one at a time (never two minimap2 indexes at once); a finished import opens its document.
import AppKit
import SwiftUI
import Observation
import PTLocus

@MainActor
@Observable
final class ImportCoordinator {
    static let shared = ImportCoordinator()

    struct Job: Identifiable {
        let id = UUID()
        let runDir: URL
        let output: URL
        var name: String { output.lastPathComponent }
    }
    private(set) var queue: [Job] = []
    private(set) var current: Job?
    private(set) var phase = ""
    private(set) var done = 0
    private(set) var total = 0
    private(set) var message = ""
    private(set) var started: Date?
    private(set) var log: [String] = []
    @ObservationIgnored private let cancelFlag = CancelFlag()
    @ObservationIgnored private var window: NSWindow?

    final class CancelFlag: @unchecked Sendable {
        private let lock = NSLock(); private var v = false
        func set(_ x: Bool) { lock.lock(); v = x; lock.unlock() }
        var value: Bool { lock.lock(); defer { lock.unlock() }; return v }
    }

    private func options() -> ImportOptions {
        ImportOptions(refs: AppSettings.refConfig, rteLibrary: AppSettings.rteLibrary, threads: AppSettings.threads,
                      genomeMap: genomeMapOverride ?? AppSettings.genomeMap, importLegacyReviews: AppSettings.importLegacyReviews)
    }

    /// Folder -> output -> preflight -> enqueue.
    func start() {
        let op = NSOpenPanel()
        op.canChooseDirectories = true; op.canChooseFiles = false; op.allowsMultipleSelection = false
        op.message = "Choose a pipeline results folder (e.g. ~/Documents/hsc_results/PD49227)"
        op.prompt = "Choose Run Folder"
        guard op.runModal() == .OK, let run = op.url else { return }
        let sp = NSSavePanel()
        sp.allowedContentTypes = [peartreeType]
        sp.nameFieldStringValue = "\(run.lastPathComponent).peartree"
        sp.directoryURL = FileManager.default.urls(for: .documentDirectory, in: .userDomainMask).first
        sp.message = "Where to save the review document"
        guard sp.runModal() == .OK, var out = sp.url else { return }
        if out.pathExtension != "peartree" { out.appendPathExtension("peartree") }
        if NSDocumentController.shared.documents.contains(where: { $0.fileURL?.standardizedFileURL == out.standardizedFileURL }) {
            alert("\(out.lastPathComponent) is open", "Close the document before importing over it."); return
        }
        if queue.contains(where: { $0.output == out }) || current?.output == out {
            alert("Already queued", "\(out.lastPathComponent) is already being imported."); return
        }
        // the save panel already confirmed replacing an existing file (moved to the Trash below)
        let issues = ImportPipeline(runDir: run, output: out, options: options()).preflight().filter { !$0.hasPrefix("output exists") }
        if !issues.isEmpty {
            let a = NSAlert()
            a.messageText = "Import preflight: \(issues.count) problem\(issues.count == 1 ? "" : "s")"
            a.informativeText = issues.map { "• " + $0 }.joined(separator: "\n")
            a.addButton(withTitle: "Cancel")
            a.addButton(withTitle: "Import Anyway")
            if a.runModal() != .alertSecondButtonReturn { return }
        }
        if FileManager.default.fileExists(atPath: out.path) {
            // the save panel already asked to replace it: move the old file to the Trash (recoverable)
            do { try FileManager.default.trashItem(at: out, resultingItemURL: nil) }
            catch { alert("Cannot replace \(out.lastPathComponent)", "\(error)"); return }
        }
        queue.append(Job(runDir: run, output: out))
        showWindow()
        next()
    }

    @ObservationIgnored private var quitWhenDone = false
    @ObservationIgnored private var genomeMapOverride: Bool?

    /// Debug / scripting: the same queue, progress window and open-on-success, without panels. Preflight problems
    /// are logged; a memory problem (minimap2 needs ~9 GB) or a missing required item skips the import.
    func startNonInteractive(runDir run: URL, output out: URL, genomeMap: Bool?, quitWhenDone q: Bool) {
        genomeMapOverride = genomeMap
        quitWhenDone = q
        let issues = ImportPipeline(runDir: run, output: out, options: options()).preflight()
        for i in issues { dlog("import preflight: \(i)") }
        if !issues.isEmpty {
            dlog("import skipped (preflight)")
            if q { NSApp.terminate(nil) }
            return
        }
        queue.append(Job(runDir: run, output: out))
        showWindow()
        next()
    }

    func cancelCurrent() { cancelFlag.set(true); message = "cancelling…" }
    func remove(_ j: Job) { queue.removeAll { $0.id == j.id } }

    private func next() {
        guard current == nil, !queue.isEmpty else {
            if current == nil && queue.isEmpty { window?.close() }
            return
        }
        let job = queue.removeFirst()
        current = job
        phase = "preparing"; done = 0; total = 0; message = ""; started = Date()
        cancelFlag.set(false)
        let pipeline = ImportPipeline(runDir: job.runDir, output: job.output, options: options())
        let flag = cancelFlag
        let box = UncheckedBox(value: pipeline)
        Thread.detachNewThread { [weak self] in
            var err: Error?
            do {
                try box.value.run(progress: { p in
                    DispatchQueue.main.async { self?.progress(p) }
                }, isCancelled: { flag.value })
            } catch { err = error }
            let e = UncheckedBox(value: err)
            DispatchQueue.main.async { self?.finished(job, e.value) }
        }
    }

    @ObservationIgnored private var lastLogged = ""
    private func progress(_ p: ImportProgress) {
        if p.phase != lastLogged { dlog("import phase \(p.phase): \(p.message)"); lastLogged = p.phase }
        phase = p.phase; done = p.done; total = p.total; message = p.message
    }

    private func finished(_ job: Job, _ err: Error?) {
        current = nil
        let secs = Int(Date().timeIntervalSince(started ?? Date()))
        if let err {
            if err is ImportCancelled {
                log.append("\(job.name): cancelled")
            } else {
                log.append("\(job.name): FAILED — \(err)")
                dlog("import FAILED: \(err)")
                if quitWhenDone { NSApp.terminate(nil); return }
                alert("Import of \(job.runDir.lastPathComponent) failed", "\(err)")
            }
        } else {
            log.append("\(job.name): imported in \(secs) s")
            dlog("import done: \(job.output.path) in \(secs) s")
            let q = quitWhenDone
            NSDocumentController.shared.openDocument(withContentsOf: job.output, display: true) { _, _, e in
                if let e { dlog("open failed: \(e)"); if !q { NSAlert(error: e).runModal() } }
                if q { DispatchQueue.main.asyncAfter(deadline: .now() + 6) { NSApp.terminate(nil) } }
            }
        }
        next()
    }

    private func alert(_ t: String, _ s: String) {
        let a = NSAlert(); a.messageText = t; a.informativeText = s; a.runModal()
    }

    private func showWindow() {
        if window == nil {
            let w = NSPanel(contentViewController: NSHostingController(rootView: ImportProgressView(c: self)))
            w.title = "Import"
            w.styleMask = [.titled, .closable, .utilityWindow]
            w.isReleasedWhenClosed = false
            w.hidesOnDeactivate = false
            w.center()
            window = w
        }
        window?.makeKeyAndOrderFront(nil)
    }
}

struct ImportProgressView: View {
    @Bindable var c: ImportCoordinator
    var body: some View {
        VStack(alignment: .leading, spacing: 10) {
            if let j = c.current {
                Text("Importing \(j.runDir.lastPathComponent)").font(.headline)
                Text("→ \(j.output.path)").font(.system(size: 11)).foregroundStyle(.secondary).lineLimit(1).truncationMode(.middle)
                HStack {
                    Text(c.phase).font(.system(size: 12, weight: .semibold, design: .monospaced))
                    Spacer()
                    if c.total > 0 { Text("\(c.done) / \(c.total)").font(.system(size: 12, design: .monospaced)) }
                }
                if c.total > 0 { ProgressView(value: Double(c.done), total: Double(max(1, c.total))) } else { ProgressView().progressViewStyle(.linear) }
                Text(c.message).font(.system(size: 11.5)).foregroundStyle(.secondary).lineLimit(2)
                HStack { Spacer(); Button("Cancel") { c.cancelCurrent() } }
            } else {
                Text("No import running").foregroundStyle(.secondary)
            }
            if !c.queue.isEmpty {
                Divider()
                Text("Queued (\(c.queue.count))").font(.subheadline.bold())
                ForEach(c.queue) { j in
                    HStack { Text(j.name); Spacer(); Button("Remove") { c.remove(j) }.controlSize(.small) }
                }
            }
            if !c.log.isEmpty {
                Divider()
                ForEach(Array(c.log.suffix(5).enumerated()), id: \.offset) { _, l in Text(l).font(.system(size: 11)).foregroundStyle(.secondary) }
            }
        }
        .padding(16).frame(width: 460)
    }
}
