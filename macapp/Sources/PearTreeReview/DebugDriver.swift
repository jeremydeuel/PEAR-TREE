// Scriptable launch options (screenshots, memory checks):
//   --locus <id>                select a locus once the document is open
//   --mode locus|reconstruct|tree
//   --scroll-to <anchor>        grp-site | grp-R | grp-L | grp-other | rc-summary | rc-reads | rc-bases | rc-pairs …
//   --window-size <W>x<H>       resize the document window
//   --appearance light|dark
//   --print-window-id           log the CGWindowID (for `screencapture -l`)
//   --snapshot <png> [--snapshot-delay s]   write a PNG of the document window and continue
//   --reclassify                run Re-classify (Reclassifier.reclassifyAll) on open
//   --tree-verdicts TP,pending,unsure,FP
//   --import <runDir> <out.peartree> [--no-genome-map] [--quit-after-import]   import via ImportCoordinator (no panels)
//   --detach-tree / --attach-tree <file>   (File ▸ Choose Tree File… without the panel)
//   --walk                      step through every locus of the list, log RSS before / after
//   --close-after-walk          then close the document and log RSS + whether the store was deallocated
//   --quit-after <s>            terminate s seconds after the document opened (or after the walk)
//   --show-tree-after <s>       press "Patient tree" (DocumentModel.showTree) s seconds after the document opened
import AppKit
import PTModels

@MainActor
final class DebugDriver {
    static let shared = DebugDriver()
    private var opts: [String: String] = [:]
    private var flags = Set<String>()
    private var handled = false

    func configure(_ args: [String]) {
        var i = 1
        let valued: Set<String> = ["--attach-tree", "--tree-verdicts", "--locus", "--mode", "--read", "--scroll-to", "--window-size", "--appearance", "--snapshot",
                                   "--snapshot-delay", "--quit-after", "--show-tree-after"]
        while i < args.count {
            let a = args[i]
            if valued.contains(a), i + 1 < args.count { opts[a] = args[i + 1]; i += 2; continue }
            if a.hasPrefix("--") { flags.insert(a) }
            i += 1
        }
        if let i = args.firstIndex(of: "--import"), i + 2 < args.count {
            let run = URL(fileURLWithPath: args[i + 1]), out = URL(fileURLWithPath: args[i + 2])
            let quit = flags.contains("--quit-after-import")
            DispatchQueue.main.async {
                ImportCoordinator.shared.startNonInteractive(runDir: run, output: out,
                                                             genomeMap: self.flags.contains("--no-genome-map") ? false : nil,
                                                             quitWhenDone: quit)
            }
        }
        if let ap = opts["--appearance"] { NSApp.appearance = NSAppearance(named: ap == "dark" ? .darkAqua : .aqua) }
    }

    func documentOpened(_ doc: TreeDocument) {
        guard !handled, let m = doc.model else { return }
        handled = true
        DispatchQueue.main.asyncAfter(deadline: .now() + 0.3) { [weak doc] in
            guard let doc, let m = doc.model, let w = doc.windowControllers.first?.window else { return }
            if let s = self.opts["--window-size"] {
                let p = s.split(separator: "x").compactMap { Double($0) }
                if p.count == 2 { w.setContentSize(NSSize(width: p[0], height: p[1])); w.center() }
            }
            if self.flags.contains("--reclassify") { m.reclassify() }
            if self.flags.contains("--detach-tree") { m.detachTree() }
            if let t = self.opts["--attach-tree"] { dlog("attach tree: " + m.attachTree(URL(fileURLWithPath: t))) }
            if self.flags.contains("--print-window-id") { dlog("window id \(w.windowNumber)") }
            if let tv = self.opts["--tree-verdicts"] { m.treeVerdicts = Set(tv.split(separator: ",").map(String.init)) }
            if let id = self.opts["--locus"] { m.select(id) }
            else if m.selectedID == nil, let first = m.summaries.first { m.select(first.id) }
            if let mode = self.opts["--mode"].flatMap(Mode.init(rawValue:)) {
                DispatchQueue.main.asyncAfter(deadline: .now() + 2.0) { m.jump(mode) }
            }
            if let r = self.opts["--read"].flatMap({ Int($0) }) {
                DispatchQueue.main.asyncAfter(deadline: .now() + 1.5) { m.selectedRead = r }
            }
            if let t = self.opts["--scroll-to"] {
                DispatchQueue.main.asyncAfter(deadline: .now() + 2.0) { m.scrollTarget = t }
            }
            if let s = self.opts["--show-tree-after"].flatMap(Double.init) {
                DispatchQueue.main.asyncAfter(deadline: .now() + s) { m.showTree() }
            }
            if let snap = self.opts["--snapshot"] {
                let delay = Double(self.opts["--snapshot-delay"] ?? "") ?? 3
                DispatchQueue.main.asyncAfter(deadline: .now() + delay) { Self.snapshot(w, to: snap) }
            }
            if self.flags.contains("--walk") {
                DispatchQueue.main.asyncAfter(deadline: .now() + 2) { self.walk(doc) }
            } else if let q = self.opts["--quit-after"].flatMap(Double.init) {
                DispatchQueue.main.asyncAfter(deadline: .now() + q) { NSApp.terminate(nil) }
            }
        }
        _ = m
    }

    static func snapshot(_ w: NSWindow, to path: String) {
        guard let v = w.contentView?.superview ?? w.contentView,
              let rep = v.bitmapImageRepForCachingDisplay(in: v.bounds) else { return }
        v.cacheDisplay(in: v.bounds, to: rep)
        if let png = rep.representation(using: .png, properties: [:]) {
            try? png.write(to: URL(fileURLWithPath: path))
            dlog("snapshot written to \(path)")
        }
    }

    private func walk(_ doc: TreeDocument) {
        guard let m = doc.model else { return }
        let ids = m.summaries.map(\.id)
        let before = memoryMB()
        dlog(String(format: "walk start: %d loci; RSS %.1f MB, footprint %.1f MB", ids.count, before.rss, before.footprint))
        var i = 0
        var peak = before.rss
        let t0 = Date()
        func step() {
            guard i < ids.count, let m = doc.model else { finish(); return }
            let id = ids[i]; i += 1
            m.onLoaded = { [weak doc] got in
                guard got == id else { return }
                doc?.windowControllers.first?.window?.subtitle = got
                DispatchQueue.main.asyncAfter(deadline: .now() + 0.12) {
                    peak = max(peak, memoryMB().rss)
                    step()
                }
            }
            m.select(id)
        }
        func finish() {
            let after = memoryMB()
            dlog(String(format: "walk end: %d loci in %.1f s; RSS %.1f MB (peak %.1f), footprint %.1f MB", ids.count,
                        Date().timeIntervalSince(t0), after.rss, peak, after.footprint))
            if self.flags.contains("--close-after-walk") {
                doc.close()
                DispatchQueue.main.asyncAfter(deadline: .now() + 3) {
                    let c = memoryMB()
                    dlog(String(format: "after close: RSS %.1f MB, footprint %.1f MB", c.rss, c.footprint))
                    if let q = self.opts["--quit-after"].flatMap(Double.init) {
                        DispatchQueue.main.asyncAfter(deadline: .now() + q) { NSApp.terminate(nil) }
                    }
                }
            } else if let q = self.opts["--quit-after"].flatMap(Double.init) {
                DispatchQueue.main.asyncAfter(deadline: .now() + q) { NSApp.terminate(nil) }
            }
        }
        step()
    }
}
