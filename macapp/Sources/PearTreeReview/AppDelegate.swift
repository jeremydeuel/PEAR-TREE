// AppKit lifecycle: menus, welcome window, settings, open / import, memory pressure.
import AppKit
import SwiftUI
import UniformTypeIdentifiers
import PTGenome

/// Persisted app settings (UserDefaults).
enum AppSettings {
    static var refConfig: RefConfig {
        get {
            guard let d = UserDefaults.standard.data(forKey: "refConfig"),
                  let c = try? JSONDecoder().decode(RefConfig.self, from: d) else { return .default }
            return c
        }
        set { UserDefaults.standard.set(try? JSONEncoder().encode(newValue), forKey: "refConfig") }
    }
    static var threads: Int {
        get { let v = UserDefaults.standard.integer(forKey: "importThreads"); return v > 0 ? v : max(2, ProcessInfo.processInfo.activeProcessorCount - 2) }
        set { UserDefaults.standard.set(newValue, forKey: "importThreads") }
    }
    static var genomeMap: Bool {
        get { UserDefaults.standard.object(forKey: "genomeMap") as? Bool ?? true }
        set { UserDefaults.standard.set(newValue, forKey: "genomeMap") }
    }
    static var importLegacyReviews: Bool {
        get { UserDefaults.standard.object(forKey: "importLegacyReviews") as? Bool ?? true }
        set { UserDefaults.standard.set(newValue, forKey: "importLegacyReviews") }
    }
    /// The bundled RTE library (Contents/Resources/rte_library), else the configured path.
    static var rteLibrary: URL {
        if let r = Bundle.main.resourceURL?.appendingPathComponent("rte_library"),
           FileManager.default.fileExists(atPath: r.appendingPathComponent("consensus.fa").path) { return r }
        return URL(fileURLWithPath: refConfig.rteLibrary)
    }
}

let peartreeType = UTType(filenameExtension: "peartree") ?? .data

@MainActor
final class AppDelegate: NSObject, NSApplicationDelegate {
    private var welcome: NSWindow?
    private var settings: NSWindow?
    private var pressure: DispatchSourceMemoryPressure?

    func applicationWillFinishLaunching(_ n: Notification) {
        _ = DocController()          // the first NSDocumentController instance becomes the shared one
        NSApp.mainMenu = buildMenu()
    }

    func applicationDidFinishLaunching(_ n: Notification) {
        let src = DispatchSource.makeMemoryPressureSource(eventMask: [.warning, .critical], queue: .main)
        src.setEventHandler {
            MainActor.assumeIsolated {
                for d in NSDocumentController.shared.documents { (d as? TreeDocument)?.model?.purgeCaches() }
                dlog("memory pressure: caches purged")
            }
        }
        src.resume()
        pressure = src

        DebugDriver.shared.configure(CommandLine.arguments)
        // documents named on the command line (not the output of `--import <run> <out>`)
        var files: [String] = []
        let args = CommandLine.arguments
        var i = 1
        while i < args.count {
            if args[i] == "--import" { i += 3; continue }
            if args[i].hasSuffix(".peartree") { files.append(args[i]) }
            i += 1
        }
        for f in files { open(URL(fileURLWithPath: f)) }
        DispatchQueue.main.asyncAfter(deadline: .now() + 0.6) { [weak self] in
            if NSDocumentController.shared.documents.isEmpty && files.isEmpty { self?.showWelcome(nil) }
        }
        NSApp.activate(ignoringOtherApps: true)
    }

    func applicationShouldOpenUntitledFile(_ sender: NSApplication) -> Bool { false }
    func applicationShouldTerminateAfterLastWindowClosed(_ sender: NSApplication) -> Bool { false }
    func applicationShouldHandleReopen(_ sender: NSApplication, hasVisibleWindows flag: Bool) -> Bool {
        if !flag { showWelcome(nil) }
        return true
    }
    /// AppKit also hands us every non-flag launch argument (e.g. the value of `--window-size`): keep documents only.
    func application(_ app: NSApplication, open urls: [URL]) {
        for u in urls where u.pathExtension == "peartree" { open(u) }
    }

    func open(_ url: URL) {
        NSDocumentController.shared.openDocument(withContentsOf: url, display: true) { [weak self] doc, _, err in
            if let err { dlog("open failed: \(err)"); NSAlert(error: err).runModal() } else if doc != nil { self?.welcome?.close() }
        }
    }

    // MARK: actions

    @objc func openPearTree(_ s: Any?) {
        let p = NSOpenPanel()
        p.allowedContentTypes = [peartreeType]
        p.allowsMultipleSelection = true
        p.message = "Open PEAR-TREE review documents (.peartree)"
        guard p.runModal() == .OK else { return }
        for u in p.urls { open(u) }
    }

    @objc func importRunFolder(_ s: Any?) { ImportCoordinator.shared.start() }

    @objc func showWelcome(_ s: Any?) {
        if welcome == nil {
            let w = NSWindow(contentViewController: NSHostingController(rootView: WelcomeView(
                importAction: { [weak self] in self?.importRunFolder(nil) },
                openAction: { [weak self] in self?.openPearTree(nil) },
                openURL: { [weak self] u in self?.open(u) })))
            w.title = "PEAR-TREE Review"
            w.styleMask = [.titled, .closable, .fullSizeContentView]
            w.titlebarAppearsTransparent = true
            w.isReleasedWhenClosed = false
            w.center()
            welcome = w
        }
        welcome?.makeKeyAndOrderFront(nil)
    }

    @objc func showSettings(_ s: Any?) {
        if settings == nil {
            let w = NSWindow(contentViewController: NSHostingController(rootView: SettingsView()))
            w.title = "Settings"
            w.styleMask = [.titled, .closable, .resizable]
            w.isReleasedWhenClosed = false
            w.center()
            settings = w
        }
        settings?.makeKeyAndOrderFront(nil)
    }

    // MARK: menu

    private func buildMenu() -> NSMenu {
        let main = NSMenu()
        func item(_ t: String, _ a: Selector?, _ k: String = "", _ mods: NSEvent.ModifierFlags = .command, target: AnyObject? = nil) -> NSMenuItem {
            let i = NSMenuItem(title: t, action: a, keyEquivalent: k)
            i.keyEquivalentModifierMask = mods
            i.target = target
            return i
        }
        func sub(_ title: String, _ items: [NSMenuItem]) -> NSMenuItem {
            let m = NSMenu(title: title)
            items.forEach(m.addItem)
            let i = NSMenuItem(title: title, action: nil, keyEquivalent: "")
            i.submenu = m
            main.addItem(i)
            return i
        }
        let name = "PEAR-TREE Review"
        _ = sub(name, [
            item("About \(name)", #selector(NSApplication.orderFrontStandardAboutPanel(_:))),
            .separator(),
            item("Settings…", #selector(showSettings(_:)), ",", target: self),
            .separator(),
            item("Hide \(name)", #selector(NSApplication.hide(_:)), "h"),
            item("Hide Others", #selector(NSApplication.hideOtherApplications(_:)), "h", [.command, .option]),
            item("Show All", #selector(NSApplication.unhideAllApplications(_:))),
            .separator(),
            item("Quit \(name)", #selector(NSApplication.terminate(_:)), "q"),
        ])
        let recent = NSMenu(title: "Open Recent")
        recent.addItem(item("Clear Menu", #selector(NSDocumentController.clearRecentDocuments(_:))))
        let recentItem = NSMenuItem(title: "Open Recent", action: nil, keyEquivalent: "")
        recentItem.submenu = recent
        _ = sub("File", [
            item("Import Run Folder…", #selector(importRunFolder(_:)), "i", target: self),
            item("New (Import Run Folder…)", #selector(importRunFolder(_:)), "n", target: self),
            item("Open…", #selector(openPearTree(_:)), "o", target: self),
            recentItem,
            item("Welcome Window", #selector(showWelcome(_:)), "", target: self),
            .separator(),
            item("Close", #selector(NSWindow.performClose(_:)), "w"),
            .separator(),
            item("Export Reviews…", #selector(DocWindowController.exportReviews(_:)), "e"),
            item("Choose Tree File…", #selector(DocWindowController.chooseTreeFile(_:)), "t", [.command, .shift]),
            item("Re-classify All Loci", #selector(DocWindowController.reclassifyDocument(_:)), "r", [.command, .shift]),
        ])
        _ = sub("Edit", [
            item("Undo", Selector(("undo:")), "z"), item("Redo", Selector(("redo:")), "z", [.command, .shift]),
            .separator(),
            item("Cut", #selector(NSText.cut(_:)), "x"), item("Copy", #selector(NSText.copy(_:)), "c"),
            item("Paste", #selector(NSText.paste(_:)), "v"), item("Select All", #selector(NSText.selectAll(_:)), "a"),
        ])
        _ = sub("View", [
            item("Go to Reconstruction", #selector(DocWindowController.setModeReconstruct(_:)), "1"),
            item("Go to Site and Clips", #selector(DocWindowController.setModeLocus(_:)), "2"),
            item("Go to Tree", #selector(DocWindowController.setModeTree(_:)), "3"),
            .separator(),
            item("Next Locus", #selector(DocWindowController.nextLocus(_:)), "]"),
            item("Previous Locus", #selector(DocWindowController.prevLocus(_:)), "["),
            .separator(),
            item("Toggle Sidebar", #selector(NSSplitViewController.toggleSidebar(_:)), "s", [.command, .control]),
            item("Enter Full Screen", #selector(NSWindow.toggleFullScreen(_:)), "f", [.command, .control]),
        ])
        let win = sub("Window", [
            item("Minimize", #selector(NSWindow.performMiniaturize(_:)), "m"),
            item("Zoom", #selector(NSWindow.performZoom(_:))),
            .separator(),
            item("Bring All to Front", #selector(NSApplication.arrangeInFront(_:))),
        ])
        NSApp.windowsMenu = win.submenu
        _ = sub("Help", [item("Keyboard Shortcuts", #selector(DocWindowController.showKeys(_:)), "?")])
        return main
    }
}

// MARK: - welcome

struct WelcomeView: View {
    var importAction: () -> Void
    var openAction: () -> Void
    var openURL: (URL) -> Void
    var body: some View {
        let recents = NSDocumentController.shared.recentDocumentURLs
        VStack(alignment: .leading, spacing: 14) {
            HStack(spacing: 12) {
                if let p = Bundle.main.url(forResource: "peartree_logo", withExtension: "png"), let img = NSImage(contentsOf: p) {
                    Image(nsImage: img).resizable().scaledToFit().frame(width: 54, height: 54)
                } else {
                    Image(systemName: "leaf.fill").font(.system(size: 40)).foregroundStyle(.green)
                }
                VStack(alignment: .leading) {
                    Text("PEAR-TREE Review").font(.title.bold())
                    Text("Somatic retrotransposon insertions on a patient tree").foregroundStyle(.secondary)
                }
            }
            HStack {
                Button("Import Run Folder…", action: importAction).keyboardShortcut("i").controlSize(.large)
                Button("Open Document…", action: openAction).keyboardShortcut("o").controlSize(.large)
            }
            Divider()
            Text("Recent documents").font(.headline)
            if recents.isEmpty {
                Text("none yet").foregroundStyle(.secondary)
            } else {
                ForEach(recents, id: \.self) { u in
                    Button { openURL(u) } label: {
                        HStack { Image(systemName: "doc"); Text(u.lastPathComponent); Text(u.deletingLastPathComponent().path).foregroundStyle(.secondary).lineLimit(1).truncationMode(.middle) }
                    }.buttonStyle(.link)
                }
            }
        }
        .padding(24).frame(width: 520, alignment: .leading)
    }
}

// MARK: - settings

struct SettingsView: View {
    @State private var cfg = AppSettings.refConfig
    @State private var threads = AppSettings.threads
    @State private var genomeMap = AppSettings.genomeMap
    @State private var legacy = AppSettings.importLegacyReviews
    @State private var issues: [String]? = nil

    var body: some View {
        Form {
            Section("Reference genome (hs1) and annotation") {
                path("hs1 2bit", $cfg.hs1TwoBit)
                path("GRCh38 → hs1 chain", $cfg.chainGRCh38)
                path("GRCh37 → hs1 chain", $cfg.chainGRCh37)
                path("RepeatMasker bed.gz", $cfg.rmskBed)
                path("transcripts bed.gz", $cfg.transcriptsBed)
                path("minimap2 index (.mmi)", $cfg.mmi)
                path("hg19 2bit (optional)", $cfg.hg19TwoBit)
                path("hg38 2bit (optional)", Binding(get: { cfg.hg38TwoBit ?? "" }, set: { cfg.hg38TwoBit = $0.isEmpty ? nil : $0 }))
                path("RTE library", $cfg.rteLibrary)
                path("TP53 clade index", $cfg.tp53Index)
                path("tree folders (comma-separated)", Binding(get: { cfg.treeDirs.joined(separator: ", ") },
                                                               set: { cfg.treeDirs = $0.split(separator: ",").map { $0.trimmingCharacters(in: .whitespaces) }.filter { !$0.isEmpty } }))
            }
            Section("Tools (empty = found on PATH / Homebrew)") {
                path("samtools", Binding(get: { cfg.samtoolsPath ?? "" }, set: { cfg.samtoolsPath = $0.isEmpty ? nil : $0 }))
                path("tabix", Binding(get: { cfg.tabixPath ?? "" }, set: { cfg.tabixPath = $0.isEmpty ? nil : $0 }))
                path("minimap2", Binding(get: { cfg.minimap2Path ?? "" }, set: { cfg.minimap2Path = $0.isEmpty ? nil : $0 }))
                path("unzip", Binding(get: { cfg.unzipPath ?? "" }, set: { cfg.unzipPath = $0.isEmpty ? nil : $0 }))
            }
            Section("Import") {
                Stepper("worker threads: \(threads)", value: $threads, in: 1...max(2, ProcessInfo.processInfo.activeProcessorCount))
                Toggle("genome-wide read placement (minimap2, ~9 GB while importing)", isOn: $genomeMap)
                Toggle("copy old Flask-app reviews (<run>/.review/<P>.reviews.sqlite)", isOn: $legacy)
            }
            Section {
                HStack {
                    Button("Validate") { issues = cfg.validate() }
                    Button("Restore Defaults") { cfg = .default; issues = nil }
                    Spacer()
                }
                if let issues {
                    if issues.isEmpty { Label("everything is in place", systemImage: "checkmark.circle").foregroundStyle(.green) }
                    ForEach(issues, id: \.self) { i in
                        Label(i, systemImage: i.hasSuffix("(optional)") ? "info.circle" : "exclamationmark.triangle")
                            .foregroundStyle(i.hasSuffix("(optional)") ? Color.secondary : Color(P.bad)).font(.system(size: 11.5))
                    }
                }
            }
        }
        .formStyle(.grouped)
        .frame(width: 680, height: 720)
        .onChange(of: cfg) { _, v in AppSettings.refConfig = v; issues = nil }
        .onChange(of: threads) { _, v in AppSettings.threads = v }
        .onChange(of: genomeMap) { _, v in AppSettings.genomeMap = v }
        .onChange(of: legacy) { _, v in AppSettings.importLegacyReviews = v }
    }

    private func path(_ label: String, _ b: Binding<String>) -> some View {
        HStack {
            TextField(label, text: b).font(.system(size: 11.5, design: .monospaced))
            Button { choose(b) } label: { Image(systemName: "folder") }.buttonStyle(.borderless).help("choose…")
        }
    }
    private func choose(_ b: Binding<String>) {
        let p = NSOpenPanel()
        p.canChooseDirectories = true; p.canChooseFiles = true
        if !b.wrappedValue.isEmpty { p.directoryURL = URL(fileURLWithPath: b.wrappedValue).deletingLastPathComponent() }
        if p.runModal() == .OK, let u = p.url { b.wrappedValue = u.path }
    }
}
