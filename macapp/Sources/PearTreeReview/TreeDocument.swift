// NSDocument = one tree (`<P>.peartree`), opened IN PLACE through PTStore.DocumentStore. No autosave, no
// versions, never dirty: verdicts are immediate SQLite transactions. Closing the window closes the store.
import AppKit
import SwiftUI
import PTStore

let documentUTI = "ch.deuel.peartree.review-document"

/// Resolves `.peartree` files even when the binary runs outside the .app bundle (no registered UTI).
final class DocController: NSDocumentController {
    override func typeForContents(of url: URL) throws -> String { documentUTI }
    override func documentClass(forType typeName: String) -> AnyClass? { TreeDocument.self }
    override var defaultType: String? { documentUTI }
    override var documentClassNames: [String] { [NSStringFromClass(TreeDocument.self)] }
    override func openDocument(withContentsOf url: URL, display: Bool,
                               completionHandler: @escaping (NSDocument?, Bool, Error?) -> Void) {
        guard url.pathExtension.lowercased() == "peartree" else {
            dlog("ignoring non-document \(url.path)")
            completionHandler(nil, false, nil)
            return
        }
        super.openDocument(withContentsOf: url, display: display, completionHandler: completionHandler)
    }
    override func presentError(_ error: Error) -> Bool {
        let e = error as NSError
        dlog("presentError: \(e.localizedDescription) \(e.domain) \(e.code) \(e.userInfo)")
        return super.presentError(error)
    }
    override func willPresentError(_ error: Error) -> Error {
        let e = error as NSError
        dlog("error: \(e.localizedDescription) \(e.domain) \(e.code) \(e.userInfo)")
        return error
    }
}

final class TreeDocument: NSDocument {
    private(set) var model: DocumentModel?
    private var store: DocumentStore?

    override class var autosavesInPlace: Bool { false }
    override class func canConcurrentlyReadDocuments(ofType typeName: String) -> Bool { false }
    override class var usesUbiquitousStorage: Bool { false }
    override var isDocumentEdited: Bool { false }
    override func updateChangeCount(_ change: NSDocument.ChangeType) {}
    override class var preservesVersions: Bool { false }

    override func read(from url: URL, ofType typeName: String) throws {
        store = try DocumentStore.open(at: url)
        dlog("opened \(url.path)")
    }
    override func data(ofType typeName: String) throws -> Data {
        throw NSError(domain: NSCocoaErrorDomain, code: NSFeatureUnsupportedError,
                      userInfo: [NSLocalizedDescriptionKey: "PEAR-TREE documents are saved continuously; there is nothing to save."])
    }
    override func writableTypes(for saveOperation: NSDocument.SaveOperationType) -> [String] { [] }
    // Our own SQLite writes change the file: never reload / revert behind the store's back.
    override func presentedItemDidChange() {}
    override func revert(toContentsOf url: URL, ofType typeName: String) throws {}

    override var displayName: String! {
        get { store?.patient ?? super.displayName }
        set { super.displayName = newValue }
    }

    override func makeWindowControllers() {
        dlog("makeWindowControllers")
        guard let store else { return }
        let m = DocumentModel(store: store)
        model = m
        let wc = DocWindowController(model: m)
        addWindowController(wc)
        DebugDriver.shared.documentOpened(self)
    }

    override func close() {
        let m = model, s = store
        model?.shutdown()
        model = nil
        store = nil
        super.close()
        if let s { LeakCheck.watch(s, "DocumentStore") }
        if let m { LeakCheck.watch(m, "DocumentModel") }
    }
}

final class DocWindowController: NSWindowController, NSWindowDelegate {
    private weak var model: DocumentModel?
    private var monitor: Any?

    init(model: DocumentModel) {
        self.model = model
        let hc = NSHostingController(rootView: MainView(model: model))
        hc.sizingOptions = []
        hc.sceneBridgingOptions = [.toolbars]
        let w = NSWindow(contentViewController: hc)
        w.styleMask = [.titled, .closable, .miniaturizable, .resizable, .fullSizeContentView]
        w.toolbarStyle = .unified
        w.setContentSize(NSSize(width: 1500, height: 960))
        w.minSize = NSSize(width: 900, height: 560)
        w.tabbingMode = .automatic
        w.tabbingIdentifier = "PEAR-TREE document"
        w.isReleasedWhenClosed = false
        super.init(window: w)
        w.delegate = self
        shouldCascadeWindows = true
        w.setFrameAutosaveName("PTDocumentWindow")
        model.onLoaded = { [weak w] id in w?.subtitle = id }
        installKeys()
    }
    required init?(coder: NSCoder) { fatalError() }

    deinit { dlog("DocWindowController deinit") }

    func windowWillClose(_ notification: Notification) {
        if let m = monitor { NSEvent.removeMonitor(m); monitor = nil }
        HoverTip.shared.hide()
        // release the SwiftUI tree (and with it every painter / decoded value) right away
        window?.contentViewController = nil
    }

    private func installKeys() {
        monitor = NSEvent.addLocalMonitorForEvents(matching: .keyDown) { [weak self] e in
            guard let self, let w = self.window, e.window === w, w.isKeyWindow, w.attachedSheet == nil else { return e }
            if !e.modifierFlags.intersection([.command, .control, .option]).isEmpty { return e }
            if w.firstResponder is NSText { return e }       // typing in a text field / note
            return self.handle(e) ? nil : e
        }
    }

    /// The web app's keyboard shortcuts.
    private func handle(_ e: NSEvent) -> Bool {
        guard let m = model else { return false }
        let k = e.charactersIgnoringModifiers ?? ""
        switch e.keyCode {
        case 123: if m.mode != .tree { m.go(-1); return true }; return false   // ←
        case 124: if m.mode != .tree { m.go(1); return true }; return false    // →
        default: break
        }
        switch k {
        case "?": m.showHelp.toggle(); return true
        case "t": m.mode = m.mode == .tree ? .locus : .tree; return true
        case "l": m.focusListToken += 1; return true
        case "s": m.cycleTier(); return true
        case "g": m.collapseGenes.toggle(); return true
        default: break
        }
        if m.mode == .tree { return false }
        switch k {
        case "j": m.go(1)
        case "k": m.go(-1)
        case "1": m.setVerdict("TP", advance: true)
        case "2": m.setVerdict("FP", advance: true)
        case "3": m.setVerdict("unsure", advance: true)
        case "0": m.setVerdict("")
        case "n": m.focusNoteToken += 1
        case "r":
            if m.mode == .reconstruct { m.mode = .locus } else if m.detail?.somatic != nil { m.mode = .reconstruct } else { NSSound.beep() }
        default: return false
        }
        return true
    }

    // menu actions (first responder chain reaches the window controller)
    @objc func setModeLocus(_ s: Any?) { model?.mode = .locus }
    @objc func setModeReconstruct(_ s: Any?) { model?.mode = .reconstruct }
    @objc func setModeTree(_ s: Any?) { model?.mode = .tree }
    @objc func nextLocus(_ s: Any?) { model?.go(1) }
    @objc func prevLocus(_ s: Any?) { model?.go(-1) }
    @objc func showKeys(_ s: Any?) { model?.showHelp = true }
    @objc func reclassifyDocument(_ s: Any?) { model?.reclassify() }
    @objc func chooseTreeFile(_ s: Any?) {
        guard let m = model, let w = window else { return }
        let p = NSOpenPanel()
        p.canChooseFiles = true; p.canChooseDirectories = false; p.allowsMultipleSelection = false
        p.message = "Choose the Newick tree of \(m.patient) (e.g. patients/<tissue>/<P>/<P>.tree)"
        if let cur = m.treeFileInfo?.file, cur.hasPrefix("/") { p.directoryURL = URL(fileURLWithPath: cur).deletingLastPathComponent() }
        p.beginSheetModal(for: w) { [weak m, weak w] r in
            guard r == .OK, let url = p.url, let m, let w else { return }
            let msg = m.attachTree(url)
            let a = NSAlert()
            a.messageText = msg.hasPrefix("tree not attached") ? "Tree not attached" : "Tree attached"
            a.informativeText = msg
            a.beginSheetModal(for: w)
        }
    }
    @objc func exportReviews(_ s: Any?) {
        guard let m = model, let w = window, let store = m.store else { return }
        let p = NSSavePanel()
        p.nameFieldStringValue = "\(m.patient).reviews.tsv"
        p.allowedContentTypes = [.tabSeparatedText]
        p.beginSheetModal(for: w) { r in
            guard r == .OK, let url = p.url else { return }
            do {
                try store.exportReviewsTSV().write(to: url, atomically: true, encoding: .utf8)
                m.status = "reviews exported to \(url.lastPathComponent)"
            } catch {
                NSAlert(error: error).beginSheetModal(for: w)
            }
        }
    }
}
