// Per-document view model. Holds only the list summaries in RAM; the selected locus' LocusDetail /
// Reconstruction come from the store's LRU, loaded on a background queue (stale loads are skipped).
import AppKit
import Observation
import PTBase
import PTModels
import PTStore
import PTTree
import PTLocus

enum Mode: String, CaseIterable, Identifiable {
    case locus, reconstruct, tree
    var id: String { rawValue }
    var title: String { switch self { case .locus: "Locus"; case .reconstruct: "Reconstruct"; case .tree: "Tree" } }
}

/// The list's verdict filter (final verdicts; "pending" = first-pass TP awaiting the second sign-off).
enum VerdictFilter: String, CaseIterable, Identifiable {
    case all, unreviewed, reviewed, tp, pending, fp, unsure
    var id: String { rawValue }
    var title: String {
        switch self {
        case .all: "any verdict"; case .unreviewed: "not reviewed"; case .reviewed: "reviewed"
        case .tp: "TP (final)"; case .pending: "pending second sign-off"; case .fp: "FP (final)"; case .unsure: "unsure (final)"
        }
    }
}

/// Thread-safe generation counter: a load started for an older selection is dropped.
final class Generation: @unchecked Sendable {
    private let lock = NSLock()
    private var v = 0
    func next() -> Int { lock.lock(); defer { lock.unlock() }; v += 1; return v }
    func isCurrent(_ g: Int) -> Bool { lock.lock(); defer { lock.unlock() }; return v == g }
}

/// Carries a non-Sendable value across a queue hop (the store is internally locked).
struct UncheckedBox<T>: @unchecked Sendable { let value: T }

@MainActor
@Observable
final class DocumentModel {
    @ObservationIgnored private(set) var store: DocumentStore?
    let patient: String
    let assembly: String
    private(set) var meta: RunMeta
    private(set) var annotationClasses: [String]

    // ---- list
    var q = "" { didSet { if q != oldValue { refreshList(recomputeNav: true) } } }
    var tier: String? = nil { didSet { if tier != oldValue { refreshList(recomputeNav: true) } } }
    var cls: String? = nil { didSet { if cls != oldValue { refreshList(recomputeNav: true) } } }
    var verdictFilter: VerdictFilter = .all { didSet { if verdictFilter != oldValue { refreshList(recomputeNav: true) } } }
    var reclassifiedOnly = false { didSet { if reclassifiedOnly != oldValue { refreshList(recomputeNav: true) } } }
    var tprtCall: String? = nil { didSet { if tprtCall != oldValue { refreshList(recomputeNav: true) } } }
    var minCarriers: Int? = nil { didSet { if minCarriers != oldValue { refreshList(recomputeNav: true) } } }
    var moreFiltersActive: Bool { tprtCall != nil || minCarriers != nil }
    var sort: LocusSort = .order { didSet { if sort != oldValue { refreshList(recomputeNav: true) } } }
    private(set) var summaries: [LocusSummary] = []
    var selectedID: String? {
        didSet { if selectedID != oldValue, selectedID != nil { load() } }
    }

    // ---- detail
    var mode: Mode = .locus {
        didSet {
            guard mode != oldValue else { return }
            if mode == .reconstruct, recon?.id != selectedID { load() }
            if mode == .tree { buildTree() }
            if mode != .reconstruct { recon = nil }      // keep memory small: only the visible view's data
            onModeChange?(mode)
        }
    }
    private(set) var detail: LocusDetail?
    private(set) var row: LocusRow?
    private(set) var recon: Reconstruction?
    private(set) var reconMissing = false
    private(set) var loading = false
    private(set) var loadError: String?
    private(set) var navPrev: String?
    private(set) var navNext: String?
    var status = ""

    // ---- review drafts
    var noteDraft = ""
    var note2Draft = ""
    var reviewMsg = ""
    var review2Msg = ""
    var annChoice = ""          // "" = pipeline class, OTHER = free text
    var annFree = ""
    var annNote = ""
    var annMsg = ""
    var annMsgIsError = false
    static let OTHER = "__other__"

    // ---- tree
    var treeVerdicts: Set<String> = Set((UserDefaults.standard.string(forKey: "treeVerdicts") ?? "TP,pending").split(separator: ",").map(String.init)) {
        didSet { UserDefaults.standard.set(treeVerdicts.sorted().joined(separator: ","), forKey: "treeVerdicts"); buildTree() }
    }
    var cladogram = UserDefaults.standard.bool(forKey: "treeClado") {
        didSet { UserDefaults.standard.set(cladogram, forKey: "treeClado") }
    }
    /// Insertion labels: nil = automatic (on up to 25 insertions shown); an explicit choice is remembered.
    var treeLabelsChoice: Bool? = UserDefaults.standard.object(forKey: "treeLabelsChoice") as? Bool {
        didSet { UserDefaults.standard.set(treeLabelsChoice, forKey: "treeLabelsChoice") }
    }
    var effectiveTreeLabels: Bool { treeLabelsChoice ?? ((treeView?.insertions?.count ?? 0) <= 25) }
    private(set) var treeView: TreeView?
    private(set) var treeLoading = false
    var treeZoom: CGFloat = 1

    // ---- misc UI state
    var showHelp = false
    var focusNoteToken = 0
    var focusListToken = 0
    var scrollTarget: String?
    var selectedRead: Int?
    var reclassRunning = false
    var reclassText = ""
    var collapseGenes = UserDefaults.standard.bool(forKey: "collapseGenes") {
        didSet { UserDefaults.standard.set(collapseGenes, forKey: "collapseGenes") }
    }
    var showClipMates = UserDefaults.standard.bool(forKey: "showClipMates") {
        didSet { UserDefaults.standard.set(showClipMates, forKey: "showClipMates") }
    }
    var autoAdvance = UserDefaults.standard.bool(forKey: "autoAdvance") {
        didSet { UserDefaults.standard.set(autoAdvance, forKey: "autoAdvance") }
    }

    /// Hooks for the window (title) and the debug driver.
    @ObservationIgnored var onLoaded: ((String) -> Void)?
    @ObservationIgnored var onModeChange: ((Mode) -> Void)?

    @ObservationIgnored private let gen = Generation()
    @ObservationIgnored private let treeGen = Generation()
    @ObservationIgnored private let queue = DispatchQueue(label: "ch.deuel.peartree.load", qos: .userInitiated)

    init(store: DocumentStore) {
        self.store = store
        patient = store.patient
        assembly = store.assembly
        meta = store.runMeta()
        annotationClasses = store.annotationClasses()
        refreshList(recomputeNav: false)
    }

    deinit { dlog("DocumentModel deinit") }

    // MARK: - list

    var filter: LocusFilter {
        var f = LocusFilter(q: q.trimmingCharacters(in: .whitespaces).isEmpty ? nil : q.trimmingCharacters(in: .whitespaces),
                            cls: cls, call: tprtCall, minCarriers: minCarriers, somatic: tier,
                            reclassified: reclassifiedOnly ? true : nil)
        switch verdictFilter {
        case .all: break
        case .unreviewed: f.reviewed = "no"
        case .reviewed: f.reviewed = "yes"
        case .tp: f.finalVerdicts = ["TP"]
        case .pending: f.finalVerdicts = ["pending"]
        case .fp: f.finalVerdicts = ["FP"]
        case .unsure: f.finalVerdicts = ["unsure"]
        }
        return f
    }

    /// Keys 1/2/3/0 act on the second sign-off (the web app's `?queue=somatic`).
    var secondMode: Bool { verdictFilter == .pending && detail?.review?.secondRequired == true }

    var tiers: [String] { (meta.somatic?.tiers.keys.sorted() ?? []).filter { $0 != "null" } }

    func refreshList(recomputeNav: Bool) {
        guard let store else { return }
        summaries = store.summaries(filter: filter, sort: sort)
        if recomputeNav, let id = selectedID {
            let nb = store.neighbours(of: id, filter: filter, sort: sort)
            navPrev = nb.prev; navNext = nb.next
        }
    }

    func resetFilters() {
        q = ""; tier = nil; cls = nil; verdictFilter = .all; reclassifiedOnly = false; tprtCall = nil; minCarriers = nil
    }

    /// `s`: all tiers -> tier A/B/C... -> all.
    func cycleTier() {
        let t = tiers
        guard !t.isEmpty else { return }
        if let cur = tier, let i = t.firstIndex(of: cur) { tier = i + 1 < t.count ? t[i + 1] : nil } else { tier = t[0] }
        status = tier.map { "somatic tier \($0)" } ?? "all tiers"
    }

    // MARK: - loading

    func select(_ id: String?) { if id == selectedID { load() } else { selectedID = id } }

    /// The whole patient tree with every insertion, no locus selected (the document's overview page).
    func showTree() {
        _ = gen.next()                          // drop an in-flight locus load
        selectedID = nil
        apply(detail: nil, row: nil, recon: nil, wantRecon: false, error: nil)
        status = "patient tree"
        onLoaded?("patient tree")               // window subtitle
    }

    func reload() { load() }

    private func load() {
        guard let store, let id = selectedID else { return }
        let g = gen.next()
        loading = true
        loadError = nil
        let wantRecon = mode == .reconstruct
        let f = filter, s = sort
        let box = UncheckedBox(value: store)
        let t0 = Date()
        let genRef = gen
        queue.async {
            guard genRef.isCurrent(g) else { return }     // a newer selection superseded this one
            var d: LocusDetail?, row: LocusRow?, r: Reconstruction?, err: String?
            autoreleasepool {
                do {
                    d = try box.value.displayDetail(id, filter: f, sort: s)
                    row = box.value.locusRow(id)
                    if wantRecon { r = try box.value.reconstruction(id) }
                    if d == nil { err = "locus \(id) has no detail blob in this document" }
                } catch { err = "\(error)" }
            }
            let res = UncheckedBox(value: (d, row, r, err))
            DispatchQueue.main.async { [weak self] in
                guard let self, self.gen.isCurrent(g) else { return }
                let (d, row, r, err) = res.value
                self.apply(detail: d, row: row, recon: r, wantRecon: wantRecon, error: err)
                self.status = err ?? "\(id) loaded in \(Int(Date().timeIntervalSince(t0) * 1000)) ms"
                self.prefetch(self.navNext, gen: g)
                self.onLoaded?(id)
            }
        }
    }

    private func apply(detail d: LocusDetail?, row: LocusRow?, recon r: Reconstruction?, wantRecon: Bool, error: String?) {
        loading = false
        loadError = error
        let changed = d?.id != detail?.id
        detail = d
        self.row = row
        recon = wantRecon ? r : nil
        reconMissing = wantRecon && r == nil
        navPrev = d?.prevId; navNext = d?.nextId
        if changed { selectedRead = nil }
        syncDrafts()
    }

    /// Warm the store's LRU with the next locus (decoded off the main thread).
    private func prefetch(_ id: String?, gen g: Int) {
        guard let id, let store else { return }
        let box = UncheckedBox(value: store)
        let wantRecon = mode == .reconstruct
        let genRef = gen
        queue.async {
            guard genRef.isCurrent(g) else { return }
            autoreleasepool {
                _ = try? box.value.detail(id)
                if wantRecon { _ = try? box.value.reconstruction(id) }
            }
        }
    }

    private func syncDrafts() {
        let rv = detail?.review ?? .unreviewed
        noteDraft = rv.note
        note2Draft = rv.note2 ?? ""
        reviewMsg = rv.verdict.isEmpty ? "not reviewed" : "saved: \(rv.verdict)"
        review2Msg = secondMode ? "keys 1 / 2 / 3 / 0 set the second sign-off" : ""
        let ov = detail?.annotationOverride ?? .empty
        if ov.class.isEmpty { annChoice = ""; annFree = "" }
        else if annotationClasses.contains(ov.class) { annChoice = ov.class; annFree = "" }
        else { annChoice = Self.OTHER; annFree = ov.class }
        annNote = ov.note
        annMsg = ov.class.isEmpty && ov.note.isEmpty ? "no override" : "saved \(F.stamp(ov.updated))"
        annMsgIsError = false
    }

    // MARK: - navigation

    func go(_ d: Int) {
        guard let id = d > 0 ? navNext : navPrev else { NSSound.beep(); return }
        selectedID = id
    }

    /// From the tree: open a locus (dropping list filters that would hide it).
    func open(_ id: String) {
        if !summaries.contains(where: { $0.id == id }) { resetFilters() }
        mode = .locus
        selectedID = id
    }

    // MARK: - reviews

    func setVerdict(_ v: String, advance: Bool = false, second: Bool? = nil) {
        guard let store, let id = detail?.id else { return }
        let useSecond = second ?? secondMode
        do {
            if useSecond {
                guard detail?.review?.secondRequired == true else { return }
                try store.setReview2(id, verdict: v, note: note2Draft)
                review2Msg = v.isEmpty ? "second sign-off cleared" : "second sign-off saved: \(v)"
            } else {
                let had2 = detail?.review?.verdict2 ?? ""
                try store.setReview(id, verdict: v, note: noteDraft)
                reviewMsg = v.isEmpty ? "verdict cleared" : "saved: \(v)"
                let now = store.review(id)
                if !had2.isEmpty && (now?.verdict2 ?? "").isEmpty {
                    review2Msg = "first verdict changed: second sign-off (\(had2)) withdrawn"
                }
            }
            status = "review saved for \(id)"
        } catch {
            if useSecond { review2Msg = "save FAILED: \(error)" } else { reviewMsg = "save FAILED: \(error)" }
            status = "review save failed"
            return
        }
        refreshReview()
        if advance && autoAdvance && navNext != nil {
            DispatchQueue.main.asyncAfter(deadline: .now() + 0.15) { [weak self] in self?.go(1) }
        }
    }

    /// Note edits (field commit / focus lost): re-save the current verdict with the new note.
    func saveNote(second: Bool) {
        guard let store, let id = detail?.id else { return }
        let rv = detail?.review ?? .unreviewed
        do {
            if second {
                guard rv.secondRequired == true, note2Draft != (rv.note2 ?? "") else { return }
                try store.setReview2(id, verdict: rv.verdict2 ?? "", note: note2Draft)
                review2Msg = "note saved"
            } else {
                guard noteDraft != rv.note else { return }
                try store.setReview(id, verdict: rv.verdict, note: noteDraft)
                reviewMsg = "note saved"
            }
        } catch {
            if second { review2Msg = "save FAILED: \(error)" } else { reviewMsg = "save FAILED: \(error)" }
        }
        refreshReview(keepDrafts: true)
    }

    private func refreshReview(keepDrafts: Bool = false) {
        guard let store, let id = detail?.id else { return }
        detail?.review = store.review(id) ?? .unreviewed
        detail?.annotationOverride = store.annotation(id)
        if !keepDrafts {
            noteDraft = detail?.review?.note ?? ""
            note2Draft = detail?.review?.note2 ?? ""
        }
        refreshList(recomputeNav: false)
        if mode == .tree { buildTree() }
    }

    func saveAnnotation(clear: Bool = false) {
        guard let store, let id = detail?.id else { return }
        let cls = clear ? "" : (annChoice == Self.OTHER ? annFree.trimmingCharacters(in: .whitespaces) : annChoice)
        if !clear && annChoice == Self.OTHER && cls.isEmpty { annMsg = "type a class first"; annMsgIsError = true; return }
        let note = clear ? "" : annNote
        do {
            let cur = try store.setAnnotation(id, class: cls, note: note,
                                              expected: .expect(detail?.annotationOverride?.updated))
            refreshReview(keepDrafts: true)
            syncDrafts()
            annMsg = cls.isEmpty && note.isEmpty ? "override cleared" : "saved \(F.stamp(cur.updated))"
            annMsgIsError = false
            status = cls.isEmpty && note.isEmpty ? "annotation cleared for \(id)" : "annotation saved for \(id)"
        } catch let e as StaleAnnotationError {
            detail?.annotationOverride = e.current
            syncDrafts()
            annMsg = "NOT saved: changed elsewhere (now \"\(e.current.class.isEmpty ? "none" : e.current.class)\") — re-apply if needed"
            annMsgIsError = true
            refreshList(recomputeNav: false)
        } catch {
            annMsg = "save FAILED: \(error)"; annMsgIsError = true
        }
    }

    // MARK: - re-classification

    func reclassify() {
        guard let store, !reclassRunning else { return }
        reclassRunning = true
        reclassText = "re-classifying…"
        let box = UncheckedBox(value: store)
        DispatchQueue.global(qos: .userInitiated).async { [weak self] in
            let result: Result<ReclassSummary, Error> = Result {
                try Reclassifier.reclassifyAll(store: box.value, force: true) { done, total in
                    DispatchQueue.main.async { self?.reclassText = "re-classifying \(done)/\(total)…" }
                }
            }
            let res = UncheckedBox(value: result)
            DispatchQueue.main.async {
                guard let self else { return }
                self.reclassRunning = false
                switch res.value {
                case .success(let s):
                    dlog("reclassified \(s.total), changed \(s.changed)")
                    self.reclassText = "\(s.total) loci re-classified (\(s.rulesVersion)); \(s.changed) differ from the pipeline class"
                case .failure(let e):
                    dlog("reclassification failed: \(e)")
                    self.reclassText = "re-classification failed: \(e)"
                }
                self.refreshList(recomputeNav: false)
                if let id = self.detail?.id { self.row = self.store?.locusRow(id) }
            }
        }
    }

    // MARK: - tree

    func buildTree() {
        guard let store, mode == .tree else { return }
        let g = treeGen.next()
        treeLoading = true
        let box = UncheckedBox(value: store)
        let verdicts = ["TP", "pending", "unsure", "FP"].filter { treeVerdicts.contains($0) }
        let patient = self.patient
        queue.async { [weak self] in
            _ = self
            let tv: TreeView
            do {
                // single source of truth with the CLI (`ptreview dump tree`)
                tv = try DocumentTree.build(store: box.value, verdicts: verdicts.isEmpty ? ["TP"] : verdicts)
            } catch {
                tv = TreeView(patient: patient, treeFile: nil, nTips: nil, tree: nil, tp53: nil, insertions: nil, verdicts: nil,
                              error: "tree: \(error)")
            }
            var view = tv
            if verdicts.isEmpty { view.insertions = [] }
            let box2 = UncheckedBox(value: view)
            DispatchQueue.main.async {
                guard let self, self.treeGen.isCurrent(g) else { return }
                self.treeView = box2.value
                self.treeLoading = false
                self.status = "\(box2.value.insertions?.count ?? 0) insertion(s) on the tree"
            }
        }
    }

    // MARK: - tree file

    /// "tree: <file> · tips k/n" of the attached tree, nil when the document has none.
    var treeFileInfo: (file: String, match: String?)? {
        guard let st = store, st.meta("tree_newick") != nil else { return nil }
        return (st.meta("tree_file") ?? "(embedded tree)", st.meta("tree_match"))
    }

    /// File ▸ Choose Tree File…: store `url` as this document's tree (PTLocus.DocumentTree.attachTree).
    @discardableResult
    func attachTree(_ url: URL) -> String {
        guard let store else { return "document closed" }
        do {
            let r = try DocumentTree.attachTree(store: store, treeURL: url)
            let msg = "\(url.lastPathComponent): \(r.matched) of \(r.tips) tips are colonies of this run"
            status = msg
            treeView = nil
            if mode == .tree { buildTree() } else { mode = .tree }
            return msg
        } catch {
            status = "tree not attached: \(error)"
            return status
        }
    }

    func detachTree() {
        guard let store else { return }
        do { try DocumentTree.detachTree(store: store); status = "tree removed" } catch { status = "\(error)" }
        treeView = nil
        buildTree()
    }

    // MARK: - lifecycle

    /// Window closed: close the store (frees the SQLite connection and every cache) and drop all data.
    func shutdown() {
        _ = gen.next(); _ = treeGen.next()
        let st = store
        store = nil
        detail = nil; recon = nil; row = nil; treeView = nil; summaries = []
        onLoaded = nil; onModeChange = nil
        // close on the load queue so an in-flight background read finishes first
        let box = UncheckedBox(value: st)
        queue.async { box.value?.close() }
    }

    func purgeCaches() { store?.purgeCaches() }
}

/// TP53 clades of the document. Convention (meta `tp53_json`): a JSON array of objects with the
/// `~/Documents/TP53_HSPC_trees/index.tsv` column names (pd_id, gene, protein_change, mutation_id, clade_type,
/// coding, nested_in, tips) for this patient, written at import. Absent -> the index file itself, if present.
enum TP53Meta {
    static let keys = ["pd_id", "gene", "protein_change", "mutation_id", "clade_type", "coding", "nested_in", "tips"]

    static func rows(_ json: String?) -> (rows: [TP53Row], source: String) {
        if let json, let arr = try? JSONSerialization.jsonObject(with: Data(json.utf8)) as? [[String: Any]] {
            let rows = arr.map { d -> TP53Row in
                func s(_ k: String) -> String { (d[k] as? String) ?? (d[k].map { "\($0)" } ?? "") }
                return TP53Row(pdID: s("pd_id"), gene: s("gene"), proteinChange: s("protein_change"),
                               mutationID: s("mutation_id"), cladeType: s("clade_type"), coding: s("coding"),
                               nestedIn: s("nested_in"), tips: s("tips"))
            }
            return (rows, "document (imported from \(TreeBuilder.defaultTP53Index.path))")
        }
        let url = TreeBuilder.defaultTP53Index
        let rows = (try? String(contentsOf: url, encoding: .utf8)).map { TP53Row.parse(tsv: $0) } ?? []
        return (rows, url.path)
    }

    static func json(_ rows: [TP53Row], patient: String) -> String {
        let mine = rows.filter {
            $0.pdID.replacingOccurrences(of: "+", with: " ").split(whereSeparator: { $0.isWhitespace }).map(String.init).contains(patient)
        }
        let arr: [[String: String]] = mine.map {
            ["pd_id": $0.pdID, "gene": $0.gene, "protein_change": $0.proteinChange, "mutation_id": $0.mutationID,
             "clade_type": $0.cladeType, "coding": $0.coding, "nested_in": $0.nestedIn, "tips": $0.tips]
        }
        let d = (try? JSONSerialization.data(withJSONObject: arr, options: [.sortedKeys])) ?? Data("[]".utf8)
        return String(decoding: d, as: UTF8.self)
    }
}
