// PTStore — the `.peartree` document (one SQLite file = one patient run = one tree).
//
// Schema (PRAGMA application_id = 0x50545231 "PTR1", PRAGMA user_version = DocumentStore.schemaVersion = 1)
// ---------------------------------------------------------------------------------------------
//   meta(key TEXT PRIMARY KEY, value TEXT)
//       patient, assembly, created (set by create), source_dir, source_stamp(json), app_version, tree_newick,
//       tree_file, tp53_json, n_colonies, genome_map_state, annotation_classes(json) … (free key/value)
//   loci(id TEXT PRIMARY KEY,
//        ord INTEGER,        -- somatic xlsx row order (0-based) = the default "order" list sort
//        ann_ord INTEGER,    -- annotated.csv file order (NULL = not annotated); orders the reviews.tsv export
//        contig TEXT, start INTEGER, "end" INTEGER, gap INTEGER,   -- discovery coords (parse_locus_id)
//        kind TEXT,          -- LIST value: the xlsx `kind` if present, else the id's kind (TSD/BLUNT/DELETION/ONE_SIDED)
//        token TEXT,         -- one-sided token or NULL
//        class TEXT, conclusion TEXT, element TEXT, tprt_call TEXT, tprt_score REAL, joint_best TEXT,
//                            -- LIST values (data._COLS): annotated.csv value, else the somatic xlsx value
//                            --   (class <- xlsx element_class)
//        n_carriers INTEGER, -- LIST value: xlsx n_carriers, else annotated joint_n_carriers, else joint n_carriers
//        carriers_json TEXT, -- JSON array: joint.tsv carriers ([] when no joint row)
//        tier TEXT, tier_note TEXT,
//        somatic_json TEXT,  -- the full somatic xlsx row (JSON object)
//        re_class TEXT, re_conclusion TEXT, re_notes TEXT /*JSON array*/, re_rules TEXT /*rules version*/,
//        re_updated TEXT)    -- re-classification (PTRules); pipeline columns are never modified
//   blobs(locus TEXT, kind TEXT, data BLOB, PRIMARY KEY(locus, kind))
//        kind: detail (LocusDetail.storable JSON) | reconstruct (Reconstruction.storable JSON) |
//              evidence (PTRules.RuleEvidence JSON); data = PTBase.Blob.compress(JSON)
//   reviews(locus TEXT PRIMARY KEY, verdict TEXT NOT NULL DEFAULT '', note TEXT NOT NULL DEFAULT '',
//           updated TEXT, ann_class TEXT NOT NULL DEFAULT '', ann_note TEXT NOT NULL DEFAULT '', ann_updated TEXT,
//           verdict2 TEXT NOT NULL DEFAULT '', note2 TEXT NOT NULL DEFAULT '', updated2 TEXT)
//        -- the same columns and semantics as the Python <P>.reviews.sqlite (after its migrations)
//
// Memory model: one connection, journal_mode=DELETE, cache_size=-8000, mmap_size=0; list summaries cached
// in RAM, decoded blobs in a small LRU (8 loci per kind by default), purged on memory pressure /
// purgeCaches() / close(). Every public method is serialised by one recursive lock, so the store can be
// used from a background import queue and the main thread at once.
import Foundation
import SQLite3
import PTBase
import PTModels

public enum BlobKind: String, Sendable, CaseIterable {
    case detail, reconstruct, evidence
}

/// One `loci` table row (see the schema above). Built by the importer (PTLocus).
public struct LocusRow: Equatable, Sendable {
    public var id: String
    public var ord: Int?
    public var annOrd: Int?
    public var contig: String
    public var start: Int
    public var end: Int
    public var gap: Int?
    public var kind: String?
    public var token: String?
    public var `class`: String?
    public var conclusion: String?
    public var element: String?
    public var tprtCall: String?
    public var tprtScore: Double?
    public var jointBest: String?
    public var nCarriers: Int?
    public var carriers: [String]
    public var tier: String?
    public var tierNote: String?
    public var somatic: [String: JSONValue]?
    public var reClass: String?
    public var reConclusion: String?
    public var reNotes: [String]?
    public var reRules: String?
    public var reUpdated: String?

    public init(id: String, ord: Int? = nil, annOrd: Int? = nil, contig: String, start: Int, end: Int, gap: Int?,
                kind: String?, token: String? = nil, class cls: String? = nil, conclusion: String? = nil,
                element: String? = nil, tprtCall: String? = nil, tprtScore: Double? = nil, jointBest: String? = nil,
                nCarriers: Int? = nil, carriers: [String] = [], tier: String? = nil, tierNote: String? = nil,
                somatic: [String: JSONValue]? = nil, reClass: String? = nil, reConclusion: String? = nil,
                reNotes: [String]? = nil, reRules: String? = nil, reUpdated: String? = nil) {
        self.id = id; self.ord = ord; self.annOrd = annOrd; self.contig = contig; self.start = start; self.end = end
        self.gap = gap; self.kind = kind; self.token = token; self.class = cls; self.conclusion = conclusion
        self.element = element; self.tprtCall = tprtCall; self.tprtScore = tprtScore; self.jointBest = jointBest
        self.nCarriers = nCarriers; self.carriers = carriers; self.tier = tier; self.tierNote = tierNote
        self.somatic = somatic; self.reClass = reClass; self.reConclusion = reConclusion; self.reNotes = reNotes
        self.reRules = reRules; self.reUpdated = reUpdated
    }

    /// Row with the discovery coordinates of `id` filled in (kind = the id's kind; override with the xlsx kind).
    public init(id: String) throws {
        let p = try LocusID.parse(id)
        self.init(id: id, contig: p.contig, start: p.start, end: p.end, gap: p.gap, kind: p.kind, token: p.oneSidedToken)
    }
}

/// Dataset.list_loci filters (all optional, AND-ed) + native-app filters.
public struct LocusFilter: Equatable, Sendable {
    /// case-insensitive substring of id, class, conclusion, element, tprt_call, reviewer class or note
    public var q: String?
    /// exact pipeline (list) class
    public var cls: String?
    /// exact tprt_call
    public var call: String?
    public var minCarriers: Int?
    /// "yes"/"1"/"true" = any verdict, "no"/"0"/"false" = none, else exactly that first verdict
    public var reviewed: String?
    /// somatic tiers: nil/"" = all; "all"/"1"/"yes"/"true" = all; "BC" / "B,C" = those tiers
    public var somatic: String?
    /// true = re_class set and != class; false = not so
    public var reclassified: Bool?
    /// final verdicts to keep ("" = unreviewed, "TP", "pending", "FP", "unsure")
    public var finalVerdicts: Set<String>?
    public init(q: String? = nil, cls: String? = nil, call: String? = nil, minCarriers: Int? = nil,
                reviewed: String? = nil, somatic: String? = nil, reclassified: Bool? = nil,
                finalVerdicts: Set<String>? = nil) {
        self.q = q; self.cls = cls; self.call = call; self.minCarriers = minCarriers; self.reviewed = reviewed
        self.somatic = somatic; self.reclassified = reclassified; self.finalVerdicts = finalVerdicts
    }
}

/// data.SORTS. Unknown names fall back to `.excel` (= xlsx order), as in the Python.
public enum LocusSort: String, Sendable, CaseIterable {
    case order, position, carriers, carriersAsc = "-carriers", tprtScore = "tprt_score", tprt
    case tprtScoreAsc = "-tprt_score", cls = "class", gap, tier, excel
    public init(python name: String?) { self = LocusSort(rawValue: name ?? "order") ?? .excel }
}

/// set_annotation lost the race: the stored annotation changed since the page loaded it.
public struct StaleAnnotationError: Error, CustomStringConvertible {
    public let current: AnnotationOverride
    public var description: String { "annotation was changed elsewhere (another tab?); reload the locus" }
}

/// Version check of `setAnnotation`: `.unchecked` (Python's default) or the `updated` the page loaded.
public enum AnnotationVersion: Sendable, Equatable {
    case unchecked
    case expect(String?)
}

/// A reviewed locus (Dataset.reviews row).
public struct ReviewRecord: Equatable, Sendable {
    public var locus: String
    public var verdict: String
    public var note: String
    public var updated: String?
    public var verdict2: String
    public var note2: String
    public var updated2: String?
    public var annClass: String
    public var annNote: String
    public var secondRequired: Bool
    public var final: String
}

public final class DocumentStore: @unchecked Sendable {
    public static let schemaVersion: Int32 = 1
    public static let applicationID: Int32 = 0x50545231

    public static let exportColumns = [
        "locus", "verdict", "review_note", "review_updated", "second_required", "verdict2",
        "review2_note", "review2_updated", "verdict_final", "class_pipeline",
        "element_pipeline", "conclusion_pipeline", "tprt_call_pipeline", "class_reviewer",
        "annotation_note", "annotation_updated", "class_effective"]

    public let url: URL
    public let readOnly: Bool
    private var db: SQLiteDB?
    private let lock = NSRecursiveLock()
    private var txDepth = 0
    private var summaryCache: [SummaryRow]?
    private let details: LRU<LocusDetail>
    private let recons: LRU<Reconstruction>
    private var pressure: DispatchSourceMemoryPressure?

    /// Max decoded loci kept per blob kind (detail / reconstruct; default 8).
    public var cacheLimit: Int {
        get { sync { details.limit } }
        set { sync { details.limit = newValue; recons.limit = newValue } }
    }

    /// Ids currently held decoded (detail LRU, most recent last) — for tests / diagnostics.
    public var cachedDetailIDs: [String] { sync { details.keys } }

    private init(url: URL, readOnly: Bool, db: SQLiteDB) {
        self.url = url; self.readOnly = readOnly; self.db = db
        details = LRU(limit: 8); recons = LRU(limit: 8)
        let src = DispatchSource.makeMemoryPressureSource(eventMask: [.warning, .critical], queue: .global(qos: .utility))
        src.setEventHandler { [weak self] in self?.purgeCaches() }
        src.resume()
        pressure = src
    }

    deinit { pressure?.cancel(); db?.close() }

    private func sync<T>(_ body: () throws -> T) rethrows -> T {
        lock.lock(); defer { lock.unlock() }
        return try body()
    }

    private func conn() throws -> SQLiteDB {
        guard let db else { throw PTError("document \(url.lastPathComponent) is closed") }
        return db
    }

    private func writable() throws -> SQLiteDB {
        if readOnly { throw PTError("document \(url.lastPathComponent) is open read-only") }
        return try conn()
    }

    private static func pragmas(_ db: SQLiteDB, readOnly: Bool) throws {
        if !readOnly { try db.exec("PRAGMA journal_mode=DELETE") }
        try db.exec("PRAGMA cache_size=-8000; PRAGMA mmap_size=0; PRAGMA busy_timeout=10000")
    }

    static let schemaSQL = """
    CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT);
    CREATE TABLE loci (
      id TEXT PRIMARY KEY, ord INTEGER, ann_ord INTEGER, contig TEXT, start INTEGER, "end" INTEGER, gap INTEGER,
      kind TEXT, token TEXT, class TEXT, conclusion TEXT, element TEXT, tprt_call TEXT, tprt_score REAL,
      joint_best TEXT, n_carriers INTEGER, carriers_json TEXT, tier TEXT, tier_note TEXT, somatic_json TEXT,
      re_class TEXT, re_conclusion TEXT, re_notes TEXT, re_rules TEXT, re_updated TEXT);
    CREATE INDEX loci_ord ON loci(ord);
    CREATE TABLE blobs (locus TEXT, kind TEXT, data BLOB, PRIMARY KEY (locus, kind));
    CREATE TABLE reviews (
      locus TEXT PRIMARY KEY, verdict TEXT NOT NULL DEFAULT '', note TEXT NOT NULL DEFAULT '',
      updated TEXT, ann_class TEXT NOT NULL DEFAULT '', ann_note TEXT NOT NULL DEFAULT '', ann_updated TEXT,
      verdict2 TEXT NOT NULL DEFAULT '', note2 TEXT NOT NULL DEFAULT '', updated2 TEXT);
    """

    // MARK: - lifecycle

    /// Creates a new, empty document (sets meta `created`). Throws if the file exists.
    public static func create(at url: URL) throws -> DocumentStore {
        if FileManager.default.fileExists(atPath: url.path) { throw PTError("\(url.path) already exists") }
        let db = try SQLiteDB(path: url.path, flags: SQLITE_OPEN_READWRITE | SQLITE_OPEN_CREATE)
        do {
            try pragmas(db, readOnly: false)
            try db.exec("PRAGMA application_id=\(applicationID); PRAGMA user_version=\(schemaVersion)")
            try db.exec("BEGIN IMMEDIATE")
            try db.exec(schemaSQL)
            try db.run("INSERT INTO meta VALUES ('created', strftime('%Y-%m-%dT%H:%M:%fZ','now'))")
            try db.exec("COMMIT")
        } catch {
            db.close()
            try? FileManager.default.removeItem(at: url)
            throw error
        }
        return DocumentStore(url: url, readOnly: false, db: db)
    }

    /// Opens an existing document (checks application_id and that the schema is not newer than this app).
    public static func open(at url: URL, readOnly: Bool = false) throws -> DocumentStore {
        guard FileManager.default.fileExists(atPath: url.path) else { throw PTError("no such document \(url.path)") }
        let db = try SQLiteDB(path: url.path, flags: readOnly ? SQLITE_OPEN_READONLY : SQLITE_OPEN_READWRITE)
        do {
            try pragmas(db, readOnly: readOnly)
            let app = try db.scalarInt("PRAGMA application_id") ?? 0
            let ver = try db.scalarInt("PRAGMA user_version") ?? 0
            if app != Int64(applicationID) { throw PTError("\(url.lastPathComponent) is not a .peartree document") }
            if ver > Int64(schemaVersion) {
                throw PTError("\(url.lastPathComponent) has schema \(ver), newer than this app (\(schemaVersion))")
            }
        } catch {
            db.close()
            throw error
        }
        return DocumentStore(url: url, readOnly: readOnly, db: db)
    }

    /// Closes the connection and frees every cache. Afterwards writes throw and reads return nil/empty.
    public func close() {
        sync {
            pressure?.cancel(); pressure = nil
            details.removeAll(); recons.removeAll(); summaryCache = nil
            db?.close(); db = nil
        }
    }

    public var isOpen: Bool { sync { db != nil } }

    /// Drops the decoded-blob LRUs and the summary cache (memory pressure).
    public func purgeCaches() {
        sync { details.removeAll(); recons.removeAll(); summaryCache = nil }
    }

    /// Runs `body` in one IMMEDIATE transaction (nested calls join the outer one). Use for imports.
    @discardableResult
    public func transaction<T>(_ body: () throws -> T) throws -> T {
        try sync {
            let db = try writable()
            if txDepth > 0 {
                txDepth += 1; defer { txDepth -= 1 }
                return try body()
            }
            try db.exec("BEGIN IMMEDIATE")
            txDepth = 1
            do {
                let v = try body()
                txDepth = 0
                try db.exec("COMMIT")
                return v
            } catch {
                txDepth = 0
                try? db.exec("ROLLBACK")
                summaryCache = nil; details.removeAll(); recons.removeAll()
                throw error
            }
        }
    }

    // MARK: - meta

    public func meta(_ key: String) -> String? {
        sync {
            var v: String?
            try? conn().query("SELECT value FROM meta WHERE key=?", [key]) { v = $0.text(0) }
            return v
        }
    }

    public func allMeta() -> [String: String] {
        sync {
            var out: [String: String] = [:]
            try? conn().query("SELECT key, value FROM meta") { s in out[s.text(0) ?? ""] = s.text(1) ?? "" }
            return out
        }
    }

    /// nil deletes the key.
    public func setMeta(_ key: String, _ value: String?) throws {
        try sync {
            let db = try writable()
            if let value { try db.run("INSERT OR REPLACE INTO meta VALUES (?,?)", [key, value]) }
            else { try db.run("DELETE FROM meta WHERE key=?", [key]) }
        }
    }

    /// meta `patient` (else the file name).
    public var patient: String { meta("patient") ?? url.deletingPathExtension().lastPathComponent }
    /// meta `assembly` ("GRCh38" / "GRCh37").
    public var assembly: String { meta("assembly") ?? "" }

    // MARK: - loci rows + blobs (import)

    static let lociColumns = "id, ord, ann_ord, contig, start, \"end\", gap, kind, token, class, conclusion, element, " +
        "tprt_call, tprt_score, joint_best, n_carriers, carriers_json, tier, tier_note, somatic_json, re_class, " +
        "re_conclusion, re_notes, re_rules, re_updated"

    private static func jsonText<T: Encodable>(_ v: T?) -> String? {
        guard let v, let d = try? PTJSON.encode(v) else { return nil }
        return String(decoding: d, as: UTF8.self)
    }

    /// Insert or replace one loci row.
    public func putLocus(_ r: LocusRow) throws {
        try sync {
            let db = try writable()
            let args: [SQLBindable] = [
                r.id, r.ord, r.annOrd, r.contig, r.start, r.end, r.gap, r.kind, r.token, r.class, r.conclusion,
                r.element, r.tprtCall, r.tprtScore, r.jointBest, r.nCarriers, Self.jsonText(r.carriers), r.tier,
                r.tierNote, Self.jsonText(r.somatic), r.reClass, r.reConclusion, Self.jsonText(r.reNotes), r.reRules,
                r.reUpdated]
            let qs = Array(repeating: "?", count: args.count).joined(separator: ",")
            try db.run("INSERT OR REPLACE INTO loci (\(Self.lociColumns)) VALUES (\(qs))", args)
            summaryCache = nil
        }
    }

    /// Removes a locus row and its blobs (its reviews row is kept, as the Python never deletes reviews).
    public func deleteLocus(_ id: String) throws {
        try sync {
            let db = try writable()
            try db.run("DELETE FROM loci WHERE id=?", [id])
            try db.run("DELETE FROM blobs WHERE locus=?", [id])
            summaryCache = nil; details.remove(id); recons.remove(id)
        }
    }

    /// Stores raw JSON as a compressed blob (insert or replace).
    public func putBlob(_ locus: String, kind: BlobKind, json: Data) throws {
        try sync {
            let db = try writable()
            try db.run("INSERT OR REPLACE INTO blobs VALUES (?,?,?)", [locus, kind.rawValue, Blob.compress(json)])
            switch kind {
            case .detail: details.remove(locus)
            case .reconstruct: recons.remove(locus)
            case .evidence: break
            }
        }
    }

    /// Stores `d.storable` (per-request fields dropped).
    public func putDetail(_ d: LocusDetail) throws { try putBlob(d.id, kind: .detail, json: PTJSON.encode(d.storable)) }
    /// Stores `r.storable`.
    public func putReconstruction(_ r: Reconstruction) throws {
        try putBlob(r.id, kind: .reconstruct, json: PTJSON.encode(r.storable))
    }
    /// Stores a PTRules.RuleEvidence JSON (encoded by the caller; PTStore does not depend on PTRules).
    public func putEvidence(_ id: String, json: Data) throws { try putBlob(id, kind: .evidence, json: json) }

    /// Decompressed JSON of a blob, or nil.
    public func blobData(_ locus: String, kind: BlobKind) throws -> Data? {
        try sync {
            var out: Data?
            try conn().query("SELECT data FROM blobs WHERE locus=? AND kind=?", [locus, kind.rawValue]) {
                out = $0.blob(0).map { Blob.decompress($0) }
            }
            return out
        }
    }

    public func hasBlob(_ locus: String, kind: BlobKind) -> Bool {
        sync { ((try? conn().scalarInt("SELECT 1 FROM blobs WHERE locus=? AND kind=?", [locus, kind.rawValue])) ?? nil) != nil }
    }

    /// Decoded LocusDetail (blob form: per-request fields nil), LRU-cached.
    public func detail(_ id: String) throws -> LocusDetail? {
        try sync {
            if let d = details.get(id) { return d }
            guard let data = try blobData(id, kind: .detail) else { return nil }
            let d = try PTJSON.decode(LocusDetail.self, from: data)
            details.put(id, d)
            return d
        }
    }

    /// Decoded Reconstruction (blob form), LRU-cached.
    public func reconstruction(_ id: String) throws -> Reconstruction? {
        try sync {
            if let r = recons.get(id) { return r }
            guard let data = try blobData(id, kind: .reconstruct) else { return nil }
            let r = try PTJSON.decode(Reconstruction.self, from: data)
            recons.put(id, r)
            return r
        }
    }

    /// Raw evidence JSON (PTRules.RuleEvidence; decoded by the caller). Not cached.
    public func evidenceData(_ id: String) throws -> Data? { try blobData(id, kind: .evidence) }

    /// The LOCUS JSON as server.get_locus returns it (neighbours in the given list, review or
    /// `{verdict:"",note:""}`, annotation override, somatic row; timings nil).
    public func displayDetail(_ id: String, filter: LocusFilter = .init(), sort: LocusSort = .order) throws -> LocusDetail? {
        try sync {
            guard let d = try detail(id) else { return nil }
            let nb = neighbours(of: id, filter: filter, sort: sort)
            return d.withRequestFields(prevId: nb.prev, nextId: nb.next, index: nb.index, total: nb.total,
                                       review: review(id), annotationOverride: annotation(id), somatic: somaticRow(id))
        }
    }

    // MARK: - loci reads

    private static func decodeJSON<T: Decodable>(_ t: T.Type, _ s: String?) -> T? {
        guard let s else { return nil }
        return try? PTJSON.decode(T.self, from: Data(s.utf8))
    }

    private static func row(_ s: Statement) -> LocusRow {
        LocusRow(id: s.text(0) ?? "", ord: s.int(1), annOrd: s.int(2), contig: s.text(3) ?? "", start: s.int(4) ?? 0,
                 end: s.int(5) ?? 0, gap: s.int(6), kind: s.text(7), token: s.text(8), class: s.text(9),
                 conclusion: s.text(10), element: s.text(11), tprtCall: s.text(12), tprtScore: s.double(13),
                 jointBest: s.text(14), nCarriers: s.int(15),
                 carriers: decodeJSON([String].self, s.text(16)) ?? [], tier: s.text(17), tierNote: s.text(18),
                 somatic: decodeJSON([String: JSONValue].self, s.text(19)), reClass: s.text(20),
                 reConclusion: s.text(21), reNotes: decodeJSON([String].self, s.text(22)), reRules: s.text(23),
                 reUpdated: s.text(24))
    }

    public func locusRow(_ id: String) -> LocusRow? {
        sync {
            var r: LocusRow?
            try? conn().query("SELECT \(Self.lociColumns) FROM loci WHERE id=?", [id]) { r = Self.row($0) }
            return r
        }
    }

    /// Every loci row in xlsx order (heavier: parses somatic_json; prefer summaries()).
    public func locusRows() -> [LocusRow] {
        sync {
            var out: [LocusRow] = []
            try? conn().query("SELECT \(Self.lociColumns) FROM loci ORDER BY ord IS NULL, ord, id") { out.append(Self.row($0)) }
            return out
        }
    }

    /// All locus ids (including gap-filtered ones), xlsx order.
    /// Balanced SVs whose two breakpoints are both loci of this document, in the same tips (PTModels.BalancedSV).
    public func balancedSVPairs() -> [BalancedSVPair] {
        BalancedSV.pairs(locusRows().map {
            BalancedSVLocus(id: $0.id, contig: $0.contig, start: $0.start, end: $0.end, carriers: $0.carriers,
                            conclusion: $0.conclusion, reConclusion: $0.reConclusion)
        })
    }

    public func locusIDs() -> [String] {
        sync {
            var out: [String] = []
            try? conn().query("SELECT id FROM loci ORDER BY ord IS NULL, ord, id") { out.append($0.text(0) ?? "") }
            return out
        }
    }

    /// Dataset.has: the locus is in the document and its gap is one the pipeline calls.
    public func has(_ id: String) -> Bool {
        sync { LocusID.locusOK(id) && ((try? conn().scalarInt("SELECT 1 FROM loci WHERE id=?", [id])) ?? nil) != nil }
    }

    /// The locus's somatic xlsx row (all columns), or nil.
    public func somaticRow(_ id: String) -> [String: JSONValue]? {
        sync {
            var s: String?
            try? conn().query("SELECT somatic_json FROM loci WHERE id=?", [id]) { s = $0.text(0) }
            return Self.decodeJSON([String: JSONValue].self, s)
        }
    }

    // MARK: - summaries (list)

    struct SummaryRow {
        var s: LocusSummary
        var contig: String
        var start: Int
        var end: Int
        var hasReview: Bool
        var verdict: String
        var annClass: String
        var annNote: String
        var finalV: String
    }

    private func loadSummaries() -> [SummaryRow] {
        if let c = summaryCache { return c }
        var out: [SummaryRow] = []
        let sql = """
        SELECT l.id, l.class, l.conclusion, l.kind, l.gap, l.tprt_call, l.tprt_score, l.joint_best, l.n_carriers,
               l.element, l.tier, l.tier_note, l.re_class, l.re_conclusion, l.ord, l.contig, l.start, l."end",
               r.verdict, r.note, r.verdict2, r.note2, r.ann_class, r.ann_note, r.ann_updated
        FROM loci l LEFT JOIN reviews r ON r.locus = l.id
        """
        try? conn().query(sql) { s in
            let gap = s.int(4)
            guard LocusID.gapOK(gap) else { return }
            let cls = s.text(1)
            let hasReview = !s.isNull(18)
            let annClass = s.text(22) ?? "", annNote = s.text(23) ?? ""
            let eff = ReviewLogic.effectiveClass(reviewer: annClass, pipeline: cls)
            let review: Review? = hasReview
                ? Review.make(verdict: s.text(18), note: s.text(19), verdict2: s.text(20), note2: s.text(21), effectiveClass: eff)
                : nil
            let ov: AnnotationOverride? = annClass.isEmpty ? nil
                : AnnotationOverride(class: annClass, note: annNote, updated: s.text(24))
            let sum = LocusSummary(id: s.text(0) ?? "", class: cls, conclusion: s.text(2), kind: s.text(3), gap: gap,
                                   tprtCall: s.text(5), tprtScore: s.double(6), jointBest: s.text(7),
                                   nCarriers: s.int(8), element: s.text(9), tier: s.text(10), tierNote: s.text(11),
                                   review: review, annotationOverride: ov, reClass: s.text(12),
                                   reConclusion: s.text(13), ord: s.int(14))
            out.append(SummaryRow(s: sum, contig: s.text(15) ?? "", start: s.int(16) ?? 0, end: s.int(17) ?? 0,
                                  hasReview: hasReview, verdict: s.text(18) ?? "", annClass: annClass,
                                  annNote: annNote, finalV: review?.final ?? ""))
        }
        summaryCache = out
        return out
    }

    private static func somaticTiers(_ v: String?) -> [String]? {
        guard let v, !["", "0", "no", "false"].contains(v) else { return nil }
        let t = v.trimmingCharacters(in: .whitespaces)
        if ["1", "yes", "true", "all"].contains(t.lowercased()) { return [] }
        return Array(Set(t.uppercased().filter { $0.isLetter }.map(String.init))).sorted()
    }

    private static func matches(_ r: SummaryRow, _ f: LocusFilter) -> Bool {
        let s = r.s
        if let tiers = somaticTiers(f.somatic), !tiers.isEmpty {
            guard let t = s.tier, tiers.contains(t) else { return false }
        }
        if let q = f.q, !q.isEmpty {
            let hay = [s.id, s.class, s.conclusion, s.element, s.tprtCall, r.annClass, r.annNote]
            if !hay.contains(where: { ($0 ?? "").range(of: q, options: .caseInsensitive) != nil }) { return false }
        }
        if let c = f.cls, !c.isEmpty, s.class != c { return false }
        if let c = f.call, !c.isEmpty, s.tprtCall != c { return false }
        if let m = f.minCarriers { guard let n = s.nCarriers, n >= m else { return false } }
        if let rv = f.reviewed, !rv.isEmpty {
            switch rv.lowercased() {
            case "yes", "1", "true": if r.verdict.isEmpty { return false }
            case "no", "0", "false": if !r.verdict.isEmpty { return false }
            default: if !r.hasReview || r.verdict != rv { return false }
            }
        }
        if let want = f.reclassified, s.reclassified != want { return false }
        if let fv = f.finalVerdicts, !fv.contains(r.finalV) { return false }
        return true
    }

    /// SQLite ordering of a nullable key: NULL first ascending, last descending.
    private static func cmp<T: Comparable>(_ a: T?, _ b: T?, desc: Bool) -> Int {
        switch (a, b) {
        case (nil, nil): return 0
        case (nil, _): return desc ? 1 : -1
        case (_, nil): return desc ? -1 : 1
        case let (x?, y?): return x == y ? 0 : ((x < y) != desc ? -1 : 1)
        }
    }

    private static func sorted(_ rows: [SummaryRow], _ sort: LocusSort) -> [SummaryRow] {
        func byOrd(_ a: SummaryRow, _ b: SummaryRow) -> Bool {
            let c = cmp(a.s.ord, b.s.ord, desc: false)
            return c != 0 ? c < 0 : a.s.id < b.s.id
        }
        func then(_ c: Int, _ a: SummaryRow, _ b: SummaryRow) -> Bool { c != 0 ? c < 0 : byOrd(a, b) }
        switch sort {
        case .order, .excel: return rows.sorted(by: byOrd)
        case .position:
            return rows.sorted { a, b in
                let ka = LocusID.natKey(a.contig), kb = LocusID.natKey(b.contig)
                if ka != kb { return ka < kb }
                if a.contig != b.contig { return a.contig < b.contig }
                if a.start != b.start { return a.start < b.start }
                if a.end != b.end { return a.end < b.end }
                return a.s.id < b.s.id
            }
        case .carriers: return rows.sorted { then(cmp($0.s.nCarriers, $1.s.nCarriers, desc: true), $0, $1) }
        case .carriersAsc: return rows.sorted { then(cmp($0.s.nCarriers, $1.s.nCarriers, desc: false), $0, $1) }
        case .tprtScore, .tprt: return rows.sorted { then(cmp($0.s.tprtScore, $1.s.tprtScore, desc: true), $0, $1) }
        case .tprtScoreAsc: return rows.sorted { then(cmp($0.s.tprtScore, $1.s.tprtScore, desc: false), $0, $1) }
        case .cls: return rows.sorted { then(cmp($0.s.class, $1.s.class, desc: false), $0, $1) }
        case .gap: return rows.sorted { then(cmp($0.s.gap, $1.s.gap, desc: true), $0, $1) }
        case .tier: return rows.sorted { then(cmp($0.s.tier, $1.s.tier, desc: false), $0, $1) }
        }
    }

    private func filteredSorted(_ filter: LocusFilter, _ sort: LocusSort) -> [SummaryRow] {
        Self.sorted(loadSummaries().filter { Self.matches($0, filter) }, sort)
    }

    /// The locus list (Dataset.list_loci without paging): gap-filtered, filtered, sorted.
    public func summaries(filter: LocusFilter = .init(), sort: LocusSort = .order) -> [LocusSummary] {
        sync { filteredSorted(filter, sort).map(\.s) }
    }

    /// (prev, next, 0-based index or nil, total) of `id` in the filtered + sorted list (Dataset.neighbours).
    public func neighbours(of id: String, filter: LocusFilter = .init(), sort: LocusSort = .order)
        -> (prev: String?, next: String?, index: Int?, total: Int) {
        sync {
            let ids = filteredSorted(filter, sort).map(\.s.id)
            guard let i = ids.firstIndex(of: id) else { return (nil, ids.first, nil, ids.count) }
            return (i > 0 ? ids[i - 1] : nil, i + 1 < ids.count ? ids[i + 1] : nil, i, ids.count)
        }
    }

    /// GET api/meta (Dataset.meta + annotation_classes; `key` nil).
    public func runMeta() -> RunMeta {
        sync {
            let rows = loadSummaries()
            func top(_ key: (LocusSummary) -> String?) -> [String] {
                var n: [String: Int] = [:]
                for r in rows { if let v = key(r.s) { n[v, default: 0] += 1 } }
                // ties: reverse binary order of the value — what SQLite's "GROUP BY v ORDER BY n DESC" yields
                // (verified against the gold meta.json of PD42191)
                return n.sorted { $0.value != $1.value ? $0.value > $1.value : $0.key > $1.key }.map(\.key)
            }
            let classes = top { $0.class }, calls = top { $0.tprtCall }
            var tiers: [String: Int] = [:]
            try? conn().query("SELECT id, tier FROM loci") { s in
                if LocusID.locusOK(s.text(0) ?? "") { tiers[s.text(1) ?? "null", default: 0] += 1 }
            }
            let som = tiers.isEmpty ? nil : SomaticCounts(n: tiers.values.reduce(0, +), tiers: tiers)
            return RunMeta(patient: patient, assembly: assembly, nLoci: rows.count, classes: classes, calls: calls,
                           somatic: som, annotationClasses: ReviewLogic.annotationClasses(runClasses: classes))
        }
    }

    /// Reviewer-class dropdown (Dataset.annotation_classes).
    public func annotationClasses() -> [String] { runMeta().annotationClasses ?? ReviewLogic.annotationClasses }

    /// Number of gap-OK loci with a first verdict.
    public func nReviewed() -> Int { sync { loadSummaries().filter { !$0.verdict.isEmpty }.count } }

    // MARK: - reviews

    /// Dataset.get_review: full form, or nil when the locus has no reviews row.
    public func review(_ id: String) -> Review? {
        sync {
            var r: Review?
            try? conn().query("""
                SELECT r.verdict, r.note, r.updated, r.verdict2, r.note2, r.updated2, r.ann_class, l.class
                FROM reviews r LEFT JOIN loci l ON l.id = r.locus WHERE r.locus=?
                """, [id]) { s in
                r = Review.make(verdict: s.text(0), note: s.text(1), verdict2: s.text(3), note2: s.text(4),
                                effectiveClass: ReviewLogic.effectiveClass(reviewer: s.text(6), pipeline: s.text(7)),
                                updated: s.text(2), updated2: s.text(5))
            }
            return r
        }
    }

    /// Dataset.get_annotation: {class, note, updated}; '' / nil when never set.
    public func annotation(_ id: String) -> AnnotationOverride {
        sync {
            var a = AnnotationOverride.empty
            try? conn().query("SELECT ann_class, ann_note, ann_updated FROM reviews WHERE locus=?", [id]) { s in
                a = AnnotationOverride(class: s.text(0) ?? "", note: s.text(1) ?? "", updated: s.text(2))
            }
            return a
        }
    }

    /// One BEGIN IMMEDIATE write transaction (joins an outer transaction()).
    private func immediate<T>(_ body: (SQLiteDB) throws -> T) throws -> T {
        try sync {
            let db = try writable()
            defer { summaryCache = nil }
            if txDepth > 0 { return try body(db) }
            try db.exec("BEGIN IMMEDIATE")
            do {
                let v = try body(db)
                try db.exec("COMMIT")
                return v
            } catch {
                try? db.exec("ROLLBACK")
                throw error
            }
        }
    }

    /// Dataset.set_review: first-pass verdict ("TP" / "FP" / "unsure" / ""), updated = datetime('now').
    /// CHANGING the verdict withdraws a second sign-off (verdict2 -> '', updated2 -> NULL; note2 stays);
    /// re-saving the same verdict (a note edit) leaves it alone. Never touches ann_*.
    /// `clearSecond`: also drop a second sign-off recorded earlier (a verdict set now is final by itself).
    public func setReview(_ id: String, verdict: String, note: String, clearSecond: Bool = false) throws {
        guard ReviewLogic.verdicts.contains(verdict) else { throw PTError("bad verdict '\(verdict)'") }
        try immediate { db in
            if clearSecond { try db.run("UPDATE reviews SET verdict2='', updated2=NULL WHERE locus=?", [id]) }
            try db.run("""
                INSERT INTO reviews(locus, verdict, note, updated) VALUES (?,?,?,datetime('now'))
                ON CONFLICT(locus) DO UPDATE SET
                verdict2 = CASE WHEN reviews.verdict = excluded.verdict THEN reviews.verdict2 ELSE '' END,
                updated2 = CASE WHEN reviews.verdict = excluded.verdict THEN reviews.updated2 ELSE NULL END,
                verdict=excluded.verdict, note=excluded.note, updated=excluded.updated
                """, [id, verdict, note])
        }
    }

    /// Dataset.set_review2: second sign-off; only when second_required (first verdict TP on a LINE / ALU /
    /// SVA effective class), else throws; '' clears it.
    public func setReview2(_ id: String, verdict: String, note: String) throws {
        guard ReviewLogic.verdicts.contains(verdict) else { throw PTError("bad verdict '\(verdict)'") }
        try immediate { db in
            guard let cur = review(id), cur.verdict == "TP" else {
                throw PTError("a second sign-off needs a first-pass TP")
            }
            try db.run("UPDATE reviews SET verdict2=?, note2=?, updated2=datetime('now') WHERE locus=? AND verdict='TP'",
                       [verdict, note, id])
        }
    }

    /// Dataset.set_annotation: set (or, class and note both '' after cleaning, clear) the reviewer annotation;
    /// never touches the verdict. With `.expect(v)` and a stored `updated` != v ('' counts as nil), throws
    /// StaleAnnotationError(current) and writes nothing. Class > 100 / note > 5000 chars throw. Returns the
    /// stored state (ann_updated = strftime('%Y-%m-%dT%H:%M:%fZ','now')).
    @discardableResult
    public func setAnnotation(_ id: String, class cls: String, note: String,
                              expected: AnnotationVersion = .unchecked) throws -> AnnotationOverride {
        let c = try ReviewLogic.cleanClass(cls)
        let n = try ReviewLogic.cleanNote(note)
        return try immediate { db in
            let cur = annotation(id)
            if case .expect(let v) = expected, ((v?.isEmpty ?? true) ? nil : v) != cur.updated {
                throw StaleAnnotationError(current: cur)
            }
            try db.run("""
                INSERT INTO reviews(locus, ann_class, ann_note, ann_updated) VALUES (?,?,?,strftime('%Y-%m-%dT%H:%M:%fZ','now'))
                ON CONFLICT(locus) DO UPDATE SET ann_class=excluded.ann_class, ann_note=excluded.ann_note,
                ann_updated=excluded.ann_updated
                """, [id, c, n])
            return annotation(id)
        }
    }

    /// Dataset.reviews: loci of this document with a first verdict, gap-OK, oldest review first (ties in
    /// reviews-table order), filtered on the FINAL verdict (nil = any).
    public func reviews(finalVerdicts: Set<String>? = nil) -> [ReviewRecord] {
        sync {
            var out: [ReviewRecord] = []
            try? conn().query("""
                SELECT r.locus, r.verdict, r.note, r.updated, r.verdict2, r.note2, r.updated2, r.ann_class, r.ann_note, l.class
                FROM reviews r JOIN loci l ON l.id = r.locus WHERE r.verdict != '' ORDER BY r.updated, r.rowid
                """) { s in
                let id = s.text(0) ?? ""
                guard LocusID.locusOK(id) else { return }
                let annClass = s.text(7) ?? ""
                let eff = ReviewLogic.effectiveClass(reviewer: annClass, pipeline: s.text(9))
                let v = s.text(1) ?? "", v2 = s.text(4) ?? ""
                let rec = ReviewRecord(locus: id, verdict: v, note: s.text(2) ?? "", updated: s.text(3), verdict2: v2,
                                       note2: s.text(5) ?? "", updated2: s.text(6), annClass: annClass,
                                       annNote: s.text(8) ?? "",
                                       secondRequired: ReviewLogic.secondRequired(verdict: v, cls: eff),
                                       final: ReviewLogic.finalVerdict(verdict: v, verdict2: v2, cls: eff))
                if finalVerdicts.map({ $0.contains(rec.final) }) ?? true { out.append(rec) }
            }
            return out
        }
    }

    /// Inputs of PTTree.TreeBuilder: reviewed loci with a final verdict in `finalVerdicts`, oldest review
    /// first (tree.build order). annotation* = the list columns (annotated value, else xlsx value).
    public func treeInputs(finalVerdicts: Set<String>? = nil) -> [TreeInsertionInput] {
        sync {
            reviews(finalVerdicts: finalVerdicts).compactMap { rv -> TreeInsertionInput? in
                guard let row = locusRow(rv.locus) else { return nil }
                let parsedKind = (try? LocusID.parse(rv.locus).kind) ?? (row.kind ?? "")
                return TreeInsertionInput(id: rv.locus, verdict: rv.verdict, note: rv.note, verdict2: rv.verdict2,
                                          note2: rv.note2, updated: rv.updated, annClass: rv.annClass,
                                          annotationClass: row.class, annotationElement: row.element,
                                          annotationConclusion: row.conclusion, jointCarriers: row.carriers,
                                          somatic: row.somatic, parsedKind: parsedKind)
            }
        }
    }

    // MARK: - export / legacy import

    /// Dataset.export_reviews: every gap-OK reviews row with a verdict or a reviewer annotation, in
    /// annotated-file order (ann_ord; then the rest by id). Values are nil where the Python has None.
    public func exportReviews() -> [[String: String?]] {
        sync {
            var out: [[String: String?]] = []
            try? conn().query("""
                SELECT r.locus, r.verdict, r.note, r.updated, r.verdict2, r.note2, r.updated2, r.ann_class, r.ann_note,
                       r.ann_updated, l.class, l.element, l.conclusion, l.tprt_call
                FROM reviews r LEFT JOIN loci l ON l.id = r.locus
                WHERE (r.verdict != '' OR r.ann_class != '' OR r.ann_note != '')
                ORDER BY l.ann_ord IS NULL, l.ann_ord, r.locus
                """) { s in
                let id = s.text(0) ?? ""
                guard LocusID.locusOK(id) else { return }
                let v = s.text(1) ?? "", v2 = s.text(4) ?? ""
                let annClass = s.text(7) ?? "", annNote = s.text(8) ?? ""
                let eff = ReviewLogic.effectiveClass(reviewer: annClass, pipeline: s.text(10))
                out.append([
                    "locus": id, "verdict": v, "review_note": s.text(2), "review_updated": s.text(3),
                    "second_required": ReviewLogic.secondRequired(verdict: v, cls: eff) ? "yes" : "",
                    "verdict2": v2, "review2_note": s.text(5), "review2_updated": s.text(6),
                    "verdict_final": ReviewLogic.finalVerdict(verdict: v, verdict2: v2, cls: eff),
                    "class_pipeline": s.text(10), "element_pipeline": s.text(11), "conclusion_pipeline": s.text(12),
                    "tprt_call_pipeline": s.text(13), "class_reviewer": annClass, "annotation_note": annNote,
                    "annotation_updated": (annClass.isEmpty && annNote.isEmpty) ? nil : s.text(9),
                    "class_effective": eff])
            }
            return out
        }
    }

    /// GET api/reviews.tsv body: header + one line per exportReviews() row (tabs/newlines in values -> ' ').
    public func exportReviewsTSV() -> String {
        func cell(_ v: String??) -> String {
            guard let v = v ?? nil else { return "" }
            return v.replacingOccurrences(of: "\t", with: " ").replacingOccurrences(of: "\r", with: " ")
                .replacingOccurrences(of: "\n", with: " ")
        }
        var lines = [Self.exportColumns.joined(separator: "\t")]
        for r in exportReviews() { lines.append(Self.exportColumns.map { cell(r[$0]) }.joined(separator: "\t")) }
        return lines.joined(separator: "\n") + "\n"
    }

    /// Copies the rows of a Python `.review/<P>.reviews.sqlite` (any schema age: missing columns get the
    /// migration defaults) into this document. The source is opened read-only + immutable (never written).
    /// `overwrite`: replace rows that exist here (else keep them). Returns the number of rows written.
    @discardableResult
    public func importLegacyReviews(from source: URL, overwrite: Bool = true) throws -> Int {
        let enc = source.path.addingPercentEncoding(withAllowedCharacters: .urlPathAllowed) ?? source.path
        let src = try SQLiteDB(path: "file:\(enc)?mode=ro&immutable=1", flags: SQLITE_OPEN_READONLY | SQLITE_OPEN_URI)
        defer { src.close() }
        var have = Set<String>()
        try src.query("PRAGMA table_info(reviews)") { have.insert($0.text(1) ?? "") }
        guard have.contains("locus") else { throw PTError("\(source.lastPathComponent) has no reviews table") }
        // (column, NOT NULL default or nil for a nullable column)
        let cols: [(String, String?)] = [("verdict", "''"), ("note", "''"), ("updated", nil), ("ann_class", "''"),
                                         ("ann_note", "''"), ("ann_updated", nil), ("verdict2", "''"),
                                         ("note2", "''"), ("updated2", nil)]
        let sel = cols.map { c, def -> String in
            guard have.contains(c) else { return def ?? "NULL" }
            return def.map { "COALESCE(\(c), \($0))" } ?? c
        }
        var rows: [[SQLBindable]] = []
        try src.query("SELECT locus, \(sel.joined(separator: ", ")) FROM reviews ORDER BY rowid") { s in
            var r: [SQLBindable] = [s.text(0) ?? ""]
            for i in 1...cols.count { r.append(s.text(Int32(i))) }
            rows.append(r)
        }
        let verb = overwrite ? "INSERT OR REPLACE" : "INSERT OR IGNORE"
        let sql = "\(verb) INTO reviews (locus, \(cols.map(\.0).joined(separator: ", "))) VALUES (\(Array(repeating: "?", count: cols.count + 1).joined(separator: ",")))"
        var n = 0
        try transaction {
            let db = try writable()
            for r in rows {
                try db.run(sql, r)
                n += db.changes
            }
            summaryCache = nil
        }
        return n
    }

    // MARK: - re-classification

    /// Writes the PTRules result of one locus (re_updated = now, UTC ISO ms). Pipeline columns are untouched.
    public func setReclassification(_ id: String, class cls: String?, conclusion: String?, notes: [String],
                                    rulesVersion: String) throws {
        try sync {
            let db = try writable()
            try db.run("""
                UPDATE loci SET re_class=?, re_conclusion=?, re_notes=?, re_rules=?,
                re_updated=strftime('%Y-%m-%dT%H:%M:%fZ','now') WHERE id=?
                """, [cls, conclusion, Self.jsonText(notes), rulesVersion, id])
            summaryCache = nil
        }
    }

    /// Ids whose stored `re_rules` differs from `rulesVersion` (incl. never classified), xlsx order.
    public func lociNeedingReclassification(rulesVersion: String) -> [String] {
        sync {
            var out: [String] = []
            try? conn().query("SELECT id FROM loci WHERE re_rules IS NULL OR re_rules != ? ORDER BY ord IS NULL, ord, id",
                              [rulesVersion]) { out.append($0.text(0) ?? "") }
            return out
        }
    }
}

// MARK: - LRU

final class LRU<V> {
    var limit: Int { didSet { trim() } }
    private var map: [String: V] = [:]
    private var order: [String] = []      // most recent last (a few entries)
    init(limit: Int) { self.limit = max(0, limit) }
    func get(_ k: String) -> V? {
        guard let v = map[k] else { return nil }
        if let i = order.firstIndex(of: k) { order.remove(at: i) }
        order.append(k)
        return v
    }
    func put(_ k: String, _ v: V) {
        if map.updateValue(v, forKey: k) != nil, let i = order.firstIndex(of: k) { order.remove(at: i) }
        order.append(k)
        trim()
    }
    func remove(_ k: String) {
        map[k] = nil
        if let i = order.firstIndex(of: k) { order.remove(at: i) }
    }
    func removeAll() { map.removeAll(); order.removeAll() }
    var count: Int { map.count }
    var keys: [String] { order }
    private func trim() {
        while order.count > max(0, limit) { map[order.removeFirst()] = nil }
    }
}
