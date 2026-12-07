// Minimal SQLite3 C-API wrapper (internal to PTStore). Not thread-safe by itself: DocumentStore
// serialises every call through its lock.
import Foundation
import SQLite3
import PTBase

let SQLITE_TRANSIENT = unsafeBitCast(-1, to: sqlite3_destructor_type.self)

enum SQLValue: Equatable {
    case null, int(Int64), double(Double), text(String), blob(Data)
}

protocol SQLBindable { var sqlValue: SQLValue { get } }
extension Int: SQLBindable { var sqlValue: SQLValue { .int(Int64(self)) } }
extension Int64: SQLBindable { var sqlValue: SQLValue { .int(self) } }
extension Int32: SQLBindable { var sqlValue: SQLValue { .int(Int64(self)) } }
extension Double: SQLBindable { var sqlValue: SQLValue { .double(self) } }
extension String: SQLBindable { var sqlValue: SQLValue { .text(self) } }
extension Data: SQLBindable { var sqlValue: SQLValue { .blob(self) } }
extension Optional: SQLBindable where Wrapped: SQLBindable {
    var sqlValue: SQLValue { self?.sqlValue ?? .null }
}

final class SQLiteDB {
    private(set) var handle: OpaquePointer?
    let path: String

    init(path: String, flags: Int32) throws {
        self.path = path
        var h: OpaquePointer?
        let rc = sqlite3_open_v2(path, &h, flags, nil)
        if rc != SQLITE_OK {
            let msg = h.map { String(cString: sqlite3_errmsg($0)) } ?? "rc \(rc)"
            if let h { sqlite3_close_v2(h) }
            throw PTError("cannot open \(path): \(msg)")
        }
        handle = h
        sqlite3_extended_result_codes(h, 1)
    }

    deinit { close() }

    func close() {
        if let h = handle { sqlite3_close_v2(h); handle = nil }
    }

    var errmsg: String { handle.map { String(cString: sqlite3_errmsg($0)) } ?? "closed" }

    func exec(_ sql: String) throws {
        guard let h = handle else { throw PTError("database is closed") }
        var err: UnsafeMutablePointer<CChar>?
        if sqlite3_exec(h, sql, nil, nil, &err) != SQLITE_OK {
            let m = err.map { String(cString: $0) } ?? errmsg
            sqlite3_free(err)
            throw PTError("sqlite: \(m) [\(sql.prefix(120))]")
        }
    }

    func prepare(_ sql: String) throws -> Statement {
        guard let h = handle else { throw PTError("database is closed") }
        var st: OpaquePointer?
        if sqlite3_prepare_v2(h, sql, -1, &st, nil) != SQLITE_OK {
            throw PTError("sqlite prepare: \(errmsg) [\(sql.prefix(160))]")
        }
        return Statement(st!, db: self)
    }

    /// Run a statement for its side effects.
    func run(_ sql: String, _ args: [SQLBindable] = []) throws {
        let st = try prepare(sql)
        try st.bind(args)
        try st.stepDone()
    }

    /// All rows.
    func query(_ sql: String, _ args: [SQLBindable] = [], _ row: (Statement) throws -> Void) throws {
        let st = try prepare(sql)
        try st.bind(args)
        while try st.step() { try row(st) }
    }

    func scalarInt(_ sql: String, _ args: [SQLBindable] = []) throws -> Int64? {
        var v: Int64?
        try query(sql, args) { v = $0.isNull(0) ? nil : $0.int64(0) }
        return v
    }

    var changes: Int { handle.map { Int(sqlite3_changes($0)) } ?? 0 }
}

final class Statement {
    private var st: OpaquePointer?
    unowned let db: SQLiteDB

    init(_ st: OpaquePointer, db: SQLiteDB) { self.st = st; self.db = db }
    deinit { sqlite3_finalize(st) }

    func bind(_ args: [SQLBindable]) throws {
        sqlite3_reset(st)
        sqlite3_clear_bindings(st)
        for (i, a) in args.enumerated() {
            let idx = Int32(i + 1)
            let rc: Int32
            switch a.sqlValue {
            case .null: rc = sqlite3_bind_null(st, idx)
            case .int(let v): rc = sqlite3_bind_int64(st, idx, v)
            case .double(let v): rc = sqlite3_bind_double(st, idx, v)
            case .text(let v): rc = sqlite3_bind_text(st, idx, v, -1, SQLITE_TRANSIENT)
            case .blob(let v):
                rc = v.withUnsafeBytes { p in
                    sqlite3_bind_blob(st, idx, p.baseAddress ?? UnsafeRawPointer(bitPattern: 1)!, Int32(v.count), SQLITE_TRANSIENT)
                }
            }
            if rc != SQLITE_OK { throw PTError("sqlite bind \(idx): \(db.errmsg)") }
        }
    }

    /// true = a row is available, false = done.
    func step() throws -> Bool {
        let rc = sqlite3_step(st)
        if rc == SQLITE_ROW { return true }
        if rc == SQLITE_DONE { return false }
        throw PTError("sqlite step: \(db.errmsg)")
    }

    func stepDone() throws {
        while try step() {}
    }

    func isNull(_ i: Int32) -> Bool { sqlite3_column_type(st, i) == SQLITE_NULL }
    func int64(_ i: Int32) -> Int64 { sqlite3_column_int64(st, i) }
    func int(_ i: Int32) -> Int? { isNull(i) ? nil : Int(sqlite3_column_int64(st, i)) }
    func double(_ i: Int32) -> Double? { isNull(i) ? nil : sqlite3_column_double(st, i) }
    func text(_ i: Int32) -> String? {
        guard !isNull(i), let p = sqlite3_column_text(st, i) else { return nil }
        let n = Int(sqlite3_column_bytes(st, i))
        return String(decoding: UnsafeRawBufferPointer(start: p, count: n), as: UTF8.self)
    }
    func blob(_ i: Int32) -> Data? {
        guard !isNull(i) else { return nil }
        let n = Int(sqlite3_column_bytes(st, i))
        guard n > 0, let p = sqlite3_column_blob(st, i) else { return Data() }
        return Data(bytes: p, count: n)
    }
    var columnCount: Int32 { sqlite3_column_count(st) }
    func columnName(_ i: Int32) -> String { String(cString: sqlite3_column_name(st, i)) }
}
