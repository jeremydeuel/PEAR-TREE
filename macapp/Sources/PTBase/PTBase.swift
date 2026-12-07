// PTBase — small shared utilities (owned by the lead; workers: do not edit, ask for additions).
import Foundation
import zlib
import Compression

public struct PTError: Error, CustomStringConvertible {
    public let message: String
    public init(_ message: String) { self.message = message }
    public var description: String { message }
}

// MARK: - Sequences

public enum Seq {
    private static let comp: [UInt8] = {
        var t = [UInt8](repeating: UInt8(ascii: "N"), count: 256)
        for i in 0..<256 { t[i] = UInt8(i) }
        let pairs: [(Character, Character)] = [("A", "T"), ("C", "G"), ("G", "C"), ("T", "A"), ("N", "N"),
                                               ("a", "t"), ("c", "g"), ("g", "c"), ("t", "a"), ("n", "n")]
        for (a, b) in pairs { t[Int(a.asciiValue!)] = b.asciiValue! }
        return t
    }()

    /// Reverse complement; case is preserved (lower case = clipped / inserted bases).
    public static func revcomp(_ s: String) -> String {
        var out = [UInt8](); out.reserveCapacity(s.utf8.count)
        for b in s.utf8.reversed() { out.append(comp[Int(b)]) }
        return String(decoding: out, as: UTF8.self)
    }

    public static func revcomp(_ s: [UInt8]) -> [UInt8] { s.reversed().map { comp[Int($0)] } }
}

// MARK: - Streaming gzip / plain text lines (constant memory)

/// Reads a (b)gzip or plain text file line by line through zlib. Never holds more than one line plus
/// a 1 MiB buffer, so multi-GB pipeline files (reads.fa.gz, joint.tsv) can be scanned in constant memory.
public final class LineReader {
    private var gz: gzFile?
    private var buf: [CChar]

    public init(path: String, bufferSize: Int = 1 << 20) throws {
        guard let g = gzopen(path, "rb") else { throw PTError("cannot open \(path)") }
        gzbuffer(g, 1 << 20)
        gz = g
        buf = [CChar](repeating: 0, count: bufferSize)
    }

    deinit { close() }

    public func close() { if let g = gz { gzclose(g); gz = nil } }

    /// Next line without its trailing newline, or nil at EOF. Lines longer than the buffer are joined.
    public func next() -> String? {
        guard let g = gz else { return nil }
        var acc: String? = nil
        while true {
            let ok = buf.withUnsafeMutableBufferPointer { gzgets(g, $0.baseAddress, Int32($0.count)) }
            if ok == nil { return acc }
            let n = strlen(buf)
            let complete = n > 0 && buf[n - 1] == 10
            var end = complete ? n - 1 : n
            if end > 0 && buf[end - 1] == 13 { end -= 1 }
            let piece = buf.withUnsafeBufferPointer {
                String(decoding: UnsafeRawBufferPointer(rebasing: UnsafeRawBufferPointer($0)[0..<end]), as: UTF8.self)
            }
            acc = acc.map { $0 + piece } ?? piece
            if complete || gzeof(g) != 0 { return acc }
        }
    }

    /// Calls `body` for every line; return false to stop early.
    public func forEachLine(_ body: (String) throws -> Bool) rethrows {
        while let l = next() { if try !body(l) { break } }
    }
}

// MARK: - Blob compression (document payloads)

public enum Blob {
    /// zlib-deflate (raw DEFLATE via Compression.framework). Empty input -> empty output.
    public static func compress(_ data: Data) -> Data { run(data, COMPRESSION_STREAM_ENCODE) }
    public static func decompress(_ data: Data) -> Data { run(data, COMPRESSION_STREAM_DECODE) }

    private static func run(_ input: Data, _ op: compression_stream_operation) -> Data {
        if input.isEmpty { return Data() }
        let streamPtr = UnsafeMutablePointer<compression_stream>.allocate(capacity: 1)
        defer { streamPtr.deallocate() }
        guard compression_stream_init(streamPtr, op, COMPRESSION_ZLIB) == COMPRESSION_STATUS_OK else { return Data() }
        defer { compression_stream_destroy(streamPtr) }
        let cap = 1 << 16
        let dst = UnsafeMutablePointer<UInt8>.allocate(capacity: cap)
        defer { dst.deallocate() }
        var out = Data()
        input.withUnsafeBytes { (src: UnsafeRawBufferPointer) in
            streamPtr.pointee.src_ptr = src.bindMemory(to: UInt8.self).baseAddress!
            streamPtr.pointee.src_size = src.count
            while true {
                streamPtr.pointee.dst_ptr = dst
                streamPtr.pointee.dst_size = cap
                let st = compression_stream_process(streamPtr, Int32(COMPRESSION_STREAM_FINALIZE.rawValue))
                out.append(dst, count: cap - streamPtr.pointee.dst_size)
                if st != COMPRESSION_STATUS_OK { break }
            }
        }
        return out
    }
}

// MARK: - Subprocesses (samtools / tabix / minimap2 / unzip at import time only)

public enum Subprocess {
    /// Runs a tool and returns its stdout. Throws on a non-zero exit (stderr tail in the message).
    @discardableResult
    public static func run(_ exe: String, _ args: [String], stdin: Data? = nil) throws -> Data {
        var out = Data()
        try stream(exe, args, stdin: stdin) { out.append($0) }
        return out
    }

    /// Runs a tool and hands stdout to `onChunk` as it arrives (constant memory for large outputs).
    public static func stream(_ exe: String, _ args: [String], stdin: Data? = nil,
                              onChunk: (Data) throws -> Void) throws {
        let p = Process()
        p.executableURL = URL(fileURLWithPath: exe)
        p.arguments = args
        let outPipe = Pipe(), errPipe = Pipe()
        p.standardOutput = outPipe
        p.standardError = errPipe
        var errData = Data()
        let errQ = DispatchQueue(label: "ptbase.subprocess.stderr")
        let errDone = DispatchSemaphore(value: 0)
        errQ.async {
            while true {
                let d = errPipe.fileHandleForReading.availableData
                if d.isEmpty { break }
                errData.append(d)
                if errData.count > 1 << 16 { errData = errData.suffix(1 << 15) }
            }
            errDone.signal()
        }
        if let stdin {
            let inPipe = Pipe()
            p.standardInput = inPipe
            try p.run()
            DispatchQueue.global().async {
                inPipe.fileHandleForWriting.write(stdin)
                try? inPipe.fileHandleForWriting.close()
            }
        } else {
            p.standardInput = FileHandle.nullDevice
            try p.run()
        }
        var bodyError: Error?
        while true {
            let d = outPipe.fileHandleForReading.availableData
            if d.isEmpty { break }
            if bodyError == nil {
                do { try onChunk(d) } catch { bodyError = error; p.terminate() }
            }
        }
        p.waitUntilExit()
        errDone.wait()
        if let bodyError { throw bodyError }
        if p.terminationStatus != 0 {
            let tail = String(decoding: errData.suffix(2000), as: UTF8.self)
            throw PTError("\(exe) exited \(p.terminationStatus): \(tail)")
        }
    }

    /// Splits a byte stream into lines; feed chunks, get complete lines.
    public struct LineSplitter {
        private var rest = Data()
        public init() {}
        public mutating func feed(_ chunk: Data, _ onLine: (Substring) throws -> Void) rethrows {
            rest.append(chunk)
            guard let lastNL = rest.lastIndex(of: 10) else { return }
            let text = String(decoding: rest[rest.startIndex..<lastNL], as: UTF8.self)
            rest = Data(rest[rest.index(after: lastNL)...])
            for l in text.split(separator: "\n", omittingEmptySubsequences: false) { try onLine(l) }
        }
        public mutating func finish(_ onLine: (Substring) throws -> Void) rethrows {
            if !rest.isEmpty { try onLine(Substring(String(decoding: rest, as: UTF8.self))); rest = Data() }
        }
    }

    /// First existing path of a tool: explicit override, then Homebrew, then /usr/local, /usr/bin.
    public static func locate(_ tool: String, override: String? = nil) -> String? {
        let cands = [override, "/opt/homebrew/bin/\(tool)", "/usr/local/bin/\(tool)", "/usr/bin/\(tool)"].compactMap { $0 }
        return cands.first { FileManager.default.isExecutableFile(atPath: $0) }
    }
}

// MARK: - Loose JSON (pipeline rows with arbitrary columns)

public enum JSONValue: Codable, Equatable, Sendable {
    case null, bool(Bool), number(Double), string(String), array([JSONValue]), object([String: JSONValue])

    public init(from decoder: Decoder) throws {
        let c = try decoder.singleValueContainer()
        if c.decodeNil() { self = .null }
        else if let b = try? c.decode(Bool.self) { self = .bool(b) }
        else if let n = try? c.decode(Double.self) { self = .number(n) }
        else if let s = try? c.decode(String.self) { self = .string(s) }
        else if let a = try? c.decode([JSONValue].self) { self = .array(a) }
        else { self = .object(try c.decode([String: JSONValue].self)) }
    }

    public func encode(to encoder: Encoder) throws {
        var c = encoder.singleValueContainer()
        switch self {
        case .null: try c.encodeNil()
        case .bool(let b): try c.encode(b)
        case .number(let n):
            if n == n.rounded(), abs(n) < 9.0e15 { try c.encode(Int64(n)) } else { try c.encode(n) }
        case .string(let s): try c.encode(s)
        case .array(let a): try c.encode(a)
        case .object(let o): try c.encode(o)
        }
    }

    public var string: String? { if case .string(let s) = self { return s }; return nil }
    public var double: Double? { if case .number(let n) = self { return n }; return nil }
    public var int: Int? { double.map { Int($0) } }
    public var array: [JSONValue]? { if case .array(let a) = self { return a }; return nil }
    public var object: [String: JSONValue]? { if case .object(let o) = self { return o }; return nil }
    public subscript(key: String) -> JSONValue? { object?[key] }

    /// Display text for a table cell ("" for null; integers without ".0").
    public var text: String {
        switch self {
        case .null: return ""
        case .bool(let b): return b ? "true" : "false"
        case .number(let n): return n == n.rounded() && abs(n) < 9.0e15 ? String(Int64(n)) : String(n)
        case .string(let s): return s
        case .array(let a): return a.map(\.text).joined(separator: ", ")
        case .object: return "{…}"
        }
    }
}
