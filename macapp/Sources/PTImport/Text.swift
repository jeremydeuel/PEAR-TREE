import Foundation
import PTBase

enum Text {
    /// data.py `_num`: "" -> null; numeric strings -> number (finite only); else the string.
    static func num(_ s: Substring) -> JSONValue {
        if s.isEmpty { return .null }
        let t = s.trimmingCharacters(in: .whitespaces)
        guard !t.isEmpty else { return .string(String(s)) }
        // only decimal-literal characters (rejects hex floats / "inf" / "nan" that Swift or Python would treat specially)
        for u in t.utf8 where !(u >= 48 && u <= 57) && u != 43 && u != 45 && u != 46 && u != 101 && u != 69 {
            return .string(String(s))
        }
        if let i = Int(t) { return .number(Double(i)) }
        if let d = Double(t), d.isFinite { return .number(d) }
        return .string(String(s))
    }
    static func num(_ s: String) -> JSONValue { num(s[...]) }

    /// (head, tail) around the LAST occurrence of `sep`; head = "" when absent (Python rpartition).
    static func rpartition(_ s: Substring, _ sep: Character) -> (Substring, Substring) {
        guard let i = s.lastIndex(of: sep) else { return ("", s) }
        return (s[s.startIndex..<i], s[s.index(after: i)...])
    }

    /// Bytes before the first TAB (cheap pre-filter for 100s-of-MB files).
    static func firstField(_ line: String) -> Substring {
        let end = line.utf8.firstIndex(of: 9) ?? line.utf8.endIndex
        return line[line.startIndex..<end]
    }

    /// data.py `_split_case`: R = ALIGNED + clip, L = clip + ALIGNED. Lower case (ASCII a-z) = clip.
    static func splitCase(_ seq: String, side: String) -> SideRecord {
        let b = Array(seq.utf8)
        func lower(_ c: UInt8) -> Bool { c >= 97 && c <= 122 }
        if side == "R" {
            var i = b.count
            while i > 0 && lower(b[i - 1]) { i -= 1 }
            return SideRecord(insert: String(decoding: b[i...], as: UTF8.self), flank: String(decoding: b[..<i], as: UTF8.self))
        }
        var i = 0
        while i < b.count && lower(b[i]) { i += 1 }
        return SideRecord(insert: String(decoding: b[..<i], as: UTF8.self), flank: String(decoding: b[i...], as: UTF8.self))
    }
}

public struct ParsedLocusID: Sendable, Equatable {
    public var id: String, contig: String, start: Int, end: Int, gap: Int?, kind: String
    public var oneSidedToken: String?, tokenOn: String?
}

/// data.py `parse_locus_id`.
public func parseLocusID(_ id: String) throws -> ParsedLocusID {
    guard let colon = id.lastIndex(of: ":") else { throw PTError("bad locus id \(id)") }
    let contig = String(id[id.startIndex..<colon])
    let coords = id[id.index(after: colon)...]
    guard let dash = coords.firstIndex(of: "-") else { throw PTError("bad locus id \(id)") }
    let a = String(coords[coords.startIndex..<dash]), b = String(coords[coords.index(after: dash)...])
    var token: String? = nil
    var tokenOn: String? = nil
    func value(_ x: String, _ on: String) throws -> Int {
        for p in ["polyA_", "disc_", "oneside_"] where x.hasPrefix(p) {
            let rest = x.dropFirst(p.count)
            if !rest.isEmpty, rest.utf8.allSatisfy({ $0 >= 48 && $0 <= 57 }), let n = Int(rest) {
                token = x; tokenOn = on; return n
            }
        }
        guard let n = Int(x) else { throw PTError("bad locus id \(id)") }
        return n
    }
    let s = try value(a, "start"), e = try value(b, "end")
    if token != nil { return ParsedLocusID(id: id, contig: contig, start: s, end: e, gap: nil, kind: "ONE_SIDED", oneSidedToken: token, tokenOn: tokenOn) }
    let gap = e - s
    return ParsedLocusID(id: id, contig: contig, start: s, end: e, gap: gap, kind: gap > 0 ? "TSD" : (gap == 0 ? "BLUNT" : "DELETION"),
                         oneSidedToken: nil, tokenOn: nil)
}
