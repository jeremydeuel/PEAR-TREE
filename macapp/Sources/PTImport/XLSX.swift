// Minimal .xlsx reader: `unzip -p` + XMLParser. Mirrors what openpyxl (read_only, data_only) yields to data.py:
// shared / inline / formula strings -> string, numeric cell -> int-valued number unless it has "." / "e" / "E",
// bool, error text -> string, empty/omitted cells -> null.
import Foundation
import PTBase

public enum XLSX {
    /// Rows of one sheet as arrays of JSONValue, positions = column index (A = 0). `rowNumber` = the sheet's 1-based r.
    public struct Row: Sendable { public var number: Int; public var cells: [JSONValue] }

    public static func readSheet(path: String, sheet: String) throws -> [Row] {
        guard let unzip = Subprocess.locate("unzip") else { throw PTError("unzip not found") }
        let names = Set(String(decoding: try Subprocess.run(unzip, ["-Z1", path]), as: UTF8.self)
            .split(separator: "\n").map(String.init))
        func member(_ n: String) throws -> Data? {
            names.contains(n) ? try Subprocess.run(unzip, ["-p", path, n]) : nil
        }
        guard let wb = try member("xl/workbook.xml") else { throw PTError("\(path): no xl/workbook.xml") }
        let rid = try Rels.sheetRid(wb, name: sheet)
        guard let rid else { throw PTError("\(path): no sheet named \(sheet)") }
        var target = "worksheets/sheet1.xml"
        if let rels = try member("xl/_rels/workbook.xml.rels") {
            guard let t = Rels.target(rels, id: rid) else { throw PTError("\(path): no relationship \(rid)") }
            target = t
        }
        let file = target.hasPrefix("/") ? String(target.dropFirst()) : "xl/" + target
        guard let sheetData = try member(file) else { throw PTError("\(path): missing \(file)") }
        var shared: [String] = []
        if let ss = try member("xl/sharedStrings.xml") { shared = SharedStrings.parse(ss) }
        return try SheetParser.parse(sheetData, shared: shared)
    }

    /// Header + data rows of a "table" sheet: for data row i (0-based = sheet row number - 2) an ordered
    /// [(header, value)] exactly like data.py's `{h: v for h, v in zip(header, vals) if h}`.
    static func columnIndex(_ ref: Substring) -> Int {
        var n = 0
        for u in ref.utf8 {
            if u >= 65 && u <= 90 { n = n * 26 + Int(u - 64) } else if u >= 97 && u <= 122 { n = n * 26 + Int(u - 96) } else { break }
        }
        return n - 1
    }
}

private enum Rels {
    final class SheetsDelegate: NSObject, XMLParserDelegate {
        var name: String, rid: String?
        init(name: String) { self.name = name }
        func parser(_ p: XMLParser, didStartElement e: String, namespaceURI: String?, qualifiedName: String?, attributes a: [String: String]) {
            if e == "sheet", a["name"] == name { rid = a["r:id"] ?? a.first { $0.key.hasSuffix(":id") }?.value }
        }
    }
    static func sheetRid(_ data: Data, name: String) throws -> String? {
        let d = SheetsDelegate(name: name)
        let p = XMLParser(data: data); p.delegate = d; p.parse()
        return d.rid
    }
    final class RelDelegate: NSObject, XMLParserDelegate {
        var id: String, target: String?
        init(id: String) { self.id = id }
        func parser(_ p: XMLParser, didStartElement e: String, namespaceURI: String?, qualifiedName: String?, attributes a: [String: String]) {
            if e == "Relationship", a["Id"] == id { target = a["Target"] }
        }
    }
    static func target(_ data: Data, id: String) -> String? {
        let d = RelDelegate(id: id)
        let p = XMLParser(data: data); p.delegate = d; p.parse()
        return d.target
    }
}

private enum SharedStrings {
    final class D: NSObject, XMLParserDelegate {
        var out: [String] = []
        var cur = "", inSI = false, inT = false, skip = 0
        func parser(_ p: XMLParser, didStartElement e: String, namespaceURI: String?, qualifiedName: String?, attributes a: [String: String]) {
            switch e {
            case "si": inSI = true; cur = ""
            case "rPh", "phoneticPr": skip += 1
            case "t": if inSI && skip == 0 { inT = true }
            default: break
            }
        }
        func parser(_ p: XMLParser, foundCharacters s: String) { if inT { cur += s } }
        func parser(_ p: XMLParser, didEndElement e: String, namespaceURI: String?, qualifiedName: String?) {
            switch e {
            case "t": inT = false
            case "rPh", "phoneticPr": skip -= 1
            case "si": out.append(cur); inSI = false
            default: break
            }
        }
    }
    static func parse(_ data: Data) -> [String] {
        let d = D(); let p = XMLParser(data: data); p.delegate = d; p.parse(); return d.out
    }
}

private enum SheetParser {
    final class D: NSObject, XMLParserDelegate {
        let shared: [String]
        var rows: [XLSX.Row] = []
        var rowNo = 0, rowCells: [JSONValue] = [], dimWidth: Int? = nil
        // cell state
        var inCell = false, cellType = "", cellCol = 0, vText: String? = nil, isText: String? = nil
        var inV = false, inIS = false, inT = false, skip = 0, sawIS = false
        init(shared: [String]) { self.shared = shared }

        func parser(_ p: XMLParser, didStartElement e: String, namespaceURI: String?, qualifiedName: String?, attributes a: [String: String]) {
            switch e {
            case "dimension":
                if let ref = a["ref"], let colon = ref.firstIndex(of: ":") {
                    let w = XLSX.columnIndex(ref[ref.index(after: colon)...]) + 1
                    dimWidth = w > 0 ? w : nil
                }
            case "row":
                rowNo = a["r"].flatMap(Int.init) ?? (rowNo + 1)
                rowCells = []
            case "c":
                inCell = true; vText = nil; isText = nil; sawIS = false
                cellType = a["t"] ?? "n"
                if let r = a["r"] { cellCol = XLSX.columnIndex(Substring(r)) } else { cellCol = rowCells.count }
            case "v": if inCell { inV = true; vText = "" }
            case "is": if inCell { inIS = true; sawIS = true; isText = "" }
            case "rPh", "phoneticPr": skip += 1
            case "t": if inIS && skip == 0 { inT = true }
            default: break
            }
        }
        func parser(_ p: XMLParser, foundCharacters s: String) {
            if inV { vText! += s } else if inT { isText! += s }
        }
        func parser(_ p: XMLParser, didEndElement e: String, namespaceURI: String?, qualifiedName: String?) {
            switch e {
            case "v": inV = false
            case "t": inT = false
            case "is": inIS = false
            case "rPh", "phoneticPr": skip -= 1
            case "c":
                inCell = false
                let val = value()
                while rowCells.count <= cellCol { rowCells.append(.null) }
                rowCells[cellCol] = val
            case "row":
                if let w = dimWidth, rowCells.count < w { rowCells += [JSONValue](repeating: .null, count: w - rowCells.count) }
                rows.append(XLSX.Row(number: rowNo, cells: rowCells))
            default: break
            }
        }
        func value() -> JSONValue {
            switch cellType {
            case "s":
                guard let v = vText, let i = Int(v.trimmingCharacters(in: .whitespaces)), i >= 0, i < shared.count else { return .null }
                return .string(shared[i])
            case "inlineStr": return sawIS ? .string(isText ?? "") : .null
            case "str", "e", "d": return vText.map { .string($0) } ?? .null
            case "b": return vText.map { .bool($0.trimmingCharacters(in: .whitespaces) == "1") } ?? .null
            default:
                guard let v = vText?.trimmingCharacters(in: .whitespaces), !v.isEmpty else { return .null }
                if v.contains(".") || v.contains("e") || v.contains("E") { return Double(v).map { .number($0) } ?? .string(v) }
                if let i = Int(v) { return .number(Double(i)) }
                return Double(v).map { .number($0) } ?? .string(v)
            }
        }
    }
    static func parse(_ data: Data, shared: [String]) throws -> [XLSX.Row] {
        let d = D(shared: shared)
        let p = XMLParser(data: data); p.delegate = d
        guard p.parse() else { throw PTError("xlsx sheet XML: \(p.parserError?.localizedDescription ?? "parse error")") }
        return d.rows
    }
}
