import XCTest
import Foundation
import SQLite3
import PTBase
import PTModels
@testable import PTTree

let macappDir = URL(fileURLWithPath: #filePath).deletingLastPathComponent().deletingLastPathComponent().deletingLastPathComponent()
let fixturesDir = macappDir.appendingPathComponent(".fixtures")
let staticDir = macappDir.deletingLastPathComponent().appendingPathComponent("insertion_review/static")

struct LociList: Codable { var total: Int; var rows: [LocusSummary] }

/// Tree inputs for one fixture run, built from the gold locus JSON + a COPY of the legacy reviews file
/// (what DocumentStore.treeInputs returns for a document imported from that run).
func goldInputs(_ p: String) throws -> [TreeInsertionInput] {
    let gold = fixturesDir.appendingPathComponent("gold/\(p)")
    guard FileManager.default.fileExists(atPath: gold.path) else { throw XCTSkip("no .fixtures") }
    let list = try PTJSON.decode(LociList.self, from: Data(contentsOf: gold.appendingPathComponent("loci.json"))).rows
    let byID = Dictionary(uniqueKeysWithValues: list.map { ($0.id, $0) })
    let tmp = FileManager.default.temporaryDirectory.appendingPathComponent("pttree-\(UUID().uuidString).sqlite")
    try FileManager.default.copyItem(at: fixturesDir.appendingPathComponent("runs/\(p)/.review/\(p).reviews.sqlite"), to: tmp)
    defer { try? FileManager.default.removeItem(at: tmp) }
    var db: OpaquePointer?
    guard sqlite3_open_v2(tmp.path, &db, SQLITE_OPEN_READONLY, nil) == SQLITE_OK else { throw PTError("open") }
    defer { sqlite3_close(db) }
    var st: OpaquePointer?
    sqlite3_prepare_v2(db, "SELECT locus, verdict, note, verdict2, note2, updated, ann_class FROM reviews WHERE verdict != '' ORDER BY updated, rowid", -1, &st, nil)
    defer { sqlite3_finalize(st) }
    func col(_ i: Int32) -> String? { sqlite3_column_text(st, i).map { String(cString: $0) } }
    var out: [TreeInsertionInput] = []
    while sqlite3_step(st) == SQLITE_ROW {
        let id = col(0)!
        guard let row = byID[id] else { continue }
        let f = gold.appendingPathComponent("locus/\(id.replacingOccurrences(of: ":", with: "_")).json")
        let d = try PTJSON.decode(LocusDetail.self, from: Data(contentsOf: f))
        out.append(TreeInsertionInput(id: id, verdict: col(1) ?? "", note: col(2) ?? "", verdict2: col(3) ?? "",
                                      note2: col(4) ?? "", updated: col(5), annClass: col(6) ?? "",
                                      annotationClass: row.class, annotationElement: row.element,
                                      annotationConclusion: row.conclusion, jointCarriers: d.genotype.carriers,
                                      somatic: d.somatic, parsedKind: try LocusID.parse(id).kind))
    }
    return out
}

func goldTree(_ p: String) throws -> TreeView {
    try PTJSON.decode(TreeView.self, from: Data(contentsOf: fixturesDir.appendingPathComponent("gold/\(p)/tree.json")))
}

final class TreeParityTests: XCTestCase {
    func testBuildEqualsGold() throws {
        guard FileManager.default.fileExists(atPath: TreeBuilder.defaultTP53Index.path) else { throw XCTSkip("no TP53 index") }
        for p in ["PD57332", "PD42191"] {
            var gold = try goldTree(p)
            // the gold is the web app, which still asks for a second sign-off; this app no longer does
            gold.insertions = gold.insertions?.map { var d = $0; d.secondRequired = false; return d }
            let url = URL(fileURLWithPath: gold.treeFile!)
            guard FileManager.default.fileExists(atPath: url.path) else { throw XCTSkip("no \(url.path)") }
            let v = try TreeBuilder.build(patient: p, treeURL: url, inputs: try goldInputs(p),
                                          verdicts: ["TP", "pending", "unsure", "FP"])
            XCTAssertEqual(v.tree, gold.tree, p)
            XCTAssertEqual(v.tp53, gold.tp53, p)
            XCTAssertEqual(v.insertions?.count, gold.insertions?.count, p)
            for (a, b) in zip(v.insertions ?? [], gold.insertions ?? []) { XCTAssertEqual(a, b, "\(p) \(a.id)") }
            XCTAssertEqual(v, gold, p)
            // JSON equality too (no stray keys)
            XCTAssertEqual(try PTJSON.decode(JSONValue.self, from: PTJSON.encode(v)),
                           try PTJSON.decode(JSONValue.self, from: PTJSON.encode(gold)))
            // verdict filter: default TP only
            let tp = try TreeBuilder.build(patient: p, treeURL: url, inputs: try goldInputs(p))
            XCTAssertEqual(tp.insertions?.map(\.id), gold.insertions?.filter { $0.final == "TP" }.map(\.id))
        }
    }

    func testFindTreeAndNoTree() throws {
        let gold = try goldTree("PD42191")
        let found = TreeBuilder.findTree(patient: "PD42191", resultsDir: fixturesDir.appendingPathComponent("runs/PD42191"),
                                         patientsDirs: TreeBuilder.defaultPatientsDirs())
        XCTAssertEqual(found?.path, gold.treeFile)
        XCTAssertNil(TreeBuilder.findTree(patient: "PD00000", resultsDir: nil, patientsDirs: TreeBuilder.defaultPatientsDirs()))
        let v = try TreeBuilder.build(patient: "PD00000", newick: nil, treeFile: nil, tp53Rows: [], inputs: [])
        XCTAssertEqual(v.error, "no PD00000.tree in the results dir or patients/")
        XCTAssertNil(v.tree)
    }
}

final class TreeUnitTests: XCTestCase {
    func testNewickAndPlacement() throws {
        let root = try Newick.parse(" ((A:1,B:2.5)N1:3,(C,'D':1e1)N2:4,E:0.5)R;\n")
        XCTAssertEqual(root.name, "R"); XCTAssertEqual(root.id, 0); XCTAssertEqual(root.len, 0)
        XCTAssertEqual(root.children.map(\.name), ["N1", "N2", "E"])
        XCTAssertEqual(root.children[1].children[1].name, "D"); XCTAssertEqual(root.children[1].children[1].len, 10)
        XCTAssertEqual(root.children[1].children[0].len, 0)
        XCTAssertEqual(root.children[1].id, 4)
        let t = IndexedTree(root)
        XCTAssertEqual(t.tipNames, ["A", "B", "C", "D", "E"])
        var p = t.place(["A", "B"])
        XCTAssertEqual(p.node, 1); XCTAssertTrue(p.monophyletic); XCTAssertEqual(p.cladeSize, 2)
        p = t.place(["A", "C", "Z"])
        XCTAssertEqual(p.node, 0); XCTAssertFalse(p.monophyletic); XCTAssertEqual(p.extra, ["B", "D", "E"])
        XCTAssertEqual(p.missing, ["Z"]); XCTAssertEqual(p.cladeSize, 5)
        p = t.place(["Z", "Y"])
        XCTAssertNil(p.node); XCTAssertEqual(p.missing, ["Y", "Z"]); XCTAssertEqual(p.extra, []); XCTAssertNil(p.cladeSize)
        p = t.place(["D"])
        XCTAssertEqual(p.node, 6); XCTAssertEqual(p.cladeSize, 1)
        XCTAssertTrue(t.isSubclade(6, of: 4)); XCTAssertFalse(t.isSubclade(4, of: 1))
        XCTAssertThrowsError(try Newick.parse("((A,B)"))
    }

    func testTP53Parse() {
        let tsv = "pd_id\tgene\tprotein_change\ttips\tcoding\tclade_type\tnested_in\tmutation_id\textra\n" +
            "PDX+PDY\t\tR175H\tA, B ,Q\tno\tclade\t\tm1\t\"a\tquoted\nfield\"\n" +
            "PDZ\tTP53\tX\tA\tyes\t\t\tm2\n"
        let rows = TP53Row.parse(tsv: tsv)
        XCTAssertEqual(rows.count, 2)
        let t = IndexedTree(try! Newick.parse("(A,B,C);"))
        let c = TreeBuilder.tp53Clades(patient: "PDY", rows: rows, tree: t, source: "idx")
        XCTAssertEqual(c.count, 1)
        XCTAssertEqual(c[0].gene, "TP53"); XCTAssertFalse(c[0].coding); XCTAssertEqual(c[0].tips, ["A", "B"])
        XCTAssertEqual(c[0].tipsMissing, ["Q"]); XCTAssertEqual(c[0].node, 0); XCTAssertFalse(c[0].monophyletic)
    }

    func testLayoutSmall() throws {
        let root = try Newick.parse("((A:1,B:2)N1:3,C:4)R:0;")
        let L = TreeLayout.compute(root, cladogram: false)
        XCTAssertEqual(L.maxDepth, 5)
        XCTAssertEqual(L.tips, [2, 3, 4])
        XCTAssertEqual(L.nodes[1].x0, 0); XCTAssertEqual(L.nodes[1].x, 3); XCTAssertEqual(L.nodes[1].y, 0.5)
        XCTAssertEqual(L.nodes[0].y, 1.25); XCTAssertEqual(L.nodes[0].ymin, 0); XCTAssertEqual(L.nodes[0].ymax, 2)
        let C = TreeLayout.compute(root, cladogram: true)
        XCTAssertEqual(C.maxDepth, 2); XCTAssertEqual(C.nodes[4].x, 2); XCTAssertEqual(C.nodes[2].x, 2)
        XCTAssertEqual(TreeDrawing.niceScale(5.0 / 6), 1)
        XCTAssertEqual(TreeDrawing.niceScale(130), 200)
        XCTAssertEqual(TreeDrawing.niceScale(0), 1)
        XCTAssertEqual(TreeDrawing.fmtInt(1234.5), "1,235")
    }
}

/// Runs the real static/treeview.js treeSvg() under node (DOM stubbed) on the gold tree.json and
/// compares every drawn element with TreeDrawing. Skips when node or the JS is absent.
final class TreeLayoutJSParityTests: XCTestCase {
    static let harness = #"""
    import fs from "fs";
    class Node {}
    class El extends Node { constructor(t) { super(); this.tag = t; this.attrs = {}; this.kids = []; }
      setAttribute(k, v) { this.attrs[k] = v; } append(...k) { this.kids.push(...k); } addEventListener() {} }
    class Txt extends Node { constructor(t) { super(); this.text = t; } }
    globalThis.Node = Node;
    globalThis.document = { createElementNS: (ns, t) => new El(t), createElement: (t) => new El(t),
                            createTextNode: (t) => new Txt(t) };
    const m = await import(process.argv[2]);
    const out = {};
    for (const [name, clado, labels] of [["phylo", false, true], ["clado", true, false], ["narrow", false, false]]) {
      const T = JSON.parse(fs.readFileSync(process.argv[3], "utf8"));
      const width = name === "narrow" ? 500 : 1000;
      const svg = m.treeSvg(T, T.insertions, { width, clado, labels, onOpen: () => {} });
      const els = [];
      const walk = (e, group) => {
        if (!(e instanceof El)) return;
        const g = e.tag === "g" && e.attrs.class ? e.attrs.class : group;
        if (e.tag !== "g" && e.tag !== "svg")
          els.push({ tag: e.tag, group: g, attrs: e.attrs, text: e.kids.filter((k) => k instanceof Txt).map((k) => k.text).join("") });
        e.kids.forEach((k) => walk(k, g));
      };
      walk(svg, "");
      out[name] = { width: svg.attrs.width, height: svg.attrs.height, els };
    }
    process.stdout.write(JSON.stringify(out));
    """#

    struct JSEl: Decodable { var tag: String; var group: String; var attrs: [String: JSONValue]; var text: String }
    struct JSOut: Decodable { var width: Double; var height: Double; var els: [JSEl] }

    func testAgainstTreeviewJS() throws {
        guard let node = ["/opt/homebrew/bin/node", "/usr/local/bin/node"].first(where: { FileManager.default.isExecutableFile(atPath: $0) })
        else { throw XCTSkip("node not installed") }
        let js = staticDir.appendingPathComponent("treeview.js")
        guard FileManager.default.fileExists(atPath: js.path) else { throw XCTSkip("no treeview.js") }
        let tmp = FileManager.default.temporaryDirectory.appendingPathComponent("pttree-js-\(UUID().uuidString)")
        try FileManager.default.createDirectory(at: tmp, withIntermediateDirectories: true)
        defer { try? FileManager.default.removeItem(at: tmp) }
        try FileManager.default.copyItem(at: staticDir.appendingPathComponent("util.js"), to: tmp.appendingPathComponent("util.js"))
        try (String(contentsOf: js, encoding: .utf8) + "\nexport { treeSvg, layout };\n")
            .write(to: tmp.appendingPathComponent("treeview.mjs"), atomically: true, encoding: .utf8)
        try (try String(contentsOf: tmp.appendingPathComponent("util.js"), encoding: .utf8))
            .write(to: tmp.appendingPathComponent("util.js"), atomically: true, encoding: .utf8)
        try Self.harness.write(to: tmp.appendingPathComponent("h.mjs"), atomically: true, encoding: .utf8)
        try "{\"type\":\"module\"}".write(to: tmp.appendingPathComponent("package.json"), atomically: true, encoding: .utf8)
        for p in ["PD57332", "PD42191"] {
            let goldURL = fixturesDir.appendingPathComponent("gold/\(p)/tree.json")
            guard FileManager.default.fileExists(atPath: goldURL.path) else { throw XCTSkip("no .fixtures") }
            let data = try Subprocess.run(node, [tmp.appendingPathComponent("h.mjs").path,
                                                 tmp.appendingPathComponent("treeview.mjs").path, goldURL.path])
            let ref = try JSONDecoder().decode([String: JSOut].self, from: data)
            let view = try goldTree(p)
            for (name, clado, labels, width) in [("phylo", false, true, 1000.0), ("clado", true, false, 1000.0),
                                                 ("narrow", false, false, 500.0)] {
                let r = try XCTUnwrap(ref[name])
                let d = try XCTUnwrap(TreeDrawing.make(view: view, width: width, cladogram: clado, labels: labels))
                compare(d, r, "\(p)/\(name)")
            }
        }
    }

    func num(_ e: JSEl, _ k: String) -> Double { e.attrs[k]?.double ?? .nan }

    func close(_ a: Double, _ b: Double) -> Bool { abs(a - b) <= 1e-9 * max(1, abs(a), abs(b)) }

    func compare(_ d: TreeDrawing, _ r: JSOut, _ tag: String) {
        XCTAssertTrue(close(d.height, r.height), "\(tag) height")
        func lines(_ group: String, _ cls: String? = nil) -> [TreeDrawing.Line] {
            r.els.filter { $0.tag == "line" && $0.group == group && (cls == nil || $0.attrs["class"]?.string == cls) }
                .map { .init(x1: num($0, "x1"), y1: num($0, "y1"), x2: num($0, "x2"), y2: num($0, "y2")) }
        }
        func eq(_ a: [TreeDrawing.Line], _ b: [TreeDrawing.Line], _ what: String) {
            XCTAssertEqual(a.count, b.count, "\(tag) \(what) count")
            for (x, y) in zip(a, b) where !(close(x.x1, y.x1) && close(x.x2, y.x2) && close(x.y1, y.y1) && close(x.y2, y.y2)) {
                XCTFail("\(tag) \(what): \(x) vs js \(y)"); return
            }
        }
        eq(d.edges, lines("tree-edges"), "edges")
        // TP53 bands
        let rects = r.els.filter { $0.tag == "rect" }
        XCTAssertEqual(d.bands.count, rects.count, "\(tag) bands")
        for (b, e) in zip(d.bands, rects) {
            XCTAssertTrue(close(b.x, num(e, "x")) && close(b.y, num(e, "y")) && close(b.width, num(e, "width"))
                          && close(b.height, num(e, "height")), "\(tag) band")
            XCTAssertEqual(b.tooltip, e.attrs["data-tip"]?.string)
            XCTAssertEqual(e.attrs["class"]?.string, b.coding ? "tp53-band" : "tp53-band noncoding")
        }
        let bandLabels = r.els.filter { $0.tag == "text" && $0.attrs["class"]?.string == "tp53-label" }
        XCTAssertEqual(d.bands.map(\.label), bandLabels.map(\.text))
        XCTAssertEqual(d.bands.map(\.labelY), bandLabels.map { num($0, "y") })
        // tip labels
        let tips = r.els.filter { $0.group == "tip-labels" }
        XCTAssertEqual(d.tipLabels.map(\.name), tips.map(\.text), tag)
        for (t, e) in zip(d.tipLabels, tips) {
            XCTAssertTrue(close(t.x, num(e, "x")) && close(t.y, num(e, "y")), "\(tag) tip \(t.name)")
            let cls = e.attrs["class"]?.string ?? ""
            XCTAssertEqual(t.isTP53, cls.contains("tp53-tip")); XCTAssertEqual(t.isCarrier, cls.contains("carrier-tip"))
        }
        // markers
        let mk = r.els.filter { $0.group == "ins-markers" }
        XCTAssertEqual(d.markers.count, mk.count, "\(tag) markers")
        for (m, e) in zip(d.markers, mk) {
            // the web app marks a confirmed second sign-off " ✓✓"; this app has none
            XCTAssertEqual(e.attrs["data-tip"]?.string?.replacingOccurrences(of: " ✓✓", with: ""), m.tooltip, "\(tag) \(m.id) tooltip")
            let cls = e.attrs["class"]?.string ?? ""
            XCTAssertEqual(cls, "ins-mk el-fill-\(m.elementKey) v-\(m.final)\(m.monophyletic ? "" : " nonmono")")
            switch m.shape {
            case .circle(let rad):
                XCTAssertEqual(e.tag, "circle")
                XCTAssertTrue(close(m.cx, num(e, "cx")) && close(m.cy, num(e, "cy")) && close(rad, num(e, "r")), "\(tag) \(m.id)")
            case .cross(let h):
                XCTAssertEqual(e.tag, "path")
                let nums = (e.attrs["d"]?.string ?? "").split(whereSeparator: { "ML ,".contains($0) }).compactMap { Double($0) }
                let want = [m.cx - h, m.cy - h, m.cx + h, m.cy + h, m.cx - h, m.cy + h, m.cx + h, m.cy - h]
                XCTAssertEqual(nums.count, 8)
                XCTAssertTrue(zip(nums, want).allSatisfy { close($0, $1) }, "\(tag) \(m.id) cross")
            }
        }
        // insertion labels + leaders
        let labTexts = r.els.filter { $0.group == "ins-labels" && $0.tag == "text" }
        let mine = d.markers.filter { $0.label != nil }
        XCTAssertEqual(mine.map { $0.label! }, labTexts.map(\.text), "\(tag) labels")
        for (m, e) in zip(mine, labTexts) {
            XCTAssertTrue(close(m.labelX, num(e, "x")) && close(m.labelY, num(e, "y")), "\(tag) label \(m.id)")
        }
        eq(d.markers.flatMap(\.leaders), lines("ins-labels"), "leaders")
        // scale bar
        let sb = lines("", "scalebar") + r.els.filter { $0.attrs["class"]?.string == "scalebar" && $0.group != "" }
            .map { .init(x1: num($0, "x1"), y1: num($0, "y1"), x2: num($0, "x2"), y2: num($0, "y2")) }
        let sbt = r.els.filter { $0.attrs["class"]?.string == "scale-txt" }
        if let bar = d.scaleBar {
            eq([bar.line], sb, "scalebar")
            XCTAssertEqual(sbt.first?.text, bar.text)
            XCTAssertTrue(close(bar.textX, sbt.first.map { num($0, "x") } ?? .nan))
        } else {
            XCTAssertTrue(sb.isEmpty && sbt.isEmpty, "\(tag) no scalebar")
        }
    }
}
