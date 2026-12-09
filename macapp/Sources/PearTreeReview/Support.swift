// Shared helpers: colours (style.css, light + dark), number formatting (util.js), colour keys.
import AppKit
import SwiftUI
import PTBase
import PTModels

// MARK: - colours

extension NSColor {
    convenience init(hex: UInt32, alpha: CGFloat = 1) {
        self.init(srgbRed: CGFloat((hex >> 16) & 0xff) / 255, green: CGFloat((hex >> 8) & 0xff) / 255,
                  blue: CGFloat(hex & 0xff) / 255, alpha: alpha)
    }
    /// A dynamic colour (light / dark appearance), as the two `:root` blocks of style.css.
    static func dyn(_ light: UInt32, _ dark: UInt32) -> NSColor {
        NSColor(name: nil) { ap in
            ap.bestMatch(from: [.darkAqua, .aqua]) == .darkAqua ? NSColor(hex: dark) : NSColor(hex: light)
        }
    }
    func alpha(_ a: CGFloat) -> NSColor { withAlphaComponent(a) }
}

/// style.css variables. NSColors are dynamic: resolve them (`.cgColor`, `.set()`) while drawing.
enum P {
    static let fg = NSColor.labelColor
    static let muted = NSColor.secondaryLabelColor
    static let line = NSColor.dyn(0xd8dde3, 0x2d333b)
    static let line2 = NSColor.dyn(0xeef0f3, 0x20252c)
    static let card = NSColor.dyn(0xffffff, 0x171b21)
    static let accent = NSColor.dyn(0x2463c9, 0x6ea8fe)
    static let ok = NSColor.dyn(0x1e8a4c, 0x3fb26b)
    static let warn = NSColor.dyn(0xb7791f, 0xe0a83a)
    static let bad = NSColor.dyn(0xc53030, 0xf06363)
    static let tsd = NSColor.dyn(0xffe08a, 0x6b5512)
    static let tsdFg = NSColor.dyn(0x5c4400, 0xffe9a8)
    static let del = NSColor.dyn(0xffc9c9, 0x6e2a2a)
    // ---- the one colour scheme of the app -------------------------------------------------------------
    // sequence / allele:  L1, Alu, SVA (mouse L1Md, B1, B2) = shades of red · retroviral LTR / ERV = teal · poly-A/T = black · reference flank = grey ·
    //                     unmapped = purple · maps elsewhere in the genome = green (unique dark, non-unique light)
    // reads:              supporting the expected allele = shades of blue · contradicting it = red
    static let elL1 = NSColor.dyn(0x7d1710, 0xb5342a)
    static let elAlu = NSColor.dyn(0xd6453a, 0xe8695d)
    static let elSVA = NSColor.dyn(0xf0a39b, 0xf6bdb6)
    /// mouse SINEs: B1 (7SL-derived, the Alu analogue) takes the Alu red; B2 (tRNA-derived) its own red-orange
    static let elB1 = elAlu
    static let elB2 = NSColor.dyn(0xe0662a, 0xf08a55)
    /// retroviral LTR / ERV models (ltr_models.fa: HIV-1 + lentiviral vector, HERV-K, mouse IAP / ETn / MMERVK10C / MuLV)
    static let provirus = NSColor.dyn(0x0b7285, 0x22b8cf)
    static let polyA = NSColor.dyn(0x000000, 0xd7dce2)
    static let flank = NSColor.dyn(0x8a939c, 0x6c757d)
    static let unmapped = NSColor.dyn(0x8b3fc7, 0xc58af9)
    static let genomeUnique = NSColor.dyn(0x1e8a4c, 0x3fb26b)
    static let genomeMulti = NSColor.dyn(0x93d6ab, 0x2b6e47)
    static let rdClip = NSColor.dyn(0x1b4fa8, 0x7fb0ff)      // junction (clip) read
    static let rdMate = NSColor.dyn(0x4f86e0, 0x4f86e0)      // mate
    static let rdDisc = NSColor.dyn(0x8db6f2, 0x2f5fb0)      // discordant anchor
    static let rdPolyA = NSColor.dyn(0x0b2f6b, 0xb9d2f7)     // poly-A read
    static let rdSpan = NSColor.dyn(0xb9d2f7, 0x23467f)
    static let contra = NSColor.dyn(0xc53030, 0xf06363)      // read (part) that contradicts the allele
    /// insert (clip) bases in sequence text
    static let ins = NSColor.dyn(0xa3261b, 0xf08379)
    static let bp = NSColor.dyn(0x30363d, 0xc9d1d9)
    static let hThis = rdClip
    static let hOther = rdPolyA
    static let hMate = rdMate
    static let hCmate = NSColor.dyn(0xa0a7b0, 0x6b7380)
    static func readColor(_ role: String) -> NSColor {
        switch role { case "CLIP": rdClip; case "MATE": rdMate; case "DISC": rdDisc; case "POLYA": rdPolyA; case "SPAN": rdSpan
        default: role.hasPrefix("GT_") ? rdSpan : rdMate }
    }
    static let tx = NSColor.dyn(0x1f3b57, 0xb9cde3)
    static let txUtr = NSColor.dyn(0x557a9e, 0x6f8eac)
    /// repeat / element colour keys (--c-*)
    /// L1 / Alu / SVA in the reds; every other repeat class in a grey (they are reference context).
    static let rc: [String: NSColor] = [
        "L1": elL1, "Alu": elAlu, "SVA": elSVA, "B1": elB1, "B2": elB2, "provirus": provirus,
        "LINE": .dyn(0x5f666d, 0x9aa2ab), "SINE": .dyn(0x858c93, 0x7b838c), "ERV": .dyn(0x474d53, 0xb4bbc3),
        "LTR": .dyn(0x9da3a9, 0x646c75), "DNA": .dyn(0x747b82, 0x8b939c), "simple": .dyn(0xb7bcc1, 0x545c65),
        "satellite": .dyn(0x33383d, 0xc9d0d7), "other": .dyn(0xcdd1d5, 0x444b53),
        "polyA": polyA,
    ]
    static func repeatColor(_ key: String) -> NSColor { rc[key] ?? rc["other"]! }
    /// util.js elementKey colour (L1 / Alu / SVA / ERV / other)
    static func elementColor(_ name: String?) -> NSColor { repeatColor(ReviewLogic.elementKey(name)) }
    /// reconstruct.js BASECOL
}

extension Color {
    init(_ ns: NSColor) { self.init(nsColor: ns) }
}

// MARK: - repeat keys (util.js repeatKey)

enum Keys {
    static func repeatKey(_ r: RmskHit) -> String {
        var cls = r.class, fam = r.family
        if cls.contains("/") {
            let p = cls.split(separator: "/", maxSplits: 1).map(String.init)
            cls = p[0]; fam = p.count > 1 ? p[1] : ""
        }
        let C = cls.lowercased(), F = fam.lowercased(), name = r.name
        if C == "polya" { return "polyA" }
        if name.lowercased().hasPrefix("sva") || F == "sva" || C == "retroposon" { return "SVA" }
        if C == "sine" && F.hasPrefix("alu") { return "Alu" }
        if name.lowercased().hasPrefix("alu") { return "Alu" }
        if C == "sine" { return "SINE" }
        if C == "line" && F.hasPrefix("l1") { return "L1" }
        if C == "line" { return "LINE" }
        if C == "ltr" && F.hasPrefix("erv") && !F.contains("malr") { return "ERV" }
        if C == "ltr" { return "LTR" }
        if C == "dna" { return "DNA" }
        if C == "simple_repeat" || C == "low_complexity" { return "simple" }
        if C == "satellite" { return "satellite" }
        return "other"
    }
    static let repeatLegend: [(String, String)] = [
        ("L1", "LINE/L1"), ("LINE", "other LINE"), ("Alu", "SINE/Alu"), ("SINE", "other SINE (MIR…)"),
        ("SVA", "SVA"), ("ERV", "LTR/ERV"), ("LTR", "other LTR (MaLR…)"), ("DNA", "DNA"),
        ("simple", "simple / low cpx"), ("satellite", "satellite"), ("polyA", "reference poly-A/T"), ("other", "other")]
}

// MARK: - formatting (util.js)

enum F {
    private static let intFmt: NumberFormatter = {
        let f = NumberFormatter()
        f.locale = Locale(identifier: "en_US"); f.numberStyle = .decimal; f.maximumFractionDigits = 0
        return f
    }()
    static func int(_ n: Int?) -> String { n.map { intFmt.string(from: NSNumber(value: $0)) ?? String($0) } ?? "–" }
    static func int(_ n: Double?) -> String {
        guard let n, n.isFinite else { return "–" }
        return int(Int(n.rounded()))
    }
    static func pct(_ x: Double?, _ d: Int = 1) -> String {
        guard let x, x.isFinite else { return "–" }
        return String(format: "%.\(d)f%%", x * 100)
    }
    static func num(_ x: Double?, _ d: Int = 2) -> String {
        guard let x, x.isFinite else { return "–" }
        if x == x.rounded() && abs(x) < 1e15 { return String(Int(x)) }
        return String(format: "%.\(d)f", x)
    }
    static func span(_ c: String?, _ a: Int?, _ b: Int?) -> String {
        guard let c else { return "–" }
        return "\(c):\(int(a))-\(int(b))"
    }
    static func plain(_ c: String, _ a: Int, _ b: Int) -> String { "\(c):\(a)-\(b)" }
    static func arrow(_ s: String?) -> String { s == "+" ? "→" : s == "-" ? "←" : "·" }
    static func strand(_ s: String?) -> String { s == "-" ? "−" : s == "+" ? "+" : "?" }
    static func len(_ n: Int?) -> String {
        guard let n else { return "–" }
        let a = abs(Double(n)), v = Double(n)
        if a >= 1e6 { return String(format: a >= 1e7 ? "%.1f Mb" : "%.2f Mb", v / 1e6) }
        if a >= 1e3 {
            var s = String(format: a >= 1e4 ? "%.1f" : "%.2f", v / 1e3)
            if s.contains(".") { while s.hasSuffix("0") { s.removeLast() }; if s.hasSuffix(".") { s.removeLast() } }
            return s + " kb"
        }
        return "\(n) bp"
    }
    /// "nice" tick step for a span covering ~n ticks
    static func niceStep(_ span: Double, _ n: Double = 8) -> Double {
        let raw = span / max(1, n), p = pow(10, floor(log10(max(raw, 1e-9)))), f = raw / p
        return (f < 1.5 ? 1 : f < 3.5 ? 2 : f < 7.5 ? 5 : 10) * p
    }
    static func stamp(_ t: String?) -> String {
        guard let t, !t.isEmpty else { return "" }
        var s = t.replacingOccurrences(of: "T", with: " ")
        if let r = s.range(of: #"\.\d+Z$"#, options: .regularExpression) { s.replaceSubrange(r, with: " UTC") }
        return s
    }
}

extension JSONValue {
    /// Display text ('' for null).
    var display: String {
        if case .null = self { return "" }
        return text
    }
}

/// Greedy interval packing into rows (util.js pack): returns (row per item, number of rows).
func pack<T>(_ items: [T], start: (T) -> Double, end: (T) -> Double, gap: Double = 0,
             maxRows: Int = .max) -> (rows: [Int], n: Int) {
    var rowsEnd: [Double] = []
    let idx = items.indices.sorted { start(items[$0]) < start(items[$1]) }
    var out = [Int](repeating: 0, count: items.count)
    for i in idx {
        let st = start(items[i])
        var r = rowsEnd.firstIndex { $0 + gap <= st } ?? -1
        if r < 0 {
            if rowsEnd.count < maxRows { r = rowsEnd.count; rowsEnd.append(-.infinity) }
            else { r = rowsEnd.indices.min { rowsEnd[$0] < rowsEnd[$1] } ?? 0 }
        }
        rowsEnd[r] = max(rowsEnd[r], end(items[i]))
        out[i] = r
    }
    return (out, rowsEnd.count)
}

func copyToPasteboard(_ s: String) {
    NSPasteboard.general.clearContents()
    NSPasteboard.general.setString(s, forType: .string)
}

/// Debug logging (stderr), always on: the app is a reviewer's tool, the log is small.
func dlog(_ s: @autoclosure () -> String) {
    FileHandle.standardError.write(Data(("[PearTreeReview] " + s() + "\n").utf8))
}

/// Resident memory of this process: (resident MB, physical footprint MB).
func memoryMB() -> (rss: Double, footprint: Double) {
    var info = task_vm_info_data_t()
    var count = mach_msg_type_number_t(MemoryLayout<task_vm_info_data_t>.size / MemoryLayout<integer_t>.size)
    let kr = withUnsafeMutablePointer(to: &info) {
        $0.withMemoryRebound(to: integer_t.self, capacity: Int(count)) {
            task_info(mach_task_self_, task_flavor_t(TASK_VM_INFO), $0, &count)
        }
    }
    guard kr == KERN_SUCCESS else { return (0, 0) }
    return (Double(info.resident_size) / 1048576, Double(info.phys_footprint) / 1048576)
}

/// Checks (after `delay` s) that an object was deallocated: proof that no retain cycle keeps it alive.
enum LeakCheck {
    static func watch(_ obj: AnyObject, _ name: String, delay: Double = 1.5, then: (@MainActor (Bool) -> Void)? = nil) {
        weak var w = obj
        DispatchQueue.main.asyncAfter(deadline: .now() + delay) {
            let freed = w == nil
            dlog(freed ? "\(name) deallocated (no leak)" : "LEAK? \(name) still alive \(delay)s after close")
            MainActor.assumeIsolated { then?(freed) }
        }
    }
}
