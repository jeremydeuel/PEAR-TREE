// Small SwiftUI building blocks (pills, cards, key/value, alignment text, genome-placement cell).
import SwiftUI
import AppKit
import PTModels

struct Pill: View {
    var text: String
    var bg: NSColor = P.line2
    var fg: NSColor? = nil
    var outline: NSColor? = nil
    var dashed: NSColor? = nil
    var mono = false
    var help: String? = nil
    var body: some View {
        Text(text)
            .font(mono ? .system(size: 11, design: .monospaced) : .system(size: 11))
            .lineLimit(1)
            .padding(.horizontal, 7).padding(.vertical, 1)
            .foregroundStyle(Color(fg ?? (bg == P.line2 ? P.fg : .white)))
            .background(Capsule().fill(Color(bg)))
            .overlay(Capsule().strokeBorder(Color(outline ?? .clear), lineWidth: 1))
            .overlay(dashed.map { c in Capsule().stroke(Color(c), style: StrokeStyle(lineWidth: 1.5, dash: [3, 2])).padding(-2) })
            .help(help ?? "")
    }
}

/// Element-class pill (util.js `pill cls el-*`).
struct ClassPill: View {
    var cls: String?
    var override = false
    var help: String? = nil
    var body: some View {
        Pill(text: (override ? "✎ " : "") + (cls ?? "?"), bg: P.elementColor(cls), fg: .white,
             dashed: override ? P.accent : nil, help: help)
    }
}

/// Pipeline class pill, or reviewer override pill + struck-through pipeline class.
struct ClassCell: View {
    var pipeline: String?
    var override: AnnotationOverride?
    var body: some View {
        if let o = override, o.hasClass {
            HStack(spacing: 4) {
                ClassPill(cls: o.class, override: true,
                          help: "reviewer class (pipeline: \(pipeline ?? "?"))\(o.note.isEmpty ? "" : " — " + o.note)")
                Text(pipeline ?? "?").strikethrough().font(.system(size: 10.5)).foregroundStyle(.secondary)
                    .help("pipeline class (read-only)")
            }
        } else {
            ClassPill(cls: pipeline)
        }
    }
}

func callColor(_ c: String) -> NSColor {
    switch c { case "TPRT": P.ok; case "LIKELY_TPRT": P.ok.alpha(0.6); case "UNCERTAIN": P.warn; case "NOT_TPRT": P.bad; default: P.line2 }
}

func tierColor(_ t: String?) -> (NSColor, NSColor) {
    (t == "A" || t == "B") ? (P.ok.alpha(0.2), P.ok.alpha(0.6)) : (P.warn.alpha(0.18), P.warn.alpha(0.55))
}

struct TierPill: View {
    var tier: String?
    var note: String?
    var prefix = ""
    var body: some View {
        let (bg, ol) = tierColor(tier)
        Pill(text: prefix + (tier ?? "?") + ((note ?? "").isEmpty ? "" : " *"), bg: bg, fg: P.fg, outline: ol,
             help: (note ?? "").isEmpty ? "somatic tier" : note)
    }
}

/// util.js verdictPill.
struct VerdictPill: View {
    var review: Review?
    var body: some View {
        if let rv = review, !rv.verdict.isEmpty {
            let p = verdictInfo(rv)
            Pill(text: p.text, bg: p.bg, fg: p.fg, dashed: p.dashed, help: p.tip)
        }
    }
}

func verdictInfo(_ rv: Review) -> (text: String, bg: NSColor, fg: NSColor, dashed: NSColor?, tip: String) {
    let sr = rv.secondRequired ?? false
    let f = sr ? (rv.final ?? "pending") : rv.verdict
    let text: String
    let tip: String
    if !sr {
        text = rv.verdict; tip = rv.note
    } else {
        text = ["TP": "TP ✓✓", "pending": "TP · 2nd?", "FP": "TP → FP", "unsure": "TP → unsure"][f] ?? f
        let what = ["TP": "genuine TP: first review TP, second sign-off TP",
                    "pending": "first review TP — awaiting the second sign-off",
                    "FP": "first review TP, REJECTED (FP) at the second review",
                    "unsure": "first review TP, unsure at the second review"][f] ?? ""
        tip = [what, rv.note, (rv.note2 ?? "").isEmpty ? "" : "2nd: " + (rv.note2 ?? "")].filter { !$0.isEmpty }.joined(separator: "\n")
    }
    switch f {
    case "TP": return (text, P.ok, .white, nil, tip)
    case "FP": return (text, P.bad, .white, nil, tip)
    case "unsure": return (text, P.warn, .white, nil, tip)
    case "pending": return (text, .clear, P.ok, P.ok, tip)
    default: return (text, P.line2, P.fg, nil, tip)
    }
}

struct Card<Content: View>: View {
    var title: String
    var trailing: AnyView? = nil
    var id: String? = nil
    @ViewBuilder var content: () -> Content
    var body: some View {
        VStack(alignment: .leading, spacing: 6) {
            HStack(spacing: 8) {
                Text(title).font(.system(size: 12.5, weight: .semibold))
                if let trailing { trailing }
                Spacer(minLength: 0)
            }
            content()
        }
        .padding(.horizontal, 12).padding(.vertical, 8)
        .frame(maxWidth: .infinity, alignment: .leading)
        .background(RoundedRectangle(cornerRadius: 7).fill(Color(P.card)))
        .overlay(RoundedRectangle(cornerRadius: 7).strokeBorder(Color(P.line)))
    }
}

struct Panel<Content: View>: View {
    var title: String
    @ViewBuilder var content: () -> Content
    var body: some View {
        VStack(alignment: .leading, spacing: 5) {
            Text(title).font(.system(size: 12, weight: .semibold))
            content()
        }
        .padding(8)
        .frame(maxWidth: .infinity, alignment: .topLeading)
        .overlay(RoundedRectangle(cornerRadius: 5).strokeBorder(Color(P.line2)))
    }
}

struct KV: View {
    var k: String
    var v: String?
    var mono = false
    var help: String? = nil
    var body: some View {
        HStack(alignment: .firstTextBaseline, spacing: 5) {
            Text(k).font(.system(size: 11)).foregroundStyle(.secondary)
            if let v, !v.isEmpty {
                Text(v).font(mono ? .system(size: 12, design: .monospaced) : .system(size: 12)).textSelection(.enabled)
            } else {
                Text("n/a").font(.system(size: 12)).italic().foregroundStyle(.secondary)
            }
        }
        .help(help ?? "")
    }
}

struct NA: View {
    var text = "n/a"
    var body: some View { Text(text).italic().foregroundStyle(.secondary).font(.system(size: 12)) }
}

struct Muted: View {
    var text: String
    init(_ t: String) { text = t }
    var body: some View { Text(text).font(.system(size: 11)).foregroundStyle(.secondary).fixedSize(horizontal: false, vertical: true) }
}

/// A small "copy" button.
struct CopyButton: View {
    var label = "copy"
    var text: () -> String
    @State private var done = false
    var body: some View {
        Button(done ? "copied" : label) {
            copyToPasteboard(text())
            done = true
            DispatchQueue.main.asyncAfter(deadline: .now() + 0.9) { done = false }
        }
        .buttonStyle(.borderless).controlSize(.small).font(.system(size: 10.5))
        .help("copy to clipboard")
    }
}

/// Legend swatch.
struct Swatch: View {
    var color: NSColor
    var label: String
    var dashed = false
    var body: some View {
        HStack(spacing: 4) {
            RoundedRectangle(cornerRadius: 2).fill(Color(dashed ? .clear : color)).frame(width: 13, height: 9)
                .overlay(dashed ? RoundedRectangle(cornerRadius: 2).stroke(Color(color), style: StrokeStyle(lineWidth: 1.2, dash: [2, 1])) : nil)
            Text(label).font(.system(size: 11)).foregroundStyle(.secondary)
        }
    }
}

/// Flowing legend.
struct Legend: View {
    var items: [(NSColor, String)]
    var body: some View {
        FlowLayout(spacing: 12, lineSpacing: 3) {
            ForEach(Array(items.enumerated()), id: \.offset) { _, it in Swatch(color: it.0, label: it.1) }
        }
    }
}

/// Simple wrapping horizontal layout.
struct FlowLayout: Layout {
    var spacing: CGFloat = 8
    var lineSpacing: CGFloat = 4
    func sizeThatFits(proposal: ProposedViewSize, subviews: Subviews, cache: inout ()) -> CGSize {
        let maxW = proposal.width ?? .infinity
        var x: CGFloat = 0, y: CGFloat = 0, lineH: CGFloat = 0, w: CGFloat = 0
        for s in subviews {
            let sz = s.sizeThatFits(.unspecified)
            if x > 0 && x + sz.width > maxW { y += lineH + lineSpacing; x = 0; lineH = 0 }
            x += sz.width + spacing; lineH = max(lineH, sz.height); w = max(w, x - spacing)
        }
        return CGSize(width: min(w, maxW), height: y + lineH)
    }
    func placeSubviews(in bounds: CGRect, proposal: ProposedViewSize, subviews: Subviews, cache: inout ()) {
        var x = bounds.minX, y = bounds.minY, lineH: CGFloat = 0
        for s in subviews {
            let sz = s.sizeThatFits(.unspecified)
            if x > bounds.minX && x + sz.width > bounds.maxX { y += lineH + lineSpacing; x = bounds.minX; lineH = 0 }
            s.place(at: CGPoint(x: x, y: y), proposal: ProposedViewSize(sz))
            x += sz.width + spacing; lineH = max(lineH, sz.height)
        }
    }
}

// MARK: - sequences / alignments

/// Lowercase = clipped insert bases (ins colour), uppercase = flank. Selectable.
func seqAttributed(_ seq: String, size: CGFloat = 12) -> AttributedString {
    var out = AttributedString()
    var run = "", runLow = false
    func flush() {
        guard !run.isEmpty else { return }
        var a = AttributedString(run)
        a.font = .system(size: size, design: .monospaced)
        if runLow { a.foregroundColor = Color(P.ins) }
        out += a; run = ""
    }
    for c in seq {
        let low = c.isLowercase
        if low != runLow { flush(); runLow = low }
        run.append(c)
    }
    flush()
    return out
}

struct SeqBox: View {
    var seq: String
    var body: some View {
        if seq.isEmpty { NA(text: "no sequence") } else {
            Text(seqAttributed(seq))
                .textSelection(.enabled)
                .padding(.horizontal, 6).padding(.vertical, 3)
                .frame(maxWidth: .infinity, alignment: .leading)
                .background(RoundedRectangle(cornerRadius: 4).fill(Color(P.line2)))
                .contextMenu { Button("Copy sequence") { copyToPasteboard(seq) } }
        }
    }
}

/// views.js alignmentText: blocks of q / match / r lines, mismatches red, gaps amber, with coordinates.
func alignmentAttributed(q: String, m: String, r: String, qStart: Int, qEnd: Int?, qStrand: String?, rStart: Int,
                         qName: String, rName: String, width: Int = 60) -> AttributedString {
    let qa = Array(q), ra = Array(r), ma = Array(m)
    let L = max(qa.count, ra.count)
    var col = [UInt8](repeating: 0, count: L)   // 0 ok, 1 mismatch, 2 gap
    for i in 0..<L {
        let a = i < qa.count ? qa[i] : " ", b = i < ra.count ? ra[i] : " "
        col[i] = (a == "-" || b == "-") ? 2 : (a.uppercased() == b.uppercased() ? 0 : 1)
    }
    let desc = qStrand == "-"
    var qp = desc ? (qEnd ?? 0) : qStart + 1
    var rp = rStart + 1
    let nw = String(max(abs(qp) + L, rp + L)).count + 1
    func pad(_ x: Int) -> String { String(repeating: " ", count: max(0, nw - String(x).count)) + String(x) }
    let font = Font.system(size: 11.5, design: .monospaced)
    var out = AttributedString()
    func plain(_ s: String) { var a = AttributedString(s); a.font = font; out += a }
    func colored(_ chars: [Character], _ a: Int, _ b: Int) {
        var i = a
        while i < b {
            var j = i; let c = col[i]
            while j < b && col[j] == c { j += 1 }
            var s = AttributedString(String(chars[i..<min(j, chars.count)]) + String(repeating: " ", count: max(0, j - max(i, chars.count))))
            s.font = font
            if c == 1 { s.foregroundColor = Color(P.bad); s.backgroundColor = Color(P.bad.alpha(0.2)) }
            if c == 2 { s.backgroundColor = Color(P.warn.alpha(0.25)) }
            out += s
            i = j
        }
    }
    let qn5 = qName.padding(toLength: 5, withPad: " ", startingAt: 0), rn5 = rName.padding(toLength: 5, withPad: " ", startingAt: 0)
    var a = 0
    while a < L {
        let b = min(L, a + width)
        let qn = qa[min(a, qa.count)..<min(b, qa.count)].filter { $0 != "-" }.count
        let rn = ra[min(a, ra.count)..<min(b, ra.count)].filter { $0 != "-" }.count
        let qE = desc ? qp - qn + 1 : qp + qn - 1, rE = rp + rn - 1
        plain("\(qn5)\(pad(qp)) "); colored(qa, a, b); plain(" \(qE)\n")
        plain("     \(String(repeating: " ", count: nw)) ")
        let mm = Array(String(ma).padding(toLength: L, withPad: " ", startingAt: 0))
        colored(mm, a, b); plain("\n")
        plain("\(rn5)\(pad(rp)) "); colored(ra, a, b); plain(" \(rE)\n\n")
        qp = desc ? qE - 1 : qE + 1; rp = rE + 1
        a = b
    }
    return out
}

struct AlignmentView: View {
    var text: AttributedString
    var copy: String
    var body: some View {
        ScrollView(.horizontal) {
            Text(text).textSelection(.enabled).fixedSize().padding(.vertical, 2)
        }
        .contextMenu { Button("Copy alignment") { copyToPasteboard(copy) } }
    }
}

// MARK: - genome-wide placement cell (views.js mapCell)

func mapTip(_ m: GenomePlacement) -> String {
    var lines = ["\(m.status)\((m.nEqual > 1) ? " (\(m.nEqual) equally good placements)" : "")"]
    if let c = m.contig {
        lines.append("primary \(F.span(c, m.start, m.end)) \(F.strand(m.strand))  MAPQ \(m.mapq.map(String.init) ?? "–")  NM \(m.nm.map(String.init) ?? "–")  identity \(F.pct(m.identity))  read \(m.qStart ?? 0)-\(m.qEnd ?? 0)/\(m.qlen)")
    } else { lines.append("read \(m.qlen) bp") }
    for a in m.alts ?? [] { lines.append("also \(F.span(a.contig, a.start, a.end)) \(F.strand(a.strand))") }
    return lines.joined(separator: "\n")
}

func siteText(_ m: GenomePlacement) -> String {
    if m.contig == nil { return "" }
    if m.atSite == true { return "at site" }
    if let d = m.siteDist { return "\(F.len(d)) from site" }
    return "other chrom"
}

struct MapCell: View {
    var m: GenomePlacement?
    var indexReady: Bool
    var body: some View {
        if let m {
            HStack(spacing: 4) {
                let c: NSColor = m.status == "unique" ? P.ok : (m.status == "multi" || m.status == "partial") ? P.warn : P.line2
                Pill(text: m.status + (m.status == "multi" && m.nEqual > 1 ? " ×\(m.nEqual >= 20 ? "20+" : String(m.nEqual))" : ""), bg: c)
                if let ct = m.contig, m.status != "multi" {
                    Text("\(F.span(ct, m.start, m.end)) \(F.strand(m.strand))").font(.system(size: 11, design: .monospaced))
                    Text(siteText(m)).font(.system(size: 11)).foregroundStyle(m.atSite == true ? Color.secondary : Color(P.bad))
                } else if m.contig != nil {
                    Text("MAPQ \(m.mapq ?? 0)").font(.system(size: 11)).foregroundStyle(.secondary)
                }
            }
            .help(mapTip(m))
        } else {
            NA(text: indexReady ? "–" : "no index")
        }
    }
}

// MARK: - column order of the key/value tables (the stored dictionaries are unordered)

enum ColumnOrder {
    /// `<P>.annotated.csv.gz` header (annotate_v2 write_table).
    static let annotation: [String] = ["locus", "class", "conclusion", "n_ins", "n_wt", "n_art", "left_polyA", "right_polyA", "left_dfam", "right_dfam", "left_map", "right_map", "site_region", "site_gene", "site_strand", "element", "structure", "tags", "covered_5p", "covered_3p", "element_identity", "nearest_active", "tsd_seq", "tsd_len", "en_motif", "en_mismatches", "polya_len", "beyond_polya", "tprt_score", "tprt_points", "tprt_call", "rte_detail", "gt_reads", "gt_changed", "gt_core", "joint_best", "joint_n_carriers", "joint_log10_bf_tree", "partner_conflict"]
    /// `<P>.somatic.xlsx` sheet "somatic" header.
    static let somatic: [String] = ["tier", "tier_note", "locus", "chrom", "start", "end", "kind", "source", "known", "known_carriers", "joint_class", "joint_best", "n_carriers", "carriers", "min_P_carrier", "post_best", "log10_bf_tree", "carrier_reads (alt/ref/uninf)", "carrier_vaf_mean", "alt_reads_in_noncarriers", "n_noncarriers_with_alt", "normal_reads (alt/ref, P carrier)", "germline_status", "treefit_v2_class", "treefit_v2_label", "treefit_v2_carriers", "treefit_legacy_class", "treefit_legacy_label", "treefit_legacy_carriers", "element_class", "element", "tprt_call", "tprt_score", "tsd_len", "tsd_seq", "polya_len", "left_polyA", "right_polyA", "en_motif", "structure", "element_identity", "nearest_active", "active_subfamily", "active_ta_status", "active_tier", "active_hotness", "active_n_daughters", "active_locus_hg38", "td3p_source", "td3p_source_band", "td3p_source_subfamily", "td3p_source_hotness", "td3p_source_n_daughters", "td3p_source_hg38", "td3p_end_in_flank", "covered_5p", "covered_3p", "rte_tags", "rte_detail", "site_region", "site_gene", "site_strand", "conclusion", "L_n_reads", "L_n_fragments", "L_n_samples", "L_n_mates", "L_polya_len", "L_beyond_polya", "R_n_reads", "R_n_fragments", "R_n_samples", "R_n_mates", "R_polya_len", "R_beyond_polya", "reads_by_role", "L_junction (REF upper | clip lower)", "R_junction (REF upper | clip lower)", "L_clip_consensus", "R_clip_consensus", "junction_fragments (best colony L/R)"]
    /// Known keys in `order` first, unknown keys alphabetically after them.
    static func sorted(_ keys: some Collection<String>, _ order: [String]) -> [String] {
        let rank = Dictionary(order.enumerated().map { ($1, $0) }, uniquingKeysWith: { a, _ in a })
        return keys.sorted { a, b in
            switch (rank[a], rank[b]) {
            case let (x?, y?): return x < y
            case (_?, nil): return true
            case (nil, _?): return false
            default: return a < b
            }
        }
    }
}
