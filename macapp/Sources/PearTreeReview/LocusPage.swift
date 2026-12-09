// The locus page: four numbered groups (views.js / app.js renderLocus).
// 1 site/context (400 bp + 40 kb), 2 right clip (R, 5′ junction), 3 left clip (L, 3′ junction), 4 other information.
import SwiftUI
import PTBase
import PTModels

/// Site / context, the two clips and the tables: sections of the single locus view (no scroll view of their own).
struct LocusSections: View {
    @Bindable var model: DocumentModel
    let d: LocusDetail
    let width: CGFloat

    var body: some View {
        let w = max(420, width - 40)
        GroupHeader(n: "2", title: "Insertion site / context", color: P.bp,
                    sub: "400 bp site (hs1 +) and the 40 kb genomic neighbourhood").id("grp-site")
        SiteCard(d: d)
        Window40kCard(d: d, width: w - 24, collapse: model.collapseGenes)
        GroupHeader(n: "3", title: "Right clip · R · 5′ junction", color: P.bp,
                    sub: "upstream flank → insert: junction reads, genome hit, RTE fit, discordant pairs + mates anchored on this side").id("grp-R")
        clipOr("R", w)
        DiscordantCard(d: d, side: "R", width: w).id("disc-R")
        GroupHeader(n: "4", title: "Left clip · L · 3′ junction", color: P.bp,
                    sub: "insert → downstream flank: junction reads, genome hit, RTE fit, discordant pairs + mates anchored on this side").id("grp-L")
        clipOr("L", w)
        DiscordantCard(d: d, side: "L", width: w).id("disc-L")
        GroupHeader(n: "5", title: "Other information", color: P.bp,
                    sub: "somatic table row, pipeline annotation columns").id("grp-other")
        SomaticCard(d: d)
        ForEach(d.clips.filter { $0.side != "R" && $0.side != "L" }, id: \.side) { c in
            ClipCard(model: model, d: d, clip: c, width: w)
        }
        if d.discordantPairs.contains(where: { $0.side != "R" && $0.side != "L" }) ||
            d.clipMates.contains(where: { $0.side != "R" && $0.side != "L" }) {
            DiscordantCard(d: d, side: nil, width: w)
        }
        AnnotationCard(d: d)
    }

    @ViewBuilder private func clipOr(_ side: String, _ w: CGFloat) -> some View {
        if let c = d.clip(side) {
            ClipCard(model: model, d: d, clip: c, width: w)
        } else {
            Card(title: "Clip \(side)") { NA(text: "no \(side) clip (one-sided locus?)") }
        }
    }
}

struct GroupHeader: View {
    var n: String
    var title: String
    var color: NSColor
    var sub: String
    var body: some View {
        HStack(alignment: .firstTextBaseline, spacing: 8) {
            Text(n).font(.system(size: 12, weight: .bold)).foregroundStyle(.white)
                .frame(width: 22, height: 22).background(Circle().fill(Color(color)))
                .alignmentGuide(.firstTextBaseline) { $0[.bottom] - 6 }
            Text(title).font(.system(size: 16, weight: .bold))
            Text(sub).font(.system(size: 11)).foregroundStyle(.secondary).lineLimit(2)
        }
        .padding(.top, 8)
        .overlay(alignment: .leading) { Rectangle().fill(Color(color)).frame(width: 4).offset(x: -10) }
    }
}

private let sideName: [String: String] = ["R": "R · 5′ junction", "L": "L · 3′ junction"]

// MARK: - group 1

private struct SiteCard: View {
    let d: LocusDetail
    var body: some View {
        if let v = d.view400, !v.seq.isEmpty {
            Card(title: "Insertion site (400 bp, hs1 +)", trailing: AnyView(CopyButton(label: "copy seq") { v.seq })) {
                ScrollView(.horizontal) { PainterHost(painter: Site400Painter(v)) }
                FlowLayout(spacing: 12) {
                    Swatch(color: P.tsd, label: "TSD (duplicated)")
                    Swatch(color: P.del, label: "target-site deletion")
                    Swatch(color: P.bp, label: "breakpoint")
                    HStack(spacing: 3) { Text("acgt").foregroundStyle(Color(P.ins)).font(.system(size: 11, design: .monospaced)); Muted("insert (clip) bases") }
                    Muted("coordinates 0-based; ›/‹ = repeat strand; right-click to copy")
                }
                AlleleLine(d: d, v: v)
                ENCleavageLine(d: d, v: v)
            }
        } else {
            Card(title: "Insertion site (400 bp)") { NA(text: "no site sequence (lift failed?)") }
        }
    }
}

/// views.js allele(): ref[..end) + insert head … insert tail + ref[start..), TSD copies highlighted.
private struct AlleleLine: View {
    let d: LocusDetail
    let v: View400
    var body: some View {
        let jr = v.junctions.first { $0.side == "R" }, jl = v.junctions.first { $0.side == "L" }
        let end = jr?.flankEnd ?? d.lift.end, start = jl?.flankStart ?? d.lift.start
        if end != nil || start != nil {
            VStack(alignment: .leading, spacing: 2) {
                Muted("reconstructed allele (hs1 +):  upstream flank | insert head … insert tail | downstream flank")
                Text(allele(jr: jr, jl: jl, end: end, start: start)).textSelection(.enabled)
                    .fixedSize(horizontal: false, vertical: true)
            }
            .padding(.top, 4)
        }
    }
    private func allele(jr: Junction?, jl: Junction?, end: Int?, start: Int?) -> AttributedString {
        let seq = Array(v.seq), F_ = 40
        func sub(_ a: Int, _ b: Int) -> String {
            let i = max(0, a - v.start), j = max(0, min(seq.count, b - v.start))
            return i < j ? String(seq[i..<j]) : ""
        }
        let mono = Font.system(size: 12.5, design: .monospaced)
        func part(_ s: String, color: NSColor? = nil, bg: NSColor? = nil, bold: Bool = false) -> AttributedString {
            var a = AttributedString(s)
            a.font = bold ? Font.system(size: 12.5, weight: .bold, design: .monospaced) : mono
            if let color { a.foregroundColor = Color(color) }
            if let bg { a.backgroundColor = Color(bg) }
            return a
        }
        let gap = d.discovery.gap ?? 0, tsd = d.discovery.kind == "TSD" && gap > 0
        var out = AttributedString()
        if let jr, let end {
            let up = sub(end - F_, end)
            if tsd { let k = min(gap, up.count); out += part(String(up.dropLast(k))); out += part(String(up.suffix(k)), color: P.tsdFg, bg: P.tsd, bold: true) }
            else { out += part(up) }
            _ = jr
        } else { out += part("(no R junction)", color: P.muted) }
        out += part("|", color: P.bp, bold: true)
        out += part(jr?.insertHead ?? "", color: P.ins)
        out += part(" … ", color: P.muted)
        out += part(jl?.insertTail ?? "", color: P.ins)
        out += part("|", color: P.bp, bold: true)
        if jl != nil, let start {
            let down = sub(start, start + F_)
            if tsd { let k = min(gap, down.count); out += part(String(down.prefix(k)), color: P.tsdFg, bg: P.tsd, bold: true); out += part(String(down.dropFirst(k))) }
            else { out += part(down) }
        } else { out += part("(no L junction)", color: P.muted) }
        return out
    }
}

/// L1 ORF2p endonuclease cleavage site (pre-insertion reference, element-sense strand) against the canonical
/// TT|AAAA. Orientation from the poly-A side of the insert, else the RTE fit strand; unknown = both candidates.
private struct ENCleavageLine: View {
    let d: LocusDetail
    let v: View400
    var body: some View {
        let rows = candidates()
        if !rows.isEmpty {
            VStack(alignment: .leading, spacing: 2) {
                Muted("ORF2p endonuclease cleavage site (reference, element-sense strand 5′→3′; | = first-strand nick, canonical TT|AAAA)")
                ForEach(rows, id: \.c.strand) { r in
                    HStack(alignment: .firstTextBaseline, spacing: 10) {
                        Text(motif(r.c)).textSelection(.enabled)
                        Text("\(r.c.nMatch)/6").font(.system(size: 11, weight: .semibold, design: .monospaced))
                            .foregroundStyle(Color(r.c.nMatch >= 5 ? P.ok : (r.c.nMatch >= 4 || r.c.degenerate ? P.warn : P.bad)))
                        if r.c.degenerate && r.c.nMatch < 6 { Pill(text: "fits YY|RRRR", bg: P.line2) }
                        Muted("element on hs1 \(r.c.strand == "-" ? "−" : "+") (\(r.basis)) · nick at \(F.int(r.c.nick))")
                    }
                }
            }
            .padding(.top, 4)
            .help("TPRT: ORF2p nicks the bottom strand where the insert's 3′ (poly-A) end meets the flank; with a TSD the duplicated bases start right after the |. Shown reverse-complemented for an element on hs1 −.")
        }
    }

    private func candidates() -> [(c: ENCleavage, basis: String)] {
        let jr = v.junctions.first { $0.side == "R" }, jl = v.junctions.first { $0.side == "L" }
        let end = jr?.flankEnd ?? d.lift.end, start = jl?.flankStart ?? d.lift.start
        let seq = Array(v.seq)
        func cand(_ strand: String) -> ENCleavage? {
            guard let nick = strand == "-" ? end : start else { return nil }
            return ENCleavage.at(strand: strand, nick: nick, seq: seq, seqStart: v.start)
        }
        let rSeq = d.clip("R")?.seq ?? jr?.insertHead, lSeq = d.clip("L")?.seq ?? jl?.insertTail
        if let o = ENCleavage.orientationFromPolyA(rClip: rSeq, lClip: lSeq) {
            return cand(o).map { [($0, o == "-" ? "poly-T at the R junction" : "poly-A at the L junction")] } ?? []
        }
        let fits = Set(["R", "L"].compactMap { d.clip($0)?.rte?.strand }.filter { $0 == "+" || $0 == "-" })
        if fits.count == 1, let o = fits.first {
            return cand(o).map { [($0, "RTE fit strand")] } ?? []
        }
        return ["+", "-"].compactMap { o in cand(o).map { ($0, "orientation unknown") } }
    }

    private func motif(_ c: ENCleavage) -> AttributedString {
        var out = AttributedString()
        for (i, ch) in c.observed.enumerated() {
            if i == ENCleavage.nickOffset {
                var bar = AttributedString("|")
                bar.font = .system(size: 12.5, weight: .bold, design: .monospaced); bar.foregroundColor = Color(P.bp)
                out += bar
            }
            var a = AttributedString(String(ch))
            a.font = .system(size: 12.5, weight: c.match[i] ? .bold : .regular, design: .monospaced)
            a.foregroundColor = Color(c.match[i] ? P.ok : P.bad)
            out += a
        }
        return out
    }
}

private struct Window40kCard: View {
    let d: LocusDetail
    let width: CGFloat
    let collapse: Bool
    var body: some View {
        if let v = d.view40k {
            let lift = d.lift
            let site = v.site ?? lift.start
            let markers: [TrackMarker] = site.map { s in
                let e = (lift.end != nil && lift.contig == v.contig) ? max(lift.end!, s + 1) : s + 1
                return [TrackMarker(start: min(s, e), end: max(s, e), kind: "site",
                                    label: "insertion site \(F.span(v.contig, min(s, e), max(s, e)))")]
            } ?? []
            Card(title: "Genomic context · \(F.span(v.contig, v.start, v.end))") {
                PainterHost(painter: GenomeTracksPainter(contig: v.contig, start: v.start, end: v.end, width: width,
                                                          rmsk: v.rmsk, transcripts: v.transcripts, collapse: collapse,
                                                          markers: markers, hits: nil))
                Legend(items: repeatLegendItems)
            }
        } else {
            Card(title: "Genomic context (40 kb)") { NA(text: "no window (lift failed?)") }
        }
    }
}

// MARK: - clip card

struct ClipCard: View {
    @Bindable var model: DocumentModel
    let d: LocusDetail
    let clip: Clip
    let width: CGFloat

    var body: some View {
        let side = clip.side
        Card(title: "Clip \(sideName[side] ?? side)", trailing: AnyView(Muted(clip.label))) {
            FlowLayout(spacing: 16) {
                KV(k: "length", v: "\(clip.len) bp")
                KV(k: "reads", v: F.int(clip.nReads))
                KV(k: "fragments", v: F.int(clip.nFragments))
                KV(k: "poly-A", v: clip.polyaLen.map { "\(F.num($0)) bp" })
                KV(k: "source", v: clip.source)
            }
            HStack(spacing: 6) {
                Muted("clip sequence (hs1-site-forward)")
                CopyButton { clip.seq }
            }
            SeqBox(seq: clip.seq)
            HitLine(gh: clip.genomeHit)
            WindowSection(model: model, d: d, clip: clip, width: width - 24)
            let two = width > 1100
            let fit = FitPanel(clip: clip)
            let rte = RtePanel(rte: clip.rte, partner: clip.rtePartner, side: side, width: two ? (width - 24) / 2 - 20 : width - 44)
            if two {
                HStack(alignment: .top, spacing: 10) { fit; rte }
            } else {
                VStack(alignment: .leading, spacing: 10) { fit; rte }
            }
        }
    }
}

private struct HitLine: View {
    let gh: ClipGenomeHit?
    var body: some View {
        if let gh {
            FlowLayout(spacing: 6) {
                Text(F.span(gh.contig, gh.start, gh.end)).font(.system(size: 12, weight: .bold)).textSelection(.enabled)
                Text("\(F.arrow(gh.strand)) \(F.strand(gh.strand))").font(.system(size: 14, weight: .semibold, design: .monospaced))
                    .help(gh.strand == "-" ? "clip maps reverse-complemented (hs1 − strand)" : "clip maps on hs1 + strand")
                CopyButton { F.plain(gh.contig, gh.start, gh.end) }
                Text("MAPQ \(gh.mapq) · AS \(gh.as.map(String.init) ?? "–") · XS \(gh.xs.map(String.init) ?? "none")").font(.system(size: 12))
                if let m = gh.multi {
                    Pill(text: m, bg: m == "unique" ? P.genomeUnique : P.genomeMulti, fg: m == "unique" ? .white : P.fg,
                         help: "bowtie2 -k 1000 --local, primary hit only (insertionsonly.bam).\nNo hit counts exist: unique = no XS tag; multi (XS==AS) = equally good secondary; multi (XS<AS) = worse secondary.")
                }
                if let c = gh.cigar { Text(c).font(.system(size: 11, design: .monospaced)).foregroundStyle(.secondary) }
                Muted("(\(gh.source); no hit count available)")
            }
        } else {
            HStack {
                Pill(text: "unmapped", bg: P.unmapped)
                Muted("no genome-wide hit for this clip in insertionsonly.bam")
            }
        }
    }
}

private struct HitRow: Identifiable {
    let id: Int
    let h: WindowHit
    let colour: String
    let label: String
}

private struct WindowSection: View {
    @Bindable var model: DocumentModel
    let d: LocusDetail
    let clip: Clip
    let width: CGFloat
    @State private var showList = false

    var body: some View {
        if let w = clip.window {
            let side = clip.side
            let all: [HitRow] = w.hits.enumerated().map { i, h in
                let q = h.query
                let isMate = q.hasPrefix("mate")
                let isThis = !isMate && (h.side == side || q.hasPrefix(side + " "))
                let mateKind = q.contains("clip") ? "cmate" : "mate"
                return HitRow(id: i, h: h, colour: isMate ? mateKind : isThis ? "this" : "other",
                              label: isMate ? "\(mateKind == "cmate" ? "clip-read mate" : "discordant mate") (\(h.side) side)" : q)
            }
            let shown = model.showClipMates ? all : all.filter { $0.colour != "cmate" }
            let markers = windowMarkers(w)
            let hits = shown.map { r in
                TrackHit(start: r.h.start, end: r.h.end, strand: r.h.strand, colour: r.colour, tip: hitTip(r),
                         copy: [("Copy position \(F.plain(w.contig, r.h.start, r.h.end))", F.plain(w.contig, r.h.start, r.h.end))])
            }
            let n = { (c: String) in all.filter { $0.colour == c }.count }
            VStack(alignment: .leading, spacing: 4) {
                HStack {
                    Text("20 kb around hit · \(F.span(w.contig, w.start, w.end))").font(.system(size: 12, weight: .semibold))
                    if w.siteInWindow { Pill(text: "insertion site inside window", bg: P.muted) }
                }
                FlowLayout(spacing: 12) {
                    Swatch(color: P.hThis, label: "this clip (\(side)) ×\(n("this"))")
                    Swatch(color: P.hOther, label: "other clip (\(side == "R" ? "L" : "R")) ×\(n("other"))")
                    Swatch(color: P.hMate, label: "discordant mates ×\(n("mate"))")
                        .help("mate of a DISC read: lies inside the inserted element (= the pairs table below)")
                    if n("cmate") > 0 {
                        Toggle(isOn: $model.showClipMates) { Swatch(color: P.hCmate, label: "clip-read mates (site flank) ×\(n("cmate"))") }
                            .toggleStyle(.checkbox).controlSize(.small)
                            .help("mate of a junction (CLIP) read: comes from the genomic flank at the insertion site, NOT from the element; hidden by default")
                    }
                    Muted("arrow = direction of the hs1-site-forward read on hs1")
                }
                PainterHost(painter: GenomeTracksPainter(contig: w.contig, start: w.start, end: w.end, width: width, rmsk: w.rmsk,
                                                          transcripts: w.transcripts, collapse: model.collapseGenes,
                                                          markers: markers, hits: hits))
                if let z = zoom(w, shown) {
                    Text("zoom on hits · \(F.span(w.contig, z.0, z.1)) (\(F.len(z.1 - z.0)))").font(.system(size: 11.5, weight: .semibold))
                    PainterHost(painter: GenomeTracksPainter(contig: w.contig, start: z.0, end: z.1, width: width, rmsk: w.rmsk,
                                                              transcripts: w.transcripts, collapse: model.collapseGenes,
                                                              markers: markers, hits: hits))
                }
                if !all.isEmpty {
                    DisclosureGroup("hit list (\(all.count))", isExpanded: $showList) {
                        Table(all) {
                            TableColumn("query") { r in HStack(spacing: 4) { Circle().fill(Color(hitColour(r.colour))).frame(width: 8, height: 8); Text(r.label) } }
                                .width(min: 120, ideal: 170)
                            TableColumn("sample") { r in Text(r.h.sample ?? "") }.width(min: 60, ideal: 110)
                            TableColumn("frag") { r in Text(r.h.frag ?? "").font(.system(size: 11, design: .monospaced)) }.width(min: 50, ideal: 90)
                            TableColumn("position") { r in Text(F.span(w.contig, r.h.start, r.h.end)).font(.system(size: 11, design: .monospaced)) }.width(min: 120, ideal: 170)
                            TableColumn("strand") { r in Text("\(F.arrow(r.h.strand)) \(F.strand(r.h.strand))") }.width(50)
                            TableColumn("identity") { r in Text(F.pct(r.h.identity)) }.width(60)
                            TableColumn("score") { r in Text("\(r.h.score)") }.width(50)
                            TableColumn("q range") { r in Text("\(r.h.qStart)-\(r.h.qEnd)/\(r.h.qlen)") }.width(80)
                            TableColumn("repeat under hit") { r in Text(repeatUnder(w.rmsk, r.h.start, r.h.end)) }.width(min: 100, ideal: 200)
                        }
                        .frame(height: min(360, CGFloat(all.count) * 24 + 30))
                    }
                    .font(.system(size: 11.5))
                }
            }
        } else {
            Text("unmapped — no 20 kb window (clip has no genome hit)").italic().foregroundStyle(.secondary)
                .frame(maxWidth: .infinity).padding(14)
                .overlay(RoundedRectangle(cornerRadius: 5).stroke(Color(P.line), style: StrokeStyle(lineWidth: 1, dash: [4, 3])))
        }
    }

    private func windowMarkers(_ w: ClipWindow) -> [TrackMarker] {
        var m = [TrackMarker(start: w.centre, end: nil, kind: "centre", label: "window centre \(F.int(w.centre))")]
        let lift = d.lift
        if w.siteInWindow, let s = lift.start, lift.contig == w.contig {
            m.append(TrackMarker(start: s, end: max(lift.end ?? s, s + 1), kind: "site", label: "insertion site"))
        }
        return m
    }

    private func hitTip(_ r: HitRow) -> String {
        let d = r.h
        return "\(r.label)\(d.sample.map { "  \($0)" } ?? "")\(d.frag.map { " frag \($0)" } ?? "")\n" +
            "\(F.int(d.start))-\(F.int(d.end)) strand \(F.strand(d.strand)) (\(d.strand == "-" ? "query reverse-complemented vs hs1 +" : "query same direction as hs1 +"))\n" +
            "identity \(F.pct(d.identity)) · score \(d.score)" + (d.secondBestScore.map { " (2nd \($0))" } ?? "") +
            "\nquery \(d.qStart)-\(d.qEnd) of \(d.qlen)"
    }

    /// views.js zoomOnHits: a second track when the hits occupy a small part of the window.
    private func zoom(_ w: ClipWindow, _ hits: [HitRow]) -> (Int, Int)? {
        guard let a0 = hits.map(\.h.start).min(), let b0 = hits.map(\.h.end).max() else { return nil }
        let span = b0 - a0, pad = max(150, Int((Double(span) * 0.08).rounded()))
        if Double(span + 2 * pad) > Double(w.end - w.start) / 3 { return nil }
        return (max(w.start, a0 - pad), min(w.end, b0 + pad))
    }
}

/// RepeatMasker elements under [start, end), largest overlap first.
func repeatUnder(_ rmsk: [RmskHit], _ start: Int, _ end: Int) -> String {
    let ov = rmsk.map { ($0, min(end, $0.end) - max(start, $0.start)) }.filter { $0.1 > 0 }.sorted { $0.1 > $1.1 }.prefix(2)
    if ov.isEmpty { return "no repeat" }
    return ov.map { "\($0.0.name) \(F.strand($0.0.strand)) \($0.1)bp" }.joined(separator: " · ")
}

private struct ScoreBar: View {
    let best: Int
    let second: Int?
    var body: some View {
        let mx = Double(max(best, second ?? 0, 1))
        VStack(alignment: .leading, spacing: 2) {
            bar(Double(best), mx, P.bp, "best")
            if let s = second {
                bar(Double(s), mx, P.flank, "2nd best")
                Muted("Δ = \(best - s) (\(F.pct(1 - Double(s) / mx, 0)) margin)")
            } else { Muted("no second-best alignment in window") }
        }
        .frame(maxWidth: 460)
    }
    private func bar(_ v: Double, _ mx: Double, _ c: NSColor, _ lab: String) -> some View {
        HStack(spacing: 6) {
            Text(lab).font(.system(size: 11.5)).frame(width: 60, alignment: .leading)
            GeometryReader { g in
                ZStack(alignment: .leading) {
                    RoundedRectangle(cornerRadius: 3).fill(Color(P.line2))
                    RoundedRectangle(cornerRadius: 3).fill(Color(c)).frame(width: g.size.width * max(0, v / mx))
                }
            }.frame(height: 9)
            Text(F.num(v)).font(.system(size: 11.5, design: .monospaced)).frame(width: 50, alignment: .trailing)
        }
    }
}

private struct FitPanel: View {
    let clip: Clip
    var body: some View {
        Panel(title: "Goodness of fit (clip vs hit window)") {
            if let f = clip.fit {
                FlowLayout(spacing: 14) {
                    KV(k: "identity (whole clip)", v: F.pct(f.identity))
                    if let l = f.local { KV(k: "local identity", v: "\(F.pct(l.identity)) over \(l.qStart)–\(l.qEnd)") }
                    KV(k: "score (local)", v: "\(f.score)")
                    KV(k: "ref", v: "\(F.span(clip.window?.contig ?? clip.genomeHit?.contig, f.rStart, f.rEnd)) \(F.strand(f.strand))")
                    KV(k: "cigar", v: f.cigar, mono: true)
                }
                ScoreBar(best: f.score, second: f.secondBestScore)
                if f.mode == "glocal" {
                    Muted("alignment: global for the clip (every clip base shown), local on hs1 — unmatched clip bases appear as mismatches / gaps; score bar = local placement vs 2nd-best in the window")
                }
                AlignmentView(text: alignmentAttributed(q: f.q, m: f.m, r: f.r, qStart: f.qStart, qEnd: f.qEnd, qStrand: f.strand,
                                                        rStart: f.rStart, qName: "clip", rName: "hs1"),
                              copy: "\(f.q)\n\(f.m)\n\(f.r)")
                if f.strand == "-" { Muted("strand −: clip shown reverse-complemented, in hs1 + orientation of the hit") }
            } else {
                NA(text: clip.window != nil ? "no alignment in window" : "unmapped")
            }
        }
    }
}

private func strandExplain(_ st: String?) -> String {
    if st == "+" { return "sense: the element reads 5′→3′ along hs1 + at the site — its 3′ end / poly-A is expected at the L (downstream) junction." }
    if st == "-" { return "antisense: the element lies on hs1 − at the site — read along hs1 + it runs 3′→5′; the poly-A appears as poly-T at the R (upstream) junction." }
    return "strand unknown"
}

struct RtePanel: View {
    let rte: RteFit?
    let partner: RteFit?
    let side: String
    let width: CGFloat
    var body: some View {
        Panel(title: "Best-fitting active retrotransposon") {
            if let r = rte {
                HStack(spacing: 6) {
                    ClassPill(cls: r.subfamily ?? "?")
                    Text(r.name).font(.system(size: 12, weight: .bold, design: .monospaced)).textSelection(.enabled)
                    if r.active { Pill(text: "active", bg: P.bp, help: "in active.tsv (curated active / hot L1 source)") }
                    else { Pill(text: "not flagged active") }
                    Muted("library: \(r.library)")
                }
                if r.shortClip == true || (r.nTiedSubfamilies ?? 0) > 1 {
                    Text("⚠ " + (r.shortClip == true ? "short clip (\(r.qlen.map(String.init) ?? "?") bp): exact match to this element family, but the k-mer occurs in many copies — " : "") +
                         ((r.nTiedSubfamilies ?? 0) > 1 ? "\(r.nTiedSubfamilies!) subfamilies tie at the best score, so the subfamily/copy is NOT resolved" : "subfamily/copy not resolved") +
                         "; strand and element position are still informative.")
                        .font(.system(size: 11.5)).padding(5).frame(maxWidth: .infinity, alignment: .leading)
                        .background(Color(P.warn.alpha(0.1))).overlay(Rectangle().fill(Color(P.warn)).frame(width: 3), alignment: .leading)
                }
                HStack(spacing: 8) {
                    Text(r.strand == "-" ? "⟵" : "⟶").font(.system(size: 28, weight: .bold))
                        .foregroundStyle(Color(P.fg))
                    VStack(alignment: .leading) {
                        Text("strand \(F.strand(r.strand)) vs hs1 +").font(.system(size: 12, weight: .bold))
                        Muted(strandExplain(r.strand))
                    }
                }
                FlowLayout(spacing: 14) {
                    KV(k: r.mode == "glocal" ? "identity (whole clip)" : "identity", v: F.pct(r.identity))
                    if let l = r.local { KV(k: "local identity", v: "\(F.pct(l.identity)) over \(l.qStart)–\(l.qEnd)") }
                    KV(k: "qcov (local)", v: F.pct(r.qcov, 0))
                    KV(k: "score", v: "\(r.score)")
                    KV(k: "element pos", v: "\(r.refStart + 1)–\(r.refEnd) / \(r.refLen)")
                    KV(k: "clip range", v: "\(r.qStart)–\(r.qEnd)")
                }
                PainterHost(painter: ElementSchematicPainter(name: r.name, refStart: r.refStart, refEnd: r.refEnd, refLen: r.refLen,
                                                              strand: r.strand, landmarks: r.landmarks, width: max(320, width),
                                                              clipLabel: "clip \(side)"))
                if let c = r.consensus {
                    Text("class consensus: \(c.name) \(c.refStart + 1)–\(c.refEnd)/\(c.refLen) · id \(F.pct(c.identity)) · \(F.strand(c.strand))")
                        .font(.system(size: 11.5))
                }
                if let a = r.alignment {
                    DisclosureGroup("alignment to element (element sense orientation)") {
                        AlignmentView(text: alignmentAttributed(q: a.q, m: a.m, r: a.r, qStart: r.qStart, qEnd: r.qEnd, qStrand: r.strand,
                                                                rStart: r.refStart, qName: "clip", rName: "elem"),
                                      copy: "\(a.q)\n\(a.m)\n\(a.r)")
                    }.font(.system(size: 11.5))
                }
                let alts = r.alternatives ?? []
                DisclosureGroup("alternatives (\(alts.count))") {
                    if alts.isEmpty { NA(text: "none") } else {
                        Grid(alignment: .leading, horizontalSpacing: 10, verticalSpacing: 2) {
                            GridRow { ForEach(["name", "subfamily", "library", "strand", "identity", "qcov", "score"], id: \.self) { Text($0).foregroundStyle(.secondary) } }
                            ForEach(Array(alts.prefix(5).enumerated()), id: \.offset) { _, a in
                                GridRow {
                                    Text(a.name).font(.system(size: 11, design: .monospaced)); Text(a.subfamily ?? ""); Text(a.library)
                                    Text("\(F.arrow(a.strand)) \(F.strand(a.strand))"); Text(F.pct(a.identity)); Text(F.pct(a.qcov, 0)); Text("\(a.score)")
                                }
                            }
                        }.font(.system(size: 11.5))
                    }
                }.font(.system(size: 11.5))
                if let p = partner { PartnerFit(p: p) }
            } else {
                NA(text: "no RTE fit (clip too short, unmapped, or not an RTE)")
            }
        }
    }
}

private struct PartnerFit: View {
    let p: RteFit
    var body: some View {
        let chance = (p.pShuffle ?? 0) >= 0.05
        VStack(alignment: .leading, spacing: 4) {
            Divider()
            Text("Fit to the other clip's element (\(p.partnerSide ?? "?") clip → \(p.name))").font(.system(size: 12.5, weight: .semibold))
            FlowLayout(spacing: 14) {
                KV(k: "identity (whole clip)", v: F.pct(p.identity))
                KV(k: "mismatches / gaps", v: "\(p.mismatches.map(String.init) ?? "?") / \(p.gaps.map(String.init) ?? "?")")
                KV(k: "element pos", v: "\(p.refStart + 1)–\(p.refEnd) / \(p.refLen)")
                HStack(spacing: 4) {
                    Text("strand").font(.system(size: 11)).foregroundStyle(.secondary)
                    Text("\(F.strand(p.strand)) (other clip \(F.strand(p.partnerStrand)))\(p.strandConsistent == false ? " — inconsistent" : "")")
                        .foregroundStyle(p.strandConsistent == false ? Color(P.bad) : .primary)
                }
                HStack(spacing: 4) {
                    Text("vs shuffled clip").font(.system(size: 11)).foregroundStyle(.secondary)
                    Text("p = \(F.num(p.pShuffle, 3))\(chance ? " — no better than chance" : "")")
                        .foregroundStyle(Color(chance ? P.bad : P.fg)).fontWeight(.semibold)
                        .help("fraction of \(p.nShuffle.map(String.init) ?? "?") composition-preserving shuffles of this clip that fit the element at least as well (either strand)")
                }
            }
            if let a = p.alignment {
                AlignmentView(text: alignmentAttributed(q: a.q, m: a.m, r: a.r, qStart: p.qStart, qEnd: p.qEnd, qStrand: p.strand,
                                                        rStart: p.refStart, qName: "clip", rName: "elem"), copy: "\(a.q)\n\(a.m)\n\(a.r)")
            }
            Muted("global for the clip, local on the element; a real junction of the same insertion should fit on the same strand as the other clip and beat the shuffles")
        }
    }
}

// MARK: - discordant pairs + clip mates

private struct PairItem: Identifiable {
    let id: Int
    let p: PairRow
    let win: String
}

struct DiscordantCard: View {
    let d: LocusDetail
    let side: String?
    let width: CGFloat
    @State private var showMates: Bool? = nil

    var body: some View {
        let mine: (PairRow) -> Bool = { side != nil ? $0.side == side : ($0.side != "R" && $0.side != "L") }
        let P_ = d.discordantPairs.filter(mine), C = d.clipMates.filter(mine)
        let whereTxt = side.map { "\($0) side" } ?? "no side"
        let all = (P_ + C).map { ">\($0.sample)|\($0.frag)|\($0.side)|anchor\n\($0.anchorSeq)\n>\($0.sample)|\($0.frag)|\($0.side)|mate\n\($0.mateSeq)" }.joined(separator: "\n")
        let indexReady = d.genomeMap?.state == "ready"
        Card(title: "Discordant pairs · \(whereTxt) (\(P_.count))",
             trailing: (P_.count + C.count) > 0 ? AnyView(CopyButton(label: "copy all FASTA") { all }) : nil) {
            Muted(side == "R" ? "anchor read on the upstream flank, mate inside the insert (5′ end of the insert as read along hs1 +)"
                  : side == "L" ? "anchor read on the downstream flank, mate inside the insert (3′ end of the insert as read along hs1 +)"
                  : "pairs whose anchor side is unknown")
            MapSummary(rows: P_, d: d, what: "discordant mates")
            if P_.isEmpty { NA(text: "no discordant pairs on the \(whereTxt)") } else { PairTable(rows: P_, d: d, indexReady: indexReady) }
            DisclosureGroup("clip mates (\(C.count)) — \(side ?? "?") junction read + its mate (site flank)",
                            isExpanded: Binding(get: { showMates ?? (C.count > 0 && C.count <= 12) }, set: { showMates = $0 })) {
                if C.isEmpty { NA(text: "none") } else {
                    VStack(alignment: .leading, spacing: 4) {
                        MapSummary(rows: C, d: d, what: "clip-read mates")
                        PairTable(rows: C, d: d, indexReady: indexReady)
                    }
                }
            }
            .font(.system(size: 11.5))
            if d.matesTotal.discordantPairs > d.discordantPairs.count || d.matesTotal.clipMates > d.clipMates.count {
                Muted("showing \(d.discordantPairs.count) of \(d.matesTotal.discordantPairs) discordant pairs and \(d.clipMates.count) of \(d.matesTotal.clipMates) clip mates (cap \(d.matesTotal.shownCap))")
            }
            Muted("sequences are hs1-site-forward; mate strand/RTE strand are relative to hs1 +. genome = minimap2 -x sr on all of hs1: unique = MAPQ ≥ \(d.genomeMap?.uniqueMapq ?? 20) and no equally good secondary; multi = MAPQ below that or ≥ 2 equally good placements (×n); partial = < 50% of the read aligned; \"at site\" = within \(F.int(d.genomeMap?.siteBp ?? 1000)) bp of the insertion site.")
        }
    }
}

private struct MapSummary: View {
    let rows: [PairRow]
    let d: LocusDetail
    let what: String
    var body: some View {
        if let gm = d.genomeMap, gm.state == "ready" {
            if !rows.isEmpty {
                let n = counts()
                let cl = (gm.mateClusters + gm.clipMateClusters).filter { c in
                    rows.contains { r in
                        guard let m = r.mateMap, m.status == "unique", m.atSite != true, m.contig == c.contig,
                              let s = m.start, let e = m.end else { return false }
                        return s >= c.start && e <= c.end
                    }
                }
                VStack(alignment: .leading, spacing: 3) {
                    HStack(spacing: 4) {
                        Muted("\(what) genome-wide:")
                        if n["away", default: 0] > 0 { Pill(text: "\(n["away"]!) unique elsewhere", bg: P.genomeUnique) }
                        if n["site", default: 0] > 0 { Pill(text: "\(n["site"]!) unique at site") }
                        if n["multi", default: 0] > 0 { Pill(text: "\(n["multi"]!) multi", bg: P.genomeMulti, fg: P.fg) }
                        if n["partial", default: 0] > 0 { Pill(text: "\(n["partial"]!) partial", bg: P.genomeMulti, fg: P.fg) }
                        if n["unmapped", default: 0] > 0 { Pill(text: "\(n["unmapped"]!) unmapped", bg: P.unmapped) }
                    }
                    if !cl.isEmpty {
                        FlowLayout(spacing: 10) {
                            Muted("unique placements away from the site:")
                            ForEach(Array(cl.enumerated()), id: \.offset) { _, c in
                                HStack(spacing: 3) {
                                    Text(F.span(c.contig, c.start, c.end)).font(.system(size: 11, weight: .bold, design: .monospaced))
                                    CopyButton { F.plain(c.contig, c.start, c.end) }
                                    Text("×\(c.n) (\(c.samples) colon\(c.samples == 1 ? "y" : "ies"); \(c.strands.sorted { $0.key < $1.key }.map { "\(F.strand($0.key))\($0.value)" }.joined(separator: " ")))")
                                        .font(.system(size: 11))
                                }
                            }
                        }
                    }
                }
            }
        } else {
            let gm = d.genomeMap
            Muted("genome-wide placement: " + (gm.map { $0.state == "missing" ? "no hs1 minimap2 index at import" : $0.state + ($0.error.map { " — " + $0 } ?? "") } ?? "not computed"))
        }
    }
    private func counts() -> [String: Int] {
        var n: [String: Int] = [:]
        for r in rows {
            guard let m = r.mateMap else { continue }
            if m.status == "unique" { n[m.atSite == true ? "site" : "away", default: 0] += 1 } else { n[m.status, default: 0] += 1 }
        }
        return n
    }
}

private func shortSeq(_ s: String) -> String { s.count > 22 ? String(s.prefix(10)) + "…" + String(s.suffix(10)) : s }

private struct SeqCell: View {
    let seq: String
    var body: some View { Text(shortSeq(seq)).font(.system(size: 11, design: .monospaced)).help(seq) }
}

private struct WinCell: View {
    let text: String
    var body: some View {
        if text.isEmpty { Text("–").foregroundStyle(.secondary) }
        else { Text(text).font(.system(size: 11)).help(text) }
    }
}

private struct MateRteCell: View {
    let r: MateRte?
    var body: some View {
        if let r, let nm = r.name {
            HStack(spacing: 3) {
                ClassPill(cls: nm)
                Text("\(F.arrow(r.strand))\(F.strand(r.strand)) \(F.pct(r.identity))").font(.system(size: 11))
            }
        } else { Text("–").foregroundStyle(.secondary) }
    }
}

private struct PairTable: View {
    let rows: [PairRow]
    let d: LocusDetail
    let indexReady: Bool
    @State private var sel = Set<Int>()

    private func items() -> [PairItem] {
        var winOf: [String: ClipWindow] = [:]
        for c in d.clips { if let w = c.window, winOf[c.side] == nil { winOf[c.side] = w } }
        return rows.enumerated().map { i, p in
            let t: [String] = p.windowHits.map { wh in
                let w = winOf[wh.clipSide]
                let span = F.span(w?.contig ?? "", wh.start, wh.end)
                let rep = repeatUnder(w?.rmsk ?? [], wh.start, wh.end)
                return "\(wh.clipSide) win \(span) \(F.arrow(wh.strand))\(F.strand(wh.strand)) \(F.pct(wh.identity)) \(rep)"
            }
            return PairItem(id: i, p: p, win: t.joined(separator: "\n"))
        }
    }

    var body: some View {
        let ready = indexReady
        Table(items(), selection: $sel) {
            Group {
                TableColumn("#") { (it: PairItem) in Text(String(it.id + 1)).foregroundStyle(.secondary) }.width(28)
                TableColumn("sample") { (it: PairItem) in Text(it.p.sample) }.width(min: 80, ideal: 120)
                TableColumn("frag") { (it: PairItem) in Text(it.p.frag).font(.system(size: 11, design: .monospaced)) }.width(min: 50, ideal: 80)
                TableColumn("side") { (it: PairItem) in Text(it.p.side) }.width(30)
                TableColumn("anchor (site) seq") { (it: PairItem) in SeqCell(seq: it.p.anchorSeq) }.width(min: 120, ideal: 170)
            }
            Group {
                TableColumn("anchor genome") { (it: PairItem) in MapCell(m: it.p.anchorMap, indexReady: ready) }.width(min: 120, ideal: 230)
                TableColumn("mate seq") { (it: PairItem) in SeqCell(seq: it.p.mateSeq) }.width(min: 120, ideal: 170)
                TableColumn("len") { (it: PairItem) in Text(String(it.p.mateLen)) }.width(36)
                TableColumn("mate genome") { (it: PairItem) in MapCell(m: it.p.mateMap, indexReady: ready) }.width(min: 120, ideal: 230)
                TableColumn("window hit") { (it: PairItem) in WinCell(text: it.win) }.width(min: 120, ideal: 260)
                TableColumn("mate RTE best") { (it: PairItem) in MateRteCell(r: it.p.mateRte) }.width(min: 100, ideal: 160)
            }
        }
        .contextMenu(forSelectionType: Int.self) { ids in
            let ps = ids.sorted().map { rows[$0] }
            Button("Copy anchor sequence(s)") { copyToPasteboard(ps.map(\.anchorSeq).joined(separator: "\n")) }
            Button("Copy mate sequence(s)") { copyToPasteboard(ps.map(\.mateSeq).joined(separator: "\n")) }
            Button("Copy as FASTA") { copyToPasteboard(fasta(ps)) }
        }
        .frame(height: min(420, CGFloat(rows.count) * 24 + 32))
    }

    private func fasta(_ ps: [PairRow]) -> String {
        ps.map { ">\($0.sample)|\($0.frag)|\($0.side)|anchor\n\($0.anchorSeq)\n>\($0.sample)|\($0.frag)|\($0.side)|mate\n\($0.mateSeq)" }
            .joined(separator: "\n")
    }
}

// MARK: - group 4

private struct KVTable: View {
    let dict: [String: JSONValue]
    var order: [String] = []
    var body: some View {
        let keys = ColumnOrder.sorted(dict.keys, order)
        Grid(alignment: .topLeading, horizontalSpacing: 12, verticalSpacing: 2) {
            ForEach(keys, id: \.self) { k in
                GridRow {
                    Text(k).font(.system(size: 11, weight: .semibold)).foregroundStyle(.secondary)
                    Text(dict[k]?.display ?? "").font(.system(size: 11, design: .monospaced)).textSelection(.enabled)
                        .fixedSize(horizontal: false, vertical: true)
                }
                Divider().gridCellUnsizedAxes(.horizontal)
            }
        }
    }
}

private struct SomaticCard: View {
    let d: LocusDetail
    @State private var open = true
    var body: some View {
        if let so = d.somatic {
            Card(title: "Somatic table · tier \(so["tier"]?.display ?? "?")") {
                DisclosureGroup("\(so.count) columns of the somatic xlsx", isExpanded: $open) { KVTable(dict: so, order: ColumnOrder.somatic) }
                    .font(.system(size: 11.5))
            }
        } else {
            Card(title: "Somatic table") { NA(text: "not in this run's somatic xlsx") }
        }
    }
}

private struct AnnotationCard: View {
    let d: LocusDetail
    @State private var open = false
    var body: some View {
        Card(title: "All annotation columns") {
            DisclosureGroup("\(d.annotation.count) columns", isExpanded: $open) { KVTable(dict: d.annotation, order: ColumnOrder.annotation) }
                .font(.system(size: 11.5))
            Muted("reads: " + d.readsSummary.sorted { $0.key < $1.key }.map { "\($0.key) \($0.value)" }.joined(separator: " · "))
        }
    }
}
