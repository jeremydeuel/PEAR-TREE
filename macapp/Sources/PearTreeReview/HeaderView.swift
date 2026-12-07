// Locus header (views.js header) + review widget, second sign-off, reviewer annotation override,
// re-classification (native app) — the web app's sticky head card.
import SwiftUI
import PTBase
import PTModels
import PTStore

struct HeaderView: View {
    @Bindable var model: DocumentModel
    let d: LocusDetail
    var body: some View {
        VStack(alignment: .leading, spacing: 6) {
            TitleRow(model: model, d: d)
            HStack(alignment: .top, spacing: 14) {
                InfoColumn(model: model, d: d).frame(maxWidth: .infinity, alignment: .leading)
                ReviewWidget(model: model, d: d).frame(width: 300)
                AnnotationWidget(model: model, d: d).frame(width: 300)
            }
        }
        .padding(.horizontal, 14).padding(.vertical, 8)
        .background(Color(P.card))
    }
}

private func kindText(_ d: Discovery) -> String {
    switch d.kind {
    case "TSD": return "TSD \(d.gap ?? 0) bp"
    case "DELETION": return "target-site deletion \(abs(d.gap ?? 0)) bp"
    case "BLUNT": return "blunt"
    case "ONE_SIDED": return "one-sided (\(d.oneSidedToken ?? "?"))"
    default: return d.kind
    }
}

private struct TitleRow: View {
    @Bindable var model: DocumentModel
    let d: LocusDetail
    var body: some View {
        let a = d.annotation, so = d.somatic
        let cls = a["class"]?.display.nonEmpty ?? so?["element_class"]?.display.nonEmpty ?? "?"
        let call = a["tprt_call"]?.display.nonEmpty ?? so?["tprt_call"]?.display.nonEmpty
        let score = a["tprt_score"]?.double
        HStack(spacing: 8) {
            Text(d.id).font(.system(size: 17, weight: .semibold, design: .monospaced)).textSelection(.enabled)
            CopyButton { d.id }
            Text(d.patient).foregroundStyle(.secondary)
            if let i = d.index, let t = d.total { Text("#\(F.int(i + 1)) / \(F.int(t))").foregroundStyle(.secondary) }
            ClassCell(pipeline: cls, override: d.annotationOverride)
            if let call { Pill(text: call + (score.map { " \(F.num($0, 1))" } ?? ""), bg: callColor(call), fg: .white) }
            Pill(text: kindText(d.discovery), mono: true)
            if let so {
                TierPill(tier: so["tier"]?.display, note: so["tier_note"]?.display, prefix: "somatic tier ")
            }
            ReclassPill(row: model.row, pipeline: cls)
            Spacer()
            if model.mode == .locus, d.somatic != nil {
                Button("Reconstruct insert ▸") { model.mode = .reconstruct }
                    .help("somatic review: reconstruct the inserted sequence vs L1HS/L1PA2/L1PA3/AluY/SVA, inversions, duplications, transductions, mate matching (r)")
            } else if model.mode == .reconstruct {
                Button("◀ Locus page") { model.mode = .locus }.help("back to the locus page (r)")
            }
        }
    }
}

extension String { var nonEmpty: String? { isEmpty ? nil : self } }

/// Re-classification pill: flagged (orange, ↻) when it differs from the pipeline class.
struct ReclassPill: View {
    var row: LocusRow?
    var pipeline: String?
    var body: some View {
        if let rc = row?.reClass {
            let differs = rc != (row?.class ?? pipeline)
            Pill(text: (differs ? "↻ re-class " : "re-class ") + rc, bg: differs ? P.warn : P.line2, fg: differs ? .white : P.fg,
                 help: "re-classification (native rules \(row?.reRules ?? "?")): \(rc)\n\(row?.reConclusion ?? "")" +
                    (differs ? "\nDIFFERS from the pipeline class \(row?.class ?? pipeline ?? "?")" : "\nsame class as the pipeline"))
        }
    }
}

private struct InfoColumn: View {
    @Bindable var model: DocumentModel
    let d: LocusDetail
    @State private var showNotes = false
    @State private var showCarriers = false
    var body: some View {
        let disc = d.discovery, lift = d.lift, a = d.annotation, so = d.somatic, gt = d.genotype
        let concl = a["conclusion"]?.display.nonEmpty ?? so?["conclusion"]?.display.nonEmpty
        VStack(alignment: .leading, spacing: 3) {
            FlowLayout(spacing: 16, lineSpacing: 2) {
                HStack(spacing: 4) {
                    KV(k: "discovery (\(disc.assembly))", v: F.span(disc.contig, disc.start, disc.end), mono: true)
                    CopyButton { F.plain(disc.contig, disc.start, disc.end) }
                }
                if let c = lift.contig {
                    HStack(spacing: 4) {
                        KV(k: "hs1 lift", v: "\(F.span(c, lift.start, lift.end)) (\(F.strand(lift.strand)))", mono: true,
                           help: lift.strand == "-" ? "chain maps to hs1 − strand; views are drawn on hs1 + (sequences reverse-complemented)" : "chain maps to hs1 +")
                        if !lift.ok { Pill(text: "lift not ok", bg: P.warn, help: lift.note) }
                        if !lift.note.isEmpty { Muted(lift.note) }
                    }
                } else { KV(k: "hs1 lift", v: nil) }
                KV(k: "carriers", v: gt.nCarriers.map { "\($0)\(gt.nColonies.map { " / \($0)" } ?? "") colonies" })
                KV(k: "joint best", v: gt.jointBest ?? a["joint_best"]?.display)
                if !gt.carriers.isEmpty {
                    Button("carrier colonies (\(gt.carriers.count))") { showCarriers.toggle() }
                        .buttonStyle(.link).font(.system(size: 11))
                        .popover(isPresented: $showCarriers) {
                            VStack(alignment: .leading) {
                                Text(gt.carriers.joined(separator: "  ")).font(.system(size: 11, design: .monospaced))
                                    .textSelection(.enabled).frame(width: 420, alignment: .leading)
                                CopyButton { gt.carriers.joined(separator: "\n") }
                            }.padding(10)
                        }
                }
            }
            HStack(alignment: .firstTextBaseline, spacing: 5) {
                Text("conclusion").font(.system(size: 11)).foregroundStyle(.secondary)
                Text(concl ?? "n/a").font(.system(size: 12, weight: .semibold)).lineLimit(2).textSelection(.enabled)
                    .help(concl ?? "")
            }
            if let so {
                let parts = ["\(so["joint_class"]?.display.nonEmpty ?? "?") · \(so["joint_best"]?.display.nonEmpty ?? "?") · \(so["n_carriers"]?.display.nonEmpty ?? "?") carrier(s)",
                             so["treefit_v2_label"]?.display.nonEmpty.map { "tree_fit \($0)" },
                             so["carrier_vaf_mean"]?.double.map { "carrier VAF \(F.num($0, 2))" }].compactMap { $0 }
                KV(k: "somatic call", v: parts.joined(separator: " · "))
            }
            ReclassLine(model: model, showNotes: $showNotes)
        }
    }
}

private struct ReclassLine: View {
    @Bindable var model: DocumentModel
    @Binding var showNotes: Bool
    var body: some View {
        let row = model.row
        let differs = row?.reClass != nil && row?.reClass != row?.class
        HStack(alignment: .firstTextBaseline, spacing: 6) {
            Text("re-classification").font(.system(size: 11)).foregroundStyle(.secondary)
            if let rc = row?.reClass {
                ClassPill(cls: rc)
                if differs { Text("≠ pipeline \(row?.class ?? "?")").font(.system(size: 11, weight: .semibold)).foregroundStyle(Color(P.warn)) }
                Text(row?.reConclusion ?? "").font(.system(size: 11.5)).lineLimit(1).help(row?.reConclusion ?? "").textSelection(.enabled)
                if let notes = row?.reNotes, !notes.isEmpty {
                    Button("rule notes (\(notes.count))") { showNotes.toggle() }.buttonStyle(.link).font(.system(size: 11))
                        .popover(isPresented: $showNotes) {
                            VStack(alignment: .leading, spacing: 4) {
                                Text("Re-classification · \(row?.reRules ?? "")").font(.headline)
                                Text("class \(rc) — \(row?.reConclusion ?? "")").textSelection(.enabled)
                                Divider()
                                ForEach(Array(notes.enumerated()), id: \.offset) { _, n in
                                    Text("• " + n).font(.system(size: 11.5, design: .monospaced)).textSelection(.enabled)
                                }
                                Text("updated \(F.stamp(row?.reUpdated))").font(.caption).foregroundStyle(.secondary)
                            }.padding(12).frame(maxWidth: 560, alignment: .leading)
                        }
                }
            } else {
                NA(text: "not re-classified yet")
            }
            Button(model.reclassRunning ? "Re-classifying…" : "Re-classify") { model.reclassify() }
                .controlSize(.small).disabled(model.reclassRunning)
                .help("re-run the native annotate_v2 rules over every locus of this document (stored evidence)")
            if !model.reclassText.isEmpty { Muted(model.reclassText).lineLimit(1) }
        }
        .padding(differs ? 3 : 0)
        .background(differs ? RoundedRectangle(cornerRadius: 4).fill(Color(P.warn.alpha(0.1))) : nil)
        .overlay(differs ? RoundedRectangle(cornerRadius: 4).strokeBorder(Color(P.warn.alpha(0.6))) : nil)
    }
}

// MARK: - review widget

struct VerdictButtons: View {
    var current: String
    var keys: Bool
    var action: (String) -> Void
    var body: some View {
        HStack(spacing: 4) {
            vb("TP", "1", P.ok); vb("FP", "2", P.bad); vb("unsure", "3", P.warn)
            Button(keys ? "0 clear" : "clear") { action("") }.controlSize(.small).help("clear verdict (0)")
        }
    }
    private func vb(_ v: String, _ k: String, _ c: NSColor) -> some View {
        let on = current == v
        return Button { action(v) } label: {
            Text(keys ? "\(k) \(v)" : v).font(.system(size: 12, weight: .semibold))
                .padding(.horizontal, 8).padding(.vertical, 2)
                .foregroundStyle(on ? Color.white : Color.primary)
                .background(RoundedRectangle(cornerRadius: 5).fill(on ? Color(c) : Color(P.line2)))
                .overlay(RoundedRectangle(cornerRadius: 5).strokeBorder(Color(on ? c : P.line)))
        }
        .buttonStyle(.plain)
        .help("\(v) (key \(k))")
    }
}

private struct ReviewWidget: View {
    @Bindable var model: DocumentModel
    let d: LocusDetail
    @FocusState private var noteFocus: Bool
    @FocusState private var note2Focus: Bool
    var body: some View {
        let rv = d.review ?? .unreviewed
        let second = model.secondMode
        VStack(alignment: .leading, spacing: 4) {
            HStack(spacing: 4) {
                if rv.secondRequired == true { Text("1st").font(.system(size: 11, weight: .bold)).foregroundStyle(.secondary) }
                VerdictButtons(current: rv.verdict, keys: !second) { model.setVerdict($0, second: false) }
            }
            TextField("note (n to focus, ⏎ saves)", text: $model.noteDraft, axis: .vertical)
                .lineLimit(1...3).font(.system(size: 12)).textFieldStyle(.roundedBorder)
                .focused($noteFocus)
                .onSubmit { model.saveNote(second: false) }
                .onChange(of: noteFocus) { _, f in if !f { model.saveNote(second: false) } }
            Text(model.reviewMsg).font(.system(size: 11)).foregroundStyle(model.reviewMsg.contains("FAILED") ? Color(P.bad) : .secondary)
            if rv.secondRequired == true {
                VStack(alignment: .leading, spacing: 3) {
                    HStack(spacing: 4) {
                        Text("2nd").font(.system(size: 11, weight: .bold))
                            .help("LINE / ALU / SVA: only TP at the first review AND TP at this second sign-off is a genuine true positive")
                        VerdictButtons(current: rv.verdict2 ?? "", keys: second) { model.setVerdict($0, second: true) }
                    }
                    HStack {
                        let f = rv.final ?? "pending"
                        let txt = ["TP": "genuine TP ✓✓", "pending": "awaiting second sign-off", "FP": "rejected at second review",
                                   "unsure": "unsure at second review"][f] ?? f
                        let vi = verdictInfo(Review(verdict: "TP", secondRequired: true, final: f))
                        Pill(text: txt, bg: vi.bg, fg: vi.fg, dashed: vi.dashed)
                        Text(model.review2Msg).font(.system(size: 11)).foregroundStyle(.secondary).lineLimit(2)
                    }
                    TextField("second-review note", text: $model.note2Draft, axis: .vertical)
                        .lineLimit(1...2).font(.system(size: 12)).textFieldStyle(.roundedBorder)
                        .focused($note2Focus)
                        .onSubmit { model.saveNote(second: true) }
                        .onChange(of: note2Focus) { _, f in if !f { model.saveNote(second: true) } }
                }
                .padding(5)
                .overlay(RoundedRectangle(cornerRadius: 5).stroke(Color(second ? P.accent : P.line),
                                                                  style: StrokeStyle(lineWidth: second ? 2 : 1, dash: second ? [] : [4, 3])))
            }
        }
        .onChange(of: model.focusNoteToken) { _, _ in
            if model.secondMode { note2Focus = true } else { noteFocus = true }
        }
    }
}

// MARK: - reviewer annotation override

private struct AnnotationWidget: View {
    @Bindable var model: DocumentModel
    let d: LocusDetail
    var body: some View {
        let a = d.annotation, so = d.somatic
        let pipe = a["class"]?.display.nonEmpty ?? so?["element_class"]?.display.nonEmpty ?? "?"
        let concl = a["conclusion"]?.display.nonEmpty ?? so?["conclusion"]?.display.nonEmpty
        VStack(alignment: .leading, spacing: 4) {
            HStack(spacing: 4) {
                Text("pipeline:").font(.system(size: 11)).foregroundStyle(.secondary)
                ClassPill(cls: pipe)
                if let concl { Text(concl).font(.system(size: 11)).foregroundStyle(.secondary).lineLimit(1).help(concl) }
            }
            HStack(spacing: 4) {
                Text("reviewer:").font(.system(size: 11)).foregroundStyle(.secondary)
                Picker("", selection: $model.annChoice) {
                    Text("— pipeline class —").tag("")
                    ForEach(model.annotationClasses, id: \.self) { Text($0).tag($0) }
                    Text("other (free text)…").tag(DocumentModel.OTHER)
                }
                .labelsHidden().controlSize(.small).frame(maxWidth: 170)
                .help("reviewer class (overrides the pipeline class in the list, tree and export)")
                Button("save") { model.saveAnnotation() }.controlSize(.small).help("save the reviewer annotation")
                Button("clear") { model.saveAnnotation(clear: true) }.controlSize(.small)
                    .help("remove the override (back to the pipeline class)")
            }
            if model.annChoice == DocumentModel.OTHER {
                TextField("free-text class", text: $model.annFree).controlSize(.small).textFieldStyle(.roundedBorder)
                    .onSubmit { model.saveAnnotation() }
            }
            TextField("annotation note (why the class is different)", text: $model.annNote, axis: .vertical)
                .lineLimit(1...2).font(.system(size: 12)).textFieldStyle(.roundedBorder)
                .onSubmit { model.saveAnnotation() }
            Text(model.annMsg).font(.system(size: 11)).foregroundStyle(model.annMsgIsError ? Color(P.bad) : .secondary).lineLimit(2)
        }
    }
}
