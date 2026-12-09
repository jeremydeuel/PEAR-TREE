// Locus header: title row (the class pill is the class menu), info column, review widget (one verdict is final).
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
            ClassMenu(model: model, d: d, pipeline: cls)
            if let call { Pill(text: call + (score.map { " \(F.num($0, 1))" } ?? ""), bg: callColor(call), fg: .white) }
            Pill(text: kindText(d.discovery), mono: true)
            if let so {
                TierPill(tier: so["tier"]?.display, note: so["tier_note"]?.display, prefix: "somatic tier ")
            }
            ReclassPill(row: model.row, pipeline: cls)
            if !model.annMsg.isEmpty, model.annMsgIsError {
                Text(model.annMsg).font(.system(size: 11)).foregroundStyle(Color(P.bad)).lineLimit(1)
            }
            Spacer()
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

// MARK: - class menu (click the class pill)

/// The class pill of the title row IS the class control: a click opens the list of classes; picking one saves
/// it as the reviewer class (overrides the pipeline class in the list, tree and export).
private struct ClassMenu: View {
    @Bindable var model: DocumentModel
    let d: LocusDetail
    let pipeline: String
    @State private var open = false
    var body: some View {
        Button { open.toggle() } label: {
            HStack(spacing: 3) {
                ClassCell(pipeline: pipeline, override: d.annotationOverride)
                Image(systemName: "chevron.down").font(.system(size: 8, weight: .bold)).foregroundStyle(.secondary)
            }
            .contentShape(Rectangle())
        }
        .buttonStyle(.plain)
        .help("click to change the class of this call")
        .popover(isPresented: $open, arrowEdge: .bottom) { list }
    }

    private var current: String { d.annotationOverride?.class ?? "" }

    private var list: some View {
        let concl = d.annotation["conclusion"]?.display.nonEmpty ?? d.somatic?["conclusion"]?.display.nonEmpty
        return VStack(alignment: .leading, spacing: 6) {
            HStack(spacing: 5) {
                Text("pipeline:").font(.system(size: 11)).foregroundStyle(.secondary)
                ClassPill(cls: pipeline)
                if let concl { Text(concl).font(.system(size: 11)).foregroundStyle(.secondary).lineLimit(1).help(concl) }
            }
            Divider()
            ScrollView {
                VStack(alignment: .leading, spacing: 1) {
                    row("pipeline class (\(pipeline))", on: current.isEmpty) { model.saveAnnotation(clear: false, class: "") }
                    ForEach(model.annotationClasses, id: \.self) { c in
                        row(c, on: current == c) { model.saveAnnotation(class: c) }
                    }
                }
            }
            .frame(maxHeight: 300)
            HStack(spacing: 4) {
                TextField("other class (free text)", text: $model.annFree).textFieldStyle(.roundedBorder)
                    .onSubmit { setFree() }
                Button("set") { setFree() }.disabled(model.annFree.trimmingCharacters(in: .whitespaces).isEmpty)
            }
            TextField("note (why the class is different)", text: $model.annNote, axis: .vertical)
                .lineLimit(1...3).textFieldStyle(.roundedBorder)
                .onSubmit { model.saveAnnotation(class: current) }
            Text(model.annMsg).font(.system(size: 11)).foregroundStyle(model.annMsgIsError ? Color(P.bad) : .secondary).lineLimit(2)
        }
        .controlSize(.small).font(.system(size: 12))
        .padding(12).frame(width: 320)
    }

    private func setFree() {
        let c = model.annFree.trimmingCharacters(in: .whitespaces)
        guard !c.isEmpty else { return }
        model.saveAnnotation(class: c)
        open = false
    }

    private func row(_ title: String, on: Bool, _ action: @escaping () -> Void) -> some View {
        Button { action(); open = false } label: {
            HStack(spacing: 6) {
                Image(systemName: "checkmark").font(.system(size: 10, weight: .bold)).opacity(on ? 1 : 0)
                Text(title).fontWeight(on ? .semibold : .regular)
                Spacer(minLength: 0)
            }
            .padding(.horizontal, 6).padding(.vertical, 3)
            .contentShape(Rectangle())
        }
        .buttonStyle(.plain)
        .background(on ? RoundedRectangle(cornerRadius: 4).fill(Color(P.accent.alpha(0.12))) : nil)
    }
}

// MARK: - review widget

struct VerdictButtons: View {
    var current: String
    var action: (String) -> Void
    var body: some View {
        HStack(spacing: 4) {
            vb("TP", "1", P.ok); vb("FP", "2", P.bad); vb("unsure", "3", P.warn)
            Button("0 clear") { action("") }.controlSize(.small).help("clear verdict (0)")
        }
    }
    private func vb(_ v: String, _ k: String, _ c: NSColor) -> some View {
        let on = current == v
        return Button { action(v) } label: {
            Text("\(k) \(v)").font(.system(size: 12, weight: .semibold))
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
    var body: some View {
        let rv = d.review ?? .unreviewed
        let final = rv.final ?? rv.verdict
        VStack(alignment: .leading, spacing: 4) {
            VerdictButtons(current: final) { model.setVerdict($0) }
            TextField("note (n to focus, ⏎ saves)", text: $model.noteDraft, axis: .vertical)
                .lineLimit(1...3).font(.system(size: 12)).textFieldStyle(.roundedBorder)
                .focused($noteFocus)
                .onSubmit { model.saveNote() }
                .onChange(of: noteFocus) { _, f in if !f { model.saveNote() } }
            Text(model.reviewMsg).font(.system(size: 11)).foregroundStyle(model.reviewMsg.contains("FAILED") ? Color(P.bad) : .secondary)
            if final != rv.verdict, !rv.verdict.isEmpty {
                Text("\(rv.verdict) at the first review, \(final) at an earlier second review\((rv.note2 ?? "").isEmpty ? "" : " (\(rv.note2!))") — set a verdict to replace both")
                    .font(.system(size: 11)).foregroundStyle(Color(P.warn)).fixedSize(horizontal: false, vertical: true)
            }
        }
        .onChange(of: model.focusNoteToken) { _, _ in noteFocus = true }
    }
}
