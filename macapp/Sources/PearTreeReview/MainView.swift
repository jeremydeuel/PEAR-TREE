// Document window: sidebar (locus list with search / filters / sort) + detail (Locus | Reconstruct | Tree).
import SwiftUI
import PTModels
import PTStore

struct MainView: View {
    @Bindable var model: DocumentModel
    var body: some View {
        NavigationSplitView {
            SidebarView(model: model)
                .navigationSplitViewColumnWidth(min: 280, ideal: 330, max: 520)
        } detail: {
            DetailView(model: model)
        }
        .toolbar {
            ToolbarItemGroup(placement: .navigation) {
                Button { model.go(-1) } label: { Image(systemName: "chevron.left") }
                    .help("previous locus (k / ←)").disabled(model.navPrev == nil)
                Button { model.go(1) } label: { Image(systemName: "chevron.right") }
                    .help("next locus (j / →)").disabled(model.navNext == nil)
                Button { model.showTree() } label: { Label("Patient tree", systemImage: "tree") }
                    .labelStyle(.titleAndIcon)
                    .help("show the patient tree with all insertions, without selecting one")
                    .disabled(model.selectedID == nil && model.detail == nil)
            }
            ToolbarItem(placement: .principal) {
                HStack(spacing: 2) {
                    ForEach(Mode.allCases) { m in
                        Button(m.title) { model.jump(m) }
                    }
                }
                .help("jump to a section of the page: Reconstruction (r) · Site & clips (c) · Tree (t)")
            }
            ToolbarItemGroup(placement: .primaryAction) {
                if model.loading { ProgressView().controlSize(.small) }
                Menu {
                    Toggle("Collapse transcripts to genes (g)", isOn: $model.collapseGenes)
                    Toggle("Auto-advance after a verdict key", isOn: $model.autoAdvance)
                    Toggle("Show clip-read mates in hit windows", isOn: $model.showClipMates)
                } label: { Image(systemName: "slider.horizontal.3") }
                .help("view options")
                Button { model.showHelp = true } label: { Image(systemName: "questionmark.circle") }.help("keyboard shortcuts (?)")
            }
        }
        .sheet(isPresented: $model.showHelp) { HelpView(close: { model.showHelp = false }) }
    }
}

// MARK: - sidebar

struct SidebarView: View {
    @Bindable var model: DocumentModel
    @FocusState private var listFocused: Bool
    var body: some View {
        VStack(spacing: 0) {
            VStack(alignment: .leading, spacing: 6) {
                TextField("search id, class, conclusion, note…", text: $model.q)
                    .textFieldStyle(.roundedBorder)
                HStack(spacing: 6) {
                    Picker("tier", selection: $model.tier) {
                        Text("all tiers").tag(String?.none)
                        ForEach(model.tiers, id: \.self) { t in Text("tier \(t) (\(model.meta.somatic?.tiers[t] ?? 0))").tag(String?.some(t)) }
                    }.labelsHidden().help("somatic tier (s cycles)")
                    Picker("class", selection: $model.cls) {
                        Text("any class").tag(String?.none)
                        ForEach(model.meta.classes, id: \.self) { c in Text(c).tag(String?.some(c)) }
                    }.labelsHidden().help("pipeline class")
                }
                HStack(spacing: 6) {
                    Picker("verdict", selection: $model.verdictFilter) {
                        ForEach(VerdictFilter.allCases) { Text($0.title).tag($0) }
                    }.labelsHidden()
                    .help("verdict of the review")
                    MoreFiltersButton(model: model)
                    Menu {
                        Picker("Sort", selection: $model.sort) {
                            Text("xlsx order").tag(LocusSort.order)
                            Text("position").tag(LocusSort.position)
                            Text("tier").tag(LocusSort.tier)
                            Text("carriers ↓").tag(LocusSort.carriers)
                            Text("TPRT score ↓").tag(LocusSort.tprt)
                            Text("class").tag(LocusSort.cls)
                            Text("gap").tag(LocusSort.gap)
                        }.pickerStyle(.inline)
                    } label: { Label("sort", systemImage: "arrow.up.arrow.down") }
                        .menuStyle(.borderlessButton).fixedSize()
                }
                HStack {
                    Toggle("re-classified ≠ pipeline", isOn: $model.reclassifiedOnly).toggleStyle(.checkbox)
                        .help("only loci whose native re-classification differs from the pipeline class")
                    Spacer()
                    Text("\(model.summaries.count) / \(model.meta.nLoci)").font(.system(size: 11)).foregroundStyle(.secondary)
                }
                .font(.system(size: 11.5))
            }
            .controlSize(.small)
            .padding(10)
            Divider()
            List(selection: $model.selectedID) {
                ForEach(model.summaries) { s in
                    LocusRowView(s: s, pair: model.svPair(for: s.id)).tag(s.id)
                }
            }
            .listStyle(.sidebar)
            .focused($listFocused)
            .onChange(of: model.focusListToken) { _, _ in listFocused = true }
            Divider()
            HStack {
                Text(model.status).font(.system(size: 10.5)).foregroundStyle(.secondary).lineLimit(1)
                Spacer()
            }
            .padding(.horizontal, 10).padding(.vertical, 4)
        }
    }
}

struct LocusRowView: View {
    let s: LocusSummary
    /// the balanced SV this row is one breakpoint of (its partner row is the neighbour)
    var pair: BalancedSVPair? = nil
    var body: some View {
        VStack(alignment: .leading, spacing: 3) {
            HStack(spacing: 5) {
                Text(s.id).font(.system(size: 12, design: .monospaced)).lineLimit(1)
                Spacer(minLength: 2)
                VerdictPill(review: s.review)
            }
            HStack(spacing: 4) {
                ClassCell(pipeline: s.class, override: s.annotationOverride)
                if s.tier != nil { TierPill(tier: s.tier, note: s.tierNote) }
                if let n = s.nCarriers {
                    Text("\(n) carr.").font(.system(size: 10.5)).foregroundStyle(.secondary).help("\(n) carrier colonies")
                }
                if s.reclassified {
                    Text("↻ \(s.reClass ?? "")").font(.system(size: 10.5, weight: .semibold)).foregroundStyle(Color(P.warn)).lineLimit(1)
                        .help("re-classified as \(s.reClass ?? "") (pipeline: \(s.class ?? "?"))\n\(s.reConclusion ?? "")")
                }
            }
            if let pair, let o = pair.partner(of: s.id) {
                Text("⇄ \(pair.name) · breakpoint \(pair.a.id == s.id ? "1" : "2") of 2 · with \(o.id)")
                    .font(.system(size: 10.5, weight: .medium)).foregroundStyle(Color(P.genomeUnique)).lineLimit(1)
                    .help("\(pair.kind.title): this locus and \(o.id) are the two breakpoints of ONE rearrangement in the same "
                          + "\(pair.sharedCarriers.count == 1 ? "colony" : "\(pair.sharedCarriers.count) colonies")")
            }
        }
        .padding(.vertical, 2)
        .overlay(alignment: .leading) {
            if pair != nil { Rectangle().fill(Color(P.genomeUnique)).frame(width: 3).offset(x: -7) }
        }
    }
}

// MARK: - detail

/// One scrolling page per locus: header (fixed), then reconstruction, insertion site / context, the two
/// clips, the tables and the patient tree.
struct DetailView: View {
    @Bindable var model: DocumentModel
    var body: some View {
        GeometryReader { geo in
            Group {
                if let d = model.detail {
                    VStack(spacing: 0) {
                        HeaderView(model: model, d: d)
                        Divider()
                        ZStack(alignment: .top) {
                            page(d, geo.size.width)
                            if model.loading {
                                HStack(spacing: 8) { ProgressView().controlSize(.small); Text("loading \(model.selectedID ?? "")…") }
                                    .padding(.horizontal, 14).padding(.vertical, 8)
                                    .background(RoundedRectangle(cornerRadius: 6).fill(.regularMaterial))
                                    .padding(.top, 30)
                            }
                        }
                        .opacity(model.loading ? 0.7 : 1)
                    }
                } else if let e = model.loadError {
                    VStack(alignment: .leading) { Text("Error").font(.headline).foregroundStyle(Color(P.bad)); Text(e) }.padding(30)
                } else if model.loading {
                    ProgressView("loading \(model.selectedID ?? "")…").frame(maxWidth: .infinity, maxHeight: .infinity)
                } else {
                    ScrollView {
                        VStack(alignment: .leading, spacing: 10) {
                            Text("\(model.patient) · \(model.assembly) · \(model.meta.nLoci) somatic loci").font(.title3)
                            Text("Select a locus in the list (j / k step through it, ? = keys).").foregroundStyle(.secondary)
                            ForEach(model.svPairs) { p in
                                BalancedSVCard(model: model, pair: p, current: nil, width: geo.size.width)
                            }
                            TreeSection(model: model, d: nil, width: geo.size.width)
                        }
                        .padding(.horizontal, 14).padding(.vertical, 10)
                    }
                }
            }
            .frame(width: geo.size.width, height: geo.size.height)
        }
        .background(Color(nsColor: .windowBackgroundColor))
    }

    private func page(_ d: LocusDetail, _ width: CGFloat) -> some View {
        ScrollViewReader { proxy in
            ScrollView {
                VStack(alignment: .leading, spacing: 10) {
                    GroupHeader(n: "1", title: "Reconstruction", color: P.bp,
                                sub: "the inserted allele rebuilt from the junction reads, and every read placed on it").id("sec-recon")
                    if let pair = model.svPair(for: d.id) {
                        BalancedSVCard(model: model, pair: pair, current: d.id, width: width)
                    } else if let rc = model.row?.reClass, rc == "SV_TRANSLOCATION" || rc == "SV_INVERSION" {
                        Card(title: rc == "SV_TRANSLOCATION" ? "Balanced translocation breakpoint" : "Balanced inversion breakpoint") {
                            Text(model.row?.reConclusion ?? "").font(.system(size: 12)).textSelection(.enabled)
                                .fixedSize(horizontal: false, vertical: true)
                            Muted("The R and L clips are the two sides of ONE breakpoint on the partner: nothing is inserted here. "
                                  + "The model below still draws them as the two ends of a single insert with an unresolved middle; "
                                  + "read it as two junctions (this flank → partner, partner → this flank).")
                                .fixedSize(horizontal: false, vertical: true)
                        }
                    }
                    if let r = model.recon, r.id == d.id {
                        ReconstructSections(model: model, R: r, width: width, rmsk: (d.view40k?.rmsk ?? []) + (d.view400?.rmsk ?? []))
                    } else if model.reconMissing {
                        Card(title: "Reconstruction") { NA(text: "no insert reconstruction stored for \(d.id) (somatic loci only)") }
                    }
                    LocusSections(model: model, d: d, width: width)
                    TreeSection(model: model, d: d, width: width)
                }
                .padding(.horizontal, 14).padding(.vertical, 10)
            }
            .onChange(of: model.scrollTarget) { _, t in
                if let t { dlog("scroll to \(t)"); withAnimation(.easeInOut(duration: 0.2)) { proxy.scrollTo(t, anchor: .top) }; model.scrollTarget = nil }
            }
            .onAppear {
                if let t = model.scrollTarget {
                    DispatchQueue.main.asyncAfter(deadline: .now() + 0.3) { proxy.scrollTo(t, anchor: .top); model.scrollTarget = nil }
                }
            }
            .onChange(of: d.id) { _, _ in proxy.scrollTo("sec-recon", anchor: .top) }
        }
    }
}

// MARK: - help

struct HelpView: View {
    var close: () -> Void
    static let keys: [(String, String)] = [
        ("j / →", "next locus (in the current list filter)"), ("k / ←", "previous locus"),
        ("1 / 2 / 3", "verdict TP / FP / unsure"),
        ("0", "clear verdict"), ("n", "focus the note (⏎ saves)"), ("g", "collapse transcripts to genes"),
        ("l", "focus the locus list"), ("s", "cycle the somatic tier filter"),
        ("r / c / t", "jump to the reconstruction / site & clips / tree"), ("⌘1 / ⌘2 / ⌘3", "the same jumps"),
        ("⌘I", "import a run folder"), ("⌘E", "export reviews (TSV)"), ("?", "this help"),
    ]
    var body: some View {
        VStack(alignment: .leading, spacing: 10) {
            Text("Keyboard shortcuts").font(.title2.bold())
            Grid(alignment: .leading, horizontalSpacing: 16, verticalSpacing: 4) {
                ForEach(Self.keys, id: \.0) { k, v in
                    GridRow { Text(k).font(.system(.body, design: .monospaced)).bold(); Text(v) }
                }
            }
            Text("Directions: all strands are hs1 strands; clip/mate sequences are hs1-site-forward. R clip = 5′ junction (upstream flank → insert), L clip = 3′ junction (insert → downstream flank). Hover any track element for details; right-click to copy sequences / coordinates.")
                .font(.callout).foregroundStyle(.secondary).fixedSize(horizontal: false, vertical: true)
            HStack { Spacer(); Button("Close", action: close).keyboardShortcut(.defaultAction) }
        }
        .padding(20).frame(width: 560)
    }
}

/// The web list's TPRT-call and minimum-carriers filters, in a popover.
struct MoreFiltersButton: View {
    @Bindable var model: DocumentModel
    @State private var open = false
    var body: some View {
        Button { open.toggle() } label: {
            Image(systemName: model.moreFiltersActive ? "line.3.horizontal.decrease.circle.fill" : "line.3.horizontal.decrease.circle")
        }
        .buttonStyle(.borderless)
        .help("more filters: TPRT call, minimum carriers")
        .popover(isPresented: $open, arrowEdge: .bottom) {
            Form {
                Picker("TPRT call", selection: $model.tprtCall) {
                    Text("any").tag(String?.none)
                    ForEach(model.meta.calls, id: \.self) { Text($0).tag(String?.some($0)) }
                }
                HStack {
                    TextField("min carriers", value: $model.minCarriers, format: .number)
                        .frame(width: 70)
                    Stepper("", value: Binding(get: { model.minCarriers ?? 0 },
                                               set: { model.minCarriers = $0 > 0 ? $0 : nil }), in: 0...10000)
                        .labelsHidden()
                    Text("min carriers").foregroundStyle(.secondary)
                }
                Button("Clear") { model.tprtCall = nil; model.minCarriers = nil }
                    .disabled(!model.moreFiltersActive)
            }
            .padding(12).frame(width: 280)
        }
    }
}
