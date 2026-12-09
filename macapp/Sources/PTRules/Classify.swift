// PTRules — `VariantAnnotationContainer.element_class` / `locus_class`, tools/rte/locus_class.py,
// `GeneModel` (insertion-site annotation) and the public `classify` entry point.
import Foundation

// MARK: - element_class

/// `VariantAnnotationContainer.element_class`: coarse class of a conclusion string. The element
/// head wins over the additive ` [SV:` / ` [site:` / ` [gt:` suffixes; order matters (the SV flag
/// and pseudogene calls also contain element-like tokens).
public func elementClass(_ conclusion: String) -> String {
    func head(_ s: String, _ sep: String) -> String {
        if let r = s.range(of: sep) { return String(s[..<r.lowerBound]) }
        return s
    }
    let h = head(head(head(conclusion, " [SV:"), " [site:"), " [gt:")
    let u = h.uppercased()
    if h.hasPrefix("proviral LTR") { return "PROVIRUS_LTR" }
    // the app's own HML-2 call (no pipeline counterpart); kept apart from the vector PROVIRUS_LTR
    if h.hasPrefix("HERV-K (HML-2) LTR") { return "HERVK_LTR" }
    // and the app's own mouse-ERV call (IAP / ETn-MusD / MMERVK10C / MuLV)
    if h.hasPrefix("mouse ERV LTR") { return "ERV_LTR" }
    if h.hasPrefix("SV_DELETION") { return "SV_DELETION" }
    if h.hasPrefix("SV_INVERSION") { return "SV_INVERSION" }
    if h.hasPrefix("SV_TRANSLOCATION") { return "SV_TRANSLOCATION" }
    if h.hasPrefix("SV_DUPLICATION") || h.hasPrefix("tandem/segmental duplication") || h.hasPrefix("local duplication") {
        return "SV_DUPLICATION"
    }
    if u.contains("PSEUDOGENE") { return "processed_pseudogene" }
    if h == "artefact" { return "artefact" }
    if u.contains("SVA") { return "SVA" }
    if u.contains("ALU") { return "ALU" }
    if u.contains("L1") || u.contains("LINE") { return "LINE1" }
    if u.contains("MICROSATELLITE") { return "microsatellite" }
    if u.contains("TEMPLATED") { return "templated_insertion" }
    if ["TRANSLOCATION", "INVERSION", "INTRACHROMOSOMAL SV", "DELETION", "DUPLICATION", "NON-RTE SV"].contains(where: u.contains) {
        return "non_RTE_SV"
    }
    if u.hasPrefix("UNKNOWN") { return "unknown" }
    return "RTE_other"      // a mapped / Dfam RTE that is none of the big three (HERV/LTR, MIR, ...)
}

// MARK: - tools/rte/locus_class.py

/// Port of tools/rte/locus_class.py: a confident tools/rte verdict overrides only the legacy
/// FALLBACK classes (unknown / artefact / templated_insertion); see that module's precedence.
public enum RteLocusClass {
    static let fallback: Set<String> = ["unknown", "artefact", "templated_insertion"]
    static let confident: Set<String> = ["TPRT", "LIKELY_TPRT"]
    /// A promotion to class SVA needs the full TPRT call (tools/rte/locus_class.py SVA_CONFIDENT,
    /// branch sva-rte-tprt-only fe5414e): on 52 runs against 1000G, LIKELY_TPRT promotions were
    /// 1.4% of class-SVA loci on a 1kG SVA site but 68% of the class-SVA loci outside 1kG.
    static let svaConfident: Set<String> = ["TPRT"]
    static func isConfident(_ call: String, for cls: String) -> Bool {
        (cls == "SVA" ? svaConfident : confident).contains(call)
    }
    static let classOf = ["L1": "LINE1", "ALU": "ALU", "SVA": "SVA"]
    static let structureText = [
        "FULL_LENGTH": "full-length", "TRUNCATED_5P": "5'-truncated",
        "INVERTED_5P": "5'-inverted (twin priming)", "INVERTED_5P_SWITCH": "5'-inverted with template switch",
        "5P_UNRESOLVED": "5' end unresolved",
    ]

    static func field(_ src: RteSource?, _ k: String) -> String { src?.fields[k] ?? "" }

    public static func sourceClass(_ sources: [String: RteSource], _ sid: String) -> String {
        if sid.hasPrefix("novel:") { return "LINE1" }        // the novel-source rule only accepts L1
        let src = sources[sid]
        var sc = src.map { s in !field(s, "element_class").isEmpty ? field(s, "element_class") : field(s, "class") } ?? ""
        if sc.isEmpty { sc = sid.uppercased().hasPrefix("SVA") ? "SVA" : "L1" }
        return classOf[sc] ?? "LINE1"
    }

    public static func sourceLabel(_ sources: [String: RteSource], _ sid: String) -> String {
        guard !sid.hasPrefix("novel:"), let src = sources[sid] else { return sid }
        var bits: [String] = []
        var band = !field(src, "band_published").isEmpty ? field(src, "band_published") : field(src, "band")
        band = (band == "." || band.isEmpty) ? "" : String(band.split(separator: "/", omittingEmptySubsequences: false).last!)
        if !band.isEmpty { bits.append(band) }
        for k in ["l1base_id", "intact_id", "alt_id"] {
            let v = field(src, k)
            if v != "" && v != "." { bits.append(v); break }
        }
        return bits.isEmpty ? sid : "\(sid) (\(bits.joined(separator: ", ")))"
    }

    static func credibleSource(_ rec: RteRecordEvidence) -> String? {
        guard let t = rec.tags.first(where: { $0.hasPrefix("TD3P_SOURCE=") }) else { return nil }
        let sid = String(t.split(separator: "=", maxSplits: 1, omittingEmptySubsequences: false)[1])
        if sid.hasPrefix("novel:") && (rec.detail["novel_tier"]?.text ?? "") != "A" { return nil }
        return sid
    }

    public static func describe(_ rec: RteRecordEvidence, _ sources: [String: RteSource]) -> String {
        var parts: [String] = []
        if classOf[rec.element] != nil {
            parts.append(rec.consensus.isEmpty ? rec.element : rec.consensus)
            parts.append(structureText[rec.structure] ?? rec.structure)
            let d = rec.detail
            if rec.structure.hasPrefix("INVERTED_5P"), let inv = d["inv"], inv.truthy {
                var s = "inv \(inv.text)"
                if let j = d["inv_junction"], j.truthy, j.text != "unresolved" { s += " \(j.text)" }
                parts.append(s)
            } else if rec.structure == "TRUNCATED_5P", let j5 = d["j5"], !j5.noneOrEmpty {
                parts.append("from \(j5.text)")
            }
        } else if rec.element == "PSEUDOGENE" {
            parts.append("processed pseudogene \(rec.detail["exon_junction"]?.text ?? "")"
                .trimmingCharacters(in: .whitespaces))
        } else if rec.element == "ORPHAN_TD" {
            parts.append("orphan 3' transduction")
        }
        if let sid = credibleSource(rec) {
            var txt = "3' transduction from \(sourceLabel(sources, sid))"
            if let te = rec.detail["td_end"], !te.noneOrEmpty { txt += ", ends \(te.text) bp into its flank" }
            parts.append(txt)
        }
        return parts.filter { !$0.isEmpty }.joined(separator: ", ")
    }

    /// `locus_class(legacy, rec, lib, templated_source)` -> (class, appended verdict or "").
    /// `flankHit` is the precomputed `flank_source_at(lib, *templated_source)` (sid, offset).
    public static func locusClass(_ legacy: String, record rec: RteRecordEvidence?, sources: [String: RteSource],
                                  flankHit: (String, Int)?) -> (String, String) {
        if !fallback.contains(legacy) { return (legacy, "") }
        // annotate found nothing (artefact): only a full TPRT verdict overrides it, LIKELY_TPRT is just
        // reported (tools/rte/locus_class.py rule 2, branch rte-lowcomplexity 8dae610: PD43294 20:60896842
        // poly-G mates at a G-rich minisatellite -> "SVA_E, full-length", LIKELY_TPRT)
        if legacy == "artefact", rec?.tprtCall != "TPRT" {
            return (legacy, rec.map { describe($0, sources) } ?? "")
        }
        if let rec = rec {
            let verdict = describe(rec, sources)
            if let c = classOf[rec.element], isConfident(rec.tprtCall, for: c) { return (c, verdict) }
            if rec.element == "PSEUDOGENE" && rec.tags.contains("EXON_JUNCTION") { return ("processed_pseudogene", verdict) }
            if let sid = credibleSource(rec), rec.element == "ORPHAN_TD" || rec.tags.contains("TD3P"),
               isConfident(rec.tprtCall, for: sourceClass(sources, sid)) {
                return (sourceClass(sources, sid), verdict)
            }
        }
        if legacy == "templated_insertion", let (sid, off) = flankHit {
            return (sourceClass(sources, sid),
                    "3' transduction from \(sourceLabel(sources, sid)), source \(off) bp into its 3' flank")
        }
        return (legacy, "")
    }
}

/// `_TEMPLATED_SOURCE = templated/complex insertion \(source ([^:\s()]+):(\d+)\)` (first match).
func templatedSource(_ concl: String) -> (String, Int)? {
    let re = try! NSRegularExpression(pattern: #"templated/complex insertion \(source ([^:\s()]+):(\d+)\)"#)
    let ns = concl as NSString
    guard let m = re.firstMatch(in: concl, range: NSRange(location: 0, length: ns.length)) else { return nil }
    guard let p = Py.parseInt(Substring(ns.substring(with: m.range(at: 2)))) else { return nil }
    return (ns.substring(with: m.range(at: 1)), p)
}

/// `VariantAnnotationContainer.locus_class(key, concl)`: element_class + the RTE override.
public func locusClass(conclusion concl: String, rte: RteEvidence?) -> (cls: String, conclusion: String, note: String?) {
    let cls = elementClass(concl)
    guard let rte = rte else { return (cls, concl, nil) }
    var sources: [String: RteSource] = [:]
    for s in rte.sources where sources[s.id] == nil { sources[s.id] = s }
    var flank: (String, Int)? = nil
    if let ts = templatedSource(concl),
       let h = rte.templatedFlankHits.first(where: { $0.contig == ts.0 && $0.pos == ts.1 }),
       let sid = h.sourceId, let off = h.offset {
        flank = (sid, off)
    }
    let (new, note) = RteLocusClass.locusClass(cls, record: rte.record, sources: sources, flankHit: flank)
    if new != cls && !note.isEmpty { return (new, "\(concl); RTE: \(note)", note) }
    return (new, concl, nil)
}

// MARK: - GeneModel (insertion-site annotation)

/// Port of `annotate_v2.GeneModel.annotate` over pre-resolved genes of the title's contig.
/// ORTHOGONAL to the element identity: says WHERE an insertion landed, never WHAT.
public struct GeneSiteModel: Sendable {
    struct Gene { var gs: Int; var ge: Int; var name: String; var strand: String; var exons: [(Int, Int)] }
    let genes: [Gene]          // sorted like the Python list (by (gs, ge, name, strand, exons))
    let cfg: RuleConfig

    public init(genes raw: [SiteGene], config: RuleConfig) {
        cfg = config
        var gs: [Gene] = []
        for g in raw {
            let ivs = g.exons.compactMap { $0.count >= 2 ? ($0[0], $0[1]) : nil }.sorted { $0 < $1 }
            guard var cur = ivs.first else { continue }
            var merged: [(Int, Int)] = []
            for (s, e) in ivs.dropFirst() {
                if s <= cur.1 { cur.1 = max(cur.1, e) } else { merged.append(cur); cur = (s, e) }
            }
            merged.append(cur)
            gs.append(Gene(gs: merged.first!.0, ge: merged.last!.1, name: g.name, strand: g.strand, exons: merged))
        }
        genes = gs.sorted { a, b in
            if a.gs != b.gs { return a.gs < b.gs }
            if a.ge != b.ge { return a.ge < b.ge }
            if a.name != b.name { return a.name < b.name }
            if a.strand != b.strand { return a.strand < b.strand }
            return a.exons.lexicographicallyPrecedes(b.exons) { $0 < $1 }
        }
    }

    func spliceClass(_ dd: Int, _ da: Int) -> (Int, String, String) {
        if dd <= cfg.spliceDonorWindow && dd <= da { return (1, "splice_donor", "splice donor") }
        if da <= cfg.spliceAcceptorWindow { return (2, "splice_acceptor", "splice acceptor") }
        if da <= cfg.splicePptWindow { return (3, "polypyrimidine_tract", "polypyrimidine tract") }
        if da <= cfg.spliceBranchWindow { return (4, "branch_point", "branch point (lariat)") }
        if dd <= cfg.spliceDonorWindow { return (1, "splice_donor", "splice donor") }
        return (5, "intron", "intron")
    }

    func genicFeature(_ exons: [(Int, Int)], _ strand: String, _ p: Int) -> (Int, String, String) {
        for (s, e) in exons where s <= p && p < e { return (0, "exon", "exonic") }
        if exons.count >= 2 {
            for i in 0..<(exons.count - 1) {
                let le = exons[i].1, rs = exons[i + 1].0
                if le <= p && p < rs {
                    let dLeft = p - le + 1, dRight = rs - p
                    let (dd, da) = strand == "+" ? (dLeft, dRight) : (dRight, dLeft)
                    return spliceClass(dd, da)
                }
            }
        }
        return (5, "intron", "intron")
    }

    func promoter(_ gs: Int, _ ge: Int, _ strand: String, _ p: Int) -> (Int, String, String)? {
        let tss = strand == "+" ? gs : ge
        let off = strand == "+" ? p - tss : tss - p
        if -cfg.promoterCoreUp <= off && off <= cfg.promoterCoreDown { return (abs(off), "promoter_core", "disrupts promoter") }
        if -cfg.promoterUp <= off && off <= cfg.promoterDown { return (abs(off), "promoter_proximal", "near promoter") }
        return nil
    }

    /// `GeneModel.annotate(contig, lo, hi)` -> (region, gene, strand, text). `contig` is not
    /// consulted: the genes supplied are already the title contig's.
    public func annotate(contig: String, lo: Int, hi: Int) -> SiteAnnotation {
        let p = Py.floorDiv(lo + hi, 2)
        let reach = cfg.promoterUp
        // _candidates: genes whose start <= p + reach and whose body/promoter window reaches p,
        // visited right to left as the Python back-scan does (first of equal rank wins)
        let cands = genes.reversed().filter { $0.gs <= p + reach && $0.ge + reach >= p }
        if cands.isEmpty { return SiteAnnotation(region: "intergenic", gene: ".", strand: ".", text: "intergenic") }
        var bestGenic: (Int, String, String, String, String)? = nil
        var bestProm: (Int, String, String, String, String)? = nil
        for g in cands {
            if g.gs <= p && p < g.ge {
                let (rank, kw, label) = genicFeature(g.exons, g.strand, p)
                if bestGenic == nil || rank < bestGenic!.0 { bestGenic = (rank, kw, label, g.name, g.strand) }
            }
            if let pr = promoter(g.gs, g.ge, g.strand, p), bestProm == nil || pr.0 < bestProm!.0 {
                bestProm = (pr.0, pr.1, pr.2, g.name, g.strand)
            }
        }
        var parts: [String] = []
        var region = "intergenic", geneOut = ".", strandOut = "."
        if let bg = bestGenic {
            region = bg.1; geneOut = bg.3; strandOut = bg.4
            parts.append("\(bg.2) of \(geneOut) (\(strandOut))")
        }
        if let bp = bestProm {
            // a promoter note for the gene already reported as genic only when it is a core disruption
            let sameGene = bestGenic != nil && bp.3 == geneOut
            if !sameGene || bp.1 == "promoter_core" { parts.append("\(bp.2) of \(bp.3) (\(bp.4))") }
            if bestGenic == nil { region = bp.1; geneOut = bp.3; strandOut = bp.4 }
        }
        if parts.isEmpty { return SiteAnnotation(region: "intergenic", gene: ".", strand: ".", text: "intergenic") }
        return SiteAnnotation(region: region, gene: geneOut, strand: strandOut, text: parts.joined(separator: "; "))
    }
}

// MARK: - classify

/// `demote_flank_leak_dfams` for one locus: drops Dfam hits sitting on reference flank that leaked
/// into the soft-clip. Returns the evidence with the kept hits and the descriptions of those dropped.
public func demoteFlankLeakDfams(_ e: RuleEvidence, config: RuleConfig = .default) -> (RuleEvidence, [String]) {
    let r = InsertionRules(e, config)
    var out = e
    var dropped: [String] = []
    out.leftDfams = e.leftDfams.filter { d in
        let leak = r.dfamIsFlankLeak(d, "left")
        if leak { dropped.append("left \(d.description)") }
        return !leak
    }
    out.rightDfams = e.rightDfams.filter { d in
        let leak = r.dfamIsFlankLeak(d, "right")
        if leak { dropped.append("right \(d.description)") }
        return !leak
    }
    out.flankLeakDemoted = true
    return (out, dropped)
}

/// Classify one locus: `Insertion.conclusion()` -> `element_class` -> `locus_class` (RTE record
/// precedence), exactly as annotate_v2 writes its table row.
public func classify(_ e: RuleEvidence, config: RuleConfig = .default) -> Classification {
    var ev = e
    var demoted: [String] = []
    if !ev.flankLeakDemoted { (ev, demoted) = demoteFlankLeakDfams(ev, config: config) }
    let r = InsertionRules(ev, config)
    let core = r.conclusion()
    let ecls = elementClass(core)
    let (cls, concl, rteNote) = locusClass(conclusion: core, rte: ev.rte)
    let pc = r.partnerConflict()
    let hl = r.hasLeftPolyA(), hr = r.hasRightPolyA()
    let site = r.site()
    var notes: [String] = []
    notes.append("polyA: left \(hl ? "Y" : "N"), right \(hr ? "Y" : "N")")
    if let l = r.noSiteLine {
        notes.append("branch: _conclusion_no_site L\(l)" + (r.elementLine.map { ", _element_conclusion L\($0)" } ?? ""))
    }
    if !demoted.isEmpty { notes.append("flank-leak Dfam demoted: " + demoted.joined(separator: "; ")) }
    if let pc = pc { notes.append("partner conflict: \(pc)") }
    if !r.gtCore.isEmpty { notes.append("gt_core: \(r.gtCore)") }
    if let s = site { notes.append("site: \(s.text)") }
    if let n = rteNote { notes.append("RTE override \(ecls) -> \(cls): \(n)") }
    return Classification(cls: cls, conclusion: concl, notes: notes, rulesVersion: rulesVersion,
                          coreConclusion: core, elementClass: ecls, hasLeftPolyA: hl, hasRightPolyA: hr,
                          partnerConflict: pc, gtCore: r.gtCore, site: site,
                          noSiteBranchLine: r.noSiteLine, elementBranchLine: r.elementLine,
                          demotedDfams: demoted)
}
