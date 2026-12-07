// List rows (GET api/loci), run meta (GET api/meta) and the tree view (GET api/tree).
import Foundation
import PTBase

/// One locus list row (Dataset.list_loci). Pipeline columns are the list values of the Python
/// (`_COLS`: annotated value, else the somatic xlsx's; n_carriers/kind prefer the xlsx).
/// `reClass` / `reConclusion` / `ord` are extensions of the native app (absent in the Python JSON).
public struct LocusSummary: Codable, Equatable, Sendable, Identifiable {
    public var id: String
    public var `class`: String?
    public var conclusion: String?
    public var kind: String?
    public var gap: Int?
    public var tprtCall: String?
    public var tprtScore: Double?
    public var jointBest: String?
    public var nCarriers: Int?
    public var element: String?
    public var tier: String?
    public var tierNote: String?
    /// nil when the locus has no reviews row (list-row form: `updated`/`updated2` are nil).
    public var review: Review?
    /// nil unless a reviewer class is set.
    public var annotationOverride: AnnotationOverride?
    // native-app extensions
    public var reClass: String?
    public var reConclusion: String?
    /// somatic xlsx order (the default "order" sort).
    public var ord: Int?
    enum CodingKeys: String, CodingKey {
        case id, `class`, conclusion, kind, gap, element, tier, review, ord
        case tprtCall = "tprt_call", tprtScore = "tprt_score", jointBest = "joint_best", nCarriers = "n_carriers"
        case tierNote = "tier_note", annotationOverride = "annotation_override"
        case reClass = "re_class", reConclusion = "re_conclusion"
    }
    public init(id: String, class cls: String? = nil, conclusion: String? = nil, kind: String? = nil, gap: Int? = nil,
                tprtCall: String? = nil, tprtScore: Double? = nil, jointBest: String? = nil, nCarriers: Int? = nil,
                element: String? = nil, tier: String? = nil, tierNote: String? = nil, review: Review? = nil,
                annotationOverride: AnnotationOverride? = nil, reClass: String? = nil, reConclusion: String? = nil,
                ord: Int? = nil) {
        self.id = id; self.class = cls; self.conclusion = conclusion; self.kind = kind; self.gap = gap
        self.tprtCall = tprtCall; self.tprtScore = tprtScore; self.jointBest = jointBest; self.nCarriers = nCarriers
        self.element = element; self.tier = tier; self.tierNote = tierNote; self.review = review
        self.annotationOverride = annotationOverride; self.reClass = reClass; self.reConclusion = reConclusion
        self.ord = ord
    }

    /// Reviewer class if set, else the pipeline class.
    public var effectiveClass: String? { ReviewLogic.effectiveClass(reviewer: annotationOverride?.class, pipeline: self.class) }
    /// Final verdict ('' when unreviewed).
    public var finalVerdict: String { review?.final ?? review?.verdict ?? "" }
    /// The re-classification differs from the pipeline class.
    public var reclassified: Bool { reClass != nil && reClass != self.class }
}

public struct SomaticCounts: Codable, Equatable, Sendable {
    public var n: Int
    public var tiers: [String: Int]
    public init(n: Int, tiers: [String: Int]) { self.n = n; self.tiers = tiers }
}

/// GET api/meta.
public struct RunMeta: Codable, Equatable, Sendable {
    public var patient: String
    public var assembly: String
    public var nLoci: Int
    /// pipeline classes, most frequent first
    public var classes: [String]
    public var calls: [String]
    public var somatic: SomaticCounts?
    public var annotationClasses: [String]?
    public var key: String?
    enum CodingKeys: String, CodingKey {
        case patient, assembly, classes, calls, somatic, key
        case nLoci = "n_loci", annotationClasses = "annotation_classes"
    }
    public init(patient: String, assembly: String, nLoci: Int, classes: [String], calls: [String],
                somatic: SomaticCounts?, annotationClasses: [String]?, key: String? = nil) {
        self.patient = patient; self.assembly = assembly; self.nLoci = nLoci; self.classes = classes
        self.calls = calls; self.somatic = somatic; self.annotationClasses = annotationClasses; self.key = key
    }
}

// MARK: - tree

/// Newick node with its pre-order id (tree._index). `name` nil for unlabelled internal nodes.
public struct TreeNode: Codable, Equatable, Sendable {
    public var id: Int
    public var name: String?
    /// branch length (SNVs); 0 when missing in the Newick.
    public var len: Double
    public var children: [TreeNode]
    public init(id: Int, name: String?, len: Double, children: [TreeNode]) {
        self.id = id; self.name = name; self.len = len; self.children = children
    }
    public var isTip: Bool { children.isEmpty }
}

/// MRCA placement of a carrier set (tree.place). `node` nil when no carrier is in the tree;
/// extra/missing/cladeSize nil for a TP53 variant without tips in the tree.
public struct Placement: Codable, Equatable, Sendable {
    public var node: Int?
    public var monophyletic: Bool
    public var extra: [String]?
    public var missing: [String]?
    public var cladeSize: Int?
    enum CodingKeys: String, CodingKey { case node, monophyletic, extra, missing, cladeSize = "clade_size" }
    public init(node: Int?, monophyletic: Bool, extra: [String]?, missing: [String]?, cladeSize: Int?) {
        self.node = node; self.monophyletic = monophyletic; self.extra = extra; self.missing = missing
        self.cladeSize = cladeSize
    }
}

/// tree.tp53_clades row + its placement.
public struct TP53Clade: Codable, Equatable, Sendable {
    public var gene: String
    public var change: String
    public var mutationId: String
    public var cladeType: String
    public var coding: Bool
    public var nestedIn: String
    public var tips: [String]
    public var tipsMissing: [String]
    public var source: String
    public var node: Int?
    public var monophyletic: Bool
    public var extra: [String]?
    public var missing: [String]?
    public var cladeSize: Int?
    enum CodingKeys: String, CodingKey {
        case gene, change, coding, tips, source, node, monophyletic, extra, missing
        case mutationId = "mutation_id", cladeType = "clade_type", nestedIn = "nested_in"
        case tipsMissing = "tips_missing", cladeSize = "clade_size"
    }
    public init(gene: String, change: String, mutationId: String, cladeType: String, coding: Bool, nestedIn: String,
                tips: [String], tipsMissing: [String], source: String, placement: Placement) {
        self.gene = gene; self.change = change; self.mutationId = mutationId; self.cladeType = cladeType
        self.coding = coding; self.nestedIn = nestedIn; self.tips = tips; self.tipsMissing = tipsMissing
        self.source = source; self.node = placement.node; self.monophyletic = placement.monophyletic
        self.extra = placement.extra; self.missing = placement.missing; self.cladeSize = placement.cladeSize
    }
}

/// A reviewed insertion placed on the tree.
public struct TreeInsertion: Codable, Equatable, Sendable {
    public var id: String
    public var verdict: String
    public var note: String
    public var carriers: [String]
    public var verdict2: String
    public var note2: String
    public var final: String
    public var secondRequired: Bool
    /// "joint.tsv" | "somatic xlsx"
    public var carriersSource: String
    public var nCarriers: Int
    /// effective class
    public var `class`: String?
    public var classPipeline: String?
    public var classReviewer: String?
    public var element: String?
    public var conclusion: String?
    public var kind: String?
    public var tier: String?
    /// TP53 `change`s whose clade contains this insertion's clade.
    public var inTp53Clade: [String]
    public var node: Int?
    public var monophyletic: Bool
    public var extra: [String]
    public var missing: [String]
    public var cladeSize: Int?
    enum CodingKeys: String, CodingKey {
        case id, verdict, note, carriers, verdict2, note2, final, `class`, element, conclusion, kind, tier
        case node, monophyletic, extra, missing
        case secondRequired = "second_required", carriersSource = "carriers_source", nCarriers = "n_carriers"
        case classPipeline = "class_pipeline", classReviewer = "class_reviewer", inTp53Clade = "in_tp53_clade"
        case cladeSize = "clade_size"
    }
    public init(id: String, verdict: String, note: String, carriers: [String], verdict2: String, note2: String,
                final: String, secondRequired: Bool, carriersSource: String, class cls: String?,
                classPipeline: String?, classReviewer: String?, element: String?, conclusion: String?, kind: String?,
                tier: String?, inTp53Clade: [String], placement: Placement) {
        self.id = id; self.verdict = verdict; self.note = note; self.carriers = carriers; self.verdict2 = verdict2
        self.note2 = note2; self.final = final; self.secondRequired = secondRequired
        self.carriersSource = carriersSource; self.nCarriers = carriers.count; self.class = cls
        self.classPipeline = classPipeline; self.classReviewer = classReviewer; self.element = element
        self.conclusion = conclusion; self.kind = kind; self.tier = tier; self.inTp53Clade = inTp53Clade
        self.node = placement.node; self.monophyletic = placement.monophyletic; self.extra = placement.extra ?? []
        self.missing = placement.missing ?? []; self.cladeSize = placement.cladeSize
    }
}

/// GET api/tree. Without a tree: only patient + tree(nil) + error.
public struct TreeView: Codable, Equatable, Sendable {
    public var patient: String
    public var treeFile: String?
    public var nTips: Int?
    public var tree: TreeNode?
    public var tp53: [TP53Clade]?
    public var insertions: [TreeInsertion]?
    public var verdicts: [String]?
    public var error: String?
    enum CodingKeys: String, CodingKey {
        case patient, tree, tp53, insertions, verdicts, error
        case treeFile = "tree_file", nTips = "n_tips"
    }
    public init(patient: String, treeFile: String?, nTips: Int?, tree: TreeNode?, tp53: [TP53Clade]?,
                insertions: [TreeInsertion]?, verdicts: [String]?, error: String? = nil) {
        self.patient = patient; self.treeFile = treeFile; self.nTips = nTips; self.tree = tree; self.tp53 = tp53
        self.insertions = insertions; self.verdicts = verdicts; self.error = error
    }
}

/// Plain input row for the tree builder (PTTree), produced by PTStore (`DocumentStore.treeInputs()`).
/// Mirrors what tree.build reads per reviewed locus: the review, the pipeline list columns, the
/// joint.tsv carriers and the somatic xlsx row.
public struct TreeInsertionInput: Equatable, Sendable {
    public var id: String
    public var verdict: String
    public var note: String
    public var verdict2: String
    public var note2: String
    /// reviews.updated — tree.build lists reviews oldest first
    public var updated: String?
    /// reviewer class ('' = none)
    public var annClass: String
    /// annotated.csv class / element / conclusion (nil when the locus is not annotated)
    public var annotationClass: String?
    public var annotationElement: String?
    public var annotationConclusion: String?
    /// joint.tsv carriers (empty when no joint row)
    public var jointCarriers: [String]
    /// somatic xlsx row (all columns) or nil
    public var somatic: [String: JSONValue]?
    /// kind parsed from the locus id (TSD / BLUNT / DELETION / ONE_SIDED)
    public var parsedKind: String
    public init(id: String, verdict: String, note: String, verdict2: String, note2: String, updated: String?,
                annClass: String, annotationClass: String?, annotationElement: String?, annotationConclusion: String?,
                jointCarriers: [String], somatic: [String: JSONValue]?, parsedKind: String) {
        self.id = id; self.verdict = verdict; self.note = note; self.verdict2 = verdict2; self.note2 = note2
        self.updated = updated; self.annClass = annClass; self.annotationClass = annotationClass
        self.annotationElement = annotationElement; self.annotationConclusion = annotationConclusion
        self.jointCarriers = jointCarriers; self.somatic = somatic; self.parsedKind = parsedKind
    }
}
