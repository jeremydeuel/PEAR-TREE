// PTLocus public surface that the app and the CLI code against (contract set by the lead; the PTLocus
// worker implements the bodies and may ADD API, but keeps these signatures).
import Foundation
import PTBase
import PTModels
import PTGenome
import PTStore

public struct ImportOptions: Sendable {
    public var refs: RefConfig
    /// Folder with consensus.fa etc. (in the .app: Contents/Resources/rte_library).
    public var rteLibrary: URL
    /// Worker threads for the per-locus stage (alignment); minimap2 gets the same count.
    public var threads: Int
    /// false = skip the minimap2 batch (no genome-wide placement; `genome_map.state` = "missing").
    public var genomeMap: Bool
    /// Old Flask-app verdicts (<run>/.review/<P>.reviews.sqlite) are copied into the new document.
    public var importLegacyReviews: Bool
    /// Explicit tree file (nil = automatic discovery, see `DocumentTree.findTree`).
    public var treeFile: URL?

    public init(refs: RefConfig = .default, rteLibrary: URL, threads: Int = max(2, ProcessInfo.processInfo.activeProcessorCount - 2),
                genomeMap: Bool = true, importLegacyReviews: Bool = true, treeFile: URL? = nil) {
        self.refs = refs; self.rteLibrary = rteLibrary; self.threads = threads
        self.genomeMap = genomeMap; self.importLegacyReviews = importLegacyReviews; self.treeFile = treeFile
    }
}

public struct ImportProgress: Sendable {
    /// Stable phase key: scan | bam | lift | annotate | map | loci | reconstruct | classify | finish
    public var phase: String
    public var done: Int
    public var total: Int
    public var message: String
    public init(phase: String, done: Int, total: Int, message: String) {
        self.phase = phase; self.done = done; self.total = total; self.message = message
    }
}

public struct ImportCancelled: Error { public init() {} }

public struct ReclassSummary: Sendable, Codable {
    public var total = 0
    public var changed = 0          // re_class != pipeline class
    public var rulesVersion = ""
    public init() {}
}
