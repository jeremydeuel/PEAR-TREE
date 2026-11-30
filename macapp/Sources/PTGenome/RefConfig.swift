// PTGenome — reference paths and tool locations (import time only). See macapp/SPEC.md "References and tools".
import Foundation
import PTBase

public enum Assembly: String, Codable, Sendable {
    case grch38 = "GRCh38"
    case grch37 = "GRCh37"
    case hs1 = "hs1"
}

public struct RefConfig: Codable, Equatable, Sendable {
    public static let refsDir = "/Users/jeremy/Documents/insertion_review_refs"

    public var hs1TwoBit: String
    public var chainGRCh38: String
    public var chainGRCh37: String
    public var rmskBed: String
    public var transcriptsBed: String
    public var mmi: String
    /// Discovery-genome 2bit files (optional; hg38.2bit is not present locally).
    public var hg19TwoBit: String
    public var hg38TwoBit: String?
    public var rteLibrary: String
    public var treeDirs: [String]
    public var tp53Index: String
    /// Optional explicit tool paths; nil = `Subprocess.locate`.
    public var samtoolsPath: String?
    public var tabixPath: String?
    public var minimap2Path: String?
    public var unzipPath: String?

    public init(hs1TwoBit: String = refsDir + "/hs1.2bit",
                chainGRCh38: String = refsDir + "/hg38ToHs1.over.chain.gz",
                chainGRCh37: String = NSHomeDirectory() + "/.pyliftover/hg19ToHs1.over.chain.gz",
                rmskBed: String = refsDir + "/prepared/hs1.rmsk.bed.gz",
                transcriptsBed: String = refsDir + "/prepared/hs1.transcripts.bed.gz",
                mmi: String = refsDir + "/prepared/hs1.sr.mmi",
                hg19TwoBit: String = refsDir + "/hg19.2bit",
                hg38TwoBit: String? = nil,
                rteLibrary: String = "/Users/jeremy/Documents/PEAR_TREE-macapp/resources/rte_library",
                treeDirs: [String] = ["/Users/jeremy/Documents/PEAR_TREE-macapp/patients",
                                      "/Users/jeremy/Documents/PEAR_TREE/patients"],
                tp53Index: String = NSHomeDirectory() + "/Documents/TP53_HSPC_trees/index.tsv",
                samtoolsPath: String? = nil, tabixPath: String? = nil,
                minimap2Path: String? = nil, unzipPath: String? = nil) {
        self.hs1TwoBit = hs1TwoBit; self.chainGRCh38 = chainGRCh38; self.chainGRCh37 = chainGRCh37
        self.rmskBed = rmskBed; self.transcriptsBed = transcriptsBed; self.mmi = mmi
        self.hg19TwoBit = hg19TwoBit; self.hg38TwoBit = hg38TwoBit; self.rteLibrary = rteLibrary
        self.treeDirs = treeDirs; self.tp53Index = tp53Index
        self.samtoolsPath = samtoolsPath; self.tabixPath = tabixPath
        self.minimap2Path = minimap2Path; self.unzipPath = unzipPath
    }

    public static let `default` = RefConfig()

    // Lenient decoding: absent keys fall back to the defaults (settings files survive new fields).
    public init(from decoder: Decoder) throws {
        let c = try decoder.container(keyedBy: CodingKeys.self)
        let d = RefConfig()
        self.init(hs1TwoBit: try c.decodeIfPresent(String.self, forKey: .hs1TwoBit) ?? d.hs1TwoBit,
                  chainGRCh38: try c.decodeIfPresent(String.self, forKey: .chainGRCh38) ?? d.chainGRCh38,
                  chainGRCh37: try c.decodeIfPresent(String.self, forKey: .chainGRCh37) ?? d.chainGRCh37,
                  rmskBed: try c.decodeIfPresent(String.self, forKey: .rmskBed) ?? d.rmskBed,
                  transcriptsBed: try c.decodeIfPresent(String.self, forKey: .transcriptsBed) ?? d.transcriptsBed,
                  mmi: try c.decodeIfPresent(String.self, forKey: .mmi) ?? d.mmi,
                  hg19TwoBit: try c.decodeIfPresent(String.self, forKey: .hg19TwoBit) ?? d.hg19TwoBit,
                  hg38TwoBit: try c.decodeIfPresent(String.self, forKey: .hg38TwoBit),
                  rteLibrary: try c.decodeIfPresent(String.self, forKey: .rteLibrary) ?? d.rteLibrary,
                  treeDirs: try c.decodeIfPresent([String].self, forKey: .treeDirs) ?? d.treeDirs,
                  tp53Index: try c.decodeIfPresent(String.self, forKey: .tp53Index) ?? d.tp53Index,
                  samtoolsPath: try c.decodeIfPresent(String.self, forKey: .samtoolsPath),
                  tabixPath: try c.decodeIfPresent(String.self, forKey: .tabixPath),
                  minimap2Path: try c.decodeIfPresent(String.self, forKey: .minimap2Path),
                  unzipPath: try c.decodeIfPresent(String.self, forKey: .unzipPath))
    }

    // MARK: resolved tools
    public var samtools: String? { Subprocess.locate("samtools", override: samtoolsPath) }
    public var tabix: String? { Subprocess.locate("tabix", override: tabixPath) }
    public var minimap2: String? { Subprocess.locate("minimap2", override: minimap2Path) }
    public var unzip: String? { Subprocess.locate("unzip", override: unzipPath) }

    public func chainPath(_ a: Assembly) -> String? {
        switch a { case .grch38: return chainGRCh38; case .grch37: return chainGRCh37; case .hs1: return nil }
    }

    /// 2bit of the discovery genome (GRCh37 -> hg19.2bit; GRCh38 -> hg38TwoBit if configured).
    public func discoveryTwoBit(_ a: Assembly) -> String? {
        switch a { case .grch37: return hg19TwoBit; case .grch38: return hg38TwoBit; case .hs1: return hs1TwoBit }
    }

    /// Human-readable list of what is missing (empty = everything required is present).
    /// Required: hs1 2bit, both chains, rmsk/transcripts bed + tbi, tabix. Optional items (minimap2 + .mmi,
    /// hg19/hg38 2bit, samtools, unzip, RTE library) are reported with an "(optional)" tag.
    public func validate() -> [String] {
        let fm = FileManager.default
        var out: [String] = []
        func need(_ label: String, _ path: String, optional: Bool = false) {
            if !fm.fileExists(atPath: path) { out.append("\(label): \(path)" + (optional ? " (optional)" : "")) }
        }
        need("hs1 2bit", hs1TwoBit)
        need("GRCh38->hs1 chain", chainGRCh38)
        need("GRCh37->hs1 chain", chainGRCh37)
        need("rmsk bed", rmskBed); need("rmsk tbi", rmskBed + ".tbi")
        need("transcripts bed", transcriptsBed); need("transcripts tbi", transcriptsBed + ".tbi")
        need("minimap2 index", mmi, optional: true)
        need("hg19 2bit", hg19TwoBit, optional: true)
        if let h = hg38TwoBit { need("hg38 2bit", h, optional: true) }
        need("RTE library", rteLibrary, optional: true)
        if tabix == nil { out.append("tool tabix not found") }
        if minimap2 == nil { out.append("tool minimap2 not found (optional)") }
        if samtools == nil { out.append("tool samtools not found (optional)") }
        if unzip == nil { out.append("tool unzip not found (optional)") }
        return out
    }

    /// Only the entries `validate()` lists that are not tagged optional.
    public func validateRequired() -> [String] { validate().filter { !$0.hasSuffix("(optional)") } }
}
