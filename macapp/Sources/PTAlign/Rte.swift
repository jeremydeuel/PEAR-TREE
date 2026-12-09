// Port of insertion_review/rte.py: best fit of a clip / mate sequence against the RTE reference library
// (resources/rte_library). Output structs encode to the same JSON as the Python dicts.
import Foundation
import PTBase

// MARK: - Output types

public struct RteLandmark: Codable, Equatable, Sendable {
    public var name: String
    /// 0-based half-open on the consensus (consensus_landmarks.tsv is 1-based inclusive)
    public var start: Int
    public var end: Int
    public var note: String
}

public struct PolyAStatus: Codable, Equatable, Sendable {
    /// "A" or "T"
    public var base: String
    public var length: Int
    /// "start" | "end" | "whole" (whole = the polyA-result fallback, see bestFit)
    public var end: String
    public var fracSeq: Double?
    enum CodingKeys: String, CodingKey { case base, length, end, fracSeq = "frac_seq" }
}

public struct RteAlignmentStrings: Codable, Equatable, Sendable {
    public var q: String
    public var m: String
    public var r: String
}

/// `d["local"]` of a glocal display view: the local hit that drove ranking.
public struct RteLocalHit: Codable, Equatable, Sendable {
    public var identity: Double
    public var score: Int
    public var qStart: Int
    public var qEnd: Int
    public var refStart: Int
    public var refEnd: Int
    public var cigar: String
    enum CodingKeys: String, CodingKey {
        case identity, score, cigar
        case qStart = "q_start", qEnd = "q_end", refStart = "ref_start", refEnd = "ref_end"
    }
}

/// RteLibrary._hit dict (+ `_glocal_view` keys `local`/`mode`, + `fit_to` keys mismatches/gaps/qlen/
/// p_shuffle/n_shuffle; `qlen` is also set on the top level of a bestFit result).
public struct RteHit: Codable, Equatable, Sendable {
    public var library: String
    public var name: String
    public var subfamily: String?          // null only for polyA results
    public var family: String
    public var active: Bool
    public var info: [String: String]
    public var strand: Strand
    public var refStart: Int
    public var refEnd: Int
    public var refLen: Int
    public var identity: Double
    public var score: Int
    public var qStart: Int
    public var qEnd: Int
    public var qcov: Double
    public var cigar: String
    public var alignment: RteAlignmentStrings?   // null only for polyA results
    public var landmarks: [RteLandmark]
    public var local: RteLocalHit?
    public var mode: String?
    public var mismatches: Int?
    public var gaps: Int?
    public var qlen: Int?
    public var pShuffle: Double?
    public var nShuffle: Int?

    enum CodingKeys: String, CodingKey {
        case library, name, subfamily, family, active, info, strand, identity, score, qcov, cigar, alignment,
             landmarks, local, mode, mismatches, gaps, qlen
        case refStart = "ref_start", refEnd = "ref_end", refLen = "ref_len", qStart = "q_start", qEnd = "q_end"
        case pShuffle = "p_shuffle", nShuffle = "n_shuffle"
    }

    public func encode(to encoder: Encoder) throws {
        var c = encoder.container(keyedBy: CodingKeys.self)
        try c.encode(library, forKey: .library); try c.encode(name, forKey: .name)
        try c.encode(subfamily, forKey: .subfamily); try c.encode(family, forKey: .family)
        try c.encode(active, forKey: .active); try c.encode(info, forKey: .info)
        try c.encode(strand, forKey: .strand); try c.encode(refStart, forKey: .refStart)
        try c.encode(refEnd, forKey: .refEnd); try c.encode(refLen, forKey: .refLen)
        try c.encode(identity, forKey: .identity); try c.encode(score, forKey: .score)
        try c.encode(qStart, forKey: .qStart); try c.encode(qEnd, forKey: .qEnd)
        try c.encode(qcov, forKey: .qcov); try c.encode(cigar, forKey: .cigar)
        try c.encode(alignment, forKey: .alignment); try c.encode(landmarks, forKey: .landmarks)
        try c.encodeIfPresent(local, forKey: .local); try c.encodeIfPresent(mode, forKey: .mode)
        try c.encodeIfPresent(mismatches, forKey: .mismatches); try c.encodeIfPresent(gaps, forKey: .gaps)
        try c.encodeIfPresent(qlen, forKey: .qlen); try c.encodeIfPresent(pShuffle, forKey: .pShuffle)
        try c.encodeIfPresent(nShuffle, forKey: .nShuffle)
    }
}

public struct RteAlternative: Codable, Equatable, Sendable {
    public var library: String
    public var name: String
    public var subfamily: String
    public var identity: Double
    public var score: Int
    public var strand: Strand
    public var qcov: Double
    public var refStart: Int
    public var refEnd: Int
    enum CodingKeys: String, CodingKey {
        case library, name, subfamily, identity, score, strand, qcov
        case refStart = "ref_start", refEnd = "ref_end"
    }
}

/// RteLibrary.best_fit result: the best hit (glocal display view, fields readable directly via dynamic member
/// lookup: `fit.name`, `fit.identity`, ...) + the top-level keys. polyA results have confident/shortClip/
/// nTiedSubfamilies = nil (absent in the Python dict), consensus nil, alternatives [].
@dynamicMemberLookup
public struct RteBestFit: Codable, Equatable, Sendable {
    public var hit: RteHit
    public var confident: Bool?
    public var shortClip: Bool?
    public var nTiedSubfamilies: Int?
    /// best class-consensus hit (glocal view), nil if none passed
    public var consensus: RteHit?
    public var alternatives: [RteAlternative]
    public var polyA: PolyAStatus?

    public subscript<T>(dynamicMember kp: KeyPath<RteHit, T>) -> T { hit[keyPath: kp] }
    public subscript<T>(dynamicMember kp: WritableKeyPath<RteHit, T>) -> T {
        get { hit[keyPath: kp] }
        set { hit[keyPath: kp] = newValue }
    }

    enum CodingKeys: String, CodingKey {
        case confident, consensus, alternatives, polyA
        case shortClip = "short_clip", nTiedSubfamilies = "n_tied_subfamilies"
    }

    public init(hit: RteHit, confident: Bool? = nil, shortClip: Bool? = nil, nTiedSubfamilies: Int? = nil,
                consensus: RteHit? = nil, alternatives: [RteAlternative] = [], polyA: PolyAStatus? = nil) {
        self.hit = hit; self.confident = confident; self.shortClip = shortClip
        self.nTiedSubfamilies = nTiedSubfamilies; self.consensus = consensus
        self.alternatives = alternatives; self.polyA = polyA
    }
    public init(from decoder: Decoder) throws {
        hit = try RteHit(from: decoder)
        let c = try decoder.container(keyedBy: CodingKeys.self)
        confident = try c.decodeIfPresent(Bool.self, forKey: .confident)
        shortClip = try c.decodeIfPresent(Bool.self, forKey: .shortClip)
        nTiedSubfamilies = try c.decodeIfPresent(Int.self, forKey: .nTiedSubfamilies)
        consensus = try c.decodeIfPresent(RteHit.self, forKey: .consensus)
        alternatives = try c.decodeIfPresent([RteAlternative].self, forKey: .alternatives) ?? []
        polyA = try c.decodeIfPresent(PolyAStatus.self, forKey: .polyA)
    }
    public func encode(to encoder: Encoder) throws {
        try hit.encode(to: encoder)
        var c = encoder.container(keyedBy: CodingKeys.self)
        try c.encodeIfPresent(confident, forKey: .confident)
        try c.encodeIfPresent(shortClip, forKey: .shortClip)
        try c.encodeIfPresent(nTiedSubfamilies, forKey: .nTiedSubfamilies)
        try c.encode(consensus, forKey: .consensus)
        try c.encode(alternatives, forKey: .alternatives)
        try c.encode(polyA, forKey: .polyA)
    }
}

/// One library sequence (RteLibrary.entries[i] + seqs[i] + codes[i]).
public struct RteEntry: Sendable {
    public let library: String
    public let name: String
    public let subfamily: String
    public let family: String
    public let active: Bool
    public let info: [String: String]
    /// element-sense sequence (upper case) and its codes
    public let ref: EncodedRef
    public var isConsensus: Bool { library == "consensus" }
}

// MARK: - Free functions (rte.py module level)

public enum Rte {
    public static let K = 11
    public static let libraries = ["consensus", "l1_intact", "alu_y_intact", "sva_intact", "dfam_young"]

    /// rte.family_of
    public static func familyOf(_ name: String) -> String {
        let u = name.uppercased()
        if u.hasPrefix("L1") { return "L1" }       // human L1HS/L1PA*, mouse L1Md*
        if u.hasPrefix("ALU") { return "Alu" }
        if u.hasPrefix("SVA") { return "SVA" }
        if u.hasPrefix("B1_") { return "B1" }     // mouse 7SL-derived SINE (the Alu analogue)
        if u.hasPrefix("B2_") { return "B2" }     // mouse tRNA-derived SINE
        return "other"
    }

    /// rte.polya_status: longest terminal poly-A or poly-T run (tolerating 1 non-matching base per 8).
    public static func polyaStatus(_ seq: String, minLen: Int = 8) -> PolyAStatus? {
        polyaStatus(bytes: Align.upper(Array(seq.utf8)), minLen: minLen)
    }

    static func polyaStatus(bytes s: [UInt8], minLen: Int = 8) -> PolyAStatus? {
        var best: PolyAStatus? = nil
        for base in [UInt8(ascii: "A"), UInt8(ascii: "T")] {
            for fromStart in [true, false] {
                var bad = 0, lastGood = 0
                let n = s.count
                for i in 0..<n {
                    let ch = fromStart ? s[i] : s[n - 1 - i]
                    if ch == base { lastGood = i + 1 } else {
                        bad += 1
                        if bad > (i + 1) / 8 { break }
                    }
                }
                if lastGood >= minLen && (best == nil || lastGood > best!.length) {
                    best = PolyAStatus(base: base == 65 ? "A" : "T", length: lastGood,
                                       end: fromStart ? "start" : "end", fracSeq: nil)
                }
            }
        }
        if best != nil {
            let (a, t) = countAT(s)
            best!.fracSeq = pyRound(Double(max(a, t)) / Double(max(1, s.count)), 3)
        }
        return best
    }

    static func countAT(_ s: [UInt8]) -> (Int, Int) {
        var a = 0, t = 0
        for c in s { if c == 65 { a += 1 } else if c == 84 { t += 1 } }
        return (a, t)
    }

    /// rte._kmer_codes: sorted unique 11-mer codes without N and without >= 9 identical bases.
    static func kmerCodes(_ codes: [UInt8]) -> [UInt32] {
        let n = codes.count
        if n < K { return [] }
        var out: [UInt32] = []
        out.reserveCapacity(n - K + 1)
        var cnt = [Int](repeating: 0, count: 5)
        var kc: UInt32 = 0
        let mask: UInt32 = (1 << (2 * UInt32(K))) - 1
        for i in 0..<n {
            let c = codes[i]
            cnt[Int(c)] += 1
            kc = ((kc << 2) | UInt32(c == 4 ? 0 : c)) & mask
            if i >= K { cnt[Int(codes[i - K])] -= 1 }
            if i >= K - 1 {
                if cnt[4] == 0 && max(cnt[0], cnt[1], cnt[2], cnt[3]) < 9 { out.append(kc) }
            }
        }
        out.sort()
        var u: [UInt32] = []
        u.reserveCapacity(out.count)
        for x in out where u.last != x { u.append(x) }
        return u
    }
}

// MARK: - Library

/// The species a library sequence belongs to. `any`: offered whatever the run's assembly is (an
/// exogenous retrovirus / a vector provirus is not part of any host genome).
public enum RteSpecies: String, Sendable, CaseIterable {
    case human, mouse, any
    /// The species of a run's discovery assembly ("GRCh38" / "GRCm39" / ...); nil when unrecognised.
    public static func of(assembly: String) -> RteSpecies? {
        let a = assembly.lowercased()
        if a.hasPrefix("grch") || a.hasPrefix("hg") || a.hasPrefix("hs") || a.contains("sapiens") { return .human }
        if a.hasPrefix("grcm") || a.hasPrefix("mm") || a.contains("musculus") { return .mouse }
        return nil
    }
    /// Is a sequence of `self` offered for a run of `runSpecies`? (`any` always is.)
    public func offered(to runSpecies: RteSpecies) -> Bool { self == .any || self == runSpecies }
}

/// One entry of an `ltr_models*.fa` file (tools/rte_library/build_ltr_models.py and
/// build_mouse_models.py): a retrovirus / ERV model, which integrates as a provirus and therefore has
/// LTR termini instead of the poly-A + TSD hallmark of a TPRT element.
/// `family` / `species` come from `family=` / `species=` tokens in the FASTA description.
public struct LtrModel: Sendable {
    public let name: String
    public let family: String
    public let species: RteSpecies
    public let desc: String
    public let ref: EncodedRef
    public var len: Int { ref.count }
    public init(name: String, family: String, species: RteSpecies, desc: String, ref: EncodedRef) {
        self.name = name; self.family = family; self.species = species; self.desc = desc; self.ref = ref
    }
    /// `key=value` token of a FASTA description, nil when absent.
    public static func tag(_ key: String, _ desc: String) -> String? {
        for f in desc.split(whereSeparator: { $0 == " " || $0 == "\t" }) where f.hasPrefix(key + "=") {
            let v = f.dropFirst(key.count + 1)
            if !v.isEmpty { return String(v) }
        }
        return nil
    }
    /// family of a model, from the description's `family=` or (older files) its name
    public static func familyOf(_ name: String, desc: String = "") -> String {
        if let f = tag("family", desc) { return f }
        let u = name.uppercased()
        if u.hasPrefix("LTR_LENTI") { return "lentivirus" }
        if u.hasPrefix("LTR_HIV") { return "HIV1" }
        return "HERVK"
    }
}

/// rte.RteLibrary. Immutable after init; every method is safe to call concurrently.
public final class RteLibrary: @unchecked Sendable {
    public let libDir: URL
    public let nCandidates: Int
    public let entries: [RteEntry]
    /// consensus name -> landmarks (0-based half-open)
    public let landmarks: [String: [RteLandmark]]
    /// active.tsv rows by id
    public let active: [String: [String: String]]
    /// `ltr_models*.fa`: retrovirus / ERV models (HIV-1 and the lentiviral vector, HERV-K HML-2, and
    /// from ltr_models_mouse.fa the mouse IAP / ETn / MMERVK10C / MuLV). Deliberately NOT in
    /// `entries`: they take no part in the RTE (L1/Alu/SVA) classification, only in the insert
    /// reconstruction and the LTR terminus rules. Empty when no such file is present.
    public let ltrModels: [LtrModel]
    /// `mouse_consensus.fa`: the mouse TPRT consensi (L1Md* / B1_* / B2_*), kept out of `entries` for
    /// the same reason — the RTE classification is the human pipeline's. Used by the reconstruction's
    /// element choice when the run is a mouse run. Empty when the file is absent.
    public let mouseConsensus: [RteEntry]

    // k-mer index (CSR): sorted unique k-mers, offsets into ids
    private let kKeys: [UInt32]
    private let kOff: [UInt32]
    private let kIds: [UInt16]

    public init(libDir: URL, nCandidates: Int = 30) throws {
        self.libDir = libDir
        self.nCandidates = nCandidates
        func readTSV(_ name: String) throws -> [[String: String]] {
            let url = libDir.appendingPathComponent(name)
            guard FileManager.default.fileExists(atPath: url.path) else { return [] }
            let text = try String(contentsOf: url, encoding: .utf8)
            var lines = text.split(separator: "\n", omittingEmptySubsequences: false).map {
                $0.hasSuffix("\r") ? String($0.dropLast()) : String($0)
            }
            while let l = lines.last, l.isEmpty { lines.removeLast() }
            guard let head = lines.first else { return [] }
            let cols = head.split(separator: "\t", omittingEmptySubsequences: false).map(String.init)
            var rows: [[String: String]] = []
            for l in lines.dropFirst() where !l.isEmpty {
                let f = l.split(separator: "\t", omittingEmptySubsequences: false).map(String.init)
                var r: [String: String] = [:]
                for (k, c) in cols.enumerated() where k < f.count { r[c] = f[k] }
                rows.append(r)
            }
            return rows
        }
        var meta: [String: [String: [String: String]]] = [:]
        for lib in ["l1_intact", "alu_y_intact", "sva_intact"] {
            var m: [String: [String: String]] = [:]
            for r in try readTSV("\(lib).tsv") { if let id = r["id"] { m[id] = r } }
            meta[lib] = m
        }
        var act: [String: [String: String]] = [:]
        for r in try readTSV("active.tsv") { if let id = r["id"] { act[id] = r } }
        active = act
        var lms: [String: [RteLandmark]] = [:]
        for r in try readTSV("consensus_landmarks.tsv") {
            guard let c = r["consensus"], let s = Int(r["start"] ?? ""), let e = Int(r["end"] ?? "") else { continue }
            lms[c, default: []].append(RteLandmark(name: r["feature"] ?? "", start: s - 1, end: e, note: r["note"] ?? ""))
        }
        landmarks = lms

        var ents: [RteEntry] = []
        for lib in Rte.libraries {
            let url = libDir.appendingPathComponent("\(lib).fa")
            guard FileManager.default.fileExists(atPath: url.path) else { continue }
            for (name, desc, seq) in try RteLibrary.readFasta(url) {
                let m = meta[lib]?[name] ?? [:]
                let descFirst = desc.split(whereSeparator: { $0 == " " || $0 == "\t" }).first.map(String.init)
                var sub: String
                if lib == "l1_intact" {
                    sub = [m["subfamily_call"], m["subfamily"]].compactMap { $0 }.first { !$0.isEmpty } ?? descFirst ?? ""
                    if sub == "L1HS", let ta = m["ta_status"], !ta.isEmpty, ta != ".", ta != "nonTa" { sub = "L1HS (\(ta))" }
                } else if lib == "alu_y_intact" || lib == "sva_intact" {
                    if let s = m["subfamily"], !s.isEmpty { sub = s } else { sub = desc.isEmpty ? name : (descFirst ?? "") }
                } else {
                    sub = name
                }
                let a = lib == "l1_intact" ? act[name] : nil
                var info: [String: String] = [:]
                if let a {
                    for k in ["tier", "hotness", "n_daughters", "source_id"] { if let v = a[k] { info[k] = v } }
                } else if !m.isEmpty {
                    for k in ["hs1_chrom", "hs1_start", "hs1_end", "hs1_strand", "milli_div", "ta_status"] { if let v = m[k] { info[k] = v } }
                }
                let up = Align.upper(Array(seq.utf8))
                ents.append(RteEntry(library: lib, name: name, subfamily: sub,
                                     family: Rte.familyOf(lib != "consensus" ? sub : name),
                                     active: a != nil, info: info, ref: EncodedRef(bytes: up)))
            }
        }
        if ents.isEmpty { throw PTError("no RTE library FASTA in \(libDir.path)") }
        entries = ents

        var ltrs: [LtrModel] = []
        for file in ["ltr_models.fa", "ltr_models_mouse.fa"] {
            let url = libDir.appendingPathComponent(file)
            guard FileManager.default.fileExists(atPath: url.path) else { continue }
            for (name, desc, seq) in try RteLibrary.readFasta(url) {
                let sp = LtrModel.tag("species", desc).flatMap { RteSpecies(rawValue: $0) } ?? .human
                ltrs.append(LtrModel(name: name, family: LtrModel.familyOf(name, desc: desc), species: sp,
                                     desc: desc, ref: EncodedRef(bytes: Align.upper(Array(seq.utf8)))))
            }
        }
        ltrModels = ltrs

        var mouse: [RteEntry] = []
        let mouseURL = libDir.appendingPathComponent("mouse_consensus.fa")
        if FileManager.default.fileExists(atPath: mouseURL.path) {
            for (name, _, seq) in try RteLibrary.readFasta(mouseURL) {
                mouse.append(RteEntry(library: "mouse_consensus", name: name, subfamily: name,
                                      family: Rte.familyOf(name), active: false, info: [:],
                                      ref: EncodedRef(bytes: Align.upper(Array(seq.utf8)))))
            }
        }
        mouseConsensus = mouse

        // k-mer index: (kmer << 16 | id) sorted
        precondition(ents.count < 65536)
        var pairs: [UInt64] = []
        for (i, e) in ents.enumerated() {
            for k in Rte.kmerCodes(e.ref.codes) { pairs.append(UInt64(k) << 16 | UInt64(i)) }
        }
        pairs.sort()
        var keys: [UInt32] = [], offs: [UInt32] = [], ids: [UInt16] = []
        ids.reserveCapacity(pairs.count)
        for p in pairs {
            let k = UInt32(p >> 16)
            if keys.last != k { keys.append(k); offs.append(UInt32(ids.count)) }
            ids.append(UInt16(p & 0xffff))
        }
        offs.append(UInt32(ids.count))
        kKeys = keys; kOff = offs; kIds = ids
    }

    public convenience init(libDir: String, nCandidates: Int = 30) throws {
        try self.init(libDir: URL(fileURLWithPath: libDir), nCandidates: nCandidates)
    }

    /// Approximate resident bytes of the loaded library (sequences, codes, k-mer index).
    public var residentBytes: Int {
        entries.reduce(0) { $0 + $1.ref.seq.count + $1.ref.codes.count } + kKeys.count * 4 + kOff.count * 4 + kIds.count * 2
    }

    /// rte.read_fasta: (name, description, sequence)
    public static func readFasta(_ url: URL) throws -> [(String, String, String)] {
        let text = try String(contentsOf: url, encoding: .utf8)
        var out: [(String, String, String)] = []
        var name: String? = nil, desc = "", buf: [Substring] = []
        for raw in text.split(separator: "\n", omittingEmptySubsequences: false) {
            var line = raw[...]
            while let l = line.last, l.isWhitespace { line = line.dropLast() }
            if line.hasPrefix(">") {
                if let n = name { out.append((n, desc, buf.joined())) }
                let h = line.dropFirst()
                let trimmed = h.drop(while: { $0.isWhitespace })
                if let sp = trimmed.firstIndex(where: { $0.isWhitespace }) {
                    name = String(trimmed[..<sp])
                    desc = String(trimmed[sp...].drop(while: { $0.isWhitespace }))
                } else {
                    name = String(trimmed); desc = ""
                }
                buf = []
            } else if !line.isEmpty {
                buf.append(line)
            }
        }
        if let n = name { out.append((n, desc, buf.joined())) }
        return out
    }

    /// Index of the entry with this library + name (first match), as `fit_to` looks it up.
    public func index(library: String, name: String) -> Int? {
        entries.firstIndex { $0.library == library && $0.name == name }
    }

    // MARK: k-mer counts

    func kmerCounts(_ codes: [UInt8]) -> [Int32] {
        var out = [Int32](repeating: 0, count: entries.count)
        let q = Rte.kmerCodes(codes)
        if q.isEmpty { return out }
        kKeys.withUnsafeBufferPointer { keys in
            for k in q {
                var lo = 0, hi = keys.count
                while lo < hi { let mid = (lo + hi) >> 1; if keys[mid] < k { lo = mid + 1 } else { hi = mid } }
                if lo < keys.count && keys[lo] == k {
                    for t in Int(kOff[lo])..<Int(kOff[lo + 1]) { out[Int(kIds[t])] += 1 }
                }
            }
        }
        return out
    }

    // MARK: hits

    func landmarksOverlapping(_ i: Int, _ rStart: Int, _ rEnd: Int) -> [RteLandmark] {
        let e = entries[i]
        guard e.isConsensus else { return [] }
        return (landmarks[e.name] ?? []).filter { $0.start < rEnd && $0.end > rStart }
    }

    func hit(_ i: Int, _ a: Alignment, _ qlen: Int) -> RteHit {
        let e = entries[i]
        return RteHit(library: e.library, name: e.name, subfamily: e.subfamily, family: e.family, active: e.active,
                      info: e.info, strand: a.strand, refStart: a.rStart, refEnd: a.rEnd, refLen: e.ref.count,
                      identity: pyRound(a.identity, 4), score: a.score, qStart: a.qStart, qEnd: a.qEnd,
                      qcov: qlen != 0 ? pyRound(Double(a.qEnd - a.qStart) / Double(qlen), 4) : 0.0,
                      cigar: a.cigar, alignment: RteAlignmentStrings(q: a.qAln, m: a.match, r: a.rAln),
                      landmarks: landmarksOverlapping(i, a.rStart, a.rEnd))
    }

    /// _glocal_view: replace the display alignment by a glocal one of the WHOLE seq; the local hit is kept
    /// under `local`.
    func glocalView(_ d: RteHit, _ i: Int, _ seq: PreparedQuery, _ strand: Strand) -> RteHit {
        guard let g = Align.best(seq, entries[i].ref, glocal: true, strands: [strand]) else { return d }
        var d = d
        d.local = RteLocalHit(identity: d.identity, score: d.score, qStart: d.qStart, qEnd: d.qEnd,
                              refStart: d.refStart, refEnd: d.refEnd, cigar: d.cigar)
        d.identity = pyRound(g.identity, 4); d.score = g.score; d.qStart = g.qStart; d.qEnd = g.qEnd
        d.refStart = g.rStart; d.refEnd = g.rEnd; d.cigar = g.cigar; d.mode = "glocal"
        d.alignment = RteAlignmentStrings(q: g.qAln, m: g.match, r: g.rAln)
        if entries[i].isConsensus { d.landmarks = landmarksOverlapping(i, g.rStart, g.rEnd) }
        return d
    }

    /// rte.fit_to: glocal fit of `seq` to one named library entry with a composition-preserving shuffle
    /// baseline (p_shuffle = fraction of shuffles scoring >= the real fit). Same NumPy RNG stream as Python.
    public func fitTo(library: String, name: String, seq: String, strands: [Strand] = [.plus, .minus],
                      nShuffle: Int = 200) -> RteHit? {
        guard let i = index(library: library, name: name), !seq.isEmpty else { return nil }
        let up = Align.upper(Array(seq.utf8))
        let ref = entries[i].ref
        guard let g = Align.best(PreparedQuery(bytes: up), ref, glocal: true, strands: strands) else { return nil }
        let seed = UInt64(up.count) * 7919 + up.reduce(UInt64(0)) { $0 + UInt64($1) }
        var rng = NPPCG64(seed: seed)
        var beat = 0
        for _ in 0..<nShuffle {
            var sh = up
            rng.shuffle(&sh)
            if let r = Align.best(PreparedQuery(bytes: sh), ref, glocal: true, strands: strands), r.score >= g.score { beat += 1 }
        }
        var d = hit(i, g, up.count)
        d.mode = "glocal"; d.mismatches = g.mismatches; d.gaps = g.gaps; d.qlen = up.count
        d.pShuffle = pyRound(Double(beat) / Double(nShuffle), 3); d.nShuffle = nShuffle
        return d
    }

    func align(_ pq: PreparedQuery, _ i: Int, _ strands: [Strand]) -> Alignment? {
        Align.best(pq, entries[i].ref, glocal: false, strands: strands)
    }

    /// rte.best_fit (see rte.py docstring). `top` = number of alternatives; `fast` aligns only the top 4
    /// k-mer candidates and the k-mer-best consensus.
    public func bestFit(_ seqIn: String, top: Int = 5, fast: Bool = false, minScore: Int = 40,
                        minAligned: Int = 25) -> RteBestFit? {
        if seqIn.isEmpty { return nil }
        let seq = Align.upper(Array(seqIn.utf8))
        let qlen = seq.count
        let pa = Rte.polyaStatus(bytes: seq)
        var qOff = 0
        var core = seq
        if let pa {
            if pa.end == "start" { qOff = pa.length; core = Array(seq[pa.length...]) } else { core = Array(seq[..<(qlen - pa.length)]) }
        }
        let (nA, nT) = Rte.countAT(seq)
        let frac = Double(max(nA, nT)) / Double(qlen)
        if (pa != nil && core.count < minAligned) || frac >= 0.8 {
            let base = nA >= nT ? "A" : "T"
            let hit = RteHit(library: "polyA", name: "poly-\(base)", subfamily: nil, family: "polyA", active: false,
                             info: [:], strand: base == "A" ? .plus : .minus, refStart: 0, refEnd: 0, refLen: 0,
                             identity: pyRound(frac, 4), score: 0, qStart: 0, qEnd: qlen, qcov: 1.0, cigar: "",
                             alignment: nil, landmarks: [])
            let p = pa ?? PolyAStatus(base: base, length: base == "A" ? nA : nT, end: "whole", fracSeq: pyRound(frac, 3))
            return RteBestFit(hit: hit, consensus: nil, alternatives: [], polyA: p)
        }

        let pq = PreparedQuery(bytes: core)
        let cf = kmerCounts(pq.fwd), cr = kmerCounts(pq.rev)
        let nCand = fast ? 4 : nCandidates
        let both = zip(cf, cr).map { max($0, $1) }
        let cand = Array(both.indices.filter { both[$0] > 0 }
            .sorted { both[$0] != both[$1] ? both[$0] > both[$1] : $0 < $1 }.prefix(nCand))

        func strandsFor(_ i: Int) -> [Strand] {
            let f = cf[i], r = cr[i]
            if f >= 3 * max(r, 1) || (r == 0 && f > 0) { return [.plus] }
            if r >= 3 * max(f, 1) || (f == 0 && r > 0) { return [.minus] }
            return [.plus, .minus]
        }

        var results: [Int: Alignment] = [:]
        for i in cand { if let a = align(pq, i, strandsFor(i)) { results[i] = a } }
        let consIdx = entries.indices.filter { entries[$0].isConsensus }
        var cc: [Int]
        if fast {
            cc = Array(consIdx.filter { both[$0] > 0 }.sorted { both[$0] != both[$1] ? both[$0] > both[$1] : $0 < $1 }.prefix(1))
        } else {
            cc = consIdx
        }
        for i in cc where results[i] == nil {
            if let a = align(pq, i, both[i] > 0 ? strandsFor(i) : [.plus, .minus]) { results[i] = a }
        }
        if cand.isEmpty && !fast {
            for (i, e) in entries.enumerated() where e.library == "dfam_young" {
                if let a = align(pq, i, [.plus, .minus]) { results[i] = a }
            }
        }

        let short = core.count < minAligned
        func keep(_ a: Alignment) -> Bool {
            let n = a.qEnd - a.qStart
            if short { return Double(n) >= max(15.0, 0.9 * Double(core.count)) && a.identity >= 0.95 }
            if a.score < minScore || n < minAligned { return false }
            return a.identity >= 0.85 || (a.score >= 60 && Double(n) >= 0.6 * Double(core.count))
        }
        var good: [(Int, Alignment)] = []
        for (i, a0) in results where keep(a0) {
            var a = a0
            a.qStart += qOff; a.qEnd += qOff; a.qlen = qlen
            good.append((i, a))
        }
        if good.isEmpty {
            if let pa {
                let hit = RteHit(library: "polyA", name: "poly-\(pa.base)", subfamily: nil, family: "polyA", active: false,
                                 info: [:], strand: pa.base == "A" ? .plus : .minus, refStart: 0, refEnd: 0, refLen: 0,
                                 identity: 0.0, score: 0, qStart: 0, qEnd: qlen,
                                 qcov: pyRound(Double(pa.length) / Double(qlen), 4), cigar: "", alignment: nil, landmarks: [])
                return RteBestFit(hit: hit, consensus: nil, alternatives: [], polyA: pa)
            }
            return nil
        }
        // rank: score, then identity, then prefer consensus on ties, then index
        good.sort { x, y in
            if x.1.score != y.1.score { return x.1.score > y.1.score }
            if x.1.identity != y.1.identity { return x.1.identity > y.1.identity }
            let cx = entries[x.0].isConsensus, cy = entries[y.0].isConsensus
            if cx != cy { return cx }
            return x.0 < y.0
        }
        let full = PreparedQuery(bytes: seq)
        let (bi, ba) = good[0]
        var out = RteBestFit(hit: glocalView(hit(bi, ba, qlen), bi, full, ba.strand))
        out.confident = ba.identity >= 0.85 && out.hit.qcov >= 0.5 && !short
        out.shortClip = short
        out.hit.qlen = qlen
        out.nTiedSubfamilies = Set(good.filter { $0.1.score == ba.score }.map { entries[$0.0].subfamily }).count
        if let (ci, ca) = good.first(where: { entries[$0.0].isConsensus }) {
            out.consensus = glocalView(hit(ci, ca, qlen), ci, full, ca.strand)
        }
        var alts: [RteAlternative] = []
        var seen: Set<[String]> = [[entries[bi].library, entries[bi].subfamily]]
        for (i, a) in good.dropFirst() {
            let e = entries[i]
            if !seen.insert([e.library, e.subfamily]).inserted { continue }
            alts.append(RteAlternative(library: e.library, name: e.name, subfamily: e.subfamily,
                                       identity: pyRound(a.identity, 4), score: a.score, strand: a.strand,
                                       qcov: pyRound(Double(a.qEnd - a.qStart) / Double(qlen), 4),
                                       refStart: a.rStart, refEnd: a.rEnd))
            if alts.count >= top { break }
        }
        out.alternatives = alts
        out.polyA = pa
        return out
    }
}
