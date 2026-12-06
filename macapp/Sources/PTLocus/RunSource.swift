// RunSource — what `ptreview import` and File ▸ Import accept: a pipeline results folder, or the farm's
// one-file review bundle `<U>.review.zip` (cluster/review_bundle.sh: the somatic loci's slice of the run +
// the patient's SNV tree `<U>.tree` + `review_bundle.json`). A bundle is unpacked to a temp folder that
// `ImportPipeline` reads like any run folder; its tree is used unless the caller names one; `stamp` then
// points the document's meta at the zip instead of the (deleted) temp folder.
import Foundation
import PTBase
import PTStore

public final class RunSource: @unchecked Sendable {
    /// What the user chose (folder or zip).
    public let input: URL
    /// The folder `ImportPipeline` reads (the input itself, or the unpacked bundle's unit folder).
    public let runDir: URL
    /// review_bundle.json as text (nil for a folder).
    public let manifestJSON: String?
    /// The bundle's tree (`<U>/<U>.tree`), nil for a folder or a bundle without a tree.
    public let bundledTree: URL?
    private let tmpRoot: URL?
    private let lock = NSLock()
    private var cleaned = false

    /// True when `url` names a review bundle (a regular file ending in .zip).
    public static func isBundle(_ url: URL) -> Bool {
        var isDir: ObjCBool = false
        return url.pathExtension.lowercased() == "zip"
            && FileManager.default.fileExists(atPath: url.path, isDirectory: &isDir) && !isDir.boolValue
    }

    /// Folder: used as is. Zip: unpacked (`unzip`) into a fresh temp folder; the unit folder is the one holding
    /// review_bundle.json (else a *.somatic.xlsx), at the top or one level down.
    public init(_ url: URL, unzip: String?) throws {
        input = url
        guard Self.isBundle(url) else {
            runDir = url; manifestJSON = nil; bundledTree = nil; tmpRoot = nil
            return
        }
        guard let unzip else { throw PTError("unzip not found (needed for \(url.lastPathComponent))") }
        let fm = FileManager.default
        let tmp = fm.temporaryDirectory.appendingPathComponent("peartree-bundle-\(UUID().uuidString)")
        try fm.createDirectory(at: tmp, withIntermediateDirectories: true)
        do {
            try Subprocess.run(unzip, ["-q", "-o", url.path, "-d", tmp.path])
            func holds(_ d: URL) -> Bool {
                let names = (try? fm.contentsOfDirectory(atPath: d.path)) ?? []
                return names.contains("review_bundle.json") || names.contains { $0.hasSuffix(".somatic.xlsx") }
            }
            var dir: URL? = holds(tmp) ? tmp : nil
            if dir == nil {
                for n in ((try? fm.contentsOfDirectory(atPath: tmp.path)) ?? []).sorted() where !n.hasPrefix(".") && n != "__MACOSX" {
                    let d = tmp.appendingPathComponent(n)
                    if holds(d) { dir = d; break }
                }
            }
            guard let dir else { throw PTError("\(url.lastPathComponent) holds no review bundle (no review_bundle.json / *.somatic.xlsx)") }
            runDir = dir
            let man = dir.appendingPathComponent("review_bundle.json")
            manifestJSON = try? String(contentsOf: man, encoding: .utf8)
            var tree: URL? = nil
            if let s = manifestJSON, let o = try? JSONDecoder().decode([String: JSONValue].self, from: Data(s.utf8)),
               case .string(let t)? = o["tree"], !t.isEmpty {
                tree = dir.appendingPathComponent(t)
            } else if let t = ((try? fm.contentsOfDirectory(atPath: dir.path)) ?? []).sorted().first(where: { $0.hasSuffix(".tree") }) {
                tree = dir.appendingPathComponent(t)
            }
            bundledTree = tree.flatMap { fm.fileExists(atPath: $0.path) ? $0 : nil }
            tmpRoot = tmp
        } catch {
            try? fm.removeItem(at: tmp)
            throw error
        }
    }

    public var isBundle: Bool { tmpRoot != nil }

    /// After a successful import of a bundle: `source_dir` = the zip, `tree_file` = "<zip>#<U>/<tree>" when the
    /// bundled tree was used, `review_bundle` = the manifest. No-op for a folder.
    public func stamp(document: URL, usedTree: URL?) throws {
        guard isBundle else { return }
        let s = try DocumentStore.open(at: document, readOnly: false)
        defer { s.close() }
        try s.transaction {
            try s.setMeta("source_dir", input.path)
            if let usedTree, let bt = bundledTree, usedTree.standardizedFileURL == bt.standardizedFileURL {
                try s.setMeta("tree_file", "\(input.path)#\(runDir.lastPathComponent)/\(bt.lastPathComponent)")
            }
            if let manifestJSON { try s.setMeta("review_bundle", manifestJSON) }
        }
    }

    /// Removes the unpacked temp folder (also on deinit).
    public func cleanup() {
        lock.lock(); defer { lock.unlock() }
        guard !cleaned, let tmpRoot else { return }
        cleaned = true
        try? FileManager.default.removeItem(at: tmpRoot)
    }

    deinit { cleanup() }
}
