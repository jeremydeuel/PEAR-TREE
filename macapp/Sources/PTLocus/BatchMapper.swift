// BatchMapper — the run-wide minimap2 batch: queries are streamed to a temp FASTA while loci are built, then ONE
// minimap2 process places them all (gmap.py semantics through `GenomeMapper.classify`). Unlike
// `GenomeMapper.map` it is cancellable (the child is terminated) and never holds the sequences in memory.
import Foundation
import PTBase
import PTGenome
import PTModels

final class BatchMapper: @unchecked Sendable {
    let config: RefConfig
    let threads: Int
    let fasta: URL
    private var fh: FileHandle?
    private var buf = Data()
    private var sites: [MapSite?] = []
    private var qlens: [Int32] = []
    private let lock = NSLock()
    /// number of minimap2 processes started (for the report / tests)
    private(set) var invocations = 0

    init(config: RefConfig, threads: Int) throws {
        self.config = config
        self.threads = max(1, threads)
        fasta = FileManager.default.temporaryDirectory.appendingPathComponent("ptlocus-\(UUID().uuidString).fa")
        FileManager.default.createFile(atPath: fasta.path, contents: nil)
        fh = try FileHandle(forWritingTo: fasta)
        buf.reserveCapacity(1 << 20)
    }

    deinit { cleanup() }

    func cleanup() {
        try? fh?.close(); fh = nil
        try? FileManager.default.removeItem(at: fasta)
    }

    var count: Int { lock.lock(); defer { lock.unlock() }; return sites.count }

    /// Appends queries; returns the id of the first (ids are contiguous). Empty sequences get an id but are not
    /// written (their placement stays nil, like `gmap.map_read` returning None).
    func add(_ qs: [MapQuery]) -> Int {
        lock.lock(); defer { lock.unlock() }
        let first = sites.count
        for (k, q) in qs.enumerated() {
            sites.append(q.site)
            qlens.append(Int32(q.seq.utf8.count))
            if q.seq.isEmpty { continue }
            buf.append(contentsOf: Array(">r\(first + k)\n".utf8)); buf.append(contentsOf: Array(q.seq.utf8)); buf.append(10)
        }
        if buf.count >= 1 << 20 { fh?.write(buf); buf.removeAll(keepingCapacity: true) }
        return first
    }

    /// Runs minimap2 over everything added. `isCancelled` is polled every 0.2 s (the child is terminated).
    func run(progress: ((Int, Int) -> Void)? = nil, isCancelled: @escaping @Sendable () -> Bool) throws -> [GenomePlacement?] {
        lock.lock()
        fh?.write(buf); buf.removeAll()
        try? fh?.close(); fh = nil
        let n = sites.count
        lock.unlock()
        var out = [GenomePlacement?](repeating: nil, count: n)
        let todo = (0..<n).filter { qlens[$0] > 0 }
        if todo.isEmpty { return out }
        guard let mm = config.minimap2 else { throw PTError("minimap2 not found") }
        guard FileManager.default.fileExists(atPath: config.mmi) else { throw PTError("minimap2 index missing: \(config.mmi)") }

        let p = Process()
        p.executableURL = URL(fileURLWithPath: mm)
        // identical flags to GenomeMapper.map (mappy parity): -x sr -N 20, CIGAR, secondaries, no name hash
        p.arguments = ["-x", "sr", "-N", "20", "-c", "--secondary=yes", "--no-hash-name", "-t", String(threads),
                       config.mmi, fasta.path]
        let outPipe = Pipe(), errPipe = Pipe()
        p.standardOutput = outPipe; p.standardError = errPipe; p.standardInput = FileHandle.nullDevice
        var errData = Data()
        let errDone = DispatchSemaphore(value: 0)
        DispatchQueue.global().async {
            while true {
                let d = errPipe.fileHandleForReading.availableData
                if d.isEmpty { break }
                errData.append(d)
                if errData.count > 1 << 16 { errData = errData.suffix(1 << 15) }
            }
            errDone.signal()
        }
        try p.run()
        invocations += 1
        let stop = DispatchSemaphore(value: 0)
        let cancelled = Atomic()
        DispatchQueue.global().async {
            while stop.wait(timeout: .now() + 0.2) == .timedOut {
                if isCancelled() { cancelled.set(); p.terminate(); return }
            }
        }
        var curId = -1
        var curHits: [PafHit] = []
        var done = 0
        func flush() {
            guard curId >= 0 else { return }
            out[curId] = Gmap.classify(curHits, qlen: Int(qlens[curId]), site: sites[curId])
            curHits.removeAll(keepingCapacity: true); done += 1
            if done % 2000 == 0 { progress?(done, todo.count) }
        }
        var splitter = Subprocess.LineSplitter()
        func onLine(_ l: Substring) {
            let f = l.split(separator: "\t", omittingEmptySubsequences: false)
            guard f.count >= 12, f[0].hasPrefix("r"), let id = Int(f[0].dropFirst()), id < n,
                  let qs = Int(f[2]), let qe = Int(f[3]), let ts = Int(f[7]), let te = Int(f[8]),
                  let ml = Int(f[9]), let bl = Int(f[10]), let mq = Int(f[11]) else { return }
            if id != curId { flush(); curId = id }
            var nm = 0, primary = true
            for t in f[12...] {
                if t.hasPrefix("NM:i:") { nm = Int(t.dropFirst(5)) ?? 0 }
                else if t.hasPrefix("tp:A:") { primary = t.dropFirst(5) != "S" }
            }
            curHits.append(PafHit(ctg: String(f[5]), rSt: ts, rEn: te, qSt: qs, qEn: qe, plus: f[4] == "+",
                                  mapq: mq, nm: nm, mlen: ml, blen: bl, isPrimary: primary))
        }
        while true {
            let d = outPipe.fileHandleForReading.availableData
            if d.isEmpty { break }
            splitter.feed(d, onLine)
        }
        splitter.finish(onLine)
        p.waitUntilExit()
        stop.signal()
        errDone.wait()
        if cancelled.value { throw ImportCancelled() }
        if p.terminationStatus != 0 {
            throw PTError("minimap2 exited \(p.terminationStatus): \(String(decoding: errData.suffix(2000), as: UTF8.self))")
        }
        flush()
        for i in todo where out[i] == nil { out[i] = Gmap.classify([], qlen: Int(qlens[i]), site: sites[i]) }
        progress?(todo.count, todo.count)
        return out
    }
}

final class Atomic: @unchecked Sendable {
    private let l = NSLock()
    private var v = false
    func set() { l.lock(); v = true; l.unlock() }
    var value: Bool { l.lock(); defer { l.unlock() }; return v }
}
