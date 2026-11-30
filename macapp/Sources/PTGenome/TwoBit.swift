// PTGenome — memory-mapped .2bit reader (port of py2bit usage in genome.py).
import Foundation
import PTBase

public final class TwoBit: @unchecked Sendable {
    public let path: String
    /// Contig names in file (index) order.
    public let contigs: [String]
    private let data: Data               // alwaysMapped: pages are faulted in on demand, never read wholesale
    private let swap: Bool
    private let wide: Bool               // version 1 = 64-bit offsets/sizes
    private var offsets: [String: Int] = [:]
    private struct Info { let size: Int; let dna: Int; let nStart: [Int]; let nEnd: [Int] }
    private var infos: [String: Info] = [:]
    private let lock = NSLock()

    public init(path: String) throws {
        self.path = path
        let d = try Data(contentsOf: URL(fileURLWithPath: path), options: .alwaysMapped)
        data = d
        guard d.count >= 16 else { throw PTError("not a 2bit file: \(path)") }
        func u32(_ o: Int, _ sw: Bool) -> UInt32 {
            let v = d.withUnsafeBytes { $0.loadUnaligned(fromByteOffset: o, as: UInt32.self) }
            return sw ? v.byteSwapped : v
        }
        let sigLE = u32(0, false)
        if sigLE == 0x1A412743 { swap = false } else if sigLE == 0x4327411A { swap = true }
        else { throw PTError("bad 2bit signature in \(path)") }
        let version = u32(4, swap)
        guard version == 0 || version == 1 else { throw PTError("unsupported 2bit version \(version)") }
        wide = version == 1
        let count = Int(u32(8, swap))
        var names: [String] = []; names.reserveCapacity(count)
        var p = 16
        let offW = wide ? 8 : 4
        for _ in 0..<count {
            guard p < d.count else { throw PTError("truncated 2bit index") }
            let n = Int(d[d.startIndex + p]); p += 1
            guard p + n + offW <= d.count else { throw PTError("truncated 2bit index") }
            let name = String(decoding: d[(d.startIndex + p)..<(d.startIndex + p + n)], as: UTF8.self); p += n
            offsets[name] = Int(wide ? Int64(bitPattern: d.withUnsafeBytes { $0.loadUnaligned(fromByteOffset: p, as: UInt64.self) }.bigOrLittle(swap))
                                : Int64(u32(p, swap)))
            p += offW
            names.append(name)
        }
        contigs = names
    }

    private func word(_ o: Int) -> Int {
        if wide {
            let v = data.withUnsafeBytes { $0.loadUnaligned(fromByteOffset: o, as: UInt64.self) }
            return Int(truncatingIfNeeded: swap ? v.byteSwapped : v)
        }
        let v = data.withUnsafeBytes { $0.loadUnaligned(fromByteOffset: o, as: UInt32.self) }
        return Int(swap ? v.byteSwapped : v)
    }
    private var w: Int { wide ? 8 : 4 }

    private func info(_ contig: String) -> Info? {
        lock.lock(); defer { lock.unlock() }
        if let i = infos[contig] { return i }
        guard let off = offsets[contig] else { return nil }
        var p = off
        let size = word(p); p += w
        let nCount = word(p); p += w
        var ns = [Int](), ne = [Int]()
        ns.reserveCapacity(nCount); ne.reserveCapacity(nCount)
        for i in 0..<nCount { ns.append(word(p + i * w)) }
        p += nCount * w
        for i in 0..<nCount { ne.append(ns[i] + word(p + i * w)) }
        p += nCount * w
        let mCount = word(p); p += w
        p += 2 * mCount * w        // mask blocks: skipped (sequences are returned upper-case)
        p += w                     // reserved
        let i = Info(size: size, dna: p, nStart: ns, nEnd: ne)
        infos[contig] = i
        return i
    }

    public func hasContig(_ c: String) -> Bool { offsets[c] != nil }

    public func contigLength(_ contig: String) -> Int? { info(contig)?.size }

    /// All contig lengths (parses each contig's header once; cheap).
    public func chroms() -> [(name: String, length: Int)] { contigs.compactMap { c in info(c).map { (c, $0.size) } } }

    private static let letters: [UInt8] = Array("TCAG".utf8)

    /// Upper-case bases of [start, end) clipped to the contig; "" when empty or the contig is unknown.
    public func fetch(_ contig: String, _ start: Int, _ end: Int) -> String {
        guard let inf = info(contig) else { return "" }
        let s = max(0, start), e = min(inf.size, end)
        if e <= s { return "" }
        var out = [UInt8](repeating: 0, count: e - s)
        data.withUnsafeBytes { raw in
            let base = raw.baseAddress!.assumingMemoryBound(to: UInt8.self) + inf.dna
            var i = 0, pos = s
            while pos < e {
                let b = base[pos >> 2]
                let sh = 6 - 2 * (pos & 3)
                out[i] = TwoBit.letters[Int((b >> UInt8(sh)) & 3)]
                i += 1; pos += 1
            }
        }
        // N blocks (sorted by start): overlay
        var lo = 0, hi = inf.nStart.count
        while lo < hi { let m = (lo + hi) / 2; if inf.nEnd[m] <= s { lo = m + 1 } else { hi = m } }
        var k = lo
        while k < inf.nStart.count && inf.nStart[k] < e {
            let a = max(inf.nStart[k], s), b = min(inf.nEnd[k], e)
            if b > a { for j in (a - s)..<(b - s) { out[j] = 78 } }
            k += 1
        }
        return String(decoding: out, as: UTF8.self)
    }

    /// Mapped file size in bytes (for diagnostics).
    public var fileSize: Int { data.count }
}

private extension UInt64 {
    func bigOrLittle(_ swap: Bool) -> UInt64 { swap ? byteSwapped : self }
}
