// Bit-exact port of the NumPy pieces rte.fit_to uses for its shuffle baseline:
//   np.random.default_rng(seed)  = SeedSequence(seed) -> PCG64 (XSL-RR 128/64)
//   Generator.permutation(1-d)   = Fisher-Yates from the end with random_interval (masked rejection,
//                                  buffered 32-bit draws).
// Verified against NumPy 2.5 in the PTAlign tests.

/// Minimal 128-bit unsigned arithmetic (wrapping), avoids UInt128's macOS 15 availability.
struct U128: Equatable {
    var hi: UInt64
    var lo: UInt64

    static func &+ (a: U128, b: U128) -> U128 {
        let (lo, c) = a.lo.addingReportingOverflow(b.lo)
        return U128(hi: a.hi &+ b.hi &+ (c ? 1 : 0), lo: lo)
    }
    static func &* (a: U128, b: U128) -> U128 {
        let (h, l) = a.lo.multipliedFullWidth(by: b.lo)
        return U128(hi: h &+ a.hi &* b.lo &+ a.lo &* b.hi, lo: l)
    }
}

/// numpy.random.SeedSequence (pool size 4, no spawn key).
struct NPSeedSequence {
    static let INIT_A: UInt32 = 0x43b0d7e5, MULT_A: UInt32 = 0x931e8875
    static let INIT_B: UInt32 = 0x8b51f9dd, MULT_B: UInt32 = 0x58f38ded
    static let MIX_MULT_L: UInt32 = 0xca01f9dd, MIX_MULT_R: UInt32 = 0x4973f715

    var pool = [UInt32](repeating: 0, count: 4)

    init(entropy: UInt64) {
        // _coerce_to_uint32_array(int): little-endian 32-bit words, [0] for 0
        var words: [UInt32] = []
        var v = entropy
        repeat { words.append(UInt32(truncatingIfNeeded: v)); v >>= 32 } while v > 0
        var hc = NPSeedSequence.INIT_A
        func hashmix(_ value: UInt32) -> UInt32 {
            var x = value ^ hc
            hc = hc &* NPSeedSequence.MULT_A
            x = x &* hc
            x ^= x >> 16
            return x
        }
        func mix(_ x: UInt32, _ y: UInt32) -> UInt32 {
            var r = NPSeedSequence.MIX_MULT_L &* x &- NPSeedSequence.MIX_MULT_R &* y
            r ^= r >> 16
            return r
        }
        for i in 0..<4 { pool[i] = hashmix(i < words.count ? words[i] : 0) }
        for s in 0..<4 { for d in 0..<4 where s != d { pool[d] = mix(pool[d], hashmix(pool[s])) } }
        if words.count > 4 {
            for s in 4..<words.count { for d in 0..<4 { pool[d] = mix(pool[d], hashmix(words[s])) } }
        }
    }

    func generateState64(_ n: Int) -> [UInt64] {
        var hc = NPSeedSequence.INIT_B
        var w = [UInt32](repeating: 0, count: 2 * n)
        for i in 0..<(2 * n) {
            var x = pool[i % 4] ^ hc
            hc = hc &* NPSeedSequence.MULT_B
            x = x &* hc
            x ^= x >> 16
            w[i] = x
        }
        return (0..<n).map { UInt64(w[2 * $0]) | (UInt64(w[2 * $0 + 1]) << 32) }
    }
}

/// numpy PCG64 bit generator, seeded like np.random.default_rng(int).
struct NPPCG64 {
    static let mult = U128(hi: 0x2360ED051FC65DA4, lo: 0x4385DF649FCCF645)
    var state: U128
    var inc: U128
    var hasUInt32 = false
    var uinteger: UInt32 = 0

    init(seed: UInt64) {
        let v = NPSeedSequence(entropy: seed).generateState64(4)
        let s = U128(hi: v[0], lo: v[1]), i = U128(hi: v[2], lo: v[3])
        inc = U128(hi: (i.hi << 1) | (i.lo >> 63), lo: (i.lo << 1) | 1)
        state = U128(hi: 0, lo: 0)
        step()
        state = state &+ s
        step()
    }

    mutating func step() { state = state &* NPPCG64.mult &+ inc }

    mutating func next64() -> UInt64 {
        step()
        let v = state.hi ^ state.lo
        let rot = state.hi >> 58
        return (v >> rot) | (v << ((64 &- rot) & 63))
    }

    mutating func next32() -> UInt32 {
        if hasUInt32 { hasUInt32 = false; return uinteger }
        let n = next64()
        hasUInt32 = true
        uinteger = UInt32(truncatingIfNeeded: n >> 32)
        return UInt32(truncatingIfNeeded: n)
    }

    /// random_interval(max): uniform in [0, max] by masked rejection.
    mutating func interval(_ max: UInt64) -> UInt64 {
        if max == 0 { return 0 }
        var mask = max
        mask |= mask >> 1; mask |= mask >> 2; mask |= mask >> 4
        mask |= mask >> 8; mask |= mask >> 16; mask |= mask >> 32
        if max <= 0xffff_ffff {
            while true { let v = UInt64(next32()) & mask; if v <= max { return v } }
        } else {
            while true { let v = next64() & mask; if v <= max { return v } }
        }
    }

    /// Generator.shuffle / permutation of a 1-d array, in place.
    mutating func shuffle<T>(_ a: inout [T]) {
        var i = a.count - 1
        while i >= 1 {
            let j = Int(interval(UInt64(i)))
            a.swapAt(i, j)
            i -= 1
        }
    }
}
