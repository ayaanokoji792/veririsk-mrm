// Philox4x64-10 (Salmon et al., SC'11). A draw is a pure function of (seed, stream, path, step, d),
// so a path can be recomputed alone, on any thread, in any order.
#pragma once

#include <cstdint>

namespace veririsk {

using Block4 = std::uint64_t[4];

[[gnu::always_inline]] inline void philox4x64(const std::uint64_t counter[4], std::uint64_t k0,
                                              std::uint64_t k1, std::uint64_t out[4]) {
    __extension__ using u128 = unsigned __int128;
    std::uint64_t c0 = counter[0], c1 = counter[1], c2 = counter[2], c3 = counter[3];
    for (int r = 0; r < 10; ++r) {
        const u128 p0 = static_cast<u128>(0xD2E7470EE14C6C93ULL) * c0;
        const u128 p1 = static_cast<u128>(0xCA5A826395121157ULL) * c2;
        const auto hi0 = static_cast<std::uint64_t>(p0 >> 64), lo0 = static_cast<std::uint64_t>(p0);
        const auto hi1 = static_cast<std::uint64_t>(p1 >> 64), lo1 = static_cast<std::uint64_t>(p1);
        c0 = hi1 ^ c1 ^ k0;
        c1 = lo1;
        c2 = hi0 ^ c3 ^ k1;
        c3 = lo0;
        k0 += 0x9E3779B97F4A7C15ULL;
        k1 += 0xBB67AE8584CAA73BULL;
    }
    out[0] = c0;
    out[1] = c1;
    out[2] = c2;
    out[3] = c3;
}

/// Shifting by 12, not 11, keeps the added half representable, so u never rounds to 1.
[[gnu::always_inline]] inline double philox_uniform(std::uint64_t x) {
    return (static_cast<double>(x >> 12) + 0.5) * 0x1p-52;
}

struct StreamKey {
    std::uint64_t seed = 0, stream = 0;
    static StreamKey of(std::uint64_t seed, int stream, int replication = 0) {
        return {seed, static_cast<std::uint64_t>(stream) + 256u * static_cast<std::uint64_t>(replication)};
    }
};

/// Fills u[0..4*blocks) with dimensions 0.. of (path, step).
[[gnu::always_inline]] inline void philox_uniforms(StreamKey key, std::uint64_t path,
                                                   std::uint64_t step, int blocks, double* u) {
    for (int b = 0; b < blocks; ++b) {
        const std::uint64_t ctr[4] = {static_cast<std::uint64_t>(b), step, path, 0};
        std::uint64_t x[4];
        philox4x64(ctr, key.seed, key.stream, x);
        for (int i = 0; i < 4; ++i) u[4 * b + i] = philox_uniform(x[i]);
    }
}

}  // namespace veririsk
