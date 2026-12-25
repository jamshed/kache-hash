// Checks the SIMD primitives of the build's code path, in `kache_hash/arch.hpp`, against scalar references, on random
// inputs and edge cases: the checksum vectors' loads, broadcasts, equality masks, and sets, the ACGT masks, and the
// lanes' multiplies and byte reversals. CTest runs it built for the target's path, and for the portable one.
// Usage: simd

#include "kache_hash/arch.hpp"

#include <cstdint>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <array>
#include <string>
#include <random>


using namespace kache_hash;

typedef std::array<uint8_t, 32> bytes_t;


// Returns the bytes of the checksums `v`.
static bytes_t bytes_of(const simd::cs_vec& v)
{
    static_assert(sizeof(simd::cs_vec) == 32);
    bytes_t b;
    std::memcpy(b.data(), &v, b.size());
    return b;
}


// Returns the reference mask of the indices `j` in `[0, 32)` for which `pred(j)` holds.
template <typename F_>
static uint32_t mask_of(const F_ pred)
{
    uint32_t m = 0;
    for(std::size_t j = 0; j < 32; ++j)
        m |= uint32_t(pred(j)) << j;

    return m;
}


int main()
{
    constexpr std::size_t trials = 100000;
    std::mt19937_64 rng(20261221);
    std::size_t checks = 0, bad = 0;
    const auto expect = [&](const bool ok, const char* const what, const std::size_t trial)
    {
        checks++;
        if(!ok && bad++ < 10)
            std::printf("simd: %s at trial %zu  <-- WRONG\n", what, trial);
    };

    // Bytes from a few edge values, or random, so that equal pairs are common.
    const uint8_t edge[] = {0x00, 0x01, 0x20, 0x7F, 0x80, 0x81, 0xFE, 0xFF};
    const auto byte = [&]()
    {
        const auto r = rng();
        return (r & 1) ? edge[(r >> 1) % sizeof(edge)] : static_cast<uint8_t>(r >> 8);
    };

    // The checksum vectors.
    for(std::size_t trial = 0; trial < trials; ++trial)
    {
        alignas(32) bytes_t x, y, e;
        for(std::size_t j = 0; j < 32; ++j)
            x[j] = byte(), y[j] = (rng() % 3 == 0 ? x[j] : byte());
        if(trial == 0)
            y = x;  // All equal.
        else if(trial == 1)
            for(std::size_t j = 0; j < 32; ++j)
                y[j] = ~x[j];   // None equal.

        const auto x_v = simd::load_cs(x.data()), y_v = simd::load_cs(y.data());
        expect(bytes_of(x_v) == x, "load_cs", trial);
        expect(simd::eq_mask(x_v, y_v) == mask_of([&](const std::size_t j){ return x[j] == y[j]; }), "eq_mask", trial);

        const uint8_t c = byte();
        bytes_t c_b;
        c_b.fill(c);
        expect(bytes_of(simd::splat_cs(c)) == c_b, "splat_cs", trial);
        expect(simd::eq_mask(x_v, simd::splat_cs(c)) == mask_of([&](const std::size_t j){ return x[j] == c; }), "eq_mask of splat_cs", trial);

        const std::size_t j = rng() % 32;
        e = x, e[j] = 0;    // The `j`'th slot empty.
        auto s = e;
        s[j] = c;
        expect(bytes_of(simd::set_cs(simd::load_cs(e.data()), j, c)) == s, "set_cs", trial);
    }

    // The ACGT masks, at every offset from an alignment.
    for(std::size_t trial = 0; trial < trials; ++trial)
    {
        char buf[64];
        for(auto& ch : buf)
            ch = static_cast<char>((rng() & 1) ? "ACGTacgt"[rng() % 8] : byte());
        if(trial < 2)
            std::memset(buf, trial == 0 ? 'A' : 'N', sizeof(buf)); // All bases, and none.

        const char* const s = buf + trial % 32;
        const auto is_base = [&](const std::size_t i)
        {
            const auto x = static_cast<uint8_t>(s[i] | 0x20);
            return x == 'a' || x == 'c' || x == 'g' || x == 't';
        };
        expect(simd::acgt_mask(s) == mask_of(is_base), "acgt_mask", trial);
    }

    // The lanes.
    const uint64_t edge64[] = {0, 1, 0xFFFF'FFFF, 0x1'0000'0000, ~uint64_t(0)};
    const auto word = [&]()
    {
        const auto r = rng();
        return (r & 3) == 0 ? edge64[(r >> 2) % std::size(edge64)] : rng();
    };
    for(std::size_t trial = 0; trial < trials; ++trial)
    {
        simd::u64x4 h;
        for(std::size_t j = 0; j < 4; ++j)
            h[j] = word();
        const uint64_t m = word();

        const auto p = simd::mul_hi32(h, m);
        const auto r = simd::reverse_bytes(h);
        for(std::size_t j = 0; j < 4; ++j)
        {
            expect(p[j] == ((h[j] & 0xFFFF'FFFF) * (m & 0xFFFF'FFFF)) >> 32, "mul_hi32", trial);
            expect(r[j] == __builtin_bswap64(h[j]), "reverse_bytes", trial);
        }
    }

    cpu_relax();    // That it builds and returns.

#if defined(KACHE_HASH_PORTABLE)
    expect(std::string(KACHE_HASH_ABI_NAME) == "portable", "the portable path's name", 0);
#endif

    std::printf("simd on %s: %zu checks, %zu wrong%s\n", KACHE_HASH_ABI_NAME, checks, bad, bad ? "  <-- WRONG" : "  ok");
    return bad > 0;
}
