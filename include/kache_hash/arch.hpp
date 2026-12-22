
#ifndef KACHE_HASH_ARCH_HPP
#define KACHE_HASH_ARCH_HPP



#include "config.hpp"

#include <cstdint>
#include <cstddef>
#include <cstring>
#include <bit>

// The SIMD intrinsics of the code path: AVX2's on x86-64, and NEON's (Advanced
// SIMD), which every AArch64 core has, on AArch64. The portable path takes none.
#if defined(KACHE_HASH_X86_64)
#include <immintrin.h>
#elif defined(KACHE_HASH_AARCH64)
#include <arm_neon.h>
#endif


namespace kache_hash
{
KACHE_HASH_ABI_BEGIN

// Hints the core that the thread is spinning on a wait, e.g. for a lock.
inline void cpu_relax()
{
#if defined(__x86_64__)
    __builtin_ia32_pause();
#elif defined(__aarch64__)
    // NB: `yield` is a no-op on most AArch64 cores; `isb` delays the spinner for a few cycles, somewhat as `pause`.
    __asm__ __volatile__("isb");
#endif
}


// The SIMD primitives of the tables and the k-mer describers, in a form per code
// path. All the forms give the same results.
namespace simd
{

// A 64-bit value per lane, in 4 lanes, as `Kmer_Lanes` describes k-mers.
typedef uint64_t u64x4 __attribute__((vector_size(32)));

#if !defined(KACHE_HASH_X86_64) && !defined(KACHE_HASH_AARCH64)
// A byte per lane, in 32 lanes.
typedef uint8_t u8x32 __attribute__((vector_size(32)));
#endif

// The checksums of a bucket's 32 slots, a byte each.
#if defined(KACHE_HASH_X86_64)
typedef __m256i cs_vec;
#elif defined(KACHE_HASH_AARCH64)
struct cs_vec { uint8x16_t lo{}, hi{}; };   // Of the slots `[0, 16)` and `[16, 32)`.
#else
// NB: Bytes, as the portable path passes no vectors between functions, unless lanes are forced on: units of all ISAs
// share its inline functions, and a vector's ABI can vary with the ISA, e.g. on x86-64 with AVX and without, as GCC's
// -Wpsabi notes.
struct cs_vec { uint8_t b[32]{}; };
#endif


#if defined(KACHE_HASH_AARCH64)
// Returns the mask of the bytes of `lo` and `hi`, each all ones or all zeros,
// that are ones: bit `j` for the `j`'th of their 32 bytes.
inline uint32_t to_mask(const uint8x16_t lo, const uint8x16_t hi)
{
    // NB: NEON has no move-mask. Each byte of ones keeps the bit of its index modulo 8; pairwise sums of neighbors,
    // thrice, then gather each 8 bytes' bits into a byte: the 4 bytes of the mask, in order.
    static constexpr uint8_t bit_[16] = {1, 2, 4, 8, 16, 32, 64, 128, 1, 2, 4, 8, 16, 32, 64, 128};
    const auto bit = vld1q_u8(bit_);
    auto s = vpaddq_u8(vandq_u8(lo, bit), vandq_u8(hi, bit));
    s = vpaddq_u8(s, s);
    s = vpaddq_u8(s, s);
    return vgetq_lane_u32(vreinterpretq_u32_u8(s), 0);
}
#elif !defined(KACHE_HASH_X86_64)
// Returns the mask of the bytes of `v`, each all ones or all zeros, that are
// ones: bit `j` for the `j`'th byte.
inline uint32_t to_mask(const u8x32& v)
{
    uint64_t w[4];  // The bytes, 8 per word.
    std::memcpy(w, &v, sizeof(w));
    uint32_t m = 0;
    for(std::size_t i = 0; i < 4; ++i)
    {
        if constexpr(std::endian::native == std::endian::big)
            w[i] = __builtin_bswap64(w[i]);

        // NB: The multiply gathers the bytes' top bits into its top byte, as its partial products never overlap.
        m |= static_cast<uint32_t>(((w[i] & 0x8080'8080'8080'8080) * 0x0002'0408'1020'4081) >> 56) << (8 * i);
    }

    return m;
}
#endif


// Returns the checksums at `cs`, which is aligned to 32 bytes.
// NB: Always inlined, so into `peek_cs` too under TSan.
__attribute__((always_inline)) inline cs_vec load_cs(const uint8_t* const cs)
{
#if defined(KACHE_HASH_X86_64)
    return _mm256_load_si256(reinterpret_cast<const __m256i*>(cs));
#elif defined(KACHE_HASH_AARCH64)
    return {vld1q_u8(cs), vld1q_u8(cs + 16)};
#else
    cs_vec v;
    std::memcpy(v.b, cs, sizeof(v.b));
    return v;
#endif
}


// Returns the checksums at `cs`, as `load_cs`, but without their bucket's lock:
// as other threads may write them meanwhile, the result may be stale, so it may
// only steer prefetches, or find a bucket full, as inserts never empty a slot.
// NB: These reads race by design, so TSan doesn't check them, as it never checks AVX2's 32-byte loads anyway.
KACHE_HASH_NO_TSAN inline cs_vec peek_cs(const uint8_t* const cs)
{
    return load_cs(cs);
}


// Returns the checksum `c` broadcast to all slots.
inline cs_vec splat_cs(const uint8_t c)
{
#if defined(KACHE_HASH_X86_64)
    return _mm256_set1_epi8(static_cast<char>(c));
#elif defined(KACHE_HASH_AARCH64)
    const auto v = vdupq_n_u8(c);
    return {v, v};
#else
    cs_vec v;
    std::memset(v.b, c, sizeof(v.b));
    return v;
#endif
}


// Returns the mask of the slots whose checksums are equal in `x` and `y`: bit
// `j` for the `j`'th slot.
inline uint32_t eq_mask(const cs_vec x, const cs_vec y)
{
#if defined(KACHE_HASH_X86_64)
    return static_cast<uint32_t>(_mm256_movemask_epi8(_mm256_cmpeq_epi8(x, y)));
#elif defined(KACHE_HASH_AARCH64)
    return to_mask(vceqq_u8(x.lo, y.lo), vceqq_u8(x.hi, y.hi));
#else
    u8x32 x_v, y_v;
    std::memcpy(&x_v, x.b, sizeof(x_v)), std::memcpy(&y_v, y.b, sizeof(y_v));
    return to_mask(reinterpret_cast<u8x32>(x_v == y_v));
#endif
}


// Returns the checksums `v` with the `j`'th one, which is empty, set to `c`;
// `j < 32`.
inline cs_vec set_cs(const cs_vec v, const std::size_t j, const uint8_t c)
{
#if defined(KACHE_HASH_X86_64)
    const auto iota = _mm256_setr_epi8(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31);
    return _mm256_or_si256(v, _mm256_and_si256(_mm256_cmpeq_epi8(iota, _mm256_set1_epi8(static_cast<char>(j))), _mm256_set1_epi8(static_cast<char>(c))));
#elif defined(KACHE_HASH_AARCH64)
    static constexpr uint8_t iota_[32] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31};
    const auto at = vdupq_n_u8(static_cast<uint8_t>(j)), c_v = vdupq_n_u8(c);
    return {vorrq_u8(v.lo, vandq_u8(vceqq_u8(vld1q_u8(iota_), at), c_v)), vorrq_u8(v.hi, vandq_u8(vceqq_u8(vld1q_u8(iota_ + 16), at), c_v))};
#else
    auto r = v;
    r.b[j] |= c;
    return r;
#endif
}


// Returns the mask of the characters `s[0..32)` that are ACGT, in either case:
// bit `i` for `s[i]`.
inline uint32_t acgt_mask(const char* const s)
{
    // A character is ACGT iff its lower-case form is one of acgt.
#if defined(KACHE_HASH_X86_64)
    const auto lower = _mm256_set1_epi8(0x20);
    const auto a = _mm256_set1_epi8('a'), c = _mm256_set1_epi8('c'), g = _mm256_set1_epi8('g'), t = _mm256_set1_epi8('t');
    const auto x = _mm256_or_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(s)), lower);
    const auto is_base = _mm256_or_si256(_mm256_or_si256(_mm256_cmpeq_epi8(x, a), _mm256_cmpeq_epi8(x, c)), _mm256_or_si256(_mm256_cmpeq_epi8(x, g), _mm256_cmpeq_epi8(x, t)));
    return static_cast<uint32_t>(_mm256_movemask_epi8(is_base));
#elif defined(KACHE_HASH_AARCH64)
    const auto lower = vdupq_n_u8(0x20);
    const auto a = vdupq_n_u8('a'), c = vdupq_n_u8('c'), g = vdupq_n_u8('g'), t = vdupq_n_u8('t');
    const auto is_base = [&](const uint8x16_t x)
    {
        return vorrq_u8(vorrq_u8(vceqq_u8(x, a), vceqq_u8(x, c)), vorrq_u8(vceqq_u8(x, g), vceqq_u8(x, t)));
    };

    const auto p = reinterpret_cast<const uint8_t*>(s);
    return to_mask(is_base(vorrq_u8(vld1q_u8(p), lower)), is_base(vorrq_u8(vld1q_u8(p + 16), lower)));
#else
    u8x32 x;
    std::memcpy(&x, s, sizeof(x));
    x |= 0x20;
    return to_mask(reinterpret_cast<u8x32>((x == 'a') | (x == 'c') | (x == 'g') | (x == 't')));
#endif
}


// NB: Wherever these lanes' primitives are defined, GCC's -Wpsabi notes that their 32-byte vectors pass by an ABI that
// varies with the ISA, e.g. on x86-64 with AVX and without. On the portable path, only lanes forced on pass them.
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wpsabi"
#endif

// Returns the high halves of the products of the low halves of `h`'s lanes and
// of `m`, lane-wise.
inline u64x4 mul_hi32(const u64x4 h, const uint64_t m)
{
#if defined(KACHE_HASH_X86_64)
    // NB: A single 32-bit multiply per lane: denser vector multiplies drop Cascade Lake cores to a lower AVX2 clock.
    const auto p = _mm256_mul_epu32(reinterpret_cast<__m256i>(h), _mm256_set1_epi64x(static_cast<long long>(m)));
    return reinterpret_cast<u64x4>(_mm256_srli_epi64(p, 32));
#elif defined(KACHE_HASH_AARCH64)
    uint64x2_t h_h[2];  // The lanes, two per 128-bit vector.
    std::memcpy(h_h, &h, sizeof(h));
    const auto m_v = vdup_n_u32(static_cast<uint32_t>(m));
    for(auto& x : h_h)
        x = vshrq_n_u64(vmull_u32(vmovn_u64(x), m_v), 32);  // The widening products of the low halves.

    u64x4 p;
    std::memcpy(&p, h_h, sizeof(p));
    return p;
#else
    const auto lo = u64x4{} + 0xFFFF'FFFFull;
    return ((h & lo) * ((u64x4{} + m) & lo)) >> 32;
#endif
}


// Returns the lanes `x` with their bytes reversed.
inline u64x4 reverse_bytes(u64x4 x)
{
#if defined(KACHE_HASH_X86_64)
    const auto byte_rev = _mm256_setr_epi8(7, 6, 5, 4, 3, 2, 1, 0, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0, 15, 14, 13, 12, 11, 10, 9, 8);
    return reinterpret_cast<u64x4>(_mm256_shuffle_epi8(reinterpret_cast<__m256i>(x), byte_rev));
#elif defined(KACHE_HASH_AARCH64)
    uint8x16_t x_h[2];  // The lanes, two per 128-bit vector.
    std::memcpy(x_h, &x, sizeof(x));
    x_h[0] = vrev64q_u8(x_h[0]), x_h[1] = vrev64q_u8(x_h[1]);
    std::memcpy(&x, x_h, sizeof(x));
    return x;
#else
    for(std::size_t j = 0; j < 4; ++j)
        x[j] = __builtin_bswap64(x[j]);

    return x;
#endif
}

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic pop
#endif

}

KACHE_HASH_ABI_END
}



#endif
