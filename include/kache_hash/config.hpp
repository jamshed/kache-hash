
#ifndef KACHE_HASH_CONFIG_HPP
#define KACHE_HASH_CONFIG_HPP



// What the headers take from the compiler, with their defaults: they build with
// C++20 alone, plus AVX2 on x86-64, e.g. with `-std=c++20 -mavx2`, and no
// definitions.


#if (defined(__x86_64__) || defined(_M_X64)) && !defined(__AVX2__)
#error "kache-hash needs AVX2: compile with -mavx2, -march=x86-64-v3, or -march=native on a CPU with AVX2."
#endif


// The bytes of a cache line, which the tables align and pad their parts to: 64
// by default, as on x86-64 CPUs. `KACHE_HASH_CACHE_LINE_SIZE` sets it, as does
// `L1_CACHE_LINE_SIZE`, which builds defined before v0.8.0.
#if !defined(KACHE_HASH_CACHE_LINE_SIZE) && defined(L1_CACHE_LINE_SIZE)
#define KACHE_HASH_CACHE_LINE_SIZE L1_CACHE_LINE_SIZE
#elif !defined(KACHE_HASH_CACHE_LINE_SIZE)
#define KACHE_HASH_CACHE_LINE_SIZE 64
#endif



// The inline namespace of the headers' code, which tells apart the builds for
// different ISAs: on x86-64, `avx512` with AVX-512, where the tables take other
// code paths, and `avx2` otherwise; and `neon` on AArch64. Units built for each
// define distinct tables, so that a program can link both, as the compiled
// libraries' dispatching builds do, and a table can't pass between them.
#if defined(__AVX512F__)
#define KACHE_HASH_ABI avx512
#define KACHE_HASH_ABI_NAME "avx512"
#elif defined(__x86_64__) || defined(_M_X64)
#define KACHE_HASH_ABI avx2
#define KACHE_HASH_ABI_NAME "avx2"
#elif defined(__aarch64__) || defined(_M_ARM64)
#define KACHE_HASH_ABI neon
#define KACHE_HASH_ABI_NAME "neon"
#else
#error "kache-hash supports x86-64 (with AVX2) and AArch64 (with NEON) only."
#endif
#define KACHE_HASH_ABI_BEGIN inline namespace KACHE_HASH_ABI {
#define KACHE_HASH_ABI_END }



#endif
