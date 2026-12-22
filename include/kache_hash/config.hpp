
#ifndef KACHE_HASH_CONFIG_HPP
#define KACHE_HASH_CONFIG_HPP



// What the headers take from the compiler, with their defaults: they build with
// C++20 alone, plus AVX2 on x86-64, e.g. with `-std=c++20 -mavx2`, and no
// definitions.


// The code path of the headers, by the target: x86-64's, with AVX2, and with
// AVX-512 too where the target has it; AArch64's, with NEON; and a portable
// one, of plain C++ and GCC's vector extensions, on other CPUs. Defining
// `KACHE_HASH_PORTABLE` takes the portable path on any CPU.
#if defined(KACHE_HASH_PORTABLE)
#elif defined(__x86_64__) || defined(_M_X64)
#ifndef __AVX2__
#error "kache-hash needs AVX2: compile with -mavx2, -march=x86-64-v3, or -march=native on a CPU with AVX2, or define KACHE_HASH_PORTABLE."
#endif
#define KACHE_HASH_X86_64 1
#if defined(__AVX512F__)
#define KACHE_HASH_AVX512 1
#endif
#elif (defined(__aarch64__) || defined(_M_ARM64)) && !defined(__AARCH64EB__)
#define KACHE_HASH_AARCH64 1
#else
#define KACHE_HASH_PORTABLE 1
#endif


// The bytes of a cache line, which the tables align and pad their parts to: 64
// by default, as on x86-64 CPUs. `KACHE_HASH_CACHE_LINE_SIZE` sets it, as does
// `L1_CACHE_LINE_SIZE`, which builds defined before v0.8.0.
#if !defined(KACHE_HASH_CACHE_LINE_SIZE) && defined(L1_CACHE_LINE_SIZE)
#define KACHE_HASH_CACHE_LINE_SIZE L1_CACHE_LINE_SIZE
#elif !defined(KACHE_HASH_CACHE_LINE_SIZE)
#define KACHE_HASH_CACHE_LINE_SIZE 64
#endif


// Under ThreadSanitizer, `KACHE_HASH_NO_TSAN` exempts a function from TSan's
// checks, for reads that race by design: TSan instruments neither it nor what
// it inlines, and it isn't inlined into others.
#if defined(__SANITIZE_THREAD__)
#define KACHE_HASH_TSAN 1
#elif defined(__has_feature)
#if __has_feature(thread_sanitizer)
#define KACHE_HASH_TSAN 1
#endif
#endif
#if defined(KACHE_HASH_TSAN)
#define KACHE_HASH_NO_TSAN __attribute__((no_sanitize("thread"), noinline))
#else
#define KACHE_HASH_NO_TSAN
#endif



// The inline namespace of the headers' code, which tells apart the builds of
// the code paths: on x86-64, `avx512` with AVX-512, where the tables take other
// code paths, and `avx2` otherwise; `neon` on AArch64; and `portable`. Units
// built for each define distinct tables, so that a program can link several,
// as the compiled libraries' dispatching builds do, and a table can't pass
// between them.
#if defined(KACHE_HASH_AVX512)
#define KACHE_HASH_ABI avx512
#define KACHE_HASH_ABI_NAME "avx512"
#elif defined(KACHE_HASH_X86_64)
#define KACHE_HASH_ABI avx2
#define KACHE_HASH_ABI_NAME "avx2"
#elif defined(KACHE_HASH_AARCH64)
#define KACHE_HASH_ABI neon
#define KACHE_HASH_ABI_NAME "neon"
#else
#define KACHE_HASH_ABI portable
#define KACHE_HASH_ABI_NAME "portable"
#endif
#define KACHE_HASH_ABI_BEGIN inline namespace KACHE_HASH_ABI {
#define KACHE_HASH_ABI_END }



#endif
