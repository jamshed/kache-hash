
#ifndef KACHE_HASH_DISPATCH_HPP
#define KACHE_HASH_DISPATCH_HPP



// The choice of the compiled libraries' dispatching builds, which hold the
// tables' AVX2 and AVX-512 builds, of the one to make their tables with. Their
// units built for the baseline ISA include it; it is not installed.

#include "config.hpp"

// NB: Only x86-64's builds dispatch; elsewhere, `dispatch` builds once. Nor can they take the portable path: both of
// their builds would take it, into one inline namespace.
#if !defined(KACHE_HASH_X86_64)
#error "kache-hash's dispatching builds pick between x86-64's AVX2 and AVX-512 builds, and this unit takes the portable path or targets another CPU."
#endif

#include <cpuid.h>
#include <cstdlib>
#include <cstring>


namespace kache_hash
{

namespace dispatch
{

// Returns whether the CPU runs the AVX-512 builds of the tables, i.e. has
// AVX-512's F, BW, CD, DQ, and VL, as the x86-64-v4 level does, and the OS
// saves their registers. It asks CPUID and XGETBV itself, as the compilers'
// `__builtin_cpu_supports` needs their runtime libraries, which not every link
// takes, such as Rust's.
static inline bool cpu_has_avx512()
{
    unsigned a, b, c, d;

    // The OS saves the registers' extended states: CPUID's leaf 1, ECX's OSXSAVE.
    constexpr unsigned osxsave = 1u << 27;
    if(!__get_cpuid(1, &a, &b, &c, &d) || !(c & osxsave))
        return false;

    // It saves those of SSE, AVX, and AVX-512's opmasks, upper halves of ZMM0–15,
    // and ZMM16–31, by XCR0. macOS saves AVX-512's from their first use, and
    // reports them unsaved till then.
#ifdef __APPLE__
    constexpr unsigned states = 0x06;
#else
    constexpr unsigned states = 0xe6;
#endif
    unsigned xcr0, xcr0_hi;
    __asm__("xgetbv" : "=a"(xcr0), "=d"(xcr0_hi) : "c"(0));
    if((xcr0 & states) != states)
        return false;

    // The CPU has the instructions: CPUID's leaf 7, EBX's AVX512F, DQ, CD, BW,
    // and VL.
    constexpr unsigned avx512 = (1u << 16) | (1u << 17) | (1u << 28) | (1u << 30) | (1u << 31);
    return __get_cpuid_count(7, 0, &a, &b, &c, &d) && (b & avx512) == avx512;
}


// Returns whether a dispatching build makes its tables with their AVX-512
// builds: on CPUs with AVX-512, unless the environment variable
// `KACHE_HASH_ISA` is `avx2`. A unit chooses once, at its first call.
static inline bool use_avx512()
{
    static const bool avx512 = []()
    {
        const char* const isa = std::getenv("KACHE_HASH_ISA");
        return cpu_has_avx512() && (isa == nullptr || std::strcmp(isa, "avx2") != 0);
    }();

    return avx512;
}

}

}



#endif
