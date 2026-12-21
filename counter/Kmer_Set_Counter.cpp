#include "kache_hash/Kmer_Set_Counter.hpp"
#include "Counter_Impl.hpp"
#include "kache_hash/utility.hpp"

#include <atomic>
#include <cstdint>
#include <stdexcept>
#include <string>

#ifdef KACHE_HASH_DISPATCH
#include "kache_hash/dispatch.hpp"

// The counter's operations on the tables' AVX-512 builds, which a dispatching
// build, whose units such as this one target the baseline ISA, picks on CPUs
// with AVX-512.
// NB: Here `avx512` is a namespace of its own, as `avx2` is this unit's inline
// one; its members' names are the same either way.
namespace kache_hash::avx512::counter
{
std::unique_ptr<kache_hash::Kmer_Set_Counter::Impl> new_impl(std::size_t n, std::size_t thread_c, double lf);
}
#endif


namespace kache_hash
{

bool Kmer_Set_Counter::supports(const uint16_t k)
{
    return k == Impl::k;
}


const char* Kmer_Set_Counter::isa()
{
#ifdef KACHE_HASH_DISPATCH
    return dispatch::use_avx512() ? "avx512" : "avx2";
#else
    return KACHE_HASH_ABI_NAME;
#endif
}


Kmer_Set_Counter::Kmer_Set_Counter(const uint16_t k, const std::size_t n, const std::size_t thread_c, const double lf)
{
    if(!supports(k))
        throw std::invalid_argument("k-mers of length " + std::to_string(k) + " are not supported, only of " + std::to_string(Impl::k));
    if(thread_c < 1 || thread_c > Impl::max_thread_c)
        throw std::invalid_argument("the thread count must be in [1, " + std::to_string(Impl::max_thread_c) + "]");
    if(!(lf > 0 && lf <= 1))
        throw std::invalid_argument("the load factor must be in (0, 1]");
    if(!counter::fits(n, lf))
        throw std::invalid_argument("a table for " + std::to_string(n) + " k-mers at this load factor exceeds the most buckets supported");

    const auto t_0 = now();
#ifdef KACHE_HASH_DISPATCH
    impl = dispatch::use_avx512() ? avx512::counter::new_impl(n, thread_c, lf) : counter::new_impl(n, thread_c, lf);
#else
    impl = counter::new_impl(n, thread_c, lf);
#endif
    impl->timings.alloc = duration(now() - t_0);
}


Kmer_Set_Counter::~Kmer_Set_Counter() = default;


void Kmer_Set_Counter::prime(const std::string& path)
{
    const auto t_0 = now();
    impl->prime(path);
    impl->timings.prime += duration(now() - t_0);
}


std::size_t Kmer_Set_Counter::count(const std::string& path)
{
    const auto t_0 = now();
    const auto found_c = impl->count(path);
    impl->timings.count += duration(now() - t_0);
    return found_c;
}


std::vector<std::size_t> Kmer_Set_Counter::histogram(const std::size_t max)
{
    if(max == SIZE_MAX)
        throw std::invalid_argument("the histogram's largest count must be less than SIZE_MAX");

    const auto t_0 = now();
    auto h = impl->histogram(max);
    // NB: Atomic, as `histogram`s may overlap.
    std::atomic_ref<double>(impl->timings.histogram).fetch_add(duration(now() - t_0), std::memory_order_relaxed);
    return h;
}


uint64_t Kmer_Set_Counter::count_of(const char* const kmer) const
{
    return impl->count_of(kmer);
}


std::size_t Kmer_Set_Counter::size() const
{
    return impl->size();
}


const Kmer_Set_Counter::Timings& Kmer_Set_Counter::timings() const
{
    return impl->timings;
}


}
