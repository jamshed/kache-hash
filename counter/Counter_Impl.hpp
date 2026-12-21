
#ifndef KACHE_HASH_COUNTER_IMPL_HPP
#define KACHE_HASH_COUNTER_IMPL_HPP



#include "kache_hash/config.hpp"
#include "kache_hash/Kmer_Set_Counter.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>


namespace kache_hash
{

// The counter's operations on its table, of one ISA's build of the table,
// which compiles in a unit of its own for each ISA of the build: the counter
// itself times them, and picks the build in a dispatching one.
struct Kmer_Set_Counter::Impl
{
    static constexpr uint16_t k = 31;
    static constexpr uint16_t l = 22;
    static constexpr std::size_t max_thread_c = 128;    // As many users as the table takes.

    Timings timings;

    virtual ~Impl() = default;

    virtual void prime(const std::string& path) = 0;

    virtual std::size_t count(const std::string& path) = 0;

    virtual std::vector<std::size_t> histogram(std::size_t max) = 0;

    virtual uint64_t count_of(const char* kmer) const = 0;

    virtual std::size_t size() const = 0;
};


KACHE_HASH_ABI_BEGIN

namespace counter
{

// Returns the operations of a counter with room for `n` k-mers at load factor
// `lf`, on `thread_c` threads, on a table of this build's ISA.
std::unique_ptr<Kmer_Set_Counter::Impl> new_impl(std::size_t n, std::size_t thread_c, double lf);

// Returns whether `lf` is in `(0, 1]`, and a counter's table for `n` k-mers at
// load factor `lf` is within the most buckets supported: the same for every
// ISA.
bool fits(std::size_t n, double lf);

}

KACHE_HASH_ABI_END
}



#endif
