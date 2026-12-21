#include "Counter_Impl.hpp"
#include "kache_hash/Fastx_Reader.hpp"
#include "kache_hash/Streaming_Kmer_Hash_Table.hpp"
#include "kache_hash/utility.hpp"

#include <thread>
#include <utility>


namespace kache_hash
{
KACHE_HASH_ABI_BEGIN

namespace counter
{

namespace
{

// The counter's operations on a table of 31-mers, with minimizers of length 22,
// of this unit's ISA.
class Table_Counter final : public Kmer_Set_Counter::Impl
{
private:

    typedef Streaming_Kmer_Hash_Table<k, true, uint32_t, l> table_t;

    const std::size_t thread_c;
    table_t M;
    std::vector<table_t::Token> token;  // The workers'.

public:

    // NB: The table rounds its bucket count up to a power of 2, rather than
    // sizing it exactly as by default: the headroom takes in a set larger than
    // `n`, such as PanGenie's from its default estimate, without a resize.
    Table_Counter(const std::size_t n, const std::size_t thread_c, const double lf):
          thread_c(thread_c)
        , M(n, thread_c, lf, true)
    {
        for(std::size_t t = 0; t < thread_c; ++t)
            token.push_back(M.register_user());
    }

    // Returns whether a table for `n` k-mers at load factor `lf`, rounded up
    // as the constructor rounds it, fits.
    static bool fits(const std::size_t n, const double lf) { return table_t::fits(n, lf, true); }

    void prime(const std::string& path) override;

    std::size_t count(const std::string& path) override;

    std::vector<std::size_t> histogram(std::size_t max) override;

    uint64_t count_of(const char* kmer) const override;

    std::size_t size() const override { return M.size(); }
};


void Table_Counter::prime(const std::string& path)
{
    Fastx_Reader(path).read(thread_c, [&](const std::size_t t, const char* const* const seqs, const std::size_t* const lens, const std::size_t c)
    {
        M.upsert(seqs, lens, c, [](const uint32_t v){ return v; }, uint32_t(0), token[t]);
    });
}


std::size_t Table_Counter::count(const std::string& path)
{
    std::vector<Padded<std::size_t>> found(thread_c, std::size_t(0));  // The workers'.
    Fastx_Reader(path).read(thread_c, [&](const std::size_t t, const char* const* const seqs, const std::size_t* const lens, const std::size_t c)
    {
        found[t].unwrap() += M.update(seqs, lens, c, [](const uint32_t v){ return v + 1; });
    });

    std::size_t found_c = 0;
    for(auto& f : found)
        found_c += f.unwrap();

    return found_c;
}


std::vector<std::size_t> Table_Counter::histogram(const std::size_t max)
{
    const auto w_c = thread_c;
    std::vector<std::vector<std::size_t>> H(w_c, std::vector<std::size_t>(max + 1, 0)); // The workers'.
    std::vector<std::thread> W;
    for(std::size_t w = 0; w < w_c; ++w)
        W.emplace_back([&, w]()
        {
            auto& h = H[w];
            M.for_each([&](const Kmer<k>&, const uint32_t v){ if(v > 0 && v <= max) h[v]++; }, w_c, w);
        });

    for(auto& w : W)
        w.join();

    for(std::size_t w = 1; w < w_c; ++w)
        for(std::size_t c = 1; c <= max; ++c)
            H[0][c] += H[w][c];

    return std::move(H[0]);
}


uint64_t Table_Counter::count_of(const char* const kmer) const
{
    const auto v = M.find(kmer);
    return v ? *v : 0;
}

}


std::unique_ptr<Kmer_Set_Counter::Impl> new_impl(const std::size_t n, const std::size_t thread_c, const double lf)
{
    return std::make_unique<Table_Counter>(n, thread_c, lf);
}


bool fits(const std::size_t n, const double lf)
{
    return Table_Counter::fits(n, lf);
}

}

KACHE_HASH_ABI_END
}
