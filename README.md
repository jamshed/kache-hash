# *k*ache-hash

[![CI](https://github.com/jamshed/kache-hash/actions/workflows/ci.yml/badge.svg)](https://github.com/jamshed/kache-hash/actions/workflows/ci.yml)
[![Docs](https://img.shields.io/badge/docs-jamshed.github.io%2Fkache--hash-blue.svg)](https://jamshed.github.io/kache-hash/)
[![crates.io](https://img.shields.io/crates/v/kache-hash.svg)](https://crates.io/crates/kache-hash)
[![Bioconda](https://img.shields.io/conda/vn/bioconda/kache-hash.svg)](https://anaconda.org/bioconda/kache-hash)
[![License: BSD-3-Clause](https://img.shields.io/badge/license-BSD--3--Clause-blue.svg)](LICENSE)
[![bioRxiv](https://img.shields.io/badge/bioRxiv-10.64898%2F2026.02.13.705625-b31b1b.svg)](https://doi.org/10.64898/2026.02.13.705625)
[![Zenodo](https://img.shields.io/badge/Zenodo-10.5281%2Fzenodo.24757448-blue.svg)](https://doi.org/10.5281/zenodo.24757448)

*k*-mers (substrings of length *k* from DNA sequences) are fundamental building blocks in computational genomics.
*k*ache-hash is a dynamic, concurrent, and cache-efficient hash table for streaming *k*-mer operations, where sequences of consecutive *k*-mers are processed in order.
Its throughput scales with the number of user threads.
It provides sets of *k*-mers and maps from *k*-mers to values: in C++, as a header-only library; and in C and Rust, through a compiled library.

<p align="center">
  <img src="docs/images/build-throughput.png" width="48%" alt="Bar charts of the build throughput, and of the memory per k-mer, of kache-hash, Boost, libcuckoo, IcebergHT, Jellyfish, and SSHash on five indexes.">
  <img src="docs/images/query-throughput.png" width="48%" alt="Bar charts of the positive, negative, and mixed query throughput of kache-hash, Boost, libcuckoo, IcebergHT, Jellyfish, and SSHash on five indexes.">
</p>

Builds (left) and queries (right) of presized *k*-mer sets at 56 threads on five indexes, from Figs. 2 and 3 of [the paper](https://doi.org/10.64898/2026.02.13.705625): *k*ache-hash builds 3.5–5.8× faster than the fastest baseline on each index, at 13.0–13.3 bytes per distinct *k*-mer; it answers positive queries 2.2–5.4×, negative ones 1.5–1.8×, and mixed ones 2.1–3.8× faster.

## Why *k*ache-hash?

- **Fast builds.** At 56 threads, *k*ache-hash builds *k*-mer sets 3.5–7.0× faster than the fastest baseline on each of five indexes, from a human genome to a metagenome, presized or with resizing.
- **Fast queries.** It answers queries 1.5–5.4× faster, with all, almost none, or some of their *k*-mers present in the table.
  It outruns even SSHash's static index by 2.2–8.0×.
- **Cache-efficient.** Consecutive *k*-mers share buckets. Thus on the human genome, its builds and positive and mixed queries fetch 0.84–1.02 cache lines per *k*-mer, against 1.5–5.1 for the other dynamic, concurrent tables, at 77–85% of the memory's bandwidth for random access.
- **Scalable.** From 1 to 56 threads, its presized builds speed up 34–37×, and its queries 29–43×.
  On a single thread, it still leads by 1.8–4.9×.
- **Compact.** Presized, its sets take 13.0–13.3 bytes per distinct *k*-mer, less than Boost's, libcuckoo's, and IcebergHT's.
- **Proven in tools.** In [PanGenie](https://github.com/jamshed/pangenie), it speeds up genotyping 1.96× end to end; in [K2Rmini](https://github.com/jamshed/K2Rmini), it speeds up read filtering 10.7–19.4× over the release (with the release's skewed hash fixed), and makes the filter exact.

## How it works

*k*ache-hash takes whole sequences, and goes through their *k*-mers in order.
It places each *k*-mer by its minimizer, the ℓ-mer of the least hash, and consecutive *k*-mers often share their minimizer: a run (super-*k*-mer) of them shares its buckets, which enter the cache and get locked once for the whole run.
A bucket holds 32 *k*-mers behind a 64-byte header, which contains a one-byte checksum per *k*-mer and a 255-bit spill filter.
A *k*-mer goes to its primary bucket, or if that is full, to the emptier of two secondary buckets, and then to a small overflow table.
The spill filter marks the minimizers whose *k*-mers left their primary bucket, so that most lookups of absent *k*-mers end at primary buckets.
The table grows by doubling in place, and inserts lock only the buckets they probe, while lookups take no locks.
[The paper](https://doi.org/10.64898/2026.02.13.705625) has the details.

## Requirements

- A C++20 compiler: GCC 11 or later, or Clang 12 or later
- An x86-64 CPU with AVX2, an AArch64 CPU, or another one, on a portable code path
- CMake 3.14 or later, for the libraries
- Rust 1.85 or later, for the Rust crates, which take no CMake

## Installation

### CMake

CMake builds the libraries of the C interface and of the counter, installing them with the headers, a CMake package, and pkg-config files:

```bash
cmake -S . -B build
cmake --build build -j
cmake --install build --prefix <prefix>
```

A project then finds them with `find_package(kache_hash REQUIRED COMPONENTS capi counter)`, and links `kache_hash::kache_hash`, the header-only table, `kache_hash::kache_capi`, or `kache_hash::kache_counter`.
`FetchContent` takes an installed *k*ache-hash before its sources:

```cmake
include(FetchContent)
FetchContent_Declare(kache_hash GIT_REPOSITORY https://github.com/jamshed/kache-hash.git GIT_TAG v0.8.2 FIND_PACKAGE_ARGS)
FetchContent_MakeAvailable(kache_hash)
target_link_libraries(app PRIVATE kache_hash::kache_hash)
```

`kache_hash::kache_hash` carries the include path and C++20, while the optimization and ISA flags stay the project's own; or pkg-config gives the flags of `kache_hash`, the headers, and of `kache_capi`.
The libraries are static, or shared with `-DBUILD_SHARED_LIBS=ON`; the two types can install into one prefix, side by side, where `find_package` takes the shared ones, or the static ones with `-DKACHE_HASH_SHARED_LIBS=OFF`.
They compile for the building CPU, or for any CPU of the x86-64 level that `KACHE_HASH_ARCH` sets, for binaries that run elsewhere: `x86-64-v3` (AVX2) or `x86-64-v4` (AVX-512); `dispatch`, the default under conda-build, compiles their tables for both on x86-64, running AVX-512's on CPUs with it, and for the toolchain's baseline elsewhere, such as AArch64's, with NEON; `none` leaves the ISA to the toolchain's flags.
[The installation guide](docs/install.md) lists the build's options.

### Conda

```bash
conda install -c conda-forge -c bioconda kache-hash
```

Bioconda's package has the headers, the static and shared libraries, whose tables, on x86-64, use AVX-512 on CPUs with it and AVX2 on others, the CMake package, and the pkg-config files.

### Cargo

```bash
cargo add kache-hash
```

The crate `kache-hash` builds the C interface's library through the crate `kache-hash-sys`, with the `cc` crate rather than CMake: by default on x86-64 with tables for both AVX2 and AVX-512, of which it runs AVX-512's on CPUs with it, and on AArch64 with NEON's; or for the building CPU with `RUSTFLAGS="-C target-cpu=native"`.
[The Rust guide](docs/rust.md) describes the details.

### The headers alone

The table is header-only: copy `include/kache_hash` into a directory on your project's include path, and include `<kache_hash/kache_hash.hpp>`.
The headers need only C++20 and, on x86-64, AVX2, e.g. `-std=c++20 -mavx2`, and no definitions.
They assume 64-byte cache lines, which `KACHE_HASH_CACHE_LINE_SIZE` changes.

## Quick start

The tables take whole sequences: an operation goes through all the *k*-mers of a sequence, or of a batch of sequences such as reads.
Characters other than `ACGT` split the sequences.
A table keeps each *k*-mer in its canonical form, so that lookups find a *k*-mer in either orientation.

```cpp
#include <kache_hash/kache_hash.hpp>

// A concurrent map from 31-mers to their counts, sized for 100M 31-mers. It grows beyond, as needed.
kache_hash::Kmer_Map<31, uint32_t> counts(100'000'000);

// In each inserting thread: register a token for its own, then process the k-mers of batches of sequences.
const auto token = counts.register_user();
counts.upsert(seqs, lens, n, [](const uint32_t c){ return c + 1; }, 1, token);

// Once the inserts are over, queries from any number of threads.
const auto present = counts.count(read, read_len);  // Count k-mer positions of `read` present in the map.
const std::optional<uint32_t> c = counts.find(kmer);    // Look up one k-mer: the 31 characters at `kmer`.
```

[The C++ guide](docs/cpp.md) covers the sets, the other operations, orientations, and sizing.
[The counter's guide](docs/counter.md) covers the library that counts the *k*-mers of reads within a set fixed beforehand, as [PanGenie](https://github.com/jamshed/pangenie) does.
[The C guide](docs/c.md) and [the Rust guide](docs/rust.md) cover the same tables from C and Rust, and [docs.rs](https://docs.rs/kache-hash) the crates' API.
[The examples](examples) count *k*-mers, filter reads by their *k*-mers in a reference, and tell the *k*-mers of reads in a reference's strands, in each language.

## Tuning

- ***k* and ℓ.** The tables take *k* ≤ 32, and the C interface and the crates *k* = 31. A *k*-mer's bucket is its ℓ-minimizer's, with 16 ≤ ℓ < *k* and ℓ = 22 by default: a larger ℓ may speed up most builds, up to ℓ = 24–26, but usually slows the negative queries past ℓ = 20.
- **Sizing.** A table sized for its distinct *k*-mers, or for an estimate of them, spares its resizes. It doubles as more distinct *k*-mers get added.
- **Load factor.** A table's capacity grows as its load (size over capacity) crosses its load factor (0.8 by default); higher loads save memory, trading off some speed.
- **Powers of 2.** Rounding the bucket count up to a power of 2 lowers the load, which can speed up the operations, at *up to* twice the memory usage incurred for the exact count, the default.
- **Huge pages.** The table maps its buckets onto 2 MB pages and advises transparent huge pages for them, which spare TLB misses: Linux's `/sys/kernel/mm/transparent_hugepage/enabled` must be `always` or `madvise`.
- **NUMA.** On a machine of several NUMA nodes, interleave the table's memory over them, e.g. with `numactl --interleave=all`. A node without free memory, such as one full of page cache, can skew the interleaving.
- **Allocator.** The table maps its buckets itself, so the allocator matters little to it; the paper's benchmarks link jemalloc into every table, for the baselines.

[The tuning guide](docs/tuning.md) has the details.

## Supported platforms

- x86-64 CPUs with AVX2, i.e. Intel's from Haswell and AMD's from Excavator and Zen. A build for AVX-512, i.e. for `x86-64-v4`, or `native` on a CPU with it, uses it too, and runs only on CPUs with it; a dispatching build uses it on the CPUs with it, and runs on the others too.
- AArch64 CPUs, with NEON, which every one has; Apple silicon runs natively.
- Other CPUs, on a portable code path, of plain C++ and GCC's vector extensions.
- Linux, with GCC 11 or later or Clang 12 or later; and macOS, on Intel and Apple silicon, with Apple Clang.

## Documentation

- [The documentation site](https://jamshed.github.io/kache-hash/): installation, guides to the C++, C, and Rust interfaces and to tuning, and the API reference, generated from the headers. Its pages are in [`docs/`](docs).
- [docs.rs](https://docs.rs/kache-hash) documents the Rust crates.
- [`examples/`](examples), [`CHANGELOG.md`](CHANGELOG.md), and [`CONTRIBUTING.md`](CONTRIBUTING.md).

## Benchmarks

The `benchmark` directory has a driver per table: *k*ache-hash, and as baselines, Boost's concurrent and flat tables, libcuckoo, iceberg (on Linux), Jellyfish, CBL, and SSHash.
CMake builds them with `-DKACHE_HASH_BUILD_BENCHMARKS=ON`, fetching the baselines.
[The benchmarks' guide](docs/benchmarks.md) describes the drivers and their harness, and the paper's experiments, which evaluate v0.7.0.

## Citation

If you use *k*ache-hash, please cite the paper:

> J. Khan, R. Patro, and P. Pandey. *k*ache-hash: A Dynamic, Concurrent, and Cache-Efficient Hash Table for Streaming *k*-mer Operations. bioRxiv, 2026. [doi:10.64898/2026.02.13.705625](https://doi.org/10.64898/2026.02.13.705625)

```bibtex
@article{khan2026kachehash,
  title   = {{\textit{k}ache-hash}: A Dynamic, Concurrent, and Cache-Efficient Hash Table for Streaming \textit{k}-mer Operations},
  author  = {Khan, Jamshed and Patro, Rob and Pandey, Prashant},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {10.64898/2026.02.13.705625}
}
```

The software itself is archived on Zenodo: [doi:10.5281/zenodo.24757448](https://doi.org/10.5281/zenodo.24757448) stands for all its releases and resolves to the latest, and each release has a DOI of its own.

## License

*k*ache-hash is distributed under the [BSD 3-Clause License](LICENSE); [NOTICE](NOTICE) lists the third-party components and their licenses.
