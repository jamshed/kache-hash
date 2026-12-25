# Changelog

Notable changes to *k*ache-hash, by release.

## 0.9.0 (2026-12-25)

### Added

- AArch64, with NEON, on Linux and on macOS, where Apple silicon now runs natively. Thanks to rbartelme ([#5](https://github.com/jamshed/kache-hash/pull/5)), whose pull request ported the table to NEON.
- A portable code path, of plain C++ and GCC's vector extensions, which CPUs other than x86-64 and AArch64 take, and which `KACHE_HASH_PORTABLE` takes on any CPU.
- `kache_isa()`, `Kmer_Set_Counter::isa()`, and the Rust crate's `isa()` return `"neon"` on AArch64, and `"portable"` on the portable code path.
- Continuous integration on AArch64, on Linux, under TSan too, and on Apple silicon; and on the portable path, on x86-64. A Stress workflow repeats the concurrent tables' resizing cases natively on AArch64.
- `KH_NATIVE=1` for `test/check.sh`, which builds and runs the tests natively on Apple silicon, rather than under Rosetta.

### Changed

- CMake and the Rust crates build off x86-64. On AArch64, `KACHE_HASH_ARCH`'s `native` targets the building CPU, with `-mcpu=native`, and `dispatch` the toolchain's baseline; on other CPUs, the libraries take the toolchain's flags.

## 0.8.2 (2026-12-21)

### Added

- Continuous integration under TSan: the quick tests, with Clang 18.

### Fixed

- The counter aborted on load factors outside (0, 1], and on sizes beyond its table's most buckets: it now throws `std::invalid_argument` on them, as on its other arguments.
- The counter's `histogram(SIZE_MAX)` wrote out of bounds: it now throws `std::invalid_argument`.
- Overlapping histograms added to the counter's timings unsynchronized, a data race in C++: they now add atomically.
- The FASTX reader rejected blank lines before a file's first record, and between and after FASTQ records: it now skips them.
- The examples, in C++, C, and Rust, misread FASTQ files with blank lines before, between, or after their records: they now skip blank lines outside records, as the counter's reader does.

## 0.8.1 (2026-12-18)

### Added

- Installs of the static and the shared libraries into one prefix, side by side, from which `find_package` takes the shared ones.
- `KACHE_HASH_SHARED_LIBS`, which picks the libraries' type: the one that `find_package` takes, and the one that a build from source makes, over `BUILD_SHARED_LIBS`.

### Changed

- Inserts keep their state in registers, for faster builds: GCC kept it in memory, in the closures of their lambdas.

### Fixed

- Registering more than a table's 128 users overran its per-user state: `register_user` now aborts.
- Inserts with a default-constructed token took the first user's place in the table's lock and counts: they now abort.
- Tables with no resize workers lost keys as they grew: they now take one.
- Load factors outside (0, 1] hung, crashed, or overfilled tables: the constructor now aborts on them, and `fits` rejects them.
- Tiny load factors passed `fits` and `kache_new`'s checks, and then hung them: both now reject them.
- Tables too large to support mapped and touched their overflow tables' memory before they aborted.
- The tests took a thread per logical core by default, beyond a table's 128 users on larger hosts.
- The C++ guide and API reference let queries run alongside inserts while the table didn't grow: queries must not overlap inserts, as in the C interface and the Rust crates.
- On CPUs that order memory weakly, such as AArch64's, concurrent inserts lost keys: buckets' unlocks didn't release their holders' writes, and the table's lock let inserts run during resizes. Both now order memory as they must. Thanks to Yoshihiro Shibuya ([#4](https://github.com/jamshed/kache-hash/pull/4)) and rbartelme ([#5](https://github.com/jamshed/kache-hash/pull/5)), who reported them with fixes.
- Inserts and resizes marked buckets' spill filters, and inserts stored the overflow tables' keys, as others read them: a data race in C++. Those accesses are now atomic.
- Tables whose memory couldn't be allocated crashed as they were constructed: the constructors now throw `std::bad_alloc`, and `kache_new` returns `KACHE_ENOMEM`.
- Inserts that failed to grow their tables, or whose functions threw, left the tables locked, and later operations hung: such an insert now ends the program.

## 0.8.0 (2026-12-02)

### Added

- `<kache_hash/kache_hash.hpp>`, which includes the whole library.
- `Kmer_Set<k>` and `Kmer_Map<k, T>`, which name the table's concurrent sets and maps.
- `<kache_hash/version.hpp>`, with the version's macros, from which CMake now reads the project's version.
- A compile-time error when AVX2 is missing.
- Installation through CMake: the headers, the libraries, the CMake package `kache_hash` with its components `capi` and `counter`, and the pkg-config files `kache_hash` and `kache_capi`.
- Shared libraries, with `BUILD_SHARED_LIBS`, which export the symbols of their interfaces only.
- `KACHE_HASH_ARCH`, the ISA that the libraries compile for: `native`, the default, `x86-64-v3`, `x86-64-v4`, `dispatch`, or `none`.
  A dispatching build, the default under conda-build and cibuildwheel, compiles the libraries' tables for x86-64-v3 and for x86-64-v4, and runs the latter on CPUs with AVX-512, unless the environment variable `KACHE_HASH_ISA` is `avx2`.
- `kache_version()` in the C interface, and `version()` in the Rust crate.
- `kache_isa()` in the C interface, `Kmer_Set_Counter::isa()`, and `isa()` in the Rust crate, which return the ISA that the tables run: `"avx2"` or `"avx512"`.
- Continuous integration on GitHub Actions: the quick tests with GCC 11–14 and Clang 12–18, in Release and Debug, on Linux and on an Intel Mac, and of dispatching builds; under ASan and UBSan; and for AVX-512, and the dispatching builds' choices with and without it, under Intel's SDE; the consumers; and the Rust crates' tests, lints, docs, and packages, also on their least Rust, 1.85.
- `TSAN`, a build option for ThreadSanitizer, and a check that the headers', the Rust crates', and `CITATION.cff`'s versions agree.
- Tests for CTest, which `KACHE_HASH_BUILD_TESTS` builds, in top-level builds by default: `quick` ones on small inputs in `test/data/` (248 KB, from `test/data/make-fixtures.py`), `full` ones on the datasets of `scripts/fetch-data.sh small`, and `consumer` ones on installs and sources.
- The Rust crate `kache-hash`, with the safe interface that was `kache-hash-sys`'s, and examples that count the k-mers of a FASTA or FASTQ file from many threads, and tell the k-mers of reads in a reference's strands.
- The crates' metadata for crates.io, and `rust/vendor.sh`, which copies the sources of the C interface's library into `kache-hash-sys`'s package.
- Examples, in `examples/`: in C++, counting k-mers, filtering reads by their k-mers in a reference, strand membership, and counting reads' k-mers within a set with the counter; and in C, strand membership. `KACHE_HASH_BUILD_EXAMPLES` builds them, in top-level builds by default, and CTest checks their outputs on the test inputs against those of `examples/expected/make-expected.py`, a plain count in Python, as CI does the Rust examples'.
- A documentation site, in `docs/`: guides to installation, the C++, C, and Rust interfaces, tuning, and the supported platforms; and an API reference that Doxygen generates from the headers' comments.
- `CONTRIBUTING.md`, with the release checklist, and GitHub's issue templates.
- `NOTICE`, which lists the third-party components and their licenses, and installs with `LICENSE`; and IcebergHT's license, beside its sources in `benchmark/icebergHT/`.

### Changed

- The headers moved to `include/kache_hash/`: include `<kache_hash/Streaming_Kmer_Hash_Table.hpp>`.
  The C interface's and the counter's moved there too: `<kache_hash/kache_capi.h>` and `<kache_hash/Kmer_Set_Counter.hpp>`.
  They need no definitions from the build any more: they set xxHash's themselves, and the cache-line size is 64 bytes unless `KACHE_HASH_CACHE_LINE_SIZE`, or as before `L1_CACHE_LINE_SIZE`, sets it.
- The FASTA and FASTQ parser (`Parser.hpp`, with kseq) and `Directed_Vertex.hpp`, which only the tests and benchmarks use, moved out of the library, to `support/`.
- CMake's options take the prefix `KACHE_HASH_`. The libraries build unless `KACHE_HASH_BUILD_CAPI` or `KACHE_HASH_BUILD_COUNTER` is off, and the benchmarks only with `KACHE_HASH_BUILD_BENCHMARKS`.
- CMake requires GCC 11 or Clang 12 at least, as the headers already did.
- Clang compiles the headers without warnings of GCC's `optimize` attribute.
- `test/check.sh` builds and runs the tests through CMake and CTest.
- `UBSAN` builds stop at undefined behavior, rather than report it and go on.
- The README introduces the library and its installation, and leaves the details to the documentation.
- The crate `kache-hash-sys` holds the raw bindings to the C interface alone; their safe interface moved to the crate `kache-hash`, so `use kache_hash_sys::...` becomes `use kache_hash::...`.
- `kache-hash-sys` compiles the C interface's library with the `cc` crate, without CMake, from its package's copy of the sources or from the repository's tree: for both x86-64-v3 and x86-64-v4 by default, dispatching between them, for the native CPU if rustc targets it, for x86-64-v4 if rustc's target features include AVX-512's, or for the ISA that `KACHE_HASH_ARCH` names.
  It compiled the library through *k*ache-hash's CMake before, for the native CPU.
- The Rust crates take Rust 1.85 at least.
- The headers' code is in an inline namespace of the ISA it compiles for, `kache_hash::avx2` or `kache_hash::avx512`, so that the libraries hold both builds; names in `kache_hash` still find it, but units compiled with and without AVX-512 no longer share the table's types.
  `Spin_Lock` moved from the global namespace into `kache_hash`.
- *k*ache-hash is now under the BSD 3-Clause License, relicensed from the GNU General Public License v3.0 with the agreement of everyone who has contributed to it.
  Its releases up to v0.7.1 stay under the GPL.

### Deprecated

- The CMake options `COUNTER` and `KACHE_HASH_CAPI`.

### Removed

- The CMake options `AVX_512`, which did nothing, and `CLANG`, which couldn't switch compilers: set `CMAKE_CXX_COMPILER`.
- `scripts/ab/` and `test/check-run.sh`, the A/B and check tooling of the cluster that the paper's runs used.

## 0.7.1 (2026-11-06)

### Changed

- Tables are sized exactly by default, as the paper measures them: the constructor's `pow2_cap`, the C interface's `pow2_capacity`, and the crate's `Options::pow2_capacity` default to false.
  `Kmer_Set_Counter` still rounds its tables up to powers of 2, so that PanGenie's estimate of its k-mers holds them without a resize.

### Added

- `CITATION.cff`.

## 0.7.0 (2026-11-03)

The release that the paper evaluates.

### Added

- A C interface, the library `kache_capi`: concurrent sets of 31-mers, and maps from 31-mers to unsigned values of 8, 16, 32, or 64 bits.
- The Rust crate `kache-hash-sys`, over the C interface.
- Oriented upserts and lookups, which tell a k-mer's occurrences as is from those as its reverse complement: `upsert_oriented`, and `find` with orientations.
- Exact sizing: a table can take the fewest buckets for its k-mers at its load factor, which multiplied high bits map to, rather than a power of 2.
  Tables still round up to powers of 2 by default, and double in rounds.
- Benchmarks: Jellyfish in the paper's experiments, and `bench_kache_hash_exact`, of exactly sized tables.

### Fixed

- Benchmarks: false sharing in the Jellyfish driver, which had slowed it 3–5× at 56 threads.

## 0.6.2 (2026-10-31)

### Changed

- The counter's minimizer size is the tables' default, 22.

### Added

- Benchmarks: a Jellyfish driver, and the measurements of the memory roofs and of the stalls, in `tools/`.

## 0.6.1 (2026-10-31)

### Changed

- The default minimizer size is 22, from 19.

## 0.6.0 (2026-10-30)

### Added

- `update`, which updates the values of the k-mers present in a map, and inserts none, with no tokens or locks.
- `for_each`, a parallel iteration over a table's keys, in shares that partition it.
- Point queries: `find` of one k-mer.
- The counter library, `kache_counter`: `Kmer_Set_Counter`, which counts the k-mers of reads within a set fixed beforehand, as PanGenie counts them with Jellyfish
- `Fastx_Reader`, a parallel reader of FASTA and FASTQ files.
- Benchmarks: the paper's datasets and workloads, with each run's threads and memory placed, and its version and node recorded.

### Changed

- The build configuration works as a subproject's.

## 0.5.1 (2026-10-29)

### Changed

- The overflow table no longer pads its maps' values to their keys' width.

## 0.5.0 (2026-10-29)

### Changed

- Maps pack their slots where the key-value pairs would pad, as with values narrower than keys, so that a value takes only its own bytes.

## 0.4.0 (2026-10-29)

### Changed

- Buckets drop their minimizer coordinates for a spill filter and a lock bit; resizes recompute the minimizers, for faster builds and smaller maps.
- Resizes prefetch their re-inserts in stages, and reserve room for the keys they set aside.
- Inserts count their keys in registers, and check for a pending resize as a run starts.

## 0.3.0 (2026-10-28)

### Changed

- Lookups go through a spill filter per bucket, which marks the minimizers whose keys left it, and through one batch pipeline; their metadata are prefetched and their runs are tracked without branches, for faster queries.
- Without AVX-512, the checksums take a hash of their own.
- Benchmarks: Boost's concurrent tables look k-mers up in bulk, with Boost's default hashing.

## 0.2.0 (2026-10-26)

### Changed

- The streaming operations replace the per-k-mer interface: inserts, upserts, and lookups take whole sequences, or batches of them.
- K-mers are described in batches, with a new minimizer scheme, and on AVX-512 in SIMD lanes.
- The tables sit on huge pages, and the overflow table stores its keys complemented; resizes run in place, and the overflow table grows on its own.
- The streaming operations prefetch ahead, and spin locks pause.

### Added

- Benchmarks: drivers for Boost's tables, libcuckoo, iceberg, CBL, and SSHash, their runner and collation, and exact references for their checks.

### Removed

- The example `examples/example.cpp`, and dead code.

## 0.1.1 (2026-10-24)

### Fixed

- GCC 11 miscompiled xxHash's reads at `-O3` with AVX2, breaking the minimizers' hashes: xxHash now reads memory without its aliasing casts.
- A key placed in a bucket's first slot cleared the bucket's lock bit.
- Resizes of sequential tables on several workers lock their buckets, as concurrent tables' do.
- Upserts of k-mers in the overflow table overwrote their values, rather than applied their functions.

### Added

- Benchmarks: a measurement driver with hardware counters, and a script that fetches the datasets.

## 0.1.0 (2026-02-16)

The first release, with the preprint: a streaming k-mer hash table, as sets and maps, with minimizer-based bucketing, concurrent inserts and lookups, and resizes.
