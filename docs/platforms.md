# Supported platforms

- **x86-64**, with AVX2, i.e. Intel's from Haswell and AMD's from Excavator and Zen. A build for AVX-512, i.e. for `x86-64-v4`, or `native` on a CPU with it, uses it too, in its SIMD lanes and checksums, and runs only on CPUs with it; a dispatching build, for `dispatch`, uses it on the CPUs with it, and runs on the others too.
- **AArch64**, with NEON, which every AArch64 CPU has. `native` builds for the building CPU, with `-mcpu=native`, and a dispatching build for the toolchain's baseline.
- **Other CPUs**, on a portable code path, of plain C++ and GCC's vector extensions, which `KACHE_HASH_PORTABLE` takes on any CPU.
- **Systems.** Linux, with GCC 11 or later or Clang 12 or later; and macOS, on Intel and on Apple silicon, natively, with Apple Clang. CI tests Linux on x86-64 and on AArch64, and macOS on both; AVX-512, and the dispatching build with and without it, under Intel's SDE; and the portable path, on x86-64.
- **Rosetta 2.** An x86-64 build runs on Apple silicon too, under Rosetta 2, which runs AVX2 code from macOS 15: e.g. CMake's with `-DCMAKE_OSX_ARCHITECTURES=x86_64`, whose `native` targets Haswell there, or `cargo build --target x86_64-apple-darwin`.

The headers take their code path from the compiler's target: on x86-64, AVX2's, with AVX-512 where the target has it, and an error without AVX2; on AArch64, NEON's; and elsewhere, or wherever `KACHE_HASH_PORTABLE` is defined, the portable one.
The compiled libraries take their ISA from `KACHE_HASH_ARCH`, as [Installation](install.md) describes, and `kache_isa()`, `Kmer_Set_Counter::isa()`, and the Rust crate's `isa()` return the one that their tables run: `"avx512"`, `"avx2"`, `"neon"`, or `"portable"`.
