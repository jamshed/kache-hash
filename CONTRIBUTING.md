# Contributing

Bug reports, questions, and pull requests are welcome.
A bug report helps most with the CPU, the compiler and its flags, *k* and ℓ, the threads, and the commands that reproduce it, which the issue templates ask for.

## Building and testing

```bash
cmake -S . -B build && cmake --build build -j
ctest --test-dir build -L quick -j 8
```

- The tests' labels: `quick`, on the inputs in `test/data/`, in a few minutes; `examples`, the examples on those inputs; `full`, on the datasets of `scripts/fetch-data.sh small` in `data/`; and `consumer`, projects built against installs of *k*ache-hash and against its sources.
- `KACHE_HASH_TEST_DATA` points the `full` tests at datasets elsewhere, `KACHE_HASH_TEST_THREADS` sets the concurrent tests' threads, all the CPUs by default, and `-DKACHE_HASH_BUILD_TESTS=OFF` leaves the tests out, and with them their need of zlib.
- The sanitizers: `-DASAN=ON -DUBSAN=ON`, with Clang, and `-DTSAN=ON`, alone.
- `test/check.sh [quick|full|consumer]` runs a label's tests in `build-local/check`; on Apple silicon, it builds for x86-64 and runs them under Rosetta, or with `KH_NATIVE=1`, natively, in `build-local/check-arm64`.
- The Rust crates, from `rust/`: `cargo test --workspace` and `cargo clippy --workspace --all-targets -- -D warnings`.
- The documentation site: `pip install -r docs/requirements.txt`, Doxygen, and `docs/build.sh`, into `build-docs/site`.

CI runs the quick tests with each supported compiler, on Linux and macOS, on x86-64 and AArch64, and on the portable path; under ASan and UBSan, and under TSan on both CPUs; and for AVX-512, under Intel's SDE.
It also runs the consumers, and the crates' tests, lints, docs, and packages, on both CPUs.
The Stress workflow repeats the concurrent tables' resizing cases natively on AArch64, 100 times each by default; it runs by hand, or on a push to a `stress/` branch.

## Style

- Code is indented by 4 spaces, with braces on lines of their own.
- A declaration's documentation is a plain `//` comment before it, of whole sentences, for each overload; Doxygen's filter, `docs/api/doxygen_filter.py`, reads them so. `NB:` marks a note that a reader would otherwise miss.
- Member functions of more than a line are defined out of their class, `inline`.
- Headers include what they use, and nothing else.
- Commit messages are short imperative subjects, such as "Add CTest tests".

## Releasing

1. CI passes on `develop`, and so do the `full` tests, on an x86-64 CPU with AVX-512, on one without, and natively on AArch64, e.g. by `KH_NATIVE=1 test/check.sh full` on Apple silicon; an A/B against the previous release, on the paper's indexes, shows no regression beyond noise.
2. The version bumps together in `include/kache_hash/version.hpp`, in `rust/Cargo.toml` (the crates' version, and their dependency on `kache-hash-sys`), and in `CITATION.cff` (`version` and `date-released`): the `version` test checks that they agree.
3. `CHANGELOG.md`'s Unreleased section becomes the release's, with its date.
4. `develop` merges into `main`, and the merge commit takes the tag `vX.Y.Z`, following [SemVer](https://semver.org/).
5. A GitHub Release of the tag carries the changelog's section, and Zenodo archives the release under a DOI of its own; `CITATION.cff` and the README give Zenodo's concept DOI, which stands for every release, so they need no update.
6. The crates go to crates.io from the tagged tree, `kache-hash-sys` first, from `rust/`: `./vendor.sh`, `cargo publish -p kache-hash-sys --allow-dirty`, then `cargo publish -p kache-hash --allow-dirty`. `--allow-dirty` admits the vendored copies, which git ignores, so the tree must be clean otherwise.
7. The documentation site deploys from `main`, by the Docs workflow.
8. Bioconda's autobump proposes the release's recipe; its pull request's checks build and test the package.
