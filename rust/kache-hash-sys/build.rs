// Compiles kache-hash's C interface library, `kache_capi`, with the `cc` crate, and links it with the C++ standard
// library: from kache-hash's tree when the crate builds within it, and otherwise from the copy of the sources that
// `rust/vendor.sh` puts in the package. A dispatching build, the default, compiles the tables' sources twice on x86-64,
// for x86-64-v3 and for x86-64-v4, into the one library, which picks one at runtime, and once elsewhere, for the
// target's baseline; the crate's docs say which ISA a build targets.

use std::env;
use std::path::{Path, PathBuf};

/// The ISAs that `KACHE_HASH_ARCH` names, as kache-hash's CMake does.
const ARCHES: [&str; 5] = ["native", "x86-64-v3", "x86-64-v4", "dispatch", "none"];

/// The AVX-512 features of the x86-64-v4 level.
const AVX512: [&str; 5] = ["avx512f", "avx512bw", "avx512cd", "avx512dq", "avx512vl"];

fn main() {
    println!("cargo:rerun-if-env-changed=KACHE_HASH_ARCH");

    // docs.rs documents the crate, which takes no linking.
    if env::var_os("DOCS_RS").is_some() {
        return;
    }

    let root = sources();
    let arch = arch();
    let target = env::var("CARGO_CFG_TARGET_ARCH").unwrap();
    if target != "x86_64" && arch.starts_with("x86-64") {
        panic!("KACHE_HASH_ARCH is {arch}, an x86-64 level, and this build targets {target}.");
    }

    // The C interface's sources: the one that checks the calls and makes the tables, and those of the tables, one per
    // type of values.
    let capi = root.join("capi");
    let front = capi.join("kache_capi.cpp");
    let mut tables: Vec<PathBuf> = capi
        .read_dir()
        .expect("kache-hash's C interface sources")
        .map(|e| e.expect("a C interface source").path())
        .filter(|p| p.extension().is_some_and(|x| x == "cpp") && *p != front)
        .collect();
    tables.sort();

    if target == "x86_64" && arch == "dispatch" {
        // The tables' AVX-512 build, which the library's front, built for the baseline, picks on CPUs with AVX-512. Its
        // objects go in a directory of their own, as their names are those of the baseline's.
        let out = PathBuf::from(env::var("OUT_DIR").unwrap()).join("avx512");
        let avx512 = build(&root, Some("-march=x86-64-v4")).out_dir(out).files(&tables).compile_intermediates();
        build(&root, Some("-march=x86-64-v3"))
            .define("KACHE_HASH_DISPATCH", None)
            .file(&front)
            .files(&tables)
            .objects(&avx512)
            .compile("kache_capi");
    } else {
        // A build for another CPU than the host's, such as an x86-64 build on Apple silicon to run under Rosetta, can't
        // target the native CPU: it targets Haswell's AVX2 then on x86-64, as kache-hash's CMake does, and the baseline
        // elsewhere. AArch64 compilers take the native CPU as `-mcpu`. Other CPUs take the portable code path, with the
        // compiler's own flags, as does `dispatch` off x86-64.
        let native = env::var("HOST").unwrap().starts_with(&format!("{target}-"));
        let cpu = match (arch.as_str(), target.as_str()) {
            ("native", "x86_64") if !native => Some("-march=haswell".to_owned()),
            ("native", "aarch64") if native => Some("-mcpu=native".to_owned()),
            ("native" | "x86-64-v3" | "x86-64-v4", "x86_64") => Some(format!("-march={arch}")),
            _ => None,
        };
        build(&root, cpu.as_deref()).file(&front).files(&tables).compile("kache_capi");
    }

    // The header `kache_hash/kache_capi.h` is under `DEP_KACHE_CAPI_INCLUDE`, for dependents' build scripts.
    println!("cargo:include={}", root.join("include").display());
    for p in [root.join("include").join("kache_hash"), capi] {
        println!("cargo:rerun-if-changed={}", p.display());
    }
}

/// Returns a build of C++ sources of kache-hash's tree at `root`, with its CMake's flags, for the CPU that the flag `cpu`
/// names, such as `-march=x86-64-v3`, or for the compiler's own flags alone.
fn build(root: &Path, cpu: Option<&str>) -> cc::Build {
    let mut build = cc::Build::new();
    build
        .cpp(true)
        .std("c++20")
        .include(root.join("include"))
        // Release's flags, whatever Cargo's profile: others would compile the table without optimizations, or with its
        // assertions.
        .opt_level(3)
        .debug(false)
        .define("NDEBUG", None)
        .flag("-funroll-loops")
        // Only the interface's symbols are exported, as from kache-hash's CMake.
        .flag("-fvisibility=hidden")
        .flag("-fvisibility-inlines-hidden");

    if let Some(c) = cpu {
        build.flag(c);

        // Prefer 256-bit vectors in the compiler's own vectorization, as kache-hash's CMake does for x86-64-v4, whose
        // generic tuning leaves 512-bit ones free: 256-bit ones make positive queries 13–16% faster on Cascade Lake.
        if c == "-march=x86-64-v4" {
            build.flag("-mprefer-vector-width=256");
        }
    }

    if cpu.is_some() && env::var("CARGO_CFG_TARGET_ARCH").unwrap() == "x86_64" {
        // Keep branches from crossing or ending on 32-byte boundaries, for Skylake-derived cores' JCC erratum, as
        // kache-hash's CMake does.
        let pad = if build.get_compiler().is_like_clang() {
            "-mbranches-within-32B-boundaries"
        } else {
            "-Wa,-mbranches-within-32B-boundaries"
        };
        build.flag_if_supported(pad);
    }

    build
}

/// Returns the root of the sources to compile: kache-hash's tree, if the crate is its `rust/kache-hash-sys`, and the
/// package's `vendor` directory otherwise.
fn sources() -> PathBuf {
    let manifest = PathBuf::from(env::var("CARGO_MANIFEST_DIR").unwrap());
    let tree = manifest.join("../..");
    let within = |root: &Path| {
        root.join("include/kache_hash/kache_capi.h").is_file()
            && root.join("rust/kache-hash-sys").canonicalize().ok() == manifest.canonicalize().ok()
    };
    if within(&tree) {
        return tree;
    }

    let vendor = manifest.join("vendor");
    if !vendor.join("include/kache_hash/kache_capi.h").is_file() {
        panic!("kache-hash-sys has no sources: the package lacks `vendor/`, which `rust/vendor.sh` makes.");
    }
    vendor
}

/// Returns the ISA to compile for: `KACHE_HASH_ARCH`'s, if set; otherwise the native CPU if rustc targets it, x86-64-v4 if
/// rustc's target features include AVX-512's, and `dispatch` otherwise, which on x86-64 is both x86-64-v3 and x86-64-v4.
fn arch() -> String {
    if let Ok(a) = env::var("KACHE_HASH_ARCH") {
        if !ARCHES.contains(&a.as_str()) {
            panic!("KACHE_HASH_ARCH is {a}, not one of {}.", ARCHES.join(", "));
        }
        return a;
    }

    if rustc_target_cpu().as_deref() == Some("native") {
        return "native".to_owned();
    }

    let features = env::var("CARGO_CFG_TARGET_FEATURE").unwrap_or_default();
    let features: Vec<&str> = features.split(',').collect();
    let level = if AVX512.iter().all(|f| features.contains(f)) { "x86-64-v4" } else { "dispatch" };
    level.to_owned()
}

/// Returns the CPU that rustc targets, by the last `-C target-cpu` of its flags, if any.
fn rustc_target_cpu() -> Option<String> {
    let flags = env::var("CARGO_ENCODED_RUSTFLAGS").unwrap_or_default();
    let mut args = flags.split('\x1f');
    let mut cpu = None;
    while let Some(a) = args.next() {
        let option = match a {
            "-C" | "--codegen" => args.next(),
            _ => a.strip_prefix("-C").or_else(|| a.strip_prefix("--codegen=")),
        };
        if let Some(c) = option.and_then(|o| o.strip_prefix("target-cpu=")) {
            cpu = Some(c.to_owned());
        }
    }
    cpu
}
