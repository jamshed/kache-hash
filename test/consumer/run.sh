#!/usr/bin/env bash
# Checks kache-hash as a dependency. Configures, builds and installs a copy of the source tree, static and then shared,
# each into a prefix of its own and both into one, side by side, with no network access where the platform can deny it
# (and the copy must get no `external/`, where downloads would go). Then builds and runs the consumers here against
# each install, through `find_package` and through pkg-config, and against the source tree, through FetchContent: from
# source, shared by `KACHE_HASH_SHARED_LIBS`, and with FIND_PACKAGE_ARGS taking the static install. The consumers of the
# libraries must link the type that each case takes.
# Usage: test/consumer/run.sh <work-dir> [CMake arguments for each configure...], e.g. -DCMAKE_OSX_ARCHITECTURES=x86_64
# on Apple silicon, for builds that run under Rosetta.
set -eu
here="$(cd "$(dirname "$0")" && pwd)"; root="$(cd "${here}/../.." && pwd)"
w="$1"; shift
rm -rf "${w}"; mkdir -p "${w}"
src="${w}/src"
rsync -a --exclude '/build*/' --exclude /external/ --exclude /data/ --exclude /local/ --exclude /.git --exclude target/ \
    "${root}/" "${src}/"
j="$(getconf _NPROCESSORS_ONLN)"

# No network for kache-hash's own builds: a new network namespace on Linux, a sandbox profile on macOS.
offline=()
if unshare -rn true 2> /dev/null; then
    offline=(unshare -rn)
elif sandbox-exec -p '(version 1)(allow default)(deny network*)' true 2> /dev/null; then
    offline=(sandbox-exec -p '(version 1)(allow default)(deny network*)')
fi
echo "kache-hash builds offline: ${offline[*]:-not enforced on this platform}"

# Direct compiles for pkg-config take the architecture of the CMake builds, and the table takes AVX2 on x86-64.
cflags="" cpu="$(uname -m)"
for a in x86_64 arm64; do
    [[ " $* " == *" -DCMAKE_OSX_ARCHITECTURES=${a} "* ]] && cflags="-arch ${a}" cpu="${a}"
done
avx2=""; [ "${cpu}" = x86_64 ] && avx2="-mavx2"

cases=0; fail=0
run() # Runs the consumers `$3...` built in the directory `$2`, as the case `$1`.
{
    local name="$1" dir="$2" b out; shift 2
    for b in "$@"; do
        cases=$((cases + 1))
        if out=$(cd "${dir}" && "./${b}" 2>&1); then
            echo "ok    ${name} ${b}: ${out}"
        else
            echo "FAIL  ${name} ${b}: ${out}"; fail=$((fail + 1))
        fi
    done
}

linked() # Checks, as the case `$1`, that the consumers `$4...` (`<consumer>:<library>`) in `$2` link the type `$3`.
{
    local name="$1" dir="$2" want="$3" c b lib type; shift 3
    for c in "$@"; do
        b="${c%%:*}"; lib="${c#*:}"; cases=$((cases + 1))
        type=static
        if case "$(uname)" in Darwin) otool -L "${dir}/${b}";; *) ldd "${dir}/${b}";; esac 2> /dev/null |
                grep -q "lib${lib}\."; then
            type=shared
        fi
        if [ "${type}" = "${want}" ]; then
            echo "ok    ${name} ${b} links ${lib} ${type}"
        else
            echo "FAIL  ${name} ${b} links ${lib} ${type}, not ${want}"; fail=$((fail + 1))
        fi
    done
}

build() # Configures the consumers into `$1` with the CMake arguments `$2...`, and builds them.
{
    local dir="$1"; shift
    cmake -S "${here}" -B "${dir}" "$@" > "${dir}.log" 2>&1 && cmake --build "${dir}" -j "${j}" >> "${dir}.log" 2>&1 \
        || { echo "FAIL  consumers in ${dir}; see ${dir}.log"; tail -20 "${dir}.log"; fail=$((fail + 1)); return 1; }
}

pkg_config() # Builds the consumers with pkg-config's flags for the prefix `$2`, as `$1`; they must link the type `$3`.
{
    local name="$1" p="$2" want="$3" dir="${w}/pkg-config-$1" lib
    lib="$(dirname "$(find "${p}" -name 'libkache_capi.*' | head -1)")"
    export PKG_CONFIG_PATH="${lib}/pkgconfig:${p}/share/pkgconfig"
    mkdir -p "${dir}"
    if cc ${cflags} -std=c99 -Wall -Wextra -Wpedantic -Werror "${here}/capi.c" -o "${dir}/capi" \
            $(pkg-config --cflags --libs kache_capi) -Wl,-rpath,"${lib}" &&
       c++ ${cflags} -std=c++20 ${avx2} "${here}/table.cpp" -o "${dir}/table" \
            $(pkg-config --cflags --libs kache_hash); then
        run "pkg-config/${name}" "${dir}" table capi
        linked "pkg-config/${name}" "${dir}" "${want}" capi:kache_capi
    else
        echo "FAIL  pkg-config/${name} builds"; fail=$((fail + 1))
    fi
}

for type in static shared; do
    shared=OFF; [ "${type}" = shared ] && shared=ON
    p="${w}/prefix-${type}"
    if ! { "${offline[@]}" cmake -S "${src}" -B "${w}/build-${type}" -DBUILD_SHARED_LIBS=${shared} \
                -DCMAKE_INSTALL_PREFIX="${p}" -DKACHE_HASH_BUILD_TESTS=OFF -DKACHE_HASH_BUILD_EXAMPLES=OFF "$@" && "${offline[@]}" cmake --build "${w}/build-${type}" -j "${j}" &&
           "${offline[@]}" cmake --install "${w}/build-${type}"; } > "${w}/build-${type}.log" 2>&1; then
        echo "FAIL  kache-hash ${type} build; see ${w}/build-${type}.log"; tail -20 "${w}/build-${type}.log"; exit 1
    fi
    echo "installed ${type}: $(cd "${p}" && find . -type f -o -type l | sort | grep -v '/include/kache_hash/' | tr '\n' ' ')"

    build "${w}/find-${type}" -DCMAKE_PREFIX_PATH="${p}" "$@" && {
        run "find_package/${type}" "${w}/find-${type}" table capi counter
        linked "find_package/${type}" "${w}/find-${type}" "${type}" capi:kache_capi counter:kache_counter
    }
    pkg_config "${type}" "${p}" "${type}"
done

# A component without the type that `KACHE_HASH_SHARED_LIBS` asks for is not found.
cases=$((cases + 1))
if cmake -S "${here}" -B "${w}/find-shared-as-static" -DCMAKE_PREFIX_PATH="${w}/prefix-shared" \
        -DKACHE_HASH_SHARED_LIBS=OFF "$@" > "${w}/find-shared-as-static.log" 2>&1; then
    echo "FAIL  find_package/shared found static libraries for KACHE_HASH_SHARED_LIBS=OFF"; fail=$((fail + 1))
else
    echo "ok    find_package/shared finds no static libraries for KACHE_HASH_SHARED_LIBS=OFF"
fi

# Both types in one prefix, the shared last: `find_package` takes the shared libraries, or the static ones with
# KACHE_HASH_SHARED_LIBS=OFF, and pkg-config's flags link the shared ones, which the linker prefers.
p="${w}/prefix-both"
for type in static shared; do
    "${offline[@]}" cmake --install "${w}/build-${type}" --prefix "${p}" > "${w}/install-both-${type}.log" 2>&1 ||
        { echo "FAIL  kache-hash ${type} install into ${p}; see ${w}/install-both-${type}.log"; exit 1; }
done
echo "installed both: $(cd "${p}" && find . -name 'libkache_*' -o -name 'kache_hash_*Targets.cmake' | sort | tr '\n' ' ')"
build "${w}/find-both" -DCMAKE_PREFIX_PATH="${p}" "$@" && {
    run "find_package/both" "${w}/find-both" table capi counter
    linked "find_package/both" "${w}/find-both" shared capi:kache_capi counter:kache_counter
}
build "${w}/find-both-static" -DCMAKE_PREFIX_PATH="${p}" -DKACHE_HASH_SHARED_LIBS=OFF "$@" && {
    run "find_package/both/static" "${w}/find-both-static" table capi counter
    linked "find_package/both/static" "${w}/find-both-static" static capi:kache_capi counter:kache_counter
}
pkg_config both "${p}" shared

build "${w}/fetch-source" -DKACHE_HASH_SOURCE="${src}" -DKACHE_HASH_SHARED_LIBS=ON "$@" && {
    run "FetchContent/source" "${w}/fetch-source" table capi counter
    linked "FetchContent/source" "${w}/fetch-source" shared capi:kache_capi counter:kache_counter
}
build "${w}/fetch-found" -DKACHE_HASH_SOURCE="${src}" -DCMAKE_PREFIX_PATH="${w}/prefix-static" "$@" && {
    run "FetchContent/found" "${w}/fetch-found" table capi counter
    linked "FetchContent/found" "${w}/fetch-found" static capi:kache_capi counter:kache_counter
}
found="$(grep '^kache_hash_DIR:' "${w}/fetch-found/CMakeCache.txt" | cut -d= -f2-)"
if [[ "${found}" != "${w}/prefix-static/"* ]]; then
    echo "FAIL  FetchContent/found took kache_hash from ${found:-its source}, not the install"; fail=$((fail + 1))
fi
if [ -e "${src}/external" ]; then
    echo "FAIL  the builds wrote ${src}/external, where downloads go"; fail=$((fail + 1))
fi

echo "consumers: ${cases} runs, failures: ${fail}"
exit $((fail > 0))
