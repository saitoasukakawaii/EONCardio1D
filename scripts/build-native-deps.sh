#!/usr/bin/env bash
# Builds staged, pinned sources. No network access during the build.
set -euo pipefail
if [[ $# -lt 2 || $# -gt 3 ]]; then
  echo "usage: $0 SOURCE_ARCHIVE_DIR INSTALL_PREFIX [JOBS]" >&2
  exit 2
fi
sources="$(realpath "$1")"
mkdir -p "$2"
prefix="$(realpath "$2")"
jobs="${3:-2}"
[[ "$jobs" =~ ^[1-9][0-9]*$ ]] || exit 2
(cd "$sources" && sha256sum -c SHA256SUMS)
echo "5630c24cdeb33b131612f7eb4b1a9934234754f9f388ff8617458d0be6f239a1  $sources/fftw-3.3.11.tar.gz" | sha256sum -c -
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
tar -xzf "$sources/fftw-3.3.11.tar.gz" -C "$work"
tar -xzf "$sources/yaml-cpp-0.8.0.tar.gz" -C "$work"
# Keep FFTW's legacy Fortran wrappers: SmallTree uses dfftw_* and fftw3.f.
(cd "$work/fftw-3.3.11" && ./configure --prefix="$prefix" --enable-static --disable-shared && make -j"$jobs" && make install)
cmake -S "$work/yaml-cpp-0.8.0" -B "$work/yaml-build" \
  -DCMAKE_INSTALL_PREFIX="$prefix" -DCMAKE_BUILD_TYPE=Release \
  -DYAML_BUILD_SHARED_LIBS=OFF -DYAML_CPP_BUILD_TESTS=OFF \
  -DYAML_CPP_BUILD_TOOLS=OFF -DYAML_CPP_INSTALL=ON
cmake --build "$work/yaml-build" --parallel "$jobs"
cmake --install "$work/yaml-build"
test -f "$prefix/include/fftw3.f"
test -f "$prefix/include/yaml-cpp/yaml.h"
PKG_CONFIG_PATH="$prefix/lib/pkgconfig:$prefix/lib64/pkgconfig" pkg-config --exact-version=3.3.11 fftw3
echo "Installed pinned dependencies at $prefix"
