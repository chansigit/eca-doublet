#!/bin/bash
# libeca_doublet.so, the C interface (eca_doublet/eca_doublet.h), into a directory: bash tools/build-capi.sh [dir=build/capi]
# Same flags as the Python extension (setup.py). Its version is the package's plus the commit, e.g. 0.1.0+67811c4.
# Also builds libed_parts.so, the test hooks tests/test_capi.py loads (tests/capi_parts.c).
set -euo pipefail
cd "$(dirname "$0")/.."
out=${1:-build/capi}
version="$(sed -n 's/^version = "\(.*\)"/\1/p' pyproject.toml)+$(git describe --always --dirty --match=NONE)"
mkdir -p "$out"
cc() { ${CC:-gcc} -O3 -fopenmp -ffp-contract=off -fno-math-errno ${ECA_DOUBLET_MARCH--march=x86-64-v3} -fPIC -shared \
  -Wall -Wno-unknown-pragmas -Wno-maybe-uninitialized -DED_VERSION="\"$version\"" "$@" -lm; }
cc -o "$out/libeca_doublet.so" eca_doublet/capi.c
cc -o "$out/libed_parts.so" tests/capi_parts.c
cp eca_doublet/eca_doublet.h "$out/"
echo "$out/libeca_doublet.so ($version)"
