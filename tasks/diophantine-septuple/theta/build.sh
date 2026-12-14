#!/bin/sh
# Usage: PREFIX=/path/to/flint/prefix ./theta/build.sh build/replay
set -eu
dest="${1:-build/replay}"
src="$(dirname "$0")"
mkdir -p "$dest"
if [ -n "${PREFIX:-}" ]; then
    set -- "-I$PREFIX/include" "-L$PREFIX/lib" "-Wl,-rpath,$PREFIX/lib"
else
    set --
fi
for name in resultant determinant; do
    "${CXX:-c++}" -std=c++17 -O3 "$@" "$src/$name.cpp" -lflint -lgmp -o "$dest/$name"
done
