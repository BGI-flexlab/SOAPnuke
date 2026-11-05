#!/bin/sh
set -eu

repo_dir=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
build_dir="$repo_dir/.scratch/tmp/percentile-test"
mkdir -p "$build_dir"
cxxflags=${CXXFLAGS:--std=c++11 -O2 -g}
g++ $cxxflags -I"$repo_dir/src" \
	"$repo_dir/tests/percentile_test.cpp" "$repo_dir/src/gc.cpp" \
	-lz -o "$build_dir/percentile_test"
"$build_dir/percentile_test"
