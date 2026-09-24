#!/bin/sh
set -eu

repo_dir=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
campaign_dir=$(CDPATH= cd -- "$repo_dir/../.." && pwd)
report_dir=${1:?quality report directory required}
expected="$campaign_dir/percentile_repair/evidence/full_cpp_report_replay.tsv"
build_dir="$repo_dir/.scratch/tmp/saved-replay"
mkdir -p "$build_dir"
g++ ${CXXFLAGS:--std=c++11 -O2 -g} -DV219_LAST_INDEX -I"$repo_dir/src" \
	"$repo_dir/tests/replay_quality_report.cpp" "$repo_dir/src/gc.cpp" \
	-lz -o "$build_dir/replay_quality_report"
"$build_dir/replay_quality_report" \
	"$report_dir/Base_quality_value_distribution_by_read_position_1.txt" \
	"$report_dir/Base_quality_value_distribution_by_read_position_2.txt" \
	"$build_dir/actual.tsv"
python3 "$repo_dir/tests/validate_replay.py" "$build_dir/actual.tsv" "$expected"
