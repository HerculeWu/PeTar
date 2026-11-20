#!/usr/bin/env bash
# Build and run test_cluster_heap_independence.cxx with the same compiler flags as the configured
# PeTar binary (build/petar.omp.avx2.off). Run from PeTar/ after ./configure, through the terrain:
#   ../stigmergy/run.sh -- test/stig/run_cluster_heap_test.sh [build target]
# Food: .scratch/hard-step-taskflow/issues/06-openmp-run-to-run-nondeterminism.md
set -euo pipefail
cd "$(dirname "$0")/../.."
out=../.build/stig_tests
mkdir -p "$out"
target=${1:-build/petar.omp.avx2.off}   # the configured binary whose flags the test reuses
cmd=$(make -n -B "$target" | grep -E "^(g\+\+|mpicxx|c\+\+).* -o $target ./src/main.cc" | head -1)
[ -n "$cmd" ] || { echo "cannot find the compile command for $target (run ./configure first)" >&2; exit 2; }
cmd=${cmd/" -o $target ./src/main.cc"/" -o $out/test_cluster_heap_independence test/stig/test_cluster_heap_independence.cxx"}
eval "$cmd"
"$out/test_cluster_heap_independence" test/stig/data
