#!/usr/bin/env bash
# Build the fix-test binaries (second round, 2026-12-04) in .build/rootfind_fix (run from the workspace root):
#   tools/run.sh -- bash PeTar/test/stig/ar_rootfind/build_fix.sh   (same as build.sh, other output folder)
# rf_replay.orig : unmodified SDAR headers (variant 0 only)
# rf_replay      : SDAR HEAD exported to .build/rootfind_fix/sdar, AR/symplectic_integrator.h replaced by the
#                  diagnostic copy in this folder (variants 0-5 at run time)
# crf_replay(.orig): cluster-dump replay (Hermite + AR, all member counts), same two header sets
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../../../.." && pwd)"
B="$ROOT/.build/rootfind_fix"; mkdir -p "$B"; rm -rf "$B/sdar"; mkdir "$B/sdar"
git -C "$ROOT/SDAR" archive HEAD src | tar -x -C "$B/sdar"
cp "$HERE/symplectic_integrator.h" "$B/sdar/src/AR/symplectic_integrator.h"
cd "$ROOT/PeTar"
t=build/petar.omp.avx2.off
cmd=$(make -n -B "$t" | grep -E "^(g\+\+|mpicxx|c\+\+).* -o $t ./src/main.cc" | head -1)
[ -n "$cmd" ] || { echo "cannot find the compile command (run ./configure in PeTar first)" >&2; exit 2; }
echo "$cmd" > "$B/base_cmd.txt"
b() {  # name source extra-flags sdar-include
    local c=${cmd/"-I../SDAR/src"/"-I$4 -I$HERE"}
    c=${c/" -o $t ./src/main.cc"/" $3 -o $B/$1 $2"}
    echo "$c" > "$B/$1.cmd"
    eval "$c" > "$B/$1.log" 2>&1 || { grep -m5 error "$B/$1.log"; return 1; }
}
b rf_replay.orig "$HERE/rf_replay.cxx" "-DSTIG_RF_UNMODIFIED" "../SDAR/src" &
b rf_replay "$HERE/rf_replay.cxx" "" "$B/sdar/src" &
b crf_replay.orig "$HERE/crf_replay.cxx" "-DSTIG_RF_UNMODIFIED" "../SDAR/src" &
b crf_replay "$HERE/crf_replay.cxx" "" "$B/sdar/src" &
wait
ls -la "$B"/rf_replay* "$B"/crf_replay*
echo "SDAR $(git -C "$ROOT/SDAR" rev-parse --short HEAD) ($(git -C "$ROOT/SDAR" rev-parse --abbrev-ref HEAD)), PeTar $(git rev-parse --short HEAD)"
