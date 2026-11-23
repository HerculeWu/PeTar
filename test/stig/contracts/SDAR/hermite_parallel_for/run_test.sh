#!/usr/bin/env bash
# Contract test for SDAR's HERMITE_PARALLEL_FOR_HOOK (ticket .scratch/hard-step-taskflow/issues/02).
#  1. Guard off: preprocessed hermite_integrator.h is identical to SDAR's base commit
#     (f176374 = master + ticket 07 fix; override with SDAR_BASE).
#  2. SDAR sample Hermite run (N=256 Plummer + 8 binaries) gives bitwise-identical output for
#     guard off / guard on without callback / guard on with a 4-thread interleaved parallel_for.
# Run from the workspace root:  stigmergy/run.sh -- PeTar/test/stig/contracts/SDAR/hermite_parallel_for/run_test.sh
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SDAR="${SDAR_DIR:-$(cd "$HERE/../../../../../../SDAR" && pwd)}"   # default: workspace layout petar/{PeTar,SDAR}
BASE="${SDAR_BASE:-f176374}"   # SDAR without the hook: master + the r_min_mass fix (ticket 07)
B="${BUILD_DIR:-$(cd "$SDAR/.." && pwd)/.build/SDAR/hermite_parallel_for}"
rm -rf "$B"; mkdir -p "$B/base_src"
CXX=${CXX:-g++}
FLAGS="-O2 -std=c++11 -DAR_DEBUG -DBINARY_DEBUG -DAR_COLLECT_DS_MODIFY_INFO -DHERMITE_DEBUG -DADJUST_GROUP_DEBUG -DAR_SLOWDOWN_TIMESCALE -DAR_TTL -DAR_SLOWDOWN_TREE -DAR_PROFILE"

echo "== 1. guard off == $BASE (preprocessed)"
git -C "$SDAR" archive "$BASE" src | tar -x -C "$B/base_src"
pp() { echo '#include "Hermite/hermite_integrator.h"' | $CXX $FLAGS -I"$1" -I"$SDAR/sample/Hermite" -x c++ -E -P - | grep -v '^\s*$'; }
pp "$B/base_src/src" > "$B/pp_base.ii"
pp "$SDAR/src"       > "$B/pp_head.ii"
cmp "$B/pp_base.ii" "$B/pp_head.ii" && echo "PASS identical preprocessed code"

echo "== 2. bitwise-identical integration"
sed '/HermiteManager<HermiteInteraction> manager;/a\    STIG_SET_PARALLEL_FOR(manager);' \
    "$SDAR/sample/Hermite/hermite.cxx" > "$B/hermite_stig.cxx"
grep -q STIG_SET_PARALLEL_FOR "$B/hermite_stig.cxx"
build() { $CXX $FLAGS -pthread -I"$SDAR/src" -I"$SDAR/sample/Hermite" -include "$HERE/parallel_for_inject.h" "$@"; }
pids=()
build "$B/hermite_stig.cxx" -o "$B/h_off" & pids+=($!)
build -DHERMITE_PARALLEL_FOR_HOOK "$B/hermite_stig.cxx" -o "$B/h_on_serial" & pids+=($!)
build -DHERMITE_PARALLEL_FOR_HOOK -DSTIG_THREADED "$B/hermite_stig.cxx" -o "$B/h_on_threaded" & pids+=($!)
for p in "${pids[@]}"; do wait "$p"; done
python3 "$HERE/gen_ic.py" > "$B/ic.dat"
for v in h_off h_on_serial h_on_threaded; do
  mkdir -p "$B/$v.run"; cp "$B/ic.dat" "$B/$v.run/ic.dat"
  ( cd "$B/$v.run" && "$B/$v" -t 0.5 -r 0.01 -o 6 --print-precision 17 --print-width 26 ic.dat > out.txt 2> err.txt )
done
n=$(wc -l < "$B/h_off.run/out.txt"); [ "$n" -ge 2 ] || { echo "FAIL: too little output ($n lines)"; exit 1; }
grep -q "Find new group" "$B/h_off.run/err.txt" || { echo "FAIL: no groups formed, group loop untested"; exit 1; }
stat=$(grep STIG_PARALLEL_FOR "$B/h_on_threaded.run/err.txt"); echo "$stat"
multi=$(sed -E 's/.*multi_thread_calls=([0-9]+).*/\1/' <<<"$stat"); [ "$multi" -gt 0 ] || { echo "FAIL: threaded callback never ran with n>1"; exit 1; }
rc=0
for v in h_on_serial h_on_threaded; do
  if cmp "$B/h_off.run/out.txt" "$B/$v.run/out.txt"; then echo "PASS $v == h_off ($n lines)"; else echo "FAIL $v differs"; rc=1; fi
done
exit $rc
