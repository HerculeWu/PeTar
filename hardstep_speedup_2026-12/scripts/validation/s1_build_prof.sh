#!/usr/bin/env bash
# 4c slowdown diagnosis (2026-12-06): full no-interrupt builds with -DOMP_PROFILE (cluster-loop profile:
# src/stig_cluster_loop_profile.hpp, one STIG_CLUSTER_LOOP line at exit) from the configured trees
# .build/comb/full/{ORIG,ALL}_off, same compile command as petar.{ORIG,ALL}.off plus -DOMP_PROFILE.
#   ORIG: ORIGINAL tree, no new macros        SEC: ALL tree, -DAR_TIME_SYNC_SECANT only
#   HNB : ALL tree, Hermite macros only        ALL: ALL tree, all macros
#   tools/run.sh -- bash PeTar/test/stig/validation/s1_build_prof.sh     (writes .build/val/s1/petar.prof.<v>)
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"; F="$W/.build/comb/full"; O="$W/.build/val/s1"; mkdir -p "$O"
ALLF="-DAR_TIME_SYNC_SECANT -DHERMITE_NB_Q -DHERMITE_NB_FAR_SKIP -fno-math-errno"
bld() {  # variant tree flags-to-use
  local v=$1 t=$2 f=$3 cmd
  cmd=$(cat "$F/petar.$t.off.cmd")
  [ "$t" = ALL ] && cmd=${cmd/"$ALLF"/"$f"}
  cmd=${cmd/" -o build/petar.omp.avx2.off"/" -DOMP_PROFILE -o $O/petar.prof.$v"}
  echo "$cmd" > "$O/petar.prof.$v.cmd"
  (cd "$F/${t}_off" && eval "$cmd") > "$O/petar.prof.$v.log" 2>&1 || { echo "FAILED $v"; grep -m5 error "$O/petar.prof.$v.log"; return 1; }
  echo "built $O/petar.prof.$v"
}
bld ORIG ORIG "" & bld SEC ALL "-DAR_TIME_SYNC_SECANT" & bld HNB ALL "-DHERMITE_NB_Q -DHERMITE_NB_FAR_SKIP -fno-math-errno" & bld ALL ALL "$ALLF" &
wait
