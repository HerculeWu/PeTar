#!/usr/bin/env bash
# Combined patch (2026-12-05): cluster-replay builds (hermite_nb/hnb_replay.cxx) into .build/comb (workspace root):
#   bash PeTar/test/stig/combined/mk_trees.sh
#   tools/run.sh -- bash PeTar/test/stig/combined/build_replay.sh ORIG OFF SEC HNB ALL
# Compile command = the configure output of the standard build (.build/tsync/cmd_off.txt) without -DOMP_PROFILE:
# no timer or counter macros (no OMP_PROFILE, HNB_LT, HARD_BREAKDOWN_PROFILE, HNB_QB_SKIPSTAT, HERMITE_NB_COUNT).
#   ORIG  petar_orig + sdar_orig, nothing new          OFF  petar_all + sdar_all, all new macros off
#   SEC   petar_all + sdar_all + -DAR_TIME_SYNC_SECANT
#   HNB   petar_all + sdar_all + -DHERMITE_NB_Q -DHERMITE_NB_FAR_SKIP -fno-math-errno
#   ALL   petar_all + sdar_all + all of the above
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"; B="$W/.build/comb"
SRC="$W/PeTar/test/stig/hermite_nb/hnb_replay.cxx"
FLAGS="-O3 -Wall -std=c++17 -fopenmp -D PARTICLE_SIMULATOR_THREAD_PARALLEL -DINTRINSIC_X86 -march=core-avx2 -D DIV_FIX -D USE_SIMD -D PROFILE -D FDPS_COMM -D USE_QUAD -D SOFT_PERT -D AR_TTL -D AR_SLOWDOWN_TREE -D AR_SLOWDOWN_TIMESCALE -D CLUSTER_VELOCITY -D HARD_CHECK_ENERGY -D HARD_COUNT_NO_NEIGHBOR -D ADJUST_GROUP_PRINT -D SMOOTH_CM_USING_RECORES -D TIDAL_TENSOR_3RD -D AR_DEBUG_DUMP"
SECF="-DAR_TIME_SYNC_SECANT"; HNBF="-DHERMITE_NB_Q -DHERMITE_NB_FAR_SKIP -fno-math-errno"
bld() {
  local v=$1 t=all f=""
  case $v in
    ORIG) t=orig ;; OFF) ;; SEC) f="$SECF" ;; HNB) f="$HNBF" ;; ALL) f="$SECF $HNBF" ;;
    *) echo "unknown variant $v"; return 1 ;;
  esac
  local cmd="g++ -I$B/petar_$t/src -I$W/FDPS/src -I$B/sdar_$t/src $FLAGS $f -o $B/replay.$v $SRC"
  echo "$cmd" > "$B/replay.$v.cmd"
  eval "$cmd" > "$B/replay.$v.log" 2>&1 || { echo "FAILED $v"; grep -m5 error "$B/replay.$v.log"; return 1; }
  echo "built $v"
}
pids=(); for v in "$@"; do bld "$v" & pids+=($!); done
rc=0; for p in "${pids[@]}"; do wait $p || rc=1; done
exit $rc
