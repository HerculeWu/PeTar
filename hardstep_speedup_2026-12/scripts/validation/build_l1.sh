#!/usr/bin/env bash
# Validation level 1 (2026-12-05): build l1_force (and l1_adv) in the ORIGINAL and the ALL tree of
# .build/comb (PeTar/test/stig/combined/mk_trees.sh). Run from the workspace root:
#   tools/run.sh -- bash PeTar/test/stig/validation/build_l1.sh
# Flags = those of combined/build_replay.sh (configure output of the standard build without -DOMP_PROFILE).
# hermite_interaction_orig.hpp = the ORIGINAL PeTar hermite_interaction.hpp with the class renamed to
# HermiteInteractionOrig (the shadow reference inside both builds).
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"; B="$W/.build/comb"; V="$W/.build/val"
HERE="$W/PeTar/test/stig/validation"
mkdir -p "$V/inc"
sed 's/HermiteInteraction/HermiteInteractionOrig/g' "$B/petar_orig/src/hermite_interaction.hpp" > "$V/inc/hermite_interaction_orig.hpp"
FLAGS="-O3 -Wall -std=c++17 -fopenmp -D PARTICLE_SIMULATOR_THREAD_PARALLEL -DINTRINSIC_X86 -march=core-avx2 -D DIV_FIX -D USE_SIMD -D PROFILE -D FDPS_COMM -D USE_QUAD -D SOFT_PERT -D AR_TTL -D AR_SLOWDOWN_TREE -D AR_SLOWDOWN_TIMESCALE -D CLUSTER_VELOCITY -D HARD_CHECK_ENERGY -D HARD_COUNT_NO_NEIGHBOR -D ADJUST_GROUP_PRINT -D SMOOTH_CM_USING_RECORES -D TIDAL_TENSOR_3RD -D AR_DEBUG_DUMP"
ALLF="-DAR_TIME_SYNC_SECANT -DHERMITE_NB_Q -DHERMITE_NB_FAR_SKIP -fno-math-errno"
bld() {  # prog variant
  local p=$1 v=$2 t f=""
  case $v in ORIG) t=orig ;; ALL) t=all; f="$ALLF" ;; esac
  local cmd="g++ -I$V/inc -I$B/petar_$t/src -I$W/FDPS/src -I$B/sdar_$t/src $FLAGS $f -o $V/$p.$v $HERE/$p.cxx"
  echo "$cmd" > "$V/$p.$v.cmd"
  eval "$cmd" > "$V/$p.$v.log" 2>&1 || { echo "FAILED $p $v"; grep -m8 -E "error" "$V/$p.$v.log"; return 1; }
  echo "built $p.$v"
}
progs=${PROGS:-l1_force}
pids=(); for p in $progs; do vs="ORIG ALL"; [ $p = l1_adv ] && vs=ALL; for v in $vs; do bld $p $v & pids+=($!); done; done
rc=0; for q in "${pids[@]}"; do wait $q || rc=1; done
exit $rc
