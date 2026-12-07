#!/usr/bin/env bash
# Validation level 2 (2026-12-05): build l2_ar in the ORIGINAL (SDAR 910183f) and ALL (SDAR 585ca30 + -DAR_TIME_SYNC_SECANT)
# trees of .build/comb, with SDAR's sample interaction (sample/AR, read only). Workspace root:
#   tools/run.sh -- bash PeTar/test/stig/validation/build_l2.sh
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"; B="$W/.build/comb"; V="$W/.build/val"; mkdir -p "$V"
FL="-O2 -Wall -std=c++17 -march=core-avx2 -D AR_TTL -D AR_SLOWDOWN_TREE -D AR_SLOWDOWN_TIMESCALE -D AR_PROFILE"
for v in ORIG ALL; do
  case $v in ORIG) t=orig; f="" ;; ALL) t=all; f="-DAR_TIME_SYNC_SECANT" ;; esac
  cmd="g++ $FL $f -I$B/sdar_$t/src -I$B/sdar_$t/sample/AR -o $V/l2_ar.$v $W/PeTar/test/stig/validation/l2_ar.cxx"
  echo "$cmd" > $V/l2_ar.$v.cmd
  ( eval "$cmd" > $V/l2_ar.$v.log 2>&1 && echo "built l2_ar.$v" || { echo "FAILED $v"; grep -m8 error $V/l2_ar.$v.log; exit 1; } ) &
done
wait
