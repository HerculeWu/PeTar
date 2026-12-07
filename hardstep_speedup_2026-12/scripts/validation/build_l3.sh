#!/usr/bin/env bash
# Validation level 3 (2026-12-06): build l3_scatter (binary-single scattering, includes l2_ar.cxx) in the ORIGINAL and
# ALL trees of .build/comb, same flags as build_l2.sh. Workspace root:
#   tools/run.sh -- bash PeTar/test/stig/validation/build_l3.sh
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"; B="$W/.build/comb"; V="$W/.build/val"; mkdir -p "$V"
FL="-O2 -Wall -std=c++17 -march=core-avx2 -D AR_TTL -D AR_SLOWDOWN_TREE -D AR_SLOWDOWN_TIMESCALE -D AR_PROFILE"
for v in ORIG ALL; do
  case $v in ORIG) t=orig; f="" ;; ALL) t=all; f="-DAR_TIME_SYNC_SECANT" ;; esac
  cmd="g++ $FL $f -I$W/PeTar/test/stig/validation -I$B/sdar_$t/src -I$B/sdar_$t/sample/AR -o $V/l3_scatter.$v $W/PeTar/test/stig/validation/l3_scatter.cxx"
  echo "$cmd" > $V/l3_scatter.$v.cmd
  ( eval "$cmd" > $V/l3_scatter.$v.log 2>&1 && echo "built l3_scatter.$v" || { echo "FAILED $v"; grep -m8 error $V/l3_scatter.$v.log; exit 1; } ) &
done
wait
