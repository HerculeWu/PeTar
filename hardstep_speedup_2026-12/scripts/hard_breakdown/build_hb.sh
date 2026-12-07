#!/usr/bin/env bash
# Hard-step time breakdown (2026-12-04): builds the replay tool into .build/hbd (workspace root):
#   tools/run.sh -- bash PeTar/test/stig/hard_breakdown/build_hb.sh
# Compile command: the one recorded by ar_rootfind/build_ts.sh (.build/tsync/cmd_off.txt, plain OpenMP, interrupt off)
# without -DOMP_PROFILE. SDAR: ../SDAR (committed state, AR_TIME_SYNC_SECANT off by default).
#   hb.off.bd / hb.on.bd     secant macro off / on, -DHARD_BREAKDOWN_PROFILE
#   hb.off.nobd / hb.on.nobd secant macro off / on, no breakdown (overhead and bitwise check)
#   hb.off.exact             like hb.off.bd plus -DHARD_BREAKDOWN_EXACT_PAIR (validation of the force-tail estimate)
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"; B="$W/.build/hbd"; H="$W/PeTar/test/stig/hard_breakdown"
mkdir -p "$B"; cd "$W/PeTar"
c=$(cat "$W/.build/tsync/cmd_off.txt"); t=build/petar.omp.avx2.off
c=${c//-DOMP_PROFILE/}
echo "$c" > "$B/cmd_base.txt"
bld() {  # out flags
  eval "${c/" -o $t ./src/main.cc"/" $2 -o $B/$1 $H/hb_replay.cxx"}" > "$B/$1.log" 2>&1 || { grep -m5 error "$B/$1.log"; return 1; }
}
bld hb.off.bd "-DHARD_BREAKDOWN_PROFILE" &
bld hb.on.bd "-DHARD_BREAKDOWN_PROFILE -DAR_TIME_SYNC_SECANT" &
bld hb.off.nobd "" &
bld hb.on.nobd "-DAR_TIME_SYNC_SECANT" &
wait
bld hb.off.exact "-DHARD_BREAKDOWN_PROFILE -DHARD_BREAKDOWN_EXACT_PAIR"
ls -la "$B"/hb.* | grep -v log
echo "SDAR $(git -C "$W/SDAR" rev-parse --short HEAD) dirty=$(git -C "$W/SDAR" status --porcelain --untracked-files=no | wc -l), PeTar $(git rev-parse --short HEAD) dirty=$(git status --porcelain --untracked-files=no | wc -l)"
