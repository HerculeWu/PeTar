#!/usr/bin/env bash
# Multi-member test of the SDAR secant change (2026-12-04): builds against the diagnostic copy .build/tsmm/sdar_mm
# (SDAR working tree + per-call comparison and candidate switch TS_MM_MODE; not part of the change). Workspace root:
#   tools/run.sh -- bash PeTar/test/stig/ar_rootfind/build_mm.sh [sdar_src_dir out_suffix]
# Uses the PeTar compile command recorded by build_ts.sh (.build/tsync/cmd_off.txt: -DOMP_PROFILE, interrupt off).
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"; B="$W/.build/tsmm"; H="$W/PeTar/test/stig/ar_rootfind"
SRC="${1:-$B/sdar_mm/src}"; SUF="${2:-mm}"
cd "$W/PeTar"
c=$(cat "$W/.build/tsync/cmd_off.txt"); t=build/petar.omp.avx2.off
c=${c/"-I../SDAR/src"/"-I$SRC"}
bld() {  # out source flags
  eval "${c/" -o $t ./src/main.cc"/" -DAR_TIME_SYNC_SECANT $3 -o $B/$1 $2"}" > "$B/$1.log" 2>&1 || { grep -m5 error "$B/$1.log"; return 1; }
}
bld ts_cluster_replay.$SUF $H/ts_cluster_replay.cxx "" &
[ "$SUF" = mm ] && { bld ts_cluster_replay.mmc $H/ts_cluster_replay.cxx "-DTS_MM" & bld mm_replay $H/mm_replay.cxx "" & }
wait
ls -la $B/ts_cluster_replay.* $B/mm_replay 2>/dev/null | grep -v log
