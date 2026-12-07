#!/usr/bin/env bash
# Hard-step time breakdown (2026-12-04). One thread. Workspace root:
#   tools/run.sh -- bash PeTar/test/stig/hard_breakdown/run_hb.sh round <r>   # r = 1..5: 3 dump sets x 4 builds, interleaved
#   tools/run.sh -- bash PeTar/test/stig/hard_breakdown/run_hb.sh exact       # force-tail validation build, 3 sets once
# Logs: .build/hbd/log/r<r>_<set>_<build>.err (HB_WALL / HBP lines); final states: .build/hbd/out/r<r>/<set>_<build>/
set -euo pipefail
export OMP_NUM_THREADS=1
B=.build/hbd; mkdir -p $B/log $B/out
SETS=".build/tradeoff/dump_all .build/araccel/dump/d.run0 .build/araccel/dump/p100.run0"
name() { case $1 in *dump_all) echo benchmark;; *d.run0) echo old;; *p100.run0) echo p100;; esac; }
cores() { ps -eLo psr,pcpu,comm --sort=-pcpu | awk '$1<=3' | grep -v ' ps$' | head -3 | tr '\n' ';'; }
run1() {  # round build set
  local n; n=$(name $3); local o=$B/out/r$1/${n}_$2; mkdir -p $o
  echo "$(date +%T) r$1 $2 $n cores: $(cores)" >> $B/cores.log
  $B/hb.$2 $3 $o $n > $B/log/r$1_${n}_$2.txt 2> $B/log/r$1_${n}_$2.err
  echo "r$1 $n $2 $(head -1 $B/log/r$1_${n}_$2.err)"
}
case "$1" in
round)
  BUILDS=(off.bd on.bd off.nobd on.nobd)
  for d in $SETS; do
    for k in 0 1 2 3; do run1 $2 ${BUILDS[$(( (k + $2) % 4 ))]} $d; done   # build order rotates with the round
  done ;;
exact)
  for d in $SETS; do run1 x off.exact $d; done ;;
*) echo "unknown part $1"; exit 2 ;;
esac
