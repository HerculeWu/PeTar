#!/usr/bin/env bash
# Hermite neighbour force diagnosis (2026-12-05), copy of run_hnb.sh for the .build/hnbd builds. One thread. Workspace root:
#   tools/run.sh -- bash PeTar/test/stig/hermite_nb/run_diag.sh <round> <set|all> <variant> ...
#   round: label (r1..r5 for the timing rounds; the variant order rotates with the round number)
# Logs: .build/hnbd/log/<round>_<set>_<variant>.{txt,err}; final states: .build/hnbd/out/<round>/<set>_<variant>/
set -euo pipefail
export OMP_NUM_THREADS=1
B=.build/hnbd; mkdir -p $B/log $B/out
declare -A DIR=([benchmark]=.build/tradeoff/dump_all [old]=.build/araccel/dump/d.run0 [p100]=.build/araccel/dump/p100.run0)
cores() { ps -eLo psr,pcpu,comm --sort=-pcpu | awk '$1<=3' | grep -v ' ps$' | head -3 | tr '\n' ';'; }
run1() {  # round variant set
  local o=$B/out/$1/$3_$2; mkdir -p $o
  echo "$(date +%T) $1 $2 $3 cores: $(cores)" >> $B/cores.log
  $B/hnb.$2 ${DIR[$3]} $o $3 > $B/log/$1_$3_$2.txt 2> $B/log/$1_$3_$2.err
  echo "$1 $3 $2 $(grep -h "HB_WALL\|HNB_LT" $B/log/$1_$3_$2.err | tr "\n" " ")"
}
r=$1; s=$2; shift 2; V=("$@"); n=${#V[@]}
k0=${r//[!0-9]/}; k0=${k0:-0}
SETS="$s"; [ "$s" = all ] && SETS="benchmark old p100"
for d in $SETS; do
  for ((k=0; k<n; k++)); do run1 $r ${V[$(( (k + k0) % n ))]} $d; done
done
