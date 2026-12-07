#!/usr/bin/env bash
# Validation level 2.1 (2026-12-05): Kepler random-interval chains, ORIG and ALL, e = 0.9 ... 0.9999, 1e6 calls each.
#   set A: intervals log-uniform in [1e-4, 2] P (as planned); set B: [1e-4, 1e-2] P (most calls take the secant path)
# Workspace root: tools/run.sh -- bash PeTar/test/stig/validation/run_l2_kepler.sh [ncalls]
cd "$(dirname "$0")/../../../.."; O=.build/val/l2/kep; mkdir -p $O; export N=${1:-1000000} O
one() {  # set e variant
  local hi=2; [ $1 = B ] && hi=1e-2
  local t0=$(date +%s.%N)
  .build/val/l2_ar.$3 kepler $2 7 $N 1e-4 $hi $O/$1_$2_$3.txt 2> $O/$1_$2_$3.err
  echo "$1 $2 $3 rc=$? wall $(echo "$(date +%s.%N) - $t0" | bc) s $(cat $O/$1_$2_$3.err)"
}
export -f one
for s in A B; do for e in 0.9 0.99 0.999 0.9999; do for v in ORIG ALL; do echo "$s $e $v"; done; done; done | xargs -P 4 -L 1 bash -c 'one $0 $1 $2' | sort
