#!/usr/bin/env bash
# Validation level 1 (2026-12-05): run l1_force (ORIG and ALL builds, one thread) on the dump sets. Workspace root:
#   tools/run.sh -- bash PeTar/test/stig/validation/run_l1.sh [set ...]
# sets: benchmark old p100 (saved IMBH cluster dumps), pb (primordial-binary model, make_pb_dumps.sh)
# Output: .build/val/l1/<set>/{ORIG,ALL}.{txt,err}, init_<build>.txt
set -euo pipefail
export OMP_NUM_THREADS=1
declare -A DIR=([benchmark]=.build/tradeoff/dump_all [old]=.build/araccel/dump/d.run0 [p100]=.build/araccel/dump/p100.run0 [pb]=.build/val/pbdump)
for s in "${@:-benchmark old p100}"; do
  for s1 in $s; do
    o=.build/val/l1/$s1; mkdir -p $o
    for v in ORIG ALL; do
      echo "$(date +%T) $s1 $v cores: $(ps -eLo psr,pcpu,comm --sort=-pcpu | awk '$1<=3' | grep -v ' ps$' | head -3 | tr '\n' ';')" >> .build/val/cores.log
      .build/val/l1_force.$v ${DIR[$s1]} $o $v > $o/$v.txt 2> $o/$v.err
      cat $o/$v.txt
    done
  done
done
