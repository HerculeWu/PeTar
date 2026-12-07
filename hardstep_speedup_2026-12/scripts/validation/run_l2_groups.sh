#!/usr/bin/env bash
# Validation level 2.5 (2026-12-05): 20 real 3-4 member AR groups (l2_extract; .build/val/l2/g20) integrated standalone,
# ORIG and ALL: about 1e4 calls of random length log-uniform in [dt/1024, dt], dt = tree step 2^-9 (mean call
# 0.144 dt, t_end = 2.82), PeTar's slow-down parameters of this benchmark (k_ref 1e-4, timescale_max 2^-6).
# Workspace root: tools/run.sh -- bash PeTar/test/stig/validation/run_l2_groups.sh [seed]   (seed of the call lengths, default 1;
# seeds 2, 3 give the spread of outcomes from the call schedule alone, for chaotic groups)
cd "$(dirname "$0")/../../../.."; G=.build/val/l2/g20; S=${1:-1}; O=.build/val/l2/g20out; [ $S != 1 ] && O=.build/val/l2/g20out_s$S; mkdir -p $O
for f in $G/g*.txt; do b=$(basename $f .txt)
  for v in ORIG ALL; do echo "$b $v"; done
done | xargs -P 4 -L 1 bash -c '.build/val/l2_ar.$1 nbody '$G'/$0.txt 2.82 100 1e-4 0.015625 '$O'/$0.$1.txt 1e-10 1.9073486328125e-06 1.953125e-03 '$S' 2> '$O'/$0.$1.err'
grep -H . $O/*.err | sed "s|$O/||" | cut -c1-200
