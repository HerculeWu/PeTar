#!/usr/bin/env bash
# Fix test (second round, 2026-12-04): V0, V2, V2-n (n = 2, 3), V2-adaptive (eps 1e-14, 1e-15). One thread.
# Run from the workspace root:  tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_fix.sh <part>
# parts: real | radapt | synth | cluster | longkep | revers | triple | timing   (each under 10 minutes)
#        longkep32 | triple32 <seed> (second pass with 32 / 2 x 16 configurations, after the 8-configuration
#        first pass turned out to be dominated by round-off scatter)
# RF_C = calibrated C of the adaptive variant (needed by the parts that run it)
set -euo pipefail
export OMP_NUM_THREADS=1
B=.build/rootfind_fix; O=$B/out; mkdir -p $O
P=.build/tradeoff/dump_all/input.par.hard
OLD=.build/arcost/runs/arcnt_t4.run1/arc_state.bin
NEW=.build/arcfallback/runs/newseed20261120.run0/arc_state.bin
RIN_NEW=0.0008869487420085
REF=0.00390625            # ds_scale x 1/256, original end-time logic
C=${RF_C:-0}
declare -A SPEC=([v0]=0 [v2]=2 [v2n2]=4:2 [v2n3]=4:3 [va14]=5:1e-14:$C [va15]=5:1e-15:$C)
BASE="v0 v2 v2n2 v2n3"; ADAPT="va14 va15"
case "$1" in
real)
  $B/rf_replay.orig real $P $OLD $O/old_orig.bin 0 1
  $B/rf_replay.orig real $P $NEW $O/new_orig.bin 0 1 $RIN_NEW
  for v in $BASE; do
    $B/rf_replay real $P $OLD $O/old_$v.bin ${SPEC[$v]} 1
    $B/rf_replay real $P $NEW $O/new_$v.bin ${SPEC[$v]} 1 $RIN_NEW
  done
  $B/rf_replay real $P $OLD $O/old_ref.bin 0 $REF
  $B/rf_replay real $P $NEW $O/new_ref.bin 0 $REF $RIN_NEW ;;
radapt)
  for v in $ADAPT; do
    $B/rf_replay real $P $OLD $O/old_$v.bin ${SPEC[$v]} 1
    $B/rf_replay real $P $NEW $O/new_$v.bin ${SPEC[$v]} 1 $RIN_NEW
  done ;;
synth)
  for s in 1 2 3 4; do
    for v in $BASE $ADAPT; do $B/rf_replay synth $P $s $((100+s)) 2000 $O/syn${s}_$v.bin ${SPEC[$v]} 1; done
    $B/rf_replay synth $P $s $((100+s)) 2000 $O/syn${s}_ref.bin 0 $REF
  done ;;
cluster)
  for d in .build/tradeoff/dump_all .build/araccel/dump/d.run0 .build/araccel/dump/p100.run0; do
    n=$(basename $(dirname $d))_$(basename $d)
    for v in ${2:-$BASE $ADAPT}; do mkdir -p $O/crf_${n}_$v; $B/crf_replay $d $O/crf_${n}_$v ${SPEC[$v]} 3 > $O/crf_${n}_$v.txt 2> $O/crf_${n}_$v.err; done
  done ;;
longkep)   # 8 configurations per e, 1e5 calls
  for e in 0.5 0.91 0.99; do
    for v in $BASE $ADAPT; do $B/rf_replay longkep $P $e 3001 8 100000 $O/lk_e${e}_$v.bin ${SPEC[$v]} 1; done
  done ;;
revers)    # 16 configurations per e, 1000 calls forward + 1000 back
  for e in 0.5 0.91 0.99; do
    for v in $BASE $ADAPT; do $B/rf_replay revers $P $e 3002 16 1000 $O/rv_e${e}_$v.bin ${SPEC[$v]} 1; done
    $B/rf_replay revers $P $e 3002 16 1000 $O/rv_e${e}_ref.bin 0 $REF
  done ;;
triple)    # 8 configurations, 1e4 calls; references with ds/16 and ds/256
  for v in $BASE $ADAPT; do $B/rf_replay triple $P 3003 8 10000 $O/tr_$v.bin ${SPEC[$v]} 1; done
  $B/rf_replay triple $P 3003 8 10000 $O/tr_ref16.bin 0 0.0625
  $B/rf_replay triple $P 3003 8 10000 $O/tr_ref.bin 0 $REF ;;
longkep32) # 32 configurations per e, 1e5 calls
  for e in 0.5 0.91 0.99; do
    for v in $BASE $ADAPT; do $B/rf_replay longkep $P $e 3011 32 100000 $O/lk32_e${e}_$v.bin ${SPEC[$v]} 1; done
  done ;;
triple32)  # 16 configurations for seed $2 (run with two seeds), 1e4 calls
  sd=$2
  for v in $BASE $ADAPT; do $B/rf_replay triple $P $sd 16 10000 $O/tr32_${sd}_$v.bin ${SPEC[$v]} 1; done
  $B/rf_replay triple $P $sd 16 10000 $O/tr32_${sd}_ref16.bin 0 0.0625
  $B/rf_replay triple $P $sd 16 10000 $O/tr32_${sd}_ref.bin 0 $REF ;;
timing)    # 3 rounds, variants interleaved
  for r in 1 2 3; do
    for v in orig $BASE $ADAPT; do
      if [ $v = orig ]; then bin=$B/rf_replay.orig; s=0; else bin=$B/rf_replay; s=${SPEC[$v]}; fi
      for set in old new; do
        f=$OLD; extra=""; [ $set = new ] && { f=$NEW; extra=$RIN_NEW; }
        t0=$(date +%s.%N)
        msg=$($bin real $P $f /dev/null $s 1 $extra 2>&1 | tail -1)
        t1=$(date +%s.%N)
        echo "TIMING round=$r variant=$v set=$set wall=$(echo "$t1 - $t0" | bc) $msg"
      done
    done
  done ;;
*) echo "unknown part $1"; exit 2 ;;
esac
