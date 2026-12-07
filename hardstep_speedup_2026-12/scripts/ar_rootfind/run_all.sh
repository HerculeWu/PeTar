#!/usr/bin/env bash
# All replays of the root-finding test, one thread. Run from the workspace root:
#   tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_all.sh <part>
# parts: real | synth | drift | cluster | timing   (each well under 10 minutes)
set -euo pipefail
export OMP_NUM_THREADS=1
B=.build/rootfind; O=$B/out; mkdir -p $O
P=.build/tradeoff/dump_all/input.par.hard            # AR parameters of the IMBH benchmark (same tree step for both seeds)
OLD=.build/arcost/runs/arcnt_t4.run1/arc_state.bin
NEW=.build/arcfallback/runs/newseed20261120.run0/arc_state.bin
RIN_NEW=0.0008869487420085
REF=0.00390625                                       # reference: ds_scale x 1/256 (forces ~50+ regular steps per call), original end-time logic
case "$1" in
real)
  $B/rf_replay.orig real $P $OLD $O/old_orig.bin 0 1
  $B/rf_replay.orig real $P $NEW $O/new_orig.bin 0 1 $RIN_NEW
  for v in 0 1 2 3; do
    $B/rf_replay real $P $OLD $O/old_v$v.bin $v 1
    $B/rf_replay real $P $NEW $O/new_v$v.bin $v 1 $RIN_NEW
  done
  $B/rf_replay real $P $OLD $O/old_ref.bin 0 $REF
  $B/rf_replay real $P $NEW $O/new_ref.bin 0 $REF $RIN_NEW ;;
synth)
  for s in 1 2 3 4; do
    for v in 0 1 2 3; do $B/rf_replay synth $P $s $((100+s)) 2000 $O/syn${s}_v$v.bin $v 1; done
    $B/rf_replay synth $P $s $((100+s)) 2000 $O/syn${s}_ref.bin 0 $REF
  done ;;
drift)
  for v in 0 1 2 3; do $B/rf_replay drift $P 2091 64 1000 $O/drift_v$v.bin $v 1; done
  $B/rf_replay drift $P 2091 64 1000 $O/drift_ref.bin 0 $REF ;;
cluster)
  for d in .build/tradeoff/dump_all .build/araccel/dump/d.run0 .build/araccel/dump/p100.run0; do
    n=$(basename $(dirname $d))_$(basename $d)
    mkdir -p $O/crf_${n}_orig; $B/crf_replay.orig $d $O/crf_${n}_orig 0 3 > $O/crf_${n}_orig.txt 2> $O/crf_${n}_orig.err
    for v in 0 1 2 3; do mkdir -p $O/crf_${n}_v$v; $B/crf_replay $d $O/crf_${n}_v$v $v 3 > $O/crf_${n}_v$v.txt 2> $O/crf_${n}_v$v.err; done
  done ;;
timing)
  # 3 rounds, variants interleaved; time = sum over calls of the time inside integrateToTime, and the process wall time
  for r in 1 2 3; do
    for v in orig 1 2 3; do
      if [ $v = orig ]; then bin=$B/rf_replay.orig; vv=0; else bin=$B/rf_replay; vv=$v; fi
      for set in old new; do
        f=$OLD; extra=""; [ $set = new ] && { f=$NEW; extra=$RIN_NEW; }
        t0=$(date +%s.%N)
        msg=$($bin real $P $f /dev/null $vv 1 $extra 2>&1 | tail -1)
        t1=$(date +%s.%N)
        echo "TIMING round=$r variant=$v set=$set wall=$(echo "$t1 - $t0" | bc) $msg"
      done
    done
  done ;;
*) echo "unknown part $1"; exit 2 ;;
esac
