#!/usr/bin/env bash
# SDAR secant end-time change (2026-12-04), replay parts. One thread. Run from the workspace root:
#   tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_ts.sh <part>
set -euo pipefail
export OMP_NUM_THREADS=1
B=.build/tsync; O=$B/out; mkdir -p $O
P=.build/tradeoff/dump_all/input.par.hard
OLD=.build/arcost/runs/arcnt_t4.run1/arc_state.bin
NEW=.build/arcfallback/runs/newseed20261120.run0/arc_state.bin
RIN_NEW=0.0008869487420085
case "$1" in
calls)    # test 2: recorded and synthetic calls with the real SDAR code (macro on), seeds as round 3
  $B/rf_replay.on real $P $OLD $O/old.bin 0 1
  $B/rf_replay.on real $P $NEW $O/new.bin 0 1 $RIN_NEW
  for s in 1 2 3 4; do $B/rf_replay.on synth $P $s $((100+s)) 2000 $O/syn$s.bin 0 1; done
  for s in 5 6 7; do $B/rf_replay.on synth $P $s $((200+s)) 4000 $O/syn$s.bin 0 1; done ;;
callsoff) # macro off and macro on with the runtime switch off: must equal round 3's V0 outputs
  $B/rf_replay.off real $P $OLD $O/old_off.bin 0 1
  RF_TS_OFF=1 $B/rf_replay.on real $P $OLD $O/old_rtoff.bin 0 1 ;;
cluster)  # cluster dumps, both builds; $2 = repeat
  for d in .build/tradeoff/dump_all .build/araccel/dump/d.run0 .build/araccel/dump/p100.run0; do
    n=$(basename $(dirname $d))_$(basename $d)
    for b in off on; do mkdir -p $O/tsc_${n}_$b; $B/ts_cluster_replay.$b $d $O/tsc_${n}_$b ${2:-1} > $O/tsc_${n}_$b.txt 2> $O/tsc_${n}_$b.err; tail -2 $O/tsc_${n}_$b.err; done
  done ;;
timing)   # test 4: $2 = round; dump set, builds interleaved, one pass per dump
  for d in .build/tradeoff/dump_all .build/araccel/dump/d.run0 .build/araccel/dump/p100.run0; do
    n=$(basename $(dirname $d))_$(basename $d)
    for b in off on; do mkdir -p $O/tm_${n}_$b; $B/ts_cluster_replay.$b $d $O/tm_${n}_$b 1 > /dev/null 2> $O/tm$2_${n}_$b.err; echo "TIMING round=$2 set=$n build=$b $(head -1 $O/tm$2_${n}_$b.err)"; done
  done ;;
timing4)  # test 4 with the diagnostic copy (.build/tsync/sdar_diag, logging + TS_DIAG_MODE): $2 = round
          # builds: off, on (as approved), m1 (fallback B only for 2 members), m2 (secant only for 2 members)
  for d in .build/tradeoff/dump_all .build/araccel/dump/d.run0 .build/araccel/dump/p100.run0; do
    n=$(basename $(dirname $d))_$(basename $d)
    for b in off on m1 m2; do
      mkdir -p $O/tm_${n}_$b; bin=$B/ts_cluster_replay.$b; md=0
      case $b in m1) bin=$B/ts_cluster_replay.diag; md=1;; m2) bin=$B/ts_cluster_replay.diag; md=2;; esac
      TS_DIAG_MODE=$md $bin $d $O/tm_${n}_$b 1 > $O/tm$2_${n}_$b.txt 2> $O/tm$2_${n}_$b.err; echo "TIMING round=$2 set=$n build=$b $(head -1 $O/tm$2_${n}_$b.err)"
    done
  done ;;
*) echo "unknown part $1"; exit 2 ;;
esac
