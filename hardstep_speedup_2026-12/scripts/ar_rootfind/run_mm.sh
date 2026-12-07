#!/usr/bin/env bash
# Multi-member test of the SDAR secant change (2026-12-04). One thread. Workspace root:
#   tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_mm.sh <part> [args]
set -euo pipefail
export OMP_NUM_THREADS=1
B=.build/tsmm; O=$B/out; mkdir -p $O
P=.build/tradeoff/dump_all/input.par.hard
name() { echo $(basename $(dirname $1))_$(basename $1); }
SETS=".build/tradeoff/dump_all .build/araccel/dump/d.run0 .build/araccel/dump/p100.run0"
case "$1" in
cmp)      # per-call comparison on the cluster dumps, $2 = dump set index 0..2; TS_MM_NMIN=${3:-3}
  d=$(echo $SETS | cut -d' ' -f$(( $2 + 1 ))); n=$(name $d); mkdir -p $O/cmp_$n
  TS_MM_COMPARE=1 TS_MM_NMIN=${3:-3} $B/ts_cluster_replay.mmc $d $O/cmp_$n 1 > $O/cmp_$n.txt 2> $O/cmp_$n.err; tail -3 $O/cmp_$n.err ;;
chain)    # $2 sys $3 e_in $4 e_out $5 nconf $6 ncalls $7 log2L $8 ds_fac $9 tag; env TS_MM_MODE / TS_MM_COMPARE
  $B/mm_replay chain $P $2 $3 $4 $((1000+${#2}*7)) $5 $6 $7 $8 $O/ch_$9.bin ;;
revers)   # $2 sys $3 e_in $4 e_out $5 nconf $6 ncalls $7 log2L $8 tag
  $B/mm_replay revers $P $2 $3 $4 $((2000+${#2}*7)) $5 $6 $7 $O/$8.bin ;;
synth)    # synthetic hierarchical groups: $2 = cmp (per-call, 3 systems x 3 eccentricity pairs x L = 2^-16, 2^-19)
          #   | chain <sys> (1e5 calls x 2 starts, L = 2^-16; V0 / (a) / (b) / (c) and the ds/16 reference) | rev
  E="0.1:0.1 0.5:0.3 0.9:0.3"
  case $2 in
  cmp)   for s in bin two quad; do for e in $E; do for l in 16 19; do
           TS_MM_COMPARE=1 bash $0 chain $s ${e%:*} ${e#*:} 2 5000 -$l 1 cmp_${s}_${e%:*}_${e#*:}_L$l; done; done; done ;;
  chain) for e in $E; do t=${3}_${e%:*}_${e#*:}
           for m in 9 0 1 2; do TS_MM_MODE=$m bash $0 chain $3 ${e%:*} ${e#*:} 2 100000 -16 1 lc_${t}_m$m; done
           TS_MM_MODE=9 bash $0 chain $3 ${e%:*} ${e#*:} 2 100000 -16 0.0625 lc_${t}_ref; done ;;
  chain12) for s in bin quad; do for m in 9 0 1; do   # e_in = 0.9: 12 starts, no reference (energy only)
           TS_MM_MODE=$m $B/mm_replay chain $P $s 0.9 0.3 $((3000+${#s})) 12 100000 -16 1 $O/ch_lc12_${s}_0.9_0.3_m$m.bin; done; done ;;
  rev)   for s in bin two quad; do for e in 0.5:0.3 0.9:0.3; do for m in 9 0 1 2; do
           TS_MM_MODE=$m bash $0 revers $s ${e%:*} ${e#*:} 4 2000 -16 rv_${s}_${e%:*}_${e#*:}_m$m; done; done; done ;;
  esac ;;
final)    # consolidated version (.build/tsmm/final, build_ts.sh with SDAR_PREFIX/TS_B): macro-off dumps and recorded calls,
          # two-member calls with the macro; outputs in $O/final, compared with .build/tsync/out by the caller
  F=$B/final; T=.build/tsync; Q=$O/final; mkdir -p $Q
  for d in $SETS; do n=$(name $d); mkdir -p $Q/tsc_${n}_off; $F/ts_cluster_replay.off $d $Q/tsc_${n}_off 1 > /dev/null 2> $Q/tsc_${n}_off.err; done
  OLD=.build/arcost/runs/arcnt_t4.run1/arc_state.bin; NEW=.build/arcfallback/runs/newseed20261120.run0/arc_state.bin
  $F/rf_replay.off real $P $OLD $Q/old_off.bin 0 1
  RF_TS_OFF=1 $F/rf_replay.on real $P $OLD $Q/old_rtoff.bin 0 1
  $F/rf_replay.on real $P $OLD $Q/old.bin 0 1
  $F/rf_replay.on real $P $NEW $Q/new.bin 0 1 0.0008869487420085
  for s in 1 2 3 4; do $F/rf_replay.on synth $P $s $((100+s)) 2000 $Q/syn$s.bin 0 1; done
  for s in 5 6 7; do $F/rf_replay.on synth $P $s $((200+s)) 4000 $Q/syn$s.bin 0 1; done ;;
timing)   # $2 = round; builds interleaved per dump set: off, on (SDAR working tree), mm modes 0 1 2, final (consolidated)
  for d in $SETS; do
    n=$(name $d)
    for b in off on mm0 mm1 mm2 final; do
      mkdir -p $O/tm_${n}_$b; bin=.build/tsync/ts_cluster_replay.$b; md=0
      case $b in mm*) bin=$B/ts_cluster_replay.mm; md=${b#mm};; final) bin=$B/ts_cluster_replay.final;; esac
      TS_MM_MODE=$md $bin $d $O/tm_${n}_$b 1 > $O/tm$2_${n}_$b.txt 2> $O/tm$2_${n}_$b.err; echo "TIMING round=$2 set=$n build=$b $(head -1 $O/tm$2_${n}_$b.err)"
    done
  done ;;
*) echo "unknown part $1"; exit 2 ;;
esac
