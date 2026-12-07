#!/usr/bin/env bash
# Third round (2026-12-04): reversibility, error model, fallback. One thread. Run from the workspace root:
#   tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_rev.sh <part> [args]   (each part under 10 minutes)
# Variants: v0 v2 v2n2 v2n3 va14 va15 (rounds 1-2), v2s / v2s2 (V2s-n: time-symmetric g in the first guess and the
# planned pieces), v2e / v2e2 (V2e-n: whole call in equal-time pieces, symmetric g, at least n pieces)
set -euo pipefail
export OMP_NUM_THREADS=1
B=.build/rootfind_rev; O=$B/out; mkdir -p $O
P=.build/tradeoff/dump_all/input.par.hard
OLD=.build/arcost/runs/arcnt_t4.run1/arc_state.bin
NEW=.build/arcfallback/runs/newseed20261120.run0/arc_state.bin
RIN_NEW=0.0008869487420085
REF=0.00390625            # ds_scale x 1/256, original end-time logic
C=9.849e-06               # calibrated in round 2
declare -A SPEC=([v0]=0 [v2]=2 [v2n2]=4:2 [v2n3]=4:3 [va14]=5:1e-14:$C [va15]=5:1e-15:$C [v2s]=7:1 [v2s2]=7:2 [v2e]=8:1 [v2e2]=8:2)
ALL="v0 v2 v2n2 v2n3 va14 va15 v2s v2s2 v2e v2e2"
MAIN="v0 v2 v2n2 va15 v2s v2s2 v2e v2e2"
case "$1" in
real)      # real recorded calls, all variants (51 columns)
  for v in ${2:-$ALL}; do
    $B/rf_replay real $P $OLD $O/old_$v.bin ${SPEC[$v]} 1
    $B/rf_replay real $P $NEW $O/new_$v.bin ${SPEC[$v]} 1 $RIN_NEW
  done ;;
realnp)    # real calls without perturbers (RF_NOPERT=1), compared with the analytic orbit
  export RF_NOPERT=1
  for v in ${2:-v0 v2 v2n2 va15}; do
    $B/rf_replay real $P $OLD $O/oldnp_$v.bin ${SPEC[$v]} 1
    $B/rf_replay real $P $NEW $O/newnp_$v.bin ${SPEC[$v]} 1 $RIN_NEW
  done ;;
realrev)   # real calls with frozen perturbers: one-call reversibility (every 4th old call, every 4th new call)
  for v in ${2:-$MAIN}; do
    $B/rf_replay realrev $P $OLD $O/rrold_$v.bin ${SPEC[$v]} 1 4
    $B/rf_replay realrev $P $NEW $O/rrnew_$v.bin ${SPEC[$v]} 1 4 $RIN_NEW
  done ;;
revers)    # round-2 reversibility test (runLong, 16 configurations, gt reset every 128 calls): $2 = calls
  n=${2:-1000}
  for e in 0.5 0.91 0.99; do for v in ${3:-$MAIN}; do $B/rf_replay revers $P $e 3002 16 $n $O/rv${n}_e${e}_$v.bin ${SPEC[$v]} 1; done; done ;;
revmirror) # $2 = gtmode (1 carry, 0 reset), $3 = calls, $4 = nconf, $5 = variants
  for e in 0.5 0.91 0.99; do for v in ${5:-$MAIN}; do $B/rf_replay revmirror $P $e 3002 ${4:-16} $3 $O/rm$2_${3}_e${e}_$v.bin ${SPEC[$v]} 1 $2; done; done ;;
percall)   # $2 = e, $3 = variants; 16 configurations x 1024 calls
  for v in ${3:-$MAIN}; do $B/rf_replay percall $P $2 3004 16 1024 $O/pc_e$2_$v.bin ${SPEC[$v]} 1; done ;;
percall128) # $2 = e; 128 configurations x 1024 calls (other seed)
  for v in ${3:-$MAIN}; do $B/rf_replay percall $P $2 3005 128 1024 $O/pc128_e$2_$v.bin ${SPEC[$v]} 1; done ;;
kepsynth)  # Kepler calls with analytic end state (sets 5-7, 4000 calls each)
  for s in 5 6 7; do for v in ${2:-$MAIN}; do $B/rf_replay synth $P $s $((200+s)) 4000 $O/syn${s}_$v.bin ${SPEC[$v]} 1; done; done ;;
synth)     # round-2 synthetic sets 1-4 (2000 calls each)
  for s in 1 2 3 4; do for v in ${2:-$MAIN}; do $B/rf_replay synth $P $s $((100+s)) 2000 $O/syn${s}_$v.bin ${SPEC[$v]} 1; done; done ;;
longkep6)  # $2 = e: 32 configurations (seed of round 2's lk32), 1e6 calls; checkpoints 1e3..1e6
  for v in ${3:-v0 v2n2 va15}; do $B/rf_replay longkep $P $2 3011 32 1000000 $O/lk6_e$2_$v.bin ${SPEC[$v]} 1; done ;;
triple5)   # $2 = seed (3013, 3014 as round 2's tr32): 16 configurations, 1e5 calls; checkpoints 1e3..1e5
  for v in ${3:-v0 v2n2 va15}; do $B/rf_replay triple $P $2 16 100000 $O/tr5_$2_$v.bin ${SPEC[$v]} 1; done ;;
revgrow)   # $2 = calls, $3 = e: round-2 reversibility test with 32 configurations
  for v in ${4:-v0 v2n2 va15}; do $B/rf_replay revers $P $3 3002 32 $2 $O/rvg$2_e$3_$v.bin ${SPEC[$v]} 1; done ;;
timing)    # 3 rounds, variants interleaved, statistics off (RF_STATS=0)
  export RF_STATS=0
  for r in 1 2 3; do
    for v in orig ${2:-v0 v2 v2n2 va15 v2s v2s2 v2e2}; do
      if [ $v = orig ]; then bin=$B/rf_replay.orig; s=0; else bin=$B/rf_replay; s=${SPEC[$v]}; fi
      for set in old new; do
        f=$OLD; extra=""; [ $set = new ] && { f=$NEW; extra=$RIN_NEW; }
        msg=$($bin real $P $f /dev/null $s 1 $extra 2>&1 | tail -1)
        echo "TIMING round=$r variant=$v set=$set $msg"
      done
    done
  done ;;
*) echo "unknown part $1"; exit 2 ;;
esac
