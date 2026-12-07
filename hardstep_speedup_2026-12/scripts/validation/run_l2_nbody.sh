#!/usr/bin/env bash
# Validation level 2.2-2.4 (2026-12-05): Kozai triple (slow-down on / off), binary-binary flyby, Pythagorean problem,
# ORIG and ALL. Calls of random length (log-uniform) so that part of the calls take the secant path (fallback A sends
# calls with dt x omega_max > 0.1 to the original logic). Workspace root:
#   python3 PeTar/test/stig/validation/l2_ics.py
#   tools/run.sh -- bash PeTar/test/stig/validation/run_l2_nbody.sh <case ...>      cases: kozai flyby pyth
cd "$(dirname "$0")/../../../.."; O=.build/val/l2/nb; I=.build/val/l2/ic; mkdir -p $O
one() {  # name variant args...
  local n=$1 v=$2; shift 2; local t0=$(date +%s.%N)
  .build/val/l2_ar.$v nbody "$@" > /dev/null 2> $O/$n.$v.err
  echo "$n $v rc=$? wall $(echo "$(date +%s.%N) - $t0" | bc) s | $(tr '\n' ' ' < $O/$n.$v.err)"
}
for c in "$@"; do
  for v in ORIG ALL; do
    case $c in
      # kappa_max ~ 52: timescale_max = 52 P_in = 52 x 1.97e-4; reference: slow-down off
      kozai) one kozai_sd $v $I/kozai.txt 180 3600 1e-6 0.01025 $O/kozai_sd.$v.txt 1e-10 1e-7 1e-2 1 &
             one kozai_nosd $v $I/kozai.txt 180 3600 1e-6 0 $O/kozai_nosd.$v.txt 1e-10 1e-7 1e-2 1 & ;;
      # kappa_in1 limited to ~1e3 (paper: timescale criterion c = 0.1): timescale_max = 1e3 P_in1
      flyby) one flyby_sd $v $I/flyby.txt 4 4000 1e-6 0.197 $O/flyby_sd.$v.txt 1e-10 1e-8 1e-3 1 &
             one flyby_nosd $v $I/flyby.txt 4 4000 1e-6 0 $O/flyby_nosd.$v.txt 1e-10 1e-8 1e-3 1 & ;;
      pyth)  one pyth $v $I/pyth.txt 100 10000 1e-6 0 $O/pyth.$v.txt 1e-10 1e-6 1e-1 1 & ;;
    esac
  done
done
wait
