#!/usr/bin/env bash
# Hermite neighbour force diagnosis (2026-12-05): replay builds into .build/hnbd (workspace root):
#   python3 PeTar/test/stig/hermite_nb/mk_sdar_diag.py     (SDAR copies .build/hnbd/sdar_*)
#   tools/run.sh -- bash PeTar/test/stig/hermite_nb/build_diag.sh <variant> ...
# Same compile command as build_hnb.sh (cmd_off without -DOMP_PROFILE, secant on). Every variant has the light
# timers (-DHNB_LT, one rdtsc pair per predictAll / calcAccJerkNBList call) unless it ends in .nolt.
# Suffix .la (before .nolt): -DHNB_LOCAL_ACC, local force accumulator in the single loop (sdar_L and sdar_Q).
#   base   sdar_L                      A    sdar_L + far skip            E: suffix letter adds -fno-math-errno
#   A2     sdar_L, far test before sqrt, far potential = -G m pot_off (no sqrt/div; potential not bitwise)
#   A3     sdar_L, far test before sqrt, far pair adds nothing (potential not bitwise)
#   C      sdar_CL (C of 2026-12-04)   CA   C + far skip                 B   sdar_BL (B of 2026-12-04)
#   Q      sdar_Q, blocks of 4, scalar loop      QA  Q + far skip         QB  sdar_Q + AVX2 kernel
#   QS/QAS/QBS  as Q/QA/QB with -DHNB_Q_STATIC_SKIP (measurement only)
#   mD / mDA    hnb_diag_micro.cxx without / with far skip
#   X      combined A + B + C(Q) (mk_sdar_combined.py, sdar_XL): Q blocks + AVX2 kernel (block-level far skip inside
#          the kernel) + -DHERMITE_NB_FAR_SKIP (per-pair A in the remaining pair functions); XE = with E
#   XS     X with -DHERMITE_NB_SCALAR4 (scalar original arithmetic, kernel summation order)
#   XK     X with -DHNB_QB_SKIPSTAT (counts kernel blocks / far-skip hits; measurement only)
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"; B="$W/.build/hnbd"; H="$W/PeTar/test/stig/hermite_nb"
mkdir -p "$B"; cd "$W/PeTar"
c=$(cat "$W/.build/tsync/cmd_off.txt"); t=build/petar.omp.avx2.off
c=${c//-DOMP_PROFILE/}
bld() {
  local v=$1 src=hnb_replay.cxx f="-DAR_TIME_SYNC_SECANT -DHNB_LT ${HNB_EXTRA:-}" sdar=L core=${1%.nolt}
  [[ $v == *.nolt ]] && f=${f/-DHNB_LT/}
  [[ $core == *.la ]] && { f="$f -DHNB_LOCAL_ACC"; core=${core%.la}; }
  [[ $core == *E ]] && { f="$f -fno-math-errno"; core=${core%E}; }
  case $core in
    base) ;;
    A)  f="$f -DHERMITE_NB_FAR_SKIP" ;;
    A2) f="$f -DHNB_DIAG_FAR=2" ;;
    A3) f="$f -DHNB_DIAG_FAR=3" ;;
    C)  sdar=CL; f="$f -DHERMITE_NB_SOA" ;;
    CA) sdar=CL; f="$f -DHERMITE_NB_SOA -DHERMITE_NB_FAR_SKIP" ;;
    B)  sdar=BL; f="$f -DHERMITE_NB_SOA -DHERMITE_NB_AVX2" ;;
    Q|QS)   sdar=Q; f="$f -DHERMITE_NB_SOA -DHERMITE_NB_Q" ;;
    QA|QAS) sdar=Q; f="$f -DHERMITE_NB_SOA -DHERMITE_NB_Q -DHERMITE_NB_FAR_SKIP" ;;
    QB|QBS) sdar=Q; f="$f -DHERMITE_NB_SOA -DHERMITE_NB_Q -DHERMITE_NB_AVX2" ;;
    X)  sdar=XL; f="$f -DHERMITE_NB_Q -DHERMITE_NB_FAR_SKIP" ;;
    XS) sdar=XL; f="$f -DHERMITE_NB_Q -DHERMITE_NB_FAR_SKIP -DHERMITE_NB_SCALAR4" ;;
    Xn) sdar=XL; f="$f -DHERMITE_NB_Q" ;;   # X without the per-pair A outside the kernel (diagnosis)
    XK) sdar=XL; f="$f -DHERMITE_NB_Q -DHERMITE_NB_FAR_SKIP -DHNB_QB_SKIPSTAT" ;;
    mD)  src=hnb_diag_micro.cxx; f="$f -DHERMITE_NB_SOA" ;;
    mDA) src=hnb_diag_micro.cxx; f="$f -DHERMITE_NB_SOA -DHERMITE_NB_FAR_SKIP" ;;
    *) echo "unknown variant $v"; return 1 ;;
  esac
  [[ $core == Q*S ]] && f="$f -DHNB_Q_STATIC_SKIP"
  local cc=${c/"-I../SDAR/src"/"-I$B/sdar_$sdar/src"}
  cc=${cc/" -o $t ./src/main.cc"/" $f -o $B/hnb.$v $H/$src"}
  echo "$cc" > "$B/hnb.$v.cmd"
  eval "$cc" > "$B/hnb.$v.log" 2>&1 || { echo "FAILED $v"; grep -m5 error "$B/hnb.$v.log"; return 1; }
  echo "built $v"
}
pids=()
for v in "$@"; do bld "$v" & pids+=($!); done
rc=0; for p in "${pids[@]}"; do wait $p || rc=1; done
echo "SDAR $(git -C "$W/SDAR" rev-parse --short HEAD) dirty=$(git -C "$W/SDAR" status --porcelain --untracked-files=no | wc -l), PeTar $(git rev-parse --short HEAD) dirty=$(git status --porcelain --untracked-files=no | wc -l)"
exit $rc
