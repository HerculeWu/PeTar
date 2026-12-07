#!/usr/bin/env bash
# Hermite neighbour force tests (2026-12-04): builds replay tools into .build/hnb (workspace root):
#   tools/run.sh -- bash PeTar/test/stig/hermite_nb/build_hnb.sh <variant>[.bd] ...
# Compile command: .build/tsync/cmd_off.txt without -DOMP_PROFILE, plus -DAR_TIME_SYNC_SECANT (secant on).
# Variant letters (combinable, e.g. CAE): A = -DHERMITE_NB_FAR_SKIP, E = -fno-math-errno,
#   C = SDAR copy .build/hnb/sdar_C (SoA patch), B = SDAR copy .build/hnb/sdar_B (SoA + AVX2 kernel hook)
#   S = -DHERMITE_NB_SCALAR4 (with B), X = -DHERMITE_NB_EXPORT (with B)
#   base = none of them; count = -DHERMITE_NB_COUNT; micro / microA = hnb_micro.cxx without / with option A. Suffix .bd adds -DHARD_BREAKDOWN_PROFILE.
# Extra flags for every build: HNB_EXTRA.
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"; B="$W/.build/hnb"; H="$W/PeTar/test/stig/hermite_nb"
mkdir -p "$B"; cd "$W/PeTar"
c=$(cat "$W/.build/tsync/cmd_off.txt"); t=build/petar.omp.avx2.off
c=${c//-DOMP_PROFILE/}
bld() {  # variant
  local src=hnb_replay.cxx v=$1 f="-DAR_TIME_SYNC_SECANT ${HNB_EXTRA:-}" sdar="../SDAR/src" core=${1%.bd}
  [[ $v == *.bd ]] && f="$f -DHARD_BREAKDOWN_PROFILE"
  case $core in
    base) ;;
    count) f="$f -DHERMITE_NB_COUNT" ;;
    micro) f="$f -DHERMITE_NB_SOA"; src=hnb_micro.cxx ;;
    microA) f="$f -DHERMITE_NB_SOA -DHERMITE_NB_FAR_SKIP"; src=hnb_micro.cxx ;;
    *) [[ $core == *A* ]] && f="$f -DHERMITE_NB_FAR_SKIP"
       [[ $core == *E* ]] && f="$f -fno-math-errno"
       [[ $core == *C* ]] && { sdar="$B/sdar_C/src"; f="$f -DHERMITE_NB_SOA"; }
       [[ $core == *B* ]] && { sdar="$B/sdar_B/src"; f="$f -DHERMITE_NB_SOA -DHERMITE_NB_AVX2"; }
       [[ $core == *S* ]] && f="$f -DHERMITE_NB_SCALAR4"
       [[ $core == *X* ]] && f="$f -DHERMITE_NB_EXPORT" ;;
  esac
  local cc=${c/"-I../SDAR/src"/"-I$sdar"}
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
