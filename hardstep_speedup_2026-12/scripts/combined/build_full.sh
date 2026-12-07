#!/usr/bin/env bash
# Combined patch (2026-12-05): full PeTar builds for the two-body and interrupt tests (workspace root):
#   tools/run.sh -- bash PeTar/test/stig/combined/build_full.sh <ORIG|ALL> <off|base|bse>
# Configures a copy of .build/comb/petar_<orig|all> (mk_trees.sh) in .build/comb/full/<variant>_<interrupt>/ with
#   ORIG: CXXFLAGS=""  --with-sdar-prefix=.build/comb/sdar_orig
#   ALL : CXXFLAGS="-DAR_TIME_SYNC_SECANT -DHERMITE_NB_Q -DHERMITE_NB_FAR_SKIP -fno-math-errno"  --with-sdar-prefix=.build/comb/sdar_all
# and --with-mpi=no --with-interrupt=<off|base|bse>. Binary: .build/comb/full/petar.<variant>.<interrupt>
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"; B="$W/.build/comb"; F="$B/full"
v=$1; m=$2
case $v in ORIG) t=orig; fl="" ;; ALL) t=all; fl="-DAR_TIME_SYNC_SECANT -DHERMITE_NB_Q -DHERMITE_NB_FAR_SKIP -fno-math-errno" ;; *) exit 2 ;; esac
d="$F/${v}_$m"; mkdir -p "$F"; rm -rf "$d"; cp -r "$B/petar_$t" "$d"; cd "$d"
CXXFLAGS="$fl" ./configure --with-fdps-prefix="$W/FDPS" --with-sdar-prefix="$B/sdar_$t" --with-mpi=no --with-interrupt=$m > configure.log 2>&1 \
  || { echo "configure $v $m FAILED"; tail configure.log; exit 1; }
cp "$W/.build/tsync/get_version.hpp" src/get_version.hpp
[ $m = bse ] && { make bse-interface/libbse.a > make_bse.log 2>&1 || { echo "libbse FAILED"; exit 1; }; }
make build/petar.omp.avx2.$m > make.log 2>&1 || { echo "make $v $m FAILED"; grep -m5 error make.log; exit 1; }
cp build/petar.omp.avx2.$m "$F/petar.$v.$m"
grep -m1 -o "g++ .*main.cc" make.log > "$F/petar.$v.$m.cmd" || true
echo "built $F/petar.$v.$m"
