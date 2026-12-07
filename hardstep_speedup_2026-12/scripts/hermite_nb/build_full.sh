#!/usr/bin/env bash
# Hermite neighbour force tests (2026-12-04): full PeTar builds for the two-body and interrupt tests of option B.
#   tools/run.sh -- bash PeTar/test/stig/hermite_nb/build_full.sh <part>     (workspace root)
# part plain: petar.base (SDAR repo, secant on) and petar.B (SDAR copy .build/hnb/sdar_B, AVX2 kernel)
# part int  : interrupt builds petar.int.{base,bse}.{base,B}
# part plainX / intX (2026-12-05): the combined version A + B + C(Q) + E, SDAR copy .build/hnbd/sdar_X
#             (mk_sdar_combined.py): petar.X, petar.int.{base,bse}.X
# PeTar is configured in place (as ar_rootfind/build_ts.sh) and reconfigured for ../SDAR at the end.
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"; B="$W/.build/hnb/full"
cd "$W/PeTar"; mkdir -p "$B"
F0="-DOMP_PROFILE -DAR_TIME_SYNC_SECANT"; FB="$F0 -DHERMITE_NB_SOA -DHERMITE_NB_AVX2"
FX="$F0 -DHERMITE_NB_Q -DHERMITE_NB_FAR_SKIP -fno-math-errno"; SX=../.build/hnbd/sdar_X
conf() {  # name cxxflags interrupt sdar-prefix
    CXXFLAGS="$2" ./configure --with-sdar-prefix=$4 --with-mpi=no --with-interrupt=$3 > "$B/configure_$1.log" 2>&1 || { echo "configure $1 FAILED"; exit 1; }
    cp "$W/.build/tsync/get_version.hpp" src/get_version.hpp
}
case "$1" in
plain) for x in base B; do
         if [ $x = base ]; then conf $x "$F0" off ../SDAR; else conf $x "$FB" off ../.build/hnb/sdar_B; fi
         make -B build/petar.omp.avx2.off > "$B/make_$x.log" 2>&1; cp build/petar.omp.avx2.off "$B/petar.$x"
       done ;;
int)   for m in base bse; do for x in base B; do
         if [ $x = base ]; then conf int_${m}_$x "$F0" $m ../SDAR; else conf int_${m}_$x "$FB" $m ../.build/hnb/sdar_B; fi
         [ $m = bse ] && make bse-interface/libbse.a > "$B/make_bse_$x.log" 2>&1
         make -B build/petar.omp.avx2.$m > "$B/make_int_${m}_$x.log" 2>&1; cp build/petar.omp.avx2.$m "$B/petar.int.$m.$x"
       done; done ;;
plainX) conf X "$FX" off $SX; make -B build/petar.omp.avx2.off > "$B/make_X.log" 2>&1; cp build/petar.omp.avx2.off "$B/petar.X" ;;
intX)  for m in base bse; do
         conf int_${m}_X "$FX" $m $SX
         [ $m = bse ] && make bse-interface/libbse.a > "$B/make_bse_X.log" 2>&1
         make -B build/petar.omp.avx2.$m > "$B/make_int_${m}_X.log" 2>&1; cp build/petar.omp.avx2.$m "$B/petar.int.$m.X"
       done ;;
esac
conf restore "-DOMP_PROFILE" off ../SDAR
ls -la "$B"/petar.*
