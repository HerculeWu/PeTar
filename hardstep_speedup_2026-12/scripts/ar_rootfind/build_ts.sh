#!/usr/bin/env bash
# SDAR secant end-time change (2026-12-04): builds against the SDAR working tree into .build/tsync (workspace root):
#   tools/run.sh -- bash PeTar/test/stig/ar_rootfind/build_ts.sh <part>
# off   : PeTar plain OpenMP, interrupt off, macro off (petar.off), replay tools without the macro
# on    : same with -DAR_TIME_SYNC_SECANT (petar.on), replay tools with the macro
# int   : interrupt builds base / bse with the macro (petar.int.base.on, petar.int.bse.on)
# Multi-member test (2026-12-04): SDAR_PREFIX (default ../SDAR, relative to PeTar) and TS_B (default .build/tsync) build
# against another SDAR copy into another folder, e.g. SDAR_PREFIX=../.build/tsmm/sdar_final TS_B=.build/tsmm/final
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"; B="$W/${TS_B:-.build/tsync}"; SP="${SDAR_PREFIX:-../SDAR}"; H="$W/PeTar/test/stig/ar_rootfind"
cd "$W/PeTar"; mkdir -p "$B"; [ -f "$B/get_version.hpp" ] || cp "$W/.build/tsync/get_version.hpp" "$B/"
conf() {  # name cxxflags interrupt
    CXXFLAGS="$2" ./configure --with-sdar-prefix=$SP --with-mpi=no --with-interrupt=$3 > "$B/configure_$1.log" 2>&1 || { echo "configure $1 FAILED"; exit 1; }
    cp "$B/get_version.hpp" src/get_version.hpp
}
tools() {  # suffix extra-flags
    local t=build/petar.omp.avx2.off
    local c; c=$(make -n -B $t | grep -E "^(g\+\+|mpicxx|c\+\+).* -o $t ./src/main.cc" | head -1)
    c=${c//-D HARD_DUMP/}; c=${c//-DHARD_DUMP/}
    echo "$c" > "$B/cmd_$1.txt"
    eval "${c/" -o $t ./src/main.cc"/" $2 -o $B/ts_cluster_replay.$1 $H/ts_cluster_replay.cxx"}" > "$B/tsc_$1.log" 2>&1 || { grep -m5 error "$B/tsc_$1.log"; exit 1; } &
    local c2=${c/"-I$SP/src"/"-I$SP/src -I$H"}
    eval "${c2/" -o $t ./src/main.cc"/" -DSTIG_RF_UNMODIFIED -DSTIG_RF_ROUND3 $2 -o $B/rf_replay.$1 $H/rf_replay.cxx"}" > "$B/rf_$1.log" 2>&1 || { grep -m5 error "$B/rf_$1.log"; exit 1; } &
    wait
}
case "$1" in
off) conf off "-DOMP_PROFILE" off; make -B build/petar.omp.avx2.off > "$B/make_off.log" 2>&1; cp build/petar.omp.avx2.off "$B/petar.off"; tools off "" ;;
on)  conf on "-DOMP_PROFILE -DAR_TIME_SYNC_SECANT" off; make -B build/petar.omp.avx2.off > "$B/make_on.log" 2>&1; cp build/petar.omp.avx2.off "$B/petar.on"
     conf off "-DOMP_PROFILE" off; tools on "-DAR_TIME_SYNC_SECANT" ;;
int) for m in base bse; do
       conf int_$m "-DOMP_PROFILE -DAR_TIME_SYNC_SECANT" $m
       [ $m = bse ] && make bse-interface/libbse.a > "$B/make_bse.log" 2>&1
       make -B build/petar.omp.avx2.$m > "$B/make_int_$m.log" 2>&1; cp build/petar.omp.avx2.$m "$B/petar.int.$m.on"
     done
     conf off "-DOMP_PROFILE" off ;;
esac
[ "$SP" = ../SDAR ] || { SP=../SDAR; conf restore "-DOMP_PROFILE" off; }   # leave PeTar configured for ../SDAR
ls -la "$B"/petar.* "$B"/*replay.* 2>/dev/null | grep -v log
echo "SDAR ${SDAR_PREFIX:-../SDAR} ($(git -C "$W/SDAR" rev-parse --short HEAD) + working tree for ../SDAR), PeTar $(git rev-parse --short HEAD)"
