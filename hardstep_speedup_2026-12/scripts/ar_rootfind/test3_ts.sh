#!/usr/bin/env bash
# SDAR secant end-time change (2026-12-04), test 3 (macro on). Run from the workspace root WITHOUT run.sh around it:
# every PeTar run below goes through tools/run.sh on its own (bench_imbh_king.py calls run.sh itself).
cd /vol/aibn165/data1/wwu/projects/petar; B=${TS_B:-.build/tsync};   # TS_B: other build folder (multi-member test: .build/tsmm/final)
 A=.build/araccel; I=.build/bench03/ic
chk(){ ps -eLo psr,pcpu,comm --sort=-pcpu | awk '$1<=3' | grep -v ' ps$' | head -3 | tr '\n' ';' >> $B/cores.log; echo " $1" >> $B/cores.log; }
b(){ chk "$4"; python3 PeTar/test/stig/bench_imbh_king.py run --petar $B/$1 --input $2 --t-end 18 --out $B/$3 --tag $4 >/dev/null 2>$B/err.$3.$4 || { echo "FAILED $3 $4"; return; }
     d=$(ls -d $B/$3/$4.run* | tail -1); echo "$3 $4 $(grep -ao ' hard_wall=[^ ]*\|dom_ar=[^ ]*' $d/stderr | tr '\n' ' ') steps $(grep -a AR_step_sum -A1 $d/stdout | tail -1 | awk '{print $7}') err $(grep -a Physic: $d/stdout | tail -1 | awk '{print $4}')"; }
case "$1" in
acc)  for x in off on; do for e in 0.5 0.9; do echo "twobody $x e=$e"; tools/run.sh -- python3 PeTar/test/stig/imbh_twobody_accuracy.py --petar $B/petar.$x --out $B/twobody_${x}_$e --e $e --modes ar 2>&1 | tail -3; done; done ;;
int)  for m in base bse; do T=2; [ $m = bse ] && T=1; d=$B/int/$m.on.1; rm -rf $d; mkdir -p $d
        W=$PWD; (cd $d && $W/tools/run.sh -- env OMP_STACKSIZE=128M $W/$B/petar.int.$m.on -u 1 -b 450 -t $T -o 0.25 -w 1 --detect-interrupt 1 $W/.build/stig_tests/taskflow_interrupt_$m/ic/$m.input > stdout 2> stderr; echo "$m on rc=$?")
        echo "  mergers $(grep -a -c 'Binary Merge' $d/stderr)"; grep -a 'Physic:' $d/stdout | tail -1 | cut -c1-60; grep -a 'N_real(glb)' $d/stdout | tail -1 | grep -o 'N_real(glb): [0-9]*'
      done ;;
imbh) b petar.on $I/imbh.input imbh std; for k in p100 p5000 q300 q1500 q4000 q7000; do b petar.on $A/ic/$k.input imbh $k; done ;;
twin) for k in 1 2 3; do b petar.off $I/twin.input twin off; b petar.on $I/twin.input twin on; done ;;
imbhstd) for k in 1 2; do b petar.off $I/imbh.input imbhstd off; b petar.on $I/imbh.input imbhstd on; done ;;
esac
