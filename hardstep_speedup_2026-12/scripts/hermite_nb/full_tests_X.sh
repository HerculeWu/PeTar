#!/usr/bin/env bash
# Combined version (2026-12-05): two-body accuracy and interrupt tests of petar.X / petar.int.*.X, as for B on
# 2026-12-04 (base results in .build/hnb/full from that day; base runs repeated here too).
# Run from the workspace root WITHOUT run.sh around it: every PeTar run goes through tools/run.sh on its own.
#   bash PeTar/test/stig/hermite_nb/full_tests_X.sh twobody|int
cd /vol/aibn165/data1/wwu/projects/petar; B=.build/hnb/full
case "$1" in
twobody) for x in base X; do for e in 0.5 0.9; do echo "twobody $x e=$e"
           tools/run.sh -- python3 PeTar/test/stig/imbh_twobody_accuracy.py --petar $B/petar.$x --out $B/twobodyX_${x}_$e --e $e --modes ar,h0.1 2>&1 | tail -4
         done; done ;;
int)     for m in base bse; do for x in base X; do T=2; [ $m = bse ] && T=1; d=$B/intX/$m.$x; rm -rf $d; mkdir -p $d
           echo "$(date +%T) int $m $x cores: $(ps -eLo psr,pcpu,comm --sort=-pcpu | awk '$1<=3' | grep -v ' ps$' | head -3 | tr '\n' ';')" >> $B/cores.log
           W=$PWD; (cd $d && $W/tools/run.sh -- env OMP_STACKSIZE=128M $W/$B/petar.int.$m.$x -u 1 -b 450 -t $T -o 0.25 -w 1 --detect-interrupt 1 $W/.build/stig_tests/taskflow_interrupt_$m/ic/$m.input > stdout 2> stderr; echo "$m $x rc=$?")
           echo "  mergers $(grep -a -c 'Binary Merge' $d/stderr) $(grep -a 'N_real(glb)' $d/stdout | tail -1 | grep -o 'N_real(glb): [0-9]*') $(grep -a 'Physic:' $d/stdout | tail -1 | cut -c1-60)"
         done; done ;;
esac
