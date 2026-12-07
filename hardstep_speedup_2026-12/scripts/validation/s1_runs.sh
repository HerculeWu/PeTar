#!/usr/bin/env bash
# 4c slowdown diagnosis (2026-12-06): IMBH benchmark full runs with the OMP_PROFILE builds (s1_build_prof.sh), t = 18,
# -o 1, 4 threads: ORIG and ALL unperturbed, and with r_out = R0 (1 + k 1e-13), k = 1, 2, 3 (R0 = the automatic r_out
# printed by PeTar, 0.0088687847713287), i.e. three null realisations per build. Then one thread (STIG_OMP=1), t = 6.
# Run from the workspace root WITHOUT run.sh (run_pilot.sh calls it).
set -u
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"; I=$W/.build/bench03/ic/imbh.input; R0=0.0088687847713287
P="bash $W/PeTar/test/stig/validation/run_pilot.sh"
for k in 0 1 2 3; do
  for v in ORIG ALL; do
    if [ $k = 0 ]; then ex=""; else ex="-r $(python3 -c "print(repr($R0*(1+$k*1e-13)))")"; fi
    $P s1p${k} $v $W/.build/val/s1/petar.prof.$v $I -u 0 -b 0 -t 18 -o 1 -w 0 $ex
  done
done
for v in ORIG ALL; do STIG_OMP=1 $P s1t1 $v $W/.build/val/s1/petar.prof.$v $I -u 0 -b 0 -t 6 -o 1 -w 0; done
