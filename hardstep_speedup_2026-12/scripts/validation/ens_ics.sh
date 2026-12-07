#!/usr/bin/env bash
# Validation level 4 ensembles (2026-12-06): initial conditions, one per index i (seed 20261206 + i), written to
# .build/val/ens/ic/<set>/<i>/. Run from the workspace root: tools/run.sh -- bash PeTar/test/stig/validation/ens_ics.sh
#   4d: N = 3000, King W0 = 7, r_h = 0.3 pc, Kroupa IMF, 30 % of the stars in binaries (450), Z = 0.001, units Msun/pc/Myr,
#       base interrupt columns with stellar radius 2e-6 pc (recipe of run_taskflow_interrupt_identity.sh); i = 0..49
#   4b: N = 4000 Plummer, Kroupa 0.08-0.5-100 (slopes 1.3 / 2.3), 40 % of the stars in binaries (800 pairs), a log-uniform
#       1e-4 to 1e-2 pc for all primaries (-d 3, -E 0), thermal e, r_h = 0.8 pc, N-body units, no SE columns; i = 0..29
#   4c: IMBH benchmark ICs (imbh_king_ic.py: N = 1e4 equal mass King W0 = 7 + IMBH 1.5 %, Q = 0.5); i = 0..29
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"; E="$W/.build/val/ens/ic"; MC="$W/.build/mcluster/mcluster_sse"
INIT="$W/PeTar/tools/initdata.sh"
one4d() { local i=$1 d="$E/4d/$1"; mkdir -p "$d"; cd "$d"
  "$MC" -N 3000 -R 0.3 -P 1 -W 7 -f 1 -b 0.3 -C 5 -u 1 -Z 0.001 -s $((20261206 + i)) -o mc > mcluster.log 2>&1
  bash "$INIT" -s base -R 2e-6 -v kms2pcmyr -f base.input mc.dat.10 > initdata.log; }
one4b() { local i=$1 d="$E/4b/$1"; mkdir -p "$d"; cd "$d"
  "$MC" -N 4000 -P 0 -f 2 -m 0.08 -m 0.5 -m 100 -a -1.3 -a -2.3 -b 0.4 -d 3 -k 1e-4 -k 1e-2 -E 0 -R 0.8 -u 0 -C 5 -s $((20261206 + i)) -o pb > mcluster.log 2>&1
  bash "$INIT" -f pb.input2 pb.dat.10 > initdata.log; }
one4c() { local i=$1 d="$E/4c/$1"; mkdir -p "$d"
  python3 "$W/PeTar/test/stig/imbh_king_ic.py" --seed $((20261206 + i)) --out "$d" > "$d/ic.log" 2>&1; }
export -f one4d one4b one4c; export E MC INIT W
seq 0 49 | xargs -P 4 -I{} bash -c 'one4d {}'
seq 0 29 | xargs -P 4 -I{} bash -c 'one4b {}'
seq 0 29 | xargs -P 4 -I{} bash -c 'one4c {}'
echo "4d: $(ls $E/4d/*/base.input | wc -l)  4b: $(ls $E/4b/*/pb.input2 | wc -l)  4c: $(ls $E/4c/*/imbh.input | wc -l)"
