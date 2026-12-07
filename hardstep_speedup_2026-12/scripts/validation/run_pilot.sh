#!/usr/bin/env bash
# Validation pilots (2026-12-05). One PeTar run in .build/val/pilot/<case>_<variant>/ through tools/run.sh (10 min cap),
# wall time: "wall" from outside run.sh (includes waiting for the compute slot), "inner" from /usr/bin/time inside
# run.sh (the PeTar process only; missing when the run is killed at the 10 min cap). Run from the workspace root WITHOUT run.sh around it:
#   bash PeTar/test/stig/validation/run_pilot.sh <case> <variant> <binary> <input> [petar options...]
# Output: stdout, stderr, time.txt (wall-clock seconds, exit code).
set -u
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"
c=$1 v=$2 bin=$3 inp=$4; shift 4
d="$W/.build/val/pilot/${c}_$v"; rm -rf "$d"; mkdir -p "$d"; cd "$d"
t0=$(date +%s.%N)
"$W/tools/run.sh" -- /usr/bin/time -o time_inner.txt -f "%e" env OMP_STACKSIZE=128M "$bin" "$@" "$inp" > stdout 2> stderr
rc=$?
t1=$(date +%s.%N)
echo "wall $(echo "$t1 - $t0" | bc) rc $rc inner $(tail -1 time_inner.txt 2>/dev/null || echo none)" > time.txt
echo "$c $v: $(cat time.txt)"
