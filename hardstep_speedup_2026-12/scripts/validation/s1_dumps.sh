#!/usr/bin/env bash
# 4c slowdown diagnosis (2026-12-06): dump the IMBH's hard cluster (particle id 1) every 128 tree steps (0.25 time
# units) in the full IMBH benchmark run of each build, so that both builds can be replayed on the cluster states of
# both realisations (the ORIGINAL run and the ALL run). Copies of .build/comb/full/{ORIG,ALL}_off get the hook of
# param_tradeoff/build_dump.sh (the repositories are not modified); same compile command as petar.<v>.off.
#   tools/run.sh -- bash PeTar/test/stig/validation/s1_dumps.sh build
#   bash PeTar/test/stig/validation/s1_dumps.sh run        (two runs through run.sh: t = 18, -o 1 as s1p0)
# Output: .build/val/s1/dump_<v>/ (dump.imbh.<step>, input.par.hard).
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"; S="$W/.build/val/s1"
case "$1" in
build)
  for v in ORIG ALL; do
    T="$S/dumptree_$v"; rm -rf "$T"; cp -r "$W/.build/comb/full/${v}_off" "$T"
    python3 - "$T/src/hard.hpp" <<'PY'
import sys
p = sys.argv[1]; s = open(p).read()
hook = "            hard_dump[ith].backup(ptcl_hard_.getPointer(adr_head), n_ptcl, ptcl_artificial_ptr, n_group, n_member_in_group_ptr, time_origin_, dt, manager->ap_manager.getArtificialParticleN());\n"
assert s.count(hook) == 1
dump = """            {   // [stig validation] dump the IMBH cluster every 128 tree steps
                bool stig_imbh = false;
                for (int q = 0; q < n_ptcl; q++) if (ptcl_hard_[adr_head + q].id == 1) stig_imbh = true;
                const long stig_step = std::lround(time_origin_ / dt);
                if (stig_imbh && stig_step % 128 == 0) {
                    char stig_f[64];
                    std::snprintf(stig_f, sizeof(stig_f), "dump.imbh.%06ld", stig_step);
                    hard_dump[ith].dumpOneCluster(stig_f);
                }
            }
"""
open(p, "w").write(s.replace(hook, hook + dump))
PY
    cmd=$(cat "$W/.build/comb/full/petar.$v.off.cmd"); cmd=${cmd/" -o build/petar.omp.avx2.off"/" -o $S/petar.dump.$v"}
    (cd "$T" && eval "$cmd") > "$S/petar.dump.$v.log" 2>&1 || { grep -m5 error "$S/petar.dump.$v.log"; exit 1; }
    echo "built $S/petar.dump.$v"
  done ;;
run)
  for v in ORIG ALL; do
    d="$S/dump_$v"; rm -rf "$d"; mkdir -p "$d"; cd "$d"
    "$W/tools/run.sh" -- env OMP_STACKSIZE=128M "$S/petar.dump.$v" -u 0 -b 0 -t 18 -o 1 -w 0 "$W/.build/bench03/ic/imbh.input" > stdout 2> stderr
    echo "$v rc=$? dumps $(ls dump.imbh.* | wc -l)"
  done ;;
esac
