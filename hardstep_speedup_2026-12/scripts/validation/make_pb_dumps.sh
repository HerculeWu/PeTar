#!/usr/bin/env bash
# Validation level 1 (2026-12-05): cluster dumps of a model with primordial binaries (the interrupt model converted to the no-interrupt format by dropping columns 9-12 (radius, dm, time_record, time_interrupt): .build/val/pb_off.input,
# N = 3000 with 450 primordial binaries, .build/stig_tests/taskflow_interrupt_base/ic/base.input), ORIGINAL code.
# A copy of the configured ORIGINAL tree (.build/comb/full/ORIG_off) gets a hook in hard.hpp that dumps every hard
# cluster with at least one group and >= 3 particles at every STIG_PB_EVERY-th tree step (default 8), at most
# STIG_PB_MAX files (default 800), as dump.pb.<step>.<first id>. The repositories are not modified.
#   tools/run.sh -- bash PeTar/test/stig/validation/make_pb_dumps.sh build
#   tools/run.sh -- bash PeTar/test/stig/validation/make_pb_dumps.sh run        (writes .build/val/pbdump)
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"; V="$W/.build/val"; T="$V/pbtree"
case "$1" in
build)
  rm -rf "$T"; cp -r "$W/.build/comb/full/ORIG_off" "$T"
  python3 - "$T/src/hard.hpp" "${STIG_PB_EVERY:-8}" "${STIG_PB_MAX:-800}" <<'PY'
import sys
p, every, mx = sys.argv[1], sys.argv[2], sys.argv[3]
s = open(p).read()
hook = "            hard_dump[ith].backup(ptcl_hard_.getPointer(adr_head), n_ptcl, ptcl_artificial_ptr, n_group, n_member_in_group_ptr, time_origin_, dt, manager->ap_manager.getArtificialParticleN());\n"
assert s.count(hook) == 1
dump = """            {   // [stig validation] dump clusters with groups
                static int stig_ndump = 0;
                const long stig_step = std::lround(time_origin_ / dt);
                if (n_group > 0 && n_ptcl >= 3 && stig_step %% %s == 0) {
                    int stig_k;
#pragma omp atomic capture
                    stig_k = stig_ndump++;
                    if (stig_k < %s) {
                        char stig_f[96];
                        std::snprintf(stig_f, sizeof(stig_f), "dump.pb.%%06ld.%%08lld", stig_step, (long long)ptcl_hard_[adr_head].id);
                        hard_dump[ith].dumpOneCluster(stig_f);
                    }
                }
            }
""" % (every, mx)
open(p, "w").write(s.replace(hook, hook + dump))
PY
  cd "$T"; cmd=$(cat "$W/.build/comb/full/petar.ORIG.off.cmd"); cmd=${cmd/" -o build/petar.omp.avx2.off"/" -o $V/petar.pbdump"}
  eval "$cmd" > "$V/petar.pbdump.log" 2>&1 || { grep -m5 error "$V/petar.pbdump.log"; exit 1; }
  echo "built $V/petar.pbdump" ;;
run)
  D="$V/pbdump"; rm -rf "$D"; mkdir -p "$D"; cd "$D"
  OMP_STACKSIZE=128M "$V/petar.pbdump" -u 1 -b 450 -t ${STIG_PB_T:-0.5} -o 0.25 -w 1 "$V/pb_off.input" > stdout 2> stderr
  echo "dumps: $(ls dump.pb.* | wc -l); input.par.hard: $(ls input.par.hard)" ;;
esac
