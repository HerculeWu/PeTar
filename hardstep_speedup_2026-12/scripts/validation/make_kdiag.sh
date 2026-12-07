#!/usr/bin/env bash
# Validation pilots (2026-12-05): diagnostic copy of the no-interrupt build .build/comb/full/<ORIG|ALL>_off with two
# small hooks in hard.hpp (the repositories are not modified):
#  1. HardIntegrator::integrateToTime counts AR calls and their slow-down factors: after sym_int.integrateToTime
#     (whole-cluster AR, 1 call) and after every h4_int.integrateGroupsOneStep (1 call per group, all groups are
#     integrated to the next block time). Counted per call: root slow-down factor > 1, and any binary of the AR binary
#     tree with slow-down factor > 1 (both read at the end of the call). Thread-local counters.
#  2. every STIG_KD_EVERY-th call of driveForMultiClusterImpl (default 64) prints the sums over threads:
#       STIG_SD <time_origin> calls <n> root_gt1 <n> any_gt1 <n>
#     and, in the ALL build, the SDAR secant end-time counters (getTimeSyncSecantCountThread):
#       STIG_TS <time_origin> secant <n> fallback_kappa <n> fallback_energy <n> secant_multi <n> kappa_max <k>
#     ALL only: STIG_KAPPA_MAX=<k> sets the fallback-A threshold (default 0.1 unchanged; another value changes the run).
#   tools/run.sh -- bash PeTar/test/stig/validation/make_kdiag.sh <ORIG|ALL>      (writes .build/val/petar.kdiag.<v>)
set -euo pipefail
W="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"; V="$W/.build/val"; v=${1:-ALL}; T="$V/kdtree_$v"
rm -rf "$T"; cp -r "$W/.build/comb/full/${v}_off" "$T"
python3 - "$T/src/hard.hpp" "${STIG_KD_EVERY:-64}" <<'PY'
import sys
p, every = sys.argv[1], sys.argv[2]
s = open(p).read()
# counters (namespace scope, before the HardIntegrator class)
cls = "class HardIntegrator"
assert s.count(cls) >= 1
cnt = """// [stig validation] AR call counters by slow-down factor
struct StigSdCount { long long calls = 0, root_gt1 = 0, any_gt1 = 0; };
inline StigSdCount& stigSdCountThread() { static thread_local StigSdCount c; return c; }
template <class Tsym> inline void stigSdCountCall(Tsym& _ar) {
    auto& c = stigSdCountThread(); c.calls++;
    auto& bt = _ar.info.binarytree; const int nb = bt.getSize();
    if (nb == 0) return;
    if (_ar.info.getBinaryTreeRoot().slowdown.getSlowDownFactor() > 1.0) c.root_gt1++;
    for (int b = 0; b < nb; b++) if (bt[b].slowdown.getSlowDownFactor() > 1.0) { c.any_gt1++; break; }
}
"""
i = s.index(cls); s = s[:i] + cnt + s[i:]
a1 = "            interrupt_binary = sym_int.integrateToTime(_time_end);\n"
assert s.count(a1) == 1
s = s.replace(a1, a1 + "            stigSdCountCall(sym_int);\n")
a2 = "                interrupt_binary = h4_int.integrateGroupsOneStep();\n"
assert s.count(a2) == 1
s = s.replace(a2, a2 + "                { int* stig_idx = h4_int.getSortDtIndexGroup(); for (int stig_i = 0; stig_i < h4_int.getNGroup(); stig_i++) stigSdCountCall(h4_int.groups[stig_idx[stig_i]]); }\n")
anchor = "        // regist interrupted hard integrator\n"
assert s.count(anchor) == 1
hook = """        {   // [stig validation] print counters
            static long stig_ncall = 0;
#ifdef AR_TIME_SYNC_SECANT
            static bool stig_init = false;
            if (!stig_init) {
                stig_init = true;
                if (const char* e = std::getenv("STIG_KAPPA_MAX")) manager->ar_manager.time_sync_secant.kappa_max = std::atof(e);
            }
#endif
            if (++stig_ncall %% %s == 0) {
                StigSdCount stig_sd;
#ifdef AR_TIME_SYNC_SECANT
                AR::TimeSyncSecantCount stig_sum;
#endif
#pragma omp parallel
                {
#pragma omp critical
                    {
                        auto& c = stigSdCountThread(); stig_sd.calls += c.calls; stig_sd.root_gt1 += c.root_gt1; stig_sd.any_gt1 += c.any_gt1;
#ifdef AR_TIME_SYNC_SECANT
                        stig_sum.add(AR::getTimeSyncSecantCountThread());
#endif
                    }
                }
                std::cerr << std::setprecision(10) << "STIG_SD " << time_origin_ << " calls " << stig_sd.calls << " root_gt1 " << stig_sd.root_gt1 << " any_gt1 " << stig_sd.any_gt1 << std::endl;
#ifdef AR_TIME_SYNC_SECANT
                std::cerr << "STIG_TS " << time_origin_ << " secant " << stig_sum.secant << " fallback_kappa " << stig_sum.fallback_kappa
                          << " fallback_energy " << stig_sum.fallback_energy << " secant_multi " << stig_sum.secant_multi
                          << " kappa_max " << manager->ar_manager.time_sync_secant.kappa_max << std::endl;
#endif
            }
        }
""" % every
s = s.replace(anchor, hook + anchor)
open(p, "w").write(s)
PY
cd "$T"; cmd=$(cat "$W/.build/comb/full/petar.$v.off.cmd"); cmd=${cmd/" -o build/petar.omp.avx2.off"/" -o $V/petar.kdiag.$v"}
eval "$cmd" > "$V/petar.kdiag.$v.log" 2>&1 || { grep -m5 error "$V/petar.kdiag.$v.log"; exit 1; }
echo "built $V/petar.kdiag.$v"
