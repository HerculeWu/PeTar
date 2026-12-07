// Cluster-dump replay for the SDAR secant end-time change (2026-12-04): runs PeTar's hard step (Hermite + AR) on saved
// cluster states, one thread, with the SDAR build it is compiled against (AR_TIME_SYNC_SECANT on or off).
// Build with -DOMP_PROFILE for the AR time (STIG_PROF_TIC/TOC(ar) in HardIntegrator::integrateToTime).
// usage: ts_cluster_replay <dump dir> <out dir> [repeat=1]
// stdout: STIG_TSC <dump> n_ptcl n_group wall_min_s ar_s de hermite_steps ar_steps
// stderr at the end: totals; with the macro the path counts of all AR calls (last repeat)
// <out dir>/<dump>.state: final states (id, m, x, v) sorted by id
// -DTS_MM (multi-member test, built against .build/tsmm/sdar_mm): the dump index is the record tag; <out dir>/mmlog.bin
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <dirent.h>
#include <iostream>
#include <string>
#include <vector>
#include <particle_simulator.hpp>
#include "io.hpp"
#include "hard_assert.hpp"
#include "cluster_list.hpp"
#include "hard.hpp"
#include "soft_ptcl.hpp"
#include "static_variables.hpp"

struct State { long long id; double m, x[3], v[3]; };

int main(int argc, char** argv) {
    if (argc < 3) { std::cerr << "usage: ts_cluster_replay <dump dir> <out dir> [repeat]\n"; return 2; }
    const std::string dir(argv[1]), out(argv[2]);
    const int repeat = argc > 3 ? std::atoi(argv[3]) : 1;
    HardManager manager;
    FILE* fp = std::fopen((dir + "/input.par.hard").c_str(), "r");
    if (!fp) { std::cerr << "cannot open " << dir << "/input.par.hard\n"; return 2; }
    manager.readBinary(fp);
    std::fclose(fp);
#ifdef ADJUST_GROUP_PRINT
    manager.h4_manager.adjust_group_write_flag = false;
#endif
    manager.checkParams();

    std::vector<std::string> dumps;
    if (DIR* d = opendir(dir.c_str())) {
        while (dirent* e = readdir(d)) { std::string n(e->d_name); if (n.rfind("dump.imbh.", 0) == 0) dumps.push_back(n); }
        closedir(d);
    }
    std::sort(dumps.begin(), dumps.end());
    if (dumps.empty()) { std::cerr << "no dump.imbh.* in " << dir << "\n"; return 2; }
    double wall_tot = 0, ar_tot = 0, de_tot = 0;
    unsigned long long nar_tot = 0;
#ifdef AR_TIME_SYNC_SECANT
    AR::TimeSyncSecantCount ts_tot;
#endif
    for (size_t idump = 0; idump < dumps.size(); idump++) {
        const auto& name = dumps[idump];
        double wall_min = 1e300, ar_min = 0, de = 0;
        unsigned long long n_h = 0, n_ar = 0;
        HardDump dmp;
        std::vector<State> st;
#ifdef TS_MM
        AR::tsMmCtl().tag = (long long)idump;
#endif
        for (int r = 0; r < repeat; r++) {
            dmp.readOneCluster((dir + "/" + name).c_str());
#ifdef AR_TIME_SYNC_SECANT
            const AR::TimeSyncSecantCount ts0 = AR::getTimeSyncSecantCountThread();
#endif
#ifdef OMP_PROFILE
            stig::ClusterLoopProfile::split().ar = 0;
#endif
            HardIntegrator hard_int;
            const auto t0 = std::chrono::steady_clock::now();
            hard_int.initial(dmp.ptcl_bk.getPointer(), dmp.n_ptcl, dmp.ptcl_arti_bk.getPointer(), dmp.n_group,
                             dmp.n_member_in_group.getPointer(), &manager, dmp.time_offset);
            auto& ib = hard_int.integrateToTime(dmp.time_end);
            if (ib.status == AR::InterruptStatus::none) hard_int.driftClusterCMRecordGroupCMDataAndWriteBack(dmp.time_end);
            const double w = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (w < wall_min) {
                wall_min = w;
#ifdef OMP_PROFILE
                ar_min = stig::ClusterLoopProfile::split().ar;
#endif
            }
            de = hard_int.energy.de;
            n_h = hard_int.h4_int.profile.hermite_single_step_count;
            n_ar = hard_int.h4_int.profile.ar_step_count;
            if (r == repeat - 1) {
#ifdef AR_TIME_SYNC_SECANT
                AR::TimeSyncSecantCount d = AR::getTimeSyncSecantCountThread();
                d.secant -= ts0.secant; d.fallback_kappa -= ts0.fallback_kappa; d.fallback_energy -= ts0.fallback_energy;
                d.check_skipped -= ts0.check_skipped; d.alt_only -= ts0.alt_only; d.kappa_only -= ts0.kappa_only;
                ts_tot.add(d);
#endif
                st.resize(dmp.n_ptcl);
                for (int k = 0; k < dmp.n_ptcl; k++) {
                    const auto& q = dmp.ptcl_bk[k];
                    st[k] = State{(long long)q.id, q.mass, {q.pos.x, q.pos.y, q.pos.z}, {q.vel.x, q.vel.y, q.vel.z}};
                }
            }
            hard_int.clear();
        }
        wall_tot += wall_min; ar_tot += ar_min; de_tot += std::fabs(de); nar_tot += n_ar;
        std::sort(st.begin(), st.end(), [](const State& a, const State& b) { return a.id < b.id; });
        FILE* fo = std::fopen((out + "/" + name + ".state").c_str(), "wb");
        if (!fo) { std::cerr << "cannot write to " << out << "\n"; return 2; }
        std::fwrite(st.data(), sizeof(State), st.size(), fo);
        std::fclose(fo);
        std::printf("STIG_TSC %s %d %d %.6e %.6e %.6e %llu %llu\n", name.c_str(), dmp.n_ptcl, dmp.n_group, wall_min, ar_min, de, n_h, n_ar);
    }
    std::fprintf(stderr, "dumps %zu wall %.6f ar %.6f sum_abs_de %.6e ar_steps %llu\n", dumps.size(), wall_tot, ar_tot, de_tot, nar_tot);
#ifdef AR_TIME_SYNC_SECANT
    std::fprintf(stderr, "time_sync: secant %llu fallback_kappa %llu fallback_energy %llu check_skipped %llu alt_only %llu kappa_only %llu\n",
                 ts_tot.secant, ts_tot.fallback_kappa, ts_tot.fallback_energy, ts_tot.check_skipped, ts_tot.alt_only, ts_tot.kappa_only);
#endif
#ifdef TS_MM
    { FILE* fl = std::fopen((out + "/mmlog.bin").c_str(), "wb"); auto& L = AR::tsMmLog(); std::fwrite(L.data(), sizeof(L[0]), L.size(), fl); std::fclose(fl);
      std::fprintf(stderr, "mm records %zu\n", L.size()); }
#endif
#ifdef TS_DIAG
    { FILE* fl = std::fopen((out + "/tslog.bin").c_str(), "wb"); auto& L = AR::tsLog(); std::fwrite(L.data(), sizeof(L[0]), L.size(), fl); std::fclose(fl); }
#endif
    return 0;
}
