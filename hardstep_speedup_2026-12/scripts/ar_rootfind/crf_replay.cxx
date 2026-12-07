// Cluster-dump replay for the AR root-finding test (2026-12-04): runs PeTar's hard step (Hermite + AR) on saved
// cluster states with a chosen end-time variant. Covers AR groups of every member count (3-4 member call states
// were not recorded per call). Measurement only.
// usage: crf_replay <dump dir> <out dir> <variant> [repeat=3] [max dumps=all]
// stdout: STIG_CRF <dump> n_ptcl n_group wall_min_s de hermite_steps ar_steps
// <out dir>/<dump>.state: final states (id, m, x, v) sorted by id; <out dir>/calls.bin: per AR call
//   (dump index, n_particle, trials, regular, short, over, energy, final, bisect, fit_fb, guard, time_miss,
//    npieces, pieces_acc, piece_over, n_capped, kappa_appr)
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
#ifndef STIG_RF_UNMODIFIED
#include "rf_hook.h"
#endif

struct State { long long id; double m, x[3], v[3]; };

int main(int argc, char** argv) {
    if (argc < 4) { std::cerr << "usage: crf_replay <dump dir> <out dir> <variant> [repeat] [max dumps]\n"; return 2; }
    const std::string dir(argv[1]), out(argv[2]);
    const int variant = std::atoi(argv[3]);   // fix test: argv[3] is a stig_rf::configure spec ("4:n", "5:eps:C")
    const int repeat = argc > 4 ? std::atoi(argv[4]) : 3;
    const long max_dumps = argc > 5 ? std::atol(argv[5]) : -1;
#ifndef STIG_RF_UNMODIFIED
    if (stig_rf::configure(argv[3]) < 0) { std::cerr << "bad variant spec\n"; return 2; }
#else
    if (variant != 0) { std::cerr << "unmodified build: variant 0 only\n"; return 2; }
#endif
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
    if (max_dumps > 0 && (long)dumps.size() > max_dumps) dumps.resize(max_dumps);
    if (dumps.empty()) { std::cerr << "no dump.imbh.* in " << dir << "\n"; return 2; }
    FILE* fc = std::fopen((out + "/calls.bin").c_str(), "wb");
    if (!fc) { std::cerr << "cannot write to " << out << "\n"; return 2; }
    double wall_tot = 0;
    for (size_t idump = 0; idump < dumps.size(); idump++) {
        const auto& name = dumps[idump];
        double wall_min = 1e300, de = 0;
        unsigned long long n_h = 0, n_ar = 0;
        HardDump dmp;
        std::vector<State> st;
        for (int r = 0; r < repeat; r++) {
            dmp.readOneCluster((dir + "/" + name).c_str());
#ifndef STIG_RF_UNMODIFIED
            stig_rf::log_on() = (r == repeat - 1);
            stig_rf::log().clear();
#endif
            HardIntegrator hard_int;
            const auto t0 = std::chrono::steady_clock::now();
            hard_int.initial(dmp.ptcl_bk.getPointer(), dmp.n_ptcl, dmp.ptcl_arti_bk.getPointer(), dmp.n_group,
                             dmp.n_member_in_group.getPointer(), &manager, dmp.time_offset);
            auto& ib = hard_int.integrateToTime(dmp.time_end);
            if (ib.status == AR::InterruptStatus::none) hard_int.driftClusterCMRecordGroupCMDataAndWriteBack(dmp.time_end);
            const double w = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            wall_min = std::min(wall_min, w);
            de = hard_int.energy.de;
            n_h = hard_int.h4_int.profile.hermite_single_step_count;
            n_ar = hard_int.h4_int.profile.ar_step_count;
            if (r == repeat - 1) {
                st.resize(dmp.n_ptcl);
                for (int k = 0; k < dmp.n_ptcl; k++) {
                    const auto& q = dmp.ptcl_bk[k];
                    st[k] = State{(long long)q.id, q.mass, {q.pos.x, q.pos.y, q.pos.z}, {q.vel.x, q.vel.y, q.vel.z}};
                }
            }
            hard_int.clear();
        }
#ifndef STIG_RF_UNMODIFIED
        for (const auto& s : stig_rf::log()) {
            const double row[17] = {(double)idump, (double)s.n_particle, (double)s.trials, (double)s.regular, (double)s.short_acc,
                                    (double)s.over_rej, (double)s.energy_rej, (double)s.final_, (double)s.bisect, (double)s.fit_fb,
                                    (double)s.guard, s.time_miss, (double)s.npieces, (double)s.pieces_acc, (double)s.piece_over,
                                    (double)s.n_capped, s.kappa_appr};
            std::fwrite(row, 8, 17, fc);   // fix test: 17 columns (first round: 12)
        }
#endif
        wall_tot += wall_min;
        std::sort(st.begin(), st.end(), [](const State& a, const State& b) { return a.id < b.id; });
        FILE* fo = std::fopen((out + "/" + name + ".state").c_str(), "wb");
        if (!fo) { std::cerr << "cannot write to " << out << "\n"; return 2; }
        std::fwrite(st.data(), sizeof(State), st.size(), fo);
        std::fclose(fo);
        std::printf("STIG_CRF %s %d %d %.6e %.6e %llu %llu\n", name.c_str(), dmp.n_ptcl, dmp.n_group, wall_min, de, n_h, n_ar);
    }
    std::fclose(fc);
    std::fprintf(stderr, "dumps %zu, sum of wall minima %.6f s\n", dumps.size(), wall_tot);
    return 0;
}
