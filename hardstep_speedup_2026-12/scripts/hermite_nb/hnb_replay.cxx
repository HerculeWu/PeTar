// Hermite neighbour force tests (2026-12-04), copied from ../hard_breakdown/hb_replay.cxx; additions:
// per-dump energy error (stdout: ... de de_sd epot), -DHERMITE_NB_COUNT pair counts (stderr HNB_COUNT / HNB_HIST).
// Original description: runs PeTar's hard step (HardIntegrator: initial + integrateToTime +
// write back) on saved cluster states, one thread, once per dump, in dump order. Built with or without
// -DHARD_BREAKDOWN_PROFILE (src/hard_breakdown_profile.hpp) and with or without -DAR_TIME_SYNC_SECANT.
// usage: hb_replay <dump dir> <out dir> <tag>
// stdout: one line per dump: STIG_HB <dump> n_ptcl n_group wall_s
// stderr at the end: HB_WALL <tag> dumps wall_s tsc_hz ar_steps hermite_steps; with the profile also the HBP lines
// <out dir>/<dump>.state: final states (id, m, x, v) sorted by id (for the bitwise check)
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <dirent.h>
#include <iostream>
#include <string>
#include <vector>
#include <x86intrin.h>
#include <particle_simulator.hpp>
#include "io.hpp"
#include "hard_assert.hpp"
#include "cluster_list.hpp"
#include "hard.hpp"
#include "soft_ptcl.hpp"
#include "static_variables.hpp"

struct State { long long id; double m, x[3], v[3]; };

int main(int argc, char** argv) {
    if (argc < 4) { std::cerr << "usage: hb_replay <dump dir> <out dir> <tag>\n"; return 2; }
    const std::string dir(argv[1]), out(argv[2]), tag(argv[3]);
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

    const auto c0 = std::chrono::steady_clock::now();
    const unsigned long long r0 = __rdtsc();
    double wall_tot = 0;
    unsigned long long nar_tot = 0, nh_tot = 0;
    for (const auto& name : dumps) {
        HardDump dmp;
        dmp.readOneCluster((dir + "/" + name).c_str());
        HardIntegrator hard_int;
        const auto t0 = std::chrono::steady_clock::now();
#ifdef HARD_BREAKDOWN_PROFILE
        hbp::begin();
#endif
        hard_int.initial(dmp.ptcl_bk.getPointer(), dmp.n_ptcl, dmp.ptcl_arti_bk.getPointer(), dmp.n_group,
                         dmp.n_member_in_group.getPointer(), &manager, dmp.time_offset);
        auto& ib = hard_int.integrateToTime(dmp.time_end);
        if (ib.status == AR::InterruptStatus::none) hard_int.driftClusterCMRecordGroupCMDataAndWriteBack(dmp.time_end);
#ifdef HARD_BREAKDOWN_PROFILE
        hbp::end();
#endif
        const double w = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        wall_tot += w;
        nar_tot += hard_int.h4_int.profile.ar_step_count + (hard_int.use_sym_int ? hard_int.sym_int.profile.step_count : 0);
        nh_tot += hard_int.h4_int.profile.hermite_single_step_count + hard_int.h4_int.profile.hermite_group_step_count;
        const double de = hard_int.energy.de, de_sd = hard_int.energy.de_sd;
        const double epot = hard_int.use_sym_int ? hard_int.sym_int.getEpot() : hard_int.h4_int.getEpot();
        std::vector<State> st(dmp.n_ptcl);
        for (int k = 0; k < dmp.n_ptcl; k++) {
            const auto& q = dmp.ptcl_bk[k];
            st[k] = State{(long long)q.id, q.mass, {q.pos.x, q.pos.y, q.pos.z}, {q.vel.x, q.vel.y, q.vel.z}};
        }
        hard_int.clear();
        std::sort(st.begin(), st.end(), [](const State& a, const State& b) { return a.id < b.id; });
        FILE* fo = std::fopen((out + "/" + name + ".state").c_str(), "wb");
        if (!fo) { std::cerr << "cannot write to " << out << "\n"; return 2; }
        std::fwrite(st.data(), sizeof(State), st.size(), fo);
        std::fclose(fo);
        std::printf("STIG_HB %s %d %d %.6e %.17e %.17e %.17e\n", name.c_str(), dmp.n_ptcl, dmp.n_group, w,
                    de, de_sd, epot);
    }
    const double cw = std::chrono::duration<double>(std::chrono::steady_clock::now() - c0).count();
    const double tsc_hz = (double)(__rdtsc() - r0) / cw;
    std::fprintf(stderr, "HB_WALL %s dumps %zu wall %.6f tsc_hz %.6e ar_steps %llu hermite_steps %llu\n", tag.c_str(),
                 dumps.size(), wall_tot, tsc_hz, nar_tot, nh_tot);
#ifdef HERMITE_NB_COUNT
    hnb::count_print(stderr, tag.c_str());
#endif
#ifdef HARD_BREAKDOWN_PROFILE
    hbp::finalize();
    hbp::print(stderr, tag.c_str());
#endif
    return 0;
}
