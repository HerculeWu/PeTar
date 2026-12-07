// Validation level 2.5 (2026-12-05): real AR groups with 3-4 members from saved cluster dumps (ORIGINAL tree build).
// The saved dumps start with binaries only, so every dump is integrated over its tree step with the ORIGINAL hard
// step, and the AR groups with 3 or 4 members that exist at the end of the step are taken (Hermite groups and
// whole-cluster AR). States: members' positions and (true, not slowed-down) velocities in the group c.m. frame.
// usage: l2_extract <dump dir> <out dir> <max groups>
// Writes <out>/g<k>.txt (lines: m x y z vx vy vz) and prints per group: file, dump, members, call length (= the
// dump's time_end, one tree step), G, slow-down timescale_max and k_ref of the AR manager.
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <dirent.h>
#include <iostream>
#include <map>
#include <string>
#include <vector>
#include <omp.h>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstring>
#include <exception>
#include <fstream>
#include <functional>
#include <iomanip>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <typeinfo>
#include <unordered_map>
#include <x86intrin.h>
#define private public
#include <particle_simulator.hpp>
#include "io.hpp"
#include "hard_assert.hpp"
#include "cluster_list.hpp"
#include "hard.hpp"
#include "soft_ptcl.hpp"
#include "static_variables.hpp"
#undef private
struct G { std::string dump; double dt; std::vector<std::array<double, 7>> p; };
template <class Tg> static void take(std::vector<G>& out, const std::string& name, const double dt, Tg& g) {
    const int n = g.particles.getSize();
    if (n < 3 || n > 4) return;
    G r; r.dump = name; r.dt = dt;
    const bool o = g.particles.isOriginFrame();
    for (int i = 0; i < n; i++) {
        auto& q = g.particles[i];
        std::array<double, 7> a{q.mass, q.pos[0], q.pos[1], q.pos[2], q.vel[0], q.vel[1], q.vel[2]};
        if (!o) for (int d = 0; d < 3; d++) { a[1 + d] += g.particles.cm.pos[d]; a[4 + d] += g.particles.cm.vel[d]; }
        r.p.push_back(a);
    }
    double M = 0, c[6] = {0, 0, 0, 0, 0, 0};
    for (auto& a : r.p) { M += a[0]; for (int d = 0; d < 6; d++) c[d] += a[0] * a[1 + d]; }
    for (auto& a : r.p) for (int d = 0; d < 6; d++) a[1 + d] -= c[d] / M;
    out.push_back(r);
}
int main(int argc, char** argv) {
    if (argc < 4) return 2;
    const std::string dir(argv[1]), out(argv[2]);
    const int maxg = std::atoi(argv[3]);
    HardManager manager;
    FILE* fp = std::fopen((dir + "/input.par.hard").c_str(), "r");
    manager.readBinary(fp); std::fclose(fp);
#ifdef ADJUST_GROUP_PRINT
    manager.h4_manager.adjust_group_write_flag = false;
#endif
    std::vector<std::string> dumps;
    if (DIR* d = opendir(dir.c_str())) { while (dirent* e = readdir(d)) { std::string n(e->d_name); if (n.rfind("dump.", 0) == 0) dumps.push_back(n); } closedir(d); }
    std::sort(dumps.begin(), dumps.end());
    std::vector<G> cand;
    for (auto& name : dumps) {
        HardDump dmp; dmp.readOneCluster((dir + "/" + name).c_str());
        HardIntegrator hi;
        hi.initial(dmp.ptcl_bk.getPointer(), dmp.n_ptcl, dmp.ptcl_arti_bk.getPointer(), dmp.n_group, dmp.n_member_in_group.getPointer(), &manager, dmp.time_offset);
        hi.integrateToTime(dmp.time_end);
        const size_t n0 = cand.size();
        if (hi.use_sym_int) take(cand, name, dmp.time_end, hi.sym_int);
        else for (int k = 0; k < hi.h4_int.index_dt_sorted_group_.getSize() && cand.size() == n0; k++)
            take(cand, name, dmp.time_end, hi.h4_int.groups[hi.h4_int.index_dt_sorted_group_[k]]);   // at most one per dump
        hi.clear();
    }
    std::fprintf(stderr, "dumps %zu with a 3-4 member AR group at the end of the step: %zu\n", dumps.size(), cand.size());
    const int ng = std::min<int>(maxg, cand.size());
    for (int s = 0; s < ng; s++) {
        const G& r = cand[(size_t)s * cand.size() / ng];
        char f[512]; std::snprintf(f, sizeof(f), "%s/g%02d.txt", out.c_str(), s);
        FILE* fo = std::fopen(f, "w");
        for (auto& a : r.p) std::fprintf(fo, "%.17e %.17e %.17e %.17e %.17e %.17e %.17e\n", a[0], a[1], a[2], a[3], a[4], a[5], a[6]);
        std::fclose(fo);
        std::printf("%s %s n %zu dt %.17e G %.6e ts_max %.6e kref %.3e\n", f, r.dump.c_str(), r.p.size(), r.dt,
                    manager.ar_manager.interaction.gravitational_constant, manager.ar_manager.slowdown_timescale_max, manager.ar_manager.slowdown_pert_ratio_ref);
    }
    return 0;
}
