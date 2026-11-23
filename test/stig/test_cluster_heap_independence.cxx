// Regression test: one hard-cluster integration must not depend on leftover heap contents.
//
// Food: .scratch/hard-step-taskflow/issues/06-openmp-run-to-run-nondeterminism.md
//
// Fixed in SDAR f176374 (ticket 07): Neighbor() now initialises r_min_mass. This test guards that.
// Bug: H4::Neighbor::r_min_mass (SDAR) was never initialised, but checkAndAddNeighborSingle/Group
// read it in the first "mass-weighted nearest neighbour" comparison after every reset
// (r_min_sq = NUMERIC_FLOAT_MAX). The neighbour array is allocated fresh in
// HermiteIntegrator::reserveIntegratorMem() for every cluster, so r_min_mass holds whatever the
// recycled heap chunk held. NaN-like bytes reject the first neighbour and change the group and
// time-step decisions. In the OpenMP build the heap history depends on the thread schedule, so
// runs differed from each other.
//
// The test replays a recorded IMBH cluster (data/det06_imbh_cluster.dump, taken from a run in
// which it went down both branches) with every operator-new allocation pre-filled with 0x00 and
// then with 0xff, and requires bitwise-identical particle output.
//
// usage: test_cluster_heap_independence <data dir>      exit 0 = pass, 1 = fail
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <new>
#include <string>
#include <particle_simulator.hpp>
#include "io.hpp"
#include "hard_assert.hpp"
#include "cluster_list.hpp"
#include "hard.hpp"
#include "soft_ptcl.hpp"
#include "static_variables.hpp"

static int g_fill = -1;  // byte written into every new allocation; -1 = leave as is

static void* fillAlloc(std::size_t n) {
    void* p = std::malloc(n ? n : 1);
    if (!p) throw std::bad_alloc();
    if (g_fill >= 0) std::memset(p, g_fill, n);
    return p;
}
void* operator new(std::size_t n) { return fillAlloc(n); }
void* operator new[](std::size_t n) { return fillAlloc(n); }
void operator delete(void* p) noexcept { std::free(p); }
void operator delete[](void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }
void operator delete[](void* p, std::size_t) noexcept { std::free(p); }

static unsigned long long fnv(const void* p, std::size_t n, unsigned long long h) {
    const unsigned char* c = (const unsigned char*)p;
    for (std::size_t k = 0; k < n; k++) { h ^= c[k]; h *= 1099511628211ULL; }
    return h;
}

//! integrate the dumped cluster once with a fresh integrator; hash pos, vel, mass, id
static unsigned long long integrateDump(const std::string& fdump, HardManager& manager) {
    HardDump d;
    d.readOneCluster(fdump.c_str());
    HardIntegrator hard_int;
    hard_int.initial(d.ptcl_bk.getPointer(), d.n_ptcl, d.ptcl_arti_bk.getPointer(), d.n_group,
                     d.n_member_in_group.getPointer(), &manager, d.time_offset);
    auto& ib = hard_int.integrateToTime(d.time_end);
    if (ib.status == AR::InterruptStatus::none) hard_int.driftClusterCMRecordGroupCMDataAndWriteBack(d.time_end);
    unsigned long long h = 1469598103934665603ULL;
    for (int k = 0; k < d.n_ptcl; k++) {
        const auto& q = d.ptcl_bk[k];
        h = fnv(&q.pos, sizeof(q.pos), h);
        h = fnv(&q.vel, sizeof(q.vel), h);
        h = fnv(&q.mass, sizeof(q.mass), h);
        h = fnv(&q.id, sizeof(q.id), h);
    }
    hard_int.clear();
    return h;
}

int main(int argc, char** argv) {
    if (argc < 2) { std::cerr << "usage: test_cluster_heap_independence <data dir>\n"; return 2; }
    const std::string dir(argv[1]);
    HardManager manager;
    FILE* fp = std::fopen((dir + "/det06_input.par.hard").c_str(), "r");
    if (!fp) { std::cerr << "cannot open " << dir << "/det06_input.par.hard\n"; return 2; }
    manager.readBinary(fp);
    std::fclose(fp);
#ifdef ADJUST_GROUP_PRINT
    manager.h4_manager.adjust_group_write_flag = false;
#endif
    manager.checkParams();

    const std::string fdump = dir + "/det06_imbh_cluster.dump";
    g_fill = 0x00;
    const unsigned long long h_zero = integrateDump(fdump, manager);
    g_fill = 0xff;
    const unsigned long long h_ones = integrateDump(fdump, manager);
    g_fill = -1;

    std::cout << std::hex << "heap 0x00: " << h_zero << "  heap 0xff: " << h_ones << std::dec << "\n";
    if (h_zero != h_ones) {
        std::cout << "FAIL: cluster integration depends on uninitialised heap memory\n";
        return 1;
    }
    std::cout << "PASS\n";
    return 0;
}
