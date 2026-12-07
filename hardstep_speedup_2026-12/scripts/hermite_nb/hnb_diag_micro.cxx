// Hermite neighbour force diagnosis (2026-12-05): microbenchmark of whole single-j loops (pair force + neighbour
// bookkeeping) on the exported j lists of the replay (export format of hnb_micro.cxx).
// usage: hnb_diag_micro <export file> <repeats per list> [stride: use every stride-th list]
// Built by build_diag.sh as mD (no far skip) and mDA (-DHERMITE_NB_FAR_SKIP: C/Q pair functions with option A).
//
// Layouts (data of one list in L1, as in the replay):
//   AoS  as the original SDAR loop: list -> particle index, pred_ record of 152 B (same field offsets as
//        PtclHard), particles[j].mass from a 224 B record, neighbors[j] crit / flag from an 88 B record
//   SoA  option C (16 separate arrays), Q = blocks of 4 (hermite_nb_q.hpp), B / QB = AVX2 kernels
// Loops: aos<F> = copy of HermiteInteraction::calcAccJerkPairSingleSingle with far mode F
//   (0 no skip, 1 option A, 2 far test before sqrt and potential without sqrt/div, 3 far pair does nothing,
//    4 every pair returns after r^2 = loop + loads + r^2 + bookkeeping floor).
//   Bookkeeping on/off: copy of Neighbor::checkAndAddNeighborSingle.
// i particle per repetition: "fixed" = the exported i in every repetition (the branch predictor can learn the
//   pattern of the list), "rot" = repetition r uses list member (r*7919+1) % n as i (other outcome pattern each
//   time, as different active i of a block).
// Suffix locF: local force accumulator (copied to the output after the loop), locN: neighbour scalars in locals.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>
#include <x86intrin.h>
#include <particle_simulator.hpp>
#include "hermite_nb_soa.hpp"
#include "hermite_nb_q.hpp"

struct IP { double pos[3], vel[3]; ChangeOver changeover; long long id; };
struct PJ {   // offsets as pred_ (PtclHard): mass 0, pos 8, vel 0x20, id 0x48, changeover 0x60, size 0x98
    double mass; double pos[3]; double vel[3]; double pad0[2]; long long id; double pad1[2]; ChangeOver changeover; double pad2;
};
struct PM { double mass; char pad[0xe0 - 8]; };                                     // particles[j] (224 B)
struct NB { char pad0[0x20]; double r_neighbor_crit_sq; char pad1; bool initial_step_flag; char pad2[0x58 - 0x2a]; };
static_assert(sizeof(PJ) == 0x98 && offsetof(PJ, id) == 0x48 && offsetof(PJ, changeover) == 0x60, "PJ layout");
static_assert(sizeof(NB) == 0x58, "NB layout");

struct NbI {   // the fields of H4::Neighbor used by checkAndAddNeighborSingle
    int r_min_index, mass_min_index; double r_min_sq, r_min_mass, mass_min, r_neighbor_crit_sq;
    bool initial_step_flag; int n_neighbor_single; int n_adr; struct Adr { const void* p; int idx; int type; } adr[512];
    void reset(double crit) { r_min_index = mass_min_index = -1; r_min_sq = mass_min = 1e300; r_min_mass = 1.0; r_neighbor_crit_sq = crit;
                              initial_step_flag = false; n_neighbor_single = 0; n_adr = 0; }
    inline void add(const double _r2, const void* _p, const double _crit, const bool _flag, const double mass, const int _index) {
        if (_r2 < std::max(r_neighbor_crit_sq, _crit)) { if (n_adr < 512) adr[n_adr++] = Adr{_p, _index, 0}; n_neighbor_single++; }
        if (_r2*r_min_mass < r_min_sq*mass) { r_min_sq = _r2; r_min_index = _index; r_min_mass = mass; }
        if (mass_min > mass) { mass_min = mass; mass_min_index = _index; }
        if (_flag) initial_step_flag = true;
    }
};

struct Rec {
    int n; long long pid; IP pi; hnb::SoA s; hnb::SoAView v;
    std::vector<double> crit, pm; std::vector<char> flag;
    std::vector<int> jl;                 // list position -> particle index (AoS)
    std::vector<PJ> pj; std::vector<PM> pmr; std::vector<NB> nb;
    std::vector<hnb::QBlk> q;
    std::vector<IP> ips;                 // list members as i particles (rot mode)
};

static double G = 1.0, EPS = 0.0;

// copy of HermiteInteraction::calcAccJerkPairSingleSingle (without the hooks) with far mode F
template <int F>
inline double pairAoS(H4::ForceH4& _fi, const IP& _pi, const PJ& _pj) {
    const double dr[3] = {_pj.pos[0]-_pi.pos[0], _pj.pos[1]-_pi.pos[1], _pj.pos[2]-_pi.pos[2]};
    double dr2 = dr[0]*dr[0] + dr[1]*dr[1] + dr[2]*dr[2];
    double dr2_eps = dr2 + EPS;
    if (F == 4) { _fi.pot += dr2_eps; return dr2; }
    if (F == 2 || F == 3) {
        if (hnb::far(dr2_eps, std::max(_pi.changeover.getRout(), _pj.changeover.getRout()))) {
            if (F == 2) {
                const double po = (_pi.changeover.getRout() > _pj.changeover.getRout()) ? _pi.changeover.getPotOff() : _pj.changeover.getPotOff();
                _fi.pot += - G*_pj.mass*po;
            }
            return dr2;
        }
    }
    const double dv[3] = {_pj.vel[0] - _pi.vel[0], _pj.vel[1] - _pi.vel[1], _pj.vel[2] - _pi.vel[2]};
    const double drdv = dr[0]*dv[0] + dr[1]*dv[1] + dr[2]*dv[2];
    const double r = sqrt(dr2_eps);
    const double rinv = 1.0/r;
    const double drdot = drdv*rinv;
    if (F == 1 && hnb::far(dr2_eps, std::max(_pi.changeover.getRout(), _pj.changeover.getRout()))) {
        const double kp = ChangeOver::calcPotWTwo(_pi.changeover, _pj.changeover, r);
        _fi.pot += - G*_pj.mass*rinv*kp;
        return dr2;
    }
    const double kp = ChangeOver::calcPotWTwo(_pi.changeover,_pj.changeover, r);
    const double k = ChangeOver::calcAcc0WTwo(_pi.changeover, _pj.changeover, r);
    const double kdot = ChangeOver::calcAcc1WTwo(_pi.changeover, _pj.changeover, r, drdot);
    const double rinv2 = rinv*rinv;
    const double gmor = G*_pj.mass*rinv;
    const double gmor3 = gmor*rinv2;
    const double gmor3k = gmor3*k;
    const double gmor3kd = gmor3*kdot;
    const double acc0[3] = {gmor3k*dr[0], gmor3k*dr[1], gmor3k*dr[2]};
    const double acc1[3] = {gmor3k*dv[0] - 3.0*drdv*rinv2*acc0[0] + gmor3kd*dr[0],
                            gmor3k*dv[1] - 3.0*drdv*rinv2*acc0[1] + gmor3kd*dr[1],
                            gmor3k*dv[2] - 3.0*drdv*rinv2*acc0[2] + gmor3kd*dr[2]};
    _fi.acc0[0] += acc0[0]; _fi.acc0[1] += acc0[1]; _fi.acc0[2] += acc0[2];
    _fi.acc1[0] += acc1[0]; _fi.acc1[1] += acc1[1]; _fi.acc1[2] += acc1[2];
    _fi.pot += - gmor*kp;
    return dr2;
}

// one i evaluation over the whole list; kernels: 0..4 aos<F>, 6 C (SoA), 7 Q, 8 B (AVX2 SoA), 9 QB
// neighbour scalars in locals (LOC & 2): same logic as NbI::add, written back after the loop
struct NbL {
    int r_min_index, mass_min_index; double r_min_sq, r_min_mass, mass_min, r_neighbor_crit_sq;
    bool initial_step_flag; int n_neighbor_single; int n_adr; NbI::Adr* adr;
    explicit NbL(NbI& o): r_min_index(o.r_min_index), mass_min_index(o.mass_min_index), r_min_sq(o.r_min_sq), r_min_mass(o.r_min_mass),
        mass_min(o.mass_min), r_neighbor_crit_sq(o.r_neighbor_crit_sq), initial_step_flag(o.initial_step_flag),
        n_neighbor_single(o.n_neighbor_single), n_adr(o.n_adr), adr(o.adr) {}
    void store(NbI& o) const { o.r_min_index = r_min_index; o.mass_min_index = mass_min_index; o.r_min_sq = r_min_sq; o.r_min_mass = r_min_mass;
        o.mass_min = mass_min; o.initial_step_flag = initial_step_flag; o.n_neighbor_single = n_neighbor_single; o.n_adr = n_adr; }
    inline void add(const double _r2, const void* _p, const double _crit, const bool _flag, const double mass, const int _index) {
        if (_r2 < std::max(r_neighbor_crit_sq, _crit)) { if (n_adr < 512) adr[n_adr++] = NbI::Adr{_p, _index, 0}; n_neighbor_single++; }
        if (_r2*r_min_mass < r_min_sq*mass) { r_min_sq = _r2; r_min_index = _index; r_min_mass = mass; }
        if (mass_min > mass) { mass_min = mass; mass_min_index = _index; }
        if (_flag) initial_step_flag = true;
    }
};

template <int K, bool BOOK, class TF, class TN>
inline __attribute__((always_inline)) void loopI(TF& f, TN& nb, const Rec& r, const IP& pi, const long long pid, double* r2buf) {
    const int n = r.n;
    if (K <= 4) {
        const PJ* pj = r.pj.data(); const int* jl = r.jl.data(); const PM* pm = r.pmr.data(); const NB* nbr = r.nb.data();
        for (int k = 0; k < n; k++) {
            const int j = jl[k];
            const PJ& p = pj[j];
            if (pid == p.id) continue;
            if (p.mass == 0) continue;
            double r2;
            r2 = pairAoS<K>(f, pi, p);
            if (BOOK) nb.add(r2, &pm[j], nbr[j].r_neighbor_crit_sq, nbr[j].initial_step_flag, pm[j].mass, j);
        }
    } else if (K == 6) {
        const hnb::SoAView s = r.v; const double* crit = r.crit.data(); const char* flag = r.flag.data(); const double* pmass = r.pm.data();
        const int* jl = r.jl.data(); const PM* pm = r.pmr.data();
        for (int k = 0; k < n; k++) {
            const int j = jl[k];
            if (pid == s.id[k]) continue;
            if (s.m[k] == 0) continue;
            const double r2 = hnb::pairSoA(f, pi, s, k, EPS, G);
            if (BOOK) nb.add(r2, &pm[j], crit[k], flag[k], pmass[k], j);
        }
    } else if (K == 7) {
        const hnb::QBlk* q = r.q.data(); const PM* pm = r.pmr.data();
        for (int k = 0; k < n; k++) {
            const hnb::QBlk& b = q[k >> 2]; const int l = k & 3;
            if (pid == b.id[l]) continue;
            if (b.m[l] == 0) continue;
            const double r2 = hnb::pairSoA(f, pi, b, l, EPS, G);
            const int j = b.j[l];
            if (BOOK) nb.add(r2, &pm[j], b.crit[l], b.flag[l], b.pm[l], j);
        }
    } else if (K == 8) {
        hnb::listAVX2(f, pi, pid, r.v, n, r2buf, EPS, G);
        if (BOOK) {
            const hnb::SoAView s = r.v; const double* crit = r.crit.data(); const char* flag = r.flag.data(); const double* pmass = r.pm.data();
            const int* jl = r.jl.data(); const PM* pm = r.pmr.data();
            for (int k = 0; k < n; k++) {
                const int j = jl[k];
                if (pid == s.id[k]) continue;
                if (s.m[k] == 0) continue;
                nb.add(r2buf[k], &pm[j], crit[k], flag[k], pmass[k], j);
            }
        }
    } else if (K == 9) {
        hnb::listAVX2Q(f, pi, pid, r.q.data(), n, r2buf, EPS, G);
        if (BOOK) {
            const hnb::QBlk* q = r.q.data(); const PM* pm = r.pmr.data();
            for (int k = 0; k < n; k++) {
                const hnb::QBlk& b = q[k >> 2]; const int l = k & 3;
                if (pid == b.id[l]) continue;
                if (b.m[l] == 0) continue;
                const int j = b.j[l];
                nb.add(r2buf[k], &pm[j], b.crit[l], b.flag[l], b.pm[l], j);
            }
        }
    }
}

// LOC: bit 0 local force accumulator (copied to f at the end), bit 1 local neighbour scalars
template <int K, bool BOOK, int LOC = 0>
__attribute__((noinline)) void evalI(H4::ForceH4& f, NbI& nb, const Rec& r, const IP& pi, const long long pid, double* r2buf) {
    f.clear(); nb.reset(pi.changeover.getRout()*pi.changeover.getRout()*1.69);
    H4::ForceH4 fl; fl.clear();
    H4::ForceH4& F = (LOC & 1) ? fl : f;
    if constexpr ((LOC & 2) != 0) { NbL nl(nb); loopI<K, BOOK>(F, nl, r, pi, pid, r2buf); nl.store(nb); }
    else loopI<K, BOOK>(F, nb, r, pi, pid, r2buf);
    if (LOC & 1) f = fl;
}

int main(int argc, char** argv) {
    if (argc < 3) { std::fprintf(stderr, "usage: hnb_diag_micro <export file> <repeats> [stride]\n"); return 2; }
    const int R = std::atoi(argv[2]);
    const int stride = argc > 3 ? std::atoi(argv[3]) : 1;
    FILE* fp = std::fopen(argv[1], "rb");
    if (!fp) { std::fprintf(stderr, "cannot open %s\n", argv[1]); return 2; }
    std::vector<Rec> recs;
    std::mt19937 rng(12345);
    long long npair = 0, nfar = 0, nrec = 0;
    while (true) {
        Rec r; double hi[11];
        if (std::fread(&r.n, sizeof(int), 1, fp) != 1) break;
        if (std::fread(&r.pid, sizeof(long long), 1, fp) != 1 || std::fread(hi, sizeof(double), 11, fp) != 11) return 3;
        for (int d = 0; d < 3; d++) { r.pi.pos[d] = hi[d]; r.pi.vel[d] = hi[3 + d]; }
        r.pi.changeover.setR(hi[6], hi[7]); r.pi.id = r.pid;
        r.s.resize(r.n);
        for (auto* v : {&r.s.x, &r.s.y, &r.s.z, &r.s.vx, &r.s.vy, &r.s.vz, &r.s.m, &r.s.rin, &r.s.rout, &r.s.norm, &r.s.coff, &r.s.potoff})
            if ((int)std::fread(v->data(), sizeof(double), r.n, fp) != r.n) return 3;
        if ((int)std::fread(r.s.id.data(), sizeof(long long), r.n, fp) != r.n) return 3;
        if ((nrec++ % stride) != 0) continue;
        const int n = r.n;
        r.jl.resize(n); for (int k = 0; k < n; k++) r.jl[k] = k;
        std::shuffle(r.jl.begin(), r.jl.end(), rng);       // list position -> particle index (scattered AoS)
        r.pj.assign(n, PJ()); r.pmr.assign(n, PM()); r.nb.assign(n, NB()); r.q.assign((n + 3)/4 + 1, hnb::QBlk());
        std::memset((void*)r.q.data(), 0, r.q.size()*sizeof(hnb::QBlk));
        r.crit.resize(n); r.pm.resize(n); r.flag.resize(n); r.ips.resize(n);
        for (int k = 0; k < n; k++) {
            const int j = r.jl[k];
            PJ& p = r.pj[j];
            p.mass = r.s.m[k]; p.pos[0] = r.s.x[k]; p.pos[1] = r.s.y[k]; p.pos[2] = r.s.z[k];
            p.vel[0] = r.s.vx[k]; p.vel[1] = r.s.vy[k]; p.vel[2] = r.s.vz[k]; p.id = r.s.id[k];
            p.changeover.setR(r.s.rin[k], r.s.rout[k]);
            if (p.changeover.getNorm() != r.s.norm[k] || p.changeover.getCoff() != r.s.coff[k] || p.changeover.getPotOff() != r.s.potoff[k]) {
                std::fprintf(stderr, "changeover of j not reproduced\n"); return 3;
            }
            const double crit = r.s.rout[k]*r.s.rout[k]*1.69;   // synthetic r_search = 1.3 r_out (not exported)
            r.pmr[j].mass = r.s.m[k]; r.nb[j].r_neighbor_crit_sq = crit; r.nb[j].initial_step_flag = false;
            r.crit[k] = crit; r.pm[k] = r.s.m[k]; r.flag[k] = 0;
            hnb::qSet(r.q[k >> 2], k & 3, p, crit, false, r.s.m[k], j);
            IP& ip = r.ips[k];
            for (int d = 0; d < 3; d++) { ip.pos[d] = p.pos[d]; ip.vel[d] = p.vel[d]; }
            ip.changeover = p.changeover; ip.id = p.id;
        }
        for (int k = 0; k < n; k++) {
            if (r.pid == r.s.id[k] || r.s.m[k] == 0) continue;
            const double dx = r.s.x[k]-r.pi.pos[0], dy = r.s.y[k]-r.pi.pos[1], dz = r.s.z[k]-r.pi.pos[2];
            npair++;
            if (hnb::far(dx*dx + dy*dy + dz*dz, std::max(r.pi.changeover.getRout(), r.s.rout[k]))) nfar++;
        }
        recs.push_back(std::move(r));
        recs.back().v = recs.back().s.view();
    }
    std::fclose(fp);
    long long nlist = 0; for (auto& r : recs) nlist += r.n;
    std::printf("records %zu (every %d-th) list entries %lld, exported-i pairs %lld far %.4f\n", recs.size(), stride, nlist, npair, (double)nfar/npair);

    // check: aos<0> (aos<1> in the far-skip build) and Q bitwise equal to C (pairSoA, checked against the original in the replay); QB equal to B
    {
        std::vector<double> b1(1024), b2(1024);
        long long bad = 0, badB = 0;
        for (auto& r : recs) {
            H4::ForceH4 f[10]; NbI nb;
#ifdef HERMITE_NB_FAR_SKIP
            evalI<1, true>(f[0], nb, r, r.pi, r.pid, b1.data());
#else
            evalI<0, true>(f[0], nb, r, r.pi, r.pid, b1.data());
#endif
            evalI<6, true>(f[6], nb, r, r.pi, r.pid, b1.data());
            evalI<7, true>(f[7], nb, r, r.pi, r.pid, b1.data());
            evalI<8, true>(f[8], nb, r, r.pi, r.pid, b1.data());
            evalI<9, true>(f[9], nb, r, r.pi, r.pid, b2.data());
            evalI<7, true, 3>(f[1], nb, r, r.pi, r.pid, b1.data());
            evalI<6, true, 1>(f[2], nb, r, r.pi, r.pid, b1.data());
            for (int c : {0, 1, 2, 7}) if (std::memcmp(&f[c], &f[6], sizeof(H4::ForceH4)) != 0) bad++;
            if (std::memcmp(&f[8], &f[9], sizeof(H4::ForceH4)) != 0) badB++;
        }
        std::printf("check: aos/Q/local-accumulator versions differ from C in %lld evaluations, QB differs from B in %lld\n", bad, badB);
    }

    std::vector<double> r2buf(2048);
    double sink = 0;
    auto timeit = [&](auto kern, const bool rot) {
        unsigned long long best = ~0ull;
        long long np = 0;
        for (int pass = 0; pass < 3; pass++) {
            np = 0;
            unsigned long long t0 = __rdtsc();
            for (auto& r : recs)
                for (int rep = 0; rep < R; rep++) {
                    H4::ForceH4 f; NbI nb;
                    if (rot) { const int m = (rep*7919 + 1) % r.n; kern(f, nb, r, r.ips[m], r.ips[m].id, r2buf.data()); }
                    else kern(f, nb, r, r.pi, r.pid, r2buf.data());
                    sink += f.pot + nb.r_min_sq;
                    np += r.n;
                }
            best = std::min(best, __rdtsc() - t0);
        }
        return (double)best / (double)np;    // cycles per list entry
    };
#define T(K, BK) [&](H4::ForceH4& f, NbI& nb, const Rec& r, const IP& pi, long long pid, double* b) { evalI<K, BK>(f, nb, r, pi, pid, b); }
#define TL(K, BK, L) [&](H4::ForceH4& f, NbI& nb, const Rec& r, const IP& pi, long long pid, double* b) { evalI<K, BK, L>(f, nb, r, pi, pid, b); }
    struct M { const char* name; double fx, rt; };
    std::vector<M> res;
    auto run = [&](const char* name, auto kern) { const double a = timeit(kern, false), b = timeit(kern, true); res.push_back({name, a, b}); };
    run("aos0_full", T(0, true));   run("aos0_nobook", T(0, false));
    run("aos1_A", T(1, true));      run("aos1_A_nobook", T(1, false));
    run("aos2_A2", T(2, true));     run("aos2_A2_nobook", T(2, false));
    run("aos3_A3", T(3, true));     run("aos3_A3_nobook", T(3, false));
    run("aos4_r2only", T(4, true)); run("aos4_r2only_nobook", T(4, false));
    run("C_soa", T(6, true));       run("C_soa_nobook", T(6, false));
    run("Q_blocks", T(7, true));    run("Q_blocks_nobook", T(7, false));
    run("aos0_full_locF", TL(0, true, 1)); run("aos0_full_locFN", TL(0, true, 3));
    run("aos1_A_locF", TL(1, true, 1));    run("aos1_A_locFN", TL(1, true, 3));
    run("aos3_A3_locFN", TL(3, true, 3));  run("aos4_r2only_locFN", TL(4, true, 3));
    run("C_soa_locF", TL(6, true, 1));     run("C_soa_nobook_locF", TL(6, false, 1));
    run("Q_blocks_locF", TL(7, true, 1));  run("Q_blocks_locFN", TL(7, true, 3)); run("Q_blocks_nobook_locF", TL(7, false, 1));
    run("B_avx2", T(8, true));      run("B_avx2_nobook", T(8, false));
    run("QB_avx2", T(9, true));     run("QB_avx2_nobook", T(9, false));
    run("QB_avx2_locN", TL(9, true, 2));
#ifdef HERMITE_NB_FAR_SKIP
    std::printf("build: far skip (C/Q with option A)\n");
#else
    std::printf("build: no far skip\n");
#endif
    std::printf("%-22s %10s %10s   (tsc cycles per list entry, best of 3, %d repeats per list)\n", "loop", "fixed_i", "rot_i", R);
    for (auto& m : res) std::printf("%-22s %10.2f %10.2f\n", m.name, m.fx, m.rt);
    std::printf("sink %g\n", sink);
    return 0;
}
