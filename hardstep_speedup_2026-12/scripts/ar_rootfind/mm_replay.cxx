// Multi-member test of the SDAR secant end-time change (2026-12-04): synthetic hierarchical AR groups (isolated, no
// perturbers), chains of calls as in rf_replay's longkep / triple modes (the group is re-created every tree step 2^-9 and
// keeps its time offset, so no end-time miss is lost).
// Built against the diagnostic copy .build/tsmm/sdar_mm with -DAR_TIME_SYNC_SECANT. Candidate via TS_MM_MODE (0 (a),
// 1 (b), 2 (c), 9 original logic everywhere); TS_MM_COMPARE=1 logs a per-call comparison (reference ds/16, secant core,
// V0; the chain follows V0) for every call with n >= TS_MM_NMIN; see the copy's AR/time_sync_secant.h.
// usage:
//   mm_replay chain  <par> <sys> <e_in> <e_out> <seed> <nconf> <ncalls> <log2 L> <ds_fac> <out>
//       rows at checkpoints (every ncalls/10 calls), NROW doubles: conf, calls, elapsed, (E - E0)/|E0|,
//       a, e of up to 3 hierarchy levels (inner first; NaN if absent), steps/call, max |time miss|, misses > 1.1e-16,
//       ns in integrateToTime, then the member states (c.m. frame, x v, 4 members, NaN padded)
//       TS_MM_COMPARE=1: <out>.log holds the per-call records (tag = conf x 1e7 + call)
//   mm_replay revers <par> <sys> <e_in> <e_out> <seed> <nconf> <ncalls> <log2 L> <out>
//       ncalls forward, velocities reversed, ncalls back; per conf (8 doubles): conf, max pairwise |dr|/|r| from the
//       start (time-aligned by v x dt), max pairwise |dv|/|v|, (E_end - E0)/|E0|, steps forward, steps back,
//       elapsed forward - elapsed back, misses
// sys: bin  IMBH (150 m*) + star-star binary (a_in = 2e-4, e_in) on an outer orbit a = A0, e_out (inclination 30 deg)
//      two  IMBH + star (a = A0, e_in) + star (a = 4 A0 around the inner pair, e_out; inclination 30 deg)
//      quad IMBH + star-star binary (a_in = 2e-4, e_in) on a = A0, e_out + star at a = 4 A0, e = 0.1 (inclination -20 deg)
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <random>
#include <string>
#include <vector>
#include <particle_simulator.hpp>
#include "io.hpp"
#include "hard_assert.hpp"
#include "cluster_list.hpp"
#include "hard.hpp"
#include "soft_ptcl.hpp"
#include "static_variables.hpp"

typedef AR::TimeTransformedSymplecticIntegrator<PtclHard, PtclH4, ARPerturber, ARInteraction, H4::ARInformation<PtclHard>> ARInt;
static const double MMEAN = 0.00010151269137045, RIN = 0.00088687847713287, ROUT = 0.0088687847713287, RGROUP_RATIO = 0.8;
static const double PI = 3.14159265358979323846;
static const double M1 = 150 * 1e-4, M2 = 1e-4, A0 = 0.00535, DT_TREE = 0.001953125;
static const int NROW = 14 + 24;   // chain row length (doubles)
static HardManager MGR;

static double nrm(const double* a) { return std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]); }
static double rinOf(double m) { return RIN * std::max(std::cbrt(m / MMEAN), 1.0); }

struct Orbit { double M, a, e; };
static void kepler(const Orbit& o, double tau, double r[3], double v[3]) {   // bound orbits, pericentre on +x
    const double n = std::sqrt(o.M / (o.a * o.a * o.a));
    double Mn = std::fmod(n * tau, 2 * PI); if (Mn < -PI) Mn += 2 * PI; if (Mn > PI) Mn -= 2 * PI;
    double E = o.e > 0.8 ? (Mn >= 0 ? PI : -PI) : Mn;
    for (int it = 0; it < 100; it++) { const double d = (E - o.e * std::sin(E) - Mn) / (1 - o.e * std::cos(E)); E -= d; if (std::fabs(d) < 1e-15) break; }
    const double cE = std::cos(E), sE = std::sin(E), b = o.a * std::sqrt(1 - o.e * o.e), Ed = n / (1 - o.e * cE);
    r[0] = o.a * (cE - o.e); r[1] = b * sE; r[2] = 0;
    v[0] = -o.a * sE * Ed; v[1] = b * cE * Ed; v[2] = 0;
}
static void orbitState(std::mt19937_64& rng, const Orbit& o, double incl, double r[3], double v[3]) {   // random phase and node
    std::uniform_real_distribution<double> U(0, 1);
    kepler(o, 2 * PI * std::sqrt(o.a * o.a * o.a / o.M) * U(rng), r, v);
    const double w = 2 * PI * U(rng), ci = std::cos(incl), si = std::sin(incl);
    auto f = [&](double* x) {
        const double a0 = std::cos(w) * x[0] - std::sin(w) * x[1], a1 = std::sin(w) * x[0] + std::cos(w) * x[1];
        x[0] = a0; x[1] = ci * a1 - si * x[2]; x[2] = si * a1 + ci * x[2];
    };
    f(r); f(v);
}
static void elements(double mu, const double* x, const double* u, double& a, double& e) {
    const double R = nrm(x), E = 0.5 * (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]) - mu / R; a = -mu / (2 * E);
    const double h[3] = {x[1] * u[2] - x[2] * u[1], x[2] * u[0] - x[0] * u[2], x[0] * u[1] - x[1] * u[0]};
    e = std::sqrt(std::max(0.0, 1 - (h[0] * h[0] + h[1] * h[1] + h[2] * h[2]) / (mu * a)));
}

// ---- hierarchical systems ----
typedef std::array<double, 6> St;
struct Sys { std::vector<double> m; std::vector<St> s; };
static Sys single(double m) { return Sys{{m}, {St{0, 0, 0, 0, 0, 0}}}; }
static double mass(const Sys& a) { double M = 0; for (double x : a.m) M += x; return M; }
static Sys combine(const Sys& A, const Sys& B, const double r[3], const double v[3]) {   // r, v: c.m. of B relative to c.m. of A
    const double ma = mass(A), mb = mass(B), M = ma + mb;
    Sys c = A;
    for (auto& q : c.s) for (int k = 0; k < 3; k++) { q[k] -= mb / M * r[k]; q[3 + k] -= mb / M * v[k]; }
    for (size_t i = 0; i < B.m.size(); i++) {
        St q = B.s[i];
        for (int k = 0; k < 3; k++) { q[k] += ma / M * r[k]; q[3 + k] += ma / M * v[k]; }
        c.m.push_back(B.m[i]); c.s.push_back(q);
    }
    return c;
}
struct Level { std::vector<int> a, b; };
static std::vector<Level> levelsOf(const std::string& sys) {
    if (sys == "bin") return {{{1}, {2}}, {{0}, {1, 2}}};
    if (sys == "two") return {{{0}, {1}}, {{0, 1}, {2}}};
    return {{{1}, {2}}, {{0}, {1, 2}}, {{0, 1, 2}, {3}}};
}
static Sys makeSys(const std::string& sys, double ein, double eout, std::mt19937_64& rng) {
    double r[3], v[3];
    const double inc = 30 * PI / 180;
    if (sys == "bin" || sys == "quad") {
        orbitState(rng, Orbit{2 * M2, 2e-4, ein}, inc, r, v);
        Sys b = combine(single(M2), single(M2), r, v);
        orbitState(rng, Orbit{M1 + 2 * M2, A0, eout}, 0, r, v);
        Sys t = combine(single(M1), b, r, v);
        if (sys == "bin") return t;
        orbitState(rng, Orbit{M1 + 3 * M2, 4 * A0, 0.1}, -20 * PI / 180, r, v);
        return combine(t, single(M2), r, v);
    }
    if (sys == "two") {
        orbitState(rng, Orbit{M1 + M2, A0, ein}, 0, r, v);
        Sys p = combine(single(M1), single(M2), r, v);
        orbitState(rng, Orbit{M1 + 2 * M2, 4 * A0, eout}, inc, r, v);
        return combine(p, single(M2), r, v);
    }
    std::cerr << "unknown system " << sys << "\n"; std::exit(2);
}
static double energy(const std::vector<double>& m, const std::vector<St>& s) {
    const double G = MGR.ar_manager.interaction.gravitational_constant;
    double E = 0;
    for (size_t i = 0; i < m.size(); i++) {
        E += 0.5 * m[i] * (s[i][3] * s[i][3] + s[i][4] * s[i][4] + s[i][5] * s[i][5]);
        for (size_t j = i + 1; j < m.size(); j++) { double d[3] = {s[j][0] - s[i][0], s[j][1] - s[i][1], s[j][2] - s[i][2]}; E -= G * m[i] * m[j] / nrm(d); }
    }
    return E;
}
static void levelElements(const std::vector<double>& m, const std::vector<St>& s, const Level& L, double& a, double& e) {
    double ca[6] = {0}, cb[6] = {0}, ma = 0, mb = 0;
    for (int i : L.a) { ma += m[i]; for (int k = 0; k < 6; k++) ca[k] += m[i] * s[i][k]; }
    for (int i : L.b) { mb += m[i]; for (int k = 0; k < 6; k++) cb[k] += m[i] * s[i][k]; }
    double r[3], v[3];
    for (int k = 0; k < 3; k++) { r[k] = cb[k] / mb - ca[k] / ma; v[k] = cb[3 + k] / mb - ca[3 + k] / ma; }
    elements(MGR.ar_manager.interaction.gravitational_constant * (ma + mb), r, v, a, e);
}

// ---- N-member isolated group (no perturbers), c.m. at rest at the origin ----
struct GroupN {
    ARInt g;
    void build(const std::vector<double>& m, const std::vector<St>& s, double t0) {
        auto& am = MGR.ar_manager;
        const int n = (int)m.size();
        g.manager = &am;
        g.particles.setMode(COMM::ListMode::local);
        g.particles.reserveMem(n);
        g.info.reserveMem(n);
        g.perturber.neighbor_address.setMode(COMM::ListMode::local);
        g.perturber.neighbor_address.reserveMem(1);
        double rinmax = 0, M = 0;
        for (int i = 0; i < n; i++) {
            PtclHard p; p.mass = m[i];
            p.pos = PS::F64vec(s[i][0], s[i][1], s[i][2]); p.vel = PS::F64vec(s[i][3], s[i][4], s[i][5]);
            const double ri = rinOf(m[i]); p.changeover.setR(ri, 10 * ri); p.id = i + 1;
            g.particles.addMember(p); rinmax = std::max(rinmax, ri); M += m[i];
        }
        g.info.r_break_crit = RGROUP_RATIO * rinmax;
        g.perturber.r_neighbor_crit_sq = 1.0;
        auto& pcm = g.particles.cm;
        pcm.pos = PS::F64vec(0.0); pcm.vel = PS::F64vec(0.0); pcm.mass = M;
        g.particles.shiftToCenterOfMassFrame();
        pcm.pos = PS::F64vec(0.0); pcm.vel = PS::F64vec(0.0);
        for (int k = 0; k < 3; k++) { pcm.acc0[k] = 0; pcm.acc1[k] = 0; }
        pcm.time = t0; pcm.dt = 0; pcm.mass = M;
        pcm.changeover.setR(pcm.mass * Ptcl::mean_mass_inv, RIN, ROUT);
        g.perturber.n_neighbor_single = 0; g.perturber.n_neighbor_group = 0;
        g.reserveIntegratorMem();
        g.info.generateBinaryTree(g.particles, am.interaction.gravitational_constant);
        g.perturber.calcSoftPertMin(g.info.getBinaryTreeRoot(), am.interaction.gravitational_constant);
        g.initialIntegration(t0);
    }
    void get(std::vector<St>& s) const {
        const int n = g.particles.getSize(); s.resize(n);
        for (int i = 0; i < n; i++) { const auto& p = g.particles[i]; s[i] = {p.pos[0], p.pos[1], p.pos[2], p.vel[0], p.vel[1], p.vel[2]}; }
    }
};

struct ChainStat { long calls = 0, steps = 0, miss = 0; double maxmiss = 0, ns = 0; };
// ncalls calls of L from the state s; group re-created every tree step with its time offset; returns the elapsed time;
// on_check(calls, elapsed, state) every chk calls and at the end
template <class F>
static double runChain(const std::vector<double>& m, std::vector<St>& s, long ncalls, double L, long tag0, ChainStat& cs, long chk, F on_check) {
    const int per_tree = (int)std::lround(DT_TREE / L);
    double off = 0, elapsed = 0;
    long icall = 0, itree = 0;
    auto& am = MGR.ar_manager;
    while (icall < ncalls) {
        GroupN G; G.build(m, s, off);
        int k = 0;
        for (; k < per_tree && icall < ncalls; k++, icall++) {
            G.g.info.calcDsAndStepOption(am.step.getOrder(), am.interaction.gravitational_constant, am.ds_scale);
            AR::tsMmCtl().tag = tag0 + icall;
            const auto t0 = std::chrono::steady_clock::now();
            G.g.integrateToTime((k + 1) * L);
            cs.ns += std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count();
            cs.steps += (long)G.g.profile.step_count; cs.calls++;
            const double miss = G.g.getTime() - (k + 1) * L;
            cs.maxmiss = std::max(cs.maxmiss, std::fabs(miss));
            if (std::fabs(miss) > 1.1102230246251565e-16) cs.miss++;
            elapsed = itree * DT_TREE + G.g.getTime();
            if ((icall + 1) % chk == 0 || icall + 1 == ncalls) { G.get(s); on_check(icall + 1, elapsed, s); }
        }
        G.get(s); off = G.g.getTime() - k * L; itree++;
    }
    return elapsed;
}

static void openMgr(const char* par, double ds_fac) {
    FILE* fp = std::fopen(par, "r"); if (!fp) { std::cerr << "cannot open " << par << "\n"; std::exit(2); }
    MGR.readBinary(fp); std::fclose(fp);
#ifdef ADJUST_GROUP_PRINT
    MGR.h4_manager.adjust_group_write_flag = false;
#endif
    MGR.ar_manager.ds_scale *= ds_fac;
    Ptcl::mean_mass_inv = 1.0 / MMEAN;
    Ptcl::r_group_crit_ratio = RGROUP_RATIO;
}

static double pairErr(const std::vector<St>& a, const std::vector<St>& r, double dt, double& ve) {   // a aligned by v x dt
    double pe = 0; ve = 0;
    for (size_t i = 0; i < a.size(); i++) for (size_t j = i + 1; j < a.size(); j++) {
        double d[3], rr[3], dv[3], vr[3];
        for (int k = 0; k < 3; k++) {
            d[k] = (a[j][k] - a[i][k]) + (a[j][3 + k] - a[i][3 + k]) * dt - (r[j][k] - r[i][k]); rr[k] = r[j][k] - r[i][k];
            dv[k] = (a[j][3 + k] - a[i][3 + k]) - (r[j][3 + k] - r[i][3 + k]); vr[k] = r[j][3 + k] - r[i][3 + k];
        }
        pe = std::max(pe, nrm(d) / nrm(rr)); ve = std::max(ve, nrm(dv) / nrm(vr));
    }
    return pe;
}

int main(int argc, char** argv) {
    if (argc < 2) { std::cerr << "see header for usage\n"; return 2; }
    const std::string mode(argv[1]);
    if ((mode == "chain" && argc >= 12) || (mode == "revers" && argc >= 11)) {
        const std::string sys = argv[3];
        const double ein = std::atof(argv[4]), eout = std::atof(argv[5]);
        std::mt19937_64 rng(std::atoll(argv[6]));
        const int nconf = std::atoi(argv[7]); const long ncalls = std::atol(argv[8]);
        const double L = std::ldexp(1.0, std::atoi(argv[9]));
        openMgr(argv[2], mode == "chain" ? std::atof(argv[10]) : 1.0);
        const std::string out = argv[mode == "chain" ? 11 : 10];
        FILE* fo = std::fopen(out.c_str(), "wb"); if (!fo) return 2;
        const auto lv = levelsOf(sys);
        double ns_tot = 0; long steps_tot = 0, calls_tot = 0, miss_tot = 0;
        for (int ic = 0; ic < nconf; ic++) {
            Sys S0 = makeSys(sys, ein, eout, rng);
            std::vector<St> s = S0.s;
            const double E0 = energy(S0.m, s);
            ChainStat cs;
            if (mode == "chain") {
                runChain(S0.m, s, ncalls, L, (long)ic * 10000000L, cs, std::max(1L, ncalls / 10), [&](long c, double el, const std::vector<St>& st) {
                    std::vector<double> row = {(double)ic, (double)c, el, (energy(S0.m, st) - E0) / std::fabs(E0)};
                    for (int l = 0; l < 3; l++) {
                        double a = NAN, e = NAN; if (l < (int)lv.size()) levelElements(S0.m, st, lv[l], a, e);
                        row.push_back(a); row.push_back(e);
                    }
                    row.push_back((double)cs.steps / cs.calls); row.push_back(cs.maxmiss); row.push_back((double)cs.miss); row.push_back(cs.ns);
                    for (int i = 0; i < 4; i++) for (int k = 0; k < 6; k++) row.push_back(i < (int)st.size() ? st[i][k] : NAN);
                    std::fwrite(row.data(), 8, row.size(), fo);
                });
            } else {
                auto noop = [](long, double, const std::vector<St>&) {};
                const double ef = runChain(S0.m, s, ncalls, L, 0, cs, ncalls, noop);
                const long stf = cs.steps;
                for (auto& q : s) for (int k = 3; k < 6; k++) q[k] = -q[k];
                const double eb = runChain(S0.m, s, ncalls, L, 0, cs, ncalls, noop);
                for (auto& q : s) for (int k = 3; k < 6; k++) q[k] = -q[k];
                // back run ends at eb = ef + d; the exact reversed flow is at the start state at ef: align by -v x d
                // (velocities are reversed back, so x(start) = x_end + v_end x d)
                double ve; const double pe = pairErr(s, S0.s, eb - ef, ve);
                const double row[8] = {(double)ic, pe, ve, (energy(S0.m, s) - E0) / std::fabs(E0), (double)stf, (double)(cs.steps - stf), ef - eb, (double)cs.miss};
                std::fwrite(row, 8, 8, fo);
            }
            ns_tot += cs.ns; steps_tot += cs.steps; calls_tot += cs.calls; miss_tot += cs.miss;
        }
        std::fclose(fo);
        if (mode == "chain" && AR::tsMmCtl().compare) {
            FILE* fl = std::fopen((out + ".log").c_str(), "wb"); auto& Lg = AR::tsMmLog();
            std::fwrite(Lg.data(), sizeof(Lg[0]), Lg.size(), fl); std::fclose(fl);
        }
        const auto& c = AR::getTimeSyncSecantCountThread();
        std::fprintf(stderr, "%s %s e_in %g e_out %g mode %d: calls %ld steps/call %.3f misses %ld integrateToTime %.3f s | secant %llu A %llu B %llu\n",
                     mode.c_str(), sys.c_str(), ein, eout, AR::tsMmCtl().mode, calls_tot, (double)steps_tot / calls_tot, miss_tot, ns_tot * 1e-9,
                     c.secant, c.fallback_kappa, c.fallback_energy);
        return 0;
    }
    std::cerr << "see header for usage\n";
    return 2;
}
