// Replay test of the AR end-time root finding (2026-12-04). Measurement only.
// Runs SDAR's AR (PeTar's ARInteraction, real perturber prediction, changeover and soft tidal tensor) on
//   real   recorded 2-member calls (arc_state.bin of ar_cost_diag; start state, perturbers, recorded end state)
//   synth  synthetic isolated two-body calls (stress sets)
//   drift  synthetic isolated e = 0.91 binaries, consecutive calls, group re-created every tree step
// The variant (0..3) is chosen at run time through stig_rf::variant() when the binary is built with the diagnostic
// copy of symplectic_integrator.h (this folder); built against the unmodified SDAR it is always the original code.
// usage:
//   rf_replay real  <input.par.hard> <arc_state.bin> <out.bin> <variant> <ds_fac> [r_in_base]
//   rf_replay synth <input.par.hard> <set 1-4> <seed> <n> <out.bin> <variant> <ds_fac>
//   rf_replay drift <input.par.hard> <seed> <nconf> <ncalls> <out.bin> <variant> <ds_fac>
// ds_fac multiplies ar_manager.ds_scale (reference runs: ds_fac < 1).
// Fix test (2026-12-04, second round): <variant> is a spec for stig_rf::configure ("0".."3", "4:n", "5:eps:C[:nmax]");
// per-call output has 5 more columns (npieces, pieces_acc, piece_over, n_capped, kappa_appr), NCOL = 36. New modes:
//   rf_replay longkep <input.par.hard> <e> <seed> <nconf> <ncalls> <out.bin> <variant> <ds_fac>
//   rf_replay revers  <input.par.hard> <e> <seed> <nconf> <ncalls> <out.bin> <variant> <ds_fac>
//   rf_replay triple  <input.par.hard> <seed> <nconf> <ncalls> <out.bin> <variant> <ds_fac>
// In these modes the group is re-created every 128 calls (tree step 2^-9) and keeps its time offset, so no end-time
// miss is lost: absolute time = tree-step index x 2^-9 + group time.
// Third round (reversibility, error model, fallback; 2026-12-04), only when built with -DSTIG_RF_ROUND3:
//   per-call output has 15 more columns (accepted-step statistics, error vs the analytic orbit), NCOL = 51.
//   synth sets 5, 6, 7: unperturbed Kepler orbit (a = A0) with e = 0.5 / 0.91 / 0.99, random phase, call length
//   log-uniform in [2^-24, 0.9 x 2^-9]; the end state is compared with the analytic orbit at the reached time.
//   rf_replay percall  <par> <e> <seed> <nconf> <ncalls> <out.bin> <variant> <ds_fac>
//       chain of calls of 2^-16 on a Kepler orbit (one group per call, gt carried); for every call: error vs the
//       analytic orbit, one-call reversibility with free step choice and with the mirrored ds sequence
//   rf_replay revmirror <par> <e> <seed> <nconf> <ncalls> <out.bin> <variant> <ds_fac> <gtmode>
//       ncalls forward, velocities reversed, ncalls back with (a) free step choice, (b) the mirrored accepted ds
//       sequence (variant 6); gtmode 1: gt_drift_inv carried across groups and the reversal, 0: reset at every
//       tree step (128 calls) as in production
//   rf_replay realrev <par> <arc_state.bin> <out.bin> <variant> <ds_fac> <stride> [r_in_base]
//       every stride-th real call with its perturbers and c.m. frozen at the call start (static external field, so the
//       exact flow is time-reversible): call forward, velocities reversed, call back with free step choice and with the
//       mirrored ds sequence; per call: idx, kappa, free |dr|/|r|, mirror |dr|/|r|, trials fwd, trials back
//   longkep / revers / triple: <variant> may be "fb:<kappa_max>:<dE_max>:<spec>": spec is used unless the call's
//       kappa > kappa_max (then V0); after the call, if |dE_call/E_pot| > dE_max the call is redone with V0 from
//       the state before the call (backupIntData / restoreIntData)
// SDAR change (2026-12-04): built with -DSTIG_RF_UNMODIFIED -DAR_TIME_SYNC_SECANT against the SDAR working tree, the real
//   secant end-time code with fallbacks runs; column C_NCAP then holds the path of the call (0 secant, 1 fallback A,
//   2 fallback B) and the path counts go to stderr at the end. RF_TS_OFF=1 switches the runtime flag off.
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
#ifndef STIG_RF_UNMODIFIED
#include "rf_hook.h"
#endif
#if defined(STIG_RF_ROUND3) && !defined(STIG_RF_UNMODIFIED)
#define RF3_MOD 1
#endif

typedef AR::TimeTransformedSymplecticIntegrator<PtclHard, PtclH4, ARPerturber, ARInteraction, H4::ARInformation<PtclHard>> ARInt;
static const double MMEAN = 0.00010151269137045, RIN = 0.00088687847713287, ROUT = 0.0088687847713287, RGROUP_RATIO = 0.8;
static const double PI = 3.14159265358979323846;

struct Pert { double m, x[3], v[3], a[3], j[3], t, rin, rout; };
struct Call {
    double G, eps2, t0, t1, sd;
    Pert cm;
    double m[2], x[2][3], v[2][3], rin[2], rout[2];
    bool soft = false; std::vector<double> tt;
    std::vector<Pert> s;
    int ngroup = 0;
    double rec_steps = 0, rec_tend = 0, rec_end[2][6];
    bool has_rec = false;
};

static HardManager MGR;
static double RIN_BASE = RIN, ROUT_BASE = ROUT;

// ---- one AR group from a call state ----
struct Group {
    ARInt g;
    std::vector<PtclH4> pert;
    TidalTensor tt;
    void build(const Call& c) {
        auto& am = MGR.ar_manager;
        g.manager = &am;
        g.particles.setMode(COMM::ListMode::local);
        g.particles.reserveMem(2);
        g.info.reserveMem(2);
        g.perturber.neighbor_address.setMode(COMM::ListMode::local);
        g.perturber.neighbor_address.reserveMem(std::max<size_t>(c.s.size(), 1));
        double rinmax = 0;
        for (int i = 0; i < 2; i++) {
            PtclHard p;
            p.mass = c.m[i];
            p.pos = PS::F64vec(c.x[i][0], c.x[i][1], c.x[i][2]);   // c.m. frame
            p.vel = PS::F64vec(c.v[i][0], c.v[i][1], c.v[i][2]);
            p.changeover.setR(c.rin[i], c.rout[i]);
            p.id = i + 1;
            g.particles.addMember(p);
            rinmax = std::max(rinmax, c.rin[i]);
        }
        g.info.r_break_crit = RGROUP_RATIO * rinmax;
        g.perturber.r_neighbor_crit_sq = 1.0;
        // shift with a zero c.m. (exact), then set the real c.m.
        auto& pcm = g.particles.cm;
        pcm.pos = PS::F64vec(0.0); pcm.vel = PS::F64vec(0.0); pcm.mass = c.m[0] + c.m[1];
        g.particles.shiftToCenterOfMassFrame();
        pcm.pos = PS::F64vec(c.cm.x[0], c.cm.x[1], c.cm.x[2]);
        pcm.vel = PS::F64vec(c.cm.v[0], c.cm.v[1], c.cm.v[2]);
        for (int k = 0; k < 3; k++) { pcm.acc0[k] = c.cm.a[k]; pcm.acc1[k] = c.cm.j[k]; }
        pcm.time = c.cm.t; pcm.dt = 0; pcm.mass = c.cm.m;
        pcm.changeover.setR(pcm.mass * Ptcl::mean_mass_inv, RIN_BASE, ROUT_BASE);
        pert.resize(c.s.size());
        for (size_t j = 0; j < c.s.size(); j++) {
            PtclH4& q = pert[j]; const Pert& r = c.s[j];
            q.mass = r.m; q.pos = PS::F64vec(r.x[0], r.x[1], r.x[2]); q.vel = PS::F64vec(r.v[0], r.v[1], r.v[2]);
            for (int k = 0; k < 3; k++) { q.acc0[k] = r.a[k]; q.acc1[k] = r.j[k]; }
            q.time = r.t; q.dt = 0; q.changeover.setR(r.rin, r.rout);
            g.perturber.neighbor_address.addMember(H4::NBAdr<PtclHard>(&q, (int)j));
        }
        g.perturber.n_neighbor_single = (int)c.s.size();
        g.perturber.n_neighbor_group = 0;
        if (c.soft) {
            std::memcpy((void*)&tt, c.tt.data(), sizeof(TidalTensor));
            g.perturber.soft_pert = &tt;
        }
        g.reserveIntegratorMem();
        g.info.generateBinaryTree(g.particles, am.interaction.gravitational_constant);
        g.perturber.calcSoftPertMin(g.info.getBinaryTreeRoot(), am.interaction.gravitational_constant);
        g.initialIntegration(c.t0);
    }
    ~Group() { g.perturber.soft_pert = NULL; }
};

static double nrm(const double* a) { return std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]); }
static double kappaOf(const Call& c) {
    double r[3], v[3];
    for (int k = 0; k < 3; k++) { r[k] = c.x[1][k] - c.x[0][k]; v[k] = c.v[1][k] - c.v[0][k]; }
    const double rr = nrm(r), vv = nrm(v);
    return (c.t1 - c.t0) * std::max(vv / rr, std::sqrt(c.G * (c.m[0] + c.m[1]) / (rr * rr * rr)));
}

// per-call output: fixed layout, NCOL doubles
enum { C_IDX, C_DT, C_KAPPA, C_X, C_TRIALS, C_REG, C_SHORT, C_OVER, C_ENER, C_FINAL, C_BISECT, C_FITFB, C_GUARD, C_APPR,
       C_NFORCE, C_PAIRS, C_TMISS, C_DE, C_EPOT, C_R, C_V = C_R + 3, C_SD = C_V + 3, C_RECSTEPS, C_RECDR, C_RECDV, C_NS,
       C_TMISSREL, C_NPC, C_PCACC, C_PCOVER, C_NCAP, C_KAPAPPR, NCOL36,
       C_NACC = NCOL36, C_DSREG, C_G0, C_DTLAST, C_DSLAST, C_DTMAX, C_WDTMAX, C_WDTLAST, C_DHMAX, C_DHLAST,
       C_EXDR, C_EXDV, C_MANOM, C_ROA, C_ECC, NCOL51 };
#ifdef STIG_RF_ROUND3
static const int NCOL = NCOL51;
#else
static const int NCOL = NCOL36;
#endif

static double runCall(Group& G, const Call& c, std::vector<double>& o) {
    auto& am = MGR.ar_manager;
    G.g.info.calcDsAndStepOption(am.step.getOrder(), am.interaction.gravitational_constant, am.ds_scale);
#ifdef AR_TIME_SYNC_SECANT
    const AR::TimeSyncSecantCount ts0 = AR::getTimeSyncSecantCountThread();
#endif
    const auto t0 = std::chrono::steady_clock::now();
    G.g.integrateToTime(c.t1);
    const double ns = std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count();
    o.assign(NCOL, 0.0);
#ifdef AR_TIME_SYNC_SECANT
    { const auto& ts1 = AR::getTimeSyncSecantCountThread();
      o[C_NCAP] = ts1.fallback_energy > ts0.fallback_energy ? 2 : ts1.fallback_kappa > ts0.fallback_kappa ? 1 : 0; }
#endif
    o[C_DT] = c.t1 - c.t0; o[C_KAPPA] = kappaOf(c);
    const long steps = (long)G.g.profile.step_count;
    o[C_TRIALS] = steps;
#ifndef STIG_RF_UNMODIFIED
    const auto& st = stig_rf::last();
    o[C_REG] = st.regular; o[C_SHORT] = st.short_acc; o[C_OVER] = st.over_rej; o[C_ENER] = st.energy_rej;
    o[C_FINAL] = st.final_; o[C_BISECT] = st.bisect; o[C_FITFB] = st.fit_fb; o[C_GUARD] = st.guard; o[C_APPR] = st.approach_steps;
    o[C_NPC] = st.npieces; o[C_PCACC] = st.pieces_acc; o[C_PCOVER] = st.piece_over; o[C_NCAP] = st.n_capped; o[C_KAPAPPR] = st.kappa_appr;
#ifdef STIG_RF_ROUND3
    o[C_NACC] = st.n_acc; o[C_DSREG] = st.ds_reg; o[C_G0] = st.g0; o[C_DTLAST] = st.dt_last; o[C_DSLAST] = st.ds_last; o[C_DTMAX] = st.dt_max;
    o[C_WDTMAX] = st.wdt_max; o[C_WDTLAST] = st.wdt_last; o[C_DHMAX] = st.dH_max; o[C_DHLAST] = st.dH_last;
    o[C_EXDR] = o[C_EXDV] = o[C_MANOM] = o[C_ROA] = o[C_ECC] = NAN;
#endif
#endif
    const int ncd = am.step.getCDPairSize();
    o[C_NFORCE] = (double)steps * ncd;
    o[C_PAIRS] = o[C_NFORCE] * (2.0 * c.s.size() + 1.0);
    o[C_TMISS] = G.g.getTime() - c.t1;
    o[C_TMISSREL] = o[C_TMISS] / (c.t1 - c.t0);
    o[C_DE] = G.g.getEnergyErrorSlowDown();
    o[C_EPOT] = G.g.getEpot();
    auto& p = G.g.particles;
    for (int k = 0; k < 3; k++) { o[C_R + k] = p[1].pos[k] - p[0].pos[k]; o[C_V + k] = p[1].vel[k] - p[0].vel[k]; }
    o[C_SD] = G.g.info.getBinaryTreeRoot().slowdown.getSlowDownFactor();
    o[C_NS] = ns;
    if (c.has_rec) {
        o[C_RECSTEPS] = c.rec_steps;
        double dr[3], dv[3], rr[3], rv[3];
        for (int k = 0; k < 3; k++) {
            rr[k] = c.rec_end[1][k] - c.rec_end[0][k]; rv[k] = c.rec_end[1][3 + k] - c.rec_end[0][3 + k];
            dr[k] = o[C_R + k] - rr[k]; dv[k] = o[C_V + k] - rv[k];
        }
        o[C_RECDR] = nrm(dr) / nrm(rr); o[C_RECDV] = nrm(dv) / nrm(rv);
    }
    return ns;
}

static double energyX(const Call& c) {   // E / |E_pot| of the relative orbit at the start
    double r[3], v[3]; for (int k = 0; k < 3; k++) { r[k] = c.x[1][k] - c.x[0][k]; v[k] = c.v[1][k] - c.v[0][k]; }
    const double mu = c.G * (c.m[0] + c.m[1]), ep = mu / nrm(r);
    return (0.5 * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]) - ep) / ep;
}

// ---- real records (layout of ar_cost_diag_inject.h / step_test.cxx) ----
static std::vector<Call> readReal(const char* fn, long& n_rec, long& n_skip) {
    std::vector<double> b;
    FILE* f = std::fopen(fn, "rb"); if (!f) { std::cerr << "cannot open " << fn << "\n"; std::exit(2); }
    std::fseek(f, 0, SEEK_END); b.resize(std::ftell(f) / 8); std::rewind(f);
    if (std::fread(b.data(), 8, b.size(), f) != b.size()) std::exit(2);
    std::fclose(f);
    std::vector<Call> out; n_rec = 0; n_skip = 0;
    size_t pos = 0;
    while (pos < b.size()) {
        const size_t len = (size_t)b[pos], stop = pos + 1 + len;
        size_t k = pos + 1;
        auto get = [&]() { return b[k++]; };
        Call c;
        auto h4 = [&](Pert& q) { q.m = get(); for (double& a : q.x) a = get(); for (double& a : q.v) a = get(); for (double& a : q.a) a = get(); for (double& a : q.j) a = get(); q.t = get(); };
        auto ch = [&](double& rin, double& rout) { rin = get(); rout = get(); get(); get(); };
        c.G = get(); c.eps2 = get(); c.t0 = get(); c.t1 = get(); c.sd = get();
        h4(c.cm);
        for (int i = 0; i < 2; i++) { c.m[i] = get(); for (double& a : c.x[i]) a = get(); for (double& a : c.v[i]) a = get(); ch(c.rin[i], c.rout[i]); get(); get(); get(); }
        c.soft = get() > 0;
        if (c.soft) { const int m = (int)get(); if ((size_t)m * 8 != sizeof(TidalTensor)) { std::cerr << "TidalTensor size\n"; std::exit(2); } for (int i = 0; i < m; i++) c.tt.push_back(get()); }
        const int ns = (int)get(), ng = (int)get();
        c.s.resize(ns);
        for (auto& q : c.s) { h4(q); ch(q.rin, q.rout); }
        for (int i = 0; i < ng; i++) { Pert q; h4(q); const int m = (int)get(); for (int e = 0; e < m; e++) { get(); double a, b2; ch(a, b2); } }
        c.ngroup = ng;
        get(); c.rec_steps = get(); c.rec_tend = get();
        for (int i = 0; i < 2; i++) for (double& a : c.rec_end[i]) a = get();
        c.has_rec = true;
        if (k != stop) { std::cerr << "record " << n_rec << ": length mismatch\n"; std::exit(2); }
        n_rec++; pos = stop;
        if (ng > 0) { n_skip++; continue; }   // group perturbers: not rebuilt here
        out.push_back(std::move(c));
    }
    return out;
}

// ---- Kepler helpers for synthetic calls (G = 1 units of the benchmark) ----
struct Orbit { double M, a, e; };   // a < 0 for hyperbolic
// state at time tau after pericentre, in the orbital plane (x towards pericentre)
static void kepler(const Orbit& o, double tau, double r[3], double v[3]) {
    const double mu = o.M;
    if (o.e < 1) {
        const double n = std::sqrt(mu / (o.a * o.a * o.a));
        double Mn = std::fmod(n * tau, 2 * PI); if (Mn < -PI) Mn += 2 * PI; if (Mn > PI) Mn -= 2 * PI;
        double E = o.e > 0.8 ? (Mn >= 0 ? PI : -PI) : Mn;
        for (int it = 0; it < 100; it++) { const double d = (E - o.e * std::sin(E) - Mn) / (1 - o.e * std::cos(E)); E -= d; if (std::fabs(d) < 1e-15) break; }
        const double cE = std::cos(E), sE = std::sin(E), b = o.a * std::sqrt(1 - o.e * o.e), rr = o.a * (1 - o.e * cE);
        r[0] = o.a * (cE - o.e); r[1] = b * sE; r[2] = 0;
        const double Ed = n / (1 - o.e * cE);
        v[0] = -o.a * sE * Ed; v[1] = b * cE * Ed; v[2] = 0; (void)rr;
    } else {
        const double A = -o.a, n = std::sqrt(mu / (A * A * A)), Mn = n * tau;
        double H = std::asinh(Mn / o.e);
        for (int it = 0; it < 200; it++) { const double d = (o.e * std::sinh(H) - H - Mn) / (o.e * std::cosh(H) - 1); H -= d; if (std::fabs(d) < 1e-15) break; }
        const double cH = std::cosh(H), sH = std::sinh(H), b = A * std::sqrt(o.e * o.e - 1);
        r[0] = A * (o.e - cH); r[1] = b * sH; r[2] = 0;
        const double Hd = n / (o.e * cH - 1);
        v[0] = -A * sH * Hd; v[1] = b * cH * Hd; v[2] = 0;
    }
}
static void rotate(std::mt19937_64& rng, double r[3], double v[3]) {
    std::uniform_real_distribution<double> U(0, 1);
    const double w = 2 * PI * U(rng), O = 2 * PI * U(rng), ci = 2 * U(rng) - 1, si = std::sqrt(1 - ci * ci);
    auto rot = [&](double* x) {
        double a0 = std::cos(w) * x[0] - std::sin(w) * x[1], a1 = std::sin(w) * x[0] + std::cos(w) * x[1], a2 = x[2];
        double b1 = ci * a1 - si * a2, b2 = si * a1 + ci * a2;
        x[0] = std::cos(O) * a0 - std::sin(O) * b1; x[1] = std::sin(O) * a0 + std::cos(O) * b1; x[2] = b2;
    };
    rot(r); rot(v);
}
static const double M1 = 150 * 1e-4, M2 = 1e-4, A0 = 0.00535, DT_TREE = 0.001953125;
static double rinOf(double m) { return RIN * std::max(std::cbrt(m / MMEAN), 1.0); }
static void setPair(Call& c, const double r[3], const double v[3]) {
    c.G = 1; c.eps2 = 0; c.m[0] = M1; c.m[1] = M2; const double M = M1 + M2;
    for (int k = 0; k < 3; k++) {
        c.x[0][k] = -M2 / M * r[k]; c.x[1][k] = M1 / M * r[k];
        c.v[0][k] = -M2 / M * v[k]; c.v[1][k] = M1 / M * v[k];
    }
    for (int i = 0; i < 2; i++) { c.rin[i] = rinOf(c.m[i]); c.rout[i] = c.rin[i] * 10; }
    c.cm = Pert(); c.cm.m = M; c.cm.t = c.t0;
}
static double kappaRate(const double r[3], const double v[3]) {
    const double rr = nrm(r);
    return std::max(nrm(v) / rr, std::sqrt((M1 + M2) / (rr * rr * rr)));
}
// third round: analytic Kepler propagation of a relative state by tau (bound orbits), f and g functions in long double
static void keplerProp(double mu_, const double* r0d, const double* v0d, double tau_, double* r1d, double* v1d) {
    typedef long double LD;
    const LD mu = mu_, tau = tau_;
    LD r0[3], v0[3]; for (int k = 0; k < 3; k++) { r0[k] = r0d[k]; v0[k] = v0d[k]; }
    const LD R0 = std::sqrt(r0[0] * r0[0] + r0[1] * r0[1] + r0[2] * r0[2]);
    const LD V2 = v0[0] * v0[0] + v0[1] * v0[1] + v0[2] * v0[2];
    const LD a = 1 / (2 / R0 - V2 / mu);
    if (!(a > 0)) { for (int k = 0; k < 3; k++) r1d[k] = v1d[k] = NAN; return; }
    const LD n = std::sqrt(mu / (a * a * a)), sig = (r0[0] * v0[0] + r0[1] * v0[1] + r0[2] * v0[2]) / std::sqrt(mu * a);
    const LD ec = 1 - R0 / a;   // e cos E0
    LD x = n * tau;             // dE
    for (int it = 0; it < 100; it++) {
        const LD s2 = std::sin(x / 2), omc = 2 * s2 * s2, sx = std::sin(x);
        const LD F = x - ec * sx + sig * omc - n * tau, dF = 1 - ec * std::cos(x) + sig * sx;
        const LD d = F / dF; x -= d;
        if (std::fabs(d) <= 1e-19L * std::max(LD(1e-30), std::fabs(x))) break;
    }
    const LD s2 = std::sin(x / 2), omc = 2 * s2 * s2, sx = std::sin(x);
    LD xms;   // x - sin x without cancellation
    if (std::fabs(x) < 0.1L) { const LD x2 = x * x; xms = x * x2 / 6 * (1 - x2 / 20 * (1 - x2 / 42 * (1 - x2 / 72 * (1 - x2 / 110)))); }
    else xms = x - sx;
    const LD f = 1 - a / R0 * omc, g = tau - xms / n;
    LD r1[3]; for (int k = 0; k < 3; k++) r1[k] = f * r0[k] + g * v0[k];
    const LD R1 = std::sqrt(r1[0] * r1[0] + r1[1] * r1[1] + r1[2] * r1[2]);
    const LD fd = -std::sqrt(mu * a) / (R1 * R0) * sx, gd = 1 - a / R1 * omc;
    for (int k = 0; k < 3; k++) { r1d[k] = (double)r1[k]; v1d[k] = (double)(fd * r0[k] + gd * v0[k]); }
}
static Call makeSynth(int set, std::mt19937_64& rng) {
    std::uniform_real_distribution<double> U(0, 1);
    auto logu = [&](double a, double b) { return std::exp(std::log(a) + (std::log(b) - std::log(a)) * U(rng)); };
    Call c; double r[3], v[3], L = 0; Orbit o{M1 + M2, A0, 0};
    if (set == 1) {   // e = 0.99 near pericentre
        o.e = 0.99; L = logu(std::ldexp(1.0, -20), std::ldexp(1.0, -12));
        const double tau = (-1.5 + 2.0 * U(rng)) * L;
        kepler(o, tau, r, v);
    } else if (set == 2) {   // unbound flyby through pericentre
        o.e = 1.001 + 2.0 * U(rng); const double q = logu(1e-4, 2e-3); o.a = -q / (o.e - 1);
        L = logu(1e-6, 1e-3);
        kepler(o, -(0.2 + 1.0 * U(rng)) * L, r, v);
    } else if (set >= 5 && set <= 7) {   // third round: Kepler e = 0.5 / 0.91 / 0.99, random phase, L log-uniform
        o.e = set == 5 ? 0.5 : (set == 6 ? 0.91 : 0.99);
        const double P = 2 * PI * std::sqrt(A0 * A0 * A0 / o.M);
        kepler(o, P * U(rng), r, v);
        L = logu(std::ldexp(1.0, -24), 0.9 * DT_TREE);
    } else {   // 3: kappa in [0.3, 3]; 4: kappa in [1e-6, 1e-3]; bound e in [0, 0.95], random phase
        o.e = 0.95 * U(rng);
        const double P = 2 * PI * std::sqrt(A0 * A0 * A0 / o.M);
        kepler(o, P * U(rng), r, v);
        const double kap = set == 3 ? logu(0.3, 3.0) : logu(1e-6, 1e-3);
        L = kap / kappaRate(r, v);
    }
    rotate(rng, r, v);
    L = std::min(L, 0.9 * DT_TREE);
    c.t0 = (DT_TREE - L) * U(rng); c.t1 = c.t0 + L;   // calls sit inside a tree step as in PeTar
    setPair(c, r, v);
    return c;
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
struct FallbackCfg;
static void setFallback(const std::string& s);
static void setVariant(const char* spec) {
#ifndef STIG_RF_UNMODIFIED
    if (std::strncmp(spec, "fb:", 3) == 0) { setFallback(spec); return; }
    if (stig_rf::configure(spec) < 0) { std::cerr << "bad variant spec " << spec << "\n"; std::exit(2); }
#else
    if (std::atoi(spec) != 0) { std::cerr << "unmodified build: only variant 0\n"; std::exit(2); }
#endif
}

// ---- long-run tests (fix test) ----
static void elements(double mu, const double* x, const double* u, double& a, double& e, double& E, double& Mn) {
    const double R = nrm(x); E = 0.5 * (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]) - mu / R; a = -mu / (2 * E);
    const double h[3] = {x[1] * u[2] - x[2] * u[1], x[2] * u[0] - x[0] * u[2], x[0] * u[1] - x[1] * u[0]};
    const double h2 = h[0] * h[0] + h[1] * h[1] + h[2] * h[2]; e = std::sqrt(std::max(0.0, 1 - h2 / (mu * a)));
    const double rv = x[0] * u[0] + x[1] * u[1] + x[2] * u[2];
    const double cE = (1 - R / a) / e, sE = rv / (e * std::sqrt(mu * a));
    const double EE = std::atan2(sE, cE); Mn = EE - e * sE;
}
static void lrl(double mu, const double* r, const double* v, double* A) {   // Laplace-Runge-Lenz vector / mu
    const double h[3] = {r[1] * v[2] - r[2] * v[1], r[2] * v[0] - r[0] * v[2], r[0] * v[1] - r[1] * v[0]};
    const double R = std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
    const double vh[3] = {v[1] * h[2] - v[2] * h[1], v[2] * h[0] - v[0] * h[2], v[0] * h[1] - v[1] * h[0]};
    for (int k = 0; k < 3; k++) A[k] = vh[k] / mu - r[k] / R;
}
static double wrapPi(double x) { x = std::fmod(x, 2 * PI); if (x > PI) x -= 2 * PI; if (x < -PI) x += 2 * PI; return x; }

// N-member isolated group (no perturbers), c.m. at rest at the origin
struct GroupN {
    ARInt g;
    void build(const std::vector<double>& m, const std::vector<std::array<double, 6>>& s, double t0) {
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
        pcm.changeover.setR(pcm.mass * Ptcl::mean_mass_inv, RIN_BASE, ROUT_BASE);
        g.perturber.n_neighbor_single = 0; g.perturber.n_neighbor_group = 0;
        g.reserveIntegratorMem();
        g.info.generateBinaryTree(g.particles, am.interaction.gravitational_constant);
        g.perturber.calcSoftPertMin(g.info.getBinaryTreeRoot(), am.interaction.gravitational_constant);
        g.initialIntegration(t0);
    }
    // state in the c.m. frame
    void get(std::vector<std::array<double, 6>>& s) const {
        const int n = g.particles.getSize(); s.resize(n);
        for (int i = 0; i < n; i++) { const auto& p = g.particles[i]; s[i] = {p.pos[0], p.pos[1], p.pos[2], p.vel[0], p.vel[1], p.vel[2]}; }
    }
    double maxSlowDown() const {
        double sd = 1; for (int i = 0; i < g.info.binarytree.getSize(); i++) sd = std::max(sd, (double)g.info.binarytree[i].slowdown.getSlowDownFactor());
        return sd;
    }
};
struct LongStat { long trials = 0, calls = 0, over = 0, shrt = 0, bis = 0, pcover = 0, maxtr = 0, miss = 0; double ns = 0, maxmiss = 0, maxsd = 1; std::vector<long> trv;
                  long fb_kappa = 0, fb_energy = 0, fb_trials = 0; };
// third round: fallback to V0 in the long runs ("fb:<kappa_max>:<dE_max>:<spec>")
struct FallbackCfg { bool on = false; std::string spec; double kmax = 1e300, emax = 1e300; };
static FallbackCfg FB;
static double omegaOf(const ARInt& g) {   // max over pairs of max(|v|/|r|, sqrt(G m/r^3))
    const int n = g.particles.getSize(); double w = 0;
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) {
        double dx[3], dv[3];
        for (int k = 0; k < 3; k++) { dx[k] = g.particles[j].pos[k] - g.particles[i].pos[k]; dv[k] = g.particles[j].vel[k] - g.particles[i].vel[k]; }
        const double r = nrm(dx);
        w = std::max(w, std::max(nrm(dv) / r, std::sqrt((g.particles[i].mass + g.particles[j].mass) / (r * r * r))));
    }
    return w;
}
// gt_drift_inv through the backup buffer (index 13 with AR_TTL and AR_SLOWDOWN_TREE)
static double BKBUF[4096];
static const int BK_GT = 13;
static double getGT(ARInt& g) { g.backupIntData(BKBUF); return BKBUF[BK_GT]; }
static void setGT(ARInt& g, double gt) { g.backupIntData(BKBUF); BKBUF[BK_GT] = gt; g.restoreIntData(BKBUF); }
static void setFallback(const std::string& s) {
    const size_t a = s.find(':', 3), b = s.find(':', a + 1);
    FB.on = true; FB.kmax = std::atof(s.substr(3, a - 3).c_str()); FB.emax = std::atof(s.substr(a + 1, b - a - 1).c_str()); FB.spec = s.substr(b + 1);
#ifndef STIG_RF_UNMODIFIED
    if (stig_rf::configure(FB.spec.c_str()) < 0) { std::cerr << "bad fallback spec " << s << "\n"; std::exit(2); }
#endif
    std::fprintf(stderr, "fallback: spec %s, kappa_max %g, dE_max %g\n", FB.spec.c_str(), FB.kmax, FB.emax);
}

#ifdef RF3_MOD
// one call on an isolated group built from s at time T0, integrated to T1 (gt_drift_inv set to gt_in unless NaN);
// s is advanced; tmiss = reached time - T1
struct CallRes { long trials = 0; double tmiss = 0, gt_end = 0; stig_rf::Stat st; std::vector<double> ds; };
static CallRes oneCall(const std::vector<double>& m, std::vector<std::array<double, 6>>& s, double T0, double T1, double gt_in,
                       const char* spec, bool rec, const std::vector<double>* replay_ds = nullptr) {
    GroupN G; G.build(m, s, T0);
    if (!std::isnan(gt_in)) setGT(G.g, gt_in);
    auto& am = MGR.ar_manager;
    stig_rf::configure(spec);
    if (replay_ds) stig_rf::replay() = *replay_ds;
    stig_rf::rec().clear(); stig_rf::rec_on() = rec;
    G.g.info.calcDsAndStepOption(am.step.getOrder(), am.interaction.gravitational_constant, am.ds_scale);
    G.g.integrateToTime(T1);
    stig_rf::rec_on() = false;
    CallRes r; r.trials = (long)G.g.profile.step_count; r.tmiss = G.g.getTime() - T1; r.st = stig_rf::last(); r.gt_end = getGT(G.g);
    if (rec) for (size_t i = 0; i < stig_rf::rec().size(); i += 2) r.ds.push_back(stig_rf::rec()[i]);
    G.get(s);
    return r;
}
static void revVel(std::vector<std::array<double, 6>>& s) { for (auto& q : s) for (int k = 3; k < 6; k++) q[k] = -q[k]; }
static std::vector<double> reversed(const std::vector<double>& v) { return std::vector<double>(v.rbegin(), v.rend()); }
#endif
// run ncalls calls of L from the state s (masses m); the group is re-created every per_tree calls and keeps its time
// offset. Returns the state and the elapsed time; on_check(icall, elapsed, state) at checkpoints (1-based call counts)
template <class F>
static double runLong(const std::vector<double>& m, std::vector<std::array<double, 6>>& s, long ncalls, double L, LongStat& ls, F on_check) {
    const int per_tree = 128;
    double off = 0;   // time of the current group relative to the tree-step start (end-time miss carried over)
    long icall = 0, itree = 0;
    std::vector<double> o; o.reserve(64);
    while (icall < ncalls) {
        GroupN G; G.build(m, s, off);
        auto& am = MGR.ar_manager;
        int k = 0;
        for (; k < per_tree && icall < ncalls; k++, icall++) {
            G.g.info.calcDsAndStepOption(am.step.getOrder(), am.interaction.gravitational_constant, am.ds_scale);
            double fb_buf[512]; double fb_de0 = 0; bool fb_var = false;
#ifndef STIG_RF_UNMODIFIED
            if (FB.on) {
                fb_var = !(L * omegaOf(G.g) > FB.kmax);
                if (!fb_var) ls.fb_kappa++;
                stig_rf::configure(fb_var ? FB.spec.c_str() : "0");
                G.g.backupIntData(fb_buf); fb_de0 = G.g.getEnergyErrorSlowDown();
            }
#endif
            const auto t0 = std::chrono::steady_clock::now();
            G.g.integrateToTime((k + 1) * L);
            long d_extra = 0;
#ifndef STIG_RF_UNMODIFIED
            if (FB.on && fb_var && std::fabs((G.g.getEnergyErrorSlowDown() - fb_de0) / G.g.getEpot()) > FB.emax) {
                d_extra = (long)G.g.profile.step_count;
                G.g.restoreIntData(fb_buf);
                stig_rf::configure("0");
                G.g.info.calcDsAndStepOption(am.step.getOrder(), am.interaction.gravitational_constant, am.ds_scale);
                G.g.integrateToTime((k + 1) * L);
                ls.fb_energy++; ls.fb_trials += d_extra;
            }
#endif
            ls.ns += std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count();
            const long d = (long)G.g.profile.step_count + d_extra;   // steps of this call
            ls.trials += d; ls.calls++; ls.maxtr = std::max(ls.maxtr, d); ls.trv.push_back(d);
            const double miss = G.g.getTime() - (k + 1) * L;
            ls.maxmiss = std::max(ls.maxmiss, std::fabs(miss));
            if (std::fabs(miss) > 1.1102230246251565e-16) ls.miss++;
#ifndef STIG_RF_UNMODIFIED
            const auto& st = stig_rf::last(); ls.over += st.over_rej; ls.shrt += st.short_acc; ls.bis += st.bisect; ls.pcover += st.piece_over;
#endif
            ls.maxsd = std::max(ls.maxsd, G.maxSlowDown());
            const long c1 = icall + 1;
            bool chk = false; for (long q = 1000; q <= c1; q *= 10) if (q == c1) chk = true;
            if (chk || c1 == ncalls) { G.get(s); on_check(c1, itree * per_tree * L + G.g.getTime(), s); }
        }
        G.get(s); off = G.g.getTime() - k * L; itree++;
    }
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 2) { std::cerr << "see header for usage\n"; return 2; }
    const std::string mode(argv[1]);
    if (mode == "params" && argc > 2) {
        openMgr(argv[2], 1.0); MGR.ar_manager.print(std::cout);
        std::cout << "cd_pair_size " << MGR.ar_manager.step.getCDPairSize() << " r_in_base " << MGR.r_in_base << " r_out_base " << MGR.r_out_base << "\n";
        for (int i = 0; i < MGR.ar_manager.step.getCDPairSize(); i++) std::cout << "sorted cumsum ck " << i << " " << MGR.ar_manager.step.getSortCumSumCK(i) << " idx " << MGR.ar_manager.step.getSortCumSumCKIndex(i) << "\n";
        return 0;
    }
    std::vector<double> o; double tot_ns = 0; long ncall = 0;
#ifdef AR_TIME_SYNC_SECANT
    { const char* e = std::getenv("RF_TS_OFF"); if (e && std::atoi(e) == 1) MGR.ar_manager.time_sync_secant.enabled = false; }
#endif
#if defined(STIG_RF_ROUND3) && !defined(STIG_RF_UNMODIFIED)
    { const char* e = std::getenv("RF_STATS"); stig_rf::stats_on() = !(e && std::atoi(e) == 0); }   // off for timing runs
#endif
    if (mode == "real" && argc >= 7) {
        openMgr(argv[2], std::atof(argv[6]));
        if (argc > 7) { RIN_BASE = std::atof(argv[7]); ROUT_BASE = 10 * RIN_BASE; }
        setVariant(argv[5]);
        long nrec, nskip; auto calls = readReal(argv[3], nrec, nskip);
#ifdef STIG_RF_ROUND3
        // RF_NOPERT=1: drop the perturbers and the tidal tensor (isolated pair from the recorded start state); the end
        // state is then compared with the analytic orbit (bound pairs; calls whose slowdown factor becomes > 1 without
        // perturbers do not follow the analytic orbit and are left out in the report)
        const bool nopert = std::getenv("RF_NOPERT") && std::atoi(std::getenv("RF_NOPERT")) == 1;
        if (nopert) for (auto& c : calls) { c.s.clear(); c.soft = false; c.tt.clear(); for (int k = 0; k < 3; k++) c.cm.a[k] = c.cm.j[k] = 0; }
#endif
        FILE* fo = std::fopen(argv[4], "wb"); if (!fo) return 2;
        for (size_t i = 0; i < calls.size(); i++) {
            Group G; G.build(calls[i]);
            tot_ns += runCall(G, calls[i], o);
            o[C_IDX] = (double)i; o[C_X] = energyX(calls[i]);
#ifdef STIG_RF_ROUND3
            if (nopert) {
                const Call& c = calls[i];
                double r0[3], v0[3], re[3], ve[3], dr[3], dv[3];
                for (int k = 0; k < 3; k++) { r0[k] = c.x[1][k] - c.x[0][k]; v0[k] = c.v[1][k] - c.v[0][k]; }
                keplerProp(c.G * (c.m[0] + c.m[1]), r0, v0, G.g.getTime() - c.t0, re, ve);
                for (int k = 0; k < 3; k++) { dr[k] = o[C_R + k] - re[k]; dv[k] = o[C_V + k] - ve[k]; }
                o[C_EXDR] = nrm(dr) / nrm(re); o[C_EXDV] = nrm(dv) / nrm(ve);
                double a, e, E, Mn; elements(c.G * (c.m[0] + c.m[1]), r0, v0, a, e, E, Mn);
                o[C_MANOM] = Mn; o[C_ROA] = nrm(r0) / a; o[C_ECC] = e;
            }
#endif
            std::fwrite(o.data(), 8, NCOL, fo); ncall++;
        }
        std::fclose(fo);
        std::fprintf(stderr, "records %ld, skipped (group perturbers) %ld, replayed %ld\n", nrec, nskip, ncall);
    } else if (mode == "synth" && argc >= 9) {
        openMgr(argv[2], std::atof(argv[8]));
        const int set = std::atoi(argv[3]); std::mt19937_64 rng(std::atoll(argv[4])); const long n = std::atol(argv[5]);
        setVariant(argv[7]);
        FILE* fo = std::fopen(argv[6], "wb"); if (!fo) return 2;
        for (long i = 0; i < n; i++) {
            Call c = makeSynth(set, rng);
            Group G; G.build(c);
            tot_ns += runCall(G, c, o);
            o[C_IDX] = (double)i; o[C_X] = energyX(c);
#ifdef STIG_RF_ROUND3
            if (set >= 5) {
                double r0[3], v0[3], re[3], ve[3], dr[3], dv[3];
                for (int k = 0; k < 3; k++) { r0[k] = c.x[1][k] - c.x[0][k]; v0[k] = c.v[1][k] - c.v[0][k]; }
                keplerProp(c.G * (c.m[0] + c.m[1]), r0, v0, G.g.getTime() - c.t0, re, ve);
                for (int k = 0; k < 3; k++) { dr[k] = o[C_R + k] - re[k]; dv[k] = o[C_V + k] - ve[k]; }
                o[C_EXDR] = nrm(dr) / nrm(re); o[C_EXDV] = nrm(dv) / nrm(ve);
                double a, e, E, Mn; elements(c.G * (c.m[0] + c.m[1]), r0, v0, a, e, E, Mn);
                o[C_MANOM] = Mn; o[C_ROA] = nrm(r0) / a; o[C_ECC] = e;
            }
#endif
            std::fwrite(o.data(), 8, NCOL, fo); ncall++;
        }
        std::fclose(fo);
    } else if (mode == "drift" && argc >= 9) {
        // e = 0.91, a = A0, call length 2^-16, 128 calls per tree step; the group is re-created at each tree step
        openMgr(argv[2], std::atof(argv[8]));
        std::mt19937_64 rng(std::atoll(argv[3])); const int nconf = std::atoi(argv[4]); const long ncalls = std::atol(argv[5]);
        setVariant(argv[7]);
        FILE* fo = std::fopen(argv[6], "wb"); if (!fo) return 2;
        const double L = std::ldexp(1.0, -16); const int per_tree = (int)std::lround(DT_TREE / L);
        std::uniform_real_distribution<double> U(0, 1);
        for (int ic = 0; ic < nconf; ic++) {
            Orbit orb{M1 + M2, A0, 0.91};
            const double P = 2 * PI * std::sqrt(A0 * A0 * A0 / orb.M), tau0 = P * U(rng);
            double r[3], v[3]; kepler(orb, tau0, r, v);
            // keep the rotation to compare with the exact orbit at the end
            std::mt19937_64 rr(rng()); std::mt19937_64 rr2 = rr;
            rotate(rr, r, v);
            Call c; c.t0 = 0; c.t1 = L; setPair(c, r, v);
            long trials = 0, over = 0, shrt = 0, bis = 0; double dtsum = 0, maxmiss = 0, ns = 0;
            long icall = 0;
            while (icall < ncalls) {
                Group G; G.build(c);
                for (int k = 0; k < per_tree && icall < ncalls; k++, icall++) {
                    Call ck = c; ck.t0 = k * L; ck.t1 = (k + 1) * L;
                    ns += runCall(G, ck, o);
                    trials += (long)o[C_TRIALS]; over += (long)o[C_OVER]; shrt += (long)o[C_SHORT]; bis += (long)o[C_BISECT];
                    maxmiss = std::max(maxmiss, std::fabs(o[C_TMISS]));
                }
                dtsum += o[C_TMISS];   // only the miss at the tree-step boundary is lost (time restarts at 0)
                // new group at the next tree step from the current state (time restarts at 0)
                auto& p = G.g.particles;
                double rn[3], vn[3]; for (int k = 0; k < 3; k++) { rn[k] = p[1].pos[k] - p[0].pos[k]; vn[k] = p[1].vel[k] - p[0].vel[k]; }
                setPair(c, rn, vn);
            }
            tot_ns += ns; ncall += ncalls;
            // exact orbit at the end (elapsed ncalls * L, ignoring the tiny end-time misses which are summed in dtsum)
            double re[3], ve[3]; kepler(orb, tau0 + ncalls * L, re, ve); rotate(rr2, re, ve);
            double r1[3], v1[3]; for (int k = 0; k < 3; k++) { r1[k] = c.x[1][k] - c.x[0][k]; v1[k] = c.v[1][k] - c.v[0][k]; }
            auto elem = [&](const double* x, const double* u, double& a, double& e, double& E) {
                const double mu = M1 + M2, R = nrm(x); E = 0.5 * (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]) - mu / R; a = -mu / (2 * E);
                const double h[3] = {x[1] * u[2] - x[2] * u[1], x[2] * u[0] - x[0] * u[2], x[0] * u[1] - x[1] * u[0]};
                const double h2 = h[0] * h[0] + h[1] * h[1] + h[2] * h[2]; e = std::sqrt(std::max(0.0, 1 - h2 / (mu * a)));
            };
            double a0, e0, E0, a1, e1, E1; double r0[3], v0[3]; kepler(orb, tau0, r0, v0);
            elem(r0, v0, a0, e0, E0); elem(r1, v1, a1, e1, E1);
            double dr[3], dv[3]; for (int k = 0; k < 3; k++) { dr[k] = r1[k] - re[k]; dv[k] = v1[k] - ve[k]; }
            std::vector<double> row = {(double)ic, (a1 - a0) / a0, e1 - e0, (E1 - E0) / std::fabs(E0), nrm(dr) / nrm(re), nrm(dv) / nrm(ve),
                                       (double)trials, (double)over, (double)shrt, (double)bis, dtsum, maxmiss, ns,
                                       r1[0], r1[1], r1[2], v1[0], v1[1], v1[2]};
            std::fwrite(row.data(), 8, row.size(), fo);
        }
        std::fclose(fo);
    } else if ((mode == "longkep" || mode == "revers") && argc >= 10) {
        // isolated IMBH-star Kepler orbit, a = A0 (period 0.02), e given, calls of 2^-16
        openMgr(argv[2], std::atof(argv[9]));
        const double ecc = std::atof(argv[3]); std::mt19937_64 rng(std::atoll(argv[4]));
        const int nconf = std::atoi(argv[5]); const long ncalls = std::atol(argv[6]);
        setVariant(argv[8]);
        FILE* fo = std::fopen(argv[7], "wb"); if (!fo) return 2;
        const double L = std::ldexp(1.0, -16), mu = M1 + M2;
        std::uniform_real_distribution<double> U(0, 1);
        const std::vector<double> m = {M1, M2};
        auto toState = [&](const double* r, const double* v) {
            std::vector<std::array<double, 6>> s(2);
            for (int k = 0; k < 3; k++) { s[0][k] = -M2 / mu * r[k]; s[1][k] = M1 / mu * r[k]; s[0][3 + k] = -M2 / mu * v[k]; s[1][3 + k] = M1 / mu * v[k]; }
            return s;
        };
        auto rel = [&](const std::vector<std::array<double, 6>>& s, double* r, double* v) { for (int k = 0; k < 3; k++) { r[k] = s[1][k] - s[0][k]; v[k] = s[1][3 + k] - s[0][3 + k]; } };
        for (int ic = 0; ic < nconf; ic++) {
            Orbit orb{mu, A0, ecc};
            const double P = 2 * PI * std::sqrt(A0 * A0 * A0 / mu), tau0 = P * U(rng);
            double r0[3], v0[3]; kepler(orb, tau0, r0, v0);
            std::mt19937_64 rr(rng()); std::mt19937_64 rr2 = rr;
            rotate(rr, r0, v0);
            auto s = toState(r0, v0);
            double rs[3], vs[3]; rel(s, rs, vs);   // initial relative state as stored (after the c.m. split)
            double a0, e0, E0, M0; elements(mu, rs, vs, a0, e0, E0, M0);
            LongStat ls;
            if (mode == "longkep") {
                // rows at checkpoints: conf, calls, elapsed, da/a, de, dE/E, dM (phase, rad), |dr|/|r|, |dv|/|v| vs exact
                runLong(m, s, ncalls, L, ls, [&](long c, double el, const std::vector<std::array<double, 6>>& st) {
                    double r1[3], v1[3]; rel(st, r1, v1);
                    double re[3], ve[3]; kepler(orb, tau0 + el, re, ve); std::mt19937_64 q = rr2; rotate(q, re, ve);
                    double a1, e1, E1, Mi, ae, ee, Ee, Me; elements(mu, r1, v1, a1, e1, E1, Mi); elements(mu, re, ve, ae, ee, Ee, Me);
                    double dr[3], dv[3]; for (int k = 0; k < 3; k++) { dr[k] = r1[k] - re[k]; dv[k] = v1[k] - ve[k]; }
                    const double row[16] = {(double)ic, (double)c, el, (a1 - a0) / a0, e1 - e0, (E1 - E0) / std::fabs(E0), wrapPi(Mi - Me), nrm(dr) / nrm(re), nrm(dv) / nrm(ve),
                                            (double)ls.trials / ls.calls, (double)ls.maxtr, (double)ls.miss, ls.maxmiss, ls.ns, (double)ls.bis, ls.maxsd};
                    std::fwrite(row, 8, 16, fo);
                });
            } else {
                // forward ncalls, reverse velocities (new group), ncalls again, reverse back; distance from the start
                runLong(m, s, ncalls, L, ls, [](long, double, const std::vector<std::array<double, 6>>&) {});
                for (auto& q : s) for (int k = 3; k < 6; k++) q[k] = -q[k];
                runLong(m, s, ncalls, L, ls, [](long, double, const std::vector<std::array<double, 6>>&) {});
                for (auto& q : s) for (int k = 3; k < 6; k++) q[k] = -q[k];
                double r1[3], v1[3]; rel(s, r1, v1);
                double dr[3], dv[3]; for (int k = 0; k < 3; k++) { dr[k] = r1[k] - rs[k]; dv[k] = v1[k] - vs[k]; }
                double a1, e1, E1, M1x; elements(mu, r1, v1, a1, e1, E1, M1x);
                const double row[10] = {(double)ic, nrm(dr) / nrm(rs), nrm(dv) / nrm(vs), (E1 - E0) / std::fabs(E0), wrapPi(M1x - M0),
                                        (double)ls.trials / ls.calls, (double)ls.maxtr, (double)ls.miss, ls.ns, ls.maxsd};
                std::fwrite(row, 8, 10, fo);
            }
            tot_ns += ls.ns; ncall += ls.calls;
        }
        std::fclose(fo);
    } else if (mode == "triple" && argc >= 9) {
        // IMBH (150 m*) + inner star-star binary (1e-4 + 1e-4), a_in = 2e-4, e_in = 0.1; outer a = A0, e_out = 0.1;
        // mutual inclination 30 deg, random phases and orientation; calls of 2^-16
        openMgr(argv[2], std::atof(argv[8]));
        std::mt19937_64 rng(std::atoll(argv[3])); const int nconf = std::atoi(argv[4]); const long ncalls = std::atol(argv[5]);
        setVariant(argv[7]);
        FILE* fo = std::fopen(argv[6], "wb"); if (!fo) return 2;
        const double L = std::ldexp(1.0, -16), mb = 2e-4, Mt = M1 + mb;
        const std::vector<double> m = {M1, M2, M2};
        std::uniform_real_distribution<double> U(0, 1);
        for (int ic = 0; ic < nconf; ic++) {
            Orbit oi{mb, 2e-4, 0.1}, oo{Mt, A0, 0.1};
            double ri[3], vi[3], ro[3], vo[3];
            kepler(oi, 2 * PI * std::sqrt(oi.a * oi.a * oi.a / oi.M) * U(rng), ri, vi);
            kepler(oo, 2 * PI * std::sqrt(oo.a * oo.a * oo.a / oo.M) * U(rng), ro, vo);
            // inner plane tilted by 30 deg about the x axis, then a common random rotation
            const double ci = std::cos(PI / 6), si = std::sin(PI / 6);
            auto tilt = [&](double* x) { const double y = ci * x[1] - si * x[2], z = si * x[1] + ci * x[2]; x[1] = y; x[2] = z; };
            tilt(ri); tilt(vi);
            std::mt19937_64 rr(rng()); std::mt19937_64 rr2 = rr;
            rotate(rr, ri, vi); rotate(rr2, ro, vo);   // same rotation (same seed) for both orbits
            std::vector<std::array<double, 6>> s(3);
            for (int k = 0; k < 3; k++) {
                // ro: binary c.m. relative to the IMBH
                const double xb = M1 / Mt * ro[k], vb = M1 / Mt * vo[k];
                s[0][k] = -mb / Mt * ro[k]; s[0][3 + k] = -mb / Mt * vo[k];
                s[1][k] = xb - 0.5 * ri[k]; s[1][3 + k] = vb - 0.5 * vi[k];
                s[2][k] = xb + 0.5 * ri[k]; s[2][3 + k] = vb + 0.5 * vi[k];
            }
            auto energy = [&](const std::vector<std::array<double, 6>>& st) {
                double E = 0;
                for (int i = 0; i < 3; i++) {
                    E += 0.5 * m[i] * (st[i][3] * st[i][3] + st[i][4] * st[i][4] + st[i][5] * st[i][5]);
                    for (int j = i + 1; j < 3; j++) { double d[3] = {st[j][0] - st[i][0], st[j][1] - st[i][1], st[j][2] - st[i][2]}; E -= m[i] * m[j] / nrm(d); }
                }
                return E;
            };
            const double E0 = energy(s);
            LongStat ls;
            // rows at checkpoints: conf, calls, elapsed, dE/E, a_in, e_in, a_out, e_out, then the 3 states (18), stats
            runLong(m, s, ncalls, L, ls, [&](long c, double el, const std::vector<std::array<double, 6>>& st) {
                double r[3], v[3], R[3], V[3];
                for (int k = 0; k < 3; k++) {
                    r[k] = st[2][k] - st[1][k]; v[k] = st[2][3 + k] - st[1][3 + k];
                    R[k] = 0.5 * (st[1][k] + st[2][k]) - st[0][k]; V[k] = 0.5 * (st[1][3 + k] + st[2][3 + k]) - st[0][3 + k];
                }
                double ai, ei, Ei, Mi, ao, eo, Eo, Mo; elements(mb, r, v, ai, ei, Ei, Mi); elements(Mt, R, V, ao, eo, Eo, Mo);
                std::vector<double> row = {(double)ic, (double)c, el, (energy(st) - E0) / std::fabs(E0), ai, ei, ao, eo};
                for (int i = 0; i < 3; i++) for (int k = 0; k < 6; k++) row.push_back(st[i][k]);
                row.push_back((double)ls.trials / ls.calls); row.push_back((double)ls.maxtr); row.push_back((double)ls.miss);
                row.push_back(ls.ns); row.push_back(ls.maxsd);
                std::fwrite(row.data(), 8, row.size(), fo);   // 31 doubles
            });
            tot_ns += ls.ns; ncall += ls.calls;
        }
        std::fclose(fo);
#ifdef RF3_MOD
    } else if (mode == "realrev" && argc >= 8) {
        openMgr(argv[2], std::atof(argv[6]));
        if (argc > 8) { RIN_BASE = std::atof(argv[8]); ROUT_BASE = 10 * RIN_BASE; }
        const std::string spec = argv[5]; setVariant(argv[5]);
        const int stride = std::atoi(argv[7]);
        long nrec, nskip; auto calls = readReal(argv[3], nrec, nskip);
        FILE* fo = std::fopen(argv[4], "wb"); if (!fo) return 2;
        auto freeze = [](Call& c) {
            for (int k = 0; k < 3; k++) { c.cm.v[k] = c.cm.a[k] = c.cm.j[k] = 0; }
            for (auto& q : c.s) for (int k = 0; k < 3; k++) { q.v[k] = q.a[k] = q.j[k] = 0; }
        };
        auto endState = [](Group& G, Call& c, bool rev) {   // members' state in the c.m. frame -> call start state
            for (int i = 0; i < 2; i++) for (int k = 0; k < 3; k++) {
                c.x[i][k] = G.g.particles[i].pos[k]; c.v[i][k] = (rev ? -1 : 1) * G.g.particles[i].vel[k];
            }
        };
        for (size_t i = 0; i < calls.size(); i += stride) {
            Call c = calls[i]; freeze(c);
            stig_rf::configure(spec.c_str()); stig_rf::rec().clear(); stig_rf::rec_on() = true;
            Group G; G.build(c); runCall(G, c, o);
            stig_rf::rec_on() = false;
            std::vector<double> ds; for (size_t q = 0; q < stig_rf::rec().size(); q += 2) ds.push_back(stig_rf::rec()[q]);
            const double tf = G.g.getTime() - c.t1; const long trf = (long)G.g.profile.step_count;
            Call cb = c; endState(G, cb, true);
            stig_rf::configure(spec.c_str());
            Group Gb; Gb.build(cb); runCall(Gb, cb, o);
            const double tb = Gb.g.getTime() - cb.t1; const long trb = (long)Gb.g.profile.step_count;
            Call cm = c; endState(G, cm, true);
            stig_rf::configure("6"); stig_rf::replay() = reversed(ds);
            Group Gm; Gm.build(cm); runCall(Gm, cm, o);
            const double tm = Gm.g.getTime() - cm.t1;
            auto d = [&](Group& H, double dtoff) {   // distance of the reversed end state from the start (aligned by v x dt)
                double r0[3], v0[3], dr[3];
                for (int k = 0; k < 3; k++) { r0[k] = c.x[1][k] - c.x[0][k]; v0[k] = c.v[1][k] - c.v[0][k]; }
                for (int k = 0; k < 3; k++) dr[k] = (H.g.particles[1].pos[k] - H.g.particles[0].pos[k]) - (r0[k] + v0[k] * dtoff);
                return nrm(dr) / nrm(r0);
            };
            const double row[6] = {(double)i, kappaOf(calls[i]), d(Gb, tf - tb), d(Gm, tf - tm), (double)trf, (double)trb};
            std::fwrite(row, 8, 6, fo); ncall += 3;
        }
        std::fclose(fo);
    } else if ((mode == "percall" || mode == "revmirror") && argc >= 10) {
        openMgr(argv[2], std::atof(argv[9]));
        stig_rf::stats_on() = true;
        const double ecc = std::atof(argv[3]); std::mt19937_64 rng(std::atoll(argv[4]));
        const int nconf = std::atoi(argv[5]); const long ncalls = std::atol(argv[6]);
        const std::string spec = argv[8]; setVariant(argv[8]);
        const int gtmode = argc > 10 ? std::atoi(argv[10]) : 1;
        FILE* fo = std::fopen(argv[7], "wb"); if (!fo) return 2;
        const double L = std::ldexp(1.0, -16), mu = M1 + M2;
        std::uniform_real_distribution<double> U(0, 1);
        const std::vector<double> m = {M1, M2};
        auto toState = [&](const double* r, const double* v) {
            std::vector<std::array<double, 6>> s(2);
            for (int k = 0; k < 3; k++) { s[0][k] = -M2 / mu * r[k]; s[1][k] = M1 / mu * r[k]; s[0][3 + k] = -M2 / mu * v[k]; s[1][3 + k] = M1 / mu * v[k]; }
            return s;
        };
        auto rel = [&](const std::vector<std::array<double, 6>>& s, double* r, double* v) { for (int k = 0; k < 3; k++) { r[k] = s[1][k] - s[0][k]; v[k] = s[1][3 + k] - s[0][3 + k]; } };
        auto dist = [&](const std::vector<std::array<double, 6>>& a, const std::vector<std::array<double, 6>>& b, double& dr, double& dv) {
            double ra[3], va[3], rb[3], vb[3], x[3], y[3]; rel(a, ra, va); rel(b, rb, vb);
            for (int k = 0; k < 3; k++) { x[k] = ra[k] - rb[k]; y[k] = va[k] - vb[k]; }
            dr = nrm(x) / nrm(rb); dv = nrm(y) / nrm(vb);
        };
        const double NaN = std::nan("");
        for (int ic = 0; ic < nconf; ic++) {
            Orbit orb{mu, A0, ecc};
            const double P = 2 * PI * std::sqrt(A0 * A0 * A0 / mu), tau0 = P * U(rng);
            double r0[3], v0[3]; kepler(orb, tau0, r0, v0);
            std::mt19937_64 rr(rng()); rotate(rr, r0, v0);
            auto s = toState(r0, v0);
            if (mode == "percall") {
                // rows per call: conf, k, M0, r/a, kappa, trials, n_acc, wdt_max, wdt_last, dt_last, ds_last, ds_reg, dH_max,
                // err pos, err vel (vs analytic), dE_kepler, rev free dr, dv, rev mirror dr, dv, npieces, tmiss, back trials (23), then
                // free reversal dM, da/a, de, dpericentre; mirror the same; forward vs analytic the same (12): 35 doubles
                double gt = NaN;
                for (long k = 0; k < ncalls; k++) {
                    const double T0 = (k % 128) * L;
                    auto x = s; double rx[3], vx[3]; rel(x, rx, vx);
                    double a, e, E0, Mn; elements(mu, rx, vx, a, e, E0, Mn);
                    double kap; { GroupN Gt; Gt.build(m, x, T0); kap = L * omegaOf(Gt.g); }
                    auto s1 = x;
                    CallRes f = oneCall(m, s1, T0, T0 + L, gt, spec.c_str(), true);
                    double r1[3], v1[3], re[3], ve[3], dr[3], dv[3]; rel(s1, r1, v1);
                    keplerProp(mu, rx, vx, L + f.tmiss, re, ve);
                    for (int q = 0; q < 3; q++) { dr[q] = r1[q] - re[q]; dv[q] = v1[q] - ve[q]; }
                    double a1, e1, E1, M1x; elements(mu, r1, v1, a1, e1, E1, M1x);
                    auto s2 = s1; revVel(s2);
                    static const double dbg_k = std::getenv("RF_PCDBG") ? std::atof(std::getenv("RF_PCDBG")) : 1e300;
                    CallRes b = oneCall(m, s2, T0, T0 + L, f.gt_end, spec.c_str(), kap > dbg_k); revVel(s2);
                    if (kap > dbg_k) {   // debug: accepted ds sequences forward and backward (backward printed reversed)
                        std::fprintf(stderr, "conf %d call %ld kappa %.3g trials %ld/%ld\n  fwd:", ic, k, kap, f.trials, b.trials);
                        for (double q : f.ds) std::fprintf(stderr, " %.6e", q);
                        std::fprintf(stderr, "\n  bwd:"); for (size_t q = b.ds.size(); q-- > 0;) std::fprintf(stderr, " %.6e", b.ds[q]);
                        std::fprintf(stderr, "\n");
                    }
                    auto s3 = s1; revVel(s3);
                    std::vector<double> rl = reversed(f.ds);
                    CallRes mb = oneCall(m, s3, T0, T0 + L, f.gt_end, "6", false, &rl); revVel(s3);
                    // compare at the same time: the reversed run ends at t0 + (tmiss_fwd - tmiss_back); shift x by v x that
                    auto shifted = [&](double dt) { auto y = x; for (auto& q : y) for (int k = 0; k < 3; k++) q[k] += q[3 + k] * dt; return y; };
                    double fdr, fdv, mdr, mdv; dist(s2, shifted(f.tmiss - b.tmiss), fdr, fdv); dist(s3, shifted(f.tmiss - mb.tmiss), mdr, mdv);
                    // element differences (orbit-invariant): mean anomaly (corrected for the time offset), a, e, pericentre direction
                    const double nmean = std::sqrt(mu / (a * a * a));
                    auto eldiff = [&](const std::vector<std::array<double, 6>>& y, double dtoff, double* out) {
                        double ry[3], vy[3]; rel(y, ry, vy); double ay, ey, Ey, My; elements(mu, ry, vy, ay, ey, Ey, My);
                        out[0] = wrapPi(My - Mn - nmean * dtoff); out[1] = (ay - a) / a; out[2] = ey - e;
                        double A0v[3], A1v[3]; lrl(mu, rx, vx, A0v); lrl(mu, ry, vy, A1v);
                        double cr[3] = {A0v[1] * A1v[2] - A0v[2] * A1v[1], A0v[2] * A1v[0] - A0v[0] * A1v[2], A0v[0] * A1v[1] - A0v[1] * A1v[0]};
                        out[3] = std::atan2(nrm(cr), A0v[0] * A1v[0] + A0v[1] * A1v[1] + A0v[2] * A1v[2]);
                    };
                    double fe[4], me[4], xe[4];
                    eldiff(s2, f.tmiss - b.tmiss, fe); eldiff(s3, f.tmiss - mb.tmiss, me);
                    { // forward vs analytic, in elements
                        double ae, ee, Ee, Me; elements(mu, re, ve, ae, ee, Ee, Me);
                        xe[0] = wrapPi(M1x - Me); xe[1] = (a1 - ae) / ae; xe[2] = e1 - ee;
                        double A0v[3], A1v[3]; lrl(mu, re, ve, A0v); lrl(mu, r1, v1, A1v);
                        double cr[3] = {A0v[1] * A1v[2] - A0v[2] * A1v[1], A0v[2] * A1v[0] - A0v[0] * A1v[2], A0v[0] * A1v[1] - A0v[1] * A1v[0]};
                        xe[3] = std::atan2(nrm(cr), A0v[0] * A1v[0] + A0v[1] * A1v[1] + A0v[2] * A1v[2]);
                    }
                    const double row2[12] = {fe[0], fe[1], fe[2], fe[3], me[0], me[1], me[2], me[3], xe[0], xe[1], xe[2], xe[3]};
                    const double row[23] = {(double)ic, (double)k, Mn, nrm(rx) / a, kap, (double)f.trials, (double)f.st.n_acc, f.st.wdt_max, f.st.wdt_last,
                                            f.st.dt_last, f.st.ds_last, f.st.ds_reg, f.st.dH_max, nrm(dr) / nrm(re), nrm(dv) / nrm(ve), (E1 - E0) / std::fabs(E0),
                                            fdr, fdv, mdr, mdv, (double)f.st.npieces, f.tmiss, (double)b.trials};
                    std::fwrite(row, 8, 23, fo); std::fwrite(row2, 8, 12, fo);   // 35 doubles per call
                    s = s1; gt = f.gt_end; ncall++;
                }
            } else {
                // forward ncalls (record the accepted ds), reverse, back with (a) free choice, (b) mirrored ds; reverse back
                // row: conf, free dr, dv, mirror dr, dv, free dE/E, free phase, trials/call fwd, back, fwd err vs exact (pos)
                const auto x0 = s; double rs[3], vs[3]; rel(x0, rs, vs);
                double a0, e0, E0, M0; elements(mu, rs, vs, a0, e0, E0, M0);
                std::vector<std::vector<double>> lists(ncalls);
                // absolute target times as in runLong: call k ends at (k % 128 + 1) L; the end-time miss is carried
                double gt = NaN, el = 0, off = 0; long trf = 0, trb = 0;
                for (long k = 0; k < ncalls; k++) {
                    const double gin = (gtmode == 0 && k % 128 == 0) ? NaN : gt;
                    CallRes f = oneCall(m, s, (k % 128) * L + off, (k % 128 + 1) * L, gin, spec.c_str(), true);
                    lists[k] = f.ds; gt = f.gt_end; trf += f.trials; off = f.tmiss;
                }
                el = ncalls * L + off;
                const double off_f = off;
                double r1[3], v1[3], re[3], ve[3], dd[3]; rel(s, r1, v1); keplerProp(mu, rs, vs, el, re, ve);
                for (int q = 0; q < 3; q++) dd[q] = r1[q] - re[q];
                const double fwd_err = nrm(dd) / nrm(re);
                auto sb = s; revVel(sb); auto sm = sb; const double gt_turn = gt;
                gt = gt_turn; off = 0;
                for (long j = 0; j < ncalls; j++) {
                    const double gin = (gtmode == 0 && j % 128 == 0) ? NaN : gt;
                    CallRes b = oneCall(m, sb, (j % 128) * L + off, (j % 128 + 1) * L, gin, spec.c_str(), false);
                    gt = b.gt_end; trb += b.trials; off = b.tmiss;
                }
                const double off_b = off;
                gt = gt_turn; off = 0;
                for (long j = 0; j < ncalls; j++) {
                    const double gin = (gtmode == 0 && j % 128 == 0) ? NaN : gt;
                    std::vector<double> rl = reversed(lists[ncalls - 1 - j]);
                    CallRes b = oneCall(m, sm, (j % 128) * L + off, (j % 128 + 1) * L, gin, "6", false, &rl);
                    gt = b.gt_end; off = b.tmiss;
                }
                const double off_m = off;
                revVel(sb); revVel(sm);
                // compare at the same time: the reversed run ends at t0 + (elapsed forward - elapsed back)
                auto shifted = [&](double dt) { auto y = x0; for (auto& q : y) for (int k = 0; k < 3; k++) q[k] += q[3 + k] * dt; return y; };
                double fdr, fdv, mdr, mdv; dist(sb, shifted(off_f - off_b), fdr, fdv); dist(sm, shifted(off_f - off_m), mdr, mdv);
                double rb[3], vb[3]; rel(sb, rb, vb); double a1, e1, E1, M1x; elements(mu, rb, vb, a1, e1, E1, M1x);
                const double row[11] = {(double)ic, fdr, fdv, mdr, mdv, (E1 - E0) / std::fabs(E0), wrapPi(M1x - M0),
                                        (double)trf / ncalls, (double)trb / ncalls, fwd_err, (double)gtmode};
                std::fwrite(row, 8, 11, fo);
                ncall += 3 * ncalls;
            }
        }
        std::fclose(fo);
#endif
    } else { std::cerr << "bad arguments; see header\n"; return 2; }
    std::fprintf(stderr, "calls %ld, time in integrateToTime %.6f s\n", ncall, tot_ns * 1e-9);
#ifdef AR_TIME_SYNC_SECANT
    { const auto& t = AR::getTimeSyncSecantCountThread();
      std::fprintf(stderr, "time_sync: enabled %d secant %llu fallback_kappa %llu fallback_energy %llu check_skipped %llu alt_only %llu kappa_only %llu\n",
                   (int)MGR.ar_manager.time_sync_secant.enabled, t.secant, t.fallback_kappa, t.fallback_energy, t.check_skipped, t.alt_only, t.kappa_only); }
#endif
    return 0;
}
