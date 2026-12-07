// Validation level 2 (2026-12-05): few-body tests of the AR end-time secant (SDAR 9e9697a, -DAR_TIME_SYNC_SECANT),
// ORIGINAL vs ALL. Uses SDAR's AR integrator with the sample Newtonian interaction of SDAR (sample/AR/*.h, read
// from the tree, not modified); slow-down as in PeTar (-DAR_TTL -DAR_SLOWDOWN_TREE -DAR_SLOWDOWN_TIMESCALE).
// Built twice by build_l2.sh: ORIGINAL tree (SDAR 910183f) and ALL tree (SDAR 585ca30 with -DAR_TIME_SYNC_SECANT).
// The end-time logic is used through integrateToTime, as in PeTar.
// usage:
//   l2_ar kepler <e> <seed> <ncalls> <dtmin_P> <dtmax_P> <out>
//       isolated binary m1 = m2 = 0.5, a = 1, G = 1 (P = 2 pi), random orientation and phase; ncalls consecutive
//       integrateToTime calls with intervals log-uniform in [dtmin_P, dtmax_P] periods. 1000 rows: call, t, da/a,
//       de, d omega (periapsis direction), dM (mean anomaly vs n t), steps; slow-down off (kappa = 1).
//   l2_ar nbody <in> <t_end> <n_out> <kref> <timescale_max> <out> [energy_error [dtmin dtmax [seed]]]
//       particles from <in> (lines: m x y z vx vy vz), integrateToTime at n_out equal intervals, or (dtmin > 0) calls
//       of random length log-uniform in [dtmin, dtmax] with a row whenever the next of the n_out output times is
//       passed; rows: t, (E - E0)/|E0|, |L|/|L0| - 1 (E, L of the particles, slowed-down binaries at their true
//       velocities), steps, kappa of every binary-tree node, then m x y z vx vy vz of every particle.
//       timescale_max <= 0: slow-down off (kappa = 1).
// stderr at the end: path counts of the secant (ALL) and the step count.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>
#include <cassert>
#define ASSERT(x) assert(x)
#define DATADUMP(expr)
#include "Common/Float.h"
#include "Common/binary_tree.h"
#include "Common/io.h"
#include "AR/symplectic_integrator.h"
#include "AR/information.h"
#include "particle.h"
#include "perturber.h"
#include "interaction.h"

using namespace AR;
typedef TimeTransformedSymplecticIntegrator<Particle, Particle, Perturber, Interaction, Information<Particle, Particle>> ARInt;

static void setManager(TimeTransformedSymplecticManager<Interaction>& m, const double kref, const double tsmax, const double eerr) {
    m.interaction.gravitational_constant = 1.0;
    m.time_step_min = 1e-13;
    m.ds_scale = 1.0;
    m.time_error_max = 0.25 * m.time_step_min;
    m.energy_error_relative_max = eerr;
    m.slowdown_timescale_max = tsmax > 0 ? tsmax : 1e-30;   // kappa_max = max(1, timescale / period) = 1 when tiny
    m.slowdown_pert_ratio_ref = kref;
    m.step_count_max = 1000000000;
    m.step.initialSymplecticCofficients(-6);
    m.interrupt_detection_option = 0;
}

static void init(ARInt& a, TimeTransformedSymplecticManager<Interaction>& m, const std::vector<Particle>& p, const double r_break) {
    a.manager = &m;
    a.particles.setMode(COMM::ListMode::local);
    a.particles.reserveMem(p.size());
    for (auto& q : p) a.particles.addMember(q);
    a.reserveIntegratorMem();
    a.particles.calcCenterOfMass();
    for (int i = 0; i < a.particles.getSize(); i++) a.particles[i].id = i + 1;
    a.info.reserveMem(a.particles.getSize());
    a.info.generateBinaryTree(a.particles, m.interaction.gravitational_constant);
    a.info.r_break_crit = r_break;
    a.initialIntegration(0.0);
    a.info.calcDsAndStepOption(m.step.getOrder(), m.interaction.gravitational_constant, m.ds_scale);
}

// One AR group integrated by consecutive integrateToTime calls. The group is re-created from its current state
// (time back to 0, offset kept in long double) once its time exceeds T_RESET, so that the absolute time stays small
// enough for time_error_max (PeTar re-creates its groups every tree step for the same reason: at t = 256 one ulp of
// t is larger than time_error_max = 2.5e-14 and the end-time logic cannot converge).
static const double T_RESET = std::getenv("L2_T_RESET") ? std::atof(std::getenv("L2_T_RESET")) : 8.0;
struct Runner {
    TimeTransformedSymplecticManager<Interaction>& m;
    ARInt* a = nullptr;
    long double off = 0;
    unsigned long long steps = 0, recreate = 0;
#ifdef AR_TIME_SYNC_SECANT
    TimeSyncSecantCount paths;
#endif
    double maxmiss = 0;
    Runner(TimeTransformedSymplecticManager<Interaction>& _m, const std::vector<Particle>& p) : m(_m) { make(p); }
    ~Runner() { drop(); }
    void make(const std::vector<Particle>& p) { a = new ARInt; init(*a, m, p, 1e10); }
    void drop() {
        if (!a) return;
        steps += a->profile.step_count_sum;
#ifdef AR_TIME_SYNC_SECANT
        paths.add(a->profile.time_sync);
#endif
        a->clear(); delete a; a = nullptr;
    }
    std::vector<Particle> state() const {   // particles in the original frame
        std::vector<Particle> p(a->particles.getSize());
        const bool o = a->particles.isOriginFrame();
        for (int i = 0; i < (int)p.size(); i++) {
            p[i] = a->particles[i];
            if (!o) for (int d = 0; d < 3; d++) { p[i].pos[d] += a->particles.cm.pos[d]; p[i].vel[d] += a->particles.cm.vel[d]; }
        }
        return p;
    }
    long double time() const { return off + (long double)a->getTime(); }
    //! integrate to absolute time t (as offset + group time)
    void to(const long double t) {
        if (a->getTime() > T_RESET) { auto p = state(); off += a->getTime(); drop(); make(p); recreate++; }
        const double tl = (double)(t - off);
        a->integrateToTime(tl);
        maxmiss = std::max(maxmiss, std::fabs(a->getTime() - tl));
    }
    unsigned long long stepsNow() const { return steps + a->profile.step_count_sum; }
    void print(const char* tag) {
        drop();
#ifdef AR_TIME_SYNC_SECANT
        std::fprintf(stderr, "L2_PATHS %s secant %llu fallback_kappa %llu fallback_energy %llu secant_multi %llu steps %llu recreate %llu max_time_miss %.3e\n", tag,
                     paths.secant, paths.fallback_kappa, paths.fallback_energy, paths.secant_multi, steps, recreate, maxmiss);
#else
        std::fprintf(stderr, "L2_PATHS %s original steps %llu recreate %llu max_time_miss %.3e\n", tag, steps, recreate, maxmiss);
#endif
    }
};

static double energy(const std::vector<Particle>& p, double* L) {
    double e = 0; L[0] = L[1] = L[2] = 0;
    for (size_t i = 0; i < p.size(); i++) {
        const auto& q = p[i];
        e += 0.5 * q.mass * (q.vel[0] * q.vel[0] + q.vel[1] * q.vel[1] + q.vel[2] * q.vel[2]);
        L[0] += q.mass * (q.pos[1] * q.vel[2] - q.pos[2] * q.vel[1]);
        L[1] += q.mass * (q.pos[2] * q.vel[0] - q.pos[0] * q.vel[2]);
        L[2] += q.mass * (q.pos[0] * q.vel[1] - q.pos[1] * q.vel[0]);
        for (size_t j = i + 1; j < p.size(); j++) {
            const double dx = p[j].pos[0] - q.pos[0], dy = p[j].pos[1] - q.pos[1], dz = p[j].pos[2] - q.pos[2];
            e -= q.mass * p[j].mass / std::sqrt(dx * dx + dy * dy + dz * dz);
        }
    }
    return e;
}

struct El { double a, e, ev[3], h[3], M; };
static El elements(const double* r, const double* v, const double mu) {
    El o;
    const double rr = std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
    const double v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
    const double rv = r[0] * v[0] + r[1] * v[1] + r[2] * v[2];
    o.a = 1.0 / (2.0 / rr - v2 / mu);
    for (int d = 0; d < 3; d++) o.ev[d] = ((v2 - mu / rr) * r[d] - rv * v[d]) / mu;
    o.e = std::sqrt(o.ev[0] * o.ev[0] + o.ev[1] * o.ev[1] + o.ev[2] * o.ev[2]);
    o.h[0] = r[1] * v[2] - r[2] * v[1]; o.h[1] = r[2] * v[0] - r[0] * v[2]; o.h[2] = r[0] * v[1] - r[1] * v[0];
    const double cosE = (1.0 - rr / o.a) / o.e, sinE = rv / (o.e * std::sqrt(mu * o.a));
    const double E = std::atan2(sinE, cosE);
    o.M = E - o.e * std::sin(E);
    return o;
}
static double wrap(double x) { while (x > M_PI) x -= 2 * M_PI; while (x < -M_PI) x += 2 * M_PI; return x; }

static int kepler(int argc, char** argv) {
    if (argc < 8) return 2;
    const double e = std::atof(argv[2]);
    const long seed = std::atol(argv[3]), ncalls = std::atol(argv[4]);
    const double dtmin = std::atof(argv[5]), dtmax = std::atof(argv[6]);
    const char* out = argv[7];
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0, 1);
    const double mu = 1.0, a0 = 1.0, P = 2 * M_PI * std::sqrt(a0 * a0 * a0 / mu), n0 = 2 * M_PI / P;
    // orbit: periapsis along x', angular momentum along z', random rotation, random mean anomaly
    const double M0 = 2 * M_PI * U(rng);
    double E = M0;
    for (int k = 0; k < 200; k++) E = E - (E - e * std::sin(E) - M0) / (1 - e * std::cos(E));
    const double rp[3] = {a0 * (std::cos(E) - e), a0 * std::sqrt(1 - e * e) * std::sin(E), 0};
    const double Edot = n0 / (1 - e * std::cos(E));
    const double vp[3] = {-a0 * std::sin(E) * Edot, a0 * std::sqrt(1 - e * e) * std::cos(E) * Edot, 0};
    const double al = 2 * M_PI * U(rng), be = std::acos(2 * U(rng) - 1), ga = 2 * M_PI * U(rng);
    auto rot = [&](const double* x, double* y) {   // z(al) x(be) z(ga)
        double t1[3] = {std::cos(ga) * x[0] - std::sin(ga) * x[1], std::sin(ga) * x[0] + std::cos(ga) * x[1], x[2]};
        double t2[3] = {t1[0], std::cos(be) * t1[1] - std::sin(be) * t1[2], std::sin(be) * t1[1] + std::cos(be) * t1[2]};
        y[0] = std::cos(al) * t2[0] - std::sin(al) * t2[1]; y[1] = std::sin(al) * t2[0] + std::cos(al) * t2[1]; y[2] = t2[2];
    };
    double r0[3], v0[3];
    rot(rp, r0); rot(vp, v0);
    std::vector<Particle> p(2);
    for (int k = 0; k < 2; k++) {
        const double s = (k == 0) ? -0.5 : 0.5;
        p[k].mass = 0.5; p[k].radius = 0; p[k].dm = 0; p[k].time_check = NUMERIC_FLOAT_MAX;
        for (int d = 0; d < 3; d++) { p[k].pos[d] = s * r0[d]; p[k].vel[d] = s * v0[d]; }
    }
    TimeTransformedSymplecticManager<Interaction> m;
    setManager(m, 1e-6, 0, 1e-10);
    Runner R(m, p);
    const El el0 = elements(r0, v0, mu);
    FILE* fo = std::fopen(out, "w");
    std::fprintf(fo, "# kepler e %.6g seed %ld ncalls %ld dt [%.3g, %.3g] P\n# call t da/a de domega dM steps\n", e, seed, ncalls, dtmin, dtmax);
    const long every = std::max(1L, ncalls / 1000);
    long double t = 0;
    const double lmin = std::log(dtmin), lmax = std::log(dtmax);
    for (long c = 1; c <= ncalls; c++) {
        t += P * std::exp(lmin + (lmax - lmin) * U(rng));
        R.to(t);
        if (c % every == 0) {
            const auto q = R.state();
            const double r[3] = {q[1].pos[0] - q[0].pos[0], q[1].pos[1] - q[0].pos[1], q[1].pos[2] - q[0].pos[2]};
            const double v[3] = {q[1].vel[0] - q[0].vel[0], q[1].vel[1] - q[0].vel[1], q[1].vel[2] - q[0].vel[2]};
            const El el = elements(r, v, mu);
            const double cx[3] = {el0.ev[1] * el.ev[2] - el0.ev[2] * el.ev[1], el0.ev[2] * el.ev[0] - el0.ev[0] * el.ev[2],
                                  el0.ev[0] * el.ev[1] - el0.ev[1] * el.ev[0]};
            const double hn = std::sqrt(el0.h[0] * el0.h[0] + el0.h[1] * el0.h[1] + el0.h[2] * el0.h[2]);
            const double sg = (cx[0] * el0.h[0] + cx[1] * el0.h[1] + cx[2] * el0.h[2]) / hn;
            const double dw = std::atan2(sg, el0.ev[0] * el.ev[0] + el0.ev[1] * el.ev[1] + el0.ev[2] * el.ev[2]);
            const long double ph = std::fmod((long double)n0 * R.time(), 2.0L * (long double)M_PI);
            const double dM = wrap(el.M - el0.M - (double)ph);
            std::fprintf(fo, "%ld %.17Le %.6e %.6e %.6e %.6e %llu\n", c, R.time(), (el.a - el0.a) / el0.a, el.e - el0.e, dw, dM, R.stepsNow());
        }
    }
    std::fclose(fo);
    char tag[64]; std::snprintf(tag, sizeof(tag), "kepler_e%.6g", e);
    R.print(tag);
    return 0;
}

static int nbody(int argc, char** argv) {
    if (argc < 8) return 2;
    const char* in = argv[2];
    const double tend = std::atof(argv[3]);
    const int nout = std::atoi(argv[4]);
    const double kref = std::atof(argv[5]), tsmax = std::atof(argv[6]);
    const char* out = argv[7];
    const double eerr = argc > 8 ? std::atof(argv[8]) : 1e-10;
    const double dtmin = argc > 10 ? std::atof(argv[9]) : 0, dtmax = argc > 10 ? std::atof(argv[10]) : 0;
    const long seed = argc > 11 ? std::atol(argv[11]) : 1;
    std::vector<Particle> p;
    std::ifstream f(in);
    Particle q;
    while (f >> q.mass >> q.pos[0] >> q.pos[1] >> q.pos[2] >> q.vel[0] >> q.vel[1] >> q.vel[2]) {
        q.radius = 0; q.dm = 0; q.time_check = NUMERIC_FLOAT_MAX;
        p.push_back(q);
    }
    if (p.size() < 2) { std::fprintf(stderr, "no particles in %s\n", in); return 2; }
    TimeTransformedSymplecticManager<Interaction> m;
    setManager(m, kref, tsmax, eerr);
    Runner R(m, p);
    double L0[3]; const double E0 = energy(p, L0);
    FILE* fo = std::fopen(out, "w");
    std::fprintf(fo, "# nbody %s t_end %.6g n_out %d kref %.3g timescale_max %.3g n %zu\n# t dE/E |L|/|L0|-1 steps K kappa... P m x y z vx vy vz ...\n", in, tend, nout, kref, tsmax, p.size());
    auto row = [&]() {
        const auto q = R.state();
        double L[3]; const double E = energy(q, L);
        const double l0 = std::sqrt(L0[0] * L0[0] + L0[1] * L0[1] + L0[2] * L0[2]), l = std::sqrt(L[0] * L[0] + L[1] * L[1] + L[2] * L[2]);
        std::fprintf(fo, "%.17Le %.6e %.6e %llu K", R.time(), (E - E0) / std::fabs(E0), l / l0 - 1, R.stepsNow());
        for (int k = 0; k < R.a->info.binarytree.getSize(); k++) std::fprintf(fo, " %.6e", R.a->info.binarytree[k].slowdown.getSlowDownFactor());
        std::fprintf(fo, " P");
        for (auto& r : q) std::fprintf(fo, " %.17e %.17e %.17e %.17e %.17e %.17e %.17e", r.mass, r.pos[0], r.pos[1], r.pos[2], r.vel[0], r.vel[1], r.vel[2]);
        std::fprintf(fo, "\n");
    };
    row();
    if (dtmin <= 0) for (int k = 1; k <= nout; k++) { R.to((long double)tend * k / nout); row(); }
    else {   // calls of random length (log-uniform in [dtmin, dtmax]); a row when the next output time is passed
        std::mt19937_64 rng(seed);
        std::uniform_real_distribution<double> U(0, 1);
        const double lmin = std::log(dtmin), lmax = std::log(dtmax);
        long double t = 0; int k = 1; unsigned long long ncall = 0;
        while (t < tend) {
            t = std::min((long double)tend, t + std::exp(lmin + (lmax - lmin) * U(rng)));
            R.to(t); ncall++;
            if (t >= (long double)tend * k / nout) { row(); while (k <= nout && t >= (long double)tend * k / nout) k++; }
        }
        std::fprintf(stderr, "L2_CALLS %llu\n", ncall);
    }
    std::fclose(fo);
    R.print(in);
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 2) { std::fprintf(stderr, "usage: see the header of l2_ar.cxx\n"); return 2; }
    const std::string mode(argv[1]);
    int rc = 2;
    if (mode == "kepler") rc = kepler(argc, argv);
    else if (mode == "nbody") rc = nbody(argc, argv);
    if (rc == 2) std::fprintf(stderr, "bad arguments; see the header of l2_ar.cxx\n");
    return rc;
}
