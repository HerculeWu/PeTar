// Validation level 1 (2026-12-05): adversarial pair inputs for the Hermite neighbour force, ORIGINAL vs ALL.
// Built only in the ALL tree (build_l1.sh, PROGS=l1_adv): HermiteInteraction there has the far skip (option A,
// -DHERMITE_NB_FAR_SKIP) and the AVX2 kernel (hnb::listQ); HermiteInteractionOrig is the ORIGINAL class.
// Cases: pairs at r_out (1 + delta) and r_out +- 1e-12 (absolute) with delta down to 1 ulp on both sides, the same
// at r_in, both changeover selections (i or j has the larger r_out), a coincident pair (r = 0), an IMBH pair with
// mass ratio 1e-4 (r_out of the IMBH 21.5x larger), group functions (single - group cm, group cm - single, group cm -
// group cm, single - resolved members) with members of different r_out, and random mixed lists of 1-13 j for
// the 4-lane kernel. Pass: acc and jerk bitwise equal per pair (scalar paths), pot bitwise equal (far skip keeps the
// original potential arithmetic); lists within 1e-14 relative; same non-finite pattern for r = 0.
#include <algorithm>
#include <cmath>
#include <cstring>
#include <map>
#include <cstdio>
#include <random>
#include <vector>
#include <particle_simulator.hpp>
#include "io.hpp"
#include "hard_assert.hpp"
#include "cluster_list.hpp"
#include "hard.hpp"
#include "soft_ptcl.hpp"
#include "static_variables.hpp"
#include "hermite_interaction_orig.hpp"

struct P {
    double pos[3], vel[3], mass;
    long long id;
    ChangeOver changeover;
};
struct FG {   // minimal group: what the interaction functions use
    struct Parts {
        std::vector<P> v;
        std::vector<P*> a;
        P cm;
        int getSize() const { return (int)v.size(); }
        P* getDataAddress() { return v.data(); }
        const P* getDataAddress() const { return v.data(); }
        P* const* getOriginAddressArray() const { return a.data(); }
    } particles;
    void fin() {
        particles.a.clear();
        for (auto& p : particles.v) particles.a.push_back(&p);
        P& c = particles.cm;
        c.mass = 0;
        for (int d = 0; d < 3; d++) c.pos[d] = c.vel[d] = 0;
        for (auto& p : particles.v) { c.mass += p.mass; for (int d = 0; d < 3; d++) { c.pos[d] += p.mass * p.pos[d]; c.vel[d] += p.mass * p.vel[d]; } }
        for (int d = 0; d < 3; d++) { c.pos[d] /= c.mass; c.vel[d] /= c.mass; }
    }
};

static const double RIN = 1e-3, ROUT = 1e-2, MMEAN = 1.0 / 4000;
static std::mt19937_64 rng(20261205);
static double U() { return std::uniform_real_distribution<double>(-1, 1)(rng); }

static P mk(const double m, const long long id, const double mfac) {
    P p; p.mass = m; p.id = id;
    for (int d = 0; d < 3; d++) { p.pos[d] = 0.3 * U(); p.vel[d] = 2 * U(); }
    p.changeover.setR(mfac, RIN, ROUT);
    return p;
}
static void place(P& j, const P& i, const double r) {   // j at distance r from i in a random direction
    double u[3], n;
    do { for (int d = 0; d < 3; d++) u[d] = U(); n = std::sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]); } while (n < 0.1 || n > 1);
    for (int d = 0; d < 3; d++) j.pos[d] = i.pos[d] + r * u[d] / n;
}

struct Cnt { long n = 0, acc_diff = 0, pot_diff = 0, nonzero_far = 0, kernel_diff = 0; double kmax = 0; };
static bool same(const H4::ForceH4& a, const H4::ForceH4& b, bool& potsame) {
    bool s = true;
    for (int d = 0; d < 3; d++) s &= (a.acc0[d] == b.acc0[d]) && (a.acc1[d] == b.acc1[d]);
    potsame = (a.pot == b.pot);
    return s;
}
static double relv(const H4::ForceH4& a, const H4::ForceH4& b) {   // max over acc, jerk of |a-b| / |b|
    double r = 0;
    for (int w = 0; w < 2; w++) {
        const double* x = w ? a.acc1 : a.acc0; const double* y = w ? b.acc1 : b.acc0;
        const double dn = std::sqrt((x[0]-y[0])*(x[0]-y[0]) + (x[1]-y[1])*(x[1]-y[1]) + (x[2]-y[2])*(x[2]-y[2]));
        const double nn = std::sqrt(y[0]*y[0] + y[1]*y[1] + y[2]*y[2]);
        if (nn > 0) r = std::max(r, dn / nn); else if (dn > 0) r = std::max(r, 1.0);
    }
    return r;
}

HermiteInteraction IA;
HermiteInteractionOrig IO;

// one single-single pair: ORIGINAL scalar, ALL scalar (far skip), ALL kernel (list of one)
static void pairSS(Cnt& c, const P& pi, const P& pj, const bool verbose = false) {
    H4::ForceH4 fo, fa, fk; fo.clear(); fa.clear(); fk.clear();
    IO.calcAccJerkPairSingleSingle(fo, pi, pj);
    IA.calcAccJerkPairSingleSingle(fa, pi, pj);
    std::vector<hnb::QBlk> b(1); std::memset(b.data(), 0, sizeof(hnb::QBlk));
    hnb::qSet(b[0], 0, pj, 0.0, false, pj.mass, 0);
    double r2[8];
    hnb::listQ(fk, pi, pi.id, b.data(), 1, r2, IA.eps_sq, IA.gravitational_constant);
    c.n++;
    bool ps, pk;
    if (!same(fa, fo, ps)) c.acc_diff++;
    if (!ps) c.pot_diff++;
    if (!same(fk, fo, pk)) c.kernel_diff++;
    if (!pk) c.kernel_diff++;
    if (verbose) std::printf("  r=0 pair: ORIG acc0 %g %g %g pot %g | ALL scalar acc0 %g pot %g | kernel acc0 %g pot %g\n", fo.acc0[0], fo.acc0[1],
                             fo.acc0[2], fo.pot, fa.acc0[0], fa.pot, fk.acc0[0], fk.pot);
}

int main() {
    IA.eps_sq = IO.eps_sq = 0.0;
    IA.gravitational_constant = IO.gravitational_constant = 1.0;
    const double eps = std::ldexp(1.0, -52);
    const double dl[] = {-1e-6, -1e-10, -5e-11, -1e-12, -1e-14, -2 * eps, -eps, 0, eps, 2 * eps, 1e-14, 1e-12, 5e-11, 9.9e-11, 1e-10, 1.01e-10, 2e-10, 1e-6};
    int fails = 0;

    // 1. pair at r_out (1 + delta), at r_out +- 1e-12 absolute, and at r_in; i or j with the larger r_out
    for (int sel = 0; sel < 3; sel++) {
        Cnt c;
        for (double d : dl) for (int rep = 0; rep < 200; rep++) {
            P pi = mk(MMEAN, 1, 1.0), pj = mk(MMEAN, 2, 1.0);
            if (sel == 1) pi.changeover.setR(8.0, RIN, ROUT);   // i has r_out x2
            if (sel == 2) pj.changeover.setR(8.0, RIN, ROUT);   // j has r_out x2
            const double ro = std::max(pi.changeover.getRout(), pj.changeover.getRout());
            const double ri = (pi.changeover.getRout() > pj.changeover.getRout() ? pi : pj).changeover.getRin();
            place(pj, pi, ro * (1 + d)); pairSS(c, pi, pj);
            place(pj, pi, ri * (1 + d)); pairSS(c, pi, pj);
        }
        for (double a : {-1e-12, 1e-12}) for (int rep = 0; rep < 500; rep++) {
            P pi = mk(MMEAN, 1, 1.0), pj = mk(MMEAN, 2, sel == 2 ? 8.0 : 1.0);
            if (sel == 1) pi.changeover.setR(8.0, RIN, ROUT);
            place(pj, pi, std::max(pi.changeover.getRout(), pj.changeover.getRout()) + a); pairSS(c, pi, pj);
        }
        std::printf("boundary pairs (r_out, r_in; larger r_out on %s): pairs %ld acc/jerk differ %ld pot differ %ld kernel differ %ld\n",
                    sel == 0 ? "both" : sel == 1 ? "i" : "j", c.n, c.acc_diff, c.pot_diff, c.kernel_diff);
        fails += c.acc_diff + c.pot_diff + c.kernel_diff;
    }

    // 2. coincident pair
    {
        Cnt c; P pi = mk(MMEAN, 1, 1.0), pj = mk(MMEAN, 2, 1.0);
        for (int d = 0; d < 3; d++) pj.pos[d] = pi.pos[d];
        pairSS(c, pi, pj, true);
        std::printf("coincident pair r = 0: acc/jerk differ %ld (bitwise, NaN != NaN counts as differ) pot differ %ld kernel differ %ld\n",
                    c.acc_diff, c.pot_diff, c.kernel_diff);
    }

    // 3. IMBH pair, mass ratio 1e-4 (m_fac = m / mean mass sets r_out ~ m^(1/3))
    {
        Cnt c;
        const double mbh = 1e4 * MMEAN;
        for (double d : dl) for (int rep = 0; rep < 200; rep++) for (int who = 0; who < 2; who++) {
            P bh = mk(mbh, 1, mbh / MMEAN), st = mk(MMEAN, 2, 1.0);
            const double ro = bh.changeover.getRout(), ri = bh.changeover.getRin(), ros = st.changeover.getRout();
            for (double r : {ro * (1 + d), ri * (1 + d), ros * (1 + d)}) {
                place(st, bh, r);
                if (who == 0) pairSS(c, bh, st); else pairSS(c, st, bh);
            }
        }
        std::printf("IMBH pair (q = 1e-4, r_out %.4g vs %.4g): pairs %ld acc/jerk differ %ld pot differ %ld kernel differ %ld\n",
                    mk(1e4 * MMEAN, 1, 1e4).changeover.getRout(), ROUT, c.n, c.acc_diff, c.pot_diff, c.kernel_diff);
        fails += c.acc_diff + c.pot_diff + c.kernel_diff;
    }

    // 4. group functions: binary with members of different r_out (one member heavier), at the largest r_out (1 + delta)
    {
        long n = 0, ad = 0, pd = 0;
        long pd_type[5] = {0, 0, 0, 0, 0}; double pd_max[5] = {0, 0, 0, 0, 0}; int ty = 0;
        std::map<double, long> pd_delta;
        double dcur = 0;
        auto cmp = [&](const H4::ForceH4& a, const H4::ForceH4& o) {
            bool ps; n++; if (!same(a, o, ps)) ad++;
            if (!ps) { pd++; pd_type[ty]++; pd_delta[dcur]++; pd_max[ty] = std::max(pd_max[ty], std::fabs(a.pot - o.pot) / std::fabs(o.pot)); }
            ty = (ty + 1) % 5; };
        for (double d : dl) for (int rep = 0; rep < 200; rep++) {
            dcur = d;
            FG g; g.particles.v = {mk(MMEAN, 10, 1.0), mk(30 * MMEAN, 11, 30.0)};
            g.particles.v[1].pos[0] = g.particles.v[0].pos[0] + 1e-4;
            for (int q = 1; q < 3; q++) g.particles.v[1].pos[q] = g.particles.v[0].pos[q];
            g.fin();
            P cm = g.particles.cm; cm.id = -1; cm.changeover.setR(cm.mass / MMEAN, RIN, ROUT);
            FG g2 = g; for (auto& p : g2.particles.v) { p.id += 100; for (int q = 0; q < 3; q++) p.pos[q] += 0.0; } g2.fin();
            P cm2 = g2.particles.cm; cm2.id = -2; cm2.changeover.setR(cm2.mass / MMEAN, RIN, ROUT);
            P s = mk(MMEAN, 3, 1.0);
            double rgm = 0; for (auto& p : g.particles.v) rgm = std::max(rgm, p.changeover.getRout());
            const double ro = std::max(rgm, std::max(cm.changeover.getRout(), s.changeover.getRout()));
            place(s, cm, ro * (1 + d));
            H4::ForceH4 a, o;
            a.clear(); o.clear(); IA.calcAccJerkPairSingleGroupCM(a, s, g, cm); IO.calcAccJerkPairSingleGroupCM(o, s, g, cm); cmp(a, o);
            a.clear(); o.clear(); IA.calcAccJerkPairGroupCMSingle(a, g, cm, s); IO.calcAccJerkPairGroupCMSingle(o, g, cm, s); cmp(a, o);
            // single - resolved members: put the single at r_out (1 + delta) of member 0
            place(s, g.particles.v[0], std::max(g.particles.v[0].changeover.getRout(), s.changeover.getRout()) * (1 + d));
            a.clear(); o.clear(); IA.calcAccJerkPairSingleGroupMember(a, s, g); IO.calcAccJerkPairSingleGroupMember(o, s, g); cmp(a, o);
            // group cm - group cm at the largest r_out (1 + delta)
            double sh[3]; place(cm2, cm, ro * (1 + d));
            for (int q = 0; q < 3; q++) sh[q] = cm2.pos[q] - g2.particles.cm.pos[q];
            for (auto& p : g2.particles.v) for (int q = 0; q < 3; q++) p.pos[q] += sh[q];
            g2.fin();
            a.clear(); o.clear(); IA.calcAccJerkPairGroupCMGroupCM(a, g, cm, g2, cm2); IO.calcAccJerkPairGroupCMGroupCM(o, g, cm, g2, cm2); cmp(a, o);
            // group cm - resolved members of the other group
            a.clear(); o.clear(); IA.calcAccJerkPairGroupCMGroupMember(a, g, cm, g2); IO.calcAccJerkPairGroupCMGroupMember(o, g, cm, g2); cmp(a, o);
        }
        std::printf("group functions (S-CM, CM-S, S-members, CM-CM, CM-members) at the largest r_out (1 + delta): calls %ld acc/jerk differ %ld pot differ %ld\n", n, ad, pd);
        std::printf("  pot differ by function (S-CM, CM-S, S-members, CM-CM, CM-members): %ld %ld %ld %ld %ld, max rel %.2e %.2e %.2e %.2e %.2e\n",
                    pd_type[0], pd_type[1], pd_type[2], pd_type[3], pd_type[4], pd_max[0], pd_max[1], pd_max[2], pd_max[3], pd_max[4]);
        std::printf("  pot differ by delta:");
        for (auto& kv : pd_delta) std::printf(" %.3g:%ld", kv.first, kv.second);
        std::printf("\n");
        fails += ad + pd;
    }

    // 5. random mixed lists (1-13 j, half of them within r_out, some at r_out (1 +- 1e-12)): kernel vs ORIGINAL sequential sum
    {
        long n = 0, big = 0; double mx = 0;
        for (int rep = 0; rep < 20000; rep++) {
            const int nj = 1 + rep % 13;
            P pi = mk(rep % 7 == 0 ? 1e4 * MMEAN : MMEAN, 0, rep % 7 == 0 ? 1e4 : 1.0);
            std::vector<P> js;
            for (int k = 0; k < nj; k++) {
                const double m = (k % 5 == 0) ? 30 * MMEAN : MMEAN;
                P pj = mk(m, k + 1, m / MMEAN);
                const double ro = std::max(pi.changeover.getRout(), pj.changeover.getRout());
                const double u = std::uniform_real_distribution<double>(0, 1)(rng);
                const double r = (k % 4 == 3) ? ro * (1 + (u < 0.5 ? -1e-12 : 1e-12)) : ro * (0.05 + 2.5 * u);
                place(pj, pi, r);
                js.push_back(pj);
            }
            H4::ForceH4 fo, fk; fo.clear(); fk.clear();
            for (auto& pj : js) IO.calcAccJerkPairSingleSingle(fo, pi, pj);
            std::vector<hnb::QBlk> b((nj + 3) / 4); std::memset(b.data(), 0, b.size() * sizeof(hnb::QBlk));
            for (int k = 0; k < nj; k++) hnb::qSet(b[k >> 2], k & 3, js[k], 0.0, false, js[k].mass, k);
            double r2[32];
            hnb::listQ(fk, pi, pi.id, b.data(), nj, r2, 0.0, 1.0);
            const double r = std::max(relv(fk, fo), std::fabs(fk.pot - fo.pot) / std::fabs(fo.pot));
            n++; mx = std::max(mx, r); big += r > 1e-14;
        }
        std::printf("random mixed lists (kernel vs ORIGINAL sequential): lists %ld max rel diff %.3e lists > 1e-14: %ld\n", n, mx, big);
        fails += big;
    }
    std::printf("ADV %s (failures %d)\n", fails ? "FAIL" : "PASS", fails);
    return fails ? 1 : 0;
}
