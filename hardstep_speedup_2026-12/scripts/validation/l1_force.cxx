// Validation level 1 (2026-12-05): Hermite neighbour force of the ORIGINAL code vs the combined patch (ALL).
// Built twice from the same source (build_l1.sh): in the ORIGINAL tree and in the ALL tree (-DHERMITE_NB_Q
// -DHERMITE_NB_FAR_SKIP -fno-math-errno -DAR_TIME_SYNC_SECANT). Test code only; SDAR is not edited.
//
// Two checks per saved cluster state (dump.imbh.* in a dump directory):
//  1. "init" records: after HardIntegrator::initial() (every particle and group active) the force, neighbour
//     data and first block step of every single and group are written to <out>/init.txt. Comparing the files
//     of the two builds (l1_compare.py) is a direct ORIGINAL-binary vs ALL-binary comparison.
//  2. "shadow" check during the Hermite integration (same loop as HardIntegrator::integrateToTime, with
//     integrateSingleOneStepAct written out): before every force evaluation the original force loop of SDAR
//     (calcOneSingleAccJerkNB / calcOneGroupCMAccJerkNB / calcOneGroupMemberAccJerkNB, copied) is evaluated
//     with HermiteInteractionOrig (the ORIGINAL PeTar hermite_interaction.hpp, class renamed by build_l1.sh),
//     on the same predicted state. After the real evaluation the two are compared for every active i:
//     acc, jerk, pot, neighbour list (order and members), nearest neighbour, minimum mass, initial-step flag,
//     and the block step that the correction chooses with each force. Every pair is also checked: if the
//     FAR_SKIP criterion (r^2 > max r_out^2 (1 + 1e-10)) or the kernel criterion (x >= 1) holds, the ORIGINAL
//     pair must give exactly zero acc and jerk.
//     In the ORIGINAL build the shadow must reproduce the real evaluation exactly (check of the shadow itself).
// usage: l1_force <dump dir> <out dir> <tag> [max dumps]
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <dirent.h>
#include <exception>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <typeinfo>
#include <unordered_map>
#include <vector>
#include <omp.h>
#include <x86intrin.h>
// test-only access to the integrator's private arrays (force_, pred_, index lists)
#define private public
#define protected public
#include <particle_simulator.hpp>
#include "io.hpp"
#include "hard_assert.hpp"
#include "cluster_list.hpp"
#include "hard.hpp"
#include "soft_ptcl.hpp"
#include "static_variables.hpp"
#include "hermite_interaction_orig.hpp"
#undef private
#undef protected

static constexpr double FAR_MARGIN = 1e-10;   // as hnb::far_margin
static inline bool farP(const double r2, const double rout) { return r2 > rout * rout * (1.0 + FAR_MARGIN); }

struct Stats {
    unsigned long long pairs = 0, far = 0, far_exc = 0, xge1 = 0, xge1_exc = 0, near_bnd = 0, near_bnd_far = 0,
                       cross = 0, cross_exc = 0, nonfinite = 0;
    unsigned long long evals = 0, steps = 0, nb_list = 0, nb_order = 0, nb_count = 0, rmin = 0, mmin = 0, flag = 0,
                       dt_cmp = 0, dt_diff = 0, f_exact = 0, h_gt16 = 0, h_gt15 = 0, h_gt14 = 0, pot_gt14 = 0;
    double da = 0, dj = 0, dp = 0, da_abs = 0, dj_abs = 0;   // max relative differences
    double da_med_acc = 0;
};

static double norm3(const double* a) { return std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]); }
static double diff3(const double* a, const double* b) {
    const double d[3] = {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
    return norm3(d);
}
template <class F> static void addAbs(H4::ForceH4& fa, const F& t) {
    for (int d = 0; d < 3; d++) { fa.acc0[d] += std::fabs(t.acc0[d]); fa.acc1[d] += std::fabs(t.acc1[d]); }
    fa.pot += std::fabs(t.pot);
}

template <class Tparticle>
struct ShadowNB {
    std::vector<std::pair<int, int>> adr;   // (index, type 0 single 1 group)
    int ns = 0, ng = 0, r_min_index = -1, mass_min_index = -1;
    double r_min_sq = NUMERIC_FLOAT_MAX, r_min_mass = 0, mass_min = NUMERIC_FLOAT_MAX, crit = 0;
    bool flag = false;
    void from(const H4::Neighbor<Tparticle>& n) {   // state before the evaluation (resetNeighbor keeps r_min_mass, flag)
        adr.clear(); ns = ng = 0; r_min_index = mass_min_index = -1;
        r_min_sq = NUMERIC_FLOAT_MAX; mass_min = NUMERIC_FLOAT_MAX;
        r_min_mass = n.r_min_mass; crit = n.r_neighbor_crit_sq; flag = n.initial_step_flag;
    }
    void add(const double r2, const double crit_j, const double mass, const bool flag_j, const int index, const int type) {
        if (r2 < std::max(crit, crit_j)) { adr.push_back({index, type}); (type ? ng : ns)++; }
        if (r2 * r_min_mass < r_min_sq * mass) { r_min_sq = r2; r_min_index = index; r_min_mass = mass; }
        if (mass_min > mass) { mass_min = mass; mass_min_index = index; }
        if (flag_j) flag = true;
    }
};

template <class H>
struct Shadow {
    typedef PtclHard Tparticle;
    H& h;
    HermiteInteractionOrig I;
    Stats& st;
    struct Rec { int fidx; int kind; int ent; H4::ForceH4 f, fa; ShadowNB<Tparticle> nb; };   // kind 0 single, 1 group, 2 member
    std::vector<Rec> rec;
    std::vector<char> fs, fg;   // live initial_step_flag copies (singles, groups)
    Shadow(H& _h, Stats& _st) : h(_h), st(_st) {
        I.eps_sq = h.manager->interaction.eps_sq;
        I.gravitational_constant = h.manager->interaction.gravitational_constant;
    }
    double eps() const { return I.eps_sq; }

    // pair check: t = ORIGINAL contribution of one pair (or one group function call)
    void check(const H4::ForceH4& t, const double r2, const double rout, const double r2cur, const double xk, H4::ForceH4& fa) {
        st.pairs++;
        addAbs(fa, t);
        bool nz = false;
        for (int d = 0; d < 3; d++) nz |= (t.acc0[d] != 0.0) || (t.acc1[d] != 0.0);
        bool fin = std::isfinite(t.pot);
        for (int d = 0; d < 3; d++) fin &= std::isfinite(t.acc0[d]) && std::isfinite(t.acc1[d]);
        if (!fin) st.nonfinite++;
        const double r2e = r2 + eps();
        const bool f = farP(r2e, rout);
        if (f) { st.far++; if (nz) st.far_exc++; }
        if (xk >= 1.0) { st.xge1++; if (nz) st.xge1_exc++; }
        if (std::fabs(std::sqrt(r2e) / rout - 1.0) < 1e-6) { st.near_bnd++; if (f) st.near_bnd_far++; }
        const double R2 = rout * rout;
        if ((r2 - R2) * (r2cur - R2) < 0) { st.cross++; if (nz && f) st.cross_exc++; }
    }
    template <class Tg> static double gRout(const Tg& g) {
        auto* p = g.particles.getDataAddress();
        double r = 0;
        for (int i = 0; i < g.particles.getSize(); i++) r = std::max(r, (double)p[i].changeover.getRout());
        return r;
    }
    template <class A, class B> static double r2of(const A& a, const B& b) {
        const double dr[3] = {b.pos[0] - a.pos[0], b.pos[1] - a.pos[1], b.pos[2] - a.pos[2]};
        return dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2];
    }

    // calcOneSingleAccJerkNB (ORIGINAL SDAR loop); pcur: last corrected state of i (for the crossing count)
    template <class Tpi, class Tcur>
    void evalSingle(H4::ForceH4& fi, H4::ForceH4& fa, ShadowNB<Tparticle>& nb, const Tpi& pi, const int pid, const Tcur& pcur) {
        fi.clear(); fa.clear();
        const int* sl = h.index_dt_sorted_single_.getDataAddress();
        const int n_single = h.index_dt_sorted_single_.getSize();
        auto* pred = h.pred_.getDataAddress();
        for (int k = 0; k < n_single; k++) {
            const int j = sl[k];
            const auto& pj = pred[j];
            if (pid == pj.id) continue;
            if (pj.mass == 0) continue;
            const double r2 = I.calcAccJerkPairSingleSingle(fi, pi, pj);
            H4::ForceH4 t; t.clear(); I.calcAccJerkPairSingleSingle(t, pi, pj);
            const ChangeOver& cs = (pi.changeover.getRout() > pj.changeover.getRout()) ? pi.changeover : pj.changeover;
            const double xk = (std::sqrt(r2 + eps()) - cs.getRin()) * (1.0 / (cs.getRout() - cs.getRin()));   // norm_ as in setR
            check(t, r2, std::max(pi.changeover.getRout(), pj.changeover.getRout()), r2of(pcur, h.particles[j]), xk, fa);
            nb.add(r2, h.neighbors[j].r_neighbor_crit_sq, h.particles[j].mass, fs[j], j, 0);
        }
        auto* gp = h.groups.getDataAddress();
        const int off = h.index_offset_group_;
        for (int k = 0; k < h.index_group_resolve_.getSize(); k++) {
            const int j = h.index_group_resolve_[k];
            auto& gj = gp[j];
            if (pid == gj.particles.cm.id) continue;
            if (gj.particles.cm.mass == 0) continue;
            const double r2 = I.calcAccJerkPairSingleGroupMember(fi, pi, gj);
            auto** ma = gj.particles.getOriginAddressArray();
            for (int m = 0; m < gj.particles.getSize(); m++) {
                const auto& pm = *ma[m];
                H4::ForceH4 t; t.clear();
                const double r2m = I.calcAccJerkPairSingleSingle(t, pi, pm);
                check(t, r2m, std::max(pi.changeover.getRout(), pm.changeover.getRout()), r2m, -1, fa);
            }
            nb.add(r2, gj.perturber.r_neighbor_crit_sq, gj.particles.cm.mass, fg[j], j + off, 1);
        }
        for (int k = 0; k < h.index_group_cm_.getSize(); k++) {
            const int j = h.index_group_cm_[k];
            auto& gj = gp[j];
            if (pid == gj.particles.cm.id) continue;
            if (gj.particles.cm.mass == 0) continue;
            const auto& pj = pred[j + off];
            const double r2 = I.calcAccJerkPairSingleGroupCM(fi, pi, gj, pj);
            H4::ForceH4 t; t.clear(); I.calcAccJerkPairSingleGroupCM(t, pi, gj, pj);
            check(t, r2, std::max((double)pi.changeover.getRout(), gRout(gj)), r2of(pcur, gj.particles.cm), -1, fa);
            nb.add(r2, gj.perturber.r_neighbor_crit_sq, gj.particles.cm.mass, fg[j], j + off, 1);
        }
    }

    // calcOneGroupCMAccJerkNB
    template <class Tg, class Tpi>
    void evalGroupCM(H4::ForceH4& fi, H4::ForceH4& fa, ShadowNB<Tparticle>& nb, Tg& gi, const Tpi& pi) {
        fi.clear(); fa.clear();
        const int* sl = h.index_dt_sorted_single_.getDataAddress();
        const int n_single = h.index_dt_sorted_single_.getSize();
        auto* pred = h.pred_.getDataAddress();
        const double rgi = gRout(gi);
        const auto& pcur = gi.particles.cm;
        for (int k = 0; k < n_single; k++) {
            const int j = sl[k];
            const auto& pj = pred[j];
            if (pi.id == pj.id) continue;
            if (pj.mass == 0.0) continue;
            const double r2 = I.calcAccJerkPairGroupCMSingle(fi, gi, pi, pj);
            H4::ForceH4 t; t.clear(); I.calcAccJerkPairGroupCMSingle(t, gi, pi, pj);
            check(t, r2, std::max(std::max((double)pi.changeover.getRout(), (double)pj.changeover.getRout()), rgi), r2of(pcur, h.particles[j]), -1, fa);
            nb.add(r2, h.neighbors[j].r_neighbor_crit_sq, h.particles[j].mass, fs[j], j, 0);
        }
        auto* gp = h.groups.getDataAddress();
        const int off = h.index_offset_group_;
        for (int k = 0; k < h.index_group_resolve_.getSize(); k++) {
            const int j = h.index_group_resolve_[k];
            auto& gj = gp[j];
            if (pi.id == gj.particles.cm.id) continue;
            if (gj.particles.cm.mass == 0.0) continue;
            const double r2 = I.calcAccJerkPairGroupCMGroupMember(fi, gi, pi, gj);
            auto** ma = gj.particles.getOriginAddressArray();
            for (int m = 0; m < gj.particles.getSize(); m++) {
                const auto& pm = *ma[m];
                H4::ForceH4 t; t.clear();
                const double r2m = I.calcAccJerkPairGroupCMSingle(t, gi, pi, pm);
                check(t, r2m, std::max(std::max((double)pi.changeover.getRout(), rgi), (double)pm.changeover.getRout()), r2m, -1, fa);
            }
            nb.add(r2, gj.perturber.r_neighbor_crit_sq, gj.particles.cm.mass, fg[j], j + off, 1);
        }
        for (int k = 0; k < h.index_group_cm_.getSize(); k++) {
            const int j = h.index_group_cm_[k];
            auto& gj = gp[j];
            if (pi.id == gj.particles.cm.id) continue;
            if (gj.particles.cm.mass == 0.0) continue;
            const auto& pj = pred[j + off];
            const double r2 = I.calcAccJerkPairGroupCMGroupCM(fi, gi, pi, gj, pj);
            H4::ForceH4 t; t.clear(); I.calcAccJerkPairGroupCMGroupCM(t, gi, pi, gj, pj);
            check(t, r2, std::max(rgi, gRout(gj)), r2of(pcur, gj.particles.cm), -1, fa);
            nb.add(r2, gj.perturber.r_neighbor_crit_sq, gj.particles.cm.mass, fg[j], j + off, 1);
        }
    }

    // calcOneGroupMemberAccJerkNB: neighbours of the group from r^2 only, then the force of every member
    template <class Tg, class Tpi>
    void evalGroupMember(H4::ForceH4& fi, H4::ForceH4& fa, ShadowNB<Tparticle>& nb, Tg& gi, const Tpi& pi) {
        const int* sl = h.index_dt_sorted_single_.getDataAddress();
        const int n_single = h.index_dt_sorted_single_.getSize();
        auto* pred = h.pred_.getDataAddress();
        auto* gp = h.groups.getDataAddress();
        const int off = h.index_offset_group_;
        for (int k = 0; k < n_single; k++) {
            const int j = sl[k];
            const auto& pj = pred[j];
            if (pj.mass == 0.0) continue;
            nb.add(I.calcR2Pair(pi, pj), h.neighbors[j].r_neighbor_crit_sq, h.particles[j].mass, fs[j], j, 0);
        }
        for (int k = 0; k < h.index_group_resolve_.getSize(); k++) {
            const int j = h.index_group_resolve_[k];
            const auto& pj = pred[j + off];
            auto& gj = gp[j];
            if (pi.id == pj.id) continue;
            if (pj.mass == 0.0) continue;
            nb.add(I.calcR2Pair(pi, pj), gj.perturber.r_neighbor_crit_sq, gj.particles.cm.mass, fg[j], j + off, 1);
        }
        for (int k = 0; k < h.index_group_cm_.getSize(); k++) {
            const int j = h.index_group_cm_[k];
            auto& gj = gp[j];
            const auto& pj = pred[j + off];
            if (pj.mass == 0.0) continue;
            nb.add(I.calcR2Pair(pi, pj), gj.perturber.r_neighbor_crit_sq, gj.particles.cm.mass, fg[j], j + off, 1);
        }
        fi.clear(); fa.clear();
        auto** ma = gi.particles.getOriginAddressArray();
        for (int m = 0; m < gi.particles.getSize(); m++) {
            const int kj = gi.info.particle_index[m];
            auto& pkj = *(Tparticle*)ma[m];
            (void)pkj;
            auto& pk = h.particles[kj];
            Rec r; r.fidx = kj; r.kind = 2; r.ent = kj;
            r.nb.from(h.neighbors[kj]);
            evalSingle(r.f, r.fa, r.nb, pk, pi.id, pk);
            fs[kj] = r.nb.flag;
            for (int d = 0; d < 3; d++) {
                fi.acc0[d] += pk.mass * r.f.acc0[d]; fi.acc1[d] += pk.mass * r.f.acc1[d];
                fa.acc0[d] += pk.mass * r.fa.acc0[d]; fa.acc1[d] += pk.mass * r.fa.acc1[d];
            }
            fi.pot += pk.mass * r.f.pot; fa.pot += pk.mass * r.fa.pot;
            rec.push_back(r);
        }
        for (int d = 0; d < 3; d++) { fi.acc0[d] /= pi.mass; fi.acc1[d] /= pi.mass; fa.acc0[d] /= pi.mass; fa.acc1[d] /= pi.mass; }
        fi.pot /= pi.mass; fa.pot /= pi.mass;
    }

    // calcAccJerkNBList (ORIGINAL), before the real one
    void run(const int* is, const int ns, const int* ig, const int ng) {
        rec.clear();
        fs.assign(h.particles.getSize(), 0); fg.assign(h.groups.getSize(), 0);
        for (int k = 0; k < h.particles.getSize(); k++) fs[k] = h.neighbors[k].initial_step_flag;
        for (int k = 0; k < h.groups.getSize(); k++) fg[k] = h.groups[k].perturber.initial_step_flag;
        auto* pred = h.pred_.getDataAddress();
        for (int k = 0; k < ns; k++) {
            const int i = is[k];
            Rec r; r.fidx = i; r.kind = 0; r.ent = i;
            r.nb.from(h.neighbors[i]);
            evalSingle(r.f, r.fa, r.nb, pred[i], pred[i].id, h.particles[i]);
            fs[i] = r.nb.flag;
            rec.push_back(r);
        }
        const int off = h.index_offset_group_;
        for (int k = 0; k < ng; k++) {
            const int i = ig[k];
            auto& gi = h.groups[i];
            auto& pi = pred[i + off];
            Rec r; r.fidx = i + off; r.kind = 1; r.ent = i;
            r.nb.from(gi.perturber);
            if (gi.particles.cm.mass > 0) {
                if (gi.perturber.need_resolve_flag) evalGroupMember(r.f, r.fa, r.nb, gi, pi);
                else evalGroupCM(r.f, r.fa, r.nb, gi, pi);
            } else evalSingle(r.f, r.fa, r.nb, pi, pi.id, gi.particles.cm);
            fg[i] = r.nb.flag;
            rec.push_back(r);
        }
    }

    // compare with the real evaluation (force_, neighbors, group perturbers)
    void compare() {
        for (auto& r : rec) {
            const H4::ForceH4& f = h.force_[r.fidx];
            const H4::Neighbor<Tparticle>& n = (r.kind == 1) ? h.groups[r.ent].perturber : h.neighbors[r.ent];
            st.evals++;
            bool exact = f.pot == r.f.pot;
            for (int d = 0; d < 3; d++) exact &= (f.acc0[d] == r.f.acc0[d]) && (f.acc1[d] == r.f.acc1[d]);
            if (exact) st.f_exact++;
            const double a = norm3(r.f.acc0), j = norm3(r.f.acc1);
            const double da = diff3(f.acc0, r.f.acc0) / std::max(a, 1e-300), dj = diff3(f.acc1, r.f.acc1) / std::max(j, 1e-300);
            const double dp = std::fabs(f.pot - r.f.pot) / std::max(std::fabs(r.f.pot), 1e-300);
            const double da_abs = diff3(f.acc0, r.f.acc0) / std::max(norm3(r.fa.acc0), 1e-300);
            const double dj_abs = diff3(f.acc1, r.f.acc1) / std::max(norm3(r.fa.acc1), 1e-300);
            st.da = std::max(st.da, da); st.dj = std::max(st.dj, dj); st.dp = std::max(st.dp, dp);
            st.da_abs = std::max(st.da_abs, da_abs); st.dj_abs = std::max(st.dj_abs, dj_abs);
            const double m = std::max(da, dj);
            if (m > 1e-16) st.h_gt16++;
            if (m > 1e-15) st.h_gt15++;
            if (m > 1e-14) {
                st.h_gt14++;
                if (st.h_gt14 <= 20)
                    std::fprintf(stderr, "L1_BIG kind %d ent %d da %.3e dj %.3e da_abs %.3e dj_abs %.3e |a| %.3e sum|a_ij| %.3e\n", r.kind, r.ent, da, dj,
                                 da_abs, dj_abs, a, norm3(r.fa.acc0));
            }
            if (dp > 1e-14) st.pot_gt14++;
            // neighbours
            const int nn = n.neighbor_address.getSize();
            bool same_order = nn == (int)r.nb.adr.size();
            std::vector<std::pair<int, int>> real(nn);
            for (int q = 0; q < nn; q++) {
                real[q] = {n.neighbor_address[q].index, n.neighbor_address[q].type == H4::NBType::group ? 1 : 0};
                if (same_order && real[q] != r.nb.adr[q]) same_order = false;
            }
            auto s1 = real, s2 = r.nb.adr;
            std::sort(s1.begin(), s1.end()); std::sort(s2.begin(), s2.end());
            if (s1 != s2) st.nb_list++;
            if (!same_order) st.nb_order++;
            if (n.n_neighbor_single != r.nb.ns || n.n_neighbor_group != r.nb.ng) st.nb_count++;
            if (n.r_min_index != r.nb.r_min_index) st.rmin++;
            if (n.mass_min_index != r.nb.mass_min_index) st.mmin++;
            if (n.initial_step_flag != r.nb.flag) st.flag++;
        }
    }
};

// integrateSingleOneStepAct with the shadow check and the block-step comparison
template <class H>
void stepShadow(H& h, Shadow<H>& sh, Stats& st) {
    const Float time_next = h.getNextTime();
    h.dt_limit_ = h.step.calcNextDtLimit(time_next);
    h.predictAll(time_next);
    h.checkGroupResolve(h.n_act_group_);
    h.writeBackResolvedGroupAndCreateJParticleList(true);
    int* is = h.index_dt_sorted_single_.getDataAddress();
    int* ig = h.index_dt_sorted_group_.getDataAddress();
    const int ns = h.n_act_single_, ng = h.n_act_group_;
    sh.run(is, ns, ig, ng);
    h.calcAccJerkNBList(is, ns, ig, ng);
    sh.compare();
    // block step: correct copies with the ORIGINAL force and flag, compare with the real step
    typedef typename std::remove_reference<decltype(h.particles[0])>::type TP;
    typedef typename std::remove_reference<decltype(h.groups[0].particles.cm)>::type TC;
    std::vector<TP> cs(ns); std::vector<TC> cg(ng);
    for (int k = 0; k < ns; k++) cs[k] = h.particles[is[k]];
    for (int k = 0; k < ng; k++) cg[k] = h.groups[ig[k]].particles.cm;
    h.correctAndCalcDt4thList(is, ns, ig, ng, h.dt_limit_);
    size_t q = 0;
    for (int k = 0; k < ns; k++) {
        while (q < sh.rec.size() && !(sh.rec[q].kind == 0 && sh.rec[q].ent == is[k])) q++;
        if (q == sh.rec.size()) { std::fprintf(stderr, "L1 internal: single record missing\n"); std::exit(3); }
        H4::ForceH4 f = sh.rec[q].f;
        h.correctAndCalcDt4thOne(cs[k], f, h.dt_limit_, sh.rec[q].nb.flag);
        st.dt_cmp++;
        if (cs[k].dt != h.particles[is[k]].dt) st.dt_diff++;
    }
    for (int k = 0; k < ng; k++) {
        size_t p = 0;
        while (p < sh.rec.size() && !(sh.rec[p].kind == 1 && sh.rec[p].ent == ig[k])) p++;
        if (p == sh.rec.size()) { std::fprintf(stderr, "L1 internal: group record missing\n"); std::exit(3); }
        auto& gi = h.groups[ig[k]];
        H4::ForceH4 f = sh.rec[p].f;
        h.correctAndCalcDt4thOne(cg[k], f, std::min(h.dt_limit_, gi.info.dt_limit), sh.rec[p].nb.flag);
        st.dt_cmp++;
        if (cg[k].dt != gi.particles.cm.dt) st.dt_diff++;
    }
    h.updateTimeNextList(is, ns, ig, ng);
    h.time_ = time_next;
    h.profile.hermite_single_step_count += ns;
    h.profile.hermite_group_step_count += ng;
    st.steps++;
}

// the Hermite branch of HardIntegrator::integrateToTime with stepShadow in place of integrateSingleOneStepAct
static void integrateShadow(HardIntegrator& hi, const double time_end, Stats& st, const long max_steps) {
    auto& h = hi.h4_int;
    Shadow<typename std::remove_reference<decltype(h)>::type> sh(h, st);
    long n = 0;
    while (h.getTimeInt() < time_end && n < max_steps) {
        auto& ib = h.integrateGroupsOneStep();
        if (ib.status != AR::InterruptStatus::none) {
            if (hi.manager->ar_manager.interrupt_detection_option == 1) ib.clear();
            else break;
        }
#ifdef HARD_COUNT_NO_NEIGHBOR
        hi.checkNeighborExist();
#endif
        stepShadow(h, sh, st);
        n++;
        h.adjustGroups(false);
        const PS::S32 n_init_group = h.getNInitGroup();
        const PS::S32* group_index = h.getSortDtIndexGroup();
#ifdef SOFT_PERT
        PS::S32 n_tt = hi.tidal_tensor.size();
#endif
        for (int i = 0; i < n_init_group; i++) {
            auto& groupi = h.groups[group_index[i]];
            auto& pcm = groupi.particles.cm;
            PS::F64 m_fac = pcm.mass * Ptcl::mean_mass_inv;
            pcm.changeover.setR(m_fac, hi.manager->r_in_base, hi.manager->r_out_base);
#ifdef SOFT_PERT
            PS::S32 tt_id_member = groupi.particles[0].getTidalTensorID();
            if (tt_id_member > 0 && tt_id_member < n_tt) {
                PS::S32 n_members = groupi.particles.getSize();
                TidalTensor* tidal_tensor_i = &hi.tidal_tensor[tt_id_member - 1];
                if (int(tidal_tensor_i->group_id) == n_members) {
                    bool tt_consistent = true;
                    for (PS::S32 k = 1; k < n_members; k++)
                        if (tt_id_member != groupi.particles[k].getTidalTensorID()) { tt_consistent = false; break; }
                    if (tt_consistent) groupi.perturber.soft_pert = tidal_tensor_i;
                }
            }
#endif
        }
        h.initialIntegration();
        h.modifySingleParticles();
        h.sortDtAndSelectActParticle();
        h.info.time_origin = h.getTime();
    }
}

// initial state records: force, neighbours, first step of every single and group
static void writeInit(FILE* fo, const std::string& name, HardIntegrator& hi) {
    auto& h = hi.h4_int;
    const int off = h.index_offset_group_;
    auto nbs = [&](const H4::Neighbor<PtclHard>& n) {
        std::string s;
        char b[64];
        std::snprintf(b, sizeof(b), " nb %d %d %d %d %d %.17e", n.n_neighbor_single, n.n_neighbor_group, n.r_min_index,
                      n.mass_min_index, (int)n.initial_step_flag, n.r_min_sq);
        s += b;
        s += " L";
        for (int q = 0; q < n.neighbor_address.getSize(); q++) {
            std::snprintf(b, sizeof(b), " %d", n.neighbor_address[q].index);
            s += b;
        }
        return s;
    };
    auto fstr = [&](const H4::ForceH4& f) {
        char b[512];
        std::snprintf(b, sizeof(b), " %.17e %.17e %.17e %.17e %.17e %.17e %.17e", f.acc0[0], f.acc0[1], f.acc0[2], f.acc1[0],
                      f.acc1[1], f.acc1[2], f.pot);
        return std::string(b);
    };
    for (int k = 0; k < h.index_dt_sorted_single_.getSize(); k++) {
        const int i = h.index_dt_sorted_single_[k];
        std::fprintf(fo, "%s S %d %lld dt %.17e%s%s\n", name.c_str(), i, (long long)h.particles[i].id, h.particles[i].dt,
                     fstr(h.force_[i]).c_str(), nbs(h.neighbors[i]).c_str());
    }
    for (int k = 0; k < h.index_dt_sorted_group_.getSize(); k++) {
        const int g = h.index_dt_sorted_group_[k];
        auto& gi = h.groups[g];
        std::fprintf(fo, "%s G %d %lld dt %.17e%s%s res %d\n", name.c_str(), g, (long long)gi.particles[0].id, gi.particles.cm.dt,
                     fstr(h.force_[g + off]).c_str(), nbs(gi.perturber).c_str(), (int)gi.perturber.need_resolve_flag);
    }
}

int main(int argc, char** argv) {
    if (argc < 4) { std::cerr << "usage: l1_force <dump dir> <out dir> <tag> [max dumps] [max steps per dump]\n"; return 2; }
    const std::string dir(argv[1]), out(argv[2]), tag(argv[3]);
    const int max_dumps = argc > 4 ? std::atoi(argv[4]) : 1 << 30;
    const long max_steps = argc > 5 ? std::atol(argv[5]) : (1L << 60);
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
        while (dirent* e = readdir(d)) { std::string n(e->d_name); if (n.rfind("dump.", 0) == 0) dumps.push_back(n); }
        closedir(d);
    }
    std::sort(dumps.begin(), dumps.end());
    if ((int)dumps.size() > max_dumps) dumps.resize(max_dumps);
    FILE* fo = std::fopen((out + "/init_" + tag + ".txt").c_str(), "w");
    if (!fo) { std::cerr << "cannot write " << out << "\n"; return 2; }
    Stats st;
    int n_h4 = 0, n_sym = 0;
    const auto c0 = std::chrono::steady_clock::now();
    for (const auto& name : dumps) {
        HardDump dmp;
        dmp.readOneCluster((dir + "/" + name).c_str());
        HardIntegrator hi;
        hi.initial(dmp.ptcl_bk.getPointer(), dmp.n_ptcl, dmp.ptcl_arti_bk.getPointer(), dmp.n_group,
                   dmp.n_member_in_group.getPointer(), &manager, dmp.time_offset);
        if (hi.use_sym_int) { n_sym++; hi.clear(); continue; }
        n_h4++;
        writeInit(fo, name, hi);
        integrateShadow(hi, dmp.time_end, st, max_steps);
        hi.clear();
    }
    std::fclose(fo);
    const double w = std::chrono::duration<double>(std::chrono::steady_clock::now() - c0).count();
    std::printf("L1 %s dumps %zu hermite %d ar_only %d wall %.1f\n", tag.c_str(), dumps.size(), n_h4, n_sym, w);
    std::printf("L1 %s steps %llu evals %llu exact %llu gt1e-16 %llu gt1e-15 %llu gt1e-14 %llu pot_gt1e-14 %llu\n", tag.c_str(), st.steps,
                st.evals, st.f_exact, st.h_gt16, st.h_gt15, st.h_gt14, st.pot_gt14);
    std::printf("L1 %s maxrel acc %.3e jerk %.3e pot %.3e | rel to sum|pair| acc %.3e jerk %.3e\n", tag.c_str(), st.da, st.dj, st.dp,
                st.da_abs, st.dj_abs);
    std::printf("L1 %s neighbour_list_diff %llu order_diff %llu count_diff %llu nearest_diff %llu massmin_diff %llu flag_diff %llu\n",
                tag.c_str(), st.nb_list, st.nb_order, st.nb_count, st.rmin, st.mmin, st.flag);
    std::printf("L1 %s block_step compared %llu differ %llu\n", tag.c_str(), st.dt_cmp, st.dt_diff);
    std::printf("L1 %s pairs %llu far %llu far_nonzero %llu x>=1 %llu x>=1_nonzero %llu near_rout(1e-6) %llu near_and_far %llu "
                "cross_rout %llu cross_far_nonzero %llu nonfinite %llu\n",
                tag.c_str(), st.pairs, st.far, st.far_exc, st.xge1, st.xge1_exc, st.near_bnd, st.near_bnd_far, st.cross, st.cross_exc,
                st.nonfinite);
    return 0;
}
