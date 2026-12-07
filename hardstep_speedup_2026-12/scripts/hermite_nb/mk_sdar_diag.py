#!/usr/bin/env python3
"""Hermite neighbour force diagnosis (2026-12-05): make the SDAR copies of the diagnosis under .build/hnbd/.
   python3 PeTar/test/stig/hermite_nb/mk_sdar_diag.py        (workspace root; the SDAR repo is not touched)

All copies get light timers (-DHNB_LT): rdtsc once per predictAll and once per calcAccJerkNBList call (not per pair),
printed at exit as one HNB_LT line. Without -DHNB_LT the copies behave as their sources.
  sdar_L  = .build/hnb/sdar_orig + LT                      (base, A)
  sdar_CL = .build/hnb/sdar_C    + LT                      (C as on 2026-12-04)
  sdar_BL = .build/hnb/sdar_B    + LT                      (B as on 2026-12-04)
  sdar_Q  = sdar_BL with the j data as blocks of 4 (hnb::QBlk, -DHERMITE_NB_Q): one base pointer instead of 16
            arrays; the scalar loop (Q) or the AVX2 kernel (QB, -DHERMITE_NB_AVX2) reads the blocks.
            -DHNB_Q_STATIC_SKIP (measurement only): the fill copies the per-particle constant fields only when the
            particle at a list position changed.
sdar_L and sdar_Q also take -DHNB_LOCAL_ACC (local force accumulator in the single loop, see local_acc()).
"""
import os, shutil, subprocess, sys

W = os.path.abspath(os.path.join(os.path.dirname(__file__), '../../../..'))
S, D = os.path.join(W, '.build/hnb'), os.path.join(W, '.build/hnbd')
HI = 'src/Hermite/hermite_integrator.h'

LT_H = r'''#pragma once
// hermite_nb diagnosis 2026-12-05 (SDAR copy only): light timers, rdtsc per call of predictAll / calcAccJerkNBList
#ifdef HNB_LT
#include <cstdio>
#include <x86intrin.h>
namespace hnblt {
struct Acc {
    unsigned long long c[4] = {0, 0, 0, 0}, n[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    ~Acc() {
        std::fprintf(stderr, "HNB_LT predict_cyc %llu predict_calls %llu predict_singles %llu nblist_cyc %llu nblist_calls %llu nblist_act %llu nblist_jlist %llu fillall_cyc %llu fillall_calls %llu\n",
                     c[0], n[0], n[4], c[1], n[1], n[5], n[6], c[2], n[2]);
    }
};
inline Acc acc;
struct Scope {
    int s; unsigned long long t;
    explicit Scope(int s_): s(s_), t(__rdtsc()) {}
    ~Scope() { acc.c[s] += __rdtsc() - t; acc.n[s]++; }
};
}
#define HNB_LT_SCOPE(s) hnblt::Scope hnblt_scope_##s(s)
#define HNB_LT_ADD(s, v) (hnblt::acc.n[s] += (unsigned long long)(v))
#else
#define HNB_LT_SCOPE(s)
#define HNB_LT_ADD(s, v)
#endif
'''


def rep(t, old, new, count=1):
    n = t.count(old)
    if n != count:
        sys.exit(f'pattern found {n} times (expected {count}):\n{old}')
    return t.replace(old, new)


def add_lt(t):
    t = rep(t, '#pragma once\n', '#pragma once\n#include "hnb_lt.h"\n')
    t = rep(t, '''        void predictAll(const Float _time_pred) {
''', '''        void predictAll(const Float _time_pred) {
            HNB_LT_SCOPE(0); HNB_LT_ADD(4, index_dt_sorted_single_.getSize());
''')
    t = rep(t, '''                                      const int* _index_group,
                                      const int  _n_group) {
''', '''                                      const int* _index_group,
                                      const int  _n_group) {
            HNB_LT_SCOPE(1); HNB_LT_ADD(5, _n_single); HNB_LT_ADD(6, (unsigned long long)_n_single*index_dt_sorted_single_.getSize());
''')
    return t


def copy(src, dst, f):
    p = os.path.join(D, dst)
    if os.path.exists(p):
        shutil.rmtree(p)
    shutil.copytree(os.path.join(S, src), p)
    with open(os.path.join(p, 'src/Hermite/hnb_lt.h'), 'w') as fo:
        fo.write(LT_H)
    fn = os.path.join(p, HI)
    t = open(fn).read()
    t = f(add_lt(t))
    open(fn, 'w').write(t)


def q(t):
    t = rep(t, '''        typename Tacc::SoA nb_soa_;
        std::vector<Float> nb_crit_sq_, nb_mass_, nb_r2_;
        std::vector<char> nb_flag_;
        std::vector<int> nb_pos_;     // particle index -> list position
        bool nb_soa_fresh_ = false;   // filled by predictAll for the next calcAccJerkNBList

        void nbSoAResize() {
            const int n = index_dt_sorted_single_.getSize();
            const int np = particles.getSize();
            nb_soa_.resize(n);
            if ((int)nb_crit_sq_.size() < n) { nb_crit_sq_.resize(n); nb_mass_.resize(n); nb_r2_.resize(n); nb_flag_.resize(n); }
            if ((int)nb_pos_.size() < np) nb_pos_.resize(np);
        }
        void nbSoASetOne(const int k, const int i) {
            nb_soa_.set(k, pred_[i]);
            nb_crit_sq_[k] = neighbors[i].r_neighbor_crit_sq;
            nb_flag_[k] = neighbors[i].initial_step_flag;
            nb_mass_[k] = particles[i].mass;
            nb_pos_[i] = k;
        }
        void nbSoAFillAll() {
            nbSoAResize();
''', '''        // diagnosis 2026-12-05 (sdar_Q): blocks of 4 j (hnb::QBlk), position k = lane k&3 of block k>>2
        std::vector<typename Tacc::QBlk> nb_q_;
        std::vector<Float> nb_r2_;
        std::vector<int> nb_pos_;     // particle index -> list position
        bool nb_soa_fresh_ = false;   // filled by predictAll for the next calcAccJerkNBList

        void nbSoAResize() {
            const int n = index_dt_sorted_single_.getSize();
            const int np = particles.getSize();
            if ((int)nb_q_.size()*4 < n) nb_q_.resize((n+3)/4);
            if ((int)nb_r2_.size() < n+4) nb_r2_.resize(n+4);
            if ((int)nb_pos_.size() < np) nb_pos_.resize(np);
        }
        void nbSoASetOne(const int k, const int i) {
            Tacc::qSet(nb_q_[k>>2], k&3, pred_[i], neighbors[i].r_neighbor_crit_sq, neighbors[i].initial_step_flag, particles[i].mass, i);
            nb_pos_[i] = k;
        }
        void nbSoAFillAll() {
            HNB_LT_SCOPE(2);
            nbSoAResize();
''')
    t = rep(t, '''            const auto soa = nb_soa_.view();
            const Float* nb_crit_sq = nb_crit_sq_.data();
            const char* nb_flag = nb_flag_.data();
            const Float* nb_mass = nb_mass_.data();
#ifdef HERMITE_NB_AVX2
            Float* r2_list = nb_r2_.data();
            manager->interaction.calcAccJerkSingleListSoA(_fi, _pi, _pid, soa, n_single, r2_list);
#endif
            for (int i=0; i<n_single; i++) {
                const int j = single_list[i];
                if (_pid==soa.id[i]) continue;
                if (soa.m[i]==0) continue;
#ifdef HERMITE_NB_AVX2
                const Float r2 = r2_list[i];
#else
                Float r2 = manager->interaction.calcAccJerkPairSingleSingleSoA(_fi, _pi, soa, i);
#endif
                ASSERT(r2>0.0);
                _nbi.checkAndAddNeighborSingleSoA(r2, particles[j], nb_crit_sq[i], nb_flag[i], nb_mass[i], j);
            }
''', '''            const auto* qb = nb_q_.data();
#ifdef HERMITE_NB_AVX2
            Float* r2_list = nb_r2_.data();
            manager->interaction.calcAccJerkSingleListQ(_fi, _pi, _pid, qb, n_single, r2_list);
#endif
            for (int i=0; i<n_single; i++) {
                const auto& b = qb[i>>2];
                const int l = i&3;
                if (_pid==b.id[l]) continue;
                if (b.m[l]==0) continue;
#ifdef HERMITE_NB_AVX2
                const Float r2 = r2_list[i];
#else
                Float r2 = manager->interaction.calcAccJerkPairSingleSingleQ(_fi, _pi, b, l);
#endif
                ASSERT(r2>0.0);
                const int j = b.j[l];
                _nbi.checkAndAddNeighborSingleSoA(r2, particles[j], b.crit[l], b.flag[l], b.pm[l], j);
            }
''')
    t = rep(t, '''                nb_flag_[nb_pos_[i]] = nbi.initial_step_flag;''',
            '''                nb_q_[nb_pos_[i]>>2].flag[nb_pos_[i]&3] = nbi.initial_step_flag;''')
    return t


def local_acc(t):
    """-DHNB_LOCAL_ACC: the single-list force sums go to a local ForceH4 (can live in registers), copied to _fi after
    the single loop. _fi is +0 before the loop and the additions keep their order, so the result is bitwise the same."""
    t = rep(t, '''            _fi.clear();
            _nbi.resetNeighbor();
''', '''            _fi.clear();
            _nbi.resetNeighbor();
#ifdef HNB_LOCAL_ACC
            ForceH4 hnb_fl; hnb_fl.clear();
#define HNB_FI hnb_fl
#else
#define HNB_FI _fi
#endif
''')
    t = rep(t, 'calcAccJerkPairSingleSingle(_fi, _pi, pj);', 'calcAccJerkPairSingleSingle(HNB_FI, _pi, pj);')
    if 'calcAccJerkPairSingleSingleQ(_fi' in t:
        t = rep(t, 'calcAccJerkPairSingleSingleQ(_fi, _pi, b, l);', 'calcAccJerkPairSingleSingleQ(HNB_FI, _pi, b, l);')
        t = rep(t, 'calcAccJerkSingleListQ(_fi, _pi, _pid, qb, n_single, r2_list);', 'calcAccJerkSingleListQ(HNB_FI, _pi, _pid, qb, n_single, r2_list);')
    t = rep(t, '''
            auto* group_ptr = groups.getDataAddress();

            // resolved group list
            const int n_group_resolve = index_group_resolve_.getSize();
            for (int i=0; i<n_group_resolve; i++) {
                const int j =index_group_resolve_[i];
                auto& groupj = group_ptr[j];
                if (_pid==groupj.particles.cm.id) continue;''', '''#ifdef HNB_LOCAL_ACC
            _fi = hnb_fl;
#endif
#undef HNB_FI

            auto* group_ptr = groups.getDataAddress();

            // resolved group list
            const int n_group_resolve = index_group_resolve_.getSize();
            for (int i=0; i<n_group_resolve; i++) {
                const int j =index_group_resolve_[i];
                auto& groupj = group_ptr[j];
                if (_pid==groupj.particles.cm.id) continue;''')
    return t


if __name__ == "__main__":
    os.makedirs(D, exist_ok=True)
    copy('sdar_orig', 'sdar_L', local_acc)
    copy('sdar_C', 'sdar_CL', lambda t: t)
    copy('sdar_B', 'sdar_BL', lambda t: t)
    copy('sdar_B', 'sdar_Q', lambda t: local_acc(q(t)))
    for d in ['sdar_L', 'sdar_CL', 'sdar_BL', 'sdar_Q']:
        base = {'sdar_L': 'sdar_orig', 'sdar_CL': 'sdar_C', 'sdar_BL': 'sdar_B', 'sdar_Q': 'sdar_B'}[d]
        r = subprocess.run(['diff', '-ruN', os.path.join(S, base, 'src'), os.path.join(D, d, 'src')], capture_output=True, text=True)
        open(os.path.join(D, d + '.diff'), 'w').write(r.stdout)
    print('made', D)
