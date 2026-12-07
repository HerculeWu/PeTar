#!/usr/bin/env python3
"""Hermite neighbour force, combined version A + B + C(Q) + E (2026-12-05): make the SDAR copies under .build/hnbd/.
   python3 PeTar/test/stig/hermite_nb/mk_sdar_combined.py        (workspace root; the SDAR repo is not touched)

  sdar_X   SDAR (.build/hnb/sdar_orig = SDAR 9e9697a) + new file src/Hermite/hermite_nb_q.h + small hooks in
           src/Hermite/hermite_integrator.h, all under -DHERMITE_NB_Q. This copy is the proposed SDAR change; its
           diff against SDAR is written to PeTar/test/stig/hermite_nb/reports/sdar_combined.diff.
  sdar_XL  sdar_X + light timers (-DHNB_LT, same as mk_sdar_diag.py), used for the replay timings only.

The single-j part of calcOneSingleAccJerkNB is the QB loop of .build/hnbd/sdar_Q (2026-12-05 diagnosis) moved into
H4::NBQList: j data as blocks of 4 (filled in predictAll, refilled if calcAccJerkNBList is called without a
preceding predictAll), one call of the interaction's list kernel per i, then the neighbour bookkeeping per j in the
original order with the original logic, and the neighbour flag of i written back into its block after each i (the
original loop reads the flag of j live). Option C's SoA arrays and the scalar Q loop are not in this copy.
"""
import os, shutil, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mk_sdar_diag import rep, add_lt, LT_H, W, S, D, HI

NBQ_H = r'''#pragma once
// Hermite neighbour force with the single j list stored as blocks of 4 j (array of structures of arrays) for a
// 4-wide force kernel. Used only with -DHERMITE_NB_Q. The interaction class Tacc provides
//   Tacc::QBlk                                    block of 4 j: x y z vx vy vz m rin rout norm coff potoff crit pm
//                                                 (arrays of 4 double), id[4], j[4] (particle index), flag[4]
//   Tacc::qSet(block, lane, pred, crit, flag, mass, index)          fill one lane
//   interaction.calcAccJerkSingleListQ(fi, pi, pid, blocks, n, r2)  force of the whole list on i, r^2 per j
#ifdef HERMITE_NB_Q
#include <vector>
#include "Common/Float.h"
#include "Hermite/neighbor.h"

namespace H4 {
    template <class Tacc>
    struct NBQList {
        std::vector<typename Tacc::QBlk> blk; // list position k = lane k&3 of block k>>2
        std::vector<Float> r2;                // r^2 per list position, from the kernel
        std::vector<int> pos;                 // particle index -> list position
        bool fresh = false;                   // filled by predictAll for the next calcAccJerkNBList

        void resize(const int _n, const int _n_particle) {
            if ((int)blk.size()*4 < _n) blk.resize((_n+3)/4);
            if ((int)r2.size() < _n+4) r2.resize(_n+4);
            if ((int)pos.size() < _n_particle) pos.resize(_n_particle);
        }

        template <class Tpred, class Tnb>
        void set(const int _k, const int _i, const Tpred& _pred, const Tnb& _nb, const Float _mass) {
            Tacc::qSet(blk[_k>>2], _k&3, _pred, _nb.r_neighbor_crit_sq, _nb.initial_step_flag, _mass, _i);
            pos[_i] = _k;
        }

        //! fill all list positions (when calcAccJerkNBList is called without predictAll before it)
        template <class Tpred, class Tnb, class Tptcl>
        void fill(const int* _index, const int _n, const Tpred* _pred, const Tnb* _nb, const Tptcl* _ptcl, const int _n_particle) {
            resize(_n, _n_particle);
            for (int k=0; k<_n; k++) {
                const int i = _index[k];
                set(k, i, _pred[i], _nb[i], _ptcl[i].mass);
            }
        }

        //! the neighbour flag of particle _i changed (the original loop reads it live)
        void setFlag(const int _i, const bool _flag) { blk[pos[_i]>>2].flag[pos[_i]&3] = _flag; }

        //! same as Neighbor::checkAndAddNeighborSingle with the j data taken from the block
        template <class Tparticle, class Tp>
        static void checkAndAddNeighbor(Neighbor<Tparticle>& _nbi, const Float _r2, Tp& _particle, const Float _crit_sq, const bool _init_flag, const Float _mass, const int _index) {
            if (_r2<std::max(_nbi.r_neighbor_crit_sq,_crit_sq)) {
                _nbi.neighbor_address.addMember(NBAdr<Tparticle>(&_particle, _index));
                _nbi.n_neighbor_single++;
            }
            // mass weighted nearest neigbor
            const Float mass = _mass;
            if (_r2*_nbi.r_min_mass < _nbi.r_min_sq*mass) {
                _nbi.r_min_sq = _r2;
                _nbi.r_min_index = _index;
                _nbi.r_min_mass = mass;
            }
            // minimum mass
            if(_nbi.mass_min>mass) {
                _nbi.mass_min = mass;
                _nbi.mass_min_index = _index;
            }
            // if neighbor step need update, also set update flag for i particle
            if(_init_flag) _nbi.initial_step_flag = true;
        }

        //! force from the whole single list on i (one kernel call) and the neighbour bookkeeping per j, in list order
        template <class Tpi, class Tparticle, class Tptcl>
        void calcAccJerkNB(Tacc& _interaction, ForceH4& _fi, Neighbor<Tparticle>& _nbi, const Tpi& _pi, const int _pid, const int _n, Tptcl* _ptcl) {
            const auto* q = blk.data();
            Float* r2l = r2.data();
            _interaction.calcAccJerkSingleListQ(_fi, _pi, _pid, q, _n, r2l);
            for (int i=0; i<_n; i++) {
                const auto& b = q[i>>2];
                const int l = i&3;
                if (_pid==b.id[l]) continue;
                if (b.m[l]==0) continue;
                const Float r2i = r2l[i];
                ASSERT(r2i>0.0);
                const int j = b.j[l];
                checkAndAddNeighbor(_nbi, r2i, _ptcl[j], b.crit[l], b.flag[l], b.pm[l], j);
            }
        }
    };
}
#endif
'''


def hooks(t):
    t = rep(t, '#include "Hermite/neighbor.h"\n', '#include "Hermite/neighbor.h"\n#include "Hermite/hermite_nb_q.h"\n')
    t = rep(t, '''        COMM::List<Tparticle> pred_; // predictor
''', '''        COMM::List<Tparticle> pred_; // predictor
#ifdef HERMITE_NB_Q
        NBQList<Tacc> nb_q_; // single j list as blocks of 4 (hermite_nb_q.h)
#endif
''')
    t = rep(t, '''            auto* pred = pred_.getDataAddress();
            for (int k=0; k<n_single; k++){
                const int i = index_dt_sorted_single_[k];
                const Float dt = _time_pred - ptcl[i].time;''', '''            auto* pred = pred_.getDataAddress();
#ifdef HERMITE_NB_Q
            nb_q_.resize(n_single, particles.getSize());
#endif
            for (int k=0; k<n_single; k++){
                const int i = index_dt_sorted_single_[k];
                const Float dt = _time_pred - ptcl[i].time;''')
    t = rep(t, '''                pred[i].mass = ptcl[i].mass;
            }
''', '''                pred[i].mass = ptcl[i].mass;
#ifdef HERMITE_NB_Q
                nb_q_.set(k, i, pred[i], neighbors[i], ptcl[i].mass);
#endif
            }
#ifdef HERMITE_NB_Q
            nb_q_.fresh = true;
#endif
''')
    t = rep(t, '''            auto* ptcl = pred_.getDataAddress();
            for (int i=0; i<n_single; i++) {
                const int j = single_list[i];
                ASSERT(j<pred_.getSize());
                const auto& pj = ptcl[j];
                if (_pid==pj.id) continue;
                if (pj.mass==0) continue;
                Float r2 = manager->interaction.calcAccJerkPairSingleSingle(_fi, _pi, pj);
                ASSERT(r2>0.0);
                _nbi.checkAndAddNeighborSingle(r2, particles[j], neighbors[j], j);
            }
''', '''            auto* ptcl = pred_.getDataAddress();
#ifdef HERMITE_NB_Q
            (void)single_list; (void)ptcl;
            nb_q_.calcAccJerkNB(manager->interaction, _fi, _nbi, _pi, _pid, n_single, particles.getDataAddress());
#else
            for (int i=0; i<n_single; i++) {
                const int j = single_list[i];
                ASSERT(j<pred_.getSize());
                const auto& pj = ptcl[j];
                if (_pid==pj.id) continue;
                if (pj.mass==0) continue;
                Float r2 = manager->interaction.calcAccJerkPairSingleSingle(_fi, _pi, pj);
                ASSERT(r2>0.0);
                _nbi.checkAndAddNeighborSingle(r2, particles[j], neighbors[j], j);
            }
#endif
''')
    t = rep(t, '''            auto* neighbor_ptr = neighbors.getDataAddress();
            for (int k=0; k<_n_single; k++) {
                const int i = _index_single[k];
                auto& pi = pred_ptr[i];
                auto& fi = force_ptr[i];
                auto& nbi = neighbor_ptr[i];
                calcOneSingleAccJerkNB(fi, nbi, pi, pi.id);
            }
''', '''            auto* neighbor_ptr = neighbors.getDataAddress();
#ifdef HERMITE_NB_Q
            if (!nb_q_.fresh) nb_q_.fill(index_dt_sorted_single_.getDataAddress(), index_dt_sorted_single_.getSize(), pred_ptr, neighbor_ptr, particles.getDataAddress(), particles.getSize());
            nb_q_.fresh = false;
#endif
            for (int k=0; k<_n_single; k++) {
                const int i = _index_single[k];
                auto& pi = pred_ptr[i];
                auto& fi = force_ptr[i];
                auto& nbi = neighbor_ptr[i];
                calcOneSingleAccJerkNB(fi, nbi, pi, pi.id);
#ifdef HERMITE_NB_Q
                nb_q_.setFlag(i, nbi.initial_step_flag);
#endif
            }
''')
    return t


def make(dst, lt):
    p = os.path.join(D, dst)
    if os.path.exists(p):
        shutil.rmtree(p)
    shutil.copytree(os.path.join(S, 'sdar_orig'), p)
    open(os.path.join(p, 'src/Hermite/hermite_nb_q.h'), 'w').write(NBQ_H)
    fn = os.path.join(p, HI)
    t = hooks(open(fn).read())
    if lt:
        open(os.path.join(p, 'src/Hermite/hnb_lt.h'), 'w').write(LT_H)
        t = add_lt(t)
    open(fn, 'w').write(t)


if __name__ == '__main__':
    os.makedirs(D, exist_ok=True)
    make('sdar_X', False)
    make('sdar_XL', True)
    # diff of the proposed change against the SDAR repository (sdar_orig is a copy of SDAR 9e9697a)
    rel = lambda x: os.path.relpath(x, W)
    r = subprocess.run(['diff', '-ruN', rel(os.path.join(W, 'SDAR', 'src')), rel(os.path.join(D, 'sdar_X', 'src'))],
                       capture_output=True, text=True, cwd=W)
    out = os.path.join(W, 'PeTar/test/stig/hermite_nb/reports/sdar_combined.diff')
    open(out, 'w').write(r.stdout)
    print('made', D + '/sdar_X', D + '/sdar_XL', 'diff', out)
