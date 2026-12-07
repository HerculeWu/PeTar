#pragma once
// Hermite neighbour force tests (2026-12-04, test/stig/hermite_nb). Hooks used by hermite_interaction.hpp.
//
// -D HERMITE_NB_COUNT     count pairs by distance class and the number of j inside r_out per i evaluation
//                         (measurement only; printed by hnb::count_print, called from the replay tool)
// -D HERMITE_NB_FAR_SKIP  option A: when r^2 > (largest r_out of all changeovers of the pair)^2 (1 + margin),
//                         skip the changeover polynomials and the jerk. Every changeover then has x >= 1,
//                         so W_acc0 = W_acc1 = 0 exactly and acc0/acc1 only receive +-0 (no change, the
//                         accumulators start at +0 and never become -0). The potential keeps the original
//                         path (sqrt, calcPotWTwo = pot_off * r), so results are bitwise identical.
// Without these macros nothing here is used.
#include <cstdio>
#include <cstdint>
#include <cmath>
#include "Common/Float.h"
#include "changeover.hpp"
#include "Hermite/hermite_particle.h"

namespace hnb {

// relative margin on r^2: guarantees x = (r - r_in) norm >= 1 in floating point (round-off is ~1e-16)
constexpr Float far_margin = 1e-10;

#ifdef HNB_QB_SKIPSTAT
struct FarStat { unsigned long long calls = 0, hit = 0; };   // measurement only: option A hits outside the kernel
inline FarStat far_stat;
#endif

//! true if r2 is beyond every changeover radius r_out (with margin)
inline bool far(const Float r2, const Float rout_max) {
#ifdef HNB_QB_SKIPSTAT
    far_stat.calls++;
    far_stat.hit += r2 > rout_max * rout_max * (1.0 + far_margin);
#endif
    return r2 > rout_max * rout_max * (1.0 + far_margin);
}

//! largest r_out of the members of a group (particles with .changeover)
template <class Tgroup>
inline Float groupRoutMax(const Tgroup& _g) {
    auto* p = _g.particles.getDataAddress();
    Float r = 0.0;
    for (int i = 0; i < _g.particles.getSize(); i++) r = std::max(r, p[i].changeover.getRout());
    return r;
}

// potential of the far path, written exactly as in hermite_interaction.hpp (same operations, same order)
//! single i - single j (also single i - resolved member j)
template <class Tpi, class Tpj>
inline void potFarSS(H4::ForceH4& _fi, const Float _G, const Tpi& _pi, const Tpj& _pj, const Float r, const Float rinv) {
    const Float kp = ChangeOver::calcPotWTwo(_pi.changeover, _pj.changeover, r);
    const Float gmor = _G*_pj.mass*rinv;
    _fi.pot += - gmor*kp;
}
//! single i - group cm j (sum over members of j)
template <class Tpi, class Tgroup>
inline void potFarSCM(H4::ForceH4& _fi, const Float _G, const Tpi& _pi, const Tgroup& _gj, const Float r, const Float rinv) {
    Float mkp = 0.0;
    auto* ptcl_mem = _gj.particles.getDataAddress();
    for (int i=0; i<_gj.particles.getSize(); i++) {
        mkp   += ptcl_mem[i].mass * ChangeOver::calcPotWTwo(_pi.changeover, ptcl_mem[i].changeover, r);
    }
    _fi.pot += - _G*mkp*rinv;
}
//! group cm i - single j (also group cm i - resolved member j)
template <class Tgroup, class Tpcmi, class Tpj>
inline void potFarCMS(H4::ForceH4& _fi, const Float _G, const Tgroup& _gi, const Tpcmi& _pi, const Tpj& _pj, const Float r, const Float rinv) {
    Float kp = 0.0;
    auto* ptcl_mem = _gi.particles.getDataAddress();
    for (int i=0; i<_gi.particles.getSize(); i++) {
        kp   += ptcl_mem[i].mass * ChangeOver::calcPotWTwo(_pi.changeover, ptcl_mem[i].changeover, r);
    }
    kp   /= _pi.mass;
    const Float gmor = _G*_pj.mass*rinv;
    _fi.pot += - gmor*kp;
}
//! group cm i - group cm j
template <class Tgroup, class Tpcmi>
inline void potFarCMCM(H4::ForceH4& _fi, const Float _G, const Tgroup& _gi, const Tpcmi& _pi, const Tgroup& _gj, const Float r, const Float rinv) {
    Float mkp = 0.0;
    auto* ptcl_mem_i = _gi.particles.getDataAddress();
    auto* ptcl_mem_j = _gj.particles.getDataAddress();
    for (int i=0; i<_gi.particles.getSize(); i++) {
        Float mkpj = 0.0;
        for (int j=0; j<_gj.particles.getSize(); j++) {
            mkpj   += ptcl_mem_j[j].mass * ChangeOver::calcPotWTwo(ptcl_mem_i[i].changeover, ptcl_mem_j[j].changeover, r);
        }
        mkp   += ptcl_mem_i[i].mass * mkpj;
    }
    mkp   /= _pi.mass;
    _fi.pot += - _G*mkp*rinv;
}

#ifdef HERMITE_NB_COUNT
// pair types
enum { SS = 0, S_RES, S_CM, CM_S, CM_RES, CM_CM, R2ONLY, NTYPE };
static const char* const type_name[NTYPE] = {"single-single", "single-resolved member", "single-group cm",
                                             "group cm-single", "group cm-resolved member", "group cm-group cm",
                                             "r2 only (resolved i, neighbour search)"};
constexpr int NHIST = 34;  // number of j within r_out per i evaluation: 0..32, >=33
struct Count {
    uint64_t n[NTYPE][4];   // [type][r<r_in, r_in..r_out, r_out..r_search, >r_search]
    uint64_t hist[NHIST];   // j within r_out per i evaluation (force types only)
    uint64_t nj_tot, ni_tot;
    int cur;                // j within r_out for the current i
    bool open;
    const void* r2key;
};
inline thread_local Count g_count;

inline void flush(Count& c) {
    if (c.open) { c.hist[std::min(c.cur, NHIST - 1)]++; c.ni_tot++; }
    c.cur = 0;
    c.open = true;
}

//! one pair. _new_i: first pair of a new i evaluation (force accumulator still cleared)
inline void count(const int _type, const bool _new_i, const Float _r2, const Float _rin, const Float _rout, const Float _rsearch) {
    Count& c = g_count;
    int b = 3;
    if (_r2 < _rin * _rin) b = 0;
    else if (_r2 < _rout * _rout) b = 1;
    else if (_r2 < _rsearch * _rsearch) b = 2;
    c.n[_type][b]++;
    if (_type == R2ONLY) return;
    if (_new_i) flush(c);
    c.nj_tot++;
    if (b <= 1) c.cur++;
}

//! changeover with the largest r_out among a set: keep r_in of that one
struct RMax {
    Float rin = 0, rout = 0, rs = 0;
    void add(const ChangeOver& _co) { if (_co.getRout() > rout) { rout = _co.getRout(); rin = _co.getRin(); } }
    template <class Tp> RMax& P(const Tp& _p) { add(_p.changeover); rs = std::max(rs, Float(_p.r_search)); return *this; }
    template <class Tgroup> RMax& G(const Tgroup& _g) {
        auto* p = _g.particles.getDataAddress();
        for (int i = 0; i < _g.particles.getSize(); i++) P(p[i]);
        return *this;
    }
};

inline bool isNewP(const H4::ForceH4* _f) { return _f && _f->pot == 0.0 && _f->acc0[0] == 0.0 && _f->acc0[1] == 0.0; }

inline void count_print(FILE* fp, const char* tag) {
    Count& c = g_count;
    flush(c);
    c.open = false;
    for (int t = 0; t < NTYPE; t++)
        std::fprintf(fp, "HNB_COUNT %s type %d %llu %llu %llu %llu %s\n", tag, t, (unsigned long long)c.n[t][0],
                     (unsigned long long)c.n[t][1], (unsigned long long)c.n[t][2], (unsigned long long)c.n[t][3], type_name[t]);
    std::fprintf(fp, "HNB_HIST %s ni %llu nj %llu", tag, (unsigned long long)c.ni_tot, (unsigned long long)c.nj_tot);
    for (int k = 0; k < NHIST; k++) std::fprintf(fp, " %llu", (unsigned long long)c.hist[k]);
    std::fprintf(fp, "\n");
}
#endif
}  // namespace hnb

// HNB_COUNT(type, i force or nullptr, r^2, hnb::RMax().P(particle).G(group)...)
#ifdef HERMITE_NB_COUNT
#define HNB_COUNT(type, fi, r2, rm) do { const hnb::RMax hnb_rm_ = rm; \
        hnb::count(hnb::type, hnb::isNewP(fi), r2, hnb_rm_.rin, hnb_rm_.rout, hnb_rm_.rs); } while (0)
#else
#define HNB_COUNT(type, fi, r2, rm) do {} while (0)
#endif
