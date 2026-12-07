#pragma once
// Hermite neighbour force tests (2026-12-04, test/stig/hermite_nb): structure-of-arrays j data and pair kernels
// for the patched SDAR copies (options C and B; the SDAR repository itself is not changed).
//
// -D HERMITE_NB_SOA   (option C) SDAR copy fills hnb::SoA in list order (index_dt_sorted_single_) in predictAll
//                     and calls calcAccJerkPairSingleSingleSoA per j: same arithmetic as
//                     calcAccJerkPairSingleSingle, so results are bitwise identical.
// -D HERMITE_NB_AVX2  (option B) SDAR copy hands the whole single j list to calcAccJerkSingleListSoA:
//                     AVX2, 4 j per iteration, masks instead of branches; the polynomial part is skipped when
//                     all 4 j are beyond r_out (option A logic). Partial sums per lane, combined as
//                     (l0 + l1) + (l2 + l3): summation order differs from the original.
//   -D HERMITE_NB_SCALAR4  same entry point, scalar pair arithmetic of the original, only the summation
//                     order of the AVX2 kernel (accuracy reference for B).
//   -D HERMITE_NB_EXPORT   append every 256th j list (i particle + SoA + list) to $HNB_EXPORT_FILE
//                     (input of the microbenchmark hnb_micro.cxx).
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <immintrin.h>
#include "Common/Float.h"
#include "changeover.hpp"
#include "Hermite/hermite_particle.h"
#include "hard_breakdown_profile.hpp"
#include "hermite_nb.hpp"

namespace hnb {

//! raw pointers of SoA, taken once per i particle (local copy: no reloads of the vector pointers after
//! stores to the force or the neighbour list)
struct SoAView {
    const double *x, *y, *z, *vx, *vy, *vz, *m, *rin, *rout, *norm, *coff, *potoff;
    const long long* id;
};

//! j particle data in list order (position k = k-th entry of the single list)
struct SoA {
    std::vector<double> x, y, z, vx, vy, vz, m;   // predicted position, velocity, mass
    std::vector<double> rin, rout, norm, coff, potoff;  // changeover
    std::vector<long long> id;
    void resize(const int n) {
        if ((int)x.size() >= n) return;
        for (auto* v : {&x, &y, &z, &vx, &vy, &vz, &m, &rin, &rout, &norm, &coff, &potoff}) v->resize(n);
        id.resize(n);
    }
    SoAView view() const {
        return SoAView{x.data(), y.data(), z.data(), vx.data(), vy.data(), vz.data(), m.data(), rin.data(), rout.data(),
                       norm.data(), coff.data(), potoff.data(), id.data()};
    }
    template <class Tp>
    void set(const int k, const Tp& p) {
        x[k] = p.pos[0]; y[k] = p.pos[1]; z[k] = p.pos[2];
        vx[k] = p.vel[0]; vy[k] = p.vel[1]; vz[k] = p.vel[2];
        m[k] = p.mass; id[k] = p.id;
        const ChangeOver& c = p.changeover;
        rin[k] = c.getRin(); rout[k] = c.getRout(); norm[k] = c.getNorm(); coff[k] = c.getCoff(); potoff[k] = c.getPotOff();
    }
};

// changeover functions written exactly as in changeover.hpp (no INTEGRATED_CUTOFF_FUNCTION)
inline Float potW(const Float rin, const Float norm, const Float coff, const Float potoff, const Float _dr) {
    Float x = (_dr - rin)*norm;
    Float k = 1.0;
    if(x >= 1.0 ) k = potoff*_dr;
    else if(x > 0.0) {
        Float x2 = x*x;
        Float x3 = x2*x;
        Float x5 = x2*x3;
        k -= coff*x5*(5.0*x3 - 20.0*x2 + 28.0*x - 14.0);
    }
    return k;
}
inline Float acc0W(const Float rin, const Float norm, const Float coff, const Float _dr) {
    Float x = (_dr - rin)*norm;
    x = (x < 1.0) ? x : 1.0;
    x = (x > 0.0) ? x : 0.0;
    Float x_1 = x - 1;
    Float x_2 = x_1*x_1;
    Float x_4 = x_2*x_2;
    Float x2 = x*x;
    Float x3 = x2*x;
    Float x4 = x2*x2;
    Float k = x_4*(1.0 + 4.0*x + 10.0*x2 + 20.0*x3 + 35.0*coff*x4);
    return k;
}
inline Float acc1W(const Float rin, const Float norm, const Float coff, const Float _dr, const Float _drdot) {
    Float x = (_dr - rin)*norm;
    Float xdot = norm*_drdot;
    Float kdot = 0.0;
    if(x > 0.0 && x < 1.0) {
        Float x3 = x*x*x;
        Float x_1 = x - 1;
        Float x_3 = x_1*x_1*x_1;
        kdot = coff*280.0*x3*(rin*norm + x)*x_3*xdot;
    }
    return kdot;
}

//! option C: one single-single pair from the SoA, arithmetic of HermiteInteraction::calcAccJerkPairSingleSingle
//! (Tv: SoAView with index j = list position, or hnb::QBlk with j = lane, hermite_nb_q.hpp)
template <class Tpi, class Tv>
inline Float pairSoA(H4::ForceH4& _fi, const Tpi& _pi, const Tv& s, const int j, const Float eps_sq, const Float G) {
    HBP_PAIR(&_fi);
    const Float dr[3] = {s.x[j]-_pi.pos[0],
                         s.y[j]-_pi.pos[1],
                         s.z[j]-_pi.pos[2]};
    Float dr2 = dr[0]*dr[0] + dr[1]*dr[1] + dr[2]*dr[2];
    Float dr2_eps = dr2 + eps_sq;
    const Float dv[3] = {s.vx[j] - _pi.vel[0],
                         s.vy[j] - _pi.vel[1],
                         s.vz[j] - _pi.vel[2]};
    const Float drdv = dr[0]*dv[0] + dr[1]*dv[1] + dr[2]*dv[2];
    const Float r = sqrt(dr2_eps);
    const Float rinv = 1.0/r;
    const Float drdot = drdv*rinv;
    const ChangeOver& ci = _pi.changeover;
    const bool sel_i = ci.getRout() > s.rout[j];   // calc*WTwo: larger r_out, ties -> j
    const Float rin = sel_i ? ci.getRin() : s.rin[j];
    const Float norm = sel_i ? ci.getNorm() : s.norm[j];
    const Float coff = sel_i ? ci.getCoff() : s.coff[j];
    const Float potoff = sel_i ? ci.getPotOff() : s.potoff[j];
#ifdef HERMITE_NB_FAR_SKIP
    if (far(dr2_eps, std::max(ci.getRout(), s.rout[j]))) {
        const Float kp = potW(rin, norm, coff, potoff, r);
        const Float gmor = G*s.m[j]*rinv;
        _fi.pot += - gmor*kp;
        return dr2;
    }
#endif
    const Float kp = potW(rin, norm, coff, potoff, r);
    const Float k = acc0W(rin, norm, coff, r);
    const Float kdot = acc1W(rin, norm, coff, r, drdot);

    const Float rinv2 = rinv*rinv;

    const Float gmor = G*s.m[j]*rinv;
    const Float gmor3 = gmor*rinv2;
    const Float gmor3k = gmor3*k;
    const Float gmor3kd = gmor3*kdot;
    const Float acc0[3] = {gmor3k*dr[0], gmor3k*dr[1], gmor3k*dr[2]};
    const Float acc1[3] = {gmor3k*dv[0] - 3.0*drdv*rinv2*acc0[0] + gmor3kd*dr[0],
                           gmor3k*dv[1] - 3.0*drdv*rinv2*acc0[1] + gmor3kd*dr[1],
                           gmor3k*dv[2] - 3.0*drdv*rinv2*acc0[2] + gmor3kd*dr[2]};
    _fi.acc0[0] += acc0[0];
    _fi.acc0[1] += acc0[1];
    _fi.acc0[2] += acc0[2];

    _fi.acc1[0] += acc1[0];
    _fi.acc1[1] += acc1[1];
    _fi.acc1[2] += acc1[2];

    _fi.pot += - gmor*kp;

    return dr2;
}

#ifdef HERMITE_NB_EXPORT
//! record: n, pid, i (pos, vel, rin, rout, norm, coff, potoff), then n entries of x..potoff, id (list order)
template <class Tpi>
inline void exportList(const Tpi& _pi, const long long _pid, const SoAView& s, const int n) {
    static thread_local uint64_t calls = 0;
    static thread_local FILE* fp = nullptr;
    if ((calls++ & 255) != 0) return;
    if (!fp) { const char* f = std::getenv("HNB_EXPORT_FILE"); if (!f) return; fp = std::fopen(f, "ab"); if (!fp) return; }
    const ChangeOver& c = _pi.changeover;
    const double hi[11] = {_pi.pos[0], _pi.pos[1], _pi.pos[2], _pi.vel[0], _pi.vel[1], _pi.vel[2],
                           c.getRin(), c.getRout(), c.getNorm(), c.getCoff(), c.getPotOff()};
    const int nn = n;
    std::fwrite(&nn, sizeof(int), 1, fp);
    std::fwrite(&_pid, sizeof(long long), 1, fp);
    std::fwrite(hi, sizeof(double), 11, fp);
    for (const double* v : {s.x, s.y, s.z, s.vx, s.vy, s.vz, s.m, s.rin, s.rout, s.norm, s.coff, s.potoff})
        std::fwrite(v, sizeof(double), n, fp);
    std::fwrite(s.id, sizeof(long long), n, fp);
}
#endif

//! B reference: original scalar pair arithmetic, summation order of the AVX2 kernel (4 lane sums by list
//! position, then (l0 + l1) + (l2 + l3) added to _fi)
template <class Tpi>
inline void listScalar4(H4::ForceH4& _fi, const Tpi& _pi, const long long _pid, const SoAView& s, const int n,
                        Float* r2out, const Float eps_sq, const Float G) {
    H4::ForceH4 lane[4];
    for (int l = 0; l < 4; l++) lane[l].clear();
    for (int k = 0; k < n; k++) {
        if (_pid == s.id[k] || s.m[k] == 0) continue;
        H4::ForceH4 t; t.clear();
        r2out[k] = pairSoA(t, _pi, s, k, eps_sq, G);
        H4::ForceH4& a = lane[k & 3];
        for (int d = 0; d < 3; d++) { a.acc0[d] += t.acc0[d]; a.acc1[d] += t.acc1[d]; }
        a.pot += t.pot;
    }
    for (int d = 0; d < 3; d++) {
        _fi.acc0[d] += (lane[0].acc0[d] + lane[1].acc0[d]) + (lane[2].acc0[d] + lane[3].acc0[d]);
        _fi.acc1[d] += (lane[0].acc1[d] + lane[1].acc1[d]) + (lane[2].acc1[d] + lane[3].acc1[d]);
    }
    _fi.pot += (lane[0].pot + lane[1].pot) + (lane[2].pot + lane[3].pot);
}

//! option B: AVX2 kernel over the whole single list (list order = SoA order). r2out[k] = r^2 (without eps)
//! for every k (also skipped ones). Written with GCC vector extensions using the same expressions as pairSoA,
//! so the compiler forms the same FMAs per pair as in the scalar code (checked with hnb_micro: equal to
//! listScalar4). Branches become selects; skipped lanes (id == pid, mass == 0, tail) use r = 1 and add 0.
typedef double v4d __attribute__((vector_size(32)));
typedef long long v4l __attribute__((vector_size(32)));
typedef double v4du __attribute__((vector_size(32), aligned(8)));
typedef long long v4lu __attribute__((vector_size(32), aligned(8)));
template <class Tpi>
inline void listAVX2(H4::ForceH4& _fi, const Tpi& _pi, const long long _pid, const SoAView& s, const int n,
                     Float* r2out, const Float eps_sq, const Float G) {
    const ChangeOver& c = _pi.changeover;
    const v4d pix = {_pi.pos[0], _pi.pos[0], _pi.pos[0], _pi.pos[0]}, piy = pix - pix + _pi.pos[1], piz = pix - pix + _pi.pos[2];
    const v4d zero = {0, 0, 0, 0}, onev = zero + 1.0;
    const v4d pivx = zero + _pi.vel[0], pivy = zero + _pi.vel[1], pivz = zero + _pi.vel[2];
    const v4d cirin = zero + c.getRin(), cirout = zero + c.getRout(), cinorm = zero + c.getNorm();
    const v4d cicoff = zero + c.getCoff(), cipotoff = zero + c.getPotOff();
    const v4l lzero = {0, 0, 0, 0};
    const v4l vpid = lzero + _pid;
    v4d ax = zero, ay = zero, az = zero, jx = zero, jy = zero, jz = zero, pot = zero;
    for (int k = 0; k < n; k += 4) {
        const int nl = std::min(4, n - k);
        v4d xj, yj, zj, vxj, vyj, vzj, mj, rinj, routj, normj, coffj, potoffj; v4l idj, live;
        if (nl == 4) {
            xj = *(const v4du*)&s.x[k]; yj = *(const v4du*)&s.y[k]; zj = *(const v4du*)&s.z[k];
            vxj = *(const v4du*)&s.vx[k]; vyj = *(const v4du*)&s.vy[k]; vzj = *(const v4du*)&s.vz[k];
            mj = *(const v4du*)&s.m[k]; rinj = *(const v4du*)&s.rin[k]; routj = *(const v4du*)&s.rout[k];
            normj = *(const v4du*)&s.norm[k]; coffj = *(const v4du*)&s.coff[k]; potoffj = *(const v4du*)&s.potoff[k];
            idj = *(const v4lu*)&s.id[k];
            live = lzero - 1;
        } else {  // tail: lanes >= nl repeat entry k (finite values) and are masked out
            const double* src[12] = {s.x, s.y, s.z, s.vx, s.vy, s.vz, s.m, s.rin, s.rout, s.norm, s.coff, s.potoff};
            v4d* dst[12] = {&xj, &yj, &zj, &vxj, &vyj, &vzj, &mj, &rinj, &routj, &normj, &coffj, &potoffj};
            for (int a = 0; a < 12; a++) for (int l = 0; l < 4; l++) (*dst[a])[l] = src[a][k + (l < nl ? l : 0)];
            for (int l = 0; l < 4; l++) { idj[l] = s.id[k + (l < nl ? l : 0)]; live[l] = l < nl ? -1 : 0; }
        }
        const v4l valid = live & ~((idj == vpid) | (mj == 0.0));
        const v4d dr[3] = {xj - pix,
                           yj - piy,
                           zj - piz};
        v4d dr2 = dr[0]*dr[0] + dr[1]*dr[1] + dr[2]*dr[2];
        if (nl == 4) *(v4du*)&r2out[k] = dr2;
        else for (int l = 0; l < nl; l++) r2out[k + l] = dr2[l];
        v4d dr2_eps = dr2 + eps_sq;
        dr2_eps = valid ? dr2_eps : onev;
        const v4d dv[3] = {vxj - pivx,
                           vyj - pivy,
                           vzj - pivz};
        const v4d drdv = dr[0]*dv[0] + dr[1]*dv[1] + dr[2]*dv[2];
        const v4d r = (v4d)_mm256_sqrt_pd((__m256d)dr2_eps);
        const v4d rinv = 1.0/r;
        // changeover selection as calc*WTwo: i if r_out_i > r_out_j, else j
        const v4l seli = cirout > routj;
        const v4d rin = seli ? cirin : rinj, norm = seli ? cinorm : normj;
        const v4d coff = seli ? cicoff : coffj, potoff = seli ? cipotoff : potoffj;
        // potential factor (calcPotW)
        const v4d x = (r - rin)*norm;
        const v4l inner = (x < 1.0) & valid;
        v4d kp = potoff*r;
        const v4d gmor = G*mj*rinv;
        if (_mm256_movemask_pd((__m256d)inner)) {
            const v4d drdot = drdv*rinv;
            {
                v4d x2 = x*x;
                v4d x3 = x2*x;
                v4d x5 = x2*x3;
                v4d kin = 1.0 - coff*x5*(5.0*x3 - 20.0*x2 + 28.0*x - 14.0);
                kin = (x > 0.0) ? kin : onev;
                kp = (x >= 1.0) ? kp : kin;
            }
            // calcAcc0W
            v4d k;
            {
                v4d xc = (x < 1.0) ? x : onev;
                xc = (xc > 0.0) ? xc : zero;
                v4d x_1 = xc - 1;
                v4d x_2 = x_1*x_1;
                v4d x_4 = x_2*x_2;
                v4d x2 = xc*xc;
                v4d x3 = x2*xc;
                v4d x4 = x2*x2;
                k = x_4*(1.0 + 4.0*xc + 10.0*x2 + 20.0*x3 + 35.0*coff*x4);
            }
            // calcAcc1W
            v4d kdot;
            {
                v4d xdot = norm*drdot;
                v4d x3 = x*x*x;
                v4d x_1 = x - 1;
                v4d x_3 = x_1*x_1*x_1;
                kdot = coff*280.0*x3*(rin*norm + x)*x_3*xdot;
                kdot = ((x > 0.0) & (x < 1.0)) ? kdot : zero;
            }
            const v4d rinv2 = rinv*rinv;
            const v4d gmor3 = gmor*rinv2;
            const v4d gmor3k = gmor3*k;
            const v4d gmor3kd = gmor3*kdot;
            const v4d acc0[3] = {gmor3k*dr[0], gmor3k*dr[1], gmor3k*dr[2]};
            const v4d acc1[3] = {gmor3k*dv[0] - 3.0*drdv*rinv2*acc0[0] + gmor3kd*dr[0],
                                 gmor3k*dv[1] - 3.0*drdv*rinv2*acc0[1] + gmor3kd*dr[1],
                                 gmor3k*dv[2] - 3.0*drdv*rinv2*acc0[2] + gmor3kd*dr[2]};
            ax += valid ? acc0[0] : zero; ay += valid ? acc0[1] : zero; az += valid ? acc0[2] : zero;
            jx += valid ? acc1[0] : zero; jy += valid ? acc1[1] : zero; jz += valid ? acc1[2] : zero;
        }
        const v4d dpot = - gmor*kp;
        pot += valid ? dpot : zero;
    }
    const v4d* acc[3] = {&ax, &ay, &az};
    const v4d* jrk[3] = {&jx, &jy, &jz};
    for (int d = 0; d < 3; d++) {
        _fi.acc0[d] += ((*acc[d])[0] + (*acc[d])[1]) + ((*acc[d])[2] + (*acc[d])[3]);
        _fi.acc1[d] += ((*jrk[d])[0] + (*jrk[d])[1]) + ((*jrk[d])[2] + (*jrk[d])[3]);
    }
    _fi.pot += (pot[0] + pot[1]) + (pot[2] + pot[3]);
}

//! option B entry point (called by the SDAR copy)
template <class Tpi>
inline void listSoA(H4::ForceH4& _fi, const Tpi& _pi, const long long _pid, const SoAView& s, const int n,
                    Float* r2out, const Float eps_sq, const Float G) {
    HBP_PAIRN(&_fi, n);
#ifdef HERMITE_NB_EXPORT
    exportList(_pi, _pid, s, n);
#endif
#ifdef HERMITE_NB_SCALAR4
    listScalar4(_fi, _pi, _pid, s, n, r2out, eps_sq, G);
#else
    listAVX2(_fi, _pi, _pid, s, n, r2out, eps_sq, G);
#endif
}

}  // namespace hnb
