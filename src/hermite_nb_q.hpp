#pragma once
// Hermite neighbour force diagnosis (2026-12-05, test/stig/hermite_nb): j data as blocks of 4 (array of
// structures of arrays) for the SDAR copy .build/hnbd/sdar_Q (-DHERMITE_NB_Q, with -DHERMITE_NB_SOA).
// One base pointer for all j fields instead of 16 separate arrays (the C loop spills the array pointers to the
// stack). Same pair arithmetic as option C (pairSoA) and option B (listAVX2): results bitwise as C / B.
// -DHNB_Q_STATIC_SKIP (measurement only, not safe in general): copy the per-particle constant fields (id, mass,
// changeover) only when the particle at a list position changed.
// Combined version (2026-12-05, SDAR copy .build/hnbd/sdar_X, -DHERMITE_NB_Q alone): the SDAR copy always calls
// listQ; -DHERMITE_NB_SCALAR4 then uses the scalar original pair arithmetic with the kernel's summation order
// (listScalar4Q, accuracy reference). -DHNB_QB_SKIPSTAT (measurement only): count kernel blocks and how many skip
// the polynomial / jerk part (option A inside the kernel), printed at exit.
#include "hermite_nb_soa.hpp"

namespace hnb {

#ifdef HNB_QB_SKIPSTAT
struct QSkipStat {
    unsigned long long blk = 0, blk_poly = 0, lanes = 0, lanes_inner = 0;
    ~QSkipStat() {
        std::fprintf(stderr, "HNB_QSKIP blocks %llu blocks_poly %llu valid_lanes %llu inner_lanes %llu far_calls %llu far_true %llu\n",
                     blk, blk_poly, lanes, lanes_inner, far_stat.calls, far_stat.hit);
    }
};
inline QSkipStat qskip_stat;
#endif

struct alignas(32) QBlk {
    double x[4], y[4], z[4], vx[4], vy[4], vz[4], m[4];
    double rin[4], rout[4], norm[4], coff[4], potoff[4];
    double crit[4], pm[4];   // neighbour criterion r_neighbor_crit_sq, particle mass (as particles[j].mass)
    long long id[4];
    int j[4];                // particle index
    char flag[4];            // initial_step_flag of the neighbour
};

template <class Tp>
inline void qSet(QBlk& b, const int l, const Tp& p, const double crit, const bool flag, const double pm, const int j) {
    b.x[l] = p.pos[0]; b.y[l] = p.pos[1]; b.z[l] = p.pos[2];
    b.vx[l] = p.vel[0]; b.vy[l] = p.vel[1]; b.vz[l] = p.vel[2];
    b.m[l] = p.mass;
    b.crit[l] = crit; b.flag[l] = flag;
#ifdef HNB_Q_STATIC_SKIP
    if (b.j[l] == j && b.id[l] == p.id) return;
#endif
    b.pm[l] = pm;
    b.id[l] = p.id; b.j[l] = j;
    const ChangeOver& c = p.changeover;
    b.rin[l] = c.getRin(); b.rout[l] = c.getRout(); b.norm[l] = c.getNorm(); b.coff[l] = c.getCoff(); b.potoff[l] = c.getPotOff();
}

template <class Tpi>
inline void listAVX2Q(H4::ForceH4& _fi, const Tpi& _pi, const long long _pid, const QBlk* q, const int n,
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
        const QBlk& bk = q[k>>2];   // aligned block: same 4 lanes as the SoA loads of listAVX2
        xj = *(const v4d*)bk.x; yj = *(const v4d*)bk.y; zj = *(const v4d*)bk.z;
        vxj = *(const v4d*)bk.vx; vyj = *(const v4d*)bk.vy; vzj = *(const v4d*)bk.vz;
        mj = *(const v4d*)bk.m; rinj = *(const v4d*)bk.rin; routj = *(const v4d*)bk.rout;
        normj = *(const v4d*)bk.norm; coffj = *(const v4d*)bk.coff; potoffj = *(const v4d*)bk.potoff;
        idj = *(const v4l*)bk.id;
        if (nl == 4) live = lzero - 1;
        else for (int l = 0; l < 4; l++) live[l] = l < nl ? -1 : 0;   // tail lanes: old finite data, masked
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
#ifdef HNB_QB_SKIPSTAT
        qskip_stat.blk++;
        qskip_stat.blk_poly += _mm256_movemask_pd((__m256d)inner) != 0;
        qskip_stat.lanes += __builtin_popcount(_mm256_movemask_pd((__m256d)valid));
        qskip_stat.lanes_inner += __builtin_popcount(_mm256_movemask_pd((__m256d)inner));
#endif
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


//! accuracy reference for listAVX2Q: original scalar pair arithmetic (pairSoA, with option A if
//! HERMITE_NB_FAR_SKIP), lane sums by list position k&3, combined as (l0 + l1) + (l2 + l3) like the kernel
template <class Tpi>
inline void listScalar4Q(H4::ForceH4& _fi, const Tpi& _pi, const long long _pid, const QBlk* q, const int n,
                         Float* r2out, const Float eps_sq, const Float G) {
    H4::ForceH4 lane[4];
    for (int l = 0; l < 4; l++) lane[l].clear();
    for (int k = 0; k < n; k++) {
        const QBlk& b = q[k>>2];
        const int l = k&3;
        if (_pid == b.id[l] || b.m[l] == 0) continue;
        H4::ForceH4 t; t.clear();
        r2out[k] = pairSoA(t, _pi, b, l, eps_sq, G);
        H4::ForceH4& a = lane[l];
        for (int d = 0; d < 3; d++) { a.acc0[d] += t.acc0[d]; a.acc1[d] += t.acc1[d]; }
        a.pot += t.pot;
    }
    for (int d = 0; d < 3; d++) {
        _fi.acc0[d] += (lane[0].acc0[d] + lane[1].acc0[d]) + (lane[2].acc0[d] + lane[3].acc0[d]);
        _fi.acc1[d] += (lane[0].acc1[d] + lane[1].acc1[d]) + (lane[2].acc1[d] + lane[3].acc1[d]);
    }
    _fi.pot += (lane[0].pot + lane[1].pot) + (lane[2].pot + lane[3].pot);
}

template <class Tpi>
inline void listQ(H4::ForceH4& _fi, const Tpi& _pi, const long long _pid, const QBlk* q, const int n,
                  Float* r2out, const Float eps_sq, const Float G) {
    HBP_PAIRN(&_fi, n);
#ifdef HERMITE_NB_SCALAR4
    listScalar4Q(_fi, _pi, _pid, q, n, r2out, eps_sq, G);
#else
    listAVX2Q(_fi, _pi, _pid, q, n, r2out, eps_sq, G);
#endif
}

}  // namespace hnb
