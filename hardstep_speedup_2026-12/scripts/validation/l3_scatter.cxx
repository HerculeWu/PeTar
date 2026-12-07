// Validation level 3 (2026-12-06): binary-single scattering with SDAR's AR integrator (ORIGINAL vs ALL, plus the
// null group A'). Reuses the driver of level 2 (l2_ar.cxx: manager setup, Runner with random call lengths and group
// re-creation); its main is renamed.
// usage: l3_scatter <set> <first> <count> <pert> <out>
//   set   em05 | em2 | im05 | im2: equal masses (1, 1, 1) or IMBH binary (1, 1e-4) with a single of 1e-4;
//         v_inf = 0.5 or 2 v_crit
//   first, count: scattering indices; index i uses seed i for the initial conditions and the call lengths
//   pert  relative change of the impact parameter (0 for A and B; 1e-13 for the null group A')
// Initial conditions (G = 1): binary a = 1, thermal e (e = sqrt(U)), uniform mean anomaly, isotropic orientation;
// impact parameter b = 5 a sqrt(U); the single starts at R0 = max(10 a, a (2e5 m3 / m12)^(1/3)) on the incoming
// leg of the hyperbola with v_inf and b (tidal perturbation of the binary <= 1e-5 at R0).
// Integration: one AR group (slow-down: k_ref 1e-4, timescale_max 10 P), integrateToTime calls of random length,
// log-uniform in [1e-3, 0.3] P (P = initial binary period), as PeTar's tree steps call its groups.
// After every call: end when (1) the closest bound pair has an osculating periapsis < 1e-3 a (merger proxy; no
// radii), or (2) the third body is unbound from the pair and receding at distance > R0 (flyby: pair = original
// pair, else exchange), or (3) no pair is bound and all separations > R0 (ionisation), or (4) t > 3000 P (unresolved).
// Output line per scattering:
//   i outcome t_end a_fin e_fin Eb_fin v_esc t_res dE/E0 d|L|/|L0| steps b e0 m_escaper
// t_res = time from the first call end with the single within 3 a of the binary c.m. to the last call end with any
// body within 3 a of the c.m. of the other two (resonance lifetime); v_esc = asymptotic speed of the escaper relative
// to the pair; Eb_fin = G m_i m_j / (2 a_fin) of the final pair (0 for ionisation).
#define main l2_main
#include "l2_ar.cxx"
#undef main

struct Pair { int i, j, k; double a, e, q; bool bound; };
static Pair closestBound(const std::vector<Particle>& p) {
    Pair best{-1, -1, -1, 0, 0, 0, false};
    double rbest = 1e300;
    for (int i = 0; i < 3; i++) for (int j = i + 1; j < 3; j++) {
        double r[3], v[3];
        for (int d = 0; d < 3; d++) { r[d] = p[j].pos[d] - p[i].pos[d]; v[d] = p[j].vel[d] - p[i].vel[d]; }
        const double rr = std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
        const double v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2], mu = p[i].mass + p[j].mass;
        const double en = 0.5 * v2 - mu / rr;
        if (en < 0 && rr < rbest) {
            rbest = rr;
            const El el = elements(r, v, mu);
            best = {i, j, 3 - i - j, el.a, el.e, el.a * (1 - el.e), true};
        }
    }
    return best;
}
// third body k relative to the c.m. of (i, j): distance, radial velocity, specific energy
static void third(const std::vector<Particle>& p, int i, int j, int k, double& r, double& vr, double& en) {
    const double mij = p[i].mass + p[j].mass;
    double x[3], v[3];
    for (int d = 0; d < 3; d++) {
        x[d] = p[k].pos[d] - (p[i].mass * p[i].pos[d] + p[j].mass * p[j].pos[d]) / mij;
        v[d] = p[k].vel[d] - (p[i].mass * p[i].vel[d] + p[j].mass * p[j].vel[d]) / mij;
    }
    r = std::sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
    vr = (x[0] * v[0] + x[1] * v[1] + x[2] * v[2]) / r;
    en = 0.5 * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]) - (mij + p[k].mass) / r;
}

int main(int argc, char** argv) {
    if (argc < 6) { std::fprintf(stderr, "usage: l3_scatter <set> <first> <count> <pert> <out>\n"); return 2; }
    const std::string set(argv[1]);
    const long first = std::atol(argv[2]), count = std::atol(argv[3]);
    const double pert = std::atof(argv[4]);
    double m1 = 1, m2 = 1, m3 = 1, f = 0.5;
    if (set == "em05") {} else if (set == "em2") f = 2;
    else if (set == "im05") { m2 = m3 = 1e-4; } else if (set == "im2") { m2 = m3 = 1e-4; f = 2; }
    else { std::fprintf(stderr, "unknown set %s\n", set.c_str()); return 2; }
    const double m12 = m1 + m2, M = m12 + m3, a0 = 1.0, P = 2 * M_PI * std::sqrt(a0 * a0 * a0 / m12);
    const double vc = std::sqrt(m1 * m2 * M / (m3 * m12 * a0)), vinf = f * vc;
    const double R0 = std::max(10 * a0, a0 * std::cbrt(2e5 * m3 / m12));
    FILE* fo = std::fopen(argv[5], "w");
    std::fprintf(fo, "# l3_scatter %s first %ld count %ld pert %.3g v_inf %.6g v_crit %.6g R0 %.6g P %.6g\n"
                     "# i outcome t_end a_fin e_fin Eb_fin v_esc t_res dE/E0 d|L|/|L0| steps b e0 m_escaper\n",
                 set.c_str(), first, count, pert, vinf, vc, R0, P);
    for (long i = first; i < first + count; i++) {
        std::mt19937_64 rng(1000003ULL * (unsigned long long)i + 17);
        std::uniform_real_distribution<double> U(0, 1);
        // binary
        const double e0 = std::sqrt(U(rng)), M0 = 2 * M_PI * U(rng);
        double E = M0;
        for (int k = 0; k < 200; k++) E = E - (E - e0 * std::sin(E) - M0) / (1 - e0 * std::cos(E));
        const double n0 = std::sqrt(m12 / (a0 * a0 * a0)), Ed = n0 / (1 - e0 * std::cos(E));
        const double rp[3] = {a0 * (std::cos(E) - e0), a0 * std::sqrt(1 - e0 * e0) * std::sin(E), 0};
        const double vp[3] = {-a0 * std::sin(E) * Ed, a0 * std::sqrt(1 - e0 * e0) * std::cos(E) * Ed, 0};
        const double al = 2 * M_PI * U(rng), be = std::acos(2 * U(rng) - 1), ga = 2 * M_PI * U(rng);
        auto rot = [&](const double* x, double* y) {
            double t1[3] = {std::cos(ga) * x[0] - std::sin(ga) * x[1], std::sin(ga) * x[0] + std::cos(ga) * x[1], x[2]};
            double t2[3] = {t1[0], std::cos(be) * t1[1] - std::sin(be) * t1[2], std::sin(be) * t1[1] + std::cos(be) * t1[2]};
            y[0] = std::cos(al) * t2[0] - std::sin(al) * t2[1]; y[1] = std::sin(al) * t2[0] + std::cos(al) * t2[1]; y[2] = t2[2];
        };
        double rb[3], vb[3];
        rot(rp, rb); rot(vp, vb);
        // single on the incoming hyperbola: at (-R0, 0, 0), angular momentum b v_inf along z
        const double b = 5 * a0 * std::sqrt(U(rng)) * (1 + pert);
        const double L = b * vinf, v2 = vinf * vinf + 2 * M / R0, vt = L / R0, vr = std::sqrt(std::max(0.0, v2 - vt * vt));
        const double r3[3] = {-R0, 0, 0}, v3[3] = {vr, vt, 0};
        std::vector<Particle> p(3);
        const double mm[3] = {m1, m2, m3};
        for (int k = 0; k < 3; k++) { p[k].mass = mm[k]; p[k].radius = 0; p[k].dm = 0; p[k].time_check = NUMERIC_FLOAT_MAX; }
        // binary c.m. at origin before the c.m. shift; relative position r = x2 - x1
        for (int d = 0; d < 3; d++) {
            p[0].pos[d] = -m2 / m12 * rb[d]; p[0].vel[d] = -m2 / m12 * vb[d];
            p[1].pos[d] = m1 / m12 * rb[d]; p[1].vel[d] = m1 / m12 * vb[d];
            p[2].pos[d] = r3[d]; p[2].vel[d] = v3[d];
        }
        double cm[6] = {0, 0, 0, 0, 0, 0};
        for (auto& q : p) for (int d = 0; d < 3; d++) { cm[d] += q.mass * q.pos[d] / M; cm[3 + d] += q.mass * q.vel[d] / M; }
        for (auto& q : p) for (int d = 0; d < 3; d++) { q.pos[d] -= cm[d]; q.vel[d] -= cm[3 + d]; }

        TimeTransformedSymplecticManager<Interaction> m;
        setManager(m, 1e-4, 10 * P, 1e-10);
        double L0v[3]; const double E0 = energy(p, L0v);
        const double L0 = std::sqrt(L0v[0] * L0v[0] + L0v[1] * L0v[1] + L0v[2] * L0v[2]);
        std::string outcome = "unresolved";
        Pair fin{-1, -1, -1, 0, 0, 0, false};
        double vesc = 0, t_first = -1, t_last = -1, mesc = 0;
        unsigned long long steps = 0;
        double t_end = 0;
        std::vector<Particle> q;
        {
            Runner R(m, p);
            const double lmin = std::log(1e-3 * P), lmax = std::log(0.3 * P);
            long double t = 0;
            while (true) {
                t += std::exp(lmin + (lmax - lmin) * U(rng));
                R.to(t);
                q = R.state();
                // resonance window
                double r, vrr, en;
                third(q, 0, 1, 2, r, vrr, en);
                if (r < 3 * a0 && t_first < 0) t_first = (double)t;
                for (int k = 0; k < 3; k++) {
                    const int i1 = (k + 1) % 3, i2 = (k + 2) % 3;
                    third(q, std::min(i1, i2), std::max(i1, i2), k, r, vrr, en);
                    if (r < 3 * a0 && t_first >= 0) t_last = (double)t;
                }
                const Pair pb = closestBound(q);
                if (pb.bound && pb.q < 1e-3 * a0) { outcome = "merger"; fin = pb; break; }
                if (pb.bound) {
                    third(q, pb.i, pb.j, pb.k, r, vrr, en);
                    if (en > 0 && vrr > 0 && r > R0) {
                        outcome = (pb.i == 0 && pb.j == 1) ? "flyby" : "exchange"; fin = pb;
                        vesc = std::sqrt(2 * en); mesc = q[pb.k].mass;
                        break;
                    }
                } else {
                    bool far = true;
                    for (int a = 0; a < 3; a++) for (int c = a + 1; c < 3; c++) {
                        double dx = 0; for (int d = 0; d < 3; d++) dx += (q[c].pos[d] - q[a].pos[d]) * (q[c].pos[d] - q[a].pos[d]);
                        if (std::sqrt(dx) < R0) far = false;
                    }
                    if (far) { outcome = "ionisation"; break; }
                }
                if (t > 3000 * P) break;
            }
            t_end = (double)R.time();
            R.drop();
            steps = R.steps;
        }
        double Lv[3]; const double E1 = energy(q, Lv);
        const double L1 = std::sqrt(Lv[0] * Lv[0] + Lv[1] * Lv[1] + Lv[2] * Lv[2]);
        const double Eb = fin.bound ? q[fin.i].mass * q[fin.j].mass / (2 * fin.a) : 0.0;
        const double tres = (t_first >= 0 && t_last >= t_first) ? t_last - t_first : 0.0;
        std::fprintf(fo, "%ld %s %.10e %.10e %.10e %.10e %.10e %.10e %.6e %.6e %llu %.10e %.10e %.3e\n", i, outcome.c_str(),
                     t_end, fin.a, fin.e, Eb, vesc, tres, (E1 - E0) / std::fabs(E0), (L1 - L0) / L0, steps, b, e0, mesc);
    }
    std::fclose(fo);
    return 0;
}
