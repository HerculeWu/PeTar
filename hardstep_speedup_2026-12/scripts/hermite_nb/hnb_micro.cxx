// Hermite neighbour force tests (2026-12-04): microbenchmark of the single j-list kernels on exported lists
// (hnb_replay built with -DHERMITE_NB_EXPORT, every 256th list of the replay).
// usage: hnb_micro <export file> <repeats per list>
// Prints: records, pairs; max relative difference AVX2 vs scalar4 (same summation order) and scalar4 vs
// sequential scalar; cycles per pair (rdtsc) for: sequential scalar (option C pair function, with
// -DHERMITE_NB_FAR_SKIP also option A), scalar4 (same arithmetic, 4 lane sums), AVX2 kernel (option B).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <x86intrin.h>
#include <particle_simulator.hpp>
#include "hermite_nb_soa.hpp"

struct IP { double pos[3], vel[3]; ChangeOver changeover; };
struct Rec { int n; long long pid; IP pi; hnb::SoA s; hnb::SoAView v; };

static double rel(const double a, const double b, const double scale) { return std::fabs(a - b) / std::max(scale, 1e-300); }

int main(int argc, char** argv) {
    if (argc < 3) { std::fprintf(stderr, "usage: hnb_micro <export file> <repeats>\n"); return 2; }
    const int R = std::atoi(argv[2]);
    FILE* fp = std::fopen(argv[1], "rb");
    if (!fp) { std::fprintf(stderr, "cannot open %s\n", argv[1]); return 2; }
    std::vector<Rec> recs;
    long long npair = 0;
    while (true) {
        Rec r; double hi[11];
        if (std::fread(&r.n, sizeof(int), 1, fp) != 1) break;
        if (std::fread(&r.pid, sizeof(long long), 1, fp) != 1 || std::fread(hi, sizeof(double), 11, fp) != 11) return 3;
        for (int d = 0; d < 3; d++) { r.pi.pos[d] = hi[d]; r.pi.vel[d] = hi[3 + d]; }
        r.pi.changeover.setR(hi[6], hi[7]);
        if (r.pi.changeover.getNorm() != hi[8] || r.pi.changeover.getCoff() != hi[9] || r.pi.changeover.getPotOff() != hi[10]) {
            std::fprintf(stderr, "changeover of i not reproduced\n"); return 3;
        }
        r.s.resize(r.n);
        for (auto* v : {&r.s.x, &r.s.y, &r.s.z, &r.s.vx, &r.s.vy, &r.s.vz, &r.s.m, &r.s.rin, &r.s.rout, &r.s.norm, &r.s.coff, &r.s.potoff})
            if ((int)std::fread(v->data(), sizeof(double), r.n, fp) != r.n) return 3;
        if ((int)std::fread(r.s.id.data(), sizeof(long long), r.n, fp) != r.n) return 3;
        npair += r.n;
        recs.push_back(std::move(r));
        recs.back().v = recs.back().s.view();
    }
    std::fclose(fp);
    const double eps_sq = 0.0, G = 1.0;
    int nmax = 0;
    for (auto& r : recs) nmax = std::max(nmax, r.n);
    std::vector<double> r2a(nmax + 4), r2b(nmax + 4);

    // accuracy: AVX2 vs scalar4 (same order), scalar4 vs sequential
    double d_avx_s4[3] = {0, 0, 0}, d_s4_seq[3] = {0, 0, 0};
    long long r2_mismatch = 0;
    for (auto& r : recs) {
        H4::ForceH4 fa, fb, fc; fa.clear(); fb.clear(); fc.clear();
        hnb::listAVX2(fa, r.pi, r.pid, r.v, r.n, r2a.data(), eps_sq, G);
        hnb::listScalar4(fb, r.pi, r.pid, r.v, r.n, r2b.data(), eps_sq, G);
        for (int k = 0; k < r.n; k++) {
            if (r.pid == r.s.id[k] || r.s.m[k] == 0) continue;
            if (r2a[k] != r2b[k]) r2_mismatch++;
            hnb::pairSoA(fc, r.pi, r.v, k, eps_sq, G);
        }
        const double sa = std::sqrt(fb.acc0[0]*fb.acc0[0] + fb.acc0[1]*fb.acc0[1] + fb.acc0[2]*fb.acc0[2]);
        const double sj = std::sqrt(fb.acc1[0]*fb.acc1[0] + fb.acc1[1]*fb.acc1[1] + fb.acc1[2]*fb.acc1[2]);
        for (int d = 0; d < 3; d++) {
            d_avx_s4[0] = std::max(d_avx_s4[0], rel(fa.acc0[d], fb.acc0[d], sa));
            d_avx_s4[1] = std::max(d_avx_s4[1], rel(fa.acc1[d], fb.acc1[d], sj));
            d_s4_seq[0] = std::max(d_s4_seq[0], rel(fb.acc0[d], fc.acc0[d], sa));
            d_s4_seq[1] = std::max(d_s4_seq[1], rel(fb.acc1[d], fc.acc1[d], sj));
        }
        d_avx_s4[2] = std::max(d_avx_s4[2], rel(fa.pot, fb.pot, std::fabs(fb.pot)));
        d_s4_seq[2] = std::max(d_s4_seq[2], rel(fb.pot, fc.pot, std::fabs(fb.pot)));
    }
    std::printf("records %zu pairs %lld mean_n %.1f r2_mismatch %lld\n", recs.size(), npair, (double)npair / recs.size(), r2_mismatch);
    std::printf("maxrel avx2_vs_scalar4 acc0 %.3e acc1 %.3e pot %.3e | scalar4_vs_seq acc0 %.3e acc1 %.3e pot %.3e\n",
                d_avx_s4[0], d_avx_s4[1], d_avx_s4[2], d_s4_seq[0], d_s4_seq[1], d_s4_seq[2]);

    // timing (one warm-up pass each, then R repeats), cycles per pair
    double sink = 0;
    auto timeit = [&](int mode) {
        unsigned long long best = ~0ull;
        for (int pass = 0; pass < 3; pass++) {
            const unsigned long long t0 = __rdtsc();
            for (auto& r : recs)   // each list repeated R times in a row: data in L1 as in the replay
                for (int rep = 0; rep < R; rep++) {
                    H4::ForceH4 f; f.clear();
                    if (mode == 0) {
                        for (int k = 0; k < r.n; k++) {
                            if (r.pid == r.s.id[k] || r.s.m[k] == 0) continue;
                            r2a[k] = hnb::pairSoA(f, r.pi, r.v, k, eps_sq, G);
                        }
                    } else if (mode == 1) hnb::listScalar4(f, r.pi, r.pid, r.v, r.n, r2a.data(), eps_sq, G);
                    else hnb::listAVX2(f, r.pi, r.pid, r.v, r.n, r2a.data(), eps_sq, G);
                    sink += f.pot + r2a[0];
                }
            best = std::min(best, __rdtsc() - t0);
        }
        return (double)best / ((double)npair * R);
    };
    const double c0 = timeit(0), c1 = timeit(1), c2 = timeit(2);
#ifdef HERMITE_NB_FAR_SKIP
    const char* tag = "scalar_seq_A";
#else
    const char* tag = "scalar_seq";
#endif
    std::printf("tsc_cycles_per_pair %s %.2f scalar4 %.2f avx2 %.2f (sink %g)\n", tag, c0, c1, c2, sink);
    return 0;
}
