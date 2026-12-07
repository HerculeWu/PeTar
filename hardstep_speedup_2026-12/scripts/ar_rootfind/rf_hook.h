// Root-finding replay test (2026-12-04): variant switch and per-call counters for the diagnostic copy of
// SDAR's AR/symplectic_integrator.h in this folder. Measurement only; SDAR itself is not changed.
//   variant 0: original SDAR end-time logic
//   variant 1: two defect fixes (interval ratio in the i==0 branch; after an accepted short step in the
//              synchronisation phase scale ds by dt_end/dt)
//   variant 2: aiming: first guess ds0 = (t_end - t) * gt_drift_inv, secant on f(ds) = t(ds) - t_end with a
//              bracket from the same step start, bisection if the secant leaves the bracket
//   variant 3: as 2, but a cubic fit t(s) through the trial's sub-step times (s = cumsum c_k ds), inverted
//   variant 4 (fix test, 2026-12-04): V2-n, the approach interval R is crossed in n pieces: n-1 planned pieces of
//              ds = R * gt_drift_inv / n, then the V2 aim; a pass ends the planned pieces (V2 logic from there)
//   variant 5 (fix test): V2-adaptive, as 4 with n = smallest integer with C kappa^7 / n^6 < eps (n <= nmax),
//              kappa = R * max over pairs of max(|v|/|r|, sqrt(G m/r^3)) at the start of the approach
//   variant 6 (reversibility test, 2026-12-04, third round): replay a given list of ds values (stig_rf::replay()),
//              no step control and no end-time check; the call ends after the last ds
//   variant 7 (third round): V2s-n, as 4 but the first guess and the planned pieces use a time-symmetric g:
//              g_sym = gt_drift_inv + (gk(x_pred) - gk(x))/2, x_pred = x + v dt + a dt^2/2 at the target time
//   variant 8 (third round): V2e-n, the whole call is crossed in m pieces of equal physical time,
//              m = max(nmin, ceil(dt_call * g / ds_regular)); piece j aims at (t_end - t)/(m - j) with g_sym,
//              the last piece is aimed as in V2; if a piece would exceed the regular ds, m is increased
// configure("4:n") or configure("5:eps:C[:nmax]") sets the variant and its parameters (plain "0".."3" as before);
// "6", "7:n", "8:nmin" for the third round
#pragma once
#include <cstdint>
#include <vector>

namespace stig_rf {

struct Stat {
    long trials = 0;        // integration steps (each = one full symplectic step = cd_pair_size force evaluations)
    long regular = 0;       // accepted, before the end-time phase
    long short_acc = 0;     // accepted, short of t_end, inside the end-time phase
    long over_rej = 0;      // rejected: passed t_end + time_error
    long energy_rej = 0;    // rejected by the energy-error control or the negative-step check
    long final_ = 0;        // the step that ends within time_error (1 per call)
    long bisect = 0;        // bisection fallbacks (variants 2, 3)
    long fit_fb = 0;        // cubic fit not usable, secant/bisection used instead (variant 3)
    long guard = 0;         // non-positive dt in the aiming phase (variants 2, 3)
    long approach_steps = 0;// trials taken in the aiming phase (variants 2, 3)
    int n_particle = 0;
    double time_miss = 0;   // t - t_end at the end of the call
    int npieces = 0;        // planned pieces n (variants 4, 5; 0 = no approach phase)
    long pieces_acc = 0;    // planned pieces accepted
    long piece_over = 0;    // planned pieces that passed t_end (fallback to V2)
    int n_capped = 0;       // variant 5: n hit nmax
    double kappa_appr = 0;  // variant 5: kappa at the start of the approach
    // third round (filled for every variant; the step-size columns only when stats_on())
    int n_acc = 0;          // accepted steps
    double ds_reg = 0;      // regular ds at the call start (info.ds)
    double g0 = 0;          // gt_drift_inv at the call start
    double dt_last = 0, ds_last = 0;   // physical / regularised length of the last accepted step
    double dt_max = 0;      // longest accepted step (physical)
    double wdt_max = 0;     // max over accepted steps of dt x omega(step start), omega = max over pairs of max(|v|/|r|, sqrt(G m/r^3))
    double wdt_last = 0;    // the same for the last accepted step
    double dH_max = 0;      // max over accepted steps of |H - H_backup| (the step error AR computes for its ds control)
    double dH_last = 0;     // the same for the last accepted step
};

inline int& variant() { static int v = 0; return v; }
inline int& npieces() { static int n = 1; return n; }
inline double& adapt_C() { static double c = 0; return c; }
inline double& adapt_eps() { static double e = 1e-15; return e; }
inline int& adapt_nmax() { static int n = 16; return n; }
inline Stat& last() { static thread_local Stat s; return s; }
inline bool& stats_on() { static bool on = false; return on; }
// accepted-step record (ds, dt pairs, appended per accepted step while rec_on()) and the replay list of variant 6
inline bool& rec_on() { static bool on = false; return on; }
inline std::vector<double>& rec() { static thread_local std::vector<double> v; return v; }
inline std::vector<double>& replay() { static thread_local std::vector<double> v; return v; }

}  // namespace stig_rf

#include <vector>
namespace stig_rf {
// optional per-call log (used by the cluster replay): every finished integrateToTime appends its Stat
inline bool& log_on() { static bool on = false; return on; }
inline std::vector<Stat>& log() { static thread_local std::vector<Stat> v; return v; }
inline void finish(const Stat& s) { if (log_on()) log().push_back(s); }
}  // namespace stig_rf

#include <cstdlib>
#include <cstring>
#include <string>
namespace stig_rf {
// "v" or "4:n" or "5:eps:C[:nmax]"
inline int configure(const char* spec) {
    std::string a(spec);
    std::vector<std::string> p; size_t b = 0;
    for (;;) { size_t e = a.find(':', b); p.push_back(a.substr(b, e == std::string::npos ? std::string::npos : e - b)); if (e == std::string::npos) break; b = e + 1; }
    variant() = std::atoi(p[0].c_str());
    if (variant() == 4 || variant() == 7 || variant() == 8) npieces() = p.size() > 1 ? std::atoi(p[1].c_str()) : (variant() == 4 ? 2 : 1);
    if (variant() == 5) {
        if (p.size() < 3) return -1;
        adapt_eps() = std::atof(p[1].c_str()); adapt_C() = std::atof(p[2].c_str());
        if (p.size() > 3) adapt_nmax() = std::atoi(p[3].c_str());
    }
    return variant();
}
}  // namespace stig_rf
