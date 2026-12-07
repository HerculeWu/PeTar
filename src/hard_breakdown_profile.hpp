#pragma once
// Hard-step time breakdown (2026-12-04). Active only with -D HARD_BREAKDOWN_PROFILE; otherwise every
// hook macro expands to nothing. Results: test/stig/hard_breakdown/RESULTS_hard_breakdown_2026-12-04.md
//
// Exclusive-time accounting with per-thread rdtsc accumulators. Each scope pushes a category; the time
// between two hook events goes to the category on top of the stack, so nested scopes are not counted
// twice and the categories sum to the time between begin() and end().
//
// Hooks:
//   HBP_SCOPE(cat)   RAII scope (hard.hpp: Hermite step, AR, group changes, energy check;
//                    ar_interaction.hpp: AR internal force, AR perturber force, slow-down perturbation)
//   HBP_PAIR(key)    every Hermite pair-force call (hermite_interaction.hpp); key = address of the
//                    i-particle force (or the i particle for calcR2Pair)
//
// Hermite neighbour force: the pair loops live in SDAR (calcAccJerkNBList), with no PeTar call at their
// end. A force phase opens at the first pair call after any other hook, and rdtsc is read only when the
// i particle changes (key changes), not per pair; the per-pair fast path is one compare and one
// increment. When the next hook event closes the phase, the force
// time = (start of the last i particle - phase start) + (pairs of the last i) x (mean cycles per pair
// of completed i particles on this thread), capped at the elapsed time. The rest of the interval (the
// Hermite corrector after the force loop) stays with the enclosing scope. The estimated part is
// reported (tail). -D HARD_BREAKDOWN_EXACT_PAIR also reads rdtsc at every pair and reports the exact
// tail next to the estimate (validation only: the extra rdtsc inflates the force time).
//
// AR internal force: called tens of millions of times at ~10 cycles each, so only every 16th call
// per function (slot 0: two-body, slot 1: n-body) is timed (HBP_SCOPE_SAMPLED). finalize() moves
// (untimed calls) x (mean timed cycles - rdtsc floor) from the enclosing category to AR_INT.
//
// Context: each category is also split by the nearest enclosing block scope (OTHER, HERM, AR_REST, GRP,
// ENERGY), e.g. neighbour forces computed for new groups (GRP) versus in the Hermite step (HERM).

#ifdef HARD_BREAKDOWN_PROFILE
#include <cstdint>
#include <algorithm>
#include <cstdio>
#include <x86intrin.h>

namespace hbp {

enum Cat { OTHER = 0, HERM, NBF, AR_INT, AR_PERT, AR_SDPERT, AR_REST, GRP, ENERGY, NCAT };
static const char* const cat_name[NCAT] = {"other", "herm", "nbf", "ar_int", "ar_pert", "ar_sdpert", "ar_rest", "grp", "energy"};
inline bool isBlock(const int c) { return c == OTHER || c == HERM || c == AR_REST || c == GRP || c == ENERGY; }

// plain zero-initialised struct (no constructor), so thread_local access needs no TLS init guard
struct State {
    uint64_t acc[NCAT][NCAT];  // [category][context]
    uint64_t calls[NCAT];
    int stack[64];
    int ctx[64];
    int top;
    uint64_t t_last;
    bool active;
    // force phase
    bool fopen;
    const void* f_key;
    uint64_t f_t0, f_ti, f_done, f_cur, f_last;
    uint64_t cpp_cyc, cpp_pairs;     // completed i particles: cycles and pairs
    uint64_t n_pairs, n_phase, n_capped;
    uint64_t tail_est, tail_exact;   // estimated part of the force time; exact (EXACT_PAIR only)
    uint64_t t_begin, total;
    // sampled scopes (AR internal force: tens of millions of short calls): every 16th call is timed
    uint64_t smp_n[2], smp_k[2], smp_cyc[2];
    uint64_t smp_u[2][NCAT][NCAT];   // untimed calls by [slot][enclosing category][context]
    uint64_t floor_cyc;              // min cycles between two consecutive rdtsc reads
};

inline thread_local State g_state;  // C++17 inline variable, constant (zero) initialised
inline State& st() { return g_state; }

inline void charge(State& s, const uint64_t now) {
    s.acc[s.stack[s.top]][s.ctx[s.top]] += now - s.t_last;
    s.t_last = now;
}

inline void closeForce(State& s, const uint64_t now) {
    if (!s.fopen) return;
    s.fopen = false;
    s.f_key = nullptr;
    s.n_pairs += s.f_cur;
    const uint64_t cyc_done = s.f_ti - s.f_t0;
    if (s.f_done > 0) { s.cpp_cyc += cyc_done; s.cpp_pairs += s.f_done; }
    const uint64_t elapsed = now - s.f_t0;
    uint64_t tail = s.cpp_pairs > 0 ? (uint64_t)((double)s.cpp_cyc / (double)s.cpp_pairs * (double)s.f_cur) : now - s.f_ti;
    uint64_t est = cyc_done + tail;
    if (est > elapsed) { est = elapsed; tail = elapsed - cyc_done; s.n_capped++; }
    s.tail_est += tail;
#ifdef HARD_BREAKDOWN_EXACT_PAIR
    s.tail_exact += s.f_last - s.f_ti;
#endif
    s.acc[NBF][s.ctx[s.top]] += est;
    s.t_last = s.f_t0 + est;  // the rest of the interval goes to the enclosing scope
    s.f_cur = 0;
}

inline void push(const int c) {
    State& s = st();
    if (!s.active) return;
    const uint64_t now = __rdtsc();
    closeForce(s, now);
    charge(s, now);
    s.top++;
    s.stack[s.top] = c;
    s.ctx[s.top] = isBlock(c) ? c : s.ctx[s.top - 1];
    s.calls[c]++;
}

inline void pop() {
    State& s = st();
    if (!s.active) return;
    const uint64_t now = __rdtsc();
    closeForce(s, now);
    charge(s, now);
    s.top--;
}

//! slow path of pair(): first pair of a force phase or a new i particle (or profile inactive)
__attribute__((noinline)) inline void pairNewKey(State& s, const void* key) {
    if (!s.active) return;
    const uint64_t now = __rdtsc();
    if (!s.fopen) {
        charge(s, now);
        s.fopen = true;
        s.f_t0 = s.f_ti = s.f_last = now;
        s.f_done = 0;
        s.n_phase++;
        s.calls[NBF]++;
    } else {
        s.f_ti = now;
        s.f_done += s.f_cur;
    }
    s.n_pairs += s.f_cur;
    s.f_cur = 1;
    s.f_key = key;
}

//! every Hermite pair-force call: fast path is one compare and one increment
inline void pair(const void* key) {
    State& s = st();
    if (__builtin_expect(key == s.f_key, 1)) s.f_cur++;
    else pairNewKey(s, key);
#ifdef HARD_BREAKDOWN_EXACT_PAIR
    s.f_last = __rdtsc();
#endif
}

//! n Hermite pairs in one call (hermite_nb_soa.hpp list kernel)
inline void pairN(const void* key, const uint64_t n) {
    State& s = st();
    if (n == 0) return;
    if (key == s.f_key) s.f_cur += n;
    else { pairNewKey(s, key); if (s.active) s.f_cur += n - 1; }
}

//! start of one timed region (one cluster: initial + integrateToTime + write back)
inline void begin() {
    State& s = st();
    s.active = true;
    s.top = 0;
    s.stack[0] = OTHER;
    s.ctx[0] = OTHER;
    s.fopen = false;
    s.f_key = nullptr;
    s.t_begin = s.t_last = __rdtsc();
}

//! timed only for every 16th call per slot; the untimed calls are estimated in finalize()
struct SampledScope {
    bool on;
    int slot;
    uint64_t t0;
    SampledScope(const int c, const int _slot) : on(false), slot(_slot), t0(0) {
        State& s = st();
        if (!s.active) return;
        if ((s.smp_n[slot]++ & 15) == 0) {
            on = true;
            push(c);
            t0 = s.t_last;
        } else s.smp_u[slot][s.stack[s.top]][s.ctx[s.top]]++;
    }
    ~SampledScope() {
        if (!on) return;
        State& s = st();
        pop();
        s.smp_cyc[slot] += s.t_last - t0;
        s.smp_k[slot]++;
    }
};

inline void end() {
    State& s = st();
    const uint64_t now = __rdtsc();
    closeForce(s, now);
    charge(s, now);
    s.total += now - s.t_begin;
    s.active = false;
}

//! one line per category: cycles summed over contexts, then per context
//! move the estimated time of the untimed sampled calls (mean of the timed calls minus the rdtsc floor)
//! from the enclosing category to the sampled category (AR_INT); call once before print()
inline void finalize(const int c = AR_INT) {
    State& s = st();
    uint64_t a = __rdtsc(), fl = ~0ull;
    for (int k = 0; k < 1000; k++) { const uint64_t b = __rdtsc(); if (b - a < fl) fl = b - a; a = b; }
    s.floor_cyc = fl;
    for (int slot = 0; slot < 2; slot++) {
        if (s.smp_k[slot] == 0) continue;
        const double mean = std::max(0.0, (double)s.smp_cyc[slot] / (double)s.smp_k[slot] - (double)fl);
        for (int p = 0; p < NCAT; p++)
            for (int x = 0; x < NCAT; x++) {
                if (s.smp_u[slot][p][x] == 0) continue;
                uint64_t e = (uint64_t)(mean * (double)s.smp_u[slot][p][x]);
                if (e > s.acc[p][x]) e = s.acc[p][x];
                s.acc[p][x] -= e;
                s.acc[c][x] += e;
            }
        s.calls[c] += s.smp_n[slot] - s.smp_k[slot];
    }
}

inline void print(FILE* fp, const char* tag) {
    State& s = st();
    std::fprintf(fp, "HBP %s sampled n %llu %llu timed %llu %llu cyc %llu %llu floor %llu\n", tag,
                 (unsigned long long)s.smp_n[0], (unsigned long long)s.smp_n[1], (unsigned long long)s.smp_k[0],
                 (unsigned long long)s.smp_k[1], (unsigned long long)s.smp_cyc[0], (unsigned long long)s.smp_cyc[1],
                 (unsigned long long)s.floor_cyc);
    std::fprintf(fp, "HBP %s total %llu pairs %llu phases %llu capped %llu tail_est %llu tail_exact %llu\n", tag,
                 (unsigned long long)s.total, (unsigned long long)s.n_pairs, (unsigned long long)s.n_phase,
                 (unsigned long long)s.n_capped, (unsigned long long)s.tail_est, (unsigned long long)s.tail_exact);
    for (int c = 0; c < NCAT; c++) {
        uint64_t sum = 0;
        for (int x = 0; x < NCAT; x++) sum += s.acc[c][x];
        std::fprintf(fp, "HBP %s cat %s %llu calls %llu ctx", tag, cat_name[c], (unsigned long long)sum, (unsigned long long)s.calls[c]);
        for (int x = 0; x < NCAT; x++) if (isBlock(x)) std::fprintf(fp, " %s=%llu", cat_name[x], (unsigned long long)s.acc[c][x]);
        std::fprintf(fp, "\n");
    }
}

struct Scope {
    explicit Scope(const int c) { push(c); }
    ~Scope() { pop(); }
};

}  // namespace hbp

#define HBP_CAT2(a, b) a##b
#define HBP_CAT(a, b) HBP_CAT2(a, b)
#define HBP_SCOPE(c) hbp::Scope HBP_CAT(hbp_scope_, __LINE__)(c)
#define HBP_PAIR(key) hbp::pair((const void*)(key))
#define HBP_PAIRN(key, n) hbp::pairN((const void*)(key), (uint64_t)(n))
#define HBP_SCOPE_SAMPLED(c, slot) hbp::SampledScope HBP_CAT(hbp_scope_, __LINE__)(c, slot)

#else

#define HBP_SCOPE(c)
#define HBP_PAIR(key)
#define HBP_PAIRN(key, n)
#define HBP_SCOPE_SAMPLED(c, slot)

#endif
