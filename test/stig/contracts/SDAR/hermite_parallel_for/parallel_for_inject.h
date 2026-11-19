// Force-included (-include) into SDAR's sample/Hermite/hermite.cxx by run_test.sh.
// With HERMITE_PARALLEL_FOR_HOOK and STIG_THREADED, supplies a std::thread parallel-for
// that runs body(k) in interleaved order on 4 threads (worst case for order dependence).
#pragma once
#if defined(HERMITE_PARALLEL_FOR_HOOK) && defined(STIG_THREADED)
#include <thread>
#include <vector>
#include <cstdio>
#include "Hermite/hermite_parallel_for.h"
// counts calls that really ran on >1 thread; reported at exit for run_test.sh to check
static struct StigParallelForStat {
    long n_call=0, n_call_multi=0, n_max=0;
    ~StigParallelForStat() { std::fprintf(stderr, "STIG_PARALLEL_FOR calls=%ld multi_thread_calls=%ld n_max=%ld\n", n_call, n_call_multi, n_max); }
} stig_parallel_for_stat;
static void stigThreadedParallelFor(const int _n, const H4::ParallelForBody& _body) {
    const int n_thread = 4;
    stig_parallel_for_stat.n_call++;
    if (_n>1) stig_parallel_for_stat.n_call_multi++;
    if (_n>stig_parallel_for_stat.n_max) stig_parallel_for_stat.n_max = _n;
    std::vector<std::thread> pool;
    for (int t=0; t<n_thread; t++)
        pool.emplace_back([&, t]() { for (int k=n_thread-1-t; k<_n; k+=n_thread) _body(k); });
    for (auto& th: pool) th.join();
}
#define STIG_SET_PARALLEL_FOR(manager) (manager).parallel_for = stigThreadedParallelFor
#else
#define STIG_SET_PARALLEL_FOR(manager) ((void)0)
#endif
