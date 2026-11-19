#pragma once
// Cluster-integration-loop profiler (thread utilisation + dominant-cluster time split).
//
// Food: .scratch/hard-step-taskflow/issues/03-imbh-king-benchmark-and-baseline.md
// Active only with -D OMP_PROFILE; otherwise every hook macro expands to nothing.
//
// Hooks (call sites in hard.hpp / petar.hpp; each macro is empty without OMP_PROFILE):
//   STIG_PROF_HARD_BEGIN / STIG_PROF_HARD_END   around the hard step (drift)
//   STIG_PROF_LOOP_BEGIN(n_cluster)             before the cluster-integration loop
//   STIG_PROF_CLUSTER_BEGIN / _END(i)           around one cluster inside the loop
//   STIG_PROF_LOOP_END(time_thread, n_thread)   after the loop (existing OMP_PROFILE timers)
//   STIG_PROF_TIC / STIG_PROF_TOC(hermite|ar)   inside HardIntegrator::integrateToTime
//
// At exit one line goes to stderr, parsed by test/stig/bench_imbh_king.py:
//   STIG_CLUSTER_LOOP n_thread= n_loop= wall= busy= hard_wall= dom_steps= dom_total=
//                     dom_hermite= dom_ar= dom_nptcl_max=
// utilisation = busy / (wall * n_thread). A cluster is dominant in a loop step when its
// time exceeds (summed cluster time of that loop call) / n_thread (GLOSSARY: Dominant cluster;
// the single-particle drift is left out of that total, and with fewer clusters than threads
// the largest one always counts as dominant).
//
// Limitations (fine for the IMBH benchmark: --with-mpi=no, --with-interrupt=off):
// - Interrupted clusters resumed in finishIntegrateInterruptClustersOMP are not attributed:
//   their dominant-cluster time only covers the part before the interrupt.
// - Every MPI rank prints its own line at exit (static destructor).
// - n_loop also counts the (empty without MPI) system_hard_connected loop call.

#ifdef OMP_PROFILE
#include <cstdio>
#include <vector>

namespace stig {

class ClusterLoopProfile {
public:
    //! per-thread timers of the cluster being integrated by this thread
    struct Split {
        double t_cluster = 0, t_mark = 0, hermite = 0, ar = 0;
    };

    static ClusterLoopProfile& get() {
        static ClusterLoopProfile p;
        return p;
    }
    static Split& split() {
        static thread_local Split s;
        return s;
    }

    void beginHard() { hard_t0_ = PS::GetWtime(); }
    void endHard() { hard_wall_ += PS::GetWtime() - hard_t0_; }

    void beginLoop(const int n_cluster) {
        time_.assign(n_cluster, 0.0);
        hermite_.assign(n_cluster, 0.0);
        ar_.assign(n_cluster, 0.0);
        n_ptcl_.assign(n_cluster, 0);
        loop_t0_ = PS::GetWtime();
    }

    static void beginCluster() {
        Split& s = split();
        s.hermite = s.ar = 0.0;
        s.t_cluster = PS::GetWtime();
    }

    //! called by the thread that integrated cluster i; distinct i per call, no race
    void endCluster(const int i, const int n_ptcl) {
        Split& s = split();
        time_[i] = PS::GetWtime() - s.t_cluster;
        hermite_[i] = s.hermite;
        ar_[i] = s.ar;
        n_ptcl_[i] = n_ptcl;
    }

    void endLoop(const double* time_thread, const int n_thread) {
        wall_ += PS::GetWtime() - loop_t0_;
        n_thread_ = n_thread;
        n_loop_++;
        for (int k = 0; k < n_thread; k++) busy_ += time_thread[k];

        double step_busy = 0.0;
        for (double t : time_) step_busy += t;
        const double limit = step_busy / n_thread;
        bool has_dom = false;
        for (std::size_t i = 0; i < time_.size(); i++) {
            if (time_[i] > limit) {
                has_dom = true;
                dom_total_ += time_[i];
                dom_hermite_ += hermite_[i];
                dom_ar_ += ar_[i];
                if (n_ptcl_[i] > dom_nptcl_max_) dom_nptcl_max_ = n_ptcl_[i];
            }
        }
        if (has_dom) dom_steps_++;
    }

    ~ClusterLoopProfile() {
        std::fprintf(stderr,
                     "STIG_CLUSTER_LOOP n_thread=%d n_loop=%ld wall=%.9g busy=%.9g hard_wall=%.9g "
                     "dom_steps=%ld dom_total=%.9g dom_hermite=%.9g dom_ar=%.9g dom_nptcl_max=%d\n",
                     n_thread_, n_loop_, wall_, busy_, hard_wall_, dom_steps_, dom_total_,
                     dom_hermite_, dom_ar_, dom_nptcl_max_);
    }

private:
    std::vector<double> time_, hermite_, ar_;
    std::vector<int> n_ptcl_;
    double loop_t0_ = 0, hard_t0_ = 0;
    double wall_ = 0, busy_ = 0, hard_wall_ = 0;
    double dom_total_ = 0, dom_hermite_ = 0, dom_ar_ = 0;
    long n_loop_ = 0, dom_steps_ = 0;
    int n_thread_ = 0, dom_nptcl_max_ = 0;
};

}  // namespace stig

#define STIG_PROF_HARD_BEGIN stig::ClusterLoopProfile::get().beginHard()
#define STIG_PROF_HARD_END stig::ClusterLoopProfile::get().endHard()
#define STIG_PROF_LOOP_BEGIN(n_cluster) stig::ClusterLoopProfile::get().beginLoop(n_cluster)
#define STIG_PROF_LOOP_END(time_thread, n_thread) stig::ClusterLoopProfile::get().endLoop(time_thread, n_thread)
#define STIG_PROF_CLUSTER_BEGIN stig::ClusterLoopProfile::beginCluster()
#define STIG_PROF_CLUSTER_END(i, n_ptcl) stig::ClusterLoopProfile::get().endCluster(i, n_ptcl)
#define STIG_PROF_TIC stig::ClusterLoopProfile::split().t_mark = PS::GetWtime()
#define STIG_PROF_TOC(kind) stig::ClusterLoopProfile::split().kind += PS::GetWtime() - stig::ClusterLoopProfile::split().t_mark

#else

#define STIG_PROF_HARD_BEGIN
#define STIG_PROF_HARD_END
#define STIG_PROF_LOOP_BEGIN(n_cluster)
#define STIG_PROF_LOOP_END(time_thread, n_thread)
#define STIG_PROF_CLUSTER_BEGIN
#define STIG_PROF_CLUSTER_END(i, n_ptcl)
#define STIG_PROF_TIC
#define STIG_PROF_TOC(kind)

#endif
