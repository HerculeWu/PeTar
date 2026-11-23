#pragma once
// Initialise H4::Neighbor::r_min_mass, which SDAR leaves uninitialised.
//
// Food: .scratch/hard-step-taskflow/issues/06-openmp-run-to-run-nondeterminism.md
// Regression test: test/stig/test_cluster_heap_independence.cxx
//
// SDAR's H4::Neighbor sets r_min_sq = NUMERIC_FLOAT_MAX in its constructor and in every reset,
// but never sets r_min_mass. checkAndAddNeighborSingle/Group then accept the first candidate only
// if  r2 * r_min_mass < r_min_sq * mass.  With r_min_mass holding recycled heap bytes (for example
// NaN), the nearest neighbour is never recorded, so group and time-step decisions change. The heap
// history depends on the OpenMP schedule, so runs differed from each other.
//
// r_min_mass = 0 makes the first candidate always win, which is what r_min_sq = NUMERIC_FLOAT_MAX
// ("no neighbour yet") intends. Hooks:
//   HardIntegrator::initial (hard.hpp), after h4_int.reserveIntegratorMem(): the per-particle array
//   ARPerturber constructor (ar_perturber.hpp): the AR integrator and every Hermite group
// Remove both once SDAR initialises r_min_mass itself (ticket 07, Repo: SDAR).

namespace stig {

//! set r_min_mass = 0 for _n neighbour records starting at _nb
template <class Tneighbor>
inline void initNeighborRMinMass(Tneighbor* _nb, const int _n) {
    for (int k = 0; k < _n; k++) _nb[k].r_min_mass = 0.0;
}

//! set r_min_mass = 0 in every allocated element of a COMM::List of neighbour records
template <class Tlist>
inline void initNeighborListRMinMass(Tlist& _list) {
    initNeighborRMinMass(_list.getDataAddress(), _list.getSizeMax());
}

}  // namespace stig
