# IMBH King benchmark (cluster-integration-loop utilisation)

Food: `.scratch/hard-step-taskflow/issues/03-imbh-king-benchmark-and-baseline.md`, spec § Benchmark.
Glossary terms: Cluster, Dominant cluster, Thread utilisation, Utilisation ratchet.

Every command below runs from the workspace root (`petar/`) and every build or run goes through `stigmergy/run.sh`.

## 1. mcluster (read-only, built out of source)

```sh
mkdir -p .build/mcluster && (cd mcluster && git ls-files | xargs -I{} cp --parents {} ../.build/mcluster/)
(cd .build/mcluster && ../../stigmergy/run.sh -- make mcluster_sse CC="gcc -O2 -fopenmp -D_GNU_SOURCE -Wall")
```

`-D_GNU_SOURCE` is needed for `feenableexcept` with current glibc. The mcluster source is not changed.

## 2. Initial conditions

```sh
stigmergy/run.sh -- python3 PeTar/test/stig/imbh_king_ic.py --out .build/bench03/ic
#   defaults: --n 10000 --w0 7 --imbh-frac 0.015 --seed 20261119
#   -> .build/bench03/ic/imbh.input (N=10001, IMBH = particle id 1) and twin.input (N=10000)
```

Unit tests (exact pairwise U, Q = 0.5 to 1e-12, centre of mass, IMBH placement, twin): `stigmergy/run.sh -- python3 -m pytest PeTar/test/stig/test_imbh_king_ic.py`.

The twin goes through the same procedure (shift, then rescale star velocities to Q = 0.5 against its own U), so its scale factor differs from the IMBH set's.

## 3. PeTar build with the cluster-loop profiler

```sh
cd PeTar
../stigmergy/run.sh -- env CXXFLAGS="-DOMP_PROFILE" ./configure --with-mpi=no --with-interrupt=off
../stigmergy/run.sh -- make build/petar.omp.avx2.off
cp build/petar.omp.avx2.off ../.build/bench03/petar.omp_profile
```

`-DOMP_PROFILE` enables `src/stig_cluster_loop_profile.hpp`. At exit it prints one `STIG_CLUSTER_LOOP ...` line to stderr. Without the flag, every hook is an empty macro and the build is unchanged.

## 4. Runs (one PeTar run per `run.sh` call, 4 OpenMP threads)

```sh
for k in 1 2 3; do for t in imbh twin; do
  python3 PeTar/test/stig/bench_imbh_king.py run --petar .build/bench03/petar.omp_profile \
      --input .build/bench03/ic/$t.input --t-end 18 --out .build/bench03/baseline --tag $t
done; done
python3 PeTar/test/stig/bench_imbh_king.py report .build/bench03/baseline
```

`t_end = 18` (Hénon units, tree step 1/512 by default) makes one IMBH run take about 5 min of process wall time.

The IMBH run's cost is strongly non-linear in time. Measured cumulative process wall [s] at t = 0, 5, 10, 15, 16, 18, 20, 24: 0, 51, 109, 167, 201, 296, 364, 564. The jump after t ≈ 15 is presumably core contraction around the IMBH, since the core starts out of local equilibrium. With t_end = 27 the IMBH run times out at 600 s, while the twin needs 230 s.

## Metrics

| Metric | Definition |
| --- | --- |
| hard-step wall | Summed wall time of `drift()`: single clusters plus the multi-cluster loop. |
| cluster-loop wall | Summed wall time of the `omp parallel for` in `SystemHard::driveForMultiClusterOMP`. |
| utilisation | busy / (cluster-loop wall × threads). busy is the sum of the existing `OMP_PROFILE` `time_thread` timers. |
| dominant-cluster split | Summed over clusters whose time in a loop step exceeds (summed cluster time of that step) / threads. **Hermite** = `integrateSingleOneStepAct` (predict + `calcAccJerkNBList` force + correct). **AR** = `integrateGroupsOneStep`, or the whole cluster when it is integrated by AR alone. The remainder is `adjustGroups`, group changeover/tidal-tensor setup and cluster initialisation. |

Profiler limitations (interrupt path, MPI) are listed in the header of `src/stig_cluster_loop_profile.hpp`.

The Hermite fraction is a *Hermite step* fraction, not force alone: it includes prediction and correction, because the pure force call lives inside SDAR (read-only). Ticket 04 can split it further through the SDAR parallel-for hook.
