# Hermite neighbour force: combined version A + B + C(Q) + E (2026-12-05)

Follows `RESULTS_hermite_nb_diag_2026-12-05.md`. User decision: B is built on the fixed C (Q layout, fields in blocks of 4 j). PeTar branch `stig/hermite-nb` (ec2434fb + this commit). SDAR repository untouched (9e9697a, clean); the combined version is a new SDAR copy `.build/hnbd/sdar_X` made by `mk_sdar_combined.py` from SDAR 9e9697a. Same replay as before: three saved cluster sets (benchmark 1280, old 576, p100 576 clusters), one thread, `AR_TIME_SYNC_SECANT` on, compile command of `.build/tsync/cmd_off.txt` without `-DOMP_PROFILE`, light timers (`-DHNB_LT`, one rdtsc pair per `predictAll` / `calcAccJerkNBList` call). Cores 0-3 checked before every run (`.build/hnbd/cores.log`; one run, g4 XE benchmark, started with a chrome thread at 36 % on core 1; medians not affected).

## What the combined build is (XE)

`-DHERMITE_NB_Q -DHERMITE_NB_FAR_SKIP -fno-math-errno`, SDAR copy `sdar_X` (`sdar_XL` = same + light timers for the timing builds):
- **C (Q layout)**: single j data as blocks of 4 j (`hnb::QBlk`), filled in `predictAll` in the prediction loop, refilled when `calcAccJerkNBList` is called without a preceding `predictAll`.
- **B**: one call of the AVX2 kernel `hnb::listAVX2Q` per i over the whole single list (4 j per iteration, masks, lane sums combined as (l0 + l1) + (l2 + l3)).
- **A is active, in two places**:
  1. inside the kernel, unconditionally (no macro): the changeover polynomials and the jerk are computed for a block of 4 j only if at least one live lane has x = (r - r_in) norm < 1; otherwise the block adds only the potential. Counted in `XKE` (= XE + `-DHNB_QB_SKIPSTAT`): **84.1 / 83.9 / 82.4 % of the kernel blocks skip** the polynomial part (benchmark / old / p100); 8.5 / 8.9 / 10.3 % of the valid lanes are inside r_out.
  2. per pair, `-DHERMITE_NB_FAR_SKIP` in the scalar pair functions that stay outside the kernel (single i - resolved group member, group-c.m. i): 419 k / 264 k / 659 k `hnb::far()` tests, 54 / 54 / 47 % far. (Without it, `XnE`, final states are the same and the force loop is not slower once code alignment is fixed, see below: these pairs are < 1 % of all.)
- **Potential path as in A**: far lanes still compute sqrt, 1/r and pot += -G m_j / r · pot_off r with the original operations (`kp = potoff*r`, `gmor = G*mj*rinv`).
- **Neighbour bookkeeping as in A / original**: after the kernel, a scalar loop over the list in the original order with the original logic (`NBQList::checkAndAddNeighbor` = `Neighbor::checkAndAddNeighborSingle` with j data from the block: r_search list, r_min, mass_min, initial_step_flag).
- **initial_step_flag propagation**: the original loop reads the flag of j live; the block copy of i's flag is written back after each i (`nb_q_.setFlag`), as in Q/QB.
- **E**: `-fno-math-errno`.

## Summary

| set | A + E | QB | **combined (XE)** | combined, branch-aligned (XEj) |
| --- | --- | --- | --- | --- |
| benchmark | 0.742 [0.739, 0.745] | 0.675 [0.675, 0.676] | **0.681 [0.677, 0.683]** | 0.652 [0.649, 0.654] |
| old | 0.712 [0.705, 0.713] | 0.638 [0.632, 0.640] | **0.645 [0.639, 0.649]** | 0.610 [0.608, 0.614] |
| p100 | 0.931 [0.928, 0.934] | 0.932 [0.929, 0.937] | **0.918 [0.913, 0.921]** | 0.911 [0.908, 0.919] |

Hard step wall time / base, ratio of medians of 5 interleaved rounds with bootstrap 95 % CI (rounds c1-c5 for A + E, QB, XE; rounds g1-g5 for XEj, where XE gave 0.681 / 0.645 / 0.917 again).

- The combined version is **-32 % / -36 % / -8 %** hard step (benchmark / old / p100). It is bitwise identical to QB on every cluster of every round, so against QB it only adds E and the per-pair A outside the kernel.
- It is not faster than QB on benchmark / old (0.681 vs 0.675) although it does the same work: its force loop costs **+1 cycle per list entry** (21.2 vs 20.2). Cause: **code alignment** (branches across 32-byte boundaries, the JCC erratum of this Coffee Lake CPU), not the code. The hot loops of X and QB are the same instructions (objdump of the kernel: identical apart from addresses; the bookkeeping loop: same instructions, different registers). Assembled with `-Wa,-mbranches-within-32B-boundaries`, X, Xn and QB all drop to 19.2-19.4 cycles per entry, and the combined version is **0.652 / 0.610 / 0.911** (XEj, same final states as XE). That flag is not part of the requested version; it is a separate compile option, measured only here.
- On p100 the combined version is faster than QB (0.918 vs 0.932) because E also speeds up the AR part, which dominates p100.

## 1. Timing (light timers; full tables `reports/comb_tables_2026-12-05.md`)

| set | version | hard wall [s] | / base [95 % CI] | predictAll [s] | NBList [s] | NBList / base [95 % CI] | cycles / list entry | predict cycles / single |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| benchmark | base | 3.033 | 1.000 | 0.065 | 1.869 | 1.000 | 45.6 | 16.3 |
| | A + E | 2.251 | 0.742 [0.739, 0.745] | 0.066 | 1.098 | 0.588 [0.586, 0.591] | 26.8 | 16.5 |
| | QB | 2.048 | 0.675 [0.675, 0.676] | 0.150 | 0.829 | 0.444 [0.443, 0.445] | 20.2 | 37.6 |
| | **XE** | 2.066 | **0.681 [0.677, 0.683]** | 0.137 | 0.869 | 0.465 [0.462, 0.468] | 21.2 | 34.4 |
| | XEj (g rounds) | 1.975 | 0.652 [0.649, 0.654] | 0.137 | 0.785 | 0.420 [0.418, 0.422] | 19.2 | 34.3 |
| old | base | 1.637 | 1.000 | 0.039 | 1.140 | 1.000 | 45.9 | 16.3 |
| | A + E | 1.165 | 0.712 [0.705, 0.713] | 0.039 | 0.673 | 0.590 [0.584, 0.591] | 27.1 | 16.4 |
| | QB | 1.044 | 0.638 [0.632, 0.640] | 0.092 | 0.502 | 0.440 [0.435, 0.443] | 20.2 | 38.3 |
| | **XE** | 1.056 | **0.645 [0.639, 0.649]** | 0.084 | 0.527 | 0.462 [0.457, 0.465] | 21.2 | 34.8 |
| | XEj (g rounds) | 1.000 | 0.610 [0.608, 0.614] | 0.083 | 0.474 | 0.416 [0.414, 0.419] | 19.1 | 34.6 |
| p100 | base | 12.062 | 1.000 | 0.058 | 1.550 | 1.000 | 47.6 | 16.6 |
| | A + E | 11.236 | 0.931 [0.928, 0.934] | 0.057 | 0.929 | 0.599 [0.598, 0.604] | 28.5 | 16.6 |
| | QB | 11.246 | 0.932 [0.929, 0.937] | 0.136 | 0.675 | 0.436 [0.435, 0.439] | 20.8 | 39.1 |
| | **XE** | 11.075 | **0.918 [0.913, 0.921]** | 0.124 | 0.708 | 0.457 [0.456, 0.460] | 21.8 | 35.6 |
| | XEj (g rounds) | 10.995 | 0.911 [0.908, 0.919] | 0.123 | 0.640 | 0.413 [0.412, 0.414] | 19.7 | 35.4 |

"NBList" = `calcAccJerkNBList` (Hermite neighbour force incl. bookkeeping and the occasional refill; block 2 without the per-pair timer overhead), "cycles / list entry" = its tsc cycles / (active singles × list length) (126.8 M / 77.0 M / 100.8 M entries). "predictAll" contains the fill of the blocks. The fill in X is cheaper than in QB (34.4 vs 37.6 cycles per predicted single; same stores, cause not investigated); the fill remains +0.07 s on benchmark against base (10 % of the remaining NBList + predict).

### Why XE's force loop is 1 cycle per entry slower than QB (benchmark, 3 extra rounds each, means)

| build | cycles / list entry | with `-Wa,-mbranches-within-32B-boundaries` |
| --- | --- | --- |
| QB (sdar_Q) | 20.33 | |
| QBE | 20.27 | 19.37 |
| X (sdar_X, no E) | 21.31 | |
| XE | 21.26 | 19.18 |
| XnE (XE without `HERMITE_NB_FAR_SKIP`) | 22.71 | 19.18 |

E changes nothing in the loop; the remaining 1-2.5 cycle differences between builds disappear with branch alignment, so they come from where the branches of the bookkeeping loop / kernel land relative to 32-byte boundaries. Final states: XEj = XE, XnE = XE on every cluster.

## 2. Accuracy

- **XE vs the scalar 4-lane version** (XSE = XE with `-DHERMITE_NB_SCALAR4`: `hnb::listScalar4Q`, the original scalar pair arithmetic with A, only the kernel's summation order): final states **bitwise equal on all 1280 / 576 / 576 clusters**, and per-cluster dE, dE_SD and E_pot equal as well. So XE differs from base only by the summation order of the single-list force.
- XE vs QB: bitwise equal on 6400 / 2880 / 2880 cluster runs (5 rounds). XE vs base: 539 / 367 / 430 clusters per round differ (the same as B on 2026-12-04). A + E vs base: 0 differ.
- Position difference vs base, per cluster max |dx| / r_rms: 99 % quantile 1.0e-16 / 6.4e-16 / 4.6e-15, max 6.5e-15 / 3.4e-15 / 1.7e-14; |dv| / v_rms max 2.8e-13 / 3.6e-13 / 1.6e-12. Clusters unchanged 741 / 209 / 146 (identical to B).
- Per-cluster |dE| / |E_pot|: 50 % 4.969e-11 / 6.893e-11 / 9.785e-11, 99 % 6.360e-6 / 6.166e-6 / 1.584e-5, equal to base to all printed digits; ratio vs base **1.000 [1.000, 1.000]** at 50 % and 99 % on all three sets (clusters resampled, 2000 draws).
- **Two-body test** (`imbh_twobody_accuracy.py`, full build `petar.X`, secant on, modes ar and h0.1, e = 0.5 / 0.9): equal to base in all printed digits (ar: da/a 3.484e-9 / 7.707e-10; h0.1: -1.707e-6 / -4.022e-6).
- **Interrupt test** (`--detect-interrupt 1`, 4 threads, as for B): all four runs end with rc = 0. base model t = 2: base 40 mergers, 2960 stars; X 31 mergers, 2969 stars (the same as B on 12-04; earlier identical builds scatter 25-38). bse model t = 1: 2999 stars, 0 mergers for both.

## 3. SDAR diff

`reports/sdar_combined.diff` (against the SDAR repository at 9e9697a; not applied): **176 lines, +113 / -0**:
- new file `src/Hermite/hermite_nb_q.h`, 88 lines: `H4::NBQList<Tacc>` (blocks, r^2 buffer, position table, fill, flag write-back, neighbour check, the single-list force + bookkeeping loop). Everything is under `#ifdef HERMITE_NB_Q`.
- `src/Hermite/hermite_integrator.h`, +25 lines, no line changed or removed: one include, one member, three hooks in `predictAll` (resize, set per particle, fresh flag), the original single loop of `calcOneSingleAccJerkNB` wrapped in `#ifdef HERMITE_NB_Q ... #else ... #endif` with one call, two hooks in `calcAccJerkNBList` (refill if needed, flag write-back).
- The kernel and the block type stay in PeTar (`src/hermite_nb_q.hpp`, `src/hermite_nb_soa.hpp`, `src/hermite_nb.hpp`, hooks in `src/hermite_interaction.hpp`): SDAR only requires `Tacc::QBlk`, `Tacc::qSet` and `calcAccJerkSingleListQ` from the interaction class.
- Without `-DHERMITE_NB_Q` the SDAR copy compiles to the original code. The kernel needs AVX (`_mm256_sqrt_pd`); the `.avx2` build has it.

The old C-era copies (`sdar_C_soa.diff`, `sdar_B_avx2.diff`, `sdar_Q_vs_orig.diff`) are superseded by this diff for the combined version; the C SoA arrays and the scalar Q loop are not in it.

## Failed attempts and problems (kept on record)

- First comparison of the per-cluster replay lines XE vs XSE reported all lines different: the line contains the cluster's wall time (field 4). Compared without that field: all equal.
- XE slower than QB on benchmark / old despite bitwise identical work: traced to code alignment (table above), not fixed in the requested version.
- The refill path (`calcAccJerkNBList` without a preceding `predictAll`) is not counted in sdar_X; in QB it ran 2199 / 1109 / 1286 times (benchmark / old / p100), so the replays exercise it, and XE = QB bitwise on all clusters.

## Files and commands

PeTar: `src/hermite_nb_q.hpp` (+ `listScalar4Q`, `-DHERMITE_NB_SCALAR4` dispatch in `listQ`, `-DHNB_QB_SKIPSTAT` counters), `src/hermite_nb.hpp` (`far()` counter under `HNB_QB_SKIPSTAT`). Test folder: `mk_sdar_combined.py` (new), `mk_sdar_diag.py` (main guarded so it can be imported), `build_diag.sh` (variants X, XS, XK, Xn), `build_full.sh` (parts plainX, intX), `full_tests_X.sh`, `hnb_comb_report.py`, `reports/sdar_combined.diff`, `reports/comb_tables_2026-12-05.md`.

```
python3 PeTar/test/stig/hermite_nb/mk_sdar_combined.py
tools/run.sh -- bash PeTar/test/stig/hermite_nb/build_diag.sh base AE QB XE XSE XKE QBE X XnE
HNB_EXTRA="-Wa,-mbranches-within-32B-boundaries" tools/run.sh -- bash .../build_diag.sh QBE XE XnE   # renamed to *j
tools/run.sh -- bash PeTar/test/stig/hermite_nb/run_diag.sh k0 all XKE XSE
for r in c1..c5: tools/run.sh -- bash PeTar/test/stig/hermite_nb/run_diag.sh $r all base AE QB XE      # .build/hnbd/rounds_comb.sh
for r in g1..g5: tools/run.sh -- bash PeTar/test/stig/hermite_nb/run_diag.sh $r all base XE XEj
tools/run.sh -- bash PeTar/test/stig/hermite_nb/run_diag.sh acc all base XE XSE
d1-d3, e1-e3, f1-f3: run_diag.sh benchmark with QB QBE X XE / QBE XE XnE / + the j builds
tools/run.sh -- bash PeTar/test/stig/hermite_nb/build_full.sh plainX; ... intX
bash PeTar/test/stig/hermite_nb/full_tests_X.sh twobody; ... int        # without run.sh around it
python3 PeTar/test/stig/hermite_nb/hnb_comb_report.py timing bitwise accuracy skip timing_g
```
