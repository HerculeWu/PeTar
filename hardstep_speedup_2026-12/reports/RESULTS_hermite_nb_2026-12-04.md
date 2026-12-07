# Hermite neighbour force: count, A, E, C, B (2026-12-04)

PeTar branch `stig/hermite-nb` (from `stig/hard-breakdown` a6a0a359, so the hard-breakdown timers are available). SDAR repository not changed (9e9697a, clean); options C and B are patches of a copy of SDAR under `.build/hnb/sdar_C`, `.build/hnb/sdar_B` (diffs in `reports/`). Replay of the three saved cluster sets (benchmark 1280, old 576, p100 576 clusters), one thread, `AR_TIME_SYNC_SECANT` on, compile command of `.build/tsync/cmd_off.txt` without `-DOMP_PROFILE`. Timed region per cluster as in `../hard_breakdown` (initial + integrateToTime + write back).

## Summary

| version | what | bitwise | benchmark | old | p100 | block 2 (benchmark) |
| --- | --- | --- | --- | --- | --- | --- |
| A | skip changeover polynomials and jerk beyond r_out | yes | 0.786 | 0.757 | 0.958 | 0.692 |
| E | `-fno-math-errno` | yes | 0.965 | 0.960 | 0.979 | 0.989 |
| A + E | | yes | 0.741 | 0.710 | 0.933 | 0.627 |
| C | SoA j data in SDAR copy, scalar pair loop | yes | **1.040** (slower) | 1.048 | 1.009 | 1.127 |
| C + A + E | | yes | 0.869 | 0.859 | 0.960 | 0.800 |
| B | C + AVX2 kernel (4 j, masks, A logic per 4 j) | no (= scalar with 4-lane summation order, bitwise) | 0.714 | 0.679 | 0.942 | 0.553 |
| B + E | | no (as B) | **0.707** | **0.675** | **0.925** | 0.555 |

Ratios = hard wall time / base, medians of 5 interleaved rounds (95 % bootstrap intervals in the tables below; all are narrower than ±0.01 except A on old, [0.754, 0.793]). Block 2 = Hermite neighbour forces from the timer builds.

Main points:
- 91 % of all force pairs are beyond r_out (changeover factor exactly 0); A removes their polynomial and jerk work and is bitwise identical: -21 % / -24 % hard step on benchmark / old, block 2 -31 %.
- E is small (-2 to -4 %) and adds to A (A + E -26 % / -29 %).
- C alone is slower (+4 %): filling the SoA in `predictAll` costs +0.10 s (block 1: 0.159 → 0.264 s on benchmark) and the scalar pair loop over the SoA is slower than the original AoS loop (block 2 +13 %). C only pays off as the base of B.
- B is the fastest: block 2 -45 %, hard step -29 % / -32 % (B + E), and -6 to -7.5 % on p100 (AR-dominated). B + E vs A + E: 0.707 vs 0.741 (benchmark), 0.675 vs 0.710 (old), 0.925 vs 0.933 (p100); B's gain over A + E is partly eaten by the SoA fill (+0.10 s).
- B accuracy: final states of B are bitwise equal to the scalar version with only the summation order changed (`HERMITE_NB_SCALAR4`) on all 2432 clusters; the per-cluster |dE|/|E_pot| quantiles equal the baseline's (ratio 1.000 [1.000, 1.000]). Two-body test and interrupt tests pass.

## 1. Count (`-DHERMITE_NB_COUNT`, off by default)

Classes with the pair's larger r_out (mass-scaled) and the r_in of that changeover; r_search = larger r_search of the pair (group: largest of the members). Raw output: `reports/count_raw_2026-12-04.txt`, summary `reports/count_2026-12-04.txt`.

| set | force pairs | r < r_in | r_in..r_out | r_out..r_search | > r_search |
| --- | --- | --- | --- | --- | --- |
| benchmark | 126.1 M | 0.2 % | 8.4 % | 6.5 % | 84.9 % |
| old | 76.7 M | 0.2 % | 8.8 % | 7.4 % | 83.6 % |
| p100 | 102.6 M | 0.4 % | 10.2 % | 8.5 % | 80.9 % |

By type: single-single 99.6 / 99.7 / 99.4 % of the pairs (same split). single - resolved member 0.42 / 0.26 / 0.66 M pairs (45-50 % in r_in..r_out). The group-c.m. types (single - cm, cm - single, cm - resolved member, cm - cm) never occur: SDAR always resolves groups (`checkGroupResolve`). Neighbour search only (`calcR2Pair`, i = resolved group): 0.51 / 0.35 / 1.15 M.

j within r_out per i evaluation (mean j per i 56.1 / 62.8 / 69.4):

| set | 0 | 1 | 2 | 3 | 4-7 | 8-32 | >= 33 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| benchmark | 1.4 % | 39.1 % | 37.6 % | 11.0 % | 4.2 % | 0.16 % | 6.5 % |
| old | 1.2 % | 34.5 % | 35.3 % | 13.3 % | 8.4 % | 0.18 % | 7.1 % |
| p100 | 1.4 % | 29.8 % | 29.6 % | 12.1 % | 16.3 % | 1.7 % | 8.9 % |

The >= 33 cases are i particles with a large mass-scaled r_out (most likely the IMBH). A new i evaluation is detected when the force accumulator is still cleared at the first pair.

## 2.-5. Versions

- **A** (`-DHERMITE_NB_FAR_SKIP`, `src/hermite_nb.hpp` + one hook line per pair function in `src/hermite_interaction.hpp`): if r^2 (with eps) > (largest r_out of every changeover the pair uses)^2 (1 + 1e-10), only the potential is computed, with the original operations (`sqrt`, `1/r`, `calcPotWTwo` = pot_off r, `-G m rinv kp`; for group-c.m. types the original member loops for the potential only). The margin guarantees x = (r - r_in) norm >= 1 in floating point, where W_acc0 = W_acc1 = 0 exactly, so acc0 and acc1 only lose additions of +-0 (accumulators start at +0 and never become -0). Neighbour bookkeeping (r_search list, r_min, mass_min, initial_step_flag) is in SDAR and unchanged.
- **E**: `-fno-math-errno` added to the compile command (original code, and with A).
- **C** (`-DHERMITE_NB_SOA`, SDAR copy `sdar_C`, `reports/sdar_C_soa.diff`; PeTar `src/hermite_nb_soa.hpp`): SoA in list order (position k = k-th entry of `index_dt_sorted_single_`): predicted position, velocity, mass, id, changeover (r_in, r_out, norm, coff, pot_off), neighbour crit, neighbour flag, particle mass. Filled in `predictAll` in the same loop as the prediction; other callers of `calcAccJerkNBList` (initialisation, `integrateToTimeList`) refill it at the start. The original loop reads the j neighbour flag live and the flag of an i changes during the loop, so the copy of i's flag is updated after each i. The single-j loop calls `calcAccJerkPairSingleSingleSoA` (same arithmetic as `calcAccJerkPairSingleSingle`) and `Neighbor::checkAndAddNeighborSingleSoA` (same logic). Resolved-member and c.m. lists stay AoS (< 1 % of pairs). PeTar change: `ChangeOver::getPotOff()`.
- **B** (`-DHERMITE_NB_SOA -DHERMITE_NB_AVX2`, SDAR copy `sdar_B`, `reports/sdar_B_avx2.diff`): C plus, in `calcOneSingleAccJerkNB`, one call per i handing the whole single list to `hnb::listAVX2`: 4 j per iteration from the SoA (contiguous loads), skipped j (own id, mass 0, tail) masked, changeover selection by blend, polynomial part only if one of the 4 lanes is inside r_out (A logic), partial sums per lane combined as (l0 + l1) + (l2 + l3). It returns r^2 per j; the neighbour bookkeeping loop then runs as in C in the original order. Written with GCC vector extensions using the same expressions as the scalar code, so GCC forms the same FMAs per pair: the kernel is bitwise equal to `hnb::listScalar4` (scalar original arithmetic, same summation order; `-DHERMITE_NB_SCALAR4`). The hard-breakdown pair counter takes n pairs per call (`HBP_PAIRN`).

## Timing (5 interleaved rounds, median [min, max]; ratio of medians vs base with bootstrap 95 % CI, rounds resampled independently)

Block 2 = Hermite neighbour forces, block 1 = Hermite integration (contains the SoA fill), both from the timer builds (`-DHARD_BREAKDOWN_PROFILE`), same rounds.

### benchmark

| version | hard wall [s] | / base [95 % CI] | block 2 [s] | block 2 / base [95 % CI] | block 1 [s] |
| --- | --- | --- | --- | --- | --- |
| base | 3.028 [3.025, 3.040] | 1.000 | 1.812 | 1.000 | 0.159 |
| A | 2.380 [2.378, 2.409] | 0.786 [0.783, 0.796] | 1.254 | 0.692 [0.689, 0.693] | 0.164 |
| E | 2.922 [2.917, 2.931] | 0.965 [0.961, 0.968] | 1.792 | 0.989 [0.985, 0.993] | 0.157 |
| AE | 2.245 [2.237, 2.259] | 0.741 [0.738, 0.746] | 1.136 | 0.627 [0.625, 0.630] | 0.165 |
| C | 3.149 [3.143, 3.159] | 1.040 [1.035, 1.043] | 2.042 | 1.127 [1.120, 1.131] | 0.264 |
| CA | 2.759 [2.751, 2.767] | 0.911 [0.907, 0.914] | 1.626 | 0.897 [0.893, 0.902] | 0.267 |
| CE | 3.136 [3.129, 3.140] | 1.036 [1.031, 1.037] | 1.995 | 1.101 [1.098, 1.112] | 0.262 |
| CAE | 2.631 [2.624, 2.643] | 0.869 [0.864, 0.873] | 1.450 | 0.800 [0.797, 0.805] | 0.266 |
| B | 2.161 [2.156, 2.171] | 0.714 [0.710, 0.717] | 1.001 | 0.553 [0.551, 0.557] | 0.260 |
| BE | 2.142 [2.138, 2.152] | 0.707 [0.704, 0.711] | 1.006 | 0.555 [0.553, 0.559] | 0.258 |

Block 2 per force pair (benchmark, 126.4 M pairs, incl. neighbour bookkeeping and loop): base 44.4, A 30.7, E 43.9, AE 27.8, C 50.0, CA 39.8, CAE 35.5, B 24.5 cycles.

### old

| version | hard wall [s] | / base [95 % CI] | block 2 [s] | block 2 / base [95 % CI] | block 1 [s] |
| --- | --- | --- | --- | --- | --- |
| base | 1.638 [1.634, 1.645] | 1.000 | 1.102 | 1.000 | 0.094 |
| A | 1.240 [1.238, 1.298] | 0.757 [0.754, 0.793] | 0.761 | 0.690 [0.683, 0.695] | 0.098 |
| E | 1.571 [1.566, 1.579] | 0.960 [0.954, 0.964] | 1.093 | 0.991 [0.982, 0.995] | 0.093 |
| AE | 1.162 [1.159, 1.168] | 0.710 [0.707, 0.713] | 0.693 | 0.629 [0.622, 0.632] | 0.099 |
| C | 1.717 [1.712, 1.727] | 1.048 [1.043, 1.055] | 1.246 | 1.130 [1.119, 1.134] | 0.161 |
| CA | 1.486 [1.481, 1.489] | 0.907 [0.903, 0.910] | 0.992 | 0.900 [0.891, 0.902] | 0.161 |
| CE | 1.716 [1.713, 1.731] | 1.048 [1.044, 1.057] | 1.218 | 1.105 [1.094, 1.111] | 0.157 |
| CAE | 1.407 [1.404, 1.416] | 0.859 [0.855, 0.866] | 0.885 | 0.803 [0.795, 0.804] | 0.163 |
| B | 1.111 [1.108, 1.118] | 0.679 [0.676, 0.683] | 0.602 | 0.546 [0.541, 0.550] | 0.155 |
| BE | 1.105 [1.099, 1.107] | 0.675 [0.670, 0.677] | 0.608 | 0.552 [0.546, 0.554] | 0.155 |

### p100

| version | hard wall [s] | / base [95 % CI] | block 2 [s] | block 2 / base [95 % CI] | block 1 [s] |
| --- | --- | --- | --- | --- | --- |
| base | 12.033 [12.018, 12.053] | 1.000 | 1.487 | 1.000 | 0.133 |
| A | 11.533 [11.508, 11.577] | 0.958 [0.956, 0.962] | 1.037 | 0.697 [0.693, 0.701] | 0.142 |
| E | 11.780 [11.752, 11.803] | 0.979 [0.977, 0.981] | 1.469 | 0.988 [0.981, 0.995] | 0.131 |
| AE | 11.230 [11.203, 11.253] | 0.933 [0.931, 0.935] | 0.942 | 0.633 [0.629, 0.637] | 0.144 |
| C | 12.140 [12.129, 12.183] | 1.009 [1.007, 1.013] | 1.668 | 1.122 [1.114, 1.127] | 0.229 |
| CA | 11.858 [11.826, 11.877] | 0.985 [0.982, 0.987] | 1.330 | 0.894 [0.888, 0.899] | 0.234 |
| CE | 11.987 [11.966, 12.028] | 0.996 [0.994, 1.000] | 1.635 | 1.100 [1.092, 1.106] | 0.228 |
| CAE | 11.551 [11.524, 11.588] | 0.960 [0.958, 0.963] | 1.193 | 0.803 [0.797, 0.807] | 0.235 |
| B | 11.338 [11.285, 11.407] | 0.942 [0.938, 0.948] | 0.806 | 0.542 [0.538, 0.546] | 0.220 |
| BE | 11.128 [11.107, 11.135] | 0.925 [0.923, 0.926] | 0.814 | 0.547 [0.543, 0.550] | 0.219 |

Cores 0-3 were checked before each of the 300 runs (`.build/hnb/cores.log`): in 2 runs of round 1 (base benchmark, CE.bd old) a `localsearch-ext` process used one core at 100 %; the replay is single-threaded and those runs are inside the spread of the other rounds. No other core above 30 %.

## Bitwise check

Final states (id, m, x, v of every particle) of every cluster and every round compared with base of the same round: A, E, AE, C, CA, CE, CAE and all their timer builds: 0 differing out of 6400 / 2880 / 2880 (benchmark / old / p100). The per-cluster dE, dE_SD and E_pot printed by the replay are also equal for all of these (checked on round 1). B, BE: 2695 / 1835 / 2150 differ (539 / 367 / 430 per round, the same clusters every round).

## B: microbenchmark (a)

j lists exported from the replay (`-DHERMITE_NB_EXPORT`, every 256th list: 8785 / 4775 / 5778 lists, mean n 56.9 / 63.6 / 69.9), each list repeated 10 times in a row (data in L1, as in the replay), best of 3 passes, rdtsc cycles per pair (`hnb_micro.cxx`, `reports/micro_2026-12-04.txt`):

| set | scalar (C pair function) | scalar with A | scalar, 4-lane order | AVX2 kernel (B) |
| --- | --- | --- | --- | --- |
| benchmark | 22.5 | 21.7 | 21.4 | 13.1 (12.4 in the A build) |
| old | 22.4 | 21.7 | 21.0 | 12.8 |
| p100 | 22.5 | 22.3 | 21.1 | 12.8 |

AVX2 vs scalar 4-lane order: forces, jerks, potentials and r^2 bitwise equal on all lists (max relative difference 0). Scalar 4-lane vs sequential order: up to 1.8e-15 relative. In the microbenchmark A does not speed up the scalar loop (in the replay it saves 14 cycles per pair); I did not find out why (the isolated loop is probably bound by sqrt/div throughput, which A keeps; branch mispredictions on the near/far test may cancel the rest). Without repeating each list in a row (data from memory) every method costs 27-32 cycles per pair: the first microbenchmark version measured memory bandwidth.

## B: accuracy (c)

Run `acc` (base, B, BS = B with `-DHERMITE_NB_SCALAR4`), one run each (`reports/report_tables_2026-12-04.md`):

- B final states are bitwise equal to BS on all 1280 / 576 / 576 clusters, and so are dE, dE_SD and E_pot: B's difference from the baseline is exactly the difference caused by changing only the summation order.
- Per-cluster |dE|/|E_pot| (dE = `HardIntegrator::energy.de`): 50 % and 99 % quantiles equal to base to all digits (benchmark 4.969e-11 / 6.360e-6, old 6.893e-11 / 6.166e-6, p100 9.785e-11 / 1.584e-5), ratio 1.000 [1.000, 1.000] (clusters resampled, 2000 draws); dE differs at all in 32 / 24 / 77 clusters.
- Final-state difference B vs base, per cluster max |dx|/r_rms: 99 % quantile 1.0e-16 / 6.4e-16 / 4.6e-15, max 6.5e-15 / 3.4e-15 / 1.7e-14; |dv|/v_rms max 2.8e-13 / 3.6e-13 / 1.6e-12. Clusters unchanged: 741 / 209 / 146.
- Two-body test (`imbh_twobody_accuracy.py`, full builds `build_full.sh plain`, secant on, modes ar and Hermite h0.1, e = 0.5 and 0.9): B equal to base in all printed digits (ar: da/a 3.484e-9 / 7.707e-10; h0.1: -1.707e-6 / -4.022e-6).
- Interrupt test (`--detect-interrupt 1`, 4 threads, as in ar_rootfind test 3; `build_full.sh int`): all four runs end normally. base model t = 2: base 40 mergers, 2960 stars; B 31 mergers, 2969 stars (earlier runs of the same setup scatter 25-38 mergers between identical builds). bse t = 1: 2999 stars for both, 0 mergers.

## Failed attempts and problems (kept on record)

- First AVX2 kernel written with intrinsics (`_mm256_mul_pd` / `_mm256_add_pd`): segfault in `generateBinaryTree` on the first benchmark cluster. Cause: for the masked lane j = i, r = 0 gives rinv = inf and 0 x inf = NaN in the products; I masked the factors, not the products. Fix: r = 1 for skipped lanes. That version also differed from the scalar arithmetic (r^2 different in 15 % of the pairs, forces up to 3.6e-13 relative) because GCC contracts the scalar expressions into FMAs differently; rewriting the kernel with GCC vector extensions and the scalar expressions made it bitwise equal to the scalar 4-lane version.
- C with `std::vector` accesses in the pair function: I suspected reloads of the vector pointers after stores to the force and the neighbour list and passed a view of raw pointers instead; no measurable change (C 3.14 s before and after). The slowdown of C's pair loop (+13 % block 2) is not explained.
- First microbenchmark looped over all 8785 lists per repetition (52 MB): memory-bound, 27-32 cycles per pair for every method. Fixed by repeating each list in a row.
- First run of the C / B check stopped at the B crash (`set -e`), so old and p100 showed all files "different" (missing). Re-run after the fix.

## Files and commands

PeTar (branch `stig/hermite-nb`): new `src/hermite_nb.hpp` (count, A), `src/hermite_nb_soa.hpp` (SoA, C pair function, B kernel, scalar 4-lane reference, export); hooks in `src/hermite_interaction.hpp` (one line per pair function for count and A; two forwarding members for C/B under `HERMITE_NB_SOA`), `src/changeover.hpp` (`getPotOff`), `src/hard_breakdown_profile.hpp` (`HBP_PAIRN`). All off by default: without the macros the code is the same as before.
SDAR copies (not applied to the SDAR repo): `reports/sdar_C_soa.diff`, `reports/sdar_B_avx2.diff` (against SDAR 9e9697a).
Test folder: `hnb_replay.cxx` (from `../hard_breakdown/hb_replay.cxx`, plus dE / E_pot per cluster and the count output), `hnb_micro.cxx`, `build_hnb.sh`, `run_hnb.sh`, `build_full.sh`, `hnb_report.py`, `reports/`.

```
tools/run.sh -- bash PeTar/test/stig/hermite_nb/build_hnb.sh count base A E AE C CA CE CAE B BE BS micro microA BSX   # and the same with .bd
tools/run.sh -- bash PeTar/test/stig/hermite_nb/run_hnb.sh cnt all count base A
for r in 1..5, s in benchmark old p100: tools/run.sh -- bash PeTar/test/stig/hermite_nb/run_hnb.sh r$r $s <20 variants>   # driver .build/hnb/rounds.sh
tools/run.sh -- bash PeTar/test/stig/hermite_nb/run_hnb.sh acc all base B BS
HNB_EXPORT_FILE=.build/hnb/export/<set>.bin tools/run.sh -- bash PeTar/test/stig/hermite_nb/run_hnb.sh exp <set> BSX
tools/run.sh -- .build/hnb/hnb.micro .build/hnb/export/<set>.bin 10
tools/run.sh -- bash PeTar/test/stig/hermite_nb/build_full.sh plain; ... build_full.sh int
python3 PeTar/test/stig/hermite_nb/hnb_report.py
```
Raw logs: `.build/hnb/log`, states `.build/hnb/out`, full builds and test outputs `.build/hnb/full` (`twobody.txt`, `int.txt`).
