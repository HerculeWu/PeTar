# Hard-step time breakdown (2026-12-04)

Measurement only. PeTar branch `stig/hard-breakdown` (from `stig/ar-accel` a81a3ab7), SDAR 9e9697a (`stig/ar-accel`, clean, not edited). Replay of the saved cluster sets of `ar_rootfind/RESULTS_sdar_multimember_2026-12-04.md` (benchmark 1280, old 576, p100 576 clusters), one thread, identical start states, 5 interleaved rounds (build order rotated per round), each dump run once per round. Timed region per cluster = `HardIntegrator::initial` + `integrateToTime` + `driftClusterCMRecordGroupCMDataAndWriteBack` (the per-cluster hard integration; PeTar's `findGroupsAndCreateArtificialParticlesOMP` runs before `drift()` and is not in the replay).

Builds (`build_hb.sh`, compile command of `.build/tsync/cmd_off.txt` without `-DOMP_PROFILE`): secant macro `AR_TIME_SYNC_SECANT` off / on, each with `-DHARD_BREAKDOWN_PROFILE` (timers) and without (overhead and bitwise check); plus `off.exact` (validation only).

## Result (shares of the timed region; medians of 5 rounds)

| block | benchmark off | benchmark on | old off | old on | p100 off | p100 on |
| --- | --- | --- | --- | --- | --- | --- |
| 1. Hermite integration | 0.159 s, 4.1 % | 0.160 s, 5.3 % | 0.094 s, 4.4 % | 0.094 s, 5.8 % | 0.133 s, 1.0 % | 0.134 s, 1.1 % |
| 2. Hermite neighbour forces | 1.814 s, 47.4 % | 1.814 s, 60.2 % | 1.107 s, 52.3 % | 1.103 s, 68.2 % | 1.494 s, 11.0 % | 1.491 s, 12.2 % |
| 3a. AR internal force | 0.012 s, 0.3 % | 0.007 s, 0.2 % | 0.006 s, 0.3 % | 0.003 s, 0.2 % | 0.076 s, 0.6 % | 0.072 s, 0.6 % |
| 3b. AR perturber force | 1.612 s, 42.1 % | 0.838 s, 27.8 % | 0.788 s, 37.2 % | 0.337 s, 20.8 % | 10.601 s, 78.3 % | 9.328 s, 76.6 % |
| 3c. AR rest | 0.143 s, 3.7 % | 0.087 s, 2.9 % | 0.061 s, 2.9 % | 0.030 s, 1.9 % | 1.163 s, 8.6 % | 1.077 s, 8.8 % |
| 4. Group creation and splitting | 0.030 s, 0.8 % | 0.030 s, 1.0 % | 0.017 s, 0.8 % | 0.017 s, 1.0 % | 0.027 s, 0.2 % | 0.027 s, 0.2 % |
| 5. Other | 0.055 s, 1.4 % | 0.080 s, 2.7 % | 0.045 s, 2.1 % | 0.035 s, 2.2 % | 0.045 s, 0.3 % | 0.044 s, 0.4 % |
| **total** | **3.823 s** | **3.016 s** | **2.118 s** | **1.619 s** | **13.544 s** | **12.168 s** |

Main points:
- AR is almost entirely the perturber force: `calcAccPert` alone is 40 % (benchmark), 36 % (old), 73 % (p100) of the hard step with the macro off. AR internal force is below 1 % everywhere; AR rest (integrator, step control, end-time root finding) is 3-9 %.
- Hermite neighbour forces are the other half on benchmark and old (47 %, 52 %; 60 %, 68 % with the macro on). Predictor, corrector and step-size selection together are only 1-6 %.
- Group creation and splitting is at most 1 %; other at most 2.7 %.
- The secant macro changes only AR (and the slow-down perturbation, which rises 1.08-1.9x because its call count rises); Hermite blocks and group handling are equal within 1 %.

Full per-set tables with bootstrap 95 % intervals for on / off, the sub-rows and counts: below and in `report_tables_2026-12-04.md` (output of `hb_report.py`).

## Per-set tables (on / off with bootstrap 95 % CI: rounds resampled independently, ratio of medians, 10,000 draws)

Share = median / sum of the block medians.

### benchmark (1280 clusters)

| block | off [s] | off share | on [s] | on share | on / off [95 % CI] |
| --- | --- | --- | --- | --- | --- |
| 1. Hermite integration (predict, correct, step size, scheduling) | 0.159 | 4.1 % | 0.160 | 5.3 % | 1.009 [1.001, 1.015] |
| 2. Hermite neighbour forces | 1.814 | 47.4 % | 1.814 | 60.2 % | 1.000 [0.999, 1.007] |
| &nbsp;&nbsp;in the Hermite step | 1.755 | 45.9 % | 1.755 | 58.2 % | 1.000 [0.999, 1.007] |
| &nbsp;&nbsp;for new or changed groups (initialisation) | 0.059 | 1.5 % | 0.059 | 2.0 % | 1.006 [1.001, 1.013] |
| 3. AR total | 1.768 | 46.2 % | 0.931 | 30.9 % | 0.527 [0.524, 0.528] |
| &nbsp;&nbsp;3a. AR internal force | 0.012 | 0.3 % | 0.007 | 0.2 % | 0.535 [0.509, 0.750] |
| &nbsp;&nbsp;3b. AR perturber force (incl. perturber prediction) | 1.612 | 42.1 % | 0.838 | 27.8 % | 0.520 [0.517, 0.521] |
| &nbsp;&nbsp;&nbsp;&nbsp;calcAccPert | 1.549 | 40.5 % | 0.742 | 24.6 % | 0.479 [0.477, 0.480] |
| &nbsp;&nbsp;&nbsp;&nbsp;slow-down perturbation (calcSlowDownPert) | 0.063 | 1.7 % | 0.095 | 3.2 % | 1.511 [1.499, 1.518] |
| &nbsp;&nbsp;3c. AR rest | 0.143 | 3.7 % | 0.087 | 2.9 % | 0.607 [0.590, 0.612] |
| 4. Group creation and splitting | 0.030 | 0.8 % | 0.030 | 1.0 % | 0.991 [0.984, 1.000] |
| 5. Other | 0.055 | 1.4 % | 0.080 | 2.7 % | 1.447 [1.439, 1.457] |
| &nbsp;&nbsp;energy check (HARD_CHECK_ENERGY) | 0.017 | 0.4 % | 0.017 | 0.6 % | 0.999 [0.989, 1.010] |
| **total** | 3.823 | 100 % | 3.016 | 100 % | 0.789 [0.786, 0.793] |

Counts (off / on): AR steps 272,769 / 121,986; Hermite steps 2,166,577 (both); pair-force calls 126,362,673 (both); AR internal-force calls 3,113,862 / 1,813,386; calcAccPert calls 2,223,814 / 1,019,091; slow-down perturbation calls 117,307 / 159,504.

### old (576)

| block | off [s] | off share | on [s] | on share | on / off [95 % CI] |
| --- | --- | --- | --- | --- | --- |
| 1. Hermite integration | 0.094 | 4.4 % | 0.094 | 5.8 % | 1.000 [0.996, 1.010] |
| 2. Hermite neighbour forces | 1.107 | 52.3 % | 1.103 | 68.2 % | 0.996 [0.990, 0.998] |
| &nbsp;&nbsp;in the Hermite step | 1.074 | 50.7 % | 1.070 | 66.1 % | 0.996 [0.990, 0.998] |
| &nbsp;&nbsp;for new or changed groups | 0.033 | 1.6 % | 0.033 | 2.0 % | 0.993 [0.990, 1.001] |
| 3. AR total | 0.854 | 40.3 % | 0.370 | 22.8 % | 0.433 [0.428, 0.435] |
| &nbsp;&nbsp;3a. AR internal force | 0.006 | 0.3 % | 0.003 | 0.2 % | 0.474 [0.426, 0.507] |
| &nbsp;&nbsp;3b. AR perturber force | 0.788 | 37.2 % | 0.337 | 20.8 % | 0.428 [0.424, 0.430] |
| &nbsp;&nbsp;&nbsp;&nbsp;calcAccPert | 0.767 | 36.2 % | 0.297 | 18.4 % | 0.388 [0.384, 0.389] |
| &nbsp;&nbsp;&nbsp;&nbsp;slow-down perturbation | 0.021 | 1.0 % | 0.040 | 2.5 % | 1.920 [1.916, 1.939] |
| &nbsp;&nbsp;3c. AR rest | 0.061 | 2.9 % | 0.030 | 1.9 % | 0.490 [0.487, 0.502] |
| 4. Group creation and splitting | 0.017 | 0.8 % | 0.017 | 1.0 % | 0.989 [0.979, 0.991] |
| 5. Other | 0.045 | 2.1 % | 0.035 | 2.2 % | 0.765 [0.755, 0.773] |
| &nbsp;&nbsp;energy check | 0.009 | 0.4 % | 0.009 | 0.6 % | 0.999 [0.985, 1.001] |
| **total** | 2.118 | 100 % | 1.619 | 100 % | 0.764 [0.760, 0.766] |

Counts (off / on): AR steps 130,352 / 50,967; Hermite steps 1,179,515; pair-force calls 76,951,435; AR internal-force calls 1,283,691 / 581,558; calcAccPert calls 1,046,670 / 412,507; slow-down perturbation calls 29,867 / 53,331.

### p100 (576)

| block | off [s] | off share | on [s] | on share | on / off [95 % CI] |
| --- | --- | --- | --- | --- | --- |
| 1. Hermite integration | 0.133 | 1.0 % | 0.134 | 1.1 % | 1.009 [0.987, 1.023] |
| 2. Hermite neighbour forces | 1.494 | 11.0 % | 1.491 | 12.2 % | 0.997 [0.991, 1.003] |
| &nbsp;&nbsp;in the Hermite step | 1.454 | 10.7 % | 1.450 | 11.9 % | 0.997 [0.991, 1.002] |
| &nbsp;&nbsp;for new or changed groups | 0.040 | 0.3 % | 0.040 | 0.3 % | 1.001 [0.990, 1.007] |
| 3. AR total | 11.837 | 87.4 % | 10.476 | 86.1 % | 0.885 [0.883, 0.887] |
| &nbsp;&nbsp;3a. AR internal force | 0.076 | 0.6 % | 0.072 | 0.6 % | 0.950 [0.915, 0.977] |
| &nbsp;&nbsp;3b. AR perturber force | 10.601 | 78.3 % | 9.328 | 76.6 % | 0.880 [0.878, 0.882] |
| &nbsp;&nbsp;&nbsp;&nbsp;calcAccPert | 9.943 | 73.4 % | 8.618 | 70.8 % | 0.867 [0.865, 0.869] |
| &nbsp;&nbsp;&nbsp;&nbsp;slow-down perturbation | 0.658 | 4.9 % | 0.711 | 5.8 % | 1.081 [1.075, 1.083] |
| &nbsp;&nbsp;3c. AR rest | 1.163 | 8.6 % | 1.077 | 8.8 % | 0.926 [0.921, 0.930] |
| 4. Group creation and splitting | 0.027 | 0.2 % | 0.027 | 0.2 % | 0.999 [0.973, 1.065] |
| 5. Other | 0.045 | 0.3 % | 0.044 | 0.4 % | 0.980 [0.966, 0.996] |
| &nbsp;&nbsp;energy check | 0.011 | 0.1 % | 0.011 | 0.1 % | 0.996 [0.969, 1.006] |
| **total** | 13.544 | 100 % | 12.168 | 100 % | 0.898 [0.896, 0.902] |

Counts (off / on): AR steps 702,807 / 542,303; Hermite steps 1,421,695; pair-force calls 103,373,229; AR internal-force calls 26,165,196 / 24,353,610; calcAccPert calls 6,068,593 / 4,791,902; slow-down perturbation calls 1,781,814 / 1,835,448.

## What each block contains (hooks)

| block | where | what is inside |
| --- | --- | --- |
| 1 | `hard.hpp`: `integrateSingleOneStepAct`, `sortDtAndSelectActParticle` | prediction, group resolve check and write back of resolved members, corrector, step-size selection, time-list update, sorting; minus the pair forces inside |
| 2 | `hermite_interaction.hpp`: the 6 `calcAccJerkPair*` functions and `calcR2Pair` | pair loops of `calcAccJerkNBList` incl. neighbour-list update; split by context: Hermite step, or force initialisation of new/changed particles (`initialIntegration`, `integrateToTimeList` in `adjustGroups`) |
| 3a | `ar_interaction.hpp`: `calcInnerAccPotAndGTKickInvTwo`, `calcInnerAccPotAndGTKickInv` | member-member force |
| 3b | `ar_interaction.hpp`: `calcAccPert`, `calcSlowDownPert`, `calcSlowDownPertOne` | perturber prediction and perturber force on members; perturbation for the slow-down factor (also predicts perturbers) |
| 3c | `hard.hpp`: `integrateGroupsOneStep`, `sym_int.integrateToTime`, minus 3a and 3b | SDAR integrator: drift/kick, step control, end-time root finding (secant or original), slow-down update, binary tree updates, interrupt checks |
| 4 | `hard.hpp`: `adjustGroups` + c.m. changeover loop + `initialIntegration` after it; group setup in `initial` | finding new groups and breaks (`checkBreak`, `checkNewGroup`), splitting/merging, building AR systems (binary tree, slow-down), changeover update, initialisation; minus the forces inside (those go to 2 and 3) |
| 5 | everything else in the timed region | `initialSystemSingle`, memory reservation, c.m. frame shift, write back, `modifySingleParticles`, energy check (`HARD_CHECK_ENERGY`, shown as a sub-row) |

AR forces called during group initialisation (context grp) are counted in block 3 (about 1 ms per set).

## Could not be separated without SDAR edits

- Block 1 is one number: predict, correct and step-size selection all run inside SDAR's `integrateSingleOneStepAct` with no PeTar call between them.
- Block 3c is one number: root finding / step control and the rest of the AR integrator have no PeTar call between them (the end-time synchronisation counters exist, but no timing hook).
- Block 4 is one number: finding groups, splitting and building AR systems run inside SDAR's `adjustGroups` (one call); only the c.m. changeover update loop is in PeTar, and it is inside the same scope.

## Method and accuracy

- Timers: `src/hard_breakdown_profile.hpp`, active only with `-DHARD_BREAKDOWN_PROFILE`. Per-thread rdtsc accumulators with exclusive-time accounting: the time between two hook events goes to the scope on top of a stack, so the categories sum exactly to the timed region (sum / steady_clock wall = 1.0000 in all 30 runs).
- Block 2 (pair loops are in SDAR with no PeTar call at their end): a force phase opens at the first pair call, rdtsc is read only when the i particle changes; at the next hook event the force time = (start of the last i - phase start) + (pairs of the last i) x (mean cycles per pair so far). The estimated tail is about 10 % of block 2. Validation build `off.exact` (rdtsc at every pair, same runs): estimated vs exact tail 1.001 / 0.981 / 0.961 (benchmark / old / p100), i.e. block 2 is off by +0.01 / -0.18 / -0.42 % of itself. 15-17 % of the phases hit the cap (estimate larger than elapsed time); the totals above include that.
- Block 3a (26 M calls of about 8 cycles in p100): only every 16th call is timed; the untimed calls are estimated as calls x (mean timed cycles - rdtsc floor of 15 cycles) and moved from the enclosing block (3c). Without the floor subtraction, 3a would be at most 0.027 / 0.011 / 0.195 s (off), i.e. at most +0.4 / +0.2 / +0.9 percentage points taken from 3c. The first version timed every call and cost 3 % in p100 (see below).
- "Other" on benchmark rises from 0.055 to 0.080 s with the macro on, and falls on old (0.045 to 0.035 s); it is about 20 µs per cluster in setup, memory reservation and write back. I did not investigate it (likely allocation and cache state, not AR code: AR scopes do not reach into block 5).

## Timer overhead (hard wall, timers on vs off, median of 5)

| dump set | secant | timers off [s] [min, max] | timers on [s] [min, max] | on / off [95 % CI] | overhead |
| --- | --- | --- | --- | --- | --- |
| benchmark | off | 3.835 [3.831, 3.852] | 3.823 [3.819, 3.835] | 0.9969 [0.9925, 1.0000] | -0.31 % |
| benchmark | on | 3.033 [3.023, 3.038] | 3.016 [3.010, 3.031] | 0.9944 [0.9924, 1.0003] | -0.56 % |
| old | off | 2.126 [2.123, 2.132] | 2.118 [2.115, 2.128] | 0.9963 [0.9928, 1.0013] | -0.37 % |
| old | on | 1.639 [1.637, 1.643] | 1.619 [1.617, 1.620] | 0.9880 [0.9846, 0.9893] | -1.20 % |
| p100 | off | 13.397 [13.378, 13.404] | 13.544 [13.516, 13.565] | 1.0109 [1.0088, 1.0125] | +1.09 % |
| p100 | on | 12.063 [12.053, 12.088] | 12.168 [12.141, 12.197] | 1.0087 [1.0059, 1.0111] | +0.87 % |

All below the 2 % limit, so no count-based fallback was needed. Negative values are code-layout effects (the timers-off build differs only in code placement). The timers-off build is identical to a build from the unmodified sources (a81a3ab7): same binary, `cmp` equal (the hooks expand to nothing).

## Bitwise check

Final states (id, m, x, v of every particle after the hard step) of all 5 rounds, timers on and off, compared with round 1 timers off: 0 differing files out of 1280 / 576 / 576 per run, for both secant settings (10 runs each). The timers do not change results.

## Failed attempts (kept on record)

- First version: per-pair hook with TLS state and several counters, every AR force call timed. Overhead +5.5 % on old (2.25 vs 2.13 s). Diagnostic builds: the pair hook cost about 4 %, AR scopes about 1 %. Fix: zero-initialised `inline thread_local` state, pair fast path = one compare + one increment (slow path out of line). Overhead on old then about 0.6 %.
- Second version (rounds 1-2 run, logs in `.build/hbd/v1`): p100 overhead +2.8-3.4 % (13.82 / 13.79 vs 13.43 / 13.41 s), from 26 M timed calls of the AR internal force. Fix: timing every 16th call (above). Those two rounds were discarded; all 5 rounds above use the final binaries.
- The first machine-code check script put the original headers before `./src` in the include path; `hermite_information.hpp` then included the modified `hermite_interaction.hpp` from `./src` (redefinition error). Fixed by copying all of `src` with the three original files.

## Files and commands

New: `src/hard_breakdown_profile.hpp`; hooks in `src/hard.hpp`, `src/hermite_interaction.hpp`, `src/ar_interaction.hpp`. Test folder: `hb_replay.cxx`, `build_hb.sh`, `run_hb.sh`, `hb_report.py`, `report_tables_2026-12-04.md`. Raw logs: `.build/hbd/log`, states `.build/hbd/out`, cores log `.build/hbd/cores.log` (busiest thread on cores 0-3 before any run: 10.6 % chrome, none near 100 %).

```
tools/run.sh -- bash PeTar/test/stig/hard_breakdown/build_hb.sh
for r in 1 2 3 4 5; do tools/run.sh -- bash PeTar/test/stig/hard_breakdown/run_hb.sh round $r; done
tools/run.sh -- bash PeTar/test/stig/hard_breakdown/run_hb.sh exact
python3 PeTar/test/stig/hard_breakdown/hb_report.py
```
