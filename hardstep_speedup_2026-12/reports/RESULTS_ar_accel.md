# Perturber tensor for AR: results (2026-12-03 and 04)

## Main results

1. **New baseline:** the results equal the old OpenMP build bit for bit. The speed is the same (IMBH 41.5 s, twin 4.0 s).
2. **The tensor is correct within its limits.** On 14,690 recorded calls, |dE|/|E_pot| is below 1e-8 in all of them (worst 4.5e-9).
3. **The gain is small.** From identical cluster states it is 4 to 5 % faster on benchmark clusters, 1 % on costly ones, 0.5 % on older ones. In t = 1 runs: hard step 8.5 % faster, AR 22 % faster (the two versions follow different orbits).
4. **The t = 18 wall time of the IMBH run cannot judge this change.** Moving one star by 1e-12 or 1e-9 of its position moves the *baseline* between 41 and 235 s.
5. **In those runs the tensor shows no speed-up:** median 191 s against 157 s for 7 starts each, with large overlap.
6. **It slows down clusters with few perturbers** (15 to 50 % in some merger-run clusters).
7. **The energy error is not measurably worse.** A huge energy jump in one merger run also occurs in the direct method.

## Words

- **Direct**: the old sum over single perturbers. **Tensor**: one 3rd-order tidal tensor per member, built at both ends of an interval, linear in time.
- **Residual check**: tensor against direct at the first use of an interval (limit 3e-8).
- **Dump**: a saved hard-step cluster state, replayed with one thread.

## Setup

| | |
| --- | --- |
| SDAR | `stig/ar-accel` = f176374 + cherry-picks: 4b3bbce (a480e0b), 910183f (cab697a). No hook. |
| PeTar | `stig/ar-accel` = bbaf4b1f + 47102e38 (test files, ChangeOver getNorm/getCoff) + the tensor commit |
| Build | `CXXFLAGS=-DOMP_PROFILE ./configure --with-mpi=no --with-interrupt=off [--enable-ar-pert-tensor]` |
| Runs | through `tools/run.sh`, 4 cores, t_end = 18, 3 runs, unless stated |
| Cores | checked before each benchmark run (`.build/araccel/cores.log`); see "Problems" |

New: `src/ar_pert_tensor.hpp` (all logic), 9 lines in `ar_interaction.hpp`, 29 in `petar.hpp`, the switch in `configure.ac`, `configure`, `Makefile.in`. `configure` was edited by hand (autoconf 2.72 would rewrite the 2.71 file). Options: `--ar-tensor-budget` (1e-6; negative: direct only) and `--ar-tensor-residual` (3e-8).

## Choices that differ from the brief

| Choice | Why |
| --- | --- |
| Interval = [latest state time, earliest time + dt] over the c.m. and its perturbers, not [cm.time, cm.time + cm.dt] | In 97 to 98 % of recorded calls the c.m. time is not the call start. Perturbers change inside a c.m. step, so a tensor over it would be out of date. |
| Outside half an interval beyond its ends: direct sum | AR trial steps overshoot. |
| Tensor only for two-member groups (`AR_PERT_TENSOR_N_MAX` = 2) | The replay covers two members only. `N_MAX = 4` works but shows no clear gain. |
| Group perturbers always direct | Not covered by the replay. |
| State check: limiting perturbers and one other per evaluation, not all | Checking all made AR 20 to 25 % slower. |
| Cache per thread, not per group | No change to `ARPerturber`. |

## Step 1: tests and new baseline

| Test | Result |
| --- | --- |
| SDAR sanitizer contract | pass |
| run_cluster_stack_test.sh, 1280 dumps | pass (0 differ) |
| run_cluster_integrator_reuse_test.sh, 1280 dumps | pass (0 differ) |
| Determinism: 3 IMBH runs, 4 threads, final snapshot | identical |
| Against the old OpenMP build (34e53b84 + 858edb4), IMBH and twin | identical |

Median [min, max]:

| | IMBH (n = 3) | IMBH `--r-bin 0.4 r_in` (n = 3) | twin (n = 3) |
| --- | --- | --- | --- |
| hard-step wall [s] | 41.47 [41.45, 41.60] | 34.32 [34.27, 34.50] | 4.03 [4.01, 4.05] |
| old OpenMP [s] | 41.52 | 34.3 (2 runs) | 4.17 |
| AR share of hard step | 0.451 | 0.321 | 0.001 |
| thread utilisation | 0.297 | 0.307 | 0.943 |

AR share = AR time of dominant clusters / hard-step wall.

## Step 2: switch off

Switch off against baseline: same machine code except line numbers in assert messages (0 other instructions differ). Run-time off (budget < 0): cluster states bitwise equal to direct (1280, 576 and 576 dumps).

## Step 2: same starting states (the fair test)

| Dumps | direct wall | tensor wall | AR steps | sum of energy errors | max position difference |
| --- | --- | --- | --- | --- | --- |
| old, 1280 | 3.825 s | 3.804 s (-0.5 %) | +0.05 % | 1.853e-6, same | 1.0e-10 |
| benchmark, 576 (every 16th step to t = 18) | 2.109 s | 2.021 s (-4.2 %) | +0.1 % | 1.299e-6, same | 1.5e-10 |
| costly baseline run (one star moved), 576 | 13.267 s | 13.121 s (-1.1 %) | -0.03 % | 2.692e-6, same | 1.9e-10 |

`N_MAX = 4`: -0.1 %, -4.8 %, +1.5 %. Wall = fastest of 3 repeats per dump; differences of 1 to 2 % are near the noise.

**Why not more** (profile of the benchmark dumps): on average 10.8 perturbers per evaluation stay in the direct sum (the error rule keeps near ones out). They take about 69 % of the time of a tensor evaluation. Building takes 31 % as long as evaluating (70 % on the costly dumps). The earlier "3 times fewer pairs" counted pairs, not time.

## Step 2: accuracy

| Check | Result |
| --- | --- |
| Recorded calls through the PeTar code (2 runs, every 2nd call) | 14,690 of 14,690 below 1e-8 in dE/E_pot; worst 4.5e-9 and 3.0e-9 |
| Same, dE/E | 111 and 151 calls above 1e-8; all unbound at start |
| imbh_twobody_accuracy.py (AR, e = 0.5, 0.9) | same numbers as baseline (no perturbers near: no real test of the tensor) |
| IMBH t = 18 final Error_cum (absolute), 7 starts each | baseline median 2.9e-5 (7.0e-6 to 7.9e-5); tensor median 3.2e-5 (7.7e-6 to 1.3e-4) |

Single values at the standard start: baseline 2.934e-5, tensor 9.52e-6.

## Step 2: timing

| | baseline | tensor |
| --- | --- | --- |
| IMBH, t = 18, standard start: hard wall | 41.47 | 186.0 [186.0, 187.0] |
| same: AR share, utilisation | 0.451, 0.297 | 0.825, 0.260 |
| same: AR steps per tree step | 296 | 1412 |
| twin: hard wall | 4.03 [4.01, 4.05] | 4.07 [4.03, 4.13] |
| IMBH, t = 1: hard wall | 1.757 [1.755, 1.758] | 1.607 [1.605, 1.620] |
| IMBH, t = 1: AR time | 0.789 | 0.616 |
| IMBH, t = 1: AR time per AR step | 6.18 us | 4.51 us |

The 186 s is another star orbit (4.8 times more AR steps, a costly tight group), not a cost per step. Other starts, hard wall [s], one star moved by 1e-12 (p100, p5000) or 1e-9:

| start | baseline | tensor |
| --- | --- | --- |
| standard | 41.5 | 186 |
| p100 | 207 | 271 |
| p5000 | 41.6 | 191 |
| q300 | 235 | 134 |
| q1500 | 157 | 256 |
| q4000 | 52 | 248 |
| q7000 | 214 | 153 |

Tensor lower in 2 of 7 pairs. (p2000 gave the same run as the standard start and is not counted.) This small sample shows no speed-up and does not exclude a slow-down; the same-state test is the stronger evidence. Per-call AR cost was not measured; per AR step it is given above.

## Step 2: mergers and stellar evolution (--detect-interrupt 1)

| | off | on |
| --- | --- | --- |
| base (mergers), t = 2 Myr, 4 starts | 33, 38, 32, 25 mergers | 23, 28, 35, 32 |
| bse (stellar evolution), t = 1 Myr, 1 start | 2996 stars | 2998 stars |

All runs end normally. Mean mergers 32.0 and 29.5; scatter is large. The first ten mergers match in the standard start.

Largest final absolute Error_cum: 358 (off, p50), 587,000 (on, p50). The 587,000 arises at one merger (9.7 and 23.2 Msun). PeTar saved the cluster state before it: direct sum gives 586,650, tensor 586,652. So this is an existing energy-accounting problem, not caused by the tensor. Not looked into further.

In those small clusters the tensor is slower: e.g. 6.6 to 9.9 ms and 4.6 to 6.4 ms.

## Failed and corrected attempts

- **v1**: the tensor was given up for the whole interval if the first evaluation lay outside (AR trial steps do). 77 % of evaluations stayed direct: hard wall 48.8 s (3 runs; N_MAX = 4: 297.8 s). Kept in `.build/araccel/v1`.
- **v2**: fixed that, but checked every perturber's state at each evaluation: run-time off cost AR 20 to 25 %. Replaced by v3.
- My first reading of "steps exploded" as a bug was wrong: same-state tests show 0.05 % more steps.
- A first cluster replay failed: the dump run had no `input.par.hard` (copied from the same benchmark run with file output).
- The first replay of the huge-error state stopped because it tried to write a dump; rebuilt without HARD_DUMP.

## Problems

- **One syntax check was run outside `run.sh`** during the first baseline IMBH run. That run was replaced.
- **A desktop indexer (localsearch) showed 100 % of core 3** at the last check before a tensor run (twin runs). I did not stop; the twin run has 4.13 s against 4.03 and 4.07 s.
- A command of mine (`pkill -f`) also killed its own shell; nothing else was affected.
- The t = 18 tensor runs repeat exactly in energy and steps, but I did not compare their snapshots.

## The end-of-call check (SDAR hook, NOT implemented; needs approval)

Not supported by a need so far: the start check caught what it was meant to (worst 4.5e-9 above). `SDAR/src/AR/symplectic_integrator.h`, `integrateToTime` (about 12 lines, inside `#ifdef AR_CHECK_END_OF_CALL`):

```diff
@@ after updateSlowDownAndCorrectEnergy(true, true), before the integration loop
+            Float backup_call[bk_data_size];           // state at call start
+            backupIntData(backup_call);
+            bool redo_flag = false;
@@ last branch of the time check ("Finish"), before its break
+                    if (!redo_flag && bin_interrupt_return.status==InterruptStatus::none && n_particle==2
+                        && info.getBinaryTreeRoot().slowdown.getSlowDownFactor()==1.0
+                        && !manager->interaction.checkEndOfCall(particles.getDataAddress(), n_particle, particles.cm, perturber, time_)) {
+                        redo_flag = true;                       // once per call, direct sum this time
+                        restoreIntData(backup_call);
+                        ds[0] = ds[1] = info.ds = ds_init; ds_switch = 0; ds_backup.initial(ds_init);
+                        time_end_flag = false; n_step_end = 0; backup_flag = true;
+                        continue;
+                    }
                     break;
```
PeTar side: `checkEndOfCall` compares the tensor with the direct sum at the end state and, above the limit, makes the thread's cache use direct sum for the rest of the interval. Not worked out in the sketch: step statistics, and stab_check_time (set at the call start).
To decide: restricted to two members without slow-down so that binary tree and slow-down need not be restored.

## Commands

Scripts: `test/stig/ar_pert_tensor/` (base_runs, final, pair, big, crep, rep, diag .sh). Raw output: `.build/araccel/`, this machine only.
