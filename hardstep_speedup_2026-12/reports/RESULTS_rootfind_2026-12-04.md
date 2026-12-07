# Root finding for the AR end time: replay test (2026-12-04)

Measurement only. Approved by the user on 2026-12-04 (replay test, to decide whether an SDAR change is worth proposing). SDAR, FDPS and the other repos are unchanged. Only how the next trial ds is picked while AR approaches the end time differs between variants. These stay the same: the end-time condition (`time_error_max` = 1.11e-16, absolute), the energy-error ds control, the 6th-order integrator (-6), slow-down and interrupts. Full tables are in `reports/report_2026-12-04.txt`.

## Main results

1. **All variants hit the end time in 100 % of the calls**: every real, synthetic, drift and cluster call. No variant ever needed a bisection fallback or failed to converge.
2. **V2 (first guess, then secant) cuts the trials per 2-member call from 13.5 to 3.1** on real calls (old and new seed). Force evaluations drop the same way, from 104 to 24 at the median. The worst case falls from 24-25 to 6-10. V1 (fixing the two defects only) gives 6.3-6.5. V3 (cubic fit) gives 3.4-3.5, so it is worse than V2.
3. **Speed** (one thread, real calls, median of 3 runs, time inside `integrateToTime`): V0 2.678 s, V1 1.311 s (0.49), **V2 0.722 s (0.27)**, V3 0.795 s (0.30). Run to run the times vary by at most 1 %.
4. **Whole hard step on saved IMBH cluster states** (Hermite + AR, all member counts): V2 needs 26 %, 28 % and 13 % less hard-step time on the three dump sets. 3-4 member calls go from 11-13 trials to 3 at the median. Their long calls (hundreds of regular steps) do not change.
5. **Energy error is not worse.** Per call, |dE|/|E_pot| is 4.7e-16 for V2 against 6.2e-16 for V0 at the median, and the 99 % points are of the same order (7e-14 against 4e-14). V2's maximum is the same as V0's or lower.
6. **Position accuracy per call is somewhat lower, but stays within the accuracy that SDAR's ds is designed for.** V0 is more accurate than its ds would give, only because it crosses the interval in about 5 small accepted steps. V2 takes the regular ds or the remaining time, whichever is smaller, so often one step per call. Against a high-accuracy reference, the relative-orbit position difference (real calls, old) is: median 2.7e-15 (V0) and 2.0e-13 (V2); 99 % 4.2e-11 and 7.6e-11; maximum 8.1e-7 for both. V2's median difference matches the one-step error measured in ar_cost_diag M2 (2e-13).
7. **Drift over 1000 calls (e = 0.91)**: energy and semi-major axis drift are smaller with V2 (|da/a| median 2.5e-14 against 4.9e-14). The orbital phase error against the exact Kepler orbit is about 3 times larger: position 3.4e-12 against 1.2e-12 at the median, 3.8e-11 against 1.3e-11 at the maximum.

So the answer to "is it worth proposing a real SDAR change": **yes, V2.** It cuts AR end-time cost by about 4 times on 2-member calls and hard-step time by 13-28 % on IMBH cluster states. It keeps the stop condition and the energy error. The cost is per-call position errors at the level of a single regular step (about 1e-13 typical, at most the same as now).

## Variants

| | choice of ds in the end-time phase |
| --- | --- |
| V0 | original SDAR (unmodified headers, `rf_replay.orig`, `crf_replay.orig`) |
| V1 | the two defects of ticket 12 fixed: `i==0` branch uses intervals `(t_end - t_start)/(t_k - t_start)`; after an accepted short step in the synchronisation phase, the next ds is `ds * dt_end/dt` (only when `dt > 0`) |
| V2 | aiming phase entered when `ds/gt_drift_inv_ >= t_end - t` or at the first pass of t_end. From each new state the first guess is `ds0 = (t_end - t) * gt_drift_inv_`. (Under AR_TTL both drift loops use `dt = ds_k/gt_drift_inv_`.) After a pass: secant on f(ds) = t(ds) - t_end, first with the start point (0, t_start - t_end), then with the last two passing trials from the same start. Bracket (0, smallest passing ds); bisection if the secant leaves it. Short steps are accepted, passing ones restored. ds is capped by the regular (energy-controlled) ds; an energy rejection lowers the cap |
| V3 | as V2, but after a pass a cubic t(s) through 4 of the 9 points (start + 8 sorted sub-step points, s = sorted cumsum c_k x ds), inverted by safeguarded Newton; fallback to the V2 secant if the samples are not monotone or the root leaves the bracket |

The same rule applies to 3-4 member groups: aiming starts only when the remaining interval is shorter than the regular step would cover; regular steps are unchanged.

## Setup

| | |
| --- | --- |
| PeTar | `stig/ar-accel` 16021211 + this folder (new files only) |
| SDAR | `stig/ar-accel` 910183f, read-only. The diagnostic copy `symplectic_integrator.h` (diff in `reports/symplectic_integrator.diff`) replaces `AR/symplectic_integrator.h` in an export `.build/rootfind/sdar` |
| FDPS | 6fedb4b |
| Build | the compile flags of `build/petar.omp.avx2.off` (O3, AVX2, AR_TTL, AR_SLOWDOWN_TREE, SOFT_PERT, ...); `build.sh` |
| AR parameters | `input.par.hard` of the IMBH benchmark (`.build/tradeoff/dump_all`): time_error_max 1.11e-16, energy_error_relative_max 1e-8, -6 coefficients, 8 force evaluations per step. Both seeds have the same tree step (2^-9) |
| Force | PeTar's own `ARInteraction` (perturber prediction, changeover, c.m. term, soft tidal tensor) on rebuilt perturber lists; real `TimeTransformedSymplecticIntegrator`; `calcDsAndStepOption` before every call as in Hermite |
| Reference | V0 with `ds_scale` x 1/256: 40-50 regular steps per real call at the median. (A first try with 1/8 did not change the steps, see "Failed attempts") |
| Threads, cores | one thread inside `tools/run.sh`. Before each batch, cores 0-3 were busiest with chrome at 15-16 % of one core (otherwise below 3 %). The timing rounds agree within 1 %, so I did not stop |

### Checks

- **Copy at V0 = unmodified SDAR, bit for bit**: all physical columns of 29,387 real calls are identical. So are the final states and AR step counts of all 2432 cluster dumps.
- **Replay = recorded run**: steps per call 13.515 against the recorded 13.511 (old) and 13.290 against 13.282 (new). The step count is equal in 69-71 % of the calls. The relative-orbit end state differs from the recorded one by 7e-16 at the median and 2e-10 at the maximum (old). The replay builds each call fresh, so binary-tree orbit values and `gt_drift_inv_` start from the current state, not the run's history. V0's categories reproduce the ticket 12 trace: 4.76 accepted short and 7.75 rejected passes per call.
- Slow-down factor 1 in every replayed call, as in the recording.

## Samples

| Set | Calls |
| --- | --- |
| Old real calls (`arcnt_t4.run1`, every 8th 2-member call) | 16,783 recorded, 16,746 replayed (37 with group perturbers skipped) |
| New seed 20261120 | 12,702 recorded, 12,641 replayed |
| 3-4 member calls | **not recorded per call** (ar_cost_diag M3 kept no full states). I used cluster-dump replays instead: 1280 + 576 + 576 dumps with 6,340 3-member, 681 4-member and 61 5-member calls (plus 42,226 2-member) |
| Synthetic (isolated IMBH 150 m* + star 1e-4, G = 1; calls placed inside a tree step) | 2000 each: (1) e = 0.99, call within ±1.5 L of pericentre, L = 2^-20..2^-12; (2) unbound flybys e = 1.001-3, q = 1e-4..2e-3; (3) kappa 0.3-3; (4) kappa 1e-6..1e-3 |
| Drift | 64 configurations, e = 0.91, a = 0.00535, 1000 consecutive calls of 2^-16. The group is re-created every 128 calls, as at each tree step. Exact = analytic Kepler orbit |

kappa = dt x max(|v|/|r|, sqrt(G M/r^3)) of the pair at call start.

## 1. End time, fallbacks, worst case

| set | V0 | V1 | V2 | V3 |
| --- | --- | --- | --- | --- |
| hit (all sets) | 100 % | 100 % | 100 % | 100 % |
| bisections (all sets) | - | - | 0 | 0 |
| fit fallbacks | - | - | - | 8 (e = 0.99 set), 0 elsewhere |
| worst trials, real old / new | 24 / 25 | 19 / 25 | 10 / 6 | 10 / 10 |
| worst trials, e = 0.99 / kappa > 0.3 / small kappa | 26 / 26 / 23 | 24 / 26 / 17 | 13 / 21 / 3 | 19 / 25 / 4 |

## 2. Trials and force evaluations per call

Real 2-member calls; force evaluations = 8 x trials.

| | V0 | V1 | V2 | V3 |
| --- | --- | --- | --- | --- |
| old: trials 50/90/99/max | 13 / 18 / 20 / 24 | 6 / 9 / 12 / 19 | **3 / 4 / 4 / 10** | 3 / 5 / 7 / 10 |
| old: mean | 13.51 | 6.26 | **3.08** | 3.36 |
| new: trials 50/90/99/max | 13 / 17 / 20 / 25 | 6 / 9 / 12 / 25 | **3 / 4 / 4 / 6** | 3 / 5 / 7 / 10 |
| new: mean | 13.29 | 6.48 | **3.08** | 3.49 |
| old: accepted short / rejected pass / final | 4.76 / 7.75 / 1 | 3.43 / 1.82 / 1 | 1.85 / 0.23 / 1 | 1.69 / 0.67 / 1 |

Mean trials by kappa (old; new is alike):

| kappa | calls | V0 | V1 | V2 | V3 |
| --- | --- | --- | --- | --- | --- |
| < 0.01 | 3857 | 13.58 | 5.59 | 2.82 | 3.01 |
| 0.01-0.05 | 9777 | 13.34 | 6.34 | 3.05 | 3.36 |
| 0.05-0.1 | 1843 | 13.96 | 6.63 | 3.32 | 3.62 |
| 0.1-0.3 | 1168 | 14.00 | 6.99 | 3.67 | 4.00 |
| > 0.3 | 101 | 14.41 | 7.84 | 4.37 | 4.45 |

Synthetic, mean trials: e = 0.99: 14.8 / 11.6 / 6.5 / 7.5; flybys: 49.4 / 46.5 / 42.2 / 42.9 (dominated by regular steps; below kappa 0.1, V2 needs 0.16-0.33 of V0's trials); kappa 0.3-3: 15.6 / 10.4 / 6.4 / 7.6; small kappa: 11.6 / 4.7 / 2.1 / 2.1.

Cluster dumps, mean trials per call (2 / 3 / 4 members):

| dumps | V0 | V1 | V2 | V3 |
| --- | --- | --- | --- | --- |
| old 1280 | 13.2 / 50.4 / 10.0 | 6.5 / 46.3 / 6.0 | 3.1 / 42.3 / 3.7 | 3.5 / 43.1 / 3.7 |
| benchmark 576 | 13.6 / 11.2 / 104.7 | 6.3 / 8.3 / 105.1 | 3.2 / 3.4 / 99.7 | 3.5 / 4.8 / 100.7 |
| costly 576 | 12.7 / 39.0 / 352.9 | 6.5 / 35.5 / 348.7 | 3.1 / 31.3 / 345.3 | 3.5 / 32.1 / 345.8 |

Median trials of 3-member calls: 11-13 (V0), 3 (V2). The heavy tail (hundreds of steps) consists of regular steps and is untouched.

## 3. Accuracy

Real calls, old (new is alike; see report). Relative differences of the relative orbit at the end of the call.

| | abs(dE)/abs(E_pot) 50/90/99/max | position vs V0 50/99/max | position vs ref 50/90/99/max | velocity vs ref 50/99/max |
| --- | --- | --- | --- | --- |
| V0 | 6.2e-16 / 1.8e-15 / 4.3e-14 / 3.2e-9 | 0 | 2.7e-15 / 3.4e-13 / 4.2e-11 / 8.1e-7 | 2.6e-15 / 2.2e-11 / 4.1e-7 |
| V1 | 5.4e-16 / 1.5e-15 / 4.3e-14 / 3.2e-9 | 1.5e-13 / 4.3e-12 / 3.2e-10 | 1.8e-13 / 7.6e-13 / 4.8e-11 / 8.1e-7 | 1.1e-13 / 2.5e-11 / 4.1e-7 |
| V2 | 4.7e-16 / 1.5e-15 / 6.9e-14 / 3.2e-9 | 1.8e-13 / 3.3e-11 / 6.1e-7 | 2.0e-13 / 1.1e-12 / 7.6e-11 / 8.1e-7 | 1.2e-13 / 4.1e-11 / 4.1e-7 |
| V3 | 4.4e-16 / 1.4e-15 / 6.9e-14 / 3.2e-9 | 1.8e-13 / 3.3e-11 / 6.1e-7 | 1.9e-13 / 1.0e-12 / 7.6e-11 / 8.1e-7 | 1.2e-13 / 4.1e-11 / 4.1e-7 |

- On the new seed, V2's energy maximum is lower than V0's (4.9e-11 against 3.9e-10). Its position maximum against the reference is also lower (5.2e-8 against 3.1e-7).
- By kappa: below 0.1, the 99 % position differences against the reference are about 1e-12 for every variant. At 0.1-0.3 they are 2.1e-10 (V0) and 2.9e-10 (V2). Above 0.3, V2 is closer to the reference (8.6e-8 against 6.4e-7).
- Synthetic e = 0.99: there the AR itself differs from the reference by 2e-7 to 1e-5 (V0). V2 is slightly closer to the reference at every quantile. The other synthetic sets show the same picture as the real calls.
- The reference has larger energy errors at the median (1.3e-15), because it takes about 4 times more steps and so accumulates more round-off.

Drift (64 configurations, 50 / 90 / max):

| | trials/call | abs(da/a) | abs(de) | position vs exact | velocity vs exact |
| --- | --- | --- | --- | --- | --- |
| V0 | 12.36 | 4.9e-14 / 1.7e-13 / 2.9e-13 | 5.3e-15 / 1.4e-14 / 2.4e-14 | 1.2e-12 / 3.5e-12 / 1.3e-11 | 4.0e-12 / 5.8e-12 / 9.4e-12 |
| V1 | 6.20 | 5.2e-14 / 1.2e-13 / 2.3e-13 | 4.0e-15 / 9.7e-15 / 1.9e-14 | 1.1e-12 / 3.6e-12 / 1.3e-11 | 4.1e-12 / 5.9e-12 / 9.5e-12 |
| V2 | 2.95 | 2.5e-14 / 9.3e-14 / 1.9e-13 | 2.6e-15 / 7.0e-15 / 1.4e-14 | 3.4e-12 / 1.0e-11 / 3.8e-11 | 1.2e-11 / 1.7e-11 / 2.7e-11 |
| V3 | 3.54 | 4.2e-14 / 9.2e-14 / 1.4e-13 | 3.7e-15 / 9.3e-15 / 1.3e-14 | 3.4e-12 / 1.0e-11 / 3.8e-11 | 1.2e-11 / 1.7e-11 / 2.7e-11 |
| ref | 18.04 | 1.7e-13 / 4.8e-13 / 7.2e-13 | 1.6e-14 / 5.0e-14 / 6.4e-14 | 2.2e-13 / 7.4e-13 / 4.2e-12 | 4.9e-13 / 1.9e-12 / 4.4e-12 |

dE/E equals da/a here. The tree-step end-time misses add up to at most 9e-16 in time.

Cluster dumps: final positions differ from V0 by at most 1e-11 (old), 7e-11 (benchmark) and 2.8e-10 (costly). Hermite step counts and the summed hard-step energy errors are identical to 4 digits in all variants.

## 4. Speed

Single thread. Time inside `integrateToTime`, median of 3 rounds, variants interleaved. Process wall times are in brackets.

| | old calls [s] | new calls [s] | sum | vs V0 |
| --- | --- | --- | --- | --- |
| V0 (unmodified) | 1.460 (1.69) | 1.218 (1.40) | 2.678 | 1.000 |
| V1 | 0.699 (0.91) | 0.612 (0.79) | 1.311 | 0.490 |
| V2 | 0.392 (0.60) | 0.329 (0.51) | 0.722 | **0.269** |
| V3 | 0.424 (0.64) | 0.371 (0.54) | 0.795 | 0.297 |

Hard step on cluster dumps (sum over dumps of the fastest of 3 repeats):

| dumps | V0 unmodified | V1 | V2 | V3 |
| --- | --- | --- | --- | --- |
| old 1280 | 3.809 s | 3.117 (0.82) | **2.803 (0.74)** | 2.839 (0.75) |
| benchmark 576 | 2.092 s | 1.681 (0.80) | **1.500 (0.72)** | 1.519 (0.73) |
| costly 576 | 13.247 s | 12.196 (0.92) | **11.497 (0.87)** | 11.642 (0.88) |

AR steps in these dumps fall to 0.35, 0.25 and 0.71 of V0. The costly set is dominated by long 3-5 member calls made of regular steps.

**FLOP proxy** = force evaluations x pair interactions (2 x n_perturbers + 1 per evaluation for 2-member calls). Relative to V0: old 1 / 0.463 / **0.228** / 0.249; new 1 / 0.488 / **0.232** / 0.263. I estimated the FLOPs per pair from the source, not from objdump. The perturber loop costs about 36 flops per member-perturber pair (dr, r^2, sqrt, changeover polynomial, G m/r^3 times k, 3 accumulations). The prediction costs about 20 per perturber, shared by both members. Together that is about 45 flops per pair. The kernel is the same in all variants, so the ratio is what matters. The measured time ratio (0.27) is close to the proxy (0.23). The rest is per-call overhead that does not change.

## Why V3 is worse than V2

Likely reason (not measured separately): the sub-step points of one symplectic step (the Yoshida composition has negative drift coefficients) do not lie exactly on the curve t(ds') of full steps from the same start. A cubic through them then cannot predict the full-step end time to the needed 1e-12 relative precision, so its aim lands on the far side of t_end more often: 0.67-0.92 rejected passes per call against 0.23-0.30 for V2. The secant uses true full-step end times.

## Failed attempts and corrections

- The first reference used `ds_scale` x 1/8. It took no more steps than V0, because ds already exceeds the call interval in most calls, so every step is an end-time trial. Replaced by 1/256 (about 51 trials per call); the 1/8 output was overwritten.
- The first byte-wise comparison of V0 output files failed only because of the timing and counter columns, which differ by construction. The comparison now uses the physical columns only, and those are identical.
- The first drift version summed the end-time misses of every call; only the misses at tree-step boundaries are lost. Corrected before the runs.

## What was not done

- **3-4 member call states were not recorded per call**, so there is no per-call replay with a reference for them. The cluster-dump replays cover them inside the real hard step, but without a high-accuracy reference per call.
- No timing in the full PeTar run (t = 18). By the earlier results its wall time would not judge this anyway, since one changed bit moves it between 41 and 235 s.
- No FLOP count from objdump; the per-pair figure is a source estimate.
- No time-reversibility test or hierarchical-triple test with an exact solution (named as acceptance tests in ticket 12).
- Synthetic sets have no perturbers. Perturbers are covered by the real calls.
- V2's first guess uses `gt_drift_inv_` at the step start. A guess from the last step's ds/dt ratio might save a further trial; not tried.

## Commands

```sh
# from the workspace root
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/build.sh
tools/run.sh -- .build/rootfind/rf_replay params .build/tradeoff/dump_all/input.par.hard
for p in real synth drift cluster; do tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_all.sh $p; done
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_all.sh timing > .build/rootfind/out/timing.txt 2>&1
python3 PeTar/test/stig/ar_rootfind/rf_report.py > PeTar/test/stig/ar_rootfind/reports/report_2026-12-04.txt
```

Files: `symplectic_integrator.h` (diagnostic copy, variant switch through `rf_hook.h`), `rf_replay.cxx` (per-call replay: real, synthetic, drift), `crf_replay.cxx` (cluster-dump replay), `rf_report.py`. Raw output is only on this machine, in `.build/rootfind/out/`.
