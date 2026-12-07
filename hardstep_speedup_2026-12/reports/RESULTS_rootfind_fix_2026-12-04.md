# Root finding for the AR end time: accuracy fixes for V2 (replay test, 2026-12-04, second round)

Measurement only. Approved by the user on 2026-12-04 (13:10 Berlin), as a follow-up to `RESULTS_rootfind_2026-12-04.md`. SDAR, FDPS and the other repos are unchanged. Only the diagnostic copy `symplectic_integrator.h` in this folder was extended. These stay the same: the end-time condition (1.11e-16, absolute), the energy-error ds control and the integrator. Full tables are in `reports/report_fix_2026-12-04.txt`.

## Main results

1. **The "position error" of V2 in the first round is mostly a measurement artefact.** V0 and the reference stop about 1.1e-16 past t_end: 78 % of V0's calls and 96 % of the reference's are off by more than 1e-16. V2 lands within 2e-19 of t_end. Comparing end states at different times gives a position difference of |v| x 1.1e-16, which is about 2e-13 relative at the median. Compared at the same time (first-order shift v x Δt, called "aligned" below), the medians are the same: 1.3e-15 for V0 and 1.4e-15 for V2 (old calls), 1.2e-15 for both (new seed). **The real difference is only in the tail:** at 99 %, V2 is 1.7 times V0, which comes from calls with kappa > 0.05. With the raw measure of the first round, every V2-type variant stays about 70 times worse than V0 at the median, whatever n is. So criterion (2) cannot be judged with the raw measure. I judged it on the aligned measure.
2. **V2-n and V2-adaptive remove the tail.** Per-call aligned position error at 99 % against V0: V2-2 0.04 / 0.08, V2-3 0.01 / 0.02, V2-a(1e-15) 0.002 / 0.02 (eval-old / new seed). Per-call energy error at 99 %: 0.04 to 0.11 of V0. The e = 0.91 phase error of V2 (3.4 times V0 after 1e3 calls) falls to 0.01 to 0.04 of V0, and to 0.4 to 0.6 of V0 after 1e5 calls.
3. **Speed** (one thread, real calls, median of 3, time inside `integrateToTime`; V0 = 2.684 s): V2 0.269, **V2-a(1e-15) 0.313**, V2-a(1e-14) 0.295, V2-2 0.342, V2-3 0.421. Trials per call (mean): V0 13.4, V2 3.08, V2-a(1e-15) 3.60, V2-2 3.94, V2-3 4.86. Hard step on the cluster dumps against V0: V2-a(1e-15) 0.76 / 0.74 / 0.88, V2-2 0.77 / 0.75 / 0.89 (V2: 0.74 / 0.72 / 0.87).
4. **Acceptance:** with the criteria read strictly (every ratio to V0 ≤ 1), **no variant passes**. Every failure, except one in V2-a(1e-14) and the failures of V2, is a ratio between 1.01 and 1.34 whose 95 % bootstrap interval includes 1. Those quantities are at round-off level, and their scatter between configurations is larger than the difference. If such ties count as passing, **V2-a(1e-15)** (fastest) and V2-2 pass. V2-a(1e-14) fails clearly on the median of eval-old (1.06 [1.04, 1.08]). V2 fails clearly (99 % position error, e = 0.91 phase). The decision on how to read ties belongs to the user.
5. **Calibration of the adaptive rule:** C = 9.85e-6 (fit with slope 7 fixed, in log space, on calibration-half calls whose V2 error is above 1e-14). The error does not follow kappa^7: a free fit gives a slope of 3.6. So the rule works as a kappa threshold rather than as an error model. With eps = 1e-15, 73-78 % of the calls use n = 1, 12-15 % use n = 2, and 6-8 % use n > 3. n reached the cap of 16 in 21-27 calls per set.
6. **End time hit 100 %** in every set and variant: real, synthetic, cluster dumps (2-5 members), 1e5-call Kepler runs and the triple. No planned piece ever passed t_end, and no bisection was needed.

## Variants

All variants keep the V2 aim (first guess `ds0 = (t_end - t) * gt_drift_inv_`, secant with bracket, bisection fallback). They differ only in how the approach interval R is crossed. R is the remaining time when the approach starts, that is when the regular ds would reach t_end.

| | approach |
| --- | --- |
| V0 | original SDAR (unmodified headers for the timing; the copy at variant 0 is identical bit for bit) |
| V2 | one aimed step from each new state (first round) |
| V2-n (n = 2, 3) | n-1 planned pieces of ds = R x gt_drift_inv / n, recomputed with the current gt_drift_inv after each accepted piece. Then the V2 aim. If a planned piece passed t_end, the V2 logic would take over (never happened). Every ds is capped by the regular (energy-controlled) ds |
| V2-a(eps) | as V2-n, with n chosen once per approach: the smallest n with C kappa^7 / n^6 < eps, n ≤ 16, C = 9.85e-6. kappa = R x max over member pairs of max(abs(v)/abs(r), sqrt(G (m_i + m_j)/r^3)). For 2-member calls this equals the per-call kappa of the replay in every call (ratio 1.000) |

3-5 member groups use the same rule. It applies only in the approach phase; regular steps are unchanged.

Variant switch: `rf_hook.h`, `stig_rf::configure("4:n")` for V2-n and `configure("5:eps:C")` for V2-a.

## Setup

| | |
| --- | --- |
| PeTar | `stig/ar-accel` ae3caf8c + this folder |
| SDAR | `stig/ar-accel` 910183f, read-only. Diagnostic copy exported to `.build/rootfind_fix/sdar` (`build_fix.sh`) |
| AR parameters, force, reference | as in the first round: `input.par.hard` of the IMBH benchmark, PeTar's `ARInteraction`, reference = V0 with ds_scale x 1/256 |
| Checks | V0, V2, V0-unmodified and the reference reproduce the first round's output bit for bit in every physical column (old and new seed). The copy at V0 equals unmodified SDAR |
| Cores | before each batch cores 0-3 were at 1-2 % (mpstat), load below 1. One thread inside `tools/run.sh`; the timing rounds agree within 1 % |

## Samples

| set | size |
| --- | --- |
| Real 2-member calls | 16,746 old (calibration half: even index, 8373; evaluation: odd index, 8373) and 12,641 new seed (all evaluation). 98 recorded calls with group perturbers are skipped, as before |
| Cluster dumps | 1280 + 576 + 576 dumps; 2-5 member AR calls inside the real hard step |
| Synthetic | 4 x 2000 calls, as in the first round (e = 0.99 near pericentre, flybys, kappa 0.3-3, kappa 1e-6..1e-3) |
| Kepler long run | isolated IMBH (0.015) + star (1e-4), a = 0.00535 (period 0.02), e = 0.5 / 0.91 / 0.99, 1e5 consecutive calls of 2^-16, **32 configurations per e** (random phase and orientation). The group is re-created every 128 calls (tree step) and keeps its time offset, so no end-time miss is lost. Exact = analytic Kepler orbit at the elapsed time. Per-call kappa: about 0.2 at pericentre and 0.005 at apocentre for e = 0.91; the real median is 0.02 |
| Reversibility | the same orbits, 16 configurations per e: 1000 calls forward, **velocities reversed** (new group), 1000 calls, velocities reversed back; distance from the initial state |
| Hierarchical triple | IMBH 0.015 + inner binary 1e-4 + 1e-4 (a_in = 2e-4, e_in = 0.1, inner period 1.3e-3) on an outer orbit around the IMBH (a = 0.00535, e = 0.1), mutual inclination 30°. 1e4 calls of 2^-16 (about 7.6 outer and 120 inner orbits), **32 configurations** (2 seeds x 16). Inner kappa about 0.09. Reference: V0 with ds x 1/256 (1221 steps per call); V0 with ds x 1/16 shows the reference's own spread. Slow-down stayed at 1 |

## 1. Trials, force evaluations, end time

Force evaluations = 8 x trials. Real calls, 50 / 90 / 99 / max:

| | eval-old trials | mean | new trials | mean | pieces n = 1 / 2 / 3 / >3 (eval-old) |
| --- | --- | --- | --- | --- | --- |
| V0 | 13 / 18 / 20 / 22 | 13.48 | 13 / 17 / 20 / 25 | 13.29 | - |
| V2 | 3 / 4 / 4 / 10 | 3.08 | 3 / 4 / 4 / 6 | 3.08 | 1 / 0 / 0 / 0 |
| V2-2 | 4 / 4 / 5 / 10 | 3.94 | 4 / 4 / 5 / 7 | 3.93 | 0 / 1 / 0 / 0 |
| V2-3 | 5 / 5 / 6 / 10 | 4.87 | 5 / 5 / 6 / 8 | 4.85 | 0 / 0 / 1 / 0 |
| V2-a(1e-14) | 3 / 4 / 8 / 22 | 3.39 | 3 / 4 / 8 / 19 | 3.33 | 0.83 / 0.10 / 0.03 / 0.05 |
| V2-a(1e-15) | 3 / 5 / 11 / 22 | 3.65 | 3 / 5 / 10 / 19 | 3.54 | 0.73 / 0.15 / 0.05 / 0.08 |

Force evaluations 50 / 90 / 99 / max (eval-old): V0 104 / 144 / 160 / 176, V2 24 / 32 / 32 / 80, V2-2 32 / 32 / 40 / 80, V2-3 40 / 40 / 48 / 80, V2-a(1e-15) 24 / 40 / 88 / 176. The adaptive variants' worst case equals V0's worst case. Those calls have kappa > 0.3 and n up to 16.

End time hit: 100.00 % for every variant in every set. Planned pieces that passed t_end: 0. Bisections: 0.

Cluster dumps, mean trials per call, 2 / 3 / 4 members (5 members only in the costly set):

| dumps | V0 | V2 | V2-2 | V2-3 | V2-a(1e-14) | V2-a(1e-15) |
| --- | --- | --- | --- | --- | --- | --- |
| old 1280 | 13.2 / 50.4 / 10.0 | 3.1 / 42.3 / 3.7 | 3.9 / 43.1 / 4.3 | 4.8 / 44.0 / 5.0 | 3.3 / 42.8 / 3.7 | 3.5 / 43.2 / 3.7 |
| benchmark 576 | 13.6 / 11.2 / 104.7 | 3.2 / 3.4 / 99.7 | 4.0 / 4.2 / 100.6 | 5.0 / 5.1 / 101.6 | 3.4 / 4.2 / 99.7 | 3.7 / 4.6 / 99.7 |
| costly 576 | 12.7 / 39.0 / 352.9 | 3.1 / 31.3 / 345.3 | 3.9 / 32.1 / 346.2 | 4.9 / 33.1 / 347.1 | 3.3 / 31.8 / 345.7 | 3.5 / 32.2 / 345.9 |

## 2. Per-call accuracy (real calls)

Relative-orbit position difference to the reference at the end of the call. Aligned = at the same time (see main result 1); raw = the first round's measure.

| | eval-old aligned 50 / 90 / 99 % | new aligned 50 / 90 / 99 % | eval-old raw 50 / 99 % | dE/Epot eval-old 50 / 99 % | new 50 / 99 % |
| --- | --- | --- | --- | --- | --- |
| V0 | 1.3e-15 / 1.7e-14 / 4.3e-11 | 1.2e-15 / 7.9e-15 / 4.7e-12 | 2.7e-15 / 4.1e-11 | 6.2e-16 / 4.8e-14 | 6.7e-16 / 2.4e-14 |
| V2 | 1.4e-15 / 1.5e-13 / 7.6e-11 | 1.2e-15 / 1.5e-14 / 8.0e-12 | 2.0e-13 / 7.9e-11 | 4.7e-16 / 7.0e-14 | 5.0e-16 / 4.6e-14 |
| V2-2 | 1.2e-15 / 9.8e-15 / 1.8e-12 | 1.2e-15 / 6.3e-15 / 3.6e-13 | 1.9e-13 / 8.0e-12 | 4.8e-16 / 2.6e-15 | 5.2e-16 / 2.7e-15 |
| V2-3 | 1.2e-15 / 7.6e-15 / 2.6e-13 | 1.2e-15 / 5.7e-15 / 1.1e-13 | 2.0e-13 / 7.0e-12 | 5.2e-16 / 2.5e-15 | 5.6e-16 / 2.6e-15 |
| V2-a(1e-14) | 1.4e-15 / 1.2e-14 / 1.4e-13 | 1.2e-15 / 6.6e-15 / 8.9e-14 | 2.0e-13 / 6.3e-12 | 4.3e-16 / 2.0e-15 | 4.7e-16 / 2.1e-15 |
| V2-a(1e-15) | 1.3e-15 / 8.1e-15 / 8.7e-14 | 1.2e-15 / 6.0e-15 / 9.6e-14 | 1.9e-13 / 6.6e-12 | 4.5e-16 / 2.1e-15 | 4.8e-16 / 2.2e-15 |

Ratios to V0 with 95 % paired bootstrap intervals are in the report. Maximum position error: about 5e-8 for every variant on both sets, and 3.1e-7 for V0 on the new seed. **Maximum energy error per call:** on eval-old, all V2-type variants have 4.9e-10 against 5.0e-11 for V0. This is a single call (kappa 2.3, 6 trials against V0's 14). There the approach starts late with a small remaining interval, so kappa at approach start is small, n = 1 and the pieces do not apply. The second-largest value is 4.6e-11 for all variants. On the new seed it is the other way round: V0 3.9e-10, V2 and V2-a 4.9e-11, V2-2 7.2e-11. The criteria use 50 / 99 %, but the user may want to weigh this call.

Aligned error by kappa (eval-old + new, 50 / 99 %): below kappa 0.05 all variants are the same (99 % up to 3e-14 for V2 and V2-a(1e-14)). At kappa 0.1-0.3: V0 2.8e-13 / 1.2e-10, V2 9.8e-13 / 2.4e-10, V2-2 4.3e-14 / 5.3e-12, V2-3 1.7e-14 / 1.7e-12, V2-a(1e-15) 1.3e-14 / 1.2e-12.

Synthetic sets: per-call position and energy errors at 50 / 99 % are within ±30 % of V0 for every variant in every set, some above and some below. The maximum aligned position error in the small-kappa set is 2.2e-14 for V2-2, against 2.7e-15 for V0 and 6.2e-15 for V2. On e = 0.99 near pericentre, the adaptive variants need about V0's trial count (15-16, against 6.5 for V2), because kappa there is large.

## 3. Long runs

Kepler, 32 configurations, median / max over configurations. Phase = abs(mean anomaly difference) to the analytic orbit [rad].

| e | variant | trials/call | phase 1e3 | phase 1e4 | phase 1e5 | abs(dE/E) 1e5 | abs(da/a) 1e5 | abs(de) 1e5 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.5 | V0 | 12.1 | see report | | 9.8e-11 / 4.0e-10 | 3.2e-13 / 1.1e-12 | 3.2e-13 / 1.1e-12 | 1.6e-13 / 4.4e-13 |
| 0.5 | V2 = V2-a | 2.9 | 0.65 x V0 | | 9.3e-11 / 2.9e-10 | 2.1e-13 / 7.3e-13 | 2.1e-13 / 7.3e-13 | 1.2e-13 / 6.0e-13 |
| 0.5 | V2-2 | 3.8 | 0.86 x V0 | | 1.3e-10 / 3.8e-10 | 3.0e-13 / 8.4e-13 | 3.0e-13 / 8.4e-13 | 1.6e-13 / 4.9e-13 |
| 0.5 | V2-3 | 4.7 | 0.71 x V0 | | 1.1e-10 / 4.4e-10 | 3.5e-13 / 1.3e-12 | 3.5e-13 / 1.3e-12 | 1.4e-13 / 5.4e-13 |
| 0.91 | V0 | 12.3 | | | 4.8e-10 / 9.6e-10 | 6.6e-13 / 1.5e-12 | | |
| 0.91 | V2 | 3.0 | 3.44 x V0 | | 1.1e-9 / 1.7e-9 | 4.1e-13 / 1.5e-12 | | |
| 0.91 | V2-2 | 3.8 | 0.04 x V0 | | 2.0e-10 / 5.7e-10 | 4.6e-13 / 1.2e-12 | | |
| 0.91 | V2-3 | 4.7 | 0.02 x V0 | | 3.1e-10 / 8.3e-10 | 5.5e-13 / 1.8e-12 | | |
| 0.91 | V2-a(1e-14) | 3.0 | 0.01 x V0 | | 1.8e-10 / 6.2e-10 | 3.1e-13 / 1.6e-12 | | |
| 0.91 | V2-a(1e-15) | 3.1 | 0.02 x V0 | | 2.2e-10 / 7.0e-10 | 5.6e-13 / 1.4e-12 | | |
| 0.99 | V0 | 12.3 | | | 3.4e-7 / 3.5e-7 | 1.5e-12 / 6.6e-12 | | |
| 0.99 | V2 | 3.0 | 0.77 x V0 | | 2.9e-7 / 3.0e-7 | 1.3e-12 / 4.3e-12 | | |
| 0.99 | V2-2 / V2-3 / V2-a | 3.0-4.7 | 0.66-0.69 x V0 | | 2.6-2.7e-7 / 2.7-2.8e-7 | 0.7-1.8e-12 / 3.4-5.2e-12 | | |

(Medians of the phase ratio at 1e3; full values at 1e3 and 1e4 are in the report.) At e = 0.5 the per-call kappa is small, and V2-a uses n = 1 there, so it is identical to V2. At e = 0.5 every quantity is round-off dominated: the phase grows as about t^1.5, and the median ratios between variants scatter by a factor of 2 between configurations (bootstrap intervals about [0.5, 2]). In every variant the long-run energy and element errors stay at a few 1e-13 to 1e-12 after 1e5 calls.

Reversibility (velocities reversed, 16 configurations, abs(dr)/abs(r) median / max): at e = 0.5 all variants give 1.0-1.6e-13 / 4-6e-13, like V0. At e = 0.91: V0 3.2e-13 / 5.1e-12, V2 1.1e-13 / 2.5e-11, V2-2 5.9e-14 / 1.3e-12, V2-a(1e-15) 6.3e-14 / 1.0e-12. **e = 0.99: every V2-type variant is about 15-20 times less reversible than V0** (8e-11 to 1.2e-10 against 5.9e-12 at the median; maxima 4e-9 against 3e-10). More pieces do not change this. V0's many small end-time steps take nearly the same path forward and backward, so their errors cancel. In the forward run at e = 0.99, the V2-type variants are closer to the exact orbit than V0 (phase 0.77-0.87 x V0 after 1e5 calls). So this is a loss of time symmetry, not of accuracy. It is not one of the acceptance criteria.

Triple (32 configurations, median / max): after 1e4 calls, abs(dE/E) is 1.2e-13 / 4.2e-13 (V0), 1.2e-13 / 3.3e-13 (V2, V2-a), 1.2e-13 / 5.6e-13 (V2-2), 1.6e-13 / 5.0e-13 (V2-3). The differences of inner and outer elements and positions against the reference are the same for all variants, and the same as for the reference with ds/16 (inner position 1e-8, inner da/a 6-8e-11, outer da/a 1.1-1.2e-12). So they measure the reference's own spread, which grows chaotically, and they cannot separate the variants. V2-a used n = 1 in the triple, so it is identical to V2.

## 4. Speed

| | old [s] | new [s] | sum | vs V0 |
| --- | --- | --- | --- | --- |
| V0 (unmodified) | 1.464 | 1.220 | 2.684 | 1.000 |
| V2 | 0.392 | 0.330 | 0.723 | 0.269 |
| V2-2 | 0.498 | 0.420 | 0.918 | 0.342 |
| V2-3 | 0.613 | 0.516 | 1.129 | 0.421 |
| V2-a(1e-14) | 0.432 | 0.359 | 0.791 | 0.295 |
| V2-a(1e-15) | 0.460 | 0.381 | 0.841 | 0.313 |

Cluster dumps (hard step, sum of the fastest of 3 repeats, relative to V0 = 3.787 / 2.084 / 13.266 s): V2 0.742 / 0.718 / 0.868; V2-2 0.767 / 0.750 / 0.885; V2-3 0.797 / 0.778 / 0.901; V2-a(1e-14) 0.753 / 0.729 / 0.875; V2-a(1e-15) 0.756 / 0.742 / 0.881. Hermite step counts and summed hard-step energy errors are identical in all variants. Final positions differ from V0 by at most 1.9e-11 / 9.3e-11 / 9.7e-11 (V2: up to 2.8e-10).

## 5. Acceptance

Ratio of the variant's value to V0's (pass if ≤ 1). (2) uses the aligned measure on eval-old and on the new seed. (3) uses the median phase over 32 configurations at 1e3 and 1e5 calls for each e. (4) uses per-call dE at 50 / 99 %, the Kepler runs at 1e5 calls (median) and the triple at 1e4 calls (median). "tie" = the 95 % bootstrap interval includes 1.

| | (1) hit | (2) median | (2) 99 % | (3) phase | (4) energy | strict | ties allowed | time vs V0 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| V2 | yes | 1.10 [1.07, 1.13] fail / 0.99 | 1.75 / 1.70 fail | e = 0.91: 3.44 and 2.38 fail | per-call 99 %: 1.46 / 1.92 fail | fail | fail | 0.269 |
| V2-2 | yes | 0.96 / 0.97 | 0.04 / 0.08 | e = 0.5, 1e5: 1.34 [0.60, 2.40] tie; rest ≤ 0.86 | triple 1.04 [0.70, 2.27] tie; rest ≤ 0.94 | fail | **pass** | 0.342 |
| V2-3 | yes | 0.95 / 0.97 | 0.01 / 0.02 | e = 0.5, 1e5: 1.14 tie | Kepler e = 0.5: 1.09 tie; triple 1.32 tie | fail | pass | 0.421 |
| V2-a(1e-14) | yes | **1.06 [1.04, 1.08] fail** / 0.96 | 0.002 / 0.02 | all ≤ 0.96 | Kepler e = 0.99: 1.19 tie; triple 1.03 tie | fail | fail | 0.295 |
| V2-a(1e-15) | yes | 1.01 [0.99, 1.03] tie / 0.96 | 0.002 / 0.02 | all ≤ 0.96 | triple 1.03 [0.65, 2.15] tie; rest ≤ 0.96 | fail | **pass** | **0.313** |

**Fastest passing variant (ties allowed): V2-a(1e-15), 0.313 of V0's time** (V2: 0.269). If the user wants a variant without a tuned constant: V2-2, 0.342. Strictly, none passes. The failing ratios are at the round-off level (1e-15 per call, 1e-13 energy after 1e5 calls). There, the configuration-to-configuration scatter (a factor of 2) is larger than any difference between variants.

## Failed attempts and corrections

- **First pass of the long runs with 8 configurations** (files `lk_*`, `tr_*`; tables kept in the report). The medians of round-off-dominated quantities moved by up to a factor of 2 when I went from 8 to 32 configurations. For example, the e = 0.5 energy ratio of V2 after 1e5 calls was 1.73 with 8 configurations and 0.65 with 32, and the triple energy ratio of V2-3 was 1.34 and 1.32. I re-ran with 32 configurations (`lk32_*`, `tr32_*`). The acceptance uses the 32-configuration runs. No sample was reduced.
- **The hypothesis of the brief (V2's median error = one-step truncation C kappa^7) did not hold.** V2's raw error at the median is flat in kappa (about 1.2e-13 even at kappa = 0.001), and it disappears after the time alignment. The real truncation part starts at kappa ≈ 0.05 and grows about as kappa^3.6, not kappa^7. C was nevertheless calibrated as specified.
- The drift test of the first round re-created the group with time reset to 0 and lost the end-time miss at each tree step. The new long runs carry the time offset instead (absolute time = tree-step index x 2^-9 + group time), so they lose no time.

## What was not done

- No per-call 3-4 member states with a reference (as in the first round). They are covered only by the cluster-dump replays (cost, end time, difference from V0) and by the triple test.
- Reversibility used velocity reversal with a new group, not negative dt (`integrateToTime` does not take negative dt).
- The triple's element differences cannot separate the variants (reference spread ≈ difference). Energy is the usable measure there.
- No whole PeTar run.

## Commands

```sh
# from the workspace root
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/build_fix.sh
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_fix.sh real        # V0, V2, V2-2, V2-3, ref, unmodified
# calibration of C on the even-index old calls (see rf_fix_report.py, section "cal-old"): C = 9.849e-06
export RF_C=9.849e-06
for p in radapt synth longkep revers triple longkep32; do tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_fix.sh $p; done
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_fix.sh cluster "v0 v2 v2n2"
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_fix.sh cluster "v2n3 va14 va15"
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_fix.sh triple32 3013
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_fix.sh triple32 3014
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_fix.sh timing > .build/rootfind_fix/out/timing.txt 2>&1
python3 PeTar/test/stig/ar_rootfind/rf_fix_report.py > PeTar/test/stig/ar_rootfind/reports/report_fix_2026-12-04.txt
```

Files: `symplectic_integrator.h` (diagnostic copy, now with variants 4 and 5; the diff against the first-round copy is in `reports/symplectic_integrator_fix.diff`), `rf_hook.h`, `rf_replay.cxx` (new modes `longkep`, `revers`, `triple`; 36 output columns), `crf_replay.cxx` (17 columns per call), `build_fix.sh`, `run_fix.sh`, `rf_fix_report.py`. `rf_report.py` reads the first-round output (31 columns) by default, or 36 columns with `RF_NCOL=36`. Raw output is only on this machine, in `.build/rootfind_fix/out/`.
