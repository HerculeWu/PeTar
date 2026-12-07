# Root finding for the AR end time: reversibility, error model, fallback (replay test, 2026-12-04, third round)

Measurement and analysis only. Requested by the user on 2026-12-04 (12:51 UTC) as a follow-up to `RESULTS_rootfind_fix_2026-12-04.md` (commit aeab028c). SDAR, FDPS and the other repos are unchanged. Only the diagnostic copy `symplectic_integrator.h`, `rf_hook.h` and the replay program in this folder were extended. Full tables: `reports/report_rev_2026-12-04.txt`. Timing: `reports/timing_rev_2026-12-04.txt`. Header changes against round 2: `reports/symplectic_integrator_rev.diff`.

## Main results

1. **The loss of reversibility comes from the step selection, not from the integrator.** At e = 0.99 (64 configurations, 1024 calls forward and back), the free backward run of V2-type variants misses the start by 30-40 times V0 (V2-2 5.6e-11, V2-a(1e-15) 6.3e-11, V0 1.6e-12 at the median). If the backward run replays the forward run's accepted ds in reverse order, every variant returns to round-off: 3e-14 to 1e-13, the same as V0 (5.8e-14). At e = 0.5 and 0.91 every variant is as reversible as V0 or better (ratios 0.26-1.1).
2. **Where it comes from:** all the loss comes from the ~1 % of calls with kappa > 0.1 (pericentre passages, regular steps with omega dt up to ~2). In those calls V0's end steps are quantised fractions of ds (ds x cumulative ck sums), so the forward and backward step sequences mostly coincide and the errors cancel. That is a symmetry V0 gets by accident. V2 aims continuously, so its backward steps differ, and the per-call reversal error is as large as the per-call truncation error (ratio 0.74-1.0). Measured per call: V0 3.2e-11, V2-2 / V2-a 1.8e-9 (sum of abs(dM) per configuration, median). For kappa < 0.1 the per-call reversal error is at round-off for all variants.
3. **The reversibility loss is small in absolute terms and does not grow faster than V0's error.** After 1024 calls at e = 0.99, the reversibility miss of V2-2 (5.6e-11) is about 1/6 of its own forward truncation error against the analytic orbit (3.2e-10; V0: 5.1e-10). The ratio to V0 falls with the run length: 28 [11, 74] times V0 after 1e3 calls, 6.9 [2.0, 21] after 1e4, **1.00 [0.61, 2.3] after 1e5**. Fitted growth: V2-2 grows as N^0.37, V0 as N^1.1.
4. **A time-symmetric first guess (HMM95 spirit) helps only partly.** V2s (g evaluated at the symmetric point) improves the e = 0.99 reversibility to 12 times V0 (from 33), but V2s-2 does not (49 times). Whole calls in equal-time pieces with a symmetric g, V2e-2, gets to **3.4 [0.8, 9.0] times V0**, with per-call accuracy like V2-2 (real calls: 99 % position 1.8e-12, energy 2.5e-15) and speed 0.305 of V0 (V2-2: 0.341).
5. **Why kappa^7 did not hold:** the model holds. For kappa < 0.1 the binned slope is **7.00 [6.8, 7.2]** in all three Kepler sets and at all phases. Round 2's slope 3.6 came from mixing two regimes: above kappa ≈ 0.1 the regular (energy-controlled) ds caps the step (omega dt saturates at ~0.1), and the error then grows only with the number of steps, the same for V0 and V2. Single-call fits that include those calls give 3.6-4.2, which reproduces round 2. On real calls two more effects flatten the slope: the perturbers (slope 5.0 / 3.7 with perturbers, 6.1 / 5.4 without, old / new seed), and the end-time miss when the error is not aligned (raw slope ≈ 0 for kappa < 0.1).
6. **Long runs (C):** for V2-2, every ratio above 1 has a 95 % interval that includes 1, except the e = 0.99 reversibility at 1e3-1e4 calls. Measured at 1e6 calls (production is ~1.2e6 calls of 2^-16 to t = 18): phase error V2-2 / V0 = 1.00 (e = 0.5), 0.74 (0.91), 0.79 (0.99); energy and da/a 1.18 [0.56, 1.58], 0.65, 0.39. The absolute values at 1e6 calls (energy ≤ 7e-12, phase ≤ 3e-6 rad at e = 0.99) are far below the other error sources: the perturber prediction gives 1e-15 to 1e-13 per call, and Hermite two-body integration gives da/a of 7e-7 to 3e-5. **These ratios do not matter in production.**
7. **Fallback (D): a cheap check exists for V2-2.** Rule: **kappa > 0.1 → run the call with V0 from the start (a priori), and redo with V0 if the call's energy error abs(dE/Epot) > 3.9e-15 (a posteriori).** Recall is 100 % on calibration, eval-old, eval-new, three Kepler sets and three of four synthetic sets. The one miss (synthetic flyby) has a position error of 7.5e-14, which is round-off level. Fallback: 6-8 % of real calls a priori and 0.01 % a posteriori. Time (model): **0.37-0.38 of V0** (V2-2 alone: 0.34). After the fallback every acceptance ratio is ≤ 1: position median 0.96-0.98, energy median 0.81-0.82, 99 % = 1.00. The kappa gate also brings back V0's reversibility: at e = 0.99 the per-configuration reversal sum goes from 1.8e-9 to 3.2e-11, the same as V0.
8. **For V2-a(1e-15) no cheap rule reaches 100 % recall.** The cheapest combination misses 1 of 12 failing calls in eval-old, 1 of 10 in eval-new and 20-26 Kepler calls at kappa 0.030-0.034. All missed calls have errors ≤ 1.5e-13, but they are 10 times V0. For V2, a kappa gate at 0.034 alone reaches 100 % on the real sets with 26-31 % fallback, at 0.46-0.49 of V0.

## Variants (new in this round)

| | first guess and approach |
| --- | --- |
| V0, V2, V2-n, V2-a(eps) | as in round 2 (V2-2 = 4:2, V2-a(1e-15) = 5:1e-15:9.849e-6) |
| V2s-n (`7:n`) | as V2-n, but the aim and the planned pieces use a time-symmetric g: g_sym = gt_drift_inv + (g_k(x_pred) - g_k(x)) / 2, with x_pred = x + v dt + a dt²/2 at the planned end. Guard: g_sym is used only if 0.5 g < g_sym < 2 g |
| V2e-n (`8:n`) | the whole call in m equal-time pieces, m = max(n, ceil(L g / ds_cap)), with g_sym as in V2s. Replanned when a piece would exceed the regular ds; the last piece is aimed |
| replay (`6`) | replays a given ds list (used for the mirrored backward run) |

Variants 0-5 of the extended copy reproduce round 2 bit for bit (all physical columns of the real old and new calls, and the round-2 reversibility outputs). The Kepler 1e6-call runs reproduce round 2's 1e5-call checkpoints exactly.

## Setup

| | |
| --- | --- |
| PeTar | `stig/ar-accel` aeab028c + this folder |
| SDAR | `stig/ar-accel` 910183f, read-only. Diagnostic copy built by `build_rev.sh` into `.build/rootfind_rev` |
| AR parameters, force, reference | as in rounds 1-2 (`input.par.hard` of the IMBH benchmark, PeTar's `ARInteraction`, energy_error_relative_max 1e-8). Kepler sets: analytic orbit (long double f, g) |
| Cores | mpstat before the timing rounds: cores 0-3 at 1-2 %. All runs in `tools/run.sh`, one thread |
| Timing | real calls (old + new seed), median of 3 interleaved rounds, time inside `integrateToTime`, statistics off. Unmodified SDAR: 2.700 s; copy at V0: 0.997 of that |

Speed relative to unmodified V0: V2 0.267, V2-2 0.341, V2-a(1e-15) 0.312, V2s 0.229, V2s-2 0.305, V2e-2 0.305. A linear model, t = 4.626 µs x calls + 6.497 µs x trials, fits all eight measured times within 6 %. I used it for the fallback costs.

## Samples

| set | size |
| --- | --- |
| Real 2-member calls | calibration = even index of the old set (8373), eval-old = odd index (8373), eval-new = new seed (12,641) |
| Real calls, frozen perturbers (A3b) | every 4th call: 4187 old, 3161 new |
| Real calls without perturbers (B) | same calls, perturbers removed, compared with the analytic orbit; 6496 / 7907 bound calls with slow-down 1 |
| Synthetic (round 2) | 4 x 2000 calls (e = 0.99 near pericentre, flybys, kappa 0.3-3, kappa 1e-6..1e-3), reference = V0 with ds x 1/256 |
| Kepler synthetic | 3 x 4000 single calls (e = 0.5 / 0.91 / 0.99, L log-uniform in [2^-24, 0.9 x 2^-9]), exact end state |
| Reversibility A1 | 16 configurations x 1000 calls per e (round-2 test) |
| Reversibility A2 | 64 configurations x 1024 calls per e, free and mirrored; gt carried and gt reset every 128 calls |
| Per-call reversibility A3 | 128 configurations x 1024 calls per e (e = 0.91, 0.99), every call forward, reversed, back |
| Growth (C) | Kepler 32 configurations x 1e6 calls per e (checkpoints 1e3-1e6); triple 32 x 1e5; reversibility 32 configurations at 1e3, 1e4, 1e5 calls |

## A. Reversibility

**How the reversal is done.** Forward: N calls of 2^-16, the group re-created every 128 calls (tree step), time offsets carried. Then the velocities are reversed and a new group runs N calls, then the velocities are reversed back. The result is the distance from the start state, relative to abs(r). In A2 the end-time misses of both halves are carried and the result is aligned by v x Δt. "Mirrored" means the backward half replays the forward half's accepted ds in reverse order (variant 6).

### A1. Round-2 test reproduced (16 configurations, 1000 calls, median / max)

| e | V0 | V2 | V2-2 | V2-a(1e-15) | V2s | V2s-2 | V2e | V2e-2 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.5 | 1.3e-13 / 6.4e-13 | 1.2e-13 / 4.2e-13 | 9.9e-14 / 4.9e-13 | 1.2e-13 / 4.2e-13 | 7e-14 / 4.1e-13 | 9.4e-14 / 4.5e-13 | 7e-14 / 4.1e-13 | 9.4e-14 / 4.5e-13 |
| 0.91 | 3.2e-13 / 5.1e-12 | 1.1e-13 / 2.5e-11 | 5.9e-14 / 1.3e-12 | 6.3e-14 / 1e-12 | 3.7e-14 / 2e-12 | 6e-14 / 2.6e-12 | 3.7e-14 / 2e-12 | 6e-14 / 2.6e-12 |
| 0.99 | 5.9e-12 / 3.2e-10 | 8.1e-11 / 3.5e-9 | 9.7e-11 / 3.7e-9 | 1.2e-10 / 4e-9 | 3.3e-11 / 3.2e-9 | 1.6e-10 / 3.8e-9 | 7.6e-11 / 2.5e-9 | 8.1e-12 / 3.8e-10 |

V0, V2, V2-2, V2-a outputs equal round 2's bit for bit.

### A2. Mirrored-step test (64 configurations, 1024 calls, gt carried; median [95 % CI])

| e | variant | free | mirrored | free / V0 | forward error vs analytic |
| --- | --- | --- | --- | --- | --- |
| 0.99 | V0 | 1.6e-12 [7.3e-13, 4.5e-12] | 5.8e-14 | 1 | 5.1e-10 |
| 0.99 | V2 | 5.3e-11 [1.6e-11, 8.7e-11] | 4.3e-14 | 32.8 [8.2, 80] | 4.0e-10 |
| 0.99 | V2-2 | 5.6e-11 [2.5e-11, 1.2e-10] | 7.6e-14 | 34.8 [8.3, 126] | 3.2e-10 |
| 0.99 | V2-a(1e-15) | 6.3e-11 [2.5e-11, 1.4e-10] | 4.8e-14 | 38.7 [9.9, 136] | 3.2e-10 |
| 0.99 | V2s | 2.0e-11 [7.1e-12, 3.6e-11] | 5.6e-14 | 12.1 [3.3, 35] | 5.4e-10 |
| 0.99 | V2s-2 | 7.8e-11 [3.7e-11, 1.3e-10] | 3.3e-14 | 48.5 [12.7, 127] | 3.2e-10 |
| 0.99 | V2e | 2.7e-11 [1.2e-11, 6.5e-11] | 5.2e-14 | 16.6 [4.1, 56] | 2.0e-10 |
| 0.99 | V2e-2 | 5.4e-12 [2.7e-12, 8.7e-12] | 5.0e-14 | 3.35 [0.82, 9.0] | 1.2e-10 |

At e = 0.5 and 0.91 every free ratio is 0.26-1.11, all intervals include or lie below 1, and all mirrored values are 1e-14 to 3e-14. With gt reset every 128 calls (as in production) the numbers are the same within the intervals (V2-2 at e = 0.99: 31 [8.7, 115]). So the gt reset is not the cause.

**Conclusion of A2:** with the same steps, the variants are exactly as reversible as V0 (round-off). The difference is the asymmetric step selection.

### A3. Where the loss arises (128 configurations x 1024 calls, per-call reversal, mean-anomaly difference)

| e | variant | share of the reversal sum from kappa > 0.1 (1 % of calls) | per-call free / truncation, kappa > 0.1 (median) | sum abs(dM) per configuration | mirrored max |
| --- | --- | --- | --- | --- | --- |
| 0.99 | V0 | 0.99 | 0.00 (468 calls) | 3.2e-11 | 1.6e-15 |
| 0.99 | V2 | 1.00 | 0.74 | 1.6e-9 | 1.4e-15 |
| 0.99 | V2-2 | 1.00 | 0.98 | 1.8e-9 | 1.9e-15 |
| 0.99 | V2-a(1e-15) | 1.00 | 1.00 | 1.8e-9 | 3.6e-15 |
| 0.99 | V2s | 1.00 | 0.02 | 1.6e-10 | 1.7e-15 |
| 0.99 | V2e-2 | 1.00 | 0.28 | 2.3e-10 | 1.5e-15 |
| 0.91 | V0 | 0.69 | 0.00 | 3.6e-12 | 1.1e-15 |
| 0.91 | V2-2 | 0.01 | - | 7.2e-13 | 1.6e-15 |
| 0.91 | V2-a(1e-15) | 0.01 | - | 6.3e-13 | 1.0e-15 |

By kappa (e = 0.99, median / 99 % of the per-call free abs(dM)): for kappa < 0.1 every variant is at 4e-16 to 9e-16 / 2e-15 to 1e-14 (V0: 5e-16 to 9e-16 / 3e-15 to 4e-15). For kappa 1-3: V0 7e-16 / 6.6e-10, V2-2 1e-10 / 1.5e-9. Versus orbital phase: the loss sits entirely in the pericentre passages, the only place with kappa > 0.1. Debug print of one pericentre call: V0 forward ds [1.194e-7, 7.259e-8, ...], backward reversed [..., 7.259e-8, 1.194e-7], identical. V2 sequences differ in every step.

**Absolute terms (A5):** per-call truncation at kappa > 0.1 is up to 3e-9 (all variants, V0 included). V2-type per-call reversal errors are of that size. Round-off per call is 1e-15 to 4e-15 (mirrored). So V2-2's reversibility loss is truncation-sized, ~1e6 times round-off. In a 1024-call run it is still smaller than the forward truncation error (5.6e-11 vs 3.2e-10).

### A3b. Real calls with the perturbers and c.m. frozen at the call start (one-call reversal, abs(dr)/abs(r))

| set | variant | free 50 / 99 % / max | mirrored 50 / 99 % | free, kappa > 0.1: 50 / 99 % |
| --- | --- | --- | --- | --- |
| old | V0 | 6.6e-16 / 9.3e-12 / 8.8e-9 | 0 / 5.1e-15 | 6.9e-14 / 4.4e-10 |
| old | V2-2 | 5.2e-16 / 2.2e-13 / 1.2e-7 | 0 / 1.4e-15 | 8.2e-15 / 7.5e-9 |
| old | V2-a(1e-15) | 4.7e-16 / 4.1e-14 / 1.2e-7 | 0 / 7e-16 | 3.6e-15 / 8e-9 |
| old | V2e-2 | 4.4e-16 / 2.2e-14 / 4.2e-7 | 0 / 1.2e-15 | 2.1e-15 / 6.1e-11 |
| new | V0 | 6.2e-16 / 8.8e-13 / 5.1e-11 | 0 / 2.4e-15 | 2e-14 / 2.1e-11 |
| new | V2-2 | 5.2e-16 / 4.2e-14 / 4.4e-10 | 0 / 9.7e-16 | 4.9e-15 / 3.2e-12 |
| new | V2-a(1e-15) | 4.5e-16 / 2.1e-14 / 4.4e-10 | 0 / 7.8e-16 | 3.6e-15 / 1.4e-12 |
| new | V2e-2 | 4.6e-16 / 9.5e-15 / 3.4e-13 | 0 / 9.9e-16 | 2.3e-15 / 9.6e-14 |

The same picture holds for real calls. The median and 99 % are better than V0. The maximum is worse in a few calls, all with kappa 0.3-0.7 (V2-2: 1.2e-7 vs V0 1.3e-10 at kappa 0.70). **For kappa ≤ 0.1, V2-2's maximum is 1.9e-13 vs V0's 2e-12 (old) and 1.2e-14 vs 1.3e-12 (new).** These are exactly the calls the fallback gate sends to V0. Mirrored median = 0: in most calls the mirrored replay returns bit for bit.

### A4. Time-symmetric first guess

| | e = 0.99 reversibility vs V0 (A2) | real calls: trials | pos 99 % (eval-old) | speed vs V0 |
| --- | --- | --- | --- | --- |
| V2s | 12.1 [3.3, 35] | 2.75 | 1e-10 (tail like V2: fails) | 0.229 |
| V2s-2 | 48.5 [12.7, 127] | 3.64 | ≈ V2-2 | 0.305 |
| V2e | 16.6 [4.1, 56] | 2.75 | like V2s | - |
| V2e-2 | 3.35 [0.82, 9.0] | 3.65 | 1.8e-12, E99 2.5e-15 (≈ V2-2) | 0.305 |

A symmetric g alone does not make the step sequence reversible. The forward and backward runs start the approach from different states, so their pieces still differ. V2e-2 comes closest because it plans the whole call from the start.

## B. Why the kappa^7 model failed

Model: error = floor + C kappa^p, fitted only where error >> floor (binned medians > 5 x floor, floor = median at kappa < 3e-3).

| set | V2: binned, kappa < 0.1 | binned, kappa < 0.18 | per call, all kappa (round-2 style) |
| --- | --- | --- | --- |
| Kepler e = 0.5 | 7.00 [6.81, 7.22] | 6.56 | 4.24 |
| Kepler e = 0.91 | 7.05 [6.88, 7.24] | 6.18 | 3.61 |
| Kepler e = 0.99 | 7.00 [6.80, 7.21] | 6.18 | 3.79 |
| real old, aligned | 4.99 [4.49, 5.50] | 5.24 | 3.50 |
| real old, raw (not aligned) | - | 3.53 | 2.32 (≈ 0 for kappa < 0.1) |
| real old, perturbers removed | 6.15 [5.79, 6.54] | 5.83 | 4.13 |
| real new, aligned | 3.65 [3.00, 4.01] | 4.46 | 2.53 |
| real new, perturbers removed | 5.41 [4.70, 5.93] | 5.54 | 3.38 |

Kepler by phase (per call, kappa < 0.1): r > a/2 gives 6.9 for e = 0.91 and 0.99. The few calls near pericentre with kappa < 0.1 (r < a/2, 28-38 calls above the floor) give 1.2-2.0, with wide intervals.

**Which explanation fits:**
1. **Step cap (main):** above kappa ≈ 0.1 the largest accepted step saturates (omega dt ≈ 0.1-0.12; Kepler e = 0.91 table in the report). Then the regular, energy-controlled ds sets the error, which grows with the number of steps (2.4 → 9 accepted steps), the same for V0 and V2 (Kepler e = 0.91 at kappa 0.3: both 3.3e-9). A single power law across both regimes gives 3.6-4.2.
2. **Selection near the floor:** round 2 fitted single calls with error > 1e-14. At small kappa only calls with a large C pass that cut, which flattens the slope further.
3. **Perturbation (real calls):** removing the perturbers raises the real-call slope from 5.0 to 6.1 (old) and from 3.7 to 5.4 (new). The perturbation adds an error that does not scale as kappa^7.
4. **Time alignment:** without the v x Δt correction, V0's and the reference's end-time misses (~1e-16 in time) dominate, and the slope for kappa < 0.1 is ≈ 0.

So kappa^7 is right where the root finding's own step sets the error. It is the wrong model above kappa ≈ 0.1, where the variants no longer differ from V0 anyway. For a fallback rule the useful quantity is therefore a kappa threshold, not C kappa^7.

## C. Ratios above 1: absolute values and growth

Ratios > 1 left from round 2 and this round, for V2-2 and V2-a(1e-15): Kepler e = 0.5 phase (V2-2 1.34 at 1e5), triple energy (1.04 / 1.03), eval-old median (V2-a 1.01), maximum per-call energy error (eval-old V2-2 4.9e-10 vs V0 5e-11), e = 0.99 reversibility.

Medians over 32 configurations, power-law fit on 1e3-1e5, 95 % bootstrap over configurations:

| quantity | variant | 1e3 | 1e4 | 1e5 | 1e6 measured | slope p | extrapolated 1e7 [95 % CI] | ratio to V0 at the last point |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| phase, e = 0.5 [rad] | V0 | 9.6e-14 | 3.9e-12 | 9.8e-11 | 4.2e-9 | 1.50 | 1.1e-7 [3.4e-8, 5.4e-7] | - |
| | V2-2 | 8.3e-14 | 3.2e-12 | 1.3e-10 | 4.2e-9 | 1.60 | 2.1e-7 [1e-7, 5e-7] | 1.00 [0.55, 1.78] |
| | V2-a(1e-15) | 6.3e-14 | 2.3e-12 | 9.3e-11 | 3.5e-9 | 1.59 | 1.4e-7 [4.8e-8, 2.6e-7] | 0.82 [0.31, 1.27] |
| phase, e = 0.91 | V0 | 4.1e-12 | 3.6e-11 | 4.8e-10 | 7.6e-9 | 1.03 | 5.2e-8 [1.6e-8, 8.3e-8] | - |
| | V2-2 | 1.7e-13 | 5.7e-12 | 2.0e-10 | 5.6e-9 | 1.53 | 2.3e-7 [5.3e-8, 7e-7] | 0.74 [0.41, 1.02] |
| | V2-a(1e-15) | 9.1e-14 | 8.9e-12 | 2.2e-10 | 7.8e-9 | 1.69 | 6.5e-7 [1.9e-7, 1.6e-6] | 1.02 [0.53, 1.64] |
| phase, e = 0.99 | V0 | 4.6e-9 | 3.5e-8 | 3.4e-7 | 3.4e-6 | 0.93 | 2.4e-5 | - |
| | V2-2 | 3.2e-9 | 2.7e-8 | 2.7e-7 | 2.7e-6 | 0.96 | 2.2e-5 | 0.79 [0.78, 0.80] |
| | V2-a(1e-15) | 3.0e-9 | 2.6e-8 | 2.6e-7 | 2.6e-6 | 0.97 | 2.2e-5 | 0.77 [0.76, 0.77] |
| dE/E (= da/a), e = 0.5 | V0 | 2.9e-14 | 9.8e-14 | 3.2e-13 | 1.1e-12 | 0.52 | 3.5e-12 | - |
| | V2-2 | 1.8e-14 | 7.7e-14 | 3.0e-13 | 1.3e-12 | 0.62 | 5.2e-12 [2.3e-12, 1e-11] | 1.18 [0.56, 1.58] |
| | V2-a(1e-15) | 1.8e-14 | 4.8e-14 | 2.1e-13 | 7.1e-13 | 0.53 | 2.2e-12 | 0.64 [0.35, 1.29] |
| dE/E, e = 0.91 | V0 / V2-2 / V2-a | 5.4e-14 / 5.5e-14 / 4.6e-14 | | | 1.7e-12 / 1.1e-12 / 1.7e-12 | 0.46-0.54 | ≤ 7.3e-12 | 0.65 / 1.00 |
| dE/E, e = 0.99 | V0 / V2-2 / V2-a | 1.6e-13 / 6.5e-14 / 1e-13 | | | 5.7e-12 / 2.2e-12 / 7.1e-12 | 0.48-0.57 | ≤ 2.2e-11 | 0.39 / 1.24 [0.71, 2.49] |
| triple dE/E | V0 | 3.7e-14 | 1.2e-13 | 4.1e-13 | - | 0.52 | 4.5e-12 | - |
| | V2-2 | 3.6e-14 | 1.2e-13 | 5.3e-13 | - | 0.58 | 7.6e-12 [3.9e-12, 1.9e-11] | 1.30 [0.65, 2.17] |
| | V2-a(1e-15) | 4.0e-14 | 1.2e-13 | 3.7e-13 | - | 0.48 | 3.4e-12 | 0.90 [0.42, 1.52] |
| reversibility, e = 0.99 | V0 | 3.3e-12 | 2.6e-11 | 5.3e-10 | - | 1.10 | 7.2e-8 [7.2e-9, 5.5e-7] | - |
| | V2-2 | 9.4e-11 | 1.8e-10 | 5.2e-10 | - | 0.37 | 2.7e-9 [9.2e-10, 1.6e-8] | 28 → 6.9 → **1.00 [0.61, 2.26]** |
| | V2-a(1e-15) | 9.9e-11 | 3.1e-10 | 8.0e-10 | - | 0.45 | 6.7e-9 [1.9e-9, 3.6e-8] | 30 → 12 → 1.53 [0.83, 3.46] |
| reversibility, e = 0.5 / 0.91 | V2-2 / V0 | | | | - | 1.3-1.5 | | 0.90 [0.63, 2.2] / 0.58 [0.34, 1.3] at 1e5 |

The 1e6 measurements agree with the extrapolations from 1e3-1e5 within the intervals (for example e = 0.5 phase V2-2: extrapolated 5.2e-9 [3.2e-9, 9.2e-9], measured 4.2e-9).

**Comparison with other error sources at production length (~1.2e6 calls to t = 18):**
- Perturber prediction (cubic prediction vs exact, tensor replay, `test/stig/ar_cost_diag/RESULTS_tensor_2026-12-03.md`): per-call energy error 5e-16 / 4e-15 / 1e-14 (50 / 90 / 99 %, set 1) and 2e-15 / 3e-14 / 1e-13 (set 2). After only 1000 calls da/a is 4e-13 to 1e-6 (set 1) and 4e-12 to 6e-3 (set 2). That is already larger than the AR root-finding difference after 1e6 calls (≤ 1e-12 in da/a, and V2-2 is not systematically worse than V0).
- Hermite two-body (`test/stig/README_imbh_tuning.md`): abs(da/a) 7.1e-7 to 2.9e-5 at t ≈ 18 with the default eta. AR itself: 7e-13 to 2e-9.
- The largest gap left, the e = 0.99 reversibility at 1e3 calls (~1e-10), is smaller than the forward truncation error of the same run (3e-10), and by 1e5 calls it equals V0.

**Verdict:** none of the remaining ratios above 1 can matter in production. They are 1e5 to 1e7 times below the Hermite two-body error, below the perturber-prediction error, mostly inside the bootstrap intervals, and the only clear one (reversibility at e = 0.99) disappears with run length and is removed by the fallback. The single-call maxima (V2-2 1.2e-7 vs V0 1.3e-10 in A3b; 4.9e-10 vs 5e-11 energy in round 2) are calls with kappa > 0.1. The fallback sends those to V0.

## D. Fallback

**Definition.** A call fails if (aligned position error > 2 x V0 and > floor) or (abs(dE/Epot) > 2 x V0 and > floor). Floor = the largest V0 error on calibration calls with kappa < 0.01, where truncation is negligible (1927 calls): **position 6.26e-14, energy 3.87e-15**. V0's distribution there: 50 / 99 / 99.9 % = 6.8e-16 / 4.2e-15 / 9.2e-15 (position). Sensitivity: with a floor of 1e-14, V2-2 has 20 failing calibration calls instead of 2; with 3e-14, 3.
Failing calls (cal / eval-old / eval-new): V2 740 / 743 / 527, **V2-2 2 / 6 / 6**, V2-a(1e-15) 10 / 12 / 10.

**Checks tried** (thresholds set on the calibration half just below the smallest failing value, then applied unchanged):
1. **A priori kappa gate:** kappa = R x max over member pairs of max(abs(v)/abs(r), sqrt(G m / r^3)), computed once per call before integration (one pass over the member pairs, the same quantity V2-a uses). If kappa > kmax, the call runs V0.
2. **A posteriori energy gate:** abs(dE/Epot) at the end of the call (computed by SDAR anyway). If it is > emax, restore the backup and redo the call with V0.
3. Step gate (largest omega dt, a posteriori) and dH gate (largest per-step energy change, a posteriori).
4. Combinations; the cheapest one on calibration is reported.

**Results for V2-2** (time = model, relative to V0; ratios after fallback = variant-with-fallback / V0, [95 % bootstrap]):

| rule | set | failing | caught | fallback a priori / a posteriori | trials/call | time vs V0 | pos 50 % | pos 99 % | dE 50 % | dE 99 % |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| **kappa > 0.1 + abs(dE/Epot) > 3.9e-15** | cal | 2 | 2 (100 %) | 7.52 % / 0.01 % | 4.68 | 0.378 | 0.97 [0.95, 1.00] | 1.00 | 0.82 [0.79, 0.85] | 1.00 |
| | eval-old | 6 | 6 (100 %) | 7.63 % / 0.00 % | 4.67 | 0.379 | 0.96 [0.94, 0.98] | 1.00 | 0.82 [0.80, 0.85] | 1.00 |
| | eval-new | 6 | 6 (100 %) | 6.12 % / 0.01 % | 4.50 | 0.373 | 0.98 [0.96, 0.99] | 1.00 | 0.81 [0.79, 0.83] | 1.00 |
| | syn e = 0.99 peri | 140 | 140 (100 %) | 100 % / 0 | 14.83 | | 1.00 | 1.00 | 1.00 | 1.00 |
| | syn flybys | 55 | 54 (98 %) | 77.6 % / 0.10 % | 47.6 | | 1.00 | 1.00 | 0.94 | 1.00 |
| | syn kappa 0.3-3 | 0 | - | 100 % / 0 | 15.6 | | 1.00 | 1.00 | 1.00 | 1.00 |
| | syn kappa 1e-6..1e-3 | 0 | - | 0 / 0 | 3.02 | | 0.90 | 0.92 [0.78, 1.05] | 0.81 | 0.80 |
| | Kepler e = 0.5 / 0.91 / 0.99 | 0 / 0 / 2 | 2 (100 %) | 16.7 / 12.4 / 12.0 % / 0 | 4.9-5.2 | | 0.78-0.83 | 1.00 | 0.70-0.94 | 0.88-0.91 |
| kappa gate alone (0.0256) | eval-new | 6 | 5 (83 %) | 36 % | 7.29 | 0.572 | | | | |
| energy gate alone (1.95e-16) | eval-old | 6 | 6 (100 %) | 0 / 78 % | 14.5 | 1.11 | | | | |
| step gate alone (0.013) | eval-new | 6 | 5 (83 %) | 0 / 36 % | 8.75 | 0.694 | | | | |
| dH gate alone | eval-old | 6 | 3 (50 %) | 0 / 50 % | 10.7 | 0.831 | | | | |

The one missed call (synthetic flyby, kappa 0.057) has a position error of 7.5e-14 vs V0 3.7e-14, just above the floor and below the set's V0 median (2.8e-13). With a floor of 1e-14 the rule misses 10-24 calls per real set, all with errors ≤ 5.8e-14 (V0 there ≤ 2.1e-14), so all of them are round-off differences.
Extra cost per call: the kappa gate is one pass over the member pairs (no force evaluation). The energy gate needs a backup of the group's integration data before every call (SDAR's `backupIntData`, a copy of the particle and time state) plus a full V0 call for the 0.01 % redone. In the time model the fallback adds about 4-5 % of V0's time (V2-2 alone: model 0.33, measured 0.34; with fallback: model 0.37-0.38). The cost of the backup copy is not in the model (see "not done").
Reversibility with the gate: at e = 0.99, replacing the kappa > 0.1 calls by V0 gives a per-configuration reversal sum of 3.2e-11 (V2-2) vs V0 3.2e-11, down from 1.8e-9. That is an estimate from the per-call data, where the kappa > 0.1 calls are taken from V0's chain. A3b real calls with kappa ≤ 0.1 are already better than V0.

**V2-a(1e-15):** cheapest combination (kappa > 0.1 + step gate 0.0334): misses 1/12 eval-old, 1/10 eval-new, 1/41 flybys and 20-26 Kepler calls per set (kappa 0.030-0.034, errors ≤ 1.5e-13, up to 10 x V0). The kappa gate alone at 0.0337 misses 1 eval-old call and 20-26 Kepler calls. **No 100 % rule found.**
**V2:** kappa gate at 0.0337 catches all on the real sets (742/743 eval-old, 527/527 eval-new) with 26-31 % fallback, time 0.46-0.49 of V0. Kappa gate 0.0426 + step gate 0.0334: 0.48-0.51.

## Commands

```
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/build_rev.sh
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_rev.sh real            # all variants, real calls
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_rev.sh realnp          # perturbers removed
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_rev.sh realrev         # frozen perturbers, one-call reversal
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_rev.sh revers 1000     # A1
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_rev.sh revmirror 1 1024 64; ... revmirror 0 1024 64   # A2
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_rev.sh percall128 0.91; ... percall128 0.99           # A3
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_rev.sh kepsynth; ... synth
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_rev.sh longkep6 <e>    # e = 0.5, 0.91, 0.99
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_rev.sh triple5 <seed>  # 3013, 3014
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_rev.sh revgrow <n> <e> # n = 1e3, 1e4, 1e5
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_rev.sh timing          # cores checked idle first
python3 PeTar/test/stig/ar_rootfind/rf_rev_report.py > PeTar/test/stig/ar_rootfind/reports/report_rev_2026-12-04.txt
```

`rf_rev_fallback.py` is the fallback analysis (section D of the report).

## Failed attempts and corrections (kept on record)

- First mirrored test dropped V0's end-time misses between the halves. That inflated V0's free reversibility (3e-12 at e = 0.5). Fixed by carrying the time offsets and aligning by v x Δt.
- Per-call relative position distance was misleading at pericentre (along-track error dominates). I switched to orbital-element differences (mean anomaly corrected for the time offset).
- Fallback floor of 1e-14 lies inside V0's round-off tail (failing calls at kappa 0.005-0.03 with errors 1-2.6e-14). I replaced it with the measured V0 maximum at kappa < 0.01. The sensitivity is reported above.
- Real calls with perturbers removed first gave negative per-call slopes. Cause: 3 % of bound calls switch on slow-down (factor 1.8-2.3) once the perturbers are gone, so they integrate a different problem. I excluded slow-down > 1. My first guess, the changeover, was wrong (AR_CHANGEOVER is not defined in this build), and that code change was reverted.
- `run_rev.sh` was edited while the e = 0.5 long run was executing, which gave a harmless "syntax error" message after that run had finished. All three e = 0.5 outputs are complete and equal round 2 at the 1e3-1e5 checkpoints.

## Not done

- Fallback inside a running chain (long Kepler / triple runs with the `fb:` spec in `runLong`): the code exists but I did not run it. The fallback results above are per call.
- The backup-copy cost of the energy gate was not timed. It is not in the time model.
- Fallback rules for V2s / V2e variants. V2e-2 was not tried in D, although its reversibility (3.4 x V0) and speed (0.305) make it a candidate.
- Cluster-dump (3-5 member) groups were not used in this round. The kappa gate is defined for any number of members but was tested only on 2-member calls.
- Failing samples on the real sets are small for V2-2 (2 / 6 / 6). By the rule of three, 100 % recall on 6 calls bounds the miss rate only at ≲ 50 % (95 %). The synthetic and Kepler sets (197 failing calls, 196 caught, the miss at round-off) carry most of the evidence.
