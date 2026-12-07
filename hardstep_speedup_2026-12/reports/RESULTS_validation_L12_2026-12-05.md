# Validation levels 1 and 2, and pilot runs: AR end-time secant + Hermite neighbour force (2026-12-05)

Changes under test (as in `RESULTS_combined_2026-12-05.md`):
- AR time-sync secant root finding: `-DAR_TIME_SYNC_SECANT` (SDAR 9e9697a);
- Hermite neighbour-force AVX2 kernel with far-pair skip: `-DHERMITE_NB_Q -DHERMITE_NB_FAR_SKIP -fno-math-errno` (SDAR 585ca30, PeTar stig/combined 31d52f72).

**ORIGINAL** = all new macros off, no `-fno-math-errno`. **ALL** = everything on. Trees and full builds: `.build/comb` (`../scripts/combined/mk_trees.sh`, `build_full.sh`). All runs through `tools/run.sh` (4 cores, 8 GB, 10 min). PN and BSE off. No SDAR / FDPS / mcluster edits; all test code is in this folder. Nothing pushed.

## Summary

| test | result | key numbers |
| --- | --- | --- |
| L1 (a) far-skipped pairs are exact zeros in ORIGINAL | **pass** | 0 far / x ≥ 1 pairs with a non-zero contribution among 296,236,892 + 189,882 pairs checked; 0 exceptions at the r_out boundary and for crossing pairs |
| L1 (b) acc / jerk rel. difference ≤ 1e-14 | **pass** | max 7.8e-15 / 9.7e-15 over 4.88 million evaluations |
| L1 (c) lists, nearest neighbour, block step identical | **pass** | 0 differences; 4,800,448 block steps compared |
| L1 adversarial (r_out ± 1e-12, r = 0, IMBH q = 1e-4) | **pass** (acc / jerk) | bitwise equal; potential: 1 ulp in 770 / 18,000 group calls (FMA contraction, see 1.3) |
| L2.1 Kepler chains, 1e6 calls | **pass** with 1 marginal | 31 / 32 drifts (da/a, de, dω, a-corrected dM) inside ORIGINAL's 95 % CI; the outlier (set B, e = 0.9, dω, z = 4.6) is not reproduced with seeds 8, 9 |
| L2.2 Kozai triple | **pass** (e_max, |dL/L|); period: see text | e_max rel. diff 1.9e-4 / 4.1e-4; first time e > 0.99 / 0.995 within 0.5 %; |dL/L| ≤ 1.7e-10 |
| L2.3 binary-binary flyby | **pass** for the surviving binary | a1, e1 rel. diff ≤ 4.1e-8; binary 2 is disrupted in all runs (diff 1e-4, schedule noise 5e-2) |
| L2.4 Pythagorean | same outcome | 4+5 binary, mass 3 escapes since t = 59.59 in both; a 0.5807 vs 0.5840 (schedule alone changes a by 3 %) |
| L2.5 20 real groups, 3 seeds | **pass** | dE ratio ALL/ORIG median 0.90; same end-state classes except 3 runs (g15, g17), ORIGINAL also schedule-dependent |
| Pilot 4a N = 1000 Plummer, t = 500 | both reach t = 500 | ORIGINAL 511 s, ALL 400 s (different post-collapse histories) |
| Pilot 4b N = 4000, 50 % binaries | both hit 10 min | t = 86 / 77; to t = 20: 178 s / 146 s; slow-down κ > 1 in 66.5 % / 69.7 % of AR calls |
| Pilot 4c IMBH benchmark, t = 18 | **ALL slower** | ORIGINAL 240 / 244 s, ALL 258 / 256 s (two runs each) |
| Pilot 4d interrupt model, 2 Myr | both end normally | 33 / 31 mergers (same as the earlier runs); 67.4 s / 58.9 s |

## 1. Level 1: Hermite neighbour force

### 1.1 Shadow check on saved dumps (`l1_force.cxx`, `build_l1.sh`, `run_l1.sh`)

`l1_force` loads a cluster dump, initialises the HardIntegrator and integrates it with the Hermite loop rewritten in the test (`integrateShadow`/`stepShadow`, a copy of `integrateSingleOneStepAct`). Before every real `calcAccJerkNBList` it evaluates the original SDAR loop (single, group-cm and group-member paths, with live copies of the flags) with `HermiteInteractionOrig` (the ORIGINAL PeTar `hermite_interaction.hpp` with the class renamed by sed). It compares `force_`, neighbour lists, r_min, mass_min and flags, checks every pair contribution, and compares block steps by applying `correctAndCalcDt4thOne` with the reference force to copies of the particles. In the ORIGINAL build the shadow reproduces the real evaluation bitwise on every set (self-check of the harness).

Sets: benchmark (1280 dumps), old (576), p100 (576) and pb (a model with primordial binaries: the interrupt model `taskflow_interrupt_base/ic/base.input`, N = 3000, 450 binaries, converted to the no-interrupt format, to t = 0.25; `make_pb_dumps.sh`, clusters with a group and ≥ 3 particles).

| set | evaluations | max rel. acc / jerk / pot | evals > 1e-14 | list / order / count / nearest / mass_min / flag diffs | block steps compared / differ | pairs | far (x ≥ 1) non-zero | near r_out (1e-6) | crossing r_out | non-finite |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| benchmark | 2,184,672 | 7.8e-15 / 2.9e-15 / 5.2e-15 | 0 | 0 / 0 / 0 / 0 / 0 / 0 | 2,166,577 / 0 | 121,995,311 | 0 | 39 | 39,341 | 0 |
| old | 1,190,839 | 6.3e-15 / 5.2e-15 / 5.2e-15 | 0 | 0 | 1,179,515 / 0 | 74,423,781 | 0 | 15 | 23,676 | 0 |
| p100 | 1,452,463 | 3.2e-15 / 9.7e-15 / 7.6e-15 | 0 | 0 | 1,421,695 / 0 | 99,817,800 | 0 | 21 | 37,579 | 0 |
| pb | 54,316 | 4.6e-16 (all) | 0 | 0 | 32,661 / 0 | 189,882 | 0 | 0 | 254 | 0 |

"Crossing r_out" = pairs whose predicted separation is on the other side of r_out than at the last step; none of them had a non-zero contribution while being skipped.

Init records (`l1_compare.py`; ORIGINAL binary vs ALL binary after `HardIntegrator::initial()`): max rel. acc / jerk / pot 2.1e-15 / 1.4e-15 / 3.8e-15 (benchmark, 70,834 entities), 1.4e-15 / 1.8e-15 / 4.8e-15 (old), 2.9e-15 / 1.2e-15 / 4.2e-15 (p100), 1.8e-16 / 1.5e-15 / 3.2e-16 (pb); first step, neighbour data and lists identical.

### 1.2 Adversarial pairs (`l1_adv.cxx`, ALL build against `HermiteInteractionOrig`)

- Boundary pairs at r_out (1 + δ) and r_in (1 + δ), δ from -1e-6 to 1e-6, and r_out ± 1e-12 absolute: 3 × 8,200 pairs, acc / jerk **bitwise equal**.
- IMBH pairs, q = 1e-4: 21,600 pairs, bitwise equal. Group functions (group cm / resolved members with a test group struct): acc / jerk bitwise equal.
- Random mixed neighbour lists through the kernel: max rel. 3.1e-15.
- r = 0: NaN / -inf in all three paths of both builds, the same.

### 1.3 Anomaly: 1-ulp potential differences

In the group-cm vs resolved-member far path the potential differs by 1 ulp (2.5e-16 rel.) in 770 of 18,000 calls. Cause: GCC contracts multiply-adds into FMA by default (`-ffp-contract=fast`, also with `-std=c++17`), differently in the two code paths. With `-ffp-contract=off` the count is 0. Only the potential (energy diagnostics) is affected, not acc / jerk.

## 2. Level 2: few-body tests (`l2_ar.cxx`, `build_l2.sh`)

Driver: SDAR's AR integrator with its sample interaction (`-DAR_TTL -DAR_SLOWDOWN_TREE -DAR_SLOWDOWN_TIMESCALE`, ALL adds `-DAR_TIME_SYNC_SECANT`), called with random log-uniform call lengths (like PeTar's tree steps). The group is re-created when its time exceeds 8 (offset kept in long double): SDAR's end-time logic needs a small group time (at t ≈ 256 one ulp of t exceeds time_error_max = 2.5e-14, an assert fires). PeTar re-creates groups every tree step for the same reason. Physical energy and angular momentum from the particles.

### 2.1 Kepler chains (`run_l2_kepler.sh`, `l2_kepler_report.py`; table `.build/val/l2/kep_report.md`)

e = 0.9, 0.99, 0.999, 0.9999; 1e6 calls each; set A: intervals 1e-4 to 2 P, set B: 1e-4 to 1e-2 P; seed 7. Drift per 1e6 calls from checkpoint increments with a 95 % CI.

- da/a, de, dω: all inside ORIGINAL's CI except set B, e = 0.9, dω: ALL 2.0e-12 per 1e6 calls (z = 4.6) vs ORIGINAL 2.7e-13 [-8.2e-13, 1.4e-12]. Seeds 8 and 9: ORIGINAL 6.2e-13 / 1.1e-12, ALL 1.2e-12 / 4.9e-13, so no systematic difference. Absolute size 2e-12 per 1e6 calls.
- Mean anomaly: raw dM is outside the CI for A 0.999, A 0.9999 and B 0.9999. The difference is fully the random walk in a (the phase error follows from da): the residual dM − a-induced (dM + 1.5 ∫ da/a dt) agrees in both builds, e.g. -1.380e-2 / -1.379e-2 (set A, all e). The dM drift itself (-1.4e-2 per 1e6 calls in set A) is the same in both builds: it is the time-transformed integrator's phase error, not the end-time logic.
- Path counts (ALL): set A about 55 % secant, set B about 97 % secant, 1-2 fallback-B calls. Wall: set A 7.2 s vs 5.8 s, set B 4.0 s vs 1.5 s. Max end-time miss 2.5e-14 in both.

![f01_kepler_drift.png](../figures/f01_kepler_drift.png)

*Figure f01: absolute drift of a, e and ω over 1e6 calls (set A), ORIGINAL vs ALL; both follow the same random walk.*

### 2.2 Kozai triple (SDAR paper sec. 6.1; `l2_ics.py`, `run_l2_nbody.sh`, `l2_nbody_report.py`; `.build/val/l2/kozai_report.md`)

Inner 0.9 + 0.1, a = 1e-3, e = 0.9; tertiary 2.0, a = 1, e = 0.99, inclination 1.5 rad. Slow-down on (timescale 0.01025, k_ref 1e-6) and off; calls 1e-7 to 1e-2.

| run | t reached | e_max (t < 60) | first t, e > 0.99 / 0.995 | max abs(dL/L) | max abs(dE/E) (t < 60) | AR steps |
| --- | --- | --- | --- | --- | --- | --- |
| sd ORIG | 178.85 (10 min cap) | 0.99686 | 30.85 / 34.45 | 9.8e-12 | 9.5e-2 | 8.91e6 |
| sd ALL | 180 | 0.99705 | 30.75 / 34.40 | 1.3e-11 | 2.4e-1 | 8.97e6 |
| nosd ORIG | 180 | 0.99689 | 30.81 / 34.36 | 1.7e-10 | 1.9e-2 | 5.89e7 |
| nosd ALL | 87.95 (10 min cap) | 0.99730 | 30.85 / 34.50 | 1.9e-11 | 1.4e-1 | 2.92e7 |

- e_max: rel. difference 1.9e-4 (sd) and 4.1e-4 (nosd): **pass** (< 1 %).
- Period: the first rise of e (first time e > 0.99 / 0.995) agrees within 0.5 %: **pass**. The time of the global e_max is not a usable measure: e plateaus at about 0.997 over several outer orbits and then the run diverges chaotically (nosd at t = 40: ORIGINAL e = 0.9969, ALL 0.9605); after the first maximum the runs are not comparable.
- |dL/L| 1e-11 to 1.7e-10: **pass**.
- **Anomaly (both builds):** the physical energy error reaches 1e-3 to 1e-1 during the high-e phase. ORIGINAL with uniform call lengths gives 1.5e-3 (1.9e-2 without re-creation; 4e-4 with energy error limit 1e-12). Seed 2 to t = 45: nosd ORIGINAL 6.2e-2 vs ALL 2.7e-2, sd ORIGINAL 1.0e-1 vs ALL 2.9e-1: no consistent sign between builds. This is the driver / integrator at e = 0.997 with the paper's parameters, not the secant.
- Two runs hit the 10 min cap (sd ORIGINAL at t = 178.85, nosd ALL at t = 87.95); the comparison uses t < 60.

![f02_kozai.png](../figures/f02_kozai.png)

*Figure f02: Kozai triple, inner e, mutual inclination and |ΔL/L|; ORIGINAL and ALL agree until the chaotic divergence after the first e maximum.*

### 2.3 Binary-binary flyby (sec. 6.3; `.build/val/l2/flyby_report.md`)

Binary 1 as the Kozai inner binary, binary 2 0.009 + 0.001, a = 2e-3; hyperbolic outer orbit e = 1.025, t = 4; calls 1e-8 to 1e-3; slow-down on (timescale 0.197) and off.

- Binary 1, ALL vs ORIGINAL: sd a 4.1e-8, e 3.3e-9; nosd a 1.6e-9, e 1.3e-9: **pass** (< 1e-6).
- Binary 2 is disrupted in all runs (a < 0, e ≈ 1500-1600). ALL vs ORIGINAL 1e-4. Calibration: ORIGINAL with call seed 1 vs 2 changes a2 by 5e-2 (nosd) and 5.5e-3 (sd), and a1 by up to 3.6e-6; ALL vs ORIGINAL at seed 2: a1 5e-10 / 9e-7, a2 3e-6 / 2.4e-3. The criterion 1e-6 is below the call-schedule noise for the disrupted pair; ALL is inside that noise.
- |dL/L| ≤ 1.2e-11, final dE/E -2.89e-5 (sd, both) and -5.95e-7 / -5.97e-7 (nosd). AR steps sd 873,543 vs 701,085, nosd 1,522,187 vs 1,374,241.

![f03_flyby.png](../figures/f03_flyby.png)

*Figure f03: binary-binary flyby, a and e of both binaries; ORIGINAL (thick grey) and ALL (thin orange) overlap.*

### 2.4 Pythagorean three-body (t = 100, calls 1e-6 to 1e-1)

Both builds: masses 4 + 5 form a binary, mass 3 escapes (unbound and receding since t = 59.5905 in both). Binary a 0.58075 vs 0.58399, e 0.98746 vs 0.98733; dE/E -1.3e-9 vs -2.1e-9; AR steps 139,247 vs 54,591. Seed 2: ORIGINAL a = 0.5641, ALL 0.5730, i.e. the call schedule alone changes a by 3 %.

![f04_pythagorean.png](../figures/f04_pythagorean.png)

*Figure f04: Pythagorean problem, trajectories and the 4-5 separation; same outcome in both builds.*

### 2.5 Twenty real 3-4 member groups (`l2_extract.cxx`, `run_l2_groups.sh`, `l2_groups_report.py`; `.build/val/l2/groups_report.md`)

`l2_extract` integrates every dump over its tree step with ORIGINAL and takes the AR groups with 3-4 members that exist at the end (benchmark g00-g11, p100 → g12-g18, old → g19; 17 groups of 3, 3 of 4). Each group: t_end 2.82, k_ref 1e-4, timescale 0.015625, calls 1.9e-6 to 1.95e-3 (about 1e4 calls), 3 call seeds.

- Energy-error ratio ALL / ORIGINAL (seed 1): median 0.90, geometric mean 0.57, range 0.06-4.39. Max |dE/E| ≈ 1e-7 typical, 9.4e-5 for g19 (same in both).
- End states over 60 runs per build (B bound, E1 one escaper, E2 two, D dissolved): ORIGINAL B 43 / E1 14 / E2 3, ALL B 40 / E1 17 / E2 3. Differences: g15 (ALL E1 in seed 1 only) and g17 (ALL E1 in seeds 1 and 2). ORIGINAL's outcome also depends on the seed (g14, g18). Energy errors in the differing runs are about 1e-7 in both builds. No dissolutions. Mergers cannot happen in this driver (no radii); minimum separations are in the report.
- **No spurious ejection found**: the differing outcomes are of the same kind as ORIGINAL's own schedule dependence (chaotic triples).

## 3. Pilot runs (`run_pilot.sh`, `pilot_report.py`, `pilot_core.py`, `make_kdiag.sh`)

One run per build, Henon units unless noted, full builds `.build/comb/full/petar.{ORIG,ALL}.{off,base}`. Cores 0-3 checked idle before every run. "wall" is measured around `tools/run.sh`; from 4c2 on also "inner" (`/usr/bin/time` inside run.sh, the PeTar process only).

### 3.1 4a: N = 1000 equal-mass Plummer, no binaries, t = 500

mcluster `-N 1000 -P 0 -f 0 -b 0 -u 0 -C 5 -s 20261205`, `petar -u 0 -b 0 -t 500 -o 10 -w 0`.

| build | wall | t reached | Error_cum (abs.) | slow-down Error_cum | |L| err_cum | hard_large_energy dumps |
| --- | --- | --- | --- | --- | --- | --- |
| ORIGINAL | 511 s | 500 | 5.2e-3 | 1.1e-4 | 5.0e-5 | 5 |
| ALL | 400 s | 500 | 1.8e-3 | 5.8e-4 | 2.2e-4 | 1 |

E_tot = -0.251. Both are fine to about t = 250 (|dE| < 2e-4 per output); after core collapse (≈ 300) single outputs reach 1.9e-2 (ORIGINAL, t = 310) and 3.4e-3 (ALL). The histories diverge after collapse, so the 22 % wall difference includes different dynamics.

### 3.2 4b: N = 4000, 50 % primordial binaries

mcluster `-N 4000 -P 0 -f 2 -m 0.08 -m 0.5 -m 100 -a -1.3 -a -2.3 -b 0.5 -R 0.8 -u 0 -C 5 -s 20261205`: 1000 binaries (mcluster's fraction = 50 % of the stars in binaries, 2000 singles), Kroupa (1995) periods, thermal e (Sana et al. for primaries > 5 Msun), m_max / <m> = 55, no tidal field. `petar -u 0 -b 1000 -t 1000 -o 1 -w 1`, slow-down default.

| build | wall | t reached | wall to t = 10 / 20 / 40 / 70 |
| --- | --- | --- | --- |
| ORIGINAL | 600 s (cap) | 86 | 93 / 178 / 315 / 467 s |
| ALL | 600 s (cap) | 77 | 76 / 146 / 303 / 543 s |

- Up to t = 20 ALL is 18 % faster (diagnostic runs to t = 20: 177.4 s vs 146.2 s, inner timing); later the histories differ and ALL reaches less far.
- Core collapse: not identified. The Casertano-Hut core radius (binaries merged) jumps between 0.03 and 0.7 from one output to the next (a few massive stars dominate), so the 10 min runs end without a usable collapse signal.
- **Slow-down κ > 1** (`make_kdiag.sh`: counted per AR call at the end of the call, PeTar-side hooks; t = 0-20): ORIGINAL 66.5 % of 12,585,002 AR calls (root factor), 70.7 % with any binary of the tree slowed down; ALL 69.7 % of 10,977,839 (any: 71.1 %).
- Secant use in ALL (same run): fallback A (κ_ts = dt · ω > 0.1) in **94.6 %** of AR calls, secant only in 5.1 %, fallback B 0.29 %. In this model almost all AR calls are long compared to the orbit, so the secant part contributes little; the speed-up comes from the Hermite part. (A diagnostic run with κ_ts threshold 1: 68 % of calls have κ_ts > 1.)
- **Anomaly (both builds):** the physical energy has large jumps (Error_cum 4.7 at t = 31 in ORIGINAL, -0.13 at t = 12 and 5.97 at t = 57 in ALL; E_tot = -134 is dominated by the hard binaries, the cluster's own E ≈ -0.25). They are in the PP part (Error_PP) while the slow-down energy error stays small (|Error_cum| 2e-3 ALL, 3.7e-2 ORIGINAL). So it is the physical energy of slowed-down binaries (expected with slow-down), but the size is worth a look before ensembles with this model.

### 3.3 4c: IMBH benchmark (N = 1e4 + IMBH, King W0 = 7), t = 18

Input `.build/bench03/ic/imbh.input`, options as `bench_imbh_king.py run` (`-u 0 -b 0 -t 18 -w 0`) except `-o 1` (progress lines; same for both). Run directly with `run_pilot.sh`: the builds have no `-DOMP_PROFILE`, which `bench_imbh_king.py` needs for its profile line.

| run | ORIGINAL | ALL |
| --- | --- | --- |
| 1 (ORIG first) | 240.0 s | 258 s (289 s wall minus 31 s waiting for the compute slot, which a build took) |
| 2 (ALL first) | 243.7 s | 256.3 s |
| dE_cum / E_tot | 1.3e-4 | -5.0e-5 |

**ALL is 5 % slower on this model**, reproducible. PeTar's per-step profile (sum of the 18 output means): PP_cluster 0.180 vs 0.216 s per step (+20 %), Tree_force 0.255 vs 0.246; Hermite steps per tree step 5505 vs 5728 (+4 %), AR steps 658 vs 703. This contradicts the replay result on the benchmark set (`RESULTS_combined_2026-12-05.md`: ALL / ORIGINAL 0.538, one thread). Not investigated further here. Differences from the replay: 4 threads with dynamic scheduling (the IMBH cluster can be the critical path), and the whole run instead of the saved clusters. A hypothesis to test: the IMBH's large mass-scaled r_out makes its neighbour list long with few far pairs, where the Q kernel may cost more than the scalar loop.

### 3.4 4d: interrupt model, N = 3000 with 450 binaries, 2 Myr

`--with-interrupt=base` builds, `petar -u 1 -b 450 -t 2 -o 0.25 -w 1 --detect-interrupt 1 base.input` (as `../scripts/combined/full_tests.sh int`), BSE off.

| build | wall (inner) | t reached | mergers ("Binary Merge") | N_real at end | Error_cum / E_tot | hard_large_energy dumps |
| --- | --- | --- | --- | --- | --- | --- |
| ORIGINAL | 67.4 s | 2 Myr | 33 | 2967 | 7.1e-7 | 3 |
| ALL | 58.9 s | 2 Myr | 31 | 2969 | -4.0e-6 | 0 |

Both end normally. The merger counts are equal to the earlier runs of the same builds (merger events are chaotic, so 33 vs 31 is a different history, not an error; one run each, no ensemble).

Reference (`RESULTS_combined_2026-12-05.md`, same command): mergers 33 (ORIGINAL) / 31 (ALL).

## 4. Failed attempts and notes

- pblarge dumps (a cluster with 1e8 AR steps) for L1: timed out after 250 s per dump set; dropped.
- Kozai full runs: two of four hit the 10 min cap (see 2.2).
- First L2 version used `profile.step_count` (only the last call); fixed to `step_count_sum`. An AR assert `!isinf(ds)` at absolute time ≈ 254 led to the group re-creation at T_RESET = 8.
- The pb model input was in the base-interrupt format; converted by dropping columns 9-12.
- First version of the κ counter measured the secant κ_ts = dt · ω (fallback A), not the slow-down factor; `make_kdiag.sh` was extended to count the slow-down factor (3.2 has both).
- 4c run 1 ALL: the wall included 31 s of waiting for the compute slot; `run_pilot.sh` now also records the inner time.
- One wait loop matched its own command line (`pgrep -f`) and blocked the queue for 30 min; no run affected.
- `.build/val/l2/groups/` is an empty unused directory (its removal was blocked by a safety check; left in place).

## 5. Files

Code (this folder): `l1_force.cxx`, `l1_adv.cxx`, `l1_compare.py`, `build_l1.sh`, `run_l1.sh`, `make_pb_dumps.sh`, `l2_ar.cxx`, `l2_ics.py`, `l2_extract.cxx`, `build_l2.sh`, `run_l2_kepler.sh`, `run_l2_nbody.sh`, `run_l2_groups.sh`, `l2_kepler_report.py`, `l2_nbody_report.py`, `l2_groups_report.py`, `run_pilot.sh`, `pilot_report.py`, `pilot_core.py`, `make_kdiag.sh`.

Data (not in git): `.build/val/l1/<set>/`, `.build/val/l2/` (reports `*_report.md`), `.build/val/pilot/<case>_<build>/`.
