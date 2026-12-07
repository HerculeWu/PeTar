# Validation levels 3 and 4: 4c slowdown diagnosis and A / A' / B ensembles (2026-12-06)

Changes under test (as in `RESULTS_validation_L12_2026-12-05.md`):
- AR time-sync secant root finding: `-DAR_TIME_SYNC_SECANT` (SDAR 9e9697a);
- Hermite neighbour-force kernel with far-pair skip: `-DHERMITE_NB_Q -DHERMITE_NB_FAR_SKIP -fno-math-errno` (SDAR 585ca30, PeTar stig/combined 31d52f72).

Groups:
- **A** = ORIGINAL;
- **A'** = ORIGINAL with r_out changed in the last digits, `-r r_out(1 + 1e-13)` (in L3, the impact parameter × (1 + 1e-13)). This is the null group of Wang & Hernandez 2021;
- **B** = ALL, with the same r_out as A.

Initial conditions are the same within an index and differ between indices.

Conditions: all runs through `tools/run.sh` (4 cores, 8 GB, 10 min). PN and BSE off. No SDAR / FDPS / mcluster / galpy edits; all test code is in this folder. Nothing pushed.

## Summary

| part | result | key numbers |
| --- | --- | --- |
| Step 1: why ALL was 5 % slower in pilot 4c | **realisation spread of the IMBH cluster load, not the code** | null runs (ORIGINAL with r_out × (1 + k·1e-13)): 228-360 s; ALL 175-314 s; means 282 / 257 s. On identical states ALL takes 0.54× (ORIGINAL states) and 0.64× (ALL states) of ORIGINAL's hard time |
| L3 binary-single scattering, 4 settings × 3 groups × 1e4 | **pass** for all physical outcome items | outcome fractions, final a / e / E_b, escaper v_inf, resonance lifetime, d\|L\|: all pass. AR steps per scattering "fail" in all settings: these are the intended speedup (−7.7 % to −29 %). Signed dE: em05 "effect > null" (null degenerate), im05 shifted by 2.6e-14 (1.3e-3 of \|dE\|) |
| 4d interrupt model, 50 × 3 | **pass**, 9 / 9 items | mergers 1413 (A) / 1392 (B) on the 49 complete indices; merger a / e / mass, final N, \|Error_cum\|, process time |
| 4b N = 4000, 40 % binaries, t = 20, 30 × 3 | **pass**, 11 / 11 items | Lagrangian r10/50/90 and core-radius curves, bound pairs (median 658 / 661), E_b distribution, escapers (2244 / 2340), \|Error_cum\|, process time |
| 4c IMBH, t = 18 | **cut** | estimate 15 h in total, above the 14 h limit; the rule says to cut 4c first |

Pass rule per item: p(B vs A) > 0.01 after Holm correction over the items of a set, AND effect(B vs A) ≤ the 95 % bootstrap upper bound of effect(A' vs A). The tests and effect sizes are in `ens_stats.py`:
- per-run scalars: Mann-Whitney and Anderson-Darling;
- counts: Poisson totals and Mann-Whitney per run (negative-binomial robust);
- curves: Anders et al. 2009 style bootstrap distance with a paired permutation p;
- pooled distributions: KS and Kuiper;
- signed errors: paired Wilcoxon.

## 1. Step 1: the 4c slowdown

Pilot 4c (2026-12-05) had ALL at 258 / 256 s against ORIGINAL at 240 / 244 s, although the one-thread replay of saved IMBH clusters gave ALL 0.54× of ORIGINAL's hard time.

### 1.1 Null runs: the spread of ORIGINAL alone is larger than the difference

`s1_runs.sh`: 4 threads, t = 18, `-o 1`, r_out = R0 (1 + k·1e-13) with R0 = 0.0088687847713287, k = 0..3. Binaries with `-DOMP_PROFILE` (`s1_build_prof.sh`), which print `STIG_CLUSTER_LOOP`. Table from `s1_report.py`:
- dom = the dominant cluster (the IMBH cluster);
- util = busy / (wall · threads) of the cluster loop;
- AR / H4 steps from PeTar's per-output profile;
- µs per step = dominant-cluster Hermite or AR time / steps.

| run | process time [s] | cluster-loop wall [s] | util | dom / loop wall | dom Hermite [s] | dom AR [s] | AR steps | H4 steps | µs / H4 step | µs / AR step | max n in dom |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| k=0 ORIG | 244.3 | 92.0 | 0.27 | 0.999 | 22.9 | 67.0 | 6.07e6 | 5.08e7 | 0.45 | 11.1 | 174 |
| k=0 ALL | 274.1 | 113.2 | 0.27 | 0.998 | 16.0 | 94.8 | 6.48e6 | 5.28e7 | 0.30 | 14.6 | 199 |
| k=1 ORIG | 228.3 | 74.6 | 0.28 | 0.999 | 22.4 | 50.1 | 5.51e6 | 5.13e7 | 0.44 | 9.1 | 152 |
| k=1 ALL | 175.0 | 21.4 | 0.35 | 0.999 | 9.0 | 11.1 | 1.59e6 | 4.81e7 | 0.19 | 7.0 | 92 |
| k=2 ORIG | 360.2 | 203.4 | 0.26 | 0.998 | 28.6 | 171.6 | 1.54e7 | 5.10e7 | 0.56 | 11.2 | 148 |
| k=2 ALL | 263.2 | 105.7 | 0.27 | 0.999 | 13.6 | 90.1 | 5.25e6 | 5.13e7 | 0.26 | 17.2 | 170 |
| k=3 ORIG | 295.4 | 130.2 | 0.26 | 0.999 | 32.3 | 95.0 | 7.83e6 | 5.26e7 | 0.61 | 12.1 | 191 |
| k=3 ALL | 314.1 | 150.8 | 0.26 | 0.999 | 12.1 | 136.7 | 8.54e6 | 5.06e7 | 0.24 | 16.0 | 160 |

- ORIGINAL alone spans 228-360 s (AR steps 5.5-15.4 million) when only the last digits of r_out change. ALL spans 175-314 s. Means: ORIGINAL 282 s, ALL 257 s.
- The IMBH cluster is 99.8-99.9 % of the cluster-loop wall time; loop utilisation is 26-35 %. The hard step is one serial critical path: the IMBH cluster runs on one thread while the other three are idle.
- Per unit of work, ALL is cheaper in Hermite: 0.19-0.30 µs per step against 0.44-0.61 µs for ORIGINAL. The cost per AR step is 7-17 µs in both builds and grows with the size of the IMBH cluster (max n 92-199).
- The process time follows the AR load of the realisation. Its spread is set by chaos, not by the build.

Profile runs with `-o 18` (the pilot's output interval, `s1t4_*`; `-o` changes the trajectory too):

| run | process time [s] | dom Hermite / AR [s] | AR steps | max n |
| --- | --- | --- | --- | --- |
| ORIG | 185.7 | 19.3 / 18.8 | 2.73e6 | 101 |
| SEC (secant only) | 178.7 | 20.0 / 10.1 | 1.32e6 | 101 |
| HNB (Hermite only) | 370.0 | 12.9 / 201.2 | 1.54e7 | 165 |
| ALL | > 600 (run.sh timeout) | — | — | — |

HNB and ALL went into realisations with a large, long-lived IMBH cluster (AR steps × 5.6), which is the same effect as k=2 ORIG above.

### 1.2 Identical states: cross-replay

`s1_dumps.sh`: the IMBH cluster (id 1) was dumped every 128 tree steps in one full run of each build (72 dumps each). Each dump set was replayed with both builds (`hnb_replay`, one thread, 3 rounds; `.build/val/s1/rp/`).

| states from | replay build | hard wall [s] (3 rounds) | AR steps | Hermite steps |
| --- | --- | --- | --- | --- |
| ORIGINAL run | ORIGINAL | 0.559 / 0.514 / 0.510 | 41,626 | 159,724 |
| ORIGINAL run | ALL | 0.285 / 0.287 / 0.287 | 22,540 | 159,724 |
| ALL run | ORIGINAL | 1.035 / 1.033 / 1.017 | 65,429 | 174,375 |
| ALL run | ALL | 0.663 / 0.666 / 0.651 | 41,466 | 174,375 |

On the same states ALL needs 0.54× (ORIGINAL's states) and 0.64× (ALL's states) of ORIGINAL's hard time; the Hermite step counts are identical. The states of the ALL run are 1.9× heavier for both builds, so the difference in the full runs comes from the trajectory.

![f05_imbh_speed.png](../figures/f05_imbh_speed.png)

*Figure f05: left, process time of the null runs (only r_out's last digits changed); right, hard time on identical states.*

### 1.3 One thread

t = 6, one thread (`s1t1_*`): hard (cluster loop) 14.0 s ORIGINAL vs 10.2 s ALL; process time 180.3 vs 176.8 s. The hard part is a small share of the one-thread run; the soft force dominates.

### 1.4 Cause and options (no code changed)

Cause: the IMBH cluster's AR load depends on the realisation. A last-digit change of r_out moves ORIGINAL's run time by up to 58 %. Two runs per build cannot resolve a 5 % difference. On identical states ALL is 36-46 % faster in the hard step. The full-run process time is dominated by the single IMBH cluster (one busy thread out of four) and by the soft part.

Options:
1. Compare builds on identical states (cross-replay) or as ensemble means, never as single runs.
2. If the IMBH case matters for wall time, parallelise inside the IMBH cluster: the loop runs at about 27 % utilisation, and the other clusters finish long before it.

## 2. Level 3: binary-single scattering (`l3_scatter.cxx`, `build_l3.sh`, `run_l3.sh`, `l3_report.py`)

Driver: the L2 AR driver (`l2_ar.cxx`), with the same AR options and slow-down as level 2 (k_ref 1e-4, timescale 10 P).
- Call lengths are log-uniform in [1e-3, 0.3] P.
- Binary: a = 1, thermal e.
- Third body: impact parameter b = 5a·sqrt(U), start distance max(10a, a (2e5 m3/m12)^(1/3)).
- Settings: equal masses (em) or an IMBH binary with q = 1e-4 (im); v_inf = 0.5 or 2 v_crit.
- Outcomes: merger (periapsis < 1e-3 a), flyby / exchange, ionisation, unresolved (t > 3000 P).
- 1e4 scatterings per group and setting. Seed 1000003 i + 17.
- Output: `.build/val/l3/<setting>/<group>.<first>.txt`; report `.build/val/l3/l3_report.md`.

| setting | outcome fractions A / B (flyby, exchange, ionisation, merger, unresolved) | median AR steps A → B | median \|dE/E0\| A / B | same outcome as A: A' / B | items not passing |
| --- | --- | --- | --- | --- | --- |
| em05 | 0.519, 0.389, 0, 0.067, 0.025 / 0.514, 0.396, 0, 0.067, 0.024 | 8747 → 6188 | 1.83e-6 / 1.89e-6 | 0.874 / 0.821 | AR steps (FAIL p, intended); signed dE (effect > null, see below) |
| em2 | 0.967, 0.005, 0.022, 0.006, 0 (identical) | 3833 → 3200 | 3.57e-8 / 3.57e-8 | 1 / 1 | AR steps (intended) |
| im05 | 0.9982, 0, 0, 0.0018, 0 (identical) | 1579 → 1254 | 7.84e-12 / 7.81e-12 | 1 / 1 | AR steps (intended); signed dE (FAIL p, see below) |
| im2 | 0.9982, 0, 0, 0.0018, 0 (identical) | 1226 → 1131 | 1.86e-14 / 1.86e-14 | 1 / 1 | AR steps (intended) |

These items pass in all four settings: outcome fractions, final a, e, E_b and escaper v_inf of flyby / exchange, resonance lifetime, signed d|L|/|L0|. The p values (B vs A) are 0.83-1 for outcomes and 0.90-1 for the pooled distributions.

Items that do not pass:
1. **AR steps per scattering** (all settings, p ≈ 0): the secant root finding needs fewer AR steps per call. This is the purpose of the change, not a physical difference.
2. **em05 signed dE/E0**: "effect > null". The p value passes (Holm 0.79), but A' vs A has median difference exactly 0, because 27 % of A' scatterings are bitwise identical to A, so the null bound is 0. B − A median is 4.9e-11 against a median |dE| of 1.8e-6 (3e-5 relative). The null group cannot calibrate this item.
3. **im05 signed dE/E0**: Wilcoxon p = 2e-85. B − A median is +2.6e-14, which is 1.3e-3 of the median |dE| (7.8e-12); the median of |dE_B|/|dE_A| is 0.9997. This is a systematic shift of the rounding-level energy error with q = 1e-4: the secant stops the end-time iteration at a different point within the tolerance. Physically negligible: the outcomes and the final a / e are identical.

In em2, im05 and im2 the A' perturbation (b × (1 + 1e-13)) leaves every outcome unchanged, so the null bounds there are close to 0 and only bitwise-level effects can be compared. In em05 (resonant, chaotic) A' changes 12.6 % of outcomes and B 17.9 %. The outcome distributions still agree (χ² p 0.84).

![f06_scatter_outcomes.png](../figures/f06_scatter_outcomes.png)

*Figure f06: L3 outcome fractions per setting with binomial errors.*

![f07_scatter_cdfs.png](../figures/f07_scatter_cdfs.png)

*Figure f07: L3 CDFs of final a, e and escaper speed (em05, im05).*

![f08_scatter_signed_dE.png](../figures/f08_scatter_signed_dE.png)

*Figure f08: L3 paired differences of the signed energy error to A, A'−A and B−A (symlog x).*

## 3. Level 4 ensembles (`ens_ics.sh`, `ens_run.sh`, `ens_report.py`, `ens_stats.py`)

Initial conditions: `.build/val/ens/ic/<set>/<i>/`, mcluster seed 20261206 + i. Runs: `.build/val/ens/<set>/<i>_<group>/` (stdout, stderr, time_inner.txt, rc.txt, extra_opt.txt). Per index the order is A, then A' (reading r_out from A's stdout), then B. One run per run.sh call with 4 threads, except 4d indices 0-1, which ran two at a time with 2 threads each (a throughput test). Logs: `.build/val/ens/<set>.log`, `chain.log`. Reports: `.build/val/ens/<set>_report.md`.

### 3.1 4d: interrupt model (50 indices × 3)

IC: `mcluster -N 3000 -R 0.3 -P 1 -W 7 -f 1 -b 0.3 -C 5 -u 1 -Z 0.001`. Options: `-u 1 -b 450 -t 2 -o 0.25 -w 1 --detect-interrupt 1`, petar.<v>.base.

- A: runs reaching t_end 50 / 50; process time median 148.1 s (min 54.7, max 516.5), total 2.43 h
- Ap: runs reaching t_end 49 / 50; process time median 139.0 s (min 67.9, max 446.8), total 2.22 h
- B: runs reaching t_end 50 / 50; process time median 137.7 s (min 56.2, max 361.4), total 2.10 h
Indices not used for the tests (a group did not reach t_end): 21 (Ap)

#### 4d: tests (B = ALL vs A = ORIGINAL; A' = null)

| item | test | p (B vs A) | p Holm | p (A' vs A) | effect B vs A | effect A' vs A | null 95 % bound | verdict |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| runs not reaching t_end (all indices) | Poisson 1 MW 1 (totals 0 vs 0) | 1 | 1 | 1 | 0 | inf | 0 | pass |
| merger count per run | Poisson 0.706 MW 0.766 (totals 1413 vs 1392) | 0.766 | 1 | 0.323 | 0.0149 | 0.0375 | 0.0803 | pass |
| merger a (pooled) | KS 0.999 Kuiper 1 (n 1401 / 1380) | 0.999 | 1 | 0.994 | 0.0134 | 0.0143 | 0.0389 | pass |
| merger e (pooled) | KS 0.978 Kuiper 1 (n 1401 / 1380) | 0.978 | 1 | 0.967 | 0.0177 | 0.0185 | 0.0409 | pass |
| merger m1 + m2 (pooled) | KS 0.828 Kuiper 0.942 (n 1401 / 1380) | 0.828 | 1 | 0.757 | 0.0234 | 0.0253 | 0.0489 | pass |
| final N | MW 0.768 AD 0.766 | 0.766 | 1 | 0.309 | 0.0175 | 0.0581 | 0.132 | pass |
| abs(Error_cum)/abs(E0) | MW 0.32 AD 0.424 | 0.32 | 1 | 0.86 | 0.0585 | 0.00979 | 0.118 | pass |
| signed slow-down Error_cum/abs(E0) | Wilcoxon 0.304 | 0.304 | 1 | 0.976 | 1.68e-05 | 4.85e-06 | 4.88e-05 | pass |
| process time [s] | MW 0.227 AD 0.382 | 0.227 | 1 | 0.33 | 0.071 | 0.0573 | 0.136 | pass |

9 items, 9 pass, 0 not pass.

| median | n_merge | N_final | abs_err_cum |
| --- | --- | --- | --- |
| A | 29 | 2971 | 0.0001497 |
| Ap | 27 | 2973 | 0.0001393 |
| B | 29 | 2971 | 0.0001555 |

Note: A' index 21 hit the 10 min run.sh limit at t = 1.25 (of 2) after "Large AR step cluster" dumps (an ORIGINAL run). Index 21 is left out of the tests (counted in "runs not reaching t_end"); A and B of index 21 finished in 155 s and 188 s.

![f09_4d_mergers.png](../figures/f09_4d_mergers.png)

*Figure f09: 4d mergers per run, and CDFs of a and e at merger.*

### 3.2 4b: N = 4000, 40 % binaries, log-uniform a (30 indices × 3)

IC: `mcluster -N 4000 -P 0 -f 2 -m 0.08 -m 0.5 -m 100 -a -1.3 -a -2.3 -b 0.4 -d 3 -k 1e-4 -k 1e-2 -E 0 -R 0.8 -u 0 -C 5`, 800 binaries. Options: `-u 0 -b 800 -t 20 -o 1 -w 1`, petar.<v>.off. Curves (Lagrangian radii, core radius) are on t = 0, 1, …, 20.

- A: runs reaching t_end 28 / 30; process time median 170.5 s (min 128.4, max 273.7), total 1.37 h
- Ap: runs reaching t_end 29 / 30; process time median 180.9 s (min 136.4, max 397.8), total 1.55 h
- B: runs reaching t_end 30 / 30; process time median 169.7 s (min 121.3, max 244.1), total 1.49 h
Indices not used for the tests (a group did not reach t_end): 3 (A), 18 (A), 25 (Ap)

#### 4b: tests (B = ALL vs A = ORIGINAL; A' = null)

| item | test | p (B vs A) | p Holm | p (A' vs A) | effect B vs A | effect A' vs A | null 95 % bound | verdict |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| runs not reaching t_end (all indices) | Poisson 0.5 MW 0.161 (totals 2 vs 0) | 0.5 | 1 | 1 | 1 | 0.5 | 1 | pass |
| Lagrangian r_10 (t = 0..20) | bootstrap distance D 0.791, permutation p 0.563 | 0.563 | 1 | 0.969 | 0.791 | 0.431 | 1.32 | pass |
| Lagrangian r_50 | bootstrap distance D 0.782, permutation p 0.207 | 0.207 | 1 | 0.814 | 0.782 | 0.466 | 1.28 | pass |
| Lagrangian r_90 | bootstrap distance D 0.543, permutation p 0.319 | 0.319 | 1 | 0.981 | 0.543 | 0.208 | 0.85 | pass |
| core radius | bootstrap distance D 0.836, permutation p 0.482 | 0.482 | 1 | 0.797 | 0.836 | 0.624 | 1.42 | pass |
| bound pairs at t = 20 | MW 0.755 AD 0.851 | 0.755 | 1 | 0.815 | 0.0254 | 0.0192 | 0.106 | pass |
| E_b of bound pairs at t = 20 (pooled) | KS 1 Kuiper 1 (n 17864 / 17809) | 1 | 1 | 0.96 | 0.00261 | 0.00533 | 0.00842 | pass |
| escapers at t = 20 | Poisson 0.161 MW 0.451 (totals 2244 vs 2340) | 0.451 | 1 | 0.95 | 0.0428 | 0.0227 | 0.135 | pass |
| abs(Error_cum)/abs(E0) | MW 0.426 AD 0.639 | 0.426 | 1 | 0.972 | 0.0638 | 0.00343 | 0.164 | pass |
| signed slow-down Error_cum/abs(E0) | Wilcoxon 0.515 | 0.515 | 1 | 0.455 | 0.000294 | 0.000213 | 0.00109 | pass |
| process time [s] | MW 0.5 AD 0.608 | 0.5 | 1 | 0.368 | 0.0542 | 0.072 | 0.191 | pass |

11 items, 11 pass, 0 not pass.

| median | n_bin | n_esc | abs_err_cum |
| --- | --- | --- | --- |
| A | 658 | 83 | 0.0004968 |
| Ap | 658 | 82 | 0.000515 |
| B | 661 | 85 | 0.0008251 |

![f10_4b_lagrange.png](../figures/f10_4b_lagrange.png)

*Figure f10: 4b Lagrangian radii and core radius, median and 16-84 % band.*

![f11_4b_binaries.png](../figures/f11_4b_binaries.png)

*Figure f11: 4b bound pairs vs t, E_b CDF at t = 20, escapers vs t.*

### 3.3 4c: IMBH benchmark

Cut. Measured costs: about 180 s per 4d run, 240 s per 4b run, and an estimated 280 s per 4c run. The estimated total was 15 h with 4c at 10 per group, above the 14 h limit. The relay's rule is to cut 4c first. The 4c IMBH model is covered by step 1: null runs and cross-replay on identical states.

## 4. Anomalies

1. **4b index 0, B: |Error_cum| = 5.2e-3** (A 3.5e-5, A' 3.6e-4). It comes from one slow-down energy jump of −7.3e-3 between t = 4 and 6. PeTar wrote `hard_large_energy` dumps (A 0, A' 2, B 2). I replayed each dump with both builds (`hnb_replay`; `.build/val/ens/hle/`):

   | dump | n ptcl / groups | dE_SD ORIGINAL | dE_SD ALL |
   | --- | --- | --- | --- |
   | B 0 | 19 / 3 | −2.654941392e-4 | −2.654941393e-4 |
   | B 1 | 23 / 2 | −7.300223376e-3 | −7.300223399e-3 |
   | A' 0 | 17 / 3 | −2.861168e-4 | −2.861168e-4 |
   | A' 1 | 17 / 3 | −1.114007e-4 | −1.114007e-4 |

   ORIGINAL produces the same error on the same state to 8 digits. The jump is a property of that cluster state (slow-down energy correction in PeTar's original algorithm), not of the changes. AR steps on these dumps: ORIGINAL 52,540, ALL 32,822 (B states); 14,144 vs 11,090 (A' states).
2. **L3 em05 null degenerate** for signed dE (see 2).
3. **L3 im05 dE shift** of 1.3e-3 relative (see 2).
4. **4d A' index 21 timeout** (ORIGINAL; see 3.1).
5. **Interleaved stderr**: threads write the "Binary Merge" blocks of PeTar without a lock. In some 4d runs blocks are interleaved, so `ens_report.py` counts all "Binary Merge: time:" lines and parses a/e/mass only from clean blocks (1401 of 1413 in A, 1380 of 1392 in B on the 49 complete indices).
6. **Runs stopped by the 10 min limit**: all were ORIGINAL (A or A'), none ALL:
   - 4d A' index 21 (t = 1.25 of 2);
   - 4b A index 3 (t = 5);
   - 4b A index 18 (t = 0);
   - 4b A' index 25 (t = 16).

   Each one wrote `dump_large_step` dumps (a cluster with > 1e6 AR steps in one step). The other two groups of the same index finished normally, so a stall is a property of the realisation; A' runs the same code as A. Replays on these states (`.build/val/ens/hle/`, one thread):
   - 4b A index 3 and index 18: both builds exceed 140 s on the single dump.
   - 4b A' index 25 (6 dumps):

     | build | wall | AR steps |
     | --- | --- | --- |
     | ORIGINAL | 38.9 s | 7.65 million |
     | ALL | 38.3 s | 7.61 million |

     The energy errors per dump agree to 3-4 digits.

   These stalls are AR-step-bound states of the original algorithm, slowed down but not resolved, and ALL behaves the same on them. The count of runs not reaching t_end is an item in the tables: B 0 against A 2 in 4b, which passes. Indices with a stopped run are left out of the other items.

![f12_error_cum.png](../figures/f12_error_cum.png)

*Figure f12: |Error_cum / E0| per run; open squares = runs stopped by the 10 min limit (all ORIGINAL).*

## 5. Failed attempts and changes of plan

1. The cluster dumps of step 1 were made with `-w 0`, so there was no `input.par.hard`. The first replay loop failed. I made it with a `-w 1` one-step run (`.build/val/s1/par`) and copied it in.
2. The ALL profile run with `-o 18` hit the 10 min limit (realisation with a heavy IMBH cluster; see 1.1).
3. The first ensemble chain was started as a tool background job, which is limited to 2 h. I stopped it right after the start and relaunched it detached (`nohup setsid`); the partial 4b index 0 A run was deleted and redone.
4. J = 2 test (two runs at a time with 2 threads each, 4d indices 0-1): throughput about 110 s per run, no better than one run with 4 threads. The chain used one run at a time.
5. Time: measured costs were higher than estimated (4d about 9 min per index instead of about 5). The 4c ensemble was cut (see 3.3).
6. The first `ens_report.py` failed on interleaved merger blocks (see anomaly 5) and was fixed.

## 6. Files

In this folder:
- step 1: `s1_build_prof.sh`, `s1_runs.sh`, `s1_report.py`, `s1_dumps.sh`;
- L3: `l3_scatter.cxx`, `build_l3.sh`, `run_l3.sh`, `l3_report.py`;
- ensembles: `ens_ics.sh`, `ens_run.sh`, `ens_report.py`, `ens_stats.py`.

Data (not in git):
- `.build/val/pilot/s1*`, `.build/val/s1/` (`s1_report.md`, `rp/`);
- `.build/val/l3/`;
- `.build/val/ens/` (`ic/`, `4d/`, `4b/`, `hle/`, reports).
