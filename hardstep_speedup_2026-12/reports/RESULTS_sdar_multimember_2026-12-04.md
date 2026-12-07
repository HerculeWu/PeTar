# SDAR secant change: groups with 3-5 members, consolidated diff (2026-12-04)

User decision 2026-12-04 (17:20 Berlin): "test first, then commit together". The SDAR change "V2-2 + fallback" (`RESULTS_sdar_change_2026-12-04.md`) stays **uncommitted** in the SDAR working tree (branch `stig/ar-accel`). This round tests how to treat groups with 3 or more members and prepares one consolidated diff for approval. **The SDAR working tree was not touched in this round**; candidates ran on copies under `.build/tsmm/`.

## Result

| candidate | n > 2 groups | accuracy (clusters, synthetic, chains) | hard step vs macro off: benchmark / old / p100 |
| --- | --- | --- | --- |
| (a) as specified (working tree) | secant, fallback A and B | pass | 0.883 / 0.806 / **1.090** |
| **(b) fallback B only for 2 members** | secant, fallback A | **pass** | **0.792 / 0.777 / 0.851** |
| (c) secant only for 2 members | original logic | pass (= V0 by construction) | 0.805 / 0.793 / 0.881 |
| (d) scaled threshold | - | not built: only needed if (b) failed | - |

**Recommended: (b).** It passes every accuracy check and is the fastest on all three dump sets (AR time 0.53 / 0.44 / 0.84 of macro off). Consolidated diff (working tree + (b)): `reports/sdar_time_sync_secant_consolidated.diff` (3 files, 307 added lines); the step from the working tree alone: `reports/sdar_multimember_increment.diff` (one file, +12 / -3 lines in `time_sync_secant.h`). It is not applied to the SDAR working tree and nothing is committed in SDAR.

What (b) changes against the working tree: in `integrateToTimeSecantWithFallback`, after fallback A, groups with `n > 2` run the secant core directly (no call-start backup, no fallback B); a new counter `TimeSyncSecantCount::secant_multi` counts these calls (also counted in `secant`). Two-member groups are unchanged.

## How the candidates were compared

- Diagnostic copy `.build/tsmm/sdar_mm` (working tree + switch `TS_MM_MODE` = 0 (a), 1 (b), 2 (c), 9 original; not part of the change). With `TS_MM_COMPARE=1` every call with at least `TS_MM_NMIN` members is run three times from the same start state: reference (original logic, ds and ds_scale / 16), secant core without fallback B (S), original logic (V0); the V0 result is kept. Every candidate's result for a call is exactly S's or V0's, so (a), (b), (c) are built offline per call (`mm_compare.py`).
- Check of the restore: with `TS_MM_NMIN=2` (all calls compared, V0 kept) the final states of all 1280 + 576 + 576 cluster dumps are bitwise equal to the macro-off replay. So the three runs per call start from identical states.
- Errors per call: position = max over member pairs of abs(dr_ij)/abs(r_ij) against the reference, time-aligned by v_ij dt; energy = abs(dE/E_pot) of the call (slow-down energy). Acceptance as before: ratio of the 50 % and 99 % quantiles to V0 <= 1, or the 95 % bootstrap interval includes 1; end time hit (abs(t - t_end) <= 1.1e-16) in 100 % of calls. Calibration half = even dump index, evaluation half = odd (nothing in (b) is calibrated; (d) would have used the split).

## Accuracy: cluster dumps (all AR calls of the three dump sets)

Calls: benchmark 17,793 (n = 3: 1001, n = 4: 3), old 9617 (781 / 20), p100 21,898 (4558 / 658, n = 5: 61). No interrupt in any compared call.

Evaluation half, groups with 3 or more members (full tables incl. calibration half and per n: `reports/mm_cluster_2026-12-04.txt`):

| set | calls | cand. | secant used | steps (V0 = 1) | pos 50 % | pos 99 % | dE 50 % | dE 99 % | end time hit |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| benchmark | 408 | a | 46.6 % | 1.686 | 0.88 [0.72, 0.96] | 1.00 | 0.63 [0.44, 0.89] | 1.00 | 100 % |
| | | b | 87.3 % | 0.913 | 0.66 [0.44, 0.75] | 1.00 | 0.57 [0.40, 0.76] | 1.00 | 100 % |
| old | 432 | a | 60.9 % | 1.039 | 0.98 [0.83, 1.12] | 1.00 | 0.88 [0.78, 1.04] | 1.00 | 100 % |
| | | b | 81.5 % | 0.661 | 0.93 [0.77, 1.05] | 1.00 | 0.88 [0.78, 1.04] | 1.00 | 100 % |
| p100 | 2867 | a | 22.5 % | 1.304 | 0.65 [0.61, 0.72] | 1.00 | 0.93 [0.69, 0.98] | 1.00 | 100 % |
| | | b | 82.0 % | 0.947 | 0.42 [0.37, 0.46] | 1.00 | 0.39 [0.36, 0.52] | 1.00 | 100 % |

(c) is V0 for these calls (all ratios 1.00). Every cell of every table (both halves, n = 2, 3, 4, 5, 3+) passes for (a), (b) and (c). Calls where (b) is more than 2x worse than V0 and above the floor (largest V0 error at kappa < 0.01: position 3.2e-14, energy 2.2e-11): 0 in all cluster sets.

Why fallback B gains nothing for n > 2 (whole sets): S exceeds 3.9e-15 in 50 % (benchmark), 48 % (old), 66 % (p100) of the non-gated calls; V0 also exceeds it in 98-100 % of those, and its median dE there is equal or larger (3.3e-13 vs 3.2e-13; 1e-12 vs 4.1e-13; 2.5e-13 vs 1e-13). Steps per call V0 / S / (a) / (b): benchmark 50.2 / 43.0 / 76.8 / 44.1; old 13.5 / 6.6 / 14.4 / 8.3; p100 93.0 / 86.2 / 120.1 / 87.3.

## Accuracy: synthetic hierarchical groups (isolated, `mm_replay`)

Systems: `bin` IMBH (150 m*) + star-star binary (a_in = 2e-4) on a = A0 = 0.00535; `two` IMBH + star (a = A0) + star (a = 4 A0); `quad` IMBH + binary on A0 + star at 4 A0 (3 and 4 members). Eccentricities (e_in, e_out) = (0.1, 0.1), (0.5, 0.3), (0.9, 0.3); inclination 30 deg. Group re-created every tree step 2^-9 with its time offset (as rf_replay longkep).

Per call (2 starts x 5000 calls per case, call length 2^-16 and 2^-19, V0 chain): 18 cases, (a), (b), (c) pass in all of them. Ratios of (b): position 50 % 0.91-0.99, 99 % 0.58-1.01; energy 50 % 0.78-1.00, 99 % 0.20-1.01 (largest 1.01 [1.00, 1.02], two 0.9/0.3 L = 2^-16; interval includes 1). End time hit 100 %. Calls more than 2x worse than V0 and above the floor: (b) up to 10 of 10,000 (quad 0.5/0.3, 2^-19), (a) up to 8; all of them at round-off level (position <= 3.9e-13, dE <= 2.5e-11, V0's 99 % quantile in the same set is larger). Table: `reports/mm_synth_2026-12-04.txt`.

Note: in the `two` cases the call is much shorter than ds, so the ds/16 reference takes almost the same steps as V0 (9.4 vs 9.6) and is not more accurate; there all errors are round-off (energy 1e-13).

Long chains (2 starts x 1e5 calls of 2^-16 per case and candidate; reference = V0 with ds/16; `reports/mm_chain_2026-12-04.txt`):

| case | V0 steps/call | (a) | (b) | max abs(dE/E) V0 / (a) / (b) | inner da/a vs ref V0 / (a) / (b) | outer da/a vs ref V0 / (a) / (b) |
| --- | --- | --- | --- | --- | --- | --- |
| bin 0.1/0.1 | 13.39 | 7.84 | 7.81 | 9.2e-13 / 1.7e-12 / 8.6e-13 | 9.2e-10 / 6.5e-10 / 4.1e-10 | 9.2e-12 / 6.1e-12 / 3.9e-12 |
| bin 0.5/0.3 | 13.27 | 10.25 | 9.02 | 4.0e-10 / 4.0e-10 / 4.0e-10 | 6.3e-7 (all) | 4.9e-9 / 4.9e-9 / 4.8e-9 |
| bin 0.9/0.3 | 13.79 | 17.07 | 9.14 | 6.9e-4 / 9.3e-4 / 1.0e-3 | 0.059 / 0.047 / 0.039 | 2.0e-3 / 1.5e-3 / 1.6e-3 |
| quad 0.1/0.1 | 14.02 | 8.06 | 8.05 | 1.1e-12 / 1.2e-12 / 1.2e-12 | 1.5e-9 / 8.7e-10 / 9.1e-10 | 1.0e-11 / 6.0e-12 / 5.5e-12 |
| quad 0.5/0.3 | 13.80 | 10.08 | 9.54 | 4.0e-11 / 3.9e-11 / 4.0e-11 | 6.9e-8 / 6.7e-8 / 7.3e-8 | 2.3e-9 / 2.3e-9 / 2.4e-9 |
| quad 0.9/0.3 | 14.43 | 17.25 | 9.68 | 6.5e-4 / 3.3e-4 / 3.6e-4 | 0.029 / 0.040 / 0.025 | 4.9e-4 / 1.1e-3 / 1.4e-3 |
| two 0.1/0.1 | 9.61 | 3.49 | 3.49 | 2.6e-13 / 1.4e-13 / 1.4e-13 | 1.0e-12 / 6.7e-13 / 6.7e-13 | 1.1e-12 / 5.6e-13 / 5.6e-13 |
| two 0.5/0.3 | 12.02 | 3.81 | 3.81 | 3.0e-13 / 4.7e-13 / 4.7e-13 | 7.3e-12 / 3.1e-12 / 3.1e-12 | 2.8e-11 / 1.1e-11 / 1.1e-11 |
| two 0.9/0.3 | 12.36 | 4.83 | 4.31 | 2.7e-9 (all) | 3.0e-9 (all) | 1.7e-8 (all) |

No end-time miss in any chain. (c) chains are bitwise equal to V0 (all calls have n > 2). With e_in = 0.9 V0 itself loses energy at the 1e-4 level (the ds/16 reference: 1e-11), and two starts are too few to compare, so I ran 12 starts x 1e5 calls for V0, (a), (b) (max abs(dE/E) per start, median ratio to V0 with 95 % bootstrap): bin 0.9/0.3: (a) 0.99 [0.96, 1.08], (b) 0.93 [0.85, 1.07]; quad 0.9/0.3: (a) 0.85 [0.47, 1.61], (b) 1.02 [0.52, 1.12]. Not worse than V0. Steps per call there: V0 13.6 / 14.3, (a) 15.2 / 16.0 (slower than V0), (b) 9.1 / 9.7.

Reversibility (4 starts x 2000 calls forward, velocities reversed, 2000 back; distance from the start, time-aligned): (b) equal to V0 within the scatter in all 6 cases, e.g. bin 0.5/0.3 median 5.8e-9 vs 5.9e-9, quad 0.5/0.3 2.9e-9 vs 2.5e-9 (max 6.9e-9 vs 6.6e-9), two 0.5/0.3 6.4e-13 vs 4.4e-13 (round-off), e_in = 0.9 cases identical to 2 digits (0.0023 / 0.0014, dominated by the slow-down of the eccentric inner binary, same for all candidates).

## Speed: saved clusters (one thread, identical states, median of 3 interleaved rounds)

| dump set | build | hard wall [s] [min, max] | vs off | AR time [s] | vs off | AR steps |
| --- | --- | --- | --- | --- | --- | --- |
| benchmark (1280) | macro off | 4.127 [3.918, 4.136] | 1 | 1.853 | 1 | 272,769 |
| | (a) working tree | 3.644 [3.418, 3.657] | 0.883 | 1.320 | 0.712 | 154,572 |
| | (b) consolidated | 3.269 [3.096, 3.276] | **0.792** | 0.973 | 0.525 | 121,986 |
| | (c) diag. copy | 3.324 [3.143, 3.389] | 0.805 | 1.028 | 0.555 | 128,195 |
| old (576) | macro off | 2.288 [2.179, 2.299] | 1 | 0.894 | 1 | 130,352 |
| | (a) working tree | 1.845 [1.756, 1.888] | 0.806 | 0.446 | 0.499 | 55,904 |
| | (b) consolidated | 1.778 [1.683, 1.783] | **0.777** | 0.391 | 0.438 | 50,967 |
| | (c) diag. copy | 1.815 [1.739, 1.831] | 0.793 | 0.426 | 0.476 | 55,235 |
| p100 (576) | macro off | 14.410 [13.673, 14.453] | 1 | 12.492 | 1 | 702,807 |
| | (a) working tree | 15.703 [15.246, 16.107] | 1.090 | 13.807 | 1.105 | 711,295 |
| | (b) consolidated | 12.258 [12.255, 12.978] | **0.851** | 10.487 | 0.840 | 542,303 |
| | (c) diag. copy | 12.691 [12.667, 13.405] | 0.881 | 10.895 | 0.872 | 572,365 |

The diagnostic copy's (a) and (b) match the real builds within 2 % (`reports/mm_timing_2026-12-04.txt`). Final states of the consolidated build are bitwise equal to the diagnostic copy's (b) on all 2432 dumps. Cores 0-3 before each round: busiest thread 13 % (gnome-system-monitor), none at 100 % (`.build/tsmm/cores.log`).

## Checks of the consolidated version (`.build/tsmm/final`, built against `.build/tsmm/sdar_final`)

| check | result |
| --- | --- |
| the diff applied to SDAR HEAD (910183f) reproduces `sdar_final/src` | yes |
| PeTar machine code, macro off, vs `.build/tsync/petar.off` | 0 differing instructions (only data addresses shift: the longer SDAR path string in assertion messages) |
| IMBH t = 18 final snapshot (data.0, data.1), macro off | bitwise = step-1 baseline (md5 of `.build/araccel/snap/new_imbh1`) |
| cluster dumps, macro off (1280 / 576 / 576) | bitwise = `.build/tsync` macro-off replay |
| recorded calls macro off, and macro on with runtime off (16,746 each) | bitwise = previous round (all columns except the wall-clock column) |
| two-member replay with the macro (real old / new, synthetic 1-7: 36,387 calls) | bitwise = previous round (path, end state, dE, trials) |
| twin t = 18, hard wall, 3 runs each (interleaved) | off 4.06 [3.98, 5.40] s, on 4.04 [4.03, 4.40] s: not slower (previous round, working tree: off 4.30, on 4.26) |
| `--detect-interrupt 1`, base (mergers), t = 2 | ends normally (rc 0), 40 mergers, N = 2960. Previous round: on 28, off standard start 33, off runs 25-38; 40 is above that range. The merger count follows the trajectory; I did not run more starts to place it |
| `--detect-interrupt 1`, bse, t = 1 | ends normally (rc 0), N = 2999 (previous round: on 2997, off 2996) |

## Files

- Consolidated diff: `reports/sdar_time_sync_secant_consolidated.diff`; increment over the working tree: `reports/sdar_multimember_increment.diff`. SDAR copies: `.build/tsmm/sdar_final` (consolidated), `.build/tsmm/sdar_mm` (diagnostic, not part of the change).
- New: `mm_replay.cxx` (synthetic hierarchical groups: chain, revers), `build_mm.sh`, `run_mm.sh` (cmp, synth cmp|chain|chain12|rev, timing, final), `mm_compare.py`, `mm_chain.py`, `mm_timing.py`. Changed: `ts_cluster_replay.cxx` (`-DTS_MM`: record tag, per-call log), `build_ts.sh` (`SDAR_PREFIX`, `TS_B`), `test3_ts.sh` (`TS_B`).

```
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/build_mm.sh                                   # diagnostic copy
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_mm.sh cmp 0|1|2 2                          # cluster per-call
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_mm.sh synth cmp | synth chain bin|two|quad | synth chain12 | synth rev
python3 PeTar/test/stig/ar_rootfind/mm_compare.py cluster|synth; python3 PeTar/test/stig/ar_rootfind/mm_chain.py
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/build_mm.sh $PWD/.build/tsmm/sdar_final/src final
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_mm.sh timing 1|2|3; python3 PeTar/test/stig/ar_rootfind/mm_timing.py
SDAR_PREFIX=../.build/tsmm/sdar_final TS_B=.build/tsmm/final tools/run.sh -- bash PeTar/test/stig/ar_rootfind/build_ts.sh off|on|int
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_mm.sh final
TS_B=.build/tsmm/final bash PeTar/test/stig/ar_rootfind/test3_ts.sh twin|int                   # not inside run.sh
```

## Failed attempts and problems (kept on record)

- First cluster comparison with `TS_MM_NMIN=3`: the two-member calls then followed (a), so the trajectory was not the macro-off one and the restore could not be checked bitwise. Rerun with `TS_MM_NMIN=2` (all calls compared, V0 kept); those records are the ones used.
- `mm_chain.py` first used a row length of 37 and a wrong file-name slice (one row has 38 doubles); fixed, and the header comment of `mm_replay.cxx` corrected.
- Snapshot check: the first run with `-w 1` wrote group information (`write-group-info 1`), so data.1 differed from the baseline (which has it off); rerun with `--write-group-info 0` is bitwise equal. `bench_imbh_king.py` without `-w 1` writes no snapshot.
- The candidate (d) (fallback B for n > 2 with a per-call scaled threshold) was not built: the brief made it conditional on (b) failing accuracy.
- The first twin/interrupt batch ran in one background command with a 10-minute limit and was stopped after 3.5 twin runs (each run takes about 2.5 min of wall time); the unfinished `on.run1` was redone. The `int` part of `test3_ts.sh` used paths relative to `.build/tsync` and would have failed for `TS_B=.build/tsmm/final`; changed to absolute paths before it ran.
