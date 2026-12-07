# SDAR change: secant end-time synchronisation "V2-2 + fallback" (2026-12-04)

Approved by the user on 2026-12-04 (14:47 Berlin): implement V2-2 + fallback (replay variant of `RESULTS_rootfind_reversibility_2026-12-04.md`, section D) as a real SDAR change on local branch `stig/ar-accel`. **The SDAR change is in the working tree and not committed**, waiting for the user's approval of the diff. Full diff: `reports/sdar_time_sync_secant.diff` (3 files, 67 lines in two old files, one new file).

## Main results

1. **The real SDAR code equals the replay model bit for bit.** On all 36,387 recorded and synthetic two-member calls (real old and new seed, synthetic sets 1-4, Kepler sets 5-7), every call takes the same path (secant / fallback A / fallback B) as the offline model, and the end state, dE, time miss and trial count are bitwise equal. So every number of round 3's section D holds for the real code: trials per call 4.67 (old) and 4.50 (new) against 13.5 / 13.3 for V0; fallback A 7.6 % / 6.1 %; fallback B 1 call per set; accuracy ratios to V0 position 50 % 0.96-0.98, 99 % 1.00; energy 50 % 0.81-0.82, 99 % 1.00. End time hit in 100 % of calls (abs(time miss) ≤ time_error_max = 1.1e-16).
2. **Macro off: same behaviour as before.** Machine code of PeTar equal to the step-1 build (0 differing instructions); IMBH t = 18 final snapshot bitwise equal to the step-1 baseline; 1280 + 576 cluster dumps bitwise equal to the step-1 direct replay; recorded calls bitwise equal to round 3's V0 (also with the macro on and the runtime switch off). Sanitizer contract test passes with the macro off and on.
3. **Cluster dumps show a problem the two-member replay could not show: fallback B in 3-5 member groups.** There the threshold 3.9e-15 (calibrated on two-member calls) fires in 49-60 % of the secant calls, and in about 99 % of those V0 itself also exceeds it (V0's median dE on the redone calls is 4e-13, larger than the secant's). The redo then costs a full V0 call and gains nothing. In two-member groups inside clusters it fires in 1.7-4.1 % (round 3: 0.01 %), with V0 also above the threshold in 72-77 % of them.
4. **Speed on saved clusters (one thread, identical states, median of 3):** hard step 0.854 and 0.805 of the baseline on the benchmark and old dump sets (AR time 0.69 and 0.50), but **1.107 on the costly p100 dumps (AR time 1.126)**. Two diagnostic variants (not in the SDAR diff, measured on a patched copy): fallback B only for two-member groups gives 0.814 / 0.779 / **0.894** (AR 0.55 / 0.44 / 0.88); the secant only for two-member groups gives 0.839 / 0.813 / 0.927.
5. **Full runs (macro on):** twin hard step not slower (4.26 s vs 4.30 s, median of 3). IMBH t = 18 Error_cum median 3.4e-5 over 6 starts against the baseline 2.9e-5 over 7 (ranges 6.9e-6 to 8.2e-5 against 7.0e-6 to 7.9e-5): not worse within the scatter. Interrupt runs (mergers, stellar evolution) end normally. **The p100 start did not finish within the 10-minute limit twice** (baseline 207 s hard step); it progresses (t = 16.25 after 600 s), so it is a slow trajectory, not a hang, but I could not attach a debugger to confirm.

## What the change does

- `SDAR/src/AR/time_sync_secant.h` (new): parameters, counters, the aiming state (V2-2: first piece ds = (t_end - t) g / 2, last piece first guess (t_end - t) g, secant with bracket, bisection), the kappa function and the wrapper with fallbacks A and B.
- `symplectic_integrator.h` (58 lines, all inside `#ifdef AR_TIME_SYNC_SECANT`): manager member `time_sync_secant` (excluded from `writeBinary` / `readBinary`, so parameter files stay compatible), `integrateToTime` becomes the wrapper and the old body becomes `integrateToTimeCore(t_end, use_secant)`, 4 hooks in the loop (start of trial, ds choice, end check, reset after an interrupt).
- `profile.h` (9 lines): counters `profile.time_sync` (secant, fallback_kappa, fallback_energy, check_skipped, alt_only, kappa_only).
- Switch: compile with `-D AR_TIME_SYNC_SECANT` (needs AR_TTL). Runtime: `manager.time_sync_secant.enabled` (**default on when the macro is on**), `kappa_max` = 0.1, `energy_error_max` = 3.9e-15.
- Fallback A: kappa = dt × max over member pairs of max(abs(v)/abs(r), sqrt(G m / r^3)) > kappa_max → original logic for the call.
- Fallback B: abs(dE_slowdown / E_pot) of the call > energy_error_max → restore the call-start state and redo with the original logic. Restored: `backupIntData` (stack array, as SDAR's own step backup), the binary tree (orbits and slow-down factors; stack array, copy assignment), `info.ds`, `info.fix_step_option`. The profile keeps the steps of both runs. Not checked if the call had an interrupt (state not restorable; counted as check_skipped, 0 in all tests here).
- No heap allocation added. PeTar source unchanged; build with `CXXFLAGS="-D AR_TIME_SYNC_SECANT" ./configure ...`.

## Tests

| test | result |
| --- | --- |
| SDAR sanitizer contract, macro off | pass |
| same, macro on (both test programs built with the macro) | pass |
| PeTar machine code, macro off, vs step-1 build | 0 differing instructions |
| IMBH t = 18 final snapshot (data.0, data.1), macro off | bitwise = step-1 baseline (`.build/araccel/snap/new_imbh1`) |
| cluster dumps, macro off (1280 benchmark, 576 p100) | bitwise = step-1 direct replay |
| recorded calls, macro off / macro on + runtime off | 16,746 of 16,746 bitwise = round 3's V0 |
| manager parameter file read with the macro on | correct (replays reproduce) |

### Test 2: replay with the real SDAR code (macro on)

| set | calls | path, end state, dE, trials equal to model | secant / A / B | end time hit |
| --- | --- | --- | --- | --- |
| real old | 16,746 | all | 15,476 / 1269 / 1 | 100 % |
| real new | 12,641 | all | 11,866 / 774 / 1 | 100 % |
| syn e = 0.99 peri | 2000 | all | 0 / 2000 / 0 | 100 % |
| syn flybys | 2000 | all | 447 / 1551 / 2 | 100 % |
| syn kappa 0.3-3 | 2000 | all | 0 / 2000 / 0 | 100 % |
| syn kappa 1e-6..1e-3 | 2000 | all | 2000 / 0 / 0 | 100 % |
| Kepler e = 0.5 / 0.91 / 0.99 | 3 × 4000 | all | 3333 / 667 / 0; 3506 / 494 / 0; 3519 / 481 / 0 | 100 % |

Round-3 statistics of the real code (ratios to V0, 95 % bootstrap): `reports/ts_compare_2026-12-04.txt`. Identical to round 3's table D, for example eval-old: 6 of 6 failing calls caught, fallback 7.63 % / 0.00 %, trials 4.67, position 0.96 [0.94, 0.98] / 1.00, energy 0.82 [0.80, 0.86] / 1.00.

**Alternative criterion (record only, dt g > regular ds):** disagrees with kappa > 0.1 in 1232 of 16,746 old calls (kappa only 1230, alternative only 2) and 745 of 12,641 new calls (739 / 6). Cluster dumps: 931 / 565 (benchmark), 658 / 301 (old), 1515 / 1541 (p100). The alternative is not a substitute for the kappa gate.

### Cluster dumps (all group sizes, one pass)

| dump set | AR calls: secant / A / B | final states on = off bitwise | max rel. position difference |
| --- | --- | --- | --- |
| benchmark (1280) | 16,045 / 1063 / 685 | 870 | 5.4e-13 |
| old (576) | 8254 / 792 / 571 | 350 | 9.9e-13 |
| p100 (576) | 16,754 / 1867 / 3277 | 278 | 9.8e-11 |

Fallback B by group size (diagnostic copy with a per-call log):

| dump set | members | secant calls | redone by B | V0 also > 3.9e-15 | steps: secant / redone (secant + V0) |
| --- | --- | --- | --- | --- | --- |
| benchmark | 2 | 15,876 | 269 (1.7 %) | 195 | 3.9 / 4.7 + 12.2 |
| benchmark | 3 | 851 | 414 (48.6 %) | 407 | 49.8 / 72.7 + 78.7 |
| p100 | 2 | 15,645 | 639 (4.1 %) | 491 | 3.9 / 4.1 + 11.3 |
| p100 | 3 | 3983 | 2399 (60.2 %) | 2369 | 31.5 / 41.6 + 47.4 |
| p100 | 4 | 396 | 235 (59.3 %) | 231 | 160.5 / 217.3 + 224.1 |
| p100 | 5 | 7 | 4 | 3 | 433 / 671 + 676 |

### Test 3: full runs (macro on)

| test | result |
| --- | --- |
| imbh_twobody_accuracy.py, AR, e = 0.5 / 0.9 | da/a 3.484e-9 / 7.707e-10, dE as off (equal to the printed digits) |
| --detect-interrupt 1, base (mergers), t = 2 | ends normally, 28 mergers (off, standard start: 33; off runs scatter 25-38) |
| --detect-interrupt 1, bse, t = 1 | ends normally, 2997 stars (off: 2996) |
| twin t = 18, hard wall, 3 runs each | off 4.30 [4.16, 4.38] s, on 4.26 [4.22, 4.56] s |
| IMBH standard start, 2 runs each | off 43.2 s, Error_cum 2.93e-5; on 51.7 s, Error_cum -8.20e-5 (other trajectory) |

IMBH t = 18, Error_cum and hard wall per start (baseline from `RESULTS_ar_accel.md`, same inputs):

| start | baseline Error_cum | on Error_cum | baseline hard wall [s] | on hard wall [s] |
| --- | --- | --- | --- | --- |
| standard | 2.93e-5 | -8.20e-5 | 41.5 | 51.7 |
| p100 | -9.12e-6 | timeout (600 s, reached t = 16.25) | 207 | > 600 |
| p5000 | -8.29e-6 | -1.72e-5 | 41.6 | 137.9 |
| q300 | -5.76e-5 | 6.92e-6 | 235 | 240 |
| q1500 | 7.87e-5 | 2.88e-5 | 157 | 150 |
| q4000 | 7.01e-6 | -3.96e-5 | 52 | 393 |
| q7000 | -3.18e-5 | 5.47e-5 | 214 | 123 |

abs(Error_cum) median: baseline 2.9e-5 (7 starts), on 3.4e-5 (6 starts). As in `RESULTS_ar_accel.md`, these t = 18 wall times follow the trajectory and cannot judge the speed; the same-state test (test 4) is the fair one.

### Test 4: speed on saved clusters (one thread, median of 3 interleaved rounds)

| dump set | build | hard wall [s] [min, max] | vs off | AR time [s] | vs off | AR steps |
| --- | --- | --- | --- | --- | --- | --- |
| benchmark (1280) | off | 3.970 [3.888, 4.291] | 1 | 1.804 | 1 | 272,769 |
| | on | 3.391 [3.379, 3.744] | 0.854 | 1.242 | 0.688 | 154,572 |
| | B only for 2 members (diag.) | 3.230 | 0.814 | 0.984 | 0.546 | 121,986 |
| | secant only for 2 members (diag.) | 3.332 | 0.839 | 1.050 | 0.582 | 128,195 |
| old (576) | off | 2.203 [2.149, 2.251] | 1 | 0.866 | 1 | 130,352 |
| | on | 1.772 [1.719, 1.879] | 0.805 | 0.433 | 0.500 | 55,904 |
| | B only for 2 members (diag.) | 1.717 | 0.779 | 0.381 | 0.441 | 50,967 |
| | secant only for 2 members (diag.) | 1.792 | 0.813 | 0.430 | 0.497 | 55,235 |
| p100 (576) | off | 13.773 [13.559, 13.930] | 1 | 11.967 | 1 | 702,807 |
| | on | 15.252 [15.151, 15.366] | **1.107** | 13.474 | **1.126** | 711,295 |
| | B only for 2 members (diag.) | 12.315 | 0.894 | 10.543 | 0.881 | 542,303 |
| | secant only for 2 members (diag.) | 12.762 | 0.927 | 11.004 | 0.920 | 572,365 |

AR time = time in the AR parts of the hard step (`STIG_PROF_TOC(ar)`). Cores 0-3 before each round: busiest thread 26 % (chrome) and evince at 5-11 %, none at 100 % (`.build/tsync/cores.log`). The diagnostic variants run on a patched copy with a per-call log, so they carry a small extra cost; their accuracy on multi-member groups was **not** tested.

## Open decision for the user

Follow-up 2026-12-04: tested in `RESULTS_sdar_multimember_2026-12-04.md`; (b) passes and is fastest, consolidated diff prepared.


Fallback B as specified makes the costly p100 clusters 11 % slower, because in 3-5 member groups it redoes about half the calls without benefit. Options: (a) keep as specified; (b) fallback B only for two-member groups (the case it was calibrated on); (c) the secant only for two-member groups (the only case validated for accuracy). (b) and (c) need an accuracy check on multi-member groups before use. I did not change the approved behaviour.

## Commands

```
tools/run.sh -- PeTar/test/stig/contracts/SDAR/hermite_sanitizer/run_test.sh
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/build_ts.sh off|on|int
tools/run.sh -- bash PeTar/test/stig/ar_rootfind/run_ts.sh calls|callsoff|cluster 1|timing4 <round>
python3 PeTar/test/stig/ar_rootfind/ts_compare.py 1.1102230246251565e-16
bash PeTar/test/stig/ar_rootfind/test3_ts.sh acc|int|twin|imbhstd|imbh     # not inside run.sh
```

New in this folder: `ts_cluster_replay.cxx` (cluster replay with AR time and path counts; `-DTS_DIAG` writes the per-call log of the diagnostic copy), `ts_compare.py`, `build_ts.sh`, `run_ts.sh`, `test3_ts.sh`; `rf_replay.cxx` records the path of each call when built with the macro (column 34). Diagnostic copy of SDAR: `.build/tsync/sdar_diag` (not part of the change).

## Failed attempts and problems (kept on record)

- First version copied the binary tree with `memcpy` behind a `static_assert(std::is_trivially_copyable)`. It failed to compile in PeTar (`PtclHard` has a user-defined assignment). Replaced by element-wise copy assignment into a stack array; the macro-on sanitizer test was rerun with the final code.
- The summary lines of `test3_ts.sh` picked the `.json` file instead of the run folder and printed empty fields; the values above were read from the run folders.
- p100 IMBH start: two runs stopped by the 10-minute limit. I could not attach gdb (ptrace not permitted), so a hang inside one AR call is not excluded by a stack trace; the output times kept advancing (t = 14 at 180 s, t = 16.25 at 600 s).
- One `rm` of temporary assembly files was refused by the safety check; rewritten with a guarded path.
