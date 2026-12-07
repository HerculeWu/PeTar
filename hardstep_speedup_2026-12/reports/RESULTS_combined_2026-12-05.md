# Combined patch: AR end-time secant + Hermite neighbour force (2026-12-05)

The user asked for one patch combining the end-time root finding (SDAR 9e9697a) and the Hermite neighbour-force work A + B + C(Q) + E (SDAR 585ca30, PeTar b0183623), and for the total speed-up over the original. SDAR repository not touched (both commits already on local `stig/ar-accel`). Nothing pushed.

## Main results

1. **Total hard-step speed-up on the same cluster states (one thread): 1.86x / 2.03x / 1.21x** (benchmark / old / p100), i.e. ALL / ORIGINAL = **0.538 [0.525, 0.541] / 0.492 [0.487, 0.499] / 0.829 [0.809, 0.863]**.
2. The two parts add up roughly: secant alone 0.786 / 0.762 / 0.898, Hermite alone 0.767 / 0.712 / 0.927. On p100 the AR part dominates, so the gain there is smaller.
3. **With all new macros off, the patched code is the original:** machine code of the replay program equal (43,944 instructions, 0 differ; only the SDAR path in assert strings differs), final states and per-cluster dE / E_pot bitwise equal on 1280 + 576 + 576 clusters.
4. **Accuracy is unchanged.** Per-cluster |dE| / |E_pot| at 50 % and 99 %: ratio to ORIGINAL 1.000 on all sets (CI [0.992, 1.000] at most). Positions differ by at most 5e-11 r_rms (p100, from the secant). Two-body test: equal in all printed digits. Interrupt runs (base, bse) end normally.

## 1. The patch

Bases (the reproducibility-fix state): **SDAR 910183f** (out-of-bounds fixes, before the secant change) and **PeTar bbaf4b1f** (r_min_mass workaround dropped; the PeTar side of the step-1 baseline in `RESULTS_ar_accel.md`).

| file | from → to | files | lines |
| --- | --- | --- | --- |
| `reports/sdar_all.diff` | SDAR 910183f → 585ca30, `src/` | 5 | +420 / -0 |
| `reports/petar_all.diff` | PeTar bbaf4b1f → b0183623, 6 needed files | 6 | +1043 / -0 |

SDAR (+420): `AR/time_sync_secant.h` (new, 240), `AR/symplectic_integrator.h` (+58), `AR/profile.h` (+9, secant path counters), `Hermite/hermite_nb_q.h` (new, 88), `Hermite/hermite_integrator.h` (+25).

PeTar (+1043): `hermite_nb_q.hpp` (196, AVX2 kernel and block type), `hermite_nb_soa.hpp` (333, scalar pair `pairSoA`, which the Q path uses), `hermite_nb.hpp` (165, `far()` and the far-pair potential), `hermite_interaction.hpp` (+83, hooks), `changeover.hpp` (+6, getters `getNorm` / `getCoff` / `getPotOff`), `hard_breakdown_profile.hpp` (260, timers).

The rest of bbaf4b1f..b0183623 is **left out**: the tidal-tensor option (`ar_pert_tensor.hpp`, its hooks in `ar_interaction.hpp` and `petar.hpp`, `configure*`, `Makefile.in`), the timer calls in `hard.hpp` and `ar_interaction.hpp`, one comment line, and the test files.

**Measurement-only parts. They are included in the patch, because the needed files use them, and without their macros they compile to nothing:**

| part | macro | where |
| --- | --- | --- |
| rdtsc hard-step timers (`HBP_PAIR` etc.), whole file | `HARD_BREAKDOWN_PROFILE` | `hard_breakdown_profile.hpp` (260 lines), included by `hermite_interaction.hpp` / `hermite_nb_soa.hpp` |
| pair counters `HNB_COUNT` | `HERMITE_NB_COUNT` | `hermite_nb.hpp` (~70 lines), calls in `hermite_interaction.hpp` |
| kernel skip counters, `far()` counter | `HNB_QB_SKIPSTAT` | `hermite_nb_q.hpp`, `hermite_nb.hpp` |
| scalar 4-lane accuracy reference | `HERMITE_NB_SCALAR4` | `hermite_nb_q.hpp`, `hermite_nb_soa.hpp` |
| diagnosis variants | `HNB_DIAG_FAR`, `HNB_Q_STATIC_SKIP`, `HERMITE_NB_EXPORT` | `hermite_interaction.hpp`, `hermite_nb_q.hpp`, `hermite_nb_soa.hpp` |
| old option C/B hooks (SoA arrays) | `HERMITE_NB_SOA` | `hermite_interaction.hpp`, `hermite_nb_soa.hpp` |
| secant path counters (`profile.time_sync`) | on with `AR_TIME_SYNC_SECANT` | SDAR `AR/profile.h`, 9 lines; plain integer increments, not timers |

A production-only cut (without these parts) would be about 400 PeTar lines shorter, but it is a new edit and would need its own test. I did not make one.

**Switches that turn everything on.** Add `-DAR_TIME_SYNC_SECANT -DHERMITE_NB_Q -DHERMITE_NB_FAR_SKIP -fno-math-errno` to CXXFLAGS:

```
CXXFLAGS="-DAR_TIME_SYNC_SECANT -DHERMITE_NB_Q -DHERMITE_NB_FAR_SKIP -fno-math-errno" \
  ./configure --with-sdar-prefix=<patched SDAR> --with-mpi=no [--with-interrupt=...]
```

- `AR_TIME_SYNC_SECANT` (needs AR_TTL, on by default) turns on the SDAR secant. At run time it is on (`time_sync_secant.enabled`).
- `HERMITE_NB_Q` turns on the SDAR blocks + PeTar AVX2 kernel (needs AVX: the `.avx2` build).
- `HERMITE_NB_FAR_SKIP` adds the per-pair far skip outside the kernel.
- `-fno-math-errno` is part E.

No PeTar `configure` switch was added.

## 2. Builds (no timer or counter macros)

The compile command is the configure output of the standard build (`.build/tsync/cmd_off.txt`) without `-DOMP_PROFILE`. PeTar's default `-D PROFILE` stays, as in every configure build. Trees come from `mk_trees.sh`: `git archive` of the bases plus the two diffs. The patched files are checked to be byte-equal to 585ca30 / b0183623.

| build | PeTar / SDAR tree | extra flags |
| --- | --- | --- |
| ORIGINAL | bbaf4b1f / 910183f | none |
| OFF | patched / patched | none |
| SEC | patched / patched | `-DAR_TIME_SYNC_SECANT` |
| HNB | patched / patched | `-DHERMITE_NB_Q -DHERMITE_NB_FAR_SKIP -fno-math-errno` |
| ALL | patched / patched | all four |

**OFF = ORIGINAL bitwise.** The replay program's disassembly (addresses normalised) is equal: 43,944 instructions, 0 differ. Final states are 0 / 1280, 0 / 576 and 0 / 576 clusters differing, and the per-cluster dE, dE_SD and E_pot lines are equal on all clusters.

## 3. Timing (cluster replay, one thread, 5 interleaved rounds r1-r5)

The three saved sets are benchmark (1280 clusters), old (576) and p100 (576). Each round runs all four builds per set, with the order rotating. The ratio is median / median with a bootstrap 95 % CI (rounds resampled). Full tables: `reports/tables_2026-12-05.md`.

| set | build | hard wall [s] median [min, max] | / ORIGINAL [95 % CI] | speed-up | AR steps |
| --- | --- | --- | --- | --- | --- |
| benchmark | ORIGINAL | 4.151 [4.131, 4.255] | 1 | | 272,769 |
| | SEC | 3.263 [3.139, 3.325] | 0.786 [0.756, 0.801] | 1.27x | 121,986 |
| | HNB | 3.186 [3.055, 3.221] | 0.767 [0.736, 0.776] | 1.30x | 272,770 |
| | **ALL** | **2.235** [2.206, 2.238] | **0.538 [0.525, 0.541]** | **1.86x** | 121,987 |
| old | ORIGINAL | 2.339 [2.329, 2.351] | 1 | | 130,352 |
| | SEC | 1.781 [1.762, 1.805] | 0.762 [0.753, 0.772] | 1.31x | 50,967 |
| | HNB | 1.665 [1.658, 1.711] | 0.712 [0.708, 0.731] | 1.40x | 130,331 |
| | **ALL** | **1.152** [1.139, 1.163] | **0.492 [0.487, 0.499]** | **2.03x** | 50,963 |
| p100 | ORIGINAL | 14.578 [14.474, 14.951] | 1 | | 702,807 |
| | SEC | 13.097 [13.030, 13.318] | 0.898 [0.876, 0.914] | 1.11x | 542,303 |
| | HNB | 13.515 [13.475, 13.597] | 0.927 [0.904, 0.934] | 1.08x | 702,806 |
| | **ALL** | **12.091** [12.065, 12.578] | **0.829 [0.809, 0.863]** | **1.21x** | 542,366 |

- The parts' time savings add up: 0.214 + 0.233 = 0.447 against ALL's 0.462 on benchmark, and 0.238 + 0.288 = 0.526 against 0.508 on old.
- Hermite steps are the same in all builds (2,166,577 / 1,179,515 / 1,421,695).
- The AR step counts differ a little between SEC and ALL because HNB's different force summation changes some orbits.
- **Cores:** a system `puppet` run took 57-72 % of one of cores 0-3 during rounds r2 (end) and r3, and `apt-check` took 86 % at one r3 run (`.build/comb/cores.log`). Without r3 the ratios are 0.538 / 0.495 / 0.825 for ALL and within 0.005 for the parts, so the rounds are kept.
- Absolute seconds of the first single pass (round `acc`) were 4-6 % lower for ORIGINAL (3.906 / 2.175 / 13.706 s), and ALL took 2.073 / 1.067 / 11.316 s. The ratio there is 0.531 / 0.490 / 0.826. Only r1-r5 are used above.
- Run to run, every build gave bitwise-equal final states in all its rounds.

## 4. Accuracy, ALL vs ORIGINAL

ALL and ORIGINAL are taken from round `acc`, SEC and HNB from round r1.

**Per-cluster |dE| / |E_pot| of the hard step.** The bootstrap resamples clusters (paired, 2000 draws).

| set | ORIGINAL 50 % | ALL 50 % / ORIG [95 % CI] | ORIGINAL 99 % | ALL 99 % / ORIG [95 % CI] |
| --- | --- | --- | --- | --- |
| benchmark | 4.969e-11 | 1.000 [1.000, 1.000] | 6.360e-6 | 1.000 [1.000, 1.000] |
| old | 6.893e-11 | 1.000 [1.000, 1.000] | 6.166e-6 | 1.000 [1.000, 1.000] |
| p100 | 9.785e-11 | 1.000 [0.992, 1.000] | 1.584e-5 | 1.000 [1.000, 1.000] |

The maximum is equal too (2.669e-5 / 5.702e-5 / 2.669e-5). SEC and HNB alone also give 1.000.

**Final-state difference.** The table gives the per-cluster max over particles of |dx| / r_rms (and |dv| / v_rms).

| set | clusters equal | dx 50 % | dx 99 % | dx max | dv 99 % | dv max |
| --- | --- | --- | --- | --- | --- | --- |
| benchmark | 534 / 1280 | 0 | 3.2e-14 | 1.8e-12 | 1.7e-12 | 1.1e-10 |
| old | 155 / 576 | 0 | 4.9e-13 | 1.0e-11 | 2.4e-11 | 7.8e-11 |
| p100 | 83 / 576 | 1.3e-15 | 1.9e-11 | 5.3e-11 | 2.8e-9 | 9.8e-9 |

The quantiles and maxima are those of SEC. HNB alone stays below 1e-13 in dx (max 5.5e-14 / 2.9e-15 / 9.9e-15).

**Two-body test** (`imbh_twobody_accuracy.py`, full builds `petar.{ORIG,ALL}.off`, modes ar and h0.1, e = 0.5 / 0.9). Equal in all printed digits:

| | ar: da/a (e = 0.5 / 0.9) | h0.1: da/a (e = 0.5 / 0.9) |
| --- | --- | --- |
| ORIGINAL | 3.484e-9 / 7.707e-10 | -1.707e-6 / -4.022e-6 |
| ALL | 3.484e-9 / 7.707e-10 | -1.707e-6 / -4.022e-6 |

**Interrupt test** (`--detect-interrupt 1`, 4 threads, same inputs as before). All four runs end with rc = 0:

| model | build | mergers | stars at end |
| --- | --- | --- | --- |
| base, t = 2 | ORIGINAL | 33 | 2967 |
| | ALL | 31 | 2969 |
| bse, t = 1 | ORIGINAL | 0 | 2996 |
| | ALL | 0 | 2999 |

These counts are within the earlier scatter (25-40 mergers). They follow different trajectories, so the two builds cannot be compared star by star.

## Failed attempts and problems (kept on record)

- `mk_trees.sh` first counted diff lines with `grep '^+[^+]'`, which misses added empty lines (+386 instead of +420). Fixed to count all `+` lines.
- `comb_report.py` first listed the ALL run-to-run row twice in the bitwise table. Fixed.
- Rounds r2 / r3 ran with a system `puppet` / `apt-check` process on cores 0-3. I did not stop it (not mine); the sensitivity without r3 is above.
- The full builds have PeTar's configure default `-D HARD_DUMP` (the replay builds do not). That is the same for ORIGINAL and ALL.

## Files and commands

Folder `PeTar/test/stig/combined/`: `mk_trees.sh`, `build_replay.sh`, `run_replay.sh`, `build_full.sh`, `full_tests.sh`, `comb_report.py`, `reports/sdar_all.diff`, `reports/petar_all.diff`, `reports/tables_2026-12-05.md`. Raw output is in `.build/comb/` (local only).

```
bash PeTar/test/stig/combined/mk_trees.sh
tools/run.sh -- bash PeTar/test/stig/combined/build_replay.sh ORIG OFF SEC HNB ALL
tools/run.sh -- bash PeTar/test/stig/combined/run_replay.sh acc all ORIG OFF ALL
for r in r1..r5: tools/run.sh -- bash PeTar/test/stig/combined/run_replay.sh $r all ORIG SEC HNB ALL   # .build/comb/rounds.sh
for v in ORIG ALL; for m in off base bse: tools/run.sh -- bash PeTar/test/stig/combined/build_full.sh $v $m
bash PeTar/test/stig/combined/full_tests.sh twobody; ... int          # without run.sh around it
python3 PeTar/test/stig/combined/comb_report.py > PeTar/test/stig/combined/reports/tables_2026-12-05.md
```
