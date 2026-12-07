# Hermite neighbour force: why C is slower, why A gains less than its pair count (2026-12-05)

Follows `RESULTS_hermite_nb_2026-12-04.md`. PeTar branch `stig/hermite-nb` (a8716fa6 + this commit). SDAR repo untouched (9e9697a, clean); all SDAR changes are copies under `.build/hnbd/` made by `mk_sdar_diag.py` (diffs in `reports/`). Same replay, same compile command, one thread, secant on, cores 0-3 checked before every run (`.build/hnbd/cores.log`: one run, r5 B old, had `localsearch-ext` at 100 % on core 0; medians are not affected).

New measurement method: **light timers** (`-DHNB_LT`, in the SDAR copies): one rdtsc pair per `predictAll` call and per `calcAccJerkNBList` call (220 k / 223 k calls on benchmark), not per pair. They do not distort the loop: base with and without them 3.037 / 3.037 s. "NBList" below = `calcAccJerkNBList` (whole Hermite neighbour force, singles + groups), "predict" = `predictAll` (contains the SoA fill in C/Q/B).

Medians of 5 interleaved rounds (benchmark, old), 3 (p100). Full tables: `reports/diag_tables_2026-12-05.md`. tsc = 3.096 GHz.

## Summary

- **C's pair loop is not 13 % slower; that number came from the timer build.** `-DHARD_BREAKDOWN_PROFILE` (one hook per pair) costs C +0.18 s of wall time but base nothing (C.bd 3.33 vs C 3.15 s; base.bd 3.01 vs base 3.03 s). With the light timers C's NBList is only **+2.0 %** (benchmark 1.871 → 1.909 s, 45.7 → 46.6 cycles per list entry; old +2.1 %, p100 +1.2 %). C's +3.7 % wall time is mostly the **fill: +0.105 s** (predict 0.065 → 0.170 s).
- **Cause of the +2 % in the loop: register spills.** C reads 16 separate arrays; 16 base pointers plus loop state do not fit in the 16 general registers, so GCC keeps most pointers on the stack and every field access is two loads (pointer from stack, then value). Fix **Q**: the same fields as blocks of 4 j (`hnb::QBlk`, array of structures of arrays, 512 B per block): one base pointer. Q's NBList is **1.9 % faster than base** (44.8 cycles per entry); bitwise identical.
- **Fill**: 12.3 M predicted singles per benchmark replay (55 per block step) against 2.2 M force evaluations (10 per block step): every block step fills all j but uses them only ~10 times. C costs 26 cycles per filled particle (base predict 16.4, C 42.6), Q 21 (37.4): it is store-bound (16-18 stores per particle, 1 store per cycle on this i5-8600). Q: fill +0.084 s, loop -0.036 s → **Q = 1.005 / 1.015 / 0.996 of base** (benchmark / old / p100), i.e. C fixed to break-even.
- **B on top of Q (QB)**: **0.675 / 0.640 / 0.929** of base (B was 0.713 / 0.681 / 0.937); QB final states bitwise equal to B. NBList 20.3 cycles per entry (B 22.5).
- **A**: 91.4 % of the pairs take the far path, but a far pair still costs **28 of the 46 cycles** of a full pair (62 %), so NBList drops only by 35 %; NBList is 62 % of the hard step, so the hard step drops by 0.62 × 0.35 = 21 % (measured 0.786). The 28 cycles: ~9 neighbour bookkeeping, ~9 loop + loads + r^2 + far test, ~6 sqrt + division + changeover selection kept for the bitwise potential, ~5 the potential accumulation through memory.
- **Old microbenchmark** (A no gain): its loop only used `f.pot`, so GCC deleted acc0 / acc1 completely; its "no A" loop already computed only the potential, i.e. it was A.
- **Free extra fix**: accumulate the single-list force in a local `ForceH4` (`-DHNB_LOCAL_ACC`, bitwise identical): base 0.956 / 0.950, Q 0.967 / 0.972; with A almost nothing (A 0.787 → 0.783).

## Q1. C vs base

### Timings (light timers)

| set | variant | hard wall / base | predict [s] | NBList [s] | NBList / base | cycles / list entry | predict cycles / single |
| --- | --- | --- | --- | --- | --- | --- | --- |
| benchmark | base | 1.000 (3.037 s) | 0.065 | 1.871 | 1.000 | 45.7 | 16.4 |
| | C | 1.037 | 0.170 | 1.909 | 1.020 | 46.6 | 42.6 |
| | Q | 1.005 | 0.149 | 1.835 | 0.981 | 44.8 | 37.4 |
| | QS (measurement) | 0.999 | 0.126 | 1.834 | 0.980 | 44.8 | 31.6 |
| | Q.la (local acc.) | 0.967 | 0.150 | 1.720 | 0.918 | 42.0 | 37.7 |
| | base.la | 0.956 | 0.065 | 1.740 | 0.929 | 42.5 | 16.4 |
| | B | 0.713 | 0.169 | 0.924 | 0.494 | 22.5 | 42.3 |
| | **QB** | **0.675** | 0.151 | 0.830 | 0.443 | 20.3 | 37.8 |
| | QBS (measurement) | 0.668 | 0.126 | 0.832 | 0.445 | 20.3 | 31.6 |
| old | base | 1.000 (1.639 s) | 0.039 | 1.142 | 1.000 | 46.0 | 16.4 |
| | C | 1.050 | 0.104 | 1.167 | 1.021 | 46.9 | 43.0 |
| | Q | 1.015 | 0.093 | 1.122 | 0.982 | 45.1 | 38.5 |
| | Q.la | 0.972 | 0.093 | 1.048 | 0.917 | 42.2 | 38.6 |
| | base.la | 0.950 | 0.039 | 1.060 | 0.927 | 42.7 | 16.4 |
| | B | 0.681 | 0.104 | 0.559 | 0.489 | 22.5 | 43.3 |
| | **QB** | **0.640** | 0.093 | 0.503 | 0.441 | 20.2 | 38.6 |
| p100 | base | 1.000 (12.091 s) | 0.057 | 1.552 | 1.000 | 47.7 | 16.6 |
| | C | 1.004 | 0.151 | 1.571 | 1.012 | 48.3 | 43.7 |
| | Q | 0.996 | 0.134 | 1.513 | 0.975 | 46.5 | 38.7 |
| | B | 0.937 | 0.153 | 0.749 | 0.483 | 23.0 | 44.0 |
| | **QB** | **0.929** | 0.136 | 0.675 | 0.435 | 20.7 | 39.1 |

(.la rows are from the second set of rounds s1-s5, which repeat base, A, Q, QA, QB: the repeated rows agree with the first set within 0.003.)

Counts (benchmark): 220 908 `predictAll` calls, 12.34 M predicted singles; 223 107 `calcAccJerkNBList` calls, 2.23 M active singles, 126.8 M list entries.

### Why the C loop was slower (asm)

`objdump` of `calcOneSingleAccJerkNB`: in C the function prologue loads the 16 SoA pointers and keeps about 15 of them on the stack (`mov rbx,[r9+0x1c8]; mov [rbp-0x70],rbx` ...). In the pair loop every j field is read as `mov rax,[rbp-0xNN]; vmovsd xmm,[rax+rbx*8]`: about 13 extra loads per pair compared to base, which reads one `pred_` record through one register. Same branches in both (GCC turns the `sel_i ? ci : s[j]` selects into the same `r_out` compare branch as `calcPotWTwo`), same arithmetic, same number of `vsqrtsd`/`vdivsd`. The extra loads are independent and mostly hidden: +0.9 cycles per entry (+2 %). In the timer build the per-pair hook needs further registers and C spills more (+0.18 s): that was the 12-04 "+13 % block 2". The SoA pointer view (12-04 attempt) could not help since the problem is the number of pointers, not reloading them from the vector.

Q (blocks of 4, scalar access `b.x[k&3]` with `b = q[k>>2]`): one pointer, every field at a constant offset. The loop also no longer reads `single_list[i]` (particle index stored in the block). Result: 44.8 cycles per entry, 0.9 below base.

### Fill

- What is filled: per single and per block step 12 doubles of predicted pos, vel, mass, id and changeover (r_in, r_out, norm, coff, pot_off), plus r_neighbor_crit_sq, initial_step_flag, particles[i].mass (C: 16 arrays; Q: one block lane, 14 doubles + id + index + flag), for **all** singles, in the same loop as the prediction (already fused). The prediction itself costs 16.4 cycles per single; the fill adds 26 (C) or 21 (Q).
- How often: every `predictAll`, i.e. every block step, for all 55 singles, while only ~10 i particles per block step use them. Fill per block step ≈ 55 × 21 = 1150 cycles against ≈ 10 × 57 × 45 = 26 000 cycles of force: ~4.5 % of NBList, but it is not reduced by A or B, so after B it is 0.084 / 0.830 = 10 %.
- Only changed j: `sortDtAndSelectActParticle` sorts only the first `n_act` list positions, so the particle at a position rarely changes; id, mass, changeover could be copied only when it does. Measured with `-DHNB_Q_STATIC_SKIP` (QS, copies the constant fields only when index and id at the position changed): fill 37.4 → 31.6 cycles per single, -0.023 s (-0.7 % wall), QB → QBS 0.675 → 0.668. Bitwise equal here, but **not safe as is**: a changeover or mass change of the same particle is not detected; it would need invalidation calls where SDAR / PeTar change those. The dynamic part (pos, vel, crit, flag: 9 stores) stays; removing it would mean writing the prediction only into the blocks and reading `pred_` from there everywhere (large change).

### Fixes tried

| fix | result | bitwise |
| --- | --- | --- |
| blocks of 4 (Q), one base pointer, particle index in the block | loop -1.9 % vs base (C +2.0 %); C → break-even (1.005 / 1.015 / 0.996) | yes |
| QB = Q + the AVX2 kernel of B (aligned block loads, tail lanes masked) | 0.675 / 0.640 / 0.929 (B 0.713 / 0.681 / 0.937) | = B |
| local force accumulator in the single loop (`-DHNB_LOCAL_ACC`) | base 0.956 / 0.950, Q 0.967 / 0.972, A 0.783 / 0.757, QA 0.797 / 0.776 | yes |
| static-field skip in the fill (QS) | -0.7 % wall; unsafe without invalidation hooks | yes here |
| fill fused into the prediction | was already in the same loop in C; nothing left to fuse | - |
| `__restrict` | not tried separately: aliasing between the accumulator and the j data is what the local accumulator removes; the j pointers are const and not the problem | - |

## Q2. A: 91 % of the pairs skipped, 21 % hard step

### Measured (light timers; A2, A3 change only the potential, final states bitwise equal to base, so the dynamics are the same)

| variant | far pair does | NBList cycles / entry bench / old | hard / base bench / old |
| --- | --- | --- | --- |
| base | everything | 45.7 / 46.0 | 1.000 / 1.000 |
| A | sqrt, 1/r, calcPotWTwo, pot += (original potential) | 29.8 / 30.0 | 0.786 / 0.760 |
| A2 | far test before sqrt; pot += -G m pot_off (no sqrt, no division) | 24.5 / 24.9 | 0.716 / 0.681 |
| A3 | far test before sqrt; nothing | 20.0 / 20.4 | 0.654 / 0.613 |
| QB (for reference) | | 20.3 / 20.2 | 0.675 / 0.640 |

Per pair (far fraction f = 0.914 on the exported lists; near pairs assumed to cost a full pair, 45.7):
- far pair in A: (29.8 - 0.086 × 45.7) / 0.914 = **28.3 cycles** (full pair 45.7): skipping saves 17.4 cycles, 38 % of a pair.
- of the 28.3: sqrt + division + changeover selection for the bitwise potential (A → A2) **5.8**; the potential accumulation itself (A2 → A3) **4.9** (one multiply and one add, but `_fi.pot` lives in memory: load-add-store chain per pair); the rest **17.6** = loop, index load, id / mass checks, position loads, r^2, far test and neighbour bookkeeping.
- split of the 17.6 (microbenchmark, rotating i, below): bookkeeping (r_search compare, r_min, mass_min, initial_step_flag, reading `particles[j].mass` and `neighbors[j]`) **≈ 9**, loop + loads + r^2 + far test **≈ 9**.

Amdahl (benchmark): NBList is 1.871 / 3.037 = 62 % of the hard step. A removes 0.914 × 17.4 / 45.7 = 35 % of NBList → hard step 1 - 0.62 × 0.35 = 0.784 (measured 0.786). Even A3 (far pair costs only the 17.6 floor) would give NBList 0.44 and hard step 0.65; B / QB are already at this floor (20.3 cycles per entry). What remains after QB is mostly the scalar bookkeeping loop (micro: QB 22.3 with, 13.0 without bookkeeping) and everything outside NBList (38 % of the hard step).

### Microbenchmark of whole loops (`hnb_diag_micro.cxx`, `reports/diag_micro_2026-12-05.txt`)

Exported j lists (8785 benchmark lists), whole loop including bookkeeping, AoS layout like `pred_` / `particles` / `neighbors`, r_search synthetic (1.3 r_out, not exported). tsc cycles per list entry; fixed i = exported i every repetition, rot i = a different list member as i in each of the 10 repetitions:

| loop (benchmark) | fixed i | rot i | without bookkeeping (rot i) |
| --- | --- | --- | --- |
| full (base arithmetic) | 54.8 | 56.4 | 45.6 |
| A | 32.0 | 33.8 | 24.0 |
| A2 | 26.5 | 28.5 | 19.4 |
| A3 | 24.3 | 26.1 | 16.8 |
| r^2 only (floor) | 18.3 | 22.2 | 13.2 |
| C (SoA) / with A | 45.5 / 29.5 | 47.9 / 31.6 | 37.5 / 22.2 |
| Q (blocks) / with A | 44.2 / 26.4 | 47.4 / 27.8 | 43.0 / 22.0 |
| B / QB | 22.5 / 18.8 | 25.5 / 22.3 | 16.1 / 13.0 |

- The A deltas are similar to the replay (micro full → A -22.6, A → A2 -5.3, A2 → A3 -2.4; replay -15.9, -5.3, -4.5); absolute values are higher than in the replay (my AoS copy and synthetic r_search), so the replay numbers above are the reference.
- fixed vs rotating i differs by only ~2 cycles: branch misprediction of the near/far test is not a large factor.
- local accumulator: full 56.4 → 51.0 (rot), A 33.8 → 33.1: matches the replay (helps the full path, not A). Neighbour scalars in locals (`locN`) are slower (+1 to +8): not pursued.

### Why the 12-04 microbenchmark showed no gain for A

In `hnb_micro.cxx` mode 0 the force went into a local `ForceH4` of which only `f.pot` was used (`sink += f.pot + r2a[0]`). GCC removed acc0 / acc1 and the jerk entirely (asm of `main::{lambda(int)#1}`: one `vsqrtsd`, one `vdivsd`, one `vfnmadd231sd` into the pot register, no stores of acc0 / acc1). The "no A" loop was therefore already computing only the potential, which is what A does, so A could not gain. Re-run today: 22.6 / 21.7 cycles, reproduced. The new microbenchmark passes the force by reference into a non-inlined loop, as in SDAR.

## Failed attempts and problems (kept on record)

- `mk_sdar_diag.py` first failed twice on text anchors (a trailing space in `// predictor `; the end of the single loop in the B copy is `#endif`). Fixed by other anchors; the failed run left `sdar_Q` as a plain copy for a few minutes, nothing was built from it.
- First version of the diagnosis microbenchmark included `hermite_interaction.hpp` for a direct comparison with the original pair function: does not compile standalone (needs `ASSERT`, `H4::HermiteEnergy`). Replaced by a copy of the arithmetic, checked bitwise against the C pair function (`pairSoA`), which the replay had checked against the original.
- Neighbour scalars in local variables (micro `locN`): slower, not used.
- Static-field skip (QS): small gain, unsafe without invalidation; measurement only.
- No cachegrind: valgrind is not installed on the machine. Cache: one cluster's data (pred_ 70 × 152 B, particles 70 × 224 B, neighbors 70 × 88 B, SoA or blocks 9-18 KB) fits in the 32 KB L1; the microbenchmark with data in L1 gives the same per-entry costs as the replay, so cache misses do not explain the differences.

## Bitwise checks

Final states of every cluster, every round, hashed per run (`.build/hnbd/hashes.txt`): base, base.la, A, A.la, A2, A3, C, CA, Q, Q.la, QA, QA.la, QS identical to base on benchmark (5-10 runs each), old, and on p100 (A, C, Q); QB, QBS identical to B on all three sets. Microbenchmark: aos / Q / local-accumulator loops equal to C, QB equal to B, on every list.

## Files and commands

PeTar: new `src/hermite_nb_q.hpp` (QBlk, fill, AVX2 kernel on blocks); `src/hermite_nb_soa.hpp` (`pairSoA` templated on the view type, so it also reads a block); `src/hermite_interaction.hpp` (hooks under `HERMITE_NB_Q`, and `HNB_DIAG_FAR` = A2 / A3 measurement variants). All off by default. Test folder: `mk_sdar_diag.py` (SDAR copies `.build/hnbd/sdar_{L,CL,BL,Q}` with light timers, Q layout, local accumulator), `build_diag.sh`, `run_diag.sh`, `hnb_diag_report.py`, `hnb_diag_micro.cxx`, `reports/diag_*`, `reports/sdar_Q_vs_orig.diff`, `reports/sdar_L_lt.diff`.

```
python3 PeTar/test/stig/hermite_nb/mk_sdar_diag.py
tools/run.sh -- bash PeTar/test/stig/hermite_nb/build_diag.sh base A A2 A3 C CA B Q QA QB QS QBS mD mDA base.la A.la Q.la QA.la
for r in r1..r5: tools/run.sh -- bash PeTar/test/stig/hermite_nb/run_diag.sh $r benchmark base A A2 A3 C CA B Q QA QB QS QBS   # same for old; p100 r1..r3 base A C Q B QB QBS
for r in s1..s5: tools/run.sh -- bash PeTar/test/stig/hermite_nb/run_diag.sh $r benchmark base A Q QA QB base.la A.la Q.la QA.la   # same for old
tools/run.sh -- .build/hnbd/hnb.mD .build/hnb/export/benchmark.bin 10    # and hnb.mDA, old.bin
python3 PeTar/test/stig/hermite_nb/hnb_diag_report.py r; python3 PeTar/test/stig/hermite_nb/hnb_diag_report.py s benchmark old
```
