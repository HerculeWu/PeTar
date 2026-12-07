# 硬步加速补丁（2026-12）/ Hard-step speed-up patch (2026-12)

这个文件夹收集了两项硬步（hard step）加速的说明、测速结果、验证报告、图和所用脚本。代码改动本身在 PeTar 和 SDAR 的源码里（见下），这里的文件不参与编译。

This folder collects the description, speed results, validation reports, figures and scripts of two hard-step speed-ups. The code changes themselves are in PeTar's and SDAR's sources (see below); nothing here is used by the build.

## 两项改动 / The two changes

1. **AR 结束时间同步的割线法求根**（SDAR，`-DAR_TIME_SYNC_SECANT`）：AR 积分器在每次调用末尾要找到正好落在结束时间上的步长。原代码用一串试探步，新代码用割线迭代，配二分和原方法作为后备。结束时间的容差不变，每次调用需要的 AR 步数更少。
   *AR end-time synchronisation by secant root finding (SDAR): the step that lands on the end time is found by a secant iteration with bisection / original-method fallbacks instead of the original trial sequence. Same tolerance, fewer AR steps.*
2. **Hermite 近邻力的 AVX2 内核**（SDAR + PeTar，`-DHERMITE_NB_Q -DHERMITE_NB_FAR_SKIP`，加 `-fno-math-errno`）：近邻力按 4 个 j 粒子一组（AoSoA）用 AVX2 计算；距离超过 r_out 的粒子对（原代码里贡献正好为 0）直接跳过。
   *Hermite neighbour force by an AVX2 kernel on 4-j blocks (AoSoA); pairs beyond r_out, whose contribution is exactly zero in the original code, are skipped.*

**默认关闭 / Off by default.** 不加这些宏时编译出的机器码和原版完全相同（已逐条指令比较）。
*Without the macros the machine code is identical to the original build (compared instruction by instruction).*

## 代码在哪 / Where the code is

| 仓库 / repo | 提交 / commit | 基线 / base | 改动 / change |
| --- | --- | --- | --- |
| SDAR (HerculeWu/SDAR `master`) | `c04e446` | upstream lwang-astro/SDAR `f64f118` + 3 reproducibility fixes (`f176374`, `4b3bbce`, `910183f`) | 5 files, +420 |
| PeTar (this repository, `master`) | `a09743f9` | upstream lwang-astro/PeTar `e16eb5d6` + 8 commits to `bbaf4b1f` (OpenMP determinism fix, IMBH benchmark) | 6 files, +1043 |

The same changes as diff files: `patch/sdar_all.diff` (SDAR 910183f → c04e446, `src/`) and `patch/petar_all.diff` (PeTar bbaf4b1f → a09743f9).

In PeTar, part of the +1043 lines is measurement or reference code that is compiled only with its own macros, never with the switches above: `HARD_BREAKDOWN_PROFILE`, `HARD_BREAKDOWN_EXACT_PAIR`, `HERMITE_NB_COUNT`, `HERMITE_NB_EXPORT`, `HERMITE_NB_SCALAR4`, `HERMITE_NB_SOA`, `HNB_DIAG_FAR`, `HNB_QB_SKIPSTAT`, `HNB_Q_STATIC_SKIP` (details: `reports/RESULTS_combined_2026-12-05.md`, section 1).

## 编译 / How to build

```
# SDAR: the commit above (or upstream + patch/sdar_all.diff)
CXXFLAGS="-DAR_TIME_SYNC_SECANT -DHERMITE_NB_Q -DHERMITE_NB_FAR_SKIP -fno-math-errno" \
  ./configure --with-sdar-prefix=<path to SDAR> --with-mpi=no [--with-interrupt=...]
make
```

`HERMITE_NB_Q` needs AVX2 (the `.avx2` build). `AR_TIME_SYNC_SECANT` needs `AR_TTL` (on by default). No configure switch was added; leave CXXFLAGS empty for the original code.

## 测速结果 / Speed

Hard step on identical saved cluster states, one thread (`reports/RESULTS_combined_2026-12-05.md`). Time ALL / ORIGINAL, with 95 % CI:

| cluster set | secant only | Hermite only | both (ALL) | speed-up |
| --- | --- | --- | --- | --- |
| benchmark (1280 clusters) | 0.786 | 0.767 | 0.538 [0.525, 0.541] | 1.86× |
| old (576) | 0.762 | 0.712 | 0.492 [0.487, 0.499] | 2.03× |
| p100 (576) | 0.898 | 0.927 | 0.829 [0.809, 0.863] | 1.21× |

IMBH King model (4c): on the IMBH cluster states, ALL needs 0.54× / 0.64× of ORIGINAL's hard time. Full runs of this model vary by up to 58 % between realisations, so single runs cannot show the difference (`reports/RESULTS_validation_L34_2026-12-06.md`, section 1).

Full simulations (ensemble medians of PeTar's process time, 4 threads): 4d interrupt model 148 s → 138 s, 4b N = 4000 with 40 % binaries 171 s → 170 s. The hard step is a small share of these runs; the difference is within the run-to-run spread.

## 验证 / Validation summary

A = ORIGINAL, A' = ORIGINAL with r_out changed in the last digits (null group, Wang & Hernandez 2021), B = ALL.

| level | test | result |
| --- | --- | --- |
| L1 | Hermite force on saved dumps (4.9 million evaluations), adversarial pairs | max rel. difference 7.8e-15 / 9.7e-15 (acc / jerk); far-skipped pairs are exact zeros; block steps identical |
| L2 | Kepler chains 1e6 calls, Kozai triple, binary-binary flyby, Pythagorean problem, 20 real groups | pass; differences within ORIGINAL's own call-schedule noise |
| L3 | binary-single scattering, 4 settings × 3 groups × 1e4 | outcome fractions, final a / e / E_b, escaper speed, resonance lifetime, d\|L\| pass; AR steps 7.7-29 % fewer (intended); IMBH case: energy error shifted by 1.3e-3 of its size (negligible) |
| L4 | 4d interrupt model 50 × 3; 4b N = 4000, 30 × 3 | all items pass (9 / 9, 11 / 11): mergers, final N, Lagrangian and core radii, binaries, E_b, escapers, energy error |
| — | macros off | machine code and outputs bitwise equal to the original |

Reports:
- `reports/RESULTS_combined_2026-12-05.md`: the combined patch, speed and accuracy on identical states
- `reports/RESULTS_validation_L12_2026-12-05.md`: levels 1 and 2, pilot runs (figures f01-f04)
- `reports/RESULTS_validation_L34_2026-12-06.md`: 4c diagnosis, levels 3 and 4 (figures f05-f12)
- earlier steps: `reports/RESULTS_rootfind_*`, `RESULTS_sdar_*` (secant), `RESULTS_hermite_nb_*` (Hermite kernel), `RESULTS_hard_breakdown_*` (time breakdown), `RESULTS_ar_accel.md` (baseline), `tables_2026-12-05.md`
- `figures/` (f01-f12) with `figures/captions.md` (one sentence per figure, Chinese)

## 复现 / How to reproduce

`scripts/` holds the scripts that produced the reports, in the same sub-folders as in the working tree (`validation/`, `combined/`, `ar_rootfind/`, `hermite_nb/`, `hard_breakdown/`, plus the IMBH benchmark and two-body test scripts). Please note:
- They were written for the layout `PeTar/test/stig/...` inside a workspace that also holds `SDAR/`, `FDPS/`, `mcluster/` and `tools/run.sh` (a wrapper limiting each job to 4 cores / 8 GB / 10 min). Usage lines in the scripts name those paths; adjust them when running from here.
- Data (dumps, snapshots, ensembles) lived in `.build/` of that workspace and is not in git.
- `hard_breakdown/` needs the timer calls in `hard.hpp`, which are not part of this patch.
- The scripts are unchanged copies; only the links inside the reports were adjusted to this folder.
