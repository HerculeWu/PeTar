## Breakdown per dump set

### benchmark (1280 clusters)

Median of 5 rounds; share = median / sum of the block medians (1-5). ratio = on / off with bootstrap 95 % CI.

| block | off [s] | off share | on [s] | on share | on / off [95 % CI] |
| --- | --- | --- | --- | --- | --- |
| 1. Hermite integration (predict, correct, step size, scheduling) | 0.159 | 4.1 % | 0.160 | 5.3 % | 1.009 [1.001, 1.015] |
| 2. Hermite neighbour forces | 1.814 | 47.4 % | 1.814 | 60.2 % | 1.000 [0.999, 1.007] |
| &nbsp;&nbsp;&nbsp;&nbsp;in the Hermite step | 1.755 | 45.9 % | 1.755 | 58.2 % | 1.000 [0.999, 1.007] |
| &nbsp;&nbsp;&nbsp;&nbsp;for new or changed groups (initialisation) | 0.059 | 1.5 % | 0.059 | 2.0 % | 1.006 [1.001, 1.013] |
| 3. AR total | 1.768 | 46.2 % | 0.931 | 30.9 % | 0.527 [0.524, 0.528] |
| &nbsp;&nbsp;&nbsp;&nbsp;3a. AR internal force | 0.012 | 0.3 % | 0.007 | 0.2 % | 0.535 [0.509, 0.750] |
| &nbsp;&nbsp;&nbsp;&nbsp;3b. AR perturber force (incl. perturber prediction) | 1.612 | 42.1 % | 0.838 | 27.8 % | 0.520 [0.517, 0.521] |
| &nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;calcAccPert | 1.549 | 40.5 % | 0.742 | 24.6 % | 0.479 [0.477, 0.480] |
| &nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;slow-down perturbation (calcSlowDownPert) | 0.063 | 1.7 % | 0.095 | 3.2 % | 1.511 [1.499, 1.518] |
| &nbsp;&nbsp;&nbsp;&nbsp;3c. AR rest (integrator, step control, end-time root finding, slow-down) | 0.143 | 3.7 % | 0.087 | 2.9 % | 0.607 [0.590, 0.612] |
| 4. Group creation and splitting | 0.030 | 0.8 % | 0.030 | 1.0 % | 0.991 [0.984, 1.000] |
| 5. Other | 0.055 | 1.4 % | 0.080 | 2.7 % | 1.447 [1.439, 1.457] |
| &nbsp;&nbsp;&nbsp;&nbsp;energy check (HARD_CHECK_ENERGY) | 0.017 | 0.4 % | 0.017 | 0.6 % | 0.999 [0.989, 1.010] |
| **total (timed region)** | 3.823 | 99.9 % | 3.016 | 100.0 % | 0.789 [0.786, 0.793] |

Counts (off / on): AR steps 272,769 / 121,986; Hermite steps (single + group) 2,166,577 / 2,166,577; pair-force calls 126,362,673 / 126,362,673; force phases 222,747 / 222,747; AR internal-force calls 3,113,862 / 1,813,386; calcAccPert calls 2,223,814 / 1,019,091; slow-down perturbation calls 117,307 / 159,504.
AR force time spent inside group initialisation (counted in block 3, context grp): off 0.0009 s, on 0.0010 s.
AR internal force, secant off: 3,113,862 calls, every 16th timed: 26.4 cycles per timed call, rdtsc floor 15 cycles; upper bound without the floor subtraction 0.027 s.
AR internal force, secant on: 1,813,386 calls, every 16th timed: 25.4 cycles per timed call, rdtsc floor 15 cycles; upper bound without the floor subtraction 0.015 s.
Estimated part of block 2 (force tail of the last i particle per phase, see method): 9.7 % of block 2 (off); capped phases 38,829 of 222,747.

### old (576)

Median of 5 rounds; share = median / sum of the block medians (1-5). ratio = on / off with bootstrap 95 % CI.

| block | off [s] | off share | on [s] | on share | on / off [95 % CI] |
| --- | --- | --- | --- | --- | --- |
| 1. Hermite integration (predict, correct, step size, scheduling) | 0.094 | 4.4 % | 0.094 | 5.8 % | 1.000 [0.996, 1.010] |
| 2. Hermite neighbour forces | 1.107 | 52.3 % | 1.103 | 68.2 % | 0.996 [0.990, 0.998] |
| &nbsp;&nbsp;&nbsp;&nbsp;in the Hermite step | 1.074 | 50.7 % | 1.070 | 66.1 % | 0.996 [0.990, 0.998] |
| &nbsp;&nbsp;&nbsp;&nbsp;for new or changed groups (initialisation) | 0.033 | 1.6 % | 0.033 | 2.0 % | 0.993 [0.990, 1.001] |
| 3. AR total | 0.854 | 40.3 % | 0.370 | 22.8 % | 0.433 [0.428, 0.435] |
| &nbsp;&nbsp;&nbsp;&nbsp;3a. AR internal force | 0.006 | 0.3 % | 0.003 | 0.2 % | 0.474 [0.426, 0.507] |
| &nbsp;&nbsp;&nbsp;&nbsp;3b. AR perturber force (incl. perturber prediction) | 0.788 | 37.2 % | 0.337 | 20.8 % | 0.428 [0.424, 0.430] |
| &nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;calcAccPert | 0.767 | 36.2 % | 0.297 | 18.4 % | 0.388 [0.384, 0.389] |
| &nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;slow-down perturbation (calcSlowDownPert) | 0.021 | 1.0 % | 0.040 | 2.5 % | 1.920 [1.916, 1.939] |
| &nbsp;&nbsp;&nbsp;&nbsp;3c. AR rest (integrator, step control, end-time root finding, slow-down) | 0.061 | 2.9 % | 0.030 | 1.9 % | 0.490 [0.487, 0.502] |
| 4. Group creation and splitting | 0.017 | 0.8 % | 0.017 | 1.0 % | 0.989 [0.979, 0.991] |
| 5. Other | 0.045 | 2.1 % | 0.035 | 2.2 % | 0.765 [0.755, 0.773] |
| &nbsp;&nbsp;&nbsp;&nbsp;energy check (HARD_CHECK_ENERGY) | 0.009 | 0.4 % | 0.009 | 0.6 % | 0.999 [0.985, 1.001] |
| **total (timed region)** | 2.118 | 100.0 % | 1.619 | 100.0 % | 0.764 [0.760, 0.766] |

Counts (off / on): AR steps 130,352 / 50,967; Hermite steps (single + group) 1,179,515 / 1,179,515; pair-force calls 76,951,435 / 76,951,435; force phases 120,179 / 120,179; AR internal-force calls 1,283,691 / 581,558; calcAccPert calls 1,046,670 / 412,507; slow-down perturbation calls 29,867 / 53,331.
AR force time spent inside group initialisation (counted in block 3, context grp): off 0.0006 s, on 0.0006 s.
AR internal force, secant off: 1,283,691 calls, every 16th timed: 27.5 cycles per timed call, rdtsc floor 15 cycles; upper bound without the floor subtraction 0.011 s.
AR internal force, secant on: 581,558 calls, every 16th timed: 28.1 cycles per timed call, rdtsc floor 15 cycles; upper bound without the floor subtraction 0.005 s.
Estimated part of block 2 (force tail of the last i particle per phase, see method): 9.6 % of block 2 (off); capped phases 19,606 of 120,179.

### p100 (576)

Median of 5 rounds; share = median / sum of the block medians (1-5). ratio = on / off with bootstrap 95 % CI.

| block | off [s] | off share | on [s] | on share | on / off [95 % CI] |
| --- | --- | --- | --- | --- | --- |
| 1. Hermite integration (predict, correct, step size, scheduling) | 0.133 | 1.0 % | 0.134 | 1.1 % | 1.009 [0.987, 1.023] |
| 2. Hermite neighbour forces | 1.494 | 11.0 % | 1.491 | 12.2 % | 0.997 [0.991, 1.003] |
| &nbsp;&nbsp;&nbsp;&nbsp;in the Hermite step | 1.454 | 10.7 % | 1.450 | 11.9 % | 0.997 [0.991, 1.002] |
| &nbsp;&nbsp;&nbsp;&nbsp;for new or changed groups (initialisation) | 0.040 | 0.3 % | 0.040 | 0.3 % | 1.001 [0.990, 1.007] |
| 3. AR total | 11.837 | 87.4 % | 10.476 | 86.1 % | 0.885 [0.883, 0.887] |
| &nbsp;&nbsp;&nbsp;&nbsp;3a. AR internal force | 0.076 | 0.6 % | 0.072 | 0.6 % | 0.950 [0.915, 0.977] |
| &nbsp;&nbsp;&nbsp;&nbsp;3b. AR perturber force (incl. perturber prediction) | 10.601 | 78.3 % | 9.328 | 76.6 % | 0.880 [0.878, 0.882] |
| &nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;calcAccPert | 9.943 | 73.4 % | 8.618 | 70.8 % | 0.867 [0.865, 0.869] |
| &nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;slow-down perturbation (calcSlowDownPert) | 0.658 | 4.9 % | 0.711 | 5.8 % | 1.081 [1.075, 1.083] |
| &nbsp;&nbsp;&nbsp;&nbsp;3c. AR rest (integrator, step control, end-time root finding, slow-down) | 1.163 | 8.6 % | 1.077 | 8.8 % | 0.926 [0.921, 0.930] |
| 4. Group creation and splitting | 0.027 | 0.2 % | 0.027 | 0.2 % | 0.999 [0.973, 1.065] |
| 5. Other | 0.045 | 0.3 % | 0.044 | 0.4 % | 0.980 [0.966, 0.996] |
| &nbsp;&nbsp;&nbsp;&nbsp;energy check (HARD_CHECK_ENERGY) | 0.011 | 0.1 % | 0.011 | 0.1 % | 0.996 [0.969, 1.006] |
| **total (timed region)** | 13.544 | 100.0 % | 12.168 | 100.0 % | 0.898 [0.896, 0.902] |

Counts (off / on): AR steps 702,807 / 542,303; Hermite steps (single + group) 1,421,695 / 1,421,695; pair-force calls 103,373,229 / 103,373,229; force phases 157,825 / 157,825; AR internal-force calls 26,165,196 / 24,353,610; calcAccPert calls 6,068,593 / 4,791,902; slow-down perturbation calls 1,781,814 / 1,835,448.
AR force time spent inside group initialisation (counted in block 3, context grp): off 0.0012 s, on 0.0012 s.
AR internal force, secant off: 26,165,196 calls, every 16th timed: 23.0 cycles per timed call, rdtsc floor 15 cycles; upper bound without the floor subtraction 0.195 s.
AR internal force, secant on: 24,353,610 calls, every 16th timed: 23.2 cycles per timed call, rdtsc floor 15 cycles; upper bound without the floor subtraction 0.183 s.
Estimated part of block 2 (force tail of the last i particle per phase, see method): 10.3 % of block 2 (off); capped phases 23,737 of 157,825.

## Timer overhead (hard wall, breakdown on vs off)

| dump set | secant | wall, timers off [s] | wall, timers on [s] | on / off [95 % CI] | overhead |
| --- | --- | --- | --- | --- | --- |
| benchmark (1280 clusters) | off | 3.835 [3.831, 3.852] | 3.823 [3.819, 3.835] | 0.9969 [0.9925, 1.0000] | -0.31 % |
| benchmark (1280 clusters) | on | 3.033 [3.023, 3.038] | 3.016 [3.010, 3.031] | 0.9944 [0.9924, 1.0003] | -0.56 % |
| old (576) | off | 2.126 [2.123, 2.132] | 2.118 [2.115, 2.128] | 0.9963 [0.9928, 1.0013] | -0.37 % |
| old (576) | on | 1.639 [1.637, 1.643] | 1.619 [1.617, 1.620] | 0.9880 [0.9846, 0.9893] | -1.20 % |
| p100 (576) | off | 13.397 [13.378, 13.404] | 13.544 [13.516, 13.565] | 1.0109 [1.0088, 1.0125] | +1.09 % |
| p100 (576) | on | 12.063 [12.053, 12.088] | 12.168 [12.141, 12.197] | 1.0087 [1.0059, 1.0111] | +0.87 % |

## Consistency: timed-region cycles vs steady_clock wall (timers on)

- benchmark secant off: sum of categories / wall = 1.0000 .. 1.0000
- benchmark secant on: sum of categories / wall = 1.0000 .. 1.0000
- old secant off: sum of categories / wall = 1.0000 .. 1.0000
- old secant on: sum of categories / wall = 1.0000 .. 1.0000
- p100 secant off: sum of categories / wall = 1.0000 .. 1.0000
- p100 secant on: sum of categories / wall = 1.0000 .. 1.0000

## Bitwise check of the final states

- benchmark secant off: 1280 state files x 10 runs (timers on and off, all rounds) vs r1 timers off: 0 differ
- benchmark secant on: 1280 state files x 10 runs (timers on and off, all rounds) vs r1 timers off: 0 differ
- old secant off: 576 state files x 10 runs (timers on and off, all rounds) vs r1 timers off: 0 differ
- old secant on: 576 state files x 10 runs (timers on and off, all rounds) vs r1 timers off: 0 differ
- p100 secant off: 576 state files x 10 runs (timers on and off, all rounds) vs r1 timers off: 0 differ
- p100 secant on: 576 state files x 10 runs (timers on and off, all rounds) vs r1 timers off: 0 differ

## Validation of the force-tail estimate (build off.exact: rdtsc at every pair)

| dump set | block 2 [s] | tail estimated [s] | tail exact [s] | est / exact | (est - exact) / block 2 |
| --- | --- | --- | --- | --- | --- |
| benchmark (1280 clusters) | 2.220 | 0.2141 | 0.2140 | 1.001 | +0.01 % |
| old (576) | 1.344 | 0.1283 | 0.1308 | 0.981 | -0.18 % |
| p100 (576) | 1.801 | 0.1845 | 0.1920 | 0.961 | -0.42 % |
