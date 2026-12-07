
### benchmark

| version | hard wall [s] [min, max] | / base [95 % CI] | predictAll [s] | NBList [s] | NBList / base [95 % CI] | cycles / list entry | predict cycles / single |
| --- | --- | --- | --- | --- | --- | --- | --- |
| base | 3.033 [3.028, 3.035] | 1.000 [0.998, 1.002] | 0.065 | 1.869 | 1.000 [0.999, 1.001] | 45.6 | 16.3 |
| AE | 2.251 [2.242, 2.259] | 0.742 [0.739, 0.745] | 0.066 | 1.098 | 0.588 [0.586, 0.591] | 26.8 | 16.5 |
| QB | 2.048 [2.047, 2.050] | 0.675 [0.675, 0.676] | 0.150 | 0.829 | 0.444 [0.443, 0.445] | 20.2 | 37.6 |
| XE | 2.066 [2.055, 2.070] | 0.681 [0.677, 0.683] | 0.137 | 0.869 | 0.465 [0.462, 0.468] | 21.2 | 34.4 |

counts: predictAll calls 220908, predicted singles 12336715, calcAccJerkNBList calls 223107, active singles 2229405, list entries 126827565

### old

| version | hard wall [s] [min, max] | / base [95 % CI] | predictAll [s] | NBList [s] | NBList / base [95 % CI] | cycles / list entry | predict cycles / single |
| --- | --- | --- | --- | --- | --- | --- | --- |
| base | 1.637 [1.634, 1.652] | 1.000 [0.991, 1.009] | 0.039 | 1.140 | 1.000 [0.990, 1.011] | 45.9 | 16.3 |
| AE | 1.165 [1.160, 1.168] | 0.712 [0.705, 0.713] | 0.039 | 0.673 | 0.590 [0.584, 0.591] | 27.1 | 16.4 |
| QB | 1.044 [1.041, 1.047] | 0.638 [0.632, 0.640] | 0.092 | 0.502 | 0.440 [0.435, 0.443] | 20.2 | 38.3 |
| XE | 1.056 [1.053, 1.063] | 0.645 [0.639, 0.649] | 0.084 | 0.527 | 0.462 [0.457, 0.465] | 21.2 | 34.8 |

counts: predictAll calls 119265, predicted singles 7456156, calcAccJerkNBList calls 120374, active singles 1210249, list entries 76954969

### p100

| version | hard wall [s] [min, max] | / base [95 % CI] | predictAll [s] | NBList [s] | NBList / base [95 % CI] | cycles / list entry | predict cycles / single |
| --- | --- | --- | --- | --- | --- | --- | --- |
| base | 12.062 [12.047, 12.107] | 1.000 [0.996, 1.004] | 0.058 | 1.550 | 1.000 [0.994, 1.006] | 47.6 | 16.6 |
| AE | 11.236 [11.217, 11.264] | 0.931 [0.928, 0.934] | 0.057 | 0.929 | 0.599 [0.598, 0.604] | 28.5 | 16.6 |
| QB | 11.246 [11.219, 11.303] | 0.932 [0.929, 0.937] | 0.136 | 0.675 | 0.436 [0.435, 0.439] | 20.8 | 39.1 |
| XE | 11.075 [11.036, 11.112] | 0.918 [0.913, 0.921] | 0.124 | 0.708 | 0.457 [0.456, 0.460] | 21.8 | 35.6 |

counts: predictAll calls 156751, predicted singles 10739681, calcAccJerkNBList calls 158037, active singles 1447232, list entries 100767294

## Bitwise (final states, differing clusters / clusters, summed over rounds)

| pair | benchmark | old | p100 |
| --- | --- | --- | --- |
| AE vs base | 0 / 6400 | 0 / 2880 | 0 / 2880 |
| XE vs QB | 0 / 6400 | 0 / 2880 | 0 / 2880 |
| XE vs base | 2695 / 6400 | 1835 / 2880 | 2150 / 2880 |
| XE vs XSE (acc round) | 0 / 1280 | 0 / 576 | 0 / 576 |
| XE acc vs XE c1 | 0 / 1280 | 0 / 576 | 0 / 576 |
| dE, dE_SD, E_pot per cluster XE vs XSE | 0 / 1280 | 0 / 576 | 0 / 576 |

## Accuracy (energy error per cluster: |dE| / |E_pot| of the hard step, dE = HardIntegrator energy.de)

| set | version | 50 % | 50 % / base [95 % CI] | 99 % | 99 % / base [95 % CI] | max |
| --- | --- | --- | --- | --- | --- | --- |
| benchmark | base | 4.969e-11 | | 6.360e-06 | | 2.669e-05 |
| benchmark | XE | 4.969e-11 | 1.000 [1.000, 1.000] | 6.360e-06 | 1.000 [1.000, 1.000] | 2.669e-05 |
| benchmark | XSE | 4.969e-11 | 1.000 [1.000, 1.000] | 6.360e-06 | 1.000 [1.000, 1.000] | 2.669e-05 |
| old | base | 6.893e-11 | | 6.166e-06 | | 5.702e-05 |
| old | XE | 6.893e-11 | 1.000 [1.000, 1.000] | 6.166e-06 | 1.000 [1.000, 1.000] | 5.702e-05 |
| old | XSE | 6.893e-11 | 1.000 [1.000, 1.000] | 6.166e-06 | 1.000 [1.000, 1.000] | 5.702e-05 |
| p100 | base | 9.785e-11 | | 1.584e-05 | | 2.669e-05 |
| p100 | XE | 9.785e-11 | 1.000 [1.000, 1.000] | 1.584e-05 | 1.000 [1.000, 1.000] | 2.669e-05 |
| p100 | XSE | 9.785e-11 | 1.000 [1.000, 1.000] | 1.584e-05 | 1.000 [1.000, 1.000] | 2.669e-05 |

## Final-state difference vs base (per cluster: max over particles |dx| / r_rms, |dv| / v_rms)

| set | version | clusters equal | dx 50 % | dx 90 % | dx 99 % | dx max | dv 50 % | dv 99 % | dv max |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| benchmark | XE | 741 / 1280 | 0.00e+00 | 0.00e+00 | 1.03e-16 | 6.45e-15 | 0.00e+00 | 2.66e-15 | 2.80e-13 |
| benchmark | XSE | 741 / 1280 | 0.00e+00 | 0.00e+00 | 1.03e-16 | 6.45e-15 | 0.00e+00 | 2.66e-15 | 2.80e-13 |
| old | XE | 209 / 576 | 0.00e+00 | 0.00e+00 | 6.36e-16 | 3.44e-15 | 5.76e-18 | 2.23e-14 | 3.64e-13 |
| old | XSE | 209 / 576 | 0.00e+00 | 0.00e+00 | 6.36e-16 | 3.44e-15 | 5.76e-18 | 2.23e-14 | 3.64e-13 |
| p100 | XE | 146 / 576 | 0.00e+00 | 5.65e-17 | 4.62e-15 | 1.66e-14 | 4.44e-17 | 3.66e-13 | 1.60e-12 |
| p100 | XSE | 146 / 576 | 0.00e+00 | 5.65e-17 | 4.62e-15 | 1.66e-14 | 4.44e-17 | 3.66e-13 | 1.60e-12 |


## Option A inside the combined build (XKE = XE + counters, round k0)

| set | kernel blocks | blocks with polynomial | blocks skipped | valid lanes | lanes inside r_out | scalar far() calls | far() true |
| --- | --- | --- | --- | --- | --- | --- | --- |
| benchmark | 32.78 M | 5.21 M | 84.1% | 125.6 M | 8.5% | 419 k | 54.2% |
| old | 19.90 M | 3.21 M | 83.9% | 76.5 M | 8.9% | 264 k | 54.3% |
| p100 | 26.40 M | 4.64 M | 82.4% | 101.9 M | 10.3% | 659 k | 46.6% |

## Rounds g1..g5 (base, XE, XEj)

### benchmark

| version | hard wall [s] [min, max] | / base [95 % CI] | predictAll [s] | NBList [s] | NBList / base [95 % CI] | cycles / list entry | predict cycles / single |
| --- | --- | --- | --- | --- | --- | --- | --- |
| base | 3.029 [3.027, 3.043] | 1.000 [0.996, 1.004] | 0.065 | 1.867 | 1.000 [0.995, 1.005] | 45.6 | 16.4 |
| XE | 2.063 [2.060, 2.099] | 0.681 [0.678, 0.693] | 0.137 | 0.871 | 0.467 [0.464, 0.475] | 21.3 | 34.5 |
| XEj | 1.975 [1.968, 1.981] | 0.652 [0.649, 0.654] | 0.137 | 0.785 | 0.420 [0.418, 0.422] | 19.2 | 34.3 |

counts: predictAll calls 220908, predicted singles 12336715, calcAccJerkNBList calls 223107, active singles 2229405, list entries 126827565

### old

| version | hard wall [s] [min, max] | / base [95 % CI] | predictAll [s] | NBList [s] | NBList / base [95 % CI] | cycles / list entry | predict cycles / single |
| --- | --- | --- | --- | --- | --- | --- | --- |
| base | 1.639 [1.633, 1.641] | 1.000 [0.996, 1.004] | 0.040 | 1.140 | 1.000 [0.995, 1.005] | 45.9 | 16.4 |
| XE | 1.057 [1.052, 1.059] | 0.645 [0.642, 0.647] | 0.084 | 0.528 | 0.463 [0.460, 0.465] | 21.3 | 34.8 |
| XEj | 1.000 [0.997, 1.006] | 0.610 [0.608, 0.614] | 0.083 | 0.474 | 0.416 [0.414, 0.419] | 19.1 | 34.6 |

counts: predictAll calls 119265, predicted singles 7456156, calcAccJerkNBList calls 120374, active singles 1210249, list entries 76954969

### p100

| version | hard wall [s] [min, max] | / base [95 % CI] | predictAll [s] | NBList [s] | NBList / base [95 % CI] | cycles / list entry | predict cycles / single |
| --- | --- | --- | --- | --- | --- | --- | --- |
| base | 12.066 [12.042, 12.072] | 1.000 [0.998, 1.002] | 0.058 | 1.550 | 1.000 [0.997, 1.003] | 47.6 | 16.6 |
| XE | 11.062 [11.014, 11.112] | 0.917 [0.913, 0.921] | 0.123 | 0.707 | 0.456 [0.455, 0.459] | 21.7 | 35.5 |
| XEj | 10.995 [10.955, 11.084] | 0.911 [0.908, 0.919] | 0.123 | 0.640 | 0.413 [0.412, 0.414] | 19.7 | 35.4 |

counts: predictAll calls 156751, predicted singles 10739681, calcAccJerkNBList calls 158037, active singles 1447232, list entries 100767294
