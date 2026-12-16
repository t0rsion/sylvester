# CLI comparison on complete bases

Each time is the median wall time in milliseconds, including process startup, input, and basis output.
Each cell discards one warmup. Every completed run agrees on the canonical basis.
A timeout stops that cell at 180 seconds. A dash marks an unrun cell.

The baseline and candidate use the default rational check. It establishes a reduced basis for an ideal containing the input ideal.
Unchanged uses the candidate with `--stop unchanged`. That rule establishes no ideal property.
Agreement on the output does not establish equivalent guarantees. See [the protocol](PROTOCOL.md).

## Speed ratios by field

Each entry is the geometric mean of the other tool's median divided by the candidate's median.
A value above one favors the candidate. Parentheses count cases with a lower candidate median out of all complete pairs.
Only paired, complete cells enter the mean.

| Field | Threads | Baseline | msolve | Singular |
| --- | ---: | ---: | ---: | ---: |
| F_p | 1 | 1.627 (8/8) | 1.536 (8/8) | 23.301 (8/8) |
| F_p | 4 | 1.342 (8/8) | 1.489 (8/8) | - |
| Q | 1 | 67.373 (6/6) | 0.419 (1/6) | 1.344 (4/6) |
| Q | 4 | 92.031 (6/6) | 0.771 (2/6) | - |

## Median times in milliseconds

| Case | Threads | Candidate | Baseline | Baseline / candidate | Unchanged | msolve | Singular |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| katsura-7-q | 1 | 299.237 | 54479.150 | 182.06 | 163.468 | 50.302 | 454.589 |
| katsura-7-q | 4 | 213.706 | 54559.839 | 255.30 | 109.979 | 105.235 | - |
| eco-9-q | 1 | 363.934 | 80030.026 | 219.90 | 121.128 | 99.078 | 779.608 |
| eco-9-q | 4 | 196.189 | 79042.819 | 402.89 | 100.568 | 92.718 | - |
| katsura-6-q | 1 | 38.785 | 3332.849 | 85.93 | 18.309 | 16.901 | 47.025 |
| katsura-6-q | 4 | 41.820 | 3302.203 | 78.96 | 27.881 | 25.398 | - |
| eco-8-q | 1 | 69.087 | 6861.985 | 99.32 | 15.808 | 20.688 | 43.398 |
| eco-8-q | 4 | 26.027 | 5775.129 | 221.89 | 21.133 | 24.509 | - |
| cyclic-6-q | 1 | 14.564 | 431.239 | 29.61 | 9.490 | 13.076 | 38.560 |
| cyclic-6-q | 4 | 15.041 | 432.564 | 28.76 | 12.812 | 16.829 | - |
| noon-5-q | 1 | 17.534 | 162.066 | 9.24 | 11.399 | 17.643 | 15.733 |
| noon-5-q | 4 | 13.036 | 152.810 | 11.72 | 9.058 | 18.361 | - |
| cyclic-7 | 1 | 57.975 | 94.080 | 1.62 | - | 93.126 | 928.595 |
| cyclic-7 | 4 | 50.919 | 74.090 | 1.46 | - | 88.129 | - |
| katsura-9 | 1 | 173.922 | 301.865 | 1.74 | - | 269.781 | 6065.337 |
| katsura-9 | 4 | 179.313 | 233.590 | 1.30 | - | 259.333 | - |
| eco-9 | 1 | 11.852 | 18.575 | 1.57 | - | 19.033 | 210.558 |
| eco-9 | 4 | 14.916 | 19.577 | 1.31 | - | 22.853 | - |
| noon-6 | 1 | 13.286 | 17.789 | 1.34 | - | 17.607 | 37.710 |
| noon-6 | 4 | 21.844 | 25.136 | 1.15 | - | 25.086 | - |
| eco-10 | 1 | 51.703 | 81.265 | 1.57 | - | 85.491 | 1969.762 |
| eco-10 | 4 | 54.227 | 74.886 | 1.38 | - | 80.544 | - |
| cyclic-8 | 1 | 1003.594 | 1804.796 | 1.80 | - | 1434.522 | 28249.569 |
| cyclic-8 | 4 | 1038.814 | 1245.178 | 1.20 | - | 1042.070 | - |
| katsura-10 | 1 | 1250.364 | 2178.866 | 1.74 | - | 1868.001 | 48565.536 |
| katsura-10 | 4 | 631.967 | 971.184 | 1.54 | - | 907.864 | - |
| eco-11 | 1 | 301.379 | 507.924 | 1.69 | - | 498.965 | 22324.675 |
| eco-11 | 4 | 191.040 | 275.934 | 1.44 | - | 489.571 | - |
