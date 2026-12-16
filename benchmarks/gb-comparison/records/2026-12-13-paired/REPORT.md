# Paired timings

See the [protocol](PROTOCOL.md) for the inputs, timers, and checks.
Time is in seconds. Each ratio divides the baseline by the candidate time.

| Case | Threads requested | Timer | Pairs | Baseline median | Candidate median | Median ratio | Ratio range |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| cyclic-7 | 1 | compute_s | 6 | 0.0851432 | 0.0530727 | 1.604 | 1.599 to 1.643 |
| cyclic-7 | 4 | compute_s | 6 | 0.0568307 | 0.0413588 | 1.377 | 1.337 to 1.402 |
| katsura-9 | 1 | compute_s | 6 | 0.284586 | 0.163438 | 1.743 | 1.732 to 1.763 |
| katsura-9 | 4 | compute_s | 6 | 0.134351 | 0.0911225 | 1.492 | 1.390 to 1.621 |
| katsura-10 | 1 | compute_s | 6 | 2.11026 | 1.16548 | 1.803 | 1.728 to 1.851 |
| katsura-10 | 4 | compute_s | 6 | 0.808338 | 0.551765 | 1.520 | 1.289 to 1.695 |
| eco-9 | 1 | compute_s | 6 | 0.0138752 | 0.00935203 | 1.483 | 1.464 to 1.503 |
| eco-9 | 4 | compute_s | 6 | 0.0101439 | 0.00737951 | 1.388 | 1.283 to 1.521 |
| noon-6 | 1 | compute_s | 6 | 0.0124649 | 0.0100168 | 1.243 | 1.227 to 1.257 |
| noon-6 | 4 | compute_s | 6 | 0.0116398 | 0.00926776 | 1.256 | 1.237 to 1.274 |
| katsura-9-p32003 | 1 | compute_s | 6 | 0.281208 | 0.16038 | 1.751 | 1.635 to 1.765 |
| katsura-9-p32003 | 4 | compute_s | 6 | 0.1266 | 0.0900549 | 1.401 | 1.337 to 1.436 |
| f2-16 | 1 | compute_s | 6 | 1.00806 | 0.0943597 | 10.672 | 10.486 to 10.804 |
| f2-16 | 4 | compute_s | 6 | 0.44275 | 0.0791163 | 5.622 | 5.545 to 6.525 |
| classic-cyclic-6 | 1 | compute_s | 6 | 0.340738 | 0.279903 | 1.217 | 1.194 to 1.254 |
| rational-cyclic-6 | 1 | compute_s | 6 | 0.0209666 | 0.00760347 | 2.772 | 2.689 to 2.873 |
| rational-cyclic-6 | 4 | compute_s | 6 | 0.0154338 | 0.0055801 | 2.774 | 2.724 to 2.972 |
| rational-katsura-6 | 1 | compute_s | 6 | 0.0563186 | 0.0178861 | 3.151 | 3.109 to 3.215 |
| rational-katsura-6 | 4 | compute_s | 6 | 0.045706 | 0.014441 | 3.167 | 3.136 to 3.209 |
| rational-eco-9 | 1 | compute_s | 6 | 0.214557 | 0.0728724 | 2.949 | 2.906 to 2.960 |
| rational-eco-9 | 4 | compute_s | 6 | 0.148876 | 0.0468171 | 3.164 | 2.621 to 3.551 |
| rational-cyclic-7 | 1 | compute_s | 6 | 4.27617 | 1.85449 | 2.311 | 2.277 to 2.324 |
| rational-cyclic-7 | 4 | compute_s | 6 | 3.12229 | 1.38766 | 2.243 | 2.156 to 2.479 |
| gb-equality-noon-4 | 1 | wall_s | 6 | 0.203338 | 0.00672772 | 30.283 | 29.530 to 30.984 |
| gb-equality-cyclic-5 | 1 | wall_s | 6 | 17.2593 | 0.0910853 | 189.371 | 187.715 to 191.644 |
| gb-equality-katsura-5 | 1 | wall_s | 6 | 11.8192 | 0.421589 | 28.048 | 27.973 to 28.141 |
| gb-equality-repeated-x | 1 | wall_s | 6 | 0.433217 | 0.00140065 | 310.914 | 283.202 to 379.287 |
| staircase | 1 | wall_s | 6 | 0.0147367 | 0.0046461 | 3.151 | 2.759 to 3.287 |
| wide-staircase | 1 | wall_s | 6 | 0.043774 | 0.00416931 | 10.648 | 9.828 to 11.233 |
| matrix-fp | 1 | wall_s | 6 | 0.00276849 | 0.00196859 | 1.413 | 1.382 to 1.504 |
| characteristic-fp | 1 | wall_s | 6 | 1.0217 | 0.00202099 | 506.917 | 451.615 to 552.004 |
| minimal-fp | 1 | wall_s | 6 | 0.0529483 | 0.00198495 | 26.699 | 24.131 to 29.152 |
| minimal-fp-blocks | 1 | wall_s | 6 | 0.00155833 | 0.00104548 | 1.458 | 1.409 to 1.556 |
| characteristic-q | 1 | wall_s | 6 | 0.26528 | 0.00268516 | 99.304 | 91.239 to 112.362 |
| minimal-q | 1 | wall_s | 6 | 4.44302 | 0.00268874 | 1658.280 | 1537.252 to 1856.206 |
| pure-powers | 1 | wall_s | 6 | 0.185406 | 0.00163065 | 114.047 | 96.627 to 124.423 |
| disjoint-supports | 1 | wall_s | 6 | 0.0304407 | 0.00117328 | 26.238 | 23.246 to 29.012 |
| overlap | 1 | wall_s | 6 | 0.0226819 | 0.00125932 | 18.202 | 16.466 to 20.081 |
| certify-v1 | 1 | wall_s | 6 | 0.00114392 | 0.00112705 | 1.017 | 0.986 to 1.041 |
| certify-v2 | 1 | wall_s | 6 | 0.0149075 | 0.0148605 | 1.002 | 0.983 to 1.018 |
| certify-v3 | 1 | wall_s | 6 | 2.37779 | 1.1537 | 2.065 | 2.026 to 2.083 |
| verify-v2-cyclic-6 | 1 | wall_s | 6 | 0.00862997 | 0.00850654 | 1.018 | 0.994 to 1.028 |
| verify-v2-eco-8 | 1 | wall_s | 6 | 0.0905789 | 0.0746385 | 1.212 | 1.150 to 1.232 |
| verify-affine-v3 | 1 | wall_s | 6 | 1.67804 | 1.41707 | 1.175 | 1.141 to 1.195 |
| verify-homogeneous-v3 | 1 | wall_s | 6 | 0.649885 | 0.551917 | 1.178 | 1.168 to 1.248 |

## Median peak resident memory

Each runner process reads its own high-water mark from `/proc/self/status`.

| Case | Threads requested | Baseline KiB | Candidate KiB |
| --- | ---: | ---: | ---: |
| cyclic-7 | 1 | 9414 | 8330 |
| cyclic-7 | 4 | 11794 | 9482 |
| katsura-9 | 1 | 15584 | 14176 |
| katsura-9 | 4 | 19282 | 18670 |
| katsura-10 | 1 | 50704 | 46296 |
| katsura-10 | 4 | 67870 | 64174 |
| eco-9 | 1 | 5082 | 4912 |
| eco-9 | 4 | 6266 | 6112 |
| noon-6 | 1 | 5466 | 5286 |
| noon-6 | 4 | 6530 | 6756 |
| katsura-9-p32003 | 1 | 16228 | 15494 |
| katsura-9-p32003 | 4 | 19890 | 19380 |
| f2-16 | 1 | 28860 | 30850 |
| f2-16 | 4 | 34352 | 31014 |
| classic-cyclic-6 | 1 | 4292 | 4238 |
| rational-cyclic-6 | 1 | 5724 | 5244 |
| rational-cyclic-6 | 4 | 6676 | 6162 |
| rational-katsura-6 | 1 | 6638 | 6136 |
| rational-katsura-6 | 4 | 7432 | 6944 |
| rational-eco-9 | 1 | 12694 | 11276 |
| rational-eco-9 | 4 | 15724 | 13794 |
| rational-cyclic-7 | 1 | 55394 | 49886 |
| rational-cyclic-7 | 4 | 70262 | 58502 |
