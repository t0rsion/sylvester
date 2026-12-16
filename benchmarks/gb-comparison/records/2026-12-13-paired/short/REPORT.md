# Paired timings

See the [protocol](../PROTOCOL.md) for the inputs, timers, and checks.
Time is in seconds. Each ratio divides the baseline by the candidate time.

| Case | Threads requested | Timer | Pairs | Baseline median | Candidate median | Median ratio | Ratio range |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| certify-v1 | 1 | wall_s | 100 | 0.00108582 | 0.00106322 | 1.025 | 0.927 to 1.379 |
| certify-v2 | 1 | wall_s | 100 | 0.0147544 | 0.0147528 | 1.001 | 0.950 to 1.091 |
| verify-v2-cyclic-6 | 1 | wall_s | 100 | 0.00856173 | 0.00855795 | 1.001 | 0.941 to 1.108 |
