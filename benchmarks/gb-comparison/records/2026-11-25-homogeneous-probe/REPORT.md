# Homogeneous check probe, 2026-11-25

This record measures whether a homogeneous rational basis can be checked with exact T1 and T2 over `Q` plus one certified prime. It also compares that check with the cofactor-tracking `Ideal<Rationals>::check_basis_equality`. It is the Gate-2 probe of the v0.5 plan. The tables below are generated from `raw.txt`.

## What was measured

Each instance runs the multimodular driver `Ideal<Rationals>::groebner_basis` with default options and a 300 s timeout. That gives the candidate basis `G`. The check then has these steps, each timed with `std::time::Instant`.

1. Driver: `G`, with size, term count, and the largest coefficient bit length (numerator or denominator).
2. Shape and T2: `normal_form::check_basis` on `G`.
3. T1: the normal form of every input generator by `G`. Every remainder must be zero.
4. Prime leg: clear denominators with `ClearedPolynomial::of`, take the image at the first prime of the driver sequence that passes the leading-coefficient test, and run `groebner_basis_certified` with the F4 backend. The step records the certificate size. It also tests that every `lm(g)`, `g` in `G`, is divisible by some `lm(h)`, `h` in the certified basis (the "lucky prime" test). The reported time covers clearing, the image, and the certified run, which includes the library verifier.
5. Standalone `verify::verify` on the certificate bytes.
6. Baseline: `check_basis_equality(G, Budget::new().timeout(300 s).memory_limit(16 GiB))` on the same input.

The check total is step 2 plus step 3 plus step 4. Step 5 and the driver are reported but not added. The prime is the first prime from 2^31 - 1 downward whose image keeps every leading coefficient nonzero. The probe reimplements that scan, because the driver's own `usable` is private.

Homogeneous instances: the twisted cubic, the 2x2 minors of a generic 3x4 matrix, and the homogenizations of katsura-5, katsura-6, cyclic-5, cyclic-6, and noon-4 from the `-q.sylq` files. The homogenizing variable `h` is last in the variable order. Affine instances: katsura-5, cyclic-5, noon-4, and eco-8, each from its `-q.sylq` file. For these the probe computes the affine basis `G` and the basis `H` of the homogenized input. It runs steps 2 to 5 on `H`, then substitutes `h = 1` into `H`. It checks that every `g` in `G` reduces to zero modulo the substituted list, and that every leading monomial of the substituted list is divisible by some `lm(g)`.

Step 6 runs in its own process, so a failure there loses nothing else. Each process runs one instance step group. Instances that finish in under 60 s ran three times, and the tables report the median. Longer ones ran once.

Peak RSS is `VmHWM` from `/proc/self/status`, read at the end of the process. `/usr/bin/time` is not installed on this machine. The value covers the whole process, driver included, so it bounds the check from above.

## Setup

- Source: the probe commit `d02c620f742126784c41bbeaa1388776e4f8333e` on top of `ea34ddf`. The probe is in `probe.rs.txt`, verbatim. It is a `#[cfg(test)]` module of the library crate, with every probe an `#[ignore]` test.
- Toolchain: rustc 1.92.0 (ded5c06cf 2025-12-08), `cargo +1.92`, release profile.
- Machine: Intel Core i9-13900KS, Linux 7.3.x.
- CPU affinity: `taskset -c 0-3,12-15` for every measured process.
- Memory: every process ran in `systemd-run --user --scope -p MemoryMax=16G -p MemorySwapMax=0`. A cap kill would be recorded as OOM. No run was killed.
- Build: `taskset -c 16-31 cargo +1.92 test --release --lib --no-run`.
- Run: one process at a time, for each test `taskset -c 0-3,12-15 sylvester-<hash> --ignored --exact probe::<test> --nocapture`, inside the scope above.
- Load: other jobs shared the machine during the runs. The 1-minute load average read 20.52 when the last run ended. The affinity set is not exclusive, so absolute times carry noise. The first (crashed) attempt used a different, uncapped run order. Nothing from it is recorded.

## Tables

### Table 1. Driver basis and check steps, homogeneous instances

Times are seconds, median over the runs column. Step 4 includes clearing, the image, the F4 run, certificate writing, and the in-library verifier. Peak RSS is the largest VmHWM at the end of any run, driver included.

| instance | runs | G | terms | max bits | driver | step 2 shape+T2 | step 3 T1 | step 4 prime leg | check (2+3+4) | step 5 verify | cert bytes | lucky | peak RSS MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| twisted-cubic | 3 | 3 | 6 | 1 | 0.0004 | 0.0000 | 0.0000 | 0.0001 | 0.0001 | 0.0000 | 165 | true | 6.3 |
| minors-3x4 | 3 | 18 | 36 | 1 | 0.0006 | 0.0003 | 0.0000 | 0.0003 | 0.0006 | 0.0000 | 1043 | true | 6.8 |
| hom-noon-4 | 3 | 28 | 443 | 15 | 0.0032 | 0.3121 | 0.0000 | 0.0022 | 0.3143 | 0.0009 | 5005 | true | 7.8 |
| hom-katsura-5 | 3 | 22 | 528 | 61 | 0.0095 | 2.5134 | 0.0002 | 0.0102 | 2.5239 | 0.0052 | 10873 | true | 7.6 |
| hom-cyclic-5 | 3 | 38 | 538 | 8 | 0.0035 | 0.2520 | 0.0001 | 0.0032 | 0.2552 | 0.0015 | 7283 | true | 7.6 |
| hom-katsura-6 | 1 | 41 | 1923 | 115 | 0.0534 | 74.7320 | 0.0002 | 0.0706 | 74.8029 | 0.0389 | 51295 | true | 11.2 |
| hom-cyclic-6 | 1 | 99 | 3502 | 37 | 0.0417 | 82.3750 | 0.0001 | 0.0498 | 82.4250 | 0.0278 | 57089 | true | 11.4 |

### Table 2. Result values and prime

| instance | step 2 result | step 3 nonzero | step 4 prime | primes skipped by usable | not divisible | step 5 result | Established |
| --- | --- | ---: | ---: | ---: | ---: | --- | --- |
| twisted-cubic | Ok(()) | 0 | 2147483647 | 0 | 0 | accepted | Some(Unchanged) |
| minors-3x4 | Ok(()) | 0 | 2147483647 | 0 | 0 | accepted | Some(Unchanged) |
| hom-noon-4 | Ok(()) | 0 | 2147483647 | 0 | 0 | accepted | Some(Unchanged) |
| hom-katsura-5 | Ok(()) | 0 | 2147483647 | 0 | 0 | accepted | Some(Unchanged) |
| hom-cyclic-5 | Ok(()) | 0 | 2147483647 | 0 | 0 | accepted | Some(Unchanged) |
| hom-katsura-6 | Ok(()) | 0 | 2147483647 | 0 | 0 | accepted | Some(Unchanged) |
| hom-cyclic-6 | Ok(()) | 0 | 2147483647 | 0 | 0 | accepted | Some(Unchanged) |

### Table 3. Baseline `check_basis_equality` against the check

The baseline ran in its own process with a 300 s timeout, a 16 GiB in-process memory limit, and a 16 GiB cgroup cap. Peak RSS includes the driver run.

| instance | runs | baseline (step 6) | result | baseline peak RSS MiB | check (2+3+4) | ratio baseline / check |
| --- | ---: | ---: | --- | ---: | ---: | ---: |
| twisted-cubic | 3 | 0.0001 | equal | 6.3 | 0.0001 | 0.8 |
| minors-3x4 | 3 | 0.0029 | equal | 6.8 | 0.0006 | 4.5 |
| hom-noon-4 | 3 | 0.5994 | equal | 7.8 | 0.3143 | 1.9 |
| hom-katsura-5 | 3 | 15.0219 | equal | 8.7 | 2.5239 | 6.0 |
| hom-cyclic-5 | 3 | 28.3768 | equal | 14.5 | 0.2552 | 111.2 |
| hom-katsura-6 | 1 | 300.0058 | DNF Timeout | 19.5 | 74.8029 | >4.0 |
| hom-cyclic-6 | 1 | 300.0024 | DNF Timeout | 19.6 | 82.4250 | >3.6 |

### Table 4. Affine instances

G is the affine basis, H the basis of the homogenized input. The dehomogenization columns check H at `h = 1` against G.

| instance | runs | G | G terms | H | H terms | H terms / G terms | check of H (2+3+4) | dehomogenization check | G not zero mod H at h=1 | lm(H at h=1) not divisible by lm(G) | step 4 lucky | step 5 | peak RSS MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- | ---: |
| affine-katsura-5 | 3 | 22 | 528 | 22 | 528 | 1.00 | 2.2891 | 0.0006 | 0 | 0 | true | accepted | 7.9 |
| affine-cyclic-5 | 3 | 20 | 232 | 38 | 538 | 2.32 | 0.2656 | 0.0002 | 0 | 0 | true | accepted | 7.7 |
| affine-noon-4 | 3 | 28 | 443 | 28 | 443 | 1.00 | 0.3341 | 0.0003 | 0 | 0 | true | accepted | 8.0 |
| affine-eco-8 | 1 | 59 | 2704 | 101 | 4184 | 1.55 | 300.2886 | 0.0119 | 0 | 0 | true | accepted | 17.3 |

### Table 5. Affine driver and prime-leg detail

| instance | G driver | H driver | H max bits | step 2 | step 3 | step 4 | step 5 | cert bytes | prime | step 2 result |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| affine-katsura-5 | 0.0090 | 0.0088 | 61 | 2.2819 | 0.0002 | 0.0071 | 0.0038 | 10873 | 2147483647 | Ok(()) |
| affine-cyclic-5 | 0.0021 | 0.0034 | 8 | 0.2624 | 0.0001 | 0.0032 | 0.0015 | 7283 | 2147483647 | Ok(()) |
| affine-noon-4 | 0.0033 | 0.0031 | 15 | 0.3318 | 0.0000 | 0.0023 | 0.0009 | 5005 | 2147483647 | Ok(()) |
| affine-eco-8 | 0.0383 | 0.0449 | 46 | 300.0017 | 0.0001 | 0.2868 | 0.1339 | 204242 | 2147483647 | Err(Timeout) |

### Table 6. Process wall time per run (seconds)

| test | wall seconds per run | exit codes |
| --- | --- | --- |
| twisted_cubic_check | 0.023, 0.018, 0.016 | 0, 0, 0 |
| twisted_cubic_baseline | 0.007, 0.007, 0.006 | 0, 0, 0 |
| minors_check | 0.007, 0.007, 0.008 | 0, 0, 0 |
| minors_baseline | 0.010, 0.010, 0.009 | 0, 0, 0 |
| noon4_check | 0.324, 0.341, 0.348 | 0, 0, 0 |
| noon4_baseline | 0.588, 0.655, 0.619 | 0, 0, 0 |
| katsura5_check | 2.119, 2.570, 2.983 | 0, 0, 0 |
| katsura5_baseline | 14.206, 17.044, 15.049 | 0, 0, 0 |
| cyclic5_check | 0.284, 0.280, 0.284 | 0, 0, 0 |
| cyclic5_baseline | 28.402, 28.027, 29.607 | 0, 0, 0 |
| katsura6_check | 74.914 | 0 |
| katsura6_baseline | 300.081 | 0 |
| cyclic6_check | 82.507 | 0 |
| cyclic6_baseline | 300.056 | 0 |
| affine_noon4 | 0.360, 0.360, 0.365 | 0, 0, 0 |
| affine_katsura5 | 2.518, 2.225, 2.331 | 0, 0, 0 |
| affine_cyclic5 | 0.335, 0.295, 0.282 | 0, 0, 0 |
| affine_eco8 | 300.540 | 0 |

### Gate values

| criterion | instance | value | threshold | verdict |
| --- | --- | ---: | ---: | --- |
| check time (2+3+4), seconds | hom-katsura-5 | 2.5239 | 30 | PASS |
| peak RSS, MiB | hom-katsura-5 | 7.6 | 2048 | PASS |
| baseline / check | hom-katsura-5 | 6.0 | 3 | PASS |
| check time (2+3+4), seconds | hom-cyclic-5 | 0.2552 | 30 | PASS |
| peak RSS, MiB | hom-cyclic-5 | 7.6 | 2048 | PASS |
| baseline / check | hom-cyclic-5 | 111.2 | 3 | PASS |
| affine full check (2+3+4 plus dehomogenization), seconds | affine-katsura-5 | 2.2898 | 30 | PASS |
| H terms / G terms | affine-katsura-5 | 1.00 | 3 | PASS |
| affine full check (2+3+4 plus dehomogenization), seconds | affine-cyclic-5 | 0.2658 | 30 | PASS |
| H terms / G terms | affine-cyclic-5 | 2.32 | 3 | PASS |
| affine full check (2+3+4 plus dehomogenization), seconds | affine-noon-4 | 0.3344 | 30 | PASS |
| H terms / G terms | affine-noon-4 | 1.00 | 3 | PASS |

## Gate evaluation

The criteria come from phase 0 of the v0.5 plan. The "Gate values" table above lists each number with its verdict.

Homogeneous gate, for homogenized katsura-5 and cyclic-5:

- Check time (steps 2, 3, 4) under 30 s: PASS for both.
- Peak RSS under 2 GiB: PASS for both. The process peak is a few MiB.
- At least 3x faster than `check_basis_equality`, or finishing where the baseline times out at 300 s: PASS for both. Both baselines finished, so the ratio column decides.

Affine criterion, for homogenized katsura-5-q, cyclic-5-q, and noon-4-q:

- Full check under 30 s, with the dehomogenization check added: PASS for all three.
- `H` terms at most 3x `G` terms: PASS for all three. The ratio is in Table 4.

Overall: PASS on the homogeneous gate and PASS on the affine criterion.

## Notes and limits

- Step 2 dominates every check. The T2 reduction of all pairs over `Q` carries the cost. Step 3 and the prime leg are small by comparison, and the standalone verifier re-check (step 5) is smaller than step 4.
- Every prime was lucky. All instances used the first prime of the sequence, and the "not divisible" column is zero everywhere. A failed divisibility test would be inconclusive, never a refutation, so this probe says nothing about how often the first prime is unlucky on other inputs.
- `Established` is `Unchanged` for every driver run. The driver establishes nothing about the ideal. Only the check in this probe, if the steps pass, supports equality.
- A passing run of steps 2 to 4 is not the full claimed check. The probe does not test that `G` is homogeneous, and `check_basis` tests reducedness and monic form only. The library check in phase 1 must test homogeneity itself.
- katsura-6 and cyclic-6 are outside the gate. Their check totals are over 30 s, and the baseline times out at 300 s on both. They show that the check finishes where the baseline does not, on one run each.
- affine eco-8 did not finish. Its step 2 returned `Err(Timeout)` at the 300 s cap, so the check-of-H and full-check values in its Table 4 row are the cap, not a measurement. The dehomogenization columns for eco-8 and its prime-leg values are valid, because those steps ran on the basis the driver returned. Eco-8 is not part of the affine criterion.
- Baseline times in this record differ from the 2026-09-18 record for the same inputs. That record ran with a different lock and load. Compare ratios inside this record only.
- Single-run rows (katsura-6, cyclic-6, eco-8) have no spread. Rows with three runs report the median, and Table 6 lists each wall time.
- No run hit the memory cap, so no row carries an OOM label.
