# Rational certification, 2026-11-26

This record measures `Ideal::<Rationals>::groebner_basis_certified`, which writes and checks a `sylv-gb-cert-v3` certificate. `REPORT.md` is generated from `template.md` and `raw.txt` by `report.py`. The tables below hold no hand-typed measurement.

## What each column measures

Each cell is one process of the runner mode `rational-certified` with one thread. The process runs three steps in order.

1. Driver: a plain `Ideal::<Rationals>::groebner_basis(RationalOptions::new())` with a 600 s timeout. The column `driver s` is its wall time from `std::time::Instant`.
2. Certify: `groebner_basis_certified(RationalOptions::new())` with a 600 s timeout. The column `certify s` is the wall time of the whole call. The call includes its own multimodular driver run, the certificate writer, the prime-field leg, and the verifier run inside the library (`verify_rational_with_limits` with the call's own limits). It does not reuse the result of step 1.
3. Verify: `sylvester::verify::verify_rational` with default limits on the certificate bytes. The column `verify s` is its wall time. The column `verify outcome` is `accepted`, `exhausted` (a cap or the deadline), or `rejected`.

`kind` is `homogeneous` for a kind 0 certificate and `affine` for kind 1. `basis size` and `basis terms` count the polynomials and the terms of the certified basis. `certificate bytes` is the length of the v3 byte string.

The affine instances are the twelve `*-q.sylq` files under `benchmarks/gb-comparison/inputs/`. The homogeneous instances `hom-*` are in `inputs/` of this directory. `homogenize.py` makes them from the files of the same family: it appends a last variable `h` and pads every term of a generator with `h` to the largest total degree among the terms of that generator.

## Table

Times are seconds. Each cell ran up to 3 times, and the table reports the median over the `runs` column. A cell whose first run stopped early (a `STATUS` line or a nonzero exit) was not repeated and is marked `DNF`. Where a cell has several values in a column, they are joined with `/`.

{{TABLE}}

## Per-run values

All runs, in the order they ran. `load at start` is the 1, 5, and 15 minute load average read from `/proc/loadavg` at the start of the process.

{{RUNS}}

## Setup

- Library: the commit named in `COMMIT.txt` of this directory, which carries version 0.5.0. Its tree under `src/` is the tree of the 0.5.0 release.
- Runner: `benchmarks/gb-comparison/runner/src/main.rs` at the same commit, built in place `--release` with `cargo +1.92`, `-j 6`, under `taskset -c 16-31`.
- Machine: Intel Core i9-13900KS, Linux 7.3.x, rustc 1.92.0.
- Pinning: every timed process ran under `taskset -c 0-3,12-15`, inside `systemd-run --user --scope -p MemoryMax=16G -p MemorySwapMax=0`, one at a time. The commands are in `run.sh`. `filter.py` drops the basis lines from the runner output and keeps the term count and the SHA-256 of the dropped lines.
- Load: other jobs shared the machine. The `uptime` line before the first run read `{{LOAD_START}}`. The 1 minute load average read {{LOAD_RANGE}} across the starts of the runs. The affinity set is not exclusive, so absolute times carry noise.
- Timeouts: the runner gives each of its two calls a 600 s timeout. `run.sh` adds `timeout 1300` around the process.

To reproduce, from this directory: `python3 homogenize.py ../../inputs/<family>-q.sylq inputs/hom-<family>-q.sylq` for the four families, `./run.sh <runner> > raw.txt`, then `python3 report.py <file with the uptime line> > REPORT.md`.

## Limits

- One machine, one build, wall clock, single-threaded cells. The load above is not controlled.
- The median of at most 3 runs has no confidence interval.
- `driver s` and `certify s` come from separate calls. The certify call runs its own driver, so `certify s` includes a second driver run and the table does not split it further.
- `verify s` uses the default limits of `verify_rational`. The library call uses wider limits, so a cell can show `exhausted` here while the library accepted the bytes. For an `exhausted` cell, `verify s` is the time until the verifier stopped at the cap. It is not a time to a verdict, and the cell carries no claim about the certificate.
- The affine instances run the kind 1 path, which also computes the basis of the homogenized input. The homogeneous instances run kind 0. The two groups are different inputs, so their times do not compare the two kinds on one ideal.
- The table makes no claim about other instances, other machines, or other thread counts.
