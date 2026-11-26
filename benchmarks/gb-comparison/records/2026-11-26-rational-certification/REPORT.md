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

| instance | kind | basis size | basis terms | driver s | certify s | certificate bytes | verify s | verify outcome | runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| cyclic-4-q | affine | 7 | 30 | 0.000540 | 0.0010 | 1197 | 0.000151 | accepted | 3 |
| cyclic-5-q | affine | 20 | 232 | 0.0026 | 0.0227 | 13747 | 0.0131 | accepted | 3 |
| cyclic-6-q | affine | 45 | 1135 | 0.0211 | 0.4957 | 100544 | 0.3851 | accepted | 3 |
| katsura-4-q | affine | 13 | 168 | 0.0024 | 0.0102 | 5950 | 0.0045 | accepted | 3 |
| katsura-5-q | affine | 22 | 528 | 0.0098 | 0.0711 | 22063 | 0.0444 | accepted | 3 |
| katsura-6-q | affine | 41 | 1923 | 0.0564 | 0.7868 | 105489 | 0.6012 | accepted | 3 |
| katsura-7-q | affine | 74 | 6823 | 0.3252 | 9.5888 | 532508 | 4.9291 | exhausted the certificate needs more than the cap on verifier work units, which is 4000000000 | 3 |
| eco-8-q | affine | 59 | 2704 | 0.0443 | 1.9235 | 269469 | 1.5287 | accepted | 3 |
| eco-9-q | affine | 106 | 8423 | 0.2141 | 21.9122 | 1673346 | 4.5173 | exhausted the certificate needs more than the cap on verifier work units, which is 4000000000 | 3 |
| noon-3-q | affine | 11 | 85 | 0.000885 | 0.0021 | 2387 | 0.000393 | accepted | 3 |
| noon-4-q | affine | 28 | 443 | 0.0038 | 0.0154 | 12771 | 0.0054 | accepted | 3 |
| noon-5-q | affine | 72 | 2343 | 0.0200 | 0.1522 | 81312 | 0.0809 | accepted | 3 |
| hom-katsura-5-q | homogeneous | 22 | 528 | 0.0096 | 0.0604 | 17099 | 0.0437 | accepted | 3 |
| hom-katsura-6-q | homogeneous | 41 | 1923 | 0.0565 | 0.7281 | 80039 | 0.5998 | accepted | 3 |
| hom-cyclic-5-q | homogeneous | 38 | 538 | 0.0040 | 0.0200 | 12244 | 0.0127 | accepted | 3 |
| hom-noon-4-q | homogeneous | 28 | 443 | 0.0040 | 0.0112 | 9682 | 0.0052 | accepted | 3 |

## Per-run values

All runs, in the order they ran. `load at start` is the 1, 5, and 15 minute load average read from `/proc/loadavg` at the start of the process.

| instance | rep | load at start | driver s | certify s | verify s | peak RSS KiB | process wall s |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| cyclic-4-q | 1 | 10.22 7.86 9.26 | 0.000513524 | 0.001001881 | 0.000148419 | 4804 | .021678178 |
| cyclic-4-q | 2 | 10.22 7.86 9.26 | 0.00053975 | 0.001012689 | 0.000151462 | 4724 | .020614185 |
| cyclic-4-q | 3 | 10.22 7.86 9.26 | 0.000540015 | 0.001050019 | 0.000153466 | 4716 | .016375279 |
| cyclic-5-q | 1 | 10.22 7.86 9.26 | 0.002551403 | 0.022681897 | 0.013098784 | 5436 | .047331129 |
| cyclic-5-q | 2 | 10.22 7.86 9.26 | 0.002569161 | 0.022747656 | 0.013182134 | 5480 | .058838559 |
| cyclic-5-q | 3 | 10.22 7.86 9.26 | 0.002546963 | 0.022409172 | 0.012922905 | 5296 | .057296048 |
| cyclic-6-q | 1 | 10.22 7.86 9.26 | 0.021133311 | 0.493454217 | 0.384925093 | 8244 | .921060213 |
| cyclic-6-q | 2 | 10.22 7.86 9.26 | 0.021395402 | 0.499897186 | 0.385078747 | 8224 | .925805981 |
| cyclic-6-q | 3 | 10.22 7.86 9.26 | 0.02092717 | 0.495658244 | 0.387700725 | 8132 | .920777563 |
| katsura-4-q | 1 | 10.22 7.86 9.26 | 0.002400321 | 0.010196238 | 0.004485399 | 5084 | .035573611 |
| katsura-4-q | 2 | 10.22 7.86 9.26 | 0.002318665 | 0.010241169 | 0.004505253 | 5116 | .035018118 |
| katsura-4-q | 3 | 10.22 7.86 9.26 | 0.002436884 | 0.010250422 | 0.004536316 | 5016 | .034992164 |
| katsura-5-q | 1 | 10.22 7.86 9.26 | 0.00965555 | 0.070975537 | 0.044194464 | 5728 | .143273820 |
| katsura-5-q | 2 | 10.22 7.86 9.26 | 0.009812704 | 0.071056048 | 0.044427317 | 5688 | .144813660 |
| katsura-5-q | 3 | 10.22 7.86 9.26 | 0.009769458 | 0.071138505 | 0.044609308 | 5584 | .151658302 |
| katsura-6-q | 1 | 10.22 7.86 9.26 | 0.056435498 | 0.791577019 | 0.601146446 | 8128 | 1.470618262 |
| katsura-6-q | 2 | 10.37 7.93 9.28 | 0.056536416 | 0.786371192 | 0.60212599 | 8004 | 1.464928904 |
| katsura-6-q | 3 | 10.37 7.93 9.28 | 0.055590742 | 0.786848275 | 0.601187457 | 8124 | 1.460052126 |
| katsura-7-q | 1 | 10.37 7.93 9.28 | 0.323580722 | 9.480753516 | 4.937813908 | 16360 | 14.774000704 |
| katsura-7-q | 2 | 10.52 8.07 9.30 | 0.329139667 | 9.588790642 | 4.929083126 | 16256 | 14.867088380 |
| katsura-7-q | 3 | 12.40 8.61 9.46 | 0.325162944 | 9.630636585 | 4.91472311 | 16200 | 14.891107771 |
| eco-8-q | 1 | 12.66 8.87 9.53 | 0.044323064 | 1.922340629 | 1.528865464 | 12400 | 3.518364236 |
| eco-8-q | 2 | 11.89 8.77 9.49 | 0.044286385 | 1.923496415 | 1.52328061 | 12468 | 3.508433065 |
| eco-8-q | 3 | 11.17 8.67 9.46 | 0.044651886 | 1.927669705 | 1.5286500589999998 | 12468 | 3.521844588 |
| eco-9-q | 1 | 11.17 8.67 9.46 | 0.220612575 | 21.912224621 | 4.477587288 | 41996 | 26.642115231 |
| eco-9-q | 2 | 7.95 8.13 9.25 | 0.214131274 | 21.91399542 | 4.517285588 | 41868 | 26.665172742 |
| eco-9-q | 3 | 6.56 7.78 9.11 | 0.213775755 | 21.875649801 | 4.58348624 | 41880 | 26.701342946 |
| noon-3-q | 1 | 5.42 7.41 8.95 | 0.000884999 | 0.002205557 | 0.000392655 | 5036 | .022550932 |
| noon-3-q | 2 | 5.42 7.41 8.95 | 0.000886689 | 0.002139604 | 0.0003958 | 4916 | .014380163 |
| noon-3-q | 3 | 5.42 7.41 8.95 | 0.000837997 | 0.002147755 | 0.00038899 | 4968 | .014175291 |
| noon-4-q | 1 | 5.42 7.41 8.95 | 0.003861745 | 0.015576858 | 0.005434443 | 5572 | .032168264 |
| noon-4-q | 2 | 5.42 7.41 8.95 | 0.003797687 | 0.015435472 | 0.00540374 | 5588 | .051309373 |
| noon-4-q | 3 | 5.42 7.41 8.95 | 0.00379881 | 0.015259478 | 0.005386818 | 5608 | .043359219 |
| noon-5-q | 1 | 5.42 7.41 8.95 | 0.020034692 | 0.152199397 | 0.0815896 | 8204 | .271217708 |
| noon-5-q | 2 | 5.42 7.41 8.95 | 0.020232639 | 0.15160109 | 0.080870039 | 8320 | .274582115 |
| noon-5-q | 3 | 5.42 7.41 8.95 | 0.020023986 | 0.152154932 | 0.08080404 | 8312 | .270506507 |
| hom-katsura-5-q | 1 | 5.42 7.41 8.95 | 0.009594552 | 0.06052198 | 0.043832724 | 5660 | .137167877 |
| hom-katsura-5-q | 2 | 5.42 7.41 8.95 | 0.009905491 | 0.060420501 | 0.043613465 | 5648 | .136355191 |
| hom-katsura-5-q | 3 | 5.42 7.41 8.95 | 0.009635746 | 0.060327117 | 0.043735974 | 5628 | .127389902 |
| hom-katsura-6-q | 1 | 5.23 7.34 8.91 | 0.056500501 | 0.732240727 | 0.599675514 | 7712 | 1.408271235 |
| hom-katsura-6-q | 2 | 5.23 7.34 8.91 | 0.056472575 | 0.728106816 | 0.599783813 | 7780 | 1.407714220 |
| hom-katsura-6-q | 3 | 5.23 7.34 8.91 | 0.057570129 | 0.727356213 | 0.603504078 | 7744 | 1.413930509 |
| hom-cyclic-5-q | 1 | 5.23 7.34 8.91 | 0.004134457 | 0.019967919 | 0.012671907 | 5660 | .051163573 |
| hom-cyclic-5-q | 2 | 5.23 7.34 8.91 | 0.003864864 | 0.01998125 | 0.012688179 | 5592 | .054644216 |
| hom-cyclic-5-q | 3 | 5.23 7.34 8.91 | 0.003972863 | 0.020126591 | 0.012867144 | 5560 | .054610833 |
| hom-noon-4-q | 1 | 5.23 7.34 8.91 | 0.004006374 | 0.01128061 | 0.005166661 | 5504 | .044016609 |
| hom-noon-4-q | 2 | 5.23 7.34 8.91 | 0.004156795 | 0.011154925 | 0.005224846 | 5428 | .047394809 |
| hom-noon-4-q | 3 | 5.23 7.34 8.91 | 0.003977462 | 0.011049491 | 0.005239025 | 5512 | .041502894 |

## Setup

- Library: the commit named in `COMMIT.txt` of this directory, which carries version 0.5.0. Its tree under `src/` is the tree of the 0.5.0 release.
- Runner: `benchmarks/gb-comparison/runner/src/main.rs` at the same commit, built in place `--release` with `cargo +1.92`, `-j 6`, under `taskset -c 16-31`.
- Machine: Intel Core i9-13900KS, Linux 7.3.x, rustc 1.92.0.
- Pinning: every timed process ran under `taskset -c 0-3,12-15`, inside `systemd-run --user --scope -p MemoryMax=16G -p MemorySwapMax=0`, one at a time. The commands are in `run.sh`. `filter.py` drops the basis lines from the runner output and keeps the term count and the SHA-256 of the dropped lines.
- Load: other jobs shared the machine. The `uptime` line before the first run read `15:57:14 up 1 day,  1:19,  7 users,  load average: 10.22, 7.86, 9.26`. The 1 minute load average read 5.23 to 12.66 across the starts of the runs. The affinity set is not exclusive, so absolute times carry noise.
- Timeouts: the runner gives each of its two calls a 600 s timeout. `run.sh` adds `timeout 1300` around the process.

To reproduce, from this directory: `python3 homogenize.py ../../inputs/<family>-q.sylq inputs/hom-<family>-q.sylq` for the four families, `./run.sh <runner> > raw.txt`, then `python3 report.py <file with the uptime line> > REPORT.md`.

## Limits

- One machine, one build, wall clock, single-threaded cells. The load above is not controlled.
- The median of at most 3 runs has no confidence interval.
- `driver s` and `certify s` come from separate calls. The certify call runs its own driver, so `certify s` includes a second driver run and the table does not split it further.
- `verify s` uses the default limits of `verify_rational`. The library call uses wider limits, so a cell can show `exhausted` here while the library accepted the bytes. For an `exhausted` cell, `verify s` is the time until the verifier stopped at the cap. It is not a time to a verdict, and the cell carries no claim about the certificate.
- The affine instances run the kind 1 path, which also computes the basis of the homogenized input. The homogeneous instances run kind 0. The two groups are different inputs, so their times do not compare the two kinds on one ideal.
- The table makes no claim about other instances, other machines, or other thread counts.
