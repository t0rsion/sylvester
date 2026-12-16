# Paired timings against the starting revision

[The report](REPORT.md) compares the working tree with `d4cb30e` on one
Linux host. Both builds use the same runner source and input bytes.
Each build uses its own lockfiles. The candidate refreshes Serde,
`serde_json`, and `pin-project-lite` in the workspace. The runner has
a separate lockfile with the same Serde and `serde_json` updates.
These cases measure changes within Sylvester. The release comparison with
other systems has its own [protocol and results](../../REPORT.md).

## What the timers include

- `compute_s` is the runner's `TIME_S` around `groebner_basis_with_report`.
  It excludes input parsing and output. The prime-field rows use F4 unless
  marked classic. The rational rows use the multimodular driver with its
  default stopping rule. Each runner call has a 120-second deadline.
- `wall_s` runs from process launch through exit, including `taskset`,
  parsing, and output. This overhead can dominate short rows.
  `gb-equality-*` includes both the rational lift and the exact equality
  check. The quotient and Hilbert rows take a supplied basis.
  `certify-*` computes a basis, writes certificate bytes in memory, and
  runs the independent verifier. `verify-*` reads a fixed certificate
  and checks it with `sylv verify --quiet`, the maximum work-unit cap,
  and the default structural limits.

The harness sets a 135-second subprocess timeout. Each cell has one
warmup pair. Timed pairs alternate which build runs first. The median
ratio uses the ratios within pairs. A ratio below one means the candidate
took longer. The range shows the smallest and largest observed ratios.
The lock serializes cooperating timing jobs. Other work on the same host
can affect these samples.

The [second run](short/REPORT.md) checks the timing stability of three
short certificate commands with startup included. It uses the same
binaries and inputs. Both reports retain their own samples.

## What must agree

The runner comparison covers all leading monomials, coefficients, and
exponents in basis order. Prime-field runs must report the requested
backend and pool size. The rational runner reports the requested
concurrency only through its arguments. It must report
`established=unchanged`, which establishes nothing about the input ideal.
Matching outputs alone do not prove correctness.

Non-quiet CLI runs must agree on all stdout bytes. An equality run must
also report that the exact check passed. Before timing certification,
both builds write certificates and the harness compares their hashes.
Before timing verification, both builds must accept the fixed certificate
and print identical output. Each quiet verification must succeed with
empty stdout. The harness marks a failed or incomplete cell DNF.

## Inputs and source identity

`prepare.sh` stages benchmark inputs from the baseline checkout.
`paired.py` defines the synthetic systems and supplied bases. The
`repeated-x` system repeats the same generator to measure the cost of
retaining cofactor positions for redundant input. The v2 files
come from the tracked v2 verification record. The baseline CLI generates
affine and homogeneous v3 files from `eco-8-q.sylq` and
`hom-katsura-6-q.sylq`. The record keeps SHA-256 hashes of these inputs
and the four binaries in `metadata.json`. Reproduction regenerates the
files in a scratch directory.

`revisions.txt` names the baseline and the candidate's parent commit.
`baseline.sha256` and `candidate.sha256` identify the actual source files
in the two build directories. The candidate includes uncommitted changes.
`raw.jsonl` stores the commands, timings, output hashes, and diagnostics.
Pair `-1` is the certificate check outside the timed sample. Pair `0` is
the warmup. The archive compresses both JSON files with Zstandard. The reader
uses `zstdcat` for archived samples. `SHA256SUMS` covers both runs.

## Reproduce

Use Bash, GNU coreutils and tar, Linux `taskset`, Python 3.11 or newer,
and Rust 1.92. Run from the repository root. The build uses CPUs 16 to 31
and a separate target directory for each side. Choose a scratch directory
outside the workspace with space for both builds. Use the same lock as other
timing jobs on the host.

```bash
set -eu
sylv_script=benchmarks/gb-comparison/records/2026-12-13-paired
sylv_scratch=$(mktemp -d -p /var/tmp)
sylv_lock=${SYLVESTER_PCORE_BENCH_LOCK:?set the shared timing lock}
bash "$sylv_script/prepare.sh" "$sylv_scratch" d4cb30e
sylv_record="$sylv_scratch/record"
python3 "$sylv_record/paired.py" "$sylv_record" \
  --bin "$sylv_scratch/bin" --lock "$sylv_lock" --pairs 6
(cd "$sylv_record" && sha256sum -c SHA256SUMS)
```

Timing defaults to CPUs `0-3,12-15`. To run one case in a fresh scratch
directory, replace `--pairs 6` with `--case gb-equality-noon-4 --pairs 2`.
For the second run, use a fresh scratch directory and replace `--pairs 6`
with `--pairs 100 --case certify-v1 --case certify-v2 --case verify-v2-cyclic-6`.
To regenerate both reports from the archive, install Zstandard and run
the following commands in the record directory. If staged inputs are
present, the script checks their hashes as well.

```bash
sha256sum -c SHA256SUMS
python3 paired.py . --report-only
python3 paired.py short --report-only
sha256sum -c SHA256SUMS
```

## Independent checks on the supplied bases

The timed runs compare output bytes. Several outputs also have direct
checks that do not require the earlier executable.

- For pure powers, enumerate the Cartesian product of the exponent ranges.
  Sort by total degree, breaking ties by the negated reversed exponent
  vector. This gives the staircase, including the coordinate order.
  Multiplication by the sum of the variables increments each exponent
  in turn and discards the terms that reach a defining power.
- For a univariate monic relation `f(x)`, multiplication by `x` is cyclic
  with generator `1`. Both polynomials equal `f(t)`. For the block case
  `x^128 = 3`, multiplication by `2*x^8` preserves each exponent class
  modulo eight. Each class gives one cycle with polynomial
  `t^16 - 3*2^16`. The characteristic polynomial is its eighth power.
- In the rational case, let `f(x)` and `g(x,y)` be the two monic
  relations in `spectra-q.text` and let `h` be the queried element.
  The characteristic polynomial is the iterated norm
  `resultant(f, resultant(g, t-h, y), x)`. The inner and outer extensions
  have ranks two and sixteen. The polynomial is square-free, so the
  minimal polynomial has the same factors with the same multiplicities.
- For the Hilbert rows, use inclusion-exclusion on the two monomial
  generators. For degrees `a`, `b`, and least common multiple degree
  `c`, the numerator is `1 - t^a - t^b + t^c`.
