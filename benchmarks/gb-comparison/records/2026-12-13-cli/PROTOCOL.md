# Comparing CLI runs on complete bases

The [report](REPORT.md) compares two builds of Sylvester with msolve and
Singular on one shared Linux host. The benchmark selects prime-field and
rational systems from the [input set](../../inputs). It covers grevlex
bases only. It omits certification, verification, and proof export. The
[main comparison](../../REPORT.md) has a separate in-process gate.

## Inputs and outputs

Both Sylvester builds use `sylv gb --threads N --out-format ms INPUT.ms`.
Over the rationals the default establishes that the output is the reduced
Gröbner basis of an ideal containing the input ideal. Equality remains
open. The extra column runs the candidate with `--stop unchanged`, which
establishes no ideal property. That column does not enter the speed ratios.

msolve uses `-t N -g 2 -f INPUT.ms`. Singular runs `-q INPUT.sing` on one
core. Each Singular script defines the same generators in a `dp` ring,
sets `redSB`, and computes `simplify(std(I), 1)`. It also prints an internal
time, a size, and leading monomials before the full basis.

The driver checks the outputs outside the timer, including warmups. For
each input and tool, it parses each distinct output once, keyed by SHA-256.
It checks the polynomial syntax and variable range, then uses
[`canon.py`](../../canon.py) to combine equal terms in the input field,
make each polynomial monic, and sort the basis. Each polynomial contributes
its complete canonical representation and a newline to the SHA-256 digest.
A size or digest mismatch stops the run. Agreement checks the results on
these inputs. It does not verify an algorithm or imply that the tools make
the same guarantees.

## Timing

Each sample runs in a fresh process. Wall time includes program startup,
parsing, computation, basis formatting, and reading standard output through
a pipe. Tool-specific formatting and the extra Singular output contribute
to these times. Short runs can spend much of their time on startup.

For each case, the driver runs the one-thread cell before the four-thread
cell. It uses CPU 0 alone, then CPUs 0, 2, 12, and 14. These are distinct
physical cores on the [measurement host](toolchain.txt). Each child inherits
the affinity, `OMP_NUM_THREADS=N`, `RAYON_NUM_THREADS=N`, and
`OPENBLAS_NUM_THREADS=1`. These settings do not reserve the cores.

Each round runs one command at a time. The forward order is candidate,
baseline, unchanged, msolve, and Singular, omitting inapplicable commands.
The warmup uses reverse order. Measured rounds alternate forward and
reverse. The report takes the median after discarding the warmup. A
timeout ends that tool's cell. The ratios use complete pairs of medians.
The count in parentheses gives the number of cases with a lower candidate
median and the number of complete pairs. Fixed ordering, shared load, and
clock variation can affect the results.

## Replay

`samples.json.zst` records the environment, versions, binary hashes, input
hashes, runner and parser hashes, and one normalized basis hash per case.
Each `ns` list starts with the warmup. The parallel `stdout_sha256` lists hash
each output stream. A timeout appears as `null` in both lists. The
record omits the original output streams.

From the repository root, check the record and regenerate its report in Bash.

```sh
set -euo pipefail
record=benchmarks/gb-comparison/records/2026-12-13-cli
(cd "$record" && sha256sum -c SHA256SUMS)
python3 "$record/compare.py" --report <(zstdcat "$record/samples.json.zst") |
  cmp - "$record/REPORT.md"
```

To repeat the experiment, use the source tree that contains this record.
`candidate.sha256` lists the library and CLI sources, manifests, lockfile,
toolchain selection, and path remapping script. Each revision uses its own
lockfile. The build commands assume a local Cargo cache.

```sh
sha256sum --quiet -c "$record/candidate.sha256"
work=$(mktemp -d)
mkdir "$work/base"
git archive d4cb30e493ad0e5b13f38a561ce8304ec19496ae |
  tar -x -C "$work/base"
export CARGO_ENCODED_RUSTFLAGS="$(python3 scripts/release-paths.py flags)"
for tree in "$work/base" .; do
  taskset -c 16-31 cargo +1.92 build --locked --offline --release \
    --manifest-path "$tree/Cargo.toml" -p sylvester-cli --target-dir "$tree/target"
done
taskset -c 0,2,12,14 python3 "$record/compare.py" \
  --candidate target/release/sylv --baseline "$work/base/target/release/sylv" \
  --threads 1 4 --repeats 4 --timeout 180 \
  --cases katsura-7-q eco-9-q katsura-6-q eco-8-q cyclic-6-q noon-5-q \
    cyclic-7 katsura-9 eco-9 noon-6 eco-10 cyclic-8 katsura-10 eco-11 \
  > "$work/samples.json"
python3 "$record/compare.py" --report "$work/samples.json"
```

The driver finds `msolve` and `Singular` on `PATH`. Adjust both CPU masks
on a different host. Paths and build environments can change binary hashes.
