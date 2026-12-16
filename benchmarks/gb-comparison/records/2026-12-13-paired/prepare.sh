#!/usr/bin/env bash
# Run in the repository root with a fresh scratch directory.
set -euo pipefail

scratch=$(realpath "${1:?scratch directory required}")
case "$scratch/" in
  "$(git rev-parse --show-toplevel)/"*)
    echo "Choose a scratch directory outside the Cargo workspace" >&2
    exit 2 ;;
esac
baseline=$(git rev-parse "${2:-d4cb30e}^{commit}")
script=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
record="$scratch/record"
bench=benchmarks/gb-comparison
runner="$bench/runner"
sources=(Cargo.toml Cargo.lock README.md rust-toolchain.toml benches src crates
  "$runner/Cargo.toml" "$runner/Cargo.lock" "$runner/src")

mkdir "$record" "$scratch/bin" "$scratch"/{baseline,candidate}
cp "$script/"{prepare.sh,paired.py,PROTOCOL.md} "$record/"
printf 'baseline %s\ncandidate HEAD %s\n' "$baseline" "$(git rev-parse HEAD)" > "$record/revisions.txt"
git archive "$baseline" -- "${sources[@]}" "$bench/inputs" \
  "$bench/records/2026-09-18-v2-verification/certificates" \
  "$bench/records/2026-11-26-rational-certification/inputs" | tar xf - -C "$scratch/baseline"
git ls-files --cached --others --exclude-standard -z -- "${sources[@]}" |
  while IFS= read -r -d '' file; do
    if [[ -f "$file" ]]; then printf '%s\0' "$file"; fi
  done | tar --null -T - -cf - | tar xf - -C "$scratch/candidate"
for file in "$runner/"{Cargo.toml,src/main.rs}; do
  cmp "$scratch/baseline/$file" "$scratch/candidate/$file"
done

{
  rustc +1.92 -Vv
  cargo +1.92 -V
} > "$record/toolchain.txt"

build=(taskset -c 16-31 env -u CARGO_ENCODED_RUSTFLAGS
  RUSTFLAGS= CARGO_INCREMENTAL=0 cargo +1.92 build --release --locked --jobs 2)
for side in baseline candidate; do
  (
    cd "$scratch/$side"
    find "${sources[@]}" -type f -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > "$record/$side.sha256"
    export CARGO_TARGET_DIR="$scratch/$side/target"
    "${build[@]}" --manifest-path "$runner/Cargo.toml"
    cp target/release/sylv-runner "$scratch/bin/$side-runner"
    "${build[@]}" -p sylvester-cli --bin sylv
    cp target/release/sylv "$scratch/bin/$side-sylv"
  )
done

python3 "$record/paired.py" "$record" --stage "$scratch/baseline"
cd "$record"
export LC_ALL=C RAYON_NUM_THREADS=1
for pair in 'eco-8-q affine-v3' 'hom-katsura-6-q homogeneous-v3'; do
  read -r input certificate <<< "$pair"
  taskset -c 16-31 "$scratch/bin/baseline-sylv" certify "inputs/$input.sylq" \
    --rationals --threads 1 --memory 8GiB --timeout 90 --certificate "inputs/$certificate.cert" \
    > /dev/null
done
