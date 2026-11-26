#!/usr/bin/env bash
# Run every cell of the rational-certification record, one process at a time.
#
# Usage: run.sh <path to sylv-runner> > raw.txt
#
# Each cell runs up to 3 times. A cell whose first run prints STATUS or
# exits nonzero is not repeated. Each run is pinned to CPUs 0-3,12-15 and
# runs in a memory-capped scope. The runner puts a 600 s timeout on each of
# its two calls (the plain driver and the certified call). The outer
# `timeout 1300` is a backstop above both.
set -u
RUNNER="$1"
HERE="$(cd "$(dirname "$0")" && pwd)"
INPUTS="$HERE/../../inputs"

cells=()
for name in cyclic-4 cyclic-5 cyclic-6 katsura-4 katsura-5 katsura-6 katsura-7 \
    eco-8 eco-9 noon-3 noon-4 noon-5; do
    cells+=("$name-q|$INPUTS/$name-q.sylq")
done
for name in katsura-5 katsura-6 cyclic-5 noon-4; do
    cells+=("hom-$name-q|$HERE/inputs/hom-$name-q.sylq")
done

for cell in "${cells[@]}"; do
    name="${cell%%|*}"
    file="${cell#*|}"
    for rep in 1 2 3; do
        echo "=== CELL $name REP $rep"
        echo "LOADAVG $(cut -d' ' -f1-3 /proc/loadavg)"
        start=$(date +%s.%N)
        out=$(systemd-run --user --scope --quiet -p MemoryMax=16G -p MemorySwapMax=0 \
            taskset -c 0-3,12-15 timeout 1300 "$RUNNER" "$file" rational-certified 1 0 \
            2>&1 | python3 "$HERE/filter.py"; exit "${PIPESTATUS[0]}")
        status=$?
        end=$(date +%s.%N)
        echo "$out"
        echo "EXIT $status"
        echo "WALL_S $(echo "$end - $start" | bc -l)"
        if [ "$status" -ne 0 ] || echo "$out" | grep -q '^STATUS \|^DRIVER_STATUS'; then break; fi
    done
done
echo "=== DONE"
