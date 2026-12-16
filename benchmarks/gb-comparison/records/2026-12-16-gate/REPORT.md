# One-thread F4 performance gate

Sylvester 0.6.0 passes the [F4 gate](../../../../docs/f4-design.md)
against msolve 0.11.0 over F_1073741827. All four pairs of complete
canonical bases agree. Each ratio divides Sylvester's median by msolve's
median. A ratio below one favors Sylvester. The geometric mean is 0.69x
and the worst ratio is 0.90x.

| cell | sylvester raw | sylvester (s) | msolve (s) | ratio |
|---|---|---|---|---|
| cyclic-7 | f4/default | 0.091444 | 0.150547 | 0.61x |
| katsura-9 | f4/default | 0.277315 | 0.449533 | 0.62x |
| eco-9 | f4/default | 0.016507 | 0.024326 | 0.68x |
| noon-6 | f4/default | 0.020249 | 0.022617 | 0.90x |

## Protocol

The [driver](https://github.com/t0rsion/sylvester/blob/d4cb30e493ad0e5b13f38a561ce8304ec19496ae/benchmarks/gb-comparison/driver.py)
times the F4 call in the Rust runner and
`core_msolve` in the C runner. A separate msolve CLI call supplies the
basis. The timers exclude process startup and input parsing. The
[CSV](results.csv) records the repeat counts. The
[CLI comparison](../2026-12-13-cli/REPORT.md) includes startup and uses
the reciprocal ratio.

The run started at `2026-12-16T16:59:50.081603+00:00` on a shared Linux
host. CPU affinity was `0-3,12-15`. Each process had a 16 GiB
address space limit from `prlimit`. The host lacked a working user
systemd bus for a group memory limit. Other jobs could use the same cores.

The [source hashes](../2026-12-13-cli/candidate.sha256) cover the library.
The compressed record contains the runner, parser, and driver hashes,
the commands, and the complete bases. To check it from the repository root,
run these commands in Bash.

```sh
set -euo pipefail
sha256sum --quiet -c benchmarks/gb-comparison/records/2026-12-13-cli/candidate.sha256
cd benchmarks/gb-comparison
(cd records/2026-12-16-gate && sha256sum -c SHA256SUMS)
zstdcat records/2026-12-16-gate/results.json.zst | python3 -c '
import json, report, sys
data = json.load(sys.stdin)
for case in report.GATE_CELLS:
    a = data[f"{case}|msolve|-"]
    b = data[f"{case}|sylvester-f4|default"]
    assert a["status"] == b["status"] == "OK"
    assert a["basis"] and a["basis"] == b["basis"]
report.report_gate(data)'
```
