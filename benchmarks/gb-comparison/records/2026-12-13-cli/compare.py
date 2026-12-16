"""Compare complete grevlex bases and CLI wall times on the checked-in inputs."""

import argparse
import datetime
import hashlib
import json
import os
import platform
import re
import shutil
import statistics
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
import canon

CASES = [
    "cyclic-7",
    "katsura-9",
    "eco-9",
    "noon-6",
    "eco-10",
    "cyclic-8",
    "katsura-10",
    "eco-11",
    "cyclic-6-q",
    "katsura-6-q",
    "katsura-7-q",
    "eco-8-q",
    "eco-9-q",
    "noon-5-q",
]


def digest(data):
    return hashlib.sha256(data).hexdigest()


def check_syntax(parts, n, rational):
    # The common parser accepts several tool dialects. These three tools
    # print explicit products and consecutive variables x1 through xn.
    variable = r"x[1-9][0-9]*(?:\^[0-9]+)?"
    scalar = r"[0-9]+(?:/{1,2}[1-9][0-9]*)?" if rational else r"[0-9]+"
    term = rf"(?:(?:{scalar}\*)?{variable}(?:\*{variable})*|{scalar})"
    poly = re.compile(rf"[+-]?{term}(?:[+-]{term})*")
    for part in parts:
        if not poly.fullmatch(part.strip()):
            raise ValueError(f"unexpected polynomial syntax in {part[:80]!r}")
        if any(int(m.group(1)) > n for m in canon.MONO_RE.finditer(part)):
            raise ValueError("basis variable outside the input ring")


def canonical(name, output, header):
    variables, p = header
    n = len(variables.split(","))
    lines = output.decode("ascii").splitlines()
    if name == "Singular":
        parts = [line[5:] for line in lines if line.startswith("POLY ")]
        sizes = [line for line in lines if line.startswith("SIZE ")]
        if sizes != [f"SIZE {len(parts)}"] or sum(
            line.startswith("LM ") for line in lines
        ) != len(parts):
            raise ValueError("missing or inconsistent Singular basis size")
    elif name == "msolve":
        body = "".join(line for line in lines if not line.startswith("#")).strip()
        if not body.startswith("[") or not body.endswith("]:"):
            raise ValueError("missing msolve basis")
        parts = body[1:-2].split(",")
        fields = dict(
            tuple(value.strip() for value in line[1:].split(":", 1))
            for line in lines
            if line.startswith("#") and ":" in line
        )
        if (
            fields["field characteristic"] != p
            or fields["variable order"].replace(" ", "") != variables
            or fields["monomial order"] != "graded reverse lexicographical"
            or int(fields["length of basis"].split()[0]) != len(parts)
        ):
            raise ValueError("unexpected msolve ring or basis size")
    else:
        if lines[:2] != header:
            raise ValueError("the output ring differs from the input ring")
        parts = "".join(lines[2:]).split(",")
    if not parts:
        raise ValueError("empty benchmark basis")
    check_syntax(parts, n, int(p) == 0)
    if int(p):
        basis = canon.canon_basis(
            [canon.parse_full_poly(f, n, int(p)) for f in parts], int(p)
        )
    else:
        basis = canon.canon_basis_q([canon.parse_full_poly_q(f, n) for f in parts])
    result = hashlib.sha256()
    for poly in basis:
        result.update(repr(poly).encode("ascii") + b"\n")
    return {"size": len(basis), "sha256": result.hexdigest()}


def commands(tools, path, threads):
    common = ["gb", "--threads", str(threads), "--out-format", "ms", str(path)]
    result = {name: [tools[name], *common] for name in ("candidate", "baseline")}
    if path.stem.endswith("-q"):
        result["unchanged"] = [*result["candidate"], "--stop", "unchanged"]
    result["msolve"] = [tools["msolve"], "-t", str(threads), "-g", "2", "-f", str(path)]
    if threads == 1:
        result["Singular"] = [tools["Singular"], "-q", str(path.with_suffix(".sing"))]
    return result


def measure(case, tools, args, cpus):
    path = ROOT / "inputs" / (case + ".ms")
    header = path.read_text().splitlines()[:2]
    expected = None
    checked = set()
    rows = {}
    hashes = {}
    for threads in args.threads:
        os.sched_setaffinity(0, cpus[:threads])
        os.environ.update(OMP_NUM_THREADS=str(threads), RAYON_NUM_THREADS=str(threads))
        runs = commands(tools, path, threads)
        samples = {key: [] for key in runs}
        rows[threads] = samples
        hashes[threads] = {key: [] for key in runs}
        for index in range(args.repeats + 1):
            # Round zero warms the binaries and checks the output.
            order = list(runs)
            if index % 2 == 0:
                order.reverse()
            for name in order:
                start = time.perf_counter_ns()
                try:
                    output = subprocess.check_output(runs[name], timeout=args.timeout)
                except subprocess.TimeoutExpired:
                    samples[name].append(None)
                    hashes[threads][name].append(None)
                    del runs[name]
                    continue
                samples[name].append(time.perf_counter_ns() - start)
                checksum = digest(output)
                hashes[threads][name].append(checksum)
                key = (name, checksum)
                if key not in checked:
                    basis = canonical(name, output, header)
                    if expected is None:
                        expected = basis
                    if basis != expected:
                        raise ValueError(
                            f"{case} {name}: {basis} differs from {expected}"
                        )
                    checked.add(key)
        if None in samples["candidate"] or all(
            None in samples[k] for k in samples if k in ("msolve", "Singular")
        ):
            raise RuntimeError(f"{case}: no complete comparison")
    return {
        "basis": expected,
        "inputs": {
            p.name: digest(p.read_bytes()) for p in [path, path.with_suffix(".sing")]
        },
        "ns": rows,
        "stdout_sha256": hashes,
    }


def ratio(group, name):
    values = [
        statistics.median(row[name][1:]) / statistics.median(row["candidate"][1:])
        for row in group
        if name in row and None not in row[name] and None not in row["candidate"]
    ]
    if not values:
        return "-"
    wins = sum(v > 1 for v in values)
    return f"{statistics.geometric_mean(values):.3f} ({wins}/{len(values)})"


def report(record):
    print("# CLI comparison on complete bases\n")
    print(
        "Each time is the median wall time in milliseconds, including process startup, input, and basis output."
    )
    print(
        "Each cell discards one warmup. Every completed run agrees on the canonical basis."
    )
    print(
        f"A timeout stops that cell at {record['timeout']} seconds. A dash marks an unrun cell.\n"
    )
    print(
        "The baseline and candidate use the default rational check. It establishes a reduced basis for an ideal containing the input ideal."
    )
    print(
        "Unchanged uses the candidate with `--stop unchanged`. That rule establishes no ideal property."
    )
    print(
        "Agreement on the output does not establish equivalent guarantees. See [the protocol](PROTOCOL.md).\n"
    )
    print("## Speed ratios by field\n")
    print(
        "Each entry is the geometric mean of the other tool's median divided by the candidate's median."
    )
    print(
        "A value above one favors the candidate. Parentheses count cases with a lower candidate median out of all complete pairs."
    )
    print("Only paired, complete cells enter the mean.\n")
    print("| Field | Threads | Baseline | msolve | Singular |")
    print("| --- | ---: | ---: | ---: | ---: |")
    threads = sorted({int(t) for data in record["cases"].values() for t in data["ns"]})
    for rational in (False, True):
        for count in threads:
            group = [
                data["ns"][str(count)]
                for case, data in record["cases"].items()
                if case.endswith("-q") == rational and str(count) in data["ns"]
            ]
            if group:
                cells = ["Q" if rational else "F_p", str(count)]
                cells.extend(
                    ratio(group, name) for name in ("baseline", "msolve", "Singular")
                )
                print("| " + " | ".join(cells) + " |")
    print("\n## Median times in milliseconds\n")
    print(
        "| Case | Threads | Candidate | Baseline | Baseline / candidate | Unchanged | msolve | Singular |"
    )
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for case, data in record["cases"].items():
        for threads, samples in data["ns"].items():
            ms = {
                k: statistics.median(v[1:]) / 1e6
                for k, v in samples.items()
                if None not in v
            }
            cells = [case, str(threads)]
            for name in ["candidate", "baseline", "unchanged", "msolve", "Singular"]:
                cells.append(
                    f"{ms[name]:.3f}"
                    if name in ms
                    else ("timeout" if name in samples else "-")
                )
                if name == "baseline":
                    cells.append(
                        f"{ms[name] / ms['candidate']:.2f}" if name in ms else "-"
                    )
            print("| " + " | ".join(cells) + " |")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report", type=Path)
    parser.add_argument("--baseline", type=Path)
    parser.add_argument("--candidate", type=Path)
    parser.add_argument("--threads", type=int, nargs="+", default=[1, 4])
    parser.add_argument("--repeats", type=int, default=6)
    parser.add_argument("--timeout", type=int, default=90)
    parser.add_argument("--cases", nargs="+", default=CASES, choices=CASES)
    args = parser.parse_args()
    if args.report:
        return report(json.loads(args.report.read_text()))
    cpus = sorted(os.sched_getaffinity(0))
    if not args.candidate or not args.baseline or args.repeats < 1:
        parser.error("supply both binaries and a positive repeat count")
    if len(set(args.cases)) != len(args.cases) or len(set(args.threads)) != len(
        args.threads
    ):
        parser.error("supply each case and thread count once")
    if not all(1 <= n <= len(cpus) for n in args.threads):
        parser.error("the affinity mask must contain enough CPUs")
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    tools = {
        "baseline": args.baseline,
        "candidate": args.candidate,
        "msolve": Path(shutil.which("msolve")),
        "Singular": Path(shutil.which("Singular")),
    }
    record = {
        "host": platform.system() + " " + platform.release() + " " + platform.machine(),
        "python": platform.python_version(),
        "started": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "runner_sha256": digest(Path(__file__).read_bytes()),
        "canon_sha256": digest((ROOT / "canon.py").read_bytes()),
        "cpus": cpus,
        "repeats": args.repeats,
        "timeout": args.timeout,
        "tools": {},
        "cases": {},
    }
    for name, exe in tools.items():
        version = subprocess.check_output(
            [exe, "-V" if name == "msolve" else "--version"]
        )
        record["tools"][name] = {
            "version": version.decode().splitlines()[0],
            "sha256": digest(exe.read_bytes()),
        }
    for case in args.cases:
        print(case, file=sys.stderr)
        record["cases"][case] = measure(case, tools, args, cpus)
        print(json.dumps(record["cases"][case]), file=sys.stderr)
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
