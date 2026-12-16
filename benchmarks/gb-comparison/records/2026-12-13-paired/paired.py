#!/usr/bin/env python3
"""Stage shared inputs, record paired timings, and render the raw samples."""

import argparse
import fcntl
import hashlib
import itertools
import json
import math
import os
import platform
import random
import statistics
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path

SIDES = ("baseline", "candidate")
RUNNERS = ("f4", "classic", "rational")
BENCH = Path("benchmarks/gb-comparison")
WORK_CAP = ("--max-work-units", str(2**64 - 1))
EQUALITY = (
    "--rationals",
    "--stop",
    "unchanged",
    "--threads",
    "1",
    "--check-equality",
    "--memory",
    "8GiB",
    "--timeout",
    "90",
)
FROM_BASIS = ("--from-basis", "--memory", "192MiB")
V2 = ("cyclic-6.cert", "eco-8.cert")
V3 = ("affine-v3.cert", "homogeneous-v3.cert")


@dataclass(frozen=True)
class Case:
    name: str
    input: str
    mode: str
    flags: tuple[str, ...] = ()
    threads: tuple[int, ...] = (1,)
    modulus: int = 1073741827

    def command(self, threads):
        path = f"inputs/{self.input}"
        if self.mode in RUNNERS:
            modulus = 0 if self.mode == "rational" else self.modulus
            return [path, self.mode, str(threads), str(modulus)]
        if self.mode == "verify":
            return ["verify", path, *WORK_CAP, "--quiet"]
        return [self.mode, path, *self.flags]


CASES = [
    *(
        Case(name, f"{name}.syl", "f4", threads=(1, 4))
        for name in ("cyclic-7", "katsura-9", "katsura-10", "eco-9", "noon-6")
    ),
    Case("katsura-9-p32003", "katsura-9.syl", "f4", threads=(1, 4), modulus=32003),
    Case("f2-16", "f2-16.syl", "f4", threads=(1, 4), modulus=2),
    Case("classic-cyclic-6", "cyclic-6.syl", "classic"),
    *(
        Case(f"rational-{name}", f"{name}-q.sylq", "rational", threads=(1, 4))
        for name in ("cyclic-6", "katsura-6", "eco-9")
    ),
    Case("rational-cyclic-7", "cyclic-7.syl", "rational", threads=(1, 4)),
    *(
        Case(f"gb-equality-{name}", f"{name}-q.sylq", "gb", EQUALITY)
        for name in ("noon-4", "cyclic-5", "katsura-5")
    ),
    Case("gb-equality-repeated-x", "repeated-x.sylq", "gb", EQUALITY),
    Case(
        "staircase",
        "staircase.text",
        "quotient",
        (*FROM_BASIS, "--dimension", "--standard-monomials"),
    ),
    Case(
        "wide-staircase",
        "wide-staircase.text",
        "quotient",
        (*FROM_BASIS, "--dimension", "--standard-monomials"),
    ),
    Case(
        "matrix-fp",
        "matrix.text",
        "quotient",
        (*FROM_BASIS, "--matrix", "x + y + z + w"),
    ),
    *(
        Case(
            f"{query}-fp",
            "spectra-fp.text",
            "quotient",
            (*FROM_BASIS, f"--{query}", "x"),
        )
        for query in ("characteristic", "minimal")
    ),
    Case(
        "minimal-fp-blocks",
        "spectra-blocks.text",
        "quotient",
        (*FROM_BASIS, "--minimal", "2*x^8"),
    ),
    *(
        Case(
            f"{query}-q",
            "spectra-q.text",
            "quotient",
            (*FROM_BASIS, f"--{query}", "x + 2/3*y + 3/11*x*y + 1/17"),
        )
        for query in ("characteristic", "minimal")
    ),
    *(
        Case(name, f"{name}.text", "hilbert", FROM_BASIS)
        for name in ("pure-powers", "disjoint-supports", "overlap")
    ),
    Case(
        "certify-v1",
        "cyclic-4.syl",
        "certify",
        ("--modulus", "1073741827", "--backend", "classic", "--threads", "1"),
    ),
    Case(
        "certify-v2",
        "cyclic-6.syl",
        "certify",
        ("--modulus", "1073741827", "--backend", "f4", "--threads", "1"),
    ),
    Case("certify-v3", "cyclic-6-q.sylq", "certify", ("--rationals", "--threads", "1")),
    *(Case(f"verify-v2-{name.removesuffix('.cert')}", name, "verify") for name in V2),
    *(Case(f"verify-{name.removesuffix('.cert')}", name, "verify") for name in V3),
]


def text_basis(names, *polynomials, domain="modulus: 32003"):
    return "\n".join([f"# vars: {names}", f"# {domain}", *polynomials, ""]).encode()


def binary_system():
    n = 16
    rng = random.Random(1278 + n)

    def term(i, j):
        return ",".join(["1", *(str((k == i) + (k == j)) for k in range(n))])

    lines = [str(n), *(term(i, i) + ";" + term(i, n) for i in range(n))]
    lines.extend(
        ";".join(
            term(i, j)
            for i in range(n)
            for j in range(i + 1, n + 1)
            if rng.getrandbits(1)
        )
        for _ in range(n)
    )
    return ("\n".join(lines) + "\n").encode()


def stage_inputs(record, baseline):
    bench = baseline / BENCH
    inputs = record / "inputs"
    inputs.mkdir()
    synthetic = {
        "f2-16.syl": binary_system(),
        "repeated-x.sylq": b"1\n" + b"1,1\n" * 96,
        "staircase.text": text_basis(
            "x1, x2, x3, x4, x5, x6", *(f"x{i}^5" for i in range(1, 7))
        ),
        "wide-staircase.text": text_basis(
            ", ".join(f"x{i}" for i in range(1, 15)), *(f"x{i}^2" for i in range(1, 15))
        ),
        "matrix.text": text_basis("x, y, z, w", "x^4", "y^4", "z^4", "w^4"),
        "spectra-fp.text": text_basis("x", "x^256 + 3*x^255 - 5*x^254 + 11*x - 13"),
        "spectra-blocks.text": text_basis("x", "x^128 - 3"),
        "spectra-q.text": text_basis(
            "x, y",
            "x^16 + 3/7*x^15 - 5/7*x^14 + 11/7*x - 13/7",
            "y^2 + 2/5*y - 3/5*x + 7/5",
            domain="coefficients: rationals",
        ),
        "pure-powers.text": text_basis("x, y", "x^4096", "y^4096"),
        "disjoint-supports.text": text_basis("x, y, z", "x^1600*y", "z"),
        "overlap.text": text_basis("x, y", "x^1401", "x^1400*y"),
    }
    for name in sorted({case.input for case in CASES} - set(V3)):
        if name in synthetic:
            data = synthetic[name]
        elif name in V2:
            data = (
                bench / "records/2026-09-18-v2-verification/certificates" / name
            ).read_bytes()
        else:
            data = (bench / "inputs" / name).read_bytes()
        (inputs / name).write_bytes(data)
    records = bench / "records/2026-11-26-rational-certification/inputs"
    (inputs / "hom-katsura-6-q.sylq").write_bytes(
        (records / "hom-katsura-6-q.sylq").read_bytes()
    )
    (inputs / "eco-8-q.sylq").write_bytes((bench / "inputs/eco-8-q.sylq").read_bytes())


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def file_hash(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def runner_result(stdout, mode, threads):
    lines = iter(stdout.splitlines())
    metadata, leading, basis = {}, [], []
    for line in lines:
        key, _, value = line.partition(b" ")
        if key == b"STATUS":
            raise ValueError(line.decode())
        if key == b"LM":
            leading.append(value)
        elif key == b"POLY":
            count = int(value)
            terms = list(itertools.islice(lines, count))
            if (
                not terms
                or len(terms) != count
                or any(not term or term[0] not in b"0123456789-" for term in terms)
            ):
                raise ValueError("invalid POLY block")
            basis.append(terms)
        else:
            key = key.decode()
            if key in metadata:
                raise ValueError(f"duplicate runner field {key}")
            metadata[key] = value.decode()
    if int(metadata["SIZE"]) != len(basis) or leading != [
        terms[0].partition(b" ")[2] for terms in basis
    ]:
        raise ValueError("SIZE, LM, and POLY disagree")
    elapsed = float(metadata["TIME_S"])
    if not math.isfinite(elapsed) or elapsed <= 0:
        raise ValueError("invalid TIME_S")
    if mode == "rational":
        if "established=unchanged" not in metadata["LIFT"].split():
            raise ValueError("expected LIFT established=unchanged")
    else:
        for field in (f"backend={mode}", f"threads_used={threads}"):
            if field not in metadata["COUNTERS"].split():
                raise ValueError(f"expected {field}")
    payload = b"\n".join(
        [*leading, *(b"\n".join([b"POLY", *terms]) for terms in basis)]
    )
    return {"result": sha256(payload), "compute_s": elapsed, "diagnostics": metadata}


def tail(data):
    return (data or b"")[-2000:].decode(errors="replace")


def sample(record, binary, case, threads, number, side, args):
    argv = case.command(threads)
    if case.mode == "certify":
        argv.extend(("--memory", "8GiB", "--timeout", "90"))
    if number == -1:
        if case.mode == "verify":
            argv.remove("--quiet")
        elif case.mode == "certify":
            argv.extend(("--certificate", "check.cert"))
    command = ["taskset", "-c", args.cores, str(binary), *argv]
    row = {
        "case": case.name,
        "threads": threads,
        "pair": number,
        "side": side,
        "command": [*command[:3], binary.name, *argv],
        "started_unix_ns": time.time_ns(),
        "loadavg": os.getloadavg(),
    }
    env = dict(os.environ, LC_ALL="C", RAYON_NUM_THREADS=str(threads))
    start = time.monotonic_ns()
    try:
        run = subprocess.run(
            command,
            check=False,
            cwd=record,
            env=env,
            capture_output=True,
            timeout=args.timeout,
        )
    except subprocess.TimeoutExpired as error:
        return dict(
            row,
            wall_s=(time.monotonic_ns() - start) / 1e9,
            error="process timeout",
            stdout=tail(error.stdout),
            stderr=tail(error.stderr),
        )
    row.update(
        wall_s=(time.monotonic_ns() - start) / 1e9,
        exit=run.returncode,
        stderr=tail(run.stderr),
    )
    try:
        if run.returncode:
            raise ValueError(f"exit {run.returncode}")
        if case.mode in RUNNERS:
            row.update(runner_result(run.stdout, case.mode, threads))
        elif case.mode == "verify" and number != -1:
            if run.stdout:
                raise ValueError("quiet verifier wrote stdout")
        elif not run.stdout.strip():
            raise ValueError("empty output")
        elif (
            case.mode == "gb"
            and b"# equality_check: passed" not in run.stdout.splitlines()
        ):
            raise ValueError("missing exact equality check")
        else:
            row["result"] = sha256(run.stdout)
            if case.mode == "certify" and number == -1:
                certificate = record / "check.cert"
                row["certificate"] = file_hash(certificate)
                certificate.unlink()
    except (KeyError, OSError, ValueError) as error:
        row.update(error=str(error), stdout=tail(run.stdout))
    return row


def problem(rows):
    errors = [
        f"{row['side']} pair {row['pair']} {row['error']}"
        for row in rows
        if "error" in row
    ]
    if errors:
        return ", ".join(errors)
    if len({row["result"] for row in rows if "result" in row}) > 1:
        return "results differ"
    if len({row["certificate"] for row in rows if "certificate" in row}) > 1:
        return "certificates differ"
    return None


def measure(record, cells, binaries, args):
    with args.lock.open("a") as lock, (record / "raw.jsonl").open("x") as raw:
        for case, threads in cells:
            rows = []
            kind = "runner" if case.mode in RUNNERS else "sylv"
            first = -1 if case.mode in ("verify", "certify") else 0
            for number in range(first, args.pairs + 1):
                order = SIDES if number % 2 else SIDES[::-1]
                fcntl.flock(lock, fcntl.LOCK_EX)
                try:
                    for side in order:
                        row = sample(
                            record,
                            binaries[f"{side}-{kind}"],
                            case,
                            threads,
                            number,
                            side,
                            args,
                        )
                        rows.append(row)
                        print(
                            json.dumps(row, separators=(",", ":")), file=raw, flush=True
                        )
                finally:
                    fcntl.flock(lock, fcntl.LOCK_UN)
                if problem(rows):
                    break
            print(f"{case.name} {threads} requested threads", flush=True)


def incomplete(rows, mode, pairs):
    first = -1 if mode in ("verify", "certify") else 0
    expected = set(itertools.product(range(first, pairs + 1), SIDES))
    if (
        len(rows) != len(expected)
        or {(row["pair"], row["side"]) for row in rows} != expected
    ):
        return True
    for row in rows:
        if row.get("exit") != 0:
            return True
        if (mode != "verify" or row["pair"] == -1) and not row.get("result"):
            return True
        if mode == "certify" and row["pair"] == -1 and not row.get("certificate"):
            return True
    return False


def read_record(path):
    archive = path.with_name(path.name + ".zst")
    if archive.exists():
        return subprocess.check_output(["zstdcat", archive])
    return path.read_bytes()


def report(record):
    metadata = json.loads(read_record(record / "metadata.json"))
    if (record / "inputs").exists():
        for name, digest in metadata["inputs"].items():
            if file_hash(record / "inputs" / name) != digest:
                raise ValueError(f"input changed: {name}")
    samples = {}
    for line in read_record(record / "raw.jsonl").splitlines():
        row = json.loads(line)
        samples.setdefault((row["case"], row["threads"]), []).append(row)
    protocol = os.path.relpath(Path(__file__).with_name("PROTOCOL.md"), record)
    table = [
        "# Paired timings",
        "",
        f"See the [protocol]({protocol}) for the inputs, timers, and checks.",
        "Time is in seconds. Each ratio divides the baseline by the candidate time.",
        "",
        "| Case | Threads requested | Timer | Pairs | Baseline median | Candidate median | Median ratio | Ratio range |",
        "| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    failures = []
    memory = []
    for case in metadata["cells"]:
        name, threads, timer = (case[key] for key in ("name", "threads", "timer"))
        rows = samples.get((name, threads), [])
        pairs = {n: {} for n in range(1, metadata["pairs"] + 1)}
        for row in rows:
            if "error" not in row and row["pair"] in pairs:
                pairs[row["pair"]][row["side"]] = row.get(timer)
        failure = problem(rows)
        complete = sum(all(pair.get(side) for side in SIDES) for pair in pairs.values())
        if (
            failure
            or complete != len(pairs)
            or incomplete(rows, case["mode"], len(pairs))
        ):
            failures.append(
                f"- {name}, {threads} requested threads. {complete} complete pairs. "
                f"{failure or 'Incomplete record'}."
            )
            continue
        baseline, candidate = zip(
            *(tuple(pair[side] for side in SIDES) for pair in pairs.values())
        )
        ratios = [old / new for old, new in zip(baseline, candidate)]
        median = statistics.median
        table.append(
            f"| {name} | {threads} | {timer} | {complete} | {median(baseline):.6g} | "
            f"{median(candidate):.6g} | {median(ratios):.3f} | {min(ratios):.3f} to {max(ratios):.3f} |"
        )
        if case["mode"] in RUNNERS:
            peaks = [
                median(
                    int(r["diagnostics"]["PEAK_RSS_KB"])
                    for r in rows
                    if r["pair"] > 0 and r["side"] == side
                )
                for side in SIDES
            ]
            memory.append(f"| {name} | {threads} | {peaks[0]:g} | {peaks[1]:g} |")
    if memory:
        table.extend(
            [
                "",
                "## Median peak resident memory",
                "",
                "Each runner process reads its own high-water mark from `/proc/self/status`.",
                "",
                "| Case | Threads requested | Baseline KiB | Candidate KiB |",
                "| --- | ---: | ---: | ---: |",
                *memory,
            ]
        )
    if failures:
        table.extend(["", "## DNF", "", *failures])
    (record / "REPORT.md").write_text("\n".join(table) + "\n")
    return bool(failures)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", type=Path)
    actions = parser.add_mutually_exclusive_group(required=True)
    actions.add_argument("--stage", type=Path, metavar="BASELINE_SOURCE")
    actions.add_argument("--bin", type=Path, metavar="DIR")
    actions.add_argument("--report-only", action="store_true")
    parser.add_argument("--lock", type=Path)
    parser.add_argument(
        "--case", action="append", choices=[case.name for case in CASES]
    )
    parser.add_argument("--cores", default="0-3,12-15")
    parser.add_argument("--pairs", type=int, default=6)
    parser.add_argument("--timeout", type=float, default=135)
    args = parser.parse_args()
    record = args.record.resolve()
    if args.stage:
        stage_inputs(record, args.stage)
        return False
    if args.report_only:
        return report(record)
    if any(
        (record / name).exists()
        for name in (
            "raw.jsonl",
            "metadata.json",
            "raw.jsonl.zst",
            "metadata.json.zst",
            "check.cert",
        )
    ):
        parser.error("measurement requires a fresh record directory")
    if (
        not args.lock
        or args.pairs < 2
        or args.pairs % 2
        or not math.isfinite(args.timeout)
        or args.timeout <= 0
    ):
        parser.error(
            "measurement needs --lock, a positive even --pairs, and a positive --timeout"
        )
    cells = [
        (case, threads)
        for case in CASES
        if not args.case or case.name in args.case
        for threads in case.threads
    ]
    binaries = {
        f"{side}-{kind}": (args.bin / f"{side}-{kind}").resolve(strict=True)
        for side in SIDES
        for kind in ("runner", "sylv")
    }
    before = {name: file_hash(path) for name, path in binaries.items()}
    cpu = next(
        (
            line.partition(":")[2].strip()
            for line in Path("/proc/cpuinfo").read_text().splitlines()
            if line.startswith("model name")
        ),
        "unknown",
    )
    metadata = {
        "cpu": cpu,
        "host": platform.platform(),
        "python": platform.python_version(),
        "cores": args.cores,
        "pairs": args.pairs,
        "timeout_s": args.timeout,
        "env": {"LC_ALL": "C", "RAYON_NUM_THREADS": "requested threads"},
        "binaries": before,
        "inputs": {
            path.name: file_hash(path) for path in sorted((record / "inputs").iterdir())
        },
        "cells": [
            {
                "name": case.name,
                "input": case.input,
                "mode": case.mode,
                "threads": threads,
                "timer": "compute_s" if case.mode in RUNNERS else "wall_s",
                "modulus": case.modulus if case.mode in ("f4", "classic") else None,
            }
            for case, threads in cells
        ],
    }
    (record / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    measure(record, cells, binaries, args)
    if any(file_hash(path) != before[name] for name, path in binaries.items()):
        raise ValueError("a measured binary changed")
    failed = report(record)
    checksums = [
        f"{file_hash(path)}  {path.name}"
        for path in sorted(record.iterdir())
        if path.is_file() and path.name != "SHA256SUMS"
    ]
    (record / "SHA256SUMS").write_text("\n".join(checksums) + "\n")
    return failed


if __name__ == "__main__":
    raise SystemExit(main())
