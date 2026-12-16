#!/usr/bin/env python3
"""Render REPORT.md from template.md and raw.txt.

Usage: report.py <START_UPTIME_FILE> > REPORT.md

Every measured number in the output comes from raw.txt through this
script. `{{TABLE}}`, `{{RUNS}}`, `{{LOAD_START}}`, and `{{LOAD_RANGE}}` in
template.md are replaced by generated text.
"""

import re
import statistics
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def parse(raw):
    cells = {}
    order = []
    cur = None
    for line in raw.splitlines():
        m = re.match(r"=== CELL (\S+) REP (\d+)", line)
        if m:
            cur = {"name": m.group(1), "rep": int(m.group(2)), "kv": {}, "load": None}
            if m.group(1) not in cells:
                cells[m.group(1)] = []
                order.append(m.group(1))
            cells[m.group(1)].append(cur)
            continue
        if cur is None or line.startswith("==="):
            continue
        key, _, val = line.partition(" ")
        if key == "LOADAVG":
            cur["load"] = val
        cur["kv"][key] = val
    return order, cells


def fmt(x):
    if x < 0.001:
        return f"{x:.6f}"
    return f"{x:.4f}" if x < 100 else f"{x:.2f}"


def med(runs, key):
    vals = [float(r["kv"][key]) for r in runs if key in r["kv"]]
    return (statistics.median(vals), len(vals)) if vals else (None, 0)


def status(run):
    kv = run["kv"]
    if kv.get("EXIT", "0") != "0":
        return f"exit {kv.get('EXIT')}"
    for k in ("STATUS",):
        if k in kv:
            return kv[k]
    return None


def row(name, runs):
    stat = [status(r) for r in runs]
    kinds = sorted({r["kv"].get("KIND", "-") for r in runs})
    terms = sorted({r["kv"].get("TERMS", "-") for r in runs})
    size = sorted({r["kv"].get("SIZE", "-") for r in runs})
    cert = sorted({r["kv"].get("CERT_BYTES", "-") for r in runs})
    outc = sorted({r["kv"].get("VERIFY_OUTCOME", "-") for r in runs})
    drv, _ = med(runs, "DRIVER_S")
    cs, _ = med(runs, "CERTIFY_S")
    vs, _ = med(runs, "VERIFY_S")
    shas = {r["kv"].get("BASIS_SHA256") for r in runs}
    dstat = sorted({r["kv"].get("DRIVER_STATUS", "") for r in runs} - {""})
    ok = [s is None for s in stat]
    cells = [name, "/".join(kinds), "/".join(size), "/".join(terms)]
    cells.append(
        fmt(drv) if drv is not None else ("DNF " + "/".join(dstat) if dstat else "-")
    )
    if all(ok):
        cells.append(fmt(cs))
    else:
        cells.append("DNF " + "/".join(sorted({s for s in stat if s})))
    cells.append("/".join(cert))
    cells.append(fmt(vs) if vs is not None else "-")
    cells.append("/".join(outc))
    cells.append(str(len(runs)))
    if len(shas) > 1 and None not in shas:
        cells[-1] += " (bases differ)"
    return cells


def main():
    raw = (HERE / "raw.txt").read_text()
    order, cells = parse(raw)
    head = (
        "| instance | kind | basis size | basis terms | driver s | certify s "
        "| certificate bytes | verify s | verify outcome | runs |\n"
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: |"
    )
    rows = [head] + ["| " + " | ".join(row(n, cells[n])) + " |" for n in order]
    table = "\n".join(rows)

    runs_head = (
        "| instance | rep | load at start | driver s | certify s | verify s "
        "| peak RSS KiB | process wall s |\n"
        "| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |"
    )
    runs_rows = [runs_head]
    loads = []
    for n in order:
        for r in cells[n]:
            kv = r["kv"]
            loads.append(float(r["load"].split()[0]))
            runs_rows.append(
                "| {} | {} | {} | {} | {} | {} | {} | {} |".format(
                    n,
                    r["rep"],
                    r["load"],
                    kv.get("DRIVER_S", kv.get("DRIVER_STATUS", "-")),
                    kv.get("CERTIFY_S", kv.get("STATUS", "-")),
                    kv.get("VERIFY_S", "-"),
                    kv.get("PEAK_RSS_KB", "-"),
                    kv.get("WALL_S", "-"),
                )
            )
    start = Path(sys.argv[1]).read_text().strip()
    text = (HERE / "template.md").read_text()
    text = text.replace("{{TABLE}}", table)
    text = text.replace("{{RUNS}}", "\n".join(runs_rows))
    text = text.replace("{{LOAD_START}}", start)
    text = text.replace("{{LOAD_RANGE}}", f"{min(loads):.2f} to {max(loads):.2f}")
    sys.stdout.write(text)


if __name__ == "__main__":
    main()
