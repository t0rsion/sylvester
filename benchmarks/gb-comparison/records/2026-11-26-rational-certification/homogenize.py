#!/usr/bin/env python3
"""Homogenize `.sylq` inputs with a new last variable `h`.

Usage: homogenize.py <input.sylq> <output.sylq>

Each term of a generator gets h^(d - deg), where d is the largest total
degree among the terms of that generator. The coefficient field is copied
as written. The variable count in line 1 grows by one.
"""

import sys


def homogenize(text):
    lines = [l for l in text.splitlines() if l.strip()]
    nvars = int(lines[0].strip())
    out = [str(nvars + 1)]
    for line in lines[1:]:
        terms = [t.split(",") for t in line.strip().split(";")]
        degs = [sum(int(e) for e in t[1:]) for t in terms]
        top = max(degs)
        out.append(";".join(",".join(t + [str(top - d)]) for t, d in zip(terms, degs)))
    return "\n".join(out) + "\n"


if __name__ == "__main__":
    with open(sys.argv[1]) as f:
        text = f.read()
    with open(sys.argv[2], "w") as f:
        f.write(homogenize(text))
