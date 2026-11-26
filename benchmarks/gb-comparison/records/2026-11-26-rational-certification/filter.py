#!/usr/bin/env python3
"""Reduce one `sylv-runner` rational-certified output for raw.txt.

Reads stdout of the runner on stdin. Passes every line through except the
basis lines (LM, POLY, and coefficient lines). At the end of input it
prints `TERMS <n>`, the term count of the basis, and `BASIS_SHA256 <hex>`,
the SHA-256 of the dropped basis lines, so equal bases across repetitions
are visible without storing them.
"""

import hashlib
import re
import sys

basis = hashlib.sha256()
terms = 0
seen = False
coeff = re.compile(r"^-?\d+/\d+ [\d ]+$")
for line in sys.stdin:
    text = line.rstrip("\n")
    if text.startswith("LM ") or coeff.match(text):
        basis.update(line.encode())
        seen = True
        continue
    if text.startswith("POLY "):
        basis.update(line.encode())
        terms += int(text.split()[1])
        seen = True
        continue
    print(text, flush=True)
if seen:
    print(f"TERMS {terms}")
    print(f"BASIS_SHA256 {basis.hexdigest()}")
