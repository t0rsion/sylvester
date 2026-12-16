#!/usr/bin/env python3
"""Check release metadata from the workspace root and print the tag."""

import re
from pathlib import Path

import tomllib


def manifest(path):
    return tomllib.loads(Path(path).read_text(encoding="utf-8"))


def require_version(source, actual):
    if actual != version:
        raise SystemExit(f"{source} declares {actual}, expected {version}")


version = manifest("Cargo.toml")["package"]["version"]
for member in ("sylvester-cli", "sylvester-py"):
    path = f"crates/{member}/Cargo.toml"
    data = manifest(path)
    require_version(path, data["package"]["version"])
    require_version(
        f"{path} sylvester dependency", data["dependencies"]["sylvester"]["version"]
    )

for name in ("LICENSE-MIT", "LICENSE-APACHE"):
    for directory in ("crates/sylvester-cli", "crates/sylvester-py/licenses"):
        copy = Path(directory, name)
        if copy.read_bytes() != Path(name).read_bytes():
            raise SystemExit(f"{copy} differs from {name}")

path = "crates/sylvester-py/pyproject.toml"
require_version(path, manifest(path)["project"]["version"])
citation = Path("CITATION.cff").read_text(encoding="utf-8")
if re.findall(r"^version: (.+)$", citation, re.MULTILINE) != [version]:
    raise SystemExit(f"CITATION.cff must declare version {version}")
print(f"v{version}")
