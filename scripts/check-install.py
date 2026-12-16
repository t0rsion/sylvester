"""Exercise the installed Python distribution without importing the source tree."""

import os
from importlib import metadata

import sylvester

distribution = metadata.distribution("sylvester")
assert distribution.version == sylvester.__version__
if tag := os.environ.get("RELEASE_TAG"):
    assert distribution.version == tag.removeprefix("v")

files = {path.as_posix() for path in distribution.files}
assert {"sylvester/__init__.pyi", "sylvester/py.typed"} <= files

for name in ("LICENSE-MIT", "LICENSE-APACHE"):
    assert any(path.endswith("/licenses/" + name) for path in files), name

ring = sylvester.PolynomialRing.prime_field(32003, ["x"])
f = ring.parse("x^2 + 1")
ideal = ring.ideal([f])
certified = ideal.groebner_basis_certified()
record = sylvester.ResultEnvelope.from_certified(ideal, certified)
loaded = sylvester.ResultEnvelope.from_json(record.to_json())
assert loaded.verify_prime().basis.normal_form(f).is_zero()
assert "theorem" in loaded.lean_receipt(reduce="x^2")
