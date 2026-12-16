"""The public operators, quotient algebra, and result records."""

import subprocess
import sys
from fractions import Fraction
from types import SimpleNamespace

import pytest
import sylvester


def test_ring_generators_and_polynomial_operators(prime_ring):
    x, y, z = prime_ring.gens
    assert prime_ring.zero.is_zero()
    assert prime_ring.one == 1 + prime_ring.zero
    assert x + y == y + x
    assert x - y == -(y - x)
    assert 3 * x == x * 3
    assert (x + y) ** 2 == x**2 + 2 * x * y + y**2
    assert (x + y).add(z, timeout=1.0) == x + y + z
    assert (x + y).sub(1) == x + y - 1
    assert (x + y).mul(2) == 2 * x + 2 * y
    assert (x + y).neg() == -(x + y)
    assert (x + y).pow(0) == prime_ring.one


def test_rational_operator_coercion_is_exact():
    ring = sylvester.PolynomialRing.rationals(["x", "y"])
    x, y = ring.gens
    expression = Fraction(1, 2) * x + y
    assert expression == ring.parse("1/2*x + y")
    assert expression.mul(Fraction(2, 3)) == ring.parse("1/3*x + 2/3*y")
    assert expression + (1, 2) == ring.parse("1/2*x + y + 1/2")


def test_coefficient_integer_conversion_runs_once(rational_ring):
    class Counter:
        calls = 0

        def __index__(self):
            self.calls += 1
            return self.calls

    coefficient = Counter()
    x = rational_ring.gens[0]
    assert x + coefficient == x + 1
    assert coefficient.calls == 1


def test_coefficient_attributes_are_exact_integers(rational_ring):
    x = rational_ring.gens[0]
    exact = SimpleNamespace(numerator=2, denominator=-4)
    assert x + exact == x - Fraction(1, 2)
    assert rational_ring.polynomial([(exact, [1, 0, 0])]) == -Fraction(1, 2) * x

    inexact = SimpleNamespace(numerator=2.5, denominator=4)
    with pytest.raises(TypeError):
        x.add(inexact)
    with pytest.raises(ValueError):
        rational_ring.polynomial([(inexact, [1, 0, 0])])


def test_coefficient_attributes_with_zero_denominator_raise_ring_error(prime_ring):
    coefficient = SimpleNamespace(numerator=1, denominator=0)
    with pytest.raises(sylvester.RingError, match="denominator"):
        prime_ring.gens[0].mul(coefficient)
    with pytest.raises(sylvester.RingError, match="denominator"):
        prime_ring.polynomial([(coefficient, [1, 0, 0])])


@pytest.mark.parametrize("method", ["add", "sub", "mul"])
def test_explicit_arithmetic_rejects_unsupported_operands(prime_ring, method):
    with pytest.raises(TypeError):
        getattr(prime_ring.gens[0], method)(object())


def test_operator_arithmetic_keeps_python_reflected_dispatch(prime_ring):
    class RightOperand:
        def __radd__(self, left):
            return left

    assert prime_ring.gens[0] + RightOperand() == prime_ring.gens[0]


def test_explicit_arithmetic_budget_reports_timeout(prime_ring):
    with pytest.raises(sylvester.Timeout):
        prime_ring.parse("x^2 + y", timeout=0.0)
    with pytest.raises(sylvester.Timeout):
        prime_ring.parse("x^2 + y").mul(prime_ring.parse("x + y"), timeout=0.0)


def test_division_returns_one_quotient_per_basis_element(prime_ring):
    x, y, z = prime_ring.gens
    basis = prime_ring.ideal([x**2, y**2, z**2]).groebner_basis()
    value = x**3 + x * y + z + 1
    quotients, remainder = basis.divide(value)
    assert len(quotients) == len(basis)
    rebuilt = remainder
    for quotient, divisor in zip(quotients, basis):
        rebuilt = rebuilt + quotient * divisor
    assert rebuilt == value
    assert basis.divmod(value) == (quotients, remainder)


def test_nilpotent_finite_quotient_exposes_coordinates_and_spectra():
    ring = sylvester.PolynomialRing.prime_field(5, ["x", "y"])
    x, y = ring.gens
    basis = ring.ideal([x**2, y**2]).groebner_basis()
    quotient = basis.finite_quotient()

    assert basis.is_zero_dimensional()
    assert quotient.dimension == 4
    assert quotient.dimension == len(quotient.standard_monomials)
    assert quotient.basis == quotient.standard_monomials

    residue = quotient.reduce(x**3 + x * y + 1)
    assert residue == x * y + 1
    coordinates = quotient.coordinates(residue)
    assert len(coordinates) == quotient.dimension
    assert all(isinstance(value, int) for value in coordinates)
    assert quotient.multiply(x, y) == x * y
    assert quotient.pow(x, 2).is_zero()
    assert quotient.add(x, y) == x + y

    matrix = quotient.multiplication_matrix(x)
    assert matrix.dimension == 4
    assert len(matrix.entries) == matrix.dimension
    assert all(len(row) == matrix.dimension for row in matrix.entries)
    assert all(value == 0 or isinstance(value, int) for row in matrix.entries for value in row)
    assert matrix.flat_entries == [value for row in matrix.entries for value in row]
    assert matrix.entry(-1, 0) is None
    assert matrix.entry(10**100, 0) is None
    assert matrix.entry(matrix.dimension, 0) is None
    assert str(quotient.characteristic_polynomial(x)) == "t^4"
    minimal = quotient.minimal_polynomial(x)
    assert str(minimal) == "t^2"
    assert minimal.coefficient(-1) is None
    assert minimal.coefficient(10**100) is None


def test_nonfinite_quotient_is_rejected(prime_ring):
    x, y, z = prime_ring.gens
    basis = prime_ring.ideal([x * y, z]).groebner_basis()
    with pytest.raises(ValueError):
        basis.finite_quotient()


def test_large_term_exponent_is_a_value_error(prime_ring):
    with pytest.raises(ValueError):
        prime_ring.polynomial([(1, [2**63, 0, 0])])


def test_rational_equality_check_retains_origins_and_envelope(rational_ring):
    ideal = rational_ring.ideal([rational_ring.parse("x"), rational_ring.parse("y")])
    basis = ideal.groebner_basis()
    checked = ideal.check_basis_equality(basis)

    assert checked.input.generators == ideal.generators
    assert [str(value) for value in checked.basis] == [str(value) for value in basis]
    assert len(checked.origins) == len(basis)
    assert all(len(row) == len(ideal.generators) for row in checked.origins)
    assert checked.metrics["raw_basis_elements"] >= len(basis)

    record = sylvester.ResultEnvelope.from_checked_rational(checked)
    assert record.claimed_provenance == "equals_input"
    loaded = sylvester.ResultEnvelope.from_json(record.to_json())
    assert loaded.claimed_provenance == "equals_input"
    assert loaded.domain == {"kind": "rationals"}
    recovered = loaded.check_rational()
    assert recovered.input.generators == ideal.generators
    assert [str(value) for value in recovered.basis] == [str(value) for value in basis]


def test_prime_equality_check_retains_origins(prime_ring):
    x, y = prime_ring.gens[:2]
    ideal = prime_ring.ideal([x, y])
    basis = ideal.groebner_basis()
    checked = ideal.check_basis_equality(basis)

    assert type(checked).__name__ == "EqualityCheck"
    assert checked.input.generators == ideal.generators
    assert [str(value) for value in checked.basis] == [str(value) for value in basis]
    assert len(checked.origins) == len(basis)
    assert all(len(row) == len(ideal.generators) for row in checked.origins)
    assert checked.metrics["raw_basis_elements"] >= len(basis)

    with pytest.raises(ValueError, match="rational"):
        sylvester.ResultEnvelope.from_checked_rational(checked)


@pytest.mark.parametrize("rational", [False, True])
def test_matched_records_keep_the_variable_names(rational):
    names = ["alpha", "beta"]
    if rational:
        ring = sylvester.PolynomialRing.rationals(names)
    else:
        ring = sylvester.PolynomialRing.prime_field(7, names)
    a, b = ring.gens
    ideal = ring.ideal([a + b])
    certified = ideal.groebner_basis_certified()
    result = sylvester.ResultEnvelope
    save = result.from_certified_rational if rational else result.from_certified
    record = result.from_json(save(ideal, certified).to_json())
    verified = record.verify_rational() if rational else record.verify_prime()
    assert verified.input == [a + b]
    assert verified.basis[0] - a == b

    verify = sylvester.verify_rational if rational else sylvester.verify
    assert str(verify(certified.certificate).basis[0]) == "x1 + x2"


def test_prime_envelope_revalidates_its_certificate_and_verifier_caps(prime_ring, cyclic):
    ideal = prime_ring.ideal(cyclic(prime_ring, 3))
    accepted = ideal.groebner_basis_certified()
    record = sylvester.ResultEnvelope.from_prime(
        ideal, accepted.basis, accepted.certificate
    )
    assert record.claimed_provenance == "unverified"

    certified_record = sylvester.ResultEnvelope.from_certified(ideal, accepted)

    verified = certified_record.verify_prime(
        max_bytes=1 << 20, max_work_units=1 << 20
    )
    assert verified.modulus == prime_ring.modulus
    assert certified_record.claimed_provenance == "certified"

    damaged = sylvester.ResultEnvelope.from_prime(
        ideal, accepted.basis, accepted.certificate[:-1]
    )
    with pytest.raises(sylvester.CertificateInvalid):
        damaged.verify_prime()

    with pytest.raises(sylvester.LimitExceeded) as error:
        sylvester.verify(accepted.certificate, max_bytes=1)
    assert error.value.limit == 1


def test_result_envelope_checks_json_budget_before_decoding(prime_ring):
    with pytest.raises(sylvester.MemoryLimitExceeded):
        sylvester.ResultEnvelope.from_json(b"{}" * 128, memory_limit=128)


@pytest.mark.parametrize("data", ["", {1: 99, 2: 88}, {1, 2}])
def test_byte_inputs_reject_text_and_unordered_collections(prime_ring, data):
    ideal = prime_ring.ideal([prime_ring.gens[0]])
    with pytest.raises(TypeError):
        sylvester.ResultEnvelope.from_prime(ideal, ideal.groebner_basis(), data)
    with pytest.raises(TypeError):
        sylvester.verify(data)


def test_mutable_byte_inputs_are_snapshotted_under_the_cap(prime_ring):
    class MoreThanAdvertised(list):
        def __len__(self):
            return 1

        def __iter__(self):
            yield 1
            yield 2
            raise AssertionError("read past the cap")

    with pytest.raises(sylvester.LimitExceeded):
        sylvester.verify(MoreThanAdvertised(), max_bytes=1)

    certificate = prime_ring.ideal([prime_ring.gens[0]]).groebner_basis_certified().certificate
    assert sylvester.verify(bytearray(certificate)).nvars == len(prime_ring.gens)


class BytesWithSequenceHooks(bytes):
    def __len__(self):
        raise AssertionError("called __len__")

    def __iter__(self):
        raise AssertionError("called __iter__")


def test_certificate_byte_caps_use_the_bytes_payload(prime_ring, rational_ring):
    for ring, verify in (
        (prime_ring, sylvester.verify),
        (rational_ring, sylvester.verify_rational),
    ):
        ideal = ring.ideal([ring.gens[0]])
        certificate = ideal.groebner_basis_certified().certificate
        data = BytesWithSequenceHooks(certificate)
        limit = len(certificate) - 1

        with pytest.raises(sylvester.LimitExceeded) as caught:
            verify(data, max_bytes=limit)

        assert caught.value.cap == "certificate bytes"
        assert caught.value.limit == limit
        assert verify(data, max_bytes=len(certificate)).nvars == len(ring.gens)


def test_result_envelope_uses_the_bytes_payload(prime_ring):
    ideal = prime_ring.ideal([prime_ring.gens[0]])
    certified = ideal.groebner_basis_certified()
    certificate = BytesWithSequenceHooks(certified.certificate)

    with pytest.raises(sylvester.MemoryLimitExceeded):
        sylvester.ResultEnvelope.from_prime(
            ideal, certified.basis, certificate, memory_limit=1
        )

    record = sylvester.ResultEnvelope.from_prime(ideal, certified.basis, certificate)
    assert record.certificate == certified.certificate
    data = BytesWithSequenceHooks(record.to_json())

    with pytest.raises(sylvester.MemoryLimitExceeded, match="before decoding"):
        sylvester.ResultEnvelope.from_json(data, memory_limit=1)

    loaded = sylvester.ResultEnvelope.from_json(data)
    assert loaded.to_json() == record.to_json()


def test_record_errors_distinguish_bad_requests_from_rejected_certificates(rational_ring):
    ideal = rational_ring.ideal([rational_ring.gens[0]])
    record = sylvester.ResultEnvelope.from_rational(ideal, ideal.groebner_basis())
    with pytest.raises(sylvester.RecordError, match="prime-field record"):
        record.check_prime()
    with pytest.raises(sylvester.RecordError, match="no certificate"):
        record.verify_rational()
    with pytest.raises(sylvester.RecordError):
        sylvester.ResultEnvelope.from_json(b"{}")


def test_quotient_keeps_rational_lift_provenance(rational_ring):
    ideal = rational_ring.ideal(
        [
            rational_ring.parse("x^2 - 1"),
            rational_ring.parse("y^2 - 1"),
            rational_ring.parse("z^2 - 1"),
        ]
    )
    basis = ideal.groebner_basis()
    quotient = basis.finite_quotient()
    assert quotient.source_basis.lift() == basis.lift()


def test_keyboard_interrupt_cancels_and_joins_the_worker():
    script = r'''
import _thread
import signal
import threading
import sylvester

# A background test runner can pass an ignored SIGINT to this process.
signal.signal(signal.SIGINT, signal.default_int_handler)
ring = sylvester.PolynomialRing.prime_field(32003, [f"x{i}" for i in range(1, 9)])
generators = []
for degree in range(1, 8):
    terms = []
    for start in range(8):
        exponents = [0] * 8
        for step in range(degree):
            exponents[(start + step) % 8] += 1
        terms.append((1, exponents))
    generators.append(ring.polynomial(terms))
exponents = [1] * 8
generators.append(ring.polynomial([(1, exponents), (-1, [0] * 8)]))
timer = threading.Timer(0.05, _thread.interrupt_main)
try:
    timer.start()
    ring.ideal(generators).groebner_basis(threads=1)
except KeyboardInterrupt:
    print("keyboard-interrupt")
else:
    raise SystemExit("the computation finished before the interrupt")
finally:
    timer.cancel()
    timer.join()
'''
    completed = subprocess.run(
        [sys.executable, "-c", script],
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    assert "keyboard-interrupt" in completed.stdout


def test_lean_export_of_a_saved_classification():
    ring = sylvester.PolynomialRing.prime_field(5, ["end"])
    ideal = ring.ideal([ring.gens[0] ** 2 + 1])
    record = sylvester.ResultEnvelope.from_prime(ideal, ideal.groebner_basis())
    assert "theorem span_eq" in record.lean_receipt()
    source = record.lean_receipt(namespace="Roots", claim="points")
    assert "namespace «Roots»" in source
    assert "(2)" in source and "(3)" in source
    with pytest.raises(sylvester.LimitExceeded) as caught:
        record.lean_receipt(claim="points", max_points=4)
    assert caught.value.limit == 4
    with pytest.raises(ValueError, match="points"):
        record.lean_receipt(max_points=4)
    with pytest.raises(ValueError):
        record.lean_receipt(claim="unknown")
    with pytest.raises(ValueError):
        record.lean_receipt(namespace="Roots\nend Roots")
    with pytest.raises(sylvester.Timeout):
        record.lean_receipt(timeout=0)


def test_lean_export_of_rational_cofactors(rational_ring):
    x, y, _ = rational_ring.gens
    ideal = rational_ring.ideal([x + y, y])
    record = sylvester.ResultEnvelope.from_rational(ideal, ideal.groebner_basis())
    receipt = sylvester.ResultEnvelope.from_json(record.to_json()).lean_receipt()
    assert "theorem solutions_iff" in receipt
    assert "theorem span_eq" in receipt


def test_checked_record_and_lean_reduction(prime_ring):
    x, y, _ = prime_ring.gens
    ideal = prime_ring.ideal([x + y, y])
    record = sylvester.ResultEnvelope.from_prime(ideal, ideal.groebner_basis())
    saved = sylvester.ResultEnvelope.from_json(record.to_json())
    checked = saved.check_prime()
    assert checked.input.generators == ideal.generators
    assert checked.origins == ideal.check_basis_equality(checked.basis).origins
    assert checked.basis.normal_form(x**2 + 1) == prime_ring.one
    receipt = saved.lean_receipt(reduce="x^2+1")
    assert "theorem reduce_mem" in receipt
    assert "theorem reduce_eq" in receipt
    assert "(x1 ^ 2 + 1 : R) = (1 : R)" in receipt
    with pytest.raises(ValueError, match="requires the 'ideal' claim"):
        saved.lean_receipt(claim="points", reduce="x")
    with pytest.raises(sylvester.ParseError, match="missing"):
        saved.lean_receipt(reduce="missing")
    with pytest.raises(sylvester.Timeout):
        saved.check_prime(timeout=0)


def test_lean_receipt_reduces_multiple_expressions_in_order():
    ring = sylvester.PolynomialRing.prime_field(5, ["x", "y"])
    x, y = ring.gens
    ideal = ring.ideal([x + y, y])
    record = sylvester.ResultEnvelope.from_prime(ideal, ideal.groebner_basis())
    queries = ["x^2+1", "y^3+2"]
    source = record.lean_receipt(reduce=queries)
    first, second = source.split("\ntheorem reduce_eq_1 ", 1)[1].split(
        "\ntheorem reduce_eq_2 ", 1
    )
    assert "(x1 ^ 2 + 1 : R) = (1 : R)" in first
    assert "(x2 ^ 3 + 2 : R) = (2 : R)" in second
    assert record.lean_receipt(reduce=tuple(queries)) == source
    assert record.lean_receipt(reduce=[]) == record.lean_receipt()
    assert record.lean_receipt(claim="points", reduce=[]) == record.lean_receipt(
        claim="points"
    )

    single = record.lean_receipt(reduce=queries[0])
    assert "\ntheorem reduce_mem " in single
    assert "\ntheorem reduce_eq " in single
    assert record.lean_receipt(reduce=queries[:1]) == single

    with pytest.raises(sylvester.ParseError, match="missing"):
        record.lean_receipt(reduce=[queries[0], "missing"])
    with pytest.raises(ValueError, match="requires the 'ideal' claim"):
        record.lean_receipt(claim="points", reduce=queries)
