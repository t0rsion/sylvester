"""Certification over Q: `sylv-gb-cert-v3` and the isolated verifier."""

import pytest

import sylvester


@pytest.fixture
def cubic_ring():
    return sylvester.PolynomialRing.rationals(["a", "b", "c", "d"])


@pytest.fixture
def cubic(cubic_ring):
    """The ideal of the twisted cubic, which is homogeneous."""
    return cubic_ring.ideal(
        [
            cubic_ring.parse("a*c - b^2"),
            cubic_ring.parse("a*d - b*c"),
            cubic_ring.parse("b*d - c^2"),
        ]
    )


@pytest.fixture
def plane_ring():
    return sylvester.PolynomialRing.rationals(["x", "y"])


@pytest.fixture
def plane(plane_ring):
    """An ideal with inhomogeneous generators, so the certificate is affine."""
    return plane_ring.ideal(
        [plane_ring.parse("x^2 + y - 1"), plane_ring.parse("x*y - 2")]
    )


def supplied(ring, texts):
    return sylvester.GroebnerBasis.from_polynomials(
        ring, [ring.parse(text) for text in texts]
    )


def test_the_twisted_cubic_is_certified_and_verified_from_bytes(cubic):
    certified = cubic.groebner_basis_certified()
    assert isinstance(certified, sylvester.CertifiedRationalBasis)
    assert not certified.is_affine
    assert [str(f) for f in certified.basis] == [str(f) for f in cubic.groebner_basis()]
    verified = sylvester.verify_rational(certified.certificate)
    assert verified.nvars == 4
    assert not verified.is_affine
    assert len(verified.input) == 3
    assert len(verified.basis) == len(certified.basis)
    assert verified.basis[0].ring.variables == ["x1", "x2", "x3", "x4"]


def test_the_affine_system_is_certified_with_a_kind_one_certificate(plane):
    certified = plane.groebner_basis_certified()
    assert certified.is_affine
    verified = sylvester.verify_rational(certified.certificate)
    assert verified.is_affine
    assert verified.nvars == 2
    assert [str(f) for f in verified.input] == ["x1^2 + x2 - 1", "x1*x2 - 2"]
    assert len(verified.basis) == len(certified.basis)


def test_a_verified_basis_keeps_its_exact_fractions():
    ring = sylvester.PolynomialRing.rationals(["x", "y"])
    ideal = ring.ideal([ring.parse("2*x - 3*y"), ring.parse("y^2 - 5")])
    certified = ideal.groebner_basis_certified()
    verified = sylvester.verify_rational(certified.certificate)
    assert [str(f) for f in verified.basis] == ["x2^2 - 5", "x1 - 3/2*x2"]


def test_a_supplied_correct_basis_is_certified(cubic, cubic_ring):
    candidate = sylvester.GroebnerBasis.from_polynomials(
        cubic_ring, list(cubic.groebner_basis())
    )
    certified = cubic.certify_basis(candidate)
    assert not certified.is_affine
    assert [str(f) for f in certified.basis] == [str(f) for f in candidate]
    assert certified.basis.lift() is None


def test_a_supplied_correct_affine_basis_is_certified(plane, plane_ring):
    candidate = sylvester.GroebnerBasis.from_polynomials(
        plane_ring, list(plane.groebner_basis())
    )
    assert plane.certify_basis(candidate).is_affine


def test_a_basis_of_a_smaller_ideal_is_rejected(cubic, cubic_ring):
    ideal = cubic_ring.ideal(
        [cubic_ring.parse("a*c - b^2"), cubic_ring.parse("a*d - b*c")]
    )
    candidate = sylvester.GroebnerBasis.from_polynomials(
        cubic_ring, list(ideal.groebner_basis())
    )
    with pytest.raises(sylvester.CertificateInvalid) as caught:
        cubic.certify_basis(candidate)
    assert isinstance(caught.value, ValueError)


def test_a_wrong_affine_basis_is_rejected(plane, plane_ring):
    for texts in (["x", "y"], ["x^2 + y - 1"]):
        with pytest.raises(sylvester.CertificateInvalid):
            plane.certify_basis(supplied(plane_ring, texts))


def test_the_inconclusive_candidate_is_not_a_rejection(cubic, cubic_ring):
    candidate = supplied(cubic_ring, ["a", "b", "c", "d"])
    with pytest.raises(sylvester.Inconclusive) as caught:
        cubic.certify_basis(candidate)
    error = caught.value
    assert not isinstance(error, sylvester.CertificateInvalid)
    assert not isinstance(error, sylvester.BudgetExhausted)
    assert not isinstance(error, ValueError)
    assert error.reason == "primes"
    assert len(error.primes) >= 1
    assert all(isinstance(prime, int) for prime in error.primes)


def test_each_outcome_has_its_own_class():
    classes = {
        sylvester.Inconclusive,
        sylvester.CertificateInvalid,
        sylvester.Timeout,
        sylvester.LimitExceeded,
    }
    for first in classes:
        for second in classes - {first}:
            assert not issubclass(first, second)


def test_truncated_bytes_are_rejected(plane):
    data = plane.groebner_basis_certified().certificate
    for length in (0, 10, len(data) // 2, len(data) - 1):
        with pytest.raises(sylvester.CertificateInvalid):
            sylvester.verify_rational(data[:length])


def test_a_flipped_byte_is_not_accepted(cubic):
    data = bytearray(cubic.groebner_basis_certified().certificate)
    data[len(data) // 2] ^= 0x01
    with pytest.raises(sylvester.CertificateInvalid):
        sylvester.verify_rational(bytes(data))


def test_the_prime_field_verifier_does_not_read_v3_bytes(cubic):
    data = cubic.groebner_basis_certified().certificate
    with pytest.raises(sylvester.CertificateInvalid):
        sylvester.verify(data)


def test_a_work_cap_is_exhaustion_and_not_a_rejection(cubic):
    data = cubic.groebner_basis_certified().certificate
    with pytest.raises(sylvester.LimitExceeded) as work:
        sylvester.verify_rational(data, max_work_units=1)
    assert work.value.limit == 1
    assert work.value.cap == "verifier work units"
    with pytest.raises(sylvester.LimitExceeded) as size:
        sylvester.verify_rational(data, max_bytes=1)
    assert size.value.cap == "certificate bytes"


def test_a_limit_without_a_cap_reads_none():
    assert sylvester.LimitExceeded.cap is None
    assert sylvester.LimitExceeded.limit is None


def test_a_passed_deadline_maps_to_the_timeout_exception(cubic):
    with pytest.raises(sylvester.Timeout):
        cubic.groebner_basis_certified(timeout=0.0)
    with pytest.raises(sylvester.Timeout):
        cubic.certify_basis(cubic.groebner_basis(), timeout=0.0)
    with pytest.raises(sylvester.BudgetExhausted):
        cubic.groebner_basis_certified(timeout=0.0)


def test_a_memory_limit_maps_to_the_memory_exception(cubic):
    with pytest.raises(sylvester.MemoryLimitExceeded):
        cubic.groebner_basis_certified(memory_limit=1)


def test_a_basis_of_another_ring_is_a_ring_error(cubic, plane_ring):
    foreign = supplied(plane_ring, ["x", "y"])
    with pytest.raises(sylvester.RingError):
        cubic.certify_basis(foreign)


def test_certify_basis_over_a_prime_field_is_refused(prime_ring):
    ideal = prime_ring.ideal([prime_ring.parse("x")])
    with pytest.raises(ValueError):
        ideal.certify_basis(ideal.groebner_basis())


def test_the_driver_keywords_are_refused_over_a_prime_field(prime_ring):
    ideal = prime_ring.ideal([prime_ring.parse("x")])
    with pytest.raises(ValueError):
        ideal.groebner_basis_certified(stop="unchanged")
    assert isinstance(
        ideal.groebner_basis_certified(), sylvester.CertifiedGroebnerBasis
    )


def test_the_thread_count_changes_no_byte_of_the_certificate(plane):
    one = plane.groebner_basis_certified(threads=1).certificate
    four = plane.groebner_basis_certified(threads=4).certificate
    assert one == four


@pytest.mark.parametrize("name", ["cubic", "plane"])
def test_a_record_round_trips_with_its_certificate(name, request):
    ideal = request.getfixturevalue(name)
    certified = ideal.groebner_basis_certified()
    record = sylvester.ResultEnvelope.from_certified_rational(ideal, certified)
    assert record.claimed_provenance == "certified"
    assert record.domain == {"kind": "rationals"}
    assert record.certificate == certified.certificate
    loaded = sylvester.ResultEnvelope.from_json(record.to_json())
    verified = loaded.verify_rational()
    assert verified.is_affine == certified.is_affine
    assert len(verified.basis) == len(certified.basis)


def test_verifier_caps_apply_to_a_loaded_record(plane):
    certified = plane.groebner_basis_certified()
    record = sylvester.ResultEnvelope.from_certified_rational(plane, certified)
    loaded = sylvester.ResultEnvelope.from_json(record.to_json())
    with pytest.raises(sylvester.LimitExceeded):
        loaded.verify_rational(max_work_units=1)


def test_a_record_without_a_certificate_has_nothing_to_verify(plane):
    record = sylvester.ResultEnvelope.from_rational(plane, plane.groebner_basis())
    with pytest.raises(sylvester.SylvesterError):
        record.verify_rational()


def test_the_record_constructors_keep_the_domains_apart(plane, prime_ring):
    certified = plane.groebner_basis_certified()
    prime_ideal = prime_ring.ideal([prime_ring.parse("x")])
    with pytest.raises(ValueError):
        sylvester.ResultEnvelope.from_certified_rational(prime_ideal, certified)
    with pytest.raises(ValueError):
        sylvester.ResultEnvelope.from_certified(
            plane, prime_ideal.groebner_basis_certified()
        )
