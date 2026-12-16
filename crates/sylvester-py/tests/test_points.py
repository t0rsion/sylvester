"""Point sets computed from saved prime-field records."""

import pytest
import sylvester


def test_result_points_are_ordered_by_record_variables():
    ring = sylvester.PolynomialRing.prime_field(5, ["x"])
    (x,) = ring.gens
    ideal = ring.ideal([x**2 - 1])
    record = sylvester.ResultEnvelope.from_prime(ideal, ideal.groebner_basis())

    assert record.points() == [[1], [4]]
    assert record.points(max_points=5) == [[1], [4]]


def test_result_points_reject_rational_records():
    ring = sylvester.PolynomialRing.rationals(["x"])
    (x,) = ring.gens
    ideal = ring.ideal([x])
    record = sylvester.ResultEnvelope.from_rational(ideal, ideal.groebner_basis())

    with pytest.raises(ValueError, match="prime"):
        record.points()


def test_result_points_report_grid_limit():
    ring = sylvester.PolynomialRing.prime_field(5, ["x", "y"])
    x, y = ring.gens
    ideal = ring.ideal([x])
    record = sylvester.ResultEnvelope.from_prime(ideal, ideal.groebner_basis())

    with pytest.raises(sylvester.LimitExceeded) as caught:
        record.points(max_points=4)
    assert caught.value.limit == 4


def test_result_points_reject_mismatched_input_and_basis():
    ring = sylvester.PolynomialRing.prime_field(5, ["x"])
    (x,) = ring.gens
    input_ideal = ring.ideal([x])
    wrong_basis = sylvester.GroebnerBasis.from_polynomials(ring, [x + 1])
    record = sylvester.ResultEnvelope.from_prime(input_ideal, wrong_basis)

    with pytest.raises(ValueError, match="different solutions"):
        record.points()


def test_result_points_honor_timeout():
    ring = sylvester.PolynomialRing.prime_field(5, ["x"])
    (x,) = ring.gens
    ideal = ring.ideal([x])
    record = sylvester.ResultEnvelope.from_prime(ideal, ideal.groebner_basis())

    with pytest.raises(sylvester.Timeout):
        record.points(timeout=0)
