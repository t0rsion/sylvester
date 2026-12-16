"""Monogenic presentations of finite quotient algebras."""

import pytest
import sylvester


def test_prime_parametrization_exposes_polynomials_in_ring_order():
    ring = sylvester.PolynomialRing.prime_field(5, ["x", "y"])
    x, y = ring.gens
    quotient = ring.ideal([x**2 - 1, y - x - 1]).groebner_basis().finite_quotient()

    presentation = quotient.parametrize(x)

    assert isinstance(presentation, sylvester.Parametrization)
    assert str(presentation.minimal_polynomial) == "t^2 + 4"
    assert [str(value) for value in presentation.variable_polynomials] == [
        "t",
        "t + 1",
    ]
    assert repr(presentation) == "Parametrization(variables=2)"

    with pytest.raises(AttributeError):
        presentation.minimal_polynomial = presentation.minimal_polynomial


def test_rational_parametrization_uses_the_same_python_shape():
    ring = sylvester.PolynomialRing.rationals(["x", "y"])
    x, y = ring.gens
    quotient = ring.ideal([x**2 - 2, y - x - 1]).groebner_basis().finite_quotient()

    presentation = quotient.parametrize(x)

    assert str(presentation.minimal_polynomial) == "t^2 - 2"
    assert [str(value) for value in presentation.variable_polynomials] == [
        "t",
        "t + 1",
    ]


def test_nonspanning_parameter_returns_none():
    ring = sylvester.PolynomialRing.prime_field(5, ["x", "y"])
    x, y = ring.gens
    quotient = ring.ideal([x**2, y**2]).groebner_basis().finite_quotient()

    assert quotient.parametrize(x) is None


def test_parametrize_rejects_a_parameter_from_another_ring():
    ring = sylvester.PolynomialRing.prime_field(5, ["x"])
    other = sylvester.PolynomialRing.prime_field(5, ["y"])
    quotient = ring.ideal([ring.gens[0] ** 2]).groebner_basis().finite_quotient()

    with pytest.raises(sylvester.RingError):
        quotient.parametrize(other.gens[0])


@pytest.mark.parametrize(
    "limits, error",
    [
        ({"timeout": 0.0}, sylvester.Timeout),
        ({"memory_limit": 1}, sylvester.MemoryLimitExceeded),
    ],
)
def test_parametrize_reports_budget_exhaustion(limits, error):
    ring = sylvester.PolynomialRing.prime_field(5, ["x", "y"])
    x, y = ring.gens
    quotient = ring.ideal([x**2 - 1, y - x - 1]).groebner_basis().finite_quotient()

    with pytest.raises(error):
        quotient.parametrize(x, **limits)
