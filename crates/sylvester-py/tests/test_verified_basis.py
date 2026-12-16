"""An accepted certificate supplies a usable basis in the chosen ring."""

import pytest
import sylvester


@pytest.mark.parametrize("rational", [False, True])
def test_raw_and_matched_bases_support_quotient_queries(rational):
    if rational:
        ring = sylvester.PolynomialRing.rationals(["u", "v"])
        verify = sylvester.verify_rational
        save = sylvester.ResultEnvelope.from_certified_rational
    else:
        ring = sylvester.PolynomialRing.prime_field(7, ["u", "v"])
        verify = sylvester.verify
        save = sylvester.ResultEnvelope.from_certified
    u, v = ring.gens
    ideal = ring.ideal([v - 1, u**2 - v, v - 1])
    certified = ideal.groebner_basis_certified()
    raw = verify(certified.certificate)
    assert isinstance(raw.basis, sylvester.GroebnerBasis)
    assert raw.basis is raw.basis
    assert raw.basis.ring.variables == ["x1", "x2"]
    assert raw.basis.finite_quotient().dimension == 2
    assert raw.input[0] == raw.input[2]

    saved = save(ideal, certified).to_json()
    record = sylvester.ResultEnvelope.from_json(saved)
    checked = record.verify_rational() if rational else record.verify_prime()
    assert checked.basis.ring == ring
    assert checked.basis.normal_form(u**3) == u
    assert checked.basis.contains(v - 1)
    assert list(checked.basis) == list(certified.basis)
