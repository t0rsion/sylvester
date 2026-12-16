//! A verifier result can be queried without a second basis check.

use sylvester::{BasisError, Budget, ComputeOptions, PolynomialRing, RationalOptions, verify};

#[test]
fn verified_prime_input_keeps_positions_and_accepts_local_names() {
    let source = PolynomialRing::prime_field(7, ["x", "y"]).unwrap();
    let f = source.parse_polynomial("x^2-y").unwrap();
    let g = source.parse_polynomial("y-1").unwrap();
    let input = source.ideal([f.clone(), source.zero(), g, f]).unwrap();
    let cert = input
        .groebner_basis_certified(ComputeOptions::new())
        .unwrap();
    let accepted = verify::verify(cert.certificate()).unwrap();
    let ring = PolynomialRing::prime_field(7, ["a", "b"]).unwrap();
    let (ideal, basis) = ring.import_verified(&accepted, Budget::new()).unwrap();
    let generators = ideal.generators();
    assert_eq!(generators.len(), 4);
    assert_eq!(generators[0], generators[3]);
    assert!(generators[1].is_zero());
    assert_eq!(generators[2], ring.parse_polynomial("b-1").unwrap());
    let quotient = basis.finite_quotient(Budget::new()).unwrap();
    assert_eq!(quotient.vector_space_dimension(), 2);
    assert_eq!(
        quotient
            .reduce(&ring.parse_polynomial("a^4").unwrap(), Budget::new())
            .unwrap(),
        ring.one()
    );
}

#[test]
fn an_empty_basis_still_has_a_field_and_variable_count() {
    let ring = PolynomialRing::prime_field(7, ["x"]).unwrap();
    let cert = ring
        .ideal([])
        .unwrap()
        .groebner_basis_certified(ComputeOptions::new())
        .unwrap();
    let accepted = verify::verify(cert.certificate()).unwrap();
    for wrong in [
        PolynomialRing::prime_field(5, ["x"]).unwrap(),
        PolynomialRing::prime_field(7, ["x", "y"]).unwrap(),
    ] {
        assert_eq!(
            wrong.import_verified(&accepted, Budget::new()).unwrap_err(),
            BasisError::RingMismatch
        );
    }
    assert_eq!(
        ring.import_verified(&accepted, Budget::new().memory_limit(0))
            .unwrap_err(),
        BasisError::MemoryLimitExceeded
    );
}

#[test]
fn verified_rational_input_keeps_fractions_without_a_lift_claim() {
    let ring = PolynomialRing::rationals(["u", "v"]).unwrap();
    let input = ring
        .ideal([
            ring.parse_polynomial("u-3/2*v").unwrap(),
            ring.parse_polynomial("v^2-5").unwrap(),
        ])
        .unwrap();
    let cert = input
        .groebner_basis_certified(RationalOptions::new())
        .unwrap();
    let accepted = verify::verify_rational(cert.certificate()).unwrap();
    let (ideal, basis) = ring.import_verified(&accepted, Budget::new()).unwrap();
    assert_eq!(ideal.generators(), input.generators());
    assert_eq!(&basis[..], &cert.basis()[..]);
    assert!(basis.lift().is_none());
    assert_eq!(
        basis
            .normal_form(&ring.parse_polynomial("u^2").unwrap(), Budget::new())
            .unwrap(),
        ring.parse_polynomial("45/4").unwrap()
    );
    assert_eq!(
        ring.import_verified(&accepted, Budget::new().timeout(std::time::Duration::ZERO))
            .unwrap_err(),
        BasisError::Timeout
    );
    assert_eq!(
        ring.import_verified(&accepted, Budget::new().memory_limit(1))
            .unwrap_err(),
        BasisError::MemoryLimitExceeded
    );
}
