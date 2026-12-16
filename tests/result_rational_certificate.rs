//! Rational records carry a `sylv-gb-cert-v3` certificate and match it.

use sylvester::verify::Limits;
use sylvester::{
    Budget, ClaimedProvenance, ComputeOptions, EnvelopeError, PolynomialRing, RationalOptions,
    ResultEnvelope,
};

fn certified_record(generators: &[&str], variables: &[&str]) -> (serde_json::Value, bool) {
    let ring = PolynomialRing::rationals(variables.iter().copied()).unwrap();
    let polys = generators
        .iter()
        .map(|text| ring.parse_polynomial(text).unwrap())
        .collect::<Vec<_>>();
    let input = ring.ideal(polys).unwrap();
    let certified = input
        .groebner_basis_certified(RationalOptions::new())
        .unwrap();
    let record =
        ResultEnvelope::from_certified_rational(&input, &certified, Budget::new()).unwrap();
    let json = record.to_json(Budget::new()).unwrap();
    (
        serde_json::from_slice(&json).unwrap(),
        certified.is_affine(),
    )
}

fn load(value: &serde_json::Value) -> Result<ResultEnvelope, EnvelopeError> {
    ResultEnvelope::from_json(&serde_json::to_vec(value).unwrap(), Budget::new())
}

#[test]
fn a_homogeneous_rational_record_verifies() {
    let (value, affine) = certified_record(&["x^2 - 1/2*y*z", "y^2 - x*z"], &["x", "y", "z"]);
    assert!(!affine);
    let record = load(&value).unwrap();
    assert_eq!(record.claimed_provenance(), ClaimedProvenance::Certified);
    let verified = record
        .verify_rational(&Limits::default(), Budget::new())
        .unwrap();
    assert!(!verified.is_affine());
    assert_eq!(verified.input().len(), 2);
}

#[test]
fn an_affine_rational_record_verifies() {
    let (value, affine) = certified_record(&["x^2 + y - 1", "x*y - 2"], &["x", "y"]);
    assert!(affine);
    let record = load(&value).unwrap();
    let verified = record
        .verify_rational(&Limits::default(), Budget::new())
        .unwrap();
    assert!(verified.is_affine());
}

#[test]
fn a_stored_basis_that_differs_from_the_certificate_is_refused() {
    let (mut value, _) = certified_record(&["x^2 + y - 1", "x*y - 2"], &["x", "y"]);
    value["basis"].as_array_mut().unwrap()[0] = "x^2 + y - 3".into();
    let record = load(&value).unwrap();
    assert_eq!(
        record
            .verify_rational(&Limits::default(), Budget::new())
            .unwrap_err(),
        EnvelopeError::CertificateMismatch
    );
}

#[test]
fn a_stored_input_that_differs_from_the_certificate_is_refused() {
    let (mut value, _) = certified_record(&["x^2 + y - 1", "x*y - 2"], &["x", "y"]);
    value["input"].as_array_mut().unwrap().pop();
    let record = load(&value).unwrap();
    assert_eq!(
        record
            .verify_rational(&Limits::default(), Budget::new())
            .unwrap_err(),
        EnvelopeError::CertificateMismatch
    );
}

#[test]
fn a_prime_certificate_on_a_rational_record_is_refused() {
    let ring = PolynomialRing::prime_field(7, ["x", "y"]).unwrap();
    let input = ring
        .ideal([ring.parse_polynomial("x^2 - y").unwrap()])
        .unwrap();
    let prime = input
        .groebner_basis_certified(ComputeOptions::new())
        .unwrap();
    let (mut value, _) = certified_record(&["x^2 - y"], &["x", "y"]);
    value["certificate"] = serde_json::json!(prime.certificate());
    assert!(matches!(load(&value), Err(EnvelopeError::Format(_))));
}

#[test]
fn a_v3_certificate_on_a_prime_record_is_refused() {
    let (mut value, _) = certified_record(&["x^2 - y"], &["x", "y"]);
    value["domain"] = serde_json::json!({"kind": "prime_field", "modulus": 7});
    let record = load(&value).unwrap();
    assert!(
        record
            .verify_prime(&Limits::default(), Budget::new())
            .is_err()
    );
    assert!(matches!(
        record.verify_rational(&Limits::default(), Budget::new()),
        Err(EnvelopeError::Format(_))
    ));
}

#[test]
fn a_truncated_certificate_does_not_verify() {
    let (mut value, _) = certified_record(&["x^2 - y"], &["x", "y"]);
    value["certificate"].as_array_mut().unwrap().truncate(40);
    let record = load(&value).unwrap();
    assert!(matches!(
        record.verify_rational(&Limits::default(), Budget::new()),
        Err(EnvelopeError::Verification(_))
    ));
}

#[test]
fn a_record_with_another_variable_count_is_refused() {
    let (mut value, _) = certified_record(&["x^2 - 1/2*y^2"], &["x", "y"]);
    value["variables"].as_array_mut().unwrap().push("w".into());
    let record = load(&value).unwrap();
    assert_eq!(
        record
            .verify_rational(&Limits::default(), Budget::new())
            .unwrap_err(),
        EnvelopeError::CertificateMismatch
    );
}
