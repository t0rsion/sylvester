//! Behavior tests of certification over `Q`.
//!
//! Each accepted case reads the certificate back through the standalone
//! verifier, so the bytes stand on their own.

use std::path::Path;
use std::time::Duration;

use sylvester::verify::{VerifyError, verify_rational};
use sylvester::{
    Budget, CertifiedRationalBasis, ComputeOptions, GroebnerBasis, Ideal, Polynomial,
    PolynomialRing, RationalCertifyError, RationalOptions, Rationals,
};

type Q = Rationals;

fn ring(names: &[&str]) -> PolynomialRing<Q> {
    PolynomialRing::rationals(names).expect("the names are variable names")
}

fn polys(ring: &PolynomialRing<Q>, texts: &[&str]) -> Vec<Polynomial<Q>> {
    texts
        .iter()
        .map(|text| ring.parse_polynomial(text).expect("the syntax holds"))
        .collect()
}

fn ideal(ring: &PolynomialRing<Q>, texts: &[&str]) -> Ideal<Q> {
    ring.ideal(polys(ring, texts))
        .expect("the generators share the ring")
}

fn candidate(ring: &PolynomialRing<Q>, texts: &[&str]) -> GroebnerBasis<Q> {
    GroebnerBasis::<Q>::from_polynomials(ring, polys(ring, texts), Budget::new())
        .expect("the list is a reduced Groebner basis")
}

fn threads(count: usize) -> RationalOptions {
    RationalOptions::new().compute(ComputeOptions::new().threads(count))
}

fn twisted_cubic() -> (PolynomialRing<Q>, Ideal<Q>) {
    let ring = ring(&["a", "b", "c", "d"]);
    let ideal = ideal(&ring, &["a*c - b^2", "a*d - b*c", "b*d - c^2"]);
    (ring, ideal)
}

/// The certificate verifies on its own and carries the generators and the
/// basis the caller holds.
fn assert_standalone(ideal: &Ideal<Q>, certified: &CertifiedRationalBasis) {
    let verified = verify_rational(certified.certificate()).expect("the bytes verify alone");
    assert_eq!(verified.is_affine(), certified.is_affine());
    assert_eq!(verified.nvars(), ideal.ring().nvars());
    assert_eq!(verified.input().len(), ideal.generators().len());
    assert_eq!(verified.basis().len(), certified.basis().len());
}

#[test]
fn the_twisted_cubic_certifies_with_kind_zero() {
    let (_, ideal) = twisted_cubic();
    let basis = ideal
        .groebner_basis(RationalOptions::new())
        .expect("the driver finishes");
    let certified = ideal
        .certify_basis(&basis, RationalOptions::new())
        .expect("the basis is correct");
    assert!(!certified.is_affine());
    assert_eq!(certified.basis(), &basis);
    assert_standalone(&ideal, &certified);
    let (returned, bytes) = certified.into_parts();
    assert_eq!(returned, basis);
    assert!(verify_rational(&bytes).is_ok());
}

#[test]
fn an_affine_ideal_certifies_with_kind_one() {
    let ring = ring(&["x", "y"]);
    let ideal = ideal(&ring, &["x^2 + y - 1", "x*y - 2"]);
    let basis = ideal
        .groebner_basis(RationalOptions::new())
        .expect("the driver finishes");
    let certified = ideal
        .certify_basis(&basis, RationalOptions::new())
        .expect("the basis is correct");
    assert!(certified.is_affine());
    assert_eq!(certified.basis(), &basis);
    assert_standalone(&ideal, &certified);
}

#[test]
fn the_homogenizing_variable_avoids_the_names_of_the_ring() {
    let ring = ring(&["h", "h0"]);
    let ideal = ideal(&ring, &["h^2 + h0 - 1", "h*h0 - 2"]);
    let certified = ideal
        .groebner_basis_certified(RationalOptions::new())
        .expect("the ideal certifies");
    assert!(certified.is_affine());
    assert_standalone(&ideal, &certified);
}

#[test]
fn a_candidate_that_is_homogeneous_beside_affine_generators_uses_kind_one() {
    let ring = ring(&["x", "y"]);
    let ideal = ideal(&ring, &["x^2 - y^2", "x^2 + x"]);
    let certified = ideal
        .groebner_basis_certified(RationalOptions::new())
        .expect("the ideal certifies");
    assert!(certified.is_affine());
    assert_standalone(&ideal, &certified);
}

#[test]
fn zero_and_duplicate_generators_keep_their_places() {
    let ring = ring(&["a", "b", "c", "d"]);
    let ideal = ideal(
        &ring,
        &["0", "a*c - b^2", "a*c - b^2", "a*d - b*c", "0", "b*d - c^2"],
    );
    let certified = ideal
        .groebner_basis_certified(RationalOptions::new())
        .expect("the ideal certifies");
    assert!(!certified.is_affine());
    assert_standalone(&ideal, &certified);
    let verified = verify_rational(certified.certificate()).expect("the bytes verify alone");
    assert!(verified.input()[0].is_zero());
    assert!(verified.input()[4].is_zero());
    assert_eq!(verified.input()[1], verified.input()[2]);

    let affine = {
        let ring = ring_xy();
        let ideal = self::ideal(&ring, &["0", "x^2 + y - 1", "x*y - 2", "x*y - 2", "0"]);
        let certified = ideal
            .groebner_basis_certified(RationalOptions::new())
            .expect("the ideal certifies");
        assert!(certified.is_affine());
        assert_standalone(&ideal, &certified);
        verify_rational(certified.certificate()).expect("the bytes verify alone")
    };
    assert_eq!(affine.input().len(), 5);
    assert!(affine.input()[0].is_zero());
    assert!(affine.input()[4].is_zero());
}

fn ring_xy() -> PolynomialRing<Q> {
    ring(&["x", "y"])
}

#[test]
fn fractional_coefficients_certify() {
    let ring = ring_xy();
    let homogeneous = ideal(&ring, &["1/2*x^2 - 3/4*x*y", "2/3*y^2 - 1/5*x*y"]);
    let certified = homogeneous
        .groebner_basis_certified(RationalOptions::new())
        .expect("the ideal certifies");
    assert!(!certified.is_affine());
    assert_standalone(&homogeneous, &certified);

    let affine = ideal(&ring, &["1/2*x^2 + 1/3*y - 1", "7/6*x*y - 2/9"]);
    let certified = affine
        .groebner_basis_certified(RationalOptions::new())
        .expect("the ideal certifies");
    assert!(certified.is_affine());
    assert_standalone(&affine, &certified);
}

#[test]
fn the_unit_ideal_and_the_zero_ideal_certify() {
    let ring = ring_xy();
    let unit = ideal(&ring, &["x + 1", "x"]);
    let certified = unit
        .groebner_basis_certified(RationalOptions::new())
        .expect("the ideal certifies");
    assert_eq!(certified.basis().len(), 1);
    assert_standalone(&unit, &certified);

    let zero = ideal(&ring, &["0"]);
    let certified = zero
        .groebner_basis_certified(RationalOptions::new())
        .expect("the ideal certifies");
    assert_eq!(certified.basis().len(), 0);
    assert_standalone(&zero, &certified);
}

#[test]
fn a_wrong_homogeneous_basis_is_inconclusive() {
    let (ring, ideal) = twisted_cubic();
    let wrong = candidate(&ring, &["a", "b", "c", "d"]);
    let error = ideal
        .certify_basis(&wrong, RationalOptions::new())
        .expect_err("the candidate generates a larger ideal");
    assert!(
        matches!(error, RationalCertifyError::Inconclusive { ref primes } if !primes.is_empty()),
        "{error:?}"
    );
}

#[test]
fn a_homogeneous_basis_that_misses_a_generator_is_rejected() {
    let (ring, ideal) = twisted_cubic();
    let wrong = candidate(&ring, &["b^2 - a*c"]);
    let error = ideal
        .certify_basis(&wrong, RationalOptions::new())
        .expect_err("the second generator has a remainder");
    assert_eq!(
        error,
        RationalCertifyError::Rejected(VerifyError::MembershipRemainder { input: 1 })
    );
}

#[test]
fn a_wrong_affine_basis_is_rejected_with_the_matching_reason() {
    let ring = ring_xy();
    let ideal = ideal(&ring, &["x^2 + y - 1", "x*y - 2"]);
    let wrong = candidate(&ring, &["y - 2"]);
    let error = ideal
        .certify_basis(&wrong, RationalOptions::new())
        .expect_err("the element is outside the ideal");
    assert_eq!(
        error,
        RationalCertifyError::Rejected(VerifyError::BasisMembership { basis: 0 })
    );

    let smaller = candidate(&ring, &["x^2 + y - 1"]);
    let error = ideal
        .certify_basis(&smaller, RationalOptions::new())
        .expect_err("the basis leaves the initial ideal uncovered");
    // The element lies in the ideal, but its leading monomial does not
    // cover the leading monomial of the first auxiliary element.
    assert_eq!(
        error,
        RationalCertifyError::Rejected(VerifyError::Coverage { auxiliary: 0 })
    );
}

#[test]
fn a_basis_of_another_ring_is_a_ring_mismatch() {
    let (_, ideal) = twisted_cubic();
    let elsewhere = ring(&["p", "q", "r", "s"]);
    let basis = candidate(&elsewhere, &["p"]);
    assert_eq!(
        ideal
            .certify_basis(&basis, RationalOptions::new())
            .expect_err("the rings differ"),
        RationalCertifyError::RingMismatch
    );
}

#[test]
fn an_exhausted_deadline_is_a_timeout() {
    let (_, ideal) = twisted_cubic();
    let basis = ideal
        .groebner_basis(RationalOptions::new())
        .expect("the driver finishes");
    let options = || {
        RationalOptions::new()
            .compute(ComputeOptions::new().budget(Budget::new().timeout(Duration::ZERO)))
    };
    assert_eq!(
        ideal
            .certify_basis(&basis, options())
            .expect_err("the deadline is spent"),
        RationalCertifyError::Timeout
    );
    assert_eq!(
        ideal
            .groebner_basis_certified(options())
            .expect_err("the deadline is spent"),
        RationalCertifyError::Timeout
    );
}

#[test]
fn certificate_bytes_do_not_depend_on_the_run_or_the_thread_count() {
    let cases: [(&[&str], &[&str]); 2] = [
        (
            &["a", "b", "c", "d"],
            &["a*c - b^2", "a*d - b*c", "b*d - c^2"],
        ),
        (&["x", "y"], &["x^2 + y - 1", "x*y - 2"]),
    ];
    for (names, texts) in cases {
        let ring = ring(names);
        let ideal = ideal(&ring, texts);
        let first = ideal
            .groebner_basis_certified(threads(1))
            .expect("the ideal certifies");
        let second = ideal
            .groebner_basis_certified(threads(1))
            .expect("the ideal certifies");
        let wide = ideal
            .groebner_basis_certified(threads(4))
            .expect("the ideal certifies");
        assert_eq!(first.certificate(), second.certificate());
        assert_eq!(first.certificate(), wide.certificate());
    }
}

/// Reads a copy of a `benchmarks/gb-comparison/inputs` file from `tests/inputs`,
/// since the published crate excludes `/benchmarks`.
fn benchmark(name: &str) -> Ideal<Q> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/inputs")
        .join(format!("{name}.sylq"));
    let text = std::fs::read_to_string(path).expect("the input file is readable");
    let mut lines = text.lines();
    let nvars: usize = lines
        .next()
        .expect("the benchmark names its variable count")
        .parse()
        .expect("the variable count is an integer");
    let names: Vec<String> = (1..=nvars).map(|index| format!("x{index}")).collect();
    let ring = PolynomialRing::rationals(&names).expect("the generated names are valid");
    let generators: Vec<Polynomial<Q>> = lines
        .filter(|line| !line.trim().is_empty())
        .map(|line| {
            let terms = line.split(';').map(|term| {
                let mut fields = term.split(',');
                let coefficient = fields.next().expect("a term has a coefficient");
                let (numerator, denominator) = coefficient
                    .split_once('/')
                    .map_or((coefficient, "1"), |pair| pair);
                let numerator: i64 = numerator.parse().expect("the numerator is an integer");
                let denominator: i64 = denominator.parse().expect("the denominator is an integer");
                let exponents: Vec<u16> = fields
                    .map(|field| field.parse().expect("an exponent is an integer"))
                    .collect();
                (
                    sylvester::Coefficient::Fraction {
                        numerator: numerator.into(),
                        denominator: denominator.into(),
                    },
                    exponents,
                )
            });
            ring.polynomial(terms)
                .expect("the term widths match the ring")
        })
        .collect();
    ring.ideal(generators)
        .expect("the generators share the ring")
}

#[test]
fn the_rational_benchmark_inputs_certify() {
    for name in ["cyclic-4-q", "katsura-4-q", "noon-3-q"] {
        let ideal = benchmark(name);
        let certified = ideal
            .groebner_basis_certified(RationalOptions::new())
            .unwrap_or_else(|error| panic!("{name}: {error}"));
        assert_standalone(&ideal, &certified);
        let plain = ideal
            .groebner_basis(RationalOptions::new())
            .expect("the driver finishes");
        assert_eq!(certified.basis(), &plain, "{name}");
    }
}

#[test]
fn a_memory_limit_below_the_inputs_is_exhaustion() {
    let (_, ideal) = twisted_cubic();
    let basis = ideal
        .groebner_basis(RationalOptions::new())
        .expect("the driver finishes");
    let options = RationalOptions::new().compute(ComputeOptions::new().memory_limit(1));
    assert_eq!(
        ideal
            .certify_basis(&basis, options)
            .expect_err("the limit is below the generators"),
        RationalCertifyError::MemoryLimitExceeded
    );
}

#[test]
fn a_rejected_auxiliary_basis_does_not_blame_the_candidate() {
    // No public input makes the driver compute a wrong auxiliary basis, so
    // the value is built directly. `rational_certify` unit tests cover the
    // classification of each verifier finding.
    let error =
        RationalCertifyError::AuxiliaryRejected(VerifyError::AuxiliaryMembershipRemainder {
            input: 0,
        });
    let text = error.to_string();
    assert!(text.contains("auxiliary basis"), "{text}");
    assert!(
        text.contains("does not show that the candidate is wrong"),
        "{text}"
    );
    assert_ne!(
        error,
        RationalCertifyError::Rejected(VerifyError::AuxiliaryMembershipRemainder { input: 0 })
    );
}

#[test]
fn a_nonhomogeneous_candidate_for_homogeneous_generators_goes_through_kind_one() {
    let ring = ring_xy();
    let ideal = ideal(&ring, &["x^2 - y^2"]);
    let wrong = candidate(&ring, &["x - 1"]);
    let error = ideal
        .certify_basis(&wrong, RationalOptions::new())
        .expect_err("x - 1 is outside the ideal");
    assert!(
        matches!(
            error,
            RationalCertifyError::Rejected(
                VerifyError::BasisMembership { .. } | VerifyError::Coverage { .. }
            )
        ),
        "{error:?}"
    );
}

#[test]
fn a_nonhomogeneous_input_over_256_variables_has_no_room_for_the_homogenizing_variable() {
    let names: Vec<String> = (0..256).map(|index| format!("v{index}")).collect();
    let ring = PolynomialRing::<Q>::rationals(names.iter().map(String::as_str))
        .expect("256 variables are allowed");
    let ideal = ideal(&ring, &["v0 + 1"]);
    let basis = candidate(&ring, &["v0 + 1"]);
    assert_eq!(
        ideal
            .certify_basis(&basis, RationalOptions::new())
            .expect_err("the ring has no room"),
        RationalCertifyError::TooManyVariables
    );
}

#[test]
fn the_unit_ideal_does_not_stand_in_for_a_proper_ideal() {
    let ring = ring(&["x", "y"]);
    let ideal = ideal(&ring, &["x^2"]);
    let unit = GroebnerBasis::<Q>::from_polynomials(&ring, vec![ring.one()], Budget::new())
        .expect("{1} is a reduced basis");
    let error = ideal
        .certify_basis(&unit, RationalOptions::new())
        .expect_err("the ideals differ");
    assert!(
        matches!(error, RationalCertifyError::Inconclusive { ref primes } if primes.len() == 3),
        "{error:?}"
    );
}

/// At the first prime the second generator reduces to `x`, so the image
/// ideal is `(x)` and `y` is not covered. The leading coefficients are 1,
/// so the prime sequence does not skip that prime.
#[test]
fn an_unlucky_prime_is_skipped_and_the_next_one_confirms() {
    let first: u64 = (1 << 31) - 1;
    let ring = ring(&["x", "y"]);
    let text = format!("x + {first}*y");
    let ideal = ideal(&ring, &["x", &text]);
    let basis = candidate(&ring, &["x", "y"]);
    let certified = ideal
        .certify_basis(&basis, RationalOptions::new())
        .expect("a later prime confirms");
    assert_standalone(&ideal, &certified);
}

/// Every limit either stops the call or passes, and once a limit passes,
/// every larger one passes.
#[test]
fn memory_limits_stop_certification_and_larger_limits_pass() {
    let (_, ideal) = twisted_cubic();
    let basis = ideal
        .groebner_basis(RationalOptions::new())
        .expect("the driver finishes");
    let mut limit = 1usize;
    let mut passed = false;
    let mut stopped = 0;
    while limit < 20_000_000 {
        let options = RationalOptions::new().compute(ComputeOptions::new().memory_limit(limit));
        match ideal.certify_basis(&basis, options) {
            Ok(_) => passed = true,
            Err(RationalCertifyError::MemoryLimitExceeded)
            | Err(RationalCertifyError::VerifierExhausted(_))
            | Err(RationalCertifyError::PrimeField(_)) => {
                assert!(!passed, "limit {limit} stops after a smaller one passed");
                stopped += 1;
            }
            Err(other) => panic!("limit {limit}: {other:?}"),
        }
        limit += limit / 4 + 1;
    }
    assert!(passed && stopped > 0);
}
