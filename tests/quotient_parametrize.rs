//! Independent checks for monogenic finite quotient presentations.

use sylvester::{
    Budget, Coefficient, ComputeOptions, FiniteQuotient, GroebnerBasis, Polynomial, PolynomialRing,
    RationalOptions, UnivariatePolynomial,
};

fn evaluate<D: sylvester::Domain>(
    quotient: &FiniteQuotient<D>,
    parameter: &Polynomial<D>,
    polynomial: &UnivariatePolynomial<D>,
    lift: impl Fn(&D::Coeff) -> Coefficient,
) -> Polynomial<D> {
    let ring = quotient.ring();
    let mut result = ring.zero();
    for coefficient in polynomial.coefficients().iter().rev() {
        result = quotient
            .multiply(&result, parameter, Budget::new())
            .unwrap();
        if let Some(value) = coefficient {
            let scalar = ring
                .polynomial([(lift(value), vec![0; ring.nvars()])])
                .unwrap();
            result = quotient.add(&result, &scalar, Budget::new()).unwrap();
        }
    }
    result
}

#[test]
fn prime_parametrization_evaluates_exactly() {
    let ring = PolynomialRing::prime_field(5, ["x", "y"]).expect("the ring builds");
    let basis = ring
        .ideal([
            ring.parse_polynomial("x^2 - 1")
                .expect("the first generator parses"),
            ring.parse_polynomial("y - x - 1")
                .expect("the second generator parses"),
        ])
        .expect("the generators belong to the ring")
        .groebner_basis(ComputeOptions::new())
        .expect("the basis computes");
    let quotient = basis
        .finite_quotient(Budget::new())
        .expect("the quotient is finite");
    let x = ring.parse_polynomial("x").expect("x parses");
    let presentation = quotient
        .parametrize(&x, Budget::new())
        .expect("the parametrization computes")
        .expect("x generates the quotient");

    assert_eq!(presentation.minimal_polynomial().to_string(), "t^2 + 4");
    assert_eq!(presentation.variable_polynomials().len(), 2);
    assert!(presentation.estimated_heap_bytes() > 0);
    assert_eq!(presentation.variable_polynomials()[0].to_string(), "t");
    assert_eq!(presentation.variable_polynomials()[1].to_string(), "t + 1");

    let zero = ring.zero();
    let min_value = evaluate(&quotient, &x, presentation.minimal_polynomial(), |v| {
        v.value().into()
    });
    assert_eq!(quotient.reduce(&min_value, Budget::new()).unwrap(), zero);
    for (index, variable_polynomial) in presentation.variable_polynomials().iter().enumerate() {
        let variable = ring.generator(index).expect("the variable exists");
        let value = evaluate(&quotient, &x, variable_polynomial, |v| v.value().into());
        assert_eq!(
            quotient.reduce(&value, Budget::new()).unwrap(),
            quotient.reduce(&variable, Budget::new()).unwrap()
        );
    }
}

#[test]
fn rational_parametrization_evaluates_exactly() {
    let ring = PolynomialRing::rationals(["x", "y"]).expect("the ring builds");
    let basis = ring
        .ideal([
            ring.parse_polynomial("x^2 - 2")
                .expect("the first generator parses"),
            ring.parse_polynomial("y - x - 1")
                .expect("the second generator parses"),
        ])
        .expect("the generators belong to the ring")
        .groebner_basis(RationalOptions::new())
        .expect("the basis computes");
    let quotient = basis
        .finite_quotient(Budget::new())
        .expect("the quotient is finite");
    let x = ring.parse_polynomial("x").expect("x parses");
    let presentation = quotient
        .parametrize(&x, Budget::new())
        .expect("the parametrization computes")
        .expect("x generates the quotient");

    assert_eq!(presentation.minimal_polynomial().to_string(), "t^2 - 2");
    assert!(presentation.estimated_heap_bytes() > 0);
    assert_eq!(presentation.variable_polynomials()[0].to_string(), "t");
    assert_eq!(presentation.variable_polynomials()[1].to_string(), "t + 1");

    let zero = ring.zero();
    let min_value = evaluate(&quotient, &x, presentation.minimal_polynomial(), |v| {
        v.clone().into()
    });
    assert_eq!(quotient.reduce(&min_value, Budget::new()).unwrap(), zero);
    for (index, variable_polynomial) in presentation.variable_polynomials().iter().enumerate() {
        let variable = ring.generator(index).expect("the variable exists");
        let value = evaluate(&quotient, &x, variable_polynomial, |v| v.clone().into());
        assert_eq!(
            quotient.reduce(&value, Budget::new()).unwrap(),
            quotient.reduce(&variable, Budget::new()).unwrap()
        );
    }
}

#[test]
fn non_generators_return_none_over_both_domains() {
    let prime_ring = PolynomialRing::prime_field(5, ["x", "y"]).expect("the prime ring builds");
    let prime_basis = prime_ring
        .ideal([
            prime_ring.parse_polynomial("x^2").expect("x^2 parses"),
            prime_ring.parse_polynomial("y^2").expect("y^2 parses"),
        ])
        .expect("the generators belong to the ring")
        .groebner_basis(ComputeOptions::new())
        .expect("the prime basis computes");
    let prime_quotient = prime_basis
        .finite_quotient(Budget::new())
        .expect("the prime quotient is finite");
    let prime_parameter = prime_ring
        .parse_polynomial("x + y")
        .expect("the prime parameter parses");
    assert_eq!(
        prime_quotient
            .parametrize(&prime_parameter, Budget::new())
            .expect("the prime span check computes"),
        None
    );

    let rational_ring = PolynomialRing::rationals(["x", "y"]).expect("the rational ring builds");
    let rational_basis = rational_ring
        .ideal([
            rational_ring.parse_polynomial("x^2").expect("x^2 parses"),
            rational_ring.parse_polynomial("y^2").expect("y^2 parses"),
        ])
        .expect("the generators belong to the ring")
        .groebner_basis(RationalOptions::new())
        .expect("the rational basis computes");
    let rational_quotient = rational_basis
        .finite_quotient(Budget::new())
        .expect("the rational quotient is finite");
    let rational_parameter = rational_ring
        .parse_polynomial("x")
        .expect("the rational parameter parses");
    assert_eq!(
        rational_quotient
            .parametrize(&rational_parameter, Budget::new())
            .expect("the rational span check computes"),
        None
    );
}

#[test]
fn unit_and_constant_quotients_have_mathematical_presentations() {
    let ring = PolynomialRing::prime_field(5, ["x"]).expect("the ring builds");
    let unit_basis = ring
        .ideal([ring.one()])
        .expect("one belongs to the ring")
        .groebner_basis(ComputeOptions::new())
        .expect("the basis computes");
    let unit = unit_basis
        .finite_quotient(Budget::new())
        .expect("the unit quotient is finite");
    let presentation = unit
        .parametrize(&ring.parse_polynomial("x").unwrap(), Budget::new())
        .unwrap()
        .unwrap();
    assert_eq!(presentation.minimal_polynomial().to_string(), "1");
    assert_eq!(presentation.variable_polynomials()[0].to_string(), "0");

    let constants = PolynomialRing::prime_field(5, std::iter::empty::<&str>())
        .expect("the constant ring builds");
    let basis = GroebnerBasis::<sylvester::PrimeField>::from_polynomials(
        &constants,
        Vec::new(),
        Budget::new(),
    )
    .expect("the empty basis computes");
    let quotient = basis
        .finite_quotient(Budget::new())
        .expect("the constant quotient is finite");
    let presentation = quotient
        .parametrize(&constants.one(), Budget::new())
        .unwrap()
        .unwrap();
    assert_eq!(presentation.minimal_polynomial().to_string(), "t + 4");
    assert!(presentation.variable_polynomials().is_empty());
}

#[test]
fn parameter_ring_mismatch_is_reported() {
    let ring = PolynomialRing::prime_field(5, ["x"]).expect("the ring builds");
    let basis = ring
        .ideal([ring.parse_polynomial("x^2").unwrap()])
        .unwrap()
        .groebner_basis(ComputeOptions::new())
        .unwrap();
    let quotient = basis.finite_quotient(Budget::new()).unwrap();
    let other = PolynomialRing::prime_field(5, ["y"]).unwrap();
    let parameter = other.parse_polynomial("y").unwrap();
    assert_eq!(
        quotient.parametrize(&parameter, Budget::new()),
        Err(sylvester::QuotientError::RingMismatch)
    );
}

#[test]
fn nilpotents_and_zero_coordinates_retain_canonical_coefficients() {
    let ring = PolynomialRing::prime_field(5, ["x", "y", "z"]).unwrap();
    let [x, y, z] = ["x", "y", "z"].map(|p| ring.parse_polynomial(p).unwrap());
    let ideal = ring
        .ideal([
            ring.parse_polynomial("y^2-x").unwrap(),
            ring.parse_polynomial("x^2").unwrap(),
            z.clone(),
        ])
        .unwrap();
    let basis = ideal.groebner_basis(ComputeOptions::new()).unwrap();
    let quotient = basis.finite_quotient(Budget::new()).unwrap();
    let value = quotient.parametrize(&y, Budget::new()).unwrap().unwrap();
    assert_eq!(value.minimal_polynomial().to_string(), "t^4");
    let variables = value.variable_polynomials();
    assert_eq!(variables[0].coefficients().len(), 3);
    assert_eq!(variables[1].coefficients().len(), 2);
    assert_eq!(variables[2].coefficients(), &[None]);
    let parameter = ring.parse_polynomial("y+x").unwrap();
    let value = quotient
        .parametrize(&parameter, Budget::new())
        .unwrap()
        .unwrap();
    for (expr, var) in value.variable_polynomials().iter().zip([x, y, z]) {
        assert_eq!(
            evaluate(&quotient, &parameter, expr, |v| v.value().into()),
            quotient.reduce(&var, Budget::new()).unwrap()
        );
    }
}

#[test]
fn parametrization_stops_on_a_spent_budget() {
    let ring = PolynomialRing::prime_field(7, ["x"]).unwrap();
    let parameter = ring.generator(0).unwrap();
    let ideal = ring.ideal([ring.parse_polynomial("x^3").unwrap()]).unwrap();
    let basis = ideal.groebner_basis(ComputeOptions::new()).unwrap();
    let quotient = basis.finite_quotient(Budget::new()).unwrap();
    assert!(matches!(
        quotient.parametrize(&parameter, Budget::new().memory_limit(1)),
        Err(sylvester::QuotientError::MemoryLimitExceeded)
    ));
    assert!(matches!(
        quotient.parametrize(&parameter, Budget::new().timeout(std::time::Duration::ZERO)),
        Err(sylvester::QuotientError::Timeout)
    ));
}

#[test]
fn operator_reduces_the_parameter_before_shifting() {
    let ring = PolynomialRing::prime_field(5, ["x"]).unwrap();
    let quotient = ring
        .ideal([ring.parse_polynomial("x^2").unwrap()])
        .unwrap()
        .groebner_basis(ComputeOptions::new())
        .unwrap()
        .finite_quotient(Budget::new())
        .unwrap();
    let parameter = ring.parse_polynomial("x^65535 + x").unwrap();
    let shape = quotient
        .parametrize(&parameter, Budget::new())
        .unwrap()
        .unwrap();
    assert_eq!(shape.minimal_polynomial().to_string(), "t^2");
    assert_eq!(shape.variable_polynomials()[0].to_string(), "t");
    let zero = ring.parse_polynomial("x^65535").unwrap();
    let matrix = quotient
        .multiplication_matrix(&zero, Budget::new())
        .unwrap();
    assert!(matrix.entries().iter().all(Option::is_none));
}
