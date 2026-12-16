//! Division identities with explicit quotients and remainders.

use sylvester::{
    Budget, ComputeOptions, Domain, GroebnerBasis, NormalFormError, Polynomial, PolynomialRing,
    RationalOptions, Rationals,
};

fn assert_division<D: Domain>(
    basis: &GroebnerBasis<D>,
    input: &Polynomial<D>,
    quotients: &[Polynomial<D>],
    remainder: &Polynomial<D>,
) {
    let result = basis.divide(input, Budget::new()).unwrap();
    assert_eq!(result.quotients(), quotients);
    assert_eq!(result.remainder(), remainder);
    let bounded = basis
        .divide(input, Budget::new().memory_limit(1 << 20))
        .unwrap();
    assert_eq!(bounded, result);

    let (quotients, mut rebuilt) = result.into_parts();
    for (quotient, divisor) in quotients.iter().zip(basis.iter()) {
        let product = quotient.try_mul(divisor, Budget::new()).unwrap();
        rebuilt = rebuilt.try_add(&product, Budget::new()).unwrap();
    }
    assert_eq!(&rebuilt, input);
}

#[test]
fn prime_division_accumulates_a_geometric_sum() {
    const N: u16 = 257;
    let ring = PolynomialRing::prime_field(7, ["x", "y", "z"]).unwrap();
    let parse = |text: &str| ring.parse_polynomial(text).unwrap();
    let basis = ring
        .ideal([parse("3*x - 3*y"), parse("5*z^2")])
        .unwrap()
        .groebner_basis(ComputeOptions::new())
        .unwrap();
    assert_eq!(&*basis, &[parse("z^2"), parse("x - y")]);

    let input = parse(&format!(
        "x^{N} - y^{N} + 5*x*y - 2*y^2 + 4*y*z^2 - z^2 + 2*y*z + 3"
    ));
    let geometric_sum = (0..N).map(|i| (1, [i, N - 1 - i, 0]));
    let quotient = ring
        .polynomial(geometric_sum.chain([(5, [0, 1, 0])]))
        .unwrap();
    assert_division(
        &basis,
        &input,
        &[parse("4*y - 1"), quotient],
        &parse("3*y^2 + 2*y*z + 3"),
    );
}

#[test]
fn rational_division_cancels_fractional_tails_in_twelve_variables() {
    let ring =
        PolynomialRing::rationals(["x", "a", "b", "c", "d", "e", "f", "g", "h", "i", "y", "z"])
            .unwrap();
    let parse = |text: &str| ring.parse_polynomial(text).unwrap();
    let basis = ring
        .ideal([parse("-6*y^2 + 3*y*z - 2*z"), parse("3/2*x - z")])
        .unwrap()
        .groebner_basis(RationalOptions::new())
        .unwrap();
    assert_eq!(
        &*basis,
        &[parse("y^2 - 1/2*y*z + 1/3*z"), parse("x - 2/3*z")]
    );

    let input = parse(
        "-2*y^3 + 4*y^2*z - 3/2*y*z^2 + z^2 + 1/2*y^2 \
         - 3*x*y + 3/2*x*z^2 - z^3 + 7/3*y*z - z + 2",
    );
    assert_division(
        &basis,
        &input,
        &[parse("-2*y + 3*z + 1/2"), parse("-3*y + 3/2*z^2")],
        &parse("5/4*y*z - 7/6*z + 2"),
    );
}

#[test]
fn division_reports_overflow_in_a_divisor_with_two_tail_terms() {
    let ring = PolynomialRing::rationals(["x", "y"]).unwrap();
    let divisor = ring.parse_polynomial("x^65535 + y^65535 + 1").unwrap();
    let basis =
        GroebnerBasis::<Rationals>::from_polynomials(&ring, vec![divisor], Budget::new()).unwrap();
    let input = ring.parse_polynomial("x^65535*y").unwrap();

    assert_eq!(
        basis.divide(&input, Budget::new()),
        Err(NormalFormError::ExponentLimit {
            limit: u32::from(u16::MAX),
        })
    );
}
