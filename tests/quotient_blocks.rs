//! Spectra of multiplication maps with several cyclic blocks.

use sylvester::{Budget, Domain, GroebnerBasis, PolynomialRing, PrimeField, Rationals};

const FIRST_PRIME: u64 = (1 << 31) - 1;

fn assert_spectra<D: Domain>(
    basis: &GroebnerBasis<D>,
    element: &str,
    characteristic: &str,
    minimal: &str,
) {
    let quotient = basis.finite_quotient(Budget::new()).unwrap();
    let element = basis.ring().parse_polynomial(element).unwrap();
    assert_eq!(
        quotient
            .characteristic_polynomial(&element, Budget::new())
            .unwrap()
            .to_string(),
        characteristic
    );
    assert_eq!(
        quotient
            .minimal_polynomial(&element, Budget::new())
            .unwrap()
            .to_string(),
        minimal
    );
}

#[test]
fn a_power_of_x_has_three_weighted_cycles_in_characteristic_five() {
    let ring = PolynomialRing::prime_field(5, ["x"]).unwrap();
    let generator = ring.parse_polynomial("x^18 - 3").unwrap();
    let basis =
        GroebnerBasis::<PrimeField>::from_polynomials(&ring, vec![generator], Budget::new())
            .unwrap();

    // Exponents modulo 3 give three cycles of length 6. The product of the
    // weights on each cycle is 2^6 * 3, which equals 2 in F_5.
    assert_spectra(&basis, "2*x^3", "t^18 + 4*t^12 + 2*t^6 + 2", "t^6 + 3");
}

#[test]
fn rational_blocks_have_distinct_lengths_and_eigenvalues() {
    let ring = PolynomialRing::rationals(["x", "y"]).unwrap();
    let generators = ["x^3", "y^3 - y^2", "x*y"]
        .into_iter()
        .map(|text| ring.parse_polynomial(text).unwrap())
        .collect();
    let basis =
        GroebnerBasis::<Rationals>::from_polynomials(&ring, generators, Budget::new()).unwrap();

    // The vectors 1 - y^2, x, and x^2 form a block at -1/2. The other
    // eigenvectors are y - y^2 at -1/2 and y^2 at 0.
    assert_spectra(
        &basis,
        "2/3*x + 1/2*y^2 - 1/2",
        "t^5 + 2*t^4 + 3/2*t^3 + 1/2*t^2 + 1/16*t",
        "t^4 + 3/2*t^3 + 3/4*t^2 + 1/8*t",
    );
}

fn assert_four_rational_cycles(weight: &str) {
    let ring = PolynomialRing::rationals(["t"]).unwrap();
    let generator = ring.parse_polynomial("t^8 - 1").unwrap();
    let basis = GroebnerBasis::<Rationals>::from_polynomials(&ring, vec![generator], Budget::new())
        .unwrap();

    // The basis pairs t^i and t^(i+4), for 0 <= i < 4, each span a block
    // with eigenvalues 1 + weight and 1 - weight.
    let left = ring.parse_polynomial(&format!("t - 1 - {weight}")).unwrap();
    let right = ring.parse_polynomial(&format!("t - 1 + {weight}")).unwrap();
    let minimal = left.try_mul(&right, Budget::new()).unwrap();
    let characteristic = minimal.try_pow(4, Budget::new()).unwrap();
    assert_spectra(
        &basis,
        &format!("1 + {weight}*t^4"),
        &characteristic.to_string(),
        &minimal.to_string(),
    );
}

#[test]
fn rational_crt_discards_the_lower_degree_at_the_first_prime() {
    // The first modular image is the identity, with minimal polynomial t - 1.
    assert_four_rational_cycles(&FIRST_PRIME.to_string());
}

#[test]
fn rational_crt_skips_a_prime_dividing_the_denominator() {
    assert_four_rational_cycles(&format!("1/{FIRST_PRIME}"));
}

#[test]
fn rational_crt_restores_a_common_factor() {
    let ring = PolynomialRing::rationals(["t"]).unwrap();
    let generator = ring.parse_polynomial("t^8 - 1").unwrap();
    let basis = GroebnerBasis::<Rationals>::from_polynomials(&ring, vec![generator], Budget::new())
        .unwrap();

    // Each orbit of multiplication by t^2 has length four.
    let shift = ring
        .parse_polynomial(&format!("t - {FIRST_PRIME}/5"))
        .unwrap();
    let weight = ring.parse_polynomial(&format!("{FIRST_PRIME}/3")).unwrap();
    let fourth_power = weight.try_pow(4, Budget::new()).unwrap();
    let minimal = shift
        .try_pow(4, Budget::new())
        .unwrap()
        .try_sub(&fourth_power, Budget::new())
        .unwrap();
    let characteristic = minimal.try_pow(2, Budget::new()).unwrap();
    assert_spectra(
        &basis,
        &format!("{FIRST_PRIME}/5 - {FIRST_PRIME}/3*t^2"),
        &characteristic.to_string(),
        &minimal.to_string(),
    );
}

#[test]
fn rational_crt_rescales_coefficients_above_a_nilpotent_factor() {
    let ring = PolynomialRing::rationals(["x"]).unwrap();
    let generator = ring.parse_polynomial("x^8 - 3/5*x^4").unwrap();
    let basis = GroebnerBasis::<Rationals>::from_polynomials(&ring, vec![generator], Budget::new())
        .unwrap();

    // Each parity spans a cyclic block with relation t^2 * (t^2 - 4/15).
    assert_spectra(
        &basis,
        "2/3*x^2",
        "t^8 - 8/15*t^6 + 16/225*t^4",
        "t^4 - 4/15*t^2",
    );
}

#[test]
fn rational_crt_recovers_the_nilpotency_index_after_a_rank_drop() {
    let ring = PolynomialRing::rationals(["x"]).unwrap();
    let generator = ring.parse_polynomial("x^8").unwrap();
    let basis = GroebnerBasis::<Rationals>::from_polynomials(&ring, vec![generator], Budget::new())
        .unwrap();

    // Over Q the cube is nonzero. The scaled image at the first prime is
    // x^4, whose square is zero.
    let element = format!("{}/3*x^2 + 2/3*x^4", 2 * FIRST_PRIME);
    assert_spectra(&basis, &element, "t^8", "t^4");
}
