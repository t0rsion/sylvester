//! Compare a supplied input with the input of an accepted certificate.

use sylvester::{Domain, Polynomial, PolynomialRing, Rationals, verify};

use super::{
    Accepted, AnyRing, Deadline, Fault, Format, List, RingArgs, Source, VerifiedBasis, build_ring,
    load, parse_source_polynomial, resolve,
};

pub(super) fn compare(
    accepted: &Accepted,
    input: &str,
    format: Option<Format>,
    flags: &RingArgs,
    deadline: &Deadline,
) -> Result<Option<Vec<String>>, Fault> {
    let source = load(input, format, deadline.timed_budget()?, None, deadline, 0)?;
    let resolved = resolve(&[&source], flags)?;
    let ring = build_ring(&resolved)?;
    compare_variables(accepted, &source, resolved.names.len())?;
    match (ring, &accepted.basis) {
        (AnyRing::Prime(ring), VerifiedBasis::Prime(verified))
            if ring.modulus() == verified.modulus() =>
        {
            compare_polynomials(
                &ring,
                &source,
                deadline,
                verified.input(),
                verify::Poly::terms,
                |coefficient, exponents, term| {
                    coefficient.value() == term.coeff()
                        && same_exponents(exponents, term.mono().exps())
                },
            )
        }
        (AnyRing::Rational(ring), VerifiedBasis::Rational(verified)) => compare_polynomials(
            &ring,
            &source,
            deadline,
            verified.input(),
            verify::RationalPoly::terms,
            same_rational_term,
        ),
        _ => Err(Fault::rejected(format!(
            "{} names {}. The certificate uses {}",
            source.origin,
            resolved.domain,
            accepted.basis.domain()
        ))),
    }?;
    Ok(source.reading.names().map(|_| resolved.names))
}

fn compare_variables(
    accepted: &Accepted,
    source: &Source,
    input_count: usize,
) -> Result<(), Fault> {
    let expected_count = accepted.basis.nvars();
    if input_count != expected_count {
        return Err(Fault::rejected(format!(
            "{} names {input_count} variables. The certificate has {expected_count}",
            source.origin,
        )));
    }
    if let (Some(input_names), Some(record_names)) =
        (source.reading.names(), &accepted.record_names)
        && input_names != record_names
    {
        return Err(Fault::rejected(format!(
            "{} names {:?}. The result record names {:?} in variable order",
            source.origin, input_names, record_names
        )));
    }
    Ok(())
}

fn same_rational_term(
    coefficient: &<Rationals as Domain>::Coeff,
    exponents: &[u16],
    term: &verify::RationalTerm,
) -> bool {
    let expected = term.coeff();
    let numerator = coefficient.numer();
    let negative = numerator < &0.into();
    negative == expected.is_negative()
        && same_exponents(exponents, term.mono().exps())
        && numerator.magnitude().to_bytes_le() == expected.numerator_le_bytes()
        && coefficient.denom().magnitude().to_bytes_le() == expected.denominator_le_bytes()
}

fn same_exponents(actual: &[u16], expected: &[u32]) -> bool {
    actual
        .iter()
        .copied()
        .map(u32::from)
        .eq(expected.iter().copied())
}

fn compare_polynomials<D: Domain, P, T>(
    ring: &PolynomialRing<D>,
    source: &Source,
    deadline: &Deadline,
    expected: &[P],
    terms: impl Fn(&P) -> &[T],
    matches_term: impl Fn(&D::Coeff, &[u16], &T) -> bool,
) -> Result<(), Fault> {
    let input = source.reading.body.select(List::Input);
    let count = input.len();
    if count != expected.len() {
        return Err(Fault::rejected(format!(
            "{} holds {count} input polynomials. The certificate holds {}",
            source.origin,
            expected.len()
        )));
    }
    for (position, expected) in expected.iter().enumerate() {
        let expression = input
            .expression(&source.origin, position, ring.variables())
            .map_err(Fault::usage)?;
        let polynomial = parse_source_polynomial(
            ring,
            source,
            position,
            &expression,
            deadline.timed_budget()?,
        )?;
        if !compare_terms(&polynomial, terms(expected), deadline, &matches_term)? {
            return Err(Fault::rejected(format!(
                "{} polynomial {} differs from the certificate input at that position",
                source.origin,
                position + 1
            )));
        }
    }
    deadline.remaining()?;
    Ok(())
}

fn compare_terms<D: Domain, T>(
    polynomial: &Polynomial<D>,
    expected: &[T],
    deadline: &Deadline,
    matches_term: &impl Fn(&D::Coeff, &[u16], &T) -> bool,
) -> Result<bool, Fault> {
    deadline.remaining()?;
    let terms = polynomial.terms();
    if terms.len() != expected.len() {
        return Ok(false);
    }
    for ((coefficient, exponents), term) in terms.zip(expected) {
        deadline.remaining()?;
        if !matches_term(coefficient, exponents, term) {
            return Ok(false);
        }
    }
    Ok(true)
}
