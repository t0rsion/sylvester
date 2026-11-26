//! Homogenization and dehomogenization for kind 1 of the v3 contract,
//! section 12.
//!
//! The homogenizing variable `h` is the last variable of the pool. The
//! input and basis polynomials of a kind 1 certificate have exponent 0 in
//! `h`, so a dehomogenized polynomial keeps its width and only zeroes the
//! last exponent.

use super::meter::Meter;
use super::poly::{MAX_EXP, QPoly, QTerm};
use crate::verify::{Location, Mono, VerifyError};

/// The exponent of the last variable of a monomial.
fn last_exponent(mono: &Mono) -> u32 {
    mono.exps().last().copied().unwrap_or(0)
}

/// Return an error if a term of these polynomials has a nonzero exponent
/// of `h`.
pub(super) fn check_free_of_h(
    m: &mut Meter,
    polys: &[QPoly],
    location: fn(usize) -> Location,
) -> Result<(), VerifyError> {
    for (index, f) in polys.iter().enumerate() {
        for t in &f.terms {
            m.charge(1)?;
            if last_exponent(&t.mono) != 0 {
                return Err(VerifyError::HomogenizingExponent {
                    at: location(index),
                });
            }
        }
    }
    Ok(())
}

/// Copy a polynomial, replacing the last exponent of each monomial.
fn rewritten(
    m: &mut Meter,
    f: &QPoly,
    exponent_of: impl Fn(&Mono) -> u32,
) -> Result<QPoly, VerifyError> {
    let mut price = 0usize;
    for t in &f.terms {
        m.charge(m.mono_cost().saturating_add(t.coeff.limb_len() as u64))?;
        price = price.saturating_add(m.term_price(&t.coeff));
    }
    m.hold_live(price)?;
    let mut terms = Vec::with_capacity(f.terms.len());
    for t in &f.terms {
        let mut exps = t.mono.exps().to_vec();
        if let Some(last) = exps.last_mut() {
            *last = exponent_of(&t.mono);
        }
        terms.push(QTerm {
            coeff: t.coeff.clone(),
            mono: Mono::new(exps),
        });
    }
    Ok(QPoly { terms })
}

/// The homogenization `F^h` of the input list, zeros and duplicates in
/// place.
///
/// Every term must have exponent 0 in `h`, and every total degree must fit
/// one exponent. Homogenizing keeps the descending order of the terms,
/// because `h` is the smallest variable.
pub(super) fn homogenize(m: &mut Meter, input: &[QPoly]) -> Result<Vec<QPoly>, VerifyError> {
    check_free_of_h(m, input, Location::Input)?;
    m.hold_live(input.len().saturating_mul(size_of::<QPoly>()))?;
    let mut out = Vec::with_capacity(input.len());
    for (index, f) in input.iter().enumerate() {
        let degree = f.terms.iter().map(|t| t.mono.degree()).max().unwrap_or(0);
        if degree > u64::from(MAX_EXP) {
            return Err(VerifyError::DegreeTooLarge { input: index });
        }
        out.push(rewritten(m, f, |mono| (degree - mono.degree()) as u32)?);
    }
    Ok(out)
}

/// The list `H|_{h=1}` in the order of `H`.
///
/// An element of `H` is homogeneous, so two of its terms with the same
/// monomial in the other variables have the same exponent of `h`. No
/// coefficient cancels, and the terms stay strictly descending.
pub(super) fn dehomogenize(m: &mut Meter, auxiliary: &[QPoly]) -> Result<Vec<QPoly>, VerifyError> {
    m.hold_live(auxiliary.len().saturating_mul(size_of::<QPoly>()))?;
    auxiliary.iter().map(|b| rewritten(m, b, |_| 0)).collect()
}

/// Coverage: the leading monomial of every dehomogenized element of `H` is
/// a multiple of a leading monomial of `G`.
pub(super) fn coverage(
    m: &mut Meter,
    basis: &[QPoly],
    dehomogenized: &[QPoly],
) -> Result<(), VerifyError> {
    for (index, b) in dehomogenized.iter().enumerate() {
        let Some(lead) = b.lm() else {
            continue;
        };
        let mut covered = false;
        for g in basis {
            m.charge(m.mono_cost())?;
            if g.lm().is_some_and(|lm| lm.divides(lead)) {
                covered = true;
                break;
            }
        }
        if !covered {
            return Err(VerifyError::Coverage { auxiliary: index });
        }
    }
    Ok(())
}
