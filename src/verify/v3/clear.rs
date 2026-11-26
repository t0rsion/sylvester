//! Clearing and images, section 4.3 of the v3 contract.
//!
//! `clear(f)` is the primitive integer polynomial that is a positive
//! multiple of `f`. The code computes the lcm `L` of the denominators, then
//! the gcd `c` of the integer coefficients of `L * f`, then divides every
//! coefficient of `L * f` by `c`. It never forms `L / c`.
//!
//! Only one coefficient is live at a time. Three passes over the terms
//! recompute `L * f` coefficient by coefficient, so no pass holds a list of
//! big integers.

use super::bigint::{Integer, Natural};
use super::meter::{Meter, natural_bytes};
use super::poly::{QPoly, QTerm};
use crate::verify::VerifyError;

fn nat_mul(m: &mut Meter, a: &Natural, b: &Natural) -> Result<Natural, VerifyError> {
    m.check_coefficient(natural_bytes(a).saturating_add(natural_bytes(b)))?;
    m.charge(a.mul_cost(b))?;
    Ok(a.mul(b))
}

fn nat_quotient(m: &mut Meter, a: &Natural, b: &Natural) -> Result<Natural, VerifyError> {
    m.charge(a.div_rem_cost(b))?;
    Ok(a.div_rem(b).map(|(q, _)| q).unwrap_or_default())
}

fn nat_gcd(m: &mut Meter, a: &Natural, b: &Natural) -> Result<Natural, VerifyError> {
    a.gcd_with(b, &mut |units| m.charge(units))
}

/// The lcm of the denominators of the coefficients.
fn denominator_lcm(m: &mut Meter, f: &QPoly) -> Result<Natural, VerifyError> {
    let mut l = Natural::one();
    for t in &f.terms {
        let d = t.coeff.denominator();
        if d.is_one() {
            m.charge(1)?;
            continue;
        }
        let g = nat_gcd(m, &l, d)?;
        let reduced = nat_quotient(m, &l, &g)?;
        l = nat_mul(m, &reduced, d)?;
    }
    Ok(l)
}

/// The magnitude of the integer coefficient of `L * f` for one term.
fn scaled(
    m: &mut Meter,
    l: &Natural,
    numerator: &Natural,
    d: &Natural,
) -> Result<Natural, VerifyError> {
    let factor = nat_quotient(m, l, d)?;
    nat_mul(m, numerator, &factor)
}

/// The scaled integer coefficient of `t` for the denominator lcm `l`.
fn scaled_coeff(m: &mut Meter, l: &Natural, t: &QTerm) -> Result<Natural, VerifyError> {
    scaled(m, l, t.coeff.numerator().magnitude(), t.coeff.denominator())
}

/// The gcd of the scaled coefficients of `f`. The scan stops once the gcd
/// is one.
fn common_content(m: &mut Meter, f: &QPoly, l: &Natural) -> Result<Natural, VerifyError> {
    let mut content = Natural::zero();
    for t in &f.terms {
        let z = scaled_coeff(m, l, t)?;
        content = nat_gcd(m, &content, &z)?;
        if content.is_one() {
            break;
        }
    }
    Ok(content)
}

/// The image of `clear(f)` modulo `p`, as pairs of a nonzero coefficient in
/// `[1, p)` and the index of the term of `f` it comes from.
///
/// A term whose reduced coefficient is zero is dropped. The zero polynomial
/// has the empty image.
pub(super) fn image(m: &mut Meter, f: &QPoly, p: u64) -> Result<Vec<(u64, usize)>, VerifyError> {
    if f.terms.is_empty() {
        return Ok(Vec::new());
    }
    let l = denominator_lcm(m, f)?;
    let content = common_content(m, f, &l)?;
    let mut out = Vec::with_capacity(f.terms.len());
    for (index, t) in f.terms.iter().enumerate() {
        let z = scaled_coeff(m, &l, t)?;
        let w = if content.is_one() {
            z
        } else {
            nat_quotient(m, &z, &content)?
        };
        m.charge(w.limb_len() as u64 + 1)?;
        let signed = Integer::from_sign_magnitude(t.coeff.numerator().is_negative(), w);
        let residue = signed.rem_euclid_u64(p).unwrap_or(0);
        if residue != 0 {
            out.push((residue, index));
        }
    }
    Ok(out)
}
