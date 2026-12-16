//! Rational polynomial arithmetic and the normative division of the v3
//! contract, section 4.5.
//!
//! Every operation charges the meter and checks the prospective coefficient
//! size before it runs. Every exponent the code forms goes through checked
//! `u32` arithmetic, and an overflow of `u32` is a rejection.

use std::cmp::Ordering;
use std::collections::VecDeque;

use super::bigint::Rational;
use super::meter::{Meter, rational_bytes};
use crate::verify::{Cap, Mono, VerifyError};

/// The largest exponent of one variable in a pool monomial, and the largest
/// total degree of an input polynomial of kind 1.
pub(super) const MAX_EXP: u32 = 65535;

/// A term: a nonzero rational coefficient and a monomial.
#[derive(Clone, Debug)]
pub(super) struct QTerm {
    pub(super) coeff: Rational,
    pub(super) mono: Mono,
}

/// A decoded polynomial, terms strictly descending under grevlex.
#[derive(Clone, Debug, Default)]
pub(super) struct QPoly {
    pub(super) terms: Vec<QTerm>,
}

impl QPoly {
    /// The leading monomial of a nonzero polynomial.
    pub(super) fn lm(&self) -> Option<&Mono> {
        self.terms.first().map(|t| &t.mono)
    }
}

/// A polynomial under arithmetic, with the bytes charged for it.
pub(super) struct Cur {
    terms: VecDeque<QTerm>,
    bytes: usize,
}

/// Compare two monomials under grevlex.
pub(super) fn cmp_mono(a: &Mono, b: &Mono) -> Ordering {
    match a.degree().cmp(&b.degree()) {
        Ordering::Equal => {
            for (x, y) in a.exps().iter().zip(b.exps()).rev() {
                match x.cmp(y) {
                    Ordering::Equal => {}
                    other => return other.reverse(),
                }
            }
            Ordering::Equal
        }
        other => other,
    }
}

fn exponent_overflow() -> VerifyError {
    VerifyError::ExponentOverflow {
        max: u64::from(u32::MAX),
    }
}

/// The product of two monomials, with every exponent checked in `u32`.
pub(super) fn mono_mul(m: &mut Meter, a: &Mono, b: &Mono) -> Result<Mono, VerifyError> {
    m.charge(m.mono_cost())?;
    let mut exps = Vec::with_capacity(a.exps().len());
    for (&x, &y) in a.exps().iter().zip(b.exps()) {
        exps.push(x.checked_add(y).ok_or_else(exponent_overflow)?);
    }
    Ok(Mono::new(exps))
}

/// The least common multiple, the variable-wise maximum. It forms no
/// exponent above the largest of its operands.
pub(super) fn mono_lcm(m: &mut Meter, a: &Mono, b: &Mono) -> Result<Mono, VerifyError> {
    m.charge(m.mono_cost())?;
    Ok(Mono::new(
        a.exps()
            .iter()
            .zip(b.exps())
            .map(|(&x, &y)| x.max(y))
            .collect(),
    ))
}

/// The quotient of two monomials. The caller has checked that `b` divides
/// `a`, so no exponent goes below zero.
pub(super) fn mono_div(m: &mut Meter, a: &Mono, b: &Mono) -> Result<Mono, VerifyError> {
    m.charge(m.mono_cost())?;
    Ok(Mono::new(
        a.exps()
            .iter()
            .zip(b.exps())
            .map(|(&x, &y)| x.saturating_sub(y))
            .collect(),
    ))
}

/// The product of two rationals under the coefficient cap.
fn mul(m: &mut Meter, a: &Rational, b: &Rational) -> Result<Rational, VerifyError> {
    let (an, ad) = rational_bytes(a);
    let (bn, bd) = rational_bytes(b);
    m.check_coefficient(an.saturating_add(bn))?;
    m.check_coefficient(ad.saturating_add(bd))?;
    a.mul_with(b, &mut |units| m.charge(units))
}

/// The difference of two rationals under the coefficient cap.
///
/// The bound is the size of the unreduced numerator and denominator.
fn sub(m: &mut Meter, a: &Rational, b: &Rational) -> Result<Rational, VerifyError> {
    let (an, ad) = rational_bytes(a);
    let (bn, bd) = rational_bytes(b);
    m.check_coefficient(
        an.saturating_add(bd)
            .max(bn.saturating_add(ad))
            .saturating_add(1),
    )?;
    m.check_coefficient(ad.saturating_add(bd))?;
    a.sub_with(b, &mut |units| m.charge(units))
}

impl Cur {
    fn empty() -> Self {
        Cur {
            terms: VecDeque::new(),
            bytes: 0,
        }
    }

    /// Charge the price of a term with this coefficient, before the term
    /// is built.
    fn reserve_term(&mut self, m: &mut Meter, coeff: &Rational) -> Result<(), VerifyError> {
        let price = m.term_price(coeff);
        m.reserve(price)?;
        self.bytes = self.bytes.saturating_add(price);
        Ok(())
    }

    /// Append a term whose price `reserve_term` charged.
    fn push_reserved(&mut self, term: QTerm) {
        self.terms.push_back(term);
    }

    fn push(&mut self, m: &mut Meter, term: QTerm) -> Result<(), VerifyError> {
        self.reserve_term(m, &term.coeff)?;
        self.push_reserved(term);
        Ok(())
    }

    /// Release the bytes the polynomial holds.
    fn discard(self, m: &mut Meter) {
        m.release(self.bytes);
    }
}

fn copy_cost_of(coeff: &Rational) -> u64 {
    (coeff.numerator().limb_len() as u64).saturating_add(coeff.denominator().limb_len() as u64)
}

fn copy_cost(t: &QTerm) -> u64 {
    copy_cost_of(&t.coeff)
}

/// Copy a polynomial under the intermediate cap and multiply it by a
/// monomial.
pub(super) fn shifted(m: &mut Meter, g: &QPoly, shift: &Mono) -> Result<Cur, VerifyError> {
    let mut out = Cur::empty();
    for t in &g.terms {
        m.charge(copy_cost(t))?;
        let mono = mono_mul(m, shift, &t.mono)?;
        out.reserve_term(m, &t.coeff)?;
        out.push_reserved(QTerm {
            coeff: t.coeff.clone(),
            mono,
        });
    }
    Ok(out)
}

/// Copy a polynomial under the intermediate cap.
pub(super) fn copied(m: &mut Meter, f: &QPoly) -> Result<Cur, VerifyError> {
    let mut out = Cur::empty();
    for t in &f.terms {
        m.charge(copy_cost(t).saturating_add(m.mono_cost()))?;
        out.reserve_term(m, &t.coeff)?;
        out.push_reserved(t.clone());
    }
    Ok(out)
}

/// Compute `cur - scalar * shift * g` by a merge of two descending term
/// lists.
pub(super) fn sub_multiple(
    m: &mut Meter,
    cur: Cur,
    scalar: &Rational,
    shift: &Mono,
    g: &QPoly,
) -> Result<Cur, VerifyError> {
    let Cur { terms, bytes: held } = cur;
    let mut left = terms.into_iter().peekable();
    let mut out = Cur::empty();
    for gt in &g.terms {
        merge_term(m, &mut left, &mut out, gt, (scalar, shift))?;
    }
    for t in left {
        m.charge(1)?;
        out.push(m, t)?;
    }
    m.release(held);
    Ok(out)
}

/// Merge the term `scalar * shift * gt` into `out`, moving the terms of
/// `left` above it first.
fn merge_term(
    m: &mut Meter,
    left: &mut std::iter::Peekable<impl Iterator<Item = QTerm>>,
    out: &mut Cur,
    gt: &QTerm,
    (scalar, shift): (&Rational, &Mono),
) -> Result<(), VerifyError> {
    let gm = mono_mul(m, shift, &gt.mono)?;
    let product = mul(m, scalar, &gt.coeff)?;
    move_greater(m, left, out, &gm)?;
    m.charge(m.mono_cost())?;
    match left.next_if(|t| cmp_mono(&t.mono, &gm) == Ordering::Equal) {
        Some(t) => push_difference(m, out, t, &product),
        None => push_negated(m, out, product, gm),
    }
}

/// Move the terms of `left` whose monomial is above `gm` to `out`.
fn move_greater(
    m: &mut Meter,
    left: &mut std::iter::Peekable<impl Iterator<Item = QTerm>>,
    out: &mut Cur,
    gm: &Mono,
) -> Result<(), VerifyError> {
    while left.peek().is_some() {
        m.charge(m.mono_cost())?;
        match left.next_if(|t| cmp_mono(&t.mono, gm) == Ordering::Greater) {
            Some(t) => out.push(m, t)?,
            None => break,
        }
    }
    Ok(())
}

/// Push `t - product` onto `out`, dropping a zero difference.
fn push_difference(
    m: &mut Meter,
    out: &mut Cur,
    t: QTerm,
    product: &Rational,
) -> Result<(), VerifyError> {
    let coeff = sub(m, &t.coeff, product)?;
    if !coeff.is_zero() {
        out.push(
            m,
            QTerm {
                coeff,
                mono: t.mono,
            },
        )?;
    }
    Ok(())
}

/// Push the term `-product * gm` onto `out`.
fn push_negated(
    m: &mut Meter,
    out: &mut Cur,
    product: Rational,
    gm: Mono,
) -> Result<(), VerifyError> {
    m.charge(product.limb_len() as u64 + 1)?;
    out.reserve_term(m, &product)?;
    out.push_reserved(QTerm {
        coeff: product.neg(),
        mono: gm,
    });
    Ok(())
}

/// The caps one division runs under.
pub(super) struct DivisionCaps {
    pub(super) per_division: usize,
    pub(super) total: usize,
}

/// Check one division step against the per-division and total caps.
fn count_step(caps: &DivisionCaps, total: &mut usize, steps: usize) -> Result<(), VerifyError> {
    if steps > caps.per_division {
        return Err(VerifyError::CapExceeded {
            cap: Cap::DivisionSteps,
            limit: caps.per_division,
        });
    }
    *total = total.saturating_add(1);
    if *total > caps.total {
        return Err(VerifyError::CapExceeded {
            cap: Cap::TotalDivisionSteps,
            limit: caps.total,
        });
    }
    Ok(())
}

/// The first element of `basis` whose leading monomial divides `lead`.
fn find_reducer<'a>(
    m: &mut Meter,
    basis: &'a [QPoly],
    lead: &Mono,
) -> Result<Option<&'a QPoly>, VerifyError> {
    for g in basis {
        m.charge(m.mono_cost())?;
        if g.lm().is_some_and(|lm| lm.divides(lead)) {
            return Ok(Some(g));
        }
    }
    Ok(None)
}

/// Remove the leading term of `cur` and release its bytes.
fn drop_lead(m: &mut Meter, cur: &mut Cur) {
    if let Some(gone) = cur.terms.pop_front() {
        let price = m.term_price(&gone.coeff);
        m.release(price);
        cur.bytes = cur.bytes.saturating_sub(price);
    }
}

/// Divide `f` by the monic list `basis`, and report whether the remainder is
/// empty.
///
/// The loop is the one of section 4.5: the first basis element whose leading
/// monomial divides the leading monomial of the current polynomial reduces
/// it. A leading term with no such element moves to the remainder. The run
/// continues to the end, so a later exhaustion outranks the finding. Every
/// iteration of the loop counts as one division step, whether it applies a
/// reducer or moves a term to the remainder.
pub(super) fn divide(
    m: &mut Meter,
    caps: &DivisionCaps,
    total: &mut usize,
    f: Cur,
    basis: &[QPoly],
) -> Result<bool, VerifyError> {
    let mut cur = f;
    let mut steps = 0usize;
    let mut zero_remainder = true;
    loop {
        let Some(lead) = cur.terms.front() else {
            cur.discard(m);
            return Ok(zero_remainder);
        };
        steps += 1;
        count_step(caps, total, steps)?;
        let Some(g) = find_reducer(m, basis, &lead.mono)? else {
            m.charge(1)?;
            drop_lead(m, &mut cur);
            zero_remainder = false;
            continue;
        };
        m.charge(1)?;
        m.charge(copy_cost_of(&lead.coeff))?;
        let scalar = lead.coeff.clone();
        let lead_mono = lead.mono.clone();
        let Some(g_lm) = g.lm() else {
            return Ok(false);
        };
        let quotient = mono_div(m, &lead_mono, g_lm)?;
        cur = sub_multiple(m, cur, &scalar, &quotient, g)?;
    }
}
