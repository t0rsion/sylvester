//! Arithmetic for the v2 verifier: prime field, sparse monomials, and
//! polynomials.
//!
//! Every operation charges its work before it runs and checks the cap on
//! one arithmetic result before it allocates.
//!
//! Section 7.1 of the contract fixes the operations: scale, monomial
//! multiply, add, and subtract.

use std::cmp::Ordering;

use crate::verify::error::VerifyError;
use crate::verify::limits::Meter;

/// The largest exponent the contract allows.
///
/// The bound holds for every monomial the verifier forms, not only for the
/// monomials it decodes.
pub(super) const MAX_EXP: u64 = 65535;

/// The number of terms between two deadline polls inside one operation.
const POLL_TERMS: usize = 1 << 20;

/// An exponent of one variable.
///
/// A decoded exponent is at most 65535. The type is wider, so the sum of
/// two exponents cannot wrap before the bound test.
pub(super) type Exp = u32;

/// One nonzero exponent ordered by variable index, then exponent.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(super) struct SupportEntry(u32);

impl SupportEntry {
    /// Pack a validated variable index and nonzero exponent.
    pub(super) fn new(variable: u32, exponent: Exp) -> Self {
        debug_assert!(variable <= u32::from(u16::MAX));
        debug_assert!((1..=MAX_EXP as Exp).contains(&exponent));
        Self((variable << 16) | exponent)
    }

    /// Read the variable index.
    pub(super) fn variable(self) -> u32 {
        self.0 >> 16
    }

    /// Read the exponent.
    fn exponent(self) -> Exp {
        self.0 & MAX_EXP as Exp
    }
}

/// A monomial as a sparse support.
///
/// The entries hold one (variable, exponent) pair per variable with a
/// nonzero exponent, sorted by variable index ascending.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(super) struct Mono {
    entries: Vec<SupportEntry>,
    degree: u64,
}

impl Mono {
    /// Build a monomial from its support.
    ///
    /// The caller keeps the two support rules: the variable indices
    /// increase, and each entry holds a nonzero exponent.
    pub(super) fn from_support(entries: Vec<SupportEntry>) -> Self {
        let degree = entries
            .iter()
            .map(|entry| u64::from(entry.exponent()))
            .sum();
        Mono { entries, degree }
    }

    /// The number of (variable, exponent) pairs.
    pub(super) fn support(&self) -> usize {
        self.entries.len()
    }

    /// Report whether every exponent is zero.
    pub(super) fn is_identity(&self) -> bool {
        self.entries.is_empty()
    }

    /// Compare two monomials under `grevlex-v1`.
    ///
    /// The larger degree is greater. At equal degree the variables are
    /// scanned from the last one back, and the smaller exponent at the
    /// first difference is greater. A larger variable index in one support
    /// means a positive exponent where the other support has zero.
    pub(super) fn cmp_grevlex(&self, other: &Mono) -> Ordering {
        self.degree
            .cmp(&other.degree)
            .then_with(|| other.entries.iter().rev().cmp(self.entries.iter().rev()))
    }

    /// Report whether this monomial divides `other`.
    pub(super) fn divides(&self, other: &Mono) -> bool {
        let mut j = 0;
        for &entry in &self.entries {
            let var = entry.variable();
            let exp = entry.exponent();
            while j < other.entries.len() && other.entries[j].variable() < var {
                j += 1;
            }
            match other.entries.get(j) {
                Some(other) if other.variable() == var && other.exponent() >= exp => j += 1,
                _ => return false,
            }
        }
        true
    }

    /// Report whether the two monomials share a variable.
    pub(super) fn shares_variable(&self, other: &Mono) -> bool {
        let (mut i, mut j) = (0, 0);
        while i < self.entries.len() && j < other.entries.len() {
            match self.entries[i].variable().cmp(&other.entries[j].variable()) {
                Ordering::Less => i += 1,
                Ordering::Greater => j += 1,
                Ordering::Equal => return true,
            }
        }
        false
    }

    /// The product of two monomials.
    ///
    /// The product is a rejection when an exponent passes 65535. Two
    /// decoded exponents sum to at most 131070, so the sum is computed in
    /// [`Exp`] and then tested.
    pub(super) fn mul(&self, other: &Mono) -> Result<Mono, VerifyError> {
        let mut entries = Vec::with_capacity(self.entries.len() + other.entries.len());
        let mut degree = 0;
        let (mut i, mut j) = (0, 0);
        while i < self.entries.len() || j < other.entries.len() {
            let left = self.entries.get(i).copied();
            let right = other.entries.get(j).copied();
            let entry = match (left, right) {
                (Some(a), Some(b)) if a.variable() == b.variable() => {
                    i += 1;
                    j += 1;
                    let sum = a.exponent() + b.exponent();
                    if u64::from(sum) > MAX_EXP {
                        return Err(VerifyError::ExponentOverflow { max: MAX_EXP });
                    }
                    SupportEntry::new(a.variable(), sum)
                }
                (Some(a), Some(b)) if a.variable() < b.variable() => {
                    i += 1;
                    a
                }
                (Some(a), None) => {
                    i += 1;
                    a
                }
                (_, Some(b)) => {
                    j += 1;
                    b
                }
                (None, None) => unreachable!("the loop runs while one side has entries"),
            };
            degree += u64::from(entry.exponent());
            entries.push(entry);
        }
        Ok(Mono { entries, degree })
    }

    /// Report whether the product equals `target` without allocating it.
    ///
    /// The merge visits every product entry before returning, so an
    /// exponent overflow has the same precedence as [`Mono::mul`].
    pub(super) fn mul_matches(
        &self,
        other: &Mono,
        target: &Mono,
    ) -> Result<(bool, usize), VerifyError> {
        let mut matches = self.degree + other.degree == target.degree;
        let mut target_index = 0;
        let mut support = 0;
        let (mut i, mut j) = (0, 0);
        while i < self.entries.len() || j < other.entries.len() {
            let left = self.entries.get(i).copied();
            let right = other.entries.get(j).copied();
            let entry = match (left, right) {
                (Some(a), Some(b)) if a.variable() == b.variable() => {
                    i += 1;
                    j += 1;
                    let sum = a.exponent() + b.exponent();
                    if u64::from(sum) > MAX_EXP {
                        return Err(VerifyError::ExponentOverflow { max: MAX_EXP });
                    }
                    SupportEntry::new(a.variable(), sum)
                }
                (Some(a), Some(b)) if a.variable() < b.variable() => {
                    i += 1;
                    a
                }
                (Some(a), None) => {
                    i += 1;
                    a
                }
                (_, Some(b)) => {
                    j += 1;
                    b
                }
                (None, None) => unreachable!("the loop runs while one side has entries"),
            };
            support += 1;
            match target.entries.get(target_index) {
                Some(expected) if *expected == entry => target_index += 1,
                _ => matches = false,
            }
        }
        Ok((matches && target_index == target.entries.len(), support))
    }

    /// The least common multiple of the two monomials.
    pub(super) fn lcm(&self, other: &Mono) -> Mono {
        let mut entries = Vec::with_capacity(self.entries.len() + other.entries.len());
        let mut degree = 0;
        let (mut i, mut j) = (0, 0);
        while i < self.entries.len() || j < other.entries.len() {
            let left = self.entries.get(i).copied();
            let right = other.entries.get(j).copied();
            match (left, right) {
                (Some(a), Some(b)) if a.variable() == b.variable() => {
                    let entry = a.max(b);
                    degree += u64::from(entry.exponent());
                    entries.push(entry);
                    i += 1;
                    j += 1;
                }
                (Some(a), Some(b)) if a.variable() < b.variable() => {
                    degree += u64::from(a.exponent());
                    entries.push(a);
                    i += 1;
                }
                (Some(a), None) => {
                    degree += u64::from(a.exponent());
                    entries.push(a);
                    i += 1;
                }
                (_, Some(b)) => {
                    degree += u64::from(b.exponent());
                    entries.push(b);
                    j += 1;
                }
                (None, None) => unreachable!("the loop runs while one side has entries"),
            }
        }
        Mono { entries, degree }
    }

    /// Divide this monomial by one that divides it.
    ///
    /// The caller checks the divisibility first, so the subtraction cannot
    /// go below zero.
    pub(super) fn divide(&self, divisor: &Mono) -> Mono {
        let mut entries = Vec::with_capacity(self.entries.len());
        let mut degree = 0;
        let mut j = 0;
        for &entry in &self.entries {
            let var = entry.variable();
            let exp = entry.exponent();
            while j < divisor.entries.len() && divisor.entries[j].variable() < var {
                j += 1;
            }
            let taken = match divisor.entries.get(j) {
                Some(divisor) if divisor.variable() == var => {
                    j += 1;
                    divisor.exponent()
                }
                _ => 0,
            };
            if exp > taken {
                let entry = SupportEntry::new(var, exp - taken);
                degree += u64::from(entry.exponent());
                entries.push(entry);
            }
        }
        Mono { entries, degree }
    }

    /// The exponent vector, one entry per variable.
    fn into_dense(self, nvars: usize) -> crate::verify::Mono {
        let mut exps = vec![0; nvars];
        for entry in &self.entries {
            exps[entry.variable() as usize] = entry.exponent();
        }
        crate::verify::Mono {
            exps,
            deg: self.degree,
        }
    }
}

/// Charge one monomial operation on two operands.
pub(super) fn charge_monos(meter: &mut Meter, a: &Mono, b: &Mono) -> Result<(), VerifyError> {
    meter.charge((a.support() + b.support()).max(1) as u64)
}

/// A term: a coefficient in [1, p-1] and a monomial.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Term {
    pub(super) coeff: u64,
    pub(super) mono: Mono,
}

/// A polynomial as a term list, strictly descending under grevlex.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(super) struct Poly {
    terms: Vec<Term>,
}

impl Poly {
    /// Wrap a term list.
    ///
    /// The caller keeps the descending order.
    pub(super) fn new(terms: Vec<Term>) -> Self {
        Poly { terms }
    }

    /// Report whether the polynomial is zero.
    pub(super) fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    /// The number of terms.
    pub(super) fn term_count(&self) -> usize {
        self.terms.len()
    }

    /// The terms, strictly descending under grevlex.
    pub(super) fn terms(&self) -> &[Term] {
        &self.terms
    }

    /// The leading monomial, or `None` for the zero polynomial.
    pub(super) fn lm(&self) -> Option<&Mono> {
        self.terms.first().map(|term| &term.mono)
    }

    /// The leading coefficient, or `None` for the zero polynomial.
    pub(super) fn lc(&self) -> Option<u64> {
        self.terms.first().map(|term| term.coeff)
    }

    /// Expand the support once, after all obligations hold.
    pub(super) fn into_dense(
        self,
        nvars: usize,
        meter: &mut Meter,
    ) -> Result<crate::verify::Poly, VerifyError> {
        let mut terms = Vec::with_capacity(self.terms.len());
        for term in self.terms {
            meter.charge((1 + nvars + term.mono.support()) as u64)?;
            terms.push(crate::verify::Term {
                coeff: term.coeff,
                mono: term.mono.into_dense(nvars),
            });
        }
        Ok(crate::verify::Poly { terms })
    }
}

fn poll_terms(meter: &Meter, index: usize) -> Result<(), VerifyError> {
    if index > 0 && index.is_multiple_of(POLL_TERMS) {
        return meter.poll();
    }
    Ok(())
}

/// Multiply every coefficient by a factor in [1, p-1].
///
/// A nonzero factor kills no term, so the term count does not change.
pub(super) fn scale(
    a: &Poly,
    factor: u64,
    modulus: u64,
    meter: &mut Meter,
) -> Result<Poly, VerifyError> {
    meter.charge((a.term_count() as u64).max(1))?;
    meter.check_intermediate(a.term_count())?;
    let mut terms = Vec::with_capacity(a.term_count());
    for (index, term) in a.terms().iter().enumerate() {
        poll_terms(meter, index)?;
        terms.push(Term {
            coeff: mul_mod(term.coeff, factor, modulus),
            mono: term.mono.clone(),
        });
    }
    Ok(Poly::new(terms))
}

/// Multiply every monomial by `mono`.
///
/// Multiplication by a monomial is strictly increasing under grevlex, so
/// the order holds and the term count does not change. Each product
/// charges the support sizes of its two operands, which section 8.1
/// requires.
pub(super) fn mono_mul(a: &Poly, mono: &Mono, meter: &mut Meter) -> Result<Poly, VerifyError> {
    meter.charge((a.term_count() as u64).max(1))?;
    meter.check_intermediate(a.term_count())?;
    let mut terms = Vec::with_capacity(a.term_count());
    for (index, term) in a.terms().iter().enumerate() {
        poll_terms(meter, index)?;
        charge_monos(meter, &term.mono, mono)?;
        terms.push(Term {
            coeff: term.coeff,
            mono: term.mono.mul(mono)?,
        });
    }
    Ok(Poly::new(terms))
}

/// Add two polynomials.
///
/// Each comparison charges the support sizes of its two operands, which
/// section 8.1 requires. A term list of wide monomials therefore costs more
/// than its term count.
#[cfg(test)]
pub(super) fn add(
    a: &Poly,
    b: &Poly,
    modulus: u64,
    meter: &mut Meter,
) -> Result<Poly, VerifyError> {
    let room = a.term_count() + b.term_count();
    meter.charge((room as u64).max(1))?;
    meter.check_intermediate(room)?;
    let mut terms = Vec::with_capacity(room);
    let (mut i, mut j) = (0, 0);
    while i < a.term_count() && j < b.term_count() {
        poll_terms(meter, i + j)?;
        charge_monos(meter, &a.terms()[i].mono, &b.terms()[j].mono)?;
        match a.terms()[i].mono.cmp_grevlex(&b.terms()[j].mono) {
            Ordering::Greater => {
                terms.push(a.terms()[i].clone());
                i += 1;
            }
            Ordering::Less => {
                terms.push(b.terms()[j].clone());
                j += 1;
            }
            Ordering::Equal => {
                let coeff = add_mod(a.terms()[i].coeff, b.terms()[j].coeff, modulus);
                if coeff != 0 {
                    terms.push(Term {
                        coeff,
                        mono: a.terms()[i].mono.clone(),
                    });
                }
                i += 1;
                j += 1;
            }
        }
    }
    terms.extend_from_slice(&a.terms()[i..]);
    terms.extend_from_slice(&b.terms()[j..]);
    Ok(Poly::new(terms))
}

/// Add two owned polynomials by moving their terms into the result.
///
/// The charged capacity and merge order match the borrowed merge. Consuming the
/// operands avoids cloning their monomials when a caller no longer needs
/// them.
pub(super) fn add_owned(
    a: Poly,
    b: Poly,
    modulus: u64,
    meter: &mut Meter,
) -> Result<Poly, VerifyError> {
    let room = a.term_count() + b.term_count();
    meter.charge((room as u64).max(1))?;
    meter.check_intermediate(room)?;
    let mut left = a.terms.into_iter();
    let mut right = b.terms.into_iter();
    let mut terms = Vec::with_capacity(room);
    let mut consumed = 0;
    while let (Some(left_term), Some(right_term)) =
        (left.as_slice().first(), right.as_slice().first())
    {
        poll_terms(meter, consumed)?;
        charge_monos(meter, &left_term.mono, &right_term.mono)?;
        consumed += match left_term.mono.cmp_grevlex(&right_term.mono) {
            Ordering::Greater => {
                terms.push(left.next().expect("the term is present"));
                1
            }
            Ordering::Less => {
                terms.push(right.next().expect("the term is present"));
                1
            }
            Ordering::Equal => {
                let coeff = add_mod(left_term.coeff, right_term.coeff, modulus);
                let mut term = left.next().expect("the term is present");
                drop(right.next());
                if coeff != 0 {
                    term.coeff = coeff;
                    terms.push(term);
                }
                2
            }
        };
    }

    let tail = if left.as_slice().is_empty() {
        right
    } else {
        left
    };
    append_tail(&mut terms, tail, consumed, meter)?;
    Ok(Poly::new(terms))
}

fn append_tail(
    terms: &mut Vec<Term>,
    tail: std::vec::IntoIter<Term>,
    consumed: usize,
    meter: &Meter,
) -> Result<(), VerifyError> {
    // A bulk move fits before the next required deadline poll.
    let until_poll = POLL_TERMS - consumed % POLL_TERMS;
    if tail.len() < until_poll {
        terms.extend(tail);
    } else {
        for (index, term) in tail.enumerate() {
            poll_terms(meter, consumed + index + 1)?;
            terms.push(term);
        }
    }
    Ok(())
}

struct ScaledMerger<'a, 'b> {
    left: std::vec::IntoIter<Term>,
    right: std::slice::Iter<'b, Term>,
    a_term: Option<Term>,
    b_term: Option<&'b Term>,
    terms: Vec<Term>,
    factor: u64,
    modulus: u64,
    meter: &'a mut Meter,
    consumed: usize,
}

impl<'a, 'b> ScaledMerger<'a, 'b> {
    fn new(
        a: Poly,
        b: &'b Poly,
        factor: u64,
        modulus: u64,
        meter: &'a mut Meter,
        room: usize,
    ) -> Self {
        let mut left = a.terms.into_iter();
        let mut right = b.terms.iter();
        let a_term = left.next();
        let b_term = right.next();
        ScaledMerger {
            left,
            right,
            a_term,
            b_term,
            terms: Vec::with_capacity(room),
            factor,
            modulus,
            meter,
            consumed: 0,
        }
    }

    fn run(mut self) -> Result<Poly, VerifyError> {
        while self.a_term.is_some() && self.b_term.is_some() {
            self.step()?;
        }
        self.finish()?;
        Ok(Poly::new(self.terms))
    }

    fn step(&mut self) -> Result<(), VerifyError> {
        poll_terms(self.meter, self.consumed)?;
        let left = self.a_term.as_ref().expect("the term is present");
        let right = self.b_term.expect("the term is present");
        charge_monos(self.meter, &left.mono, &right.mono)?;
        match left.mono.cmp_grevlex(&right.mono) {
            Ordering::Greater => {
                self.terms
                    .push(self.a_term.take().expect("the term is present"));
                self.consumed += 1;
            }
            Ordering::Less => {
                self.terms.push(Term {
                    coeff: mul_mod(right.coeff, self.factor, self.modulus),
                    mono: right.mono.clone(),
                });
                self.b_term = self.right.next();
                self.consumed += 1;
            }
            Ordering::Equal => {
                let left = self.a_term.take().expect("the term is present");
                let coeff = add_mod(
                    left.coeff,
                    mul_mod(right.coeff, self.factor, self.modulus),
                    self.modulus,
                );
                if coeff != 0 {
                    self.terms.push(Term {
                        coeff,
                        mono: left.mono,
                    });
                }
                self.b_term = self.right.next();
                self.consumed += 2;
            }
        }
        if self.a_term.is_none() {
            self.a_term = self.left.next();
        }
        Ok(())
    }

    fn finish(&mut self) -> Result<(), VerifyError> {
        if let Some(term) = self.a_term.take() {
            poll_terms(self.meter, self.consumed + 1)?;
            self.terms.push(term);
        }
        for (index, term) in self.left.by_ref().enumerate() {
            poll_terms(self.meter, self.consumed + index + 2)?;
            self.terms.push(term);
        }
        if let Some(term) = self.b_term.take() {
            poll_terms(self.meter, self.consumed + 1)?;
            self.terms.push(Term {
                coeff: mul_mod(term.coeff, self.factor, self.modulus),
                mono: term.mono.clone(),
            });
        }
        for (index, term) in self.right.by_ref().enumerate() {
            poll_terms(self.meter, self.consumed + index + 2)?;
            self.terms.push(Term {
                coeff: mul_mod(term.coeff, self.factor, self.modulus),
                mono: term.mono.clone(),
            });
        }
        Ok(())
    }
}

/// Add a scaled borrowed polynomial to an owned polynomial.
///
/// The scale and add charges and capacity checks run as separate operations.
/// Their term storage is fused, so the scaled operand is not allocated.
pub(super) fn add_scaled_owned(
    a: Poly,
    b: &Poly,
    factor: u64,
    modulus: u64,
    meter: &mut Meter,
) -> Result<Poly, VerifyError> {
    let left_count = a.term_count();
    let right_count = b.term_count();
    meter.charge((right_count as u64).max(1))?;
    meter.check_intermediate(right_count)?;
    let room = left_count + right_count;
    meter.charge((room as u64).max(1))?;
    meter.check_intermediate(room)?;
    ScaledMerger::new(a, b, factor, modulus, meter, room).run()
}

/// Scale an owned polynomial in place.
///
/// The charge and result cap match [`scale`]. The existing term storage is
/// reused because the caller transfers ownership of the source.
pub(super) fn scale_owned(
    mut a: Poly,
    factor: u64,
    modulus: u64,
    meter: &mut Meter,
) -> Result<Poly, VerifyError> {
    meter.charge((a.term_count() as u64).max(1))?;
    meter.check_intermediate(a.term_count())?;
    for (index, term) in a.terms.iter_mut().enumerate() {
        poll_terms(meter, index)?;
        term.coeff = mul_mod(term.coeff, factor, modulus);
    }
    Ok(a)
}

/// Subtract two owned polynomials with the contract's scale and add steps.
pub(super) fn sub_owned(
    a: Poly,
    b: Poly,
    modulus: u64,
    meter: &mut Meter,
) -> Result<Poly, VerifyError> {
    let negated = scale_owned(b, modulus - 1, modulus, meter)?;
    add_owned(a, negated, modulus, meter)
}

/// Subtract `b` from `a`, by adding `b` scaled by `p - 1`.
#[cfg(test)]
pub(super) fn sub(
    a: &Poly,
    b: &Poly,
    modulus: u64,
    meter: &mut Meter,
) -> Result<Poly, VerifyError> {
    let negated = scale(b, modulus - 1, modulus, meter)?;
    add(a, &negated, modulus, meter)
}

pub(super) fn add_mod(a: u64, b: u64, modulus: u64) -> u64 {
    let sum = a + b;
    if sum >= modulus { sum - modulus } else { sum }
}

pub(super) fn mul_mod(a: u64, b: u64, modulus: u64) -> u64 {
    ((a as u128 * b as u128) % modulus as u128) as u64
}

fn pow_mod(base: u64, exponent: u64, modulus: u64) -> u64 {
    let mut result = 1 % modulus;
    let mut acc = base % modulus;
    let mut left = exponent;
    while left > 0 {
        if left & 1 == 1 {
            result = mul_mod(result, acc, modulus);
        }
        acc = mul_mod(acc, acc, modulus);
        left >>= 1;
    }
    result
}

/// The Miller-Rabin witnesses section 8.1 names.
const WITNESSES: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];

/// Report whether `n` is prime.
///
/// The test is deterministic over these witnesses for every `n` below
/// 3.3e24, so it decides every modulus the header permits. A modulus that
/// one witness divides is prime only when it equals that witness.
pub(super) fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for small in WITNESSES {
        if n.is_multiple_of(small) {
            return n == small;
        }
    }
    let mut odd = n - 1;
    let mut shift = 0u32;
    while odd.is_multiple_of(2) {
        odd /= 2;
        shift += 1;
    }
    'witness: for base in WITNESSES {
        let mut x = pow_mod(base, odd, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..shift {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                continue 'witness;
            }
        }
        return false;
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::verify::limits::Limits;

    fn mono(entries: &[(u32, Exp)]) -> Mono {
        Mono::from_support(
            entries
                .iter()
                .map(|&(variable, exponent)| SupportEntry::new(variable, exponent))
                .collect(),
        )
    }

    fn meter() -> Meter {
        Meter::new(&Limits::default())
    }

    #[test]
    fn grevlex_prefers_the_larger_degree() {
        assert_eq!(
            mono(&[(0, 3)]).cmp_grevlex(&mono(&[(1, 2)])),
            Ordering::Greater
        );
    }

    #[test]
    fn grevlex_puts_the_first_variable_above_the_last() {
        assert_eq!(
            mono(&[(0, 1)]).cmp_grevlex(&mono(&[(1, 1)])),
            Ordering::Greater
        );
        assert_eq!(
            mono(&[(0, 2)]).cmp_grevlex(&mono(&[(0, 1), (1, 1)])),
            Ordering::Greater
        );
        assert_eq!(
            mono(&[(0, 1), (1, 1), (2, 1)]).cmp_grevlex(&mono(&[(2, 3)])),
            Ordering::Greater
        );
        assert_eq!(
            mono(&[(0, 1), (1, 1), (2, 1)]).cmp_grevlex(&mono(&[(0, 3)])),
            Ordering::Less
        );
    }

    #[test]
    fn the_identity_monomial_is_below_every_other() {
        assert_eq!(
            Mono::from_support(Vec::new()).cmp_grevlex(&mono(&[(0, 1)])),
            Ordering::Less
        );
        assert_eq!(
            Mono::from_support(Vec::new()).cmp_grevlex(&Mono::from_support(Vec::new())),
            Ordering::Equal
        );
    }

    #[test]
    fn divisibility_reads_the_sparse_support() {
        assert!(mono(&[(0, 1)]).divides(&mono(&[(0, 2), (1, 1)])));
        assert!(!mono(&[(0, 3)]).divides(&mono(&[(0, 2), (1, 1)])));
        assert!(!mono(&[(2, 1)]).divides(&mono(&[(0, 2), (1, 1)])));
        assert!(Mono::from_support(Vec::new()).divides(&mono(&[(0, 2)])));
    }

    #[test]
    fn a_product_past_the_exponent_bound_is_a_rejection() {
        let big = mono(&[(0, 65535)]);
        assert_eq!(
            big.mul(&mono(&[(0, 1)])),
            Err(VerifyError::ExponentOverflow { max: MAX_EXP })
        );
        assert_eq!(big.mul(&Mono::from_support(Vec::new())), Ok(big.clone()));
    }

    #[test]
    fn a_product_match_checks_overflow_after_a_mismatch() {
        let left = mono(&[(0, 2), (1, 65535)]);
        let right = mono(&[(0, 1), (1, 1)]);
        let target = mono(&[(0, 4)]);
        assert_eq!(
            left.mul_matches(&right, &target),
            Err(VerifyError::ExponentOverflow { max: MAX_EXP })
        );
    }

    #[test]
    fn a_product_match_reports_the_product() {
        let left = mono(&[(0, 2), (1, 1)]);
        let right = mono(&[(1, 3)]);
        let target = mono(&[(0, 2), (1, 4)]);
        assert!(
            left.mul_matches(&right, &target)
                .expect("the exponents fit")
                .0
        );
        assert!(
            !left
                .mul_matches(&right, &mono(&[(0, 2), (1, 3)]))
                .expect("the exponents fit")
                .0
        );
    }

    #[test]
    fn lcm_and_divide_invert_each_other() {
        let a = mono(&[(0, 2), (1, 1)]);
        let b = mono(&[(1, 3)]);
        let lcm = a.lcm(&b);
        assert_eq!(lcm, mono(&[(0, 2), (1, 3)]));
        assert_eq!(lcm.divide(&a), mono(&[(1, 2)]));
        assert_eq!(lcm.divide(&b), mono(&[(0, 2)]));
    }

    #[test]
    fn shared_variables_decide_the_product_criterion() {
        assert!(!mono(&[(0, 1)]).shares_variable(&mono(&[(1, 1)])));
        assert!(mono(&[(0, 1), (1, 1)]).shares_variable(&mono(&[(1, 1)])));
        assert!(!Mono::from_support(Vec::new()).shares_variable(&mono(&[(0, 1)])));
    }

    #[test]
    fn subtraction_cancels_equal_polynomials() {
        let f = Poly::new(vec![
            Term {
                coeff: 1,
                mono: mono(&[(0, 2)]),
            },
            Term {
                coeff: 3,
                mono: Mono::from_support(Vec::new()),
            },
        ]);
        let mut meter = meter();
        assert!(sub(&f, &f, 7, &mut meter).expect("the caps hold").is_zero());
    }

    #[test]
    fn owned_add_matches_the_borrowed_merge() {
        let a = Poly::new(vec![
            Term {
                coeff: 3,
                mono: mono(&[(0, 2)]),
            },
            Term {
                coeff: 5,
                mono: mono(&[(0, 1)]),
            },
        ]);
        let b = Poly::new(vec![
            Term {
                coeff: 4,
                mono: mono(&[(0, 1)]),
            },
            Term {
                coeff: 2,
                mono: Mono::from_support(Vec::new()),
            },
        ]);
        let expected = add(&a, &b, 7, &mut meter()).expect("the caps hold");
        let actual = add_owned(a, b, 7, &mut meter()).expect("the caps hold");
        assert_eq!(actual, expected);
    }

    #[test]
    fn scaled_owned_add_matches_scale_then_add() {
        let a = Poly::new(vec![Term {
            coeff: 3,
            mono: mono(&[(0, 2)]),
        }]);
        let b = Poly::new(vec![
            Term {
                coeff: 4,
                mono: mono(&[(0, 2)]),
            },
            Term {
                coeff: 2,
                mono: Mono::from_support(Vec::new()),
            },
        ]);
        let scaled = scale(&b, 5, 7, &mut meter()).expect("the caps hold");
        let expected = add(&a, &scaled, 7, &mut meter()).expect("the caps hold");
        let actual = add_scaled_owned(a, &b, 5, 7, &mut meter()).expect("the caps hold");
        assert_eq!(actual, expected);
    }

    #[test]
    fn owned_sub_matches_the_borrowed_subtraction() {
        let a = Poly::new(vec![Term {
            coeff: 3,
            mono: mono(&[(0, 2)]),
        }]);
        let b = Poly::new(vec![Term {
            coeff: 5,
            mono: mono(&[(0, 2)]),
        }]);
        let expected = sub(&a, &b, 7, &mut meter()).expect("the caps hold");
        let actual = sub_owned(a, b, 7, &mut meter()).expect("the caps hold");
        assert_eq!(actual, expected);
    }

    #[test]
    fn primality_matches_trial_division() {
        for n in 0u64..2000 {
            let trial = n >= 2 && (2..).take_while(|d| d * d <= n).all(|d| n % d != 0);
            assert_eq!(is_prime(n), trial, "n = {n}");
        }
        assert!(is_prime(2147483647));
        assert!(!is_prime(1373653));
    }
}
