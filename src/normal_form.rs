//! Division by a Gröbner basis, and the check that a list is one.
//!
//! [`GroebnerBasis::normal_form`] and [`GroebnerBasis::contains`] use
//! ordered division. The basis check can prove zero S-polynomial
//! remainders over `Q` by integer reduction. The independent verifiers
//! keep their own division.
//!
//! [`GroebnerBasis::normal_form`]: crate::GroebnerBasis::normal_form
//! [`GroebnerBasis::contains`]: crate::GroebnerBasis::contains

mod rational;

use std::fmt;
use std::mem::size_of;

use crate::compute::{Budget, ComputeError, ComputeLimits, DEGREE_LIMIT, RunError};
use crate::ideal::GroebnerBasis;
use crate::poly::{
    ExponentOverflow, Monomial, Polynomial, Term, divide_coefficients, heap_exps_bytes,
};
use crate::ring::{Domain, DomainOps, PolynomialRing, PrimeField, Rationals};

/// Why division does not return a result.
///
/// [`NormalFormError::Timeout`] and
/// [`NormalFormError::MemoryLimitExceeded`] report an exhausted budget.
/// [`NormalFormError::ExponentLimit`] reports a monomial the division
/// needs and one exponent cannot hold. None of them says anything about
/// the ideal.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NormalFormError {
    /// The polynomial and the basis belong to different rings.
    RingMismatch,
    /// A monomial the division needs holds an exponent above `limit`.
    ///
    /// Dividing `x^65535*y` by `x^65535 + y^65535` reaches it: the
    /// quotient monomial is `y`, and the tail multiple is `y^65536`.
    ExponentLimit {
        /// The largest value one exponent holds.
        limit: u32,
    },
    /// The deadline passed.
    Timeout,
    /// The live data of the division passed the memory limit.
    MemoryLimitExceeded,
}

impl fmt::Display for NormalFormError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            NormalFormError::RingMismatch => {
                f.write_str("the polynomial and the basis belong to different rings")
            }
            NormalFormError::ExponentLimit { limit } => write!(
                f,
                "the division reached an exponent above {limit}, which is the largest one exponent holds"
            ),
            NormalFormError::Timeout => f.write_str("the division passed its deadline"),
            NormalFormError::MemoryLimitExceeded => {
                f.write_str("the division passed its memory limit")
            }
        }
    }
}

impl std::error::Error for NormalFormError {}

/// The quotients and remainder of division by a Gröbner basis.
///
/// If the basis is `G = [g_0, ..., g_k]`, the result holds one quotient
/// `q_i` for every element of `G` and a remainder `r` such that
/// `f = sum_i q_i * g_i + r`. The identity is against the supplied basis
/// `G`, not an original input list `F`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DivisionResult<D: Domain = PrimeField> {
    /// Quotients in the order of the basis elements.
    pub quotients: Vec<Polynomial<D>>,
    /// The remainder, with no monomial divisible by a basis leading
    /// monomial.
    pub remainder: Polynomial<D>,
}

impl<D: Domain> DivisionResult<D> {
    /// Borrow the quotients in basis order.
    pub fn quotients(&self) -> &[Polynomial<D>] {
        &self.quotients
    }

    /// Borrow the remainder.
    pub fn remainder(&self) -> &Polynomial<D> {
        &self.remainder
    }

    /// Take the quotients and remainder.
    pub fn into_parts(self) -> (Vec<Polynomial<D>>, Polynomial<D>) {
        (self.quotients, self.remainder)
    }
}

impl<D: Domain> GroebnerBasis<D> {
    /// Divide `f` by the basis and return every quotient and the remainder.
    ///
    /// If the basis is `G = [g_0, ..., g_k]`, the result holds one quotient
    /// per basis element and satisfies `f = sum_i q_i * g_i + r`. The
    /// identity is against this basis `G`, not an original input list `F`.
    /// The basis is a Gröbner basis, so `r` is the unique normal form.
    ///
    /// The budget stops division between reduction steps. It also charges
    /// the input, working polynomial, quotients, remainder, and temporary
    /// reduction data before each allocation. A polynomial from another
    /// ring returns [`NormalFormError::RingMismatch`].
    pub fn divide(
        &self,
        f: &Polynomial<D>,
        budget: Budget,
    ) -> Result<DivisionResult<D>, NormalFormError> {
        if f.ring() != self.ring() {
            return Err(NormalFormError::RingMismatch);
        }
        let limits = ComputeLimits::of_budget(&budget);
        divide_with_limits(self, f, &limits, f.retained_bytes()).map_err(NormalFormError::from)
    }
}

/// Why a list of polynomials is not accepted as a reduced Gröbner basis.
///
/// `GroebnerBasis::from_polynomials` reports it. The first six variants
/// name a property the list does not have, with the index or the index
/// pair that shows it. The last three report a limit of the check itself
/// and say nothing about the list.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BasisError {
    /// A polynomial belongs to a different ring than the basis.
    RingMismatch,
    /// The polynomial at `index` is zero.
    ZeroPolynomial {
        /// The position in the list the caller gave.
        index: usize,
    },
    /// The polynomial at `index` has a leading coefficient other than 1.
    NotMonic {
        /// The position in the list the caller gave.
        index: usize,
    },
    /// The leading monomial at `index` is not smaller than the one before
    /// it.
    ///
    /// A reduced basis runs strictly descending, so two equal leading
    /// monomials are reported here too.
    NotSorted {
        /// The position in the list the caller gave.
        index: usize,
    },
    /// A monomial of the polynomial at `index` is divisible by the
    /// leading monomial of another element.
    NotInterreduced {
        /// The position in the list the caller gave.
        index: usize,
    },
    /// The S-polynomial of the pair does not reduce to zero, so the list
    /// is not a Gröbner basis.
    ///
    /// Among pairs left by the product and strict chain criteria, the
    /// checker reports the first failure in ascending index order.
    NotGroebner {
        /// The smaller position of the pair.
        left: usize,
        /// The larger position of the pair.
        right: usize,
    },
    /// A monomial the check needs holds an exponent above `limit`.
    ///
    /// Building an S-polynomial multiplies the tail of each side by a
    /// quotient monomial, and that product can pass the width even when
    /// both leading monomials and their least common multiple fit.
    ExponentLimit {
        /// The largest value one exponent holds.
        limit: u32,
    },
    /// The deadline passed.
    Timeout,
    /// The live data of the check passed the memory limit.
    MemoryLimitExceeded,
}

impl fmt::Display for BasisError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            BasisError::RingMismatch => {
                f.write_str("a polynomial belongs to a different ring than the basis")
            }
            BasisError::ZeroPolynomial { index } => {
                write!(f, "the polynomial at index {index} is zero")
            }
            BasisError::NotMonic { index } => write!(
                f,
                "the polynomial at index {index} has a leading coefficient other than 1"
            ),
            BasisError::NotSorted { index } => write!(
                f,
                "the leading monomial at index {index} is not smaller than the one before it"
            ),
            BasisError::NotInterreduced { index } => write!(
                f,
                "a monomial of the polynomial at index {index} is divisible by the leading monomial of another element"
            ),
            BasisError::NotGroebner { left, right } => write!(
                f,
                "the S-polynomial of the elements at indices {left} and {right} does not reduce to zero"
            ),
            BasisError::ExponentLimit { limit } => write!(
                f,
                "the check reached an exponent above {limit}, which is the largest one exponent holds"
            ),
            BasisError::Timeout => f.write_str("the check passed its deadline"),
            BasisError::MemoryLimitExceeded => f.write_str("the check passed its memory limit"),
        }
    }
}

impl std::error::Error for BasisError {}

/// Why a division stops before it has a remainder.
///
/// The public errors name the same cases. The division returns this one
/// and each caller maps it: [`NormalFormError`] for a normal form,
/// [`BasisError`] for a basis check.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum DivisionStop {
    /// The budget ran out, or the cancellation flag was set.
    Run(RunError),
    /// A monomial the division needs holds an exponent past the width.
    ExponentLimit,
}

impl From<ExponentOverflow> for DivisionStop {
    fn from(_: ExponentOverflow) -> Self {
        DivisionStop::ExponentLimit
    }
}

impl From<DivisionStop> for NormalFormError {
    fn from(stop: DivisionStop) -> Self {
        match stop {
            // A cancelled division reports a timeout, as
            // `RunError::reported` does: it stopped before it had a
            // remainder.
            DivisionStop::Run(RunError::Compute(ComputeError::MemoryLimitExceeded)) => {
                NormalFormError::MemoryLimitExceeded
            }
            DivisionStop::Run(_) => NormalFormError::Timeout,
            DivisionStop::ExponentLimit => NormalFormError::ExponentLimit {
                limit: DEGREE_LIMIT,
            },
        }
    }
}

impl From<DivisionStop> for BasisError {
    fn from(stop: DivisionStop) -> Self {
        match NormalFormError::from(stop) {
            NormalFormError::MemoryLimitExceeded => BasisError::MemoryLimitExceeded,
            NormalFormError::ExponentLimit { limit } => BasisError::ExponentLimit { limit },
            _ => BasisError::Timeout,
        }
    }
}

impl From<ExponentOverflow> for BasisError {
    fn from(_: ExponentOverflow) -> Self {
        BasisError::ExponentLimit {
            limit: DEGREE_LIMIT,
        }
    }
}

/// Reduce `f` modulo `basis` and return the remainder.
///
/// The algorithm is full division. While the largest monomial of the
/// working polynomial is divisible by the leading monomial of some
/// element, the matching multiple of that element is subtracted. A
/// monomial no element divides moves to the remainder. `basis` must be a
/// Gröbner basis, and then the remainder is the unique normal form
/// whatever order the divisors are picked in. This takes the first
/// divisor in the order of `basis`, so the steps are deterministic as
/// well.
///
/// The limits stop the division between two reduction steps. One step
/// over `Q` is one exact subtraction, so that step is the granularity of
/// the deadline. The memory limit is read twice per step: once on the
/// working value and the remainder, and once more on the replacement the
/// step is about to allocate next to them.
pub(crate) fn normal_form<D: Domain>(
    basis: &[Polynomial<D>],
    f: &Polynomial<D>,
    limits: &ComputeLimits,
) -> Result<Polynomial<D>, DivisionStop> {
    remainder_with_limits(basis, f, limits, f.retained_bytes())
}

/// The caller accounts for the dividend in `held` or the enclosing budget.
pub(crate) fn remainder_with_limits<D: Domain>(
    basis: &[Polynomial<D>],
    f: &Polynomial<D>,
    limits: &ComputeLimits,
    held: usize,
) -> Result<Polynomial<D>, DivisionStop> {
    divide(basis, f, limits, held, false).map(|result| result.remainder)
}

/// The caller accounts for the dividend in `held` or the enclosing budget.
pub(crate) fn divide_with_limits<D: Domain>(
    basis: &[Polynomial<D>],
    f: &Polynomial<D>,
    limits: &ComputeLimits,
    held: usize,
) -> Result<DivisionResult<D>, DivisionStop> {
    divide(basis, f, limits, held, true)
}

/// The leading monomial strictly decreases at each step. For a fixed
/// divisor its quotient monomials therefore also strictly decrease.
/// Append in that order and reverse once when constructing each polynomial.
struct Division<'a, D: Domain> {
    working: Polynomial<D>,
    remainder: Vec<Term<D>>,
    quotients: Vec<Vec<Term<D>>>,
    limits: &'a ComputeLimits,
    /// Input, other retained data, and output storage. The working
    /// polynomial and the current subtraction are charged separately.
    stored: usize,
    // Popping a term releases its coefficient and spilled exponents.
    // The term buffer keeps its capacity until the next replacement.
    working_bytes: usize,
}

fn divide<D: Domain>(
    basis: &[Polynomial<D>],
    f: &Polynomial<D>,
    limits: &ComputeLimits,
    held: usize,
    collect: bool,
) -> Result<DivisionResult<D>, DivisionStop> {
    let count = if collect { basis.len() } else { 0 };
    let mut quotients = Vec::new();
    let before_clone = held.saturating_add(f.retained_bytes());
    let slots = reserve_exact(&mut quotients, count, before_clone, limits)?;
    let stored = held.saturating_add(slots);
    quotients.resize_with(count, Vec::new);
    let working = f.clone();
    let mut division = Division {
        working_bytes: if limits.memory.is_some() {
            working.retained_bytes()
        } else {
            0
        },
        working,
        remainder: Vec::new(),
        quotients,
        limits,
        stored,
    };
    while let Some(lead) = division.working.lt() {
        let held = division.held();
        check(limits, held)?;
        match find_reducer(basis, lead, limits)? {
            Some(reducer) => division.reduce(reducer, held)?,
            None => {
                let term = division.take_lead();
                division.append(None, term, held)?;
            }
        }
    }
    division.finish(f.ring())
}

impl<D: Domain> Division<'_, D> {
    fn finish(self, ring: &PolynomialRing<D>) -> Result<DivisionResult<D>, DivisionStop> {
        check(self.limits, self.held())?;
        drop(self.working);
        let count = self.quotients.len();
        let mut quotients = Vec::new();
        reserve_exact(&mut quotients, count, self.stored, self.limits)?;
        for terms in self.quotients {
            quotients.push(finish_terms(terms, ring, self.limits)?);
        }
        let remainder = finish_terms(self.remainder, ring, self.limits)?;
        Ok(DivisionResult {
            quotients,
            remainder,
        })
    }

    fn held(&self) -> usize {
        self.stored.saturating_add(self.working_bytes)
    }

    fn take_lead(&mut self) -> Term<D> {
        let term = self.working.pop_lt().expect("the lead exists");
        if self.limits.memory.is_some() {
            let ring = self.working.ring();
            let released =
                heap_exps_bytes(ring.nvars()).saturating_add(ring.ops().heap_bytes(&term.coeff));
            self.working_bytes = self.working_bytes.saturating_sub(released);
        }
        term
    }

    fn append(
        &mut self,
        index: Option<usize>,
        term: Term<D>,
        held: usize,
    ) -> Result<(), DivisionStop> {
        let out = match index {
            Some(i) => &mut self.quotients[i],
            None => &mut self.remainder,
        };
        if self.limits.memory.is_some() {
            let ring = self.working.ring();
            let payload =
                heap_exps_bytes(ring.nvars()).saturating_add(ring.ops().heap_bytes(&term.coeff));
            self.stored = self.stored.saturating_add(payload);
            if out.len() == out.capacity() {
                let growth = out.len().max(1);
                let slots = reserve_exact(out, growth, held, self.limits)?;
                self.stored = self.stored.saturating_add(slots);
            }
        }
        debug_assert!(out.last().is_none_or(|t| t.mono > term.mono));
        out.push(term);
        Ok(())
    }

    fn reduce(&mut self, reducer: Reducer<'_, D>, held: usize) -> Result<(), DivisionStop> {
        let lead = self
            .working
            .lt()
            .expect("the selected reducer divides the lead");
        let g = reducer.polynomial;
        if self.quotients.is_empty() && g.terms.len() == 1 {
            self.take_lead();
            return Ok(());
        }
        let ops = self.working.ring().ops();
        let held = held
            .saturating_add(term_bytes(lead, ops, self.working.ring().nvars()))
            .saturating_add(ops.heap_bytes(&reducer.leading.coeff));
        check(self.limits, held)?;
        let multiple = Term {
            mono: lead
                .mono
                .quotient(&reducer.leading.mono)
                .expect("the leading monomial divides"),
            coeff: divide_coefficients::<D>(ops, &lead.coeff, &reducer.leading.coeff),
        };
        self.cancel(g, &multiple, held)?;
        if !self.quotients.is_empty() {
            let bytes = term_bytes(
                &multiple,
                self.working.ring().ops(),
                self.working.ring().nvars(),
            );
            let held = self.held().saturating_add(bytes);
            check(self.limits, held)?;
            self.append(Some(reducer.index), multiple, held)?;
        }
        Ok(())
    }

    fn cancel(
        &mut self,
        g: &Polynomial<D>,
        multiple: &Term<D>,
        held: usize,
    ) -> Result<(), DivisionStop> {
        if g.terms.len() == 1 {
            self.take_lead();
            return Ok(());
        }
        if self.limits.memory.is_some() {
            let replacement =
                self.working
                    .sub_scaled_bytes(g, &multiple.coeff, self.working.ring().ops());
            check(self.limits, held.saturating_add(replacement))?;
        }
        self.working.cancel_lead(g, multiple)?;
        if self.limits.memory.is_some() {
            self.working_bytes = self.working.retained_bytes();
        }
        Ok(())
    }
}

fn reserve_exact<T>(
    out: &mut Vec<T>,
    additional: usize,
    held: usize,
    limits: &ComputeLimits,
) -> Result<usize, DivisionStop> {
    let capacity = out.capacity();
    let target = out.len().saturating_add(additional);
    let bytes = |slots: usize| size_of::<T>().saturating_mul(slots.saturating_sub(capacity));
    check(limits, held.saturating_add(bytes(target)))?;
    out.try_reserve_exact(additional)
        .map_err(|_| DivisionStop::Run(RunError::Compute(ComputeError::MemoryLimitExceeded)))?;
    let actual = bytes(out.capacity());
    if actual > bytes(target) {
        check(limits, held.saturating_add(actual))?;
    }
    Ok(actual)
}

fn finish_terms<D: Domain>(
    mut terms: Vec<Term<D>>,
    ring: &PolynomialRing<D>,
    limits: &ComputeLimits,
) -> Result<Polynomial<D>, DivisionStop> {
    check(limits, 0)?;
    terms.reverse();
    check(limits, 0)?;
    Ok(Polynomial::from_sorted_terms(ring.clone(), terms))
}

struct Reducer<'a, D: Domain> {
    index: usize,
    polynomial: &'a Polynomial<D>,
    leading: &'a Term<D>,
}

fn find_reducer<'a, D: Domain>(
    basis: &'a [Polynomial<D>],
    lead: &Term<D>,
    limits: &ComputeLimits,
) -> Result<Option<Reducer<'a, D>>, DivisionStop> {
    for (index, g) in basis.iter().enumerate() {
        if let Some(stop) = limits.stop_every(index) {
            return Err(DivisionStop::Run(stop));
        }
        let Some(lead_g) = g.lt() else { continue };
        if lead_g.mono.divides(&lead.mono) {
            return Ok(Some(Reducer {
                index,
                polynomial: g,
                leading: lead_g,
            }));
        }
    }
    Ok(None)
}

/// Check that `polynomials` is the reduced Gröbner basis of the ideal it
/// generates.
///
/// The checks run in one order, so the report is a function of the list:
/// the ring of every element, then no zero element, then monic, then
/// strictly descending leading monomials, then the interreduction and
/// S-polynomial checks. The last check is the Buchberger
/// criterion over the whole list, which is what makes the list a Gröbner
/// basis of its own ideal.
///
/// A list this accepts is a check and not a certificate. It says nothing
/// about the ideal a caller meant, only about the list.
pub(crate) fn check_basis<D: Domain>(
    ring: &PolynomialRing<D>,
    polynomials: &Vec<Polynomial<D>>,
    limits: &ComputeLimits,
) -> Result<(), BasisError> {
    stop(limits)?;
    let held = crate::poly::polynomial_bytes(polynomials, polynomials.capacity());
    check_retained_basis(ring, polynomials, limits, held)
}

/// The caller accounts for the basis in `held` or the enclosing budget.
pub(crate) fn check_retained_basis<D: Domain>(
    ring: &PolynomialRing<D>,
    polynomials: &[Polynomial<D>],
    limits: &ComputeLimits,
    held: usize,
) -> Result<(), BasisError> {
    check(limits, held).map_err(BasisError::from)?;
    check_elements(ring, polynomials, limits, ring.ops())?;
    check_order(polynomials, limits)?;
    check_interreduced(polynomials, limits)?;
    if let Some((left, right)) = failed_pair(polynomials, limits, held)? {
        return Err(BasisError::NotGroebner { left, right });
    }
    Ok(())
}

fn check_elements<D: Domain>(
    ring: &PolynomialRing<D>,
    polynomials: &[Polynomial<D>],
    limits: &ComputeLimits,
    ops: &D::Ops,
) -> Result<(), BasisError> {
    for (index, poly) in polynomials.iter().enumerate() {
        stop(limits)?;
        if poly.ring() != ring {
            return Err(BasisError::RingMismatch);
        }
        if poly.is_zero() {
            return Err(BasisError::ZeroPolynomial { index });
        }
        let lead = poly
            .lt()
            .expect("a nonzero polynomial holds a leading term");
        if !ops.is_one(&lead.coeff) {
            return Err(BasisError::NotMonic { index });
        }
    }
    Ok(())
}

fn check_order<D: Domain>(
    polynomials: &[Polynomial<D>],
    limits: &ComputeLimits,
) -> Result<(), BasisError> {
    for index in 1..polynomials.len() {
        stop_at(limits, index)?;
        let previous = polynomials[index - 1]
            .lm()
            .expect("a nonzero polynomial holds a leading monomial");
        let current = polynomials[index]
            .lm()
            .expect("a nonzero polynomial holds a leading monomial");
        if current >= previous {
            return Err(BasisError::NotSorted { index });
        }
    }
    Ok(())
}

fn check_interreduced<D: Domain>(
    polynomials: &[Polynomial<D>],
    limits: &ComputeLimits,
) -> Result<(), BasisError> {
    for (index, poly) in polynomials.iter().enumerate() {
        stop(limits)?;
        for (other, divisor) in polynomials.iter().enumerate() {
            if other == index {
                continue;
            }
            let lead = divisor
                .lm()
                .expect("a nonzero polynomial holds a leading monomial");
            for (term_index, term) in poly.terms.iter().enumerate() {
                stop_at(limits, term_index)?;
                if lead.divides(&term.mono) {
                    return Err(BasisError::NotInterreduced { index });
                }
            }
        }
    }
    Ok(())
}

// This bound seals Domain. Only this module can construct the check.
pub trait PairCriterion {
    fn prove_pairs(check: PairCheck<'_, Self>) -> bool
    where
        Self: Domain;
}

pub struct PairCheck<'a, D: Domain> {
    basis: &'a [Polynomial<D>],
    limits: &'a ComputeLimits,
    held: usize,
}

impl PairCriterion for PrimeField {
    fn prove_pairs(_: PairCheck<'_, Self>) -> bool {
        false
    }
}

impl PairCriterion for Rationals {
    fn prove_pairs(check: PairCheck<'_, Self>) -> bool {
        rational::all_zero(check.basis, check.limits, check.held)
    }
}

/// Return the first tested pair with a nonzero S-polynomial remainder.
pub(crate) fn failed_pair<D: Domain>(
    polynomials: &[Polynomial<D>],
    limits: &ComputeLimits,
    held: usize,
) -> Result<Option<(usize, usize)>, DivisionStop> {
    // Only success bypasses ordered division. A rejected list retains
    // its first failing pair, including when several pairs share an lcm.
    let proved = D::prove_pairs(PairCheck {
        basis: polynomials,
        limits,
        held,
    });
    check(limits, held)?;
    if proved {
        return Ok(None);
    }
    ordered_failure(polynomials, limits, held)
}

fn ordered_failure<D: Domain>(
    polynomials: &[Polynomial<D>],
    limits: &ComputeLimits,
    held: usize,
) -> Result<Option<(usize, usize)>, DivisionStop> {
    for (left, a) in polynomials.iter().enumerate() {
        for (right, b) in polynomials.iter().enumerate().skip(left + 1) {
            if pair_degree(polynomials, left, right, limits)?.is_none() {
                continue;
            }
            let ops = a.ring().ops();
            check(limits, held.saturating_add(s_polynomial_bound(a, b, ops)))?;
            let spoly = a.s_polynomial_checked(b, ops)?;
            let live = held.saturating_add(spoly.retained_bytes());
            if !remainder_with_limits(polynomials, &spoly, limits, live)?.is_zero() {
                return Ok(Some((left, right)));
            }
        }
    }
    Ok(None)
}

/// Return the lcm degree unless the product or strict chain criterion
/// removes the pair. Each chain uses two proper divisors of this lcm.
/// Induction on divisibility gives the representation in section 4.4 of
/// `docs/certificate-v3.md`.
pub(crate) fn pair_degree<D: Domain>(
    basis: &[Polynomial<D>],
    left: usize,
    right: usize,
    limits: &ComputeLimits,
) -> Result<Option<u32>, DivisionStop> {
    check(limits, 0)?;
    let a = basis[left].lm().expect("basis elements are nonzero");
    let b = basis[right].lm().expect("basis elements are nonzero");
    if a.is_coprime(b) {
        return Ok(None);
    }
    let degree = a
        .exps
        .iter()
        .zip(&b.exps)
        .map(|(&x, &y)| u32::from(x.max(y)))
        .sum();
    for (i, g) in basis.iter().enumerate() {
        if let Some(stop) = limits.stop_every(i) {
            return Err(DivisionStop::Run(stop));
        }
        if g.lm()
            .is_some_and(|m| m.deg < degree && chains(a, b, m, false, false))
        {
            return Ok(None);
        }
    }
    Ok(Some(degree))
}

// The third lead must divide lcm(a,b). Each child lcm must miss a
// maximal exponent unless the child's index already breaks the tie.
fn chains(a: &Monomial, b: &Monomial, m: &Monomial, mut left: bool, mut right: bool) -> bool {
    for ((&x, &y), &z) in a.exps.iter().zip(&b.exps).zip(&m.exps) {
        if z > x.max(y) {
            return false;
        }
        left |= x.max(z) < y;
        right |= y.max(z) < x;
    }
    left && right
}

/// Report why the division stops now, or `None` to carry on.
fn check(limits: &ComputeLimits, bytes: usize) -> Result<(), DivisionStop> {
    if let Some(stop) = limits.stop() {
        return Err(DivisionStop::Run(stop));
    }
    if let Some(limit) = limits.memory
        && bytes > limit
    {
        return Err(DivisionStop::Run(RunError::Compute(
            ComputeError::MemoryLimitExceeded,
        )));
    }
    Ok(())
}

/// Report why the check stops now, or `None` to carry on.
fn stop(limits: &ComputeLimits) -> Result<(), BasisError> {
    stop_at(limits, 0)
}

fn stop_at(limits: &ComputeLimits, index: usize) -> Result<(), BasisError> {
    match limits.stop_every(index) {
        Some(stop) => Err(BasisError::from(DivisionStop::Run(stop))),
        None => Ok(()),
    }
}

/// The bytes one term of the remainder holds.
fn term_bytes<D: Domain>(term: &Term<D>, ops: &D::Ops, nvars: usize) -> usize {
    size_of::<Term<D>>()
        .saturating_add(heap_exps_bytes(nvars))
        .saturating_add(ops.heap_bytes(&term.coeff))
}

fn scaled_polynomial_bound<D: Domain>(
    polynomial: &Polynomial<D>,
    scale_bytes: usize,
    ops: &D::Ops,
) -> (usize, usize) {
    let per_term = size_of::<Term<D>>() + heap_exps_bytes(polynomial.ring().nvars());
    let slots = per_term.saturating_mul(polynomial.terms.len());
    let coefficients = polynomial.terms.iter().fold(0usize, |bytes, term| {
        bytes
            .saturating_add(ops.heap_bytes(&term.coeff))
            .saturating_add(scale_bytes)
    });
    (slots.saturating_add(coefficients), coefficients)
}

pub(crate) fn s_polynomial_bound<D: Domain>(
    left: &Polynomial<D>,
    right: &Polynomial<D>,
    ops: &D::Ops,
) -> usize {
    let Some(left_lead) = left.lt() else { return 0 };
    let Some(right_lead) = right.lt() else {
        return 0;
    };
    let left_scale = ops.heap_bytes(&right_lead.coeff);
    let right_scale = ops.heap_bytes(&left_lead.coeff);
    let (left_scaled, left_coefficients) = scaled_polynomial_bound(left, left_scale, ops);
    let (right_scaled, right_coefficients) = scaled_polynomial_bound(right, right_scale, ops);
    let output_slots = size_of::<Term<D>>()
        .saturating_add(heap_exps_bytes(left.ring().nvars()))
        .saturating_mul(left.terms.len().saturating_add(right.terms.len()));
    let quotient_monomials = heap_exps_bytes(left.ring().nvars()).saturating_mul(3);
    left_scaled
        .saturating_add(right_scaled)
        .saturating_add(output_slots)
        .saturating_add(left_coefficients)
        .saturating_add(right_coefficients)
        .saturating_add(left_coefficients)
        .saturating_add(right_coefficients)
        .saturating_add(quotient_monomials)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lead(exps: &[u16]) -> Polynomial {
        let ring = PolynomialRing::prime_field(7, ["x", "y"]).unwrap();
        ring.polynomial([(1, exps)]).unwrap()
    }

    fn pair_needs_reduction(basis: &[Polynomial], i: usize, j: usize) -> bool {
        pair_degree(basis, i, j, &ComputeLimits::default())
            .unwrap()
            .is_some()
    }

    #[test]
    fn division_charges_quotient_slots_when_allocated() {
        let ring = PolynomialRing::prime_field(7, ["x", "y"]).unwrap();
        let basis = [
            ring.parse_polynomial("y^2").unwrap(),
            ring.parse_polynomial("x").unwrap(),
        ];
        let input = ring.parse_polynomial("y + 1").unwrap();
        let scratch_slots = basis.len() * size_of::<Vec<Term>>();
        let quotient_slots = basis.len() * size_of::<Polynomial>();
        let term_buffer = 2 * size_of::<Term>();
        let peak =
            input.retained_bytes() + scratch_slots + term_buffer + term_buffer.max(quotient_slots);
        let limits = ComputeLimits::of_budget(&Budget::new().memory_limit(peak));

        let result = divide_with_limits(&basis, &input, &limits, input.retained_bytes()).unwrap();
        assert_eq!(result.quotients, vec![ring.zero(); basis.len()]);
        assert_eq!(result.remainder, input);

        let limits = ComputeLimits::of_budget(&Budget::new().memory_limit(peak - 1));
        assert_eq!(
            divide_with_limits(&basis, &input, &limits, input.retained_bytes()),
            Err(DivisionStop::Run(RunError::Compute(
                ComputeError::MemoryLimitExceeded
            )))
        );
    }

    #[test]
    fn strict_chain_matches_explicit_lcms() {
        let exponents: Vec<_> = (0..=3)
            .flat_map(|x| (0..=3).map(move |y| Monomial::from_exps([x, y].into_iter().collect())))
            .collect();
        for a in &exponents {
            for b in &exponents {
                let lcm = a.lcm(b);
                for m in &exponents {
                    let expected = m.divides(&lcm) && m.lcm(a) != lcm && m.lcm(b) != lcm;
                    assert_eq!(
                        chains(a, b, m, false, false),
                        expected,
                        "{a:?}, {b:?}, {m:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn coprime_and_strictly_chained_pairs_are_skipped() {
        let leads = [lead(&[2, 1]), lead(&[1, 2]), lead(&[1, 1]), lead(&[3, 0])];
        assert!(!pair_needs_reduction(&leads, 0, 1));
        assert!(!pair_needs_reduction(&leads[1..], 0, 2));
    }

    #[test]
    fn a_third_lead_with_an_equal_lcm_does_not_chain_the_pair() {
        let leads = [lead(&[2, 1]), lead(&[1, 2]), lead(&[2, 2])];
        assert!(pair_needs_reduction(&leads, 0, 1));
    }
}
