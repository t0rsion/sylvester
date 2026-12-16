//! Exact ideal equality checks and cofactor identities over either domain.
//!
//! After checking the candidate and reverse inclusion, the check tracks
//! Buchberger reductions until their leads cover the candidate or all
//! pairs are exhausted. It verifies each forward identity by multiplication.

use std::borrow::Cow;
use std::collections::BinaryHeap;
use std::fmt;
use std::mem::size_of;

use crate::arithmetic::ArithmeticError;
use crate::compute::{ComputeError, ComputeLimits, DEGREE_LIMIT, RunError};
use crate::ideal::{GroebnerBasis, Ideal};
use crate::normal_form::{self, BasisError, DivisionStop};
use crate::poly::{Monomial, Polynomial, Term, heap_exps_bytes};
use crate::ring::{Domain, DomainOps, PolynomialRing};

/// The result of an exact ideal equality check.
///
/// `origins()[j][i]` is the cofactor `h_ji` in
/// `g_j = sum_i h_ji f_i`. The result exists only after the candidate
/// checks, both containments, and every exact multiplication check pass.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct EqualityCheck<D: Domain> {
    input: Ideal<D>,
    basis: GroebnerBasis<D>,
    origins: Vec<Vec<Polynomial<D>>>,
    metrics: EqualityMetrics,
}

impl<D: Domain> EqualityCheck<D> {
    /// Return the exact input ideal associated with this check.
    pub fn input(&self) -> &Ideal<D> {
        &self.input
    }

    /// Return the exact candidate basis associated with this check.
    pub fn basis(&self) -> &GroebnerBasis<D> {
        &self.basis
    }

    /// Take the checked basis and drop the input and cofactor matrix.
    pub fn into_basis(self) -> GroebnerBasis<D> {
        self.basis
    }

    /// Return the exact cofactor matrix in candidate and generator order.
    pub fn origins(&self) -> &[Vec<Polynomial<D>>] {
        &self.origins
    }

    /// Return counters from the exact check.
    pub fn metrics(&self) -> EqualityMetrics {
        self.metrics
    }
}

/// Counters from a successful exact ideal equality check.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct EqualityMetrics {
    /// The number of elements in the tracked Buchberger rows.
    pub raw_basis_elements: usize,
    /// The number of terms in the tracked Buchberger rows.
    pub raw_basis_terms: usize,
    /// Estimated live data immediately before the temporary exact basis is dropped.
    /// A borrowed basis is copied into the result after this point.
    pub final_working_bytes: usize,
}

/// Why an exact ideal equality check stopped or rejected its arguments.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum EqualityCheckError {
    /// A polynomial belongs to another ring.
    RingMismatch,
    /// The candidate is not a reduced Gröbner basis.
    Candidate(BasisError),
    /// A generator has a nonzero remainder by the candidate basis.
    ReverseMembership {
        /// The generator index.
        generator: usize,
    },
    /// A candidate element has a nonzero remainder by the exact input basis.
    ForwardMembership {
        /// The candidate element index.
        basis: usize,
    },
    /// The computed cofactors fail to reconstruct a candidate element.
    ///
    /// This indicates an internal error. It does not refute equality.
    IdentityMismatch {
        /// The candidate element index.
        basis: usize,
    },
    /// A product needs an exponent above `limit`.
    ExponentLimit {
        /// The largest exponent one monomial can hold.
        limit: u32,
    },
    /// The deadline passed.
    Timeout,
    /// The tracked live data passed the memory limit.
    MemoryLimitExceeded,
}

impl fmt::Display for EqualityCheckError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            EqualityCheckError::RingMismatch => f.write_str("a polynomial belongs to another ring"),
            EqualityCheckError::Candidate(error) => {
                write!(f, "the candidate basis failed: {error}")
            }
            EqualityCheckError::ReverseMembership { generator } => {
                write!(f, "generator {generator} is outside the candidate ideal")
            }
            EqualityCheckError::ForwardMembership { basis } => {
                write!(f, "basis element {basis} is outside the input ideal")
            }
            EqualityCheckError::IdentityMismatch { basis } => {
                write!(
                    f,
                    "the computed cofactors do not reconstruct basis element {basis}"
                )
            }
            EqualityCheckError::ExponentLimit { limit } => {
                write!(f, "the equality check reached an exponent above {limit}")
            }
            EqualityCheckError::Timeout => f.write_str("the equality check passed its deadline"),
            EqualityCheckError::MemoryLimitExceeded => {
                f.write_str("the equality check passed its memory limit")
            }
        }
    }
}

impl std::error::Error for EqualityCheckError {}

/// A loaded record transfers its basis. A caller's borrowed basis needs
/// a copy only after the check succeeds.
pub(crate) fn check_basis<D: Domain>(
    input: Ideal<D>,
    basis: Cow<'_, GroebnerBasis<D>>,
    limits: &ComputeLimits,
    external_bytes: usize,
) -> Result<EqualityCheck<D>, EqualityCheckError> {
    check_limits(limits, external_bytes)?;
    if basis.ring() != input.ring() {
        return Err(EqualityCheckError::RingMismatch);
    }
    let basis_bytes = polys_bytes(&basis);
    let held = external_bytes
        .saturating_add(polys_bytes(input.generators()))
        .saturating_add(basis_bytes);
    let proof = check_identities(
        input.ring(),
        input.generators(),
        &basis,
        limits,
        held,
        Retain::Forward,
    )?;
    let mut result_bytes = held.saturating_add(origins_vec_bytes(&proof.forward));
    if matches!(basis, Cow::Borrowed(_)) {
        result_bytes = result_bytes.saturating_add(basis_bytes);
    }
    check_limits(limits, result_bytes)?;
    let result = EqualityCheck {
        input,
        basis: basis.into_owned(),
        origins: proof.forward,
        metrics: proof.metrics,
    };
    check_limits(limits, result_bytes)?;
    Ok(result)
}

pub(crate) enum Retain {
    Forward,
    Both,
}

pub(crate) struct Identities<D: Domain> {
    pub(crate) forward: Vec<Origin<D>>,
    pub(crate) reverse: Vec<Origin<D>>,
    metrics: EqualityMetrics,
}

impl<D: Domain> Identities<D> {
    pub(crate) fn bytes(&self) -> usize {
        origins_vec_bytes(&self.forward).saturating_add(origins_vec_bytes(&self.reverse))
    }
}

/// Check both inclusions. Only Lean export keeps the quotients of the
/// input by the basis, which can be much larger than their remainders.
pub(crate) fn check_identities<D: Domain>(
    ring: &PolynomialRing<D>,
    generators: &[Polynomial<D>],
    basis: &[Polynomial<D>],
    limits: &ComputeLimits,
    held: usize,
    retain: Retain,
) -> Result<Identities<D>, EqualityCheckError> {
    normal_form::check_retained_basis(ring, basis, limits, held).map_err(map_candidate_error)?;
    let local = residual_limits(limits, held)?;
    let reverse = check_reverse_inclusion(generators, basis, &local, retain)?;
    let held = held.saturating_add(if reverse.is_empty() {
        0
    } else {
        origins_vec_bytes(&reverse)
    });
    let local = residual_limits(limits, held)?;
    let (raw, origins) = tracked_basis(ring, generators, basis, &local)?;
    let raw_bytes = polys_vec_bytes(&raw).saturating_add(origins_vec_bytes(&origins));
    let forward = forward_origins(basis, &raw, &origins, generators, &local, raw_bytes)?;
    let working = held
        .saturating_add(raw_bytes)
        .saturating_add(origins_vec_bytes(&forward));
    check_limits(limits, working)?;
    let metrics = EqualityMetrics {
        raw_basis_elements: raw.len(),
        raw_basis_terms: raw.iter().map(|poly| poly.terms.len()).sum(),
        final_working_bytes: working,
    };
    Ok(Identities {
        forward,
        reverse,
        metrics,
    })
}

pub(crate) fn check_reverse_inclusion<D: Domain>(
    generators: &[Polynomial<D>],
    candidate: &[Polynomial<D>],
    limits: &ComputeLimits,
    retain: Retain,
) -> Result<Vec<Origin<D>>, EqualityCheckError> {
    let mut rows = Vec::new();
    if matches!(retain, Retain::Both) {
        check_limits(
            limits,
            generators.len().saturating_mul(size_of::<Origin<D>>()),
        )?;
        rows.reserve_exact(generators.len());
    }
    let mut held = origins_vec_bytes(&rows);
    for (index, generator) in generators.iter().enumerate() {
        let remainder = match retain {
            Retain::Forward => normal_form::remainder_with_limits(candidate, generator, limits, 0)
                .map_err(map_division_error)?,
            Retain::Both => {
                let (quotients, remainder) =
                    divide_with_quotients(generator, candidate, limits, held)?.into_parts();
                held = held.saturating_add(polys_vec_bytes(&quotients));
                rows.push(quotients);
                remainder
            }
        };
        if !remainder.is_zero() {
            return Err(EqualityCheckError::ReverseMembership { generator: index });
        }
    }
    Ok(rows)
}

type Origin<D> = Vec<Polynomial<D>>;

struct TrackedState<'a, D: Domain> {
    ring: &'a PolynomialRing<D>,
    generators: &'a [Polynomial<D>],
    limits: &'a ComputeLimits,
    basis: Vec<Polynomial<D>>,
    origins: Vec<Origin<D>>,
    pairs: BinaryHeap<std::cmp::Reverse<Pair>>,
    /// The basis and its origins grow only by appending a row.
    payload: usize,
}

impl<D: Domain> TrackedState<'_, D> {
    fn covers(&self, lead: &Monomial, from: usize) -> Result<bool, EqualityCheckError> {
        for (i, poly) in self.basis[from..].iter().enumerate() {
            if let Some(stop) = self.limits.stop_every(i) {
                return Err(map_run_error(stop));
            }
            if leading_monomial(poly).divides(lead) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    fn bytes(&self) -> usize {
        self.payload
            .saturating_add(
                self.basis
                    .capacity()
                    .saturating_mul(size_of::<Polynomial<D>>()),
            )
            .saturating_add(
                self.origins
                    .capacity()
                    .saturating_mul(size_of::<Origin<D>>()),
            )
            .saturating_add(self.pairs.capacity().saturating_mul(size_of::<Pair>()))
    }
}

type TrackedBasis<D> = (Vec<Polynomial<D>>, Vec<Origin<D>>);

fn tracked_basis<D: Domain>(
    ring: &PolynomialRing<D>,
    generators: &[Polynomial<D>],
    candidate: &[Polynomial<D>],
    limits: &ComputeLimits,
) -> Result<TrackedBasis<D>, EqualityCheckError> {
    let mut state = TrackedState {
        ring,
        generators,
        limits,
        basis: Vec::new(),
        origins: Vec::new(),
        pairs: BinaryHeap::new(),
        payload: size_of::<Origin<D>>() + size_of::<Vec<Origin<D>>>(),
    };
    let mut pending = 0..generators.len();
    // Reverse inclusion puts every raw element in the candidate ideal.
    // Once the raw leads cover the candidate leads, any nonzero remainder
    // in that ideal would still admit a reduction. No more pairs are needed.
    let mut queued = 0;
    for target in candidate {
        let lead = leading_monomial(target);
        let mut scanned = 0;
        while !state.covers(lead, scanned)? {
            // Pair reductions can append a row but never change an earlier lead.
            scanned = state.basis.len();
            if let Some(index) = pending.next() {
                append_generator(&mut state, index)?;
                continue;
            }
            while queued < state.basis.len() {
                add_pairs(&mut state, queued)?;
                queued += 1;
            }
            let Some(std::cmp::Reverse(pair)) = state.pairs.pop() else {
                return Ok((state.basis, state.origins));
            };
            append_pair(&mut state, pair)?;
        }
    }
    debug_assert_eq!(
        state.bytes(),
        polys_vec_bytes(&state.basis)
            + origins_vec_bytes(&state.origins)
            + state.pairs.capacity() * size_of::<Pair>()
    );
    Ok((state.basis, state.origins))
}

fn append_generator<D: Domain>(
    state: &mut TrackedState<'_, D>,
    index: usize,
) -> Result<(), EqualityCheckError> {
    check_limits(state.limits, state.bytes())?;
    let generator = &state.generators[index];
    let Some(lead) = generator.lc() else {
        return Ok(());
    };
    let held = state.bytes();
    let (monic, inverse) = monic_with_inverse(generator, lead, state.limits, held)?;
    let origin = generator_origin(
        state,
        index,
        inverse.unwrap_or_else(|| state.ring.ops().one()),
        held.saturating_add(monic.retained_bytes()),
    )?;
    append_element(state, monic, origin)
}

fn append_pair<D: Domain>(
    state: &mut TrackedState<'_, D>,
    pair: Pair,
) -> Result<(), EqualityCheckError> {
    let held = state.bytes();
    let limits = state.limits;
    let left = &state.basis[pair.left];
    let right = &state.basis[pair.right];
    let ops = state.ring.ops();
    check_limits(
        limits,
        held.saturating_add(normal_form::s_polynomial_bound(left, right, ops)),
    )?;
    let s =
        left.s_polynomial_checked(right, ops)
            .map_err(|_| EqualityCheckError::ExponentLimit {
                limit: DEGREE_LIMIT,
            })?;
    let live = held.saturating_add(s.retained_bytes());
    let (mut weights, remainder) =
        divide_with_quotients(&s, &state.basis, limits, live)?.into_parts();
    drop(s);
    let Some(lead) = remainder.lc() else {
        return Ok(());
    };

    // For monic divisors the remainder is u*g_left - v*g_right - sum(q_i*g_i).
    // Only nonzero remainders enter the basis and need origin cofactors.
    let held = held.saturating_add(remainder.retained_bytes());
    remainder_weights(&mut weights, &state.basis, pair, limits, held)?;
    let mut origin = combine_quotients(
        &weights,
        &state.origins,
        state.ring,
        state.generators.len(),
        limits,
        held.saturating_add(polys_vec_bytes(&weights)),
    )?;
    drop(weights);
    let (monic, inverse) = monic_with_inverse(
        &remainder,
        lead,
        limits,
        held.saturating_add(polys_vec_bytes(&origin)),
    )?;
    if let Some(inverse) = inverse {
        scale_origin(
            &mut origin,
            &inverse,
            limits,
            held.saturating_add(monic.retained_bytes()),
        )?;
    }
    drop(remainder);
    append_element(state, monic, origin)
}

fn remainder_weights<D: Domain>(
    weights: &mut Vec<Polynomial<D>>,
    basis: &[Polynomial<D>],
    pair: Pair,
    limits: &ComputeLimits,
    held: usize,
) -> Result<(), EqualityCheckError> {
    let ring = basis[pair.left].ring();
    let ops = ring.ops();
    for (index, weight) in weights.iter_mut().enumerate() {
        if let Some(stop) = limits.stop_every(index) {
            return Err(map_run_error(stop));
        }
        for (i, term) in weight.terms.iter_mut().enumerate() {
            if let Some(stop) = limits.stop_every(i) {
                return Err(map_run_error(stop));
            }
            term.coeff = ops.neg(&term.coeff);
        }
    }
    let left = leading_monomial(&basis[pair.left]);
    let right = leading_monomial(&basis[pair.right]);
    let spilled = heap_exps_bytes(ring.nvars());
    let temporary = held
        .saturating_add(spilled.saturating_mul(2))
        .saturating_add(ring.ops().heap_bytes(&ring.ops().one()));
    check_limits(limits, temporary.saturating_add(polys_vec_bytes(weights)))?;
    let lcm = left.lcm(right);
    let one = ops.one();
    for (index, divisor, coeff) in [(pair.right, right, ops.neg(&one)), (pair.left, left, one)] {
        let bytes = temporary.saturating_add(polys_vec_bytes(weights));
        let terms = &mut weights[index].terms;
        reserve_vec_slot(terms, bytes, limits)?;
        let mono = lcm.quotient(divisor).expect("both leads divide their lcm");
        // All reductions start strictly below the cancelled lcm.
        debug_assert!(terms.last().is_none_or(|last| last.mono < mono));
        terms.push(Term { mono, coeff });
    }
    Ok(())
}

fn append_element<D: Domain>(
    state: &mut TrackedState<'_, D>,
    polynomial: Polynomial<D>,
    origin: Origin<D>,
) -> Result<(), EqualityCheckError> {
    state.payload = state
        .payload
        .saturating_add(polynomial.retained_bytes())
        .saturating_add(polys_vec_bytes(&origin));
    let held = state.bytes();
    reserve_vec_slot(&mut state.basis, held, state.limits)?;
    let held = state.bytes();
    reserve_vec_slot(&mut state.origins, held, state.limits)?;
    state.basis.push(polynomial);
    state.origins.push(origin);
    check_limits(state.limits, state.bytes())
}

fn generator_origin<D: Domain>(
    state: &TrackedState<'_, D>,
    index: usize,
    coeff: D::Coeff,
    held: usize,
) -> Result<Origin<D>, EqualityCheckError> {
    let ring = state.ring;
    let count = state.generators.len();
    let bytes = size_of::<Origin<D>>()
        .saturating_add(size_of::<Polynomial<D>>().saturating_mul(count))
        .saturating_add(size_of::<Term<D>>())
        .saturating_add(heap_exps_bytes(ring.nvars()))
        .saturating_add(ring.ops().heap_bytes(&coeff));
    check_limits(state.limits, held.saturating_add(bytes))?;
    let mut origin = vec![ring.zero(); count];
    let term = Term {
        coeff,
        mono: Monomial::one(ring.nvars()),
    };
    origin[index] = Polynomial::from_sorted_terms(ring.clone(), vec![term]);
    Ok(origin)
}

#[derive(Clone, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct Pair {
    degree: u32,
    left: usize,
    right: usize,
}

fn add_pairs<D: Domain>(
    state: &mut TrackedState<'_, D>,
    index: usize,
) -> Result<(), EqualityCheckError> {
    for other in 0..index {
        // A processed nonzero remainder joins the basis. Thus each
        // processed pair has a representation below its lcm even when
        // division needed a new row.
        let Some(degree) = normal_form::pair_degree(&state.basis, other, index, state.limits)
            .map_err(map_division_error)?
        else {
            continue;
        };
        if state.pairs.len() == state.pairs.capacity() {
            let growth = state.pairs.len().max(1);
            let bytes = growth.saturating_mul(size_of::<Pair>());
            check_limits(state.limits, state.bytes().saturating_add(bytes))?;
            state
                .pairs
                .try_reserve_exact(growth)
                .map_err(|_| EqualityCheckError::MemoryLimitExceeded)?;
            check_limits(state.limits, state.bytes())?;
        }
        state.pairs.push(std::cmp::Reverse(Pair {
            degree,
            left: other,
            right: index,
        }));
    }
    Ok(())
}

fn forward_origins<D: Domain>(
    candidate: &[Polynomial<D>],
    raw: &[Polynomial<D>],
    raw_origins: &[Origin<D>],
    generators: &[Polynomial<D>],
    limits: &ComputeLimits,
    held: usize,
) -> Result<Vec<Origin<D>>, EqualityCheckError> {
    let out_slots = size_of::<Vec<Origin<D>>>()
        .saturating_add(size_of::<Origin<D>>().saturating_mul(candidate.len()));
    check_limits(limits, held.saturating_add(out_slots))?;
    let mut out = Vec::with_capacity(candidate.len());
    let mut out_held = held.saturating_add(origins_vec_bytes(&out));
    for (index, target) in candidate.iter().enumerate() {
        check_limits(limits, out_held)?;
        let (quotients, remainder) =
            divide_with_quotients(target, raw, limits, out_held)?.into_parts();
        let division_held = out_held
            .saturating_add(polys_vec_bytes(&quotients))
            .saturating_add(remainder.retained_bytes());
        if !remainder.is_zero() {
            return Err(EqualityCheckError::ForwardMembership { basis: index });
        }
        let identity = combine_quotients(
            &quotients,
            raw_origins,
            target.ring(),
            generators.len(),
            limits,
            division_held,
        )?;
        drop(quotients);
        drop(remainder);
        out_held = out_held.saturating_add(polys_vec_bytes(&identity));
        if !identity_holds(&identity, target, generators, limits, out_held)? {
            return Err(EqualityCheckError::IdentityMismatch { basis: index });
        }
        check_limits(limits, out_held)?;
        out.push(identity);
    }
    Ok(out)
}

/// The caller has already charged the dividend.
pub(crate) fn divide_with_quotients<D: Domain>(
    target: &Polynomial<D>,
    basis: &[Polynomial<D>],
    limits: &ComputeLimits,
    held: usize,
) -> Result<normal_form::DivisionResult<D>, EqualityCheckError> {
    let live = held.saturating_add(size_of::<Origin<D>>());
    normal_form::divide_with_limits(basis, target, limits, live).map_err(map_division_error)
}

fn combine_quotients<D: Domain>(
    quotients: &[Polynomial<D>],
    raw_origins: &[Origin<D>],
    ring: &PolynomialRing<D>,
    count: usize,
    limits: &ComputeLimits,
    held: usize,
) -> Result<Origin<D>, EqualityCheckError> {
    let slots =
        size_of::<Origin<D>>().saturating_add(size_of::<Polynomial<D>>().saturating_mul(count));
    check_limits(limits, held.saturating_add(slots))?;
    let mut result = vec![ring.zero(); count];
    let mut live = held.saturating_add(polys_vec_bytes(&result));
    for (quotient, origin) in quotients.iter().zip(raw_origins) {
        check_limits(limits, live)?;
        if quotient.is_zero() {
            continue;
        }
        for (slot, cofactor) in result.iter_mut().zip(origin) {
            accumulate(slot, quotient, cofactor, limits, &mut live)?;
        }
    }
    debug_assert_eq!(live, held.saturating_add(polys_vec_bytes(&result)));
    Ok(result)
}

fn identity_holds<D: Domain>(
    identity: &Origin<D>,
    target: &Polynomial<D>,
    generators: &[Polynomial<D>],
    limits: &ComputeLimits,
    mut held: usize,
) -> Result<bool, EqualityCheckError> {
    let mut sum = target.ring().zero();
    for (cofactor, generator) in identity.iter().zip(generators) {
        accumulate(&mut sum, cofactor, generator, limits, &mut held)?;
    }
    Ok(sum == *target)
}

fn accumulate<D: Domain>(
    sum: &mut Polynomial<D>,
    left: &Polynomial<D>,
    right: &Polynomial<D>,
    limits: &ComputeLimits,
    live: &mut usize,
) -> Result<(), EqualityCheckError> {
    check_limits(limits, *live)?;
    if left.is_zero() || right.is_zero() {
        return Ok(());
    }
    let local = residual_limits(limits, *live)?;
    let product = left.try_mul_with_limits(right, &local)?;
    let old = sum.retained_bytes();
    *sum = if sum.is_zero() {
        product
    } else {
        let local = residual_limits(limits, live.saturating_add(product.retained_bytes()))?;
        sum.try_add_with_limits(&product, &local)?
    };
    *live = live
        .saturating_sub(old)
        .saturating_add(sum.retained_bytes());
    check_limits(limits, *live)
}

fn monic_with_inverse<D: Domain>(
    poly: &Polynomial<D>,
    leading_coefficient: &D::Coeff,
    limits: &ComputeLimits,
    held: usize,
) -> Result<(Polynomial<D>, Option<D::Coeff>), EqualityCheckError> {
    if poly.ring().ops().is_one(leading_coefficient) {
        check_limits(limits, held.saturating_add(poly.retained_bytes()))?;
        return Ok((poly.clone(), None));
    }
    let inverse = reciprocal(poly, leading_coefficient, limits, held)?;
    let inverse_bytes = poly.ring().ops().heap_bytes(&inverse);
    let monic = scale_poly(poly, &inverse, limits, held.saturating_add(inverse_bytes))?;
    Ok((monic, Some(inverse)))
}

fn reciprocal<D: Domain>(
    poly: &Polynomial<D>,
    coefficient: &D::Coeff,
    limits: &ComputeLimits,
    held: usize,
) -> Result<D::Coeff, EqualityCheckError> {
    let bytes = poly.ring().ops().heap_bytes(coefficient);
    check_limits(limits, held.saturating_add(bytes))?;
    let inverse = poly.ring().ops().inv(coefficient);
    check_limits(
        limits,
        held.saturating_add(bytes)
            .saturating_add(poly.ring().ops().heap_bytes(&inverse)),
    )?;
    Ok(inverse)
}

fn scale_origin<D: Domain>(
    origin: &mut Origin<D>,
    coefficient: &D::Coeff,
    limits: &ComputeLimits,
    held: usize,
) -> Result<(), EqualityCheckError> {
    let mut live = held.saturating_add(polys_vec_bytes(origin));
    for slot in origin.iter_mut() {
        if slot.is_zero() {
            continue;
        }
        let old = slot.retained_bytes();
        let row_held = live.saturating_add(slot.ring().ops().heap_bytes(coefficient));
        *slot = scale_poly(slot, coefficient, limits, row_held)?;
        live = live
            .saturating_sub(old)
            .saturating_add(slot.retained_bytes());
    }
    debug_assert_eq!(live, held.saturating_add(polys_vec_bytes(origin)));
    Ok(())
}

fn scale_poly<D: Domain>(
    poly: &Polynomial<D>,
    coefficient: &D::Coeff,
    limits: &ComputeLimits,
    held: usize,
) -> Result<Polynomial<D>, EqualityCheckError> {
    let coefficient_bytes = poly.ring().ops().heap_bytes(coefficient);
    check_limits(limits, held.saturating_add(coefficient_bytes))?;
    let local = residual_limits(limits, held)?;
    poly.scale_by_nonzero(coefficient, &local)
        .map_err(EqualityCheckError::from)
}

fn leading_monomial<D: Domain>(poly: &Polynomial<D>) -> &Monomial {
    &poly
        .terms
        .last()
        .expect("the basis element is nonzero")
        .mono
}

fn map_division_error(error: DivisionStop) -> EqualityCheckError {
    match error {
        DivisionStop::ExponentLimit => EqualityCheckError::ExponentLimit {
            limit: DEGREE_LIMIT,
        },
        DivisionStop::Run(RunError::Compute(ComputeError::MemoryLimitExceeded)) => {
            EqualityCheckError::MemoryLimitExceeded
        }
        DivisionStop::Run(_) => EqualityCheckError::Timeout,
    }
}

fn map_candidate_error(error: BasisError) -> EqualityCheckError {
    match error {
        BasisError::RingMismatch => EqualityCheckError::RingMismatch,
        BasisError::ExponentLimit { limit } => EqualityCheckError::ExponentLimit { limit },
        BasisError::Timeout => EqualityCheckError::Timeout,
        BasisError::MemoryLimitExceeded => EqualityCheckError::MemoryLimitExceeded,
        error => EqualityCheckError::Candidate(error),
    }
}

impl From<ArithmeticError> for EqualityCheckError {
    fn from(error: ArithmeticError) -> Self {
        match error {
            ArithmeticError::RingMismatch | ArithmeticError::CoefficientConversion(_) => {
                EqualityCheckError::RingMismatch
            }
            ArithmeticError::ExponentLimit { limit } => EqualityCheckError::ExponentLimit { limit },
            ArithmeticError::Timeout => EqualityCheckError::Timeout,
            ArithmeticError::MemoryLimitExceeded => EqualityCheckError::MemoryLimitExceeded,
        }
    }
}

fn polys_bytes<D: Domain>(polys: &[Polynomial<D>]) -> usize {
    polys_bytes_with_capacity(polys, polys.len())
}

pub(crate) fn polys_vec_bytes<D: Domain>(polys: &Vec<Polynomial<D>>) -> usize {
    polys_bytes_with_capacity(polys, polys.capacity())
}

fn polys_bytes_with_capacity<D: Domain>(polys: &[Polynomial<D>], capacity: usize) -> usize {
    size_of::<Vec<Polynomial<D>>>().saturating_add(crate::poly::polynomial_bytes(polys, capacity))
}

fn origins_vec_bytes<D: Domain>(origins: &Vec<Origin<D>>) -> usize {
    origins_bytes_with_capacity(origins, origins.capacity())
}

fn origins_bytes_with_capacity<D: Domain>(origins: &[Origin<D>], capacity: usize) -> usize {
    size_of::<Vec<Origin<D>>>()
        .saturating_add(size_of::<Origin<D>>().saturating_mul(capacity))
        .saturating_add(
            origins
                .iter()
                .map(polys_vec_bytes)
                .fold(0, usize::saturating_add),
        )
}

fn reserve_vec_slot<T>(
    values: &mut Vec<T>,
    held: usize,
    limits: &ComputeLimits,
) -> Result<(), EqualityCheckError> {
    if values.len() == values.capacity() {
        let growth = values.len().max(1);
        check_limits(
            limits,
            held.saturating_add(size_of::<T>().saturating_mul(growth)),
        )?;
        values
            .try_reserve_exact(growth)
            .map_err(|_| EqualityCheckError::MemoryLimitExceeded)?;
        let bytes = size_of::<T>().saturating_mul(values.capacity() - values.len());
        check_limits(limits, held.saturating_add(bytes))?;
    }
    Ok(())
}

fn check_limits(limits: &ComputeLimits, bytes: usize) -> Result<(), EqualityCheckError> {
    if let Some(stop) = limits.stop() {
        return Err(map_run_error(stop));
    }
    if limits.memory.is_some_and(|limit| bytes > limit) {
        return Err(EqualityCheckError::MemoryLimitExceeded);
    }
    Ok(())
}

fn residual_limits(
    limits: &ComputeLimits,
    external_bytes: usize,
) -> Result<ComputeLimits, EqualityCheckError> {
    limits
        .after_reserving(external_bytes)
        .ok_or(EqualityCheckError::MemoryLimitExceeded)
}

fn map_run_error(error: RunError) -> EqualityCheckError {
    match error.reported() {
        ComputeError::MemoryLimitExceeded => EqualityCheckError::MemoryLimitExceeded,
        _ => EqualityCheckError::Timeout,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reverse_inclusion_only_needs_room_for_the_working_copy() {
        let ring = PolynomialRing::prime_field(7, ["x"]).unwrap();
        let input = [ring.generator(0).unwrap()];
        let bytes = input[0].retained_bytes();
        let run = |memory| {
            let limits = ComputeLimits {
                memory: Some(memory),
                ..ComputeLimits::default()
            };
            check_reverse_inclusion(&input, &input, &limits, Retain::Forward)
        };
        assert!(run(bytes).unwrap().is_empty());
        assert_eq!(run(bytes - 1), Err(EqualityCheckError::MemoryLimitExceeded));
    }

    #[test]
    fn inconsistent_cofactors_do_not_refute_ideal_membership() {
        let ring = PolynomialRing::rationals(["x"]).unwrap();
        let input = [ring.one()];
        let wrong = [vec![ring.zero()]];
        let limits = ComputeLimits::default();
        assert_eq!(
            forward_origins(&input, &input, &wrong, &input, &limits, 0),
            Err(EqualityCheckError::IdentityMismatch { basis: 0 }),
        );
    }
}
