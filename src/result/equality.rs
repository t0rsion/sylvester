//! Parse a saved system and recheck both ideal inclusions.

use std::mem::size_of;

use crate::Polynomial;
use crate::compute::{Budget, ComputeLimits};
use crate::equality::{self, EqualityCheck};
use crate::ideal::{GroebnerBasis, Ideal};
use crate::ring::{Domain, PolynomialRing, PrimeField, RationalMeta, Rationals};

use super::{EnvelopeDomain, EnvelopeError, ResultEnvelope, check, retained_bytes_with_limits};

pub(super) struct Parsed<D: Domain> {
    pub(super) ring: PolynomialRing<D>,
    pub(super) input: Vec<Polynomial<D>>,
    pub(super) basis: Vec<Polynomial<D>>,
    pub(super) held: usize,
    external_bytes: usize,
}

impl<D: Domain> Parsed<D> {
    fn check(
        self,
        meta: D::BasisMeta,
        limits: &ComputeLimits,
    ) -> Result<EqualityCheck<D>, EnvelopeError> {
        let input = Ideal::new(self.ring.clone(), self.input);
        let basis = GroebnerBasis::new(self.ring, self.basis, meta);
        equality::check_basis(
            input,
            std::borrow::Cow::Owned(basis),
            limits,
            self.external_bytes,
        )
        .map_err(EnvelopeError::EqualityCheck)
    }
}

impl ResultEnvelope {
    /// Check exact ideal equality for a saved prime-field basis.
    ///
    /// The check tests the reduced Gröbner basis conditions and both ideal
    /// inclusions under one time and memory budget.
    pub fn check_prime(&self, budget: Budget) -> Result<EqualityCheck<PrimeField>, EnvelopeError> {
        let limits = ComputeLimits::of_budget(&budget);
        self.parse_prime(&limits)?.check((), &limits)
    }

    /// Check the saved input and basis for exact equality over `Q`.
    ///
    /// The record's provenance claim has no effect. The input and basis are
    /// parsed into one rational ring, then checked under one absolute
    /// deadline and a limit on estimated live data. The check counts the
    /// bytes of any attached certificate but does not verify it.
    pub fn check_rational(
        &self,
        budget: Budget,
    ) -> Result<EqualityCheck<Rationals>, EnvelopeError> {
        let limits = ComputeLimits::of_budget(&budget);
        self.parse_rational(&limits)?
            .check(RationalMeta::Checked, &limits)
    }

    pub(super) fn parse_prime(
        &self,
        limits: &ComputeLimits,
    ) -> Result<Parsed<PrimeField>, EnvelopeError> {
        check(limits, 0)?;
        let EnvelopeDomain::PrimeField { modulus } = *self.domain() else {
            return Err(EnvelopeError::Format(
                "exact prime-field equality checks require a prime-field record".into(),
            ));
        };
        self.parse_system(limits, || {
            PolynomialRing::prime_field(modulus, self.variables()).map_err(EnvelopeError::Ring)
        })
    }

    pub(super) fn parse_rational(
        &self,
        limits: &ComputeLimits,
    ) -> Result<Parsed<Rationals>, EnvelopeError> {
        check(limits, 0)?;
        if !matches!(*self.domain(), EnvelopeDomain::Rationals) {
            return Err(EnvelopeError::Format(
                "exact equality checks require a rational record".into(),
            ));
        }
        self.parse_system(limits, || self.rational_ring())
    }

    fn parse_system<D: Domain>(
        &self,
        limits: &ComputeLimits,
        make_ring: impl FnOnce() -> Result<PolynomialRing<D>, EnvelopeError>,
    ) -> Result<Parsed<D>, EnvelopeError> {
        let record_bytes = self.heap_bytes_with_limits(limits)?;
        let ring_bytes = PolynomialRing::<D>::allocation_bytes(self.variables());
        let external_bytes = record_bytes.saturating_add(ring_bytes);
        check(limits, external_bytes)?;
        let ring = make_ring()?;
        let mut held = external_bytes;
        let input = parse_polynomials(&ring, self.input(), limits, &mut held)?;
        let basis = parse_polynomials(&ring, self.basis(), limits, &mut held)?;
        Ok(Parsed {
            ring,
            input,
            basis,
            held,
            external_bytes,
        })
    }

    pub(super) fn rational_ring(&self) -> Result<PolynomialRing<Rationals>, EnvelopeError> {
        PolynomialRing::rationals(self.variables()).map_err(EnvelopeError::Ring)
    }
}

fn parse_polynomials<D: Domain>(
    ring: &PolynomialRing<D>,
    expressions: &[String],
    limits: &ComputeLimits,
    held: &mut usize,
) -> Result<Vec<Polynomial<D>>, EnvelopeError> {
    reserve_polynomial_vec::<D>(expressions.len(), limits, held)?;
    let mut polynomials = Vec::with_capacity(expressions.len());
    for (index, expression) in expressions.iter().enumerate() {
        if index.is_multiple_of(crate::compute::TICK) {
            check(limits, *held)?;
        }
        let parsing = residual_limits(limits, *held)?;
        let polynomial = ring
            .parse_polynomial_with_limits(expression, &parsing)
            .map_err(EnvelopeError::Expression)?;
        *held = held.saturating_add(retained_bytes_with_limits(&polynomial, limits)?);
        check(limits, *held)?;
        polynomials.push(polynomial);
    }
    Ok(polynomials)
}

fn reserve_polynomial_vec<D: Domain>(
    count: usize,
    limits: &ComputeLimits,
    held: &mut usize,
) -> Result<(), EnvelopeError> {
    check(limits, *held)?;
    let allocation = size_of::<Vec<Polynomial<D>>>()
        .saturating_add(size_of::<Polynomial<D>>().saturating_mul(count));
    *held = held.saturating_add(allocation);
    check(limits, *held)
}

pub(super) fn residual_limits(
    limits: &ComputeLimits,
    held: usize,
) -> Result<ComputeLimits, EnvelopeError> {
    limits
        .after_reserving(held)
        .ok_or(EnvelopeError::MemoryLimitExceeded)
}
