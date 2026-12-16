//! Convert both ordered lists from accepted verifier data to engine types.

use crate::compute::{self, Budget, ComputeError, ComputeLimits, RunError};
use crate::ideal::{GroebnerBasis, Ideal};
use crate::normal_form::BasisError;
use crate::poly::{Polynomial, Term, heap_exps_bytes};
use crate::rational_certify;
use crate::ring::{Domain, PolynomialRing, PrimeField, RationalMeta, Rationals};
use crate::verify::{self, VerifiedGb, VerifiedRationalGb};

impl PolynomialRing<PrimeField> {
    /// Import the ordered input and reduced basis of an accepted certificate.
    ///
    /// The modulus and variable count must match. The ring names the
    /// variables by position. The verifier already checked the basis and
    /// ideal equality. The budget covers the two lists and their conversion.
    pub fn import_verified(
        &self,
        verified: &VerifiedGb,
        budget: Budget,
    ) -> Result<(Ideal, GroebnerBasis), BasisError> {
        if self.nvars() != verified.nvars() || self.modulus() != verified.modulus() {
            return Err(BasisError::RingMismatch);
        }
        let term = term_bytes::<PrimeField, verify::Term>(self.nvars());
        import(
            self,
            [verified.input(), verified.basis()],
            (),
            budget,
            |poly, _| Ok(term.saturating_mul(poly.terms().len())),
            compute::decode_verified,
        )
    }
}

impl PolynomialRing<Rationals> {
    /// Import the ordered input and reduced basis of an accepted v3 certificate.
    ///
    /// The variable count must match. The ring names the variables by
    /// position. The verified basis has no modular lift record. The budget
    /// covers the two lists and their conversion.
    pub fn import_verified(
        &self,
        verified: &VerifiedRationalGb,
        budget: Budget,
    ) -> Result<(Ideal<Rationals>, GroebnerBasis<Rationals>), BasisError> {
        if self.nvars() != verified.nvars() {
            return Err(BasisError::RingMismatch);
        }
        let term = term_bytes::<Rationals, verify::RationalTerm>(self.nvars());
        import(
            self,
            [verified.input(), verified.basis()],
            RationalMeta::Checked,
            budget,
            |poly, limits| {
                let bytes = rational_certify::coefficient_bytes(poly, limits)?;
                Ok(term
                    .saturating_mul(poly.terms().len())
                    .saturating_add(2usize.saturating_mul(bytes)))
            },
            rational_certify::decode_verified,
        )
    }
}

fn term_bytes<D: Domain, V>(nvars: usize) -> usize {
    size_of::<V>()
        + nvars * size_of::<verify::Exp>()
        + size_of::<Term<D>>()
        + heap_exps_bytes(nvars)
}

fn import<D: Domain, V>(
    ring: &PolynomialRing<D>,
    [input, basis]: [&[V]; 2],
    meta: D::BasisMeta,
    budget: Budget,
    payload: impl Fn(&V, &ComputeLimits) -> Result<usize, RunError>,
    decode: impl Fn(&PolynomialRing<D>, &V, &ComputeLimits) -> Result<Polynomial<D>, RunError>,
) -> Result<(Ideal<D>, GroebnerBasis<D>), BasisError> {
    let limits = ComputeLimits::of_budget(&budget);
    poll(&limits, 0)?;
    if let Some(limit) = limits.memory {
        check_space(ring, [input, basis], &limits, limit, payload)?;
    }
    let read = |polys: &[V]| -> Result<_, BasisError> {
        let mut values = Vec::with_capacity(polys.len());
        for (index, poly) in polys.iter().enumerate() {
            // An empty polynomial has no term on which to poll.
            poll(&limits, index)?;
            values.push(decode(ring, poly, &limits).map_err(import_error)?);
        }
        Ok(values)
    };
    let generators = read(input)?;
    let polynomials = read(basis)?;
    poll(&limits, 0)?;
    Ok((
        Ideal::new(ring.clone(), generators),
        GroebnerBasis::new(ring.clone(), polynomials, meta),
    ))
}

fn check_space<D: Domain, V>(
    ring: &PolynomialRing<D>,
    [input, basis]: [&[V]; 2],
    limits: &ComputeLimits,
    limit: usize,
    payload: impl Fn(&V, &ComputeLimits) -> Result<usize, RunError>,
) -> Result<(), BasisError> {
    let count = input.len().saturating_add(basis.len());
    // The input ideal shares its generator vector through an Arc.
    let headers = PolynomialRing::<D>::allocation_bytes(ring.variables())
        + size_of::<Ideal<D>>()
        + size_of::<GroebnerBasis<D>>()
        + size_of::<Vec<Polynomial<D>>>()
        + 2 * size_of::<usize>();
    let lists = count.saturating_mul(size_of::<V>() + size_of::<Polynomial<D>>());
    let mut space = limit
        .checked_sub(headers.saturating_add(lists))
        .ok_or(BasisError::MemoryLimitExceeded)?;
    for (index, poly) in input.iter().chain(basis).enumerate() {
        poll(limits, index)?;
        let bytes = payload(poly, limits).map_err(import_error)?;
        space = space
            .checked_sub(bytes)
            .ok_or(BasisError::MemoryLimitExceeded)?;
    }
    Ok(())
}

fn poll(limits: &ComputeLimits, index: usize) -> Result<(), BasisError> {
    match limits.stop_every(index) {
        Some(stop) => Err(import_error(stop)),
        None => Ok(()),
    }
}

fn import_error(stop: RunError) -> BasisError {
    match stop.reported() {
        ComputeError::ExponentLimit { limit } => BasisError::ExponentLimit { limit },
        ComputeError::MemoryLimitExceeded => BasisError::MemoryLimitExceeded,
        _ => BasisError::Timeout,
    }
}
