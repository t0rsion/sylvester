//! Match a saved record against independently accepted certificate data.

use std::sync::Arc;

use crate::compute::{Budget, ComputeLimits, verifier_limits};
use crate::rational_certify::same_poly as same_rational_poly;
use crate::ring::{PolynomialRing, PrimeField, Rationals};
use crate::verify::{self, Limits, VerifiedGb, VerifiedRationalGb};

use super::{EnvelopeDomain, EnvelopeError, ResultEnvelope, check};

impl ResultEnvelope {
    /// Verify the certificate and match its ring, input, and basis to this record.
    ///
    /// The saved provenance claim has no effect. Both verifier caps and the
    /// call's budget apply. If both limits supply cancellation flags, they
    /// must share the same flag. Variable names label the certificate's
    /// ordered variables; certificates store their count, not their names.
    pub fn verify_prime(&self, caps: &Limits, budget: Budget) -> Result<VerifiedGb, EnvelopeError> {
        let limits = ComputeLimits::of_budget(&budget);
        self.verify_prime_with_limits(caps, &limits)
    }

    pub(super) fn verify_prime_with_limits(
        &self,
        caps: &Limits,
        limits: &ComputeLimits,
    ) -> Result<VerifiedGb, EnvelopeError> {
        let held = self.heap_bytes_with_limits(limits)?.saturating_mul(2);
        check(limits, held)?;
        self.check_header()?;
        let ring = self.prime_ring()?;
        let bytes = self.certificate_bytes()?;
        let caps = combined_caps(caps, limits, bytes.len(), held, ring.nvars())?;
        let verified =
            verify::verify_with_limits(bytes, &caps).map_err(EnvelopeError::Verification)?;
        self.match_verified(&ring, &verified, limits, held)?;
        caps.check_deadline().map_err(EnvelopeError::Verification)?;
        Ok(verified)
    }

    /// Verify the `sylv-gb-cert-v3` certificate and match its ring, input,
    /// and basis to this record.
    ///
    /// The saved provenance claim has no effect. Acceptance establishes the
    /// statement of `docs/certificate-v3.md` for the certificate's own input
    /// list, and the match shows that this record's input and basis are
    /// those lists, term by term. Both verifier caps and the call's budget
    /// apply, as in [`ResultEnvelope::verify_prime`]. Variable names label
    /// the certificate's ordered variables.
    pub fn verify_rational(
        &self,
        caps: &Limits,
        budget: Budget,
    ) -> Result<VerifiedRationalGb, EnvelopeError> {
        let limits = ComputeLimits::of_budget(&budget);
        self.verify_rational_with_limits(caps, &limits)
    }

    pub(super) fn verify_rational_with_limits(
        &self,
        caps: &Limits,
        limits: &ComputeLimits,
    ) -> Result<VerifiedRationalGb, EnvelopeError> {
        // The verifier widens the ring by one variable for affine input.
        self.verify_rational_wide(caps, limits, 1)
    }

    /// Verify with `extra` variables added to the ring width that prices
    /// the verifier caps. Certification prices kind 0 at zero.
    pub(super) fn verify_rational_wide(
        &self,
        caps: &Limits,
        limits: &ComputeLimits,
        extra: usize,
    ) -> Result<VerifiedRationalGb, EnvelopeError> {
        let held = self.heap_bytes_with_limits(limits)?.saturating_mul(2);
        check(limits, held)?;
        self.check_header()?;
        let ring = self.checked_rational_ring()?;
        let bytes = self.certificate_bytes()?;
        let caps = combined_caps(caps, limits, bytes.len(), held, ring.nvars() + extra)?;
        let verified = verify::verify_rational_with_limits(bytes, &caps)
            .map_err(EnvelopeError::Verification)?;
        self.match_verified_rational(&ring, &verified, limits, held)?;
        caps.check_deadline().map_err(EnvelopeError::Verification)?;
        Ok(verified)
    }

    fn checked_rational_ring(&self) -> Result<PolynomialRing<Rationals>, EnvelopeError> {
        if !matches!(self.domain, EnvelopeDomain::Rationals) {
            return Err(EnvelopeError::Format(
                "a rational certificate needs a rational record".into(),
            ));
        }
        self.rational_ring()
    }

    fn match_verified_rational(
        &self,
        ring: &PolynomialRing<Rationals>,
        verified: &VerifiedRationalGb,
        limits: &ComputeLimits,
        held: usize,
    ) -> Result<(), EnvelopeError> {
        if ring.nvars() != verified.nvars() {
            return Err(EnvelopeError::CertificateMismatch);
        }
        let held = held.saturating_add(verified_rational_bytes(verified, limits)?);
        check(limits, held)?;
        let mut parsing = limits.clone();
        parsing.memory = parsing.memory.map(|cap| cap.saturating_sub(held));
        match_rational_polynomials(ring, &self.input, verified.input(), &parsing)?;
        match_rational_polynomials(ring, &self.basis, verified.basis(), &parsing)?;
        check(limits, held)
    }

    fn certificate_bytes(&self) -> Result<&[u8], EnvelopeError> {
        self.certificate()
            .ok_or_else(|| EnvelopeError::Format("the record has no certificate".into()))
    }

    fn prime_ring(&self) -> Result<PolynomialRing, EnvelopeError> {
        match self.domain {
            EnvelopeDomain::PrimeField { modulus } => {
                PolynomialRing::prime_field(modulus, &self.variables).map_err(EnvelopeError::Ring)
            }
            EnvelopeDomain::Rationals => Err(EnvelopeError::Format(
                "a rational record has no prime-field certificate. Use verify_rational".into(),
            )),
        }
    }

    fn match_verified(
        &self,
        ring: &PolynomialRing,
        verified: &VerifiedGb,
        limits: &ComputeLimits,
        held: usize,
    ) -> Result<(), EnvelopeError> {
        if ring.modulus() != verified.modulus() || ring.nvars() != verified.nvars() {
            return Err(EnvelopeError::CertificateMismatch);
        }
        let held = held.saturating_add(verified_bytes_with_limits(verified, limits)?);
        check(limits, held)?;
        let mut parsing = limits.clone();
        parsing.memory = parsing.memory.map(|cap| cap.saturating_sub(held));
        match_polynomials(ring, &self.input, verified.input(), &parsing)?;
        match_polynomials(ring, &self.basis, verified.basis(), &parsing)?;
        check(limits, held)
    }
}

fn match_polynomials(
    ring: &PolynomialRing,
    expressions: &[String],
    accepted: &[verify::Poly],
    limits: &ComputeLimits,
) -> Result<(), EnvelopeError> {
    check(limits, 0)?;
    if expressions.len() != accepted.len() {
        return Err(EnvelopeError::CertificateMismatch);
    }
    for (text, expected) in expressions.iter().zip(accepted) {
        let polynomial = ring
            .parse_polynomial_with_limits(text, limits)
            .map_err(EnvelopeError::Expression)?;
        if !same_polynomial(&polynomial, expected, limits)? {
            return Err(EnvelopeError::CertificateMismatch);
        }
    }
    Ok(())
}

fn match_rational_polynomials(
    ring: &PolynomialRing<Rationals>,
    expressions: &[String],
    accepted: &[verify::RationalPoly],
    limits: &ComputeLimits,
) -> Result<(), EnvelopeError> {
    check(limits, 0)?;
    if expressions.len() != accepted.len() {
        return Err(EnvelopeError::CertificateMismatch);
    }
    for (index, (text, expected)) in expressions.iter().zip(accepted).enumerate() {
        if index.is_multiple_of(crate::compute::TICK) {
            check(limits, 0)?;
        }
        let polynomial = ring
            .parse_polynomial_with_limits(text, limits)
            .map_err(EnvelopeError::Expression)?;
        if !same_rational_poly(&polynomial, expected) {
            return Err(EnvelopeError::CertificateMismatch);
        }
    }
    Ok(())
}

fn verified_rational_bytes(
    verified: &VerifiedRationalGb,
    limits: &ComputeLimits,
) -> Result<usize, EnvelopeError> {
    check(limits, 0)?;
    let term_bytes = size_of::<verify::RationalTerm>()
        .saturating_add(verified.nvars().saturating_mul(size_of::<verify::Exp>()));
    let mut bytes = size_of::<VerifiedRationalGb>();
    for (index, polynomial) in verified.input().iter().chain(verified.basis()).enumerate() {
        if index.is_multiple_of(crate::compute::TICK) {
            check(limits, bytes)?;
        }
        let coefficients = polynomial.terms().iter().fold(0usize, |sum, term| {
            sum.saturating_add(
                term.coeff().numerator_le_bytes().len() + term.coeff().denominator_le_bytes().len(),
            )
        });
        bytes = bytes
            .saturating_add(size_of::<verify::RationalPoly>())
            .saturating_add(term_bytes.saturating_mul(polynomial.terms().len()))
            .saturating_add(coefficients);
    }
    check(limits, bytes)?;
    Ok(bytes)
}

fn same_polynomial(
    polynomial: &crate::Polynomial<PrimeField>,
    expected: &verify::Poly,
    limits: &ComputeLimits,
) -> Result<bool, EnvelopeError> {
    let terms = polynomial.terms();
    if terms.len() != expected.terms().len() {
        return Ok(false);
    }
    let bytes = polynomial.retained_bytes();
    for (index, ((coefficient, exponents), term)) in terms.zip(expected.terms()).enumerate() {
        if index.is_multiple_of(crate::compute::TICK) {
            check(limits, bytes)?;
        }
        if coefficient.value() != term.coeff()
            || !exponents.iter().map(|&value| u32::from(value)).eq(term
                .mono()
                .exps()
                .iter()
                .copied())
        {
            return Ok(false);
        }
    }
    Ok(true)
}

fn verified_bytes_with_limits(
    verified: &VerifiedGb,
    limits: &ComputeLimits,
) -> Result<usize, EnvelopeError> {
    check(limits, 0)?;
    let term_bytes = size_of::<verify::Term>()
        .saturating_add(verified.nvars().saturating_mul(size_of::<verify::Exp>()));
    let mut bytes = size_of::<VerifiedGb>();
    for (index, polynomial) in verified.input().iter().chain(verified.basis()).enumerate() {
        if index.is_multiple_of(crate::compute::TICK) {
            check(limits, bytes)?;
        }
        bytes = bytes
            .saturating_add(size_of::<verify::Poly>())
            .saturating_add(term_bytes.saturating_mul(polynomial.terms().len()));
    }
    check(limits, bytes)?;
    Ok(bytes)
}

/// Caps that leave the mapping of `verifier_limits` as the only bound, as
/// certification runs it. The coefficient cap stays at its default.
pub(super) fn certification_caps(limits: &ComputeLimits) -> Limits {
    Limits {
        max_bytes: usize::MAX,
        max_polys: usize::MAX,
        max_terms_per_poly: usize::MAX,
        max_total_terms: usize::MAX,
        max_entries: usize::MAX,
        max_intermediate_bytes: usize::MAX,
        max_pool_monomials: usize::MAX,
        max_pool_entries: usize::MAX,
        max_input_polys: usize::MAX,
        max_nodes: usize::MAX,
        max_comb_steps: usize::MAX,
        max_trace_steps: usize::MAX,
        max_basis: usize::MAX,
        max_pairs: usize::MAX,
        max_division_steps: usize::MAX,
        max_total_division_steps: usize::MAX,
        max_live_bytes: usize::MAX,
        max_work_units: u64::MAX,
        deadline: limits.deadline,
        cancellation: limits.cancel.clone(),
        ..Limits::default()
    }
}

fn combined_caps(
    caps: &Limits,
    limits: &ComputeLimits,
    certificate_len: usize,
    held: usize,
    nvars: usize,
) -> Result<Limits, EnvelopeError> {
    let mut result = caps.clone();
    let mapped = verifier_limits(certificate_len, held, nvars, limits);
    intersect_memory_caps(&mut result, &mapped);
    result.deadline = result.deadline.into_iter().chain(mapped.deadline).min();
    result.cancellation = combine_flags(&result.cancellation, &mapped.cancellation)?;
    Ok(result)
}

fn combine_flags(
    first: &Option<Arc<std::sync::atomic::AtomicBool>>,
    second: &Option<Arc<std::sync::atomic::AtomicBool>>,
) -> Result<Option<Arc<std::sync::atomic::AtomicBool>>, EnvelopeError> {
    if let (Some(first), Some(second)) = (first, second)
        && !Arc::ptr_eq(first, second)
    {
        return Err(EnvelopeError::Format(
            "the verifier and operation budgets use different cancellation flags".into(),
        ));
    }
    Ok(first.clone().or_else(|| second.clone()))
}

fn intersect_memory_caps(result: &mut Limits, other: &Limits) {
    macro_rules! cap {
        ($($field:ident),+ $(,)?) => { $(result.$field = result.$field.min(other.$field);)+ };
    }
    cap!(
        max_bytes,
        max_polys,
        max_terms_per_poly,
        max_total_terms,
        max_entries,
        max_intermediate_bytes,
        max_pool_monomials,
        max_pool_entries,
        max_input_polys,
        max_nodes,
        max_comb_steps,
        max_trace_steps,
        max_basis,
        max_pairs,
        max_division_steps,
        max_total_division_steps,
        max_live_bytes,
        max_work_units,
    );
}
