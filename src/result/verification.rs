//! Match a saved record against independently accepted certificate data.

use std::sync::Arc;

use crate::compute::{Budget, ComputeLimits, RunError, same_prime_poly, verifier_limits};
use crate::rational_certify::{same_poly as same_rational_poly, verified_rational_bytes};
use crate::ring::{Domain, PolynomialRing, Rationals};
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
        let limits = &operation_limits(caps, budget)?;
        let held =
            self.heap_bytes_with_limits(limits)?.saturating_add(
                PolynomialRing::<crate::PrimeField>::allocation_bytes(self.variables()),
            );
        check(limits, held)?;
        let ring = self.prime_ring()?;
        let bytes = self.certificate_bytes()?;
        let caps = combined_caps(caps, limits, bytes.len(), held, ring.nvars());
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
        let limits = &operation_limits(caps, budget)?;
        let held = self.heap_bytes_with_limits(limits)?.saturating_add(
            PolynomialRing::<Rationals>::allocation_bytes(self.variables()),
        );
        check(limits, held)?;
        let ring = self.checked_rational_ring()?;
        let bytes = self.certificate_bytes()?;
        let caps = combined_caps(caps, limits, bytes.len(), held, ring.nvars() + 1);
        let verified = verify::verify_rational_with_limits(bytes, &caps)
            .map_err(EnvelopeError::Verification)?;
        self.match_verified_rational(&ring, &verified, limits, held)?;
        caps.check_deadline().map_err(EnvelopeError::Verification)?;
        Ok(verified)
    }

    fn checked_rational_ring(&self) -> Result<PolynomialRing<Rationals>, EnvelopeError> {
        if !matches!(*self.domain(), EnvelopeDomain::Rationals) {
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
        let held =
            held.saturating_add(verified_rational_bytes(verified, limits).map_err(super::stopped)?);
        check(limits, held)?;
        let parsing = super::equality::residual_limits(limits, held)?;
        match_polynomials(
            ring,
            self.input(),
            verified.input(),
            &parsing,
            same_rational_poly,
        )?;
        match_polynomials(
            ring,
            self.basis(),
            verified.basis(),
            &parsing,
            same_rational_poly,
        )?;
        check(limits, held)
    }

    fn certificate_bytes(&self) -> Result<&[u8], EnvelopeError> {
        self.certificate()
            .ok_or_else(|| EnvelopeError::Format("the record has no certificate".into()))
    }

    fn prime_ring(&self) -> Result<PolynomialRing, EnvelopeError> {
        match *self.domain() {
            EnvelopeDomain::PrimeField { modulus } => {
                PolynomialRing::prime_field(modulus, self.variables()).map_err(EnvelopeError::Ring)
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
        let parsing = super::equality::residual_limits(limits, held)?;
        match_polynomials(
            ring,
            self.input(),
            verified.input(),
            &parsing,
            same_prime_poly,
        )?;
        match_polynomials(
            ring,
            self.basis(),
            verified.basis(),
            &parsing,
            same_prime_poly,
        )?;
        check(limits, held)
    }
}

fn match_polynomials<D: Domain, V>(
    ring: &PolynomialRing<D>,
    expressions: &[String],
    accepted: &[V],
    limits: &ComputeLimits,
    same: fn(&crate::Polynomial<D>, &V, &ComputeLimits) -> Result<bool, RunError>,
) -> Result<(), EnvelopeError> {
    check(limits, 0)?;
    if expressions.len() != accepted.len() {
        return Err(EnvelopeError::CertificateMismatch);
    }
    for (text, expected) in expressions.iter().zip(accepted) {
        let polynomial = ring
            .parse_polynomial_with_limits(text, limits)
            .map_err(EnvelopeError::Expression)?;
        super::retained_bytes_with_limits(&polynomial, limits)?;
        if !same(&polynomial, expected, limits).map_err(super::stopped)? {
            return Err(EnvelopeError::CertificateMismatch);
        }
    }
    Ok(())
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

/// The deadline and cancellation flag also apply while the accepted
/// polynomials are matched to their saved expressions.
fn operation_limits(caps: &Limits, budget: Budget) -> Result<ComputeLimits, EnvelopeError> {
    let mut limits = ComputeLimits::of_budget(&budget);
    limits.deadline = limits.deadline.into_iter().chain(caps.deadline).min();
    limits.cancel = combine_flags(&limits.cancel, &caps.cancellation)?;
    Ok(limits)
}

fn combined_caps(
    caps: &Limits,
    limits: &ComputeLimits,
    certificate_len: usize,
    held: usize,
    nvars: usize,
) -> Limits {
    let mut result = caps.clone();
    if limits.memory.is_some() {
        let mapped = verifier_limits(certificate_len, held, nvars, limits);
        intersect_memory_caps(&mut result, &mapped);
    }
    result.deadline = limits.deadline;
    result.cancellation = limits.cancel.clone();
    result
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

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::AtomicBool;

    #[test]
    fn explicit_verifier_caps_survive_an_unlimited_operation() {
        let caps = Limits {
            max_live_bytes: usize::MAX,
            max_intermediate_bytes: usize::MAX,
            max_terms_per_poly: 2,
            ..Limits::default()
        };
        let unlimited = operation_limits(&caps, Budget::new()).unwrap();
        let combined = combined_caps(&caps, &unlimited, 100, 0, 2);
        assert_eq!(combined.max_live_bytes, usize::MAX);
        assert_eq!(combined.max_intermediate_bytes, usize::MAX);
        assert_eq!(combined.max_terms_per_poly, 2);

        let bounded = operation_limits(&caps, Budget::new().memory_limit(4096)).unwrap();
        let combined = combined_caps(&caps, &bounded, 100, 0, 2);
        assert!(combined.max_live_bytes < 4096);
        assert_eq!(combined.max_terms_per_poly, 2);
    }

    #[test]
    fn the_verifier_stop_conditions_apply_during_record_matching() {
        let caps = Limits {
            cancellation: Some(Arc::new(AtomicBool::new(false))),
            deadline: Some(std::time::Instant::now() + std::time::Duration::from_secs(60)),
            ..Limits::default()
        };
        let limits = operation_limits(&caps, Budget::new()).unwrap();
        assert_eq!(limits.deadline, caps.deadline);
        caps.cancellation
            .as_ref()
            .unwrap()
            .store(true, std::sync::atomic::Ordering::Relaxed);
        assert_eq!(check(&limits, 0), Err(EnvelopeError::Timeout));
    }
}
