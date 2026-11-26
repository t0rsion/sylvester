//! The prime leg of rational certification.
//!
//! The leg runs a certified F4 computation on the cleared images of the
//! generators at a prime that the multimodular driver would also use. It
//! returns the certificate bytes the independent verifier accepted for the
//! first prime whose basis covers the leading monomials of the candidate.
//! The F4 backend writes a v2 certificate, the only prime format a v3
//! verifier accepts, so the leg never writes a v1 prime section.
//! The leg proves nothing over `Q` on its own.

use crate::certificate::CertifyError;
use crate::compute::modular::primes::Sequence;
use crate::compute::modular::usable;
use crate::compute::{self, Backend, ComputeError, ComputeLimits, RunError};
use crate::poly::Polynomial;
use crate::ring::rational::ClearedPolynomial;
use crate::ring::{PolynomialRing, PrimeField, Rationals};

/// The most primes the leg tries.
///
/// An unlucky prime is rare: it has to divide a coefficient that the
/// clearing and the reduction bring into the initial ideal. Each try costs a
/// full certified prime field run, so the bound stays small. A leg that
/// fails the divisibility test at every try reports
/// [`LegError::Inconclusive`].
const MAX_PRIMES: usize = 3;

/// Why the prime leg stopped.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum LegError {
    /// No tried prime passed the divisibility test. Not a refutation.
    Inconclusive { primes: Vec<u64> },
    /// The certified prime field run failed.
    PrimeField(CertifyError),
    /// A monomial needs an exponent above `limit`.
    ExponentLimit { limit: u32 },
    /// The deadline passed or the cancellation token was set.
    Timeout,
    /// The tracked live data passed the memory limit.
    MemoryLimitExceeded,
    /// The ring refused a prime from the sequence.
    PrimeRefused,
}

type Failure = LegError;

/// Run a certified F4 run on the cleared images of `generators`, with the
/// lead-monomial coverage check against `candidate`.
///
/// The leg tries at most [`MAX_PRIMES`] primes. A prime passes when every
/// leading monomial of `candidate` is divisible by a leading monomial of
/// the certified prime field basis. `held` is what the caller already
/// retains, charged against the memory limit. `generators` keeps zero
/// polynomials and duplicates in place, because the images must match the
/// certificate input position by position.
pub(crate) fn prime_leg(
    ring: &PolynomialRing<Rationals>,
    generators: &[Polynomial<Rationals>],
    candidate: &[Polynomial<Rationals>],
    limits: &ComputeLimits,
    held: usize,
) -> Result<Vec<u8>, Failure> {
    let local = residual(limits, held)?;
    let mut cleared = Vec::with_capacity(generators.len());
    for generator in generators {
        cleared.push(ClearedPolynomial::of(generator, &local).map_err(from_run_error)?);
    }
    let mut sequence = Sequence::new();
    let mut tried = Vec::new();
    for index in 0..MAX_PRIMES {
        let prime = sequence
            .at(index, |p| usable(p, &cleared), &local)
            .map_err(from_run_error)?;
        let Some(prime) = prime else { break };
        let field = prime_ring(ring, prime.value)?;
        let images: Vec<Polynomial<PrimeField>> =
            cleared.iter().map(|poly| poly.image(&field)).collect();
        let certified = compute::certified_with_limits(&field, &images, Backend::F4, &local)
            .map_err(from_certify_error)?;
        tried.push(prime.value);
        let (reduced, certificate) = certified.into_parts();
        if lead_monomials_covered(candidate, &reduced) {
            return Ok(certificate);
        }
    }
    Err(Failure::Inconclusive { primes: tried })
}

/// Report whether every leading monomial of `basis` is divisible by the
/// leading monomial of an element of `reduced`.
///
/// Both lists hold nonzero polynomials in rings of one variable count.
fn lead_monomials_covered(
    basis: &[Polynomial<Rationals>],
    reduced: &[Polynomial<PrimeField>],
) -> bool {
    basis.iter().all(|g| match g.lm() {
        Some(lm) => reduced
            .iter()
            .any(|h| h.lm().is_some_and(|hm| hm.divides(lm))),
        None => true,
    })
}

fn prime_ring(
    ring: &PolynomialRing<Rationals>,
    prime: u64,
) -> Result<PolynomialRing<PrimeField>, Failure> {
    PolynomialRing::prime_field(prime, ring.variables()).map_err(|_| Failure::PrimeRefused)
}

pub(crate) fn is_homogeneous(poly: &Polynomial<Rationals>) -> bool {
    let mut degrees = poly.terms.iter().map(|term| term.mono.deg);
    let first = degrees.next();
    degrees.all(|degree| Some(degree) == first)
}

pub(crate) fn bytes(polys: &[Polynomial<Rationals>]) -> usize {
    polys.iter().map(Polynomial::retained_bytes).sum()
}

fn residual(limits: &ComputeLimits, held: usize) -> Result<ComputeLimits, Failure> {
    let mut local = limits.clone();
    if let Some(limit) = limits.memory {
        local.memory = Some(
            limit
                .checked_sub(held)
                .ok_or(Failure::MemoryLimitExceeded)?,
        );
    }
    Ok(local)
}

fn from_run_error(error: RunError) -> Failure {
    match error.reported() {
        ComputeError::MemoryLimitExceeded => Failure::MemoryLimitExceeded,
        ComputeError::ExponentLimit { limit } => Failure::ExponentLimit { limit },
        _ => Failure::Timeout,
    }
}

fn from_certify_error(error: CertifyError) -> Failure {
    match error {
        CertifyError::Engine(ComputeError::Timeout)
        | CertifyError::WriterExhausted(ComputeError::Timeout) => Failure::Timeout,
        CertifyError::Engine(ComputeError::MemoryLimitExceeded)
        | CertifyError::WriterExhausted(ComputeError::MemoryLimitExceeded) => {
            Failure::MemoryLimitExceeded
        }
        CertifyError::Engine(ComputeError::ExponentLimit { limit }) => {
            Failure::ExponentLimit { limit }
        }
        error => Failure::PrimeField(error),
    }
}
