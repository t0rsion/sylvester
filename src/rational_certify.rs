//! Certification over the rationals.
//!
//! The module writes a `sylv-gb-cert-v3` certificate for a candidate basis
//! and hands the bytes to the independent verifier in the same call. The
//! writer is [`crate::cert::v3`]. The verifier is
//! [`crate::verify::verify_rational_with_limits`]. This module is the one
//! place that connects them, as `groebner_basis_certified` does over
//! `F_p`.

use std::fmt;

use num_bigint::{BigInt, BigUint, Sign};
use num_rational::BigRational;
use num_traits::Signed;

use crate::cert::v3::{Kind, Parts, write};
use crate::certificate::CertifyError;
use crate::compute::{
    self, ComputeError, ComputeLimits, DEGREE_LIMIT, RationalOptions, RunError, verifier_limits,
};
use crate::ideal::{GroebnerBasis, Ideal};
use crate::poly::{Exps, Monomial, Polynomial, Term, heap_exps_bytes};
use crate::prime_leg::{self, LegError};
use crate::ring::{PolynomialRing, RationalMeta, Rationals};
use crate::verify::{self, RationalPoly, VerifiedRationalGb, VerifyError};

/// A basis over `Q` with the `sylv-gb-cert-v3` certificate the verifier
/// accepted for it.
///
/// [`Ideal::<Rationals>::certify_basis`] and
/// [`Ideal::<Rationals>::groebner_basis_certified`] return one. The basis is
/// decoded from the accepted bytes, and the call compared it with the
/// caller's basis and generators before it returned.
///
/// Acceptance by the isolated verifier establishes two facts about the
/// generators in the certificate. They generate the same ideal as the basis
/// does, and the basis is the reduced Gröbner basis of that ideal under
/// grevlex over `Q`. The certificate has kind 0 when every generator and
/// every basis element is homogeneous, and kind 1 otherwise.
///
/// The lift record of [`GroebnerBasis::lift`] is the record of the
/// multimodular run that produced the basis, kept as it was. It is a
/// heuristic's record. The certificate is what establishes the claim.
///
/// [`Ideal::<Rationals>::certify_basis`]: Ideal::certify_basis
/// [`Ideal::<Rationals>::groebner_basis_certified`]: Ideal::groebner_basis_certified
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CertifiedRationalBasis {
    input: Ideal<Rationals>,
    basis: GroebnerBasis<Rationals>,
    certificate: Vec<u8>,
    affine: bool,
}

impl CertifiedRationalBasis {
    /// The input generators matched to the accepted certificate, in order.
    pub fn input(&self) -> &Ideal<Rationals> {
        &self.input
    }

    /// The reduced Gröbner basis the certificate carries.
    pub fn basis(&self) -> &GroebnerBasis<Rationals> {
        &self.basis
    }

    /// The `sylv-gb-cert-v3` bytes.
    ///
    /// [`verify_rational_with_limits`](crate::verify::verify_rational_with_limits)
    /// accepted them under the limits this call used. Those limits set the
    /// work cap to `u64::MAX` and derive the other caps from the memory
    /// limit or the size of the bytes. The call keeps the coefficient cap at
    /// its default of 1 MiB, so a coefficient above that size ends the call
    /// with [`RationalCertifyError::VerifierExhausted`]. The default limits
    /// of [`verify_rational`](crate::verify::verify_rational) can stop a
    /// large certificate with [`VerifyError::CapExceeded`]. That stop is
    /// exhaustion and carries no verdict.
    ///
    /// The bytes are a function of the generators, the basis, and the
    /// prime the writer chose. The thread count changes no byte.
    pub fn certificate(&self) -> &[u8] {
        &self.certificate
    }

    /// Report whether the certificate has kind 1, affine input.
    ///
    /// A kind 0 certificate covers homogeneous generators and basis. A kind 1
    /// certificate carries the auxiliary basis of the homogenized
    /// generators, which `docs/certificate-v3.md` section 12 states.
    pub fn is_affine(&self) -> bool {
        self.affine
    }

    /// Take the owned basis and bytes.
    pub fn into_parts(self) -> (GroebnerBasis<Rationals>, Vec<u8>) {
        (self.basis, self.certificate)
    }
}

/// Why certification over `Q` stops.
///
/// [`RationalCertifyError::Timeout`], [`RationalCertifyError::MemoryLimitExceeded`],
/// and [`RationalCertifyError::VerifierExhausted`] report an exhausted
/// budget. None of them says anything about the basis.
/// [`RationalCertifyError::Inconclusive`] and
/// [`RationalCertifyError::AuxiliaryRejected`] report that the call could
/// not certify the candidate without refuting it.
/// [`RationalCertifyError::Rejected`] refutes the candidate.
/// [`RationalCertifyError::Defect`] reports a defect of the writer or the
/// prime leg.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum RationalCertifyError {
    /// The basis or a generator belongs to another ring.
    RingMismatch,
    /// The ring already holds 256 variables, so the homogenizing variable
    /// of kind 1 has no room. A call needs kind 1 when a generator or a
    /// basis element is not homogeneous.
    TooManyVariables,
    /// The multimodular run that computes the basis for
    /// [`Ideal::groebner_basis_certified`], or the certificate writer,
    /// stopped for a reason other than the deadline, the memory limit, or a
    /// limit report.
    ///
    /// The writer reports [`ComputeError::IndexLimit`] when a pool
    /// index passes `u32::MAX`.
    Driver(ComputeError),
    /// The multimodular run that computes the auxiliary basis `H` of the
    /// homogenized generators stopped for a reason other than the deadline,
    /// the memory limit, or a limit report. Only a kind 1 call runs it.
    Auxiliary(ComputeError),
    /// No tried prime confirmed the candidate.
    ///
    /// At each tried prime, the certified prime field basis of the cleared
    /// generators has leading monomials that do not divide every leading
    /// monomial of the candidate. This is not a refutation. The candidate
    /// can be correct and every tried prime unlucky, or the candidate can
    /// hold an element outside the ideal of the generators. Kind 0 raises it
    /// for a wrong basis. Kind 1 compares against the auxiliary basis, so a wrong
    /// auxiliary basis raises it and a wrong basis does not.
    Inconclusive {
        /// The primes the call tried, in order.
        primes: Vec<u64>,
    },
    /// The certified prime field run failed for a reason other than the
    /// deadline or the memory limit.
    PrimeField(CertifyError),
    /// The verifier rejected the certificate the writer wrote, and the
    /// finding refutes the candidate: it is not the reduced Gröbner basis of
    /// the ideal of the generators.
    ///
    /// The call returns it only after it decoded the certificate again and
    /// found the kind, the variable count, the generators, and the basis
    /// equal to the caller's. A certificate that encodes other lists is
    /// [`RationalCertifyError::Defect`].
    ///
    /// The reason is the [`VerifyError`] value. Only these findings occur:
    ///
    /// - Kind 0: a failed shape check of the candidate, a failed membership
    ///   check of a generator by the candidate, or a failed S-polynomial
    ///   check of the candidate.
    /// - Kind 1: a failed shape check of the candidate, a failed membership
    ///   check of the candidate by the dehomogenized auxiliary basis, or a
    ///   failed coverage check.
    ///
    /// Every other finding is [`RationalCertifyError::Defect`] or
    /// [`RationalCertifyError::AuxiliaryRejected`].
    Rejected(VerifyError),
    /// The verifier rejected the certificate the writer wrote, and the
    /// finding can only mean a defect of the writer or the prime leg. It
    /// says nothing about the candidate.
    ///
    /// The value is the [`VerifyError`] finding. The cases are a certificate
    /// whose decoded kind, variable count, generators, or basis differ from
    /// the caller's, a certificate that does not decode, a failed
    /// divisibility check of the basis or of the auxiliary basis, which
    /// cannot follow the call's own pre-check, a failed binding of the prime
    /// section, a malformed byte string, a
    /// nonhomogeneous kind 0 list, a kind 1 candidate or generator that
    /// holds the homogenizing variable, and an
    /// [`VerifyError::ExponentOverflow`]. The last cannot occur for wire
    /// exponents: division never raises a total degree, and the lcm of two
    /// 16-bit exponents over at most 256 variables stays below 2^32. Any
    /// other finding that is neither exhaustion nor a finding about the
    /// auxiliary basis is also a defect.
    Defect(VerifyError),
    /// The verifier rejected the auxiliary basis `H` that the driver
    /// computed for the homogenized generators of a kind 1 call.
    ///
    /// The value is a [`VerifyError`] that names `H`. It says nothing about
    /// the candidate. Like [`RationalCertifyError::Inconclusive`], it is
    /// not a refutation. The driver is a heuristic, so the cause is a
    /// wrong `H` or a defect of the writer.
    AuxiliaryRejected(VerifyError),
    /// The verifier stopped on a cap or the deadline before it reached a
    /// verdict. The value is [`VerifyError::CapExceeded`] or
    /// [`VerifyError::DeadlineExceeded`].
    VerifierExhausted(VerifyError),
    /// The verifier accepted bytes whose input or basis differ from the
    /// generators or the basis the caller passed, or whose kind differs
    /// from the one the writer meant, or the prime leg returned a finding
    /// that its own pre-checks exclude. Both are defects of the engine
    /// side.
    InputMismatch,
    /// A critical pair or a generator reached total degree above `limit`.
    ///
    /// A kind 1 call raises it for a generator of that degree, because the
    /// exponent of the homogenizing variable must fit one exponent. The
    /// classic backend raises it for a critical pair.
    DegreeLimit {
        /// The largest total degree one exponent holds.
        limit: u32,
    },
    /// A monomial the call needs holds an exponent above `limit`.
    ExponentLimit {
        /// The largest value one exponent holds.
        limit: u32,
    },
    /// The deadline passed or the cancellation token was set before the
    /// verifier started.
    Timeout,
    /// The tracked live data passed the memory limit before the verifier
    /// started.
    MemoryLimitExceeded,
}

impl fmt::Display for RationalCertifyError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            RationalCertifyError::RingMismatch => {
                f.write_str("a polynomial belongs to another ring")
            }
            RationalCertifyError::TooManyVariables => f.write_str(
                "the ring has 256 variables, which leaves no room for the homogenizing variable",
            ),
            RationalCertifyError::Driver(error) => {
                write!(f, "the rational computation stopped: {error}")
            }
            RationalCertifyError::Auxiliary(error) => {
                write!(
                    f,
                    "the computation of the auxiliary basis stopped: {error}"
                )
            }
            RationalCertifyError::Inconclusive { primes } => write!(
                f,
                "no tried prime confirmed the candidate (tried {primes:?}), which is not a refutation"
            ),
            RationalCertifyError::PrimeField(error) => {
                write!(f, "the certified prime field run failed: {error}")
            }
            RationalCertifyError::Rejected(error) => {
                write!(f, "the verifier rejected the candidate: {error}")
            }
            RationalCertifyError::Defect(error) => write!(
                f,
                "the verifier rejected the certificate that sylvester wrote, which is a defect of sylvester and not a finding about the candidate: {error}"
            ),
            RationalCertifyError::AuxiliaryRejected(error) => write!(
                f,
                "the verifier rejected the computed auxiliary basis: {error}. This does not show that the candidate is wrong"
            ),
            RationalCertifyError::VerifierExhausted(error) => {
                write!(f, "the verifier stopped: {error}")
            }
            RationalCertifyError::InputMismatch => f.write_str(
                "the accepted certificate does not describe the generators and basis that were passed",
            ),
            RationalCertifyError::DegreeLimit { limit } => write!(
                f,
                "a generator or a critical pair has total degree above {limit}, which one exponent does not hold"
            ),
            RationalCertifyError::ExponentLimit { limit } => {
                write!(f, "the call reached an exponent above {limit}")
            }
            RationalCertifyError::Timeout => f.write_str("the call passed its deadline"),
            RationalCertifyError::MemoryLimitExceeded => {
                f.write_str("the call passed its memory limit")
            }
        }
    }
}

impl std::error::Error for RationalCertifyError {}

type Failure = RationalCertifyError;

/// Certify `basis` against the generators of `ideal`.
pub(crate) fn certify_basis(
    ideal: &Ideal<Rationals>,
    basis: &GroebnerBasis<Rationals>,
    options: &RationalOptions,
) -> Result<CertifiedRationalBasis, Failure> {
    let limits = ComputeLimits::of(&options.compute);
    certify_within(ideal, basis, options, &limits)
}

/// Run the driver, then certify its basis, under one set of limits.
pub(crate) fn groebner_basis_certified(
    ideal: &Ideal<Rationals>,
    options: &RationalOptions,
) -> Result<CertifiedRationalBasis, Failure> {
    let limits = ComputeLimits::of(&options.compute);
    let (polynomials, lift) =
        compute::rational_groebner_basis_within(ideal.ring(), ideal.generators(), options, &limits)
            .map_err(|error| compute_failure(error, Failure::Driver))?;
    let basis = GroebnerBasis::new(
        ideal.ring().clone(),
        polynomials,
        RationalMeta::Lifted(lift),
    );
    certify_within(ideal, &basis, options, &limits)
}

fn certify_within(
    ideal: &Ideal<Rationals>,
    basis: &GroebnerBasis<Rationals>,
    options: &RationalOptions,
    limits: &ComputeLimits,
) -> Result<CertifiedRationalBasis, Failure> {
    let ring = ideal.ring();
    let generators = ideal.generators();
    check_rings(ring, generators, basis)?;
    if let Some(stop) = limits.stop() {
        return Err(run_failure(stop));
    }
    let held = prime_leg::bytes(generators).saturating_add(prime_leg::bytes(basis));
    within_memory(limits, held)?;

    let homogeneous = generators
        .iter()
        .chain(basis.iter())
        .all(prime_leg::is_homogeneous);
    let certificate = if homogeneous {
        kind_zero(ring, generators, basis, limits, held)?
    } else {
        kind_one(ring, generators, basis, options, limits, held)?
    };

    // The prime certificate and any auxiliary rows drop before replay.
    let retained = held.saturating_add(certificate.capacity());
    within_memory(limits, retained)?;
    let width = ring.nvars() + usize::from(!homogeneous);
    let verifier = verifier_limits(certificate.len(), retained, width, limits);
    let verified = verify_candidate(
        &certificate,
        &verifier,
        ring,
        homogeneous,
        generators,
        basis,
        limits,
        retained,
    )?;

    let polynomials = bind_and_rebuild(
        &verified,
        ring,
        homogeneous,
        generators,
        basis,
        limits,
        retained,
    )?;
    let meta = basis
        .lift()
        .map_or(RationalMeta::Checked, |lift| RationalMeta::Lifted(*lift));
    Ok(CertifiedRationalBasis {
        input: ideal.clone(),
        basis: GroebnerBasis::new(ring.clone(), polynomials, meta),
        certificate,
        affine: !homogeneous,
    })
}

/// Bind the verified lists to the caller's, then rebuild the basis.
#[allow(clippy::too_many_arguments)]
fn bind_and_rebuild(
    verified: &VerifiedRationalGb,
    ring: &PolynomialRing<Rationals>,
    homogeneous: bool,
    generators: &[Polynomial<Rationals>],
    basis: &[Polynomial<Rationals>],
    limits: &ComputeLimits,
    retained: usize,
) -> Result<Vec<Polynomial<Rationals>>, Failure> {
    // The verifier proves the certificate consistent with the input the
    // certificate itself carries. The caller asked about its own lists, so
    // the lists are compared here, term by term. The verified value, the
    // comparison, and the rebuilt basis stay under the memory limit and the
    // deadline.
    let lists = Lists::of_verified(verified);
    let held = retained.saturating_add(lists_bytes(&lists, limits, retained).map_err(run_failure)?);
    within_memory(limits, held)?;
    let bound = binds(&lists, ring, homogeneous, generators, basis, limits)?;
    if !bound {
        return Err(Failure::InputMismatch);
    }
    let polynomials = rebuild(ring, verified, limits, held)?;
    if let Some(stop) = limits.stop() {
        return Err(run_failure(stop));
    }
    Ok(polynomials)
}

fn check_rings(
    ring: &PolynomialRing<Rationals>,
    generators: &[Polynomial<Rationals>],
    basis: &GroebnerBasis<Rationals>,
) -> Result<(), Failure> {
    if basis.ring() != ring || generators.iter().any(|poly| poly.ring() != ring) {
        return Err(Failure::RingMismatch);
    }
    Ok(())
}

/// Run the verifier on the written bytes and attribute a rejection.
#[allow(clippy::too_many_arguments)]
fn verify_candidate(
    certificate: &[u8],
    verifier: &verify::Limits,
    ring: &PolynomialRing<Rationals>,
    homogeneous: bool,
    generators: &[Polynomial<Rationals>],
    basis: &[Polynomial<Rationals>],
    limits: &ComputeLimits,
    retained: usize,
) -> Result<VerifiedRationalGb, Failure> {
    match verify::verify_rational_with_limits(certificate, verifier) {
        Ok(verified) => Ok(verified),
        Err(error) if error.is_exhaustion() => Err(Failure::VerifierExhausted(error)),
        Err(error) => Err(attribute(
            error,
            certificate,
            verifier,
            ring,
            homogeneous,
            generators,
            basis,
            limits,
            retained,
        )),
    }
}

/// Attribute a rejection, binding the certificate to the caller's lists first.
///
/// The verifier checks the certificate against the lists the certificate
/// carries. A finding refutes the caller's candidate only when those lists
/// are the caller's. This function decodes the same bytes under the same
/// limits and compares the kind, the variable count, the generators, and
/// the basis with the caller's. A decode failure or any difference means
/// the writer did not encode the caller's values, so the outcome is
/// [`Failure::Defect`]. A decode that exhausts a cap or the deadline is
/// exhaustion. Only after the lists match does [`rejection`] classify the
/// finding.
#[allow(clippy::too_many_arguments)]
fn attribute(
    error: VerifyError,
    certificate: &[u8],
    verifier: &verify::Limits,
    ring: &PolynomialRing<Rationals>,
    homogeneous: bool,
    generators: &[Polynomial<Rationals>],
    basis: &[Polynomial<Rationals>],
    limits: &ComputeLimits,
    retained: usize,
) -> Failure {
    let decoded = match verify::decode_lists(certificate, verifier) {
        Ok(decoded) => decoded,
        Err(failure) if failure.is_exhaustion() => return Failure::VerifierExhausted(failure),
        Err(failure) => return Failure::Defect(failure),
    };
    let lists = Lists::of_decoded(&decoded);
    let compared = lists_bytes(&lists, limits, retained)
        .map_err(run_failure)
        .and_then(|_| binds(&lists, ring, homogeneous, generators, basis, limits));
    match compared {
        Ok(true) => rejection(error),
        Ok(false) => Failure::Defect(error),
        Err(stop) => stop,
    }
}

/// Classify a rejection by where the verifier found the failure.
///
/// A finding located in the auxiliary basis `H` concerns the basis the
/// driver computed, so it is [`Failure::AuxiliaryRejected`]. Only kind 1
/// certificates produce these variants. A finding that refutes the
/// candidate is [`Failure::Rejected`]. Every other finding means a defect of
/// the writer or the prime leg, so it is [`Failure::Defect`].
fn rejection(error: VerifyError) -> Failure {
    match error {
        VerifyError::Auxiliary { .. }
        | VerifyError::NotHomogeneous {
            at: verify::Location::Auxiliary(_),
        }
        | VerifyError::AuxiliaryMembershipRemainder { .. }
        | VerifyError::AuxiliarySpairRemainder { .. } => Failure::AuxiliaryRejected(error),
        VerifyError::Basis { .. }
        | VerifyError::MembershipRemainder { .. }
        | VerifyError::SpairRemainder { .. }
        | VerifyError::BasisMembership { .. }
        | VerifyError::Coverage { .. } => Failure::Rejected(error),
        error => Failure::Defect(error),
    }
}

/// Write the kind 0 certificate.
fn kind_zero(
    ring: &PolynomialRing<Rationals>,
    generators: &[Polynomial<Rationals>],
    basis: &[Polynomial<Rationals>],
    limits: &ComputeLimits,
    held: usize,
) -> Result<Vec<u8>, Failure> {
    let leg = prime_leg::prime_leg(ring, generators, basis, limits, held).map_err(leg_failure)?;
    let parts = Parts {
        kind: Kind::Homogeneous,
        nvars: ring.nvars(),
        input: generators,
        basis,
        auxiliary: &[],
        prime: &leg,
    };
    write(&parts, limits, held.saturating_add(leg.capacity())).map_err(run_failure)
}

/// Write the kind 1 certificate.
fn kind_one(
    ring: &PolynomialRing<Rationals>,
    generators: &[Polynomial<Rationals>],
    basis: &[Polynomial<Rationals>],
    options: &RationalOptions,
    limits: &ComputeLimits,
    held: usize,
) -> Result<Vec<u8>, Failure> {
    let extended = extended_ring(ring)?;
    let homogenized = generators
        .iter()
        .map(|poly| homogenize(&extended, poly))
        .collect::<Result<Vec<_>, _>>()?;
    // The driver charges its borrowed generators. Only the prime leg
    // needs the caller to retain the homogenized list.
    let driver_limits = reduced(limits, held)?;
    let homogenized_bytes = prime_leg::bytes(&homogenized);
    within_memory(limits, held.saturating_add(homogenized_bytes))?;
    let (auxiliary, _) =
        compute::rational_groebner_basis_within(&extended, &homogenized, options, &driver_limits)
            .map_err(|error| compute_failure(error, Failure::Auxiliary))?;
    let held = held.saturating_add(prime_leg::bytes(&auxiliary));
    let live = held.saturating_add(homogenized_bytes);
    within_memory(limits, live)?;

    let leg = prime_leg::prime_leg(&extended, &homogenized, &auxiliary, limits, live)
        .map_err(leg_failure)?;
    drop(homogenized);
    let parts = Parts {
        kind: Kind::Affine,
        nvars: ring.nvars(),
        input: generators,
        basis,
        auxiliary: &auxiliary,
        prime: &leg,
    };
    write(&parts, limits, held.saturating_add(leg.capacity())).map_err(run_failure)
}

/// The ring of the generators with one more variable, last.
///
/// The name is the first of `h`, `h0`, `h1`, and so on that the ring does
/// not use. Each is a name the parser reads.
fn extended_ring(ring: &PolynomialRing<Rationals>) -> Result<PolynomialRing<Rationals>, Failure> {
    let taken = ring.variables();
    let name = std::iter::once("h".to_string())
        .chain((0usize..).map(|index| format!("h{index}")))
        .find(|name| !taken.contains(name))
        .expect("the ring has finitely many variables");
    let names = taken.iter().cloned().chain(std::iter::once(name));
    PolynomialRing::rationals(names).map_err(|_| Failure::TooManyVariables)
}

/// The homogenization `f^h` in the extended ring.
///
/// Each term gains the exponent of `h` that lifts it to the total degree of
/// `f`. Grevlex with `h` last keeps the order of the terms, and the zero
/// polynomial stays zero.
fn homogenize(
    extended: &PolynomialRing<Rationals>,
    poly: &Polynomial<Rationals>,
) -> Result<Polynomial<Rationals>, Failure> {
    let degree = poly.degree().unwrap_or(0);
    if degree > DEGREE_LIMIT {
        return Err(Failure::DegreeLimit {
            limit: DEGREE_LIMIT,
        });
    }
    let terms = poly
        .terms
        .iter()
        .map(|term| {
            let mut exps: Exps = term.mono.exps.clone();
            // the degree is at most 65535, so the difference fits a u16.
            exps.push((degree - term.mono.deg) as u16);
            Term {
                coeff: term.coeff.clone(),
                mono: Monomial::from_exps(exps),
            }
        })
        .collect();
    Ok(Polynomial::from_sorted_terms(extended.clone(), terms))
}

/// The kind, the variable count, and the two lists of a certificate, as
/// the verifier or the decode-only entry returned them.
struct Lists<'a> {
    affine: bool,
    nvars: usize,
    input: &'a [RationalPoly],
    basis: &'a [RationalPoly],
}

impl<'a> Lists<'a> {
    fn of_verified(verified: &'a VerifiedRationalGb) -> Self {
        Lists {
            affine: verified.is_affine(),
            nvars: verified.nvars(),
            input: verified.input(),
            basis: verified.basis(),
        }
    }

    fn of_decoded(decoded: &'a verify::DecodedRationalLists) -> Self {
        Lists {
            affine: decoded.is_affine(),
            nvars: decoded.nvars(),
            input: decoded.input(),
            basis: decoded.basis(),
        }
    }
}

/// Report whether the certificate lists are the caller's lists.
///
/// The kind, the variable count, the generators, and the basis must all
/// match. The comparison polls the deadline between polynomials.
fn binds(
    verified: &Lists<'_>,
    ring: &PolynomialRing<Rationals>,
    homogeneous: bool,
    generators: &[Polynomial<Rationals>],
    basis: &[Polynomial<Rationals>],
    limits: &ComputeLimits,
) -> Result<bool, Failure> {
    if verified.affine == homogeneous || verified.nvars != ring.nvars() {
        return Ok(false);
    }
    Ok(same_list(generators, verified.input, limits)? && same_list(basis, verified.basis, limits)?)
}

/// Report whether the list and the verified list hold the same terms.
///
/// The comparison reads the sign and the canonical magnitude bytes of each
/// coefficient, and the exponents.
fn same_list(
    mine: &[Polynomial<Rationals>],
    theirs: &[RationalPoly],
    limits: &ComputeLimits,
) -> Result<bool, Failure> {
    if mine.len() != theirs.len() {
        return Ok(false);
    }
    for (position, (a, b)) in mine.iter().zip(theirs).enumerate() {
        if let Some(stop) = limits.stop_every(position) {
            return Err(run_failure(stop));
        }
        if !same_poly(a, b, limits).map_err(run_failure)? {
            return Ok(false);
        }
    }
    Ok(true)
}

pub(crate) fn verified_rational_bytes(
    verified: &VerifiedRationalGb,
    limits: &ComputeLimits,
) -> Result<usize, RunError> {
    lists_bytes(&Lists::of_verified(verified), limits, 0)
}

fn lists_bytes(
    verified: &Lists<'_>,
    limits: &ComputeLimits,
    held: usize,
) -> Result<usize, RunError> {
    let term_bytes = size_of::<verify::RationalTerm>()
        .saturating_add(verified.nvars.saturating_mul(size_of::<verify::Exp>()));
    let mut bytes = size_of::<VerifiedRationalGb>();
    if limits
        .memory
        .is_some_and(|limit| held.saturating_add(bytes) > limit)
    {
        return Err(RunError::Compute(ComputeError::MemoryLimitExceeded));
    }
    for (position, poly) in verified.input.iter().chain(verified.basis).enumerate() {
        if let Some(stop) = limits.stop_every(position) {
            return Err(stop);
        }
        bytes = bytes
            .saturating_add(size_of::<RationalPoly>())
            .saturating_add(term_bytes.saturating_mul(poly.terms().len()))
            .saturating_add(coefficient_bytes(poly, limits)?);
        if limits
            .memory
            .is_some_and(|limit| held.saturating_add(bytes) > limit)
        {
            return Err(RunError::Compute(ComputeError::MemoryLimitExceeded));
        }
    }
    Ok(bytes)
}

pub(crate) fn coefficient_bytes(
    poly: &RationalPoly,
    limits: &ComputeLimits,
) -> Result<usize, RunError> {
    let mut bytes = 0usize;
    for (i, term) in poly.terms().iter().enumerate() {
        if let Some(stop) = limits.stop_every(i) {
            return Err(stop);
        }
        // The verifier trims leading zero bytes but keeps the last limb.
        let c = term.coeff();
        for value in [c.numerator_le_bytes(), c.denominator_le_bytes()] {
            bytes = bytes.saturating_add(value.len().next_multiple_of(size_of::<u64>()));
        }
    }
    Ok(bytes)
}

/// Read the verified basis back into the ring.
///
/// Each polynomial charges its size to the memory limit before it is
/// built, on top of `held`.
fn rebuild(
    ring: &PolynomialRing<Rationals>,
    verified: &VerifiedRationalGb,
    limits: &ComputeLimits,
    held: usize,
) -> Result<Vec<Polynomial<Rationals>>, Failure> {
    let term_bytes = size_of::<Term<Rationals>>().saturating_add(heap_exps_bytes(
        ring.nvars() + usize::from(verified.is_affine()),
    ));
    let mut built = held;
    let mut out = Vec::with_capacity(verified.basis().len());
    for (position, poly) in verified.basis().iter().enumerate() {
        if let Some(stop) = limits.stop_every(position) {
            return Err(run_failure(stop));
        }
        let coefficients = coefficient_bytes(poly, limits)
            .map_err(run_failure)?
            .saturating_mul(2);
        built = built
            .saturating_add(term_bytes.saturating_mul(poly.terms().len()))
            .saturating_add(coefficients);
        within_memory(limits, built)?;
        out.push(
            decode_verified(ring, poly, limits).map_err(|stop| match stop.reported() {
                ComputeError::ExponentLimit { .. } => Failure::InputMismatch,
                _ => run_failure(stop),
            })?,
        );
    }
    Ok(out)
}

pub(crate) fn same_poly(
    mine: &Polynomial<Rationals>,
    theirs: &RationalPoly,
    limits: &ComputeLimits,
) -> Result<bool, RunError> {
    if mine.terms.len() != theirs.terms().len() {
        return Ok(false);
    }
    for (index, (a, b)) in mine.terms.iter().rev().zip(theirs.terms()).enumerate() {
        if let Some(stop) = limits.stop_every(index) {
            return Err(stop);
        }
        let coeff = b.coeff();
        if a.coeff.numer().is_negative() != coeff.is_negative()
            || !same_magnitude(a.coeff.numer().magnitude(), coeff.numerator_le_bytes())
            || !same_magnitude(a.coeff.denom().magnitude(), coeff.denominator_le_bytes())
            || !a
                .mono
                .exps
                .iter()
                .copied()
                .map(u32::from)
                .eq(b.mono().exps().iter().copied())
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The verifier strips all high zero bytes, including in the last limb.
fn same_magnitude(value: &BigUint, bytes: &[u8]) -> bool {
    value.bits().div_ceil(8) == bytes.len() as u64
        && value
            .iter_u64_digits()
            .flat_map(u64::to_le_bytes)
            .take(bytes.len())
            .eq(bytes.iter().copied())
}

/// Read one verified polynomial back into the ring.
pub(crate) fn decode_verified(
    ring: &PolynomialRing<Rationals>,
    poly: &RationalPoly,
    limits: &ComputeLimits,
) -> Result<Polynomial<Rationals>, RunError> {
    let mut terms = Vec::with_capacity(poly.terms().len());
    for (i, term) in poly.terms().iter().rev().enumerate() {
        if let Some(stop) = limits.stop_every(i) {
            return Err(stop);
        }
        let coeff = term.coeff();
        let sign = if coeff.is_negative() {
            Sign::Minus
        } else {
            Sign::Plus
        };
        let numerator = BigInt::from_bytes_le(sign, coeff.numerator_le_bytes());
        let denominator = BigInt::from_bytes_le(Sign::Plus, coeff.denominator_le_bytes());
        let exps = term
            .mono()
            .exps()
            .iter()
            .map(|&exp| u16::try_from(exp))
            .collect::<Result<Exps, _>>()
            .map_err(|_| {
                RunError::Compute(ComputeError::ExponentLimit {
                    limit: DEGREE_LIMIT,
                })
            })?;
        terms.push(Term {
            // The verifier checks lowest terms.
            coeff: BigRational::new_raw(numerator, denominator),
            mono: Monomial::from_exps(exps),
        });
    }
    Ok(Polynomial::from_sorted_terms(ring.clone(), terms))
}

fn within_memory(limits: &ComputeLimits, held: usize) -> Result<(), Failure> {
    match limits.memory {
        Some(limit) if held > limit => Err(Failure::MemoryLimitExceeded),
        _ => Ok(()),
    }
}

/// The limits with the memory limit lowered by `held`.
fn reduced(limits: &ComputeLimits, held: usize) -> Result<ComputeLimits, Failure> {
    limits
        .after_reserving(held)
        .ok_or(Failure::MemoryLimitExceeded)
}

fn run_failure(error: RunError) -> Failure {
    compute_failure(error.reported(), Failure::Driver)
}

/// Map a run's report. `other` wraps a report that is neither exhaustion
/// nor a limit report.
fn compute_failure(error: ComputeError, other: fn(ComputeError) -> Failure) -> Failure {
    match error {
        ComputeError::Timeout => Failure::Timeout,
        ComputeError::MemoryLimitExceeded => Failure::MemoryLimitExceeded,
        ComputeError::DegreeLimit { limit } => Failure::DegreeLimit { limit },
        ComputeError::ExponentLimit { limit } => Failure::ExponentLimit { limit },
        error => other(error),
    }
}

fn leg_failure(error: LegError) -> Failure {
    match error {
        LegError::Inconclusive { primes } => Failure::Inconclusive { primes },
        LegError::PrimeField(error) => Failure::PrimeField(error),
        LegError::ExponentLimit { limit } => Failure::ExponentLimit { limit },
        LegError::Timeout => Failure::Timeout,
        LegError::MemoryLimitExceeded => Failure::MemoryLimitExceeded,
        // A prime the ring refuses is a defect of the engine side.
        LegError::PrimeRefused => Failure::InputMismatch,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::verify::{BasisFault, Location};

    #[test]
    fn auxiliary_findings_are_not_rejections_of_the_candidate() {
        let auxiliary = [
            VerifyError::Auxiliary {
                index: 0,
                fault: BasisFault::LeadNotOne,
            },
            VerifyError::NotHomogeneous {
                at: Location::Auxiliary(1),
            },
            VerifyError::AuxiliaryMembershipRemainder { input: 0 },
            VerifyError::AuxiliarySpairRemainder { i: 0, j: 1 },
        ];
        for error in auxiliary {
            assert_eq!(rejection(error.clone()), Failure::AuxiliaryRejected(error));
        }
        let candidate = [
            VerifyError::Basis {
                index: 0,
                fault: BasisFault::LeadNotOne,
            },
            VerifyError::MembershipRemainder { input: 0 },
            VerifyError::SpairRemainder { i: 0, j: 1 },
            VerifyError::BasisMembership { basis: 0 },
            VerifyError::Coverage { auxiliary: 0 },
        ];
        for error in candidate {
            assert_eq!(rejection(error.clone()), Failure::Rejected(error));
        }
    }

    #[test]
    fn findings_that_only_a_defect_explains_are_defects() {
        let defects = [
            VerifyError::Divisibility { basis: 0 },
            VerifyError::AuxiliaryDivisibility { auxiliary: 0 },
            VerifyError::NotHomogeneous {
                at: Location::Basis(0),
            },
            VerifyError::NotHomogeneous {
                at: Location::Input(0),
            },
            VerifyError::HomogenizingExponent {
                at: Location::Basis(0),
            },
            VerifyError::ExponentOverflow { max: 1 },
            VerifyError::Format { first: None },
            VerifyError::Binding {
                fault: crate::verify::BindingFault::Nvars {
                    prime: 1,
                    header: 2,
                },
            },
        ];
        for error in defects {
            assert_eq!(rejection(error.clone()), Failure::Defect(error));
        }
    }

    fn q_ring(names: &[&str]) -> PolynomialRing<Rationals> {
        PolynomialRing::rationals(names.iter().copied()).unwrap()
    }

    fn parse(ring: &PolynomialRing<Rationals>, texts: &[&str]) -> Vec<Polynomial<Rationals>> {
        texts
            .iter()
            .map(|text| ring.parse_polynomial(text).unwrap())
            .collect()
    }

    const GENERATORS: [&str; 3] = ["a*c - 1/2*b^2", "a*d - b*c", "b*d - c^2"];

    fn limits() -> ComputeLimits {
        ComputeLimits::of(&RationalOptions::new().compute)
    }

    type Accepted = (
        PolynomialRing<Rationals>,
        Vec<Polynomial<Rationals>>,
        Vec<Polynomial<Rationals>>,
        VerifiedRationalGb,
        Vec<u8>,
    );

    /// The accepted certificate of the generators, read back.
    fn accepted() -> Accepted {
        let ring = q_ring(&["a", "b", "c", "d"]);
        let generators = parse(&ring, &GENERATORS);
        let ideal = ring.ideal(generators.clone()).unwrap();
        let certified = ideal
            .groebner_basis_certified(RationalOptions::new())
            .unwrap();
        let verified = verify::verify_rational(certified.certificate()).unwrap();
        let basis = certified.basis().iter().cloned().collect();
        (
            ring,
            generators,
            basis,
            verified,
            certified.certificate().to_vec(),
        )
    }

    #[test]
    fn the_binding_accepts_the_lists_the_certificate_was_written_for() {
        let (ring, generators, basis, verified, _) = accepted();
        assert_eq!(
            binds(
                &Lists::of_verified(&verified),
                &ring,
                true,
                &generators,
                &basis,
                &limits()
            ),
            Ok(true)
        );
    }

    #[test]
    fn the_binding_refuses_each_kind_of_difference() {
        let (ring, generators, basis, verified, _) = accepted();
        let bind = |ring: &PolynomialRing<Rationals>,
                    homogeneous: bool,
                    generators: &[Polynomial<Rationals>]| {
            binds(
                &Lists::of_verified(&verified),
                ring,
                homogeneous,
                generators,
                &basis,
                &limits(),
            )
        };
        let changed = |first: &str| {
            let mut texts = GENERATORS;
            texts[0] = first;
            parse(&ring, &texts)
        };
        let cases = [
            ("sign", changed("a*c + 1/2*b^2")),
            ("denominator bytes", changed("a*c - 1/3*b^2")),
            ("numerator bytes", changed("a*c - 3/2*b^2")),
            ("one exponent", changed("a*c - 1/2*b*d")),
            ("term order", changed("1/2*a*c - b^2")),
            ("list length", generators[..2].to_vec()),
        ];
        for (name, other) in cases {
            assert_eq!(bind(&ring, true, &other), Ok(false), "{name}");
        }
        assert_eq!(bind(&ring, false, &generators), Ok(false), "kind");
        let wider = q_ring(&["a", "b", "c", "d", "e"]);
        assert_eq!(
            bind(&wider, true, &parse(&wider, &GENERATORS)),
            Ok(false),
            "variable count"
        );
    }

    #[test]
    fn the_binding_refuses_a_basis_that_differs() {
        let (ring, generators, basis, verified, _) = accepted();
        let mut shorter = basis.clone();
        shorter.pop();
        assert_eq!(
            binds(
                &Lists::of_verified(&verified),
                &ring,
                true,
                &generators,
                &shorter,
                &limits()
            ),
            Ok(false)
        );
    }

    fn attribution(
        certificate: &[u8],
        ring: &PolynomialRing<Rationals>,
        generators: &[Polynomial<Rationals>],
        basis: &[Polynomial<Rationals>],
    ) -> Failure {
        let finding = VerifyError::BasisMembership { basis: 0 };
        attribute(
            finding,
            certificate,
            &verify::Limits::default(),
            ring,
            true,
            generators,
            basis,
            &limits(),
            0,
        )
    }

    #[test]
    fn a_finding_is_a_defect_when_the_encoded_basis_differs_from_the_callers() {
        let (ring, generators, basis, _, certificate) = accepted();
        let mut other = basis.clone();
        other.pop();
        let finding = VerifyError::BasisMembership { basis: 0 };
        assert_eq!(
            attribution(&certificate, &ring, &generators, &other),
            Failure::Defect(finding)
        );
    }

    #[test]
    fn a_finding_is_a_defect_when_the_certificate_does_not_decode() {
        let (ring, generators, basis, _, certificate) = accepted();
        assert!(matches!(
            attribution(
                &certificate[..certificate.len() / 2],
                &ring,
                &generators,
                &basis
            ),
            Failure::Defect(_)
        ));
    }

    #[test]
    fn a_finding_stays_a_rejection_when_the_encoded_lists_match_the_callers() {
        let (ring, generators, basis, _, certificate) = accepted();
        let finding = VerifyError::BasisMembership { basis: 0 };
        assert_eq!(
            attribution(&certificate, &ring, &generators, &basis),
            Failure::Rejected(finding)
        );
    }

    #[test]
    fn an_auxiliary_finding_requires_the_encoded_affine_basis_to_match() {
        let ring = q_ring(&["x"]);
        let wide = q_ring(&["x", "h"]);
        let generators = parse(&ring, &["x + 1"]);
        let basis = generators.clone();
        let basis_with_h = parse(&wide, &["x*h + 1"]);
        let auxiliary = parse(&wide, &["2*x + 2*h"]);
        let limits = limits();
        let verifier = verify::Limits::default();
        let finding = VerifyError::Auxiliary {
            index: 0,
            fault: BasisFault::LeadNotOne,
        };

        let cases = [
            (&basis, Failure::AuxiliaryRejected(finding.clone())),
            (
                &basis_with_h,
                Failure::Defect(VerifyError::HomogenizingExponent {
                    at: Location::Basis(0),
                }),
            ),
        ];
        for (encoded_basis, expected) in cases {
            let parts = Parts {
                kind: Kind::Affine,
                nvars: 1,
                input: &generators,
                basis: encoded_basis,
                auxiliary: &auxiliary,
                prime: &[],
            };
            let certificate = write(&parts, &limits, 0).unwrap();
            assert_eq!(verify::verify_rational(&certificate), Err(finding.clone()));
            assert_eq!(
                verify_candidate(
                    &certificate,
                    &verifier,
                    &ring,
                    false,
                    &generators,
                    &basis,
                    &limits,
                    0,
                ),
                Err(expected)
            );
        }
    }
}
