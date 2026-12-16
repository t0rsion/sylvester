//! Portable computation records with untrusted provenance claims.
//!
//! A record stores the input as well as the basis. Loading a record never
//! establishes ideal equality or verifies a certificate.

mod equality;
mod io;
mod lean;
pub use lean::{LeanClaim, LeanError, LeanOptions};
mod points;
pub use points::{PointError, PrimePoints};
mod verification;

use std::fmt;
use std::io::BufReader;

use serde::{Deserialize, Serialize};

use crate::compute::{Budget, ComputeError, ComputeLimits};
use crate::ideal::{GroebnerBasis, Ideal};
use crate::ring::{
    Domain, DomainOps, Established, PolynomialRing, PrimeField, Rationals, RingError,
};

use self::io::{BudgetReader, BudgetWriter, CHUNK, Object};

const SCHEMA: &str = "sylv-result-v1";
const ORDER: &str = "grevlex-v1";
/// The first seven bytes of a `sylv-gb-cert-v3` certificate: `SYLVQB`, format 3.
const V3_MAGIC: &[u8] = b"SYLVQB\x03";

/// The coefficient domain named by a saved record.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum EnvelopeDomain {
    /// A prime field with the stated modulus.
    PrimeField {
        /// The prime modulus.
        modulus: u64,
    },
    /// The rational numbers.
    Rationals,
}

/// An untrusted statement recorded by the producer of a result.
///
/// Deserialization preserves this statement as data. It does not turn
/// the statement into an established fact.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ClaimedProvenance {
    /// The record makes no correctness claim.
    Unverified,
    /// The producer supplied and checked a basis of its own ideal.
    SuppliedBasis,
    /// A rational lift stopped changing. Nothing about the input follows.
    Unchanged,
    /// The producer checked containment of the input ideal in the basis ideal.
    ContainsInput,
    /// The producer checked equality with the input ideal.
    EqualsInput,
    /// The producer reports an accepted certificate: `sylv-gb-cert-v1` or
    /// `sylv-gb-cert-v2` over a prime field, or `sylv-gb-cert-v3` over `Q`.
    Certified,
}

/// A saved input, basis, and provenance claim under `grevlex-v1`.
///
/// The format is `sylv-result-v1`. Polynomial strings use the ring's text
/// syntax. A certificate is optional and stored as an array of bytes.
/// The record is not a certificate. Its claims remain untrusted after
/// loading, including when it holds certificate bytes.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(try_from = "Object<RecordData>")]
pub struct ResultEnvelope(RecordData);

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename = "ResultEnvelope", deny_unknown_fields)]
struct RecordData {
    schema: String,
    order: String,
    domain: EnvelopeDomain,
    variables: Vec<String>,
    input: Vec<String>,
    basis: Vec<String>,
    #[serde(deserialize_with = "io::claim")]
    claimed_provenance: ClaimedProvenance,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    certificate: Option<Vec<u8>>,
}

impl TryFrom<Object<RecordData>> for ResultEnvelope {
    type Error = EnvelopeError;

    fn try_from(data: Object<RecordData>) -> Result<Self, Self::Error> {
        let record = Self(data.0);
        record.check_header()?;
        Ok(record)
    }
}

/// Why a computation record cannot be constructed, read, or written.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum EnvelopeError {
    /// The input and basis belong to different rings.
    RingMismatch,
    /// The record has an unsupported schema, order, or invalid JSON shape.
    Format(String),
    /// The record names an invalid ring.
    Ring(RingError),
    /// A saved polynomial expression is invalid or exceeds its budget.
    Expression(crate::ExpressionError),
    /// The attached certificate is invalid or exhausts its verifier caps.
    Verification(crate::verify::VerifyError),
    /// The exact equality check rejected the claim or exhausted its budget.
    EqualityCheck(crate::EqualityCheckError),
    /// Accepted certificate data differs from the saved input or basis.
    CertificateMismatch,
    /// The operation passed its deadline or was cancelled.
    Timeout,
    /// The operation passed its memory estimate limit.
    MemoryLimitExceeded,
}

impl fmt::Display for EnvelopeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::RingMismatch => f.write_str("the input and basis belong to different rings"),
            Self::Format(message) => write!(f, "invalid computation record: {message}"),
            Self::Ring(error) => error.fmt(f),
            Self::Expression(error) => error.fmt(f),
            Self::Verification(error) => error.fmt(f),
            Self::EqualityCheck(error) => error.fmt(f),
            Self::CertificateMismatch => {
                f.write_str("the certificate does not match the saved result")
            }
            Self::Timeout => f.write_str("the computation record operation stopped"),
            Self::MemoryLimitExceeded => {
                f.write_str("the computation record passed its memory limit")
            }
        }
    }
}

impl std::error::Error for EnvelopeError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Ring(error) => Some(error),
            Self::Expression(error) => Some(error),
            Self::Verification(error) => Some(error),
            Self::EqualityCheck(error) => Some(error),
            Self::RingMismatch
            | Self::Format(_)
            | Self::CertificateMismatch
            | Self::Timeout
            | Self::MemoryLimitExceeded => None,
        }
    }
}

impl ResultEnvelope {
    /// Record a prime-field computation and optional unverified certificate bytes.
    ///
    /// This does not verify the bytes or establish input ideal equality.
    pub fn from_prime(
        input: &Ideal<PrimeField>,
        basis: &GroebnerBasis<PrimeField>,
        certificate: Option<&[u8]>,
        budget: Budget,
    ) -> Result<Self, EnvelopeError> {
        let limits = ComputeLimits::of_budget(&budget);
        Self::build(
            input,
            basis,
            EnvelopeDomain::PrimeField {
                modulus: input.ring().modulus(),
            },
            ClaimedProvenance::Unverified,
            certificate,
            &limits,
        )
    }

    /// Record a certified prime-field basis for the matched input.
    ///
    /// The certified value retains the input checked during certification.
    /// Loading the record still requires verification of the saved bytes.
    pub fn from_certified(
        input: &Ideal<PrimeField>,
        certified: &crate::CertifiedGroebnerBasis,
        budget: Budget,
    ) -> Result<Self, EnvelopeError> {
        let limits = match_input(input, certified.input(), budget)?;
        Self::build(
            input,
            certified.basis(),
            EnvelopeDomain::PrimeField {
                modulus: input.ring().modulus(),
            },
            ClaimedProvenance::Certified,
            Some(certified.certificate()),
            &limits,
        )
    }

    /// Record a certified rational basis for the matched input.
    ///
    /// The certified value retains the input checked during certification.
    /// Loading the record still requires verification of the saved bytes.
    pub fn from_certified_rational(
        input: &Ideal<Rationals>,
        certified: &crate::CertifiedRationalBasis,
        budget: Budget,
    ) -> Result<Self, EnvelopeError> {
        let limits = match_input(input, certified.input(), budget)?;
        Self::build(
            input,
            certified.basis(),
            EnvelopeDomain::Rationals,
            ClaimedProvenance::Certified,
            Some(certified.certificate()),
            &limits,
        )
    }

    /// Record a rational computation with the producer's stopping claim.
    ///
    /// For a `ContainsInput` lift, the supplied generators must reduce to
    /// zero by the basis. Neither stopping rule establishes input equality.
    pub fn from_rational(
        input: &Ideal<Rationals>,
        basis: &GroebnerBasis<Rationals>,
        budget: Budget,
    ) -> Result<Self, EnvelopeError> {
        let limits = ComputeLimits::of_budget(&budget);
        let provenance = match basis.lift().map(|lift| lift.established) {
            None => ClaimedProvenance::SuppliedBasis,
            Some(Established::Unchanged) => ClaimedProvenance::Unchanged,
            Some(Established::ContainsInput) => ClaimedProvenance::ContainsInput,
        };
        Self::build(
            input,
            basis,
            EnvelopeDomain::Rationals,
            provenance,
            None,
            &limits,
        )
    }

    /// Record the input and basis associated with an exact rational check.
    ///
    /// The saved equality statement becomes an untrusted claim on loading.
    /// There is no independent rational certificate in this record.
    pub fn from_checked_rational(
        checked: &crate::EqualityCheck<Rationals>,
        budget: Budget,
    ) -> Result<Self, EnvelopeError> {
        let limits = ComputeLimits::of_budget(&budget);
        Self::build(
            checked.input(),
            checked.basis(),
            EnvelopeDomain::Rationals,
            ClaimedProvenance::EqualsInput,
            None,
            &limits,
        )
    }

    fn build<D: Domain>(
        input: &Ideal<D>,
        basis: &GroebnerBasis<D>,
        domain: EnvelopeDomain,
        claimed_provenance: ClaimedProvenance,
        certificate: Option<&[u8]>,
        limits: &ComputeLimits,
    ) -> Result<Self, EnvelopeError> {
        let held = build_preflight(input, basis, certificate, limits)?;
        if claimed_provenance == ClaimedProvenance::ContainsInput {
            // A lift records the stopping rule, but stores no input generators.
            let local = equality::residual_limits(limits, held)?;
            crate::equality::check_reverse_inclusion(
                input.generators(),
                basis,
                &local,
                crate::equality::Retain::Forward,
            )
            .map_err(EnvelopeError::EqualityCheck)?;
        }
        let result = Self(RecordData {
            schema: SCHEMA.into(),
            order: ORDER.into(),
            domain,
            variables: input.ring().variables().to_vec(),
            input: render(input.generators(), limits, held)?,
            basis: render(basis, limits, held)?,
            claimed_provenance,
            certificate: certificate.map(<[u8]>::to_vec),
        });
        check(
            limits,
            held.saturating_add(result.heap_bytes_with_limits(limits)?),
        )?;
        Ok(result)
    }

    /// Read a record without trusting its provenance or certificate.
    ///
    /// The byte count bounds the JSON allocation estimate before decoding.
    /// Ring metadata is validated; polynomial expressions remain data.
    pub fn from_json(bytes: &[u8], budget: Budget) -> Result<Self, EnvelopeError> {
        let limits = ComputeLimits::of_budget(&budget);
        let read_buffer = bytes.len().clamp(1, CHUNK);
        let estimate = io::read_estimate(bytes, read_buffer, &limits)?;
        let mut reader = BufReader::with_capacity(read_buffer, BudgetReader::new(bytes, &limits));
        let decoded: Result<Object<RecordData>, _> = serde_json::from_reader(&mut reader);
        let data = match decoded {
            Ok(data) => data,
            Err(error) => {
                if let Some(stop) = reader.get_mut().take_stop() {
                    return Err(stop);
                }
                check(&limits, estimate)?;
                return Err(EnvelopeError::Format(error.to_string()));
            }
        };
        drop(reader);
        check(&limits, estimate)?;
        let record = Self::try_from(data);
        check(&limits, estimate)?;
        record
    }

    /// Write a JSON record under the supplied budget.
    pub fn to_json(&self, budget: Budget) -> Result<Vec<u8>, EnvelopeError> {
        let limits = ComputeLimits::of_budget(&budget);
        let record_bytes = self.heap_bytes_with_limits(&limits)?;
        let mut writer = BudgetWriter::new(&limits, record_bytes);
        let encoded = serde_json::to_writer_pretty(&mut writer, self);
        if let Some(stop) = writer.take_stop() {
            return Err(stop);
        }
        check(&limits, record_bytes.saturating_add(writer.capacity()))?;
        encoded.map_err(|error| EnvelopeError::Format(error.to_string()))?;
        Ok(writer.into_inner())
    }

    /// The coefficient domain named by the record.
    pub fn domain(&self) -> &EnvelopeDomain {
        &self.0.domain
    }

    /// The variable names in ring order.
    pub fn variables(&self) -> &[String] {
        &self.0.variables
    }

    /// The original input expressions claimed by the record.
    pub fn input(&self) -> &[String] {
        &self.0.input
    }

    /// The basis expressions claimed by the record.
    pub fn basis(&self) -> &[String] {
        &self.0.basis
    }

    /// The producer's untrusted claim.
    pub fn claimed_provenance(&self) -> ClaimedProvenance {
        self.0.claimed_provenance
    }

    /// Unverified certificate bytes, if present.
    pub fn certificate(&self) -> Option<&[u8]> {
        self.0.certificate.as_deref()
    }

    fn check_header(&self) -> Result<(), EnvelopeError> {
        if self.0.schema != SCHEMA || self.0.order != ORDER {
            return Err(EnvelopeError::Format(
                "unsupported schema or monomial order".into(),
            ));
        }
        self.check_claim_shape()?;
        match self.0.domain {
            EnvelopeDomain::PrimeField { modulus } => {
                PolynomialRing::prime_field(modulus, &self.0.variables)
                    .map_err(EnvelopeError::Ring)?;
            }
            EnvelopeDomain::Rationals => {
                PolynomialRing::rationals(&self.0.variables).map_err(EnvelopeError::Ring)?;
                self.check_rational_certificate_shape()?;
            }
        }
        Ok(())
    }

    /// A rational record holds no certificate or a `sylv-gb-cert-v3` one.
    ///
    /// The check reads the magic only. No verifier runs.
    fn check_rational_certificate_shape(&self) -> Result<(), EnvelopeError> {
        match &self.0.certificate {
            Some(bytes) if !bytes.starts_with(V3_MAGIC) => Err(EnvelopeError::Format(
                "a rational record holds a sylv-gb-cert-v3 certificate or none".into(),
            )),
            _ => Ok(()),
        }
    }

    fn check_claim_shape(&self) -> Result<(), EnvelopeError> {
        match (&self.0.domain, self.0.claimed_provenance) {
            (
                EnvelopeDomain::PrimeField { .. },
                ClaimedProvenance::Unchanged
                | ClaimedProvenance::ContainsInput
                | ClaimedProvenance::EqualsInput,
            ) => Err(EnvelopeError::Format(
                "the provenance claim does not apply to this domain".into(),
            )),
            (_, ClaimedProvenance::Certified) if self.0.certificate.is_none() => Err(
                EnvelopeError::Format("a certified claim needs certificate bytes".into()),
            ),
            _ => Ok(()),
        }
    }

    /// Heap storage of the record, including spare capacity and certificate bytes.
    pub fn estimated_heap_bytes(&self) -> usize {
        self.heap_bytes_with_limits(&ComputeLimits::of_budget(&Budget::new()))
            .expect("an unlimited budget cannot stop")
            .saturating_sub(size_of::<Self>())
    }

    pub(super) fn heap_bytes_with_limits(
        &self,
        limits: &ComputeLimits,
    ) -> Result<usize, EnvelopeError> {
        check(limits, 0)?;
        let data = &self.0;
        let mut bytes = size_of::<Self>()
            .saturating_add(
                data.variables
                    .capacity()
                    .saturating_mul(size_of::<String>()),
            )
            .saturating_add(data.input.capacity().saturating_mul(size_of::<String>()))
            .saturating_add(data.basis.capacity().saturating_mul(size_of::<String>()))
            .saturating_add(data.certificate.as_ref().map_or(0, Vec::capacity));
        for (index, text) in data
            .variables
            .iter()
            .chain(&data.input)
            .chain(&data.basis)
            .chain([&data.schema, &data.order])
            .enumerate()
        {
            if index.is_multiple_of(crate::compute::TICK) {
                check(limits, bytes)?;
            }
            bytes = bytes.saturating_add(text.capacity());
        }
        check(limits, bytes)?;
        Ok(bytes)
    }
}

fn record_metadata_bytes_with_limits<D: Domain>(
    ring: &PolynomialRing<D>,
    certificate: Option<&[u8]>,
    limits: &ComputeLimits,
) -> Result<usize, EnvelopeError> {
    check(limits, 0)?;
    let mut bytes = size_of::<ResultEnvelope>()
        .saturating_add(SCHEMA.len() + ORDER.len())
        .saturating_add(certificate.map_or(0, <[u8]>::len));
    for (index, name) in ring.variables().iter().enumerate() {
        if index.is_multiple_of(crate::compute::TICK) {
            check(limits, bytes)?;
        }
        bytes = bytes
            .saturating_add(size_of::<String>())
            .saturating_add(name.len());
    }
    check(limits, bytes)?;
    Ok(bytes)
}

/// A fresh certification binds an ordered list, including duplicates and
/// zeros. Only a separately constructed list needs comparison and a second
/// storage charge.
fn match_input<D: Domain>(
    input: &Ideal<D>,
    accepted: &Ideal<D>,
    budget: Budget,
) -> Result<ComputeLimits, EnvelopeError> {
    let limits = ComputeLimits::of_budget(&budget);
    check(&limits, 0)?;
    if input.ring() != accepted.ring() {
        return Err(EnvelopeError::RingMismatch);
    }
    let (actual, expected) = (input.generators(), accepted.generators());
    if std::ptr::eq(actual, expected) {
        return Ok(limits);
    }
    if actual.len() != expected.len() {
        return Err(EnvelopeError::CertificateMismatch);
    }
    let held = match_generators(actual, expected, &limits)?;
    equality::residual_limits(&limits, held)
}

fn match_generators<D: Domain>(
    actual: &[crate::Polynomial<D>],
    expected: &[crate::Polynomial<D>],
    limits: &ComputeLimits,
) -> Result<usize, EnvelopeError> {
    let mut held = std::mem::size_of_val(expected);
    for (actual, expected) in actual.iter().zip(expected) {
        held = held.saturating_add(retained_bytes_with_limits(expected, limits)?);
        check(limits, held)?;
        if actual.terms.len() != expected.terms.len() {
            return Err(EnvelopeError::CertificateMismatch);
        }
        for (i, (a, b)) in actual.terms.iter().zip(&expected.terms).enumerate() {
            if i.is_multiple_of(crate::compute::TICK) {
                check(limits, held)?;
            }
            if a != b {
                return Err(EnvelopeError::CertificateMismatch);
            }
        }
    }
    Ok(held)
}

fn build_preflight<D: Domain>(
    input: &Ideal<D>,
    basis: &GroebnerBasis<D>,
    certificate: Option<&[u8]>,
    limits: &ComputeLimits,
) -> Result<usize, EnvelopeError> {
    check(limits, 0)?;
    if input.ring() != basis.ring() {
        return Err(EnvelopeError::RingMismatch);
    }
    let held = source_bytes_with_limits(input, basis, limits)?
        .saturating_add(certificate.map_or(0, <[u8]>::len));
    check(limits, held)?;
    let rendered =
        rendered_bytes_with_limits(input.generators().iter().chain(basis.iter()), limits)?;
    let metadata = record_metadata_bytes_with_limits(input.ring(), certificate, limits)?;
    check(
        limits,
        held.saturating_add(rendered).saturating_add(metadata),
    )?;
    Ok(held)
}

fn source_bytes_with_limits<D: Domain>(
    input: &Ideal<D>,
    basis: &GroebnerBasis<D>,
    limits: &ComputeLimits,
) -> Result<usize, EnvelopeError> {
    check(limits, 0)?;
    let mut names = 0usize;
    for (index, name) in input.ring().variables().iter().enumerate() {
        if index.is_multiple_of(crate::compute::TICK) {
            check(limits, names)?;
        }
        names = names
            .saturating_add(name.capacity())
            .saturating_add(size_of::<String>());
    }
    let mut bytes = names.saturating_mul(2);
    for (index, polynomial) in input.generators().iter().chain(basis.iter()).enumerate() {
        if index.is_multiple_of(crate::compute::TICK) {
            check(limits, bytes)?;
        }
        bytes = bytes
            .saturating_add(retained_bytes_with_limits(polynomial, limits)?)
            .saturating_add(size_of::<crate::Polynomial<D>>());
    }
    check(limits, bytes)?;
    Ok(bytes)
}

fn rendered_bytes_with_limits<'a, D: Domain + 'a>(
    polynomials: impl Iterator<Item = &'a crate::Polynomial<D>>,
    limits: &ComputeLimits,
) -> Result<usize, EnvelopeError> {
    check(limits, 0)?;
    let mut bytes = 0usize;
    for (index, polynomial) in polynomials.enumerate() {
        if index.is_multiple_of(crate::compute::TICK) {
            check(limits, bytes)?;
        }
        bytes = bytes.saturating_add(render_bound_with_limits(polynomial, limits)?);
    }
    check(limits, bytes)?;
    Ok(bytes)
}

fn render_bound_with_limits<D: Domain>(
    polynomial: &crate::Polynomial<D>,
    limits: &ComputeLimits,
) -> Result<usize, EnvelopeError> {
    let retained = retained_bytes_with_limits(polynomial, limits)?;
    let spare = polynomial
        .terms
        .capacity()
        .saturating_sub(polynomial.terms.len())
        .saturating_mul(size_of::<crate::poly::Term<D>>());
    let names = polynomial.ring().variables().iter().enumerate().try_fold(
        0usize,
        |bytes, (index, name)| {
            if index.is_multiple_of(crate::compute::TICK) {
                check(limits, bytes)?;
            }
            Ok::<usize, EnvelopeError>(bytes.saturating_add(name.len()))
        },
    )?;
    let heap = retained.saturating_sub(spare);
    let bound = heap
        .saturating_mul(8)
        .saturating_add(names.saturating_mul(polynomial.terms.len()))
        .saturating_add(size_of::<String>() + 1);
    check(limits, bound)?;
    Ok(bound)
}

fn render<D: Domain>(
    polynomials: &[crate::Polynomial<D>],
    limits: &ComputeLimits,
    held: usize,
) -> Result<Vec<String>, EnvelopeError> {
    let mut bytes = held.saturating_add(polynomials.len().saturating_mul(size_of::<String>()));
    check(limits, bytes)?;
    let mut strings = Vec::with_capacity(polynomials.len());
    for polynomial in polynomials {
        check(
            limits,
            bytes.saturating_add(render_bound_with_limits(polynomial, limits)?),
        )?;
        let text = polynomial.to_string();
        bytes = bytes.saturating_add(text.capacity());
        check(limits, bytes)?;
        strings.push(text);
    }
    Ok(strings)
}

pub(super) fn retained_bytes_with_limits<D: Domain>(
    polynomial: &crate::Polynomial<D>,
    limits: &ComputeLimits,
) -> Result<usize, EnvelopeError> {
    check(limits, 0)?;
    let mut bytes = size_of::<crate::poly::Term<D>>()
        .saturating_mul(polynomial.terms.capacity())
        .saturating_add(
            crate::poly::heap_exps_bytes(polynomial.ring().nvars())
                .saturating_mul(polynomial.terms.len()),
        );
    for (index, (coefficient, _)) in polynomial.terms().enumerate() {
        if index.is_multiple_of(crate::compute::TICK) {
            check(limits, bytes)?;
        }
        bytes = bytes.saturating_add(polynomial.ring().ops().heap_bytes(coefficient));
    }
    check(limits, bytes)?;
    Ok(bytes)
}

fn stopped(stop: crate::compute::RunError) -> EnvelopeError {
    match stop.reported() {
        ComputeError::MemoryLimitExceeded => EnvelopeError::MemoryLimitExceeded,
        _ => EnvelopeError::Timeout,
    }
}

fn check(limits: &ComputeLimits, bytes: usize) -> Result<(), EnvelopeError> {
    if let Some(stop) = limits.stop() {
        return Err(stopped(stop));
    }
    if limits.memory.is_some_and(|cap| bytes > cap) {
        return Err(EnvelopeError::MemoryLimitExceeded);
    }
    Ok(())
}
