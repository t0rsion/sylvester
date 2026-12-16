//! Certificate emission for the `sylv-gb-cert-v3` contract.
//!
//! This module is untrusted. It writes the canonical bytes of
//! `docs/certificate-v3.md` from rational polynomials and the bytes of one
//! prime field certificate. It never imports `crate::verify`: the caller
//! hands the bytes to the independent verifier.
//!
//! The writer does not check the claim. It writes the lists it is given, in
//! the order it is given them, and the verifier accepts or rejects them.

use std::collections::BTreeMap;
use std::collections::btree_map::Entry;
use std::mem::size_of;

use num_bigint::Sign;
use num_rational::BigRational;

use crate::compute::{ComputeError, ComputeLimits, RunError};
use crate::poly::{Exps, Monomial, Polynomial, heap_exps_bytes};
use crate::ring::Rationals;

/// The eight magic bytes: `SYLVQB`, format 3, revision 0.
const MAGIC: [u8; 8] = [0x53, 0x59, 0x4c, 0x56, 0x51, 0x42, 0x03, 0x00];
const SCHEMA: &[u8] = b"sylv-gb-cert-v3";
const ORDER: &[u8] = b"grevlex-v1";

/// The two kinds of the contract.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Kind {
    /// Kind 0: homogeneous input.
    Homogeneous,
    /// Kind 1: affine input, certified through homogenization.
    Affine,
}

/// What one certificate holds.
pub(crate) struct Parts<'a> {
    pub(crate) kind: Kind,
    /// The variable count `n` of the header. The input and the basis are
    /// polynomials in these variables.
    pub(crate) nvars: usize,
    /// The input list, in the caller's order, zeros and duplicates in
    /// place.
    pub(crate) input: &'a [Polynomial<Rationals>],
    /// The claimed basis, strictly descending and monic.
    pub(crate) basis: &'a [Polynomial<Rationals>],
    /// The auxiliary basis `H` in `n + 1` variables. Empty in kind 0.
    pub(crate) auxiliary: &'a [Polynomial<Rationals>],
    /// The bytes of one prime field certificate.
    pub(crate) prime: &'a [u8],
}

/// Write one certificate.
///
/// `held` is what the caller already retains. The writer stops at the
/// deadline or the cancellation flag, and when its own data would pass the
/// memory limit.
pub(crate) fn write(
    parts: &Parts<'_>,
    limits: &ComputeLimits,
    held: usize,
) -> Result<Vec<u8>, RunError> {
    let width = parts.nvars + usize::from(parts.kind == Kind::Affine);
    let mut meter = Meter {
        limits,
        held,
        width,
    };
    meter.poll()?;
    let pool = Pool::build(parts, &mut meter)?;

    let sections = put_sections(parts, &pool, &mut meter)?;

    let body = sections
        .iter()
        .map(Vec::len)
        .fold(parts.prime.len(), usize::saturating_add);
    meter.hold_bytes(body.saturating_add(HEADER_MAX))?;
    let mut out = Vec::with_capacity(body + HEADER_MAX);
    out.extend_from_slice(&MAGIC);
    put_string(&mut out, SCHEMA);
    put_string(&mut out, ORDER);
    put_varint(&mut out, u64::from(parts.kind == Kind::Affine));
    put_varint(&mut out, parts.nvars as u64);
    for section in &sections {
        put_varint(&mut out, section.len() as u64);
    }
    put_varint(&mut out, parts.prime.len() as u64);
    for section in &sections {
        out.extend_from_slice(section);
    }
    out.extend_from_slice(parts.prime);
    meter.poll()?;
    Ok(out)
}

/// Encode the pool, the input, the basis, and the auxiliary basis (kind 1
/// only) as the four sections, in that order.
fn put_sections(
    parts: &Parts<'_>,
    pool: &Pool,
    meter: &mut Meter<'_>,
) -> Result<[Vec<u8>; 4], RunError> {
    let mut sections: [Vec<u8>; 4] = Default::default();
    put_pool(&mut sections[0], pool, meter)?;
    put_polys(&mut sections[1], parts.input, pool, meter)?;
    put_polys(&mut sections[2], parts.basis, pool, meter)?;
    if parts.kind == Kind::Affine {
        put_polys(&mut sections[3], parts.auxiliary, pool, meter)?;
    }
    Ok(sections)
}

/// An upper bound on the header: the magic, two strings, the kind, the
/// variable count, and five section lengths of at most ten bytes each.
const HEADER_MAX: usize = 128;

/// The deadline and memory meter of one write.
struct Meter<'a> {
    limits: &'a ComputeLimits,
    held: usize,
    width: usize,
}

impl Meter<'_> {
    fn poll(&self) -> Result<(), RunError> {
        match self.limits.stop() {
            Some(stop) => Err(stop),
            None => Ok(()),
        }
    }

    fn hold_bytes(&mut self, bytes: usize) -> Result<(), RunError> {
        self.held = self.held.saturating_add(bytes);
        match self.limits.memory {
            Some(limit) if self.held > limit => {
                Err(RunError::Compute(ComputeError::MemoryLimitExceeded))
            }
            _ => Ok(()),
        }
    }

    /// Charge one pool monomial: the key and its map slot.
    fn hold_monomial(&mut self) -> Result<(), RunError> {
        self.hold_bytes(
            size_of::<Monomial>()
                .saturating_add(heap_exps_bytes(self.width))
                .saturating_add(size_of::<u32>()),
        )
    }
}

/// The pool: every monomial the lists reference, ascending under grevlex.
///
/// The map is ordered by the crate's grevlex comparison, so iteration gives
/// the strictly ascending pool the contract asks for.
struct Pool {
    index: BTreeMap<Monomial, u32>,
    width: usize,
}

impl Pool {
    fn build(parts: &Parts<'_>, meter: &mut Meter<'_>) -> Result<Self, RunError> {
        let width = meter.width;
        let mut index: BTreeMap<Monomial, u32> = BTreeMap::new();
        // Kind 0 never writes the auxiliary list, so its monomials would
        // sit in the pool unreferenced.
        let auxiliary: &[Polynomial<Rationals>] = match parts.kind {
            Kind::Affine => parts.auxiliary,
            Kind::Homogeneous => &[],
        };
        for (position, poly) in [parts.input, parts.basis, auxiliary]
            .into_iter()
            .flatten()
            .enumerate()
        {
            if let Some(stop) = meter.limits.stop_every(position) {
                return Err(stop);
            }
            for term in &poly.terms {
                let mono = padded(&term.mono, width);
                if let Entry::Vacant(slot) = index.entry(mono) {
                    meter.hold_monomial()?;
                    slot.insert(0);
                }
            }
        }
        for (position, slot) in index.values_mut().enumerate() {
            *slot =
                u32::try_from(position).map_err(|_| RunError::Compute(ComputeError::IndexLimit))?;
        }
        Ok(Pool { index, width })
    }

    fn at(&self, mono: &Monomial) -> u32 {
        *self
            .index
            .get(&padded(mono, self.width))
            .expect("the pool holds every monomial the lists reference")
    }
}

/// The monomial with zero exponents appended up to `width`.
///
/// Kind 1 appends the exponent of the homogenizing variable, which is zero
/// in the input and the basis.
fn padded(mono: &Monomial, width: usize) -> Monomial {
    let mut exps: Exps = mono.exps.clone();
    exps.resize(width, 0);
    Monomial::from_exps(exps)
}

/// Write the pool section. Each monomial charges its encoded size before
/// it is written.
fn put_pool(out: &mut Vec<u8>, pool: &Pool, meter: &mut Meter<'_>) -> Result<(), RunError> {
    meter.hold_bytes(varint_len(pool.index.len() as u64))?;
    put_varint(out, pool.index.len() as u64);
    for (position, mono) in pool.index.keys().enumerate() {
        if let Some(stop) = meter.limits.stop_every(position) {
            return Err(stop);
        }
        let support = mono.exps.iter().filter(|&&exp| exp != 0).count();
        let mut size = varint_len(support as u64);
        for (variable, &exp) in mono.exps.iter().enumerate() {
            if exp != 0 {
                size += varint_len(variable as u64) + varint_len(u64::from(exp));
            }
        }
        meter.hold_bytes(size)?;
        out.reserve(size);
        put_varint(out, support as u64);
        for (variable, &exp) in mono.exps.iter().enumerate() {
            if exp != 0 {
                put_varint(out, variable as u64);
                put_varint(out, u64::from(exp));
            }
        }
    }
    Ok(())
}

/// Write one polynomial list. Each polynomial and each term charges its
/// encoded size before it is written.
fn put_polys(
    out: &mut Vec<u8>,
    polys: &[Polynomial<Rationals>],
    pool: &Pool,
    meter: &mut Meter<'_>,
) -> Result<(), RunError> {
    meter.hold_bytes(varint_len(polys.len() as u64))?;
    put_varint(out, polys.len() as u64);
    for (position, poly) in polys.iter().enumerate() {
        if let Some(stop) = meter.limits.stop_every(position) {
            return Err(stop);
        }
        meter.hold_bytes(varint_len(poly.terms.len() as u64))?;
        put_varint(out, poly.terms.len() as u64);
        for (count, term) in poly.terms.iter().rev().enumerate() {
            if let Some(stop) = meter.limits.stop_every(count) {
                return Err(stop);
            }
            let index = pool.at(&term.mono);
            let size = coefficient_len(&term.coeff) + varint_len(u64::from(index));
            meter.hold_bytes(size)?;
            out.reserve(size);
            put_coefficient(out, &term.coeff);
            put_varint(out, u64::from(index));
        }
    }
    Ok(())
}

/// The byte length of the canonical encoding of `value`.
fn varint_len(value: u64) -> usize {
    (64 - (value | 1).leading_zeros() as usize).div_ceil(7)
}

/// The byte length of [`put_coefficient`] for `value`.
fn coefficient_len(value: &BigRational) -> usize {
    let bytes = |bits: u64| usize::try_from(bits.div_ceil(8).max(1)).unwrap_or(usize::MAX);
    let numerator = bytes(value.numer().magnitude().bits());
    let denominator = bytes(value.denom().magnitude().bits());
    1usize
        .saturating_add(varint_len(numerator as u64))
        .saturating_add(numerator)
        .saturating_add(varint_len(denominator as u64))
        .saturating_add(denominator)
}

/// Write a coefficient by section 5.5 of the contract.
///
/// A `BigRational` is in lowest terms with a positive denominator, and a
/// term coefficient is nonzero, so this is the canonical encoding.
fn put_coefficient(out: &mut Vec<u8>, value: &BigRational) {
    let (sign, numerator) = value.numer().to_bytes_le();
    let (_, denominator) = value.denom().to_bytes_le();
    put_varint(out, u64::from(sign == Sign::Minus));
    put_string(out, &numerator);
    put_string(out, &denominator);
}

/// Append `value` in base-128 little-endian form, canonically.
fn put_varint(out: &mut Vec<u8>, value: u64) {
    let mut rest = value;
    while rest >= 0x80 {
        out.push((rest as u8) | 0x80);
        rest >>= 7;
    }
    out.push(rest as u8);
}

/// Append a length and that many bytes.
fn put_string(out: &mut Vec<u8>, text: &[u8]) {
    put_varint(out, text.len() as u64);
    out.extend_from_slice(text);
}
