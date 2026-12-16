//! Strict decoder for the canonical v3 binary encoding.
//!
//! The decoder reads the header, the monomial pool, the input section, the
//! basis section, and the auxiliary section of kind 1. It rejects every
//! non-canonical form that sections 5.1 to 5.8 of the contract name. The
//! prime section stays bytes.
//!
//! Every count and every length is compared against its cap and against the
//! bytes left in its section before the item it sizes is reserved.

use std::cmp::Ordering;

use super::bigint::{Integer, Natural, Rational};
use super::meter::Meter;
use super::poly::{MAX_EXP, QPoly, QTerm};
use crate::verify::{
    BinaryFault, Cap, CoefficientFault, CoefficientPart, Limits, Location, Mono, PolyFault,
    PoolFault, VerifyError,
};

/// The eight magic bytes: `SYLVQB`, format 3, revision 0.
const MAGIC: [u8; 8] = [0x53, 0x59, 0x4c, 0x56, 0x51, 0x42, 0x03, 0x00];

const SCHEMA: &str = "sylv-gb-cert-v3";
const ORDER: &str = "grevlex-v1";

/// The largest number of variables in the pool. Kind 1 adds one variable.
const MAX_WIDTH: u64 = 256;

/// The number of sections after the header: pool, input, basis, auxiliary,
/// prime.
pub(super) const SECTIONS: usize = 5;

/// The byte range of one section.
pub(super) type Range = (usize, usize);

/// The longest string an error carries.
const SHOWN: usize = 64;

/// A cursor over one byte range.
///
/// The cursor never reads past the end of its section, so a varint that
/// would cross a section boundary is a rejection.
pub(super) struct Reader<'a> {
    bytes: &'a [u8],
    pos: usize,
    end: usize,
}

impl<'a> Reader<'a> {
    pub(super) fn new(bytes: &'a [u8], range: Range) -> Self {
        Reader {
            bytes,
            pos: range.0,
            end: range.1,
        }
    }

    fn fail<T>(&self, reason: BinaryFault) -> Result<T, VerifyError> {
        Err(VerifyError::MalformedBinary {
            reason,
            offset: self.pos,
        })
    }

    fn remaining(&self) -> usize {
        self.end - self.pos
    }

    fn byte(&mut self, meter: &mut Meter) -> Result<u8, VerifyError> {
        if self.pos >= self.end {
            return self.fail(BinaryFault::Truncated);
        }
        meter.charge(1)?;
        let byte = self.bytes[self.pos];
        self.pos += 1;
        Ok(byte)
    }

    /// Read one canonical varint.
    fn varint(&mut self, meter: &mut Meter) -> Result<u64, VerifyError> {
        let start = self.pos;
        let mut value: u64 = 0;
        let mut shift = 0u32;
        let mut length = 0u32;
        loop {
            let byte = self.byte(meter)?;
            length += 1;
            if length == 10 {
                if byte & 0x80 != 0 {
                    return Err(VerifyError::MalformedBinary {
                        reason: BinaryFault::VarintTooLong,
                        offset: start,
                    });
                }
                if byte != 0x01 {
                    return Err(VerifyError::MalformedBinary {
                        reason: BinaryFault::VarintOverflow,
                        offset: start,
                    });
                }
            }
            value |= u64::from(byte & 0x7f) << shift;
            if byte & 0x80 == 0 {
                if length > 1 && byte == 0 {
                    return Err(VerifyError::MalformedBinary {
                        reason: BinaryFault::NonMinimalVarint,
                        offset: start,
                    });
                }
                return Ok(value);
            }
            shift += 7;
        }
    }

    /// Read a length-prefixed byte string.
    fn string(&mut self, meter: &mut Meter) -> Result<&'a [u8], VerifyError> {
        let length = self.varint(meter)?;
        if length > self.remaining() as u64 {
            return self.fail(BinaryFault::Truncated);
        }
        self.take(length as usize, meter)
    }

    /// Read `length` bytes. The caller has checked the length against the
    /// bytes left in the section.
    fn take(&mut self, length: usize, meter: &mut Meter) -> Result<&'a [u8], VerifyError> {
        meter.charge(length as u64)?;
        let slice = &self.bytes[self.pos..self.pos + length];
        self.pos += length;
        Ok(slice)
    }

    /// Reject a section that leaves bytes unread inside its range.
    fn finish(&self) -> Result<(), VerifyError> {
        if self.pos != self.end {
            return self.fail(BinaryFault::SectionNotConsumed);
        }
        Ok(())
    }

    /// Read a count and compare it with its cap and with the bytes left,
    /// since every item takes at least one byte.
    fn count(&mut self, meter: &mut Meter, limit: usize, cap: Cap) -> Result<usize, VerifyError> {
        let value = self.varint(meter)?;
        if value > limit as u64 {
            return Err(VerifyError::CapExceeded { cap, limit });
        }
        self.within(value as usize)?;
        Ok(value as usize)
    }

    fn within(&self, items: usize) -> Result<(), VerifyError> {
        if items > self.remaining() {
            return self.fail(BinaryFault::Truncated);
        }
        Ok(())
    }
}

/// The header of a v3 certificate.
pub(super) struct Header {
    /// 0 for homogeneous input, 1 for affine input.
    pub(super) kind: u8,
    /// The variable count `n` of the header.
    pub(super) nvars: usize,
    /// The variable count of the pool: `n` for kind 0, `n + 1` for kind 1.
    pub(super) width: usize,
    pub(super) sections: [Range; SECTIONS],
}

/// Decode the header and split the byte string into its five sections.
pub(super) fn header(bytes: &[u8], meter: &mut Meter) -> Result<Header, VerifyError> {
    check_magic(bytes, meter)?;
    let mut reader = Reader::new(bytes, (MAGIC.len(), bytes.len()));
    expect_string(&mut reader, meter, "schema", SCHEMA)?;
    expect_string(&mut reader, meter, "order", ORDER)?;
    let (kind, nvars) = kind_and_nvars(&mut reader, meter)?;
    let (lengths, total) = section_lengths(&mut reader, meter)?;
    check_layout(&reader, bytes.len(), kind, (&lengths, total))?;
    let mut sections = [(0usize, 0usize); SECTIONS];
    let mut at = reader.pos;
    for (range, length) in sections.iter_mut().zip(lengths) {
        *range = (at, at + length as usize);
        at = range.1;
    }
    Ok(Header {
        kind: kind as u8,
        nvars: nvars as usize,
        width: (nvars + kind) as usize,
        sections,
    })
}

/// The kind and the variable count of the header, each checked on read.
fn kind_and_nvars(reader: &mut Reader<'_>, meter: &mut Meter) -> Result<(u64, u64), VerifyError> {
    let kind = reader.varint(meter)?;
    if kind > 1 {
        return Err(VerifyError::Kind { found: kind });
    }
    let nvars = reader.varint(meter)?;
    let max = MAX_WIDTH - kind;
    if nvars > max {
        return Err(VerifyError::Nvars { found: nvars, max });
    }
    Ok((kind, nvars))
}

/// The five section lengths and their sum. A sum past `u64` is an overflow
/// error.
fn section_lengths(
    reader: &mut Reader<'_>,
    meter: &mut Meter,
) -> Result<([u64; SECTIONS], u64), VerifyError> {
    let mut lengths = [0u64; SECTIONS];
    let mut total: u64 = 0;
    for slot in &mut lengths {
        *slot = reader.varint(meter)?;
        total = match total.checked_add(*slot) {
            Some(sum) => sum,
            None => {
                return Err(VerifyError::MalformedBinary {
                    reason: BinaryFault::Overflow {
                        what: "the sum of the section lengths",
                    },
                    offset: reader.pos,
                });
            }
        };
    }
    Ok((lengths, total))
}

/// The section lengths fill the rest of the input, and a kind 0
/// certificate has an empty auxiliary section.
fn check_layout(
    reader: &Reader<'_>,
    len: usize,
    kind: u64,
    (lengths, total): (&[u64; SECTIONS], u64),
) -> Result<(), VerifyError> {
    if (reader.pos as u64).checked_add(total) != Some(len as u64) {
        return Err(VerifyError::MalformedBinary {
            reason: BinaryFault::SectionLengths,
            offset: reader.pos,
        });
    }
    if kind == 0 && lengths[3] != 0 {
        return Err(VerifyError::MalformedBinary {
            reason: BinaryFault::AuxiliaryLength,
            offset: reader.pos,
        });
    }
    Ok(())
}

fn check_magic(bytes: &[u8], meter: &mut Meter) -> Result<(), VerifyError> {
    if bytes.len() < MAGIC.len() {
        return Err(VerifyError::MalformedBinary {
            reason: BinaryFault::Truncated,
            offset: bytes.len(),
        });
    }
    meter.charge(MAGIC.len() as u64)?;
    if bytes[..MAGIC.len()] != MAGIC {
        if bytes[..6] == MAGIC[..6] {
            return Err(VerifyError::MalformedBinary {
                reason: BinaryFault::RationalVersion {
                    format: bytes[6],
                    revision: bytes[7],
                },
                offset: 6,
            });
        }
        return Err(VerifyError::MalformedBinary {
            reason: BinaryFault::RationalMagic,
            offset: 0,
        });
    }
    Ok(())
}

fn expect_string(
    reader: &mut Reader<'_>,
    meter: &mut Meter,
    what: &'static str,
    expected: &'static str,
) -> Result<(), VerifyError> {
    let found = reader.string(meter)?;
    if found != expected.as_bytes() {
        let shown = &found[..found.len().min(SHOWN)];
        return Err(VerifyError::Contract {
            what,
            found: String::from_utf8_lossy(shown).into_owned(),
            expected,
        });
    }
    Ok(())
}

/// The monomial pool, held sparsely, with one mark per entry.
pub(super) struct Pool {
    entries: Vec<(u32, u32)>,
    starts: Vec<usize>,
    degrees: Vec<u64>,
    used: Vec<bool>,
    nvars: usize,
    /// The live bytes charged for the vectors above.
    charged: usize,
}

/// The bytes one pool entry holds in the per-monomial vectors: a start
/// offset, a degree, and a mark.
const PER_MONOMIAL_BYTES: usize = size_of::<usize>() + size_of::<u64>() + size_of::<bool>();

impl Pool {
    fn support(&self, index: usize) -> &[(u32, u32)] {
        &self.entries[self.starts[index]..self.starts[index + 1]]
    }

    /// Mark an entry as referenced and return its dense monomial.
    ///
    /// The charge covers the support read and the dense copy.
    fn take(&mut self, index: u64, meter: &mut Meter) -> Result<Mono, VerifyError> {
        if index >= self.used.len() as u64 {
            return Err(VerifyError::IndexOutOfRange {
                what: "pool index",
                index,
                bound: self.used.len(),
            });
        }
        let index = index as usize;
        meter.charge(1 + self.nvars as u64)?;
        self.used[index] = true;
        let mut exps = vec![0u32; self.nvars];
        for &(variable, exponent) in self.support(index) {
            exps[variable as usize] = exponent;
        }
        Ok(Mono::new(exps))
    }

    /// Return an error if an entry has no reference.
    fn check_referenced(&self, meter: &mut Meter) -> Result<(), VerifyError> {
        for (index, used) in self.used.iter().enumerate() {
            meter.charge(1)?;
            if !used {
                return Err(VerifyError::Pool {
                    index,
                    fault: PoolFault::Unreferenced,
                });
            }
        }
        Ok(())
    }
}

/// Compare two sparse monomials under grevlex.
fn cmp_sparse(a: &[(u32, u32)], degree_a: u64, b: &[(u32, u32)], degree_b: u64) -> Ordering {
    match degree_a.cmp(&degree_b) {
        Ordering::Equal => {}
        other => return other,
    }
    let (mut i, mut j) = (a.len(), b.len());
    loop {
        match (i > 0, j > 0) {
            (false, false) => return Ordering::Equal,
            (true, false) => return Ordering::Less,
            (false, true) => return Ordering::Greater,
            (true, true) => {
                let (va, ea) = a[i - 1];
                let (vb, eb) = b[j - 1];
                match va.cmp(&vb) {
                    Ordering::Greater => return Ordering::Less,
                    Ordering::Less => return Ordering::Greater,
                    Ordering::Equal => match ea.cmp(&eb) {
                        Ordering::Equal => {
                            i -= 1;
                            j -= 1;
                        }
                        other => return other.reverse(),
                    },
                }
            }
        }
    }
}

/// Decode the monomial pool.
pub(super) fn pool(
    reader: &mut Reader<'_>,
    nvars: usize,
    limits: &Limits,
    meter: &mut Meter,
) -> Result<Pool, VerifyError> {
    let count = reader.count(meter, limits.max_pool_monomials, Cap::PoolMonomials)?;
    let charged = count.saturating_add(1).saturating_mul(PER_MONOMIAL_BYTES);
    meter.hold_live(charged)?;
    let mut pool = Pool {
        entries: Vec::new(),
        starts: Vec::with_capacity(count + 1),
        degrees: Vec::with_capacity(count),
        used: vec![false; count],
        nvars,
        charged,
    };
    pool.starts.push(0);
    for index in 0..count {
        pool_monomial(reader, &mut pool, index, limits, meter)?;
    }
    reader.finish()?;
    Ok(pool)
}

/// Decode the monomial `index` of the pool and check that it follows its
/// predecessor.
fn pool_monomial(
    reader: &mut Reader<'_>,
    pool: &mut Pool,
    index: usize,
    limits: &Limits,
    meter: &mut Meter,
) -> Result<(), VerifyError> {
    let nvars = pool.nvars;
    let support = pool_support(reader, index, nvars, meter)?;
    if pool.entries.len().saturating_add(support) > limits.max_pool_entries {
        return Err(VerifyError::CapExceeded {
            cap: Cap::PoolEntries,
            limit: limits.max_pool_entries,
        });
    }
    reader.within(support)?;
    meter.hold_live(support.saturating_mul(size_of::<(u32, u32)>()))?;
    pool.charged = pool
        .charged
        .saturating_add(support.saturating_mul(size_of::<(u32, u32)>()));
    let start = pool.entries.len();
    let mut degree = 0u64;
    for _ in 0..support {
        let entry = pool_entry(
            reader,
            index,
            pool.entries[start..].last().copied(),
            nvars,
            meter,
        )?;
        degree += u64::from(entry.1);
        pool.entries.push(entry);
    }
    pool.starts.push(pool.entries.len());
    pool.degrees.push(degree);
    if index > 0 {
        check_ascending(pool, index, support, meter)?;
    }
    Ok(())
}

/// The support size of a pool monomial, charged on read.
fn pool_support(
    reader: &mut Reader<'_>,
    index: usize,
    nvars: usize,
    meter: &mut Meter,
) -> Result<usize, VerifyError> {
    let support = reader.varint(meter)?;
    if support > nvars as u64 {
        return Err(VerifyError::Pool {
            index,
            fault: PoolFault::SupportTooLarge {
                found: support,
                max: nvars,
            },
        });
    }
    let support = support as usize;
    meter.charge(1 + support as u64)?;
    Ok(support)
}

/// Check that pool monomial `index` is strictly above the one before it.
fn check_ascending(
    pool: &Pool,
    index: usize,
    support: usize,
    meter: &mut Meter,
) -> Result<(), VerifyError> {
    let order = cmp_sparse(
        pool.support(index - 1),
        pool.degrees[index - 1],
        pool.support(index),
        pool.degrees[index],
    );
    meter.charge(2 + (pool.support(index - 1).len() + support) as u64)?;
    if order != Ordering::Less {
        return Err(VerifyError::Pool {
            index,
            fault: PoolFault::NotAscending,
        });
    }
    Ok(())
}

fn pool_entry(
    reader: &mut Reader<'_>,
    index: usize,
    previous: Option<(u32, u32)>,
    nvars: usize,
    meter: &mut Meter,
) -> Result<(u32, u32), VerifyError> {
    let variable = reader.varint(meter)?;
    if variable >= nvars as u64 {
        return Err(VerifyError::Pool {
            index,
            fault: PoolFault::VariableOutOfRange { variable },
        });
    }
    if previous.is_some_and(|(last, _)| variable <= u64::from(last)) {
        return Err(VerifyError::Pool {
            index,
            fault: PoolFault::VariableNotIncreasing,
        });
    }
    let exponent = reader.varint(meter)?;
    if exponent == 0 {
        return Err(VerifyError::Pool {
            index,
            fault: PoolFault::ExponentZero,
        });
    }
    if exponent > u64::from(MAX_EXP) {
        return Err(VerifyError::Pool {
            index,
            fault: PoolFault::ExponentTooLarge { exponent },
        });
    }
    Ok((variable as u32, exponent as u32))
}

/// Read one magnitude: a length, then that many little-endian bytes.
fn magnitude<'a>(
    reader: &mut Reader<'a>,
    meter: &mut Meter,
    at: Location,
    term: usize,
    part: CoefficientPart,
) -> Result<&'a [u8], VerifyError> {
    let fault = |fault| VerifyError::Coefficient { at, term, fault };
    let length = reader.varint(meter)?;
    if length == 0 {
        return Err(fault(CoefficientFault::LengthZero { part }));
    }
    let length = usize::try_from(length).unwrap_or(usize::MAX);
    meter.check_coefficient(length)?;
    reader.within(length)?;
    let bytes = reader.take(length, meter)?;
    if bytes.last() == Some(&0) {
        return Err(fault(if length == 1 {
            CoefficientFault::Zero { part }
        } else {
            CoefficientFault::HighZeroByte { part }
        }));
    }
    Ok(bytes)
}

/// Decode one canonical rational coefficient, section 5.5.
fn coefficient(
    reader: &mut Reader<'_>,
    meter: &mut Meter,
    at: Location,
    term: usize,
) -> Result<Rational, VerifyError> {
    let fault = |fault| VerifyError::Coefficient { at, term, fault };
    let sign = reader.varint(meter)?;
    if sign > 1 {
        return Err(fault(CoefficientFault::Sign { found: sign }));
    }
    let numerator = magnitude(reader, meter, at, term, CoefficientPart::Numerator)?;
    let denominator = magnitude(reader, meter, at, term, CoefficientPart::Denominator)?;
    meter.hold_live(meter.term_price_of_bytes(numerator.len(), denominator.len()))?;
    let (Some(numerator), Some(denominator)) = (
        Natural::from_le_bytes(numerator),
        Natural::from_le_bytes(denominator),
    ) else {
        return Err(fault(CoefficientFault::HighZeroByte {
            part: CoefficientPart::Numerator,
        }));
    };
    Rational::from_reduced(
        Integer::from_sign_magnitude(sign == 1, numerator),
        denominator,
        &mut |units| meter.charge(units),
    )?
    .ok_or_else(|| fault(CoefficientFault::NotLowestTerms))
}

/// The running term total and the shared state of one section decode.
pub(super) struct Decoder<'a> {
    pub(super) limits: &'a Limits,
    pub(super) meter: &'a mut Meter,
    pub(super) terms_total: usize,
}

impl Decoder<'_> {
    fn poly(
        &mut self,
        reader: &mut Reader<'_>,
        pool: &mut Pool,
        at: Location,
    ) -> Result<QPoly, VerifyError> {
        let count = reader.varint(self.meter)?;
        if count > self.limits.max_terms_per_poly as u64 {
            return Err(VerifyError::CapExceeded {
                cap: Cap::TermsPerPolynomial,
                limit: self.limits.max_terms_per_poly,
            });
        }
        let count = count as usize;
        self.terms_total = self.terms_total.saturating_add(count);
        if self.terms_total > self.limits.max_total_terms {
            return Err(VerifyError::CapExceeded {
                cap: Cap::TotalTerms,
                limit: self.limits.max_total_terms,
            });
        }
        reader.within(count)?;
        let mut terms: Vec<QTerm> = Vec::new();
        let mut previous: Option<u64> = None;
        for term in 0..count {
            let coeff = coefficient(reader, self.meter, at, term)?;
            let index = reader.varint(self.meter)?;
            if previous.is_some_and(|last| index >= last) {
                return Err(VerifyError::Polynomial {
                    at,
                    fault: PolyFault::NotDescending { term },
                });
            }
            let mono = pool.take(index, self.meter)?;
            terms.push(QTerm { coeff, mono });
            previous = Some(index);
        }
        Ok(QPoly { terms })
    }

    fn polys(
        &mut self,
        reader: &mut Reader<'_>,
        pool: &mut Pool,
        limit: usize,
        cap: Cap,
        location: fn(usize) -> Location,
    ) -> Result<Vec<QPoly>, VerifyError> {
        let count = reader.count(self.meter, limit, cap)?;
        self.meter
            .hold_live(count.saturating_mul(size_of::<QPoly>()))?;
        let mut polys = Vec::with_capacity(count);
        for index in 0..count {
            polys.push(self.poly(reader, pool, location(index))?);
        }
        reader.finish()?;
        Ok(polys)
    }
}

/// The sections a decode produced.
pub(super) struct Sections {
    pub(super) input: Vec<QPoly>,
    pub(super) basis: Vec<QPoly>,
    pub(super) auxiliary: Vec<QPoly>,
    auxiliary_bytes: usize,
}

impl Sections {
    /// The public result retains only the input and basis.
    pub(super) fn into_lists(self, meter: &mut Meter) -> (Vec<QPoly>, Vec<QPoly>) {
        drop(self.auxiliary);
        meter.release_live(self.auxiliary_bytes);
        (self.input, self.basis)
    }
}

/// Decode the pool, the input, and the basis, then check that every pool
/// entry has a reference.
pub(super) fn sections(
    bytes: &[u8],
    header: &Header,
    limits: &Limits,
    meter: &mut Meter,
) -> Result<Sections, VerifyError> {
    let mut pool = pool(
        &mut Reader::new(bytes, header.sections[0]),
        header.width,
        limits,
        meter,
    )?;
    meter.poll()?;
    let mut decoder = Decoder {
        limits,
        meter,
        terms_total: 0,
    };
    let lists = decode_lists(&mut decoder, bytes, header, &mut pool)?;
    decoder.meter.poll()?;
    pool.check_referenced(decoder.meter)?;
    decoder.meter.poll()?;
    let charged = pool.charged;
    drop(pool);
    decoder.meter.release_live(charged);
    Ok(lists)
}

/// Decode the input, the basis, and for kind 1 the auxiliary basis, with a
/// poll after each list.
fn decode_lists(
    decoder: &mut Decoder<'_>,
    bytes: &[u8],
    header: &Header,
    pool: &mut Pool,
) -> Result<Sections, VerifyError> {
    let limits = decoder.limits;
    let input = decoder.polys(
        &mut Reader::new(bytes, header.sections[1]),
        pool,
        limits.max_input_polys,
        Cap::InputPolynomials,
        Location::Input,
    )?;
    decoder.meter.poll()?;
    let basis = decoder.polys(
        &mut Reader::new(bytes, header.sections[2]),
        pool,
        limits.max_basis,
        Cap::BasisElements,
        Location::Basis,
    )?;
    decoder.meter.poll()?;
    let before = decoder.meter.live();
    let auxiliary = if header.kind == 1 {
        decoder.polys(
            &mut Reader::new(bytes, header.sections[3]),
            pool,
            limits.max_basis,
            Cap::BasisElements,
            Location::Auxiliary,
        )?
    } else {
        Vec::new()
    };
    Ok(Sections {
        input,
        basis,
        auxiliary,
        auxiliary_bytes: decoder.meter.live() - before,
    })
}
