use std::io::{self, Read, Write};

use serde::de::{
    Deserialize, Deserializer, Error, IntoDeserializer, MapAccess, Visitor,
    value::MapAccessDeserializer,
};

use crate::compute::ComputeLimits;

use super::{ClaimedProvenance, EnvelopeDomain, EnvelopeError, ResultEnvelope, check};

pub(super) const CHUNK: usize = 8 * 1024;

/// Derived struct decoders also accept positional arrays. The record and
/// its domain require named fields.
pub(super) struct Object<T>(pub(super) T);

impl<'de, T: Deserialize<'de>> Deserialize<'de> for Object<T> {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        struct Fields<T>(std::marker::PhantomData<T>);

        impl<'de, T: Deserialize<'de>> Visitor<'de> for Fields<T> {
            type Value = Object<T>;

            fn expecting(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
                f.write_str("a JSON object")
            }

            fn visit_map<A: MapAccess<'de>>(self, map: A) -> Result<Object<T>, A::Error> {
                T::deserialize(MapAccessDeserializer::new(map)).map(Object)
            }
        }

        deserializer.deserialize_map(Fields(std::marker::PhantomData))
    }
}

impl<'de> Deserialize<'de> for EnvelopeDomain {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        // An internally tagged unit variant ignores extra fields and buffers
        // their values. Decode each field at its declared type instead.
        #[derive(serde::Deserialize)]
        #[serde(deny_unknown_fields)]
        struct Domain {
            kind: String,
            #[serde(default, deserialize_with = "modulus")]
            modulus: Option<u64>,
        }

        fn modulus<'de, D: Deserializer<'de>>(de: D) -> Result<Option<u64>, D::Error> {
            u64::deserialize(de).map(Some)
        }

        let Object(Domain { kind, modulus }) = Object::deserialize(deserializer)?;
        match (kind.as_str(), modulus) {
            ("prime_field", Some(modulus)) => Ok(Self::PrimeField { modulus }),
            ("rationals", None) => Ok(Self::Rationals),
            ("prime_field", None) => Err(D::Error::missing_field("modulus")),
            ("rationals", Some(_)) => Err(D::Error::unknown_field("modulus", &["kind"])),
            _ => Err(D::Error::unknown_variant(
                &kind,
                &["prime_field", "rationals"],
            )),
        }
    }
}

pub(super) fn claim<'de, D: Deserializer<'de>>(de: D) -> Result<ClaimedProvenance, D::Error> {
    ClaimedProvenance::deserialize(String::deserialize(de)?.into_deserializer())
}

pub(super) fn read_estimate(
    bytes: &[u8],
    buffer: usize,
    limits: &ComputeLimits,
) -> Result<usize, EnvelopeError> {
    // The three string lists and one byte list are the only variable-length
    // collections. Reserve their initial capacities and allow for decoder
    // scratch, string contents, and vector growth during reallocation.
    let mut held = size_of::<ResultEnvelope>()
        .saturating_add(buffer)
        .saturating_add(12 * size_of::<String>() + 8)
        .saturating_add(bytes.len().saturating_mul(4));
    check(limits, held)?;
    if limits.memory.is_some() {
        for chunk in bytes.chunks(CHUNK) {
            // Each string needs two quotes. Escaped quotes only raise the bound.
            let quotes = chunk.iter().filter(|&&byte| byte == b'"').count();
            held = held.saturating_add(quotes * 2 * size_of::<String>());
            check(limits, held)?;
        }
    }
    Ok(held)
}

fn stopped_io(error: &EnvelopeError) -> io::Error {
    io::Error::other(error.to_string())
}

pub(super) struct BudgetReader<'a> {
    bytes: &'a [u8],
    position: usize,
    limits: &'a ComputeLimits,
    stopped: Option<EnvelopeError>,
}

impl<'a> BudgetReader<'a> {
    pub(super) fn new(bytes: &'a [u8], limits: &'a ComputeLimits) -> Self {
        Self {
            bytes,
            position: 0,
            limits,
            stopped: None,
        }
    }

    pub(super) fn take_stop(&mut self) -> Option<EnvelopeError> {
        self.stopped.take()
    }

    fn poll(&mut self) -> io::Result<()> {
        if let Some(error) = &self.stopped {
            return Err(stopped_io(error));
        }
        match check(self.limits, 0) {
            Ok(()) => Ok(()),
            Err(error) => {
                self.stopped = Some(error.clone());
                Err(stopped_io(&error))
            }
        }
    }
}

impl Read for BudgetReader<'_> {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        self.poll()?;
        if output.is_empty() || self.position == self.bytes.len() {
            return Ok(0);
        }

        let count = output
            .len()
            .min(CHUNK)
            .min(self.bytes.len().saturating_sub(self.position));
        output[..count].copy_from_slice(&self.bytes[self.position..self.position + count]);
        self.position += count;
        self.poll()?;
        Ok(count)
    }
}

pub(super) struct BudgetWriter<'a> {
    bytes: Vec<u8>,
    limits: &'a ComputeLimits,
    base_bytes: usize,
    poll_at: usize,
    stopped: Option<EnvelopeError>,
}

impl<'a> BudgetWriter<'a> {
    pub(super) fn new(limits: &'a ComputeLimits, base_bytes: usize) -> Self {
        Self {
            bytes: Vec::new(),
            limits,
            base_bytes,
            poll_at: 0,
            stopped: None,
        }
    }

    pub(super) fn capacity(&self) -> usize {
        self.bytes.capacity()
    }

    pub(super) fn set_base_bytes(&mut self, base_bytes: usize) {
        self.base_bytes = base_bytes;
        self.poll_at = 0;
    }

    pub(super) fn take_stop(&mut self) -> Option<EnvelopeError> {
        self.stopped.take()
    }

    pub(super) fn into_inner(self) -> Vec<u8> {
        self.bytes
    }

    fn poll(&mut self) -> io::Result<()> {
        if let Some(error) = &self.stopped {
            return Err(stopped_io(error));
        }
        match check(
            self.limits,
            self.base_bytes.saturating_add(self.bytes.capacity()),
        ) {
            Ok(()) => Ok(()),
            Err(error) => {
                self.stopped = Some(error.clone());
                Err(stopped_io(&error))
            }
        }
    }
}

impl Write for BudgetWriter<'_> {
    fn write(&mut self, input: &[u8]) -> io::Result<usize> {
        // A certificate array can cause several small writes per byte.
        // Poll the clock by chunk and check each change of capacity.
        if self.stopped.is_some() || self.limits.cancelled() || self.bytes.len() >= self.poll_at {
            self.poll()?;
            self.poll_at = self.bytes.len().saturating_add(CHUNK);
        }
        if input.is_empty() {
            return Ok(0);
        }

        let count = input.len().min(self.poll_at - self.bytes.len());
        let spare = self.bytes.capacity().saturating_sub(self.bytes.len());
        if count > spare {
            let needed = self.bytes.len().saturating_add(count);
            match check(self.limits, self.base_bytes.saturating_add(needed)) {
                Ok(()) => {}
                Err(error) => {
                    self.stopped = Some(error.clone());
                    return Err(stopped_io(&error));
                }
            }
            let available = self
                .limits
                .memory
                .unwrap_or(usize::MAX)
                .saturating_sub(self.base_bytes)
                .saturating_sub(self.bytes.len());
            let growth = count.max(self.bytes.len().max(64).min(available));
            if self.bytes.try_reserve_exact(growth).is_err() {
                let error = EnvelopeError::MemoryLimitExceeded;
                self.stopped = Some(error.clone());
                return Err(stopped_io(&error));
            }
            self.poll()?;
        }
        self.bytes.extend_from_slice(&input[..count]);
        Ok(count)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.poll()
    }
}

#[cfg(test)]
mod tests {
    use std::io::{Read, Write};

    use super::{BudgetReader, BudgetWriter};
    use crate::{Budget, CancellationToken};

    #[test]
    fn reader_reports_cancellation_between_chunks() {
        let cancellation = CancellationToken::new();
        let budget = Budget::new().cancellation(cancellation.clone());
        let limits = crate::compute::ComputeLimits::of_budget(&budget);
        let mut reader = BudgetReader::new(b"abcdef", &limits);
        let mut output = [0_u8; 1];

        assert_eq!(reader.read(&mut output).expect("first chunk"), 1);
        cancellation.cancel();
        assert!(reader.read(&mut output).is_err());
        assert!(
            reader
                .take_stop()
                .is_some_and(|error| matches!(error, crate::result::EnvelopeError::Timeout))
        );
    }

    #[test]
    fn writer_reports_cancellation_between_chunks() {
        let cancellation = CancellationToken::new();
        let budget = Budget::new().cancellation(cancellation.clone());
        let limits = crate::compute::ComputeLimits::of_budget(&budget);
        let mut writer = BudgetWriter::new(&limits, 0);

        writer.write_all(b"abcdef").expect("first chunk");
        cancellation.cancel();
        assert!(writer.write_all(b"x").is_err());
        assert!(
            writer
                .take_stop()
                .is_some_and(|error| matches!(error, crate::result::EnvelopeError::Timeout))
        );
    }

    #[test]
    fn writer_reserves_a_growing_chunk_before_extending() {
        let budget = Budget::new().memory_limit(25);
        let limits = crate::compute::ComputeLimits::of_budget(&budget);
        let mut writer = BudgetWriter::new(&limits, 0);
        writer.bytes.reserve_exact(16);

        writer.write_all(b"0123456789").expect("first chunk");
        writer.write_all(b"abcdefghij").expect("second chunk");
        assert!(writer.capacity() <= 25);
    }

    #[test]
    fn writer_rejects_a_chunk_before_allocation_at_a_tight_cap() {
        let budget = Budget::new().memory_limit(19);
        let limits = crate::compute::ComputeLimits::of_budget(&budget);
        let mut writer = BudgetWriter::new(&limits, 0);
        writer.bytes.reserve_exact(16);

        writer.write_all(b"0123456789").expect("first chunk");
        let capacity = writer.capacity();
        assert!(writer.write_all(b"abcdefghij").is_err());
        assert_eq!(writer.capacity(), capacity);
        assert!(writer.take_stop().is_some_and(|error| matches!(
            error,
            crate::result::EnvelopeError::MemoryLimitExceeded
        )));
    }
}
