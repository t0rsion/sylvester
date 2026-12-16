//! Bounded reports for queries on a Gröbner basis.

use std::fmt;
use std::io::{self, Write};
use std::path::Path;

use serde::{Serialize, Serializer};
use sylvester::{EnvelopeDomain, Established, Polynomial};

use super::{CliDomain, Deadline, DomainClaim, Fault, Header, emit, established_name, progress};

#[derive(Clone, Copy)]
pub(super) enum InputCheck {
    Exact,
    Certificate {
        max_bytes: Option<usize>,
        max_work_units: Option<u64>,
    },
}

impl InputCheck {
    pub(super) fn missing_record(self) -> Fault {
        match self {
            Self::Exact => Fault::usage(
                "--check-equality with --from-basis requires a JSON record carrying the original input",
            ),
            Self::Certificate { .. } => {
                Fault::usage("--verify-certificate with --from-basis requires a JSON record")
            }
        }
    }
}

pub(super) enum Schema {
    NormalForm,
    Member,
    Quotient,
    Dimension,
    Hilbert,
}

impl Schema {
    fn name(self) -> &'static str {
        match self {
            Self::NormalForm => "sylv-normal-form-v1",
            Self::Member => "sylv-member-v1",
            Self::Quotient => "sylv-quotient-v1",
            Self::Dimension => "sylv-dim-v1",
            Self::Hilbert => "sylv-hilbert-v1",
        }
    }
}

pub(super) struct Report<'a> {
    bytes: Vec<u8>,
    deadline: &'a Deadline,
    memory: Option<usize>,
}

impl<'a> Report<'a> {
    pub(super) fn empty(deadline: &'a Deadline, memory: Option<usize>) -> Self {
        Self {
            bytes: Vec::new(),
            deadline,
            memory,
        }
    }

    pub(super) fn new(
        schema: Schema,
        header: &Header<'_>,
        established: Option<Established>,
        check: Option<InputCheck>,
        deadline: &'a Deadline,
        memory: Option<usize>,
    ) -> Result<Self, Fault> {
        let mut report = Self::header(schema.name(), header, deadline, memory)?;
        report.field("ideal_scope", &"basis")?;
        report.field("equality_checked", &check.is_some())?;
        if let Some(InputCheck::Certificate { .. }) = check {
            report.field("certificate_verified", &true)?;
        }
        if let Some(established) = established {
            report.field("established", &established_name(established))?;
        }
        Ok(report)
    }

    pub(super) fn header(
        schema: &str,
        header: &Header<'_>,
        deadline: &'a Deadline,
        memory: Option<usize>,
    ) -> Result<Self, Fault> {
        let domain = match header.domain {
            DomainClaim::Prime(modulus) => EnvelopeDomain::PrimeField { modulus },
            DomainClaim::Rationals => EnvelopeDomain::Rationals,
        };
        let mut report = Self::empty(deadline, memory);
        report.field("schema", &schema)?;
        report.field("order", &"grevlex-v1")?;
        report.field("domain", &domain)?;
        report.field("variables", &header.names)?;
        Ok(report)
    }

    pub(super) fn capacity(&self) -> usize {
        self.bytes.capacity()
    }

    pub(super) fn set_memory(&mut self, memory: Option<usize>) -> Result<(), Fault> {
        if memory.is_some_and(|limit| self.capacity() > limit) {
            return Err(Fault::limit("the query report passed its memory limit"));
        }
        self.memory = memory;
        Ok(())
    }

    pub(super) fn field(&mut self, key: &str, value: &impl Serialize) -> Result<(), Fault> {
        let separator = if self.bytes.is_empty() { b"{" } else { b"," };
        self.write_all(separator).map_err(output_fault)?;
        serde_json::to_writer(&mut *self, key).map_err(json_fault)?;
        self.write_all(b":").map_err(output_fault)?;
        serde_json::to_writer(&mut *self, value).map_err(json_fault)
    }

    pub(super) fn finish(
        mut self,
        path: Option<&Path>,
        reporter: progress::Reporter,
    ) -> Result<(), Fault> {
        self.write_all(b"}\n").map_err(output_fault)?;
        self.publish(path, reporter)
    }

    pub(super) fn publish(
        self,
        path: Option<&Path>,
        reporter: progress::Reporter,
    ) -> Result<(), Fault> {
        reporter.phase("output");
        emit(path, self.deadline, None, |out| out.write_all(&self.bytes))
    }

    fn check_deadline(&self) -> io::Result<()> {
        self.deadline
            .remaining()
            .map(|_| ())
            .map_err(|_| io::ErrorKind::TimedOut.into())
    }
}

impl Write for Report<'_> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.check_deadline()?;
        let limit = self.memory.unwrap_or(usize::MAX);
        let length = self.bytes.len().saturating_add(bytes.len());
        if length > self.capacity() {
            // A relocation can keep both allocations live.
            let available = limit.saturating_sub(self.capacity());
            if length > available {
                return Err(io::ErrorKind::OutOfMemory.into());
            }
            let target = self
                .capacity()
                .saturating_mul(2)
                .max(length)
                .max(256)
                .min(available);
            self.bytes
                .try_reserve_exact(target - self.bytes.len())
                .map_err(|_| io::ErrorKind::OutOfMemory)?;
            if self.capacity() > available {
                return Err(io::ErrorKind::OutOfMemory.into());
            }
        }
        self.bytes.extend_from_slice(bytes);
        Ok(bytes.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.check_deadline()
    }
}

fn json_fault(error: serde_json::Error) -> Fault {
    if error.is_io() {
        return output_fault(error.into());
    }
    Fault::internal(format!("cannot encode the query report: {error}"))
}

pub(super) fn output_fault(error: io::Error) -> Fault {
    match error.kind() {
        io::ErrorKind::TimedOut => Fault::limit("the command passed its deadline"),
        io::ErrorKind::OutOfMemory => Fault::limit("the query report passed its memory limit"),
        _ => Fault::of_io("cannot write the query report", &error),
    }
}

pub(super) struct Exact<T>(pub T);

impl<T: fmt::Display> Serialize for Exact<T> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        serializer.collect_str(&self.0)
    }
}

pub(super) fn integer_bytes(bits: u64) -> usize {
    usize::try_from(bits.div_ceil(64))
        .unwrap_or(usize::MAX)
        .saturating_mul(8)
}

pub(super) fn decimal_scratch(payload: usize) -> usize {
    // Decimal conversion holds one coefficient's digits and arithmetic scratch.
    if payload == 0 {
        0
    } else {
        payload.saturating_mul(8).saturating_add(64)
    }
}

pub(super) fn polynomial_scratch<D: CliDomain>(polynomial: &Polynomial<D>) -> usize {
    decimal_scratch(
        polynomial
            .terms()
            .map(|(coefficient, _)| D::coefficient_bytes(coefficient))
            .max()
            .unwrap_or(0),
    )
}

pub(super) fn coefficient_memory<D: CliDomain>(values: &[Option<D::Coeff>], slots: usize) -> usize {
    let (total, largest) = values.iter().flatten().fold(
        (slots.saturating_mul(size_of::<Option<D::Coeff>>()), 0usize),
        |(total, largest), coefficient| {
            let payload = D::coefficient_bytes(coefficient);
            (total.saturating_add(payload), largest.max(payload))
        },
    );
    total.saturating_add(decimal_scratch(largest))
}

pub(super) struct Coefficient<'a, C>(pub &'a Option<C>);

impl<C: fmt::Display> Serialize for Coefficient<'_, C> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        match self.0 {
            Some(coefficient) => serializer.collect_str(coefficient),
            None => serializer.serialize_str("0"),
        }
    }
}

pub(super) struct Sequence<I>(pub I);

impl<I> Serialize for Sequence<I>
where
    I: Clone + ExactSizeIterator<Item: Serialize>,
{
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        serializer.collect_seq(self.0.clone())
    }
}

#[cfg(test)]
mod tests {
    use std::time::Instant;

    use super::*;

    #[test]
    fn encoding_stops_at_the_report_cap() {
        let deadline = Deadline::new(Instant::now(), None).unwrap_or_else(|fault| {
            panic!("{}", fault.message);
        });
        let mut report = Report::new(
            Schema::Member,
            &Header {
                names: &[],
                domain: DomainClaim::Rationals,
            },
            None,
            None,
            &deadline,
            Some(256),
        )
        .unwrap_or_else(|fault| {
            panic!("{}", fault.message);
        });
        let fault = report.field("value", &"a".repeat(256)).unwrap_err();
        assert_eq!(fault.code, 3);
        assert!(report.capacity() <= 256);
    }
}
