//! The work, byte, and deadline meter of the v3 verifier.
//!
//! The meter reads the public caps of [`Limits`]. Every charge happens
//! before the work it covers, with saturating arithmetic, so a total that
//! passes a cap is reported before the operation runs.

use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::time::Instant;

use super::bigint::{Natural, Rational};
use crate::verify::{Cap, Exp, Limits, Term, VerifyError};

/// The work units between two deadline polls.
const STRIDE: u64 = 1024;

/// The charged work, the live bytes, and the stop conditions of one run.
pub(super) struct Meter {
    work: u64,
    next_poll: u64,
    max_work_units: u64,
    live: usize,
    max_live_bytes: usize,
    held: usize,
    max_intermediate_bytes: usize,
    term_bytes: usize,
    nvars: usize,
    max_coefficient_bytes: usize,
    deadline: Option<Instant>,
    cancellation: Option<Arc<AtomicBool>>,
    /// The largest live total so far, and the sum of every live charge.
    #[cfg(test)]
    pub(super) record: (usize, usize),
}

/// The byte length of a magnitude of this many bits, at least 1.
pub(super) fn bytes_of_bits(bits: u64) -> usize {
    usize::try_from(bits.div_ceil(8).max(1)).unwrap_or(usize::MAX)
}

/// The byte length of a natural number, at least 1.
pub(super) fn natural_bytes(n: &Natural) -> usize {
    bytes_of_bits(n.bit_len())
}

/// The byte lengths of the numerator and denominator, each at least 1.
pub(super) fn rational_bytes(r: &Rational) -> (usize, usize) {
    (
        bytes_of_bits(r.numerator().bit_len()),
        natural_bytes(r.denominator()),
    )
}

impl Meter {
    /// Start under the caller's caps. Until the header supplies `n`, a term
    /// is priced at the contract's maximum width.
    pub(super) fn new(limits: &Limits) -> Self {
        let mut meter = Meter {
            work: 0,
            next_poll: STRIDE,
            max_work_units: limits.max_work_units,
            live: 0,
            max_live_bytes: limits.max_live_bytes,
            held: 0,
            max_intermediate_bytes: limits.max_intermediate_bytes,
            term_bytes: 0,
            nvars: 256,
            max_coefficient_bytes: limits.max_coefficient_bytes,
            deadline: limits.deadline,
            cancellation: limits.cancellation.clone(),
            #[cfg(test)]
            record: (0, 0),
        };
        meter.set_nvars(256);
        meter
    }

    /// Price terms for the decoded variable count.
    pub(super) fn set_nvars(&mut self, nvars: usize) {
        self.nvars = nvars;
        self.term_bytes = size_of::<Term>().saturating_add(nvars.saturating_mul(size_of::<Exp>()));
    }

    /// The work of one monomial operation: a comparison, a divisibility
    /// test, a quotient, a product, or an lcm.
    pub(super) fn mono_cost(&self) -> u64 {
        1 + self.nvars as u64
    }

    /// Charge work before running it, and poll the stop conditions on a
    /// fixed stride of charged work.
    pub(super) fn charge(&mut self, units: u64) -> Result<(), VerifyError> {
        let total = self.work.saturating_add(units);
        if total > self.max_work_units {
            return Err(VerifyError::CapExceeded {
                cap: Cap::WorkUnits,
                limit: usize::try_from(self.max_work_units).unwrap_or(usize::MAX),
            });
        }
        self.work = total;
        if total >= self.next_poll {
            self.next_poll = total.saturating_sub(total % STRIDE).saturating_add(STRIDE);
            self.poll()?;
        }
        Ok(())
    }

    /// Poll the deadline and the cancellation flag now.
    pub(super) fn poll(&self) -> Result<(), VerifyError> {
        let cancelled = self
            .cancellation
            .as_deref()
            .is_some_and(|flag| flag.load(Ordering::Relaxed));
        let expired = self.deadline.is_some_and(|at| Instant::now() >= at);
        if cancelled || expired {
            Err(VerifyError::DeadlineExceeded)
        } else {
            Ok(())
        }
    }

    /// Return an error if a numerator or denominator of this many bytes is
    /// above the coefficient cap.
    pub(super) fn check_coefficient(&self, bytes: usize) -> Result<(), VerifyError> {
        if bytes > self.max_coefficient_bytes {
            return Err(VerifyError::CapExceeded {
                cap: Cap::CoefficientBytes,
                limit: self.max_coefficient_bytes,
            });
        }
        Ok(())
    }

    /// The price of one term with this coefficient: the term size plus the
    /// bytes of the numerator and the denominator.
    pub(super) fn term_price(&self, coeff: &Rational) -> usize {
        let (n, d) = rational_bytes(coeff);
        self.term_price_of_bytes(n, d)
    }

    /// The price of one term whose coefficient has a numerator of `n` bytes
    /// and a denominator of `d` bytes.
    pub(super) fn term_price_of_bytes(&self, n: usize, d: usize) -> usize {
        self.term_bytes.saturating_add(n).saturating_add(d)
    }

    /// The price of one term of the prime-field value, which holds a `u64`
    /// coefficient.
    pub(super) fn prime_term_price(&self) -> usize {
        self.term_bytes
    }

    /// Charge retained certificate data against `max_live_bytes`.
    pub(super) fn hold_live(&mut self, bytes: usize) -> Result<(), VerifyError> {
        match self.live.checked_add(bytes) {
            Some(total) if total <= self.max_live_bytes => {
                self.live = total;
                #[cfg(test)]
                {
                    self.record.0 = self.record.0.max(total);
                    self.record.1 = self.record.1.saturating_add(bytes);
                }
                Ok(())
            }
            _ => Err(VerifyError::CapExceeded {
                cap: Cap::LiveBytes,
                limit: self.max_live_bytes,
            }),
        }
    }

    /// The live bytes charged so far, as a mark for [`Meter::release_live_to`].
    pub(super) fn live(&self) -> usize {
        self.live
    }

    /// Release `bytes` of live charge, because the data it covered is
    /// dropped.
    pub(super) fn release_live(&mut self, bytes: usize) {
        self.live = self.live.saturating_sub(bytes);
    }

    /// Release every live charge made after `mark`, because the data it
    /// covered is dropped.
    pub(super) fn release_live_to(&mut self, mark: usize) {
        self.live = self.live.min(mark);
    }

    /// The caller's caps with the byte caps lowered by what this meter holds.
    ///
    /// The prime-field verifier runs under these, so its live bytes and the
    /// outer data together stay under the caller's `max_live_bytes`. Each
    /// of its intermediates is checked against the lowered
    /// `max_intermediate_bytes`; the transient overlap of a v2 merge's
    /// input and output buffers is not counted.
    pub(super) fn remaining(&self, limits: &Limits) -> Limits {
        Limits {
            max_live_bytes: self.max_live_bytes.saturating_sub(self.live),
            max_intermediate_bytes: self.max_intermediate_bytes.saturating_sub(self.held),
            ..limits.clone()
        }
    }

    /// Charge an arithmetic buffer against `max_intermediate_bytes`.
    pub(super) fn reserve(&mut self, bytes: usize) -> Result<(), VerifyError> {
        match self.held.checked_add(bytes) {
            Some(total) if total <= self.max_intermediate_bytes => {
                self.held = total;
                Ok(())
            }
            _ => Err(VerifyError::CapExceeded {
                cap: Cap::IntermediateBytes,
                limit: self.max_intermediate_bytes,
            }),
        }
    }

    /// Release an arithmetic buffer.
    pub(super) fn release(&mut self, bytes: usize) {
        self.held = self.held.saturating_sub(bytes);
    }
}
