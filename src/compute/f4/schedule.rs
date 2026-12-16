//! Reuse coefficient-free F4 batch layouts between primes of one rational run.

use super::basis::Basis;
use super::matrix::{Batch, Layout, copy, reserve_exact};
use super::monomial::{Lanes, MonomialTable};
use super::{Deadline, F4Error};

const MAX_BYTES: usize = 16 * 1024 * 1024;

/// Only images retaining all the original terms can share a prefix.
/// The rational driver checks each image against the original input.
#[derive(Default)]
pub(crate) struct Plan {
    sources: Vec<u32>,
    batches: Vec<Layout>,
}

pub(super) enum Schedule<'a> {
    Off,
    Learn(&'a mut Plan, usize),
    Apply(&'a Plan, &'a [Layout]),
}

impl<'a> Schedule<'a> {
    pub(super) fn learn(plan: &'a mut Plan) -> Self {
        Self::Learn(plan, MAX_BYTES)
    }

    pub(super) fn apply(plan: &'a Plan) -> Self {
        if plan.batches.is_empty() {
            Self::Off
        } else {
            Self::Apply(plan, &plan.batches)
        }
    }

    // Normalization can make two inputs coincide at just one prime.
    pub(super) fn seed<L: Lanes>(
        &mut self,
        basis: &Basis<L>,
        clock: &mut Deadline,
    ) -> Result<(), F4Error> {
        let sources = basis.seeded_sources();
        match self {
            Self::Learn(plan, room) if size_of_val(sources) <= *room => {
                match copy(sources, clock) {
                    Ok(saved) => {
                        *room -= size_of_val(sources);
                        plan.sources = saved;
                    }
                    Err(F4Error::MemoryLimitExceeded) => *self = Self::Off,
                    Err(error) => return Err(error),
                }
            }
            Self::Apply(plan, _) if plan.sources == sources => (),
            _ => *self = Self::Off,
        }
        Ok(())
    }

    pub(super) fn restore<L: Lanes>(
        &mut self,
        batch: &mut Batch,
        table: &mut MonomialTable<L>,
        clock: &mut Deadline,
    ) -> Result<bool, F4Error> {
        let Self::Apply(_, [layout, ..]) = self else {
            return Ok(false);
        };
        layout.restore(batch, table, clock)?;
        Ok(true)
    }

    // A changed pivot support invalidates only subsequent layouts.
    pub(super) fn reduced<L: Lanes>(
        &mut self,
        batch: &Batch,
        table: &MonomialTable<L>,
        clock: &mut Deadline,
    ) -> Result<(), F4Error> {
        match self {
            Self::Learn(plan, room) => match plan.record(batch, table, room, clock) {
                Ok(true) => (),
                Ok(false) | Err(F4Error::MemoryLimitExceeded) => *self = Self::Off,
                Err(error) => return Err(error),
            },
            Self::Apply(_, remaining) => {
                if let [layout, rest @ ..] = *remaining
                    && !rest.is_empty()
                    && layout.matches(batch, clock)?
                {
                    *remaining = rest;
                } else {
                    *self = Self::Off;
                }
            }
            Self::Off => (),
        }
        Ok(())
    }
}

impl Plan {
    fn record<L: Lanes>(
        &mut self,
        batch: &Batch,
        table: &MonomialTable<L>,
        room: &mut usize,
        clock: &mut Deadline,
    ) -> Result<bool, F4Error> {
        let capacity = self.batches.capacity();
        if self.batches.len() == capacity {
            let extra = capacity.max(1);
            if capacity.saturating_add(extra) > *room / size_of::<Layout>() {
                return Ok(false);
            }
            reserve_exact(&mut self.batches, extra)?;
        }
        let headers = self.batches.capacity().saturating_mul(size_of::<Layout>());
        let available = room.saturating_sub(headers);
        let Some(layout) = Layout::capture(batch, table, available, clock)? else {
            return Ok(false);
        };
        *room -= layout.bytes();
        self.batches.push(layout);
        Ok(true)
    }
}
