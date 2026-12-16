//! The F4 engine (design section 3).
//!
//! [`groebner_basis`] is the whole engine: it interns the generators, runs
//! the batch loop, interreduces, and converts the result back to
//! [`Polynomial`]. Everything inside the run works on interned monomials
//! ([`monomial`]), on column indices ([`matrix`]), and on one field
//! context ([`field`]).
//!
//! The lane width comes from the input: a run starts at the narrowest
//! packing the generators' exponents fit and starts again at the next
//! width on [`F4Error::LaneOverflow`] (design section 2.3). The monomial
//! order is grevlex, sealed.

pub(crate) mod basis;
pub(crate) mod field;
pub(crate) mod kernel;
pub(crate) mod matrix;
pub(crate) mod monomial;
pub(crate) mod pairs;
mod schedule;
pub(crate) mod symbolic;
pub(crate) mod trace;

use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::time::Instant;

use basis::{Basis, BasisPoly, InputPoly};
use field::Small31;
use matrix::{Batch, Workspace};
use monomial::{Lanes, Lanes8, Lanes16, Lanes32, MAX_EXPONENT, MonomialId, MonomialTable};
use pairs::{PairCounters, PairSet};
pub(crate) use schedule::Plan;
use schedule::Schedule;
use symbolic::RawRow;
use trace::{BatchRow, BatchRows, Insertion, NoTrace, Returned, RowId, Trace};

use super::{ComputeError, ComputeLimits, DEGREE_LIMIT, RunError};
use crate::poly::{Exps, Monomial, Polynomial, Term, heap_exps_bytes};
use crate::ring::PolynomialRing;
use crate::ring::field::Felt;

/// Why an F4 run stops before it has a basis.
///
/// [`F4Error::LaneOverflow`] is internal. The run loop catches it, discards
/// the run state, and starts again at the next lane width (design section
/// 2.3). [`F4Error::ExponentOverflow`] surfaces as
/// [`ComputeError::ExponentLimit`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum F4Error {
    /// The deadline passed.
    Timeout,
    /// The live engine data passed the memory limit.
    MemoryLimitExceeded,
    /// A result passed the current lane width's bound but not
    /// [`MAX_EXPONENT`]. The run restarts at the next width.
    LaneOverflow,
    /// A result passed [`MAX_EXPONENT`]. No width holds it.
    ExponentOverflow,
    /// A table reached `u32::MAX - 1` monomials.
    TableFull,
    /// The batch has no free row index.
    IndexLimit,
    /// The cancellation flag of the run was set.
    Cancelled,
}

fn reserve<T>(v: &mut Vec<T>, extra: usize) -> Result<(), F4Error> {
    v.try_reserve(extra)
        .map_err(|_| F4Error::MemoryLimitExceeded)
}

/// The number of items one loop takes between two reads of the clock.
///
/// Reading the clock costs more than one pass of the loops that call
/// [`Deadline::tick`], so a loop counts its items and reads the clock
/// every [`TICK`] of them.
const TICK: u32 = 64;

/// The deadline and cancellation flags of one run, checked at a fixed
/// cadence.
///
/// [`Deadline::tick`] is what a loop calls per item. It reads the clock
/// once every [`TICK`] calls. [`Deadline::check`] reads it at once and is
/// what the run loop calls between batches. A cancelled run stops at the
/// same cadence, so either flag stops it within [`TICK`] items of being set.
pub(crate) struct Deadline {
    at: Option<Instant>,
    cancel: Option<Arc<AtomicBool>>,
    external_cancel: Option<Arc<AtomicBool>>,
    ticks: u32,
}

impl Deadline {
    /// The deadline and cancellation flags of `limits`.
    pub(crate) fn of(limits: &ComputeLimits) -> Self {
        Deadline {
            at: limits.deadline,
            cancel: limits.cancel.clone(),
            external_cancel: limits.external_cancel.clone(),
            ticks: 0,
        }
    }

    /// A deadline that never passes.
    #[cfg(test)]
    pub(crate) fn none() -> Self {
        Deadline {
            at: None,
            cancel: None,
            external_cancel: None,
            ticks: 0,
        }
    }

    /// Count one item, and check the clock every [`TICK`] items.
    #[inline]
    pub(crate) fn tick(&mut self) -> Result<(), F4Error> {
        if self.at.is_none() && self.cancel.is_none() && self.external_cancel.is_none() {
            return Ok(());
        }
        self.ticks += 1;
        if self.ticks < TICK {
            return Ok(());
        }
        self.ticks = 0;
        self.check()
    }

    /// A deadline at the same instant, with the same cancellation flags.
    ///
    /// The parallel phase of the kernel builds one per worker, because a
    /// worker counts its own items. A worker reads both flags, so cancelling
    /// a run stops it inside a parallel batch too.
    pub(crate) fn fork(&self) -> Self {
        Deadline {
            at: self.at,
            cancel: self.cancel.clone(),
            external_cancel: self.external_cancel.clone(),
            ticks: 0,
        }
    }

    /// Check the flags and the clock now.
    pub(crate) fn check(&mut self) -> Result<(), F4Error> {
        let cancelled = self
            .cancel
            .as_ref()
            .is_some_and(|flag| flag.load(Ordering::Relaxed))
            || self
                .external_cancel
                .as_ref()
                .is_some_and(|flag| flag.load(Ordering::Relaxed));
        if cancelled {
            return Err(F4Error::Cancelled);
        }
        match self.at {
            Some(at) if Instant::now() >= at => Err(F4Error::Timeout),
            _ => Ok(()),
        }
    }
}

/// What one run did, for the benchmark harness and the tests.
///
/// The counters are a report, never an input to a decision. Design section
/// 8.6 lists them.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct RunCounters {
    /// The batches the run reduced, including the final interreduction.
    pub(crate) batches: u64,
    /// The rows of every batch.
    pub(crate) matrix_rows: u64,
    /// The columns of every batch.
    pub(crate) matrix_columns: u64,
    /// The nonzero entries of every batch, before reduction.
    pub(crate) matrix_nonzeros: u64,
    /// The rows that reduced to zero.
    pub(crate) zero_rows: u64,
    /// The pivots the reduction installed.
    pub(crate) new_pivots: u64,
    /// The lane restarts of design section 2.3.
    pub(crate) lane_restarts: u32,
    /// The monomials of the basis table at the end of the run.
    pub(crate) basis_monomials: usize,
    /// The batches the run built, found too large for the budget, and
    /// built again with half the pairs.
    pub(crate) batch_retries: u64,
    /// The counters of the pair set.
    pub(crate) pairs: PairCounters,
    /// The pool the run computed in, or `None` for the rayon global pool.
    pub(crate) threads: Option<usize>,
    /// The pair batches restored from a learned layout.
    #[cfg(test)]
    pub(crate) replayed_batches: u64,
}

/// Compute the reduced Gröbner basis with the F4 engine.
///
/// The result is monic and sorted strictly descending by leading monomial.
/// `limits` carries the deadline, the memory limit, the thread count, and
/// the cancellation flag.
pub(crate) fn groebner_basis(
    ring: &PolynomialRing,
    generators: &[Polynomial],
    limits: &ComputeLimits,
) -> Result<Vec<Polynomial>, RunError> {
    solve(ring, generators, limits).map(|(basis, _)| basis)
}

/// Compute the basis and report the run counters.
pub(crate) fn solve(
    ring: &PolynomialRing,
    generators: &[Polynomial],
    limits: &ComputeLimits,
) -> Result<(Vec<Polynomial>, RunCounters), RunError> {
    solve_recorded(ring, generators, limits, &mut NoTrace)
}

/// Learn the symbolic layouts of one prime in a rational run.
pub(crate) fn learn(
    ring: &PolynomialRing,
    generators: &[Polynomial],
    limits: &ComputeLimits,
) -> Result<(Vec<Polynomial>, Plan), RunError> {
    let mut plan = Plan::default();
    let attempt = dispatch(
        ring,
        generators,
        limits,
        &mut NoTrace,
        Schedule::learn(&mut plan),
    );
    if matches!(attempt, Err(F4Error::MemoryLimitExceeded)) {
        drop(plan);
        return solve(ring, generators, limits).map(|(basis, _)| (basis, Plan::default()));
    }
    attempt.map(|(basis, _)| (basis, plan)).map_err(report)
}

/// Apply layouts only to images of the same inputs with unchanged supports.
pub(crate) fn apply(
    ring: &PolynomialRing,
    generators: &[Polynomial],
    limits: &ComputeLimits,
    plan: &Plan,
) -> Result<Vec<Polynomial>, RunError> {
    dispatch(
        ring,
        generators,
        limits,
        &mut NoTrace,
        Schedule::apply(plan),
    )
    .map(|(basis, _)| basis)
    .map_err(report)
}

/// Compute the basis and report every operation to `trace`.
///
/// A run that records stays on the calling thread and builds no pool,
/// because the parallel phase of the kernel reports nothing. The reports
/// are the ones `docs/certificate-v2.md` section 9.4 fixes.
///
/// A thread count above 1 runs the whole computation inside a rayon pool
/// of that size, so the kernel's parallel phase gets the threads the
/// caller asked for and no others. Building the pool is best effort: a
/// machine that refuses it leaves the run on the calling thread, and
/// `RunCounters::threads` then reports 1. Neither the pool nor the thread
/// count changes the basis (design section 5).
pub(crate) fn solve_recorded<T: Trace + Send>(
    ring: &PolynomialRing,
    generators: &[Polynomial],
    limits: &ComputeLimits,
    trace: &mut T,
) -> Result<(Vec<Polynomial>, RunCounters), RunError> {
    let mut limits = limits.clone();
    if !T::RECORDS
        && let Some(count) = limits.threads
        && count > 1
    {
        match rayon::ThreadPoolBuilder::new().num_threads(count).build() {
            Ok(pool) => {
                let (basis, mut counters) = pool
                    .install(|| dispatch(ring, generators, &limits, trace, Schedule::Off))
                    .map_err(report)?;
                counters.threads = Some(count);
                return Ok((basis, counters));
            }
            Err(_) => limits.threads = Some(1),
        }
    }
    let (basis, mut counters) =
        dispatch(ring, generators, &limits, trace, Schedule::Off).map_err(report)?;
    counters.threads = if T::RECORDS { Some(1) } else { limits.threads };
    Ok((basis, counters))
}

/// Map an engine stop onto the report the crate passes on.
fn report(error: F4Error) -> RunError {
    let compute = match error {
        F4Error::Timeout => ComputeError::Timeout,
        F4Error::MemoryLimitExceeded => ComputeError::MemoryLimitExceeded,
        F4Error::ExponentOverflow => ComputeError::ExponentLimit {
            limit: DEGREE_LIMIT,
        },
        F4Error::TableFull => ComputeError::TableFull,
        F4Error::IndexLimit => ComputeError::IndexLimit,
        // The run loop catches this one and starts again at the next
        // width, so it reaches here only from the widest width, where no
        // width is left to hold the value.
        F4Error::LaneOverflow => ComputeError::ExponentLimit {
            limit: DEGREE_LIMIT,
        },
        F4Error::Cancelled => return RunError::Cancelled,
    };
    RunError::Compute(compute)
}

/// One lane packing of the monomial tables.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Width {
    /// [`Lanes8`], exponents up to 127.
    W8,
    /// [`Lanes16`], exponents up to 32767.
    W16,
    /// [`Lanes32`], exponents up to 65535.
    W32,
}

impl Width {
    /// The narrowest width whose bound `max_exponent` satisfies.
    fn for_exponent(max_exponent: u32) -> Self {
        if max_exponent <= Lanes8::BOUND {
            Width::W8
        } else if max_exponent <= Lanes16::BOUND {
            Width::W16
        } else {
            Width::W32
        }
    }

    /// The next wider packing, or `None` for the widest.
    fn wider(self) -> Option<Self> {
        match self {
            Width::W8 => Some(Width::W16),
            Width::W16 => Some(Width::W32),
            Width::W32 => None,
        }
    }
}

/// Run at the width the input asks for, and restart wider on overflow.
///
/// A restart discards every run structure and starts again from the
/// generators, because promoting an append-only table in place would
/// rebuild every key, every hash, and every hash-table entry (design
/// section 2.3). At most two restarts happen.
fn dispatch<T: Trace>(
    ring: &PolynomialRing,
    generators: &[Polynomial],
    limits: &ComputeLimits,
    trace: &mut T,
    mut schedule: Schedule<'_>,
) -> Result<(Vec<Polynomial>, RunCounters), F4Error> {
    // A public exponent is a u16, so it is at most MAX_EXPONENT and the
    // widest packing holds every input this crate builds.
    let mut clock = Deadline::of(limits);
    clock.check()?;
    let max_exponent = max_exponent(generators, &mut clock)?;
    let setup = RunSetup {
        nvars: ring.nvars(),
        max_exponent,
        limits,
    };
    debug_assert!(max_exponent <= MAX_EXPONENT, "an exponent came from a u16");
    let mut width = Width::for_exponent(max_exponent);
    let mut restarts = 0;
    loop {
        let attempt = match width {
            Width::W8 => {
                start::<Lanes8, T>(ring, generators, setup, trace, &mut schedule, &mut clock)
            }
            Width::W16 => {
                start::<Lanes16, T>(ring, generators, setup, trace, &mut schedule, &mut clock)
            }
            Width::W32 => {
                start::<Lanes32, T>(ring, generators, setup, trace, &mut schedule, &mut clock)
            }
        };
        match attempt {
            Err(F4Error::LaneOverflow) => match width.wider() {
                Some(next) => {
                    width = next;
                    restarts += 1;
                    // The attempt that overflowed wrote nodes the run
                    // discards with the rest of its state (contract
                    // section 9.2).
                    trace.restart();
                    schedule = Schedule::Off;
                }
                // The widest packing holds every exponent the public
                // contract allows, so a lane overflow there says the value
                // is past the contract.
                None => return Err(F4Error::ExponentOverflow),
            },
            other => {
                let (basis, mut counters) = other?;
                clock.check()?;
                counters.lane_restarts = restarts;
                return Ok((basis, counters));
            }
        }
    }
}

/// Build the field context and run at one lane width.
fn start<L: Lanes, T: Trace>(
    ring: &PolynomialRing,
    generators: &[Polynomial],
    setup: RunSetup<'_>,
    trace: &mut T,
    schedule: &mut Schedule<'_>,
    clock: &mut Deadline,
) -> Result<(Vec<Polynomial>, RunCounters), F4Error> {
    let field = &Small31::new(ring.modulus() as u32);
    clock.check()?;
    if generators.is_empty() {
        if T::RECORDS {
            trace.returned(&[]);
        }
        return Ok((Vec::new(), RunCounters::default()));
    }

    let mut state = F4State::<L>::new(generators, field, setup, trace, clock)?;
    schedule.seed(&state.basis, clock)?;
    state.process_batches(field, setup.limits, trace, schedule, clock)?;
    state.finish(ring, field, setup.limits, trace, clock)
}

struct F4State<L: Lanes> {
    basis: Basis<L>,
    update_ws: MonomialTable<L>,
    sym_table: MonomialTable<L>,
    pairs: PairSet,
    batch: Batch,
    ws: Workspace,
    counters: RunCounters,
    report: Report,
    nvars: usize,
}

#[derive(Clone, Copy)]
struct RunSetup<'a> {
    nvars: usize,
    max_exponent: u32,
    limits: &'a ComputeLimits,
}

impl<L: Lanes> F4State<L> {
    fn new<T: Trace>(
        generators: &[Polynomial],
        field: &Small31,
        setup: RunSetup<'_>,
        trace: &mut T,
        clock: &mut Deadline,
    ) -> Result<Self, F4Error> {
        let mut table = MonomialTable::<L>::with_max_exponent(setup.nvars, setup.max_exponent)
            .with_limit(setup.limits.memory);
        let inputs = intern_generators(generators, &mut table, clock)?;
        let mut state = F4State {
            basis: Basis::new(table),
            update_ws: MonomialTable::<L>::with_max_exponent(setup.nvars, setup.max_exponent)
                .with_limit(setup.limits.memory),
            sym_table: MonomialTable::<L>::with_max_exponent(setup.nvars, setup.max_exponent)
                .with_limit(setup.limits.memory),
            pairs: PairSet::new(),
            batch: Batch::default(),
            ws: Workspace::default(),
            counters: RunCounters::default(),
            report: Report::default(),
            nvars: setup.nvars,
        };
        state
            .basis
            .seed(field, inputs, &mut state.pairs, &mut state.update_ws, clock)?;
        if T::RECORDS {
            trace.seeded(state.basis.seeded_sources());
        }
        state.check_memory(setup.limits.memory, trace)?;
        Ok(state)
    }

    fn check_memory<T: Trace>(&self, memory: Option<usize>, trace: &T) -> Result<(), F4Error> {
        self.remaining_memory(memory, trace).map(drop)
    }

    fn remaining_memory<T: Trace>(
        &self,
        memory: Option<usize>,
        trace: &T,
    ) -> Result<Option<usize>, F4Error> {
        memory
            .map(|limit| {
                let held = self.fixed_bytes(trace).saturating_add(self.ws.bytes());
                limit.checked_sub(held).ok_or(F4Error::MemoryLimitExceeded)
            })
            .transpose()
    }

    fn process_batches<T: Trace>(
        &mut self,
        field: &Small31,
        limits: &ComputeLimits,
        trace: &mut T,
        schedule: &mut Schedule<'_>,
        clock: &mut Deadline,
    ) -> Result<(), F4Error> {
        while !self.basis.is_unit() {
            clock.check()?;
            let Some(selected) = self.pairs.take_lowest_degree(self.basis.table()) else {
                break;
            };
            self.process_batch(selected, field, limits, trace, schedule, clock)?;
        }
        Ok(())
    }

    fn process_batch<T: Trace>(
        &mut self,
        mut selected: Vec<pairs::Pair>,
        field: &Small31,
        limits: &ComputeLimits,
        trace: &mut T,
        schedule: &mut Schedule<'_>,
        clock: &mut Deadline,
    ) -> Result<(), F4Error> {
        let reduction = loop {
            let prepared = self
                .prepare_batch::<T>(&selected, schedule, clock)
                .and_then(|()| self.check_memory(limits.memory, trace));
            match prepared {
                Err(F4Error::MemoryLimitExceeded) => {
                    *schedule = Schedule::Off;
                    self.retry_batch(&mut selected)?;
                    continue;
                }
                result => result?,
            }
            // Until insertion only a trace can retain the effects of reduction.
            match self.reduce_batch(field, limits, trace, clock) {
                Err(F4Error::MemoryLimitExceeded) if !T::RECORDS => {
                    *schedule = Schedule::Off;
                    self.retry_batch(&mut selected)?;
                }
                result => break result?,
            }
        };
        self.count_batch();
        self.counters.zero_rows += u64::from(reduction.zero_rows);
        self.counters.new_pivots += u64::from(reduction.new_pivots);
        self.insert_pivots(trace, clock)?;
        schedule.reduced(&self.batch, &self.sym_table, clock)?;
        self.check_memory(limits.memory, trace)
    }

    fn prepare_batch<T: Trace>(
        &mut self,
        selected: &[pairs::Pair],
        schedule: &mut Schedule<'_>,
        clock: &mut Deadline,
    ) -> Result<(), F4Error> {
        if schedule.restore(&mut self.batch, &mut self.sym_table, clock)? {
            #[cfg(test)]
            {
                self.counters.replayed_batches += 1;
            }
            return Ok(());
        }
        self.build_matrix::<T>(selected, clock)
    }

    fn reduce_batch<T: Trace>(
        &mut self,
        field: &Small31,
        limits: &ComputeLimits,
        trace: &mut T,
        clock: &mut Deadline,
    ) -> Result<kernel::Reduction, F4Error> {
        if T::RECORDS {
            self.report.send_rows(self.nvars, trace);
        }
        let workspace_limit = limits
            .memory
            .map(|limit| limit.saturating_sub(self.fixed_bytes(trace)));
        let mut context = kernel::ReductionContext::new(
            &self.basis,
            field,
            trace,
            clock,
            workspace_limit,
            limits.threads,
        );
        let reduction = kernel::reduce(&mut self.batch, &mut self.ws, &mut context)?;
        self.check_memory(limits.memory, trace)?;
        Ok(reduction)
    }

    fn build_matrix<T: Trace>(
        &mut self,
        selected: &[pairs::Pair],
        clock: &mut Deadline,
    ) -> Result<(), F4Error> {
        self.sym_table.clear();
        let sym = symbolic::preprocess(selected, &self.basis, &mut self.sym_table, clock)?;
        let rows = matrix::build(sym, &self.basis, &mut self.batch, &mut self.ws, clock)?;
        if T::RECORDS {
            self.report
                .collect_rows(&rows, &self.sym_table, &self.batch);
        }
        Ok(())
    }

    fn retry_batch(&mut self, selected: &mut Vec<pairs::Pair>) -> Result<(), F4Error> {
        if selected.len() < 2 {
            return Err(F4Error::MemoryLimitExceeded);
        }
        let half = selected.len() / 2;
        self.pairs.requeue(selected.split_off(half))?;
        self.sym_table.clear();
        self.sym_table.shrink();
        self.batch.clear();
        self.batch.shrink();
        self.ws.shrink();
        self.counters.batch_retries += 1;
        Ok(())
    }

    // Only the workspace grows during projection. Recorded runs never project.
    fn fixed_bytes<T: Trace>(&self, trace: &T) -> usize {
        self.basis
            .memory_bytes()
            .saturating_add(self.pairs.memory_bytes())
            .saturating_add(self.update_ws.memory_bytes())
            .saturating_add(self.sym_table.memory_bytes())
            .saturating_add(self.batch.bytes())
            .saturating_add(trace.held_bytes())
    }

    fn count_batch(&mut self) {
        self.counters.batches += 1;
        self.counters.matrix_rows +=
            self.batch.upper().len() as u64 + self.batch.lower().len() as u64;
        self.counters.matrix_columns += self.batch.ncols() as u64;
        self.counters.matrix_nonzeros += nonzeros(&self.batch);
    }

    fn insert_pivots<T: Trace>(
        &mut self,
        trace: &mut T,
        clock: &mut Deadline,
    ) -> Result<(), F4Error> {
        let first = self.basis.len() as u32;
        // Pair generation must precede retirement, even between pivots
        // of the same batch. Their leads can divide one another.
        for poly in self.adopt_pivots(clock)? {
            self.basis
                .insert(poly, &mut self.pairs, &mut self.update_ws, clock)?;
            if self.basis.is_unit() {
                break;
            }
        }
        if T::RECORDS {
            self.report
                .send_insertions(&self.batch, first..self.basis.len() as u32, trace);
        }
        Ok(())
    }

    fn adopt_pivots(&mut self, clock: &mut Deadline) -> Result<Vec<BasisPoly>, F4Error> {
        let mut fresh = Vec::new();
        reserve(&mut fresh, self.batch.new_pivots().len())?;
        // New pivots descend by leading monomial. Insertion starts at the smallest.
        for row in self.batch.new_pivots().iter().rev() {
            let columns = self.batch.row_columns(row);
            let monos = self.basis.adopt_monomials(
                &self.sym_table,
                columns.iter().map(|&col| self.batch.column(col)),
            )?;
            let coeffs = matrix::copy(self.batch.row_coeffs(row, &self.basis), clock)?;
            fresh.push(BasisPoly { monos, coeffs });
        }
        debug_assert!(
            fresh
                .windows(2)
                .all(|p| self.basis.table().cmp(p[0].lead(), p[1].lead()).is_lt())
        );
        Ok(fresh)
    }

    fn finish<T: Trace>(
        mut self,
        ring: &PolynomialRing,
        field: &Small31,
        limits: &ComputeLimits,
        trace: &mut T,
        clock: &mut Deadline,
    ) -> Result<(Vec<Polynomial>, RunCounters), F4Error> {
        self.counters.pairs = self.pairs.counters();
        self.counters.basis_monomials = self.basis.table().len();
        let room = self.remaining_memory(limits.memory, trace)?;
        if let Some(basis) = self.terminal_basis(ring, trace, room)? {
            return Ok((basis, self.counters));
        }
        let basis = self.interreduce(ring, field, limits, trace, clock)?;
        Ok((basis, self.counters))
    }

    fn terminal_basis<T: Trace>(
        &self,
        ring: &PolynomialRing,
        trace: &mut T,
        room: Option<usize>,
    ) -> Result<Option<Vec<Polynomial>>, F4Error> {
        if self.basis.is_unit() {
            check_memory(room, || {
                size_of::<Polynomial>() + size_of::<Term>() + heap_exps_bytes(ring.nvars())
            })?;
            if T::RECORDS {
                trace.returned(&[unit_element(&self.basis, &self.batch)]);
            }
            return Ok(Some(vec![ring.one()]));
        }
        if self.basis.live().is_empty() {
            if T::RECORDS {
                trace.returned(&[]);
            }
            return Ok(Some(Vec::new()));
        }
        Ok(None)
    }

    fn interreduce<T: Trace>(
        &mut self,
        ring: &PolynomialRing,
        field: &Small31,
        limits: &ComputeLimits,
        trace: &mut T,
        clock: &mut Deadline,
    ) -> Result<Vec<Polynomial>, F4Error> {
        clock.check()?;
        self.build_interreduction::<T>(clock)?;
        if T::RECORDS {
            self.report.send_rows(self.nvars, trace);
        }
        self.counters.batches += 1;
        self.counters.matrix_rows += self.batch.upper().len() as u64;
        self.counters.matrix_columns += self.batch.ncols() as u64;
        self.counters.matrix_nonzeros += nonzeros(&self.batch);
        kernel::interreduce(
            &mut self.batch,
            &self.basis,
            field,
            trace,
            &mut self.ws,
            clock,
        )?;
        if T::RECORDS {
            self.report.send_returned(&self.basis, &self.batch, trace);
        }
        self.check_memory(limits.memory, trace)?;
        // The final rows can share space with buffers from earlier batches.
        self.ws.shrink();
        if limits.memory.is_some() {
            self.pairs = PairSet::new();
            self.update_ws.clear();
            self.update_ws.shrink();
            self.batch.shrink();
            self.sym_table.shrink();
        }
        let room = self.remaining_memory(limits.memory, trace)?;
        convert_out(ring, &self.basis, &self.batch, &self.sym_table, clock, room)
    }

    fn build_interreduction<T: Trace>(&mut self, clock: &mut Deadline) -> Result<(), F4Error> {
        self.sym_table.clear();
        let sym = symbolic::preprocess_basis(&self.basis, &mut self.sym_table, clock)?;
        let rows = matrix::build(sym, &self.basis, &mut self.batch, &mut self.ws, clock)?;
        if T::RECORDS {
            self.report
                .collect_rows(&rows, &self.sym_table, &self.batch);
        }
        Ok(())
    }
}

/// The buffers the four reports of contract section 9.4 are built in.
///
/// The run holds one value, so a report costs no allocation after the
/// first batch that needs one.
#[derive(Default)]
struct Report {
    rows: Vec<BatchRow>,
    mults: Vec<u32>,
    exps: Vec<u32>,
    insertions: Vec<Insertion>,
    returned: Vec<Returned>,
}

impl Report {
    /// Collect the rows of the batch that `build` just wrote (report 1).
    ///
    /// The batch keeps no multiplier and no source, and it filters and
    /// sorts the rows, so the entries come from the symbolic rows the
    /// batch names.
    fn collect_rows<L: Lanes>(&mut self, rows: &[RawRow], table: &MonomialTable<L>, batch: &Batch) {
        self.rows.clear();
        self.mults.clear();
        let pivots = batch
            .upper()
            .iter()
            .enumerate()
            .map(|(slot, row)| (RowId::Pivot(slot as u32), row));
        let lower = batch
            .lower()
            .iter()
            .enumerate()
            .map(|(slot, row)| (RowId::Lower(slot as u32), row));
        for (place, row) in pivots.chain(lower) {
            let raw = rows[row.raw() as usize];
            self.rows.push(BatchRow {
                place,
                source: raw.source,
            });
            table.unpack(raw.mult, &mut self.exps);
            self.mults.extend_from_slice(&self.exps);
        }
    }

    /// Report the rows of the batch that is about to reduce.
    fn send_rows<T: Trace>(&self, nvars: usize, trace: &mut T) {
        trace.rows(&BatchRows {
            rows: &self.rows,
            mults: &self.mults,
            nvars,
        });
    }

    /// Report the elements the batch added to the basis (report 3).
    ///
    /// Insertion stops at a unit. Later pivots have no basis index.
    fn send_insertions<T: Trace>(
        &mut self,
        batch: &Batch,
        mut indices: std::ops::Range<u32>,
        trace: &mut T,
    ) {
        self.insertions.clear();
        self.insertions.extend(
            (batch.npiv()..batch.pivot_count())
                .rev()
                .map(|pivot| Insertion {
                    pivot,
                    basis: indices.next(),
                }),
        );
        trace.inserted(&self.insertions);
    }

    /// Report the basis the run returns (report 4).
    ///
    /// The entries are the pivot slots of the interreduction batch that
    /// hold a live basis element, in the order [`convert_out`] reads them.
    fn send_returned<L: Lanes, T: Trace>(
        &mut self,
        basis: &Basis<L>,
        batch: &Batch,
        trace: &mut T,
    ) {
        let elements = basis.live().len() as u32;
        self.returned.clear();
        self.returned.extend(
            batch
                .upper()
                .iter()
                .enumerate()
                .filter(|(_, row)| row.raw() < elements)
                .map(|(slot, _)| Returned::Pivot(slot as u32)),
        );
        trace.returned(&self.returned);
    }
}

/// The one element of a unit basis (report 4).
///
/// Seeding stops at the first constant generator, and that generator is
/// the live element. A batch instead installs the constant as the pivot of
/// the identity column.
fn unit_element<L: Lanes>(basis: &Basis<L>, batch: &Batch) -> Returned {
    if let Some(input) = basis.source(basis.live()[0]) {
        return Returned::Input(input);
    }
    let slot = (0..batch.pivot_count())
        .find(|&slot| batch.column(batch.pivot(slot).lead()) == MonomialId::ONE)
        .expect("the batch installed the constant pivot that took the unit basis");
    Returned::Pivot(slot)
}

/// The nonzero entries of every row of one batch.
fn nonzeros(batch: &Batch) -> u64 {
    let rows = batch.upper().iter().chain(batch.lower());
    rows.map(|row| row.len() as u64).sum()
}

// Counting all retained row buffers is linear in the largest batch.
fn check_memory(limit: Option<usize>, bytes: impl FnOnce() -> usize) -> Result<(), F4Error> {
    if limit.is_some_and(|max| bytes() > max) {
        return Err(F4Error::MemoryLimitExceeded);
    }
    Ok(())
}

/// The largest exponent any generator holds.
fn max_exponent(generators: &[Polynomial], clock: &mut Deadline) -> Result<u32, F4Error> {
    let mut max = 0;
    for generator in generators {
        clock.tick()?;
        for (_, exps) in generator.terms() {
            clock.tick()?;
            max = max.max(exps.iter().copied().max().unwrap_or(0));
        }
    }
    Ok(u32::from(max))
}

/// Intern the generators into the basis table (design section 2.1).
///
/// One pass, in the caller's order. The index of a generator in the result
/// is its public input index, which [`Basis::seed`] records.
fn intern_generators<L: Lanes>(
    generators: &[Polynomial],
    table: &mut MonomialTable<L>,
    clock: &mut Deadline,
) -> Result<Vec<InputPoly>, F4Error> {
    let mut inputs = Vec::new();
    reserve(&mut inputs, generators.len())?;
    let mut exps: Vec<u32> = Vec::new();
    for poly in generators {
        clock.tick()?;
        let mut monos = Vec::new();
        let mut coeffs = Vec::new();
        reserve(&mut monos, poly.terms().len())?;
        reserve(&mut coeffs, poly.terms().len())?;
        for (coeff, term) in poly.terms() {
            clock.tick()?;
            exps.clear();
            exps.extend(term.iter().map(|&e| u32::from(e)));
            monos.push(table.intern(&exps)?);
            // The ring caps the modulus at 2^31 - 1, so a residue fits a
            // u32.
            coeffs.push(coeff.value() as u32);
        }
        inputs.push(InputPoly { monos, coeffs });
    }
    Ok(inputs)
}

/// Convert the interreduced basis back to [`Polynomial`] (design section
/// 2.1).
///
/// The rows of `batch` are the live basis elements and the reducer
/// multiples symbolic closure added. A row whose `raw` index is below the
/// number of live elements is an element; the rest are dropped. The rows
/// are sorted by leading column ascending, so the result is sorted by
/// leading monomial descending.
fn convert_out<L: Lanes>(
    ring: &PolynomialRing,
    basis: &Basis<L>,
    batch: &Batch,
    table: &MonomialTable<L>,
    clock: &mut Deadline,
    room: Option<usize>,
) -> Result<Vec<Polynomial>, F4Error> {
    let elements = basis.live().len() as u32;
    let term_bytes = size_of::<Term>() + heap_exps_bytes(ring.nvars());
    let mut bytes = size_of::<Polynomial>()
        .saturating_mul(elements as usize)
        .saturating_add(size_of::<u32>().saturating_mul(ring.nvars()));
    check_memory(room, || bytes)?;
    let mut out = Vec::with_capacity(elements as usize);
    let mut exps = Vec::with_capacity(ring.nvars());
    for row in batch.upper() {
        clock.tick()?;
        if row.raw() >= elements {
            continue;
        }
        let cols = batch.row_columns(row);
        let vals = batch.row_coeffs(row, basis);
        bytes = bytes.saturating_add(term_bytes.saturating_mul(cols.len()));
        check_memory(room, || bytes)?;
        let mut terms: Vec<Term> = Vec::with_capacity(cols.len());
        // A row's columns ascend, so its monomials descend. A polynomial
        // holds its terms ascending.
        for (&col, &val) in cols.iter().zip(vals).rev() {
            clock.tick()?;
            table.unpack(batch.column(col), &mut exps);
            let mono: Exps = exps.iter().map(|&e| e as u16).collect();
            terms.push(Term {
                coeff: Felt::from_residue(u64::from(val)),
                mono: Monomial::from_exps(mono),
            });
        }
        out.push(Polynomial::from_sorted_terms(ring.clone(), terms));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ring(nvars: usize) -> PolynomialRing {
        let names: Vec<String> = (0..nvars).map(|i| format!("x{i}")).collect();
        PolynomialRing::prime_field(32003, names).expect("32003 is prime")
    }

    #[test]
    fn output_conversion_reserves_exponent_scratch() {
        let ring = ring(12);
        let basis = Basis::new(MonomialTable::<Lanes8>::new(ring.nvars()));
        let batch = Batch::default();
        let convert = |room| {
            convert_out(
                &ring,
                &basis,
                &batch,
                basis.table(),
                &mut Deadline::none(),
                Some(room),
            )
        };
        let bytes = size_of::<u32>() * ring.nvars();
        assert_eq!(convert(bytes - 1), Err(F4Error::MemoryLimitExceeded));
        assert_eq!(convert(bytes), Ok(Vec::new()));
    }

    fn parse(ring: &PolynomialRing, text: &str) -> Polynomial {
        ring.parse_polynomial(text).expect("the syntax holds")
    }

    fn schedule_limits() -> ComputeLimits {
        ComputeLimits {
            threads: Some(1),
            ..ComputeLimits::default()
        }
    }

    fn schedule_polynomials(ring: &PolynomialRing, texts: &[&str]) -> Vec<Polynomial> {
        texts.iter().map(|text| parse(ring, text)).collect()
    }

    fn schedule_input(
        prime: u64,
        variables: &[&str],
        texts: &[&str],
    ) -> (PolynomialRing, Vec<Polynomial>) {
        let ring = PolynomialRing::prime_field(prime, variables.iter().copied()).unwrap();
        let input = schedule_polynomials(&ring, texts);
        (ring, input)
    }

    fn assert_scheduled_basis(
        ring: &PolynomialRing,
        input: &[Polynomial],
        limits: &ComputeLimits,
        plan: &Plan,
        expected: &[&str],
    ) -> (RunCounters, RunCounters) {
        let expected = schedule_polynomials(ring, expected);
        let actual = apply(ring, input, limits, plan).unwrap();
        assert_eq!(actual, expected);
        let (cold, cold_counts) = solve(ring, input, limits).unwrap();
        assert_eq!(cold, expected);
        let (warm, warm_counts) =
            dispatch(ring, input, limits, &mut NoTrace, Schedule::apply(plan)).unwrap();
        assert_eq!(warm, expected);
        (warm_counts, cold_counts)
    }

    #[test]
    fn a_matching_schedule_replays_the_pair_batches() {
        let input = ["x^2 + y", "x*y + 2"];
        let expected = ["x^2 + y", "x*y + 2", "y^2 - 2*x"];
        let limits = schedule_limits();
        let (ring, input_at_five) = schedule_input(5, &["x", "y"], &input);
        let (learned, plan) = learn(&ring, &input_at_five, &limits).unwrap();
        assert_eq!(learned, schedule_polynomials(&ring, &expected));

        let (ring, input_at_seven) = schedule_input(7, &["x", "y"], &input);
        let (warm, cold) =
            assert_scheduled_basis(&ring, &input_at_seven, &limits, &plan, &expected);
        assert!(warm.replayed_batches > 0);
        assert_eq!(warm.replayed_batches + 1, cold.batches);
    }

    #[test]
    fn a_changed_pivot_tail_leaves_a_cold_suffix() {
        let input = ["x^2 + x + y", "x*y + 8*y + 1"];
        let limits = schedule_limits();
        let (ring, input_at_seven) = schedule_input(7, &["x", "y"], &input);
        let (learned, plan) = learn(&ring, &input_at_seven, &limits).unwrap();
        assert_eq!(
            learned,
            schedule_polynomials(&ring, &["x^2 + x + y", "x*y + y + 1", "y^2 - x"])
        );

        let (ring, input_at_eleven) = schedule_input(11, &["x", "y"], &input);
        let expected = ["x^2 + x + y", "x*y + 8*y + 1", "y^2 - x + y + 7"];
        let (warm, cold) =
            assert_scheduled_basis(&ring, &input_at_eleven, &limits, &plan, &expected);
        assert_eq!(warm.replayed_batches, 1);
        assert!(cold.batches > 2);
    }

    #[test]
    fn a_duplicate_after_monic_scaling_disables_the_schedule() {
        let variables = ["x", "y", "u", "v"];
        let input = ["u + v", "2*u + 16*v", "x^2 + y", "x*y + 2"];
        let limits = schedule_limits();
        let (ring, input_at_eleven) = schedule_input(11, &variables, &input);
        let (learned, plan) = learn(&ring, &input_at_eleven, &limits).unwrap();
        let expected = ["x^2 + y", "x*y + 2", "y^2 - 2*x", "u", "v"];
        assert_eq!(learned, schedule_polynomials(&ring, &expected));

        let (ring, input_at_seven) = schedule_input(7, &variables, &input);
        let expected = ["x^2 + y", "x*y + 2", "y^2 - 2*x", "u + v"];
        let (warm, cold) =
            assert_scheduled_basis(&ring, &input_at_seven, &limits, &plan, &expected);
        assert!(cold.batches > 1);
        assert_eq!(warm.replayed_batches, 0);
    }

    #[test]
    fn an_unlucky_prime_continues_into_a_wider_lane() {
        let variables = ["x", "y", "u"];
        let limits = schedule_limits();
        let systems = [
            (
                ["x^100*y^30 - 1", "x^30*y^100 - 1"],
                ["y^170 - x^40", "x^30*y^100 - 1", "x^70 - y^70", "u + 2"],
            ),
            (
                ["x^20000*y^6000 - 1", "x^6000*y^20000 - 1"],
                [
                    "y^34000 - x^8000",
                    "x^6000*y^20000 - 1",
                    "x^14000 - y^14000",
                    "u + 2",
                ],
            ),
        ];
        for ([first, second], expected) in systems {
            // The remainder at u = -2 is 7. Only the run over F_7 reaches the wide pairs.
            let input = ["u^2 + u + 5", "u + 2", first, second];
            let (eleven, input_at_eleven) = schedule_input(11, &variables, &input);
            let (learned, plan) = learn(&eleven, &input_at_eleven, &limits).unwrap();
            assert_eq!(learned, schedule_polynomials(&eleven, &["1"]));

            let (seven, input_at_seven) = schedule_input(7, &variables, &input);
            let (_, cold) =
                assert_scheduled_basis(&seven, &input_at_seven, &limits, &plan, &expected);
            assert_eq!(cold.lane_restarts, 1);

            let (learned, wider_plan) = learn(&seven, &input_at_seven, &limits).unwrap();
            assert_eq!(learned, schedule_polynomials(&seven, &expected));
            assert_eq!(
                apply(&eleven, &input_at_eleven, &limits, &wider_plan).unwrap(),
                schedule_polynomials(&eleven, &["1"])
            );
        }
    }

    #[test]
    fn first_prime_deduplication_gives_the_same_lift_at_each_thread_count() {
        use crate::compute::modular::primes::FIRST;
        use crate::{Backend, ComputeOptions, RationalOptions};

        let ring = PolynomialRing::rationals(["x", "y", "u", "v"]).unwrap();
        let duplicate = format!("u + {}*v", FIRST + 1);
        let generators = ["u + v", duplicate.as_str(), "x^2 + y", "x*y + 2"]
            .map(|text| ring.parse_polynomial(text).unwrap());
        let ideal = ring.ideal(generators).unwrap();
        let expected = ["x^2 + y", "x*y + 2", "y^2 - 2*x", "u", "v"]
            .map(|text| ring.parse_polynomial(text).unwrap());
        let run = |threads| {
            let options = RationalOptions::new()
                .compute(ComputeOptions::new().backend(Backend::F4).threads(threads));
            ideal.groebner_basis(options).unwrap()
        };

        let one = run(1);
        let four = run(4);
        assert_eq!(&*one, &expected);
        assert_eq!(&*four, &expected);
        assert_eq!(one.lift(), four.lift());
        assert_eq!(one.lift().unwrap().primes_discarded, 1);
    }
    #[test]
    fn the_run_counters_report_the_work() {
        let ring = ring(3);
        let generators = vec![
            parse(&ring, "x0^2 + x1*x2"),
            parse(&ring, "x0*x1 - x2^2"),
            parse(&ring, "x1^3 - x0*x2"),
        ];
        let (basis, counters) =
            solve(&ring, &generators, &ComputeLimits::default()).expect("no limit");

        assert!(!basis.is_empty());
        assert!(counters.batches > 1, "{counters:?}");
        assert!(counters.matrix_rows >= counters.batches, "{counters:?}");
        assert!(counters.matrix_columns > 0, "{counters:?}");
        assert!(
            counters.matrix_nonzeros >= counters.matrix_rows,
            "{counters:?}"
        );
        assert!(counters.new_pivots > 0, "{counters:?}");
        assert!(counters.pairs.generated > 0, "{counters:?}");
        assert!(counters.basis_monomials > 1, "{counters:?}");
        assert_eq!(counters.lane_restarts, 0, "{counters:?}");
    }

    #[test]
    fn a_wide_exponent_restarts_the_run_at_the_next_lane_width() {
        // x0^100 and x1^100 multiply to degree 200 in one variable pair,
        // which passes the 127 bound of Lanes8 during the run.
        let ring = ring(2);
        let generators = vec![
            parse(&ring, "x0^100*x1^30 - 1"),
            parse(&ring, "x0^30*x1^100 - 1"),
        ];
        let (basis, counters) =
            solve(&ring, &generators, &ComputeLimits::default()).expect("no limit");
        assert!(!basis.is_empty());
        assert_eq!(counters.lane_restarts, 1, "{counters:?}");
    }

    #[test]
    fn the_starting_width_follows_the_input_exponents() {
        assert_eq!(Width::for_exponent(0), Width::W8);
        assert_eq!(Width::for_exponent(127), Width::W8);
        assert_eq!(Width::for_exponent(128), Width::W16);
        assert_eq!(Width::for_exponent(32767), Width::W16);
        assert_eq!(Width::for_exponent(32768), Width::W32);
        assert_eq!(Width::for_exponent(MAX_EXPONENT), Width::W32);
    }

    #[test]
    fn an_external_cancellation_flag_reaches_every_f4_deadline() {
        let flag = Arc::new(AtomicBool::new(false));
        let limits = ComputeLimits {
            external_cancel: Some(Arc::clone(&flag)),
            ..ComputeLimits::default()
        };
        let mut clock = Deadline::of(&limits);
        for _ in 0..TICK {
            assert_eq!(clock.tick(), Ok(()));
        }
        flag.store(true, Ordering::Relaxed);
        for _ in 0..TICK - 1 {
            assert_eq!(clock.tick(), Ok(()));
        }
        assert_eq!(clock.tick(), Err(F4Error::Cancelled));
        let mut fork = clock.fork();
        assert_eq!(fork.check(), Err(F4Error::Cancelled));
    }
}
