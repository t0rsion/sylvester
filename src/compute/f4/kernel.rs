//! The reduction kernel and new pivot discovery (design section 3.7).
//!
//! One row reduces in three steps. It scatters into a dense `u64`
//! accumulator, one lane per column. It walks the columns in increasing
//! order and, at every column that has a pivot row, adds `p - v` times
//! that pivot's tail. It gathers what is left. The walk covers every
//! column of the row, and it sets every lane it reads to physical zero, so
//! the accumulator is clean for the next row without a clearing pass.
//!
//! The kernel reads column indices and coefficients. It never touches a
//! monomial table.

mod binary;

use super::field::Small31;
use super::matrix::{
    BasisCoeffs, Batch, NO_ROW, PartialRow, RowRef, Workspace, fill, reserve_exact,
};
use super::monomial::MonomialId;
use super::trace::{RowId, Trace};
use super::{Deadline, F4Error, reserve};

/// What one call to [`reduce`] produced.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct Reduction {
    /// The number of pivots installed, all in [`Batch::new_pivots`].
    pub(crate) new_pivots: u32,
    /// The number of rows that reduced to zero.
    pub(crate) zero_rows: u32,
    /// A new pivot is a nonzero constant, so the ideal is the whole ring.
    ///
    /// The run stops at once and returns the unit basis (design section
    /// 3.2). The rows after the constant are not reduced.
    pub(crate) unit: bool,
}

/// The accumulator, the pivot map, and the row the kernel is writing.
struct Scratch<'a> {
    acc: &'a mut [u64],
    pivot_at: &'a mut [u32],
    cols: &'a mut Vec<u32>,
    vals: &'a mut Vec<u32>,
}

pub(crate) struct ReductionContext<'a, B, T> {
    basis: &'a B,
    field: &'a Small31,
    trace: &'a mut T,
    clock: &'a mut Deadline,
    workspace_limit: Option<usize>,
    threads: Option<usize>,
}

impl<'a, B, T> ReductionContext<'a, B, T> {
    pub(crate) fn new(
        basis: &'a B,
        field: &'a Small31,
        trace: &'a mut T,
        clock: &'a mut Deadline,
        workspace_limit: Option<usize>,
        threads: Option<usize>,
    ) -> Self {
        Self {
            basis,
            field,
            trace,
            clock,
            workspace_limit,
            threads,
        }
    }
}

/// Reduce the `[C | D]` rows of `batch` and install the new pivots.
///
/// Rows reduce in batch order, and a row that survives becomes the pivot
/// of its leading column at once, so every later row reduces against it
/// (design section 3.7). After the row loop the new pivots are
/// interreduced backward, and [`Batch::new_pivots`] holds them sorted by
/// leading column.
///
/// `threads` is the count the caller asked for, or `None` for the rayon
/// global pool. A count of 1 keeps every row on the calling thread.
pub(crate) fn reduce<B, T>(
    batch: &mut Batch,
    ws: &mut Workspace,
    context: &mut ReductionContext<'_, B, T>,
) -> Result<Reduction, F4Error>
where
    B: BasisCoeffs + Sync,
    T: Trace,
{
    let ncols = batch.ncols();
    prepare(batch, ws, ncols)?;
    batch.debug_check_coeffs(context.basis);
    let spare = context
        .workspace_limit
        .map(|limit| limit.saturating_sub(ws.bytes()));
    if let Some(plan) = tile_plan::<T>(batch, context.field, context.threads, spare) {
        if matches!(plan, TilePlan::Shared(1)) {
            let (mut sc, _) = scratch(ws, ncols);
            return reduce_tiles(batch, &mut sc, context);
        }
        project(batch, ws, plan, context)?;
        if context.field.is_binary()
            && let Some(out) =
                binary::try_reduce(batch, ws, context.workspace_limit, context.clock)?
        {
            return Ok(out);
        }
        let (mut sc, rows) = scratch(ws, ncols);
        return reduce_lower_rows(batch, &mut sc, Some(&rows[..batch.lower().len()]), context);
    }
    let (mut sc, _) = scratch(ws, ncols);
    reduce_lower_rows(batch, &mut sc, None, context)
}

// Later tiles see all earlier pivots. The second walk only needs the
// pivots installed by earlier rows of the same tile.
fn reduce_tiles<B: BasisCoeffs, T: Trace>(
    batch: &mut Batch,
    sc: &mut Scratch<'_>,
    context: &mut ReductionContext<'_, B, T>,
) -> Result<Reduction, F4Error> {
    let mut acc = Vec::new();
    reserve_exact(&mut acc, batch.ncols())?;
    acc.resize(batch.ncols(), [0; TILE_ROWS]);
    let mut rows: [PartialRow; TILE_ROWS] = Default::default();
    // Only free columns can survive projection. Reserving this bound
    // keeps vector growth within the allowance checked by tile_plan.
    for row in &mut rows {
        row.reserve_columns(batch.nfree() as usize)?;
    }
    let mut out = Reduction::default();
    let count = batch.lower().len();
    'tiles: for start in (0..count).step_by(TILE_ROWS) {
        let end = (start + TILE_ROWS).min(count);
        let outputs = &mut rows[..end - start];
        Tile {
            acc: &mut acc,
            outputs,
            clock: context.clock,
        }
        .project(
            batch,
            context.basis,
            context.field,
            &batch.lower()[start..end],
            sc.pivot_at,
        )?;
        for (r, row) in (start..end).zip(outputs) {
            if reduce_lower_row(batch, sc, r, Some(row), &mut out, context)? {
                break 'tiles;
            }
        }
    }
    finish_reduction(batch, sc, batch.npiv() as usize, &mut out, context)?;
    Ok(out)
}

fn reduce_lower_rows<B, T>(
    batch: &mut Batch,
    sc: &mut Scratch<'_>,
    partials: Option<&[PartialRow]>,
    context: &mut ReductionContext<'_, B, T>,
) -> Result<Reduction, F4Error>
where
    B: BasisCoeffs,
    T: Trace,
{
    let npiv = batch.npiv() as usize;
    let mut out = Reduction::default();
    for r in 0..batch.lower().len() {
        context.clock.tick()?;
        let partial = partials.map(|rows| &rows[r]);
        if reduce_lower_row(batch, sc, r, partial, &mut out, context)? {
            break;
        }
    }
    finish_reduction(batch, sc, npiv, &mut out, context)?;
    Ok(out)
}

fn reduce_lower_row<B, T>(
    batch: &mut Batch,
    sc: &mut Scratch<'_>,
    index: usize,
    partial: Option<&PartialRow>,
    out: &mut Reduction,
    context: &mut ReductionContext<'_, B, T>,
) -> Result<bool, F4Error>
where
    B: BasisCoeffs,
    T: Trace,
{
    context.trace.start(RowId::Lower(index as u32));
    let (cols, vals) = if let Some(reduced) = partial {
        (reduced.cols.as_slice(), reduced.vals.as_slice())
    } else {
        let row = batch.lower()[index];
        (
            batch.row_columns(&row),
            batch.row_coeffs(&row, context.basis),
        )
    };
    if let Some(&first) = cols.first() {
        scatter(sc.acc, cols, vals);
        eliminate(
            batch,
            context.basis,
            context.field,
            context.trace,
            sc,
            first as usize,
            context.clock,
        )?;
    }
    if cols.is_empty() || sc.cols.is_empty() {
        out.zero_rows += 1;
        context.trace.end(None);
        return Ok(false);
    }
    let pivot = install(batch, context.field, context.trace, sc, NO_ROW)?;
    out.new_pivots += 1;
    let row = batch.pivot(pivot);
    let unit = row.len() == 1 && batch.column(row.lead()) == MonomialId::ONE;
    out.unit = unit;
    Ok(unit)
}

fn finish_reduction<B, T>(
    batch: &mut Batch,
    sc: &mut Scratch<'_>,
    npiv: usize,
    out: &mut Reduction,
    context: &mut ReductionContext<'_, B, T>,
) -> Result<(), F4Error>
where
    B: BasisCoeffs,
    T: Trace,
{
    sort_new_pivots(batch, context.trace, npiv);
    if out.unit {
        return Ok(());
    }
    for i in npiv as u32..batch.pivot_count() {
        sc.pivot_at[batch.pivot(i).lead() as usize] = i;
    }
    backward(
        batch,
        context.basis,
        context.field,
        context.trace,
        sc,
        npiv as u32,
        context.clock,
    )
}

/// Sort the pivots from `npiv` on, and report the permutation.
///
/// Contract section 9.4 report 2: entry `r` of the reported array is the
/// slot the row now at slot `npiv + r` held before the sort. The recorder
/// needs it because every pivot slot the backward pass reports is a
/// post-sort slot, while the row loop bound its nodes to pre-sort slots.
/// Two new pivots never lead in one column, so sorting the slots by
/// leading column gives the same permutation the batch applies.
fn sort_new_pivots<T: Trace>(batch: &mut Batch, trace: &mut T, npiv: usize) {
    if !T::RECORDS {
        batch.sort_pivots_from(npiv);
        return;
    }
    let mut order: Vec<u32> = (npiv as u32..batch.pivot_count()).collect();
    order.sort_by_key(|&slot| batch.pivot(slot).lead());
    batch.sort_pivots_from(npiv);
    trace.pivots_sorted(npiv as u32, &order);
}

impl PartialRow {
    fn reserve_columns(&mut self, count: usize) -> Result<(), F4Error> {
        reserve_exact(&mut self.cols, count)?;
        reserve_exact(&mut self.vals, count)
    }

    fn push(&mut self, col: u32, val: u32) -> Result<(), F4Error> {
        reserve(&mut self.cols, 1)?;
        reserve(&mut self.vals, 1)?;
        self.cols.push(col);
        self.vals.push(val);
        Ok(())
    }
}

/// The columns one walk covers between two reads of the clock.
///
/// Reading the clock costs more than one column, so the walk reads it once
/// per stride of columns. Each column applies at most one pivot, so the
/// stride bounds the overshoot of a deadline: a run past it stops inside
/// the row, after at most this many more pivot applications.
const WALK_STRIDE: usize = 1024;

/// The nonzero count one batch must reach before the parallel phase pays.
///
/// The estimate is the nonzero count of the rows to reduce, which is the
/// row count times the mean row length of design section 5. Below the
/// threshold a batch runs on the calling thread and makes no rayon call.
/// The value comes from the measurement in the M2 report: noon-6 and
/// cyclic-7, whose batches sit on both sides of it.
const PARALLEL_WORK_THRESHOLD: u64 = 2_500;

/// A tile shares the pivot traversal across several lower rows.
const TILE_ROWS: usize = 4;
const BINARY_ROWS: usize = u64::BITS as usize;

enum TilePlan {
    Word(usize),
    Shared(usize),
}

fn tile_plan<T: Trace>(
    batch: &Batch,
    field: &Small31,
    threads: Option<usize>,
    memory: Option<usize>,
) -> Option<TilePlan> {
    if T::RECORDS {
        return None;
    }
    let work = batch
        .lower()
        .iter()
        .map(|row| row.len() as u64)
        .sum::<u64>();
    if work < PARALLEL_WORK_THRESHOLD {
        return None;
    }
    let workers = if threads == Some(1) {
        1
    } else {
        rayon::current_num_threads()
    };
    let room = memory.is_none_or(|bytes| tile_estimate(batch, workers, field) <= bytes);
    if field.is_binary() {
        let tiles = batch.lower().len().div_ceil(BINARY_ROWS);
        return (workers > 1 || room).then_some(TilePlan::Word(workers.min(tiles)));
    }
    let tiled = room && batch.lower().len() / TILE_ROWS >= workers;
    if workers == 1 && !worth_single_tile(batch, tiled) {
        return None;
    }
    Some(if tiled {
        TilePlan::Shared(workers)
    } else {
        TilePlan::Word(workers)
    })
}

// Choose a wider tile only if even dense output rows leave room for the workers.
fn tile_estimate(batch: &Batch, workers: usize, field: &Small31) -> usize {
    let rows = if workers == 1 && !field.is_binary() {
        TILE_ROWS
    } else {
        batch.lower().len()
    };
    let row = (batch.nfree() as usize)
        .saturating_mul(2 * size_of::<u32>())
        .saturating_add(size_of::<PartialRow>());
    let scratch = batch.ncols().saturating_mul(size_of::<[u64; TILE_ROWS]>());
    row.saturating_mul(rows)
        .saturating_add(workers.saturating_mul(scratch))
}

// A second walk costs more than sharing short pivot tails.
fn worth_single_tile(batch: &Batch, tiled: bool) -> bool {
    tiled
        && batch.upper().iter().map(|row| row.len()).sum::<usize>()
            >= batch.upper().len().saturating_mul(16)
}

/// Reduce lower rows against the frozen pivots before installing new ones.
/// The scalar path records every step or handles a small batch directly.
///
/// A new pivot has no entry in a frozen pivot column. Applying it after
/// this phase therefore gives the same row as a single ordered walk.
fn project<B, T>(
    batch: &Batch,
    ws: &mut Workspace,
    plan: TilePlan,
    context: &mut ReductionContext<'_, B, T>,
) -> Result<(), F4Error>
where
    B: BasisCoeffs + Sync,
    T: Trace,
{
    match plan {
        TilePlan::Shared(workers) => project_rows::<TILE_ROWS, _, _>(batch, ws, workers, context),
        TilePlan::Word(workers) => project_rows::<1, _, _>(batch, ws, workers, context),
    }
}

fn project_rows<const N: usize, B, T>(
    batch: &Batch,
    ws: &mut Workspace,
    workers: usize,
    context: &mut ReductionContext<'_, B, T>,
) -> Result<(), F4Error>
where
    B: BasisCoeffs + Sync,
    T: Trace,
{
    context.clock.check()?;
    let ncols = batch.ncols();
    let rows = batch.lower().len();
    let worker_acc_bytes = workers
        .saturating_mul(ncols)
        .saturating_mul(size_of::<[u64; N]>());
    prepare_partials(&mut ws.partials, rows)?;
    let check = |ws: &Workspace| {
        super::check_memory(context.workspace_limit, || {
            ws.bytes().saturating_add(worker_acc_bytes)
        })
    };
    check(ws)?;
    let pivot_at = &ws.pivot_at[..ncols];
    let outputs = &mut ws.partials[..rows];
    run_tiles::<N, _>(
        batch,
        context.basis,
        context.field,
        outputs,
        workers,
        pivot_at,
        context.clock,
    )?;
    context.clock.check()?;
    check(ws)
}

fn run_tiles<const N: usize, B>(
    batch: &Batch,
    basis: &B,
    field: &Small31,
    partials: &mut [PartialRow],
    workers: usize,
    pivot_at: &[u32],
    template: &Deadline,
) -> Result<(), F4Error>
where
    B: BasisCoeffs + Sync,
{
    use rayon::prelude::*;
    let binary = N == 1 && field.is_binary();
    let width = if binary { BINARY_ROWS } else { N };
    let init = || (Vec::new(), template.fork());
    let process = |(acc, clock): &mut (Vec<[u64; N]>, Deadline),
                   (rows, outputs): (&[RowRef], &mut [PartialRow])| {
        if acc.is_empty() {
            reserve(acc, pivot_at.len())?;
            acc.resize(pivot_at.len(), [0; N]);
        }
        Tile {
            acc,
            outputs,
            clock,
        }
        .project(batch, basis, field, rows, pivot_at)
    };
    if workers == 1 {
        let mut scratch = init();
        for group in batch.lower().chunks(width).zip(partials.chunks_mut(width)) {
            process(&mut scratch, group)?;
        }
        Ok(())
    } else {
        batch
            .lower()
            .par_chunks(width)
            .zip(partials.par_chunks_mut(width))
            .try_for_each_init(init, process)
    }
}

struct Tile<'a, const N: usize> {
    acc: &'a mut [[u64; N]],
    outputs: &'a mut [PartialRow],
    clock: &'a mut Deadline,
}

impl<const N: usize> Tile<'_, N> {
    fn project<B: BasisCoeffs>(
        &mut self,
        batch: &Batch,
        basis: &B,
        field: &Small31,
        rows: &[RowRef],
        pivot_at: &[u32],
    ) -> Result<(), F4Error> {
        if N == 1 && field.is_binary() {
            return binary::project(
                batch,
                rows,
                pivot_at,
                self.acc.as_flattened_mut(),
                self.outputs,
                self.clock,
            );
        }
        let first = self.scatter(batch, basis, rows)?;
        walk_tile(batch, basis, field, first, pivot_at, self)
    }

    fn emit(&mut self, col: u32, vals: [u32; N]) -> Result<(), F4Error> {
        for (out, val) in self.outputs.iter_mut().zip(vals) {
            if val != 0 {
                out.push(col, val)?;
            }
        }
        Ok(())
    }

    fn scatter<B: BasisCoeffs>(
        &mut self,
        batch: &Batch,
        basis: &B,
        rows: &[RowRef],
    ) -> Result<usize, F4Error> {
        let mut first = self.acc.len();
        for (lane, (row, output)) in rows.iter().zip(&mut *self.outputs).enumerate() {
            self.clock.tick()?;
            output.cols.clear();
            output.vals.clear();
            first = first.min(row.lead() as usize);
            for (&col, &val) in batch
                .row_columns(row)
                .iter()
                .zip(batch.row_coeffs(row, basis))
            {
                debug_assert_eq!(self.acc[col as usize][lane], 0, "a lane was left dirty");
                self.acc[col as usize][lane] = u64::from(val);
            }
        }
        Ok(first)
    }
}

fn walk_tile<B, const N: usize>(
    batch: &Batch,
    basis: &B,
    field: &Small31,
    first: usize,
    pivot_at: &[u32],
    tile: &mut Tile<'_, N>,
) -> Result<(), F4Error>
where
    B: BasisCoeffs,
{
    for (col, &index) in pivot_at.iter().enumerate().skip(first) {
        if col.is_multiple_of(WALK_STRIDE) {
            tile.clock.check()?;
        }
        let pending = tile.acc[col];
        if pending == [0; N] {
            continue;
        }
        tile.acc[col] = [0; N];
        let vals = pending.map(|val| field.reduce_acc(val));
        if vals == [0; N] {
            continue;
        }
        if index == NO_ROW {
            tile.emit(col as u32, vals)?;
            continue;
        }
        let pivot = batch.pivot(index);
        debug_assert_eq!(pivot.lead() as usize, col, "the pivot map is wrong");
        field.axpy_rows(
            tile.acc,
            tail(batch.row_columns(&pivot)),
            tail(batch.row_coeffs(&pivot, basis)),
            vals.map(|val| field.sub(0, val)),
        );
    }
    Ok(())
}

fn prepare_partials(partials: &mut Vec<PartialRow>, rows: usize) -> Result<(), F4Error> {
    if partials.len() < rows {
        reserve(partials, rows - partials.len())?;
        partials.resize_with(rows, PartialRow::default);
    }
    Ok(())
}

/// Reduce the tail of every pivot row of `batch` (design section 3.8).
///
/// The caller builds a batch whose pivot rows are the whole basis: one
/// raw row per live element with multiplier 1, then symbolic
/// preprocessing, then [`super::matrix::build`]. Symbolic closure adds the
/// reducer multiples, and every element becomes the pivot row of its own
/// leading column.
///
/// Each row keeps its leading term and reduces its tail against the rows
/// with larger leading columns, which are the rows with smaller leading
/// monomials. Those rows are already reduced when the tail meets them,
/// because the pass runs in decreasing leading column order. An element
/// never reduces itself: its own leading monomial divides no monomial of
/// its own tail.
pub(crate) fn interreduce<B, T>(
    batch: &mut Batch,
    basis: &B,
    field: &Small31,
    trace: &mut T,
    ws: &mut Workspace,
    clock: &mut Deadline,
) -> Result<(), F4Error>
where
    B: BasisCoeffs,
    T: Trace,
{
    let ncols = batch.ncols();
    prepare(batch, ws, ncols)?;
    batch.debug_check_coeffs(basis);
    let (mut sc, _) = scratch(ws, ncols);
    backward(batch, basis, field, trace, &mut sc, 0, clock)
}

/// Size the accumulator and map every pivot column to its pivot row.
fn prepare(batch: &Batch, ws: &mut Workspace, ncols: usize) -> Result<(), F4Error> {
    if ws.acc.len() < ncols {
        let extra = ncols - ws.acc.len();
        reserve(&mut ws.acc, extra)?;
        ws.acc.resize(ncols, 0);
    }
    debug_assert!(
        ws.acc[..ncols].iter().all(|&lane| lane == 0),
        "a lane was left dirty"
    );
    fill(&mut ws.pivot_at, ncols, NO_ROW)?;
    for i in 0..batch.pivot_count() {
        ws.pivot_at[batch.pivot(i).lead() as usize] = i;
    }
    Ok(())
}

/// Borrow the accumulator, the pivot map, and the output row.
fn scratch(ws: &mut Workspace, ncols: usize) -> (Scratch<'_>, &[PartialRow]) {
    (
        Scratch {
            acc: &mut ws.acc[..ncols],
            pivot_at: &mut ws.pivot_at[..],
            cols: &mut ws.cols_out,
            vals: &mut ws.vals_out,
        },
        &ws.partials,
    )
}

/// Write one row into the accumulator.
fn scatter(acc: &mut [u64], cols: &[u32], vals: &[u32]) {
    debug_assert_eq!(cols.len(), vals.len(), "a row has one column per value");
    for (&col, &val) in cols.iter().zip(vals) {
        debug_assert_eq!(acc[col as usize], 0, "a lane was left dirty");
        acc[col as usize] = val as u64;
    }
}

/// Reduce the accumulator from column `first` on, and gather what is left.
///
/// The result is in `sc.cols` and `sc.vals`, ascending by column.
fn eliminate<B, T>(
    batch: &Batch,
    basis: &B,
    field: &Small31,
    trace: &mut T,
    sc: &mut Scratch<'_>,
    first: usize,
    clock: &mut Deadline,
) -> Result<(), F4Error>
where
    B: BasisCoeffs,
    T: Trace,
{
    walk(
        batch,
        basis,
        field,
        first,
        &mut WalkState {
            trace,
            acc: sc.acc,
            pivot_at: sc.pivot_at,
            cols_out: sc.cols,
            vals_out: sc.vals,
            clock,
        },
    )
}

/// The elimination walk over one accumulator.
///
/// `acc` holds the row, `pivot_at` maps a column to its pivot row, and
/// the result lands in `cols` and `vals`, ascending by column. Every lane
/// the walk reads becomes physical zero, so the accumulator is clean for
/// the next row without a clearing pass.
///
/// One row is unbounded work, so the walk reads the clock once per
/// [`WALK_STRIDE`] columns. A run past its deadline stops inside the row,
/// not after it.
struct WalkState<'a, T> {
    trace: &'a mut T,
    acc: &'a mut [u64],
    pivot_at: &'a [u32],
    cols_out: &'a mut Vec<u32>,
    vals_out: &'a mut Vec<u32>,
    clock: &'a mut Deadline,
}

fn walk<B, T>(
    batch: &Batch,
    basis: &B,
    field: &Small31,
    first: usize,
    state: &mut WalkState<'_, T>,
) -> Result<(), F4Error>
where
    B: BasisCoeffs,
    T: Trace,
{
    state.cols_out.clear();
    state.vals_out.clear();
    let ncols = state.acc.len();
    for col in first..ncols {
        if col.is_multiple_of(WALK_STRIDE) {
            state.clock.check()?;
        }
        let val = field.reduce_acc(state.acc[col]);
        // Every lane the walk reads becomes physical zero, including a
        // lane whose value is a nonzero multiple of p. The walk covers
        // every column of the row, so no clearing pass is needed.
        state.acc[col] = 0;
        if val == 0 {
            continue;
        }
        let index = state.pivot_at[col];
        if index == NO_ROW {
            state.cols_out.push(col as u32);
            state.vals_out.push(val);
            continue;
        }
        let pivot = batch.pivot(index);
        debug_assert_eq!(pivot.lead() as usize, col, "the pivot map is wrong");
        // The pivot's leading coefficient is 1 and lane `col` is already
        // zero, so applying the whole pivot row would write the leading
        // coefficient back. Only the tail is applied.
        let factor = field.sub(0, val);
        let cols = tail(batch.row_columns(&pivot));
        let vals = batch.row_coeffs(&pivot, basis);
        field.axpy(state.acc, cols, tail(vals), factor);
        state.trace.step(index, factor);
    }
    Ok(())
}

/// Normalize the gathered row, append it, and install it as a pivot.
fn install<T: Trace>(
    batch: &mut Batch,
    field: &Small31,
    trace: &mut T,
    sc: &mut Scratch<'_>,
    raw: u32,
) -> Result<u32, F4Error> {
    let lead = sc.vals[0];
    if lead != 1 {
        let scale = field.inv(lead);
        for val in sc.vals.iter_mut() {
            *val = field.reduce_acc(*val as u64 * scale as u64);
        }
        trace.scale(scale);
    }
    debug_assert_eq!(sc.vals[0], 1, "a new pivot is monic");
    let row = batch.push_owned(sc.cols, sc.vals, raw)?;
    let index = batch.push_pivot(row)?;
    sc.pivot_at[row.lead() as usize] = index;
    trace.end(Some(index));
    Ok(index)
}

/// Reduce the tail of every pivot from `from` on, backward.
///
/// The pivots from `from` on are sorted by leading column. The pass takes
/// them in decreasing leading column order, so a row meets only rows that
/// are already reduced.
fn backward<B, T>(
    batch: &mut Batch,
    basis: &B,
    field: &Small31,
    trace: &mut T,
    sc: &mut Scratch<'_>,
    from: u32,
    clock: &mut Deadline,
) -> Result<(), F4Error>
where
    B: BasisCoeffs,
    T: Trace,
{
    debug_assert!(
        (from + 1..batch.pivot_count()).all(|i| batch.pivot(i - 1).lead() < batch.pivot(i).lead()),
        "the backward pass needs the pivots sorted by leading column"
    );
    let mut index = batch.pivot_count();
    while index > from {
        clock.tick()?;
        index -= 1;
        let row = batch.pivot(index);
        if row.len() < 2 {
            continue;
        }
        let first = {
            let cols = batch.row_columns(&row);
            let vals = batch.row_coeffs(&row, basis);
            debug_assert_eq!(vals[0], 1, "a pivot is monic");
            scatter(sc.acc, tail(cols), tail(vals));
            cols[1] as usize
        };
        trace.start(RowId::Pivot(index));
        eliminate(batch, basis, field, trace, sc, first, clock)?;
        let unchanged = {
            let cols = batch.row_columns(&row);
            let vals = batch.row_coeffs(&row, basis);
            sc.cols[..] == cols[1..] && sc.vals[..] == vals[1..]
        };
        if unchanged {
            trace.end(Some(index));
            continue;
        }
        sc.cols.insert(0, row.lead());
        sc.vals.insert(0, 1);
        let new = batch.push_owned(sc.cols, sc.vals, row.raw())?;
        batch.set_pivot(index, new);
        trace.end(Some(index));
    }
    Ok(())
}

/// A row without its leading entry.
fn tail<T>(row: &[T]) -> &[T] {
    row.get(1..).unwrap_or(&[])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::compute::ComputeLimits;
    use crate::compute::f4::TICK;
    use crate::compute::f4::field::Small31;
    use crate::compute::f4::matrix::build;
    use crate::compute::f4::matrix::fixture::{Case, Row, fixture};
    use crate::compute::f4::trace::NoTrace;
    use crate::compute::f4::trace::{BatchRows, Insertion, Returned};
    use std::time::Instant;

    const SMALL_P: u32 = 101;
    const BENCH_P: u32 = 1073741827;

    /// A trace that counts what the kernel reports.
    #[derive(Default)]
    struct Counts {
        starts: u32,
        steps: u32,
        scales: u32,
        installed: u32,
    }

    impl Trace for Counts {
        const RECORDS: bool = true;

        fn restart(&mut self) {}

        fn rows(&mut self, _rows: &BatchRows<'_>) {}

        fn pivots_sorted(&mut self, _npiv: u32, _order: &[u32]) {}

        fn inserted(&mut self, _entries: &[Insertion]) {}

        fn returned(&mut self, _entries: &[Returned]) {}

        fn start(&mut self, _row: RowId) {
            self.starts += 1;
        }

        fn step(&mut self, _pivot: u32, factor: u32) {
            assert!(factor != 0, "a step with factor zero is not recorded");
            self.steps += 1;
        }

        fn scale(&mut self, _scalar: u32) {
            self.scales += 1;
        }

        fn end(&mut self, installed: Option<u32>) {
            if installed.is_some() {
                self.installed += 1;
            }
        }
    }

    struct Rng(u64);

    impl Rng {
        fn below(&mut self, n: u64) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (self.0 >> 33) % n
        }
    }

    /// A random matrix with `npiv` pivot columns and `nlower` rows to
    /// reduce.
    ///
    /// Every row leads in a pivot column, which is what symbolic
    /// preprocessing produces: a row is a multiple of a basis element, so
    /// its leading monomial has a divisor among the leads.
    fn random_case(rng: &mut Rng, p: u32, ncols: usize, npiv: usize, nlower: usize) -> Case {
        let mut pivot_cols: Vec<u32> = Vec::new();
        while pivot_cols.len() < npiv {
            let col = rng.below(ncols as u64) as u32;
            if !pivot_cols.contains(&col) {
                pivot_cols.push(col);
            }
        }
        pivot_cols.sort_unstable();
        let row = |lead: u32, monic: bool, rng: &mut Rng| {
            let mut cols = vec![lead];
            let mut vals = vec![if monic {
                1
            } else {
                1 + rng.below(p as u64 - 1) as u32
            }];
            for col in lead + 1..ncols as u32 {
                if rng.below(3) == 0 {
                    cols.push(col);
                    vals.push(1 + rng.below(p as u64 - 1) as u32);
                }
            }
            Row { cols, vals }
        };
        let upper = pivot_cols
            .iter()
            .map(|&lead| row(lead, true, rng))
            .collect();
        let lower = (0..nlower)
            .map(|_| {
                let lead = pivot_cols[rng.below(npiv as u64) as usize];
                row(lead, false, rng)
            })
            .collect();
        Case {
            p,
            ncols,
            pivot_cols,
            upper,
            lower,
        }
    }

    /// Reduce a case and report the new pivots and the counters.
    fn run(case: &Case, field: &Small31, ws: &mut Workspace) -> (Vec<Row>, Reduction) {
        let mut held = fixture(case);
        let (sym, sources) = held.split();
        let mut batch = Batch::default();
        build(sym, sources, &mut batch, ws, &mut Deadline::none()).unwrap();
        let mut clock = Deadline::none();
        let mut trace = NoTrace;
        let mut context =
            ReductionContext::new(sources, field, &mut trace, &mut clock, None, Some(1));
        let out = reduce(&mut batch, ws, &mut context).unwrap();
        let pivots = batch
            .new_pivots()
            .iter()
            .map(|row| Row {
                cols: batch.row_columns(row).to_vec(),
                vals: batch.row_coeffs(row, sources).to_vec(),
            })
            .collect();
        (pivots, out)
    }

    fn inverse(a: u64, p: u64) -> u64 {
        let (mut result, mut base, mut exp) = (1u64, a % p, p - 2);
        while exp > 0 {
            if exp & 1 == 1 {
                result = result * base % p;
            }
            base = base * base % p;
            exp >>= 1;
        }
        result
    }

    fn dense(ncols: usize, row: &Row) -> Vec<u64> {
        let mut out = vec![0u64; ncols];
        for (&col, &val) in row.cols.iter().zip(&row.vals) {
            out[col as usize] = val as u64;
        }
        out
    }

    fn sparse(row: &[u64]) -> Row {
        let mut out = Row {
            cols: Vec::new(),
            vals: Vec::new(),
        };
        for (col, &val) in row.iter().enumerate() {
            if val != 0 {
                out.cols.push(col as u32);
                out.vals.push(val as u32);
            }
        }
        out
    }

    /// Dense modular Gaussian elimination, the reference of design 3.7.
    fn reference(case: &Case) -> (Vec<Row>, Reduction) {
        let p = case.p as u64;
        let mut pivots: Vec<Option<Vec<u64>>> = vec![None; case.ncols];
        for row in &case.upper {
            pivots[row.cols[0] as usize] = Some(dense(case.ncols, row));
        }
        let mut out = Reduction::default();
        let mut leads: Vec<usize> = Vec::new();
        for row in &case.lower {
            let Some((lead, acc)) = reduce_reference_row(case, row, &pivots, p) else {
                out.zero_rows += 1;
                continue;
            };
            pivots[lead] = Some(acc);
            leads.push(lead);
            out.new_pivots += 1;
            if lead == case.ncols - 1 {
                out.unit = true;
                break;
            }
        }
        if !out.unit {
            backward_reference(&mut pivots, &mut leads, case.ncols, p);
        }
        leads.sort_unstable();
        let rows = leads
            .iter()
            .map(|&lead| sparse(pivots[lead].as_ref().unwrap()))
            .collect();
        (rows, out)
    }

    fn reduce_reference_row(
        case: &Case,
        row: &Row,
        pivots: &[Option<Vec<u64>>],
        p: u64,
    ) -> Option<(usize, Vec<u64>)> {
        let mut acc = dense(case.ncols, row);
        for col in 0..case.ncols {
            if acc[col] == 0 {
                continue;
            }
            if let Some(pivot) = &pivots[col] {
                subtract_reference(&mut acc, pivot, col, p);
                assert_eq!(acc[col], 0);
            }
        }
        let lead = acc.iter().position(|&value| value != 0)?;
        let scale = inverse(acc[lead], p);
        for value in &mut acc {
            *value = *value * scale % p;
        }
        Some((lead, acc))
    }

    fn backward_reference(
        pivots: &mut [Option<Vec<u64>>],
        leads: &mut [usize],
        ncols: usize,
        p: u64,
    ) {
        leads.sort_unstable();
        for &lead in leads.iter().rev() {
            let mut acc = pivots[lead].take().expect("a lead names a pivot");
            for col in lead + 1..ncols {
                if acc[col] == 0 {
                    continue;
                }
                if let Some(pivot) = &pivots[col] {
                    subtract_reference(&mut acc, pivot, col, p);
                }
            }
            pivots[lead] = Some(acc);
        }
    }

    fn subtract_reference(target: &mut [u64], pivot: &[u64], col: usize, p: u64) {
        let factor = p - target[col];
        for index in col..pivot.len() {
            target[index] = (target[index] + factor * pivot[index]) % p;
        }
    }

    fn check(case: &Case, field: &Small31) {
        let (want, want_out) = reference(case);
        let (got, got_out) = run(case, field, &mut Workspace::default());
        assert_eq!(got_out, want_out, "counters differ");
        assert_eq!(got.len(), want.len(), "pivot count differs");
        for (got, want) in got.iter().zip(&want) {
            assert_eq!(got.cols, want.cols, "columns differ");
            assert_eq!(got.vals, want.vals, "coefficients differ");
        }
    }

    #[test]
    fn random_batches_match_the_dense_reference() {
        let mut rng = Rng(0x5eed);
        let field = Small31::new(SMALL_P);
        for _ in 0..200 {
            let ncols = 4 + rng.below(20) as usize;
            let npiv = 1 + rng.below(ncols as u64 - 1) as usize;
            let nlower = 1 + rng.below(8) as usize;
            let case = random_case(&mut rng, SMALL_P, ncols, npiv, nlower);
            check(&case, &field);
        }
    }

    #[test]
    fn successive_tiles_match_dense_elimination_with_a_short_last_tile() {
        let mut rng = Rng(0x3617);
        for p in [3, BENCH_P, (1 << 31) - 1] {
            let case = random_case(&mut rng, p, 127, 61, 155);
            assert!(
                case.upper.iter().map(|r| r.cols.len()).sum::<usize>() >= case.upper.len() * 16
            );
            assert!(
                case.lower.iter().map(|r| r.cols.len() as u64).sum::<u64>()
                    >= PARALLEL_WORK_THRESHOLD
            );
            check(&case, &Small31::new(p));
        }
    }

    #[test]
    fn packed_binary_pivots_match_the_dense_reference() {
        let mut rng = Rng(0x6632);
        let field = Small31::new(2);
        for (ncols, upper, lower) in [(127, 55, 193), (128, 44, 192), (128, 63, 257)] {
            for _ in 0..4 {
                let case = random_case(&mut rng, 2, ncols, upper, lower);
                let work: u64 = case.lower.iter().map(|r| r.cols.len() as u64).sum();
                assert!(work >= PARALLEL_WORK_THRESHOLD);
                check(&case, &field);
            }
        }
    }

    #[test]
    fn random_batches_match_the_reference_at_the_benchmark_modulus() {
        let mut rng = Rng(0xf00d);
        for _ in 0..100 {
            let ncols = 4 + rng.below(20) as usize;
            let npiv = 1 + rng.below(ncols as u64 - 1) as usize;
            let case = random_case(&mut rng, BENCH_P, ncols, npiv, 6);
            check(&case, &Small31::new(BENCH_P));
        }
    }

    #[test]
    fn two_runs_agree() {
        let mut rng = Rng(0xabc);
        let case = random_case(&mut rng, SMALL_P, 24, 9, 7);
        let field = Small31::new(SMALL_P);
        let first = run(&case, &field, &mut Workspace::default());
        let second = run(&case, &field, &mut Workspace::default());
        assert_eq!(first.1, second.1);
        for (a, b) in first.0.iter().zip(&second.0) {
            assert_eq!(a.cols, b.cols);
            assert_eq!(a.vals, b.vals);
        }
    }

    #[test]
    fn a_long_chain_of_applications_stays_inside_the_lane() {
        // One row that meets 24 pivots in a row, each dense to the last
        // column, at the modulus the gate measures.
        let field = Small31::new(BENCH_P);
        let ncols = 30;
        let pivot_cols: Vec<u32> = (0..24).collect();
        let upper = pivot_cols
            .iter()
            .map(|&lead| Row {
                cols: (lead..ncols as u32).collect(),
                vals: core::iter::once(1)
                    .chain((lead + 1..ncols as u32).map(|c| BENCH_P - 1 - c))
                    .collect(),
            })
            .collect();
        let lower = vec![Row {
            cols: (0..ncols as u32).collect(),
            vals: (0..ncols as u32).map(|c| BENCH_P - 2 - c).collect(),
        }];
        let case = Case {
            p: BENCH_P,
            ncols,
            pivot_cols,
            upper,
            lower,
        };
        check(&case, &field);
    }

    #[test]
    fn a_pivot_never_writes_its_leading_coefficient_back() {
        let field = Small31::new(SMALL_P);
        let case = Case {
            p: SMALL_P,
            ncols: 3,
            pivot_cols: vec![0],
            upper: vec![Row {
                cols: vec![0, 2],
                vals: vec![1, 7],
            }],
            lower: vec![Row {
                cols: vec![0, 1],
                vals: vec![4, 5],
            }],
        };
        let (rows, out) = run(&case, &field, &mut Workspace::default());
        assert_eq!(out.new_pivots, 1);
        // 4x^2 + 5x reduced by x^2 + 7 gives 5x - 28, monic x - 28/5.
        assert_eq!(rows[0].cols, [1, 2]);
        assert_eq!(rows[0].vals[0], 1);
        check(&case, &field);
    }

    #[test]
    fn a_lane_holding_a_multiple_of_p_is_cleared() {
        // The first row leaves column 2 at 101, whose residue is zero. The
        // lane must be physically zero for the second row.
        let field = Small31::new(SMALL_P);
        let case = Case {
            p: SMALL_P,
            ncols: 4,
            pivot_cols: vec![0],
            upper: vec![Row {
                cols: vec![0, 2],
                vals: vec![1, 1],
            }],
            lower: vec![
                Row {
                    cols: vec![0, 1, 2],
                    vals: vec![1, 9, 1],
                },
                Row {
                    cols: vec![0, 2],
                    vals: vec![1, 3],
                },
            ],
        };
        let (rows, out) = run(&case, &field, &mut Workspace::default());
        assert_eq!(out.new_pivots, 2);
        assert_eq!(rows[0].cols, [1]);
        assert_eq!(rows[1].cols, [2]);
        assert_eq!(rows[1].vals, [1]);
        check(&case, &field);
    }

    #[test]
    fn a_constant_pivot_stops_the_batch() {
        let field = Small31::new(SMALL_P);
        let case = Case {
            p: SMALL_P,
            ncols: 2,
            pivot_cols: vec![0],
            upper: vec![Row {
                cols: vec![0, 1],
                vals: vec![1, 3],
            }],
            lower: vec![
                Row {
                    cols: vec![0, 1],
                    vals: vec![2, 5],
                },
                Row {
                    cols: vec![0],
                    vals: vec![4],
                },
            ],
        };
        let (rows, out) = run(&case, &field, &mut Workspace::default());
        assert!(out.unit, "a nonzero constant is the unit basis");
        assert_eq!(out.new_pivots, 1, "the rows after the constant are left");
        assert_eq!(rows[0].cols, [1]);
        assert_eq!(rows[0].vals, [1]);
    }

    #[test]
    fn a_reused_workspace_leaves_no_stale_lane() {
        let mut rng = Rng(0x1234);
        let first = random_case(&mut rng, SMALL_P, 18, 6, 5);
        let second = random_case(&mut rng, SMALL_P, 12, 4, 4);
        let field = Small31::new(SMALL_P);

        let mut shared = Workspace::default();
        run(&first, &field, &mut shared);
        let (reused, reused_out) = run(&second, &field, &mut shared);
        let (fresh, fresh_out) = run(&second, &field, &mut Workspace::default());

        assert_eq!(reused_out, fresh_out);
        for (a, b) in reused.iter().zip(&fresh) {
            assert_eq!(a.cols, b.cols);
            assert_eq!(a.vals, b.vals);
        }
    }

    #[test]
    fn the_trace_sees_every_row() {
        let field = Small31::new(SMALL_P);
        let mut rng = Rng(0x77);
        let case = random_case(&mut rng, SMALL_P, 16, 5, 4);
        let mut held = fixture(&case);
        let (sym, sources) = held.split();
        let mut batch = Batch::default();
        let mut ws = Workspace::default();
        build(sym, sources, &mut batch, &mut ws, &mut Deadline::none()).unwrap();
        let mut counts = Counts::default();
        let mut clock = Deadline::none();
        let mut context =
            ReductionContext::new(sources, &field, &mut counts, &mut clock, None, Some(1));
        let out = reduce(&mut batch, &mut ws, &mut context).unwrap();
        assert!(
            counts.starts >= case.lower.len() as u32,
            "every row to reduce starts"
        );
        assert!(counts.steps > 0);
        assert!(
            counts.installed >= out.new_pivots,
            "every new pivot is reported"
        );
        assert!(counts.scales <= case.lower.len() as u32);
    }

    #[test]
    fn interreduction_reduces_every_tail() {
        // x^2 + 5x and x + 2 as pivot rows. The first row's tail holds x,
        // which the second row reduces away.
        let field = Small31::new(SMALL_P);
        let case = Case {
            p: SMALL_P,
            ncols: 3,
            pivot_cols: vec![0, 1],
            upper: vec![
                Row {
                    cols: vec![0, 1],
                    vals: vec![1, 5],
                },
                Row {
                    cols: vec![1, 2],
                    vals: vec![1, 2],
                },
            ],
            lower: Vec::new(),
        };
        let mut held = fixture(&case);
        let (sym, sources) = held.split();
        let mut batch = Batch::default();
        let mut ws = Workspace::default();
        build(sym, sources, &mut batch, &mut ws, &mut Deadline::none()).unwrap();
        interreduce(
            &mut batch,
            sources,
            &field,
            &mut NoTrace,
            &mut ws,
            &mut Deadline::none(),
        )
        .unwrap();

        let rows: Vec<Row> = batch
            .upper()
            .iter()
            .map(|row| Row {
                cols: batch.row_columns(row).to_vec(),
                vals: batch.row_coeffs(row, sources).to_vec(),
            })
            .collect();
        assert_eq!(rows[0].cols, [0, 2]);
        assert_eq!(rows[0].vals, [1, SMALL_P - 10]);
        assert_eq!(rows[1].cols, [1, 2]);
        assert_eq!(rows[1].vals, [1, 2]);
    }

    /// A deadline that has already passed when the clock is first read.
    fn passed_deadline() -> Deadline {
        Deadline::of(&ComputeLimits {
            deadline: Some(Instant::now()),
            ..ComputeLimits::default()
        })
    }

    /// The walk starts one column past a stride boundary, so its first
    /// read of the clock falls inside the row. A walk that read the clock
    /// only between rows would finish this one.
    #[test]
    fn a_passed_deadline_stops_the_walk_inside_one_row() {
        let field = Small31::new(SMALL_P);
        let case = Case {
            p: SMALL_P,
            ncols: 1,
            pivot_cols: vec![0],
            upper: vec![Row {
                cols: vec![0],
                vals: vec![1],
            }],
            lower: Vec::new(),
        };
        let mut held = fixture(&case);
        let (_, sources) = held.split();
        let ncols = 2 * WALK_STRIDE;
        let mut acc = vec![0u64; ncols];
        let pivot_at = vec![NO_ROW; ncols];
        let (mut cols, mut vals) = (Vec::new(), Vec::new());
        let mut walk_with = |clock: &mut Deadline| {
            let mut state = WalkState {
                trace: &mut NoTrace,
                acc: &mut acc,
                pivot_at: &pivot_at,
                cols_out: &mut cols,
                vals_out: &mut vals,
                clock,
            };
            walk(&Batch::default(), sources, &field, 1, &mut state)
        };
        assert_eq!(walk_with(&mut Deadline::none()), Ok(()));
        assert_eq!(walk_with(&mut passed_deadline()), Err(F4Error::Timeout));
    }

    #[test]
    fn worker_memory_counts_live_buffers_only_during_projection() {
        let case = random_case(&mut Rng(0x9746), SMALL_P, 67, 38, 129);
        let mut held = fixture(&case);
        let (sym, sources) = held.split();
        let mut batch = Batch::default();
        let mut ws = Workspace::default();
        let field = Small31::new(SMALL_P);
        let clock = &mut Deadline::none();
        build(sym, sources, &mut batch, &mut ws, clock).unwrap();
        prepare(&batch, &mut ws, batch.ncols()).unwrap();
        let mut trace = NoTrace;
        let mut context = ReductionContext::new(sources, &field, &mut trace, clock, None, Some(1));
        project(&batch, &mut ws, TilePlan::Word(1), &mut context).unwrap();
        let retained = ws.bytes();
        let peak = retained + batch.ncols() * size_of::<u64>();
        context.workspace_limit = Some(peak - 1);
        assert_eq!(
            project(&batch, &mut ws, TilePlan::Word(1), &mut context),
            Err(F4Error::MemoryLimitExceeded)
        );
        context.workspace_limit = Some(peak);
        project(&batch, &mut ws, TilePlan::Word(1), &mut context).unwrap();
        assert_eq!(ws.bytes(), retained);
    }

    #[test]
    fn tiled_rows_match_scalar_partial_reduction() {
        let mut rng = Rng(0x789);
        for p in [2, 3, 65521, 65537, SMALL_P, (1 << 31) - 1] {
            let case = random_case(&mut rng, p, 67, 38, 2 * BINARY_ROWS + 3);
            let mut held = fixture(&case);
            let (sym, sources) = held.split();
            let mut batch = Batch::default();
            let mut ws = Workspace::default();
            let field = Small31::new(p);
            let clock = &mut Deadline::none();
            build(sym, sources, &mut batch, &mut ws, clock).unwrap();
            let ncols = batch.ncols();
            prepare(&batch, &mut ws, ncols).unwrap();
            let pivot_at = &ws.pivot_at[..ncols];
            let mut scalar = Vec::new();
            let mut tiled = Vec::new();
            prepare_partials(&mut scalar, batch.lower().len()).unwrap();
            prepare_partials(&mut tiled, batch.lower().len()).unwrap();
            run_tiles::<1, _>(&batch, sources, &field, &mut scalar, 1, pivot_at, clock).unwrap();
            run_tiles::<TILE_ROWS, _>(&batch, sources, &field, &mut tiled, 1, pivot_at, clock)
                .unwrap();
            for (scalar, tiled) in scalar.iter().zip(&tiled) {
                assert_eq!(tiled.cols, scalar.cols);
                assert_eq!(tiled.vals, scalar.vals);
            }
        }
    }

    /// Every row leads in batch column 1 and the batch has fewer than
    /// [`WALK_STRIDE`] columns, so no walk reads the clock. Only the
    /// per-row tick of the tile can stop it inside the batch.
    #[test]
    fn a_passed_deadline_stops_the_tile_walk_inside_one_batch() {
        let field = Small31::new(SMALL_P);
        let lower = Row {
            cols: vec![1, 4],
            vals: vec![2, 7],
        };
        let case = Case {
            p: SMALL_P,
            ncols: 8,
            pivot_cols: vec![0, 1],
            upper: vec![
                Row {
                    cols: vec![0, 2],
                    vals: vec![1, 3],
                },
                Row {
                    cols: vec![1, 3],
                    vals: vec![1, 5],
                },
            ],
            lower: vec![lower; 4 * TICK as usize],
        };
        let mut held = fixture(&case);
        let (sym, sources) = held.split();
        let mut batch = Batch::default();
        let mut ws = Workspace::default();
        build(sym, sources, &mut batch, &mut ws, &mut Deadline::none()).unwrap();
        let ncols = batch.ncols();
        prepare(&batch, &mut ws, ncols).unwrap();
        let mut partials = Vec::new();
        prepare_partials(&mut partials, batch.lower().len()).unwrap();
        let mut run = |template: &Deadline| {
            run_tiles::<TILE_ROWS, _>(
                &batch,
                sources,
                &field,
                &mut partials,
                1,
                &ws.pivot_at[..ncols],
                template,
            )
        };
        assert_eq!(run(&Deadline::none()), Ok(()));
        assert_eq!(run(&passed_deadline()), Err(F4Error::Timeout));
    }
}
