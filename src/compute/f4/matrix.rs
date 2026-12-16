//! Matrix construction for one batch (design section 3.6).
//!
//! [`build`] turns the symbolic preprocessing output into a [`Batch`]: a
//! column numbering, one flat arena of column indices, and one [`RowRef`]
//! per row. A row that comes from a basis element names that element's
//! coefficient vector instead of copying it. Multiplying a polynomial by
//! a monomial permutes nothing and scales nothing, so the support changes
//! and the coefficients do not.
//!
//! Columns descend in grevlex order, so the support of each multiple
//! has increasing column indices in the source's coefficient order.

use core::mem::size_of;
use core::ops::Range;

use super::basis::Basis;
use super::monomial::{Lanes, MonomialId, MonomialTable};
use super::symbolic::{RawRow, Symbolic};
use super::{Deadline, F4Error, reserve};

/// The absent row or column index.
pub(crate) const NO_ROW: u32 = u32::MAX;

/// Where a matrix row reads its coefficients.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum CoeffSrc {
    /// The coefficient vector of basis element `source`.
    Basis(u32),
    /// The first coefficient in the batch arena for a row the kernel computed.
    Owned(usize),
}

/// One row of a batch: a column range, a coefficient source, and a lead.
///
/// `cols` names a range of [`Batch::support`]. The columns ascend, so the
/// leading entry is the first one and `lead` is the smallest column index
/// of the row. The coefficients are as long as the range and are in the
/// same order.
#[derive(Clone, Copy, Debug)]
pub(crate) struct RowRef {
    start: usize,
    len: usize,
    coeffs: CoeffSrc,
    lead: u32,
    raw: u32,
}

impl RowRef {
    /// The range of [`Batch::support`] that holds this row's columns.
    pub(crate) fn cols(&self) -> Range<usize> {
        self.start..self.start + self.len
    }

    /// The number of nonzero entries.
    pub(crate) fn len(&self) -> usize {
        self.len
    }

    /// The row's leading column, which is its smallest column index.
    pub(crate) fn lead(&self) -> u32 {
        self.lead
    }

    /// Where the coefficients live.
    #[cfg(test)]
    pub(crate) fn coeffs(&self) -> CoeffSrc {
        self.coeffs
    }

    /// The symbolic row this row came from, or [`NO_ROW`].
    ///
    /// The kernel keeps the value when it rewrites a row, so a reduced
    /// pivot still names the raw row it started as. A row the kernel
    /// created has no raw row.
    pub(crate) fn raw(&self) -> u32 {
        self.raw
    }
}

/// What the reduction kernel reads from the working basis.
///
/// The kernel reads one coefficient slice per basis element.
pub(crate) trait BasisCoeffs {
    /// The coefficients of basis element `source`, descending by
    /// monomial.
    ///
    /// The element is monic, so the first value is 1, and the tail is
    /// `coeffs(source)[1..]`. The length is the number of terms, which is
    /// the length of every matrix row built from this element.
    fn coeffs(&self, source: u32) -> &[u32];
}

impl<L: Lanes> BasisCoeffs for Basis<L> {
    fn coeffs(&self, source: u32) -> &[u32] {
        &self.poly(source).coeffs
    }
}

/// One reduction matrix, with its column numbering and its rows.
///
/// [`build`] takes the column and support arenas from symbolic preprocessing.
/// `pivots` holds the `[A | B]` reducer
/// rows first, one per pivot column and sorted by leading column, and the
/// pivots the kernel installs after them. `lower` holds the `[C | D]`
/// rows still to reduce, in symbolic row order.
#[derive(Default)]
pub(crate) struct Batch {
    columns: Vec<MonomialId>,
    npiv: u32,
    support: Vec<u32>,
    pivots: Vec<RowRef>,
    lower: Vec<RowRef>,
    vals: Vec<u32>,
}

impl Batch {
    /// Drop every row, keeping the allocations.
    pub(crate) fn clear(&mut self) {
        self.columns.clear();
        self.npiv = 0;
        self.support.clear();
        self.pivots.clear();
        self.lower.clear();
        self.vals.clear();
    }

    /// Release every byte the batch's arenas hold above their contents.
    ///
    /// The memory retry of design section 3.9 calls this after
    /// [`Batch::clear`], because the estimate counts capacity.
    pub(crate) fn shrink(&mut self) {
        self.columns.shrink_to_fit();
        self.support.shrink_to_fit();
        self.pivots.shrink_to_fit();
        self.lower.shrink_to_fit();
        self.vals.shrink_to_fit();
    }

    /// The number of columns.
    pub(crate) fn ncols(&self) -> usize {
        self.columns.len()
    }

    /// The number of pivot columns, which is the number of reducer rows.
    pub(crate) fn npiv(&self) -> u32 {
        self.npiv
    }

    /// The number of columns with no reducer row.
    pub(crate) fn nfree(&self) -> u32 {
        self.ncols() as u32 - self.npiv
    }

    /// The column monomials, descending under the table order.
    #[cfg(test)]
    pub(crate) fn columns(&self) -> &[MonomialId] {
        &self.columns
    }

    /// The monomial of column `col`.
    pub(crate) fn column(&self, col: u32) -> MonomialId {
        self.columns[col as usize]
    }

    /// The `[A | B]` reducer rows, sorted by leading column.
    pub(crate) fn upper(&self) -> &[RowRef] {
        &self.pivots[..self.npiv as usize]
    }

    /// The `[C | D]` rows still to reduce, in symbolic row order.
    pub(crate) fn lower(&self) -> &[RowRef] {
        &self.lower
    }

    /// The pivots the kernel installed, sorted by leading column.
    ///
    /// Leading columns ascend, so leading monomials descend. Design
    /// section 3.3 inserts new elements in increasing leading monomial
    /// order, so it reads this slice in reverse.
    pub(crate) fn new_pivots(&self) -> &[RowRef] {
        &self.pivots[self.npiv as usize..]
    }

    /// The columns of `row`, ascending.
    pub(crate) fn row_columns(&self, row: &RowRef) -> &[u32] {
        &self.support[row.cols()]
    }

    /// The coefficients of `row`, in column order.
    pub(crate) fn row_coeffs<'a, B: BasisCoeffs>(
        &'a self,
        row: &RowRef,
        basis: &'a B,
    ) -> &'a [u32] {
        match row.coeffs {
            CoeffSrc::Basis(source) => basis.coeffs(source),
            CoeffSrc::Owned(start) => &self.vals[start..][..row.len],
        }
    }

    /// The bytes the batch's allocations hold, counting capacities.
    pub(crate) fn bytes(&self) -> usize {
        capacity_bytes::<MonomialId>(self.columns.capacity())
            .saturating_add(capacity_bytes::<u32>(self.support.capacity()))
            .saturating_add(capacity_bytes::<RowRef>(self.pivots.capacity()))
            .saturating_add(capacity_bytes::<RowRef>(self.lower.capacity()))
            .saturating_add(capacity_bytes::<u32>(self.vals.capacity()))
    }

    /// Check the structure of the matrix, in debug builds.
    ///
    /// Three of the four conditions of design section 3.6 are here: one
    /// reducer row per pivot column, that row's lead equal to its pivot
    /// column, and the pivot columns in descending monomial order. The
    /// fourth condition is monic basis elements, which needs the basis
    /// and is checked in [`Batch::debug_check_coeffs`].
    pub(crate) fn debug_check<L: Lanes>(&self, table: &MonomialTable<L>) {
        if !cfg!(debug_assertions) {
            return;
        }
        self.debug_check_columns(table);
        self.debug_check_rows();
    }

    fn debug_check_columns<L: Lanes>(&self, table: &MonomialTable<L>) {
        for pair in self.columns.windows(2) {
            assert_eq!(
                table.cmp(pair[0], pair[1]),
                core::cmp::Ordering::Greater,
                "columns must descend under the table order"
            );
        }
        assert!(self.npiv as usize <= self.ncols());
        assert_eq!(
            self.npiv as usize,
            self.upper().len(),
            "a pivot column takes exactly one reducer row"
        );
        for pair in self.upper().windows(2) {
            assert!(
                pair[0].lead < pair[1].lead,
                "two reducer rows share a pivot column"
            );
        }
    }

    fn debug_check_rows(&self) {
        for row in self.pivots.iter().chain(&self.lower) {
            let cols = self.row_columns(row);
            assert!(!cols.is_empty(), "a matrix row holds at least one entry");
            assert_eq!(cols[0], row.lead, "the lead is the row's first column");
            assert!(
                cols.windows(2).all(|w| w[0] < w[1]),
                "a row's columns must ascend strictly"
            );
            assert!(
                (row.lead as usize) < self.columns.len(),
                "a column index is inside the batch"
            );
        }
    }

    /// Check the coefficients of every row, in debug builds.
    ///
    /// This is the fourth condition of design section 3.6: every basis
    /// element is monic, so the reducer rows carry a leading 1 and `A` is
    /// unit upper triangular. It also checks that a row is as long as its
    /// coefficient vector.
    pub(crate) fn debug_check_coeffs<B: BasisCoeffs>(&self, basis: &B) {
        if !cfg!(debug_assertions) {
            return;
        }
        for row in self.pivots.iter().chain(&self.lower) {
            let vals = self.row_coeffs(row, basis);
            assert_eq!(
                vals.len(),
                row.len,
                "a row is as long as its coefficient vector"
            );
        }
        for row in self.upper() {
            let vals = self.row_coeffs(row, basis);
            assert_eq!(vals[0], 1, "a reducer row must be monic");
        }
    }

    /// Append one row the kernel computed, and return it.
    ///
    /// `cols` and `vals` describe the row in ascending column order.
    pub(super) fn push_owned(
        &mut self,
        cols: &[u32],
        vals: &[u32],
        raw: u32,
    ) -> Result<RowRef, F4Error> {
        debug_assert_eq!(cols.len(), vals.len(), "a row has one column per value");
        debug_assert!(!cols.is_empty(), "an empty row is not a pivot");
        reserve(&mut self.support, cols.len())?;
        reserve(&mut self.vals, vals.len())?;
        let row = RowRef {
            start: self.support.len(),
            len: cols.len(),
            coeffs: CoeffSrc::Owned(self.vals.len()),
            lead: cols[0],
            raw,
        };
        self.support.extend_from_slice(cols);
        self.vals.extend_from_slice(vals);
        Ok(row)
    }

    /// Install `row` as a new pivot and return its index in `pivots`.
    pub(super) fn push_pivot(&mut self, row: RowRef) -> Result<u32, F4Error> {
        reserve(&mut self.pivots, 1)?;
        self.pivots.push(row);
        Ok(self.pivots.len() as u32 - 1)
    }

    /// The pivot row at index `index` of the combined pivot list.
    pub(super) fn pivot(&self, index: u32) -> RowRef {
        self.pivots[index as usize]
    }

    /// Replace the pivot row at index `index`.
    pub(super) fn set_pivot(&mut self, index: u32, row: RowRef) {
        debug_assert_eq!(
            self.pivots[index as usize].lead, row.lead,
            "a pivot keeps its leading column"
        );
        self.pivots[index as usize] = row;
    }

    /// Sort the pivots from `from` on by leading column, ascending.
    pub(super) fn sort_pivots_from(&mut self, from: usize) {
        self.pivots[from..].sort_unstable_by_key(|row| row.lead);
    }

    /// The number of pivot rows: the reducer rows and the installed
    /// pivots.
    pub(super) fn pivot_count(&self) -> u32 {
        self.pivots.len() as u32
    }
}

/// Input rows reference coefficients in the current basis. Only their
/// column indices and those of the output pivots persist between primes.
pub(super) struct Layout {
    words: Vec<u64>,
    support: Vec<u32>,
    upper: Vec<RowRef>,
    lower: Vec<RowRef>,
    shape: Vec<u32>,
}

impl Layout {
    pub(super) fn capture<L: Lanes>(
        batch: &Batch,
        table: &MonomialTable<L>,
        room: usize,
        clock: &mut Deadline,
    ) -> Result<Option<Self>, F4Error> {
        // Owned rows append equally many entries to both arenas.
        let input = &batch.support[..batch.support.len() - batch.vals.len()];
        let count = batch.ncols().saturating_mul(table.column_words());
        let mut pivot_terms = batch.new_pivots().len();
        for row in batch.new_pivots() {
            clock.tick()?;
            pivot_terms = pivot_terms.saturating_add(row.len());
        }
        let bytes = capacity_bytes::<u64>(count)
            .saturating_add(size_of_val(input))
            .saturating_add(size_of_val(batch.upper()))
            .saturating_add(size_of_val(batch.lower()))
            .saturating_add(capacity_bytes::<u32>(pivot_terms));
        if bytes > room || count == 0 {
            return Ok(None);
        }
        let layout = Self {
            words: Self::pack(batch, table, count, clock)?,
            support: copy(input, clock)?,
            upper: copy(batch.upper(), clock)?,
            lower: copy(batch.lower(), clock)?,
            shape: Self::shape(batch, pivot_terms, clock)?,
        };
        Ok((layout.bytes() <= room).then_some(layout))
    }

    fn pack<L: Lanes>(
        batch: &Batch,
        table: &MonomialTable<L>,
        count: usize,
        clock: &mut Deadline,
    ) -> Result<Vec<u64>, F4Error> {
        let mut words = Vec::new();
        reserve_exact(&mut words, count)?;
        for &mono in &batch.columns {
            clock.tick()?;
            words.extend_from_slice(table.words_of(mono));
        }
        Ok(words)
    }

    fn shape(batch: &Batch, pivot_terms: usize, clock: &mut Deadline) -> Result<Vec<u32>, F4Error> {
        let mut shape = Vec::new();
        reserve_exact(&mut shape, pivot_terms)?;
        for row in batch.new_pivots() {
            clock.tick()?;
            shape.push(row.len() as u32);
            extend(&mut shape, batch.row_columns(row), clock)?;
        }
        Ok(shape)
    }

    pub(super) fn restore<L: Lanes>(
        &self,
        batch: &mut Batch,
        table: &mut MonomialTable<L>,
        clock: &mut Deadline,
    ) -> Result<(), F4Error> {
        clock.check()?;
        table.clear();
        batch.clear();
        let width = table.column_words();
        reserve(&mut batch.columns, self.words.len() / width)?;
        for packed in self.words.chunks_exact(width) {
            clock.tick()?;
            batch.columns.push(table.intern_column(packed)?);
        }
        extend(&mut batch.support, &self.support, clock)?;
        extend(&mut batch.pivots, &self.upper, clock)?;
        extend(&mut batch.lower, &self.lower, clock)?;
        batch.npiv = self.upper.len() as u32;
        batch.debug_check(table);
        clock.check()
    }

    pub(super) fn matches(&self, batch: &Batch, clock: &mut Deadline) -> Result<bool, F4Error> {
        let mut expected = self.shape.as_slice();
        for row in batch.new_pivots() {
            clock.tick()?;
            let Some((&len, rest)) = expected.split_first() else {
                return Ok(false);
            };
            if len as usize != row.len() || !rest.starts_with(batch.row_columns(row)) {
                return Ok(false);
            }
            expected = &rest[row.len()..];
        }
        Ok(expected.is_empty())
    }

    pub(super) fn bytes(&self) -> usize {
        capacity_bytes::<u64>(self.words.capacity())
            .saturating_add(capacity_bytes::<u32>(self.support.capacity()))
            .saturating_add(capacity_bytes::<RowRef>(self.upper.capacity()))
            .saturating_add(capacity_bytes::<RowRef>(self.lower.capacity()))
            .saturating_add(capacity_bytes::<u32>(self.shape.capacity()))
    }
}

/// Arenas and accumulators that outlive one batch.
///
/// The run holds one value. Every vector is truncated between batches and
/// never dropped, so the run keeps the allocations it already made.
#[derive(Default)]
pub(crate) struct Workspace {
    /// Maps each monomial ID in the batch table to its column, if any.
    col_map: Vec<u32>,
    /// One `u64` lane per column. Every lane is zero between rows.
    pub(super) acc: Vec<u64>,
    /// Maps a column to its pivot row, or [`NO_ROW`].
    pub(super) pivot_at: Vec<u32>,
    /// The columns of the row the kernel is writing.
    pub(super) cols_out: Vec<u32>,
    /// The coefficients of the row the kernel is writing.
    pub(super) vals_out: Vec<u32>,
    /// One partly reduced row per row to reduce, written by the parallel
    /// phase of the kernel.
    pub(super) partials: Vec<PartialRow>,
}

/// One row after the parallel phase reduced it against the frozen
/// pivots.
///
/// The row is empty when it reduced to zero. Both vectors keep their
/// allocation between batches.
#[derive(Default)]
pub(super) struct PartialRow {
    pub(super) cols: Vec<u32>,
    pub(super) vals: Vec<u32>,
}

impl Workspace {
    /// Release every byte the workspace holds above its contents.
    ///
    /// The memory retry of design section 3.9 calls this, because the
    /// estimate counts capacity. The next batch sizes the buffers again.
    pub(crate) fn shrink(&mut self) {
        self.col_map = Vec::new();
        self.acc = Vec::new();
        self.pivot_at = Vec::new();
        self.cols_out = Vec::new();
        self.vals_out = Vec::new();
        self.partials = Vec::new();
    }

    /// The bytes the workspace's allocations hold, counting capacities.
    pub(crate) fn bytes(&self) -> usize {
        capacity_bytes::<u32>(self.col_map.capacity())
            .saturating_add(capacity_bytes::<u64>(self.acc.capacity()))
            .saturating_add(capacity_bytes::<u32>(self.pivot_at.capacity()))
            .saturating_add(capacity_bytes::<u32>(self.cols_out.capacity()))
            .saturating_add(capacity_bytes::<u32>(self.vals_out.capacity()))
            .saturating_add(capacity_bytes::<PartialRow>(self.partials.capacity()))
            .saturating_add(
                self.partials
                    .iter()
                    .map(|row| row.cols.capacity() + row.vals.capacity())
                    .fold(0usize, usize::saturating_add)
                    .saturating_mul(size_of::<u32>()),
            )
    }
}

/// Consume the symbolic products and return their source rows for the trace.
pub(crate) fn build<L: Lanes, B: BasisCoeffs>(
    sym: Symbolic<'_, L>,
    basis: &B,
    batch: &mut Batch,
    ws: &mut Workspace,
    clock: &mut Deadline,
) -> Result<Vec<RawRow>, F4Error> {
    clock.check()?;
    batch.clear();
    batch.columns = sym.columns;
    batch.npiv = sym.npiv;
    batch.support = sym.row_monos;
    fill(&mut ws.col_map, sym.table.len(), NO_ROW)?;
    for (col, m) in batch.columns.iter().enumerate() {
        ws.col_map[m.index()] = col as u32;
    }
    for slot in &mut batch.support {
        clock.tick()?;
        *slot = ws.col_map[*slot as usize];
        debug_assert_ne!(*slot, NO_ROW, "each term has a column");
    }
    build_rows(&sym.rows, basis, batch, &ws.col_map, clock)?;
    batch.debug_check(sym.table);
    Ok(sym.rows)
}

fn build_rows<B: BasisCoeffs>(
    rows: &[RawRow],
    basis: &B,
    batch: &mut Batch,
    col_map: &[u32],
    clock: &mut Deadline,
) -> Result<(), F4Error> {
    let npiv = batch.npiv as usize;
    reserve(&mut batch.pivots, npiv)?;
    reserve(&mut batch.lower, rows.len() - npiv)?;
    let mut start = 0;
    for (r, raw) in rows.iter().enumerate() {
        clock.tick()?;
        let terms = basis.coeffs(raw.source).len();
        let lead = batch.support[start];
        debug_assert_eq!(lead, col_map[raw.lead.index()]);
        let row = RowRef {
            start,
            len: terms,
            coeffs: CoeffSrc::Basis(raw.source),
            lead,
            raw: r as u32,
        };
        if raw.pivot {
            batch.pivots.push(row);
        } else {
            batch.lower.push(row);
        }
        start += terms;
    }
    debug_assert_eq!(start, batch.support.len());
    debug_assert_eq!(batch.pivots.len(), npiv);
    batch.pivots.sort_unstable_by_key(|row| row.lead);
    Ok(())
}

pub(super) fn reserve_exact<T>(v: &mut Vec<T>, extra: usize) -> Result<(), F4Error> {
    v.try_reserve_exact(extra)
        .map_err(|_| F4Error::MemoryLimitExceeded)
}

pub(super) fn copy<T: Copy>(source: &[T], clock: &mut Deadline) -> Result<Vec<T>, F4Error> {
    let mut out = Vec::new();
    reserve_exact(&mut out, source.len())?;
    extend(&mut out, source, clock)?;
    Ok(out)
}

fn extend<T: Copy>(out: &mut Vec<T>, source: &[T], clock: &mut Deadline) -> Result<(), F4Error> {
    reserve(out, source.len())?;
    for chunk in source.chunks(1024) {
        clock.tick()?;
        out.extend_from_slice(chunk);
    }
    Ok(())
}

/// Replace `v` with `len` copies of `value`, keeping the allocation.
pub(super) fn fill(v: &mut Vec<u32>, len: usize, value: u32) -> Result<(), F4Error> {
    v.clear();
    reserve(v, len)?;
    v.resize(len, value);
    Ok(())
}

/// The bytes `capacity` elements of `T` hold.
fn capacity_bytes<T>(capacity: usize) -> usize {
    capacity.saturating_mul(size_of::<T>())
}

#[cfg(test)]
pub(super) mod fixture {
    //! Hand built batches, for the tests of this module and the kernel.

    use super::*;
    use crate::compute::f4::monomial::Lanes8;

    /// One row, by batch column, ascending. `cols[0]` is the lead.
    #[derive(Clone, Debug)]
    pub(crate) struct Row {
        pub(crate) cols: Vec<u32>,
        pub(crate) vals: Vec<u32>,
    }

    /// One matrix: the pivot columns, the reducer rows, and the rows to
    /// reduce.
    ///
    /// Batch column `c` holds `x^(ncols - 1 - c)`, so the columns descend
    /// and the last column is the constant monomial. Every row leads in a
    /// pivot column, which is what symbolic preprocessing produces.
    #[derive(Clone, Debug)]
    pub(crate) struct Case {
        pub(crate) p: u32,
        pub(crate) ncols: usize,
        pub(crate) pivot_cols: Vec<u32>,
        pub(crate) upper: Vec<Row>,
        pub(crate) lower: Vec<Row>,
    }

    /// The basis behind a case: one element per row, multiplier 1.
    pub(crate) struct Sources {
        coeffs: Vec<Vec<u32>>,
    }

    impl BasisCoeffs for Sources {
        fn coeffs(&self, source: u32) -> &[u32] {
            &self.coeffs[source as usize]
        }
    }

    /// A case, ready to build.
    pub(crate) struct Fixture {
        pub(super) sym_table: MonomialTable<Lanes8>,
        sources: Sources,
        rows: Vec<RawRow>,
        columns: Vec<MonomialId>,
        npiv: u32,
        row_monos: Vec<u32>,
    }

    impl Fixture {
        /// The symbolic output and the basis, borrowed together.
        pub(crate) fn split(&mut self) -> (Symbolic<'_, Lanes8>, &Sources) {
            let sym = Symbolic {
                table: &self.sym_table,
                rows: self.rows.clone(),
                columns: self.columns.clone(),
                npiv: self.npiv,
                row_monos: self.row_monos.clone(),
            };
            (sym, &self.sources)
        }
    }

    /// Turn a case into a fixture with columns in descending order.
    pub(crate) fn fixture(case: &Case) -> Fixture {
        let ncols = case.ncols;
        let mono = |c: u32| [(ncols - 1 - c as usize) as u32];
        let mut sym_table = MonomialTable::<Lanes8>::new(1);

        let columns: Vec<_> = (0..ncols as u32)
            .map(|c| sym_table.intern(&mono(c)).unwrap())
            .collect();
        let mut sources = Sources { coeffs: Vec::new() };
        let mut rows = Vec::new();
        let mut row_monos = Vec::new();
        for (r, row) in case.upper.iter().chain(&case.lower).enumerate() {
            rows.push(RawRow {
                source: r as u32,
                mult: MonomialId::ONE,
                lead: columns[row.cols[0] as usize],
                pivot: r < case.upper.len(),
            });
            row_monos.extend(row.cols.iter().map(|&c| columns[c as usize].index() as u32));
            sources.coeffs.push(row.vals.clone());
        }

        Fixture {
            sym_table,
            sources,
            rows,
            columns,
            npiv: case.pivot_cols.len() as u32,
            row_monos,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::fixture::{Case, Row, fixture};
    use super::*;

    const P: u32 = 101;

    /// A case whose rows are given by batch column.
    fn case(ncols: usize, pivot_cols: &[u32], upper: &[&[u32]], lower: &[&[u32]]) -> Case {
        let row = |cols: &&[u32], monic: bool| Row {
            cols: cols.to_vec(),
            vals: cols
                .iter()
                .enumerate()
                .map(|(k, &c)| if k == 0 && monic { 1 } else { 2 + c % 7 })
                .collect(),
        };
        Case {
            p: P,
            ncols,
            pivot_cols: pivot_cols.to_vec(),
            upper: upper.iter().map(|cols| row(cols, true)).collect(),
            lower: lower.iter().map(|cols| row(cols, false)).collect(),
        }
    }

    #[test]
    fn columns_descend_and_row_supports_ascend() {
        let case = case(5, &[0, 2], &[&[0, 1, 4], &[2, 3]], &[]);
        let mut fixture = fixture(&case);
        let (sym, sources) = fixture.split();
        let mut batch = Batch::default();
        let mut ws = Workspace::default();
        build(sym, sources, &mut batch, &mut ws, &mut Deadline::none()).unwrap();

        assert_eq!(batch.ncols(), 5);
        assert_eq!(batch.npiv(), 2);
        assert_eq!(batch.nfree(), 3);
        for pair in batch.columns().windows(2) {
            assert_eq!(
                fixture.sym_table.cmp(pair[0], pair[1]),
                core::cmp::Ordering::Greater
            );
        }
        assert_eq!(batch.row_columns(&batch.upper()[0]), [0, 1, 4]);
        assert_eq!(batch.row_columns(&batch.upper()[1]), [2, 3]);
        assert!(batch.lower().is_empty());
    }

    #[test]
    fn the_reducer_row_of_a_column_is_the_one_symbolic_named() {
        // Three rows lead in column 1. Symbolic preprocessing names the
        // first as the reducer row, and the other two are rows to reduce.
        let case = case(4, &[1], &[&[1, 2]], &[&[1, 3], &[1, 2, 3]]);
        let mut fixture = fixture(&case);
        let (sym, sources) = fixture.split();
        let mut batch = Batch::default();
        let mut ws = Workspace::default();
        build(sym, sources, &mut batch, &mut ws, &mut Deadline::none()).unwrap();

        assert_eq!(batch.npiv(), 1);
        assert_eq!(batch.upper()[0].coeffs(), CoeffSrc::Basis(0));
        assert_eq!(batch.upper()[0].raw(), 0);
        assert_eq!(batch.lower().len(), 2);
        assert_eq!(batch.lower()[0].coeffs(), CoeffSrc::Basis(1));
        assert_eq!(batch.lower()[1].coeffs(), CoeffSrc::Basis(2));
    }

    #[test]
    fn repeating_a_build_keeps_the_same_capacity() {
        let case = case(6, &[0, 1], &[&[0, 2, 5], &[1, 3, 4]], &[]);
        let mut fixture = fixture(&case);
        let mut batch = Batch::default();
        let mut ws = Workspace::default();
        {
            let (sym, sources) = fixture.split();
            build(sym, sources, &mut batch, &mut ws, &mut Deadline::none()).unwrap();
        }
        let support = batch.support.capacity();
        let bytes = batch.bytes();
        assert!(support >= 6 && bytes > 0);

        let (sym, sources) = fixture.split();
        build(sym, sources, &mut batch, &mut ws, &mut Deadline::none()).unwrap();
        assert_eq!(batch.support.capacity(), support);
        assert_eq!(batch.bytes(), bytes);
        assert_eq!(batch.support.len(), 6);
        assert!(ws.bytes() > 0);
    }

    #[test]
    #[cfg(debug_assertions)]
    #[should_panic(expected = "a row's columns must ascend strictly")]
    fn a_row_that_does_not_descend_is_caught() {
        let mut case = case(3, &[2], &[&[2, 0]], &[]);
        // Undo the ascending order the case builder keeps.
        case.upper[0].cols = vec![2, 0];
        let mut fixture = fixture(&case);
        let (sym, sources) = fixture.split();
        build(
            sym,
            sources,
            &mut Batch::default(),
            &mut Workspace::default(),
            &mut Deadline::none(),
        )
        .unwrap();
    }

    #[test]
    #[cfg(debug_assertions)]
    #[should_panic(expected = "two reducer rows share a pivot column")]
    fn two_reducer_rows_in_one_column_are_caught() {
        let case = case(4, &[0, 1], &[&[0, 2], &[1, 3]], &[]);
        let mut fixture = fixture(&case);
        let (sym, sources) = fixture.split();
        let mut batch = Batch::default();
        build(
            sym,
            sources,
            &mut batch,
            &mut Workspace::default(),
            &mut Deadline::none(),
        )
        .unwrap();
        batch.pivots[1].lead = batch.pivots[0].lead;
        batch.debug_check(&fixture.sym_table);
    }

    #[test]
    #[cfg(debug_assertions)]
    #[should_panic(expected = "a reducer row must be monic")]
    fn a_reducer_row_that_is_not_monic_is_caught() {
        let mut case = case(3, &[0], &[&[0, 1]], &[]);
        case.upper[0].vals[0] = 2;
        let mut fixture = fixture(&case);
        let (sym, sources) = fixture.split();
        let mut batch = Batch::default();
        build(
            sym,
            sources,
            &mut batch,
            &mut Workspace::default(),
            &mut Deadline::none(),
        )
        .unwrap();
        batch.debug_check_coeffs(sources);
    }
}
