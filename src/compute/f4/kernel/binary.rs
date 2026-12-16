//! Packed elimination over F₂, after symbolic preprocessing.

use super::{
    Batch, Deadline, F4Error, NO_ROW, PartialRow, Reduction, RowRef, Scratch, WALK_STRIDE,
    Workspace, reserve, scratch, tail,
};
use crate::compute::f4::monomial::MonomialId;

// Over F₂ every stored coefficient is one. Bit i holds the entry
// of row i, so one XOR adds a pivot to every row with a set lead.
pub(super) fn project(
    batch: &Batch,
    rows: &[RowRef],
    pivot_at: &[u32],
    acc: &mut [u64],
    outputs: &mut [PartialRow],
    clock: &mut Deadline,
) -> Result<(), F4Error> {
    let first = scatter(batch, rows, acc, outputs, clock)?;
    for (col, &pivot) in pivot_at.iter().enumerate().skip(first) {
        if col.is_multiple_of(WALK_STRIDE) {
            clock.check()?;
        }
        let mut bits = std::mem::take(&mut acc[col]);
        if bits == 0 {
            continue;
        }
        if pivot != NO_ROW {
            for &j in tail(batch.row_columns(&batch.pivot(pivot))) {
                acc[j as usize] ^= bits;
            }
            continue;
        }
        while bits != 0 {
            let row = &mut outputs[bits.trailing_zeros() as usize];
            row.push(col as u32, 1)?;
            bits &= bits - 1;
        }
    }
    Ok(())
}

fn scatter(
    batch: &Batch,
    rows: &[RowRef],
    acc: &mut [u64],
    outputs: &mut [PartialRow],
    clock: &mut Deadline,
) -> Result<usize, F4Error> {
    let mut first = acc.len();
    for (i, (row, output)) in rows.iter().zip(outputs).enumerate() {
        clock.tick()?;
        output.cols.clear();
        output.vals.clear();
        first = first.min(row.lead() as usize);
        for &col in batch.row_columns(row) {
            acc[col as usize] |= 1 << i;
        }
    }
    Ok(first)
}

const BITS: usize = u64::BITS as usize;

// Keep sparse elimination when the packed payload would exceed the partials.
pub(super) fn try_reduce(
    batch: &mut Batch,
    ws: &mut Workspace,
    limit: Option<usize>,
    clock: &mut Deadline,
) -> Result<Option<Reduction>, F4Error> {
    let rows = &ws.partials[..batch.lower().len()];
    let width = batch.ncols().div_ceil(BITS);
    let rank = rows.len().min(batch.nfree() as usize);
    if width.saturating_mul(rank) > rows.iter().map(|row| row.cols.len()).sum::<usize>() {
        return Ok(None);
    }
    let words = width.max(4).saturating_mul(size_of::<u64>());
    let extra = rank
        .max(4)
        .saturating_mul(words.saturating_add(size_of::<Pivot>()))
        .saturating_add(words);
    if limit.is_some_and(|n| ws.bytes().saturating_add(extra) > n) {
        return Ok(None);
    }
    let before = batch.bytes();
    let (mut sc, rows) = scratch(ws, batch.ncols());
    let out = reduce(batch, &rows[..batch.lower().len()], rank, &mut sc, clock)?;
    // During installation the batch grows while packed rows are still live.
    super::super::check_memory(limit, || {
        ws.bytes()
            .saturating_add(extra)
            .saturating_add(batch.bytes().saturating_sub(before))
    })?;
    Ok(Some(out))
}

struct Pivot {
    lead: usize,
    words: Vec<u64>,
}

impl Pivot {
    fn cancel(&self, row: &mut [u64]) {
        let start = self.lead / BITS;
        if row[start] & (1 << (self.lead % BITS)) != 0 {
            for (a, b) in row[start..].iter_mut().zip(&self.words[start..]) {
                *a ^= b;
            }
        }
    }

    fn install(
        &self,
        batch: &mut Batch,
        sc: &mut Scratch<'_>,
        clock: &mut Deadline,
    ) -> Result<(), F4Error> {
        sc.cols.clear();
        for (i, &word) in self.words.iter().enumerate() {
            if i.is_multiple_of(WALK_STRIDE) {
                clock.check()?;
            }
            let mut bits = word;
            reserve(sc.cols, bits.count_ones() as usize)?;
            while bits != 0 {
                sc.cols
                    .push((BITS * i + bits.trailing_zeros() as usize) as u32);
                bits &= bits - 1;
            }
        }
        sc.vals.clear();
        reserve(sc.vals, sc.cols.len())?;
        sc.vals.resize(sc.cols.len(), 1);
        let row = batch.push_owned(sc.cols, sc.vals, NO_ROW)?;
        batch.push_pivot(row)?;
        Ok(())
    }
}

// Each new row has zero in every earlier pivot column. Applying pivots in
// insertion order therefore cancels each pivot column once. The reverse
// pass removes the later pivot columns from earlier rows.
fn reduce(
    batch: &mut Batch,
    rows: &[PartialRow],
    rank: usize,
    sc: &mut Scratch<'_>,
    clock: &mut Deadline,
) -> Result<Reduction, F4Error> {
    let mut out = Reduction::default();
    let mut pivots = Vec::<Pivot>::new();
    reserve(&mut pivots, rank)?;
    let width = batch.ncols().div_ceil(BITS);
    let mut words = Vec::new();
    for row in rows {
        clock.tick()?;
        words.clear();
        reserve(&mut words, width)?;
        words.resize(width, 0u64);
        for &col in &row.cols {
            words[col as usize / BITS] |= 1 << (col as usize % BITS);
        }
        cancel(&pivots, &mut words, clock)?;
        let Some(i) = words.iter().position(|&w| w != 0) else {
            out.zero_rows += 1;
            continue;
        };
        let lead = i * BITS + words[i].trailing_zeros() as usize;
        pivots.push(Pivot {
            lead,
            words: std::mem::take(&mut words),
        });
        out.new_pivots += 1;
        if batch.column(lead as u32) == MonomialId::ONE {
            out.unit = true;
            break;
        }
    }
    finish(batch, pivots, out.unit, sc, clock)?;
    Ok(out)
}

fn finish(
    batch: &mut Batch,
    mut pivots: Vec<Pivot>,
    unit: bool,
    sc: &mut Scratch<'_>,
    clock: &mut Deadline,
) -> Result<(), F4Error> {
    if !unit {
        for index in (0..pivots.len()).rev() {
            let (prefix, later) = pivots.split_at_mut(index + 1);
            cancel(later, &mut prefix[index].words, clock)?;
        }
    }
    pivots.sort_unstable_by_key(|p| p.lead);
    for pivot in pivots {
        pivot.install(batch, sc, clock)?;
    }
    clock.check()
}

fn cancel(pivots: &[Pivot], row: &mut [u64], clock: &mut Deadline) -> Result<(), F4Error> {
    for chunk in pivots.chunks(WALK_STRIDE) {
        clock.check()?;
        for pivot in chunk {
            pivot.cancel(row);
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::super::prepare;
    use super::*;
    use crate::compute::ComputeLimits;
    use crate::compute::f4::matrix::build;
    use crate::compute::f4::matrix::fixture::{Case, Row, Sources, fixture};
    use std::time::Instant;

    #[test]
    fn the_packed_budget_counts_the_installed_rows() {
        let word = BITS as u32;
        let end = 2 * word - 1;
        let row = |cols: Vec<u32>| Row {
            vals: vec![1; cols.len()],
            cols,
        };
        let case = Case {
            p: 2,
            ncols: end as usize + 1,
            pivot_cols: vec![0],
            upper: vec![row(vec![0])],
            lower: vec![
                row((0..end).collect()),
                row(std::iter::once(0).chain(word..end).collect()),
                row((0..word).collect()),
            ],
        };
        let mut held = fixture(&case);
        let mut setup = |batch: &mut Batch, ws: &mut Workspace| {
            let (sym, sources) = held.split();
            let clock = &mut Deadline::none();
            build(sym, sources, batch, ws, clock).unwrap();
            prepare(batch, ws, case.ncols).unwrap();
            ws.partials
                .resize_with(case.lower.len(), PartialRow::default);
            let mut acc = vec![0; case.ncols];
            project(
                batch,
                batch.lower(),
                &ws.pivot_at[..case.ncols],
                &mut acc,
                &mut ws.partials,
                clock,
            )
            .unwrap();
            ws.cols_out.reserve(case.ncols);
            ws.vals_out.reserve(case.ncols);
        };
        let mut batch = Batch::default();
        let mut ws = Workspace::default();
        setup(&mut batch, &mut ws);
        let retained = ws.bytes();
        let before = batch.bytes();
        let clock = &mut Deadline::none();

        assert_eq!(
            try_reduce(&mut batch, &mut ws, Some(retained), clock),
            Ok(None)
        );
        assert!(batch.new_pivots().is_empty());
        assert_eq!(batch.bytes(), before);
        assert_eq!(ws.bytes(), retained);

        // This room holds the packed words and pivot metadata. The decoding
        // scratch already has room, so only the installed rows can exhaust it.
        let packed_room = size_of::<[u64; BITS]>();
        assert_eq!(
            try_reduce(&mut batch, &mut ws, Some(retained + packed_room), clock),
            Err(F4Error::MemoryLimitExceeded)
        );
        assert_eq!(ws.bytes(), retained);

        batch.clear();
        batch.shrink();
        ws.shrink();
        setup(&mut batch, &mut ws);
        let ample = 1 << 20;
        let out = try_reduce(&mut batch, &mut ws, Some(ample), clock).unwrap();
        assert_eq!(
            out,
            Some(Reduction {
                new_pivots: 2,
                zero_rows: 1,
                unit: false,
            })
        );
        assert!(batch.bytes() - before > packed_room);
        let (_, sources) = held.split();
        check_pivots(&batch, sources);
    }

    fn check_pivots(batch: &Batch, sources: &Sources) {
        let word = BITS as u32;
        let end = 2 * word - 1;
        let expected: [Vec<u32>; 2] = [(1..word).collect(), (word..end).collect()];
        assert_eq!(batch.new_pivots().len(), expected.len());
        for (pivot, cols) in batch.new_pivots().iter().zip(&expected) {
            assert_eq!(batch.row_columns(pivot), cols.as_slice());
            assert!(batch.row_coeffs(pivot, sources).iter().all(|&val| val == 1));
        }
    }

    #[test]
    fn a_passed_deadline_stops_before_a_packed_xor() {
        let pivots = [Pivot {
            lead: BITS + 1,
            words: vec![0, 6],
        }];
        let mut words = [5, 3];
        let mut clock = Deadline::of(&ComputeLimits {
            deadline: Some(Instant::now()),
            ..ComputeLimits::default()
        });
        assert_eq!(
            cancel(&pivots, &mut words, &mut clock),
            Err(F4Error::Timeout)
        );
        assert_eq!(words, [5, 3]);

        cancel(&pivots, &mut words, &mut Deadline::none()).unwrap();
        assert_eq!(words, [5, 5]);
    }
}
