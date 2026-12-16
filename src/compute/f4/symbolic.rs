//! Symbolic preprocessing for one F4 batch (design section 3.5).
//!
//! Preprocessing turns the selected pairs into the rows and the columns of
//! one matrix. A row is a basis element and a multiplier, never a copy of
//! the element's coefficients: multiplying by a monomial permutes the
//! support and leaves the coefficients alone (design section 3.6).
//!
//! Every monomial here lives in the batch-local table, which the caller
//! clears once the batch's new basis elements are converted.

use super::basis::Basis;
use super::monomial::{Lanes, MonomialId, MonomialTable, intern_from};
use super::pairs::Pair;
use super::{Deadline, F4Error, reserve};

/// One row of the batch, as a basis element and a multiplier.
///
/// The row holds the terms `mult * t` for every term `t` of basis element
/// `source`. The multiplier lives in the batch-local table of
/// [`Symbolic`]. The source's monomials live in the basis table, so the
/// column of a term comes from
/// [`MonomialTable::mul_external`](super::monomial::MonomialTable::mul_external).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct RawRow {
    /// The basis element the row multiplies.
    pub(crate) source: u32,
    /// The multiplier, in the batch-local table.
    pub(crate) mult: MonomialId,
    /// The leading monomial of this multiple in the batch table.
    pub(crate) lead: MonomialId,
    /// The first row with this lead reduces the other rows with the same lead.
    pub(crate) pivot: bool,
}

/// All products in a closed batch, with columns in descending grevlex order.
pub(crate) struct Symbolic<'t, L: Lanes> {
    pub(crate) table: &'t MonomialTable<L>,
    pub(crate) rows: Vec<RawRow>,
    pub(crate) columns: Vec<MonomialId>,
    pub(crate) npiv: u32,
    /// Monomial indices in row order, then source term order. The matrix
    /// builder rewrites this arena in place with the final column indices.
    pub(crate) row_monos: Vec<u32>,
}

/// Build the rows and the columns of one batch (design section 3.5).
///
/// `selected` is one batch of pairs, and `table` is the batch-local table,
/// which must be empty. Every row is a live or retired basis element and a
/// multiplier. Every column monomial that a live basis element's lead
/// divides gets a reducer row, so the pivot block of the result is a
/// complete reducer set for the batch.
pub(crate) fn preprocess<'t, L: Lanes>(
    selected: &[Pair],
    basis: &Basis<L>,
    table: &'t mut MonomialTable<L>,
    clock: &mut Deadline,
) -> Result<Symbolic<'t, L>, F4Error> {
    debug_assert!(!selected.is_empty(), "a batch holds at least one pair");
    debug_assert_eq!(table.len(), 1, "the batch table starts empty");

    let mut walk = Walk::default();
    // PairSet sorts the degree class. A batch retry keeps a prefix.
    add_pair_rows(selected, basis, table, clock, &mut walk)?;
    walk.close(table, basis, clock)?;
    Ok(walk.finish(table))
}

fn add_pair_rows<L: Lanes>(
    pairs: &[Pair],
    basis: &Basis<L>,
    table: &mut MonomialTable<L>,
    clock: &mut Deadline,
    walk: &mut Walk,
) -> Result<(), F4Error> {
    let mut sources: Vec<u32> = Vec::new();
    let mut group = PairGroup {
        basis,
        table,
        walk,
        sources: &mut sources,
    };
    let mut start = 0;
    while start < pairs.len() {
        clock.tick()?;
        let lcm = pairs[start].lcm;
        let end = pair_group_end(pairs, start, lcm);
        add_pair_group(&pairs[start..end], lcm, &mut group)?;
        start = end;
    }
    Ok(())
}

fn pair_group_end(pairs: &[Pair], start: usize, lcm: MonomialId) -> usize {
    let mut end = start;
    while end < pairs.len() && pairs[end].lcm == lcm {
        end += 1;
    }
    end
}

struct PairGroup<'a, L: Lanes> {
    basis: &'a Basis<L>,
    table: &'a mut MonomialTable<L>,
    walk: &'a mut Walk,
    sources: &'a mut Vec<u32>,
}

fn add_pair_group<L: Lanes>(
    pairs: &[Pair],
    lcm: MonomialId,
    group: &mut PairGroup<'_, L>,
) -> Result<(), F4Error> {
    pair_sources(pairs, group.sources)?;
    let column = intern_from(group.table, group.basis.table(), lcm)?;
    // The first endpoint in basis order supplies the pivot.
    for &source in group.sources.iter() {
        let mult = group
            .table
            .quotient_external(column, group.basis.table(), group.basis.lead(source))?
            .expect("the lead of an endpoint divides the pair's lcm");
        group.walk.push_row(source, mult, column)?;
    }
    Ok(())
}

fn pair_sources(pairs: &[Pair], sources: &mut Vec<u32>) -> Result<(), F4Error> {
    sources.clear();
    for pair in pairs {
        reserve(sources, 2)?;
        sources.push(pair.i);
        sources.push(pair.j);
    }
    sources.sort_unstable();
    sources.dedup();
    Ok(())
}

/// Build the rows and the columns of the final interreduction.
///
/// Every live basis element becomes one row with multiplier 1, so the
/// element is the reducer row of its own leading column. Symbolic closure
/// then adds one row per reducer multiple, exactly as it does for a pair
/// batch. The caller passes the result to [`super::matrix::build`] and
/// then to [`super::kernel::interreduce`] (design section 3.8).
pub(crate) fn preprocess_basis<'t, L: Lanes>(
    basis: &Basis<L>,
    table: &'t mut MonomialTable<L>,
    clock: &mut Deadline,
) -> Result<Symbolic<'t, L>, F4Error> {
    debug_assert!(!basis.live().is_empty(), "interreduction needs an element");
    debug_assert_eq!(table.len(), 1, "the batch table starts empty");

    let mut walk = Walk::default();
    for &element in basis.live() {
        let column = intern_from(table, basis.table(), basis.lead(element))?;
        debug_assert!(!walk.known(column), "a live lead appears once");
        walk.push_row(element, MonomialId::ONE, column)?;
    }
    walk.close(table, basis, clock)?;
    Ok(walk.finish(table))
}

// RowRef reserves u32::MAX for an installed row. A column can have
// several rows even when the monomial table still has free entries.
fn row_index(index: usize) -> Result<u32, F4Error> {
    if index >= u32::MAX as usize {
        return Err(F4Error::IndexLimit);
    }
    Ok(index as u32)
}

/// The state of one symbolic preprocessing run.
#[derive(Default)]
struct Walk {
    rows: Vec<RawRow>,
    /// The products of every row, one segment per row, in row order.
    row_monos: Vec<u32>,
    known: Vec<bool>,
    columns: Vec<MonomialId>,
    stack: Vec<MonomialId>,
}

impl Walk {
    fn known(&self, m: MonomialId) -> bool {
        self.known.get(m.index()).copied().unwrap_or(false)
    }

    fn add_column(&mut self, m: MonomialId) -> Result<(), F4Error> {
        debug_assert!(!self.known(m));
        if self.known.len() <= m.index() {
            let extra = m.index() + 1 - self.known.len();
            reserve(&mut self.known, extra)?;
            self.known.resize(m.index() + 1, false);
        }
        self.known[m.index()] = true;
        reserve(&mut self.columns, 1)?;
        self.columns.push(m);
        Ok(())
    }

    fn push_row(
        &mut self,
        source: u32,
        mult: MonomialId,
        lead: MonomialId,
    ) -> Result<u32, F4Error> {
        let index = row_index(self.rows.len())?;
        let pivot = !self.known(lead);
        if pivot {
            self.add_column(lead)?;
        }
        reserve(&mut self.rows, 1)?;
        self.rows.push(RawRow {
            source,
            mult,
            lead,
            pivot,
        });
        Ok(index)
    }

    /// Close the row set under reduction (design section 3.5, steps 3 to
    /// 5).
    ///
    /// Each row contributes its tail to the stack. A new monomial with a
    /// live divisor adds a reducer row. The other new columns are free.
    fn close<L: Lanes>(
        &mut self,
        table: &mut MonomialTable<L>,
        basis: &Basis<L>,
        clock: &mut Deadline,
    ) -> Result<(), F4Error> {
        self.seed_stack(table, basis, clock)?;

        while let Some(m) = self.stack.pop() {
            clock.tick()?;
            self.classify(table, basis, m, clock)?;
        }
        Ok(())
    }

    fn seed_stack<L: Lanes>(
        &mut self,
        table: &mut MonomialTable<L>,
        basis: &Basis<L>,
        clock: &mut Deadline,
    ) -> Result<(), F4Error> {
        for index in 0..self.rows.len() {
            clock.tick()?;
            self.push_monomials(table, basis, index, clock)?;
        }
        Ok(())
    }

    fn classify<L: Lanes>(
        &mut self,
        table: &mut MonomialTable<L>,
        basis: &Basis<L>,
        mono: MonomialId,
        clock: &mut Deadline,
    ) -> Result<(), F4Error> {
        if self.known(mono) {
            return Ok(());
        }
        let Some(divisor) = basis.find_divisor(table, mono, clock)? else {
            return self.add_column(mono);
        };
        let row = self.push_row(divisor.basis, divisor.mult, mono)?;
        self.push_monomials(table, basis, row as usize, clock)
    }

    /// The lead is already a pivot. Only the tail can add columns.
    fn push_monomials<L: Lanes>(
        &mut self,
        table: &mut MonomialTable<L>,
        basis: &Basis<L>,
        index: usize,
        clock: &mut Deadline,
    ) -> Result<(), F4Error> {
        let row = self.rows[index];
        let poly = basis.poly(row.source);
        reserve(&mut self.stack, poly.len())?;
        reserve(&mut self.row_monos, poly.len())?;
        self.row_monos.push(row.lead.index() as u32);
        for &mono in &poly.monos[1..] {
            clock.tick()?;
            let product = table.mul_external(row.mult, basis.table(), mono)?;
            self.row_monos.push(product.index() as u32);
            if !self.known(product) {
                self.stack.push(product);
            }
        }
        Ok(())
    }

    fn finish<L: Lanes>(mut self, table: &MonomialTable<L>) -> Symbolic<'_, L> {
        self.columns.sort_unstable_by(|a, b| table.cmp(*b, *a));
        Symbolic {
            table,
            npiv: self.rows.iter().filter(|row| row.pivot).count() as u32,
            rows: self.rows,
            columns: self.columns,
            row_monos: self.row_monos,
        }
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn raw_row_indices_exclude_the_sentinel() {
        let last = u32::MAX - 1;
        assert_eq!(super::row_index(last as usize), Ok(last));
        assert_eq!(
            super::row_index(u32::MAX as usize),
            Err(super::F4Error::IndexLimit)
        );
    }

    use super::*;
    use crate::compute::f4::basis::BasisPoly;
    use crate::compute::f4::monomial::Lanes8;
    use crate::compute::f4::pairs::PairSet;

    /// A seeded basis and the tables one batch needs.
    struct Fixture {
        basis: Basis<Lanes8>,
        pairs: PairSet,
        batch: MonomialTable<Lanes8>,
    }

    /// Build a basis from monic polynomials, each a list of exponent
    /// vectors in descending order.
    fn build(nvars: usize, polys: &[&[&[u32]]]) -> Fixture {
        let mut table = MonomialTable::<Lanes8>::new(nvars);
        let interned: Vec<Vec<MonomialId>> = polys
            .iter()
            .map(|poly| poly.iter().map(|e| table.intern(e).unwrap()).collect())
            .collect();
        let mut basis = Basis::new(table);
        let mut pairs = PairSet::new();
        let mut ws = MonomialTable::new(nvars);
        for monos in interned {
            let coeffs = vec![1; monos.len()];
            basis
                .insert(
                    BasisPoly { monos, coeffs },
                    &mut pairs,
                    &mut ws,
                    &mut Deadline::none(),
                )
                .unwrap();
        }
        Fixture {
            basis,
            pairs,
            batch: MonomialTable::new(nvars),
        }
    }

    impl Fixture {
        /// Preprocess the lowest degree class.
        fn preprocess(&mut self) -> Symbolic<'_, Lanes8> {
            let batch = self
                .pairs
                .take_lowest_degree(self.basis.table())
                .expect("the basis has a pair");
            preprocess(&batch, &self.basis, &mut self.batch, &mut Deadline::none()).unwrap()
        }
    }

    fn exps<L: Lanes>(table: &MonomialTable<L>, id: MonomialId) -> Vec<u32> {
        let mut out = Vec::new();
        table.unpack(id, &mut out);
        out
    }

    fn columns<L: Lanes>(symbolic: &Symbolic<'_, L>) -> Vec<Vec<u32>> {
        symbolic
            .columns
            .iter()
            .map(|&m| exps(symbolic.table, m))
            .collect()
    }

    fn pivots<L: Lanes>(symbolic: &Symbolic<'_, L>) -> Vec<u32> {
        let mut rows: Vec<_> = (0..symbolic.rows.len() as u32)
            .filter(|&i| symbolic.rows[i as usize].pivot)
            .collect();
        rows.sort_unstable_by(|&a, &b| {
            symbolic.table.cmp(
                symbolic.rows[b as usize].lead,
                symbolic.rows[a as usize].lead,
            )
        });
        rows
    }

    fn check<L: Lanes>(symbolic: &Symbolic<'_, L>) {
        for window in symbolic.columns.windows(2) {
            assert_eq!(
                symbolic.table.cmp(window[0], window[1]),
                std::cmp::Ordering::Greater
            );
        }
        let mut seen = vec![false; symbolic.table.len()];
        for row in &symbolic.rows {
            assert!(symbolic.columns.contains(&row.lead));
            assert_eq!(row.pivot, !seen[row.lead.index()]);
            seen[row.lead.index()] = true;
        }
        assert_eq!(pivots(symbolic).len(), symbolic.npiv as usize);
        let mut in_arena = vec![false; symbolic.table.len()];
        for &id in &symbolic.row_monos {
            in_arena[id as usize] = true;
        }
        assert_eq!(
            in_arena.iter().filter(|&&b| b).count(),
            symbolic.columns.len()
        );
        assert!(symbolic.columns.iter().all(|m| in_arena[m.index()]));
    }

    #[test]
    fn one_pair_gives_two_rows_and_one_pivot_column() {
        // f = x^2 + y and g = x*y + 1. The pair has lcm x^2*y, so the rows
        // are y*f and x*g, and neither tail monomial has a reducer.
        let mut fixture = build(2, &[&[&[2, 0], &[0, 1]], &[&[1, 1], &[0, 0]]]);
        let symbolic = fixture.preprocess();
        check(&symbolic);

        assert_eq!(symbolic.rows.len(), 2);
        assert_eq!(symbolic.npiv, 1);
        assert_eq!(
            columns(&symbolic),
            vec![vec![2, 1], vec![0, 2], vec![1, 0]],
            "x^2*y, then y^2 and x"
        );
        assert_eq!(symbolic.rows[0].source, 0);
        assert_eq!(exps(symbolic.table, symbolic.rows[0].mult), vec![0, 1]);
        assert_eq!(symbolic.rows[1].source, 1);
        assert_eq!(exps(symbolic.table, symbolic.rows[1].mult), vec![1, 0]);
        assert_eq!(pivots(&symbolic), vec![0], "the smallest source");
    }

    #[test]
    fn a_tail_monomial_with_a_divisor_gets_a_reducer_row() {
        // f = x^2*y + x*y^2 and g = x*y^2 + 1. The pair has lcm x^2*y^2,
        // so the rows are y*f and x*g. The tail monomial x*y^3 of y*f is a
        // multiple of lm(g), which gives it the reducer row y*g.
        let mut fixture = build(2, &[&[&[2, 1], &[1, 2]], &[&[1, 2], &[0, 0]]]);
        let symbolic = fixture.preprocess();
        check(&symbolic);

        assert_eq!(symbolic.npiv, 2);
        assert_eq!(symbolic.rows.len(), 3);
        assert_eq!(symbolic.columns.len() as u32 - symbolic.npiv, 2);
        assert_eq!(symbolic.rows[2].source, 1);
        assert_eq!(exps(symbolic.table, symbolic.rows[2].mult), vec![0, 1]);
        assert_eq!(pivots(&symbolic)[1], 2);
    }

    #[test]
    fn two_sources_with_one_leading_monomial_both_emit_a_row() {
        // Inserting x*y + y retires it under x*y + x, and the pair of the
        // two equal leads stays in the queue. Deduplication is on the
        // source index, so both rows appear with the same multiplier.
        let mut fixture = build(2, &[&[&[1, 1], &[1, 0]], &[&[1, 1], &[0, 1]]]);
        let symbolic = fixture.preprocess();
        check(&symbolic);

        assert_eq!(symbolic.rows.len(), 2);
        assert_eq!(symbolic.npiv, 1);
        assert_eq!(symbolic.rows[0].source, 0);
        assert_eq!(symbolic.rows[1].source, 1);
        assert_eq!(symbolic.rows[0].mult, MonomialId::ONE);
        assert_eq!(symbolic.rows[1].mult, MonomialId::ONE);
    }

    #[test]
    fn two_runs_give_the_same_rows_and_columns() {
        let system: &[&[&[u32]]] = &[
            &[&[2, 0, 0], &[0, 1, 0]],
            &[&[1, 1, 0], &[0, 0, 1]],
            &[&[0, 2, 0], &[1, 0, 0]],
        ];
        let mut first = build(3, system);
        let mut second = build(3, system);
        let one = first.preprocess();
        let two = second.preprocess();

        assert_eq!(columns(&one), columns(&two));
        assert_eq!(one.npiv, two.npiv);
        assert_eq!(pivots(&one), pivots(&two));
        let rows_of = |symbolic: &Symbolic<'_, Lanes8>| -> Vec<(u32, Vec<u32>, Vec<u32>)> {
            symbolic
                .rows
                .iter()
                .map(|row| {
                    (
                        row.source,
                        exps(symbolic.table, row.mult),
                        exps(symbolic.table, row.lead),
                    )
                })
                .collect()
        };
        assert_eq!(rows_of(&one), rows_of(&two));
    }

    #[test]
    fn the_first_source_wins_even_if_the_second_is_shorter() {
        let mut fixture = build(2, &[&[&[1, 1], &[1, 0], &[0, 0]], &[&[1, 1], &[0, 1]]]);
        let symbolic = fixture.preprocess();
        check(&symbolic);
        assert_eq!(pivots(&symbolic), vec![0]);
        assert_eq!(symbolic.rows[0].source, 0);
    }
}
