//! Critical pairs and the Gebauer-Moller update (design section 3.4).
//!
//! [`PairSet`] holds every queued pair in one flat vector.
//! [`PairSet::update`] runs when a basis element arrives, and
//! [`PairSet::take_lowest_degree`] hands the run loop one batch.
//!
//! This module names basis elements by index and reads their leading
//! monomials from a slice, so it does not depend on the basis
//! representation.

use std::num::NonZeroU32;

use super::monomial::{Lanes, MonomialId, MonomialTable, intern_from, lcm_into};
use super::{Deadline, F4Error};

/// One critical pair.
///
/// `lcm` is `lcm(lm_i, lm_j)` in the basis table, and `deg` is its total
/// degree. Indices are ordered `i < j`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Pair {
    /// The lcm of the two leading monomials, in the basis table.
    pub(crate) lcm: MonomialId,
    /// The total degree of `lcm`.
    pub(crate) deg: u32,
    /// The smaller basis index.
    pub(crate) i: u32,
    /// The larger basis index.
    pub(crate) j: u32,
}

/// How many pairs each step of the update made or dropped.
///
/// `generated` counts every candidate the update forms, one per live
/// element. The four discard counters count candidates the product
/// criterion, criterion M, and criterion F drop, and queued pairs
/// criterion B deletes. So the number of pairs the update queues is
/// `generated - product - criterion_m - criterion_f`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct PairCounters {
    /// Candidate pairs formed.
    pub(crate) generated: u64,
    /// Candidates dropped because the two leading monomials are coprime.
    pub(crate) product: u64,
    /// Queued pairs deleted by criterion B.
    pub(crate) criterion_b: u64,
    /// Candidates dropped by criterion M.
    pub(crate) criterion_m: u64,
    /// Candidates dropped by criterion F.
    pub(crate) criterion_f: u64,
}

/// One candidate pair `(i, t)` of one update.
#[derive(Clone, Copy, Debug)]
struct Candidate {
    /// `lcm(lm_i, lm_t)`, in the update workspace table.
    lcm: MonomialId,
    /// The other basis index.
    i: u32,
    /// The total degree of `lcm`.
    deg: u32,
}

/// The queued critical pairs of one run.
pub(crate) struct PairSet {
    pairs: Vec<Pair>,
    /// Upper bound on queued lcm degrees. Deletions and retries can
    /// leave it high. A retry only restores previously queued pairs.
    max_degree: u32,
    counters: PairCounters,
    candidates: Vec<Candidate>,
    /// The degree plus one of each candidate's lcm, including coprime candidates.
    candidate_degrees: Vec<Option<NonZeroU32>>,
}

impl Default for PairSet {
    fn default() -> Self {
        Self::new()
    }
}

impl PairSet {
    /// An empty pair set.
    pub(crate) fn new() -> Self {
        PairSet {
            pairs: Vec::new(),
            max_degree: 0,
            counters: PairCounters::default(),
            candidates: Vec::new(),
            candidate_degrees: Vec::new(),
        }
    }

    /// The number of queued pairs.
    #[cfg(test)]
    pub(crate) fn len(&self) -> usize {
        self.pairs.len()
    }

    /// Report whether the queue is empty.
    #[cfg(test)]
    pub(crate) fn is_empty(&self) -> bool {
        self.pairs.is_empty()
    }

    /// The queued pairs, in queue order.
    #[cfg(test)]
    pub(crate) fn pairs(&self) -> &[Pair] {
        &self.pairs
    }

    /// The counters of every update so far.
    pub(crate) fn counters(&self) -> PairCounters {
        self.counters
    }

    /// Drop every queued pair, keeping the counters.
    ///
    /// The run loop calls this when a basis element is a nonzero constant,
    /// because the basis is then the unit ideal and no pair is left to
    /// process.
    pub(crate) fn clear(&mut self) {
        self.pairs.clear();
    }

    /// Put a batch's deferred pairs back in the queue.
    ///
    /// The run loop calls this when the projected batch passes the memory
    /// budget and it retries with half the pairs (design section 3.9). The
    /// returned pairs keep their lcm ids, which belong to the basis table
    /// and stay valid.
    pub(crate) fn requeue(&mut self, deferred: Vec<Pair>) -> Result<(), F4Error> {
        self.pairs
            .try_reserve(deferred.len())
            .map_err(|_| F4Error::MemoryLimitExceeded)?;
        self.pairs.extend(deferred);
        Ok(())
    }

    /// The bytes the pair set holds, counting capacities.
    pub(crate) fn memory_bytes(&self) -> usize {
        self.pairs
            .capacity()
            .saturating_mul(size_of::<Pair>())
            .saturating_add(
                self.candidates
                    .capacity()
                    .saturating_mul(size_of::<Candidate>()),
            )
            .saturating_add(
                self.candidate_degrees
                    .capacity()
                    .saturating_mul(size_of::<Option<NonZeroU32>>()),
            )
    }

    /// Run the Gebauer-Moller update for the new element `t`.
    ///
    /// `leads` holds the leading monomial of every element up to and
    /// including `t`, in `table`. `live` holds the live element indices as
    /// they were before `t` arrived, ascending, and none of them is `t`.
    /// Retirement runs after this call, so an element this update names is
    /// still live here (design section 3.3).
    ///
    /// Noncoprime candidate lcms go into `ws`, which this call clears when
    /// it finishes. The lcm of a surviving pair moves into `table`.
    pub(crate) fn update<L: Lanes>(
        &mut self,
        table: &mut MonomialTable<L>,
        ws: &mut MonomialTable<L>,
        leads: &[MonomialId],
        live: &[u32],
        t: u32,
        clock: &mut Deadline,
    ) -> Result<(), F4Error> {
        self.generate(table, ws, leads, live, t, clock)?;
        // Criterion B needs two strictly smaller lcms, each divisible
        // by the new lead.
        if table.degree(leads[t as usize]) < self.max_degree {
            self.criterion_b(table, leads[t as usize], clock)?;
        }
        self.sort_candidates(ws);
        self.filter_candidates(ws, clock)?;
        self.queue_survivors(table, ws, t)?;

        for &i in live {
            self.candidate_degrees[i as usize] = None;
        }
        self.candidates.clear();
        ws.clear();
        Ok(())
    }

    /// Step 1, the candidate array.
    fn generate<L: Lanes>(
        &mut self,
        table: &MonomialTable<L>,
        ws: &mut MonomialTable<L>,
        leads: &[MonomialId],
        live: &[u32],
        t: u32,
        clock: &mut Deadline,
    ) -> Result<(), F4Error> {
        debug_assert!((t as usize) < leads.len(), "element t must have a lead");
        if self.candidate_degrees.len() < leads.len() {
            self.candidate_degrees.resize(leads.len(), None);
        }
        let lm_t = leads[t as usize];
        let deg_t = table.degree(lm_t);
        for &i in live {
            clock.tick()?;
            debug_assert_ne!(i, t, "the live set excludes the new element");
            let lm_i = leads[i as usize];
            let deg = if table.is_coprime(lm_i, lm_t) {
                self.counters.product += 1;
                table.degree(lm_i) + deg_t
            } else {
                let lcm = lcm_into(ws, table, lm_i, lm_t)?;
                let deg = ws.degree(lcm);
                self.candidates.push(Candidate { lcm, i, deg });
                deg
            };
            self.candidate_degrees[i as usize] = NonZeroU32::new(deg + 1);
            self.counters.generated += 1;
        }
        Ok(())
    }

    /// Step 2, criterion B over the old queue.
    ///
    /// B uses candidates `(i, t)` and `(j, t)` to cover `(i, j)`. An
    /// endpoint retired before `t` arrived provides no candidate.
    fn criterion_b<L: Lanes>(
        &mut self,
        table: &MonomialTable<L>,
        lm_t: MonomialId,
        clock: &mut Deadline,
    ) -> Result<(), F4Error> {
        let mut kept = 0;
        for index in 0..self.pairs.len() {
            clock.tick()?;
            let pair = self.pairs[index];
            if !self.deleted_by_b(table, lm_t, pair) {
                self.pairs[kept] = pair;
                kept += 1;
            }
        }
        self.counters.criterion_b += (self.pairs.len() - kept) as u64;
        self.pairs.truncate(kept);
        Ok(())
    }

    /// Report whether criterion B deletes the queued pair `pair`.
    fn deleted_by_b<L: Lanes>(
        &self,
        table: &MonomialTable<L>,
        lm_t: MonomialId,
        pair: Pair,
    ) -> bool {
        let (Some(di), Some(dj)) = (
            self.candidate_degrees[pair.i as usize],
            self.candidate_degrees[pair.j as usize],
        ) else {
            return false;
        };
        // When lm_t divides the queued lcm, both candidate lcms divide it.
        // The stored degree plus one must fit for the division to be strict.
        di.get() <= pair.deg && dj.get() <= pair.deg && table.divides(lm_t, pair.lcm)
    }

    /// Step 3, sort the noncoprime candidates.
    fn sort_candidates<L: Lanes>(&mut self, ws: &MonomialTable<L>) {
        self.candidates
            .sort_unstable_by(|a, b| ws.cmp(a.lcm, b.lcm).then(a.i.cmp(&b.i)));
    }

    /// Steps 4 and 5, criteria M and F.
    ///
    /// Every proper divisor precedes the current lcm in a lower degree.
    /// A survivor divides each discarded lcm, so the retained prefix
    /// supplies every witness M needs. Equal lcms are adjacent in index
    /// order. F keeps the first unless M discards the whole group.
    fn filter_candidates<L: Lanes>(
        &mut self,
        ws: &MonomialTable<L>,
        clock: &mut Deadline,
    ) -> Result<(), F4Error> {
        let mut kept = 0;
        let mut lower = 0;
        let mut degree = 0;
        'next: for index in 0..self.candidates.len() {
            clock.tick()?;
            let candidate = self.candidates[index];
            let lcm = candidate.lcm;
            if kept > 0 && self.candidates[kept - 1].lcm == lcm {
                self.counters.criterion_f += 1;
                continue;
            }
            if candidate.deg > degree {
                degree = candidate.deg;
                lower = kept;
            }
            for witness in &self.candidates[..lower] {
                clock.tick()?;
                if ws.divides(witness.lcm, lcm) {
                    self.counters.criterion_m += 1;
                    continue 'next;
                }
            }
            self.candidates[kept] = candidate;
            kept += 1;
        }
        self.candidates.truncate(kept);
        Ok(())
    }

    /// Step 6, queue the survivors.
    fn queue_survivors<L: Lanes>(
        &mut self,
        table: &mut MonomialTable<L>,
        ws: &MonomialTable<L>,
        t: u32,
    ) -> Result<(), F4Error> {
        for candidate in &self.candidates {
            debug_assert!(candidate.i < t, "t is the newest element");
            let lcm = intern_from(table, ws, candidate.lcm)?;
            self.max_degree = self.max_degree.max(candidate.deg);
            self.pairs.push(Pair {
                lcm,
                deg: candidate.deg,
                i: candidate.i,
                j: t,
            });
        }
        Ok(())
    }

    /// Take the lowest degree class in lcm order, breaking ties by index.
    pub(crate) fn take_lowest_degree<L: Lanes>(
        &mut self,
        table: &MonomialTable<L>,
    ) -> Option<Vec<Pair>> {
        let degree = self.pairs.iter().map(|pair| pair.deg).min()?;
        // Partitioning to the end and splitting there moves only the batch.
        // Partitioning to the front would move the whole remainder.
        let mut split = self.pairs.len();
        for index in (0..self.pairs.len()).rev() {
            if self.pairs[index].deg == degree {
                split -= 1;
                self.pairs.swap(index, split);
            }
        }
        let mut batch = self.pairs.split_off(split);
        batch.sort_unstable_by(|a, b| {
            table
                .cmp(a.lcm, b.lcm)
                .then(a.i.cmp(&b.i))
                .then(a.j.cmp(&b.j))
        });
        Some(batch)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::compute::f4::monomial::Lanes8;

    /// A run's two tables and the leading monomials of its elements.
    struct Fixture {
        table: MonomialTable<Lanes8>,
        ws: MonomialTable<Lanes8>,
        leads: Vec<MonomialId>,
    }

    impl Fixture {
        fn new(nvars: usize) -> Self {
            Fixture {
                table: MonomialTable::new(nvars),
                ws: MonomialTable::new(nvars),
                leads: Vec::new(),
            }
        }

        /// Add an element with the leading monomial `exps` and return its
        /// index.
        fn push(&mut self, exps: &[u32]) -> u32 {
            let lead = self.table.intern(exps).unwrap();
            self.leads.push(lead);
            (self.leads.len() - 1) as u32
        }

        fn update(&mut self, pairs: &mut PairSet, live: &[u32], t: u32) {
            pairs
                .update(
                    &mut self.table,
                    &mut self.ws,
                    &self.leads,
                    live,
                    t,
                    &mut Deadline::none(),
                )
                .unwrap();
        }

        /// The queued pairs as index pairs, sorted.
        fn queued(&self, pairs: &PairSet) -> Vec<(u32, u32)> {
            let mut out: Vec<(u32, u32)> = pairs.pairs().iter().map(|p| (p.i, p.j)).collect();
            out.sort_unstable();
            out
        }
    }

    #[test]
    fn the_product_criterion_drops_coprime_candidates() {
        let mut fixture = Fixture::new(2);
        fixture.push(&[2, 0]);
        fixture.push(&[0, 3]);
        let mut pairs = PairSet::new();
        fixture.update(&mut pairs, &[0], 1);

        assert!(pairs.is_empty());
        let counters = pairs.counters();
        assert_eq!(counters.generated, 1);
        assert_eq!(counters.product, 1);
    }

    #[test]
    fn criterion_m_keeps_the_dividing_lcm() {
        // Leads x^2, x*y, y^2 against the new lead x*y*z. The candidate lcms
        // are x^2*y*z, x*y*z, and x*y^2*z, so the middle one divides both
        // others and M drops them.
        let mut fixture = Fixture::new(3);
        fixture.push(&[2, 0, 0]);
        fixture.push(&[1, 1, 0]);
        fixture.push(&[0, 2, 0]);
        fixture.push(&[1, 1, 1]);
        let mut pairs = PairSet::new();
        fixture.update(&mut pairs, &[0, 1, 2], 3);

        assert_eq!(fixture.queued(&pairs), vec![(1, 3)]);
        let counters = pairs.counters();
        assert_eq!(counters.generated, 3);
        assert_eq!(counters.criterion_m, 2);
        assert_eq!(counters.criterion_f, 0);
    }

    #[test]
    fn criterion_f_keeps_the_smallest_index() {
        // Two live elements share a leading monomial, which only a retired
        // element can do, so both candidates have the same lcm.
        let mut fixture = Fixture::new(2);
        fixture.push(&[1, 0]);
        fixture.push(&[1, 0]);
        fixture.push(&[1, 1]);
        let mut pairs = PairSet::new();
        fixture.update(&mut pairs, &[0, 1], 2);

        assert_eq!(fixture.queued(&pairs), vec![(0, 2)]);
        let counters = pairs.counters();
        assert_eq!(counters.generated, 2);
        assert_eq!(counters.criterion_f, 1);
    }

    #[test]
    fn criterion_m_counts_every_copy_of_a_covered_lcm() {
        let mut fixture = Fixture::new(3);
        for lead in [[2, 0, 0], [1, 1, 0], [2, 1, 0], [1, 0, 1], [1, 1, 1]] {
            fixture.push(&lead);
        }
        let mut pairs = PairSet::new();
        fixture.update(&mut pairs, &[0, 1, 2, 3], 4);
        assert_eq!(fixture.queued(&pairs), vec![(1, 4)]);
        assert_eq!(pairs.counters().criterion_m, 2);
        assert_eq!(pairs.counters().criterion_f, 1);
    }

    #[test]
    fn criterion_b_deletes_a_covered_pair() {
        // Leads x^2*y and x*y^2, then x*y. The queued pair (0, 1) has lcm
        // x^2*y^2, which x*y divides, and the two new lcms x^2*y and x*y^2
        // are proper divisors of it.
        let mut fixture = Fixture::new(2);
        fixture.push(&[2, 1]);
        fixture.push(&[1, 2]);
        let mut pairs = PairSet::new();
        fixture.update(&mut pairs, &[0], 1);
        assert_eq!(fixture.queued(&pairs), vec![(0, 1)]);

        fixture.push(&[1, 1]);
        fixture.update(&mut pairs, &[0, 1], 2);

        assert_eq!(fixture.queued(&pairs), vec![(0, 2), (1, 2)]);
        assert_eq!(pairs.counters().criterion_b, 1);
    }

    #[test]
    fn criterion_b_requires_both_lcms_to_drop_in_degree() {
        let mut fixture = Fixture::new(2);
        fixture.push(&[2, 1]);
        fixture.push(&[1, 2]);
        let mut pairs = PairSet::new();
        fixture.update(&mut pairs, &[0], 1);
        fixture.push(&[0, 2]);
        fixture.update(&mut pairs, &[0, 1], 2);
        assert!(fixture.queued(&pairs).contains(&(0, 1)));
        assert_eq!(pairs.counters().criterion_b, 0);
    }

    #[test]
    fn criterion_b_checks_the_degree_of_a_coprime_candidate() {
        for (y_degree, deleted) in [(1, true), (2, false)] {
            let mut fixture = Fixture::new(3);
            fixture.push(&[1, y_degree, 0]);
            fixture.push(&[0, 2, 1]);
            let mut pairs = PairSet::new();
            fixture.update(&mut pairs, &[0], 1);

            fixture.push(&[0, 0, 1]);
            fixture.update(&mut pairs, &[0, 1], 2);

            assert_eq!(fixture.queued(&pairs).contains(&(0, 1)), !deleted);
            assert_eq!(pairs.counters().criterion_b, u64::from(deleted));
            assert_eq!(pairs.counters().product, 1);
        }
    }

    #[test]
    fn the_coverage_guard_keeps_a_pair_with_a_retired_endpoint() {
        // The same leads as above, except that element 1 is retired before
        // element 2 arrives. It produces no candidate, so the pair (0, 1)
        // has no cover and B must keep it.
        let mut fixture = Fixture::new(2);
        fixture.push(&[2, 1]);
        fixture.push(&[1, 2]);
        let mut pairs = PairSet::new();
        fixture.update(&mut pairs, &[0], 1);

        fixture.push(&[1, 1]);
        fixture.update(&mut pairs, &[0], 2);

        assert_eq!(fixture.queued(&pairs), vec![(0, 1), (0, 2)]);
        assert_eq!(pairs.counters().criterion_b, 0);
    }

    #[test]
    fn take_lowest_degree_returns_one_degree_class_in_order() {
        let mut fixture = Fixture::new(2);
        fixture.push(&[3, 0]);
        fixture.push(&[0, 3]);
        fixture.push(&[2, 1]);
        fixture.push(&[1, 2]);
        let mut pairs = PairSet::new();
        fixture.update(&mut pairs, &[0], 1);
        fixture.update(&mut pairs, &[0, 1], 2);
        fixture.update(&mut pairs, &[0, 1, 2], 3);

        let mut degrees: Vec<u32> = pairs.pairs().iter().map(|p| p.deg).collect();
        degrees.sort_unstable();
        let lowest = degrees[0];
        let expected = degrees.iter().filter(|&&d| d == lowest).count();

        let batch = pairs.take_lowest_degree(&fixture.table).unwrap();
        assert_eq!(batch.len(), expected);
        assert!(batch.iter().all(|p| p.deg == lowest));
        for window in batch.windows(2) {
            let (a, b) = (window[0], window[1]);
            let key = fixture.table.cmp(a.lcm, b.lcm).then(a.i.cmp(&b.i));
            assert_ne!(key, std::cmp::Ordering::Greater, "the batch is sorted");
        }
        assert!(pairs.pairs().iter().all(|p| p.deg > lowest));
    }

    #[test]
    fn requeued_pairs_keep_the_order_of_the_degree_class() {
        let mut fixture = Fixture::new(2);
        fixture.push(&[3, 0]);
        fixture.push(&[0, 3]);
        fixture.push(&[2, 1]);
        fixture.push(&[1, 2]);
        let mut pairs = PairSet::new();
        fixture.update(&mut pairs, &[0], 1);
        fixture.update(&mut pairs, &[0, 1], 2);
        fixture.update(&mut pairs, &[0, 1, 2], 3);
        let total = pairs.len();

        let full = pairs.take_lowest_degree(&fixture.table).unwrap();
        assert!(full.len() > 1);
        pairs.requeue(full[1..].to_vec()).unwrap();
        assert_eq!(pairs.len(), total - 1);
        let second = pairs.take_lowest_degree(&fixture.table).unwrap();
        assert_eq!(second, full[1..]);
    }

    #[test]
    fn an_empty_queue_yields_no_batch() {
        let mut pairs = PairSet::new();
        let table = MonomialTable::<Lanes8>::new(2);
        assert!(pairs.take_lowest_degree(&table).is_none());
    }

    #[test]
    fn the_update_clears_the_workspace() {
        let mut fixture = Fixture::new(2);
        fixture.push(&[2, 0]);
        fixture.push(&[1, 1]);
        let mut pairs = PairSet::new();
        fixture.update(&mut pairs, &[0], 1);
        assert_eq!(fixture.ws.len(), 1, "only the identity is left");
    }
}
