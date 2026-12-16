//! Fraction-free reduction for the rational Buchberger check.
//!
//! Each successful step cancels a lead exactly. The live row differs
//! from the rational remainder in progress by a nonzero scalar. A zero
//! row therefore proves a standard representation of the S-polynomial.
//! On any other outcome the caller resumes the ordered check.

use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::thread;

use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, Zero};
use rustc_hash::FxHashMap;

use crate::compute::{ComputeLimits, DEGREE_LIMIT};
use crate::poly::{Monomial, Polynomial, heap_exps_bytes};
use crate::ring::{Rationals, rational::ClearedPolynomial};

type Term = (BigInt, Monomial);
type Poly = Polynomial<Rationals>;

// A cleared coefficient uses at most twice INPUT_BITS. A pending
// coefficient may be larger after several changes of scale.
const INPUT_BITS: u64 = 1024;
const ROW_BITS: u64 = 4 * INPUT_BITS;
const CACHE_BYTES: usize = 64 << 20;
const ROWS_PER_WORKER: usize = 16;
const TRANSIENT_COLUMNS: usize = 8;

/// Prove the criterion for a fixed list of nonzero monic polynomials.
/// The caller checks cancellation and the deadline again on return.
pub(super) fn all_zero(basis: &[Poly], limits: &ComputeLimits, held: usize) -> bool {
    if basis.len() < 2 {
        return true;
    }
    let room = limits.memory.unwrap_or(usize::MAX).saturating_sub(held);
    let mut plan = Plan::new(room.min(CACHE_BYTES), basis[0].ring().nvars());
    let Some(rows) = plan.clear(basis, limits) else {
        return false;
    };
    if rows.iter().all(|row| row.len() == 1) {
        return true;
    }
    let Some(layout) = plan.compile(basis, &rows, limits) else {
        return false;
    };
    // The plan charges the first worker. Every additional worker
    // shares the rules and needs only its own coefficients and bitset.
    let threads = limits
        .threads
        .unwrap_or(1)
        .min(basis.len() / ROWS_PER_WORKER)
        .min(layout.pairs.len())
        .min(1 + plan.room / Work::bytes(layout.rules.len()));
    drop(plan);
    if threads > 1 && limits.external_cancel.is_none() && rayon::current_thread_index().is_none() {
        return parallel_check(&layout, &rows, limits, threads);
    }
    let mut work = Work::new(layout.rules.len());
    layout
        .pairs
        .iter()
        .all(|pair| work.check(pair, &layout.rules, &rows, limits).is_some())
}

fn parallel_check(
    layout: &Layout,
    rows: &[Vec<Term>],
    limits: &ComputeLimits,
    threads: usize,
) -> bool {
    let next = AtomicUsize::new(0);
    let abandoned = Arc::new(AtomicBool::new(false));
    // An inconclusive pair stops the workers without stopping the caller.
    let local = ComputeLimits {
        external_cancel: Some(abandoned.clone()),
        ..limits.clone()
    };
    let worker = || {
        let mut work = Work::new(layout.rules.len());
        while local.stop().is_none() {
            let i = next.fetch_add(1, Ordering::Relaxed);
            let Some(pair) = layout.pairs.get(i) else {
                break;
            };
            if work.check(pair, &layout.rules, rows, &local).is_none() {
                abandoned.store(true, Ordering::Relaxed);
                break;
            }
        }
    };
    thread::scope(|scope| {
        for _ in 1..threads {
            if thread::Builder::new().spawn_scoped(scope, worker).is_err() {
                break;
            }
        }
        worker();
    });
    next.into_inner() >= layout.pairs.len() && local.stop().is_none()
}

// Induct on (lcm degree, i, j). For a third lead k dividing the lcm,
// a proper child lcm has smaller degree. At equal degree the sorted
// child (i,k) precedes (i,j) iff k < j, and (j,k) iff k < i.
// The chain identity lifts both child representations below this lcm.
fn needed(basis: &[Poly], i: usize, j: usize, limits: &ComputeLimits) -> Option<bool> {
    let a = basis[i].lm()?;
    let b = basis[j].lm()?;
    if a.is_coprime(b) {
        return Some(false);
    }
    for (k, g) in basis.iter().enumerate() {
        poll(limits, k)?;
        if k != i && k != j && super::chains(a, b, g.lm()?, k < j, k < i) {
            return Some(false);
        }
    }
    Some(true)
}

fn poll(limits: &ComputeLimits, i: usize) -> Option<()> {
    limits.stop_every(i).is_none().then_some(())
}

struct Rule {
    divisor: usize,
    tail: Vec<usize>,
}

struct Pair {
    left: usize,
    right: usize,
    tail: Vec<usize>,
}

struct Layout {
    pairs: Vec<Pair>,
    rules: Vec<Option<Rule>>,
}

struct Plan {
    indices: FxHashMap<Monomial, usize>,
    columns: Vec<Monomial>,
    room: usize,
    column_bytes: usize,
}

impl Plan {
    fn new(room: usize, nvars: usize) -> Self {
        // Allow for the intern table, both sort vectors, rules, and one worker.
        let slots = size_of::<Option<Rule>>() + 4 * size_of::<(Monomial, usize)>();
        let column_bytes = 4 * slots + 3 * heap_exps_bytes(nvars) + 3 * ROW_BITS as usize / 8;
        Self {
            indices: FxHashMap::default(),
            columns: Vec::new(),
            room,
            column_bytes,
        }
    }

    fn compile(
        &mut self,
        basis: &[Poly],
        rows: &[Vec<Term>],
        limits: &ComputeLimits,
    ) -> Option<Layout> {
        let mut pairs = Vec::new();
        for (i, a) in rows.iter().enumerate() {
            for (j, b) in rows.iter().enumerate().skip(i + 1) {
                poll(limits, j - i - 1)?;
                if (a.len() > 1 || b.len() > 1) && needed(basis, i, j, limits)? {
                    pairs.push(self.pair(i, a, j, b, limits)?);
                }
            }
        }
        let rules = self.compile_rules(rows, &mut pairs, limits)?;
        Some(Layout { pairs, rules })
    }

    fn closure(&mut self, rows: &[Vec<Term>], limits: &ComputeLimits) -> Option<Vec<Option<Rule>>> {
        // A shifted tail can introduce new columns even when its coefficient
        // will cancel. Decline the shortcut if these dominate the pair terms.
        let bound = self.columns.len().saturating_mul(4).max(128);
        let mut rules = Vec::new();
        while rules.len() < self.columns.len() {
            if self.columns.len() > bound {
                return None;
            }
            poll(limits, rules.len())?;
            let mono = self.columns[rules.len()].clone();
            rules.push(self.rule(&mono, rows, limits)?);
        }
        Some(rules)
    }

    fn compile_rules(
        &mut self,
        rows: &[Vec<Term>],
        pairs: &mut [Pair],
        limits: &ComputeLimits,
    ) -> Option<Vec<Option<Rule>>> {
        let mut rules = self.closure(rows, limits)?;
        let mut order: Vec<_> = (0..rules.len()).collect();
        order.sort_unstable_by(|&a, &b| self.columns[b].cmp(&self.columns[a]));
        let mut ranks = vec![0; order.len()];
        for (rank, &index) in order.iter().enumerate() {
            ranks[index] = rank;
        }
        for pair in pairs {
            remap(&mut pair.tail, &ranks, 0, limits)?;
        }
        let mut sorted = Vec::with_capacity(order.len());
        for index in order {
            poll(limits, sorted.len())?;
            let mut rule = rules[index].take();
            if let Some(r) = &mut rule {
                remap(&mut r.tail, &ranks, sorted.len() + 1, limits)?;
            }
            sorted.push(rule);
        }
        Some(sorted)
    }

    fn pair(
        &mut self,
        i: usize,
        a: &[Term],
        j: usize,
        b: &[Term],
        limits: &ComputeLimits,
    ) -> Option<Pair> {
        let ((_, ma), left) = a.split_last()?;
        let ((_, mb), right) = b.split_last()?;
        let lcm = ma.lcm(mb);
        let length = left.len().saturating_add(right.len());
        self.room = self.room.checked_sub(4 * size_of::<Pair>())?;
        let mut tail = self.tail(length)?;
        self.shift(&mut tail, left, lcm.quotient(ma)?, limits)?;
        self.shift(&mut tail, right, lcm.quotient(mb)?, limits)?;
        Some(Pair {
            left: i,
            right: j,
            tail,
        })
    }

    fn tail(&mut self, length: usize) -> Option<Vec<usize>> {
        self.room = self
            .room
            .checked_sub(length.checked_mul(size_of::<usize>())?)?;
        Some(Vec::with_capacity(length))
    }

    fn shift(
        &mut self,
        tail: &mut Vec<usize>,
        terms: &[Term],
        shift: Monomial,
        limits: &ComputeLimits,
    ) -> Option<()> {
        for (i, (_, m)) in terms.iter().enumerate() {
            poll(limits, i)?;
            tail.push(self.column(m.checked_mul(&shift).ok()?)?);
        }
        Some(())
    }

    fn column(&mut self, mono: Monomial) -> Option<usize> {
        if let Some(&index) = self.indices.get(&mono) {
            return Some(index);
        }
        self.room = self.room.checked_sub(self.column_bytes)?;
        let index = self.columns.len();
        self.indices.insert(mono.clone(), index);
        self.columns.push(mono);
        Some(index)
    }

    fn clear(&mut self, basis: &[Poly], limits: &ComputeLimits) -> Option<Vec<Vec<Term>>> {
        // Account for transient products, lcm and quotient monomials.
        self.room = self
            .room
            .checked_sub(TRANSIENT_COLUMNS * self.column_bytes)?;
        self.room = self
            .room
            .checked_sub(basis.len().checked_mul(size_of::<Vec<Term>>())?)?;
        let mut rows = Vec::with_capacity(basis.len());
        for g in basis {
            let lead = g.lm()?;
            // A grevlex reduction never raises degree. All pair lcms
            // must fit so the shortcut cannot skip an exponent error.
            if lead.deg > DEGREE_LIMIT / 2 {
                return None;
            }
            let bytes =
                size_of::<Term>() + heap_exps_bytes(lead.nvars()) + 2 * INPUT_BITS as usize / 8;
            self.room = self.room.checked_sub(g.terms.len().checked_mul(bytes)?)?;
            rows.push(ClearedPolynomial::monic_terms(g, limits, INPUT_BITS)?);
        }
        Some(rows)
    }

    fn rule(
        &mut self,
        m: &Monomial,
        rows: &[Vec<Term>],
        limits: &ComputeLimits,
    ) -> Option<Option<Rule>> {
        // The basis descends in grevlex. Try low-degree reducers first.
        for (divisor, row) in rows.iter().enumerate().rev() {
            poll(limits, rows.len() - 1 - divisor)?;
            let ((_, lead), terms) = row.split_last()?;
            let Some(shift) = m.quotient(lead) else {
                continue;
            };
            let mut tail = self.tail(terms.len())?;
            self.shift(&mut tail, terms, shift, limits)?;
            return Some(Some(Rule { divisor, tail }));
        }
        Some(None)
    }
}

// The bitset visits columns in descending grevlex. Each cancellation
// can add terms only at later ranks, including within the same word.
fn remap(tail: &mut [usize], ranks: &[usize], first: usize, limits: &ComputeLimits) -> Option<()> {
    for (i, index) in tail.iter_mut().enumerate() {
        poll(limits, i)?;
        *index = ranks[*index];
        if *index < first {
            return None;
        }
    }
    Some(())
}

struct Work {
    pending: Vec<Option<BigInt>>,
    active: Vec<u64>,
    product: BigInt,
}

impl Work {
    fn bytes(columns: usize) -> usize {
        columns
            .saturating_add(TRANSIENT_COLUMNS)
            .saturating_mul(size_of::<Option<BigInt>>() + 3 * ROW_BITS as usize / 8 + 1)
    }

    fn new(columns: usize) -> Self {
        Self {
            pending: vec![None; columns],
            active: vec![0; columns.div_ceil(64)],
            product: BigInt::ZERO,
        }
    }

    fn check(
        &mut self,
        pair: &Pair,
        rules: &[Option<Rule>],
        rows: &[Vec<Term>],
        limits: &ComputeLimits,
    ) -> Option<()> {
        let ((ca, _), left) = rows[pair.left].split_last()?;
        let ((cb, _), right) = rows[pair.right].split_last()?;
        let g = ca.gcd(cb);
        let (left_indices, right_indices) = pair.tail.split_at(left.len());
        for (terms, indices, scale) in [
            (left, left_indices, cb / &g),
            (right, right_indices, -(ca / g)),
        ] {
            for (i, ((value, _), &index)) in terms.iter().zip(indices).enumerate() {
                poll(limits, i)?;
                self.add_product(index, value, &scale)?;
            }
        }
        self.reduce(rules, rows, limits)
    }

    fn reduce(
        &mut self,
        rules: &[Option<Rule>],
        rows: &[Vec<Term>],
        limits: &ComputeLimits,
    ) -> Option<()> {
        for word in 0..self.active.len() {
            limits.stop().is_none().then_some(())?;
            while self.active[word] != 0 {
                let bit = self.active[word].trailing_zeros() as usize;
                self.active[word] &= self.active[word] - 1;
                let index = word * 64 + bit;
                let c = self.pending[index].take()?;
                if !c.is_zero() {
                    let rule = rules[index].as_ref()?;
                    self.cancel(&rows[rule.divisor], &rule.tail, c, word, limits)?;
                }
            }
        }
        Some(())
    }

    fn add_product(&mut self, index: usize, value: &BigInt, scale: &BigInt) -> Option<()> {
        let column = &mut self.pending[index];
        if let Some(c) = column {
            // A single-limb factor lets multiplication reuse the product buffer.
            let value_bits = value.bits();
            let scale_bits = scale.bits();
            let limb_bits = u64::from(usize::BITS);
            if value_bits + scale_bits > limb_bits && value_bits.min(scale_bits) <= limb_bits {
                let (base, scalar) = if value_bits < scale_bits {
                    (scale, value)
                } else {
                    (value, scale)
                };
                self.product.clone_from(base);
                self.product *= scalar;
                *c += &self.product;
            } else {
                *c += value * scale;
            }
            return (c.bits() <= ROW_BITS).then_some(());
        }
        let value = value * scale;
        if value.bits() > ROW_BITS {
            return None;
        }
        *column = Some(value);
        self.active[index / 64] |= 1 << (index % 64);
        Some(())
    }

    fn cancel(
        &mut self,
        reducer: &[Term],
        tail: &[usize],
        c: BigInt,
        first_word: usize,
        limits: &ComputeLimits,
    ) -> Option<()> {
        let ((d, _), terms) = reducer.split_last()?;
        let scale = -self.factor(c, d, first_word, limits)?;
        for (i, ((v, _), &k)) in terms.iter().zip(tail).enumerate() {
            poll(limits, i)?;
            self.add_product(k, v, &scale)?;
        }
        Some(())
    }

    // To cancel c with d, multiply the row by d/g and subtract c/g
    // times the reducer, where g = gcd(c,d). Exact division needs no
    // rescaling. The bitset identifies every remaining live coefficient.
    fn factor(
        &mut self,
        c: BigInt,
        d: &BigInt,
        first_word: usize,
        limits: &ComputeLimits,
    ) -> Option<BigInt> {
        if d.is_one() {
            return Some(c);
        }
        let (q, r) = c.div_rem(d);
        if r.is_zero() {
            return Some(q);
        }
        let g = d.gcd(&r);
        let multiplier = d / &g;
        for (i, &word) in self.active.iter().enumerate().skip(first_word) {
            limits.stop().is_none().then_some(())?;
            let mut bits = word;
            while bits != 0 {
                let k = i * 64 + bits.trailing_zeros() as usize;
                bits &= bits - 1;
                let v = self.pending[k].as_mut()?;
                *v *= &multiplier;
                if v.bits() > ROW_BITS {
                    return None;
                }
            }
        }
        Some(c / g)
    }
}

#[cfg(test)]
mod tests;
