//! The multimodular rational engine.
//!
//! One run clears the denominators of the generators, computes a basis
//! modulo many primes with the backend the options name, combines the runs
//! by the Chinese remainder theorem, and lifts each residue to a rational
//! number. The result is a heuristic: no isolated verifier checks the
//! vote, the combination, or the lift, and `RationalStop` says what a stop
//! observes.

mod check;
pub(crate) mod crt;
pub(crate) mod primes;
mod reconstruct;

use std::collections::BTreeMap;
use std::mem::size_of;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::thread;

use num_traits::Zero;

use crate::compute::f4;
use crate::compute::{
    self, Backend, ComputeError, ComputeLimits, ComputeOptions, RationalOptions, RationalStop,
    RunError,
};
use crate::poly::{Monomial, Polynomial, Term, heap_exps_bytes, polynomial_bytes};
use crate::ring::field::residue;
use crate::ring::rational::{ClearedPolynomial, limb_bytes};
use crate::ring::{Established, ModularLift, PolynomialRing, PrimeField, Rationals};

use crt::Accumulator;
use primes::{Prime, Sequence};

type PrimeRun = Result<Vec<Polynomial<PrimeField>>, RunError>;
type PrimeHandle<'scope> = Option<thread::ScopedJoinHandle<'scope, PrimeRun>>;

fn spawn_runs<'scope, 'env>(
    scope: &'scope thread::Scope<'scope, 'env>,
    input: &'scope Input<'_>,
    primes: &[Prime],
    run_limits: &ComputeLimits,
    spawned: &mut usize,
    plan: &'scope mut Option<f4::Plan>,
) -> Vec<PrimeHandle<'scope>>
where
    'env: 'scope,
{
    let mut handles = Vec::with_capacity(primes.len());
    // The first worker records while its peers compute independent images.
    // The next wave borrows the completed plan without a lock.
    let (mut learn, shared) = match plan {
        Some(saved) => (None, Some(&*saved)),
        empty => (Some(empty), None),
    };
    for prime in primes {
        let job = match learn.take() {
            Some(slot) => Layout::Learn(slot),
            None => shared.map_or(Layout::Cold, Layout::Apply),
        };
        let value = prime.value;
        let limits = run_limits.clone();
        let started =
            thread::Builder::new().spawn_scoped(scope, move || run_one(input, value, &limits, job));
        *spawned += usize::from(started.is_ok());
        handles.push(started.ok());
    }
    handles
}

/// The most prime runs the driver starts at once.
///
/// A larger [`ComputeOptions::threads`] is clamped to this. Each
/// concurrent run takes an operating system thread and a share of the
/// memory limit, and the share shrinks as the count grows.
/// [`ComputeReport::modular_concurrency`] reports the value the driver
/// used, not the value the caller asked for.
///
/// [`ComputeOptions::threads`]: crate::ComputeOptions::threads
/// [`ComputeReport::modular_concurrency`]: crate::ComputeReport::modular_concurrency
const MAX_CONCURRENCY: usize = 256;

/// The basis one rational run produced, with the record of the run.
pub(crate) struct Outcome {
    /// The lifted basis, monic and sorted strictly descending by leading
    /// monomial.
    pub(crate) basis: Vec<Polynomial<Rationals>>,
    /// The counters of the run and what it establishes.
    pub(crate) lift: ModularLift,
    /// The largest number of prime runs the driver started at once, which
    /// is 0 when it started none.
    pub(crate) concurrency: usize,
}

/// Compute the reduced Gröbner basis over `Q`.
pub(crate) fn groebner_basis(
    ring: &PolynomialRing<Rationals>,
    generators: &[Polynomial<Rationals>],
    options: &RationalOptions,
) -> Result<Outcome, ComputeError> {
    groebner_basis_within(
        ring,
        generators,
        options,
        &ComputeLimits::of(&options.compute),
    )
}

/// Compute the reduced Gröbner basis over `Q` under limits a larger call
/// shares.
///
/// The deadline, the memory limit, and the cancellation flag of `limits`
/// replace the ones `options` would give. The thread count is still the
/// one `options` names.
pub(crate) fn groebner_basis_within(
    ring: &PolynomialRing<Rationals>,
    generators: &[Polynomial<Rationals>],
    options: &RationalOptions,
    limits: &ComputeLimits,
) -> Result<Outcome, ComputeError> {
    let input = Input::new(ring, generators, options, limits).map_err(RunError::reported)?;
    let mut state = State::new();
    state.run(&input).map_err(RunError::reported)
}

/// What one rational run reads and never changes.
struct Input<'a> {
    ring: &'a PolynomialRing<Rationals>,
    generators: &'a [Polynomial<Rationals>],
    /// The nonzero generators, cleared in input order.
    cleared: Vec<ClearedPolynomial>,
    /// The bytes `cleared` holds, which the ledger charges for the whole
    /// run.
    cleared_bytes: usize,
    /// The retained bytes of the rational generators.
    generators_bytes: usize,
    /// A modular ring and its generator images, before any term drops out.
    image_bytes: usize,
    backend: Backend,
    stop: RationalStop,
    /// The absolute deadline and the memory limit of the whole run.
    limits: ComputeLimits,
    /// The number of prime runs the driver starts at once.
    concurrency: usize,
}

impl<'a> Input<'a> {
    /// Read the generators and clear their denominators.
    ///
    /// The deadline covers this too, so it is read once per generator.
    fn new(
        ring: &'a PolynomialRing<Rationals>,
        generators: &'a [Polynomial<Rationals>],
        options: &RationalOptions,
        limits: &ComputeLimits,
    ) -> Result<Self, RunError> {
        let limits = ComputeLimits {
            threads: Some(1),
            ..limits.clone()
        };
        let generators_bytes = if limits.memory.is_some() {
            polynomial_bytes(generators, generators.len())
        } else {
            0
        };
        let local = limits
            .after_reserving(generators_bytes)
            .ok_or(RunError::Compute(ComputeError::MemoryLimitExceeded))?;
        let (cleared, cleared_bytes) =
            ClearedPolynomial::clear_all(generators.iter().filter(|f| !f.is_zero()), &local)?;
        let image_bytes = ClearedPolynomial::image_bytes(&cleared, ring.variables(), &limits)?;
        let concurrency = options
            .compute
            .threads
            .unwrap_or_else(rayon::current_num_threads)
            .clamp(1, MAX_CONCURRENCY);
        Ok(Input {
            ring,
            generators,
            cleared,
            cleared_bytes,
            generators_bytes,
            image_bytes,
            backend: options.compute.backend,
            stop: options.stop,
            limits,
            concurrency,
        })
    }
}

/// One completed prime run the driver consumed.
struct Run {
    prime: u64,
    /// The primes the driver skipped before this one.
    skipped_before: usize,
    basis: Vec<Polynomial<PrimeField>>,
    /// The bytes the basis holds.
    bytes: usize,
}

impl Run {
    fn belongs_to(&self, category: &[Monomial]) -> bool {
        self.basis
            .iter()
            .map(Polynomial::lm)
            .eq(category.iter().map(Some))
    }
}

/// What the driver decided after it consumed one run.
enum Progress {
    /// Consume the next prime.
    Continue,
    /// The run reported its memory share exhausted. Run the same prime
    /// alone with the whole residual.
    RetryAlone(Prime),
    /// Join the wave before checking or returning this candidate.
    Ready,
}

struct Candidate {
    basis: Vec<Polynomial<Rationals>>,
    confirmations: usize,
    rejected: bool,
}

impl Candidate {
    /// A prior lift meets the bounds for the larger modulus. If its
    /// reduction agrees with the new run, uniqueness gives the same lift.
    /// A support change falls back to full reconstruction, even when a
    /// nonzero coefficient merely vanishes at this prime.
    fn agrees(&self, run: &Run, limits: &ComputeLimits) -> Result<bool, RunError> {
        let p = run.prime;
        if self.basis.len() != run.basis.len() {
            return Ok(false);
        }
        for (old, new) in self.basis.iter().zip(&run.basis) {
            if old.terms.len() != new.terms.len() {
                return Ok(false);
            }
            for (i, (a, b)) in old.terms.iter().zip(&new.terms).enumerate() {
                if let Some(stop) = limits.stop_every(i) {
                    return Err(stop);
                }
                // A reduced fraction whose denominator is zero modulo p
                // cannot pass this cross product.
                if a.mono != b.mono
                    || residue(a.coeff.numer(), p)
                        != b.coeff.value() * residue(a.coeff.denom(), p) % p
                {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }
}

/// The state machine of section 3.7 of `docs/rational-design.md`.
struct State {
    /// Only unbounded F4 runs retain a layout across waves.
    plan: Option<f4::Plan>,
    sequence: Sequence,
    retained: Vec<Run>,
    /// One count per category, keyed by its leading monomials.
    counts: BTreeMap<Vec<Monomial>, usize>,
    prevalent: Option<Vec<Monomial>>,
    /// Rebuilt from retained runs on a category change or after eviction.
    accumulator: Option<Accumulator>,
    candidate: Option<Candidate>,
    /// The shares that still cover workers or results held by their handles.
    unjoined_bytes: usize,
    /// The largest number of prime runs one wave started at once. It
    /// counts what the driver started, not what the caller asked for: a
    /// thread the machine refuses leaves the run on the calling thread.
    concurrency: usize,
}

impl State {
    fn new() -> Self {
        State {
            plan: None,
            sequence: Sequence::new(),
            retained: Vec::new(),
            counts: BTreeMap::new(),
            prevalent: None,
            accumulator: None,
            candidate: None,
            unjoined_bytes: 0,
            concurrency: 0,
        }
    }

    fn run(&mut self, input: &Input) -> Result<Outcome, RunError> {
        if input.cleared.is_empty() {
            return Ok(Outcome {
                basis: Vec::new(),
                lift: self.lift(Established::Unchanged),
                concurrency: self.concurrency,
            });
        }
        let mut next = Progress::Continue;
        loop {
            next = match next {
                Progress::Continue => self.wave(input)?,
                Progress::RetryAlone(prime) => {
                    self.plan = None;
                    self.one(input, prime, Layout::Cold)?
                }
                Progress::Ready => {
                    if let Some(outcome) = self.finish(input)? {
                        return Ok(outcome);
                    }
                    Progress::Continue
                }
            };
        }
    }

    fn finish(&mut self, input: &Input) -> Result<Option<Outcome>, RunError> {
        let mut lift = self.lift(Established::Unchanged);
        // T1 and T2 need only the candidate and the input. The retained
        // runs suffice to restore the accumulator if a check fails.
        self.accumulator = None;
        self.plan = None;
        if matches!(input.stop, RationalStop::ContainsInput { .. }) {
            // All prime workers have joined. T2 can use the full thread count.
            let limits = ComputeLimits {
                threads: Some(input.concurrency),
                memory: self.residual(input),
                ..input.limits.clone()
            };
            let candidate = self.candidate.as_mut().expect("a candidate is ready");
            if !check::contains_input(input.generators, &candidate.basis, &limits)? {
                candidate.rejected = true;
                return Ok(None);
            }
            lift.established = Established::ContainsInput;
        }
        Ok(Some(Outcome {
            lift,
            basis: self.candidate.take().expect("a candidate is ready").basis,
            concurrency: self.concurrency,
        }))
    }

    fn serial(&mut self, input: &Input, prime: Prime) -> Result<Progress, RunError> {
        let mut plan = self.plan.take();
        let job = match &mut plan {
            Some(saved) => Layout::Apply(saved),
            slot => Layout::Learn(slot),
        };
        let result = self.one(input, prime, job);
        self.plan = plan;
        result
    }

    /// A single prime needs no worker or cancellation group. A retry
    /// starts here after the speculative wave has joined.
    fn one(&mut self, input: &Input, prime: Prime, layout: Layout) -> Result<Progress, RunError> {
        self.concurrency = self.concurrency.max(1);
        let limits = ComputeLimits {
            memory: self.residual(input),
            ..input.limits.clone()
        };
        let applying = matches!(layout, Layout::Apply(_));
        let result = run_one(input, prime.value, &limits, layout);
        // A single run can reclaim the CRT storage once. Its retry must
        // either consume the prime or report the exhausted limit.
        if matches!(
            result,
            Err(RunError::Compute(ComputeError::MemoryLimitExceeded))
        ) && (applying || (limits.memory.is_some() && self.accumulator.is_some()))
        {
            self.accumulator = None;
            return Ok(Progress::RetryAlone(prime));
        }
        let basis = result?;
        if let Some(stop) = input.limits.stop() {
            return Err(stop);
        }
        self.consume(input, prime, basis)
    }

    /// Run one wave of primes and consume the results in sequence order.
    ///
    /// Discarding a suffix leaves its primes unconsumed. Every thread
    /// count therefore sees the same prime sequence.
    fn wave(&mut self, input: &Input) -> Result<Progress, RunError> {
        if let Some(stop) = input.limits.stop() {
            return Err(stop);
        }
        let primes = self.next_primes(input)?;
        match primes.as_slice() {
            [] => return Err(RunError::Compute(ComputeError::PrimesExhausted)),
            [prime] => return self.serial(input, *prime),
            _ => {}
        }
        let residual = self.residual(input);
        if residual.is_some_and(|bytes| bytes / primes.len() < input.image_bytes) {
            return self.serial(input, primes[0]);
        }

        let flag = Arc::new(AtomicBool::new(false));
        let run_limits = ComputeLimits {
            memory: residual.map(|bytes| bytes / primes.len()),
            cancel: Some(flag.clone()),
            external_cancel: input.limits.cancel.clone(),
            ..input.limits.clone()
        };
        let (outcome, started) = self.run_primes(input, &primes, &run_limits, &flag);
        self.concurrency = self.concurrency.max(started);
        outcome
    }

    fn run_primes(
        &mut self,
        input: &Input,
        primes: &[Prime],
        run_limits: &ComputeLimits,
        flag: &Arc<AtomicBool>,
    ) -> (Result<Progress, RunError>, usize) {
        let mut outcome: Result<Progress, RunError> = Ok(Progress::Continue);
        let share = run_limits.memory.unwrap_or(0);
        // A failed spawn still needs its share for the synchronous fallback.
        self.unjoined_bytes = share * primes.len();
        let mut retry_consume = false;
        let mut spawned = 0usize;
        let mut on_this_thread = false;
        let mut plan = self.plan.take();
        thread::scope(|scope| {
            let handles = spawn_runs(scope, input, primes, run_limits, &mut spawned, &mut plan);
            for (offset, handle) in handles.into_iter().enumerate() {
                if !matches!(outcome, Ok(Progress::Continue)) {
                    flag.store(true, Ordering::Relaxed);
                    continue;
                }
                let result = join_run(
                    handle,
                    input,
                    primes[offset].value,
                    run_limits,
                    &mut on_this_thread,
                );
                // The handle can hold either a live run or its finished basis.
                self.unjoined_bytes -= share;
                outcome = match input.limits.stop() {
                    Some(stop) => Err(stop),
                    None => self.advance_prime(input, primes[offset], result),
                };
                if self.unjoined_bytes != 0
                    && matches!(
                        outcome,
                        Err(RunError::Compute(ComputeError::MemoryLimitExceeded))
                    )
                {
                    // Rebuild from the recorded votes. Folding the last
                    // prime twice would invalidate the CRT modulus.
                    self.accumulator = None;
                    retry_consume = true;
                }
            }
            if matches!(outcome, Ok(Progress::Continue))
                && let Some(stop) = input.limits.stop()
            {
                outcome = Err(stop);
            }
            flag.store(true, Ordering::Relaxed);
        });
        self.unjoined_bytes = 0;
        self.plan = plan;
        if retry_consume {
            outcome = self.consume_recorded(input);
        }
        let started = spawned.saturating_add(usize::from(on_this_thread));
        (outcome, started)
    }

    fn next_primes(&mut self, input: &Input) -> Result<Vec<Prime>, RunError> {
        // A speculative prime must at least fit its images and cache slot.
        // A serial retry can reclaim the accumulator if even one cannot fit.
        let width = self.residual(input).map_or(input.concurrency, |room| {
            let floor = input.image_bytes.saturating_add(size_of::<Prime>());
            (room / floor).clamp(1, input.concurrency)
        });
        let mut primes = Vec::with_capacity(width);
        for offset in 0..width {
            let next = self.sequence.at(
                self.retained.len() + offset,
                |value| usable(value, &input.cleared),
                &input.limits,
            )?;
            let Some(prime) = next else {
                break;
            };
            primes.push(prime);
        }
        Ok(primes)
    }

    fn advance_prime(
        &mut self,
        input: &Input,
        prime: Prime,
        result: Result<Vec<Polynomial<PrimeField>>, RunError>,
    ) -> Result<Progress, RunError> {
        match result {
            Ok(basis) => self.consume(input, prime, basis),
            Err(RunError::Compute(ComputeError::MemoryLimitExceeded)) => {
                Ok(Progress::RetryAlone(prime))
            }
            Err(error) => Err(error),
        }
    }

    /// Fold one completed run into the state and report what follows.
    fn consume(
        &mut self,
        input: &Input,
        prime: Prime,
        basis: Vec<Polynomial<PrimeField>>,
    ) -> Result<Progress, RunError> {
        self.record_run(prime, basis);
        self.consume_recorded(input)
    }

    fn consume_recorded(&mut self, input: &Input) -> Result<Progress, RunError> {
        if let Some(stop) = input.limits.stop() {
            return Err(stop);
        }
        if input
            .limits
            .memory
            .is_some_and(|cap| self.held(input) > cap)
        {
            return Err(RunError::Compute(ComputeError::MemoryLimitExceeded));
        }
        if !self.fold_run(input)? {
            return Ok(Progress::Continue);
        }
        let accumulator = self
            .accumulator
            .as_ref()
            .expect("a folded run holds an accumulator");
        if accumulator.folded() < 2 {
            return Ok(Progress::Continue);
        }

        self.update_candidate(input)?;
        Ok(self.candidate_progress(input.stop))
    }

    fn candidate_progress(&self, stop: RationalStop) -> Progress {
        match &self.candidate {
            Some(c) if !c.rejected && c.confirmations >= confirmations(stop) => Progress::Ready,
            _ => Progress::Continue,
        }
    }

    fn update_candidate(&mut self, input: &Input) -> Result<(), RunError> {
        let last = self.retained.last().expect("the run was recorded");
        if let Some(candidate) = &mut self.candidate
            && candidate.agrees(last, &input.limits)?
        {
            candidate.confirmations += 1;
            return Ok(());
        }
        let Some(basis) = self.lift_candidate(input)? else {
            self.candidate = None;
            return Ok(());
        };
        if let Some(candidate) = &mut self.candidate
            && candidate.basis == basis
        {
            candidate.confirmations += 1;
        } else {
            self.candidate = Some(Candidate {
                basis,
                confirmations: 0,
                rejected: false,
            });
        }
        Ok(())
    }

    fn record_run(&mut self, prime: Prime, basis: Vec<Polynomial<PrimeField>>) {
        let category = basis
            .iter()
            .map(|element| {
                element
                    .lm()
                    .cloned()
                    .expect("a basis element is not the zero polynomial")
            })
            .collect::<Vec<_>>();
        let ring_bytes = basis.first().map_or(0, |f| {
            PolynomialRing::<PrimeField>::allocation_bytes(f.ring().variables())
        });
        let bytes = polynomial_bytes(&basis, basis.capacity()).saturating_add(ring_bytes);
        self.retained.push(Run {
            prime: prime.value,
            skipped_before: prime.skipped_before,
            basis,
            bytes,
        });
        *self.counts.entry(category).or_insert(0) += 1;
    }

    fn fold_run(&mut self, input: &Input) -> Result<bool, RunError> {
        let prevalent = self.prevalent();
        if self.prevalent.as_deref() != Some(prevalent) {
            self.prevalent = Some(prevalent.to_vec());
            self.accumulator = None;
            self.candidate = None;
            self.rebuild(input)?;
            return Ok(true);
        }
        let last = self.retained.last().expect("the run was recorded");
        if !last.belongs_to(prevalent) {
            return Ok(false);
        }
        if let Some(mut accumulator) = self.accumulator.take() {
            accumulator.fold(&last.basis, last.prime, &self.fold_limits(input))?;
            self.accumulator = Some(accumulator);
        } else {
            self.rebuild(input)?;
        }
        Ok(true)
    }

    /// The category with the most runs.
    ///
    /// A tie goes to the lexicographically smallest list of leading
    /// monomials, which makes the choice deterministic and nothing more.
    fn prevalent(&self) -> &[Monomial] {
        let mut best: Option<(&Vec<Monomial>, usize)> = None;
        for (category, &count) in &self.counts {
            match best {
                Some((_, held)) if held >= count => {}
                _ => best = Some((category, count)),
            }
        }
        best.expect("a consumed run holds a category").0
    }

    /// Build the accumulator again from the retained runs of the prevalent
    /// category, in prime order.
    fn rebuild(&mut self, input: &Input) -> Result<(), RunError> {
        let prevalent = self
            .prevalent
            .as_deref()
            .expect("a rebuild follows a prevalent category");
        let limits = self.fold_limits(input);
        let mut accumulator = Accumulator::new(prevalent.len(), &limits)?;
        for run in &self.retained {
            if run.belongs_to(prevalent) {
                accumulator.fold(&run.basis, run.prime, &limits)?;
            }
        }
        self.accumulator = Some(accumulator);
        Ok(())
    }

    fn fold_limits(&self, input: &Input) -> ComputeLimits {
        // The fold charges the whole accumulator, including its old rows.
        debug_assert!(self.accumulator.is_none());
        ComputeLimits {
            memory: self.residual(input),
            ..input.limits.clone()
        }
    }

    /// Lift every residue of the accumulator, or report that one of them
    /// does not lift.
    fn lift_candidate(
        &self,
        input: &Input,
    ) -> Result<Option<Vec<Polynomial<Rationals>>>, RunError> {
        let accumulator = self
            .accumulator
            .as_ref()
            .expect("a lift follows a folded run");
        let residual = self.residual(input);
        let nvars = input.ring.nvars();
        let mut scratch = accumulator
            .len()
            .saturating_mul(size_of::<Polynomial<Rationals>>())
            .saturating_add(reconstruct::scratch_bytes(accumulator.modulus()));
        check_space(residual, scratch)?;
        let bounds = reconstruct::Bounds::new(accumulator.modulus());
        let mut basis = Vec::with_capacity(accumulator.len());
        for index in 0..accumulator.len() {
            let residues = accumulator.residues(index);
            scratch =
                scratch.saturating_add(residues.len().saturating_mul(size_of::<Term<Rationals>>()));
            check_space(residual, scratch)?;
            let mut terms = Vec::with_capacity(residues.len());
            for (mono, residue) in residues {
                let Some(coeff) = reconstruct::reconstruct(residue, &bounds, &input.limits)? else {
                    return Ok(None);
                };
                // Every stored monomial has a nonzero residue at some prime.
                debug_assert!(!coeff.is_zero());
                scratch = scratch
                    .saturating_add(heap_exps_bytes(nvars))
                    .saturating_add(limb_bytes(coeff.numer()))
                    .saturating_add(limb_bytes(coeff.denom()));
                check_space(residual, scratch)?;
                terms.push(Term {
                    coeff,
                    mono: mono.clone(),
                });
            }
            basis.push(Polynomial::from_sorted_terms(input.ring.clone(), terms));
        }
        Ok(Some(basis))
    }

    /// The bytes the run may still hold, or `None` under no memory limit.
    fn residual(&self, input: &Input) -> Option<usize> {
        input
            .limits
            .memory
            .map(|limit| limit.saturating_sub(self.held(input)))
    }

    /// The bytes the driver holds.
    ///
    /// The count covers everything the driver keeps for the whole run: the
    /// rational generators, the cleared integer generators, every retained
    /// modular basis, the category table, the primes the
    /// sequence found, the accumulator, and the held candidate. It also
    /// reserves the shares of unjoined prime runs during a wave.
    fn held(&self, input: &Input) -> usize {
        let nvars = input.ring.nvars();
        let start = input
            .cleared_bytes
            .saturating_add(input.generators_bytes)
            .saturating_add(self.retained.capacity().saturating_mul(size_of::<Run>()))
            .saturating_add(
                self.prevalent
                    .as_ref()
                    .map_or(0, |k| category_bytes(k, nvars)),
            );
        let retained = self
            .retained
            .iter()
            .fold(start, |bytes, run| bytes.saturating_add(run.bytes));
        let counts = self.counts.keys().fold(0usize, |bytes, category| {
            bytes
                .saturating_add(size_of::<(Vec<Monomial>, usize)>())
                .saturating_add(category_bytes(category, nvars))
        });
        let accumulator = self
            .accumulator
            .as_ref()
            .map_or(0, |accumulator| accumulator.heap_bytes(nvars));

        retained
            .saturating_add(counts)
            .saturating_add(self.sequence.heap_bytes())
            .saturating_add(accumulator)
            .saturating_add(self.candidate_bytes())
            .saturating_add(self.unjoined_bytes)
    }

    fn candidate_bytes(&self) -> usize {
        self.candidate
            .as_ref()
            .map_or(0, |c| polynomial_bytes(&c.basis, c.basis.capacity()))
    }

    /// The record of the run so far.
    fn lift(&self, established: Established) -> ModularLift {
        let folded = self.accumulator.as_ref().map_or(0, Accumulator::folded);
        ModularLift {
            primes_consumed: self.retained.len(),
            primes_skipped: self.retained.last().map_or(0, |run| run.skipped_before),
            primes_folded: folded,
            primes_discarded: self.retained.len() - folded,
            confirming_primes: self.candidate.as_ref().map_or(0, |c| c.confirmations),
            modulus_bits: self
                .accumulator
                .as_ref()
                .map_or(0, |accumulator| accumulator.modulus().bits()),
            established,
        }
    }
}

fn check_space(limit: Option<usize>, bytes: usize) -> Result<(), RunError> {
    if limit.is_some_and(|cap| bytes > cap) {
        return Err(RunError::Compute(ComputeError::MemoryLimitExceeded));
    }
    Ok(())
}

fn confirmations(stop: RationalStop) -> usize {
    match stop {
        RationalStop::Unchanged { extra } | RationalStop::ContainsInput { extra } => extra.get(),
    }
}

fn join_run(
    handle: Option<thread::ScopedJoinHandle<'_, Result<Vec<Polynomial<PrimeField>>, RunError>>>,
    input: &Input,
    prime: u64,
    limits: &ComputeLimits,
    on_this_thread: &mut bool,
) -> Result<Vec<Polynomial<PrimeField>>, RunError> {
    match handle {
        Some(handle) => handle
            .join()
            .unwrap_or_else(|payload| std::panic::resume_unwind(payload)),
        None => {
            *on_this_thread = true;
            run_one(input, prime, limits, Layout::Cold)
        }
    }
}

/// The bytes one category holds.
fn category_bytes(category: &[Monomial], nvars: usize) -> usize {
    category
        .len()
        .saturating_mul(size_of::<Monomial>().saturating_add(heap_exps_bytes(nvars)))
}

enum Layout<'a> {
    Learn(&'a mut Option<f4::Plan>),
    Apply(&'a f4::Plan),
    Cold,
}

/// Compute the basis of the images of the generators modulo `prime`.
fn run_one(
    input: &Input,
    prime: u64,
    limits: &ComputeLimits,
    layout: Layout,
) -> Result<Vec<Polynomial<PrimeField>>, RunError> {
    let local = limits
        .after_reserving(input.image_bytes)
        .ok_or(RunError::Compute(ComputeError::MemoryLimitExceeded))?;
    let limits = &local;
    let ring = PolynomialRing::prime_field(prime, input.ring.variables())
        .expect("a prime of the sequence is a ring modulus");
    let (generators, full_support) = ClearedPolynomial::images(&input.cleared, &ring, limits)?;
    if full_support && input.backend == Backend::F4 && limits.memory.is_none() {
        match layout {
            Layout::Learn(slot) => {
                let (basis, plan) = f4::learn(&ring, &generators, limits)?;
                *slot = Some(plan);
                return Ok(basis);
            }
            Layout::Apply(plan) => return f4::apply(&ring, &generators, limits, plan),
            Layout::Cold => (),
        }
    }
    let options = ComputeOptions::new().backend(input.backend);
    compute::groebner_basis_with_limits(&ring, &generators, &options, limits)
}

/// Report whether the driver runs `prime`.
///
/// A prime that divides the leading coefficient of a cleared generator is
/// skipped before any run starts, because the image of that generator
/// leads on another monomial.
pub(crate) fn usable(prime: u64, cleared: &[ClearedPolynomial]) -> bool {
    cleared.iter().all(|f| match f.leading_coefficient() {
        Some(coeff) => residue(coeff, prime) != 0,
        None => true,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_vanishing_tail_neither_records_nor_reuses_a_layout() {
        let ring = PolynomialRing::rationals(["x", "y"]).unwrap();
        let generators = [
            ring.parse_polynomial("x^2 + 5*y").unwrap(),
            ring.parse_polynomial("x*y + 1").unwrap(),
        ];
        let options = RationalOptions::new().compute(ComputeOptions::new().threads(1));
        let limits = ComputeLimits::of(&options.compute);
        let input = Input::new(&ring, &generators, &options, &limits).unwrap();
        let mut plan = None;
        let cold = run_one(&input, 5, &limits, Layout::Learn(&mut plan)).unwrap();
        assert!(plan.is_none());
        run_one(&input, 7, &limits, Layout::Learn(&mut plan)).unwrap();
        let retried = run_one(&input, 5, &limits, Layout::Apply(&plan.unwrap())).unwrap();
        assert_eq!(retried, cold);
    }

    #[test]
    fn a_category_that_regains_the_lead_reuses_all_its_votes() {
        let mut sequence = Sequence::new();
        let mut next = || {
            sequence
                .next_prime(&ComputeLimits::default())
                .unwrap()
                .unwrap()
        };
        let [_, _, p, q] = std::array::from_fn(|_| next());
        let ring = PolynomialRing::rationals(["x", "y"]).unwrap();
        // At p and q the generators coincide. That category wins the tie
        // after four runs. The fifth restores the original category.
        let generators = [
            ring.parse_polynomial("x + y").unwrap(),
            ring.parse_polynomial(&format!("x + {}*y", p * q + 1))
                .unwrap(),
        ];
        let options = RationalOptions::new().compute(ComputeOptions::new().threads(1));
        let result = groebner_basis(&ring, &generators, &options).unwrap();
        assert_eq!(result.lift.primes_consumed, 7);
        assert_eq!(result.lift.primes_folded, 5);
        assert_eq!(result.lift.primes_discarded, 2);
        assert_eq!(
            result.basis,
            [ring.generator(0).unwrap(), ring.generator(1).unwrap()]
        );
    }

    #[test]
    fn a_fold_retries_with_the_shares_released() {
        let ring = PolynomialRing::rationals(["x"]).unwrap();
        let generators = [ring.parse_polynomial("x - 1").unwrap()];
        let options = RationalOptions::new().compute(
            ComputeOptions::new()
                .backend(Backend::Classic)
                .threads(2)
                .memory_limit(usize::MAX),
        );
        let limits = ComputeLimits::of(&options.compute);
        let mut input = Input::new(&ring, &generators, &options, &limits).unwrap();
        let mut probe = State::new();
        let primes = probe.next_primes(&input).unwrap();
        let start = probe.held(&input);
        let basis = run_one(&input, primes[0].value, &limits, Layout::Cold).unwrap();
        probe.consume(&input, primes[0], basis).unwrap();

        let share = probe.held(&input) - start - 1;
        let worker_limits = ComputeLimits {
            memory: Some(share),
            ..limits
        };
        run_one(&input, primes[0].value, &worker_limits, Layout::Cold).unwrap();
        input.limits.memory = Some(start + 2 * share);

        let mut state = State::new();
        assert!(matches!(state.wave(&input).unwrap(), Progress::Continue));
        assert_eq!(state.retained.len(), 1);
        assert_eq!(state.accumulator.unwrap().folded(), 1);
        assert_eq!(state.unjoined_bytes, 0);
    }

    fn rational_candidate(text: &str) -> Candidate {
        let ring = PolynomialRing::rationals(["x", "y"]).expect("the variables are valid");
        Candidate {
            basis: vec![ring.parse_polynomial(text).expect("the polynomial parses")],
            confirmations: 0,
            rejected: false,
        }
    }

    fn prime_run(prime: u64, text: &str) -> Run {
        let ring = PolynomialRing::prime_field(prime, ["x", "y"]).expect("the modulus is prime");
        let basis = vec![ring.parse_polynomial(text).expect("the polynomial parses")];
        Run {
            prime,
            skipped_before: 0,
            bytes: 0,
            basis,
        }
    }

    #[test]
    fn agreement_accepts_a_reduced_fraction_at_a_new_prime() {
        let candidate = rational_candidate("x - 1/2");
        let run = prime_run(7, "x - 4");
        assert!(
            candidate
                .agrees(&run, &ComputeLimits::default())
                .expect("the check is not limited")
        );
    }

    #[test]
    fn agreement_rejects_a_term_that_drops_at_a_new_prime() {
        let candidate = rational_candidate("x + 7*y");
        let run = prime_run(7, "x");
        assert!(
            !candidate
                .agrees(&run, &ComputeLimits::default())
                .expect("the check is not limited")
        );
    }

    #[test]
    fn agreement_rejects_a_denominator_that_is_not_a_unit() {
        let candidate = rational_candidate("x + 1/7*y");
        let run = prime_run(7, "x + y");
        assert!(
            !candidate
                .agrees(&run, &ComputeLimits::default())
                .expect("the check is not limited")
        );
    }

    #[test]
    fn a_rejected_candidate_recovers_from_the_retained_runs() {
        let ring = PolynomialRing::rationals(["x"]).unwrap();
        let generators = [ring.parse_polynomial("x - 1").unwrap()];
        let options = RationalOptions::new()
            .compute(ComputeOptions::new().threads(1))
            .stop(RationalStop::ContainsInput {
                extra: std::num::NonZeroUsize::MIN,
            });
        let limits = ComputeLimits::of(&options.compute);
        let input = Input::new(&ring, &generators, &options, &limits).unwrap();
        let mut state = State::new();
        state.wave(&input).unwrap();
        state.wave(&input).unwrap();
        assert!(matches!(state.wave(&input).unwrap(), Progress::Ready));

        // T1 must reject (x) for the input (x - 1).
        state.candidate.as_mut().unwrap().basis[0] = ring.parse_polynomial("x").unwrap();
        assert!(state.finish(&input).unwrap().is_none());
        assert!(state.candidate.as_ref().unwrap().rejected);
        assert!(state.accumulator.is_none());

        state.wave(&input).unwrap();
        let accumulator = state.accumulator.as_ref().unwrap();
        assert_eq!(accumulator.folded(), state.retained.len());
        assert_eq!(state.candidate.as_ref().unwrap().basis, generators);
        assert!(!state.candidate.as_ref().unwrap().rejected);
    }

    #[test]
    fn reused_candidates_match_full_reconstruction() {
        let ring = PolynomialRing::rationals(["x"]).expect("the variable is valid");
        let generators = vec![
            ring.parse_polynomial("x - 1/2")
                .expect("the polynomial parses"),
        ];
        let options = RationalOptions::new()
            .compute(ComputeOptions::new().backend(Backend::Classic).threads(1));
        let limits = ComputeLimits::of(&options.compute);
        let input = Input::new(&ring, &generators, &options, &limits).expect("the input fits");
        let mut state = State::new();

        for index in 0..4 {
            let prime = state
                .next_primes(&input)
                .expect("the prime search is not limited")
                .pop()
                .expect("the sequence has four primes");
            let basis = run_one(&input, prime.value, &input.limits, Layout::Cold)
                .expect("the run succeeds");
            state
                .consume(&input, prime, basis)
                .expect("the state accepts the run");
            if index >= 1 {
                let candidate = state.candidate.as_ref().expect("two runs produce a lift");
                let reconstructed = state
                    .lift_candidate(&input)
                    .expect("reconstruction is not limited")
                    .expect("the candidate lifts");
                assert_eq!(&candidate.basis, &reconstructed);
                assert_eq!(candidate.confirmations, index - 1);
            }
        }
        assert_eq!(state.lift(Established::Unchanged).confirming_primes, 2);
    }
}
