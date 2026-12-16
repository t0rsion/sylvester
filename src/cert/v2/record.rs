//! The recorder that turns the engine's reports into certificate nodes.
//!
//! The engine reports one row at a time through
//! [`crate::compute::f4::trace::Trace`]. This module lowers a row into the
//! nodes of `docs/certificate-v2.md` section 9.3 and keeps the two maps
//! that section names: batch row to node, and global basis index to node.
//!
//! The recorder never stops the engine. It latches the first fault it
//! meets and records nothing after it, and [`Recorder::finish`] reports
//! the fault to the writer, which then writes no bytes.

use crate::certificate::{CertifyError, TraceFault};
use crate::compute::f4::trace::{BatchRows, Insertion, Returned, RowId, Trace};
use crate::compute::{ComputeError, ComputeLimits};
use crate::poly::{Exps, Monomial, Polynomial};
use crate::ring::PolynomialRing;
use crate::ring::field::{Felt, mul_residue};

use super::WriterBudget;

/// One node of the operation DAG (contract section 4.6).
///
/// A source is the recording index of an earlier node, so every reference
/// points backward.
pub(super) enum Node {
    /// The input polynomial at this index.
    Input {
        /// The index in the caller's list.
        index: u32,
    },
    /// The monomial multiple of one node.
    Mul {
        /// The node the monomial multiplies.
        src: u32,
        /// The multiplier, which is not the identity monomial.
        mono: Monomial,
    },
    /// The scalar multiple of one node.
    Scale {
        /// The node the scalar multiplies.
        src: u32,
        /// The scalar, which is at least 2.
        scalar: u64,
    },
    /// The sum of at least two scaled nodes, sorted by node.
    Comb {
        /// The steps, by strictly increasing node.
        steps: Vec<(u32, u64)>,
    },
}

impl Node {
    /// Call `f` on every node this node reads.
    pub(super) fn sources(&self, mut f: impl FnMut(u32)) {
        match self {
            Node::Input { .. } => {}
            Node::Mul { src, .. } | Node::Scale { src, .. } => f(*src),
            Node::Comb { steps } => {
                for &(src, _) in steps {
                    f(src);
                }
            }
        }
    }
}

/// What one recorded run gives the writer.
pub(super) struct Recording {
    /// The nodes, in recording order.
    pub(super) nodes: Vec<Node>,
    /// The node of each element of the basis the run returned, in return
    /// order.
    pub(super) basis: Vec<u32>,
}

/// The recorder of one F4 run.
///
/// Build it before the run, hand it to the engine, and call
/// [`Recorder::finish`] after the run.
pub(crate) struct Recorder<'a> {
    modulus: u64,
    nvars: usize,
    input: &'a [Polynomial],
    nodes: Vec<Node>,
    /// The node of the monic form of each generator.
    monic: Vec<Option<u32>>,
    /// The node of each global basis index.
    basis: Vec<Option<u32>>,
    /// The node of each pivot slot of the current batch.
    pivots: Vec<Option<u32>>,
    /// The node of each lower slot of the current batch.
    lower: Vec<Option<u32>>,
    /// The summands of the row the kernel is reducing.
    summands: Vec<(u32, u64)>,
    /// The row the kernel is reducing.
    row: Option<RowId>,
    /// The normalization scalar of that row.
    normalizer: u64,
    returned: Vec<u32>,
    fault: Option<CertifyError>,
    budget: WriterBudget,
}

/// The bytes one recorded node costs the budget.
///
/// A `Comb` step costs its own slot on top.
const NODE_BYTES: usize = size_of::<Node>();

/// The bytes one `Comb` step costs the budget.
const STEP_BYTES: usize = size_of::<(u32, u64)>();

impl<'a> Recorder<'a> {
    /// A recorder for one run over `input`.
    ///
    /// `limits` is what the run holds to. The deadline, the memory limit,
    /// and the cancellation flag cover the nodes the recorder keeps, as
    /// they cover the engine.
    pub(crate) fn new(
        ring: &PolynomialRing,
        input: &'a [Polynomial],
        limits: &ComputeLimits,
    ) -> Self {
        let modulus = ring.modulus();
        let mut recorder = Recorder {
            modulus,
            nvars: ring.nvars(),
            input,
            nodes: Vec::new(),
            monic: Vec::new(),
            basis: Vec::new(),
            pivots: Vec::new(),
            lower: Vec::new(),
            summands: Vec::new(),
            row: None,
            normalizer: 1,
            returned: Vec::new(),
            fault: None,
            budget: WriterBudget::new(limits, ring.nvars()),
        };
        recorder.seed();
        recorder
    }

    /// The recording, or the first fault the recorder met.
    ///
    /// The budget comes back with it, because the writer charges the rest
    /// of its work to the same budget.
    pub(super) fn finish(self) -> Result<(Recording, WriterBudget), CertifyError> {
        if let Some(fault) = self.fault {
            return Err(fault);
        }
        let recording = Recording {
            nodes: self.nodes,
            basis: self.returned,
        };
        Ok((recording, self.budget))
    }

    fn seed(&mut self) {
        if let Err(error) = self.budget.hold_polys(self.input) {
            self.stop(error);
            return;
        }
        for index in 0..self.input.len() {
            if self.stopped() {
                return;
            }
            self.push(Node::Input {
                index: index as u32,
            });
        }
    }

    /// Drop every node and map, then record from the start.
    fn reset(&mut self) {
        self.budget.release_bytes(self.budget.held());
        self.nodes.clear();
        self.monic.clear();
        self.basis.clear();
        self.pivots.clear();
        self.lower.clear();
        self.summands.clear();
        self.row = None;
        self.normalizer = 1;
        self.returned.clear();
        self.seed();
    }

    /// Append one node and return its recording index.
    fn push(&mut self, node: Node) -> u32 {
        let steps = match &node {
            Node::Comb { steps } => steps.len(),
            _ => 0,
        };
        let bytes = NODE_BYTES + steps * STEP_BYTES;
        if let Err(error) = self.budget.hold_bytes(bytes) {
            self.stop(error);
        }
        let index = self.nodes.len() as u32;
        self.nodes.push(node);
        index
    }

    /// Latch the first fault and record nothing after it.
    fn stop(&mut self, fault: CertifyError) {
        if self.fault.is_none() {
            self.fault = Some(fault);
        }
    }

    fn stopped(&self) -> bool {
        self.fault.is_some()
    }

    /// The node bound to `slot` of `map`.
    fn bound(map: &[Option<u32>], slot: u32) -> Option<u32> {
        map.get(slot as usize).copied().flatten()
    }

    /// Bind `slot` of `map` to `node`, growing the map.
    fn bind(map: &mut Vec<Option<u32>>, slot: u32, node: u32) {
        let slot = slot as usize;
        if map.len() <= slot {
            map.resize(slot + 1, None);
        }
        map[slot] = Some(node);
    }

    /// The monomial of one reported multiplier, or `None` for the
    /// identity.
    fn multiplier(&mut self, exps: &[u32]) -> Option<Monomial> {
        if exps.iter().all(|&exp| exp == 0) {
            return None;
        }
        let mut out: Exps = Exps::with_capacity(exps.len());
        for &exp in exps {
            match u16::try_from(exp) {
                Ok(exp) => out.push(exp),
                Err(_) => {
                    self.stop(CertifyError::Engine(ComputeError::ExponentLimit {
                        limit: crate::compute::DEGREE_LIMIT,
                    }));
                    return None;
                }
            }
        }
        Some(Monomial::from_exps(out))
    }

    /// Merge, scale, and sort the summands of the row (contract section
    /// 9.3, steps 3 to 5).
    fn lower_row(&mut self) -> Vec<(u32, u64)> {
        self.summands.sort_by_key(|&(node, _)| node);
        let mut merged: Vec<(u32, u64)> = Vec::with_capacity(self.summands.len());
        for &(node, scalar) in &self.summands {
            match merged.last_mut() {
                Some(last) if last.0 == node => {
                    last.1 = (last.1 + scalar) % self.modulus;
                    if last.1 == 0 {
                        merged.pop();
                    }
                }
                _ => merged.push((node, scalar)),
            }
        }
        if self.normalizer != 1 {
            for step in &mut merged {
                step.1 = mul_residue(step.1, self.normalizer, self.modulus);
            }
        }
        merged
    }
}

impl Trace for Recorder<'_> {
    const RECORDS: bool = true;

    fn held_bytes(&self) -> usize {
        self.budget.held()
    }

    fn restart(&mut self) {
        if self.stopped() {
            return;
        }
        self.reset();
    }

    fn seeded(&mut self, sources: &[u32]) {
        if self.stopped() {
            return;
        }
        // Emit scales in input order, then bind them in insertion order
        // (contract sections 9.1 and 9.2).
        self.monic.resize(self.input.len(), None);
        for &index in sources {
            self.monic[index as usize] = Some(index);
        }
        for (index, poly) in self.input.iter().enumerate() {
            let Some(src) = self.monic[index] else {
                continue;
            };
            let lc = poly.lc().expect("a seed generator is nonzero");
            if *lc != Felt::one() {
                let scalar = lc.inv(self.modulus).value();
                let node = self.push(Node::Scale { src, scalar });
                self.monic[index] = Some(node);
            }
            if self.stopped() {
                return;
            }
        }
        self.basis
            .extend(sources.iter().map(|&index| self.monic[index as usize]));
    }

    fn rows(&mut self, rows: &BatchRows<'_>) {
        if self.stopped() {
            return;
        }
        if let Err(error) = self.budget.check_stop() {
            self.stop(error);
            return;
        }
        debug_assert_eq!(
            rows.nvars, self.nvars,
            "the report holds one exponent per variable"
        );
        self.pivots.clear();
        self.lower.clear();
        for (index, row) in rows.rows.iter().enumerate() {
            let Some(src) = Recorder::bound(&self.basis, row.source) else {
                self.stop(TraceFault::UnboundBasis.into());
                return;
            };
            let node = match self.multiplier(rows.mult(index)) {
                Some(mono) => self.push(Node::Mul { src, mono }),
                None if self.stopped() => return,
                None => src,
            };
            match row.place {
                RowId::Pivot(slot) => Recorder::bind(&mut self.pivots, slot, node),
                RowId::Lower(slot) => Recorder::bind(&mut self.lower, slot, node),
            }
        }
    }

    fn pivots_sorted(&mut self, npiv: u32, order: &[u32]) {
        if self.stopped() {
            return;
        }
        let mut sorted: Vec<Option<u32>> = Vec::with_capacity(order.len());
        for &from in order {
            sorted.push(self.pivots.get(from as usize).copied().flatten());
        }
        self.pivots.truncate(npiv as usize);
        self.pivots.append(&mut sorted);
    }

    fn inserted(&mut self, entries: &[Insertion]) {
        if self.stopped() {
            return;
        }
        for entry in entries {
            let Some(index) = entry.basis else { continue };
            let Some(node) = Recorder::bound(&self.pivots, entry.pivot) else {
                self.stop(TraceFault::UnboundRow.into());
                return;
            };
            Recorder::bind(&mut self.basis, index, node);
        }
    }

    fn returned(&mut self, entries: &[Returned]) {
        if self.stopped() {
            return;
        }
        self.returned.clear();
        for entry in entries {
            let node = match *entry {
                Returned::Pivot(slot) => Recorder::bound(&self.pivots, slot),
                Returned::Input(index) => Self::bound(&self.monic, index),
            };
            let Some(node) = node else {
                self.stop(TraceFault::UnboundBasis.into());
                return;
            };
            self.returned.push(node);
        }
    }

    fn start(&mut self, row: RowId) {
        if self.stopped() {
            return;
        }
        self.summands.clear();
        self.normalizer = 1;
        self.row = Some(row);
        let node = match row {
            RowId::Pivot(slot) => Recorder::bound(&self.pivots, slot),
            RowId::Lower(slot) => Recorder::bound(&self.lower, slot),
        };
        let Some(node) = node else {
            self.stop(TraceFault::UnboundRow.into());
            return;
        };
        self.summands.push((node, 1));
    }

    fn step(&mut self, pivot: u32, factor: u32) {
        if self.stopped() {
            return;
        }
        let Some(node) = Recorder::bound(&self.pivots, pivot) else {
            self.stop(TraceFault::UnboundRow.into());
            return;
        };
        self.summands.push((node, u64::from(factor)));
    }

    fn scale(&mut self, scalar: u32) {
        if self.stopped() {
            return;
        }
        self.normalizer = u64::from(scalar);
    }

    fn end(&mut self, installed: Option<u32>) {
        if self.stopped() {
            return;
        }
        let Some(row) = self.row.take() else { return };
        let Some(slot) = installed else {
            // A row can cancel to zero while its summands do not cancel
            // structurally. The kernel's report decides, so the node the
            // lowering would give is never written.
            return;
        };
        let merged = self.lower_row();
        let node = match merged.len() {
            0 => {
                self.stop(TraceFault::EmptyRow.into());
                return;
            }
            1 if merged[0].1 == 1 => merged[0].0,
            1 => self.push(Node::Scale {
                src: merged[0].0,
                scalar: merged[0].1,
            }),
            _ => self.push(Node::Comb { steps: merged }),
        };
        Recorder::bind(&mut self.pivots, slot, node);
        if let RowId::Lower(row) = row {
            Recorder::bind(&mut self.lower, row, node);
        }
    }
}
