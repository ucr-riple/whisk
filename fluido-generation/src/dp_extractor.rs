//! Dynamic-programming extractor: exact over every 1:1 mixing graph the e-graph contains.
//!
//! # Why the state is not an e-class
//!
//! The textbook DP gives each e-class one value, `best(c) = min over mix(a, b) of best(a) + best(b)
//! + mix`. Optimal substructure does not hold for it. A mix run yields two droplets, so what a
//! sub-design costs depends on which spare droplets the rest of the design leaves over, and on who
//! takes its own spare one: 1/2 and 1/4 = mix(1/2, 0) cost one reactant each alone and one together.
//! The best design can even contain a sub-design that is not the best for its own concentration
//! (5/32 inside 84/256), so no amount of care in adding up per-class values repairs it.
//!
//! # The state that works
//!
//! Build the design backwards and let the state be the multiset of droplets still owed. It starts
//! as the targets. One step undoes one physical mix run: pick an owed concentration c and a split
//! c = mix(a, b); the run settles up to two owed droplets of c and owes one a and one b. Droplets
//! of an input concentration are dispensed on the spot, so they are paid for and never owed. The
//! design is finished when nothing is owed.
//!
//! What remains to be paid depends only on what is owed, not on how it came to be owed, so
//!
//! ```text
//! best(owed) = 0                                                        if nothing is owed
//! best(owed) = min over c in owed, c = mix(a, b) of
//!                  one mix + dispenses among a, b
//!                  + best(owed - min(2, count of c) * c + a + b)        otherwise
//! ```
//!
//! holds exactly, reuse included: a spare droplet is an owed c whose run settles a second one.
//! - Every mixing graph is covered: undo its runs consumers first. When a run is undone everything
//!   that uses its droplets has been undone, so those droplets are owed. (If it served one use
//!   while another c is owed, settling both only leaves less to pay for.)
//! - Every sequence of steps is a mixing graph: replayed forwards, each run finds its inputs.
//!
//! The same recurrence covers several targets, and two runs of one concentration may use different
//! recipes, which `GreedyDAGExtractor` (one e-node per e-class) cannot express.
//!
//! # Evaluating it
//!
//! There are far too many multisets to tabulate, so `Table::can_build` answers "can this be built
//! with at most m mixes and r reactant droplets?" top-down, with lower bounds on both and a memo of
//! the (m, r) budgets each multiset is known to fail. `DpExtractor::solve` asks it with growing
//! budgets. This takes exponentially many states in the worst case; past `state_limit` the search
//! stops and the design is returned as unproven.

use egg::{Id, Language, RecExpr};
use std::collections::{HashMap, HashSet};

use crate::{ArithmeticAnalysis, ArithmeticAnalysisPayload, MixLang};
use fluido_types::{cost::CostConfig, fluid::Concentration};

type EGraph = egg::EGraph<MixLang, ArithmeticAnalysis>;

/// Index of a concentration in `Space`.
type Conc = u16;

/// Concentrations and the 1:1 splits available for each, read off an e-graph.
struct Space {
    /// Numerator of each concentration over `one`.
    value: Vec<i64>,
    one: i64,
    /// Whether the concentration is an input, which is dispensed and never mixed.
    is_input: Vec<bool>,
    /// The pairs (a, b), a < b, that mix to each concentration and can themselves be built.
    splits: Vec<Vec<(Conc, Conc)>>,
    /// Binary digits each concentration needs after the point: 3/8 has 3.
    level: Vec<u32>,
    /// The highest level among the inputs.
    input_level: u32,
    /// The highest input concentration below the pure reactant.
    strongest_diluent: i64,
    has_reactant: bool,
}

impl Space {
    /// `splits[i]` lists pairs of indices into `value`. Splits that use a concentration no design
    /// can reach from the inputs are dropped, so a concentration with no splits left that is not
    /// an input cannot be built.
    fn new(value: Vec<i64>, one: i64, is_input: Vec<bool>, mut splits: Vec<Vec<(Conc, Conc)>>) -> Self {
        let mut buildable = is_input.clone();
        loop {
            let mut changed = false;
            for c in 0..value.len() {
                if !buildable[c]
                    && splits[c].iter().any(|&(a, b)| buildable[a as usize] && buildable[b as usize])
                {
                    buildable[c] = true;
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }
        for (c, pairs) in splits.iter_mut().enumerate() {
            pairs.retain(|&(a, b)| {
                // mix(c, c) = c only adds a run.
                a as usize != c && buildable[a as usize] && buildable[b as usize]
            });
            for pair in pairs.iter_mut() {
                *pair = (pair.0.min(pair.1), pair.0.max(pair.1));
            }
            pairs.sort_unstable();
            pairs.dedup();
        }
        let digits = one.trailing_zeros();
        let level: Vec<u32> =
            value.iter().map(|&v| digits.saturating_sub(v.trailing_zeros())).collect();
        let inputs = || (0..value.len()).filter(|&c| is_input[c]);
        let input_level = inputs().map(|c| level[c]).max().unwrap_or(0);
        let strongest_diluent =
            inputs().map(|c| value[c]).filter(|&v| v != one).max().unwrap_or(0);
        let has_reactant = inputs().any(|c| value[c] == one);
        Self { value, one, is_input, splits, level, input_level, strongest_diluent, has_reactant }
    }

    fn from_egraph(egraph: &EGraph, input_space: &HashSet<Concentration>) -> (Self, HashMap<Id, Conc>) {
        let one = Concentration::from(1.0).wrapped;
        let mut index = HashMap::new();
        let mut value = Vec::new();
        let mut is_input = Vec::new();
        for class in egraph.classes() {
            if let ArithmeticAnalysisPayload::Fluid(fluid) = &class.data {
                index.insert(class.id, value.len() as Conc);
                value.push(fluid.concentration().wrapped);
                is_input.push(input_space.contains(fluid.concentration()));
            }
        }
        let mut splits = vec![Vec::new(); value.len()];
        for (&class, &c) in &index {
            for node in &egraph[class].nodes {
                if let MixLang::Mix([a, b]) = node {
                    if let (Some(&a), Some(&b)) =
                        (index.get(&egraph.find(*a)), index.get(&egraph.find(*b)))
                    {
                        splits[c as usize].push((a, b));
                    }
                }
            }
        }
        (Self::new(value, one, is_input, splits), index)
    }

    fn buildable(&self, c: Conc) -> bool {
        self.is_input[c as usize] || !self.splits[c as usize].is_empty()
    }

    fn is_reactant(&self, c: Conc) -> bool {
        self.is_input[c as usize] && self.value[c as usize] == self.one
    }

    /// Adds one owed droplet of `c` to the sorted multiset, or dispenses it if it is an input.
    /// Returns the reactant droplets dispensed.
    fn owe(&self, owed: &mut Vec<Conc>, c: Conc) -> u32 {
        if self.is_input[c as usize] {
            return self.is_reactant(c) as u32;
        }
        let at = owed.partition_point(|&other| other < c);
        owed.insert(at, c);
        0
    }

    /// Fewest mix runs any design for `owed` needs: each owed concentration needs a run per two
    /// droplets, and averaging two values adds at most one binary digit, so below the finest owed
    /// concentration there is at least one run at every level down to the inputs'.
    fn min_mixes(&self, owed: &[Conc]) -> u32 {
        let (mut runs, mut levels, mut finest) = (0, 0u64, 0);
        for group in owed.chunk_by(|a, b| a == b) {
            runs += group.len().div_ceil(2) as u32;
            let level = self.level[group[0] as usize];
            levels |= 1 << level;
            finest = finest.max(level);
        }
        let needed: u64 = (self.input_level + 1..finest).map(|level| 1 << level).sum();
        runs + (needed & !levels).count_ones()
    }

    /// Fewest reactant droplets any design for `owed` needs. If a droplet of concentration c is
    /// a fraction f reactant and the rest is at most the strongest diluent d, then
    /// c <= f + (1 - f) d, and the fractions of all owed droplets come out of the dispensed ones.
    fn min_reactants(&self, owed: &[Conc]) -> u32 {
        if !self.has_reactant {
            return 0;
        }
        let d = self.strongest_diluent;
        let excess: i64 = owed.iter().map(|&c| (self.value[c as usize] - d).max(0)).sum();
        (excess as u64).div_ceil((self.one - d) as u64) as u32
    }

    /// The only concentration that has to be considered for undoing next, if the mix budget
    /// settles that. With no run to spare over `min_mixes`, a concentration at the finest owed
    /// level that is alone there can't come to be owed again: the split that owes it would owe
    /// another concentration at that level or a finer one (a + b = 2e has fewer digits than a), and
    /// that one needs a run the bound does not include. So every design undoes it once, and that
    /// can be done first.
    fn forced(&self, owed: &[Conc]) -> Option<Conc> {
        let finest = owed.iter().map(|&c| self.level[c as usize]).max()?;
        if finest <= self.input_level {
            return None;
        }
        let mut at_finest = owed.iter().copied().filter(|&c| self.level[c as usize] == finest);
        let first = at_finest.next()?;
        at_finest.all(|c| c == first).then_some(first)
    }
}

/// One physical mix run: `output` made from `inputs`.
#[derive(Clone, Copy, Debug)]
struct Run {
    output: Conc,
    inputs: (Conc, Conc),
}

/// Memo of the DP: for each multiset of owed droplets, the (mixes, reactants) budgets known to be
/// too small for it, keeping only the largest ones.
struct Table<'a> {
    space: &'a Space,
    failed: HashMap<Box<[Conc]>, Vec<(u32, u32)>>,
    /// States expanded so far, over all budgets.
    expanded: u64,
    state_limit: u64,
}

impl Table<'_> {
    fn out_of_states(&self) -> bool {
        self.expanded >= self.state_limit
    }

    /// Whether `owed` can be built with at most `mixes` runs and `reactants` reactant droplets. If
    /// so, the runs are appended to `runs`, last one first. A `false` is only a proof while
    /// `out_of_states` is false.
    fn can_build(&mut self, owed: &[Conc], mixes: u32, reactants: u32, runs: &mut Vec<Run>) -> bool {
        if owed.is_empty() {
            return true;
        }
        let space = self.space;
        let min_mixes = space.min_mixes(owed);
        if min_mixes > mixes || space.min_reactants(owed) > reactants {
            return false;
        }
        if let Some(failed) = self.failed.get(owed) {
            if failed.iter().any(|&(m, r)| mixes <= m && reactants <= r) {
                return false;
            }
        }
        if self.out_of_states() {
            return false;
        }
        self.expanded += 1;

        let forced = if min_mixes == mixes { space.forced(owed) } else { None };
        let mut next: Vec<(u32, u32, Run, Vec<Conc>)> = Vec::new();
        for group in owed.chunk_by(|a, b| a == b) {
            let output = group[0];
            if forced.map_or(false, |forced| forced != output) {
                continue;
            }
            let mut rest = owed.to_vec();
            let at = rest.partition_point(|&c| c < output);
            rest.drain(at..at + group.len().min(2));
            for &(a, b) in &space.splits[output as usize] {
                let mut after = rest.clone();
                let dispensed = space.owe(&mut after, a) + space.owe(&mut after, b);
                if dispensed > reactants {
                    continue;
                }
                let (m, r) = (space.min_mixes(&after), space.min_reactants(&after));
                if m < mixes && r + dispensed <= reactants {
                    next.push((m, dispensed, Run { output, inputs: (a, b) }, after));
                }
            }
        }
        // Most promising first: what is left needs the fewest runs, then owes the fewest droplets.
        next.sort_by_key(|(m, _, _, after)| (*m, after.len()));
        for (_, dispensed, run, after) in next {
            runs.push(run);
            if self.can_build(&after, mixes - 1, reactants - dispensed, runs) {
                return true;
            }
            runs.pop();
        }
        if !self.out_of_states() {
            let failed = self.failed.entry(owed.into()).or_default();
            failed.retain(|&(m, r)| m > mixes || r > reactants);
            failed.push((mixes, reactants));
        }
        false
    }
}

/// A finished search over the DP's budgets.
struct Solved {
    /// The design's runs, last one first.
    runs: Vec<Run>,
    reactants: u32,
    proven: bool,
    /// Every design with at most this many mixes has been ruled in or out.
    exact_up_to: u32,
}

/// A design for one or more targets.
pub struct DpDesign {
    /// One expression per target. Equal subexpressions are one mix whose uses are paired.
    pub exprs: Vec<RecExpr<MixLang>>,
    pub total: f64,
    pub mixes: u64,
    pub reactants: u64,
    /// Whether no 1:1 mixing graph in the e-graph costs less (or as much with fewer mixes).
    pub proven: bool,
    /// If not `proven`, the design is still the best among those with at most this many mixes.
    pub exact_up_to: u64,
}

pub struct DpExtractor {
    input_space: HashSet<Concentration>,
    cost: CostConfig,
    state_limit: u64,
}

impl DpExtractor {
    /// States to expand before giving up: seconds of work, and enough to prove every single target
    /// on the 1/256 grid optimal when mixing is not free.
    pub const DEFAULT_STATE_LIMIT: u64 = 100_000;

    pub fn new(input_space: HashSet<Concentration>, cost: CostConfig) -> Self {
        Self { input_space, cost, state_limit: Self::DEFAULT_STATE_LIMIT }
    }

    pub fn with_state_limit(mut self, state_limit: u64) -> Self {
        self.state_limit = state_limit;
        self
    }

    /// The cheapest design that makes one droplet of every root (a root listed twice is made
    /// twice). Cost is mixes and reactant droplets, like `GreedyDAGExtractor`; storage is left to
    /// regularization. Ties go to fewer mixes, then fewer reactant droplets.
    ///
    /// `None` if a root can't be made from the inputs, or if the state limit was reached before
    /// any design was found.
    pub fn find_best(&self, egraph: &EGraph, roots: &[Id]) -> Option<DpDesign> {
        let (space, index) = Space::from_egraph(egraph, &self.input_space);
        let targets: Vec<Conc> =
            roots.iter().map(|&root| index.get(&egraph.find(root)).copied()).collect::<Option<_>>()?;
        let solved = self.solve(&space, &targets)?;
        let mixes = solved.runs.len() as u64;
        Some(DpDesign {
            exprs: build_expressions(&space, &targets, &solved.runs),
            total: self.price(solved.runs.len() as u32, solved.reactants),
            mixes,
            reactants: solved.reactants as u64,
            proven: solved.proven,
            exact_up_to: solved.exact_up_to as u64,
        })
    }

    fn price(&self, mixes: u32, reactants: u32) -> f64 {
        mixes as f64 * self.cost.mixing_unit_cost + reactants as f64 * self.cost.reactant_cost
    }

    /// Walks the trade-off between mixes and reactant droplets: for each number of mixes from the
    /// lower bound up, the fewest reactant droplets that beat the best design so far. Stops when
    /// more mixes can't pay off. If mixing is free that only happens once the reactant lower bound
    /// is met; otherwise the search runs to the state limit and reports how far it got.
    fn solve(&self, space: &Space, targets: &[Conc]) -> Option<Solved> {
        if !targets.iter().all(|&c| space.buildable(c)) {
            return None;
        }
        let mut owed = Vec::new();
        let dispensed: u32 = targets.iter().map(|&c| space.owe(&mut owed, c)).sum();
        let min_reactants = space.min_reactants(&owed);
        let mut table = Table {
            space,
            failed: HashMap::new(),
            expanded: 0,
            state_limit: self.state_limit,
        };
        let mut best: Option<(Vec<Run>, u32)> = None;
        let mut mixes = space.min_mixes(&owed);
        loop {
            let beats_best = |reactants: u32| match &best {
                None => true,
                Some((runs, r)) => {
                    self.price(mixes, reactants) < self.price(runs.len() as u32, *r)
                }
            };
            if !beats_best(min_reactants) {
                break;
            }
            // Every run dispenses at most two droplets.
            let mut found = None;
            for reactants in min_reactants..=2 * mixes {
                if !beats_best(reactants) {
                    break;
                }
                let mut runs = Vec::new();
                if table.can_build(&owed, mixes, reactants, &mut runs) {
                    found = Some((runs, reactants));
                    break;
                }
                if table.out_of_states() {
                    break;
                }
            }
            if found.is_some() {
                best = found;
            }
            if table.out_of_states() {
                let (runs, reactants) = best?;
                return Some(Solved {
                    runs,
                    reactants: reactants + dispensed,
                    proven: false,
                    exact_up_to: mixes - 1,
                });
            }
            mixes += 1;
        }
        let (runs, reactants) = best?;
        Some(Solved { runs, reactants: reactants + dispensed, proven: true, exact_up_to: mixes })
    }
}

/// Replays the runs forwards, handing each droplet made to a later run or a target, and writes one
/// expression per target.
fn build_expressions(space: &Space, targets: &[Conc], runs: &[Run]) -> Vec<RecExpr<MixLang>> {
    // All expressions share one node list; `known` keeps equal subexpressions one node.
    struct Nodes {
        list: Vec<MixLang>,
        known: HashMap<MixLang, Id>,
    }
    impl Nodes {
        fn add(&mut self, node: MixLang) -> Id {
            let list = &mut self.list;
            *self.known.entry(node).or_insert_with_key(|node| {
                list.push(node.clone());
                Id::from(list.len() - 1)
            })
        }
    }
    let mut nodes = Nodes { list: Vec::new(), known: HashMap::new() };
    let mut on_hand: HashMap<Conc, Vec<Id>> = HashMap::new();
    let take = |c: Conc, nodes: &mut Nodes, on_hand: &mut HashMap<Conc, Vec<Id>>| {
        if space.is_input[c as usize] {
            let value = Concentration { wrapped: space.value[c as usize] };
            let conc = nodes.add(MixLang::LimitedFloat(value));
            let volume = nodes.add(MixLang::LimitedFloat(Concentration::from(1.0)));
            return nodes.add(MixLang::Fluid([conc, volume]));
        }
        on_hand.get_mut(&c).and_then(Vec::pop).expect("a run's inputs are made before it")
    };
    for run in runs.iter().rev() {
        let a = take(run.inputs.0, &mut nodes, &mut on_hand);
        let b = take(run.inputs.1, &mut nodes, &mut on_hand);
        let mix = nodes.add(MixLang::Mix([a, b]));
        on_hand.entry(run.output).or_default().extend([mix, mix]);
    }
    targets
        .iter()
        .map(|&target| {
            let root = take(target, &mut nodes, &mut on_hand);
            nodes.list[usize::from(root)].build_recexpr(|id| nodes.list[usize::from(id)].clone())
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeSet;

    /// Every concentration k/`one` with all its splits, and inputs 0 and 1.
    fn grid(one: i64) -> Space {
        let value: Vec<i64> = (0..=one).collect();
        let is_input = value.iter().map(|&v| v == 0 || v == one).collect();
        let splits = value
            .iter()
            .map(|&v| ((2 * v - one).max(0)..v).map(|a| (a as Conc, (2 * v - a) as Conc)).collect())
            .collect();
        Space::new(value, one, is_input, splits)
    }

    fn extractor(mix: f64, reactant: f64) -> DpExtractor {
        DpExtractor::new(HashSet::new(), CostConfig::new(mix, reactant, 0.0))
    }

    /// Mixes and reactant droplets of the graph `fluido_ir::graph::Graph` builds from `exprs`: the
    /// first of every two uses of a mix runs it.
    fn built(exprs: &[RecExpr<MixLang>]) -> (u64, u64) {
        fn visit(expr: &RecExpr<MixLang>, id: Id, uses: &mut HashMap<String, u64>) -> (u64, u64) {
            let root = expr[id].build_recexpr(|id| expr[id].clone());
            let count = uses.entry(root.to_string()).or_insert(0);
            *count += 1;
            let runs = *count % 2 == 1;
            match &expr[id] {
                MixLang::Mix([a, b]) if runs => {
                    let ((m, r), (n, s)) = (visit(expr, *a, uses), visit(expr, *b, uses));
                    (m + n + 1, r + s)
                }
                MixLang::Fluid([c, _]) => {
                    (0, (expr[*c] == MixLang::LimitedFloat(Concentration::from(1.0))) as u64)
                }
                _ => (0, 0),
            }
        }
        let mut uses = HashMap::new();
        exprs.iter().fold((0, 0), |(m, r), expr| {
            let (n, s) = visit(expr, Id::from(expr.as_ref().len() - 1), &mut uses);
            (m + n, r + s)
        })
    }

    /// Independent oracle: plays the mixer forwards. A state is the droplets on hand (sorted) and
    /// the reactant used; every run mixes two droplets on hand or dispensed. Returns, for every
    /// multiset in `goals`, the fewest reactant droplets with at most 0, 1, 2, ... runs.
    fn forwards(one: i64, goals: &[Vec<i64>], max_runs: usize) -> HashMap<Vec<i64>, Vec<Option<u32>>> {
        let holds = |hand: &[i64], goal: &[i64]| {
            let mut left = hand.to_vec();
            goal.iter().all(|g| left.iter().position(|x| x == g).map(|i| left.remove(i)).is_some())
        };
        let mut best: HashMap<Vec<i64>, Vec<Option<u32>>> =
            goals.iter().map(|g| (g.clone(), Vec::new())).collect();
        let mut layer: HashMap<Vec<i64>, u32> = HashMap::from([(Vec::new(), 0)]);
        for runs in 0..=max_runs {
            for (goal, per_runs) in best.iter_mut() {
                let here = layer.iter().filter(|(h, _)| holds(h, goal)).map(|(_, &r)| r).min();
                let before = per_runs.last().copied().flatten();
                per_runs.push(here.into_iter().chain(before).min());
            }
            if runs == max_runs {
                break;
            }
            let mut next: HashMap<Vec<i64>, u32> = HashMap::new();
            for (hand, &used) in &layer {
                let sources: BTreeSet<i64> = hand.iter().copied().chain([0, one]).collect();
                for &a in &sources {
                    for &b in sources.range(a + 1..) {
                        if (a + b) % 2 != 0 {
                            continue;
                        }
                        let (mut after, mut used) = (hand.clone(), used);
                        for x in [a, b] {
                            if x == 0 || x == one {
                                used += (x == one) as u32;
                            } else {
                                after.remove(after.iter().position(|&y| y == x).unwrap());
                            }
                        }
                        after.extend([(a + b) / 2; 2]);
                        after.sort_unstable();
                        next.entry(after).and_modify(|r| *r = used.min(*r)).or_insert(used);
                    }
                }
            }
            layer = next;
        }
        best
    }

    fn check_against_forwards(one: i64, goals: &[Vec<i64>], max_runs: usize) {
        let space = grid(one);
        let mut compared = 0;
        for (goal, per_runs) in forwards(one, goals, max_runs) {
            let owed: Vec<Conc> = goal.iter().map(|&g| g as Conc).collect();
            for (runs, &expected) in per_runs.iter().enumerate() {
                let mut table =
                    Table { space: &space, failed: HashMap::new(), expanded: 0, state_limit: u64::MAX };
                let found = (0..=2 * runs as u32)
                    .find(|&r| table.can_build(&owed, runs as u32, r, &mut Vec::new()));
                assert_eq!(found, expected, "{goal:?}/{one} with at most {runs} runs");
                compared += expected.is_some() as usize;
            }
        }
        assert!(compared > goals.len(), "the oracle reached too few goals");
    }

    /// The recurrence agrees with playing the mixer forwards, for every target and every pair of
    /// targets (a pair of equal ones included), at every number of mixes: optimal substructure
    /// holds on multisets of owed droplets, and neither bound nor `forced` cuts off an optimum.
    #[test]
    fn matches_forward_enumeration() {
        let singles: Vec<Vec<i64>> = (1..32).map(|a| vec![a]).collect();
        let pairs: Vec<Vec<i64>> = (1..16).flat_map(|a| (a..16).map(move |b| vec![a, b])).collect();
        std::thread::scope(|scope| {
            scope.spawn(|| check_against_forwards(32, &singles, 7));
            scope.spawn(|| check_against_forwards(16, &pairs, 7));
        });
    }

    /// Optimal substructure fails on concentrations: 1/2 and 1/4 each need a reactant droplet, and
    /// so do both together.
    #[test]
    fn concentrations_alone_have_no_optimal_substructure() {
        let space = grid(256);
        let dp = extractor(1.0, 1.0);
        let reactants = |targets: &[Conc]| dp.solve(&space, targets).unwrap().reactants;
        assert_eq!((reactants(&[128]), reactants(&[64]), reactants(&[128, 64])), (1, 1, 1));
    }

    /// The expressions build exactly what the DP priced, and make the targets.
    #[test]
    fn expressions_build_the_priced_design() {
        let space = grid(256);
        let dp = extractor(1.0, 1.0);
        for targets in [vec![84], vec![169], vec![235], vec![5, 31], vec![40, 40, 40], vec![0, 256, 96]] {
            let solved = dp.solve(&space, &targets).unwrap();
            let exprs = build_expressions(&space, &targets, &solved.runs);
            let priced = (solved.runs.len() as u64, solved.reactants as u64);
            assert_eq!(built(&exprs), priced, "{targets:?}");
            for (expr, &target) in exprs.iter().zip(&targets) {
                let mut value: Vec<f64> = Vec::new();
                for node in expr.as_ref() {
                    value.push(match node {
                        MixLang::LimitedFloat(v) => v.clone().into(),
                        MixLang::Fluid([c, _]) => value[usize::from(*c)],
                        MixLang::Mix([a, b]) => {
                            (value[usize::from(*a)] + value[usize::from(*b)]) / 2.0
                        }
                        _ => unreachable!(),
                    });
                }
                assert_eq!(value.last().unwrap() * 256.0, target as f64);
            }
        }
    }

    #[test]
    fn unreachable_target_has_no_design() {
        let mut space = grid(16);
        space = Space::new(space.value, 16, (0..=16).map(|v| v == 0).collect(), space.splits);
        assert!(extractor(1.0, 1.0).solve(&space, &[8]).is_none());
    }

    /// Designs on the full 1/256 grid for every target set, one line each: cost weights, set, mixes,
    /// reactant droplets, proven, exact up to this many mixes, milliseconds. Not an assertion:
    ///   cargo test --release -p fluido-generation dp_sweep -- --ignored --nocapture
    /// Env: FLUIDO_SETS_FILE (one set of numerators per line, default each of 1..255 alone),
    /// FLUIDO_DP_STATE_LIMIT.
    #[test]
    #[ignore]
    fn dp_sweep() {
        let space = grid(256);
        let limit = crate::env_usize("FLUIDO_DP_STATE_LIMIT")
            .map_or(DpExtractor::DEFAULT_STATE_LIMIT, |v| v as u64);
        let sets: Vec<Vec<Conc>> = match std::env::var("FLUIDO_SETS_FILE") {
            Ok(file) => std::fs::read_to_string(file)
                .unwrap()
                .lines()
                .map(|l| l.split(|c: char| !c.is_ascii_digit()).filter_map(|k| k.parse().ok()).collect())
                .filter(|set: &Vec<Conc>| !set.is_empty())
                .collect(),
            Err(_) => (1..256).map(|k| vec![k]).collect(),
        };
        let next = std::sync::atomic::AtomicUsize::new(0);
        std::thread::scope(|scope| {
            for _ in 0..4 {
                scope.spawn(|| {
                    while let Some(set) =
                        sets.get(next.fetch_add(1, std::sync::atomic::Ordering::Relaxed))
                    {
                        let name = set.iter().map(Conc::to_string).collect::<Vec<_>>().join("-");
                        for (mix, reactant) in [(1.0, 0.0), (1.0, 1.0), (0.0, 1.0)] {
                            let start = std::time::Instant::now();
                            let dp = extractor(mix, reactant).with_state_limit(limit);
                            let result = match dp.solve(&space, set) {
                                Some(s) => format!(
                                    "{},{},{},{}",
                                    s.runs.len(), s.reactants, s.proven, s.exact_up_to
                                ),
                                None => ",,,".to_string(),
                            };
                            let ms = start.elapsed().as_millis();
                            println!("DP,{mix}/{reactant}/0,{name},{result},{ms}");
                        }
                    }
                });
            }
        });
    }
}
