use egg::{Id, Language, RecExpr};
use std::collections::{HashMap, HashSet, VecDeque};

use crate::{ArithmeticAnalysis, MixLang};
use fluido_types::{cost::CostConfig, fluid::Concentration};

type EGraph = egg::EGraph<MixLang, ArithmeticAnalysis>;

/// The best known way to build one e-class: the e-node chosen for every e-class reachable from
/// it, and the exact cost of building that sub-DAG.
#[derive(Clone)]
struct Solution {
    /// e-class → index into `egraph[class].nodes` of the e-node chosen for it. Holds exactly the
    /// e-classes reachable from this solution's root, so it is closed and acyclic.
    choices: HashMap<Id, usize>,
    /// Sum over the sub-DAG of each chosen e-node's base cost times its physical instances.
    total: f64,
    /// Physical mix operations in the sub-DAG. Breaks ties between equal-cost solutions: when
    /// mixing is free, a leaner sub-DAG leaves spare droplets that a parent can share for free.
    mixes: u64,
}

impl Solution {
    fn is_better_than(&self, other: &Solution) -> bool {
        self.total < other.total || (self.total == other.total && self.mixes < other.mixes)
    }
}

/// Fixpoint state shared across `GreedyDAGExtractor::improve` calls.
#[derive(Default)]
struct Search {
    /// e-class → best solution found so far.
    best: HashMap<Id, Solution>,
    /// e-class → how many times its best solution has changed (absent = no solution yet).
    version: HashMap<Id, u32>,
    /// (e-class, e-node index) → its children's versions when it was last priced. Every e-node in
    /// `MixLang` has at most two children.
    priced: HashMap<(Id, usize), [u32; 2]>,
}

/// DAG-aware extractor implementing the paper's sharing rule, priced the way the mixer is built.
///
/// Mixing and splitting happen in one physical step, so one mix instance yields two droplets: a
/// mix e-class used N times needs ceil(N/2) instances (`fluido_ir::graph::Graph::add_expr` pairs
/// uses the same way: 1 use = 1 op, 2 uses = 1 op, 3 uses = 2 ops, ...), and every instance draws
/// its own inputs once. A fluid dispense is never shared: each use of a leaf is its own droplet
/// (regularization splits them). Each candidate is priced by pushing these instance counts down its
/// concrete sub-DAG, so the cost reported for the extracted expression is exactly what the mixer
/// graph will contain.
///
/// The search is a bottom-up fixpoint over every e-node: an e-class is re-examined whenever one of
/// its children finds a better solution, until nothing improves. It is not a memoized DFS: almost
/// every class in this e-graph can reach itself (`mix(x, x) = x`, and mix pairs whose inputs average
/// back to an ancestor), so a DFS that cuts cycles and caches its first answer freezes choices that
/// depended on which classes happened to be on the stack at the time.
pub struct GreedyDAGExtractor {
    input_space: HashSet<Concentration>,
    cost: CostConfig,
}

impl GreedyDAGExtractor {
    pub fn new(input_space: HashSet<Concentration>, cost: CostConfig) -> Self {
        Self { input_space, cost }
    }

    pub fn find_best(&self, egraph: &EGraph, root: Id) -> Option<(RecExpr<MixLang>, f64)> {
        let root = egraph.find(root);

        // e-class → e-classes that have an e-node using it as a child.
        let mut parents: HashMap<Id, Vec<Id>> = HashMap::new();
        for class in egraph.classes() {
            for node in &class.nodes {
                for &child in node.children() {
                    parents.entry(egraph.find(child)).or_default().push(class.id);
                }
            }
        }

        // Every update strictly improves a class's (total, mixes) and there are finitely many
        // acyclic choice sets, so this terminates.
        let mut search = Search::default();
        let mut queue: VecDeque<Id> = egraph.classes().map(|class| class.id).collect();
        let mut queued: HashSet<Id> = queue.iter().copied().collect();
        while let Some(class) = queue.pop_front() {
            queued.remove(&class);
            if self.improve(egraph, class, &mut search) {
                for &parent in parents.get(&class).into_iter().flatten() {
                    if queued.insert(parent) {
                        queue.push_back(parent);
                    }
                }
            }
        }

        let solution = search.best.get(&root)?;
        let mut expr = RecExpr::default();
        build_expression(egraph, root, &solution.choices, &mut expr, &mut HashMap::new());
        Some((expr, solution.total))
    }

    /// Prices every e-node of `class` against its children's current best solutions and keeps the
    /// best one. Returns whether `class`'s best solution changed.
    fn improve(&self, egraph: &EGraph, class: Id, search: &mut Search) -> bool {
        let Search { best, version, priced } = search;
        let mut changed = false;
        for (index, node) in egraph[class].nodes.iter().enumerate() {
            let base = self.node_base_cost(egraph, node);
            // Costs are non-negative, so a node whose own cost already exceeds the best can't win.
            if !base.is_finite() || best.get(&class).map_or(false, |cur| base > cur.total) {
                continue;
            }
            // A node's price depends only on its children's solutions. If none changed since it
            // was last priced, it would come out the same, and the best only ever improves.
            let mut child_versions = [0; 2];
            for (slot, &child) in node.children().iter().enumerate() {
                child_versions[slot] = version.get(&egraph.find(child)).copied().unwrap_or(0);
            }
            if priced.insert((class, index), child_versions) == Some(child_versions) {
                continue;
            }

            // Combine the children's solutions. A child whose solution contains `class` would close
            // a cycle. If two children chose differently for the same e-class, the first child's
            // choice is kept for both: they realize the same value, and one shared choice is what
            // lets their uses share physical instances.
            let mut choices: HashMap<Id, usize> = HashMap::new();
            let mut valid = true;
            for &child in node.children() {
                match best.get(&egraph.find(child)) {
                    Some(solution) if !solution.choices.contains_key(&class) => {
                        for (&c, &n) in &solution.choices {
                            choices.entry(c).or_insert(n);
                        }
                    }
                    _ => {
                        valid = false;
                        break;
                    }
                }
            }
            if !valid {
                continue;
            }
            choices.insert(class, index);

            let candidate = self.price(egraph, class, choices);
            if best.get(&class).map_or(true, |cur| candidate.is_better_than(cur)) {
                best.insert(class, candidate);
                changed = true;
            }
        }
        if changed {
            *version.entry(class).or_insert(0) += 1;
        }
        changed
    }

    /// Exact cost of building `root` once from the sub-DAG that `choices` selects.
    fn price(&self, egraph: &EGraph, root: Id, choices: HashMap<Id, usize>) -> Solution {
        // Postorder over the chosen sub-DAG: every class after all of its descendants.
        let mut order = Vec::new();
        let mut seen = HashSet::new();
        let mut stack = vec![(root, false)];
        while let Some((class, expanded)) = stack.pop() {
            if expanded {
                order.push(class);
                continue;
            }
            if !seen.insert(class) {
                continue;
            }
            stack.push((class, true));
            for &child in egraph[class].nodes[choices[&class]].children() {
                let child = egraph.find(child);
                if !seen.contains(&child) {
                    stack.push((child, false));
                }
            }
        }

        // Parents before children: a class's uses are final once all its parents are counted.
        let mut uses: HashMap<Id, u64> = HashMap::from([(root, 1)]);
        let mut total = 0.0;
        let mut mixes = 0;
        for &class in order.iter().rev() {
            let node = &egraph[class].nodes[choices[&class]];
            let used = uses.get(&class).copied().unwrap_or(0);
            let instances = if matches!(node, MixLang::Mix(_)) {
                let instances = used.div_ceil(2);
                mixes += instances;
                instances
            } else {
                used
            };
            total += self.node_base_cost(egraph, node) * instances as f64;
            // Each physical instance draws its inputs once.
            for &child in node.children() {
                *uses.entry(egraph.find(child)).or_insert(0) += instances;
            }
        }

        let choices = choices.into_iter().filter(|(class, _)| seen.contains(class)).collect();
        Solution { choices, total, mixes }
    }

    fn node_base_cost(&self, egraph: &EGraph, enode: &MixLang) -> f64 {
        match enode {
            MixLang::LimitedFloat(_) => 0.0,
            MixLang::Add(_) | MixLang::Sub(_) | MixLang::Div(_) | MixLang::Mult(_) => 100.0,
            MixLang::Mix(_) => self.cost.mixing_unit_cost,
            MixLang::Fluid(fl) => {
                let conc_id = egraph.find(fl[0]);
                let vol_id = egraph.find(fl[1]);
                match (
                    egraph[conc_id].data.clone().expect_limited_float(),
                    egraph[vol_id].data.clone().expect_limited_float(),
                ) {
                    (Some(conc), Some(_vol)) => {
                        if !self.input_space.contains(&conc) {
                            f64::INFINITY
                        } else if conc == Concentration::from(1.0) {
                            // reactant_cost prices the pure reactant (100%) specifically — the
                            // precious stock solution — not every dispense. A diluent/buffer
                            // (0% or any other concentration on hand) is free.
                            self.cost.reactant_cost
                        } else {
                            0.0
                        }
                    }
                    _ => f64::INFINITY,
                }
            }
        }
    }
}

/// Writes the sub-DAG selected by `choices` into `expr`, one node per e-class, so a value used in
/// several places stays a single shared subexpression.
fn build_expression(
    egraph: &EGraph,
    class: Id,
    choices: &HashMap<Id, usize>,
    expr: &mut RecExpr<MixLang>,
    memo: &mut HashMap<Id, Id>,
) -> Id {
    let class = egraph.find(class);
    if let Some(&position) = memo.get(&class) {
        return position;
    }
    let node = egraph[class].nodes[choices[&class]]
        .clone()
        .map_children(|child| build_expression(egraph, child, choices, expr, memo));
    let position = expr.add(node);
    memo.insert(class, position);
    position
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Physical reactant dispenses in `expr`, using the same pairing as
    /// `fluido_ir::graph::Graph::add_expr` (a mix serves two uses; leaves serve one).
    fn reactant_dispenses(expr: &RecExpr<MixLang>) -> u64 {
        fn visit(expr: &RecExpr<MixLang>, id: Id, uses: &mut HashMap<Id, u64>) -> u64 {
            let count = uses.entry(id).or_insert(0);
            *count += 1;
            let starts_new_instance = *count % 2 == 1;
            match &expr[id] {
                MixLang::Mix(mix) if starts_new_instance => {
                    visit(expr, mix[0], uses) + visit(expr, mix[1], uses)
                }
                MixLang::Fluid(fluid) => match &expr[fluid[0]] {
                    MixLang::LimitedFloat(conc) if *conc == Concentration::from(1.0) => 1,
                    _ => 0,
                },
                _ => 0,
            }
        }
        visit(expr, Id::from(expr.as_ref().len() - 1), &mut HashMap::new())
    }

    /// 3/8 can be made as mix(1/2, 1/4) where 1/4 = mix(1/2, 0): one mix(0, 1) instance feeds both
    /// uses of 1/2, so it needs one reactant dispense. The bit-scanning tree mix(mix(1, 1/2), 0)
    /// needs two. Counting uses instead of physical instances prices both at two.
    #[test]
    fn shared_mix_is_priced_by_physical_instances() {
        let mut egraph = EGraph::default();
        let shared = egraph.add_expr(
            &"(mix (mix (fluid 0.0 1.0) (fluid 1.0 1.0)) (mix (mix (fluid 0.0 1.0) (fluid 1.0 1.0)) (fluid 0.0 1.0)))"
                .parse()
                .unwrap(),
        );
        let bit_scanning = egraph.add_expr(
            &"(mix (mix (fluid 1.0 1.0) (mix (fluid 1.0 1.0) (fluid 0.0 1.0))) (fluid 0.0 1.0))"
                .parse()
                .unwrap(),
        );
        // A self-loop like the ones saturation adds everywhere: mix(x, x) = x.
        let half = egraph.add_expr(&"(mix (fluid 0.0 1.0) (fluid 1.0 1.0))".parse().unwrap());
        let half_from_itself = egraph.add(MixLang::Mix([half, half]));
        egraph.union(half, half_from_itself);
        egraph.union(shared, bit_scanning);
        egraph.rebuild();

        let input_space = [0.0, 1.0].map(Concentration::from).into_iter().collect();
        let extractor = GreedyDAGExtractor::new(input_space, CostConfig::new(0.0, 1.0, 0.0));
        let (expr, cost) = extractor.find_best(&egraph, shared).unwrap();

        assert_eq!(cost, 1.0, "extracted {expr}");
        assert_eq!(reactant_dispenses(&expr), 1, "extracted {expr}");
    }
}
