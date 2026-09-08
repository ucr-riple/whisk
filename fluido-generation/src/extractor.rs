use egg::{Id, Language, RecExpr};
use std::collections::{HashMap, HashSet};

use crate::{ArithmeticAnalysis, MixLang};
use fluido_types::{cost::CostConfig, fluid::Concentration};

type EGraph = egg::EGraph<MixLang, ArithmeticAnalysis>;

/// Tracks the cost and usage counts of all sub-eclasses needed to realise an eclass.
#[derive(Clone)]
struct CostSet {
    /// Map: eclass-id → (per-unit cost, total use count across the expression).
    costs: HashMap<Id, (f64, usize)>,
    /// Total cost after applying the sharing heuristic.
    total: f64,
    /// The chosen enode for this eclass.
    choice: Option<MixLang>,
}

impl CostSet {
    fn infinite() -> Self {
        Self { costs: HashMap::new(), total: f64::INFINITY, choice: None }
    }
}

/// DAG-aware extractor implementing the paper's "shared at most once" heuristic.
///
/// A mix e-class that is used N times pays cost * ceil(N/2) instead of cost * N.
/// Concretely: `((use_count + 1) / 2)` — so 1 use = 1 op, 2 uses = 1 op (free second use via
/// storage), 3 uses = 2 ops, 4 uses = 2 ops, etc.
pub struct GreedyDAGExtractor {
    input_space: HashSet<Concentration>,
    costs_map: HashMap<Id, CostSet>,
    mix_eclasses: HashSet<Id>,
    cost: CostConfig,
}

impl GreedyDAGExtractor {
    pub fn new(egraph: &EGraph, input_space: HashSet<Concentration>, cost: CostConfig) -> Self {
        let mut mix_eclasses = HashSet::new();
        for class in egraph.classes() {
            if class.nodes.iter().any(|n| matches!(n, MixLang::Mix(_))) {
                mix_eclasses.insert(class.id);
            }
        }
        Self { input_space, costs_map: HashMap::new(), mix_eclasses, cost }
    }

    pub fn find_best(
        &mut self,
        egraph: &EGraph,
        root: Id,
    ) -> Option<(RecExpr<MixLang>, f64)> {
        let root = egraph.find(root);
        // Run multiple passes to resolve ordering-dependent memoization misses.
        // Each pass retains only finite-cost results; eclasses that got a spurious inf (because
        // a valid child was in the processing set at the time) get recomputed in subsequent passes
        // using the now-cached finite costs of their neighbours.
        for _ in 0..egraph.number_of_classes() {
            let mut processing = HashSet::new();
            self.calculate_cost_set(egraph, root, &mut processing);
            if self.costs_map.get(&root).map_or(false, |cs| cs.total.is_finite()) {
                break;
            }
            self.costs_map.retain(|_, cs| cs.total.is_finite());
        }

        if self.costs_map.get(&root).map_or(true, |cs| cs.total.is_infinite()) {
            return None;
        }

        let mut expr = RecExpr::default();
        let mut memo = HashMap::new();
        self.build_expression(egraph, root, &mut expr, &mut memo)?;

        let total = self.costs_map[&root].total;
        Some((expr, total))
    }

    fn calculate_cost_set(
        &mut self,
        egraph: &EGraph,
        id: Id,
        processing: &mut HashSet<Id>,
    ) -> CostSet {
        let id = egraph.find(id);
        if let Some(cs) = self.costs_map.get(&id) {
            return cs.clone();
        }
        if !processing.insert(id) {
            return CostSet::infinite();
        }

        let nodes = egraph[id].nodes.clone();
        let mut best: Option<CostSet> = None;

        for enode in nodes {
            let mut total_costs: HashMap<Id, (f64, usize)> = HashMap::new();
            let mut valid = true;

            // Recurse into children and merge their CostSets.
            for &child_id in enode.children() {
                let child_id = egraph.find(child_id);
                let child_cs = self.calculate_cost_set(egraph, child_id, processing);
                if child_cs.total.is_infinite() {
                    valid = false;
                    break;
                }
                for (&sub_id, &(sub_cost, sub_count)) in &child_cs.costs {
                    let entry = total_costs.entry(sub_id).or_insert((sub_cost, 0));
                    entry.1 += sub_count;
                }
            }
            if !valid {
                continue;
            }

            // Record this eclass itself.
            let node_cost = self.node_base_cost(egraph, &enode);
            if node_cost.is_infinite() {
                continue;
            }
            total_costs.entry(id).or_insert((node_cost, 0)).1 += 1;

            // Apply the paper heuristic: mix eclasses pay ceil(use_count / 2).
            let total: f64 = total_costs
                .iter()
                .map(|(&sub_id, &(sub_cost, use_count))| {
                    let effective = if self.mix_eclasses.contains(&sub_id) {
                        ((use_count + 1) / 2) as f64
                    } else {
                        use_count as f64
                    };
                    sub_cost * effective
                })
                .sum();

            let cs = CostSet { costs: total_costs, total, choice: Some(enode) };
            if best.as_ref().map_or(true, |b| cs.total < b.total) {
                best = Some(cs);
            }
        }

        processing.remove(&id);
        let result = best.unwrap_or_else(CostSet::infinite);
        self.costs_map.insert(id, result.clone());
        result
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

    fn build_expression(
        &self,
        egraph: &EGraph,
        id: Id,
        expr: &mut RecExpr<MixLang>,
        memo: &mut HashMap<Id, Id>,
    ) -> Option<Id> {
        let id = egraph.find(id);
        if let Some(&pos) = memo.get(&id) {
            return Some(pos);
        }

        let enode = self.costs_map.get(&id)?.choice.clone()?;

        let new_children: Vec<Id> = enode
            .children()
            .iter()
            .map(|&child| self.build_expression(egraph, child, expr, memo))
            .collect::<Option<Vec<_>>>()?;

        let mut child_iter = new_children.into_iter();
        let new_enode = enode.map_children(|_| child_iter.next().unwrap());

        let pos = expr.add(new_enode);
        memo.insert(id, pos);
        Some(pos)
    }
}
