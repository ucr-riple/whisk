use fluido_types::cost::CostConfig;
use petgraph::graph::{DiGraph, NodeIndex};
use petgraph::visit::EdgeRef;
use petgraph::Direction;
use std::collections::{HashMap, HashSet, VecDeque};

use crate::dot_parser::Node;
use crate::interference::{BottleneckInfo, InterferenceGraph, StorageModel};

pub type CostParams = CostConfig;

#[derive(Debug, Clone)]
pub struct SubgraphCost {
    pub mixing_units: usize,
    pub reactants: usize,
    pub storage_units: usize,
    pub total_cost: f64,
}

pub fn compute_subgraph_cost(
    graph: &DiGraph<Node, String>,
    root: NodeIndex,
    params: &CostParams,
) -> SubgraphCost {
    let mut visited = HashSet::new();
    let mut queue = VecDeque::new();
    queue.push_back(root);

    let mut mixing_units: usize = 0;
    let mut reactants: usize = 0;

    while let Some(node) = queue.pop_front() {
        if visited.contains(&node) {
            continue;
        }
        visited.insert(node);

        let label = &graph[node].label;

        if label.contains("mix") {
            mixing_units += 1;
        } else if label.contains("(1,1)") || label.starts_with('(') {
            reactants += 1;
        }

        for child in graph.neighbors_directed(node, Direction::Incoming) {
            queue.push_back(child);
        }
    }

    let storage_units = mixing_units.saturating_sub(1);

    let total_cost = (mixing_units as f64 * params.mixing_unit_cost)
        + (reactants as f64 * params.reactant_cost)
        + (storage_units as f64 * params.storage_unit_cost);

    SubgraphCost {
        mixing_units,
        reactants,
        storage_units,
        total_cost,
    }
}

#[derive(Debug, Clone)]
pub struct DuplicationDecision {
    pub bottleneck: BottleneckInfo,
    pub current_cost: SubgraphCost,
    pub duplicated_cost: SubgraphCost,
    pub savings: f64,
    pub should_duplicate: bool,
}

/// Simulate applying duplication for a single bottleneck to get the resulting graph
fn simulate_single_duplication(
    graph: &DiGraph<Node, String>,
    bottleneck_node: NodeIndex,
) -> DiGraph<Node, String> {
    let mut simulated_graph = graph.clone();

    let consumers: Vec<_> = simulated_graph
        .edges_directed(bottleneck_node, Direction::Outgoing)
        .map(|edge| (edge.id(), edge.target()))
        .collect();

    if consumers.len() <= 1 {
        return simulated_graph;
    }

    // Collect subgraph nodes
    let mut subgraph = HashSet::new();
    let mut queue = VecDeque::new();
    queue.push_back(bottleneck_node);

    while let Some(node) = queue.pop_front() {
        if subgraph.contains(&node) {
            continue;
        }
        subgraph.insert(node);

        for child in simulated_graph.neighbors_directed(node, Direction::Incoming) {
            queue.push_back(child);
        }
    }

    // Duplicate the subgraph for each consumer after the first
    for &(edge_to_replace, consumer) in consumers.iter().skip(1) {
        let mut node_map = HashMap::new();

        // Create new nodes
        for &old_node in &subgraph {
            let new_node = simulated_graph.add_node(simulated_graph[old_node].clone());
            node_map.insert(old_node, new_node);
        }

        // Create edges within duplicated subgraph
        for &old_node in &subgraph {
            for edge in simulated_graph
                .edges_directed(old_node, Direction::Outgoing)
                .map(|e| (e.target(), e.weight().clone()))
                .collect::<Vec<_>>()
            {
                let (target, weight) = edge;
                if let Some(&new_target) = node_map.get(&target) {
                    let new_source = node_map[&old_node];
                    simulated_graph.add_edge(new_source, new_target, weight);
                }
            }
        }

        // Replace only this use. A shared subgraph can feed the same consumer twice.
        simulated_graph.remove_edge(edge_to_replace);

        // Add edge from duplicated root to this consumer
        let new_root = node_map[&bottleneck_node];
        simulated_graph.add_edge(new_root, consumer, "()".to_string());
    }

    simulated_graph
}

pub fn evaluate_duplication(
    graph: &DiGraph<Node, String>,
    bottleneck: &BottleneckInfo,
    params: &CostParams,
    model: StorageModel,
    match_paper: bool,
) -> DuplicationDecision {
    let subgraph_cost = compute_subgraph_cost(graph, bottleneck.node, params);

    let usage_count = graph
        .edges_directed(bottleneck.node, Direction::Outgoing)
        .count()
        .max(1);

    // Mixing and splitting happen in the same physical step: a mix's two input droplets come
    // out as two output droplets of the same (averaged) concentration and volume. So one mix
    // instance already serves up to 2 consumers for free — only a 3rd+ consumer needs another
    // physical run. A reactant dispense has no such bonus: one dispense is one droplet.
    let capacity: usize = if bottleneck.label == "mix" { 2 } else { 1 };
    // Total physical instances needed to cover every consumer, each yielding up to `capacity`
    // droplets (the last instance's spare droplet goes to waste if usage_count isn't a multiple
    // of capacity).
    let instances_needed = usage_count.div_ceil(capacity);

    let current_storage = crate::interference::compute_storage_for_model(graph, model);
    let storage_cost = (current_storage as f64) * params.storage_unit_cost;

    let current_total_cost = (subgraph_cost.mixing_units as f64 * params.mixing_unit_cost)
        + (subgraph_cost.reactants as f64 * params.reactant_cost)
        + storage_cost;

    let current_cost = SubgraphCost {
        mixing_units: subgraph_cost.mixing_units,
        reactants: subgraph_cost.reactants,
        storage_units: current_storage,
        total_cost: current_total_cost,
    };

    let duplicated_mixing = subgraph_cost.mixing_units * instances_needed;
    let duplicated_reactants = subgraph_cost.reactants * instances_needed;

    // Simulate duplication and compute new storage units
    let simulated_graph = simulate_single_duplication(graph, bottleneck.node);
    let duplicated_storage =
        crate::interference::compute_storage_for_model(&simulated_graph, model);

    let duplicated_cost_value = (duplicated_mixing as f64 * params.mixing_unit_cost)
        + (duplicated_reactants as f64 * params.reactant_cost)
        + (duplicated_storage as f64 * params.storage_unit_cost);

    let duplicated_cost = SubgraphCost {
        mixing_units: duplicated_mixing,
        reactants: duplicated_reactants,
        storage_units: duplicated_storage,
        total_cost: duplicated_cost_value,
    };

    let savings = current_cost.total_cost - duplicated_cost.total_cost;

    // In paper mode: pure cost comparison only (Whisk Algorithm 3 Phase 2).
    // Otherwise: also consider long-lived single-consumer nodes in DFS mode, where holding the
    // value in storage for its whole lifetime has a real cost. This is not weighed against a
    // re-derivation cost: re-deriving isn't "duplicate a value" in the old sense (that's a
    // mandatory capacity requirement, handled separately below) — for a single consumer it's a
    // scheduling choice (compute it right before use vs. hold it), and mixing's second output
    // being free makes any such "cost of recomputing" figure unreliable to weigh against. And
    // if storage itself is free, there's nothing to benefit from avoiding, so skip entirely.
    let long_edge_benefit = if !match_paper
        && model == StorageModel::Dfs
        && bottleneck.lifetime > 2
        && params.storage_unit_cost != 0.0
    {
        (bottleneck.lifetime as f64) * params.storage_unit_cost
    } else {
        0.0
    };

    // Beyond natural capacity, duplicating the producing subgraph for the extra consumers is a
    // correctness requirement, not a cost tradeoff — `savings` is still tracked (for
    // reporting/ordering) but never gates it.
    let should_duplicate =
        usage_count > capacity || (usage_count >= 1 && long_edge_benefit > 0.0);

    let total_savings = savings.max(long_edge_benefit);

    DuplicationDecision {
        bottleneck: bottleneck.clone(),
        current_cost,
        duplicated_cost,
        savings: total_savings,
        should_duplicate,
    }
}

pub fn run_optimization_heuristic(
    graph: &DiGraph<Node, String>,
    bottlenecks: Vec<BottleneckInfo>,
    params: &CostParams,
    model: StorageModel,
    match_paper: bool,
) -> Vec<DuplicationDecision> {
    let mut decisions = Vec::new();

    for bottleneck in bottlenecks {
        let decision = evaluate_duplication(graph, &bottleneck, params, model, match_paper);
        decisions.push(decision);
    }

    decisions.sort_by(|a, b| {
        b.savings
            .partial_cmp(&a.savings)
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    decisions
}

pub fn analyze_graph(
    graph: &DiGraph<Node, String>,
    params: Option<CostParams>,
    model: StorageModel,
    match_paper: bool,
) -> AnalysisReport {
    let params = params.unwrap_or_default();

    let interference_graph = crate::interference::build_interference_graph(graph);

    let bottlenecks =
        crate::interference::find_bottlenecks(&interference_graph, graph, match_paper);

    let decisions = run_optimization_heuristic(graph, bottlenecks, &params, model, match_paper);

    AnalysisReport {
        interference_graph,
        decisions,
        params,
    }
}

#[derive(Debug)]
pub struct AnalysisReport {
    pub interference_graph: InterferenceGraph,
    pub decisions: Vec<DuplicationDecision>,
    pub params: CostParams,
}

impl AnalysisReport {
    pub fn print_summary(&self) {
        println!("\n=== Graph Optimization Analysis ===\n");

        println!("Cost Parameters:");
        println!("  Mixing Unit Cost: {}", self.params.mixing_unit_cost);
        println!("  Reactant Cost: {}", self.params.reactant_cost);
        println!("  Storage Unit Cost: {}\n", self.params.storage_unit_cost);

        println!("Bottlenecks Found: {}\n", self.decisions.len());

        for (i, decision) in self.decisions.iter().enumerate() {
            println!(
                "Bottleneck #{}: Node {:?} ({})",
                i + 1,
                decision.bottleneck.node.index(),
                decision.bottleneck.label
            );
            println!(
                "  Lifetime: {} steps ({}..{})",
                decision.bottleneck.lifetime, decision.bottleneck.start, decision.bottleneck.end
            );
            println!("  Depth: {}", decision.bottleneck.depth);
            println!(
                "  Interference Degree: {}",
                decision.bottleneck.interference_degree
            );
            println!("\n  Current Cost:");
            println!("    Mixing Units: {}", decision.current_cost.mixing_units);
            println!("    Reactants: {}", decision.current_cost.reactants);
            println!("    Storage Units: {}", decision.current_cost.storage_units);
            println!("    Total: {:.2}", decision.current_cost.total_cost);
            println!("\n  Duplicated Cost:");
            println!(
                "    Mixing Units: {}",
                decision.duplicated_cost.mixing_units
            );
            println!("    Reactants: {}", decision.duplicated_cost.reactants);
            println!(
                "    Storage Units: {}",
                decision.duplicated_cost.storage_units
            );
            println!("    Total: {:.2}", decision.duplicated_cost.total_cost);
            println!("\n  Savings: {:.2}", decision.savings);
            println!(
                "  Recommendation: {}",
                if decision.should_duplicate {
                    "DUPLICATE"
                } else {
                    "KEEP AS-IS"
                }
            );
            println!();
        }
    }

    pub fn compute_initial_cost(&self) -> f64 {
        self.decisions
            .iter()
            .map(|d| d.current_cost.total_cost)
            .sum()
    }

    pub fn compute_optimized_cost(&self) -> f64 {
        self.decisions
            .iter()
            .map(|d| {
                if d.should_duplicate {
                    d.duplicated_cost.total_cost
                } else {
                    d.current_cost.total_cost
                }
            })
            .sum()
    }

    pub fn total_savings(&self) -> f64 {
        self.decisions
            .iter()
            .filter(|d| d.should_duplicate)
            .map(|d| d.savings)
            .sum()
    }
}
