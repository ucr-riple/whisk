use petgraph::graph::{DiGraph, NodeIndex};
use petgraph::visit::{EdgeRef, Topo};
use petgraph::Direction;
use std::collections::{HashMap, HashSet};

use crate::dot_parser::Node;

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum StorageModel {
    Dfs,
    Su,
    Topo,
}

pub fn compute_storage_for_model(graph: &DiGraph<Node, String>, model: StorageModel) -> usize {
    match model {
        StorageModel::Dfs => compute_storage_units(graph),
        StorageModel::Su => compute_storage_units_su(graph),
        StorageModel::Topo => compute_storage_units_topo(graph),
    }
}

#[derive(Debug, Clone)]
pub struct LiveRange {
    pub node: NodeIndex,
    pub start: usize,
    pub end: usize,
    pub label: String,
}

#[derive(Debug)]
pub struct InterferenceGraph {
    pub graph: petgraph::graphmap::UnGraphMap<NodeIndex, ()>,
    pub live_ranges: HashMap<NodeIndex, LiveRange>,
}

/// Compute storage units using the topological-sort model.
///
/// At each mix step t the storage must simultaneously hold:
///   - Every reactant input to mix t (fetched from reservoir just for this step)
///   - Every previously-produced mix output that is still needed at step t or later
///
/// This correctly accounts for the fact that reactants are not free: two reactants
/// needed at the same step each occupy a storage slot at that moment.
pub fn compute_storage_units_topo(graph: &DiGraph<Node, String>) -> usize {
    let topo_order = compute_topological_order(graph);

    // Build position map for mix nodes only
    let mut mix_pos: HashMap<NodeIndex, usize> = HashMap::new();
    let mut mix_nodes: Vec<NodeIndex> = Vec::new();
    for &node in &topo_order {
        if graph[node].label == "mix" {
            mix_pos.insert(node, mix_nodes.len());
            mix_nodes.push(node);
        }
    }

    let n = mix_nodes.len();
    if n == 0 {
        return 0;
    }

    // last_use[i] = latest step at which mix i's output is consumed by another mix.
    let mut last_use: Vec<usize> = (0..n).collect();
    for (pos, &node) in mix_nodes.iter().enumerate() {
        for consumer in graph.neighbors_directed(node, Direction::Outgoing) {
            if let Some(&consumer_pos) = mix_pos.get(&consumer) {
                last_use[pos] = last_use[pos].max(consumer_pos);
            }
        }
    }

    // For each step t, live_in(t) = reactant inputs to mix t
    //                              + mix outputs from before t still needed at t or later
    let mut peak = 0;
    for (t, &node) in mix_nodes.iter().enumerate() {
        let reactant_inputs = graph
            .edges_directed(node, Direction::Incoming)
            .map(|edge| edge.source())
            .filter(|&pred| graph[pred].label != "mix")
            .count();

        let live_mix_outputs = (0..t).filter(|&i| last_use[i] >= t).count();

        peak = peak.max(reactant_inputs + live_mix_outputs);
    }

    peak
}

/// Compute storage units using fluido's DFS model:
/// DFS post-order (left-first) from the sink, unrolling shared nodes (DAG → tree),
/// then find the peak number of simultaneously live virtual registers.
pub fn compute_storage_units(graph: &DiGraph<Node, String>) -> usize {
    let sinks = schedule_roots(graph);
    if sinks.is_empty() {
        return 0;
    }

    // Generate linear IR via DFS; shared nodes are recompiled for each consumer.
    // None = leaf (Store), Some((lhs, rhs)) = Mix instruction.
    let mut schedule: Vec<Option<(usize, usize)>> = Vec::new();
    for sink in sinks {
        dfs_compile(sink, graph, &mut schedule);
    }

    let n = schedule.len();
    if n == 0 {
        return 0;
    }

    // last_use[i] = the step at which slot i's value is last consumed.
    let mut last_use: Vec<usize> = (0..n).collect();
    for (step, deps) in schedule.iter().enumerate() {
        if let Some((lhs, rhs)) = deps {
            last_use[*lhs] = step;
            last_use[*rhs] = step;
        }
    }

    // Peak simultaneous live slots = storage units needed.
    // Count live-out at each point between instructions:
    // slot i is live-out at point t iff it was defined at or before t AND still needed after t.
    (0..n)
        .map(|t| (0..n).filter(|&i| i <= t && last_use[i] > t).count())
        .max()
        .unwrap_or(0)
}

/// Where the DFS models start: every output of a multi-target graph, in order, or else the first
/// node with no consumer (the target).
fn schedule_roots(graph: &DiGraph<Node, String>) -> Vec<NodeIndex> {
    let outputs: Vec<NodeIndex> = graph.node_indices().filter(|&n| graph[n].is_output()).collect();
    if !outputs.is_empty() {
        return outputs;
    }
    graph
        .node_indices()
        .find(|&n| graph.neighbors_directed(n, Direction::Outgoing).count() == 0)
        .into_iter()
        .collect()
}

fn dfs_compile(
    node: NodeIndex,
    graph: &DiGraph<Node, String>,
    schedule: &mut Vec<Option<(usize, usize)>>,
) -> usize {
    let mut inputs: Vec<NodeIndex> = graph
        .edges_directed(node, Direction::Incoming)
        .map(|edge| edge.source())
        .collect();

    if inputs.is_empty() {
        // Leaf/reactant
        let slot = schedule.len();
        schedule.push(None);
        slot
    } else {
        // Sort by node index for a deterministic left/right ordering
        if graph[node].is_output() {
            // An output just takes its producer's droplet.
            return dfs_compile(inputs[0], graph, schedule);
        }
        inputs.sort_by_key(|n| n.index());
        let lhs_slot = dfs_compile(inputs[0], graph, schedule);
        let rhs_slot = dfs_compile(inputs[1], graph, schedule);
        let slot = schedule.len();
        schedule.push(Some((lhs_slot, rhs_slot)));
        slot
    }
}

/// Compute subtree weight (number of nodes in the unrolled tree) for Sethi-Ullman scheduling.
/// Memoized by NodeIndex.
fn subtree_weight(
    node: NodeIndex,
    graph: &DiGraph<Node, String>,
    memo: &mut HashMap<NodeIndex, usize>,
) -> usize {
    if let Some(&w) = memo.get(&node) {
        return w;
    }
    let inputs: Vec<NodeIndex> = graph
        .edges_directed(node, Direction::Incoming)
        .map(|edge| edge.source())
        .collect();
    let w = if inputs.is_empty() {
        1
    } else {
        inputs
            .iter()
            .map(|&child| subtree_weight(child, graph, memo))
            .sum::<usize>()
            + 1
    };
    memo.insert(node, w);
    w
}

/// Like dfs_compile but schedules heavier children first (Sethi-Ullman ordering).
fn dfs_compile_su(
    node: NodeIndex,
    graph: &DiGraph<Node, String>,
    schedule: &mut Vec<Option<(usize, usize)>>,
    weight_memo: &mut HashMap<NodeIndex, usize>,
) -> usize {
    let mut inputs: Vec<NodeIndex> = graph
        .edges_directed(node, Direction::Incoming)
        .map(|edge| edge.source())
        .collect();

    if inputs.is_empty() {
        let slot = schedule.len();
        schedule.push(None);
        slot
    } else {
        if graph[node].is_output() {
            // An output just takes its producer's droplet.
            return dfs_compile_su(inputs[0], graph, schedule, weight_memo);
        }
        // Sort descending by weight so the heavier subtree is compiled first
        inputs.sort_by(|a, b| {
            subtree_weight(*b, graph, weight_memo).cmp(&subtree_weight(*a, graph, weight_memo))
        });
        let lhs_slot = dfs_compile_su(inputs[0], graph, schedule, weight_memo);
        let rhs_slot = dfs_compile_su(inputs[1], graph, schedule, weight_memo);
        let slot = schedule.len();
        schedule.push(Some((lhs_slot, rhs_slot)));
        slot
    }
}

/// Compute storage units using Sethi-Ullman scheduling: heavier subtree first.
pub fn compute_storage_units_su(graph: &DiGraph<Node, String>) -> usize {
    let sinks = schedule_roots(graph);
    if sinks.is_empty() {
        return 0;
    }

    let mut schedule: Vec<Option<(usize, usize)>> = Vec::new();
    let mut weight_memo: HashMap<NodeIndex, usize> = HashMap::new();
    for sink in sinks {
        dfs_compile_su(sink, graph, &mut schedule, &mut weight_memo);
    }

    let n = schedule.len();
    if n == 0 {
        return 0;
    }

    let mut last_use: Vec<usize> = (0..n).collect();
    for (step, deps) in schedule.iter().enumerate() {
        if let Some((lhs, rhs)) = deps {
            last_use[*lhs] = step;
            last_use[*rhs] = step;
        }
    }

    (0..n)
        .map(|t| (0..n).filter(|&i| i <= t && last_use[i] > t).count())
        .max()
        .unwrap_or(0)
}

pub fn compute_topological_order(graph: &DiGraph<Node, String>) -> Vec<NodeIndex> {
    let mut topo = Topo::new(&graph);
    let mut order = Vec::new();

    while let Some(node) = topo.next(&graph) {
        order.push(node);
    }

    order
}

pub fn compute_live_ranges(
    graph: &DiGraph<Node, String>,
    topo_order: &[NodeIndex],
) -> HashMap<NodeIndex, LiveRange> {
    let mut live_ranges = HashMap::new();
    let mut node_to_order: HashMap<NodeIndex, usize> = HashMap::new();

    for (order_pos, &node) in topo_order.iter().enumerate() {
        node_to_order.insert(node, order_pos);
    }

    for (order_pos, &node) in topo_order.iter().enumerate() {
        let label = graph[node].label.clone();

        let out_neighbors: Vec<_> = graph
            .neighbors_directed(node, Direction::Outgoing)
            .collect();

        if out_neighbors.is_empty() {
            live_ranges.insert(
                node,
                LiveRange {
                    node,
                    start: order_pos,
                    end: order_pos,
                    label,
                },
            );
        } else {
            let max_use = out_neighbors
                .iter()
                .filter_map(|&child| node_to_order.get(&child))
                .max()
                .unwrap_or(&order_pos);

            live_ranges.insert(
                node,
                LiveRange {
                    node,
                    start: order_pos,
                    end: *max_use,
                    label,
                },
            );
        }
    }

    live_ranges
}

pub fn build_interference_graph(graph: &DiGraph<Node, String>) -> InterferenceGraph {
    let topo_order = compute_topological_order(graph);
    let live_ranges = compute_live_ranges(graph, &topo_order);

    let mut interference_graph = petgraph::graphmap::UnGraphMap::new();

    for &node in graph.node_indices().collect::<Vec<_>>().iter() {
        interference_graph.add_node(node);
    }

    let nodes: Vec<NodeIndex> = live_ranges.keys().copied().collect();

    for i in 0..nodes.len() {
        for j in (i + 1)..nodes.len() {
            let node_i = nodes[i];
            let node_j = nodes[j];

            let range_i = &live_ranges[&node_i];
            let range_j = &live_ranges[&node_j];

            if ranges_overlap(range_i, range_j) {
                interference_graph.add_edge(node_i, node_j, ());
            }
        }
    }

    InterferenceGraph {
        graph: interference_graph,
        live_ranges,
    }
}

fn ranges_overlap(r1: &LiveRange, r2: &LiveRange) -> bool {
    !(r1.end < r2.start || r2.end < r1.start)
}

pub fn find_bottlenecks(
    interference_graph: &InterferenceGraph,
    original_graph: &DiGraph<Node, String>,
    match_paper: bool,
) -> Vec<BottleneckInfo> {
    let mut bottlenecks = Vec::new();

    for (&node, range) in &interference_graph.live_ranges {
        let lifetime = if range.end >= range.start {
            range.end - range.start
        } else {
            0
        };

        // Every node's output is a discrete physical droplet — whether freshly dispensed from
        // a reactant reservoir or produced by a mix — and can only be consumed once. So any
        // node with lifetime > 0 (i.e. it has at least one consumer) is a duplication candidate,
        // not just `mix` nodes.
        if lifetime > 0 {
            let depth = compute_depth(original_graph, node);

            let interference_degree = interference_graph.graph.neighbors(node).count();

            if match_paper && interference_degree == 0 {
                continue;
            }

            bottlenecks.push(BottleneckInfo {
                node,
                lifetime,
                depth,
                interference_degree,
                label: range.label.clone(),
                start: range.start,
                end: range.end,
            });
        }
    }

    bottlenecks.sort_by(|a, b| b.lifetime.cmp(&a.lifetime));
    bottlenecks
}

fn compute_depth(graph: &DiGraph<Node, String>, node: NodeIndex) -> usize {
    let mut depth = 0;
    let mut visited = HashSet::new();
    let mut stack = vec![(node, 0)];

    while let Some((current, current_depth)) = stack.pop() {
        if visited.contains(&current) {
            continue;
        }
        visited.insert(current);
        depth = depth.max(current_depth);

        for child in graph.neighbors_directed(current, Direction::Outgoing) {
            stack.push((child, current_depth + 1));
        }
    }

    depth
}

#[derive(Debug, Clone)]
pub struct BottleneckInfo {
    pub node: NodeIndex,
    pub lifetime: usize,
    pub depth: usize,
    pub interference_degree: usize,
    pub label: String,
    pub start: usize,
    pub end: usize,
}
