use petgraph::graph::{DiGraph, NodeIndex};
use petgraph::visit::EdgeRef;
use petgraph::Direction;
use std::collections::{HashMap, HashSet, VecDeque};

use crate::dot_parser::Node;
use crate::optimizer::DuplicationDecision;

/// Mixing and splitting happen in the same physical step: a mix's two input droplets come out
/// as two output droplets of the same (averaged) concentration and volume, so one mix instance
/// already serves up to 2 consumers for free. A reactant dispense has no such bonus — one
/// dispense is one droplet.
fn capacity_of(node: &Node) -> usize {
    if node.label == "mix" {
        2
    } else {
        1
    }
}

pub fn apply_optimizations(
    graph: &DiGraph<Node, String>,
    decisions: &[DuplicationDecision],
) -> DiGraph<Node, String> {
    let mut optimized_graph = graph.clone();

    for decision in decisions {
        if decision.should_duplicate {
            apply_duplication(&mut optimized_graph, decision.bottleneck.node);
        }
    }

    // Correctness pass: no node may feed more consumers than its physical capacity (2 for a
    // mix's paired outputs, 1 for a reactant dispense). Duplicating a bottleneck's subgraph can
    // clone ancestor nodes that were themselves over capacity (a "diamond" converging back into
    // the bottleneck, or a reactant reused by several bottlenecks), and those clones have no
    // entry in `decisions`. Keep duplicating any node left over capacity until none remain.
    loop {
        let over_capacity = optimized_graph.node_indices().find(|&n| {
            let capacity = capacity_of(&optimized_graph[n]);
            optimized_graph
                .neighbors_directed(n, Direction::Outgoing)
                .count()
                > capacity
        });

        match over_capacity {
            Some(node) => apply_duplication(&mut optimized_graph, node),
            None => break,
        }
    }

    // Remove unreachable nodes (from single-consumer duplication)
    remove_unreachable_nodes(&mut optimized_graph);

    optimized_graph
}

fn remove_unreachable_nodes(graph: &mut DiGraph<Node, String>) {
    // A multi-target graph names its outputs: keep everything any of them needs.
    let marked: Vec<NodeIndex> = graph.node_indices().filter(|&n| graph[n].is_output()).collect();
    if !marked.is_empty() {
        let reachable = collect_ancestors(graph, &marked);
        graph.retain_nodes(|_, n| reachable.contains(&n));
        return;
    }

    // Find output node (no outgoing edges, most incoming dependencies)
    let outputs: Vec<NodeIndex> = graph
        .node_indices()
        .filter(|&n| graph.neighbors_directed(n, Direction::Outgoing).count() == 0)
        .collect();

    if outputs.is_empty() {
        return;
    }

    // Pick the output that reaches the most nodes (the true final output)
    let output = if outputs.len() == 1 {
        outputs[0]
    } else {
        *outputs
            .iter()
            .max_by_key(|&&n| {
                let mut visited = HashSet::new();
                let mut queue = VecDeque::new();
                queue.push_back(n);
                while let Some(node) = queue.pop_front() {
                    if !visited.insert(node) {
                        continue;
                    }
                    for child in graph.neighbors_directed(node, Direction::Incoming) {
                        queue.push_back(child);
                    }
                }
                visited.len()
            })
            .unwrap()
    };

    // Find all reachable nodes from output
    let mut reachable = HashSet::new();
    let mut queue = VecDeque::new();
    queue.push_back(output);

    while let Some(node) = queue.pop_front() {
        if !reachable.insert(node) {
            continue;
        }
        for child in graph.neighbors_directed(node, Direction::Incoming) {
            queue.push_back(child);
        }
    }

    // Remove unreachable nodes. `retain_nodes` (not a loop of `remove_node` calls over a
    // pre-collected index list) is required for correctness here: `Graph::remove_node` does a
    // swap-remove that reassigns the *last* node's index into the removed slot, so removing
    // nodes one at a time from a snapshot of indices taken before any removal silently drops or
    // corrupts the wrong nodes once earlier removals have shifted things around.
    graph.retain_nodes(|_, n| reachable.contains(&n));
}

/// `roots` and every node they are made from.
fn collect_ancestors(graph: &DiGraph<Node, String>, roots: &[NodeIndex]) -> HashSet<NodeIndex> {
    let mut seen = HashSet::new();
    let mut stack = roots.to_vec();
    while let Some(node) = stack.pop() {
        if seen.insert(node) {
            stack.extend(graph.neighbors_directed(node, Direction::Incoming));
        }
    }
    seen
}

fn apply_duplication(graph: &mut DiGraph<Node, String>, root: NodeIndex) {
    let consumers: Vec<_> = graph
        .edges_directed(root, Direction::Outgoing)
        .map(|edge| (edge.id(), edge.target()))
        .collect();

    if consumers.is_empty() {
        return;
    }

    let capacity = capacity_of(&graph[root]);
    let subgraph_nodes = collect_subgraph(graph, root);

    if consumers.len() > capacity {
        // Over capacity: the existing instance keeps serving its first `capacity` consumers
        // (its natural paired outputs, or its single output for a reactant) untouched. Every
        // consumer beyond that needs another physical instance, which itself yields up to
        // `capacity` more droplets, so the remaining consumers are served in groups of
        // `capacity` — one new instance per group, not one per consumer.
        let mut idx = capacity;
        while idx < consumers.len() {
            let node_map = duplicate_subgraph(graph, &subgraph_nodes);
            let new_root = node_map[&root];

            let end = (idx + capacity).min(consumers.len());
            for &(edge_to_replace, consumer) in &consumers[idx..end] {
                // Replace this edge, not every edge between the same pair. Parallel edges
                // represent separate uses of the same value by one mix node.
                graph.remove_edge(edge_to_replace);
                graph.add_edge(new_root, consumer, "()".to_string());
            }
            idx = end;
        }
    } else {
        // Within capacity: this call is the cost-driven long-edge-benefit case (cheaper to
        // recompute right before use than to hold the value in storage for a long lifetime).
        // Move every current consumer onto a freshly (re-)produced instance; the original
        // becomes unreachable and is pruned by `remove_unreachable_nodes`.
        for &(edge_to_replace, consumer) in &consumers {
            let node_map = duplicate_subgraph(graph, &subgraph_nodes);
            let new_root = node_map[&root];

            graph.remove_edge(edge_to_replace);
            graph.add_edge(new_root, consumer, "()".to_string());
        }
    }
}

fn collect_subgraph(graph: &DiGraph<Node, String>, root: NodeIndex) -> HashSet<NodeIndex> {
    let mut subgraph = HashSet::new();
    let mut queue = VecDeque::new();
    queue.push_back(root);

    while let Some(node) = queue.pop_front() {
        if subgraph.contains(&node) {
            continue;
        }
        subgraph.insert(node);

        for child in graph.neighbors_directed(node, Direction::Incoming) {
            queue.push_back(child);
        }
    }

    subgraph
}

fn duplicate_subgraph(
    graph: &mut DiGraph<Node, String>,
    subgraph_nodes: &HashSet<NodeIndex>,
) -> HashMap<NodeIndex, NodeIndex> {
    let mut node_map = HashMap::new();

    for &old_node in subgraph_nodes {
        let new_node = graph.add_node(graph[old_node].clone());
        node_map.insert(old_node, new_node);
    }

    for &old_node in subgraph_nodes {
        for edge in graph
            .edges_directed(old_node, Direction::Outgoing)
            .map(|e| (e.target(), e.weight().clone()))
            .collect::<Vec<_>>()
        {
            let (target, weight) = edge;
            if let Some(&new_target) = node_map.get(&target) {
                let new_source = node_map[&old_node];
                graph.add_edge(new_source, new_target, weight);
            }
        }
    }

    node_map
}

pub fn export_dot_graph(graph: &DiGraph<Node, String>) -> String {
    let mut output = String::from("digraph {\n");

    for node_idx in graph.node_indices() {
        let node = &graph[node_idx];
        output.push_str(&format!(
            "    {} [ label = \"{}\"]\n",
            node_idx.index(),
            node.label
        ));
    }

    for edge in graph.edge_references() {
        output.push_str(&format!(
            "    {} -> {} [ label = \"{}\"]\n",
            edge.source().index(),
            edge.target().index(),
            edge.weight()
        ));
    }

    output.push_str("}\n");
    output
}
