use petgraph::graph::{DiGraph, NodeIndex};
use petgraph::visit::EdgeRef;
use petgraph::Direction;
use std::collections::{HashMap, HashSet, VecDeque};

use crate::dot_parser::Node;
use crate::optimizer::DuplicationDecision;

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

    // Remove unreachable nodes (from single-consumer duplication)
    remove_unreachable_nodes(&mut optimized_graph);

    optimized_graph
}

fn remove_unreachable_nodes(graph: &mut DiGraph<Node, String>) {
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

    // Remove unreachable nodes
    let all_nodes: Vec<NodeIndex> = graph.node_indices().collect();
    for node in all_nodes {
        if !reachable.contains(&node) {
            graph.remove_node(node);
        }
    }
}

fn apply_duplication(graph: &mut DiGraph<Node, String>, root: NodeIndex) {
    let consumers: Vec<_> = graph
        .edges_directed(root, Direction::Outgoing)
        .map(|edge| (edge.id(), edge.target()))
        .collect();

    if consumers.is_empty() {
        return;
    }

    let subgraph_nodes = collect_subgraph(graph, root);

    // For each consumer (starting from second for multi-consumer, or first for single-consumer long-edge optimization)
    let start_idx = if consumers.len() > 1 { 1 } else { 0 };

    for (_i, &(edge_to_replace, consumer)) in consumers.iter().enumerate().skip(start_idx) {
        let node_map = duplicate_subgraph(graph, &subgraph_nodes);

        let new_root = node_map[&root];

        // Replace this edge, not every edge between the same pair. Parallel edges
        // represent separate uses of the same value by one mix node.
        graph.remove_edge(edge_to_replace);

        graph.add_edge(new_root, consumer, "()".to_string());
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
