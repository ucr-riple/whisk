#![allow(dead_code)]

mod dot_parser;
mod graph_transform;
mod interference;
mod optimizer;

use dot_parser::{build_petgraph, parse_dot};
use fluido_types::cost::CostConfig;
use graph_transform::{apply_optimizations, export_dot_graph};
use optimizer::analyze_graph;

pub use interference::StorageModel;
pub type CostParams = CostConfig;

#[derive(Debug, Clone)]
pub struct RegularizationConfig {
    pub cost_params: CostParams,
    pub storage_model: StorageModel,
    pub match_paper: bool,
}

impl Default for RegularizationConfig {
    fn default() -> Self {
        Self {
            cost_params: CostConfig::default(),
            storage_model: StorageModel::Dfs,
            match_paper: false,
        }
    }
}

pub fn regularize_dot(dot: &str) -> Result<String, String> {
    regularize_dot_with_config(dot, RegularizationConfig::default())
}

pub fn regularize_dot_with_config(
    dot: &str,
    config: RegularizationConfig,
) -> Result<String, String> {
    let dot_graph = parse_dot(dot)?;
    let graph = build_petgraph(&dot_graph);
    let report = analyze_graph(
        &graph,
        Some(config.cost_params),
        config.storage_model,
        config.match_paper,
    );

    let optimized_graph = apply_optimizations(&graph, &report.decisions);

    Ok(export_dot_graph(&optimized_graph))
}

#[cfg(test)]
mod tests {
    use super::*;
    use petgraph::visit::EdgeRef;
    use petgraph::Direction;

    fn assert_all_mix_nodes_have_two_inputs(dot: &str) {
        let graph = build_petgraph(&parse_dot(dot).unwrap());
        for node in graph.node_indices() {
            if graph[node].label == "mix" {
                let input_count = graph
                    .edges_directed(node, Direction::Incoming)
                    .map(|edge| edge.source())
                    .count();
                assert_eq!(
                    input_count, 2,
                    "mix node {} has {input_count} inputs",
                    node.index()
                );
            }
        }
    }

    #[test]
    fn regularizes_fluido_style_dot() {
        let dot = r#"digraph {
    0 [ label = mix]
    1 [ label = mix]
    2 [ label = (0,1)]
    3 [ label = (1,1)]
    4 [ label = mix]
    5 [ label = (0,1)]
    6 [ label = (1,1)]
    1 -> 0 [ label = "()"]
    4 -> 0 [ label = "()"]
    2 -> 1 [ label = "()"]
    3 -> 1 [ label = "()"]
    5 -> 4 [ label = "()"]
    6 -> 4 [ label = "()"]
}"#;

        let regularized = regularize_dot(dot).unwrap();

        assert!(regularized.starts_with("digraph {\n"));
        assert!(regularized.contains("label = \"mix\""));
        assert!(regularized.contains("label = \"(0,1)\""));
        assert_all_mix_nodes_have_two_inputs(&regularized);
    }

    #[test]
    fn regularization_preserves_parallel_uses_as_separate_mix_inputs() {
        let dot = r#"digraph {
    0 [ label = mix]
    1 [ label = mix]
    2 [ label = (0,1)]
    3 [ label = (1,1)]
    1 -> 0 [ label = "()"]
    1 -> 0 [ label = "()"]
    2 -> 1 [ label = "()"]
    3 -> 1 [ label = "()"]
}"#;

        let regularized = regularize_dot(dot).unwrap();

        assert_all_mix_nodes_have_two_inputs(&regularized);
    }
}

#[cfg(test)]
mod pipeline_tests {
    use super::*;

    #[test]
    fn storage_cost_changes_mix_count() {
        let dot = r#"digraph {
    0 [ label = mix]
    1 [ label = (fluid 0.0 1.0)]
    2 [ label = mix]
    3 [ label = mix]
    4 [ label = mix]
    5 [ label = mix]
    6 [ label = mix]
    7 [ label = mix]
    8 [ label = mix]
    9 [ label = (fluid 1.0 1.0)]
    1 -> 8 [ label = "()"]
    9 -> 8 [ label = "()"]
    8 -> 7 [ label = "()"]
    1 -> 7 [ label = "()"]
    7 -> 6 [ label = "()"]
    9 -> 6 [ label = "()"]
    6 -> 5 [ label = "()"]
    9 -> 5 [ label = "()"]
    1 -> 4 [ label = "()"]
    5 -> 4 [ label = "()"]
    4 -> 3 [ label = "()"]
    1 -> 3 [ label = "()"]
    3 -> 2 [ label = "()"]
    9 -> 2 [ label = "()"]
    1 -> 0 [ label = "()"]
    2 -> 0 [ label = "()"]
}"#;

        let mix_count = |dot: &str| dot.lines().filter(|l| l.contains("label = \"mix\"")).count();

        let low = regularize_dot_with_config(dot, RegularizationConfig {
            cost_params: fluido_types::cost::CostConfig::new(1.0, 0.0, 0.1),
            ..Default::default()
        }).unwrap();

        let high = regularize_dot_with_config(dot, RegularizationConfig {
            cost_params: fluido_types::cost::CostConfig::new(1.0, 0.0, 10.0),
            ..Default::default()
        }).unwrap();

        println!("low  cost → mix count: {}", mix_count(&low));
        println!("high cost → mix count: {}", mix_count(&high));

        assert!(mix_count(&high) >= mix_count(&low),
            "high storage cost should produce >= mix nodes (duplication preferred)");
    }
}
