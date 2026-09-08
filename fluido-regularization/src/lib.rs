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
