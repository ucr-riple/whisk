#![allow(dead_code)]

mod dot_parser;
mod duplication;
mod graph_transform;
mod interference;
mod optimizer;
mod split_error;
mod storage;

use dot_parser::{build_petgraph, parse_dot};
use fluido_types::cost::CostConfig;
use graph_transform::{apply_optimizations, export_dot_graph};
use optimizer::analyze_graph;

pub use interference::StorageModel;
pub use duplication::{Duplication, DuplicationConfig, DuplicationOrder};
pub use split_error::{ExpectedSplitError, SplitError, MEASURED_SPLIT_BIAS};
pub use storage::StorageBounds;
pub type CostParams = CostConfig;

/// Lower and upper bounds (and, when cheap, the exact minimum) on the storage modules a mixer
/// graph needs when its mixes run one at a time. See `storage`.
pub fn storage_bounds_dot(dot: &str) -> Result<StorageBounds, String> {
    Ok(storage::storage_bounds(&build_petgraph(&parse_dot(dot)?)))
}

/// How far splits unbalanced by at most `epsilon` can push each target of a mixer graph off its
/// concentration. See `split_error`.
pub fn split_errors_dot(dot: &str, epsilon: f64) -> Result<Vec<SplitError>, String> {
    split_error::split_errors(&build_petgraph(&parse_dot(dot)?), epsilon)
}

/// Mean error under random split errors drawn from `bias` (see `split_error`).
pub fn expected_split_errors_dot(
    dot: &str,
    bias: &[(f64, u32)],
    samples: usize,
    tolerance: f64,
    seed: u64,
) -> Result<Vec<ExpectedSplitError>, String> {
    split_error::expected_split_errors(&build_petgraph(&parse_dot(dot)?), bias, samples, tolerance, seed)
}

/// Duplicates mixes of a mixer graph against unbalanced splits. See `duplication`.
pub fn duplicate_for_split_errors_dot(dot: &str, config: DuplicationConfig) -> Result<Duplication, String> {
    duplication::duplicate_for_split_errors(dot, config)
}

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

    let mut optimized_graph = apply_optimizations(&graph, &report.decisions);
    if !config.match_paper {
        storage::unshare_for_storage(&mut optimized_graph, &config.cost_params);
    }

    Ok(export_dot_graph(&optimized_graph))
}
