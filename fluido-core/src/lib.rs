pub use fluido_generation::Extractor;
use fluido_generation::Sequence;
use fluido_ir::{graph::Graph, ir_builder::IRBuilder};
#[cfg(feature = "regalloc")]
use fluido_ir::{
    analysis::liveness::LivenessAnalysis,
    ir::IROp,
    pass_manager::IRPassManager,
    regalloc::interference_graph::{InterferenceGraph, InterferenceGraphBuilder},
};
use fluido_parse::parser::Parse;
#[cfg(feature = "regalloc")]
use fluido_types::error::InterefenceGraphGenerationError;
use fluido_types::{
    cost::CostConfig,
    error::{FluidoError, IRGenerationError, MixerGenerationError},
    expr::Expr,
    fluid::{Concentration, Fluid},
};

/// A mixer generator for a specific target concentration from a given input space.
pub struct MixerDesign {
    mixer_expr: String,
    cost: f64,
    /// The mixer's computation graph after regularization: every node's output (reactant or
    /// mix) is used by at most one consumer, duplicated as needed. See fluido-regularization.
    regularized_dot: String,
    /// Minimum storage units needed, computed via z3 graph coloring. `None` when the crate is
    /// built without the `regalloc` feature (the default), i.e. generation/IR only.
    storage_units_needed: Option<u64>,
}

impl MixerDesign {
    pub fn mixer_expr(&self) -> &str {
        &self.mixer_expr
    }

    pub fn cost(&self) -> f64 {
        self.cost
    }

    pub fn regularized_dot(&self) -> &str {
        &self.regularized_dot
    }

    pub fn storage_units_needed(&self) -> Option<u64> {
        self.storage_units_needed
    }
}

/// General configuration for fluido. Contains configuration settings for:
///  - Mixer generation
///  - Logging
///  - Cost
#[derive(Debug, Clone)]
pub struct Config {
    generation: MixerGenerationConfig,
    logging: LogConfig,
    cost: CostConfig,
}

impl Config {
    pub fn new(generation: MixerGenerationConfig, logging: LogConfig, cost: CostConfig) -> Self {
        Self {
            generation,
            logging,
            cost,
        }
    }
}

/// Settings for controlling various logging options.
#[derive(Debug, Clone)]
pub struct LogConfig {
    show_mixer_graph: bool,
    show_ir: bool,
    show_liveness: bool,
    show_interference_graph: bool,
}

impl LogConfig {
    pub fn new(
        show_mixer_graph: bool,
        show_ir: bool,
        show_liveness: bool,
        show_interference_graph: bool,
    ) -> Self {
        Self {
            show_mixer_graph,
            show_ir,
            show_liveness,
            show_interference_graph,
        }
    }
    pub fn silent() -> Self {
        Self {
            show_mixer_graph: false,
            show_ir: false,
            show_liveness: false,
            show_interference_graph: false,
        }
    }
}

/// Different types of mixer generation handlers.
///
/// Currently fluido only supports equality saturation for mixer generation but it will eventually
/// add support for heuristics to generate initial mixer.
#[derive(Debug, Clone)]
pub enum MixerGenerator {
    EqualitySaturation,
}

#[derive(Debug, Clone)]
pub struct MixerGenerationConfig {
    time_limit: u64,
    generator: MixerGenerator,
    extractor: Extractor,
}

impl MixerGenerationConfig {
    pub fn new(time_limit: u64, generator: MixerGenerator) -> Self {
        Self {
            time_limit,
            generator,
            extractor: Extractor::default(),
        }
    }

    pub fn with_extractor(mut self, extractor: Extractor) -> Self {
        self.extractor = extractor;
        self
    }
}

/// Generate a mixer for the target_concentration from input space.
fn generate_mixer_sequence(
    target_concentration: Concentration,
    input_space: &[Fluid],
    time_limit: u64,
    mixer_generator: MixerGenerator,
    cost_config: CostConfig,
    extractor: Extractor,
) -> Result<Sequence, MixerGenerationError> {
    match mixer_generator {
        MixerGenerator::EqualitySaturation => {
            let generated_mixer_sequence = fluido_generation::saturate_with_cost(
                target_concentration,
                time_limit,
                input_space,
                cost_config,
                extractor,
            )?;
            Ok(generated_mixer_sequence)
        }
    }
}

/// Generates a `mixer-graph` from expr.
fn generate_graph(sequence: Sequence) -> Result<Graph, IRGenerationError> {
    let best_expr = sequence.best_expr;
    let expr_str = format!("{best_expr}");
    let expr = Expr::parse(&expr_str)?;
    Ok(Graph::from(&expr))
}

/// Generates interference graph from flat ir.
#[cfg(feature = "regalloc")]
fn generate_interference_graph(
    ir_ops: Vec<IROp>,
    show_liveness: bool,
) -> Result<InterferenceGraph, InterefenceGraphGenerationError> {
    let mut ir_pass_manager = IRPassManager::new(ir_ops.clone(), vec![]);
    let liveness_analysis = LivenessAnalysis::default();
    ir_pass_manager.register_analysis_pass(&liveness_analysis);

    let analysis_results = ir_pass_manager.apply_analysis_passes();
    let liveness_result = &analysis_results
        .get("liveness")
        .ok_or(InterefenceGraphGenerationError::MissingLivenessAnalysis)?;
    if show_liveness {
        // Print liveness analysis result with flat-ir next to it.
        println!("ix  |  ir  |  live vreg set |");
        for (ix, (ir, liveset)) in ir_ops.iter().zip(&liveness_result.sets_per_ir).enumerate() {
            println!("{} : {} --- {:?}", ix, ir, liveset)
        }
    }

    let intereference_graph_builder = InterferenceGraphBuilder::new(&liveness_result.sets_per_ir);
    let interference_graph = intereference_graph_builder.build();

    Ok(interference_graph)
}

/// One target of a multi-target design.
pub struct TargetOutput {
    pub concentration: Concentration,
    /// The target's expression; subexpressions it shares with other targets are spelled out in
    /// full here but are one set of nodes in the mixer graph.
    pub mixer_expr: String,
}

/// How a multi-target design was put together.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MultiTargetStrategy {
    /// One sub-DAG extracted for all targets together (`find_best_multi`): intermediates are
    /// chosen to be shared.
    Joint,
    /// Each target's own best design, built into one graph: only structurally identical mixes
    /// are shared.
    Merged,
}

/// What a regularized mixer graph costs: its mixes, reactant dispenses and storage modules
/// (the minimum peak over mix orders when known, else an achievable upper bound).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GraphCost {
    pub mixes: usize,
    pub reactants: usize,
    pub storage: usize,
    pub total: f64,
}

/// Prices a regularized mixer graph under `cost`.
pub fn regularized_cost(dot: &str, cost: &CostConfig) -> Result<GraphCost, FluidoError> {
    let storage = fluido_regularization::storage_bounds_dot(dot)
        .map_err(IRGenerationError::ParseError)?
        .measure();
    let (mut mixes, mut reactants) = (0, 0);
    for line in dot.lines().filter(|line| !line.contains("->")) {
        let Some((_, label)) = line.split_once("[ label = ") else {
            continue;
        };
        let label = label.trim_end().trim_end_matches(']').trim_matches('"');
        if label == "mix" {
            mixes += 1;
        } else if label.starts_with("(fluid 1.0 ") {
            reactants += 1;
        }
    }
    let total = mixes as f64 * cost.mixing_unit_cost
        + reactants as f64 * cost.reactant_cost
        + storage as f64 * cost.storage_unit_cost;
    Ok(GraphCost { mixes, reactants, storage, total })
}

/// A single mixer graph that produces several target concentrations.
pub struct MultiTargetDesign {
    pub strategy: MultiTargetStrategy,
    pub outputs: Vec<TargetOutput>,
    /// Cost of the mixer graph before regularization: its mixes and reactant dispenses, priced
    /// the way the extractor prices them (no storage).
    pub cost: f64,
    pub mixes: u64,
    /// The shared mixer graph before regularization. Each target's droplet goes to a node
    /// labeled `output <concentration>`.
    pub mixer_graph_dot: String,
    /// The mixer graph after regularization: a valid 1:1 mixing graph in which every mix feeds
    /// at most two consumers and every dispense one, counting each output as a consumer.
    pub regularized_dot: String,
    /// What `regularized_dot` costs, storage included.
    pub regularized_cost: GraphCost,
}

/// Searches one mixer graph that produces every concentration in `target_concentrations`:
/// the cheaper, after regularization, of the joint and merged designs (see
/// `multi_target_candidates`). On a tie the joint design is kept.
pub fn search_multi_target_mixer_design(
    config: Config,
    target_concentrations: &[Concentration],
    input_space: &[Fluid],
) -> Result<MultiTargetDesign, FluidoError> {
    let show = config.logging.show_mixer_graph;
    let candidates = multi_target_candidates(config, target_concentrations, input_space)?;
    let best = candidates
        .into_iter()
        .reduce(|best, next| {
            if next.regularized_cost.total < best.regularized_cost.total {
                next
            } else {
                best
            }
        })
        .expect("two candidates");
    if show {
        println!("{}", best.mixer_graph_dot);
        println!("{}", best.regularized_dot);
    }
    Ok(best)
}

/// Both multi-target designs, each built into one mixer graph and regularized: the joint
/// design first, then the merged one. Both come from one saturated e-graph.
pub fn multi_target_candidates(
    config: Config,
    target_concentrations: &[Concentration],
    input_space: &[Fluid],
) -> Result<Vec<MultiTargetDesign>, FluidoError> {
    // Equality saturation is the only generator.
    let MixerGenerator::EqualitySaturation = config.generation.generator;
    let sequence = fluido_generation::saturate_multi_with_cost(
        target_concentrations,
        config.generation.time_limit,
        input_space,
        config.cost,
        config.generation.extractor,
    )?;
    [
        (MultiTargetStrategy::Joint, &sequence.best_exprs),
        (MultiTargetStrategy::Merged, &sequence.solo_exprs),
    ]
    .into_iter()
    .map(|(strategy, exprs)| {
        let mixer_exprs: Vec<String> = exprs.iter().map(|e| format!("{e}")).collect();
        build_multi_target_design(strategy, target_concentrations, mixer_exprs, &config.cost)
    })
    .collect()
}

fn build_multi_target_design(
    strategy: MultiTargetStrategy,
    target_concentrations: &[Concentration],
    mixer_exprs: Vec<String>,
    cost: &CostConfig,
) -> Result<MultiTargetDesign, FluidoError> {
    let exprs = mixer_exprs
        .iter()
        .map(|expr| Expr::parse(expr))
        .collect::<Result<Vec<_>, _>>()?;
    let targets: Vec<(Concentration, Expr)> =
        target_concentrations.iter().cloned().zip(exprs).collect();
    let graph = Graph::from_targets(&targets);
    let (graph_cost, mixes) = graph.price(cost);
    let mixer_graph_dot = graph.dot();
    let regularized_dot = fluido_regularization::regularize_dot_with_config(
        &mixer_graph_dot,
        fluido_regularization::RegularizationConfig {
            cost_params: *cost,
            ..Default::default()
        },
    )
    .map_err(|e| IRGenerationError::ParseError(e.to_string()))?;
    let regularized_cost = regularized_cost(&regularized_dot, cost)?;

    let outputs = target_concentrations
        .iter()
        .zip(mixer_exprs)
        .map(|(concentration, mixer_expr)| TargetOutput {
            concentration: concentration.clone(),
            mixer_expr,
        })
        .collect();
    Ok(MultiTargetDesign {
        strategy,
        outputs,
        cost: graph_cost,
        mixes,
        mixer_graph_dot,
        regularized_dot,
        regularized_cost,
    })
}

/// Searches a mixer design which is:
///  1- Valid in terms of the inputs it is using.
///  2- Uses minimum number of storage units. (IN-PROGRESS)
pub fn search_mixer_design(
    config: Config,
    target_concentration: Concentration,
    input_space: &[Fluid],
) -> Result<MixerDesign, FluidoError> {
    let mixer_generator = config.generation.generator;
    let time_limit = config.generation.time_limit;
    let extractor = config.generation.extractor;

    let mixer_sequence = generate_mixer_sequence(
        target_concentration,
        input_space,
        time_limit,
        mixer_generator,
        config.cost,
        extractor,
    )?;

    let expr_str = format!("{}", mixer_sequence.best_expr);
    let cost = mixer_sequence.cost;

    let graph = generate_graph(mixer_sequence)?;
    let mixer_graph_dot = graph.dot();
    let regularized_dot = fluido_regularization::regularize_dot_with_config(
        &mixer_graph_dot,
        fluido_regularization::RegularizationConfig {
            cost_params: config.cost,
            ..Default::default()
        },
    )
    .map_err(|e| IRGenerationError::ParseError(e.to_string()))?;
    if config.logging.show_mixer_graph {
        println!("{mixer_graph_dot}");
        println!("{regularized_dot}");
    }

    let mut ir_builder = IRBuilder::default();
    let ir_ops = ir_builder.build_ir(graph);
    if config.logging.show_ir {
        for (op_index, op) in ir_ops.iter().enumerate() {
            println!("{} : {}", op_index, op)
        }
    }

    // Everything past here (interference graph + storage-unit coloring) needs z3, so it only runs
    // when built with the `regalloc` feature. The default build stops at generation/IR.
    #[cfg(feature = "regalloc")]
    let storage_units_needed = {
        let interference_graph =
            generate_interference_graph(ir_ops, config.logging.show_liveness)?;
        if config.logging.show_interference_graph {
            println!("{}", interference_graph.dot());
        }
        Some(interference_graph.find_min_color_count())
    };
    #[cfg(not(feature = "regalloc"))]
    let storage_units_needed = None;

    let mixer_design = MixerDesign {
        mixer_expr: expr_str,
        cost,
        regularized_dot,
        storage_units_needed,
    };
    Ok(mixer_design)
}
