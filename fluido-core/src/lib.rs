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
}

impl MixerGenerationConfig {
    pub fn new(time_limit: u64, generator: MixerGenerator) -> Self {
        Self {
            time_limit,
            generator,
        }
    }
}

/// Generate a mixer for the target_concentration from input space.
fn generate_mixer_sequence(
    target_concentration: Concentration,
    input_space: &[Fluid],
    time_limit: u64,
    mixer_generator: MixerGenerator,
    cost_config: CostConfig,
) -> Result<Sequence, MixerGenerationError> {
    match mixer_generator {
        MixerGenerator::EqualitySaturation => {
            let generated_mixer_sequence = fluido_generation::saturate_with_cost(
                target_concentration,
                time_limit,
                input_space,
                cost_config,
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

/// A single mixer graph that produces several target concentrations.
pub struct MultiTargetDesign {
    pub outputs: Vec<TargetOutput>,
    /// Exact cost of building every target once, priced as `mixer_graph_dot` is built (before
    /// regularization's storage-driven changes).
    pub cost: f64,
    pub mixes: u64,
    /// The shared mixer graph before regularization. Each target's droplet goes to a node
    /// labeled `output <concentration>`.
    pub mixer_graph_dot: String,
    /// The mixer graph after regularization: a valid 1:1 mixing graph in which every mix feeds
    /// at most two consumers and every dispense one, counting each output as a consumer.
    pub regularized_dot: String,
}

/// Searches one mixer graph that produces every concentration in `target_concentrations`,
/// sharing intermediates between targets wherever that lowers the cost.
pub fn search_multi_target_mixer_design(
    config: Config,
    target_concentrations: &[Concentration],
    input_space: &[Fluid],
) -> Result<MultiTargetDesign, FluidoError> {
    // Equality saturation is the only generator.
    let MixerGenerator::EqualitySaturation = config.generation.generator;
    let sequence = fluido_generation::saturate_multi_with_cost(
        target_concentrations,
        config.generation.time_limit,
        input_space,
        config.cost,
    )?;

    let mixer_exprs: Vec<String> = sequence.best_exprs.iter().map(|e| format!("{e}")).collect();
    let exprs = mixer_exprs
        .iter()
        .map(|expr| Expr::parse(expr))
        .collect::<Result<Vec<_>, _>>()?;
    let targets: Vec<(Concentration, Expr)> =
        target_concentrations.iter().cloned().zip(exprs).collect();
    let mixer_graph_dot = Graph::from_targets(&targets).dot();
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

    let outputs = target_concentrations
        .iter()
        .zip(mixer_exprs)
        .map(|(concentration, mixer_expr)| TargetOutput {
            concentration: concentration.clone(),
            mixer_expr,
        })
        .collect();
    Ok(MultiTargetDesign {
        outputs,
        cost: sequence.cost,
        mixes: sequence.mixes,
        mixer_graph_dot,
        regularized_dot,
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

    let mixer_sequence = generate_mixer_sequence(
        target_concentration,
        input_space,
        time_limit,
        mixer_generator,
        config.cost,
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
