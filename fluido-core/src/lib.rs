use fluido_generation::Sequence;
use fluido_ir::{
    analysis::liveness::LivenessAnalysis,
    graph::Graph,
    ir::IROp,
    ir_builder::IRBuilder,
    pass_manager::IRPassManager,
    regalloc::interference_graph::{InterferenceGraph, InterferenceGraphBuilder},
};
use fluido_parse::parser::Parse;
use fluido_types::{
    cost::CostConfig,
    error::{
        FluidoError, IRGenerationError, InterefenceGraphGenerationError, MixerGenerationError,
    },
    expr::Expr,
    fluid::{Concentration, Fluid},
};

/// A mixer generator for a specific target concentration from a given input space.
pub struct MixerDesign {
    mixer_expr: String,
    cost: f64,
    storage_units_needed: u64,
}

impl MixerDesign {
    pub fn mixer_expr(&self) -> &str {
        &self.mixer_expr
    }

    pub fn cost(&self) -> f64 {
        self.cost
    }

    pub fn storage_units_needed(&self) -> u64 {
        self.storage_units_needed
    }
}

/// General configuration for fluido. Contains configuration settings for:
///  - Mixer generation
///  - Logging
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
            fluido_generation::saturate_with_cost(
                target_concentration,
                time_limit,
                input_space,
                cost_config,
            )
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
    if config.logging.show_mixer_graph {
        println!("{mixer_graph_dot}");
    }

    let mut ir_builder = IRBuilder::default();
    let ir_ops = ir_builder.build_ir(graph);
    if config.logging.show_ir {
        for (op_index, op) in ir_ops.iter().enumerate() {
            println!("{} : {}", op_index, op)
        }
    }

    let interference_graph = generate_interference_graph(ir_ops, config.logging.show_liveness)?;
    if config.logging.show_interference_graph {
        println!("{}", interference_graph.dot());
    }

    let min_needed_color = interference_graph.find_min_color_count();

    if config.logging.show_mixer_graph {
        let regularized_dot = fluido_regularization::regularize_dot_with_config(
            &mixer_graph_dot,
            fluido_regularization::RegularizationConfig {
                cost_params: config.cost,
                ..Default::default()
            },
        )
        .map_err(|e| IRGenerationError::ParseError(e.to_string()))?;
        println!("{regularized_dot}");
    }

    let mixer_design = MixerDesign {
        mixer_expr: expr_str,
        cost,
        storage_units_needed: min_needed_color,
    };
    Ok(mixer_design)
}

#[cfg(test)]
mod tests {
    use egg::RecExpr;
    use fluido_generation::{MixLang, Sequence};

    use super::*;

    #[test]
    fn synthetic_best_term_graph_dot_flows_into_regularization() {
        let zero = "(fluid 0.0 1.0)";
        let one = "(fluid 1.0 1.0)";
        let reusable_mix = format!("(mix {zero} {one})");
        let n21 = reusable_mix.clone();
        let n14 = format!("(mix {zero} {n21})");
        let n12 = format!("(mix {zero} {n14})");
        let n10 = format!("(mix {zero} {n12})");
        let n8 = format!("(mix {zero} {n10})");
        let n16 = reusable_mix.clone();
        let n7 = format!("(mix {n8} {n16})");
        let n5 = format!("(mix {zero} {n7})");
        let n24 = reusable_mix.clone();
        let n4 = format!("(mix {n5} {n24})");
        let n26 = reusable_mix.clone();
        let n3 = format!("(mix {n4} {n26})");
        let n28 = reusable_mix.clone();
        let n2 = format!("(mix {n3} {n28})");
        let n32 = format!("(mix {one} {zero})");
        let n1 = format!("(mix {n2} {n32})");
        let best_term = format!("(mix {n1} {one})");
        let sequence = Sequence {
            cost: 0.0,
            best_expr: best_term.parse::<RecExpr<MixLang>>().unwrap(),
        };

        let graph = generate_graph(sequence).unwrap();
        let graph_dot = graph.dot();
        let regularized_dot = fluido_regularization::regularize_dot(&graph_dot).unwrap();

        assert!(graph_dot.contains("label = mix"));
        assert!(regularized_dot.contains("label = \"mix\""));
        assert!(regularized_dot.contains("label = \"(0,1)\""));
        assert!(regularized_dot.contains("label = \"(1,1)\""));
    }
}
