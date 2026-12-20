use clap::{Parser, ValueEnum};

#[derive(ValueEnum, Debug, Clone, Copy)]
pub enum ExtractorArg {
    /// One best sub-design per concentration, then local refinement.
    Greedy,
    /// Dynamic programming over the droplets still owed: exact, droplet reuse included.
    Dp,
}

/// Searching a mixer configuration from given input space and target concantration.
#[derive(Parser, Debug)]
#[command(version, about, long_about = None)]
pub struct Args {
    /// Target concentration. Repeat it to build one mixer graph that produces every target:
    /// `--target-concentration 0.01953125 --target-concentration 0.12109375`
    #[arg(long, required = true)]
    pub target_concentration: Vec<f64>,

    /// Input space, intial concentrations at hand.
    /// example_input: `--input-space 0 --input-space 0.4`
    #[arg(long)]
    pub input_space: Vec<f64>,

    /// Time limit in seconds.
    #[arg(long)]
    pub time_limit: u64,

    /// How the design is extracted from the saturated e-graph.
    #[arg(long, value_enum, default_value = "greedy")]
    pub extractor: ExtractorArg,

    /// Show dot output of the produced mixer graph
    #[arg(long)]
    pub show_dot: bool,

    /// Show flat ir output of the produced mixer.
    #[arg(long)]
    pub show_ir: bool,

    /// Show liveness analysis over the flat-ir produced.
    #[arg(long)]
    pub show_liveness: bool,

    /// Show interference graph for the produced flat-ir.
    #[arg(long)]
    pub show_interference: bool,

    /// Cost of one mix operation, used by regularization.
    #[arg(long, default_value_t = 1.0)]
    pub mixing_unit_cost: f64,

    /// Cost per reactant input, used by regularization. When non-zero, also activates the
    /// DAG-aware extractor. 0 = tree extraction (default).
    #[arg(long, default_value_t = 0.0)]
    pub reactant_cost: f64,

    /// Cost per storage unit, used by regularization's sharing/duplication decisions.
    #[arg(long, default_value_t = 3.0)]
    pub storage_unit_cost: f64,
}
