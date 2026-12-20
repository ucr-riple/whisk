mod cmd;

use clap::Parser;
use cmd::{Args, ExtractorArg};
use fluido_core::{Config, Extractor, LogConfig, MixerGenerationConfig, MixerGenerator};
use fluido_types::{cost::CostConfig, fluid::{Concentration, Fluid}};

fn main() -> anyhow::Result<()> {
    let args = Args::try_parse()?;
    handle_args(args)?;
    Ok(())
}

fn handle_args(args: Args) -> anyhow::Result<()> {
    println!(
        "Starting to equality saturation, this will take ~{} seconds to finish.",
        args.time_limit
    );
    let target_concentrations: Vec<Concentration> =
        args.target_concentration.iter().map(|&c| Concentration::from(c)).collect();
    let input_space = args
        .input_space
        .iter()
        .map(|input_concentration| {
            let conc = Concentration::from(*input_concentration);
            //TODO: Actually parse fluid vol from user.
            Fluid::new(conc, 1.0.into())
        })
        .collect::<Vec<_>>();
    let config = Config::from(args);

    if let [target_concentration] = target_concentrations.as_slice() {
        return single_target(config, target_concentration.clone(), &input_space);
    }

    let design =
        fluido_core::search_multi_target_mixer_design(config, &target_concentrations, &input_space)?;
    for output in &design.outputs {
        println!("target {}: {}", output.concentration, output.mixer_expr);
    }
    let regularized = design.regularized_cost;
    println!("strategy: {:?}", design.strategy);
    println!("joint cost: {} ({} mixes)", design.cost, design.mixes);
    println!(
        "regularized cost: {} ({} mixes, {} reactants, {} storage)",
        regularized.total, regularized.mixes, regularized.reactants, regularized.storage
    );
    println!("regularized mixer graph:\n{}", design.regularized_dot);
    Ok(())
}

fn single_target(
    config: Config,
    target_concentration: Concentration,
    input_space: &[Fluid],
) -> anyhow::Result<()> {
    let mixer_design =
        fluido_core::search_mixer_design(config, target_concentration, input_space)?;

    println!("best expr: {}", mixer_design.mixer_expr());
    println!("cost: {}", mixer_design.cost());
    match mixer_design.storage_units_needed() {
        Some(units) => println!("need at least {} storage units.", units),
        None => println!(
            "storage-unit allocation skipped (rebuild with `--features regalloc` to enable z3)."
        ),
    }

    Ok(())
}

impl From<Args> for Config {
    fn from(value: Args) -> Self {
        let time_limit = value.time_limit;

        let extractor = match value.extractor {
            ExtractorArg::Greedy => Extractor::Greedy,
            ExtractorArg::Dp => Extractor::Dp,
        };
        let mixer_generation_config =
            MixerGenerationConfig::new(time_limit, MixerGenerator::EqualitySaturation)
                .with_extractor(extractor);
        let logging_config = LogConfig::new(
            value.show_dot,
            value.show_ir,
            value.show_liveness,
            value.show_interference,
        );

        let cost_config =
            CostConfig::new(value.mixing_unit_cost, value.reactant_cost, value.storage_unit_cost);
        Config::new(mixer_generation_config, logging_config, cost_config)
    }
}
