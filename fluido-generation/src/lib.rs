use egg::{rewrite as rw, *};
use fluido_types::{
    cost::CostConfig,
    error::MixerGenerationError,
    fluid::{Concentration, Fluid, LimitedFloat, Volume},
};
use std::{collections::HashSet, time::Duration};

mod dp_extractor;
mod extractor;
use dp_extractor::{DpDesign, DpExtractor};
use extractor::GreedyDAGExtractor;

/// How a design is read off the saturated e-graph.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Extractor {
    /// `GreedyDAGExtractor`: one best sub-design per concentration, then local refinement. No
    /// optimality guarantee.
    #[default]
    Greedy,
    /// `DpExtractor`: dynamic programming over the droplets still owed, which is exact including
    /// droplet reuse. If it runs out of states before finding any design, `Greedy` is used.
    Dp,
}

define_language! {
    pub enum MixLang {
        LimitedFloat(LimitedFloat),
        "+" = Add([Id; 2]),
        "-" = Sub([Id; 2]),
        "/" = Div([Id; 2]),
        "*" = Mult([Id; 2]),
        "mix" = Mix([Id; 2]),
        "fluid" = Fluid([Id; 2]),
    }
}
#[derive(Default)]
struct ArithmeticAnalysis;

#[derive(Debug, PartialEq, Eq, Clone)]
enum ArithmeticAnalysisPayload {
    LimitedFloat(LimitedFloat),
    Fluid(Fluid),
    None,
}

impl ArithmeticAnalysisPayload {
    pub fn expect_limited_float(self) -> Option<LimitedFloat> {
        match self {
            ArithmeticAnalysisPayload::LimitedFloat(lf) => Some(lf),
            _ => None,
        }
    }
}

impl MixLang {
    pub fn expect_limited_float(self) -> Option<LimitedFloat> {
        match self {
            MixLang::LimitedFloat(lf) => Some(lf),
            _ => None,
        }
    }
}

impl Analysis<MixLang> for ArithmeticAnalysis {
    type Data = ArithmeticAnalysisPayload;

    fn make(egraph: &EGraph<MixLang, Self>, enode: &MixLang) -> Self::Data {
        match enode {
            MixLang::Mix(mix) => {
                let fluid_a = &egraph[mix[0]];
                let fluid_b = &egraph[mix[1]];

                let fluid_a_conc_id = &fluid_a.nodes[0].children()[0];
                let fluid_a_vol_id = &fluid_a.nodes[0].children()[1];
                let fluid_a_conc = &egraph[*fluid_a_conc_id].nodes[0]
                    .clone()
                    .expect_limited_float();
                let fluid_a_vol = &egraph[*fluid_a_vol_id].nodes[0]
                    .clone()
                    .expect_limited_float();

                let fluid_b_conc_id = &fluid_b.nodes[0].children()[0];
                let fluid_b_vol_id = &fluid_b.nodes[0].children()[1];
                let fluid_b_conc = &egraph[*fluid_b_conc_id].nodes[0]
                    .clone()
                    .expect_limited_float();
                let fluid_b_vol = &egraph[*fluid_b_vol_id].nodes[0]
                    .clone()
                    .expect_limited_float();

                if let (
                    Some(fluid_a_conc),
                    Some(fluid_a_vol),
                    Some(fluid_b_conc),
                    Some(fluid_b_vol),
                ) = (fluid_a_conc, fluid_a_vol, fluid_b_conc, fluid_b_vol)
                {
                    let fluid_a = Fluid::new(fluid_a_conc.clone(), fluid_a_vol.clone());
                    let fluid_b = Fluid::new(fluid_b_conc.clone(), fluid_b_vol.clone());

                    // Every mix is strictly 1 unit : 1 unit, so the result is just the average
                    // concentration. Volume carries no information; pin it to 1.0 so the e-graph
                    // never grows a volume dimension. That dimension (dozens of halved-volume
                    // copies of the whole concentration space) was the main saturation blowup and
                    // it starved the concentration search before it could reach the inputs.
                    let mixed_fluid = fluid_a.mix(&fluid_b);
                    let mixed_fluid =
                        Fluid::new(mixed_fluid.concentration().clone(), Volume::from(1.0));
                    ArithmeticAnalysisPayload::Fluid(mixed_fluid)
                } else {
                    ArithmeticAnalysisPayload::None
                }
            }
            MixLang::Fluid(fl) => {
                let node_a_id = fl[0];
                let node_b_id = fl[1];

                let node_a = &egraph[node_a_id].data.clone().expect_limited_float();
                let node_b = &egraph[node_b_id].data.clone().expect_limited_float();

                if let (Some(conc), Some(vol)) = (node_a, node_b) {
                    let fl = Fluid::new(conc.clone(), vol.clone());
                    ArithmeticAnalysisPayload::Fluid(fl)
                } else {
                    ArithmeticAnalysisPayload::None
                }
            }
            MixLang::LimitedFloat(fl) => ArithmeticAnalysisPayload::LimitedFloat(fl.clone()),
            MixLang::Add(add) => {
                let node_a_id = add[0];
                let node_b_id = add[1];

                let node_a = &egraph[node_a_id].data;
                let node_b = &egraph[node_b_id].data;

                let val_a = node_a.clone().expect_limited_float().unwrap();
                let val_b = node_b.clone().expect_limited_float().unwrap();
                let result = val_a + val_b;
                ArithmeticAnalysisPayload::LimitedFloat(result)
            }
            MixLang::Sub(sub) => {
                let node_a_id = sub[0];
                let node_b_id = sub[1];

                let node_a = &egraph[node_a_id].data;
                let node_b = &egraph[node_b_id].data;

                let val_a = node_a.clone().expect_limited_float().unwrap();
                let val_b = node_b.clone().expect_limited_float().unwrap();

                let result = val_a - val_b;
                ArithmeticAnalysisPayload::LimitedFloat(result)
            }
            MixLang::Div(div) => {
                let node_a_id = div[0];
                let node_b_id = div[1];

                let node_a = egraph[node_a_id].clone().data;
                let node_b = egraph[node_b_id].clone().data;

                let val_a = node_a.clone().expect_limited_float().unwrap();
                let val_b = node_b.clone().expect_limited_float().unwrap();
                let result = val_a.clone() / val_b.clone();
                ArithmeticAnalysisPayload::LimitedFloat(result)
            }
            MixLang::Mult(mult) => {
                let node_a_id = mult[0];
                let node_b_id = mult[1];

                let node_a = egraph[node_a_id].clone().data;
                let node_b = egraph[node_b_id].clone().data;

                let val_a = node_a.clone().expect_limited_float().unwrap();
                let val_b = node_b.clone().expect_limited_float().unwrap();
                let result = val_a.clone() * val_b.clone();
                ArithmeticAnalysisPayload::LimitedFloat(result)
            }
        }
    }

    fn merge(&mut self, to: &mut Self::Data, from: Self::Data) -> DidMerge {
        let mut to = match to {
            ArithmeticAnalysisPayload::None => None,
            a => Some(a),
        };
        let mut binding = match from {
            ArithmeticAnalysisPayload::None => None,
            a => Some(a),
        };
        let from = binding.as_mut();

        merge_option(&mut to, from, |a, b| {
            assert_eq!(*a, b, "Merged non-equal constants");
            DidMerge(false, false)
        })
    }

    fn modify(egraph: &mut EGraph<MixLang, Self>, id: Id) {
        match egraph[id].data.clone() {
            ArithmeticAnalysisPayload::Fluid(fl) => {
                let concentration = fl.concentration();
                let concentration_node = egraph.add(MixLang::LimitedFloat(concentration.clone()));
                let volume = fl.unit_volume();
                let volume_node = egraph.add(MixLang::LimitedFloat(volume.clone()));
                let added = egraph.add(MixLang::Fluid([concentration_node, volume_node]));
                egraph.union(id, added);
            }
            // Constant-fold arithmetic: union any concentration-valued eclass with its literal.
            // Without this, the `diff` nudge rules build unbounded `(+ (+ ... 0.01) 0.01)` chains
            // that all evaluate to the same value but stay distinct enodes, so the e-graph never
            // saturates. Folding them collapses every concentration to a single eclass, bounding
            // the search by the (finite) concentration grid.
            ArithmeticAnalysisPayload::LimitedFloat(lf) => {
                let lit = egraph.add(MixLang::LimitedFloat(lf));
                egraph.union(id, lit);
            }
            ArithmeticAnalysisPayload::None => {}
        }
    }
}

fn generate_rewrite_rules() -> Vec<Rewrite<MixLang, ArithmeticAnalysis>> {
    vec![
        // 1 unit : 1 unit mixing, so expansion keeps the (inert) volume and just splits a fluid
        // into a mix of two identical fluids. No volume division and no precision guard are needed
        // anymore: the result is the same concentration, so the analysis unions it straight back
        // into this eclass and saturation stays bounded by the (finite) concentration grid.
        rw!("expand-fluid-to-mix";
            "(fluid ?a ?b)" => "(mix (fluid ?a ?b) (fluid ?a ?b))"),
        // Finest possible step: 1/256, the grid unit when EPSILON = 1/256. The coarse 0.01/0.1
        // steps can't walk a concentration the last hop onto exactly 0.0 or 1.0 near the edges,
        // which left boundary targets (e.g. 1/256, 2/256) unreachable. This unit step closes that
        // gap so every k/256 is reachable.
        rw!("diff-mixers-l-unit";
            "(mix (fluid ?a ?b) (fluid ?c ?b))" => "(mix (fluid (+ ?a 0.00390625) ?b) (fluid (- ?c 0.00390625) ?b))"
        if concentration_valid("?a", Op::Add, "?c", Op::Remove, 0.00390625)),
        rw!("diff-mixers-l-0.01";
            "(mix (fluid ?a ?b) (fluid ?c ?b))" => "(mix (fluid (+ ?a 0.01) ?b) (fluid (- ?c 0.01) ?b))"
        if concentration_valid("?a", Op::Add, "?c", Op::Remove, 0.01)),
        rw!("diff-mixers-l-0.1";
            "(mix (fluid ?a ?b) (fluid ?c ?b))" => "(mix (fluid (+ ?a 0.1) ?b) (fluid (- ?c 0.1) ?b))"
            if concentration_valid("?a", Op::Add, "?c", Op::Remove, 0.1)),
        rw!("mixer-assoc";
            "(mix (fluid ?a ?b) (fluid ?c ?d))" => "(mix (fluid ?c ?d) (fluid ?a ?b))"),
    ]
}

enum Op {
    Add,
    Remove,
}

fn concentration_valid(
    concentration_a: &'static str,
    op_a: Op,
    concentration_b: &'static str,
    op_b: Op,
    step: f64,
) -> impl Fn(&mut EGraph<MixLang, ArithmeticAnalysis>, Id, &Subst) -> bool {
    let var_concentration_a: Var = concentration_a.parse().unwrap();
    let var_concentration_b: Var = concentration_b.parse().unwrap();
    move |egraph, _, subst| {
        let conc_a = subst[var_concentration_a];
        let conc_node_a = &egraph[conc_a];
        let concentration_a = conc_node_a.data.clone().expect_limited_float().unwrap();
        let concentration_a: f64 = concentration_a.into();

        let res_a = match op_a {
            Op::Add => concentration_a + step,
            Op::Remove => concentration_a - step,
        };
        let concentration_a = Concentration::from(res_a);

        let conc_b = subst[var_concentration_b];
        let conc_node_b = &egraph[conc_b];
        let concentration_b = conc_node_b.data.clone().expect_limited_float().unwrap();
        let concentration_b: f64 = concentration_b.into();
        let res_b = match op_b {
            Op::Add => concentration_b + step,
            Op::Remove => concentration_b - step,
        };
        let concentration_b = Concentration::from(res_b);

        concentration_a.valid() && concentration_b.valid()
    }
}

fn normalize_expr_by_min_volume(expr: &RecExpr<MixLang>) -> String {
    // Find the smallest volume in the expression
    let mut min_volume: Option<f64> = None;
    for node in expr.as_ref() {
        if let MixLang::Fluid(fluid) = node {
            if let MixLang::LimitedFloat(vol) = &expr[fluid[1]] {
                let vol_float: f64 = vol.clone().into();
                min_volume = Some(min_volume.map_or(vol_float, |min| min.min(vol_float)));
            }
        }
    }

    // If there's no fluid node or min_volume is still None, return the original expression as a string
    let min_volume = match min_volume {
        Some(vol) => vol,
        None => return format!("{}", expr),
    };

    // Helper function to format the nodes
    fn format_node(expr: &RecExpr<MixLang>, id: Id, min_volume: f64) -> String {
        match &expr[id] {
            MixLang::Fluid(fluid) => {
                let conc = &expr[fluid[0]];
                let vol = &expr[fluid[1]];
                if let MixLang::LimitedFloat(vol) = vol {
                    let vol_float: f64 = vol.clone().into();
                    let normalized_vol = vol_float / min_volume;
                    if let MixLang::LimitedFloat(conc) = conc {
                        return format!("(fluid {} {})", conc, normalized_vol);
                    }
                }
                String::new()
            }
            MixLang::Mix(mix) => {
                let left = format_node(expr, mix[0], min_volume);
                let right = format_node(expr, mix[1], min_volume);
                format!("(mix {} {})", left, right)
            }
            MixLang::Add(add) => {
                let left = format_node(expr, add[0], min_volume);
                let right = format_node(expr, add[1], min_volume);
                format!("(+ {} {})", left, right)
            }
            MixLang::Sub(sub) => {
                let left = format_node(expr, sub[0], min_volume);
                let right = format_node(expr, sub[1], min_volume);
                format!("(- {} {})", left, right)
            }
            MixLang::Div(div) => {
                let left = format_node(expr, div[0], min_volume);
                let right = format_node(expr, div[1], min_volume);
                format!("(/ {} {})", left, right)
            }
            MixLang::Mult(mult) => {
                let left = format_node(expr, mult[0], min_volume);
                let right = format_node(expr, mult[1], min_volume);
                format!("(* {} {})", left, right)
            }
            MixLang::LimitedFloat(lf) => format!("{}", lf),
        }
    }

    // Format the root node
    let root_id = expr.as_ref().len() - 1;
    format_node(expr, Id::from(root_id), min_volume)
}

/// Saturate to find out an optimized sequence according to the cost function.
pub fn saturate(
    target_concentration: Concentration,
    time_limit: u64,
    input_space: &[Fluid],
) -> Result<Sequence, MixerGenerationError> {
    saturate_with_cost(
        target_concentration,
        time_limit,
        input_space,
        CostConfig::default(),
        Extractor::default(),
    )
}

/// Like `saturate`, but with an explicit cost configuration and extractor. Both extractors price
/// each candidate exactly as the mixer graph will be built: a mix used u times runs ⌈u/2⌉ times
/// (one run yields two droplets) and each run draws its inputs once.
pub fn saturate_with_cost(
    target_concentration: Concentration,
    time_limit: u64,
    input_space: &[Fluid],
    cost: CostConfig,
    extractor: Extractor,
) -> Result<Sequence, MixerGenerationError> {
    let (egraph, targets) = saturate_targets(std::slice::from_ref(&target_concentration), time_limit)?;
    let target = targets[0];

    let dp = match extractor {
        Extractor::Greedy => None,
        Extractor::Dp => dp_design(&egraph, &[target], input_space, cost),
    };
    let (best_expr, extracted_cost) = match dp {
        Some(mut design) => (design.exprs.remove(0), design.total),
        None => GreedyDAGExtractor::new(concentrations(input_space), cost)
            .find_best(&egraph, target)
            .ok_or(MixerGenerationError::NoValidMixerFound(target_concentration.clone()))?,
    };

    // Non-finite cost means every extracted candidate relied on a concentration we don't have.
    if !extracted_cost.is_finite() {
        return Err(MixerGenerationError::NoValidMixerFound(
            target_concentration,
        ));
    }

    let best_expr_normalized_str = normalize_expr_by_min_volume(&best_expr);
    let best_expr_normalized = best_expr_normalized_str
        .parse::<RecExpr<MixLang>>()
        .map_err(|e| MixerGenerationError::SaturationError(e.to_string()))?;

    println!("{best_expr_normalized} cost {extracted_cost}");
    let sequence = Sequence {
        cost: extracted_cost,
        best_expr: best_expr_normalized,
    };
    Ok(sequence)
}

/// Runs the DP extractor and reports how far its design is proven.
fn dp_design(
    egraph: &EGraph<MixLang, ArithmeticAnalysis>,
    targets: &[Id],
    input_space: &[Fluid],
    cost: CostConfig,
) -> Option<DpDesign> {
    let state_limit =
        env_usize("FLUIDO_DP_STATE_LIMIT").map_or(DpExtractor::DEFAULT_STATE_LIMIT, |v| v as u64);
    let design = DpExtractor::new(concentrations(input_space), cost)
        .with_state_limit(state_limit)
        .find_best(egraph, targets);
    match &design {
        Some(d) if d.proven => {
            println!("dp: optimal, {} mixes, {} reactants", d.mixes, d.reactants)
        }
        Some(d) => println!(
            "dp: state limit reached, {} mixes, {} reactants; best up to {} mixes",
            d.mixes, d.reactants, d.exact_up_to
        ),
        None => println!("dp: no design found, using the greedy extractor"),
    }
    design
}

/// Saturates one e-graph seeded with every target and extracts a single shared design that
/// builds all of them (see `GreedyDAGExtractor::find_best_multi` and `DpExtractor`). An intermediate one target
/// makes can feed another, and its cost is counted once per physical instance across the whole
/// design, so the joint cost is at most the sum of the targets' separate costs.
pub fn saturate_multi_with_cost(
    target_concentrations: &[Concentration],
    time_limit: u64,
    input_space: &[Fluid],
    cost: CostConfig,
    extractor: Extractor,
) -> Result<MultiSequence, MixerGenerationError> {
    let (egraph, targets) = saturate_targets(target_concentrations, time_limit)?;
    if extractor == Extractor::Dp {
        if let Some(design) = dp_design(&egraph, &targets, input_space, cost) {
            let solo_exprs = targets
                .iter()
                .map(|&t| {
                    dp_design(&egraph, &[t], input_space, cost)
                        .map(|mut solo| solo.exprs.remove(0))
                        .or_else(|| {
                            GreedyDAGExtractor::new(concentrations(input_space), cost)
                                .find_best(&egraph, t)
                                .map(|(expr, _)| expr)
                        })
                })
                .collect::<Option<Vec<_>>>()
                .expect("every target of a joint design has a design");
            return multi_sequence(
                target_concentrations,
                design.total,
                design.mixes,
                &design.exprs,
                &solo_exprs,
            );
        }
    }
    let unreachable = || {
        // Name the first target that has no valid mixer on its own, or the first target if each
        // is reachable alone (which can't happen: the joint design only adds to them).
        let extractor = GreedyDAGExtractor::new(concentrations(input_space), cost);
        let culprit = targets
            .iter()
            .position(|&t| extractor.find_best(&egraph, t).map_or(true, |(_, c)| !c.is_finite()))
            .unwrap_or(0);
        MixerGenerationError::NoValidMixerFound(target_concentrations[culprit].clone())
    };

    let design = GreedyDAGExtractor::new(concentrations(input_space), cost)
        .find_best_multi(&egraph, &targets)
        .ok_or_else(unreachable)?;
    if !design.total.is_finite() {
        return Err(unreachable());
    }

    // Each target's own best design on the same e-graph, for the merged alternative (see
    // `MultiSequence::solo_exprs`). Every target has one: the joint design found one for each.
    let extractor = GreedyDAGExtractor::new(concentrations(input_space), cost);
    let solo_exprs = targets
        .iter()
        .map(|&t| extractor.find_best(&egraph, t).ok_or_else(unreachable).map(|(e, _)| e))
        .collect::<Result<Vec<_>, _>>()?;

    multi_sequence(target_concentrations, design.total, design.mixes, &design.exprs, &solo_exprs)
}

fn multi_sequence(
    target_concentrations: &[Concentration],
    cost: f64,
    mixes: u64,
    best_exprs: &[RecExpr<MixLang>],
    solo_exprs: &[RecExpr<MixLang>],
) -> Result<MultiSequence, MixerGenerationError> {
    let normalize = |exprs: &[RecExpr<MixLang>]| {
        exprs
            .iter()
            .map(|expr| {
                normalize_expr_by_min_volume(expr)
                    .parse::<RecExpr<MixLang>>()
                    .map_err(|e| MixerGenerationError::SaturationError(e.to_string()))
            })
            .collect::<Result<Vec<_>, _>>()
    };
    let best_exprs = normalize(best_exprs)?;
    let solo_exprs = normalize(solo_exprs)?;
    for (target, expr) in target_concentrations.iter().zip(&best_exprs) {
        println!("{target}: {expr}");
    }
    println!("joint cost {cost} ({mixes} mixes)");
    Ok(MultiSequence {
        cost,
        mixes,
        best_exprs,
        solo_exprs,
    })
}

/// A shared design for several targets.
pub struct MultiSequence {
    /// Exact cost of building every target once from the shared design.
    pub cost: f64,
    /// Physical mix operations in the shared design.
    pub mixes: u64,
    /// One expression per target, in the order the targets were given. A subexpression shared
    /// between targets is structurally identical in each, so building them into one graph with
    /// shared nodes (`fluido_ir::graph::Graph::from_targets`) reproduces the priced design.
    pub best_exprs: Vec<RecExpr<MixLang>>,
    /// Each target's best design on its own, from the same e-graph. Built into one graph, mixes
    /// that are structurally identical across them are shared and their uses paired, which
    /// never costs more than building them apart: ceil((a + b) / 2) <= ceil(a / 2) + ceil(b / 2).
    /// So the better of this and `best_exprs` is never worse than separate designs.
    pub solo_exprs: Vec<RecExpr<MixLang>>,
}

fn concentrations(input_space: &[Fluid]) -> HashSet<Concentration> {
    input_space
        .iter()
        .map(|fluid| fluid.concentration())
        .cloned()
        .collect()
}

/// Saturates one e-graph seeded with every target concentration and returns it with each
/// target's e-class, in the order given.
fn saturate_targets(
    target_concentrations: &[Concentration],
    time_limit: u64,
) -> Result<(EGraph<MixLang, ArithmeticAnalysis>, Vec<Id>), MixerGenerationError> {
    let mut initial_egraph = EGraph::new(ArithmeticAnalysis);
    let mut targets = Vec::with_capacity(target_concentrations.len());
    for target_concentration in target_concentrations {
        // Volume is inert (all mixing is 1:1), so the starting volume is just a constant 1.0 and
        // is never divided. This is what keeps the e-graph free of a volume dimension.
        let target_node = format!("(fluid {} 1.0)", target_concentration)
            .parse::<RecExpr<MixLang>>()
            .map_err(|_| MixerGenerationError::FailedToParseTarget(target_concentration.clone()))?;
        targets.push(initial_egraph.add_expr(&target_node));
    }

    // Limits default to "effectively unlimited" so production runs are bounded only by
    // `time_limit`. For reproducing/iterating on bugs these can be capped via env vars so a
    // run finishes quickly and with bounded memory (saturation is otherwise multi-GB):
    //   FLUIDO_NODE_LIMIT, FLUIDO_ITER_LIMIT, FLUIDO_TIME_LIMIT (seconds, overrides arg).
    //   FLUIDO_DUMP_EGRAPH=path writes the saturated e-graph as Graphviz DOT to `path` (use
    //   `EGraph::dot().to_dot`, not `.to_svg`/`.to_png` — those shell out to a `dot` binary,
    //   and old Graphviz builds segfault on this output; render the .dot file with a modern
    //   Graphviz instead, e.g. viz.js in a browser).
    let node_limit = env_usize("FLUIDO_NODE_LIMIT").unwrap_or(10000000000000000);
    let iter_limit = env_usize("FLUIDO_ITER_LIMIT").unwrap_or(100000);
    let time_limit = env_usize("FLUIDO_TIME_LIMIT")
        .map(|v| v as u64)
        .unwrap_or(time_limit);

    let runner: Runner<MixLang, ArithmeticAnalysis, ()> = Runner::new(ArithmeticAnalysis)
        .with_egraph(initial_egraph)
        .with_node_limit(node_limit)
        .with_iter_limit(iter_limit)
        .with_time_limit(Duration::from_secs(time_limit))
        .run(&generate_rewrite_rules());

    runner.print_report();

    if let Ok(path) = std::env::var("FLUIDO_DUMP_EGRAPH") {
        runner.egraph.dot().to_dot(&path).expect("dump egraph dot");
        eprintln!("dumped egraph to {path}");
    }

    let egraph = runner.egraph;
    let targets = targets.into_iter().map(|t| egraph.find(t)).collect();
    Ok((egraph, targets))
}

pub struct Sequence {
    pub cost: f64,
    pub best_expr: RecExpr<MixLang>,
}

fn env_usize(key: &str) -> Option<usize> {
    std::env::var(key).ok().and_then(|v| v.parse().ok())
}

/// Collect the concentrations of every `fluid` leaf used in `expr`.
///
/// "Leaf" here means a `(fluid <conc> <vol>)` node whose concentration is a literal. A correct
/// mixer should only bottom out at concentrations present in the input space; any other
/// concentration in this list is the symptom of the off-grid/proximity bug.
pub fn leaf_concentrations(expr: &RecExpr<MixLang>) -> Vec<LimitedFloat> {
    expr.as_ref()
        .iter()
        .filter_map(|node| match node {
            MixLang::Fluid(fluid) => match &expr[fluid[0]] {
                MixLang::LimitedFloat(conc) => Some(conc.clone()),
                _ => None,
            },
            _ => None,
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Compares the joint design with extracting each target alone on the same e-graph, over
    /// pseudo-random sets of 2-3 targets k/256. Prints every set where the joint design costs
    /// more than the separate ones together. Slow (real saturation), so ignored by default:
    ///   cargo test --release -p fluido-generation joint_vs_separate -- --ignored --nocapture
    #[test]
    #[ignore]
    fn joint_vs_separate() {
        let sets: usize = env_usize("FLUIDO_JOINT_SETS").unwrap_or(30);
        let input_space: HashSet<Concentration> =
            [0.0, 1.0].map(Concentration::from).into_iter().collect();
        let configs = [CostConfig::new(1.0, 1.0, 0.0), CostConfig::new(1.0, 0.0, 3.0), CostConfig::new(0.0, 1.0, 0.0)];
        let mut seed: u64 = 0x9e3779b97f4a7c15;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            1 + (seed >> 33) % 255
        };
        let (mut worse, mut better, mut equal) = (0, 0, 0);
        for _ in 0..sets {
            let n = 2 + (next() % 2) as usize;
            let targets: Vec<Concentration> =
                (0..n).map(|_| Concentration::from(next() as f64 / 256.0)).collect();
            let (egraph, roots) = saturate_targets(&targets, 2).unwrap();
            for cost in configs {
                let extractor = GreedyDAGExtractor::new(input_space.clone(), cost);
                let separate: f64 =
                    roots.iter().map(|&r| extractor.find_best(&egraph, r).unwrap().1).sum();
                let joint = extractor.find_best_multi(&egraph, &roots).unwrap().total;
                let names: Vec<String> = targets.iter().map(|t| t.to_string()).collect();
                if joint > separate + 1e-9 {
                    worse += 1;
                    eprintln!("WORSE {names:?} {cost:?}: joint {joint} > separate {separate}");
                } else if joint < separate - 1e-9 {
                    better += 1;
                } else {
                    equal += 1;
                }
            }
        }
        eprintln!("joint better {better}, equal {equal}, worse {worse}");
        assert_eq!(worse, 0);
    }

    /// Targets where the extractor used to need one reactant droplet more than the optimum (NFM
    /// and LUTOSAP agree on it) although the optimum is in the saturated e-graph. Checks both
    /// halves of that: every grid split mix(a, 2j - a) of every concentration j/256 is in the
    /// e-graph, so the rewrite rules cover every 1:1 design on the grid, and the extractor now
    /// finds the 1-reactant design. Slow (real saturation and refinement), so ignored by default:
    ///   cargo test --release -p fluido-generation sample_optimum -- --ignored --nocapture
    #[test]
    #[ignore]
    fn rewrite_space_is_complete_and_sample_optimum_is_found() {
        let input_space: HashSet<Concentration> =
            [0.0, 1.0].map(Concentration::from).into_iter().collect();
        for k in [67u32, 70, 71, 73, 77, 78, 81, 82, 83, 84, 85] {
            let target = Concentration::from(k as f64 / 256.0);
            let (egraph, roots) = saturate_targets(&[target], 5).unwrap();
            let conc = |id: Id| match &egraph[id].data {
                ArithmeticAnalysisPayload::Fluid(f) => Some(f.concentration().wrapped as u32),
                _ => None,
            };
            let mut pairs: std::collections::HashMap<u32, HashSet<(u32, u32)>> = Default::default();
            for class in egraph.classes() {
                let Some(j) = conc(class.id) else { continue };
                for node in &class.nodes {
                    if let MixLang::Mix([a, b]) = node {
                        let (a, b) = (conc(*a).unwrap(), conc(*b).unwrap());
                        pairs.entry(j).or_default().insert((a.min(b), a.max(b)));
                    }
                }
            }
            for j in 0..=256u32 {
                for a in (2 * j).saturating_sub(256)..=j {
                    assert!(
                        pairs.get(&j).map_or(false, |p| p.contains(&(a, 2 * j - a))),
                        "{k}/256: mix({a}, {}) for {j}/256 is not in the e-graph",
                        2 * j - a
                    );
                }
            }
            let (best, cost) = GreedyDAGExtractor::new(input_space.clone(), CostConfig::new(0.0, 1.0, 0.0))
                .find_best(&egraph, roots[0])
                .unwrap();
            assert_eq!(cost, 1.0, "{k}/256: extracted {best}");
        }
    }
}
