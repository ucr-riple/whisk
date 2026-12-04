use egg::{rewrite as rw, *};
use fluido_types::{
    cost::CostConfig,
    error::MixerGenerationError,
    fluid::{Concentration, Fluid, LimitedFloat, Volume},
};
use std::{collections::HashSet, time::Duration};

mod extractor;
use extractor::GreedyDAGExtractor;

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

pub struct OpCost<'a> {
    input_space: HashSet<Concentration>,
    egraph: &'a EGraph<MixLang, ArithmeticAnalysis>,
    cost: CostConfig,
}

impl<'a> OpCost<'a> {
    pub(crate) fn new(
        input_space: HashSet<Concentration>,
        egraph: &'a EGraph<MixLang, ArithmeticAnalysis>,
        cost: CostConfig,
    ) -> Self {
        Self {
            input_space,
            egraph,
            cost,
        }
    }

    fn is_fluid_in_input_space(&self, fluid: &Fluid) -> bool {
        self.input_space.contains(fluid.concentration())
    }

    fn is_direct_fluid_available(&self, fluid: &Fluid) -> bool {
        self.is_fluid_in_input_space(fluid)
    }
}

impl<'a> egg::CostFunction<MixLang> for OpCost<'a> {
    type Cost = f64;

    fn cost<C>(&mut self, enode: &MixLang, mut costs: C) -> Self::Cost
    where
        C: FnMut(Id) -> Self::Cost,
    {
        let base_cost = match enode {
            MixLang::LimitedFloat(_) => 0.0,
            MixLang::Add(_) => 100.0,
            MixLang::Sub(_) => 100.0,
            MixLang::Div(_) => 100.0,
            MixLang::Mult(_) => 100.0,
            MixLang::Mix(_) => self.cost.mixing_unit_cost,
            MixLang::Fluid(fl) => {
                let conc_id = fl[0];
                let vol_id = fl[1];

                if let (Some(conc), Some(vol)) = (
                    self.egraph[conc_id].data.clone().expect_limited_float(),
                    self.egraph[vol_id].data.clone().expect_limited_float(),
                ) {
                    let fluid = Fluid::new(conc.clone(), vol);
                    // A mixer may only bottom out at concentrations we actually have on hand
                    // (the input space). Any other leaf concentration is physically unavailable,
                    // so make it effectively infinite: extraction will never "buy" a non-input
                    // fluid, and if no valid decomposition exists the best cost stays infinite,
                    // which `saturate` turns into a hard `NoValidMixerFound` error instead of a
                    // silently-wrong graph.
                    if !self.is_direct_fluid_available(&fluid) {
                        f64::MAX
                    } else if conc == Concentration::from(1.0) {
                        // reactant_cost prices the pure reactant (100%) specifically — the
                        // precious stock solution — not every dispense. A diluent/buffer
                        // (0% or any other concentration on hand) is free.
                        self.cost.reactant_cost
                    } else {
                        0.0
                    }
                } else {
                    1000.0
                }
            }
        };
        enode.fold(base_cost, |sum, id| sum + costs(id))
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
    saturate_with_cost(target_concentration, time_limit, input_space, CostConfig::default())
}

/// Like `saturate`, but switches to the DAG-aware extractor when `cost.reactant_cost != 0`.
/// The DAG extractor uses the paper's "shared at most once" heuristic: a mix used twice pays
/// for one operation, a mix used three times pays for two, etc. (`((use_count + 1) / 2)`).
pub fn saturate_with_cost(
    target_concentration: Concentration,
    time_limit: u64,
    input_space: &[Fluid],
    cost: CostConfig,
) -> Result<Sequence, MixerGenerationError> {
    let mut initial_egraph = EGraph::new(ArithmeticAnalysis);
    // Volume is inert (all mixing is 1:1), so the starting volume is just a constant 1.0 and is
    // never divided. This is what keeps the e-graph free of a volume dimension.
    let target_node = format!("(fluid {} 1.0)", target_concentration)
        .parse::<RecExpr<MixLang>>()
        .map_err(|_| MixerGenerationError::FailedToParseTarget(target_concentration.clone()))?;

    let target = initial_egraph.add_expr(&target_node);

    let input_space = input_space
        .iter()
        .map(|fluid| fluid.concentration())
        .cloned()
        .collect::<HashSet<_>>();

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

    let (best_expr, extracted_cost) = if cost.reactant_cost != 0.0 {
        // DAG-aware extractor: uses the paper's ((use_count + 1) / 2) sharing rule so that a mix
        // used twice is one physical operation, and prices each candidate exactly as the mixer
        // graph will be built (see `GreedyDAGExtractor`).
        GreedyDAGExtractor::new(input_space.clone(), cost)
            .find_best(&runner.egraph, target)
            .ok_or(MixerGenerationError::NoValidMixerFound(target_concentration.clone()))?
    } else {
        // Standard tree extractor: minimises mix count, never produces shared intermediates.
        let extractor =
            Extractor::new(&runner.egraph, OpCost::new(input_space, &runner.egraph, cost));
        let (c, e) = extractor.find_best(target);
        (e, c)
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
