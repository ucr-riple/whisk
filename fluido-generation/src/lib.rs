use egg::{rewrite as rw, *};
use fluido_types::{
    error::MixerGenerationError,
    fluid::{Concentration, Fluid, LimitedFloat, Volume},
};
use std::{collections::HashSet, time::Duration};

// Experimental ILP (COIN-CBC) extractor path; see `ilp::extract_best`.
#[cfg(feature = "ilp-cbc")]
mod ilp;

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
}

impl<'a> OpCost<'a> {
    pub(crate) fn new(
        input_space: HashSet<Concentration>,
        egraph: &'a EGraph<MixLang, ArithmeticAnalysis>,
    ) -> Self {
        Self {
            input_space,
            egraph,
        }
    }

    fn is_fluid_in_input_space(&self, fluid: &Fluid) -> bool {
        self.input_space.contains(fluid.concentration())
    }

    fn is_direct_fluid_available(&self, fluid: &Fluid) -> bool {
        self.is_fluid_in_input_space(fluid)
    }
}

impl<'a> OpCost<'a> {
    /// Cost of a single enode, *not* including its children. This is the per-node weight the
    /// egg tree extractor folds over the term, and also exactly what the ILP DAG extractor needs
    /// as each node's objective coefficient. Kept in one place so both extractors agree.
    pub(crate) fn base_cost(&self, enode: &MixLang) -> f64 {
        match enode {
            MixLang::LimitedFloat(_) => 0.0,
            MixLang::Add(_) => 100.0,
            MixLang::Sub(_) => 100.0,
            MixLang::Div(_) => 100.0,
            MixLang::Mult(_) => 100.0,
            MixLang::Mix(_) => 1.0,
            MixLang::Fluid(fl) => {
                let conc_id = fl[0];
                let vol_id = fl[1];

                if let (Some(conc), Some(vol)) = (
                    self.egraph[conc_id].data.clone().expect_limited_float(),
                    self.egraph[vol_id].data.clone().expect_limited_float(),
                ) {
                    let fluid = Fluid::new(conc, vol);
                    // A mixer may only bottom out at concentrations we actually have on hand
                    // (the input space). Any other leaf concentration is physically unavailable,
                    // so make it effectively infinite: extraction will never "buy" a non-input
                    // fluid, and if no valid decomposition exists the best cost stays infinite,
                    // which `saturate` turns into a hard `NoValidMixerFound` error instead of a
                    // silently-wrong graph.
                    if self.is_direct_fluid_available(&fluid) {
                        0.0
                    } else {
                        f64::MAX
                    }
                } else {
                    1000.0
                }
            }
        }
    }
}

impl<'a> egg::CostFunction<MixLang> for OpCost<'a> {
    type Cost = f64;

    fn cost<C>(&mut self, enode: &MixLang, mut costs: C) -> Self::Cost
    where
        C: FnMut(Id) -> Self::Cost,
    {
        enode.fold(self.base_cost(enode), |sum, id| sum + costs(id))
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

/// Build and saturate the e-graph for a target, returning the runner, the target e-class id, and
/// the input-space concentration set. Shared by [`saturate`] and [`compare_extractors`].
fn build_saturated(
    target_concentration: &Concentration,
    time_limit: u64,
    input_space: &[Fluid],
) -> Result<
    (
        Runner<MixLang, ArithmeticAnalysis, ()>,
        Id,
        HashSet<Concentration>,
    ),
    MixerGenerationError,
> {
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

    Ok((runner, target, input_space))
}

/// Saturate to find out an optimized sequence according to the cost function.
pub fn saturate(
    target_concentration: Concentration,
    time_limit: u64,
    input_space: &[Fluid],
) -> Result<Sequence, MixerGenerationError> {
    let (runner, target, input_space) =
        build_saturated(&target_concentration, time_limit, input_space)?;

    runner.print_report();

    // Experimental extractor swap: `FLUIDO_EXTRACTOR=ilp` routes extraction through
    // extraction-gym's COIN-CBC ILP DAG extractor instead of egg's native tree extractor. Only
    // available when built with `--features ilp-cbc`; otherwise we always use egg's extractor.
    #[cfg(feature = "ilp-cbc")]
    if std::env::var("FLUIDO_EXTRACTOR").as_deref() == Ok("ilp") {
        let res = ilp::extract_best(&runner.egraph, target, input_space.clone(), ilp_timeout())
            .ok_or_else(|| MixerGenerationError::NoValidMixerFound(target_concentration.clone()))?;
        return finalize(res.cost, res.expr, target_concentration);
    }

    let extractor = Extractor::new(&runner.egraph, OpCost::new(input_space, &runner.egraph));
    let (cost, best_expr) = extractor.find_best(target);
    finalize(cost, best_expr, target_concentration)
}

/// Solver time budget (seconds) for the ILP extractor, from `FLUIDO_ILP_TIMEOUT` (default: no cap).
#[cfg(feature = "ilp-cbc")]
fn ilp_timeout() -> u32 {
    std::env::var("FLUIDO_ILP_TIMEOUT")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(u32::MAX)
}

/// Side-by-side extraction of a single saturated e-graph with both the egg tree extractor and the
/// ILP DAG extractor. Used by the `ilp_bench` example to compare the two across many targets.
#[cfg(feature = "ilp-cbc")]
pub struct Comparison {
    pub egraph_nodes: usize,
    pub egraph_classes: usize,
    /// egg tree-extractor cost (`f64::MAX`/non-finite ⇒ unreachable target).
    pub egg_cost: f64,
    /// ILP DAG-extractor cost; `None` ⇒ no usable solution found (unreachable or no incumbent).
    pub ilp_cost: Option<f64>,
    /// Whether the ILP solve was proven optimal (vs. a best-found incumbent on timeout).
    pub ilp_optimal: bool,
    /// Wall-clock seconds spent in the ILP solve.
    pub ilp_secs: f64,
}

/// Saturate once for `target_concentration`, then extract with both extractors and report their
/// costs. `ilp_timeout_secs` caps the CBC solve (best-found incumbent is returned on timeout).
#[cfg(feature = "ilp-cbc")]
pub fn compare_extractors(
    target_concentration: Concentration,
    time_limit: u64,
    input_space: &[Fluid],
    ilp_timeout_secs: u32,
) -> Result<Comparison, MixerGenerationError> {
    let (runner, target, input_set) =
        build_saturated(&target_concentration, time_limit, input_space)?;

    let egg_extractor = Extractor::new(&runner.egraph, OpCost::new(input_set.clone(), &runner.egraph));
    let (egg_cost, _) = egg_extractor.find_best(target);

    let ilp = ilp::extract_best(&runner.egraph, target, input_set, ilp_timeout_secs);

    Ok(Comparison {
        egraph_nodes: runner.egraph.total_size(),
        egraph_classes: runner.egraph.number_of_classes(),
        egg_cost,
        ilp_cost: ilp.as_ref().map(|r| r.cost),
        ilp_optimal: ilp.as_ref().map(|r| r.optimal).unwrap_or(false),
        ilp_secs: ilp.as_ref().map(|r| r.secs).unwrap_or(0.0),
    })
}

/// Shared extraction tail for both extractors: reject unreachable targets (infinite cost),
/// normalize the extracted mixer by its smallest volume, and package it into a [`Sequence`].
fn finalize(
    cost: f64,
    best_expr: RecExpr<MixLang>,
    target_concentration: Concentration,
) -> Result<Sequence, MixerGenerationError> {
    // Out-of-input leaves cost `f64::MAX`, so any non-finite / saturated cost means every
    // extracted candidate had to rely on a concentration we don't actually have. That is an
    // unreachable target, not a usable mixer, so fail loudly instead of returning garbage.
    if !cost.is_finite() || cost >= f64::MAX {
        return Err(MixerGenerationError::NoValidMixerFound(target_concentration));
    }

    let best_expr_normalized_str = normalize_expr_by_min_volume(&best_expr);
    let best_expr_normalized = best_expr_normalized_str
        .parse::<RecExpr<MixLang>>()
        .map_err(|e| MixerGenerationError::SaturationError(e.to_string()))?;

    println!("{best_expr_normalized} cost {cost}");
    Ok(Sequence {
        cost,
        best_expr: best_expr_normalized,
    })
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
