//! Experimental extractor that swaps egg's native tree extractor for extraction-gym's COIN-CBC
//! ILP DAG extractor.
//!
//! The bridge builds an [`egraph_serialize::EGraph`] mirror of the saturated egg e-graph, tags
//! each node with the same per-node cost egg's [`OpCost`] uses, runs the ILP extractor (the
//! `extract`/`block_cycles` functions are vendored from egraphs-good/extraction-gym
//! `src/extract/ilp_cbc.rs`, `CbcExtractor`), then rebuilds a `RecExpr<MixLang>` from the chosen
//! nodes.
//!
//! Unlike egg's extractor, the ILP extractor minimizes the *DAG* cost (shared sub-terms are paid
//! for once), so it is a genuine alternative rather than a re-implementation.
//!
//! Enable with `--features ilp-cbc` and select at runtime with `FLUIDO_EXTRACTOR=ilp`.

use std::collections::HashSet;
use std::time::Instant;

use coin_cbc::{Col, Model, Sense};
use egg::{EGraph, Id, Language, RecExpr};
use egraph_serialize::{ClassId, Cost, EGraph as SerializedEGraph, Node, NodeId};
use fluido_types::fluid::Concentration;
use indexmap::{IndexMap, IndexSet};

use crate::{ArithmeticAnalysis, MixLang, OpCost};

/// Finite stand-in for `f64::MAX` (the cost egg assigns out-of-input `fluid` leaves). ILP
/// objective coefficients must stay finite and clear of overflow when summed; anything a real
/// mixer would pay is far below this, so a chosen node whose cost is `>= BIG` means the extractor
/// was forced onto a concentration we don't actually have.
const BIG: f64 = 1e9;

/// Canonical [`ClassId`] for an egg e-class id.
fn class_id(egraph: &EGraph<MixLang, ArithmeticAnalysis>, id: Id) -> ClassId {
    ClassId::from(format!("c{}", usize::from(egraph.find(id))))
}

/// Human-readable operator string for the serialized node (the ILP extractor never inspects it;
/// it's purely for debugging a dumped e-graph).
fn op_str(node: &MixLang) -> String {
    match node {
        MixLang::LimitedFloat(lf) => format!("{lf}"),
        MixLang::Add(_) => "+".into(),
        MixLang::Sub(_) => "-".into(),
        MixLang::Div(_) => "/".into(),
        MixLang::Mult(_) => "*".into(),
        MixLang::Mix(_) => "mix".into(),
        MixLang::Fluid(_) => "fluid".into(),
    }
}

/// Extract the best mixer for `root` using the ILP DAG extractor.
///
/// Outcome of an ILP extraction.
pub(crate) struct IlpResult {
    /// DAG cost of the extracted mixer (each distinct class paid for once).
    pub cost: f64,
    pub expr: RecExpr<MixLang>,
    /// Whether CBC proved the solution optimal (vs. a best-found incumbent on timeout).
    pub optimal: bool,
    /// Wall-clock seconds spent inside the CBC solve.
    pub secs: f64,
}

/// Extract the best mixer for `root` using the ILP DAG extractor, with a `timeout_secs` solver cap.
///
/// Returns `None` if there is no usable solution: either every valid extraction is forced onto a
/// concentration outside the input space (unreachable target), or CBC found no feasible incumbent
/// within the time budget. On timeout with a feasible incumbent, that best-found (possibly
/// non-optimal) solution is returned with `optimal = false`.
pub(crate) fn extract_best(
    egraph: &EGraph<MixLang, ArithmeticAnalysis>,
    root: Id,
    input_space: HashSet<Concentration>,
    timeout_secs: u32,
) -> Option<IlpResult> {
    let opcost = OpCost::new(input_space, egraph);

    // --- Build the serialized mirror e-graph. ------------------------------------------------
    let mut serialized = SerializedEGraph::default();
    // Map each serialized NodeId back to its egg enode so we can rebuild the RecExpr afterwards.
    let mut node_lookup: IndexMap<NodeId, MixLang> = IndexMap::new();

    for class in egraph.classes() {
        let cid = ClassId::from(format!("c{}", usize::from(class.id)));
        for (i, enode) in class.nodes.iter().enumerate() {
            let nid = NodeId::from(format!("c{}.{i}", usize::from(class.id)));
            // A child reference only needs to resolve back to the child *class*, so point it at
            // that class's representative node (index 0), which always exists.
            let children = enode
                .children()
                .iter()
                .map(|&c| NodeId::from(format!("c{}.0", usize::from(egraph.find(c)))))
                .collect::<Vec<_>>();

            let raw = opcost.base_cost(enode);
            let cost = if raw.is_finite() && raw < BIG { raw } else { BIG };

            serialized.add_node(
                nid.clone(),
                Node {
                    op: op_str(enode),
                    children,
                    eclass: cid.clone(),
                    cost: Cost::new(cost).expect("clamped cost is finite"),
                },
            );
            node_lookup.insert(nid, enode.clone());
        }
    }

    let root_cid = class_id(egraph, root);
    serialized.root_eclasses = vec![root_cid.clone()];

    // --- Run the ILP extractor. Only a *proven optimal* solve counts; a timeout yields `None`
    // (N/A), never a best-found incumbent. -----------------------------------------------------
    let start = Instant::now();
    let choices = extract(&serialized, &[root_cid.clone()], timeout_secs);
    let secs = start.elapsed().as_secs_f64();
    let choices = choices?;

    // --- Rebuild a RecExpr from the chosen nodes. --------------------------------------------
    // The ILP leaves any zero-cost class free to be "active", so `choices` contains classes that
    // aren't part of the extracted term. `rebuild` walks only the root-reachable classes, so
    // `memo`'s keys are exactly the classes that make up the extracted mixer.
    let mut rec = RecExpr::default();
    let mut memo: IndexMap<ClassId, Id> = IndexMap::new();
    let root_id = rebuild(&root_cid, &choices, &node_lookup, egraph, &mut memo, &mut rec);
    // `normalize_expr_by_min_volume` treats the last node as the root, so it must be `root_id`.
    debug_assert_eq!(usize::from(root_id), rec.as_ref().len() - 1);

    // --- Over the extracted classes only: reject if any chosen node is out-of-input (cost pinned
    // to BIG), else sum the DAG cost (each distinct class paid for once, per the ILP objective).
    let mut dag_cost = 0.0;
    for cid in memo.keys() {
        let c = opcost.base_cost(&node_lookup[&choices[cid]]);
        if !c.is_finite() || c >= BIG {
            return None;
        }
        dag_cost += c;
    }

    Some(IlpResult {
        cost: dag_cost,
        expr: rec,
        optimal: true,
        secs,
    })
}

/// Rebuild the chosen extraction into a `RecExpr`, sharing sub-terms per class (a DAG) so the
/// result reflects the ILP's DAG choice rather than re-expanding it into a tree.
fn rebuild(
    cid: &ClassId,
    choices: &IndexMap<ClassId, NodeId>,
    node_lookup: &IndexMap<NodeId, MixLang>,
    egraph: &EGraph<MixLang, ArithmeticAnalysis>,
    memo: &mut IndexMap<ClassId, Id>,
    rec: &mut RecExpr<MixLang>,
) -> Id {
    if let Some(&id) = memo.get(cid) {
        return id;
    }
    let enode = node_lookup[&choices[cid]].clone();

    let child_ids: Vec<Id> = enode
        .children()
        .iter()
        .map(|&c| rebuild(&class_id(egraph, c), choices, node_lookup, egraph, memo, rec))
        .collect();

    let mut new_node = enode;
    new_node
        .children_mut()
        .iter_mut()
        .zip(child_ids)
        .for_each(|(slot, id)| *slot = id);

    let id = rec.add(new_node);
    memo.insert(cid.clone(), id);
    id
}

// ---------------------------------------------------------------------------------------------
// Vendored ILP extractor (egraphs-good/extraction-gym `src/extract/ilp_cbc.rs`, `CbcExtractor`),
// trimmed to this crate's needs: it returns the class -> node choice map directly, and on an
// unfinished (timed-out) solve returns `None` instead of falling back to a greedy extractor.
// ---------------------------------------------------------------------------------------------

struct ClassVars {
    active: Col,
    nodes: Vec<Col>,
}

fn extract(
    egraph: &SerializedEGraph,
    roots: &[ClassId],
    timeout_seconds: u32,
) -> Option<IndexMap<ClassId, NodeId>> {
    let mut model = Model::default();
    model.set_parameter("seconds", &timeout_seconds.to_string());

    let vars: IndexMap<ClassId, ClassVars> = egraph
        .classes()
        .values()
        .map(|class| {
            let cvars = ClassVars {
                active: model.add_binary(),
                nodes: class.nodes.iter().map(|_| model.add_binary()).collect(),
            };
            (class.id.clone(), cvars)
        })
        .collect();

    for (class_id, class) in &vars {
        // class active == some node active
        let row = model.add_row();
        model.set_row_equal(row, 0.0);
        model.set_weight(row, class.active, -1.0);
        for &node_active in &class.nodes {
            model.set_weight(row, node_active, 1.0);
        }

        let childrens_classes_var = |nid: &NodeId| {
            egraph[nid]
                .children
                .iter()
                .map(|n| egraph[n].eclass.clone())
                .map(|n| vars[&n].active)
                .collect::<IndexSet<_>>()
        };

        for (node_id, &node_active) in egraph[class_id].nodes.iter().zip(&class.nodes) {
            for child_active in childrens_classes_var(node_id) {
                // node active implies child active: node_active - child_active <= 0
                let row = model.add_row();
                model.set_row_upper(row, 0.0);
                model.set_weight(row, node_active, 1.0);
                model.set_weight(row, child_active, -1.0);
            }
        }
    }

    model.set_obj_sense(Sense::Minimize);
    for class in egraph.classes().values() {
        for (node_id, &node_active) in class.nodes.iter().zip(&vars[&class.id].nodes) {
            let node_cost = egraph[node_id].cost.into_inner();
            assert!(node_cost >= 0.0);
            if node_cost != 0.0 {
                model.set_obj_coeff(node_active, node_cost);
            }
        }
    }

    for root in roots {
        model.set_col_lower(vars[root].active, 1.0);
    }

    block_cycles(&mut model, &vars, egraph);

    let solution = model.solve();
    if std::env::var("FLUIDO_ILP_DEBUG").is_ok() {
        eprintln!(
            "  CBC status={:?} secondary={:?} obj={} vars={} classes={}",
            solution.raw().status(),
            solution.raw().secondary_status(),
            solution.raw().obj_value(),
            egraph.nodes.len(),
            vars.len(),
        );
    }
    if solution.raw().status() != coin_cbc::raw::Status::Finished {
        return None;
    }

    let mut choices: IndexMap<ClassId, NodeId> = IndexMap::new();
    for (id, var) in &vars {
        if solution.col(var.active) > 0.0 {
            let node_idx = var
                .nodes
                .iter()
                .position(|&n| solution.col(n) > 0.0)
                .unwrap();
            choices.insert(id.clone(), egraph[id].nodes[node_idx].clone());
        }
    }
    Some(choices)
}

/// Enforce a topological ordering (a "level" per class) so the extraction is acyclic. Verbatim in
/// spirit from extraction-gym's `block_cycles`.
fn block_cycles(model: &mut Model, vars: &IndexMap<ClassId, ClassVars>, egraph: &SerializedEGraph) {
    let mut levels: IndexMap<ClassId, Col> = IndexMap::new();
    for c in vars.keys() {
        levels.insert(c.clone(), model.add_col());
    }

    // If a node's variable is 1, its `opposite` is 0 and vice versa; used to switch off the level
    // constraint for inactive nodes.
    let mut opposite: IndexMap<Col, Col> = IndexMap::new();
    for c in vars.values() {
        for n in &c.nodes {
            let opposite_col = model.add_binary();
            opposite.insert(*n, opposite_col);
            let row = model.add_row();
            model.set_row_equal(row, 1.0);
            model.set_weight(row, opposite_col, 1.0);
            model.set_weight(row, *n, 1.0);
        }
    }

    for (class_id, c) in vars {
        for i in 0..c.nodes.len() {
            let n = &egraph[&egraph[class_id].nodes[i]];
            let var = c.nodes[i];

            let children_classes = n
                .children
                .iter()
                .map(|n| egraph[n].eclass.clone())
                .collect::<IndexSet<_>>();

            if children_classes.contains(class_id) {
                // Self loop - disable this node (infeasible rather than silently wrong if root).
                let row = model.add_row();
                model.set_weight(row, var, 1.0);
                model.set_row_equal(row, 0.0);
                continue;
            }

            for cc in children_classes {
                let row = model.add_row();
                model.set_row_lower(row, 1.0);
                model.set_weight(row, *levels.get(class_id).unwrap(), -1.0);
                model.set_weight(row, *levels.get(&cc).unwrap(), 1.0);
                // Disable the constraint when this node is inactive.
                model.set_weight(row, *opposite.get(&var).unwrap(), (vars.len() + 1) as f64);
            }
        }
    }
}
