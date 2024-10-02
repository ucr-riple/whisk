/*
use egg::{Analysis, EGraph, Id, Language};
use std::collections::{HashMap, HashSet};
use std::f64;

// Assume MixLang and ArithmeticAnalysis are defined elsewhere
use crate::{ArithmeticAnalysis, Concentration, MixLang};

type Cost = f64;

/// The custom extractor struct
pub struct GreedyDAGExtractor {
    egraph: EGraph<MixLang, ArithmeticAnalysis>,
    costs_map: HashMap<Id, CostSet>,
    input_space: HashSet<Concentration>,
    target: Concentration,
    mixing_nodes: HashSet<Id>,
}

/// Holds cost information for an e-class
#[derive(Clone)]
pub struct CostSet {
    // Map from Id to (Cost, UsageCount)
    costs: HashMap<Id, (Cost, usize)>,
    total: Cost,
    choice: Option<MixLang>,
}

impl GreedyDAGExtractor {
    /// Creates a new extractor
    pub fn new(
        egraph: EGraph<MixLang, ArithmeticAnalysis>,
        input_space: HashSet<Concentration>,
        target: Concentration,
    ) -> Self {
        Self {
            egraph,
            costs_map: HashMap::new(),
            input_space,
            target,
            mixing_nodes: HashSet::new(),
        }
    }

    /// Extracts the best expression starting from `root`
    pub fn extract_best(&mut self, root: Id) -> Option<MixLang> {
        self.retain_realizable_nodes();
        self.collect_mixing_nodes();
        self.costs_map.clear();
        let mut processing = HashSet::new();
        let _ = self.calculate_cost_set(root, &mut processing);
        self.build_expression(root)
    }

    /// Calculates the CostSet for a given e-class Id
    fn calculate_cost_set(&mut self, id: Id, processing: &mut HashSet<Id>) -> CostSet {
        // Return cached result if available
        if let Some(cost_set) = self.costs_map.get(&id) {
            return cost_set.clone();
        }

        // Detect cycles
        if processing.contains(&id) {
            // Cycle detected; return infinite cost
            return CostSet {
                costs: HashMap::new(),
                total: f64::INFINITY,
                choice: None,
            };
        }

        processing.insert(id);

        let eclass = &self.egraph[id];

        let mut best_cost_set: Option<CostSet> = None;

        for enode in &eclass.nodes {
            let mut total_costs = HashMap::new();
            let mut valid = true;

            // For each child, get its CostSet
            let mut child_costs = Vec::new();
            for &child_id in enode.children() {
                let child_cost_set = self.calculate_cost_set(child_id, processing);
                if child_cost_set.total.is_infinite() {
                    valid = false;
                    break;
                }
                child_costs.push((child_id, child_cost_set));
            }

            if !valid {
                continue;
            }

            // Merge costs from children
            for (_, child_cost_set) in &child_costs {
                for (&sub_id, &(sub_cost, sub_use_count)) in &child_cost_set.costs {
                    let entry = total_costs.entry(sub_id).or_insert((sub_cost, 0));
                    entry.1 += sub_use_count;
                }
            }

            // Compute the cost of the current enode
            let node_cost = self.node_cost(enode);

            // Update usage count for current e-class
            let entry = total_costs.entry(id).or_insert((node_cost, 0));
            entry.1 += 1;

            // Compute total cost based on usage counts
            let mut total_cost = 0.0;
            for (&sub_id, &(sub_cost, use_count)) in &total_costs {
                let adjusted_use_count = if self.is_mixing_node(sub_id) {
                    // Apply special sharing behavior only for mixing nodes
                    ((use_count + 1) / 2) as f64
                } else {
                    // For other nodes, accumulate the cost for each use
                    use_count as f64
                };
                total_cost += sub_cost * adjusted_use_count;
            }

            // Create the CostSet
            let cost_set = CostSet {
                costs: total_costs,
                total: total_cost,
                choice: Some(enode.clone()),
            };

            // Update best cost set if necessary
            if best_cost_set
                .as_ref()
                .map_or(true, |best| cost_set.total < best.total)
            {
                best_cost_set = Some(cost_set);
            }
        }

        processing.remove(&id);

        // Cache and return the best cost set
        let result = best_cost_set.unwrap_or_else(|| CostSet {
            costs: HashMap::new(),
            total: f64::INFINITY,
            choice: None,
        });

        self.costs_map.insert(id, result.clone());
        result
    }

    /// Builds the expression tree from the cost map
    fn build_expression(&self, id: Id) -> Option<MixLang> {
        let cost_set = self.costs_map.get(&id)?;
        match &cost_set.choice {
            Some(enode) => {
                if enode.children().is_empty() {
                    // Leaf node
                    Some(enode.clone())
                } else {
                    // Get the new children expressions
                    let new_children = enode
                        .children()
                        .iter()
                        .map(|&child_id| self.build_expression(child_id))
                        .collect::<Option<Vec<MixLang>>>()?;

                    // Rebuild the enode with new children
                    Some(enode.clone_with_children(new_children))
                }
            }
            None => None,
        }
    }

    /// Computes the cost of a node, embedding your custom cost function
    fn node_cost(&self, enode: &MixLang) -> Cost {
        match enode {
            MixLang::Mix(_) => {
                // Cost of a mixing node
                0.0
            }
            MixLang::Fluid(_) => {
                // Cost of a fluid node
                0.0
            }
            MixLang::Concentration(concentration) => {
                if *concentration == self.target {
                    f64::INFINITY // Avoid choosing the target concentration directly
                } else if self.input_space.contains(concentration) {
                    0.0 // Input concentrations have zero cost
                } else {
                    // Compute cost based on difference from input concentrations
                    let closest_val = self
                        .input_space
                        .iter()
                        .map(|input| (input.clone() - concentration.clone()).abs())
                        .min_by(|a, b| a.partial_cmp(b).unwrap())
                        .unwrap_or(1.0.into());

                    if *concentration > Concentration::from(0.5) {
                        f64::from(closest_val) + 1.0
                    } else {
                        closest_val.into()
                    }
                }
            }
            MixLang::Vol(_) => {
                // Cost of a volume node
                0.0
            }
            _ => 100.0, // High cost for other nodes to discourage their selection
        }
    }

    /// Checks if an e-class Id corresponds to a mixing node
    fn is_mixing_node(&self, id: Id) -> bool {
        self.mixing_nodes.contains(&id)
    }

    /// Collects all e-class Ids that are mixing nodes
    fn collect_mixing_nodes(&mut self) {
        for class in self.egraph.classes() {
            for enode in &class.nodes {
                if matches!(enode, MixLang::Mix(_)) {
                    self.mixing_nodes.insert(class.id);
                    break;
                }
            }
        }
    }
}
/*
use egg::{Analysis, EGraph, Id, Language};
// use fluido_types::concentration::{Concentration, LimitedFloat};
use std::collections::{HashMap, HashSet};

use crate::{ArithmeticAnalysis, MixLang, SillyCostFn};

type NodeId = u64;

pub trait NodeCostFn<L: Language> {
    type Cost: PartialOrd + Copy + Default + std::ops::Add<Output = Self::Cost>;

    fn cost<C>(&self, enode: &L, costs: C) -> Self::Cost
    where
        C: FnMut(Id) -> Self::Cost;
}

pub struct GreedyDAGExtractor<L: Language, N: Analysis<L>, C: NodeCostFn<L>> {
    //reachable_class: HashSet<Id>,
    egraph: EGraph<L, N>,
    node_map: HashMap<L, NodeId>,
    costs_map: HashMap<Id, CostSet<L, C::Cost>>,
    cost_fn: C,
}

#[derive(Clone)]
pub struct CostSet<L: Language, Cost: PartialOrd + Copy> {
    // Map from e-class Id to (Cost, UsageCount)
    costs: HashMap<Id, (Cost, usize)>,
    total: Cost,
    choice: Option<L>, // The chosen e-node in this e-class
}

impl<L: Language, N: Analysis<L>, C: NodeCostFn<L>> GreedyDAGExtractor<L, N, C> {
    pub fn new(egraph: EGraph<L, N>, cost_fn: C) -> Self {
        Self {
            //reachable_class,
            egraph,
            node_map: Default::default(),
            costs_map: Default::default(),
            cost_fn,
        }
    }
}

pub fn calculate_cost_set<L: Language, N: Analysis<L>, C: NodeCostFn<L, Cost = f64>>(
    egraph: &EGraph<L, N>,
    costs_map: &mut HashMap<Id, CostSet<L, C::Cost>>,
    id: Id,
    processing: &mut HashSet<Id>,
    cost_fn: C,
) -> CostSet<L, C::Cost> {
    // Return cached result if available
    if let Some(cost_set) = costs_map.get(&id) {
        return cost_set.clone();
    }

    // Detect cycles
    if processing.contains(&id) {
        // Cycle detected; return infinite cost
        return CostSet {
            costs: HashMap::new(),
            total: C::Cost::MAX,
            choice: None,
        };
    }

    processing.insert(id);

    let eclass = &egraph[id];

    let mut best_cost_set: Option<CostSet<L, C::Cost>> = None;

    for enode in &eclass.nodes {
        let mut total_costs = HashMap::new();
        let mut valid = true;

        // Define a closure to get the cost of child Ids
        let mut child_cost_fn = |child_id: Id| -> C::Cost {
            let child_cost_set =
                calculate_cost_set(egraph, costs_map, child_id, processing, cost_fn);
            child_cost_set.total
        };

        // Compute the cost of the current enode using the cost function
        let node_cost = cost_fn.cost(enode, child_cost_fn);

        // If the node cost is infinite or invalid, skip this enode
        if node_cost == C::Cost::default() {
            valid = false;
            continue;
        }

        // Merge costs from children
        for &child_id in enode.children() {
            let child_cost_set = costs_map.get(&child_id).unwrap();
            for (sub_id, (sub_cost, sub_use_count)) in child_cost_set.costs.iter() {
                let entry = total_costs.entry(*sub_id).or_insert((*sub_cost, 0));
                entry.1 += sub_use_count;
            }
        }

        if !valid {
            continue;
        }

        // Update usage count for current e-class
        let entry = total_costs.entry(id).or_insert((node_cost, 0));
        entry.1 += 1;

        // Compute total cost based on usage counts
        let mut total_cost = C::Cost::default();
        for (_sub_id, (sub_cost, use_count)) in &total_costs {
            let adjusted_use_count = (*use_count + 1) / 2; // Apply your cost model
            total_cost = total_cost + (*sub_cost * adjusted_use_count as C::Cost);
        }

        // Create the CostSet with the computed total_cost
        let cost_set = CostSet {
            costs: total_costs,
            total: total_cost,
            choice: Some(enode.clone()),
        };

        // Update best cost set if necessary
        if best_cost_set
            .as_ref()
            .map_or(true, |best| cost_set.total < best.total)
        {
            best_cost_set = Some(cost_set);
        }
    }

    processing.remove(&id);

    // Cache and return the best cost set
    let result = best_cost_set.unwrap_or_else(|| CostSet {
        costs: HashMap::new(),
        total: C::Cost::MAX,
        choice: None,
    });

    costs_map.insert(id, result.clone());
    result
}




trait Reachabilty {
    fn retain_reachable_nodes(&mut self, input_nodes: &[Id]);

    fn find_reachable_nodes_in_class(
        &mut self,
        class_id: Id,
        input_concentrations: &[Concentration],
        epsilon: LimitedFloat,
    );
}
*/

/// Only retains realizable nodes.
pub trait Realizability {
    fn retain_realizable_nodes(&mut self);
}

impl Realizability for GreedyDAGExtractor {
    fn retain_realizable_nodes(&mut self) {
        let total_nodes = self.egraph.total_number_of_nodes();
        for class in self.egraph.classes_mut() {
            class.nodes.retain(|node| {
                matches!(node, MixLang::Vol(_))
                    || matches!(node, MixLang::Concentration(_))
                    || matches!(node, MixLang::Mix(_))
                    || matches!(node, MixLang::Fluid(_))
            });
        }
        let after_nodes = self.egraph.total_number_of_nodes();
        println!("Removed {}", total_nodes - after_nodes);
    }
}

/// Trait to reconstruct a node with new children
trait CloneWithChildren {
    fn clone_with_children(&self, new_children: Vec<Self>) -> Self
    where
        Self: Sized;
}

/// Implement the trait for MixLang
impl CloneWithChildren for MixLang {
    fn clone_with_children(&self, new_children: Vec<Self>) -> Self {
        match self {
            MixLang::Mix(_) => MixLang::Mix([new_children[0].clone(), new_children[1].clone()]),
            MixLang::Fluid(_) => MixLang::Fluid([new_children[0].clone(), new_children[1].clone()]),
            // For nodes without children, return a clone
            _ => self.clone(),
        }
    }
}

/*
impl Reachabilty for GlobalDAGExtractor<MixLang, ArithmeticAnalysis> {
    fn retain_reachable_nodes(&mut self, input_nodes: &[Id]) {
        todo!()
    }

    fn find_reachable_nodes_in_class(
        &mut self,
        class_id: Id,
        input_concentrations: &[Concentration],
        epsilon: LimitedFloat,
    ) {
        for node in &self.egraph[class_id].nodes {
            match node {
                MixLang::Fluid([conc, vol]) => {
                    // Check if this fluid is very similar to the input fluids.
                    let concentration = self.egraph[*conc].data.expect_concentration();
                    // TODO: We expect there to be atleast one input.
                    let min_diff = input_concentrations
                        .iter()
                        .map(|in_conc| concentration - *in_conc)
                        .min()
                        .unwrap();
                    if min_diff <= epsilon {}
                }
                MixLang::Mix(children) => {
                    // Check if all children are reachable
                    if children
                        .iter()
                        .all(|child| self.reachable_nodes.contains(child))
                    {
                        self.reachable_nodes.insert(node_id);
                    }
                }
                _ => {}
            }

            // If this node became reachable, add its parents to the queue
            if self.reachable_nodes.contains(&node_id) {
                for (_, parent) in self.egraph[node_id].parents() {
                    if !self.reachable_nodes.contains(&parent) {
                        queue.push_back(parent);
                    }
                }
            }
        }
    }
}
*/
*/

use egg::{EGraph, Id, Language, RecExpr};
use std::collections::{HashMap, HashSet};
use std::f64;

// Assuming Concentration and ArithmeticAnalysis are defined elsewhere
use crate::{ArithmeticAnalysis, Concentration, MixLang};
use fluido_types::concentration::LimitedFloat;

type Cost = f64;

/// The custom extractor struct
pub struct GreedyDAGExtractor {
    egraph: EGraph<MixLang, ArithmeticAnalysis>,
    costs_map: HashMap<Id, CostSet>,
    input_space: HashSet<Concentration>,
    target: Concentration,
    mixing_nodes: HashSet<Id>,
}

/// Holds cost information for an e-class
#[derive(Clone)]
pub struct CostSet {
    // Map from Id to (Cost, UsageCount)
    costs: HashMap<Id, (Cost, usize)>,
    total: Cost,
    choice: Option<MixLang>,
}

impl GreedyDAGExtractor {
    /// Creates a new extractor
    pub fn new(
        egraph: EGraph<MixLang, ArithmeticAnalysis>,
        input_space: HashSet<Concentration>,
        target: Concentration,
    ) -> Self {
        Self {
            egraph,
            costs_map: HashMap::new(),
            input_space,
            target,
            mixing_nodes: HashSet::new(),
        }
    }

    /// Extracts the best expression starting from `root`
    pub fn extract_best(&mut self, root: Id) -> Option<(RecExpr<MixLang>, Cost)> {
        self.retain_realizable_nodes();
        self.collect_mixing_nodes();
        self.costs_map.clear();
        let mut processing = HashSet::new();
        let _ = self.calculate_cost_set(root, &mut processing);

        let mut expr = RecExpr::default();
        let mut memo = HashMap::new();
        let root_pos = self.build_expression(root, &mut expr, &mut memo);

        if root_pos.is_some() {
            let total_cost = self.costs_map.get(&root)?.total;
            Some((expr, total_cost))
        } else {
            None
        }
    }

    /// Calculates the CostSet for a given e-class Id
    fn calculate_cost_set(&mut self, id: Id, processing: &mut HashSet<Id>) -> CostSet {
        // Return cached result if available
        if let Some(cost_set) = self.costs_map.get(&id) {
            return cost_set.clone();
        }

        // Detect cycles
        if processing.contains(&id) {
            // Cycle detected; return infinite cost
            return CostSet {
                costs: HashMap::new(),
                total: f64::INFINITY,
                choice: None,
            };
        }

        processing.insert(id);

        // Clone eclass.nodes to limit the immutable borrow
        let eclass_nodes = self.egraph[id].nodes.clone();

        let mut best_cost_set: Option<CostSet> = None;

        for enode in eclass_nodes {
            let mut total_costs = HashMap::new();
            let mut valid = true;

            // For each child, get its CostSet
            let mut child_costs = Vec::new();
            for &child_id in enode.children() {
                let child_cost_set = self.calculate_cost_set(child_id, processing);
                if child_cost_set.total.is_infinite() {
                    valid = false;
                    break;
                }
                child_costs.push((child_id, child_cost_set));
            }

            if !valid {
                continue;
            }

            // Merge costs from children
            for (_, child_cost_set) in &child_costs {
                for (&sub_id, &(sub_cost, sub_use_count)) in &child_cost_set.costs {
                    let entry = total_costs.entry(sub_id).or_insert((sub_cost, 0));
                    entry.1 += sub_use_count;
                }
            }

            // Compute the cost of the current enode
            let node_cost = self.node_cost(&enode);

            // Update usage count for current e-class
            let entry = total_costs.entry(id).or_insert((node_cost, 0));
            entry.1 += 1;

            // Compute total cost based on usage counts
            let mut total_cost = 0.0;
            for (&sub_id, &(sub_cost, use_count)) in &total_costs {
                let adjusted_use_count = if self.is_mixing_node(sub_id) {
                    // Apply special sharing behavior only for mixing nodes
                    ((use_count + 1) / 2) as f64
                } else {
                    // For other nodes, accumulate the cost for each use
                    use_count as f64
                };
                total_cost += sub_cost * adjusted_use_count;
            }

            // Create the CostSet
            let cost_set = CostSet {
                costs: total_costs,
                total: total_cost,
                choice: Some(enode.clone()),
            };

            // Update best cost set if necessary
            if best_cost_set
                .as_ref()
                .map_or(true, |best| cost_set.total < best.total)
            {
                best_cost_set = Some(cost_set);
            }
        }

        processing.remove(&id);

        // Cache and return the best cost set
        let result = best_cost_set.unwrap_or_else(|| CostSet {
            costs: HashMap::new(),
            total: f64::INFINITY,
            choice: None,
        });

        self.costs_map.insert(id, result.clone());
        result
    }

    /// Builds the expression tree from the cost map as a RecExpr<MixLang>
    fn build_expression(
        &mut self,
        id: Id,
        expr: &mut RecExpr<MixLang>,
        memo: &mut HashMap<Id, Id>,
    ) -> Option<Id> {
        if let Some(&pos) = memo.get(&id) {
            return Some(pos);
        }

        let cost_set = self.costs_map.get(&id)?.clone();
        let enode = cost_set.choice.as_ref()?;

        // Recursively build expressions for children
        let child_positions = enode
            .children()
            .iter()
            .map(|&child_id| self.build_expression(child_id, expr, memo))
            .collect::<Option<Vec<Id>>>()?;

        // Create a new enode with children being the positions in expr
        let new_enode = match enode {
            MixLang::Mix(_) => MixLang::Mix([child_positions[0], child_positions[1]]),
            MixLang::Fluid(_) => MixLang::Fluid([child_positions[0], child_positions[1]]),
            MixLang::Concentration(c) => MixLang::Concentration(c.clone()),
            MixLang::Vol(v) => MixLang::Vol(*v),
            MixLang::ConcentrationAdd(_) => {
                MixLang::ConcentrationAdd([child_positions[0], child_positions[1]])
            }
            MixLang::ConcentrationSub(_) => {
                MixLang::ConcentrationSub([child_positions[0], child_positions[1]])
            }
        };

        let pos = expr.add(new_enode);
        memo.insert(id, pos);
        Some(pos)
    }

    /// Computes the cost of a node, embedding your custom cost function
    fn node_cost(&self, enode: &MixLang) -> Cost {
        match enode {
            /*
                MixLang::Mix(_) => {
                    // Cost of a mixing node
                    0.0
                }
                MixLang::Fluid(_) => {
                    // Cost of a fluid node
                    0.0
                }
                MixLang::Concentration(concentration) => {
                    if *concentration == self.target {
                        f64::INFINITY // Avoid choosing the target concentration directly
                    } else if self.input_space.contains(concentration) {
                        0.0 // Input concentrations have zero cost
                    } else {
                        // Compute cost based on difference from input concentrations
                        let closest_val: LimitedFloat = self
                            .input_space
                            .iter()
                            .map(|input| (input.clone() - concentration.clone()).abs())
                            .min_by(|a, b| a.partial_cmp(b).unwrap())
                            .unwrap_or(LimitedFloat::from(1.0));

                        if *concentration > Concentration::from(0.5) {
                            Into::<f64>::into(closest_val) + 0.01
                        } else {
                            closest_val.into()
                        }
                    }
                }
                MixLang::Vol(_) => {
                    // Cost of a volume node
                    0.0
                }
                _ => 100.0, // High cost for other nodes to discourage their selection
            */
            MixLang::Mix(_) => {
                // Assign a cost to mixing nodes based on your optimization goal
                1.0 // For example, each mixing operation has a cost of 1.0
            }
            MixLang::Fluid(_) => {
                // Cost of a fluid node
                0.0
            }
            MixLang::Concentration(concentration) => {
                let epsilon = LimitedFloat::from(0.01);
                // Check if the concentration is within epsilon of any acceptable concentration
                let is_valid = self.input_space.iter().any(|input_conc| {
                    (input_conc.clone() - concentration.clone()).abs() <= epsilon
                });
                if is_valid {
                    0.0
                } else {
                    f64::INFINITY
                }
            }
            MixLang::Vol(_) => {
                // Cost of a volume node
                0.0
            }
            _ => f64::INFINITY, // Assign infinite cost to other nodes to discourage their selection
        }
    }

    /// Checks if an e-class Id corresponds to a mixing node
    fn is_mixing_node(&self, id: Id) -> bool {
        self.mixing_nodes.contains(&id)
    }

    /// Collects all e-class Ids that are mixing nodes
    fn collect_mixing_nodes(&mut self) {
        for class in self.egraph.classes() {
            for enode in &class.nodes {
                if matches!(enode, MixLang::Mix(_)) {
                    self.mixing_nodes.insert(class.id);
                    break;
                }
            }
        }
    }

    /// Retains only realizable nodes (implement your own logic as needed)
    fn retain_realizable_nodes(&mut self) {
        for class in self.egraph.classes_mut() {
            class.nodes.retain(|node| match node {
                MixLang::Vol(_) => true,
                MixLang::Concentration(_) => true,
                MixLang::Mix(_) => true,
                MixLang::Fluid(_) => true,
                MixLang::ConcentrationAdd(_) => false,
                MixLang::ConcentrationSub(_) => false,
            });
        }
    }
}
