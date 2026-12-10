use fluido_types::{cost::CostConfig, expr::Expr, fluid::Concentration};
use petgraph::Direction;
use petgraph::graph::{DiGraph, NodeIndex};
use std::collections::HashMap;

pub struct Graph {
    graph: DiGraph<Expr, ()>,
    root: Option<NodeIndex>,
    memo: HashMap<Expr, NodeIndex>,
    /// Target outputs: the node producing each target's droplet and the output node's label.
    outputs: Vec<(NodeIndex, String)>,
}

impl AsRef<DiGraph<Expr, ()>> for Graph {
    fn as_ref(&self) -> &DiGraph<Expr, ()> {
        &self.graph
    }
}

impl Graph {
    fn new() -> Self {
        Self {
            graph: DiGraph::new(),
            root: None,
            memo: HashMap::new(),
            outputs: Vec::new(),
        }
    }

    /// Add `expr` to the graph, sharing Mix nodes in groups of (at most) 2 consumers each —
    /// mixing and splitting happen in the same physical step, so one mix instance yields two
    /// droplets, and every *pair* of logical uses beyond the first can share one physical
    /// instance the same way. `usages` counts occurrences seen so far for `expr`; uses 1-2
    /// share instance A, uses 3-4 share a fresh instance B, uses 5-6 share instance C, and so
    /// on — not just the first two uses with everything after forced unshared. This produces
    /// DAG structure that regularization can inspect and decide whether to duplicate further
    /// (beyond a pair) or keep shared, based on cost.
    fn add_expr(&mut self, expr: &Expr, usages: &mut HashMap<Expr, usize>) -> NodeIndex {
        let max_shared_uses = match expr {
            Expr::Mix(_, _) => 2,
            _ => usize::MAX,
        };

        let usage_count = *usages.get(expr).unwrap_or(&0);
        // Position within the current group of `max_shared_uses` uses that share one physical
        // instance: 0 starts a fresh instance, anything else reuses the one just started.
        let position_in_group = usage_count % max_shared_uses;

        if position_in_group != 0 {
            if let Some(&existing) = self.memo.get(expr) {
                *usages.entry(expr.clone()).or_insert(0) += 1;
                return existing;
            }
        }

        let index = self.graph.add_node(expr.clone());
        if self.root.is_none() {
            self.root = Some(index);
        }

        // Always register: this instance starts a new group, so the next `max_shared_uses - 1`
        // uses of the same expression should share it (overwriting whatever the previous group
        // registered, since that group is now full).
        self.memo.insert(expr.clone(), index);
        *usages.entry(expr.clone()).or_insert(0) += 1;

        if let Expr::Mix(left, right) = expr {
            let left_index = self.add_expr(left, usages);
            let right_index = self.add_expr(right, usages);
            // Edges go child→parent so Direction::Incoming gives inputs,
            // matching the convention expected by fluido-regularization.
            self.graph.add_edge(left_index, index, ());
            self.graph.add_edge(right_index, index, ());
        }

        index
    }

    pub fn root_node(&self) -> Option<NodeIndex> {
        self.root
    }

    /// One graph that builds every target, with mix instances paired across all of them exactly
    /// as within one (see `add_expr`): a subexpression used once by one target and once by
    /// another is a single mix whose two droplets go one to each.
    ///
    /// Each target's droplet goes to an explicit output node, labeled `output <concentration>`
    /// in `dot`, so it counts against its producer's capacity like any other consumer: a target
    /// that another target is made from uses both droplets of its mix. Regularization keeps every
    /// output (see fluido-regularization).
    pub fn from_targets(targets: &[(Concentration, Expr)]) -> Self {
        let mut wrapper = Graph::new();
        let mut usages = HashMap::new();
        for (concentration, expr) in targets {
            let producer = wrapper.add_expr(expr, &mut usages);
            wrapper.outputs.push((producer, format!("output {concentration}")));
        }
        wrapper
    }

    /// Cost of building this graph as it stands (before regularization), priced the way the
    /// extractor prices a design: every mix node is one physical mix, and every use of a pure
    /// reactant (concentration 1.0) leaf, by a mix or an output, is one dispense. Returns the
    /// cost and the number of mixes.
    pub fn price(&self, cost: &CostConfig) -> (f64, u64) {
        let reactant = Concentration::from(1.0);
        let mut mixes = 0;
        let mut dispenses = 0;
        for node in self.graph.node_indices() {
            match &self.graph[node] {
                Expr::Mix(_, _) => mixes += 1,
                Expr::Fluid(fluid) if *fluid.concentration() == reactant => {
                    let outputs = self.outputs.iter().filter(|(p, _)| *p == node).count();
                    dispenses +=
                        self.graph.edges_directed(node, Direction::Outgoing).count() + outputs;
                }
                _ => {}
            }
        }
        let total = mixes as f64 * cost.mixing_unit_cost + dispenses as f64 * cost.reactant_cost;
        (total, mixes)
    }

    pub fn dot(&self) -> String {
        let dot = self.expr_dot();
        if self.outputs.is_empty() {
            return dot;
        }
        // Output nodes are not expressions, so they are appended after the expression nodes.
        let mut dot = dot.trim_end().strip_suffix('}').expect("dot ends with }").to_string();
        let first = self.graph.node_count();
        for (k, (_, label)) in self.outputs.iter().enumerate() {
            dot += &format!("    {} [ label = {}]\n", first + k, label);
        }
        for (k, (producer, _)) in self.outputs.iter().enumerate() {
            dot += &format!("    {} -> {} [ label = \"()\"]\n", producer.index(), first + k);
        }
        dot += "}\n";
        dot
    }

    fn expr_dot(&self) -> String {
        format!(
            "{:?}",
            petgraph::dot::Dot::with_attr_getters(
                &self.graph,
                &[
                    petgraph::dot::Config::NodeNoLabel,
                    petgraph::dot::Config::EdgeNoLabel
                ],
                &|_, er| format!("label = \"{:?}\"", er.weight()),
                &|_, nr| {
                    let node = &self.graph[nr.0];
                    let node_label = match node {
                        Expr::Mix(_, _) => "mix".to_string(),
                        Expr::Fluid(fl) => format!("{}", fl),
                        Expr::LimitedFloat(fl) => format!("{}", fl),
                    };
                    format!("label = {}", node_label)
                },
            )
        )
    }
}

impl From<&Expr> for Graph {
    fn from(expr: &Expr) -> Self {
        let mut wrapper = Graph::new();
        let mut usages = HashMap::new();
        wrapper.add_expr(expr, &mut usages);
        wrapper
    }
}

#[cfg(test)]
mod tests {
    use fluido_parse::parser::Parse;

    use super::*;

    #[test]
    fn test_single_fluid() {
        let expr_str = "(fluid 0.5 1)";
        let expr = Expr::parse(expr_str).unwrap();
        let graph_wrapper: Graph = (&expr).into();

        assert_eq!(graph_wrapper.graph.node_count(), 1);
        assert_eq!(graph_wrapper.graph.edge_count(), 0);
    }

    #[test]
    fn test_simple_mix() {
        let expr_str = "(mix (fluid 0.1 1) (fluid 0.2 1))";
        let expr = Expr::parse(expr_str).unwrap();
        let graph_wrapper: Graph = (&expr).into();

        assert_eq!(graph_wrapper.graph.node_count(), 3);
        assert_eq!(graph_wrapper.graph.edge_count(), 2);
    }

    #[test]
    fn test_nested_mix() {
        let expr_str = "(mix (mix (fluid 0.0 1) (fluid 0.2 1)) (fluid 0.1 1))";
        let expr = Expr::parse(expr_str).unwrap();
        let graph_wrapper: Graph = (&expr).into();

        assert_eq!(graph_wrapper.graph.node_count(), 5);
        assert_eq!(graph_wrapper.graph.edge_count(), 4);
    }

    #[test]
    fn shared_subexpr_produces_dag() {
        // The same intermediate (mix 0 1) appears twice — should share one graph node.
        let expr_str = "(mix (mix (fluid 0.0 1) (fluid 1.0 1)) (mix (fluid 0.0 1) (fluid 1.0 1)))";
        let expr = Expr::parse(expr_str).unwrap();
        let graph_wrapper: Graph = (&expr).into();

        // 1 root mix + 1 shared child mix + 2 fluid leaves = 4 nodes (not 7 as a pure tree)
        assert_eq!(graph_wrapper.graph.node_count(), 4);
        // root mix has 2 edges to the shared child; shared child has 2 edges to its 2 fluids
        assert_eq!(graph_wrapper.graph.edge_count(), 4);
    }

    #[test]
    fn targets_share_a_mix_across_expressions() {
        // 1/2 is a target and also the input of 1/4: one mix(0, 1) serves both.
        let half = Expr::parse("(mix (fluid 0.0 1) (fluid 1.0 1))").unwrap();
        let quarter = Expr::parse("(mix (mix (fluid 0.0 1) (fluid 1.0 1)) (fluid 0.0 1))").unwrap();
        let graph = Graph::from_targets(&[
            (Concentration::from(0.5), half),
            (Concentration::from(0.25), quarter),
        ]);

        // mix(0, 1), mix(1/2, 0) and the leaves 0 and 1 (leaves are always one node here;
        // regularization splits them): 4 nodes, not the 5 of two separate graphs.
        assert_eq!(graph.graph.node_count(), 4);
        let dot = graph.dot();
        // Node 0 is mix(0, 1), the 1/2 target: one droplet to its output (node 4), the other to
        // the 1/4 mix (node 3), whose droplet goes to the 1/4 output (node 5).
        assert!(dot.contains("    4 [ label = output 0.5]\n"), "{dot}");
        assert!(dot.contains("    5 [ label = output 0.25]\n"), "{dot}");
        assert!(dot.contains("    0 -> 4 [ label = \"()\"]\n"), "{dot}");
        assert!(dot.contains("    0 -> 3 [ label = \"()\"]\n"), "{dot}");
        assert!(dot.contains("    3 -> 5 [ label = \"()\"]\n"), "{dot}");
        // As the extractor prices it: 2 mixes, and one mix(0, 1) run draws the reactant once.
        assert_eq!(graph.price(&CostConfig::new(1.0, 1.0, 0.0)), (3.0, 2));
    }

    /// Built apart, 1/4 and 3/4 each run their own mix(0, 1); built together they share one
    /// (one droplet each), so merging never costs more than building them separately.
    #[test]
    fn merging_shares_structurally_identical_mixes() {
        let quarter = Expr::parse("(mix (mix (fluid 0.0 1) (fluid 1.0 1)) (fluid 0.0 1))").unwrap();
        let three = Expr::parse("(mix (mix (fluid 0.0 1) (fluid 1.0 1)) (fluid 1.0 1))").unwrap();
        let cost = CostConfig::new(1.0, 1.0, 0.0);
        let alone = |c: f64, e: &Expr| {
            Graph::from_targets(&[(Concentration::from(c), e.clone())]).price(&cost)
        };
        assert_eq!(alone(0.25, &quarter), (3.0, 2));
        assert_eq!(alone(0.75, &three), (4.0, 2));
        let merged = Graph::from_targets(&[
            (Concentration::from(0.25), quarter),
            (Concentration::from(0.75), three),
        ]);
        assert_eq!(merged.price(&cost), (5.0, 3));
    }

    #[test]
    fn graph_to_dot() {
        let expr_str = "(mix (mix (fluid 0.0 1) (fluid 0.2 1)) (fluid 0.1 1))";
        let expr = Expr::parse(expr_str).unwrap();
        let graph_wrapper: Graph = (&expr).into();
        let dot = graph_wrapper.dot();
        // Concentrations are quantized to the nearest 1/256 (see LimitedFloat::EPSILON), so
        // 0.2 and 0.1 land on 0.19921875 (51/256) and 0.1015625 (26/256), not their decimal
        // literals.
        let expected = "digraph {\n    0 [ label = mix]\n    1 [ label = mix]\n    2 [ label = (fluid 0.0 1.0)]\n    3 [ label = (fluid 0.19921875 1.0)]\n    4 [ label = (fluid 0.1015625 1.0)]\n    2 -> 1 [ label = \"()\"]\n    3 -> 1 [ label = \"()\"]\n    1 -> 0 [ label = \"()\"]\n    4 -> 0 [ label = \"()\"]\n}\n";
        assert_eq!(dot, expected)
    }
}
