use fluido_types::expr::Expr;
use petgraph::graph::{DiGraph, NodeIndex};
use std::collections::HashMap;

pub struct Graph {
    graph: DiGraph<Expr, ()>,
    root: Option<NodeIndex>,
    memo: HashMap<Expr, NodeIndex>,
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

    /// One graph that builds every expression in `exprs`, with mix instances paired across all
    /// of them exactly as within one (see `add_expr`): a subexpression used once by one target
    /// and once by another is a single mix whose two droplets go one to each. Returns the graph
    /// and, for each expression, the node that produces it. That node is not always a sink: a
    /// target that another target is made from also feeds that target's mixes.
    pub fn from_exprs(exprs: &[Expr]) -> (Self, Vec<NodeIndex>) {
        let mut wrapper = Graph::new();
        let mut usages = HashMap::new();
        let outputs = exprs
            .iter()
            .map(|expr| wrapper.add_expr(expr, &mut usages))
            .collect();
        (wrapper, outputs)
    }

    pub fn dot(&self) -> String {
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
        let (graph, outputs) = Graph::from_exprs(&[half, quarter]);

        // mix(0, 1), mix(1/2, 0) and the leaves 0 and 1 (leaves are always one node here;
        // regularization splits them): 4 nodes, not the 5 of two separate graphs.
        assert_eq!(graph.graph.node_count(), 4);
        assert_eq!(outputs.len(), 2);
        // The 1/2 output feeds the 1/4 mix.
        assert!(graph.graph.contains_edge(outputs[0], outputs[1]));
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
