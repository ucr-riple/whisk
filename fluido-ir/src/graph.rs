use fluido_types::{expr::Expr, fluid::Fluid};
use petgraph::graph::{DiGraph, NodeIndex};
use std::collections::HashMap;

struct ReusableMixNode {
    index: NodeIndex,
    consumer_count: usize,
}

fn gcd(a: i64, b: i64) -> i64 {
    if b == 0 {
        a
    } else {
        gcd(b, a % b)
    }
}

fn fluid_label(fluid: &Fluid) -> String {
    let numerator = fluid.concentration().wrapped;
    let denominator = (1.0 / fluido_types::fluid::LimitedFloat::EPSILON) as i64;
    let gcd = gcd(numerator.abs(), denominator);
    format!("({},{})", numerator / gcd, denominator / gcd)
}

fn canonical_expr(expr: &Expr) -> Expr {
    match expr {
        Expr::Mix(left, right) => {
            let left = canonical_expr(left);
            let right = canonical_expr(right);
            if format!("{left:?}") <= format!("{right:?}") {
                Expr::Mix(Box::new(left), Box::new(right))
            } else {
                Expr::Mix(Box::new(right), Box::new(left))
            }
        }
        expr => expr.clone(),
    }
}

pub struct Graph {
    graph: DiGraph<Expr, ()>,
    root: Option<NodeIndex>,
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
        }
    }

    fn add_expr(
        &mut self,
        expr: &Expr,
        reusable_mix_nodes: &mut HashMap<Expr, Vec<ReusableMixNode>>,
        consumes_output: bool,
    ) -> NodeIndex {
        if matches!(expr, Expr::Mix(_, _)) {
            if let Some(reusable_nodes) = reusable_mix_nodes.get_mut(expr) {
                if let Some(node) = reusable_nodes
                    .iter_mut()
                    .find(|node| node.consumer_count < 2)
                {
                    if consumes_output {
                        node.consumer_count += 1;
                    }
                    return node.index;
                }
            }
        }

        let index = self.graph.add_node(expr.clone());
        if self.root.is_none() {
            self.root = Some(index);
        }

        if let Expr::Mix(left, right) = expr {
            reusable_mix_nodes
                .entry(expr.clone())
                .or_default()
                .push(ReusableMixNode {
                    index,
                    consumer_count: usize::from(consumes_output),
                });

            let left_index = self.add_expr(left, reusable_mix_nodes, true);
            let right_index = self.add_expr(right, reusable_mix_nodes, true);
            self.graph.add_edge(left_index, index, ());
            self.graph.add_edge(right_index, index, ());
        }
        index
    }

    pub fn root_node(&self) -> Option<NodeIndex> {
        self.root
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
                    let _node = &self.graph[nr.0];
                    let node_label = match _node {
                        Expr::Mix(_, _) => "mix".to_string(),
                        Expr::Fluid(fl) => fluid_label(fl),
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
        let mut reusable_mix_nodes = HashMap::new();
        let expr = canonical_expr(expr);
        wrapper.add_expr(&expr, &mut reusable_mix_nodes, false);
        wrapper
    }
}

#[cfg(test)]
mod tests {
    use fluido_parse::parser::Parse;
    use petgraph::Direction;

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

        assert_eq!(graph_wrapper.graph.node_count(), 3); // One Mix and two Numbers
        assert_eq!(graph_wrapper.graph.edge_count(), 2); // Two edges from Mix to Numbers
    }

    #[test]
    fn test_nested_mix() {
        let expr_str = "(mix (mix (fluid 0.0 1) (fluid 0.2 1)) (fluid 0.1 1))";
        let expr = Expr::parse(expr_str).unwrap();
        let graph_wrapper: Graph = (&expr).into();

        assert_eq!(graph_wrapper.graph.node_count(), 5); // Two Mix and three Numbers
        assert_eq!(graph_wrapper.graph.edge_count(), 4); // Edges connecting Mixes to Numbers
    }

    #[test]
    fn screenshot_best_term_shares_repeated_bottom_mixes_at_most_twice() {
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
        let expr_str = format!("(mix {n1} {one})");
        let expr = Expr::parse(&expr_str).unwrap();
        let graph_wrapper: Graph = (&expr).into();

        let reusable_mix_expr = Expr::parse(&reusable_mix).unwrap();
        let matching_nodes: Vec<_> = graph_wrapper
            .graph
            .node_indices()
            .filter(|index| &graph_wrapper.graph[*index] == &reusable_mix_expr)
            .collect();

        assert_eq!(matching_nodes.len(), 3);

        let mut consumer_counts: Vec<_> = matching_nodes
            .into_iter()
            .map(|index| {
                graph_wrapper
                    .graph
                    .edges_directed(index, Direction::Outgoing)
                    .count()
            })
            .collect();
        consumer_counts.sort_unstable();

        assert_eq!(consumer_counts, vec![2, 2, 2]);

        for consumer_count in consumer_counts {
            assert!(consumer_count <= 2);
        }
    }

    #[test]
    fn graph_to_dot() {
        let expr_str = "(mix (mix (fluid 0.0 1) (fluid 0.2 1)) (fluid 0.1 1))";
        let expr = Expr::parse(expr_str).unwrap();
        let graph_wrapper: Graph = (&expr).into();
        let dot = graph_wrapper.dot();
        let expected = "digraph {\n    0 [ label = mix]\n    1 [ label = (1,10)]\n    2 [ label = mix]\n    3 [ label = (0,1)]\n    4 [ label = (1,5)]\n    3 -> 2 [ label = \"()\"]\n    4 -> 2 [ label = \"()\"]\n    1 -> 0 [ label = \"()\"]\n    2 -> 0 [ label = \"()\"]\n}\n";
        assert_eq!(dot, expected)
    }
}
