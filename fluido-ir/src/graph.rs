use fluido_types::expr::Expr;
use petgraph::graph::{DiGraph, NodeIndex};
use std::collections::HashMap;

pub struct Graph {
    graph: DiGraph<Expr, ()>,
    root: Option<NodeIndex>,
    epsilon: f64,
    memo: HashMap<Expr, NodeIndex>, // For memoization
}

impl AsRef<DiGraph<Expr, ()>> for Graph {
    fn as_ref(&self) -> &DiGraph<Expr, ()> {
        &self.graph
    }
}

impl Graph {
    fn new(epsilon: f64) -> Self {
        Self {
            graph: DiGraph::new(),
            root: None,
            epsilon,
            memo: HashMap::new(),
        }
    }

    fn add_expr(
        &mut self,
        expr: &Expr,
        counts: &HashMap<Expr, usize>,
        usages: &mut HashMap<Expr, usize>,
    ) -> NodeIndex {
        // Determine the maximum allowed usage
        let max_usage = match expr {
            Expr::Mix(_, _) => 2, // Mixing operations can be used at most twice
            _ => 1,               // Other nodes can be reused indefinitely
        };

        // Get the current usage count for this expression
        let usage_count = usages.entry(expr.clone()).or_insert(0);

        if *usage_count < max_usage {
            // Check if the node is already in memo
            if let Some(&node_index) = self.memo.get(expr) {
                *usage_count += 1;
                return node_index;
            } else {
                // Not in memo, create a new node and add to memo
                let node_index = self.graph.add_node(expr.clone());
                if self.root.is_none() {
                    self.root = Some(node_index);
                }
                self.memo.insert(expr.clone(), node_index);
                *usage_count += 1;

                // Add edges to children
                if let Expr::Mix(left, right) = expr {
                    let left_index = self.add_expr(left, counts, usages);
                    let right_index = self.add_expr(right, counts, usages);
                    self.graph.add_edge(node_index, left_index, ());
                    self.graph.add_edge(node_index, right_index, ());
                }
                return node_index;
            }
        } else {
            // Usage count exceeded, create a new node without memoization
            let node_index = self.graph.add_node(expr.clone());
            if self.root.is_none() {
                self.root = Some(node_index);
            }
            *usage_count += 1;

            // Add edges to children
            if let Expr::Mix(left, right) = expr {
                let left_index = self.add_expr(left, counts, usages);
                let right_index = self.add_expr(right, counts, usages);
                self.graph.add_edge(node_index, left_index, ());
                self.graph.add_edge(node_index, right_index, ());
            }
            return node_index;
        }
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
                    let node = &self.graph[nr.0];
                    let node_label = match node {
                        Expr::Mix(_, _) => "mix".to_string(),
                        Expr::Fluid(fl) => format!("{}", fl),
                        Expr::Vol(vol) => format!("{}", vol),
                        Expr::Concentration(con) => format!("{}", con),
                    };
                    format!("label = \"{}\"", node_label)
                },
            )
        )
    }
}

impl From<&Expr> for Graph {
    fn from(expr: &Expr) -> Self {
        let mut wrapper = Graph::new(0.49); // Adjust epsilon as needed

        // Adjust concentrations close to 0 or 1
        let mut expr = expr.clone();
        adjust_concentrations(&mut expr, wrapper.epsilon);

        // Count sub-expression usages
        let mut counts = HashMap::new();
        count_subexpr_usages(&expr, &mut counts);

        // Initialize usages
        let mut usages = HashMap::new();

        // Build the graph
        wrapper.add_expr(&expr, &counts, &mut usages);
        wrapper.graph.reverse();
        wrapper
    }
}

fn count_subexpr_usages(expr: &Expr, counts: &mut HashMap<Expr, usize>) {
    *counts.entry(expr.clone()).or_insert(0) += 1;
    if let Expr::Mix(left, right) = expr {
        count_subexpr_usages(left, counts);
        count_subexpr_usages(right, counts);
    }
}

fn adjust_concentrations(expr: &mut Expr, epsilon: f64) {
    match expr {
        Expr::Mix(left, right) => {
            adjust_concentrations(left, epsilon);
            adjust_concentrations(right, epsilon);
        }
        Expr::Fluid(fl) => {
            let conc = fl.concentration();

            if conc.clone() >= 0.5.into() {
                fl.set_concentration(1.0.into());
            } else {
                fl.set_concentration(0.0.into());
            }
        }
        _ => {}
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

        assert_eq!(graph_wrapper.graph.node_count(), 3); // One Mix and two Fluids
        assert_eq!(graph_wrapper.graph.edge_count(), 2); // Two edges from Mix to Fluids
    }

    #[test]
    fn test_nested_mix() {
        let expr_str = "(mix (mix (fluid 0.0 1) (fluid 0.2 1)) (fluid 0.1 1))";
        let expr = Expr::parse(expr_str).unwrap();
        let graph_wrapper: Graph = (&expr).into();

        assert_eq!(graph_wrapper.graph.node_count(), 5); // Two Mix and three Fluids
        assert_eq!(graph_wrapper.graph.edge_count(), 4); // Edges connecting Mixes to Fluids
    }
}
