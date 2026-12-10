use nom::{
    bytes::complete::{tag, take_until},
    character::complete::{char, digit1, multispace0},
    combinator::map,
    sequence::delimited,
    IResult,
};
use petgraph::graph::{DiGraph, NodeIndex};
use std::collections::HashMap;

#[derive(Debug, Clone)]
pub struct Node {
    pub id: usize,
    pub label: String,
}

impl Node {
    /// An explicit target output (`output <concentration>`), as multi-target mixer graphs have.
    /// It consumes one droplet and produces nothing.
    pub fn is_output(&self) -> bool {
        self.label.starts_with("output")
    }
}

#[derive(Debug, Clone)]
pub struct Edge {
    pub from: usize,
    pub to: usize,
    pub label: String,
}

#[derive(Debug)]
pub struct DotGraph {
    pub nodes: Vec<Node>,
    pub edges: Vec<Edge>,
}

fn parse_number(input: &str) -> IResult<&str, usize> {
    map(digit1, |s: &str| s.parse().unwrap())(input)
}

fn parse_quoted_string(input: &str) -> IResult<&str, String> {
    map(
        delimited(char('"'), take_until("\""), char('"')),
        |s: &str| s.to_string(),
    )(input)
}

fn parse_label(input: &str) -> IResult<&str, String> {
    let (input, _) = multispace0(input)?;
    if input.starts_with('"') {
        parse_quoted_string(input)
    } else {
        map(take_until("]"), |s: &str| s.trim().to_string())(input)
    }
}

fn parse_node(input: &str) -> IResult<&str, Node> {
    let (input, _) = multispace0(input)?;
    let (input, id) = parse_number(input)?;
    let (input, _) = multispace0(input)?;
    let (input, _) = char('[')(input)?;
    let (input, _) = multispace0(input)?;
    let (input, _) = tag("label")(input)?;
    let (input, _) = multispace0(input)?;
    let (input, _) = char('=')(input)?;
    let (input, label) = parse_label(input)?;
    let (input, _) = multispace0(input)?;
    let (input, _) = char(']')(input)?;

    Ok((input, Node { id, label }))
}

fn parse_edge(input: &str) -> IResult<&str, Edge> {
    let (input, _) = multispace0(input)?;
    let (input, from) = parse_number(input)?;
    let (input, _) = multispace0(input)?;
    let (input, _) = tag("->")(input)?;
    let (input, _) = multispace0(input)?;
    let (input, to) = parse_number(input)?;
    let (input, _) = multispace0(input)?;
    let (input, _) = char('[')(input)?;
    let (input, _) = multispace0(input)?;
    let (input, _) = tag("label")(input)?;
    let (input, _) = multispace0(input)?;
    let (input, _) = char('=')(input)?;
    let (input, label) = parse_label(input)?;
    let (input, _) = multispace0(input)?;
    let (input, _) = char(']')(input)?;

    Ok((input, Edge { from, to, label }))
}

fn parse_statement(input: &str) -> IResult<&str, Option<(Option<Node>, Option<Edge>)>> {
    let (input, _) = multispace0(input)?;

    let node_result = parse_node(input);
    if let Ok((input, node)) = node_result {
        return Ok((input, Some((Some(node), None))));
    }

    let edge_result = parse_edge(input);
    if let Ok((input, edge)) = edge_result {
        return Ok((input, Some((None, Some(edge)))));
    }

    Ok((input, None))
}

pub fn parse_dot(input: &str) -> Result<DotGraph, String> {
    let mut nodes = Vec::new();
    let mut edges = Vec::new();

    let lines: Vec<&str> = input.lines().collect();

    for line in lines {
        let trimmed = line.trim();

        if trimmed.starts_with("digraph") || trimmed == "}" || trimmed.is_empty() {
            continue;
        }

        if let Ok((_, Some((node_opt, edge_opt)))) = parse_statement(trimmed) {
            if let Some(node) = node_opt {
                nodes.push(node);
            }
            if let Some(edge) = edge_opt {
                edges.push(edge);
            }
        }
    }

    Ok(DotGraph { nodes, edges })
}

pub fn build_petgraph(dot: &DotGraph) -> DiGraph<Node, String> {
    let mut graph = DiGraph::new();
    let mut node_map: HashMap<usize, NodeIndex> = HashMap::new();

    for node in &dot.nodes {
        let idx = graph.add_node(node.clone());
        node_map.insert(node.id, idx);
    }

    for edge in &dot.edges {
        if let (Some(&from_idx), Some(&to_idx)) = (node_map.get(&edge.from), node_map.get(&edge.to))
        {
            graph.add_edge(from_idx, to_idx, edge.label.clone());
        }
    }

    graph
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_simple_dot() {
        let input = r#"digraph {
    0 [ label = "mix"]
    1 [ label = "mix"]
    1 -> 0 [ label = "()"]
}"#;
        let result = parse_dot(input);
        assert!(result.is_ok());
        let dot = result.unwrap();
        assert_eq!(dot.nodes.len(), 2);
        assert_eq!(dot.edges.len(), 1);
    }
}
