//! Black-box tests against fluido-regularization's public API: feed a raw mixer-graph DOT
//! string in, check the regularized DOT string that comes back. No crate-internal types are
//! used, so these parse the fixed `export_dot_graph` text format directly.

use fluido_regularization::{
    regularize_dot, regularize_dot_with_config, storage_bounds_dot, RegularizationConfig,
};
use fluido_types::cost::CostConfig;
use std::collections::HashMap;

struct ParsedDot {
    labels: HashMap<usize, String>,
    edges: Vec<(usize, usize)>,
}

fn parse(dot: &str) -> ParsedDot {
    let mut labels = HashMap::new();
    let mut edges = Vec::new();

    for line in dot.lines() {
        let line = line.trim();
        if let Some((lhs, rhs)) = line.split_once("->") {
            let from: usize = lhs.trim().parse().expect("edge source id");
            let to: usize = rhs
                .trim()
                .split('[')
                .next()
                .unwrap()
                .trim()
                .parse()
                .expect("edge target id");
            edges.push((from, to));
        } else if let Some((id_part, rest)) = line.split_once('[') {
            if let Ok(id) = id_part.trim().parse::<usize>() {
                let label_start = rest.find('"').expect("quoted label") + 1;
                let label_end = rest[label_start..].find('"').unwrap() + label_start;
                labels.insert(id, rest[label_start..label_end].to_string());
            }
        }
    }

    ParsedDot { labels, edges }
}

fn assert_all_mix_nodes_have_two_inputs(dot: &str) {
    let parsed = parse(dot);
    let mut fan_in: HashMap<usize, usize> = HashMap::new();
    for &(_, to) in &parsed.edges {
        *fan_in.entry(to).or_insert(0) += 1;
    }
    for (&id, label) in &parsed.labels {
        if label == "mix" {
            let count = fan_in.get(&id).copied().unwrap_or(0);
            assert_eq!(count, 2, "mix node {id} has {count} inputs");
        }
    }
}

/// Mixing and splitting happen in the same physical step, so a mix's two input droplets come
/// out as two output droplets — one mix instance can feed up to 2 consumers for free. A
/// reactant dispense has no such bonus: one dispense is one droplet, so it may feed at most 1.
fn assert_within_physical_capacity(dot: &str) {
    let parsed = parse(dot);
    let mut fan_out: HashMap<usize, usize> = HashMap::new();
    for &(from, _) in &parsed.edges {
        *fan_out.entry(from).or_insert(0) += 1;
    }
    for (&id, label) in &parsed.labels {
        let capacity = if label == "mix" { 2 } else { 1 };
        let count = fan_out.get(&id).copied().unwrap_or(0);
        assert!(
            count <= capacity,
            "node {id} ({label}) feeds {count} consumers, over its capacity of {capacity}"
        );
    }
}

/// A regularized mixer graph must have exactly one sink (zero-outdegree) node: the final
/// output. More than one means the graph is disconnected — part of the computation was
/// silently orphaned during duplication.
fn assert_single_root(dot: &str) {
    let parsed = parse(dot);
    let mut has_outgoing: HashMap<usize, bool> = HashMap::new();
    for &(from, _) in &parsed.edges {
        has_outgoing.insert(from, true);
    }
    let sinks: Vec<usize> = parsed
        .labels
        .keys()
        .copied()
        .filter(|id| !has_outgoing.get(id).copied().unwrap_or(false))
        .collect();
    assert_eq!(
        sinks.len(),
        1,
        "expected exactly one root (sink) node, found {sinks:?}"
    );
}

/// Parses a leaf label like `(fluid 0.375 1.0)` and returns its concentration.
fn parse_fluid_label(label: &str) -> f64 {
    let inner = label
        .strip_prefix("(fluid ")
        .and_then(|s| s.strip_suffix(')'))
        .unwrap_or_else(|| panic!("not a fluid leaf label: {label}"));
    inner.split_whitespace().next().unwrap().parse().unwrap()
}

/// Walks a mixer-graph DOT string from its reactant leaves up to its single root, combining
/// each `mix` node's two inputs the way MixLang defines `Mix` (a plain 1:1 average — see the
/// README: `Mix = (elem1 + elem2) / 2`, independent of volume), and returns the concentration
/// at the root. Used to check that regularizing a graph (duplicating shared nodes into separate
/// physical mixes) doesn't change what concentration the mixer actually produces.
fn evaluate_output_concentration(dot: &str) -> f64 {
    let parsed = parse(dot);

    let mut predecessors: HashMap<usize, Vec<usize>> = HashMap::new();
    let mut has_outgoing: HashMap<usize, bool> = HashMap::new();
    for &(from, to) in &parsed.edges {
        predecessors.entry(to).or_default().push(from);
        has_outgoing.insert(from, true);
    }

    let roots: Vec<usize> = parsed
        .labels
        .keys()
        .copied()
        .filter(|id| !has_outgoing.get(id).copied().unwrap_or(false))
        .collect();
    assert_eq!(roots.len(), 1, "expected exactly one root (sink) node, found {roots:?}");
    let root = roots[0];

    fn eval(
        node: usize,
        labels: &HashMap<usize, String>,
        predecessors: &HashMap<usize, Vec<usize>>,
        memo: &mut HashMap<usize, f64>,
    ) -> f64 {
        if let Some(&result) = memo.get(&node) {
            return result;
        }

        let label = &labels[&node];
        let result = if label == "mix" {
            let inputs = predecessors
                .get(&node)
                .unwrap_or_else(|| panic!("mix node {node} has no inputs"));
            assert_eq!(inputs.len(), 2, "mix node {node} has {} inputs", inputs.len());

            let c1 = eval(inputs[0], labels, predecessors, memo);
            let c2 = eval(inputs[1], labels, predecessors, memo);
            (c1 + c2) / 2.0
        } else {
            parse_fluid_label(label)
        };

        memo.insert(node, result);
        result
    }

    let mut memo = HashMap::new();
    eval(root, &parsed.labels, &predecessors, &mut memo)
}

#[test]
fn regularization_preserves_output_concentration() {
    // Target 0.375 from inputs {1.0, 0.0}, as actually found by the DAG-aware extractor for
    // `(mix (mix 1.0 0.0) (mix (mix 1.0 0.0) 0.0))`: node 1 (mix(1.0, 0.0) = 0.5) feeds both
    // node 4 and node 0 — its two natural paired outputs, so this needs no duplication at all.
    let dot = r#"digraph {
    0 [ label = "mix"]
    1 [ label = "mix"]
    2 [ label = "(fluid 1.0 1.0)"]
    3 [ label = "(fluid 0.0 1.0)"]
    4 [ label = "mix"]
    2 -> 1 [ label = "()"]
    3 -> 1 [ label = "()"]
    1 -> 4 [ label = "()"]
    3 -> 4 [ label = "()"]
    1 -> 0 [ label = "()"]
    4 -> 0 [ label = "()"]
}"#;

    let raw_concentration = evaluate_output_concentration(dot);
    assert!(
        (raw_concentration - 0.375).abs() < 1e-9,
        "raw graph should evaluate to 0.375, got {raw_concentration}"
    );

    let regularized = regularize_dot(dot).unwrap();

    // Regularizing must not change what the mixer actually produces, only how many physical
    // droplets it takes to produce it.
    assert_within_physical_capacity(&regularized);
    let regularized_concentration = evaluate_output_concentration(&regularized);
    assert!(
        (regularized_concentration - raw_concentration).abs() < 1e-9,
        "regularization changed the output concentration: {raw_concentration} -> {regularized_concentration}"
    );
}

#[test]
fn regularizes_fluido_style_dot() {
    let dot = r#"digraph {
    0 [ label = mix]
    1 [ label = mix]
    2 [ label = (0,1)]
    3 [ label = (1,1)]
    4 [ label = mix]
    5 [ label = (0,1)]
    6 [ label = (1,1)]
    1 -> 0 [ label = "()"]
    4 -> 0 [ label = "()"]
    2 -> 1 [ label = "()"]
    3 -> 1 [ label = "()"]
    5 -> 4 [ label = "()"]
    6 -> 4 [ label = "()"]
}"#;

    let regularized = regularize_dot(dot).unwrap();

    assert!(regularized.starts_with("digraph {\n"));
    assert!(regularized.contains("label = \"mix\""));
    assert!(regularized.contains("label = \"(0,1)\""));
    assert_all_mix_nodes_have_two_inputs(&regularized);
}

#[test]
fn regularization_preserves_parallel_uses_as_separate_mix_inputs() {
    let dot = r#"digraph {
    0 [ label = mix]
    1 [ label = mix]
    2 [ label = (0,1)]
    3 [ label = (1,1)]
    1 -> 0 [ label = "()"]
    1 -> 0 [ label = "()"]
    2 -> 1 [ label = "()"]
    3 -> 1 [ label = "()"]
}"#;

    let regularized = regularize_dot(dot).unwrap();

    assert_all_mix_nodes_have_two_inputs(&regularized);
}

#[test]
fn regularization_leaves_a_mix_feeding_exactly_two_consumers_alone() {
    // Node 1 (mix) feeds both node 0 and node 2 — its two natural paired outputs. Mixing and
    // splitting happen in the same physical step, so this is free: no duplication needed.
    // Node 7 mixes 0 and 2 into the single final output, matching how a real extracted
    // expression has one root.
    let dot = r#"digraph {
    0 [ label = mix]
    1 [ label = mix]
    2 [ label = mix]
    3 [ label = (0,1)]
    4 [ label = (1,1)]
    5 [ label = (0,1)]
    6 [ label = (1,1)]
    7 [ label = mix]
    1 -> 0 [ label = "()"]
    5 -> 0 [ label = "()"]
    1 -> 2 [ label = "()"]
    6 -> 2 [ label = "()"]
    3 -> 1 [ label = "()"]
    4 -> 1 [ label = "()"]
    0 -> 7 [ label = "()"]
    2 -> 7 [ label = "()"]
}"#;

    let regularized = regularize_dot_with_config(
        dot,
        RegularizationConfig {
            cost_params: CostConfig::new(1.0, 1.0, 0.1),
            ..Default::default()
        },
    )
    .unwrap();

    assert_within_physical_capacity(&regularized);
    assert_all_mix_nodes_have_two_inputs(&regularized);
    // Free capacity means no duplication was needed: same node count as the input.
    assert_eq!(parse(&regularized).labels.len(), 8, "expected no duplication for a 2-consumer mix");
}

#[test]
fn regularization_duplicates_a_mix_feeding_three_consumers_even_when_storage_is_cheap() {
    // Node 1 (mix) feeds THREE consumers (0, 2, 8) — one more than a single mix instance can
    // supply for free (2 paired outputs). With cheap storage this used to be left as-is
    // (savings <= 0), leaving an invalid graph where one physical droplet is consumed by three
    // different mixes. Node 10 combines everything into the single final output.
    let dot = r#"digraph {
    0 [ label = mix]
    1 [ label = mix]
    2 [ label = mix]
    3 [ label = (0,1)]
    4 [ label = (1,1)]
    5 [ label = (0,1)]
    6 [ label = (1,1)]
    7 [ label = mix]
    8 [ label = mix]
    9 [ label = (0,1)]
    10 [ label = mix]
    1 -> 0 [ label = "()"]
    5 -> 0 [ label = "()"]
    1 -> 2 [ label = "()"]
    6 -> 2 [ label = "()"]
    3 -> 1 [ label = "()"]
    4 -> 1 [ label = "()"]
    0 -> 7 [ label = "()"]
    2 -> 7 [ label = "()"]
    1 -> 8 [ label = "()"]
    9 -> 8 [ label = "()"]
    7 -> 10 [ label = "()"]
    8 -> 10 [ label = "()"]
}"#;

    let regularized = regularize_dot_with_config(
        dot,
        RegularizationConfig {
            cost_params: CostConfig::new(1.0, 1.0, 0.1),
            ..Default::default()
        },
    )
    .unwrap();

    assert_within_physical_capacity(&regularized);
    assert_all_mix_nodes_have_two_inputs(&regularized);
    assert_single_root(&regularized);
}

#[test]
fn regularization_duplicates_reused_reactants() {
    // A chain of mixes (6->5->4->3->1->0) where every mix has exactly one consumer, but the
    // two reactant leaves (2 and 7) each feed several different mixes directly. Reactant
    // reuse is just as physically invalid as mix-output reuse: each is a single dispensed
    // droplet, consumed once.
    let dot = r#"digraph {
    0 [ label = "mix"]
    1 [ label = "mix"]
    2 [ label = "(fluid 0.0 1.0)"]
    3 [ label = "mix"]
    4 [ label = "mix"]
    5 [ label = "mix"]
    6 [ label = "mix"]
    7 [ label = "(fluid 1.0 1.0)"]
    2 -> 6 [ label = "()"]
    7 -> 6 [ label = "()"]
    6 -> 5 [ label = "()"]
    7 -> 5 [ label = "()"]
    2 -> 4 [ label = "()"]
    5 -> 4 [ label = "()"]
    2 -> 3 [ label = "()"]
    4 -> 3 [ label = "()"]
    2 -> 1 [ label = "()"]
    3 -> 1 [ label = "()"]
    1 -> 0 [ label = "()"]
    2 -> 0 [ label = "()"]
}"#;

    let regularized = regularize_dot(dot).unwrap();

    assert_within_physical_capacity(&regularized);
    assert_all_mix_nodes_have_two_inputs(&regularized);
}

#[test]
fn storage_cost_changes_mix_count() {
    let dot = r#"digraph {
    0 [ label = mix]
    1 [ label = (fluid 0.0 1.0)]
    2 [ label = mix]
    3 [ label = mix]
    4 [ label = mix]
    5 [ label = mix]
    6 [ label = mix]
    7 [ label = mix]
    8 [ label = mix]
    9 [ label = (fluid 1.0 1.0)]
    1 -> 8 [ label = "()"]
    9 -> 8 [ label = "()"]
    8 -> 7 [ label = "()"]
    1 -> 7 [ label = "()"]
    7 -> 6 [ label = "()"]
    9 -> 6 [ label = "()"]
    6 -> 5 [ label = "()"]
    9 -> 5 [ label = "()"]
    1 -> 4 [ label = "()"]
    5 -> 4 [ label = "()"]
    4 -> 3 [ label = "()"]
    1 -> 3 [ label = "()"]
    3 -> 2 [ label = "()"]
    9 -> 2 [ label = "()"]
    1 -> 0 [ label = "()"]
    2 -> 0 [ label = "()"]
}"#;

    let mix_count = |dot: &str| dot.lines().filter(|l| l.contains("label = \"mix\"")).count();

    let low = regularize_dot_with_config(
        dot,
        RegularizationConfig {
            cost_params: CostConfig::new(1.0, 0.0, 0.1),
            ..Default::default()
        },
    )
    .unwrap();

    let high = regularize_dot_with_config(
        dot,
        RegularizationConfig {
            cost_params: CostConfig::new(1.0, 0.0, 10.0),
            ..Default::default()
        },
    )
    .unwrap();

    println!("low  cost → mix count: {}", mix_count(&low));
    println!("high cost → mix count: {}", mix_count(&high));

    assert!(
        mix_count(&high) >= mix_count(&low),
        "high storage cost should produce >= mix nodes (duplication preferred)"
    );
}

#[test]
fn regularization_does_not_disconnect_the_graph() {
    // A real DAG-extractor output (target 1/3 at denominator 3) that, before the fix, made
    // `remove_unreachable_nodes` corrupt the graph into 4 disconnected components instead of
    // 1: it removed nodes by iterating a snapshot of NodeIndex values taken before any
    // removal, but petgraph's `Graph::remove_node` swap-removes (reassigning the *last* node's
    // index into the removed slot), so later removals in that loop deleted or mangled the
    // wrong nodes once earlier ones had shifted things around. Fixed by using `retain_nodes`,
    // which removes the whole set correctly in one pass.
    let dot = r#"digraph {
    0 [ label = mix]
    1 [ label = mix]
    2 [ label = mix]
    3 [ label = mix]
    4 [ label = mix]
    5 [ label = mix]
    6 [ label = mix]
    7 [ label = mix]
    8 [ label = (fluid 1.0 1.0)]
    9 [ label = (fluid 0.0 1.0)]
    10 [ label = mix]
    11 [ label = mix]
    12 [ label = mix]
    13 [ label = mix]
    14 [ label = mix]
    15 [ label = mix]
    16 [ label = mix]
    8 -> 7 [ label = "()"]
    9 -> 7 [ label = "()"]
    7 -> 6 [ label = "()"]
    9 -> 6 [ label = "()"]
    6 -> 5 [ label = "()"]
    7 -> 5 [ label = "()"]
    8 -> 10 [ label = "()"]
    9 -> 10 [ label = "()"]
    5 -> 4 [ label = "()"]
    10 -> 4 [ label = "()"]
    4 -> 3 [ label = "()"]
    8 -> 3 [ label = "()"]
    3 -> 2 [ label = "()"]
    9 -> 2 [ label = "()"]
    2 -> 1 [ label = "()"]
    8 -> 1 [ label = "()"]
    8 -> 13 [ label = "()"]
    6 -> 13 [ label = "()"]
    8 -> 14 [ label = "()"]
    9 -> 14 [ label = "()"]
    13 -> 12 [ label = "()"]
    14 -> 12 [ label = "()"]
    8 -> 16 [ label = "()"]
    9 -> 16 [ label = "()"]
    8 -> 15 [ label = "()"]
    16 -> 15 [ label = "()"]
    12 -> 11 [ label = "()"]
    15 -> 11 [ label = "()"]
    1 -> 0 [ label = "()"]
    11 -> 0 [ label = "()"]
}"#;

    // Run several times: the corruption depended on HashSet/HashMap iteration order, which is
    // randomized per process, so a single run could get lucky.
    for _ in 0..10 {
        let regularized = regularize_dot(dot).unwrap();
        assert_single_root(&regularized);
        assert_within_physical_capacity(&regularized);
        assert_all_mix_nodes_have_two_inputs(&regularized);
    }
}

#[test]
fn storage_cost_unshares_only_when_the_saved_storage_pays_for_the_copy() {
    // The DAG extractor's design for 140/256 (35/64): mix 5 (1/2) feeds mixes 4 and 0, and
    // mix 4 (1/4) feeds mixes 7 and 3. Run in its best order it needs 2 storage modules.
    // Giving mix 0 its own copy of 1/2 costs one mix and one reactant, and brings the minimum
    // down to 1 module. With mixing, reactant and storage all costing 1 the copy costs 2 and
    // saves 1, so the graph must stay as extracted; with storage costing 3 it saves 3 and the
    // copy must be made.
    let dot = r#"digraph {
    0 [ label = mix]
    1 [ label = mix]
    2 [ label = (fluid 1.0 1.0)]
    3 [ label = mix]
    4 [ label = mix]
    5 [ label = mix]
    6 [ label = (fluid 0.0 1.0)]
    7 [ label = mix]
    2 -> 5 [ label = "()"]
    6 -> 5 [ label = "()"]
    5 -> 4 [ label = "()"]
    6 -> 4 [ label = "()"]
    4 -> 7 [ label = "()"]
    6 -> 7 [ label = "()"]
    4 -> 3 [ label = "()"]
    7 -> 3 [ label = "()"]
    2 -> 1 [ label = "()"]
    3 -> 1 [ label = "()"]
    1 -> 0 [ label = "()"]
    5 -> 0 [ label = "()"]
}"#;

    let regularize = |storage_cost: f64| {
        regularize_dot_with_config(
            dot,
            RegularizationConfig {
                cost_params: CostConfig::new(1.0, 1.0, storage_cost),
                ..Default::default()
            },
        )
        .unwrap()
    };
    let mixes = |dot: &str| parse(dot).labels.values().filter(|l| *l == "mix").count();
    let reactants = |dot: &str| {
        parse(dot)
            .labels
            .values()
            .filter(|l| l.starts_with("(fluid 1.0"))
            .count()
    };

    let cheap = regularize(1.0);
    let costly = regularize(3.0);
    for regularized in [&cheap, &costly] {
        assert_within_physical_capacity(regularized);
        assert_all_mix_nodes_have_two_inputs(regularized);
        assert_single_root(regularized);
        assert!((evaluate_output_concentration(regularized) - 140.0 / 256.0).abs() < 1e-12);
    }

    assert_eq!((mixes(&cheap), reactants(&cheap)), (6, 2), "storage cost 1 must not un-share");
    assert_eq!(storage_bounds_dot(&cheap).unwrap().measure(), 2);

    assert_eq!((mixes(&costly), reactants(&costly)), (7, 3), "storage cost 3 must un-share 1/2");
    assert_eq!(storage_bounds_dot(&costly).unwrap().measure(), 1);
}

/// A multi-target graph: 1/2 is a target, and it also feeds the 1/4 and 3/4 targets. With its
/// output counted as a consumer, mix(0, 1) has three uses, so a second instance is needed, and
/// every output must survive regularization (not just the one reaching the most nodes).
#[test]
fn every_output_is_kept_and_counts_as_a_consumer() {
    let dot = r#"digraph {
    0 [ label = mix]
    1 [ label = (fluid 0.0 1.0)]
    2 [ label = (fluid 1.0 1.0)]
    3 [ label = mix]
    4 [ label = mix]
    5 [ label = output 0.5]
    6 [ label = output 0.25]
    7 [ label = output 0.75]
    1 -> 0 [ label = "()"]
    2 -> 0 [ label = "()"]
    0 -> 3 [ label = "()"]
    1 -> 3 [ label = "()"]
    0 -> 4 [ label = "()"]
    2 -> 4 [ label = "()"]
    0 -> 5 [ label = "()"]
    3 -> 6 [ label = "()"]
    4 -> 7 [ label = "()"]
}
"#;
    let parsed = parse(&regularize_dot(dot).unwrap());
    let mut outputs: Vec<&str> = parsed
        .labels
        .values()
        .filter(|l| l.starts_with("output"))
        .map(String::as_str)
        .collect();
    outputs.sort();
    assert_eq!(outputs, ["output 0.25", "output 0.5", "output 0.75"]);

    let consumers = |n: usize| parsed.edges.iter().filter(|(from, _)| *from == n).count();
    for (&id, label) in &parsed.labels {
        match label.as_str() {
            "mix" => assert!((1..=2).contains(&consumers(id)), "mix {id} feeds {}", consumers(id)),
            l if l.starts_with("(fluid") => assert_eq!(consumers(id), 1, "dispense {id}"),
            _ => assert_eq!(consumers(id), 0, "output {id}"),
        }
    }
    let mixes = parsed.labels.values().filter(|l| *l == "mix").count();
    assert_eq!(mixes, 4, "mix(0, 1) runs twice for its three droplets");
}
