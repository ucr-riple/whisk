use egg::{Id, Language, RecExpr};
use std::collections::{HashMap, HashSet, VecDeque};

use crate::{ArithmeticAnalysis, MixLang};
use fluido_types::{cost::CostConfig, fluid::Concentration};

type EGraph = egg::EGraph<MixLang, ArithmeticAnalysis>;

/// The best known way to build one e-class: the e-node chosen for every e-class reachable from
/// it, and the exact cost of building that sub-DAG.
#[derive(Clone)]
struct Solution {
    /// e-class → index into `egraph[class].nodes` of the e-node chosen for it. Holds exactly the
    /// e-classes reachable from this solution's root, so it is closed and acyclic.
    choices: HashMap<Id, usize>,
    /// Sum over the sub-DAG of each chosen e-node's base cost times its physical instances.
    total: f64,
    /// Physical mix operations in the sub-DAG. Breaks ties between equal-cost solutions: when
    /// mixing is free, a leaner sub-DAG leaves spare droplets that a parent can share for free.
    mixes: u64,
}

impl Solution {
    fn is_better_than(&self, other: &Solution) -> bool {
        self.total < other.total || (self.total == other.total && self.mixes < other.mixes)
    }
}

/// A fixed partial design the search builds on top of: the sub-DAG already chosen for some
/// roots (in multi-target extraction, every target except the one being re-extracted). Its
/// e-classes are pinned to their chosen e-node, and every candidate is priced by what it adds to
/// the base: the exact cost of building the base's roots plus the candidate, minus the base's own
/// cost. A droplet the base makes anyway (the spare output of a mix run once for one use) is
/// therefore free to the candidate, which is what lets targets share intermediates.
#[derive(Default)]
struct Base {
    /// e-class → chosen e-node, closed under children like `Solution::choices`.
    choices: HashMap<Id, usize>,
    roots: Vec<Id>,
    total: f64,
    mixes: u64,
}

/// A joint design for several targets: one e-node per e-class of the shared sub-DAG.
pub struct MultiDesign {
    /// One expression per target, built from the shared choices, so a subexpression used by
    /// several targets is structurally identical in each of them.
    pub exprs: Vec<RecExpr<MixLang>>,
    /// Exact cost of building every target once from the shared sub-DAG.
    pub total: f64,
    /// Physical mix operations in the shared sub-DAG.
    pub mixes: u64,
}

/// Fixpoint state shared across `GreedyDAGExtractor::improve` calls.
#[derive(Default)]
struct Search {
    /// e-class → best solution found so far.
    best: HashMap<Id, Solution>,
    /// e-class → how many times its best solution has changed (absent = no solution yet).
    version: HashMap<Id, u32>,
    /// (e-class, e-node index) → its children's versions when it was last priced. Every e-node in
    /// `MixLang` has at most two children.
    priced: HashMap<(Id, usize), [u32; 2]>,
}

/// DAG-aware extractor implementing the paper's sharing rule, priced the way the mixer is built.
///
/// Mixing and splitting happen in one physical step, so one mix instance yields two droplets: a
/// mix e-class used N times needs ceil(N/2) instances (`fluido_ir::graph::Graph::add_expr` pairs
/// uses the same way: 1 use = 1 op, 2 uses = 1 op, 3 uses = 2 ops, ...), and every instance draws
/// its own inputs once. A fluid dispense is never shared: each use of a leaf is its own droplet
/// (regularization splits them). Each candidate is priced by pushing these instance counts down its
/// concrete sub-DAG, so the cost reported for the extracted expression is exactly what the mixer
/// graph will contain.
///
/// The search is a bottom-up fixpoint over every e-node: an e-class is re-examined whenever one of
/// its children finds a better solution, until nothing improves. It is not a memoized DFS: almost
/// every class in this e-graph can reach itself (`mix(x, x) = x`, and mix pairs whose inputs average
/// back to an ancestor), so a DFS that cuts cycles and caches its first answer freezes choices that
/// depended on which classes happened to be on the stack at the time.
pub struct GreedyDAGExtractor {
    input_space: HashSet<Concentration>,
    cost: CostConfig,
}

impl GreedyDAGExtractor {
    pub fn new(input_space: HashSet<Concentration>, cost: CostConfig) -> Self {
        Self { input_space, cost }
    }

    pub fn find_best(&self, egraph: &EGraph, root: Id) -> Option<(RecExpr<MixLang>, f64)> {
        let root = egraph.find(root);
        let parents = parents_of(egraph);
        let best = self.search(egraph, &parents, &Base::default());
        let solution = best.get(&root)?;
        let (choices, total, _) = self.refine(egraph, &parents, &[root], solution.choices.clone());
        let mut expr = RecExpr::default();
        build_expression(egraph, root, &choices, &mut expr, &mut HashMap::new());
        Some((expr, total))
    }

    /// Extracts one sub-DAG that builds every root, priced jointly: an intermediate used by
    /// several targets is paid for by its physical instances across all of them, exactly as for
    /// uses within one target. Duplicate roots (the same concentration asked for twice) are
    /// built once per request.
    ///
    /// The joint optimum is not searched exhaustively. Starting from each rotation of the target
    /// order, targets are extracted one at a time on top of the ones before them (each one exact
    /// given the rest), then each target is re-extracted on top of all the others until a full
    /// round improves nothing. The best design over all starting orders is returned. Every design
    /// it returns is priced exactly, and it is never worse than extracting each target alone and
    /// merging the results: the first target of every start is extracted alone, and each later
    /// one is free to ignore what came before it.
    pub fn find_best_multi(&self, egraph: &EGraph, roots: &[Id]) -> Option<MultiDesign> {
        let roots: Vec<Id> = roots.iter().map(|&root| egraph.find(root)).collect();
        if roots.is_empty() {
            return None;
        }
        let parents = parents_of(egraph);

        let mut best: Option<(Vec<HashMap<Id, usize>>, f64, u64)> = None;
        for start in 0..roots.len() {
            let order: Vec<usize> = (0..roots.len()).map(|k| (start + k) % roots.len()).collect();
            // per_target[i]: the closed choice map that builds roots[i]. All of them agree on
            // shared e-classes, because each is extracted with the others pinned.
            let mut per_target: Vec<Option<HashMap<Id, usize>>> = vec![None; roots.len()];
            for &i in &order {
                let base = self.base_from(egraph, &roots, &per_target, i);
                let found = self.search(egraph, &parents, &base).remove(&roots[i])?;
                per_target[i] = Some(found.choices);
            }
            let mut per_target: Vec<HashMap<Id, usize>> =
                per_target.into_iter().map(Option::unwrap).collect();
            let (mut total, mut mixes) = self.price_joint(egraph, &roots, &per_target);

            // Re-extract each target on top of the others until nothing improves. Each accepted
            // change strictly improves (total, mixes), so this terminates.
            let mut improved = true;
            while improved {
                improved = false;
                for &i in &order {
                    let others: Vec<Option<HashMap<Id, usize>>> = per_target
                        .iter()
                        .enumerate()
                        .map(|(j, choices)| (j != i).then(|| choices.clone()))
                        .collect();
                    let base = self.base_from(egraph, &roots, &others, i);
                    let Some(found) = self.search(egraph, &parents, &base).remove(&roots[i]) else {
                        continue;
                    };
                    let (new_total, new_mixes) = (base.total + found.total, base.mixes + found.mixes);
                    if new_total < total || (new_total == total && new_mixes < mixes) {
                        per_target[i] = found.choices;
                        (total, mixes) = (new_total, new_mixes);
                        improved = true;
                    }
                }
            }

            if best.as_ref().map_or(true, |&(_, t, m)| total < t || (total == t && mixes < m)) {
                best = Some((per_target, total, mixes));
            }
        }

        let (per_target, _, _) = best?;
        // The per-target maps agree on every class they share, so they merge into one design.
        let mut choices = HashMap::new();
        for target in &per_target {
            choices.extend(target.iter().map(|(&class, &node)| (class, node)));
        }
        let (choices, total, mixes) = self.refine(egraph, &parents, &roots, choices);
        let exprs = roots
            .iter()
            .map(|&root| {
                let mut expr = RecExpr::default();
                build_expression(egraph, root, &choices, &mut expr, &mut HashMap::new());
                expr
            })
            .collect();
        Some(MultiDesign { exprs, total, mixes })
    }

    /// Local search over a finished design, for what the bottom-up search can't see: a child
    /// whose cheapest design on its own is not the one that fits the rest of the design.
    ///
    /// The search keeps one best sub-design per e-class and combines children's sub-designs as
    /// they are. For 84/256 the optimum is mix(1/2, 5/32) with 1 reactant: it needs the 5/32
    /// sub-design that is built from the spare droplets of 1/4 and 1/8 and leaves the second 1/2
    /// droplet for the root. That is not the 5/32 sub-design the search stores, so the root came
    /// out at 2 reactants even though the whole optimum is in the e-graph.
    ///
    /// Each round swaps one e-node of the design for another e-node of the same class, with
    /// children built for the context they land in, prices every swap exactly over the whole
    /// design (sub-designs it no longer uses drop out), and keeps the best strictly better one.
    /// Children come from searches run on top of part of the design, which price every e-class by
    /// what it adds to that part, so droplets it makes and leaves unused are free:
    /// - all of the design pinned: both children of the swapped-in e-node built from it;
    /// - only the sub-design of one class x of the design pinned: for an e-node mix(x, y), y built
    ///   from it. This is the one that finds 84/256: the old root's branch is about to drop out,
    ///   so 5/32 must be priced against 1/2's sub-design alone, not against the whole old design
    ///   (where the old branch already uses the spare 1/8 droplet).
    /// Rounds repeat until no swap improves (total, mixes), so this terminates and never returns
    /// a worse design than it was given.
    fn refine(
        &self,
        egraph: &EGraph,
        parents: &HashMap<Id, Vec<Id>>,
        roots: &[Id],
        mut choices: HashMap<Id, usize>,
    ) -> (HashMap<Id, usize>, f64, u64) {
        let empty = HashMap::new();
        loop {
            let (total, mixes, reachable) = self.price(egraph, roots, &choices, &empty);
            choices.retain(|class, _| reachable.contains(class));
            if !total.is_finite() {
                return (choices, total, mixes);
            }
            let base = Base { choices: choices.clone(), roots: roots.to_vec(), total, mixes };
            let given = self.search(egraph, parents, &base);
            // For each mix class x of the design: every class priced on top of x's sub-design.
            let mut given_by: HashMap<Id, HashMap<Id, Solution>> = HashMap::new();
            for &x in &reachable {
                if !matches!(egraph[x].nodes[choices[&x]], MixLang::Mix(_)) {
                    continue;
                }
                let (_, _, closure) = self.price(egraph, &[x], &choices, &empty);
                let pinned: HashMap<Id, usize> =
                    closure.iter().map(|&class| (class, choices[&class])).collect();
                let (t, m, _) = self.price(egraph, &[x], &pinned, &empty);
                let base = Base { choices: pinned, roots: vec![x], total: t, mixes: m };
                given_by.insert(x, self.search(egraph, parents, &base));
            }

            // Parents of each class within the design, to find which classes reach a given one.
            let mut design_parents: HashMap<Id, Vec<Id>> = HashMap::new();
            for (&class, &node) in &choices {
                for &child in egraph[class].nodes[node].children() {
                    design_parents.entry(egraph.find(child)).or_default().push(class);
                }
            }

            let mut classes: Vec<Id> = choices.keys().copied().collect();
            classes.sort();
            let mut best: Option<(HashMap<Id, usize>, f64, u64)> = None;
            for class in classes {
                // The swapped-in children must not reach `class` or any class above it in the
                // design: that would close a cycle.
                let mut above: HashSet<Id> = HashSet::from([class]);
                let mut stack = vec![class];
                while let Some(c) = stack.pop() {
                    for &p in design_parents.get(&c).into_iter().flatten() {
                        if above.insert(p) {
                            stack.push(p);
                        }
                    }
                }
                for (index, node) in egraph[class].nodes.iter().enumerate() {
                    if index == choices[&class] || !matches!(node, MixLang::Mix(_)) {
                        continue;
                    }
                    let children: Vec<Id> =
                        node.children().iter().map(|&child| egraph.find(child)).collect();
                    if children.iter().any(|child| above.contains(child)) {
                        continue;
                    }
                    // Where each child comes from: the whole-design search, or for a child next
                    // to a design class x, the search on top of x's sub-design.
                    let mut sources: Vec<[&HashMap<Id, Solution>; 2]> = vec![[&given, &given]];
                    for (slot, anchor) in children.iter().enumerate() {
                        if let Some(by) = given_by.get(anchor) {
                            let mut pair = [&given, &given];
                            pair[1 - slot] = by;
                            sources.push(pair);
                        }
                    }
                    for source in sources {
                        let mut candidate = choices.clone();
                        candidate.insert(class, index);
                        let mut valid = true;
                        for (slot, &child) in children.iter().enumerate() {
                            if choices.contains_key(&child) {
                                continue;
                            }
                            match source[slot].get(&child) {
                                Some(solution)
                                    if solution.total.is_finite()
                                        && !solution.choices.keys().any(|c| above.contains(c)) =>
                                {
                                    // The solution's choices win: it is closed and avoids every
                                    // class above the swap, so it adds no cycle. Design classes
                                    // it changes are re-priced exactly below with the rest.
                                    for (&c, &n) in &solution.choices {
                                        candidate.insert(c, n);
                                    }
                                }
                                _ => {
                                    valid = false;
                                    break;
                                }
                            }
                        }
                        if !valid {
                            continue;
                        }
                        let (t, m, _) = self.price(egraph, roots, &candidate, &empty);
                        let (bt, bm) = best.as_ref().map_or((total, mixes), |&(_, t, m)| (t, m));
                        if t < bt || (t == bt && m < bm) {
                            best = Some((candidate, t, m));
                        }
                    }
                }
            }
            match best {
                Some((candidate, _, _)) => choices = candidate,
                None => return (choices, total, mixes),
            }
        }
    }

    /// The base for re-extracting `roots[skip]`: every other target that has a design so far.
    fn base_from(
        &self,
        egraph: &EGraph,
        roots: &[Id],
        per_target: &[Option<HashMap<Id, usize>>],
        skip: usize,
    ) -> Base {
        let mut base = Base::default();
        for (i, choices) in per_target.iter().enumerate() {
            if let (true, Some(choices)) = (i != skip, choices) {
                base.roots.push(roots[i]);
                for (&class, &node) in choices {
                    base.choices.insert(class, node);
                }
            }
        }
        let empty = HashMap::new();
        let (total, mixes, _) = self.price(egraph, &base.roots, &base.choices, &empty);
        base.total = total;
        base.mixes = mixes;
        base
    }

    fn price_joint(
        &self,
        egraph: &EGraph,
        roots: &[Id],
        per_target: &[HashMap<Id, usize>],
    ) -> (f64, u64) {
        let mut choices = HashMap::new();
        for target in per_target {
            choices.extend(target.iter().map(|(&class, &node)| (class, node)));
        }
        let (total, mixes, _) = self.price(egraph, roots, &choices, &HashMap::new());
        (total, mixes)
    }

    /// Bottom-up fixpoint: the best solution, on top of `base`, for every e-class. Every update
    /// strictly improves a class's (total, mixes) and there are finitely many acyclic choice
    /// sets, so this terminates.
    fn search(
        &self,
        egraph: &EGraph,
        parents: &HashMap<Id, Vec<Id>>,
        base: &Base,
    ) -> HashMap<Id, Solution> {
        let mut search = Search::default();
        let mut queue: VecDeque<Id> = egraph.classes().map(|class| class.id).collect();
        let mut queued: HashSet<Id> = queue.iter().copied().collect();
        while let Some(class) = queue.pop_front() {
            queued.remove(&class);
            if self.improve(egraph, class, base, &mut search) {
                for &parent in parents.get(&class).into_iter().flatten() {
                    if queued.insert(parent) {
                        queue.push_back(parent);
                    }
                }
            }
        }
        search.best
    }

    /// Prices every e-node of `class` against its children's current best solutions and keeps the
    /// best one. Returns whether `class`'s best solution changed.
    fn improve(&self, egraph: &EGraph, class: Id, base: &Base, search: &mut Search) -> bool {
        let Search { best, version, priced } = search;
        let pinned = base.choices.get(&class).copied();
        let mut changed = false;
        for (index, node) in egraph[class].nodes.iter().enumerate() {
            // A class the base already builds keeps the base's e-node: the design is one DAG.
            if pinned.map_or(false, |pinned| pinned != index) {
                continue;
            }
            let node_cost = self.node_base_cost(egraph, node);
            // Costs are non-negative, so a node whose own cost already exceeds the best can't win.
            // On top of a base this still holds for an unpinned class: the base never uses it, so
            // it runs at least once, and the extra uses it puts on base classes never lower their
            // cost.
            if !node_cost.is_finite() || best.get(&class).map_or(false, |cur| node_cost > cur.total)
            {
                continue;
            }
            // A node's price depends only on its children's solutions. If none changed since it
            // was last priced, it would come out the same, and the best only ever improves.
            let mut child_versions = [0; 2];
            for (slot, &child) in node.children().iter().enumerate() {
                child_versions[slot] = version.get(&egraph.find(child)).copied().unwrap_or(0);
            }
            if priced.insert((class, index), child_versions) == Some(child_versions) {
                continue;
            }

            // Combine the children's solutions. A child whose solution contains `class` would close
            // a cycle. If two children chose differently for the same e-class, the first child's
            // choice is kept for both: they realize the same value, and one shared choice is what
            // lets their uses share physical instances.
            let mut choices: HashMap<Id, usize> = HashMap::new();
            let mut valid = true;
            for &child in node.children() {
                match best.get(&egraph.find(child)) {
                    Some(solution) if !solution.choices.contains_key(&class) => {
                        for (&c, &n) in &solution.choices {
                            choices.entry(c).or_insert(n);
                        }
                    }
                    _ => {
                        valid = false;
                        break;
                    }
                }
            }
            if !valid {
                continue;
            }
            choices.insert(class, index);

            // Price the base's roots plus this class over the base and the candidate together
            // (they agree on every class they share: the base's classes are pinned), and charge
            // the candidate only what it adds.
            let mut roots = base.roots.clone();
            roots.push(class);
            let (total, mixes, _) = self.price(egraph, &roots, &base.choices, &choices);
            // Two children may have chosen differently for one class; the first child's choice was
            // kept, which can leave the other's descendants unreachable. Keep only the closure.
            let (_, _, reachable) = self.price(egraph, &[class], &base.choices, &choices);
            let choices = choices.into_iter().filter(|(c, _)| reachable.contains(c)).collect();
            let candidate = Solution {
                choices,
                total: total - base.total,
                mixes: mixes - base.mixes,
            };
            if best.get(&class).map_or(true, |cur| candidate.is_better_than(cur)) {
                best.insert(class, candidate);
                changed = true;
            }
        }
        if changed {
            *version.entry(class).or_insert(0) += 1;
        }
        changed
    }

    /// Exact cost and physical mix count of building each of `roots` once (a root listed twice
    /// is built twice) from the sub-DAG that `pinned` and `extra` select (`pinned` wins where
    /// both choose), and the e-classes that sub-DAG contains.
    fn price(
        &self,
        egraph: &EGraph,
        roots: &[Id],
        pinned: &HashMap<Id, usize>,
        extra: &HashMap<Id, usize>,
    ) -> (f64, u64, HashSet<Id>) {
        let chosen = |class: &Id| pinned.get(class).or_else(|| extra.get(class)).copied().unwrap();

        // Postorder over the chosen sub-DAG: every class after all of its descendants.
        let mut order = Vec::new();
        let mut seen = HashSet::new();
        let mut stack: Vec<(Id, bool)> = roots.iter().map(|&root| (root, false)).collect();
        while let Some((class, expanded)) = stack.pop() {
            if expanded {
                order.push(class);
                continue;
            }
            if !seen.insert(class) {
                continue;
            }
            stack.push((class, true));
            for &child in egraph[class].nodes[chosen(&class)].children() {
                let child = egraph.find(child);
                if !seen.contains(&child) {
                    stack.push((child, false));
                }
            }
        }

        // Parents before children: a class's uses are final once all its parents are counted.
        let mut uses: HashMap<Id, u64> = HashMap::new();
        for &root in roots {
            *uses.entry(root).or_insert(0) += 1;
        }
        let mut total = 0.0;
        let mut mixes = 0;
        for &class in order.iter().rev() {
            let node = &egraph[class].nodes[chosen(&class)];
            let used = uses.get(&class).copied().unwrap_or(0);
            let instances = if matches!(node, MixLang::Mix(_)) {
                let instances = used.div_ceil(2);
                mixes += instances;
                instances
            } else {
                used
            };
            total += self.node_base_cost(egraph, node) * instances as f64;
            // Each physical instance draws its inputs once.
            for &child in node.children() {
                *uses.entry(egraph.find(child)).or_insert(0) += instances;
            }
        }

        (total, mixes, seen)
    }

    fn node_base_cost(&self, egraph: &EGraph, enode: &MixLang) -> f64 {
        match enode {
            MixLang::LimitedFloat(_) => 0.0,
            MixLang::Add(_) | MixLang::Sub(_) | MixLang::Div(_) | MixLang::Mult(_) => 100.0,
            MixLang::Mix(_) => self.cost.mixing_unit_cost,
            MixLang::Fluid(fl) => {
                let conc_id = egraph.find(fl[0]);
                let vol_id = egraph.find(fl[1]);
                match (
                    egraph[conc_id].data.clone().expect_limited_float(),
                    egraph[vol_id].data.clone().expect_limited_float(),
                ) {
                    (Some(conc), Some(_vol)) => {
                        if !self.input_space.contains(&conc) {
                            f64::INFINITY
                        } else if conc == Concentration::from(1.0) {
                            // reactant_cost prices the pure reactant (100%) specifically — the
                            // precious stock solution — not every dispense. A diluent/buffer
                            // (0% or any other concentration on hand) is free.
                            self.cost.reactant_cost
                        } else {
                            0.0
                        }
                    }
                    _ => f64::INFINITY,
                }
            }
        }
    }
}

/// e-class → e-classes that have an e-node using it as a child.
fn parents_of(egraph: &EGraph) -> HashMap<Id, Vec<Id>> {
    let mut parents: HashMap<Id, Vec<Id>> = HashMap::new();
    for class in egraph.classes() {
        for node in &class.nodes {
            for &child in node.children() {
                parents.entry(egraph.find(child)).or_default().push(class.id);
            }
        }
    }
    parents
}

/// Writes the sub-DAG selected by `choices` into `expr`, one node per e-class, so a value used in
/// several places stays a single shared subexpression.
fn build_expression(
    egraph: &EGraph,
    class: Id,
    choices: &HashMap<Id, usize>,
    expr: &mut RecExpr<MixLang>,
    memo: &mut HashMap<Id, Id>,
) -> Id {
    let class = egraph.find(class);
    if let Some(&position) = memo.get(&class) {
        return position;
    }
    let node = egraph[class].nodes[choices[&class]]
        .clone()
        .map_children(|child| build_expression(egraph, child, choices, expr, memo));
    let position = expr.add(node);
    memo.insert(class, position);
    position
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Physical reactant dispenses in `expr`, using the same pairing as
    /// `fluido_ir::graph::Graph::add_expr` (a mix serves two uses; leaves serve one).
    fn reactant_dispenses(expr: &RecExpr<MixLang>) -> u64 {
        fn visit(expr: &RecExpr<MixLang>, id: Id, uses: &mut HashMap<Id, u64>) -> u64 {
            let count = uses.entry(id).or_insert(0);
            *count += 1;
            let starts_new_instance = *count % 2 == 1;
            match &expr[id] {
                MixLang::Mix(mix) if starts_new_instance => {
                    visit(expr, mix[0], uses) + visit(expr, mix[1], uses)
                }
                MixLang::Fluid(fluid) => match &expr[fluid[0]] {
                    MixLang::LimitedFloat(conc) if *conc == Concentration::from(1.0) => 1,
                    _ => 0,
                },
                _ => 0,
            }
        }
        visit(expr, Id::from(expr.as_ref().len() - 1), &mut HashMap::new())
    }

    /// 3/8 can be made as mix(1/2, 1/4) where 1/4 = mix(1/2, 0): one mix(0, 1) instance feeds both
    /// uses of 1/2, so it needs one reactant dispense. The bit-scanning tree mix(mix(1, 1/2), 0)
    /// needs two. Counting uses instead of physical instances prices both at two.
    #[test]
    fn shared_mix_is_priced_by_physical_instances() {
        let mut egraph = EGraph::default();
        let shared = egraph.add_expr(
            &"(mix (mix (fluid 0.0 1.0) (fluid 1.0 1.0)) (mix (mix (fluid 0.0 1.0) (fluid 1.0 1.0)) (fluid 0.0 1.0)))"
                .parse()
                .unwrap(),
        );
        let bit_scanning = egraph.add_expr(
            &"(mix (mix (fluid 1.0 1.0) (mix (fluid 1.0 1.0) (fluid 0.0 1.0))) (fluid 0.0 1.0))"
                .parse()
                .unwrap(),
        );
        // A self-loop like the ones saturation adds everywhere: mix(x, x) = x.
        let half = egraph.add_expr(&"(mix (fluid 0.0 1.0) (fluid 1.0 1.0))".parse().unwrap());
        let half_from_itself = egraph.add(MixLang::Mix([half, half]));
        egraph.union(half, half_from_itself);
        egraph.union(shared, bit_scanning);
        egraph.rebuild();

        let input_space = [0.0, 1.0].map(Concentration::from).into_iter().collect();
        let extractor = GreedyDAGExtractor::new(input_space, CostConfig::new(0.0, 1.0, 0.0));
        let (expr, cost) = extractor.find_best(&egraph, shared).unwrap();

        assert_eq!(cost, 1.0, "extracted {expr}");
        assert_eq!(reactant_dispenses(&expr), 1, "extracted {expr}");
    }

    fn halves_and_quarters() -> (EGraph, Id, Id, Id) {
        let mut egraph = EGraph::default();
        let half = egraph.add_expr(&"(mix (fluid 0.0 1.0) (fluid 1.0 1.0))".parse().unwrap());
        let water = egraph.add_expr(&"(fluid 0.0 1.0)".parse().unwrap());
        let reactant = egraph.add_expr(&"(fluid 1.0 1.0)".parse().unwrap());
        let quarter = egraph.add(MixLang::Mix([half, water]));
        let three_quarters = egraph.add(MixLang::Mix([half, reactant]));
        egraph.rebuild();
        (egraph, half, quarter, three_quarters)
    }

    /// 1/2 and 1/4 = mix(1/2, 0) together need one mix(0, 1): its two droplets go one to the 1/2
    /// output and one into the 1/4 mix. Built separately they need two, so two reactants.
    #[test]
    fn one_target_feeds_another() {
        let (egraph, half, quarter, _) = halves_and_quarters();
        let input_space = [0.0, 1.0].map(Concentration::from).into_iter().collect();
        let extractor = GreedyDAGExtractor::new(input_space, CostConfig::new(1.0, 1.0, 0.0));

        let design = extractor.find_best_multi(&egraph, &[quarter, half]).unwrap();
        assert_eq!(design.mixes, 2);
        assert_eq!(design.total, 3.0, "2 mixes + 1 reactant");
        assert_eq!(format!("{}", design.exprs[1]), "(mix (fluid 0.0 1.0) (fluid 1.0 1.0))");
    }

    /// 1/4 and 3/4 each use 1/2 once: one mix(0, 1) feeds both.
    #[test]
    fn targets_share_an_intermediate() {
        let (egraph, _, quarter, three_quarters) = halves_and_quarters();
        let input_space = [0.0, 1.0].map(Concentration::from).into_iter().collect();
        let extractor = GreedyDAGExtractor::new(input_space, CostConfig::new(1.0, 1.0, 0.0));

        let (_, alone_q) = extractor.find_best(&egraph, quarter).unwrap();
        let (_, alone_t) = extractor.find_best(&egraph, three_quarters).unwrap();
        assert_eq!(alone_q + alone_t, 7.0, "2 mixes + 1 reactant, then 2 mixes + 2 reactants");

        let design = extractor.find_best_multi(&egraph, &[quarter, three_quarters]).unwrap();
        assert_eq!(design.mixes, 3);
        assert_eq!(design.total, 5.0, "3 mixes + 2 reactants");
    }

    /// The same target twice is built twice: one mix run yields both droplets.
    #[test]
    fn repeated_target_uses_both_droplets() {
        let (egraph, half, _, _) = halves_and_quarters();
        let input_space = [0.0, 1.0].map(Concentration::from).into_iter().collect();
        let extractor = GreedyDAGExtractor::new(input_space, CostConfig::new(1.0, 1.0, 0.0));

        let design = extractor.find_best_multi(&egraph, &[half, half]).unwrap();
        assert_eq!(design.total, 2.0, "1 mix + 1 reactant");
    }

    #[test]
    fn unreachable_target_has_no_design() {
        let (egraph, half, quarter, _) = halves_and_quarters();
        // Without reactant, nothing above 0 can be made.
        let input_space = [0.0].map(Concentration::from).into_iter().collect();
        let extractor = GreedyDAGExtractor::new(input_space, CostConfig::default());
        assert!(extractor.find_best_multi(&egraph, &[half, quarter]).is_none());
    }
}
