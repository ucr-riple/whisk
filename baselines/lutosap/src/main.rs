//! LUTOSAP (Shao, Yang, Yao, Ho and Cai, GLSVLSI 2017): lookup-table sample preparation.
//!
//! Phase I (their Algorithms 1-2): start from `nmax` sample and `nmax` buffer droplets and apply
//! every sequence of at most `nmax` effective 1:1 mix-splits (two droplets of different
//! concentrations). Each mix-split keeps the droplet count, so a state is the multiset of its
//! 2 * nmax droplets. We enumerate states breadth-first and keep each multiset once, at its
//! fewest mix-splits; the paper's DFS revisits them, which changes nothing in the tables because
//! the cost of a multiset only depends on it and the number of mix-splits. A state's cost is
//!     a_s * samples used + a_b * buffers used + a_m * mix-splits.
//! Single-target table: for each concentration, the cheapest state holding a droplet of it.
//! Double-target table: the same for each pair of concentrations.
//!
//! Phase II, multi-target (their Algorithm 3, LUTOSAP_m): sort targets by denominator (largest
//! first); pair the first with every other target through the double table, replay each chain,
//! count the targets its final state holds; take the chain holding the most targets, then the
//! cheapest; emit it and recurse on the targets it does not hold. (The paper removes only the
//! pair; we also remove the other targets the chain already holds, since its droplets are there.)
//! With one target left, use the single table. A pair the double table lacks (it needs more than
//! `nmax` mix-splits together) falls back to two single-target chains.
//!
//! We only accept exact concentrations a / 256, so we index the tables at that resolution. The
//! paper accepts any table value within its tolerance (0.1% at nmax = 10).
//!
//! Usage: lutosap <nmax> <sets.txt> <out_dir>
//!   sets.txt: one set per line, `name: n1 n2 ...` with numerators over 256.
//!   Writes <out_dir>/<weights>/<name>.dot for weights mix (1, 0, 0), reactant (0, 1, 0) and
//!   balanced (1, 1, 0) as (mix-split, sample, buffer), each with a 1e-3 tie-break on the others,
//!   and <out_dir>/summary.csv.

use std::collections::HashMap;
use std::fmt::Write as _;

const TARGET_BITS: u32 = 8;

struct States {
    scale: u16,
    nmax: usize,
    /// Droplet multiset of each state, sorted, 2 * nmax values each, flattened.
    drops: Vec<u16>,
    parent: Vec<u32>,
    mixed: Vec<(u16, u16)>,
    depth: Vec<u8>,
}

impl States {
    fn state(&self, i: usize) -> &[u16] {
        let w = 2 * self.nmax;
        &self.drops[i * w..(i + 1) * w]
    }

    fn build(nmax: usize) -> Self {
        let scale: u16 = 1 << nmax;
        let w = 2 * nmax;
        let mut start = vec![0u16; nmax];
        start.extend(std::iter::repeat(scale).take(nmax));
        let mut s = States { scale, nmax, drops: start.clone(), parent: vec![u32::MAX], mixed: vec![(0, 0)], depth: vec![0] };
        let mut seen: HashMap<Vec<u16>, u32> = HashMap::new();
        seen.insert(start, 0);
        let (mut lo, mut hi) = (0usize, 1usize);
        for n in 0..nmax {
            for i in lo..hi {
                let st: Vec<u16> = s.state(i).to_vec();
                let mut values: Vec<u16> = st.clone();
                values.dedup();
                for a in 0..values.len() {
                    for b in a + 1..values.len() {
                        let (x, y) = (values[a], values[b]);
                        if (x + y) % 2 == 1 {
                            continue; // not representable at this scale
                        }
                        let m = (x + y) / 2;
                        let mut next = st.clone();
                        let px = next.iter().position(|&v| v == x).unwrap();
                        next[px] = m;
                        let py = next.iter().position(|&v| v == y).unwrap();
                        next[py] = m;
                        next.sort_unstable();
                        if seen.contains_key(&next) {
                            continue;
                        }
                        let id = s.parent.len() as u32;
                        s.drops.extend_from_slice(&next);
                        s.parent.push(i as u32);
                        s.mixed.push((x, y));
                        s.depth.push((n + 1) as u8);
                        seen.insert(next, id);
                    }
                }
            }
            lo = hi;
            hi = s.parent.len();
            eprintln!("depth {}: {} new states, {} total", n + 1, hi - lo, hi);
        }
        assert_eq!(s.drops.len(), s.parent.len() * w);
        s
    }

    fn used(&self, i: usize) -> (u32, u32, u32) {
        let st = self.state(i);
        let buffers = self.nmax as u32 - st.iter().filter(|&&v| v == 0).count() as u32;
        let samples = self.nmax as u32 - st.iter().filter(|&&v| v == self.scale).count() as u32;
        (samples, buffers, self.depth[i] as u32)
    }

    fn chain(&self, mut i: usize) -> Vec<(u16, u16)> {
        let mut ops = Vec::new();
        while self.parent[i] != u32::MAX {
            ops.push(self.mixed[i]);
            i = self.parent[i] as usize;
        }
        ops.reverse();
        ops
    }
}

#[derive(Clone, Copy)]
struct Weights {
    name: &'static str,
    mix: f64,
    sample: f64,
    buffer: f64,
}

const WEIGHTS: [Weights; 3] = [
    Weights { name: "mix", mix: 1.0, sample: 1e-3, buffer: 1e-6 },
    Weights { name: "reactant", mix: 1e-3, sample: 1.0, buffer: 1e-6 },
    Weights { name: "balanced", mix: 1.0, sample: 1.0, buffer: 1e-6 },
];

struct Tables {
    /// Per weight: best (cost, state) per target index (numerator over 256).
    single: Vec<Vec<(f64, u32)>>,
    /// Per weight: best (cost, state) per pair index i * 257 + j, i < j.
    double: Vec<Vec<(f64, u32)>>,
}

fn tables(s: &States) -> Tables {
    let n_targets = (1usize << TARGET_BITS) + 1;
    let shift = s.nmax as u32 - TARGET_BITS;
    let mut single = vec![vec![(f64::INFINITY, u32::MAX); n_targets]; WEIGHTS.len()];
    let mut double = vec![vec![(f64::INFINITY, u32::MAX); n_targets * n_targets]; WEIGHTS.len()];
    let mut present: Vec<usize> = Vec::new();
    for i in 0..s.parent.len() {
        let (smp, buf, mixes) = s.used(i);
        present.clear();
        let st = s.state(i);
        for (k, &v) in st.iter().enumerate() {
            if v != 0 && v != s.scale && v % (1 << shift) == 0 && (k == 0 || st[k - 1] != v) {
                present.push((v >> shift) as usize);
            }
        }
        for (w, wt) in WEIGHTS.iter().enumerate() {
            let cost = wt.mix * mixes as f64 + wt.sample * smp as f64 + wt.buffer * buf as f64;
            for &a in &present {
                if cost < single[w][a].0 {
                    single[w][a] = (cost, i as u32);
                }
            }
            for x in 0..present.len() {
                for y in x + 1..present.len() {
                    let key = present[x] * n_targets + present[y];
                    if cost < double[w][key].0 {
                        double[w][key] = (cost, i as u32);
                    }
                }
            }
        }
    }
    Tables { single, double }
}

/// One mixing graph in Whisk's DOT format, built from chains of mix-splits.
struct Dot {
    labels: Vec<String>,
    edges: Vec<(usize, usize)>,
}

impl Dot {
    fn node(&mut self, label: String) -> usize {
        self.labels.push(label);
        self.labels.len() - 1
    }

    /// Replays `ops` from fresh inputs and delivers one droplet of each of `targets`; mixes that
    /// feed no target are dropped. Returns (mixes, samples, buffers) kept.
    fn add_chain(&mut self, ops: &[(u16, u16)], scale: u16, targets: &[u16]) -> (usize, usize, usize) {
        // Replay with droplet identities: producer index into `made` (None = fresh input).
        #[derive(Clone)]
        struct Op {
            inputs: [Option<usize>; 2],
            values: [u16; 2],
        }
        let mut made: Vec<Op> = Vec::new();
        let mut free: HashMap<u16, std::collections::VecDeque<Option<usize>>> = HashMap::new();
        let take = |free: &mut HashMap<u16, std::collections::VecDeque<Option<usize>>>, v: u16| -> Option<usize> {
            if v == 0 || v == scale {
                return None;
            }
            free.get_mut(&v).and_then(|q| q.pop_front()).expect("droplet of this value")
        };
        for &(x, y) in ops {
            let a = take(&mut free, x);
            let b = take(&mut free, y);
            made.push(Op { inputs: [a, b], values: [x, y] });
            let q = free.entry((x + y) / 2).or_default();
            q.push_back(Some(made.len() - 1));
            q.push_back(Some(made.len() - 1));
        }
        let mut delivered = Vec::new();
        for &t in targets {
            delivered.push(take(&mut free, t).expect("target droplet"));
        }
        // Keep only ancestors of delivered droplets.
        let mut keep = vec![false; made.len()];
        let mut stack: Vec<usize> = delivered.clone();
        while let Some(i) = stack.pop() {
            if keep[i] {
                continue;
            }
            keep[i] = true;
            for p in made[i].inputs.iter().flatten() {
                stack.push(*p);
            }
        }
        let mut id = vec![usize::MAX; made.len()];
        let (mut mixes, mut samples, mut buffers) = (0, 0, 0);
        for i in 0..made.len() {
            if !keep[i] {
                continue;
            }
            let mut ins = Vec::new();
            for k in 0..2 {
                match made[i].inputs[k] {
                    Some(p) => ins.push(id[p]),
                    None => {
                        let v = made[i].values[k];
                        if v == 0 {
                            buffers += 1;
                        } else {
                            samples += 1;
                        }
                        ins.push(self.node(format!("(fluid {}.0 1.0)", if v == 0 { 0 } else { 1 })));
                    }
                }
            }
            id[i] = self.node("mix".to_string());
            mixes += 1;
            for p in ins {
                self.edges.push((p, id[i]));
            }
        }
        for (k, &d) in delivered.iter().enumerate() {
            let out = self.node(format!("output {:?}", targets[k] as f64 / scale as f64));
            self.edges.push((id[d], out));
        }
        (mixes, samples, buffers)
    }

    fn render(&self) -> String {
        let mut s = String::from("digraph {\n");
        for (i, l) in self.labels.iter().enumerate() {
            writeln!(s, "    {i} [ label = \"{l}\"]").unwrap();
        }
        // Consumer order per source = edge creation order.
        for (a, b) in &self.edges {
            writeln!(s, "    {a} -> {b} [ label = \"()\"]").unwrap();
        }
        s.push_str("}\n");
        s
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let nmax: usize = args[1].parse().unwrap();
    let sets = std::fs::read_to_string(&args[2]).unwrap();
    let out = &args[3];
    let t0 = std::time::Instant::now();
    let states = States::build(nmax);
    eprintln!("{} states in {:.1}s", states.parent.len(), t0.elapsed().as_secs_f64());
    let tab = tables(&states);
    eprintln!("tables in {:.1}s", t0.elapsed().as_secs_f64());
    let shift = nmax as u32 - TARGET_BITS;
    let n_targets = (1usize << TARGET_BITS) + 1;
    let mut summary = String::from("weights,set,chains,pair_fallbacks,mixes,samples,buffers\n");
    for (w, wt) in WEIGHTS.iter().enumerate() {
        std::fs::create_dir_all(format!("{out}/{}", wt.name)).unwrap();
        for line in sets.lines().filter(|l| !l.trim().is_empty()) {
            let (name, nums) = line.split_once(':').unwrap();
            let mut left: Vec<usize> = nums.split_whitespace().map(|x| x.parse().unwrap()).collect();
            // Larger denominator first (fewer trailing zero bits), then by value.
            left.sort_by_key(|&t| (t.trailing_zeros(), t));
            let mut dot = Dot { labels: Vec::new(), edges: Vec::new() };
            let (mut chains, mut fallbacks, mut tot) = (0, 0, (0, 0, 0));
            let add = |dot: &mut Dot, state: u32, targets: &[usize]| {
                let ops = states.chain(state as usize);
                let vals: Vec<u16> = targets.iter().map(|&t| (t << shift) as u16).collect();
                dot.add_chain(&ops, states.scale, &vals)
            };
            while !left.is_empty() {
                let p1 = left[0];
                let mut best: Option<(usize, f64, u32, Vec<usize>)> = None;
                for &pi in &left[1..] {
                    let (a, b) = (p1.min(pi), p1.max(pi));
                    let (cost, st) = tab.double[w][a * n_targets + b];
                    if st == u32::MAX {
                        continue;
                    }
                    let held: Vec<usize> = left
                        .iter()
                        .copied()
                        .filter(|&t| states.state(st as usize).contains(&((t << shift) as u16)))
                        .collect();
                    let better = match &best {
                        None => true,
                        Some((c, f, _, _)) => held.len() > *c || (held.len() == *c && cost < *f),
                    };
                    if better {
                        best = Some((held.len(), cost, st, held));
                    }
                }
                let held = match best {
                    Some((_, _, st, held)) => {
                        let r = add(&mut dot, st, &held);
                        tot = (tot.0 + r.0, tot.1 + r.1, tot.2 + r.2);
                        held
                    }
                    None => {
                        if left.len() > 1 {
                            fallbacks += 1;
                        }
                        let (_, st) = tab.single[w][p1];
                        assert!(st != u32::MAX, "target {p1} not in the single table");
                        let r = add(&mut dot, st, &[p1]);
                        tot = (tot.0 + r.0, tot.1 + r.1, tot.2 + r.2);
                        vec![p1]
                    }
                };
                chains += 1;
                left.retain(|t| !held.contains(t));
            }
            std::fs::write(format!("{out}/{}/{}.dot", wt.name, name.trim()), dot.render()).unwrap();
            writeln!(summary, "{},{},{chains},{fallbacks},{},{},{}", wt.name, name.trim(), tot.0, tot.1, tot.2).unwrap();
        }
    }
    std::fs::write(format!("{out}/summary.csv"), summary).unwrap();
    eprintln!("done in {:.1}s", t0.elapsed().as_secs_f64());
}
