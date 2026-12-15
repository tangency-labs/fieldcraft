//! Maximum-weight matching in a general graph: Edmonds' blossom algorithm with dual variables
//! (Edmonds, *Paths, trees, and flowers*, Canad. J. Math. 17:449–467, 1965, and *Maximum matching
//! and a polyhedron with 0,1-vertices*, J. Res. NBS 69B:125–130, 1965) in the O(n³) primal–dual
//! form of Galil, *Efficient algorithms for finding maximum matching in graphs*, ACM Computing
//! Surveys 18(1):23–38, 1986, §3.
//!
//! Each stage grows alternating trees from every free vertex along tight edges (zero slack),
//! shrinks odd cycles into blossoms, and augments at the first path between two trees; when no
//! tight edge is left, the duals change by the smallest of: a free vertex's dual (δ1, plain
//! maximum weight only), the slack of an edge from a tree to a free vertex (δ2), half the slack of
//! an edge between two outer vertices (δ3), and an inner blossom's dual (δ4). With
//! `max_cardinality` δ1 is left out, so the result is the heaviest among the matchings of most
//! edges: a minimum-cost perfect matching whenever one exists.
//!
//! Weights are integers and the slack of edge `ij` is `y_i + y_j − 2 w_ij` with every vertex dual
//! starting at the largest weight, so every dual change is an integer and the optimum is exact.
//! Connected components are matched separately, and every loop runs over vectors in index order:
//! the same graph gives the same matching on every run.

use crate::{Error, Result};

/// No vertex, endpoint, edge or blossom.
const NONE: usize = usize::MAX;

/// Labels of a vertex or top-level blossom in a stage: not in a tree, outer (even distance from a
/// root) or inner; [`CRUMB`] marks an outer blossom passed while looking for a common ancestor.
const FREE: u8 = 0;
const OUTER: u8 = 1;
const INNER: u8 = 2;
const CRUMB: u8 = 4;

/// The largest weight magnitude accepted: slacks and duals stay within a few times it, so no sum
/// overflows.
pub const MAX_WEIGHT: i64 = i64::MAX / 8;

/// The matching of largest total weight in the graph of `n` vertices and `edges` (`(a, b, w)`,
/// `a ≠ b`, `|w| ≤` [`MAX_WEIGHT`]; parallel edges allowed), or with `max_cardinality` the
/// heaviest among those of most edges. Returns the matched edges' indices, ascending.
///
/// Errors: an edge naming a vertex out of range or a loop, a weight beyond [`MAX_WEIGHT`], and
/// (never expected) a broken invariant of the algorithm or a stage past its O(n) dual updates.
pub fn max_weight_matching(n: usize, edges: &[(usize, usize, i64)], max_cardinality: bool) -> Result<Vec<usize>> {
    for &(a, b, w) in edges {
        if a >= n || b >= n || a == b {
            return Err(Error::Invalid(format!("a matching edge {a}–{b} in a graph of {n} vertices")));
        }
        if w.unsigned_abs() > MAX_WEIGHT.unsigned_abs() {
            return Err(Error::Invalid(format!("a matching weight {w} beyond {MAX_WEIGHT}")));
        }
    }
    // Connected components (union–find, each root its smallest vertex), numbered in vertex order.
    let mut root: Vec<usize> = (0..n).collect();
    let find = |root: &mut [usize], mut v: usize| {
        while let Some(&r) = root.get(v)
            && r != v
        {
            let up = root.get(r).copied().unwrap_or(r);
            if let Some(x) = root.get_mut(v) {
                *x = up;
            }
            v = up;
        }
        v
    };
    for &(a, b, _) in edges {
        let (x, y) = (find(&mut root, a), find(&mut root, b));
        if x != y
            && let Some(r) = root.get_mut(x.max(y))
        {
            *r = x.min(y);
        }
    }
    let mut component = vec![NONE; n];
    let mut local = vec![0usize; n];
    let mut members: Vec<Vec<usize>> = Vec::new();
    for (v, slot) in local.iter_mut().enumerate() {
        let r = find(&mut root, v);
        let c = match component.get(r).copied() {
            Some(c) if c != NONE => c,
            _ => {
                members.push(Vec::new());
                members.len() - 1
            }
        };
        if let Some(x) = component.get_mut(r) {
            *x = c;
        }
        if let Some(m) = members.get_mut(c) {
            *slot = m.len();
            m.push(v);
        }
    }
    let mut parts: Vec<(Vec<(usize, usize, i64)>, Vec<usize>)> = vec![(Vec::new(), Vec::new()); members.len()];
    for (k, &(a, b, w)) in edges.iter().enumerate() {
        let r = find(&mut root, a);
        if let Some(part) = component.get(r).and_then(|&c| parts.get_mut(c)) {
            part.0.push((local[a], local[b], w));
            part.1.push(k);
        }
    }
    let mut matched = Vec::new();
    for ((part_edges, global), vertices) in parts.into_iter().zip(&members) {
        if part_edges.is_empty() {
            continue;
        }
        let mut solver = Solver::new(vertices.len(), part_edges, max_cardinality);
        solver.solve()?;
        for p in solver.mate.iter().copied().filter(|&p| p != NONE) {
            // Each matched edge is seen from both ends; keep it once.
            if p % 2 == 1
                && let Some(&k) = global.get(p / 2)
            {
                matched.push(k);
            }
        }
    }
    matched.sort_unstable();
    Ok(matched)
}

fn broken(what: &str) -> Error {
    Error::Failed(format!("the matching broke an invariant: {what}"))
}

/// One connected component's matching state (Galil 1986, §3). Vertices are `0..n`, blossoms
/// `n..2n`; edge `k` has endpoints `2k` (its first vertex) and `2k + 1` (its second), and the
/// endpoint `p ^ 1` is `p`'s other end.
struct Solver {
    n: usize,
    max_cardinality: bool,
    edges: Vec<(usize, usize, i64)>,
    endpoint: Vec<usize>,
    /// Per vertex, the far endpoints of its edges.
    neighbours: Vec<Vec<usize>>,
    /// Per vertex, the endpoint of its mate (the far end of its matched edge), or `NONE`.
    mate: Vec<usize>,
    label: Vec<u8>,
    /// Per labelled vertex or blossom, the endpoint through which it got its label.
    label_end: Vec<usize>,
    /// Per vertex, its top-level blossom.
    in_blossom: Vec<usize>,
    parent: Vec<usize>,
    /// Per blossom, its sub-blossoms round the cycle from the one holding its base.
    children: Vec<Vec<usize>>,
    base: Vec<usize>,
    /// Per blossom, the endpoints joining child `i` to child `i + 1`.
    child_ends: Vec<Vec<usize>>,
    /// Per vertex or blossom, its least-slack edge to an outer blossom (δ2, δ3).
    best_edge: Vec<usize>,
    /// Per outer blossom, its least-slack edge to each other outer blossom.
    best_edges: Vec<Option<Vec<usize>>>,
    unused: Vec<usize>,
    dual: Vec<i64>,
    allowed: Vec<bool>,
    queue: Vec<usize>,
}

impl Solver {
    fn new(n: usize, edges: Vec<(usize, usize, i64)>, max_cardinality: bool) -> Self {
        let mut endpoint = Vec::with_capacity(2 * edges.len());
        let mut neighbours = vec![Vec::new(); n];
        for (k, &(a, b, _)) in edges.iter().enumerate() {
            endpoint.push(a);
            endpoint.push(b);
            if let Some(x) = neighbours.get_mut(a) {
                x.push(2 * k + 1);
            }
            if let Some(x) = neighbours.get_mut(b) {
                x.push(2 * k);
            }
        }
        let top = edges.iter().map(|e| e.2).max().unwrap_or(0).max(0);
        let m = edges.len();
        Solver {
            n,
            max_cardinality,
            edges,
            endpoint,
            neighbours,
            mate: vec![NONE; n],
            label: vec![FREE; 2 * n],
            label_end: vec![NONE; 2 * n],
            in_blossom: (0..n).collect(),
            parent: vec![NONE; 2 * n],
            children: vec![Vec::new(); 2 * n],
            base: (0..2 * n).map(|b| if b < n { b } else { NONE }).collect(),
            child_ends: vec![Vec::new(); 2 * n],
            best_edge: vec![NONE; 2 * n],
            best_edges: vec![None; 2 * n],
            unused: (n..2 * n).collect(),
            dual: (0..2 * n).map(|b| if b < n { top } else { 0 }).collect(),
            allowed: vec![false; m],
            queue: Vec::new(),
        }
    }

    /// The vertex at endpoint `p`.
    fn end(&self, p: usize) -> Result<usize> {
        self.endpoint.get(p).copied().ok_or_else(|| broken("an endpoint out of range"))
    }

    fn slack(&self, k: usize) -> i64 {
        let (i, j, w) = self.edges[k];
        self.dual[i] + self.dual[j] - 2 * w
    }

    /// The vertices inside blossom `b`, in child order.
    fn leaves(&self, b: usize) -> Vec<usize> {
        let mut out = Vec::new();
        let mut stack = vec![b];
        while let Some(x) = stack.pop() {
            if x < self.n {
                out.push(x);
            } else {
                stack.extend(self.children[x].iter().rev());
            }
        }
        out
    }

    /// Label the top-level blossom of `w` with `t`, reached through endpoint `p`; an inner one's
    /// mate becomes outer.
    fn assign_label(&mut self, w: usize, t: u8, p: usize) -> Result<()> {
        let b = self.in_blossom[w];
        self.label[w] = t;
        self.label[b] = t;
        self.label_end[w] = p;
        self.label_end[b] = p;
        self.best_edge[w] = NONE;
        self.best_edge[b] = NONE;
        if t == OUTER {
            let leaves = self.leaves(b);
            self.queue.extend(leaves);
            return Ok(());
        }
        let mb = self.mate[self.base[b]];
        if mb == NONE {
            return Err(broken("an inner blossom with a free base"));
        }
        let m = self.end(mb)?;
        let mb_back = mb ^ 1;
        let b = self.in_blossom[m];
        self.label[m] = OUTER;
        self.label[b] = OUTER;
        self.label_end[m] = mb_back;
        self.label_end[b] = mb_back;
        self.best_edge[m] = NONE;
        self.best_edge[b] = NONE;
        let leaves = self.leaves(b);
        self.queue.extend(leaves);
        Ok(())
    }

    /// Trace back from `v` and `w` (both outer) to the base of their nearest common blossom, or
    /// `NONE` when they are in different trees (an augmenting path).
    fn scan_blossom(&mut self, mut v: usize, mut w: usize) -> Result<usize> {
        let mut path = Vec::new();
        let mut base = NONE;
        let mut steps = 0;
        while v != NONE {
            steps += 1;
            if steps > 4 * self.n + 2 {
                return Err(broken("a tree path that does not reach its root"));
            }
            let b = self.in_blossom[v];
            if self.label[b] & CRUMB != 0 {
                base = self.base[b];
                break;
            }
            path.push(b);
            self.label[b] = OUTER | CRUMB;
            if self.label_end[b] == NONE {
                v = NONE;
            } else {
                let t = self.end(self.label_end[b])?;
                let bt = self.in_blossom[t];
                if self.label_end[bt] == NONE {
                    return Err(broken("an inner blossom without a label edge"));
                }
                v = self.end(self.label_end[bt])?;
            }
            if w != NONE {
                std::mem::swap(&mut v, &mut w);
            }
        }
        for b in path {
            self.label[b] = OUTER;
        }
        Ok(base)
    }

    /// Shrink the cycle closed by edge `k` through `base` into a new outer blossom.
    fn add_blossom(&mut self, base: usize, k: usize) -> Result<()> {
        let (mut v, mut w, _) = self.edges[k];
        let bb = self.in_blossom[base];
        let mut bv = self.in_blossom[v];
        let mut bw = self.in_blossom[w];
        let b = self.unused.pop().ok_or_else(|| broken("no blossom slot left"))?;
        self.base[b] = base;
        self.parent[b] = NONE;
        self.parent[bb] = b;
        let (mut path, mut ends) = (Vec::new(), Vec::new());
        let bound = 2 * self.n + 2;
        let mut steps = 0;
        while bv != bb {
            steps += 1;
            let le = self.label_end[bv];
            if steps > bound || le == NONE {
                return Err(broken("a blossom's path does not reach its base"));
            }
            self.parent[bv] = b;
            path.push(bv);
            ends.push(le);
            v = self.end(le)?;
            bv = self.in_blossom[v];
        }
        path.push(bb);
        path.reverse();
        ends.reverse();
        ends.push(2 * k);
        while bw != bb {
            steps += 1;
            let le = self.label_end[bw];
            if steps > bound || le == NONE {
                return Err(broken("a blossom's path does not reach its base"));
            }
            self.parent[bw] = b;
            path.push(bw);
            ends.push(le ^ 1);
            w = self.end(le)?;
            bw = self.in_blossom[w];
        }
        self.label[b] = OUTER;
        self.label_end[b] = self.label_end[bb];
        self.dual[b] = 0;
        self.children[b] = path.clone();
        self.child_ends[b] = ends;
        for x in self.leaves(b) {
            if self.label[self.in_blossom[x]] == INNER {
                // An inner vertex becomes outer: scan its edges.
                self.queue.push(x);
            }
            self.in_blossom[x] = b;
        }
        // The new blossom's least-slack edge to each other outer blossom, from its children's.
        let mut best_to = vec![NONE; 2 * self.n];
        for &c in &path {
            let list: Vec<usize> = match self.best_edges[c].take() {
                Some(l) => l,
                None => self.leaves(c).iter().flat_map(|&x| self.neighbours[x].iter().map(|p| p / 2)).collect(),
            };
            for k in list {
                let (i, j, _) = self.edges[k];
                let j = if self.in_blossom[j] == b { i } else { j };
                let bj = self.in_blossom[j];
                if bj != b && self.label[bj] == OUTER && (best_to[bj] == NONE || self.slack(k) < self.slack(best_to[bj])) {
                    best_to[bj] = k;
                }
            }
            self.best_edge[c] = NONE;
        }
        let list: Vec<usize> = best_to.into_iter().filter(|&k| k != NONE).collect();
        let mut best = NONE;
        for &k in &list {
            if best == NONE || self.slack(k) < self.slack(best) {
                best = k;
            }
        }
        self.best_edges[b] = Some(list);
        self.best_edge[b] = best;
        Ok(())
    }

    /// Undo blossom `b`: its children become top-level. At the end of a stage (`end_stage`) the
    /// children with zero dual are undone too; within a stage an inner blossom's children are
    /// relabelled along the path its label came by.
    fn expand_blossom(&mut self, b: usize, end_stage: bool) -> Result<()> {
        let mut work = vec![b];
        let mut first = true;
        while let Some(b) = work.pop() {
            for s in self.children[b].clone() {
                self.parent[s] = NONE;
                if s < self.n {
                    self.in_blossom[s] = s;
                } else if end_stage && self.dual[s] == 0 {
                    work.push(s);
                } else {
                    for x in self.leaves(s) {
                        self.in_blossom[x] = s;
                    }
                }
            }
            if first && !end_stage && self.label[b] == INNER {
                self.relabel_expanded(b)?;
            }
            first = false;
            self.label[b] = FREE;
            self.label_end[b] = NONE;
            self.children[b] = Vec::new();
            self.child_ends[b] = Vec::new();
            self.base[b] = NONE;
            self.best_edges[b] = None;
            self.best_edge[b] = NONE;
            self.unused.push(b);
        }
        Ok(())
    }

    /// The children of an expanded inner blossom `b` take the labels of the even path from its
    /// entry child to its base; the other children leave the tree unless reached from outside.
    fn relabel_expanded(&mut self, b: usize) -> Result<()> {
        let children = self.children[b].clone();
        let ends = self.child_ends[b].clone();
        let len = children.len() as isize;
        if len == 0 || ends.len() != children.len() {
            return Err(broken("a blossom without its cycle"));
        }
        let at = |v: &[usize], i: isize| v[i.rem_euclid(len) as usize];
        let entry_end = self.label_end[b];
        if entry_end == NONE {
            return Err(broken("an inner blossom without a label edge"));
        }
        let entry = self.in_blossom[self.end(entry_end ^ 1)?];
        let j0 = children.iter().position(|&c| c == entry).ok_or_else(|| broken("an entry outside its blossom"))? as isize;
        // Go round the cycle the even way from the entry child to the base (child 0).
        let (mut j, step, trick) = if j0 & 1 == 1 { (j0 - len, 1isize, 0isize) } else { (j0, -1, 1) };
        let trick_bit = trick as usize;
        let mut p = entry_end;
        let mut steps = 0;
        while j != 0 {
            steps += 1;
            if steps > len {
                return Err(broken("a blossom's cycle does not close"));
            }
            let x = self.end(p ^ 1)?;
            self.label[x] = FREE;
            let q = at(&ends, j - trick) ^ trick_bit ^ 1;
            let y = self.end(q)?;
            self.label[y] = FREE;
            self.assign_label(x, INNER, p)?;
            self.allowed[at(&ends, j - trick) / 2] = true;
            j += step;
            p = at(&ends, j - trick) ^ trick_bit;
            self.allowed[p / 2] = true;
            j += step;
        }
        let bv = at(&children, j);
        let x = self.end(p ^ 1)?;
        self.label[x] = INNER;
        self.label[bv] = INNER;
        self.label_end[x] = p;
        self.label_end[bv] = p;
        self.best_edge[bv] = NONE;
        j += step;
        let mut steps = 0;
        while at(&children, j) != entry {
            steps += 1;
            if steps > len {
                return Err(broken("a blossom's cycle does not close"));
            }
            let bv = at(&children, j);
            j += step;
            if self.label[bv] == OUTER {
                continue;
            }
            // A child reached from outside the blossom keeps the tree through that edge.
            let Some(v) = self.leaves(bv).into_iter().find(|&v| self.label[v] != FREE) else { continue };
            if self.label[v] != INNER || self.in_blossom[v] != bv {
                return Err(broken("a child of an inner blossom labelled outer"));
            }
            self.label[v] = FREE;
            let mate = self.end(self.mate[self.base[bv]])?;
            self.label[mate] = FREE;
            let le = self.label_end[v];
            self.assign_label(v, INNER, le)?;
        }
        Ok(())
    }

    /// Swap matched and unmatched edges inside blossom `b` along the even path from vertex `v` to
    /// its base, which makes `v` the base.
    fn augment_blossom(&mut self, b: usize, v: usize) -> Result<()> {
        // Each sub-blossom on the path is augmented on its own; they touch disjoint vertices.
        let mut work = vec![(b, v)];
        let mut tasks = 0;
        while let Some((b, v)) = work.pop() {
            tasks += 1;
            if tasks > 2 * self.n + 2 {
                return Err(broken("a blossom augmented more than once"));
            }
            let mut t = v;
            let mut steps = 0;
            while self.parent[t] != b {
                t = self.parent[t];
                steps += 1;
                if t == NONE || steps > 2 * self.n {
                    return Err(broken("a vertex outside the blossom it augments"));
                }
            }
            if t >= self.n {
                work.push((t, v));
            }
            let children = self.children[b].clone();
            let ends = self.child_ends[b].clone();
            let len = children.len() as isize;
            if len == 0 || ends.len() != children.len() {
                return Err(broken("a blossom without its cycle"));
            }
            let at = |x: &[usize], i: isize| x[i.rem_euclid(len) as usize];
            let i = children.iter().position(|&c| c == t).ok_or_else(|| broken("a child outside its blossom"))?;
            let (mut j, step, trick) = if i & 1 == 1 { (i as isize - len, 1isize, 0isize) } else { (i as isize, -1, 1) };
            let trick_bit = trick as usize;
            let mut steps = 0;
            while j != 0 {
                steps += 1;
                if steps > len {
                    return Err(broken("a blossom's cycle does not close"));
                }
                j += step;
                let t = at(&children, j);
                let p = at(&ends, j - trick) ^ trick_bit;
                if t >= self.n {
                    work.push((t, self.end(p)?));
                }
                j += step;
                let t = at(&children, j);
                if t >= self.n {
                    work.push((t, self.end(p ^ 1)?));
                }
                let (a, c) = (self.end(p)?, self.end(p ^ 1)?);
                self.mate[a] = p ^ 1;
                self.mate[c] = p;
            }
            // The child holding `v` comes first; `v` is the base.
            self.children[b].rotate_left(i);
            self.child_ends[b].rotate_left(i);
            self.base[b] = v;
        }
        Ok(())
    }

    /// Augment along the path through edge `k` between two trees, to both roots.
    fn augment_matching(&mut self, k: usize) -> Result<()> {
        let (v, w, _) = self.edges[k];
        for (mut s, mut p) in [(v, 2 * k + 1), (w, 2 * k)] {
            let mut steps = 0;
            loop {
                steps += 1;
                if steps > 2 * self.n + 2 {
                    return Err(broken("an augmenting path that does not reach its root"));
                }
                let bs = self.in_blossom[s];
                if bs >= self.n {
                    self.augment_blossom(bs, s)?;
                }
                self.mate[s] = p;
                let le = self.label_end[bs];
                if le == NONE {
                    break;
                }
                let t = self.end(le)?;
                let bt = self.in_blossom[t];
                let lt = self.label_end[bt];
                if lt == NONE {
                    return Err(broken("an inner blossom without a label edge"));
                }
                s = self.end(lt)?;
                let j = self.end(lt ^ 1)?;
                if bt >= self.n {
                    self.augment_blossom(bt, j)?;
                }
                self.mate[j] = lt;
                p = lt ^ 1;
            }
        }
        Ok(())
    }

    /// Stages until no augmenting path is left (at most one per vertex pair matched).
    fn solve(&mut self) -> Result<()> {
        let n = self.n;
        // Each dual update labels a blossom, makes one or expands one: O(n) of them per stage.
        let most_updates = 8 * n + 8;
        for _ in 0..n {
            self.label.fill(FREE);
            self.best_edge.fill(NONE);
            for b in self.best_edges.iter_mut().skip(n) {
                *b = None;
            }
            self.allowed.fill(false);
            self.queue.clear();
            for v in 0..n {
                if self.mate[v] == NONE && self.label[self.in_blossom[v]] == FREE {
                    self.assign_label(v, OUTER, NONE)?;
                }
            }
            let mut updates = 0;
            let augmented = loop {
                if self.grow()? {
                    break true;
                }
                updates += 1;
                if updates > most_updates {
                    return Err(broken("a stage past its dual updates"));
                }
                if !self.update_duals()? {
                    break false;
                }
            };
            if !augmented {
                break;
            }
            // Outer blossoms whose dual reached zero are undone at the end of the stage.
            for b in n..2 * n {
                if self.parent[b] == NONE && self.base[b] != NONE && self.label[b] == OUTER && self.dual[b] == 0 {
                    self.expand_blossom(b, true)?;
                }
            }
        }
        Ok(())
    }

    /// Scan the queued outer vertices' edges: label, shrink blossoms, or augment (`true`).
    fn grow(&mut self) -> Result<bool> {
        while let Some(v) = self.queue.pop() {
            for idx in 0..self.neighbours[v].len() {
                let p = self.neighbours[v][idx];
                let k = p / 2;
                let w = self.endpoint[p];
                if self.in_blossom[v] == self.in_blossom[w] {
                    continue;
                }
                let mut kslack = 0;
                if !self.allowed[k] {
                    kslack = self.slack(k);
                    if kslack <= 0 {
                        self.allowed[k] = true;
                    }
                }
                let bw = self.in_blossom[w];
                if self.allowed[k] {
                    if self.label[bw] == FREE {
                        self.assign_label(w, INNER, p ^ 1)?;
                    } else if self.label[bw] == OUTER {
                        let base = self.scan_blossom(v, w)?;
                        if base != NONE {
                            self.add_blossom(base, k)?;
                        } else {
                            self.augment_matching(k)?;
                            return Ok(true);
                        }
                    } else if self.label[w] == FREE {
                        // `w` is inside an inner blossom but not yet reached from outside it.
                        self.label[w] = INNER;
                        self.label_end[w] = p ^ 1;
                    }
                } else if self.label[bw] == OUTER {
                    let b = self.in_blossom[v];
                    if self.best_edge[b] == NONE || kslack < self.slack(self.best_edge[b]) {
                        self.best_edge[b] = k;
                    }
                } else if self.label[w] == FREE && (self.best_edge[w] == NONE || kslack < self.slack(self.best_edge[w])) {
                    self.best_edge[w] = k;
                }
            }
        }
        Ok(false)
    }

    /// Change the duals by the least δ and act on what it makes tight; `false` at the optimum.
    fn update_duals(&mut self) -> Result<bool> {
        let n = self.n;
        enum Delta {
            Optimum,
            ToFree(usize),
            Between(usize),
            Expand(usize),
        }
        let mut kind: Option<Delta> = None;
        let mut delta = 0i64;
        if !self.max_cardinality {
            kind = Some(Delta::Optimum);
            delta = self.dual.iter().take(n).copied().min().unwrap_or(0);
        }
        for v in 0..n {
            let k = self.best_edge[v];
            if self.label[self.in_blossom[v]] == FREE && k != NONE {
                let d = self.slack(k);
                if kind.is_none() || d < delta {
                    delta = d;
                    kind = Some(Delta::ToFree(k));
                }
            }
        }
        for b in 0..2 * n {
            let k = self.best_edge[b];
            if self.parent[b] == NONE && self.label[b] == OUTER && k != NONE {
                let s = self.slack(k);
                if s % 2 != 0 {
                    return Err(broken("an odd slack between outer blossoms"));
                }
                let d = s / 2;
                if kind.is_none() || d < delta {
                    delta = d;
                    kind = Some(Delta::Between(k));
                }
            }
        }
        for b in n..2 * n {
            if self.base[b] != NONE && self.parent[b] == NONE && self.label[b] == INNER && (kind.is_none() || self.dual[b] < delta) {
                delta = self.dual[b];
                kind = Some(Delta::Expand(b));
            }
        }
        let kind = match kind {
            Some(k) => k,
            None => {
                // Maximum cardinality reached and nothing left to make tight.
                delta = self.dual.iter().take(n).copied().min().unwrap_or(0).max(0);
                Delta::Optimum
            }
        };
        for v in 0..n {
            match self.label[self.in_blossom[v]] {
                OUTER => self.dual[v] -= delta,
                INNER => self.dual[v] += delta,
                _ => {}
            }
        }
        for b in n..2 * n {
            if self.base[b] != NONE && self.parent[b] == NONE {
                match self.label[b] {
                    OUTER => self.dual[b] += delta,
                    INNER => self.dual[b] -= delta,
                    _ => {}
                }
            }
        }
        match kind {
            Delta::Optimum => return Ok(false),
            Delta::ToFree(k) => {
                self.allowed[k] = true;
                let (i, j, _) = self.edges[k];
                let i = if self.label[self.in_blossom[i]] == FREE { j } else { i };
                self.queue.push(i);
            }
            Delta::Between(k) => {
                self.allowed[k] = true;
                let (i, _, _) = self.edges[k];
                self.queue.push(i);
            }
            Delta::Expand(b) => self.expand_blossom(b, false)?,
        }
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The best (cardinality, weight) over every matching of a small graph, by enumeration.
    fn brute(n: usize, edges: &[(usize, usize, i64)], max_cardinality: bool) -> (usize, i64) {
        let mut best = (0usize, 0i64);
        for set in 0u32..(1 << edges.len()) {
            let mut used = vec![false; n];
            let (mut count, mut weight, mut ok) = (0usize, 0i64, true);
            for (k, &(a, b, w)) in edges.iter().enumerate() {
                if set & (1 << k) != 0 {
                    if used[a] || used[b] {
                        ok = false;
                        break;
                    }
                    used[a] = true;
                    used[b] = true;
                    count += 1;
                    weight += w;
                }
            }
            if !ok {
                continue;
            }
            let better = if max_cardinality { (count, weight) > best } else { weight > best.1 };
            if better {
                best = (count, weight);
            }
        }
        best
    }

    /// The matched edges' cardinality and weight, checking they form a matching.
    fn total(n: usize, edges: &[(usize, usize, i64)], matched: &[usize]) -> (usize, i64) {
        let mut used = vec![false; n];
        let mut weight = 0;
        for &k in matched {
            let (a, b, w) = edges[k];
            assert!(!used[a] && !used[b], "vertex matched twice by edge {k}");
            used[a] = true;
            used[b] = true;
            weight += w;
        }
        (matched.len(), weight)
    }

    #[test]
    fn an_empty_graph_and_a_single_edge() {
        assert!(max_weight_matching(0, &[], false).unwrap().is_empty());
        assert!(max_weight_matching(3, &[], true).unwrap().is_empty());
        assert_eq!(max_weight_matching(2, &[(0, 1, 1)], false).unwrap(), vec![0]);
        // A negative edge is left out unless cardinality comes first.
        assert!(max_weight_matching(2, &[(0, 1, -1)], false).unwrap().is_empty());
        assert_eq!(max_weight_matching(2, &[(0, 1, -1)], true).unwrap(), vec![0]);
    }

    #[test]
    fn a_path_takes_its_heavy_middle_or_both_ends_for_cardinality() {
        let path = [(0, 1, 5), (1, 2, 11), (2, 3, 5)];
        assert_eq!(max_weight_matching(4, &path, false).unwrap(), vec![1]);
        assert_eq!(max_weight_matching(4, &path, true).unwrap(), vec![0, 2]);
    }

    /// A triangle with a pendant edge: the odd cycle shrinks into a blossom and the pendant
    /// vertex matches out of it.
    #[test]
    fn an_odd_cycle_with_a_pendant_matches_through_its_blossom() {
        let edges = [(0, 1, 8), (0, 2, 9), (1, 2, 10), (2, 3, 7)];
        assert_eq!(max_weight_matching(4, &edges, false).unwrap(), vec![0, 3]);
    }

    /// Two five-cycles joined by an edge, each with a pendant: nested and adjacent blossoms.
    #[test]
    fn nested_blossoms_reach_the_optimum() {
        let edges = [
            (0, 1, 9),
            (1, 2, 9),
            (2, 3, 10),
            (3, 4, 7),
            (4, 0, 8),
            (4, 5, 6),
            (2, 6, 5),
            (6, 7, 9),
            (7, 8, 8),
            (8, 9, 10),
            (9, 10, 9),
            (10, 6, 7),
            (8, 11, 4),
        ];
        for max_cardinality in [false, true] {
            let m = max_weight_matching(12, &edges, max_cardinality).unwrap();
            let (got, want) = (total(12, &edges, &m), brute(12, &edges, max_cardinality));
            assert_eq!(got.1, want.1);
            if max_cardinality {
                assert_eq!(got, want);
            }
        }
    }

    /// Many small random graphs against enumeration, both objectives.
    #[test]
    fn random_graphs_match_enumeration() {
        let mut seed = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for case in 0..400 {
            let n = 2 + (next() % 9) as usize;
            let mut edges = Vec::new();
            for a in 0..n {
                for b in a + 1..n {
                    if next() % 100 < 45 && edges.len() < 14 {
                        // Some cases with negative weights, all with ties possible.
                        let w = (next() % 21) as i64 - if case % 5 == 0 { 6 } else { 0 };
                        edges.push((a, b, w));
                    }
                }
            }
            for max_cardinality in [false, true] {
                let m = max_weight_matching(n, &edges, max_cardinality).unwrap();
                let got = total(n, &edges, &m);
                let want = brute(n, &edges, max_cardinality);
                if max_cardinality {
                    assert_eq!(got, want, "case {case}: {edges:?}");
                } else {
                    assert_eq!(got.1, want.1, "case {case}: {edges:?}");
                }
            }
        }
    }

    /// The same graph gives the same edges, and separate components match on their own.
    #[test]
    fn matching_is_deterministic_and_per_component() {
        let mut edges = Vec::new();
        for c in 0..20usize {
            let o = 6 * c;
            for (a, b) in [(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (4, 5), (5, 3)] {
                edges.push((o + a, o + b, ((a * 7 + b * 3 + c) % 5) as i64 + 1));
            }
        }
        let one = max_weight_matching(120, &edges, true).unwrap();
        for _ in 0..3 {
            assert_eq!(max_weight_matching(120, &edges, true).unwrap(), one);
        }
        assert_eq!(one.len(), 60);
    }

    #[test]
    fn bad_edges_are_refused() {
        assert!(max_weight_matching(2, &[(0, 2, 1)], false).is_err());
        assert!(max_weight_matching(2, &[(1, 1, 1)], false).is_err());
        assert!(max_weight_matching(2, &[(0, 1, i64::MAX)], false).is_err());
    }
}
