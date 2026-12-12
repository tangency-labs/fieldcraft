use super::*;

/// A small linear congruential generator (Knuth's MMIX constants), so the graphs are the same on
/// every run and platform.
struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

/// The heaviest matching by enumeration: vertex `v` is left exposed or matched along one of its
/// edges to a later vertex.
fn brute_force(n: usize, edges: &[Edge]) -> i128 {
    fn go(v: usize, n: usize, edges: &[Edge], used: &mut Vec<bool>) -> i128 {
        if v == n {
            return 0;
        }
        if used[v] {
            return go(v + 1, n, edges, used);
        }
        let mut best = go(v + 1, n, edges, used);
        for e in edges {
            let (a, b) = (e.a as usize, e.b as usize);
            let other = if a == v {
                b
            } else if b == v {
                a
            } else {
                continue;
            };
            if other <= v || used[other] || e.weight <= 0 {
                continue;
            }
            used[v] = true;
            used[other] = true;
            best = best.max(i128::from(e.weight) + go(v + 1, n, edges, used));
            used[v] = false;
            used[other] = false;
        }
        best
    }
    go(0, n, edges, &mut vec![false; n])
}

fn random_graph(rng: &mut Lcg, n: usize, density: u64, max_weight: i64) -> Vec<Edge> {
    let mut edges = Vec::new();
    for a in 0..n as u32 {
        for b in a + 1..n as u32 {
            if rng.below(100) < density {
                let weight = rng.below(max_weight as u64 + 3) as i64 - 2;
                let (a, b) = if rng.below(2) == 0 { (a, b) } else { (b, a) };
                edges.push(Edge { a, b, weight });
            }
        }
    }
    edges
}

/// A matching: every vertex at most once, and the reported weight is the edges' weight.
fn check_matching(n: usize, edges: &[Edge], m: &Matching) {
    let mut used = vec![false; n];
    let mut weight = 0i128;
    for &k in &m.edges {
        let e = edges[k];
        assert!(e.weight > 0, "a non-positive edge was matched");
        for v in [e.a as usize, e.b as usize] {
            assert!(!used[v], "vertex {v} matched twice");
            used[v] = true;
        }
        weight += i128::from(e.weight);
    }
    assert_eq!(weight, m.weight);
}

#[test]
fn optimal_on_every_small_random_graph() {
    let mut rng = Lcg(0x5eed_1398);
    let mut graphs = 0;
    for n in 0..=12usize {
        for density in [15, 30, 50, 80, 100] {
            for max_weight in [1, 4, 30, 1_000_000] {
                for _ in 0..6 {
                    let edges = random_graph(&mut rng, n, density, max_weight);
                    let want = brute_force(n, &edges);
                    for warm in [true, false] {
                        let m = solve(n, &edges, &Limits::default(), warm).unwrap();
                        check_matching(n, &edges, &m);
                        assert_eq!(m.weight, want, "n {n}, warm {warm}, edges {edges:?}");
                    }
                    graphs += 1;
                }
            }
        }
    }
    assert_eq!(graphs, 13 * 5 * 4 * 6);
}

#[test]
fn optimal_with_parallel_edges_and_large_weights() {
    let mut rng = Lcg(77);
    for _ in 0..200 {
        let n = 2 + rng.below(9) as usize;
        let mut edges = random_graph(&mut rng, n, 60, 50);
        // Parallel copies with other weights, and weights near the cap.
        for i in 0..edges.len() {
            if rng.below(3) == 0 {
                let e = edges[i];
                edges.push(Edge { weight: e.weight + rng.below(7) as i64 - 3, ..e });
            }
            if rng.below(5) == 0 {
                edges[i].weight = MAX_WEIGHT - rng.below(1000) as i64;
            }
        }
        let m = max_weight_matching(n, &edges, &Limits::default()).unwrap();
        check_matching(n, &edges, &m);
        assert_eq!(m.weight, brute_force(n, &edges), "{edges:?}");
    }
}

/// Every branch of the algorithm runs on these graphs (blossoms made, nested, expanded at the end
/// of a stage and as T-blossoms in mid-stage; all four kinds of dual change; augmentations to an
/// exposed vertex at zero dual), and every result is certified optimal. Larger than the
/// brute-force graphs, so blossoms nest deeper; the two starts must agree on the weight.
#[test]
fn every_branch_runs_and_is_certified() {
    let mut rng = Lcg(0xb10550);
    let mut events = [0u64; EVENTS];
    for _ in 0..400 {
        let n = 10 + rng.below(31) as usize;
        let density = 5 + rng.below(40);
        let max_weight = [3, 20, 1000][rng.below(3) as usize];
        let edges = random_graph(&mut rng, n, density, max_weight);
        let mut weight = None;
        for warm in [true, false] {
            let (m, e) = solve_counting(n, &edges, &Limits::default(), warm).unwrap();
            check_matching(n, &edges, &m);
            assert!(weight.is_none_or(|w| w == m.weight), "the two starts disagree: {edges:?}");
            weight = Some(m.weight);
            for (total, x) in events.iter_mut().zip(e) {
                *total += x;
            }
        }
    }
    for (i, name) in EVENT_NAMES.iter().enumerate() {
        assert!(events[i] > 0, "never ran: {name} ({events:?})");
    }
}

/// The dual graph of a structured triangle mesh: an `nx × ny` grid of squares, each cut by a
/// diagonal (alternating, so every interior vertex has valence 4 or 8), triangles joined across
/// interior edges. Weights 10⁹ plus up to `spread`, so (below a million edges) a heavier matching
/// is never a smaller one.
fn grid_dual(nx: usize, ny: usize, rng: &mut Lcg, spread: u64) -> (usize, Vec<Edge>) {
    let tri = |i: usize, j: usize, upper: usize| (2 * (j * nx + i) + upper) as u32;
    let mut edges = Vec::new();
    let mut w = |a: u32, b: u32, edges: &mut Vec<Edge>| edges.push(Edge { a, b, weight: 1_000_000_000 + rng.below(spread + 1) as i64 });
    for j in 0..ny {
        for i in 0..nx {
            w(tri(i, j, 0), tri(i, j, 1), &mut edges);
            let flipped = (i + j) % 2 == 1;
            if i + 1 < nx {
                // The right side of square (i, j) belongs to its lower triangle unless flipped. The
                // right neighbour is flipped the other way, so its left side belongs to its upper
                // triangle when this square is flipped and to its lower one when it is not.
                let left = tri(i, j, if flipped { 1 } else { 0 });
                let right = tri(i + 1, j, if flipped { 1 } else { 0 });
                w(left, right, &mut edges);
            }
            if j + 1 < ny {
                let below = tri(i, j, 1);
                let above = tri(i, j + 1, 0);
                w(below, above, &mut edges);
            }
        }
    }
    (2 * nx * ny, edges)
}

#[test]
fn triangle_mesh_graphs_are_matched_optimally_and_quickly() {
    let mut rng = Lcg(3);
    // Small enough to brute-force: optimal.
    for (nx, ny) in [(1, 3), (2, 3), (3, 2)] {
        let (n, edges) = grid_dual(nx, ny, &mut rng, 400);
        let m = max_weight_matching(n, &edges, &Limits::default()).unwrap();
        assert_eq!(m.weight, brute_force(n, &edges));
    }
    // A few thousand triangles: certified optimal, and the work stays near linear.
    let (n, edges) = grid_dual(40, 40, &mut rng, 1000);
    let m = max_weight_matching(n, &edges, &Limits::default()).unwrap();
    check_matching(n, &edges, &m);
    assert_eq!(m.edges.len(), n / 2, "a grid of squares has a perfect matching");
    assert!(m.work < 400 * (n + edges.len()) as u64, "work {} for {n} vertices", m.work);
}

#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn large_triangle_mesh_graph() {
    let mut rng = Lcg(5);
    let (n, edges) = grid_dual(300, 300, &mut rng, 1000);
    let t = std::time::Instant::now();
    let m = max_weight_matching(n, &edges, &Limits::default()).unwrap();
    println!("{n} vertices, {} edges: work {}, {:?}", edges.len(), m.work, t.elapsed());
    check_matching(n, &edges, &m);
    assert_eq!(m.edges.len(), n / 2);
}

#[test]
fn deterministic() {
    let mut rng = Lcg(11);
    let (n, edges) = grid_dual(25, 17, &mut rng, 3);
    let a = max_weight_matching(n, &edges, &Limits::default()).unwrap();
    for _ in 0..3 {
        assert_eq!(max_weight_matching(n, &edges, &Limits::default()).unwrap(), a);
    }
}

#[test]
fn hostile_input_is_refused_never_panics() {
    let l = Limits::default();
    let e = |a: u32, b: u32, weight: i64| Edge { a, b, weight };
    let kind = |r: Result<Matching>| r.err().and_then(|e| e.kind());
    assert_eq!(kind(max_weight_matching(2, &[e(0, 2, 1)], &l)), Some(crate::Kind::Invalid));
    assert_eq!(kind(max_weight_matching(2, &[e(u32::MAX, 0, 1)], &l)), Some(crate::Kind::Invalid));
    assert_eq!(kind(max_weight_matching(2, &[e(1, 1, 1)], &l)), Some(crate::Kind::Invalid));
    assert_eq!(kind(max_weight_matching(2, &[e(0, 1, MAX_WEIGHT + 1)], &l)), Some(crate::Kind::Invalid));
    assert_eq!(kind(max_weight_matching(2, &[e(0, 1, i64::MAX)], &l)), Some(crate::Kind::Invalid));
    // Weights at or below zero are never matched, however negative.
    let m = max_weight_matching(3, &[e(0, 1, i64::MIN), e(1, 2, 0), e(0, 2, -5)], &l).unwrap();
    assert!(m.edges.is_empty());
    assert_eq!(max_weight_matching(0, &[], &l).unwrap().edges, Vec::<usize>::new());
    // Caps.
    let small = Limits { max_vertices: 3, ..Limits::default() };
    assert_eq!(kind(max_weight_matching(4, &[], &small)), Some(crate::Kind::Limit));
    let small = Limits { max_edges: 1, ..Limits::default() };
    assert_eq!(kind(max_weight_matching(3, &[e(0, 1, 1), e(1, 2, 1)], &small)), Some(crate::Kind::Limit));
    let mut rng = Lcg(1);
    let (n, edges) = grid_dual(10, 10, &mut rng, 1000);
    let small = Limits { max_work: 500, ..Limits::default() };
    assert_eq!(kind(max_weight_matching(n, &edges, &small)), Some(crate::Kind::Limit));
}

/// Lexicographic optimum by enumeration: (pairs, −badness, curve vertices paired), the largest.
fn brute_force_pairing(n: usize, cands: &[Candidate], on_curve: &[bool]) -> (usize, i64, usize) {
    fn go(v: usize, n: usize, cands: &[Candidate], on_curve: &[bool], used: &mut Vec<bool>) -> (usize, i64, usize) {
        if v == n {
            return (0, 0, 0);
        }
        if used[v] {
            return go(v + 1, n, cands, on_curve, used);
        }
        let mut best = go(v + 1, n, cands, on_curve, used);
        for c in cands {
            let (a, b) = (c.a as usize, c.b as usize);
            let other = if a == v {
                b
            } else if b == v {
                a
            } else {
                continue;
            };
            if other <= v || used[other] {
                continue;
            }
            used[v] = true;
            used[other] = true;
            let (p, bad, curve) = go(v + 1, n, cands, on_curve, used);
            let here = (p + 1, bad - i64::from(c.badness), curve + usize::from(on_curve[a]) + usize::from(on_curve[b]));
            best = best.max(here);
            used[v] = false;
            used[other] = false;
        }
        best
    }
    go(0, n, cands, on_curve, &mut vec![false; n])
}

fn score(cands: &[Candidate], on_curve: &[bool], chosen: &[usize]) -> (usize, i64, usize) {
    let mut s = (0, 0, 0);
    for &i in chosen {
        let c = cands[i];
        s.0 += 1;
        s.1 -= i64::from(c.badness);
        s.2 += usize::from(on_curve[c.a as usize]) + usize::from(on_curve[c.b as usize]);
    }
    s
}

#[test]
fn pairing_is_lexicographic_on_random_graphs() {
    let mut rng = Lcg(1398);
    for _ in 0..600 {
        let n = 1 + rng.below(12) as usize;
        let on_curve: Vec<bool> = (0..n).map(|_| rng.below(2) == 0).collect();
        let mut cands = Vec::new();
        for a in 0..n as u32 {
            for b in a + 1..n as u32 {
                if rng.below(100) < 35 {
                    // Few badness values, so ties between goals 2 and 3 are common.
                    let badness = [0, 1, 2, 500, BADNESS_SCALE][rng.below(5) as usize];
                    cands.push(Candidate { a, b, badness });
                }
            }
        }
        let p = pair(n, &cands, &on_curve, &[], &Limits::default()).unwrap();
        assert_eq!(p.method, Method::Optimal);
        assert_eq!(score(&cands, &on_curve, &p.chosen), brute_force_pairing(n, &cands, &on_curve), "{cands:?} {on_curve:?}");
    }
}

/// One more quadrilateral beats any badness: a path a–b–c–d whose middle pair is perfect and whose
/// outer pairs are as bad as can be still pairs the outer two, at every size.
#[test]
fn one_more_pair_always_wins() {
    for extra in [0usize, 1, 10, 1000, 100_000] {
        let n = 4 + extra;
        let cands = [
            Candidate { a: 0, b: 1, badness: BADNESS_SCALE },
            Candidate { a: 1, b: 2, badness: 0 },
            Candidate { a: 2, b: 3, badness: BADNESS_SCALE },
        ];
        // The curve bonus pulls towards the middle pair too.
        let mut on_curve = vec![false; n];
        on_curve[1] = true;
        on_curve[2] = true;
        let w = lexicographic_weights(n, &cands, &on_curve).unwrap();
        assert!(w[0] + w[2] > w[1], "{w:?}");
        let p = pair(n, &cands, &on_curve, &[], &Limits::default()).unwrap();
        assert_eq!(p.chosen, vec![0, 2]);
        assert_eq!(p.method, Method::Optimal);
    }
    // The bound itself, at the extremes: m + 1 worst pairs and no curve against m perfect pairs
    // with every vertex on a curve.
    let n = 2_000_001;
    let w =
        lexicographic_weights(n, &[Candidate { a: 0, b: 1, badness: BADNESS_SCALE }, Candidate { a: 0, b: 1, badness: 0 }], &vec![true; n]).unwrap();
    let (worst, best) = (i128::from(w[0] - 2), i128::from(w[1]));
    let m = (n / 2 - 1) as i128;
    assert!((m + 1) * worst > m * best);
    // One unit of badness beats every curve bonus.
    let w = lexicographic_weights(n, &[Candidate { a: 0, b: 1, badness: 1 }, Candidate { a: 0, b: 1, badness: 0 }], &vec![false; n]).unwrap();
    assert!(i128::from(w[1] - w[0]) > n as i128);
}

/// Blossom-Quad §5, Fig. 6 in kind: a triangulation with no perfect matching. A central triangle
/// has a strip of three triangles on each side; removing it leaves three odd strips, so (Tutte)
/// two triangles must stay, and the pairing leaves exactly two.
#[test]
fn a_triangulation_without_a_perfect_matching_keeps_the_fewest_triangles() {
    // Triangle 0 is the centre; strip s has triangles 1 + 3s, 2 + 3s, 3 + 3s, the first touching
    // the centre.
    let mut cands = Vec::new();
    for s in 0..3u32 {
        let (a, b, c) = (1 + 3 * s, 2 + 3 * s, 3 + 3 * s);
        cands.push(Candidate { a: 0, b: a, badness: 0 });
        cands.push(Candidate { a, b, badness: 900 });
        cands.push(Candidate { a: b, b: c, badness: 900 });
    }
    // Only the strips' outer triangles touch the boundary curve.
    let on_curve: Vec<bool> = (0..10).map(|t| t != 0 && t % 3 == 0).collect();
    let p = pair(10, &cands, &on_curve, &[], &Limits::default()).unwrap();
    assert_eq!(p.chosen.len(), 4, "{p:?}");
    assert_eq!(brute_force_pairing(10, &cands, &on_curve).0, 4);
    // The two triangles left are both inside, not on the curve.
    let mut paired = [false; 10];
    for &i in &p.chosen {
        paired[cands[i].a as usize] = true;
        paired[cands[i].b as usize] = true;
    }
    assert!((0..10).filter(|&t| !paired[t]).all(|t| !on_curve[t]), "{paired:?}");
}

#[test]
fn pairing_falls_back_to_greedy_at_the_work_cap_and_says_so() {
    let mut rng = Lcg(9);
    let (n, edges) = grid_dual(12, 12, &mut rng, 0);
    let cands: Vec<Candidate> = edges.iter().map(|e| Candidate { a: e.a, b: e.b, badness: (rng.below(1001)) as u32 }).collect();
    let on_curve = vec![false; n];
    let p = pair(n, &cands, &on_curve, &[], &Limits { max_work: 100, ..Limits::default() }).unwrap();
    assert!(matches!(&p.method, Method::Greedy(why) if why.contains("steps")), "{p:?}");
    assert_eq!(p.chosen, greedy(n, &cands).unwrap());
    let optimal = pair(n, &cands, &on_curve, &[], &Limits::default()).unwrap();
    assert_eq!(optimal.method, Method::Optimal);
    assert!(score(&cands, &on_curve, &optimal.chosen) >= score(&cands, &on_curve, &p.chosen));
}

#[test]
fn pairing_refuses_hostile_candidates() {
    let l = Limits::default();
    let c = |a: u32, b: u32, badness: u32| Candidate { a, b, badness };
    assert!(pair(2, &[c(0, 1, BADNESS_SCALE + 1)], &[false; 2], &[], &l).is_err());
    assert!(pair(2, &[c(0, 5, 1)], &[false; 2], &[], &l).is_err());
    assert!(pair(2, &[c(0, 1, 1)], &[false; 3], &[], &l).is_err());
    assert!(pair(2, &[c(1, 1, 1)], &[false; 2], &[], &l).is_err());
    assert!(greedy(2, &[c(0, 7, 1)]).is_err());
    // Too many vertices for exact weights is a limit, answered by the greedy pairing: at 2²⁴
    // triangles K passes 2⁵⁵ (the vertex cap raised so that it is the weights that stop it).
    let n = 1 << 24;
    let raised = Limits { max_vertices: n, ..l.clone() };
    let p = pair(n, &[c(0, 1, 3)], &vec![false; n], &[], &raised).unwrap();
    assert!(matches!(&p.method, Method::Greedy(why) if why.contains("exact matching weights")), "{p:?}");
    assert_eq!(p.chosen, vec![0]);
    // Invalid candidates are refused on the greedy path too, at caps that stop the matching before
    // anything else would see them: weights too large to be exact with an oversized badness, a
    // vertex cap with a loop, and a cap of no steps. Valid controls at the same caps pair greedily.
    let invalid = |p: Result<Pairing>| p.unwrap_err().kind() == Some(crate::Kind::Invalid);
    let big = vec![false; n];
    assert!(invalid(pair(n, &[c(0, 1, BADNESS_SCALE + 1)], &big, &[], &raised)));
    let one_vertex = Limits { max_vertices: 1, ..l.clone() };
    assert!(invalid(pair(2, &[c(1, 1, 1)], &[false; 2], &[], &one_vertex)));
    assert!(matches!(pair(2, &[c(0, 1, 1)], &[false; 2], &[], &one_vertex).unwrap().method, Method::Greedy(_)));
    let capped = Limits { max_work: 0, ..l.clone() };
    assert!(invalid(pair(2, &[c(1, 1, 1)], &[false; 2], &[], &capped)));
    assert!(invalid(pair(2, &[c(0, 1, BADNESS_SCALE + 1)], &[false; 2], &[], &capped)));
    assert!(matches!(pair(2, &[c(0, 1, 1)], &[false; 2], &[], &capped).unwrap().method, Method::Greedy(_)));
    // A budget naming a candidate that does not exist is refused.
    let stray = Budget { candidates: vec![3], at_most: 0 };
    assert!(invalid(pair(2, &[c(0, 1, 1)], &[false; 2], &[stray], &l)));
    // A graph no limit could allow to be allocated is a limit, not an overflow.
    let unbounded = Limits { max_vertices: usize::MAX, max_edges: usize::MAX, max_work: u64::MAX };
    assert!(max_weight_matching(usize::MAX, &[], &unbounded).unwrap_err().is_limit());
    // So is a vertex table too large for memory in the greedy pairing, and no candidates need none.
    assert_eq!(greedy(usize::MAX, &[]).unwrap(), Vec::<usize>::new());
    assert!(greedy(usize::MAX, &[c(0, 1, 1)]).unwrap_err().is_limit());
}

/// The badness is `round(1000·(1 − η))`: 0 for a square corner, 1000 for a flat one, and it
/// rises as the worst corner leaves the right angle; a value that is not finite is the worst.
#[test]
fn badness_follows_eta() {
    use std::f64::consts::PI;
    let of = |s: f64| badness(eta(s));
    assert_eq!(of(1.0), 0);
    assert_eq!(of(0.0), 1000);
    assert_eq!(of((PI / 3.0).sin()), 333);
    assert_eq!(of((PI / 4.0).sin()), 500);
    let mut last = 0;
    for k in 0..=90 {
        let b = of((f64::from(90 - k) * PI / 180.0).sin());
        assert!(b >= last, "{k}° from square: {b} < {last}");
        last = b;
    }
    assert_eq!(of(f64::NAN), 1000);
    assert_eq!(badness(f64::NAN), 1000);
}

/// The certificate is charged to the work budget: a budget that covers the start but not the
/// check is a limit, and the work a run reports is exactly the budget it needs.
#[test]
fn certifying_spends_the_work_budget() {
    // The certificate's own share: a solver capped at exactly what set-up, start and stages used
    // reaches the certificate and stops there.
    let kept = [(0usize, 1usize, 5i64), (1, 2, 4), (2, 3, 5)];
    let mut free = blossom::Solver::new(4, &kept, u64::MAX).unwrap();
    free.warm_start().unwrap();
    free.solve().unwrap();
    let before = free.work();
    free.certify().unwrap();
    assert!(free.work() > before, "{} after {before}", free.work());
    let mut capped = blossom::Solver::new(4, &kept, before).unwrap();
    capped.warm_start().unwrap();
    capped.solve().unwrap();
    assert_eq!(capped.work(), before);
    assert!(capped.certify().unwrap_err().is_limit());

    let edges = [Edge { a: 0, b: 1, weight: 5 }];
    let used = max_weight_matching(2, &edges, &Limits::default()).unwrap().work;
    assert!(used > 2, "{used}");
    for budget in 0..used {
        let capped = Limits { max_work: budget, ..Limits::default() };
        assert!(max_weight_matching(2, &edges, &capped).unwrap_err().is_limit(), "{budget} of {used}");
    }
    assert!(max_weight_matching(2, &edges, &Limits { max_work: used, ..Limits::default() }).is_ok());
}

/// The heaviest pairing within the budgets by enumerating every set of candidates (small cases):
/// its (pairs, −badness, curve) score.
fn brute_force_within(n: usize, cands: &[Candidate], on_curve: &[bool], budgets: &[Budget]) -> (usize, i64, usize) {
    let mut best = (0, 0, 0);
    for set in 0u32..1 << cands.len() {
        let chosen: Vec<usize> = (0..cands.len()).filter(|&i| (set >> i) & 1 == 1).collect();
        let mut used = vec![false; n];
        let disjoint = chosen.iter().all(|&i| {
            let (a, b) = (cands[i].a as usize, cands[i].b as usize);
            let ok = !used[a] && !used[b];
            used[a] = true;
            used[b] = true;
            ok
        });
        let within = budgets.iter().all(|b| chosen.iter().filter(|&&i| b.candidates.contains(&i)).count() <= b.at_most);
        if disjoint && within {
            best = best.max(score(cands, on_curve, &chosen));
        }
    }
    best
}

/// A fan of four triangles around a boundary vertex that can spare one element: the pairs 0–1 and
/// 2–3 both have a diagonal there, so only one of them may be taken. Without the budget the
/// matching takes both; with it, the pairing takes one and keeps the budget, and pairs triangle 3
/// with the triangle across its outer edge instead.
#[test]
fn a_budget_is_kept_inside_the_pairing() {
    let c = |a: u32, b: u32, badness: u32| Candidate { a, b, badness };
    let cands = [c(0, 1, 100), c(1, 2, 400), c(2, 3, 100), c(3, 4, 300)];
    let on_curve = [true; 5];
    let free = pair(5, &cands, &on_curve, &[], &Limits::default()).unwrap();
    assert_eq!(free.chosen, vec![0, 2]);
    let fan = Budget { candidates: vec![0, 1, 2], at_most: 1 };
    let kept = pair(5, &cands, &on_curve, std::slice::from_ref(&fan), &Limits::default()).unwrap();
    assert_eq!(kept, Pairing { chosen: vec![0, 3], method: Method::Optimal });
    assert_eq!(score(&cands, &on_curve, &kept.chosen), brute_force_within(5, &cands, &on_curve, std::slice::from_ref(&fan)));
    // The greedy fallback keeps it too.
    let greedy = pair(5, &cands, &on_curve, &[fan], &Limits { max_work: 0, ..Limits::default() }).unwrap();
    assert!(matches!(greedy.method, Method::Greedy(_)), "{greedy:?}");
    assert_eq!(greedy.chosen, vec![0, 3]);
}

/// On random graphs with random budgets the pairing keeps every budget and is the same on every
/// run; when the branch search finished (nearly always on graphs this small) it is the heaviest
/// within them (by enumeration).
#[test]
fn budgets_are_kept_exactly_on_random_graphs() {
    let mut rng = Lcg(1408);
    let mut optimal = 0;
    for _ in 0..300 {
        let n = 2 + rng.below(8) as usize;
        let on_curve: Vec<bool> = (0..n).map(|_| rng.below(2) == 0).collect();
        let mut cands = Vec::new();
        for a in 0..n as u32 {
            for b in a + 1..n as u32 {
                if cands.len() < 12 && rng.below(100) < 45 {
                    cands.push(Candidate { a, b, badness: 100 * rng.below(4) as u32 });
                }
            }
        }
        let budgets: Vec<Budget> = (0..rng.below(4))
            .map(|_| Budget { candidates: (0..cands.len()).filter(|_| rng.below(100) < 40).collect(), at_most: rng.below(3) as usize })
            .collect();
        let p = pair(n, &cands, &on_curve, &budgets, &Limits::default()).unwrap();
        for b in &budgets {
            assert!(p.chosen.iter().filter(|&&i| b.candidates.contains(&i)).count() <= b.at_most, "{p:?} {b:?}");
        }
        match p.method {
            Method::Optimal => {
                optimal += 1;
                assert_eq!(score(&cands, &on_curve, &p.chosen), brute_force_within(n, &cands, &on_curve, &budgets), "{cands:?} {budgets:?}");
            }
            Method::Bounded(ref why) => assert!(why.contains("matchings"), "{why}"),
            Method::Greedy(ref why) => panic!("greedy on a small graph: {why}"),
        }
        assert_eq!(pair(n, &cands, &on_curve, &budgets, &Limits::default()).unwrap(), p);
    }
    assert!(optimal >= 285, "{optimal} of 300 finished");
}

/// Edges dropped before the solver (weight zero or less) were still scanned, and are charged.
#[test]
fn discarded_edges_are_charged() {
    let none = max_weight_matching(2, &[], &Limits::default()).unwrap().work;
    let zeros = vec![Edge { a: 0, b: 1, weight: 0 }; 1000];
    let charged = max_weight_matching(2, &zeros, &Limits::default()).unwrap().work;
    assert!(charged >= none + 1000, "{charged} vs {none}");
}
