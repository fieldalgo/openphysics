// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0

//! Works on the thin tetrahedra of a finished mesh from inside, for ten-node elements whose
//! edges follow curved faces. Faces, contacts and the mesher's nodes stay; an inner edge is
//! removed, or gets a node, and nodes added since the mesher may move.
//!
//! The shape of a tetrahedron is the smaller of two numbers, 1 where it is good enough:
//! the least sine of its dihedral angles over that of 10 degrees, and, when an edge is
//! curved, the least Bernstein coefficient of its Jacobian (over the straight one's, the edges
//! inside straight) over `ENOUGH`. The second is a cubic's, so all of it lies above the least
//! coefficient: positive means the element is valid everywhere.
//!
//! Plain doubles in a fixed order, no trigonometry: the same mesh on every platform.

use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashMap, HashSet};

use crate::predicates::P3;

/// Sine of 10 degrees: a dihedral angle below it, or above 170 degrees, is thin.
const THIN: f64 = 0.173_648_177_666_930_33;
/// The least Jacobian, over the straight element's, that is good enough.
const ENOUGH: f64 = 0.3;
/// A ring of more tetrahedra round an edge is not re-triangulated.
const MAX_RING: usize = 8;
/// A change must raise the least shape of what it replaces by this much of it, and at least by
/// `RISE`, and what the tetrahedra lack to 1, summed, must fall by `RISE` too: the sum over the
/// mesh falls with every change, so the work ends also where 1 is out of reach. Only one still
/// below `POOR` then may have a change that adds to the sum, `ROUNDS` times over.
const GAIN: f64 = 0.1;
const RISE: f64 = 0.02;
const POOR: f64 = 0.6;
const ROUNDS: usize = 4;
/// So many edges of a tetrahedron have the place of a new node searched closely.
const LOOKS: usize = 2;
/// One that found nothing this often waits for the next round, whatever changes beside it.
const TRIES: u8 = 3;

const PAIRS: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];

type Edge = (u32, u32);

fn edge(a: u32, b: u32) -> Edge {
    (a.min(b), a.max(b))
}

fn sub(a: &P3, b: &P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross(a: &P3, b: &P3) -> P3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn dot(a: &P3, b: &P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Six times the signed volume.
fn volume6(p: &[P3; 4]) -> f64 {
    dot(&cross(&sub(&p[1], &p[0]), &sub(&p[2], &p[0])), &sub(&p[3], &p[0]))
}

/// The least sine of the dihedral angles, 0 when there is no volume to rounding.
fn sine(p: &[P3; 4]) -> f64 {
    let six = volume6(p);
    let len2 = PAIRS.map(|(i, j)| {
        let d = sub(&p[i], &p[j]);
        dot(&d, &d)
    });
    let longest2 = len2.iter().copied().fold(0.0, f64::max);
    if !(six > 1e-9 * longest2 * longest2.sqrt()) {
        return 0.0;
    }
    // twice the area of the face across from each corner
    let area = |a: usize, b: usize, c: usize| {
        let n = cross(&sub(&p[b], &p[a]), &sub(&p[c], &p[a]));
        dot(&n, &n).sqrt()
    };
    let area2 = [area(1, 2, 3), area(0, 2, 3), area(0, 1, 3), area(0, 1, 2)];
    let mut least = f64::INFINITY;
    for (k, &(i, j)) in PAIRS.iter().enumerate() {
        // the angle at edge i j lies between the faces across from the other two corners
        let (m, n) = PAIRS[5 - k];
        debug_assert!(m != i && m != j && n != i && n != j);
        least = least.min(six * len2[k].sqrt() / (area2[m] * area2[n]));
    }
    least
}

/// The least Bernstein coefficient of the ten-node element's Jacobian over the straight one's.
/// `mids` are the points on the edges, in the order of `PAIRS`.
fn least_jacobian(p: &[P3; 4], mids: &[P3; 6]) -> f64 {
    let six = volume6(p);
    if !(six > 0.0) {
        return f64::NEG_INFINITY;
    }
    // the derivative by corner k's coordinate is linear; its value at corner i
    let mut d = [[[0.0f64; 3]; 4]; 4];
    for k in 0..4 {
        d[k][k] = p[k].map(|x| 3.0 * x);
    }
    for (e, &(i, j)) in PAIRS.iter().enumerate() {
        for c in 0..3 {
            d[i][j][c] = 4.0 * mids[e][c] - p[i][c];
            d[j][i][c] = 4.0 * mids[e][c] - p[j][c];
        }
    }
    let col = |k: usize, i: usize| sub(&d[k][i], &d[0][i]);
    // the determinant of three linear columns: each coefficient is the mean over the ordered
    // triples of corners with its exponents
    let mut sum = [[0.0f64; 4]; 16];
    let mut count = [[0u32; 4]; 16];
    for j in 0..4 {
        for k in 0..4 {
            let n = cross(&col(2, j), &col(3, k));
            for i in 0..4 {
                let mut s = [i, j, k];
                s.sort_unstable();
                sum[4 * s[0] + s[1]][s[2]] += dot(&col(1, i), &n);
                count[4 * s[0] + s[1]][s[2]] += 1;
            }
        }
    }
    let mut least = f64::INFINITY;
    for a in 0..16 {
        for b in 0..4 {
            if count[a][b] > 0 {
                least = least.min(sum[a][b] / f64::from(count[a][b]));
            }
        }
    }
    least / six
}

/// Every triangulation of a convex polygon of n corners, as triples of corner positions.
fn triangulations(n: usize) -> Vec<Vec<[usize; 3]>> {
    fn between(i: usize, j: usize) -> Vec<Vec<[usize; 3]>> {
        if j - i < 2 {
            return vec![Vec::new()];
        }
        let mut out = Vec::new();
        for k in i + 1..j {
            for a in between(i, k) {
                for b in between(k, j) {
                    let mut t = a.clone();
                    t.extend(b.iter().copied());
                    t.push([i, k, j]);
                    out.push(t);
                }
            }
        }
        out
    }
    between(0, n - 1)
}

/// What `thicken` did.
#[derive(Clone, Copy, Debug, Default)]
pub struct Counts {
    /// inner edges removed
    pub flips: u32,
    /// nodes added
    pub nodes: u32,
    /// moves of nodes that may move
    pub moves: u32,
    /// tetrahedra still thin, or not good enough curved
    pub left: u32,
}

/// The worst tetrahedron first; of equal ones the older.
#[derive(PartialEq)]
struct Item(f64, u32);

impl Eq for Item {}

impl PartialOrd for Item {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Item {
    fn cmp(&self, other: &Self) -> Ordering {
        other.0.total_cmp(&self.0).then(other.1.cmp(&self.1))
    }
}

/// From `at`, where the least shape is `s`, steps along the axes while they help.
fn walk(mut s: f64, mut at: P3, mut step: f64, least: &dyn Fn(&P3, f64) -> Option<f64>) -> (f64, P3) {
    for _ in 0..24 {
        let mut moved = false;
        for k in 0..6 {
            let mut to = at;
            to[k % 3] += if k < 3 { step } else { -step };
            if let Some(better) = least(&to, s + 1e-9) {
                (s, at, moved) = (better, to, true);
            }
        }
        if !moved {
            step *= 0.5;
        }
    }
    (s, at)
}

/// The least of `shapes` when it is above `to` and they lack less to 1, summed, than `lack`.
fn reach(shapes: impl Iterator<Item = f64>, to: f64, mut lack: f64) -> Option<f64> {
    let mut least = f64::INFINITY;
    for s in shapes {
        lack -= (1.0 - s).max(0.0);
        if s <= to || lack < 0.0 {
            return None;
        }
        least = least.min(s);
    }
    Some(least)
}

/// Which of n nodes end an edge of `middles`.
fn ends(n: usize, middles: &HashMap<Edge, P3>) -> Vec<bool> {
    let mut out = vec![false; n];
    for &(a, b) in middles.keys() {
        out[a as usize] = true;
        out[b as usize] = true;
    }
    out
}

struct Mesh<'a> {
    x: Vec<P3>,
    cells: Vec<[u32; 4]>,
    region: Vec<u32>,
    alive: Vec<bool>,
    star: Vec<Vec<u32>>,
    middles: &'a HashMap<Edge, P3>,
    /// whether a node ends a curved edge; one past the end does not
    ends: Vec<bool>,
    /// the nodes that may move
    free: Vec<bool>,
    /// the least volume a tetrahedron of each region may have, times six
    floor6: &'a [f64],
}

/// A change: what it reaches, the new node if any, the tetrahedra it replaces and the new ones.
struct Change {
    shape: f64,
    node: Option<P3>,
    /// a node moved: the tetrahedra stay as they are
    moved: Option<(u32, P3)>,
    old: Vec<u32>,
    new: Vec<[u32; 4]>,
}

impl Mesh<'_> {
    /// The shape of `c` with its corners at `p`; when that is at most `above`, some number at
    /// most `above`.
    fn shape_of(&self, c: &[u32; 4], p: &[P3; 4], region: u32, above: f64) -> f64 {
        if !(volume6(p) > self.floor6[region as usize]) {
            return -1e6;
        }
        let thin = sine(p) / THIN;
        if thin <= above {
            return thin;
        }
        let end = c.map(|v| self.ends.get(v as usize).is_some_and(|&e| e));
        let at = PAIRS.map(|(i, j)| if end[i] && end[j] { self.middles.get(&edge(c[i], c[j])) } else { None });
        if at.iter().all(Option::is_none) {
            return thin;
        }
        let mut k = 0;
        let mids = PAIRS.map(|(i, j)| {
            k += 1;
            at[k - 1].copied().unwrap_or_else(|| [0, 1, 2].map(|k| 0.5 * (p[i][k] + p[j][k])))
        });
        thin.min(least_jacobian(p, &mids) / ENOUGH)
    }

    fn shape(&self, c: &[u32; 4], region: u32) -> f64 {
        self.shape_of(c, &c.map(|v| self.x[v as usize]), region, f64::NEG_INFINITY)
    }

    /// The shape of `c` with node `y`, not in the mesh yet, at `at`.
    fn shape_at(&self, c: &[u32; 4], region: u32, y: u32, at: &P3, above: f64) -> f64 {
        self.shape_of(c, &c.map(|v| if v == y { *at } else { self.x[v as usize] }), region, above)
    }

    fn add(&mut self, c: [u32; 4], region: u32) -> u32 {
        let i = self.cells.len() as u32;
        self.cells.push(c);
        self.region.push(region);
        self.alive.push(true);
        for v in c {
            self.star[v as usize].push(i);
        }
        i
    }

    fn remove(&mut self, i: u32) {
        self.alive[i as usize] = false;
        for v in self.cells[i as usize] {
            self.star[v as usize].retain(|&j| j != i);
        }
    }

    fn ring(&self, u: u32, v: u32) -> Vec<u32> {
        let mut r: Vec<u32> = self.star[u as usize].iter().copied().filter(|&i| self.cells[i as usize].contains(&v)).collect();
        r.sort_unstable();
        r
    }

    /// The corners round the edge u v, turning positively about u -> v, or None when the ring does not close once.
    fn corners(&self, ring: &[u32], u: u32, v: u32) -> Option<Vec<u32>> {
        let mut after: Vec<(u32, u32)> = Vec::with_capacity(ring.len());
        for &i in ring {
            let c = self.cells[i as usize];
            let mut o = c.iter().copied().filter(|&w| w != u && w != v);
            let (mut p, mut q) = (o.next()?, o.next()?);
            let at = |w: u32| c.iter().position(|&x| x == w).unwrap();
            let order = [at(p), at(q), at(u), at(v)];
            if PAIRS.iter().filter(|&&(i, j)| order[i] > order[j]).count() % 2 == 1 {
                std::mem::swap(&mut p, &mut q);
            }
            if after.iter().any(|&(a, _)| a == p) {
                return None;
            }
            after.push((p, q));
        }
        let first = after.iter().map(|&(a, _)| a).min()?;
        let mut out = vec![first];
        loop {
            let last = *out.last().unwrap();
            let next = after.iter().find(|&&(a, _)| a == last)?.1;
            if next == first {
                break;
            }
            out.push(next);
            if out.len() > ring.len() {
                return None;
            }
        }
        (out.len() == ring.len()).then_some(out)
    }

    /// The best change for tetrahedron i: an edge removed when that alone makes every new one
    /// good enough, else whatever reaches most.
    fn best(&self, i: u32, fixed: &HashSet<Edge>, polygons: &[Vec<Vec<[usize; 3]>>], loose: bool) -> Option<Change> {
        let mut best: Option<Change> = None;
        let mut c = self.cells[i as usize];
        c.sort_unstable();
        let region = self.region[i as usize];
        let y = self.x.len() as u32;
        let mut rings: Vec<(Edge, Vec<u32>, f64, f64)> = Vec::new();
        for (a, b) in PAIRS {
            let (u, v) = (c[a], c[b]);
            if fixed.contains(&(u, v)) {
                continue;
            }
            let ring = self.ring(u, v);
            if ring.iter().any(|&j| self.region[j as usize] != region) {
                continue;
            }
            let shapes: Vec<f64> = ring.iter().map(|&j| self.shape(&self.cells[j as usize], region)).collect();
            let was = shapes.iter().copied().fold(f64::INFINITY, f64::min);
            let lack = shapes.iter().map(|&s| (1.0 - s).max(0.0)).sum::<f64>() - RISE + if loose { f64::INFINITY } else { 0.0 };
            let need = was + (GAIN * was.abs()).max(RISE);
            if ring.len() >= 3 && ring.len() <= MAX_RING {
                if let Some(o) = self.corners(&ring, u, v) {
                    for t in &polygons[o.len()] {
                        let new: Vec<[u32; 4]> = t.iter()
                            .flat_map(|&[p, q, r]| [[o[p], o[q], o[r], v], [o[p], o[r], o[q], u]]).collect();
                        let to = best.as_ref().map_or(need, |b| b.shape.max(need));
                        if let Some(s) = reach(new.iter().map(|k| self.shape(k, region)), to, lack) {
                            best = Some(Change { shape: s, node: None, moved: None, old: ring.clone(), new });
                        }
                    }
                }
            }
            rings.push(((u, v), ring, need, lack));
        }
        if best.as_ref().is_some_and(|b| b.shape >= 1.0) {
            return best;
        }
        for v in c.into_iter().filter(|&v| self.free[v as usize]) {
            let mut star = self.star[v as usize].clone();
            star.sort_unstable();
            let new: Vec<[u32; 4]> = star.iter().map(|&j| self.cells[j as usize]).collect();
            let shapes: Vec<f64> = new.iter().map(|k| self.shape(k, region)).collect();
            let was = shapes.iter().copied().fold(f64::INFINITY, f64::min);
            let lack = shapes.iter().map(|&s| (1.0 - s).max(0.0)).sum::<f64>() - RISE + if loose { f64::INFINITY } else { 0.0 };
            let at_least = |at: &P3, above: f64| reach(new.iter().map(|k| self.shape_at(k, region, v, at, above)), above, f64::INFINITY);
            let from = self.x[v as usize];
            let mean = new.iter().flatten().map(|&w| {
                let d = sub(&self.x[w as usize], &from);
                dot(&d, &d).sqrt()
            }).sum::<f64>() / (3 * new.len()) as f64;
            let (_, at) = walk(was, from, 0.2 * mean, &at_least);
            let need = was + (GAIN * was.abs()).max(RISE);
            let to = best.as_ref().map_or(need, |b| b.shape.max(need));
            if let Some(s) = reach(new.iter().map(|k| self.shape_at(k, region, v, &at, to)), to, lack) {
                best = Some(Change { shape: s, node: None, moved: Some((v, at)), old: star, new });
            }
        }
        if best.as_ref().is_some_and(|b| b.shape >= 1.0) {
            return best;
        }
        // a first look at each edge, then a closer one at the most promising
        let mut looks = Vec::new();
        for ((u, v), ring, need, lack) in rings {
            let new: Vec<[u32; 4]> = ring.iter()
                .flat_map(|&j| [u, v].map(|w| self.cells[j as usize].map(|q| if q == w { y } else { q }))).collect();
            let (p, q) = (self.x[u as usize], self.x[v as usize]);
            let mut others: Vec<u32> = ring.iter().flat_map(|&j| self.cells[j as usize]).filter(|&w| w != u && w != v).collect();
            others.sort_unstable();
            others.dedup();
            let around: P3 = [0, 1, 2].map(|k| others.iter().map(|&w| self.x[w as usize][k]).sum::<f64>() / others.len() as f64);
            let at_least = |at: &P3, above: f64| reach(new.iter().map(|k| self.shape_at(k, region, y, at, above)), above, f64::INFINITY);
            let mut here: Option<(f64, P3)> = None;
            for s in [0.5, 0.3, 0.7] {
                let foot: P3 = [0, 1, 2].map(|k| p[k] + s * (q[k] - p[k]));
                for r in 0..7 {
                    let at: P3 = [0, 1, 2].map(|k| foot[k] + 0.15 * f64::from(r) * (around[k] - foot[k]));
                    if let Some(s) = at_least(&at, here.map_or(-1e5, |h| h.0)) {
                        here = Some((s, at));
                    }
                }
            }
            if let Some((s, at)) = here {
                let d = sub(&p, &q);
                looks.push((s, at, dot(&d, &d).sqrt(), ring, new, need, lack));
            }
        }
        looks.sort_by(|a, b| b.0.total_cmp(&a.0));
        for (s, at, long, ring, new, need, lack) in looks.into_iter().take(LOOKS) {
            let at_least = |at: &P3, above: f64| reach(new.iter().map(|k| self.shape_at(k, region, y, at, above)), above, f64::INFINITY);
            let (_, at) = walk(s, at, 0.1 * long, &at_least);
            let to = best.as_ref().map_or(need, |b| b.shape.max(need));
            if let Some(s) = reach(new.iter().map(|k| self.shape_at(k, region, y, &at, to)), to, lack) {
                best = Some(Change { shape: s, node: Some(at), moved: None, old: ring, new });
            }
        }
        best
    }
}

/// Works on every tetrahedron whose shape is below 1, worst first, until nothing gains. `skin`
/// are the triangles on faces and contacts; `middles` the points of curved edges;
/// `least_volume` per region. The first `keep` nodes stay; one after them that is not on the
/// skin may move. Returns the nodes (the given first), the tetrahedra (the
/// unchanged in their order, then the new), their regions and the counts.
pub fn thicken(x: Vec<P3>, cells: Vec<[u32; 4]>, region: Vec<u32>, skin: &[[u32; 3]], middles: &HashMap<Edge, P3>,
               least_volume: &[f64], keep: usize) -> (Vec<P3>, Vec<[u32; 4]>, Vec<u32>, Counts) {
    let floor6: Vec<f64> = least_volume.iter().map(|v| 6.0 * v).collect();
    let fixed: HashSet<Edge> = skin.iter().flat_map(|t| [edge(t[0], t[1]), edge(t[1], t[2]), edge(t[2], t[0])]).collect();
    let polygons: Vec<Vec<Vec<[usize; 3]>>> = (0..=MAX_RING).map(|n| if n < 3 { Vec::new() } else { triangulations(n) }).collect();
    let mut star: Vec<Vec<u32>> = vec![Vec::new(); x.len()];
    for (i, c) in cells.iter().enumerate() {
        for v in c {
            star[*v as usize].push(i as u32);
        }
    }
    let alive = vec![true; cells.len()];
    let mut free: Vec<bool> = (0..x.len()).map(|v| v >= keep).collect();
    for v in skin.iter().flatten() {
        free[*v as usize] = false;
    }
    let ends = ends(x.len(), middles);
    let mut m = Mesh { x, cells, region, alive, star, middles, ends, free, floor6: &floor6 };
    let mut counts = Counts::default();
    let mut heap: BinaryHeap<Item> = (0..m.cells.len() as u32)
        .map(|i| Item(m.shape(&m.cells[i as usize], m.region[i as usize]), i)).filter(|i| i.0 < 1.0).collect();
    let mut stuck: HashSet<u32> = HashSet::new();
    let mut tries: HashMap<u32, u8> = HashMap::new();
    let mut budget = 20 * heap.len();
    for round in 0..=ROUNDS {
        // a round after the first begins with one change each for the worst of what is stuck
        tries.clear();
        let mut again: Vec<Item> = stuck.iter().map(|&j| Item(m.shape(&m.cells[j as usize], m.region[j as usize]), j))
            .filter(|i| round > 0 && i.0 < POOR).collect();
        again.sort_unstable();
        if round > 0 && again.is_empty() {
            break;
        }
        while let Some((i, loose)) = again.pop().map(|i| (i.1, true)).or_else(|| heap.pop().map(|i| (i.1, false))) {
            if !m.alive[i as usize] {
                continue;
            }
            let Some(change) = (if budget > 0 { m.best(i, &fixed, &polygons, loose) } else { None }) else {
                stuck.insert(i);
                *tries.entry(i).or_default() += 1;
                continue;
            };
            budget -= 1;
            let region = m.region[i as usize];
            if let Some((v, at)) = change.moved {
                m.x[v as usize] = at;
                counts.moves += 1;
            } else if let Some(at) = change.node {
                m.free.push(true);
                m.x.push(at);
                m.star.push(Vec::new());
                counts.nodes += 1;
            } else {
                counts.flips += 1;
            }
            for &j in &change.old {
                m.remove(j);
                stuck.remove(&j);
            }
            for &c in &change.new {
                let j = m.add(c, region);
                let s = m.shape(&c, region);
                if s < 1.0 {
                    heap.push(Item(s, j));
                }
            }
            // what found nothing before may now
            if !stuck.is_empty() {
                let mut near: Vec<u32> = change.new.iter().flatten().flat_map(|&v| m.star[v as usize].iter().copied())
                    .filter(|j| stuck.contains(j) && tries.get(j).is_none_or(|&n| n < TRIES)).collect();
                near.sort_unstable();
                near.dedup();
                for j in near {
                    stuck.remove(&j);
                    heap.push(Item(m.shape(&m.cells[j as usize], m.region[j as usize]), j));
                }
            }
        }
    }
    counts.left = stuck.iter().filter(|&&j| m.alive[j as usize]).count() as u32;
    let stay: Vec<usize> = (0..m.cells.len()).filter(|&i| m.alive[i]).collect();
    (m.x, stay.iter().map(|&i| m.cells[i]).collect(), stay.iter().map(|&i| m.region[i]).collect(), counts)
}

// ---- triangles of flat faces that fold under a curved arc ----------------------------------

/// A six-node triangle folds when a Bernstein coefficient of its Jacobian over the straight
/// triangle's is at or below this.
const FOLD: f64 = 0.05;
/// A change that does not cure must take more than this off what the coefficients of the
/// triangles it cuts lack.
const STEP: f64 = 0.05;
/// Volume over the cube of the longest edge (0.118 for a regular tetrahedron); one about 5
/// degrees thin has 0.004. Of several changes, one whose tetrahedra all reach it goes first.
const SHAPE: f64 = 0.004;
/// Where a node goes on an edge of a flat face: these shares of the edge, then these of the way
/// from there to either far corner; `CLOSER` when none of those cures, or only thinly.
const ON_EDGE: [f64; 5] = [0.5, 0.35, 0.65, 0.2, 0.8];
const ASIDE: [f64; 5] = [0.0, 0.15, 0.3, 0.45, 0.6];
const CLOSER: u32 = 16;
const UNFOLD_ROUNDS: usize = 8;

/// The correctly rounded sum of finite numbers (Shewchuk's partials, as Python's `math.fsum`).
fn fsum(xs: impl Iterator<Item = f64>) -> f64 {
    let mut partials: Vec<f64> = Vec::new();
    for mut x in xs {
        let mut n = 0;
        for i in 0..partials.len() {
            let mut y = partials[i];
            if x.abs() < y.abs() {
                std::mem::swap(&mut x, &mut y);
            }
            let hi = x + y;
            let lo = y - (hi - x);
            if lo != 0.0 {
                partials[n] = lo;
                n += 1;
            }
            x = hi;
        }
        partials.truncate(n);
        partials.push(x);
    }
    let Some(mut hi) = partials.pop() else { return 0.0 };
    let mut lo = 0.0;
    while let Some(y) = partials.pop() {
        let x = hi;
        hi = x + y;
        lo = y - (hi - x);
        if lo != 0.0 {
            break;
        }
    }
    // half-way cases round to even over all the partials
    if let Some(&next) = partials.last() {
        if (lo < 0.0 && next < 0.0) || (lo > 0.0 && next > 0.0) {
            let y = lo * 2.0;
            let x = hi + y;
            if y == x - hi {
                hi = x;
            }
        }
    }
    hi
}

/// Six times the signed volume, expanded along the first difference.
fn det6(p: &[P3; 4]) -> f64 {
    let (a, b, c) = (sub(&p[1], &p[0]), sub(&p[2], &p[0]), sub(&p[3], &p[0]));
    a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])
}

fn longest2(p: &[P3; 4]) -> f64 {
    PAIRS.iter().map(|&(i, j)| fsum((0..3).map(|k| (p[i][k] - p[j][k]) * (p[i][k] - p[j][k])))).fold(0.0, f64::max)
}

fn ratio(six: f64, longest2: f64) -> f64 {
    six / (6.0 * longest2 * longest2.sqrt())
}

/// How far a six-node triangle is from folding: 0 when every Bernstein coefficient is above
/// `FOLD`, else minus the sum of what they lack. `m` are the points on the edges 01, 12 and 20.
fn lacks(p: &[P3; 3], m: &[P3; 3]) -> f64 {
    const MID: [[usize; 3]; 3] = [[9, 0, 2], [0, 9, 1], [2, 1, 9]];
    let normal = cross(&sub(&p[1], &p[0]), &sub(&p[2], &p[0]));
    let size = dot(&normal, &normal);
    if !(size > 0.0) {
        return f64::NEG_INFINITY;
    }
    let jacobian = |at: [f64; 3]| {
        let d: [P3; 3] = [0, 1, 2].map(|k: usize| {
            let (i, j) = ((k + 1) % 3, (k + 2) % 3);
            [0, 1, 2].map(|c| (4.0 * at[k] - 1.0) * p[k][c] + 4.0 * at[i] * m[MID[k][i]][c] + 4.0 * at[j] * m[MID[k][j]][c])
        });
        dot(&cross(&sub(&d[1], &d[0]), &sub(&d[2], &d[0])), &normal) / size
    };
    let c = [jacobian([1.0, 0.0, 0.0]), jacobian([0.0, 1.0, 0.0]), jacobian([0.0, 0.0, 1.0])];
    let side = |at, i: usize, j: usize| 2.0 * jacobian(at) - 0.5 * (c[i] + c[j]);
    let all = [c[0], c[1], c[2], side([0.5, 0.5, 0.0], 0, 1), side([0.0, 0.5, 0.5], 1, 2), side([0.5, 0.0, 0.5], 2, 0)];
    if all.iter().all(|&v| v > FOLD) {
        return 0.0;
    }
    -fsum(all.iter().filter(|&&v| !(v > FOLD)).map(|&v| FOLD - v))
}

/// What `unfold` did.
#[derive(Clone, Copy, Debug, Default)]
pub struct Unfolded {
    /// edges of flat faces flipped
    pub flips: u32,
    /// nodes added on flat faces
    pub nodes: u32,
    /// triangles that still fold
    pub left: u32,
}

/// A change's worth, best last: what its triangles still lack, its least shape up to `SHAPE`,
/// minus the tetrahedra whose volume element is not positive at a corner once curved, and the
/// least shape of the others there.
type Worth = (f64, f64, i64, f64);

struct Cut {
    worth: Worth,
    node: Option<P3>,
    old: Vec<u32>,
    new: Vec<([u32; 4], u32)>,
    pair: [usize; 2],
    triangles: Vec<[u32; 3]>,
}

struct Faces<'a> {
    mesh: Mesh<'a>,
    /// facet, corners as given, whether it is still there
    tri: Vec<(u32, [u32; 3], bool)>,
    /// the triangles on each edge
    on: HashMap<Edge, Vec<usize>>,
}

fn sorted3(mut t: [u32; 3]) -> [u32; 3] {
    t.sort_unstable();
    t
}

/// One side of an edge of a flat face: the tetrahedra, the corners from one far corner to the
/// other, and the region.
type Side = (Vec<u32>, Vec<u32>, u32);

impl Faces<'_> {
    fn put(&mut self, facet: u32, t: [u32; 3]) {
        let i = self.tri.len();
        self.tri.push((facet, t, true));
        for (a, b) in [(0, 1), (1, 2), (0, 2)] {
            self.on.entry(edge(t[a], t[b])).or_default().push(i);
        }
    }

    fn take(&mut self, i: usize) {
        self.tri[i].2 = false;
        let t = self.tri[i].1;
        for (a, b) in [(0, 1), (1, 2), (0, 2)] {
            self.on.get_mut(&edge(t[a], t[b])).unwrap().retain(|&j| j != i);
        }
    }

    fn lacks(&self, t: &[u32; 3], x: &dyn Fn(u32) -> P3) -> f64 {
        let m = [(0, 1), (1, 2), (2, 0)].map(|(i, j)| self.mesh.middles.get(&edge(t[i], t[j])));
        if m.iter().all(Option::is_none) {
            return 0.0;
        }
        let p = t.map(x);
        lacks(&p, &[0, 1, 2].map(|i| m[i].copied().unwrap_or_else(|| [0, 1, 2].map(|c| 0.5 * (p[i][c] + p[(i + 1) % 3][c])))))
    }

    fn sides(&self, u: u32, v: u32, a: u32, b: u32) -> Option<Vec<Side>> {
        let ring = self.mesh.ring(u, v);
        let mut links: Vec<(u32, u32, u32)> = Vec::new();
        for &i in &ring {
            let mut o = self.mesh.cells[i as usize].iter().copied().filter(|&w| w != u && w != v);
            let (p, q) = (o.next()?, o.next()?);
            links.push((p, q, i));
            links.push((q, p, i));
        }
        let mut first: Vec<(u32, u32)> = links.iter().filter(|l| l.0 == a).map(|l| (l.1, l.2)).collect();
        first.sort_unstable();
        let mut out: Vec<Side> = Vec::new();
        for (w, i) in first {
            let (mut chain, mut used) = (vec![a, w], vec![i]);
            while *chain.last().unwrap() != b {
                let (at, last) = (*chain.last().unwrap(), *used.last().unwrap());
                let mut on = links.iter().filter(|l| l.0 == at && l.2 != last);
                let next = on.next()?;
                if on.next().is_some() || chain.len() > 64 {
                    return None;
                }
                chain.push(next.1);
                used.push(next.2);
            }
            let region = self.mesh.region[used[0] as usize];
            if used.iter().any(|&j| self.mesh.region[j as usize] != region) {
                return None;
            }
            out.push((used, chain, region));
        }
        (!out.is_empty() && out.iter().map(|s| s.0.len()).sum::<usize>() == ring.len()).then_some(out)
    }

    /// Minus the tetrahedra whose volume element is not positive at a corner once their edges are
    /// curved, and the least of the others' corner volumes over the cube of the longest edge.
    fn curved<'b>(&self, cells: impl Iterator<Item = &'b [u32; 4]>, x: &dyn Fn(u32) -> P3) -> (i64, f64) {
        let (mut bad, mut least) = (0, f64::INFINITY);
        for c in cells {
            let p = c.map(x);
            let mut worst = f64::INFINITY;
            for i in 0..4 {
                // the tangents at corner i, as long as the straight edges would be
                let to = [0, 1, 2, 3].map(|j: usize| match self.mesh.middles.get(&edge(c[i], c[j])) {
                    Some(m) if j != i => [0, 1, 2].map(|k| 4.0 * m[k] - 2.0 * p[i][k] - p[j][k]),
                    _ => p[j],
                });
                worst = worst.min(det6(&to));
            }
            let value = ratio(worst, longest2(&p));
            if value > 0.0 {
                least = least.min(value);
            } else {
                bad += 1;
            }
        }
        (-bad, least)
    }

    fn worst<'b>(&self, cells: impl Iterator<Item = &'b [u32; 4]>, x: &dyn Fn(u32) -> P3) -> f64 {
        cells.map(|c| {
            let p = c.map(x);
            ratio(det6(&p), longest2(&p))
        }).fold(f64::INFINITY, f64::min)
    }

    /// The best change for the folded triangle k, `found` or better.
    fn search(&self, k: usize, on_edge: &[f64], asides: &[f64], mut found: Option<Cut>, polygons: &[Vec<Vec<[usize; 3]>>]) -> Option<Cut> {
        let facet = self.tri[k].0;
        let key = sorted3(self.tri[k].1);
        let here = |w: u32| self.mesh.x[w as usize];
        for (u, v) in [(key[0], key[1]), (key[0], key[2]), (key[1], key[2])] {
            let on = &self.on[&(u, v)];
            if self.mesh.middles.contains_key(&(u, v)) || on.len() != 2 || on.iter().any(|&t| self.tri[t].0 != facet) {
                continue;
            }
            let mut pair = [on[0], on[1]];
            pair.sort_unstable_by_key(|&t| sorted3(self.tri[t].1));
            let given = pair.map(|t| self.tri[t].1);
            let [a, b] = given.map(|t| t.into_iter().find(|&w| w != u && w != v).unwrap());
            let Some(sides) = self.sides(u, v, a, b) else { continue };
            let old: Vec<u32> = sides.iter().flat_map(|s| s.0.iter().copied()).collect();
            let swap3 = |t: [u32; 3], w: u32, y: u32| t.map(|c| if c == w { y } else { c });
            let y = self.mesh.x.len() as u32;
            let before = 0.0 + self.lacks(&given[0], &here) + self.lacks(&given[1], &here);
            let mut tries: Vec<(Option<P3>, Vec<[u32; 3]>)> = vec![(None, vec![swap3(given[0], u, b), swap3(given[0], v, b)])];
            let (p, q) = (here(u), here(v));
            for &s in on_edge {
                let foot: P3 = [0, 1, 2].map(|c| p[c] + s * (q[c] - p[c]));
                for (n, w) in [here(a), here(b)].into_iter().enumerate() {
                    for &r in asides {
                        if r != 0.0 || n == 0 {
                            tries.push((Some([0, 1, 2].map(|c| foot[c] + r * (w[c] - foot[c]))),
                                        given.iter().flat_map(|&t| [swap3(t, u, y), swap3(t, v, y)]).collect()));
                        }
                    }
                }
            }
            let normal = |t: &[u32; 3], x: &dyn Fn(u32) -> P3| cross(&sub(&x(t[1]), &x(t[0])), &sub(&x(t[2]), &x(t[0])));
            let up = normal(&given[0], &here);
            'tries: for (node, triangles) in tries {
                let x = |w: u32| if w == y { node.unwrap() } else { here(w) };
                // the new triangles cover the same piece of the plane only when each keeps the face's sense
                if triangles.iter().any(|t| !(dot(&normal(t, &x), &up) > 0.0)) {
                    continue;
                }
                let mut lack = 0.0;
                for t in &triangles {
                    lack += self.lacks(t, &x);
                    if (lack < 0.0 && !(lack > before + STEP)) || found.as_ref().is_some_and(|f| lack < f.worth.0) {
                        continue 'tries;
                    }
                }
                let mut new: Vec<([u32; 4], u32)> = Vec::new();
                if node.is_some() {
                    for &j in &old {
                        for w in [u, v] {
                            new.push((self.mesh.cells[j as usize].map(|c| if c == w { y } else { c }), self.mesh.region[j as usize]));
                        }
                    }
                } else {
                    for (_, chain, region) in &sides {
                        if chain.len() > MAX_RING {
                            continue 'tries;
                        }
                        let turned = det6(&[chain[0], chain[1], u, v].map(x)) > 0.0;
                        let o: Vec<u32> = if turned { chain.clone() } else { chain.iter().rev().copied().collect() };
                        let mut side: Option<((f64, i64, f64), Vec<[u32; 4]>)> = None;
                        for some in &polygons[o.len()] {
                            let made: Vec<[u32; 4]> = some.iter()
                                .flat_map(|&[i, j, m]| [[o[i], o[j], o[m], v], [o[i], o[m], o[j], u]]).collect();
                            let shape = self.worst(made.iter(), &x);
                            if shape > 0.0 {
                                let (bad, least) = self.curved(made.iter(), &x);
                                let r = (shape.min(SHAPE), bad, least);
                                if side.as_ref().is_none_or(|s| r > s.0) {
                                    side = Some((r, made));
                                }
                            }
                        }
                        let Some((_, made)) = side else { continue 'tries };
                        new.extend(made.into_iter().map(|c| (c, *region)));
                    }
                }
                let shape = self.worst(new.iter().map(|c| &c.0), &x);
                if !(shape > 0.0) || found.as_ref().is_some_and(|f| (lack, shape.min(SHAPE)) < (f.worth.0, f.worth.1)) {
                    continue;
                }
                let (bad, least) = self.curved(new.iter().map(|c| &c.0), &x);
                let worth: Worth = (lack, shape.min(SHAPE), bad, least);
                if found.as_ref().is_none_or(|f| worth > f.worth)
                    && new.iter().all(|(c, r)| det6(&c.map(x)) >= self.mesh.floor6[*r as usize]) {
                    let done = lack == 0.0 && shape >= SHAPE && bad == 0 && least >= SHAPE;
                    found = Some(Cut { worth, node, old: old.clone(), new, pair, triangles });
                    if done {
                        return found;                                    // good enough: the search ends
                    }
                }
            }
        }
        found
    }
}

/// Cuts anew the triangles of flat faces that turn over by themselves once their edges follow
/// `middles`. `facets` are the triangles with their facet's number, `free` tells which facets
/// are flat and the mesher's to triangulate. Returns nodes, tetrahedra, regions, the facets'
/// triangles and the counts, or None when none folds.
#[allow(clippy::type_complexity)]
pub fn unfold(x: Vec<P3>, cells: Vec<[u32; 4]>, region: Vec<u32>, facets: &[(u32, [u32; 3])], free: &[bool],
              middles: &HashMap<Edge, P3>, least_volume: &[f64])
    -> Option<(Vec<P3>, Vec<[u32; 4]>, Vec<u32>, Vec<(u32, [u32; 3])>, Unfolded)> {
    let floor6: Vec<f64> = least_volume.iter().map(|v| 6.0 * v).collect();
    let mut star: Vec<Vec<u32>> = vec![Vec::new(); x.len()];
    for (i, c) in cells.iter().enumerate() {
        for v in c {
            star[*v as usize].push(i as u32);
        }
    }
    let alive = vec![true; cells.len()];
    let ends = ends(x.len(), middles);
    let mesh = Mesh { x, cells, region, alive, star, middles, ends, free: Vec::new(), floor6: &floor6 };
    let mut f = Faces { mesh, tri: Vec::new(), on: HashMap::new() };
    for &(facet, t) in facets {
        f.put(facet, t);
    }
    let folds = |f: &Faces, i: usize| f.lacks(&f.tri[i].1, &|w| f.mesh.x[w as usize]) < 0.0;
    let mut todo: Vec<usize> = (0..f.tri.len()).filter(|&i| free[f.tri[i].0 as usize] && folds(&f, i)).collect();
    if todo.is_empty() {
        return None;
    }
    todo.sort_unstable_by_key(|&i| sorted3(f.tri[i].1));
    let polygons: Vec<Vec<Vec<[usize; 3]>>> = (0..=MAX_RING).map(|n| if n < 3 { Vec::new() } else { triangulations(n) }).collect();
    let closer: Vec<f64> = (0..CLOSER).map(|i| f64::from(i) / f64::from(CLOSER)).collect();
    let mut counts = Unfolded::default();
    for _ in 0..UNFOLD_ROUNDS {                                          // a change can make room beside it, or be a first step
        let mut waiting: Vec<usize> = Vec::new();
        let mut moved = false;
        for &k in &todo {
            if !f.tri[k].2 {
                continue;
            }
            let mut found = f.search(k, &ON_EDGE, &ASIDE, None, &polygons);
            if !found.as_ref().is_some_and(|c| c.worth.0 == 0.0 && c.worth.1 >= SHAPE / 4.0) {
                found = f.search(k, &closer[1..], &closer[..CLOSER as usize - 1], found, &polygons);
            }
            let Some(cut) = found else {
                waiting.push(k);
                continue;
            };
            moved = true;
            if let Some(at) = cut.node {
                f.mesh.x.push(at);
                f.mesh.star.push(Vec::new());
                counts.nodes += 1;
            } else {
                counts.flips += 1;
            }
            let facet = f.tri[k].0;
            for j in cut.old {
                f.mesh.remove(j);
            }
            for (c, r) in cut.new {
                f.mesh.add(c, r);
            }
            for t in cut.pair {
                f.take(t);
            }
            for t in cut.triangles {
                f.put(facet, t);
                if folds(&f, f.tri.len() - 1) {
                    waiting.push(f.tri.len() - 1);
                }
            }
        }
        todo = waiting;
        if todo.is_empty() || !moved {
            break;
        }
    }
    counts.left = todo.iter().filter(|&&k| f.tri[k].2).count() as u32;
    let m = f.mesh;
    let stay: Vec<usize> = (0..m.cells.len()).filter(|&i| m.alive[i]).collect();
    Some((m.x, stay.iter().map(|&i| m.cells[i]).collect(), stay.iter().map(|&i| m.region[i]).collect(),
          f.tri.iter().filter(|t| t.2).map(|t| (t.0, t.1)).collect(), counts))
}

#[cfg(test)]
mod tests {
    use super::*;

    const REGULAR: [P3; 4] = [[1.0, 1.0, 1.0], [1.0, -1.0, -1.0], [-1.0, 1.0, -1.0], [-1.0, -1.0, 1.0]];

    fn middles(p: &[P3; 4]) -> [P3; 6] {
        PAIRS.map(|(i, j)| [0, 1, 2].map(|k| 0.5 * (p[i][k] + p[j][k])))
    }

    #[test]
    fn shape_numbers_of_known_elements() {
        // a regular tetrahedron: every dihedral angle is acos(1 / 3)
        let p = REGULAR;
        let p = if volume6(&p) > 0.0 { p } else { [p[1], p[0], p[2], p[3]] };
        assert!((sine(&p) - (8.0f64 / 9.0).sqrt()).abs() < 1e-14);
        // straight edges: the Jacobian is constant
        assert!((least_jacobian(&p, &middles(&p)) - 1.0).abs() < 1e-14);
        // an affine image keeps it
        let q = p.map(|v| [2.0 * v[0] + 0.3 * v[1], v[1] - v[2], 0.1 * v[0] + v[2]]);
        assert!((least_jacobian(&q, &middles(&q)) - 1.0).abs() < 1e-12);
        // flat: no shape
        assert_eq!(sine(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]]), 0.0);
    }

    #[test]
    fn a_moved_middle_node_gives_the_known_corner_value() {
        // unit corner tetrahedron, the middle of edge 0-1 moved by s along z: at corner 0 the tangent of that
        // edge gains 4 s z, at corner 1 it loses 4 s z, so J is 1 at 0 and 1 - 4 s (towards 3 at corner 1) there
        let p = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let mut m = middles(&p);
        m[0][2] += 0.3;
        assert!((least_jacobian(&p, &m) - (1.0 - 4.0 * 0.3)).abs() < 1e-14);
    }

    #[test]
    fn sums_are_correctly_rounded() {
        assert_eq!(fsum([1e16, 1.0, -1e16].into_iter()), 1.0);
        assert_eq!(fsum([0.1; 10].into_iter()), 1.0);
        assert_eq!(fsum([1.0, 1e-16, 1e-32].into_iter()), 1.0);
        assert_eq!(fsum([1.0, f64::EPSILON / 2.0, 1e-40].into_iter()), 1.0 + f64::EPSILON);
        assert_eq!(fsum(std::iter::empty()), 0.0);
    }

    #[test]
    fn a_thin_tetrahedron_inside_goes_and_the_volume_stays() {
        // an octahedron round a short axis cut into four thin wedges by its long diagonal
        let h = 0.05;
        let x = vec![[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, h], [0.0, -1.0, 0.0], [0.0, 0.0, -h]];
        let mut cells = vec![[0, 1, 2, 3], [0, 1, 3, 4], [0, 1, 4, 5], [0, 1, 5, 2]];
        for c in &mut cells {
            if volume6(&c.map(|v: u32| x[v as usize])) < 0.0 {
                c.swap(0, 1);
            }
        }
        let skin: Vec<[u32; 3]> = [0, 1].iter().flat_map(|&a| [[a, 2, 3], [a, 3, 4], [a, 4, 5], [a, 5, 2]]).collect();
        let total = |x: &[P3], c: &[[u32; 4]]| c.iter().map(|c| volume6(&c.map(|v| x[v as usize]))).sum::<f64>();
        let least = |x: &[P3], c: &[[u32; 4]]| c.iter().map(|c| sine(&c.map(|v| x[v as usize]))).fold(1.0, f64::min);
        let (before, was) = (total(&x, &cells), least(&x, &cells));
        let (y, after, region, counts) = thicken(x.clone(), cells.clone(), vec![0; 4], &skin, &HashMap::new(), &[0.0], 6);
        assert!(counts.flips + counts.nodes > 0 && region.len() == after.len());
        assert_eq!(&y[..6], &x[..]);
        assert!((total(&y, &after) - before).abs() < 1e-14 && least(&y, &after) > 1.01 * was);
        // a volume no new tetrahedron may go below stops it
        assert_eq!(thicken(x, cells, vec![0; 4], &skin, &HashMap::new(), &[1.0], 6).3.flips, 0);
    }
}
