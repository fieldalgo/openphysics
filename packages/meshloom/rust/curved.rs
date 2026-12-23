// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0

//! Prepares a finished mesh for ten-node elements whose edges follow curved faces: triangles of
//! flat faces that would turn over by themselves beside an arc are cut anew. Every other
//! triangle on a face or contact and the given nodes stay.
//!
//! Plain doubles in a fixed order, no trigonometry: the same mesh on every platform.

use std::collections::HashMap;

use crate::predicates::P3;

/// A ring of more tetrahedra on one side of an edge is not re-triangulated.
const MAX_RING: usize = 8;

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

struct Mesh<'a> {
    x: Vec<P3>,
    cells: Vec<[u32; 4]>,
    region: Vec<u32>,
    alive: Vec<bool>,
    star: Vec<Vec<u32>>,
    middles: &'a HashMap<Edge, P3>,
    /// the least volume a tetrahedron of each region may have, times six
    floor6: &'a [f64],
}

impl Mesh<'_> {
    fn add(&mut self, c: [u32; 4], region: u32) {
        let i = self.cells.len() as u32;
        self.cells.push(c);
        self.region.push(region);
        self.alive.push(true);
        for v in c {
            self.star[v as usize].push(i);
        }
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
    let mesh = Mesh { x, cells, region, alive, star, middles, floor6: &floor6 };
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

    #[test]
    fn sums_are_correctly_rounded() {
        assert_eq!(fsum([1e16, 1.0, -1e16].into_iter()), 1.0);
        assert_eq!(fsum([0.1; 10].into_iter()), 1.0);
        assert_eq!(fsum([1.0, 1e-16, 1e-32].into_iter()), 1.0);
        assert_eq!(fsum([1.0, f64::EPSILON / 2.0, 1e-40].into_iter()), 1.0 + f64::EPSILON);
        assert_eq!(fsum(std::iter::empty()), 0.0);
    }

    #[test]
    fn a_triangle_under_an_arc_lacks_what_it_should() {
        // base 1 on the x axis, apex at height h over its middle, the base's middle lifted by s: the Jacobian over
        // the straight one's is 1 - (2 s / h) (1 - c), c the apex's coordinate, so its coefficients are 1 - 2 s / h at
        // the base's two corners and its middle, 1 - s / h at the other two middles, and 1 at the apex
        let (h, s) = (0.5, 0.3);
        let p = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.5, h, 0.0]];
        let mid = |a: usize, b: usize| [0, 1, 2].map(|k| 0.5 * (p[a][k] + p[b][k]));
        let straight = [mid(0, 1), mid(1, 2), mid(2, 0)];
        assert_eq!(lacks(&p, &straight), 0.0);
        let mut arc = straight;
        arc[0][1] += s;
        assert!((lacks(&p, &arc) + 3.0 * (FOLD - (1.0 - 2.0 * s / h))).abs() < 1e-14);
        arc[0][1] = -s;                                                  // it bulges away
        assert_eq!(lacks(&p, &arc), 0.0);
    }
}
