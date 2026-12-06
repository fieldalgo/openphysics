// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0

//! Delaunay tetrahedralization of a point set by Bowyer–Watson insertion.
//!
//! Storage is one flat index array: four vertex indices and four neighbour links per
//! tetrahedron, interleaved, a link being `4 * neighbour + slot` so the back pointer needs no
//! search; neighbour i is across the face opposite vertex i. A ghost vertex closes
//! the hull: the ghost tetrahedron `(a, b, c, GHOST)` stands for the outside beyond
//! hull face abc, wound so that replacing GHOST by a point beyond the face gives a
//! positive tetrahedron, and the ghost always sits in slot 3. Every tetrahedron thus
//! obeys one rule: replacing vertex i by p keeps it positive iff p is on vertex i's
//! side of face i.
//!
//! Points are inserted in a biased randomized order (BRIO, Amenta–Choi–Rote 2003)
//! with Hilbert order inside each round (Skilling 2004), located by a visibility walk
//! (Devillers–Pion–Teillaud 2002) and inserted by carving the conflict cavity.
//! insphere ties are broken by the index-ordered symbolic perturbation of
//! [`predicates::insphere_sos`], so the result is a function of the points and their
//! indices only, not of the insertion order.

use crate::predicates::{self as pr, Counters, P3};

/// The geometry the kernel needs, by point index: orientation, the perturbed
/// insphere, exact equality and collinearity. Input points use the expansion
/// predicates directly ([`Plain`]); a mix with points on segments uses
/// [`crate::mixed`].
pub trait Geom {
    fn len(&self) -> usize;
    fn orient3d(&mut self, v: [u32; 4]) -> i8;
    fn insphere_sos(&mut self, v: [u32; 5]) -> i8;
    fn same(&self, a: u32, b: u32) -> bool;
    fn collinear(&self, a: u32, b: u32, c: u32) -> bool;
    fn counters(&self) -> Counters;
}

/// Input points only.
pub struct Plain<'a> {
    pub pts: &'a [P3],
    pub n: Counters,
}

impl Geom for Plain<'_> {
    #[inline]
    fn len(&self) -> usize {
        self.pts.len()
    }

    #[inline(always)]
    fn orient3d(&mut self, v: [u32; 4]) -> i8 {
        let p = |i: u32| &self.pts[i as usize];
        pr::orient3d(p(v[0]), p(v[1]), p(v[2]), p(v[3]), &mut self.n)
    }

    #[inline(always)]
    fn insphere_sos(&mut self, v: [u32; 5]) -> i8 {
        let p = |i: u32| &self.pts[i as usize];
        pr::insphere_sos([p(v[0]), p(v[1]), p(v[2]), p(v[3]), p(v[4])], v, &mut self.n)
    }

    fn same(&self, a: u32, b: u32) -> bool {
        pr::same_point(&self.pts[a as usize], &self.pts[b as usize])
    }

    fn collinear(&self, a: u32, b: u32, c: u32) -> bool {
        pr::collinear(&self.pts[a as usize], &self.pts[b as usize], &self.pts[c as usize])
    }

    fn counters(&self) -> Counters {
        self.n
    }
}

pub const GHOST: u32 = u32::MAX;
const FREE: u32 = u32::MAX - 1;

#[derive(Clone, Copy, Debug, Default)]
pub struct Stats {
    pub predicates: Counters,
    pub inserted: u64,
    pub duplicates: u64,
    pub walk_steps: u64,
    pub walk_fallbacks: u64,
    pub cavity_tets: u64,
}

#[derive(Debug)]
pub enum Error {
    Degenerate(&'static str),
    Domain(usize),
    TooMany,
    Order(&'static str),
    /// Input that the caller must fix (named by index).
    Input(String),
    Internal(String),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::Degenerate(s) => write!(f, "degenerate input: {s}"),
            Error::Domain(i) => write!(f, "point {i} has a coordinate that is not finite or outside \
                                             0 or [2^-120, 2^120] in magnitude"),
            Error::TooMany => write!(f, "too many points for 32-bit vertex indices"),
            Error::Order(s) => write!(f, "invalid insertion order: {s}"),
            Error::Input(s) => f.write_str(s),
            Error::Internal(s) => write!(f, "internal error: {s}"),
        }
    }
}

pub struct Output {
    /// Finite tetrahedra, positively oriented.
    pub tets: Vec<[u32; 4]>,
    /// For each input point, the vertex it duplicates, or itself.
    pub vertex_of: Vec<u32>,
    pub stats: Stats,
}

pub(crate) struct Mesh<G: Geom> {
    pub(crate) g: G,
    // a tetrahedron (finite or ghost) holding each vertex, for edge queries; kept only
    // when `track` is set (boundary recovery), as it costs time in plain insertion
    vt: Vec<u32>,
    track: bool,
    // per tetrahedron: 4 vertices, then 4 links (interleaved, so one cache line holds both)
    data: Vec<u32>,
    mark: Vec<u32>,
    free: Vec<u32>,
    epoch: u32,
    last: u32,
    rng: u64,
    stats: Stats,
    stack: Vec<u32>,
    // per vertex, the stamp of the last `star_union` that listed it
    vmark: Vec<u32>,
    // the second walk of `has_edge`
    stack_b: Vec<u32>,
    cavity: Vec<u32>,
    boundary: Vec<([u32; 4], u32, u32)>,
    // open-addressing table that pairs the new tetrahedra by cavity boundary edge;
    // `glue_stamp` marks the live entries of the current insertion
    glue: Vec<(u64, u32)>,
    glue_stamp: Vec<u32>,
}

enum Located {
    Tet(u32),
    Duplicate(u32),
}

pub fn check_input(pts: &[P3]) -> Result<(), Error> {
    if pts.len() >= (FREE - 1) as usize {
        return Err(Error::TooMany);
    }
    for (i, p) in pts.iter().enumerate() {
        if !p.iter().all(|x| x.is_finite() && pr::in_domain(*x)) {
            return Err(Error::Domain(i));
        }
    }
    Ok(())
}

/// Delaunay tetrahedralization of `pts`. `order`, when given, is the insertion order
/// (a permutation of all indices); otherwise BRIO with Hilbert rounds is used.
pub fn tetrahedralize(pts: &[P3], order: Option<&[u32]>) -> Result<Output, Error> {
    check_input(pts)?;
    let order: Vec<u32> = match order {
        Some(o) => {
            let mut seen = vec![false; pts.len()];
            if o.len() != pts.len() {
                return Err(Error::Order("length differs from the number of points"));
            }
            for &i in o {
                if i as usize >= pts.len() || seen[i as usize] {
                    return Err(Error::Order("not a permutation of the point indices"));
                }
                seen[i as usize] = true;
            }
            o.to_vec()
        }
        None => brio_order(pts),
    };
    // equal points: the lowest index is the vertex, the others are left out
    let mut vertex_of: Vec<u32> = (0..pts.len() as u32).collect();
    let mut by_point: Vec<u32> = vertex_of.clone();
    by_point.sort_unstable_by(|&i, &j| pr::lex_cmp(&pts[i as usize], &pts[j as usize]).then(i.cmp(&j)));
    for w in by_point.windows(2) {
        if pr::same_point(&pts[w[0] as usize], &pts[w[1] as usize]) {
            vertex_of[w[1] as usize] = vertex_of[w[0] as usize];
        }
    }
    let order: Vec<u32> = order.into_iter().filter(|&i| vertex_of[i as usize] == i).collect();
    let mut m = Mesh::build(Plain { pts, n: Counters::default() }, &order, false)?;
    m.stats.duplicates = (pts.len() - order.len()) as u64;
    let tets = m.tets();
    let mut stats = m.stats;
    stats.predicates = m.g.counters();
    Ok(Output { tets, vertex_of, stats })
}

impl<G: Geom> Mesh<G> {
    /// The tetrahedralization of the points of `order` (distinct, at least four
    /// affinely independent), inserted in that order.
    /// `track` keeps a vertex-to-tetrahedron map for [`Mesh::has_edge`].
    pub(crate) fn build(g: G, order: &[u32], track: bool) -> Result<Self, Error> {
        let mut m = Mesh::new(g);
        m.track = track;
        let first = m.start(order)?;
        for &i in order {
            if first.contains(&i) {
                continue;
            }
            if let Some(v) = m.insert(i)? {
                return Err(Error::Internal(format!("point {i} equals vertex {v} after deduplication")));
            }
        }
        m.stats.inserted += 4;
        Ok(m)
    }

    /// The finite tetrahedra, positively oriented.
    pub(crate) fn tets(&self) -> Vec<[u32; 4]> {
        let mut tets = Vec::with_capacity(self.data.len() / 8);
        for t in 0..self.data.len() / 8 {
            let v = &self.data[8 * t..8 * t + 4];
            if v[0] != FREE && v[3] != GHOST {
                tets.push([v[0], v[1], v[2], v[3]]);
            }
        }
        tets
    }

    pub(crate) fn stats(&self) -> Stats {
        let mut s = self.stats;
        s.predicates = self.g.counters();
        s
    }

    /// True when a and b (vertices of the mesh) are joined by an edge: walks over the
    /// tetrahedra around a and around b, a step of each in turn, until one meets the
    /// other vertex or ends (so it costs about the smaller star twice, wherever the
    /// caller starts).
    pub(crate) fn has_edge(&mut self, a: u32, b: u32) -> bool {
        debug_assert!(self.track, "has_edge needs a mesh built with track");
        let Some(&t0) = self.vt.get(a as usize) else { return false };
        if t0 == u32::MAX || !self.verts(t0).contains(&a) {
            return false;
        }
        let tb = self.vt.get(b as usize).copied().filter(|&t| t != u32::MAX && self.verts(t).contains(&b));
        let Some(tb) = tb else { return self.has_edge_from(a, b, t0) };
        self.epoch += 1;
        // a tetrahedron that both walks reach holds a and b: the first to take it answers
        let (seen_a, seen_b) = (2 * self.epoch, 2 * self.epoch + 1);
        self.stack.clear();
        self.stack_b.clear();
        self.stack.push(t0);
        self.mark[t0 as usize] = seen_a;
        self.stack_b.push(tb);
        self.mark[tb as usize] = seen_b;
        loop {
            if let Some(found) = self.walk_step(a, b, seen_a, false) {
                return found;
            }
            if let Some(found) = self.walk_step(b, a, seen_b, true) {
                return found;
            }
        }
    }

    /// One step of a walk around `x` looking for `y`: Some(true) when the tetrahedron
    /// taken holds y, Some(false) when the walk has ended, None to go on.
    fn walk_step(&mut self, x: u32, y: u32, seen: u32, second: bool) -> Option<bool> {
        let Some(t) = (if second { self.stack_b.pop() } else { self.stack.pop() }) else { return Some(false) };
        let v = self.verts(t);
        if v.contains(&y) {
            return Some(true);
        }
        for i in 0..4 {
            if v[i] == x {
                continue; // the face opposite x does not hold x
            }
            let nb = self.adj(4 * t + i as u32) >> 2;
            if self.mark[nb as usize] != seen {
                self.mark[nb as usize] = seen;
                if second { self.stack_b.push(nb) } else { self.stack.push(nb) }
            }
        }
        None
    }

    /// `has_edge` by a walk around a alone, from its tetrahedron t0.
    fn has_edge_from(&mut self, a: u32, b: u32, t0: u32) -> bool {
        self.epoch += 1;
        let seen = 2 * self.epoch;
        self.stack.clear();
        self.stack.push(t0);
        self.mark[t0 as usize] = seen;
        while let Some(t) = self.stack.pop() {
            let v = self.verts(t);
            if v.contains(&b) {
                return true;
            }
            for i in 0..4 {
                if v[i] == a {
                    continue; // the face opposite a does not hold a
                }
                let nb = self.adj(4 * t + i as u32) >> 2;
                if self.mark[nb as usize] != seen {
                    self.mark[nb as usize] = seen;
                    self.stack.push(nb);
                }
            }
        }
        false
    }

    /// The vertices joined to a by an edge (no ghost), sorted: the same walk over the
    /// tetrahedra around a as [`Mesh::has_edge`].
    pub(crate) fn neighbours(&mut self, a: u32) -> Vec<u32> {
        debug_assert!(self.track, "neighbours needs a mesh built with track");
        let mut out = Vec::new();
        let Some(&t0) = self.vt.get(a as usize) else { return out };
        if t0 == u32::MAX || !self.verts(t0).contains(&a) {
            return out;
        }
        self.epoch += 1;
        let seen = 2 * self.epoch;
        self.stack.clear();
        self.stack.push(t0);
        self.mark[t0 as usize] = seen;
        while let Some(t) = self.stack.pop() {
            let v = self.verts(t);
            for &w in &v {
                if w != a && w != GHOST {
                    out.push(w);
                }
            }
            for i in 0..4 {
                if v[i] == a {
                    continue;
                }
                let nb = self.adj(4 * t + i as u32) >> 2;
                if self.mark[nb as usize] != seen {
                    self.mark[nb as usize] = seen;
                    self.stack.push(nb);
                }
            }
        }
        out.sort_unstable();
        out.dedup();
        out
    }

    /// The vertices adjacent to any of `ends`, each once and in no particular order: the
    /// union of their `neighbours` (an end adjacent to another included) without the
    /// sorting.
    pub(crate) fn star_union(&mut self, ends: &[u32]) -> Vec<u32> {
        self.star_union_within(ends, usize::MAX).expect("no cap")
    }

    /// `star_union`, or None as soon as it would list more than `cap` vertices (the
    /// walk stops there, so a big star costs about `cap`).
    pub(crate) fn star_union_within(&mut self, ends: &[u32], cap: usize) -> Option<Vec<u32>> {
        debug_assert!(self.track, "star_union needs a mesh built with track");
        let mut out = Vec::new();
        if self.vmark.len() < self.g.len() {
            self.vmark.resize(self.g.len(), 0);
        }
        self.epoch += 1;
        let listed = self.epoch;
        for &a in ends {
            let Some(&t0) = self.vt.get(a as usize) else { continue };
            if t0 == u32::MAX || !self.verts(t0).contains(&a) {
                continue;
            }
            // a fresh tetrahedron stamp for each star
            self.epoch += 1;
            let seen = 2 * self.epoch;
            self.stack.clear();
            self.stack.push(t0);
            self.mark[t0 as usize] = seen;
            while let Some(t) = self.stack.pop() {
                let v = self.verts(t);
                for &w in &v {
                    if w != a && w != GHOST && self.vmark[w as usize] != listed {
                        self.vmark[w as usize] = listed;
                        out.push(w);
                        if out.len() > cap {
                            return None;
                        }
                    }
                }
                for i in 0..4 {
                    if v[i] == a {
                        continue;
                    }
                    let nb = self.adj(4 * t + i as u32) >> 2;
                    if self.mark[nb as usize] != seen {
                        self.mark[nb as usize] = seen;
                        self.stack.push(nb);
                    }
                }
            }
        }
        Some(out)
    }

    /// The neighbours of `q` just after `insert(q)` made its star (unsorted, no
    /// duplicates): the vertices of the cavity's boundary faces, which are the new
    /// tetrahedra less q. The set `star_union(&[q])` gives, without walking the star.
    pub(crate) fn inserted_neighbours(&mut self, q: u32) -> Vec<u32> {
        if self.vmark.len() < self.g.len() {
            self.vmark.resize(self.g.len(), 0);
        }
        self.epoch += 1;
        let listed = self.epoch;
        let mut out = Vec::new();
        for k in 0..self.boundary.len() {
            let (v, _, _) = self.boundary[k];
            debug_assert!(v.contains(&q));
            for w in v {
                if w != q && w != GHOST && self.vmark[w as usize] != listed {
                    self.vmark[w as usize] = listed;
                    out.push(w);
                }
            }
        }
        out
    }

    fn new(g: G) -> Self {
        let cap = 7 * g.len() + 16;
        Mesh {
            vt: Vec::new(),
            track: false,
            g,
            data: Vec::with_capacity(8 * cap),
            mark: Vec::with_capacity(cap),
            free: Vec::new(),
            epoch: 0,
            last: 0,
            rng: 0x9E37_79B9_7F4A_7C15,
            stats: Stats::default(),
            stack: Vec::new(),
            vmark: Vec::new(),
            stack_b: Vec::new(),
            cavity: Vec::new(),
            boundary: Vec::new(),
            glue: Vec::new(),
            glue_stamp: Vec::new(),
        }
    }

    fn alloc(&mut self, v: [u32; 4]) -> u32 {
        let t = if let Some(t) = self.free.pop() {
            self.data[8 * t as usize..8 * t as usize + 4].copy_from_slice(&v);
            t
        } else {
            let t = (self.data.len() / 8) as u32;
            self.data.extend_from_slice(&v);
            self.data.extend_from_slice(&[u32::MAX; 4]);
            self.mark.push(0);
            t
        };
        // every vertex of a cavity lies on its boundary, so each one is in a new
        // tetrahedron: the map stays valid after every insertion
        if !self.track {
            return t;
        }
        for &x in &v {
            if x != GHOST {
                if x as usize >= self.vt.len() {
                    self.vt.resize(x as usize + 1, u32::MAX);
                }
                self.vt[x as usize] = t;
            }
        }
        t
    }

    #[inline(always)]
    fn adj(&self, link: u32) -> u32 {
        self.data[(8 * (link >> 2) + 4 + (link & 3)) as usize]
    }

    #[inline(always)]
    fn set_adj(&mut self, link: u32, to: u32) {
        self.data[(8 * (link >> 2) + 4 + (link & 3)) as usize] = to;
    }

    #[inline]
    fn verts(&self, t: u32) -> [u32; 4] {
        let i = 8 * t as usize;
        [self.data[i], self.data[i + 1], self.data[i + 2], self.data[i + 3]]
    }

    #[inline]
    fn next_rand(&mut self) -> u64 {
        // xorshift64*: a fixed sequence, so runs are reproducible
        self.rng ^= self.rng >> 12;
        self.rng ^= self.rng << 25;
        self.rng ^= self.rng >> 27;
        self.rng.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    /// First tetrahedron from the first affinely independent points of `order`.
    fn start(&mut self, order: &[u32]) -> Result<[u32; 4], Error> {
        let a = *order.first().ok_or(Error::Degenerate("fewer than 4 points"))?;
        let b = *order.iter().find(|&&i| !self.g.same(i, a))
            .ok_or(Error::Degenerate("all points coincide"))?;
        let c = *order.iter().find(|&&i| !self.g.collinear(a, b, i))
            .ok_or(Error::Degenerate("all points are collinear"))?;
        let d = *order.iter().find(|&&i| self.g.orient3d([a, b, c, i]) != 0)
            .ok_or(Error::Degenerate("all points are coplanar"))?;
        let (c, d) = if self.g.orient3d([a, b, c, d]) > 0 { (c, d) } else { (d, c) };

        let v = [a, b, c, d];
        let t0 = self.alloc(v);
        let mut ghosts = [0u32; 4];
        for (i, g) in ghosts.iter_mut().enumerate() {
            let gv = if i == 3 {
                [v[1], v[0], v[2], GHOST]
            } else {
                let mut w = v;
                w[i] = v[3];
                w[3] = GHOST;
                w
            };
            *g = self.alloc(gv);
            self.set_adj(4 * t0 + i as u32, 4 * *g + 3);
            self.set_adj(4 * *g + 3, 4 * t0 + i as u32);
        }
        // glue the ghosts to each other by their faces through GHOST
        let mut faces: Vec<([u32; 3], u32)> = Vec::new();
        for &g in &ghosts {
            let w = self.verts(g);
            for j in 0..3 {
                let mut f = [0u32; 3];
                let mut k = 0;
                for (s, &x) in w.iter().enumerate() {
                    if s != j {
                        f[k] = x;
                        k += 1;
                    }
                }
                f.sort_unstable();
                faces.push((f, 4 * g + j as u32));
            }
        }
        faces.sort_unstable();
        for pair in faces.chunks(2) {
            if pair.len() != 2 || pair[0].0 != pair[1].0 {
                return Err(Error::Internal("initial ghosts do not pair up".into()));
            }
            self.set_adj(pair[0].1, pair[1].1);
            self.set_adj(pair[1].1, pair[0].1);
        }
        self.last = t0;
        Ok(v)
    }

    /// True when tetrahedron t conflicts with point index q.
    #[inline]
    fn conflict(&mut self, t: u32, q: u32) -> bool {
        let v = self.verts(t);
        if v[3] == GHOST {
            let o = self.g.orient3d([v[0], v[1], v[2], q]);
            if o != 0 {
                return o > 0;
            }
            // on the hull plane: the half-space is the limit of the sphere of the finite
            // tetrahedron across the face
            let nb = self.adj(4 * t + 3) >> 2;
            return self.conflict(nb, q);
        }
        self.g.insphere_sos([v[0], v[1], v[2], v[3], q]) > 0
    }

    /// Starts the next point location at a tetrahedron of vertex v, when the mesh tracks
    /// one: a walk from near the point is shorter, and where it starts changes no result.
    pub(crate) fn start_near(&mut self, v: u32) {
        if let Some(&t) = self.vt.get(v as usize) {
            if t != u32::MAX && self.verts(t).contains(&v) {
                // a ghost tetrahedron would read as outside the hull: take the finite one
                // across its hull face, which holds v too
                self.last = if self.verts(t)[3] == GHOST { self.adj(4 * t + 3) >> 2 } else { t };
            }
        }
    }

    fn locate(&mut self, q: u32) -> Result<Located, Error> {
        let mut t = self.last;
        let limit = self.data.len() / 8 + 16;
        let mut steps = 0usize;
        'walk: loop {
            let v = self.verts(t);
            if v[3] == GHOST {
                return Ok(Located::Tet(t));
            }
            let r = (self.next_rand() & 3) as usize;
            for k in 0..4 {
                let i = (r + k) & 3;
                let mut w = v;
                w[i] = q;
                if self.g.orient3d(w) < 0 {
                    t = self.adj(4 * t + i as u32) >> 2;
                    steps += 1;
                    self.stats.walk_steps += 1;
                    if steps > limit {
                        break 'walk;
                    }
                    continue 'walk;
                }
            }
            return Ok(Located::Tet(t));
        }
        // a visibility walk cannot cycle in a Delaunay triangulation; scan as a guard
        self.stats.walk_fallbacks += 1;
        let mut outside = None;
        for t in 0..(self.data.len() / 8) as u32 {
            let v = self.verts(t);
            if v[0] == FREE {
                continue;
            }
            if v[3] == GHOST {
                if outside.is_none() && self.g.orient3d([v[0], v[1], v[2], q]) > 0 {
                    outside = Some(t);
                }
                continue;
            }
            if let Some(&x) = v.iter().find(|&&x| self.g.same(x, q)) {
                return Ok(Located::Duplicate(x));
            }
            let inside = (0..4).all(|i| {
                let mut w = v;
                w[i] = q;
                self.g.orient3d(w) >= 0
            });
            if inside {
                return Ok(Located::Tet(t));
            }
        }
        outside.map(Located::Tet).ok_or_else(|| Error::Internal(format!("point {q} not located")))
    }

    /// Inserts point q; returns the vertex it duplicates, if any.
    pub(crate) fn insert(&mut self, q: u32) -> Result<Option<u32>, Error> {
        let t0 = match self.locate(q)? {
            Located::Duplicate(v) => return Ok(Some(v)),
            Located::Tet(t) => t,
        };
        self.epoch += 1;
        let (inside, outside) = (2 * self.epoch, 2 * self.epoch + 1);
        if !self.conflict(t0, q) {
            return Err(Error::Internal(format!("point {q}: the located tetrahedron is not in conflict")));
        }
        self.stack.clear();
        self.cavity.clear();
        self.boundary.clear();
        self.mark[t0 as usize] = inside;
        self.stack.push(t0);
        while let Some(c) = self.stack.pop() {
            self.cavity.push(c);
            for i in 0..4u32 {
                let link = self.adj(4 * c + i);
                let nb = link >> 2;
                let m = self.mark[nb as usize];
                if m == inside {
                    continue;
                }
                if m != outside {
                    if self.conflict(nb, q) {
                        self.mark[nb as usize] = inside;
                        self.stack.push(nb);
                        continue;
                    }
                    self.mark[nb as usize] = outside;
                }
                let mut v = self.verts(c);
                v[i as usize] = q;
                self.boundary.push((v, i, link));
            }
        }
        self.stats.cavity_tets += self.cavity.len() as u64;
        for k in 0..self.cavity.len() {
            let c = self.cavity[k];
            self.data[8 * c as usize] = FREE;
            self.free.push(c);
        }
        let want = (4 * self.boundary.len()).next_power_of_two().max(64);
        if self.glue.len() < want {
            self.glue = vec![(0, 0); want];
            self.glue_stamp = vec![0; want];
        }
        let mask = self.glue.len() - 1;
        let stamp = self.epoch;
        let mut finite = None;
        let mut pending = 0usize;
        for k in 0..self.boundary.len() {
            let (v, i, link) = self.boundary[k];
            let t = self.alloc(v);
            self.set_adj(4 * t + i, link);
            self.set_adj(link, 4 * t + i);
            for j in 0..4u32 {
                if j == i {
                    continue;
                }
                // the face opposite slot j holds q and the two vertices outside slots i, j
                let mut e = [0u32; 2];
                let mut m = 0;
                for s in 0..4u32 {
                    if s != i && s != j {
                        e[m] = v[s as usize];
                        m += 1;
                    }
                }
                let key = ((e[0].min(e[1]) as u64) << 32) | e[0].max(e[1]) as u64;
                let here = 4 * t + j;
                let mut h = (key.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 40) as usize & mask;
                loop {
                    if self.glue_stamp[h] != stamp {
                        self.glue_stamp[h] = stamp;
                        self.glue[h] = (key, here);
                        pending += 1;
                        break;
                    }
                    if self.glue[h].0 == key && self.glue[h].1 != u32::MAX {
                        let there = self.glue[h].1;
                        self.set_adj(here, there);
                        self.set_adj(there, here);
                        self.glue[h].1 = u32::MAX; // paired; the slot stays occupied for probing
                        pending -= 1;
                        break;
                    }
                    h = (h + 1) & mask;
                }
            }
            if v[3] != GHOST {
                finite = Some(t);
            }
        }
        if pending != 0 {
            return Err(Error::Internal(format!("point {q}: the cavity boundary is not a closed surface")));
        }
        self.last = finite.ok_or_else(|| Error::Internal(format!("point {q}: no finite tetrahedron created")))?;
        self.stats.inserted += 1;
        Ok(None)
    }
}

// ---------------------------------------------------------------- insertion order

fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

/// 3D Hilbert key of coordinates on `bits` bits per axis (Skilling 2004).
pub fn hilbert3(mut x: [u32; 3], bits: u32) -> u64 {
    let m = 1u32 << (bits - 1);
    let mut q = m;
    while q > 1 {
        let p = q - 1;
        for i in 0..3 {
            if x[i] & q != 0 {
                x[0] ^= p;
            } else {
                let t = (x[0] ^ x[i]) & p;
                x[0] ^= t;
                x[i] ^= t;
            }
        }
        q >>= 1;
    }
    for i in 1..3 {
        x[i] ^= x[i - 1];
    }
    let mut t = 0;
    q = m;
    while q > 1 {
        if x[2] & q != 0 {
            t ^= q - 1;
        }
        q >>= 1;
    }
    for xi in x.iter_mut() {
        *xi ^= t;
    }
    let mut key = 0u64;
    for b in (0..bits).rev() {
        for xi in x {
            key = (key << 1) | ((xi >> b) & 1) as u64;
        }
    }
    key
}

/// Biased randomized insertion order: point i joins round r with probability 2^-(r+1)
/// from a hash of i; rounds are inserted from the sparsest to the last half, each in
/// Hilbert order.
pub fn brio_order(pts: &[P3]) -> Vec<u32> {
    const BITS: u32 = 21;
    let n = pts.len();
    let rounds = (usize::BITS - n.max(2).leading_zeros()).max(1);
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in pts {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let scale: Vec<f64> = (0..3)
        .map(|k| if hi[k] > lo[k] { ((1u32 << BITS) - 1) as f64 / (hi[k] - lo[k]) } else { 0.0 })
        .collect();
    let mut keys: Vec<(u32, u64, u32)> = pts
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let r = splitmix64(i as u64 ^ 0x6D65_7368_6C6F_6F6D).trailing_zeros().min(rounds - 1);
            let mut c = [0u32; 3];
            for k in 0..3 {
                c[k] = (((p[k] - lo[k]) * scale[k]) as u32).min((1u32 << BITS) - 1);
            }
            (rounds - 1 - r, hilbert3(c, BITS), i as u32)
        })
        .collect();
    keys.sort_unstable();
    keys.into_iter().map(|k| k.2).collect()
}

// ---------------------------------------------------------------- verification

#[derive(Clone, Copy, Debug, Default)]
pub struct Report {
    pub vertices: usize,
    pub edges: usize,
    pub faces: usize,
    pub tets: usize,
    pub hull_faces: usize,
    pub interior_faces: usize,
    pub predicates: Counters,
}

/// Checks that `tets` is the Delaunay tetrahedralization of the distinct points of
/// `pts` under the index-ordered perturbation, from the arrays alone: every
/// tetrahedron positive (exact); every face in one or two tetrahedra lying on its two
/// sides; every interior face locally Delaunay; every hull edge locally convex (on a
/// flat hull, locally Delaunay in the plane through the ghost rule); Euler
/// characteristic 1; every distinct point a vertex.
pub fn verify(pts: &[P3], tets: &[[u32; 4]]) -> Result<Report, String> {
    check_input(pts).map_err(|e| e.to_string())?;
    let mut distinct: Vec<&P3> = pts.iter().collect();
    distinct.sort_unstable_by(|a, b| pr::lex_cmp(a, b));
    distinct.dedup_by(|a, b| pr::same_point(a, b));
    verify_with(&mut Plain { pts, n: Counters::default() }, distinct.len(), tets)
}

/// [`verify`] for any geometry: `vertices` is the number of distinct points, all of
/// which must be vertices.
pub fn verify_with<G: Geom>(g: &mut G, vertices: usize, tets: &[[u32; 4]]) -> Result<Report, String> {
    for (t, v) in tets.iter().enumerate() {
        if v.iter().any(|&x| x as usize >= g.len()) {
            return Err(format!("tetrahedron {t} has a vertex index out of range"));
        }
        if g.orient3d(*v) <= 0 {
            return Err(format!("tetrahedron {t} is not positively oriented"));
        }
    }
    // faces: sorted vertex triple, tetrahedron, slot
    let mut faces: Vec<([u32; 3], u32, u8)> = Vec::with_capacity(4 * tets.len());
    for (t, v) in tets.iter().enumerate() {
        for i in 0..4 {
            let mut f = [0u32; 3];
            let mut k = 0;
            for (s, &x) in v.iter().enumerate() {
                if s != i {
                    f[k] = x;
                    k += 1;
                }
            }
            f.sort_unstable();
            faces.push((f, t as u32, i as u8));
        }
    }
    faces.sort_unstable();
    let mut report = Report { tets: tets.len(), ..Report::default() };
    // hull faces wound outward, with their tetrahedron
    let mut hull: Vec<([u32; 3], u32)> = Vec::new();
    let mut k = 0;
    while k < faces.len() {
        let mut j = k + 1;
        while j < faces.len() && faces[j].0 == faces[k].0 {
            j += 1;
        }
        report.faces += 1;
        match j - k {
            1 => {
                let (_, t, i) = faces[k];
                let v = tets[t as usize];
                let f = if i == 3 {
                    [v[1], v[0], v[2]]
                } else {
                    let mut w = v;
                    w[i as usize] = v[3];
                    [w[0], w[1], w[2]]
                };
                hull.push((f, t));
            }
            2 => {
                report.interior_faces += 1;
                let (_, t1, i1) = faces[k];
                let (_, t2, i2) = faces[k + 1];
                let v1 = tets[t1 as usize];
                let e = tets[t2 as usize][i2 as usize];
                let mut w = v1;
                w[i1 as usize] = e;
                if g.orient3d(w) >= 0 {
                    return Err(format!("tetrahedra {t1} and {t2} overlap across a shared face"));
                }
                let s = g.insphere_sos([v1[0], v1[1], v1[2], v1[3], e]);
                if s >= 0 {
                    return Err(format!("face between tetrahedra {t1} and {t2} is not locally Delaunay"));
                }
            }
            _ => return Err(format!("face {:?} is shared by {} tetrahedra", faces[k].0, j - k)),
        }
        k = j;
    }
    report.hull_faces = hull.len();
    // hull edges: each directed edge once, paired with its reverse
    let mut dir: Vec<((u32, u32), u32)> = Vec::with_capacity(3 * hull.len());
    for (h, (f, _)) in hull.iter().enumerate() {
        for e in 0..3 {
            dir.push(((f[e], f[(e + 1) % 3]), h as u32));
        }
    }
    dir.sort_unstable();
    for w in dir.windows(2) {
        if w[0].0 == w[1].0 {
            return Err(format!("hull edge {:?} is used twice in the same direction", w[0].0));
        }
    }
    for &((a, b), h) in &dir {
        let other = match dir.binary_search_by(|x| x.0.cmp(&(b, a))) {
            Ok(i) => dir[i].1,
            Err(_) => return Err(format!("hull edge ({a}, {b}) has no opposite hull face")),
        };
        let (f, t) = hull[h as usize];
        let opposite = hull[other as usize].0;
        let e = *opposite.iter().find(|&&x| x != a && x != b).unwrap();
        let o = g.orient3d([f[0], f[1], f[2], e]);
        let convex = if o != 0 {
            o < 0
        } else {
            let v = tets[t as usize];
            g.insphere_sos([v[0], v[1], v[2], v[3], e]) < 0
        };
        if !convex {
            return Err(format!("hull edge ({a}, {b}) is not locally convex"));
        }
    }
    let mut edges: Vec<(u32, u32)> = Vec::with_capacity(6 * tets.len());
    for v in tets {
        for i in 0..4 {
            for j in i + 1..4 {
                edges.push((v[i].min(v[j]), v[i].max(v[j])));
            }
        }
    }
    edges.sort_unstable();
    edges.dedup();
    report.edges = edges.len();
    let mut verts: Vec<u32> = tets.iter().flatten().copied().collect();
    verts.sort_unstable();
    verts.dedup();
    report.vertices = verts.len();
    let euler = report.vertices as i64 - report.edges as i64 + report.faces as i64 - report.tets as i64;
    if euler != 1 {
        return Err(format!("Euler characteristic {euler}, expected 1"));
    }
    if vertices != report.vertices {
        return Err(format!("{vertices} distinct points but {} vertices", report.vertices));
    }
    report.predicates = g.counters();
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lcg(seed: &mut u64) -> f64 {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (*seed >> 11) as f64 / (1u64 << 53) as f64
    }

    fn canonical(t: &[[u32; 4]]) -> Vec<[u32; 4]> {
        let mut c: Vec<[u32; 4]> = t.iter().map(|v| {
            let mut s = *v;
            s.sort_unstable();
            s
        }).collect();
        c.sort_unstable();
        c
    }

    #[test]
    fn random_points_give_a_verified_triangulation() {
        let mut s = 7u64;
        let pts: Vec<P3> = (0..2000).map(|_| [lcg(&mut s), lcg(&mut s), lcg(&mut s)]).collect();
        let out = tetrahedralize(&pts, None).unwrap();
        verify(&pts, &out.tets).unwrap();
        assert_eq!(out.stats.inserted, 2000);
    }

    /// `star_union` lists, unsorted, the sorted and deduplicated union of `neighbours`.
    #[test]
    fn star_union_is_the_union_of_neighbours() {
        let mut s = 11u64;
        let pts: Vec<P3> = (0..600).map(|_| [lcg(&mut s), lcg(&mut s), lcg(&mut s)]).collect();
        let order = brio_order(&pts);
        let mut m = Mesh::build(Plain { pts: &pts, n: Counters::default() }, &order, true).unwrap();
        for k in 0..300u32 {
            let ends: Vec<u32> = match k % 3 { 0 => vec![k], 1 => vec![k, k + 1], _ => vec![k, (k * 7) % 600, k + 2] };
            let mut want: Vec<u32> = ends.iter().flat_map(|&a| m.neighbours(a)).collect();
            want.sort_unstable();
            want.dedup();
            let got = m.star_union(&ends);
            let mut sorted = got.clone();
            sorted.sort_unstable();
            sorted.dedup();
            assert_eq!(sorted.len(), got.len(), "a vertex listed twice");
            assert_eq!(sorted, want, "ends {ends:?}");
        }
    }

    /// After each insertion, `inserted_neighbours` is the set `star_union` gives.
    #[test]
    fn inserted_neighbours_are_the_new_star() {
        let mut s = 5u64;
        let pts: Vec<P3> = (0..600).map(|_| [lcg(&mut s), lcg(&mut s), lcg(&mut s)]).collect();
        let order = brio_order(&pts);
        let mut m = Mesh::build(Plain { pts: &pts, n: Counters::default() }, &order[..200], true).unwrap();
        for &q in &order[200..] {
            assert_eq!(m.insert(q).unwrap(), None);
            let mut a = m.inserted_neighbours(q);
            let n = a.len();
            a.sort_unstable();
            a.dedup();
            assert_eq!(a.len(), n, "a vertex listed twice");
            let mut b = m.star_union(&[q]);
            b.sort_unstable();
            assert_eq!(a, b, "point {q}");
        }
    }

    #[test]
    fn lattice_is_order_independent() {
        let mut pts = Vec::new();
        for i in 0..6 {
            for j in 0..6 {
                for k in 0..6 {
                    pts.push([i as f64 * 0.1, j as f64 * 0.1, k as f64 * 0.1]);
                }
            }
        }
        let a = tetrahedralize(&pts, None).unwrap();
        verify(&pts, &a.tets).unwrap();
        let rev: Vec<u32> = (0..pts.len() as u32).rev().collect();
        let b = tetrahedralize(&pts, Some(&rev)).unwrap();
        assert_eq!(canonical(&a.tets), canonical(&b.tets));
        // a 5^3 cube of unit cells: volume 0.125 split into tetrahedra
        let vol: f64 = a.tets.iter().map(|v| {
            let p = |i: usize| pts[v[i] as usize];
            let (u, w, z) = (sub(p(1), p(0)), sub(p(2), p(0)), sub(p(3), p(0)));
            (u[0] * (w[1] * z[2] - w[2] * z[1]) + u[1] * (w[2] * z[0] - w[0] * z[2]) + u[2] * (w[0] * z[1] - w[1] * z[0])) / 6.0
        }).sum();
        assert!((vol - 0.125).abs() < 1e-12);
    }

    fn sub(a: P3, b: P3) -> P3 {
        [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
    }

    #[test]
    fn duplicates_and_degenerate_inputs() {
        let mut pts = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]];
        let out = tetrahedralize(&pts, None).unwrap();
        assert_eq!(out.tets.len(), 1);
        assert_eq!(out.vertex_of[4], 1);
        verify(&pts, &out.tets).unwrap();
        pts[3] = [1.0, 1.0, 0.0];
        assert!(matches!(tetrahedralize(&pts, None), Err(Error::Degenerate(_))));
    }

    #[test]
    fn hilbert_keys_are_a_bijection_on_a_small_grid() {
        let mut keys: Vec<u64> = Vec::new();
        for i in 0..8 {
            for j in 0..8 {
                for k in 0..8 {
                    keys.push(hilbert3([i, j, k], 3));
                }
            }
        }
        keys.sort_unstable();
        assert_eq!(keys, (0..512).collect::<Vec<u64>>());
    }
}
