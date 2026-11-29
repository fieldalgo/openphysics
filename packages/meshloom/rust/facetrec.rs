// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0

//! Facet recovery by cavity gift-wrapping, and the CDT verifier (M4 stage 4b of the
//! pre-registered 3D plan; design note section 4).
//!
//! After segment recovery every subfacet's edges on segments are edges of the
//! tetrahedralization, but a subfacet itself may not be a face. For each connected
//! region R of missing subfacets of one facet (plane P):
//! 1. **Cavity.** The tetrahedra whose interiors meet the interior of R are removed.
//!    The boundary of R consists of edges of the tetrahedralization (segment pieces
//!    and edges of subfacets that are faces), so no edge or vertex lies inside a
//!    cross-section: a tetrahedron crosses R exactly when a crossing point of one of
//!    its edges lies in a subfacet of R. A face lying in P inside R that is not a
//!    subfacet removes both its tetrahedra too.
//! 2. **Fill.** R splits the cavity into an upper and a lower half. Each half is
//!    filled by gift-wrapping from its boundary: the cavity faces on its side, the
//!    subfacets of R facing it and the constraint faces inside it (both sides). For
//!    a front face the new apex is, among the cavity vertices on that side that see
//!    it, the one whose sphere through the face holds no other (exact insphere with
//!    the index-ordered perturbation), so both halves make the same choices whatever
//!    the order of the front. A candidate whose tetrahedron would cross the front,
//!    hold a cavity vertex, or put a face into P that is not a subfacet is skipped.
//! 3. **Enlargement.** A cavity face between a new and a kept tetrahedron that is not
//!    a constraint and not locally Delaunay takes the kept tetrahedron into the
//!    cavity when that tetrahedron lies on one side of P, and the region is filled
//!    again. A face whose kept tetrahedron crosses P is counted as blocked (the
//!    Si–Gärtner gap) and left to the verifier.
//!
//! Every test is an exact orient3d or insphere over input and S points (`MixedPoints`).
//! The verifier checks the result from the arrays: positive tetrahedra, faces shared
//! by at most two on opposite sides, the hull unchanged, every vertex used, every
//! subfacet a face, every sub-segment piece an edge, and every interior face that is
//! not a subfacet locally Delaunay (the constrained Delaunay characterisation).

// the standard tables with the fast hasher (no result depends on their order)
use crate::facet::{FxMap as HashMap, FxSet as HashSet};

use crate::delaunay::Geom;
use crate::mixed::{MixedCounters, MixedPoints};
use crate::predicates::P3;

pub(crate) const NONE: u32 = u32::MAX;
/// For each vertex slot i of a positive tetrahedron, its opposite face oriented so
/// that the tetrahedron lies on the positive side.
pub(crate) const INWARD: [[usize; 3]; 4] = [[1, 3, 2], [0, 2, 3], [0, 3, 1], [0, 1, 2]];

#[derive(Debug, Clone, Copy, Default)]
pub struct FacetStats {
    /// missing regions filled (one per connected set of missing subfacets of a facet)
    pub regions: u32,
    pub removed: u32,
    pub created: u32,
    /// kept tetrahedra taken into a cavity across a face that was not locally Delaunay
    pub enlargements: u32,
    /// such faces whose kept tetrahedron crosses the facet plane (not enlarged)
    pub blocked: u32,
    /// gift-wrap apex choices
    pub apexes: u64,
    pub largest_cavity: u32,
    /// cavity sides filled by the Delaunay fast path, and by gift-wrapping
    pub fast: u32,
    pub wrapped: u32,
}

pub(crate) fn key(f: [u32; 3]) -> [u32; 3] {
    let mut k = f;
    k.sort_unstable();
    k
}

fn rotate_min(f: [u32; 3]) -> [u32; 3] {
    let i = (0..3).min_by_key(|&i| f[i]).unwrap();
    [f[i], f[(i + 1) % 3], f[(i + 2) % 3]]
}

pub(crate) fn face(t: &[u32; 4], i: usize) -> [u32; 3] {
    INWARD[i].map(|j| t[j])
}

/// A fast hasher for small integer keys (vertex indices): the tables of the mesh complex
/// hold millions of entries, where SipHash costs as much as the lookups. No output depends
/// on a table's iteration order (the default hasher already varies it between processes).
#[derive(Clone, Copy, Default)]
pub(crate) struct FastKey;

impl std::hash::BuildHasher for FastKey {
    type Hasher = FastHasher;
    fn build_hasher(&self) -> FastHasher {
        FastHasher(0)
    }
}

pub(crate) struct FastHasher(u64);

impl std::hash::Hasher for FastHasher {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.write_u64(b as u64);
        }
    }
    fn write_u32(&mut self, x: u32) {
        self.write_u64(x as u64);
    }
    fn write_u64(&mut self, x: u64) {
        self.0 = (self.0.rotate_left(5) ^ x).wrapping_mul(0x51_7c_c1_b7_27_22_0a_95);
    }
    fn write_usize(&mut self, x: usize) {
        self.write_u64(x as u64);
    }
}

/// A tetrahedralization that changes by removing and adding tetrahedra. Each tetrahedron
/// keeps the tetrahedron across each of its faces (`nbr[t][i]`, across `face(tets[t], i)`,
/// or NONE on the hull), and each vertex keeps its live tetrahedra (`star`). A face is found
/// from the star of one of its vertices, so the complex needs no table keyed by face. At
/// most two live tetrahedra share a face: every caller removes a cavity before it fills it.
pub(crate) struct Complex {
    pub(crate) tets: Vec<[u32; 4]>,
    pub(crate) alive: Vec<bool>,
    nbr: Vec<[u32; 4]>,
    pub(crate) star: Vec<Vec<u32>>,
}

/// The slot of tetrahedron v whose opposite face has the (sorted) vertices k, if any.
fn slot(v: &[u32; 4], k: &[u32; 3]) -> Option<usize> {
    let mut miss = None;
    for (i, x) in v.iter().enumerate() {
        if !k.contains(x) {
            if miss.is_some() {
                return None;
            }
            miss = Some(i);
        }
    }
    miss
}

impl Complex {
    pub(crate) fn new(n: usize, tets: &[[u32; 4]]) -> Complex {
        Complex::with_faces(n, tets, &crate::facetable::sorted(tets))
    }

    /// `new` with the faces of `tets` already sorted (`facetable::sorted(tets)`).
    pub(crate) fn with_faces(n: usize, tets: &[[u32; 4]], sorted: &[u128]) -> Complex {
        let mut c = Complex { tets: Vec::new(), alive: Vec::new(), nbr: Vec::new(), star: vec![Vec::new(); n] };
        // the neighbours from one sort of the faces (slot i is the face opposite vertex i,
        // as in `face`); a face in more than two tetrahedra is linked one by one, as `add` does
        let Some(nbr) = crate::facetable::neighbours(tets, sorted) else {
            for t in tets {
                c.add(*t);
            }
            return c;
        };
        c.tets = tets.to_vec();
        c.alive = vec![true; tets.len()];
        c.nbr = nbr.chunks_exact(4).map(|s| [s[0], s[1], s[2], s[3]]).collect();
        for (id, v) in tets.iter().enumerate() {
            for &x in v {
                c.star[x as usize].push(id as u32);
            }
        }
        c
    }

    /// A live tetrahedron on face k (sorted) and its slot, other than `skip`.
    fn on_face(&self, k: &[u32; 3], skip: u32) -> Option<(u32, usize)> {
        let v = *k.iter().min_by_key(|&&x| self.star[x as usize].len()).unwrap();
        self.star[v as usize].iter().filter(|&&t| t != skip)
            .find_map(|&t| slot(&self.tets[t as usize], k).map(|i| (t, i)))
    }

    pub(crate) fn add(&mut self, v: [u32; 4]) -> u32 {
        let id = self.tets.len() as u32;
        self.tets.push(v);
        self.alive.push(true);
        self.nbr.push([NONE; 4]);
        for i in 0..4 {
            let k = key(face(&v, i));
            if let Some((u, j)) = self.on_face(&k, id) {
                debug_assert!(self.nbr[u as usize][j] == NONE, "a third tetrahedron on face {k:?}");
                self.nbr[u as usize][j] = id;
                self.nbr[id as usize][i] = u;
            }
            self.star[v[i] as usize].push(id);
        }
        id
    }

    pub(crate) fn remove(&mut self, t: u32) {
        self.alive[t as usize] = false;
        let v = self.tets[t as usize];
        for i in 0..4 {
            let u = std::mem::replace(&mut self.nbr[t as usize][i], NONE);
            if u != NONE {
                let j = slot(&self.tets[u as usize], &key(face(&v, i))).unwrap();
                self.nbr[u as usize][j] = NONE;
            }
        }
        for x in v {
            let alive = &self.alive;
            self.star[x as usize].retain(|&s| alive[s as usize]);
        }
    }

    /// The live tetrahedra on face k (sorted): the lower id first, NONE second when the
    /// face is on the hull; None when no live tetrahedron has the face.
    pub(crate) fn face_tets(&self, k: &[u32; 3]) -> Option<[u32; 2]> {
        let (t, i) = self.on_face(k, NONE)?;
        let u = self.nbr[t as usize][i];
        Some(if u == NONE { [t, NONE] } else { [t.min(u), t.max(u)] })
    }

    /// face_tets(k), read from the arrays when t is a live tetrahedron on k (a caller that
    /// took k from t's faces), else found as face_tets does.
    pub(crate) fn face_tets_from(&self, t: u32, k: &[u32; 3]) -> Option<[u32; 2]> {
        if self.alive[t as usize] {
            if let Some(i) = slot(&self.tets[t as usize], k) {
                let u = self.nbr[t as usize][i];
                return Some(if u == NONE { [t, NONE] } else { [t.min(u), t.max(u)] });
            }
        }
        self.face_tets(k)
    }

    pub(crate) fn has_face(&self, k: &[u32; 3]) -> bool {
        self.on_face(k, NONE).is_some()
    }

    /// The tetrahedron across face k from t; NONE on the hull. When t is not a live
    /// tetrahedron on k, the lower live tetrahedron on k (as the face table gave).
    pub(crate) fn neighbor(&self, t: u32, k: &[u32; 3]) -> u32 {
        if self.alive[t as usize] {
            if let Some(i) = slot(&self.tets[t as usize], k) {
                return self.nbr[t as usize][i];
            }
        }
        match self.face_tets(k) {
            Some(e) if e[0] == t => e[1],
            Some(e) => e[0],
            None => NONE,
        }
    }

    /// The faces shared by two live tetrahedra (sorted vertex triples, unordered), each with
    /// the lower of its two tetrahedra.
    pub(crate) fn interior_faces(&self) -> Vec<([u32; 3], u32)> {
        let mut out = Vec::new();
        for (t, v) in self.tets.iter().enumerate() {
            if !self.alive[t] {
                continue;
            }
            for i in 0..4 {
                let u = self.nbr[t][i];
                if u != NONE && (t as u32) < u {
                    out.push((key(face(v, i)), t as u32));
                }
            }
        }
        out
    }

    pub(crate) fn live(&self) -> Vec<[u32; 4]> {
        self.tets.iter().zip(&self.alive).filter(|(_, &a)| a).map(|(t, _)| *t).collect()
    }

    /// Which tetrahedra (by id, the first `tets.len()` those it was made with) are alive:
    /// `live()` lists them in id order.
    pub(crate) fn alive(&self) -> &[bool] {
        &self.alive
    }
}

/// Exact geometric context of one missing region.
struct Region<'a> {
    plane: [u32; 3],
    axis: usize,
    tris: &'a [[u32; 3]],
    keys: HashSet<[u32; 3]>,
    side: HashMap<u32, i8>,
}

impl Region<'_> {
    fn side(&mut self, g: &mut MixedPoints, v: u32) -> i8 {
        if let Some(&s) = self.side.get(&v) {
            return s;
        }
        let p = self.plane;
        let s = if p.contains(&v) { 0 } else { g.orient3d([p[0], p[1], p[2], v]) };
        self.side.insert(v, s);
        s
    }

    /// True when the interior of tetrahedron `v` meets the interior of the region.
    fn crosses(&mut self, g: &mut MixedPoints, constraints: &HashSet<[u32; 3]>, v: [u32; 4]) -> bool {
        let s = v.map(|x| self.side(g, x));
        if let (Some(i), Some(j)) = (s.iter().position(|&x| x > 0), s.iter().position(|&x| x < 0)) {
            let (u, w) = (v[i], v[j]);
            return self.tris.iter().any(|t| {
                let o = [g.orient3d([u, w, t[0], t[1]]), g.orient3d([u, w, t[1], t[2]]), g.orient3d([u, w, t[2], t[0]])];
                o.iter().all(|&x| x >= 0) || o.iter().all(|&x| x <= 0)
            });
        }
        // a face in the plane that is not a subfacet and overlaps the region
        (0..4).any(|i| {
            let f = face(&v, i);
            (0..3).all(|k| s[INWARD[i][k]] == 0)
                && !constraints.contains(&key(f))
                && self.tris.iter().any(|t| overlap_2d(g, self.axis, &f, t))
        })
    }
}

/// True when two triangles in one plane have overlapping interiors (exact projected
/// orientations; no separating edge line).
fn overlap_2d(g: &MixedPoints, axis: usize, a: &[u32; 3], b: &[u32; 3]) -> bool {
    let m = g.view();
    let mut n = MixedCounters::default();
    let o = |p: u32, q: u32, r: u32, n: &mut MixedCounters| m.orient2d_proj(axis, [p, q, r].map(|i| m.from_id(i)), n);
    for (x, y) in [(a, b), (b, a)] {
        for i in 0..3 {
            let (p, q, r) = (x[i], x[(i + 1) % 3], x[(i + 2) % 3]);
            let sr = o(p, q, r, &mut n);
            if y.iter().all(|&z| o(p, q, z, &mut n) * sr <= 0) {
                return false;
            }
        }
    }
    true
}

/// True when segment u-v meets triangle abc away from shared vertices (it passes
/// through the triangle's interior, an edge or a vertex while its ends are strictly
/// on opposite sides of the triangle's plane).
fn seg_tri(g: &mut MixedPoints, u: u32, v: u32, t: &[u32; 3]) -> bool {
    if t.contains(&u) || t.contains(&v) {
        return false;
    }
    let (s1, s2) = (g.orient3d([t[0], t[1], t[2], u]), g.orient3d([t[0], t[1], t[2], v]));
    if s1 * s2 >= 0 {
        return false;
    }
    let o = [g.orient3d([u, v, t[0], t[1]]), g.orient3d([u, v, t[1], t[2]]), g.orient3d([u, v, t[2], t[0]])];
    o.iter().all(|&x| x >= 0) || o.iter().all(|&x| x <= 0)
}

/// The front of one half-cavity: oriented faces (cavity to fill on the positive side),
/// grouped by vertex set (a constraint face inside the cavity is there twice).
#[derive(Default)]
struct Front {
    faces: HashMap<[u32; 3], Vec<[u32; 3]>>,
    order: Vec<[u32; 3]>,
}

impl Front {
    fn push(&mut self, f: [u32; 3]) {
        self.faces.entry(key(f)).or_default().push(rotate_min(f));
        self.order.push(key(f));
    }

    /// Removes the face with this orientation; true if it was there.
    fn take(&mut self, f: [u32; 3]) -> bool {
        let k = key(f);
        let r = rotate_min(f);
        if let Some(list) = self.faces.get_mut(&k) {
            if let Some(i) = list.iter().position(|x| *x == r) {
                list.swap_remove(i);
                if list.is_empty() {
                    self.faces.remove(&k);
                }
                return true;
            }
        }
        false
    }

    fn pop(&mut self) -> Option<[u32; 3]> {
        while let Some(k) = self.order.pop() {
            if let Some(list) = self.faces.get(&k) {
                let f = list[list.len() - 1];
                self.take(f);
                return Some(f);
            }
        }
        None
    }

    fn all(&self) -> impl Iterator<Item = &[u32; 3]> {
        self.faces.values().flatten()
    }
}

/// The cavity vertices of one side as a point set of their own (local index -> global
/// index), with the same exact predicates and the same perturbation by global index.
struct SubPoints<'a> {
    m: crate::mixed::Mixed<'a>,
    ids: &'a [u32],
    n: MixedCounters,
}

impl crate::delaunay::Geom for SubPoints<'_> {
    fn len(&self) -> usize {
        self.ids.len()
    }

    fn orient3d(&mut self, v: [u32; 4]) -> i8 {
        let p = v.map(|i| self.m.from_id(self.ids[i as usize]));
        self.m.orient3d(p, &mut self.n)
    }

    fn insphere_sos(&mut self, v: [u32; 5]) -> i8 {
        let p = v.map(|i| self.m.from_id(self.ids[i as usize]));
        self.m.insphere_sos(p, &mut self.n)
    }

    fn same(&self, a: u32, b: u32) -> bool {
        self.m.same(self.m.from_id(self.ids[a as usize]), self.m.from_id(self.ids[b as usize]))
    }

    fn collinear(&self, a: u32, b: u32, c: u32) -> bool {
        let p = [a, b, c].map(|i| self.m.from_id(self.ids[i as usize]));
        let mut n = MixedCounters::default();
        (0..3).all(|axis| self.m.orient2d_proj(axis, p, &mut n) == 0)
    }

    fn counters(&self) -> crate::predicates::Counters {
        self.n.input
    }
}

/// The fast path for one side of a cavity (design note section 4, step 2): the
/// Delaunay tetrahedralization of the side's vertices, of which the tetrahedra reached
/// from the inner side of the front without crossing it are kept. It succeeds only if
/// every front face is a face of that tetrahedralization and the kept tetrahedra are
/// bounded by exactly the front; otherwise None, and gift-wrapping fills the side.
fn fast_fill(g: &MixedPoints, front: &Front, verts: &[u32]) -> Option<Vec<[u32; 4]>> {
    if verts.len() < 4 {
        return None;
    }
    let m = g.view();
    let coords: Vec<P3> = verts.iter().map(|&v| m.rounded(m.from_id(v))).collect();
    let order = crate::delaunay::brio_order(&coords);
    let sub = SubPoints { m: g.view(), ids: verts, n: MixedCounters::default() };
    let mesh = crate::delaunay::Mesh::build(sub, &order, false).ok()?;
    let tets: Vec<[u32; 4]> = mesh.tets().iter().map(|t| t.map(|i| verts[i as usize])).collect();
    // oriented faces of the tetrahedralization: rotate_min(inward face) -> tetrahedron
    let mut by_face: HashMap<[u32; 3], usize> = HashMap::with_capacity_and_hasher(4 * tets.len(), Default::default());
    for (i, v) in tets.iter().enumerate() {
        for k in 0..4 {
            by_face.insert(rotate_min(face(v, k)), i);
        }
    }
    let walls: HashSet<[u32; 3]> = front.all().map(|f| key(*f)).collect();
    let mut keep = vec![false; tets.len()];
    let mut stack = Vec::new();
    for f in front.all() {
        let t = *by_face.get(&rotate_min(*f))?; // the tetrahedron on the front face's inner side
        if !keep[t] {
            keep[t] = true;
            stack.push(t);
        }
    }
    while let Some(t) = stack.pop() {
        let v = tets[t];
        for k in 0..4 {
            let f = face(&v, k);
            if walls.contains(&key(f)) {
                continue;
            }
            // the neighbour across f holds f with the opposite orientation
            let u = *by_face.get(&rotate_min([f[0], f[2], f[1]]))?; // a hull face: the cavity leaks
            if !keep[u] {
                keep[u] = true;
                stack.push(u);
            }
        }
    }
    let out: Vec<[u32; 4]> = tets.iter().zip(&keep).filter(|(_, &k)| k).map(|(t, _)| *t).collect();
    // the kept tetrahedra must be bounded by exactly the front (each front face once)
    let mut bound: HashMap<[u32; 3], u32> = HashMap::default();
    for v in &out {
        for k in 0..4 {
            *bound.entry(rotate_min(face(v, k))).or_default() += 1;
        }
    }
    let mut outer: Vec<[u32; 3]> = bound.keys().filter(|f| !bound.contains_key(&rotate_min([f[0], f[2], f[1]])))
        .copied().collect();
    let mut want: Vec<[u32; 3]> = front.all().map(|f| rotate_min(*f)).collect();
    // a constraint face inside the side is in the front twice; its two sides are both kept
    outer.sort_unstable();
    want.retain(|f| !front.faces.get(&key(*f)).is_some_and(|l| l.len() == 2));
    want.sort_unstable();
    if outer != want {
        return None;
    }
    Some(out)
}

/// Fills one half (sigma = +1 above the plane, -1 below) of the cavity `cav`.
fn fill_half(g: &mut MixedPoints, cx: &Complex, cav: &HashSet<u32>, reg: &mut Region, constraints: &HashSet<[u32; 3]>,
             sigma: i8, stats: &mut FacetStats, fast: bool) -> Result<Vec<[u32; 4]>, String> {
    let mut front = Front::default();
    let mut verts: Vec<u32> = Vec::new();
    let mut cav_sorted: Vec<u32> = cav.iter().copied().collect();
    cav_sorted.sort_unstable();
    for &t in &cav_sorted {
        let v = cx.tets[t as usize];
        for i in 0..4 {
            if sigma * reg.side(g, v[i]) >= 0 {
                verts.push(v[i]);
            }
            let f = face(&v, i);
            let k = key(f);
            let nb = cx.neighbor(t, &k);
            let s = f.map(|x| reg.side(g, x));
            let here = s.iter().any(|&x| sigma * x > 0);
            let there = s.iter().any(|&x| sigma * x < 0);
            if nb != NONE && cav.contains(&nb) {
                // inside the cavity: only a constraint face stays, on both sides
                if constraints.contains(&k) && t < nb {
                    if here && there {
                        return Err(format!("constraint face {k:?} crosses the facet plane inside a cavity"));
                    }
                    if !here && !there {
                        let up = reg.side(g, v[i]) * sigma > 0;
                        front.push(if up { f } else { [f[0], f[2], f[1]] });
                    } else if here {
                        front.push(f);
                        front.push([f[0], f[2], f[1]]);
                    }
                }
                continue;
            }
            if here && there {
                return Err(format!("cavity face {k:?} crosses the facet plane"));
            }
            if here || (!there && sigma * reg.side(g, v[i]) > 0) {
                front.push(f);
            }
        }
    }
    // the region's subfacets, facing this half
    let probe = *verts.iter().find(|&&x| reg.side(g, x) != 0).ok_or("a cavity has no vertex off the facet plane")?;
    let ps = reg.side(g, probe);
    for t in reg.tris.to_vec() {
        let agree = g.orient3d([t[0], t[1], t[2], probe]) * ps;
        front.push(if agree * sigma > 0 { t } else { [t[0], t[2], t[1]] });
    }
    verts.sort_unstable();
    verts.dedup();
    if let Some(out) = fast.then(|| fast_fill(g, &front, &verts)).flatten() {
        stats.fast += 1;
        return Ok(out);
    }
    stats.wrapped += 1;
    let limit = 64 + 8 * verts.len() * verts.len();
    let mut out = Vec::new();
    while let Some(f) = front.pop() {
        if out.len() > limit {
            return Err("gift-wrapping did not close the cavity".into());
        }
        let mut best: Option<u32> = None;
        for &q in &verts {
            if f.contains(&q) || g.orient3d([f[0], f[1], f[2], q]) <= 0 {
                continue;
            }
            if let Some(p) = best {
                if g.insphere_sos([f[0], f[1], f[2], p, q]) <= 0 {
                    continue;
                }
            }
            if fits(g, reg, &front, &verts, [f[0], f[1], f[2], q]) {
                best = Some(q);
            }
        }
        stats.apexes += 1;
        let p = best.ok_or_else(|| format!("no tetrahedron fits cavity face {f:?}"))?;
        let t = [f[0], f[1], f[2], p];
        for i in 0..3 {
            let inward = face(&t, i);
            if !front.take(inward) {
                front.push([inward[0], inward[2], inward[1]]);
            }
        }
        out.push(t);
    }
    Ok(out)
}

/// True when tetrahedron `t` (positive, built on a front face) lies in the unfilled
/// part of its half-cavity.
fn fits(g: &mut MixedPoints, reg: &mut Region, front: &Front, verts: &[u32], t: [u32; 4]) -> bool {
    for i in 0..3 {
        let f = face(&t, i);
        if f.iter().all(|&x| reg.side(g, x) == 0) && !reg.keys.contains(&key(f)) {
            return false;
        }
    }
    for &x in verts {
        if !t.contains(&x) && (0..4).all(|i| {
            let f = face(&t, i);
            g.orient3d([f[0], f[1], f[2], x]) > 0
        }) {
            return false;
        }
    }
    let edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
    for w in front.all() {
        if edges.iter().any(|&(a, b)| seg_tri(g, t[a], t[b], w)) {
            return false;
        }
        for i in 0..4 {
            let f = face(&t, i);
            if (0..3).any(|k| seg_tri(g, w[k], w[(k + 1) % 3], &f)) {
                return false;
            }
        }
    }
    true
}

/// `recover_facets_sorted` sorting the faces itself (tests compare `fast`).
#[cfg(test)]
pub fn recover_facets_with(g: &mut MixedPoints, tets: &[[u32; 4]], subfacets: &[Vec<[u32; 3]>], fast: bool)
                           -> Result<(Vec<[u32; 4]>, FacetStats), String> {
    recover_facets_sorted(g, tets, &crate::facetable::sorted(tets), subfacets, fast)
}

/// Recovers every subfacet of `subfacets` as a face of the tetrahedralization `tets`
/// (vertices: global indices of `g`; `faces` = `facetable::sorted(tets)`). Returns the
/// new tetrahedralization. `fast = false` fills every cavity side by gift-wrapping.
fn recover_facets_sorted(g: &mut MixedPoints, tets: &[[u32; 4]], faces: &[u128], subfacets: &[Vec<[u32; 3]>],
                         fast: bool) -> Result<(Vec<[u32; 4]>, FacetStats), String> {
    recover_facets_alive(g, tets, faces, subfacets, fast).map(|(t, s, _)| (t, s))
}

/// `recover_facets_sorted`, also returning which tetrahedra of its complex are alive
/// (the input's first, then those it added; the result lists them in that order).
fn recover_facets_alive(g: &mut MixedPoints, tets: &[[u32; 4]], faces: &[u128], subfacets: &[Vec<[u32; 3]>],
                        fast: bool) -> Result<(Vec<[u32; 4]>, FacetStats, Vec<bool>), String> {
    let n = g.len();
    let mut cx = Complex::with_faces(n, tets, faces);
    let constraints: HashSet<[u32; 3]> = subfacets.iter().flatten().map(|t| key(*t)).collect();
    let mut stats = FacetStats::default();
    // the subfacets in order, and the indices of those that are not faces: only the
    // faces of removed and added tetrahedra change, so the set is updated from them
    let all: Vec<(usize, [u32; 3])> = subfacets.iter().enumerate()
        .flat_map(|(f, ts)| ts.iter().map(move |t| (f, *t)))
        .collect();
    let mut by_key: HashMap<[u32; 3], Vec<usize>> = HashMap::default();
    for (i, (_, t)) in all.iter().enumerate() {
        by_key.entry(key(*t)).or_default().push(i);
    }
    let mut missing_idx: std::collections::BTreeSet<usize> = (0..all.len())
        .filter(|&i| !cx.has_face(&key(all[i].1)))
        .collect();
    for _pass in 0..4 * (constraints.len() + 1) {
        let missing: Vec<(usize, [u32; 3])> = missing_idx.iter().map(|&i| all[i]).collect();
        let Some(&(f0, t0)) = missing.first() else {
            return Ok((cx.live(), stats, cx.alive().to_vec()));
        };
        // the connected region of missing subfacets of facet f0 containing t0
        let same: Vec<[u32; 3]> = missing.iter().filter(|(f, _)| *f == f0).map(|(_, t)| *t).collect();
        let mut region = vec![t0];
        let mut used = vec![false; same.len()];
        used[same.iter().position(|t| *t == t0).unwrap()] = true;
        let mut i = 0;
        while i < region.len() {
            let r = region[i];
            for (j, t) in same.iter().enumerate() {
                if !used[j] && (0..3).filter(|&k| r.contains(&t[k])).count() == 2 {
                    used[j] = true;
                    region.push(*t);
                }
            }
            i += 1;
        }
        let axis = (0..3).find(|&a| {
            let m = g.view();
            m.orient2d_proj(a, t0.map(|x| m.from_id(x)), &mut MixedCounters::default()) != 0
        }).ok_or("a subfacet is degenerate")?;
        let mut reg = Region { plane: t0, axis, tris: &region, keys: region.iter().map(|t| key(*t)).collect(), side: HashMap::default() };
        // 1. the cavity
        let mut cav: HashSet<u32> = HashSet::default();
        let mut seen: HashSet<u32> = HashSet::default();
        let mut stack: Vec<u32> = Vec::new();
        let rverts: HashSet<u32> = region.iter().flatten().copied().collect();
        for &v in &rverts {
            for &t in &cx.star[v as usize] {
                if seen.insert(t) && reg.crosses(g, &constraints, cx.tets[t as usize]) {
                    cav.insert(t);
                    stack.push(t);
                }
            }
        }
        while let Some(t) = stack.pop() {
            let v = cx.tets[t as usize];
            for i in 0..4 {
                let nb = cx.neighbor(t, &key(face(&v, i)));
                if nb != NONE && seen.insert(nb) && reg.crosses(g, &constraints, cx.tets[nb as usize]) {
                    cav.insert(nb);
                    stack.push(nb);
                }
            }
        }
        if cav.is_empty() {
            return Err(format!("facet {f0}: a missing subfacet {t0:?} meets no tetrahedron"));
        }
        // 2-3. fill, enlarging across faces that are not locally Delaunay
        let new = loop {
            let mut new = fill_half(g, &cx, &cav, &mut reg, &constraints, 1, &mut stats, fast)
                .map_err(|e| format!("facet {f0}, above: {e}"))?;
            new.extend(fill_half(g, &cx, &cav, &mut reg, &constraints, -1, &mut stats, fast)
                .map_err(|e| format!("facet {f0}, below: {e}"))?);
            let apex: HashMap<[u32; 3], u32> = new.iter()
                .flat_map(|t| (0..4).map(move |i| (key(face(t, i)), t[i]))).collect();
            let mut grow = Vec::new();
            for &t in &cav {
                let v = cx.tets[t as usize];
                for i in 0..4 {
                    let k = key(face(&v, i));
                    let nb = cx.neighbor(t, &k);
                    if nb == NONE || cav.contains(&nb) || constraints.contains(&k) {
                        continue;
                    }
                    let w = *apex.get(&k).ok_or_else(|| format!("facet {f0}: cavity face {k:?} was not filled"))?;
                    let o = cx.tets[nb as usize];
                    if g.insphere_sos([o[0], o[1], o[2], o[3], w]) > 0 {
                        let s = o.map(|x| reg.side(g, x));
                        if s.iter().all(|&x| x >= 0) || s.iter().all(|&x| x <= 0) {
                            grow.push(nb);
                        } else {
                            stats.blocked += 1;
                        }
                    }
                }
            }
            if grow.is_empty() {
                break new;
            }
            for t in grow {
                if cav.insert(t) {
                    stats.enlargements += 1;
                }
            }
        };
        let old: HashSet<u32> = cav.iter().flat_map(|&t| cx.tets[t as usize]).collect();
        let got: HashSet<u32> = new.iter().flatten().copied().collect();
        if let Some(v) = old.iter().find(|v| !got.contains(v)) {
            return Err(format!("facet {f0}: vertex {v} was left inside a cavity"));
        }
        stats.regions += 1;
        stats.removed += cav.len() as u32;
        stats.created += new.len() as u32;
        stats.largest_cavity = stats.largest_cavity.max(cav.len() as u32);
        let mut changed: Vec<[u32; 3]> = Vec::new();
        for t in cav {
            let v = cx.tets[t as usize];
            changed.extend((0..4).map(|i| key(face(&v, i))));
            cx.remove(t);
        }
        for t in new {
            changed.extend((0..4).map(|i| key(face(&t, i))));
            cx.add(t);
        }
        for k in changed {
            if let Some(ids) = by_key.get(&k) {
                let present = cx.has_face(&k);
                for &i in ids {
                    if present {
                        missing_idx.remove(&i);
                    } else {
                        missing_idx.insert(i);
                    }
                }
            }
        }
    }
    Err("facet recovery made no progress".into())
}

#[derive(Debug, Clone, Copy, Default)]
pub struct CdtReport {
    pub tets: usize,
    pub constrained_faces: usize,
    pub delaunay_faces: usize,
    pub hull_faces: usize,
}

/// Checks that `tets` is a constrained Delaunay tetrahedralization of all `g`'s
/// points with every subfacet a face, every chain of `chains` a path of edges and
/// the hull faces `hull` (sorted vertex triples).
pub fn verify_cdt(g: &mut MixedPoints, tets: &[[u32; 4]], subfacets: &[Vec<[u32; 3]>], chains: &[Vec<u32>],
                  hull: &HashSet<[u32; 3]>) -> Result<CdtReport, String> {
    verify_cdt_faces(g, tets, subfacets, chains, hull).map(|(r, _)| r)
}

/// `verify_cdt`, also returning the sorted faces of `tets` (`facetable::sorted`).
fn verify_cdt_faces(g: &mut MixedPoints, tets: &[[u32; 4]], subfacets: &[Vec<[u32; 3]>], chains: &[Vec<u32>],
                    hull: &HashSet<[u32; 3]>) -> Result<(CdtReport, Vec<u128>), String> {
    verify_cdt_with(g, tets, subfacets, chains, hull, None)
}

/// `verify_cdt_faces` with the sorted faces of `tets` when the caller has them
/// (`facetable::sorted(tets)`, the same array).
fn verify_cdt_with(g: &mut MixedPoints, tets: &[[u32; 4]], subfacets: &[Vec<[u32; 3]>], chains: &[Vec<u32>],
                   hull: &HashSet<[u32; 3]>, sorted: Option<Vec<u128>>) -> Result<(CdtReport, Vec<u128>), String> {
    use crate::facetable as ft;
    let n = g.len();
    let mut used = vec![false; n];
    for (t, v) in tets.iter().enumerate() {
        if v.iter().any(|&x| x as usize >= n) {
            return Err(format!("tetrahedron {t} has a vertex out of range"));
        }
        if g.orient3d(*v) <= 0 {
            return Err(format!("tetrahedron {t} is not positively oriented"));
        }
        for &x in v {
            used[x as usize] = true;
        }
    }
    if let Some(v) = used.iter().position(|&u| !u) {
        return Err(format!("vertex {v} is in no tetrahedron"));
    }
    // each face's slots, in tetrahedron order; the apex of slot 4 t + i is tets[t][i]
    let faces = sorted.unwrap_or_else(|| ft::sorted(tets));
    let apex = |e: u128| tets[(ft::slot(e) / 4) as usize][(ft::slot(e) % 4) as usize];
    let constraints: HashSet<[u32; 3]> = subfacets.iter().flatten().map(|t| key(*t)).collect();
    let mut r = CdtReport { tets: tets.len(), ..Default::default() };
    let mut hull_now = HashSet::default();
    for run in ft::runs(&faces) {
        let k = ft::key(run[0]);
        match *run {
            [_] => {
                hull_now.insert(k);
            }
            [e1, e2] => {
                let a = tets[(ft::slot(e1) / 4) as usize];
                let w2 = apex(e2);
                // both tetrahedra are positively oriented (checked above), so each apex's
                // side of the face is the parity of the permutation from its tetrahedron's
                // order to (face key, apex): an exact sign changes with each swap
                let t2 = &tets[(ft::slot(e2) / 4) as usize];
                if side(&a, ft::slot(e1) % 4, &k) == side(t2, ft::slot(e2) % 4, &k) {
                    return Err(format!("face {k:?}: its two tetrahedra are on one side"));
                }
                if constraints.contains(&k) {
                    r.constrained_faces += 1;
                } else if g.insphere_sos([a[0], a[1], a[2], a[3], w2]) > 0 {
                    return Err(format!("face {k:?} is not a subfacet and is not locally Delaunay"));
                } else {
                    r.delaunay_faces += 1;
                }
            }
            _ => return Err(format!("face {k:?} is in more than two tetrahedra")),
        }
    }
    r.hull_faces = hull_now.len();
    if &hull_now != hull {
        return Err("the hull faces changed".into());
    }
    // every subfacet is a face: each distinct constraint was counted once above, as an
    // interior face or a hull face; when some is missing, find it as before
    let hull_constrained = hull_now.iter().filter(|k| constraints.contains(*k)).count();
    if r.constrained_faces + hull_constrained != constraints.len() {
        for k in &constraints {
            if ft::find(&faces, k).is_empty() {
                return Err(format!("subfacet {k:?} is not a face"));
            }
        }
    }
    // a segment piece is an edge of a tetrahedron: the pieces in a table, each
    // tetrahedron edge marks the piece it is (sorting all edges cost more)
    let pair = |a: u32, b: u32| (a.min(b) as u64) << 32 | a.max(b) as u64;
    let mut found: HashMap<u64, bool> = chains.iter()
        .flat_map(|c| c.windows(2).map(|w| (pair(w[0], w[1]), false))).collect();
    for v in tets {
        for i in 0..4 {
            for j in i + 1..4 {
                if let Some(f) = found.get_mut(&pair(v[i], v[j])) {
                    *f = true;
                }
            }
        }
    }
    for c in chains {
        for w in c.windows(2) {
            if !found[&pair(w[0], w[1])] {
                return Err(format!("segment piece {}-{} is not an edge", w[0], w[1]));
            }
        }
    }
    Ok((r, faces))
}

/// The sign of orient3d(k[0], k[1], k[2], t[i]) for a positively oriented `t` whose face
/// opposite `t[i]` has the sorted vertices `k`: +1 when (k, t[i]) is an even permutation
/// of `t`, else -1.
fn side(t: &[u32; 4], i: u32, k: &[u32; 3]) -> i8 {
    let pos = |x: u32| t.iter().position(|&y| y == x).expect("a face vertex of its tetrahedron");
    let p = [pos(k[0]), pos(k[1]), pos(k[2]), i as usize];
    let mut inversions = 0;
    for a in 0..4 {
        for b in a + 1..4 {
            inversions += (p[a] > p[b]) as u32;
        }
    }
    if inversions % 2 == 0 { 1 } else { -1 }
}

/// Hull faces (sorted triples) of a tetrahedralization (tests; the pipeline reuses its
/// sorted faces, `hull_of`).
#[cfg(test)]
pub fn hull_faces(tets: &[[u32; 4]]) -> HashSet<[u32; 3]> {
    hull_of(&crate::facetable::sorted(tets))
}

/// `hull_faces` from the sorted faces (`facetable::sorted`).
fn hull_of(sorted: &[u128]) -> HashSet<[u32; 3]> {
    use crate::facetable as ft;
    ft::runs(sorted).filter(|run| run.len() == 1).map(|run| ft::key(run[0])).collect()
}

/// Boundary recovery of a PLC: check, segment recovery, subfacets, facet recovery,
/// then the CDT verifier.
pub struct Boundary {
    pub plc: crate::recovery::PlcRecovered,
    pub tets: Vec<[u32; 4]>,
    pub stats: FacetStats,
    pub report: CdtReport,
    pub mixed: MixedCounters,
    /// The sorted faces of `tets` as the verifier left them (`facetable::sorted`); stale
    /// once `tets` changes, so a user checks it (`facetable::is_sorted_of`) or clears it.
    pub faces: Vec<u128>,
}

/// `t` turned by an even permutation (so with the same orientation) to put its smallest
/// vertex first and, of the three turns that keep it first, the smallest second.
fn canonical_tet(t: [u32; 4]) -> [u32; 4] {
    let [a, b, c, d] = t;
    // the double transpositions and the identity: each brings one vertex to the front
    let [p, q, r, s] = match (0..4).min_by_key(|&k| t[k]).unwrap() {
        0 => [a, b, c, d],
        1 => [b, a, d, c],
        2 => [c, d, a, b],
        _ => [d, c, b, a],
    };
    // the 3-cycles of the last three are even too
    if q < r && q < s {
        [p, q, r, s]
    } else if r < s {
        [p, r, s, q]
    } else {
        [p, s, q, r]
    }
}

/// The tetrahedra in a canonical order: each turned by `canonical_tet`, then sorted.
/// The set is unique under the index-ordered perturbation; this makes their numbering
/// unique too, so what follows (the verifier's face table, refinement, the mesh) does not
/// depend on the order in which recovery made them.
pub(crate) fn canonical_order(mut tets: Vec<[u32; 4]>) -> Vec<[u32; 4]> {
    for t in tets.iter_mut() {
        *t = canonical_tet(*t);
    }
    tets.sort_unstable();
    tets
}

/// Experiment only (MESHLOOM_EXP_PERMUTE=<seed>): the tetrahedra shuffled and each turned by
/// a random even permutation, standing for any speedup that only renumbers them.
fn exp_permute(mut tets: Vec<[u32; 4]>) -> Vec<[u32; 4]> {
    let Some(seed) = std::env::var("MESHLOOM_EXP_PERMUTE").ok().and_then(|v| v.parse::<u64>().ok()) else { return tets };
    let mut x = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
    let mut next = move || { x ^= x << 13; x ^= x >> 7; x ^= x << 17; x };
    for i in (1..tets.len()).rev() {
        let j = (next() % (i as u64 + 1)) as usize;
        tets.swap(i, j);
    }
    for t in tets.iter_mut() {
        let [a, b, c, d] = *t;
        *t = match next() % 4 { 0 => [a, b, c, d], 1 => [b, a, d, c], 2 => [c, d, a, b], _ => [d, c, b, a] };
        if next() % 2 == 1 { let [p, q, r, s] = *t; *t = [p, r, s, q]; }
    }
    tets
}

pub fn recover_boundary(plc: &crate::plc::Plc, max_depth: u32) -> Result<Boundary, String> {
    let checked = crate::plc::check(plc).map_err(|e| e.msg)?;
    recover_boundary_checked(plc, checked, max_depth)
}

/// `recover_boundary` after the caller's own PLC check (its result on this PLC).
pub fn recover_boundary_checked(plc: &crate::plc::Plc, checked: crate::plc::Checked, max_depth: u32)
    -> Result<Boundary, String> {
    let clock = crate::recovery::StageClock::start();
    let mut pr = crate::recovery::recover_checked(plc, checked, max_depth)?;
    clock.lap("segments and subfacets");
    let mut g = MixedPoints::new(plc.points.clone());
    for s in &pr.rec.s {
        g.push(*s);
    }
    // the recovered tetrahedra's faces, sorted once for the subfacets, the hull and the
    // complex
    let mut faces = std::mem::take(&mut pr.faces);
    let hull = hull_of(&faces);
    let (tets, stats, alive) = recover_facets_alive(&mut g, &pr.rec.tets, &faces, &pr.subfacets, true)?;
    // the faces of the new tetrahedra from those of the old: few change
    faces_after(&mut faces, &alive, &tets, pr.rec.tets.len());
    clock.lap("facet recovery");
    // experiment (claude/meshloom-refine-geo-order, never landed): the tetrahedra are put in a
    // canonical order, so the face table left by facet recovery (numbered by the old order)
    // is dropped and the verifier sorts the faces again
    drop(faces);
    let tets = exp_permute(tets);
    let tets = canonical_order(tets);
    clock.lap("canonical order");
    let (report, faces) = verify_cdt_with(&mut g, &tets, &pr.subfacets, &pr.rec.chains, &hull, None)?;
    clock.lap("CDT verifier");
    Ok(Boundary { plc: pr, tets, stats, report, mixed: g.n, faces })
}

/// Turns `faces` = `facetable::sorted(old)` into `facetable::sorted(new)`, where `new`
/// lists the alive tetrahedra of `alive` in id order: the first `old_len` ids are those of
/// `old` (keeping their relative order, so their entries stay sorted when renumbered) and
/// the rest were added. The added ones' faces are sorted alone and merged in from the end.
/// The result is the same array as sorting the faces of `new`, without sorting them all.
fn faces_after(faces: &mut Vec<u128>, alive: &[bool], new: &[[u32; 4]], old_len: usize) {
    use crate::facetable as ft;
    // the new index of each alive id
    let mut index = vec![u32::MAX; alive.len()];
    let mut k = 0u32;
    for (id, &a) in alive.iter().enumerate() {
        if a {
            index[id] = k;
            k += 1;
        }
    }
    let renumber = |e: u128| -> Option<u128> {
        let (t, i) = ((ft::slot(e) / 4) as usize, ft::slot(e) % 4);
        let to = index[t];
        (to != u32::MAX).then(|| (e & !(u32::MAX as u128)) | (4 * to + i) as u128)
    };
    let mut w = 0;
    for r in 0..faces.len() {
        if let Some(e) = renumber(faces[r]) {
            faces[w] = e;
            w += 1;
        }
    }
    faces.truncate(w);
    let first_added = alive[..old_len].iter().filter(|&&a| a).count();
    let added = ft::sorted(&new[first_added..]);
    let shift = 4 * first_added as u32;
    let added: Vec<u128> = added.into_iter().map(|e| (e & !(u32::MAX as u128)) | (ft::slot(e) + shift) as u128).collect();
    // merge from the end into the grown array
    let mut i = faces.len();
    let mut j = added.len();
    faces.resize(i + j, 0);
    let mut out = faces.len();
    while j > 0 {
        if i > 0 && faces[i - 1] > added[j - 1] {
            faces[out - 1] = faces[i - 1];
            i -= 1;
        } else {
            faces[out - 1] = added[j - 1];
            j -= 1;
        }
        out -= 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::plc::Plc;

    /// Two stacked unit cubes with their interface at z = 1, and free points within
    /// 1e-6 to 1e-2 of it on both sides.
    fn stacked(extra: usize, seed: u64) -> Plc {
        let mut points = Vec::new();
        for z in 0..3 {
            for (x, y) in [(0, 0), (1, 0), (1, 1), (0, 1)] {
                points.push([x as f64, y as f64, z as f64]);
            }
        }
        let ring = |z: u32| (0..4).map(|k| 4 * z + k).collect::<Vec<u32>>();
        let mut facets = vec![vec![ring(0)], vec![ring(1)], vec![ring(2)]];
        for z in 0..2u32 {
            for k in 0..4u32 {
                let (a, b) = (4 * z + k, 4 * z + (k + 1) % 4);
                facets.push(vec![vec![a, b, b + 4, a + 4]]);
            }
        }
        let mut s = seed;
        let mut rnd = || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        for k in 0..extra {
            let d = 10f64.powf(-6.0 + 4.0 * rnd());
            points.push([0.02 + 0.96 * rnd(), 0.02 + 0.96 * rnd(), 1.0 + if k % 2 == 0 { d } else { -d }]);
        }
        Plc { points, segments: Vec::new(), facets }
    }

    /// Complex::new from one sort of the faces gives the complex that adding the
    /// tetrahedra one by one gives: the same tetrahedra, stars (in the same order) and
    /// neighbours, so face_tets and every later use see the same thing.
    #[test]
    fn complex_from_sorted_faces_equals_one_by_one() {
        for seed in 1..6u64 {
            let mut s = seed;
            let mut rnd = || {
                s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                (s >> 11) as f64 / (1u64 << 53) as f64
            };
            let pts: Vec<[f64; 3]> = (0..400).map(|_| [rnd(), rnd(), rnd()]).collect();
            let tets = crate::delaunay::tetrahedralize(&pts, None).unwrap().tets;
            let a = Complex::new(pts.len(), &tets);
            let mut b = Complex { tets: Vec::new(), alive: Vec::new(), nbr: Vec::new(), star: vec![Vec::new(); pts.len()] };
            for t in &tets {
                b.add(*t);
            }
            assert_eq!(a.tets, b.tets);
            assert_eq!(a.alive, b.alive);
            assert_eq!(a.nbr, b.nbr, "seed {seed}");
            assert_eq!(a.star, b.star, "seed {seed}");
        }
    }

    /// canonical_tet keeps the orientation (exactly), puts the smallest vertex first and
    /// gives one form for every even permutation; canonical_order is a sorted permutation
    /// of the turned tetrahedra, the same whatever their order.
    #[test]
    fn canonical_order_keeps_orientation_and_forgets_numbering() {
        let mut s = 11u64;
        let mut rnd = || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        let pts: Vec<[f64; 3]> = (0..300).map(|_| [rnd(), rnd(), rnd()]).collect();
        let tets = crate::delaunay::tetrahedralize(&pts, None).unwrap().tets;
        let even = [[0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2], [1, 0, 3, 2], [1, 2, 0, 3], [1, 3, 2, 0],
                    [2, 0, 1, 3], [2, 1, 3, 0], [2, 3, 0, 1], [3, 0, 2, 1], [3, 1, 0, 2], [3, 2, 1, 0]];
        for t in &tets {
            let c = canonical_tet(*t);
            assert!(c[0] < c[1] && c[0] < c[2] && c[0] < c[3] && c[1] < c[2] && c[1] < c[3], "{c:?}");
            let o = |t: [u32; 4]| crate::predicates::orient3d_exact(&pts[t[0] as usize], &pts[t[1] as usize],
                                                                    &pts[t[2] as usize], &pts[t[3] as usize]);
            assert_eq!(o(c), o(*t));
            for p in even {
                assert_eq!(canonical_tet(p.map(|k| t[k])), c);
            }
        }
        let a = canonical_order(tets.clone());
        let mut shuffled: Vec<[u32; 4]> = tets.iter().rev().map(|t| [t[1], t[2], t[0], t[3]]).collect();
        shuffled.rotate_left(tets.len() / 3);
        assert_eq!(canonical_order(shuffled), a);
        let mut sorted_input: Vec<[u32; 4]> = tets.iter().map(|&t| canonical_tet(t)).collect();
        sorted_input.sort();
        assert_eq!(a, sorted_input);
    }

    /// `side` is the exact sign of orient3d(face key, apex) on every face slot of
    /// positively oriented tetrahedra, with their vertices in every order of a rotation.
    #[test]
    fn side_is_the_orientation_of_the_face_and_apex() {
        let mut s = 7u64;
        let mut rnd = || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        let pts: Vec<[f64; 3]> = (0..200).map(|_| [rnd(), rnd(), rnd()]).collect();
        let tets = crate::delaunay::tetrahedralize(&pts, None).unwrap().tets;
        let mut n = crate::predicates::Counters::default();
        let o = |v: [u32; 4], n: &mut crate::predicates::Counters| {
            crate::predicates::orient3d(&pts[v[0] as usize], &pts[v[1] as usize], &pts[v[2] as usize], &pts[v[3] as usize], n)
        };
        for t in &tets {
            // the even permutations keep the orientation
            for t in [*t, [t[1], t[2], t[0], t[3]], [t[0], t[2], t[3], t[1]], [t[3], t[2], t[1], t[0]]] {
                assert!(o(t, &mut n) > 0);
                for i in 0..4 {
                    let k = crate::facetable::key_of(&t, i);
                    assert_eq!(side(&t, i as u32, &k), o([k[0], k[1], k[2], t[i]], &mut n));
                }
            }
        }
    }

    #[test]
    fn missing_subfacets_are_recovered_and_verified() {
        for seed in 1..6 {
            let plc = stacked(80, seed);
            let b = recover_boundary(&plc, 60).unwrap();
            assert!(!b.plc.missing.is_empty(), "seed {seed}: nothing to recover");
            assert!(b.stats.regions > 0 && b.stats.created > 0);
            assert_eq!(b.report.constrained_faces, 2, "the interface's two subfacets are interior faces");
        }
    }

    #[test]
    fn the_verifier_rejects_broken_results() {
        let plc = stacked(80, 3);
        let b = recover_boundary(&plc, 60).unwrap();
        let mut g = MixedPoints::new(plc.points.clone());
        for s in &b.plc.rec.s {
            g.push(*s);
        }
        let hull = hull_faces(&b.tets);
        let (sub, chains) = (&b.plc.subfacets, &b.plc.rec.chains);
        assert!(verify_cdt(&mut g, &b.tets, sub, chains, &hull).is_ok());
        // before facet recovery: a subfacet is not a face
        let e = verify_cdt(&mut g, &b.plc.rec.tets, sub, chains, &hull).unwrap_err();
        assert!(e.contains("subfacet"), "{e}");
        // a missing tetrahedron changes the hull
        let mut t = b.tets.clone();
        let interior = t.iter().position(|v| v.iter().all(|&x| x as usize >= 12)).unwrap();
        t.remove(interior);
        assert!(verify_cdt(&mut g, &t, sub, chains, &hull).is_err());
        // an inverted tetrahedron
        let mut t = b.tets.clone();
        t[0].swap(0, 1);
        assert!(verify_cdt(&mut g, &t, sub, chains, &hull).unwrap_err().contains("positively"));
        // a face that is not a subfacet and not locally Delaunay: the result without
        // the interface constraint is checked as if the interface were absent
        let mut no_interface = sub.clone();
        no_interface[1].clear();
        let e = verify_cdt(&mut g, &b.tets, &no_interface, chains, &hull).unwrap_err();
        assert!(e.contains("locally Delaunay"), "{e}");
    }

    #[test]
    fn fast_path_and_gift_wrapping_give_the_same_tetrahedralization() {
        // the constrained Delaunay tetrahedralization is unique under the perturbation
        for seed in 1..6 {
            let plc = stacked(120, seed);
            let pr = crate::recovery::recover_plc(&plc, 60).unwrap();
            let mut g = MixedPoints::new(plc.points.clone());
            for s in &pr.rec.s {
                g.push(*s);
            }
            let (fast, sf) = recover_facets_with(&mut g, &pr.rec.tets, &pr.subfacets, true).unwrap();
            let (slow, ss) = recover_facets_with(&mut g, &pr.rec.tets, &pr.subfacets, false).unwrap();
            assert!(sf.fast > 0 && sf.wrapped == 0 && ss.fast == 0 && ss.wrapped > 0);
            let canon = |t: &Vec<[u32; 4]>| {
                let mut v: Vec<[u32; 4]> = t.iter().map(|x| {
                    let mut y = *x;
                    y.sort_unstable();
                    y
                }).collect();
                v.sort_unstable();
                v
            };
            assert_eq!(canon(&fast), canon(&slow), "seed {seed}");
            let hull = hull_faces(&pr.rec.tets);
            verify_cdt(&mut g, &fast, &pr.subfacets, &pr.rec.chains, &hull).unwrap();
        }
    }

    #[test]
    fn faces_after_is_the_sorted_faces_of_the_new_tetrahedra() {
        use crate::facetable as ft;
        let mut x = 3u64;
        let mut r = |n: u32| { x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); ((x >> 33) as u32) % n };
        for (old_n, add_n, verts) in [(0usize, 0usize, 10u32), (40, 0, 30), (40, 7, 30), (500, 60, 200), (1, 3, 8)] {
            let old: Vec<[u32; 4]> = (0..old_n).map(|_| [r(verts), r(verts), r(verts), r(verts)]).collect();
            let added: Vec<[u32; 4]> = (0..add_n).map(|_| [r(verts), r(verts), r(verts), r(verts)]).collect();
            let all: Vec<[u32; 4]> = old.iter().chain(&added).copied().collect();
            let alive: Vec<bool> = (0..all.len()).map(|_| r(4) != 0).collect();
            let new: Vec<[u32; 4]> = all.iter().zip(&alive).filter(|(_, &a)| a).map(|(t, _)| *t).collect();
            let mut faces = ft::sorted(&old);
            faces_after(&mut faces, &alive, &new, old_n);
            assert_eq!(faces, ft::sorted(&new), "{old_n} old, {add_n} added");
        }
    }
}
