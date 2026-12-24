// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0

//! Points stored on input segments (S points) and the exact predicates over a mix of
//! input points and S points (M4 stage 2 of the pre-registered 3D plan).
//!
//! An S point is `(a, b, t)`: p = a + t (b - a) for the input points a and b and a
//! double t in (0, 1). Its coordinates are never rounded inside the mesher: a, b and t
//! are doubles, so every coordinate is an exact dyadic rational, and a predicate on S
//! points is a polynomial in doubles of degree up to 6 (orient3d) or 10 (insphere).
//!
//! Evaluation, in order:
//! 1. Only input points: the kernel's own predicates (expansion filters and exact
//!    expansions, M3).
//! 2. An interval filter: the same determinant in interval arithmetic, every operation
//!    widened outward by one ulp with `next_down`/`next_up` (round to nearest is checked
//!    at import). A result interval that excludes zero gives the sign.
//! 3. Exact dyadic big integers: each coordinate as integer times a power of two,
//!    aligned on addition, so the result is exact for any finite doubles.
//!
//! Ties of insphere and of the in-plane incircle are broken by the same index-ordered
//! perturbation as for input points, with the global index of an S point after all
//! input points (input count + its own index).

use crate::bigint::Big;
use crate::predicates::{self as pr, Counters, P3};

/// A Steiner point, by kind (global indices after the input points, in insertion
/// order):
/// - on a segment: p = a + t (b - a) for input points a and b (`c == NONE`);
/// - on a facet (F point): p = a + t (b - a) + u (c - a) for input points a, b and c
///   of the facet, with dyadic t and u, so p is exactly in the facet's plane;
/// - in a volume: p itself, doubles (`a == NONE`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SPoint {
    pub a: u32,
    pub b: u32,
    pub t: f64,
    pub c: u32,
    pub u: f64,
    pub p: P3,
}

/// The `c` (and, for volume points, `a`) of a kind that does not use it.
pub const NONE: u32 = u32::MAX;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Segment,
    Facet,
    Volume,
}

impl SPoint {
    pub fn seg(a: u32, b: u32, t: f64) -> SPoint {
        SPoint { a, b, t, c: NONE, u: 0.0, p: [0.0; 3] }
    }

    pub fn fac(a: u32, b: u32, c: u32, t: f64, u: f64) -> SPoint {
        SPoint { a, b, t, c, u, p: [0.0; 3] }
    }

    pub fn vol(p: P3) -> SPoint {
        SPoint { a: NONE, b: NONE, t: 0.0, c: NONE, u: 0.0, p }
    }

    pub fn kind(&self) -> Kind {
        if self.a == NONE {
            Kind::Volume
        } else if self.c == NONE {
            Kind::Segment
        } else {
            Kind::Facet
        }
    }
}

/// A point by kind and index: an input point, or an S point (index into the S table).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Pt {
    In(u32),
    S(u32),
}

/// Calls of the mixed predicates, by path. `interval` counts calls with an S point;
/// `exact` those the interval filter could not decide; `sos` perturbed ties.
#[derive(Default, Debug, Clone, Copy)]
pub struct MixedCounters {
    /// the input-point predicates' own counters (calls with input points only)
    pub input: Counters,
    pub calls: u64,
    pub interval: u64,
    pub exact: u64,
    pub sos: u64,
}

/// The input points and the S points of one mesh.
pub struct Mixed<'a> {
    pub input: &'a [P3],
    pub s: &'a [SPoint],
    /// the intervals of the first S points (MixedPoints keeps one per S point; empty: none
    /// cached), each equal to what `interval` computes from the S point
    iv: &'a [[Iv; 3]],
    /// the float-filter coordinates of the first S points (as `iv`; empty: none cached),
    /// each what `s_approx` computes from the S point
    ef: &'a [[Ef; 3]],
}

impl<'a> Mixed<'a> {
    pub fn new(input: &'a [P3], s: &'a [SPoint]) -> Mixed<'a> {
        Mixed { input, s, iv: &[], ef: &[] }
    }
}

/// The coordinates of an S point with an error bound (the float filter in front of the
/// interval filter), built from a, b, t (and c, u) like [`Mixed::interval`].
fn s_approx(input: &[P3], sp: &SPoint) -> [Ef; 3] {
    if sp.kind() == Kind::Volume {
        return sp.p.map(Ef::point);
    }
    let (a, b) = (&input[sp.a as usize], &input[sp.b as usize]);
    let t = Ef::point(sp.t);
    let mut x: [Ef; 3] = std::array::from_fn(|c| {
        let (ac, bc) = (Ef::point(a[c]), Ef::point(b[c]));
        ac.add(&t.mul(&bc.sub(&ac)))
    });
    if sp.kind() == Kind::Facet {
        let (cc, u) = (&input[sp.c as usize], Ef::point(sp.u));
        for k in 0..3 {
            x[k] = x[k].add(&u.mul(&Ef::point(cc[k]).sub(&Ef::point(a[k]))));
        }
    }
    x
}

/// The interval coordinates of an S point (exact for a volume point), from its input points.
fn s_interval(input: &[P3], sp: &SPoint) -> [Iv; 3] {
    if sp.kind() == Kind::Volume {
        return sp.p.map(Iv::point);
    }
    let (a, b) = (&input[sp.a as usize], &input[sp.b as usize]);
    let t = Iv::point(sp.t);
    let mut x: [Iv; 3] = std::array::from_fn(|c| {
        let (ac, bc) = (Iv::point(a[c]), Iv::point(b[c]));
        ac.add(&t.mul(&bc.sub(&ac)))
    });
    if sp.kind() == Kind::Facet {
        let (cc, u) = (&input[sp.c as usize], Iv::point(sp.u));
        for k in 0..3 {
            x[k] = x[k].add(&u.mul(&Iv::point(cc[k]).sub(&Iv::point(a[k]))));
        }
    }
    x
}

/// `s_interval`, but a point interval at the exact coordinates when they are doubles
/// (decided once, exactly): [`Mixed::double_only`] then hands the point to the exact
/// double predicates, which decide without big integers (the same signs: the same
/// exact coordinates).
fn s_interval_tight(input: &[P3], sp: &SPoint) -> [Iv; 3] {
    let x = s_interval(input, sp);
    if sp.kind() == Kind::Volume || x.iter().all(|c| c.lo == c.hi) {
        return x;
    }
    let m = Mixed::new(input, std::slice::from_ref(sp));
    let e = m.exact(Pt::S(0));
    let mut out = x;
    for c in 0..3 {
        let v = e[c].to_f64();
        if v.is_finite() && Dy::from_f64(v).sub(&e[c]).exact_sign() == 0 {
            out[c] = Iv::point(v);
        }
    }
    out
}

/// Checks an S table against the input points: existing, distinct ends and t a double
/// strictly between 0 and 1.
pub fn check_spoints(input: &[P3], s: &[SPoint]) -> Result<(), String> {
    for (k, sp) in s.iter().enumerate() {
        match sp.kind() {
            Kind::Volume => {
                if !sp.p.iter().all(|x| x.is_finite()) {
                    return Err(format!("volume point {k} has a coordinate that is not finite"));
                }
                continue;
            }
            Kind::Facet => {
                if sp.c as usize >= input.len() || sp.c == sp.a || sp.c == sp.b || !sp.u.is_finite() || !sp.t.is_finite() {
                    return Err(format!("F point {k} has an invalid third point or parameter"));
                }
                if sp.a as usize >= input.len() || sp.b as usize >= input.len() || sp.a == sp.b {
                    return Err(format!("F point {k} refers to points that do not exist or are equal"));
                }
                continue;
            }
            Kind::Segment => {}
        }
        if sp.a as usize >= input.len() || sp.b as usize >= input.len() {
            return Err(format!("S point {k} refers to a point that does not exist"));
        }
        if sp.a == sp.b {
            return Err(format!("S point {k} lies on a segment with equal ends"));
        }
        if !(sp.t > 0.0 && sp.t < 1.0) {
            return Err(format!("S point {k} has t = {} outside (0, 1)", sp.t));
        }
    }
    Ok(())
}

impl<'a> Mixed<'a> {
    /// The global index: input points first, then S points.
    pub fn id(&self, p: Pt) -> u32 {
        match p {
            Pt::In(i) => i,
            Pt::S(k) => self.input.len() as u32 + k,
        }
    }

    pub fn from_id(&self, id: u32) -> Pt {
        let n = self.input.len() as u32;
        if id < n { Pt::In(id) } else { Pt::S(id - n) }
    }

    /// The point's coordinates rounded to the nearest doubles (for output and bounding
    /// boxes; never for a predicate).
    pub fn rounded(&self, p: Pt) -> P3 {
        match p {
            Pt::In(i) => self.input[i as usize],
            Pt::S(_) => {
                let e = self.exact(p);
                [e[0].to_f64(), e[1].to_f64(), e[2].to_f64()]
            }
        }
    }

    fn interval(&self, p: Pt) -> [Iv; 3] {
        match p {
            Pt::In(i) => self.input[i as usize].map(Iv::point),
            Pt::S(k) => match self.iv.get(k as usize) {
                Some(x) => *x,
                None => s_interval(self.input, &self.s[k as usize]),
            },
        }
    }

    /// The point's coordinates with an error bound (the float filter in front of the
    /// interval filter): built from a, b, t (and c, u) like [`Mixed::interval`].
    fn approx(&self, p: Pt) -> [Ef; 3] {
        match p {
            Pt::In(i) => self.input[i as usize].map(Ef::point),
            Pt::S(k) => match self.ef.get(k as usize) {
                Some(x) => *x,
                None => s_approx(self.input, &self.s[k as usize]),
            },
        }
    }

    /// The exact sign of a predicate that is affine in each point (orient3d, and
    /// orient2d in a projection: determinants of the homogeneous rows (p, 1)), from its
    /// values on input points only, when those decide it. A segment point is
    /// (1 - t) a + t b with 0 < t < 1, so the predicate is a sum with positive weights
    /// of the predicate on the choices of one end per segment point; it is 0 when every
    /// term is 0 and has the common sign of the nonzero terms when they agree. None
    /// otherwise, and for facet points (whose weight 1 - t - u is not checked here).
    fn multilinear<const N: usize>(&self, p: &[Pt; N], f: impl Fn(&[&P3; N], &mut Counters) -> i8,
                                   c: &mut Counters) -> Option<i8> {
        let mut ends = [[&self.input[0]; 2]; N];
        let mut ids = [[0u32; 2]; N];
        let mut len = [1usize; N];
        for (k, q) in p.iter().enumerate() {
            match *q {
                Pt::In(i) => {
                    ends[k][0] = &self.input[i as usize];
                    ids[k][0] = i;
                }
                Pt::S(j) => {
                    let sp = &self.s[j as usize];
                    match sp.kind() {
                        Kind::Volume => {
                            ends[k][0] = &sp.p;
                            ids[k][0] = u32::MAX - j; // distinct from input indices
                        }
                        Kind::Segment => {
                            ends[k] = [&self.input[sp.a as usize], &self.input[sp.b as usize]];
                            ids[k] = [sp.a, sp.b];
                            len[k] = 2;
                        }
                        Kind::Facet => return None,
                    }
                }
            }
        }
        let (mut pos, mut neg) = (false, false);
        let total: usize = len.iter().product();
        'choice: for m in 0..total {
            let mut q = [&self.input[0]; N];
            let mut chosen = [0u32; N];
            let mut r = m;
            for k in 0..N {
                let e = r % len[k];
                r /= len[k];
                q[k] = ends[k][e];
                chosen[k] = ids[k][e];
                if chosen[..k].contains(&chosen[k]) {
                    continue 'choice; // a repeated point: the determinant is 0
                }
            }
            match f(&q, c) {
                0 => {}
                s if s > 0 => pos = true,
                _ => neg = true,
            }
            if pos && neg {
                return None;
            }
        }
        Some(if pos { 1 } else if neg { -1 } else { 0 })
    }

    /// Whether the points lie in one plane by how they are given, whatever their parameters:
    /// - each is one of the three input points a, b, c of a facet point among them, or a
    ///   segment point between two of the three, or a facet point on the same three. Each is
    ///   then exactly an affine combination of a, b and c;
    /// - or they have one coordinate in common, each exactly that double (the points of a face
    ///   square to an axis).
    ///
    /// Never true of points that are not coplanar; false says nothing.
    fn one_plane<const N: usize>(&self, p: &[Pt; N]) -> bool {
        let s = |q: &Pt| match q { Pt::S(k) => Some(&self.s[*k as usize]), Pt::In(_) => None };
        if let Some(f) = p.iter().filter_map(s).find(|sp| sp.kind() == Kind::Facet) {
            let of = |i: u32| i == f.a || i == f.b || i == f.c;
            if p.iter().all(|q| match q {
                Pt::In(i) => of(*i),
                Pt::S(k) => {
                    let sp = &self.s[*k as usize];
                    match sp.kind() {
                        Kind::Volume => false,
                        Kind::Segment => of(sp.a) && of(sp.b),
                        Kind::Facet => of(sp.a) && of(sp.b) && of(sp.c),
                    }
                }
            }) {
                return true;
            }
        }
        (0..3).any(|k| self.level(p, k))
    }

    /// Whether coordinate k of every point is the same double, exactly.
    fn level<const N: usize>(&self, p: &[Pt; N], k: usize) -> bool {
        let at = |q: &Pt| match q {
            Pt::In(i) => Some(self.input[*i as usize][k]),
            Pt::S(j) => self.iv.get(*j as usize).map(|x| x[k]).filter(|x| x.lo == x.hi).map(|x| x.lo),
        };
        at(&p[0]).is_some_and(|x| p[1..].iter().all(|q| at(q) == Some(x)))
    }

    fn exact(&self, p: Pt) -> [Dy; 3] {
        match p {
            Pt::In(i) => self.input[i as usize].map(Dy::from_f64),
            Pt::S(k) => {
                let sp = self.s[k as usize];
                if sp.kind() == Kind::Volume {
                    return sp.p.map(Dy::from_f64);
                }
                let (a, b) = (&self.input[sp.a as usize], &self.input[sp.b as usize]);
                let t = Dy::from_f64(sp.t);
                let mut x: [Dy; 3] = std::array::from_fn(|c| {
                    let (ac, bc) = (Dy::from_f64(a[c]), Dy::from_f64(b[c]));
                    ac.add(&t.mul(&bc.sub(&ac)))
                });
                if sp.kind() == Kind::Facet {
                    let (cc, u) = (&self.input[sp.c as usize], Dy::from_f64(sp.u));
                    for k in 0..3 {
                        x[k] = x[k].add(&u.mul(&Dy::from_f64(cc[k]).sub(&Dy::from_f64(a[k]))));
                    }
                }
                x
            }
        }
    }

    /// True when the two points are exactly equal.
    pub fn same(&self, a: Pt, b: Pt) -> bool {
        if let (Pt::In(i), Pt::In(j)) = (a, b) {
            return pr::same_point(&self.input[i as usize], &self.input[j as usize]);
        }
        let (x, y) = (self.exact(a), self.exact(b));
        (0..3).all(|k| x[k].sub(&y[k]).exact_sign() == 0)
    }

    /// True when the point's exact coordinates are doubles (so rounding it for output
    /// moves it nowhere).
    pub fn is_exact(&self, p: Pt) -> bool {
        match p {
            Pt::In(_) => true,
            Pt::S(_) => self.exact(p).iter().all(|c| {
                let x = c.to_f64();
                x.is_finite() && Dy::from_f64(x).sub(c).exact_sign() == 0
            }),
        }
    }

    /// The points' coordinates when every one is a double triple: an input point, a
    /// volume S point (stored as its doubles) or an S point whose cached interval is a
    /// point (its exact coordinates are doubles, see `s_interval_tight`). The exact
    /// predicates of [`crate::predicates`] then decide directly, without the interval
    /// filter or big integers.
    fn double_only<const N: usize>(&self, p: &[Pt; N]) -> Option<[P3; N]> {
        let mut out = [[0.0; 3]; N];
        for (o, q) in out.iter_mut().zip(p) {
            match q {
                Pt::In(i) => *o = self.input[*i as usize],
                Pt::S(k) => {
                    let sp = &self.s[*k as usize];
                    if sp.kind() == Kind::Volume {
                        *o = sp.p;
                    } else {
                        let x = self.iv.get(*k as usize)?;
                        if !x.iter().all(|c| c.lo == c.hi) {
                            return None;
                        }
                        *o = [x[0].lo, x[1].lo, x[2].lo];
                    }
                }
            }
        }
        Some(out)
    }

    fn input_only<const N: usize>(&self, p: &[Pt; N]) -> Option<[&P3; N]> {
        let mut out = [&self.input[0]; N];
        for (o, q) in out.iter_mut().zip(p) {
            match q {
                Pt::In(i) => *o = &self.input[*i as usize],
                Pt::S(_) => return None,
            }
        }
        Some(out)
    }

    /// Sign of det[b - a, c - a, d - a], as [`pr::orient3d`].
    pub fn orient3d(&self, p: [Pt; 4], n: &mut MixedCounters) -> i8 {
        n.calls += 1;
        if let Some(q) = self.double_only(&p) {
            return pr::orient3d(&q[0], &q[1], &q[2], &q[3], &mut n.input);
        }
        n.interval += 1;
        if let Some(s) = orient(&p.map(|q| self.approx(q))).sign() {
            return s;
        }
        if self.one_plane(&p) {
            return 0;
        }
        if let Some(s) = self.multilinear(&p, |q: &[&P3; 4], c: &mut Counters| pr::orient3d(q[0], q[1], q[2], q[3], c), &mut n.input) {
            return s;
        }
        let iv = p.map(|q| self.interval(q));
        if let Some(s) = orient(&iv).sign() {
            return s;
        }
        n.exact += 1;
        orient(&p.map(|q| self.exact(q))).exact_sign()
    }

    /// `orient3d` as it would be with point `i` of `p` at the doubles `q` (the same exact sign).
    pub fn orient3d_at(&self, p: [Pt; 4], i: usize, q: &P3, n: &mut MixedCounters) -> i8 {
        n.calls += 1;
        // the moved point's own entry is not read: any double-valued one stands in for it
        let mut others = p;
        others[i] = p[(i + 1) % 4];
        if let Some(mut x) = self.double_only(&others) {
            x[i] = *q;
            return pr::orient3d(&x[0], &x[1], &x[2], &x[3], &mut n.input);
        }
        n.interval += 1;
        let mut x = others.map(|k| self.approx(k));
        x[i] = q.map(Ef::point);
        if let Some(s) = orient(&x).sign() {
            return s;
        }
        n.exact += 1;
        let mut x = others.map(|k| self.exact(k));
        x[i] = q.map(Dy::from_f64);
        orient(&x).exact_sign()
    }

    /// Positive when e is inside the sphere through a positively oriented a, b, c, d,
    /// as [`pr::insphere`].
    pub fn insphere(&self, p: [Pt; 5], n: &mut MixedCounters) -> i8 {
        n.calls += 1;
        if let Some(q) = self.double_only(&p) {
            return pr::insphere(&q[0], &q[1], &q[2], &q[3], &q[4], &mut n.input);
        }
        n.interval += 1;
        if let Some(s) = insph(&p.map(|q| self.approx(q))).sign() {
            return -s;
        }
        let iv = p.map(|q| self.interval(q));
        if let Some(s) = insph(&iv).sign() {
            return -s;
        }
        n.exact += 1;
        -insph(&p.map(|q| self.exact(q))).exact_sign()
    }

    /// insphere with ties broken by the index-ordered perturbation, as
    /// [`pr::insphere_sos`]: the first nonzero cofactor of the lifted column, taken
    /// from the largest global index down.
    pub fn insphere_sos(&self, p: [Pt; 5], n: &mut MixedCounters) -> i8 {
        let s = self.insphere(p, n);
        if s != 0 {
            return s;
        }
        n.sos += 1;
        let ids = p.map(|q| self.id(q));
        let mut order = [0usize, 1, 2, 3, 4];
        order.sort_unstable_by(|&i, &j| ids[j].cmp(&ids[i]));
        for &k in &order {
            let q = others::<5, 4>(&p, k);
            let o = self.orient3d(q, n);
            if o != 0 {
                return if k % 2 == 0 { -o } else { o };
            }
        }
        0
    }

    /// Sign of component `axis` of (b - a) x (c - a), as [`pr::orient2d_proj`].
    pub fn orient2d_proj(&self, axis: usize, p: [Pt; 3], n: &mut MixedCounters) -> i8 {
        n.calls += 1;
        if let Some(q) = self.input_only(&p) {
            return pr::orient2d_proj(axis, q[0], q[1], q[2]);
        }
        n.interval += 1;
        if let Some(s) = orient2(axis, &p.map(|q| self.approx(q))).sign() {
            return s;
        }
        let (i, j) = pr::kept_axes(axis);
        if self.level(&p, i) || self.level(&p, j) {
            return 0; // a column of zeros
        }
        if let Some(s) = self.multilinear(&p, |q: &[&P3; 3], _: &mut Counters| pr::orient2d_proj(axis, q[0], q[1], q[2]), &mut n.input) {
            return s;
        }
        if let Some(s) = orient2(axis, &p.map(|q| self.interval(q))).sign() {
            return s;
        }
        n.exact += 1;
        orient2(axis, &p.map(|q| self.exact(q))).exact_sign()
    }

    /// In-plane circle test for coplanar points, as [`pr::incircle_plane`].
    pub fn incircle_plane(&self, axis: usize, p: [Pt; 4], n: &mut MixedCounters) -> i8 {
        n.calls += 1;
        if let Some(q) = self.input_only(&p) {
            return pr::incircle_plane(axis, q[0], q[1], q[2], q[3]);
        }
        n.interval += 1;
        if let Some(s) = incircle(axis, &p.map(|q| self.approx(q))).sign() {
            return s;
        }
        if let Some(s) = incircle(axis, &p.map(|q| self.interval(q))).sign() {
            return s;
        }
        n.exact += 1;
        incircle(axis, &p.map(|q| self.exact(q))).exact_sign()
    }

    /// incircle_plane with the index-ordered perturbation, as
    /// [`pr::incircle_plane_sos`].
    pub fn incircle_plane_sos(&self, axis: usize, p: [Pt; 4], n: &mut MixedCounters) -> i8 {
        let s = self.incircle_plane(axis, p, n);
        if s != 0 {
            return s;
        }
        n.sos += 1;
        let ids = p.map(|q| self.id(q));
        let mut order = [0usize, 1, 2, 3];
        order.sort_unstable_by(|&i, &j| ids[j].cmp(&ids[i]));
        for &k in &order {
            let q = others::<4, 3>(&p, k);
            let o = self.orient2d_proj(axis, q, n);
            if o != 0 {
                return if k % 2 == 0 { o } else { -o };
            }
        }
        0
    }
}

/// The entries of `p` other than `k`, in order.
fn others<const N: usize, const M: usize>(p: &[Pt; N], k: usize) -> [Pt; M] {
    let mut q = [p[0]; M];
    let mut m = 0;
    for (r, x) in p.iter().enumerate() {
        if r != k {
            q[m] = *x;
            m += 1;
        }
    }
    q
}

// ------------------------------------------------------------ the determinants

trait Num: Clone {
    fn add(&self, o: &Self) -> Self;
    fn sub(&self, o: &Self) -> Self;
    fn mul(&self, o: &Self) -> Self;
}

fn diff<T: Num>(a: &[T; 3], b: &[T; 3]) -> [T; 3] {
    [a[0].sub(&b[0]), a[1].sub(&b[1]), a[2].sub(&b[2])]
}

/// (a - o) . (b - o) over any number type.
fn dot_from<T: Num>(o: &[T; 3], a: &[T; 3], b: &[T; 3]) -> T {
    let (u, w) = (diff(a, o), diff(b, o));
    u[0].mul(&w[0]).add(&u[1].mul(&w[1])).add(&u[2].mul(&w[2]))
}

/// The terms of [`Mixed::equatorial_sign`] over any number type: (|n|^2, the signed value).
fn equatorial<T: Num>(a: &[T; 3], b: &[T; 3], c: &[T; 3], p: &[T; 3]) -> (T, T) {
    let (u, w, q) = (diff(b, a), diff(c, a), diff(p, a));
    let cross = |x: &[T; 3], y: &[T; 3]| -> [T; 3] {
        [x[1].mul(&y[2]).sub(&x[2].mul(&y[1])), x[2].mul(&y[0]).sub(&x[0].mul(&y[2])),
         x[0].mul(&y[1]).sub(&x[1].mul(&y[0]))]
    };
    let dot = |x: &[T; 3], y: &[T; 3]| x[0].mul(&y[0]).add(&x[1].mul(&y[1])).add(&x[2].mul(&y[2]));
    let n = cross(&u, &w);
    let nn = dot(&n, &n);
    let (uu, ww) = (dot(&u, &u), dot(&w, &w));
    let (wn, nu) = (cross(&w, &n), cross(&n, &u));
    let off: [T; 3] = std::array::from_fn(|k| uu.mul(&wn[k]).add(&ww.mul(&nu[k])));
    // 2 |n|^2 (q . q) - 2 (off . q) has the sign of |n|^2 (q . q) - off . q
    let v = nn.mul(&dot(&q, &q)).sub(&dot(&off, &q));
    (nn, v)
}

fn det3<T: Num>(r0: &[T; 3], r1: &[T; 3], r2: &[T; 3]) -> T {
    let m0 = r1[1].mul(&r2[2]).sub(&r1[2].mul(&r2[1]));
    let m1 = r1[0].mul(&r2[2]).sub(&r1[2].mul(&r2[0]));
    let m2 = r1[0].mul(&r2[1]).sub(&r1[1].mul(&r2[0]));
    r0[0].mul(&m0).sub(&r0[1].mul(&m1)).add(&r0[2].mul(&m2))
}

/// det[b - a, c - a, d - a].
fn orient<T: Num>(p: &[[T; 3]; 4]) -> T {
    det3(&diff(&p[1], &p[0]), &diff(&p[2], &p[0]), &diff(&p[3], &p[0]))
}

/// det4 of the rows (p_i - e, |p_i - e|^2), i = 0..3, e = p[4]; insphere is its
/// negation.
fn insph<T: Num>(p: &[[T; 3]; 5]) -> T {
    let d: [[T; 3]; 4] = std::array::from_fn(|i| diff(&p[i], &p[4]));
    let l: [T; 4] = std::array::from_fn(|i| d[i][0].mul(&d[i][0]).add(&d[i][1].mul(&d[i][1])).add(&d[i][2].mul(&d[i][2])));
    // expansion along the lifted column: cofactor sign (-1)^(i + 3)
    let minor = |i: usize| {
        let r: Vec<&[T; 3]> = (0..4).filter(|&k| k != i).map(|k| &d[k]).collect();
        det3(r[0], r[1], r[2])
    };
    let t: [T; 4] = std::array::from_fn(|i| l[i].mul(&minor(i)));
    t[1].sub(&t[0]).add(&t[3].sub(&t[2]))
}

/// Component `axis` of (b - a) x (c - a).
fn orient2<T: Num>(axis: usize, p: &[[T; 3]; 3]) -> T {
    let (i, j) = pr::kept_axes(axis);
    let (u, v) = (diff(&p[1], &p[0]), diff(&p[2], &p[0]));
    u[i].mul(&v[j]).sub(&u[j].mul(&v[i]))
}

/// det[u_k - u_d, v_k - v_d, |p_k|^2 - |p_d|^2] over k = a, b, c.
fn incircle<T: Num>(axis: usize, p: &[[T; 3]; 4]) -> T {
    let (i, j) = pr::kept_axes(axis);
    let row = |q: &[T; 3]| {
        let w = (0..3).map(|k| q[k].sub(&p[3][k]).mul(&q[k].add(&p[3][k])))
            .reduce(|x, y| x.add(&y)).unwrap();
        [q[i].sub(&p[3][i]), q[j].sub(&p[3][j]), w]
    };
    det3(&row(&p[0]), &row(&p[1]), &row(&p[2]))
}

// ------------------------------------------------------------ the float filter

/// A double with an absolute error bound (midpoint-radius arithmetic under round to
/// nearest): the exact value lies in [v - e, v + e]. Each operation adds its own
/// rounding error (at most u |v|, plus the smallest normal double for underflow) and
/// the propagated errors, and the bound is computed with a margin that covers the
/// rounding of its own evaluation (all its terms are nonnegative). An infinite or NaN
/// part only makes the filter fail.
#[derive(Clone, Copy, Debug)]
struct Ef {
    v: f64,
    e: f64,
}

const UNIT: f64 = f64::EPSILON / 2.0;

impl Ef {
    fn point(x: f64) -> Ef {
        Ef { v: x, e: 0.0 }
    }

    /// The sign when the bound excludes zero.
    fn sign(&self) -> Option<i8> {
        if !(self.v.is_finite() && self.e.is_finite()) {
            None
        } else if self.v > self.e {
            Some(1)
        } else if self.v < -self.e {
            Some(-1)
        } else {
            None
        }
    }
}

impl Num for Ef {
    fn add(&self, o: &Ef) -> Ef {
        let v = self.v + o.v;
        Ef { v, e: (self.e + o.e + UNIT * v.abs()) * (1.0 + 8.0 * UNIT) }
    }

    fn sub(&self, o: &Ef) -> Ef {
        let v = self.v - o.v;
        Ef { v, e: (self.e + o.e + UNIT * v.abs()) * (1.0 + 8.0 * UNIT) }
    }

    fn mul(&self, o: &Ef) -> Ef {
        let v = self.v * o.v;
        let e = self.v.abs() * o.e + o.v.abs() * self.e + self.e * o.e + UNIT * v.abs() + f64::MIN_POSITIVE;
        Ef { v, e: e * (1.0 + 16.0 * UNIT) }
    }
}

// ------------------------------------------------------------ intervals

/// A closed interval of doubles; every operation rounds outward by one ulp, which
/// contains the exact result under round to nearest (including at overflow and
/// underflow: an infinite or NaN bound only makes the filter fail).
#[derive(Clone, Copy, Debug)]
struct Iv {
    lo: f64,
    hi: f64,
}

impl Iv {
    fn point(x: f64) -> Iv {
        Iv { lo: x, hi: x }
    }

    /// The sign when the interval excludes zero.
    fn sign(&self) -> Option<i8> {
        if self.lo > 0.0 {
            Some(1)
        } else if self.hi < 0.0 {
            Some(-1)
        } else {
            None // contains zero, or a NaN bound
        }
    }
}

impl Num for Iv {
    fn add(&self, o: &Iv) -> Iv {
        Iv { lo: (self.lo + o.lo).next_down(), hi: (self.hi + o.hi).next_up() }
    }

    fn sub(&self, o: &Iv) -> Iv {
        Iv { lo: (self.lo - o.hi).next_down(), hi: (self.hi - o.lo).next_up() }
    }

    fn mul(&self, o: &Iv) -> Iv {
        let p = [self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi];
        if p.iter().any(|x| x.is_nan()) {
            return Iv { lo: f64::NEG_INFINITY, hi: f64::INFINITY };
        }
        let lo = p.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = p.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        Iv { lo: lo.next_down(), hi: hi.next_up() }
    }
}

// ------------------------------------------------------------ exact dyadic numbers

/// m * 2^e with a big integer m: exact sums and products of doubles.
#[derive(Clone, Debug)]
struct Dy {
    m: Big,
    e: i32,
}

impl Dy {
    fn from_f64(x: f64) -> Dy {
        let (m, e) = Big::from_f64(x);
        Dy { m, e }
    }

    fn exact_sign(&self) -> i8 {
        self.m.sign()
    }

    /// The nearest double (ties to even), for output coordinates.
    fn to_f64(&self) -> f64 {
        self.m.to_f64_scaled(self.e)
    }
}

impl Num for Dy {
    fn add(&self, o: &Dy) -> Dy {
        if self.m.sign() == 0 {
            return o.clone();
        }
        if o.m.sign() == 0 {
            return self.clone();
        }
        let e = self.e.min(o.e);
        let a = self.m.shl((self.e - e) as u32);
        let b = o.m.shl((o.e - e) as u32);
        Dy { m: a.add(&b), e }
    }

    fn sub(&self, o: &Dy) -> Dy {
        self.add(&Dy { m: o.m.neg(), e: o.e })
    }

    fn mul(&self, o: &Dy) -> Dy {
        Dy { m: self.m.mul(&o.m), e: self.e + o.e }
    }
}

/// An S point with its interval and approximate coordinates.
pub struct KeptS(SPoint, [Iv; 3], [Ef; 3]);

/// Input points and a growing table of S points, owned: the geometry of a mesh into
/// which boundary recovery inserts points on segments. Global indices put the S points
/// after the input points.
pub struct MixedPoints {
    pub input: Vec<P3>,
    /// the S points; change them only through push, set_s and pop_s, which keep `siv`
    pub s: Vec<SPoint>,
    pub n: MixedCounters,
    /// the interval coordinates of each S point, computed once (the interval filter's
    /// inputs; the same values as computing them at each predicate call)
    siv: Vec<[Iv; 3]>,
    /// the float-filter coordinates of each S point, computed once (as `siv`)
    sef: Vec<[Ef; 3]>,
}

impl MixedPoints {
    pub fn new(input: Vec<P3>) -> MixedPoints {
        MixedPoints { input, s: Vec::new(), n: MixedCounters::default(), siv: Vec::new(), sef: Vec::new() }
    }

    /// Checked in release builds too (every predicate goes through here): a `siv` out of
    /// step with `s` gives wrong signs, not an error.
    fn check(&self) {
        assert_eq!(self.siv.len(), self.s.len(), "S points changed without push, set_s or pop_s");
        assert_eq!(self.sef.len(), self.s.len(), "S points changed without push, set_s or pop_s");
    }

    pub fn view(&self) -> Mixed<'_> {
        self.check();
        Mixed { input: &self.input, s: &self.s, iv: &self.siv, ef: &self.sef }
    }

    /// The point's coordinates, approximately (the float filter's values): for steering
    /// a walk, never for a decision.
    pub fn near(&self, id: u32) -> P3 {
        let m = self.view();
        m.approx(m.from_id(id)).map(|e| e.v)
    }

    /// Adds an S point; returns its global index.
    pub fn push(&mut self, sp: SPoint) -> u32 {
        self.siv.push(s_interval_tight(&self.input, &sp));
        self.sef.push(s_approx(&self.input, &sp));
        self.s.push(sp);
        (self.input.len() + self.s.len() - 1) as u32
    }

    /// The rounded coordinates S point `sp` would have, as `Mixed::rounded` gives them.
    pub fn rounded_at(&self, sp: &SPoint) -> P3 {
        let x = s_interval(&self.input, sp);
        if x.iter().all(|c| c.lo == c.hi) {
            return x.map(|c| c.lo); // the exact coordinates
        }
        Mixed::new(&self.input, std::slice::from_ref(sp)).rounded(Pt::S(0))
    }

    /// S point k as it is kept, to be put back by `put_s` after a try at another place.
    pub fn kept_s(&self, k: usize) -> KeptS {
        KeptS(self.s[k], self.siv[k], self.sef[k])
    }

    pub fn put_s(&mut self, k: usize, old: KeptS) {
        KeptS(self.s[k], self.siv[k], self.sef[k]) = old;
    }

    /// Replaces S point k (an index into the S table).
    pub fn set_s(&mut self, k: usize, sp: SPoint) {
        self.siv[k] = s_interval_tight(&self.input, &sp);
        self.sef[k] = s_approx(&self.input, &sp);
        self.s[k] = sp;
    }

    /// Removes the last S point and returns it.
    pub fn pop_s(&mut self) -> Option<SPoint> {
        self.siv.pop();
        self.sef.pop();
        self.s.pop()
    }
}

impl crate::delaunay::Geom for MixedPoints {
    fn len(&self) -> usize {
        self.input.len() + self.s.len()
    }

    fn orient3d(&mut self, v: [u32; 4]) -> i8 {
        self.check();
        let m = Mixed { input: &self.input, s: &self.s, iv: &self.siv, ef: &self.sef };
        m.orient3d(v.map(|i| m.from_id(i)), &mut self.n)
    }

    fn insphere_sos(&mut self, v: [u32; 5]) -> i8 {
        self.check();
        let m = Mixed { input: &self.input, s: &self.s, iv: &self.siv, ef: &self.sef };
        m.insphere_sos(v.map(|i| m.from_id(i)), &mut self.n)
    }

    fn same(&self, a: u32, b: u32) -> bool {
        let m = self.view();
        m.same(m.from_id(a), m.from_id(b))
    }

    fn collinear(&self, a: u32, b: u32, c: u32) -> bool {
        let m = self.view();
        let p = [a, b, c].map(|i| m.from_id(i));
        let mut n = MixedCounters::default();
        (0..3).all(|axis| m.orient2d_proj(axis, p, &mut n) == 0)
    }

    fn counters(&self) -> Counters {
        self.n.input
    }
}

impl Mixed<'_> {
    /// True when p lies strictly inside the diametral ball of segment a-b (the ball
    /// with a-b as diameter): (a - p) . (b - p) < 0, exactly.
    pub fn in_diametral_ball(&self, p: Pt, a: Pt, b: Pt) -> bool {
        self.dot_sign(p, a, b) < 0
    }

    /// Sign of |p - o|^2 - R^2 for the equatorial ball of triangle abc (centre o its
    /// circumcentre in its plane, radius R its circumradius), exactly: negative inside,
    /// zero on the sphere, positive outside. With u = b - a, w = c - a, n = u x w and
    /// q = p - a, o - a = (|u|^2 (w x n) + |w|^2 (n x u)) / (2 |n|^2), and the sign is
    /// that of 2 |n|^2 |q|^2 - 2 (|u|^2 (w x n) + |w|^2 (n x u)) . q. A degenerate
    /// triangle (n = 0) gives 0.
    pub fn equatorial_sign(&self, p: Pt, a: Pt, b: Pt, c: Pt) -> i8 {
        // the float filter, then the interval filter; the exact value only when neither decides
        let (nn, v) = equatorial(&self.approx(a), &self.approx(b), &self.approx(c), &self.approx(p));
        if nn.sign() == Some(1) {
            if let Some(s) = v.sign() {
                return s;
            }
        }
        let (nn, v) = equatorial(&self.interval(a), &self.interval(b), &self.interval(c), &self.interval(p));
        if nn.sign() == Some(1) {
            if let Some(s) = v.sign() {
                return s;
            }
        }
        let (nn, v) = equatorial(&self.exact(a), &self.exact(b), &self.exact(c), &self.exact(p));
        if nn.exact_sign() == 0 {
            return 0;
        }
        v.exact_sign()
    }

    /// Sign of (a - o) . (b - o), exactly.
    pub fn dot_sign(&self, o: Pt, a: Pt, b: Pt) -> i8 {
        // the float filter, then the interval filter; the exact value only when neither decides
        if let Some(s) = dot_from(&self.approx(o), &self.approx(a), &self.approx(b)).sign() {
            return s;
        }
        if let Some(s) = dot_from(&self.interval(o), &self.interval(a), &self.interval(b)).sign() {
            return s;
        }
        dot_from(&self.exact(o), &self.exact(a), &self.exact(b)).exact_sign()
    }
}

/// The in-plane predicates of a facet triangulation over input and S points, by global
/// index. Counters are kept in a cell: the triangulation asks through `&self`.
pub struct MixedPlane<'a> {
    pub m: Mixed<'a>,
    pub n: std::cell::Cell<MixedCounters>,
}

impl crate::facet::PlanePred for MixedPlane<'_> {
    fn orient(&self, axis: usize, a: u32, b: u32, c: u32) -> i8 {
        let mut n = self.n.get();
        let s = self.m.orient2d_proj(axis, [a, b, c].map(|i| self.m.from_id(i)), &mut n);
        self.n.set(n);
        s
    }

    fn incircle_sos(&self, axis: usize, a: u32, b: u32, c: u32, d: u32) -> i8 {
        let mut n = self.n.get();
        let s = self.m.incircle_plane_sos(axis, [a, b, c, d].map(|i| self.m.from_id(i)), &mut n);
        self.n.set(n);
        s
    }

    fn between(&self, _axis: usize, a: u32, b: u32, c: u32) -> bool {
        let p = |i: u32| self.m.from_id(i);
        self.m.dot_sign(p(c), p(a), p(b)) < 0
    }

    fn same_direction(&self, _axis: usize, v: u32, x: u32, y: u32) -> bool {
        let p = |i: u32| self.m.from_id(i);
        self.m.dot_sign(p(v), p(x), p(y)) > 0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lcg(s: &mut u64) -> f64 {
        *s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (*s >> 11) as f64 / (1u64 << 53) as f64
    }

    /// The filters and the multilinear decision agree with the exact signs, on points
    /// of a coarse grid (many coplanar, collinear and cospherical choices) and S points
    /// on segments between them, with dyadic and with arbitrary t.
    #[test]
    fn filtered_signs_equal_exact_signs_on_degenerate_points() {
        let mut seed = 7u64;
        let mut input = Vec::new();
        for _ in 0..40 {
            let g = |s: &mut u64| (lcg(s) * 4.0).floor() * 0.25 + 1.0;
            input.push([g(&mut seed), g(&mut seed), g(&mut seed)]);
        }
        input.sort_by(|a, b| crate::predicates::lex_cmp(a, b));
        input.dedup_by(|a, b| a == b);
        let n = input.len() as u32;
        let mut s = Vec::new();
        for k in 0..60 {
            let a = (lcg(&mut seed) * n as f64) as u32;
            let mut b = (lcg(&mut seed) * n as f64) as u32;
            if a == b {
                b = (a + 1) % n;
            }
            let t = if k % 2 == 0 { dyadic(&mut seed) } else { 0.05 + 0.9 * lcg(&mut seed) };
            s.push(SPoint::seg(a, b, t));
        }
        s.push(SPoint::vol([1.125, 1.25, 1.5]));
        let m = Mixed::new(&input, &s);
        let total = n + s.len() as u32;
        let mut pick = |seed: &mut u64| m.from_id((lcg(seed) * total as f64) as u32);
        let (mut zeros, mut on_sphere, mut nc) = (0, 0, MixedCounters::default());
        for _ in 0..4000 {
            let p4 = [pick(&mut seed), pick(&mut seed), pick(&mut seed), pick(&mut seed)];
            let want = orient(&p4.map(|q| m.exact(q))).exact_sign();
            assert_eq!(m.orient3d(p4, &mut nc), want, "orient3d {p4:?}");
            zeros += (want == 0) as u32;
            let e4 = p4.map(|q| m.exact(q));
            let (nn, v) = equatorial(&e4[0], &e4[1], &e4[2], &e4[3]);
            let want = if nn.exact_sign() == 0 { 0 } else { v.exact_sign() };
            assert_eq!(m.equatorial_sign(p4[3], p4[0], p4[1], p4[2]), want, "equatorial_sign {p4:?}");
            on_sphere += (want == 0 && nn.exact_sign() != 0) as u32;
            assert_eq!(m.dot_sign(p4[0], p4[1], p4[2]), dot_from(&e4[0], &e4[1], &e4[2]).exact_sign(), "dot_sign {p4:?}");
            let p5 = [p4[0], p4[1], p4[2], p4[3], pick(&mut seed)];
            let want = -insph(&p5.map(|q| m.exact(q))).exact_sign();
            assert_eq!(m.insphere(p5, &mut nc), want, "insphere {p5:?}");
            for axis in 0..3 {
                let p3 = [p4[0], p4[1], p4[2]];
                let want = orient2(axis, &p3.map(|q| m.exact(q))).exact_sign();
                assert_eq!(m.orient2d_proj(axis, p3, &mut nc), want, "orient2d {p3:?}");
                let want = incircle(axis, &p4.map(|q| m.exact(q))).exact_sign();
                assert_eq!(m.incircle_plane(axis, p4, &mut nc), want, "incircle {p4:?}");
            }
        }
        assert!(zeros > 100 && on_sphere > 20, "too few degenerate cases: {zeros}, {on_sphere}");
    }

    /// The float filter's bound holds: the exact value lies within it.
    #[test]
    fn float_filter_bounds_hold() {
        let mut seed = 11u64;
        for _ in 0..2000 {
            let mut x = [[Ef::point(0.0); 3]; 4];
            let mut d = [[Dy::from_f64(0.0), Dy::from_f64(0.0), Dy::from_f64(0.0)],
                         [Dy::from_f64(0.0), Dy::from_f64(0.0), Dy::from_f64(0.0)],
                         [Dy::from_f64(0.0), Dy::from_f64(0.0), Dy::from_f64(0.0)],
                         [Dy::from_f64(0.0), Dy::from_f64(0.0), Dy::from_f64(0.0)]];
            for i in 0..4 {
                for c in 0..3 {
                    let (a, b, t) = (lcg(&mut seed) * 1e3 - 500.0, lcg(&mut seed) * 1e3 - 500.0, lcg(&mut seed));
                    x[i][c] = Ef::point(a).add(&Ef::point(t).mul(&Ef::point(b).sub(&Ef::point(a))));
                    d[i][c] = Dy::from_f64(a).add(&Dy::from_f64(t).mul(&Dy::from_f64(b).sub(&Dy::from_f64(a))));
                }
            }
            let (f, e) = (orient(&x), orient(&d));
            // f.v - f.e <= exact <= f.v + f.e
            assert!(Dy::from_f64(f.v - f.e).sub(&e).exact_sign() <= 0 && Dy::from_f64(f.v + f.e).sub(&e).exact_sign() >= 0);
        }
    }

    /// A dyadic parameter k / 2^m in (0, 1).
    fn dyadic(s: &mut u64) -> f64 {
        let m = 1 + (lcg(s) * 40.0) as i32;
        let q = 2f64.powi(m);
        ((lcg(s) * (q - 1.0)).floor() + 1.0) / q
    }

    /// F points lie exactly in their facet's plane, and the interval filter agrees with
    /// the exact dyadic evaluation on F, S and volume points.
    #[test]
    fn facet_points_are_in_their_plane_and_filters_agree() {
        let mut s = 7u64;
        let mut n = MixedCounters::default();
        for _ in 0..300 {
            // an oblique triangle with arbitrary doubles, plus two free points
            let input: Vec<P3> = (0..5).map(|_| [lcg(&mut s) * 10.0 - 5.0, lcg(&mut s) * 3.0, lcg(&mut s) - 0.5]).collect();
            let (t, u) = (dyadic(&mut s) / 2.0, dyadic(&mut s) / 2.0);
            let pts = [SPoint::fac(0, 1, 2, t, u), SPoint::seg(3, 4, dyadic(&mut s)),
                       SPoint::vol([lcg(&mut s), lcg(&mut s), lcg(&mut s)])];
            check_spoints(&input, &pts).unwrap();
            let m = Mixed::new(&input, &pts);
            let f = Pt::S(0);
            assert_eq!(m.orient3d([Pt::In(0), Pt::In(1), Pt::In(2), f], &mut n), 0, "in the plane");
            // any four of {inputs, F, S, V}: the filtered sign equals the exact sign
            let all = [Pt::In(0), Pt::In(1), Pt::In(2), Pt::In(3), Pt::In(4), Pt::S(0), Pt::S(1), Pt::S(2)];
            for k in 0..20 {
                let q: [Pt; 4] = std::array::from_fn(|i| all[(k * 3 + i * 5 + (lcg(&mut s) * 8.0) as usize) % 8]);
                let exact = orient(&q.map(|p| m.exact(p))).exact_sign();
                assert_eq!(m.orient3d(q, &mut n), exact);
                let q5: [Pt; 5] = std::array::from_fn(|i| all[(k * 7 + i * 3 + (lcg(&mut s) * 8.0) as usize) % 8]);
                let exact5 = -insph(&q5.map(|p| m.exact(p))).exact_sign(); // insphere = -det
                assert_eq!(m.insphere(q5, &mut n), exact5);
            }
            // a volume point behaves exactly as an input point with the same doubles
            let mut input2 = input.clone();
            input2.push(pts[2].p);
            let m2 = Mixed::new(&input2, &[]);
            assert_eq!(m.orient3d([Pt::In(0), Pt::In(3), Pt::In(4), Pt::S(2)], &mut n),
                       m2.orient3d([Pt::In(0), Pt::In(3), Pt::In(4), Pt::In(5)], &mut n));
            // the rounded F point is within a few ulps of the plane's exact point
            let r = m.rounded(f);
            let (a, b, c) = (input[0], input[1], input[2]);
            for k in 0..3 {
                let x = a[k] + t * (b[k] - a[k]) + u * (c[k] - a[k]);
                assert!((r[k] - x).abs() <= 1e-14 * (1.0 + x.abs()));
            }
        }
    }

    /// `one_plane` and `level` against the exact determinants: planes turned any way, whose
    /// points round to doubles off them; points on the edge two planes share; faces square to
    /// an axis; and points that lie outside.
    #[test]
    fn points_given_in_one_plane_have_no_volume_and_no_others_are_taken_for_it() {
        let mut r = 11u64;
        let (mut by_frame, mut by_level, mut rounded_off, mut edge) = (0, 0, 0, 0);
        for round in 0..400 {
            // two planes, a b c and a b d, sharing the edge a b; e outside both. In every other
            // round a, b, c have one height, a double such as 0.1 with no short binary form
            let mut input: Vec<P3> = (0..5).map(|_| [lcg(&mut r) * 10.0 - 5.0, lcg(&mut r) * 3.0, lcg(&mut r) - 0.5]).collect();
            if round % 2 == 1 {
                let z = lcg(&mut r);
                for p in &mut input[..3] {
                    p[2] = z;
                }
            }
            let mut m = MixedPoints::new(input);
            for _ in 0..4 {
                m.push(SPoint::fac(0, 1, 2, lcg(&mut r), lcg(&mut r)));
                m.push(SPoint::fac(1, 3, 0, lcg(&mut r), lcg(&mut r)));
                m.push(SPoint::seg(0, 1, 0.05 + 0.9 * lcg(&mut r)));
                m.push(SPoint::seg(1, 2, 0.05 + 0.9 * lcg(&mut r)));
                m.push(SPoint::seg(1, 4, 0.05 + 0.9 * lcg(&mut r)));
            }
            m.push(SPoint::vol([lcg(&mut r), lcg(&mut r), lcg(&mut r)]));
            // a facet point of the first plane as it rounds: off the plane, unless it is level
            let near = { let v = m.view(); v.rounded(Pt::S(0)) };
            m.push(SPoint::vol(near));
            let v = m.view();
            let total = v.input.len() as u32 + v.s.len() as u32;
            let mut n = MixedCounters::default();
            let mut check = |q: [Pt; 4]| {
                let exact = orient(&q.map(|p| v.exact(p))).exact_sign();
                assert_eq!(v.orient3d(q, &mut n), exact, "{q:?}");
                let given = v.one_plane(&q);
                assert!(!given || exact == 0, "{q:?} is not in one plane");
                for axis in 0..3 {
                    let q3 = [q[0], q[1], q[2]];
                    assert_eq!(v.orient2d_proj(axis, q3, &mut n), orient2(axis, &q3.map(|p| v.exact(p))).exact_sign(), "{axis} {q3:?}");
                }
                (given, exact)
            };
            let s = |k: u32| Pt::S(k);
            // the first plane: facet points, an input point of it, points on its edges
            for q in [[s(0), s(5), s(10), s(15)], [s(0), s(5), Pt::In(2), s(3)], [s(0), s(2), s(7), s(8)], [s(10), Pt::In(0), Pt::In(1), s(12)]] {
                assert_eq!(check(q), (true, 0), "{q:?}");
                by_frame += 1;
            }
            // the points on the shared edge are in both planes; the planes are not one
            assert_eq!(check([s(1), s(6), s(2), s(7)]), (true, 0));
            let (given, exact) = check([s(0), s(1), s(2), s(5)]);
            assert!(!given && exact != 0);
            edge += 1;
            // the rounded point is not taken for one of the plane
            let (given, exact) = check([s(5), s(10), s(15), s(21)]);
            if round % 2 == 0 {
                assert!(!given);
                rounded_off += (exact != 0) as u32;
            } else {
                assert_eq!((given, exact), (true, 0));
                by_level += 1;
            }
            for _ in 0..20 {
                check(std::array::from_fn(|_| v.from_id((lcg(&mut r) * total as f64) as u32)));
            }
        }
        assert!(by_frame == 1600 && edge == 400 && by_level == 200 && rounded_off > 100, "{by_frame} {edge} {by_level} {rounded_off}");
    }

    #[test]
    fn diametral_and_equatorial_balls() {
        let input: Vec<P3> = vec![[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [1.0, 1.0, 1.4142], [1.0, 1.0, 1.4143],
                                  [2.0, 2.0, 0.0], [1.0, 0.0, 0.5], [1.0, 0.0, 1.0], [3.0, 0.0, 0.0]];
        let m = Mixed::new(&input, &[]);
        let p = Pt::In;
        // equatorial ball of (0,0,0), (2,0,0), (0,2,0): centre (1,1,0), radius^2 = 2
        assert_eq!(m.equatorial_sign(p(3), p(0), p(1), p(2)), -1);
        assert_eq!(m.equatorial_sign(p(4), p(0), p(1), p(2)), 1);
        assert_eq!(m.equatorial_sign(p(5), p(0), p(1), p(2)), 0, "(2,2,0) is on the circle");
        assert_eq!(m.equatorial_sign(p(5), p(0), p(2), p(1)), 0, "orientation does not matter");
        assert_eq!(m.equatorial_sign(p(3), p(1), p(2), p(0)), -1, "nor the vertex order");
        // diametral ball of (0,0,0)-(2,0,0): centre (1,0,0), radius 1
        assert!(m.in_diametral_ball(p(6), p(0), p(1)));
        assert!(!m.in_diametral_ball(p(7), p(0), p(1)), "on the sphere is not inside");
        assert!(!m.in_diametral_ball(p(8), p(0), p(1)));
        // F points: the equatorial test on a scaled oblique triangle against f64 where
        // the margin is large
        let mut s = 3u64;
        let mut checked = 0;
        for _ in 0..2000 {
            let tri: Vec<P3> = (0..3).map(|_| [lcg(&mut s) * 4.0, lcg(&mut s) * 4.0, lcg(&mut s) * 4.0]).collect();
            let q = [lcg(&mut s) * 4.0, lcg(&mut s) * 4.0, lcg(&mut s) * 4.0];
            let input: Vec<P3> = vec![tri[0], tri[1], tri[2], q];
            let m = Mixed::new(&input, &[]);
            let sub = |x: P3, y: P3| [x[0] - y[0], x[1] - y[1], x[2] - y[2]];
            let dot = |x: P3, y: P3| x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
            let cr = |x: P3, y: P3| [x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]];
            let (u, w) = (sub(tri[1], tri[0]), sub(tri[2], tri[0]));
            let nv = cr(u, w);
            let nn = dot(nv, nv);
            let off = [0, 1, 2].map(|k| (dot(u, u) * cr(w, nv)[k] + dot(w, w) * cr(nv, u)[k]) / (2.0 * nn));
            let o = [tri[0][0] + off[0], tri[0][1] + off[1], tri[0][2] + off[2]];
            let (d, r2) = (dot(sub(q, o), sub(q, o)), dot(off, off));
            if (d - r2).abs() > 1e-6 * r2.max(1.0) && nn > 1e-6 {
                let want = if d < r2 { -1 } else { 1 };
                assert_eq!(m.equatorial_sign(Pt::In(3), Pt::In(0), Pt::In(1), Pt::In(2)), want);
                checked += 1;
            }
        }
        assert!(checked > 1500);
    }

    #[test]
    fn exact_double_points_take_the_double_predicates() {
        // segment points with t a power of two between small-integer ends are exact
        // doubles: their cached interval is a point and orient3d/insphere decide them as
        // the exact double predicates, with the signs of the uncached mixed path
        let mut sd = 7u64;
        let input: Vec<P3> = (0..8).map(|_| std::array::from_fn(|_| (lcg(&mut sd) * 16.0).floor())).collect();
        let mut mp = MixedPoints::new(input.clone());
        let mut s = Vec::new();
        for k in 0..12u32 {
            let sp = SPoint::seg(k % 8, (k * 3 + 1) % 8, 0.5f64.powi(1 + (k % 3) as i32));
            if sp.a == sp.b { continue; }
            mp.push(sp);
            s.push(sp);
        }
        let plain = Mixed::new(&input, &s);
        let cached = mp.view();
        let (mut n1, mut n2) = (MixedCounters::default(), MixedCounters::default());
        let n = (input.len() + s.len()) as u32;
        let mut points = 0;
        for k in 0..s.len() {
            if mp.siv[k].iter().all(|c| c.lo == c.hi) { points += 1; }
        }
        assert!(points > 0);
        for i in 0..400u64 {
            let v: [u32; 5] = std::array::from_fn(|j| ((i * 7 + j as u64 * 13 + i * i) % n as u64) as u32);
            let q4 = [v[0], v[1], v[2], v[3]].map(|x| plain.from_id(x));
            assert_eq!(plain.orient3d(q4, &mut n1), cached.orient3d(q4, &mut n2));
            let q5 = v.map(|x| plain.from_id(x));
            assert_eq!(plain.insphere(q5, &mut n1), cached.insphere(q5, &mut n2));
        }
    }
}
