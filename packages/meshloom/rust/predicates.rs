// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0

//! Exact geometric predicates on IEEE doubles.
//!
//! Each predicate first evaluates its determinant in doubles and accepts the sign
//! when it exceeds the static error bound of Shewchuk (1997, stage A). Otherwise it
//! evaluates the determinant exactly with floating-point expansions (two-sum,
//! Dekker two-product without FMA, expansion sum and scaling with zero
//! elimination; Shewchuk 1997, section 2). Exactness needs every coordinate in
//! [`in_domain`]; callers check that once per input.
//!
//! Sign conventions:
//! * `orient3d(a, b, c, d) = det[b - a, c - a, d - a]`, positive for a positively
//!   oriented tetrahedron;
//! * `insphere(a, b, c, d, e) > 0` when e is strictly inside the sphere through
//!   a, b, c, d and `orient3d(a, b, c, d) > 0` (the sign flips with the orientation);
//! * `incircle3d(a, b, c, d) > 0` for coplanar points when d is strictly inside the
//!   circle through a, b, c (no projection: circles are not kept by projections).

use std::cmp::Ordering;
use std::hint::black_box;

pub type P3 = [f64; 3];

/// Coordinates with |x| in [2^-120, 2^120] or zero keep every exact evaluation free
/// of underflow and overflow: products have degree at most 6 and every component is
/// a multiple of 2^(6 L) with L >= -172, and every Dekker split stays below 2^996.
pub const DOMAIN_MIN: f64 = 7.523163845262640e-37; // 2^-120
pub const DOMAIN_MAX: f64 = 1.329227995784916e36; // 2^120

pub fn in_domain(x: f64) -> bool {
    x == 0.0 || (x.abs() >= DOMAIN_MIN && x.abs() <= DOMAIN_MAX)
}

/// The arithmetic the predicates assume: round to nearest even, gradual underflow
/// (no flush-to-zero or denormals-are-zero). Another extension in the process can
/// change the FP state, so the kernel probes it at every entry.
pub fn fp_environment_ok() -> bool {
    let one = black_box(1.0f64);
    let e = black_box(f64::EPSILON); // 2^-52
    let tiny = black_box(f64::from_bits(1)); // smallest subnormal
    let subnormals = tiny * one != 0.0 && black_box(f64::MIN_POSITIVE) / black_box(2.0) != 0.0;
    let nearest = one + e * 0.5 == one && one + e * 0.75 == one + e && -one - e * 0.75 == -one - e
        && one + e * 0.25 == one;
    let (p, err) = two_product(black_box(1.0 + f64::EPSILON), black_box(1.0 + f64::EPSILON));
    let dekker = p == 1.0 + 2.0 * f64::EPSILON && err == f64::EPSILON * f64::EPSILON;
    subnormals && nearest && dekker
}

// ---------------------------------------------------------------- error-free transforms

#[inline(always)]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let x = a + b;
    let bv = x - a;
    let av = x - bv;
    (x, (a - av) + (b - bv))
}

#[inline(always)]
fn fast_two_sum(a: f64, b: f64) -> (f64, f64) {
    // |a| >= |b| or a == 0
    let x = a + b;
    (x, b - (x - a))
}

#[inline(always)]
fn two_diff(a: f64, b: f64) -> (f64, f64) {
    let x = a - b;
    let bv = a - x;
    let av = x + bv;
    (x, (a - av) + (bv - b))
}

/// p = fl(a*b), a*b = p + e exactly (Dekker splitting, no FMA).
#[inline(always)]
pub fn two_product(a: f64, b: f64) -> (f64, f64) {
    const SPLITTER: f64 = 134_217_729.0; // 2^27 + 1
    let p = a * b;
    let split = |x: f64| {
        let c = SPLITTER * x;
        let hi = c - (c - x);
        (hi, x - hi)
    };
    let (ah, al) = split(a);
    let (bh, bl) = split(b);
    let e = ((ah * bh - p) + ah * bl + al * bh) + al * bl;
    (p, e)
}

// ---------------------------------------------------------------- expansions

/// A nonoverlapping expansion, components in increasing magnitude, zero-free except
/// that the zero expansion is `[0.0]`.
#[derive(Clone, Debug)]
pub struct Expansion(Vec<f64>);

/// fast_expansion_sum_zeroelim (Shewchuk 1997, Fig. 8 with zero elimination) of two
/// nonempty expansions into h (at least e.len() + f.len() long); returns h's length.
fn sum_into(e: &[f64], f: &[f64], h: &mut [f64]) -> usize {
    let mut n = 0usize;
    let (mut ei, mut fi) = (0usize, 0usize);
    let mut enow = e[0];
    let mut fnow = f[0];
    let mut q;
    if (fnow > enow) == (fnow > -enow) {
        q = enow;
        ei += 1;
        enow = if ei < e.len() { e[ei] } else { 0.0 };
    } else {
        q = fnow;
        fi += 1;
        fnow = if fi < f.len() { f[fi] } else { 0.0 };
    }
    if ei < e.len() && fi < f.len() {
        let (qn, hh) = if (fnow > enow) == (fnow > -enow) {
            let r = fast_two_sum(enow, q);
            ei += 1;
            enow = if ei < e.len() { e[ei] } else { 0.0 };
            r
        } else {
            let r = fast_two_sum(fnow, q);
            fi += 1;
            fnow = if fi < f.len() { f[fi] } else { 0.0 };
            r
        };
        q = qn;
        if hh != 0.0 {
            h[n] = hh;
            n += 1;
        }
        while ei < e.len() && fi < f.len() {
            let (qn, hh) = if (fnow > enow) == (fnow > -enow) {
                let r = two_sum(q, enow);
                ei += 1;
                enow = if ei < e.len() { e[ei] } else { 0.0 };
                r
            } else {
                let r = two_sum(q, fnow);
                fi += 1;
                fnow = if fi < f.len() { f[fi] } else { 0.0 };
                r
            };
            q = qn;
            if hh != 0.0 {
                h[n] = hh;
                n += 1;
            }
        }
    }
    while ei < e.len() {
        let (qn, hh) = two_sum(q, enow);
        ei += 1;
        enow = if ei < e.len() { e[ei] } else { 0.0 };
        q = qn;
        if hh != 0.0 {
            h[n] = hh;
            n += 1;
        }
    }
    while fi < f.len() {
        let (qn, hh) = two_sum(q, fnow);
        fi += 1;
        fnow = if fi < f.len() { f[fi] } else { 0.0 };
        q = qn;
        if hh != 0.0 {
            h[n] = hh;
            n += 1;
        }
    }
    if q != 0.0 || n == 0 {
        h[n] = q;
        n += 1;
    }
    n
}

/// scale_expansion_zeroelim (Shewchuk 1997, Fig. 13 with zero elimination) of a nonempty
/// expansion into h (at least 2 e.len() long); returns h's length.
fn scale_into(e: &[f64], b: f64, h: &mut [f64]) -> usize {
    let mut n = 0usize;
    let (mut q, hh) = two_product(e[0], b);
    if hh != 0.0 {
        h[n] = hh;
        n += 1;
    }
    for &ei in &e[1..] {
        let (p1, p0) = two_product(ei, b);
        let (sum, hh) = two_sum(q, p0);
        if hh != 0.0 {
            h[n] = hh;
            n += 1;
        }
        let (qn, hh) = fast_two_sum(p1, sum);
        q = qn;
        if hh != 0.0 {
            h[n] = hh;
            n += 1;
        }
    }
    if q != 0.0 || n == 0 {
        h[n] = q;
        n += 1;
    }
    n
}

/// x * y for expansions of at most two components each, into h (8 long).
fn mul2_into(x: &[f64], y: &[f64], h: &mut [f64; 8]) -> usize {
    let mut a = [0.0; 4];
    let na = scale_into(x, y[0], &mut a);
    if y.len() == 1 {
        h[..na].copy_from_slice(&a[..na]);
        return na;
    }
    let mut b = [0.0; 4];
    let nb = scale_into(x, y[1], &mut b);
    sum_into(&a[..na], &b[..nb], h)
}

/// Exact orient3d on the stack: the same determinant as det3_exact on the differences,
/// with every intermediate expansion in a fixed array (at most 192 components).
fn orient3d_exact_stack(a: &P3, b: &P3, c: &P3, d: &P3) -> i8 {
    let diff = |p: &P3, k: usize| -> ([f64; 2], usize) {
        let (x, y) = two_diff(p[k], a[k]);
        if y != 0.0 { ([y, x], 2) } else { ([x, 0.0], 1) }
    };
    let u: [([f64; 2], usize); 3] = std::array::from_fn(|k| diff(b, k));
    let v: [([f64; 2], usize); 3] = std::array::from_fn(|k| diff(c, k));
    let w: [([f64; 2], usize); 3] = std::array::from_fn(|k| diff(d, k));
    // minor (i, j): v_i w_j - v_j w_i
    let minor = |i: usize, j: usize, h: &mut [f64; 16]| -> usize {
        let (mut p, mut q) = ([0.0; 8], [0.0; 8]);
        let np = mul2_into(&v[i].0[..v[i].1], &w[j].0[..w[j].1], &mut p);
        let nq = mul2_into(&v[j].0[..v[j].1], &w[i].0[..w[i].1], &mut q);
        for x in &mut q[..nq] {
            *x = -*x;
        }
        sum_into(&p[..np], &q[..nq], h)
    };
    // u_k times the minor of the other two rows, k = 0, 1, 2 as in det3_exact
    let term = |k: usize, h: &mut [f64; 64]| -> usize {
        let (i, j) = [(1, 2), (2, 0), (0, 1)][k];
        let mut m = [0.0; 16];
        let nm = minor(i, j, &mut m);
        let mut a = [0.0; 32];
        let na = scale_into(&m[..nm], u[k].0[0], &mut a);
        if u[k].1 == 1 {
            h[..na].copy_from_slice(&a[..na]);
            return na;
        }
        let mut b = [0.0; 32];
        let nb = scale_into(&m[..nm], u[k].0[1], &mut b);
        sum_into(&a[..na], &b[..nb], h)
    };
    let (mut t0, mut t1, mut t2) = ([0.0; 64], [0.0; 64], [0.0; 64]);
    let n0 = term(0, &mut t0);
    let n1 = term(1, &mut t1);
    let n2 = term(2, &mut t2);
    let mut s01 = [0.0; 128];
    let n01 = sum_into(&t0[..n0], &t1[..n1], &mut s01);
    let mut all = [0.0; 192];
    let n = sum_into(&s01[..n01], &t2[..n2], &mut all);
    let top = all[n - 1];
    if top > 0.0 { 1 } else if top < 0.0 { -1 } else { 0 }
}

impl Expansion {
    fn diff(a: f64, b: f64) -> Self {
        let (x, y) = two_diff(a, b);
        if y != 0.0 { Expansion(vec![y, x]) } else { Expansion(vec![x]) }
    }

    fn sum(a: f64, b: f64) -> Self {
        let (x, y) = two_sum(a, b);
        if y != 0.0 { Expansion(vec![y, x]) } else { Expansion(vec![x]) }
    }

    /// Sign of the value: the sign of the largest component.
    pub fn sign(&self) -> i8 {
        let top = *self.0.last().unwrap();
        if top > 0.0 { 1 } else if top < 0.0 { -1 } else { 0 }
    }

    fn neg(&self) -> Self {
        Expansion(self.0.iter().map(|x| -x).collect())
    }

    /// fast_expansion_sum_zeroelim (Shewchuk 1997, Fig. 8 with zero elimination).
    fn add(&self, f: &Expansion) -> Self {
        let mut h = vec![0.0; self.0.len() + f.0.len()];
        let n = sum_into(&self.0, &f.0, &mut h);
        h.truncate(n);
        Expansion(h)
    }

    fn sub(&self, f: &Expansion) -> Self {
        self.add(&f.neg())
    }

    /// scale_expansion_zeroelim (Shewchuk 1997, Fig. 13 with zero elimination).
    fn scale(&self, b: f64) -> Self {
        let mut h = vec![0.0; 2 * self.0.len()];
        let n = scale_into(&self.0, b, &mut h);
        h.truncate(n);
        Expansion(h)
    }

    fn mul(&self, f: &Expansion) -> Self {
        let mut acc = self.scale(f.0[0]);
        for &fj in &f.0[1..] {
            acc = acc.add(&self.scale(fj));
        }
        acc
    }
}

fn diff3(p: &P3, q: &P3) -> [Expansion; 3] {
    [Expansion::diff(p[0], q[0]), Expansion::diff(p[1], q[1]), Expansion::diff(p[2], q[2])]
}

fn det3_exact(u: &[Expansion; 3], v: &[Expansion; 3], w: &[Expansion; 3]) -> Expansion {
    // u . (v x w)
    let m0 = v[1].mul(&w[2]).sub(&v[2].mul(&w[1]));
    let m1 = v[2].mul(&w[0]).sub(&v[0].mul(&w[2]));
    let m2 = v[0].mul(&w[1]).sub(&v[1].mul(&w[0]));
    u[0].mul(&m0).add(&u[1].mul(&m1)).add(&u[2].mul(&m2))
}

fn cross_exact(u: &[Expansion; 3], v: &[Expansion; 3]) -> [Expansion; 3] {
    [
        u[1].mul(&v[2]).sub(&u[2].mul(&v[1])),
        u[2].mul(&v[0]).sub(&u[0].mul(&v[2])),
        u[0].mul(&v[1]).sub(&u[1].mul(&v[0])),
    ]
}

fn dot_exact(u: &[Expansion; 3], v: &[Expansion; 3]) -> Expansion {
    u[0].mul(&v[0]).add(&u[1].mul(&v[1])).add(&u[2].mul(&v[2]))
}

// ---------------------------------------------------------------- statistics

/// How often each predicate needed its exact stage (V15 counters).
#[derive(Clone, Copy, Debug, Default)]
pub struct Counters {
    pub orient3d: u64,
    pub orient3d_exact: u64,
    pub insphere: u64,
    pub insphere_exact: u64,
    pub insphere_sos: u64,
}

// ---------------------------------------------------------------- orient3d

const EPS: f64 = 1.1102230246251565e-16; // 2^-53
const O3D_ERRBOUND_A: f64 = (7.0 + 56.0 * EPS) * EPS;
const ISP_ERRBOUND_A: f64 = (16.0 + 224.0 * EPS) * EPS;

pub fn orient3d_exact(a: &P3, b: &P3, c: &P3, d: &P3) -> i8 {
    orient3d_exact_stack(a, b, c, d)
}

/// Sign of det[b - a, c - a, d - a].
#[inline]
pub fn orient3d(a: &P3, b: &P3, c: &P3, d: &P3, n: &mut Counters) -> i8 {
    n.orient3d += 1;
    let (ux, uy, uz) = (b[0] - a[0], b[1] - a[1], b[2] - a[2]);
    let (vx, vy, vz) = (c[0] - a[0], c[1] - a[1], c[2] - a[2]);
    let (wx, wy, wz) = (d[0] - a[0], d[1] - a[1], d[2] - a[2]);
    let vywz = vy * wz;
    let vzwy = vz * wy;
    let vzwx = vz * wx;
    let vxwz = vx * wz;
    let vxwy = vx * wy;
    let vywx = vy * wx;
    let det = ux * (vywz - vzwy) + uy * (vzwx - vxwz) + uz * (vxwy - vywx);
    let permanent = (vywz.abs() + vzwy.abs()) * ux.abs() + (vzwx.abs() + vxwz.abs()) * uy.abs()
        + (vxwy.abs() + vywx.abs()) * uz.abs();
    let bound = O3D_ERRBOUND_A * permanent;
    if det > bound {
        return 1;
    }
    if -det > bound {
        return -1;
    }
    n.orient3d_exact += 1;
    orient3d_exact(a, b, c, d)
}

// ---------------------------------------------------------------- insphere

/// det3 of three rows of two-component expansions on the stack (at most 192
/// components), as `orient3d_exact_stack` computes it on differences.
fn det3_stack(u: &[([f64; 2], usize); 3], v: &[([f64; 2], usize); 3], w: &[([f64; 2], usize); 3],
              out: &mut [f64; 192]) -> usize {
    let minor = |i: usize, j: usize, h: &mut [f64; 16]| -> usize {
        let (mut p, mut q) = ([0.0; 8], [0.0; 8]);
        let np = mul2_into(&v[i].0[..v[i].1], &w[j].0[..w[j].1], &mut p);
        let nq = mul2_into(&v[j].0[..v[j].1], &w[i].0[..w[i].1], &mut q);
        for x in &mut q[..nq] {
            *x = -*x;
        }
        sum_into(&p[..np], &q[..nq], h)
    };
    let term = |k: usize, h: &mut [f64; 64]| -> usize {
        let (i, j) = [(1, 2), (2, 0), (0, 1)][k];
        let mut m = [0.0; 16];
        let nm = minor(i, j, &mut m);
        let mut a = [0.0; 32];
        let na = scale_into(&m[..nm], u[k].0[0], &mut a);
        if u[k].1 == 1 {
            h[..na].copy_from_slice(&a[..na]);
            return na;
        }
        let mut b = [0.0; 32];
        let nb = scale_into(&m[..nm], u[k].0[1], &mut b);
        sum_into(&a[..na], &b[..nb], h)
    };
    let (mut t0, mut t1, mut t2) = ([0.0; 64], [0.0; 64], [0.0; 64]);
    let n0 = term(0, &mut t0);
    let n1 = term(1, &mut t1);
    let n2 = term(2, &mut t2);
    let mut s01 = [0.0; 128];
    let n01 = sum_into(&t0[..n0], &t1[..n1], &mut s01);
    sum_into(&s01[..n01], &t2[..n2], out)
}

const INSPHERE_CAP: usize = 2048;

/// The product of two expansions into h (capacity INSPHERE_CAP), or None when it
/// could exceed it. `acc` and `tmp` are work space (their contents are not read).
fn mul_into(x: &[f64], y: &[f64], h: &mut [f64; INSPHERE_CAP], acc: &mut [f64; INSPHERE_CAP],
            tmp: &mut [f64; 2 * 192]) -> Option<usize> {
    let mut n = 0usize;
    for &c in x {
        if 2 * y.len() > tmp.len() || n + 2 * y.len() > INSPHERE_CAP {
            return None;
        }
        let nt = scale_into(y, c, tmp);
        if n == 0 {
            acc[..nt].copy_from_slice(&tmp[..nt]);
            n = nt;
        } else {
            n = sum_into(&acc[..n], &tmp[..nt], h);
            acc[..n].copy_from_slice(&h[..n]);
        }
    }
    h[..n].copy_from_slice(&acc[..n]);
    Some(n)
}

/// Work space of `insphere_exact_stack`, one per thread, made (and zeroed) once: the
/// expansions are written before they are read, so zeroing them on every call (some
/// 190 KB) only cost time.
struct InsphereScratch {
    t: [Box<[f64; INSPHERE_CAP]>; 4],
    x: Box<[f64; INSPHERE_CAP]>,
    y: Box<[f64; INSPHERE_CAP]>,
    z: Box<[f64; INSPHERE_CAP]>,
    acc: Box<[f64; INSPHERE_CAP]>,
    tmp: [f64; 2 * 192],
}

/// A zeroed expansion on the heap (never on the stack: some threads' stacks are small).
fn zeroed_cap() -> Box<[f64; INSPHERE_CAP]> {
    vec![0.0; INSPHERE_CAP].into_boxed_slice().try_into().expect("INSPHERE_CAP entries")
}

thread_local! {
    static INSPHERE_SCRATCH: std::cell::RefCell<InsphereScratch> = std::cell::RefCell::new(InsphereScratch {
        t: std::array::from_fn(|_| zeroed_cap()),
        x: zeroed_cap(),
        y: zeroed_cap(),
        z: zeroed_cap(),
        acc: zeroed_cap(),
        tmp: [0.0; 2 * 192],
    });
}

/// insphere_exact without heap expansions while they fit in fixed arrays (the usual
/// case: zero elimination keeps them short); None otherwise.
fn insphere_exact_stack(a: &P3, b: &P3, c: &P3, d: &P3, e: &P3) -> Option<i8> {
    let diff = |p: &P3, k: usize| -> ([f64; 2], usize) {
        let (x, y) = two_diff(p[k], e[k]);
        if y != 0.0 { ([y, x], 2) } else { ([x, 0.0], 1) }
    };
    let rows: [[([f64; 2], usize); 3]; 4] = [a, b, c, d].map(|p| std::array::from_fn(|k| diff(p, k)));
    let lift = |r: &[([f64; 2], usize); 3], h: &mut [f64; 24]| -> usize {
        let mut sq = [[0.0; 8]; 3];
        let ns: [usize; 3] = std::array::from_fn(|k| { let x = &r[k].0[..r[k].1]; mul2_into(x, x, &mut sq[k]) });
        let mut s01 = [0.0; 16];
        let n01 = sum_into(&sq[0][..ns[0]], &sq[1][..ns[1]], &mut s01);
        sum_into(&s01[..n01], &sq[2][..ns[2]], h)
    };
    INSPHERE_SCRATCH.with(|w| {
        let w = &mut *w.borrow_mut();
        // term i: lift_i times det3 of the other rows
        let mut nt = [0usize; 4];
        for i in 0..4 {
            let others = [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]][i];
            let mut det = [0.0; 192];
            let nd = det3_stack(&rows[others[0]], &rows[others[1]], &rows[others[2]], &mut det);
            let mut l = [0.0; 24];
            let nl = lift(&rows[i], &mut l);
            nt[i] = mul_into(&l[..nl], &det[..nd], &mut *w.t[i], &mut *w.acc, &mut w.tmp)?;
        }
        let t = &mut w.t;
        // det4 = t1 - t0 + t3 - t2 (as insphere_exact); the value's sign is negated
        for i in [0, 2] {
            for x in &mut t[i][..nt[i]] {
                *x = -*x;
            }
        }
        if nt[1] + nt[0] > INSPHERE_CAP || nt[3] + nt[2] > INSPHERE_CAP {
            return None;
        }
        let (x, y) = (&mut *w.x, &mut *w.y);
        let nx = sum_into(&t[1][..nt[1]], &t[0][..nt[0]], x);
        let ny = sum_into(&t[3][..nt[3]], &t[2][..nt[2]], y);
        if nx + ny > 2 * INSPHERE_CAP {
            return None;
        }
        let top = if nx + ny <= INSPHERE_CAP {
            let z = &mut *w.z;
            let nz = sum_into(&x[..nx], &y[..ny], z);
            z[nz - 1]
        } else {
            let mut all = vec![0.0; nx + ny];
            let nz = sum_into(&x[..nx], &y[..ny], &mut all);
            all[nz - 1]
        };
        Some(if top > 0.0 { -1 } else if top < 0.0 { 1 } else { 0 })
    })
}

pub fn insphere_exact(a: &P3, b: &P3, c: &P3, d: &P3, e: &P3) -> i8 {
    if let Some(s) = insphere_exact_stack(a, b, c, d, e) {
        return s;
    }
    insphere_exact_heap(a, b, c, d, e)
}

fn insphere_exact_heap(a: &P3, b: &P3, c: &P3, d: &P3, e: &P3) -> i8 {
    // Shewchuk's determinant det[p - e, |p - e|^2] is positive for a point inside when
    // his orientation is positive, which is ours negated.
    let rows = [diff3(a, e), diff3(b, e), diff3(c, e), diff3(d, e)];
    let lift: Vec<Expansion> = rows.iter().map(|r| dot_exact(r, r)).collect();
    let m = |i: usize, j: usize, k: usize| det3_exact(&rows[i], &rows[j], &rows[k]);
    // det4 along the lifted column: sum_i (-1)^(i+3) lift_i det3(other rows)
    let det = lift[1].mul(&m(0, 2, 3)).sub(&lift[0].mul(&m(1, 2, 3)))
        .add(&lift[3].mul(&m(0, 1, 2)).sub(&lift[2].mul(&m(0, 1, 3))));
    -det.sign()
}

/// Sign of the insphere determinant (see the module notes).
#[inline]
pub fn insphere(a: &P3, b: &P3, c: &P3, d: &P3, e: &P3, n: &mut Counters) -> i8 {
    n.insphere += 1;
    let aex = a[0] - e[0];
    let bex = b[0] - e[0];
    let cex = c[0] - e[0];
    let dex = d[0] - e[0];
    let aey = a[1] - e[1];
    let bey = b[1] - e[1];
    let cey = c[1] - e[1];
    let dey = d[1] - e[1];
    let aez = a[2] - e[2];
    let bez = b[2] - e[2];
    let cez = c[2] - e[2];
    let dez = d[2] - e[2];

    let aexbey = aex * bey;
    let bexaey = bex * aey;
    let ab = aexbey - bexaey;
    let bexcey = bex * cey;
    let cexbey = cex * bey;
    let bc = bexcey - cexbey;
    let cexdey = cex * dey;
    let dexcey = dex * cey;
    let cd = cexdey - dexcey;
    let dexaey = dex * aey;
    let aexdey = aex * dey;
    let da = dexaey - aexdey;
    let aexcey = aex * cey;
    let cexaey = cex * aey;
    let ac = aexcey - cexaey;
    let bexdey = bex * dey;
    let dexbey = dex * bey;
    let bd = bexdey - dexbey;

    let abc = aez * bc - bez * ac + cez * ab;
    let bcd = bez * cd - cez * bd + dez * bc;
    let cda = cez * da + dez * ac + aez * cd;
    let dab = dez * ab + aez * bd + bez * da;

    let alift = aex * aex + aey * aey + aez * aez;
    let blift = bex * bex + bey * bey + bez * bez;
    let clift = cex * cex + cey * cey + cez * cez;
    let dlift = dex * dex + dey * dey + dez * dez;

    let det = (dlift * abc - clift * dab) + (blift * cda - alift * bcd);

    let (aez, bez, cez, dez) = (aez.abs(), bez.abs(), cez.abs(), dez.abs());
    let (aexbey, bexaey, bexcey, cexbey) = (aexbey.abs(), bexaey.abs(), bexcey.abs(), cexbey.abs());
    let (cexdey, dexcey, dexaey, aexdey) = (cexdey.abs(), dexcey.abs(), dexaey.abs(), aexdey.abs());
    let (aexcey, cexaey, bexdey, dexbey) = (aexcey.abs(), cexaey.abs(), bexdey.abs(), dexbey.abs());
    let permanent = ((cexdey + dexcey) * bez + (dexbey + bexdey) * cez + (bexcey + cexbey) * dez) * alift
        + ((dexaey + aexdey) * cez + (aexcey + cexaey) * dez + (cexdey + dexcey) * aez) * blift
        + ((aexbey + bexaey) * dez + (bexdey + dexbey) * aez + (dexaey + aexdey) * bez) * clift
        + ((bexcey + cexbey) * aez + (cexaey + aexcey) * bez + (aexbey + bexaey) * cez) * dlift;
    let bound = ISP_ERRBOUND_A * permanent;
    if det > bound {
        return -1;
    }
    if -det > bound {
        return 1;
    }
    n.insphere_exact += 1;
    insphere_exact(a, b, c, d, e)
}

/// insphere with ties broken by Simulation of Simplicity: the lifted coordinate of
/// the point with global index i is raised by eps^(N - i), so the highest index
/// carries the largest perturbation. Requires distinct points and
/// orient3d(a, b, c, d) != 0; then it never returns 0.
pub fn insphere_sos(p: [&P3; 5], ids: [u32; 5], n: &mut Counters) -> i8 {
    let s = insphere(p[0], p[1], p[2], p[3], p[4], n);
    if s != 0 {
        return s;
    }
    n.insphere_sos += 1;
    let mut order = [0usize, 1, 2, 3, 4];
    order.sort_unstable_by(|&i, &j| ids[j].cmp(&ids[i]));
    for &k in &order {
        // cofactor of the lifted entry of row k in det5[p, |p|^2, 1] is
        // (-1)^k orient3d(the other four in order); insphere = -det5
        let mut q = [p[0]; 4];
        let mut m = 0;
        for (r, pr) in p.iter().enumerate() {
            if r != k {
                q[m] = pr;
                m += 1;
            }
        }
        let o = orient3d(q[0], q[1], q[2], q[3], n);
        if o != 0 {
            return if k % 2 == 0 { -o } else { o };
        }
    }
    0
}

// ---------------------------------------------------------------- in-plane incircle

/// For coplanar a, b, c, d: positive when d is strictly inside the circle through
/// a, b, c. Evaluated exactly as
/// -(|u|^2 (v x w).n - |v|^2 (u x w).n + |w|^2 (u x v).n) with u = b - a, v = c - a,
/// w = d - a and n = u x v: |n| times the 2D determinant det[u, v, w; lifted] in the
/// plane with abc counter-clockwise, which is negative inside. Zero when abc is collinear.
pub fn incircle3d(a: &P3, b: &P3, c: &P3, d: &P3) -> i8 {
    let u = diff3(b, a);
    let v = diff3(c, a);
    let w = diff3(d, a);
    let nrm = cross_exact(&u, &v);
    let uu = dot_exact(&u, &u);
    let vv = dot_exact(&v, &v);
    let ww = dot_exact(&w, &w);
    let t1 = uu.mul(&dot_exact(&cross_exact(&v, &w), &nrm));
    let t2 = vv.mul(&dot_exact(&cross_exact(&u, &w), &nrm));
    let t3 = ww.mul(&dot_exact(&nrm, &nrm));
    -t1.sub(&t2).add(&t3).sign()
}

// ---------------------------------------------------------------- in-plane predicates

/// The two coordinates kept when `axis` is dropped, in cyclic order, so that the 2D
/// orientation equals component `axis` of the 3D normal (b - a) x (c - a).
#[inline]
pub fn kept_axes(axis: usize) -> (usize, usize) {
    match axis {
        0 => (1, 2),
        1 => (2, 0),
        _ => (0, 1),
    }
}

const CCW_ERRBOUND_A: f64 = (3.0 + 16.0 * EPS) * EPS;

/// Sign of component `axis` of (b - a) x (c - a): the orientation of a, b, c projected
/// along `axis`. Projection is affine and one-to-one on any plane whose normal has a
/// nonzero `axis` component, so it keeps orientation (up to that component's sign).
pub fn orient2d_proj(axis: usize, a: &P3, b: &P3, c: &P3) -> i8 {
    let (i, j) = kept_axes(axis);
    let detleft = (a[i] - c[i]) * (b[j] - c[j]);
    let detright = (a[j] - c[j]) * (b[i] - c[i]);
    let det = detleft - detright;
    let bound = CCW_ERRBOUND_A * (detleft.abs() + detright.abs());
    if det > bound {
        return 1;
    }
    if -det > bound {
        return -1;
    }
    let u = [Expansion::diff(b[i], a[i]), Expansion::diff(b[j], a[j])];
    let v = [Expansion::diff(c[i], a[i]), Expansion::diff(c[j], a[j])];
    u[0].mul(&v[1]).sub(&u[1].mul(&v[0])).sign()
}

/// In-plane circle test for coplanar points: with a, b, c counter-clockwise in the
/// projection along `axis`, positive when d is strictly inside the circle through a, b,
/// c. It is det[u_k - u_d, v_k - v_d, |p_k|^2 - |p_d|^2] over k = a, b, c with (u, v)
/// the projected coordinates and |p|^2 the 3D squared norm: for points on one plane
/// that equals the square of the projection's determinant times the true in-plane
/// incircle determinant, so the sign is exact without forming a plane basis. Exact,
/// degree 4.
pub fn incircle_plane(axis: usize, a: &P3, b: &P3, c: &P3, d: &P3) -> i8 {
    if let Some(s) = incircle_plane_filter(axis, a, b, c, d) {
        return s;
    }
    incircle_plane_exact(axis, a, b, c, d)
}

/// [`incircle_plane`] by exact evaluation alone.
pub(crate) fn incircle_plane_exact(axis: usize, a: &P3, b: &P3, c: &P3, d: &P3) -> i8 {
    let (i, j) = kept_axes(axis);
    let row = |p: &P3| {
        let mut w = Expansion::diff(p[0], d[0]).mul(&Expansion::sum(p[0], d[0]));
        for k in 1..3 {
            w = w.add(&Expansion::diff(p[k], d[k]).mul(&Expansion::sum(p[k], d[k])));
        }
        [Expansion::diff(p[i], d[i]), Expansion::diff(p[j], d[j]), w]
    };
    det3_exact(&row(a), &row(b), &row(c)).sign()
}

/// The floating-point evaluation of [`incircle_plane`]'s determinant with a forward
/// error bound: `Some(sign)` when the computed value is larger in magnitude than the
/// bound, so the sign is the exact one; `None` otherwise (the exact evaluation decides).
///
/// With u = 2^-53 and no underflow (coordinates in the kernel's domain keep every
/// difference, sum and the products of the lifted column above 2^-1022 unless zero),
/// each lifted entry w = sum_k (p_k - d_k)(p_k + d_k) is computed within gamma_5 W,
/// W = sum_k |(p_k - d_k)(p_k + d_k)|, and each of the six terms of the cofactor
/// expansion x (y w' - y' w) carries at most seven roundings, so the error is below
/// (gamma_7 + gamma_5 (1 + gamma_7)) P <= 12.01 u P with P = sum over the six terms of
/// |x y| W. P is computed in floating point from the computed |x|, |y|, W, within a
/// factor (1 + gamma_12); 16 u P-hat covers both, and P-hat itself cannot underflow
/// (each nonzero |x y| W is at least 2^-688). The products y w' of a cancelled w' can
/// underflow (an absolute error of at most 2^-1075 each), and that error is then
/// multiplied by x; differences and sums that underflow are exact. The absolute term
/// (1 + |x_a| + |x_b| + |x_c|) 2^-1016 covers this.
#[inline]
fn incircle_plane_filter(axis: usize, a: &P3, b: &P3, c: &P3, d: &P3) -> Option<i8> {
    let (i, j) = kept_axes(axis);
    let row = |p: &P3| {
        let t = [(p[0] - d[0]) * (p[0] + d[0]), (p[1] - d[1]) * (p[1] + d[1]), (p[2] - d[2]) * (p[2] + d[2])];
        [p[i] - d[i], p[j] - d[j], t[0] + t[1] + t[2], t[0].abs() + t[1].abs() + t[2].abs()]
    };
    let (ra, rb, rc) = (row(a), row(b), row(c));
    let det = ra[0] * (rb[1] * rc[2] - rc[1] * rb[2]) - rb[0] * (ra[1] * rc[2] - rc[1] * ra[2])
        + rc[0] * (ra[1] * rb[2] - rb[1] * ra[2]);
    let perm = ra[0].abs() * (rb[1].abs() * rc[3] + rc[1].abs() * rb[3])
        + rb[0].abs() * (ra[1].abs() * rc[3] + rc[1].abs() * ra[3])
        + rc[0].abs() * (ra[1].abs() * rb[3] + rb[1].abs() * ra[3]);
    let bound = 16.0 * EPS * perm + (1.0 + ra[0].abs() + rb[0].abs() + rc[0].abs()) * INCIRCLE_PLANE_ABS;
    if det > bound {
        Some(1)
    } else if -det > bound {
        Some(-1)
    } else {
        None
    }
}

/// 2^-1016: the absolute part of [`incircle_plane_filter`]'s bound.
const INCIRCLE_PLANE_ABS: f64 = 64.0 * f64::MIN_POSITIVE;

/// incircle_plane with ties broken by the same index-ordered perturbation as
/// [`insphere_sos`]: the lifted coordinate of the point with the largest index is
/// raised most. The perturbed sign is that of the first nonzero cofactor,
/// (-1)^k orient2d of the other three in order. Restricted to a plane, this is the
/// 3D perturbation, so facet triangulations agree with the tetrahedralization.
pub fn incircle_plane_sos(axis: usize, p: [&P3; 4], ids: [u32; 4]) -> i8 {
    let s = incircle_plane(axis, p[0], p[1], p[2], p[3]);
    if s != 0 {
        return s;
    }
    let mut order = [0usize, 1, 2, 3];
    order.sort_unstable_by(|&i, &j| ids[j].cmp(&ids[i]));
    for &k in &order {
        let mut q = [p[0]; 3];
        let mut m = 0;
        for (r, pr) in p.iter().enumerate() {
            if r != k {
                q[m] = pr;
                m += 1;
            }
        }
        let o = orient2d_proj(axis, q[0], q[1], q[2]);
        if o != 0 {
            return if k % 2 == 0 { o } else { -o };
        }
    }
    0
}

/// Exact sign of the signed area of a closed 2D polygon, sum of x_k y_(k+1) - x_(k+1) y_k.
pub fn polygon_area_sign(pts: &[[f64; 2]]) -> i8 {
    let mut acc = Expansion(vec![0.0]);
    for k in 0..pts.len() {
        let (a, b) = (pts[k], pts[(k + 1) % pts.len()]);
        let (p, e) = two_product(a[0], b[1]);
        let (q, f) = two_product(a[1], b[0]);
        acc = acc.add(&Expansion(vec![e, p])).sub(&Expansion(vec![f, q]));
    }
    acc.sign()
}

/// Exact signs of the three components of (b - a) x (c - a).
pub fn normal_signs(a: &P3, b: &P3, c: &P3) -> [i8; 3] {
    let n = cross_exact(&diff3(b, a), &diff3(c, a));
    [n[0].sign(), n[1].sign(), n[2].sign()]
}

/// True when a, b, c are exactly collinear (the cross product of b - a and c - a is 0).
pub fn collinear(a: &P3, b: &P3, c: &P3) -> bool {
    let u = diff3(b, a);
    let v = diff3(c, a);
    cross_exact(&u, &v).iter().all(|x| x.sign() == 0)
}

pub fn same_point(a: &P3, b: &P3) -> bool {
    a[0] == b[0] && a[1] == b[1] && a[2] == b[2]
}

pub fn lex_cmp(a: &P3, b: &P3) -> Ordering {
    a.iter().zip(b).map(|(x, y)| x.total_cmp(y)).find(|o| *o != Ordering::Equal).unwrap_or(Ordering::Equal)
}

#[cfg(test)]
mod tests {

    /// The stack insphere agrees with the heap one, on cospherical grid points (exact
    /// zeros), near-degenerate and random points.
    #[test]
    fn insphere_on_the_stack_equals_the_heap_version() {
        let mut s = 99u64;
        let mut lcg = || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut zeros = 0;
        for k in 0..30000 {
            let mut p = [[0.0; 3]; 5];
            for q in &mut p {
                for c in q.iter_mut() {
                    *c = match k % 3 {
                        0 => (lcg() * 4.0).floor() * 0.5 + 1.0,
                        1 => (lcg() * 4.0).floor() * 0.5 + 1.0 + (lcg() - 0.5) * 1e-14,
                        _ => lcg() * 1e3 - 500.0,
                    };
                }
            }
            let (a, b, c, d, e) = (&p[0], &p[1], &p[2], &p[3], &p[4]);
            let want = insphere_exact_heap(a, b, c, d, e);
            if let Some(got) = insphere_exact_stack(a, b, c, d, e) {
                assert_eq!(got, want, "{p:?}");
            }
            assert_eq!(insphere_exact(a, b, c, d, e), want);
            zeros += (want == 0) as u32;
        }
        assert!(zeros > 1000, "{zeros}");
    }

    use super::*;

    #[test]
    fn environment_probe_passes() {
        assert!(fp_environment_ok());
    }

    #[test]
    fn signs_follow_the_conventions() {
        let mut n = Counters::default();
        let (a, b, c, d) = ([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
        assert_eq!(orient3d(&a, &b, &c, &d, &mut n), 1);
        assert_eq!(orient3d(&a, &c, &b, &d, &mut n), -1);
        assert_eq!(insphere(&a, &b, &c, &d, &[0.25, 0.25, 0.25], &mut n), 1);
        assert_eq!(insphere(&a, &b, &c, &d, &[2.0, 2.0, 2.0], &mut n), -1);
        assert_eq!(insphere(&a, &b, &c, &d, &[1.0, 1.0, 1.0], &mut n), 0);
        assert_eq!(insphere_exact(&a, &b, &c, &d, &[0.25, 0.25, 0.25]), 1);
        assert_eq!(incircle3d(&b, &c, &d, &[0.3, 0.3, 0.4]), 1);
        assert_eq!(incircle3d(&b, &c, &d, &[-1.0, 1.0, 1.0]), -1);
    }

    /// The filtered in-plane circle test agrees with the exact evaluation: random points,
    /// points on a circle (cocircular up to rounding), nearly coincident points and the
    /// tilted plane z = x, on every dropped axis.
    #[test]
    fn incircle_plane_filter_agrees_with_exact() {
        let mut s = 0x9e37_79b9_7f4a_7c15u64;
        let mut rnd = || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        let embed = |axis: usize, tilted: bool, u: f64, v: f64| -> P3 {
            if tilted {
                return [u, v, u];
            }
            match axis {
                0 => [0.375, u, v],
                1 => [v, 0.375, u],
                _ => [u, v, 0.375],
            }
        };
        let (mut decided, mut total) = (0usize, 0usize);
        for round in 0..60_000 {
            let tilted = round % 4 == 3;
            let axis = if tilted { 0 } else { round % 3 };
            let kind = round % 5;
            let scale = [1.0, 1e-30, 1e30, 3.0e-7, 1.0][kind];
            let mut uv = [[0.0f64; 2]; 4];
            for q in uv.iter_mut() {
                match kind {
                    0 | 2 => *q = [rnd() * scale, rnd() * scale],
                    1 | 3 => {
                        let a = rnd() * std::f64::consts::TAU;
                        *q = [0.5 + scale * a.cos(), 0.25 + scale * a.sin()];
                    }
                    _ => {
                        let k = (rnd() * 64.0).floor();
                        let a = k * std::f64::consts::TAU / 64.0;
                        *q = [a.cos(), a.sin()];
                    }
                }
            }
            let p: Vec<P3> = uv.iter().map(|q| embed(axis, tilted, q[0], q[1])).collect();
            if p.iter().flatten().any(|x| !in_domain(*x)) {
                continue;
            }
            let ax = axis;
            let random = kind == 0 || kind == 2;
            total += random as usize;
            let exact = incircle_plane_exact(ax, &p[0], &p[1], &p[2], &p[3]);
            if let Some(f) = incircle_plane_filter(ax, &p[0], &p[1], &p[2], &p[3]) {
                decided += random as usize;
                assert_eq!(f, exact, "filter disagrees on {p:?} (axis {ax})");
            }
            assert_eq!(incircle_plane(ax, &p[0], &p[1], &p[2], &p[3]), exact);
        }
        // random points in general position: the filter decides nearly all
        assert!(decided * 100 > total * 95, "the filter decided only {decided} of {total} random cases");
    }
}
