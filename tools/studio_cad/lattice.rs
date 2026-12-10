// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! Lattice sampling of a face on a surface of revolution (CAD document version 7, section 8): a
//! cylinder, cone, sphere or torus face is sampled from a staggered equilateral lattice laid in
//! its parameters, the angle about the axis and the arc length along the meridian, with sides of
//! the size, clipped to the face and joined to the samples of its edges by a constrained Delaunay
//! triangulation in the parameter plane (`spade`). The caller then flips the triangles to
//! Delaunay on the surface (Lawson), as it does every locked triangle.
//!
//! The parameter plane is laid out so that its x is the arc length about the axis, `(θ - θ0) ρ(s)`,
//! and its y the arc length `s` along the meridian: on a cylinder this is the surface unrolled,
//! so the lattice is exactly equilateral there; on a cone, sphere or torus the rows keep the size
//! about the axis (each row has as many points as its circumference needs) and the meridian
//! spacing, and the flips make the result Delaunay on the surface.
use kernel::api::record::Vec3;
use solidcraft_kernel as kernel;
use spade::{ConstrainedDelaunayTriangulation, Point2, Triangulation};
use std::f64::consts::PI;

fn dot(a: Vec3, b: Vec3) -> f64 {
    a.x * b.x + a.y * b.y + a.z * b.z
}
fn len(a: Vec3) -> f64 {
    dot(a, a).sqrt()
}
fn cross(a: Vec3, b: Vec3) -> Vec3 {
    Vec3::new(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)
}
fn unit(a: Vec3) -> Option<Vec3> {
    let l = len(a);
    (l > 0. && l.is_finite()).then(|| a / l)
}
/// `d` brought into (-π, π].
fn wrap(d: f64) -> f64 {
    let w = d.rem_euclid(2. * PI);
    if w > PI { w - 2. * PI } else { w }
}

// Spheres and tori are written for a later version: this one samples cylinders and cones on
// the lattice (sample.rs).
#[allow(dead_code)]
#[derive(Clone, Copy, Debug)]
enum Shape {
    Cylinder { radius: f64 },
    /// Measured from the apex along a generator.
    Cone { sin: f64, cos: f64 },
    /// `s` is the radius times the latitude.
    Sphere { radius: f64 },
    /// `s` is the minor radius times the angle about the tube.
    Torus { major: f64, minor: f64 },
}

/// A surface of revolution with a frame: the axis `a` through `o`, and `e1`, `e2` across it.
#[derive(Clone, Copy, Debug)]
pub struct Revolution {
    o: Vec3,
    a: Vec3,
    e1: Vec3,
    e2: Vec3,
    shape: Shape,
}

#[allow(dead_code)]
impl Revolution {
    fn frame(o: Vec3, a: Vec3, shape: Shape) -> Option<Revolution> {
        let a = unit(a)?;
        let seed = if a.x.abs() < 0.9 { Vec3::new(1., 0., 0.) } else { Vec3::new(0., 1., 0.) };
        let e1 = unit(seed - a * dot(seed, a))?;
        let e2 = cross(a, e1);
        Some(Revolution { o, a, e1, e2, shape })
    }
    pub fn cylinder(origin: Vec3, axis: Vec3, radius: f64) -> Option<Revolution> {
        Self::frame(origin, axis, Shape::Cylinder { radius })
    }
    pub fn cone(apex: Vec3, axis: Vec3, half_angle: f64) -> Option<Revolution> {
        Self::frame(apex, axis, Shape::Cone { sin: half_angle.sin(), cos: half_angle.cos() })
    }
    pub fn sphere(center: Vec3, axis: Vec3, radius: f64) -> Option<Revolution> {
        Self::frame(center, axis, Shape::Sphere { radius })
    }
    pub fn torus(center: Vec3, axis: Vec3, major: f64, minor: f64) -> Option<Revolution> {
        Self::frame(center, axis, Shape::Torus { major, minor })
    }

    /// The angle of `p` about the axis, `None` on the axis (a pole: the angle is undefined).
    fn angle(&self, p: Vec3, size: f64) -> Option<f64> {
        let w = p - self.o;
        let (x, y) = (dot(w, self.e1), dot(w, self.e2));
        (x.hypot(y) > 1e-9 * size).then(|| y.atan2(x))
    }
    /// The meridian coordinate `s` of `p`, and its period when the meridian is closed (torus).
    fn meridian(&self, p: Vec3) -> f64 {
        let w = p - self.o;
        let along = dot(w, self.a);
        let across = (w - self.a * along).x.hypot((w - self.a * along).y).hypot((w - self.a * along).z);
        match self.shape {
            Shape::Cylinder { .. } => along,
            Shape::Cone { .. } => len(w),
            Shape::Sphere { radius } => radius * (along / radius).clamp(-1., 1.).asin(),
            Shape::Torus { major, minor } => minor * along.atan2(across - major),
        }
    }
    fn period(&self) -> Option<f64> {
        match self.shape {
            Shape::Torus { minor, .. } => Some(2. * PI * minor),
            _ => None,
        }
    }
    /// The distance from the axis at meridian coordinate `s`.
    fn rho(&self, s: f64) -> f64 {
        match self.shape {
            Shape::Cylinder { radius } => radius,
            Shape::Cone { sin, .. } => s * sin,
            Shape::Sphere { radius } => radius * (s / radius).cos(),
            Shape::Torus { major, minor } => major + minor * (s / minor).cos(),
        }
    }
    /// The point of the surface at angle `t` and meridian coordinate `s`.
    fn eval(&self, t: f64, s: f64) -> Vec3 {
        let radial = self.e1 * t.cos() + self.e2 * t.sin();
        match self.shape {
            Shape::Cylinder { radius } => self.o + self.a * s + radial * radius,
            Shape::Cone { sin, cos } => self.o + (self.a * cos + radial * sin) * s,
            Shape::Sphere { radius } => {
                let phi = s / radius;
                self.o + (radial * phi.cos() + self.a * phi.sin()) * radius
            }
            Shape::Torus { major, minor } => {
                let psi = s / minor;
                self.o + radial * (major + minor * psi.cos()) + self.a * (minor * psi.sin())
            }
        }
    }
    /// The smallest radius of curvature over meridian coordinates `lo..hi`, for the curve
    /// tolerance (a chord of length l deviates about l² / (8 R) from a surface of radius R).
    fn least_radius(&self, lo: f64, hi: f64) -> f64 {
        match self.shape {
            Shape::Cylinder { radius } => radius,
            Shape::Cone { sin, cos } => (lo.abs().min(hi.abs()) * sin / cos).max(0.),
            Shape::Sphere { radius } => radius,
            Shape::Torus { major, minor } => minor.min((major - minor).abs().max(f64::MIN_POSITIVE)),
        }
    }
}

/// Why a face is not sampled on the lattice: the caller samples it as before.
#[derive(Debug)]
pub enum NotLattice {
    /// A boundary point lies on the axis (a sphere's pole, a cone's apex).
    Pole,
    /// A boundary loop does not close in the parameter plane (a full band without a seam).
    Open,
    /// The triangulation could not take a boundary segment as a constraint.
    Boundary,
    /// The domain in the parameter plane does not have the face's area (an axis chosen badly, so
    /// that the boundary does not enclose the face there).
    Area,
}

/// A boundary loop in the parameter plane: each point's vertex, angle and meridian coordinate.
struct Loop {
    points: Vec<(u32, f64, f64)>,
}

/// The loops of a face in the parameter plane, unwrapped: the angle (and on a torus the meridian
/// coordinate) changes continuously along each loop, so a seam traversed twice lies at both ends
/// of the domain; each inner loop is shifted by whole turns into the outer loop's range.
fn unwrap(rev: &Revolution, loops: &[Vec<(u32, Vec3)>], size: f64) -> Result<Vec<Loop>, NotLattice> {
    let mut out: Vec<Loop> = Vec::new();
    for lp in loops {
        let mut points = Vec::with_capacity(lp.len());
        let (mut t_prev, mut s_prev) = (0., 0.);
        let (mut t_sum, mut s_sum) = (0., 0.);
        for (k, &(v, p)) in lp.iter().enumerate() {
            let t_raw = rev.angle(p, size).ok_or(NotLattice::Pole)?;
            let s_raw = rev.meridian(p);
            let (t, s) = if k == 0 {
                (t_raw, s_raw)
            } else {
                let dt = wrap(t_raw - t_prev);
                let ds = match rev.period() {
                    Some(period) => wrap((s_raw - s_prev) * 2. * PI / period) * period / (2. * PI),
                    None => s_raw - s_prev,
                };
                t_sum += dt;
                s_sum += ds;
                (t_prev + dt, s_prev + ds)
            };
            points.push((v, t, s));
            (t_prev, s_prev) = (t, s);
        }
        // Closing back to the first point must not add a turn.
        let (_, t0, s0) = points[0];
        let close_t = wrap(t0 - t_prev);
        if (t_prev + close_t - t0).abs() > 1e-6 || (t_sum + close_t).abs() > 1e-6 {
            return Err(NotLattice::Open);
        }
        if let Some(period) = rev.period() {
            let close_s = wrap((s0 - s_prev) * 2. * PI / period) * period / (2. * PI);
            if (s_sum + close_s).abs() > 1e-6 * period {
                return Err(NotLattice::Open);
            }
        }
        out.push(Loop { points });
    }
    // The outer loop: the largest area in the parameter plane.
    let area = |l: &Loop| {
        let n = l.points.len();
        (0..n).map(|i| {
            let (_, t1, s1) = l.points[i];
            let (_, t2, s2) = l.points[(i + 1) % n];
            t1 * s2 - t2 * s1
        }).sum::<f64>().abs() / 2.
    };
    let outer = (0..out.len()).max_by(|&i, &j| area(&out[i]).total_cmp(&area(&out[j]))).unwrap_or(0);
    out.swap(0, outer);
    let range = |l: &Loop, f: fn(&(u32, f64, f64)) -> f64| l.points.iter().map(f).fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| (lo.min(x), hi.max(x)));
    let (tlo, thi) = range(&out[0], |p| p.1);
    let (slo, shi) = range(&out[0], |p| p.2);
    for l in out.iter_mut().skip(1) {
        let mean_t = l.points.iter().map(|p| p.1).sum::<f64>() / l.points.len() as f64;
        let turns = ((tlo + thi) / 2. - mean_t) / (2. * PI);
        let dt = turns.round() * 2. * PI;
        let ds = match rev.period() {
            Some(period) => {
                let mean_s = l.points.iter().map(|p| p.2).sum::<f64>() / l.points.len() as f64;
                (((slo + shi) / 2. - mean_s) / period).round() * period
            }
            None => 0.,
        };
        for p in &mut l.points {
            p.1 += dt;
            p.2 += ds;
        }
    }
    Ok(out)
}

/// The area enclosed by the loops in the parameter plane: x = (θ - θ0) ρ(s) and y = s have the
/// Jacobian ρ, so it is the face's area up to its boundary chords.
fn domain_area(rev: &Revolution, loops: &[Loop]) -> f64 {
    let t0 = loops[0].points.iter().map(|p| p.1).fold(f64::INFINITY, f64::min);
    let signed = |l: &Loop| {
        let n = l.points.len();
        (0..n).map(|i| {
            let (_, ta, sa) = l.points[i];
            let (_, tb, sb) = l.points[(i + 1) % n];
            let (xa, xb) = ((ta - t0) * rev.rho(sa), (tb - t0) * rev.rho(sb));
            xa * sb - xb * sa
        }).sum::<f64>() / 2.
    };
    let outer = signed(&loops[0]).abs();
    outer - loops[1..].iter().map(|l| signed(l).abs()).sum::<f64>()
}

/// Whether a face can be sampled on the lattice: its boundary has no pole, every loop closes in
/// the parameter plane, and the domain has the face's `area` (within 5 %).
pub fn eligible(rev: &Revolution, loops: &[Vec<(u32, Vec3)>], size: f64, area: f64) -> Result<(), NotLattice> {
    let loops = unwrap(rev, loops, size)?;
    if (domain_area(rev, &loops) - area).abs() > 0.05 * area {
        return Err(NotLattice::Area);
    }
    Ok(())
}

/// Even-odd test of `(x, y)` against polygons.
fn inside(polys: &[Vec<(f64, f64)>], x: f64, y: f64) -> bool {
    let mut inside = false;
    for poly in polys {
        let n = poly.len();
        for i in 0..n {
            let (x1, y1) = poly[i];
            let (x2, y2) = poly[(i + 1) % n];
            if (y1 > y) != (y2 > y) && x < x1 + (y - y1) / (y2 - y1) * (x2 - x1) {
                inside = !inside;
            }
        }
    }
    inside
}

/// The distance from `(x, y)` to the segment `a`–`b`.
fn to_segment(x: f64, y: f64, a: (f64, f64), b: (f64, f64)) -> f64 {
    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
    let l2 = dx * dx + dy * dy;
    let u = if l2 > 0. { (((x - a.0) * dx + (y - a.1) * dy) / l2).clamp(0., 1.) } else { 0. };
    (x - a.0 - u * dx).hypot(y - a.1 - u * dy)
}

/// Removes the paper-thin ears a constrained triangulation leaves along a boundary whose samples
/// are in line only up to rounding: a triangle of three boundary points with an area below 1e-6 of
/// its longest side squared, (a, m, b) with m between a and b, and the triangle (b, a, c) across
/// its long side become (a, m, c) and (m, b, c), which cover the same region. `tris` holds
/// triangulation vertex indices, `at` their positions, `on_boundary` which are boundary points.
fn heal_ears(
    tris: &mut Vec<[usize; 3]>,
    at: &dyn Fn(usize) -> (f64, f64),
    on_boundary: &dyn Fn(usize) -> bool,
    constrained: &dyn Fn(usize, usize) -> bool,
) {
    let area2 = |a: (f64, f64), b: (f64, f64), c: (f64, f64)| (b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0);
    for _ in 0..tris.len() {
        let mut changed = false;
        let mut i = 0;
        while i < tris.len() {
            let t = tris[i];
            if !t.iter().all(|&v| on_boundary(v)) {
                i += 1;
                continue;
            }
            let p = t.map(at);
            let longest2 = (0..3).map(|k| {
                let (u, w) = (p[k], p[(k + 1) % 3]);
                (u.0 - w.0).powi(2) + (u.1 - w.1).powi(2)
            }).fold(0., f64::max);
            if area2(p[0], p[1], p[2]).abs() > 1e-6 * longest2 {
                i += 1;
                continue;
            }
            // The long side (a, b) and the middle point m.
            let k = (0..3).max_by(|&x, &y| {
                let l = |k: usize| (p[k].0 - p[(k + 1) % 3].0).powi(2) + (p[k].1 - p[(k + 1) % 3].1).powi(2);
                l(x).total_cmp(&l(y))
            }).expect("three sides");
            let (a, b, m) = (t[k], t[(k + 1) % 3], t[(k + 2) % 3]);
            let Some(j) = tris.iter().position(|u| {
                let has = |x| u.contains(&x);
                has(a) && has(b) && !has(m)
            }) else {
                // Nothing lies across the long side: the ear fills a dent of the boundary that the
                // plane's rounding opened outside the face (the boundary runs a -> m -> b, all in
                // line in space). Unless the long side is itself the boundary, it is not the face's.
                if !constrained(a, b) {
                    tris.swap_remove(i);
                    changed = true;
                } else {
                    i += 1;
                }
                continue;
            };
            let u = tris[j];
            let c = u.into_iter().find(|&v| v != a && v != b).expect("a third vertex");
            // The neighbour runs b -> a (opposite to the ear's a -> b); keep that turn.
            let ka = u.iter().position(|&v| v == a).expect("a");
            let forward = u[(ka + 1) % 3] == b;
            let (n1, n2) = if forward { ([a, m, c], [m, b, c]) } else { ([m, a, c], [b, m, c]) };
            tris[i] = n1;
            tris[j] = n2;
            changed = true;
            i += 1;
        }
        if !changed {
            break;
        }
    }
}

/// The triangles of `cdt` inside the face, with its paper-thin boundary ears removed, as vertices.
/// The first `boundary_count` triangulation vertices are the boundary's.
fn finish(
    cdt: &ConstrainedDelaunayTriangulation<Point2<f64>>,
    polys: &[Vec<(f64, f64)>],
    vertex_of: &[u32],
    boundary_count: usize,
) -> Result<Vec<[u32; 3]>, NotLattice> {
    let mut tris: Vec<[usize; 3]> = Vec::new();
    for face in cdt.inner_faces() {
        let [a, b, c] = face.vertices();
        let (pa, pb, pc) = (a.position(), b.position(), c.position());
        if !inside(polys, (pa.x + pb.x + pc.x) / 3., (pa.y + pb.y + pc.y) / 3.) {
            continue;
        }
        tris.push([a.fix().index(), b.fix().index(), c.fix().index()]);
    }
    let vertices: Vec<(f64, f64)> = cdt.vertices().map(|v| (v.position().x, v.position().y)).collect();
    let handles: Vec<_> = cdt.fixed_vertices().collect();
    heal_ears(&mut tris, &|v| vertices[v], &|v| v < boundary_count, &|a, b| cdt.exists_constraint(handles[a], handles[b]));
    Ok(tris
        .into_iter()
        .map(|t| t.map(|v| vertex_of[v]))
        .filter(|t| t[0] != t[1] && t[1] != t[2] && t[2] != t[0])
        .collect())
}

/// The triangles of a face on `rev` whose boundary is `loops` (each a closed loop of vertices
/// with their positions, the outer one in any position of the list), with interior points on a
/// staggered equilateral lattice of side `h` (shortened only to keep a chord within `tolerance`
/// of the surface). `add` turns a point of the surface into a vertex. The triangles are in the
/// parameter plane's order; the caller orients them about the face's outward normal.
/// Values within `eps` of their neighbour made equal (each run to its first value): samples of a
/// circle or a seam computed from rounded points differ in the last bits, and the triangulation's
/// exact predicates would see them out of line and join them into paper-thin triangles.
fn snap(values: &mut [&mut f64], eps: f64) {
    let mut order: Vec<usize> = (0..values.len()).collect();
    order.sort_by(|&i, &j| values[i].total_cmp(values[j]));
    let mut base: Option<f64> = None;
    let mut last = f64::NEG_INFINITY;
    for i in order {
        let v = *values[i];
        if base.is_none() || v - last > eps {
            base = Some(v);
        }
        last = v;
        *values[i] = base.expect("set above");
    }
}

pub fn fill(
    rev: &Revolution,
    loops: &[Vec<(u32, Vec3)>],
    h: f64,
    tolerance: Option<f64>,
    size: f64,
    add: &mut dyn FnMut(Vec3) -> u32,
) -> Result<Vec<[u32; 3]>, NotLattice> {
    let mut loops = unwrap(rev, loops, size)?;
    // Equal angles and equal meridian coordinates made exactly equal (a rim, a seam).
    {
        let mut ts: Vec<&mut f64> = Vec::new();
        let mut ss: Vec<&mut f64> = Vec::new();
        for l in loops.iter_mut() {
            for p in l.points.iter_mut() {
                let (_, t, s) = p;
                ts.push(t);
                ss.push(s);
            }
        }
        snap(&mut ts, 1e-9);
        snap(&mut ss, 1e-9 * size);
    }
    let t0 = loops[0].points.iter().map(|p| p.1).fold(f64::INFINITY, f64::min);
    let t1 = loops[0].points.iter().map(|p| p.1).fold(f64::NEG_INFINITY, f64::max);
    let s0 = loops[0].points.iter().map(|p| p.2).fold(f64::INFINITY, f64::min);
    let s1 = loops[0].points.iter().map(|p| p.2).fold(f64::NEG_INFINITY, f64::max);
    // The plane: x the arc length about the axis from the outer loop's least angle, y the
    // meridian arc length. A cone is laid in its developed plane instead (version 8 section 7): the
    // cone unrolled into a sector about its apex, a generator at distance s from the apex at polar
    // radius s and the angle about the axis scaled by sin of the half angle, so that distances in
    // the plane are distances on the cone and the triangulation there is Delaunay on the cone (the
    // arc-length plane of a cylinder stretches a cone's rows apart by their radii and joins points
    // of neighbouring rows far apart about the axis).
    let xy = |t: f64, s: f64| match rev.shape {
        Shape::Cone { sin, .. } => {
            let phi = (t - t0) * sin;
            (s * phi.cos(), s * phi.sin())
        }
        _ => ((t - t0) * rev.rho(s), s),
    };
    let polys: Vec<Vec<(f64, f64)>> = loops.iter().map(|l| l.points.iter().map(|&(_, t, s)| xy(t, s)).collect()).collect();
    let step = match tolerance {
        Some(tol) => h.min((8. * rev.least_radius(s0, s1) * tol).sqrt()),
        None => h,
    };
    // The triangulation: the boundary first, its segments as constraints.
    let mut cdt: ConstrainedDelaunayTriangulation<Point2<f64>> = ConstrainedDelaunayTriangulation::new();
    let mut vertex_of: Vec<u32> = Vec::new();
    let put = |cdt: &mut ConstrainedDelaunayTriangulation<Point2<f64>>, vertex_of: &mut Vec<u32>, x: f64, y: f64, v: u32| {
        let handle = cdt.insert(Point2::new(x, y)).map_err(|_| NotLattice::Boundary)?;
        if handle.index() >= vertex_of.len() {
            vertex_of.resize(handle.index() + 1, v);
        }
        Ok::<_, NotLattice>(handle)
    };
    for (l, poly) in loops.iter().zip(&polys) {
        let handles: Vec<_> = l
            .points
            .iter()
            .zip(poly)
            .map(|(&(v, _, _), &(x, y))| put(&mut cdt, &mut vertex_of, x, y, v))
            .collect::<Result<_, _>>()?;
        for k in 0..handles.len() {
            let (a, b) = (handles[k], handles[(k + 1) % handles.len()]);
            if a == b {
                continue;
            }
            if !cdt.can_add_constraint(a, b) {
                return Err(NotLattice::Boundary);
            }
            cdt.add_constraint(a, b);
        }
    }
    let boundary_count = cdt.num_vertices();
    // The lattice: rows along the meridian every step √3/2, each row's points every step about
    // the axis (a whole number of them per turn), odd rows shifted by half a step; a point is
    // kept inside the face and at least 0.4 of a step from its boundary.
    let segments: Vec<((f64, f64), (f64, f64))> = polys
        .iter()
        .flat_map(|p| (0..p.len()).map(move |i| (p[i], p[(i + 1) % p.len()])))
        .collect();
    // Rows no farther apart than step √3/2, so that no side between rows is longer than the step,
    // and an even number of gaps between the outer loop's least and greatest meridian
    // coordinates: the edges there are sampled from the outer loop's least angle, as row 0 is, so
    // with an even count the rows next to both of them are shifted half a step (an unshifted row
    // beside an edge would form rectangles with its samples, whose diagonals are longer than the
    // step and whose four points lie on one circle).
    let mut rows = (((s1 - s0) / (step * 3f64.sqrt() / 2.)).ceil() as usize).max(1);
    // On a cone each row is a third of a step on from the row before it (below), so the gaps are a
    // multiple of three: the rows next to both edges are then a third of a step from them.
    let thirds = match rev.shape {
        Shape::Cone { cos, .. } => Some(if cos < 0. { -1. } else { 1. }),
        _ => None,
    };
    if thirds.is_some() {
        if rows > 1 {
            rows = rows.div_ceil(3) * 3;
        }
    } else if rows > 1 && rows % 2 == 1 {
        rows += 1;
    }
    // Each row's phase: the edges at the outer loop's least and greatest meridian coordinates are
    // sampled from their own start (a closed circle from its vertex, wherever the kernel put it),
    // so the rows take their phase from those samples, moving linearly from the one to the other,
    // and every second row half a step on: a row and the samples beside it are then never in
    // phase (a row in phase with its neighbour forms rectangles whose four points lie on one
    // circle).
    let edge_phase = |at: f64, dt: f64| {
        let band = 1e-9 * (s1 - s0).abs().max(size);
        loops.iter().flat_map(|l| l.points.iter()).find(|p| (p.2 - at).abs() <= band).map(|p| (p.1 - t0).rem_euclid(dt))
    };
    // Every row has the same number of points per turn, that of the widest row (version 8 section
    // 7): on a cone the rows' radii differ, and rows with different counts drift into phase
    // somewhere about the axis, where two points of each lie at the same two angles (an isosceles
    // trapezoid: four points in one plane and on one circle, which no flip removes and which leaves
    // a flat tetrahedron between them). With one count, each row keeps its offset from its
    // neighbours all the way round. On a cylinder every row has the same radius, so nothing changes
    // there, and no side is longer than the step. On a cone, rows a third of a step apart about the
    // axis make sides of up to about 1.09 steps on the widest row, and about 1.24 steps once points
    // move along their generators (below). The caller's refinement bisects every side longer than
    // the size or farther from the surface than the curve tolerance, as it does for every curved
    // face, so the size and the tolerance still hold.
    let widest = (0..=rows).map(|j| rev.rho(s0 + (s1 - s0) * j as f64 / rows as f64)).fold(0., f64::max);
    let per_turn = (2. * PI * widest / step).ceil().max(3.);
    for j in 1..rows {
        let s = s0 + (s1 - s0) * j as f64 / rows as f64;
        let rho = rev.rho(s);
        if rho <= 0. {
            continue;
        }
        let dt = 2. * PI / per_turn;
        let below = edge_phase(s0, dt).unwrap_or(0.);
        let above = edge_phase(s1, dt).unwrap_or(below);
        let mut drift = (above - below).rem_euclid(dt);
        if drift > dt / 2. {
            drift -= dt;
        }
        let phase = below + drift * j as f64 / rows as f64;
        // A cone's rows go on by a third of a step each, in the sense of the angle that turns about
        // the axis pointing away from the apex (`thirds`): two rows of points at offsets 0 and a
        // half step from each other are both symmetric about the same planes through the axis, and
        // two points of each mirrored in such a plane are an isosceles trapezoid, four points on one
        // circle; with a third no plane is a mirror of both. The row beside an edge is a third of a
        // step on from it in that sense, so on two cones that meet at a rim from either side (an
        // hourglass, whose axes point away from each other) the rows beside the rim lie a third of
        // a step on either side of its samples, not in phase with each other.
        let shift = phase
            + match thirds {
                Some(sense) => (j as f64 * sense / 3.).rem_euclid(1.) * dt,
                None => {
                    if j % 2 == 1 { dt / 2. } else { 0. }
                }
            };
        let mut k: i64 = -1;
        loop {
            let t = t0 + shift + k as f64 * dt;
            k += 1;
            if t > t1 {
                break;
            }
            // On a cone each point moves along its generator by up to a tenth of the rows' spacing, by
            // an amount that does not repeat about the axis: a row of points on one circle has an
            // empty sphere through it (the sphere tangent to the cone along that circle), so the
            // whole row is one flat Delaunay cell wherever no other sample falls inside that sphere
            // (near the neck of an hourglass), and the mesher leaves flat tetrahedra across it. A
            // narrow row, whose points (the widest row's count) are much closer about the axis than
            // the rows are apart, is left on its circle: there the quads between two rows are long
            // strips, and moving their corners along the generator only flattens them. The move
            // fades out from rows whose spacing about the axis is half the rows' spacing to rows
            // where it is a quarter.
            let s = match thirds {
                Some(_) => {
                    let gap = (s1 - s0) / rows as f64;
                    let fade = ((rho * dt / gap - 0.25) / 0.25).clamp(0., 1.);
                    let w = ((k as f64) * 0.618_033_988_749_895 + j as f64 * 0.414_213_562_373_095).fract() - 0.5;
                    s + 0.2 * w * fade * gap.min(rho * dt)
                }
                None => s,
            };
            let (x, y) = xy(t, s);
            // A shifted row's first point lies half a step from an edge along the meridian (a seam)
            // by design: the bound leaves it in.
            if !inside(&polys, x, y) || segments.iter().any(|&(a, b)| to_segment(x, y, a, b) < 0.4 * step) {
                continue;
            }
            let v = add(rev.eval(t, s));
            put(&mut cdt, &mut vertex_of, x, y, v)?;
        }
    }
    // The triangles inside the face.
    finish(&cdt, &polys, &vertex_of, boundary_count)
}

/// A plane with a frame: `e1`, `e2` across its unit normal, through `o`.
#[derive(Clone, Copy, Debug)]
pub struct Plane {
    o: Vec3,
    e1: Vec3,
    e2: Vec3,
}

impl Plane {
    pub fn new(point: Vec3, normal: Vec3) -> Option<Plane> {
        let n = unit(normal)?;
        let seed = if n.x.abs() < 0.9 { Vec3::new(1., 0., 0.) } else { Vec3::new(0., 1., 0.) };
        let e1 = unit(seed - n * dot(seed, n))?;
        Some(Plane { o: point, e1, e2: cross(n, e1) })
    }
}

/// What a lattice piece is laid on.
#[derive(Clone, Copy, Debug)]
pub enum Domain {
    Revolution(Revolution),
    Plane(Plane),
}

impl Domain {
    /// The triangles of the face whose boundary is `loops` (see [`fill`] and [`fill_plane`]).
    pub fn fill(
        &self,
        loops: &[Vec<(u32, Vec3)>],
        h: f64,
        tolerance: Option<f64>,
        size: f64,
        add: &mut dyn FnMut(Vec3) -> u32,
    ) -> Result<Vec<[u32; 3]>, NotLattice> {
        match self {
            Domain::Revolution(rev) => fill(rev, loops, h, tolerance, size, add),
            Domain::Plane(plane) => fill_plane(plane, loops, h, add),
        }
    }
}

/// The triangles of a planar face whose boundary is `loops`: the plane's coordinates, rows every
/// step √3/2 along `e2` and points every step along `e1`, every second row half a step on, kept
/// inside the face and at least 0.4 of a step from its boundary, joined to the boundary by a
/// constrained Delaunay triangulation. A plane has no curvature, so the step is the size.
pub fn fill_plane(
    plane: &Plane,
    loops: &[Vec<(u32, Vec3)>],
    h: f64,
    add: &mut dyn FnMut(Vec3) -> u32,
) -> Result<Vec<[u32; 3]>, NotLattice> {
    // No snapping here: a plane's edges run in any direction in its frame, and moving one
    // coordinate of a sample would put samples that are in line in space out of line in the plane.
    let coords: Vec<Vec<(u32, f64, f64)>> = loops
        .iter()
        .map(|l| l.iter().map(|&(v, p)| (v, dot(p - plane.o, plane.e1), dot(p - plane.o, plane.e2))).collect())
        .collect();
    let polys: Vec<Vec<(f64, f64)>> = coords.iter().map(|l| l.iter().map(|&(_, x, y)| (x, y)).collect()).collect();
    let all = || coords.iter().flatten();
    let (x0, x1) = all().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| (lo.min(p.1), hi.max(p.1)));
    let (y0, y1) = all().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| (lo.min(p.2), hi.max(p.2)));
    let step = h;
    let mut cdt: ConstrainedDelaunayTriangulation<Point2<f64>> = ConstrainedDelaunayTriangulation::new();
    let mut vertex_of: Vec<u32> = Vec::new();
    let put = |cdt: &mut ConstrainedDelaunayTriangulation<Point2<f64>>, vertex_of: &mut Vec<u32>, x: f64, y: f64, v: u32| {
        let handle = cdt.insert(Point2::new(x, y)).map_err(|_| NotLattice::Boundary)?;
        if handle.index() >= vertex_of.len() {
            vertex_of.resize(handle.index() + 1, v);
        }
        Ok::<_, NotLattice>(handle)
    };
    for l in &coords {
        let handles: Vec<_> = l.iter().map(|&(v, x, y)| put(&mut cdt, &mut vertex_of, x, y, v)).collect::<Result<_, _>>()?;
        for k in 0..handles.len() {
            let (a, b) = (handles[k], handles[(k + 1) % handles.len()]);
            if a == b {
                continue;
            }
            if !cdt.can_add_constraint(a, b) {
                return Err(NotLattice::Boundary);
            }
            cdt.add_constraint(a, b);
        }
    }
    let boundary_count = cdt.num_vertices();
    let segments: Vec<((f64, f64), (f64, f64))> = polys
        .iter()
        .flat_map(|p| (0..p.len()).map(move |i| (p[i], p[(i + 1) % p.len()])))
        .collect();
    let rows = (((y1 - y0) / (step * 3f64.sqrt() / 2.)).ceil() as usize).max(1);
    for j in 1..rows {
        let y = y0 + (y1 - y0) * j as f64 / rows as f64;
        let shift = if j % 2 == 1 { step / 2. } else { 0. };
        let mut k: i64 = 0;
        loop {
            let x = x0 + shift + k as f64 * step;
            k += 1;
            if x > x1 {
                break;
            }
            if !inside(&polys, x, y) || segments.iter().any(|&(a, b)| to_segment(x, y, a, b) < 0.4 * step) {
                continue;
            }
            let v = add(plane.o + plane.e1 * x + plane.e2 * y);
            put(&mut cdt, &mut vertex_of, x, y, v)?;
        }
    }
    finish(&cdt, &polys, &vertex_of, boundary_count)
}
