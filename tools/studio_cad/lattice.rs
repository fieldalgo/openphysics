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
use std::collections::HashMap;
use std::f64::consts::PI;

/// A plane coordinate the triangulation takes: a value it refuses for being too small (not 0 and below
/// `spade::MIN_ALLOWED_VALUE`, 2^-142, in magnitude; a rounding residue at 0, -4.2e-47 on public STEP
/// parts) is 0. Every value it takes is passed on unchanged.
fn level(v: f64) -> f64 {
    if v != 0.0 && v.abs() < spade::MIN_ALLOWED_VALUE { 0.0 } else { v }
}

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

// Cylinders and cones (version 8), spheres (stage 5d) and tori (stage 5d2) are sampled on their
// lattices (sample.rs).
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
    /// The unit axis.
    pub fn axis(&self) -> Vec3 {
        self.a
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

/// The number of points per turn of a cone's row (or rim) at distance `radius` from the axis, for
/// the step `step` (cad_document_v9.md section 7): the least power of two, at least 4, that keeps the
/// points no more than a step apart about the axis. It depends on the radius and the step alone, so
/// two cones meeting at a rim give it the same count when their steps agree, and from one row to
/// the next the count stays or doubles or halves.
pub fn cone_count(radius: f64, step: f64) -> u64 {
    let wanted = (2. * PI * radius / step).ceil().max(4.);
    let mut n: u64 = 4;
    while (n as f64) < wanted {
        n *= 2;
    }
    n
}

fn gcd(a: u64, b: u64) -> u64 {
    if b == 0 { a } else { gcd(b, a % b) }
}

/// How far two rows of points are from sharing a plane of symmetry through the axis: rows of `na`
/// and `nb` points per turn at phases `pa` and `pb` (radians) share such a plane exactly when
/// 2 lcm(na, nb) (pa - pb) / 2π is a whole number, and two points of each mirrored in that plane are
/// an isosceles trapezoid (four points on one circle). The result is that number's distance from
/// the nearest whole number: 0 for a shared plane, 1/2 at most.
fn mirror_margin(na: u64, pa: f64, nb: u64, pb: f64) -> f64 {
    let l = na / gcd(na, nb) * nb;
    let x = 2. * l as f64 * (pa - pb) / (2. * PI);
    (x - x.round()).abs()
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

/// Whether a torus's face whose unwrapped loops are `loops` can be laid (`fill_torus`): a ring torus,
/// or a spindle torus's outer sheet away from the axis (`spindle_u`), every point within one turn of the
/// tube's meridian, from its middle (ψ = 0) to either side less than ψc, where ρ > 0. A horn torus
/// (R = r) and the major radius 0 are not laid. `Ok` for every other surface.
fn torus_laid(rev: &Revolution, loops: &[Loop], size: f64) -> Result<(), NotLattice> {
    let Shape::Torus { major, minor } = rev.shape else { return Ok(()) };
    if !(major > 0. && minor > 0. && major != minor) {
        return Err(NotLattice::Area);
    }
    if major < minor && !loops.is_empty() {
        let s0 = loops[0].points.iter().map(|p| p.2).fold(f64::INFINITY, f64::min);
        let s1 = loops[0].points.iter().map(|p| p.2).fold(f64::NEG_INFINITY, f64::max);
        let psi_c = (-major / minor).acos();
        let mid = ((s0 + s1) / 2. / (2. * PI * minor)).round() * 2. * PI * minor;
        if loops.iter().flat_map(|l| l.points.iter()).any(|p| ((p.2 - mid) / minor).abs() >= psi_c || !(rev.rho(p.2) > 1e-9 * size)) {
            return Err(NotLattice::Area);
        }
    }
    Ok(())
}

/// Whether a face can be sampled on the lattice: its boundary has no pole, every loop closes in
/// the parameter plane, the domain has the face's `area` (within 5 %), and a torus's face can be laid
/// (`torus_laid`: else a spindle torus's face reaching the axis passed here and was refused at its fill,
/// NIST CTC-02 face 16745, where it can be sampled by projection).
pub fn eligible(rev: &Revolution, loops: &[Vec<(u32, Vec3)>], size: f64, area: f64) -> Result<(), NotLattice> {
    let loops = unwrap(rev, loops, size)?;
    torus_laid(rev, &loops, size)?;
    if (domain_area(rev, &loops) - area).abs() > 0.05 * area {
        return Err(NotLattice::Area);
    }
    Ok(())
}

/// The triangles of a face on the sphere about `center` of `radius` whose boundary is `loops`, from its boundary
/// samples and the points `inner` on it alone: a constrained Delaunay triangulation in the stereographic plane from
/// the point of the sphere opposite the loops' mean direction (conformal, so angles there are the sphere's to
/// first order), the triangles inside the loops kept, as `add` numbers the inner points. Their sense is the
/// caller's to set. `None` where the loops reach the projection's pole or cross each other in the plane.
pub fn sphere_patch(
    center: Vec3,
    radius: f64,
    loops: &[Vec<(u32, Vec3)>],
    inner: &[Vec3],
    add: &mut dyn FnMut(Vec3) -> u32,
) -> Option<Vec<[u32; 3]>> {
    let mid = loops.iter().flatten().fold(Vec3::new(0., 0., 0.), |a, &(_, p)| a + (p - center));
    let u = unit(mid)?;
    let seed = if u.x.abs() < 0.9 { Vec3::new(1., 0., 0.) } else { Vec3::new(0., 1., 0.) };
    let e1 = unit(seed - u * dot(seed, u))?;
    let e2 = cross(u, e1);
    let plane = |p: Vec3| -> Option<(f64, f64)> {
        let d = unit(p - center)?;
        let den = 1. + dot(d, u);
        (den > 1e-6).then(|| (radius * dot(d, e1) / den, radius * dot(d, e2) / den))
    };
    let mut cdt: ConstrainedDelaunayTriangulation<Point2<f64>> = ConstrainedDelaunayTriangulation::new();
    let mut vertex_of: HashMap<usize, u32> = HashMap::new();
    let mut polys: Vec<Vec<(f64, f64)>> = Vec::new();
    for l in loops {
        let mut poly = Vec::new();
        let mut handles = Vec::new();
        for &(v, p) in l {
            let (x, y) = plane(p)?;
            let h = cdt.insert(Point2::new(x, y)).ok()?;
            vertex_of.entry(h.index()).or_insert(v);
            handles.push(h);
            poly.push((x, y));
        }
        for k in 0..handles.len() {
            let (a, b) = (handles[k], handles[(k + 1) % handles.len()]);
            if a == b {
                continue;
            }
            if !cdt.can_add_constraint(a, b) {
                return None;
            }
            cdt.add_constraint(a, b);
        }
        polys.push(poly);
    }
    for &p in inner {
        let Some((x, y)) = plane(p) else { continue };
        if !inside(&polys, x, y) {
            continue;
        }
        let Ok(h) = cdt.insert(Point2::new(x, y)) else { continue };
        if !vertex_of.contains_key(&h.index()) {
            vertex_of.insert(h.index(), add(p));
        }
    }
    let mut out = Vec::new();
    for face in cdt.inner_faces() {
        let [a, b, c] = face.vertices();
        let (pa, pb, pc) = (a.position(), b.position(), c.position());
        if !inside(&polys, (pa.x + pb.x + pc.x) / 3., (pa.y + pb.y + pc.y) / 3.) {
            continue;
        }
        out.push([vertex_of[&a.fix().index()], vertex_of[&b.fix().index()], vertex_of[&c.fix().index()]]);
    }
    (!out.is_empty()).then_some(out)
}

/// The triangles of a planar polygon with holes: `loops` (outer loop and holes, each a ring of vertices with their
/// plane coordinates) joined by a constrained Delaunay triangulation of their vertices alone, the triangles inside
/// the loops kept. No point is added. Their sense is the caller's to set. `None` where the loops cross each other or
/// meet a vertex twice in the plane.
pub fn polygon_triangles(loops: &[Vec<(u32, (f64, f64))>]) -> Option<Vec<[u32; 3]>> {
    let mut cdt: ConstrainedDelaunayTriangulation<Point2<f64>> = ConstrainedDelaunayTriangulation::new();
    let mut vertex_of: HashMap<usize, u32> = HashMap::new();
    let mut polys: Vec<Vec<(f64, f64)>> = Vec::new();
    for l in loops {
        let mut handles = Vec::new();
        for &(v, (x, y)) in l {
            let h = cdt.insert(Point2::new(level(x), level(y))).ok()?;
            if *vertex_of.entry(h.index()).or_insert(v) != v {
                return None;
            }
            handles.push(h);
        }
        for k in 0..handles.len() {
            let (a, b) = (handles[k], handles[(k + 1) % handles.len()]);
            if a == b || !cdt.can_add_constraint(a, b) {
                return None;
            }
            cdt.add_constraint(a, b);
        }
        polys.push(l.iter().map(|&(_, xy)| xy).collect());
    }
    let mut out = Vec::new();
    for face in cdt.inner_faces() {
        let [a, b, c] = face.vertices();
        let (pa, pb, pc) = (a.position(), b.position(), c.position());
        if inside(&polys, (pa.x + pb.x + pc.x) / 3., (pa.y + pb.y + pc.y) / 3.) {
            out.push([vertex_of[&a.fix().index()], vertex_of[&b.fix().index()], vertex_of[&c.fix().index()]]);
        }
    }
    (!out.is_empty()).then_some(out)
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

/// With `relay`, a face whose first laying gave a triangle under the lattice's smallest angle is laid again
/// (sample.rs `build`, which asks it only of such a face).
#[allow(clippy::too_many_arguments)]
pub fn fill(
    rev: &Revolution,
    loops: &[Vec<(u32, Vec3)>],
    h: f64,
    tolerance: Option<f64>,
    size: f64,
    relay: bool,
    add: &mut dyn FnMut(Vec3) -> u32,
) -> Result<Vec<[u32; 3]>, NotLattice> {
    if let Shape::Torus { .. } = rev.shape {
        return fill_torus(rev, loops, h, tolerance, size, add);
    }
    // A face laid again whose boundary is sampled far finer than its step, its median segment under a
    // quarter of it (a band whose rim a neighbour of small radius samples: NIST FTC-07 face 657, a cone band
    // 2.2 mm wide under a fillet of 0.3 mm, its lower rim in 16 pieces of 0.35 mm against a step of 2.4 mm,
    // one row of two points between, triangles of 9.2 degrees): laid at twice the median segment of its
    // boundary, as a plane is (`fill_plane`). Only a face its first laying gave a triangle under the
    // lattice's smallest angle is laid again; every other face is laid as before, to the bit.
    if relay {
        let step = match tolerance {
            Some(tol) => {
                let found = unwrap(rev, loops, size)?;
                let s0 = found[0].points.iter().map(|p| p.2).fold(f64::INFINITY, f64::min);
                let s1 = found[0].points.iter().map(|p| p.2).fold(f64::NEG_INFINITY, f64::max);
                h.min((8. * rev.least_radius(s0, s1) * tol).sqrt())
            }
            None => h,
        };
        let mut sides: Vec<f64> = loops.iter().flat_map(|l| (0..l.len()).map(move |i| len(l[(i + 1) % l.len()].1 - l[i].1))).filter(|&d| d > 0.).collect();
        sides.sort_by(f64::total_cmp);
        if let Some(&median) = sides.get(sides.len() / 2) {
            if 4. * median < step {
                return fill(rev, loops, 2. * median, tolerance, size, false, add);
            }
        }
    }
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
        let handle = cdt.insert(Point2::new(level(x), level(y))).map_err(|_| NotLattice::Boundary)?;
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
    // at least four per turn, as a rim has (sample.rs, resample)
    let per_turn = (2. * PI * widest / step).ceil().max(4.);
    // A cone's rows (version 9 section 7): each row has its own count per turn, `cone_count` of its
    // radius, so a narrow row has fewer points than a wide one; from one row to the next the count
    // stays or doubles or halves. Each row's phase is chosen so that it shares no plane of symmetry
    // through the axis with the row or rim before it, nor (the last row) with the rim after it:
    // rows that share such a plane make isosceles trapezoids, four points on one circle, wherever
    // their counts bring them into step (`mirror_margin`). Among the phases that keep that margin
    // (0.3, a third of a step between rows of one count), the one nearest a third of a step on from
    // the row before, in the sense of the angle about the axis pointing away from the apex, is
    // taken; the last row is aimed at a third of a step back from the far rim. Two cones meeting at
    // a rim from either side (an hourglass) then have their rows beside the rim on either side of
    // its samples.
    // The rows of a cone are graded (version 9 section 7): with a curve tolerance, each row's step is
    // that of its own radius of curvature, min(h, sqrt(8 rho / cos(alpha) tol)), not the face's
    // least, so a frustum's wide end is not sampled at its narrow end's step; the rows are spaced by
    // step sqrt(3) / 2 of the local step (the gaps follow the integral of 1 / gap along the
    // meridian), and each row's count is that of its own step.
    let graded: Option<Vec<(f64, f64)>> = match rev.shape {
        Shape::Cone { .. } => Some(graded_rows(rev, s0, s1, h, tolerance, size)),
        _ => None,
    };
    let rows = match &graded {
        Some(g) => g.len() - 1,
        None => rows,
    };
    let cone_rows: Option<Vec<(f64, f64)>> = match (rev.shape, thirds) {
        (Shape::Cone { .. }, Some(sense)) if rows > 1 => {
            let graded = graded.as_ref().expect("a cone is graded");
            // a rim's count per turn and phase, from its samples
            let rim = |at: f64| -> Option<(u64, f64)> {
                let band = 1e-9 * (s1 - s0).abs().max(size);
                let mut ts: Vec<f64> = loops
                    .iter()
                    .flat_map(|l| l.points.iter())
                    .filter(|p| (p.2 - at).abs() <= band)
                    .map(|p| (p.1 - t0).rem_euclid(2. * PI))
                    .collect();
                ts.sort_by(|a, b| a.total_cmp(b));
                ts.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
                let gap = ts.windows(2).map(|w| w[1] - w[0]).fold(f64::INFINITY, f64::min);
                if !gap.is_finite() || gap <= 0. {
                    return None;
                }
                Some(((2. * PI / gap).round().max(1.) as u64, ts[0]))
            };
            let first = rim(s0);
            let last = rim(s1);
            let mut prev = first.unwrap_or((cone_count(rev.rho(s0), graded[0].1), 0.));
            let mut out = Vec::with_capacity(rows);
            out.push((0., 0.));
            for j in 1..rows {
                let n = cone_count(rev.rho(graded[j].0), graded[j].1);
                let dt = 2. * PI / n as f64;
                let target = match last {
                    Some((_, pl)) if j == rows - 1 => pl - sense * dt / 3.,
                    _ => prev.1 + sense * dt / 3.,
                };
                let mut best = (f64::NEG_INFINITY, f64::INFINITY, target);
                for k in 0..24 {
                    let c = target + dt * k as f64 / 24.;
                    let mut m = mirror_margin(prev.0, prev.1, n, c);
                    if j == rows - 1 {
                        if let Some((nl, pl)) = last {
                            m = m.min(mirror_margin(n, c, nl, pl));
                        }
                    }
                    let away = ((c - target) / dt).rem_euclid(1.);
                    let away = away.min(1. - away);
                    let score = (m.min(0.3), away);
                    if score.0 > best.0 + 1e-12 || ((score.0 - best.0).abs() <= 1e-12 && away < best.1) {
                        best = (score.0, away, c);
                    }
                }
                out.push((dt, best.2));
                prev = (n, best.2);
            }
            Some(out)
        }
        _ => None,
    };
    for j in 1..rows {
        let s = match &graded {
            Some(g) => g[j].0,
            None => s0 + (s1 - s0) * j as f64 / rows as f64,
        };
        // the step at this row: a cone's own, else the face's
        let row_step = match &graded {
            Some(g) => g[j].1,
            None => step,
        };
        let rho = rev.rho(s);
        if rho <= 0. {
            continue;
        }
        let dt = match &cone_rows {
            Some(r) => r[j].0,
            None => 2. * PI / per_turn,
        };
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
        let shift = match &cone_rows {
            Some(r) => r[j].1.rem_euclid(dt),
            None => {
                phase
                    + match thirds {
                        Some(sense) => (j as f64 * sense / 3.).rem_euclid(1.) * dt,
                        None => {
                            if j % 2 == 1 { dt / 2. } else { 0. }
                        }
                    }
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
                    let gap = match &graded {
                        Some(g) => (g[j + 1].0 - g[j - 1].0) / 2.,
                        None => (s1 - s0) / rows as f64,
                    };
                    let fade = ((rho * dt / gap - 0.25) / 0.25).clamp(0., 1.);
                    let w = ((k as f64) * 0.618_033_988_749_895 + j as f64 * 0.414_213_562_373_095).fract() - 0.5;
                    s + 0.2 * w * fade * gap.min(rho * dt)
                }
                None => s,
            };
            let (x, y) = xy(t, s);
            // A shifted row's first point lies half a step from an edge along the meridian (a seam)
            // by design: the bound leaves it in.
            if !inside(&polys, x, y) || segments.iter().any(|&(a, b)| to_segment(x, y, a, b) < 0.4 * row_step) {
                continue;
            }
            let v = add(rev.eval(t, s));
            put(&mut cdt, &mut vertex_of, x, y, v)?;
        }
    }
    // The triangles inside the face.
    finish(&cdt, &polys, &vertex_of, boundary_count)
}

/// The rows of a cone between meridian coordinates `s0` and `s1`, the two rims included: (meridian
/// coordinate, step) of each (cad_document_v9.md section 7). With a curve tolerance each row's step
/// is that of its own radius of curvature, min(h, sqrt(8 rho / cos(alpha) tol)), not the face's
/// least, so a frustum's wide end is not sampled at its narrow end's step; the rows are spaced by
/// step sqrt(3) / 2 of the local step (the gaps follow the integral of 1 / gap along the meridian).
fn graded_rows(rev: &Revolution, s0: f64, s1: f64, h: f64, tolerance: Option<f64>, size: f64) -> Vec<(f64, f64)> {
    let local_step = |at: f64| match tolerance {
        Some(tol) => h.min((8. * rev.least_radius(at, at) * tol).sqrt()).max(1e-9 * size),
        None => h,
    };
    const SAMPLES: usize = 512;
    let gap = |at: f64| local_step(at) * 3f64.sqrt() / 2.;
    let mut u = vec![0.; SAMPLES + 1];
    for i in 1..=SAMPLES {
        let (a, b) = (s0 + (s1 - s0) * (i - 1) as f64 / SAMPLES as f64, s0 + (s1 - s0) * i as f64 / SAMPLES as f64);
        u[i] = u[i - 1] + (b - a) * (1. / gap(a) + 1. / gap(b)) / 2.;
    }
    let n = (u[SAMPLES].ceil() as usize).max(1);
    let mut out = Vec::with_capacity(n + 1);
    let mut i = 0;
    for j in 0..=n {
        let want = u[SAMPLES] * j as f64 / n as f64;
        while i + 1 < SAMPLES && u[i + 1] < want {
            i += 1;
        }
        let f = if u[i + 1] > u[i] { ((want - u[i]) / (u[i + 1] - u[i])).clamp(0., 1.) } else { 0. };
        let at = if j == 0 { s0 } else if j == n { s1 } else { s0 + (s1 - s0) * (i as f64 + f) / SAMPLES as f64 };
        out.push((at, local_step(at)));
    }
    out
}

/// A cylinder fitted to `points` (a narrow band about a straight axis): the axis along the points' largest principal
/// direction, the circle across it by least squares (Kasa: x^2 + y^2 + D x + E y + F = 0 on the points projected along
/// the axis). Returns a point on the axis, the axis, the radius and the largest distance of a point from the fitted
/// cylinder, or None where the points do not fix one (fewer than 6, no longest direction, a degenerate circle).
pub fn fit_cylinder(points: &[Vec3]) -> Option<(Vec3, Vec3, f64, f64)> {
    if points.len() < 6 {
        return None;
    }
    let n = points.len() as f64;
    let c = points.iter().fold(Vec3::new(0., 0., 0.), |a, &p| a + p) / n;
    let mut m = [[0f64; 3]; 3];
    for p in points {
        let d = [p.x - c.x, p.y - c.y, p.z - c.z];
        for i in 0..3 {
            for j in 0..3 {
                m[i][j] += d[i] * d[j];
            }
        }
    }
    // the largest principal direction by power iteration from the box's longest side
    let mut a = {
        let span = |k: usize| points.iter().map(|p| [p.x, p.y, p.z][k]).fold(f64::NEG_INFINITY, f64::max) - points.iter().map(|p| [p.x, p.y, p.z][k]).fold(f64::INFINITY, f64::min);
        let k = (0..3).max_by(|&i, &j| span(i).total_cmp(&span(j)))?;
        let mut e = [0.; 3];
        e[k] = 1.;
        e
    };
    for _ in 0..200 {
        let b = [0, 1, 2].map(|i| m[i][0] * a[0] + m[i][1] * a[1] + m[i][2] * a[2]);
        let l = (b[0] * b[0] + b[1] * b[1] + b[2] * b[2]).sqrt();
        if !(l > 0.) {
            return None;
        }
        a = [b[0] / l, b[1] / l, b[2] / l];
    }
    let axis = Vec3::new(a[0], a[1], a[2]);
    let seed = if axis.x.abs() < 0.9 { Vec3::new(1., 0., 0.) } else { Vec3::new(0., 1., 0.) };
    let u = {
        let w = seed - axis * dot(seed, axis);
        w / len(w)
    };
    let v = cross(axis, u);
    // normal equations of the circle fit in (u, v)
    let (mut s, mut r) = ([[0f64; 3]; 3], [0f64; 3]);
    for p in points {
        let (x, y) = (dot(*p - c, u), dot(*p - c, v));
        let row = [x, y, 1.];
        let rhs = -(x * x + y * y);
        for i in 0..3 {
            for j in 0..3 {
                s[i][j] += row[i] * row[j];
            }
            r[i] += row[i] * rhs;
        }
    }
    let det = |m: &[[f64; 3]; 3]| m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    let d0 = det(&s);
    if !(d0.abs() > 0.) {
        return None;
    }
    let solve = |k: usize| {
        let mut t = s;
        for i in 0..3 {
            t[i][k] = r[i];
        }
        det(&t) / d0
    };
    let (dd, ee, ff) = (solve(0), solve(1), solve(2));
    let (cx, cy) = (-dd / 2., -ee / 2.);
    let r2 = cx * cx + cy * cy - ff;
    if !(r2 > 0.) {
        return None;
    }
    let radius = r2.sqrt();
    let origin = c + u * cx + v * cy;
    let residual = points
        .iter()
        .map(|&p| {
            let d = p - origin;
            (len(d - axis * dot(d, axis)) - radius).abs()
        })
        .fold(0., f64::max);
    Some((origin, axis, radius, residual))
}

/// The rows of a torus between meridian coordinates `s0` and `s1`, both included: equally spaced,
/// as many gaps as keep each within step √3/2, the step that of the torus's least radius of
/// curvature (stage 5d2).
pub fn torus_rows(rev: &Revolution, s0: f64, s1: f64, h: f64, tolerance: Option<f64>) -> (Vec<f64>, f64) {
    let step = match tolerance {
        Some(tol) => h.min((8. * rev.least_radius(s0, s1) * tol).sqrt()),
        None => h,
    };
    let n = (((s1 - s0).abs() / (step * 3f64.sqrt() / 2.)).ceil() as usize).max(1);
    ((0..=n).map(|j| s0 + (s1 - s0) * j as f64 / n as f64).collect(), step)
}

/// The step a seam of a torus's face along a meridian from `a` to `b` is sampled at, so that its
/// samples are the face's rows (`torus_rows`): its length over the rows' count, a hair longer so
/// that the caller's count rounds to it. `None` when `a`-`b` is not along a meridian of `rev`.
pub fn torus_seam_step(rev: &Revolution, a: Vec3, b: Vec3, h: f64, tolerance: Option<f64>, size: f64) -> Option<f64> {
    let Shape::Torus { minor, .. } = rev.shape else { return None };
    let (ta, tb) = (rev.angle(a, size)?, rev.angle(b, size)?);
    if wrap(ta - tb).abs() > 1e-9 {
        return None;
    }
    let (sa, sb) = (rev.meridian(a), rev.meridian(b));
    let period = 2. * PI * minor;
    // a closed circle of the tube (from a point back to it) is a whole period
    let mut d = if len(b - a) <= 1e-9 * size.max(minor) { period } else { (sb - sa).rem_euclid(period) };
    if d > period / 2. && len(b - a) > 1e-9 * size.max(minor) {
        d = period - d;
    }
    if !(d > 0.) {
        return None;
    }
    let (rows, _) = torus_rows(rev, 0., d, h, tolerance);
    Some(d / (rows.len() - 1) as f64 * (1. + 1e-9))
}

/// The conformal meridian coordinate of a torus (major R > minor r): u(s) = ∫ ds / ρ(s), so that
/// (t, u) are isothermal coordinates, the metric ρ² (dt² + du²): a shape in the (t, u) plane is the
/// same shape on the torus at the scale ρ, as the stereographic plane is for a sphere. With s = r ψ,
/// ∫ r dψ / (R + r cos ψ) = 2 r / √(R² - r²) · atan(√((R - r) / (R + r)) tan(ψ / 2)), continued
/// across ψ = ±π.
fn torus_u(major: f64, minor: f64, s: f64) -> f64 {
    if major < minor {
        return spindle_u(major, minor, s);
    }
    let c = ((major - minor) / (major + minor)).sqrt();
    let x = s / minor / 2.;
    let g = (c * x.sin()).atan2(x.cos());
    let g = g + 2. * PI * ((x - g) / (2. * PI)).round();
    2. * minor / (major * major - minor * minor).sqrt() * g
}

/// `torus_u` on a spindle torus (0 < R < r), on its outer sheet where ρ > 0, |ψ| < ψc with cos ψc = -R / r:
/// ∫ r dψ / (R + r cos ψ) = 2 r / √(r² - R²) · atanh(√((r - R) / (r + R)) tan(ψ / 2)), the argument within
/// (-1, 1) exactly where ρ > 0 (NIST FTC-07 face 1889: R 1.4819, r 3.0518). Not periodic: `s` is taken in
/// (-π r, π r].
fn spindle_u(major: f64, minor: f64, s: f64) -> f64 {
    let psi = (s / minor + PI).rem_euclid(2. * PI) - PI;
    let k = ((minor - major) / (minor + major)).sqrt();
    2. * minor / (minor * minor - major * major).sqrt() * (k * (psi / 2.).tan()).atanh()
}

/// The triangles of a face of a torus (stage 5d2): rows on circles about the axis, equally spaced
/// along the meridian (`torus_rows`), each with `cone_count` of its own radius points per turn and a
/// phase chosen as a cone row's (`mirror_margin` against the row or rim before it and, for the last
/// row, the rim after it), triangulated by the constrained Delaunay triangulation in the conformal
/// plane (t, u) (`torus_u`), where angles are the torus's: the arc-length plane of a cylinder
/// stretches a torus's rows by their radii and gave flat triangles at its rims (stage 5c).
fn fill_torus(
    rev: &Revolution,
    loops: &[Vec<(u32, Vec3)>],
    h: f64,
    tolerance: Option<f64>,
    size: f64,
    add: &mut dyn FnMut(Vec3) -> u32,
) -> Result<Vec<[u32; 3]>, NotLattice> {
    let Shape::Torus { major, minor } = rev.shape else { return Err(NotLattice::Area) };
    torus_laid(rev, &[], size)?;
    let mut loops = unwrap(rev, loops, size)?;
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
    torus_laid(rev, &loops, size)?;
    let xy = |t: f64, s: f64| (t - t0, torus_u(major, minor, s));
    let polys: Vec<Vec<(f64, f64)>> = loops.iter().map(|l| l.points.iter().map(|&(_, t, s)| xy(t, s)).collect()).collect();
    let mut cdt: ConstrainedDelaunayTriangulation<Point2<f64>> = ConstrainedDelaunayTriangulation::new();
    let mut vertex_of: Vec<u32> = Vec::new();
    let put = |cdt: &mut ConstrainedDelaunayTriangulation<Point2<f64>>, vertex_of: &mut Vec<u32>, x: f64, y: f64, v: u32| {
        let handle = cdt.insert(Point2::new(level(x), level(y))).map_err(|_| NotLattice::Boundary)?;
        if handle.index() >= vertex_of.len() {
            vertex_of.resize(handle.index() + 1, v);
        }
        Ok::<_, NotLattice>(handle)
    };
    for (l, poly) in loops.iter().zip(&polys) {
        let handles: Vec<_> = l.points.iter().zip(poly).map(|(&(v, _, _), &(x, y))| put(&mut cdt, &mut vertex_of, x, y, v)).collect::<Result<_, _>>()?;
        for k in 0..handles.len() {
            let (a, b) = (handles[k], handles[(k + 1) % handles.len()]);
            if a == b || cdt.exists_constraint(a, b) {
                continue;
            }
            if !cdt.can_add_constraint(a, b) {
                return Err(NotLattice::Boundary);
            }
            cdt.add_constraint(a, b);
        }
    }
    let boundary_count = cdt.num_vertices();
    let segments: Vec<((f64, f64), (f64, f64))> = polys.iter().flat_map(|p| (0..p.len()).map(move |i| (p[i], p[(i + 1) % p.len()]))).collect();
    let (rows, step) = torus_rows(rev, s0, s1, h, tolerance);
    let n = rows.len() - 1;
    // a rim's count per turn and phase, from its samples
    let rim = |at: f64| -> Option<(u64, f64)> {
        let band = 1e-9 * (s1 - s0).abs().max(size);
        let mut ts: Vec<f64> = loops.iter().flat_map(|l| l.points.iter()).filter(|p| (p.2 - at).abs() <= band).map(|p| (p.1 - t0).rem_euclid(2. * PI)).collect();
        ts.sort_by(f64::total_cmp);
        ts.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
        let gap = ts.windows(2).map(|w| w[1] - w[0]).fold(f64::INFINITY, f64::min);
        if !gap.is_finite() || gap <= 0. {
            return None;
        }
        Some(((2. * PI / gap).round().max(1.) as u64, ts[0]))
    };
    let first = rim(s0);
    let last = rim(s1);
    let mut prev = first.unwrap_or((cone_count(rev.rho(s0), step), 0.));
    for j in 1..n {
        let s = rows[j];
        let rho = rev.rho(s);
        let count = cone_count(rho, step);
        let dt = 2. * PI / count as f64;
        let target = match last {
            Some((_, pl)) if j == n - 1 => pl - dt / 3.,
            _ => prev.1 + dt / 3.,
        };
        let mut best = (f64::NEG_INFINITY, f64::INFINITY, target);
        for k in 0..24 {
            let c = target + dt * k as f64 / 24.;
            let mut m = mirror_margin(prev.0, prev.1, count, c);
            if j == n - 1 {
                if let Some((nl, pl)) = last {
                    m = m.min(mirror_margin(count, c, nl, pl));
                }
            }
            let away = ((c - target) / dt).rem_euclid(1.);
            let away = away.min(1. - away);
            if m.min(0.3) > best.0 + 1e-12 || ((m.min(0.3) - best.0).abs() <= 1e-12 && away < best.1) {
                best = (m.min(0.3), away, c);
            }
        }
        prev = (count, best.2);
        // 0.4 of a step from the boundary, measured on the torus (the plane's scale here is 1 / ρ)
        let near = 0.4 * step / rho;
        let mut k: i64 = 0;
        loop {
            let t = t0 + best.2.rem_euclid(dt) + k as f64 * dt;
            k += 1;
            if t > t1 {
                break;
            }
            let (x, y) = xy(t, s);
            if !inside(&polys, x, y) || segments.iter().any(|&(a, b)| to_segment(x, y, a, b) < near) {
                continue;
            }
            let v = add(rev.eval(t, s));
            put(&mut cdt, &mut vertex_of, x, y, v)?;
        }
    }
    finish(&cdt, &polys, &vertex_of, boundary_count)
}

/// Where a straight edge of a cone's face along a generator (a seam) from `a` to `b` is sampled
/// (cad_document_v9.md section 7): at the meridian coordinates of the cone's graded rows, as
/// fractions of the way from `a` to `b` strictly between 0 and 1, so that each sample of the seam
/// lies on a row. A seam sampled at the face's least step instead puts samples between the rows of
/// the wide end, and the triangles joining them to the rows are thin (13.3 degrees on a frustum
/// 5 -> 0.5 at h 2 with the default tolerance). `None` when `a`-`b` is not along a generator.
pub fn seam_rows(rev: &Revolution, a: Vec3, b: Vec3, h: f64, tolerance: Option<f64>, size: f64) -> Option<Vec<f64>> {
    let Shape::Cone { .. } = rev.shape else { return None };
    let (sa, sb) = (rev.meridian(a), rev.meridian(b));
    let along = unit(b - a)?;
    let (wa, wb) = (a - rev.o, b - rev.o);
    // both ends on one generator: the edge points away from (or toward) the apex
    let outward = if sb >= sa { unit(wb)? } else { unit(wa)? };
    if (dot(along, outward).abs() - 1.).abs() > 1e-9 || (sb - sa).abs() <= 1e-9 * size {
        return None;
    }
    let (lo, hi) = (sa.min(sb), sa.max(sb));
    let rows = graded_rows(rev, lo, hi, h, tolerance, size);
    let mut out: Vec<f64> = rows[1..rows.len() - 1].iter().map(|&(at, _)| (at - sa) / (sb - sa)).collect();
    out.sort_by(f64::total_cmp);
    Some(out)
}

/// A sphere's face in the stereographic plane about one of its poles (cad_document_v9.md section 7,
/// stage 5d): the projection is conformal and takes the sphere's circles to circles, so a
/// triangulation that is Delaunay in this plane has, on the sphere, triangles whose circumcircles
/// hold no other sample, as the cone's developed plane gives a cone. `sign` picks the pole the
/// plane is centred on (+1 along the axis, -1 against it). A point's polar distance σ from that
/// pole (along a meridian) maps to the plane's radius 2R·tan(σ / 2R); the pole is the origin.
struct Stereo {
    rev: Revolution,
    radius: f64,
    sign: f64,
}

impl Stereo {
    /// The polar distance of `p` from the plane's pole, along the sphere.
    fn sigma(&self, p: Vec3) -> f64 {
        let w = p - self.rev.o;
        let c = (dot(w, self.rev.a) * self.sign / self.radius).clamp(-1., 1.);
        self.radius * c.acos()
    }
    /// The angle of `p` about the axis seen from the plane's pole, or `None` at a pole.
    fn angle(&self, p: Vec3, size: f64) -> Option<f64> {
        self.rev.angle(p, size).map(|t| t * self.sign)
    }
    fn plane(&self, sigma: f64, t: f64) -> (f64, f64) {
        let r = 2. * self.radius * (sigma / (2. * self.radius)).tan();
        (r * t.cos(), r * t.sin())
    }
    /// How much longer a short arc at polar distance σ is in the plane than on the sphere.
    fn scale(&self, sigma: f64) -> f64 {
        let c = (sigma / (2. * self.radius)).cos();
        1. / (c * c)
    }
    fn eval(&self, sigma: f64, t: f64) -> Vec3 {
        let r = &self.rev;
        let t = t * self.sign;
        let (rho, along) = (self.radius * (sigma / self.radius).sin(), self.radius * (sigma / self.radius).cos());
        r.o + r.a * (along * self.sign) + (r.e1 * t.cos() + r.e2 * t.sin()) * rho
    }
}

/// The plane of a sphere's face and its boundary there: `None` when the face reaches both poles or
/// its loops do not enclose the face's area (within 5 %). A boundary point at a pole takes the
/// angle of the point before it, so a seam that runs into the pole ends at the origin. `inner` is
/// the side (along the axis) of a pole that the caller found inside the face, if one is: with no
/// pole on the boundary, the plane is about that pole, and the third value says it lies inside the
/// face (a cap bounded by a circle about the axis and no seam: an imported sphere whose own axis
/// is not the circle's, NIST FTC-06).
fn sphere_plane(
    rev: &Revolution,
    loops: &[Vec<(u32, Vec3)>],
    size: f64,
    area: f64,
    inner: Option<f64>,
) -> Result<(Stereo, Vec<Vec<(u32, f64, f64)>>, bool), NotLattice> {
    let Shape::Sphere { radius } = rev.shape else { return Err(NotLattice::Area) };
    let tol = 1e-9 * size.max(radius);
    let along = |p: Vec3| dot(p - rev.o, rev.a);
    let at_pole = |p: Vec3, sgn: f64| (along(p) * sgn - radius).abs() <= tol * 1e3 && rev.angle(p, size).is_none();
    let north = loops.iter().flatten().any(|&(_, p)| at_pole(p, 1.));
    let south = loops.iter().flatten().any(|&(_, p)| at_pole(p, -1.));
    if north && south {
        return Err(NotLattice::Pole);
    }
    // the pole on the boundary, else the one inside the face, else the one the face is nearer to
    // (its mean height)
    let sign = if north {
        1.
    } else if south {
        -1.
    } else if let Some(side) = inner {
        side.signum()
    } else {
        let n = loops.iter().map(|l| l.len()).sum::<usize>().max(1) as f64;
        if loops.iter().flatten().map(|&(_, p)| along(p)).sum::<f64>() / n >= 0. { 1. } else { -1. }
    };
    let st = Stereo { rev: *rev, radius, sign };
    // (vertex, polar distance, angle), the angle unwrapped along each loop, a pole taking its
    // neighbour's angle
    let mut out = Vec::new();
    for lp in loops {
        let mut pts: Vec<(u32, f64, f64)> = Vec::with_capacity(lp.len());
        let mut prev = lp.iter().find_map(|&(_, p)| st.angle(p, size)).ok_or(NotLattice::Pole)?;
        for &(v, p) in lp {
            let t = match st.angle(p, size) {
                Some(t) => prev + wrap(t - prev),
                None => prev,
            };
            pts.push((v, st.sigma(p), t));
            prev = t;
        }
        out.push(pts);
    }
    // Each loop's area by Green's theorem in (t, σ): the element R² sin(σ/R) dσ dt integrates to
    // R² (1 - cos(σ/R)) dt along the loop (a seam, run in and back out, adds nothing); the face is
    // the largest loop's less the others'.
    let caps: Vec<f64> = out
        .iter()
        .map(|pts| {
            let n = pts.len();
            (0..n)
                .map(|i| {
                    let (_, s1, t1) = pts[i];
                    let (_, s2, t2) = pts[(i + 1) % n];
                    // a seam turning at the pole changes the angle there, where the element is 0
                    if s1.min(s2) <= 1e-9 * radius {
                        return 0.;
                    }
                    let dt = if i + 1 == n { wrap(t2 - t1) } else { t2 - t1 };
                    radius * radius * (1. - (0.5 * (s1 + s2) / radius).cos()) * dt
                })
                .sum::<f64>()
                .abs()
        })
        .collect();
    let outer = (0..caps.len()).max_by(|&i, &j| caps[i].total_cmp(&caps[j])).unwrap_or(0);
    let total = 2. * caps[outer] - caps.iter().sum::<f64>();
    out.swap(0, outer);
    if (total - area).abs() > 0.05 * area {
        return Err(NotLattice::Area);
    }
    let pole_inside = !north && !south && inner.is_some_and(|side| side.signum() == sign);
    Ok((st, out, pole_inside))
}

/// Whether a sphere's face can be sampled on its lattice (`fill_sphere`).
pub fn sphere_eligible(rev: &Revolution, loops: &[Vec<(u32, Vec3)>], size: f64, area: f64, inner: Option<f64>) -> Result<(), NotLattice> {
    if whole_sphere(rev, loops, size, area)? {
        return Ok(());
    }
    sphere_plane(rev, loops, size, area, inner).map(|_| ())
}

/// Whether a sphere's face is the whole sphere cut only along one meridian seam from pole to pole
/// (a revolved semicircle): one loop, both poles on it, every other point on one half-plane through
/// the axis, and the face's area within 5 % of 4πR². `Ok(false)` for a face with at most one pole on
/// its boundary; `Err(Pole)` for one with both that is not such a sphere.
fn whole_sphere(rev: &Revolution, loops: &[Vec<(u32, Vec3)>], size: f64, area: f64) -> Result<bool, NotLattice> {
    let Shape::Sphere { radius } = rev.shape else { return Err(NotLattice::Area) };
    let tol = 1e-9 * size.max(radius);
    let along = |p: Vec3| dot(p - rev.o, rev.a);
    let at_pole = |p: Vec3, sgn: f64| (along(p) * sgn - radius).abs() <= tol * 1e3 && rev.angle(p, size).is_none();
    let north = loops.iter().flatten().any(|&(_, p)| at_pole(p, 1.));
    let south = loops.iter().flatten().any(|&(_, p)| at_pole(p, -1.));
    if !(north && south) {
        return Ok(false);
    }
    if loops.len() != 1 {
        return Err(NotLattice::Pole);
    }
    let angles: Vec<f64> = loops[0].iter().filter_map(|&(_, p)| rev.angle(p, size)).collect();
    let Some(&t0) = angles.first() else { return Err(NotLattice::Pole) };
    if angles.iter().any(|&t| wrap(t - t0).abs() > 1e-6) {
        return Err(NotLattice::Pole);
    }
    let whole = 4. * PI * radius * radius;
    if (whole - area).abs() > 0.05 * area {
        return Err(NotLattice::Area);
    }
    Ok(true)
}

/// The step on a sphere of `radius`: the size, shortened only to keep each triangle within the
/// curve tolerance. A sphere curves both ways, so a triangle's middle lies farther from it than its
/// sides' (a cylinder's or cone's chord sag l² / 8R): about ρ² / 2R for a triangle of circumradius ρ,
/// at most about 0.63 of the step on the lattice (sides up to 1.09 steps), so 0.2 step² / R; the
/// step is held to √(4 R tol), within the tolerance with room for rounding of the rows' phases
/// (√(5 R tol) gave 0.0109 mm at 0.01 on the ball in its cup).
pub fn sphere_step(radius: f64, h: f64, tolerance: Option<f64>) -> f64 {
    match tolerance {
        Some(tol) => h.min((4. * radius * tol).sqrt()),
        None => h,
    }
}

/// The triangles of a sphere's face (cad_document_v9.md section 7, stage 5d): rows on circles of
/// latitude about the plane's pole, step √3/2 apart along the meridian, each with `cone_count` of
/// its own radius points per turn (so a row has as many as its neighbour or twice or half as many,
/// and the row next to the pole four or eight), each row's phase chosen as a cone's so that it
/// shares no plane of symmetry through the axis with the row before it (`mirror_margin`): two rows
/// that do make isosceles trapezoids, four points on one circle, which the mesher fills with a flat
/// tetrahedron (the ball in its cup). A pole on the face's boundary is one of its samples, and so is
/// a pole that `inner` (its side along the axis) says the caller found inside the face, the rows
/// then running in to it; the triangulation is the constrained Delaunay one in the stereographic
/// plane about that pole.
pub fn fill_sphere(
    rev: &Revolution,
    loops: &[Vec<(u32, Vec3)>],
    h: f64,
    tolerance: Option<f64>,
    size: f64,
    area: f64,
    inner: Option<f64>,
    add: &mut dyn FnMut(Vec3) -> u32,
) -> Result<Vec<[u32; 3]>, NotLattice> {
    let step = match rev.shape {
        Shape::Sphere { radius } => sphere_step(radius, h, tolerance),
        _ => return Err(NotLattice::Area),
    };
    if whole_sphere(rev, loops, size, area)? {
        return fill_whole_sphere(rev, loops, step, size, add);
    }
    let (st, ploops, pole) = sphere_plane(rev, loops, size, area, inner)?;
    fill_cap(&st, &ploops, step, pole, add)
}

/// A whole sphere cut along one seam from pole to pole (`whole_sphere`): split along the circle of
/// latitude through the seam's sample nearest the equator, sampled as a row of `cone_count` of its
/// radius points per turn, one of them that seam sample, and each side filled as a cap about its own
/// pole (`fill_cap`, in the stereographic plane about that pole, which sends the other pole to
/// infinity). The circle's samples and segments are both caps' boundary, so the two meet along it.
fn fill_whole_sphere(
    rev: &Revolution,
    loops: &[Vec<(u32, Vec3)>],
    step: f64,
    size: f64,
    add: &mut dyn FnMut(Vec3) -> u32,
) -> Result<Vec<[u32; 3]>, NotLattice> {
    let Shape::Sphere { radius } = rev.shape else { return Err(NotLattice::Area) };
    let north = Stereo { rev: *rev, radius, sign: 1. };
    let south = Stereo { rev: *rev, radius, sign: -1. };
    // the seam's samples (each once), by polar distance from the north pole
    let mut seam: Vec<(u32, Vec3, f64)> = Vec::new();
    for &(v, p) in &loops[0] {
        if !seam.iter().any(|&(w, _, _)| w == v) {
            seam.push((v, p, north.sigma(p)));
        }
    }
    seam.sort_by(|a, b| a.2.total_cmp(&b.2));
    let (first, last) = (seam[0], *seam.last().expect("a seam has points"));
    if first.2 > 1e-6 * radius || (last.2 - PI * radius).abs() > 1e-6 * radius {
        return Err(NotLattice::Pole);
    }
    let middle = seam[1..seam.len() - 1]
        .iter()
        .copied()
        .min_by(|a, b| (a.2 - 0.5 * PI * radius).abs().total_cmp(&(b.2 - 0.5 * PI * radius).abs()))
        .ok_or(NotLattice::Pole)?;
    let t_seam = rev.angle(middle.1, size).ok_or(NotLattice::Pole)?;
    let rho = radius * (middle.2 / radius).sin();
    let count = cone_count(rho, step);
    let dt = 2. * PI / count as f64;
    let mut circle: Vec<(u32, Vec3)> = vec![(middle.0, middle.1)];
    for k in 1..count {
        let q = north.eval(middle.2, t_seam + dt * k as f64);
        circle.push((add(q), q));
    }
    let mut tris = Vec::new();
    for (st, pole, side) in [
        (&north, first, seam.iter().filter(|x| x.2 < middle.2 && x.0 != first.0).copied().collect::<Vec<_>>()),
        (&south, last, seam.iter().rev().filter(|x| x.2 > middle.2 && x.0 != last.0).copied().collect::<Vec<_>>()),
    ] {
        // the cap's loop: from its pole down the seam to the circle, round the circle (in the sense
        // the angle seen from this pole increases) back to the seam, and up the seam to the pole
        let ts = st.angle(middle.1, size).ok_or(NotLattice::Pole)?;
        let mut lp: Vec<(u32, f64, f64)> = vec![(pole.0, 0., ts)];
        lp.extend(side.iter().map(|&(v, p, _)| (v, st.sigma(p), ts)));
        let ring: Vec<(u32, Vec3)> = if st.sign > 0. {
            circle.clone()
        } else {
            std::iter::once(circle[0]).chain(circle[1..].iter().rev().copied()).collect()
        };
        let mut prev = ts;
        for &(v, p) in &ring {
            let t = st.angle(p, size).ok_or(NotLattice::Pole)?;
            let t = prev + wrap(t - prev);
            lp.push((v, st.sigma(p), t));
            prev = t;
        }
        let close = ts + 2. * PI;
        lp.push((middle.0, st.sigma(middle.1), close));
        lp.extend(side.iter().rev().map(|&(v, p, _)| (v, st.sigma(p), close)));
        tris.extend(fill_cap(st, &[lp], step, false, add)?);
    }
    Ok(tris)
}

/// The rows and triangles of a sphere's face in the stereographic plane `st`, its boundary `ploops`
/// there (the outer loop first, as `sphere_plane` gives them).
/// The loops of a cap in the plane, each vertex at the position it first has (see [`fill_cap`]).
fn cap_polys(st: &Stereo, ploops: &[Vec<(u32, f64, f64)>]) -> Vec<Vec<(f64, f64)>> {
    let mut first: std::collections::HashMap<u32, (f64, f64)> = std::collections::HashMap::new();
    ploops.iter().map(|l| l.iter().map(|&(v, sg, t)| *first.entry(v).or_insert_with(|| st.plane(sg, t))).collect()).collect()
}

fn fill_cap(
    st: &Stereo,
    ploops: &[Vec<(u32, f64, f64)>],
    step: f64,
    pole: bool,
    add: &mut dyn FnMut(Vec3) -> u32,
) -> Result<Vec<[u32; 3]>, NotLattice> {
    let radius = st.radius;
    type Cdt = ConstrainedDelaunayTriangulation<Point2<f64>>;
    // The loops entered and joined (no sample is added before this). Each vertex at its computed position;
    // where that cannot be joined, each vertex at the position it first has instead: a seam running to the
    // pole comes back at an angle 2 pi on, whose position differs in the last bits, and the same vertex
    // entered twice at two positions can leave constraints that cross (a public STEP sphere cap, NIST
    // FTC-06). A cap joined as computed is unchanged (a spherical shell's caps repeat vertices at other
    // positions and join as they are).
    let boundary = |polys: &[Vec<(f64, f64)>]| -> Result<(Cdt, Vec<u32>), NotLattice> {
        let mut cdt: Cdt = ConstrainedDelaunayTriangulation::new();
        let mut vertex_of: Vec<u32> = Vec::new();
        let put = |cdt: &mut Cdt, vertex_of: &mut Vec<u32>, x: f64, y: f64, v: u32| {
            let handle = cdt.insert(Point2::new(level(x), level(y))).map_err(|_| NotLattice::Boundary)?;
            if handle.index() >= vertex_of.len() {
                vertex_of.resize(handle.index() + 1, v);
            }
            Ok::<_, NotLattice>(handle)
        };
        for (l, poly) in ploops.iter().zip(polys) {
            let handles: Vec<_> = l.iter().zip(poly).map(|(&(v, _, _), &(x, y))| put(&mut cdt, &mut vertex_of, x, y, v)).collect::<Result<_, _>>()?;
            for k in 0..handles.len() {
                let (a, b) = (handles[k], handles[(k + 1) % handles.len()]);
                // a seam runs in and back out along the same segments: each once
                if a == b || cdt.exists_constraint(a, b) {
                    continue;
                }
                if !cdt.can_add_constraint(a, b) {
                    return Err(NotLattice::Boundary);
                }
                cdt.add_constraint(a, b);
            }
        }
        Ok((cdt, vertex_of))
    };
    let computed: Vec<Vec<(f64, f64)>> = ploops.iter().map(|l| l.iter().map(|&(_, sg, t)| st.plane(sg, t)).collect()).collect();
    let (polys, (mut cdt, mut vertex_of)) = match boundary(&computed) {
        Ok(joined) => (computed, joined),
        Err(e) => {
            let first = cap_polys(st, ploops);
            if first == computed {
                return Err(e);
            }
            let joined = boundary(&first)?;
            (first, joined)
        }
    };
    let put = |cdt: &mut Cdt, vertex_of: &mut Vec<u32>, x: f64, y: f64, v: u32| {
        let handle = cdt.insert(Point2::new(level(x), level(y))).map_err(|_| NotLattice::Boundary)?;
        if handle.index() >= vertex_of.len() {
            vertex_of.resize(handle.index() + 1, v);
        }
        Ok::<_, NotLattice>(handle)
    };
    let boundary_count = cdt.num_vertices();
    let segments: Vec<((f64, f64), (f64, f64))> = polys.iter().flat_map(|p| (0..p.len()).map(move |i| (p[i], p[(i + 1) % p.len()]))).collect();
    // the polar range: rows from the outer loop's far edge in to the face's near edge, the nearest
    // point of any loop (the pole when it is on the boundary, or inside the face: `pole`, where the
    // loop's polar distance is all one value for a circle about the axis and no row would be laid;
    // an inner loop about the pole, a drilled hole's rim with no seam joining it to the outer loop,
    // is the near edge of a band)
    let s_lo = if pole { 0. } else { ploops.iter().flatten().map(|p| p.1).fold(f64::INFINITY, f64::min) };
    let s_hi = ploops[0].iter().map(|p| p.1).fold(f64::NEG_INFINITY, f64::max);
    let gap = step * 3f64.sqrt() / 2.;
    let n = (((s_hi - s_lo) / gap).ceil() as usize).max(1);
    // the far edge's samples: count and phase (a rim), as the first row's predecessor
    let rim = |at: f64| -> Option<(u64, f64)> {
        let band = 1e-6 * radius;
        let mut ts: Vec<f64> = ploops.iter().flatten().filter(|p| (p.1 - at).abs() <= band).map(|p| p.2.rem_euclid(2. * PI)).collect();
        ts.sort_by(f64::total_cmp);
        ts.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
        let g = ts.windows(2).map(|w| w[1] - w[0]).fold(f64::INFINITY, f64::min);
        if !g.is_finite() || g <= 0. {
            return None;
        }
        Some(((2. * PI / g).round().max(1.) as u64, ts[0]))
    };
    let mut prev = rim(s_hi).unwrap_or((cone_count(radius * (s_hi / radius).sin(), step), 0.));
    let last = if s_lo > 1e-9 * radius { rim(s_lo) } else { None };
    for j in 1..n {
        let sigma = s_hi - (s_hi - s_lo) * j as f64 / n as f64;
        let rho = radius * (sigma / radius).sin();
        if rho <= 0. {
            continue;
        }
        let count = cone_count(rho, step);
        let dt = 2. * PI / count as f64;
        let target = match last {
            Some((_, pl)) if j == n - 1 => pl - dt / 3.,
            _ => prev.1 + dt / 3.,
        };
        let mut best = (f64::NEG_INFINITY, f64::INFINITY, target);
        for k in 0..24 {
            let c = target + dt * k as f64 / 24.;
            let mut m = mirror_margin(prev.0, prev.1, count, c);
            if j == n - 1 {
                if let Some((nl, pl)) = last {
                    m = m.min(mirror_margin(count, c, nl, pl));
                }
            }
            let away = ((c - target) / dt).rem_euclid(1.);
            let away = away.min(1. - away);
            if m.min(0.3) > best.0 + 1e-12 || ((m.min(0.3) - best.0).abs() <= 1e-12 && away < best.1) {
                best = (m.min(0.3), away, c);
            }
        }
        prev = (count, best.2);
        let near = 0.4 * step * st.scale(sigma);
        for k in 0..count {
            let t = best.2 + dt * k as f64;
            let (x, y) = st.plane(sigma, t);
            if !inside(&polys, x, y) || segments.iter().any(|&(a, b)| to_segment(x, y, a, b) < near) {
                continue;
            }
            let v = add(st.eval(sigma, t));
            put(&mut cdt, &mut vertex_of, x, y, v)?;
        }
    }
    // a pole inside the face: the centre of the innermost row
    if pole && inside(&polys, 0., 0.) && segments.iter().all(|&(a, b)| to_segment(0., 0., a, b) >= 0.4 * step) {
        let v = add(st.eval(0., 0.));
        put(&mut cdt, &mut vertex_of, 0., 0., v)?;
    }
    finish(&cdt, &polys, &vertex_of, boundary_count)
}

/// A plane with a frame: `e1`, `e2` across its unit normal, through `o`.
#[derive(Clone, Copy, Debug)]
pub struct Plane {
    o: Vec3,
    e1: Vec3,
    e2: Vec3,
    /// Test branch (not for landing): a step shared with the face across a thin wall, the lattice then on one grid
    /// about `o` in the frame (e1, e2) that both faces share, not fitted to the face's own outline.
    grid: Option<f64>,
}

impl Plane {
    pub fn new(point: Vec3, normal: Vec3) -> Option<Plane> {
        let n = unit(normal)?;
        let seed = if n.x.abs() < 0.9 { Vec3::new(1., 0., 0.) } else { Vec3::new(0., 1., 0.) };
        let e1 = unit(seed - n * dot(seed, n))?;
        Some(Plane { o: point, e1, e2: cross(n, e1), grid: None })
    }

    /// Test branch: the plane through `point` laid on the grid of step `step` in the frame of the plane through
    /// `origin` with normal `normal` (the face across a thin wall), so that both faces' lattices face each other.
    pub fn shared(point: Vec3, origin: Vec3, normal: Vec3, step: f64) -> Option<Plane> {
        let n = unit(normal)?;
        let seed = if n.x.abs() < 0.9 { Vec3::new(1., 0., 0.) } else { Vec3::new(0., 1., 0.) };
        let e1 = unit(seed - n * dot(seed, n))?;
        let o = origin - n * dot(origin - point, n);
        Some(Plane { o, e1, e2: cross(n, e1), grid: Some(step) })
    }
}

/// What a lattice piece is laid on.
#[derive(Clone, Copy, Debug)]
pub enum Domain {
    Revolution(Revolution),
    Plane(Plane),
    /// A sphere's face about its axis, with the face's area and the side of a pole inside it (for
    /// `fill_sphere`).
    Sphere(Revolution, f64, Option<f64>),
}

impl Domain {
    /// The triangles of the face whose boundary is `loops` (see [`fill`] and [`fill_plane`]).
    /// `relay`: lay again a face whose first laying gave a triangle under the lattice's smallest angle
    /// ([`fill`]; only a face of revolution other than a torus is laid otherwise).
    #[allow(clippy::too_many_arguments)]
    pub fn fill(
        &self,
        loops: &[Vec<(u32, Vec3)>],
        h: f64,
        tolerance: Option<f64>,
        size: f64,
        relay: bool,
        add: &mut dyn FnMut(Vec3) -> u32,
    ) -> Result<Vec<[u32; 3]>, NotLattice> {
        match self {
            Domain::Revolution(rev) => fill(rev, loops, h, tolerance, size, relay, add),
            Domain::Plane(plane) => fill_plane(plane, loops, h, add),
            Domain::Sphere(rev, area, inner) => fill_sphere(rev, loops, h, tolerance, size, *area, *inner, add),
        }
    }
}

/// The triangles of a planar face whose boundary is `loops`: the plane's coordinates, rows every
/// step √3/2 along `e2` and points every step along `e1`, every second row half a step on, kept
/// inside the face and at least 0.4 of a step from its boundary, joined to the boundary by a
/// constrained Delaunay triangulation. A plane has no curvature, so the step follows its boundary:
/// twice the median segment of its outline, at least half the size and at most the size (a lattice
/// at the size beside an outline sampled much finer makes triangles of a few degrees).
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
    let mut lengths: Vec<f64> = loops
        .iter()
        .flat_map(|l| (0..l.len()).map(move |i| len(l[(i + 1) % l.len()].1 - l[i].1)))
        .filter(|d| *d > 0.)
        .collect();
    lengths.sort_by(f64::total_cmp);
    let spacing = lengths.get(lengths.len() / 2).copied().unwrap_or(h);
    let step = plane.grid.unwrap_or((2. * spacing).clamp(h / 2., h));
    let mut cdt: ConstrainedDelaunayTriangulation<Point2<f64>> = ConstrainedDelaunayTriangulation::new();
    let mut vertex_of: Vec<u32> = Vec::new();
    let put = |cdt: &mut ConstrainedDelaunayTriangulation<Point2<f64>>, vertex_of: &mut Vec<u32>, x: f64, y: f64, v: u32| {
        let handle = cdt.insert(Point2::new(level(x), level(y))).map_err(|_| NotLattice::Boundary)?;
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
    // test branch: on the shared grid, rows at whole multiples of the row spacing about o, each row's points at whole
    // steps, every second row half a step on
    let dy = step * 3f64.sqrt() / 2.;
    let rows = (((y1 - y0) / dy).ceil() as usize).max(1);
    let (first, last) = if plane.grid.is_some() { ((y0 / dy).ceil() as i64, (y1 / dy).floor() as i64) } else { (1, rows as i64 - 1) };
    for j in first..=last {
        let y = if plane.grid.is_some() { j as f64 * dy } else { y0 + (y1 - y0) * j as f64 / rows as f64 };
        let shift = if j.rem_euclid(2) == 1 { step / 2. } else { 0. };
        let mut k: i64 = if plane.grid.is_some() { ((x0 - shift) / step).floor() as i64 } else { 0 };
        let start = if plane.grid.is_some() { 0. } else { x0 };
        loop {
            let x = start + shift + k as f64 * step;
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

#[cfg(test)]
mod tests {
    use super::level;
    use solidcraft_kernel as kernel;
    use spade::{ConstrainedDelaunayTriangulation, Point2, Triangulation};

    #[test]
    fn a_cylinder_is_fitted_to_a_narrow_band_on_it_and_not_to_a_flat_one() {
        use super::fit_cylinder;
        use kernel::api::record::Vec3;
        // a quarter of a circle of radius 0.4318 about the axis (1, 2, 0) + t (0, 0, 1), 232 mm along it
        let (r, c) = (0.4318, Vec3::new(1., 2., 0.));
        let mut points = Vec::new();
        for i in 0..=40 {
            for j in 0..=4 {
                let a = std::f64::consts::FRAC_PI_2 * j as f64 / 4.;
                points.push(c + Vec3::new(r * a.cos(), r * a.sin(), 232. * i as f64 / 40.));
            }
        }
        let (origin, axis, radius, residual) = fit_cylinder(&points).expect("a cylinder");
        assert!((radius - r).abs() < 1e-9, "{radius}");
        assert!(residual < 1e-9, "{residual}");
        assert!(axis.z.abs() > 1. - 1e-12);
        assert!((origin.x - 1.).abs() < 1e-9 && (origin.y - 2.).abs() < 1e-9);
        // a flat strip 0.4 wide: no circle across it, or one far wider than the strip (the caller asks for a radius
        // of at most ten widths)
        let flat: Vec<Vec3> = (0..=40).flat_map(|i| (0..=4).map(move |j| Vec3::new(0.1 * j as f64, 0., 232. * i as f64 / 40.))).collect();
        assert!(fit_cylinder(&flat).is_none_or(|(_, _, radius, _)| radius > 10. * 0.4), "{:?}", fit_cylinder(&flat).map(|x| x.2));
    }

    #[test]
    fn a_planar_polygon_with_a_hole_is_joined_by_its_own_vertices() {
        use super::polygon_triangles;
        // a 10 x 6 rectangle (vertices 0..4) round a 2 x 2 hole (vertices 4..8)
        let outer = vec![(0, (0., 0.)), (1, (10., 0.)), (2, (10., 6.)), (3, (0., 6.))];
        let hole = vec![(4, (4., 2.)), (5, (4., 4.)), (6, (6., 4.)), (7, (6., 2.))];
        let at = |v: u32| -> (f64, f64) { [(0., 0.), (10., 0.), (10., 6.), (0., 6.), (4., 2.), (4., 4.), (6., 4.), (6., 2.)][v as usize] };
        let tris = polygon_triangles(&[outer.clone(), hole]).expect("joined");
        let area: f64 = tris.iter().map(|t| {
            let [a, b, c] = t.map(at);
            ((b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0)).abs() / 2.
        }).sum();
        assert!((area - 56.).abs() < 1e-12, "area {area}");
        let used: std::collections::HashSet<u32> = tris.iter().flatten().copied().collect();
        assert_eq!(used.len(), 8, "no point added, every vertex used");
        // two vertices at one place in the plane: not joined
        let twice = vec![(0, (0., 0.)), (1, (10., 0.)), (2, (10., 6.)), (9, (10., 6.)), (3, (0., 6.))];
        assert_eq!(polygon_triangles(&[twice]), None);
    }

    #[test]
    fn a_sphere_patch_is_triangulated_from_its_boundary_and_its_inner_points_on_it() {
        use super::{cross, len, sphere_patch};
        use kernel::api::record::Vec3;
        // an octant of the sphere of radius 5 about the origin: three quarter circles, 8 pieces each
        let r = 5.;
        let at = |a: f64, b: f64| Vec3::new(r * a.cos() * b.cos(), r * a.cos() * b.sin(), r * a.sin());
        let q = std::f64::consts::FRAC_PI_2;
        let mut ring: Vec<(u32, Vec3)> = Vec::new();
        for k in 0..8 {
            ring.push((ring.len() as u32, at(0., q * k as f64 / 8.))); // equator, x to y
        }
        for k in 0..8 {
            ring.push((ring.len() as u32, at(q * k as f64 / 8., q))); // meridian up from y
        }
        for k in 0..8 {
            ring.push((ring.len() as u32, at(q - q * k as f64 / 8., 0.))); // meridian down to x
        }
        let first = ring.len() as u32;
        // points on the face, and one beyond its equator (to be left out)
        let inner = [at(0.4, 0.4), at(0.9, 1.0), at(0.2, 1.2), at(-0.1, 0.7)];
        let mut points: Vec<Vec3> = ring.iter().map(|&(_, p)| p).collect();
        let mut added = Vec::new();
        let tris = sphere_patch(Vec3::new(0., 0., 0.), r, &[ring], &inner, &mut |p| {
            added.push(p);
            points.push(p);
            first + added.len() as u32 - 1
        })
        .expect("triangulated");
        assert_eq!(added.len(), 3, "the point beyond the equator is left out");
        assert!(added.iter().all(|p| p.z > 0.));
        let area: f64 = tris.iter().map(|t| {
            let [a, b, c] = t.map(|v| points[v as usize]);
            len(cross(b - a, c - a)) / 2.
        }).sum();
        // the octant's area is pi r^2 / 2 = 39.27; the flat triangles fall short of it, by their sagitta
        assert!(area > 33. && area < 39.27, "area {area}");
        let used: std::collections::HashSet<u32> = tris.iter().flatten().copied().collect();
        assert_eq!(used.len(), points.len(), "every boundary sample and inner point is a corner");
    }

    #[test]
    fn a_cap_vertex_entered_twice_keeps_its_first_position() {
        use super::{Revolution, Shape, Stereo, cap_polys};
        use kernel::api::record::Vec3;
        let rev = Revolution::frame(Vec3::new(0., 0., 0.), Vec3::new(0., 0., 1.), Shape::Sphere { radius: 5. }).expect("a frame");
        let st = Stereo { rev, radius: 5., sign: 1. };
        // a seam from the rim (sigma 3) to the pole and back: vertex 7 at angle 0.3, then again at 0.3 + 2 pi
        let t = 0.3;
        let back = t + 2. * std::f64::consts::PI;
        assert_ne!(st.plane(3., t), st.plane(3., back), "the two angles give different bits");
        let loops = vec![vec![(7, 3., t), (8, 0., t), (7, 3., back), (9, 3., 1.5)]];
        let polys = cap_polys(&st, &loops);
        assert_eq!(polys[0][0], polys[0][2]);
        assert_eq!(polys[0][0], st.plane(3., t));
        // without repeats every position is as computed, to the bit
        let loops = vec![vec![(1, 3., 0.1), (2, 3., 1.2), (3, 2., 2.3)]];
        let polys = cap_polys(&st, &loops);
        for (p, &(_, sg, t)) in polys[0].iter().zip(&loops[0]) {
            assert_eq!(*p, st.plane(sg, t));
        }
    }

    /// The triangles' area on the sphere, their smallest angle (degrees) and whether every vertex is on it.
    fn cap_measure(points: &[kernel::api::record::Vec3], tris: &[[u32; 3]], center: kernel::api::record::Vec3, r: f64) -> (f64, f64, bool) {
        use super::{cross, dot, len};
        let mut area = 0.;
        let mut least = 180f64;
        for t in tris {
            let [a, b, c] = t.map(|v| points[v as usize]);
            area += len(cross(b - a, c - a)) / 2.;
            for (p, q, w) in [(a, b, c), (b, c, a), (c, a, b)] {
                let (u, v) = (q - p, w - p);
                least = least.min((dot(u, v) / (len(u) * len(v))).clamp(-1., 1.).acos().to_degrees());
            }
        }
        (area, least, points.iter().all(|&p| (len(p - center) - r).abs() < 1e-9 * r))
    }

    #[test]
    fn a_cap_bounded_by_one_circle_is_filled_in_to_its_inner_pole() {
        use super::{fill_sphere, sphere_eligible, Revolution};
        use kernel::api::record::Vec3;
        use std::f64::consts::PI;
        // a sphere of radius 12.7 away from the origin, cut by circles about +y: a great circle (a hemisphere)
        // and one 4 from the centre (a cap of height 8.7); the boundary sampled every 0.25 turn / 64
        let (center, r) = (Vec3::new(0., 97.79, -15.875), 12.7);
        for d in [0.0, 4.0] {
            let rev = Revolution::sphere(center, Vec3::new(0., 1., 0.), r).expect("a frame");
            let rr = (r * r - d * d).sqrt();
            let mut points: Vec<Vec3> = (0..64)
                .map(|k| {
                    let t = 2. * PI * k as f64 / 64.;
                    center + Vec3::new(rr * t.sin(), d, -rr * t.cos())
                })
                .collect();
            let loops = vec![points.iter().enumerate().map(|(i, &p)| (i as u32, p)).collect::<Vec<_>>()];
            let area = 2. * PI * r * (r - d);
            sphere_eligible(&rev, &loops, 30., area, Some(1.)).expect("eligible about the inner pole");
            let tris = fill_sphere(&rev, &loops, 2., None, 30., area, Some(1.), &mut |q| {
                points.push(q);
                points.len() as u32 - 1
            })
            .expect("filled");
            let (got, least, on) = cap_measure(&points, &tris, center, r);
            assert!(on, "every sample on the sphere");
            // the pole is a sample, and the rows reach it: far more than the boundary's 62 triangles
            assert!(points.iter().any(|&p| super::len(p - (center + Vec3::new(0., r, 0.))) < 1e-9), "the pole is a sample");
            assert!(tris.len() > 300, "{d}: {} triangles", tris.len());
            // flat triangles under the sphere: their area within 1 % of the cap's, and none thinner than 20 degrees
            assert!(got < area && got > 0.99 * area, "{d}: {got} of {area}");
            assert!(least > 20., "{d}: smallest angle {least}");
        }
    }

    #[test]
    fn a_band_between_two_circles_with_no_seam_is_filled_between_them() {
        use super::{fill_sphere, Revolution};
        use kernel::api::record::Vec3;
        use std::f64::consts::PI;
        // a hemisphere of radius 12.7 about +y less a hole of radius 2 about its pole: the equator (64 samples)
        // and the hole's rim (16), two loops with no seam between them
        let (center, r, a) = (Vec3::new(0., 97.79, -15.875), 12.7, 2.0);
        let rev = Revolution::sphere(center, Vec3::new(0., 1., 0.), r).expect("a frame");
        let ring = |rho: f64, y: f64, n: usize| -> Vec<Vec3> {
            (0..n).map(|k| { let t = 2. * PI * k as f64 / n as f64; center + Vec3::new(rho * t.sin(), y, -rho * t.cos()) }).collect()
        };
        let mut points = ring(r, 0., 64);
        points.extend(ring(a, (r * r - a * a).sqrt(), 16));
        let loops = vec![
            (0..64u32).map(|i| (i, points[i as usize])).collect::<Vec<_>>(),
            (64..80u32).map(|i| (i, points[i as usize])).collect::<Vec<_>>(),
        ];
        let area = 2. * PI * r * (r * r - a * a).sqrt();
        let tris = fill_sphere(&rev, &loops, 2., None, 30., area, None, &mut |q| {
            points.push(q);
            points.len() as u32 - 1
        })
        .expect("filled");
        let (got, least, on) = cap_measure(&points, &tris, center, r);
        assert!(on, "every sample on the sphere");
        assert!(points.len() > 80 + 100, "{} interior samples", points.len() - 80);
        assert!(got < area && got > 0.99 * area, "{got} of {area}");
        assert!(least > 20., "smallest angle {least}");
    }

    #[test]
    fn a_torus_face_is_laid_only_where_the_fill_can_lay_it() {
        use super::{torus_laid, Loop, Revolution};
        use kernel::api::record::Vec3;
        let o = Vec3::new(0., 0., 0.);
        let z = Vec3::new(0., 0., 1.);
        // a loop of meridian coordinates s = r psi at angles 0 and 1
        let lp = |minor: f64, psis: &[f64]| Loop { points: psis.iter().enumerate().map(|(k, &p)| (k as u32, (k % 2) as f64, minor * p.to_radians())).collect() };
        // CTC-02 rc face 16745's spindle torus: psi_c = acos(-R/r) = 97.0 degrees
        let spindle = Revolution::torus(o, z, 0.733979, 6.).expect("a frame");
        assert!(torus_laid(&spindle, &[lp(6., &[60., 90., 96.9, 70.])], 30.).is_ok());
        assert!(torus_laid(&spindle, &[lp(6., &[-30., 0., 45., 10.])], 30.).is_ok());
        assert!(torus_laid(&spindle, &[lp(6., &[60., 90., 97.1, 70.])], 30.).is_err(), "past psi_c");
        assert!(torus_laid(&spindle, &[lp(6., &[-97.1, -60., 0.])], 30.).is_err(), "past -psi_c");
        // a horn torus and a ring torus
        assert!(torus_laid(&Revolution::torus(o, z, 5., 5.).expect("a frame"), &[], 30.).is_err());
        assert!(torus_laid(&Revolution::torus(o, z, 5., 2.).expect("a frame"), &[lp(2., &[170., 180., 190.])], 30.).is_ok());
    }

    #[test]
    fn a_spindle_torus_conformal_coordinate_has_the_slope_one_over_rho() {
        use super::{spindle_u, torus_u};
        // FTC-07 face 1889's torus, and a lattice one: du/ds = 1 / rho(s) = 1 / (R + r cos(s / r)) by central
        // differences, u odd with u(0) = 0, over the outer sheet up to near psi_c (cos psi_c = -R / r)
        for (major, minor) in [(1.4819f64, 3.051819f64), (1.5, 3.0)] {
            let psi_c = (-major / minor).acos();
            assert_eq!(spindle_u(major, minor, 0.), 0.);
            for k in -19..=19 {
                let psi = psi_c * k as f64 / 20.;
                let s = minor * psi;
                let d = 1e-6 * minor;
                let slope = (torus_u(major, minor, s + d) - torus_u(major, minor, s - d)) / (2. * d);
                let rho = major + minor * psi.cos();
                assert!((slope * rho - 1.).abs() < 1e-6, "{major} {psi}: {slope} vs {}", 1. / rho);
                assert!((spindle_u(major, minor, -s) + spindle_u(major, minor, s)).abs() < 1e-12);
                // a whole turn of the tube on: the same value
                assert!((spindle_u(major, minor, s + 2. * std::f64::consts::PI * minor) - spindle_u(major, minor, s)).abs() < 1e-9);
            }
        }
        // a ring torus keeps its own formula, to the bit
        assert_eq!(torus_u(5., 2., 1.3).to_bits(), {
            let c = ((5f64 - 2.) / (5. + 2.)).sqrt();
            let x = 1.3f64 / 2. / 2.;
            let g = (c * x.sin()).atan2(x.cos());
            let g = g + 2. * std::f64::consts::PI * ((x - g) / (2. * std::f64::consts::PI)).round();
            (2. * 2. / (25f64 - 4.).sqrt() * g).to_bits()
        });
    }

    #[test]
    fn a_residue_below_the_triangulations_minimum_is_zero() {
        assert_eq!(level(-4.2e-47), 0.0);
        assert_eq!(level(1.0e-43), 0.0);
        // values the triangulation takes are unchanged, to the bit
        for v in [0.0, -0.0, spade::MIN_ALLOWED_VALUE, -spade::MIN_ALLOWED_VALUE, 1e-40, 1e-30, -3.5, 12.25] {
            assert_eq!(level(v).to_bits(), v.to_bits(), "{v}");
        }
        let mut cdt: ConstrainedDelaunayTriangulation<Point2<f64>> = ConstrainedDelaunayTriangulation::new();
        assert!(cdt.insert(Point2::new(-4.2e-47, 1.0)).is_err());
        assert!(cdt.insert(Point2::new(level(-4.2e-47), 1.0)).is_ok());
    }
}
