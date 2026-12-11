// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! The geometry of sweeps and lofts that the worker checks before the kernel (CAD document version 9,
//! sections 3 and 6). The pinned kernel builds a kinked path (with mitred corners), an arc tighter
//! than the profile (a body in two pieces) and an overlapping helix (one body with too little
//! volume) without refusing them, and sweeps a profile wherever it is drawn: the rules of the
//! contract are checked here, on the solved sketches, and the kernel gets only what they allow.
use super::Error;
use crate::planes;
use crate::sketch::{Curve, CurveIn, Entry};
use kernel::PathSeg;
use kernel::api::record::{Loop2, Plane, Region2, Seg2, Vec2, Vec3};
use serde_json::json;
use solidcraft_kernel as kernel;

fn add(a: Vec3, b: Vec3) -> Vec3 {
    Vec3::new(a.x + b.x, a.y + b.y, a.z + b.z)
}
fn sub(a: Vec3, b: Vec3) -> Vec3 {
    Vec3::new(a.x - b.x, a.y - b.y, a.z - b.z)
}
fn scale(a: Vec3, k: f64) -> Vec3 {
    Vec3::new(a.x * k, a.y * k, a.z * k)
}
fn dot(a: Vec3, b: Vec3) -> f64 {
    a.x * b.x + a.y * b.y + a.z * b.z
}
fn cross(a: Vec3, b: Vec3) -> Vec3 {
    Vec3::new(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)
}
fn len(a: Vec3) -> f64 {
    dot(a, a).sqrt()
}
fn unit(a: Vec3) -> Option<Vec3> {
    let l = len(a);
    (l > 0. && l.is_finite()).then(|| scale(a, 1. / l))
}
/// `p` turned by `angle` (right-handed) about the line through `c` along unit `k`.
fn turn(p: Vec3, c: Vec3, k: Vec3, angle: f64) -> Vec3 {
    let v = sub(p, c);
    let (s, co) = angle.sin_cos();
    add(c, add(add(scale(v, co), scale(cross(k, v), s)), scale(k, dot(k, v) * (1. - co))))
}
/// The angle between two unit directions, in degrees.
fn degrees(a: Vec3, b: Vec3) -> f64 {
    // atan2 of |a × b| and a · b keeps small angles exact.
    len(cross(a, b)).atan2(dot(a, b)).to_degrees()
}

/// The largest angle between consecutive path curves, and between the profile's normal and the
/// path's first tangent (version 9 section 3).
pub const MAX_ANGLE_DEG: f64 = 0.01;

fn sweep_error(path: String, reason: &str, message: &str, params: serde_json::Value) -> Error {
    let mut p = json!({ "reason": reason });
    if let (Some(o), Some(extra)) = (p.as_object_mut(), params.as_object()) {
        for (k, v) in extra {
            o.insert(k.clone(), v.clone());
        }
    }
    Error::new("CAD_SWEEP", path, message).with_params(p)
}

/// The path of a sweep as the worker builds it: a path sketch, or a helix with its axis line
/// (origin and unit direction, mm), pitch (mm), turns and hand.
pub enum PathIn {
    Sketch(String),
    Helix { origin: Vec3, axis: Vec3, pitch: f64, turns: f64, left: bool },
}

/// One curve of a path, as the kernel takes it, with the sketch curve it comes from.
pub struct Step {
    pub seg: PathSeg,
    pub curve: String,
}

/// The tangent of `seg` at its start (`end` false) or end.
fn tangent(seg: &PathSeg, end: bool) -> Option<Vec3> {
    match *seg {
        PathSeg::Line { a, b } => unit(sub(b, a)),
        PathSeg::Arc { a, center, axis, angle } => {
            let k = unit(axis)?;
            let p = if end { turn(a, center, k, angle) } else { a };
            unit(cross(k, sub(p, center)))
        }
        _ => None,
    }
}

/// The path of a sweep (version 9 section 3): the path sketch's lines and arcs, in chain order from
/// the end that lies in the profile's plane (when both do, from the one where the profile is
/// perpendicular to the path), with their tangent and start checks. `size` is the
/// model's size (mm) for the start test; `at` is the command's pointer.
pub fn path_chain(path_sketch: &Entry, profile_plane: &Plane, size: f64, at: &str) -> Result<Vec<Step>, Error> {
    let solved = &path_sketch.solved;
    let refuse_path = |cause: &str, extra: serde_json::Value| {
        let mut params = json!({ "cause": cause });
        if let (Some(o), Some(e)) = (params.as_object_mut(), extra.as_object()) {
            for (k, v) in e {
                o.insert(k.clone(), v.clone());
            }
        }
        sweep_error(format!("{at}/path"), "path", "The path sketch is not one open chain of lines and arcs.", params)
    };
    // The non-construction lines and arcs with their end point IDs (readers have checked the
    // chain from the IDs; the worker reads the solved geometry and the same IDs).
    let mut curves: Vec<(String, Curve, String, String)> = Vec::new();
    for (id, input, construction) in &path_sketch.input.curves {
        if *construction {
            continue;
        }
        let curve = solved.curve(id).ok_or("Missing path curve")?;
        match input {
            CurveIn::Line { start, end } | CurveIn::Arc { start, end, .. } => curves.push((id.clone(), curve, start.clone(), end.clone())),
            CurveIn::Circle { .. } => return Err(refuse_path("circle", json!({ "curve": id }))),
        }
    }
    if curves.is_empty() {
        return Err(refuse_path("empty", json!({})));
    }
    let class = |p: &str| solved.vertex(p).unwrap_or(p).to_string();
    let mut degree: std::collections::HashMap<String, usize> = std::collections::HashMap::new();
    for (_, _, s, e) in &curves {
        *degree.entry(class(s)).or_default() += 1;
        *degree.entry(class(e)).or_default() += 1;
    }
    if let Some((p, _)) = degree.iter().find(|(_, n)| **n > 2) {
        return Err(refuse_path("branch", json!({ "point": p })));
    }
    let ends: Vec<String> = degree.iter().filter(|(_, n)| **n == 1).map(|(p, _)| p.clone()).collect();
    if ends.is_empty() {
        return Err(refuse_path("closed", json!({})));
    }
    if ends.len() > 2 {
        return Err(refuse_path("several", json!({})));
    }
    // The world position of a point class (any member's solved position).
    let world = |c: &Curve, at_start: bool| -> Vec2 {
        match *c {
            Curve::Line { a, b } | Curve::Arc { a, b, .. } => {
                if at_start {
                    a
                } else {
                    b
                }
            }
            Curve::Circle { c, .. } => c,
        }
    };
    let position = |p: &str| -> Option<Vec3> {
        curves.iter().find_map(|(_, c, s, e)| {
            if class(s) == p {
                Some(planes::point(&path_sketch.plane, world(c, true)))
            } else if class(e) == p {
                Some(planes::point(&path_sketch.plane, world(c, false)))
            } else {
                None
            }
        })
    };
    let n = planes::normal(profile_plane);
    let off = |q: Vec3| dot(sub(q, profile_plane.origin), n).abs();
    let tol = 1e-6 * size.max(1.);
    // The chain's first end: an end of the earliest path curve in the sketch's order, its start
    // point when that curve holds both ends.
    let first_end = curves
        .iter()
        .find_map(|(_, _, s, e)| [class(s), class(e)].into_iter().find(|p| ends.contains(p)))
        .ok_or("The path has no end")?;
    let mut ends = ends;
    ends.sort_by_key(|p| *p != first_end);
    let on: Vec<&String> = ends.iter().filter(|p| position(p).is_some_and(|q| off(q) <= tol)).collect();
    let walk = |start: &str| -> Result<Vec<Step>, Error> { walk_chain(path_sketch, &curves, &class, start, at) };
    match on.as_slice() {
        [one] => walk(one),
        [] => Err(sweep_error(
            format!("{at}/sketch"),
            "start",
            "Neither end of the path lies in the profile's plane.",
            json!({ "cause": "off_plane" }),
        )),
        _ => {
            // Both ends lie in the plane: the path starts at the end where the profile is
            // perpendicular to it; at both, the start is ambiguous; at neither, the angle is the one
            // at the chain's first end.
            let mut walks = Vec::with_capacity(on.len());
            for p in &on {
                let steps = walk(p)?;
                let angle = start_angle(profile_plane, &steps)?;
                walks.push((steps, angle));
            }
            let square: Vec<usize> = (0..walks.len()).filter(|&k| walks[k].1 <= MAX_ANGLE_DEG).collect();
            match square.as_slice() {
                [k] => Ok(walks.swap_remove(*k).0),
                [] => Err(not_perpendicular(walks[0].1, at)),
                _ => Err(sweep_error(
                    format!("{at}/sketch"),
                    "start",
                    "Both ends of the path lie in the profile's plane, square to it.",
                    json!({ "cause": "both_ends" }),
                )),
            }
        }
    }
}

/// The path's curves in chain order from `start`, with the tangent check at every joint.
fn walk_chain(path_sketch: &Entry, curves: &[(String, Curve, String, String)], class: &dyn Fn(&str) -> String, start: &str, at: &str) -> Result<Vec<Step>, Error> {
    let normal = planes::normal(&path_sketch.plane);
    let mut used = vec![false; curves.len()];
    let mut at_point = start.to_string();
    let mut steps: Vec<Step> = Vec::with_capacity(curves.len());
    let mut joints: Vec<String> = Vec::new();
    while let Some(k) = (0..curves.len()).find(|&k| !used[k] && (class(&curves[k].2) == at_point || class(&curves[k].3) == at_point)) {
        used[k] = true;
        let (id, curve, s, e) = &curves[k];
        let forward = class(s) == at_point;
        let seg = match *curve {
            Curve::Line { a, b } => {
                let (a, b) = (planes::point(&path_sketch.plane, a), planes::point(&path_sketch.plane, b));
                if forward { PathSeg::Line { a, b } } else { PathSeg::Line { a: b, b: a } }
            }
            Curve::Arc { c, a, b } => {
                let sweep = ((b.y - c.y).atan2(b.x - c.x) - (a.y - c.y).atan2(a.x - c.x)).rem_euclid(std::f64::consts::TAU);
                let center = planes::point(&path_sketch.plane, c);
                if forward {
                    PathSeg::Arc { a: planes::point(&path_sketch.plane, a), center, axis: normal, angle: sweep }
                } else {
                    PathSeg::Arc { a: planes::point(&path_sketch.plane, b), center, axis: scale(normal, -1.), angle: sweep }
                }
            }
            Curve::Circle { .. } => unreachable!("circles are refused above"),
        };
        if !steps.is_empty() {
            joints.push(if forward { s.clone() } else { e.clone() });
        }
        steps.push(Step { seg, curve: id.clone() });
        at_point = class(if forward { e } else { s });
    }
    if used.iter().any(|u| !u) {
        return Err(sweep_error(
            format!("{at}/path"),
            "path",
            "The path sketch is not one open chain of lines and arcs.",
            json!({ "cause": "several" }),
        ));
    }
    // Tangent at every joint.
    for (j, pair) in steps.windows(2).enumerate() {
        let (Some(t0), Some(t1)) = (tangent(&pair[0].seg, true), tangent(&pair[1].seg, false)) else {
            return Err(Error::coded("CAD_WORKER", "A path curve has no tangent"));
        };
        let angle = degrees(t0, t1);
        if angle > MAX_ANGLE_DEG {
            return Err(sweep_error(
                format!("{at}/path"),
                "corner",
                "Consecutive path curves are not tangent.",
                json!({ "point": joints[j], "angle": angle }),
            ));
        }
    }
    Ok(steps)
}

/// The angle (degrees) between the profile's plane normal, either way, and the path's first tangent.
fn start_angle(profile_plane: &Plane, steps: &[Step]) -> Result<f64, Error> {
    let t = steps.first().and_then(|s| tangent(&s.seg, false)).ok_or_else(|| Error::coded("CAD_WORKER", "The path has no tangent"))?;
    let n = planes::normal(profile_plane);
    Ok(degrees(n, t).min(degrees(scale(n, -1.), t)))
}

fn not_perpendicular(angle: f64, at: &str) -> Error {
    sweep_error(
        format!("{at}/sketch"),
        "start",
        "The profile is not perpendicular to the path where it starts.",
        json!({ "cause": "not_perpendicular", "angle": angle }),
    )
}

/// The profile's plane must be perpendicular to the path's first tangent (version 9 section 3).
pub fn check_start(profile_plane: &Plane, steps: &[Step], at: &str) -> Result<(), Error> {
    let angle = start_angle(profile_plane, steps)?;
    if angle > MAX_ANGLE_DEG {
        return Err(not_perpendicular(angle, at));
    }
    Ok(())
}

/// Points of the profile's boundary, in the world: every vertex, and points along its arcs and
/// curves, dense enough that an arc's reach is found to within 1e-3 of its radius.
pub fn boundary_points(plane: &Plane, regions: &[&Region2]) -> Vec<Vec3> {
    let mut out = Vec::new();
    let mut put = |p: Vec2| out.push(planes::point(plane, p));
    for region in regions {
        for lp in region.loops() {
            for seg in &lp.segs {
                match *seg {
                    Seg2::Line { a, b } => {
                        put(a);
                        put(b);
                    }
                    Seg2::Arc { center, radius, start, sweep } => {
                        let n = 128;
                        for k in 0..=n {
                            let t = start + sweep * k as f64 / n as f64;
                            put(Vec2::new(center.x + radius * t.cos(), center.y + radius * t.sin()));
                        }
                    }
                    Seg2::Cubic { p0, p1, p2, p3 } => [p0, p1, p2, p3].into_iter().for_each(&mut put),
                    _ => {
                        // a conic or Bézier piece: its control points bound it
                        if let Some(pts) = seg_controls(seg) {
                            pts.into_iter().for_each(&mut put);
                        }
                    }
                }
            }
        }
    }
    out
}

fn seg_controls(seg: &Seg2) -> Option<Vec<Vec2>> {
    match seg {
        Seg2::Conic { a, apex, b, .. } => Some(vec![*a, *apex, *b]),
        Seg2::Bezier { n, p } => Some(p[..=usize::from(*n).min(p.len() - 1)].to_vec()),
        _ => None,
    }
}

/// A bend that folds the sweep onto itself (version 9 section 3): the profile, carried along the
/// path, reaches as far toward an arc's centre as the arc's radius or farther. `scale` converts
/// millimetres back to the document unit for `params`.
pub fn check_bends(points: &[Vec3], steps: &[Step], unit_scale: f64, at: &str) -> Result<(), Error> {
    let mut pts = points.to_vec();
    for step in steps {
        match step.seg {
            PathSeg::Line { a, b } => {
                let d = sub(b, a);
                pts.iter_mut().for_each(|p| *p = add(*p, d));
            }
            PathSeg::Arc { a, center, axis, angle } => {
                let k = unit(axis).ok_or_else(|| Error::coded("CAD_WORKER", "An arc of the path has no axis"))?;
                let radial = sub(a, center);
                let radial = sub(radial, scale(k, dot(radial, k)));
                let radius = len(radial);
                let u = unit(radial).ok_or_else(|| Error::coded("CAD_WORKER", "An arc of the path has no radius"))?;
                // The profile's least distance from the arc's axis on the path's side.
                let least = pts.iter().map(|p| dot(sub(*p, center), u)).fold(f64::INFINITY, f64::min);
                if least <= 1e-9 * radius {
                    return Err(sweep_error(
                        at.to_string(),
                        "self_intersection",
                        "The profile reaches past the centre of a bend of the path, so the sweep meets itself.",
                        json!({ "curve": step.curve, "radius": radius / unit_scale, "extent": (radius - least) / unit_scale }),
                    ));
                }
                pts.iter_mut().for_each(|p| *p = turn(*p, center, k, angle));
            }
            _ => {}
        }
    }
    Ok(())
}

/// The checks of a helix sweep (version 9 section 3): the profile's plane holds the axis, no
/// region crosses it, the regions have no holes, and the turns do not overlap. `origin` and unit
/// `axis` give the axis line (mm); `pitch` is in mm.
#[allow(clippy::too_many_arguments)]
pub fn check_helix(
    profile_plane: &Plane,
    regions: &[&Region2],
    origin: Vec3,
    axis: Vec3,
    pitch: f64,
    turns: f64,
    size: f64,
    unit_scale: f64,
    at: &str,
) -> Result<(), Error> {
    let refuse = |cause: &str, message: &str, extra: serde_json::Value| {
        let mut params = json!({ "cause": cause });
        if let (Some(o), Some(e)) = (params.as_object_mut(), extra.as_object()) {
            for (k, v) in e {
                o.insert(k.clone(), v.clone());
            }
        }
        sweep_error(format!("{at}/path"), "helix", message, params)
    };
    let n = planes::normal(profile_plane);
    let tilt = (90. - degrees(n, axis)).abs();
    let off = dot(sub(origin, profile_plane.origin), n).abs();
    if tilt > MAX_ANGLE_DEG || off > 1e-6 * size.max(1.) {
        return Err(refuse("plane", "The helix's profile does not lie in a plane through its axis.", json!({})));
    }
    if regions.iter().any(|r| !r.holes.is_empty()) {
        return Err(refuse("hole", "A helix sweeps only the outlines of its profile, not its holes.", json!({})));
    }
    let points = boundary_points(profile_plane, regions);
    let across = unit(cross(n, axis)).ok_or_else(|| Error::coded("CAD_WORKER", "The helix axis has no direction"))?;
    let tol = 1e-9 * size.max(1.);
    let side: Vec<f64> = points.iter().map(|p| dot(sub(*p, origin), across)).collect();
    let (lo, hi) = side.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &s| (a.min(s), b.max(s)));
    if lo < -tol && hi > tol {
        return Err(refuse("axis", "The helix's profile crosses its axis.", json!({})));
    }
    let along: Vec<f64> = points.iter().map(|p| dot(sub(*p, origin), axis)).collect();
    let (a0, a1) = along.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &s| (a.min(s), b.max(s)));
    let extent = a1 - a0;
    if turns > 1. && pitch.abs() < extent {
        return Err(refuse(
            "overlap",
            "The helix's turns overlap: its pitch is less than the profile's extent along the axis.",
            json!({ "pitch": pitch.abs() / unit_scale, "extent": extent / unit_scale }),
        ));
    }
    Ok(())
}

/// One section of a loft: its plane, its loop and the name of each of its segments.
pub struct Section {
    pub plane: Plane,
    pub outline: Loop2,
    pub names: Vec<String>,
}

/// The area centroid of the region a closed loop bounds, in its plane's coordinates (version 9
/// section 4: a section's centre). Green's theorem per segment: A = 1/2 ∮ (x dy - y dx),
/// A cx = 1/2 ∮ x² dy, A cy = -1/2 ∮ y² dx, in closed form for lines and arcs. None for any other
/// curve (a sketch's sections have none) or a loop without area.
pub fn loop_centroid(lp: &Loop2) -> Option<Vec2> {
    let (mut a2, mut mx, mut my) = (0., 0., 0.);
    let mut line = |a: Vec2, b: Vec2| {
        a2 += a.x * b.y - a.y * b.x;
        mx += (b.y - a.y) * (a.x * a.x + a.x * b.x + b.x * b.x) / 3.;
        my -= (b.x - a.x) * (a.y * a.y + a.y * b.y + b.y * b.y) / 3.;
    };
    let mut arcs = (0., 0., 0.);
    for seg in &lp.segs {
        match *seg {
            Seg2::Line { a, b } => line(a, b),
            Seg2::Arc { center: c, radius: r, start: t0, sweep } => {
                let t1 = t0 + sweep;
                let (s0, s1, c0, c1) = (t0.sin(), t1.sin(), t0.cos(), t1.cos());
                // x = cx + r cos t, y = cy + r sin t
                arcs.0 += r * c.x * (s1 - s0) - r * c.y * (c1 - c0) + r * r * sweep;
                let cos2 = |t: f64| t / 2. + (2. * t).sin() / 4.;
                let sin2 = |t: f64| t / 2. - (2. * t).sin() / 4.;
                let cos3 = |t: f64| t.sin() - t.sin().powi(3) / 3.;
                let sin3 = |t: f64| -t.cos() + t.cos().powi(3) / 3.;
                arcs.1 += c.x * c.x * r * (s1 - s0) + 2. * c.x * r * r * (cos2(t1) - cos2(t0)) + r.powi(3) * (cos3(t1) - cos3(t0));
                arcs.2 += -c.y * c.y * r * (c1 - c0) + 2. * c.y * r * r * (sin2(t1) - sin2(t0)) + r.powi(3) * (sin3(t1) - sin3(t0));
            }
            // sketch sections hold lines, arcs and circles only
            _ => return None,
        }
    }
    let (a2, mx, my) = (a2 + arcs.0, mx + arcs.1, my + arcs.2);
    if !(a2.abs() > 0.) {
        return None;
    }
    // 2A = a2, so cx = (mx / 2) / (a2 / 2) = mx / a2
    Some(Vec2::new(mx / a2, my / a2))
}

/// Whether the sections follow one another along the loft (version 9 sections 4 and 6, `order`): at
/// each inner section, the way from the previous section's centre and the way on to the next one
/// cross its plane in the same direction; a section's centre is the centroid of its region (holes are
/// refused before this). The kernel skins sections that turn back (circles at heights 0, 2 and 1)
/// into a solid that folds through itself and passes its own checks with a positive volume; only a
/// fold that cancels the volume out is refused by the kernel's measure. Returns the index of the
/// first section where the loft turns back; None also when a centre cannot be found, leaving the
/// kernel's measure to judge.
pub fn turns_back(sections: &[Section]) -> Option<usize> {
    let c: Vec<Vec3> = sections.iter().map(|s| loop_centroid(&s.outline).map(|p| planes::point(&s.plane, p))).collect::<Option<_>>()?;
    for k in 1..sections.len().saturating_sub(1) {
        let n = planes::normal(&sections[k].plane);
        let before = dot(sub(c[k], c[k - 1]), n);
        let after = dot(sub(c[k + 1], c[k]), n);
        if before * after < 0. {
            return Some(k);
        }
    }
    None
}

/// The kernel's loft refused or returned no solid (version 9 section 6).
pub fn loft_error(at: &str, reason: &str, message: &str, extra: serde_json::Value) -> Error {
    let mut params = json!({ "reason": reason });
    if let (Some(o), Some(e)) = (params.as_object_mut(), extra.as_object()) {
        for (k, v) in e {
            o.insert(k.clone(), v.clone());
        }
    }
    Error::new("CAD_LOFT", at.to_string(), message).with_params(params)
}

/// `CAD_SWEEP` with `reason` at the command.
pub fn sweep_refusal(at: &str, reason: &str, message: &str, extra: serde_json::Value) -> Error {
    sweep_error(at.to_string(), reason, message, extra)
}
