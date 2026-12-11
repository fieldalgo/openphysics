// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! Document-owned face sources and references from the kernel's exact face history.
//!
//! A face's `sources` are the document-level origins that SolidCore's history reports for it
//! (contract version 4 section 5, version 5 section 7): `<feature>/cap/start|end`,
//! `<sketch>/line|arc|circle/<curve>` for a side swept by a whole sketch curve,
//! `<sketch>/line/<line>/<child>` for one half of a split side, and `<hole>/wall|floor/<point>`.
//! A reference is derived from a face's sources, never from its kernel index.
use super::{Error, FixedTemperature, document::check};
use kernel::{
    BoolOp, Body,
    history::{Change, FaceOrigin},
};
use serde::Serialize;
use serde_json::json;
use solidcraft_kernel as kernel;
use std::collections::{BTreeSet, HashMap, HashSet};

// ---- Version 5: a model of several bodies and features (contract version 5, sections 6 and 7) ----
//
// Each body of the model carries, for each of its kernel faces, the document sources that the
// kernel's exact history gives it. A feature's own solid (an extrusion, a revolve, a hole's
// cylinder) is named from its sweep history: caps and profile segments. A boolean result is
// named through its history over the operands [the document's `body`, the feature's solid or
// the tool body]: a face kept, modified or split from one face keeps that face's sources, a
// merged face lists all of its faces' sources, a generated face has none. Where the kernel
// reports no history the feature is refused (`CAD_WORKER`, reason `history`); nothing is ever
// named by position or by sampling.


/// A refusal with `params.reason` (contract section 6).
pub fn refuse(code: &'static str, reason: &str, message: impl Into<String>) -> Error {
    Error::coded(code, message).with_params(json!({ "reason": reason }))
}

fn no_history(what: &str) -> Error {
    refuse(
        "CAD_WORKER",
        "history",
        format!("The CAD kernel reported no exact face history for this {what}."),
    )
}

/// A body of the model: the kernel body and the sorted document sources of each kernel face.
#[derive(Clone)]
pub struct Solid {
    pub body: Body,
    pub sources: Vec<Vec<String>>,
}

/// A body that a sweep made from a profile, named from its own history: `cap(end)` names the
/// start (false) and end (true) caps as the kernel reports them, `segment(k)` the face swept by
/// profile segment `k`. Either may name nothing.
pub fn swept(
    body: Body,
    cap: &dyn Fn(bool) -> Option<String>,
    segment: &dyn Fn(usize) -> Option<String>,
) -> Result<Solid, Error> {
    let history = body.history().ok_or_else(|| no_history("sweep"))?;
    if history.operands != 0 || history.faces.len() != body.face_count() {
        return Err(no_history("sweep"));
    }
    let mut sources = Vec::with_capacity(history.faces.len());
    for face in &history.faces {
        let mut named = BTreeSet::new();
        for origin in &face.origins {
            match *origin {
                FaceOrigin::Cap { end } => named.extend(cap(end)),
                FaceOrigin::Profile { segment: k } => named.extend(segment(k)),
                _ => return Err(no_history("sweep")),
            }
        }
        sources.push(named.into_iter().collect());
    }
    Ok(Solid { body, sources })
}

/// A loft (version 9 section 5), named through its history: each wall carries the segment of every
/// section it joins (`Profile { segment }`, numbered across the sections from the first), and takes
/// the source of its first-section segments (`first`: the sources of the first section's segments,
/// in order; a wall that joins two of them has two sources and no reference); the caps are the
/// first and last sections.
pub fn lofted(body: Body, first: &[String], cap: &dyn Fn(bool) -> String) -> Result<Solid, Error> {
    let history = body.history().ok_or_else(|| no_history("loft"))?;
    if history.operands != 0 || history.faces.len() != body.face_count() {
        return Err(no_history("loft"));
    }
    let mut sources = Vec::with_capacity(history.faces.len());
    for face in &history.faces {
        let mut named = BTreeSet::new();
        for origin in &face.origins {
            match *origin {
                FaceOrigin::Cap { end } => {
                    named.insert(cap(end));
                }
                FaceOrigin::Profile { segment } => {
                    if let Some(s) = first.get(segment) {
                        named.insert(s.clone());
                    }
                }
                _ => return Err(no_history("loft")),
            }
        }
        sources.push(named.into_iter().collect());
    }
    Ok(Solid { body, sources })
}

/// The one connected solid of a sweep (the kernel gives one body per region).
pub fn one_piece(mut bodies: Vec<Body>, code: &'static str) -> Result<Body, Error> {
    match bodies.len() {
        0 => Err(refuse(code, "empty", "The feature makes no solid.")),
        1 if bodies[0].material_region_count() == 1 => Ok(bodies.remove(0)),
        _ => Err(refuse(
            code,
            "disconnected",
            "The feature's result falls into several pieces; each body must be one solid.",
        )),
    }
}

/// `target` (the document's `body`, kernel operand 0) combined with `tool` (operand 1). `code` is
/// the refusal code: `CAD_BOOLEAN`, or `CAD_HOLE` for a hole. A tool meets its body only where
/// their volumes overlap: a cut or intersection whose tool only touches the body is `apart`.
pub fn combine(target: &Solid, tool: &Solid, op: BoolOp, code: &'static str) -> Result<Solid, Error> {
    combine_with(target, tool, op, code, true)
}

/// [`combine`]; with `strict` false a cut or intersection whose tool misses the body is not
/// `apart` but applied as it is (a pattern copy, version 8 section 4).
pub fn combine_with(target: &Solid, tool: &Solid, op: BoolOp, code: &'static str, strict: bool) -> Result<Solid, Error> {
    let failed = |e: String| refuse(code, "kernel", format!("The CAD kernel refused the operation: {e}"));
    let apart = || refuse(code, "apart", "The tool does not meet the body.");
    if strict
        && matches!(op, BoolOp::Cut | BoolOp::Intersect)
        && kernel::apart(&target.body, &tool.body).map_err(|e| failed(e.to_string()))?
    {
        return Err(apart());
    }
    let made = kernel::boolean(&target.body, &tool.body, op).map_err(|e| failed(e.to_string()))?;
    let Some(body) = made else {
        return Err(match op {
            BoolOp::Intersect => apart(),
            _ => refuse(code, "empty", "The result is empty."),
        });
    };
    let invalid = body.validity();
    if !invalid.is_empty() {
        return Err(failed(invalid.join("; ")));
    }
    let history = body.history().ok_or_else(|| no_history("boolean"))?;
    if history.operands != 2 || history.faces.len() != body.face_count() {
        return Err(no_history("boolean"));
    }
    // A cut that removes nothing keeps every face of the body and takes none from the tool.
    if strict
        && op == BoolOp::Cut
        && body.face_count() == target.body.face_count()
        && history.faces.iter().all(|f| {
            f.change == Change::Kept && matches!(f.origins[..], [FaceOrigin::Face { operand: 0, .. }])
        })
    {
        return Err(apart());
    }
    if body.material_region_count() != 1 {
        return Err(refuse(
            code,
            "disconnected",
            "The result falls into several pieces; each body must be one solid.",
        ));
    }
    let operands = [target, tool];
    let mut sources = Vec::with_capacity(history.faces.len());
    for face in &history.faces {
        let mut named = BTreeSet::new();
        if face.change != Change::Generated {
            for origin in &face.origins {
                let FaceOrigin::Face { operand, face } = *origin else {
                    return Err(no_history("boolean"));
                };
                let of = operands
                    .get(operand)
                    .and_then(|s| s.sources.get(face))
                    .ok_or_else(|| no_history("boolean"))?;
                named.extend(of.iter().cloned());
            }
        }
        sources.push(named.into_iter().collect());
    }
    Ok(Solid { body, sources })
}

/// `target` with every tool cut away in one boolean (a hole's points, the regions of a `cut`
/// extrusion): the tools are joined in one kernel call first, named through its history, so the
/// result has the same faces and sources as cutting them one after another, with one validity
/// check instead of one per tool. Each tool must meet the body and remove something of it, as
/// each cut of [`combine`] must (`apart` otherwise).
pub fn cut_all(target: &Solid, tools: &[Solid], code: &'static str) -> Result<Solid, Error> {
    let failed = |e: String| refuse(code, "kernel", format!("The CAD kernel refused the operation: {e}"));
    let apart = || refuse(code, "apart", "The tool does not meet the body.");
    if tools.len() == 1 {
        return combine(target, &tools[0], BoolOp::Cut, code);
    }
    for tool in tools {
        if kernel::apart(&target.body, &tool.body).map_err(|e| failed(e.to_string()))? {
            return Err(apart());
        }
    }
    let (joined, from) = join_tools(tools, code)?;
    let result = combine(target, &joined, BoolOp::Cut, code)?;
    // Every tool removes something: one of its faces is in the result.
    let history = result.body.history().ok_or_else(|| no_history("boolean"))?;
    let mut used = vec![false; tools.len()];
    for face in &history.faces {
        for origin in &face.origins {
            if let FaceOrigin::Face { operand: 1, face } = *origin {
                for &k in from.get(face).into_iter().flatten() {
                    used[k] = true;
                }
            }
        }
    }
    if used.contains(&false) {
        return Err(apart());
    }
    Ok(result)
}

/// `tools` joined in one kernel call (`union_all`), each face named through its history over
/// the tools, with the tools each face comes from.
pub fn join_tools(tools: &[Solid], code: &'static str) -> Result<(Solid, Vec<Vec<usize>>), Error> {
    let failed = |e: String| refuse(code, "kernel", format!("The CAD kernel refused the operation: {e}"));
    if tools.len() == 1 {
        let n = tools[0].sources.len();
        return Ok((tools[0].clone(), vec![vec![0]; n]));
    }
    let bodies: Vec<&Body> = tools.iter().map(|t| &t.body).collect();
    let joined = kernel::union_all(&bodies).map_err(|e| failed(e.to_string()))?;
    let history = joined.history().ok_or_else(|| no_history("boolean"))?;
    if history.operands != tools.len() || history.faces.len() != joined.face_count() {
        return Err(no_history("boolean"));
    }
    let mut sources = Vec::with_capacity(history.faces.len());
    let mut from: Vec<Vec<usize>> = Vec::with_capacity(history.faces.len());
    for face in &history.faces {
        let mut named = BTreeSet::new();
        let mut tools_of = Vec::new();
        if face.change != Change::Generated {
            for origin in &face.origins {
                let FaceOrigin::Face { operand, face } = *origin else {
                    return Err(no_history("boolean"));
                };
                let of = tools.get(operand).and_then(|s| s.sources.get(face)).ok_or_else(|| no_history("boolean"))?;
                named.extend(of.iter().cloned());
                tools_of.push(operand);
            }
        }
        sources.push(named.into_iter().collect());
        from.push(tools_of);
    }
    Ok((Solid { body: joined, sources }, from))
}

/// `solid` with every source under `prefix`.
pub fn prefixed(solid: Solid, prefix: &str) -> Solid {
    let sources = solid.sources.iter().map(|f| f.iter().map(|s| format!("{prefix}/{s}")).collect()).collect();
    Solid { body: solid.body, sources }
}

/// A shell of `target` (version 8 section 5), named through its history over `[target]`: an outer
/// face keeps the sources of its face, except the faces of `open`, which the kernel turns into
/// the rim ring and which keep none (a condition on an open face becomes unresolved); each inner
/// wall, the offset of one outer face, takes that face's sources under `<shell>/inner/`.
pub fn shelled(target: &Solid, body: Body, open: &[usize], shell: &str) -> Result<Solid, Error> {
    let history = body.history().ok_or_else(|| no_history("shell"))?;
    if history.operands != 1 || history.faces.len() != body.face_count() {
        return Err(no_history("shell"));
    }
    let of = |face: usize| target.sources.get(face).ok_or_else(|| no_history("shell"));
    let mut sources = Vec::with_capacity(history.faces.len());
    for face in &history.faces {
        let mut named = BTreeSet::new();
        for origin in &face.origins {
            match *origin {
                FaceOrigin::Face { operand: 0, face } if !open.contains(&face) => named.extend(of(face)?.iter().cloned()),
                FaceOrigin::Face { operand: 0, .. } => {}
                FaceOrigin::Offset { operand: 0, face } => named.extend(of(face)?.iter().map(|s| format!("{shell}/inner/{s}"))),
                _ => return Err(no_history("shell")),
            }
        }
        sources.push(named.into_iter().collect());
    }
    Ok(Solid { body, sources })
}

/// `solid` moved (its faces kept one to one, history over `[solid]`) with every source under
/// `prefix` (`<pattern>/<k>`, version 8 section 5).
pub fn renamed(solid: &Solid, moved: Body, prefix: &str) -> Result<Solid, Error> {
    let history = moved.history().ok_or_else(|| no_history("pattern copy"))?;
    if history.operands != 1 || history.faces.len() != moved.face_count() {
        return Err(no_history("pattern copy"));
    }
    let mut sources = Vec::with_capacity(history.faces.len());
    for face in &history.faces {
        let [FaceOrigin::Face { operand: 0, face }] = face.origins[..] else {
            return Err(no_history("pattern copy"));
        };
        let of = solid.sources.get(face).ok_or_else(|| no_history("pattern copy"))?;
        sources.push(of.iter().map(|s| format!("{prefix}/{s}")).collect());
    }
    Ok(Solid { body: moved, sources })
}

/// Which feature made each sketch's faces, and which sketch each feature used.
#[derive(Default)]
pub struct Owners {
    pub sketch_of: HashMap<String, String>,
    pub feature_of: HashMap<String, String>,
    /// The sources that the step creating them gave to several faces at once, with how many
    /// (version 7 section 5: an imported STEP face split into bands, a round or bevel in pieces).
    pub groups: HashMap<String, usize>,
    /// The patterns and shells by ID (version 8 section 5): their sources hold another source
    /// after the copy number or `inner`, read by the op of the command, never by the ID's shape.
    pub ops: HashMap<String, &'static str>,
}

impl Owners {
    /// The face reference (contract section 7) that `source` names on body `body`.
    pub fn reference(&self, source: &str, body: &str) -> Option<String> {
        let parts: Vec<&str> = source.split('/').collect();
        // Version 8 section 5: `<pattern>/<k>/<source>` and `<shell>/inner/<source>` name the
        // face `<body>/<pattern>/<k>/<tail>` or `<body>/<shell>/inner/<tail>`, the tail being the
        // reference of the inner source without its body.
        if let [first, second, rest @ ..] = parts.as_slice() {
            let tail = || {
                let inner = self.reference(&rest.join("/"), body)?;
                inner.strip_prefix(&format!("{body}/")).map(str::to_string)
            };
            match self.ops.get(*first) {
                Some(&"pattern") if second.parse::<u32>().is_ok_and(|k| k >= 1) && !rest.is_empty() => {
                    return Some(format!("{body}/{first}/{second}/{}", tail()?));
                }
                Some(&"shell") if *second == "inner" && !rest.is_empty() => {
                    return Some(format!("{body}/{first}/inner/{}", tail()?));
                }
                // Version 9 section 5: a wall `<feature>/<sketch>/<kind>/<curve>` is
                // `<body>/<feature>/<sketch>/side/<curve>`; the caps are an extrusion's.
                Some(&("sweep" | "loft")) => {
                    return match rest {
                        [kind, curve] if matches!(*kind, "line" | "arc" | "circle") => {
                            Some(format!("{body}/{first}/{second}/side/{curve}"))
                        }
                        [end] if *second == "cap" && matches!(*end, "start" | "end") => {
                            Some(format!("{body}/{first}/{}/{end}", self.sketch_of.get(*first)?))
                        }
                        _ => None,
                    };
                }
                Some(_) => return None,
                None => {}
            }
        }
        match parts.as_slice() {
            [f, "cap", end @ ("start" | "end")] => {
                Some(format!("{body}/{f}/{}/{end}", self.sketch_of.get(*f)?))
            }
            [h, kind @ ("wall" | "floor"), point] => {
                Some(format!("{body}/{h}/{}/{kind}/{point}", self.sketch_of.get(*h)?))
            }
            [s, "line" | "arc" | "circle", curve] => {
                Some(format!("{body}/{}/{s}/side/{curve}", self.feature_of.get(*s)?))
            }
            [s, "line", _, child] => {
                Some(format!("{body}/{}/{s}/side/{child}", self.feature_of.get(*s)?))
            }
            // Version 7 section 5: an imported face by its STEP entity, a round or bevel by its
            // edge entry.
            [f, kind @ ("face" | "round" | "bevel"), name] => Some(format!("{body}/{f}/{kind}/{name}")),
            _ => None,
        }
    }
}

/// The surface kind of a face (contract section 7; version 7 section 10 adds `bspline` for a
/// B-spline or rational B-spline surface in which the kernel finds no analytic surface).
pub fn surface(body: &Body, face: usize) -> &'static str {
    use kernel::{FaceSurface as S, FaceSurfaceKind as K};
    match kernel::face_surface_kind(body, face) {
        K::Analytic(S::Plane { .. }) => "plane",
        K::Analytic(S::Cylinder { .. }) => "cylinder",
        K::Analytic(S::Cone { .. }) => "cone",
        K::Analytic(S::Sphere { .. }) => "sphere",
        K::Analytic(S::Torus { .. }) => "torus",
        K::Spline => "bspline",
        _ => "other",
    }
}

/// Whether a face is on a surface the worker samples through the kernel's projection (kinds
/// `other` and `bspline`), not in closed form.
pub fn freeform(body: &Body, face: usize) -> bool {
    matches!(surface(body, face), "other" | "bspline")
}

/// The area and centroid of a face from its exact surface and trim, never from a tessellation
/// (a display tessellation is off by 1e-5 relative on curved faces).
pub fn exact_measure(body: &Body, face: usize) -> Result<(f64, [f64; 3]), Error> {
    if let Some(closed) = full_cylinder(body, face).or_else(|| flat_face(body, face)).or_else(|| torus_band(body, face)) {
        return Ok(closed);
    }
    let form = body
        .ops_body()
        .ok_or_else(|| Error::coded("CAD_WORKER", "The CAD kernel cannot measure this body's faces."))?;
    let (ops, order) = &*form;
    let c = ops
        .face_centroid(order, face, 1e-12)
        .map_err(|e| Error::coded("CAD_WORKER", format!("The CAD kernel cannot measure a face: {e}")))?;
    Ok((c.area, c.centroid))
}

/// The area and centroid of a torus band in closed form (version 9 section 12): a face on a torus
/// bounded by whole meridian circles (a circle swept along an arc, version 9 section 5) and the
/// seam parallels between them, or a whole torus. Its angle θ is the seam's span, and its centroid
/// lies on the band's bisector, which passes through the seam's middle, at (R² + r²/2)/R ·
/// sin(θ/2)/(θ/2) from the torus centre: A = 2π r R θ by Pappus, and the first moment of the
/// meridian circle about the axis is ∫ρ² ds = 2π r (R² + r²/2). The kernel's integral of such a
/// face takes 10 to 250 ms; measured against it over 33 bands (θ 10–360 degrees, R/r 1.03–100,
/// tilted frames), within 3e-15 in area and 1e-13 mm in centroid.
fn torus_band(body: &Body, face: usize) -> Option<(f64, [f64; 3])> {
    use kernel::api::record::Vec3;
    use kernel::{EdgeCurveKind, FaceSurface as S, FaceSurfaceKind as K};
    let K::Analytic(S::Torus { center: c, axis, major: big_r, minor: r }) = kernel::face_surface_kind(body, face) else { return None };
    let a = axis.vec();
    let dot = |p: Vec3, q: Vec3| p.x * q.x + p.y * q.y + p.z * q.z;
    let sub = |p: Vec3, q: Vec3| Vec3::new(p.x - q.x, p.y - q.y, p.z - q.z);
    let radial = |p: Vec3| {
        let d = sub(p, c);
        let along = dot(d, a);
        (sub(d, Vec3::new(a.x * along, a.y * along, a.z * along)), along)
    };
    let tau = std::f64::consts::TAU;
    let tol = 1e-9 * big_r.max(1.);
    let mut seam: Option<(f64, usize)> = None;
    let mut meridians = 0;
    for (e, _) in body.topology().face_edge_loops(face)?.into_iter().flatten() {
        let EdgeCurveKind::Circle { center, axis: ea, radius, span } = body.edge_curve(e as usize)?.kind() else { return None };
        let (rad, along) = radial(center);
        let rad = dot(rad, rad).sqrt();
        if rad <= tol && dot(ea.vec(), a).abs() >= 1. - 1e-12 {
            // a parallel, the seam along the sweep: its span is the band's angle
            if seam.is_some_and(|(t, _)| (t - span).abs() > 1e-12) {
                return None;
            }
            seam = Some((span, e as usize));
        } else if (radius - r).abs() <= tol && along.abs() <= tol && (rad - big_r).abs() <= tol && (span - tau).abs() <= 1e-12 {
            meridians += 1;
        } else {
            return None;
        }
    }
    let (theta, edge) = seam?;
    let whole = (theta - tau).abs() <= 1e-12;
    if !(meridians == 2 || (whole && meridians >= 1)) {
        return None;
    }
    let area = tau * r * big_r * theta;
    if whole {
        return Some((area, [c.x, c.y, c.z]));
    }
    let (u, _) = radial(kernel::edge_middle(body, edge).ok()??);
    let ul = dot(u, u).sqrt();
    if ul <= 0. {
        return None;
    }
    let rho = (big_r * big_r + r * r / 2.) / big_r * (theta / 2.).sin() / (theta / 2.);
    Some((area, [c.x + u.x / ul * rho, c.y + u.y / ul * rho, c.z + u.z / ul * rho]))
}

/// The area and centroid of a whole cylinder band in closed form: a face on a cylinder bounded by
/// two full circles of its radius centred on its axis, joined by seam lines along it (a hole's
/// wall, a boss's side), has area 2 pi r h and its centroid halfway between the circles' centres.
/// The kernel's integral of such a face takes some ten milliseconds, a plate of many holes
/// seconds; any other face is integrated.
fn full_cylinder(body: &Body, face: usize) -> Option<(f64, [f64; 3])> {
    use kernel::{EdgeCurveKind, FaceSurface as S, FaceSurfaceKind as K};
    let K::Analytic(S::Cylinder { origin, axis, radius }) = kernel::face_surface_kind(body, face) else { return None };
    let a = axis.vec();
    let edges: Vec<usize> = body.topology().face_edge_loops(face)?.into_iter().flatten().map(|(e, _)| e as usize).collect();
    let tol = 1e-12 * radius.max(1.);
    let off_axis = |p: kernel::api::record::Vec3| {
        let d = kernel::api::record::Vec3::new(p.x - origin.x, p.y - origin.y, p.z - origin.z);
        let along = d.x * a.x + d.y * a.y + d.z * a.z;
        let r = kernel::api::record::Vec3::new(d.x - along * a.x, d.y - along * a.y, d.z - along * a.z);
        (r.x * r.x + r.y * r.y + r.z * r.z).sqrt()
    };
    let mut centres = Vec::new();
    for e in edges {
        match body.edge_curve(e)?.kind() {
            EdgeCurveKind::Circle { center, axis: c, radius: r, span } => {
                let parallel = (c.vec().x * a.x + c.vec().y * a.y + c.vec().z * a.z).abs();
                if (span - std::f64::consts::TAU).abs() > 1e-12 || (r - radius).abs() > tol || (parallel - 1.).abs() > 1e-12 || off_axis(center) > tol {
                    return None;
                }
                centres.push(center);
            }
            EdgeCurveKind::Line => {}
            _ => return None,
        }
    }
    let [p, q] = centres[..] else { return None };
    let h = ((p.x - q.x) * a.x + (p.y - q.y) * a.y + (p.z - q.z) * a.z).abs();
    Some((std::f64::consts::TAU * radius * h, [(p.x + q.x) / 2., (p.y + q.y) / 2., (p.z + q.z) / 2.]))
}

/// The area and centroid of a planar face in closed form when each of its loops is a polygon of
/// straight edges or one full circle (a plate's cap around its holes): the loops' signed areas
/// about the face's normal (a polygon's by its triangles from its first vertex, a circle's
/// pi r^2) add up to the face's, and their area-weighted centroids to its centroid. Any other
/// planar face is integrated.
fn flat_face(body: &Body, face: usize) -> Option<(f64, [f64; 3])> {
    use kernel::api::record::Vec3;
    use kernel::{EdgeCurveKind, FaceSurface as S, FaceSurfaceKind as K};
    let K::Analytic(S::Plane { normal, .. }) = kernel::face_surface_kind(body, face) else { return None };
    let n = normal.vec();
    let dot = |a: Vec3, b: Vec3| a.x * b.x + a.y * b.y + a.z * b.z;
    let cross = |a: Vec3, b: Vec3| Vec3::new(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x);
    let (mut area, mut moment) = (0., Vec3::new(0., 0., 0.));
    for lp in body.topology().face_edge_loops(face)? {
        if let [(e, forward)] = lp[..] {
            // One closed edge: a full circle about the face's normal.
            let EdgeCurveKind::Circle { center, axis, radius, span } = body.edge_curve(e as usize)?.kind() else { return None };
            let along = dot(axis.vec(), n);
            if (span - std::f64::consts::TAU).abs() > 1e-12 || (along.abs() - 1.).abs() > 1e-12 {
                return None;
            }
            let sign = if (along > 0.) == forward { 1. } else { -1. };
            let a = sign * std::f64::consts::PI * radius * radius;
            area += a;
            moment = Vec3::new(moment.x + a * center.x, moment.y + a * center.y, moment.z + a * center.z);
            continue;
        }
        // A polygon: each edge straight, its points in loop order.
        let mut points = Vec::with_capacity(lp.len());
        for (e, forward) in lp {
            let curve = body.edge_curve(e as usize)?;
            if !matches!(curve.kind(), EdgeCurveKind::Line) {
                return None;
            }
            let [t0, t1] = curve.interval();
            points.push(curve.point(if forward { t0 } else { t1 })?);
        }
        let o = *points.first()?;
        for w in points.windows(2).skip(1) {
            let (p, q) = (w[0], w[1]);
            let c = cross(Vec3::new(p.x - o.x, p.y - o.y, p.z - o.z), Vec3::new(q.x - o.x, q.y - o.y, q.z - o.z));
            let a = 0.5 * dot(c, n);
            area += a;
            moment = Vec3::new(
                moment.x + a * (o.x + p.x + q.x) / 3.,
                moment.y + a * (o.y + p.y + q.y) / 3.,
                moment.z + a * (o.z + p.z + q.z) / 3.,
            );
        }
    }
    // A face turned against its surface's normal has every loop's sign reversed: the same face.
    (area.abs() > 0.).then(|| (area.abs(), [moment.x / area, moment.y / area, moment.z / area]))
}

/// One protocol 4 face table entry: the protocol 3 entry plus its surface kind.
#[derive(Serialize)]
pub struct ModelFace {
    pub index: usize,
    pub reference: Option<String>,
    pub sources: Vec<String>,
    pub area_mm2: f64,
    pub centroid_mm: [f64; 3],
    pub kelvin: Option<f64>,
    pub surface: &'static str,
}

/// The face tables of every body (in the order given), with each condition on its face, and the
/// sources in `created` that name no face of their own (contract version 4 section 5): sources
/// that yield zero faces or several, and those of a merged face. A face has a reference only when
/// it has exactly one source and no other face of any body carries that source.
pub fn model_faces(
    bodies: &[(&str, &Solid)],
    created: &BTreeSet<String>,
    owners: &Owners,
    conditions: &[FixedTemperature],
) -> Result<(Vec<Vec<ModelFace>>, Vec<String>), Error> {
    let refs = references(bodies, owners);
    let mut resolved = HashSet::new();
    let mut tables = Vec::with_capacity(bodies.len());
    for ((_, solid), refs) in bodies.iter().zip(refs) {
        let mut table = Vec::with_capacity(solid.sources.len());
        for (index, (sources, reference)) in solid.sources.iter().zip(refs).enumerate() {
            if reference.is_some() {
                resolved.insert(sources[0].clone());
            }
            let (area_mm2, centroid_mm) = exact_measure(&solid.body, index)?;
            table.push(ModelFace {
                index,
                reference,
                sources: sources.clone(),
                area_mm2,
                centroid_mm,
                kelvin: None,
                surface: surface(&solid.body, index),
            });
        }
        tables.push(table);
    }
    let mut seen = HashSet::new();
    for c in conditions {
        check(
            (1.0..=2000.0).contains(&c.kelvin),
            "CAD_RANGE",
            "Fixed temperature must be between 1 and 2000 K",
        )?;
        check(
            seen.insert(&c.face),
            "CAD_CONDITION_OVERLAP",
            "Duplicate CAD boundary condition",
        )?;
        let face = tables
            .iter_mut()
            .flatten()
            .find(|f| f.reference.as_ref() == Some(&c.face))
            .ok_or_else(|| {
                Error::coded(
                    "CAD_REF_UNRESOLVED",
                    "CAD boundary reference does not resolve to one face",
                )
            })?;
        face.kelvin = Some(c.kelvin);
        // A group's reference names every face of the group (version 7 section 5).
        for other in tables.iter_mut().flatten().filter(|f| f.reference.as_ref() == Some(&c.face)) {
            other.kelvin = Some(c.kelvin);
        }
    }
    let mut expected: BTreeSet<&String> = created.iter().collect();
    for (_, solid) in bodies {
        expected.extend(solid.sources.iter().flatten());
    }
    let unresolved = expected
        .into_iter()
        .filter(|s| !resolved.contains(*s))
        .cloned()
        .collect();
    Ok((tables, unresolved))
}

/// The reference of every face of every body (in the order given): a face has one only when it
/// has exactly one source and no other face of any body carries that source; or (version 7
/// section 5) when its one source is a group's, and exactly the group's number of faces carry it,
/// each as its only source: then every face of the group has the group's reference.
pub fn references(bodies: &[(&str, &Solid)], owners: &Owners) -> Vec<Vec<Option<String>>> {
    let mut carriers: HashMap<&str, usize> = HashMap::new();
    let mut alone: HashMap<&str, usize> = HashMap::new();
    for (_, solid) in bodies {
        for sources in &solid.sources {
            for s in sources {
                *carriers.entry(s).or_default() += 1;
            }
            if let [s] = sources.as_slice() {
                *alone.entry(s).or_default() += 1;
            }
        }
    }
    let named = |s: &str| {
        let n = carriers[s];
        n == 1 || owners.groups.get(s).is_some_and(|&k| k == n && alone.get(s) == Some(&n))
    };
    bodies
        .iter()
        .map(|(id, solid)| {
            solid
                .sources
                .iter()
                .map(|sources| match sources.as_slice() {
                    [s] if named(s) => owners.reference(s, id),
                    _ => None,
                })
                .collect()
        })
        .collect()
}

/// The result of an edit of one body (a fillet, chamfer, offset or delete), named through its
/// history over `[target]`: a face from faces of the target keeps their sources, a face made in
/// place of target edges takes `edge(e)` of each, an offset of a target face that face's sources,
/// and a face made from nothing has none. Refused as `CAD_WORKER` `history` without an exact
/// history.
pub fn modified(target: &Solid, body: Body, edge: &dyn Fn(usize) -> Option<String>) -> Result<Solid, Error> {
    let history = body.history().ok_or_else(|| no_history("edit"))?;
    if history.operands != 1 || history.faces.len() != body.face_count() {
        return Err(no_history("edit"));
    }
    let mut sources = Vec::with_capacity(history.faces.len());
    for face in &history.faces {
        let mut named = BTreeSet::new();
        let mut along = BTreeSet::new();
        for origin in &face.origins {
            match *origin {
                FaceOrigin::Face { operand: 0, face } | FaceOrigin::Offset { operand: 0, face } => {
                    named.extend(target.sources.get(face).ok_or_else(|| no_history("edit"))?.iter().cloned());
                }
                FaceOrigin::Edge { operand: 0, edge: e } => along.extend(edge(e)),
                _ => return Err(no_history("edit")),
            }
        }
        // A face made along the edges of one entry is that entry's; one where several meet (the
        // rolling ball of a corner) is made new and has no source (version 7 section 5).
        if along.len() == 1 {
            named.extend(along);
        }
        sources.push(named.into_iter().collect());
    }
    Ok(Solid { body, sources })
}
