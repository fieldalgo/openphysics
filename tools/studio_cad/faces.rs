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
    combined(target, tool, op, code, strict, &Body::validity)
}

/// What is wrong with a body as a solid, empty when it is sound: [`Body::validity`], or nothing asked ([`unchecked`]).
pub type Soundness<'a> = dyn Fn(&Body) -> Vec<String> + 'a;

/// The [`Soundness`] of a step whose last result the caller checks: a check measures the body's whole volume.
pub fn unchecked(_: &Body) -> Vec<String> {
    Vec::new()
}

/// [`combine_with`], its result checked by `faults`.
pub fn combined(target: &Solid, tool: &Solid, op: BoolOp, code: &'static str, strict: bool, faults: &Soundness<'_>) -> Result<Solid, Error> {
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
    let invalid = faults(&body);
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

/// The outer faces of an enclosure (version 16 section 6.1): a box's, a cylinder's and a sphere's.
pub const ENCLOSURE_FACES: [&str; 10] =
    ["x_low", "x_high", "y_low", "y_high", "z_low", "z_high", "side", "low", "high", "surface"];
/// A 0-based index as a source writes it: decimal digits without a leading zero.
fn is_index(text: &str) -> bool {
    !text.is_empty() && text.bytes().all(|b| b.is_ascii_digit()) && (text == "0" || !text.starts_with('0'))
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
                // Version 16 sections 5.1, 6.1 and 6.2: a repair's patch `<repair>/patch/<k>`, an
                // enclosure's outer face `<enclosure>/<face>` and a cavity's wall `<cavity>/wall/<n>` are
                // `<body>/<source>`.
                Some(&"repair") if *second == "patch" && matches!(rest, [k] if is_index(k)) => {
                    return Some(format!("{body}/{source}"));
                }
                Some(&"enclosure") if rest.is_empty() && ENCLOSURE_FACES.contains(second) => {
                    return Some(format!("{body}/{source}"));
                }
                Some(&"cavity") if *second == "wall" && matches!(rest, [n] if is_index(n)) => {
                    return Some(format!("{body}/{source}"));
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
    if let Some(closed) = full_cylinder(body, face)
        .or_else(|| flat_face(body, face))
        .or_else(|| torus_band(body, face))
        .or_else(|| screw_wall(body, face))
    {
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

/// The most threads [`exact_measures`] uses (each holds a copy of the body), and the fewest faces it
/// starts one for.
const MEASURE_THREADS: usize = 4;
const FACES_PER_THREAD: usize = 16;

/// [`exact_measure`] of the first `n` faces of `body`, in face order, on several threads. The faces are
/// independent integrals of some milliseconds each, but the kernel holds the body locked during each one, so
/// every further thread measures its own body made from the same record: the form the kernel integrates is
/// made from the record, so the numbers are the same to the bit whichever thread measures a face. The error,
/// if any, is the first failing face's, as when the faces are measured one after another.
/// `tests/simcase/test_studio_cad_face_threads.py` compares whole replies on 1, 2 and 4 CPUs.
pub fn exact_measures(body: &Body, n: usize) -> Result<Vec<(f64, [f64; 3])>, Error> {
    use std::sync::atomic::{AtomicUsize, Ordering};
    let threads = std::thread::available_parallelism().map_or(1, usize::from).min(MEASURE_THREADS).min(n / FACES_PER_THREAD);
    let record = if threads > 1 { kernel::shared_brep_record(body).ok() } else { None };
    let Some(record) = record else {
        return (0..n).map(|face| exact_measure(body, face)).collect();
    };
    let next = AtomicUsize::new(0);
    let work = |body: &Body| {
        let mut out = Vec::new();
        loop {
            let face = next.fetch_add(1, Ordering::Relaxed);
            if face >= n {
                return out;
            }
            out.push((face, exact_measure(body, face)));
        }
    };
    let mut measured: Vec<(usize, Result<(f64, [f64; 3]), Error>)> = std::thread::scope(|scope| {
        let others: Vec<_> = (1..threads)
            .filter_map(|_| {
                // A thread that cannot start, or a copy the kernel refuses, leaves its share to the others.
                std::thread::Builder::new()
                    .stack_size(8 << 20)
                    .spawn_scoped(scope, || Body::from_record((*record).clone()).map_or_else(|_| Vec::new(), |copy| work(&copy)))
                    .ok()
            })
            .collect();
        let mut all = work(body);
        for other in others {
            all.extend(other.join().unwrap_or_else(|panic| std::panic::resume_unwind(panic)));
        }
        all
    });
    measured.sort_by_key(|&(face, _)| face);
    measured.into_iter().map(|(_, m)| m).collect()
}

/// [`exact_measures`] of every body, in body order: the bodies whose faces one thread measures at once, on up
/// to as many threads as the machine has cores (a package has hundreds of bodies of a few faces), then the
/// others one after another, each on its own threads. Each body's answer is the one it gives alone.
fn bodies_measures(bodies: &[(&str, &Solid)]) -> Vec<Result<Vec<(f64, [f64; 3])>, Error>> {
    let faces = |k: usize| bodies[k].1.sources.len();
    let (small, large): (Vec<usize>, Vec<usize>) = (0..bodies.len()).partition(|&k| faces(k) < 2 * FACES_PER_THREAD);
    let of = |k: usize| exact_measures(&bodies[k].1.body, faces(k));
    let answers = crate::plc::each_at_once(small.len(), |i| of(small[i]));
    let mut all: Vec<(usize, _)> = small.iter().copied().zip(answers).collect();
    all.extend(large.into_iter().map(|k| (k, of(k))));
    all.sort_by_key(|&(k, _)| k);
    all.into_iter().map(|(_, m)| m).collect()
}

/// A clamped B-spline curve in homogeneous coordinates (`[x w, y w, z w, w]`; w = 1 for a
/// polynomial one) at `t`: its point and first derivative.
fn nurbs_point(knots: &[f64], ctrl: &[[f64; 4]], t: f64) -> Option<([f64; 3], [f64; 3])> {
    let n = ctrl.len();
    let p = knots.len().checked_sub(n + 1)?;
    if p == 0 || n <= p {
        return None;
    }
    let k = (p..n).rev().find(|&i| knots[i] <= t).unwrap_or(p).min(n - 1);
    // de Boor for the value, and on the derivative's control points for the slope
    let boor = |deg: usize, pts: &[[f64; 4]], kn: &[f64], span: usize| -> [f64; 4] {
        let mut d: Vec<[f64; 4]> = (0..=deg).map(|j| pts[j + span - deg]).collect();
        for r in 1..=deg {
            for j in (r..=deg).rev() {
                let i = j + span - deg;
                let den = kn[i + deg + 1 - r] - kn[i];
                let a = if den > 0. { (t - kn[i]) / den } else { 0. };
                for c in 0..4 {
                    d[j][c] = (1. - a) * d[j - 1][c] + a * d[j][c];
                }
            }
        }
        d[deg]
    };
    let value = boor(p, ctrl, knots, k);
    let dpts: Vec<[f64; 4]> = (0..n - 1)
        .map(|i| {
            let den = knots[i + p + 1] - knots[i + 1];
            let f = if den > 0. { p as f64 / den } else { 0. };
            std::array::from_fn(|c| f * (ctrl[i + 1][c] - ctrl[i][c]))
        })
        .collect();
    let slope = if p == 1 { dpts[k - 1] } else { boor(p - 1, &dpts, &knots[1..knots.len() - 1], k - 1) };
    let w = value[3];
    if !(w.abs() > 0.) {
        return None;
    }
    let point = [value[0] / w, value[1] / w, value[2] / w];
    let deriv = std::array::from_fn(|c| (slope[c] - point[c] * slope[3]) / w);
    Some((point, deriv))
}

/// A wall swept by a screw motion (a sweep along a helix, version 9 section 3) whose trim is its
/// whole parameter rectangle: profile P(w) (homogeneous B-spline) for w in `w`, turned about the
/// unit axis `k` through `o` by θ in `th` and risen `rise` θ along it.
struct Screw {
    knots: Vec<f64>,
    ctrl: Vec<[f64; 4]>,
    o: [f64; 3],
    k: [f64; 3],
    rise: f64,
    w: [f64; 2],
    th: [f64; 2],
}

fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

impl Screw {
    /// The wall of face `face` of `record`, when it is one: its definition read, its trim the
    /// rectangle of straight pcurves along the domain's sides, and the face's vertices on the
    /// rectangle's corners as this reads the wall (else `None`, and the kernel measures it).
    fn of(record: &kernel::api::record::brep::Brep, face: usize) -> Option<Screw> {
        use kernel::api::record::brep::sweep::SweepMotion;
        use kernel::api::record::brep::{Curve, Curve2, Loop, Surface};
        let f = record.faces.get(face)?;
        let Surface::Sweep { definition: d } = &f.surface else { return None };
        let SweepMotion::Screw { origin: o, axis: k, pitch, law: None } = &d.motion else { return None };
        let (knots, ctrl): (Vec<f64>, Vec<[f64; 4]>) = match &d.profile {
            Curve::Spline { knots, points } => (knots.clone(), points.iter().map(|p| [p[0], p[1], p[2], 1.]).collect()),
            Curve::RationalSpline { knots, homogeneous } => (knots.clone(), homogeneous.clone()),
            _ => return None,
        };
        let [[u0, u1], [v0, v1]] = f.domain;
        let [Loop::Edges { edges }] = f.loops.as_slice() else { return None };
        let tol = 1e-12 * (1. + u1.abs().max(v1.abs()));
        let side = |q: [f64; 2]| (q[0] - u0).abs() <= tol || (q[0] - u1).abs() <= tol || (q[1] - v0).abs() <= tol || (q[1] - v1).abs() <= tol;
        for e in edges {
            let Curve2::Spline { knots: pk, points } = &e.pcurve else { return None };
            let [a, b] = points.as_slice() else { return None };
            if pk.len() != 4 || !side(*a) || !side(*b) || !((a[0] - b[0]).abs() <= tol || (a[1] - b[1]).abs() <= tol) {
                return None;
            }
        }
        // the face's (u, v) to the definition's (w, t), and t to the turn angle θ
        let (p, q) = if d.map.swapped { ([v0, v1], [u0, u1]) } else { ([u0, u1], [v0, v1]) };
        let ws = p.map(|x| d.map.a[0] + d.map.b[0] * x);
        let ts = q.map(|x| d.map.a[1] + d.map.b[1] * x);
        let st = &d.stations;
        let theta = |t: f64| -> Option<f64> {
            let i = (0..st.len().checked_sub(1)?).find(|&i| t <= st[i + 1] + 1e-12 * (1. + t.abs())).unwrap_or(st.len() - 2);
            let s = 2. * (t - st[i]) / (st[i + 1] - st[i]) - 1.;
            let tau = (d.half_angles.get(i)? / 2.).tan();
            Some((st[i] + st[i + 1]) / 2. + 2. * (tau * s).atan())
        };
        let wall = Screw {
            knots,
            ctrl,
            o: *o,
            k: *k,
            rise: pitch / std::f64::consts::TAU,
            w: [ws[0].min(ws[1]), ws[0].max(ws[1])],
            th: [theta(ts[0].min(ts[1]))?, theta(ts[0].max(ts[1]))?],
        };
        let corners = [wall.at(wall.w[0], wall.th[0])?, wall.at(wall.w[0], wall.th[1])?, wall.at(wall.w[1], wall.th[0])?, wall.at(wall.w[1], wall.th[1])?];
        let size = corners.iter().flat_map(|c| c.iter()).fold(1f64, |m, x| m.max(x.abs()));
        for e in edges {
            let edge = record.edges.get(e.edge as usize)?;
            for &v in &edge.vertices {
                let p = record.vertices.get(v as usize)?.point;
                let near = corners.iter().map(|c| ((c[0] - p[0]).powi(2) + (c[1] - p[1]).powi(2) + (c[2] - p[2]).powi(2)).sqrt()).fold(f64::INFINITY, f64::min);
                if near > 1e-9 * size {
                    return None;
                }
            }
        }
        Some(wall)
    }

    /// The profile's point at w, as its offset r from `o`, split along `k` and square to it.
    fn arm(&self, w: f64) -> Option<(f64, [f64; 3], [f64; 3], [f64; 3])> {
        let (pt, dp) = nurbs_point(&self.knots, &self.ctrl, w)?;
        let r = [pt[0] - self.o[0], pt[1] - self.o[1], pt[2] - self.o[2]];
        let along = dot3(r, self.k);
        let perp = [r[0] - along * self.k[0], r[1] - along * self.k[1], r[2] - along * self.k[2]];
        Some((along, perp, cross3(self.k, perp), dp))
    }

    fn at(&self, w: f64, th: f64) -> Option<[f64; 3]> {
        let (along, perp, turned, _) = self.arm(w)?;
        Some(std::array::from_fn(|c| self.o[c] + th.cos() * perp[c] + th.sin() * turned[c] + (along + self.rise * th) * self.k[c]))
    }

    /// The knot spans of the profile within `w`, as break points.
    fn breaks(&self) -> Vec<f64> {
        let mut b: Vec<f64> = self.knots.iter().copied().filter(|&x| x > self.w[0] && x < self.w[1]).collect();
        b.insert(0, self.w[0]);
        b.push(self.w[1]);
        b.dedup();
        b
    }

    /// Area and centroid. At profile point P(w) the element is |P'(w) × (k × (P(w) − o) + k rise)|
    /// dw dθ, the same at every angle θ, so A = Δθ ∫ e(w) dw, and the first moment is
    /// ∫ e(w) [∫ R(θ) dθ (P(w) − o) + k rise ∫ θ dθ] dw with ∫ R(θ) dθ in closed form: one integral
    /// along the profile, 24-point Gauss–Legendre on each knot span (to rounding on these smooth
    /// spans).
    fn measure(&self) -> Option<(f64, [f64; 3])> {
        let n = 24;
        let gl: Vec<(f64, f64)> = (1..=n)
            .map(|i| {
                let mut x = (std::f64::consts::PI * (i as f64 - 0.25) / (n as f64 + 0.5)).cos();
                let mut dp = 0.;
                for _ in 0..100 {
                    let (mut p0, mut p1) = (1., x);
                    for m in 2..=n {
                        let p2 = ((2 * m - 1) as f64 * x * p1 - (m - 1) as f64 * p0) / m as f64;
                        p0 = p1;
                        p1 = p2;
                    }
                    dp = n as f64 * (x * p1 - p0) / (x * x - 1.);
                    let dx = p1 / dp;
                    x -= dx;
                    if dx.abs() < 1e-16 {
                        break;
                    }
                }
                (x, 2. / ((1. - x * x) * dp * dp))
            })
            .collect();
        let [th0, th1] = self.th;
        let dth = th1 - th0;
        // ∫ R(θ) dθ applied to r: (sin θ1 − sin θ0) r⊥ + (cos θ0 − cos θ1) k × r⊥ + Δθ (r·k) k
        let (ds, dc) = (th1.sin() - th0.sin(), th0.cos() - th1.cos());
        let (mut a, mut m) = (0., [0.; 3]);
        for span in self.breaks().windows(2) {
            let (lo, hi) = (span[0], span[1]);
            for &(x, wt) in &gl {
                let (along, perp, turned, dp) = self.arm(lo + (hi - lo) * (x + 1.) / 2.)?;
                let vel = std::array::from_fn(|c| turned[c] + self.k[c] * self.rise);
                let c = cross3(dp, vel);
                let e = dot3(c, c).sqrt() * wt * (hi - lo) / 2.;
                a += e * dth;
                let height = along * dth + self.rise * (th1 * th1 - th0 * th0) / 2.;
                for c in 0..3 {
                    m[c] += e * (ds * perp[c] + dc * turned[c] + height * self.k[c]);
                }
            }
        }
        (a > 0.).then(|| (a, std::array::from_fn(|c| self.o[c] + m[c] / a)))
    }

    /// The least and greatest of world coordinate `j` on the wall. At a profile point the
    /// coordinate is A cos θ + B sin θ + C θ + D, whose turning points in θ are in closed form; over
    /// the profile, the best of 64 points per knot span, refined by golden sections.
    fn extent(&self, j: usize) -> Option<[f64; 2]> {
        let [th0, th1] = self.th;
        let along_axis = |w: f64| -> Option<[f64; 2]> {
            let (along, perp, turned, _) = self.arm(w)?;
            let (a, b, c, d) = (perp[j], turned[j], self.rise * self.k[j], self.o[j] + along * self.k[j]);
            let f = |t: f64| a * t.cos() + b * t.sin() + c * t + d;
            let mut lo = f(th0).min(f(th1));
            let mut hi = f(th0).max(f(th1));
            // f'(θ) = −a sin θ + b cos θ + c = M sin(φ − θ) + c, M = |(a, b)|, φ = atan2(b, a)
            let big = (a * a + b * b).sqrt();
            if big > 0. && c.abs() <= big {
                let phi = b.atan2(a);
                let alpha = (-c / big).asin();
                for base in [phi - alpha, phi - (std::f64::consts::PI - alpha)] {
                    let tau = std::f64::consts::TAU;
                    let mut t = base + ((th0 - base) / tau).ceil() * tau;
                    while t <= th1 {
                        let v = f(t);
                        lo = lo.min(v);
                        hi = hi.max(v);
                        t += tau;
                    }
                }
            }
            Some([lo, hi])
        };
        let mut out = [f64::INFINITY, f64::NEG_INFINITY];
        for side in 0..2 {
            let value = |w: f64| along_axis(w).map(|r| if side == 0 { -r[0] } else { r[1] });
            let mut best = (f64::NEG_INFINITY, self.w[0]);
            let mut ws = Vec::new();
            for span in self.breaks().windows(2) {
                for i in 0..64 {
                    ws.push(span[0] + (span[1] - span[0]) * i as f64 / 64.);
                }
            }
            ws.push(self.w[1]);
            let values: Vec<f64> = ws.iter().map(|&w| value(w)).collect::<Option<_>>()?;
            for (i, &v) in values.iter().enumerate() {
                if v > best.0 {
                    best = (v, i as f64);
                }
            }
            let i = best.1 as usize;
            let (mut a, mut b) = (ws[i.saturating_sub(1)], ws[(i + 1).min(ws.len() - 1)]);
            let g = (5f64.sqrt() - 1.) / 2.;
            let (mut x1, mut x2) = (b - g * (b - a), a + g * (b - a));
            let (mut f1, mut f2) = (value(x1)?, value(x2)?);
            for _ in 0..200 {
                if f1 > f2 {
                    b = x2;
                    x2 = x1;
                    f2 = f1;
                    x1 = b - g * (b - a);
                    f1 = value(x1)?;
                } else {
                    a = x1;
                    x1 = x2;
                    f1 = f2;
                    x2 = a + g * (b - a);
                    f2 = value(x2)?;
                }
                if (b - a).abs() <= 1e-15 * (1. + a.abs()) {
                    break;
                }
            }
            let v = best.0.max(f1).max(f2);
            if side == 0 {
                out[0] = -v;
            } else {
                out[1] = v;
            }
        }
        Some(out)
    }
}

/// The area and centroid of a screw wall ([`Screw::measure`]). The kernel's own integral of a
/// 20-turn wall takes 7.5 s and is off by 1.2e-7 relative.
fn screw_wall(body: &Body, face: usize) -> Option<(f64, [f64; 3])> {
    Screw::of(&*kernel::shared_brep_record(body).ok()?, face)?.measure()
}

/// The bounding box of a body whose faces are screw walls and planes, every plane's edges on a
/// wall: the walls' extents, in closed form along the turns ([`Screw::extent`]). The kernel's box
/// of such a body bounds the walls' nets (8.2e-6 mm wide of a 20-turn helix's).
pub fn screw_box(body: &Body) -> Option<[[f64; 3]; 2]> {
    use kernel::api::record::brep::{Loop, Surface};
    let record = kernel::shared_brep_record(body).ok()?;
    let mut walls = Vec::new();
    let mut on_walls = HashSet::new();
    for (i, f) in record.faces.iter().enumerate() {
        if matches!(f.surface, Surface::Sweep { .. }) {
            walls.push(Screw::of(&record, i)?);
            for l in &f.loops {
                if let Loop::Edges { edges } = l {
                    on_walls.extend(edges.iter().map(|e| e.edge));
                }
            }
        }
    }
    if walls.is_empty() {
        return None;
    }
    for f in &record.faces {
        match f.surface {
            Surface::Sweep { .. } => {}
            Surface::Plane { .. } | Surface::PlaneThrough { .. } => {
                for l in &f.loops {
                    let Loop::Edges { edges } = l else { return None };
                    if !edges.iter().all(|e| on_walls.contains(&e.edge)) {
                        return None;
                    }
                }
            }
            _ => return None,
        }
    }
    let mut out = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
    for wall in &walls {
        for j in 0..3 {
            let [lo, hi] = wall.extent(j)?;
            out[0][j] = out[0][j].min(lo);
            out[1][j] = out[1][j].max(hi);
        }
    }
    Some(out)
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

/// The finest chord count [`edge_moment`] refines a curved edge to (2^12 chords).
const MOMENT_LEVELS: usize = 12;

/// Half the integral of x × dx along edge `e` from its start to its end, in mm² (cad_document_v16.md section 16,
/// "Pressure on curved faces"): exact for a straight edge (half the cross product of its ends); else Romberg's
/// extrapolation of the chord sums over 1, 2, 4, ... equal steps of the curve's parameter, stopped where two levels
/// agree to 1e-13 of the largest |x|² on the edge. `None` where the curve does not evaluate, or the levels do not agree by
/// 2^[`MOMENT_LEVELS`] chords (a polyline's corner between the steps, say): no estimate is given in its place.
fn edge_moment(body: &Body, e: usize) -> Option<[f64; 3]> {
    use kernel::EdgeCurveKind;
    let curve = body.edge_curve(e)?;
    let [t0, t1] = curve.interval();
    let at = |t: f64| curve.point(t).map(|p| [p.x, p.y, p.z]).filter(|p| p.iter().all(|v| v.is_finite()));
    let cross = |a: [f64; 3], b: [f64; 3]| [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    let (p0, p1) = (at(t0)?, at(t1)?);
    if matches!(curve.kind(), EdgeCurveKind::Line) {
        return Some(cross(p0, p1).map(|v| 0.5 * v));
    }
    let mut points = vec![p0, p1];
    let mut table: Vec<[f64; 3]> = Vec::new();
    for level in 0..=MOMENT_LEVELS {
        if level > 0 {
            // the new midpoints between the points of the level before
            let n = points.len() - 1;
            let mut finer = Vec::with_capacity(2 * n + 1);
            for k in 0..n {
                finer.push(points[k]);
                finer.push(at(t0 + (t1 - t0) * (2 * k + 1) as f64 / (2 * n) as f64)?);
            }
            finer.push(points[n]);
            points = finer;
        }
        let (mut sum, mut scale) = ([0.; 3], p0.iter().map(|v| v * v).sum::<f64>());
        for w in points.windows(2) {
            let c = cross(w[0], w[1]);
            for i in 0..3 {
                sum[i] += 0.5 * c[i];
            }
            scale = f64::max(scale, w[1].iter().map(|v| v * v).sum::<f64>());
        }
        // Romberg's row: each column removes the next even power of the step
        let mut row = vec![sum];
        for (j, earlier) in table.iter().enumerate() {
            let f = 4f64.powi(j as i32 + 1);
            let prev = row[j];
            row.push([0, 1, 2].map(|i| prev[i] + (prev[i] - earlier[i]) / (f - 1.)));
        }
        if level > 1 {
            let (last, before) = (row[row.len() - 1], table[table.len() - 1]);
            if (0..3).all(|i| (last[i] - before[i]).abs() <= 1e-13 * scale.max(f64::MIN_POSITIVE)) {
                return Some(last);
            }
        }
        table = row;
    }
    None
}

/// Half the integral of x × dx round face `face`'s loops as the body stores them, each edge along or against its
/// curve, in mm²: by Stokes' theorem the face's vector area, the integral of its normal, with the normal the loops run
/// round (cad_document_v16.md section 16). It depends only on the face's boundary, so a face without loops (a whole
/// sphere or torus) has none. `None` where an edge's [`edge_moment`] is `None` or the face's loops are not known.
pub fn loop_area(body: &Body, face: usize) -> Option<[f64; 3]> {
    let mut total = [0.; 3];
    for lp in body.topology().face_edge_loops(face)? {
        for (e, forward) in lp {
            let m = edge_moment(body, e as usize)?;
            let sign = if forward { 1. } else { -1. };
            for i in 0..3 {
                total[i] += sign * m[i];
            }
        }
    }
    Some(total)
}

/// Each face's vector area, the integral of the body's outward normal over it, in mm² (cad_document_v16.md section
/// 16), in face order: [`loop_area`] with its sign set face by face. A body's loops need not all run one way (an
/// imported body's run round each face's surface, a revolved one's round its faces), and a body revolved the other way
/// round has its faces' senses reversed with its loops, so neither tells alone. The kernel's display mesh tells: each
/// face takes the sign that agrees with its own display triangles' vector area, and the display mesh's way is checked
/// once by where the material is: up to three plane faces, largest first, each at the middle of its largest display
/// triangle, are stepped off each way along that triangle's normal, 0.001 mm and farther (0.01, 0.1, 0.5 mm) while a
/// step is still within the body's tolerance, and the kernel's exact point classification says which side is inside.
/// A face is `None` where an edge gives no moment, or where the two disagree beyond rounding on a face whose vector is
/// not negligible (more than 1e-9 of its display area); every face is `None` where no plane face decides the mesh's
/// way. No sign is guessed.
pub fn outward_areas(body: &Body) -> Vec<Option<[f64; 3]>> {
    use kernel::api::record::Vec3;
    use kernel::{FaceSurfaceKind as K, PointClass as C};
    let n = body.face_count();
    let Ok(mesh) = body.mesh(&kernel::MeshTolerance::chord(0.01)) else { return vec![None; n] };
    let (mut shown, mut size) = (vec![[0.; 3]; n], vec![0.; n]);
    let mut largest: Vec<Option<(f64, [f64; 3], [f64; 3])>> = vec![None; n];
    for (t, &owner) in mesh.triangles.iter().zip(&mesh.tri_face) {
        let f = owner as usize;
        if f >= n {
            continue;
        }
        let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
        let (u, w) = ([b.x - a.x, b.y - a.y, b.z - a.z], [c.x - a.x, c.y - a.y, c.z - a.z]);
        let x = [u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]].map(|v| 0.5 * v);
        let area = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        for i in 0..3 {
            shown[f][i] += x[i];
        }
        size[f] += area;
        if area > 0. && largest[f].is_none_or(|(at, _, _)| area > at) {
            largest[f] = Some((area, [(a.x + b.x + c.x) / 3., (a.y + b.y + c.y) / 3., (a.z + b.z + c.z) / 3.], x.map(|v| v / area)));
        }
    }
    // the display mesh's way: 1 where its triangles wind round the outward normal
    let mut planes: Vec<usize> = (0..n)
        .filter(|&f| matches!(kernel::face_surface_kind(body, f), K::Analytic(kernel::FaceSurface::Plane { .. })) && largest[f].is_some())
        .collect();
    planes.sort_by(|&a, &b| size[b].total_cmp(&size[a]));
    let mut way = None;
    'faces: for f in planes.into_iter().take(3) {
        let Some((_, p, m)) = largest[f] else { continue };
        let at = |s: f64| body.classify_point(Vec3::new(p[0] + s * m[0], p[1] + s * m[1], p[2] + s * m[2])).ok();
        // farther steps where a nearer one is still within the body's tolerance (an imported body's can be wide)
        for step in [1e-3, 1e-2, 1e-1, 0.5] {
            match (at(step), at(-step)) {
                (Some(C::Outside), Some(C::Inside)) => {
                    way = Some(1.);
                    break 'faces;
                }
                (Some(C::Inside), Some(C::Outside)) => {
                    way = Some(-1.);
                    break 'faces;
                }
                (Some(C::OnBoundary), _) | (_, Some(C::OnBoundary)) => continue,
                _ => break,
            }
        }
    }
    let Some(way) = way else { return vec![None; n] };
    (0..n)
        .map(|f| {
            let v = loop_area(body, f)?;
            let along = v[0] * shown[f][0] + v[1] * shown[f][1] + v[2] * shown[f][2];
            let (lv, ls) = ((v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt(), (shown[f].iter().map(|x| x * x).sum::<f64>()).sqrt());
            if lv <= 1e-9 * size[f].max(f64::MIN_POSITIVE) {
                return Some(v);                                    // nothing to orient: a closed face pushes with nothing
            }
            // the two must point the same way or opposite ways; a display vector too small to tell gives none
            if along.abs() < 0.5 * lv * ls {
                return None;
            }
            let sign = way * along.signum();
            Some(v.map(|x| sign * x))
        })
        .collect()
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
    /// On a face whose surface is analytic (plane, cylinder, cone, sphere, torus): the number of its boundary
    /// edges that are B-spline curves (`EdgeCurveKind::Spline`), whose trim [`exact_measure`] cannot hold in
    /// closed form. Left out when 0 (a face with no such edge, and every B-spline surface), so that such a
    /// face's entry is unchanged.
    #[serde(skip_serializing_if = "is_zero")]
    pub spline_edges: usize,
}

fn is_zero(n: &usize) -> bool {
    *n == 0
}

/// The distinct boundary edges of face `face` that are B-spline curves, when its surface is analytic; else 0.
pub fn spline_edges(body: &Body, face: usize) -> usize {
    use kernel::{EdgeCurveKind, FaceSurfaceKind as K};
    if !matches!(kernel::face_surface_kind(body, face), K::Analytic(_)) {
        return 0;
    }
    let Some(loops) = body.topology().face_edge_loops(face) else { return 0 };
    let mut edges: Vec<u32> = loops.iter().flatten().map(|&(e, _)| e).collect();
    edges.sort_unstable();
    edges.dedup();
    edges.into_iter().filter(|&e| body.edge_curve(e as usize).is_some_and(|c| matches!(c.kind(), EdgeCurveKind::Spline))).count()
}

/// The message of a condition's face that resolves to no face of the model.
pub const UNRESOLVED_FACE: &str = "CAD boundary reference does not resolve to one face";

/// `CAD_REF_UNRESOLVED` naming every condition (by its ID, in document order) whose faces include one that resolves to
/// no face of the model (`named` is false for it), with those faces in the condition's order: `params.conditions`,
/// `[{id, faces}]` (cad_document_v16.md section 9). Nothing when every face resolves. A face that a feature split into
/// several still resolves (a group's reference names every face of it).
pub fn unresolved_conditions(conditions: &[super::document::Condition], named: &dyn Fn(&str) -> bool) -> Result<(), Error> {
    let found: Vec<serde_json::Value> = conditions
        .iter()
        .filter_map(|c| {
            let faces: Vec<&String> = c.faces.iter().filter(|f| !named(f.as_str())).collect();
            (!faces.is_empty()).then(|| json!({"id": c.id, "faces": faces}))
        })
        .collect();
    if found.is_empty() {
        return Ok(());
    }
    Err(Error::coded("CAD_REF_UNRESOLVED", UNRESOLVED_FACE).with_params(json!({"conditions": found})))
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
    all: &[super::document::Condition],
) -> Result<(Vec<Vec<ModelFace>>, Vec<String>), Error> {
    let refs = references(bodies, owners);
    let mut resolved = HashSet::new();
    let mut tables = Vec::with_capacity(bodies.len());
    let measured = bodies_measures(bodies);
    for (((_, solid), refs), measures) in bodies.iter().zip(refs).zip(measured) {
        let mut table = Vec::with_capacity(solid.sources.len());
        let measures = measures?;
        for (index, ((sources, reference), (area_mm2, centroid_mm))) in solid.sources.iter().zip(refs).zip(measures).enumerate() {
            if reference.is_some() {
                resolved.insert(sources[0].clone());
            }
            table.push(ModelFace {
                index,
                reference,
                sources: sources.clone(),
                area_mm2,
                centroid_mm,
                kelvin: None,
                surface: surface(&solid.body, index),
                spline_edges: spline_edges(&solid.body, index),
            });
        }
        tables.push(table);
    }
    // every condition's faces, of every kind, at once and before anything is sampled
    let references: HashSet<&str> = tables.iter().flatten().filter_map(|f| f.reference.as_deref()).collect();
    unresolved_conditions(all, &|f| references.contains(f))?;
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
                Error::coded("CAD_REF_UNRESOLVED", UNRESOLVED_FACE)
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

#[cfg(test)]
mod vector_area_tests {
    use super::outward_areas;
    use kernel::api::record::Vec3;
    use solidcraft_kernel as kernel;

    /// A box's faces push outward with their areas, and add up to nothing (cad_document_v16.md section 16).
    #[test]
    fn a_box_s_faces_push_outward_with_their_areas() {
        let (low, high) = ([1., -2., 0.5], [4., 3., 7.5]);
        let body = kernel::box_solid(Vec3::new(low[0], low[1], low[2]), Vec3::new(high[0], high[1], high[2])).expect("a box");
        let areas = outward_areas(&body);
        let size = [high[0] - low[0], high[1] - low[1], high[2] - low[2]];
        let mut total = [0.; 3];
        let mut seen = [[false; 2]; 3];
        for face in 0..body.face_count() {
            let v = areas[face].expect("straight edges, and a way");
            // one axis only, with the area of the two other sides, pointing away from the box's middle
            let axis = (0..3).max_by(|&a, &b| v[a].abs().total_cmp(&v[b].abs())).unwrap();
            let area = size[(axis + 1) % 3] * size[(axis + 2) % 3];
            assert!((v[axis].abs() - area).abs() < 1e-12 * area, "{v:?}");
            assert!((0..3).filter(|&i| i != axis).all(|i| v[i].abs() < 1e-12 * area), "{v:?}");
            seen[axis][(v[axis] > 0.) as usize] = true;
            for i in 0..3 {
                total[i] += v[i];
            }
        }
        assert!(seen.iter().flatten().all(|&s| s), "every side once each way");
        assert!(total.iter().all(|t| t.abs() < 1e-12), "{total:?}");
    }
}
