// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! Translate native extrusion history into document-owned face sources and references.
//!
//! A face's `sources` are the document-level origins that SolidCore's extrusion history
//! reports for it: `<extrude>/cap/start`, `<extrude>/cap/end`, `<sketch>/line/<line>` for a
//! side swept by a whole sketch line and `<sketch>/line/<line>/<child>` for one half of a
//! split side. A reference is derived from a face's sources, never from its kernel index.
use super::{Error, FixedTemperature, document::check};
use kernel::{
    BoolOp, Body,
    api::record::{Region2, Seg2, Vec2},
    history::{Change, FaceOrigin},
};
use serde::Serialize;
use serde_json::json;
use solidcraft_kernel as kernel;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

pub struct SketchLine {
    pub id: String,
    pub a: Vec2,
    pub b: Vec2,
}

#[derive(Serialize)]
pub struct BoundaryFace {
    pub index: usize,
    pub reference: Option<String>,
    pub sources: Vec<String>,
    pub area_mm2: f64,
    pub centroid_mm: [f64; 3],
    pub kelvin: Option<f64>,
}

pub struct Naming<'a> {
    pub body: &'a str,
    pub feature: &'a str,
    pub sketch: &'a str,
}

impl Naming<'_> {
    fn prefix(&self) -> String {
        format!("{}/{}/{}", self.body, self.feature, self.sketch)
    }

    fn cap(&self, end: bool) -> String {
        format!("{}/cap/{}", self.feature, if end { "end" } else { "start" })
    }

    /// The face reference that one source names (contract section 5 grammar).
    fn reference(&self, source: &str) -> Option<String> {
        let parts: Vec<_> = source.split('/').collect();
        match parts.as_slice() {
            [f, "cap", end @ ("start" | "end")] if *f == self.feature => {
                Some(format!("{}/{end}", self.prefix()))
            }
            [s, "line", line] if *s == self.sketch => Some(format!("{}/side/{line}", self.prefix())),
            [s, "line", _, child] if *s == self.sketch => {
                Some(format!("{}/side/{child}", self.prefix()))
            }
            _ => None,
        }
    }
}

/// Name the oriented segments passed to the kernel. Child 0 always starts at the
/// authored line's start point, even when the solved outer wire runs backwards.
pub fn extrusion_profile(
    region: &Region2,
    lines: &[SketchLine],
    splits: &HashMap<String, [String; 2]>,
    sketch: &str,
) -> Result<(Region2, Vec<Option<String>>), Error> {
    let near = |a: Vec2, b: Vec2| {
        (a.x - b.x).hypot(a.y - b.y)
            <= 1e-9 + 32. * f64::EPSILON * a.x.hypot(a.y).max(b.x.hypot(b.y))
    };
    let mut result = region.clone();
    result.outer.segs.clear();
    let mut sources = Vec::new();
    let mut applied = 0;
    for seg in &region.outer.segs {
        let Seg2::Line { a, b } = *seg else {
            return Err(Error::coded(
                "CAD_SKETCH_PROFILE",
                "Expected a straight profile edge",
            ));
        };
        let mut matches = lines
            .iter()
            .filter(|l| (near(l.a, a) && near(l.b, b)) || (near(l.a, b) && near(l.b, a)));
        let line = matches.next().filter(|_| matches.next().is_none());
        if let Some((l, ids)) = line.and_then(|l| splits.get(&l.id).map(|ids| (l, ids))) {
            let m = Vec2::new((a.x + b.x) * 0.5, (a.y + b.y) * 0.5);
            result
                .outer
                .segs
                .extend([Seg2::Line { a, b: m }, Seg2::Line { a: m, b }]);
            let first = usize::from(!near(l.a, a));
            let half = |k: usize| Some(format!("{sketch}/line/{}/{}", l.id, ids[k]));
            sources.extend([half(first), half(1 - first)]);
            applied += 1;
        } else {
            result.outer.segs.push(seg.clone());
            sources.push(line.map(|l| format!("{sketch}/line/{}", l.id)));
        }
    }
    check(
        applied == splits.len(),
        "CAD_REF_UNRESOLVED",
        "Split side does not resolve to one sketch line",
    )?;
    Ok((result, sources))
}

/// The face table, and the expected sources that do not name exactly one face of their own.
pub fn boundary_faces(
    body: &Body,
    naming: &Naming,
    sources: &[Option<String>],
    conditions: &[FixedTemperature],
) -> Result<(Vec<BoundaryFace>, Vec<String>), Error> {
    let history = body.history();
    let mut table = Vec::new();
    for f in body.faces(0.001).map_err(|e| e.to_string())? {
        let origins = history
            .and_then(|h| h.faces.get(f.index))
            .map(|f| f.origins.as_slice())
            .unwrap_or_default();
        let named: BTreeSet<String> = origins
            .iter()
            .filter_map(|o| match o {
                FaceOrigin::Cap { end } => Some(naming.cap(*end)),
                FaceOrigin::Profile { segment } => sources.get(*segment).cloned().flatten(),
                _ => None,
            })
            .collect();
        table.push(BoundaryFace {
            index: f.index,
            reference: None,
            sources: named.into_iter().collect(),
            area_mm2: f.area,
            centroid_mm: [f.centroid.x, f.centroid.y, f.centroid.z],
            kelvin: None,
        });
    }
    table.sort_unstable_by_key(|f| f.index);
    check(
        table.len() == body.face_count() && table.iter().enumerate().all(|(i, f)| f.index == i),
        "CAD_EXTRUDE",
        "Incomplete CAD face table",
    )?;
    let expected: BTreeSet<String> = [naming.cap(false), naming.cap(true)]
        .into_iter()
        .chain(sources.iter().flatten().cloned())
        .collect();
    let mut carriers: BTreeMap<String, usize> = expected.into_iter().map(|s| (s, 0)).collect();
    for f in &table {
        for s in &f.sources {
            *carriers.entry(s.clone()).or_default() += 1;
        }
    }
    // A face is named only by a source it alone carries and shares with no other source.
    let mut references = HashMap::new();
    for f in &table {
        if let [s] = f.sources.as_slice()
            && carriers[s] == 1
            && let Some(r) = naming.reference(s)
        {
            *references.entry(r).or_insert(0usize) += 1;
        }
    }
    let mut resolved = HashSet::new();
    for f in &mut table {
        if let [s] = f.sources.as_slice()
            && carriers[s] == 1
            && let Some(r) = naming.reference(s)
            && references[&r] == 1
        {
            resolved.insert(s.clone());
            f.reference = Some(r);
        }
    }
    let unresolved = carriers
        .into_keys()
        .filter(|s| !resolved.contains(s))
        .collect();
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
        let face = table
            .iter_mut()
            .find(|f| f.reference.as_ref() == Some(&c.face))
            .ok_or_else(|| {
                Error::coded(
                    "CAD_REF_UNRESOLVED",
                    "CAD boundary reference does not resolve to one face",
                )
            })?;
        face.kelvin = Some(c.kelvin);
    }
    Ok((table, unresolved))
}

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
    let failed = |e: String| refuse(code, "kernel", format!("The CAD kernel refused the operation: {e}"));
    let apart = || refuse(code, "apart", "The tool does not meet the body.");
    if matches!(op, BoolOp::Cut | BoolOp::Intersect)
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
    if op == BoolOp::Cut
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

/// Which feature made each sketch's faces, and which sketch each feature used.
#[derive(Default)]
pub struct Owners {
    pub sketch_of: HashMap<String, String>,
    pub feature_of: HashMap<String, String>,
}

impl Owners {
    /// The face reference (contract section 7) that `source` names on body `body`.
    pub fn reference(&self, source: &str, body: &str) -> Option<String> {
        let parts: Vec<&str> = source.split('/').collect();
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
            _ => None,
        }
    }
}

/// The surface kind of a face (contract section 7).
pub fn surface(body: &Body, face: usize) -> &'static str {
    use kernel::{FaceSurface as S, FaceSurfaceKind as K};
    match kernel::face_surface_kind(body, face) {
        K::Analytic(S::Plane { .. }) => "plane",
        K::Analytic(S::Cylinder { .. }) => "cylinder",
        K::Analytic(S::Cone { .. }) => "cone",
        K::Analytic(S::Sphere { .. }) => "sphere",
        K::Analytic(S::Torus { .. }) => "torus",
        _ => "other",
    }
}

/// The area and centroid of a face from its exact surface and trim, never from a tessellation
/// (a display tessellation is off by 1e-5 relative on curved faces).
pub fn exact_measure(body: &Body, face: usize) -> Result<(f64, [f64; 3]), Error> {
    let form = body
        .ops_body()
        .ok_or_else(|| Error::coded("CAD_WORKER", "The CAD kernel cannot measure this body's faces."))?;
    let (ops, order) = &*form;
    let c = ops
        .face_centroid(order, face, 1e-12)
        .map_err(|e| Error::coded("CAD_WORKER", format!("The CAD kernel cannot measure a face: {e}")))?;
    Ok((c.area, c.centroid))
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
    let mut carriers: BTreeMap<String, usize> = created.iter().map(|s| (s.clone(), 0)).collect();
    for (_, solid) in bodies {
        for face in &solid.sources {
            for s in face {
                *carriers.entry(s.clone()).or_default() += 1;
            }
        }
    }
    let mut resolved = HashSet::new();
    let mut tables = Vec::with_capacity(bodies.len());
    for (id, solid) in bodies {
        let mut table = Vec::with_capacity(solid.sources.len());
        for (index, sources) in solid.sources.iter().enumerate() {
            let reference = match sources.as_slice() {
                [s] if carriers[s] == 1 => owners.reference(s, id),
                _ => None,
            };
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
    }
    let unresolved = carriers
        .into_keys()
        .filter(|s| !resolved.contains(s))
        .collect();
    Ok((tables, unresolved))
}

/// The first reason of contract section 10 that keeps a model out of the meshing class:
/// `bodies` (more than one), `curved` (a face that is not planar), `inner_loop` (a face with a
/// hole in it).
pub fn mesh_reason(bodies: &[&Body]) -> Option<&'static str> {
    if bodies.len() != 1 {
        return Some("bodies");
    }
    let body = bodies[0];
    if (0..body.face_count()).any(|i| surface(body, i) != "plane") {
        return Some("curved");
    }
    let topo = body.topology();
    if (0..body.face_count()).any(|i| topo.face_edge_loops(i).is_none_or(|l| l.len() != 1)) {
        return Some("inner_loop");
    }
    None
}
