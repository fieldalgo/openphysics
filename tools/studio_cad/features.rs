// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! The feature steps of a replay (contract version 5, sections 6, 7 and 10): extrusions with the
//! `new`, `join`, `cut` and `intersect` operations, revolves, holes and booleans, the bodies they
//! make, change and consume, the face sources of every body, and the reply.
//!
//! The model is built while the command loop runs, so that a later sketch can lie on a face of
//! it. Each body keeps the document sources of its faces from the kernel's exact history
//! (faces.rs); references are derived from those sources only.
use super::{Error, FixedTemperature, PROTOCOL, blend, defeature, faces, length, plc, register, require, step, sweeps};
use crate::document::{BooleanOperation, Command, Edge, FileEntry, HoleDepth, Operation, Unresolved, check};
use crate::planes::{self, FaceLookup, FaceRole, FeatureFrame, Frames};
use crate::sketch::{self, Curve, Entry, Sketches};
use faces::{Owners, Solid, refuse};
use kernel::BoolOp;
use kernel::api::{
    OpKind,
    record::{Loop2, Plane, Region2, Seg2, Vec2, Vec3},
};
use serde_json::{Value, json};
use solidcraft_kernel as kernel;
use std::collections::{BTreeSet, HashMap, HashSet};

/// The kernel's measure of a body, by which it is shown and meshed. `import` is the body's ID when an
/// import made it: one the kernel cannot measure is then refused as the import (`unmeasured`), since its
/// size is the file's; a part measured in kilometres or in nanometres usually has a wrong unit.
pub fn measured(body: &kernel::Body, import: Option<&str>) -> Result<kernel::BodyMeasure, Error> {
    let why = match kernel::measure(body) {
        Ok(m) if m.measured_by == "smlib" && m.volume > 0. => return Ok(m),
        Ok(_) => "SolidCore mass properties unavailable".to_string(),
        Err(e) => e.to_string(),
    };
    Err(match import {
        Some(id) => Error::coded("CAD_IMPORT", format!("The imported solid cannot be measured, so its size may be out of range: {why}"))
            .with_params(json!({"reason": "unmeasured", "body": id, "message": why})),
        None => Error::coded("CAD_EXTRUDE", why),
    })
}

/// The model the command loop builds.
#[derive(Default)]
pub struct Features {
    /// The bodies that are made and not consumed, in the order they were made.
    bodies: Vec<(String, Solid)>,
    /// Which feature made each sketch's faces, which sketch each feature used, and its kind.
    owners: Owners,
    kinds: HashMap<String, &'static str>,
    /// Every source a feature's own solid gave a face.
    created: BTreeSet<String>,
    /// The frames of the features replayed so far, for planes on their faces (planes.rs).
    pub frames: Frames,
    /// Every `split_side` of the document: sketch line → its two children. A split is applied
    /// when its line's extrusion replays; the `split_side` command itself comes later.
    splits: HashMap<String, [String; 2]>,
    /// The body each import made, with what the model reply says of it (version 7 section 10).
    imports: HashMap<String, Value>,
    /// The solids imported so far, for a document that imports one of them again.
    imported: step::Reads,
    /// A closed solid handed to the `repair` that follows its import for its tolerance tests alone
    /// (version 16 section 4.4): its body → the import's command index and its `invalid` refusal's params.
    deferred: HashMap<String, (usize, Value)>,
    /// What each `repair` on a body did, in command order (version 16 section 5.1), for its reply entry.
    repairs: HashMap<String, Vec<Value>>,
    /// The tests each body imported with `accept` was accepted on (v16 section 4.9), by body.
    accepted: HashMap<String, Value>,
    /// What each `defeature` on a body found and removed, in command order (version 16 section 5.2).
    defeatures: HashMap<String, Vec<Value>>,
    /// Each region body (version 16 section 6) with the bodies it was cut from: an enclosure's `around`
    /// when it subtracts them, a cavity's `from`. Their shared faces come from one kernel operation.
    regions: HashMap<String, Vec<String>>,
    /// Per region body, the region and the bodies of its `regions` entry as they were made: the
    /// contacts between them come from the construction while none has changed since (the same
    /// kernel record; `plc::meeting`).
    region_records: HashMap<String, (kernel::Body, Vec<kernel::Body>)>,
    /// Per body whose last change was a `boolean` cut, the body as that cut made it, and the bodies left standing whose
    /// kernel record was then the record of one of its tools, value for value (a part in the hole its own copy cut): the
    /// hole's faces are theirs, as a region's are ([`plc::stands_in_its_cut`]), while none has changed since. The bodies
    /// share what the model holds, so nothing is held twice; an entry goes as soon as one of them changes.
    cut_records: HashMap<String, (kernel::Body, Vec<(String, kernel::Body)>)>,
    /// What a pattern repeats of each extrusion, revolve or hole, with its body (version 8
    /// section 4).
    repeats: HashMap<String, (String, Repeat)>,
    /// The sources of the faces a draft tilted (they give no direction, version 8 section 3).
    drafted: HashSet<String>,
    /// For a replay for meshing, the time estimate F's limit (version 9 section 7: 400); `None`
    /// otherwise, when nothing is counted or refused.
    pub time_limit: Option<u64>,
    /// The key of the state after each command of a part document (`document::read_keyed`): what
    /// the defeature's result cache is keyed by (defeature.rs). Empty: nothing is cached.
    pub step_keys: Vec<String>,
    /// F so far: the analytic curved faces (cylinders, cones, spheres, tori) of every tool that a
    /// hole or a pattern copy cuts or joins, counted before its boolean ([`Features::charge`]),
    /// each times `multiplier`, after `base`.
    estimate: u64,
    /// The number of times each counted face is placed: 1 in a part document; in an assembly the
    /// number of instances of the part definition being replayed (version 13 section 9).
    pub multiplier: u64,
    /// The F the part definitions replayed before this one counted (version 13 section 9).
    pub base: u64,
}

/// A replayed part definition (version 13 section 9).
pub struct Part {
    pub bodies: Vec<(String, Solid)>,
    pub tables: Vec<Vec<faces::ModelFace>>,
    pub unresolved_sources: Vec<String>,
    pub imports: HashMap<String, Value>,
    pub repairs: HashMap<String, Vec<Value>>,
    pub accepted: HashMap<String, Value>,
    pub defeatures: HashMap<String, Vec<Value>>,
}

/// The time estimate's limit on F before meshing (version 9 section 7, "Time before meshing").
pub const TIME_LIMIT: u64 = 400;

/// Why a face gives no direction (version 8 section 3).
pub enum NoDirection {
    /// The reference names no face of the model.
    Unresolved,
    /// The face has no direction or axis in this version (`CAD_PLANE_FACE`).
    None,
}

/// What a pattern repeats of a feature (version 8 section 4).
#[derive(Clone)]
pub enum Repeat {
    /// An extrusion's or revolve's tools, and the operation it applies them with.
    Tools { op: Option<BoolOp>, tools: Vec<Solid> },
    /// A hole: its tools are built again at each copy, so that a through hole goes through the
    /// body there.
    Hole { plane: Plane, radius: f64, points: Vec<(String, Vec2)>, floor: Option<f64> },
}

/// Where a pattern puts a copy (version 8 section 4): turned by `angle` radians about the axis
/// through `origin` along `axis` (right-handed), then moved by `translate`; or mirrored in the
/// plane through `point` with unit normal `normal`.
#[derive(Clone, Copy, Debug)]
pub enum Placement {
    Rigid { translate: Vec3, origin: Vec3, axis: Vec3, angle: f64 },
    Mirror { point: Vec3, normal: Vec3 },
}

impl Placement {
    fn vector(&self, v: Vec3) -> Vec3 {
        match *self {
            Placement::Rigid { axis, angle, .. } => {
                let len = (axis.x * axis.x + axis.y * axis.y + axis.z * axis.z).sqrt();
                if angle == 0. || len == 0. {
                    return v;
                }
                let k = Vec3::new(axis.x / len, axis.y / len, axis.z / len);
                let (c, s) = (angle.cos(), angle.sin());
                let kv = k.x * v.x + k.y * v.y + k.z * v.z;
                let cross = Vec3::new(k.y * v.z - k.z * v.y, k.z * v.x - k.x * v.z, k.x * v.y - k.y * v.x);
                Vec3::new(
                    v.x * c + cross.x * s + k.x * kv * (1. - c),
                    v.y * c + cross.y * s + k.y * kv * (1. - c),
                    v.z * c + cross.z * s + k.z * kv * (1. - c),
                )
            }
            Placement::Mirror { normal: n, .. } => {
                let d = 2. * (n.x * v.x + n.y * v.y + n.z * v.z);
                Vec3::new(v.x - d * n.x, v.y - d * n.y, v.z - d * n.z)
            }
        }
    }
    fn point(&self, p: Vec3) -> Vec3 {
        match *self {
            Placement::Rigid { translate, origin, .. } => {
                let r = self.vector(Vec3::new(p.x - origin.x, p.y - origin.y, p.z - origin.z));
                Vec3::new(origin.x + r.x + translate.x, origin.y + r.y + translate.y, origin.z + r.z + translate.z)
            }
            Placement::Mirror { point, .. } => {
                let r = self.vector(Vec3::new(p.x - point.x, p.y - point.y, p.z - point.z));
                Vec3::new(point.x + r.x, point.y + r.y, point.z + r.z)
            }
        }
    }
    /// The body placed: the kernel's rigid move, or a mirror as a matrix (row vectors, the
    /// translation in the last row).
    fn body(&self, body: &kernel::Body) -> Result<kernel::Body, kernel::KernelError> {
        match *self {
            Placement::Rigid { translate, origin, axis, angle } => kernel::transform(body, translate, origin, axis, angle),
            Placement::Mirror { point, normal: n } => {
                let r = |a: f64, b: f64| if a == b { 1. } else { 0. };
                let m = |i: usize, j: usize| {
                    let nv = [n.x, n.y, n.z];
                    r(i as f64, j as f64) - 2. * nv[i] * nv[j]
                };
                let d = 2. * (n.x * point.x + n.y * point.y + n.z * point.z);
                let matrix = [
                    [m(0, 0), m(0, 1), m(0, 2), 0.],
                    [m(1, 0), m(1, 1), m(1, 2), 0.],
                    [m(2, 0), m(2, 1), m(2, 2), 0.],
                    [d * n.x, d * n.y, d * n.z, 1.],
                ];
                kernel::place_matrix(body, matrix)
            }
        }
    }
}

/// A fillet or a chamfer (version 7 section 7).
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Blend {
    Fillet,
    Chamfer,
}

/// A refusal of a feature at its command path, unless it names a more precise one.
fn at(path: &str, error: Error) -> Error {
    Error {
        path: error.path.or_else(|| Some(path.into())),
        ..error
    }
}

fn source_kind(curve: Curve) -> &'static str {
    match curve {
        Curve::Line { .. } => "line",
        Curve::Arc { .. } => "arc",
        Curve::Circle { .. } => "circle",
    }
}

fn near(a: Vec2, b: Vec2) -> bool {
    (a.x - b.x).hypot(a.y - b.y) <= 1e-9 + 32. * f64::EPSILON * a.x.hypot(a.y).max(b.x.hypot(b.y))
}

/// The tools of a hole on `plane`: one cylinder per point from the plane against its normal, to
/// `floor` or, through, past the far side of `body`'s box (contract version 5 section 6).
fn hole_tools(
    body: &kernel::Body,
    plane: &Plane,
    radius: f64,
    points: &[(String, Vec2)],
    floor: Option<f64>,
    id: &str,
) -> Result<Vec<Solid>, Error> {
    let reach = hole_reach(body, plane, floor)?;
    hole_tools_reaching(plane, radius, points, floor, id, reach)
}

/// How far a hole's tools reach from its plane against the normal: the floor depth, or, through,
/// past the far side of the body's box.
fn hole_reach(body: &kernel::Body, plane: &Plane, floor: Option<f64>) -> Result<f64, Error> {
    Ok(match floor {
        Some(d) => d,
        None => {
            let b = body.exact_bounds().map_err(|e| e.to_string())?;
            let n = planes::normal(plane);
            let o = plane.origin;
            let mut lowest = f64::INFINITY;
            for x in [b.min.x, b.max.x] {
                for y in [b.min.y, b.max.y] {
                    for z in [b.min.z, b.max.z] {
                        lowest = lowest.min((x - o.x) * n.x + (y - o.y) * n.y + (z - o.z) * n.z);
                    }
                }
            }
            let size = (b.max.x - b.min.x).hypot(b.max.y - b.min.y).hypot(b.max.z - b.min.z);
            (-lowest).max(0.) + 0.01 * size.max(1.)
        }
    })
}

/// The tools of a hole reaching `reach` from its plane.
fn hole_tools_reaching(
    plane: &Plane,
    radius: f64,
    points: &[(String, Vec2)],
    floor: Option<f64>,
    id: &str,
    reach: f64,
) -> Result<Vec<Solid>, Error> {
    let mut tools = Vec::with_capacity(points.len());
    for (point, centre) in points {
        let region = Region2 {
            outer: Loop2::circle(*centre, radius),
            holes: Vec::new(),
        };
        let bodies = kernel::extrude(plane, std::slice::from_ref(&region), -reach, 0.)
            .map_err(|e| refuse("CAD_HOLE", "kernel", format!("The CAD kernel refused the hole: {e}")))?;
        let body = faces::one_piece(bodies, "CAD_HOLE")?;
        let cap = |end: bool| (!end && floor.is_some()).then(|| format!("{id}/floor/{point}"));
        let wall = |_: usize| Some(format!("{id}/wall/{point}"));
        tools.push(faces::swept(body, &cap, &wall)?);
    }
    Ok(tools)
}

/// The kernel face that a refusal names ("at face <n>"), if any.
fn named_face(message: &str) -> Option<usize> {
    let rest = &message[message.find("at face ")? + 8..];
    rest.split(|c: char| !c.is_ascii_digit()).next()?.parse().ok()
}

/// Whether two bodies are one kernel record: a feature that changes a body makes it a new one.
fn same_record(a: &kernel::Body, b: &kernel::Body) -> bool {
    std::ptr::eq(a.record(), b.record())
}

impl Features {
    /// Adds the analytic curved faces of `tools` (a hole's, or a pattern's copies of its features)
    /// to the time estimate F, and in a replay for meshing refuses the model before their boolean
    /// once F passes the limit: `CAD_MESH_LIMIT` with `{"reason": "time", "estimate", "limit"}`
    /// (version 9 section 7), where the replay would otherwise run into the worker's timeout.
    /// Free-form faces are not counted.
    fn charge(&mut self, tools: &[Solid]) -> Result<(), Error> {
        use kernel::{FaceSurface as S, FaceSurfaceKind as K};
        let curved = tools
            .iter()
            .flat_map(|t| (0..t.body.face_count()).map(move |f| kernel::face_surface_kind(&t.body, f)))
            .filter(|k| matches!(k, K::Analytic(S::Cylinder { .. } | S::Cone { .. } | S::Sphere { .. } | S::Torus { .. })))
            .count() as u64;
        self.estimate += curved * self.multiplier;
        let Some(limit) = self.time_limit else { return Ok(()) };
        let total = self.base + self.estimate;
        if total > limit {
            return Err(Error::coded("CAD_MESH_LIMIT", "The model has too many curved faces of holes and patterns to mesh in time.")
                .with_params(json!({"reason": "time", "estimate": total, "limit": limit})));
        }
        Ok(())
    }

    /// The model of a document, knowing its side splits before any feature replays.
    pub fn new(commands: &[Command]) -> Self {
        let splits = commands
            .iter()
            .filter_map(|c| match c {
                Command::SplitSide { line, children, .. } => Some((line.clone(), children.clone())),
                _ => None,
            })
            .collect();
        Features {
            splits,
            imported: step::Reads::new(commands),
            multiplier: 1,
            ..Features::default()
        }
    }

    /// F counted by this replay (times `multiplier`, without `base`).
    pub fn estimate(&self) -> u64 {
        self.estimate
    }

    /// The bodies of a part definition with their face tables (no condition assigned) and the
    /// sources that name no face (version 13 section 9: one replay per part definition).
    pub fn part(self) -> Result<Part, Error> {
        let bodies: Vec<(&str, &Solid)> = self.bodies.iter().map(|(b, s)| (b.as_str(), s)).collect();
        let (tables, unresolved_sources) = faces::model_faces(&bodies, &self.created, &self.owners, &[])?;
        Ok(Part { bodies: self.bodies, tables, unresolved_sources, imports: self.imports, repairs: self.repairs, accepted: self.accepted, defeatures: self.defeatures })
    }

    /// Whether any feature has made a body.
    pub fn has_solid(&self) -> bool {
        !self.bodies.is_empty()
    }

    /// The bodies with each face's reference (`None` for a face without one), for the STEP export
    /// (version 7 section 9).
    pub fn export_bodies(&self) -> Vec<(&str, &kernel::Body, Vec<Option<String>>)> {
        let bodies: Vec<(&str, &Solid)> = self.bodies.iter().map(|(b, s)| (b.as_str(), s)).collect();
        let refs = faces::references(&bodies, &self.owners);
        bodies.iter().zip(refs).map(|((id, solid), r)| (*id, &solid.body, r)).collect()
    }

    /// The solid of body `id`, for the features of other modules (repair.rs, region.rs).
    pub fn solid(&self, id: &str) -> Option<&Solid> {
        self.body(id)
    }

    /// The import's deferred `invalid` refusal of body `id`, at the import's path, when its import handed
    /// it to the `repair` that follows (version 16 section 4.4); taken once.
    pub fn take_deferred(&mut self, id: &str) -> Option<Error> {
        let (index, params) = self.deferred.remove(id)?;
        Some(at(&format!("/commands/{index}"), step::invalid_refusal(&params)))
    }

    /// A model holding body `id` as an import handed it over (version 16 section 4.4): `solid`, with the
    /// import's `invalid` params kept for the `repair` that follows, the import being command `index`.
    #[cfg(test)]
    pub fn handed_over(id: &str, solid: Solid, index: usize, params: Value) -> Self {
        let mut model = Features::default();
        model.bodies.push((id.to_string(), solid));
        model.deferred.insert(id.to_string(), (index, params));
        model
    }

    /// Body `id` replaced by `solid`, in its place (a feature that changes a body in place).
    pub fn replace_solid(&mut self, id: &str, solid: Solid) {
        if let Some(slot) = self.bodies.iter_mut().find(|(b, _)| b == id) {
            slot.1 = solid;
        }
    }

    /// A `repair` command `id` done on `body` (version 16 section 5.1): its kind for references, the
    /// sources it made (its patches), and what its reply entry says.
    pub fn record_repair(&mut self, id: String, body: &str, made: impl IntoIterator<Item = String>, reply: Value) {
        self.created.extend(made);
        self.owners.ops.insert(id.clone(), "repair");
        self.kinds.insert(id, "repair");
        self.repairs.entry(body.to_string()).or_default().push(reply);
    }

    /// The bodies made so far and not consumed, in the order they were made.
    pub fn body_ids(&self) -> Vec<String> {
        self.bodies.iter().map(|(b, _)| b.clone()).collect()
    }

    /// A region body `body` made by command `id` of kind `op` (version 16 section 6: `enclosure` or
    /// `cavity`), with its own sources, a source given to several faces counted as a group.
    pub fn add_region(&mut self, op: &'static str, id: String, body: String, solid: Solid, from: Vec<String>) {
        let then: Vec<kernel::Body> = from.iter().filter_map(|b| self.body(b).map(|s| s.body.clone())).collect();
        if then.len() == from.len() {
            self.region_records.insert(body.clone(), (solid.body.clone(), then));
        }
        self.regions.insert(body.clone(), from);
        let mut count: HashMap<String, usize> = HashMap::new();
        for s in solid.sources.iter().flatten() {
            *count.entry(s.clone()).or_default() += 1;
        }
        for (s, k) in count {
            if k > 1 {
                self.owners.groups.insert(s, k);
            }
        }
        self.created.extend(solid.sources.iter().flatten().cloned());
        self.owners.ops.insert(id.clone(), op);
        self.kinds.insert(id, op);
        self.bodies.push((body, solid));
    }

    /// Per body of `bodies`, the positions of the bodies it was made from as a region (`regions`),
    /// while the region and every one of them is the body it was then (the same kernel record: a later
    /// feature on any of them makes a new one); else empty.
    fn made_from_positions(&self, bodies: &[(&str, &Solid)]) -> Vec<Vec<usize>> {
        let same = same_record;
        bodies
            .iter()
            .map(|(id, solid)| {
                let (Some(from), Some((made, then))) = (self.regions.get(*id), self.region_records.get(*id)) else {
                    return Vec::new();
                };
                if !same(made, &solid.body) {
                    return Vec::new();
                }
                let at: Option<Vec<usize>> = from
                    .iter()
                    .zip(then)
                    .map(|(b, then)| bodies.iter().position(|(x, s)| x == b && same(then, &s.body)))
                    .collect();
                at.unwrap_or_default()
            })
            .collect()
    }

    /// Per body of `bodies`, the positions of the bodies it was cut with copies of ([`Features::cut_records`]).
    fn cut_from_positions(&self, bodies: &[(&str, &Solid)]) -> Vec<Vec<usize>> {
        bodies
            .iter()
            .map(|(id, solid)| match self.cut_records.get(*id) {
                Some((made, standing)) if same_record(made, &solid.body) => {
                    let at = |(b, then): &(String, kernel::Body)| bodies.iter().position(|(x, s)| x == b && same_record(then, &s.body));
                    standing.iter().filter_map(at).collect()
                }
                _ => Vec::new(),
            })
            .collect()
    }

    /// Forgets the cuts of [`Features::cut_records`] whose result, or a body that stands in it, is no longer as it was.
    pub fn forget_changed_cuts(&mut self) {
        if self.cut_records.is_empty() {
            return;
        }
        let bodies = &self.bodies;
        let now = |id: &String, then: &kernel::Body| bodies.iter().any(|(b, s)| b == id && same_record(then, &s.body));
        self.cut_records.retain(|id, (made, standing)| {
            now(id, made) && {
                standing.retain(|(b, then)| now(b, then));
                !standing.is_empty()
            }
        });
    }

    fn body(&self, id: &str) -> Option<&Solid> {
        self.bodies.iter().find(|(b, _)| b == id).map(|(_, s)| s)
    }

    /// Whether a face reference resolves in the model built so far, and what made it.
    pub fn lookup(&self, reference: &str) -> FaceLookup {
        let bodies: Vec<(&str, &Solid)> = self.bodies.iter().map(|(b, s)| (b.as_str(), s)).collect();
        for ((_, solid), refs) in bodies.iter().zip(faces::references(&bodies, &self.owners)) {
            let Some(index) = refs.iter().position(|r| r.as_deref() == Some(reference)) else {
                continue;
            };
            let source = &solid.sources[index][0];
            let parts: Vec<&str> = source.split('/').collect();
            if self.derived(source) {
                return FaceLookup::Derived;
            }
            let feature = match parts.as_slice() {
                [f, "cap" | "wall" | "floor" | "face" | "round" | "bevel", _] => f.to_string(),
                [s, ..] => match self.owners.feature_of.get(*s) {
                    Some(f) => f.clone(),
                    None => return FaceLookup::Unresolved,
                },
                [] => return FaceLookup::Unresolved,
            };
            let extrude = self.kinds.get(&feature) == Some(&"extrude");
            let capped = matches!(self.kinds.get(&feature), Some(&("sweep" | "loft")));
            let role = match parts.as_slice() {
                [_, "cap", "start"] if capped => FaceRole::CapStart,
                [_, "cap", "end"] if capped => FaceRole::CapEnd,
                [_, "cap", "start"] if extrude => FaceRole::ExtrudeStart,
                [_, "cap", "end"] if extrude => FaceRole::ExtrudeEnd,
                [_, "cap", "start"] => FaceRole::RevolveStart,
                [_, "cap", "end"] => FaceRole::RevolveEnd,
                [_, "floor", point] => FaceRole::HoleFloor {
                    point: point.to_string(),
                },
                [_, "line", line] if extrude => FaceRole::ExtrudeSide {
                    line: line.to_string(),
                    child: None,
                },
                [_, "line", line, child] => FaceRole::ExtrudeSide {
                    line: line.to_string(),
                    child: Some(child.to_string()),
                },
                _ => FaceRole::Other,
            };
            return FaceLookup::Resolved {
                planar: faces::surface(&solid.body, index) == "plane",
                feature,
                role,
            };
        }
        FaceLookup::Unresolved
    }

    /// A `split_side` command: a line of an extrusion already replayed, in two halves (the
    /// halves were made when that extrusion replayed).
    pub fn split_side(
        &mut self,
        ids: &mut HashSet<String>,
        sketches: &Sketches,
        line: String,
        children: [String; 2],
    ) -> Result<(), Error> {
        let extruded = self.owners.feature_of.iter().any(|(sketch, feature)| {
            self.kinds.get(feature) == Some(&"extrude")
                && sketches
                    .get(sketch)
                    .is_some_and(|e| matches!(e.solved.curve(&line), Some(Curve::Line { .. })))
        });
        require(extruded, "Select an original extruded side")?;
        for id in &children {
            register(ids, id)?;
        }
        Ok(())
    }

    /// The source of each segment of a profile, with every split line cut in two halves. Child 0
    /// is the half that touches the line's authored start point, whichever way the loop runs.
    fn split_profile(
        &self,
        entry: &Entry,
        regions: Vec<sketch::Region>,
    ) -> Result<Vec<(sketch::Region, Vec<String>)>, Error> {
        let sketch_id = &entry.input.id;
        let mut out = Vec::with_capacity(regions.len());
        let mut applied = 0;
        for r in regions {
            let mut loops = Vec::new();
            let mut names = Vec::new();
            for (lp, ids) in r.region.loops().zip(&r.sources) {
                let mut segs = Vec::new();
                for (seg, id) in lp.segs.iter().zip(ids) {
                    let curve = entry.solved.curve(id).ok_or("Missing profile curve")?;
                    match (seg, curve, self.splits.get(id)) {
                        (Seg2::Line { a, b }, Curve::Line { a: start, .. }, Some(children)) => {
                            let m = Vec2::new((a.x + b.x) * 0.5, (a.y + b.y) * 0.5);
                            segs.extend([Seg2::Line { a: *a, b: m }, Seg2::Line { a: m, b: *b }]);
                            let first = usize::from(!near(start, *a));
                            let half = |c: usize| format!("{sketch_id}/line/{id}/{}", children[c]);
                            names.extend([half(first), half(1 - first)]);
                            applied += 1;
                        }
                        _ => {
                            segs.push(seg.clone());
                            names.push(format!("{sketch_id}/{}/{id}", source_kind(curve)));
                        }
                    }
                }
                loops.push(Loop2 { segs });
            }
            let mut loops = loops.into_iter();
            let region = Region2 {
                outer: loops.next().unwrap_or_default(),
                holes: loops.collect(),
            };
            out.push((
                sketch::Region {
                    region,
                    sources: r.sources,
                    area: r.area,
                },
                names,
            ));
        }
        let wanted = self
            .splits
            .keys()
            .filter(|line| matches!(entry.solved.curve(line), Some(Curve::Line { .. })))
            .count();
        check(
            applied == wanted,
            "CAD_REF_UNRESOLVED",
            "Split side does not resolve to one sketch line",
        )?;
        Ok(out)
    }

    fn own(&mut self, feature: &str, sketch: &str, kind: &'static str, tools: &[Solid]) {
        self.owners.sketch_of.insert(feature.into(), sketch.into());
        if kind != "hole" {
            self.owners.feature_of.insert(sketch.into(), feature.into());
        }
        self.kinds.insert(feature.into(), kind);
        for t in tools {
            for f in &t.sources {
                self.created.extend(f.iter().cloned());
            }
        }
    }

    /// Put a feature's own solids into the model: a new body, or combined with `body`.
    fn place(&mut self, body: &str, operation: Operation, mut tools: Vec<Solid>) -> Result<(), Error> {
        let op = match operation {
            Operation::New => {
                let solid = match tools.len() {
                    1 if tools[0].body.material_region_count() == 1 => tools.remove(0),
                    0 => return Err(refuse("CAD_BOOLEAN", "empty", "The feature makes no solid.")),
                    _ => {
                        return Err(refuse(
                            "CAD_BOOLEAN",
                            "disconnected",
                            "The feature's result falls into several pieces; each body must be one solid.",
                        ));
                    }
                };
                self.bodies.push((body.to_string(), solid));
                return Ok(());
            }
            Operation::Join => BoolOp::Union,
            Operation::Cut => BoolOp::Cut,
            Operation::Intersect => BoolOp::Intersect,
        };
        self.apply(body, op, tools, "CAD_BOOLEAN")
    }

    /// Combine `body` with each of `tools` in turn; `body` stays kernel operand 0. Nothing in the
    /// model changes unless every step succeeds.
    fn apply(&mut self, body: &str, op: BoolOp, tools: Vec<Solid>, code: &'static str) -> Result<(), Error> {
        let slot = self.bodies.iter().position(|(b, _)| b == body).ok_or_else(|| {
            Error::coded("CAD_REF_UNRESOLVED", format!("Body {body} is not in the model"))
        })?;
        let mut solid = self.bodies[slot].1.clone();
        if op == BoolOp::Cut {
            // Cutting each tool in turn is cutting their union: one boolean, one check.
            solid = faces::cut_all(&solid, &tools, code)?;
        } else {
            for tool in &tools {
                solid = faces::combine(&solid, tool, op, code)?;
            }
        }
        self.bodies[slot].1 = solid;
        Ok(())
    }

    /// An `extrude` command (contract section 6).
    #[allow(clippy::too_many_arguments)]
    pub fn extrude(
        &mut self,
        ids: &mut HashSet<String>,
        sketches: &Sketches,
        index: usize,
        id: String,
        sketch: String,
        body: String,
        operation: Operation,
        depth: f64,
        flip: bool,
        scale: f64,
    ) -> Result<(), Error> {
        let path = format!("/commands/{index}");
        register(ids, &id)?;
        if operation == Operation::New {
            register(ids, &body)?;
        }
        let depth = length(depth, scale)?;
        let entry = sketches
            .get(&sketch)
            .ok_or("Expected an extrusion of a preceding sketch")?;
        check(
            kernel::which(OpKind::Extrude) == kernel::Which::Solidcore,
            "CAD_EXTRUDE",
            "SolidCore backend unavailable",
        )?;
        let regions = entry.profile(&path)?;
        let frame = sketch::extrude_frame(&entry.solved, &regions, entry.plane, depth, flip);
        let named = self.split_profile(entry, regions)?;
        let mut tools = Vec::with_capacity(named.len());
        for (region, names) in &named {
            let bodies =
                sketch::extrude_tool(std::slice::from_ref(region), &entry.plane, depth, flip)
                    .map_err(|e| at(&path, e))?;
            for body in bodies {
                check(body.validity().is_empty(), "CAD_EXTRUDE", "Invalid extrusion")?;
                // With `flip` the kernel's start cap lies at the depth: the document's `end`.
                let cap = |end: bool| {
                    Some(format!("{id}/cap/{}", if end != flip { "end" } else { "start" }))
                };
                let segment = |k: usize| names.get(k).cloned();
                tools.push(faces::swept(body, &cap, &segment).map_err(|e| at(&path, e))?);
            }
        }
        self.own(&id, &sketch, "extrude", &tools);
        self.remember(&id, &body, operation, &tools);
        self.place(&body, operation, tools).map_err(|e| at(&path, e))?;
        self.frames.0.insert(id, frame);
        Ok(())
    }

    /// The size (mm) the start and plane tests of a sweep are relative to: the largest extent of
    /// the model's bodies and of the given points, at least 1.
    fn model_size(&self, points: &[Vec3]) -> f64 {
        let mut size: f64 = 1.;
        for (_, s) in &self.bodies {
            size = size.max(s.body.size());
        }
        if let Some(first) = points.first() {
            let (mut lo, mut hi) = (*first, *first);
            for p in points {
                lo = Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
                hi = Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
            }
            size = size.max((hi.x - lo.x).hypot(hi.y - lo.y).hypot(hi.z - lo.z));
        }
        size
    }

    /// The faces of `tools` named by each source, counted: a source on several faces is a group
    /// (version 7 section 5) whose count the references check (version 9 section 5: a sweep wall
    /// is one face per path curve, a helix wall one per part of a turn, a loft wall may be split).
    fn group_faces(&mut self, tools: &[Solid]) {
        let mut count: HashMap<String, usize> = HashMap::new();
        for t in tools {
            for s in t.sources.iter().flatten() {
                *count.entry(s.clone()).or_default() += 1;
            }
        }
        for (s, n) in count {
            if n > 1 {
                self.owners.groups.insert(s, n);
            }
        }
    }

    /// The frames of the caps of a new sweep or loft (version 9 section 5): each cap's sketch
    /// plane and its outward normal, read from the built cap face.
    fn cap_frames(tools: &[Solid], id: &str, start: Option<&Plane>, end: Option<&Plane>) -> FeatureFrame {
        let normal_of = |name: &str| {
            tools.iter().find_map(|t| {
                let f = t.sources.iter().position(|s| s.iter().any(|x| x == name))?;
                match kernel::face_surface_kind(&t.body, f) {
                    kernel::FaceSurfaceKind::Analytic(kernel::FaceSurface::Plane { normal, .. }) => Some(normal.vec()),
                    _ => None,
                }
            })
        };
        let start = start.and_then(|p| Some((*p, normal_of(&format!("{id}/cap/start"))?)));
        let end = end.and_then(|p| Some((*p, normal_of(&format!("{id}/cap/end"))?)));
        FeatureFrame::Caps { start, end }
    }

    /// A `sweep` command (version 9 sections 3 to 6): every closed region of `sketch` moved along
    /// `path`, a path sketch or a helix; the checks of `sweeps` first, then the kernel's sweep of
    /// each region, named from its history.
    #[allow(clippy::too_many_arguments)]
    pub fn sweep(
        &mut self,
        ids: &mut HashSet<String>,
        sketches: &Sketches,
        index: usize,
        id: String,
        sketch: String,
        body: String,
        operation: Operation,
        path: sweeps::PathIn,
        scale: f64,
    ) -> Result<(), Error> {
        let here = format!("/commands/{index}");
        register(ids, &id)?;
        if operation == Operation::New {
            register(ids, &body)?;
        }
        let entry = sketches.get(&sketch).ok_or("Expected a sweep of a preceding sketch")?;
        let regions = entry.profile(&here)?;
        let named = self.split_profile(entry, regions)?;
        let region_refs: Vec<&Region2> = named.iter().map(|(r, _)| &r.region).collect();
        let outline = sweeps::boundary_points(&entry.plane, &region_refs);
        let kernel_error = |e: kernel::KernelError| {
            sweeps::sweep_refusal(&here, "kernel", &format!("The CAD kernel refused the sweep: {e}"), json!({ "message": e.to_string() }))
        };
        let mut bodies: Vec<(kernel::Body, &Vec<String>)> = Vec::with_capacity(named.len());
        match path {
            sweeps::PathIn::Sketch(path_sketch) => {
                let path_entry = sketches.get(&path_sketch).ok_or("Expected a sweep along a preceding sketch")?;
                let mut points = outline.clone();
                points.extend(path_entry.solved.points.iter().map(|(_, p)| planes::point(&path_entry.plane, *p)));
                let size = self.model_size(&points);
                let steps = sweeps::path_chain(path_entry, &entry.plane, size, &here)?;
                sweeps::check_start(&entry.plane, &steps, &here)?;
                sweeps::check_bends(&outline, &steps, scale, &here)?;
                let segs: Vec<kernel::PathSeg> = steps.iter().map(|s| s.seg).collect();
                for (region, names) in &named {
                    bodies.push((kernel::sweep(&entry.plane, &region.region, &segs).map_err(kernel_error)?, names));
                }
            }
            sweeps::PathIn::Helix { origin, axis, pitch, turns, left } => {
                let size = self.model_size(&outline);
                sweeps::check_helix(&entry.plane, &region_refs, origin, axis, pitch, turns, size, scale, &here)?;
                // The kernel's screw is right-handed about its axis: a left hand reverses the axis
                // and the pitch, so that it still rises along the written axis.
                let (k, p) = if left { (Vec3::new(-axis.x, -axis.y, -axis.z), -pitch) } else { (axis, pitch) };
                for (region, names) in &named {
                    bodies.push((kernel::sweep_helix(&entry.plane, &region.region, origin, k, p, turns).map_err(kernel_error)?, names));
                }
            }
        }
        let mut tools = Vec::with_capacity(bodies.len());
        for (made, names) in bodies {
            // What the path checks cannot see (an S-shaped path that comes back to itself) falls to
            // the result: pieces, or the kernel's validity check.
            if made.material_region_count() != 1 {
                return Err(sweeps::sweep_refusal(&here, "disconnected", "The sweep falls into several pieces.", json!({})));
            }
            let invalid = made.validity();
            if !invalid.is_empty() {
                return Err(sweeps::sweep_refusal(
                    &here,
                    "self_intersection",
                    "The swept solid meets itself.",
                    json!({ "message": invalid.join("; ") }),
                ));
            }
            let cap = |end: bool| Some(format!("{id}/cap/{}", if end { "end" } else { "start" }));
            let segment = |k: usize| names.get(k).map(|n| format!("{id}/{n}"));
            tools.push(faces::swept(made, &cap, &segment).map_err(|e| at(&here, e))?);
        }
        self.group_faces(&tools);
        let frame = Self::cap_frames(&tools, &id, Some(&entry.plane), None);
        self.own(&id, &sketch, "sweep", &tools);
        self.owners.ops.insert(id.clone(), "sweep");
        self.place(&body, operation, tools).map_err(|e| at(&here, e))?;
        self.frames.0.insert(id, frame);
        Ok(())
    }

    /// A `loft` command (version 9 sections 3 to 6): one solid skinned through `sections` in
    /// order, named from its history by the first section's curves.
    #[allow(clippy::too_many_arguments)]
    pub fn loft(
        &mut self,
        ids: &mut HashSet<String>,
        sketches: &Sketches,
        index: usize,
        id: String,
        body: String,
        operation: Operation,
        sections: Vec<String>,
    ) -> Result<(), Error> {
        let here = format!("/commands/{index}");
        register(ids, &id)?;
        if operation == Operation::New {
            register(ids, &body)?;
        }
        let mut made: Vec<sweeps::Section> = Vec::with_capacity(sections.len());
        for (j, sketch) in sections.iter().enumerate() {
            let entry = sketches.get(sketch).ok_or("Expected a loft through preceding sketches")?;
            let section_at = format!("{here}/sections/{j}");
            let refuse = |cause: &str, message: &str| {
                sweeps::loft_error(&section_at, "section", message, json!({ "sketch": sketch, "cause": cause }))
            };
            let regions = entry.profile(&here)?;
            let mut named = self.split_profile(entry, regions)?;
            let (region, names) = match named.len() {
                0 => return Err(refuse("none", "A loft section has no closed region.")),
                1 => named.remove(0),
                _ => return Err(refuse("several", "A loft section has more than one closed region.")),
            };
            if !region.region.holes.is_empty() {
                return Err(refuse("hole", "A loft section has a hole."));
            }
            made.push(sweeps::Section { plane: entry.plane, outline: region.region.outer.clone(), names });
        }
        if sweeps::turns_back(&made).is_some() {
            return Err(sweeps::loft_error(&here, "order", "The loft's sections do not follow one another.", json!({})));
        }
        let input: Vec<(Plane, kernel::api::record::Loop2)> = made.iter().map(|s| (s.plane, s.outline.clone())).collect();
        let solid = kernel::loft(&input).map_err(|e| {
            sweeps::loft_error(&here, "kernel", &format!("The CAD kernel refused the loft: {e}"), json!({ "message": e.to_string() }))
        })?;
        // Sections that do not follow one another give a solid with no positive volume.
        match kernel::measure(&solid) {
            Ok(m) if m.volume > 0. && m.volume.is_finite() => {}
            _ => {
                return Err(sweeps::loft_error(&here, "order", "The loft's sections do not follow one another.", json!({})));
            }
        }
        if solid.material_region_count() != 1 {
            return Err(sweeps::loft_error(&here, "disconnected", "The loft falls into several pieces.", json!({})));
        }
        let first: Vec<String> = made[0].names.iter().map(|n| format!("{id}/{n}")).collect();
        let cap = |end: bool| format!("{id}/cap/{}", if end { "end" } else { "start" });
        let tools = vec![faces::lofted(solid, &first, &cap).map_err(|e| at(&here, e))?];
        self.group_faces(&tools);
        let frame = Self::cap_frames(&tools, &id, Some(&made[0].plane), made.last().map(|s| &s.plane));
        self.own(&id, &sections[0], "loft", &tools);
        self.owners.ops.insert(id.clone(), "loft");
        self.place(&body, operation, tools).map_err(|e| at(&here, e))?;
        self.frames.0.insert(id, frame);
        Ok(())
    }

    /// A `revolve` command: the profile turned about an axis that it lies on one side of.
    #[allow(clippy::too_many_arguments)]
    pub fn revolve(
        &mut self,
        ids: &mut HashSet<String>,
        sketches: &Sketches,
        index: usize,
        id: String,
        sketch: String,
        body: String,
        operation: Operation,
        axis: String,
        angle: f64,
        flip: bool,
    ) -> Result<(), Error> {
        let path = format!("/commands/{index}");
        register(ids, &id)?;
        if operation == Operation::New {
            register(ids, &body)?;
        }
        let entry = sketches
            .get(&sketch)
            .ok_or("Expected a revolve of a preceding sketch")?;
        let bad = |reason: &str, message: &str| at(&path, refuse("CAD_REVOLVE", reason, message));
        let (origin, direction) = match axis.as_str() {
            "x" => (Vec2::new(0., 0.), Vec2::new(1., 0.)),
            "y" => (Vec2::new(0., 0.), Vec2::new(0., 1.)),
            line => match entry.solved.curves.iter().find(|(c, ..)| c == line) {
                Some((_, Curve::Line { a, b }, true)) => (*a, Vec2::new(b.x - a.x, b.y - a.y)),
                _ => {
                    return Err(bad(
                        "axis",
                        "The revolve axis must be x, y or a construction line of its sketch.",
                    ));
                }
            },
        };
        let regions = entry.profile(&path)?;
        // The profile lies on one side of the axis and may touch it.
        let len = direction.x.hypot(direction.y);
        let side =
            |p: Vec2| (direction.x * (p.y - origin.y) - direction.y * (p.x - origin.x)) / len;
        let mut points = Vec::new();
        for r in &regions {
            for lp in r.region.loops() {
                for seg in &lp.segs {
                    match *seg {
                        Seg2::Line { a, b } => points.extend([a, b]),
                        Seg2::Arc {
                            center,
                            radius,
                            start,
                            sweep,
                        } => points.extend((0..=64).map(|k| {
                            let t = start + sweep * k as f64 / 64.;
                            Vec2::new(center.x + radius * t.cos(), center.y + radius * t.sin())
                        })),
                        _ => {}
                    }
                }
            }
        }
        let size = points.iter().map(|p| p.x.hypot(p.y)).fold(1., f64::max);
        let tol = 1e-9 * size;
        let (lo, hi) = points
            .iter()
            .map(|p| side(*p))
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), s| {
                (lo.min(s), hi.max(s))
            });
        if !((lo >= -tol && hi > tol) || (hi <= tol && lo < -tol)) {
            return Err(bad(
                "crosses",
                "The revolve profile must lie on one side of its axis.",
            ));
        }
        let turn = angle.to_radians();
        // The kernel turns a partial revolve toward the sketch normal whatever the sign of the
        // axis direction it is given (SolidCraft build.rs, canonical_revolve_axis). The contract
        // turns counterclockwise about the axis directed as stored (right-handed; `flip`:
        // clockwise), which moves the profile along direction × radial: toward the normal when
        // the profile lies on the positive side of the axis. So the kernel gets the angle with
        // that side's sign, negated again for `flip`.
        let toward = direction;
        let signed = if (hi > tol) != flip { turn } else { -turn };
        let named = self.split_profile(entry, regions)?;
        let mut tools = Vec::with_capacity(named.len());
        for (region, names) in &named {
            let bodies = kernel::revolve(
                &entry.plane,
                std::slice::from_ref(&region.region),
                origin,
                toward,
                signed,
            )
            .map_err(|e| bad("kernel", &format!("The CAD kernel refused the revolve: {e}")))?;
            for body in bodies {
                check(body.validity().is_empty(), "CAD_REVOLVE", "Invalid revolve")?;
                let cap =
                    |end: bool| Some(format!("{id}/cap/{}", if end { "end" } else { "start" }));
                let segment = |k: usize| names.get(k).cloned();
                tools.push(faces::swept(body, &cap, &segment).map_err(|e| at(&path, e))?);
            }
        }
        // A point inside the first region: the mean of its outer loop's segment starts.
        let inside = named
            .first()
            .map(|(r, _)| {
                let segs = &r.region.outer.segs;
                let n = segs.len().max(1) as f64;
                let (x, y) = segs.iter().fold((0., 0.), |(x, y), s| match *s {
                    Seg2::Line { a, .. } => (x + a.x, y + a.y),
                    Seg2::Arc {
                        center,
                        radius,
                        start,
                        ..
                    } => (
                        x + center.x + radius * start.cos(),
                        y + center.y + radius * start.sin(),
                    ),
                    _ => (x, y),
                });
                Vec2::new(x / n, y / n)
            })
            .unwrap_or(origin);
        self.own(&id, &sketch, "revolve", &tools);
        self.remember(&id, &body, operation, &tools);
        self.place(&body, operation, tools).map_err(|e| at(&path, e))?;
        self.frames.0.insert(
            id,
            FeatureFrame::Revolve {
                plane: entry.plane,
                axis_point: origin,
                axis_direction: direction,
                signed_angle: if flip { -turn } else { turn },
                profile_point: inside,
            },
        );
        Ok(())
    }

    /// A `hole` command: one cylinder cut at each point of a points-only sketch, from the sketch
    /// plane against its normal, to a flat floor at `depth` or through the whole body.
    #[allow(clippy::too_many_arguments)]
    pub fn hole(
        &mut self,
        ids: &mut HashSet<String>,
        sketches: &Sketches,
        index: usize,
        id: String,
        sketch: String,
        body: String,
        diameter: f64,
        depth: HoleDepth,
        scale: f64,
    ) -> Result<(), Error> {
        let path = format!("/commands/{index}");
        register(ids, &id)?;
        let entry = sketches
            .get(&sketch)
            .ok_or("Expected a hole on a preceding sketch")?;
        if !entry.solved.points_only() || entry.solved.points.is_empty() {
            return Err(at(
                &path,
                refuse("CAD_HOLE", "sketch", "A hole needs a sketch of points only."),
            ));
        }
        entry.solved.require_usable(&path)?;
        let radius = length(diameter, scale)? / 2.;
        let target = self.body(&body).ok_or_else(|| {
            Error::new("CAD_REF_UNRESOLVED", format!("{path}/body"), "Unknown body")
        })?;
        let plane: Plane = entry.plane;
        let floor = match depth {
            HoleDepth::Length(d) => Some(length(d, scale)?),
            HoleDepth::Through(_) => None,
        };
        let points: Vec<(String, Vec2)> = entry.solved.points.iter().map(|(p, c)| (p.clone(), *c)).collect();
        let tools = hole_tools(&target.body, &plane, radius, &points, floor, &id).map_err(|e| at(&path, e))?;
        self.charge(&tools)?;
        self.repeats.insert(id.clone(), (body.clone(), Repeat::Hole { plane, radius, points, floor }));
        self.own(&id, &sketch, "hole", &tools);
        self.apply(&body, BoolOp::Cut, tools, "CAD_HOLE")
            .map_err(|e| at(&path, e))?;
        self.frames.0.insert(
            id,
            FeatureFrame::Hole {
                plane,
                depth: floor,
                centres: entry.solved.points.iter().cloned().collect(),
            },
        );
        Ok(())
    }

    /// An `import` command (version 7 section 4): the new body `body` from solid `item` at
    /// `occurrence` of file `file`, each face named by its STEP face; a STEP face read as several
    /// faces is one group. With `analytic` (version 16 section 4.1, `surfaces`) its revolved lines are read
    /// as the cylinders, cones and planes they are (analytic.rs).
    #[allow(clippy::too_many_arguments)]
    pub fn import(
        &mut self,
        ids: &mut HashSet<String>,
        files: &[FileEntry],
        index: usize,
        id: String,
        file: String,
        body: String,
        item: u64,
        occurrence: Vec<u64>,
        analytic: bool,
        open_ok: bool,
        accept: bool,
        unplaced: bool,
    ) -> Result<(), Error> {
        let path = format!("/commands/{index}");
        register(ids, &id)?;
        register(ids, &body)?;
        let entry = files
            .iter()
            .find(|f| f.id == file)
            .ok_or_else(|| Error::new("CAD_ID_UNKNOWN", format!("{path}/file"), "Unknown file"))?;
        let positions: Vec<usize> = occurrence.iter().map(|&p| p as usize).collect();
        // Stage 8b: an IGES file (its first line, as v16 section 3 decides) is read through its
        // STEP translation, its faces named by their IGES directory entries (iges.rs).
        let (imported, surfaces) = self
            .imported
            .import(&file, item, &positions, analytic, open_ok, accept, |solids| step::refused_once(&entry.text, item, &positions, analytic, open_ok, accept, || {
                if crate::iges::is_iges(&entry.text) {
                    crate::iges::import_with(&entry.text, item, &positions, analytic, open_ok, accept, solids)
                } else {
                    step::import_file(&entry.text, item, &positions, analytic, open_ok, accept, solids)
                }
            }))
            .map_err(|e| at(&path, e))?;
        // v16 section 4.2.3 (draft): the solid moved back by the inverse of the transform the file composes at its
        // occurrence, after the import's checks and repair, so the body is its product's own geometry
        let imported = if unplaced { unplace(imported, &path, &positions)? } else { imported };
        // v16 section 4.9: a solid that fails only the kernel's tests an import may accept, imported as read
        // under `accept`, with the tests it was accepted on
        if let Some(tests) = &imported.accepted {
            self.accepted.insert(body.clone(), tests.clone());
        }
        let sources: Vec<Vec<String>> = imported.face_origin.iter().map(|n| vec![format!("{id}/face/{n}")]).collect();
        let mut count: HashMap<&str, usize> = HashMap::new();
        for s in sources.iter().flatten() {
            *count.entry(s).or_default() += 1;
        }
        for (s, k) in count {
            if k > 1 {
                self.owners.groups.insert(s.to_string(), k);
            }
        }
        self.created.extend(sources.iter().flatten().cloned());
        self.kinds.insert(id, "import");
        let mut entry = json!({"file": file, "item": item, "occurrence": occurrence, "repaired": imported.repaired});
        if let Some(s) = surfaces {
            entry["surfaces"] = s;
        }
        self.imports.insert(body.clone(), entry);
        if let Some(params) = imported.deferred {
            self.deferred.insert(body.clone(), (index, params));
        }
        self.bodies.push((body, faces::Solid { body: imported.body, sources }));
        Ok(())
    }

    /// The faces of `body` that `reference` names (all of a group's), or `None` when it names no
    /// face of the model; `Some(Err(()))` when it names faces of another body only.
    fn faces_of(&self, body: &str, reference: &str) -> Option<Result<Vec<usize>, ()>> {
        let bodies: Vec<(&str, &Solid)> = self.bodies.iter().map(|(b, s)| (b.as_str(), s)).collect();
        let refs = faces::references(&bodies, &self.owners);
        let mut elsewhere = false;
        for ((id, _), refs) in bodies.iter().zip(&refs) {
            let found: Vec<usize> = (0..refs.len()).filter(|&i| refs[i].as_deref() == Some(reference)).collect();
            if found.is_empty() {
                continue;
            }
            if *id == body {
                return Some(Ok(found));
            }
            elsewhere = true;
        }
        elsewhere.then_some(Err(()))
    }

    /// A `fillet` or `chamfer` command (version 7 sections 6 and 7): every edge entry's chain, in
    /// one kernel call; each entry's round or bevel is one group.
    #[allow(clippy::too_many_arguments)]
    pub fn blend(
        &mut self,
        ids: &mut HashSet<String>,
        index: usize,
        kind: Blend,
        id: String,
        body: String,
        size: f64,
        edges: Vec<Edge>,
        scale: f64,
    ) -> Result<(), Error> {
        let path = format!("/commands/{index}");
        register(ids, &id)?;
        for e in &edges {
            register(ids, &e.id)?;
        }
        let size = length(size, scale)?;
        let (code, what, part) = match kind {
            Blend::Fillet => ("CAD_FILLET", "fillet", "round"),
            Blend::Chamfer => ("CAD_CHAMFER", "chamfer", "bevel"),
        };
        let target = self
            .body(&body)
            .ok_or_else(|| Error::new("CAD_REF_UNRESOLVED", format!("{path}/body"), "Unknown body"))?
            .clone();
        let mut owner: HashMap<usize, String> = HashMap::new();
        let mut picked: Vec<usize> = Vec::new();
        // The faces the entries name: a blend fits only when each of them keeps a face.
        let mut named: Vec<usize> = Vec::new();
        for (j, entry) in edges.iter().enumerate() {
            let mut sides: Vec<Vec<usize>> = Vec::with_capacity(2);
            for (k, reference) in entry.faces.iter().enumerate() {
                match self.faces_of(&body, reference) {
                    Some(Ok(found)) => sides.push(found),
                    Some(Err(())) => {
                        return Err(Error::new("CAD_EDGE", format!("{path}/edges/{j}"), "The edge is not on the feature's body")
                            .with_params(json!({"reason": "body"})));
                    }
                    None => {
                        return Err(Error::new(
                            "CAD_REF_UNRESOLVED",
                            format!("{path}/edges/{j}/faces/{k}"),
                            "Face reference does not resolve",
                        ));
                    }
                }
            }
            let chain = blend::chain(&target.body, &sides[0], &sides[1]).map_err(|why| match why {
                blend::NoChain::None => Error::new("CAD_EDGE", format!("{path}/edges/{j}"), "The two faces share no edge")
                    .with_params(json!({"reason": "none"})),
                blend::NoChain::Several(count) => {
                    Error::new("CAD_EDGE", format!("{path}/edges/{j}"), "The two faces share several separate chains of edges")
                        .with_params(json!({"reason": "several", "count": count}))
                }
            })?;
            named.extend(sides.iter().flatten().copied());
            for e in chain {
                if !owner.contains_key(&e) {
                    owner.insert(e, entry.id.clone());
                    picked.push(e);
                }
            }
        }
        let points = blend::middles(&target.body, &picked).map_err(|e| at(&path, e))?;
        let call = |size: f64| match kind {
            Blend::Fillet => kernel::fillet(&target.body, &points, size),
            Blend::Chamfer => kernel::chamfer(&target.body, &points, size),
        };
        // Built, one valid solid, and every named face kept: a round that runs off a face (which
        // the kernel may build, consuming it) does not fit.
        let fits = |b: &kernel::Body| {
            b.material_region_count() == 1
                && b.validity().is_empty()
                && b.history().is_some_and(|h| {
                    named.iter().all(|&f| {
                        h.faces.iter().any(|x| {
                            x.origins.iter().any(|o| matches!(*o, kernel::history::FaceOrigin::Face { operand: 0, face } if face == f))
                        })
                    })
                })
        };
        let too_large = |message: String| {
            let max = blend::largest_below(size, &|r| call(r).is_ok_and(|b| fits(&b)));
            at(
                &path,
                Error::coded("CAD_FILLET", format!("The radius is too large for the faces around an edge: {message}"))
                    .with_params(json!({"reason": "too_large", "max_mm": max})),
            )
        };
        let made = match call(size) {
            Ok(b) => b,
            Err(e @ kernel::KernelError::TooLarge(_)) if kind == Blend::Fillet => return Err(too_large(e.to_string())),
            Err(e) => return Err(at(&path, blend::kernel_refusal(code, what, e.to_string()))),
        };
        if made.material_region_count() == 1 && made.validity().is_empty() && !fits(&made) {
            return Err(match kind {
                Blend::Fillet => too_large("the round runs off a face at the edge".into()),
                Blend::Chamfer => at(&path, blend::kernel_refusal(code, what, "the bevel runs off a face at the edge".into())),
            });
        }
        blend::one_solid(code, &made).map_err(|e| at(&path, e))?;
        let invalid = made.validity();
        if !invalid.is_empty() {
            return Err(at(&path, blend::kernel_refusal(code, what, invalid.join("; "))));
        }
        let name = |e: usize| owner.get(&e).map(|entry| format!("{id}/{part}/{entry}"));
        let mut solid = faces::modified(&target, made, &name).map_err(|e| at(&path, e))?;
        // A face of the blend along an edge the kernel added (one tangent-continuous with a
        // picked chain) takes the entry of the blend face it meets.
        if let Some(history) = solid.body.history() {
            // Only faces along edges of no entry: a corner where entries meet stays without one.
            let blended: Vec<usize> = (0..history.faces.len())
                .filter(|&f| {
                    let edges: Vec<usize> = history.faces[f]
                        .origins
                        .iter()
                        .filter_map(|o| match *o {
                            kernel::history::FaceOrigin::Edge { edge, .. } => Some(edge),
                            _ => None,
                        })
                        .collect();
                    !edges.is_empty() && edges.iter().all(|e| !owner.contains_key(e))
                })
                .collect();
            let topo = solid.body.topology();
            let prefix = format!("{id}/{part}/");
            loop {
                let mut changed = false;
                for &f in &blended {
                    if !solid.sources[f].is_empty() {
                        continue;
                    }
                    let found = topo.face_edge_loops(f).into_iter().flatten().flatten().find_map(|(edge, _)| {
                        topo.edge_faces(edge as usize).into_iter().filter(|&g| g != f).find_map(|g| {
                            solid.sources[g].iter().find(|s| s.starts_with(&prefix)).cloned()
                        })
                    });
                    if let Some(s) = found {
                        solid.sources[f] = vec![s];
                        changed = true;
                    }
                }
                if !changed {
                    break;
                }
            }
        }
        let mut count: HashMap<String, usize> = HashMap::new();
        for s in solid.sources.iter().flatten().filter(|s| s.starts_with(&format!("{id}/"))) {
            *count.entry(s.clone()).or_default() += 1;
        }
        for (s, k) in count {
            self.created.insert(s.clone());
            if k > 1 {
                self.owners.groups.insert(s, k);
            }
        }
        self.kinds.insert(id, what);
        let slot = self.bodies.iter().position(|(b, _)| *b == body).expect("the target is a body");
        self.bodies[slot].1 = solid;
        Ok(())
    }

    /// An `offset_faces` (`distance` given) or `delete_faces` command (version 7 section 7): the
    /// faces moved along their outward normals, or removed with the gap closed by their neighbours.
    #[allow(clippy::too_many_arguments)]
    pub fn edit_faces(
        &mut self,
        ids: &mut HashSet<String>,
        index: usize,
        id: String,
        body: String,
        distance: Option<f64>,
        names: Vec<String>,
        scale: f64,
    ) -> Result<(), Error> {
        let path = format!("/commands/{index}");
        register(ids, &id)?;
        let target = self
            .body(&body)
            .ok_or_else(|| Error::new("CAD_REF_UNRESOLVED", format!("{path}/body"), "Unknown body"))?
            .clone();
        let mut picked: Vec<usize> = Vec::new();
        for (j, reference) in names.iter().enumerate() {
            match self.faces_of(&body, reference) {
                Some(Ok(found)) => picked.extend(found.into_iter().filter(|f| !picked.contains(f)).collect::<Vec<_>>()),
                _ => {
                    return Err(Error::new("CAD_REF_UNRESOLVED", format!("{path}/faces/{j}"), "Face reference does not resolve"));
                }
            }
        }
        let made = match distance {
            Some(d) => {
                let d = if d < 0. { -length(-d, scale)? } else { length(d, scale)? };
                let inside = plc::face_points(&target.body).map_err(|e| Error::coded("CAD_WORKER", e))?;
                let points: Vec<kernel::api::record::Vec3> = picked
                    .iter()
                    .map(|&f| inside[f].ok_or_else(|| Error::coded("CAD_WORKER", "A face to offset has no interior point.")))
                    .collect::<Result<_, _>>()?;
                kernel::offset_faces(&target.body, &points, d).map_err(|e| ("offset", e))
            }
            None => kernel::delete_faces(&target.body, &picked).map_err(|e| ("face deletion", e)),
        };
        let made = made.map_err(|(what, e)| at(&path, blend::kernel_refusal("CAD_FACE_EDIT", what, e.to_string())))?;
        blend::one_solid("CAD_FACE_EDIT", &made).map_err(|e| at(&path, e))?;
        let invalid = made.validity();
        if !invalid.is_empty() {
            return Err(at(&path, blend::kernel_refusal("CAD_FACE_EDIT", "face edit", invalid.join("; "))));
        }
        let solid = faces::modified(&target, made, &|_| None).map_err(|e| at(&path, e))?;
        self.kinds.insert(id, if distance.is_some() { "offset_faces" } else { "delete_faces" });
        let slot = self.bodies.iter().position(|(b, _)| *b == body).expect("the target is a body");
        self.bodies[slot].1 = solid;
        Ok(())
    }

    /// Keep what a pattern repeats of an extrusion or revolve (version 8 section 4); a `new`
    /// feature is not repeated.
    fn remember(&mut self, id: &str, body: &str, operation: Operation, tools: &[Solid]) {
        let op = match operation {
            Operation::New => None,
            Operation::Join => Some(BoolOp::Union),
            Operation::Cut => Some(BoolOp::Cut),
            Operation::Intersect => Some(BoolOp::Intersect),
        };
        self.repeats.insert(id.to_string(), (body.to_string(), Repeat::Tools { op, tools: tools.to_vec() }));
    }

    /// The tools of copy `k` of feature `feature`, named `<pattern>/<k>/<source>`.
    fn copy_tools(&self, pattern: &str, feature: &str, k: usize, place: &Placement, bases: Option<&Vec<Solid>>) -> Result<(BoolOp, Vec<Solid>), Error> {
        let prefix = format!("{pattern}/{k}");
        let (_, repeat) = self.repeats.get(feature).ok_or_else(|| Error::coded("CAD_WORKER", "A patterned feature has no tools"))?;
        match repeat {
            Repeat::Tools { op, tools } => {
                let op = op.ok_or_else(|| Error::coded("CAD_WORKER", "A new feature is not patterned"))?;
                let mut out = Vec::with_capacity(tools.len());
                for tool in tools {
                    let moved = place
                        .body(&tool.body)
                        .map_err(|e| refuse("CAD_PATTERN", "kernel", format!("The CAD kernel refused a copy: {e}")))?;
                    out.push(faces::renamed(tool, moved, &prefix)?);
                }
                Ok((op, out))
            }
            Repeat::Hole { .. } => {
                let base = bases.ok_or_else(|| Error::coded("CAD_WORKER", "A patterned hole has no tools"))?;
                let mut out = Vec::with_capacity(base.len());
                for tool in base {
                    let moved = place
                        .body(&tool.body)
                        .map_err(|e| refuse("CAD_PATTERN", "kernel", format!("The CAD kernel refused a copy: {e}")))?;
                    out.push(faces::renamed(tool, moved, &prefix)?);
                }
                Ok((BoolOp::Cut, out))
            }
        }
    }

    /// The tools of hole `feature` that its copies at `places` are moved from (version 8 section 4):
    /// built once and moved with the kernel's rigid transform, as the tools of an extrusion are.
    /// Extruding a hole's cylinder costs some 25 ms, so building one per point per copy made most
    /// of a pattern of many holes; the transform keeps every face one to one (`faces::renamed`).
    /// A hole with a floor reaches its depth from its plane at every copy, so its tools are the
    /// original's. A through hole goes through the body at each copy's own position: its tools are
    /// built to the longest reach any copy needs (`hole_reach` at that copy's plane). A copy whose
    /// own reach is shorter gets a longer tool, and the extra length lies wholly past the far side
    /// of the body's box measured from that copy's plane, where there is no material, so the cut
    /// is the same.
    fn hole_bases(&self, feature: &str, places: &[Placement], body: &kernel::Body) -> Result<Option<Vec<Solid>>, Error> {
        let Some((_, Repeat::Hole { plane, radius, points, floor })) = self.repeats.get(feature) else { return Ok(None) };
        let mut reach: f64 = 0.;
        for place in places {
            let mirror = matches!(place, Placement::Mirror { .. });
            let y = place.vector(plane.y);
            let moved = Plane {
                origin: place.point(plane.origin),
                x: place.vector(plane.x),
                y: if mirror { Vec3::new(-y.x, -y.y, -y.z) } else { y },
            };
            reach = reach.max(hole_reach(body, &moved, *floor)?);
        }
        hole_tools_reaching(plane, *radius, points, *floor, feature, reach).map(Some)
    }

    /// A `pattern` command (version 8 section 4): each feature of `features`, in order, applied
    /// again at each placement of `places` (copy `k` = 1, 2, ...). The copies of one feature are
    /// joined and applied in one boolean, checked once; when the kernel refuses that, the copies
    /// are applied one at a time to name the first one it refuses.
    #[allow(dead_code)]
    pub fn pattern(&mut self, ids: &mut HashSet<String>, index: usize, id: String, body: String, features: Vec<String>, places: Vec<Placement>) -> Result<(), Error> {
        let path = format!("/commands/{index}");
        register(ids, &id)?;
        let slot = self
            .bodies
            .iter()
            .position(|(b, _)| *b == body)
            .ok_or_else(|| Error::new("CAD_REF_UNRESOLVED", format!("{path}/body"), "Unknown body"))?;
        let mut solid = self.bodies[slot].1.clone();
        let feature_refusal = |feature: &str, cause: &str| {
            at(&path, Error::coded("CAD_PATTERN", "A pattern cannot repeat this feature.")
                .with_params(json!({"reason": "feature", "feature": feature, "cause": cause})))
        };
        let mut made: Vec<String> = Vec::new();
        for feature in &features {
            match self.repeats.get(feature) {
                None => return Err(feature_refusal(feature, "kind")),
                Some((_, Repeat::Tools { op: None, .. })) => return Err(feature_refusal(feature, "new")),
                Some((b, _)) if *b != body => return Err(feature_refusal(feature, "body")),
                Some(_) => {}
            }
            let with_copy = |e: Error, k: usize| {
                let reason = e.params.as_ref().and_then(|p| p.get("reason")).cloned().unwrap_or(json!("kernel"));
                let mut params = json!({"reason": reason, "copy": k, "feature": feature});
                if let Some(message) = e.params.as_ref().and_then(|p| p.get("message")) {
                    params["message"] = message.clone();
                }
                at(&path, Error { code: "CAD_PATTERN".into(), params: Some(params), ..e })
            };
            let mut copies: Vec<Vec<Solid>> = Vec::with_capacity(places.len());
            let mut op = BoolOp::Cut;
            let bases = self.hole_bases(feature, &places, &solid.body).map_err(|e| with_copy(e, 1))?;
            for (n, place) in places.iter().enumerate() {
                let (o, tools) = self.copy_tools(&id, feature, n + 1, place, bases.as_ref()).map_err(|e| with_copy(e, n + 1))?;
                op = o;
                copies.push(tools);
            }
            let all: Vec<Solid> = copies.iter().flatten().cloned().collect();
            self.charge(&all)?;
            let united = match op {
                BoolOp::Intersect => None,
                _ => faces::join_tools(&all, "CAD_PATTERN")
                    .and_then(|(joined, _)| faces::combine_with(&solid, &joined, op, "CAD_PATTERN", false))
                    .ok(),
            };
            solid = match united {
                Some(done) => done,
                None => {
                    // One copy at a time: the first refusal names its copy.
                    let mut one = solid.clone();
                    for (n, tools) in copies.iter().enumerate() {
                        for tool in tools {
                            one = faces::combine_with(&one, tool, op, "CAD_PATTERN", false).map_err(|e| with_copy(e, n + 1))?;
                        }
                    }
                    one
                }
            };
            for tool in &all {
                made.extend(tool.sources.iter().flatten().cloned());
            }
        }
        // A group of an original feature is a group in each copy, with the same count.
        for s in &made {
            let original = s.splitn(3, '/').nth(2).unwrap_or_default();
            if let Some(&k) = self.owners.groups.get(original) {
                self.owners.groups.insert(s.clone(), k);
            }
        }
        self.created.extend(made);
        self.owners.ops.insert(id.clone(), "pattern");
        self.kinds.insert(id, "pattern");
        self.bodies[slot].1 = solid;
        Ok(())
    }

    /// The faces `names` name on `body` (all of a group's), or the refusal at
    /// `<path>/<field>/<j>`: unresolved, or (`code` `body`) on another body.
    fn named_faces(&self, path: &str, field: &str, body: &str, names: &[String], code: &'static str) -> Result<Vec<usize>, Error> {
        let mut picked = Vec::new();
        for (j, reference) in names.iter().enumerate() {
            match self.faces_of(body, reference) {
                Some(Ok(found)) => picked.extend(found.into_iter().filter(|f| !picked.contains(f)).collect::<Vec<_>>()),
                Some(Err(())) => {
                    return Err(Error::new(code, path.to_string(), "The face is not on the feature's body")
                        .with_params(json!({"reason": "body", "face": reference})));
                }
                None => {
                    return Err(Error::new("CAD_REF_UNRESOLVED", format!("{path}/{field}/{j}"), "Face reference does not resolve"));
                }
            }
        }
        Ok(picked)
    }

    /// The reference of face `face` of body `body`, if it has one.
    fn reference_of(&self, body: &str, face: usize) -> Option<String> {
        let bodies: Vec<(&str, &Solid)> = self.bodies.iter().map(|(b, s)| (b.as_str(), s)).collect();
        let at = bodies.iter().position(|(b, _)| *b == body)?;
        faces::references(&bodies, &self.owners).swap_remove(at).get(face).cloned().flatten()
    }

    /// A `defeature` command (version 16 section 5.2): the small holes, fillets and chamfers of
    /// `body` that `sizes` reach found (defeature.rs), and each group that no face of `keep` holds
    /// removed by the kernel's face deletion. Each size is above 0 and at most the body's box diagonal.
    pub fn defeature(&mut self, ids: &mut HashSet<String>, index: usize, id: String, body: String, sizes: defeature::Sizes, keep: Vec<String>) -> Result<(), Error> {
        let path = format!("/commands/{index}");
        register(ids, &id)?;
        let target = self
            .body(&body)
            .ok_or_else(|| Error::new("CAD_REF_UNRESOLVED", format!("{path}/body"), "Unknown body"))?
            .clone();
        let measured = kernel::measure(&target.body).map_err(|e| Error::coded("CAD_WORKER", e.to_string()))?;
        let (lo, hi) = (measured.bbox.min, measured.bbox.max);
        let diagonal = ((hi.x - lo.x).powi(2) + (hi.y - lo.y).powi(2) + (hi.z - lo.z).powi(2)).sqrt();
        for (key, size) in [("holes_mm", sizes.holes), ("fillets_mm", sizes.fillets), ("chamfers_mm", sizes.chamfers)] {
            if let Some(size) = size
                && !(size > 0. && size <= diagonal)
            {
                return Err(Error::new("CAD_RANGE", format!("{path}/{key}"), "A defeature size is above 0 and at most the body's box diagonal.")
                    .with_params(json!({"key": key, "value": size, "max": diagonal})));
            }
        }
        let kept = self.named_faces(&path, "keep", &body, &keep, "CAD_DEFEATURE")?;
        // The state after this command is the document's up to it (`step_keys`): a result found
        // before is taken as it was (defeature.rs, `cached`).
        let key = self.step_keys.get(index).cloned();
        if let Some((solid, reply)) = key.as_deref().and_then(defeature::cached) {
            self.defeatures.entry(body.clone()).or_default().push(reply);
            self.kinds.insert(id, "defeature");
            let slot = self.bodies.iter().position(|(b, _)| *b == body).expect("the target is a body");
            self.bodies[slot].1 = solid;
            return Ok(());
        }
        let groups = defeature::find(&target.body, &sizes).map_err(|e| at(&path, Error::coded("CAD_WORKER", e)))?;
        // each face by its reference, or by its tag in the body before the defeature
        let refs = {
            let bodies: Vec<(&str, &Solid)> = self.bodies.iter().map(|(b, s)| (b.as_str(), s)).collect();
            let at = bodies.iter().position(|(b, _)| *b == body).expect("the target is a body");
            faces::references(&bodies, &self.owners).swap_remove(at)
        };
        let names: Vec<Value> = (0..target.body.face_count())
            .map(|f| json!(refs.get(f).cloned().flatten().unwrap_or_else(|| format!("?{body}/{f}"))))
            .collect();
        let keep = |f: usize| kept.contains(&f);
        let name = |f: usize| names[f].clone();
        let (solid, mut reply) = match defeature::remove(&target, &groups, &keep, &name) {
            Ok(done) => done,
            // the kernel refused groups found at the asked sizes: once more with the survey's groups (section 5.2)
            Err(e) if e.params.as_ref().is_some_and(|p| p["reason"] == "kernel" && p["complete"] == true) => {
                match defeature::regrouped(&target, &groups, &sizes, diagonal, &e, &keep, &name) {
                    Some(done) => done,
                    None => return Err(at(&path, e)),
                }
            }
            Err(e) => return Err(at(&path, e)),
        };
        reply["id"] = json!(id);
        if let Some(key) = key.as_deref() {
            defeature::keep(key, &solid, &reply);
        }
        self.defeatures.entry(body.clone()).or_default().push(reply);
        self.kinds.insert(id, "defeature");
        let slot = self.bodies.iter().position(|(b, _)| *b == body).expect("the target is a body");
        self.bodies[slot].1 = solid;
        Ok(())
    }

    /// What the defeature survey of body `body` reads (cad_document_v16.md section 5.2, "The sizes a body
    /// has"): the body, and each of its faces by its reference; `None` for a body the model does not make.
    /// Taken before the reply is built, and the survey run after it ([`defeature::survey`]).
    pub fn survey_input(&self, body: &str) -> Option<(Solid, Vec<Value>)> {
        let target = self.body(body)?.clone();
        let refs = {
            let bodies: Vec<(&str, &Solid)> = self.bodies.iter().map(|(b, s)| (b.as_str(), s)).collect();
            let at = bodies.iter().position(|(b, _)| *b == body).expect("the target is a body");
            faces::references(&bodies, &self.owners).swap_remove(at)
        };
        let names = (0..target.body.face_count())
            .map(|f| json!(refs.get(f).cloned().flatten().unwrap_or_else(|| format!("?{body}/{f}"))))
            .collect();
        Some((target, names))
    }

    /// A `shell` command (version 8 sections 4 and 5): `body` hollowed inward to `thickness`
    /// (millimetres), open through the faces of `open`.
    #[allow(dead_code)]
    pub fn shell(&mut self, ids: &mut HashSet<String>, index: usize, id: String, body: String, thickness: f64, open: Vec<String>) -> Result<(), Error> {
        let path = format!("/commands/{index}");
        register(ids, &id)?;
        let target = self
            .body(&body)
            .ok_or_else(|| Error::new("CAD_REF_UNRESOLVED", format!("{path}/body"), "Unknown body"))?
            .clone();
        let picked = self.named_faces(&path, "open", &body, &open, "CAD_SHELL")?;
        let inside = plc::face_points(&target.body).map_err(|e| Error::coded("CAD_WORKER", e))?;
        let points: Vec<Vec3> = picked
            .iter()
            .map(|&f| inside[f].ok_or_else(|| Error::coded("CAD_WORKER", "An open face has no interior point.")))
            .collect::<Result<_, _>>()?;
        let made = kernel::shell(&target.body, &points, thickness).map_err(|e| {
            let message = e.to_string();
            if message.contains("the wall is too thick") {
                return at(&path, Error::coded("CAD_SHELL", "The wall leaves no room inside the body.").with_params(json!({"reason": "too_thick"})));
            }
            let mut refusal = blend::kernel_refusal("CAD_SHELL", "shell", message.clone());
            if let Some(reference) = named_face(&message).and_then(|f| self.reference_of(&body, f)) {
                refusal.params.as_mut().expect("params")["faces"] = json!([reference]);
            }
            at(&path, refusal)
        })?;
        blend::one_solid("CAD_SHELL", &made).map_err(|e| at(&path, e))?;
        let invalid = made.validity();
        if !invalid.is_empty() {
            return Err(at(&path, blend::kernel_refusal("CAD_SHELL", "shell", invalid.join("; "))));
        }
        let solid = faces::shelled(&target, made, &picked, &id).map_err(|e| at(&path, e))?;
        let prefix = format!("{id}/inner/");
        self.created.extend(solid.sources.iter().flatten().filter(|s| s.starts_with(&prefix)).cloned());
        self.owners.ops.insert(id.clone(), "shell");
        self.kinds.insert(id, "shell");
        let slot = self.bodies.iter().position(|(b, _)| *b == body).expect("the target is a body");
        self.bodies[slot].1 = solid;
        Ok(())
    }

    /// A `draft` command (version 8 sections 4 and 5): each face of `faces` tilted by `angle`
    /// degrees about its line on the `neutral` plane, pulled along the plane's normal (reversed
    /// with `flip`), narrowing toward the pull. Each face must contain the pull direction
    /// (`pull`) and meet the neutral plane (`neutral`), checked before the kernel runs.
    #[allow(dead_code, clippy::too_many_arguments)]
    pub fn draft(&mut self, ids: &mut HashSet<String>, index: usize, id: String, body: String, angle: f64, neutral: Plane, flip: bool, faces: Vec<String>) -> Result<(), Error> {
        let path = format!("/commands/{index}");
        register(ids, &id)?;
        let target = self
            .body(&body)
            .ok_or_else(|| Error::new("CAD_REF_UNRESOLVED", format!("{path}/body"), "Unknown body"))?
            .clone();
        let picked = self.named_faces(&path, "faces", &body, &faces, "CAD_DRAFT")?;
        let n = planes::normal(&neutral);
        let pull = if flip { Vec3::new(-n.x, -n.y, -n.z) } else { n };
        let dot = |a: Vec3, b: Vec3| a.x * b.x + a.y * b.y + a.z * b.z;
        let size = target.body.exact_bounds().map(|b| (b.max.x - b.min.x).hypot(b.max.y - b.min.y).hypot(b.max.z - b.min.z)).unwrap_or(1.).max(1.);
        let mesh = target.body.mesh(&kernel::MeshTolerance::chord(1e-3 * size)).map_err(|e| e.to_string())?;
        let level = dot(neutral.origin, pull);
        for (j, &f) in picked.iter().enumerate() {
            let name = faces.get(j).cloned().unwrap_or_default();
            let named = self.reference_of(&body, f).unwrap_or(name);
            let bad = |reason: &str, message: &str| {
                at(&path, Error::coded("CAD_DRAFT", message).with_params(json!({"reason": reason, "face": named})))
            };
            use kernel::{FaceSurface as S, FaceSurfaceKind as K};
            let contains = match kernel::face_surface_kind(&target.body, f) {
                K::Analytic(S::Plane { normal, .. }) => dot(normal.vec(), pull).abs() <= 1e-9,
                K::Analytic(S::Cylinder { axis, .. }) | K::Analytic(S::Cone { axis, .. }) => {
                    let a = axis.vec();
                    (dot(a, pull).abs() - 1.).abs() <= 1e-9
                }
                _ => true,
            };
            if !contains {
                return Err(bad("pull", "The face does not contain the pull direction."));
            }
            // The face's extent along the pull, from its mesh (its edges' points are on it).
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for (tri, &owner) in mesh.triangles.iter().zip(&mesh.tri_face) {
                if owner as usize != f {
                    continue;
                }
                for &v in tri {
                    let p = mesh.positions[v as usize];
                    let d = dot(p, pull);
                    lo = lo.min(d);
                    hi = hi.max(d);
                }
            }
            let slack = 1e-9 * size;
            if !(lo - slack <= level && level <= hi + slack) {
                return Err(bad("neutral", "The face does not meet the neutral plane."));
            }
        }
        let inside = plc::face_points(&target.body).map_err(|e| Error::coded("CAD_WORKER", e))?;
        let points: Vec<Vec3> = picked
            .iter()
            .map(|&f| inside[f].ok_or_else(|| Error::coded("CAD_WORKER", "A drafted face has no interior point.")))
            .collect::<Result<_, _>>()?;
        let made = kernel::draft(&target.body, &points, &neutral, pull, angle.to_radians()).map_err(|e| {
            let message = e.to_string();
            let mut refusal = blend::kernel_refusal("CAD_DRAFT", "draft", message.clone());
            if let Some(reference) = named_face(&message).and_then(|f| self.reference_of(&body, f)) {
                refusal.params.as_mut().expect("params")["face"] = json!(reference);
            }
            at(&path, refusal)
        })?;
        blend::one_solid("CAD_DRAFT", &made).map_err(|e| at(&path, e))?;
        let invalid = made.validity();
        if !invalid.is_empty() {
            return Err(at(&path, blend::kernel_refusal("CAD_DRAFT", "draft", invalid.join("; "))));
        }
        let solid = faces::modified(&target, made, &|_| None).map_err(|e| at(&path, e))?;
        for &f in &picked {
            self.drafted.extend(target.sources[f].iter().cloned());
        }
        self.kinds.insert(id, "draft");
        let slot = self.bodies.iter().position(|(b, _)| *b == body).expect("the target is a body");
        self.bodies[slot].1 = solid;
        Ok(())
    }

    /// Whether `source` is a face of a pattern copy, a shell's inner wall or a drafted face
    /// (version 8 section 3: it gives no direction and hosts no workplane).
    fn derived(&self, source: &str) -> bool {
        let parts: Vec<&str> = source.split('/').collect();
        let first = parts.first().copied().unwrap_or_default();
        match self.owners.ops.get(first) {
            // Version 9 section 5: a sweep's start cap and a loft's caps may host a plane; a
            // sweep's end cap and every wall may not.
            Some(&"sweep") => parts.as_slice() != [first, "cap", "start"],
            Some(&"loft") => !matches!(parts.as_slice(), [_, "cap", "start" | "end"]),
            Some(_) => true,
            None => self.drafted.contains(source),
        }
    }

    /// The direction that face `reference` gives, with a point of its line (version 8 section 3):
    /// a planar face its outward normal through a point of it (no axis: `axis` is false); a face
    /// on a cylinder or a cone its surface axis, directed by the feature that made it (an
    /// extrusion's side along the extrusion, a revolve's along its axis, a hole's wall in the
    /// drilling direction, an imported face as the kernel gives the axis). A face of a pattern
    /// copy, a shell's inner wall or a drafted face gives none.
    pub fn face_direction(&self, reference: &str) -> Result<(Vec3, Vec3, bool), NoDirection> {
        let bodies: Vec<(&str, &Solid)> = self.bodies.iter().map(|(b, s)| (b.as_str(), s)).collect();
        let refs = faces::references(&bodies, &self.owners);
        // A face group (version 7 section 5) carries one reference on each of its faces.
        let named: Vec<(&Solid, usize)> = bodies
            .iter()
            .zip(&refs)
            .flat_map(|((_, s), r)| {
                r.iter().enumerate().filter(|(_, x)| x.as_deref() == Some(reference)).map(move |(f, _)| (*s, f))
            })
            .collect();
        let mut found: Option<(Vec3, Vec3, bool)> = None;
        for &(solid, face) in &named {
            let (point, along, axis) = self.one_direction(solid, face)?;
            if let Some((p, a, x)) = found {
                let dot = a.x * along.x + a.y * along.y + a.z * along.z;
                // The same axis line: the other's point lies on this one's line.
                let d = Vec3::new(point.x - p.x, point.y - p.y, point.z - p.z);
                let along_d = d.x * a.x + d.y * a.y + d.z * a.z;
                let off = (d.x - along_d * a.x).hypot(d.y - along_d * a.y).hypot(d.z - along_d * a.z);
                let size = p.x.abs().max(p.y.abs()).max(p.z.abs()).max(1.);
                if x != axis || dot < 1. - 1e-9 || (axis && off > 1e-9 * size) {
                    return Err(NoDirection::None);
                }
            } else {
                found = Some((point, along, axis));
            }
        }
        found.ok_or(NoDirection::Unresolved)
    }

    /// The direction of one face of the model (see `face_direction`).
    fn one_direction(&self, solid: &Solid, face: usize) -> Result<(Vec3, Vec3, bool), NoDirection> {
        let source = solid.sources[face].first().ok_or(NoDirection::None)?;
        if self.derived(source) {
            return Err(NoDirection::None);
        }
        let unit = |v: Vec3| {
            let l = (v.x * v.x + v.y * v.y + v.z * v.z).sqrt();
            (l > 0.).then(|| Vec3::new(v.x / l, v.y / l, v.z / l))
        };
        use kernel::{FaceSurface as S, FaceSurfaceKind as K};
        let (point, axis) = match kernel::face_surface_kind(&solid.body, face) {
            // The kernel's plane normal is the outward one.
            K::Analytic(S::Plane { normal, point }) => return Ok((point, normal.vec(), false)),
            K::Analytic(S::Cylinder { origin, axis, .. }) => (origin, axis.vec()),
            K::Analytic(S::Cone { apex, axis, .. }) => (apex, axis.vec()),
            _ => return Err(NoDirection::None),
        };
        let parts: Vec<&str> = source.split('/').collect();
        let along = match parts.as_slice() {
            [s, "line" | "arc" | "circle", ..] => {
                let feature = self.owners.feature_of.get(*s).ok_or(NoDirection::None)?;
                match self.frames.0.get(feature) {
                    Some(FeatureFrame::Extrude { plane, signed_depth, .. }) => {
                        let n = planes::normal(plane);
                        if *signed_depth < 0. { Vec3::new(-n.x, -n.y, -n.z) } else { n }
                    }
                    Some(FeatureFrame::Revolve { plane, axis_direction, .. }) => planes::direction(plane, *axis_direction),
                    _ => return Err(NoDirection::None),
                }
            }
            [h, "wall", _] => match self.frames.0.get(*h) {
                Some(FeatureFrame::Hole { plane, .. }) => {
                    let n = planes::normal(plane);
                    Vec3::new(-n.x, -n.y, -n.z)
                }
                _ => return Err(NoDirection::None),
            },
            [_, "face", _] => axis,
            _ => return Err(NoDirection::None),
        };
        let along = unit(along).ok_or(NoDirection::None)?;
        Ok((point, along, true))
    }

    /// A `boolean` command: `body` with each tool body in turn; the tools are consumed.
    pub fn boolean(
        &mut self,
        ids: &mut HashSet<String>,
        index: usize,
        id: String,
        body: String,
        operation: BooleanOperation,
        tools: Vec<String>,
    ) -> Result<(), Error> {
        let path = format!("/commands/{index}");
        register(ids, &id)?;
        let mut taken = Vec::with_capacity(tools.len());
        for (j, tool) in tools.iter().enumerate() {
            let solid = self.body(tool).ok_or_else(|| {
                Error::new("CAD_REF_UNRESOLVED", format!("{path}/tools/{j}"), "Unknown body")
            })?;
            taken.push(solid.clone());
        }
        let op = match operation {
            BooleanOperation::Union => BoolOp::Union,
            BooleanOperation::Cut => BoolOp::Cut,
            BooleanOperation::Intersect => BoolOp::Intersect,
        };
        let cutters: Vec<kernel::Body> = if op == BoolOp::Cut { taken.iter().map(|t| t.body.clone()).collect() } else { Vec::new() };
        self.apply(&body, op, taken, "CAD_BOOLEAN")
            .map_err(|e| at(&path, e))?;
        self.bodies.retain(|(b, _)| !tools.contains(b));
        // the bodies still standing that are one of the cut's tools, to the last bit of every surface, curve and point
        let copy = |s: &Solid| cutters.iter().any(|t| t.face_count() == s.body.face_count() && (same_record(t, &s.body) || t.record() == s.body.record()));
        let standing: Vec<(String, kernel::Body)> = self.bodies.iter().filter(|(b, s)| *b != body && copy(s)).map(|(b, s)| (b.clone(), s.body.clone())).collect();
        if let (false, Some(made)) = (standing.is_empty(), self.body(&body).map(|s| s.body.clone())) {
            self.cut_records.insert(body, (made, standing));
        }
        Ok(())
    }

    /// The reply of the model: every body with its measure, face table and display mesh, or, for
    /// meshing, the planar boundary of the one body (contract section 10), one reply per request's size
    /// (`--h-list`). A refusal before the sampling is the answer for every size (the outer error).
    pub fn build(
        self,
        sketches: &Sketches,
        conditions: &[FixedTemperature],
        pending: Vec<(usize, usize, &Unresolved)>,
        sizes: &[plc::FaceSize],
        requests: Option<Vec<plc::Request>>,
    ) -> Result<Vec<Result<Value, Error>>, Error> {
        let bodies: Vec<(&str, &Solid)> =
            self.bodies.iter().map(|(b, s)| (b.as_str(), s)).collect();
        let (tables, unresolved_sources) =
            faces::model_faces(&bodies, &self.created, &self.owners, conditions)?;
        for (i, j, u) in pending {
            if !u.candidates.iter().all(|r| {
                tables
                    .iter()
                    .flatten()
                    .any(|f| f.reference.as_ref() == Some(r))
            }) {
                return Err(Error::new(
                    "CAD_REF_UNRESOLVED",
                    format!("/conditions/{i}/unresolved/{j}"),
                    "Invalid unresolved temperature boundary",
                ));
            }
        }
        // Same named-boundary input as thermal.steady3d; every key has resolved above.
        let prescribed_temperature: serde_json::Map<String, Value> = conditions
            .iter()
            .map(|c| (c.face.clone(), json!(format!("{} K", c.kelvin))))
            .collect();
        let mut reply = json!({"ok":true,"protocol":PROTOCOL,"kernel_commit":env!("SOLIDCRAFT_REVISION"),
            "unresolved_sources":unresolved_sources,"prescribed_temperature":prescribed_temperature,
            "sketches":sketches.diagnostics(),"points_mm":sketches.points_mm()});
        let mut out = Vec::with_capacity(bodies.len());
        // The bodies measured at once, and read in body order: the first refusal in that order is the answer.
        let measures = plc::each_at_once(bodies.len(), |k| {
            let (id, solid) = bodies[k];
            measured(&solid.body, self.imports.contains_key(id).then_some(id))
        });
        for (((id, solid), table), measure) in bodies.iter().zip(&tables).zip(measures) {
            let measure = measure?;
            let mut entry = json!({"id":id,"measure":measure,"face_table":table});
            // --face-geometry (cad_document_v16.md section 10): each row of a plane, cylinder, cone or sphere
            if crate::placement::FACE_GEOMETRY.load(std::sync::atomic::Ordering::Relaxed) {
                let geometry = crate::placement::face_geometry(&solid.body)?;
                for row in entry["face_table"].as_array_mut().into_iter().flatten() {
                    if let Some(g) = row["index"].as_u64().and_then(|i| geometry.get(i as usize)).cloned().flatten() {
                        row["geometry"] = g;
                    }
                }
            }
            // a helix's box in closed form where the kernel's bounds the wall's net (version 9)
            if let Some([lo, hi]) = faces::screw_box(&solid.body) {
                entry["measure"]["bbox"] = json!({"min": lo, "max": hi});
            }
            if let Some(import) = self.imports.get(*id) {
                entry["import"] = import.clone();
            }
            if let Some(repairs) = self.repairs.get(*id) {
                entry["repairs"] = json!(repairs);
            }
            if let Some(tests) = self.accepted.get(*id) {
                entry["accepted"] = tests.clone();
            }
            entry["voids"] = json!(crate::region::void_count(&solid.body));
            if let Some(done) = self.defeatures.get(*id) {
                entry["defeatures"] = json!(done);
            }
            out.push(entry);
        }
        // Protocol 5: the touching pairs and the exposed part of each face (contract version 6,
        // section 5). A face's `?<body>/<n>` tag is its position in its body's face table.
        let kernels: Vec<&kernel::Body> = bodies.iter().map(|(_, s)| &s.body).collect();
        let ids: Vec<&str> = bodies.iter().map(|(b, _)| *b).collect();
        let mut meeting = plc::meeting(&kernels, &self.made_from_positions(&bodies), &self.cut_from_positions(&bodies))?;
        let name = |body: usize, face: usize| -> String {
            let n = tables[body].iter().position(|f| f.index == face);
            match n.and_then(|n| tables[body][n].reference.clone()) {
                Some(reference) => reference,
                None => format!("?{}/{}", ids[body], n.unwrap_or(face)),
            }
        };
        meeting.size_faces(sizes, &kernels.iter().map(|b| b.face_count()).collect::<Vec<_>>(), &name);
        reply["contacts"] = plc::contacts_json(&meeting, &ids, &name, requests.as_ref().and_then(|r| r.first()).is_some_and(|r| r.contact_pairs));
        for (k, b) in out.iter_mut().enumerate() {
            for (face, covered, whole) in plc::covered(&meeting, k) {
                if let Some(n) = tables[k].iter().position(|f| f.index == face) {
                    // A face a region's construction covers whole reads 0; rounding of the two integrals is clipped.
                    b["face_table"][n]["exposed_area_mm2"] = json!(plc::exposed(tables[k][n].area_mm2, covered, whole));
                }
            }
        }
        if let Some(requests) = requests {
            // Contract version 6 section 8: overlapping volumes, then contact areas the worker
            // cannot compute, are refused before meshing.
            if let Some(&(i, j)) = meeting.overlaps.first() {
                return Err(Error::coded("CAD_MESH_UNSUPPORTED", "Two bodies overlap; join, cut or move them before meshing.")
                    .with_params(json!({"reason":"overlap","bodies":[ids[i], ids[j]]})));
            }
            // A contact on a free-form surface (version 16 section 6.3): between a region body and a body it was cut from
            // the two faces are one surface, made by one kernel operation. Any other pair is measured, and refused where
            // its two faces are not the same.
            let one_operation = |c: &plc::Contact| {
                let made = |r: &str, o: &str| self.regions.get(r).is_some_and(|from| from.iter().any(|b| b == o));
                made(ids[c.a], ids[c.b]) || made(ids[c.b], ids[c.a])
            };
            if let Some(c) = meeting.contacts.iter().find(|c| c.area.is_none()) {
                return Err(plc::contact_refused([ids[c.a], ids[c.b]], Some(plc::Mismatch::Kernel)));
            }
            if let Some((at, areas)) = meeting.measure(&kernels, &one_operation) {
                let c = &meeting.contacts[at];
                return Err(plc::contact_refused([ids[c.a], ids[c.b]], Some(plc::Mismatch::Area(areas))));
            }
            let refuse = |face: String, cause: Option<&str>, off: Option<plc::OffSurface>| {
                let mut params = json!({"reason":"surface","face":face});
                if let Some(cause) = cause {
                    params["cause"] = json!(cause);
                }
                // cause off_surface: how far the edge's sample lies off the face, and the edge's faces
                if let Some(off) = off {
                    params["distance_mm"] = json!(off.distance);
                    params["edge_faces"] = json!(off.edge_faces.iter().map(|&(k, f)| name(k, f)).collect::<Vec<_>>());
                }
                Error::coded("CAD_MESH_UNSUPPORTED", format!("The worker cannot sample face {face} for meshing.")).with_params(params)
            };
            // PLC version 2 (contract version 6, section 8), curved edges and faces sampled, at each size in turn.
            return Ok(requests
                .into_iter()
                .map(|request| {
                    let sizing = plc::Sizing { h: request.h_mm, tolerance: Some(request.curve_tolerance_mm.unwrap_or(plc::DEFAULT_CURVE_TOLERANCE_MM.min(request.h_mm))), edge_points: request.edge_points, contact_pairs: request.contact_pairs };
                    // a face sampled on its spline although the kernel reads it as a torus counts as free-form (version 16
                    // sections 6.3 and 11), with this size's tolerance and first chord, as its sampling has them
                    let loose = plc::loose_faces(&kernels, &sizing, &meeting);
                    if let Some(refused) = plc::on_loose_torus(&ids, &name, &meeting, &loose, sizing.tolerance, &|c| one_operation(c) || c.from_cut) {
                        return Err(refused);
                    }
                    match plc::plc(&ids, &kernels, &meeting, &name, sizing)? {
                        Ok(built) => {
                            let mut reply = reply.clone();
                            reply["bodies"] = json!(out);
                            reply["plc"] = built;
                            Ok(reply)
                        }
                        // more triangles than the sampling may make (cad_document_v16.md section 21.1): no face is to blame
                        Err(plc::Unsampled(_, count, Some(plc::TRIANGLES), _)) => Err(plc::too_many_triangles(count)),
                        // a contact on free-form faces that are not the same
                        Err(plc::Unsampled(_, _, Some(cause @ (plc::APART | plc::RIM)), Some(off))) => Err(plc::off_partner(&kernels, &ids, &name, cause, &off)),
                        // the sampling and the contacts above do not agree on a shared face
                        Err(plc::Unsampled(k, face, Some(plc::UNSHARED), _)) => {
                            let pair = meeting.contact_at(k, face).map_or([ids[k], ids[k]], |c| [ids[c.a], ids[c.b]]);
                            Err(Error::coded("CAD_MESH_UNSUPPORTED", format!("The contact area of two bodies cannot be computed at face {}.", name(k, face)))
                                .with_params(json!({"reason":"contact","bodies":pair,"face":name(k, face)})))
                        }
                        Err(plc::Unsampled(k, face, cause, off)) => Err(refuse(name(k, face), cause, off)),
                    }
                })
                .collect());
        }
        // The display meshes, one per body, made at once on up to as many threads as the machine has
        // cores, and read in body order as before (the first failure in that order is the answer).
        let meshes = plc::each_at_once(bodies.len(), |k| bodies[k].1.body.mesh(&kernel::MeshTolerance::chord(0.01)));
        for (k, ((_, _solid), b)) in bodies.iter().zip(out.iter_mut()).enumerate() {
            let mesh = meshes[k].clone().map_err(|e| e.to_string())?;
            if let Some(face) = undrawn(mesh.tri_face.iter().map(|&f| f as usize), tables[k].iter().map(|f| f.index)) {
                return Err(undrawn_error(name(k, face)));
            }
            b["mesh"] = json!({"vertices_mm":mesh.positions,"triangles":mesh.triangles,"owners":mesh.tri_face,
                "edges_mm":mesh.edges,"edge_faces":mesh.edge_faces});
        }
        reply["bodies"] = json!(out);
        Ok(vec![Ok(reply)])
    }
}

/// Contract version 9 section 8 (`display`): the first face, of the given kernel faces, to which the display
/// mesh (the kernel's tessellation) gives no triangle, as on a horn torus (R = r).
pub fn undrawn(owners: impl Iterator<Item = usize>, faces: impl Iterator<Item = usize>) -> Option<usize> {
    let drawn: HashSet<usize> = owners.collect();
    faces.into_iter().find(|f| !drawn.contains(f))
}

/// The refusal of a replay whose display mesh leaves `face` (its reference or `?<body>/<n>` tag) undrawn.
pub fn undrawn_error(face: String) -> Error {
    Error::coded("CAD_WORKER", format!("The kernel's display mesh has no triangle on face {face}."))
        .with_params(json!({"reason": "display", "face": face}))
}

/// An import moved back by the inverse of the transform its file composes at its occurrence (v16 section 4.2.3,
/// draft): the kernel's rigid move, which moves the record itself, so the faces keep their order and their sources.
/// A transform that mirrors or scales is refused `placement`, as the listing's `tree` gives no placement for it; a move
/// that would number the faces afresh is refused `CAD_WORKER` `history`, no face's source guessed.
fn unplace(imported: step::Imported, path: &str, occurrence: &[usize]) -> Result<step::Imported, Error> {
    let m = imported.transform;
    let refuse = |reason: &str, message: String, params: Value| {
        Err(at(path, Error::coded("CAD_IMPORT", message).with_params({
            let mut p = params;
            p["reason"] = json!(reason);
            p
        })))
    };
    if !crate::tree::rigid(&m) {
        // the listing's numbers, to 1e-12 (tree::shape), so the refusal and the listing say the same
        let (det, scale) = crate::tree::shape(&m);
        return refuse(
            "placement",
            "The file mirrors or scales the solid at this occurrence; it cannot be read unplaced".into(),
            // v16 sections 4.2.2 and 4.2.3: the occurrence whose composed transform is not rigid, then which way
            json!({"occurrence": occurrence, "determinant": det, "scale": scale}),
        );
    }
    if m == crate::tree::IDENTITY {
        return Ok(imported);
    }
    let faces = imported.body.face_count();
    let moved = kernel::transform_matrix(&imported.body, crate::tree::inverse(&m))
        .map_err(|e| at(path, Error::coded("CAD_IMPORT", format!("The CAD kernel cannot move the solid back: {e}"))))?;
    // the kernel's rigid move keeps each face where it was (an identity history); anything else renumbers them
    let kept = moved.face_count() == faces
        && moved.history().is_some_and(|h| {
            h.faces.len() == faces
                && h.faces.iter().enumerate().all(|(i, f)| matches!(f.origins[..], [kernel::history::FaceOrigin::Face { operand: 0, face }] if face == i))
        });
    if !kept {
        // v16 section 4.2.3 and version 7: a face without an exact history is CAD_WORKER `history`, as elsewhere
        return Err(Error::coded("CAD_WORKER", "The CAD kernel moved the solid back with its faces numbered afresh, so their sources would not hold")
            .with_params(json!({"reason": "history"})));
    }
    Ok(step::Imported { body: moved, ..imported })
}

#[cfg(test)]
mod tests {
    use super::{BooleanOperation, Features, HashSet, Solid, Vec3, kernel, plc, same_record};

    fn solid(id: &str, body: kernel::Body) -> Solid {
        Solid { sources: (0..body.face_count()).map(|f| vec![format!("{id}/face/{f}")]).collect(), body }
    }

    fn block(at: [f64; 3], size: [f64; 3]) -> kernel::Body {
        kernel::box_solid(Vec3::new(at[0], at[1], at[2]), Vec3::new(at[0] + size[0], at[1] + size[1], at[2] + size[2])).expect("a box")
    }

    /// A part of a plane-faced foot and a round post, as an import gives it: read from its record, every time anew.
    fn part() -> kernel::Body {
        let post = kernel::cylinder(Vec3::new(5., 5., 3.), Vec3::new(0., 0., 1.), 2., 4.).expect("a cylinder");
        let made = kernel::boolean(&block([0., 0., 0.], [10., 10., 3.]), &post, kernel::api::BoolOp::Union).expect("the union").expect("a part");
        kernel::Body::from_record(made.record().clone()).expect("the part")
    }

    /// The model of `bodies`, each with its id.
    fn model(bodies: Vec<(&str, kernel::Body)>) -> Features {
        let mut model = Features::default();
        model.bodies = bodies.into_iter().map(|(id, body)| (id.to_string(), solid(id, body))).collect();
        model
    }

    fn boolean(model: &mut Features, k: usize, body: &str, op: BooleanOperation, tools: &[&str]) {
        model.forget_changed_cuts();
        let tools = tools.iter().map(|t| t.to_string()).collect();
        model.boolean(&mut HashSet::new(), k, format!("boolean{k}"), body.to_string(), op, tools).unwrap_or_else(|e| panic!("{}", e.code));
    }

    /// The model's `(body, cut from)` positions, and its contacts and overlaps found with them and without.
    fn found(model: &Features) -> (Vec<Vec<usize>>, plc::Meeting, plc::Meeting) {
        let bodies: Vec<(&str, &Solid)> = model.bodies.iter().map(|(b, s)| (b.as_str(), s)).collect();
        let kernels: Vec<&kernel::Body> = bodies.iter().map(|(_, s)| &s.body).collect();
        let from = model.cut_from_positions(&bodies);
        let meet = |from: &[Vec<usize>]| plc::meeting(&kernels, &vec![Vec::new(); kernels.len()], from).unwrap_or_else(|e| panic!("{}", e.code));
        let (with, without) = (meet(&from), meet(&[]));
        (from, with, without)
    }

    fn same(x: &plc::Meeting, y: &plc::Meeting) {
        let of = |m: &plc::Meeting| m.contacts.iter().map(|c| (c.a, c.b, c.area, c.pieces_a.clone(), c.pieces_b.clone(), c.whole, c.from_construction)).collect::<Vec<_>>();
        assert_eq!(format!("{:?}", (of(x), &x.overlaps)), format!("{:?}", (of(y), &y.overlaps)));
    }

    const AROUND: ([f64; 3], [f64; 3]) = ([-5., -5., -5.], [20., 20., 20.]);

    /// The part, its copy and the block cut with the copy, the part before the block or after it.
    fn standing(copy: kernel::Body, block_first: bool) -> Features {
        let around = ("block", block(AROUND.0, AROUND.1));
        let mut bodies = vec![("part", part()), ("copy", copy)];
        bodies.insert(if block_first { 0 } else { 2 }, around);
        let mut model = model(bodies);
        boolean(&mut model, 9, "block", BooleanOperation::Cut, &["copy"]);
        model
    }

    #[test]
    fn a_part_in_the_hole_its_copy_cut_has_the_contact_the_kernel_finds() {
        for block_first in [false, true] {
            let model = standing(part(), block_first);
            let (from, with, without) = found(&model);
            assert_eq!(from, if block_first { [vec![1], vec![]] } else { [vec![], vec![0]] });
            assert!(with.contacts.len() == 1 && with.contacts[0].from_cut && !without.contacts[0].from_cut);
            // no imprint was made
            assert!(with.imprints.is_empty() && without.imprints.len() == 2);
            same(&with, &without);
        }
    }

    #[test]
    fn a_copy_that_is_not_the_part_to_the_last_bit_is_asked_of_the_kernel() {
        let moved = |by: f64| kernel::transform(&part(), Vec3::new(by, 0., 0.), Vec3::new(0., 0., 0.), Vec3::new(0., 0., 1.), 0.).expect("moved");
        let edited = |edit: &dyn Fn(&mut kernel::api::record::brep::Brep)| {
            let mut record = part().record().clone();
            edit(&mut record);
            kernel::Body::from_record(record).expect("a body")
        };
        let scaled = |by: f64| kernel::transform_matrix(&part(), [[by, 0., 0., 0.], [0., by, 0., 0.], [0., 0., by, 0.], [0., 0., 0., 1.]]).expect("scaled");
        let copies = [
            ("moved by 1 mm", moved(1.)),
            ("moved by 1e-13 mm", moved(1e-13)),
            ("scaled", scaled(1.001)),
            ("scaled by a hair", scaled(1. + 1e-14)),
            ("of another tolerance", edited(&|r| r.tolerance *= 2.)),
            ("with a vertex mended by one bit", edited(&|r| r.vertices[0].point[0] = f64::from_bits(r.vertices[0].point[0].to_bits() + 1))),
        ];
        for (how, copy) in copies {
            let model = standing(copy, false);
            assert!(model.cut_records.is_empty(), "{how}");
            let (from, with, without) = found(&model);
            assert!(from.iter().all(Vec::is_empty) && with.contacts.iter().all(|c| !c.from_cut), "{how}");
            same(&with, &without);
        }
    }

    #[test]
    fn a_change_after_the_cut_asks_the_kernel() {
        use BooleanOperation::{Cut, Intersect, Union};
        let tool = |at: [f64; 3], size: [f64; 3]| solid("tool", block(at, size));
        let changes: [(&str, &str, BooleanOperation, Solid); 5] = [
            ("a second cut of the block, by another tool", "block", Cut, tool([14., 14., 14.], [5., 5., 5.])),
            ("a union on the block", "block", Union, tool([15., 0., 0.], [3., 3., 3.])),
            ("an intersection of the block", "block", Intersect, tool([-5., -5., -5.], [19., 20., 20.])),
            ("a cut of the part", "part", Cut, tool([-1., -1., -1.], [3., 3., 3.])),
            ("a union on the part, into the block", "part", Union, tool([9., 4., 1.], [3., 1., 1.])),
        ];
        for (how, body, op, by) in changes {
            let mut model = standing(part(), false);
            assert_eq!(model.cut_records.len(), 1);
            model.bodies.push(("tool".into(), by));
            boolean(&mut model, 10, body, op, &["tool"]);
            let (from, with, without) = found(&model);
            assert!(from.iter().all(Vec::is_empty) && with.contacts.iter().all(|c| !c.from_cut), "{how}");
            same(&with, &without);
            assert_eq!(with.overlaps.len(), usize::from(how.ends_with("into the block")), "{how}");
            // and nothing of the cut is held on to
            model.forget_changed_cuts();
            assert!(model.cut_records.is_empty(), "{how}");
        }
        // a body put in the place of the block, or of the part, as a repair or a defeature does
        for id in ["block", "part"] {
            let mut model = standing(part(), false);
            let now = model.body(id).expect("the body").clone();
            model.replace_solid(id, Solid { body: kernel::Body::from_record(now.body.record().clone()).expect("a body"), ..now });
            assert!(found(&model).0.iter().all(Vec::is_empty), "{id}");
        }
    }

    #[test]
    fn only_a_cut_is_remembered_and_what_it_holds_is_the_model_s_own() {
        let mut model = standing(part(), false);
        let (made, standing_in) = &model.cut_records["block"];
        assert!(same_record(made, &model.body("block").expect("the block").body));
        assert!(standing_in.len() == 1 && same_record(&standing_in[0].1, &model.body("part").expect("the part").body));
        model.bodies.retain(|(b, _)| b != "part");
        model.forget_changed_cuts();
        assert!(model.cut_records.is_empty());
        // the block joined with the copy, or kept only inside it, overlaps the part
        for op in [BooleanOperation::Union, BooleanOperation::Intersect] {
            let mut model = self::model(vec![("part", part()), ("block", block(AROUND.0, AROUND.1)), ("copy", part())]);
            boolean(&mut model, 9, "block", op, &["copy"]);
            assert!(model.cut_records.is_empty());
            assert_eq!(found(&model).1.overlaps, [(0, 1)]);
        }
    }

    #[test]
    fn a_part_not_wholly_inside_the_block_is_asked_of_the_kernel() {
        let cut = |around: kernel::Body| {
            let mut model = model(vec![("part", part()), ("block", around), ("copy", part())]);
            boolean(&mut model, 9, "block", BooleanOperation::Cut, &["copy"]);
            model
        };
        // the block's top cuts the post's wall
        let (from, with, without) = found(&cut(block([-5., -5., -5.], [20., 20., 10.])));
        assert!(from[1] == [0] && !with.contacts[0].from_cut);
        same(&with, &without);
        // the part's foot flush with the block's lowest face: one of its faces is in no contact
        let (from, with, without) = found(&cut(block([-5., -5., 0.], [20., 20., 20.])));
        assert!(from[1] == [0] && !with.contacts[0].from_cut && with.contacts[0].whole);
        assert_eq!(with.contacts[0].pieces_a.len(), part().face_count() - 1);
        same(&with, &without);
        // two parts, the first in the hole its copy cut, the second on the block: the pairs beside it as before
        let mut two = standing(part(), false);
        two.bodies.push(("on".into(), solid("on", block([0., 0., 15.], [4., 4., 4.]))));
        let (_, with, without) = found(&two);
        assert_eq!(with.contacts.iter().map(|c| c.from_cut).collect::<Vec<_>>(), [true, false]);
        same(&with, &without);
    }

    #[test]
    fn equal_faces_alone_prove_no_contact() {
        // seen in recorded requests: a plate on its own shifted copy, two cubes side by side with one shifted by 0.0346 mm,
        // a plug standing higher than the plate round it; and two bodies that overlap
        let plate = |at: [f64; 3]| block(at, [40., 20., 6.]);
        let cube = |at: [f64; 3]| block(at, [10., 10., 10.]);
        let cases = [
            ("a plate on its copy", plate([0., 0., 0.]), plate([3., 4., 6.]), Some(37. * 16.)),
            ("cubes side by side", cube([0., 0., 0.]), cube([10., 0.03460637513522617, 0.]), Some(10. * (10. - 0.03460637513522617))),
            ("overlapping cubes", cube([0., 0., 0.]), cube([5., 5., 5.]), None),
        ];
        for (how, a, b, area) in cases {
            let model = model(vec![("a", a), ("b", b)]);
            let (from, with, without) = found(&model);
            assert!(from.iter().all(Vec::is_empty), "{how}");
            same(&with, &without);
            match area {
                Some(area) => assert!((with.contacts[0].area.expect("the area") - area).abs() < 1e-9 * area, "{how}"),
                None => assert_eq!(with.overlaps, [(0, 1)], "{how}"),
            }
        }
    }
}
