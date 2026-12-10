// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! The feature steps of a replay (contract version 5, sections 6, 7 and 10): extrusions with the
//! `new`, `join`, `cut` and `intersect` operations, revolves, holes and booleans, the bodies they
//! make, change and consume, the face sources of every body, and the reply.
//!
//! The model is built while the command loop runs, so that a later sketch can lie on a face of
//! it. Each body keeps the document sources of its faces from the kernel's exact history
//! (faces.rs); references are derived from those sources only.
use super::{Error, FixedTemperature, PROTOCOL, blend, faces, length, plc, register, require, step};
use crate::document::{BooleanOperation, Command, Edge, FileEntry, HoleDepth, Operation, Unresolved, check};
use crate::planes::{self, FaceLookup, FaceRole, FeatureFrame, Frames};
use crate::sketch::{self, Curve, Entry, Sketches};
use faces::{Owners, Solid, refuse};
use kernel::BoolOp;
use kernel::api::{
    OpKind,
    record::{Loop2, Plane, Region2, Seg2, Vec2},
};
use serde_json::{Value, json};
use solidcraft_kernel as kernel;
use std::collections::{BTreeSet, HashMap, HashSet};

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

impl Features {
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
            ..Features::default()
        }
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
            let feature = match parts.as_slice() {
                [f, "cap" | "wall" | "floor" | "face" | "round" | "bevel", _] => f.to_string(),
                [s, ..] => match self.owners.feature_of.get(*s) {
                    Some(f) => f.clone(),
                    None => return FaceLookup::Unresolved,
                },
                [] => return FaceLookup::Unresolved,
            };
            let extrude = self.kinds.get(&feature) == Some(&"extrude");
            let role = match parts.as_slice() {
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
        self.place(&body, operation, tools).map_err(|e| at(&path, e))?;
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
        // Through: past the far side of the body's box, measured against the plane normal.
        let reach = match floor {
            Some(d) => d,
            None => {
                let b = target.body.exact_bounds().map_err(|e| e.to_string())?;
                let n = planes::normal(&plane);
                let o = plane.origin;
                let mut lowest = f64::INFINITY;
                for x in [b.min.x, b.max.x] {
                    for y in [b.min.y, b.max.y] {
                        for z in [b.min.z, b.max.z] {
                            lowest = lowest.min((x - o.x) * n.x + (y - o.y) * n.y + (z - o.z) * n.z);
                        }
                    }
                }
                let size = (b.max.x - b.min.x)
                    .hypot(b.max.y - b.min.y)
                    .hypot(b.max.z - b.min.z);
                (-lowest).max(0.) + 0.01 * size.max(1.)
            }
        };
        let mut tools = Vec::with_capacity(entry.solved.points.len());
        for (point, centre) in &entry.solved.points {
            let region = Region2 {
                outer: Loop2::circle(*centre, radius),
                holes: Vec::new(),
            };
            let bodies = kernel::extrude(&plane, std::slice::from_ref(&region), -reach, 0.)
                .map_err(|e| {
                    at(
                        &path,
                        refuse("CAD_HOLE", "kernel", format!("The CAD kernel refused the hole: {e}")),
                    )
                })?;
            let body = faces::one_piece(bodies, "CAD_HOLE").map_err(|e| at(&path, e))?;
            let cap = |end: bool| (!end && floor.is_some()).then(|| format!("{id}/floor/{point}"));
            let wall = |_: usize| Some(format!("{id}/wall/{point}"));
            tools.push(faces::swept(body, &cap, &wall).map_err(|e| at(&path, e))?);
        }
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
    /// faces is one group.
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
    ) -> Result<(), Error> {
        let path = format!("/commands/{index}");
        register(ids, &id)?;
        register(ids, &body)?;
        let entry = files
            .iter()
            .find(|f| f.id == file)
            .ok_or_else(|| Error::new("CAD_ID_UNKNOWN", format!("{path}/file"), "Unknown file"))?;
        let positions: Vec<usize> = occurrence.iter().map(|&p| p as usize).collect();
        let imported = step::import(&entry.text, item, &positions).map_err(|e| at(&path, e))?;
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
        self.imports.insert(
            body.clone(),
            json!({"file": file, "item": item, "occurrence": occurrence, "repaired": imported.repaired}),
        );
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
        self.apply(&body, op, taken, "CAD_BOOLEAN")
            .map_err(|e| at(&path, e))?;
        self.bodies.retain(|(b, _)| !tools.contains(b));
        Ok(())
    }

    /// The reply of the model: every body with its measure, face table and display mesh, or, for
    /// meshing, the planar boundary of the one body (contract section 10).
    pub fn build(
        self,
        sketches: &Sketches,
        conditions: &[FixedTemperature],
        pending: Vec<(usize, usize, &Unresolved)>,
        request: Option<plc::Request>,
    ) -> Result<Value, Error> {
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
        for ((id, solid), table) in bodies.iter().zip(&tables) {
            let measure = kernel::measure(&solid.body)
                .map_err(|e| Error::coded("CAD_EXTRUDE", e.to_string()))?;
            check(
                measure.measured_by == "smlib" && measure.volume > 0.,
                "CAD_EXTRUDE",
                "SolidCore mass properties unavailable",
            )?;
            let mut entry = json!({"id":id,"measure":measure,"face_table":table});
            if let Some(import) = self.imports.get(*id) {
                entry["import"] = import.clone();
            }
            out.push(entry);
        }
        // Protocol 5: the touching pairs and the exposed part of each face (contract version 6,
        // section 5). A face's `?<body>/<n>` tag is its position in its body's face table.
        let kernels: Vec<&kernel::Body> = bodies.iter().map(|(_, s)| &s.body).collect();
        let ids: Vec<&str> = bodies.iter().map(|(b, _)| *b).collect();
        let meeting = plc::meeting(&kernels)?;
        let name = |body: usize, face: usize| -> String {
            let n = tables[body].iter().position(|f| f.index == face);
            match n.and_then(|n| tables[body][n].reference.clone()) {
                Some(reference) => reference,
                None => format!("?{}/{}", ids[body], n.unwrap_or(face)),
            }
        };
        reply["contacts"] = plc::contacts_json(&meeting, &ids, &name);
        for (k, b) in out.iter_mut().enumerate() {
            for (face, covered) in plc::covered(&meeting, k) {
                if let Some(n) = tables[k].iter().position(|f| f.index == face) {
                    let exposed = (tables[k][n].area_mm2 - covered).max(0.);
                    // A covered face reads 0; rounding of the two exact integrals is clipped.
                    let exposed = if exposed <= 1e-9 * tables[k][n].area_mm2 { 0. } else { exposed };
                    b["face_table"][n]["exposed_area_mm2"] = json!(exposed);
                }
            }
        }
        if request.is_some() {
            // Contract version 6 section 8: overlapping volumes, then contact areas the worker
            // cannot compute, are refused before meshing.
            if let Some(&(i, j)) = meeting.overlaps.first() {
                return Err(Error::coded("CAD_MESH_UNSUPPORTED", "Two bodies overlap; join, cut or move them before meshing.")
                    .with_params(json!({"reason":"overlap","bodies":[ids[i], ids[j]]})));
            }
            let other = |c: &plc::Contact| {
                c.pieces_a.iter().any(|p| faces::freeform(kernels[c.a], p.face))
                    || c.pieces_b.iter().any(|p| faces::freeform(kernels[c.b], p.face))
            };
            if let Some(c) = meeting.contacts.iter().find(|c| c.area.is_none() || other(c)) {
                return Err(Error::coded("CAD_MESH_UNSUPPORTED", "The contact area of two bodies cannot be computed.")
                    .with_params(json!({"reason":"contact","bodies":[ids[c.a], ids[c.b]]})));
            }
            let refuse = |face: String| {
                Error::coded("CAD_MESH_UNSUPPORTED", format!("The worker cannot sample face {face} for meshing."))
                    .with_params(json!({"reason":"surface","face":face}))
            };
            // PLC version 2 (contract version 6, section 8), curved edges and faces sampled.
            let request = request.expect("a meshing request");
            let sizing = plc::Sizing { h: request.h_mm, tolerance: request.curve_tolerance_mm };
            return match plc::plc(&ids, &kernels, &meeting, &name, sizing)? {
                Ok(built) => {
                    reply["bodies"] = json!(out);
                    reply["plc"] = built;
                    Ok(reply)
                }
                Err(plc::Unsampled(k, face)) => Err(refuse(name(k, face))),
            };
        }
        for ((_, solid), b) in bodies.iter().zip(out.iter_mut()) {
            let mesh = solid
                .body
                .mesh(&kernel::MeshTolerance::chord(0.01))
                .map_err(|e| e.to_string())?;
            b["mesh"] = json!({"vertices_mm":mesh.positions,"triangles":mesh.triangles,"owners":mesh.tri_face,
                "edges_mm":mesh.edges,"edge_faces":mesh.edge_faces});
        }
        reply["bodies"] = json!(out);
        Ok(reply)
    }
}
