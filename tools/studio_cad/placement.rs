// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! Worker protocol 9: an assembly of part instances (CAD document version 13, sections 4, 5, 7 and 9).
//!
//! Each part definition is replayed once, from scratch, as a part document's commands are. Each
//! instance's bodies are that replay's bodies placed by the kernel's rigid transform built from the
//! stored placement (an identity placement applies no transform), so the face numbering, the face
//! sources and the face table of a part definition serve every instance of it, with every reference
//! qualified by the instance (`<instance>:<reference>`). The worker never moves an instance: it
//! checks the assembly constraints against the stored placements, finds the touching and
//! overlapping pairs among every placed body, and builds one PLC of all of them.
use super::model::{Model, Place};
use super::{Error, FixedTemperature, document, features, faces, mesh_input, plc, replay_commands, sketch};
use document::{AssemblyConstraint, Document, Placement};
use kernel::api::record::Vec3;
use serde_json::{Map, Value, json};
use solidcraft_kernel as kernel;
use std::collections::{HashMap, HashSet};

/// The reply protocol of an assembly: 9 from version 13 section 9, 10 from stage 7c section 1.1 (the
/// patch of each contact), the same as a part document's.
pub const PROTOCOL: u32 = super::PROTOCOL;
/// The placement check's tolerances (version 13 section 5): of the model size, and in radians.
const PLACEMENT_REL: f64 = 1e-9;
const PLACEMENT_RAD: f64 = 1e-9;

/// The rigid motion of a placement: `x ↦ R x + t`, as the kernel's column-major 4x4 matrix
/// (`m[c]` is column `c`; the last column the translation).
#[derive(Clone, Copy, Debug)]
pub struct Motion {
    pub m: [[f64; 4]; 4],
}

impl Motion {
    /// The placement's motion, or `None` for the identity (no `translation` and no `rotation`):
    /// such an instance is not transformed at all (section 4). The axis is normalized first; a
    /// whole multiple of 90° about an axis along x, y or z has entries exactly 0, 1 or -1. The
    /// translation is scaled by the document unit.
    pub fn of(placement: Option<&Placement>, scale: f64) -> Option<Motion> {
        let p = placement?;
        if p.translation.is_none() && p.rotation.is_none() {
            return None;
        }
        let mut r = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
        if let Some(rot) = &p.rotation {
            let [x, y, z] = rot.axis;
            let len = (x * x + y * y + z * z).sqrt();
            let (x, y, z) = (x / len, y / len, z / len);
            let along_axis = [x, y, z].iter().filter(|v| **v == 0.).count() == 2;
            let (c, s) = if along_axis && rot.angle == 90. {
                (0., 1.)
            } else if along_axis && rot.angle == 180. {
                (-1., 0.)
            } else {
                let a = rot.angle.to_radians();
                (a.cos(), a.sin())
            };
            let t = 1. - c;
            // the columns R e_x, R e_y, R e_z (Rodrigues), as kernel::transform builds them
            r = [
                [t * x * x + c, t * x * y + s * z, t * x * z - s * y],
                [t * x * y - s * z, t * y * y + c, t * y * z + s * x],
                [t * x * z + s * y, t * y * z - s * x, t * z * z + c],
            ];
        }
        let [tx, ty, tz] = p.translation.unwrap_or([0., 0., 0.]);
        let m = [
            [r[0][0], r[0][1], r[0][2], 0.],
            [r[1][0], r[1][1], r[1][2], 0.],
            [r[2][0], r[2][1], r[2][2], 0.],
            [tx * scale, ty * scale, tz * scale, 1.],
        ];
        Some(Motion { m })
    }
    pub fn point(&self, p: Vec3) -> Vec3 {
        let m = &self.m;
        Vec3::new(
            m[0][0] * p.x + m[1][0] * p.y + m[2][0] * p.z + m[3][0],
            m[0][1] * p.x + m[1][1] * p.y + m[2][1] * p.z + m[3][1],
            m[0][2] * p.x + m[1][2] * p.y + m[2][2] * p.z + m[3][2],
        )
    }
    pub fn direction(&self, d: Vec3) -> Vec3 {
        let m = &self.m;
        Vec3::new(
            m[0][0] * d.x + m[1][0] * d.y + m[2][0] * d.z,
            m[0][1] * d.x + m[1][1] * d.y + m[2][1] * d.z,
            m[0][2] * d.x + m[1][2] * d.y + m[2][2] * d.z,
        )
    }
}

fn at(motion: Option<&Motion>, p: Vec3) -> Vec3 {
    motion.map_or(p, |m| m.point(p))
}
fn along(motion: Option<&Motion>, d: Vec3) -> Vec3 {
    motion.map_or(d, |m| m.direction(d))
}
/// A point or direction as written in a reply; a negative zero is written as 0.
fn v3(p: Vec3) -> [f64; 3] {
    [p.x + 0., p.y + 0., p.z + 0.]
}
fn dot(a: Vec3, b: Vec3) -> f64 {
    a.x * b.x + a.y * b.y + a.z * b.z
}
fn norm(a: Vec3) -> f64 {
    dot(a, a).sqrt()
}
fn cross(a: Vec3, b: Vec3) -> Vec3 {
    Vec3::new(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)
}
/// The angle between two directions in radians, from atan2 (exact near 0 and π).
fn angle(a: Vec3, b: Vec3) -> f64 {
    norm(cross(a, b)).atan2(dot(a, b))
}

/// The surface geometry a constraint reads (version 13 section 9): a plane's point and outward
/// unit normal, a cylinder's or cone's axis point and unit direction.
#[derive(Clone, Copy, Debug)]
pub enum Geometry {
    Plane { point: Vec3, normal: Vec3 },
    Axis { point: Vec3, axis: Vec3 },
}

impl Geometry {
    fn moved(&self, motion: Option<&Motion>) -> Geometry {
        match *self {
            Geometry::Plane { point, normal } => Geometry::Plane { point: at(motion, point), normal: along(motion, normal) },
            Geometry::Axis { point, axis } => Geometry::Axis { point: at(motion, point), axis: along(motion, axis) },
        }
    }
    fn json(&self) -> Value {
        match self {
            Geometry::Plane { point, normal } => json!({"point_mm": v3(*point), "normal": v3(*normal)}),
            Geometry::Axis { point, axis } => json!({"axis_point_mm": v3(*point), "axis": v3(*axis)}),
        }
    }
}

/// How far apart two faces of a contact lie: the distance between two planes, or for two cylinders
/// their axes' distance plus the difference of their radii; `None` for other surfaces.
fn separation(a: &kernel::Body, fa: usize, b: &kernel::Body, fb: usize) -> Option<f64> {
    use kernel::{FaceSurface as S, FaceSurfaceKind as K};
    match (kernel::face_surface_kind(a, fa), kernel::face_surface_kind(b, fb)) {
        (K::Analytic(S::Plane { normal, point: pa }), K::Analytic(S::Plane { point: pb, .. })) => {
            let n = normal.vec();
            Some((dot(pb - pa, n) / norm(n)).abs())
        }
        (K::Analytic(S::Cylinder { origin: oa, axis, radius: ra }), K::Analytic(S::Cylinder { origin: ob, radius: rb, .. })) => {
            let u = axis.vec() / norm(axis.vec());
            let r = ob - oa;
            Some(norm(r - u * dot(r, u)) + (ra - rb).abs())
        }
        _ => None,
    }
}

/// The geometry of each face of a part definition's body, in its own coordinates. A plane's
/// normal is turned outward by the face's normal at one of its interior points.
fn geometry(body: &kernel::Body) -> Result<Vec<Option<Geometry>>, Error> {
    use kernel::{FaceSurface as S, FaceSurfaceKind as K};
    // an inside point of each plane face only: the point orients its normal, and a curved face's is never read
    let plane = |f: usize| matches!(kernel::face_surface_kind(body, f), K::Analytic(S::Plane { .. }));
    let inside = plc::face_points_where(body, &plane).map_err(Error::from)?;
    (0..body.face_count())
        .map(|f| {
            Ok(match kernel::face_surface_kind(body, f) {
                K::Analytic(S::Plane { normal, point }) => {
                    let mut n = normal.vec();
                    let l = norm(n);
                    n = n / l;
                    if let Some(p) = inside.get(f).copied().flatten() {
                        if let Ok(Some(out)) = body.face_normal_at(f, p) {
                            if dot(out, n) < 0. {
                                n = n * -1.;
                            }
                        }
                    }
                    Some(Geometry::Plane { point, normal: n })
                }
                K::Analytic(S::Cylinder { origin, axis, .. }) => Some(Geometry::Axis { point: origin, axis: axis.vec() }),
                K::Analytic(S::Cone { apex, axis, .. }) => Some(Geometry::Axis { point: apex, axis: axis.vec() }),
                _ => None,
            })
        })
        .collect()
}

/// `--face-geometry` (cad_document_v16.md section 10): face-table rows carry their surface's geometry.
pub static FACE_GEOMETRY: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

/// The pairs of bodies whose interface state is `contact` (cad_document_v17.md section 11), by their IDs in name order,
/// set once from the request's document: their contacts carry their faces' surfaces (protocol 12, plc::contacts_json).
/// The document, not the kept model, holds them, as a change of an interface state changes no geometry.
pub static CONTACT_PAIRS: std::sync::OnceLock<std::collections::BTreeSet<(String, String)>> = std::sync::OnceLock::new();

/// Whether the pair of bodies `a` and `b` is in contact ([`CONTACT_PAIRS`]).
pub fn in_contact(a: &str, b: &str) -> bool {
    let key = if a <= b { (a.to_string(), b.to_string()) } else { (b.to_string(), a.to_string()) };
    CONTACT_PAIRS.get().is_some_and(|pairs| pairs.contains(&key))
}

/// Whether the request's document has a pair in contact.
pub fn any_in_contact() -> bool {
    CONTACT_PAIRS.get().is_some_and(|pairs| !pairs.is_empty())
}

/// What `--face-geometry` adds to version 13's geometry of face `face`: a cylinder's radius, a cone's half
/// angle, a sphere's centre and radius (the centre moved by `motion`).
fn added(body: &kernel::Body, face: usize, motion: Option<&Motion>) -> Option<Value> {
    use kernel::{FaceSurface as S, FaceSurfaceKind as K};
    match kernel::face_surface_kind(body, face) {
        K::Analytic(S::Cylinder { radius, .. }) => Some(json!({"radius_mm": radius})),
        K::Analytic(S::Cone { half_angle, .. }) => Some(json!({"half_angle_deg": half_angle.to_degrees()})),
        K::Analytic(S::Sphere { center, radius }) => Some(json!({"center_mm": v3(at(motion, center)), "radius_mm": radius})),
        _ => None,
    }
}

fn merged(base: Option<Value>, more: Option<Value>) -> Option<Value> {
    match (base, more) {
        (Some(Value::Object(mut a)), Some(Value::Object(b))) => {
            a.extend(b);
            Some(Value::Object(a))
        }
        (a, None) => a,
        (None, b) => b,
        (a, _) => a,
    }
}

/// Each face's geometry as a part reply gives it with `--face-geometry` (cad_document_v16.md section 10), in
/// the body's coordinates: version 13's plane and axis, with a cylinder's radius, a cone's half angle and a
/// sphere's centre and radius. Part and assembly rows give the same numbers for a face.
///
/// A plane's normal is the kernel's, which is the face's outward normal: [`geometry`] checks its side at an
/// interior point of the face (a kernel query each, seconds on a large part), and on every plane of the
/// corpus' 47 import documents (2,855) it already pointed out. The arithmetic is [`geometry`]'s, so the
/// numbers are the same as an assembly row's.
pub fn face_geometry(body: &kernel::Body) -> Result<Vec<Option<Value>>, Error> {
    use kernel::{FaceSurface as S, FaceSurfaceKind as K};
    Ok((0..body.face_count())
        .map(|f| {
            let base = match kernel::face_surface_kind(body, f) {
                K::Analytic(S::Plane { normal, point }) => {
                    let n = normal.vec();
                    Some(Geometry::Plane { point, normal: n / norm(n) })
                }
                K::Analytic(S::Cylinder { origin, axis, .. }) => Some(Geometry::Axis { point: origin, axis: axis.vec() }),
                K::Analytic(S::Cone { apex, axis, .. }) => Some(Geometry::Axis { point: apex, axis: axis.vec() }),
                _ => None,
            };
            merged(base.map(|g| g.json()), added(body, f, None))
        })
        .collect())
}

/// One instance body: its qualified ID, instance, part definition, body of the part and placement.
struct Placed<'a> {
    id: String,
    instance: &'a str,
    part: usize,
    body: usize,
    motion: Option<Motion>,
    solid: faces::Solid,
}

/// A part definition's replay (section 9).
struct Replayed {
    id: String,
    part: features::Part,
    geometry: Vec<Vec<Option<Geometry>>>,
    sketches: Value,
    points_mm: Value,
}

fn prefixed(e: Error, at: &str) -> Error {
    Error { path: e.path.map(|p| format!("{at}{p}")), ..e }
}

/// A reply per size, in the order of the sizes: a `taken` one where there is one, else `model` sampled at the next of
/// `requests`, kept in `kept` for next time.
pub fn model_replies(
    model: &Model,
    requests: &[plc::Request],
    taken: Vec<Option<Value>>,
    kept: &[Option<mesh_input::MeshInput>],
    fixed: &[FixedTemperature],
    others: &[String],
) -> Vec<Result<Value, Error>> {
    let mut fresh = requests.iter();
    let each = |(i, taken): (usize, Option<Value>)| match taken {
        Some(reply) => Ok(reply),
        None => {
            let reply = model.sampled(fresh.next().expect("a request for every size not kept"))?;
            if let Some(Some(kept)) = kept.get(i) {
                kept.keep(&reply, fixed, others);
            }
            Ok(reply)
        }
    };
    taken.into_iter().enumerate().map(each).collect()
}

/// The reply to an assembly document (protocol 9), or to a `--plc` request for one. `document::read`
/// has checked the grammar, the references, the limits of section 9 and the IDs (version 13 section
/// 11); the unresolved items, the constraint faces and placements and the meeting of bodies are
/// checked here. A `--plc` request gives one reply per size (`--h-list`), each kept in `kept` in the order of
/// the sizes, except where one stands for every size (a refusal before the sampling).
pub fn replay(doc: Document, requests: Option<Vec<plc::Request>>, kept: Vec<Option<mesh_input::MeshInput>>, place: Option<Place>) -> Result<Vec<Result<Value, Error>>, Error> {
    let request = requests.as_ref().and_then(|r| r.first().copied());
    let unit = doc.unit.clone();
    // version 16 section 4.2.4: the assembly's own files, which its part definitions' imports may name
    let files = doc.files.clone();
    let scale = document::unit_scale(&unit).ok_or("Unknown CAD unit")?;
    let instances = &doc.instances;
    let constraints = &doc.constraints;
    if request.is_some() {
        for (i, c) in constraints.iter().enumerate() {
            if !c.unresolved.is_empty() {
                return Err(Error::new("CAD_UNRESOLVED", format!("/constraints/{i}/unresolved"),
                    "Reselect unresolved constraint faces before meshing or solving"));
            }
        }
        for (i, c) in doc.conditions.iter().enumerate() {
            if !c.unresolved.is_empty() {
                return Err(Error::new("CAD_UNRESOLVED", format!("/conditions/{i}/unresolved"),
                    "Reselect unresolved boundary conditions before meshing or solving"));
            }
        }
    }
    // Conditions of a fixed temperature, by qualified face (version 6 section 6 per instance).
    let fixed: Vec<FixedTemperature> = doc
        .conditions
        .iter()
        .filter(|c| c.kind == "fixed_temperature")
        .flat_map(|c| c.faces.iter().map(|face| FixedTemperature { face: face.clone(), kelvin: c.kelvin.unwrap_or_default() }))
        .collect();
    let others: Vec<String> = doc.conditions.iter().filter(|c| c.kind != "fixed_temperature").flat_map(|c| c.faces.iter().cloned()).collect();
    // the sizes whose reply is kept; the replay is for the others
    let taken: Vec<Option<Value>> = (0..requests.as_ref().map_or(1, Vec::len))
        .map(|i| kept.get(i).and_then(Option::as_ref).and_then(|k| k.take(&fixed, &others)))
        .collect();
    if taken.iter().all(Option::is_some) {
        return Ok(taken.into_iter().flatten().map(Ok).collect());
    }
    let requests = requests.map(|r| r.into_iter().zip(&taken).filter(|(_, t)| t.is_none()).map(|(r, _)| r).collect::<Vec<_>>());
    // the model kept for another size, or for a change that is not of the geometry (model.rs)
    let sizes = super::face_sizes(&doc.conditions, scale)?;
    if let Some((place, mut model)) = place.as_ref().and_then(|p| Some((p, p.take(&fixed, &others, &sizes)?))) {
        match &requests {
            Some(requests) if model.is_meshable() => {
                let whole = model.is_suited() && model.is_prepared();
                if !model.is_suited() {
                    model.suit(|ids, kernels, meeting, find| contacts_suit(ids, kernels, meeting, find, constraints))?;
                }
                let mut replies = model_replies(&model, requests, taken, &kept, &fixed, &others);
                if !whole {
                    place.keep(&model, &mut replies);
                }
                return Ok(replies);
            }
            None => return Ok(vec![model.drawn()]),
            _ => {}
        }
    }
    let part_ids: Vec<String> = doc.parts.iter().map(|p| p.id.clone()).collect();
    // Each part definition replayed once (section 9), F counted times its instances and refused
    // above the limit with the assembly's running F.
    let mut replayed: Vec<Replayed> = Vec::with_capacity(doc.parts.len());
    let mut f_total = 0;
    for (k, part) in doc.parts.iter().enumerate() {
        let at = format!("/parts/{k}");
        let id = part.id.clone();
        let doc = part.document(&part.name, &unit, &files);
        let mut sketches = sketch::Sketches::default();
        let mut model = features::Features::new(&doc.commands);
        model.multiplier = instances.iter().filter(|i| i.part == id).count() as u64;
        model.base = f_total;
        model.time_limit = request.is_some().then_some(features::TIME_LIMIT);
        replay_commands(doc.commands, &doc.workplanes, &doc.files, scale, &mut model, &mut sketches).map_err(|e| prefixed(e, &at))?;
        f_total += model.estimate();
        let points_mm = json!(sketches.points_mm());
        let diagnostics = json!(sketches.diagnostics());
        let part = model.part().map_err(|e| prefixed(e, &at))?;
        let geometry = part.bodies.iter().map(|(_, s)| geometry(&s.body)).collect::<Result<_, _>>()?;
        replayed.push(Replayed { id, part, geometry, sketches: diagnostics, points_mm });
    }
    // Placement by the kernel's rigid transform (section 4).
    let mut placed: Vec<Placed> = Vec::new();
    for inst in instances.iter() {
        let k = part_ids.iter().position(|p| *p == inst.part).expect("checked above");
        let motion = Motion::of(inst.placement.as_ref(), scale);
        for (b, (body_id, solid)) in replayed[k].part.bodies.iter().enumerate() {
            let body = match &motion {
                None => solid.body.clone(),
                Some(m) => kernel::transform_matrix(&solid.body, m.m).map_err(|e| Error::coded("CAD_REPLAY", e.to_string()))?,
            };
            placed.push(Placed {
                id: format!("{}:{}", inst.id, body_id),
                instance: &inst.id,
                part: k,
                body: b,
                motion,
                solid: faces::Solid { body, sources: solid.sources.clone() },
            });
        }
    }
    let reference = |p: &Placed, n: usize| -> Option<String> {
        replayed[p.part].part.tables[p.body][n].reference.as_ref().map(|r| format!("{}:{}", p.instance, r))
    };
    let mut kelvin: HashMap<String, f64> = HashMap::new();
    let mut seen = HashSet::new();
    for c in &fixed {
        document::check((1.0..=2000.0).contains(&c.kelvin), "CAD_RANGE", "Fixed temperature must be between 1 and 2000 K")?;
        document::check(seen.insert(c.face.clone()), "CAD_CONDITION_OVERLAP", "Duplicate CAD boundary condition")?;
        kelvin.insert(c.face.clone(), c.kelvin);
    }
    let named: HashSet<String> = placed
        .iter()
        .flat_map(|p| (0..replayed[p.part].part.tables[p.body].len()).filter_map(move |n| reference(p, n)))
        .collect();
    super::faces::unresolved_conditions(&doc.conditions, &|f| named.contains(f))?;
    // Face tables per instance body: the part definition's table moved, references qualified,
    // with the surface geometry in the part definition's coordinates and placed (section 9).
    let mut out = Vec::with_capacity(placed.len());
    let mut tables: Vec<Vec<(usize, Option<String>, f64)>> = Vec::with_capacity(placed.len());
    // Each body's measure and void count, the slow kernel calls of its entry, asked of every body at once on up to as
    // many threads as the machine has cores (plc::each_at_once); each answers the same on any thread, and they are read
    // in the bodies' order, so the reply is the one the calls made one after another give, a refusal included.
    let asked = plc::each_at_once(placed.len(), |k| {
        let p = &placed[k];
        let own = replayed[p.part].part.bodies[p.body].0.as_str();
        let measure = features::measured(&p.solid.body, replayed[p.part].part.imports.contains_key(own).then_some(own));
        (measure, crate::region::void_count(&p.solid.body))
    });
    for (p, (measure, voids)) in placed.iter().zip(asked) {
        let table = &replayed[p.part].part.tables[p.body];
        let geom = &replayed[p.part].geometry[p.body];
        let mut rows = Vec::with_capacity(table.len());
        let mut index = Vec::with_capacity(table.len());
        for (n, f) in table.iter().enumerate() {
            let r = reference(p, n);
            let c = f.centroid_mm;
            let mut row = json!({"index": f.index, "reference": r, "sources": f.sources, "area_mm2": f.area_mm2,
                "centroid_mm": v3(at(p.motion.as_ref(), Vec3::new(c[0], c[1], c[2]))),
                "kelvin": r.as_ref().and_then(|r| kelvin.get(r)).copied(), "surface": f.surface});
            if f.spline_edges > 0 {
                row["spline_edges"] = json!(f.spline_edges);
            }
            if let Some(g) = geom[f.index] {
                row["geometry"] = g.json();
                row["placed_geometry"] = g.moved(p.motion.as_ref()).json();
            }
            rows.push(row);
            index.push((f.index, r, f.area_mm2));
        }
        let measure = measure?;
        let mut entry = json!({"id": p.id, "instance": p.instance, "part": replayed[p.part].id, "measure": measure, "face_table": rows});
        if let Some(import) = replayed[p.part].part.imports.get(&replayed[p.part].part.bodies[p.body].0) {
            entry["import"] = import.clone();
        }
        if let Some(repairs) = replayed[p.part].part.repairs.get(&replayed[p.part].part.bodies[p.body].0) {
            entry["repairs"] = json!(repairs);
        }
        if let Some(tests) = replayed[p.part].part.accepted.get(&replayed[p.part].part.bodies[p.body].0) {
            entry["accepted"] = tests.clone();
        }
        entry["voids"] = json!(voids);
        if let Some(done) = replayed[p.part].part.defeatures.get(&replayed[p.part].part.bodies[p.body].0) {
            entry["defeatures"] = json!(done);
        }
        out.push(entry);
        tables.push(index);
    }
    let ids: Vec<&str> = placed.iter().map(|p| p.id.as_str()).collect();
    let kernels: Vec<&kernel::Body> = placed.iter().map(|p| &p.solid.body).collect();
    let name = |body: usize, face: usize| -> String {
        let n = tables[body].iter().position(|f| f.0 == face);
        match n.and_then(|n| tables[body][n].1.clone()) {
            Some(reference) => reference,
            None => format!("?{}/{}", ids[body], n.unwrap_or(face)),
        }
    };
    // The face of a qualified reference: (placed body, kernel face).
    let find = |reference: &str| -> Option<(usize, usize)> {
        tables.iter().enumerate().find_map(|(b, t)| t.iter().find(|f| f.1.as_deref() == Some(reference)).map(|f| (b, f.0)))
    };
    let geometry_of = |b: usize, face: usize| -> Option<Geometry> {
        let p = &placed[b];
        replayed[p.part].geometry[p.body][face].map(|g| g.moved(p.motion.as_ref()))
    };
    // Section 5: a run needs a determined assembly (document::constraints: the diagnostics
    // Studio gives, from the stored placements and the part definitions' face geometry), then each
    // constraint's faces suit its kind and the stored placements satisfy it.
    let determined = |out: &[Value]| -> Result<(), Error> {
        let geometry = document::constraints::face_geometry(&json!({"bodies": out}))?;
        document::constraints::check_determined(&doc, &geometry)?;
        // each constraint's faces suit its kind, then the stored placements satisfy it
        let mut checked: Vec<(&AssemblyConstraint, [(usize, usize); 2])> = Vec::new();
        for (i, c) in constraints.iter().enumerate() {
            if c.kind == "fixed" {
                continue;
            }
            let want = if c.kind == "mate" { ["plane"].as_slice() } else { ["cylinder", "cone"].as_slice() };
            let mut faces_at = [(0, 0); 2];
            for (j, face) in c.faces.iter().enumerate().take(2) {
                let (b, f) = find(face).ok_or_else(|| Error::new("CAD_REF_UNRESOLVED", format!("/constraints/{i}/faces/{j}"), "The face is not in the model"))?;
                let surface = faces::surface(kernels[b], f);
                let surface = if surface == "bspline" { "other" } else { surface };
                if !want.contains(&surface) {
                    return Err(Error::coded("CAD_ASSEMBLY_FACE", "A constraint names a face whose surface does not suit it.")
                        .with_params(json!({"constraint": c.id, "face": face, "surface": surface})));
                }
                faces_at[j] = (b, f);
            }
            checked.push((c, faces_at));
        }
        let size = {
            let mut lo = [f64::INFINITY; 3];
            let mut hi = [f64::NEG_INFINITY; 3];
            for b in &kernels {
                if let Ok(q) = b.exact_bounds() {
                    for (k, (a, z)) in [(q.min.x, q.max.x), (q.min.y, q.max.y), (q.min.z, q.max.z)].into_iter().enumerate() {
                        lo[k] = lo[k].min(a);
                        hi[k] = hi[k].max(z);
                    }
                }
            }
            ((hi[0] - lo[0]).powi(2) + (hi[1] - lo[1]).powi(2) + (hi[2] - lo[2]).powi(2)).sqrt()
        };
        for (c, [(ba, fa), (bb, fb)]) in &checked {
            let (ga, gb) = (geometry_of(*ba, *fa), geometry_of(*bb, *fb));
            let (mm, rad) = match (ga, gb) {
                (Some(Geometry::Plane { point: pa, normal: na }), Some(Geometry::Plane { point: pb, normal: nb })) => {
                    let offset = c.offset.unwrap_or(0.) * scale;
                    ((dot(pb - pa, na) - offset).abs(), angle(nb, na * -1.))
                }
                (Some(Geometry::Axis { point: pa, axis: aa }), Some(Geometry::Axis { point: pb, axis: ab })) => {
                    let a = aa / norm(aa);
                    let r = pb - pa;
                    let off = r - a * dot(r, a);
                    let t = angle(aa, ab);
                    (norm(off), t.min(std::f64::consts::PI - t))
                }
                _ => return Err(Error::coded("CAD_REPLAY", "A constraint face has no geometry")),
            };
            if mm > PLACEMENT_REL * size || rad > PLACEMENT_RAD {
                return Err(Error::coded("CAD_ASSEMBLY_PLACEMENT", "A stored placement does not satisfy an assembly constraint.")
                    .with_params(json!({"reason": "residual", "constraint": c.id, "residual_mm": mm, "residual_deg": rad.to_degrees()})));
            }
        }
        Ok(())
    };
    if request.is_some() {
        determined(&out)?;
    }
    // Contacts and overlaps among every placed body (sections 7 and 9).
    // An assembly's bodies take no region route yet: regions of an assembly are planned (version 16
    // section 6.1), and a part definition's region is placed as its instance's other bodies are.
    let mut meeting = plc::meeting(&kernels, &vec![Vec::new(); kernels.len()], &[])?;
    meeting.size_faces(&super::face_sizes(&doc.conditions, scale)?, &kernels.iter().map(|b| b.face_count()).collect::<Vec<_>>(), &name);
    let mut reply = json!({"ok": true, "protocol": PROTOCOL, "kernel_commit": env!("SOLIDCRAFT_REVISION"), "kind": "assembly"});
    reply["parts"] = json!(replayed.iter().map(|r| json!({"id": r.id, "sketches": r.sketches, "points_mm": r.points_mm,
        "unresolved_sources": r.part.unresolved_sources})).collect::<Vec<_>>());
    reply["unresolved_sources"] = json!(replayed.iter().flat_map(|r| r.part.unresolved_sources.iter().map(move |s| format!("{}:{}", r.id, s))).collect::<Vec<_>>());
    let prescribed: Map<String, Value> = fixed.iter().map(|c| (c.face.clone(), json!(format!("{} K", c.kelvin)))).collect();
    reply["prescribed_temperature"] = Value::Object(prescribed);
    for (k, b) in out.iter_mut().enumerate() {
        for (face, covered, whole) in plc::covered(&meeting, k) {
            if let Some(n) = tables[k].iter().position(|f| f.0 == face) {
                b["face_table"][n]["exposed_area_mm2"] = json!(plc::exposed(tables[k][n].2, covered, whole));
            }
        }
    }
    // Version 6 section 8 and version 13 sections 7 and 11: overlaps, then contacts that cannot be computed or meshed, then a
    // mate's contact, then the PLC. A plain replay leaves the questions of the contacts to the first `--plc` request on its
    // model.
    if requests.is_some() {
        if let Some(&(i, j)) = meeting.overlaps.first() {
            let mut params = json!({"reason": "overlap", "bodies": [ids[i], ids[j]]});
            if placed[i].instance != placed[j].instance {
                params["instances"] = json!([placed[i].instance, placed[j].instance]);
            }
            return Err(Error::coded("CAD_MESH_UNSUPPORTED", "Two bodies overlap; join, cut or move them before meshing.").with_params(params));
        }
        contacts_suit(&ids, &kernels, &mut meeting, &find, constraints)?;
    }
    let meshable = requests.is_some()
        || (constraints.iter().all(|c| c.unresolved.is_empty()) && f_total <= features::TIME_LIMIT && meeting.overlaps.is_empty() && determined(&out).is_ok());
    reply["bodies"] = json!(out);
    // each body as its part definition has it, once: a body that is not moved is that
    let mut own: HashMap<(usize, usize), usize> = HashMap::new();
    for (k, p) in placed.iter().enumerate().filter(|(_, p)| p.motion.is_none()) {
        own.entry((p.part, p.body)).or_insert(k);
    }
    let mut unplaced: Vec<kernel::Body> = Vec::new();
    let mut before = Vec::with_capacity(placed.len());
    for p in &placed {
        let at = *own.entry((p.part, p.body)).or_insert_with(|| {
            unplaced.push(replayed[p.part].part.bodies[p.body].1.body.clone());
            placed.len() + unplaced.len() - 1
        });
        before.push((at, p.motion.map(|m| m.m)));
    }
    let model = Model::new(reply, &ids, &kernels, meeting, &name, &|_| false, true).placed(unplaced, before, requests.is_some()).meshable(meshable);
    if let (Some(place), true) = (&place, requests.is_some()) {
        place.keep_before_sampling(&model);
    }
    let mut replies = match &requests {
        Some(requests) => model_replies(&model, requests, taken, &kept, &fixed, &others),
        None => vec![model.drawn()],
    };
    if let Some(place) = place {
        place.keep(&model, &mut replies);
    }
    Ok(replies)
}

/// Whether the contacts of an assembly's bodies suit the meshing and its constraints, `find` giving the body and face of a
/// reference: each can be computed, its two sides are one surface within the merge distance, and the faces of each mate
/// with offset 0 touch.
fn contacts_suit(
    ids: &[&str],
    kernels: &[&kernel::Body],
    meeting: &mut plc::Meeting,
    find: &dyn Fn(&str) -> Option<(usize, usize)>,
    constraints: &[AssemblyConstraint],
) -> Result<(), Error> {
    let contact = |c: &plc::Contact| plc::contact_refused([ids[c.a], ids[c.b]], None);
    if let Some(c) = meeting.contacts.iter().find(|c| c.area.is_none()) {
        return Err(contact(c));
    }
    // Version 16 section 6.3: a contact on free-form faces is measured, and refused where they are not the same.
    if let Some((at, areas)) = meeting.measure(kernels, &|_| false) {
        let c = &meeting.contacts[at];
        return Err(plc::contact_refused([ids[c.a], ids[c.b]], Some(plc::Mismatch::Area(areas))));
    }
    // Section 7: a contact meshes only where its two faces lie within the PLC's merge distance
    // (1e-9 of the largest body's size, at least 1e-9 mm: sample.rs's point pool), the placement
    // check's tolerance; a gap or a penetration beyond it would give facets that cross or a
    // region that leaks, so it is refused here as the contact it is.
    let merge = kernels.iter().map(|b| b.size()).fold(0., f64::max) * 1e-9;
    let merge = merge.max(1e-9);
    if let Some(c) = meeting.contacts.iter().find(|c| {
        c.pieces_a.iter().any(|p| separation(kernels[c.a], p.face, kernels[c.b], p.other).is_some_and(|d| d > merge))
    }) {
        return Err(contact(c));
    }
    // Section 5, after the overlaps and contacts of section 7 (section 11): a mate with offset 0
    // whose faces are not found touching.
    for (i, c) in constraints.iter().enumerate() {
        if c.kind != "mate" || c.offset.unwrap_or(0.) != 0. {
            continue;
        }
        let at = |j: usize| c.faces.get(j).and_then(|f| find(f)).ok_or_else(|| Error::new("CAD_REF_UNRESOLVED", format!("/constraints/{i}/faces/{j}"), "The face is not in the model"));
        let ((ba, fa), (bb, fb)) = (at(0)?, at(1)?);
        let touching = meeting.contacts.iter().any(|t| {
            (t.a == ba && t.b == bb && t.pieces_a.iter().any(|p| p.face == fa) && t.pieces_b.iter().any(|p| p.face == fb))
                || (t.a == bb && t.b == ba && t.pieces_a.iter().any(|p| p.face == fb) && t.pieces_b.iter().any(|p| p.face == fa))
        });
        if !touching {
            return Err(Error::coded("CAD_ASSEMBLY_PLACEMENT", "The faces of a mate are not found touching.")
                .with_params(json!({"reason": "contact", "constraint": c.id, "faces": c.faces})));
        }
    }
    Ok(())
}

/// What `--face-geometry` adds to the rows of an assembly's body `entry`, `body` before its placement by `motion`.
pub fn add_geometry(body: &kernel::Body, motion: Option<&Motion>, entry: &mut Value) {
    for row in entry["face_table"].as_array_mut().into_iter().flatten() {
        let Some(f) = row["index"].as_u64().and_then(|f| usize::try_from(f).ok()) else { continue };
        for (key, motion) in [("geometry", None), ("placed_geometry", motion)] {
            if let Some(g) = merged(row.get(key).cloned(), added(body, f, motion)) {
                row[key] = g;
            }
        }
    }
}
