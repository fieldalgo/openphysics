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
use super::{Error, FixedTemperature, document, features, faces, plc, replay_commands, sketch};
use kernel::api::record::Vec3;
use serde::Deserialize;
use serde_json::{Map, Value, json};
use solidcraft_kernel as kernel;
use std::collections::{HashMap, HashSet};

/// The reply protocol of an assembly (version 13 section 9); a part document's stays 8.
pub const PROTOCOL: u32 = 9;
/// Instances, part definitions and bodies an assembly may have (version 13 section 9).
const MAX_INSTANCES: usize = 64;
const MAX_PARTS: usize = 32;
const MAX_BODIES: usize = 256;
/// The placement check's tolerances (version 13 section 5): of the model size, and in radians.
const PLACEMENT_REL: f64 = 1e-9;
const PLACEMENT_RAD: f64 = 1e-9;

/// A stored placement (version 13 section 4), as written.
#[derive(Deserialize, Clone, Default)]
#[serde(deny_unknown_fields)]
pub struct Placement {
    pub translation: Option<[f64; 3]>,
    pub rotation: Option<Rotation>,
}
#[derive(Deserialize, Clone)]
#[serde(deny_unknown_fields)]
pub struct Rotation {
    pub axis: [f64; 3],
    pub angle: f64,
}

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

/// The geometry of each face of a part definition's body, in its own coordinates. A plane's
/// normal is turned outward by the face's normal at one of its interior points.
fn geometry(body: &kernel::Body) -> Result<Vec<Option<Geometry>>, Error> {
    use kernel::{FaceSurface as S, FaceSurfaceKind as K};
    let inside = plc::face_points(body).map_err(Error::from)?;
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

#[derive(Deserialize)]
struct RawInstance {
    id: String,
    #[allow(dead_code)]
    name: Option<String>,
    part: String,
    placement: Option<Placement>,
}
#[derive(Deserialize)]
struct RawConstraint {
    id: String,
    kind: String,
    #[allow(dead_code)]
    instance: Option<String>,
    #[serde(default)]
    faces: Vec<String>,
    offset: Option<f64>,
    #[serde(default)]
    unresolved: Vec<Value>,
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

/// The reply to an assembly document (protocol 9), or to a `--plc` request for one.
pub fn replay(raw: &Value, request: Option<plc::Request>) -> Result<Value, Error> {
    let get = |k: &str| raw.get(k).cloned().unwrap_or(Value::Null);
    let unit = raw["unit"].as_str().unwrap_or("").to_string();
    let scale = document::unit_scale(&unit).ok_or("Unknown CAD unit")?;
    let parts: Vec<Value> = serde_json::from_value(get("parts")).map_err(|e| Error::new("CAD_SCHEMA", "/parts", e.to_string()))?;
    let instances: Vec<RawInstance> =
        serde_json::from_value(get("instances")).map_err(|e| Error::new("CAD_SCHEMA", "/instances", e.to_string()))?;
    let constraints: Vec<RawConstraint> =
        serde_json::from_value(get("constraints")).map_err(|e| Error::new("CAD_SCHEMA", "/constraints", e.to_string()))?;
    let conditions: Vec<Value> = serde_json::from_value(get("conditions")).unwrap_or_default();
    // Section 9: instances, then part definitions (the bodies after the replay, below).
    let limit = |reason: &str, count: usize, limit: usize| {
        Error::coded("CAD_ASSEMBLY_LIMIT", format!("The assembly has too many {reason}."))
            .with_params(json!({"reason": reason, "count": count, "limit": limit}))
    };
    if instances.is_empty() || instances.len() > MAX_INSTANCES {
        return Err(limit("instances", instances.len(), MAX_INSTANCES));
    }
    if parts.len() > MAX_PARTS {
        return Err(limit("parts", parts.len(), MAX_PARTS));
    }
    let part_ids: Vec<String> = parts.iter().map(|p| p["id"].as_str().unwrap_or("").to_string()).collect();
    for (i, inst) in instances.iter().enumerate() {
        if !part_ids.contains(&inst.part) {
            return Err(Error::new("CAD_ID_UNKNOWN", format!("/instances/{i}/part"), "Unknown part definition"));
        }
    }
    if request.is_some() {
        for (i, c) in constraints.iter().enumerate() {
            if !c.unresolved.is_empty() {
                return Err(Error::new("CAD_UNRESOLVED", format!("/constraints/{i}/unresolved"),
                    "Reselect unresolved constraint faces before meshing or solving"));
            }
        }
        for (i, c) in conditions.iter().enumerate() {
            if c["unresolved"].as_array().is_some_and(|u| !u.is_empty()) {
                return Err(Error::new("CAD_UNRESOLVED", format!("/conditions/{i}/unresolved"),
                    "Reselect unresolved boundary conditions before meshing or solving"));
            }
        }
    }
    // Each part definition replayed once (section 9), F counted times its instances and refused
    // above the limit with the assembly's running F.
    let mut replayed: Vec<Replayed> = Vec::with_capacity(parts.len());
    let mut f_total = 0;
    for (k, part) in parts.iter().enumerate() {
        let at = format!("/parts/{k}");
        let id = part_ids[k].clone();
        let mut part_doc = json!({"format": "openphysics-cad", "version": document::VERSION, "name": part["name"].clone(),
            "unit": unit, "next_id": part["next_id"].clone(), "files": part["files"].clone(),
            "workplanes": part["workplanes"].clone(), "commands": part["commands"].clone(),
            "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []});
        if part_doc["name"].as_str().is_none_or(str::is_empty) {
            part_doc["name"] = json!(id);
        }
        let doc = document::read(part_doc.to_string().as_bytes()).map_err(|e| prefixed(e, &at))?;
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
    for inst in &instances {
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
    if placed.len() > MAX_BODIES {
        return Err(limit("bodies", placed.len(), MAX_BODIES));
    }
    // Conditions of a fixed temperature, by qualified face (version 6 section 6 per instance).
    let fixed: Vec<FixedTemperature> = conditions
        .iter()
        .filter(|c| c["kind"] == "fixed_temperature")
        .flat_map(|c| {
            let kelvin = c["kelvin"].as_f64().unwrap_or_default();
            c["faces"].as_array().into_iter().flatten().filter_map(|f| f.as_str()).map(move |f| FixedTemperature { face: f.to_string(), kelvin })
        })
        .collect();
    let others: Vec<String> = conditions
        .iter()
        .filter(|c| c["kind"] != "fixed_temperature")
        .flat_map(|c| c["faces"].as_array().into_iter().flatten().filter_map(|f| f.as_str().map(str::to_string)).collect::<Vec<_>>())
        .collect();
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
    for face in fixed.iter().map(|c| &c.face).chain(&others) {
        if !named.contains(face) {
            return Err(Error::coded("CAD_REF_UNRESOLVED", "CAD boundary reference does not resolve to one face"));
        }
    }
    // Face tables per instance body: the part definition's table moved, references qualified,
    // with the surface geometry in the part definition's coordinates and placed (section 9).
    let mut out = Vec::with_capacity(placed.len());
    let mut tables: Vec<Vec<(usize, Option<String>, f64)>> = Vec::with_capacity(placed.len());
    for p in &placed {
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
            if let Some(g) = geom[f.index] {
                row["geometry"] = g.json();
                row["placed_geometry"] = g.moved(p.motion.as_ref()).json();
            }
            rows.push(row);
            index.push((f.index, r, f.area_mm2));
        }
        let measure = kernel::measure(&p.solid.body).map_err(|e| Error::coded("CAD_EXTRUDE", e.to_string()))?;
        document::check(measure.measured_by == "smlib" && measure.volume > 0., "CAD_EXTRUDE", "SolidCore mass properties unavailable")?;
        let mut entry = json!({"id": p.id, "instance": p.instance, "part": replayed[p.part].id, "measure": measure, "face_table": rows});
        if let Some(import) = replayed[p.part].part.imports.get(&replayed[p.part].part.bodies[p.body].0) {
            entry["import"] = import.clone();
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
    // Section 5: each constraint's faces suit its kind, then the stored placements satisfy it.
    let checked: Vec<(&RawConstraint, usize, [(usize, usize); 2])> = if request.is_some() {
        let mut list = Vec::new();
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
            list.push((c, i, faces_at));
        }
        list
    } else {
        Vec::new()
    };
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
    for (c, _, [(ba, fa), (bb, fb)]) in &checked {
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
    // Contacts and overlaps among every placed body (sections 7 and 9).
    let meeting = plc::meeting(&kernels)?;
    let mut reply = json!({"ok": true, "protocol": PROTOCOL, "kernel_commit": env!("SOLIDCRAFT_REVISION"), "kind": "assembly"});
    reply["parts"] = json!(replayed.iter().map(|r| json!({"id": r.id, "sketches": r.sketches, "points_mm": r.points_mm,
        "unresolved_sources": r.part.unresolved_sources})).collect::<Vec<_>>());
    reply["unresolved_sources"] = json!(replayed.iter().flat_map(|r| r.part.unresolved_sources.iter().map(move |s| format!("{}:{}", r.id, s))).collect::<Vec<_>>());
    let prescribed: Map<String, Value> = fixed.iter().map(|c| (c.face.clone(), json!(format!("{} K", c.kelvin)))).collect();
    reply["prescribed_temperature"] = Value::Object(prescribed);
    reply["contacts"] = plc::contacts_json(&meeting, &ids, &name);
    for (k, b) in out.iter_mut().enumerate() {
        for (face, covered) in plc::covered(&meeting, k) {
            if let Some(n) = tables[k].iter().position(|f| f.0 == face) {
                let area = tables[k][n].2;
                let exposed = (area - covered).max(0.);
                let exposed = if exposed <= 1e-9 * area { 0. } else { exposed };
                b["face_table"][n]["exposed_area_mm2"] = json!(exposed);
            }
        }
    }
    if let Some(request) = request {
        // Section 5: a mate with offset 0 whose faces are not found touching.
        for (c, _, [(ba, fa), (bb, fb)]) in &checked {
            if c.kind != "mate" || c.offset.unwrap_or(0.) != 0. {
                continue;
            }
            let touching = meeting.contacts.iter().any(|t| {
                (t.a == *ba && t.b == *bb && t.pieces_a.iter().any(|p| p.face == *fa) && t.pieces_b.iter().any(|p| p.face == *fb))
                    || (t.a == *bb && t.b == *ba && t.pieces_a.iter().any(|p| p.face == *fb) && t.pieces_b.iter().any(|p| p.face == *fa))
            });
            if !touching {
                return Err(Error::coded("CAD_ASSEMBLY_PLACEMENT", "The faces of a mate are not found touching.")
                    .with_params(json!({"reason": "contact", "constraint": c.id, "faces": c.faces})));
            }
        }
        // Version 6 section 8 and version 13 section 7: overlaps, then contacts that cannot be
        // computed, then the PLC.
        if let Some(&(i, j)) = meeting.overlaps.first() {
            let mut params = json!({"reason": "overlap", "bodies": [ids[i], ids[j]]});
            if placed[i].instance != placed[j].instance {
                params["instances"] = json!([placed[i].instance, placed[j].instance]);
            }
            return Err(Error::coded("CAD_MESH_UNSUPPORTED", "Two bodies overlap; join, cut or move them before meshing.").with_params(params));
        }
        let contact = |c: &plc::Contact| {
            Error::coded("CAD_MESH_UNSUPPORTED", "The contact area of two bodies cannot be computed.")
                .with_params(json!({"reason": "contact", "bodies": [ids[c.a], ids[c.b]]}))
        };
        let other = |c: &plc::Contact| {
            c.pieces_a.iter().any(|p| faces::freeform(kernels[c.a], p.face)) || c.pieces_b.iter().any(|p| faces::freeform(kernels[c.b], p.face))
        };
        if let Some(c) = meeting.contacts.iter().find(|c| c.area.is_none() || other(c)) {
            return Err(contact(c));
        }
        let sizing = plc::Sizing { h: request.h_mm, tolerance: Some(request.curve_tolerance_mm.unwrap_or(plc::DEFAULT_CURVE_TOLERANCE_MM.min(request.h_mm))) };
        return match plc::plc(&ids, &kernels, &meeting, &name, sizing)? {
            Ok(built) => {
                reply["bodies"] = json!(out);
                reply["plc"] = built;
                Ok(reply)
            }
            // A thin penetration (section 7): the face that cannot be sampled lies in a contact.
            Err(plc::Unsampled(k, face)) => match meeting.contacts.iter().find(|c| {
                (c.a == k && c.pieces_a.iter().any(|p| p.face == face)) || (c.b == k && c.pieces_b.iter().any(|p| p.face == face))
            }) {
                Some(c) => Err(contact(c)),
                None => Err(Error::coded("CAD_MESH_UNSUPPORTED", format!("The worker cannot sample face {} for meshing.", name(k, face)))
                    .with_params(json!({"reason": "surface", "face": name(k, face)}))),
            },
        };
    }
    // The display mesh: each part body's mesh once, moved per instance.
    let mut meshes: HashMap<(usize, usize), Value> = HashMap::new();
    for (p, b) in placed.iter().zip(out.iter_mut()) {
        if !meshes.contains_key(&(p.part, p.body)) {
            let mesh = replayed[p.part].part.bodies[p.body].1.body.mesh(&kernel::MeshTolerance::chord(0.01)).map_err(|e| e.to_string())?;
            meshes.insert((p.part, p.body), json!({"vertices_mm": mesh.positions, "triangles": mesh.triangles,
                "owners": mesh.tri_face, "edges_mm": mesh.edges, "edge_faces": mesh.edge_faces}));
        }
        let mut mesh = meshes[&(p.part, p.body)].clone();
        if let Some(m) = &p.motion {
            let moved = |v: &Value| -> Value {
                let q = Vec3::new(v[0].as_f64().unwrap_or(0.), v[1].as_f64().unwrap_or(0.), v[2].as_f64().unwrap_or(0.));
                json!(v3(m.point(q)))
            };
            let points = |list: &Value| -> Value { json!(list.as_array().into_iter().flatten().map(moved).collect::<Vec<_>>()) };
            mesh["vertices_mm"] = points(&mesh["vertices_mm"]);
            mesh["edges_mm"] = json!(mesh["edges_mm"].as_array().into_iter().flatten().map(points).collect::<Vec<_>>());
        }
        b["mesh"] = mesh;
    }
    reply["bodies"] = json!(out);
    Ok(reply)
}
