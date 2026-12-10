// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! Bodies that touch, the areas where they touch, and bodies that overlap (CAD document version 6,
//! sections 5 and 8).
//!
//! Two bodies touch where a face of one and a face of the other lie on the same surface with
//! opposite outward normals over an area. The worker finds that area exactly: SMLib imprints the
//! one body with the other, which cuts each face of the first where the second meets it, and every
//! piece whose interior lies on the boundary of the second body, facing it, is part of the contact
//! area. Its area is the exact face area of the piece. Bodies whose volumes overlap are found by
//! the kernel's intersection.
use super::Error;
use kernel::api::BoolOp;
use kernel::api::record::Vec3;
use serde_json::{Value, json};
use solidcraft_kernel as kernel;

#[path = "sample.rs"]
mod sample;
pub use sample::{Sizing, Unsampled};

/// A `--plc` request (section 8): the run's target size and, optionally, the curve tolerance.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Request {
    /// The run's target element size `h` (mm); infinite when the request names none.
    pub h_mm: f64,
    /// The largest chord deviation allowed on curved faces (mm), when given.
    pub curve_tolerance_mm: Option<f64>,
}

impl Request {
    /// The request named by the worker's arguments: `None` for an ordinary replay, or
    /// `--plc [--h-mm=<v>] [--curve-tolerance-mm=<v>]`. The tolerance must be positive and at
    /// most `h_mm`.
    pub fn parse(args: impl IntoIterator<Item = String>) -> Result<Option<Request>, Error> {
        let bad = |m: String| Error::new("CAD_WORKER", "", m);
        let mut args = args.into_iter();
        match args.next().as_deref() {
            None => return Ok(None),
            Some("--plc") => {}
            Some(other) => return Err(bad(format!("Unknown worker request {other}"))),
        }
        let mut request = Request { h_mm: f64::INFINITY, curve_tolerance_mm: None };
        for arg in args {
            let (key, value) = arg.split_once('=').ok_or_else(|| bad(format!("Unknown worker option {arg}")))?;
            let v: f64 = value.parse().map_err(|_| bad(format!("{key} must be a number")))?;
            if !(v.is_finite() && v > 0.) {
                return Err(bad(format!("{key} must be positive")));
            }
            match key {
                "--h-mm" => request.h_mm = v,
                "--curve-tolerance-mm" => request.curve_tolerance_mm = Some(v),
                _ => return Err(bad(format!("Unknown worker option {key}"))),
            }
        }
        if request.curve_tolerance_mm.is_some_and(|t| t > request.h_mm) {
            return Err(bad("--curve-tolerance-mm must be at most --h-mm".into()));
        }
        Ok(Some(request))
    }
}

/// One piece of a face of a body that lies in a contact area.
#[derive(Clone, Debug)]
pub struct Piece {
    /// The face of the original body (kernel index) that the piece is part of.
    pub face: usize,
    /// The face of the other body that it touches (kernel index).
    pub other: usize,
    /// The exact area of the piece (mm²).
    pub area: f64,
}

/// A pair of touching bodies (positions in the model's body list, a before b).
#[derive(Clone, Debug)]
pub struct Contact {
    pub a: usize,
    pub b: usize,
    /// The exact contact area (mm²), measured on a; `None` where the kernel could not compute it.
    pub area: Option<f64>,
    /// The pieces of a's faces and of b's faces in the contact area.
    pub pieces_a: Vec<Piece>,
    pub pieces_b: Vec<Piece>,
}

/// What the worker finds between the bodies of a model.
#[derive(Debug, Default)]
pub struct Meeting {
    pub contacts: Vec<Contact>,
    /// Pairs whose volumes overlap (positions, a before b).
    pub overlaps: Vec<(usize, usize)>,
}

fn add(a: Vec3, b: Vec3) -> Vec3 {
    Vec3::new(a.x + b.x, a.y + b.y, a.z + b.z)
}
fn scale(a: Vec3, k: f64) -> Vec3 {
    Vec3::new(a.x * k, a.y * k, a.z * k)
}
fn dot(a: Vec3, b: Vec3) -> f64 {
    a.x * b.x + a.y * b.y + a.z * b.z
}

/// Whether two exact boxes are apart by more than `gap`.
fn apart(a: &kernel::Body, b: &kernel::Body, gap: f64) -> bool {
    match (a.exact_bounds(), b.exact_bounds()) {
        (Ok(p), Ok(q)) => {
            p.min.x > q.max.x + gap
                || q.min.x > p.max.x + gap
                || p.min.y > q.max.y + gap
                || q.min.y > p.max.y + gap
                || p.min.z > q.max.z + gap
                || q.min.z > p.max.z + gap
        }
        _ => false,
    }
}

/// The volume of a body, exactly (mm³).
fn volume(body: &kernel::Body) -> Result<f64, String> {
    kernel::measure(body).map(|m| m.volume).map_err(|e| e.to_string())
}

/// One point inside each face of `body`, on the face: the centroid of the face's largest
/// triangle of a fine tessellation, projected onto the exact face.
pub fn face_points(body: &kernel::Body) -> Result<Vec<Option<Vec3>>, String> {
    let chord = (body.size() * 1e-3).max(1e-4);
    let mesh = body.mesh(&kernel::MeshTolerance::chord(chord)).map_err(|e| e.to_string())?;
    let mut best: Vec<Option<(f64, Vec3)>> = vec![None; body.face_count()];
    for (t, f) in mesh.triangles.iter().zip(&mesh.tri_face) {
        let p = |i: u32| mesh.positions[i as usize];
        let (a, b, c) = (p(t[0]), p(t[1]), p(t[2]));
        let (u, v) = (add(b, scale(a, -1.)), add(c, scale(a, -1.)));
        let n = Vec3::new(u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z, u.x * v.y - u.y * v.x);
        let area = dot(n, n).sqrt();
        let centroid = scale(add(add(a, b), c), 1. / 3.);
        let slot = &mut best[*f as usize];
        if slot.is_none_or(|(s, _)| area > s) {
            *slot = Some((area, centroid));
        }
    }
    best.into_iter()
        .enumerate()
        .map(|(f, found)| {
            let Some((_, p)) = found else { return Ok(None) };
            let on = body
                .closest_to_point(&[f], &[], [p.x, p.y, p.z])
                .map_err(|e| e.to_string())?
                .map_or(p, |c| Vec3::new(c.to[0], c.to[1], c.to[2]));
            Ok(Some(on))
        })
        .collect()
}

/// The pieces of `a`'s faces that lie on `b`'s boundary facing `b`: imprint `a` with `b`, then
/// classify an interior point of each piece against `b`. When the faces coincide completely
/// SMLib's imprint cuts nothing and returns no body; the faces of `a` itself are classified.
fn pieces(a: &kernel::Body, b: &kernel::Body) -> Result<Vec<Piece>, String> {
    let (sa, sb) = (a.smlib().map_err(|e| e.to_string())?, b.smlib().map_err(|e| e.to_string())?);
    let cut = sa.imprint(&sb).map_err(|e| e.to_string())?;
    let cut = match cut {
        Some(cut) => kernel::body_from_smlib(&cut).map_err(|e| e.to_string())?,
        None => a.clone(),
    };
    let points = face_points(&cut)?;
    let at: Vec<(usize, Vec3)> = points.iter().enumerate().filter_map(|(f, p)| p.map(|p| (f, p))).collect();
    let classes = b.classify_points(&at.iter().map(|(_, p)| *p).collect::<Vec<_>>()).map_err(|e| e.to_string())?;
    let tol = (a.size().max(b.size()) * 1e-6).max(1e-6);
    let mut out = Vec::new();
    for ((f, p), class) in at.into_iter().zip(classes) {
        if !matches!(class, kernel::PointClass::OnBoundary) {
            continue;
        }
        let (Some(face), Some(other)) = (a.face_at(p, tol), b.face_at(p, tol)) else {
            return Err(format!("a contact piece at {p} lies on no face"));
        };
        let na = cut.face_normal_at(f, p).map_err(|e| e.to_string())?;
        let nb = b.face_normal_at(other, p).map_err(|e| e.to_string())?;
        // Faces on one surface facing the same way would put the bodies' material on one side:
        // that is an overlap, found before; only opposite normals touch.
        if !matches!((na, nb), (Some(na), Some(nb)) if dot(na, nb) < 0.) {
            continue;
        }
        let area = cut.face_area(f).map_err(|e| e.to_string())?.ok_or("a contact piece has no area")?;
        out.push(Piece { face, other, area });
    }
    Ok(out)
}

/// The touching and overlapping pairs of `bodies` (in the order of their `new` features).
pub fn meeting(bodies: &[&kernel::Body]) -> Result<Meeting, Error> {
    let mut found = Meeting::default();
    for i in 0..bodies.len() {
        for j in i + 1..bodies.len() {
            let (a, b) = (bodies[i], bodies[j]);
            let gap = (a.size().max(b.size()) * 1e-6).max(1e-6);
            if apart(a, b, gap) {
                continue;
            }
            // An overlap above 1e-9 of the smaller volume is an overlap; below, kernel tolerance.
            let smaller = volume(a)?.min(volume(b)?);
            match kernel::boolean(a, b, BoolOp::Intersect) {
                Ok(Some(common)) if volume(&common)? > 1e-9 * smaller => {
                    found.overlaps.push((i, j));
                    continue;
                }
                Ok(_) => {}
                Err(_) => {
                    // An intersection the kernel refuses decides nothing about overlap; the
                    // imprint below still finds a contact or reports that it cannot.
                }
            }
            let both = pieces(a, b).and_then(|pa| pieces(b, a).map(|pb| (pa, pb)));
            match both {
                Ok((pa, pb)) if pa.is_empty() && pb.is_empty() => {}
                Ok((pa, pb)) => {
                    let area = pa.iter().map(|p| p.area).sum();
                    found.contacts.push(Contact { a: i, b: j, area: Some(area), pieces_a: pa, pieces_b: pb });
                }
                Err(_) => found.contacts.push(Contact { a: i, b: j, area: None, pieces_a: Vec::new(), pieces_b: Vec::new() }),
            }
        }
    }
    Ok(found)
}

/// The tag of a contact area: `~<a>|<b>`.
pub fn tag(a: &str, b: &str) -> String {
    format!("~{a}|{b}")
}

/// Protocol 5 `contacts`: for each touching pair its bodies, tag, exact area and the face pairs
/// that meet in it, named by `name(body position, kernel face)`.
pub fn contacts_json(meeting: &Meeting, ids: &[&str], name: &dyn Fn(usize, usize) -> String) -> Value {
    Value::Array(
        meeting
            .contacts
            .iter()
            .map(|c| {
                let mut faces: Vec<(usize, usize)> = c.pieces_a.iter().map(|p| (p.face, p.other)).collect();
                faces.sort();
                faces.dedup();
                let faces: Vec<_> = faces.iter().map(|&(fa, fb)| json!([name(c.a, fa), name(c.b, fb)])).collect();
                json!({"bodies":[ids[c.a], ids[c.b]],"tag":tag(ids[c.a], ids[c.b]),"area_mm2":c.area,"faces":faces})
            })
            .collect(),
    )
}

/// The area of each face of body `body` (kernel index) covered by contact areas.
pub fn covered(meeting: &Meeting, body: usize) -> Vec<(usize, f64)> {
    let mut out: Vec<(usize, f64)> = Vec::new();
    for c in &meeting.contacts {
        let side = if c.a == body {
            &c.pieces_a
        } else if c.b == body {
            &c.pieces_b
        } else {
            continue;
        };
        for p in side {
            match out.iter_mut().find(|(f, _)| *f == p.face) {
                Some((_, a)) => *a += p.area,
                None => out.push((p.face, p.area)),
            }
        }
    }
    out
}

// ---- PLC version 2 (contract version 6, section 8) ----

/// The vertices of the PLC, welded: points within `tol` of each other are one vertex.
struct Pool {
    points: Vec<Vec3>,
    tol: f64,
    grid: std::collections::HashMap<[i64; 3], Vec<u32>>,
}

impl Pool {
    fn new(tol: f64) -> Self {
        Pool { points: Vec::new(), tol, grid: std::collections::HashMap::new() }
    }
    fn cell(&self, p: Vec3) -> [i64; 3] {
        let k = 1. / (4. * self.tol);
        [(p.x * k).floor() as i64, (p.y * k).floor() as i64, (p.z * k).floor() as i64]
    }
    /// The vertex at `p`, added when no vertex lies within `tol`.
    fn at(&mut self, p: Vec3) -> u32 {
        let c = self.cell(p);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(found) = self.grid.get(&[c[0] + dx, c[1] + dy, c[2] + dz]) {
                        for &i in found {
                            let q = self.points[i as usize];
                            let d = add(q, scale(p, -1.));
                            if dot(d, d).sqrt() <= self.tol {
                                return i;
                            }
                        }
                    }
                }
            }
        }
        let i = self.points.len() as u32;
        self.points.push(p);
        self.grid.entry(c).or_default().push(i);
        i
    }
}

/// The twice-area normal of a closed polygon (Newell's method).
fn newell(points: &[Vec3]) -> Vec3 {
    let mut n = Vec3::new(0., 0., 0.);
    for (i, p) in points.iter().enumerate() {
        let q = points[(i + 1) % points.len()];
        n = add(n, Vec3::new((p.y - q.y) * (p.z + q.z), (p.z - q.z) * (p.x + q.x), (p.x - q.x) * (p.y + q.y)));
    }
    n
}

/// The PLC version 2 of the model's bodies (`ids[i]`, `bodies[i]`, each with its face names
/// `name(body, kernel face)`), with the contact areas of `meeting` imprinted and shared, curved
/// edges and faces sampled for `sizing` ([`sample`]).
pub fn plc(
    ids: &[&str],
    bodies: &[&kernel::Body],
    meeting: &Meeting,
    name: &dyn Fn(usize, usize) -> String,
    sizing: Sizing,
) -> Result<Result<Value, Unsampled>, Error> {
    sample::build(ids, bodies, meeting, name, sizing)
}
