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
//! the kernel's intersection. A body that touches many others is asked about a group of them at a time
//! (`meeting`), with the pairs' answers.
use super::Error;
use kernel::api::BoolOp;
use kernel::api::record::Vec3;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use solidcraft_kernel as kernel;

#[path = "sample.rs"]
mod sample;
pub use sample::{Kept, Prepared, measured_areas, APART, OffSurface, RIM, Sizing, TRIANGLES, UNSHARED, Unsampled, set_time_limit, too_many_triangles};

/// Per body, the faces sampled on their splines although the kernel reads them as tori (version 16 section 11,
/// [`sample::loose_tori`]), each with how far its torus lies off it, for the bodies in a contact of `meeting`: with the request's curve tolerance and the first
/// chord the sampling uses, so the contact rule and the sampling agree. Empty for a body in no contact.
pub fn loose_faces(bodies: &[&kernel::Body], sizing: &Sizing, meeting: &Meeting) -> Vec<std::collections::HashMap<usize, f64>> {
    let size = bodies.iter().map(|b| b.size()).fold(0., f64::max);
    let chord = sample::first_chord(sizing, size);
    let touching: std::collections::HashSet<usize> = meeting.contacts.iter().flat_map(|c| [c.a, c.b]).collect();
    bodies
        .iter()
        .enumerate()
        .map(|(k, b)| match sizing.tolerance {
            Some(tol) if touching.contains(&k) => sample::loose_tori(b, tol, chord),
            _ => Default::default(),
        })
        .collect()
}

/// The refusal of the first contact of `meeting` with a piece on a face of `loose` ([`loose_faces`]) at a curve tolerance
/// (mm), but of those `one_operation` made; it names the contact's face farthest from its torus.
pub fn on_loose_torus(
    ids: &[&str],
    name: &dyn Fn(usize, usize) -> String,
    meeting: &Meeting,
    loose: &[std::collections::HashMap<usize, f64>],
    tolerance: Option<f64>,
    one_operation: &dyn Fn(&Contact) -> bool,
) -> Option<Error> {
    meeting.contacts.iter().filter(|c| !one_operation(c)).find_map(|c| {
        let pieces = c.pieces_a.iter().map(|p| (c.a, p.face)).chain(c.pieces_b.iter().map(|p| (c.b, p.face)));
        let (k, face, distance) = pieces.filter_map(|(k, f)| Some((k, f, *loose[k].get(&f)?))).max_by(|x, y| x.2.total_cmp(&y.2).then((y.0, y.1).cmp(&(x.0, x.1))))?;
        let why = Mismatch::LooseTorus { face: name(k, face), distance, tolerance: tolerance? };
        Some(contact_refused([ids[c.a], ids[c.b]], Some(why)))
    })
}

/// A `--plc` request (section 8): the run's target size and, optionally, the curve tolerance.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Request {
    /// The run's target element size `h` (mm); infinite when the request names none.
    pub h_mm: f64,
    /// The largest chord deviation allowed on curved faces (mm), when given; else
    /// DEFAULT_CURVE_TOLERANCE_MM (or h_mm where that is smaller).
    pub curve_tolerance_mm: Option<f64>,
    /// `--edge-points` (cad_document_v16.md section 17.2): the PLC gives each locked facet edge's point
    /// on the exact geometry.
    pub edge_points: bool,
    /// `--contact-pairs` (cad_document_v16.md section 18.2.1): each contact gives the area of each of its pairs of
    /// faces, and the PLC the pair each contact facet lies on.
    pub contact_pairs: bool,
}

/// The curve tolerance a meshing request without one is sampled with (cad_document_v9.md section 7,
/// approved by the user on 2026-12-11): the registered deviation bound of the part corpus, 0.1 mm, so
/// that a curved face's deviation meets it at any size, inside the range of the cone bounds' derivation.
pub const DEFAULT_CURVE_TOLERANCE_MM: f64 = 0.1;

impl Request {
    /// The requests named by the worker's arguments: `None` for an ordinary replay, or for
    /// `--plc [--h-mm=<v> | --h-list=<v>,<v>,...] [--curve-tolerance-mm=<v>] [--edge-points]` one request per
    /// size, in the list's order (one alone for `--h-mm`, or without a size). Every size and the tolerance must be
    /// positive, and the tolerance at most each size.
    pub fn parse(args: impl IntoIterator<Item = String>) -> Result<Option<Vec<Request>>, Error> {
        let bad = |m: String| Error::new("CAD_WORKER", "", m);
        let mut args = args.into_iter();
        match args.next().as_deref() {
            None => return Ok(None),
            Some("--plc") => {}
            Some(other) => return Err(bad(format!("Unknown worker request {other}"))),
        }
        let mut request = Request { h_mm: f64::INFINITY, curve_tolerance_mm: None, edge_points: false, contact_pairs: false };
        let positive = |key: &str, value: &str| -> Result<f64, Error> {
            let v: f64 = value.parse().map_err(|_| bad(format!("{key} must be a number")))?;
            if !(v.is_finite() && v > 0.) {
                return Err(bad(format!("{key} must be positive")));
            }
            Ok(v)
        };
        let (mut h_mm, mut sizes) = (None, None);
        for arg in args {
            if arg == "--edge-points" {
                request.edge_points = true;
                continue;
            }
            if arg == "--contact-pairs" {
                request.contact_pairs = true;
                continue;
            }
            let (key, value) = arg.split_once('=').ok_or_else(|| bad(format!("Unknown worker option {arg}")))?;
            match key {
                "--h-mm" => h_mm = Some(positive(key, value)?),
                "--curve-tolerance-mm" => request.curve_tolerance_mm = Some(positive(key, value)?),
                // several sizes of one replay, each answered as `--h-mm` alone would be (`--h-list`)
                "--h-list" => {
                    let list = value.split(',').map(|v| positive(key, v)).collect::<Result<Vec<f64>, Error>>()?;
                    if list.len() > MAX_SIZES {
                        return Err(bad(format!("{key} takes at most {MAX_SIZES} sizes")));
                    }
                    sizes = Some(list);
                }
                _ => return Err(bad(format!("Unknown worker option {key}"))),
            }
        }
        let sizes = match (h_mm, sizes) {
            (Some(_), Some(_)) => return Err(bad("--h-list takes the place of --h-mm".into())),
            (Some(h), None) => vec![h],
            (None, Some(list)) => list,
            (None, None) => vec![f64::INFINITY],
        };
        if let Some(t) = request.curve_tolerance_mm {
            if sizes.iter().any(|&h| t > h) {
                return Err(bad("--curve-tolerance-mm must be at most --h-mm".into()));
            }
        }
        Ok(Some(sizes.into_iter().map(|h_mm| Request { h_mm, ..request }).collect()))
    }
}

/// The most sizes one `--h-list` names: each is a sampling of the whole model, all within the request's one time
/// limit, as for one size.
pub const MAX_SIZES: usize = 16;

/// One piece of a face of a body that lies in a contact area.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Piece {
    /// The face of the original body (kernel index) that the piece is part of.
    pub face: usize,
    /// The face of the other body that it touches (kernel index).
    pub other: usize,
    /// The exact area of the piece (mm²).
    pub area: f64,
    /// Protocol 10 (stage 7c section 1.1), on the first body's pieces only: the area centroid, the
    /// normal (a plane's outward normal; a cylinder's axis, either sign; otherwise the area-weighted
    /// mean outward normal, `None` where it nearly cancels) and the kind of the common surface.
    pub patch: Option<Patch>,
}

/// The patch of a contact piece (stage 7c section 1.1), in the model's coordinates.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Patch {
    pub centroid: Vec3,
    pub normal: Option<Vec3>,
    /// `plane`, `cylinder` or `other`.
    #[serde(deserialize_with = "patch_surface")]
    pub surface: SurfaceName,
}

/// By this name, not as a reference, which serde would borrow from the text it reads.
type SurfaceName = &'static str;

fn patch_surface<'de, D: serde::Deserializer<'de>>(from: D) -> Result<SurfaceName, D::Error> {
    let name = String::deserialize(from)?;
    ["plane", "cylinder", "other"].into_iter().find(|&s| s == name).ok_or_else(|| serde::de::Error::custom("no such surface"))
}

/// A pair of touching bodies (positions in the model's body list, a before b).
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Contact {
    pub a: usize,
    pub b: usize,
    /// The exact contact area (mm²), measured on a; `None` where the kernel could not compute it.
    pub area: Option<f64>,
    /// The pieces of a's faces and of b's faces in the contact area.
    pub pieces_a: Vec<Piece>,
    pub pieces_b: Vec<Piece>,
    /// Every piece on either side is a whole face of its body, one face of a on one face of b: a contact
    /// from a region's construction (version 16 section 6.3), or a pair whose pieces show it
    /// (`whole_faces`). Imprinting either body with the other then cuts no face at the contact, so the
    /// PLC need not imprint them with each other.
    pub whole: bool,
    /// Taken from a region's construction ([`construction`]): each piece of a is a whole face of a, and every face of
    /// the region with a piece is covered whole by the pieces on it (their areas to 10⁻⁶ of its own), so each face
    /// with a piece in this contact is covered whole and its exposed area is 0, whichever integral measured it.
    pub from_construction: bool,
    /// A face on either side is free-form and the two were not made by one operation ([`Meeting::measure`]): the
    /// sampling measures how far the contact's points lie from the other body's face, and refuses it beyond
    /// [`contact_limit`].
    pub measured: bool,
    /// The one body was cut with a copy of the other, the same to the last bit ([`stands_in_its_cut`]).
    pub from_cut: bool,
}

/// How far (mm) a point of a contact on independent free-form faces may lie from the other body's face: half the
/// distance within which the PLC takes two points for one (1e-9 of the largest body, at least 1e-9 mm), so that the
/// samples of both bodies on one edge always become one point.
pub fn contact_limit(bodies: &[&kernel::Body]) -> f64 {
    sample::merge_distance(bodies) / 2.
}

/// Why a contact on independent free-form faces is not meshed (version 16 section 6.3): `params` of the `contact`
/// refusal besides the bodies.
pub enum Mismatch {
    /// The two bodies' pieces add up to these areas (mm2), which differ by more than 1e-6 of the larger.
    Area([f64; 2]),
    /// A point of the contact lies this far (mm) from the other body's face, beyond this limit; the two faces, by reference.
    Distance { distance: f64, limit: f64, faces: [String; 2] },
    /// The two rims of the contact are not one line, and run up to this far (mm) apart.
    Rim(f64),
    /// The kernel failed to find where the two bodies' faces meet.
    Kernel,
    /// The contact lies on this face, a spline the kernel reads as a torus up to this far (mm) off it, more than the curve
    /// tolerance ([`loose_faces`]).
    LooseTorus { face: String, distance: f64, tolerance: f64 },
}

/// The refusal of a contact between two `bodies`: that the worker cannot compute its area, or, with `why`, that its two
/// sides are not the same surface.
pub fn contact_refused(bodies: [&str; 2], why: Option<Mismatch>) -> Error {
    let mut params = json!({"reason": "contact", "bodies": bodies});
    let message = match why {
        None => "The contact area of two bodies cannot be computed.".to_string(),
        Some(Mismatch::Kernel) => {
            params["cause"] = json!("kernel");
            "The contact area of two bodies cannot be computed: the kernel failed to find where their faces meet.".to_string()
        }
        Some(Mismatch::LooseTorus { face, distance, tolerance }) => {
            params["cause"] = json!("loose_torus");
            params["face"] = json!(face);
            params["distance_mm"] = json!(distance);
            params["tolerance_mm"] = json!(tolerance);
            format!("Two bodies touch on face {face}, a free-form face the kernel reads as a torus {distance:.1e} mm off it, more than the curve tolerance of {tolerance} mm.")
        }
        Some(Mismatch::Area(areas)) => {
            params["cause"] = json!("area");
            params["areas_mm2"] = json!(areas);
            format!("Two bodies touch on free-form faces that do not match: the contact has {} mm2 on one and {} mm2 on the other.", areas[0], areas[1])
        }
        Some(Mismatch::Distance { distance, limit, faces }) => {
            params["cause"] = json!("distance");
            params["distance_mm"] = json!(distance);
            params["limit_mm"] = json!(limit);
            params["faces"] = json!(faces);
            format!("Two bodies touch on free-form faces that do not match: they lie up to {distance:.1e} mm apart, and at most {limit:.1e} mm can be meshed.")
        }
        Some(Mismatch::Rim(distance)) => {
            params["cause"] = json!("rim");
            params["distance_mm"] = json!(distance);
            format!("Two bodies touch on a free-form face whose edge is not one line on both: the two run up to {distance:.1e} mm apart.")
        }
    };
    Error::coded("CAD_MESH_UNSUPPORTED", message).with_params(params)
}

/// The refusal of a measured contact ([`Contact::measured`]) that the sampling found not to match, for `cause` [`APART`] or [`RIM`].
pub fn off_partner(bodies: &[&kernel::Body], ids: &[&str], name: &dyn Fn(usize, usize) -> String, cause: &str, off: &OffSurface) -> Error {
    let [(i, f), (j, g)] = off.edge_faces[..] else { return contact_refused(["", ""], None) };
    if cause == RIM {
        return contact_refused([ids[i], ids[j]], Some(Mismatch::Rim(off.distance)));
    }
    let faces = [name(i, f), name(j, g)];
    contact_refused([ids[i], ids[j]], Some(Mismatch::Distance { distance: off.distance, limit: contact_limit(bodies), faces }))
}

/// The size (mm) a `mesh_size` condition (its place in the document, its ID) gives a face, by the face's reference.
pub struct FaceSize {
    pub face: String,
    pub size: f64,
    pub condition: (usize, String),
}

/// What the worker finds between the bodies of a model.
#[derive(Debug, Default)]
pub struct Meeting {
    pub contacts: Vec<Contact>,
    /// Pairs whose volumes overlap (positions, a before b).
    pub overlaps: Vec<(usize, usize)>,
    /// The size (mm) each face (body, face) of a `mesh_size` condition is given (version 16 section 23): its sampling's
    /// size where that is below the run's.
    pub face_sizes: std::collections::BTreeMap<(usize, usize), f64>,
    /// The condition that gives it, by its place in the document and its ID: the first with that size.
    pub size_conditions: std::collections::BTreeMap<(usize, usize), (usize, String)>,
    /// For a body, its imprint with the first tool that found a contact ([`Imprinted`]), by the body and that tool: what
    /// the sampling starts from, instead of making it again. Only that one is kept, as each holds a copy of its body
    /// (about 6 MB for one of 487 imported faces). Only of a model of at most [`KEPT_PAIRS`] pairs.
    pub imprints: std::collections::BTreeMap<(usize, usize), Imprinted>,
}

/// A body imprinted with one other: its faces cut at the contact outlines, whether any was cut, and each face's point with
/// the normal there ([`face_points_normals`]).
#[derive(Debug)]
pub struct Imprinted {
    pub cut: kernel::Body,
    pub made: bool,
    pub points: Vec<Option<(Vec3, Option<Vec3>)>>,
}

/// The most pairs of bodies of a model whose imprints are kept until the sampling: a model of many pairs is of small
/// bodies, whose imprints cost little.
const KEPT_PAIRS: usize = 16;

impl Contact {
    /// The pairs of faces it lies on (the first body's face, the second's), each once and in order: the reply's
    /// `faces`, whose positions `facet_pairs` gives.
    pub fn pairs(&self) -> Vec<(usize, usize)> {
        let mut pairs: Vec<(usize, usize)> = self.pieces_a.iter().map(|p| (p.face, p.other)).collect();
        pairs.sort();
        pairs.dedup();
        pairs
    }
}

impl Meeting {
    /// Reads `sizes` as those of the faces of the bodies that `name` gives, body k's
    /// with `faces[k]` faces ([`Meeting::face_sizes`]). A face named twice has the smaller.
    pub fn size_faces(&mut self, sizes: &[FaceSize], faces: &[usize], name: &dyn Fn(usize, usize) -> String) {
        if sizes.is_empty() {
            return;
        }
        let mut by_name: std::collections::HashMap<&str, &FaceSize> = std::collections::HashMap::new();
        for given in sizes {
            let least = by_name.entry(&given.face).or_insert(given);
            if given.size < least.size {
                *least = given;
            }
        }
        for (k, &n) in faces.iter().enumerate() {
            for f in 0..n {
                if let Some(given) = by_name.get(name(k, f).as_str()) {
                    self.face_sizes.insert((k, f), given.size);
                    self.size_conditions.insert((k, f), given.condition.clone());
                }
            }
        }
    }

    /// Marks the contacts with a free-form face on either side as measured, but those `one_operation` made; the first whose
    /// two sides do not have the same area is returned with its areas.
    pub fn measure(&mut self, bodies: &[&kernel::Body], one_operation: &dyn Fn(&Contact) -> bool) -> Option<(usize, [f64; 2])> {
        let freeform = |k: usize, pieces: &[Piece]| pieces.iter().any(|p| super::faces::freeform(bodies[k], p.face));
        for (at, c) in self.contacts.iter_mut().enumerate() {
            if c.area.is_none() || !(freeform(c.a, &c.pieces_a) || freeform(c.b, &c.pieces_b)) || one_operation(c) {
                continue;
            }
            c.measured = true;
            let sum = |pieces: &[Piece]| pieces.iter().map(|p| p.area).sum::<f64>();
            let areas = [sum(&c.pieces_a), sum(&c.pieces_b)];
            if (areas[0] - areas[1]).abs() > 1e-6 * areas[0].max(areas[1]) {
                return Some((at, areas));
            }
        }
        None
    }

    /// The contact that face `face` of body `k` lies in, else the first of that body: whose pair a refusal of the face
    /// for its contact names (`UNSHARED`).
    pub fn contact_at(&self, k: usize, face: usize) -> Option<&Contact> {
        let on = |c: &&Contact| (c.a == k && c.pieces_a.iter().any(|p| p.face == face)) || (c.b == k && c.pieces_b.iter().any(|p| p.face == face));
        self.contacts.iter().find(on).or_else(|| self.contacts.iter().find(|c| c.a == k || c.b == k))
    }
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
    face_points_by(body, false)
}

/// The centroid of each face's largest mesh triangle, before it is moved onto the face, and the
/// body's mesh: the starting points of `face_points`.
fn face_centroids(body: &kernel::Body) -> Result<Vec<Option<Vec3>>, String> {
    Ok(face_candidates(body)?.into_iter().map(|c| c.first().copied()).collect())
}

/// The centroids of each face's largest mesh triangles, the largest first (at most 8; among equal
/// areas the first triangle, as the single largest was chosen before).
fn face_candidates(body: &kernel::Body) -> Result<Vec<Vec<Vec3>>, String> {
    Ok(face_samples(body)?.into_iter().map(|(c, _)| c).collect())
}

/// Each face's candidate points (`face_candidates`) and the corners of its mesh triangles, the
/// largest triangle's first (at most 16): the last resort of `face_points_by`.
fn face_samples(body: &kernel::Body) -> Result<Vec<(Vec<Vec3>, Vec<Vec3>)>, String> {
    let chord = (body.size() * 1e-3).max(1e-4);
    let mesh = body.mesh(&kernel::MeshTolerance::chord(chord)).map_err(|e| e.to_string())?;
    let mut all: Vec<Vec<(f64, usize, Vec3)>> = vec![Vec::new(); body.face_count()];
    let corners_of = |k: usize| mesh.triangles[k].map(|i| mesh.positions[i as usize]);
    for (k, (t, f)) in mesh.triangles.iter().zip(&mesh.tri_face).enumerate() {
        let p = |i: u32| mesh.positions[i as usize];
        let (a, b, c) = (p(t[0]), p(t[1]), p(t[2]));
        let (u, v) = (add(b, scale(a, -1.)), add(c, scale(a, -1.)));
        let n = Vec3::new(u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z, u.x * v.y - u.y * v.x);
        let area = dot(n, n).sqrt();
        all[*f as usize].push((area, k, scale(add(add(a, b), c), 1. / 3.)));
    }
    Ok(all
        .into_iter()
        .map(|mut v| {
            v.sort_by(|x, y| y.0.total_cmp(&x.0).then(x.1.cmp(&y.1)));
            let mut corners: Vec<Vec3> = Vec::new();
            for &(_, k, _) in &v {
                for q in corners_of(k) {
                    if corners.len() < 16 && !corners.contains(&q) {
                        corners.push(q);
                    }
                }
            }
            (v.into_iter().take(8).map(|(_, _, p)| p).collect(), corners)
        })
        .collect())
}

/// `p` moved onto face `f` by the kernel's closest-point query.
pub fn onto_face(body: &kernel::Body, f: usize, p: Vec3) -> Result<Vec3, String> {
    Ok(body
        .closest_to_point(&[f], &[], [p.x, p.y, p.z])
        .map_err(|e| e.to_string())?
        .map_or(p, |c| Vec3::new(c.to[0], c.to[1], c.to[2])))
}

/// `p` moved onto the surface of face `f` when the surface is a plane, cylinder, cone or sphere
/// (the closest point of the surface, computed directly), else `None`. The kernel's query costs
/// about as much as the whole body each time, so one per face of a body of many faces (a pattern of
/// many holes) grows as the square of the face count (version 9 section 7).
pub fn onto_surface(body: &kernel::Body, f: usize, p: Vec3) -> Option<Vec3> {
    use kernel::{FaceSurface as S, FaceSurfaceKind as K};
    let unit = |v: Vec3| {
        let l = dot(v, v).sqrt();
        (l > 0. && l.is_finite()).then(|| scale(v, 1. / l))
    };
    match kernel::face_surface_kind(body, f) {
        K::Analytic(S::Plane { normal, point }) => {
            let n = unit(normal.vec())?;
            Some(add(p, scale(n, -dot(add(p, scale(point, -1.)), n))))
        }
        K::Analytic(S::Cylinder { origin, axis, radius }) => {
            let a = unit(axis.vec())?;
            let w = add(p, scale(origin, -1.));
            let along = scale(a, dot(w, a));
            let r = unit(add(w, scale(along, -1.)))?;
            Some(add(add(origin, along), scale(r, radius)))
        }
        K::Analytic(S::Cone { apex, axis, half_angle }) => {
            let a = unit(axis.vec())?;
            let w = add(p, scale(apex, -1.));
            let along = dot(w, a);
            let r = unit(add(w, scale(a, -along)))?;
            let rho = dot(w, r);
            let t = (along * half_angle.cos() + rho * half_angle.sin()).max(0.);
            Some(add(apex, add(scale(a, t * half_angle.cos()), scale(r, t * half_angle.sin()))))
        }
        K::Analytic(S::Sphere { center, radius }) => {
            let d = unit(add(p, scale(center, -1.)))?;
            Some(add(center, scale(d, radius)))
        }
        _ => None,
    }
}

/// `face_points`, with each point moved onto its face's surface directly where the surface is a
/// plane, cylinder, cone or sphere (`onto_surface`), and by the kernel otherwise (`fast`), or by the
/// kernel always. The fast points are for classification and face lookups only; a point that is
/// written out (a region seed) uses the kernel's, so that the PLC's bytes do not change.
pub fn face_points_by(body: &kernel::Body, fast: bool) -> Result<Vec<Option<Vec3>>, String> {
    Ok(face_points_normals(body, fast)?.into_iter().map(|p| p.map(|(q, _)| q)).collect())
}

/// [`face_points_by`]'s points, each with the face's normal there when the search found one
/// (`face_normal_at` at that point, as asked again later: the same call on the same point).
pub fn face_points_normals(body: &kernel::Body, fast: bool) -> Result<Vec<Option<(Vec3, Option<Vec3>)>>, String> {
    points_normals(body, fast, false, &|_| true)
}

/// [`face_points_by`] (not `fast`) for the faces `want` names only, `None` for every other face: each face's point is
/// found from the body's one mesh and that face alone, so a face's point is the one [`face_points`] gives it. The
/// placement's plane geometry (placement.rs) asks it for the plane faces only, which on a part of hundreds of curved
/// faces spares a kernel query per curved face.
pub fn face_points_where(body: &kernel::Body, want: &(dyn Fn(usize) -> bool + Sync)) -> Result<Vec<Option<Vec3>>, String> {
    Ok(points_normals(body, false, false, want)?.into_iter().map(|p| p.map(|(q, _)| q)).collect())
}

/// [`face_points_normals`] of a body nothing has asked the kernel about and little asks after: the faces are asked of
/// copies of the body, on several threads.
pub fn face_points_normals_apart(body: &kernel::Body, fast: bool) -> Result<Vec<Option<(Vec3, Option<Vec3>)>>, String> {
    points_normals(body, fast, true, &|_| true)
}

fn points_normals(body: &kernel::Body, fast: bool, apart: bool, want: &(dyn Fn(usize) -> bool + Sync)) -> Result<Vec<Option<(Vec3, Option<Vec3>)>>, String> {
    // A kernel query copies the whole body it asks for its rollback, so on a body of many faces (an
    // underfill round hundreds of bumps) each face's normals are asked of that face alone, copied once
    // into a body of its own, as the sampling does (sample.rs `face_body`); the whole body is asked
    // where the kernel refuses the copy.
    let alone = body.face_count() >= sample::FACE_COPY_FACES;
    // The first question about a face makes the kernel fit its trims, on an imported part up to 0.3 s a face (NIST STC-07:
    // 304 faces, 10 s), so with `apart` the faces are asked `FACE_RUN` at a time, each run of a copy of its own of the
    // kernel's body and the runs on as many threads as the machine has cores. The runs are the same whatever the machine,
    // so a face's answer never depends on which thread took it. The body itself keeps no fit then: where it was asked
    // before, or is asked about its faces after, it is asked here as well (`apart` false) and each fit is made once.
    let samples = face_samples(body)?;
    let form = if !apart || samples.len() <= FACE_RUN { None } else { body.ops_body() };
    let runs: Vec<&[(Vec<Vec3>, Vec<Vec3>)]> = samples.chunks(FACE_RUN).collect();
    if alone {
        // the fits of the faces' own bodies, which know nothing of one another, on as many threads as the machine has cores
        let first: Vec<(usize, Vec3)> = samples.iter().enumerate().filter_map(|(f, (starts, _))| Some((f, *starts.first().filter(|_| want(f))?))).collect();
        each_at_once(first.len(), |k| {
            let (f, p) = first[k];
            sample::normal_alone(body, f, fast.then(|| onto_surface(body, f, p)).flatten().unwrap_or(p))
        });
    }
    let answer = |r: usize| -> Vec<Result<Option<(Vec3, Option<Vec3>)>, String>> {
        let copy = form.as_ref().and_then(|form| form.0.copy_with_order(&form.1).ok());
        let ask = |k: usize| {
            let f = r * FACE_RUN + k;
            if !want(f) {
                return Ok(None);
            }
            let (candidates, corners) = &runs[r][k];
            let normal_at = |q: Vec3| match (if alone { sample::normal_alone(body, f, q) } else { None }, &copy) {
                (Some(n), _) => n,
                (None, Some((copy, order))) => copy.face_normal_at_point(order, f, [q.x, q.y, q.z]).ok().flatten().map(|n| Vec3::from(n.value)),
                (None, None) => body.face_normal_at(f, q).ok().flatten(),
            };
            let onto = |p: Vec3| match &copy {
                Some((copy, order)) => match copy.closest_to_point(order, &[f], &[], [p.x, p.y, p.z]) {
                    Ok(c) => Ok(c.map_or(p, |c| Vec3::new(c.to[0], c.to[1], c.to[2]))),
                    // the refusal in the words of the body's own answer
                    Err(_) => onto_face(body, f, p),
                },
                None => onto_face(body, f, p),
            };
            // The centroid of the face's largest triangle, moved onto the face; where the face has
            // no normal there (the point lies outside its trim: on an imported near-horn torus of
            // NIST CTC-05 the kernel's closest point from that centroid settles outside the face),
            // the next largest triangle's, up to 8; then a corner of the face's mesh with a normal;
            // failing all, the first as before.
            let mut first = None;
            for &p in candidates {
                let q = match fast.then(|| onto_surface(body, f, p)).flatten() {
                    Some(q) => q,
                    None => onto(p)?,
                };
                if first.is_none() {
                    first = Some(q);
                }
                if let Some(n) = normal_at(q) {
                    return Ok(Some((q, Some(n))));
                }
            }
            // last, a corner of the face's mesh (on its boundary) where the face has a normal
            for &q in corners {
                if let Some(n) = normal_at(q) {
                    return Ok(Some((q, Some(n))));
                }
            }
            Ok(first.map(|q| (q, None)))
        };
        (0..runs[r].len()).map(ask).collect()
    };
    if form.is_none() {
        return (0..runs.len()).flat_map(answer).collect();
    }
    each_at_once(runs.len(), answer).into_iter().flatten().collect()
}

/// How many faces `face_points_normals_apart` asks of one copy of a body.
const FACE_RUN: usize = 16;

/// The starting points of `face_points`, unmoved: `seed` moves only the ones it tries.
pub fn face_starts(body: &kernel::Body) -> Result<Vec<Option<Vec3>>, String> {
    face_centroids(body)
}

/// The pieces of `a`'s faces that lie on `b`'s boundary facing `b`: imprint `a` with `b`, then
/// classify an interior point of each piece against `b`. When the faces coincide completely
/// SMLib's imprint cuts nothing and returns no body; the faces of `a` itself are classified.
///
/// With `keep`, the imprinted body is given to it when it has a piece.
fn pieces(a: &kernel::Body, b: &kernel::Body, with_patch: bool, keep: Option<&(dyn Fn(Imprinted) + Sync)>) -> Result<Vec<Piece>, String> {
    let (sa, sb) = (a.smlib().map_err(|e| e.to_string())?, b.smlib().map_err(|e| e.to_string())?);
    let cut = sa.imprint(&sb).map_err(|e| e.to_string())?;
    let made = cut.is_some();
    let cut = match cut {
        Some(cut) => kernel::body_from_smlib(&cut).map_err(|e| e.to_string())?,
        None => a.clone(),
    };
    // Each face's point with the normal the search found there: the same call on the same point
    // as `face_normal_at(f, p)` below, so it is not asked again (version 6 section 5).
    let points = face_points_normals(&cut, true)?;
    let mut mesh = None;
    let at: Vec<(usize, Vec3, Option<Vec3>)> = points.iter().enumerate().filter_map(|(f, p)| p.map(|(p, n)| (f, p, n))).collect();
    let classes = b.classify_points(&at.iter().map(|(_, p, _)| *p).collect::<Vec<_>>()).map_err(|e| e.to_string())?;
    let tol = (a.size().max(b.size()) * 1e-6).max(1e-6);
    let touching: Vec<(usize, Vec3, Option<Vec3>)> =
        at.into_iter().zip(classes).filter(|(_, class)| matches!(class, kernel::PointClass::OnBoundary)).map(|(x, _)| x).collect();
    // The face each point lies on, by sample.rs's rule: among the faces within `tol`, the nearest by
    // the distance from its exact surface, then the kernel's distance, then order. The kernel reads a
    // distance below its own tolerance as 0, so the nearest by the kernel's distance alone named a
    // piece of NIST CTC-05's torus face 4480 after its neighbour 4448 (version 9 section 7). A point on
    // the edge with a tangent neighbour is on both; the piece's own surface says which it is, as in the
    // sampling (NIST FTC-07 AP242 e2: torus face 5442, listed after its neighbour, was then refused).
    let mut spots = vec![None; cut.face_count()];
    for &(f, p, _) in &touching {
        spots[f] = Some(p);
    }
    let (faces_a, faces_b) = (sample::faces_under(&cut, a, &spots, tol), sample::faces_under(&cut, b, &spots, tol));
    let mut out = Vec::new();
    for (f, p, found) in touching {
        let (Some(face), Some(other)) = (faces_a[f], faces_b[f]) else {
            return Err(format!("a contact piece at {p} lies on no face"));
        };
        let na = match found {
            Some(n) => Some(n),
            None => cut.face_normal_at(f, p).map_err(|e| e.to_string())?,
        };
        let nb = b.face_normal_at(other, p).map_err(|e| e.to_string())?;
        // Faces on one surface facing the same way would put the bodies' material on one side:
        // that is an overlap, found before; only opposite normals touch.
        if !matches!((na, nb), (Some(na), Some(nb)) if dot(na, nb) < 0.) {
            continue;
        }
        let area = cut.face_area(f).map_err(|e| e.to_string())?.ok_or("a contact piece has no area")?;
        let patch = if with_patch { Some(patch(&cut, f, na.expect("checked above"), &mut mesh)?) } else { None };
        out.push(Piece { face, other, area, patch });
    }
    if let (Some(keep), false) = (keep, out.is_empty()) {
        keep(Imprinted { cut, made, points });
    }
    Ok(out)
}

/// [`pieces`] of `a` against each of `tools` at once: `a` imprinted once with the tools joined as one
/// body `joined` ([`kernel::join_apart`]), its faces sampled once, and each touching point given to the
/// tool whose box holds it. The tools are pairwise apart ([`kernel::apart`]), so no point lies on two.
/// `with_patch[k]` asks for the patches of the pieces on tool k. Each tool's pieces come in the order
/// of the imprinted body's faces, with the tool's own pieces toward `a` where they are whole faces of
/// the tool (below); any kernel failure, or a point no single tool's box holds, is an error, and the
/// caller then asks the pairs one by one ([`pieces`]).
fn pieces_grouped(a: &kernel::Body, tools: &[&kernel::Body], joined: &kernel::Body, with_patch: &[bool]) -> Result<Vec<(Vec<Piece>, Option<Vec<Piece>>)>, String> {
    let (sa, sj) = (a.smlib().map_err(|e| e.to_string())?, joined.smlib().map_err(|e| e.to_string())?);
    let cut = sa.imprint(&sj).map_err(|e| e.to_string())?;
    let cut = match cut {
        Some(cut) => kernel::body_from_smlib(&cut).map_err(|e| e.to_string())?,
        None => a.clone(),
    };
    let points = face_points_normals(&cut, true)?;
    let at: Vec<(usize, Vec3, Option<Vec3>)> = points.iter().enumerate().filter_map(|(f, p)| p.map(|(p, n)| (f, p, n))).collect();
    let classes = joined.classify_points(&at.iter().map(|(_, p, _)| *p).collect::<Vec<_>>()).map_err(|e| e.to_string())?;
    let tols: Vec<f64> = tools.iter().map(|t| (a.size().max(t.size()) * 1e-6).max(1e-6)).collect();
    let boxes: Vec<_> = tools
        .iter()
        .zip(&tols)
        .map(|(t, &tol)| t.exact_bounds().map(|b| b.inflated(tol)).map_err(|e| e.to_string()))
        .collect::<Result<_, _>>()?;
    // the touching points by tool, each with its face of `cut`, its point and the normal found there
    let mut by_tool: Vec<Vec<(usize, Vec3, Option<Vec3>)>> = vec![Vec::new(); tools.len()];
    for (x, class) in at.into_iter().zip(classes) {
        if !matches!(class, kernel::PointClass::OnBoundary) {
            continue;
        }
        let mut owners = boxes.iter().enumerate().filter(|(_, b)| b.contains(x.1)).map(|(k, _)| k);
        match (owners.next(), owners.next()) {
            (Some(k), None) => by_tool[k].push(x),
            _ => return Err(format!("a contact piece at {} lies in no single tool's box", x.1)),
        }
    }
    // The face each point lies on, on `a` and on its tool, by sample.rs's rule as in `pieces`: `a`'s
    // faces asked once for each tolerance the tools give.
    let spots = |ks: &[usize]| {
        let mut spots = vec![None; cut.face_count()];
        for (f, p, _) in ks.iter().flat_map(|&k| &by_tool[k]) {
            spots[*f] = Some(*p);
        }
        spots
    };
    let mut faces_a: Vec<Option<usize>> = vec![None; cut.face_count()];
    let mut asked: Vec<(f64, Vec<usize>)> = Vec::new();
    for (k, &tol) in tols.iter().enumerate() {
        if by_tool[k].is_empty() {
            continue;
        }
        match asked.iter_mut().find(|(t, _)| *t == tol) {
            Some((_, ks)) => ks.push(k),
            None => asked.push((tol, vec![k])),
        }
    }
    for (tol, ks) in asked {
        for (f, face) in sample::faces_under(&cut, a, &spots(&ks), tol).into_iter().enumerate().filter(|(_, face)| face.is_some()) {
            faces_a[f] = face;
        }
    }
    let mut mesh = None;
    let mut out = Vec::with_capacity(tools.len());
    for (k, touching) in by_tool.iter().enumerate() {
        let b = tools[k];
        let faces_b = sample::faces_under(&cut, b, &spots(&[k]), tols[k]);
        let mut found = Vec::new();
        for &(f, p, normal) in touching {
            let (Some(face), Some(other)) = (faces_a[f], faces_b[f]) else {
                return Err(format!("a contact piece at {p} lies on no face"));
            };
            let na = match normal {
                Some(n) => Some(n),
                None => cut.face_normal_at(f, p).map_err(|e| e.to_string())?,
            };
            let nb = b.face_normal_at(other, p).map_err(|e| e.to_string())?;
            if !matches!((na, nb), (Some(na), Some(nb)) if dot(na, nb) < 0.) {
                continue;
            }
            let area = cut.face_area(f).map_err(|e| e.to_string())?.ok_or("a contact piece has no area")?;
            let patch = if with_patch[k] { Some(patch(&cut, f, na.expect("checked above"), &mut mesh)?) } else { None };
            found.push(Piece { face, other, area, patch });
        }
        // The tool's own pieces, where `a`'s pieces show they are whole faces of the tool: each face of the
        // tool that `a` touches is touched by one piece of `a`, of that face's area to 10⁻⁹. `a` then cuts
        // no face of the tool, and imprinting the tool with `a` would give these faces back as they are.
        // Only where `a` comes first in the pair (`with_patch[k]`): the tool's side then has no patches.
        let whole = with_patch[k].then(|| -> Option<Vec<Piece>> {
            let mut back: Vec<Piece> = Vec::with_capacity(found.len());
            for p in &found {
                let full = b.face_area(p.other).ok()??;
                if !((p.area - full).abs() <= 1e-9 * full) {
                    return None;
                }
                back.push(Piece { face: p.other, other: p.face, area: full, patch: None });
            }
            back.sort_by_key(|p| p.face);
            back.windows(2).all(|w| w[0].face != w[1].face).then_some(back)
        });
        out.push((found, whole.flatten()));
    }
    Ok(out)
}

/// Whether the grouped route is to fail as a kernel failure would (`OPENPHYSICS_CAD_FORCE_GROUP_FAILURE`
/// set to 1): for the test that such a model falls back to its pairs and gives what they give.
pub(crate) fn forced_group_failure() -> bool {
    std::env::var_os("OPENPHYSICS_CAD_FORCE_GROUP_FAILURE").is_some_and(|v| v == "1")
}

/// The patch of face `f` of the imprinted body `cut` (stage 7c section 1.1); `na` its outward normal at
/// an interior point. The centroid is exact (`faces::exact_measure`) where the kernel measures the face,
/// else the area centroid of its fine tessellation (`mesh`, made once per imprinted body when needed).
fn patch(cut: &kernel::Body, f: usize, na: Vec3, mesh: &mut Option<Vec<(f64, Vec3, Vec3)>>) -> Result<Patch, String> {
    use kernel::{FaceSurface as S, FaceSurfaceKind as K};
    let kind = kernel::face_surface_kind(cut, f);
    let surface = match kind {
        K::Analytic(S::Plane { .. }) => "plane",
        K::Analytic(S::Cylinder { .. }) => "cylinder",
        _ => "other",
    };
    // per face of `cut`: the tessellation's area, area moment and summed normal (as the kernel winds
    // its triangles, outward), made once per imprinted body when a patch needs them
    let tessellated = |mesh: &mut Option<Vec<(f64, Vec3, Vec3)>>| -> Result<(f64, Vec3, Vec3), String> {
        if mesh.is_none() {
            let chord = (cut.size() * 1e-4).max(1e-5);
            let m = cut.mesh(&kernel::MeshTolerance::chord(chord)).map_err(|e| e.to_string())?;
            let zero = Vec3::new(0., 0., 0.);
            let mut sums = vec![(0., zero, zero); cut.face_count()];
            for (t, &face) in m.triangles.iter().zip(&m.tri_face) {
                let p = |i: u32| m.positions[i as usize];
                let (a, b, c) = (p(t[0]), p(t[1]), p(t[2]));
                let (u, v) = (add(b, scale(a, -1.)), add(c, scale(a, -1.)));
                let n = Vec3::new(u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z, u.x * v.y - u.y * v.x);
                let area = 0.5 * dot(n, n).sqrt();
                let s = &mut sums[face as usize];
                s.0 += area;
                s.1 = add(s.1, scale(add(add(a, b), c), area / 3.));
                s.2 = add(s.2, scale(n, 0.5));
            }
            *mesh = Some(sums);
        }
        let (total, moment, sum) = mesh.as_ref().expect("made above")[f];
        if !(total > 0.) {
            return Err("a contact piece has no triangles".into());
        }
        Ok((total, scale(moment, 1. / total), sum))
    };
    let centroid = match super::faces::exact_measure(cut, f) {
        Ok((_, c)) => Vec3::new(c[0], c[1], c[2]),
        Err(_) => tessellated(mesh)?.1,
    };
    let normal = match kind {
        K::Analytic(S::Plane { .. }) => Some(scale(na, 1. / dot(na, na).sqrt())),
        K::Analytic(S::Cylinder { axis, .. }) => {
            let a = axis.vec();
            Some(scale(a, 1. / dot(a, a).sqrt()))
        }
        _ => {
            // The mean outward normal over the tessellation's triangles, as the kernel winds them
            // (outward); a closed or nearly closed patch has none.
            let (area, _, sum) = tessellated(mesh)?;
            let n = scale(sum, 1. / area);
            let length = dot(n, n).sqrt();
            (length >= 1e-6).then(|| scale(n, 1. / length))
        }
    };
    Ok(Patch { centroid, normal, surface })
}

/// `f` on a thread of its own in scope `s`, with the stack of a kernel job (the 2 MiB of a spawned
/// thread is less than the main thread the worker's other kernel calls run on).
fn at_once<'scope, T: Send + 'scope>(
    s: &'scope std::thread::Scope<'scope, '_>,
    f: impl FnOnce() -> T + Send + 'scope,
) -> std::thread::ScopedJoinHandle<'scope, T> {
    std::thread::Builder::new().stack_size(64 << 20).spawn_scoped(s, f).expect("a thread for a kernel call")
}

/// Each face of `body` as its record has it, by value and not by its place in the body: the surface, the trims with their
/// curves on it, and their edges with the curves, intervals, tolerances and ends, each number to the bit; and whether the
/// material lies on the side of the surface's own normal. `None` for a face no shell uses.
fn by_value(body: &kernel::Body) -> Vec<Option<(String, bool)>> {
    use kernel::api::record::brep::{Loop, Shell};
    let r = body.record();
    let mut forward = vec![None; r.faces.len()];
    for shell in &r.shells {
        if let Shell::Faces { faces, .. } = shell {
            for o in faces {
                forward[o.face as usize] = Some(o.forward);
            }
        }
    }
    let vertex = |v: u32| &r.vertices[v as usize];
    let edge = |e: u32| {
        let e = &r.edges[e as usize];
        json!([e.curve, e.nurbs, e.interval, e.tolerance, vertex(e.vertices[0]), vertex(e.vertices[1])])
    };
    let looped = |l: &Loop| match l {
        Loop::Edges { edges } => Value::Array(edges.iter().map(|u| json!([edge(u.edge), u.forward, u.pcurve])).collect()),
        Loop::Vertex { vertex: v } => json!(vertex(*v)),
    };
    let face = |f: usize| {
        let face = &r.faces[f];
        json!([face.surface, face.nurbs, face.domain, Value::Array(face.loops.iter().map(looped).collect())]).to_string()
    };
    (0..r.faces.len()).map(|f| Some((face(f), forward[f]?))).collect()
}

/// For each face of `a` the face of `region` that is the same to the bit ([`by_value`]) with the material on the other
/// side: a wall that a cut with `a` left as it was. Only where no other face of either body is the same.
fn walls(a: &kernel::Body, region: &kernel::Body) -> Vec<Option<usize>> {
    let (of_a, of_region) = (by_value(a), by_value(region));
    let mut at: std::collections::HashMap<&str, [Vec<usize>; 2]> = std::collections::HashMap::new();
    for (side, faces) in [&of_a, &of_region].into_iter().enumerate() {
        for (f, face) in faces.iter().enumerate() {
            if let Some((value, _)) = face {
                at.entry(value).or_default()[side].push(f);
            }
        }
    }
    let one = |face: &Option<(String, bool)>| {
        let (value, forward) = face.as_ref()?;
        match &at[value.as_str()] {
            [own, there] if own.len() == 1 && there.len() == 1 => there.first().copied().filter(|&g| of_region[g].as_ref().is_some_and(|(_, w)| w != forward)),
            _ => None,
        }
    };
    of_a.iter().map(one).collect()
}

/// The [`walls`] whose point the kernel finds on the face itself when it is asked for the nearest face of `a`. The answer
/// is known, but the kernel fits a face's trims when it is first asked about it, and the area it gives afterwards depends
/// on that in the last digits. So it is asked as [`construction`] asks of the other faces with the region's points: for the
/// nearest face and, where the face's points need the kernel's closest point too, first for the normal.
fn found_walls(a: &kernel::Body, region: &kernel::Body) -> Vec<Option<usize>> {
    let mut same = walls(a, region);
    if same.iter().all(Option::is_none) {
        return same;
    }
    let tol = (a.size().max(region.size()) * 1e-6).max(1e-6);
    let starts = face_starts(a).unwrap_or_default();
    let inner = mesh_points_inside(a);
    let point = |f: usize| {
        same[f]?;
        match onto_surface(a, f, starts.get(f).copied()??) {
            Some(p) => Some((p, true)),
            None => inner.get(f).copied()?.map(|p| (p, false)),
        }
    };
    let points: Vec<Option<(Vec3, bool)>> = (0..same.len()).map(point).collect();
    let found = sample::faces_at(a, &points.iter().map(|p| p.map(|(q, _)| q)).collect::<Vec<_>>(), tol);
    for (f, (p, found)) in points.into_iter().zip(found).enumerate() {
        same[f] = same[f].filter(|_| found == Some(f));
        if let (Some(_), Some((q, false))) = (same[f], p) {
            let _ = a.face_normal_at(f, q);
        }
    }
    same
}

/// For each face of `body` a corner of its mesh that lies on no edge, where it has one: a point on the face, found without
/// asking the kernel about it.
fn mesh_points_inside(body: &kernel::Body) -> Vec<Option<Vec3>> {
    let mut inside = vec![None; body.face_count()];
    let Ok(mesh) = body.mesh(&kernel::MeshTolerance::chord((body.size() * 1e-3).max(1e-4))) else { return inside };
    let bits = |p: &Vec3| [p.x, p.y, p.z].map(f64::to_bits);
    let on_edges: std::collections::HashSet<[u64; 3]> = mesh.edges.iter().flatten().map(bits).collect();
    for (t, &f) in mesh.triangles.iter().zip(&mesh.tri_face) {
        for p in t.iter().map(|&v| &mesh.positions[v as usize]) {
            if inside[f as usize].is_none() && !on_edges.contains(&bits(p)) {
                inside[f as usize] = Some(*p);
            }
        }
    }
    inside
}

/// The contacts of region `r` (version 16 section 6: an enclosure made with `subtract`, or a cavity)
/// with the bodies `from` it was made from (positions before `r`), from the construction: each face
/// of such a body that lies on the region's boundary, facing it, is one piece, the whole face, with
/// its exact area, and its counterpart on the region gets the same area. No imprint and no
/// intersection: the region was cut from these bodies, so it overlaps none of them, and their faces
/// are its inner faces by construction. `None` unless the construction accounts for the region side
/// too, every region face that lies on one of these bodies covered by their faces to 10⁻⁶ of its
/// area (a body face that another body also touches covers only part of it): the pair is then
/// imprinted as any other.
///
/// The kernel's answers depend on what it was asked before in the same process (its pooled kernels share
/// memos, and a body caches what was measured on it), so asking this route's questions first can change
/// the bits of a later imprint of the same bodies, even where this route then hands the pair back to the
/// imprint. What a customer relies on holds: the same document, kernel and worker ask the same questions in
/// the same order, so a replay gives the same bytes from a fresh worker, after other replays and with the
/// import cache on or off (tests/simcase/test_cad_region_contacts_repeat.py).
fn construction(bodies: &[&kernel::Body], r: usize, from: &[usize], as_left: bool) -> Option<Vec<Contact>> {
    // Whether two outward normals face each other; a missing one leaves it to the construction.
    let facing = |n: Option<Vec3>, m: Option<Vec3>| match (n, m) {
        (Some(n), Some(m)) => dot(n, m) < 0.,
        _ => true,
    };
    // The outward normal of face `f` of `body` at `q`, a point within `tol` of it: at `q` itself, or
    // at its closest point on the face where `q` lies outside the face's own tolerance.
    let normal = |body: &kernel::Body, f: usize, q: Vec3| -> Option<Vec3> {
        match body.face_normal_at(f, q).ok()? {
            Some(n) => Some(n),
            None => body.face_normal_at(f, onto_face(body, f, q).ok()?).ok()?,
        }
    };
    let region = bodies[r];
    let mut on_body = vec![false; region.face_count()];
    // the faces of each body that the cut left on the region as they were: nothing is asked of the kernel to find them
    let same: Vec<Vec<Option<usize>>> = from.iter().map(|&i| if as_left && i < r { found_walls(bodies[i], region) } else { vec![None; bodies[i].face_count()] }).collect();
    same.iter().flatten().flatten().for_each(|&g| on_body[g] = true);
    let known = on_body.clone();
    let own = points_normals(region, true, false, &|g| !known[g]).ok()?;
    let mut mapped = vec![0.0f64; region.face_count()];
    let mut out = Vec::new();
    for (&i, same) in from.iter().zip(&same) {
        if i >= r {
            return None;
        }
        let a = bodies[i];
        let tol = (a.size().max(region.size()) * 1e-6).max(1e-6);
        // which region faces lie on this body, facing it: a face of the body within `tol` of the
        // region face's point (the face distance to the trimmed face, not a classification of the
        // point, which can miss a small face at a small angle to its neighbour)
        let at: Vec<(usize, Vec3, Option<Vec3>)> = own.iter().enumerate().filter_map(|(g, p)| p.map(|(q, n)| (g, q, n))).collect();
        let near = sample::faces_at(a, &at.iter().map(|(_, q, _)| Some(*q)).collect::<Vec<_>>(), tol);
        for ((g, q, n), f) in at.iter().zip(near) {
            let Some(f) = f else { continue };
            let nr = n.or_else(|| normal(region, *g, *q));
            // A face of a body the region was cut from that the region lies on faces it: the cut put
            // the region's material outside the body's. The normals confirm it where the kernel gives
            // both; where it gives none (a point at a pole or an apex) the construction decides.
            if facing(nr, normal(a, f, *q)) {
                on_body[*g] = true;
            }
        }
        // the body's faces on the region, facing it: each one piece
        let points = face_points_normals(a, true).ok()?;
        let at: Vec<(usize, Vec3, Option<Vec3>)> = points.iter().enumerate().filter_map(|(f, p)| p.map(|(q, n)| (f, q, n))).collect();
        let others = sample::faces_at(region, &at.iter().map(|(f, q, _)| same[*f].is_none().then_some(*q)).collect::<Vec<_>>(), tol);
        let (mut pa, mut pb, mut mesh) = (Vec::new(), Vec::new(), None);
        for ((f, q, found), other) in at.into_iter().zip(others) {
            let Some(g) = same[f].or(other) else { continue };
            let na = match found {
                Some(n) => n,
                None => normal(a, f, q)?,
            };
            if same[f].is_none() && !facing(normal(region, g, q), Some(na)) {
                continue;
            }
            let area = a.face_area(f).ok()??;
            mapped[g] += area;
            let patch = patch(a, f, na, &mut mesh).ok()?;
            pa.push(Piece { face: f, other: g, area, patch: Some(patch) });
            pb.push(Piece { face: g, other: f, area, patch: None });
        }
        if !pa.is_empty() {
            let area = pa.iter().map(|p| p.area).sum();
            out.push(Contact { a: i, b: r, area: Some(area), pieces_a: pa, pieces_b: pb, whole: false, from_construction: true, measured: false, from_cut: false });
        }
    }
    own_surfaces(bodies, r, &own, &on_body, &mut mapped, &mut out);
    let mut covers = vec![0usize; region.face_count()];
    for c in &out {
        for p in &c.pieces_b {
            covers[p.face] += 1;
        }
    }
    for c in &mut out {
        c.whole = c.pieces_b.iter().all(|p| covers[p.face] == 1);
    }
    for g in 0..region.face_count() {
        // a wall as the cut left it, covered by the face it was
        if known[g] && covers[g] == 1 {
            continue;
        }
        let expected = if on_body[g] { region.face_area(g).ok()?? } else { 0. };
        if (mapped[g] - expected).abs() > 1e-6 * expected.max(mapped[g]) {
            return None;
        }
    }
    Some(out)
}

/// The contact of body `part` with body `hole`, which a cut with a copy of `part` made (every surface, curve and point the
/// same) while nothing changed since: the walls of the hole are the part's faces and the two overlap nowhere, so the
/// kernel is asked neither for their imprints nor for their intersection, which took 35 to 75 s on parts of 300 imported
/// faces. Faces that only look alike prove neither: a plate on its own shifted copy has equal faces that overlap in part.
///
/// The faces are matched as a region's are ([`construction`]). `None`, and the pair is imprinted as any other, unless every
/// face of the part is in the contact and each face of either body in it lies whole on one face of the other. A part all
/// of whose surface is the hole's wall has no material of the other left in it, which the intersection skipped here would
/// otherwise have to show: a cut that left some would have changed a face. So a part flush with the block is imprinted; not tried for a part that reaches out of the
/// other's box. The contact is then the one the imprints give: they cut no face, and each side's pieces are its own faces
/// in their order, with their own areas, the first body's with their patches.
fn stands_in_its_cut(bodies: &[&kernel::Body], part: usize, hole: usize) -> Option<Contact> {
    let (a, b) = (bodies[part], bodies[hole]);
    let (inner, outer) = (a.exact_bounds().ok()?, b.exact_bounds().ok()?.inflated((a.size().max(b.size()) * 1e-6).max(1e-6)));
    if !(outer.contains(inner.min) && outer.contains(inner.max)) {
        return None;
    }
    let mut found = construction(&[a, b], 1, &[0], false)?;
    let (Some(contact), None) = (found.pop(), found.pop()) else { return None };
    let (own, mut walls) = (contact.pieces_a, contact.pieces_b);
    for q in &mut walls {
        q.area = b.face_area(q.face).ok()??;
    }
    walls.sort_by_key(|q| q.face);
    if own.len() != a.face_count() || !whole_faces(a, &own, b, &walls) {
        return None;
    }
    let (first, second) = if part < hole {
        (own, walls)
    } else {
        let (points, mut mesh) = (face_points_normals(b, true).ok()?, None);
        for q in &mut walls {
            let (p, n) = points[q.face]?;
            let n = n.or_else(|| b.face_normal_at(q.face, p).ok().flatten())?;
            q.patch = Some(patch(b, q.face, n, &mut mesh).ok()?);
        }
        (walls, own.into_iter().map(|p| Piece { patch: None, ..p }).collect())
    };
    let area = first.iter().map(|p| p.area).sum();
    Some(Contact { a: part.min(hole), b: part.max(hole), area: Some(area), pieces_a: first, pieces_b: second, whole: true, from_construction: false, measured: false, from_cut: true })
}

/// Moves the pieces of `out` that [`construction`] gave to a neighbour of their region face onto the face that has
/// their surface. The point of a face can lie on its edge with a tangent neighbour, where both faces are at distance 0
/// (NIST FTC-11 (AP242 edition 2): the point of cylinder face 35 on its edge with plane face 34), and the nearest face
/// is then the neighbour: one region face is covered twice and the other not at all, and the whole region was imprinted
/// (about 80 s there, for 48 faces). A piece moves only from a region face covered beyond its area, whose surface is
/// another than the piece's, to the one region face that lies on the bodies, has nothing on it, and has the piece's
/// surface, its area to 10⁻⁶ and the facing normal. The areas are compared after this as before it; a region without
/// such a piece is asked nothing more of the kernel than before, so its imprint, if it comes to that, is the same.
fn own_surfaces(bodies: &[&kernel::Body], r: usize, own: &[Option<(Vec3, Option<Vec3>)>], on_body: &[bool], mapped: &mut [f64], out: &mut [Contact]) {
    let region = bodies[r];
    let near = |x: f64, y: f64| (x - y).abs() <= 1e-6 * x.abs().max(y.abs());
    let area = |g: usize| region.face_area(g).ok().flatten();
    for c in out.iter_mut() {
        let a = bodies[c.a];
        let tol = (a.size().max(region.size()) * 1e-6).max(1e-6);
        for (pa, pb) in c.pieces_a.iter_mut().zip(&mut c.pieces_b) {
            let g = pb.face;
            if same_surface(a, pa.face, region, g, tol) != Some(false) || area(g).is_none_or(|all| near(mapped[g], all) || mapped[g] < all) {
                continue;
            }
            let mut fits = (0..region.face_count()).filter(|&h| {
                on_body[h] && mapped[h] == 0. && same_surface(a, pa.face, region, h, tol) == Some(true) && area(h).is_some_and(|all| near(all, pa.area))
            });
            let (Some(h), None) = (fits.next(), fits.next()) else { continue };
            let facing = own[h].and_then(|(q, n)| Some(dot(n?, a.face_normal_at(pa.face, q).ok()??) < 0.));
            if facing != Some(true) {
                continue;
            }
            mapped[g] -= pa.area;
            mapped[h] += pa.area;
            pa.other = h;
            pb.face = h;
        }
    }
}

/// Whether face `f` of `a` and face `g` of `b` lie on one plane, cylinder, cone, sphere or torus, to `tol`: not when only
/// one of them is such a surface and the other free-form; `None` where both are free-form.
fn same_surface(a: &kernel::Body, f: usize, b: &kernel::Body, g: usize, tol: f64) -> Option<bool> {
    use kernel::{FaceSurface as S, FaceSurfaceKind as K};
    let (x, y) = match (kernel::face_surface_kind(a, f), kernel::face_surface_kind(b, g)) {
        (K::Analytic(x), K::Analytic(y)) => (x, y),
        (K::Analytic(_), _) | (_, K::Analytic(_)) => return Some(false),
        _ => return None,
    };
    let size = a.size().max(b.size());
    let len = |v: Vec3| dot(v, v).sqrt();
    let cross = |m: Vec3, n: Vec3| Vec3::new(m.y * n.z - m.z * n.y, m.z * n.x - m.x * n.z, m.x * n.y - m.y * n.x);
    let along = |m: Vec3, n: Vec3| size * len(cross(m, n)) <= tol;
    let on_axis = |p: Vec3, q: Vec3, n: Vec3| len(cross(q - p, n)) <= tol;
    let close = |x: f64, y: f64| (x - y).abs() <= tol;
    Some(match (x, y) {
        (S::Plane { normal: m, point: p }, S::Plane { normal: n, point: q }) => along(m.vec(), n.vec()) && close(dot(q - p, m.vec()), 0.),
        (S::Cylinder { origin: p, axis: m, radius: s }, S::Cylinder { origin: q, axis: n, radius: t }) => {
            along(m.vec(), n.vec()) && on_axis(p, q, m.vec()) && close(s, t)
        }
        (S::Cone { apex: p, axis: m, half_angle: s }, S::Cone { apex: q, axis: n, half_angle: t }) => {
            along(m.vec(), n.vec()) && len(q - p) <= tol && close(size * s, size * t)
        }
        (S::Sphere { center: p, radius: s }, S::Sphere { center: q, radius: t }) => len(q - p) <= tol && close(s, t),
        (S::Torus { center: p, axis: m, major: s, minor: u }, S::Torus { center: q, axis: n, major: t, minor: v }) => {
            along(m.vec(), n.vec()) && len(q - p) <= tol && close(s, t) && close(u, v)
        }
        _ => false,
    })
}

/// The touching and overlapping pairs of `bodies` (in the order of their `new` features).
/// `made_from[j]` lists the positions of the bodies region j was made from (version 16 section 6),
/// empty for any other body: those pairs take their contacts from the construction where it
/// accounts for them ([`construction`]), the others, and those where it does not, are imprinted.
/// A body with many partners is imprinted, sampled and intersected once per group of partners apart
/// from one another ([`apart_groups`], [`pieces_grouped`]); what a group cannot answer, its pairs do,
/// and every answer is read in the pairs' order, so an overlap names the pair it named before.
///
/// `cut_from[j]` lists the positions of the bodies that body j was cut with copies of; their pairs take their contact
/// from [`stands_in_its_cut`] where it gives one.
pub fn meeting(bodies: &[&kernel::Body], made_from: &[Vec<usize>], cut_from: &[Vec<usize>]) -> Result<Meeting, Error> {
    let mut found = Meeting::default();
    let built: Vec<Option<Vec<Contact>>> = (0..bodies.len())
        .map(|j| match made_from.get(j) {
            Some(from) if !from.is_empty() => construction(bodies, j, from, true),
            _ => None,
        })
        .collect();
    // The pairs in their order: a region's contacts from its construction, or a pair whose boxes meet.
    enum Job {
        Built(usize, usize),
        Pair(usize, usize),
        // the contact of a body with the one its copy cut
        Cut(Box<Contact>),
    }
    let mut jobs = Vec::new();
    for i in 0..bodies.len() {
        for j in i + 1..bodies.len() {
            if built[j].is_some() && made_from[j].contains(&i) {
                jobs.push(Job::Built(i, j));
                continue;
            }
            let (a, b) = (bodies[i], bodies[j]);
            let gap = (a.size().max(b.size()) * 1e-6).max(1e-6);
            if !apart(a, b, gap) {
                let cut_with = |j: usize, i: usize| cut_from.get(j).is_some_and(|from| from.contains(&i));
                let stands = if cut_with(j, i) { Some((i, j)) } else { cut_with(i, j).then_some((j, i)) };
                if let Some(contact) = stands.and_then(|(part, cut)| stands_in_its_cut(bodies, part, cut)) {
                    jobs.push(Job::Cut(Box::new(contact)));
                    continue;
                }
                jobs.push(Job::Pair(i, j));
            }
        }
    }
    // Each body's volume once, for the pairs that need it.
    let mut volumes: Vec<Option<Result<f64, String>>> = vec![None; bodies.len()];
    for job in &jobs {
        if let Job::Pair(i, j) = *job {
            for k in [i, j] {
                if volumes[k].is_none() {
                    volumes[k] = Some(volume(bodies[k]));
                }
            }
        }
    }
    let volume_of = |k: usize| -> Result<f64, String> { volumes[k].clone().expect("measured above") };
    let pairs: Vec<(usize, usize)> = jobs.iter().filter_map(|j| if let Job::Pair(i, j) = *j { Some((i, j)) } else { None }).collect();
    // A body that touches many others (a package's underfill around its bumps) is asked about them a
    // group at a time: its partners in groups of bodies pairwise apart, each group one imprint, one
    // sampling of the body's faces and one intersection, where a pair at a time would imprint and
    // sample the whole body once for every partner.
    let mut partners: Vec<Vec<usize>> = vec![Vec::new(); bodies.len()];
    for &(i, j) in &pairs {
        partners[i].push(j);
        partners[j].push(i);
    }
    struct Group {
        hub: usize,
        members: Vec<usize>,
    }
    let mut groups: Vec<Group> = Vec::new();
    for (hub, around) in partners.iter().enumerate() {
        groups.extend(apart_groups(bodies, around).into_iter().map(|members| Group { hub, members }));
    }
    // (hub, partner) -> its group and the partner's place in it
    let mut place: std::collections::HashMap<(usize, usize), (usize, usize)> = std::collections::HashMap::new();
    for (g, group) in groups.iter().enumerate() {
        for (k, &m) in group.members.iter().enumerate() {
            place.insert((group.hub, m), (g, k));
        }
    }
    type Grouped = (Result<Vec<(Vec<Piece>, Option<Vec<Piece>>)>, String>, bool);
    let run_group = |g: usize| -> Grouped {
        let Group { hub, members } = &groups[g];
        let (h, tools) = (bodies[*hub], members.iter().map(|&m| bodies[m]).collect::<Vec<_>>());
        let owned: Vec<kernel::Body> = tools.iter().map(|&t| t.clone()).collect();
        let joined = match kernel::join_apart(&owned) {
            _ if forced_group_failure() => return (Err("a grouped imprint failed (forced)".into()), false),
            Ok(Some(joined)) => joined,
            Ok(None) => return (Err("tools that cannot be joined".into()), false),
            Err(e) => return (Err(e.to_string()), false),
        };
        let with_patch: Vec<bool> = members.iter().map(|&m| *hub < m).collect();
        std::thread::scope(|s| {
            let found = at_once(s, || pieces_grouped(h, &tools, &joined, &with_patch));
            // The group overlaps none of its members by more than any pair's threshold when the whole
            // intersection is at most the smallest of them: each pair's part of it is no larger.
            let limit = members.iter().map(|&m| Ok::<f64, String>(1e-9 * volume_of(*hub)?.min(volume_of(m)?))).collect::<Result<Vec<_>, _>>();
            let cleared = match (kernel::boolean(h, &joined, BoolOp::Intersect), limit) {
                (Ok(None), Ok(_)) => true,
                (Ok(Some(common)), Ok(limit)) => volume(&common).is_ok_and(|v| v <= limit.into_iter().fold(f64::INFINITY, f64::min)),
                _ => false,
            };
            (found.join().unwrap_or_else(|panic| std::panic::resume_unwind(panic)), cleared)
        })
    };
    // The kernel calls of a pair, given the pieces its groups answered (ga for a, gb for b) and whether a
    // group cleared it of overlap. The intersection and the two imprints are independent kernel calls,
    // each answering the same on any of the kernel's pooled kernels: they run at once (`at_once`), and
    // their answers are read in the order the pair was decided one call after another, the imprints'
    // only where there is no overlap, b's only after a's succeeded.
    type Answer = (
        Option<kernel::Result<Option<kernel::Body>>>,
        std::thread::Result<Result<Vec<Piece>, String>>,
        std::thread::Result<Result<Vec<Piece>, String>>,
    );
    let imprints = std::sync::Mutex::new(std::collections::BTreeMap::new());
    let keeping = pairs.len() <= KEPT_PAIRS;
    let keep = |of: (usize, usize), made: Imprinted| {
        let mut kept = imprints.lock().unwrap_or_else(std::sync::PoisonError::into_inner);
        // the pairs are asked in any order: the body's first tool is the one of the lowest position
        let before = kept.range((of.0, 0)..=(of.0, usize::MAX)).next().map(|(&at, _)| at);
        if before.is_none_or(|at| of < at) {
            before.and_then(|at| kept.remove(&at));
            kept.insert(of, made);
        }
    };
    let ask = |k: usize, ga: Option<Vec<Piece>>, gb: Option<Vec<Piece>>, cleared: bool| -> Answer {
        let (i, j) = pairs[k];
        let (a, b) = (bodies[i], bodies[j]);
        let (keep_a, keep_b) = (|made: Imprinted| keep((i, j), made), |made: Imprinted| keep((j, i), made));
        std::thread::scope(|s| {
            let pb = gb.is_none().then(|| at_once(s, || pieces(b, a, false, keeping.then_some(&keep_b))));
            let pa = ga.is_none().then(|| at_once(s, || pieces(a, b, true, keeping.then_some(&keep_a))));
            let common = (!cleared).then(|| kernel::boolean(a, b, BoolOp::Intersect));
            let pa = pa.map_or_else(|| Ok(Ok(ga.expect("from its group"))), |h| h.join());
            let pb = pb.map_or_else(|| Ok(Ok(gb.expect("from its group"))), |h| h.join());
            (common, pa, pb)
        })
    };
    // The pairs no group holds on either side are asked beside the groups, on the same threads; the
    // others once the groups have answered.
    let alone: Vec<usize> = (0..pairs.len()).filter(|&k| {
        let (i, j) = pairs[k];
        !place.contains_key(&(i, j)) && !place.contains_key(&(j, i))
    }).collect();
    enum Done {
        Group(Grouped),
        Pair(Answer),
    }
    let mut first = each_at_once(groups.len() + alone.len(), |t| {
        if t < groups.len() { Done::Group(run_group(t)) } else { Done::Pair(ask(alone[t - groups.len()], None, None, false)) }
    })
    .into_iter();
    let grouped: Vec<Grouped> = first.by_ref().take(groups.len()).map(|d| match d { Done::Group(g) => g, Done::Pair(_) => unreachable!("groups come first") }).collect();
    let mut asked: Vec<Option<Answer>> = (0..pairs.len()).map(|_| None).collect();
    for (&k, d) in alone.iter().zip(first) {
        let Done::Pair(answer) = d else { unreachable!("pairs come after the groups") };
        asked[k] = Some(answer);
    }
    // x's pieces toward y from a group: x's own group pass with y in it, else y's with x in it where
    // x's side came back as whole faces. A group's answer is taken only where every piece is a whole face
    // of x with x's own area for it, to the bit: imprinted with the partners joined, a face that the tool
    // splits can measure differently in the last place than imprinted with y alone, so such a pair is asked
    // on its own below, as it was before groups, and the reply is the same to the byte.
    let whole_of_x = |x: usize, found: Vec<Piece>| -> Option<Vec<Piece>> {
        found
            .iter()
            .all(|p| matches!(bodies[x].face_area(p.face), Ok(Some(full)) if full.to_bits() == p.area.to_bits()))
            .then_some(found)
    };
    let from_group = |x: usize, y: usize| -> Option<Vec<Piece>> {
        if let Some(&(g, k)) = place.get(&(x, y)) {
            return grouped[g].0.as_ref().ok().and_then(|found| whole_of_x(x, found[k].0.clone()));
        }
        let &(g, k) = place.get(&(y, x))?;
        grouped[g].0.as_ref().ok().and_then(|found| found[k].1.clone()).and_then(|found| whole_of_x(x, found))
    };
    let cleared = |i: usize, j: usize| [(i, j), (j, i)].iter().any(|key| place.get(key).is_some_and(|&(g, _)| grouped[g].1));
    // The other pairs, on up to as many threads as the machine has cores; each result is read below in
    // the pairs' order, as one call after another read them.
    let rest: Vec<usize> = (0..pairs.len()).filter(|&k| asked[k].is_none()).collect();
    let later = each_at_once(rest.len(), |t| {
        let k = rest[t];
        let (i, j) = pairs[k];
        ask(k, from_group(i, j), from_group(j, i), cleared(i, j))
    });
    for (&k, answer) in rest.iter().zip(later) {
        asked[k] = Some(answer);
    }
    let mut answers = asked.into_iter().map(|a| a.expect("every pair asked"));
    for job in jobs {
        let (i, j) = match job {
            Job::Built(i, j) => {
                let contacts = built[j].as_ref().expect("built above");
                found.contacts.extend(contacts.iter().filter(|c| c.a == i).cloned());
                continue;
            }
            Job::Pair(i, j) => (i, j),
            Job::Cut(contact) => {
                found.contacts.push(*contact);
                continue;
            }
        };
        let (common, pa, pb) = answers.next().expect("every pair answered");
        // An overlap above 1e-9 of the smaller volume is an overlap; below, kernel tolerance.
        let smaller = volume_of(i)?.min(volume_of(j)?);
        match common.unwrap_or(Ok(None)) {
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
        let both = match pa.unwrap_or_else(|panic| std::panic::resume_unwind(panic)) {
            Err(e) => Err(e),
            Ok(pa) => pb.unwrap_or_else(|panic| std::panic::resume_unwind(panic)).map(|pb| (pa, pb)),
        };
        match both {
            Ok((pa, pb)) if pa.is_empty() && pb.is_empty() => {}
            Ok((pa, pb)) => {
                let area = pa.iter().map(|p| p.area).sum();
                let whole = whole_faces(bodies[i], &pa, bodies[j], &pb);
                found.contacts.push(Contact { a: i, b: j, area: Some(area), pieces_a: pa, pieces_b: pb, whole, from_construction: false, measured: false, from_cut: false });
            }
            Err(_) => found.contacts.push(Contact { a: i, b: j, area: None, pieces_a: Vec::new(), pieces_b: Vec::new(), whole: false, from_construction: false, measured: false, from_cut: false }),
        }
    }
    found.imprints = imprints.into_inner().unwrap_or_else(std::sync::PoisonError::into_inner);
    Ok(found)
}

/// The fewest bodies a body must touch before its partners are asked about a group at a time.
const GROUPED_FROM: usize = 8;
/// The fewest partners a group holds. A group of two saves one imprint of the hub at most, and where a
/// partner leaves the hub a face that is not whole (a die under an underfill with a hole round each
/// bump), that pair is imprinted again on its own anyway; its two pairs are then asked on their own from
/// the start, beside the groups.
const GROUP_LEAST: usize = 3;

/// `around` (positions, in their order) in groups of bodies pairwise apart ([`kernel::apart`]), each
/// partner in the first group it is apart from all of; only the groups of [`GROUP_LEAST`] or more, and none unless
/// there are at least [`GROUPED_FROM`] partners and at most half as many groups (a body whose partners
/// mostly touch one another is asked a pair at a time).
pub(crate) fn apart_groups(bodies: &[&kernel::Body], around: &[usize]) -> Vec<Vec<usize>> {
    if around.len() < GROUPED_FROM {
        return Vec::new();
    }
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for &p in around {
        let fits = |g: &Vec<usize>| g.iter().all(|&m| kernel::apart(bodies[m], bodies[p]).unwrap_or(false));
        match groups.iter_mut().find(|g| fits(g)) {
            Some(g) => g.push(p),
            None => groups.push(vec![p]),
        }
    }
    if 2 * groups.len() > around.len() {
        return Vec::new();
    }
    groups.retain(|g| g.len() >= GROUP_LEAST);
    groups
}

/// Whether a contact's pieces are whole faces on both sides, one face of `a` on one face of `b` (the
/// meaning of `Contact::whole`): every piece has its face's whole area to 10⁻⁹, no face carries two
/// pieces, and each piece of `a` on face g of `b` is matched by the piece of `b` on g that lies on it.
/// Imprinting either body with the other then cuts no face at the contact.
fn whole_faces(a: &kernel::Body, pa: &[Piece], b: &kernel::Body, pb: &[Piece]) -> bool {
    let full = |body: &kernel::Body, p: &Piece| {
        body.face_area(p.face).ok().flatten().is_some_and(|area| (p.area - area).abs() <= 1e-9 * area)
    };
    let distinct = |pieces: &[Piece]| {
        let mut faces: Vec<usize> = pieces.iter().map(|p| p.face).collect();
        faces.sort_unstable();
        faces.windows(2).all(|w| w[0] != w[1])
    };
    !pa.is_empty()
        && pa.len() == pb.len()
        && distinct(pa)
        && distinct(pb)
        && pa.iter().all(|p| full(a, p))
        && pb.iter().all(|q| full(b, q))
        && pa.iter().all(|p| pb.iter().any(|q| q.face == p.other && q.other == p.face))
}

/// `f(k)` for each k below `n`, on up to as many threads as the machine has cores, in k's order.
pub fn each_at_once<T: Send>(n: usize, f: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let workers = std::thread::available_parallelism().map_or(1, |c| c.get()).min(n).max(1);
    let slots: Vec<std::sync::Mutex<Option<T>>> = (0..n).map(|_| std::sync::Mutex::new(None)).collect();
    let next = std::sync::atomic::AtomicUsize::new(0);
    std::thread::scope(|s| {
        let work = || loop {
            let k = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            if k >= n {
                break;
            }
            let value = f(k);
            *slots[k].lock().unwrap_or_else(std::sync::PoisonError::into_inner) = Some(value);
        };
        let handles: Vec<_> = (1..workers).map(|_| at_once(s, work)).collect();
        work();
        for h in handles {
            h.join().unwrap_or_else(|panic| std::panic::resume_unwind(panic));
        }
    });
    slots.into_iter().map(|m| m.into_inner().unwrap_or_else(std::sync::PoisonError::into_inner).expect("every slot filled")).collect()
}

/// Worker protocol 12 (cad_document_v17.md section 11): the exact surface of face `face` of `body` for a pair in
/// contact, its values as the kernel holds them (in the body's own place, which for an assembly is its instance's), with
/// `outward` +1 where the body's outward normal at `at`, a point on the face, points along the surface's own normal (away
/// from the axis of a cylinder or cone, from the centre of a sphere, from the tube's centre circle of a torus) and -1
/// where it points the other way (a hole). A plane or a free-form face gives its kind alone, as the face table names it.
pub fn contact_surface(body: &kernel::Body, face: usize, at: Option<Vec3>) -> Value {
    use kernel::{FaceSurface as S, FaceSurfaceKind as K};
    let v = |p: Vec3| json!([p.x, p.y, p.z]);
    let sub = |a: Vec3, b: Vec3| add(a, scale(b, -1.));
    let radial = |w: Vec3, a: Vec3| sub(w, scale(a, dot(w, a)));
    // the sign of the body's outward normal against the surface's own normal there, or null where either is not found
    let outward = |own: &dyn Fn(Vec3) -> Vec3| -> Value {
        let Some(q) = at else { return Value::Null };
        match body.face_normal_at(face, q) {
            Ok(Some(n)) => {
                let d = dot(n, own(q));
                if d > 0. { json!(1) } else if d < 0. { json!(-1) } else { Value::Null }
            }
            _ => Value::Null,
        }
    };
    match kernel::face_surface_kind(body, face) {
        K::Analytic(S::Cylinder { origin, axis, radius }) => {
            let a = axis.vec();
            json!({"kind": "cylinder", "origin_mm": v(origin), "axis": v(a), "radius_mm": radius,
                "outward": outward(&|q| radial(sub(q, origin), a))})
        }
        K::Analytic(S::Cone { apex, axis, half_angle }) => {
            // the axis points into the cone: the surface's own normal leans away from the axis and back along it
            let a = axis.vec();
            json!({"kind": "cone", "apex_mm": v(apex), "axis": v(a), "half_angle_rad": half_angle,
                "outward": outward(&|q| {
                    let r = radial(sub(q, apex), a);
                    let l = dot(r, r).sqrt();
                    if l > 0. { add(scale(r, half_angle.cos() / l), scale(a, -half_angle.sin())) } else { scale(a, -1.) }
                })})
        }
        K::Analytic(S::Sphere { center, radius }) => {
            json!({"kind": "sphere", "center_mm": v(center), "radius_mm": radius, "outward": outward(&|q| sub(q, center))})
        }
        K::Analytic(S::Torus { center, axis, major, minor }) => {
            let a = axis.vec();
            json!({"kind": "torus", "center_mm": v(center), "axis": v(a), "major_mm": major, "minor_mm": minor,
                "outward": outward(&|q| {
                    let r = radial(sub(q, center), a);
                    let l = dot(r, r).sqrt();
                    let ring = if l > 0. { add(center, scale(r, major / l)) } else { center };
                    sub(q, ring)
                })})
        }
        _ => json!({"kind": super::faces::surface(body, face)}),
    }
}

/// The tag of a contact area: `~<a>|<b>`.
pub fn tag(a: &str, b: &str) -> String {
    format!("~{a}|{b}")
}

/// Protocol 5 `contacts`: for each touching pair its bodies, tag, exact area and the face pairs
/// that meet in it, named by `name(body position, kernel face)`. Protocol 10 (stage 7c section 1.1)
/// adds `patches`, one per piece of the first body in the order of its faces: area, centroid, normal
/// (null where a curved patch's mean normal cancels) and surface kind.
///
/// With `areas` (`--contact-pairs`, version 16 section 18.2.1) each contact also gives `pair_areas_mm2`: for each pair of
/// `faces` the sum of its pieces' areas. Protocol 12 (cad_document_v17.md section 11): a pair whose interface state is
/// `contact` (`in_contact`, by the bodies' IDs) also gives `surfaces`, for each pair of `faces` the exact surfaces of its
/// two faces ([`contact_surface`]); every other pair's entry is as before.
pub fn contacts_json(
    meeting: &Meeting,
    ids: &[&str],
    name: &dyn Fn(usize, usize) -> String,
    areas: bool,
    bodies: &[kernel::Body],
    in_contact: &dyn Fn(&str, &str) -> bool,
) -> Value {
    // protocol 12: a point on each face of a pair in contact, for its surface's `outward`, found once per body
    let mut wanted: Vec<std::collections::BTreeSet<usize>> = vec![Default::default(); bodies.len()];
    for c in meeting.contacts.iter().filter(|c| in_contact(ids[c.a], ids[c.b])) {
        for (fa, fb) in c.pairs() {
            wanted[c.a].insert(fa);
            wanted[c.b].insert(fb);
        }
    }
    let points: Vec<Vec<Option<Vec3>>> = wanted
        .iter()
        .enumerate()
        .map(|(k, faces)| if faces.is_empty() { Vec::new() } else { face_points_where(&bodies[k], &|f| faces.contains(&f)).unwrap_or_default() })
        .collect();
    let surface = |k: usize, f: usize| contact_surface(&bodies[k], f, points[k].get(f).copied().flatten());
    Value::Array(
        meeting
            .contacts
            .iter()
            .map(|c| {
                let pairs = c.pairs();
                let faces: Vec<_> = pairs.iter().map(|&(fa, fb)| json!([name(c.a, fa), name(c.b, fb)])).collect();
                let mut order: Vec<&Piece> = c.pieces_a.iter().collect();
                order.sort_by_key(|p| p.face);
                let patches: Vec<_> = order
                    .iter()
                    .filter_map(|p| p.patch.as_ref().map(|q| (p.area, q)))
                    .map(|(area, q)| {
                        json!({"area_mm2": area, "centroid_mm": [q.centroid.x, q.centroid.y, q.centroid.z],
                            "normal": q.normal.map(|n| [n.x, n.y, n.z]), "surface": q.surface})
                    })
                    .collect();
                let mut entry = json!({"bodies":[ids[c.a], ids[c.b]],"tag":tag(ids[c.a], ids[c.b]),"area_mm2":c.area,"faces":faces,
                    "patches":patches});
                if in_contact(ids[c.a], ids[c.b]) {
                    entry["surfaces"] = json!(pairs.iter().map(|&(fa, fb)| json!([surface(c.a, fa), surface(c.b, fb)])).collect::<Vec<_>>());
                }
                if areas {
                    let on = |&pair: &(usize, usize)| c.pieces_a.iter().filter(|p| (p.face, p.other) == pair).map(|p| p.area).sum::<f64>();
                    entry["pair_areas_mm2"] = json!(pairs.iter().map(on).collect::<Vec<f64>>());
                }
                entry
            })
            .collect(),
    )
}

/// The area of each face of body `body` (kernel index) covered by contact areas.
pub fn covered(meeting: &Meeting, body: usize) -> Vec<(usize, f64, bool)> {
    let mut out: Vec<(usize, f64, bool)> = Vec::new();
    for c in &meeting.contacts {
        let side = if c.a == body {
            &c.pieces_a
        } else if c.b == body {
            &c.pieces_b
        } else {
            continue;
        };
        for p in side {
            match out.iter_mut().find(|(f, _, _)| *f == p.face) {
                Some((_, a, whole)) => {
                    *a += p.area;
                    *whole |= c.from_construction;
                }
                None => out.push((p.face, p.area, c.from_construction)),
            }
        }
    }
    out
}

/// The exposed area of a face of `area` (mm², the face table's) that contacts cover by `covered` (mm²): 0 for a face a
/// region's construction covers whole (`whole`, [`covered`]), else what is left, clipped to 0 below 10⁻⁹ of the face
/// (the face table's integral and the contacts' are two readings of one boundary).
pub fn exposed(area: f64, covered: f64, whole: bool) -> f64 {
    if whole {
        return 0.;
    }
    let exposed = (area - covered).max(0.);
    if exposed <= 1e-9 * area { 0. } else { exposed }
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
    /// The vertex within `tol` of `p`, if there is one; nothing is added.
    fn find(&self, p: Vec3) -> Option<u32> {
        let c = self.cell(p);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(found) = self.grid.get(&[c[0] + dx, c[1] + dy, c[2] + dz]) {
                        for &i in found {
                            let d = add(self.points[i as usize], scale(p, -1.));
                            if dot(d, d).sqrt() <= self.tol {
                                return Some(i);
                            }
                        }
                    }
                }
            }
        }
        None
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
/// `name(body, kernel face)`), with the contact areas of their meeting (`prepared`) imprinted and shared, curved
/// edges and faces sampled for `sizing` ([`sample`]).
pub fn plc(
    ids: &[&str],
    bodies: &[&kernel::Body],
    prepared: &Prepared,
    name: &dyn Fn(usize, usize) -> String,
    sizing: Sizing,
) -> Result<Result<Value, Unsampled>, Error> {
    sample::build(ids, bodies, prepared, name, sizing)
}

#[cfg(test)]
mod tests {
    use super::{Contact, construction, face_points_normals, own_surfaces, same_surface};

    use kernel::api::BoolOp;
    use kernel::api::record::Vec3;
    use solidcraft_kernel as kernel;

    #[test]
    fn answers_asked_at_once_are_read_in_their_order_and_the_first_refusal_is_the_lowest() {
        // an assembly's bodies are measured at once (placement.rs) and read in their order: the later ones finish
        // first here, and the answers still come back by position, so the first refusal read is the first body's
        // that fails, as when the bodies were measured one after another
        let answers = super::each_at_once(8, |k| {
            std::thread::sleep(std::time::Duration::from_millis(10 * (8 - k as u64)));
            if k == 3 || k == 6 { Err(format!("body {k}")) } else { Ok(k) }
        });
        assert_eq!(answers.iter().map(|a| a.clone().unwrap_or(usize::MAX)).collect::<Vec<_>>(), [0, 1, 2, usize::MAX, 4, 5, usize::MAX, 7]);
        let read = || -> Result<Vec<usize>, String> {
            let mut seen = Vec::new();
            for a in answers.clone() {
                seen.push(a?);
            }
            Ok(seen)
        };
        assert_eq!(read(), Err("body 3".to_string()));
    }

    #[test]
    fn a_face_the_construction_covers_whole_reads_no_exposed_area() {
        // the face table's integral and the contact's read one boundary two ways (NIST FTC-11 face 1226: 0.529201
        // against 0.522901 mm2, vertices 0.0025 mm off their edges' lines): whole from the construction, it is 0
        assert_eq!(super::exposed(0.529201, 0.522901, true), 0.0);
        assert_eq!(super::exposed(0.529201, 0.0, true), 0.0);
        // a contact the imprint found: what is left, as before
        assert!((super::exposed(0.529201, 0.522901, false) - 0.0063).abs() < 1e-12);
        // within 1e-9 of the face: rounding, 0
        assert_eq!(super::exposed(1.0, 1.0 - 5e-10, false), 0.0);
        assert_eq!(super::exposed(1.0, 1.5, false), 0.0);
        assert_eq!(super::exposed(2.0, 0.5, false), 1.5);
    }

    /// A cylinder of radius 5 and height 10 and the box around it with the cylinder cut out.
    fn cylinder_in_box() -> (kernel::Body, kernel::Body) {
        let body = kernel::cylinder(Vec3::new(0., 0., 0.), Vec3::new(0., 0., 1.), 5., 10.).expect("a cylinder");
        let around = kernel::box_solid(Vec3::new(-8., -8., -3.), Vec3::new(8., 8., 13.)).expect("a box");
        let region = kernel::boolean(&around, &body, BoolOp::Cut).expect("the cut").expect("a region");
        (body, region)
    }

    #[test]
    fn a_region_s_contacts_from_its_construction_cover_their_faces_whole_and_an_imprint_s_do_not() {
        let (body, region) = cylinder_in_box();
        let bodies = [&body, &region];
        // the region made from the cylinder: its contacts are taken from the construction, every face whole
        let built = super::meeting(&bodies, &[vec![], vec![0]], &[]).expect("the meeting");
        assert!(!built.contacts.is_empty() && built.contacts.iter().all(|c| c.from_construction));
        for k in 0..2 {
            let faces = super::covered(&built, k);
            assert_eq!(faces.len(), 3, "the cylinder's three faces and the region's three inner faces");
            for (face, covered, whole) in faces {
                assert!(whole, "body {k} face {face}");
                // whatever the face table's own integral reads (here 1 % more than the contact's), the face is covered
                assert_eq!(super::exposed(covered * 1.01, covered, whole), 0.0);
            }
        }
        // the same two bodies, the region not said to be made from the cylinder: the imprint finds the contact, and a
        // face table area above the contact's leaves that much exposed, as before
        let found = super::meeting(&bodies, &[vec![], vec![]], &[]).expect("the meeting");
        assert!(!found.contacts.is_empty() && found.contacts.iter().all(|c| !c.from_construction));
        for (face, covered, whole) in super::covered(&found, 0) {
            assert!(!whole, "face {face}");
            assert!((super::exposed(covered * 1.01, covered, whole) - covered * 0.01).abs() <= 1e-12 * covered);
        }
    }

    /// A block with a ball cut out of it, and the box around it with that body cut out.
    fn ball_cut_in_box() -> (kernel::Body, kernel::Body) {
        let ball = kernel::sphere(Vec3::new(1., -2., 0.5), 4.).expect("a sphere");
        let block = kernel::box_solid(Vec3::new(-3., -2., -1.), Vec3::new(2., 3., 4.)).expect("a box");
        let shaped = kernel::boolean(&block, &ball, BoolOp::Cut).expect("the cut").expect("a body");
        let around = kernel::box_solid(Vec3::new(-9., -9., -9.), Vec3::new(9., 9., 9.)).expect("a box");
        let hole = kernel::boolean(&around, &shaped, BoolOp::Cut).expect("the cut").expect("a region");
        (shaped, hole)
    }

    #[test]
    fn the_walls_a_cut_left_as_they_were_give_the_contacts_the_kernel_finds() {
        // a drawn cylinder's faces come out of the cut in another form: none is a wall left as it was
        for ((a, r), any) in [(cylinder_in_box(), false), (ball_cut_in_box(), true)] {
            let (a, r) = (&a, &r);
            let walls = super::walls(a, r);
            assert_eq!(walls.iter().any(Option::is_some), any, "{walls:?}");
            let found = |as_left| {
                let contacts = construction(&[a, r], 1, &[0], as_left).expect("the contacts from the construction");
                contacts.into_iter().map(|c| (c.whole, c.pieces_a.iter().map(|p| (p.face, p.other, p.area)).collect::<Vec<_>>(), c.pieces_b.iter().map(|p| (p.face, p.other, p.area)).collect::<Vec<_>>())).collect::<Vec<_>>()
            };
            assert_eq!(found(true), found(false));
            for (f, g) in walls.iter().enumerate().filter_map(|(f, g)| Some((f, (*g)?))) {
                assert!(found(false)[0].1.iter().any(|&(own, other, _)| (own, other) == (f, g)));
            }
        }
    }

    #[test]
    fn a_face_s_own_body_kept_for_its_normals_answers_as_a_fresh_one() {
        let bits = |n: Option<Vec3>| n.map(|n| [n.x, n.y, n.z].map(f64::to_bits));
        for (body, region) in [cylinder_in_box(), ball_cut_in_box()] {
            for body in [&body, &region] {
                let points = super::face_points(body).expect("the points");
                // the same face twice, and after a point off it
                for (f, q) in points.iter().enumerate().filter_map(|(f, q)| Some((f, (*q)?))) {
                    for q in [q, q + Vec3::new(0.7, 0.7, 0.7), q] {
                        let fresh = super::sample::face_alone(body, f).expect("the face alone").face_normal_at(0, q).ok().flatten();
                        assert_eq!(bits(super::sample::normal_alone(&body.clone(), f, q).expect("the face alone")), bits(fresh), "face {f}");
                    }
                }
            }
        }
    }

    #[test]
    fn a_wall_that_differs_in_the_last_bit_is_no_wall_left_as_it_was() {
        use kernel::api::record::brep::Loop;
        let (body, region) = ball_cut_in_box();
        let same = super::walls(&body, &region);
        let g = same.iter().flatten().copied().next().expect("a wall");
        let uses = |r: &kernel::api::record::brep::Brep, g: usize, v: usize| {
            r.faces[g].loops.iter().any(|l| match l {
                Loop::Edges { edges } => edges.iter().any(|e| r.edges[e.edge as usize].vertices.contains(&(v as u32))),
                Loop::Vertex { vertex } => *vertex as usize == v,
            })
        };
        let v = (0..region.record().vertices.len()).find(|&v| uses(region.record(), g, v)).expect("a corner of it");
        for k in 0..3 {
            let mut record = region.record().clone();
            let x = &mut record.vertices[v].point[k];
            *x = x.next_up();
            let near = super::walls(&body, &kernel::Body::from_record(record).expect("the region"));
            for (now, was) in near.iter().zip(&same) {
                assert_eq!(*now, was.filter(|&g| !uses(region.record(), g, v)));
            }
        }
        // a face of the same surface on the same side is not the other's wall
        assert!(super::walls(&body, &body.clone()).iter().all(Option::is_none));
    }

    /// `own_surfaces` on `contacts`, with the areas mapped as they lie there and the region's inner faces on the body.
    fn moved(bodies: &[&kernel::Body], mut contacts: Vec<Contact>) -> Vec<(usize, usize, usize)> {
        let region = bodies[1];
        let own = face_points_normals(region, true).expect("points");
        let inner = |g: usize| (0..bodies[0].face_count()).any(|f| same_surface(bodies[0], f, region, g, 1e-5) == Some(true));
        let on_body: Vec<bool> = (0..region.face_count()).map(inner).collect();
        let mut mapped = vec![0.; region.face_count()];
        contacts.iter().flat_map(|c| &c.pieces_b).for_each(|p| mapped[p.face] += p.area);
        own_surfaces(bodies, 1, &own, &on_body, &mut mapped, &mut contacts);
        let mut left = vec![0.; region.face_count()];
        contacts.iter().flat_map(|c| &c.pieces_b).for_each(|p| left[p.face] += p.area);
        assert!(mapped.iter().zip(&left).all(|(x, y)| (x - y).abs() < 1e-9), "{mapped:?} {left:?}");
        contacts.iter().flat_map(|c| c.pieces_a.iter().zip(&c.pieces_b).map(|(a, b)| (a.face, a.other, b.face))).collect()
    }

    #[test]
    fn a_piece_given_to_a_neighbour_goes_to_the_face_with_its_surface() {
        let (body, region) = cylinder_in_box();
        let bodies = [&body, &region];
        let right = construction(&bodies, 1, &[0], true).expect("the contacts from the construction");
        let pairs: Vec<_> = right[0].pieces_a.iter().zip(&right[0].pieces_b).map(|(a, b)| (a.face, a.other, b.face)).collect();
        assert_eq!(pairs.len(), 3);
        assert!(pairs.iter().all(|&(f, g, h)| g == h && same_surface(&body, f, &region, g, 1e-5) == Some(true)), "{pairs:?}");
        // contacts that are right are left as they are
        assert_eq!(moved(&bodies, right.clone()), pairs);
        // each piece given to each other piece's face comes back
        for k in 0..3 {
            for other in (0..3).filter(|&o| o != k) {
                let mut wrong = right.clone();
                wrong[0].pieces_a[k].other = pairs[other].1;
                wrong[0].pieces_b[k].face = pairs[other].1;
                assert_eq!(moved(&bodies, wrong), pairs, "piece {k} on the face of piece {other}");
            }
        }
    }

    #[test]
    fn a_piece_that_fits_no_face_stays_where_it_was() {
        let (body, region) = cylinder_in_box();
        let bodies = [&body, &region];
        let right = construction(&bodies, 1, &[0], true).expect("the contacts from the construction");
        let g = right[0].pieces_b[1].face;
        // of another area than the face with its surface: a face another body covers in part
        let mut part = right.clone();
        part[0].pieces_b[0].face = g;
        part[0].pieces_a[0].other = g;
        part[0].pieces_a[0].area *= 0.5;
        part[0].pieces_b[0].area *= 0.5;
        assert_eq!(moved(&bodies, part)[0].1, g);
        // where the face with its surface has a piece already
        let mut twice = right.clone();
        let (mut a, mut b) = (twice[0].pieces_a[0].clone(), twice[0].pieces_b[0].clone());
        (a.other, b.face) = (g, g);
        twice[0].pieces_a.push(a);
        twice[0].pieces_b.push(b);
        assert_eq!(moved(&bodies, twice).last().expect("the piece").1, g);
    }
}
