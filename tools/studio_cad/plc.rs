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
    /// The largest chord deviation allowed on curved faces (mm), when given; else
    /// DEFAULT_CURVE_TOLERANCE_MM (or h_mm where that is smaller).
    pub curve_tolerance_mm: Option<f64>,
}

/// The curve tolerance a meshing request without one is sampled with (cad_document_v9.md section 7,
/// approved by the user on 2026-12-11): the registered deviation bound of the part corpus, 0.1 mm, so
/// that a curved face's deviation meets it at any size, inside the range of the cone bounds' derivation.
pub const DEFAULT_CURVE_TOLERANCE_MM: f64 = 0.1;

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
    /// Protocol 10 (stage 7c section 1.1), on the first body's pieces only: the area centroid, the
    /// normal (a plane's outward normal; a cylinder's axis, either sign; otherwise the area-weighted
    /// mean outward normal, `None` where it nearly cancels) and the kind of the common surface.
    pub patch: Option<Patch>,
}

/// The patch of a contact piece (stage 7c section 1.1), in the model's coordinates.
#[derive(Clone, Debug)]
pub struct Patch {
    pub centroid: Vec3,
    pub normal: Option<Vec3>,
    /// `plane`, `cylinder` or `other`.
    pub surface: &'static str,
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
    /// Version 16 section 6.3: the contact came from a region's construction, and every piece on either
    /// side is a whole face of its body, one face of a on one face of b. Imprinting either body with the
    /// other then cuts no face at the contact, so the PLC need not imprint them with each other.
    pub whole: bool,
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
    face_samples(body)?
        .into_iter()
        .enumerate()
        .map(|(f, (candidates, corners))| {
            // The centroid of the face's largest triangle, moved onto the face; where the face has
            // no normal there (the point lies outside its trim: on an imported near-horn torus of
            // NIST CTC-05 the kernel's closest point from that centroid settles outside the face),
            // the next largest triangle's, up to 8; then a corner of the face's mesh with a normal;
            // failing all, the first as before.
            let mut first = None;
            for &p in &candidates {
                let q = match fast.then(|| onto_surface(body, f, p)).flatten() {
                    Some(q) => q,
                    None => onto_face(body, f, p)?,
                };
                if first.is_none() {
                    first = Some(q);
                }
                if let Ok(Some(n)) = body.face_normal_at(f, q) {
                    return Ok(Some((q, Some(n))));
                }
            }
            // last, a corner of the face's mesh (on its boundary) where the face has a normal
            for q in corners {
                if let Ok(Some(n)) = body.face_normal_at(f, q) {
                    return Ok(Some((q, Some(n))));
                }
            }
            Ok(first.map(|q| (q, None)))
        })
        .collect()
}

/// The starting points of `face_points`, unmoved: `seed` moves only the ones it tries.
pub fn face_starts(body: &kernel::Body) -> Result<Vec<Option<Vec3>>, String> {
    face_centroids(body)
}

/// The pieces of `a`'s faces that lie on `b`'s boundary facing `b`: imprint `a` with `b`, then
/// classify an interior point of each piece against `b`. When the faces coincide completely
/// SMLib's imprint cuts nothing and returns no body; the faces of `a` itself are classified.
fn pieces(a: &kernel::Body, b: &kernel::Body, with_patch: bool) -> Result<Vec<Piece>, String> {
    let (sa, sb) = (a.smlib().map_err(|e| e.to_string())?, b.smlib().map_err(|e| e.to_string())?);
    let cut = sa.imprint(&sb).map_err(|e| e.to_string())?;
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
    let spots: Vec<Vec3> = touching.iter().map(|(_, p, _)| *p).collect();
    // The face each point lies on, by sample.rs's rule: among the faces within `tol`, the nearest by
    // the distance from its exact surface, then the kernel's distance, then order. The kernel reads a
    // distance below its own tolerance as 0, so the nearest by the kernel's distance alone named a
    // piece of NIST CTC-05's torus face 4480 after its neighbour 4448 (version 9 section 7).
    let spots: Vec<Option<Vec3>> = spots.into_iter().map(Some).collect();
    let (faces_a, faces_b) = (sample::faces_at(a, &spots, tol), sample::faces_at(b, &spots, tol));
    let mut out = Vec::new();
    for (((f, p, found), face), other) in touching.into_iter().zip(faces_a).zip(faces_b) {
        let (Some(face), Some(other)) = (face, other) else {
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
    Ok(out)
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
fn construction(bodies: &[&kernel::Body], r: usize, from: &[usize]) -> Option<Vec<Contact>> {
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
    let own = face_points_normals(region, true).ok()?;
    let mut mapped = vec![0.0f64; region.face_count()];
    let mut on_body = vec![false; region.face_count()];
    let mut out = Vec::new();
    for &i in from {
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
        let others = sample::faces_at(region, &at.iter().map(|(_, q, _)| Some(*q)).collect::<Vec<_>>(), tol);
        let (mut pa, mut pb, mut mesh) = (Vec::new(), Vec::new(), None);
        for ((f, q, found), other) in at.into_iter().zip(others) {
            let Some(g) = other else { continue };
            let na = match found {
                Some(n) => n,
                None => normal(a, f, q)?,
            };
            if !facing(normal(region, g, q), Some(na)) {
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
            out.push(Contact { a: i, b: r, area: Some(area), pieces_a: pa, pieces_b: pb, whole: false });
        }
    }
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
        let expected = if on_body[g] { region.face_area(g).ok()?? } else { 0. };
        if (mapped[g] - expected).abs() > 1e-6 * expected.max(mapped[g]) {
            return None;
        }
    }
    Some(out)
}

/// The touching and overlapping pairs of `bodies` (in the order of their `new` features).
/// `made_from[j]` lists the positions of the bodies region j was made from (version 16 section 6),
/// empty for any other body: those pairs take their contacts from the construction where it
/// accounts for them ([`construction`]), the others, and those where it does not, are imprinted.
pub fn meeting(bodies: &[&kernel::Body], made_from: &[Vec<usize>]) -> Result<Meeting, Error> {
    let mut found = Meeting::default();
    let built: Vec<Option<Vec<Contact>>> = (0..bodies.len())
        .map(|j| match made_from.get(j) {
            Some(from) if !from.is_empty() => construction(bodies, j, from),
            _ => None,
        })
        .collect();
    // The pairs in their order: a region's contacts from its construction, or a pair whose boxes meet.
    enum Job {
        Built(usize, usize),
        Pair(usize, usize),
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
    // The kernel calls of the pairs, on up to as many threads as the machine has cores; each result
    // is read below in the pairs' order, as one call after another read them.
    let pairs: Vec<(usize, usize)> = jobs.iter().filter_map(|j| if let Job::Pair(i, j) = *j { Some((i, j)) } else { None }).collect();
    let workers = std::thread::available_parallelism().map_or(1, |n| n.get()).min(pairs.len()).max(1);
    type Answer = (kernel::Result<Option<kernel::Body>>, std::thread::Result<Result<Vec<Piece>, String>>, std::thread::Result<Result<Vec<Piece>, String>>);
    let answers: Vec<std::sync::Mutex<Option<Answer>>> = pairs.iter().map(|_| std::sync::Mutex::new(None)).collect();
    let next = std::sync::atomic::AtomicUsize::new(0);
    let solve = |(i, j): (usize, usize)| -> Answer {
        let (a, b) = (bodies[i], bodies[j]);
        // The intersection and the two imprints are independent kernel calls, each answering the
        // same on any of the kernel's pooled kernels: they run at once (`at_once`), and their
        // answers are read in the order the pair was decided one call after another, the
        // imprints' only where there is no overlap, b's only after a's succeeded.
        std::thread::scope(|s| {
            let pb = at_once(s, || pieces(b, a, false));
            let pa = at_once(s, || pieces(a, b, true));
            let common = kernel::boolean(a, b, BoolOp::Intersect);
            (common, pa.join(), pb.join())
        })
    };
    std::thread::scope(|s| {
        let work = || loop {
            let k = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            let Some(&pair) = pairs.get(k) else { break };
            let answer = solve(pair);
            *answers[k].lock().unwrap_or_else(std::sync::PoisonError::into_inner) = Some(answer);
        };
        let handles: Vec<_> = (1..workers).map(|_| at_once(s, work)).collect();
        work();
        for h in handles {
            h.join().unwrap_or_else(|panic| std::panic::resume_unwind(panic));
        }
    });
    let mut answers = answers.into_iter().map(|m| m.into_inner().unwrap_or_else(std::sync::PoisonError::into_inner));
    for job in jobs {
        let (i, j) = match job {
            Job::Built(i, j) => {
                let contacts = built[j].as_ref().expect("built above");
                found.contacts.extend(contacts.iter().filter(|c| c.a == i).cloned());
                continue;
            }
            Job::Pair(i, j) => (i, j),
        };
        let (common, pa, pb) = answers.next().flatten().expect("every pair answered");
        // An overlap above 1e-9 of the smaller volume is an overlap; below, kernel tolerance.
        let smaller = volume_of(i)?.min(volume_of(j)?);
        match common {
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
                found.contacts.push(Contact { a: i, b: j, area: Some(area), pieces_a: pa, pieces_b: pb, whole: false });
            }
            Err(_) => found.contacts.push(Contact { a: i, b: j, area: None, pieces_a: Vec::new(), pieces_b: Vec::new(), whole: false }),
        }
    }
    Ok(found)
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

/// The tag of a contact area: `~<a>|<b>`.
pub fn tag(a: &str, b: &str) -> String {
    format!("~{a}|{b}")
}

/// Protocol 5 `contacts`: for each touching pair its bodies, tag, exact area and the face pairs
/// that meet in it, named by `name(body position, kernel face)`. Protocol 10 (stage 7c section 1.1)
/// adds `patches`, one per piece of the first body in the order of its faces: area, centroid, normal
/// (null where a curved patch's mean normal cancels) and surface kind.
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
                json!({"bodies":[ids[c.a], ids[c.b]],"tag":tag(ids[c.a], ids[c.b]),"area_mm2":c.area,"faces":faces,
                    "patches":patches})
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
