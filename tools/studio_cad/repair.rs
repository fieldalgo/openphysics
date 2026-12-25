// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! The `repair` feature (CAD document version 16 section 5.1): free edges sewn within
//! `gap_mm`, short edges and slivers healed at the body's tolerance scale, and loops of free edges
//! patched on request, on one body in place.
//!
//! The pinned kernel's `repair` heals the body's tolerance-scale defects (edges shorter than their
//! tolerance squeezed into a vertex, slivers between coincident edges removed) at the scale of the
//! tolerances the body already states, so `short_edge_mm` and `sliver_mm` are accepted only up to the
//! body's tolerance (`CAD_REPAIR` `unsupported` above it, the user's decision on Q3), and the heal
//! always runs; then it sews the free edges that pair within `gap_mm`. Its own patches are not used:
//! on an imported body it takes a planar hole beside planes for a curved one and fills it with a
//! dome. With `patch_holes`, each loop of free edges left is patched here: its plane (the kernel's
//! public `patch_edges`) when its points pass section 4.4's `planar` test, else the kernel's patch
//! meeting the neighbours tangent; the patches are sewn in with `stitch`. A patch the kernel cannot
//! make refuses the feature (`kernel`).
//!
//! Faces keep their sources: the heal's map follows a removed sliver's neighbours, a sewn or rebuilt
//! face keeps its place, and each patch, a new face, is `<repair>/patch/<k>` (k from 0, in the order
//! the loops are found). A body that needs nothing is kept, its reply `"nothing": true`.
use super::Error;
use crate::faces::Solid;
use crate::{features, step};
use serde_json::{Value, json};
use solidcraft_kernel as kernel;
use solidcraft_kernel::api::record::Vec3;
use std::collections::{HashMap, HashSet};

#[path = "repair_extend.rs"]
mod extend;

/// The widest gap a repair sews, mm (section 5.1).
pub const MAX_GAP_MM: f64 = 1.0;

fn at(path: &str, error: Error) -> Error {
    Error { path: error.path.or_else(|| Some(path.into())), ..error }
}

fn refused(reason: &str, message: impl Into<String>, params: Value) -> Error {
    let mut params = params;
    params["reason"] = json!(reason);
    Error::coded("CAD_REPAIR", message).with_params(params)
}

fn kernel_refused(message: String) -> Error {
    refused("kernel", message.clone(), json!({"message": message, "faces": [], "edges": []}))
}

/// The validity check of section 5.1's `invalid`: the record's and SMLib's whole check. Empty when the
/// body passes.
fn checks(body: &kernel::Body) -> (Vec<&'static str>, String) {
    let v = kernel::validity(body);
    let mut names = Vec::new();
    let mut message = Vec::new();
    if let Err(e) = &v.record {
        names.push(if e.starts_with("geometry") { "geometry" } else { "structure" });
        message.push(e.clone());
    }
    if let Some(kernel::SmlibCheck::Invalid(e)) = &v.smlib {
        names.push("smlib");
        message.push(e.clone());
    }
    (names, message.join("; "))
}

/// How far each face's parameter range is widened before the kernel sews, in multiples of `gap_mm`.
const WIDEN_FACTOR: f64 = 2.0;

/// `body` with the parameter range of every plane (both directions) and cylinder (along its axis) that has a
/// free edge widened by
/// `margin` mm on each side, on the same surfaces: a face's own loops, and so its shape, measures and
/// order, are unchanged; only the rectangle SMLib checks edge ends against grows. A gap made by a face
/// moved off its own plane (a lid lifted or tilted) is sewn at the moved face's edges, beyond the walls'
/// old ranges: SMLib's tests #70 to #72 (edge endpoints within the face domain) failed there. Faces held
/// on another parameterisation (`nurbs`) and other surfaces are left as they are. `None` when nothing is
/// widened or the record does not rebuild.
fn widened(body: &kernel::Body, margin: f64) -> Option<kernel::Body> {
    use kernel::api::record::brep::Surface;
    if body.is_mesh() || !(margin.is_finite() && margin > 0.0) {
        return None;
    }
    // Only the faces beside a gap: those with a free edge (one face uses it). Every other face keeps its
    // record to the bit.
    let topo = body.topology();
    let mut open = vec![false; body.face_count()];
    for e in 0..topo.edge_count() {
        if let [f] = topo.edge_faces(e)[..] {
            if let Some(slot) = open.get_mut(f) {
                *slot = true;
            }
        }
    }
    let mut record = body.record().clone();
    let len = |a: [f64; 3]| (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
    let mut changed = false;
    for (index, face) in record.faces.iter_mut().enumerate() {
        if face.nurbs.is_some() || !open.get(index).copied().unwrap_or(false) {
            continue;
        }
        let (du, dv) = match &face.surface {
            Surface::Plane { u_axis, v_axis, .. } => (margin / len(*u_axis), margin / len(*v_axis)),
            Surface::PlaneThrough { origin, u_point, v_point } => {
                let d = |p: [f64; 3]| len([p[0] - origin[0], p[1] - origin[1], p[2] - origin[2]]);
                (margin / d(*u_point), margin / d(*v_point))
            }
            Surface::Cylinder { .. } => (0.0, margin),
            _ => continue,
        };
        if !(du.is_finite() && dv.is_finite()) {
            continue;
        }
        face.domain[0][0] -= du;
        face.domain[0][1] += du;
        face.domain[1][0] -= dv;
        face.domain[1][1] += dv;
        changed = true;
    }
    if !changed {
        return None;
    }
    kernel::Body::from_record(record).ok().filter(|b| b.face_count() == body.face_count())
}

/// Whether every face of `body` is a plane and every vertex lies within 1e-9 of the bounding-box diagonal of
/// the first face's plane, so that any closed body made of these faces and patches of their loops encloses at
/// most about 1e-9 of the diagonal cubed (section 5.1's volume bound).
fn flat(body: &kernel::Body) -> bool {
    use kernel::{FaceSurface as S, FaceSurfaceKind as K};
    let mut planes = Vec::new();
    for f in 0..body.face_count() {
        match kernel::face_surface_kind(body, f) {
            K::Analytic(S::Plane { normal, point }) => planes.push((normal.vec(), point)),
            _ => return false,
        }
    }
    let points: Vec<Vec3> = body.record().vertices.iter().map(|v| Vec3::new(v.point[0], v.point[1], v.point[2])).collect();
    let Some(&(normal, point)) = planes.first() else { return false };
    coplanar(normal, point, &points)
}

/// [`flat`]'s test on plain values: every point within 1e-9 of the points' bounding-box diagonal of the plane
/// through `point` with unit normal `normal`.
fn coplanar(normal: Vec3, point: Vec3, points: &[Vec3]) -> bool {
    if points.is_empty() {
        return false;
    }
    let (mut lo, mut hi) = (points[0], points[0]);
    for p in points {
        lo = Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
        hi = Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
    }
    let diagonal = ((hi.x - lo.x).powi(2) + (hi.y - lo.y).powi(2) + (hi.z - lo.z).powi(2)).sqrt();
    let n = (normal.x * normal.x + normal.y * normal.y + normal.z * normal.z).sqrt();
    if !(diagonal > 0.0 && n > 0.0) {
        return false;
    }
    points.iter().all(|p| {
        let off = ((p.x - point.x) * normal.x + (p.y - point.y) * normal.y + (p.z - point.z) * normal.z).abs() / n;
        off <= 1e-9 * diagonal
    })
}

/// Section 5.1's volume check: `Err` with the volume (`None` when it cannot be measured) when the body
/// encloses none, its volume at most 1e-9 of the cube of its bounding-box diagonal.
fn encloses_volume(body: &kernel::Body) -> Result<(), Option<f64>> {
    let volume = kernel::measure(body).ok().filter(|m| m.volume.is_finite()).map(|m| {
        let (lo, hi) = (m.bbox.min, m.bbox.max);
        let diagonal = ((hi.x - lo.x).powi(2) + (hi.y - lo.y).powi(2) + (hi.z - lo.z).powi(2)).sqrt();
        (m.volume, diagonal)
    });
    if volume.is_some_and(|(v, d)| d.is_finite() && v > 1e-9 * d.powi(3)) { Ok(()) } else { Err(volume.map(|(v, _)| v)) }
}

/// Whether the reply's display mesh (chord 0.01, as the model reply's) gives every face a triangle.
fn drawn(body: &kernel::Body) -> bool {
    undrawn(body).is_none()
}

/// The first face the reply's display mesh (chord 0.01) gives no triangle; face 0 when it cannot be made.
fn undrawn(body: &kernel::Body) -> Option<usize> {
    let Ok(m) = body.mesh(&kernel::MeshTolerance::chord(0.01)) else { return Some(0) };
    let faces: HashSet<usize> = m.tri_face.iter().map(|&f| f as usize).collect();
    (0..body.face_count()).find(|f| !faces.contains(f))
}

fn no_history(message: String) -> Error {
    Error::coded("CAD_WORKER", message).with_params(json!({"reason": "history"}))
}

/// The face of `was` each face of `now` is, for a result of the kernel's bad-gap repair alone (vertices
/// moved and tolerances grown; nothing sewn, rebuilt or turned), which gives no face history: the one face
/// of `was` with the same parameter rectangle, the same loops (the same number of edges in each, in
/// order) and the same parameter surface (the NURBS form a face is parameterised on, or its surface when it
/// has none; an analytic face the repair writes back as its NURBS form is that face), all to the bit, every
/// face of `was` taken once. When the kernel's heal ran first, its map (`heal`, each face of the healed body
/// by the face of `was` it was) must be that same map: the bad-gap repair after it kept the healed body's
/// faces in place. `Err(face)`: the first face of `now` with no such face, with more than one (twin faces,
/// alike in all three, are never told apart by their order), or the heal's map giving it another face.
fn same_faces(
    was: &[kernel::api::record::brep::Face],
    now: &[kernel::api::record::brep::Face],
    heal: Option<&[usize]>,
) -> std::result::Result<Vec<usize>, usize> {
    use kernel::api::record::brep::{Face, Loop};
    // Rust writes an f64 as the shortest decimal that reads back to the same bits (and -0 apart from 0), so
    // equal texts are equal numbers to the bit.
    let key = |f: &Face| -> String {
        let shape: Vec<isize> = f.loops.iter().map(|l| match l {
            Loop::Edges { edges } => edges.len() as isize,
            Loop::Vertex { .. } => -1,
        }).collect();
        format!("{:?}|{:?}|{:?}", f.domain, shape, f.nurbs.as_ref().unwrap_or(&f.surface))
    };
    if was.len() != now.len() {
        return Err(0);
    }
    let mut by_key: HashMap<String, Vec<usize>> = HashMap::new();
    for (j, w) in was.iter().enumerate() {
        by_key.entry(key(w)).or_default().push(j);
    }
    let mut taken = vec![false; was.len()];
    let mut map = Vec::with_capacity(now.len());
    for (i, f) in now.iter().enumerate() {
        match by_key.get(&key(f)).map(Vec::as_slice) {
            Some(&[j]) if !taken[j] && heal.is_none_or(|h| h.get(i) == Some(&j)) => {
                taken[j] = true;
                map.push(j);
            }
            _ => return Err(i),
        }
    }
    if heal.is_some_and(|h| h.len() != map.len()) {
        return Err(0);
    }
    Ok(map)
}

/// The tests the apex repair answers (section 5.1, method `apex`): SMLib's surface pole test (`SmSurface #5`, "close
/// to singular at boundary - should be tightened to exactly singular") and the generating-curve test of a surface of
/// revolution (`SmSurfOfRevolution #10`, "Dist U"), each on a cone only; matched by class, number and name.
const APEX_TESTS: [(&str, u32, &str); 2] = [("SmSurface", 5, "Bad Surf Pole Approximation"), ("SmSurfOfRevolution", 10, "Dist U")];

/// `record` with each cone face's NURBS row that should meet at the cone's apex set to the apex exactly: a row of the
/// control net's boundary whose points all lie within `limit` mm of the apex, and not all on it (NIST STC-07 edition
/// 3: rows 5.78e-6 mm off). Faces, edges and vertices stay as they are and in place. Gives the rows moved and the
/// largest move in mm.
fn apex_rows(record: &mut kernel::api::record::brep::Brep, limit: f64) -> (usize, f64) {
    let (rows, largest, _) = apex_rows_seen(record, limit);
    (rows, largest)
}

/// [`apex_rows`], with the nearest any boundary row that is not on its apex comes to it beyond `limit` (the largest
/// distance of its points), `None` when there is none.
fn apex_rows_seen(record: &mut kernel::api::record::brep::Brep, limit: f64) -> (usize, f64, Option<f64>) {
    use kernel::api::record::brep::Surface;
    let near = |p: [f64; 3], q: [f64; 3]| ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt();
    let (mut rows, mut largest, mut beyond) = (0usize, 0.0f64, None::<f64>);
    for face in &mut record.faces {
        let Surface::Cone { frame, radius_at_origin, half_angle } = &face.surface else { continue };
        let (x, y) = (frame.x_axis, frame.y_axis);
        let z = [x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]];
        let n = (z[0] * z[0] + z[1] * z[1] + z[2] * z[2]).sqrt();
        let along = -radius_at_origin / half_angle.tan() / n;
        let apex = [frame.origin[0] + z[0] * along, frame.origin[1] + z[1] * along, frame.origin[2] + z[2] * along];
        if !apex.iter().all(|c| c.is_finite()) {
            continue;
        }
        // the cartesian point of each control point
        let (nu, nv, at): (usize, usize, Box<dyn Fn(usize, usize) -> [f64; 3]>) = match face.nurbs.as_ref() {
            Some(Surface::RationalSpline { homogeneous, .. }) if !homogeneous.is_empty() => {
                let h = homogeneous.clone();
                (h.len(), h[0].len(), Box::new(move |i, j| [h[i][j][0] / h[i][j][3], h[i][j][1] / h[i][j][3], h[i][j][2] / h[i][j][3]]))
            }
            Some(Surface::Spline { points, .. }) if !points.is_empty() => {
                let p = points.clone();
                (p.len(), p[0].len(), Box::new(move |i, j| p[i][j]))
            }
            _ => continue,
        };
        let sides: [Vec<(usize, usize)>; 4] = [(0..nv).map(|j| (0, j)).collect(), (0..nv).map(|j| (nu - 1, j)).collect(),
                                               (0..nu).map(|i| (i, 0)).collect(), (0..nu).map(|i| (i, nv - 1)).collect()];
        for side in sides {
            let far = side.iter().map(|&(i, j)| near(at(i, j), apex)).fold(0.0, f64::max);
            if far > limit && beyond.is_none_or(|b| far < b) {
                beyond = Some(far);
            }
            if !(far > 0.0 && far <= limit) {
                continue;
            }
            match face.nurbs.as_mut() {
                Some(Surface::RationalSpline { homogeneous, .. }) => {
                    for &(i, j) in &side {
                        let w = homogeneous[i][j][3];
                        homogeneous[i][j] = [apex[0] * w, apex[1] * w, apex[2] * w, w];
                    }
                }
                Some(Surface::Spline { points, .. }) => {
                    for &(i, j) in &side {
                        points[i][j] = apex;
                    }
                }
                _ => {}
            }
            rows += 1;
            largest = largest.max(far);
        }
    }
    (rows, largest, beyond)
}

/// Whether the apex repair answers every test of a failed check: SMLib's surface pole test and the generating-curve
/// test of a surface of revolution ([`APEX_TESTS`]), each on cones only; no test failed answers nothing.
pub fn answered_by_apex(tests: &[kernel::FailedTest]) -> bool {
    !tests.is_empty()
        && tests.iter().all(|t| {
            step::test_parts(&t.name).is_some_and(|(class, n, named, _)| {
                APEX_TESTS.iter().any(|&(c, number, name)| class == c && n == number && named == name && t.number == Some(number))
            }) && !t.owners.is_empty()
                && t.owners.iter().all(|o| o == "SmCone")
        })
}

/// Body `body` with its cones' apex rows set to their apexes ([`apex_rows`] within `limit` mm): `None` when no row
/// moves, when the body's check fails any other test ([`answered_by_apex`]; so a cone truncated just short of its
/// apex, which passes, is never touched) or when the record does not make a body again with the same faces; else
/// the body, the rows moved and the largest move. Whether the result passes the check is the caller's to judge.
pub fn apex_fix(body: &kernel::Body, limit: f64) -> Option<(kernel::Body, usize, f64)> {
    let mut record = body.record().clone();
    let (rows, largest) = apex_rows(&mut record, limit);
    if rows == 0 {
        return None;
    }
    if !answered_by_apex(&kernel::failing_check(body).ok()??.tests) {
        return None;
    }
    let fixed = kernel::Body::from_record(record).ok()?;
    (fixed.face_count() == body.face_count()).then_some((fixed, rows, largest))
}

/// The largest move of any one cone apex row, or any one sphere pole vertex, the import makes by itself (v16 section
/// 4.11), in mm.
pub const AUTO_APEX_MM: f64 = 1e-3;

/// The face test the pole fix answers (v16 section 4.11): SMLib's `SmFace #12` "Face->Vertex", a vertex of a face that
/// does not classify on it, matched by class, number and name.
const POLE_TEST: (&str, u32, &str) = ("SmFace", 12, "Face->Vertex");

/// Whether failed test `t` is [`POLE_TEST`].
fn is_pole_test(t: &kernel::FailedTest) -> bool {
    step::test_parts(&t.name).is_some_and(|(class, n, named, _)| (class, n, named) == POLE_TEST && t.number == Some(POLE_TEST.1))
}

/// The vertices of `record`'s sphere faces that lie within `limit` mm of one of their sphere's poles, and not on it, set
/// onto that pole: the vertices moved and the largest move, and the nearest any such vertex not on its pole comes to it
/// beyond `limit`. Edges, faces and every other vertex stay as they are.
fn pole_vertices_seen(record: &mut kernel::api::record::brep::Brep, limit: f64) -> (usize, f64, Option<f64>) {
    use kernel::api::record::brep::{Loop, Surface};
    let near = |p: [f64; 3], q: [f64; 3]| ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt();
    let mut targets: Vec<(usize, [f64; 3], f64)> = Vec::new();
    let mut beyond: Option<f64> = None;
    for face in &record.faces {
        let Surface::Sphere { frame, radius } = &face.surface else { continue };
        let (x, y, o) = (frame.x_axis, frame.y_axis, frame.origin);
        let z = [x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]];
        let n = (z[0] * z[0] + z[1] * z[1] + z[2] * z[2]).sqrt();
        if !(n > 0.0 && radius.is_finite()) {
            continue;
        }
        let poles = [[o[0] + z[0] / n * radius, o[1] + z[1] / n * radius, o[2] + z[2] / n * radius],
                     [o[0] - z[0] / n * radius, o[1] - z[1] / n * radius, o[2] - z[2] / n * radius]];
        let mut vertices: Vec<usize> = Vec::new();
        for lp in &face.loops {
            match lp {
                Loop::Edges { edges } => {
                    for u in edges {
                        if let Some(e) = record.edges.get(u.edge as usize) {
                            vertices.extend(e.vertices.iter().map(|&v| v as usize));
                        }
                    }
                }
                Loop::Vertex { vertex } => vertices.push(*vertex as usize),
            }
        }
        for v in vertices {
            let Some(vr) = record.vertices.get(v) else { continue };
            let (d, pole) = poles.iter().map(|p| (near(vr.point, *p), *p)).fold((f64::INFINITY, [0.0; 3]), |a, b| if b.0 < a.0 { b } else { a });
            if d == 0.0 || targets.iter().any(|t| t.0 == v) {
                continue;
            }
            if d <= limit {
                targets.push((v, pole, d));
            } else if beyond.is_none_or(|b| d < b) {
                beyond = Some(d);
            }
        }
    }
    let largest = targets.iter().map(|t| t.2).fold(0.0, f64::max);
    for &(v, pole, _) in &targets {
        record.vertices[v].point = pole;
    }
    (targets.len(), largest, beyond)
}

/// v16 section 4.11: the fixes the read makes by itself of closed solid `body`, whose check failed on `tests`: its cones'
/// apex rows set onto their apexes ([`apex_rows`]) where it fails the cone apex tests ([`answered_by_apex`]), and its
/// sphere faces' vertices set onto their poles ([`pole_vertices_seen`]) where it fails [`POLE_TEST`], each within
/// [`AUTO_APEX_MM`]. With the body made and `read_fix`, the list of the fixes made, apex first, each
/// `{"method", "rows" | "vertices", "largest_move_mm"}`. `None` where they do not apply: no test failed, or some failed
/// test is neither. `Some(Err)`, with why in words for the import's refusal, where they apply but do not make the solid
/// valid: a fix finds nothing within the limit, or the result, after both, does not have the same faces, pass the
/// whole check and enclose a volume.
pub fn read_fixes(body: &kernel::Body, tests: &[kernel::FailedTest]) -> Option<Result<(kernel::Body, Value), String>> {
    read_fixes_within(body, tests, AUTO_APEX_MM)
}

/// [`read_fixes`] with every move at most `limit` mm.
fn read_fixes_within(body: &kernel::Body, tests: &[kernel::FailedTest], limit: f64) -> Option<Result<(kernel::Body, Value), String>> {
    let (pole, apex): (Vec<kernel::FailedTest>, Vec<kernel::FailedTest>) = tests.iter().cloned().partition(is_pole_test);
    if tests.is_empty() || !(apex.is_empty() || answered_by_apex(&apex)) {
        return None;
    }
    let tried = match (apex.is_empty(), pole.is_empty()) {
        (false, true) => "the cone apex fix was tried",
        (true, false) => "the sphere pole fix was tried",
        _ => "the cone apex fix and the sphere pole fix were tried",
    };
    let mut record = body.record().clone();
    let mut fixes = Vec::new();
    let mut made = Vec::new();
    if !apex.is_empty() {
        let (rows, largest, beyond) = apex_rows_seen(&mut record, limit);
        if rows == 0 {
            return Some(Err(match beyond {
                Some(b) => format!("{tried}: no apex row lies within {limit} mm of its apex; the nearest lies {b:e} mm from it"),
                None => format!("{tried}: no apex row lies within {limit} mm of its apex"),
            }));
        }
        fixes.push(json!({"method": "apex", "rows": rows, "largest_move_mm": largest}));
        made.push(format!("its {rows} rows set onto their apexes, up to {largest:e} mm"));
    }
    if !pole.is_empty() {
        let (vertices, largest, beyond) = pole_vertices_seen(&mut record, limit);
        if vertices == 0 {
            return Some(Err(match beyond {
                Some(b) => format!("{tried}: no vertex of a sphere face lies within {limit} mm of its pole; the nearest lies {b:e} mm from it"),
                None => format!("{tried}: no vertex of a sphere face lies within {limit} mm of its pole"),
            }));
        }
        fixes.push(json!({"method": "pole", "vertices": vertices, "largest_move_mm": largest}));
        made.push(format!("its {vertices} vertices set onto their poles, up to {largest:e} mm"));
    }
    let made = made.join(" and ");
    let Ok(fixed) = kernel::Body::from_record(record) else {
        return Some(Err(format!("{tried}: the kernel does not make a body of the record with {made}")));
    };
    if fixed.face_count() != body.face_count() {
        return Some(Err(format!("{tried}: {made} changed its faces")));
    }
    let (failed, message) = checks(&fixed);
    if !failed.is_empty() {
        return Some(Err(format!("{tried}: with {made}, the check still fails: {}", message.trim_end())));
    }
    if encloses_volume(&fixed).is_err() {
        return Some(Err(format!("{tried}: with {made}, the solid does not enclose a volume")));
    }
    Some(Ok((fixed, Value::Array(fixes))))
}

/// The largest move a following `repair` needs to close a solid whose check fails only for its cones' apex rows (v16
/// section 4.4): [`apex_rows`] within a repair's largest gap, when the result has the same faces and passes the
/// whole check. The caller has seen that the failed tests are [`answered_by_apex`].
pub fn apex_hand_over(body: &kernel::Body) -> Option<f64> {
    let mut record = body.record().clone();
    let (rows, largest) = apex_rows(&mut record, MAX_GAP_MM);
    if rows == 0 {
        return None;
    }
    let fixed = kernel::Body::from_record(record).ok()?;
    (fixed.face_count() == body.face_count() && checks(&fixed).0.is_empty() && encloses_volume(&fixed).is_ok()).then_some(largest)
}

/// The kernel's tolerance-bound tests (SMLib's), the ones section 5.1's Q14 excuse may excuse.
pub const TOLERANCE_TESTS: [u32; 4] = [5, 6, 59, 82];
/// How wide a sewn edge's or vertex's tolerance may be against the gap it closed (Q14).
const EXCUSE_FACTOR: f64 = 4.1;

/// The edges of `body` the kernel's repair sewed, each with the gap the kernel reports it closed there:
/// an edge whose two faces were (through `kept`, the faces of the body before the repair) the two faces
/// of a sewn pair; of several pairs between the same faces, the one whose reported point is nearest.
fn sewn_edges(body: &kernel::Body, kept: &[usize], sewn: &[kernel::SewnGap]) -> Vec<(usize, f64)> {
    if sewn.is_empty() {
        return Vec::new();
    }
    let topo = body.topology();
    let mesh = body.mesh(&kernel::MeshTolerance::chord(0.01)).ok();
    let mut out = Vec::new();
    for e in 0..body.record().edges.len() {
        let Some([a, b]) = topo.edge_face_pair(e) else { continue };
        let (Some(&a), Some(&b)) = (kept.get(a as usize), kept.get(b as usize)) else { continue };
        let near = |p: &Vec3| {
            mesh.as_ref()
                .and_then(|m| m.edges.get(e))
                .map(|line| line.iter().map(|q| ((q.x - p.x).powi(2) + (q.y - p.y).powi(2) + (q.z - p.z).powi(2)).sqrt()).fold(f64::INFINITY, f64::min))
                .unwrap_or(f64::INFINITY)
        };
        let pair = sewn
            .iter()
            .filter(|g| (g.faces == [a, b] || g.faces == [b, a]) && g.gap.is_finite() && g.gap > 0.0)
            .min_by(|x, y| near(&x.at).total_cmp(&near(&y.at)));
        if let Some(g) = pair {
            out.push((e, g.gap));
        }
    }
    out
}

/// The largest tolerance of an edge the repair sewed or an end vertex of one (`largest_tolerance_mm`).
fn largest_sewn_tolerance(body: &kernel::Body, sewn: &[(usize, f64)]) -> Option<f64> {
    let r = body.record();
    sewn.iter()
        .flat_map(|&(e, _)| {
            let edge = &r.edges[e];
            [Some(edge.tolerance), r.vertices.get(edge.vertices[0] as usize).map(|v| v.tolerance), r.vertices.get(edge.vertices[1] as usize).map(|v| v.tolerance)]
        })
        .flatten()
        .fold(None, |m: Option<f64>, t| Some(m.map_or(t, |m| m.max(t))))
}

/// Section 5.1's Q14 excuse: whether SMLib's failures of `body` are only its tolerance-bound tests, on
/// edges this repair sewed and their end vertices, each within 4.1 times the gap it closed. SMLib's check
/// names no entity, so the failures are placed by the record: the tests fail where a tolerance is wide,
/// and every edge or vertex whose tolerance grew past the widest of the imported body must be a sewn edge
/// (with a gap the kernel reports) or an end of one, within the factor; the imported body must not fail
/// these tests itself, and no other test may fail.
fn excusable(body: &kernel::Body, before: &kernel::Body, sewn: &[(usize, f64)]) -> bool {
    let numbers = |b: &kernel::Body| -> Option<Vec<Option<u32>>> {
        Some(kernel::failing_check(b).ok()?.map_or_else(Vec::new, |f| f.tests.iter().map(|t| brep_number(&t.name, t.number, "Tolerance")).collect()))
    };
    let (r, t) = (body.record(), before.record());
    let edges: Vec<(f64, [usize; 2])> = r.edges.iter().map(|e| (e.tolerance, [e.vertices[0] as usize, e.vertices[1] as usize])).collect();
    let vertices: Vec<f64> = r.vertices.iter().map(|v| v.tolerance).collect();
    let floors = (
        t.edges.iter().map(|e| e.tolerance).fold(t.tolerance, f64::max),
        t.vertices.iter().map(|v| v.tolerance).fold(t.tolerance, f64::max),
    );
    excuse_holds(numbers(body).as_deref(), numbers(before).as_deref(), &edges, &vertices, floors, sewn)
}

/// A failed test's number when it is SmBrep's test named `test` (the label before its colon: `Tolerance` for
/// Q14's four, `Bad Gap` for the gap tests), else `None`. A test is its class, number and name together (v16
/// section 4.9): another class numbers its own tests (`SmSurface::Test #5 Bad Surf Pole Approximation` is not
/// SmBrep's #5, the face tolerance), and SmBrep's own tables share numbers (`SmBrep::Test #5 Bad Gap: ...` is a
/// gap test, not the face tolerance test #5).
pub fn brep_number(name: &str, number: Option<u32>, test: &str) -> Option<u32> {
    let (class, n, named, _) = step::test_parts(name)?;
    (class == "SmBrep" && named == test && number == Some(n)).then_some(n)
}

/// [`excusable`]'s decision on plain values: `result` and `before` the numbers of the tests SMLib's check
/// fails on the repaired and the imported body (`None`: the check could not run; empty: it passes); `edges`
/// each edge's tolerance and end vertices, `vertices` each vertex's tolerance; `floors` the widest edge and
/// vertex tolerance of the imported body; `sewn` the sewn edges with the gap the kernel reports for each.
fn excuse_holds(
    result: Option<&[Option<u32>]>,
    before: Option<&[Option<u32>]>,
    edges: &[(f64, [usize; 2])],
    vertices: &[f64],
    floors: (f64, f64),
    sewn: &[(usize, f64)],
) -> bool {
    let tolerance_test = |n: &Option<u32>| n.is_some_and(|n| TOLERANCE_TESTS.contains(&n));
    // the result fails some test, and only the four; the imported body fails none of them
    let (Some(result), Some(before)) = (result, before) else { return false };
    if sewn.is_empty() || result.is_empty() || !result.iter().all(tolerance_test) || before.iter().any(tolerance_test) {
        return false;
    }
    let gap_of_edge: std::collections::HashMap<usize, f64> = sewn.iter().copied().collect();
    let mut gap_of_vertex: std::collections::HashMap<usize, f64> = std::collections::HashMap::new();
    for &(e, gap) in sewn {
        let Some((_, ends)) = edges.get(e) else { return false };
        for &v in ends {
            let g = gap_of_vertex.entry(v).or_insert(0.0);
            *g = g.max(gap);
        }
    }
    let within = |tolerance: f64, gap: Option<&f64>| gap.is_some_and(|&g| g.is_finite() && g > 0.0 && tolerance <= EXCUSE_FACTOR * g);
    let mut wide = 0;
    for (e, &(tolerance, _)) in edges.iter().enumerate() {
        if tolerance > floors.0 {
            wide += 1;
            if !within(tolerance, gap_of_edge.get(&e)) {
                return false;
            }
        }
    }
    for (v, &tolerance) in vertices.iter().enumerate() {
        if tolerance > floors.1 {
            wide += 1;
            if !within(tolerance, gap_of_vertex.get(&v)) {
                return false;
            }
        }
    }
    // a failure the record does not place on a sewn edge or vertex is not excused
    wide > 0
}

#[cfg(test)]
mod tests {
    use super::excuse_holds;

    /// A square's four edges (0-3) round vertices 0-3, all at the imported body's 1e-7, edge 0 sewn at
    /// 0.05 mm with its vertices 0 and 1.
    fn square(edge0: f64, v0: f64, v1: f64) -> (Vec<(f64, [usize; 2])>, Vec<f64>) {
        let edges = vec![(edge0, [0, 1]), (1e-7, [1, 2]), (1e-7, [2, 3]), (1e-7, [3, 0])];
        (edges, vec![v0, v1, 1e-7, 1e-7])
    }
    const FLOORS: (f64, f64) = (1e-7, 1e-7);
    const TOL: &[Option<u32>] = &[Some(59), Some(82)];

    #[test]
    fn a_sewn_edge_within_the_factor_is_excused() {
        let (e, v) = square(0.2, 0.2, 0.2);
        assert!(excuse_holds(Some(TOL), Some(&[]), &e, &v, FLOORS, &[(0, 0.05)]));
        // at the factor exactly
        let (e, v) = square(0.205, 0.205, 0.1);
        assert!(excuse_holds(Some(TOL), Some(&[]), &e, &v, FLOORS, &[(0, 0.05)]));
    }

    #[test]
    fn a_tolerance_above_the_factor_is_not_excused() {
        let (e, v) = square(0.2051, 0.1, 0.1);
        assert!(!excuse_holds(Some(TOL), Some(&[]), &e, &v, FLOORS, &[(0, 0.05)]));
        // the edge within, a vertex of it above
        let (e, v) = square(0.2, 0.21, 0.1);
        assert!(!excuse_holds(Some(TOL), Some(&[]), &e, &v, FLOORS, &[(0, 0.05)]));
    }

    #[test]
    fn a_wide_edge_the_repair_did_not_sew_is_not_excused() {
        // edge 2 (not sewn, its vertices 2 and 3 not ends of a sewn edge) is wide
        let (mut e, mut v) = square(0.2, 0.2, 0.2);
        e[2].0 = 0.01;
        assert!(!excuse_holds(Some(TOL), Some(&[]), &e, &v, FLOORS, &[(0, 0.05)]));
        e[2].0 = 1e-7;
        v[3] = 0.01;
        assert!(!excuse_holds(Some(TOL), Some(&[]), &e, &v, FLOORS, &[(0, 0.05)]));
    }

    #[test]
    fn the_imported_body_failing_the_tests_itself_is_not_excused() {
        let (e, v) = square(0.2, 0.2, 0.2);
        assert!(!excuse_holds(Some(TOL), Some(&[Some(59)]), &e, &v, FLOORS, &[(0, 0.05)]));
        // other failures of the imported body (an open shell's) do not matter
        assert!(excuse_holds(Some(TOL), Some(&[Some(22), Some(23)]), &e, &v, FLOORS, &[(0, 0.05)]));
    }

    #[test]
    fn another_failing_test_is_not_excused() {
        let (e, v) = square(0.2, 0.2, 0.2);
        assert!(!excuse_holds(Some(&[Some(59), Some(70)]), Some(&[]), &e, &v, FLOORS, &[(0, 0.05)]));
        assert!(!excuse_holds(Some(&[Some(59), None]), Some(&[]), &e, &v, FLOORS, &[(0, 0.05)]));
    }

    #[test]
    fn no_gap_no_check_or_nothing_placed_is_not_excused() {
        let (e, v) = square(0.2, 0.2, 0.2);
        // no gap reported for the place (nothing sewn, or a gap of 0)
        assert!(!excuse_holds(Some(TOL), Some(&[]), &e, &v, FLOORS, &[]));
        assert!(!excuse_holds(Some(TOL), Some(&[]), &e, &v, FLOORS, &[(0, 0.0)]));
        // a check that could not run
        assert!(!excuse_holds(None, Some(&[]), &e, &v, FLOORS, &[(0, 0.05)]));
        assert!(!excuse_holds(Some(TOL), None, &e, &v, FLOORS, &[(0, 0.05)]));
        // the tests fail, but no tolerance grew: the record places nothing
        let (e, v) = square(1e-7, 1e-7, 1e-7);
        assert!(!excuse_holds(Some(TOL), Some(&[]), &e, &v, FLOORS, &[(0, 0.05)]));
        // nothing fails: nothing to excuse
        let (e, v) = square(0.2, 0.2, 0.2);
        assert!(!excuse_holds(Some(&[]), Some(&[]), &e, &v, FLOORS, &[(0, 0.05)]));
    }

    #[test]
    fn a_handed_over_body_is_not_excused() {
        // handed over for one of the four tolerance tests (v16 section 4.4): the imported body fails it itself
        let (e, v) = square(0.2, 0.2, 0.2);
        for test in [5, 6, 59, 82] {
            assert!(!excuse_holds(Some(TOL), Some(&[Some(test)]), &e, &v, FLOORS, &[(0, 0.05)]));
        }
        // handed over for its gap tests alone (SmBrep #0 to #3, no tolerance test: `None` here) and repaired by
        // moving vertices and growing tolerances, nothing sewn (NIST FTC-11 e2: 11 vertices moved, 8 grown, sewn 0)
        assert!(!excuse_holds(Some(TOL), Some(&[None, None, None, None]), &e, &v, FLOORS, &[]));
    }

    /// A cylinder of radius 5 and height 10 as an import handed it over (section 4.4), with the import's own
    /// `invalid` params kept, and a repair of it at `gap_mm`.
    fn repair_handed_over(gap_mm: f64) -> Result<(), crate::Error> {
        use solidcraft_kernel::api::record::Vec3;
        let body = solidcraft_kernel::cylinder(Vec3::new(0., 0., 0.), Vec3::new(0., 0., 1.), 5.0, 10.0).unwrap();
        let sources = (0..body.face_count()).map(|f| vec![format!("import1/face/{f}")]).collect();
        let params = serde_json::json!({"checks": ["smlib"], "message": "SmBrep::Test #5 Tolerance: Face tolerance relative to brep tolerance"});
        let mut model = crate::features::Features::handed_over("body2", crate::faces::Solid { body, sources }, 0, params);
        super::repair(&mut model, &mut std::collections::HashSet::new(), 1, "repair3".into(), "body2".into(), gap_mm, None, None, false, 1.0)
    }

    #[test]
    fn a_handed_over_body_the_repair_finds_nothing_to_do_on_keeps_the_import_refusal() {
        // the kernel's repair finds nothing to repair on a valid cylinder: the import's refusal stands, at the
        // import's path, as without this repair
        let refusal = repair_handed_over(1e-6).expect_err("the import's refusal stands");
        assert_eq!(refusal.code, "CAD_IMPORT");
        assert_eq!(refusal.path.as_deref(), Some("/commands/0"));
        let params = refusal.params.expect("params");
        assert_eq!(params["reason"], "invalid");
        assert_eq!(params["checks"], serde_json::json!(["smlib"]));
    }

    #[test]
    fn a_body_not_handed_over_the_repair_finds_nothing_to_do_on_is_kept() {
        use solidcraft_kernel::api::record::Vec3;
        let body = solidcraft_kernel::cylinder(Vec3::new(0., 0., 0.), Vec3::new(0., 0., 1.), 5.0, 10.0).unwrap();
        let target = crate::faces::Solid { sources: (0..body.face_count()).map(|f| vec![format!("import1/face/{f}")]).collect(), body };
        let (solid, made, reply) = super::repaired(&target, "repair3", "body2", 1e-6, None, None, false).expect("kept");
        assert_eq!(reply["nothing"], true);
        assert_eq!(reply["method"], "kernel");
        assert!(made.is_empty());
        assert_eq!(solid.sources, target.sources);
    }

    /// The faces of a cylinder of radius 5 and height 10 (its side has a NURBS form), as its record holds them.
    fn cylinder_faces() -> Vec<solidcraft_kernel::api::record::brep::Face> {
        use solidcraft_kernel::api::record::Vec3;
        let body = solidcraft_kernel::cylinder(Vec3::new(0., 0., 0.), Vec3::new(0., 0., 1.), 5.0, 10.0).unwrap();
        body.record().faces.clone()
    }

    #[test]
    fn a_gap_repair_keeping_the_faces_maps_each_to_itself_or_its_place() {
        use super::same_faces;
        let faces = cylinder_faces();
        let n = faces.len();
        assert_eq!(same_faces(&faces, &faces, None), Ok((0..n).collect()));
        // written in another order: each face is still the one it matches
        let mut turned = faces.clone();
        turned.rotate_left(1);
        assert_eq!(same_faces(&faces, &turned, None), Ok((0..n).map(|i| (i + 1) % n).collect()));
    }

    #[test]
    fn an_analytic_face_written_back_as_its_nurbs_form_is_that_face() {
        use super::same_faces;
        let faces = cylinder_faces();
        let side = faces.iter().position(|f| f.nurbs.is_some()).expect("the side has a NURBS form");
        let mut written = faces.clone();
        written[side].surface = written[side].nurbs.take().unwrap();
        assert_eq!(same_faces(&faces, &written, None), Ok((0..faces.len()).collect()));
    }

    #[test]
    fn a_face_matching_none_is_named() {
        use super::same_faces;
        let faces = cylinder_faces();
        // its parameter rectangle moved by the least step: no face of the body is it
        let mut moved = faces.clone();
        moved[1].domain[0][1] = f64::from_bits(moved[1].domain[0][1].to_bits() + 1);
        assert_eq!(same_faces(&faces, &moved, None), Err(1));
        // a zero turned into a negative zero is another number to the bit
        let mut signed = faces.clone();
        let k = signed.iter().flat_map(|f| f.domain.iter().flatten()).position(|&x| x == 0.0).expect("a face's rectangle starts at 0");
        let (f, at) = (k / 4, k % 4);
        signed[f].domain[at / 2][at % 2] = -0.0;
        assert_eq!(same_faces(&faces, &signed, None), Err(f));
        // a loop more: not the face
        let mut looped = faces.clone();
        let extra = looped[1].loops[0].clone();
        looped[1].loops.push(extra);
        assert_eq!(same_faces(&faces, &looped, None), Err(1));
        // the face count changed
        assert_eq!(same_faces(&faces, &faces[1..], None), Err(0));
    }

    #[test]
    fn twin_faces_are_never_paired_by_their_order() {
        use super::same_faces;
        // two faces alike in rectangle, loops and surface, as a symmetric part's could be: whatever order
        // the result writes them in, neither is given an owner
        let faces = cylinder_faces();
        let mut twins = faces.clone();
        twins[2] = twins[0].clone();
        let n = twins.len();
        assert_eq!(same_faces(&twins, &twins, None), Err(0));
        let mut swapped = twins.clone();
        swapped.swap(0, 2);
        assert_eq!(same_faces(&twins, &swapped, None), Err(0));
        // a twin that is not first is named where the result has it
        let mut later = faces.clone();
        later[n - 1] = later[1].clone();
        let mut out = faces.clone();
        out[n - 1] = out[1].clone();
        assert_eq!(same_faces(&later, &out, None), Err(1));
    }

    #[test]
    fn a_heal_before_the_gap_repair_must_give_the_same_map() {
        use super::same_faces;
        let faces = cylinder_faces();
        let n = faces.len();
        let mut turned = faces.clone();
        turned.rotate_left(1);
        let matched: Vec<usize> = (0..n).map(|i| (i + 1) % n).collect();
        // the heal's map is the one the faces give: kept
        assert_eq!(same_faces(&faces, &turned, Some(&matched)), Ok(matched.clone()));
        // the heal said the faces kept their places, but the gap repair wrote them in another order: refused at
        // the first face the two maps disagree on
        let kept: Vec<usize> = (0..n).collect();
        assert_eq!(same_faces(&faces, &turned, Some(&kept)), Err(0));
        // a heal map of another length
        assert_eq!(same_faces(&faces, &faces, Some(&kept[1..])), Err(0));
    }

    /// A cone of radius 5 and height 10, its apex at (0, 10, 0): the right triangle (0, 0), (5, 0), (0, 10) of the XY
    /// plane revolved a full turn about the y axis.
    fn cone() -> solidcraft_kernel::Body {
        use solidcraft_kernel::api::record::{Loop2, Plane, Region2, Seg2, Vec2};
        let (a, b, c) = (Vec2::new(0., 0.), Vec2::new(5., 0.), Vec2::new(0., 10.));
        let outer = Loop2 { segs: vec![Seg2::Line { a, b }, Seg2::Line { a: b, b: c }, Seg2::Line { a: c, b: a }] };
        let region = Region2 { outer, holes: Vec::new() };
        let mut bodies = solidcraft_kernel::revolve(&Plane::XY, &[region], Vec2::new(0., 0.), Vec2::new(0., 1.),
                                                    std::f64::consts::TAU).unwrap();
        bodies.remove(0)
    }

    /// The cone with its cone face's apex row opened into a ring of radius `d` mm round the axis (each control point
    /// moved `d` away from the axis, toward the next row's side), as NIST STC-07's rows lie 5.78e-6 mm off the apex.
    fn nudged(d: f64) -> solidcraft_kernel::Body {
        use solidcraft_kernel::api::record::brep::Surface;
        let body = cone();
        let mut record = body.record().clone();
        let face = record.faces.iter().position(|f| matches!(f.surface, Surface::Cone { .. })).expect("a cone face");
        let apex = [0.0, 10.0, 0.0];
        let Some(Surface::RationalSpline { homogeneous, .. }) = record.faces[face].nurbs.as_mut() else { panic!("a rational NURBS form") };
        let pt = |h: [f64; 4]| [h[0] / h[3], h[1] / h[3], h[2] / h[3]];
        let at_apex = |h: [f64; 4]| { let p = pt(h); ((p[0] - apex[0]).powi(2) + (p[1] - apex[1]).powi(2) + (p[2] - apex[2]).powi(2)).sqrt() < 1e-9 };
        let (nu, nv) = (homogeneous.len(), homogeneous[0].len());
        // the side of the net at the apex, each point with its neighbour one row in
        let sides: [Vec<((usize, usize), (usize, usize))>; 4] = [
            (0..nv).map(|j| ((0, j), (1, j))).collect(), (0..nv).map(|j| ((nu - 1, j), (nu - 2, j))).collect(),
            (0..nu).map(|i| ((i, 0), (i, 1))).collect(), (0..nu).map(|i| ((i, nv - 1), (i, nv - 2))).collect()];
        let side = sides.into_iter().find(|s| s.iter().all(|&((i, j), _)| at_apex(homogeneous[i][j]))).expect("a side at the apex");
        for ((i, j), (k, l)) in side {
            let n = pt(homogeneous[k][l]);
            let r = (n[0] * n[0] + n[2] * n[2]).sqrt();
            let w = homogeneous[i][j][3];
            let (x, z) = if r > 0.0 { (n[0] / r * d, n[2] / r * d) } else { (0.0, 0.0) };
            homogeneous[i][j] = [(apex[0] + x) * w, apex[1] * w, (apex[2] + z) * w, w];
        }
        solidcraft_kernel::Body::from_record(record).unwrap()
    }

    /// The cone cut `d` mm of its generator's run short of its apex, as a cone is (its apex row a circle on the cone,
    /// each control point `d / 5` of the way from the apex to the one beside it in the base row), in a body of tolerance
    /// `tolerance` mm: SMLib's pole test calls a side "close to singular" when it lies within half the face's
    /// tolerance, so the same cut passes in a body of tight tolerance and fails in one of loose tolerance, as NIST
    /// STC-07's cones do.
    fn cut_short(d: f64, tolerance: f64) -> solidcraft_kernel::Body {
        use solidcraft_kernel::api::record::brep::Surface;
        let mut record = cone().record().clone();
        record.tolerance = tolerance;
        let face = record.faces.iter().position(|f| matches!(f.surface, Surface::Cone { .. })).expect("a cone face");
        let apex = [0.0, 10.0, 0.0];
        let Some(Surface::RationalSpline { homogeneous, .. }) = record.faces[face].nurbs.as_mut() else { panic!("a rational NURBS form") };
        let pt = |h: [f64; 4]| [h[0] / h[3], h[1] / h[3], h[2] / h[3]];
        let at_apex = |h: [f64; 4]| { let p = pt(h); ((p[0] - apex[0]).powi(2) + (p[1] - apex[1]).powi(2) + (p[2] - apex[2]).powi(2)).sqrt() < 1e-9 };
        let (nu, nv) = (homogeneous.len(), homogeneous[0].len());
        let sides: [Vec<((usize, usize), (usize, usize))>; 4] = [
            (0..nv).map(|j| ((0, j), (1, j))).collect(), (0..nv).map(|j| ((nu - 1, j), (nu - 2, j))).collect(),
            (0..nu).map(|i| ((i, 0), (i, 1))).collect(), (0..nu).map(|i| ((i, nv - 1), (i, nv - 2))).collect()];
        let side = sides.into_iter().find(|s| s.iter().all(|&((i, j), _)| at_apex(homogeneous[i][j]))).expect("a side at the apex");
        let s = d / 5.0;
        for ((i, j), (k, l)) in side {
            let n = pt(homogeneous[k][l]);
            let w = homogeneous[i][j][3];
            homogeneous[i][j] = [(apex[0] + s * (n[0] - apex[0])) * w, (apex[1] + s * (n[1] - apex[1])) * w, (apex[2] + s * (n[2] - apex[2])) * w, w];
        }
        solidcraft_kernel::Body::from_record(record).unwrap()
    }

    #[test]
    fn a_cone_cut_a_hair_short_of_its_apex_fails_the_pole_test_by_its_tolerance_and_the_apex_fix_passes_it() {
        // the cone's own tolerance (2e-5 mm): a cut of 1e-6 mm passes as it is, and is never touched
        let tight = cut_short(1e-6, 2e-5);
        assert!(solidcraft_kernel::failing_check(&tight).unwrap().is_none());
        assert!(super::apex_fix(&tight, 1e-3).is_none());
        // a tolerance of 1e-3 mm: a cut of 6e-6 mm (its row 1.47e-5 mm from the apex) fails SMLib's pole test, on the
        // cone alone, as STC-07's cones do
        let loose = cut_short(6e-6, 1e-3);
        let failed = solidcraft_kernel::failing_check(&loose).unwrap().expect("the pole test fails");
        assert!(super::answered_by_apex(&failed.tests), "{:?}", failed.tests);
        assert!(failed.tests.iter().any(|t| t.name.starts_with("SmSurface::Test #5 Bad Surf Pole Approximation")));
        // the fix moves that one row onto the apex, by its distance, and the body passes the whole check
        assert!(super::apex_fix(&loose, 1e-5).is_none(), "beyond the limit nothing moves");
        let (fixed, rows, largest) = super::apex_fix(&loose, 1e-3).expect("the apex fix");
        assert_eq!(rows, 1);
        // the farthest point of the row: the cut of a corner of the base circle's net, at radius 5 sqrt 2 and 10 below the apex
        let ring = 6e-6 / 5.0 * (2.0 * 5.0f64 * 5.0 + 10.0 * 10.0).sqrt();
        assert!((largest - ring).abs() < 1e-12, "{largest} {ring}");
        assert!(solidcraft_kernel::failing_check(&fixed).unwrap().is_none());
    }

    #[test]
    fn the_import_sets_a_cone_s_apex_row_onto_its_apex_only_within_its_limit_and_only_for_the_apex_tests() {
        // v16 section 4.11: the cone cut 6e-6 mm short in a body of tolerance 1e-3 mm fails the pole test alone
        let loose = cut_short(6e-6, 1e-3);
        let failed = solidcraft_kernel::failing_check(&loose).unwrap().expect("the pole test fails").tests;
        let (fixed, read_fix) = super::read_fixes(&loose, &failed).expect("the import's apex fix").expect("applied");
        let ring = 6e-6 / 5.0 * (2.0 * 5.0f64 * 5.0 + 10.0 * 10.0).sqrt();
        let serde_json::Value::Array(fixes) = &read_fix else { panic!("a list: {read_fix}") };
        assert_eq!(fixes.len(), 1);
        assert_eq!((&fixes[0]["method"], &fixes[0]["rows"]), (&serde_json::json!("apex"), &serde_json::json!(1)));
        let largest = fixes[0]["largest_move_mm"].as_f64().unwrap();
        assert!((largest - ring).abs() < 1e-12, "{largest} {ring}");
        assert!(largest <= super::AUTO_APEX_MM);
        assert!(solidcraft_kernel::failing_check(&fixed).unwrap().is_none());
        assert_eq!(fixed.face_count(), loose.face_count());
        // a row farther than the limit is not moved, nothing is made, and the refusal says why
        let why = super::read_fixes_within(&loose, &failed, 1e-5).expect("tried").expect_err("declined");
        assert_eq!(why, "the cone apex fix was tried: no apex row lies within 0.00001 mm of its apex; the nearest lies 1.4696938459518996e-5 mm from it");
        // a check that fails any other test beside them is not answered
        let other = solidcraft_kernel::FailedTest { name: "SmBrep::Test #0 Bad Gap: Edge/Vertex gap across Edgeuse start larger than tol".into(),
                                                    number: Some(0), owners: vec!["SmEdgeuse".into()], ..failed[0].clone() };
        assert!(super::read_fixes(&loose, &[failed.clone(), vec![other]].concat()).is_none());
        // a cone whose check passes has no failed test to answer
        assert!(super::read_fixes(&cut_short(1e-6, 2e-5), &[]).is_none());
        // the pole test beside the cone's, on a body with no sphere: both are tried, the pole fix finds nothing
        let pole = pole_test(&failed[0]);
        let why = super::read_fixes(&loose, &[failed.clone(), vec![pole]].concat()).expect("tried").expect_err("declined");
        assert_eq!(why, "the cone apex fix and the sphere pole fix were tried: no vertex of a sphere face lies within 0.001 mm of its pole");
    }

    /// SMLib's `SmFace #12` "Face->Vertex" as the check reports it, the rest of `like`.
    fn pole_test(like: &solidcraft_kernel::FailedTest) -> solidcraft_kernel::FailedTest {
        solidcraft_kernel::FailedTest { name: "SmFace::Test #12 Face->Vertex: Every Face->Vertex must classify back to the face".into(),
                                        number: Some(12), owners: vec!["SmFace".into()], ..like.clone() }
    }

    /// A half sphere of radius 5 (a quarter disc turned half a turn about the y axis), its pole vertex moved `d` mm
    /// along x off the pole at (0, 5, 0), as NIST CTC-04's sphere poles lie 4e-10 to 5e-10 mm off theirs.
    fn half_sphere(d: f64) -> (solidcraft_kernel::Body, usize) {
        use solidcraft_kernel::api::record::{Loop2, Plane, Region2, Seg2, Vec2};
        let o = Vec2::new(0., 0.);
        let outer = Loop2 { segs: vec![Seg2::Line { a: o, b: Vec2::new(5., 0.) },
            Seg2::Arc { center: o, radius: 5., start: 0., sweep: std::f64::consts::FRAC_PI_2 },
            Seg2::Line { a: Vec2::new(0., 5.), b: o }] };
        let body = solidcraft_kernel::revolve(&Plane::XY, &[Region2 { outer, holes: Vec::new() }], o, Vec2::new(0., 1.),
                                              std::f64::consts::PI).unwrap().remove(0);
        let mut record = body.record().clone();
        let pole = record.vertices.iter().position(|v| (v.point[0].abs() + (v.point[1] - 5.).abs() + v.point[2].abs()) < 1e-9).expect("the pole vertex");
        record.vertices[pole].point[0] += d;
        (solidcraft_kernel::Body::from_record(record).unwrap(), pole)
    }

    #[test]
    fn the_import_sets_a_sphere_s_pole_vertex_onto_its_pole_only_within_its_limit() {
        // a half sphere's pole vertex 4.4e-10 mm off its pole: the check passes as it is, so the import never asks; asked
        // with the pole test, the fix sets that one vertex onto the pole exactly, and the body passes the whole check
        let (off, pole) = half_sphere(4.4e-10);
        assert!(solidcraft_kernel::failing_check(&off).unwrap().is_none());
        let like = solidcraft_kernel::FailedTest { name: String::new(), number: None, owners: Vec::new(), times: 1 };
        let (fixed, read_fix) = super::read_fixes(&off, &[pole_test(&like)]).expect("the pole fix").expect("applied");
        let serde_json::Value::Array(fixes) = &read_fix else { panic!("a list: {read_fix}") };
        assert_eq!(fixes.len(), 1);
        assert_eq!((&fixes[0]["method"], &fixes[0]["vertices"]), (&serde_json::json!("pole"), &serde_json::json!(1)));
        // the move is the vertex's distance from the pole the sphere's frame gives, 4.4e-10 mm to within the last bits
        let moved = fixes[0]["largest_move_mm"].as_f64().unwrap();
        assert!((moved - 4.4e-10).abs() < 1e-14, "{moved}");
        let p = fixed.record().vertices[pole].point;
        assert!((p[0].powi(2) + (p[1] - 5.0).powi(2) + p[2].powi(2)).sqrt() < 1e-14, "{p:?}");
        assert!(solidcraft_kernel::failing_check(&fixed).unwrap().is_none());
        // every other vertex, edge and face stays as it was
        let (was, now) = (off.record(), fixed.record());
        assert!(was.vertices.iter().zip(&now.vertices).enumerate().all(|(i, (a, b))| i == pole || a == b));
        assert_eq!((&was.edges, &was.faces), (&now.edges, &now.faces));
        // a vertex farther than the limit is not moved, and the refusal says how near it comes
        let (far, _) = half_sphere(2e-3);
        let why = super::read_fixes(&far, &[pole_test(&like)]).expect("tried").expect_err("declined");
        assert!(why.starts_with("the sphere pole fix was tried: no vertex of a sphere face lies within 0.001 mm of its pole; the nearest lies 2.0000000000"), "{why}");
    }

    #[test]
    fn a_cone_whose_apex_row_meets_at_the_apex_is_left_alone() {
        let body = cone();
        assert!(solidcraft_kernel::failing_check(&body).unwrap().is_none());
        assert!(super::apex_fix(&body, 1.0).is_none());
    }

    #[test]
    fn an_apex_row_a_few_microns_off_is_set_to_the_apex_within_the_limit_only() {
        use solidcraft_kernel::api::record::brep::Surface;
        let body = nudged(6e-6);
        let mut record = body.record().clone();
        assert_eq!(super::apex_rows(&mut record, 5e-6), (0, 0.0), "beyond the limit nothing moves");
        let (rows, largest) = super::apex_rows(&mut record, 1e-3);
        assert_eq!(rows, 1);
        assert!((largest - 6e-6).abs() < 1e-12, "{largest}");
        // the moved row is one point now, and every other control point, the surface and the loops are as before
        let face = record.faces.iter().position(|f| matches!(f.surface, Surface::Cone { .. })).unwrap();
        let before = body.record().faces[face].clone();
        let (Some(Surface::RationalSpline { homogeneous: now, .. }), Some(Surface::RationalSpline { homogeneous: was, .. })) =
            (record.faces[face].nurbs.as_ref(), before.nurbs.as_ref()) else { panic!("rational forms") };
        let mut changed = Vec::new();
        for (i, (a, b)) in now.iter().zip(was).enumerate() {
            for (j, (p, q)) in a.iter().zip(b).enumerate() {
                if p != q {
                    changed.push((i, j, [p[0] / p[3], p[1] / p[3], p[2] / p[3]]));
                }
            }
        }
        assert_eq!(changed.len(), now.len(), "one row: one point per row of the other direction");
        assert!(changed.iter().all(|c| c.1 == changed[0].1 && c.2 == changed[0].2), "{changed:?}");
        assert!(((changed[0].2[0]).powi(2) + (changed[0].2[1] - 10.0).powi(2) + (changed[0].2[2]).powi(2)).sqrt() < 1e-12);
        assert_eq!((&record.faces[face].surface, &record.faces[face].loops, &record.faces[face].domain),
                   (&before.surface, &before.loops, &before.domain));
        // a second pass finds nothing
        assert_eq!(super::apex_rows(&mut record, 1e-3), (0, 0.0));
    }

    #[test]
    fn only_a_check_failing_cone_pole_tests_alone_is_answered() {
        use solidcraft_kernel::FailedTest;
        let test = |name: &str, number: u32, owner: &str| FailedTest {
            name: name.into(), number: Some(number), owners: vec![owner.into()], times: 1 };
        let pole = test("SmSurface::Test #5 Bad Surf Pole Approximation: Surface is close to singular at boundary - should be tightened to exactly singular", 5, "SmCone");
        let generator = test("SmSurfOfRevolution::Test #10 Dist U: Bad GenCurve eval does not map to Surface eval within dScaledZero", 10, "SmCone");
        assert!(super::answered_by_apex(&[pole.clone()]));
        assert!(super::answered_by_apex(&[pole.clone(), generator.clone()]));
        // nothing failed, another test beside, the same test on another surface, the same number in another class
        assert!(!super::answered_by_apex(&[]));
        assert!(!super::answered_by_apex(&[pole.clone(), test("SmFace::Test #36 Face Near missing Seam", 36, "SmFace")]));
        assert!(!super::answered_by_apex(&[test("SmSurface::Test #5 Bad Surf Pole Approximation", 5, "SmBSplineSurface")]));
        assert!(!super::answered_by_apex(&[test("SmBrep::Test #5 Tolerance: Face tolerance", 5, "SmCone")]));
        // the class and number right but another test's name
        assert!(!super::answered_by_apex(&[test("SmSurface::Test #5 Something Else: another test", 5, "SmCone")]));
    }

    #[test]
    fn a_cone_cut_just_short_of_its_apex_is_never_touched() {
        // its top row lies 1e-4 mm round the axis, within any repair's gap of the apex, but the body passes the check
        use solidcraft_kernel::api::record::{Loop2, Plane, Region2, Seg2, Vec2};
        let top = 10.0 - 2e-4;
        let pts = [Vec2::new(0., 0.), Vec2::new(5., 0.), Vec2::new(1e-4, top), Vec2::new(0., top)];
        let segs = (0..4).map(|i| Seg2::Line { a: pts[i], b: pts[(i + 1) % 4] }).collect();
        let region = Region2 { outer: Loop2 { segs }, holes: Vec::new() };
        let body = solidcraft_kernel::revolve(&Plane::XY, &[region], Vec2::new(0., 0.), Vec2::new(0., 1.),
                                              std::f64::consts::TAU).unwrap().remove(0);
        if solidcraft_kernel::failing_check(&body).unwrap().is_none() {
            assert!(super::apex_fix(&body, 1.0).is_none());
        }
    }

    #[test]
    fn only_smbreps_tolerance_tests_count_by_their_number() {
        use super::brep_number;
        assert_eq!(brep_number("SmBrep::Test #59 Tolerance: Edge tolerance relative to brep tolerance", Some(59), "Tolerance"), Some(59));
        assert_eq!(brep_number("SmBrep::Test #5 Tolerance: Face tolerance relative to brep tolerance", Some(5), "Tolerance"), Some(5));
        // the same number in another class is not the face tolerance test
        assert_eq!(brep_number("SmSurface::Test #5 Bad Surf Pole Approximation: Surface is close to singular at boundary", Some(5), "Tolerance"), None);
        assert_eq!(brep_number("SmEdge::Test #7 Bad Edge Length: less than edge tolerance", Some(7), "Tolerance"), None);
        assert_eq!(brep_number("SmBrep::Test without a number", None, "Tolerance"), None);
        // SmBrep's gap table numbers its tests from 0 as well: its #5 is no tolerance test
        assert_eq!(brep_number("SmBrep::Test #5 Bad Gap: Vertex/Face gap across Edgeuse end larger than tol", Some(5), "Tolerance"), None);
        assert_eq!(brep_number("SmBrep::Test #2 Bad Gap: Edge/Vertex gap across Edgeuse end larger than tol", Some(2), "Bad Gap"), Some(2));
        assert_eq!(brep_number("SmBrep::Test #2 Tolerance: Edge tolerance relative to brep tolerance", Some(2), "Bad Gap"), None);
        assert_eq!(brep_number("SmBrep::Test #82 Tolerance: Vertex tolerance is too wide to excuse by clearance (offset=0.0075, tolerance=0.0001)", Some(82), "Tolerance"), Some(82));
    }

    #[test]
    fn points_in_one_plane_are_flat_far_from_the_origin_too() {
        use super::coplanar;
        use solidcraft_kernel::api::record::Vec3;
        let n = Vec3::new(0., 0., 1.);
        // a 20 x 10 rectangle at z = 5, and the same 1e5 mm from the origin
        for o in [0.0, 1e5] {
            let pts = [Vec3::new(o, o, 5.), Vec3::new(o + 20., o, 5.), Vec3::new(o + 20., o + 10., 5.), Vec3::new(o, o + 10., 5.)];
            assert!(coplanar(n, Vec3::new(o, o, 5.), &pts), "{o}");
        }
        // one point off the plane by more than 1e-9 of the diagonal (22.36 mm: 2.2e-8 mm) is not flat
        let pts = [Vec3::new(0., 0., 5.), Vec3::new(20., 0., 5.), Vec3::new(20., 10., 5. + 3e-8), Vec3::new(0., 10., 5.)];
        assert!(!coplanar(n, Vec3::new(0., 0., 5.), &pts));
        let pts = [Vec3::new(0., 0., 5.), Vec3::new(20., 0., 5.), Vec3::new(20., 10., 5. + 1e-8), Vec3::new(0., 10., 5.)];
        assert!(coplanar(n, Vec3::new(0., 0., 5.), &pts));
        // a tilted plane: x + z = 0
        let t = Vec3::new(std::f64::consts::FRAC_1_SQRT_2, 0., std::f64::consts::FRAC_1_SQRT_2);
        let pts = [Vec3::new(0., 0., 0.), Vec3::new(10., 0., -10.), Vec3::new(10., 7., -10.), Vec3::new(0., 7., 0.)];
        assert!(coplanar(t, Vec3::new(0., 0., 0.), &pts));
        assert!(!coplanar(n, Vec3::new(0., 0., 0.), &pts));
    }

    #[test]
    fn a_vertex_takes_the_widest_gap_of_its_sewn_edges() {
        // edges 0 (gap 0.05) and 1 (gap 0.01) meet at vertex 1, tolerance 0.2: within 4.1 x 0.05
        let edges = vec![(0.2, [0, 1]), (0.04, [1, 2]), (1e-7, [2, 3]), (1e-7, [3, 0])];
        let vertices = vec![0.2, 0.2, 0.04, 1e-7];
        assert!(excuse_holds(Some(TOL), Some(&[]), &edges, &vertices, FLOORS, &[(0, 0.05), (1, 0.01)]));
        // vertex 2 is an end of edge 1 only (gap 0.01): 0.05 is above 4.1 x 0.01
        let vertices = vec![0.2, 0.2, 0.05, 1e-7];
        assert!(!excuse_holds(Some(TOL), Some(&[]), &edges, &vertices, FLOORS, &[(0, 0.05), (1, 0.01)]));
    }
}

/// The `open` refusal for a body still open after the feature, with section 4.4's measures: of the
/// result, or of the imported body `before` when the kernel cannot count the result's open edges
/// (`measured_on` says which, section 5.1).
fn still_open(body: &kernel::Body, before: &kernel::Body) -> Error {
    let (mut params, on, message) = if body.open_edge_count().is_ok() {
        (step::open_measures(body), "result", "The body is still open after the repair")
    } else {
        (
            step::open_measures(before),
            "import",
            "The body is still open after the repair; the kernel cannot measure its result, so the measures are the imported body's",
        )
    };
    params["message"] = json!(message);
    params["measured_on"] = json!(on);
    refused("open", message, params)
}

/// The loops of free edges of `body`, each as a point inside each of its edges (for the kernel's
/// patch, which picks edges by points) and the points along them (for the planar test).
fn free_loops(body: &kernel::Body) -> Result<Vec<(Vec<Vec3>, Vec<step::P3>)>, Error> {
    let mesh = body.mesh(&kernel::MeshTolerance::chord(0.01)).map_err(|e| kernel_refused(e.to_string()))?;
    let topo = body.topology();
    let free: Vec<usize> = (0..mesh.edges.len()).filter(|&e| mesh.edge_faces.get(e).is_some_and(|f| f.len() == 1)).collect();
    let ends: Vec<Option<[u32; 2]>> = free.iter().map(|&e| topo.edge_vertices(e).map(|v| [v[0] as u32, v[1] as u32])).collect();
    let mut seen = vec![false; free.len()];
    let mut out = Vec::new();
    for start in 0..free.len() {
        if seen[start] {
            continue;
        }
        seen[start] = true;
        let mut stack = vec![start];
        let mut members = Vec::new();
        while let Some(i) = stack.pop() {
            members.push(i);
            for j in 0..free.len() {
                let joined = matches!((ends[i], ends[j]), (Some(a), Some(b)) if a.iter().any(|v| b.contains(v)));
                if !seen[j] && joined {
                    seen[j] = true;
                    stack.push(j);
                }
            }
        }
        // The edges chained end to end, each polyline turned to run on from the one before, so that the
        // points walk round the loop (the planar test's Newell normal needs them in order).
        members.sort_unstable();
        let mut chain: Vec<(usize, bool)> = Vec::with_capacity(members.len());
        let mut left = members.clone();
        let first = left.remove(0);
        let mut end = ends[first].map(|e| e[1]);
        chain.push((first, false));
        while !left.is_empty() {
            let next = left.iter().position(|&j| matches!((end, ends[j]), (Some(v), Some(e)) if e.contains(&v)));
            let j = left.remove(next.unwrap_or(0));
            let reversed = matches!((end, ends[j]), (Some(v), Some(e)) if e[1] == v && e[0] != v);
            end = ends[j].map(|e| if reversed { e[0] } else { e[1] });
            chain.push((j, reversed));
        }
        let mut picks = Vec::new();
        let mut points = Vec::new();
        for &(i, reversed) in &chain {
            let line: Vec<_> = if reversed { mesh.edges[free[i]].iter().rev().cloned().collect() } else { mesh.edges[free[i]].clone() };
            let line = &line;
            // A point inside the edge: its middle sample, or the middle of a two-point line, whose ends
            // are vertices two edges share.
            let inside = match line.len() {
                0 => None,
                2 => Some(Vec3::new((line[0].x + line[1].x) / 2.0, (line[0].y + line[1].y) / 2.0, (line[0].z + line[1].z) / 2.0)),
                n => line.get(n / 2).map(|p| Vec3::new(p.x, p.y, p.z)),
            };
            picks.extend(inside);
            points.extend(line.iter().map(|p| [p.x, p.y, p.z]));
        }
        out.push((picks, points));
    }
    Ok(out)
}

/// Replays `repair` command `index` on `body` (section 5.1). `gap_mm`, `short_edge_mm` and
/// `sliver_mm` are millimetres whatever the document unit, as the grammar reads them, so `scale` is
/// not used.
#[allow(clippy::too_many_arguments, unused_variables)]
pub fn repair(
    model: &mut features::Features,
    ids: &mut HashSet<String>,
    index: usize,
    id: String,
    body: String,
    gap_mm: f64,
    short_edge_mm: Option<f64>,
    sliver_mm: Option<f64>,
    patch_holes: bool,
    scale: f64,
) -> Result<(), Error> {
    let path = format!("/commands/{index}");
    crate::register(ids, &id)?;
    let target = model
        .solid(&body)
        .ok_or_else(|| Error::new("CAD_ID_UNKNOWN", format!("{path}/body"), "Unknown body"))?
        .clone();
    // A closed solid handed over for its tolerance tests alone (section 4.4): a result that still fails
    // the kernel's check is refused with the import's own `invalid`, as without this repair; so is one the
    // kernel finds nothing to repair on, which is the body the import refused.
    let mut deferred = model.take_deferred(&body);
    let (solid, made, reply) = repaired(&target, &id, &body, gap_mm, short_edge_mm, sliver_mm, patch_holes).map_err(|e| {
        let invalid = e.code == "CAD_REPAIR" && e.params.as_ref().is_some_and(|p| p["reason"] == "invalid");
        match deferred.take() {
            Some(import) if invalid => import,
            _ => at(&path, e),
        }
    })?;
    if let Some(import) = deferred.filter(|_| reply["nothing"] == true) {
        return Err(import);
    }
    model.replace_solid(&body, solid);
    model.record_repair(id, &body, made, reply);
    Ok(())
}

/// `target` repaired, with the sources its patches made and its reply entry; refusals without a path.
fn repaired(
    target: &Solid,
    id: &str,
    body_id: &str,
    gap_mm: f64,
    short_edge_mm: Option<f64>,
    sliver_mm: Option<f64>,
    patch_holes: bool,
) -> Result<(Solid, Vec<String>, Value), Error> {
    if !(gap_mm.is_finite() && gap_mm > 0.0 && gap_mm <= MAX_GAP_MM) {
        return Err(Error::coded("CAD_RANGE", format!("A repair's gap_mm must be more than 0 and at most {MAX_GAP_MM} mm")));
    }
    let tolerance = target.body.tolerance();
    for (key, value) in [("short_edge_mm", short_edge_mm), ("sliver_mm", sliver_mm)] {
        let Some(value) = value else { continue };
        if !(value.is_finite() && value >= 0.0) {
            return Err(Error::coded("CAD_RANGE", format!("A repair's {key} must be 0 or more")));
        }
        if value > tolerance {
            return Err(refused(
                "unsupported",
                format!("The kernel heals {key} only up to the body's tolerance, {tolerance} mm"),
                json!({"key": key, "value": value, "tolerance_mm": tolerance}),
            ));
        }
    }
    // A closed body the check fails only for its cones' apex rows (section 5.1, method `apex`): each row within
    // gap_mm of its apex set to the apex, when the result passes every check below. Faces stay in place.
    if target.body.open_edge_count().unwrap_or(1) == 0 {
        if let Some((body, rows, largest)) = apex_fix(&target.body, gap_mm) {
            if checks(&body).0.is_empty() && encloses_volume(&body).is_ok() && drawn(&body) {
                let reply = json!({
                    "id": id,
                    "nothing": false,
                    "method": "apex",
                    "tolerance_excused": false,
                    "largest_tolerance_mm": null,
                    "repaired": {
                        "rebuilt": 0, "refused": 0, "sewn": 0, "healed": false, "moved_vertices": 0, "grown_vertices": 0,
                        "grown_edges": 0, "largest_gap_mm": null, "patched": 0, "planar_patches": 0,
                        "collapsed_edges": 0, "removed_slivers": 0, "apex_rows": rows, "largest_apex_move_mm": largest,
                    },
                });
                return Ok((Solid { body, sources: target.sources.clone() }, Vec::new(), reply));
            }
        }
    }
    // The kernel's repair, its own patches off: heal, gap repair, faces rebuilt, edges sewn.
    // A body whose faces all lie in one plane closes, whatever patches it gets, into no volume (section 5.1
    // `invalid`, checks ["volume"]): said before sewing, which would fail inside the kernel (a single
    // rectangle with patch_holes).
    if patch_holes && target.body.open_edge_count().unwrap_or(0) > 0 && flat(&target.body) {
        let message = "The body's faces all lie in one plane: no repair of it encloses a volume";
        return Err(refused("invalid", message, json!({"checks": ["volume"], "message": message, "volume_mm3": null})));
    }
    // The exact path first (section 5.1): the faces beside each gap extended on their own surfaces until
    // they meet, no tolerance widened and nothing excused; the result must pass every check below.
    if target.body.open_edge_count().unwrap_or(0) > 0 {
        let passes = |b: &kernel::Body| checks(b).0.is_empty() && encloses_volume(b).is_ok() && drawn(b);
        if let Some(x) = extend::extended(target, gap_mm, &passes) {
            let sources: Vec<Vec<String>> = x.kept.iter().map(|&f| target.sources.get(f).cloned().unwrap_or_default()).collect();
            let reply = json!({
                "id": id,
                "nothing": false,
                "method": "extend",
                "tolerance_excused": false,
                "largest_tolerance_mm": x.largest_tolerance,
                "repaired": {
                    "rebuilt": 0, "refused": 0, "sewn": x.pairs, "healed": false, "moved_vertices": 0, "grown_vertices": 0,
                    "grown_edges": 0, "largest_gap_mm": x.largest_gap, "patched": 0, "planar_patches": 0,
                    "collapsed_edges": 0, "removed_slivers": 0,
                },
            });
            return Ok((Solid { body: x.body, sources }, Vec::new(), reply));
        }
    }
    let options = kernel::RepairOptions { gap: gap_mm, patch_holes: false, heal_first: true };
    // The faces' parameter ranges widened (same surfaces, same faces in the same order), so that an edge
    // sewn a gap away still lies in the domain of each face beside it; else the result is used as read.
    let input = widened(&target.body, WIDEN_FACTOR * gap_mm).unwrap_or_else(|| target.body.clone());
    let (sewn, report) = match kernel::repair(&input, &options) {
        Ok((body, report)) => (body, report),
        Err(kernel::KernelError::Repair(kernel::RepairRefusal::NothingToRepair)) => {
            let reply = json!({"id": id, "nothing": true, "method": "kernel", "repaired": null,
                "tolerance_excused": false, "largest_tolerance_mm": null});
            return Ok((target.clone(), Vec::new(), reply));
        }
        // Nothing sewn: the free edges bound holes. Patched below when asked, else still open.
        Err(kernel::KernelError::Invalid(message)) if message.starts_with("nothing sewn") => {
            (target.body.clone(), kernel::RepairReport::default())
        }
        Err(kernel::KernelError::Repair(why @ (kernel::RepairRefusal::CheckFails(_) | kernel::RepairRefusal::GapRepairRefused { .. }))) => {
            let (mut failed, message) = checks(&target.body);
            let message = if message.is_empty() { why.to_string() } else { message };
            // the kernel's own check failed, whatever the record's and SMLib's whole check say here
            if failed.is_empty() {
                failed.push("smlib");
            }
            return Err(refused("invalid", message.clone(), json!({"checks": failed, "message": message})));
        }
        // The kernel's stitch keeps a sewn result only when SMLib's check finds it no worse than before:
        // a result it finds worse fails the validity check (section 5.1 `invalid`), not the kernel.
        Err(e) if e.to_string().contains("finds the sewn part worse") => {
            let message = e.to_string();
            return Err(refused("invalid", message.clone(), json!({"checks": ["smlib"], "message": message})));
        }
        Err(e) => return Err(kernel_refused(e.to_string())),
    };
    // The faces of `sewn`, each the face of `target` it was (the heal's map; the rest keep their places).
    // The kernel's sewing reorders faces, so the map is its history over the repair's input when it gives
    // one; else the heal's map; else (nothing sewn, nothing healed: the body is the input) each face itself.
    let from_history = sewn.history().filter(|h| h.operands == 1 && h.faces.len() == sewn.face_count()).and_then(|h| {
        h.faces
            .iter()
            .map(|f| match f.origins[..] {
                [kernel::history::FaceOrigin::Face { operand: 0, face }] if f.change != kernel::history::Change::Generated => Some(face),
                _ => None,
            })
            .collect::<Option<Vec<usize>>>()
    });
    let untouched = report.sewn.is_empty() && report.healed.is_none() && report.gap_repaired.is_none();
    // The kernel's bad-gap repair gives no face history and may write faces in another order: with nothing
    // sewn, rebuilt or turned, each face is the one face of the repair's input it matches (`same_faces`), as
    // NIST FTC-11 needs; a face with no such face is refused by name, no owner guessed. When the heal ran
    // first, its map must agree, else the bad-gap repair moved the healed faces.
    let gap_only = report.gap_repaired.is_some() && report.sewn.is_empty() && report.rebuilt.is_empty() && !report.reoriented;
    let kept: Vec<usize> = match (from_history, &report.healed) {
        (Some(map), _) => map,
        (None, healed) if gap_only => same_faces(&input.record().faces, &sewn.record().faces, healed.as_ref().map(|h| h.face_source.as_slice())).map_err(|face| {
            let tag = format!("?{body_id}/{face}");
            let message = format!(
                "The repair's gap repair gave face {tag} of the repaired body no single face of the body it repaired, so its source would not hold"
            );
            refused("history", message.clone(), json!({"face": tag, "message": message}))
        })?,
        (None, Some(h)) if report.sewn.is_empty() => h.face_source.clone(),
        (None, None) if untouched => (0..target.sources.len()).collect(),
        _ => return Err(no_history("The repair gave no exact face history, so the faces' sources would not hold".into())),
    };
    if sewn.face_count() != kept.len() {
        return Err(no_history(format!(
            "The repair gave {} faces where {} were followed, so their sources would not hold",
            sewn.face_count(),
            kept.len()
        )));
    }
    // The holes left, patched here when asked.
    let mut body = sewn;
    let mut patched = 0;
    let mut planes = 0;
    if body.open_edge_count().unwrap_or(0) > 0 {
        if !patch_holes {
            return Err(still_open(&body, &target.body));
        }
        let mut patches = Vec::new();
        for (picks, points) in free_loops(&body)? {
            let patch = if step::planar(&points) {
                planes += 1;
                kernel::patch_edges(&body, &picks)
            } else {
                let spec = kernel::PatchSpec { continuity: kernel::Continuity::G1, ..kernel::PatchSpec::default() };
                kernel::patch_edges_with(&body, &picks, &spec)
            };
            patches.push(patch.map_err(|e| kernel_refused(format!("A hole could not be patched: {e}")))?);
        }
        let mut parts: Vec<&kernel::Body> = vec![&body];
        parts.extend(patches.iter());
        let tol = patches.iter().map(|p| p.tolerance()).fold(body.tolerance(), f64::max) * 2.0;
        let stitched = kernel::stitch(&parts, tol).map_err(|e| kernel_refused(format!("The patches could not be sewn in: {e}")))?;
        if stitched.face_count() != body.face_count() + patches.len() {
            return Err(no_history(format!(
                "Sewing the patches in gave {} faces where {} were followed, so their sources would not hold",
                stitched.face_count(),
                body.face_count() + patches.len()
            )));
        }
        patched = patches.len();
        body = stitched;
    }
    if body.open_edge_count().unwrap_or(1) > 0 {
        return Err(still_open(&body, &target.body));
    }
    let (failed, message) = checks(&body);
    let sewn_edges = sewn_edges(&body, &kept, &report.sewn);
    let largest_tolerance = largest_sewn_tolerance(&body, &sewn_edges);
    let excused = !failed.is_empty() && failed == ["smlib"] && excusable(&body, &target.body, &sewn_edges);
    if !failed.is_empty() && !excused {
        return Err(refused("invalid", message.clone(), json!({"checks": failed, "message": message})));
    }
    // A closed, valid body that encloses no volume (v16 section 5.1): unmeasurable, or at most 1e-9 of
    // the cube of its bounding-box diagonal.
    if let Err(volume_mm3) = encloses_volume(&body) {
        let message = "The repaired body encloses no volume";
        return Err(refused("invalid", message, json!({"checks": ["volume"], "message": message, "volume_mm3": volume_mm3})));
    }
    // Section 5.1 `display`: a face the display mesh (the reply's chord, 0.01) leaves without a triangle, as a
    // sewn edge's tolerance far wider than the face allows does, is the repair's refusal rather than a later
    // CAD_WORKER display.
    if let Some(face) = undrawn(&body) {
        let r = body.record();
        let largest = r.edges.iter().map(|e| e.tolerance).chain(r.vertices.iter().map(|v| v.tolerance)).fold(r.tolerance, f64::max);
        let tag = format!("?{body_id}/{face}");
        let message = format!("The repaired body's face {tag} cannot be drawn: its edges carry tolerances up to {largest} mm");
        return Err(refused("display", message.clone(), json!({"face": tag, "largest_tolerance_mm": largest, "message": message})));
    }
    let made: Vec<String> = (0..patched).map(|k| format!("{id}/patch/{k}")).collect();
    let mut sources: Vec<Vec<String>> = kept.iter().map(|&f| target.sources.get(f).cloned().unwrap_or_default()).collect();
    sources.extend(made.iter().map(|s| vec![s.clone()]));
    let gaps = report.gap_repaired.as_ref();
    let heal = report.healed.as_ref();
    let largest = report.sewn.iter().map(|s| s.gap).chain(gaps.map(|g| g.largest_gap)).fold(None, |m: Option<f64>, g| Some(m.map_or(g, |m: f64| m.max(g))));
    let reply = json!({
        "id": id,
        "nothing": false,
        "method": if patched > 0 { "worker" } else { "kernel" },
        "tolerance_excused": excused,
        "largest_tolerance_mm": largest_tolerance,
        "repaired": {
            "rebuilt": report.rebuilt.len(),
            "refused": report.refused.len(),
            "sewn": report.sewn.len(),
            "healed": heal.is_some(),
            "moved_vertices": gaps.map_or(0, |g| g.moved_vertices),
            "grown_vertices": gaps.map_or(0, |g| g.grown_vertices),
            "grown_edges": gaps.map_or(0, |g| g.grown_edges),
            "largest_gap_mm": largest,
            "patched": patched,
            "planar_patches": planes,
            "collapsed_edges": heal.map_or(0, |h| h.squeezed_edges),
            "removed_slivers": heal.map_or(0, |h| h.collapsed_faces),
        },
    });
    Ok((Solid { body, sources }, made, reply))
}
