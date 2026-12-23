// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! The `defeature` feature (CAD document version 16 section 5.2): small holes,
//! fillets and chamfers found on a body by size, and removed by the kernel's face deletion, which closes
//! each gap by extending the neighbours, all groups in one deletion; where the kernel refuses, every
//! group it cannot remove is named, for the user to keep; the groups `keep` holds stay.
//!
//! The pinned kernel has no feature recognition, so the rules are the worker's, on the kernel's public
//! face classification and adjacency (`face_surface`, `face_neighbours`, `face_edge_indices`,
//! `edge_circle`, `common_axis`, `classify_point`) and its tangency of edges (`tangent_joins`, the
//! kernel's half-degree test at eight stations of each edge, which also measures spline faces).
//! Every rule reads the body as it is, in face order, so the same body and sizes give the same groups.

use super::Error;
use crate::faces::{self, Solid};
use crate::features;
use serde_json::{Value, json};
use solidcraft_kernel as kernel;
use std::collections::{BTreeSet, HashSet};

/// The most faces one `defeature` removes (version 16 section 7).
pub const MAX_FACES: usize = 500;
/// The angle within which two faces are tangent along an edge: the kernel's (`tangent_joins`), in
/// degrees, reported in the reply (Q4a).
pub const TANGENT_DEG: f64 = 0.5;
/// Where on a ring's axis, as a fraction of the way from one end to the other, `classify_point` tells
/// a hole from a boss when the wall's mesh normals do not (Q4a; see `is_hole`).
pub const AXIS_POINT: f64 = 0.5;

/// Replays `defeature` command `index` on `body`; sizes in mm as written (`scale` for the document's
/// other lengths, which the sizes do not take), `keep` face references.
#[allow(clippy::too_many_arguments, unused_variables)]
pub fn defeature(
    model: &mut features::Features,
    ids: &mut HashSet<String>,
    index: usize,
    id: String,
    body: String,
    holes_mm: Option<f64>,
    fillets_mm: Option<f64>,
    chamfers_mm: Option<f64>,
    keep: Vec<String>,
    scale: f64,
) -> Result<(), Error> {
    model.defeature(ids, index, id, body, Sizes { holes: holes_mm, fillets: fillets_mm, chamfers: chamfers_mm }, keep)
}

type P3 = [f64; 3];

fn sub(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn norm(a: P3) -> f64 {
    dot(a, a).sqrt()
}
fn unit(a: P3) -> Option<P3> {
    let n = norm(a);
    (n > 1e-15).then(|| [a[0] / n, a[1] / n, a[2] / n])
}
fn along(p: P3, d: P3, t: f64) -> P3 {
    [p[0] + d[0] * t, p[1] + d[1] * t, p[2] + d[2] * t]
}
fn p3(v: kernel::api::record::Vec3) -> P3 {
    [v.x, v.y, v.z]
}

/// What a group is (section 5.2).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Hole,
    Fillet,
    Chamfer,
}

impl Kind {
    pub fn name(self) -> &'static str {
        match self {
            Kind::Hole => "hole",
            Kind::Fillet => "fillet",
            Kind::Chamfer => "chamfer",
        }
    }
}

/// A hole, a fillet with its corner faces, or a chamfer: removed or kept whole.
#[derive(Clone, Debug)]
pub struct Group {
    pub kind: Kind,
    /// The hole's diameter, the fillet's largest radius, the chamfer's width (mm).
    pub size: f64,
    /// Its faces in the body's face order.
    pub faces: Vec<usize>,
}

/// The sizes of a `defeature` (section 5.2): a feature is found when its size is at most the size.
#[derive(Clone, Copy, Debug, Default)]
pub struct Sizes {
    pub holes: Option<f64>,
    pub fillets: Option<f64>,
    pub chamfers: Option<f64>,
}

/// What the recognition reads of a body once.
struct View<'a> {
    body: &'a kernel::Body,
    /// The analytic surface of each face, where it has one.
    surface: Vec<Option<kernel::FaceSurface>>,
    /// Per edge: the faces it bounds and its exact polyline.
    edges: Vec<(Vec<u32>, Vec<P3>)>,
    /// Per edge: its faces meet with one tangent plane all along it (the kernel's test).
    tangent: Vec<bool>,
    /// Per face: its triangles in the body's mesh (chord 0.01 mm), wound outward.
    facets: Vec<Vec<[P3; 3]>>,
    /// The body's size (its box's diagonal), for relative tolerances.
    size: f64,
}

impl<'a> View<'a> {
    fn new(body: &'a kernel::Body) -> Result<Self, String> {
        let n = body.face_count();
        let surface = (0..n)
            .map(|f| match kernel::face_surface_kind(body, f) {
                kernel::FaceSurfaceKind::Analytic(s) => Some(s),
                _ => None,
            })
            .collect();
        let edges: Vec<(Vec<u32>, Vec<P3>)> =
            body.edge_faces_and_points().into_iter().map(|(f, p)| (f, p.into_iter().map(p3).collect())).collect();
        let mesh = body.mesh(&kernel::MeshTolerance::chord(0.01)).map_err(|e| e.to_string())?;
        let tangent = body.tangent_joins(&mesh);
        if tangent.len() != edges.len() {
            return Err("The CAD kernel could not tell which edges are tangent.".into());
        }
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for (_, pts) in &edges {
            for p in pts {
                for k in 0..3 {
                    lo[k] = lo[k].min(p[k]);
                    hi[k] = hi[k].max(p[k]);
                }
            }
        }
        let size = if lo[0].is_finite() { norm(sub(hi, lo)) } else { 1.0 };
        let mut facets = vec![Vec::new(); n];
        for (tri, &f) in mesh.triangles.iter().zip(&mesh.tri_face) {
            if let Some(list) = facets.get_mut(f as usize) {
                list.push(tri.map(|v| p3(mesh.positions[v as usize])));
            }
        }
        Ok(View { body, surface, edges, tangent, facets, size })
    }

    fn eps(&self) -> f64 {
        1e-7 * self.size.max(1.0)
    }

    fn face_edges(&self, f: usize) -> Vec<usize> {
        kernel::face_edge_indices(self.body, f)
    }

    /// The edges `f` shares with `g`.
    fn shared(&self, f: usize, g: usize) -> Vec<usize> {
        self.face_edges(f)
            .into_iter()
            .filter(|&e| self.edges.get(e).is_some_and(|(fs, _)| fs.contains(&(g as u32))))
            .collect()
    }

    fn length(&self, e: usize) -> f64 {
        self.edges[e].1.windows(2).map(|w| norm(sub(w[1], w[0]))).sum()
    }

    /// A planar face's outward unit normal, from its mesh triangles.
    fn outward(&self, f: usize) -> Option<P3> {
        let mut sum = [0.0; 3];
        for &[a, b, c] in &self.facets[f] {
            let (u, w) = (sub(b, a), sub(c, a));
            sum = [sum[0] + u[1] * w[2] - u[2] * w[1], sum[1] + u[2] * w[0] - u[0] * w[2], sum[2] + u[0] * w[1] - u[1] * w[0]];
        }
        unit(sum)
    }

    /// A cylinder's or torus's radius (a torus's minor radius), a sphere's radius.
    fn blend_radius(&self, f: usize) -> Option<f64> {
        match self.surface[f]? {
            kernel::FaceSurface::Cylinder { radius, .. } => Some(radius),
            kernel::FaceSurface::Torus { minor, .. } => Some(minor),
            kernel::FaceSurface::Sphere { radius, .. } => Some(radius),
            _ => None,
        }
    }
}

/// The groups the survey finds on `body` (section 5.2, "The sizes a body has"): this section's rules with each
/// size `diagonal`, the body's box diagonal.
fn find_all(body: &kernel::Body, diagonal: f64) -> Result<Vec<Group>, String> {
    find(body, &Sizes { holes: Some(diagonal), fillets: Some(diagonal), chamfers: Some(diagonal) })
}

/// Whether group `g` is of a kind `sizes` names and of a size at most its size for that kind.
fn within(g: &Group, sizes: &Sizes) -> bool {
    let size = match g.kind {
        Kind::Hole => sizes.holes,
        Kind::Fillet => sizes.fillets,
        Kind::Chamfer => sizes.chamfers,
    };
    size.is_some_and(|s| g.size <= s * (1.0 + 1e-12))
}

/// The groups `asked` found at the asked sizes that `taken` does not hold whole, each with the group of `all`
/// (the survey's) that holds its first face, if any: (index in `asked`, index in `all`).
fn left_behind(asked: &[Group], taken: &[Group], all: &[Group]) -> Vec<(usize, Option<usize>)> {
    let held: HashSet<usize> = taken.iter().flat_map(|g| g.faces.iter().copied()).collect();
    asked
        .iter()
        .enumerate()
        .filter(|(_, g)| !g.faces.iter().all(|f| held.contains(f)))
        .map(|(i, g)| (i, all.iter().position(|a| a.faces.contains(&g.faces[0]))))
        .collect()
}

/// The groups of `body` that `sizes` reach, in face order of each group's first face.
pub fn find(body: &kernel::Body, sizes: &Sizes) -> Result<Vec<Group>, String> {
    let view = View::new(body)?;
    let mut taken = vec![false; body.face_count()];
    let mut groups = Vec::new();
    if let Some(d) = sizes.holes {
        for g in holes(&view, d)? {
            g.faces.iter().for_each(|&f| taken[f] = true);
            groups.push(g);
        }
    }
    if let Some(r) = sizes.fillets {
        for g in fillets(&view, r, &taken) {
            g.faces.iter().for_each(|&f| taken[f] = true);
            groups.push(g);
        }
    }
    if let Some(w) = sizes.chamfers {
        for g in chamfers(&view, w, &taken) {
            g.faces.iter().for_each(|&f| taken[f] = true);
            groups.push(g);
        }
    }
    groups.sort_by_key(|g| g.faces[0]);
    Ok(groups)
}

// ---- holes ---------------------------------------------------------------------------------------

/// A ring of cylinder faces of one radius on one axis, closed by circles at both ends, with its bottom
/// when it is blind, with the material outside the cylinder (a boss, with it inside, is not taken).
fn holes(view: &View, diameter: f64) -> Result<Vec<Group>, String> {
    let mut out = Vec::new();
    for ring in rings(view, diameter) {
        if ring.closed[0] && ring.closed[1] {
            continue; // a closed pocket of the material: no opening
        }
        if !is_hole(view, &ring)? {
            continue;
        }
        let mut faces: Vec<usize> = ring.faces.into_iter().chain(ring.bottom).collect();
        faces.sort_unstable();
        faces.dedup();
        out.push(Group { kind: Kind::Hole, size: 2.0 * ring.radius, faces });
    }
    Ok(out)
}

/// Whether the material lies outside `ring`'s cylinder (a hole) rather than inside it (a boss): the
/// outward normals of the wall's mesh triangles point toward the axis in a hole and away from it on a
/// boss (their sum over the wall, against the direction away from the axis, is at least half the
/// wall's area in size). Where that does not decide, the kernel's `classify_point` of the axis point
/// at `AXIS_POINT` between the ends decides (outside the body: a hole). The mesh is the one the
/// tangency test already made; `classify_point` costs about 30 ms a call on a plate of 500 faces, and
/// the kernel's `face_normal_at` grows with the body too (Q4a).
fn is_hole(view: &View, ring: &Ring) -> Result<bool, String> {
    let (mut outward, mut area) = (0.0, 0.0);
    for &[a, b, c] in ring.faces.iter().flat_map(|&f| &view.facets[f]) {
        let (u, w) = (sub(b, a), sub(c, a));
        let n = [u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]];
        let centre = [(a[0] + b[0] + c[0]) / 3.0, (a[1] + b[1] + c[1]) / 3.0, (a[2] + b[2] + c[2]) / 3.0];
        let d = sub(centre, ring.origin);
        let Some(away) = unit(sub(d, [ring.axis[0] * dot(d, ring.axis), ring.axis[1] * dot(d, ring.axis), ring.axis[2] * dot(d, ring.axis)])) else { continue };
        outward += dot(n, away);
        area += norm(n);
    }
    if area > 0.0 && outward.abs() >= 0.5 * area {
        return Ok(outward < 0.0);
    }
    let mid = along(ring.origin, ring.axis, ring.ends[0] + AXIS_POINT * (ring.ends[1] - ring.ends[0]));
    let class = view.body.classify_point(kernel::api::record::Vec3::new(mid[0], mid[1], mid[2])).map_err(|e| e.to_string())?;
    Ok(matches!(class, kernel::PointClass::Outside))
}

/// A ring of cylinder faces of one radius on one axis whose two ends are whole circles.
pub(crate) struct Ring {
    pub faces: Vec<usize>,
    /// The faces that close an end (a blind hole's bottom).
    pub bottom: Vec<usize>,
    pub radius: f64,
    pub origin: P3,
    pub axis: P3,
    /// The ends' positions along the axis from `origin`, in increasing order.
    pub ends: [f64; 2],
    pub closed: [bool; 2],
}

/// The rings of diameter at most `diameter`, in face order of their first face.
fn rings(view: &View, diameter: f64) -> Vec<Ring> {
    let n = view.body.face_count();
    let radius_of = |f: usize| match view.surface[f] {
        Some(kernel::FaceSurface::Cylinder { radius, .. }) => Some(radius),
        _ => None,
    };
    let mut seen = vec![false; n];
    let mut out = Vec::new();
    for start in 0..n {
        let Some(r) = radius_of(start) else { continue };
        if seen[start] || 2.0 * r > diameter * (1.0 + 1e-12) {
            continue;
        }
        // the ring: cylinder faces of the same radius on the same axis, joined by adjacency
        let mut ring = vec![start];
        seen[start] = true;
        let mut k = 0;
        while k < ring.len() {
            for g in kernel::face_neighbours(view.body, ring[k]) {
                if seen[g] || radius_of(g).is_none_or(|rg| (rg - r).abs() > view.eps()) {
                    continue;
                }
                if matches!(kernel::common_axis(&[(view.body, start), (view.body, g)]), Ok(kernel::CommonAxis::About { .. })) {
                    seen[g] = true;
                    ring.push(g);
                }
            }
            k += 1;
        }
        let Some(kernel::FaceSurface::Cylinder { origin, axis, .. }) = view.surface[start] else { continue };
        let (o, a) = (p3(origin), p3(axis.vec()));
        let ring_set: BTreeSet<usize> = ring.iter().copied().collect();
        // the circles at its ends, by their position along the axis: each end must close (2π)
        let mut ends: Vec<(f64, f64, Vec<usize>)> = Vec::new(); // (t, angle, edges)
        for &f in &ring {
            for e in view.face_edges(f) {
                let Some(c) = kernel::edge_circle(view.body, e) else { continue };
                if (c.radius - r).abs() > view.eps() || dot(p3(c.axis.vec()), a).abs() < 1.0 - 1e-9 {
                    continue;
                }
                let t = dot(sub(p3(c.center), o), a);
                match ends.iter_mut().find(|(s, _, _)| (s - t).abs() <= view.eps()) {
                    Some(end) => {
                        if !end.2.contains(&e) {
                            end.1 += c.angle;
                            end.2.push(e);
                        }
                    }
                    None => ends.push((t, c.angle, vec![e])),
                }
            }
        }
        ends.sort_by(|x, y| x.0.total_cmp(&y.0));
        if ends.len() != 2 || ends.iter().any(|(_, angle, _)| (angle - std::f64::consts::TAU).abs() > 1e-6) {
            continue;
        }
        // a bottom: a plane across the axis or a cone on it, every neighbour of which is in the ring
        let mut bottom = Vec::new();
        let mut closed = [false; 2];
        for (side, (_, _, edges)) in ends.iter().enumerate() {
            let across: BTreeSet<usize> = edges
                .iter()
                .flat_map(|&e| view.edges[e].0.iter().map(|&f| f as usize))
                .filter(|f| !ring_set.contains(f))
                .collect();
            let floors: Vec<usize> = across
                .iter()
                .copied()
                .filter(|&f| {
                    let shaped = match view.surface[f] {
                        Some(kernel::FaceSurface::Plane { normal, .. }) => dot(p3(normal.vec()), a).abs() >= 1.0 - 1e-9,
                        Some(kernel::FaceSurface::Cone { .. }) => {
                            matches!(kernel::common_axis(&[(view.body, start), (view.body, f)]), Ok(kernel::CommonAxis::About { .. }))
                        }
                        _ => false,
                    };
                    shaped && kernel::face_neighbours(view.body, f).iter().all(|g| ring_set.contains(g))
                })
                .collect();
            if !floors.is_empty() && floors.len() == across.len() {
                closed[side] = true;
                bottom.extend(floors);
            }
        }
        out.push(Ring { faces: ring, bottom, radius: r, origin: o, axis: a, ends: [ends[0].0, ends[1].0], closed });
    }
    out
}

// ---- fillets -------------------------------------------------------------------------------------

/// Blend faces: cylinders and tori of radius (minor radius) at most `radius`, each tangent along its
/// edges to exactly two faces that are not blends themselves, and turning less than half a circle
/// between them (a slot's half-round end, between two parallel walls, is not a fillet); with the
/// sphere and torus corners that join them. Blend faces that touch are one group: a fillet meeting
/// another goes with it, since the kernel removes such a chain whole and refuses one of its rounds
/// alone.
fn fillets(view: &View, radius: f64, taken: &[bool]) -> Vec<Group> {
    let n = view.body.face_count();
    let small = |f: usize| !taken[f] && view.blend_radius(f).is_some_and(|r| r <= radius * (1.0 + 1e-12));
    let tangent_to = |f: usize, g: usize| {
        let shared = view.shared(f, g);
        !shared.is_empty() && shared.iter().all(|&e| view.tangent[e])
    };
    let mut blend = vec![false; n];
    for f in 0..n {
        if !small(f) || matches!(view.surface[f], Some(kernel::FaceSurface::Sphere { .. })) {
            continue;
        }
        let supports: Vec<usize> =
            kernel::face_neighbours(view.body, f).into_iter().filter(|&g| tangent_to(f, g) && !small(g)).collect();
        if supports.len() == 2 && turns_less_than_half(view, f, &supports) {
            blend[f] = true;
        }
    }
    // spheres and small tori tangent to a blend on every edge they share with blends: corners
    for f in 0..n {
        if blend[f] || !small(f) {
            continue;
        }
        let nb = kernel::face_neighbours(view.body, f);
        let blends: Vec<usize> = nb.iter().copied().filter(|&g| blend[g]).collect();
        if !blends.is_empty() && blends.iter().all(|&g| tangent_to(f, g)) {
            blend[f] = true;
        }
    }
    let mut seen = vec![false; n];
    let mut out = Vec::new();
    for start in 0..n {
        if !blend[start] || seen[start] {
            continue;
        }
        let mut members = vec![start];
        seen[start] = true;
        let mut k = 0;
        while k < members.len() {
            for g in kernel::face_neighbours(view.body, members[k]) {
                if blend[g] && !seen[g] {
                    seen[g] = true;
                    members.push(g);
                }
            }
            k += 1;
        }
        members.sort_unstable();
        let size = members.iter().filter_map(|&f| view.blend_radius(f)).fold(0.0, f64::max);
        out.push(Group { kind: Kind::Fillet, size, faces: members });
    }
    out
}

/// Whether blend face `f` turns through less than half a circle between its two supports: the angle
/// about its axis between the points of the edges it shares with each.
fn turns_less_than_half(view: &View, f: usize, supports: &[usize]) -> bool {
    let (centre, axis): (P3, P3) = match view.surface[f] {
        Some(kernel::FaceSurface::Cylinder { origin, axis, .. }) => (p3(origin), p3(axis.vec())),
        // a torus turns about its tube's centre circle: measured at the edges' nearest ring points below
        Some(kernel::FaceSurface::Torus { center, axis, .. }) => (p3(center), p3(axis.vec())),
        _ => return false,
    };
    let radial = |p: P3, c: P3| {
        let d = sub(p, c);
        unit(sub(d, [axis[0] * dot(d, axis), axis[1] * dot(d, axis), axis[2] * dot(d, axis)]))
    };
    let mid = |g: usize| -> Option<P3> {
        let e = *view.shared(f, g).first()?;
        let pts = &view.edges[e].1;
        pts.get(pts.len() / 2).copied()
    };
    let (Some(p), Some(q)) = (mid(supports[0]), mid(supports[1])) else { return false };
    let (dp, dq) = match view.surface[f] {
        Some(kernel::FaceSurface::Torus { major, .. }) => {
            // the tube centre nearest each point, then the direction from it to the point
            let ring = |x: P3| radial(x, centre).map(|u| along(centre, u, major));
            let (Some(cp), Some(cq)) = (ring(p), ring(q)) else { return false };
            (unit(sub(p, cp)), unit(sub(q, cq)))
        }
        _ => (radial(p, centre), radial(q, centre)),
    };
    let (Some(dp), Some(dq)) = (dp, dq) else { return false };
    dot(dp, dq) > -1.0 + 1e-6
}

// ---- chamfers ------------------------------------------------------------------------------------

/// A planar face between two planar neighbours that are not parallel, whose two longest edges are
/// straight, each the only edge it shares with one of them, and not tangent, its outward normal leaning
/// toward both of theirs; its width (the largest distance between the two long edges) at most `width`
/// and less than their lengths.
fn chamfers(view: &View, width: f64, taken: &[bool]) -> Vec<Group> {
    let n = view.body.face_count();
    let mut out = Vec::new();
    for f in 0..n {
        if taken[f] || !matches!(view.surface[f], Some(kernel::FaceSurface::Plane { .. })) {
            continue;
        }
        let mut edges = view.face_edges(f);
        if edges.len() < 3 {
            continue;
        }
        edges.sort_by(|&x, &y| view.length(y).total_cmp(&view.length(x)).then(x.cmp(&y)));
        let (e1, e2) = (edges[0], edges[1]);
        let other = |e: usize| view.edges[e].0.iter().map(|&g| g as usize).find(|&g| g != f);
        let (Some(a), Some(b)) = (other(e1), other(e2)) else { continue };
        if a == b || view.tangent[e1] || view.tangent[e2] || view.shared(f, a).len() != 1 || view.shared(f, b).len() != 1 {
            continue;
        }
        let (Some(la), Some(lb)) = (straight(&view.edges[e1].1), straight(&view.edges[e2].1)) else { continue };
        // both neighbours planes that meet (a narrow step's floor and top are parallel, a flat on a
        // shaft lies between two strips of one cylinder: neither is a chamfer), the face turned
        // part of the way from each to the other (its outward normal leans toward both of theirs)
        let plane = |g: usize| matches!(view.surface[g], Some(kernel::FaceSurface::Plane { .. }));
        if !plane(a) || !plane(b) {
            continue;
        }
        let (Some(na), Some(nb), Some(nf)) = (view.outward(a), view.outward(b), view.outward(f)) else { continue };
        if dot(na, nb).abs() >= 1.0 - 1e-9 || dot(nf, na) <= 1e-9 || dot(nf, nb) <= 1e-9 {
            continue;
        }
        let w = width_between(la, lb);
        if w <= width * (1.0 + 1e-12) && w < view.length(e1).min(view.length(e2)) {
            out.push(Group { kind: Kind::Chamfer, size: w, faces: vec![f] });
        }
    }
    out
}

/// A straight polyline's ends, or `None` when a point is off the line through them.
fn straight(points: &[P3]) -> Option<(P3, P3)> {
    let (&p, &q) = (points.first()?, points.last()?);
    let d = unit(sub(q, p))?;
    let len = norm(sub(q, p));
    points
        .iter()
        .all(|&x| {
            let v = sub(x, p);
            norm(sub(v, [d[0] * dot(v, d), d[1] * dot(v, d), d[2] * dot(v, d)])) <= 1e-7 * len.max(1.0)
        })
        .then_some((p, q))
}

fn distance_to_line(x: P3, (p, q): (P3, P3)) -> f64 {
    let Some(d) = unit(sub(q, p)) else { return norm(sub(x, p)) };
    let v = sub(x, p);
    norm(sub(v, [d[0] * dot(v, d), d[1] * dot(v, d), d[2] * dot(v, d)]))
}

fn width_between(a: (P3, P3), b: (P3, P3)) -> f64 {
    [distance_to_line(a.0, b), distance_to_line(a.1, b), distance_to_line(b.0, a), distance_to_line(b.1, a)]
        .into_iter()
        .fold(0.0, f64::max)
}

// ---- removal ---------------------------------------------------------------------------------------

fn refuse(reason: &str, message: impl Into<String>, params: Value) -> Error {
    let mut params = params;
    params["reason"] = json!(reason);
    Error::coded("CAD_DEFEATURE", message).with_params(params)
}

/// What the removal leaves of the request's time limit for the rest of the request and its reply.
const AFTER_REMOVAL: std::time::Duration = std::time::Duration::from_secs(2);
/// The removal's time where the request records no limit (the STEP export's replay): the replay's 60 s
/// limit less `AFTER_REMOVAL`.
const UNLIMITED_BUDGET: std::time::Duration = std::time::Duration::from_secs(58);

/// When the server stops this request (its time limit from the request's start), once the replay has
/// read its document; unset outside a replay.
static DEADLINE: std::sync::OnceLock<std::time::Instant> = std::sync::OnceLock::new();

/// Record the request's time limit: `limit_s` seconds from `started`, the limit the server applies
/// (cad_document_v7.md section 10, [`crate::step::request_limit_s`]).
pub fn set_time_limit(started: std::time::Instant, limit_s: f64) {
    let _ = DEADLINE.set(started + std::time::Duration::from_secs_f64(limit_s.max(0.0)));
}

/// The removal's budget now: the request's time left less `AFTER_REMOVAL`, so that a removal that does
/// not finish is refused by name (`"complete": false`) rather than ending in a timeout.
fn removal_budget() -> std::time::Duration {
    budget_left(DEADLINE.get().map(|d| d.saturating_duration_since(std::time::Instant::now())))
}

/// The removal's budget with `left` of the request's time still to run (`None`: no limit known).
fn budget_left(left: Option<std::time::Duration>) -> std::time::Duration {
    match left {
        Some(left) => left.saturating_sub(AFTER_REMOVAL),
        None => UNLIMITED_BUDGET,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::time::Duration;

    #[test]
    fn the_removal_never_outlasts_the_request() {
        assert_eq!(budget_left(None), UNLIMITED_BUDGET);
        // a fresh 60 s replay: 58 s, what a request without a recorded limit gets
        assert_eq!(budget_left(Some(Duration::from_secs(60))), UNLIMITED_BUDGET);
        // an import that took 55 s of 60: 5 s left, 3 s for the removal, 2 s for the rest
        assert_eq!(budget_left(Some(Duration::from_secs(5))), Duration::from_secs(3));
        // past the margin or the limit: nothing tried, `"complete": false` at once
        assert_eq!(budget_left(Some(Duration::from_secs(1))), Duration::ZERO);
        assert_eq!(budget_left(Some(Duration::ZERO)), Duration::ZERO);
    }

    fn group(kind: Kind, size: f64, faces: &[usize]) -> Group {
        Group { kind, size, faces: faces.to_vec() }
    }

    #[test]
    fn a_group_is_within_the_sizes_of_its_own_kind() {
        let sizes = Sizes { holes: Some(4.0), fillets: Some(1.0), chamfers: None };
        assert!(within(&group(Kind::Hole, 4.0, &[1]), &sizes));
        assert!(!within(&group(Kind::Hole, 4.000001, &[1]), &sizes));
        assert!(within(&group(Kind::Fillet, 1.0, &[2]), &sizes));
        // a kind the defeature does not name is never taken
        assert!(!within(&group(Kind::Chamfer, 0.1, &[3]), &sizes));
    }

    #[test]
    fn a_round_found_alone_but_held_by_a_larger_survey_group_is_left_with_that_group() {
        // at the asked size: a 0.5 mm round (faces 7, 8) on a 3 mm round (face 9), and a 0.5 mm round elsewhere (12)
        let asked = [group(Kind::Fillet, 0.5, &[7, 8]), group(Kind::Fillet, 0.5, &[12])];
        // the survey: the small round goes with the larger one
        let all = [group(Kind::Hole, 2.0, &[1, 2]), group(Kind::Fillet, 3.0, &[7, 8, 9]), group(Kind::Fillet, 0.5, &[12])];
        // the second try removes the round elsewhere only
        let taken = [all[2].clone()];
        assert_eq!(left_behind(&asked, &taken, &all), vec![(0, Some(1))]);
        // everything taken: nothing left
        assert_eq!(left_behind(&asked, &[group(Kind::Fillet, 3.0, &[7, 8, 9]), all[2].clone()], &all), vec![]);
        // a group no survey group holds is left with none
        assert_eq!(left_behind(&[group(Kind::Fillet, 0.2, &[20])], &taken, &all), vec![(0, None)]);
    }

    /// U7's box (tests/simcase/data/cad_step/box_vertex_off.step) with its vertex where its edges meet.
    fn u7_box() -> Solid {
        let text = include_str!("../../tests/simcase/data/cad_step/box_vertex_off.step")
            .replace("#29=CARTESIAN_POINT('',(20.0005,10.0,5.0));", "#29=CARTESIAN_POINT('',(20.0,10.0,5.0));");
        let body = kernel::step_import(&text).expect("the box").bodies.remove(0).body;
        let sources = (0..body.face_count()).map(|f| vec![format!("import1/face/{f}")]).collect();
        Solid { body, sources }
    }

    #[test]
    fn a_kept_result_reads_back_as_it_was_and_a_damaged_one_not_at_all() {
        // entries are read from what the request keeps before it writes them (step::cache_get)
        let dir = std::env::temp_dir().join(format!("defeature-cache-test-{}", std::process::id()));
        let solid = u7_box();
        let reply = json!({"id": "defeature9", "groups": [], "params": {"tangent_deg": TANGENT_DEG, "axis_point": AXIS_POINT}});
        let key = "0".repeat(64);
        keep_in(&dir, &key, &solid, &reply);
        let (back, again) = cached_in(&dir, &key).expect("the entry kept");
        assert_eq!(again, reply);
        assert_eq!(back.sources, solid.sources);
        let bytes = |b: &kernel::Body| kernel::encode_native_body(b).expect("encoded");
        assert_eq!(bytes(&back.body), bytes(&solid.body));
        // another state's key reads nothing
        assert!(cached_in(&dir, &"1".repeat(64)).is_none());
        // one byte changed anywhere after the checksum: the entry is not used
        let name = entry_name(&key);
        let mut damaged = crate::step::cache_get(&dir, &name).expect("the entry");
        let at = damaged.len() - 10;
        damaged[at] ^= 1;
        crate::step::cache_put(&dir, &name, damaged);
        assert!(cached_in(&dir, &key).is_none());
        // an entry that names another key is not used either
        keep_in(&dir, &key, &solid, &reply);
        let moved = crate::step::cache_get(&dir, &name).expect("the entry");
        crate::step::cache_put(&dir, &entry_name(&"2".repeat(64)), moved);
        assert!(cached_in(&dir, &"2".repeat(64)).is_none());
    }
}

/// When the kernel refuses all the groups in one face deletion, they go by halving, on the body as it is
/// after each deletion, in face order: the groups in one deletion, halved where the kernel refuses,
/// down to the groups it refuses alone. So the groups removed and the groups named follow from the body
/// and the sizes alone; time decides only whether the removal finishes (a result, or a refusal naming
/// every group that fails) or not (a refusal with `"complete": false`). On the NIST MBE PMI parts at
/// 5 mm, halving removes as many groups as one deletion per group (109 of 129) in 51 s against 86 s,
/// at most 17.6 s on one part; batches of groups apart from one another took 73 s.
/// A removal under way: the body as it is, where each face of the target is in it, what went and what
/// the kernel refused.
pub(crate) struct Run<'a> {
    groups: &'a [Group],
    pub solid: Solid,
    now: Vec<Option<usize>>,
    pub removed: Vec<usize>,
    pub failed: Vec<(usize, String)>,
    pub calls: usize,
    started: std::time::Instant,
    budget: std::time::Duration,
    pub out_of_time: bool,
    /// When the time ran out: the groups to remove that were neither removed nor found failing.
    pub undecided: Vec<usize>,
    /// Kernel calls after which the removal stops as if its time had run out
    /// (`OPENPHYSICS_CAD_DEFEATURE_TEST_CALLS`: for tests only, so a stop at the time budget can be
    /// tested without a clock; not part of the contract; unset: none).
    calls_limit: Option<usize>,
}

fn no_history() -> Error {
    Error::coded("CAD_WORKER", "The CAD kernel's history does not carry a defeature group's faces.").with_params(json!({"reason": "history"}))
}

impl Run<'_> {
    fn timed_out(&mut self) -> bool {
        if !self.out_of_time && (self.started.elapsed() > self.budget || self.calls_limit.is_some_and(|n| self.calls >= n)) {
            self.out_of_time = true;
        }
        self.out_of_time
    }

    /// Delete the groups `set` from the body as it is: `None` when they went (the body one piece and
    /// valid, the faces carried by the kernel's history), else the reason.
    fn attempt(&mut self, set: &[usize]) -> Result<Option<String>, Error> {
        let faces: Vec<usize> = set
            .iter()
            .flat_map(|&i| self.groups[i].faces.iter().map(|&f| self.now[f]))
            .collect::<Option<Vec<usize>>>()
            .ok_or_else(no_history)?;
        self.calls += 1;
        let made = match kernel::delete_faces(&self.solid.body, &faces) {
            Ok(made) => made,
            Err(e) => return Ok(Some(e.to_string())),
        };
        let pieces = made.material_region_count();
        if pieces != 1 {
            return Ok(Some(format!("the result falls into {pieces} pieces")));
        }
        let invalid = made.validity();
        if !invalid.is_empty() {
            return Ok(Some(format!("the result is not valid: {}", invalid.join("; "))));
        }
        // each face of the body before this deletion, where it is after it
        let history = made.history().ok_or_else(no_history)?;
        let mut moved: std::collections::HashMap<usize, Vec<usize>> = std::collections::HashMap::new();
        for (j, face) in history.faces.iter().enumerate() {
            for origin in &face.origins {
                if let kernel::history::FaceOrigin::Face { operand: 0, face: old } = *origin {
                    moved.entry(old).or_default().push(j);
                }
            }
        }
        for slot in self.now.iter_mut() {
            *slot = slot.and_then(|old| match moved.get(&old).map(Vec::as_slice) {
                Some([one]) => Some(*one),
                _ => None,
            });
        }
        self.solid = faces::modified(&self.solid, made, &|_| None)?;
        self.removed.extend_from_slice(set);
        Ok(None)
    }

    /// `set` in one deletion, or, where the kernel refuses, each half in turn, down to single groups.
    fn halving(&mut self, set: &[usize]) -> Result<(), Error> {
        if set.is_empty() || self.timed_out() {
            return Ok(());
        }
        match self.attempt(set)? {
            None => Ok(()),
            Some(reason) if set.len() == 1 => {
                self.failed.push((set[0], reason));
                Ok(())
            }
            Some(_) => self.halves(set),
        }
    }

    fn halves(&mut self, set: &[usize]) -> Result<(), Error> {
        let half = set.len() / 2;
        self.halving(&set[..half])?;
        self.halving(&set[half..])
    }
}

/// The groups `todo` of `target` removed by halving within `budget`, after the kernel refused them all
/// in one deletion.
pub(crate) fn run_plan<'a>(target: &Solid, groups: &'a [Group], todo: &[usize], budget: std::time::Duration) -> Result<Run<'a>, Error> {
    let mut run = Run {
        groups,
        solid: target.clone(),
        now: (0..target.body.face_count()).map(Some).collect(),
        removed: Vec::new(),
        failed: Vec::new(),
        calls: 0,
        started: std::time::Instant::now(),
        budget,
        out_of_time: false,
        undecided: Vec::new(),
        calls_limit: std::env::var("OPENPHYSICS_CAD_DEFEATURE_TEST_CALLS").ok().and_then(|n| n.parse().ok()),
    };
    if todo.len() > 1 {
        // the whole set was refused already: its halves first
        run.halves(todo)?;
    } else {
        // a single group the kernel refused: tried again for its reason
        run.halving(todo)?;
    }
    run.failed.sort_by_key(|(i, _)| *i);
    if run.out_of_time {
        run.undecided = todo.iter().copied().filter(|g| !run.removed.contains(g) && !run.failed.iter().any(|(f, _)| f == g)).collect();
    }
    Ok(run)
}

/// Remove the groups of `target` that `keep` does not hold: all in one kernel face deletion (on a plate
/// of 100 holes it takes 3 ms, where one deletion per group takes 29 s, each costing in proportion to
/// the body), or where the kernel refuses that, by halving on the body as it is after each deletion.
/// `name` writes a face of `target` (a reference or tag) for the reply. The reply's `groups` lists every
/// group found. Refusals: `too_many`; `kernel` with every group the kernel cannot remove (`failed`:
/// refused, or leaving the body in pieces or not valid) and whether every group was tried within the
/// request's time (`complete`); and `CAD_WORKER` `history` when the kernel gives no exact history.
pub fn remove(target: &Solid, groups: &[Group], keep: &dyn Fn(usize) -> bool, name: &dyn Fn(usize) -> Value) -> Result<(Solid, Value), Error> {
    let kept: Vec<bool> = groups.iter().map(|g| g.faces.iter().any(|&f| keep(f))).collect();
    let count: usize = groups.iter().zip(&kept).filter(|(_, k)| !**k).map(|(g, _)| g.faces.len()).sum();
    if count > MAX_FACES {
        return Err(refuse(
            "too_many",
            format!("The defeature would remove {count} faces, more than the {MAX_FACES} one defeature removes."),
            json!({"count": count, "limit": MAX_FACES}),
        ));
    }
    let names = |g: &Group| g.faces.iter().map(|&f| name(f)).collect::<Vec<_>>();
    let listed: Vec<Value> = groups
        .iter()
        .zip(&kept)
        .enumerate()
        .map(|(i, (g, k))| json!({"group": i, "kind": g.kind.name(), "size_mm": g.size, "faces": names(g), "kept": k}))
        .collect();
    let params = json!({"tangent_deg": TANGENT_DEG, "axis_point": AXIS_POINT});
    let todo: Vec<usize> = kept.iter().enumerate().filter(|(_, k)| !**k).map(|(i, _)| i).collect();
    if todo.is_empty() {
        return Ok((target.clone(), json!({"groups": listed, "params": params})));
    }
    let first = match kernel::delete_faces(&target.body, &faces_of(groups, &todo)) {
        Ok(made) if made.material_region_count() == 1 && made.validity().is_empty() => {
            let solid = faces::modified(target, made, &|_| None)?;
            return Ok((solid, json!({"groups": listed, "params": params})));
        }
        Ok(made) if made.material_region_count() != 1 => format!("the result falls into {} pieces", made.material_region_count()),
        Ok(made) => format!("the result is not valid: {}", made.validity().join("; ")),
        Err(e) => e.to_string(),
    };
    let run = run_plan(target, groups, &todo, removal_budget())?;
    if run.failed.is_empty() && !run.out_of_time {
        return Ok((run.solid, json!({"groups": listed, "params": params})));
    }
    let complete = !run.out_of_time;
    let failed: Vec<Value> = run
        .failed
        .iter()
        .map(|(i, message)| {
            let g = &groups[*i];
            json!({"group": i, "kind": g.kind.name(), "size_mm": g.size, "faces": names(g), "message": message})
        })
        .collect();
    let n = failed.len();
    if complete {
        return Err(refuse(
            "kernel",
            format!("The CAD kernel cannot remove {n} of the defeature's groups: {first}"),
            json!({"message": first, "failed": failed, "complete": true}),
        ));
    }
    // Out of time: the groups found failing so far, and those the removal had not decided (neither
    // removed nor found failing). Keeping both lets the groups that went go again.
    let undecided: Vec<Value> = run
        .undecided
        .iter()
        .map(|&i| {
            let g = &groups[i];
            json!({"group": i, "kind": g.kind.name(), "size_mm": g.size, "faces": names(g)})
        })
        .collect();
    let m = undecided.len();
    let found = match (n, m) {
        (0, _) => format!("The CAD kernel cannot remove the defeature's groups together, and the time ran out with {m} of them undecided"),
        (_, 0) => format!("The CAD kernel cannot remove {n} of the defeature's groups found before the time ran out"),
        _ => format!("The CAD kernel cannot remove {n} of the defeature's groups found before the time ran out, and {m} more are undecided"),
    };
    Err(refuse(
        "kernel",
        format!("{found}: {first}"),
        json!({"message": first, "failed": failed, "complete": false, "undecided": undecided}),
    ))
}

/// The removal again after the kernel refused the groups found at the asked sizes (`refusal`, a complete
/// `kernel` refusal of [`remove`]): with the survey's groups (each size the box diagonal) of the asked kinds whose
/// size is at most the asked size. A small round on a larger one, which the kernel removes only with it, is then
/// not tried alone. `None`, and the first refusal stands, when there is no such group, when they are the groups
/// already tried, or when the kernel refuses these too or the time runs out. A result numbers its groups by their
/// rows in the survey and says what it left (`regrouped`): each group found at the asked sizes that it did not
/// remove, with the survey group (and row) that holds it.
pub fn regrouped(
    target: &Solid,
    asked: &[Group],
    sizes: &Sizes,
    diagonal: f64,
    refusal: &Error,
    keep: &dyn Fn(usize) -> bool,
    name: &dyn Fn(usize) -> Value,
) -> Option<(Solid, Value)> {
    let all = find_all(&target.body, diagonal).ok()?;
    // the survey's row of each group tried: the reply numbers them as the survey does
    let rows: Vec<usize> = (0..all.len()).filter(|&i| within(&all[i], sizes)).collect();
    let groups: Vec<Group> = rows.iter().map(|&i| all[i].clone()).collect();
    let same = groups.len() == asked.len() && groups.iter().zip(asked).all(|(a, b)| a.faces == b.faces);
    if groups.is_empty() || same {
        return None;
    }
    let (solid, mut reply) = remove(target, &groups, keep, name).ok()?;
    for (entry, &row) in reply["groups"].as_array_mut()?.iter_mut().zip(&rows) {
        entry["group"] = json!(row);
    }
    let names = |g: &Group| g.faces.iter().map(|&f| name(f)).collect::<Vec<_>>();
    let left: Vec<Value> = left_behind(asked, &groups, &all)
        .into_iter()
        .map(|(i, holder)| {
            let g = &asked[i];
            let with = holder.map(|h| json!({"group": h, "kind": all[h].kind.name(), "size_mm": all[h].size, "faces": names(&all[h])}));
            json!({"kind": g.kind.name(), "size_mm": g.size, "faces": names(g), "with": with})
        })
        .collect();
    let message = refusal.params.as_ref().and_then(|p| p.get("message")).cloned().unwrap_or(Value::Null);
    reply["regrouped"] = json!({"left": left, "refused": message});
    Some((solid, reply))
}

/// The survey of `body` (named `id`), section 5.2 "The sizes a body has": the groups `find` gives with each
/// size `diagonal` (the body's box diagonal, the largest a `defeature` takes), and per kind found their count,
/// smallest and largest size. Nothing is removed. The search runs whole: `complete` is always true.
pub fn survey(id: &str, body: &kernel::Body, name: &dyn Fn(usize) -> Value) -> Result<Value, Error> {
    let measured = kernel::measure(body).map_err(|e| Error::coded("CAD_WORKER", e.to_string()))?;
    let (lo, hi) = (measured.bbox.min, measured.bbox.max);
    let diagonal = ((hi.x - lo.x).powi(2) + (hi.y - lo.y).powi(2) + (hi.z - lo.z).powi(2)).sqrt();
    let sizes = Sizes { holes: Some(diagonal), fillets: Some(diagonal), chamfers: Some(diagonal) };
    let groups = find(body, &sizes).map_err(|message| refuse("kernel", format!("The CAD kernel cannot classify the body's faces: {message}"), json!({"message": message})))?;
    let listed: Vec<Value> = groups
        .iter()
        .enumerate()
        .map(|(i, g)| json!({"group": i, "kind": g.kind.name(), "size_mm": g.size, "faces": g.faces.iter().map(|&f| name(f)).collect::<Vec<_>>()}))
        .collect();
    let mut kinds = serde_json::Map::new();
    for kind in [Kind::Hole, Kind::Fillet, Kind::Chamfer] {
        let sizes: Vec<f64> = groups.iter().filter(|g| g.kind == kind).map(|g| g.size).collect();
        if let (Some(lo), Some(hi)) = (sizes.iter().copied().reduce(f64::min), sizes.iter().copied().reduce(f64::max)) {
            kinds.insert(kind.name().into(), json!({"count": sizes.len(), "smallest_mm": lo, "largest_mm": hi}));
        }
    }
    Ok(json!({"body": id, "groups": listed, "kinds": kinds, "complete": true,
        "params": {"tangent_deg": TANGENT_DEG, "axis_point": AXIS_POINT}}))
}

/// The faces of the groups `set`.
fn faces_of(groups: &[Group], set: &[usize]) -> Vec<usize> {
    set.iter().flat_map(|&i| groups[i].faces.iter().copied()).collect()
}

// ---- result cache ----------------------------------------------------------------------------------

/// What an entry of the defeature's result cache starts with; the SHA-256 of the rest follows.
const ENTRY_MAGIC: &[u8] = b"openphysics-defeature-1\n";

fn entry_name(key: &str) -> String {
    format!("defeature-{key}.bin")
}

/// The result a defeature gave before in the state `key` (the document up to it, with the worker
/// that ran it: `document::read_keyed`): its body, the sources of its faces and its reply, from the
/// cache directory (`step::cache`). `None` without a cache, without an entry, or for an entry that
/// does not check out (its checksum, its form, a body the kernel does not read back): the defeature
/// then runs.
pub fn cached(key: &str) -> Option<(Solid, Value)> {
    cached_in(&crate::step::cache()?, key)
}

fn cached_in(dir: &std::path::Path, key: &str) -> Option<(Solid, Value)> {
    let bytes = crate::step::cache_get(dir, &entry_name(key))?;
    let rest = bytes.strip_prefix(ENTRY_MAGIC)?;
    let (sum, payload) = (rest.get(..64)?, rest.get(64..)?);
    if std::str::from_utf8(sum).ok()? != crate::step::sha256_hex(payload) {
        return None;
    }
    let len = usize::try_from(u64::from_le_bytes(payload.get(..8)?.try_into().ok()?)).ok()?;
    let head: Value = serde_json::from_slice(payload.get(8..8usize.checked_add(len)?)?).ok()?;
    let body = kernel::decode_native_body(payload.get(8 + len..)?).ok()?;
    let sources: Vec<Vec<String>> = serde_json::from_value(head.get("sources")?.clone()).ok()?;
    if head.get("key")?.as_str()? != key || sources.len() != body.face_count() {
        return None;
    }
    Some((Solid { body, sources }, head.get("reply")?.clone()))
}

/// Keep what a defeature gave in the state `key` ([`cached`]): written with the rest of the
/// request's cache at its end, within its budget (`step::commit_cache`).
pub fn keep(key: &str, solid: &Solid, reply: &Value) {
    if let Some(dir) = crate::step::cache() {
        keep_in(&dir, key, solid, reply);
    }
}

fn keep_in(dir: &std::path::Path, key: &str, solid: &Solid, reply: &Value) {
    let Ok(body) = kernel::encode_native_body(&solid.body) else { return };
    let Ok(head) = serde_json::to_vec(&json!({"key": key, "sources": solid.sources, "reply": reply})) else { return };
    let mut payload = (head.len() as u64).to_le_bytes().to_vec();
    payload.extend_from_slice(&head);
    payload.extend_from_slice(&body);
    let mut entry = ENTRY_MAGIC.to_vec();
    entry.extend_from_slice(crate::step::sha256_hex(&payload).as_bytes());
    entry.extend_from_slice(&payload);
    crate::step::cache_put(dir, &entry_name(key), entry);
}
