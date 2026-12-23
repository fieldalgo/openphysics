// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! `repair`'s exact path (contract version 16 section 5.1; track F): a gap closed by rebuilding the edges
//! on both sides exactly, the faces beside it extended on their own surfaces until they meet, instead of
//! sewing across the gap with an edge tolerance as wide as the gap.
//!
//! Each free edge (an edge one face uses) is paired with the face whose free edges come nearest, at most
//! `gap_mm` away. A free edge that does not lie on its partner's surface is extended up to it. Two shapes
//! are covered: (A) several faces reach one face (a lid lifted or tilted off its walls): that face is
//! taken out, the others' free edges extended up to its surface, and the face stitched back; (B) one face
//! reaches several (a lid inset in its own plane): that face alone is extended until it runs into the
//! rest. The partners must be planes or cylinders. Every result must close, pass the kernel's whole check
//! with nothing excused, enclose volume and draw every face; the faces keep their sources through the
//! kernel's histories. Anything else is `None`, and the repair takes its other path.
use crate::faces::Solid;
use solidcraft_kernel as kernel;
use solidcraft_kernel::api::record::Vec3;
use solidcraft_kernel::history::{Change, FaceOrigin};
use std::collections::{BTreeMap, BTreeSet};

/// A free edge lies on its partner's surface within this distance (mm).
const ON_SURFACE: f64 = 1e-9;

/// What the exact path did, for the reply.
pub struct Extended {
    /// The closed body.
    pub body: kernel::Body,
    /// For each face of `body`, the face of the imported body it is.
    pub kept: Vec<usize>,
    /// Free edges paired, and the widest distance between a pair (mm).
    pub pairs: usize,
    pub largest_gap: f64,
    /// The largest tolerance of an edge or vertex of the result (mm).
    pub largest_tolerance: f64,
}

fn sub(a: Vec3, b: Vec3) -> Vec3 {
    Vec3::new(a.x - b.x, a.y - b.y, a.z - b.z)
}
fn dot(a: Vec3, b: Vec3) -> f64 {
    a.x * b.x + a.y * b.y + a.z * b.z
}
fn len(a: Vec3) -> f64 {
    dot(a, a).sqrt()
}
fn seg_dist(p: Vec3, a: Vec3, b: Vec3) -> f64 {
    let ab = sub(b, a);
    let t = (dot(sub(p, a), ab) / dot(ab, ab).max(1e-300)).clamp(0.0, 1.0);
    len(sub(p, Vec3::new(a.x + ab.x * t, a.y + ab.y * t, a.z + ab.z * t)))
}
/// A point inside the polyline (the middle of its middle segment), never a corner another edge shares.
fn middle(pts: &[Vec3]) -> Vec3 {
    if pts.len() < 2 {
        return pts[0];
    }
    let m = (pts.len() - 1) / 2;
    Vec3::new((pts[m].x + pts[m + 1].x) / 2., (pts[m].y + pts[m + 1].y) / 2., (pts[m].z + pts[m + 1].z) / 2.)
}

/// Distance from `p` to the unbounded surface of face `f`; `None` unless it is a plane or a cylinder.
fn to_surface(b: &kernel::Body, f: usize, p: Vec3) -> Option<f64> {
    use kernel::{FaceSurface as S, FaceSurfaceKind as K};
    match kernel::face_surface_kind(b, f) {
        K::Analytic(S::Plane { normal, point }) => Some(dot(sub(p, point), normal.vec()).abs()),
        K::Analytic(S::Cylinder { origin, axis, radius }) => {
            let a = axis.vec();
            let w = sub(p, origin);
            let along = dot(w, a);
            Some((len(Vec3::new(w.x - a.x * along, w.y - a.y * along, w.z - a.z * along)) - radius).abs())
        }
        _ => None,
    }
}

/// The face of operand `operand` that face `f` of a body is, by its history (one origin, not generated).
fn origin(b: &kernel::Body, f: usize, operand: usize) -> Option<usize> {
    let h = b.history()?;
    let face = h.faces.get(f)?;
    match (face.change, &face.origins[..]) {
        (Change::Generated, _) => None,
        (_, [FaceOrigin::Face { operand: o, face }]) if *o == operand => Some(*face),
        _ => None,
    }
}

/// The faces of `part` as faces of the imported body: through the part's own history (one operand), then
/// `chain`, the map of that operand's faces to the imported body's.
fn through(part: &kernel::Body, chain: &dyn Fn(usize) -> Option<usize>) -> Option<Vec<usize>> {
    (0..part.face_count()).map(|f| origin(part, f, 0).and_then(chain)).collect()
}

/// `body`'s gaps closed by the exact path, or `None` when it does not apply or its result fails a check.
pub fn extended(target: &Solid, gap_mm: f64, check: &dyn Fn(&kernel::Body) -> bool) -> Option<Extended> {
    let b = &target.body;
    if b.is_mesh() {
        return None;
    }
    let mesh = b.mesh(&kernel::MeshTolerance::chord(0.01)).ok()?;
    let record = b.record();
    // free edges, the display mesh's samples along them: (edge, face, samples)
    let mut free: Vec<(usize, usize, Vec<Vec3>)> = Vec::new();
    for e in 0..mesh.edges.len() {
        // one use in the record (a seam, used twice by one face, is not free)
        if record.edges.get(e).is_some_and(|x| x.uses.len() == 1)
            && let Some([f]) = mesh.edge_faces.get(e).map(|v| v.as_slice())
        {
            let pts = mesh.edges[e].clone();
            if pts.is_empty() {
                return None;
            }
            free.push((e, *f as usize, pts));
        }
    }
    if free.is_empty() {
        return None;
    }
    // each free edge's partner face, and whether the edge must be extended to it
    let mut largest_gap: f64 = 0.0;
    let mut extending: BTreeSet<usize> = BTreeSet::new();
    let mut targets: BTreeSet<usize> = BTreeSet::new();
    let mut points: Vec<Vec3> = Vec::new();
    let mut moved: Vec<(usize, usize)> = Vec::new();
    for (i, (_, f, pts)) in free.iter().enumerate() {
        let mid = middle(pts);
        let mut best: Option<(f64, usize)> = None;
        for (j, (_, g, other)) in free.iter().enumerate() {
            if j == i || g == f {
                continue;
            }
            let d = other.windows(2).map(|w| seg_dist(mid, w[0], w[1])).fold(f64::INFINITY, f64::min);
            if best.is_none_or(|(bd, _)| d < bd) {
                best = Some((d, *g));
            }
        }
        let (d, g) = best?;
        if !(d <= gap_mm) {
            return None;
        }
        largest_gap = largest_gap.max(d);
        let off = pts.iter().map(|p| to_surface(b, g, *p)).collect::<Option<Vec<f64>>>()?.into_iter().fold(0.0, f64::max);
        if off > ON_SURFACE {
            extending.insert(*f);
            targets.insert(g);
            points.push(mid);
            moved.push((*f, g));
        }
    }
    if targets.is_empty() {
        return None;
    }
    let all: Vec<usize> = (0..b.face_count()).collect();
    let only = |keep: &[usize]| {
        let drop: Vec<usize> = all.iter().copied().filter(|f| !keep.contains(f)).collect();
        kernel::remove_faces(b, &drop).ok()
    };
    // (A) several faces reach one face; (B) one face reaches the others
    let (parts, maps): (Vec<kernel::Body>, Vec<Vec<usize>>) = if extending.len() == 1 {
        let f = *extending.iter().next()?;
        let rest = kernel::remove_faces(b, &[f]).ok()?;
        let alone = only(&[f])?;
        let opts = kernel::ExtendOptions { mode: kernel::ExtendMode::Natural, limit: kernel::ExtendLimit::UpToBody(&rest), neighbours: true, angle: 0.0 };
        let ext = kernel::extend_surface(&alone, &points, &opts).ok()?;
        let ext_map = through(&ext, &|k| origin(&alone, k, 0))?;
        let rest_map = through(&rest, &Some)?;
        (vec![ext, rest], vec![ext_map, rest_map])
    } else if targets.len() == 1 {
        let g = *targets.iter().next()?;
        let tool = kernel::SplitTool::Face { body: b, face: g };
        let opts = kernel::ExtendOptions { mode: kernel::ExtendMode::Natural, limit: kernel::ExtendLimit::UpTo(&tool), neighbours: true, angle: 0.0 };
        let rest = kernel::remove_faces(b, &[g]).ok()?;
        let ext = kernel::extend_surface(&rest, &points, &opts).ok()?;
        let lid = only(&[g])?;
        let ext_map = through(&ext, &|k| origin(&rest, k, 0))?;
        let lid_map = through(&lid, &Some)?;
        (vec![ext, lid], vec![ext_map, lid_map])
    } else {
        return None;
    };
    let refs: Vec<&kernel::Body> = parts.iter().collect();
    let tol = b.tolerance() * 2.0;
    let sewn = kernel::stitch(&refs, tol).ok()?;
    if sewn.open_edge_count().ok()? != 0 || sewn.face_count() != b.face_count() {
        return None;
    }
    // the faces as the imported body's, through the stitch's history over the parts
    let h = sewn.history()?;
    if h.operands != parts.len() || h.faces.len() != sewn.face_count() {
        return None;
    }
    let mut kept = Vec::with_capacity(sewn.face_count());
    for fh in &h.faces {
        let [FaceOrigin::Face { operand, face }] = fh.origins[..] else { return None };
        if fh.change == Change::Generated {
            return None;
        }
        kept.push(*maps.get(operand)?.get(face)?);
    }
    // one face of the result per imported face
    let mut seen = BTreeMap::new();
    for &k in &kept {
        if seen.insert(k, ()).is_some() {
            return None;
        }
    }
    // every extended face now meets the face it was extended toward: an extension that ran into another
    // face first leaves that pair apart
    let sewn_mesh = sewn.mesh(&kernel::MeshTolerance::chord(0.01)).ok()?;
    let met: BTreeSet<(usize, usize)> = sewn_mesh
        .edge_faces
        .iter()
        .filter_map(|fs| match fs[..] {
            [x, y] => Some((kept[x as usize].min(kept[y as usize]), kept[x as usize].max(kept[y as usize]))),
            _ => None,
        })
        .collect();
    if moved.iter().any(|&(f, g)| !met.contains(&(f.min(g), f.max(g)))) {
        return None;
    }
    if !check(&sewn) {
        return None;
    }
    let r = sewn.record();
    let largest_tolerance = r.edges.iter().map(|e| e.tolerance).chain(r.vertices.iter().map(|v| v.tolerance)).fold(r.tolerance, f64::max);
    Some(Extended { body: sewn, kept, pairs: free.len() / 2, largest_gap, largest_tolerance })
}
