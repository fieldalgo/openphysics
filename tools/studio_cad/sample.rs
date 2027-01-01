// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! PLC version 2 (CAD document version 6, section 8): every body's boundary as facets, with curved
//! edges and faces sampled on their exact geometry.
//!
//! Each body is first imprinted with every body it touches, so that its faces are cut at each
//! contact outline. The kernel's tessellation of the cut body gives the first samples: edge
//! polylines whose points lie on the exact edges, and, on each face that is not planar, triangles
//! whose vertices lie on the exact surface and whose boundary runs along those polylines. The
//! samples are then refined. A segment of a curved edge, or a side of a triangle of a curved face,
//! that is longer than the size at its midpoint, or whose chord deviates more than the curve
//! tolerance, is split at its midpoint projected onto the exact edge or surface; every polyline and
//! triangle that uses it is split with it, so the faces that share an edge keep the same samples.
//! Edges of different bodies that coincide are given each other's samples, so they are one sampled
//! edge. A planar face becomes one facet with all its loops; a curved face its triangles, locked.
use super::{Error, Meeting, Pool, dot, tag};
use kernel::api::record::Vec3;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use solidcraft_kernel as kernel;
use std::collections::{HashMap, HashSet};

#[path = "lattice.rs"]
mod lattice;

/// Most surface triangles (all faces of all bodies together) before sampling is refused as `triangles`
/// ([`too_many_triangles`]): on a thick body a closed boundary of this many triangles already bounds about as many
/// tetrahedra as Studio's element limit allows. A thin plate has about 1.5 tetrahedra a triangle (about 450,000 here),
/// so thin plates that would fit the element limit can be refused here first (cad_document_v16.md section 21.1).
pub const MAX_TRIANGLES: usize = 300_000;

/// On a contact area, the least shape quality (4√3 · area / sum of squared sides, 1 for an
/// equilateral triangle) of the triangles a flat quad is replaced with; a thinner quad is kept.
const MIN_CONTACT_FAN_QUALITY: f64 = 0.5;

/// The share of the size within which the kernel's points inside a face are taken for one (`build_with`'s seeding):
/// a thousandth, set before it was measured; the kernel's chords are a quarter of the size or the curve tolerance.
const CLUSTER_SHARE: f64 = 1e-3;

/// The share of the size under which a flat quad is not split about its centre ([`Sampler::unflatten`]): a thousandth,
/// set before it was measured.
const UNFLATTEN_FLOOR: f64 = 1e-3;

/// The run's sizes (contract section 8): `h` and the curve tolerance.
#[derive(Clone, Copy, Debug)]
pub struct Sizing {
    pub h: f64,
    pub tolerance: Option<f64>,
    /// Give each locked facet edge's point on the exact geometry (`edge_points`, section 17.2).
    pub edge_points: bool,
    /// Give each contact facet's pair of faces (`facet_pairs`, section 18.2.1).
    pub contact_pairs: bool,
}

impl Sizing {
}

fn len(a: Vec3) -> f64 {
    dot(a, a).sqrt()
}
/// A wall thinner than the size over this is thin (version 9 section 7; cad_mesh.THIN_SIZE: the
/// mesher's cells in such a wall are about this many times its thickness).
const THIN_SIZE: f64 = 1.26;
/// A wall is thin only when it is also thinner than this fraction of the spacing of its faces'
/// boundary samples (the median segment of their outlines): a face whose outline is already
/// sampled about as finely as twice its wall's thickness (curved edges at the curve tolerance on a
/// part much larger than the wall) is meshed by the mesher as it is, since locked triangles at the
/// size would meet those samples at angles of a few degrees.
const THIN_SPACING: f64 = 0.5;
/// A thin wall's planar faces are laid at half the size, not the size, where this many times its thickness is less
/// than half the size (version 9 section 7, stage 12): at the size, a wall of thickness t gets tetrahedra about h/t
/// times as wide as they are thick (NIST CTC-03 at h 29.745 mm, its 1 to 3 mm plates: 7,374 of 122,906 tetrahedra
/// with a mean ratio under 0.05). Half the size is where the floor max(4 t, h/2) measured on the thin-wall study
/// starts to hold; between h/8 and h/4 that floor laid the case K3 (t 0.2 mm at h 1) at 0.8 mm, over its bound.
const THIN_FLOOR_THICKNESSES: f64 = 4.;
/// The step of such a wall is the size over this: a very thin wall is not laid as fine as its thickness (a 0.1 mm
/// plate 200 by 100 mm at h 11.18: 4,799 tetrahedra, 1.9 times those at the size).
const THIN_FLOOR_SHARE: f64 = 2.;
/// A wall whose four thicknesses are within this share of half the size (h = 8 t, as 0.1 mm at 0.8 mm) is laid at the
/// size as before, whichever way the rounding of its measured gap falls: moved or turned, the same part meshes alike.
/// The share the thin-wall gap is already measured to (`gap > 1e-9 * reach`).
const THIN_FLOOR_TIE: f64 = 1e-9;

/// The median length of the segments of `rings` (closed loops of points), infinite without one.
fn median_segment(rings: &[Vec<Vec3>]) -> f64 {
    let mut lengths: Vec<f64> = rings
        .iter()
        .flat_map(|r| (0..r.len()).map(move |i| len(r[(i + 1) % r.len()] - r[i])))
        .filter(|l| *l > 0.)
        .collect();
    if lengths.is_empty() {
        return f64::INFINITY;
    }
    lengths.sort_by(f64::total_cmp);
    lengths[lengths.len() / 2]
}

fn unit(a: Vec3) -> Option<Vec3> {
    let l = len(a);
    (l > 0. && l.is_finite()).then(|| a / l)
}
fn cross(a: Vec3, b: Vec3) -> Vec3 {
    Vec3::new(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)
}
fn mid(a: Vec3, b: Vec3) -> Vec3 {
    (a + b) * 0.5
}

/// The exact surface of a curved face, to project points onto and read normals from.
#[derive(Clone, Copy, Debug)]
enum Surf {
    Cylinder { origin: Vec3, axis: Vec3, radius: f64 },
    Cone { apex: Vec3, axis: Vec3, half_angle: f64 },
    Sphere { center: Vec3, radius: f64 },
    Torus { center: Vec3, axis: Vec3, major: f64, minor: f64 },
    /// Any other surface: the kernel's closest point on face `face` of cut body `body`.
    Other { body: usize, face: usize },
    /// A planar face that is sampled into locked triangles (version 7 section 8: its points are
    /// not exactly coplanar on the doubles); `normal` is the plane's unit normal.
    Plane { point: Vec3, normal: Vec3 },
}

impl Surf {
    fn of(cut: &kernel::Body, body: usize, face: usize) -> Option<Surf> {
        use kernel::{FaceSurface as S, FaceSurfaceKind as K};
        Some(match kernel::face_surface_kind(cut, face) {
            K::Analytic(S::Plane { .. }) => return None,
            K::Analytic(S::Cylinder { origin, axis, radius }) => Surf::Cylinder { origin, axis: axis.vec(), radius },
            K::Analytic(S::Cone { apex, axis, half_angle }) => Surf::Cone { apex, axis: axis.vec(), half_angle },
            K::Analytic(S::Sphere { center, radius }) => Surf::Sphere { center, radius },
            K::Analytic(S::Torus { center, axis, major, minor }) => Surf::Torus { center, axis: axis.vec(), major, minor },
            _ => Surf::Other { body, face },
        })
    }

    /// The closest point of the surface to `p`, and the surface's unit normal there (for the
    /// analytic kinds the normal of the surface's own sense, for others the outward normal).
    fn project(&self, cuts: &[kernel::Body], p: Vec3) -> Option<(Vec3, Vec3)> {
        match *self {
            Surf::Cylinder { origin, axis, radius } => {
                let w = p - origin;
                let along = axis * dot(w, axis);
                let n = unit(w - along)?;
                Some((origin + along + n * radius, n))
            }
            Surf::Sphere { center, radius } => {
                let n = unit(p - center)?;
                Some((center + n * radius, n))
            }
            Surf::Cone { apex, axis, half_angle } => {
                let w = p - apex;
                let r = unit(w - axis * dot(w, axis))?;
                let g = axis * half_angle.cos() + r * half_angle.sin();
                let n = r * half_angle.cos() - axis * half_angle.sin();
                Some((apex + g * dot(w, g).max(0.), n))
            }
            Surf::Torus { center, axis, major, minor } => {
                let w = p - center;
                let r = unit(w - axis * dot(w, axis))?;
                let ring = center + r * major;
                let n = unit(p - ring)?;
                Some((ring + n * minor, n))
            }
            // The kernel's closest point and outward normal, each query copying the body it asks for
            // its rollback (13.6 ms a call on a 663-face part): asked of the face's own body
            // (`face_body`), once per point and face in a sampling, then read from `PROJECTED`
            // (three in four calls on NIST CTC-02 repeat one).
            Surf::Other { body, face } => {
                let key = (body, face, [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]);
                if let Some(known) = PROJECTED.with(|m| m.borrow().get(&key).copied()) {
                    return known;
                }
                let found = (|| {
                    let cut = &cuts[body];
                    let c = match face_body(cut, body, face) {
                        Some(one) => one.closest_to_point(&[0], &[], [p.x, p.y, p.z]).ok()??,
                        None => cut.closest_to_point(&[face], &[], [p.x, p.y, p.z]).ok()??,
                    };
                    let q = Vec3::new(c.to[0], c.to[1], c.to[2]);
                    Some((q, normal_at(cut, body, face, q)?))
                })();
                PROJECTED.with(|m| {
                    let mut m = m.borrow_mut();
                    if m.len() < KEPT_CAP {
                        m.insert(key, found);
                    }
                });
                found
            }
            Surf::Plane { point, normal } => Some((p - normal * dot(p - point, normal), normal)),
        }
    }

    /// The largest distance from the chord `a`–`b` (both on the surface) to the surface: at the
    /// midpoint for a cylinder or sphere, where it is largest; by a search along the chord for a
    /// cone or torus; at the midpoint for other surfaces.
    fn sagitta(&self, cuts: &[kernel::Body], a: Vec3, b: Vec3) -> Option<f64> {
        let at = |t: f64| -> Option<f64> {
            let x = a + (b - a) * t;
            Some(len(self.project(cuts, x)?.0 - x))
        };
        match self {
            Surf::Cylinder { .. } | Surf::Sphere { .. } | Surf::Other { .. } | Surf::Plane { .. } => at(0.5),
            Surf::Cone { .. } | Surf::Torus { .. } => {
                // The best of eight points, then a golden-section search around it.
                let mut best = (0.5, at(0.5)?);
                for k in 1..8 {
                    let t = k as f64 / 8.;
                    let d = at(t)?;
                    if d > best.1 {
                        best = (t, d);
                    }
                }
                let (mut lo, mut hi) = ((best.0 - 0.125).max(0.), (best.0 + 0.125).min(1.));
                let g = 0.5 * (5f64.sqrt() - 1.);
                let (mut x1, mut x2) = (hi - g * (hi - lo), lo + g * (hi - lo));
                let (mut f1, mut f2) = (at(x1)?, at(x2)?);
                for _ in 0..40 {
                    if f1 < f2 {
                        lo = x1;
                        x1 = x2;
                        f1 = f2;
                        x2 = lo + g * (hi - lo);
                        f2 = at(x2)?;
                    } else {
                        hi = x2;
                        x2 = x1;
                        f2 = f1;
                        x1 = hi - g * (hi - lo);
                        f1 = at(x1)?;
                    }
                }
                Some(best.1.max(f1).max(f2))
            }
        }
    }
}

/// The exact curve of an edge, to project points onto.
#[derive(Clone, Copy, Debug)]
enum Curve {
    Line { point: Vec3, along: Vec3 },
    Circle { center: Vec3, axis: Vec3, radius: f64 },
    /// Any other curve: the kernel's closest point on edge `edge` of cut body `body`.
    Other { body: usize, edge: usize },
}

impl Curve {
    fn project(&self, cuts: &[kernel::Body], p: Vec3) -> Option<Vec3> {
        match *self {
            Curve::Line { point, along } => Some(point + along * dot(p - point, along)),
            Curve::Circle { center, axis, radius } => {
                let w = p - center;
                Some(center + unit(w - axis * dot(w, axis))? * radius)
            }
            // The kernel's closest point on the edge, read without the snapshot and rollback a
            // members query takes of the whole body each call (on X3, 208 faces, most of the
            // sampling's time); the points are the same. Asked once per point and edge in a request's
            // samplings, then read from `ON_EDGES`: each round of `share` asks the same points again.
            Curve::Other { body, edge } => {
                let key = (body, edge, [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]);
                if let Some(known) = ON_EDGES.with(|m| m.borrow().get(&key).copied()) {
                    return known;
                }
                let found = (|| {
                    let point = |c: [f64; 3]| Vec3::new(c[0], c[1], c[2]);
                    match cuts[body].ops_body() {
                        Some(form) => {
                            let (ops, order) = &*form;
                            Some(point(ops.edge_closest_point(order, edge, [p.x, p.y, p.z]).ok()??.point))
                        }
                        None => Some(point(cuts[body].closest_to_point(&[], &[edge], [p.x, p.y, p.z]).ok()??.to)),
                    }
                })();
                ON_EDGES.with(|m| m.borrow_mut().insert(key, found));
                found
            }
        }
    }
}

/// A face piece of a cut body: what it becomes in the PLC.
struct Piece {
    /// Its tag: the face's reference or `?<body>/<n>`, or `~<a>|<b>` in a contact area.
    tag: String,
    /// The body's position and the face of the original body it is part of (for refusals).
    face: (usize, usize),
    /// For a kept contact piece, when the request asks for the pairs (`Sizing::contact_pairs`): the place
    /// in the contact's `faces` of the pair of faces it lies on.
    pair: Option<usize>,
    /// For a kept piece of a measured contact ([`super::Contact::measured`]) with a free-form face on either side: the
    /// other body and its face there.
    partner: Option<(usize, usize)>,
    /// Its surface when it is not planar.
    surf: Option<Surf>,
    /// +1 when the surface's own normal points out of the body, -1 when the reverse.
    sense: f64,
    /// Whether the piece is kept (a contact piece is kept once, on the body that comes first).
    kept: bool,
    /// The size (mm) it is sampled to: the run's, or that of a `mesh_size` condition on its face, or on the face it lies
    /// on in a contact, where smaller (contract version 16 section 23).
    h: f64,
    /// For a planar piece whose plane is normal to a coordinate axis: that axis and the plane's
    /// coordinate on it.
    level: Option<(usize, f64)>,
    /// For a piece on a cylinder, cone, sphere or torus sampled on the lattice (version 7 section
    /// 8): its surface of revolution. Its triangles are made from the lattice once its edges are
    /// sampled, not taken from the kernel's tessellation.
    lattice: Option<lattice::Domain>,
}

/// The axis and coordinate of face `face`'s plane when it is normal to a coordinate axis.
fn level(cut: &kernel::Body, face: usize) -> Option<(usize, f64)> {
    use kernel::{FaceSurface as S, FaceSurfaceKind as K};
    let K::Analytic(S::Plane { normal, point }) = kernel::face_surface_kind(cut, face) else { return None };
    let (n, p) = (normal.vec(), point);
    let (n, p) = ([n.x, n.y, n.z], [p.x, p.y, p.z]);
    let axis = (0..3).find(|&k| n[k].abs() > 1. - 1e-12)?;
    // A plane through the origin can carry a rounding residue as its point (-4.2e-47 on a public STEP
    // part), which would put every point of the face out of the mesher's range (0, or 2^-120 to 2^120
    // in magnitude): below 1e-30 the coordinate is 0.
    let at = if p[axis].abs() < 1e-30 { 0. } else { p[axis] };
    (0..3).all(|k| k == axis || n[k].abs() < 1e-12).then_some((axis, at))
}

/// The chord of a sampling's first samples (the kernel's tessellation), at most a quarter of the size `h`, the curve
/// tolerance and a hundredth of `size` (the bodies' largest), at least 1e-5 of `size`.
pub fn first_chord(sizing: &Sizing, size: f64) -> f64 {
    [sizing.h * 0.25, sizing.tolerance.unwrap_or(f64::INFINITY), size * 0.01].into_iter().fold(f64::INFINITY, f64::min).max(size * 1e-5)
}

/// The faces of `body` held as splines that the kernel reads as tori lying farther than `tol` from the face's own
/// points: the points of the kernel's tessellation at `chord` (cad_document_v16.md section 11, a torus the kernel
/// fits loosely). The kernel takes a spline for a torus when circles through its points agree within 1e-4 of the body's
/// size (NIST CTC-02 AP242 e2: 0.117 mm, its torus 0.131 mm off the face at a patch corner); such a face is sampled on
/// its spline, as a free-form face, not on that torus. The body is tessellated only when it has a candidate. Each with the
/// largest such distance (mm).
pub fn loose_tori(body: &kernel::Body, tol: f64, chord: f64) -> HashMap<usize, f64> {
    use kernel::{FaceSurface as S, FaceSurfaceKind as K};
    let tori: HashMap<usize, Surf> = (0..body.face_count())
        .filter(|&f| kernel::face_label(body, f) == kernel::FaceLabel::Spline)
        .filter_map(|f| match kernel::face_surface_kind(body, f) {
            K::Analytic(S::Torus { center, axis, major, minor }) => Some((f, Surf::Torus { center, axis: axis.vec(), major, minor })),
            _ => None,
        })
        .collect();
    if tori.is_empty() {
        return HashMap::new();
    }
    let Ok(mesh) = body.mesh(&kernel::MeshTolerance::chord(chord)) else { return HashMap::new() };
    let mut loose = HashMap::new();
    for (t, &f) in mesh.triangles.iter().zip(&mesh.tri_face) {
        let f = f as usize;
        let Some(torus) = tori.get(&f) else { continue };
        for &k in t {
            let q = mesh.positions[k as usize];
            if let Some(far) = torus.project(&[], q).map(|(foot, _)| len(foot - q)).filter(|&far| far > tol) {
                let largest = loose.entry(f).or_insert(far);
                *largest = far.max(*largest);
            }
        }
    }
    loose
}

/// What stops a PLC from being built: the face (body position, face of the original body) the
/// worker cannot sample (contract section 8, `surface`), and the cause when the contract names one
/// (`Some("display")`: the kernel's tessellation gives the face no triangle, contract version 6
/// section 8's first `surface` cause).
/// With cause [`TRIANGLES`] no face is to blame: the second field is then the number of triangles the sampling
/// had when it stopped, and the first is `usize::MAX` ([`Unsampled::triangles`]).
pub struct Unsampled(pub usize, pub usize, pub Option<&'static str>, pub Option<OffSurface>);

/// The cause of a sampling stopped for its number of triangles ([`MAX_TRIANGLES`]), refused as
/// [`too_many_triangles`] and not at a face.
pub const TRIANGLES: &str = "triangles";

impl Unsampled {
    /// A sampling stopped with `count` triangles, more than [`MAX_TRIANGLES`].
    fn triangles(count: usize) -> Unsampled {
        Unsampled(usize::MAX, count, Some(TRIANGLES), None)
    }
}

/// The refusal of a model whose surfaces need more than [`MAX_TRIANGLES`] triangles (all bodies together), with the
/// count the sampling had when it stopped (`triangles`, more than `limit`, and a lower bound of the whole) and the
/// limit (cad_document_v16.md section 21.1). No face is named: every face may be sampled well, and the last one
/// sampled is not the cause.
pub fn too_many_triangles(count: usize) -> Error {
    Error::coded(
        "CAD_MESH_UNSUPPORTED",
        format!("The model's surfaces need more than {MAX_TRIANGLES} triangles at this size ({count} when sampling stopped)."),
    )
    .with_params(json!({"reason": "triangles", "triangles": count, "limit": MAX_TRIANGLES}))
}

/// A face refused because a sample of its boundary lies farther from its surface than the curve tolerance
/// (contract version 6 section 8, `surface`, cause `off_surface`): the distance, and the faces (body, face) of
/// the edge it lies on.
#[derive(Debug)]
pub struct OffSurface {
    pub distance: f64,
    pub edge_faces: Vec<(usize, usize)>,
}

/// For each straight line of the sampler, the one straight line of another body that the kernel gave with the same samples,
/// in the same order or the reverse, before any is sampled again (`Sampler::line_twin`); `None` where there is no such line
/// or more than one, for either of the two.
fn twins(s: &Sampler) -> Vec<Option<usize>> {
    let mut by_ends: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
    for (l, line) in s.lines.iter().enumerate() {
        if matches!(s.curves[l], Curve::Line { .. }) && line.len() >= 2 {
            let (a, b) = (line[0], *line.last().expect("a polyline has points"));
            if a != b {
                by_ends.entry((a.min(b), a.max(b))).or_default().push(l);
            }
        }
    }
    let mut out = vec![None; s.lines.len()];
    for lines in by_ends.values() {
        for &l in lines {
            let same: Vec<usize> = lines
                .iter()
                .copied()
                .filter(|&j| j != l && s.line_body[j] != s.line_body[l])
                .filter(|&j| s.lines[j] == s.lines[l] || s.lines[j].iter().rev().eq(s.lines[l].iter()))
                .collect();
            if let [j] = same[..] {
                out[l] = Some(j);
            }
        }
    }
    // twins both ways only: a line that has two such lines is no line's twin
    (0..out.len()).map(|l| out[l].filter(|&j| out[j] == Some(l))).collect()
}

struct Sampler {
    pool: Pool,
    /// The first triangle whose centroid [`Sampler::refine`] has not measured yet (triangles are only appended).
    centroids_from: usize,
    cuts: Vec<kernel::Body>,
    sizing: Sizing,
    /// Whether a piece has a size of its own ([`Piece::h`]).
    sized: bool,
    /// Whether points are being added to grade the faces ([`grade`]).
    grading: bool,
    /// Edge polylines (vertices along the edge), their curves and the face they bound (for refusals).
    lines: Vec<Vec<u32>>,
    curves: Vec<Curve>,
    curved_line: Vec<bool>,
    /// Polylines that bound a lattice piece: sampled to the size like a curved edge, even when
    /// straight (a cylinder's seam).
    line_sampled: Vec<bool>,
    /// The lattice step of the pieces a sampled polyline bounds (the size, shortened on a
    /// curved piece to meet the curve tolerance), at which it is sampled again.
    line_step: Vec<f64>,
    /// The size each polyline is sampled to: the least of the pieces its edge bounds ([`Piece::h`]).
    line_h: Vec<f64>,
    /// The longest a piece of each polyline may be, below the size: a free-form band laid on the lattice of the
    /// cylinder fitted to it caps its edges at its rows' spacing ([`fitted_band`]); infinite on every other line.
    line_cap: Vec<f64>,
    /// A cone's seam: where it is sampled, as fractions from its first point to its last (the
    /// cone's graded rows, lattice::seam_rows), instead of evenly at its step.
    line_rows: Vec<Option<Vec<f64>>>,
    /// Polylines that bound a lattice piece and are not sampled again (a curve other than a line or
    /// a circle, or one coincident with an edge of a piece with kernel triangles): graded beside a
    /// much shorter edge by [`Sampler::refine`], as [`Sampler::resample`] grades a line.
    line_graded: Vec<bool>,
    /// For each straight line, the line of another body the kernel gave with the same samples (either way), where there
    /// is exactly one ([`twins`]): the two are sampled again alike ([`Sampler::resample`]).
    line_twin: Vec<Option<usize>>,
    /// Each line's length as the kernel gave it, before any line is sampled again: the neighbour lengths twins grade
    /// from ([`Sampler::twin_short`]), the same whichever line is sampled first.
    line_length0: Vec<f64>,
    line_body: Vec<usize>,
    line_face: Vec<(usize, usize)>,
    /// The faces (body, face) of the edge each line samples.
    line_faces: Vec<Vec<(usize, usize)>>,
    /// Triangles of curved pieces, counter-clockwise seen from outside, and their piece.
    tris: Vec<[u32; 3]>,
    tri_piece: Vec<usize>,
    alive: Vec<bool>,
    pieces: Vec<Piece>,
    /// Which polylines and triangles use each segment (vertex pair, lower first).
    segs: HashMap<(u32, u32), Vec<usize>>,
    sides: HashMap<(u32, u32), Vec<usize>>,
    /// The exact charts of free-form faces (`Surf::Other`), by (body, cut face).
    charts: HashMap<(usize, usize), Chart>,
    /// The chart parameters of sample points on free-form faces, by (body, cut face, point); and
    /// of points just found on a chart, by their coordinates, until they are welded into the pool.
    uv: std::cell::RefCell<HashMap<(usize, usize, u32), [f64; 2]>>,
    found: std::cell::RefCell<HashMap<(usize, usize, [u64; 3]), [f64; 2]>>,
    /// The foot on a chart of each segment's midpoint, once found: (uv, point).
    feet: std::cell::RefCell<HashMap<(usize, usize, u32, u32), Option<([f64; 2], Vec3)>>>,
    /// Each side's deviation ([`Sampler::deviation`]) once found: a side keeps its two points, its edge curve or the
    /// face it lies in until it is split away (refine passes ask again for every side, changed or not); emptied
    /// where points move (the free-form faces' moves).
    deviations: std::cell::RefCell<HashMap<(u32, u32), Option<f64>>>,
    /// The lattice step of a piece laid finer than the size: a very thin wall's planar faces ([`THIN_FLOOR_THICKNESSES`]).
    piece_step: HashMap<usize, f64>,
    /// Points along each free-form edge with their parameters (by line), for starts of
    /// [`Sampler::curve_gap`].
    along: std::cell::RefCell<HashMap<usize, Option<Vec<(f64, Vec3)>>>>,
}

/// The exact chart of a free-form face: the surface over its parameters (u, v), and its outer trim
/// when that is the rectangle of its parameter span. A point of the face's sampling is found on it
/// by Gauss–Newton steps from nearby parameters instead of the kernel's closest point, which
/// searches the whole trimmed face (about a third of a millisecond each, nearly all the time of
/// sampling such a face).
struct Chart {
    geom: kernel::FaceGeometry,
    rect: Option<[[f64; 2]; 2]>,
    /// How far a sample point may lie from the surface when its parameters are read (mm).
    tol: f64,
    /// The surface's size, for convergence (mm).
    size: f64,
    /// +1 when the chart's normal (∂S/∂u × ∂S/∂v) points out of the body, -1 when the reverse.
    sign: f64,
    /// Points of the surface on a grid over its parameter box, found by their position: the
    /// nearest gives the kernel's parameter search a start ([`Chart::uv`]).
    hints: Option<Hints>,
    /// Directions in which the rectangle closes on itself (a wall swept from a closed profile: its
    /// first and last parameters are one seam), where a foot a little past one side is on the face
    /// a little inside the other.
    closed: [bool; 2],
}

/// A grid of a chart's points and their parameters, binned by position in cubes of `cell` mm.
struct Hints {
    cell: f64,
    bins: HashMap<[i64; 3], Vec<([f64; 3], [f64; 2])>>,
}

impl Hints {
    /// Points of `geom`'s surface over `rect`, about `cell` / 2 apart along each direction (the
    /// count along a direction read from the length of its middle line), up to 2^17 of them.
    fn new(geom: &kernel::FaceGeometry, rect: [[f64; 2]; 2], tol: f64) -> Option<Hints> {
        let at = |u: f64, v: f64| geom.surface.eval(u, v).0;
        let lerp = |d: usize, t: f64| rect[d][0] + (rect[d][1] - rect[d][0]) * t;
        let length = |d: usize| {
            let n = 4096;
            let mid = lerp(1 - d, 0.5);
            let mut sum = 0.;
            let mut last = None;
            for i in 0..=n {
                let t = lerp(d, i as f64 / n as f64);
                let q = if d == 0 { at(t, mid) } else { at(mid, t) };
                if let Some(l) = last {
                    sum += len(Vec3::new(q.x, q.y, q.z) - l);
                }
                last = Some(Vec3::new(q.x, q.y, q.z));
            }
            sum
        };
        let (lu, lv) = (length(0), length(1));
        if !(lu > 0. && lv > 0.) {
            return None;
        }
        let mut cell = (lu.min(lv) / 8.).max(tol * 1e3);
        let count = |l: f64, c: f64| ((2. * l / c).ceil() as usize).clamp(2, 1 << 16);
        while count(lu, cell) * count(lv, cell) > 1 << 17 {
            cell *= 1.5;
        }
        let (nu, nv) = (count(lu, cell), count(lv, cell));
        let mut bins: HashMap<[i64; 3], Vec<([f64; 3], [f64; 2])>> = HashMap::new();
        for i in 0..=nu {
            for j in 0..=nv {
                let uv = [lerp(0, i as f64 / nu as f64), lerp(1, j as f64 / nv as f64)];
                let q = at(uv[0], uv[1]);
                let q = [q.x, q.y, q.z];
                if q.iter().all(|x| x.is_finite()) {
                    bins.entry(q.map(|x| (x / cell).floor() as i64)).or_default().push((q, uv));
                }
            }
        }
        Some(Hints { cell, bins })
    }

    /// The parameters of the grid point nearest `p` within two cells, if any.
    fn near(&self, p: Vec3) -> Option<[f64; 2]> {
        let c = [p.x, p.y, p.z].map(|x| (x / self.cell).floor() as i64);
        let mut best: Option<(f64, [f64; 2])> = None;
        for dx in -2..=2 {
            for dy in -2..=2 {
                for dz in -2..=2 {
                    for (q, uv) in self.bins.get(&[c[0] + dx, c[1] + dy, c[2] + dz]).into_iter().flatten() {
                        let d = (q[0] - p.x).powi(2) + (q[1] - p.y).powi(2) + (q[2] - p.z).powi(2);
                        if best.is_none_or(|(b, _)| d < b) {
                            best = Some((d, *uv));
                        }
                    }
                }
            }
        }
        best.map(|(_, uv)| uv)
    }
}

/// The face's trim as a rectangle of its chart's parameters, read from its boundary: one loop, no
/// holes, whose edges' points (200 along each edge) all lie on the sides of their parameter box to
/// within 1e-9 of its size; then the loop is that box's boundary. The kernel's own span reads
/// some faces wrongly (a sweep along a helix of 20 turns: a box in u of [-0.53, 0.12] for a face
/// on [0, 1]), and without a rectangle every sample point asks the kernel whether it is on the
/// face (0.4 ms each there).
fn sampled_rectangle(cut: &kernel::Body, face: usize, geom: &kernel::FaceGeometry, tol: f64) -> Option<[[f64; 2]; 2]> {
    let loops = cut.topology().face_edge_loops(face)?;
    let [outer] = loops.as_slice() else { return None };
    let mut uvs = Vec::new();
    for &(edge, _) in outer {
        let curve = cut.edge_curve(edge as usize)?;
        let [t0, t1] = curve.interval();
        let n = 200;
        let mut near = None;
        for i in 0..=n {
            let p = curve.point(t0 + (t1 - t0) * i as f64 / n as f64)?;
            let uv = geom.parameters(p, near, tol).ok()?;
            near = Some(uv);
            uvs.push(uv);
        }
    }
    let mut r = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
    for uv in &uvs {
        for d in 0..2 {
            r[d] = [r[d][0].min(uv[d]), r[d][1].max(uv[d])];
        }
    }
    let size = [r[0][1] - r[0][0], r[1][1] - r[1][0]];
    if !(size[0] > 0. && size[1] > 0.) {
        return None;
    }
    let on_side = |uv: &[f64; 2]| (0..2).any(|d| (uv[d] - r[d][0]).abs().min((uv[d] - r[d][1]).abs()) <= 1e-9 * size[d]);
    uvs.iter().all(on_side).then_some(r)
}

impl Chart {
    /// The chart of `face`, its sense read at its interior point `inner` against the kernel's
    /// outward normal `outward` there.
    fn new(cut: &kernel::Body, face: usize, size: f64, inner: Vec3, outward: Vec3) -> Option<Chart> {
        let geom = kernel::face_geometry(cut, face).ok()?;
        let span = kernel::face_parameter_span(cut, face).ok()?;
        let tol = (size * 1e-6).clamp(1e-6, 1e-3);
        let rect = match kernel::has_rectangular_trim(cut, face, span).ok()? {
            true => Some(span),
            false => sampled_rectangle(cut, face, &geom, tol),
        };
        let hints = Hints::new(&geom, rect.unwrap_or(span), tol);
        let closed = rect.map_or([false; 2], |r| {
            std::array::from_fn(|d| {
                (0..=4).all(|i| {
                    let t = r[1 - d][0] + (r[1 - d][1] - r[1 - d][0]) * i as f64 / 4.;
                    let at = |x: f64| {
                        let q = if d == 0 { geom.surface.eval(x, t).0 } else { geom.surface.eval(t, x).0 };
                        Vec3::new(q.x, q.y, q.z)
                    };
                    len(at(r[d][0]) - at(r[d][1])) <= tol
                })
            })
        });
        let mut chart = Chart { geom, rect, tol, size: size.max(1.), sign: 1., hints, closed };
        let uv = chart.uv(inner)?;
        let n = chart.normal(uv)?;
        chart.sign = if dot(n, outward) < 0. { -1. } else { 1. };
        Some(chart)
    }

    /// The parameters of point `p` of the surface: the kernel's search, started from the nearest
    /// point of the chart's grid (a few Gauss–Newton steps) and else from its own grid over the
    /// whole surface, which it evaluates afresh for each point (up to 16,384 points of the surface:
    /// on a sweep along a helix of 20 turns, nearly all of the time of sampling the face).
    fn uv(&self, p: Vec3) -> Option<[f64; 2]> {
        if let Some(near) = self.hints.as_ref().and_then(|h| h.near(p)) {
            if let Ok(uv) = self.geom.parameters(p, Some(near), self.tol) {
                return Some(uv);
            }
        }
        self.geom.parameters(p, None, self.tol).ok()
    }

    /// The unit normal at `uv`, out of the body; `None` at a degenerate point.
    fn normal(&self, uv: [f64; 2]) -> Option<Vec3> {
        let (_, du, dv) = self.at(uv)?;
        unit(cross(du, dv)).map(|n| n * self.sign)
    }

    fn at(&self, uv: [f64; 2]) -> Option<(Vec3, Vec3, Vec3)> {
        let (p, du, dv) = self.geom.surface.derivs(uv[0], uv[1])?;
        Some((Vec3::new(p.x, p.y, p.z), Vec3::new(du.x, du.y, du.z), Vec3::new(dv.x, dv.y, dv.z)))
    }

    /// The foot of `m` on the surface by Gauss–Newton steps from `start`: its parameters and point,
    /// once a step moves it less than 1e-12 of the surface's size; `None` when the steps do not
    /// settle (a degenerate point, or no foot near `start`).
    fn foot(&self, m: Vec3, start: [f64; 2]) -> Option<([f64; 2], Vec3)> {
        let mut uv = start;
        for _ in 0..24 {
            let (p, du, dv) = self.at(uv)?;
            let r = m - p;
            let (a, b, c) = (dot(du, du), dot(du, dv), dot(dv, dv));
            let det = a * c - b * b;
            if !(det > 1e-20 * a * c) {
                return None;
            }
            let (g0, g1) = (dot(du, r), dot(dv, r));
            let (d0, d1) = ((c * g0 - b * g1) / det, (a * g1 - b * g0) / det);
            uv = [uv[0] + d0, uv[1] + d1];
            if !(uv[0].is_finite() && uv[1].is_finite()) {
                return None;
            }
            if len(du * d0 + dv * d1) <= 1e-12 * self.size {
                let (p, ..) = self.at(uv)?;
                return Some((uv, p));
            }
        }
        None
    }

    /// Whether parameters `uv` (point `q`) lie on the trimmed face: inside the rectangle of a
    /// rectangular trim, else where the kernel gives the face a normal at `q`.
    /// `uv` with each closed direction taken back into the rectangle by whole periods.
    fn wrap(&self, uv: [f64; 2]) -> [f64; 2] {
        let Some(r) = self.rect else { return uv };
        std::array::from_fn(|d| {
            let period = r[d][1] - r[d][0];
            if self.closed[d] && period > 0. && !(r[d][0]..=r[d][1]).contains(&uv[d]) {
                r[d][0] + (uv[d] - r[d][0]).rem_euclid(period)
            } else {
                uv[d]
            }
        })
    }

    fn inside(&self, cut: &kernel::Body, body: usize, face: usize, uv: [f64; 2], q: Vec3) -> bool {
        let uv = self.wrap(uv);
        match self.rect {
            Some(r) => (0..2).all(|d| {
                let e = (r[d][1] - r[d][0]) * 1e-9;
                (r[d][0] - e..=r[d][1] + e).contains(&uv[d])
            }),
            None => normal_at(cut, body, face, q).is_some(),
        }
    }
}

fn key(a: u32, b: u32) -> (u32, u32) {
    if a < b { (a, b) } else { (b, a) }
}

impl Sampler {
    fn p(&self, v: u32) -> Vec3 {
        self.pool.points[v as usize]
    }

    fn add_tri(&mut self, t: [u32; 3], piece: usize) {
        let i = self.tris.len();
        self.tris.push(t);
        self.tri_piece.push(piece);
        self.alive.push(true);
        for k in 0..3 {
            self.sides.entry(key(t[k], t[(k + 1) % 3])).or_default().push(i);
        }
    }

    fn drop_tri(&mut self, i: usize) {
        self.alive[i] = false;
        let t = self.tris[i];
        for k in 0..3 {
            if let Some(v) = self.sides.get_mut(&key(t[k], t[(k + 1) % 3])) {
                v.retain(|&x| x != i);
            }
        }
    }

    /// Splits segment `a`–`b` at vertex `m` in every polyline and triangle that uses it.
    fn split(&mut self, a: u32, b: u32, m: u32) {
        let k = key(a, b);
        for line in self.segs.remove(&k).unwrap_or_default() {
            let l = &mut self.lines[line];
            if let Some(at) = (0..l.len() - 1).find(|&i| key(l[i], l[i + 1]) == k) {
                l.insert(at + 1, m);
                self.segs.entry(key(a, m)).or_default().push(line);
                self.segs.entry(key(m, b)).or_default().push(line);
            }
        }
        for t in self.sides.get(&k).cloned().unwrap_or_default() {
            let tri = self.tris[t];
            let piece = self.tri_piece[t];
            let Some(s) = (0..3).find(|&s| key(tri[s], tri[(s + 1) % 3]) == k) else { continue };
            let (x, y, z) = (tri[s], tri[(s + 1) % 3], tri[(s + 2) % 3]);
            self.drop_tri(t);
            // `m` welded to the triangle's third corner: the triangle has no area, and its two other sides are the two
            // the split makes. It goes, where splitting it would leave two triangles with a repeated corner.
            if z == m {
                continue;
            }
            self.add_tri([x, m, z], piece);
            self.add_tri([m, y, z], piece);
        }
    }

    fn triangles(&self) -> usize {
        self.alive.iter().filter(|&&a| a).count()
    }

    /// The face to name when the segment `a`–`b` cannot be sampled.
    fn face_of(&self, a: u32, b: u32) -> (usize, usize) {
        let k = key(a, b);
        if let Some(&t) = self.sides.get(&k).and_then(|v| v.first()) {
            return self.pieces[self.tri_piece[t]].face;
        }
        match self.segs.get(&k).and_then(|v| v.first()) {
            Some(&l) => self.line_face[l],
            None => (0, 0),
        }
    }

    /// The point to split segment `a`–`b` at: its midpoint on the exact edge, or on the exact
    /// surface of a triangle side inside a face.
    fn split_point(&self, a: u32, b: u32) -> Option<Vec3> {
        let k = key(a, b);
        let m = mid(self.p(a), self.p(b));
        if let Some(&l) = self.segs.get(&k).and_then(|v| v.first()) {
            return self.curves[l].project(&self.cuts, m);
        }
        let t = *self.sides.get(&k)?.first()?;
        let surf = self.pieces[self.tri_piece[t]].surf?;
        if let Some((_, q)) = self.chart_foot(surf, a, b) {
            return Some(q);
        }
        Some(surf.project(&self.cuts, m)?.0)
    }

    /// The parameters of point `v` on the chart of free-form face (`body`, `face`): kept from when
    /// it was found on the chart, else read from the kernel once.
    fn uv_of(&self, body: usize, face: usize, chart: &Chart, v: u32) -> Option<[f64; 2]> {
        if let Some(&uv) = self.uv.borrow().get(&(body, face, v)) {
            return Some(uv);
        }
        let p = self.p(v);
        let bits = [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()];
        let uv = match self.found.borrow().get(&(body, face, bits)) {
            Some(&uv) => uv,
            None => {
                let key = (body, face, bits);
                match UVS.with(|m| m.borrow().get(&key).copied()) {
                    Some(known) => known?,
                    None => {
                        let read = chart.uv(p);
                        UVS.with(|m| {
                            let mut m = m.borrow_mut();
                            if m.len() < KEPT_CAP {
                                m.insert(key, read);
                            }
                        });
                        read?
                    }
                }
            }
        };
        self.uv.borrow_mut().insert((body, face, v), uv);
        Some(uv)
    }

    /// The foot of the midpoint of side `a`–`b` on the chart of a free-form face, from the mean
    /// of its ends' parameters, else from either end's (across a periodic seam the mean lies a
    /// half period away): the parameters and point, kept for the split. `None` when the surface
    /// has no chart, the steps do not settle, or the foot is off the trimmed face; the kernel's
    /// closest point is taken then.
    fn chart_foot(&self, surf: Surf, a: u32, b: u32) -> Option<([f64; 2], Vec3)> {
        let Surf::Other { body, face } = surf else { return None };
        let chart = self.charts.get(&(body, face))?;
        let (lo, hi) = key(a, b);
        if let Some(&r) = self.feet.borrow().get(&(body, face, lo, hi)) {
            return r;
        }
        let r = self.chart_near(body, face, chart, &[a, b]);
        if let Some((uv, q)) = r {
            self.found.borrow_mut().insert((body, face, [q.x.to_bits(), q.y.to_bits(), q.z.to_bits()]), uv);
        }
        self.feet.borrow_mut().insert((body, face, lo, hi), r);
        r
    }

    /// The foot on `chart` of the centroid of points `vs` (on face (`body`, `face`)), from the
    /// mean of their parameters, else from each one's; within the largest distance between them
    /// and on the trimmed face.
    fn chart_near(&self, body: usize, face: usize, chart: &Chart, vs: &[u32]) -> Option<([f64; 2], Vec3)> {
        let uvs = vs.iter().map(|&v| self.uv_of(body, face, chart, v)).collect::<Option<Vec<_>>>()?;
        let ps: Vec<Vec3> = vs.iter().map(|&v| self.p(v)).collect();
        let k = 1. / vs.len() as f64;
        let m = ps.iter().fold(Vec3::new(0., 0., 0.), |acc, &q| acc + q) * k;
        let mean = [uvs.iter().map(|q| q[0]).sum::<f64>() * k, uvs.iter().map(|q| q[1]).sum::<f64>() * k];
        let reach = ps.iter().flat_map(|&x| ps.iter().map(move |&y| len(y - x))).fold(0., f64::max);
        for start in std::iter::once(mean).chain(uvs.iter().copied()) {
            let Some((uv, q)) = chart.foot(m, start) else { continue };
            if len(q - m) <= reach && chart.inside(&self.cuts[body], body, face, uv, q) {
                return Some((chart.wrap(uv), q));
            }
        }
        None
    }

    /// The foot of triangle `tri`'s centroid on the chart of its free-form face, and the outward
    /// normal there; `None` when the face has no chart or no foot is found on it.
    fn chart_centroid(&self, surf: Surf, tri: [u32; 3]) -> Option<(Vec3, Vec3)> {
        let Surf::Other { body, face } = surf else { return None };
        let chart = self.charts.get(&(body, face))?;
        let (uv, q) = self.chart_near(body, face, chart, &tri)?;
        Some((q, chart.normal(uv)?))
    }

    /// How far point `m` lies from line `l`'s curve. A free-form edge's curve is read by
    /// Gauss–Newton steps on its own parameter, from the nearest of 256 points along it, clamped to
    /// the edge's interval (the kernel's closest point on the edge searches the whole edge each
    /// time, nearly half the time of sampling an imported part); else the kernel's closest point.
    fn curve_gap(&self, l: usize, m: Vec3) -> Option<f64> {
        let Curve::Other { body, edge } = self.curves[l] else {
            return Some(len(self.curves[l].project(&self.cuts, m)? - m));
        };
        let kernel_gap = || Some(len(self.curves[l].project(&self.cuts, m)? - m));
        let Some(curve) = self.cuts[body].edge_curve(edge) else { return kernel_gap() };
        let [t0, t1] = curve.interval();
        let mut along = self.along.borrow_mut();
        let points = along.entry(l).or_insert_with(|| {
            (0..=256).map(|i| {
                let t = t0 + (t1 - t0) * i as f64 / 256.;
                curve.point(t).map(|q| (t, q))
            }).collect()
        });
        let Some(points) = points.as_ref() else { return kernel_gap() };
        let Some(&(mut t, _)) = points.iter().min_by(|a, b| len(a.1 - m).total_cmp(&len(b.1 - m))) else { return kernel_gap() };
        let h = 1e-7 * (t1 - t0).abs().max(1e-12);
        for _ in 0..40 {
            let (Some(c), Some(a), Some(b)) = (curve.point(t), curve.point(t + h), curve.point(t - h)) else { return kernel_gap() };
            let d = (a - b) * (1. / (2. * h));
            let dd = dot(d, d);
            if !(dd > 0.) {
                return kernel_gap();
            }
            let step = dot(m - c, d) / dd;
            let next = (t + step).clamp(t0.min(t1), t0.max(t1));
            let moved = (next - t).abs();
            t = next;
            if moved <= 1e-14 * (1. + t.abs()) {
                return Some(len(curve.point(t)? - m));
            }
        }
        kernel_gap()
    }

    /// How far the chord `a`–`b` lies from the geometry it samples: its curve when it is a
    /// segment of an edge, else the surface of the face it lies in.
    fn deviation(&self, a: u32, b: u32) -> Option<f64> {
        let k = key(a, b);
        if let Some(&d) = self.deviations.borrow().get(&k) {
            return d;
        }
        let d = self.deviation_of(a, b);
        self.deviations.borrow_mut().insert(k, d);
        d
    }

    /// [`Sampler::deviation`] found again.
    fn deviation_of(&self, a: u32, b: u32) -> Option<f64> {
        let k = key(a, b);
        let (pa, pb) = (self.p(a), self.p(b));
        let mut d: f64 = 0.;
        if let Some(&l) = self.segs.get(&k).and_then(|v| v.first()) {
            let m = mid(pa, pb);
            d = d.max(self.curve_gap(l, m)?);
        }
        // A segment of an edge is measured from the edge's curve only: the faces at the edge hold
        // it, so neither lies farther from the chord than the curve does (and the foot of its
        // midpoint on a face's surface may lie past the face's trim, where the kernel's closest
        // point would be asked).
        let on_edge = self.segs.contains_key(&k);
        for &t in self.sides.get(&k).into_iter().flatten().filter(|_| !on_edge) {
            if let Some(surf) = self.pieces[self.tri_piece[t]].surf {
                d = d.max(match self.chart_foot(surf, a, b) {
                    Some((_, q)) => len(q - mid(pa, pb)),
                    None => surf.sagitta(&self.cuts, pa, pb)?,
                });
            }
        }
        Some(d)
    }

    /// The segments to sample: those of curved edges, and every side of a triangle of a curved
    /// face (straight edges between planar faces are left to the mesher).
    fn segments(&self) -> Vec<(u32, u32)> {
        let mut out = Vec::new();
        for (l, line) in self.lines.iter().enumerate() {
            if self.curved_line[l] || self.line_sampled[l] {
                out.extend(line.windows(2).map(|w| key(w[0], w[1])));
            }
        }
        for (t, tri) in self.tris.iter().enumerate() {
            if self.alive[t] {
                out.extend((0..3).map(|k| key(tri[k], tri[(k + 1) % 3])));
            }
        }
        out.sort_unstable();
        out.dedup();
        out
    }

    /// The size a segment is sampled to: the least of the edges and the pieces it is a segment of.
    fn size_of(&self, a: u32, b: u32) -> f64 {
        if !self.sized {
            return self.sizing.h;
        }
        let k = key(a, b);
        let lines = self.segs.get(&k).into_iter().flatten().map(|&l| self.line_h[l]);
        let sides = self.sides.get(&k).into_iter().flatten().map(|&t| self.pieces[self.tri_piece[t]].h);
        lines.chain(sides).fold(self.sizing.h, f64::min)
    }

    /// Splits every segment longer than the size at its midpoint, or farther from its geometry
    /// than the curve tolerance, until none is; the longest first in each pass.
    fn refine(&mut self) -> Result<(), Unsampled> {
        loop {
            // the request's time is up: the sampling stops here and the request is refused for time ([`build`])
            if past_deadline() {
                return Err(Unsampled(0, 0, Some(OUT_OF_TIME), None));
            }
            let mut todo: Vec<(f64, u32, u32)> = Vec::new();
            for (a, b) in self.segments() {
                let (pa, pb) = (self.p(a), self.p(b));
                let l = len(pb - pa);
                // a piece of an edge of a fitted free-form band: no longer than its cap ([`fitted_band`])
                let cap = self.segs.get(&key(a, b)).into_iter().flatten().map(|&l| self.line_cap[l]).fold(f64::INFINITY, f64::min);
                let long = l > self.size_of(a, b).min(cap) * (1. + 1e-9);
                let off = match self.sizing.tolerance {
                    Some(tol) => self.deviation(a, b).ok_or_else(|| self.unsampled(a, b))? > tol,
                    None => false,
                };
                if long {
                    todo.push((l, a, b));
                } else if off {
                    // A side too far from the surface splits the longest side of each triangle it
                    // bounds (longest-edge bisection), which keeps the triangles' angles bounded
                    // where splitting the short side would leave slivers.
                    let mut any = false;
                    for &t in self.sides.get(&key(a, b)).into_iter().flatten() {
                        let tri = self.tris[t];
                        let (x, y) = (0..3)
                            .map(|k| (tri[k], tri[(k + 1) % 3]))
                            .max_by(|p, q| len(self.p(p.1) - self.p(p.0)).total_cmp(&len(self.p(q.1) - self.p(q.0))).then(key(q.0, q.1).cmp(&key(p.0, p.1))))
                            .expect("a triangle has sides");
                        todo.push((len(self.p(y) - self.p(x)), x.min(y), x.max(y)));
                        any = true;
                    }
                    if !any {
                        todo.push((l, a, b));
                    }
                }
            }
            todo.extend(self.centroid_splits());
            todo.extend(self.graded_splits());
            todo.sort_by(|x, y| (x.1, x.2).cmp(&(y.1, y.2)));
            todo.dedup_by(|x, y| (x.1, x.2) == (y.1, y.2));
            if todo.is_empty() {
                return Ok(());
            }
            todo.sort_by(|x, y| y.0.total_cmp(&x.0).then((x.1, x.2).cmp(&(y.1, y.2))));
            for (_, a, b) in todo {
                let k = key(a, b);
                if !self.segs.contains_key(&k) && self.sides.get(&k).is_none_or(|v| v.is_empty()) {
                    continue;
                }
                let p = self.split_point(a, b).ok_or_else(|| self.unsampled(a, b))?;
                let m = self.pool.at(p);
                if m == a || m == b {
                    // The segment is shorter than the welding distance: it cannot be split. Where an end
                    // of it is a sample of an edge farther from the face's surface than the curve
                    // tolerance, no split could bring the side within it: the refusal says so. (NIST
                    // CTC-02 AP242 e2 was refused so at face 2893, 0.1165 mm off: not the file, whose edge
                    // lies on the face, but the kernel's loose torus for it, which a face sampled on its
                    // spline no longer meets: `loose_tori`.)
                    return Err(self.off_surface(a, b).unwrap_or_else(|| self.unsampled(a, b)));
                }
                self.split(a, b, m);
                if self.tris.len() > 2 * MAX_TRIANGLES && self.triangles() > MAX_TRIANGLES {
                    return Err(Unsampled::triangles(self.triangles()));
                }
            }
            if self.triangles() > MAX_TRIANGLES {
                return Err(Unsampled::triangles(self.triangles()));
            }
        }
    }

    /// The longest side of each new triangle of a curved face whose centroid lies farther from the
    /// surface than the curve tolerance, measured as the PLC's deviation_mm measures it (the chart's
    /// foot, else the projection): on a surface curved the same way in both directions a triangle
    /// whose sides are all within the tolerance can still bulge past it (a spindle torus at 0.01 mm:
    /// 1.04 times). Longest-edge bisection, as for a side too far from the surface.
    fn centroid_splits(&mut self) -> Vec<(f64, u32, u32)> {
        let mut out = Vec::new();
        let Some(tol) = self.sizing.tolerance else { return out };
        for t in self.centroids_from..self.tris.len() {
            if !self.alive[t] {
                continue;
            }
            let Some(surf) = self.pieces[self.tri_piece[t]].surf else { continue };
            if matches!(surf, Surf::Plane { .. }) {
                continue;
            }
            let tri = self.tris[t];
            let centroid = (self.p(tri[0]) + self.p(tri[1]) + self.p(tri[2])) / 3.;
            let Some((q, _)) = self.chart_centroid(surf, tri).or_else(|| surf.project(&self.cuts, centroid)) else { continue };
            if len(q - centroid) > tol {
                let (x, y) = (0..3)
                    .map(|k| (tri[k], tri[(k + 1) % 3]))
                    .max_by(|p, q| len(self.p(p.1) - self.p(p.0)).total_cmp(&len(self.p(q.1) - self.p(q.0))).then(key(q.0, q.1).cmp(&key(p.0, p.1))))
                    .expect("a triangle has sides");
                out.push((len(self.p(y) - self.p(x)), x.min(y), x.max(y)));
            }
        }
        self.centroids_from = self.tris.len();
        out
    }

    /// The segments of a graded polyline ([`Sampler::line_graded`]) too long beside a much shorter
    /// edge. Where the polyline ends at the end of another edge shorter than half its spacing (the
    /// lattice's, as [`Sampler::resample`] has it) and than a quarter of its own length, a segment
    /// that starts at distance x along from that end may be at most twice that edge's length plus
    /// GRADE x: bisection then leaves steps that grow from the short edge by about twice per step,
    /// and the lattice face beside them is not fanned from the short edge to one far sample (on X3,
    /// a 0.2 mm edge beside a 9.7 mm one gave triangles of 1.1 to 7 degrees there).
    fn graded_splits(&self) -> Vec<(f64, u32, u32)> {
        const GRADE: f64 = 0.5;
        let mut out = Vec::new();
        let length = |line: &[u32]| line.windows(2).map(|w| len(self.p(w[1]) - self.p(w[0]))).sum::<f64>();
        for (l, line) in self.lines.iter().enumerate() {
            if !self.line_graded.get(l).copied().unwrap_or(false) || line.len() < 2 {
                continue;
            }
            let total = length(line);
            let (first, last) = (line[0], *line.last().expect("a polyline has points"));
            let short = |v: u32| {
                self.lines
                    .iter()
                    .enumerate()
                    .filter(|&(j, other)| j != l && (other[0] == v || *other.last().expect("a polyline has points") == v))
                    .map(|(_, other)| length(other))
                    .fold(f64::INFINITY, f64::min)
            };
            let spacing = self.line_h[l].min(self.line_step[l]) * 3f64.sqrt() / 2.;
            for (end, from_last) in [(first, false), (last, true)] {
                let e = short(end);
                if !(e < spacing / 2. && e < total / 4.) {
                    continue;
                }
                let mut x = 0.;
                let walk: Vec<u32> = if from_last { line.iter().rev().copied().collect() } else { line.clone() };
                for w in walk.windows(2) {
                    let d = len(self.p(w[1]) - self.p(w[0]));
                    if x > total / 2. {
                        break;
                    }
                    if d > 2. * (e + GRADE * x) * (1. + 1e-9) {
                        out.push((d, w[0].min(w[1]), w[0].max(w[1])));
                    }
                    x += d;
                }
            }
        }
        out
    }

    /// The `off_surface` refusal of side `a`-`b` of a curved face, when an end of it is a sample of an edge
    /// lying farther from the face's surface than the curve tolerance: the farther such end's distance.
    fn off_surface(&self, a: u32, b: u32) -> Option<Unsampled> {
        let tol = self.sizing.tolerance?;
        let &t = self.sides.get(&key(a, b))?.first()?;
        let piece = &self.pieces[self.tri_piece[t]];
        let surf = piece.surf?;
        let (mut far, mut faces) = (0., Vec::new());
        for v in [a, b] {
            let Some(l) = self.lines.iter().position(|line| line.contains(&v)) else { continue };
            let Some((foot, _)) = surf.project(&self.cuts, self.p(v)) else { continue };
            let d = len(foot - self.p(v));
            if d > tol && d > far {
                far = d;
                faces = self.line_faces[l].clone();
            }
        }
        (far > 0.).then(|| Unsampled(piece.face.0, piece.face.1, Some("off_surface"), Some(OffSurface { distance: far, edge_faces: faces })))
    }

    fn unsampled(&self, a: u32, b: u32) -> Unsampled {
        let (body, face) = self.face_of(a, b);
        Unsampled(body, face, None, None)
    }

    /// Replaces every pair of triangles of one curved piece (not a contact area) whose four points form a convex
    /// quad in one plane, or nearly (six times the tetrahedron's volume below 1e-9 of its longest
    /// side cubed):
    /// such a quad, a rectangle between two rows of samples on a cylinder or between two circles on
    /// a surface of revolution, is cocircular, and a mesher that must keep its diagonal leaves a
    /// flat tetrahedron on it. The quad becomes four triangles about its centre projected onto the
    /// surface, which lies off that plane, on a ruling and at a height no other sample has (splitting
    /// the diagonal instead would leave its midpoint on a ruling, and the next quad flat again).
    /// Returns whether anything changed.
    fn unflatten(&mut self) -> Result<bool, Unsampled> {
        let mut flat: Vec<(u32, u32)> = Vec::new();
        let mut seen: std::collections::HashSet<(u32, u32)> = std::collections::HashSet::new();
        for (t, tri) in self.tris.iter().enumerate() {
            if !self.alive[t] {
                continue;
            }
            for k in 0..3 {
                let (a, c) = (tri[k], tri[(k + 1) % 3]);
                let side = key(a, c);
                if side.0 != a.min(c) || self.segs.contains_key(&side) || !seen.insert(side) {
                    continue;
                }
                let Some(pair) = self.sides.get(&side).filter(|v| v.len() == 2) else { continue };
                let (t1, t2) = (pair[0], pair[1]);
                // Not on a contact area: its triangles are locked with tetrahedra of both bodies on
                // them, and the mesher could not recover them once flat quads there were fanned
                // (the ball in its cup, tolerance 0.01, refused with RecoveryError). Flat quads
                // there are left as they are (open work).
                if self.tri_piece[t1] != self.tri_piece[t2] {
                    continue;
                }
                // Not on a planar face sampled into triangles (version 7 section 8): every pair of
                // its triangles is a flat quad, and a centre projected onto the plane stays in it;
                // the flips make its triangles Delaunay there instead.
                if matches!(self.pieces[self.tri_piece[t1]].surf, Some(Surf::Plane { .. })) {
                    continue;
                }
                let opposite = |t: usize| self.tris[t].into_iter().find(|&v| v != a && v != c);
                let (Some(b), Some(d)) = (opposite(t1), opposite(t2)) else { continue };
                let (pa, pb, pc, pd) = (self.p(a), self.p(b), self.p(c), self.p(d));
                let six = dot(pb - pa, cross(pc - pa, pd - pa)).abs();
                let longest = [pb - pa, pc - pa, pd - pa, pc - pb, pd - pb, pd - pc].into_iter().map(len).fold(0., f64::max);
                // A convex quad only: the diagonals cross strictly. Three points on one ruling (a
                // vertex inserted on a straight side) are coplanar too but leave no flat
                // tetrahedron, and splitting them would only make more.
                // x and y lie strictly on opposite sides of line p-q: each off it by more than
                // 1e-6 of the distances (a point on the line up to rounding does not count).
                let crosses = |p: Vec3, q: Vec3, x: Vec3, y: Vec3| {
                    let (u, v) = (cross(q - p, x - p), cross(q - p, y - p));
                    let off = |w: Vec3, z: Vec3| len(w) > 1e-6 * len(q - p) * len(z - p);
                    off(u, x) && off(v, y) && dot(u, v) < 0.
                };
                if six <= 1e-9 * longest.powi(3) && crosses(pa, pc, pb, pd) && crosses(pb, pd, pa, pc) {
                    flat.push(side);
                }
            }
        }
        let mut changed = false;
        for &(a, c) in &flat {
            // The quad's two triangles, still as found (an earlier quad may have taken one).
            let Some(pair) = self.sides.get(&(a, c)).filter(|v| v.len() == 2).cloned() else { continue };
            let (t1, t2) = (pair[0], pair[1]);
            let piece = self.tri_piece[t1];
            let Some(surf) = self.pieces[piece].surf else { continue };
            // t1 runs p -> q along the shared side with b opposite; t2 runs q -> p with d opposite.
            let tri = self.tris[t1];
            let Some(k) = (0..3).find(|&k| key(tri[k], tri[(k + 1) % 3]) == (a, c)) else { continue };
            let (p, q, b) = (tri[k], tri[(k + 1) % 3], tri[(k + 2) % 3]);
            let Some(d) = self.tris[t2].into_iter().find(|&v| v != p && v != q) else { continue };
            // A quad smaller than UNFLATTEN_FLOOR of the size is left: its centre's fan holds flat quads of a quarter
            // its size, which the next round splits again, without end, converging on one spot (NIST FTC-07 rd at h
            // 4.5 and 0.15 mm: centres 9.2e-3, 2.4e-3, 6.0e-4 and 1.5e-4 mm apart).
            let quad_longest = [(p, q), (q, b), (b, p), (p, d), (d, q)].iter().map(|&(u, w)| len(self.p(w) - self.p(u))).fold(0., f64::max);
            if quad_longest < UNFLATTEN_FLOOR * self.sizing.h {
                continue;
            }
            let centre = (self.p(p) + self.p(q) + self.p(b) + self.p(d)) * 0.25;
            let at = surf.project(&self.cuts, centre).ok_or_else(|| self.unsampled(a, c))?.0;
            // A centre that stays in the quad's plane leaves four flat quads where there was one, and the rounds
            // multiply them without end: a face the kernel holds as a spline (or any surface) that is flat
            // here, as a planar end written as a line revolved about the axis. As on a planar face above, the
            // flips make its triangles Delaunay instead.
            let (pp, pq, pb, pd) = (self.p(p), self.p(q), self.p(b), self.p(d));
            let longest = [pq - pp, pb - pp, pd - pp, pb - pq, pd - pq, pd - pb].into_iter().map(len).fold(0., f64::max);
            if dot(at - pp, cross(pq - pp, pb - pp)).abs() <= 1e-9 * longest.powi(3) {
                continue;
            }
            // On a contact area only a quad whose fan is well shaped: the mesher could not
            // recover thin fans there (near a sphere's pole, centres 0.05 mm from the shared
            // meridian edges, fan triangles of quality 0.25 to 0.46).
            if self.pieces[piece].tag.starts_with('~') {
                let quality = |x: Vec3, y: Vec3, z: Vec3| {
                    let squares = dot(y - x, y - x) + dot(z - y, z - y) + dot(x - z, x - z);
                    2. * 3f64.sqrt() * len(cross(y - x, z - x)) / squares
                };
                if [(q, b), (b, p), (p, d), (d, q)].iter().any(|&(u, w)| quality(self.p(u), self.p(w), at) < MIN_CONTACT_FAN_QUALITY) {
                    // Its fan would be too thin to recover, and left as it is the quad is four
                    // points on one circle, which the mesher fills with a flat tetrahedron (the
                    // ball in its cup at h 1 and 0.5 with the default tolerance: V / h³ 2.4e-17):
                    // its longest outer side inside the piece is split at its point on the
                    // surface, which leaves the quad's points off one circle.
                    let side = [(q, b), (b, p), (p, d), (d, q)]
                        .into_iter()
                        .filter(|&(u, w)| !self.segs.contains_key(&key(u, w)))
                        .max_by(|x, y| len(self.p(x.1) - self.p(x.0)).total_cmp(&len(self.p(y.1) - self.p(y.0))).then(key(y.0, y.1).cmp(&key(x.0, x.1))));
                    if let Some((u, w)) = side {
                        let m = self.split_point(u, w).ok_or_else(|| self.unsampled(u, w))?;
                        let m = self.pool.at(m);
                        if m == u || m == w {
                            return Err(self.unsampled(u, w));
                        }
                        self.split(u.min(w), u.max(w), m);
                        changed = true;
                    }
                    continue;
                }
            }
            let e = self.pool.at(at);
            if [p, q, b, d].contains(&e) {
                return Err(self.unsampled(a, c));
            }
            self.drop_tri(t1);
            self.drop_tri(t2);
            for t in [[q, b, e], [b, p, e], [p, d, e], [d, q, e]] {
                self.add_tri(t, piece);
            }
            changed = true;
        }
        Ok(changed)
    }

    /// Lawson flips on the triangles of each curved piece: a side inside one piece (not on an
    /// edge) whose two opposite angles add up to more than 180 degrees (strictly, by a relative
    /// 1e-9) is replaced by the other diagonal of its quad, when both new triangles turn as the
    /// old ones did and that diagonal is not already a side. Each opposite corner then lies
    /// inside the other triangle's circumcircle, so the side is not Delaunay; the mesher locks
    /// every side of a curved piece and recovers such a side with a point on it that it cannot
    /// move afterwards (a sphere's meridian sides near its pole: RecoveryError). A flip
    /// strictly raises the smallest angle of its quad, so the rounds end; 64 at most. The
    /// caller refines, measures and checks folds again on the flipped triangles. Returns
    /// whether anything was flipped.
    fn flip(&mut self) -> bool {
        let angle = |o: Vec3, a: Vec3, b: Vec3| {
            let (u, w) = (a - o, b - o);
            (dot(u, w) / (len(u) * len(w))).clamp(-1., 1.).acos()
        };
        // The polylines through each vertex: on a lattice piece a flip never makes a side between
        // two vertices of one polyline (a chord of an edge: three samples of a circle are not in
        // line, so such a side passes the turn test, and its triangle lies almost in the edge's
        // plane). Kernel triangles of other pieces keep the version 6 rule.
        let mut on_line: HashMap<u32, Vec<usize>> = HashMap::new();
        for (l, line) in self.lines.iter().enumerate() {
            for &v in line {
                on_line.entry(v).or_default().push(l);
            }
        }
        let chord = |b: u32, d: u32| match (on_line.get(&b), on_line.get(&d)) {
            (Some(x), Some(y)) => x.iter().any(|l| y.contains(l)),
            _ => false,
        };
        let mut flipped = false;
        // A triangle's test reads its own three points, the point across each of its sides and whether a side joins
        // its point to that one: a flip changes those only at the four points it touches. From the second round on, a
        // triangle tested already whose points and neighbours' points no flip has touched since gives the same answer
        // (no flip) and is not tested again; every flip is made as before, in the same order.
        let mut clock: u64 = 0;
        let mut touched: Vec<u64> = vec![0; self.pool.points.len()];
        let mut tested: Vec<u64> = vec![0; self.tris.len()];
        for round in 0..64 {
            let mut changed = false;
            for t in 0..self.tris.len() {
                if !self.alive[t] {
                    continue;
                }
                if round > 0 && tested.get(t).is_some_and(|&at| at > 0 && self.unmoved(t, at, &touched)) {
                    continue;
                }
                clock += 1;
                if tested.len() <= t {
                    tested.resize(t + 1, 0);
                }
                tested[t] = clock;
                for k in 0..3 {
                    if !self.alive[t] {
                        break;
                    }
                    let tri = self.tris[t];
                    let (p, q, b) = (tri[k], tri[(k + 1) % 3], tri[(k + 2) % 3]);
                    let side = key(p, q);
                    if self.segs.contains_key(&side) {
                        continue;
                    }
                    let Some(pair) = self.sides.get(&side).filter(|v| v.len() == 2) else { continue };
                    let u = if pair[0] == t { pair[1] } else { pair[0] };
                    if self.tri_piece[u] != self.tri_piece[t] {
                        continue;
                    }
                    let Some(d) = self.tris[u].into_iter().find(|&v| v != p && v != q) else { continue };
                    if d == b || self.sides.get(&key(b, d)).is_some_and(|v| !v.is_empty()) {
                        continue;
                    }
                    if self.pieces[self.tri_piece[t]].lattice.is_some() && chord(b, d) {
                        continue;
                    }
                    // A planar face's triangles come from a Delaunay triangulation in its own plane
                    // already; flipping them by angles measured on rounded points only cycles.
                    // While a face is graded its new points are joined by flips alone, with a margin far above rounding.
                    let plane = matches!(self.pieces[self.tri_piece[t]].surf, Some(Surf::Plane { .. }));
                    if plane && !self.grading {
                        continue;
                    }
                    let (pp, pq, pb, pd) = (self.p(p), self.p(q), self.p(b), self.p(d));
                    let limit = std::f64::consts::PI * (1. + if plane { 1e-6 } else { 1e-9 });
                    if angle(pb, pp, pq) + angle(pd, pp, pq) <= limit {
                        continue;
                    }
                    // the new triangles (q, b, d) and (b, p, d) turn as (p, q, b) did
                    let n = cross(pq - pp, pb - pp);
                    let n1 = cross(pb - pq, pd - pq);
                    let n2 = cross(pp - pb, pd - pb);
                    if dot(n1, n) <= 0. || dot(n2, n) <= 0. {
                        continue;
                    }
                    // A flip whose new side refine would split again is left: it only hands refine work
                    // whose new samples open the next flip, one step per round of settle (X3b at h 2:
                    // 12 triangles per round on each of two cylinders, past settle's 8 rounds).
                    if self.reopens(self.tri_piece[t], b, d) {
                        continue;
                    }
                    let piece = self.tri_piece[t];
                    self.drop_tri(t);
                    self.drop_tri(u);
                    self.add_tri([q, b, d], piece);
                    self.add_tri([b, p, d], piece);
                    clock += 1;
                    for v in [p, q, b, d] {
                        touched[v as usize] = clock;
                    }
                    changed = true;
                    flipped = true;
                }
            }
            if !changed {
                break;
            }
        }
        flipped
    }

    /// Whether no flip has touched, since `at` ([`Sampler::flip`]'s clock), a point of triangle `t` or the point across
    /// any of its sides.
    fn unmoved(&self, t: usize, at: u64, touched: &[u64]) -> bool {
        let tri = self.tris[t];
        if tri.iter().any(|&v| touched[v as usize] >= at) {
            return false;
        }
        for k in 0..3 {
            let side = key(tri[k], tri[(k + 1) % 3]);
            for &u in self.sides.get(&side).into_iter().flatten() {
                if u != t && self.tris[u].iter().any(|&v| touched[v as usize] >= at) {
                    return false;
                }
            }
        }
        true
    }

    /// Whether [`Sampler::refine`] would split a side (b, d) inside piece `piece`: longer than the size
    /// at its midpoint, or, with a curve tolerance, farther from the piece's surface than it, measured
    /// as refine measures a face's side (the chart foot of its midpoint, else the surface's sagitta).
    fn reopens(&self, piece: usize, b: u32, d: u32) -> bool {
        let (pb, pd) = (self.p(b), self.p(d));
        if len(pd - pb) > self.pieces[piece].h * (1. + 1e-9) {
            return true;
        }
        let (Some(tol), Some(surf)) = (self.sizing.tolerance, self.pieces[piece].surf) else { return false };
        let gap = match self.chart_foot(surf, b, d) {
            Some((_, q)) => Some(len(q - mid(pb, pd))),
            None => surf.sagitta(&self.cuts, pb, pd),
        };
        gap.is_some_and(|g| g > tol)
    }

    /// Samples polyline `l` again along its exact curve (a line or a circle) at equal steps
    /// between anchors: its two ends and every end of another body's polyline that lies on it, so
    /// that coincident edges of two bodies get the same samples whatever vertex each starts from.
    /// Each stretch between anchors takes as few equal steps as keep each within the size (a
    /// line: within √3/2 of the size, an even number of them, as the lattice's rows, so that a
    /// seam's samples are the rows' ends). A line's stretch that ends where another edge shorter
    /// than half its spacing ends is graded instead: its spacing there is that edge's length and
    /// grows by half the distance along, so that the face's triangles there are not slivers between
    /// the short edge and the first full step. Other curves are left as they are.
    /// The ends of other bodies' polylines that lie on line `l`'s curve, other than its own ends: where samples of
    /// another body's edge must be on it too ([`Sampler::resample`]).
    fn anchors(&self, l: usize) -> Vec<u32> {
        let line = &self.lines[l];
        let (first, last) = (line[0], *line.last().expect("a polyline has points"));
        let tol = self.pool.tol * 16.;
        let curve = self.curves[l];
        let mut others: Vec<u32> = Vec::new();
        for (j, other) in self.lines.iter().enumerate() {
            if self.line_body[j] == self.line_body[l] {
                continue;
            }
            for &v in [other[0], *other.last().expect("a polyline has points")].iter() {
                if v != first && v != last && !others.contains(&v) {
                    if let Some(on) = curve.project(&self.cuts, self.p(v)) {
                        if len(on - self.p(v)) <= tol {
                            others.push(v);
                        }
                    }
                }
            }
        }
        others
    }

    /// The length of the shortest edge other than `l` that ends at `v`: a step that starts beside a much shorter edge
    /// grows from that length rather than starting at the full step.
    fn short_end(&self, l: usize, v: u32) -> f64 {
        self.lines
            .iter()
            .enumerate()
            .filter(|&(j, other)| j != l && (other[0] == v || *other.last().expect("a polyline has points") == v))
            .map(|(_, other)| other.windows(2).map(|w| len(self.p(w[1]) - self.p(w[0]))).sum::<f64>())
            .fold(f64::INFINITY, f64::min)
    }

    /// [`Sampler::short_end`] for twin lines `l` and `j` at their common end `v`, from the lengths the kernel gave
    /// (`line_length0`) rather than the lengths now: the shorter of the two lines' own answers (each counts the other, as
    /// `short_end` does), the same whichever of the two, or of their neighbours, is sampled first.
    fn twin_short(&self, l: usize, j: usize, v: u32) -> f64 {
        let short = |me: usize| {
            self.lines
                .iter()
                .enumerate()
                .filter(|&(x, other)| x != me && (other[0] == v || *other.last().expect("a polyline has points") == v))
                .map(|(x, _)| self.line_length0.get(x).copied().unwrap_or(f64::INFINITY))
                .fold(f64::INFINITY, f64::min)
        };
        short(l).min(short(j))
    }

    /// The samples of straight line `l` between its ends `first` and `last` (either way along it), without the ends:
    /// as few equal steps between anchors (`others`) as keep each within the size `h` and `step` ([`Sampler::resample`]).
    /// `None` for a line of no length.
    #[allow(clippy::too_many_arguments)]
    fn straight_points(&self, l: usize, first: u32, last: u32, others: &[u32], h: f64, step: f64, short_a: f64, short_b: f64) -> Option<Vec<Vec3>> {
        let (a, b) = (self.p(first), self.p(last));
        let total = len(b - a);
        if total <= 0. {
            return None;
        }
        let mut at: Vec<f64> = others.iter().map(|&v| dot(self.p(v) - a, b - a) / (total * total)).filter(|&u| u > 0. && u < 1.).collect();
        // A cone's seam with no other body's samples on it: at the cone's rows.
        if let (true, Some(rows)) = (at.is_empty(), &self.line_rows[l]) {
            return Some(rows.iter().map(|&u| a + (b - a) * u).collect());
        }
        at.push(0.);
        at.push(1.);
        at.sort_by(f64::total_cmp);
        at.dedup_by(|x, y| (*x - *y).abs() < 1e-12);
        let mut out = Vec::new();
        for (i, w) in at.windows(2).enumerate() {
            let piece = (w[1] - w[0]) * total;
            let size = h.min(step);
            let spacing = size * 3f64.sqrt() / 2.;
            // Ends beside an edge shorter than half the spacing: the spacing there is that
            // edge's length and grows by GRADE of the distance along, up to the spacing.
            let ga = if i == 0 && short_a < spacing / 2. { short_a } else { f64::INFINITY };
            let gb = if i + 2 == at.len() && short_b < spacing / 2. { short_b } else { f64::INFINITY };
            if ga.is_finite() || gb.is_finite() {
                const GRADE: f64 = 0.5;
                const PARTS: usize = 4096;
                let local = |x: f64| spacing.min(ga + GRADE * x).min(gb + GRADE * (piece - x));
                // the number of steps at each point along: the integral of 1 / spacing
                let mut count = vec![0.; PARTS + 1];
                for k in 0..PARTS {
                    let (x0, x1) = (piece * k as f64 / PARTS as f64, piece * (k + 1) as f64 / PARTS as f64);
                    count[k + 1] = count[k] + (x1 - x0) * 0.5 * (1. / local(x0) + 1. / local(x1));
                }
                let n = count[PARTS].ceil().max(1.) as usize;
                let mut k = 0;
                for m in 0..n {
                    let target = count[PARTS] * m as f64 / n as f64;
                    while k < PARTS && count[k + 1] < target {
                        k += 1;
                    }
                    let f = if count[k + 1] > count[k] { (target - count[k]) / (count[k + 1] - count[k]) } else { 0. };
                    let x = piece * (k as f64 + f.clamp(0., 1.)) / PARTS as f64;
                    out.push(a + (b - a) * (w[0] + x / total));
                }
                continue;
            }
            let mut n = (piece / spacing).ceil().max(1.) as usize;
            if n > 1 && n % 2 == 1 {
                n += 1;
            }
            for k in 0..n {
                out.push(a + (b - a) * (w[0] + (w[1] - w[0]) * k as f64 / n as f64));
            }
        }
        out.remove(0);
        Some(out)
    }

    /// Twin lines `l` and `j` (`line_twin`) sampled again apart: their samples lie farther apart than the pool welds, and
    /// `share` would put both rows on both, a needle triangle at each pair. Each was graded from its neighbours' lengths
    /// as they were when it was sampled, and a neighbour sampled in between is longer (a block cut by a part, along the
    /// line where the block's top meets the part: 1e-5 to 3e-4 mm apart). Both take one row instead, made from the end
    /// that comes first by its coordinates, with the smaller step, both lines' anchors and, at each end, the shorter
    /// neighbouring edge as the kernel gave it ([`Sampler::twin_short`]): the same row whichever line or body comes first.
    fn twin_row(&mut self, l: usize, j: usize) {
        let (first, last) = (self.lines[l][0], *self.lines[l].last().expect("a polyline has points"));
        let before = |p: Vec3, q: Vec3| p.x.total_cmp(&q.x).then(p.y.total_cmp(&q.y)).then(p.z.total_cmp(&q.z)).is_le();
        let (v0, v1) = if before(self.p(first), self.p(last)) { (first, last) } else { (last, first) };
        let mut all = self.anchors(l);
        for v in self.anchors(j) {
            if !all.contains(&v) {
                all.push(v);
            }
        }
        let (h, step) = (self.line_h[l].min(self.line_h[j]), self.line_step[l].min(self.line_step[j]));
        let (s0, s1) = (self.twin_short(l, j, v0), self.twin_short(l, j, v1));
        let Some(row) = self.straight_points(l, v0, v1, &all, h, step, s0, s1) else { return };
        for x in [l, j] {
            if self.lines[x][0] == v0 {
                self.relink(x, v0, v1, row.clone());
            } else {
                self.relink(x, v1, v0, row.iter().rev().copied().collect());
            }
        }
    }

    /// Gives twin lines among `lines` that were sampled again apart one row ([`Sampler::twin_row`]); twins whose samples
    /// are the pool's same points, either way along, keep them as they are.
    fn settle_twins(&mut self, lines: &[usize]) {
        for &l in lines {
            let Some(j) = self.line_twin.get(l).copied().flatten() else { continue };
            if self.line_rows[l].is_some() || self.line_rows[j].is_some() {
                continue;
            }
            let alike = self.lines[l] == self.lines[j] || self.lines[l].iter().eq(self.lines[j].iter().rev());
            if !alike {
                self.twin_row(l, j);
            }
        }
    }

    fn resample(&mut self, l: usize) {
        let line = self.lines[l].clone();
        let (first, last) = (line[0], *line.last().expect("a polyline has points"));
        let curve = self.curves[l];
        // The other bodies' polyline ends on this curve.
        let others = self.anchors(l);
        let h = self.line_h[l];
        let new_points: Vec<Vec3> = match curve {
            Curve::Line { .. } => {
                let Some(mine) = self.straight_points(l, first, last, &others, h, self.line_step[l], self.short_end(l, first), self.short_end(l, last))
                else {
                    return;
                };
                mine
            }
            Curve::Circle { center, axis, radius } => {
                let Some(axis) = unit(axis) else { return };
                let base = center + axis * dot(self.p(first) - center, axis);
                let Some(e1) = unit(self.p(first) - base) else { return };
                let e2 = cross(axis, e1);
                let ang = |q: Vec3| {
                    let r = q - base;
                    dot(r, e2).atan2(dot(r, e1))
                };
                // The angle swept from the first point along the polyline (a closed circle sweeps a
                // whole turn), and the anchors' angles along that sweep.
                let mut swept = 0.;
                for w in line.windows(2) {
                    let mut d = ang(self.p(w[1])) - ang(self.p(w[0]));
                    while d > std::f64::consts::PI {
                        d -= 2. * std::f64::consts::PI;
                    }
                    while d < -std::f64::consts::PI {
                        d += 2. * std::f64::consts::PI;
                    }
                    swept += d;
                }
                if swept == 0. {
                    return;
                }
                let mut at: Vec<f64> = others
                    .iter()
                    .map(|&v| {
                        let a = ang(self.p(v));
                        if swept > 0. { a.rem_euclid(2. * std::f64::consts::PI) } else { -(-a).rem_euclid(2. * std::f64::consts::PI) }
                    })
                    .filter(|&a| a.abs() > 1e-12 && a.abs() < swept.abs() - 1e-12)
                    .collect();
                at.push(0.);
                at.push(swept);
                at.sort_by(|x, y| if swept > 0. { x.total_cmp(y) } else { y.total_cmp(x) });
                at.dedup_by(|x, y| (*x - *y).abs() < 1e-12);
                // The lattice's step: the size, shortened only to keep a chord within the curve
                // tolerance (l² / (8 r)), so that the rim's samples and the rows next to it agree.
                let step = match self.sizing.tolerance {
                    Some(tol) => h.min((8. * radius * tol).sqrt()),
                    None => h,
                }
                .min(self.line_step[l]);
                // At least four points per turn (a quarter turn apart at most), whatever the step: a
                // circle much shorter than the step otherwise got two points per turn, a chord through
                // the axis, on which a cylinder's side has no point to project to (a hole of 0.2 mm
                // at h 2 was refused as `surface`). The lattice's rows have as many (lattice::fill).
                let quarter = std::f64::consts::FRAC_PI_2;
                let mut out = Vec::new();
                for w in at.windows(2) {
                    let n = ((w[1] - w[0]).abs() * radius / step).ceil().max(((w[1] - w[0]).abs() / quarter - 1e-9).ceil()).max(1.) as usize;
                    for k in 0..n {
                        let t = w[0] + (w[1] - w[0]) * k as f64 / n as f64;
                        out.push(base + (e1 * t.cos() + e2 * t.sin()) * radius);
                    }
                }
                out.remove(0);
                out
            }
            Curve::Other { .. } => return,
        };
        self.relink(l, first, last, new_points)
    }

    /// Replaces polyline `l` (from `first` to `last`) with the points `new_points` between them.
    fn relink(&mut self, l: usize, first: u32, last: u32, new_points: Vec<Vec3>) {
        let line = self.lines[l].clone();
        let mut new_line = vec![first];
        new_line.extend(new_points.into_iter().map(|q| self.pool.at(q)));
        new_line.push(last);
        new_line.dedup();
        if new_line.len() < 2 || new_line[1..new_line.len() - 1].iter().any(|&v| v == first || v == last) {
            return;
        }
        for w in line.windows(2) {
            if let Some(users) = self.segs.get_mut(&key(w[0], w[1])) {
                users.retain(|&x| x != l);
                if users.is_empty() {
                    self.segs.remove(&key(w[0], w[1]));
                }
            }
        }
        for w in new_line.windows(2) {
            self.segs.entry(key(w[0], w[1])).or_default().push(l);
        }
        self.lines[l] = new_line;
    }

    /// Gives coincident edges of different bodies each other's samples: every vertex of a
    /// polyline of one body that lies on a segment of a polyline of another body, on its exact
    /// curve, is inserted into that segment. Returns whether anything was inserted.
    fn share(&mut self) -> bool {
        let tol = self.pool.tol * 16.;
        let boxes: Vec<(Vec3, Vec3, f64)> = self
            .lines
            .iter()
            .map(|l| {
                let (mut lo, mut hi) = (self.p(l[0]), self.p(l[0]));
                let mut longest: f64 = 0.;
                for w in l.windows(2) {
                    let q = self.p(w[1]);
                    lo = Vec3::new(lo.x.min(q.x), lo.y.min(q.y), lo.z.min(q.z));
                    hi = Vec3::new(hi.x.max(q.x), hi.y.max(q.y), hi.z.max(q.z));
                    longest = longest.max(len(q - self.p(w[0])));
                }
                (lo, hi, longest + tol)
            })
            .collect();
        let near = |i: usize, j: usize| {
            let (a, b) = (&boxes[i], &boxes[j]);
            let g = a.2.max(b.2);
            a.0.x <= b.1.x + g && b.0.x <= a.1.x + g && a.0.y <= b.1.y + g && b.0.y <= a.1.y + g && a.0.z <= b.1.z + g && b.0.z <= a.1.z + g
        };
        let mut inserted = false;
        for i in 0..self.lines.len() {
            for j in 0..self.lines.len() {
                if self.line_body[i] == self.line_body[j] || !near(i, j) {
                    continue;
                }
                let others: Vec<u32> = self.lines[j].clone();
                for v in others {
                    if self.lines[i].contains(&v) {
                        continue;
                    }
                    let pv = self.p(v);
                    let Some(on) = self.curves[i].project(&self.cuts, pv) else { continue };
                    if len(on - pv) > tol {
                        continue;
                    }
                    let l = &self.lines[i];
                    let found = l.windows(2).map(|w| (w[0], w[1])).find(|&(a, b)| dot(self.p(a) - pv, self.p(b) - pv) < 0.);
                    if let Some((a, b)) = found {
                        self.split(a, b, v);
                        inserted = true;
                    }
                }
            }
        }
        inserted
    }
}

thread_local! {
    /// The kernel's closest points on edges that are no line or circle (`Curve::project`), by cut body, edge and
    /// the point's bits: every sampling of a request has copies of the same cut bodies, so the answers hold for
    /// all of them; emptied when a request's samplings start.
    static ON_EDGES: std::cell::RefCell<HashMap<(usize, usize, [u64; 3]), Option<Vec3>>> = std::cell::RefCell::new(HashMap::new());
    /// The projections of points onto free-form faces (`Surf::project`), by cut body, face and the point's bits: a
    /// pure function of them for one request's cut bodies, which every sampling of one size starts from
    /// ([`Prepared`]). Emptied when the samplings of a size start ([`build`]), kept from one sampling to the next
    /// (the second asks most of the first's questions again: NIST FTC-07 rd at h 20.32, its second sampling 11.5 s
    /// with the map emptied, 6.1 s kept), and given to the third sampling made beside the second. At most
    /// [`KEPT_CAP`] entries: past it a projection is asked of the kernel each time, the same answer slower.
    static PROJECTED: std::cell::RefCell<HashMap<(usize, usize, [u64; 3]), Option<(Vec3, Vec3)>>> = std::cell::RefCell::new(HashMap::new());
    /// The kernel's outward normals of faces at points (`normal_at`), by cut body, face and the point's bits; kept
    /// and emptied as [`PROJECTED`] is.
    static NORMALS: std::cell::RefCell<HashMap<(usize, usize, [u64; 3]), Option<Vec3>>> = std::cell::RefCell::new(HashMap::new());
    /// The kernel's parameters of points on free-form faces' charts ([`Chart::uv`]), by cut body, face and the
    /// point's bits: a pure function of them, the chart being made from the face alone. Kept and emptied as
    /// [`PROJECTED`] is.
    static UVS: std::cell::RefCell<HashMap<(usize, usize, [u64; 3]), Option<[f64; 2]>>> = std::cell::RefCell::new(HashMap::new());
    /// The deviation and boundary sag of a triangle on a plane or an analytic surface (the PLC's `curved`), by its
    /// face, its corners' bits and its sides' curves: a pure function of them. Kept and emptied as [`PROJECTED`]
    /// is; a free-form face's triangles are not kept.
    static MEASURED: std::cell::RefCell<HashMap<Vec<u64>, (f64, f64)>> = std::cell::RefCell::new(HashMap::new());
    /// Whether the whole cut body gives a face a normal at a point ([`on_face`]), by cut body, face and the point's
    /// bits; kept and emptied as [`PROJECTED`] is.
    static ON_FACE: std::cell::RefCell<HashMap<(usize, usize, [u64; 3]), bool>> = std::cell::RefCell::new(HashMap::new());
}

/// The first face the sampling's pieces `named` (body, its face, the body it touches there) leave out: a face of a
/// body no piece is named after (cause `None`), or one that the replay's contacts name on one of two bodies and the
/// pieces do not, or the other way (`UNSHARED`). A mesh made of such a PLC gives a face's triangles to its
/// neighbour, or cuts the two bodies apart along a face they share, and nothing after it can tell: on NIST CTC-05 in
/// an air box the 3.7 mm² of face 4480 passed no heat.
fn misnamed(faces: &[usize], shared: &std::collections::BTreeSet<(usize, usize, usize)>, named: &[(usize, usize, Option<usize>)]) -> Option<(usize, usize, Option<&'static str>)> {
    let own: HashSet<(usize, usize)> = named.iter().map(|&(i, f, _)| (i, f)).collect();
    if let Some((i, f)) = faces.iter().enumerate().flat_map(|(i, &n)| (0..n).map(move |f| (i, f))).find(|x| !own.contains(x)) {
        return Some((i, f, None));
    }
    let touching: std::collections::BTreeSet<(usize, usize, usize)> = named.iter().filter_map(|&(i, f, j)| Some((i, f, j?))).collect();
    touching.symmetric_difference(shared).next().map(|&(i, f, _)| (i, f, Some(UNSHARED)))
}

/// The cause of an [`Unsampled`] face of a measured contact ([`super::Contact::measured`]) with a point farther from the
/// other body's face than [`super::contact_limit`] (contract version 16 section 6.3, `contact`, cause `distance`).
pub const APART: &str = "distance";

/// The distance within which the PLC takes two points for one.
pub(super) fn merge_distance(bodies: &[&kernel::Body]) -> f64 {
    (bodies.iter().map(|b| b.size()).fold(0., f64::max) * 1e-9).max(1e-9)
}

/// The cause of an [`Unsampled`] measured contact round which a body's facets do not close (contract version 16 section 6.3,
/// `contact`, cause `rim`).
pub const RIM: &str = "rim";

/// How far apart the open sides of a body's facets (`owned_facets`) run: the largest distance from the middle of one to the
/// nearest that runs against it, as the side that should close it does. `None` where every side is used once each way, so
/// that the facets close.
fn open_rim(list: &[(usize, f64)], facets: &[Vec<Vec<u32>>], points: &[Vec3]) -> Option<f64> {
    let mut uses: std::collections::BTreeMap<(u32, u32), i32> = std::collections::BTreeMap::new();
    for &(f, sign) in list {
        for ring in &facets[f] {
            for (k, &a) in ring.iter().enumerate() {
                let b = ring[(k + 1) % ring.len()];
                *uses.entry(key(a, b)).or_default() += if (a < b) == (sign > 0.) { 1 } else { -1 };
            }
        }
    }
    // each open side in the direction its facet uses it
    let at = |v: u32| points[v as usize];
    let open: Vec<(Vec3, Vec3)> = uses.into_iter().filter(|&(_, n)| n != 0).map(|((a, b), n)| if n > 0 { (at(a), at(b)) } else { (at(b), at(a)) }).collect();
    if open.is_empty() {
        return None;
    }
    let to = |p: Vec3, (a, b): (Vec3, Vec3)| {
        let along = b - a;
        len(a + along * (dot(p - a, along) / dot(along, along)).clamp(0., 1.) - p)
    };
    let nearest = open.iter().map(|&(a, b)| {
        let against = open.iter().filter(|&&(c, d)| dot(b - a, d - c) < -0.5 * len(b - a) * len(d - c));
        against.map(|&side| to((a + b) / 2., side)).fold(f64::INFINITY, f64::min)
    });
    Some(nearest.filter(|d| d.is_finite()).fold(0., f64::max))
}

/// How far apart face `one` and face `other` (body, face) are at each of `points`: from the point's foot on the one surface
/// to its foot on the other. A point on an edge can lie off both faces alike (an imported file's edges do, by up to its
/// tolerance), and its feet are then one point if the surfaces are one; between two surfaces, however near the middle, its
/// feet are as far apart as they are. The feet are the kernel's on the faces' whole surfaces.
///
/// Beside one of the surfaces, a hair past the side of its domain, a point has no foot there: a point of the rim, where two
/// edges that are one may lie as far apart as the bodies' edges are uncertain. The nearest points of the two faces, on
/// their rims, are taken there, and count as one within the larger edge tolerance.
fn surfaces_apart(bodies: &[&kernel::Body], one: (usize, usize), other: (usize, usize), points: &[Vec3]) -> Result<Vec<f64>, String> {
    let feet = |(k, f): (usize, usize)| -> Result<Vec<Option<Vec3>>, String> {
        let form = bodies[k].ops_body().ok_or("a contact face cannot be measured")?;
        let (ops, order) = &*form;
        let id = solidcore_ops::order::face(order, f).map_err(|e| e.to_string())?;
        let at: Vec<solidcore::Point3> = points.iter().map(|p| solidcore::Point3::new(p.x, p.y, p.z)).collect();
        // a list of none or one point each: the answer has to be one the kernel's session can carry
        let found: Vec<Vec<[f64; 3]>> = solidcore_ops::session::with_body("contact feet", ops, |k, b| {
            let feet = solidcore::query::face_surface_feet(k, b, id, &at)?;
            Ok(feet.into_iter().map(|f| f.into_iter().map(|f| [f.point.x, f.point.y, f.point.z]).collect()).collect())
        })
        .map_err(|e| format!("a contact face cannot be measured: {e}"))?;
        Ok(found.into_iter().map(|f| f.first().map(|q| Vec3::new(q[0], q[1], q[2]))).collect())
    };
    let uncertain = bodies[one.0].ray_tolerance().max(bodies[other.0].ray_tolerance());
    points
        .iter()
        .zip(feet(one)?.into_iter().zip(feet(other)?))
        .map(|(&p, feet)| match feet {
            (Some(a), Some(b)) => Ok(len(a - b)),
            _ => {
                let away = len(super::onto_face(bodies[one.0], one.1, p)? - super::onto_face(bodies[other.0], other.1, p)?);
                Ok(if away <= uncertain { 0. } else { away })
            }
        })
        .collect()
}

/// The first measured contact piece whose face is not the other body's, and the largest distance between the two
/// ([`surfaces_apart`]): at its triangles' corners, and with `between` also at their centres, moved onto the piece's face.
/// That the points lie on the faces themselves, not beyond their trims, is what the contact's equal areas say.
fn apart(s: &Sampler, bodies: &[&kernel::Body], between: bool) -> Result<Option<Unsampled>, String> {
    let limit = super::contact_limit(bodies);
    for (piece, p) in s.pieces.iter().enumerate() {
        let Some(partner) = p.partner else { continue };
        let tris: Vec<[u32; 3]> = (0..s.tris.len()).filter(|&t| s.alive[t] && s.tri_piece[t] == piece).map(|t| s.tris[t]).collect();
        let corners: std::collections::BTreeSet<u32> = tris.iter().flatten().copied().collect();
        let mut points: Vec<Vec3> = corners.into_iter().map(|v| s.p(v)).collect();
        if let (true, Some(surf)) = (between, p.surf) {
            points.extend(tris.iter().filter_map(|t| surf.project(&s.cuts, (s.p(t[0]) + s.p(t[1]) + s.p(t[2])) / 3.)).map(|(q, _)| q));
        }
        let far = surfaces_apart(bodies, p.face, partner, &points)?.into_iter().fold(0., f64::max);
        if far > limit {
            return Ok(Some(Unsampled(p.face.0, p.face.1, Some(APART), Some(OffSurface { distance: far, edge_faces: vec![p.face, partner] }))));
        }
    }
    Ok(None)
}

/// The place in its contact's `faces` (`pairs`, by the two bodies) of the pair that a piece of face `own` (body, face) lies
/// on with body `j`, the piece's point being `p`: the only pair that has the face, else that of the other body's face at
/// the point ([`faces_at`], as the contact's own pieces were named), or the only one of the pairs' faces the point lies
/// on. `None` where that leaves no pair, or more than one: the caller refuses the face.
fn pair_at(
    pairs: &std::collections::BTreeMap<(usize, usize), Vec<(usize, usize)>>,
    bodies: &[&kernel::Body],
    (i, face): (usize, usize),
    j: usize,
    p: Vec3,
    tol: f64,
) -> Option<usize> {
    let of: Vec<(usize, usize)> = pairs.get(&(i, j))?.iter().enumerate().filter(|(_, pair)| pair.0 == face).map(|(at, pair)| (at, pair.1)).collect();
    if let [(at, _)] = of[..] {
        return Some(at);
    }
    let nearest = faces_at(bodies[j], &[Some(p)], tol)[0];
    if let Some(&(at, _)) = of.iter().find(|(_, g)| Some(*g) == nearest) {
        return Some(at);
    }
    let mut on = of.iter().filter(|(_, g)| matches!(bodies[j].face_normal_at(*g, p), Ok(Some(_))));
    match (on.next(), on.next()) {
        (Some(&(at, _)), None) => Some(at),
        _ => None,
    }
}

/// The cause of an [`Unsampled`] face whose contact the sampling and the replay's contacts do not agree on: refused as
/// a contact that cannot be computed (contract version 6 section 8, `contact`), with the face.
pub const UNSHARED: &str = "unshared";

/// The most entries each of [`PROJECTED`], [`NORMALS`], [`UVS`], [`MEASURED`] and [`ON_FACE`] keeps (tens of MB at most); past it a
/// question is asked of the kernel (a triangle measured) each time, the same answer slower. The corpus requests keep
/// a few thousand kernel answers and as many measures as triangles.
const KEPT_CAP: usize = 1 << 18;

/// Empties the kernel answers kept across samplings ([`PROJECTED`], [`NORMALS`], [`UVS`]).
fn forget_kernel_answers() {
    PROJECTED.with(|m| m.borrow_mut().clear());
    NORMALS.with(|m| m.borrow_mut().clear());
    UVS.with(|m| m.borrow_mut().clear());
    MEASURED.with(|m| m.borrow_mut().clear());
    ON_FACE.with(|m| m.borrow_mut().clear());
    FACE_BODIES.with(|m| m.borrow_mut().clear());
}

/// Whether the whole cut body `cut` (body `body` of the sampling) gives face `face` a normal at `q`: the point lies on
/// the face. Each query copies the whole body for its rollback (13.6 ms on a 663-face part); the answer is kept
/// ([`ON_FACE`]). The whole body is asked, not the face alone, whose answer can differ in the last bits.
fn on_face(cut: &kernel::Body, body: usize, face: usize, q: Vec3) -> bool {
    let key = (body, face, [q.x.to_bits(), q.y.to_bits(), q.z.to_bits()]);
    if let Some(known) = ON_FACE.with(|m| m.borrow().get(&key).copied()) {
        return known;
    }
    let found = matches!(cut.face_normal_at(face, q), Ok(Some(_)));
    ON_FACE.with(|m| {
        let mut m = m.borrow_mut();
        if m.len() < KEPT_CAP {
            m.insert(key, found);
        }
    });
    found
}

/// Study only (claude/cad20-curve-sampling-study, not for landing): whether OPENPHYSICS_CAD_STUDY_CYL_STRIP asks the
/// narrow-band rule of planes to run on cylinder faces on their lattice too.
fn study_cyl_strip() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("OPENPHYSICS_CAD_STUDY_CYL_STRIP").is_some())
}

/// Whether [`PROJECTED`] is emptied at each sampling as before (`OPENPHYSICS_CAD_TEST_SAMPLING_CACHE_OFF`: for
/// tests only, which compare a request's answer with the map kept and emptied).
fn projections_per_sampling() -> bool {
    std::env::var_os("OPENPHYSICS_CAD_TEST_SAMPLING_CACHE_OFF").is_some()
}

/// The kernel's outward normal of face `face` of `cut` at `q` (`None` off the face or where it has
/// none), asked once per point and face in a sampling: each query copies the whole body for its
/// rollback.
fn normal_at(cut: &kernel::Body, body: usize, face: usize, q: Vec3) -> Option<Vec3> {
    let key = (body, face, [q.x.to_bits(), q.y.to_bits(), q.z.to_bits()]);
    if let Some(known) = NORMALS.with(|m| m.borrow().get(&key).copied()) {
        return known;
    }
    let found = match face_body(cut, body, face) {
        Some(one) => one.face_normal_at(0, q).ok().flatten(),
        None => cut.face_normal_at(face, q).ok().flatten(),
    };
    NORMALS.with(|m| {
        let mut m = m.borrow_mut();
        if m.len() < KEPT_CAP {
            m.insert(key, found);
        }
    });
    found
}

thread_local! {
    /// Each free-form face asked, copied once into a body of its own (`face_body`), by cut body and face; kept and
    /// emptied as [`PROJECTED`] is, on its own thread (the third sampling made beside the second makes its own).
    static FACE_BODIES: std::cell::RefCell<HashMap<(usize, usize), Option<std::rc::Rc<kernel::Body>>>> = std::cell::RefCell::new(HashMap::new());
}

/// The fewest faces of a cut body whose free-form faces are asked alone ([`face_body`]). The kernel's
/// answer on the copy is the same point to within a few units in the last place, not to the bit: the
/// search starts from trees over the whole body. A smaller body keeps the whole body's answer, so its
/// replies are as before; its copies cost little to make and save little (a query copies the body,
/// 13.6 ms a call at 663 faces, about 2 µs a face).
pub(crate) const FACE_COPY_FACES: usize = 400;

/// Face `face` of `cut` alone: a body of one open shell holding that face, with its surface, its
/// loops and their edges and vertices as `cut` has them. A kernel query copies the whole body it
/// asks for its rollback, so the face's own body is asked in its place. `None` when the kernel
/// refuses the copy; the whole body is asked then.
fn face_body(cut: &kernel::Body, body: usize, face: usize) -> Option<std::rc::Rc<kernel::Body>> {
    if cut.face_count() < FACE_COPY_FACES {
        return None;
    }
    let key = (body, face);
    if let Some(known) = FACE_BODIES.with(|m| m.borrow().get(&key).cloned()) {
        return known;
    }
    let made = face_alone(cut, face).map(std::rc::Rc::new);
    FACE_BODIES.with(|m| m.borrow_mut().insert(key, made.clone()));
    made
}

/// The body of face `face` of `cut` alone ([`one_face_record`]); `None` when the kernel refuses it.
pub(crate) fn face_alone(cut: &kernel::Body, face: usize) -> Option<kernel::Body> {
    kernel::shared_brep_record(cut).ok().and_then(|r| one_face_record(&r, face)).and_then(|r| kernel::Body::from_record(r).ok())
}

/// The outward normal of face `face` of `body` at `q`, asked of the face alone ([`face_alone`]); `None` where the kernel
/// refuses that body. It is made once in a request for a face of a body or of its clones: the kernel fits a face's trims at
/// the first question about its normals, up to 0.3 s on an imported part, and the face's own body keeps the fit for the
/// next. It is asked for normals only: what the kernel answers to others can depend, in the last digits, on those before.
pub(crate) fn normal_alone(body: &kernel::Body, face: usize, q: Vec3) -> Option<Option<Vec3>> {
    type Faces = HashMap<usize, Option<std::sync::Arc<kernel::Body>>>;
    // each body held, so that its record stays where it is
    static MADE: std::sync::Mutex<Vec<(kernel::Body, Faces)>> = std::sync::Mutex::new(Vec::new());
    let of_body = |ask: &dyn Fn(&mut Faces) -> Option<Option<std::sync::Arc<kernel::Body>>>| {
        let mut made = MADE.lock().unwrap_or_else(std::sync::PoisonError::into_inner);
        let at = made.iter().position(|(b, _)| std::ptr::eq(b.record(), body.record())).unwrap_or_else(|| {
            made.push((body.clone(), Faces::new()));
            made.len() - 1
        });
        ask(&mut made[at].1)
    };
    let one = of_body(&|faces| faces.get(&face).cloned()).or_else(|| {
        let one = face_alone(body, face).map(std::sync::Arc::new);
        of_body(&|faces| Some(faces.entry(face).or_insert_with(|| one.clone()).clone()))
    })??;
    Some(one.face_normal_at(0, q).ok().flatten())
}

/// The record of face `face` of `r` alone (see [`face_body`]), in the record's canonical order:
/// edges as its loops first use them (each loop walked from its last use to its first when the
/// shell uses the face reversed), each edge used by this face only; then vertices as those edges
/// first reach them (start, then end), then the vertex loops' vertices.
fn one_face_record(r: &kernel::api::record::brep::Brep, face: usize) -> Option<kernel::api::record::brep::Brep> {
    use kernel::api::record::brep::{Brep, EdgeUseRef, Loop, OrientedFace, Region, Shell};
    let forward = r.shells.iter().find_map(|s| match s {
        Shell::Faces { faces, .. } => faces.iter().find(|o| o.face as usize == face).map(|o| o.forward),
        _ => None,
    })?;
    let mut one = r.faces.get(face)?.clone();
    let mut edges = Vec::new();
    let mut edge_at: HashMap<u32, u32> = HashMap::new();
    for (l, lp) in one.loops.iter_mut().enumerate() {
        let Loop::Edges { edges: uses } = lp else { continue };
        let walk: Vec<usize> = if forward { (0..uses.len()).collect() } else { (0..uses.len()).rev().collect() };
        for k in walk {
            let used = &mut uses[k];
            let at = match edge_at.get(&used.edge) {
                Some(&at) => at,
                None => {
                    let mut e = r.edges.get(used.edge as usize)?.clone();
                    e.uses.clear();
                    edges.push(e);
                    let at = u32::try_from(edges.len() - 1).ok()?;
                    edge_at.insert(used.edge, at);
                    at
                }
            };
            edges[at as usize].uses.push(EdgeUseRef {
                face: 0,
                r#loop: u32::try_from(l).ok()?,
                position: u32::try_from(k).ok()?,
                upper: !used.forward,
            });
            used.edge = at;
        }
    }
    let mut vertices = Vec::new();
    let mut vertex_at: HashMap<u32, u32> = HashMap::new();
    let mut vertex = |v: u32| -> Option<u32> {
        if let Some(&at) = vertex_at.get(&v) {
            return Some(at);
        }
        vertices.push(r.vertices.get(v as usize)?.clone());
        let at = u32::try_from(vertices.len() - 1).ok()?;
        vertex_at.insert(v, at);
        Some(at)
    };
    for e in &mut edges {
        e.vertices = [vertex(e.vertices[0])?, vertex(e.vertices[1])?];
    }
    for lp in &mut one.loops {
        if let Loop::Vertex { vertex: v } = lp {
            *v = vertex(*v)?;
        }
    }
    Some(Brep {
        version: r.version,
        tolerance: r.tolerance,
        regions: vec![Region { shells: vec![0], void: false }],
        shells: vec![Shell::Faces { faces: vec![OrientedFace { face: 0, forward }], wires: Vec::new() }],
        faces: vec![one],
        edges,
        vertices,
    })
}

/// What the sampling asks of one body and its neighbours before any point is shared: each body's is its own,
/// whatever the others give ([`cut_with_neighbours`]).
#[derive(Clone)]
struct Cut {
    /// The body with its faces cut at every contact outline.
    cut: kernel::Body,
    /// The bodies it touches, in the order of the contacts.
    neighbours: Vec<usize>,
    /// Per face of `cut`: a point inside it, with the face's normal there when the search found one.
    found: Vec<Option<(Vec3, Option<Vec3>)>>,
    /// Per face of `cut`: the face of the body it is a piece of.
    originals: Vec<Option<usize>>,
    /// Per neighbour: whether their contact is of whole faces (`Contact::whole`), which says itself that the faces
    /// it names face each other.
    paired: Vec<bool>,
    /// Per neighbour, per face of `cut`: whether the face's point lies on the neighbour's boundary.
    on_boundary: Vec<Vec<bool>>,
    /// Of a cut kept from an earlier request: the areas of its faces measured then ([`face_area`]).
    areas: Vec<Option<f64>>,
}

/// The areas of `body`'s faces that are measured already, by it or, before it was kept, as `areas` says.
pub fn measured_areas(body: &kernel::Body, areas: &[Option<f64>]) -> Vec<Option<f64>> {
    let known = |f: usize| body.has_kept_face_area(f) || areas.get(f).copied().flatten().is_some();
    (0..body.face_count()).map(|f| if known(f) { face_area(body, areas, f) } else { None }).collect()
}

/// Whether a body that a contact may have cut is `body` as it was.
fn same_body(cut: &kernel::Body, body: &kernel::Body) -> bool {
    body.size().to_bits() == cut.size().to_bits() && body.record() == cut.record()
}

/// The area of face `f` of `cut`, or the one measured by an earlier request. A body moved by a placement has the areas
/// measured before the move, which can differ from its own in the last bits.
fn face_area(cut: &kernel::Body, areas: &[Option<f64>], f: usize) -> Option<f64> {
    areas.get(f).copied().flatten().or_else(|| cut.face_area(f).ok().flatten())
}

/// The face of `body` that each face of `cut`, `body` as its neighbours were `imprinted` on it, is a piece of, by its
/// point: the face the point lies on ([`faces_at`]). The point can lie on the face's edge with a tangent neighbour, at
/// distance 0 from both, and be found on the neighbour: the kernel finds every point inside a face whose boundary does
/// not close off that face, and a corner of its mesh is taken then (NIST FTC-11 (AP242 edition 2): half-cylinder face
/// 1227 and plane 1226, so that the PLC had no face 1227). A body no neighbour was imprinted on has its own faces; a
/// piece of an imprinted one lies on the face with its surface.
fn originals(cut: &kernel::Body, body: &kernel::Body, points: &[Option<Vec3>], tol: f64, imprinted: bool) -> Vec<Option<usize>> {
    if !imprinted {
        // the kernel is not asked: its first question about a face costs up to 0.3 s on an imported part
        return points.iter().enumerate().map(|(f, p)| p.map(|_| f)).collect();
    }
    faces_under(cut, body, points, tol)
}

/// The face of `body` that each face of `cut` lies on at its point: [`faces_at`]'s, or, where that is on another surface
/// than the face of `cut` (a tangent neighbour, at distance 0 too), the one face of `body` on its surface there.
pub(super) fn faces_under(cut: &kernel::Body, body: &kernel::Body, points: &[Option<Vec3>], tol: f64) -> Vec<Option<usize>> {
    let mut found = faces_at(body, points, tol);
    for (f, p) in points.iter().enumerate() {
        let Some(p) = *p else { continue };
        if found[f].is_some_and(|o| super::same_surface(cut, f, body, o, tol) == Some(false)) {
            let mut own = (0..body.face_count())
                .filter(|&g| super::same_surface(cut, f, body, g, tol) == Some(true) && matches!(body.face_normal_at(g, p), Ok(Some(_))));
            if let (Some(g), None) = (own.next(), own.next()) {
                found[f] = Some(g);
            }
        }
    }
    found
}

/// The fewest neighbours cutting a body for which those apart from one another cut it as one tool. Fewer cut one after
/// another, as in every document recorded before, whose replies are kept to the byte; past it a joined tool can only
/// list a curved contact's facets in another order (a package of 81 round bumps), never change them.
const TOGETHER_FROM: usize = 64;

/// `body` imprinted with each group of `together` joined as one tool, then with each other body of `tools` in turn, and
/// whether any of them cut it, or any did `before`. `together` lists positions of `tools` pairwise apart (`apart_groups`).
fn imprinted_in_turn((body, before): (&kernel::Body, bool), bodies: &[&kernel::Body], tools: &[usize], together: &[Vec<usize>]) -> Result<(kernel::Body, bool), String> {
    let (mut cut, mut imprinted) = (body.clone(), before);
    let mut by = |tool: &kernel::Body| -> Result<(), String> {
        let tool = tool.smlib().map_err(|e| e.to_string())?;
        if let Some(next) = cut.smlib().map_err(|e| e.to_string())?.imprint(&tool).map_err(|e| e.to_string())? {
            cut = kernel::body_from_smlib(&next).map_err(|e| e.to_string())?;
            imprinted = true;
        }
        Ok(())
    };
    for group in together {
        if super::forced_group_failure() {
            return Err("a grouped imprint failed (forced)".into());
        }
        let members: Vec<kernel::Body> = group.iter().map(|&j| bodies[j].clone()).collect();
        by(&kernel::join_apart(&members).map_err(|e| e.to_string())?.ok_or("tools that cannot be joined")?)?;
    }
    for &j in tools.iter().filter(|j| !together.iter().any(|g| g.contains(j))) {
        by(bodies[j])?;
    }
    Ok((cut, imprinted))
}

/// [`Cut`] of body `i`, with points on a body's boundary within `tol`.
fn cut_with_neighbours(bodies: &[&kernel::Body], meeting: &Meeting, i: usize, tol: f64) -> Result<Cut, String> {
    let body = bodies[i];
    let neighbours: Vec<usize> = meeting
        .contacts
        .iter()
        .filter_map(|c| if c.a == i { Some(c.b) } else if c.b == i { Some(c.a) } else { None })
        .collect();
    // The body imprinted with each body it touches, in turn: its faces cut at every contact
    // outline. A contact made of whole faces (version 16 section 6.3: a region and a body it was cut
    // from, `Contact::whole`) has no outline inside a face, so imprinting would cut nothing there.
    let whole: Vec<usize> = meeting
        .contacts
        .iter()
        .filter(|c| c.whole && (c.a == i || c.b == i))
        .map(|c| if c.a == i { c.b } else { c.a })
        .collect();
    // One tool after another: a run of neighbours joined into one tool cuts the same pieces, but the last bits of
    // some points, and with them some triangles, came out otherwise (a stack of 38 bodies with overhanging pads).
    // Each imprint walks the whole body as cut so far, so the time grows as the square of the neighbours (196 blocks
    // on a plate: 9 s): from `TOGETHER_FROM` neighbours on, those apart from one another cut as one tool.
    let tools: Vec<usize> = neighbours.iter().copied().filter(|j| !whole.contains(j)).collect();
    let together = if tools.len() < TOGETHER_FROM { Vec::new() } else { super::apart_groups(bodies, &tools) };
    // The first of them cut the body when its contact was found: that body is taken as it was made then, with its faces'
    // points where no other tool cuts it.
    let first = tools.first().filter(|_| together.is_empty()).and_then(|&j| meeting.imprints.get(&(i, j)));
    let (cut, imprinted) = match first {
        Some(first) => imprinted_in_turn((&first.cut, first.made), bodies, &tools[1..], &[]),
        None => match imprinted_in_turn((body, false), bodies, &tools, &together) {
            // a kernel failure on a joined tool: one tool after another decides
            Err(_) if !together.is_empty() => imprinted_in_turn((body, false), bodies, &tools, &[]),
            done => done,
        },
    }?;
    // Each neighbour's exact box, grown by more than either tolerance: a point outside it is not on
    // that body's boundary, so the neighbour is not asked about it, and it is asked about the points
    // inside in one call (a body with hundreds of neighbours asked every one of them for every piece,
    // one point at a time).
    let near: Vec<Option<_>> = neighbours
        .iter()
        .map(|&j| bodies[j].exact_bounds().ok().map(|b| b.inflated(tol.max(4. * bodies[j].tolerance()))))
        .collect();
    // A body cut here, or one that touches nothing, was asked nothing yet; one whose contacts came from its construction
    // was asked about every face.
    let found = match first.filter(|_| tools.len() == 1) {
        Some(first) => first.points.clone(),
        None if imprinted || neighbours.is_empty() => super::face_points_normals_apart(&cut, true)?,
        None => super::face_points_normals(&cut, true)?,
    };
    let points: Vec<Option<Vec3>> = found.iter().map(|p| p.map(|(q, _)| q)).collect();
    // Every piece's face of the original body in one query (`faces_at`, as `face_at` answers
    // each point; one call per point made the body's kernel form again each time).
    let originals = originals(&cut, body, &points, tol, imprinted);
    // Which points lie on each neighbour's boundary: the points inside its box, asked in one call.
    let mut on_boundary: Vec<Vec<bool>> = vec![vec![false; points.len()]; neighbours.len()];
    for (k, &j) in neighbours.iter().enumerate() {
        // A contact of whole faces (`Contact::whole`) names this body's faces that lie on the neighbour, the
        // whole of each and nothing else, so a point is on its boundary exactly where its face is one of them.
        let named: Option<Vec<usize>> = meeting.contacts.iter().find(|c| c.whole && ((c.a, c.b) == (i, j) || (c.a, c.b) == (j, i))).map(|c| {
            (if c.a == i { &c.pieces_a } else { &c.pieces_b }).iter().map(|p| p.face).collect()
        });
        if let Some(named) = named {
            for (f, original) in originals.iter().enumerate() {
                on_boundary[k][f] = points[f].is_some() && original.is_some_and(|o| named.contains(&o));
            }
            continue;
        }
        let inside: Vec<(usize, Vec3)> = points
            .iter()
            .enumerate()
            .filter_map(|(f, p)| p.filter(|p| near[k].is_none_or(|b| b.contains(*p))).map(|p| (f, p)))
            .collect();
        if inside.is_empty() {
            continue;
        }
        let classes = bodies[j].classify_points(&inside.iter().map(|(_, p)| *p).collect::<Vec<_>>());
        match classes {
            Ok(classes) => {
                for ((f, _), class) in inside.iter().zip(classes) {
                    on_boundary[k][*f] = matches!(class, kernel::PointClass::OnBoundary);
                }
            }
            // a batch the kernel refuses is asked a point at a time, as before
            Err(_) => {
                for (f, p) in &inside {
                    on_boundary[k][*f] = matches!(bodies[j].classify_point(*p), Ok(kernel::PointClass::OnBoundary));
                }
            }
        }
    }
    let paired = neighbours.iter().map(|j| whole.contains(j)).collect();
    Ok(Cut { cut, neighbours, found, originals, on_boundary, paired, areas: Vec::new() })
}

/// Per body, per neighbour, per face of its cut whose point lies on the neighbour's boundary: the neighbour's
/// outward normal there, on the face `face_at` gives. Each neighbour is asked once, about the points of every body
/// that touches it: one call per point made the kernel form of an underfill again for each of its bumps.
fn normals_against(bodies: &[&kernel::Body], cuts: &[Result<Cut, String>], tol: f64) -> Vec<Vec<Vec<Option<Vec3>>>> {
    let mut asked: Vec<Vec<(usize, usize, usize, Vec3)>> = vec![Vec::new(); bodies.len()];
    let mut out: Vec<Vec<Vec<Option<Vec3>>>> = Vec::with_capacity(cuts.len());
    for (i, cut) in cuts.iter().enumerate() {
        let Ok(cut) = cut else {
            out.push(Vec::new());
            continue;
        };
        out.push(vec![vec![None; cut.found.len()]; cut.neighbours.len()]);
        for (k, &j) in cut.neighbours.iter().enumerate() {
            for (f, p) in cut.found.iter().enumerate() {
                if let (true, Some((p, _))) = (cut.on_boundary[k][f], p) {
                    asked[j].push((i, k, f, *p));
                }
            }
        }
    }
    let answers = super::each_at_once(bodies.len(), |j| {
        let points: Vec<Vec3> = asked[j].iter().map(|a| a.3).collect();
        let faces = nearest_faces(bodies[j], &points, tol);
        // a body of many faces is asked for each face's normals through that face alone ([`face_body`]'s reason)
        let many = bodies[j].face_count() >= FACE_COPY_FACES;
        let normal = |f: usize, p: Vec3| {
            let alone = if many { normal_alone(bodies[j], f, p) } else { None };
            alone.unwrap_or_else(|| bodies[j].face_normal_at(f, p).ok().flatten())
        };
        faces.iter().zip(&points).map(|(f, &p)| f.and_then(|f| normal(f, p))).collect::<Vec<_>>()
    });
    for (asked, answers) in asked.iter().zip(answers) {
        for (&(i, k, f, _), n) in asked.iter().zip(answers) {
            out[i][k][f] = n;
        }
    }
    out
}

/// `body.face_at(p, tol)` of each point, in one query: the nearest face within `tol` by the kernel's distance, the
/// first of equals (unlike [`faces_at`], which ranks the faces of a piece by their surfaces).
fn nearest_faces(body: &kernel::Body, points: &[Vec3], tol: f64) -> Vec<Option<usize>> {
    let batch = (points.len() > 1 && points.iter().all(|p| p.is_finite())).then(|| body.ops_body()).flatten().and_then(|form| {
        let (ops, order) = &*form;
        ops.face_distances_within(order, &points.iter().map(|p| [p.x, p.y, p.z]).collect::<Vec<_>>(), tol).ok()
    });
    let Some(dists) = batch else { return points.iter().map(|&p| body.face_at(p, tol)).collect() };
    (0..points.len())
        .map(|j| {
            let near = dists.iter().enumerate().filter_map(|(f, row)| row.get(j).copied().flatten().filter(|&d| d <= tol).map(|d| (d, f)));
            near.min_by(|a, b| a.0.total_cmp(&b.0)).map(|(_, f)| f)
        })
        .collect()
}

/// The PLC version 2 of the model's bodies (`ids[i]`, `bodies[i]`, each with its face names
/// `name(body, kernel face)`), with the contact areas of its meeting imprinted and shared: what `pre` holds.
pub fn build(
    ids: &[&str],
    bodies: &[&kernel::Body],
    pre: &Prepared,
    name: &dyn Fn(usize, usize) -> String,
    sizing: Sizing,
) -> Result<Result<Value, Unsampled>, Error> {
    // The faces sampled as before. Where that refuses a sphere face (`surface`, its kernel triangles folded
    // across an edge: NIST CTC-04 face 14302, a concave corner of three fillets whose kernel points lie in a
    // cluster up to 0.16 mm outside the face), the model is sampled again with that face seeded from its edge
    // samples and the kernel's points on it alone (`Relay::seed`), together with every other sphere face that
    // sampling found with a turned triangle (`Relay::folded`: NIST CTC-02, ten like corners), as long as each
    // sampling refuses another such face. Then, only where a cone or sphere face has a triangle under the
    // lattice's smallest angle (which cad_mesh refuses: version 9 section 7), the model is sampled again, those
    // faces laid at their boundary's spacing; where one still has such a triangle, again with their rims sampled
    // alike. The first sampling that leaves no such face is the answer; failing that, the one before, so a model
    // is answered as before unless a face it refused is now sampled. Which samplings are made follows from their
    // answers alone, never from the clock, so a request always gets the same answer: a sampling these rules call
    // for starts only with the time for it left ([`time_for_another`]), and without that time the request is
    // refused by name ([`out_of_time`]) rather than answered with the sampling before (a refusal, or a PLC with a
    // face cad_mesh refuses), which a busier machine would then give where a quiet one meshed (NIST FTC-07 rd at
    // h 20.32: two PLCs by the time taken; CTC-04 rd refused when busy).
    //
    // What every sampling below starts from and no relay changes, `pre`: each body cut at its contact outlines, with a
    // point and normal in each face, and the normals across each contact, made once for every size and given to each
    // sampling (their own copies of the same bodies) rather than made again for it.
    let timing = std::env::var_os("OPENPHYSICS_CAD_TIMING").is_some();
    // the kernel's answers for this size's samplings start empty
    forget_kernel_answers();
    ON_EDGES.with(|m| m.borrow_mut().clear());
    let mut tries = 0usize;
    // the longest sampling so far: another starts only with RETRY_FACTOR times that left of the request's time
    // ([`time_for_another`])
    let longest = std::cell::Cell::new(std::time::Duration::ZERO);
    let mut attempt = |relay: &Relay| -> Result<Result<Value, Unsampled>, Error> {
        let at = std::time::Instant::now();
        tries += 1;
        let out = build_with(ids, bodies, name, sizing, relay, pre);
        longest.set(longest.get().max(at.elapsed()));
        // a sampling stopped for time: the request is refused for time, whatever samplings came before
        if let Ok(Err(Unsampled(_, _, Some(OUT_OF_TIME), _))) = &out {
            return Err(out_of_time());
        }
        if timing {
            let answer = match &out {
                Ok(Ok(_)) => "sampled".to_string(),
                Ok(Err(u)) => format!("refused at face {} of body {}", u.1, u.0),
                Err(_) => "failed".to_string(),
            };
            eprintln!(
                "sampling {tries} (laid again {}, rims {}, seeded {}): {:.3} s, {answer}, kernel answers kept {} {} {}",
                relay.faces.len(),
                relay.rims.len(),
                relay.seed.len(),
                at.elapsed().as_secs_f64(),
                PROJECTED.with(|m| m.borrow().len()),
                NORMALS.with(|m| m.borrow().len()),
                UVS.with(|m| m.borrow().len())
            );
        }
        out
    };
    let mut seed: HashSet<String> = HashSet::new();
    let first_relay = Relay::default();
    let plain = attempt(&first_relay)?;
    // the sphere faces with a turned triangle in the last sampling, seeded together with the face it refused
    // (NIST CTC-02: ten like sphere corners, each with one turned kernel triangle)
    let mut folded = first_relay.folded.take();
    let mut seeded: Option<Result<Value, Unsampled>> = None;
    let mut seedings = 0;
    loop {
        let Err(Unsampled(k, f, None, ..)) = seeded.as_ref().unwrap_or(&plain) else { break };
        let (k, f) = (*k, *f);
        // only a sphere face is seeded again: another refused face would be sampled the same way again
        let sphere = matches!(
            kernel::face_surface_kind(bodies[k], f),
            kernel::FaceSurfaceKind::Analytic(kernel::FaceSurface::Sphere { .. })
        );
        if !sphere {
            break;
        }
        if seedings >= SEED_TRIES || seed.contains(&name(k, f)) {
            break;
        }
        if !time_for_another(longest.get()) {
            return Err(out_of_time());
        }
        seed.insert(name(k, f));
        seed.extend(std::mem::take(&mut folded));
        seedings += 1;
        let relay = Relay { seed: seed.clone(), ..Relay::default() };
        let again = attempt(&relay)?;
        folded = relay.folded.take();
        let next = match &again {
            Ok(_) => true,
            Err(Unsampled(k2, f2, None, ..)) => (*k2, *f2) != (k, f),
            Err(_) => false,
        };
        if !next {
            break;
        }
        seeded = Some(again);
    }
    // the first sampling's own answer unless a seeding made the model sampled
    let first = match seeded {
        Some(Ok(plc)) => Ok(plc),
        _ => {
            seed.clear();
            plain
        }
    };
    let Ok(plc) = &first else { return Ok(first) };
    let flat = flat_lattice(plc);
    if flat.is_empty() {
        return Ok(first);
    }
    if !time_for_another(longest.get()) {
        return Err(out_of_time());
    }
    let mut relay = Relay { faces: flat.clone(), rims: HashSet::new(), seed: seed.clone(), ..Relay::default() };
    // The third sampling these rules may call for lays the same faces again with their rims alike, unless the second
    // leaves other faces under the angle too. On a machine of two cores or more it is made at once, beside the second,
    // on copies of the bodies and of what every sampling starts from, with the faces' names read beforehand; it is
    // the answer exactly where the third would be made with that relay, and is dropped otherwise, so every request
    // gets the answer it got with the samplings one after another (NIST FTC-07 rd and STC-07 e3 at h 20.32: the
    // second leaves 8 faces at 14.32 degrees, all laid again in the first, and the third leaves none).
    let ahead = std::thread::available_parallelism().map_or(1, |c| c.get()) >= 2;
    let (second, guessed) = if ahead {
        let guess = Relay { faces: flat.clone(), rims: flat.clone(), seed: seed.clone(), ..Relay::default() };
        let copies: Vec<kernel::Body> = bodies.iter().map(|b| (*b).clone()).collect();
        let pre_copy = pre.clone();
        let names: Vec<Vec<String>> = bodies.iter().enumerate().map(|(k, b)| (0..b.face_count()).map(|f| name(k, f)).collect()).collect();
        // the projections asked so far, for the third's own thread: the same bodies by position, so the same answers
        let known = (
            PROJECTED.with(|m| m.borrow().clone()),
            NORMALS.with(|m| m.borrow().clone()),
            UVS.with(|m| m.borrow().clone()),
            MEASURED.with(|m| m.borrow().clone()),
            ON_FACE.with(|m| m.borrow().clone()),
        );
        std::thread::scope(|scope| {
            let spare = scope.spawn(move || {
                let (projected, normals, uvs, measured, on_face) = known;
                MEASURED.with(|m| *m.borrow_mut() = measured);
                ON_FACE.with(|m| *m.borrow_mut() = on_face);
                PROJECTED.with(|m| *m.borrow_mut() = projected);
                NORMALS.with(|m| *m.borrow_mut() = normals);
                UVS.with(|m| *m.borrow_mut() = uvs);
                let at = std::time::Instant::now();
                let refs: Vec<&kernel::Body> = copies.iter().collect();
                let named = |k: usize, f: usize| names.get(k).and_then(|n| n.get(f)).cloned().unwrap_or_default();
                let out = build_with(ids, &refs, &named, sizing, &guess, &pre_copy);
                (out, at.elapsed())
            });
            let second = attempt(&relay);
            (second, spare.join().ok())
        })
    } else {
        (attempt(&relay), None)
    };
    let second = second?;
    let still = match &second {
        Ok(plc) => flat_lattice(plc),
        Err(_) => flat.clone(),
    };
    if second.is_ok() && still.is_empty() {
        return Ok(second);
    }
    // the third made beside the second, where its relay is the one called for now and it was not stopped for time
    let usable = guessed.filter(|(out, _)| still.is_subset(&flat) && !matches!(out, Ok(Err(Unsampled(_, _, Some(OUT_OF_TIME), _)))));
    if let Some((third, took)) = usable {
        if timing {
            let answer = match &third {
                Ok(Ok(_)) => "sampled".to_string(),
                Ok(Err(u)) => format!("refused at face {} of body {}", u.1, u.0),
                Err(_) => "failed".to_string(),
            };
            eprintln!("sampling 3 (laid again {}, rims {}, made beside the second): {:.3} s, {answer}", flat.len(), flat.len(), took.as_secs_f64());
        }
        let third = third?;
        if matches!(&third, Ok(plc) if flat_lattice(plc).is_empty()) {
            return Ok(third);
        }
        return Ok(first);
    }
    if !time_for_another(longest.get()) {
        return Err(out_of_time());
    }
    relay.faces.extend(still.iter().cloned());
    relay.rims = relay.faces.clone();
    let third = attempt(&relay)?;
    if matches!(&third, Ok(plc) if flat_lattice(plc).is_empty()) {
        return Ok(third);
    }
    Ok(first)
}

/// What each sampling of one geometry starts from ([`build`]), whatever its size: each body's [`Cut`] (or why it could
/// not be cut) and the normals across its contacts ([`normals_against`]), which no relay changes.
#[derive(Clone)]
pub struct Prepared {
    cuts: Vec<Result<Cut, String>>,
    against: Vec<Vec<Vec<Option<Vec3>>>>,
    /// Each face in a contact, with the other body: what the replay's contacts say ([`misnamed`]).
    shared: std::collections::BTreeSet<(usize, usize, usize)>,
    /// Each contact's pairs of faces ([`super::Contact::pairs`]), by its two bodies.
    pairs: std::collections::BTreeMap<(usize, usize), Vec<(usize, usize)>>,
    /// The measured contacts ([`super::Contact::measured`]), by their two bodies.
    measured: std::collections::BTreeSet<(usize, usize)>,
    /// The faces with a size of their own ([`super::Meeting::face_sizes`]).
    sizes: std::collections::BTreeMap<(usize, usize), f64>,
    /// The conditions that give them ([`super::Meeting::size_conditions`]).
    conditions: std::collections::BTreeMap<(usize, usize), (usize, String)>,
}

impl Prepared {
    /// The size the conditions give a piece of `face` (body, face) that lies on body `contact` at `p`, and the face that
    /// has it: the smaller of its face's and the other body's there; infinite without one. Where the piece's face touches
    /// several faces of that body, the one the point lies on ([`faces_at`]).
    fn size_at(&self, bodies: &[&kernel::Body], face: (usize, usize), contact: Option<usize>, p: Vec3, tol: f64) -> (f64, (usize, usize)) {
        if self.sizes.is_empty() {
            return (f64::INFINITY, face);
        }
        let of = |face: (usize, usize)| (self.sizes.get(&face).copied().unwrap_or(f64::INFINITY), face);
        let smaller = |a: (f64, (usize, usize)), b: (f64, (usize, usize))| if b.0 < a.0 { b } else { a };
        let Some(j) = contact else { return of(face) };
        let (i, own) = face;
        let there: Vec<usize> = if i < j {
            self.pairs.get(&(i, j)).into_iter().flatten().filter(|pair| pair.0 == own).map(|pair| pair.1).collect()
        } else {
            self.pairs.get(&(j, i)).into_iter().flatten().filter(|pair| pair.1 == own).map(|pair| pair.0).collect()
        };
        let least = there.iter().map(|&g| of((j, g))).fold((f64::INFINITY, face), smaller);
        let other = if there.len() > 1 && least.0 < f64::INFINITY {
            faces_at(bodies[j], &[Some(p)], tol)[0].filter(|g| there.contains(g)).map_or(least, |g| of((j, g)))
        } else {
            least
        };
        smaller(of(face), other)
    }

    /// `areas`: per body, the areas of its faces measured before it was kept ([`measured_areas`]), if it was.
    pub fn new(bodies: &[&kernel::Body], meeting: &Meeting, areas: &[Vec<Option<f64>>]) -> Prepared {
        let started = std::time::Instant::now();
        let size = bodies.iter().map(|b| b.size()).fold(0., f64::max);
        // The bodies' cuts, on up to as many threads as the machine has cores, read in body order by each sampling:
        // the first failure in that order is the answer, as when the bodies were cut one after another.
        let tol = (size * 1e-6).max(1e-6);
        let mut cuts = super::each_at_once(bodies.len(), |i| cut_with_neighbours(bodies, meeting, i, tol));
        for ((cut, body), areas) in cuts.iter_mut().zip(bodies).zip(areas) {
            if let Some(cut) = cut.as_mut().ok().filter(|c| same_body(&c.cut, body)) {
                cut.areas = areas.clone();
            }
        }
        let against = normals_against(bodies, &cuts, tol);
        if std::env::var_os("OPENPHYSICS_CAD_TIMING").is_some() {
            eprintln!("sampling: bodies cut and their faces' points found in {:.3} s", started.elapsed().as_secs_f64());
        }
        Prepared::of(cuts, against, meeting)
    }

    /// The parts that take the time to make ([`Kept`]), with what `meeting` gives.
    fn of(cuts: Vec<Result<Cut, String>>, against: Vec<Vec<Vec<Option<Vec3>>>>, meeting: &Meeting) -> Prepared {
        let shared = meeting
            .contacts
            .iter()
            .flat_map(|c| c.pieces_a.iter().map(|p| (c.a, p.face, c.b)).chain(c.pieces_b.iter().map(|p| (c.b, p.face, c.a))))
            .collect();
        let pairs = meeting.contacts.iter().map(|c| ((c.a, c.b), c.pairs())).collect();
        let measured = meeting.contacts.iter().filter(|c| c.measured).map(|c| (c.a, c.b)).collect();
        Prepared { cuts, against, shared, pairs, measured, sizes: meeting.face_sizes.clone(), conditions: meeting.size_conditions.clone() }
    }
}

/// What of a [`Prepared`] is kept between requests: the cuts and normals. The rest is read from the meeting.
#[derive(Serialize, Deserialize)]
pub struct Kept {
    cuts: Vec<KeptCut>,
    against: Vec<Vec<Vec<Option<Vec3>>>>,
}

/// A [`Cut`]: its body by its place among the kept bodies.
#[derive(Serialize, Deserialize)]
struct KeptCut {
    cut: usize,
    neighbours: Vec<usize>,
    found: Vec<Option<(Vec3, Option<Vec3>)>>,
    originals: Vec<Option<usize>>,
    paired: Vec<bool>,
    on_boundary: Vec<Vec<bool>>,
    areas: Vec<Option<f64>>,
}

impl Prepared {
    /// The cuts as they are kept after a sampling; the bodies that a contact cut are put into `bodies`, after the model's
    /// own. `None` where a body could not be cut.
    pub fn kept(&self, bodies: &mut Vec<kernel::Body>) -> Option<Kept> {
        let mut cuts = Vec::with_capacity(self.cuts.len());
        for (k, c) in self.cuts.iter().enumerate() {
            let Cut { cut, neighbours, found, originals, paired, on_boundary, areas } = c.as_ref().ok()?.clone();
            let areas = measured_areas(&cut, &areas);
            let at = if same_body(&cut, &bodies[k]) {
                k
            } else {
                bodies.push(cut);
                bodies.len() - 1
            };
            cuts.push(KeptCut { cut: at, neighbours, found, originals, paired, on_boundary, areas });
        }
        Some(Kept { cuts, against: self.against.clone() })
    }

    /// `None` where `bodies` has no such body.
    pub fn again(kept: Kept, bodies: &[kernel::Body], meeting: &Meeting) -> Option<Prepared> {
        let cut = |c: KeptCut| {
            let KeptCut { cut, neighbours, found, originals, paired, on_boundary, areas } = c;
            Some(Ok(Cut { cut: bodies.get(cut)?.clone(), neighbours, found, originals, paired, on_boundary, areas }))
        };
        Some(Prepared::of(kept.cuts.into_iter().map(cut).collect::<Option<_>>()?, kept.against, meeting))
    }
}

/// When the request must end (the server's limit on it), where the worker knows it.
static DEADLINE: std::sync::OnceLock<std::time::Instant> = std::sync::OnceLock::new();

/// The request started at `started` must end within `limit_s` seconds (the server's limit on it).
pub fn set_time_limit(started: std::time::Instant, limit_s: f64) {
    let _ = DEADLINE.set(started + std::time::Duration::from_secs_f64(limit_s.max(0.0)));
}

/// Whether another sampling ([`build`]), the longest so far having taken `took`, has the time: [`RETRY_FACTOR`] times
/// that left of the request's (always where no limit is known). Begun without the time for it, the request would end
/// in the server's timeout; [`build`] refuses it by name instead ([`out_of_time`]).
fn time_for_another(took: std::time::Duration) -> bool {
    // a test's own switch: no time for a second sampling, the first one unhurried (never set by Studio)
    if std::env::var_os(NO_SECOND_SAMPLING_TEST_ENV).is_some() {
        return false;
    }
    enough_for_another(took, time_left())
}

/// A test's switch (tests/simcase/test_studio_cad_h_list.py): set, every sampling again finds no time for it and the
/// request is refused for time ([`out_of_time`]), while a first sampling runs under the server's limit as ever. It
/// shows a refusal for time on one size of a request without making the other sizes race the clock. Studio never sets
/// it (cad_replay.WORKER_TEST_ONLY_ENV).
const NO_SECOND_SAMPLING_TEST_ENV: &str = "OPENPHYSICS_CAD_TEST_NO_SECOND_SAMPLING";

/// What is left of the request's time for sampling: up to the server's limit less [`AFTER_SAMPLING`] (`None`: no
/// limit known).
fn time_left() -> Option<std::time::Duration> {
    DEADLINE.get().map(|end| end.saturating_duration_since(std::time::Instant::now()).saturating_sub(AFTER_SAMPLING))
}

/// Whether the request's time for sampling is up ([`time_left`] nothing): a sampling then stops between its
/// refinement passes and the request is refused for time ([`out_of_time`]) rather than stopped by the server, so a
/// size of `--h-list` that runs out keeps the answers of the sizes before it.
fn past_deadline() -> bool {
    time_left().is_some_and(|left| left.is_zero())
}

/// What the sampling leaves of the request's limit for the rest of the request and its reply (as `defeature`'s
/// `AFTER_REMOVAL`).
const AFTER_SAMPLING: std::time::Duration = std::time::Duration::from_secs(2);

/// The cause a sampling stopped for time gives inside the worker ([`Sampler::refine`]); [`build`] turns it into
/// [`out_of_time`], so it never reaches a reply.
const OUT_OF_TIME: &str = "out_of_time";

/// The refusal of a request whose next sampling ([`build`]) has not the time for it left: `CAD_WORKER`, reason
/// `timeout`, as when the server stops the worker at the request's limit, with `during` `sampling`. Never an answer
/// that depends on how busy the machine was.
fn out_of_time() -> Error {
    Error::coded("CAD_WORKER", "The CAD worker has no time left to sample the model again.")
        .with_params(json!({"reason": "timeout", "during": "sampling"}))
}

/// [`time_for_another`] with `left` of the request's time (`None`: no limit known).
fn enough_for_another(took: std::time::Duration, left: Option<std::time::Duration>) -> bool {
    left.is_none_or(|left| left >= took.mul_f64(RETRY_FACTOR))
}

/// The fan's predicted smallest angle (degrees) under which a planar band's straight side is sampled at the band's
/// width ([`build_with`]'s planar band rule), measured on the public parts with the rule ungated: the needle bands of
/// NIST FTC-07 rd and STC-07 e3 at h 20.32 predict 0.693 degrees; every other band side 1.865 or more (CTC-04 AP203,
/// which the element limit keeps from meshing, 1.865 and 2.294; STC-10 e2 2.878 to 6.38; the wider bands of FTC-07 rd
/// and STC-07 e3 4.281; CTC-03 4.310), so no part that meshes without the rule is changed by it.
const BAND_NEEDLE_DEG: f64 = 1.5;

/// How many times the longest sampling so far must be left for another to start ([`time_for_another`]). Which
/// samplings are made follows from their answers alone, so this decides only between that answer and the refusal for
/// time: twice gave up with 24 s of 60 still left (NIST FTC-07 rd refused at 36 s on a busy machine,
/// coordinator's comparison of 2026-12-23), a little over once tries whenever the next sampling may fit.
const RETRY_FACTOR: f64 = 1.1;

/// The most samplings again with faces seeded ([`build`]) before the first sampling's answer stands. Each seeds
/// the face the sampling before refused, with the sphere faces it found turned (`Relay::folded`).
const SEED_TRIES: usize = 8;

/// cad_mesh's LATTICE_MIN_ANGLE_DEG and ANGLE_SURFACES: a cone or sphere face laid on its lattice with a smaller
/// angle is refused (version 9 section 7).
const LATTICE_MIN_ANGLE_DEG: f64 = 15.0;

/// The tags of the PLC's cone and sphere faces laid on their lattice with a triangle under the lattice's smallest
/// angle, as cad_mesh reads them from `curved`.
fn flat_lattice(plc: &Value) -> HashSet<String> {
    plc["curved"]
        .as_array()
        .into_iter()
        .flatten()
        .filter(|c| c["sampling"] == "lattice" && (c["surface"] == "cone" || c["surface"] == "sphere"))
        .filter(|c| c["min_angle_deg"].as_f64().is_some_and(|m| m < LATTICE_MIN_ANGLE_DEG))
        .filter_map(|c| c["tag"].as_str().map(String::from))
        .collect()
}

/// What a sampling again changes ([`build`]), by face tag: the faces laid again at their boundary's spacing
/// (`lattice::Domain::fill`'s `relay`) and those whose rims are sampled alike.
#[derive(Default)]
struct Relay {
    faces: HashSet<String>,
    rims: HashSet<String>,
    /// Sphere faces seeded from their edge samples and the kernel's points on them alone, not from the kernel's
    /// triangles (`lattice::sphere_patch`).
    seed: HashSet<String>,
    /// Filled by a sampling that refuses a face for a turned triangle: the sphere faces with a turned triangle.
    folded: std::cell::RefCell<HashSet<String>>,
}

/// A lower bound of the triangles that the kept curved pieces of a body with a size of their own (`Piece::h` below the
/// run's) are sampled to: no triangle whose sides are at most h has more area than an equilateral one of side h, and every
/// segment of a curved edge is a side of one triangle at least, which has three.
fn least_triangles(s: &Sampler, area: &dyn Fn(usize) -> f64, pieces: &[usize], lines: &[Option<usize>]) -> f64 {
    let faces: f64 = pieces
        .iter()
        .enumerate()
        .map(|(f, &p)| (f, &s.pieces[p]))
        .filter(|(_, p)| p.kept && p.surf.is_some() && p.h < s.sizing.h)
        .map(|(f, p)| least_on(area(f), p.h))
        .sum();
    let length = |l: usize| s.lines[l].windows(2).map(|w| len(s.p(w[1]) - s.p(w[0]))).sum::<f64>();
    let edges: f64 = lines.iter().flatten().filter(|&&l| s.curved_line[l] && s.line_h[l] < s.sizing.h).map(|&l| length(l) / s.line_h[l]).sum();
    faces.max(edges / 3.)
}

/// The triangles an area takes at least whose sides are at most `h`.
fn least_on(area: f64, h: f64) -> f64 {
    area / (3f64.sqrt() / 4. * h * h)
}

/// The refusal of `mesh_size` conditions too small for their curved faces, before any sampling: [`too_many_triangles`] with
/// `triangles` the `least` those faces take, and `conditions` the fewest without which the others fit the limit by their
/// faces' areas (`of`: a condition and what one face takes), in the document's order; all of them where they fit it
/// together (their faces' edges then take more).
fn sizes_too_small(least: f64, of: &[((usize, String), f64)]) -> Error {
    let mut each: Vec<(&(usize, String), f64)> = Vec::new();
    for (condition, count) in of {
        match each.iter_mut().find(|(c, _)| *c == condition) {
            Some((_, sum)) => *sum += count,
            None => each.push((condition, *count)),
        }
    }
    each.sort_by(|a, b| b.1.total_cmp(&a.1));
    // taken from the most on until the others fit the limit
    let mut rest: f64 = each.iter().map(|(_, count)| count).sum();
    let mut named = 0;
    while rest > MAX_TRIANGLES as f64 && named < each.len() {
        rest -= each[named].1;
        named += 1;
    }
    let named = if named == 0 { each.len() } else { named };
    let mut conditions: Vec<&(usize, String)> = each[..named].iter().map(|&(c, _)| c).collect();
    conditions.sort();
    let conditions: Vec<&str> = conditions.into_iter().map(|(_, id)| id.as_str()).collect();
    let count = least.min(1e15) as usize;
    Error::coded(
        "CAD_MESH_UNSUPPORTED",
        format!("The curved faces of mesh size conditions {} need at least {count} triangles, more than {MAX_TRIANGLES}.", conditions.join(", ")),
    )
    .with_params(json!({"reason": "triangles", "triangles": count, "limit": MAX_TRIANGLES, "conditions": conditions}))
}

fn build_with(
    ids: &[&str],
    bodies: &[&kernel::Body],
    name: &dyn Fn(usize, usize) -> String,
    sizing: Sizing,
    relay: &Relay,
    pre: &Prepared,
) -> Result<Result<Value, Unsampled>, Error> {
    // The kernel's answers on the cut bodies, keyed by the body's position, are kept across a size's samplings: each
    // starts from copies of the same cut bodies ([`Prepared`]).
    if projections_per_sampling() {
        forget_kernel_answers();
    }
    let size = bodies.iter().map(|b| b.size()).fold(0., f64::max);
    let mut s = Sampler {
        centroids_from: 0,
        pool: Pool::new(merge_distance(bodies)),
        cuts: Vec::new(),
        sizing,
        sized: !pre.sizes.is_empty(),
        grading: false,
        lines: Vec::new(),
        curves: Vec::new(),
        along: Default::default(),
        curved_line: Vec::new(),
        line_sampled: Vec::new(),
        line_step: Vec::new(),
        line_h: Vec::new(),
        line_cap: Vec::new(),
        line_rows: Vec::new(),
        line_graded: Vec::new(),
        line_twin: Vec::new(),
        line_length0: Vec::new(),
        line_body: Vec::new(),
        line_face: Vec::new(),
        line_faces: Vec::new(),
        tris: Vec::new(),
        tri_piece: Vec::new(),
        alive: Vec::new(),
        pieces: Vec::new(),
        segs: HashMap::new(),
        sides: HashMap::new(),
        charts: HashMap::new(),
        uv: Default::default(),
        found: Default::default(),
        feet: Default::default(),
        deviations: Default::default(),
        piece_step: HashMap::new(),
    };
    // The first samples: the kernel's tessellation, no coarser than a quarter of the size or the
    // curve tolerance, and refined below.
    let chord = first_chord(&sizing, size);
    // Per body: its pieces (by cut face) and the first polyline of each of its edges.
    let mut body_pieces: Vec<Vec<usize>> = Vec::new();
    // The faces (body, original face) sampled on their splines although the kernel reads them as tori ([`loose_tori`]):
    // the PLC's `curved` gives them the kernel's kind, `torus`, with sampling `projection` (version 16 section 11).
    let mut loose_pieces: HashSet<(usize, usize)> = HashSet::new();
    // Tilted planar pieces kept as one facet so far: (body, face, piece, plane, frame, sense).
    let mut late: Vec<(usize, usize, usize, Surf, lattice::Plane, f64)> = Vec::new();
    // the edges of very thin walls with their floor's step (THIN_FLOOR_THICKNESSES), set after the narrow bands'
    let mut floored: Vec<(usize, f64)> = Vec::new();
    let mut body_lines: Vec<Vec<Option<usize>>> = Vec::new();
    let mut body_points: Vec<Vec<Option<Vec3>>> = Vec::new();
    let mut body_normals: Vec<Vec<Option<Vec3>>> = Vec::new();
    let mut regions = Vec::new();
    let mut named: Vec<(usize, usize, Option<usize>)> = Vec::new();
    // The least number of triangles the faces with a size of their own take ([`least_triangles`]): refused at once, not
    // after sampling up to the limit.
    let mut least = 0.;
    // of it, what each such face takes by its area, by the condition that gives it its size
    let mut least_of: Vec<((usize, String), f64)> = Vec::new();
    // The step each lattice face of revolution itself gives each of its edges, by (piece, line), before its
    // neighbours' steps are taken into account (for the rims of a face laid again: `Relay::rims`).
    let mut own_step: HashMap<(usize, usize), f64> = HashMap::new();
    // The bodies' cuts ([`Prepared`]), each sampling with its own copies, read in body order: the first failure in
    // that order is the answer, as when the bodies were cut one after another.
    let mut against = pre.against.clone().into_iter();
    let mut cuts = pre.cuts.clone().into_iter();
    // The samples of edges on contact pieces so far, by cell ([`contact_sample`]).
    let mut contact_samples = ContactSamples { cell: (size * 1e-6).max(1e-6), grid: HashMap::new() };
    for (i, body) in bodies.iter().enumerate() {
        let Cut { cut, neighbours, found, originals, on_boundary, paired, areas } = cuts.next().expect("one for each body")?;
        // the faces the kernel reads as tori that lie off them by more than the curve tolerance: sampled on their splines
        let loose = s.sizing.tolerance.map_or_else(HashMap::new, |tol| loose_tori(&cut, tol, chord));
        let against = against.next().expect("one for each body");
        let points: Vec<Option<Vec3>> = found.iter().map(|p| p.map(|(q, _)| q)).collect();
        // the face's normal at its point, asked of the kernel only where the search did not ask it already
        let normals: Vec<Option<Vec3>> = found.iter().map(|p| p.and_then(|(_, n)| n)).collect();
        let mut pieces = Vec::new();
        for (f, p) in points.iter().enumerate() {
            let Some(p) = *p else {
                // The kernel's tessellation gives the face no triangle to start from (a horn torus,
                // R = r): a face the worker cannot sample (contract version 6 section 8, `surface`),
                // named on the body itself, whose faces the imprint above may have renumbered.
                let own = super::face_points_normals(body, true)?;
                return match own.iter().position(|q| q.is_none()) {
                    Some(g) => Ok(Err(Unsampled(i, g, Some("display"), None))),
                    None => Err(format!("face {f} of {} has no interior point", ids[i]).into()),
                };
            };
            let original = originals[f].ok_or_else(|| format!("a face piece of {} lies on no face", ids[i]))?;
            let surf = if loose.contains_key(&f) { Some(Surf::Other { body: i, face: f }) } else { Surf::of(&cut, i, f) };
            if loose.contains_key(&f) {
                loose_pieces.insert((i, original));
            }
            let outward = match normals[f] {
                Some(n) => n,
                None => cut.face_normal_at(f, p).map_err(|e| e.to_string())?.ok_or("a face has no normal")?,
            };
            // The sense of an analytic surface against the outward normal. A face of another kind has
            // the outward normal as its own (Surf::project): it is not projected here, where the cut
            // bodies are not given yet (indexing them panicked the worker on every free-form face).
            let sense = match surf {
                Some(Surf::Other { .. }) | None => 1.,
                Some(sf) => match sf.project(&[], p) {
                    Some((_, n)) if dot(n, outward) < 0. => -1.,
                    _ => 1.,
                },
            };
            // A piece in a contact area with body j: kept once, on the body that comes first.
            let mut contact = None;
            for (k, &j) in neighbours.iter().enumerate() {
                if on_boundary[k][f] {
                    if paired[k] || against[k][f].is_some_and(|nb| dot(outward, nb) < 0.) {
                        contact = Some(j);
                    }
                }
            }
            named.push((i, original, contact));
            let (tag, kept) = match contact {
                Some(j) if j < i => (String::new(), false),
                Some(j) => (tag(ids[i], ids[j]), true),
                None => (name(i, original), true),
            };
            if let Some(Surf::Other { .. }) = surf {
                if let Some(chart) = Chart::new(&cut, f, size, p, outward) {
                    s.charts.insert((i, f), chart);
                }
            }
            pieces.push(s.pieces.len());
            let level = if surf.is_none() { level(&cut, f) } else { None };
            let measured = contact.is_some_and(|j| pre.measured.contains(&(i, j)));
            let pair = match contact.filter(|_| kept && (sizing.contact_pairs || measured)) {
                Some(j) => match pair_at(&pre.pairs, bodies, (i, original), j, p, (size * 1e-6).max(1e-6)) {
                    Some(at) => Some(at),
                    None => return Ok(Err(Unsampled(i, original, Some(UNSHARED), None))),
                },
                None => None,
            };
            let partner = match (contact, pair) {
                (Some(j), Some(at)) if measured => Some((j, pre.pairs[&(i, j)][at].1)).filter(|&(j, g)| super::super::faces::freeform(bodies[i], original) || super::super::faces::freeform(bodies[j], g)),
                _ => None,
            };
            let (own, given) = pre.size_at(bodies, (i, original), contact, p, (size * 1e-6).max(1e-6));
            let h = own.min(sizing.h);
            if kept && surf.is_some() && h < sizing.h {
                let area = face_area(&cut, &areas, f).unwrap_or(0.);
                least_of.push((pre.conditions[&given].clone(), least_on(area, h)));
            }
            s.pieces.push(Piece { tag, face: (i, original), pair, partner, surf, sense, kept, h, level, lattice: None });
        }
        // The first samples, welded into the shared pool.
        let mesh = cut.mesh(&kernel::MeshTolerance::chord(chord)).map_err(|e| e.to_string())?;
        let topo = cut.topology();
        let first_face = edge_faces(topo);
        let mut lines = vec![None; mesh.edges.len()];
        // The faces of each edge, for an `off_surface` refusal's `edge_faces`: each face once per edge.
        let mut faces_of_edge: Vec<Vec<usize>> = vec![Vec::new(); mesh.edges.len()];
        for g in 0..topo.face_count() {
            for (edge, _) in topo.face_edge_loops(g).iter().flatten().flatten() {
                if let Some(at) = faces_of_edge.get_mut(*edge as usize) {
                    if !at.contains(&g) {
                        at.push(g);
                    }
                }
            }
        }
        for (e, poly) in mesh.edges.iter().enumerate() {
            let Some(curve) = cut.edge_curve(e) else { return Ok(Err(Unsampled(i, s.pieces[pieces[0]].face.1, None, None))) };
            let ends = topo.edge_vertices(e).ok_or("Missing CAD edge")?;
            let start = cut.vertex_point(ends[0] as usize).ok_or("Missing CAD vertex")?;
            // An edge of a contact piece: the two bodies compute the edge each on its own, and their samples of it can lie
            // farther apart than the pool welds (a plate cut by a part, and that part: up to 5.8e-5 mm, edge tolerances
            // 2e-5 mm). Two such samples left apart give the faces on both a row of needle triangles between them; a
            // sample that is another body's sample of the same edge, within the edges' tolerances, is that sample
            // ([`contact_sample`]).
            let tolerance = cut.edge_tolerance(e).unwrap_or(0.);
            let on_contact = faces_of_edge.get(e).into_iter().flatten().any(|&g| pieces.get(g).is_some_and(|&p| s.pieces[p].tag.starts_with('~') || !s.pieces[p].kept));
            let mut line: Vec<u32> = Vec::with_capacity(poly.len());
            // the kernel's points taken for another body's samples, and those samples
            let mut taken: Vec<(Vec3, u32)> = Vec::new();
            for (k, q) in poly.iter().enumerate() {
                let spacing = [k.checked_sub(1), Some(k + 1)].into_iter().flatten().filter_map(|j| poly.get(j)).map(|n| len(*n - *q)).fold(f64::INFINITY, f64::min);
                let v = match s.pool.find(*q) {
                    Some(v) => v,
                    None if on_contact => match contact_sample(&contact_samples, &s, *q, i, tolerance, spacing) {
                        Some(v) => {
                            taken.push((*q, v));
                            v
                        }
                        None => s.pool.at(*q),
                    },
                    None => s.pool.at(*q),
                };
                line.push(v);
            }
            line.dedup();
            // the edge's start as its samples have it: another body's sample where the kernel's point was taken for one.
            // The pool, asked for the kernel's point, would add a vertex beside that sample and turn the line the wrong
            // way (NIST STC-07 e3 with a block cut by its copy: a corner twice, 5.9e-7 mm apart, an open rim)
            let first = match taken.iter().find(|(p, _)| len(*p - start) <= s.pool.tol) {
                Some(&(_, v)) => v,
                None => s.pool.at(start),
            };
            if line.first() != Some(&first) {
                line.reverse();
            }
            let face = first_face.get(e).copied().flatten().map(|f| s.pieces[pieces[f]].face).unwrap_or((i, 0));
            if line.len() < 2 {
                return Ok(Err(Unsampled(face.0, face.1, None, None)));
            }
            let (kind, curved) = match curve.kind() {
                kernel::EdgeCurveKind::Line => {
                    let (a, b) = (s.p(line[0]), s.p(*line.last().unwrap()));
                    let along = unit(b - a).ok_or("a straight edge has no length")?;
                    (Curve::Line { point: a, along }, false)
                }
                kernel::EdgeCurveKind::Circle { center, axis, radius, .. } => (Curve::Circle { center, axis: axis.vec(), radius }, true),
                _ => (Curve::Other { body: i, edge: e }, true),
            };
            let l = s.lines.len();
            for w in line.windows(2) {
                s.segs.entry(key(w[0], w[1])).or_default().push(l);
            }
            if on_contact {
                for &v in &line {
                    let at = contact_samples.at(s.pool.points[v as usize]);
                    contact_samples.grid.entry(at).or_default().push(ContactSample { vertex: v, body: i, line: l, tolerance });
                }
            }
            s.lines.push(line);
            s.curves.push(kind);
            s.curved_line.push(curved);
            s.line_sampled.push(false);
            s.line_step.push(f64::INFINITY);
            s.line_h.push(faces_of_edge.get(e).into_iter().flatten().filter_map(|&g| pieces.get(g)).map(|&p| s.pieces[p].h).fold(s.sizing.h, f64::min));
            s.line_cap.push(f64::INFINITY);
            s.line_rows.push(None);
            s.line_body.push(i);
            s.line_face.push(face);
            s.line_faces.push(faces_of_edge.get(e).map_or_else(Vec::new, |g| g.iter().filter_map(|&g| pieces.get(g).map(|&p| s.pieces[p].face)).collect()));
            lines[e] = Some(l);
        }
        if s.sized {
            least += least_triangles(&s, &|f| face_area(&cut, &areas, f).unwrap_or(0.), &pieces, &lines);
            if least > MAX_TRIANGLES as f64 {
                return Err(sizes_too_small(least, &least_of));
            }
        }
        // The pieces on a surface of revolution whose boundary allows the lattice (version 7
        // section 8): their edges are sampled to the size, and their kernel triangles left out.
        // A planar piece on a plane that is not normal to an axis, whose boundary samples are not
        // exactly coplanar on the doubles: sampled into locked triangles on the lattice of its
        // plane (version 7 section 8), not refused as `surface`. Exactly coplanar ones stay one
        // facet. Its contact pieces too, so both bodies sample the edges alike.
        // One that is exactly coplanar now but loses that once a neighbouring piece of locked
        // triangles is refined (the points put along their shared edge need not lie in its plane)
        // is put on the lattice then, in `late`.
        let edges_of = |f: usize| -> Vec<u32> { topo.face_edge_loops(f).into_iter().flatten().flatten().map(|(edge, _)| edge).collect() };
        // The planar faces of a thin wall (version 9 section 7): two planar faces of this body that
        // face each other (outward normals within about 8 degrees of opposite) less than the size
        // over THIN_SIZE apart, whose outlines overlap in the plane. Left to the mesher, such a wall
        // is refined until its cells are about as large as its thickness (the opposite face
        // encroaches every facet); sampled into locked triangles on the lattice of their planes,
        // the mesher adds no point to them and fills the wall with tetrahedra across it. A face
        // without such a partner is sampled as before. Each face's thickness is its least gap to such a partner.
        let mut thin_gap: HashMap<usize, f64> = HashMap::new();
        let thin: std::collections::HashSet<usize> = {
            use kernel::{FaceSurface as S, FaceSurfaceKind as K};
            let mut faces: Vec<(usize, Vec3, Vec3, Vec<Vec3>, f64)> = Vec::new();
            for (f, &piece) in pieces.iter().enumerate() {
                if s.pieces[piece].surf.is_some() {
                    continue;
                }
                let K::Analytic(S::Plane { normal, point }) = kernel::face_surface_kind(&cut, f) else { continue };
                let Some(rings) = rings(&s, topo, &lines, f) else { continue };
                let Some(inner) = points[f] else { continue };
                let Some(outward) = normals[f].or_else(|| cut.face_normal_at(f, inner).ok().flatten()) else { continue };
                let Some(n) = unit(normal.vec()) else { continue };
                let n = if dot(n, outward) < 0. { n * -1. } else { n };
                let loops: Vec<Vec<Vec3>> = rings.iter().map(|r| r.iter().map(|&v| s.p(v)).collect()).collect();
                let spacing = median_segment(&loops);
                faces.push((f, n, point, loops.into_iter().flatten().collect(), spacing));
            }
            // the run's size, also where a face has a smaller size of its own (version 16 section 23): on plates 4 and 6 mm
            // thick with faces of 2 to 4 mm at h 11.18 the meshes are as good either way, and the estimate, which
            // counts the locked triangles, stays above their tetrahedra (with the faces' sizes here it falls to 0.55 of them)
            let reach = s.sizing.h / THIN_SIZE;
            let mut out = std::collections::HashSet::new();
            for a in 0..faces.len() {
                for b in a + 1..faces.len() {
                    let (fa, na, pa, ra, sa) = &faces[a];
                    let (fb, nb, pb, rb, sb) = &faces[b];
                    if dot(*na, *nb) > -0.99 {
                        continue;
                    }
                    // b lies behind a (inside the body), less than `reach` from it
                    let gap = dot(*pa - *pb, *na);
                    if !(gap > 1e-9 * reach && gap < reach && gap < THIN_SPACING * sa.min(*sb)) {
                        continue;
                    }
                    let seed = if na.x.abs() < 0.9 { Vec3::new(1., 0., 0.) } else { Vec3::new(0., 1., 0.) };
                    let Some(e1) = unit(seed - *na * dot(seed, *na)) else { continue };
                    let e2 = cross(*na, e1);
                    let bbox = |r: &Vec<Vec3>| {
                        r.iter().fold((f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY), |(x0, x1, y0, y1), &q| {
                            let (x, y) = (dot(q, e1), dot(q, e2));
                            (x0.min(x), x1.max(x), y0.min(y), y1.max(y))
                        })
                    };
                    let (ax0, ax1, ay0, ay1) = bbox(ra);
                    let (bx0, bx1, by0, by1) = bbox(rb);
                    let over = (ax1.min(bx1) - ax0.max(bx0)).min(ay1.min(by1) - ay0.max(by0));
                    if over > gap {
                        out.insert(*fa);
                        out.insert(*fb);
                        for f in [*fa, *fb] {
                            let g = thin_gap.entry(f).or_insert(f64::INFINITY);
                            *g = g.min(gap);
                        }
                    }
                }
            }
            out
        };
        for (f, &piece) in pieces.iter().enumerate() {
            // a plane normal to an axis stays one facet (its points snapped to the plane), unless it
            // is a face of a thin wall
            if s.pieces[piece].surf.is_some() || (s.pieces[piece].level.is_some() && !thin.contains(&f)) {
                continue;
            }
            if thin.contains(&f) {
                s.pieces[piece].level = None;
            }
            use kernel::{FaceSurface as S, FaceSurfaceKind as K};
            let K::Analytic(S::Plane { normal, point }) = kernel::face_surface_kind(&cut, f) else { continue };
            let Some(rings) = rings(&s, topo, &lines, f) else { continue };
            let normal = normal.vec();
            let Some(plane) = lattice::Plane::new(point, normal) else { continue };
            // The sense from the face's outward normal at its interior point, as for a curved face.
            let Some(inner) = points[f] else { continue };
            let Some(outward) = normals[f].or_else(|| cut.face_normal_at(f, inner).ok().flatten()) else { continue };
            let sense = if dot(normal, outward) < 0. { -1. } else { 1. };
            if coplanar(&rings, &s.pool.points) && !thin.contains(&f) {
                if s.pieces[piece].kept {
                    late.push((body_pieces.len(), f, piece, Surf::Plane { point, normal }, plane, sense));
                }
                continue;
            }
            s.pieces[piece].surf = Some(Surf::Plane { point, normal });
            s.pieces[piece].sense = sense;
            if s.pieces[piece].kept {
                s.pieces[piece].lattice = Some(lattice::Domain::Plane(plane));
            }
            // a thin wall's face less than half the size over THIN_FLOOR_THICKNESSES thick (by more than THIN_FLOOR_TIE)
            // at the size over THIN_FLOOR_SHARE: its lattice, and its edges (capped, so that refinement keeps them)
            // the face's own size (`Piece::h`, a `mesh_size` condition's, else the run's) is the size the floor is taken of
            let ph = s.pieces[piece].h;
            let step = match thin_gap.get(&f) {
                Some(&g) if thin.contains(&f) && THIN_FLOOR_THICKNESSES * g < (1. - THIN_FLOOR_TIE) * ph / THIN_FLOOR_SHARE => ph / THIN_FLOOR_SHARE,
                _ => ph,
            };
            if step < ph {
                s.piece_step.insert(piece, step);
            }
            for edge in edges_of(f) {
                if let Some(l) = lines[edge as usize] {
                    s.line_sampled[l] = true;
                    s.line_step[l] = s.line_step[l].min(ph);
                    if step < ph {
                        floored.push((l, step));
                    }
                }
            }
        }
        // A contact piece that the other body keeps is checked too: its edges are that piece's
        // edges, and both bodies must sample them alike (else sharing would put both bodies'
        // samples on them, closer than the lattice, and the triangulation would join three of
        // them along the edge).
        for (f, &piece) in pieces.iter().enumerate() {
            let Some(surf) = s.pieces[piece].surf else { continue };
            let Some(rings) = rings(&s, topo, &lines, f) else { continue };
            // Cylinders and cones (version 8 section 7): the lattice gives every row of a cone the
            // same number of points per turn, so neighbouring rows stay half a step apart. A torus
            // (stage 5d2) is laid out as a cone is, its rows each with their own count, triangulated
            // in its conformal plane (lattice::fill_torus).
            // A sphere (stage 5d): on its lattice about the axis of one of its boundary circles, when
            // the face's loops enclose its area in the stereographic plane about a pole
            // (lattice::fill_sphere); its rims are sampled with the count per turn of a row of their
            // radius, as a cone's, and a seam (a meridian) at the sphere's step. A whole sphere cut
            // only along a seam from pole to pole (stage 5d2) is split along a circle of latitude and
            // each side filled about its own pole (lattice::fill_whole_sphere). A face whose boundary
            // has no such circle, or that reaches both poles otherwise, keeps the version 6 sampling.
            if let Surf::Sphere { center, radius } = surf {
                let Some(area) = face_area(&cut, &areas, f) else { continue };
                let loops: Vec<Vec<(u32, Vec3)>> = rings.iter().map(|r| r.iter().map(|&v| (v, s.p(v))).collect()).collect();
                let edges: Vec<usize> = topo.face_edge_loops(f).into_iter().flatten().flatten().map(|(e, _)| e as usize).collect();
                // the axis: that of a boundary circle (a rim), else the direction to an edge's end (a
                // pole, where a seam ends)
                let mut axes: Vec<Vec3> = Vec::new();
                let mut offer = |a: Option<Vec3>| {
                    if let Some(a) = a {
                        if !axes.iter().any(|&b| dot(a, b).abs() > 1. - 1e-9) {
                            axes.push(a);
                        }
                    }
                };
                for &e in &edges {
                    if let Some(l) = lines[e] {
                        if let Curve::Circle { axis, .. } = s.curves[l] {
                            offer(unit(axis));
                        }
                    }
                }
                for &e in &edges {
                    if let Some(l) = lines[e] {
                        for v in [s.lines[l][0], *s.lines[l].last().expect("a polyline has points")] {
                            offer(unit(s.p(v) - center));
                        }
                    }
                }
                // A face of a revolved sphere only: each of its edges a circle, either a rim (about the
                // axis) or a meridian seam that the face uses on both sides. Patches cut by other
                // faces (a box's rounded corner: three arcs that each bound a neighbouring face) keep
                // the version 6 sampling.
                let mut uses: HashMap<usize, usize> = HashMap::new();
                for &e in &edges {
                    *uses.entry(e).or_default() += 1;
                }
                let revolved = |rev: &lattice::Revolution| {
                    uses.iter().all(|(&e, &n)| match lines[e].map(|l| s.curves[l]) {
                        Some(Curve::Circle { axis, .. }) => match unit(axis) {
                            Some(a) if dot(a, rev.axis()).abs() > 1. - 1e-9 => true,
                            Some(a) => dot(a, rev.axis()).abs() < 1e-9 && n == 2,
                            None => false,
                        },
                        _ => false,
                    })
                };
                // the side of the axis's one pole that lies on the face (the kernel gives the face a
                // normal there), if only one does: a cap whose boundary circle is not about the
                // sphere's own axis has no seam to its pole, which then is inside the face
                let inner = |rev: &lattice::Revolution| {
                    let on: Vec<f64> = [1., -1.]
                        .into_iter()
                        .filter(|&side| on_face(&cut, i, f, center + rev.axis() * (side * radius)))
                        .collect();
                    (on.len() == 1).then(|| on[0])
                };
                let Some((rev, inner)) = axes
                    .iter()
                    .filter_map(|&a| lattice::Revolution::sphere(center, a, radius))
                    // the kernel is asked for the pole only about an axis the edges allow (4 ms a question on a 304-face part)
                    .filter(|rev| revolved(rev))
                    .map(|rev| (rev, inner(&rev)))
                    .find(|(rev, inner)| lattice::sphere_eligible(rev, &loops, size, area, *inner).is_ok())
                else {
                    continue;
                };
                if s.pieces[piece].kept {
                    s.pieces[piece].lattice = Some(lattice::Domain::Sphere(rev, area, inner));
                }
                let step = lattice::sphere_step(radius, s.pieces[piece].h, s.sizing.tolerance);
                for &e in &edges {
                    if let Some(l) = lines[e] {
                        s.line_sampled[l] = true;
                        let edge_step = match s.curves[l] {
                            // a rim: a circle about the axis, not through the poles
                            Curve::Circle { radius: rr, axis, .. } if rr > 0. && unit(axis).is_some_and(|a| dot(a, rev.axis()).abs() > 1. - 1e-9) => {
                                2. * std::f64::consts::PI * rr / lattice::cone_count(rr, step) as f64 * (1. + 1e-9)
                            }
                            _ => step,
                        };
                        s.line_step[l] = s.line_step[l].min(edge_step);
                    }
                }
                continue;
            }
            // A free-form band shaped as a cylinder ([`fitted_band`]): laid on the lattice of the cylinder fitted to
            // it, every point of which is put on the face's own surface; its edges capped at the lattice's step, so
            // that the rows meet samples of their spacing along them (and a planar band beside it sees that step).
            if let Surf::Other { .. } = surf {
                let triangles: Vec<[Vec3; 3]> =
                    mesh.triangles.iter().zip(&mesh.tri_face).filter(|(_, g)| **g as usize == f).map(|(t, _)| t.map(|k| mesh.positions[k as usize])).collect();
                let Some((rev, step)) = fitted_band(&s, s.pieces[piece].h, &triangles, &rings) else { continue };
                let Some(area) = face_area(&cut, &areas, f) else { continue };
                let loops: Vec<Vec<(u32, Vec3)>> = rings.iter().map(|r| r.iter().map(|&v| (v, s.p(v))).collect()).collect();
                if lattice::eligible(&rev, &loops, size, area).is_err() {
                    continue;
                }
                if s.pieces[piece].kept {
                    s.pieces[piece].lattice = Some(lattice::Domain::Revolution(rev));
                }
                for (edge, _) in topo.face_edge_loops(f).into_iter().flatten().flatten() {
                    if let Some(l) = lines[edge as usize] {
                        s.line_cap[l] = s.line_cap[l].min(step);
                        s.line_step[l] = s.line_step[l].min(step);
                    }
                }
                continue;
            }
            let h = s.pieces[piece].h;
            let (rev, step) = match surf {
                Surf::Cylinder { origin, axis, radius } => (
                    lattice::Revolution::cylinder(origin, axis, radius),
                    s.sizing.tolerance.map_or(h, |tol| h.min((8. * radius * tol).sqrt())),
                ),
                Surf::Cone { apex, axis, half_angle } => {
                    // the smallest radius of curvature on the face: its least distance from the
                    // axis over the cosine of the half angle (the curvature about the axis; the
                    // generators are straight)
                    let a = unit(axis).unwrap_or(axis);
                    let least = rings
                        .iter()
                        .flatten()
                        .map(|&v| {
                            let w = s.p(v) - apex;
                            len(w - a * (w.x * a.x + w.y * a.y + w.z * a.z))
                        })
                        .fold(f64::INFINITY, f64::min);
                    let radius = least / half_angle.cos().abs().max(f64::MIN_POSITIVE);
                    (
                        lattice::Revolution::cone(apex, axis, half_angle),
                        s.sizing.tolerance.map_or(h, |tol| h.min((8. * radius * tol).sqrt())),
                    )
                }
                // A torus (stage 5d2): its step is that of its least radius of curvature, the tube's
                // or the inner equator's (lattice::torus_rows); |R - r| on a spindle torus, where R - r
                // is negative and the root was NaN (the step fell back to h, NIST CTC-02 face 16745).
                Surf::Torus { center, axis, major, minor } => (
                    lattice::Revolution::torus(center, axis, major, minor),
                    s.sizing.tolerance.map_or(h, |tol| h.min((8. * minor.min((major - minor).abs()) * tol).sqrt())),
                ),
                _ => (None, h),
            };
            let Some(rev) = rev else { continue };
            let Some(area) = face_area(&cut, &areas, f) else { continue };
            let loops: Vec<Vec<(u32, Vec3)>> = rings.iter().map(|r| r.iter().map(|&v| (v, s.p(v))).collect()).collect();
            if lattice::eligible(&rev, &loops, size, area).is_ok() {
                if s.pieces[piece].kept {
                    s.pieces[piece].lattice = Some(lattice::Domain::Revolution(rev));
                }
                // On a cone a rim (a circle of the face) is sampled with the count per turn that a row
                // of its radius has (lattice::cone_count of the rim's own step, version 9 section 7),
                // so that the rows beside it take their phase from samples they are in step with; two
                // cones that meet at the rim give it the same count when their steps there agree. On
                // a cylinder a rim keeps the step. Straight edges (a seam) keep the step too: their
                // samples are the rows.
                for (edge, _) in topo.face_edge_loops(f).into_iter().flatten().flatten() {
                    if let Some(l) = lines[edge as usize] {
                        s.line_sampled[l] = true;
                        let edge_step = match (surf, s.curves[l]) {
                            (Surf::Cone { half_angle, .. }, Curve::Circle { radius, .. }) if radius > 0. => {
                                // the rim's own step (its radius of curvature), as the cone's rows have
                                let local = s.sizing.tolerance.map_or(h, |tol| {
                                    h.min((8. * radius / half_angle.cos().abs().max(f64::MIN_POSITIVE) * tol).sqrt())
                                });
                                2. * std::f64::consts::PI * radius / lattice::cone_count(radius, local) as f64 * (1. + 1e-9)
                            }
                            // a torus's rim (a circle about the axis): a row's count per turn of its radius;
                            // a seam along a meridian: at the rows' spacing, so that its samples are rows
                            (Surf::Torus { axis: ta, .. }, Curve::Circle { radius, axis: ca, .. }) if radius > 0. => {
                                if unit(ca).zip(unit(ta)).is_some_and(|(c, a)| dot(c, a).abs() > 1. - 1e-9) {
                                    2. * std::f64::consts::PI * radius / lattice::cone_count(radius, step) as f64 * (1. + 1e-9)
                                } else {
                                    let (a, b) = (s.p(s.lines[l][0]), s.p(*s.lines[l].last().expect("a polyline has points")));
                                    lattice::torus_seam_step(&rev, a, b, h, s.sizing.tolerance, size).unwrap_or(step)
                                }
                            }
                            // study only (claude/cad20-curve-sampling-study): a cylinder's line along its axis at its rows' spacing
                            (Surf::Cylinder { .. }, Curve::Line { .. }) if lattice::study_axial().is_some() => {
                                (lattice::study_axial().unwrap_or(1.) * step).min(h).max(step)
                            }
                            _ => step,
                        };
                        s.line_step[l] = s.line_step[l].min(edge_step);
                        own_step.insert((piece, l), edge_step);
                        // a cone's seam: sampled on the cone's graded rows
                        if let (Surf::Cone { .. }, Curve::Line { .. }) = (surf, s.curves[l]) {
                            let (a, b) = (s.p(s.lines[l][0]), s.p(*s.lines[l].last().expect("a polyline has points")));
                            if let Some(rows) = lattice::seam_rows(&rev, a, b, h, s.sizing.tolerance, size) {
                                s.line_rows[l] = Some(rows);
                            }
                        }
                    }
                }
            }
        }
        // The triangles of every kept piece that is not planar.
        // A corner of the kernel's triangles that lies off its trimmed face, not on an edge (NIST CTC-04
        // face 15243: a sphere whose own pole is a vertex of the face, one kernel point 0.16 mm outside
        // the face across an edge, its triangle folded): moved onto its nearest neighbour in that face
        // that is on the face, the triangles it leaves without area dropped. Only corners of triangles
        // that turn against the surface's normal are asked, so a face without such a triangle is seeded
        // as before.
        let stray: HashMap<u32, u32> = {
            let on_line: std::collections::HashSet<u32> = s.lines.iter().flatten().copied().collect();
            // analytic surfaces only: a free-form face's projection reads the cut bodies, which are not
            // given yet here (it panicked the worker on the first free-form face)
            let curved = |f: usize| {
                pieces.get(f).map(|&p| &s.pieces[p]).filter(|p| p.kept && p.lattice.is_none() && matches!(p.surf, Some(sf) if !matches!(sf, Surf::Other { .. })))
            };
            let mut off: std::collections::HashSet<u32> = std::collections::HashSet::new();
            for (t, &f) in mesh.triangles.iter().zip(&mesh.tri_face) {
                let f = f as usize;
                let Some(piece) = curved(f) else { continue };
                let [pa, pb, pc] = t.map(|k| mesh.positions[k as usize]);
                let Some((_, normal)) = piece.surf.and_then(|sf| sf.project(&s.cuts, (pa + pb + pc) / 3.)) else { continue };
                if dot(cross(pb - pa, pc - pa), normal * piece.sense) > 0. {
                    continue;
                }
                for &k in t {
                    let q = mesh.positions[k as usize];
                    let edge = s.pool.find(q).is_some_and(|v| on_line.contains(&v));
                    if !edge && !on_face(&cut, i, f, q) {
                        off.insert(k);
                    }
                }
            }
            let triangles: Vec<[u32; 3]> = mesh.triangles.iter().zip(&mesh.tri_face).filter(|(_, f)| curved(**f as usize).is_some()).map(|(t, _)| *t).collect();
            let mut stray = collapsed(&triangles, &off, &mesh.positions);
            // The kernel's points inside a face (on no edge) crowded within CLUSTER_SHARE of the size of one another
            // are one point, the first of them: the kernel's triangles can gather dozens at one spot (NIST FTC-07 rd
            // at h 6.8 and a curve tolerance of 0.2 mm, about 50 within 0.05 mm, two 4.8e-7 mm apart, at three
            // symmetric corners of faces 3322, 3357 and 4416), which the mesher fills with flat tetrahedra. A
            // triangle two of whose points become one is left out ("v[0] != v[1]" below); a merge that would leave
            // the triangles less closed or turn one of them is not made (`crowded`).
            let inner: Vec<u32> = triangles.iter().flatten().copied().filter(|&k| !s.pool.find(mesh.positions[k as usize]).is_some_and(|v| on_line.contains(&v))).collect();
            crowded(&triangles, inner, &mesh.positions, CLUSTER_SHARE * s.sizing.h, s.pool.tol, &mut stray);
            stray
        };
        let mut meshed = vec![false; points.len()];
        // A sphere face seeded again (`Relay::seed`: the first sampling refused it): from its edge samples and the
        // kernel's points that lie on it, triangulated in its stereographic plane (lattice::sphere_patch), each
        // triangle turned to the face's outward side; its kernel triangles are not used. Every other face is
        // seeded from the kernel's triangles as before.
        let mut patched: HashSet<usize> = HashSet::new();
        for (f, &piece) in pieces.iter().enumerate() {
            let pc = &s.pieces[piece];
            if !relay.seed.contains(&pc.tag) || !pc.kept || pc.lattice.is_some() {
                continue;
            }
            let (Some(sf @ Surf::Sphere { center, radius }), sense) = (pc.surf, pc.sense) else { continue };
            let Some(rings) = rings(&s, topo, &lines, f) else { continue };
            let loops: Vec<Vec<(u32, Vec3)>> = rings.iter().map(|r| r.iter().map(|&v| (v, s.p(v))).collect()).collect();
            let on_line: HashSet<u32> = s.lines.iter().flatten().copied().collect();
            let mut inner: Vec<Vec3> = Vec::new();
            let mut asked: HashSet<u32> = HashSet::new();
            for (t, &g) in mesh.triangles.iter().zip(&mesh.tri_face) {
                if g as usize != f {
                    continue;
                }
                for &k in t {
                    let q = mesh.positions[k as usize];
                    if asked.insert(k) && !s.pool.find(q).is_some_and(|v| on_line.contains(&v)) && on_face(&cut, i, f, q) {
                        inner.push(q);
                    }
                }
            }
            let pool = &mut s.pool;
            let Some(tris) = lattice::sphere_patch(center, radius, &loops, &inner, &mut |q| pool.at(q)) else { continue };
            for [a, b, c] in tris {
                let (pa, pb, pc3) = (s.p(a), s.p(b), s.p(c));
                let Some((_, normal)) = sf.project(&s.cuts, (pa + pb + pc3) / 3.) else { continue };
                let turned = if dot(cross(pb - pa, pc3 - pa), normal * sense) >= 0. { [a, b, c] } else { [a, c, b] };
                s.add_tri(turned, piece);
            }
            patched.insert(f);
            meshed[f] = true;
        }
        for (t, &f) in mesh.triangles.iter().zip(&mesh.tri_face) {
            let f = f as usize;
            let piece = pieces[f];
            meshed[f] = true;
            if s.pieces[piece].surf.is_none() || !s.pieces[piece].kept || s.pieces[piece].lattice.is_some() || patched.contains(&f) {
                continue;
            }
            let v = t.map(|k| s.pool.at(mesh.positions[*stray.get(&k).unwrap_or(&k) as usize]));
            if v[0] != v[1] && v[1] != v[2] && v[2] != v[0] {
                s.add_tri(v, piece);
            }
        }
        if let Some(f) = meshed.iter().position(|m| !m) {
            return Ok(Err(Unsampled(i, s.pieces[pieces[f]].face.1, None, None)));
        }
        s.cuts.push(cut);
        body_points.push(points);
        body_normals.push(normals);
        body_pieces.push(pieces);
        body_lines.push(lines);
    }
    if let Some((k, f, cause)) = misnamed(&bodies.iter().map(|b| b.face_count()).collect::<Vec<_>>(), &pre.shared, &named) {
        return Ok(Err(Unsampled(k, f, cause, None)));
    }
    // The faces of a contact that were not made by one operation, before their edges share samples (which they could not
    // where they lie apart), at the first samples and between them.
    if let Some(u) = apart(&s, bodies, true)? {
        return Ok(Err(u));
    }
    // Coincident edges share samples; then every segment is refined, and shared again.
    // Flat quads of locked triangles are split, and refined and shared again, until none is left.
    // A straight or circular edge that bounds a lattice piece, and no piece with kernel triangles,
    // is sampled at equal steps along its exact curve, as few as the size allows, so that its
    // samples meet the lattice's rows (halving the kernel's chords leaves steps anywhere between
    // half the size and the size).
    // A coincident edge of another body (its samples on this edge's curve) is sampled alike, or
    // neither is when one bounds a piece with kernel triangles: else sharing would put both
    // bodies' samples on the edge, some a hair apart.
    let mut kernel_line = vec![false; s.lines.len()];
    for (i, pieces) in body_pieces.iter().enumerate() {
        let topo = s.cuts[i].topology();
        for (f, &piece) in pieces.iter().enumerate() {
            if s.pieces[piece].surf.is_some() && s.pieces[piece].kept && s.pieces[piece].lattice.is_none() {
                for (edge, _) in topo.face_edge_loops(f).into_iter().flatten().flatten() {
                    if let Some(l) = body_lines[i][edge as usize] {
                        kernel_line[l] = true;
                    }
                }
            }
        }
    }
    let tol = s.pool.tol * 16.;
    let coincident = |s: &Sampler, l: usize, j: usize| {
        let same_kind = matches!(
            (s.curves[l], s.curves[j]),
            (Curve::Line { .. }, Curve::Line { .. }) | (Curve::Circle { .. }, Curve::Circle { .. })
        );
        same_kind
            && s.line_body[l] != s.line_body[j]
            && s.lines[j].iter().all(|&v| s.curves[l].project(&s.cuts, s.p(v)).is_some_and(|on| len(on - s.p(v)) <= tol))
            && s.lines[l].iter().any(|&v| s.lines[j].contains(&v) || {
                let q = s.p(v);
                s.lines[j].windows(2).any(|w| {
                    let (a, b) = (s.p(w[0]), s.p(w[1]));
                    let ab = b - a;
                    let u = (dot(q - a, ab) / dot(ab, ab)).clamp(0., 1.);
                    len(a + ab * u - q) <= tol
                })
            })
    };
    // Groups of coincident edges (union-find): a group is sampled again when one of its edges
    // bounds a lattice piece and none bounds a piece with kernel triangles or is of another kind.
    let mut group: Vec<usize> = (0..s.lines.len()).collect();
    fn root(group: &mut [usize], mut x: usize) -> usize {
        while group[x] != x {
            group[x] = group[group[x]];
            x = group[x];
        }
        x
    }
    for l in 0..s.lines.len() {
        if !s.line_sampled[l] {
            continue;
        }
        for j in 0..s.lines.len() {
            if j != l && coincident(&s, l, j) {
                let (a, b) = (root(&mut group, l), root(&mut group, j));
                group[a] = b;
            }
        }
    }
    // A planar band on its lattice, narrower than the size, whose other long side a neighbour samples so much finer
    // than this side that the fan it lays from this side's samples is a needle (a strip beside a fillet of small radius:
    // NIST FTC-07 rd faces 1528, 6605, 6374, 1430, 6496, 6472 and 632 at h 20.32, one side every 0.5 mm, this one every
    // 17.5 mm, triangles down to 0.80 degrees with up to 38 sides at one point, which the mesher's segment recovery
    // filled with 330,000 points): its straight side is sampled at the band's width (the largest distance of its
    // boundary from that side's line), as a late plane's unsampled side is, so its steps follow on from the other
    // side's. "Long": a side at least half as long as this one, so a short end of the band does not count. "A needle":
    // the fan's smallest angle predicted under BAND_NEEDLE_DEG, a piece of the finest step seen across the width from
    // half this side's step away. Every other face keeps its steps.
    for (i, pieces) in body_pieces.iter().enumerate() {
        let topo = s.cuts[i].topology();
        for (f, &piece) in pieces.iter().enumerate() {
            // study only (claude/cad20-curve-sampling-study, OPENPHYSICS_CAD_STUDY_CYL_STRIP): a cylinder face on its
            // lattice too, its straight sides and its rims (circles about its axis) measured as a plane band's sides
            let cylinder = study_cyl_strip()
                && matches!(s.pieces[piece].lattice, Some(lattice::Domain::Revolution(_)))
                && matches!(s.pieces[piece].surf, Some(Surf::Cylinder { .. }));
            if !cylinder && !matches!(s.pieces[piece].lattice, Some(lattice::Domain::Plane(_))) {
                continue;
            }
            let Some(rings) = rings(&s, topo, &body_lines[i], f) else { continue };
            let sides: Vec<usize> =
                topo.face_edge_loops(f).into_iter().flatten().flatten().filter_map(|(e, _)| body_lines[i].get(e as usize).copied().flatten()).collect();
            let chord = |l: usize| len(s.p(*s.lines[l].last().expect("a polyline has points")) - s.p(s.lines[l][0]));
            let mut narrowed: Vec<(usize, f64)> = Vec::new();
            for &l in &sides {
                // a straight side: a line, or a free-form curve whose samples all lie on its chord (a loft's or a
                // file's straight edge stored as a B-spline), which is capped rather than sampled again
                let ends = (s.p(s.lines[l][0]), s.p(*s.lines[l].last().expect("a polyline has points")));
                // study only: a rim of a cylinder face, its width the largest distance of the face's boundary from the
                // rim's plane
                if let (true, Curve::Circle { center, axis, .. }) = (cylinder, s.curves[l]) {
                    let Some(a) = unit(axis) else { continue };
                    let width = rings.iter().flatten().map(|&v| dot(s.p(v) - center, a).abs()).fold(0f64, f64::max);
                    let own = s.line_step[l].min(s.line_h[l]);
                    if !(width > 0. && width < own) {
                        continue;
                    }
                    let fine = sides.iter().filter(|&&j| j != l && chord(j) >= 0.5 * chord(l)).map(|&j| s.line_step[j]).fold(f64::INFINITY, f64::min);
                    let half = own / 2.;
                    let predicted = (fine * width / (half * half + width * width)).atan().to_degrees();
                    if 3. * fine < own && predicted < BAND_NEEDLE_DEG {
                        narrowed.push((l, width));
                    }
                    continue;
                }
                let (point, along) = match s.curves[l] {
                    Curve::Line { point, along } => (point, along),
                    Curve::Other { .. } => {
                        let Some(along) = unit(ends.1 - ends.0) else { continue };
                        let off = s.lines[l].iter().map(|&v| {
                            let d = s.p(v) - ends.0;
                            len(d - along * dot(d, along))
                        });
                        if off.fold(0f64, f64::max) > 1e-9 * len(ends.1 - ends.0).max(1.) {
                            continue;
                        }
                        (ends.0, along)
                    }
                    _ => continue,
                };
                let width = rings
                    .iter()
                    .flatten()
                    .map(|&v| {
                        let d = s.p(v) - point;
                        len(d - along * dot(d, along))
                    })
                    .fold(0f64, f64::max);
                let own = s.line_step[l].min(s.line_h[l]);
                if !(width > 0. && width < own) {
                    continue;
                }
                let fine = sides.iter().filter(|&&j| j != l && chord(j) >= 0.5 * chord(l)).map(|&j| s.line_step[j]).fold(f64::INFINITY, f64::min);
                let half = own / 2.;
                let predicted = (fine * width / (half * half + width * width)).atan().to_degrees();
                if 3. * fine < own && predicted < BAND_NEEDLE_DEG {
                    narrowed.push((l, width));
                }
            }
            for (l, width) in narrowed {
                s.line_step[l] = s.line_step[l].min(width);
                if let Curve::Other { .. } = s.curves[l] {
                    s.line_cap[l] = s.line_cap[l].min(width);
                }
            }
        }
    }
    // A very thin wall's edges at its floor's step, after the narrow bands: the band's own step (the size) asks whether
    // its fan would be a needle, and the finer of the two steps is kept (the FTC-07 rd strip of
    // test_studio_cad_plane_band.py, 1 mm thick at h 20.32: at h/2 the fan's predicted angle was 1.8 degrees, over
    // BAND_NEEDLE_DEG, and its straight side was left in pieces of up to 8.7 mm where the band is 1.78 mm wide).
    for (l, step) in floored {
        s.line_step[l] = s.line_step[l].min(step);
        s.line_cap[l] = s.line_cap[l].min(step);
    }
    let mut wanted = vec![false; s.lines.len()];
    let mut blocked = vec![false; s.lines.len()];
    let mut step = vec![f64::INFINITY; s.lines.len()];
    for l in 0..s.lines.len() {
        let g = root(&mut group, l);
        step[g] = step[g].min(s.line_step[l]);
    }
    // A face laid again with its rims sampled alike (`Relay::rims`, only a face its first laying gave a
    // triangle under the lattice's smallest angle): when a neighbour samples one of its rims under a third of
    // the face's own step for it (a band under a fillet of small radius: NIST FTC-07 faces 657 and 1406, a cone
    // band 2.2 mm wide whose lower rim the fillet samples in pieces of 0.35 or 0.58 mm, while its upper rim kept
    // the band's own step of 1.4 or 2.3 mm), every rim of the face is sampled at no more than twice that finest
    // rim's step, so its rows meet both rims alike. Rims only (circles about the axis): the meridian sides
    // sampled finer too made thin triangles on the planar faces beside them. A planar face beside such a rim
    // samples its other circles alike too, so a thin wall between two circles keeps its section (a ring whose
    // outer circle alone was sampled finer thickened the wall it bounds by 5 to 16 %).
    for (i, pieces) in body_pieces.iter().enumerate() {
        let topo = s.cuts[i].topology();
        let circles_of = |f: usize| -> Vec<usize> {
            topo.face_edge_loops(f)
                .into_iter()
                .flatten()
                .flatten()
                .filter_map(|(e, _)| body_lines[i].get(e as usize).copied().flatten())
                .filter(|&l| matches!(s.curves[l], Curve::Circle { .. }))
                .collect()
        };
        for (f, &piece) in pieces.iter().enumerate() {
            if !relay.rims.contains(&s.pieces[piece].tag) || !matches!(s.pieces[piece].lattice, Some(lattice::Domain::Revolution(_))) {
                continue;
            }
            let rims = circles_of(f);
            let fine = rims
                .iter()
                .filter_map(|&l| {
                    let now = step[root(&mut group, l)];
                    own_step.get(&(piece, l)).filter(|&&own| 3. * now < own).map(|_| now)
                })
                .fold(f64::INFINITY, f64::min);
            if !fine.is_finite() {
                continue;
            }
            let mut alike = rims.clone();
            for (g, &other) in pieces.iter().enumerate() {
                let planar = s.pieces[other].surf.is_none() || matches!(s.pieces[other].surf, Some(Surf::Plane { .. }));
                if g != f && planar {
                    let theirs = circles_of(g);
                    if theirs.iter().any(|l| rims.contains(l)) {
                        alike.extend(theirs);
                    }
                }
            }
            for l in alike {
                let g = root(&mut group, l);
                step[g] = step[g].min(2. * fine);
            }
        }
    }
    // one size for the lines of one edge, each body's of a contact among them: a size on a face of one body alone would
    // else sample the edge twice
    let mut least_h = vec![f64::INFINITY; s.lines.len()];
    for l in 0..s.lines.len() {
        let g = root(&mut group, l);
        least_h[g] = least_h[g].min(s.line_h[l]);
    }
    for l in 0..s.lines.len() {
        let g = root(&mut group, l);
        s.line_h[l] = least_h[g];
        s.line_step[l] = step[g];
        wanted[g] |= s.line_sampled[l];
        blocked[g] |= kernel_line[l] || matches!(s.curves[l], Curve::Other { .. });
    }
    let resampled: Vec<bool> = (0..s.lines.len())
        .map(|l| {
            let g = root(&mut group, l);
            wanted[g] && !blocked[g]
        })
        .collect();
    s.line_twin = twins(&s);
    s.line_length0 = s.lines.iter().map(|line| line.windows(2).map(|w| len(s.p(w[1]) - s.p(w[0]))).sum()).collect();
    for l in 0..s.lines.len() {
        if resampled[l] {
            s.resample(l);
        }
    }
    let sampled_again: Vec<usize> = (0..s.lines.len()).filter(|&l| resampled[l]).collect();
    s.settle_twins(&sampled_again);
    s.line_graded = (0..s.lines.len()).map(|l| s.line_sampled[l] && !resampled[l]).collect();
    s.share();
    if let Err(u) = settle(&mut s) {
        return Ok(Err(u));
    }
    // The lattice pieces, now that their edges are sampled and shared: their triangles, turned
    // about the outward normal, then the same settling as every curved piece (flips, and a
    // split where a side the triangulation made near the boundary is still too long).
    // Then the tilted planar pieces whose samples are no longer exactly coplanar, until none is
    // left (a few rounds at most: each one settles only the pieces next to the ones just filled).
    let mut todo: Vec<(usize, usize, usize)> = Vec::new();
    for (i, pieces) in body_pieces.iter().enumerate() {
        for (f, &piece) in pieces.iter().enumerate() {
            if s.pieces[piece].lattice.is_some() {
                todo.push((i, f, piece));
            }
        }
    }
    if todo.is_empty() {
        if let Err(u) = grade(&mut s) {
            return Ok(Err(u));
        }
    }
    for _ in 0..4 {
        if todo.is_empty() {
            break;
        }
        for &(i, f, piece) in &todo {
            let Some(domain) = s.pieces[piece].lattice else { continue };
            let face = s.pieces[piece].face;
            let found = rings(&s, s.cuts[i].topology(), &body_lines[i], f);
            let Some(rings) = found else { return Ok(Err(Unsampled(face.0, face.1, None, None))) };
            let loops: Vec<Vec<(u32, Vec3)>> = rings.iter().map(|r| r.iter().map(|&v| (v, s.p(v))).collect()).collect();
            let (h, tolerance) = (s.piece_step.get(&piece).copied().unwrap_or(s.pieces[piece].h).min(s.pieces[piece].h), s.sizing.tolerance);
            let again = relay.faces.contains(&s.pieces[piece].tag);
            // a free-form band on its fitted cylinder's lattice ([`fitted_band`]): each new point on the face itself
            let onto = s.pieces[piece].surf.filter(|sf| matches!(sf, Surf::Other { .. }));
            let (pool, cuts) = (&mut s.pool, &s.cuts);
            let Ok(tris) = domain.fill(&loops, h, tolerance, size, again, &mut |q| pool.at(onto.and_then(|sf| sf.project(cuts, q)).map_or(q, |(p, _)| p))) else {
                return Ok(Err(Unsampled(face.0, face.1, None, None)));
            };
            let (surf, sense) = (s.pieces[piece].surf.expect("a lattice piece is curved"), s.pieces[piece].sense);
            for [a, b, c] in tris {
                let (pa, pb, pc) = (s.p(a), s.p(b), s.p(c));
                let Some((_, normal)) = surf.project(&s.cuts, (pa + pb + pc) / 3.) else { return Ok(Err(Unsampled(face.0, face.1, None, None))) };
                let turned = if dot(cross(pb - pa, pc - pa), normal * sense) >= 0. { [a, b, c] } else { [a, c, b] };
                s.add_tri(turned, piece);
            }
        }
        if let Err(u) = settle(&mut s) {
            return Ok(Err(u));
        }
        if let Err(u) = grade(&mut s) {
            return Ok(Err(u));
        }
        todo.clear();
        for &(i, f, piece, surf, plane, sense) in &late {
            if s.pieces[piece].lattice.is_some() {
                continue;
            }
            let Some(rings) = rings(&s, s.cuts[i].topology(), &body_lines[i], f) else { continue };
            if coplanar(&rings, &s.pool.points) {
                continue;
            }
            // Its straight edges that nothing has sampled yet (an edge between two planar faces is left to the mesher):
            // sampled to the size now, as a lattice piece's edges were before its laying, else the lattice is laid
            // across a side as long as the edge and refined into needles from its two ends (NIST FTC-07 rd face 730
            // and STC-07 e3 face 8528 at h 20.32: a 232 mm side beside one sampled every 0.51 mm, 5,472 triangles).
            // Only an edge no triangle has a side on and no other body's edge lies along; others keep their samples.
            let edges: Vec<usize> = s.cuts[i].topology().face_edge_loops(f).into_iter().flatten().flatten().filter_map(|(e, _)| body_lines[i][e as usize]).collect();
            for l in edges {
                if s.line_sampled[l] || kernel_line[l] || !matches!(s.curves[l], Curve::Line { .. }) {
                    continue;
                }
                if (0..s.lines.len()).any(|j| j != l && coincident(&s, l, j)) {
                    continue;
                }
                let sides: std::collections::HashSet<(u32, u32)> = s.lines[l].windows(2).map(|w| key(w[0], w[1])).collect();
                let used = s.tris.iter().enumerate().any(|(t, tri)| s.alive[t] && (0..3).any(|k| sides.contains(&key(tri[k], tri[(k + 1) % 3]))));
                if used {
                    continue;
                }
                // A face narrower than the size (a band): the edge at the face's width, the largest distance of its
                // boundary from the edge's line, so that its steps follow on from those of the edge across the band
                // rather than fanning out to it from points a size apart.
                if let Curve::Line { point, along } = s.curves[l] {
                    let width = rings.iter().flatten().map(|&v| {
                        let d = s.p(v) - point;
                        len(d - along * dot(d, along))
                    });
                    let width = width.fold(0f64, f64::max);
                    if width > 0. {
                        s.line_step[l] = s.line_step[l].min(width);
                    }
                }
                s.line_sampled[l] = true;
                s.resample(l);
                s.settle_twins(&[l]);
            }
            s.pieces[piece].surf = Some(surf);
            s.pieces[piece].sense = sense;
            s.pieces[piece].lattice = Some(lattice::Domain::Plane(plane));
            todo.push((i, f, piece));
        }
    }
    // Free-form faces (stage 5d): each sample inside such a face (not on an edge) moves along the
    // face by 2 % of its shortest side, on its chart, in a direction set by its index. A model
    // symmetric about a plane samples its faces as mirror images of each other, and any two
    // samples with their mirror images are four points on one circle in one plane; where no other
    // point is near, the mesher fills them with a flat tetrahedron, whether it does depending on
    // the last bits of the points (the part corpus's MQ5b, a loft of squares through one point, at
    // h 0.5: V / h³ 4e-17, after the chart sampling changed those bits by 3e-14 mm). The move keeps
    // each point on the surface and breaks every such symmetry.
    {
        let on_line: std::collections::HashSet<u32> = s.lines.iter().flatten().copied().collect();
        let mut shortest: HashMap<u32, (f64, usize)> = HashMap::new();
        for (t, tri) in s.tris.iter().enumerate() {
            if !s.alive[t] || !matches!(s.pieces[s.tri_piece[t]].surf, Some(Surf::Other { .. })) {
                continue;
            }
            for k in 0..3 {
                let (a, b) = (tri[k], tri[(k + 1) % 3]);
                let l = len(s.p(b) - s.p(a));
                for v in [a, b] {
                    let e = shortest.entry(v).or_insert((f64::INFINITY, t));
                    if l < e.0 {
                        *e = (l, t);
                    }
                }
            }
        }
        let mut moves: Vec<(u32, Vec3, (usize, usize), [f64; 2])> = Vec::new();
        let mut verts: Vec<_> = shortest.into_iter().filter(|(v, _)| !on_line.contains(v)).collect();
        verts.sort_by_key(|&(v, _)| v);
        for (v, (l, t)) in verts {
            let Some(Surf::Other { body, face }) = s.pieces[s.tri_piece[t]].surf else { continue };
            let Some(chart) = s.charts.get(&(body, face)) else { continue };
            let Some(uv) = s.uv_of(body, face, chart, v) else { continue };
            let Some((_, du, dv)) = chart.at(uv) else { continue };
            let (lu, lv) = (len(du), len(dv));
            if !(lu > 0. && lv > 0.) {
                continue;
            }
            let angle = (v as f64 * 0.618_033_988_749_895).fract() * 2. * std::f64::consts::PI;
            let d = 0.01 * l;
            let moved = [uv[0] + d * angle.cos() / lu, uv[1] + d * angle.sin() / lv];
            let Some((q, ..)) = chart.at(moved) else { continue };
            if chart.inside(&s.cuts[body], body, face, moved, q) {
                moves.push((v, q, (body, face), moved));
            }
        }
        // A moved sample's cached chart parameters and every cached foot of a side at it no longer
        // hold: the feet are found again from the moved points, so that deviation_mm measures the
        // sides where they now lie (MQ8 reported 1.002 times the tolerance from a midpoint taken
        // after the move against a foot found before it; measured again the side was within it).
        let moved: std::collections::HashSet<u32> = moves.iter().map(|m| m.0).collect();
        s.uv.borrow_mut().retain(|k, _| !moved.contains(&k.2));
        s.feet.borrow_mut().retain(|k, _| !moved.contains(&k.2) && !moved.contains(&k.3));
        s.deviations.borrow_mut().retain(|k, _| !moved.contains(&k.0) && !moved.contains(&k.1));
        for (v, q, (body, face), uv) in moves {
            s.pool.points[v as usize] = q;
            s.uv.borrow_mut().insert((body, face, v), uv);
        }
    }
    // Folds: every triangle turns about the outward normal of its surface at its centroid. The first triangle
    // that does not is the refusal. Once there is one, the rest are still looked at, only to note every sphere
    // face with a turned triangle (`Relay::folded`), so that the next sampling seeds them all at once.
    let mut refused: Option<Unsampled> = None;
    for (t, tri) in s.tris.iter().enumerate() {
        if !s.alive[t] {
            continue;
        }
        let piece = &s.pieces[s.tri_piece[t]];
        if refused.is_some() && !matches!(piece.surf, Some(Surf::Sphere { .. })) {
            continue;
        }
        let (a, b, c) = (s.p(tri[0]), s.p(tri[1]), s.p(tri[2]));
        let n = cross(b - a, c - a);
        let centroid = (a + b + c) / 3.;
        let Some((_, normal)) = piece.surf.and_then(|sf| s.chart_centroid(sf, *tri).or_else(|| sf.project(&s.cuts, centroid))) else {
            refused.get_or_insert(Unsampled(piece.face.0, piece.face.1, None, None));
            continue;
        };
        if dot(n, normal * piece.sense) <= 0. {
            refused.get_or_insert(Unsampled(piece.face.0, piece.face.1, None, None));
            if matches!(piece.surf, Some(Surf::Sphere { .. })) {
                relay.folded.borrow_mut().insert(piece.tag.clone());
            }
        }
    }
    if let Some(u) = refused {
        return Ok(Err(u));
    }
    // The facets: a planar piece is one facet with all its loops; a curved piece its triangles.
    let mut facets: Vec<Vec<Vec<u32>>> = Vec::new();
    // The piece each facet comes from.
    let mut facet_piece: Vec<usize> = Vec::new();
    let mut tags: Vec<String> = Vec::new();
    let mut locked: Vec<usize> = Vec::new();
    let mut snaps: Vec<(Vec<u32>, (usize, f64))> = Vec::new();
    // (facet, face, the face's exact plane as a point and unit normal when the kernel gives one)
    let mut planar: Vec<(usize, (usize, usize), Option<(Vec3, Vec3)>)> = Vec::new();
    for (i, pieces) in body_pieces.iter().enumerate() {
        let cut = &s.cuts[i];
        let topo = cut.topology();
        for (f, &piece) in pieces.iter().enumerate() {
            let pc = &s.pieces[piece];
            if !pc.kept || pc.surf.is_some() {
                continue;
            }
            let mut loops: Vec<Vec<u32>> = Vec::new();
            for uses in topo.face_edge_loops(f).ok_or("Missing CAD face loops")? {
                let mut ring: Vec<u32> = Vec::new();
                for (edge, forward) in uses {
                    let Some(l) = body_lines[i][edge as usize] else {
                        return Ok(Err(Unsampled(pc.face.0, pc.face.1, None, None)));
                    };
                    let mut run = s.lines[l].clone();
                    if !forward {
                        run.reverse();
                    }
                    // Chain onto the loop so far (a closed edge has no direction to read).
                    if let Some(&last) = ring.last() {
                        if run.first() != Some(&last) && run.last() == Some(&last) {
                            run.reverse();
                        }
                    }
                    ring.extend(run);
                }
                ring.dedup();
                if ring.len() > 1 && ring.first() == ring.last() {
                    ring.pop();
                }
                if ring.len() >= 3 {
                    loops.push(ring);
                }
            }
            // The outer loop first, turning about the outward normal; holes against it.
            let area = |l: &Vec<u32>| len(super::newell(&l.iter().map(|&v| s.p(v)).collect::<Vec<_>>()));
            loops.sort_by(|a, b| area(b).total_cmp(&area(a)));
            let p = body_points[i][f].ok_or("a face has no interior point")?;
            let outward = match body_normals[i][f] {
                Some(n) => n,
                None => cut.face_normal_at(f, p).map_err(|e| e.to_string())?.ok_or("a face has no normal")?,
            };
            for (k, ring) in loops.iter_mut().enumerate() {
                let n = super::newell(&ring.iter().map(|&v| s.p(v)).collect::<Vec<_>>());
                if (dot(n, outward) < 0.) == (k == 0) {
                    ring.reverse();
                }
            }
            if let Some(level) = pc.level {
                snaps.push((loops.iter().flatten().copied().collect::<Vec<u32>>(), level));
            }
            if !loops.is_empty() {
                let exact = match kernel::face_surface_kind(cut, f) {
                    kernel::FaceSurfaceKind::Analytic(kernel::FaceSurface::Plane { normal, point }) => unit(normal.vec()).map(|n| (point, n)),
                    _ => None,
                };
                planar.push((facets.len(), pc.face, exact));
                facets.push(loops);
                facet_piece.push(piece);
                tags.push(pc.tag.clone());
            }
        }
    }
    // and at every point the contact has now
    if let Some(u) = apart(&s, bodies, false)? {
        return Ok(Err(u));
    }
    // Curved pieces: their triangles, locked, and the largest deviation of each tag.
    // Each sampled tag's largest deviation and its number of triangles (version 7 section 8: a
    // face's triangle count can be compared with its area / (0.433 size²)).
    // (tag, largest deviation, triangles, smallest angle in degrees, every piece on the lattice, the
    // surface's kind)
    // ... and the largest chord sag of its sides along a curved edge (boundary_sag_mm)
    let mut curved: Vec<(String, f64, usize, f64, bool, &'static str, f64)> = Vec::new();
    for (t, tri) in s.tris.iter().enumerate() {
        if !s.alive[t] {
            continue;
        }
        let piece = &s.pieces[s.tri_piece[t]];
        let surf = piece.surf.expect("curved piece");
        let (a, b, c) = (s.p(tri[0]), s.p(tri[1]), s.p(tri[2]));
        // On a plane or an analytic surface the triangle's deviation and sag below are a pure function of its
        // corners, its face and the curves of its sides: kept across the samplings of a size ([`MEASURED`]), where
        // the second and third meet most of the first's triangles again. A free-form face's measure reads the
        // chart parameters the sampling kept for its points, so it is measured each time.
        let curve_of = |k: usize| s.segs.get(&key(tri[k], tri[(k + 1) % 3])).and_then(|v| v.first()).filter(|&&l| s.curved_line[l]).map(|&l| s.curves[l]);
        let memo_key = (!matches!(surf, Surf::Other { .. })).then(|| {
            let mut k: Vec<u64> = vec![piece.face.0 as u64, piece.face.1 as u64];
            for x in [a, b, c] {
                k.extend([x.x.to_bits(), x.y.to_bits(), x.z.to_bits()]);
            }
            for side in 0..3 {
                match curve_of(side) {
                    None => k.push(0),
                    Some(Curve::Line { point, along }) => k.extend([1, point.x.to_bits(), point.y.to_bits(), point.z.to_bits(), along.x.to_bits(), along.y.to_bits(), along.z.to_bits()]),
                    Some(Curve::Circle { center, axis, radius }) => {
                        k.extend([2, center.x.to_bits(), center.y.to_bits(), center.z.to_bits(), axis.x.to_bits(), axis.y.to_bits(), axis.z.to_bits(), radius.to_bits()])
                    }
                    Some(Curve::Other { body, edge }) => k.extend([3, body as u64, edge as u64]),
                }
            }
            k
        });
        let known = memo_key.as_ref().and_then(|k| MEASURED.with(|m| m.borrow().get(k).copied()));
        let (d, sag) = match known {
            Some(found) => found,
            None => {
                let centroid = (a + b + c) / 3.;
                let mut d = match s.chart_centroid(surf, *tri).or_else(|| surf.project(&s.cuts, centroid)) {
                    Some((q, _)) => len(q - centroid),
                    None => return Ok(Err(Unsampled(piece.face.0, piece.face.1, None, None))),
                };
                // On a plane sampled into triangles (version 7 section 8): also each sample point's
                // distance from the exact plane, as written in the PLC.
                if let Surf::Plane { point, normal } = surf {
                    for x in [a, b, c] {
                        d = d.max(dot(x - point, normal).abs());
                    }
                }
                // A side along a curved edge of the face: its chord's sag from the exact curve at its
                // midpoint (cad_document_v9.md section 7, decided for stage 5d). It bounds how far the
                // face's sampled boundary, and that of a planar face sharing the edge (a cap on a cone's
                // rim), lies from the exact one; the deviation above is measured from the surface only.
                let mut sag: f64 = 0.;
                for (k, (x, y)) in [(a, b), (b, c), (c, a)].into_iter().enumerate() {
                    let on_chart = s.chart_foot(surf, tri[k], tri[(k + 1) % 3]).map(|(_, q)| len(q - mid(x, y)));
                    match on_chart.or_else(|| surf.sagitta(&s.cuts, x, y)) {
                        Some(e) => d = d.max(e),
                        None => return Ok(Err(Unsampled(piece.face.0, piece.face.1, None, None))),
                    }
                    if let Some(&l) = s.segs.get(&key(tri[k], tri[(k + 1) % 3])).and_then(|v| v.first()) {
                        if s.curved_line[l] {
                            let m = mid(x, y);
                            match s.curves[l].project(&s.cuts, m) {
                                Some(q) => sag = sag.max(len(q - m)),
                                None => return Ok(Err(Unsampled(piece.face.0, piece.face.1, None, None))),
                            }
                        }
                    }
                }
                if let Some(k) = memo_key {
                    MEASURED.with(|m| {
                        let mut m = m.borrow_mut();
                        if m.len() < KEPT_CAP {
                            m.insert(k, (d, sag));
                        }
                    });
                }
                (d, sag)
            }
        };
        // the triangle's smallest angle (version 9 section 7: cad_mesh refuses a curved face with
        // one below 15 degrees)
        let corner = |p: Vec3, q: Vec3, r: Vec3| {
            let (u, v) = (q - p, r - p);
            let c = dot(u, v) / (len(u) * len(v));
            if c.is_finite() { c.clamp(-1., 1.).acos().to_degrees() } else { 0. }
        };
        let angle = corner(a, b, c).min(corner(b, c, a)).min(corner(c, a, b));
        let on_lattice = piece.lattice.is_some();
        let kind = match surf {
            Surf::Plane { .. } => "plane",
            Surf::Cylinder { .. } => "cylinder",
            Surf::Cone { .. } => "cone",
            Surf::Sphere { .. } => "sphere",
            Surf::Torus { .. } => "torus",
            Surf::Other { .. } if loose_pieces.contains(&piece.face) => "torus",
            Surf::Other { .. } => "other",
        };
        match curved.iter_mut().find(|(g, ..)| *g == piece.tag) {
            Some((_, e, n, m, all, _, b)) => {
                *e = e.max(d);
                *b = b.max(sag);
                *n += 1;
                *m = m.min(angle);
                *all &= on_lattice;
            }
            None => curved.push((piece.tag.clone(), d, 1, angle, on_lattice, kind, sag)),
        }
        locked.push(facets.len());
        facets.push(vec![tri.to_vec()]);
        facet_piece.push(s.tri_piece[t]);
        tags.push(piece.tag.clone());
    }
    // A planar facet's points must lie exactly in one plane (the mesher checks it exactly, on the
    // doubles): on a plane normal to a coordinate axis every vertex takes the plane's coordinate.
    // Planes normal to one axis that share points and whose coordinates lie within the pool's tolerance of each other
    // (the distance points are welded at) are one plane, and all take the coordinate of the first of them: else the
    // shared points take the last one's, and the others' facets are no longer exactly in one plane (a plate's top at
    // z 20 and a pin's top through its hole at 19.999999999999993, both of one 20 mm extrusion: the plate's top was
    // given as 22 locked triangles at every size).
    let snaps = flush_levels(snaps, s.pool.tol);
    for (k, value) in snaps {
        for v in k {
            let p = &mut s.pool.points[v as usize];
            match value.0 {
                0 => p.x = value.1,
                1 => p.y = value.1,
                _ => p.z = value.1,
            }
        }
    }
    // Planes in other directions are not made exactly coplanar: a planar facet whose points are not exactly in one
    // plane (exact orient3d) is given as the locked triangles of its own vertices instead, joined in its plane (a
    // constrained Delaunay triangulation, no point added), each turned about the face's outward normal, as a plane on
    // its lattice is: the mesher takes a facet of three points whatever their bits. A tilted plane beside planes
    // normal to an axis can lose exactness only here, when they take their plane's coordinate (NIST CTC-01 rd face
    // 398 at h 7 and 5.5 mm, refused by name before). A facet that cannot be so joined is refused by name; every
    // exactly coplanar facet is given as before.
    let mut triangulated = false;
    for &(f, face, exact) in &planar {
        if coplanar(&facets[f], &s.pool.points) {
            continue;
        }
        triangulated = true;
        let points = &s.pool.points;
        let outer: Vec<Vec3> = facets[f][0].iter().map(|&v| points[v as usize]).collect();
        let Some(n) = unit(super::newell(&outer)) else { return Ok(Err(Unsampled(face.0, face.1, None, None))) };
        let seed = if n.x.abs() < 0.9 { Vec3::new(1., 0., 0.) } else { Vec3::new(0., 1., 0.) };
        let Some(e1) = unit(seed - n * dot(seed, n)) else { return Ok(Err(Unsampled(face.0, face.1, None, None))) };
        let e2 = cross(n, e1);
        let o = outer[0];
        let loops: Vec<Vec<(u32, (f64, f64))>> =
            facets[f].iter().map(|l| l.iter().map(|&v| (v, (dot(points[v as usize] - o, e1), dot(points[v as usize] - o, e2)))).collect()).collect();
        let Some(tris) = lattice::polygon_triangles(&loops) else { return Ok(Err(Unsampled(face.0, face.1, None, None))) };
        let turned: Vec<[u32; 3]> = tris
            .into_iter()
            .map(|[a, b, c]| {
                let (pa, pb, pc) = (points[a as usize], points[b as usize], points[c as usize]);
                if dot(cross(pb - pa, pc - pa), n) >= 0. { [a, b, c] } else { [a, c, b] }
            })
            .collect();
        // Recorded as a plane sampled into triangles is (version 7 section 8): each vertex's distance from the exact
        // plane, which bounds its sides' and centroids', the smallest angle and the sag of its sides along a curved
        // edge, so that the mesh's checks read this face as they read a plane on its lattice.
        let Some((point, normal)) = exact else { return Ok(Err(Unsampled(face.0, face.1, None, None))) };
        let corner = |p: Vec3, q: Vec3, r: Vec3| {
            let (u, v) = (q - p, r - p);
            let c = dot(u, v) / (len(u) * len(v));
            if c.is_finite() { c.clamp(-1., 1.).acos().to_degrees() } else { 0. }
        };
        let (mut d, mut angle, mut sag) = (0f64, 180f64, 0f64);
        for t in &turned {
            let (a, b, c) = (points[t[0] as usize], points[t[1] as usize], points[t[2] as usize]);
            for x in [a, b, c] {
                d = d.max(dot(x - point, normal).abs());
            }
            angle = angle.min(corner(a, b, c).min(corner(b, c, a)).min(corner(c, a, b)));
            for k in 0..3 {
                let Some(&l) = s.segs.get(&key(t[k], t[(k + 1) % 3])).and_then(|v| v.first()) else { continue };
                if s.curved_line[l] {
                    let m = mid(points[t[k] as usize], points[t[(k + 1) % 3] as usize]);
                    match s.curves[l].project(&s.cuts, m) {
                        Some(q) => sag = sag.max(len(q - m)),
                        None => return Ok(Err(Unsampled(face.0, face.1, None, None))),
                    }
                }
            }
        }
        curved.push((tags[f].clone(), d, turned.len(), angle, false, "plane", sag));
        let (piece, tag) = (facet_piece[f], tags[f].clone());
        for (k, t) in turned.into_iter().enumerate() {
            if k == 0 {
                facets[f] = vec![t.to_vec()];
                locked.push(f);
            } else {
                locked.push(facets.len());
                facets.push(vec![t.to_vec()]);
                facet_piece.push(piece);
                tags.push(tag.clone());
            }
        }
    }
    if triangulated {
        locked.sort_unstable();
    }
    // One point strictly inside each body and inside its facets: the facets of a curved face cut
    // the chords of the exact surface, so a point just inside the exact body may lie outside them.
    let owned = owned_facets(&tags, ids);
    // The faces of a measured contact may be one surface and its two rims still not one line: the facets of a body then do
    // not close there.
    for &(i, j) in &pre.measured {
        if let Some(distance) = [i, j].into_iter().find_map(|k| open_rim(&owned[k], &facets, &s.pool.points)) {
            return Ok(Err(Unsampled(i, 0, Some(RIM), Some(OffSurface { distance, edge_faces: vec![(i, 0), (j, 0)] }))));
        }
    }
    let (points, h) = (&s.pool.points, s.sizing.h);
    let seeds = super::each_at_once(bodies.len(), |i| seed(bodies[i], &owned[i], &facets, points, h));
    for (i, sd) in seeds.into_iter().enumerate() {
        let sd = sd.ok_or_else(|| format!("no point inside {} was found", ids[i]))?;
        regions.push(json!({"body":ids[i],"seed_mm":[sd.x, sd.y, sd.z]}));
    }
    // One point in each cavity: a bounded space outside every body, closed by one body's inner
    // shell or by the faces of several bodies; the mesher leaves it empty.
    let mut face_of = vec![(0, 0); s.pieces.len()];
    for (i, pieces) in body_pieces.iter().enumerate() {
        for (f, &piece) in pieces.iter().enumerate() {
            face_of[piece] = (i, f);
        }
    }
    let holes: Vec<Value> = cavities(&s, bodies, &owned, &facets, &tags, &facet_piece, &face_of, &body_points, size)
        .into_iter()
        .map(|q| json!({"seed_mm":[q.x, q.y, q.z]}))
        .collect();
    // Only the vertices of facets, renumbered in pool order: a sample that a later step dropped
    // (an edge sampled again at equal steps) is not a point of the PLC, where the mesher would
    // take it as an isolated input point.
    let mut used = vec![false; s.pool.points.len()];
    for v in facets.iter().flatten().flatten() {
        used[*v as usize] = true;
    }
    // cad_document_v16.md section 17.2: each locked facet edge's point on the exact geometry, nearest
    // its chord's midpoint, read on the final vertices (after the snaps above), by its vertices.
    let edge_points = s.sizing.edge_points.then(|| edge_points(&s, &facets, &locked, &facet_piece, &used));
    let mut renumber = vec![u32::MAX; used.len()];
    let mut vertices: Vec<[f64; 3]> = Vec::new();
    for (v, p) in s.pool.points.iter().enumerate() {
        if used[v] {
            renumber[v] = vertices.len() as u32;
            vertices.push([p.x, p.y, p.z]);
        }
    }
    for v in facets.iter_mut().flatten().flatten() {
        *v = renumber[*v as usize];
    }
    // version 9 section 7: each tag's smallest triangle angle, how it was sampled ("lattice" when
    // every piece of it was laid on the lattice, else "projection": points moved onto the surface),
    // and its surface's kind (plane, cylinder, cone, sphere, torus or other)
    let curved: Vec<Value> = curved
        .into_iter()
        .map(|(tag, d, n, m, all, kind, sag)| {
            json!({"tag":tag,"triangles":n,"deviation_mm":d,"min_angle_deg":m,"sampling":if all {"lattice"} else {"projection"},"surface":kind,"boundary_sag_mm":sag})
        })
        .collect();
    let mut plc = json!({"version":2,"vertices_mm":vertices,"facets":facets,"tags":tags,"locked":locked,"regions":regions,"holes":holes,"curved":curved});
    if s.sizing.contact_pairs {
        plc["facet_pairs"] = json!(facet_piece.iter().map(|&piece| s.pieces[piece].pair).collect::<Vec<_>>());
    }
    if let Some(points) = edge_points {
        let mut rows: Vec<(u32, u32, Option<[f64; 3]>)> = points
            .into_iter()
            .map(|((a, b), p)| {
                let (a, b) = (renumber[a as usize], renumber[b as usize]);
                (a.min(b), a.max(b), p)
            })
            .collect();
        rows.sort_by_key(|r| (r.0, r.1));
        plc["edge_points"] = Value::Array(rows.into_iter().map(|(a, b, p)| json!([a, b, p])).collect());
    }
    Ok(Ok(plc))
}

/// How far an edge point may lie from its curve or surface, measured by projecting it again (mm).
const EDGE_POINT_RESIDUAL_MM: f64 = 1e-9;

/// Each edge of a locked facet (pool vertices `a < b`) once, with the point of the exact geometry nearest
/// its chord's midpoint: on the model edge's curve where the edge is a segment of one, else on the surface
/// of the facet's face; then every other segment of a curved model edge whose ends are PLC vertices (a
/// circle that bounds or splits a planar face, an imprinted round contact on a flat face), on its curve.
/// `None` where the projection fails or the point does not project onto itself within
/// [`EDGE_POINT_RESIDUAL_MM`].
fn edge_points(s: &Sampler, facets: &[Vec<Vec<u32>>], locked: &[usize], facet_piece: &[usize], used: &[bool]) -> std::collections::BTreeMap<(u32, u32), Option<[f64; 3]>> {
    let on_curve = |curve: &Curve, m: Vec3| -> Option<Vec3> {
        curve.project(&s.cuts, m).filter(|q| curve.project(&s.cuts, *q).is_some_and(|r| len(r - *q) <= EDGE_POINT_RESIDUAL_MM))
    };
    let mut out = std::collections::BTreeMap::new();
    for (&(u, v), lines) in &s.segs {
        let Some(&l) = lines.iter().find(|&&l| s.curved_line[l]) else { continue };
        if used.get(u as usize) == Some(&true) && used.get(v as usize) == Some(&true) && u != v {
            out.insert(key(u, v), on_curve(&s.curves[l], mid(s.p(u), s.p(v))).map(|q| [q.x, q.y, q.z]));
        }
    }
    for &k in locked {
        let tri = &facets[k][0];
        let surf = s.pieces[facet_piece[k]].surf;
        for e in 0..tri.len() {
            let (u, v) = (tri[e], tri[(e + 1) % tri.len()]);
            let edge = key(u, v);
            if out.contains_key(&edge) {
                continue;
            }
            let m = mid(s.p(u), s.p(v));
            let found = match s.segs.get(&edge).and_then(|lines| lines.first()) {
                Some(&l) => on_curve(&s.curves[l], m),
                // a planar face given as triangles (no surface: its points not exactly in one plane on the doubles,
                // cad_document_v6.md section 8): the chord's midpoint is on its plane, as both ends are
                None if surf.is_none() => Some(m),
                None => surf.and_then(|surf| {
                    let q = surf.project(&s.cuts, m)?.0;
                    surf.project(&s.cuts, q).filter(|r| len(r.0 - q) <= EDGE_POINT_RESIDUAL_MM).map(|_| q)
                }),
            };
            out.insert(edge, found.map(|q| [q.x, q.y, q.z]));
        }
    }
    out
}

/// The signed solid angle of triangle `a`, `b`, `c` seen from the origin (Van Oosterom and
/// Strackee), positive when it turns counter-clockwise seen from the origin's far side.
fn solid_angle(a: Vec3, b: Vec3, c: Vec3) -> f64 {
    let (la, lb, lc) = (len(a), len(b), len(c));
    let det = dot(a, cross(b, c));
    let div = la * lb * lc + dot(a, b) * lc + dot(a, c) * lb + dot(b, c) * la;
    2. * det.atan2(div)
}

/// The face of `body` nearest each point within `tol`, from one query of the kernel's distances
/// for all the points (each point alone, as [`kernel::Body::face_at`] answers it, when the body has
/// no such form). The kernel reads a distance below its own tolerance as 0, so a point near the
/// edge where two faces meet at a small angle is at 0 from both: NIST CTC-05's torus face 4480
/// (3.71 mm², beside torus 4448) had its interior point 0.6 µm from 4448's surface, within `tol`,
/// and was named 4448, so the PLC listed no face 4480. Faces within `tol` are therefore ranked by
/// the distance from their exact analytic surface (`surface_distance`), then by the kernel's
/// distance, then by order; a free-form face keeps the kernel's distance.
pub(super) fn faces_at(body: &kernel::Body, points: &[Option<Vec3>], tol: f64) -> Vec<Option<usize>> {
    let one = |p: Option<Vec3>| p.and_then(|p| body.face_at(p, tol));
    let at: Vec<(usize, Vec3)> = points.iter().enumerate().filter_map(|(k, p)| p.filter(|p| p.is_finite()).map(|p| (k, p))).collect();
    let batch = body.ops_body().and_then(|form| {
        let (ops, order) = &*form;
        ops.face_distances_within(order, &at.iter().map(|(_, p)| [p.x, p.y, p.z]).collect::<Vec<_>>(), tol).ok()
    });
    let Some(dists) = batch else { return points.iter().map(|p| one(*p)).collect() };
    let mut out = vec![None; points.len()];
    for (j, &(k, p)) in at.iter().enumerate() {
        let near: Vec<(f64, usize)> = dists
            .iter()
            .enumerate()
            .filter_map(|(f, row)| {
                let d = row.get(j).copied().flatten()?;
                (d <= tol).then_some((d, f))
            })
            .collect();
        out[k] = match near.len() {
            0 | 1 => near.first().map(|&(_, f)| f),
            _ => near
                .iter()
                .map(|&(d, f)| (surface_distance(body, f, p).unwrap_or(d), d, f))
                .min_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)).then(a.2.cmp(&b.2)))
                .map(|(_, _, f)| f),
        };
    }
    out
}

/// The distance from `p` to the exact surface of face `face` of `body` (unbounded, not the face),
/// for a plane and the analytic curved kinds; `None` for a free-form face.
fn surface_distance(body: &kernel::Body, face: usize, p: Vec3) -> Option<f64> {
    use kernel::{FaceSurface as S, FaceSurfaceKind as K};
    if let K::Analytic(S::Plane { normal, point }) = kernel::face_surface_kind(body, face) {
        return Some(dot(p - point, normal.vec()).abs());
    }
    match Surf::of(body, 0, face)? {
        Surf::Other { .. } | Surf::Plane { .. } => None,
        sf => sf.project(&[], p).map(|(q, _)| len(q - p)),
    }
}

/// Each body's facets, in facet order, with the sign each is counted with: a contact facet
/// (`~a|b`) counts for its first body and, turned, for its second. One pass over the facets.
fn owned_facets(tags: &[String], ids: &[&str]) -> Vec<Vec<(usize, f64)>> {
    let index: HashMap<&str, usize> = ids.iter().enumerate().map(|(i, id)| (*id, i)).collect();
    let mut out = vec![Vec::new(); ids.len()];
    for (f, t) in tags.iter().enumerate() {
        let owners: Vec<&str> = match t.strip_prefix('~') {
            Some(pair) => pair.split('|').collect(),
            None => vec![t.trim_start_matches('?').split('/').next().unwrap_or("")],
        };
        // a body named twice counts once, by its first place, as a search by position finds it
        let mut seen: Vec<usize> = Vec::new();
        for (k, o) in owners.iter().enumerate() {
            if let Some(&i) = index.get(o) {
                if !seen.contains(&i) {
                    seen.push(i);
                    out[i].push((f, if k == 0 { 1. } else { -1. }));
                }
            }
        }
    }
    out
}

/// How many times a body's facets (`owned_facets`) wind about `q` (1 inside, 0 outside): every
/// facet fanned from its first vertex.
fn wound(list: &[(usize, f64)], facets: &[Vec<Vec<u32>>], points: &[Vec3], q: Vec3) -> f64 {
    let mut w = 0.;
    for &(f, sign) in list {
        for ring in &facets[f] {
            let a = points[ring[0] as usize] - q;
            for pair in ring[1..].windows(2) {
                w += sign * solid_angle(a, points[pair[0] as usize] - q, points[pair[1] as usize] - q);
            }
        }
    }
    w / (4. * std::f64::consts::PI)
}

/// A point in each cavity of the facets: the facets that are not contact areas fall into closed
/// surfaces (joined by shared sides); one whose winding number about a point just off one of its
/// faces, on the side its outward normal points to, is -1 bounds a cavity (an outer surface gives
/// 0 there). The point is a face's interior point stepped along the face's outward normal (the
/// largest step that works first), kept only when every body's exact classification puts it
/// outside and every body's facets wind 0 about it. A surface on which no step works gives no
/// point (the mesher then names an unseeded region).
#[allow(clippy::too_many_arguments)]
fn cavities(
    s: &Sampler,
    bodies: &[&kernel::Body],
    owned_lists: &[Vec<(usize, f64)>],
    facets: &[Vec<Vec<u32>>],
    tags: &[String],
    facet_piece: &[usize],
    face_of: &[(usize, usize)],
    body_points: &[Vec<Option<Vec3>>],
    size: f64,
) -> Vec<Vec3> {
    let points = &s.pool.points;
    // Closed surfaces: union-find over the facets outside contact areas, by shared sides.
    let open: Vec<usize> = (0..facets.len()).filter(|&f| !tags[f].starts_with('~')).collect();
    let mut parent: Vec<usize> = (0..facets.len()).collect();
    fn root(parent: &mut [usize], mut x: usize) -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    }
    let mut first: HashMap<(u32, u32), usize> = HashMap::new();
    for &f in &open {
        for ring in &facets[f] {
            for k in 0..ring.len() {
                let side = key(ring[k], ring[(k + 1) % ring.len()]);
                match first.get(&side) {
                    Some(&g) => {
                        let (a, b) = (root(&mut parent, f), root(&mut parent, g));
                        parent[a] = b;
                    }
                    None => {
                        first.insert(side, f);
                    }
                }
            }
        }
    }
    let mut surfaces: Vec<Vec<usize>> = Vec::new();
    let mut index: HashMap<usize, usize> = HashMap::new();
    for &f in &open {
        let r = root(&mut parent, f);
        let k = *index.entry(r).or_insert_with(|| {
            surfaces.push(Vec::new());
            surfaces.len() - 1
        });
        surfaces[k].push(f);
    }
    // The winding number of a set of facets, each turning about its own body's outward normal.
    let wind = |set: &[usize], q: Vec3| {
        let mut w = 0.;
        for &f in set {
            for ring in &facets[f] {
                let a = points[ring[0] as usize] - q;
                for pair in ring[1..].windows(2) {
                    w += solid_angle(a, points[pair[0] as usize] - q, points[pair[1] as usize] - q);
                }
            }
        }
        w / (4. * std::f64::consts::PI)
    };
    // A point outside a body's exact box (widened by 1e-6 of its size) is outside the body, and a
    // point outside the box of a body's facets has winding number 0 about them (a closed surface
    // winds 0 about a point it does not enclose, far below the 0.25 decided on): neither is asked.
    // Each body's facets are listed once with their signs, in facet order, so a winding number
    // that is computed is the sum `winding` gives, term for term. With many bodies apart, asking
    // every body about every try took the most time of the PLC (version 13: 256 bodies, 22 s).
    let widen = |lo: Vec3, hi: Vec3, m: f64| (Vec3::new(lo.x - m, lo.y - m, lo.z - m), Vec3::new(hi.x + m, hi.y + m, hi.z + m));
    let body_boxes: Vec<Option<(Vec3, Vec3)>> = bodies
        .iter()
        .map(|b| b.exact_bounds().ok().map(|q| widen(q.min, q.max, 1e-6 * b.size().max(1.))))
        .collect();
    let owned: Vec<(&[(usize, f64)], Option<(Vec3, Vec3)>)> = owned_lists
        .iter()
        .map(|list| {
            let mut lo = Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
            let mut hi = Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
            for &(f, _) in list {
                for &v in facets[f].iter().flatten() {
                    let p = points[v as usize];
                    lo = Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
                    hi = Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
                }
            }
            (list.as_slice(), (lo.x <= hi.x).then(|| widen(lo, hi, 1e-6 * size.max(1.))))
        })
        .collect();
    let outside_box = |bx: &Option<(Vec3, Vec3)>, q: Vec3| {
        bx.is_some_and(|(lo, hi)| q.x < lo.x || q.y < lo.y || q.z < lo.z || q.x > hi.x || q.y > hi.y || q.z > hi.z)
    };
    let mut out = Vec::new();
    for set in &surfaces {
        let mut pieces: Vec<usize> = set.iter().map(|&f| facet_piece[f]).collect();
        pieces.sort_unstable();
        pieces.dedup();
        let mut found = None;
        'steps: for step in [1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 1e-4, 1e-5] {
            for &piece in &pieces {
                let (i, f) = face_of[piece];
                let Some(p) = body_points[i][f] else { continue };
                let Some(n) = s.cuts[i].face_normal_at(f, p).ok().flatten() else { continue };
                let q = p + n * (step * size);
                if !bodies.iter().zip(&body_boxes).all(|(b, bx)| outside_box(bx, q) || matches!(b.classify_point(q), Ok(kernel::PointClass::Outside)))
                    || owned.iter().any(|(list, bx)| !outside_box(bx, q) && wound(list, facets, points, q).abs() > 0.25)
                {
                    continue;
                }
                let w = wind(set, q);
                if (w + 1.).abs() < 0.25 {
                    found = Some(q);
                } else if w.abs() >= 0.25 {
                    continue;
                }
                // a point outside every body about which this surface winds 0 or -1 decides it
                break 'steps;
            }
        }
        out.extend(found);
    }
    out
}

/// A point strictly inside `body` and inside its facets: from the interior point of one of its
/// faces, a step against the face's outward normal (the largest that works first), checked by the
/// kernel's exact classification and by the winding number of the body's facets.
fn seed(body: &kernel::Body, owned: &[(usize, f64)], facets: &[Vec<Vec<u32>>], points: &[Vec3], h: f64) -> Option<Vec3> {
    // Each face's point is moved onto the face only when it is tried (by the kernel, as
    // `face_points` does, so the seed is the same): the first face usually gives the seed, and a
    // closest-point query per face of a body of many faces grows as the square of their count.
    let starts = super::face_starts(body).ok()?;
    let mut moved: Vec<Option<Option<Vec3>>> = vec![None; starts.len()];
    let size = body.size();
    // A try whose point lies outside the box of the body's facets, widened by the size, cannot be
    // inside the body (the facets' points lie on its boundary, at most the size apart, and no facet
    // lies farther than the size from the surface it samples), so it is skipped before the kernel
    // moves the face's point: its point is reckoned from the face's surface directly
    // (`onto_surface`), a long body's first, largest steps leave it through its thin side for
    // almost every face. The seed found is the same.
    let (lo, hi) = {
        let mut lo = Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let mut hi = Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        for &(f, _) in owned {
            for &v in facets[f].iter().flatten() {
                let p = points[v as usize];
                lo = Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
                hi = Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
            }
        }
        let m = h + 1e-6 * size;
        (Vec3::new(lo.x - m, lo.y - m, lo.z - m), Vec3::new(hi.x + m, hi.y + m, hi.z + m))
    };
    let outside = |q: Vec3| q.x < lo.x || q.y < lo.y || q.z < lo.z || q.x > hi.x || q.y > hi.y || q.z > hi.z;
    for step in [1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 1e-4, 1e-5] {
        for f in 0..starts.len() {
            let Some(start) = starts[f] else { continue };
            if moved[f].is_none() {
                if let Some(near) = super::onto_surface(body, f, start) {
                    if let Some(n) = body.face_normal_at(f, near).ok().flatten() {
                        if outside(near - n * (step * size)) {
                            continue;
                        }
                    }
                }
                moved[f] = Some(super::onto_face(body, f, start).ok());
            }
            let Some(Some(p)) = moved[f] else { continue };
            let Some(n) = body.face_normal_at(f, p).ok().flatten() else { continue };
            let q = p - n * (step * size);
            if matches!(body.classify_point(q), Ok(kernel::PointClass::Inside)) && (wound(owned, facets, points, q) - 1.).abs() < 0.25 {
                return Some(q);
            }
        }
    }
    None
}

/// `snaps` (each a facet's points and its plane's axis and coordinate) with the coordinate of every group of planes
/// normal to one axis that share points set to that of the group's first, the group's coordinates all within `tol` of
/// one another (a plane that would widen its group past `tol` is not joined to it, so no chain runs on).
fn flush_levels(snaps: Vec<(Vec<u32>, (usize, f64))>, tol: f64) -> Vec<(Vec<u32>, (usize, f64))> {
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    let mut parent: Vec<usize> = (0..snaps.len()).collect();
    // each group's least and greatest coordinate, at its root
    let mut span: Vec<(f64, f64)> = snaps.iter().map(|(_, (_, v))| (*v, *v)).collect();
    let mut first: HashMap<(u32, usize), usize> = HashMap::new();
    for (i, (points, (axis, _))) in snaps.iter().enumerate() {
        for &v in points {
            match first.get(&(v, *axis)) {
                Some(&j) => {
                    let (a, b) = (root(&mut parent, i), root(&mut parent, j));
                    let (lo, hi) = (span[a].0.min(span[b].0), span[a].1.max(span[b].1));
                    if a != b && hi - lo <= tol {
                        let (keep, gone) = (a.min(b), a.max(b));
                        parent[gone] = keep;
                        span[keep] = (lo, hi);
                    }
                }
                None => {
                    first.insert((v, *axis), i);
                }
            }
        }
    }
    let levels: Vec<(usize, f64)> = (0..snaps.len()).map(|i| snaps[root(&mut parent, i)].1).collect();
    snaps.into_iter().zip(levels).map(|((points, _), level)| (points, level)).collect()
}

/// Whether every point of `loops` lies exactly in one plane on the doubles: the exact sign of
/// orient3d (Shewchuk's adaptive predicate, crate `robust`) is 0 for each point against the first
/// two points of the outer loop and the first point not exactly collinear with them.
fn coplanar(loops: &[Vec<u32>], points: &[Vec3]) -> bool {
    let c3 = |v: u32| {
        let p = points[v as usize];
        robust::Coord3D { x: p.x, y: p.y, z: p.z }
    };
    let outer = &loops[0];
    let (a, b) = (outer[0], outer[1]);
    // Exactly collinear: every coordinate projection of the three points is (orient2d = 0).
    let collinear = |c: u32| {
        let (p, q, r) = (points[a as usize], points[b as usize], points[c as usize]);
        let o = |f: fn(Vec3) -> (f64, f64)| {
            let (pp, qq, rr) = (f(p), f(q), f(r));
            robust::orient2d(robust::Coord { x: pp.0, y: pp.1 }, robust::Coord { x: qq.0, y: qq.1 }, robust::Coord { x: rr.0, y: rr.1 })
        };
        o(|v| (v.x, v.y)) == 0. && o(|v| (v.y, v.z)) == 0. && o(|v| (v.z, v.x)) == 0.
    };
    let Some(&c) = outer.iter().find(|&&c| !collinear(c)) else { return false };
    loops.iter().flatten().all(|&d| robust::orient3d(c3(a), c3(b), c3(c), c3(d)) == 0.)
}

/// For each edge of the cut body, the first face that uses it.
/// Where each corner in `off` goes, among `triangles` of the kernel's mesh (corners index `positions`): the
/// nearest corner of a triangle it shares that is not in `off` (the lower index on a tie). A corner whose
/// triangles all have their other corners in `off` too goes nowhere and is left as it is.
fn collapsed(triangles: &[[u32; 3]], off: &std::collections::HashSet<u32>, positions: &[Vec3]) -> HashMap<u32, u32> {
    let mut to: HashMap<u32, (f64, u32)> = HashMap::new();
    for t in triangles {
        for &k in t.iter().filter(|k| off.contains(k)) {
            for &n in t.iter().filter(|n| !off.contains(n)) {
                let d = len(positions[n as usize] - positions[k as usize]);
                let e = to.entry(k).or_insert((f64::INFINITY, n));
                if d < e.0 || (d == e.0 && n < e.1) {
                    *e = (d, n);
                }
            }
        }
    }
    to.into_iter().map(|(k, (_, n))| (k, n)).collect()
}

/// The kernel's points `inner` (corners of `triangles`, which index `positions`) crowded within `floor` of one another,
/// made one by folding the triangles' edges no longer than `floor`, one at a time, shortest first (by length, then the
/// two points' numbers), each corner taken where it goes through `stray`. An edge is folded by sending one end (in
/// `stray`, with every point that went to it) to the other, which stays where it is: the end with the higher number
/// first, else the other; a point not in `inner` (on an edge, where some went) never moves. A fold is made only if it
/// leaves `triangles` (a triangle two of whose corners become one left out) as closed as they were and turns none of
/// them: no edge used by more triangles one way than once (or than it was), none left by one triangle that two used,
/// or used by one that none did; no triangle left out comes back, and none turns to face the other way. An edge that
/// neither fold passes is passed over, and the others are still folded.
fn crowded(triangles: &[[u32; 3]], mut inner: Vec<u32>, positions: &[Vec3], floor: f64, weld: f64, stray: &mut HashMap<u32, u32>) {
    use std::cmp::Reverse;
    fn whole(v: [u32; 3]) -> Option<[u32; 3]> {
        (v[0] != v[1] && v[1] != v[2] && v[2] != v[0]).then_some(v)
    }
    let normal = |v: [u32; 3]| {
        let [a, b, c] = v.map(|k| positions[k as usize]);
        cross(b - a, c - a)
    };
    let dist = |a: u32, b: u32| len(positions[a as usize] - positions[b as usize]);
    inner.sort_unstable();
    inner.dedup();
    let own: HashSet<u32> = inner.iter().copied().collect();
    // where each corner goes now, the corners that go to each point, and the triangles at each point
    let mut to: HashMap<u32, u32> = HashMap::new();
    for t in triangles {
        for &k in t {
            to.entry(k).or_insert(*stray.get(&k).unwrap_or(&k));
        }
    }
    // Points within `weld` of one another (the PLC's pool joins them later in any case) are one first, a point on an
    // edge before the face's own, then the lower number: else two numbers of one spot (NIST FTC-07 rd, 0 to 1e-11 mm
    // apart) give triangles without area, whose normal turns against every other, and no fold between them is made.
    {
        let mut images: Vec<u32> = to.values().copied().collect();
        images.sort_unstable_by_key(|&k| (own.contains(&k), k));
        images.dedup();
        let cell = |q: Vec3| [(q.x / weld).floor() as i64, (q.y / weld).floor() as i64, (q.z / weld).floor() as i64];
        let mut grid: HashMap<[i64; 3], Vec<u32>> = HashMap::new();
        let mut one: HashMap<u32, u32> = HashMap::new();
        for k in images {
            let (q, c) = (positions[k as usize], cell(positions[k as usize]));
            let mut found = None;
            'near: for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        for &r in grid.get(&[c[0] + dx, c[1] + dy, c[2] + dz]).into_iter().flatten() {
                            if len(positions[r as usize] - q) <= weld {
                                found = Some(r);
                                break 'near;
                            }
                        }
                    }
                }
            }
            match found {
                Some(r) => {
                    one.insert(k, r);
                }
                None => grid.entry(c).or_default().push(k),
            }
        }
        for v in to.values_mut() {
            if let Some(&r) = one.get(v) {
                *v = r;
            }
        }
    }
    let mut members: HashMap<u32, Vec<u32>> = HashMap::new();
    for (&k, &v) in &to {
        members.entry(v).or_default().push(k);
    }
    let mut cur: Vec<[u32; 3]> = triangles.iter().map(|t| t.map(|k| to[&k])).collect();
    let mut around: HashMap<u32, Vec<usize>> = HashMap::new();
    let mut edges: HashMap<(u32, u32), i64> = HashMap::new();
    for (n, v) in cur.iter().enumerate() {
        if let Some(v) = whole(*v) {
            for j in 0..3 {
                around.entry(v[j]).or_default().push(n);
                *edges.entry((v[j], v[(j + 1) % 3])).or_default() += 1;
            }
        }
    }
    let movable = |k: u32| own.contains(&k);
    let short = |a: u32, b: u32| a != b && (movable(a) || movable(b)) && dist(a, b) <= floor;
    let mut heap: std::collections::BinaryHeap<Reverse<(u64, u32, u32)>> = std::collections::BinaryHeap::new();
    let push = |heap: &mut std::collections::BinaryHeap<Reverse<(u64, u32, u32)>>, a: u32, b: u32| {
        if short(a, b) {
            heap.push(Reverse((dist(a, b).to_bits(), a.min(b), a.max(b))));
        }
    };
    for v in cur.iter().filter_map(|v| whole(*v)) {
        for j in 0..3 {
            push(&mut heap, v[j], v[(j + 1) % 3]);
        }
    }
    let mut gone: HashSet<u32> = HashSet::new();
    let mut tried: HashSet<(u32, u32)> = HashSet::new();
    while let Some(Reverse((_, a, b))) = heap.pop() {
        if gone.contains(&a) || gone.contains(&b) || !tried.insert((a, b)) {
            continue;
        }
        let tris: Vec<usize> = {
            let mut t: Vec<usize> = around.get(&a).into_iter().chain(around.get(&b)).flatten().copied().filter(|&n| whole(cur[n]).is_some()).collect();
            t.sort_unstable();
            t.dedup();
            t
        };
        if !tris.iter().any(|&n| cur[n].contains(&a) && cur[n].contains(&b)) {
            continue;
        }
        for (k, r) in [(b, a), (a, b)] {
            if !movable(k) {
                continue;
            }
            let after: Vec<Option<[u32; 3]>> = tris.iter().map(|&n| whole(cur[n].map(|x| if x == k { r } else { x }))).collect();
            let before: Vec<[u32; 3]> = tris.iter().map(|&n| cur[n]).collect();
            let turned = before.iter().zip(&after).any(|(b, a)| matches!(a, Some(a) if a != b && dot(normal(*a), normal(*b)) <= 0.));
            if turned {
                continue;
            }
            let mut delta: HashMap<(u32, u32), i64> = HashMap::new();
            for (v, d) in before.iter().map(|b| (Some(*b), -1)).chain(after.iter().map(|a| (*a, 1))) {
                if let Some(v) = v {
                    for j in 0..3 {
                        *delta.entry((v[j], v[(j + 1) % 3])).or_default() += d;
                    }
                }
            }
            let count = |e: (u32, u32)| *edges.get(&e).unwrap_or(&0);
            let closed = delta.keys().all(|&(u, w)| {
                let (f0, b0) = (count((u, w)), count((w, u)));
                let (f1, b1) = (f0 + delta.get(&(u, w)).unwrap_or(&0), b0 + delta.get(&(w, u)).unwrap_or(&0));
                f1 <= f0.max(1) && b1 <= b0.max(1) && (f1 + b1 == f0 + b0 || f1 + b1 == 0 || (f1 == 1 && b1 == 1))
            });
            if !closed {
                continue;
            }
            for (e, d) in delta {
                *edges.entry(e).or_default() += d;
            }
            for (&n, a) in tris.iter().zip(&after) {
                cur[n] = cur[n].map(|x| if x == k { r } else { x });
                if a.is_some() && !around.get(&r).is_some_and(|l| l.contains(&n)) {
                    around.entry(r).or_default().push(n);
                }
            }
            around.remove(&k);
            let moved = members.remove(&k).unwrap_or_default();
            members.entry(r).or_default().extend(moved);
            gone.insert(k);
            // the new edges at r
            let next: Vec<u32> = around.get(&r).into_iter().flatten().filter_map(|&n| whole(cur[n])).flatten().collect();
            for w in next {
                push(&mut heap, r, w);
            }
            break;
        }
    }
    for (&r, ks) in &members {
        for &k in ks {
            if k != r {
                stray.insert(k, r);
            } else {
                stray.remove(&k);
            }
        }
    }
}

fn edge_faces(topo: kernel::topology::BodyTopology<'_>) -> Vec<Option<usize>> {
    let mut out = vec![None; topo.edge_count()];
    for f in 0..topo.face_count() {
        for &(edge, _) in topo.face_edge_loops(f).iter().flatten().flatten() {
            if let Some(slot) = out.get_mut(edge as usize) {
                slot.get_or_insert(f);
            }
        }
    }
    out
}

/// Coincident edges share samples; then every segment is refined, and shared again; flat quads of
/// locked triangles are split, and refined and shared again, until none is left (8 rounds at most,
/// else the face is `surface`). The face named is one whose triangles the last round still changed
/// (the first triangle it added that is alive), not merely the first face of the body.
/// The cylinder a free-form face is laid out by, with its lattice step, when the face is a narrow band shaped as one
/// (NIST FTC-07 e2 face 6691, a fillet of radius about 0.43 mm stored as a B-spline, 232 mm long and 0.4 mm wide, laid
/// on the version 6 sampling in 154 triangles down to 0.56 degrees, which left flat tetrahedra where the same fillet
/// stored as a cylinder gets 2,744 at 27.8): narrower than the size over [`BAND_NARROW`] (twice its kernel triangles'
/// area over its boundary's length), longer than the size (half that length), its kernel triangles with one under
/// [`BAND_NEEDLE_DEG`], and every point of its kernel triangles and its boundary within [`FIT_SHARE`] of the curve
/// tolerance of the cylinder fitted to them (`lattice::fit_cylinder`), of a radius at most ten widths. The cylinder only
/// places the lattice's points: each is put on the face's own surface, and the face keeps its kind. Any other face:
/// None, and it is sampled as before.
fn fitted_band(s: &Sampler, h: f64, triangles: &[[Vec3; 3]], rings: &[Vec<u32>]) -> Option<(lattice::Revolution, f64)> {
    let area: f64 = triangles.iter().map(|[a, b, c]| len(cross(*b - *a, *c - *a)) / 2.).sum();
    let perimeter: f64 = rings.iter().map(|r| (0..r.len()).map(|k| len(s.p(r[(k + 1) % r.len()]) - s.p(r[k]))).sum::<f64>()).sum();
    if !(area > 0. && perimeter > 0.) {
        return None;
    }
    let width = 2. * area / perimeter;
    if !(width * BAND_NARROW < h && perimeter / 2. > h) {
        return None;
    }
    let corner = |p: Vec3, q: Vec3, r: Vec3| {
        let (u, v) = (q - p, r - p);
        let c = dot(u, v) / (len(u) * len(v));
        if c.is_finite() { c.clamp(-1., 1.).acos().to_degrees() } else { 0. }
    };
    let flattest = triangles.iter().map(|&[a, b, c]| corner(a, b, c).min(corner(b, c, a)).min(corner(c, a, b))).fold(180., f64::min);
    if !(flattest < BAND_NEEDLE_DEG) {
        return None;
    }
    let mut points: Vec<Vec3> = triangles.iter().flatten().copied().collect();
    points.extend(rings.iter().flatten().map(|&v| s.p(v)));
    let (origin, axis, radius, residual) = lattice::fit_cylinder(&points)?;
    let tol = s.sizing.tolerance.unwrap_or(h);
    if !(residual <= FIT_SHARE * tol && radius <= 10. * width) {
        return None;
    }
    let rev = lattice::Revolution::cylinder(origin, axis, radius)?;
    Some((rev, h.min((8. * radius * tol).sqrt())))
}

/// A free-form piece narrower than the size over this is a band ([`fitted_band`]).
const BAND_NARROW: f64 = 8.;
/// The share of the curve tolerance within which a free-form band's points must lie of the cylinder fitted to them
/// ([`fitted_band`]): the lattice it places is then off the face by far less than the tolerance before its points are
/// put on the face.
const FIT_SHARE: f64 = 0.01;

/// The size near the faces with a size of their own (contract version 16 section 23): at distance d from a sample of such a
/// face, that face's size and d / 2, as the mesher grades the volume (version 6 section 8). Its samples, by a balanced
/// k-d tree in one array: the median of each range splits it, by x, y and z in turn.
struct SizeNear {
    points: Vec<([f64; 3], f64)>,
    /// The least size of all.
    least: f64,
}

impl SizeNear {
    fn new(mut points: Vec<([f64; 3], f64)>) -> Option<SizeNear> {
        fn arrange(points: &mut [([f64; 3], f64)], axis: usize) {
            if points.len() > 1 {
                let m = points.len() / 2;
                points.select_nth_unstable_by(m, |p, q| p.0[axis].total_cmp(&q.0[axis]));
                let (low, high) = points.split_at_mut(m);
                arrange(low, (axis + 1) % 3);
                arrange(&mut high[1..], (axis + 1) % 3);
            }
        }
        arrange(&mut points, 0);
        let least = points.iter().map(|p| p.1).reduce(f64::min)?;
        Some(SizeNear { points, least })
    }

    /// The least of `h` and every sample's size and half its distance from `x`.
    fn at(&self, x: Vec3, h: f64) -> f64 {
        fn visit(points: &[([f64; 3], f64)], axis: usize, x: &[f64; 3], least: f64, best: &mut f64) {
            if points.is_empty() {
                return;
            }
            let m = points.len() / 2;
            let (p, size) = &points[m];
            let d = (0..3).map(|k| (p[k] - x[k]) * (p[k] - x[k])).sum::<f64>().sqrt();
            *best = best.min(size + d / 2.);
            let side = x[axis] - p[axis];
            let (near, far) = if side < 0. { (&points[..m], &points[m + 1..]) } else { (&points[m + 1..], &points[..m]) };
            visit(near, (axis + 1) % 3, x, least, best);
            if least + side.abs() / 2. < *best {
                visit(far, (axis + 1) % 3, x, least, best);
            }
        }
        let mut best = h;
        visit(&self.points, 0, &[x.x, x.y, x.z], self.least, &mut best);
        best
    }
}

/// How near another sample a point that grades a face may lie ([`grade`]), in the size there.
const GRADE_APART: f64 = 0.6;

/// Adds samples to the faces beside those with a size of their own, so that their triangles grow from the shared fine edge
/// as the size does ([`SizeNear`]): without them such a face is fanned out from that edge to its own far samples (a hole's
/// wall under a rounded edge sampled 7 times finer: 3.6 degrees). First the edges, each segment longer than the size at its
/// middle split there; then the sides inside the faces, the longest first, but none whose middle lies nearer than
/// [`GRADE_APART`] of the size to another sample, the triangles flipped after each pass, until no side is left to split.
/// (Every long side split at once, as [`Sampler::refine`] does, puts a row of points as close as the fine edge's own half
/// way along the fan.) Nothing where no face has a size of its own.
fn grade(s: &mut Sampler) -> Result<(), Unsampled> {
    if !s.sized {
        return Ok(());
    }
    let mut sizes: std::collections::BTreeMap<u32, f64> = std::collections::BTreeMap::new();
    let mut give = |v: u32, h: f64| {
        let least = sizes.entry(v).or_insert(h);
        *least = h.min(*least);
    };
    for (line, &h) in s.lines.iter().zip(&s.line_h).filter(|(_, h)| **h < s.sizing.h) {
        line.iter().for_each(|&v| give(v, h));
    }
    for (t, tri) in s.tris.iter().enumerate().filter(|&(t, _)| s.alive[t]) {
        let h = s.pieces[s.tri_piece[t]].h;
        if h < s.sizing.h {
            tri.iter().for_each(|&v| give(v, h));
        }
    }
    let Some(near) = SizeNear::new(sizes.into_iter().map(|(v, h)| (s.p(v), h)).map(|(p, h)| ([p.x, p.y, p.z], h)).collect()) else { return Ok(()) };
    for edges in [true, false] {
        loop {
            if past_deadline() {
                return Err(Unsampled(0, 0, Some(OUT_OF_TIME), None));
            }
            let mut todo: Vec<(f64, u32, u32, f64)> = Vec::new();
            for (a, b) in s.segments() {
                if s.segs.contains_key(&key(a, b)) != edges {
                    continue;
                }
                let (pa, pb) = (s.p(a), s.p(b));
                let (l, size) = (len(pb - pa), near.at(mid(pa, pb), s.size_of(a, b)));
                if l > size * (1. + 1e-9) {
                    todo.push((l, a, b, size));
                }
            }
            todo.sort_by(|x, y| y.0.total_cmp(&x.0).then((x.1, x.2).cmp(&(y.1, y.2))));
            let mut placed: Vec<Vec3> = Vec::new();
            for (_, a, b, size) in todo {
                let sides = s.sides.get(&key(a, b)).cloned().unwrap_or_default();
                if !edges && sides.is_empty() {
                    continue;
                }
                let p = s.split_point(a, b).ok_or_else(|| s.unsampled(a, b))?;
                let apart = |q: Vec3| len(q - p) >= GRADE_APART * size;
                if !edges && !(placed.iter().all(|&q| apart(q)) && sides.iter().flat_map(|&t| s.tris[t]).all(|v| v == a || v == b || apart(s.p(v)))) {
                    continue;
                }
                let m = s.pool.at(p);
                if m == a || m == b {
                    continue;
                }
                s.split(a, b, m);
                placed.push(p);
            }
            if s.triangles() > MAX_TRIANGLES {
                return Err(Unsampled::triangles(s.triangles()));
            }
            if placed.is_empty() {
                break;
            }
            s.share();
            s.grading = true;
            s.flip();
            s.grading = false;
        }
    }
    settle(s)
}

fn settle(s: &mut Sampler) -> Result<(), Unsampled> {
    let mut from = 0;
    // 8 rounds; 16 where a contact area lies on a free-form surface (version 16 section 6.3; coordinator
    // decision of 2026-12-22): its flat quads are fanned again as the rows of the surface's samples meet,
    // fewer each round (an imported half cylinder in a box at h 0.5: 12 rounds). No mesh made before has
    // such a piece (they were refused), so every other mesh keeps the 8 rounds and is unchanged.
    let rounds = if s.pieces.iter().any(|p| p.tag.starts_with('~') && matches!(p.surf, Some(Surf::Other { .. }))) { 16 } else { 8 };
    for _ in 0..rounds {
        from = s.tris.len();
        s.refine()?;
        let shared = s.share();
        let flipped = s.flip();
        let split = s.unflatten()?;
        if !shared && !split && !flipped {
            return Ok(());
        }
    }
    let t = (from..s.alive.len()).find(|&t| s.alive[t]).or_else(|| s.alive.iter().position(|&x| x)).unwrap_or(0);
    let face = s.pieces.get(s.tri_piece.get(t).copied().unwrap_or(0)).map(|p| p.face).unwrap_or((0, 0));
    Err(Unsampled(face.0, face.1, None, None))
}

/// The loops of face `f` as vertex rings, each edge's polyline in the loop's direction, chained;
/// `None` when an edge has no polyline.
fn rings(s: &Sampler, topo: kernel::topology::BodyTopology<'_>, lines: &[Option<usize>], f: usize) -> Option<Vec<Vec<u32>>> {
    let mut out = Vec::new();
    for uses in topo.face_edge_loops(f)? {
        let mut ring: Vec<u32> = Vec::new();
        for (edge, forward) in uses {
            let l = (*lines.get(edge as usize)?)?;
            let mut run = s.lines[l].clone();
            if !forward {
                run.reverse();
            }
            if let Some(&last) = ring.last() {
                if run.first() != Some(&last) && run.last() == Some(&last) {
                    run.reverse();
                }
            }
            ring.extend(run);
        }
        ring.dedup();
        if ring.len() > 1 && ring.first() == ring.last() {
            ring.pop();
        }
        if ring.len() >= 3 {
            out.push(ring);
        }
    }
    (!out.is_empty()).then_some(out)
}

#[cfg(test)]
mod tests {
    use super::{FACE_COPY_FACES, face_alone, face_body, one_face_record};
    use kernel::api::record::Vec3;
    use solidcraft_kernel as kernel;

    /// The triangles left after `stray` (each corner taken through it, those two of whose corners become one left out).
    fn left(triangles: &[[u32; 3]], stray: &std::collections::HashMap<u32, u32>) -> Vec<([u32; 3], [u32; 3])> {
        let to = |k: u32| *stray.get(&k).unwrap_or(&k);
        triangles.iter().map(|t| (*t, t.map(to))).filter(|(_, v)| v[0] != v[1] && v[1] != v[2] && v[2] != v[0]).collect()
    }

    /// Each edge of `tris` used once each way, or once, by one triangle; and the edges used once.
    fn open_edges(tris: &[[u32; 3]]) -> std::collections::BTreeSet<(u32, u32)> {
        let mut used: std::collections::HashMap<(u32, u32), u32> = std::collections::HashMap::new();
        for v in tris {
            for j in 0..3 {
                *used.entry((v[j], v[(j + 1) % 3])).or_default() += 1;
            }
        }
        assert!(used.values().all(|&n| n == 1), "an edge used twice the same way: {used:?}");
        used.keys().filter(|&&(a, b)| !used.contains_key(&(b, a))).copied().collect()
    }

    fn normal(positions: &[Vec3], v: [u32; 3]) -> Vec3 {
        let [a, b, c] = v.map(|k| positions[k as usize]);
        super::cross(b - a, c - a)
    }

    /// A disk of radius 1 in z = 0 (6 points on its rim, 6..12) about a hexagon of radius `r` (0..6), its centre 12,
    /// all turned up: 6 triangles of the hexagon's fan and 12 between the hexagon and the rim.
    fn crowded_disk(r: f64) -> (Vec<Vec3>, Vec<[u32; 3]>) {
        let at = |radius: f64, j: u32| {
            let a = std::f64::consts::TAU * j as f64 / 6.;
            Vec3::new(radius * a.cos(), radius * a.sin(), 0.)
        };
        let mut positions: Vec<Vec3> = (0..6).map(|j| at(r, j)).collect();
        positions.extend((0..6).map(|j| at(1., j)));
        positions.push(Vec3::new(r * 0.1, -r * 0.2, 0.));
        let mut triangles = Vec::new();
        for j in 0..6 {
            let n = (j + 1) % 6;
            triangles.push([12, j, n]);
            triangles.push([j, 6 + j, 6 + n]);
            triangles.push([j, 6 + n, n]);
        }
        (positions, triangles)
    }

    #[test]
    fn crowded_kernel_points_become_one_and_leave_the_face_closed_and_unturned() {
        let (positions, triangles) = crowded_disk(1e-6);
        let rim: std::collections::BTreeSet<(u32, u32)> = (0..6).map(|j| (6 + j, 6 + (j + 1) % 6)).collect();
        assert_eq!(open_edges(&triangles), rim);
        assert!(triangles.iter().all(|&t| normal(&positions, t).z > 0.));
        let mut stray = std::collections::HashMap::new();
        super::crowded(&triangles, (0..6).chain([12]).collect(), &positions, 1e-3, 1e-12, &mut stray);
        let kept = left(&triangles, &stray);
        // the seven points are one, and the disk is the rim's fan about it
        let centres: std::collections::BTreeSet<u32> = (0..6).chain([12]).map(|k| *stray.get(&k).unwrap_or(&k)).collect();
        assert_eq!(centres.len(), 1, "{stray:?}");
        assert_eq!(kept.len(), 6);
        let tris: Vec<[u32; 3]> = kept.iter().map(|(_, v)| *v).collect();
        assert_eq!(open_edges(&tris), rim);
        for (was, v) in &kept {
            assert!(super::dot(normal(&positions, *v), normal(&positions, *was)) > 0., "{was:?} turned as {v:?}");
        }
        // points further apart than the floor are left as they are
        let (positions, triangles) = crowded_disk(2e-3);
        let mut stray = std::collections::HashMap::new();
        super::crowded(&triangles, (0..6).chain([12]).collect(), &positions, 1e-3, 1e-12, &mut stray);
        assert!(stray.is_empty(), "{stray:?}");
    }

    /// A chain of `n` points `step` apart along x in z = 0 (0..n), closed by a rim: the left end L (n), the top T
    /// (n + 1), the right end R (n + 2) and the bottom B (n + 3), all turned up.
    fn chain(n: u32, step: f64) -> (Vec<Vec3>, Vec<[u32; 3]>) {
        let mid = step * (n - 1) as f64 / 2.;
        let mut positions: Vec<Vec3> = (0..n).map(|i| Vec3::new(step * i as f64, 0., 0.)).collect();
        positions.extend([(-1., 0.), (mid, 1.), (step * (n - 1) as f64 + 1., 0.), (mid, -1.)].map(|(x, y)| Vec3::new(x, y, 0.)));
        let (l, t, r, b) = (n, n + 1, n + 2, n + 3);
        let mut triangles = vec![[l, 0, t], [l, b, 0], [n - 1, r, t], [n - 1, b, r]];
        for i in 0..n - 1 {
            triangles.push([i, i + 1, t]);
            triangles.push([i + 1, i, b]);
        }
        (positions, triangles)
    }

    #[test]
    fn crowded_kernel_points_fold_shortest_edge_first_onto_a_point_that_stays() {
        // three points 0.8 floors apart: the edge 0-1 (the lower numbers of two of one length) folds first, 1 onto 0;
        // then 0 and 2 are 1.6 floors apart and stay
        let (positions, triangles) = chain(3, 0.8e-3);
        let mut stray = std::collections::HashMap::new();
        super::crowded(&triangles, vec![0, 1, 2], &positions, 1e-3, 1e-12, &mut stray);
        assert_eq!(stray, std::collections::HashMap::from([(1, 0)]));
        let kept = left(&triangles, &stray);
        let tris: Vec<[u32; 3]> = kept.iter().map(|(_, v)| *v).collect();
        assert_eq!(open_edges(&tris), [(3, 6), (6, 5), (5, 4), (4, 3)].into_iter().collect());
        for (was, v) in &kept {
            assert!(super::dot(normal(&positions, *v), normal(&positions, *was)) > 0., "{was:?} turned as {v:?}");
        }
    }

    #[test]
    fn an_edge_that_would_turn_a_triangle_is_passed_over_and_the_others_still_fold() {
        // the needle fan of the next test (0, 1 kept apart) beside a crowded disk 10 mm off (its points 6 to 18)
        let positions: Vec<Vec3> = [(0., 0.), (-5e-4, 0.), (-2e-4, -1.), (-2e-4, -0.5), (-1., 1.), (-1., -1.)].map(|(x, y)| Vec3::new(x, y, 0.)).to_vec();
        let mut triangles: Vec<[u32; 3]> = vec![[1, 2, 3], [1, 3, 0], [1, 0, 4], [1, 4, 5], [1, 5, 2]];
        let (disk, around) = crowded_disk(1e-6);
        let mut positions = positions;
        positions.extend(disk.iter().map(|q| Vec3::new(q.x + 10., q.y, q.z)));
        triangles.extend(around.iter().map(|t| t.map(|k| k + 6)));
        let mut stray = std::collections::HashMap::new();
        super::crowded(&triangles, [0, 1].into_iter().chain((6..12).chain([18])).collect(), &positions, 1e-3, 1e-12, &mut stray);
        assert!(!stray.contains_key(&0) && !stray.contains_key(&1), "{stray:?}");
        let centres: std::collections::BTreeSet<u32> = (6..12).chain([18]).map(|k| *stray.get(&k).unwrap_or(&k)).collect();
        assert_eq!(centres.len(), 1, "{stray:?}");
        let kept = left(&triangles, &stray);
        for (was, v) in &kept {
            assert!(super::dot(normal(&positions, *v), normal(&positions, *was)) > 0., "{was:?} turned as {v:?}");
        }
        let tris: Vec<[u32; 3]> = kept.iter().map(|(_, v)| *v).collect();
        open_edges(&tris);
    }

    #[test]
    fn numbers_of_one_spot_are_one_before_folding() {
        // the crowded disk whose centre has three numbers (12, 13, 14, at one spot), each taking a third of its fan,
        // joined by triangles without area: a fold of two of them leaves a triangle without area on the third, whose
        // normal (0) "turns", and no fold was made; welded first, the disk folds to one point, closed and unturned
        let (mut positions, _) = crowded_disk(1e-6);
        positions.push(positions[12]);
        positions.push(positions[12]);
        let fan = [[12, 0, 1], [12, 1, 2], [12, 2, 13], [13, 2, 3], [13, 3, 4], [13, 4, 14], [14, 4, 5], [14, 5, 0], [14, 0, 12], [12, 13, 14]];
        let triangles: Vec<[u32; 3]> = fan.into_iter().chain((0..6).flat_map(|j| [[j, 6 + j, 6 + (j + 1) % 6], [j, 6 + (j + 1) % 6, (j + 1) % 6]])).collect();
        let mut stray = std::collections::HashMap::new();
        super::crowded(&triangles, (0..6).chain([12, 13, 14]).collect(), &positions, 1e-3, 1e-12, &mut stray);
        let centres: std::collections::BTreeSet<u32> = (0..6).chain([12, 13, 14]).map(|k| *stray.get(&k).unwrap_or(&k)).collect();
        assert_eq!(centres.len(), 1, "{stray:?}");
        let kept = left(&triangles, &stray);
        assert_eq!(kept.len(), 6);
        let tris: Vec<[u32; 3]> = kept.iter().map(|(_, v)| *v).collect();
        assert_eq!(open_edges(&tris), (0..6).map(|j| (6 + j, 6 + (j + 1) % 6)).collect());
        for (was, v) in &kept {
            if super::len(normal(&positions, *was)) > 0. {
                assert!(super::dot(normal(&positions, *v), normal(&positions, *was)) > 0., "{was:?} turned as {v:?}");
            }
        }
    }

    #[test]
    fn crowded_kernel_points_are_not_merged_where_a_triangle_would_turn_or_the_face_open() {
        // in z = 0, point 1 with its fan 2, 3, 0, 4, 5 and point 0 5e-4 from it: the line from 2 to 3 runs between them,
        // so moving 1 onto 0 turns the fan's needle 1-2-3, and 1 is kept
        let positions: Vec<Vec3> = [(0., 0.), (-5e-4, 0.), (-2e-4, -1.), (-2e-4, -0.5), (-1., 1.), (-1., -1.)].map(|(x, y)| Vec3::new(x, y, 0.)).to_vec();
        let triangles = vec![[1, 2, 3], [1, 3, 0], [1, 0, 4], [1, 4, 5], [1, 5, 2]];
        assert!(triangles.iter().all(|&t| normal(&positions, t).z > 0.));
        assert!(normal(&positions, [0, 2, 3]).z < 0.);
        let mut stray = std::collections::HashMap::new();
        super::crowded(&triangles, vec![0, 1], &positions, 1e-3, 1e-12, &mut stray);
        assert!(stray.is_empty(), "{stray:?}");
        // the centres of two fans (in z = 0 and in x = 1e-5) 1e-5 apart, which share no triangle: moving one onto the
        // other would leave every edge used as it was and turn nothing, but pinch the two faces into one point
        let mut positions = vec![Vec3::new(0., 0., 0.)];
        positions.extend([(1., 0.), (0., 1.), (-1., 0.), (0., -1.)].map(|(x, y)| Vec3::new(x, y, 0.)));
        positions.push(Vec3::new(1e-5, 0., 0.));
        positions.extend([(1., 0.), (0., 1.), (-1., 0.), (0., -1.)].map(|(y, z)| Vec3::new(1e-5, y, z)));
        let triangles: Vec<[u32; 3]> = (0..4).flat_map(|j| [[0, 1 + j, 1 + (j + 1) % 4], [5, 6 + j, 6 + (j + 1) % 4]]).collect();
        let mut stray = std::collections::HashMap::new();
        super::crowded(&triangles, vec![0, 5], &positions, 1e-3, 1e-12, &mut stray);
        assert!(stray.is_empty(), "{stray:?}");
    }

    #[test]
    fn planes_normal_to_one_axis_that_share_points_within_the_tolerance_take_the_first_level() {
        let z = 20.;
        let lower = 19.999999999999993;
        // a plate's top (points 0 to 5, its hole's rim 2 to 5) and a pin's top on the rim, 7e-15 apart: one level
        let snaps = vec![(vec![0, 1, 2, 3, 4, 5], (2, z)), (vec![2, 3, 4, 5], (2, lower))];
        let flush = super::flush_levels(snaps, 1e-6);
        assert_eq!(flush.iter().map(|(_, l)| *l).collect::<Vec<_>>(), vec![(2, z), (2, z)]);
        // a third plane sharing a point with the pin's only takes it too
        let snaps = vec![(vec![0, 1], (2, z)), (vec![1, 2], (2, lower)), (vec![2, 3], (2, z - 5e-7))];
        assert!(super::flush_levels(snaps, 1e-6).iter().all(|(_, l)| *l == (2, z)));
        // further apart than the tolerance, on another axis, or sharing no point: each keeps its own
        for (other, tol) in [((2, z - 1e-3), 1e-6), ((1, lower), 1e-6)] {
            let snaps = vec![(vec![0, 1, 2], (2, z)), (vec![2, 3], other)];
            assert_eq!(super::flush_levels(snaps, tol)[1].1, other);
        }
        let snaps = vec![(vec![0, 1], (2, z)), (vec![2, 3], (2, lower))];
        assert_eq!(super::flush_levels(snaps, 1e-6)[1].1, (2, lower));
        // a chain whose steps are each within the tolerance but whose ends are not: the third keeps its own
        let snaps = vec![(vec![0, 1], (2, z)), (vec![1, 2], (2, z - 6e-7)), (vec![2, 3], (2, z - 1.2e-6))];
        let levels: Vec<f64> = super::flush_levels(snaps, 1e-6).iter().map(|(_, l)| l.1).collect();
        assert_eq!(levels, vec![z, z, z - 1.2e-6]);
    }

    /// A sampler of straight lines only, for the twin tests: no bodies, size `h`, welding within `tol`.
    fn line_sampler(h: f64, tol: f64) -> super::Sampler {
        super::Sampler {
            centroids_from: 0,
            pool: super::super::Pool::new(tol),
            cuts: Vec::new(),
            sizing: super::Sizing { h, tolerance: Some(0.1), edge_points: false, contact_pairs: false },
            sized: false,
            grading: false,
            lines: Vec::new(),
            curves: Vec::new(),
            along: Default::default(),
            curved_line: Vec::new(),
            line_sampled: Vec::new(),
            line_step: Vec::new(),
            line_h: Vec::new(),
            line_cap: Vec::new(),
            line_rows: Vec::new(),
            line_graded: Vec::new(),
            line_twin: Vec::new(),
            line_length0: Vec::new(),
            line_body: Vec::new(),
            line_face: Vec::new(),
            line_faces: Vec::new(),
            tris: Vec::new(),
            tri_piece: Vec::new(),
            alive: Vec::new(),
            pieces: Vec::new(),
            segs: std::collections::HashMap::new(),
            sides: std::collections::HashMap::new(),
            charts: std::collections::HashMap::new(),
            uv: Default::default(),
            found: Default::default(),
            feet: Default::default(),
            deviations: Default::default(),
            piece_step: std::collections::HashMap::new(),
        }
    }

    /// Adds a straight polyline of `body` through `points` to `s`; its index.
    fn add_line(s: &mut super::Sampler, body: usize, points: &[Vec3]) -> usize {
        let ids: Vec<u32> = points.iter().map(|&p| s.pool.at(p)).collect();
        let (a, b) = (points[0], *points.last().expect("points"));
        let l = s.lines.len();
        for w in ids.windows(2) {
            s.segs.entry(super::key(w[0], w[1])).or_default().push(l);
        }
        s.lines.push(ids);
        s.curves.push(super::Curve::Line { point: a, along: super::unit(b - a).expect("a line of some length") });
        s.curved_line.push(false);
        s.line_sampled.push(true);
        s.line_step.push(f64::INFINITY);
        s.line_h.push(s.sizing.h);
        s.line_cap.push(f64::INFINITY);
        s.line_rows.push(None);
        s.line_body.push(body);
        s.line_face.push((body, 0));
        s.line_faces.push(Vec::new());
        l
    }

    /// Two bodies' twin lines 294 mm long, the kernel's two points each, one either way, and a 4.7 mm edge of the first
    /// body at one end, so that each line is graded there from that edge's length; its twins, the neighbour and the
    /// sampler, before anything is sampled again (`line_twin`, `line_length0` as `build_with` sets them).
    fn twins_beside_a_short_edge() -> (super::Sampler, usize, usize, usize) {
        let mut s = line_sampler(13.5, 1e-6);
        let (a, b, c) = (Vec3::new(0., 0., 0.), Vec3::new(294., 0., 0.), Vec3::new(0., 4.7, 0.));
        let first = add_line(&mut s, 0, &[a, b]);
        let short = add_line(&mut s, 0, &[a, c]);
        let second = add_line(&mut s, 1, &[b, a]);
        s.line_twin = super::twins(&s);
        s.line_length0 = s.lines.iter().map(|line| line.windows(2).map(|w| super::len(s.p(w[1]) - s.p(w[0]))).sum()).collect();
        assert_eq!((s.line_twin[first], s.line_twin[second], s.line_twin[short]), (Some(second), Some(first), None));
        (s, first, second, short)
    }

    /// The short edge sampled again between the two twins, as a neighbour of a twin can be: 1 um longer.
    fn lengthen(s: &mut super::Sampler, short: usize) {
        let (a, c) = (s.p(s.lines[short][0]), s.p(*s.lines[short].last().expect("points")));
        let bend = s.pool.at(Vec3::new(0.05, 2.35, 0.));
        s.lines[short] = vec![s.pool.find(a).expect("a"), bend, s.pool.find(c).expect("c")];
    }

    fn row(s: &super::Sampler, l: usize) -> Vec<[u64; 3]> {
        s.lines[l].iter().map(|&v| s.p(v)).map(|p| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]).collect()
    }

    #[test]
    fn twin_lines_sampled_apart_take_one_row_whichever_comes_first() {
        let mut rows = Vec::new();
        for second_first in [false, true] {
            let (mut s, first, second, short) = twins_beside_a_short_edge();
            let (x, y) = if second_first { (second, first) } else { (first, second) };
            s.resample(x);
            lengthen(&mut s, short);
            s.resample(y);
            // sampled apart: not the pool's same points, either way along
            let apart = s.lines[first] != s.lines[second] && !s.lines[first].iter().eq(s.lines[second].iter().rev());
            assert!(apart, "the twins were sampled alike, so the test shows nothing");
            s.settle_twins(&[x, y]);
            let (mine, mut theirs) = (row(&s, first), row(&s, second));
            theirs.reverse();
            assert_eq!(mine, theirs, "the twins' samples, to the bit");
            assert!(mine.len() > 2);
            rows.push(s.lines[first].iter().map(|&v| s.p(v)).collect::<Vec<Vec3>>());
        }
        // whichever twin is sampled first, the same row within the welding distance (the pool keeps the point it had
        // first, so the last bits can follow the order, as they always could)
        assert_eq!(rows[0].len(), rows[1].len());
        for (p, q) in rows[0].iter().zip(&rows[1]) {
            assert!(super::len(*p - *q) <= 1e-6, "{p:?} {q:?}");
        }
    }

    #[test]
    fn twin_lines_sampled_alike_keep_their_samples() {
        let (mut s, first, second, _) = twins_beside_a_short_edge();
        s.resample(first);
        s.resample(second);
        assert!(s.lines[first].iter().eq(s.lines[second].iter().rev()), "sampled alike");
        let before = (s.lines.clone(), row(&s, first));
        s.settle_twins(&[first, second]);
        assert_eq!((s.lines.clone(), row(&s, first)), before, "left as they were, to the bit");
    }


    #[test]
    fn a_rim_of_two_lines_is_open_by_their_distance() {
        // a unit square with a square lid on it whose one side runs 0.01 from the square's
        let points: Vec<Vec3> = [(0., 0.), (1., 0.), (1., 1.), (0., 1.), (1., 1.01), (0., 1.01)].map(|(x, y)| Vec3::new(x, y, 0.)).to_vec();
        let closed = [vec![vec![0, 1, 2, 3]], vec![vec![0, 1, 2, 3]]];
        assert_eq!(super::open_rim(&[(0, 1.), (1, -1.)], &closed, &points), None);
        let open = [vec![vec![0, 1, 2, 3]], vec![vec![0, 1, 4, 5]]];
        let far = super::open_rim(&[(0, 1.), (1, -1.)], &open, &points).expect("open");
        assert!((far - 0.01).abs() < 1e-12, "{far}");
    }

    #[test]
    fn a_point_half_way_between_two_surfaces_measures_their_gap() {
        // two boxes 1e-5 mm apart, their facing planes at z = 1 and z = 1 + 1e-5
        let gap = 1e-5;
        let low = kernel::box_solid(Vec3::new(0., 0., 0.), Vec3::new(4., 4., 1.)).expect("a box");
        let high = kernel::box_solid(Vec3::new(0., 0., 1. + gap), Vec3::new(4., 4., 2.)).expect("a box");
        let bodies = [&low, &high, &low];
        let at = |body: &kernel::Body, z: f64| (0..6).find(|&f| matches!(body.face_normal_at(f, Vec3::new(2., 2., z)), Ok(Some(_)))).expect("a face");
        let (top, foot) = ((0, at(&low, 1.)), (1, at(&high, 1. + gap)));
        let points = [1., 1. + gap / 2., 1. + gap].map(|z| Vec3::new(2., 1., z));
        for far in super::surfaces_apart(&bodies, top, foot, &points).expect("measured") {
            assert!((far - gap).abs() < 1e-12, "{far:e}");
        }
        // off both faces alike, when the two are one surface: nothing between them
        let off = [Vec3::new(2., 1., 1. + 3e-4), Vec3::new(1., 3., 1. - 5e-5)];
        assert!(super::surfaces_apart(&bodies, top, (2, top.1), &off).expect("measured").iter().all(|&far| far < 1e-15));
    }

    #[test]
    fn a_sampling_again_starts_only_with_1_1_times_the_longest_sampling_left() {
        use std::time::Duration;
        let took = Duration::from_secs(10);
        assert!(super::enough_for_another(took, None));
        assert!(super::enough_for_another(took, Some(Duration::from_secs(11))));
        assert!(!super::enough_for_another(took, Some(Duration::from_millis(10_999))));
        assert!(!super::enough_for_another(took, Some(Duration::ZERO)));
    }

    #[test]
    fn a_sampling_without_the_time_for_it_is_refused_by_name() {
        let e = super::out_of_time();
        assert_eq!(e.code, "CAD_WORKER");
        assert_eq!(e.params, Some(serde_json::json!({"reason": "timeout", "during": "sampling"})));
    }

    #[test]
    fn a_kernel_seed_off_its_face_goes_to_its_nearest_neighbour_on_it() {
        use super::collapsed;
        use std::collections::HashSet;
        // a hexagon of boundary corners 0..6 about an interior corner 6, which lies off the face
        let mut positions: Vec<Vec3> = (0..6).map(|k| {
            let t = std::f64::consts::PI / 3. * k as f64;
            Vec3::new(t.cos(), t.sin(), 0.)
        }).collect();
        positions.push(Vec3::new(0.9, 0.05, 0.)); // nearest to corner 0
        let fan: Vec<[u32; 3]> = (0..6).map(|k| [6, k, (k + 1) % 6]).collect();
        let to = collapsed(&fan, &HashSet::from([6]), &positions);
        assert_eq!(to.get(&6), Some(&0));
        // after the move, the triangles that lose their area are dropped: the hexagon is a fan from corner 0
        let kept: Vec<[u32; 3]> = fan.iter().map(|t| t.map(|k| *to.get(&k).unwrap_or(&k))).filter(|t| t[0] != t[1] && t[1] != t[2] && t[0] != t[2]).collect();
        assert_eq!(kept.len(), 4);
        // every interior seed off the face (two interior corners 6 and 7, both off): each goes to a boundary
        // corner, and the face is filled from its boundary alone
        positions[6] = Vec3::new(0.4, 0.1, 0.);
        positions.push(Vec3::new(-0.4, -0.1, 0.));
        let two: Vec<[u32; 3]> = vec![[6, 0, 1], [6, 1, 2], [6, 2, 7], [7, 2, 3], [7, 3, 4], [7, 4, 5], [7, 5, 6], [6, 5, 0]];
        let to = collapsed(&two, &HashSet::from([6, 7]), &positions);
        assert!(to.get(&6).is_some_and(|&n| n < 6) && to.get(&7).is_some_and(|&n| n < 6), "{to:?}");
        let kept: Vec<[u32; 3]> = two.iter().map(|t| t.map(|k| *to.get(&k).unwrap_or(&k))).filter(|t| t[0] != t[1] && t[1] != t[2] && t[0] != t[2]).collect();
        assert!(kept.iter().flatten().all(|&k| k < 6), "{kept:?}");
        // a corner whose triangles have no corner on the face is left as it is
        let to = collapsed(&[[6, 7, 6]], &HashSet::from([6, 7]), &positions);
        assert!(to.is_empty());
    }

    /// U7's box (tests/simcase/data/cad_step/box_vertex_off.step) with its vertex where its edges meet.
    fn u7_box() -> kernel::Body {
        let text = include_str!("../../tests/simcase/data/cad_step/box_vertex_off.step")
            .replace("#29=CARTESIAN_POINT('',(20.0005,10.0,5.0));", "#29=CARTESIAN_POINT('',(20.0,10.0,5.0));");
        kernel::step_import(&text).expect("the box").bodies.remove(0).body
    }

    #[test]
    fn a_face_alone_answers_the_kernel_queries_as_the_whole_body_does() {
        let body = u7_box();
        let record = kernel::shared_brep_record(&body).expect("the record");
        let points: Vec<Vec3> = (0..27).map(|k| Vec3::new(-3. + 13. * (k % 3) as f64, -2. + 7. * (k / 3 % 3) as f64, -1. + 3.5 * (k / 9) as f64)).collect();
        for face in 0..body.face_count() {
            assert!(one_face_record(&record, face).is_some(), "face {face}");
            let one = face_alone(&body, face).unwrap_or_else(|| panic!("face {face} alone"));
            assert_eq!(one.face_count(), 1);
            for p in &points {
                let whole = body.closest_to_point(&[face], &[], [p.x, p.y, p.z]).expect("the whole body").expect("a closest point");
                let alone = one.closest_to_point(&[0], &[], [p.x, p.y, p.z]).expect("the face alone").expect("a closest point");
                assert_eq!(whole.to.map(f64::to_bits), alone.to.map(f64::to_bits), "face {face} at {p:?}");
                let q = Vec3::new(whole.to[0], whole.to[1], whole.to[2]);
                let (nw, na) = (body.face_normal_at(face, q).expect("whole"), one.face_normal_at(0, q).expect("alone"));
                assert_eq!(nw.map(|n| [n.x, n.y, n.z].map(f64::to_bits)), na.map(|n| [n.x, n.y, n.z].map(f64::to_bits)), "face {face} at {q:?}");
            }
        }
    }

    #[test]
    fn a_face_the_sampling_does_not_name_as_the_contacts_do_is_found() {
        use super::{UNSHARED, misnamed};
        let shared = [(0, 1, 1), (0, 2, 1), (1, 0, 0), (1, 1, 0)].into_iter().collect();
        let right = vec![(0, 0, None), (0, 1, Some(1)), (0, 2, Some(1)), (1, 0, Some(0)), (1, 1, Some(0)), (1, 2, None)];
        assert_eq!(misnamed(&[3, 3], &shared, &right), None);
        // a face cut into two pieces, one of them free
        let mut cut = right.clone();
        cut.push((0, 2, None));
        assert_eq!(misnamed(&[3, 3], &shared, &cut), None);
        for (k, wrong, found) in [
            (0, (0, 1, None), (0, 0, None)),               // face 0 of body 0 has no piece
            (1, (0, 1, None), (0, 1, Some(UNSHARED))),     // face 1 is in the contact, the piece is free
            (5, (1, 2, Some(0)), (1, 2, Some(UNSHARED))),  // face 2 is not in the contact, the piece is
        ] {
            let mut named = right.clone();
            named[k] = wrong;
            assert_eq!(misnamed(&[3, 3], &shared, &named), Some(found));
        }
    }

    #[test]
    fn a_point_on_an_edge_between_tangent_faces_is_its_own_faces() {
        // The points are given here, not found: a face's point lies on its edge only where the kernel does not close the
        // face's boundary, which public files do and no small part of our own did (110 blocks with filleted edges, and
        // 768 variants of such a plate with a moved vertex or a tilted spline edge, all meshed with every face named).
        // a plate with round ends: two half cylinders, each tangent to both flat sides
        let round = |x: f64| kernel::cylinder(Vec3::new(x, 0., 0.), Vec3::new(0., 0., 1.), 2., 3.).expect("a cylinder");
        let union = |a: &kernel::Body, b: &kernel::Body| kernel::boolean(a, b, kernel::api::BoolOp::Union).expect("the union").expect("a body");
        let flat = kernel::box_solid(Vec3::new(0., -2., 0.), Vec3::new(10., 2., 3.)).expect("a box");
        let body = union(&union(&flat, &round(0.)), &round(10.));
        let n = body.face_count();
        // the same faces on another body, in an order of its own: the walls of the hole the plate leaves in a block
        let around = kernel::box_solid(Vec3::new(-5., -5., 0.), Vec3::new(15., 5., 3.)).expect("a box");
        let hole = kernel::boolean(&around, &body, kernel::api::BoolOp::Cut).expect("the cut").expect("a hole");
        let edges = [Vec3::new(0., 2., 1.5), Vec3::new(0., -2., 1.5), Vec3::new(10., 2., 1.5), Vec3::new(10., -2., 1.5)];
        let mut neighbours = 0;
        for p in edges {
            // the point given to both faces that meet there
            let points: Vec<Option<Vec3>> = (0..n).map(|f| matches!(body.face_normal_at(f, p), Ok(Some(_))).then_some(p)).collect();
            assert_eq!(points.iter().flatten().count(), 2);
            let nearest = super::faces_at(&body, &points, 1e-5);
            neighbours += (0..n).filter(|&f| points[f].is_some() && nearest[f] != Some(f)).count();
            for imprinted in [false, true] {
                let own = super::originals(&body, &body, &points, 1e-5, imprinted);
                assert!((0..n).all(|f| own[f] == points[f].map(|_| f)), "{p:?} {imprinted} {own:?}");
            }
            // and the face of the other body that a contact pairs it with
            let other = super::faces_under(&body, &hole, &points, 1e-5);
            for f in (0..n).filter(|&f| points[f].is_some()) {
                let g = other[f].expect("a wall of the hole");
                assert_eq!(super::super::same_surface(&body, f, &hole, g, 1e-5), Some(true), "{p:?} {f} {g}");
            }
        }
        // the nearest face alone, as before, names one of the two after the other at each edge
        assert_eq!(neighbours, 4);
    }

    #[test]
    fn a_body_no_neighbour_is_imprinted_on_keeps_its_own_faces() {
        let own = |bodies: &[&kernel::Body], meeting: &super::Meeting, i: usize| {
            let cut = super::cut_with_neighbours(bodies, meeting, i, 1e-5).unwrap_or_else(|e| panic!("{e}"));
            assert_eq!(cut.originals, (0..bodies[i].face_count()).map(Some).collect::<Vec<_>>());
            cut
        };
        let body = u7_box();
        own(&[&body], &super::Meeting::default(), 0);
        // a region cut from a body: their contact is of whole faces, and is one on both sides whatever a normal says
        let around = kernel::box_solid(Vec3::new(-3., -3., -3.), Vec3::new(23., 13., 8.)).expect("a box");
        let region = kernel::boolean(&around, &body, kernel::api::BoolOp::Cut).expect("the cut").expect("a region");
        let bodies = [&body, &region];
        let meeting = super::super::meeting(&bodies, &[Vec::new(), vec![0]], &[]).unwrap_or_else(|_| panic!("the contacts"));
        let (part, air) = (own(&bodies, &meeting, 0), own(&bodies, &meeting, 1));
        assert!(part.paired == [true] && air.paired == [true]);
        assert_eq!(part.on_boundary[0].iter().filter(|&&on| on).count(), 6);
        assert_eq!(air.on_boundary[0].iter().filter(|&&on| on).count(), 6);
    }

    #[test]
    fn the_imprint_a_contact_was_found_with_is_the_one_the_sampling_makes() {
        // a block and a small one standing on it, whose outline cuts the block's top
        let low = kernel::box_solid(Vec3::new(0., 0., 0.), Vec3::new(20., 10., 5.)).expect("a box");
        let high = kernel::box_solid(Vec3::new(4., 3., 5.), Vec3::new(9., 7., 8.)).expect("a box");
        let post = kernel::cylinder(Vec3::new(15., 5., 5.), Vec3::new(0., 0., 1.), 2., 3.).expect("a cylinder");
        for bodies in [&[&low, &high][..], &[&low, &high, &post][..]] {
            let kept = super::super::meeting(bodies, &vec![Vec::new(); bodies.len()], &[]).unwrap_or_else(|_| panic!("the contacts"));
            assert_eq!(kept.imprints.keys().copied().collect::<Vec<_>>(), [(0, 1), (1, 0), (2, 0)][..bodies.len()]);
            let again = super::Meeting { imprints: Default::default(), ..super::super::meeting(bodies, &vec![Vec::new(); bodies.len()], &[]).unwrap_or_else(|_| panic!("the contacts")) };
            for i in 0..bodies.len() {
                let of = |m: &super::Meeting| super::cut_with_neighbours(bodies, m, i, 1e-5).unwrap_or_else(|e| panic!("{e}"));
                let (one, two) = (of(&kept), of(&again));
                assert_eq!(one.cut.face_count(), if i == 0 { 6 + bodies.len() - 1 } else { bodies[i].face_count() });
                assert_eq!(format!("{:?}", (&one.found, &one.originals, &one.on_boundary)), format!("{:?}", (&two.found, &two.originals, &two.on_boundary)));
            }
        }
    }

    #[test]
    fn the_size_near_sized_samples_is_the_least_of_all_of_them() {
        // points of a pseudo-random walk, of three sizes
        let mut state = 7u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 40) as f64 / (1u64 << 24) as f64
        };
        let points: Vec<([f64; 3], f64)> = (0..500).map(|k| ([next() * 10., next() * 10., next()], [0.1, 0.5, 2.][k % 3])).collect();
        let near = super::SizeNear::new(points.clone()).expect("points");
        for _ in 0..300 {
            let x = [next() * 14. - 2., next() * 14. - 2., next() * 6. - 3.];
            let all = points.iter().map(|(p, h)| h + (0..3).map(|k| (p[k] - x[k]).powi(2)).sum::<f64>().sqrt() / 2.).fold(1.5, f64::min);
            assert_eq!(near.at(Vec3::new(x[0], x[1], x[2]), 1.5), all);
        }
        assert!(super::SizeNear::new(Vec::new()).is_none());
    }

    #[test]
    fn a_body_of_fewer_faces_is_asked_whole() {
        let body = u7_box();
        assert!(body.face_count() < FACE_COPY_FACES);
        assert!((0..body.face_count()).all(|face| face_body(&body, 0, face).is_none()));
    }

    #[test]
    fn a_face_used_reversed_is_copied_in_canonical_order() {
        // A face whose shell uses it reversed is walked from each loop's last edge to its first
        // (the record's canonical order); `Body::from_record` refuses any other order.
        let record = kernel::shared_brep_record(&u7_box()).expect("the record");
        for face in 0..record.faces.len() {
            let mut flipped = (*record).clone();
            for s in &mut flipped.shells {
                if let kernel::api::record::brep::Shell::Faces { faces, .. } = s {
                    for o in faces.iter_mut().filter(|o| o.face as usize == face) {
                        o.forward = !o.forward;
                    }
                }
            }
            let one = one_face_record(&flipped, face).unwrap_or_else(|| panic!("face {face}"));
            assert!(one.shells.iter().all(|s| matches!(s, kernel::api::record::brep::Shell::Faces { faces, .. } if !faces[0].forward)));
            kernel::Body::from_record(one).unwrap_or_else(|e| panic!("face {face} reversed: {e}"));
        }
    }
}

/// A sample of an edge of a contact piece: its vertex, body, line and the edge's tolerance.
struct ContactSample {
    vertex: u32,
    body: usize,
    line: usize,
    tolerance: f64,
}

/// The samples of edges of contact pieces, by cells `4 * cell` wide; `cell`, 1e-6 x size, bounds how far apart two
/// samples taken for one may lie.
struct ContactSamples {
    cell: f64,
    grid: HashMap<[i64; 3], Vec<ContactSample>>,
}

impl ContactSamples {
    fn at(&self, p: Vec3) -> [i64; 3] {
        let k = 1. / (4. * self.cell);
        [(p.x * k).floor() as i64, (p.y * k).floor() as i64, (p.z * k).floor() as i64]
    }
}

/// The sample, by another body than `body`, of the same edge of a contact piece as point `q` (on an edge of tolerance
/// `tolerance`, its neighbours `spacing` away): the nearest one such that `q` lies within the two edges' tolerances of
/// that sample's edge, and the sample within the smaller of 1e-6 x size and 1e-3 x `spacing` of `q`. `None` where there
/// is none, so a thin step or gap, which leaves `q` off the other edge by more than the tolerances, keeps its two edges
/// apart.
fn contact_sample(samples: &ContactSamples, s: &Sampler, q: Vec3, body: usize, tolerance: f64, spacing: f64) -> Option<u32> {
    let reach = samples.cell.min(1e-3 * spacing);
    let c = samples.at(q);
    let mut best: Option<(f64, u32)> = None;
    for dx in -1..=1 {
        for dy in -1..=1 {
            for dz in -1..=1 {
                for x in samples.grid.get(&[c[0] + dx, c[1] + dy, c[2] + dz]).into_iter().flatten() {
                    let d = len(s.pool.points[x.vertex as usize] - q);
                    if x.body == body || d > reach || best.is_some_and(|(e, w)| (e, w) <= (d, x.vertex)) {
                        continue;
                    }
                    let Some(on) = s.curves[x.line].project(&s.cuts, q) else { continue };
                    if len(on - q) <= tolerance + x.tolerance {
                        best = Some((d, x.vertex));
                    }
                }
            }
        }
    }
    best.map(|(_, v)| v)
}
