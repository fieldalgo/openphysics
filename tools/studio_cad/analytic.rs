// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! A line revolved about an axis, read as the cylinder, cone or plane it is (cad_document_v16.md
//! section 4.1, `"surfaces": "analytic"`).
//!
//! IGES writers give cylinders, cones and flat ends as a surface of revolution (type 120), and
//! some STEP writers do too. The kernel holds such a face as a spline, which its checks refuse more
//! often and which meshes more slowly. [`read`] rewrites the STEP text (a file's own, or an IGES
//! file's restatement) before the kernel sees it. Only the definition of a surface changes, under
//! its own number: vertices, edges, loops, faces and their numbers stay, so face references stay.
//! A face whose surface's natural normal turns gets its `same_sense` turned.
//!
//! Nothing is fitted or sampled: the surface follows from the line and the axis, and a line that is
//! not exactly one of the three cases (a skew line, a line on its axis) is left as written.
use crate::document::Error;
use crate::step::P3;
use serde_json::{Value, json};
use solidcore_step::p21::{Entity, Exchange, Param, parse};
use solidcore_step::units;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::ops::Range;
use std::time::{Duration, Instant};

/// The sine below which two directions are parallel, and the cosine below which they are square.
const ANGLE: f64 = 1e-12;
/// The largest distance of the new surface from the one written, by the diagonal of the box of the
/// solid's vertices and closed edges.
const REL: f64 = 1e-9;
/// Half angles this near 0 or a right angle are neither read as a cone nor as anything else.
const FLAT: f64 = 1e-6;

/// The word a face read as another surface is listed with.
const WRITTEN: &str = "surface_of_revolution";

fn sub(a: P3, b: P3) -> P3 {
    std::array::from_fn(|i| a[i] - b[i])
}
fn along(a: P3, d: P3, t: f64) -> P3 {
    std::array::from_fn(|i| a[i] + t * d[i])
}
fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: P3, b: P3) -> P3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn norm(a: P3) -> f64 {
    dot(a, a).sqrt()
}
fn unit(a: P3) -> Option<P3> {
    let n = norm(a);
    (n.is_finite() && n > 0.0).then(|| a.map(|x| x / n))
}

/// The surface a revolved line is.
#[derive(Clone, Debug, PartialEq)]
enum Surface {
    Cylinder { origin: P3, axis: P3, radius: f64 },
    /// `axis` points where the radius grows; `radius` is the one at `origin`.
    Cone { origin: P3, axis: P3, radius: f64, half_angle: f64 },
    Plane { origin: P3, normal: P3 },
}

impl Surface {
    fn name(&self) -> &'static str {
        match self {
            Surface::Cylinder { .. } => "cylinder",
            Surface::Cone { .. } => "cone",
            Surface::Plane { .. } => "plane",
        }
    }
}

/// The line through `a` and `b` turned about the axis through `o` along `z`, for faces with the
/// vertices `on` in a solid of size `size`; `None` leaves it as written. The flag tells whether the
/// surface's natural normal (away from the axis, or the plane's own) is that of the revolution, the
/// angle's tangent times the line's direction.
fn revolved(a: P3, b: P3, o: P3, z: P3, on: &[P3], size: f64) -> Option<(Surface, bool)> {
    let (z, d) = (unit(z)?, unit(sub(b, a))?);
    if !(size.is_finite() && size > 0.0) || on.is_empty() {
        return None;
    }
    let tol = REL * size;
    // an angle of ANGLE moves the line's far end by at most the tolerance
    if on.iter().any(|q| norm(sub(*q, a)) * ANGLE > tol) {
        return None;
    }
    let foot = |p: P3| along(o, z, dot(sub(p, o), z));
    let out = |p: P3| sub(p, foot(p));
    let (n, rise) = (cross(d, z), dot(d, z));
    let sine = norm(n);
    if sine <= ANGLE {
        let radius = norm(out(a));
        return (radius > tol).then(|| (Surface::Cylinder { origin: foot(a), axis: z, radius }, rise > 0.0));
    }
    if rise.abs() <= ANGLE {
        // The revolution's normal is -z where the line leads away from the axis and z where it leads
        // towards it: a line that does both covers the plane twice, once each way round.
        let (from, to) = (dot(out(a), d), dot(out(b), d));
        let away = if from >= -tol && to >= -tol {
            true
        } else if from <= tol && to <= tol {
            false
        } else {
            return None;
        };
        return Some((Surface::Plane { origin: foot(a), normal: z }, !away));
    }
    // a skew line turns into a hyperboloid
    if dot(sub(a, o), n).abs() / sine > tol {
        return None;
    }
    let half_angle = (sine / rise.abs()).atan();
    if !(FLAT..=std::f64::consts::FRAC_PI_2 - FLAT).contains(&half_angle) {
        return None;
    }
    let base = if norm(out(a)) >= norm(out(b)) { a } else { b };
    let radius = norm(out(base));
    if radius <= tol {
        return None;
    }
    // where the line meets the axis, by the height over the foot of `base`
    let grows = if dot(out(base), d) * rise > 0.0 { 1.0 } else { -1.0 };
    let apex = along(foot(base), z, -grows * radius / half_angle.tan());
    // the faces are on one side of the apex; the line, which has no end in STEP, is on both
    let heights: Vec<f64> = on.iter().map(|q| grows * dot(sub(*q, apex), z)).collect();
    let (low, high) = heights.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), x| (l.min(*x), h.max(*x)));
    let gap = 1e-6 * size;
    let side = if low >= -gap && high > gap {
        1.0
    } else if high <= gap && low < -gap {
        -1.0
    } else {
        return None;
    };
    let axis = z.map(|x| x * grows * side);
    let origin = if side > 0.0 { foot(base) } else { along(apex, axis, radius / half_angle.tan()) };
    Some((Surface::Cone { origin, axis, radius, half_angle }, rise > 0.0))
}

/// One surface read as another: its STEP number, what it is read as and the faces on it.
#[derive(Clone, Debug)]
struct Converted {
    read: &'static str,
    faces: Vec<u64>,
}

/// What a STEP text with surfaces of revolution is read as.
pub struct Reading {
    /// The text with its revolved lines rewritten; `None` when none is.
    pub text: Option<String>,
    /// The faces on surfaces of revolution: what each is read as, by its number, or `None` as written.
    faces: BTreeMap<u64, Option<&'static str>>,
    /// The faces of each solid of `text`, by the solid's number.
    solids: HashMap<u64, Vec<u64>>,
    /// What the readings of this text's solids took in this request.
    times: std::sync::Mutex<Times>,
}

/// What the readings of the solids of one text took. The first solid's reads the whole text, which is then
/// kept: a later one's takes a fraction of it and says nothing of what the text as written would take.
#[derive(Default)]
struct Times {
    /// The longest reading of the converted text.
    longest: Duration,
    /// Whether the text as written was read too, and is kept as well.
    written: bool,
}

impl Times {
    /// How long a second reading, of the text as written, may take after a first of `took`.
    fn second(&mut self, took: Duration) -> Duration {
        self.longest = self.longest.max(took);
        if self.written { took } else { self.longest }
    }
}

impl Reading {
    /// The converted faces of the solid `item`, in the file's order.
    fn of(&self, item: u64) -> Vec<(u64, &'static str)> {
        let faces = self.solids.get(&item).map(Vec::as_slice).unwrap_or(&[]);
        faces.iter().filter_map(|f| self.faces.get(f).copied().flatten().map(|k| (*f, k))).collect()
    }

    /// How many faces of the solid `item` stay on the surface of revolution they are written on.
    fn kept(&self, item: u64) -> usize {
        self.solids.get(&item).map_or(0, |faces| faces.iter().filter(|f| self.faces.get(f) == Some(&None)).count())
    }
}

fn reference(e: Option<&Param>) -> Option<u64> {
    e.and_then(Param::as_ref_id)
}

fn triple(ex: &Exchange, id: u64, kind: &str) -> Option<P3> {
    let c = ex.get(id)?.record(kind)?.get(1)?.as_list()?;
    let v: Vec<f64> = c.iter().filter_map(Param::as_f64).collect();
    (c.len() == 3 && v.len() == 3).then(|| [v[0], v[1], v[2]])
}

/// Two points of the straight line the curve `id` is: a `LINE`'s point and the end of its vector, or
/// the ends of a spline or polyline of one straight piece; `None` for any other curve.
fn line(ex: &Exchange, id: u64) -> Option<(P3, P3)> {
    let e = ex.get(id)?;
    if let Some(p) = e.record("LINE") {
        let a = triple(ex, reference(p.get(1))?, "CARTESIAN_POINT")?;
        let v = ex.get(reference(p.get(2))?)?.record("VECTOR")?;
        let (d, m) = (unit(triple(ex, reference(v.get(1))?, "DIRECTION")?)?, v.get(2)?.as_f64()?);
        return (m > 0.0).then(|| (a, along(a, d, m)));
    }
    let points = if let Some(p) = e.record("POLYLINE") {
        p.get(1)?
    } else if e.is_complex() {
        // (degree, points, ...) in a record of its own; weights only change the pace along the line
        let p = e.record("B_SPLINE_CURVE").filter(|p| p.first().and_then(Param::as_i64) == Some(1))?;
        p.get(1)?
    } else {
        let p = e.record("B_SPLINE_CURVE_WITH_KNOTS").filter(|p| p.get(1).and_then(Param::as_i64) == Some(1))?;
        p.get(2)?
    };
    match points.as_list()? {
        [a, b] => Some((triple(ex, a.as_ref_id()?, "CARTESIAN_POINT")?, triple(ex, b.as_ref_id()?, "CARTESIAN_POINT")?)),
        _ => None,
    }
}

/// Points of a face that show its size: its vertices, and of an edge that ends where it starts the point of its
/// circle opposite its vertex, or its spline's control points (a cone up to its apex may have one vertex).
fn extent(ex: &Exchange, face: &Entity) -> Vec<P3> {
    let mut out = Vec::new();
    edges(ex, face, &mut |e, ends| {
        out.extend(ends.into_iter().flatten());
        let [Some(a), Some(b)] = ends else { return };
        let Some(c) = reference(e.params().get(3)).filter(|_| a == b).and_then(|c| ex.get(c)) else { return };
        if let Some(o) = c.record("CIRCLE").and_then(|p| reference(p.get(1))).and_then(|p| ex.get(p)).and_then(|p| reference(p.params().get(1))) {
            out.extend(triple(ex, o, "CARTESIAN_POINT").map(|o| std::array::from_fn(|k| 2.0 * o[k] - a[k])));
        }
        let points = c.record("B_SPLINE_CURVE").and_then(|p| p.get(1)).or(c.record("B_SPLINE_CURVE_WITH_KNOTS").and_then(|p| p.get(2)));
        out.extend(points.and_then(Param::as_list).into_iter().flatten().filter_map(|p| triple(ex, reference(Some(p))?, "CARTESIAN_POINT")));
    });
    out
}

/// The vertices of a face.
fn vertices(ex: &Exchange, face: &Entity) -> Vec<P3> {
    let mut out = Vec::new();
    edges(ex, face, &mut |_, ends| out.extend(ends.into_iter().flatten()));
    out
}

/// Calls `f` with each edge of a face and the points of its two ends, and with each loop that is one vertex.
fn edges(ex: &Exchange, face: &Entity, f: &mut dyn FnMut(&Entity, [Option<P3>; 2])) {
    let point = |v: u64| triple(ex, reference(ex.get(v)?.record("VERTEX_POINT")?.get(1))?, "CARTESIAN_POINT");
    for b in face.params().get(1).and_then(Param::as_list).into_iter().flatten() {
        let Some(l) = reference(Some(b)).and_then(|b| ex.get(b)).and_then(|b| reference(b.params().get(1))).and_then(|l| ex.get(l)) else { continue };
        if let Some(p) = l.record("VERTEX_LOOP") {
            f(l, [reference(p.get(1)).and_then(point), None]);
        }
        for oe in l.record("EDGE_LOOP").and_then(|p| p.get(1)).and_then(Param::as_list).into_iter().flatten() {
            let Some(e) = reference(Some(oe)).and_then(|o| ex.get(o)).and_then(|o| reference(o.params().get(3))).and_then(|e| ex.get(e)) else { continue };
            f(e, [1, 2].map(|k| reference(e.params().get(k)).and_then(point)));
        }
    }
}

/// The faces under a solid or a shell model, through its shells.
fn faces_under(ex: &Exchange, id: u64, depth: usize, out: &mut Vec<u64>) {
    fn refs(p: &Param, out: &mut Vec<u64>) {
        match p {
            Param::Ref(r) => out.push(*r),
            Param::List(v) => v.iter().for_each(|p| refs(p, out)),
            _ => {}
        }
    }
    let Some(e) = ex.get(id).filter(|_| depth < 5) else { return };
    let mut below = Vec::new();
    e.params().iter().for_each(|p| refs(p, &mut below));
    for r in below {
        match ex.get(r).map(Entity::name) {
            Some("ADVANCED_FACE" | "FACE_SURFACE") => out.push(r),
            Some(n) if n.ends_with("_SHELL") => faces_under(ex, r, depth + 1, out),
            _ => {}
        }
    }
}

/// The byte range of each `wanted` instance in `text`, from after its `=` to before its `;`. The first
/// definition of a number counts, as in the reader; strings and comments are stepped over.
fn statements(text: &str, wanted: &BTreeSet<u64>) -> HashMap<u64, Range<usize>> {
    let b = text.as_bytes();
    let mut out = HashMap::new();
    let (mut i, mut start) = (0, 0);
    // the first byte of the statement that is neither space nor comment
    let mut first = None;
    while i < b.len() {
        match b[i] {
            b'\'' | b'"' => {
                first.get_or_insert(i);
                let quote = b[i];
                i += 1;
                while i < b.len() && b[i] != quote {
                    i += 1;
                }
            }
            b'/' if b.get(i + 1) == Some(&b'*') => {
                i += 2;
                while i < b.len() && !(b[i] == b'*' && b.get(i + 1) == Some(&b'/')) {
                    i += 1;
                }
                i += 1;
            }
            b';' => {
                start = first.take().unwrap_or(start);
                if b[start] == b'#' {
                    let digits = text[start + 1..i].bytes().take_while(u8::is_ascii_digit).count();
                    let after = start + 1 + digits;
                    let equals = text[after..i].find('=').filter(|n| text[after..after + n].trim().is_empty());
                    if let (Ok(id), Some(n)) = (text[start + 1..after].parse::<u64>(), equals) {
                        if wanted.contains(&id) {
                            out.entry(id).or_insert(after + n + 1..i);
                        }
                    }
                }
            }
            c if c.is_ascii_whitespace() => {}
            _ => {
                first.get_or_insert(i);
            }
        }
        i += 1;
    }
    out
}

fn real(x: f64) -> String {
    let s = format!("{x:?}").to_uppercase();
    match s.split_once('E') {
        Some((m, e)) if !m.contains('.') => format!("{m}.E{e}"),
        _ => s,
    }
}

/// New instances after the highest number in the file.
struct Writer {
    next: u64,
    lines: String,
}

impl Writer {
    fn add(&mut self, what: String) -> u64 {
        self.next += 1;
        self.lines.push_str(&format!("#{}={what};\n", self.next));
        self.next
    }
    fn triple(&mut self, kind: &str, v: P3) -> u64 {
        self.add(format!("{kind}('',({},{},{}))", real(v[0]), real(v[1]), real(v[2])))
    }
    /// The placement at `o` along `z`, its x direction towards `near` (where the surface written has its
    /// seam) unless that is on the axis.
    fn placement(&mut self, o: P3, z: P3, near: P3) -> u64 {
        let to = sub(near, o);
        let square = |v: P3| unit(along(v, z, -dot(v, z)));
        let k = if z[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
        let x = square(to).filter(|_| norm(cross(to, z)) > 1e-9 * norm(to)).or_else(|| square(k)).unwrap_or(k);
        let (o, z, x) = (self.triple("CARTESIAN_POINT", o), self.triple("DIRECTION", z), self.triple("DIRECTION", x));
        self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }
    /// The statement of `s`; `radian` is the file's unit of angle in radians.
    fn surface(&mut self, s: &Surface, near: P3, radian: f64) -> String {
        match *s {
            Surface::Cylinder { origin, axis, radius } => {
                format!("CYLINDRICAL_SURFACE('',#{},{})", self.placement(origin, axis, near), real(radius))
            }
            Surface::Cone { origin, axis, radius, half_angle } => {
                format!("CONICAL_SURFACE('',#{},{},{})", self.placement(origin, axis, near), real(radius), real(half_angle / radian))
            }
            Surface::Plane { origin, normal } => format!("PLANE('',#{})", self.placement(origin, normal, near)),
        }
    }
}

/// The unit of angle of each solid, in radians: that of the contexts of the representations that hold it, as
/// the reader takes it; none for a solid whose contexts state two.
fn angle_units(ex: &Exchange, solids: &HashMap<u64, Vec<u64>>) -> HashMap<u64, Option<f64>> {
    let mut out: HashMap<u64, Option<f64>> = HashMap::new();
    for r in ex.entities.values().flat_map(|e| &e.records).filter(|r| r.name.ends_with("REPRESENTATION")) {
        let (Some(items), Some(context)) = (r.params.get(1).and_then(Param::as_list), reference(r.params.get(2))) else { continue };
        for item in items.iter().filter_map(Param::as_ref_id).filter(|i| solids.contains_key(i)) {
            let a = units::context(ex, context).units.ang;
            out.entry(item).and_modify(|b| *b = b.filter(|b| *b == a)).or_insert(Some(a));
        }
    }
    out
}

/// `text` with every revolved line the rule covers rewritten; `None` when no face is on a surface of
/// revolution (or the text does not parse, which the kernel's reader refuses itself).
pub fn read(text: &str) -> Option<Reading> {
    if !text.contains("SURFACE_OF_REVOLUTION") {
        return None;
    }
    let ex = parse(text).ok()?;
    // Everything that refers to a revolved surface: only faces, colours and layers may, since a curve in a
    // surface's parameters, a trimmed or an offset surface would then mean something else.
    let mut used: BTreeMap<u64, (Vec<u64>, bool)> = ex.entities.iter()
        .filter(|(_, e)| !e.is_complex() && e.name() == WRITTEN.to_uppercase())
        .map(|(id, _)| (*id, (Vec::new(), true))).collect();
    fn each(p: &Param, f: &mut dyn FnMut(u64)) {
        match p {
            Param::Ref(r) => f(*r),
            Param::List(v) | Param::Typed(_, v) => v.iter().for_each(|p| each(p, f)),
            _ => {}
        }
    }
    let mut sizes: HashMap<u64, f64> = HashMap::new();
    let mut solids = HashMap::new();
    for (id, e) in &ex.entities {
        let face = matches!(e.name(), "ADVANCED_FACE" | "FACE_SURFACE") && !e.is_complex();
        let looks = matches!(e.name(), "STYLED_ITEM" | "OVER_RIDING_STYLED_ITEM" | "PRESENTATION_LAYER_ASSIGNMENT") && !e.is_complex();
        for p in e.records.iter().filter(|_| !looks).flat_map(|r| &r.params) {
            each(p, &mut |r| {
                if let Some((faces, only)) = used.get_mut(&r) {
                    if face { faces.push(*id) } else { *only = false }
                }
            });
        }
        let solid = matches!(e.name(), "MANIFOLD_SOLID_BREP" | "BREP_WITH_VOIDS" | "FACETED_BREP" | "SHELL_BASED_SURFACE_MODEL");
        if solid {
            let mut faces = Vec::new();
            faces_under(&ex, *id, 0, &mut faces);
            solids.insert(*id, faces);
        }
    }
    // the size of each solid, for the solids with a revolved surface
    let revolved_faces: BTreeSet<u64> = used.values().flat_map(|(f, _)| f.iter().copied()).collect();
    let angles = angle_units(&ex, &solids);
    // the unit of angle of each face, by its solid; none where two differ
    let mut radians: HashMap<u64, Option<f64>> = HashMap::new();
    for (solid, faces) in solids.iter().filter(|(_, f)| f.iter().any(|f| revolved_faces.contains(f))) {
        let a = angles.get(solid).copied().unwrap_or(Some(1.0));
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in faces.iter().filter_map(|f| ex.get(*f)).flat_map(|f| extent(&ex, f)) {
            for k in 0..3 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        let size = norm(sub(hi, lo));
        for f in faces {
            let s = sizes.entry(*f).or_insert(size);
            *s = s.min(size);
            radians.entry(*f).and_modify(|b| *b = b.filter(|b| Some(*b) == a)).or_insert(a);
        }
    }
    let mut found: Vec<(u64, Surface, P3, Converted, bool, f64)> = Vec::new();
    for (id, (faces, only)) in &used {
        if faces.is_empty() || !only {
            continue;
        }
        let surface = (|| {
            let p = ex.get(*id)?.params();
            let (a, b) = line(&ex, reference(p.get(1))?)?;
            let axis = ex.get(reference(p.get(2))?)?.record("AXIS1_PLACEMENT")?;
            let o = triple(&ex, reference(axis.get(1))?, "CARTESIAN_POINT")?;
            let z = match axis.get(2) {
                Some(Param::Ref(z)) => triple(&ex, *z, "DIRECTION")?,
                _ => [0.0, 0.0, 1.0],
            };
            let size = faces.iter().map(|f| sizes.get(f).copied()).collect::<Option<Vec<f64>>>()?.into_iter().fold(f64::INFINITY, f64::min);
            let on: Vec<P3> = faces.iter().filter_map(|f| ex.get(*f)).flat_map(|f| vertices(&ex, f)).collect();
            let (s, same) = revolved(a, b, o, z, &on, size)?;
            // the end of the line away from the axis marks the seam
            Some((s, if norm(cross(sub(a, o), z)) >= norm(cross(sub(b, o), z)) { a } else { b }, same))
        })();
        if let Some((s, near, same)) = surface {
            // a cone is written with an angle, so its faces must agree on the unit
            let mut of = faces.iter().map(|f| radians.get(f).copied().flatten());
            let first = of.next().flatten();
            let radian = match s {
                Surface::Cone { .. } => match first {
                    Some(a) if of.all(|b| b == Some(a)) => a,
                    _ => continue,
                },
                _ => 1.0,
            };
            let read = s.name();
            found.push((*id, s, near, Converted { read, faces: faces.clone() }, same, radian));
        }
    }
    let mut out: BTreeMap<u64, Option<&'static str>> = revolved_faces.iter().map(|f| (*f, None)).collect();
    if out.is_empty() {
        return None;
    }
    let wanted: BTreeSet<u64> = found.iter().flat_map(|(id, _, _, c, _, _)| c.faces.iter().copied().chain([*id])).collect();
    let at = statements(text, &wanted);
    let mut writer = Writer { next: *ex.entities.keys().next_back()?, lines: String::new() };
    let mut edits: Vec<(Range<usize>, String)> = Vec::new();
    for (id, s, near, c, same, radian) in found {
        // the flag is the last parameter of a face
        let flags: Option<Vec<(Range<usize>, String)>> = c.faces.iter().map(|f| {
            let r = at.get(f)?;
            let body = &text[r.clone()];
            let n = body.rfind(".T.").max(body.rfind(".F."))?;
            let turned = if body[n..].starts_with(".T.") { ".F." } else { ".T." };
            Some((r.start + n..r.start + n + 3, turned.to_string()))
        }).collect();
        let (Some(flags), Some(place)) = (flags, at.get(&id)) else { continue };
        edits.push((place.clone(), writer.surface(&s, near, radian)));
        if !same {
            edits.extend(flags);
        }
        out.extend(c.faces.iter().map(|f| (*f, Some(c.read))));
    }
    if edits.is_empty() {
        return Some(Reading { text: None, faces: out, solids, times: Default::default() });
    }
    let end = text.rfind("ENDSEC")?;
    edits.push((end..end, writer.lines));
    edits.sort_by_key(|(r, _)| r.start);
    let mut rewritten = String::with_capacity(text.len() + 256 * edits.len());
    let mut from = 0;
    for (r, with) in &edits {
        rewritten.push_str(&text[from..r.start]);
        rewritten.push_str(with);
        from = r.end;
    }
    rewritten.push_str(&text[from..]);
    Some(Reading { text: Some(rewritten), faces: out, solids, times: Default::default() })
}

/// When the server stops this request, once the replay has recorded it (`set_time_limit`).
static DEADLINE: std::sync::OnceLock<Instant> = std::sync::OnceLock::new();

/// Record the request's time limit: `limit_s` seconds from `started`.
pub fn set_time_limit(started: Instant, limit_s: f64) {
    let _ = DEADLINE.set(started + Duration::from_secs_f64(limit_s.max(0.0)));
}

/// Whether a second read, after one that took `took`, has a chance to end within the request's time with `left`
/// of it to run (`None`: no limit known). A solid's splines take longer to read than its cylinders, so with less
/// than `took` left the user would get a timeout instead of the refusal at hand.
fn worth_a_second_read(took: Duration, left: Option<Duration>) -> bool {
    left.is_none_or(|left| left >= took)
}

/// The reading of each text imported from: it parses the whole text, and serves every solid of it.
static READINGS: crate::step::PerText<Option<Reading>> = crate::step::PerText::new();

/// The solid `item` read with `import` (which takes the text and whether an open solid is kept), its
/// revolved lines as what they are, with the reply's `surfaces`: which reading it is, how many faces were
/// converted, and how many stay on the surface of revolution they are written on. A solid that is refused that way is
/// read again as written, so that nothing that reads without the conversion is lost; the refusal is
/// then told under `fallback`. Where the file as written has no such solid (its faces were left out), the
/// refusal of the converted reading, which the listing shows, stands; so it does where the request's time
/// would end before the second read (`worth_a_second_read`).
pub fn import<T>(text: &str, item: u64, open_ok: bool, import: impl Fn(&str, bool) -> Result<T, Error>) -> Result<(T, Value), Error> {
    let reading = READINGS.get(text, |t| Ok::<_, Error>(read(t)))?;
    let reading = reading.as_ref().as_ref();
    let (converted, kept) = reading.map_or((0, 0), |r| (r.of(item).len(), r.kept(item)));
    let Some(new) = reading.and_then(|r| r.text.as_deref()).filter(|_| converted > 0) else {
        return Ok((import(text, open_ok)?, json!({"read": "analytic", "converted": 0, "kept": kept})));
    };
    let started = Instant::now();
    let first = import(new, false);
    let mut times = reading.expect("a converted text").times.lock().unwrap_or_else(std::sync::PoisonError::into_inner);
    let second = times.second(started.elapsed());
    match first {
        Ok(body) => Ok((body, json!({"read": "analytic", "converted": converted, "kept": kept}))),
        Err(e) if !worth_a_second_read(second, DEADLINE.get().map(|d| d.saturating_duration_since(Instant::now()))) => {
            crate::step::unsure(); // with more time the text as written may read
            Err(e)
        }
        Err(e) => {
            let reason = e.params.as_ref().and_then(|p| p.get("reason")).cloned().unwrap_or(Value::Null);
            times.written = true;
            let body = match import(text, open_ok) {
                Ok(body) => body,
                Err(w) => {
                    let why = w.params.as_ref().and_then(|p| p.get("reason")).and_then(Value::as_str);
                    return Err(if matches!(why, Some("item" | "empty")) { e } else { w });
                }
            };
            Ok((body, json!({"read": "as_written", "converted": 0, "kept": converted + kept, "fallback": {"code": e.code, "reason": reason}})))
        }
    }
}

/// A listing of `text` made by `list`, its revolved lines read as what they are: each solid with such
/// faces gets `converted_faces` and an issue `repaired`. A solid that is not closed that way is listed as
/// written, as its import would read it.
pub fn listing(text: &str, list: impl Fn(&str) -> Result<Value, Error>) -> Result<Value, Error> {
    let Some(reading) = read(text) else { return list(text) };
    let Some(new) = &reading.text else { return list(text) };
    let Ok(mut reply) = list(new) else { return list(text) };
    let sound = |s: &Value| s["closed"] == json!(true);
    let has = |s: &Value| s["item"].as_u64().is_some_and(|i| !reading.of(i).is_empty());
    let solids = reply["solids"].as_array().cloned().unwrap_or_default();
    let written = if solids.iter().any(|s| has(s) && !sound(s)) { Some(list(text)?) } else { None };
    let mut back: BTreeSet<u64> = BTreeSet::new();
    let mut notes: BTreeMap<u64, usize> = BTreeMap::new();
    let mut out = Vec::with_capacity(solids.len());
    for mut s in solids {
        let item = s["item"].as_u64().unwrap_or(0);
        let faces = reading.of(item);
        if faces.is_empty() {
            out.push(s);
            continue;
        }
        let other = written.as_ref().filter(|_| !sound(&s)).and_then(|w| w["solids"].as_array())
            .and_then(|w| w.iter().find(|o| o["item"] == s["item"] && o["occurrence"] == s["occurrence"]));
        if let Some(other) = other {
            back.insert(item);
            out.push(other.clone());
            continue;
        }
        s["converted_faces"] = faces.iter().map(|(f, k)| json!({"face": f, "written": WRITTEN, "read": k})).collect();
        notes.insert(item, faces.len());
        out.push(s);
    }
    reply["solids"] = json!(out);
    let of = |i: &Value| i["item"].as_u64().is_some_and(|n| back.contains(&n));
    let mut issues: Vec<Value> = notes.iter().map(|(item, n)| {
        let noun = if *n == 1 { "face" } else { "faces" };
        crate::step::issue("repaired", Some(*item), None, &[], json!({"converted": n}),
            &format!("{n} {noun} written as a revolved line read as the cylinder, cone or plane it is"))
    }).collect();
    issues.extend(reply["issues"].as_array().into_iter().flatten().filter(|i| !of(i)).cloned());
    issues.extend(written.iter().filter_map(|w| w["issues"].as_array()).flatten().filter(|i| of(i)).cloned());
    reply["issues"] = json!(issues);
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::*;

    const O: P3 = [0.0; 3];
    const Z: P3 = [0.0, 0.0, 1.0];

    /// The revolution's normal at angle 0 of the point at `t` along the line, for a line in the x-z plane.
    fn normal(a: P3, b: P3, t: f64) -> (P3, P3) {
        let d = sub(b, a);
        let q = along(a, d, t);
        (q, unit(cross(cross(Z, [q[0], q[1], 0.0]), d)).unwrap())
    }

    #[test]
    fn a_second_reading_is_judged_by_the_longest_first_one_until_the_text_as_written_is_kept() {
        let ms = Duration::from_millis;
        let mut times = super::Times::default();
        assert_eq!(times.second(ms(8000)), ms(8000));   // the whole converted text
        assert_eq!(times.second(ms(5)), ms(8000));      // another solid of it
        times.written = true;
        assert_eq!(times.second(ms(5)), ms(5));         // both texts are kept
    }

    #[test]
    fn each_kind_with_its_normal() {
        // cylinder up and down
        for (a, b) in [([2.0, 0.0, 0.0], [2.0, 0.0, 5.0]), ([2.0, 0.0, 5.0], [2.0, 0.0, 0.0])] {
            let (s, same) = revolved(a, b, O, Z, &[a, b], 5.0).unwrap();
            assert_eq!(s, Surface::Cylinder { origin: [0.0, 0.0, a[2]], axis: Z, radius: 2.0 });
            let (q, n) = normal(a, b, 0.5);
            assert_eq!(dot(n, [q[0], q[1], 0.0]) > 0.0, same);
        }
        // cone, wider up or down, either way along, up to its apex or not
        for (a, b) in [([1.0, 0.0, 0.0], [3.0, 0.0, 4.0]), ([3.0, 0.0, 4.0], [1.0, 0.0, 0.0]), ([3.0, 0.0, 0.0], [0.0, 0.0, 4.0]), ([0.0, 0.0, 4.0], [3.0, 0.0, 0.0])] {
            let (s, same) = revolved(a, b, O, Z, &[a, b], 5.0).unwrap();
            let Surface::Cone { origin, axis, radius, half_angle } = s else { panic!("{s:?}") };
            for p in [a, b] {
                let h = dot(sub(p, origin), axis);
                assert!((radius + h * half_angle.tan() - p[0]).abs() < 1e-14, "{p:?}");
            }
            let (q, n) = normal(a, b, 0.5);
            assert_eq!(dot(n, [q[0], q[1], 0.0]) > 0.0, same);
        }
        // a flat end, from the axis, from a rim and beside the axis
        for (a, b) in [([0.0, 0.0, 1.0], [3.0, 0.0, 1.0]), ([3.0, 0.0, 1.0], [1.0, 0.0, 1.0]), ([1.0, 2.0, 1.0], [5.0, 2.0, 1.0])] {
            let (s, same) = revolved(a, b, O, Z, &[a, b], 5.0).unwrap();
            assert_eq!(s, Surface::Plane { origin: [0.0, 0.0, 1.0], normal: Z });
            assert_eq!(normal(a, b, 0.5).1[2] > 0.0, same);
        }
    }

    #[test]
    fn a_cone_beyond_the_point_of_the_line() {
        // the line is written below the apex at the origin, the face is above it
        let (s, same) = revolved([1.0, 0.0, -1.0], [0.5, 0.0, -0.5], O, Z, &[[2.0, 0.0, 2.0], [3.0, 0.0, 3.0]], 3.0).unwrap();
        let Surface::Cone { origin, axis, radius, half_angle } = s else { panic!("{s:?}") };
        assert_eq!((axis, same), (Z, true));
        assert!((origin[2] - radius).abs() < 1e-14 && (half_angle.tan() - 1.0).abs() < 1e-14, "{origin:?} {radius}");
        // faces on both sides
        assert!(revolved([1.0, 0.0, -1.0], [0.5, 0.0, -0.5], O, Z, &[[2.0, 0.0, 2.0], [1.0, 0.0, -1.0]], 3.0).is_none());
    }

    #[test]
    fn what_is_none_of_the_three_is_left() {
        let on = [[2.0, 0.0, 0.0], [2.0, 0.0, 5.0]];
        let left = |a: P3, b: P3, z: P3| revolved(a, b, O, z, &on, 5.0).is_none();
        assert!(left([2.0, 0.0, 0.0], [2.0, 1.0, 5.0], Z), "a hyperboloid");
        assert!(left([2.0, 5e-8, 0.0], [4.0, 5e-8, 5.0], Z), "1e-8 of the size beside the axis");
        assert!(left([0.0, 0.0, 0.0], [0.0, 0.0, 5.0], Z), "the axis itself");
        assert!(left([2.0, 0.0, 0.0], [2.0, 0.0, 0.0], Z), "no line");
        assert!(left([2.0, 0.0, 0.0], [2.0, 0.0, 5.0], O), "no axis");
        assert!(left([-1.0, 0.0, 0.0], [2.0, 0.0, 0.0], Z), "a flat end through the axis");
        assert!(left([2.0, 0.0, 0.0], [2.0 + 1e-8, 0.0, 5.0], Z), "a cone too steep to tell");
        assert!(left([2.0, 0.0, 1e5], [2.0, 0.0, 2e5], Z), "a line far from its face");
    }

    #[test]
    fn statements_step_over_strings_and_comments() {
        let text = "DATA;\n#1=A('x;#2=B(''y'');');/* #3=C(); */\n #3 = D(\n#1);#3=E();\nENDSEC;";
        let at = statements(text, &BTreeSet::from([1, 2, 3]));
        assert_eq!(&text[at[&1].clone()], "A('x;#2=B(''y'');')");
        assert_eq!(&text[at[&3].clone()], " D(\n#1)");
        assert!(!at.contains_key(&2));
    }

    #[test]
    fn a_second_read_only_where_it_can_end() {
        let s = Duration::from_secs;
        assert!(worth_a_second_read(s(100), None));
        assert!(worth_a_second_read(s(8), Some(s(12))) && worth_a_second_read(s(8), Some(s(8))));
        assert!(!worth_a_second_read(s(8), Some(s(7))) && !worth_a_second_read(s(18), Some(Duration::ZERO)));
    }

    #[test]
    fn reals_as_part_21_writes_them() {
        assert_eq!([real(1.0), real(1e-20), real(-2.5e30), real(0.1)], ["1.0", "1.E-20", "-2.5E30", "0.1"]);
    }
}
