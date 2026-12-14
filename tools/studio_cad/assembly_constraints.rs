// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! The constraint diagnostics of a version 13 assembly (docs/packages/simcase/cad_document_v13.md
//! sections 5 and 15), as the worker gives them before meshing, solving or estimating: from the stored
//! placements, with nothing written. Mirrors `solve` and `cadAssemblyDiagnostics` of
//! workspace-cad-assembly.mjs step for step; both give the same code and `params` on the same document
//! and face tables (tests/simcase/test_studio_cad_upgrade.py).
use super::{AssemblyConstraint, Document, Error, Instance, Kind, Result, qualified};
use serde_json::{Value, json};
use std::collections::{HashMap, HashSet};

type V3 = [f64; 3];
type M3 = [[f64; 3]; 3];
const IDENTITY: M3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
const DEG: f64 = std::f64::consts::PI / 180.0;

fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn scale(a: V3, k: f64) -> V3 {
    [a[0] * k, a[1] * k, a[2] * k]
}
fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}
fn unit(a: V3) -> V3 {
    scale(a, 1.0 / norm(a))
}
fn apply(r: &M3, v: V3) -> V3 {
    [dot(r[0], v), dot(r[1], v), dot(r[2], v)]
}
fn compose(a: &M3, b: &M3) -> M3 {
    let mut out = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
        }
    }
    out
}
/// The rotation matrix of a turn by `deg` degrees about `axis`; whole multiples of 90° about x, y or z
/// give entries of exactly 0, 1 or -1 (section 4).
fn rotation(axis: V3, deg: f64) -> M3 {
    let [x, y, z] = unit(axis);
    let quarter = deg % 90.0 == 0.0 && [x, y, z].iter().filter(|v| **v == 0.0).count() == 2;
    let (c, s) = if quarter {
        let k = ((deg / 90.0) % 4.0) as usize;
        ([1.0, 0.0, -1.0, 0.0][k], [0.0, 1.0, 0.0, -1.0][k])
    } else {
        ((deg * DEG).cos(), (deg * DEG).sin())
    };
    let cc = 1.0 - c;
    [
        [c + x * x * cc, x * y * cc - z * s, x * z * cc + y * s],
        [y * x * cc + z * s, c + y * y * cc, y * z * cc - x * s],
        [z * x * cc - y * s, z * y * cc + x * s, c + z * z * cc],
    ]
}
#[derive(Clone, Copy)]
struct Transform {
    r: M3,
    t: V3,
}
fn transform_of(x: &Instance) -> Transform {
    let pl = x.placement.clone().unwrap_or_default();
    Transform {
        r: pl.rotation.map(|q| rotation(q.axis, q.angle)).unwrap_or(IDENTITY),
        t: pl.translation.unwrap_or([0.0; 3]),
    }
}
/// The smallest rotation taking unit `a` to unit `b`; at exactly 180° about normalize(a × e), e the
/// coordinate axis least aligned with a (the first on a tie).
fn turn_between(a: V3, b: V3) -> M3 {
    let c = dot(a, b);
    let w = cross(a, b);
    if norm(w) == 0.0 && c > 0.0 {
        return IDENTITY;
    }
    if norm(w) == 0.0 {
        let k = (0..3).fold(0, |m, j| if a[j].abs() < a[m].abs() { j } else { m });
        let mut e = [0.0; 3];
        e[k] = 1.0;
        return rotation(unit(cross(a, e)), 180.0);
    }
    rotation(w, norm(w).atan2(c) / DEG)
}
fn turn_about(tr: Transform, q: &M3, p: V3) -> Transform {
    Transform { r: compose(q, &tr.r), t: add(apply(q, sub(tr.t, p)), p) }
}

/// A face of a worker face table in its part definition's coordinates (protocol 9 `geometry`): a plane
/// `{point_mm, normal}` or an axis line `{axis_point_mm, axis}`.
#[derive(Clone, Debug)]
pub struct Face {
    pub surface: String,
    point: V3,
    direction: V3,
    /// Some(true) for a plane, Some(false) for an axis line, None for neither
    planar: Option<bool>,
}
/// The faces of a protocol 9 reply's `bodies` (or of the reply itself), by qualified reference.
pub fn face_geometry(reply: &Value) -> Result<HashMap<String, Face>> {
    let bodies = reply
        .as_array()
        .or_else(|| reply.get("bodies").and_then(Value::as_array))
        .ok_or_else(|| Error::coded("CAD_SCHEMA", "The constraint diagnostics need the worker's face tables."))?;
    let v3 = |v: &Value| -> Option<V3> {
        let a = v.as_array()?;
        (a.len() == 3).then_some(())?;
        Some([a[0].as_f64()?, a[1].as_f64()?, a[2].as_f64()?])
    };
    let mut out = HashMap::new();
    for b in bodies {
        let instance = b.get("instance").and_then(Value::as_str).unwrap_or("");
        for f in b.get("face_table").and_then(Value::as_array).into_iter().flatten() {
            let (Some(g), Some(reference)) = (f.get("geometry"), f.get("reference").and_then(Value::as_str)) else {
                continue;
            };
            let reference = match qualified(reference).0 {
                Some(_) => reference.to_string(),
                None => format!("{instance}:{reference}"),
            };
            let surface = f.get("surface").and_then(Value::as_str).unwrap_or("other").to_string();
            // a face whose geometry has neither form is kept by its surface, refused when a constraint names it
            let face = if let (Some(p), Some(n)) = (g.get("point_mm").and_then(v3), g.get("normal").and_then(v3)) {
                Face { surface, point: p, direction: n, planar: Some(true) }
            } else if let (Some(p), Some(a)) = (g.get("axis_point_mm").and_then(v3), g.get("axis").and_then(v3)) {
                Face { surface, point: p, direction: a, planar: Some(false) }
            } else {
                Face { surface, point: [0.0; 3], direction: [0.0; 3], planar: None }
            };
            out.insert(reference, face);
        }
    }
    Ok(out)
}
fn face_of<'a>(geometry: &'a HashMap<String, Face>, c: &AssemblyConstraint, face: &str) -> Result<&'a Face> {
    let g = geometry.get(face);
    let fits = match g {
        Some(g) if c.kind == "mate" => g.surface == "plane" && g.planar == Some(true),
        Some(g) => (g.surface == "cylinder" || g.surface == "cone") && g.planar == Some(false),
        None => false,
    };
    if fits {
        return Ok(g.unwrap());
    }
    Err(Error::coded(
        "CAD_ASSEMBLY_FACE",
        format!("Face {face} of {} does not suit a {} constraint.", c.id, c.kind),
    )
    .with_params(json!({"constraint": c.id, "face": face, "surface": g.map_or("other", |g| g.surface.as_str())})))
}
/// A face's plane or axis placed by a transform: (point, direction).
fn placed(g: &Face, tr: &Transform) -> (V3, V3) {
    (add(apply(&tr.r, g.point), tr.t), apply(&tr.r, g.direction))
}
/// The residuals of a constraint (section 5): (mm, deg).
fn residual(c: &AssemblyConstraint, ga: &Face, gb: &Face, ta: &Transform, tb: &Transform) -> (f64, f64) {
    let (pa, da) = placed(ga, ta);
    let (pb, db) = placed(gb, tb);
    if c.kind == "mate" {
        let angle = (-dot(unit(db), unit(da))).clamp(-1.0, 1.0).acos() / DEG;
        return ((dot(sub(pb, pa), unit(da)) - c.offset.unwrap_or(0.0)).abs(), angle);
    }
    let d = unit(da);
    let w = sub(pb, pa);
    let off = sub(w, scale(d, dot(w, d)));
    let angle = dot(unit(db), d).abs().min(1.0).acos() / DEG;
    (norm(off), angle)
}
/// Move side `moving` of the constraint so that it holds, by the closed forms of section 5.
fn place(c: &AssemblyConstraint, ga: &Face, gb: &Face, ta: &Transform, tb: &Transform, moving: usize) -> Transform {
    let (g, tr, gr, trr) = if moving == 1 { (gb, *tb, ga, *ta) } else { (ga, *ta, gb, *tb) };
    let (mp, md) = placed(g, &tr);
    let (rp, rd) = placed(gr, &trr);
    if c.kind == "mate" {
        let q = turn_between(unit(md), scale(unit(rd), -1.0));
        let mut next = turn_about(tr, &q, mp);
        let pm = placed(g, &next).0;
        let offset = c.offset.unwrap_or(0.0);
        let n = unit(rd);
        next.t = if moving == 1 {
            add(next.t, scale(n, offset - dot(sub(pm, rp), n)))
        } else {
            add(next.t, scale(n, dot(rp, n) + offset - dot(pm, n)))
        };
        return next;
    }
    let d = unit(rd);
    let dm = unit(md);
    let target = if dot(dm, d) >= 0.0 { d } else { scale(d, -1.0) };
    let next = turn_about(tr, &turn_between(dm, target), mp);
    let w = sub(placed(g, &next).0, rp);
    Transform { r: next.r, t: sub(next.t, sub(w, scale(d, dot(w, d)))) }
}
type Row = [f64; 6];
/// The rows a constraint puts on the twist [v, ω] of its moving instance about the point o.
fn rows(c: &AssemblyConstraint, g: Option<&Face>, tr: &Transform, o: V3) -> Vec<Row> {
    let Some(g) = g.filter(|_| c.kind != "fixed") else {
        return (0..6).map(|k| { let mut r = [0.0; 6]; r[k] = 1.0; r }).collect();
    };
    let (mp, md) = placed(g, tr);
    let n = unit(md);
    let k = (0..3).fold(0, |q, j| if n[j].abs() < n[q].abs() { j } else { q });
    let mut e = [0.0; 3];
    e[k] = 1.0;
    let e1 = unit(cross(n, e));
    let e2 = cross(n, e1);
    let arm = sub(mp, o);
    let point = |d: V3| { let m = cross(arm, d); [d[0], d[1], d[2], m[0], m[1], m[2]] };
    let turn = |d: V3| [0.0, 0.0, 0.0, d[0], d[1], d[2]];
    if c.kind == "mate" {
        vec![point(n), turn(e1), turn(e2)]
    } else {
        vec![point(e1), point(e2), turn(e1), turn(e2)]
    }
}
struct Reduced {
    rank: usize,
    rref: Vec<Row>,
    pivots: Vec<usize>,
}
/// The rank of a set of 6-vectors, by elimination with a tolerance relative to the largest entry.
fn reduce(list: &[Row]) -> Reduced {
    let mut m: Vec<Row> = list.to_vec();
    let largest = m.iter().flatten().fold(1.0_f64, |a, v| a.max(v.abs()));
    let tol = 1e-9 * largest;
    let mut pivots = vec![];
    let mut row = 0;
    let mut col = 0;
    while col < 6 && row < m.len() {
        let mut p = row;
        for i in row + 1..m.len() {
            if m[i][col].abs() > m[p][col].abs() {
                p = i;
            }
        }
        if m[p][col].abs() <= tol {
            col += 1;
            continue;
        }
        m.swap(row, p);
        let piv = m[row][col];
        for j in 0..6 {
            m[row][j] /= piv;
        }
        for i in 0..m.len() {
            if i != row && m[i][col] != 0.0 {
                let f = m[i][col];
                for j in 0..6 {
                    m[i][j] -= f * m[row][j];
                }
            }
        }
        pivots.push(col);
        row += 1;
        col += 1;
    }
    m.truncate(row);
    Reduced { rank: row, rref: m, pivots }
}
/// The free motions of an instance in the form of version 11 section 9 (see freeMotions in
/// workspace-cad-assembly.mjs): turns first in the basis, listed translations first.
fn free_motions(list: &[Row], o: V3) -> Vec<Value> {
    let r = reduce(list);
    let free: Vec<usize> = (0..6).filter(|j| !r.pivots.contains(j)).collect();
    let basis: Vec<Row> = free
        .iter()
        .map(|&f| {
            let mut v = [0.0; 6];
            v[f] = 1.0;
            for (i, row) in r.rref.iter().enumerate() {
                v[r.pivots[i]] = -row[f];
            }
            v
        })
        .collect();
    let turns_first = |v: Row| [v[3], v[4], v[5], v[0], v[1], v[2]];
    let canon: Vec<Row> = reduce(&basis.into_iter().map(turns_first).collect::<Vec<_>>())
        .rref
        .into_iter()
        .map(turns_first)
        .map(|v| {
            let w = norm([v[3], v[4], v[5]]);
            let len = if w > 1e-12 { w } else { norm([v[0], v[1], v[2]]) };
            v.map(|x| x / len)
        })
        .collect();
    let axes = ["x", "y", "z"];
    let clean = |v: V3| v.map(|x| if x.abs() < 1e-12 { 0.0 } else { x });
    let which = |d: V3| -> Option<usize> {
        let nonzero: Vec<usize> = (0..3).filter(|&j| d[j] != 0.0).collect();
        (nonzero.len() == 1 && d[nonzero[0]].abs() == 1.0).then(|| nonzero[0])
    };
    let zero = |x: f64| if x == 0.0 { 0.0 } else { x };
    let mut motions: Vec<(usize, usize, Value)> = canon
        .iter()
        .enumerate()
        .map(|(i, v)| {
            let lin = clean([v[0], v[1], v[2]]);
            let ang = clean([v[3], v[4], v[5]]);
            if norm(ang) == 0.0 {
                if let Some(k) = which(lin) {
                    return (0, i, json!({"kind": "translation", "axis": axes[k]}));
                }
            }
            if norm(ang) > 0.0 && dot(lin, ang).abs() <= 1e-12 {
                if let Some(k) = which(ang) {
                    let q = add(o, scale(cross(ang, lin), 1.0 / dot(ang, ang))).map(zero);
                    return (1, i, json!({"kind": "rotation", "axis": axes[k], "point_mm": q}));
                }
            }
            (2, i, json!({"kind": "other", "rotation": ang.map(zero), "translation_mm": lin.map(zero)}))
        })
        .collect();
    motions.sort_by_key(|(rank, i, _)| (*rank, *i));
    motions.into_iter().map(|(_, _, m)| m).collect()
}
fn owner_of(face: &str) -> &str {
    qualified(face).0.unwrap_or("")
}

/// The diagnostics of section 5 from the stored placements, without changing the document:
/// `{degrees_of_freedom, free, conflicting, redundant}`; `CAD_ASSEMBLY_FACE` for a constraint face whose
/// surface does not suit its kind. Constraints with an `unresolved` list are left out (section 6).
pub fn diagnostics(doc: &Document, geometry: &HashMap<String, Face>) -> Result<Value> {
    if doc.kind != Kind::Assembly {
        return Err(Error::coded("CAD_SCHEMA", "The constraint diagnostics take an assembly."));
    }
    let mut tr: HashMap<&str, Transform> = doc.instances.iter().map(|x| (x.id.as_str(), transform_of(x))).collect();
    let mut placed_ids: HashSet<&str> = HashSet::new();
    let mut kept: HashMap<&str, Vec<&AssemblyConstraint>> = doc.instances.iter().map(|x| (x.id.as_str(), vec![])).collect();
    let (mut conflicting, mut redundant): (Vec<&str>, Vec<&str>) = (vec![], vec![]);
    let pending: Vec<&AssemblyConstraint> = doc.constraints.iter().filter(|c| c.unresolved.is_empty()).collect();
    let mut sizes = vec![1.0_f64];
    for x in &doc.instances {
        sizes.extend(tr[x.id.as_str()].t.map(f64::abs));
    }
    // the JS reads its geometry map in insertion order; the largest is order-free
    for g in geometry.values().filter(|g| g.planar.is_some()) {
        sizes.extend(g.point.map(f64::abs));
    }
    let size = sizes.iter().fold(f64::MIN, |a, b| a.max(*b));
    let (tol_mm, tol_deg) = (1e-9 * size, 1e-9 / DEG);
    let owners_of = |c: &'_ AssemblyConstraint| -> Vec<String> {
        if c.kind == "fixed" {
            vec![c.instance.clone().unwrap_or_default()]
        } else {
            c.faces.iter().map(|f| owner_of(f).to_string()).collect()
        }
    };
    let holds = |c: &AssemblyConstraint, tr: &HashMap<&str, Transform>| -> Result<bool> {
        if c.kind == "fixed" {
            return Ok(true);
        }
        let ga = face_of(geometry, c, &c.faces[0])?;
        let gb = face_of(geometry, c, &c.faces[1])?;
        let (mm, deg) = residual(c, ga, gb, &tr[owner_of(&c.faces[0])], &tr[owner_of(&c.faces[1])]);
        Ok(mm <= tol_mm && deg <= tol_deg)
    };
    let rows_for = |c: &AssemblyConstraint, id: &str, tr: &HashMap<&str, Transform>| -> Result<Vec<Row>> {
        let t = tr[id];
        if c.kind == "fixed" {
            return Ok(rows(c, None, &t, t.t));
        }
        let k = owners_of(c).iter().position(|o| o == id).unwrap_or(0);
        Ok(rows(c, Some(face_of(geometry, c, &c.faces[k])?), &t, t.t))
    };
    let all_rows = |id: &str, kept: &HashMap<&str, Vec<&AssemblyConstraint>>, tr: &HashMap<&str, Transform>| -> Result<Vec<Row>> {
        let mut out = vec![];
        for c in &kept[id] {
            out.extend(rows_for(c, id, tr)?);
        }
        Ok(out)
    };
    let mut left: Vec<&AssemblyConstraint> = pending.clone();
    while !left.is_empty() {
        let mut progress = false;
        for c in left.clone() {
            let owners = owners_of(c);
            if c.kind == "fixed" {
                left.retain(|x| !std::ptr::eq(*x, c));
                progress = true;
                let Some(id) = doc.instances.iter().map(|x| x.id.as_str()).find(|x| *x == owners[0]) else {
                    continue;
                };
                if reduce(&all_rows(id, &kept, &tr)?).rank == 6 {
                    redundant.push(&c.id);
                } else {
                    kept.get_mut(id).unwrap().push(c);
                    placed_ids.insert(id);
                }
                continue;
            }
            let a = doc.instances.iter().map(|x| x.id.as_str()).find(|x| *x == owners[0]).unwrap_or("");
            let b = doc.instances.iter().map(|x| x.id.as_str()).find(|x| *x == owners[1]).unwrap_or("");
            let (pa, pb) = (placed_ids.contains(a), placed_ids.contains(b));
            if !pa && !pb {
                continue;
            }
            left.retain(|x| !std::ptr::eq(*x, c));
            progress = true;
            let rank_of = |id: &str| -> Result<usize> { Ok(reduce(&all_rows(id, &kept, &tr)?).rank) };
            let moving = if pa && pb {
                if rank_of(b)? < 6 { 1 } else if rank_of(a)? < 6 { 0 } else { 1 }
            } else if pb {
                0
            } else {
                1
            };
            let id = if moving == 1 { b } else { a };
            let before = rank_of(id)?;
            let mut list = all_rows(id, &kept, &tr)?;
            list.extend(rows_for(c, id, &tr)?);
            if reduce(&list).rank <= before {
                if holds(c, &tr)? { redundant.push(&c.id) } else { conflicting.push(&c.id) }
                continue;
            }
            let ga = face_of(geometry, c, &c.faces[0])?;
            let gb = face_of(geometry, c, &c.faces[1])?;
            let previous = tr[id];
            // a constraint that already holds leaves its instance where it is (as Studio's solve)
            if !holds(c, &tr)? {
                let next = place(c, ga, gb, &tr[a], &tr[b], moving);
                tr.insert(id, next);
            }
            let mut all_hold = true;
            for x in &kept[id] {
                if !holds(x, &tr)? {
                    all_hold = false;
                    break;
                }
            }
            if !all_hold {
                tr.insert(id, previous);
                conflicting.push(&c.id);
                continue;
            }
            kept.get_mut(id).unwrap().push(c);
            placed_ids.insert(a);
            placed_ids.insert(b);
        }
        if !progress {
            let owners = owners_of(left[0]);
            if let Some(id) = doc.instances.iter().map(|x| x.id.as_str()).find(|x| *x == owners[0]) {
                placed_ids.insert(id);
            }
        }
    }
    let mut ids: Vec<&str> = doc.instances.iter().map(|x| x.id.as_str()).collect();
    ids.sort();
    let (mut free, mut dof) = (vec![], 0);
    for id in ids {
        let list = all_rows(id, &kept, &tr)?;
        let n = 6 - reduce(&list).rank;
        dof += n;
        if n > 0 {
            free.push(json!({"instance": id, "degrees_of_freedom": n, "motions": free_motions(&list, tr[id].t)}));
        }
    }
    let order = |id: &&str| doc.constraints.iter().position(|c| c.id == *id);
    conflicting.sort_by_key(order);
    redundant.sort_by_key(order);
    Ok(json!({"degrees_of_freedom": dof, "free": free, "conflicting": conflicting, "redundant": redundant}))
}
/// The refusal of section 5 when the assembly is not determined: `CAD_ASSEMBLY_CONSTRAINTS` with the
/// diagnostics as `params`, or nothing.
#[allow(dead_code)] // called in the worker flow by track B
pub fn check_determined(doc: &Document, geometry: &HashMap<String, Face>) -> Result<()> {
    let d = diagnostics(doc, geometry)?;
    let clear = d["degrees_of_freedom"] == 0
        && d["conflicting"].as_array().is_some_and(Vec::is_empty)
        && d["redundant"].as_array().is_some_and(Vec::is_empty);
    if clear {
        return Ok(());
    }
    Err(Error::coded("CAD_ASSEMBLY_CONSTRAINTS", "The assembly is not determined by its constraints.").with_params(d))
}
