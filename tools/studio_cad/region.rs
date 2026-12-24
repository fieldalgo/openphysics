// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! The region features (CAD document version 16 section 6): `enclosure` (section
//! 6.1), a new body around other bodies with a margin, and `cavity` (section 6.2), the void inside a
//! body as a new body.
//!
//! An enclosure is the kernel's box, cylinder or sphere on the exact bounding box of the bodies it is
//! built around (the reply's `measures.bbox`), with each of those bodies cut from it when `subtract`
//! holds. Its outer faces are named by where they lie (`x_low` … `z_high`, `side`/`low`/`high`,
//! `surface`); the faces the cut leaves on the enclosed bodies carry no source.
//!
//! A cavity is the piece of a box around `from` with `from` cut away that one of `from`'s inner shells
//! bounds: the kernel's lumps of that cut, the piece whose faces all lie on that shell's faces. Each of
//! its faces is named `<cavity>/wall/<n>`, n the face of `from` it lies on.
use super::Error;
use crate::document::{Around, Axis, EnclosureShape, Margin};
use crate::faces::{self, Solid};
use crate::features;
use serde_json::json;
use solidcraft_kernel as kernel;
use solidcraft_kernel::api::record::Vec3;
use solidcraft_kernel::BoolOp;
use solidcraft_kernel::history::{Change, FaceOrigin};
use std::collections::HashSet;

fn at(path: &str, error: Error) -> Error {
    Error { path: error.path.or_else(|| Some(path.into())), ..error }
}

fn refused(code: &'static str, reason: &str, message: impl Into<String>, params: serde_json::Value) -> Error {
    let mut params = params;
    params["reason"] = json!(reason);
    Error::coded(code, message).with_params(params)
}

/// The number of voids of `body` (version 16 section 6.2, `bodies[i].voids`): the inner shells of its
/// material regions.
pub fn void_count(body: &kernel::Body) -> usize {
    if body.is_mesh() {
        return 0;
    }
    voids(body).len()
}

/// The inner shells of `body`'s material regions, in the kernel's shell order, each as its faces.
fn voids(body: &kernel::Body) -> Vec<Vec<usize>> {
    let record = body.record();
    let mut inner: Vec<u32> = record
        .regions
        .iter()
        .skip(1)
        .filter(|r| !r.void)
        .flat_map(|r| r.shells.iter().skip(1).copied())
        .collect();
    inner.sort_unstable();
    inner.dedup();
    inner
        .into_iter()
        .filter_map(|s| match record.shells.get(s as usize) {
            Some(kernel::api::record::brep::Shell::Faces { faces, .. }) => Some(faces.iter().map(|f| f.face as usize).collect()),
            _ => None,
        })
        .collect()
}

/// The exact axis-aligned box of `solid` (version 7 `measures.bbox`, as the reply gives it).
fn bounds(solid: &Solid) -> Result<(Vec3, Vec3), String> {
    if let Some([lo, hi]) = faces::screw_box(&solid.body) {
        return Ok((Vec3::new(lo[0], lo[1], lo[2]), Vec3::new(hi[0], hi[1], hi[2])));
    }
    let m = kernel::measure(&solid.body).map_err(|e| e.to_string())?;
    Ok((m.bbox.min, m.bbox.max))
}

fn axis_index(axis: Axis) -> usize {
    match axis {
        Axis::X => 0,
        Axis::Y => 1,
        Axis::Z => 2,
    }
}

fn norm(v: Vec3) -> f64 {
    (v.x * v.x + v.y * v.y + v.z * v.z).sqrt()
}

fn get(v: Vec3, k: usize) -> f64 {
    [v.x, v.y, v.z][k]
}

/// Replays `enclosure` command `index`, making `body`; `margin` in the document unit (`scale` to mm).
#[allow(clippy::too_many_arguments)]
pub fn enclosure(
    model: &mut features::Features,
    ids: &mut HashSet<String>,
    index: usize,
    id: String,
    body: String,
    shape: EnclosureShape,
    around: Around,
    margin: Margin,
    axis: Axis,
    subtract: bool,
    scale: f64,
) -> Result<(), Error> {
    let path = format!("/commands/{index}");
    crate::register(ids, &id)?;
    crate::register(ids, &body)?;
    let named: Vec<String> = match around {
        Around::All => model.body_ids(),
        Around::Bodies(list) => list,
    };
    if named.is_empty() {
        return Err(Error::new("CAD_ENCLOSURE", path, "There is no body to build the enclosure around.")
            .with_params(json!({"reason": "empty"})));
    }
    let mut solids = Vec::with_capacity(named.len());
    for (k, b) in named.iter().enumerate() {
        let solid = model
            .solid(b)
            .ok_or_else(|| Error::new("CAD_ID_UNKNOWN", format!("{path}/around/{k}"), "Unknown body"))?
            .clone();
        solids.push(solid);
    }
    let made = enclosed(&id, &named, &solids, shape, &margin, axis, subtract, scale).map_err(|e| at(&path, e))?;
    model.add_region("enclosure", id, body, made, if subtract { named } else { Vec::new() });
    Ok(())
}

/// The enclosure solid with its outer faces named; refusals without a path.
#[allow(clippy::too_many_arguments)]
fn enclosed(
    id: &str,
    named: &[String],
    solids: &[Solid],
    shape: EnclosureShape,
    margin: &Margin,
    axis: Axis,
    subtract: bool,
    scale: f64,
) -> Result<Solid, Error> {
    let kernel_refused = |message: String| refused("CAD_ENCLOSURE", "kernel", message.clone(), json!({"message": message, "bodies": []}));
    let mut lo = Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut hi = Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for (b, solid) in named.iter().zip(solids) {
        let (l, h) = bounds(solid).map_err(|e| {
            let message = format!("The bounding box of {b} could not be measured: {e}");
            refused("CAD_ENCLOSURE", "kernel", message.clone(), json!({"message": message, "bodies": [b]}))
        })?;
        lo = Vec3::new(lo.x.min(l.x), lo.y.min(l.y), lo.z.min(l.z));
        hi = Vec3::new(hi.x.max(h.x), hi.y.max(h.y), hi.z.max(h.z));
    }
    let mm = |v: f64| v * scale;
    let centre = Vec3::new((lo.x + hi.x) / 2.0, (lo.y + hi.y) / 2.0, (lo.z + hi.z) / 2.0);
    // The primitive, and how its faces are named by where their centroids lie.
    let (outer, names): (kernel::Body, Box<dyn Fn([f64; 3]) -> Option<&'static str>>) = match (shape, margin) {
        (EnclosureShape::Box, m) => {
            let [mx, my, mz] = match m {
                Margin::Length(d) => [[*d, *d]; 3],
                Margin::Box { x, y, z } => [*x, *y, *z],
                Margin::Cylinder { .. } => return Err(Error::coded("CAD_SCHEMA", "A box enclosure's margin is one length or one per axis.")),
            };
            let a = Vec3::new(lo.x - mm(mx[0]), lo.y - mm(my[0]), lo.z - mm(mz[0]));
            let b = Vec3::new(hi.x + mm(mx[1]), hi.y + mm(my[1]), hi.z + mm(mz[1]));
            let body = kernel::box_solid(a, b).map_err(|e| kernel_refused(format!("The CAD kernel refused the box: {e}")))?;
            let tol = 1e-9 * norm(b - a).max(1.0);
            let name = move |c: [f64; 3]| {
                const SIDES: [[&str; 2]; 3] = [["x_low", "x_high"], ["y_low", "y_high"], ["z_low", "z_high"]];
                (0..3).find_map(|k| {
                    if (c[k] - get(a, k)).abs() <= tol {
                        Some(SIDES[k][0])
                    } else if (c[k] - get(b, k)).abs() <= tol {
                        Some(SIDES[k][1])
                    } else {
                        None
                    }
                })
            };
            (body, Box::new(name))
        }
        (EnclosureShape::Cylinder, Margin::Cylinder { radial, axial }) => {
            let k = axis_index(axis);
            let (u, v) = ((k + 1) % 3, (k + 2) % 3);
            // The smallest cylinder about the axis that holds the box: through the centre of the box's
            // section, its radius half the section's diagonal.
            let half = ((get(hi, u) - get(lo, u)).powi(2) + (get(hi, v) - get(lo, v)).powi(2)).sqrt() / 2.0;
            let radius = half + mm(*radial);
            let (start, end) = (get(lo, k) - mm(axial[0]), get(hi, k) + mm(axial[1]));
            let mut base = [centre.x, centre.y, centre.z];
            base[k] = start;
            let mut dir = [0.0; 3];
            dir[k] = 1.0;
            let body = kernel::cylinder(Vec3::new(base[0], base[1], base[2]), Vec3::new(dir[0], dir[1], dir[2]), radius, end - start)
                .map_err(|e| kernel_refused(format!("The CAD kernel refused the cylinder: {e}")))?;
            let tol = 1e-9 * (end - start).abs().max(radius).max(1.0);
            let name = move |c: [f64; 3]| {
                Some(if (c[k] - start).abs() <= tol {
                    "low"
                } else if (c[k] - end).abs() <= tol {
                    "high"
                } else {
                    "side"
                })
            };
            (body, Box::new(name))
        }
        (EnclosureShape::Sphere, Margin::Length(d)) => {
            // The sphere about the box's centre through its corners.
            let radius = norm(hi - lo) / 2.0 + mm(*d);
            let body = kernel::sphere(centre, radius).map_err(|e| kernel_refused(format!("The CAD kernel refused the sphere: {e}")))?;
            (body, Box::new(|_| Some("surface")))
        }
        _ => return Err(Error::coded("CAD_SCHEMA", "The enclosure's margin does not suit its shape.")),
    };
    let mut sources = Vec::with_capacity(outer.face_count());
    for face in 0..outer.face_count() {
        let (_, c) = faces::exact_measure(&outer, face)?;
        let name = names(c).ok_or_else(|| kernel_refused(format!("Face {face} of the enclosure lies on none of its sides")))?;
        sources.push(vec![format!("{id}/{name}")]);
    }
    let whole = Solid { body: outer, sources };
    let mut made = whole.clone();
    if subtract {
        made = cut_all_out(&whole, named, solids, &kernel::Body::validity)?;
        // The faces the cut leaves lie on the enclosed bodies' faces: they carry no source of their own.
        let own = format!("{id}/");
        for s in &mut made.sources {
            s.retain(|x| x.starts_with(&own));
        }
    }
    let invalid = made.body.validity();
    if !invalid.is_empty() {
        let message = invalid.join("; ");
        return Err(refused("CAD_ENCLOSURE", "invalid", message.clone(), json!({"message": message})));
    }
    Ok(made)
}

/// `whole` with every one of `solids` (the bodies `named`) cut away, one after another, and only the last result checked as
/// a solid by `faults`: the check measures the whole region's volume, so after each cut its time grew as the square of the
/// bodies (73 bodies: 18 s of 51). Where a cut or that check fails, the bodies are cut again with each result checked, so
/// that the refusal names the body it came with.
fn cut_all_out(whole: &Solid, named: &[String], solids: &[Solid], faults: &faces::Soundness<'_>) -> Result<Solid, Error> {
    if solids.len() > 1 {
        if let Ok(made) = cut_in_turn(whole, named, solids, &faces::unchecked) {
            if faults(&made.body).is_empty() {
                return Ok(made);
            }
        }
    }
    cut_in_turn(whole, named, solids, faults)
}

/// `whole` with each of `solids` (the bodies `named`) cut away in turn, each result checked by `faults`.
fn cut_in_turn(whole: &Solid, named: &[String], solids: &[Solid], faults: &faces::Soundness<'_>) -> Result<Solid, Error> {
    let mut made = whole.clone();
    for (b, tool) in named.iter().zip(solids) {
        let before = made.body.clone();
        made = faces::combined(&made, tool, BoolOp::Cut, "CAD_ENCLOSURE", false, faults).map_err(|e| {
            // One command, one body (section 6.1): a cut that leaves pieces meeting only along lines or
            // at points (a plate whose edges lie on a cylinder at margin 0) is `pieces`.
            if e.params.as_ref().and_then(|p| p["reason"].as_str()) == Some("disconnected") {
                let count = kernel::boolean(&before, &tool.body, BoolOp::Cut).ok().flatten().map(|r| r.material_region_count());
                let message = format!(
                    "The enclosure falls into {} pieces around the bodies; give a margin above 0.",
                    count.map_or_else(|| "several".to_string(), |n| n.to_string())
                );
                return refused("CAD_ENCLOSURE", "pieces", message, json!({"count": count, "bodies": named}));
            }
            // Section 6.1: a subtract that leaves no region (a box with margin 0 around a box) is `empty`.
            if e.params.as_ref().and_then(|p| p["reason"].as_str()) == Some("empty") {
                let message = "Nothing is left of the enclosure around the bodies; give a margin above 0.";
                return refused("CAD_ENCLOSURE", "empty", message, json!({"bodies": named}));
            }
            let message = e.message.clone();
            refused("CAD_ENCLOSURE", "kernel", message.clone(), json!({"message": message, "bodies": [b]}))
        })?;
    }
    Ok(made)
}

/// Replays `cavity` command `index`, making `body` from void `void` (the first when absent) of `from`.
#[allow(clippy::too_many_arguments, unused_variables)]
pub fn cavity(
    model: &mut features::Features,
    ids: &mut HashSet<String>,
    index: usize,
    id: String,
    body: String,
    from: String,
    void: Option<u64>,
    scale: f64,
) -> Result<(), Error> {
    let path = format!("/commands/{index}");
    crate::register(ids, &id)?;
    crate::register(ids, &body)?;
    let source = model
        .solid(&from)
        .ok_or_else(|| Error::new("CAD_ID_UNKNOWN", format!("{path}/from"), "Unknown body"))?
        .clone();
    let made = hollow(&id, &from, &source, void).map_err(|e| at(&path, e))?;
    model.add_region("cavity", id, body, made, vec![from]);
    Ok(())
}

/// The void of `from` as a solid, its faces `<id>/wall/<n>`; refusals without a path.
fn hollow(id: &str, from: &str, source: &Solid, void: Option<u64>) -> Result<Solid, Error> {
    let all = if source.body.is_mesh() { Vec::new() } else { voids(&source.body) };
    if all.is_empty() {
        return Err(refused("CAD_CAVITY", "none", format!("The body {from} has no void."), json!({"from": from})));
    }
    let k = void.unwrap_or(0);
    let Some(walls) = usize::try_from(k).ok().and_then(|k| all.get(k)) else {
        return Err(refused("CAD_CAVITY", "void", format!("The body {from} has no void {k}."), json!({"void": k, "count": all.len()})));
    };
    let walls: HashSet<usize> = walls.iter().copied().collect();
    let kernel_refused = |message: String| {
        let faces: Vec<String> = Vec::new();
        refused("CAD_CAVITY", "kernel", message.clone(), json!({"message": message, "faces": faces}))
    };
    // A box around `from` with `from` cut away: the space around it and each void, as lumps.
    let (lo, hi) = bounds(source).map_err(|e| kernel_refused(format!("The bounding box of {from} could not be measured: {e}")))?;
    let pad = 0.1 * norm(hi - lo).max(1.0);
    let around = kernel::box_solid(lo - Vec3::new(pad, pad, pad), hi + Vec3::new(pad, pad, pad))
        .map_err(|e| kernel_refused(format!("The CAD kernel refused the box around the body: {e}")))?;
    let cut = kernel::boolean(&around, &source.body, BoolOp::Cut)
        .map_err(|e| kernel_refused(format!("The CAD kernel refused the operation: {e}")))?
        .ok_or_else(|| kernel_refused("The cut around the body is empty.".into()))?;
    let history = cut.history().ok_or_else(|| kernel_refused("The cut around the body has no history.".into()))?;
    if history.operands != 2 || history.faces.len() != cut.face_count() {
        return Err(kernel_refused("The cut around the body has no history.".into()));
    }
    // Face of `cut` → face of `from` it lies on, when it lies on one.
    let on_from: Vec<Option<usize>> = history
        .faces
        .iter()
        .map(|f| match (f.change, &f.origins[..]) {
            (Change::Generated, _) => None,
            (_, [FaceOrigin::Face { operand: 1, face }]) => Some(*face),
            _ => None,
        })
        .collect();
    let lumps = cut.lumps().map_err(|e| kernel_refused(format!("The CAD kernel could not part the cut: {e}")))?;
    for lump in lumps {
        let chain = lump.history().ok_or_else(|| kernel_refused("A piece of the cut has no history.".into()))?;
        if chain.faces.len() != lump.face_count() {
            return Err(kernel_refused("A piece of the cut has no history.".into()));
        }
        let mut sources = Vec::with_capacity(chain.faces.len());
        let mut inside = true;
        for f in &chain.faces {
            let wall = match &f.origins[..] {
                [FaceOrigin::Face { operand: 0, face }] => on_from.get(*face).copied().flatten(),
                _ => None,
            };
            match wall {
                Some(n) if walls.contains(&n) => sources.push(vec![format!("{id}/wall/{n}")]),
                _ => {
                    inside = false;
                    break;
                }
            }
        }
        if !inside {
            continue;
        }
        let invalid = lump.validity();
        if !invalid.is_empty() {
            return Err(kernel_refused(invalid.join("; ")));
        }
        return Ok(Solid { body: lump, sources });
    }
    Err(kernel_refused(format!("No piece of the cut around {from} lies on its void {k}.")))
}

#[cfg(test)]
mod tests {
    use super::{cut_all_out, cut_in_turn};
    use crate::faces::Solid;
    use kernel::Body;
    use kernel::api::record::Vec3;
    use solidcraft_kernel as kernel;
    use std::cell::Cell;

    fn block(low: [f64; 3], high: [f64; 3]) -> Solid {
        let at = |p: [f64; 3]| Vec3::new(p[0], p[1], p[2]);
        let body = kernel::box_solid(at(low), at(high)).expect("a box");
        let sources = (0..body.face_count()).map(|f| vec![format!("f{f}")]).collect();
        Solid { body, sources }
    }

    /// A box of 1000 and three unit cubes in it.
    fn model() -> (Solid, Vec<String>, Vec<Solid>) {
        let cubes = (1..4).map(|k| block([2. * k as f64, 1., 1.], [2. * k as f64 + 1., 2., 2.])).collect();
        (block([0.; 3], [10.; 3]), (1..4).map(|k| format!("body{k}")).collect(), cubes)
    }

    /// Finds fault with a body of less volume than `least`, and counts how often it is asked.
    fn faults(least: f64, asked: &Cell<usize>) -> impl Fn(&Body) -> Vec<String> + '_ {
        move |b| {
            asked.set(asked.get() + 1);
            if b.volume_at(1e-9).expect("a volume") < least { vec!["too small".into()] } else { Vec::new() }
        }
    }

    #[test]
    fn a_region_round_several_bodies_is_checked_once() {
        let (whole, named, cubes) = model();
        let asked = Cell::new(0);
        let made = cut_all_out(&whole, &named, &cubes, &faults(0., &asked)).unwrap_or_else(|e| panic!("{}", e.message));
        assert_eq!(asked.get(), 1);
        assert!((made.body.volume_at(1e-9).expect("a volume") - 997.).abs() < 1e-9);
        let each = cut_in_turn(&whole, &named, &cubes, &faults(0., &asked)).unwrap_or_else(|e| panic!("{}", e.message));
        assert_eq!(asked.get(), 4);
        assert_eq!(made.sources, each.sources);
    }

    #[test]
    fn a_refused_region_names_the_body_whose_cut_went_wrong() {
        let (whole, named, cubes) = model();
        // the result goes bad with the second cut, and with the last cut only
        for (least, body) in [(998.5, "body2"), (997.5, "body3")] {
            let asked = Cell::new(0);
            let Err(e) = cut_all_out(&whole, &named, &cubes, &faults(least, &asked)) else { panic!("not refused at {body}") };
            assert_eq!(e.code, "CAD_ENCLOSURE");
            let params = e.params.expect("params");
            assert_eq!((params["reason"].as_str(), &params["bodies"]), (Some("kernel"), &serde_json::json!([body])));
        }
    }

    #[test]
    fn a_cut_that_fails_is_refused_as_when_every_result_was_checked() {
        // the second body leaves nothing of the region
        let (whole, named, mut cubes) = model();
        cubes[1] = block([-1.; 3], [11.; 3]);
        let words = |r: Result<Solid, crate::document::Error>| match r {
            Err(e) => (e.code, e.message, e.params),
            Ok(_) => panic!("not refused"),
        };
        let now = words(cut_all_out(&whole, &named, &cubes, &Body::validity));
        assert_eq!(now.2.as_ref().map(|p| p["reason"].clone()), Some("empty".into()));
        assert_eq!(now, words(cut_in_turn(&whole, &named, &cubes, &Body::validity)));
    }
}
