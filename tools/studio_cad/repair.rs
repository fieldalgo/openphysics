// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! The `repair` feature (CAD document version 16 section 5.1; owner: track F): free edges sewn within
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
use std::collections::HashSet;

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
        .ok_or_else(|| Error::new("CAD_REF_UNRESOLVED", format!("{path}/body"), "Unknown body"))?
        .clone();
    let (solid, made, reply) = repaired(&target, &id, gap_mm, short_edge_mm, sliver_mm, patch_holes).map_err(|e| at(&path, e))?;
    model.replace_solid(&body, solid);
    model.record_repair(id, &body, made, reply);
    Ok(())
}

/// `target` repaired, with the sources its patches made and its reply entry; refusals without a path.
fn repaired(
    target: &Solid,
    id: &str,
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
    // The kernel's repair, its own patches off: heal, gap repair, faces rebuilt, edges sewn.
    let options = kernel::RepairOptions { gap: gap_mm, patch_holes: false, heal_first: true };
    let (sewn, report) = match kernel::repair(&target.body, &options) {
        Ok((body, report)) => (body, report),
        Err(kernel::KernelError::Repair(kernel::RepairRefusal::NothingToRepair)) => {
            let reply = json!({"id": id, "nothing": true, "method": "kernel", "repaired": null});
            return Ok((target.clone(), Vec::new(), reply));
        }
        // Nothing sewn: the free edges bound holes. Patched below when asked, else still open.
        Err(kernel::KernelError::Invalid(message)) if message.starts_with("nothing sewn") => {
            (target.body.clone(), kernel::RepairReport::default())
        }
        Err(kernel::KernelError::Repair(why @ (kernel::RepairRefusal::CheckFails(_) | kernel::RepairRefusal::GapRepairRefused { .. }))) => {
            let (failed, message) = checks(&target.body);
            let message = if message.is_empty() { why.to_string() } else { message };
            return Err(refused("invalid", message.clone(), json!({"checks": failed, "message": message})));
        }
        Err(e) => return Err(kernel_refused(e.to_string())),
    };
    // The faces of `sewn`, each the face of `target` it was (the heal's map; the rest keep their places).
    let kept: Vec<usize> = match &report.healed {
        Some(h) => h.face_source.clone(),
        None => (0..target.sources.len()).collect(),
    };
    if sewn.face_count() != kept.len() {
        return Err(kernel_refused(format!(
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
            return Err(kernel_refused(format!(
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
    if !failed.is_empty() {
        return Err(refused("invalid", message.clone(), json!({"checks": failed, "message": message})));
    }
    // A closed, valid body that encloses no volume (v16 section 5.1): unmeasurable, or at most 1e-9 of
    // the cube of its bounding-box diagonal.
    let volume = kernel::measure(&body).ok().filter(|m| m.volume.is_finite()).map(|m| {
        let (lo, hi) = (m.bbox.min, m.bbox.max);
        let diagonal = ((hi.x - lo.x).powi(2) + (hi.y - lo.y).powi(2) + (hi.z - lo.z).powi(2)).sqrt();
        (m.volume, diagonal)
    });
    if !volume.is_some_and(|(v, d)| d.is_finite() && v > 1e-9 * d.powi(3)) {
        let message = "The repaired body encloses no volume";
        let volume_mm3 = volume.map(|(v, _)| v);
        return Err(refused("invalid", message, json!({"checks": ["volume"], "message": message, "volume_mm3": volume_mm3})));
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
