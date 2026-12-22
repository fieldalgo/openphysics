// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! The `repair` feature (contract version 16 section 5.1): a body sewn across gaps up to `gap_mm`,
//! its tolerance-scale defects healed, and, with `patch_holes`, the loops of free edges no pair
//! explains closed by new faces, by the pinned kernel's `repair`.
//!
//! The kernel's repair heals the body's tolerance-scale defects first (edges shorter than their
//! tolerance squeezed into a vertex, slivers between coincident edges removed), at the scale of the
//! tolerances the body already states; so `short_edge_mm` and `sliver_mm` are accepted only up to
//! the body's tolerance (`CAD_REPAIR` `unsupported` above it, the user's decision on Q3), and the
//! heal always runs. Faces keep their sources: the heal's own map follows a removed sliver, a face
//! rebuilt or sewn keeps its place, and a patch, a new face, is `<repair>/patch/<k>` (k from 1, in
//! the order the kernel reports the holes). A body that needs nothing is kept with
//! `"nothing": true`.
use crate::document::Error;
use crate::faces::Solid;
use crate::step;
use serde_json::{Value, json};
use solidcraft_kernel as kernel;

/// The widest gap a repair sews, mm (section 5.1).
pub const MAX_GAP_MM: f64 = 1.0;

/// SMLib's check tests that bound an item's tolerance by the body's (face #5 and #6, edge #59,
/// vertex #82). A sewn edge carries its gap as its tolerance, so these fail on sewn items whenever
/// the gap is wider than the body's tolerance. Whether a repair's result is excused them is the
/// contract's (section 5.1); until it says so, none is.
const EXCUSED_TESTS: &[u32] = &[];

/// What a `repair` command asks for (section 5.1).
#[derive(Clone, Debug)]
pub struct Args {
    pub gap_mm: f64,
    pub short_edge_mm: Option<f64>,
    pub sliver_mm: Option<f64>,
    pub patch_holes: bool,
}

/// A repaired body and the reply's record of what was done.
pub struct Repaired {
    pub solid: Solid,
    pub reply: Value,
}

fn refused(reason: &str, message: impl Into<String>, params: Value) -> Error {
    let mut params = params;
    params["reason"] = json!(reason);
    Error::coded("CAD_REPAIR", message).with_params(params)
}

/// The failing tests of SMLib's check message (`SmBrep::Test #59 ...`), by number; lines that name
/// no test are left out.
fn failed_tests(message: &str) -> Vec<u32> {
    message
        .lines()
        .filter_map(|l| l.split("Test #").nth(1))
        .filter_map(|rest| rest.split(|c: char| !c.is_ascii_digit()).next()?.parse().ok())
        .collect()
}

/// The validity checks of section 5.1's `invalid`: the record's and SMLib's, the tests in
/// `EXCUSED_TESTS` excused when they are all SMLib fails. Empty when the body passes.
fn checks(body: &kernel::Body) -> (Vec<&'static str>, String) {
    let v = kernel::validity(body);
    let mut names = Vec::new();
    let mut message = Vec::new();
    if let Err(e) = &v.record {
        names.push(if e.starts_with("geometry") { "geometry" } else { "structure" });
        message.push(e.clone());
    }
    if let Some(kernel::SmlibCheck::Invalid(e)) = &v.smlib {
        let tests = failed_tests(e);
        let excused = !tests.is_empty() && tests.iter().all(|t| EXCUSED_TESTS.contains(t));
        if !excused {
            names.push("smlib");
            message.push(e.clone());
        }
    }
    (names, message.join("; "))
}

/// `target` repaired as `args` asks (section 5.1), its faces' sources followed; `id` is the
/// command's id. Refusals are `CAD_REPAIR` with the section's reasons, in its order, or
/// `CAD_RANGE`; the caller adds the command's path.
pub fn repair(target: &Solid, id: &str, args: &Args) -> Result<Repaired, Error> {
    if !(args.gap_mm.is_finite() && args.gap_mm > 0.0 && args.gap_mm <= MAX_GAP_MM) {
        return Err(Error::coded("CAD_RANGE", format!("A repair's gap_mm must be more than 0 and at most {MAX_GAP_MM} mm")));
    }
    let tolerance = target.body.tolerance();
    for (key, value) in [("short_edge_mm", args.short_edge_mm), ("sliver_mm", args.sliver_mm)] {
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
    let options = kernel::RepairOptions { gap: args.gap_mm, patch_holes: args.patch_holes, heal_first: true };
    let (body, report) = match kernel::repair(&target.body, &options) {
        Ok(done) => done,
        Err(kernel::KernelError::Repair(kernel::RepairRefusal::NothingToRepair)) => {
            return Ok(Repaired { solid: target.clone(), reply: json!({"nothing": true, "repaired": Value::Null}) });
        }
        // Free edges that bound holes, with patch_holes off (or every patch failed): still open.
        Err(kernel::KernelError::Invalid(message)) if message.starts_with("nothing sewn") => {
            let mut params = step::open_measures(&target.body);
            params["message"] = json!(message);
            return Err(refused("open", "The body is still open after the repair", params));
        }
        // The check fails the body for what the repair does not fix.
        Err(kernel::KernelError::Repair(why @ (kernel::RepairRefusal::CheckFails(_) | kernel::RepairRefusal::GapRepairRefused { .. }))) => {
            let (failed, message) = checks(&target.body);
            let message = if message.is_empty() { why.to_string() } else { message };
            return Err(refused("invalid", message.clone(), json!({"checks": failed, "message": message})));
        }
        Err(e) => {
            return Err(refused("kernel", e.to_string(), json!({"message": e.to_string(), "faces": [], "edges": []})));
        }
    };
    if !report.closed {
        let mut params = step::open_measures(&body);
        params["message"] = json!("The body is still open after the repair");
        return Err(refused("open", "The body is still open after the repair", params));
    }
    let (failed, message) = checks(&body);
    if !failed.is_empty() {
        return Err(refused("invalid", message.clone(), json!({"checks": failed, "message": message})));
    }
    // Sources: the heal's map (a removed sliver's face drops out), then the faces in their places,
    // then one new face per patch.
    let healed: Vec<usize> = match &report.healed {
        Some(h) => h.face_source.clone(),
        None => (0..target.sources.len()).collect(),
    };
    let patches: Vec<usize> = report.holes.iter().enumerate().filter(|(_, h)| h.patched).map(|(k, _)| k + 1).collect();
    if body.face_count() != healed.len() + patches.len() {
        let message = format!(
            "The repair gave {} faces where {} were followed ({} kept, {} patched), so their sources would not hold",
            body.face_count(),
            healed.len() + patches.len(),
            healed.len(),
            patches.len()
        );
        return Err(refused("kernel", message.clone(), json!({"message": message, "faces": [], "edges": []})));
    }
    let mut sources: Vec<Vec<String>> = healed.iter().map(|&f| target.sources.get(f).cloned().unwrap_or_default()).collect();
    sources.extend(patches.iter().map(|k| vec![format!("{id}/patch/{k}")]));
    let gaps = report.gap_repaired.as_ref();
    let heal = report.healed.as_ref();
    let reply = json!({
        "nothing": false,
        "repaired": {
            "rebuilt": report.rebuilt.len(),
            "refused": report.refused.len(),
            "sewn": report.sewn.len(),
            "healed": heal.is_some(),
            "moved_vertices": gaps.map_or(0, |g| g.moved_vertices),
            "grown_vertices": gaps.map_or(0, |g| g.grown_vertices),
            "grown_edges": gaps.map_or(0, |g| g.grown_edges),
            "largest_gap_mm": report.sewn.iter().map(|s| s.gap).chain(gaps.map(|g| g.largest_gap)).fold(None, |m: Option<f64>, g| Some(m.map_or(g, |m| m.max(g)))),
            "patched": patches.len(),
            "collapsed_edges": heal.map_or(0, |h| h.squeezed_edges),
            "removed_slivers": heal.map_or(0, |h| h.collapsed_faces),
        },
    });
    Ok(Repaired { solid: Solid { body, sources }, reply })
}
