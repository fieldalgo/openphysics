// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! STEP files of version 7 documents (cad_document_v7.md sections 4 and 10): the `--step-list`
//! request, which reads a whole file and lists its solids for the user to pick.
//!
//! The reader is the kernel's (SolidCore `solidcore-step` through `solidcraft_kernel`), run with
//! the settings the contract fixes: tolerance healing on, the default validation mode and rigor.
use crate::document::Error;
use crate::snap;
use serde_json::{Value, json};
use solidcraft_kernel as kernel;

/// Worker protocol of the STEP requests: 8 from CAD document version 9, section 8 (the sweep and loft
/// steps and the meshing changes of section 7). Model replies moved to 10 (stage 7c section 1.1,
/// replay.rs PROTOCOL); the STEP requests and their replies did not change.
pub const PROTOCOL: u32 = 8;
/// The most solids `--step-list` lists (section 4); a file with more is refused.
const MAX_SOLIDS: usize = 10_000;

/// The kernel settings every STEP read runs under (section 4): healing on, so the same file
/// gives the same body whatever the process set before. Validation mode and rigor stay the
/// kernel's defaults, which this worker never changes.
pub fn pin_reader() {
    kernel::set_heals_tolerance_defects(true);
}

fn refused(reason: &str, message: impl Into<String>, params: Value) -> Error {
    let mut params = params;
    params["reason"] = json!(reason);
    Error::coded("CAD_IMPORT", message).with_params(params)
}

/// The placement path of every body the reader made: (occurrence, product names), by body
/// index. `occurrence` is the child positions in the product tree from the list of roots to the
/// product holding the body (section 4); a body outside every product keeps `([], [])`.
fn placements(imp: &kernel::StepImport) -> Vec<(Vec<usize>, Vec<String>)> {
    fn walk(nodes: &[kernel::StepNode], path: &mut Vec<usize>, names: &mut Vec<String>, out: &mut [(Vec<usize>, Vec<String>)]) {
        for (i, node) in nodes.iter().enumerate() {
            path.push(i);
            names.push(node.name.clone());
            for &b in &node.bodies {
                if let Some(slot) = out.get_mut(b) {
                    *slot = (path.clone(), names.clone());
                }
            }
            walk(&node.children, path, names, out);
            path.pop();
            names.pop();
        }
    }
    let mut out = vec![(Vec::new(), Vec::new()); imp.bodies.len()];
    walk(&imp.tree, &mut Vec::new(), &mut Vec::new(), &mut out);
    // A solid outside every product (the reader hangs it under a root of its own making, and
    // gives the body no product path) has the empty occurrence.
    for (slot, b) in out.iter_mut().zip(&imp.bodies) {
        if b.path.is_empty() {
            *slot = (Vec::new(), Vec::new());
        }
    }
    out
}

/// `--step-list`: input `{"protocol": 8, "text"}`; reply the file's schema, originating system,
/// the reader's warnings and its solids in reader order, or a `CAD_IMPORT` refusal (`read`,
/// `empty`).
pub fn list(raw: &[u8]) -> Result<Value, Error> {
    let input: Value = serde_json::from_slice(raw).map_err(|e| Error::new("CAD_SCHEMA", "", format!("Invalid STEP list request: {e}")))?;
    let object = input.as_object().ok_or_else(|| Error::new("CAD_SCHEMA", "", "A STEP list request is an object"))?;
    if let Some(key) = object.keys().find(|k| !matches!(k.as_str(), "protocol" | "text")) {
        return Err(Error::new("CAD_SCHEMA", format!("/{key}"), "Unknown key in a STEP list request"));
    }
    if object.get("protocol") != Some(&json!(PROTOCOL)) {
        return Err(Error::new("CAD_WORKER", "/protocol", format!("A STEP list request takes protocol {PROTOCOL}")));
    }
    let text = object.get("text").and_then(Value::as_str).ok_or_else(|| Error::new("CAD_SCHEMA", "/text", "A STEP list request needs its text"))?;
    let imp = read_for_list(text)?;
    Ok(list_reply(&imp, PROTOCOL))
}

/// The reader's import of `text` for a listing: refused when the reader cannot read it (`read`),
/// when it holds no solid (`empty`) or more than can be listed (`read`); the slot of each solid kept
/// in the import cache, for the replays that import one of them (section 4).
pub fn read_for_list(text: &str) -> Result<kernel::StepImport, Error> {
    pin_reader();
    let imp = kernel::step_import(text).map_err(|e| {
        let message = e.to_string();
        // The pinned reader refuses a file that holds no body with this sentence rather than
        // returning an empty list (cad_document_v7.md section 13): that is `empty`, not `read`.
        if message.contains("STEP import: no bodies") {
            refused("empty", "The STEP file has no solid", json!({}))
        } else {
            refused("read", message.clone(), json!({"message": message}))
        }
    })?;
    if imp.bodies.is_empty() {
        return Err(refused("empty", "The STEP file has no solid", json!({})));
    }
    if imp.bodies.len() > MAX_SOLIDS {
        let message = format!("The STEP file has {} solids, more than the {MAX_SOLIDS} that can be listed", imp.bodies.len());
        return Err(refused("read", message.clone(), json!({"message": message})));
    }
    // The slot of each solid, for the replays that import one of them (section 4's cache).
    if let Some(dir) = cache() {
        keep_slots(&dir, &sha256_hex(text.as_bytes()), &imp);
    }
    Ok(imp)
}

/// The `--step-list` reply for a file the reader read: its schema, originating system, warnings and
/// solids in reader order. Kept apart from the request so that the listing's shape changes in one
/// place (track B's import report).
pub fn list_reply(imp: &kernel::StepImport, protocol: u32) -> Value {
    // The import report once SMLib's check of the parts has ended (a whole read waits for it).
    let report = imp.report.settled().unwrap_or_else(|| imp.report.clone());
    let places = placements(imp);
    let solids: Vec<Value> = imp
        .bodies
        .iter()
        .zip(places)
        .map(|(b, (occurrence, names))| {
            // The placed solid's measures: exact volume and area, and the exact axis-aligned box of
            // its faces, edges and vertices (SMLib's tight box); none for a body the kernel cannot
            // measure.
            let measure = kernel::measure(&b.body).ok();
            // The faces' own colours, each by its STEP face (the reference's last part), in face order.
            let face_colors: Vec<Value> = b
                .body
                .paint()
                .map(|p| p.faces.iter().filter_map(|f| {
                    let face = *b.face_origin.get(f.face)?;
                    Some(json!({"face": face, "color": rgb(f.color), "opacity": short(f.opacity)}))
                }).collect())
                .unwrap_or_default();
            // cad_document_v16.md section 4.5: the kernel's check fails the part (its import report's
            // needs_repair for the solid's item), so its measures are not to be trusted, closed or not.
            let measure_reliable = !report.issues.iter()
                .any(|i| i.kind == kernel::IssueKind::NeedsRepair && i.item == Some(b.source_item));
            json!({"item": b.source_item, "occurrence": occurrence, "names": names, "name": b.name,
                   "closed": b.closed, "faces": b.body.face_count(), "file_faces": b.file_faces,
                   "measure": measure, "validation": Value::Null,
                   "color": b.color.map(rgb), "layer": b.layer, "hidden": b.hidden, "instance": b.instance,
                   "face_colors": face_colors, "measure_reliable": measure_reliable})
        })
        .collect();
    json!({"ok": true, "protocol": protocol, "kernel_commit": env!("SOLIDCRAFT_REVISION"),
           "schema": imp.schema, "system": imp.system, "warnings": warnings_reply(imp),
           "issues": issues_reply(&report), "solids": solids})
}

/// A colour component as the shortest decimal that reads back as the same `f32` (0.8, not 0.800000011920929).
fn short(c: f32) -> f64 {
    format!("{c}").parse().unwrap_or(c as f64)
}

fn rgb(c: [f32; 3]) -> [f64; 3] {
    c.map(short)
}

/// One structured warning (cad_document_v16.md section 4.5): `{"code", "item", "part", "paths",
/// "values", "message"}`. The IGES listing makes its own notes with it.
pub fn issue(code: &str, item: Option<u64>, part: Option<&str>, paths: &[Vec<String>], values: Value, message: &str) -> Value {
    json!({"code": code, "item": item, "part": part.filter(|p| !p.is_empty()), "paths": paths, "values": values,
           "message": message})
}

/// The reader's warnings as cad_document_v16.md section 4.5 gives them, one per issue of the kernel's
/// import report, in its order, `code` the issue's kind. The listing keeps version 7's `warnings` strings
/// beside them until Studio reads these (protocol 11 makes them `warnings`).
pub fn issues_reply(report: &kernel::ImportReport) -> Vec<Value> {
    report
        .issues
        .iter()
        .map(|i| {
            let code = serde_json::to_value(i.kind).ok().and_then(|c| c.as_str().map(String::from)).unwrap_or_default();
            let mut values = json!({"times": i.times});
            if matches!(i.kind, kernel::IssueKind::FaceLeftOut | kernel::IssueKind::FacesNotShown) {
                values["faces"] = json!(i.faces);
            }
            issue(&code, i.item, Some(&i.part), &i.paths, values, &i.detail)
        })
        .collect()
}

/// The listing's warnings: the reader's, as its text.
pub fn warnings_reply(imp: &kernel::StepImport) -> Vec<Value> {
    imp.warnings.iter().map(|w| json!(w)).collect()
}

/// The lowercase hexadecimal SHA-256 of `bytes`.
pub fn sha256_hex(bytes: &[u8]) -> String {
    use sha2::{Digest, Sha256};
    Sha256::digest(bytes).iter().map(|b| format!("{b:02x}")).collect()
}

/// `--step-export` (section 9): the replayed bodies as one AP242 file in millimetres, one product
/// holding one `MANIFOLD_SOLID_BREP` per body named by its body ID, each face named by its
/// reference when it has one, no time stamp, so the same model gives the same bytes. A body the
/// writer refuses is named (`CAD_EXPORT`, `params.body`).
pub fn export(name: &str, bodies: &[(&str, &kernel::Body, Vec<Option<String>>)]) -> Result<Value, Error> {
    if bodies.is_empty() {
        return Err(Error::coded("CAD_EXPORT", "The CAD model has no body to export").with_params(json!({"reason": "empty"})));
    }
    let header = kernel::StepHeader {
        file_name: format!("{name}.step"),
        time_stamp: String::new(),
        author: String::new(),
        organization: String::new(),
        description: String::new(),
    };
    let write = |set: &[(&str, &kernel::Body, Vec<Option<String>>)]| {
        let parts: Vec<kernel::ExportBody> = set.iter().map(|(id, body, _)| kernel::ExportBody { name: id.to_string(), body, color: None }).collect();
        kernel::step_export_bodies_with_face_names(&parts, &header, |b, f| {
            set.get(b).and_then(|(_, _, refs)| refs.get(f).cloned().flatten()).unwrap_or_default()
        })
    };
    let written = match write(bodies) {
        Ok(written) => written,
        Err(e) => {
            // Which body the writer refuses: the first that it refuses on its own.
            let body = bodies.iter().find(|one| write(std::slice::from_ref(*one)).is_err()).map(|(id, _, _)| id.to_string());
            return Err(Error::coded("CAD_EXPORT", format!("The STEP writer refused the model: {e}"))
                .with_params(json!({"reason": "kernel", "body": body, "message": e.to_string()})));
        }
    };
    let text = written.text;
    Ok(json!({"ok": true, "protocol": PROTOCOL, "kernel_commit": env!("SOLIDCRAFT_REVISION"),
              "sha256": sha256_hex(text.as_bytes()), "bytes": text.len(), "text": text}))
}

// ---- The import step (section 4) -------------------------------------------------------------

/// The cache directory of imported bodies, which the server chooses (section 4); none: no cache.
const CACHE_ENV: &str = "OPENPHYSICS_CAD_STEP_CACHE";

/// The kernel's import store in the cache directory: entries keyed by the kernel (the SHA-256 of
/// the text, the selection, the heal preference, check mode and rigor) under this worker's
/// identity, so another kernel or protocol finds nothing. A failed write is a read next time.
struct DirStore {
    dir: std::path::PathBuf,
    identity: String,
}
impl kernel::ImportStore for DirStore {
    fn identity(&self) -> &str {
        &self.identity
    }
    fn read(&self, key: &str) -> Option<Vec<u8>> {
        std::fs::read(self.dir.join(key)).ok()
    }
    fn write(&self, key: &str, bytes: &[u8]) {
        // Written whole or not at all: another worker may read the entry meanwhile.
        let tmp = self.dir.join(format!("{key}.{}.tmp", std::process::id()));
        if std::fs::write(&tmp, bytes).is_ok() {
            let _ = std::fs::rename(&tmp, self.dir.join(key));
        }
    }
}

/// The cache directory, with the kernel's store installed in it; `None` without one.
fn cache() -> Option<std::path::PathBuf> {
    let dir = std::path::PathBuf::from(std::env::var_os(CACHE_ENV)?);
    if !dir.is_dir() {
        return None;
    }
    let identity = format!("openphysics-cad-worker {} protocol {PROTOCOL}", env!("SOLIDCRAFT_REVISION"));
    kernel::set_import_store(Some(std::sync::Arc::new(DirStore { dir: dir.clone(), identity })));
    Some(dir)
}

/// The reader's body slot of each solid, in its walk order: every solid of every product, read or
/// not (a solid the reader could not read keeps its slot), depth first through the product tree.
/// `(item, occurrence, slot)` for the solids read.
fn slots(imp: &kernel::StepImport) -> Vec<(u64, Vec<usize>, usize)> {
    fn walk(nodes: &[kernel::StepNode], path: &mut Vec<usize>, next: &mut usize, out: &mut Vec<(usize, Vec<usize>, usize)>) {
        for (i, node) in nodes.iter().enumerate() {
            path.push(i);
            let total = node.bodies.len() + node.left_out.len();
            let mut bodies = node.bodies.iter();
            for at in 0..total {
                if node.left_out.iter().any(|l| l.at == at) {
                    *next += 1;
                } else if let Some(&b) = bodies.next() {
                    out.push((b, path.clone(), *next));
                    *next += 1;
                }
            }
            walk(&node.children, path, next, out);
            path.pop();
        }
    }
    let mut found = Vec::new();
    walk(&imp.tree, &mut Vec::new(), &mut 0, &mut found);
    let places = placements(imp);
    found
        .into_iter()
        .filter_map(|(b, _, slot)| imp.bodies.get(b).map(|body| (body.source_item, places[b].0.clone(), slot)))
        .collect()
}

/// The slot index's file name: the text's SHA-256 under this worker's kernel and protocol, so an
/// index another reader wrote is never used (two placements of one part share an item, so a stale
/// slot would not be caught by the item alone).
fn slots_name(sha: &str) -> String {
    format!("{sha}.{}.p{PROTOCOL}.slots.json", &env!("SOLIDCRAFT_REVISION")[..12])
}

/// Keep the slot index of a whole read in the cache, beside the kernel's entries.
fn keep_slots(dir: &std::path::Path, sha: &str, imp: &kernel::StepImport) {
    let rows: Vec<Value> = slots(imp).into_iter().map(|(item, occurrence, slot)| json!([item, occurrence, slot])).collect();
    let path = dir.join(slots_name(sha));
    let tmp = dir.join(format!("{sha}.slots.{}.tmp", std::process::id()));
    if std::fs::write(&tmp, Value::from(rows).to_string()).is_ok() {
        let _ = std::fs::rename(&tmp, path);
    }
}

/// The slot of `(item, occurrence)` from the cache's slot index, if it holds the file.
fn cached_slot(dir: &std::path::Path, sha: &str, item: u64, occurrence: &[usize]) -> Option<usize> {
    let rows: Value = serde_json::from_slice(&std::fs::read(dir.join(slots_name(sha))).ok()?).ok()?;
    rows.as_array()?.iter().find_map(|row| {
        let same = row.get(0)?.as_u64()? == item
            && row.get(1)?.as_array()?.iter().map(Value::as_u64).collect::<Option<Vec<u64>>>()?
                == occurrence.iter().map(|&p| p as u64).collect::<Vec<u64>>();
        if same { row.get(2)?.as_u64().map(|s| s as usize) } else { None }
    })
}

/// A body of an import once the reader's check of its parts has ended, with the part it healed
/// in place of the part as read: the same body whether the read was fresh or came from the cache.
fn settled(imp: &kernel::StepImport, index: usize) -> (kernel::Body, Vec<u64>) {
    let read = &imp.bodies[index];
    match imp.report.checks.wait_heals().and_then(|heals| heals.body(index).map(|h| (h.body.clone(), h.face_origin.clone()))) {
        Some(healed) => healed,
        None => (read.body.clone(), read.face_origin.clone()),
    }
}

/// One imported solid: the placed body, the STEP face of each of its faces, and what repair did.
pub struct Imported {
    pub body: kernel::Body,
    pub face_origin: Vec<u64>,
    pub repaired: Value,
}

/// The solid `item` at `occurrence` of `text` (section 4): read alone when the cache's slot index
/// knows its slot (checked against the item and the product names), else from a whole read; then
/// closed, valid, or repaired once with the fixed options. Refusals are `CAD_IMPORT` with the
/// section 4 reasons, without a path (the caller adds `/commands/<i>`).
pub fn import(text: &str, item: u64, occurrence: &[usize]) -> Result<Imported, Error> {
    pin_reader();
    let sha = sha256_hex(text.as_bytes());
    let dir = cache();
    let read_error = |e: kernel::KernelError| {
        let message = e.to_string();
        if message.contains("STEP import: no bodies") {
            refused("empty", "The STEP file has no solid", json!({}))
        } else {
            refused("read", message.clone(), json!({"message": message}))
        }
    };
    let mut chosen: Option<(std::sync::Arc<kernel::StepImport>, usize)> = None;
    if let Some(slot) = dir.as_deref().and_then(|d| cached_slot(d, &sha, item, occurrence)) {
        if let Ok(one) = kernel::step_import_selection_shared(text, Some(slot)) {
            let names = placements(&one).into_iter().next().map(|(_, names)| names);
            if one.bodies.len() == 1 && one.bodies[0].source_item == item && names.is_some() {
                chosen = Some((one, 0));
            }
        }
    }
    let (imp, index) = match chosen {
        Some(found) => found,
        None => {
            let whole = kernel::step_import_selection_shared(text, None).map_err(read_error)?;
            if whole.bodies.is_empty() {
                return Err(refused("empty", "The STEP file has no solid", json!({})));
            }
            if let Some(d) = dir.as_deref() {
                keep_slots(d, &sha, &whole);
            }
            let index = placements(&whole)
                .iter()
                .zip(&whole.bodies)
                .position(|((path, _), b)| b.source_item == item && path.as_slice() == occurrence)
                .ok_or_else(|| refused("item", "No solid of the STEP file has this item and occurrence", json!({"item": item, "occurrence": occurrence})))?;
            (whole, index)
        }
    };
    let read = &imp.bodies[index];
    let (body, face_origin) = settled(&imp, index);
    if !read.closed {
        let message = read.refused.clone().unwrap_or_else(|| "The solid read is not closed".into());
        return Err(refused("open", message.clone(), json!({"faces": body.face_count(), "file_faces": read.file_faces, "message": message})));
    }
    let checks = |b: &kernel::Body| -> (Vec<&'static str>, String) {
        let v = kernel::validity(b);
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
    };
    let (failed, message) = checks(&body);
    if failed.is_empty() {
        return Ok(Imported { body, face_origin, repaired: Value::Null });
    }
    // Vertex gaps within the repair's gap closed first (section 4): a vertex moved to where its
    // edges' curves meet. A valid result is accepted with what was moved.
    const GAP_MM: f64 = 1e-3;
    let invalid = |failed: Vec<&str>, message: String| refused("invalid", message.clone(), json!({"checks": failed, "message": message}));
    let snapped = snap::snap_vertices(&body, GAP_MM);
    let moved = snapped.as_ref().map_or(0, |s| s.moved);
    let snap_gap = snapped.as_ref().map(|s| s.largest);
    let body = match snapped {
        Some(s) => {
            let (still, _) = checks(&s.body);
            if still.is_empty() && s.body.face_count() == face_origin.len() {
                let repaired = json!({
                    "rebuilt": 0, "refused": 0, "sewn": 0, "healed": false,
                    "moved_vertices": s.moved, "grown_vertices": 0, "grown_edges": 0,
                    "largest_gap_mm": s.largest,
                });
                return Ok(Imported { body: s.body, face_origin, repaired });
            }
            if s.body.face_count() == face_origin.len() { s.body } else { body }
        }
        None => body,
    };
    // Repair once with the fixed options (section 4); a valid result is accepted.
    let options = kernel::RepairOptions { gap: GAP_MM, patch_holes: false, heal_first: true };
    let (repaired_body, report) = kernel::repair(&body, &options).map_err(|_| invalid(failed.clone(), message.clone()))?;
    let (still, after) = checks(&repaired_body);
    if !still.is_empty() {
        return Err(invalid(still, after));
    }
    // Repair keeps the faces of the body it repairs, in order, unless it rebuilt them; the STEP
    // face of each face follows when the count is kept.
    if repaired_body.face_count() != face_origin.len() {
        return Err(invalid(failed, "Repair changed the faces of the solid, so its face references would not hold".into()));
    }
    let repaired = json!({
        "rebuilt": report.rebuilt.len(), "refused": report.refused.len(), "sewn": report.sewn.len(),
        "healed": report.healed.is_some(),
        "moved_vertices": moved + report.gap_repaired.as_ref().map_or(0, |g| g.moved_vertices),
        "grown_vertices": report.gap_repaired.as_ref().map_or(0, |g| g.grown_vertices),
        "grown_edges": report.gap_repaired.as_ref().map_or(0, |g| g.grown_edges),
        "largest_gap_mm": match (snap_gap, report.gap_repaired.as_ref().map(|g| g.largest_gap)) {
            (Some(a), Some(b)) => Some(a.max(b)),
            (a, b) => a.or(b),
        },
    });
    Ok(Imported { body: repaired_body, face_origin, repaired })
}
