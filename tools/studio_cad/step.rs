// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! STEP files of version 7 documents (cad_document_v7.md sections 4 and 10): the `--step-list`
//! request, which reads a whole file and lists its solids for the user to pick.
//!
//! The reader is the kernel's (SolidCore `solidcore-step` through `solidcraft_kernel`), run with
//! the settings the contract fixes: tolerance healing on, the default validation mode and rigor.
use crate::document::Error;
use serde_json::{Value, json};
use solidcraft_kernel as kernel;

/// Worker protocol of the STEP requests (and, from version 7, of every reply).
pub const PROTOCOL: u32 = 6;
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

/// `--step-list`: input `{"protocol": 6, "text"}`; reply the file's schema, originating system,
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
    let places = placements(&imp);
    let solids: Vec<Value> = imp
        .bodies
        .iter()
        .zip(places)
        .map(|(b, (occurrence, names))| {
            // The placed solid's measures: exact volume and area, and the exact axis-aligned box of
            // its faces, edges and vertices (SMLib's tight box); none for a body the kernel cannot
            // measure.
            let measure = kernel::measure(&b.body).ok();
            json!({"item": b.source_item, "occurrence": occurrence, "names": names, "name": b.name,
                   "closed": b.closed, "faces": b.body.face_count(), "file_faces": b.file_faces,
                   "measure": measure, "validation": Value::Null})
        })
        .collect();
    Ok(json!({"ok": true, "protocol": PROTOCOL, "kernel_commit": env!("SOLIDCRAFT_REVISION"),
              "schema": imp.schema, "system": imp.system, "warnings": imp.warnings, "solids": solids}))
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
