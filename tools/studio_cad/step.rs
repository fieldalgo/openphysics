// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! STEP files of version 7 documents (cad_document_v7.md sections 4 and 10): the `--step-list`
//! request, which reads a whole file and lists its solids for the user to pick.
//!
//! The reader is the kernel's (SolidCore `solidcore-step` through `solidcraft_kernel`), run with
//! the settings the contract fixes: tolerance healing on, the default validation mode and rigor.
use crate::document::{Command, Error};
use crate::analytic;
use crate::snap;
use crate::units;
use std::collections::{HashMap, HashSet};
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

/// The most faces a `nonmanifold` refusal names (v16 section 4.4).
pub const MAX_NONMANIFOLD_FACES: usize = 20;

/// The refusal of a file from which the reader made no solid (v16 section 4.4): `nonmanifold` when
/// edges are each used by three or more faces (a solid and a face beside it that shares its edges came
/// in as one face set), with their count and the faces using them (at most 20, increasing); else
/// version 7's `empty`.
pub fn no_solid(text: &str) -> Error {
    match edges_over_two(text) {
        Some((n, mut faces)) => {
            faces.truncate(MAX_NONMANIFOLD_FACES);
            nonmanifold(n, &faces)
        }
        None => refused("empty", "The STEP file has no solid", json!({})),
    }
}

/// The `nonmanifold` refusal for `n` edges used by three or more faces, naming `faces`.
pub fn nonmanifold(n: usize, faces: &[u64]) -> Error {
    let message = format!(
        "The file has no solid: {n} edge{} used by three or more faces, so a solid and a face sharing its edges could not be told apart",
        if n == 1 { " is" } else { "s are" }
    );
    refused("nonmanifold", message, json!({"edges_over_two": n, "faces": faces}))
}

/// The edges of a STEP text each used by three or more faces: their number and the faces (face
/// entity numbers, `ADVANCED_FACE` or `FACE_SURFACE`) that use them, increasing; `None` when no
/// edge is.
pub fn edges_over_two(text: &str) -> Option<(usize, Vec<u64>)> {
    let entities: HashMap<u64, &str> = text
        .lines()
        .filter_map(|l| {
            let l = l.trim().strip_prefix('#')?;
            let (n, rest) = l.split_once('=')?;
            Some((n.trim().parse().ok()?, rest.trim()))
        })
        .collect();
    let refs = |t: &str| -> Vec<u64> {
        let b = t.as_bytes();
        let mut out = Vec::new();
        let mut i = 0;
        while i < b.len() {
            if b[i] == b'#' {
                let j = (i + 1..b.len()).find(|&j| !b[j].is_ascii_digit()).unwrap_or(b.len());
                if let Ok(n) = t[i + 1..j].parse() {
                    out.push(n);
                }
                i = j;
            } else {
                i += 1;
            }
        }
        out
    };
    let is = |id: u64, kind: &str| entities.get(&id).is_some_and(|t| t.starts_with(kind) && t[kind.len()..].trim_start().starts_with('('));
    let mut uses: HashMap<u64, Vec<u64>> = HashMap::new();
    for (&face, t) in &entities {
        if !(t.starts_with("ADVANCED_FACE") || t.starts_with("FACE_SURFACE")) || !(is(face, "ADVANCED_FACE") || is(face, "FACE_SURFACE")) {
            continue;
        }
        for bound in refs(t).into_iter().filter(|&b| is(b, "FACE_BOUND") || is(b, "FACE_OUTER_BOUND")) {
            let Some(loop_) = entities.get(&bound).and_then(|b| refs(b).into_iter().find(|&l| is(l, "EDGE_LOOP"))) else { continue };
            for oe in entities.get(&loop_).map(|l| refs(l)).unwrap_or_default().into_iter().filter(|&o| is(o, "ORIENTED_EDGE")) {
                if let Some(edge) = entities.get(&oe).and_then(|o| refs(o).into_iter().find(|&e| is(e, "EDGE_CURVE"))) {
                    uses.entry(edge).or_default().push(face);
                }
            }
        }
    }
    let over: Vec<&Vec<u64>> = uses.values().filter(|f| f.len() >= 3).collect();
    if over.is_empty() {
        return None;
    }
    let mut faces: Vec<u64> = over.iter().flat_map(|f| f.iter().copied()).collect();
    faces.sort_unstable();
    faces.dedup();
    Some((over.len(), faces))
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
    listing_started(text.len());
    let mut reply = listing(text)?;
    // the length unit the file states for each solid (v16 section 4.6), which the kernel does not keep
    if let Some(file) = units::Units::read(text) {
        units::into_listing(&mut reply, &file)?;
    }
    Ok(reply)
}

/// The listing of a STEP text, its revolved lines read as what they are (analytic.rs).
pub fn listing(text: &str) -> Result<Value, Error> {
    analytic::listing(text, |t| {
        let (imp, measures, judged) = read_for_list(t)?;
        Ok(list_reply(&imp, measures, judged, PROTOCOL, t))
    })
}

/// The reader's import of `text` for a listing, with the measure of each body and what each closed solid
/// would be handed to a `repair` with or accepted as read (v16 sections 4.4 and 4.9, [`judge`]): refused when the reader cannot
/// read it (`read`), when it holds no solid (`empty`) or more than can be listed (`read`); the slot of each
/// solid kept in the import cache, for the replays that import one of them (section 4).
pub fn read_for_list(text: &str) -> Result<(kernel::StepImport, Vec<Option<kernel::BodyMeasure>>, Vec<Judged>), Error> {
    pin_reader();
    let dir = cache();
    let sha = sha256_hex(text.as_bytes());
    let refusal = |e: kernel::KernelError| {
        let message = e.to_string();
        // The pinned reader refuses a file that holds no body with this sentence rather than
        // returning an empty list (cad_document_v7.md section 13): that is `empty`, not `read`.
        if message.contains("STEP import: no bodies") {
            no_solid(text)
        } else {
            refused("read", message.clone(), json!({"message": message}))
        }
    };
    // The listing reads as a replay does, with a cache through the kernel's import store, so that the
    // replay of a solid the user picks next finds the read and its check done.
    let read = read_whole(text, &sha, dir.as_deref()).map_err(refusal)?;
    if read.bodies.is_empty() {
        return Err(no_solid(text));
    }
    if read.bodies.len() > MAX_SOLIDS {
        let message = format!("The STEP file has {} solids, more than the {MAX_SOLIDS} that can be listed", read.bodies.len());
        return Err(refused("read", message.clone(), json!({"message": message})));
    }
    let (imp, measures, judged) = checked_and_measured(&read, dir.as_deref().map(|d| (d, sha.as_str())), text).map_err(refusal)?;
    // The slot of each solid, for the replays that import one of them (section 4's cache).
    if let Some(dir) = dir {
        keep_slots(&dir, &sha, &imp);
    }
    Ok((imp, measures, judged))
}

/// [`checked`] with the kernel's measure of each body, `None` for one it cannot measure, and the hand-over of
/// each (v16 section 4.4, [`hand_over`]): the bodies are measured at once, but only when the reader's check of
/// its parts has ended and every hand-over is judged. Measuring a body changes the form of it that the kernel
/// keeps, and the check of a body measured first can name other failed tests, so that a solid a replay hands
/// over would not be listed as such.
/// With the import cache (its directory and the text's SHA-256), the judgments come from it when an earlier
/// listing of the text judged them ([`judged_once`]).
fn checked_and_measured(
    read: &kernel::StepImport,
    kept: Option<(&std::path::Path, &str)>,
    text: &str,
) -> Result<(kernel::StepImport, Vec<Option<kernel::BodyMeasure>>, Vec<Judged>), kernel::KernelError> {
    let imp = checked(read)?;
    let judged = judged_once(&imp, kept, &listing_has_time);
    if let Some((dir, _)) = kept {
        keep_accepted(dir, text, &imp, &judged);
    }
    let measures = crate::plc::each_at_once(imp.bodies.len(), |k| kernel::measure(&imp.bodies[k].body).ok());
    Ok((imp, measures, judged))
}

/// Whether the import report says the kernel's check fails solid `b` (its needs_repair issue for the solid's
/// item; cad_document_v16.md section 4.5).
fn needs_repair(report: &kernel::ImportReport, b: &kernel::ImportedBody) -> bool {
    report.issues.iter().any(|i| i.kind == kernel::IssueKind::NeedsRepair && i.item == Some(b.source_item))
}

/// What the listing says of a closed solid the import cannot make valid ([`judge`]).
#[derive(Default)]
pub struct Judged {
    /// What it is handed to a `repair` with (v16 section 4.4): the failing tests' names and the largest gap
    /// the kernel certifies.
    hand_over: Option<(Vec<String>, f64)>,
    /// v16 section 4.9's `acceptable`, `null` for a solid an import may not accept as read.
    acceptable: Value,
    /// A solid the listing had no time to judge (v16 sections 4.4 and 4.9): it gives `"judged": false`.
    out_of_time: bool,
    /// v16 section 4.11: the `read_fix` list of the fixes the import makes of the solid by itself; null where it makes
    /// none.
    read_fix: Value,
}

/// What closed solid `index` of `imp` is handed to a `repair` with and whether an import may accept it as read
/// (v16 sections 4.4 and 4.9), as the import itself decides, in one judgment ([`read_closed`]). Only a closed
/// solid the import report finds failing the check is judged, and only while the listing has the time for it
/// (`has_time`, [`listing_has_time`]): `Err` for a solid not judged for want of time. Judged on
/// the body as the import reads it, before anything measures it.
fn judge(imp: &kernel::StepImport, index: usize, has_time: &dyn Fn() -> bool) -> Result<Judged, OutOfTime> {
    let b = &imp.bodies[index];
    let report = imp.report.settled().unwrap_or_else(|| imp.report.clone());
    if !b.closed || !needs_repair(&report, b) {
        return Ok(Judged::default());
    }
    if !has_time() {
        return Err(OutOfTime);
    }
    let (body, face_origin) = settled(imp, index);
    let known = smlib_passed(imp, index, b.source_item, &body);
    Ok(match read_closed(body, face_origin, known, Ask { hand_over: true, acceptable: true, apex: true }) {
        Closed::Invalid { tolerance, acceptable, .. } => Judged {
            hand_over: tolerance.map(|(_, _, _, names, gap)| (names, gap)),
            acceptable: acceptable.map_or(Value::Null, |(_, a)| a),
            out_of_time: false,
            read_fix: Value::Null,
        },
        Closed::Valid(imported) => Judged { read_fix: imported.read_fix.unwrap_or(Value::Null), ..Judged::default() },
    })
}

/// A solid the listing has no time to judge ([`judge`]).
struct OutOfTime;

/// Whether this listing may still judge a solid, its read having taken `read` ([`time_to_judge`]): always outside a
/// listing.
fn listing_has_time(read: std::time::Duration) -> bool {
    !LISTING.get().is_some_and(|(start, limit)| !time_to_judge(start.elapsed().max(read), *limit))
}

/// The judgment of each solid of a listed text ([`judge`]), the default for one not judged. With the import
/// cache they are judged once: a later listing of the text finds them there, and one that finds only the read
/// there counts the time the read took when it was made, not the moment it takes to fetch. Else a listing the
/// cache makes quick would judge what the first one had no time for, and run into its limit.
/// `has_time` says, given the time the read took, whether the listing may still judge ([`listing_has_time`]).
fn judged_once(imp: &kernel::StepImport, kept: Option<(&std::path::Path, &str)>, has_time: &dyn Fn(std::time::Duration) -> bool) -> Vec<Judged> {
    let report = imp.report.settled().unwrap_or_else(|| imp.report.clone());
    if !imp.bodies.iter().any(|b| b.closed && needs_repair(&report, b)) {
        return imp.bodies.iter().map(|_| Judged::default()).collect();
    }
    let read = kept.map(|(dir, sha)| read_took(dir, sha)).unwrap_or_default();
    let file = kept.and_then(|(dir, sha)| judged_name(sha).map(|name| (dir, name)));
    if let Some(judged) = file.as_ref().and_then(|(dir, name)| kept_judgments(dir, name)).filter(|j| j.len() == imp.bodies.len()) {
        return judged;
    }
    let judged: Vec<_> = (0..imp.bodies.len()).map(|k| judge(imp, k, &|| has_time(read))).collect();
    let whole = judged.iter().all(Result::is_ok);
    // a solid not judged for want of time says so (`"judged": false`); such a listing is never kept below
    let judged: Vec<_> = judged.into_iter().map(|j| j.unwrap_or(Judged { out_of_time: true, ..Judged::default() })).collect();
    if let Some((dir, name)) = file.filter(|_| whole) {
        // kept only if reading it back gives every number to the bit
        let rows: Vec<Value> = judged.iter().map(kept_judgment).collect();
        if let Some(bytes) = serde_json::to_vec(&rows).ok().filter(|b| serde_json::from_slice::<Vec<Value>>(b).is_ok_and(|back| back == rows)) {
            cache_put(dir, &name, bytes);
        }
    }
    judged
}

/// The tests of each solid the listing judged acceptable (v16 section 4.9), kept where an import under `accept` of
/// that solid looks for them ([`accepted_name`]: the kernel, this worker's sources, the text, the solid's item and
/// occurrence, how it is read, `accept`), for an import with or without a following `repair`. The listing's judgment
/// is the import's own ([`judge`] asks [`read_closed`] what the import asks, and whether a repair follows does not
/// change whether a solid is acceptable), so the import that finds them answers as one that judged the solid itself,
/// to the byte, without the check, the repair that comes to nothing and the volumes again. Kept only as the import
/// keeps them: when nothing this request made is unsure, and only if they read back the same.
fn keep_accepted(dir: &std::path::Path, text: &str, imp: &kernel::StepImport, judged: &[Judged]) {
    if is_unsure() {
        return;
    }
    let places = placements(imp);
    for ((b, j), (occurrence, _)) in imp.bodies.iter().zip(judged).zip(&places) {
        let tests = &j.acceptable["tests"];
        if !tests.as_array().is_some_and(|t| !t.is_empty()) {
            continue;
        }
        let bytes = tests.to_string().into_bytes();
        if !serde_json::from_slice::<Value>(&bytes).is_ok_and(|back| back == *tests) {
            continue;
        }
        for open_ok in [false, true] {
            if let Some(name) = accepted_name(text, b.source_item, occurrence, open_ok) {
                cache_put(dir, &name, bytes.clone());
            }
        }
    }
}

/// The judgments the cache keeps as `name` ([`judged_name`]).
fn kept_judgments(dir: &std::path::Path, name: &str) -> Option<Vec<Judged>> {
    let rows: Vec<Vec<Value>> = serde_json::from_slice(&cache_get(dir, name)?).ok()?;
    rows.into_iter().map(|row| match row.as_slice() {
        [hand_over, acceptable, rest @ ..] if rest.len() <= 1 => Some(Judged {
            hand_over: serde_json::from_value(hand_over.clone()).ok()?,
            acceptable: acceptable.clone(),
            out_of_time: false,
            read_fix: rest.first().cloned().unwrap_or(Value::Null),
        }),
        _ => None,
    }).collect()
}

/// A [`Judged`] as the cache keeps it: its hand-over, its `acceptable`, then its `read_fix` (v16 section 4.11) only
/// where it has one, so the rows of every other solid are kept as before.
fn kept_judgment(j: &Judged) -> Value {
    let mut row = vec![json!(j.hand_over), j.acceptable.clone()];
    if !j.read_fix.is_null() {
        row.push(j.read_fix.clone());
    }
    Value::Array(row)
}

/// The file name a text's judgments are kept under: the kernel, this worker's own sources (build.py) and the
/// text, as `refusal_name` is. `None`, and nothing is kept, for a worker built without the hash of its sources.
fn judged_name(sha: &str) -> Option<String> {
    let key = json!([env!("SOLIDCRAFT_REVISION"), option_env!("OPENPHYSICS_CAD_WORKER_SOURCES")?, PROTOCOL, sha]);
    Some(format!("{}.judged.json", sha256_hex(key.to_string().as_bytes())))
}

/// The time the whole read of a text took, with its check, when the cache holds that read or this request made
/// it; zero when neither says.
fn read_took(dir: &std::path::Path, sha: &str) -> std::time::Duration {
    keep_read_time(dir, sha);
    cache_get(dir, &took_name(sha))
        .and_then(|bytes| serde_json::from_slice::<f64>(&bytes).ok())
        .and_then(|s| std::time::Duration::try_from_secs_f64(s).ok())
        .unwrap_or_default()
}

/// Keep in the cache how long this request's whole read of the text took, when it read the text itself: called
/// once the reader's check of the parts has ended, for a text with a solid to judge.
fn keep_read_time(dir: &std::path::Path, sha: &str) {
    let Ok(mut started) = READING.lock() else { return };
    if let Some(k) = started.iter().position(|(s, _)| s == sha) {
        let took = started.swap_remove(k).1.elapsed().as_secs_f64();
        cache_put(dir, &took_name(sha), json!(took).to_string().into_bytes());
    }
}

/// When this request started each whole read it made from the text and not from the cache (`read_whole`), until
/// `keep_read_time` has kept its time.
static READING: std::sync::Mutex<Vec<(String, std::time::Instant)>> = std::sync::Mutex::new(Vec::new());

/// The read time's file name, beside the whole-read marker (`whole_name`).
fn took_name(sha: &str) -> String {
    format!("{sha}.{}.p{PROTOCOL}.took.json", &env!("SOLIDCRAFT_REVISION")[..12])
}

/// When this listing started and the server's limit on it; unset outside a listing (the unit tests).
static LISTING: std::sync::OnceLock<(std::time::Instant, std::time::Duration)> = std::sync::OnceLock::new();

/// The server's limit, in seconds, on a request carrying `bytes` of file text: 60 s plus 3 s per MiB
/// (cad_document_v7.md section 10; cad_replay.py's `request_limit`).
pub fn request_limit_s(bytes: usize) -> f64 {
    60.0 + 3.0 * bytes as f64 / (1024.0 * 1024.0)
}

/// Record that a listing of `bytes` of file text starts: the server stops it at [`request_limit_s`].
pub fn listing_started(bytes: usize) {
    let limit = std::time::Duration::from_secs_f64(request_limit_s(bytes));
    let _ = LISTING.set((std::time::Instant::now(), limit));
}

/// Whether a hand-over may still be judged `took` into a listing the server stops at `limit`: with at least
/// three times `took` left. Judging runs the import's repair and checks again; on the public files that have
/// such a solid it took 1.4 to 3.1 times what the listing had taken before it, and a listing that runs into
/// its limit shows the user no solid at all.
fn time_to_judge(took: std::time::Duration, limit: std::time::Duration) -> bool {
    limit.saturating_sub(took) >= took * 3
}

/// The import `kernel::step_import` returns, from a shared one: once the reader's check of the parts has
/// ended, with the parts it healed in place of those read and what it found after the read's own warnings
/// and issues.
fn checked(imp: &kernel::StepImport) -> Result<kernel::StepImport, kernel::KernelError> {
    let report = imp.report.settled().ok_or_else(|| kernel::KernelError::Failed("STEP import cancelled".into()))?;
    let mut out = imp.clone();
    for healed in imp.report.checks.wait_heals().iter().flat_map(|h| h.bodies()) {
        if let Some(b) = out.bodies.get_mut(healed.index) {
            b.body = healed.body.clone();
            b.face_origin.clone_from(&healed.face_origin);
        }
    }
    out.warnings.extend(report.issues.iter().skip(imp.report.issues.len()).map(|i| i.detail.clone()));
    out.report = report;
    Ok(out)
}

/// The `--step-list` reply for a file the reader read: its schema, originating system, warnings and
/// solids in reader order. Kept apart from the request so that the listing's shape changes in one
/// place (the worker's import report).
pub fn list_reply(imp: &kernel::StepImport, measures: Vec<Option<kernel::BodyMeasure>>, judged: Vec<Judged>, protocol: u32, text: &str) -> Value {
    // The import report once SMLib's check of the parts has ended (a whole read waits for it).
    let report = imp.report.settled().unwrap_or_else(|| imp.report.clone());
    let places = placements(imp);
    let solids: Vec<Value> = imp
        .bodies
        .iter()
        .zip(places)
        .zip(measures)
        .zip(judged)
        .map(|(((b, (occurrence, names)), measure), judged)| {
            // cad_document_v16.md section 4.5: the kernel's check fails the part (its import report's
            // needs_repair for the solid's item), so its measures are not to be trusted, closed or not.
            let measure_reliable = !needs_repair(&report, b);
            // `measure`, the placed solid's: exact volume and area, and the exact axis-aligned box of
            // its faces, edges and vertices (SMLib's tight box); none for a body the kernel cannot
            // measure.
            // The faces' own colours, each by its STEP face (the reference's last part), in face order.
            let face_colors: Vec<Value> = b
                .body
                .paint()
                .map(|p| p.faces.iter().filter_map(|f| {
                    let face = *b.face_origin.get(f.face)?;
                    Some(json!({"face": face, "color": rgb(f.color), "opacity": short(f.opacity)}))
                }).collect())
                .unwrap_or_default();
            let mut solid = json!({"item": b.source_item, "occurrence": occurrence, "names": names, "name": b.name,
                   "closed": b.closed, "faces": b.body.face_count(), "file_faces": b.file_faces,
                   "measure": measure, "validation": Value::Null,
                   "color": b.color.map(rgb), "layer": b.layer, "hidden": b.hidden, "instance": b.instance,
                   "face_colors": face_colors, "measure_reliable": measure_reliable});
            // cad_document_v16.md section 4.4: what a solid that is not closed is, and what is missing
            if let (Some(out), Value::Object(open)) = (solid.as_object_mut(), open_report(text, b.source_item, b.closed, &b.body)) {
                out.extend(open);
            }
            if let Some((names, gap)) = judged.hand_over {
                solid["hand_over"] = json!("tolerance");
                solid["checks"] = json!(names);
                // the largest gap the kernel certifies, rounded up to the next 1e-6 mm, as repairable_at_mm
                solid["hand_over_gap_mm"] = json!(round_up_gap(gap));
            }
            // v16 section 4.9
            solid["acceptable"] = judged.acceptable;
            // v16 section 4.11: the fixes the import makes of this solid by itself, with which it opens valid
            if !judged.read_fix.is_null() {
                solid["read_fix"] = judged.read_fix;
            }
            // v16 sections 4.4 and 4.9: a solid the listing had no time to judge, its `acceptable` null and its
            // hand-over keys absent for that reason alone
            if judged.out_of_time {
                solid["judged"] = json!(false);
            }
            // v16 section 4.10: the import's volume check, before the user imports (none measured for a solid the
            // listing had no time to judge)
            solid["volume_check"] = if judged.out_of_time { json!({"checked": false, "reason": "stopped"}) } else { volume_check(&b.body) };
            solid
        })
        .collect();
    json!({"ok": true, "protocol": protocol, "kernel_commit": env!("SOLIDCRAFT_REVISION"),
           "schema": imp.schema, "system": imp.system, "warnings": warnings_reply(imp),
           "issues": issues_reply(&report), "solids": solids, "tree": crate::tree::tree(imp, text)})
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
/// beside them until Studio reads these (a later protocol, raised after a released worker, makes them `warnings`).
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
/// Seconds: the cache keeps what a request read only when the whole request took at most this long
/// (the server passes the shortest time limit of any request on the same file text). Unset: always.
const BUDGET_ENV: &str = "OPENPHYSICS_CAD_STEP_CACHE_BUDGET_S";

/// What this request would add to the cache: kept in memory (the reads of this request see it)
/// and written only by `commit_cache` at the end of the request. A request killed by the server's
/// time limit, or one that ran longer than the budget, leaves the cache as it found it but for the model it had made
/// ([`cache_put_now`]), so a later
/// request reads exactly as this one did and gives the same result whether the cache holds the file
/// or not (cad_document_v7.md section 4: no result depends on the cache).
static PENDING: std::sync::Mutex<Vec<(std::path::PathBuf, Vec<u8>)>> = std::sync::Mutex::new(Vec::new());

/// The name the server gives the mark of this request's imports ([`commit_cache`]); unset: no mark.
const MARK_ENV: &str = "OPENPHYSICS_CAD_STEP_CACHE_MARK";

/// The cache's files this request's imports read or put, by name; not the results of features, models and meshing inputs.
static IMPORTS: std::sync::Mutex<std::collections::BTreeSet<String>> = std::sync::Mutex::new(std::collections::BTreeSet::new());

/// Whether a file of the cache is what a replay made, a model or a meshing input: one for each change of the geometry and
/// each size, of megabytes, where a STEP file has its few.
fn of_replay(name: &str) -> bool {
    name.ends_with(".plc.json") || name.ends_with(".model.json")
}

fn of_import(name: &str) {
    if name.starts_with("defeature-") || of_replay(name) {
        return;
    }
    if let Ok(mut names) = IMPORTS.lock() {
        names.insert(name.to_string());
    }
}

fn pending_read(path: &std::path::Path) -> Option<Vec<u8>> {
    let pending = PENDING.lock().ok()?;
    pending.iter().rev().find(|(p, _)| p == path).map(|(_, bytes)| bytes.clone())
}

fn pending_write(path: std::path::PathBuf, bytes: Vec<u8>) {
    if let Ok(mut pending) = PENDING.lock() {
        pending.push((path, bytes));
    }
}

/// Write what this request read into the cache, if it took no longer than the budget (`BUDGET_ENV`);
/// otherwise drop it. Each entry is written whole or not at all: another worker may read it meanwhile.
///
/// With a mark's name from the server ([`MARK_ENV`]), the last file written lists the files the request's imports rest on:
/// while all of them are there, the server knows that the next request on the same imports finds them (cad_replay.py,
/// `_imports_kept`). No reply reads it.
pub fn commit_cache(elapsed: std::time::Duration) {
    // The kernel hands its entries over on threads of its own, after its check of the parts.
    kernel::wait_for_kept_imports();
    let Ok(mut pending) = PENDING.lock() else { return };
    let mut entries = std::mem::take(&mut *pending);
    let mark = std::env::var(MARK_ENV).ok().filter(|name| {
        name.strip_suffix(".imports.json").is_some_and(|hex| hex.len() == 64 && hex.bytes().all(|b| b.is_ascii_hexdigit()))
    });
    if let (Some(name), Some(dir), Ok(names)) = (mark, std::env::var_os(CACHE_ENV), IMPORTS.lock()) {
        if !names.is_empty() {
            entries.push((std::path::Path::new(&dir).join(name), json!(*names).to_string().into_bytes()));
        }
    }
    if within_budget(elapsed) {
        write_entries(entries);
    }
}

fn within_budget(elapsed: std::time::Duration) -> bool {
    let budget = std::env::var(BUDGET_ENV).ok().and_then(|s| s.parse::<f64>().ok());
    budget.is_none_or(|b| elapsed.as_secs_f64() <= b)
}

/// When the request started ([`cache_put_now`]).
static STARTED: std::sync::OnceLock<std::time::Instant> = std::sync::OnceLock::new();

pub fn set_started(started: std::time::Instant) {
    let _ = STARTED.set(started);
}

/// [`cache_put`] of an entry that a request may give before its end, as it was made, within the budget: a kept model
/// (model.rs), from which every request answers as without it. It is there when the server stops this request later.
pub fn cache_put_now(dir: &std::path::Path, name: &str, bytes: Vec<u8>) -> bool {
    let path = dir.join(name);
    STARTED.get().is_some_and(|started| within_budget(started.elapsed())) && {
        write_entries(vec![(path.clone(), bytes)]);
        path.is_file()
    }
}

fn write_entries(entries: Vec<(std::path::PathBuf, Vec<u8>)>) {
    let mut dirs = std::collections::BTreeSet::new();
    for (path, bytes) in entries {
        let tmp = path.with_extension(format!("{}.tmp", std::process::id()));
        // A directory that cannot be written, or a full disk: nothing is kept, and nothing is left behind.
        if std::fs::write(&tmp, &bytes).and_then(|()| std::fs::rename(&tmp, &path)).is_err() {
            let _ = std::fs::remove_file(&tmp);
        }
        if let Some(dir) = path.parent() {
            dirs.insert(dir.to_path_buf());
        }
    }
    for dir in dirs {
        trim(&dir, CACHE_BYTES, REPLAY_BYTES);
    }
}

/// The most the cache directory holds, in bytes; a NIST file's whole read takes 0.7 to 2.5 MB.
const CACHE_BYTES: u64 = 1 << 30;
/// The most of it that replays' files take ([`of_replay`]), so that a day of edits does not push out the imports.
const REPLAY_BYTES: u64 = CACHE_BYTES / 2;

/// Remove the cache's files written longest ago until `dir` holds at most `limit` bytes, of which `replays` in the files
/// of replays. Only files named as
/// the cache names them are counted or removed: 64 hexadecimal digits, then nothing or a dot, and the same
/// after `defeature-` (defeature.rs, `entry_name`). A file removed while another worker looks for it is a read again there.
fn trim(dir: &std::path::Path, limit: u64, replays: u64) {
    let Ok(list) = std::fs::read_dir(dir) else { return };
    let mut files: Vec<(std::time::SystemTime, u64, std::path::PathBuf)> = list
        .flatten()
        .filter(|f| {
            let name = f.file_name();
            let name = name.to_string_lossy();
            let name = name.strip_prefix("defeature-").unwrap_or(&name).as_bytes();
            name.len() >= 64 && name[..64].iter().all(u8::is_ascii_hexdigit) && name.get(64).is_none_or(|&c| c == b'.')
        })
        .filter_map(|f| {
            let about = f.metadata().ok()?;
            about.is_file().then(|| Some((about.modified().ok()?, about.len(), f.path())))?
        })
        .collect();
    let replay = |path: &std::path::Path| path.file_name().is_some_and(|n| of_replay(&n.to_string_lossy()));
    let mut total: u64 = files.iter().map(|&(_, bytes, _)| bytes).sum();
    let mut made: u64 = files.iter().filter(|(_, _, path)| replay(path)).map(|&(_, bytes, _)| bytes).sum();
    files.sort();
    files.retain(|(_, bytes, path)| {
        if made <= replays || !replay(path) || std::fs::remove_file(path).is_err() {
            return true;
        }
        made -= bytes;
        total -= bytes;
        false
    });
    for (_, bytes, path) in files {
        if total <= limit {
            return;
        }
        if std::fs::remove_file(path).is_ok() {
            total -= bytes;
        }
    }
}

/// The kernel's import store in the cache directory: entries keyed by the kernel (the SHA-256 of
/// the text, the selection, the heal preference, check mode and rigor) under this worker's
/// identity, so another kernel or protocol finds nothing. A failed write is a read next time.
struct DirStore {
    dir: std::path::PathBuf,
    identity: String,
    /// The text's SHA-256 while the whole file is being read (`read_whole`): the entry written then is
    /// named in the text's whole-read marker (`whole_name`).
    whole: Option<String>,
}
impl kernel::ImportStore for DirStore {
    fn identity(&self) -> &str {
        &self.identity
    }
    fn read(&self, key: &str) -> Option<Vec<u8>> {
        cache_get(&self.dir, key)
    }
    fn write(&self, key: &str, bytes: &[u8]) {
        // Kept until the request ends (commit_cache); the entry before the marker that names it.
        cache_put(&self.dir, key, bytes.to_vec());
        if let Some(sha) = &self.whole {
            cache_put(&self.dir, &whole_name(sha), json!(key).to_string().into_bytes());
        }
    }
}

/// The cache's file `name`: what this request put there, else what the directory holds.
pub fn cache_get(dir: &std::path::Path, name: &str) -> Option<Vec<u8>> {
    let path = dir.join(name);
    let found = pending_read(&path).or_else(|| std::fs::read(path).ok());
    if found.is_some() {
        of_import(name);
    }
    found
}

/// Keep `bytes` as the cache's file `name`: written only by `commit_cache` at the end of the request.
pub fn cache_put(dir: &std::path::Path, name: &str, bytes: Vec<u8>) {
    of_import(name);
    pending_write(dir.join(name), bytes);
}

/// The cache directory, with the kernel's store installed in it; `None` without one.
pub fn cache() -> Option<std::path::PathBuf> {
    let dir = std::path::PathBuf::from(std::env::var_os(CACHE_ENV)?);
    if !dir.is_dir() {
        return None;
    }
    install_store(&dir, None);
    Some(dir)
}

/// Install the kernel's store in `dir`; `whole` is the SHA-256 of a text about to be read whole.
fn install_store(dir: &std::path::Path, whole: Option<&str>) {
    let identity = format!("openphysics-cad-worker {} protocol {PROTOCOL}", env!("SOLIDCRAFT_REVISION"));
    let store = DirStore { dir: dir.to_path_buf(), identity, whole: whole.map(str::to_string) };
    kernel::set_import_store(Some(std::sync::Arc::new(store)));
}

/// The whole-read marker's file name, under this worker's kernel and protocol as `slots_name` is.
/// `timed`: such a read has its time beside it when a solid needs judging ([`read_took`]); one an older worker
/// kept has not, and is not found under this name.
fn whole_name(sha: &str) -> String {
    format!("{sha}.{}.p{PROTOCOL}.timed.whole.json", &env!("SOLIDCRAFT_REVISION")[..12])
}

/// Whether the cache holds the whole read of the text: its marker names an entry that is there. Only a
/// hint of which read is the shorter one: an entry the kernel then cannot use is read from the text.
fn whole_kept(dir: &std::path::Path, sha: &str) -> bool {
    let Some(bytes) = cache_get(dir, &whole_name(sha)) else { return false };
    // the kernel's key: 64 hexadecimal digits, so never a path out of the cache
    let Ok(key) = serde_json::from_slice::<String>(&bytes) else { return false };
    key.len() == 64 && key.bytes().all(|b| b.is_ascii_hexdigit()) && {
        let entry = dir.join(key);
        pending_read(&entry).is_some() || entry.is_file()
    }
}

/// The whole file read through the kernel's import store: from the cache when it holds this read, with
/// the result of the reader's check and the parts it healed; else from the text, and then kept with its
/// marker. The bodies are as read: `settled` gives each with its heal.
///
/// The read stays in memory until the request ends, so that another solid of the file is taken from it with
/// or without a cache (the kernel itself keeps only reads of up to 1 MiB of text).
pub fn read_whole(text: &str, sha: &str, dir: Option<&std::path::Path>) -> Result<std::sync::Arc<kernel::StepImport>, kernel::KernelError> {
    if let Some(imp) = held(sha) {
        return Ok(imp);
    }
    if let Some(dir) = dir {
        if !whole_kept(dir, sha) {
            if let Ok(mut started) = READING.lock() {
                started.push((sha.to_string(), std::time::Instant::now()));
            }
        }
        install_store(dir, Some(sha));
    }
    let read = kernel::step_import_selection_shared(text, None);
    if let Some(dir) = dir {
        install_store(dir, None);
    }
    if let (Ok(imp), Ok(mut all)) = (&read, HELD.lock()) {
        all.push((sha.to_string(), imp.clone()));
    }
    read
}

/// The whole reads of this request, by the text's SHA-256 (`read_whole`).
static HELD: std::sync::Mutex<Vec<(String, std::sync::Arc<kernel::StepImport>)>> = std::sync::Mutex::new(Vec::new());

/// This request's whole read of the text, if it made one.
fn held(sha: &str) -> Option<std::sync::Arc<kernel::StepImport>> {
    HELD.lock().ok()?.iter().find(|(s, _)| s == sha).map(|(_, imp)| imp.clone())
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
    // Kept until the request ends (commit_cache), as the kernel's entries are.
    cache_put(dir, &slots_name(sha), Value::from(rows).to_string().into_bytes());
}

/// The slot of `(item, occurrence)` from the cache's slot index, if it holds the file.
fn cached_slot(dir: &std::path::Path, sha: &str, item: u64, occurrence: &[usize]) -> Option<(usize, usize)> {
    let rows: Value = serde_json::from_slice(&cache_get(dir, &slots_name(sha))?).ok()?;
    let rows = rows.as_array()?;
    rows.iter().find_map(|row| {
        let same = row.get(0)?.as_u64()? == item
            && row.get(1)?.as_array()?.iter().map(Value::as_u64).collect::<Option<Vec<u64>>>()?
                == occurrence.iter().map(|&p| p as u64).collect::<Vec<u64>>();
        if same { row.get(2)?.as_u64().map(|s| (s as usize, rows.len())) } else { None }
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

/// The solids one replay has imported, by file, item, occurrence, how its surfaces are read (`surfaces`) and
/// whether an open solid was allowed, each with the reply's `surfaces`: a document that imports one of them again (a package places one bump many times) takes the first result,
/// which the same text gives every time, instead of reading, checking and repairing it again.
#[derive(Default)]
pub struct Reads {
    made: HashMap<(String, u64, Vec<usize>, bool, bool, bool), (Imported, Option<Value>)>,
    /// The different solids the document imports of each file, by the file's ID.
    solids: HashMap<String, HashSet<(u64, Vec<u64>)>>,
}

impl Reads {
    /// No solid imported yet, of a document with these commands.
    pub fn new(commands: &[Command]) -> Reads {
        let mut reads = Reads::default();
        for c in commands {
            if let Command::Import { file, item, occurrence, .. } = c {
                reads.solids.entry(file.clone()).or_default().insert((*item, occurrence.clone()));
            }
        }
        reads
    }

    /// The solid imported before, else what `read` gives, kept unless it is a refusal (which ends the
    /// replay). `file` is the document's file ID, so it names one text; `read` is given the number of
    /// different solids the document imports of it.
    pub fn import(
        &mut self,
        file: &str,
        item: u64,
        occurrence: &[usize],
        analytic: bool,
        open_ok: bool,
        accept: bool,
        read: impl FnOnce(usize) -> Result<(Imported, Option<Value>), Error>,
    ) -> Result<(Imported, Option<Value>), Error> {
        use std::collections::hash_map::Entry;
        let solids = self.solids.get(file).map_or(1, HashSet::len);
        Ok(match self.made.entry((file.to_string(), item, occurrence.to_vec(), analytic, open_ok, accept)) {
            Entry::Occupied(done) => done.get().clone(),
            Entry::Vacant(empty) => empty.insert(read(solids)?).clone(),
        })
    }
}

/// SMLib's whole check of body `index` of `imp` is known to pass: the import's own check of its
/// part ran to the end and found nothing to repair in `item`, and `body` is the body it checked.
/// The check job of a part is the body of its first instance, as placed there (later instances
/// in the same class of placements share its verdict only up to the rounding of the placement,
/// so they are checked again), and a healed part is checked again. A mesh, or a body SMLib
/// cannot hold, is not the import's to check.
fn smlib_passed(imp: &kernel::StepImport, index: usize, item: u64, body: &kernel::Body) -> bool {
    let checks = &imp.report.checks;
    if checks.is_empty() || checks.stopped() || body.is_mesh() || body.smlib_refusal().is_some() {
        return false;
    }
    let read = &imp.bodies[index];
    if read.refused.is_some() || imp.bodies.iter().position(|b| b.source_item == item) != Some(index) {
        return false;
    }
    if checks.heals().is_some_and(|h| h.body(index).is_some()) {
        return false;
    }
    let Some(report) = imp.report.settled() else { return false };
    !report.issues.iter().any(|i| i.kind == kernel::IssueKind::NeedsRepair && i.item == Some(item))
}

/// [`kernel::validity`] without SMLib's check: the record's structure, then its geometry
/// against its topology, with the same messages.
fn record_validity(body: &kernel::Body) -> kernel::Validity {
    let record = kernel::brep_record(body).map_err(|e| e.to_string());
    let checked = record.as_ref().map_err(Clone::clone).and_then(|r| {
        solidcore_ops::record_check::validate_built(r).map_err(|e| format!("structure: {e}"))?;
        solidcore_ops::record_check::agreement(r).map_err(|e| format!("geometry: {e}"))
    });
    kernel::Validity { record: checked, smlib: None }
}

/// Set when a refusal of this request may not be the file's own answer: the time left cut a reading short, or
/// the kernel failed inside. Such a refusal is not kept (`refused_once`).
static UNSURE: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

/// Says that a refusal being made may come out otherwise another time.
pub fn unsure() {
    UNSURE.store(true, std::sync::atomic::Ordering::Relaxed);
}

/// Whether something this request made may come out otherwise another time (`unsure`).
pub fn is_unsure() -> bool {
    UNSURE.load(std::sync::atomic::Ordering::Relaxed)
}

/// The file name a refusal is kept under: all that it follows from. That is the kernel and this worker's own
/// sources (build.py), the text, the solid, and how it is read. `None`, and nothing is kept, for a worker built
/// without the hash of its sources.
fn refusal_name(text: &str, item: u64, occurrence: &[usize], analytic: bool, open_ok: bool, accept: bool) -> Option<String> {
    let sources = option_env!("OPENPHYSICS_CAD_WORKER_SOURCES")?;
    let mut key = json!([env!("SOLIDCRAFT_REVISION"), sources, PROTOCOL, sha256_hex(text.as_bytes()), item, occurrence, analytic, open_ok]);
    // an import under `accept` (v16 section 4.9) is answered apart: it can import a solid refused without it.
    // Without it the key is as before.
    if let (true, Some(parts)) = (accept, key.as_array_mut()) {
        parts.push(json!("accept"));
    }
    Some(format!("{}.refusal.json", sha256_hex(key.to_string().as_bytes())))
}

/// The file name an import under `accept` keeps its verdict under (v16 section 4.9): all that it follows from, as
/// [`refusal_name`] has it, of the text as it is read (`analytic` rewrites it before).
fn accepted_name(text: &str, item: u64, occurrence: &[usize], open_ok: bool) -> Option<String> {
    refusal_name(text, item, occurrence, false, open_ok, true).map(|name| name.replace(".refusal.", ".accepted."))
}

/// The tests an earlier request accepted a solid with, from the import cache; `None` when it holds no such verdict.
fn accepted_before(dir: &std::path::Path, name: &str) -> Option<Value> {
    let tests: Value = serde_json::from_slice(&cache_get(dir, name)?).ok()?;
    tests.as_array().is_some_and(|t| !t.is_empty()).then_some(tests)
}

/// Whether a refusal is a verdict on the solid, the same whenever it is asked for: `invalid` or `open`.
fn verdict(e: &Error) -> bool {
    let reason = e.params.as_ref().and_then(|p| p.get("reason")).and_then(Value::as_str);
    e.code == "CAD_IMPORT" && e.path.is_none() && matches!(reason, Some("invalid" | "open")) && !e.message.contains("internal error")
        && !is_unsure()
}

/// What `import` gives, or its refusal from the import cache when an earlier request was refused this solid.
/// Checking a solid, repairing it and checking the result can take most of a request's time, only to refuse it
/// each time it is asked for. Only a refusal is kept, and only a verdict on the solid.
pub fn refused_once<T>(text: &str, item: u64, occurrence: &[usize], analytic: bool, open_ok: bool, accept: bool, import: impl FnOnce() -> Result<T, Error>) -> Result<T, Error> {
    let (Some(dir), Some(name)) = (cache(), refusal_name(text, item, occurrence, analytic, open_ok, accept)) else { return import() };
    if let Some((message, params)) = cache_get(&dir, &name).and_then(|bytes| serde_json::from_slice::<(String, Value)>(&bytes).ok()) {
        return Err(Error::coded("CAD_IMPORT", message).with_params(params));
    }
    let made = import();
    if let Err(e) = &made {
        if verdict(e) {
            let kept = (e.message.clone(), e.params.clone().unwrap_or(Value::Null));
            // kept only if reading it back gives every number to the bit
            if let Some(bytes) = serde_json::to_vec(&kept).ok().filter(|b| serde_json::from_slice::<(String, Value)>(b).is_ok_and(|back| back == kept)) {
                cache_put(&dir, &name, bytes);
            }
        }
    }
    made
}

/// One imported solid: the placed body, the STEP face of each of its faces, and what repair did.
#[derive(Clone)]
pub struct Imported {
    pub body: kernel::Body,
    pub face_origin: Vec<u64>,
    pub repaired: Value,
    /// A closed solid handed to a following `repair` for its tolerance tests alone (v16 section 4.4): the
    /// import's `invalid` refusal's params (`checks`, `message`), which that `repair` gives when its body
    /// still fails the check; `None` for any other import.
    pub deferred: Option<Value>,
    /// A closed solid imported as read under `accept` because it fails only the kernel's tests an import may
    /// accept (v16 section 4.9): those tests, as the listing's `acceptable` gives them. `None` for any other import.
    pub accepted: Option<Value>,
    /// A closed solid the import made valid by fixes of its own (v16 section 4.11): `read_fix`, the list of them, each
    /// `{"method", "rows" | "vertices", "largest_move_mm"}`. `None` for any other import.
    pub read_fix: Option<Value>,
    /// The transform the file composes from the root of its product tree to the solid (column-major, mm; the
    /// identity for a solid outside every product), for an `unplaced` import (v16 section 4.2.3, draft).
    pub transform: [[f64; 4]; 4],
}

/// What this request has made of each text, by the text's SHA-256: made once, however many commands import
/// from the text. Kept until the request ends.
pub struct PerText<T>(std::sync::Mutex<Vec<(String, std::sync::Arc<T>)>>);

impl<T> PerText<T> {
    pub const fn new() -> Self {
        PerText(std::sync::Mutex::new(Vec::new()))
    }

    /// What was made of `text` before, else what `make` gives, kept unless it fails.
    pub fn get<E>(&self, text: &str, make: impl FnOnce(&str) -> Result<T, E>) -> Result<std::sync::Arc<T>, E> {
        let sha = sha256_hex(text.as_bytes());
        let mut all = self.0.lock().unwrap_or_else(std::sync::PoisonError::into_inner);
        if let Some((_, made)) = all.iter().find(|(s, _)| *s == sha) {
            return Ok(made.clone());
        }
        let made = std::sync::Arc::new(make(text)?);
        all.push((sha, made.clone()));
        Ok(made)
    }
}

/// The items whose length unit cannot be read, of each text this request imported from, by the text's
/// SHA-256 (`unit_unreadable`).
static UNREADABLE: std::sync::Mutex<Vec<(String, HashMap<u64, String>)>> = std::sync::Mutex::new(Vec::new());

/// Why the length unit that `text` states for `item` cannot be read, if it cannot. The whole text is parsed
/// for it, so once per request and text: a package imports each of its solids by a command of its own.
fn unit_unreadable(text: &str, sha: &str, item: u64) -> Option<String> {
    let mut all = UNREADABLE.lock().unwrap_or_else(std::sync::PoisonError::into_inner);
    let at = match all.iter().position(|(s, _)| s == sha) {
        Some(at) => at,
        None => {
            all.push((sha.to_string(), units::Units::read(text).map(|f| f.unreadable()).unwrap_or_default()));
            all.len() - 1
        }
    };
    all[at].1.get(&item).cloned()
}

/// [`import_with`] of a STEP file as the user gave it: refused when the length unit the file states for the
/// solid cannot be read (`units`, v16 section 4.6), after the refusals of `import_with` itself.
/// With `analytic` the reply's `surfaces` comes with it (analytic.rs).
pub fn import_file(text: &str, item: u64, occurrence: &[usize], analytic: bool, open_ok: bool, accept: bool, solids: usize) -> Result<(Imported, Option<Value>), Error> {
    let imported = import_read(text, item, occurrence, analytic, open_ok, accept, solids)?;
    match unit_unreadable(text, &sha256_hex(text.as_bytes()), item) {
        Some(why) => Err(units::refusal(item, &why)),
        None => Ok(imported),
    }
}

/// [`import_with`], with `analytic` its revolved lines read as what they are and the reply's `surfaces`.
pub fn import_read(text: &str, item: u64, occurrence: &[usize], analytic: bool, open_ok: bool, accept: bool, solids: usize) -> Result<(Imported, Option<Value>), Error> {
    if !analytic {
        return Ok((import_with(text, item, occurrence, open_ok, accept, solids)?, None));
    }
    let (imported, surfaces) = analytic::import(text, item, open_ok, |t, open_ok| import_with(t, item, occurrence, open_ok, accept, solids))?;
    Ok((imported, Some(surfaces)))
}

/// The solid `item` at `occurrence` of `text` (section 4): from the whole read when the cache holds
/// it, else read alone when the cache's slot index knows its slot (checked against the item and the
/// product names) and the document imports fewer than half of the file's solids (`solids` of them: each
/// read alone parses the whole text), else from a whole read; then
/// closed, valid, or repaired once with the fixed options. Refusals are `CAD_IMPORT` with the
/// section 4 reasons, without a path (the caller adds `/commands/<i>`). With `open_ok` (a `repair` of
/// its body follows, version 16 sections 4.4 and 5.1), a solid that is not closed is kept as read
/// rather than refused `open`; the repair answers for it.
pub fn import_with(text: &str, item: u64, occurrence: &[usize], open_ok: bool, accept: bool, solids: usize) -> Result<Imported, Error> {
    let mut transform = crate::tree::IDENTITY;
    let imported = import_placed(text, item, occurrence, open_ok, accept, solids, &mut transform)?;
    Ok(Imported { transform, ..imported })
}

/// [`import_with`], `transform` set to the transform the file composes to the solid once it is found.
fn import_placed(text: &str, item: u64, occurrence: &[usize], open_ok: bool, accept: bool, solids: usize, transform: &mut [[f64; 4]; 4]) -> Result<Imported, Error> {
    pin_reader();
    let sha = sha256_hex(text.as_bytes());
    let sha = sha.as_str();
    let dir = cache();
    let read_error = |e: kernel::KernelError| {
        let message = e.to_string();
        if message.contains("STEP import: no bodies") {
            no_solid(text)
        } else {
            refused("read", message.clone(), json!({"message": message}))
        }
    };
    let mut chosen: Option<(std::sync::Arc<kernel::StepImport>, usize)> = None;
    // A whole read already in the cache is used as it is; the selected read below would read the text and
    // run the reader's check again.
    let whole = held(sha).is_some() || dir.as_deref().is_some_and(|d| whole_kept(d, sha));
    if let Some((slot, _)) = dir.as_deref().filter(|_| !whole).and_then(|d| cached_slot(d, sha, item, occurrence)).filter(|(_, of)| solids <= 1 || 2 * solids < *of) {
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
            let whole = read_whole(text, sha, dir.as_deref()).map_err(read_error)?;
            if whole.bodies.is_empty() {
                return Err(refused("empty", "The STEP file has no solid", json!({})));
            }
            if let Some(d) = dir.as_deref() {
                keep_slots(d, sha, &whole);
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
    *transform = crate::tree::body_transform(&imp, index);
    let (body, face_origin) = settled(&imp, index);
    // the read's check has ended: a later listing of the text judges its solids by the time the read took
    if let Some(d) = dir.as_deref().filter(|_| imp.report.settled().is_some_and(|r| imp.bodies.iter().any(|b| b.closed && needs_repair(&r, b)))) {
        keep_read_time(d, sha);
    }
    // Handed to a repair (v16 section 4.4) only for an open solid: a surface model stays refused.
    if !read.closed && open_ok && open_kind(text, item) == "open_solid" {
        return Ok(Imported { body, face_origin, repaired: Value::Null, deferred: None, accepted: None, read_fix: None, transform: crate::tree::IDENTITY });
    }
    if !read.closed {
        let message = read.refused.clone().unwrap_or_else(|| "The solid read is not closed".into());
        let mut params = json!({"faces": body.face_count(), "file_faces": read.file_faces, "message": message});
        // cad_document_v16.md section 4.4: the refusal names what is missing, as the listing does
        if let (Some(out), Value::Object(open)) = (params.as_object_mut(), open_report(text, item, false, &body)) {
            out.extend(open);
        }
        return Err(refused("open", message.clone(), params));
    }
    // The kernel's import check already ran SMLib's whole check (`CheckLevel::All`, as
    // `kernel::validity` runs it) on this very body: it is the first body of its item, the one the
    // import's check job holds, and nothing healed or moved it since. Its verdict stands then, and
    // only the record's own checks, which the import does not run, run here.
    let smlib_known = smlib_passed(&imp, index, item, &body);
    // An import under `accept` (v16 section 4.9) that an earlier request accepted: the solid as read, with the tests it
    // was accepted with. Finding them again takes the check, the repair that comes to nothing and the volumes, most
    // of a large part's request each time.
    let kept_accept = dir.as_deref().filter(|_| accept && !smlib_known).and_then(|d| Some((d, accepted_name(text, item, occurrence, open_ok)?)));
    if let Some(tests) = kept_accept.as_ref().and_then(|(d, name)| accepted_before(d, name)) {
        // measured as the judgment measures it: a measure can change the form the kernel holds the body in, and
        // with it the last bits of what is asked of it next
        if kernel::measure(&body).is_ok() {
            return Ok(Imported { body, face_origin, repaired: Value::Null, deferred: None, accepted: Some(tests), read_fix: None, transform: crate::tree::IDENTITY });
        }
    }
    // What the import asks of a solid it cannot make valid: whether a following `repair` could take it (v16
    // section 4.4), only when one follows, and whether it fails only tests an import may accept (section 4.9),
    // only under `accept`.
    let ask = Ask { hand_over: open_ok, acceptable: accept, apex: !accept };
    match read_closed(body, face_origin, smlib_known, ask) {
        Closed::Valid(imported) => Ok(imported),
        // v16 section 4.9: imported as read; a following `repair` works on that body and decides as it does
        Closed::Invalid { acceptable: Some((body, acceptable)), message, .. } => {
            // kept as a refusal is: only a verdict on the solid, and only if it reads back the same
            let tests = &acceptable["tests"];
            if let Some((d, name)) = kept_accept.filter(|_| !is_unsure() && !message.contains("internal error")) {
                let bytes = tests.to_string().into_bytes();
                if serde_json::from_slice::<Value>(&bytes).is_ok_and(|back| back == *tests) {
                    cache_put(d, &name, bytes);
                }
            }
            let face_origin = settled(&imp, index).1;
            Ok(Imported { body, face_origin, repaired: Value::Null, deferred: None, accepted: Some(acceptable["tests"].clone()), read_fix: None, transform: crate::tree::IDENTITY })
        }
        Closed::Invalid { failed, message, tolerance: Some((body, face_origin, repaired, _, _)), .. } if open_ok => {
            Ok(Imported { body, face_origin, repaired, deferred: Some(json!({"checks": failed, "message": message})), accepted: None, read_fix: None, transform: crate::tree::IDENTITY })
        }
        Closed::Invalid { failed, message, .. } => Err(invalid_refusal(&json!({"checks": failed, "message": message}))),
    }
}

/// The import's `invalid` refusal (section 4) from its params (`checks`, `message`): the refusal itself, or
/// the one a `repair` gives for a closed solid it was handed (v16 section 4.4) and could not make valid.
pub fn invalid_refusal(params: &Value) -> Error {
    let message = params["message"].as_str().unwrap_or_default().to_string();
    refused("invalid", message, params.clone())
}

/// The tests of the kernel's check an import may accept (v16 section 4.9), by class, number and name (the
/// label before its colon), in the section's order: the tests seen on the public files the stage measured.
const ACCEPTED_TESTS: [(&str, u32, &str); 11] = [
    ("SmBrep", 0, "Bad Gap"),
    ("SmBrep", 1, "Bad Gap"),
    ("SmBrep", 2, "Bad Gap"),
    ("SmBrep", 3, "Bad Gap"),
    ("SmFace", 12, "Face->Vertex"),
    ("SmFace", 36, "Face Near missing Seam"),
    ("SmSurface", 5, "Bad Surf Pole Approximation"),
    ("SmSurfOfRevolution", 10, "Dist U"),
    ("SmBSplineCurve", 13, "Bad CurveCusp"),
    ("SmBSplineCurve", 14, "Bad CurveCusp"),
    ("SmBSplineCurve", 15, "Bad Repeated CPts"),
];

/// A failed test's class, number, name and label from its name as the check prints it
/// (`<class>::Test #<n> <name>: <message>`, the label being `<name>: <message>`); `None` for another form.
pub(crate) fn test_parts(printed: &str) -> Option<(&str, u32, &str, &str)> {
    let (class, rest) = printed.split_once("::Test #")?;
    let digits = rest.find(|c: char| !c.is_ascii_digit())?;
    let number: u32 = rest[..digits].parse().ok()?;
    let label = rest[digits..].trim_start();
    let name = label.split_once(':').map_or(label, |(n, _)| n).trim();
    Some((class, number, name, label.trim_end()))
}

/// The tests of `failing` (the check's failed tests, each with its count) when every one is one an import
/// may accept: each `{"class", "number", "label", "count"}` in `ACCEPTED_TESTS`' order; else `None`.
fn accepted_tests(failing: &[(String, usize)]) -> Option<Vec<Value>> {
    let mut found: Vec<(usize, Value)> = Vec::new();
    for (printed, count) in failing {
        let (class, number, name, label) = test_parts(printed)?;
        let at = ACCEPTED_TESTS.iter().position(|&(c, n, m)| c == class && n == number && m == name)?;
        found.push((at, json!({"class": class, "number": number, "label": label, "count": count})));
    }
    found.sort_by_key(|(at, _)| *at);
    (!found.is_empty()).then(|| found.into_iter().map(|(_, v)| v).collect())
}

/// v16 section 4.9's `acceptable` for closed solid `body` as read: when the kernel's check fails only tests an
/// import may accept, its record's own checks pass, and the kernel's volume and the signed volume of its
/// display mesh (chord 0.01 mm) differ by at most the mesh's area times that chord. The check is asked first,
/// on the body as given, before it is measured; `prior`, the full validity of this very body where the caller has
/// it, answers for the record's and SMLib's checks ([`verdicts`]).
fn acceptable(body: &kernel::Body, prior: Option<&kernel::Validity>) -> Option<Value> {
    let (record_ok, failure) = verdicts(body, prior);
    let failure = failure?;
    let failing: Vec<(String, usize)> = failure.tests.iter().map(|t| (t.name.clone(), t.times)).collect();
    let tests = accepted_tests(&failing)?;
    if !record_ok {
        return None;
    }
    let (volume, mesh_volume, bound) = volumes(body).ok()?;
    ((volume - mesh_volume).abs() <= bound).then(|| json!({"tests": tests, "volume_mm3": volume, "mesh_volume_mm3": mesh_volume, "bound_mm3": bound}))
}

/// The chord of the display mesh the volume checks read (v16 sections 4.9 and 4.10), mm.
const VOLUME_CHORD_MM: f64 = 0.01;

/// `(V, V_mesh, A c)` of `body`: the kernel's volume, the signed volume of its display mesh at chord
/// [`VOLUME_CHORD_MM`] (every shell's triangles, a void's negative) and that mesh's area times the chord. Every
/// triangle lies within the chord of its surface, so a sound solid has |V − V_mesh| ≤ A c whatever its size or unit.
/// `Err` with the reason when the body has no volume to read ("no_volume") or no mesh ("no_mesh").
fn volumes(body: &kernel::Body) -> Result<(f64, f64, f64), &'static str> {
    let volume = kernel::measure(body).map_err(|_| "no_volume")?.volume;
    if !(volume.is_finite() && volume > 0.) {
        return Err("no_volume");
    }
    let mesh = body.mesh(&kernel::MeshTolerance::chord(VOLUME_CHORD_MM)).map_err(|_| "no_mesh")?;
    if mesh.triangles.is_empty() {
        return Err("no_mesh");
    }
    let (mut mesh_volume, mut area) = (0., 0.);
    for t in &mesh.triangles {
        let [a, b, c] = t.map(|k| mesh.positions[k as usize]);
        let n = [(b.y - a.y) * (c.z - a.z) - (b.z - a.z) * (c.y - a.y), (b.z - a.z) * (c.x - a.x) - (b.x - a.x) * (c.z - a.z), (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x)];
        area += (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt() / 2.;
        mesh_volume += (a.x * (b.y * c.z - b.z * c.y) + a.y * (b.z * c.x - b.x * c.z) + a.z * (b.x * c.y - b.y * c.x)) / 6.;
    }
    Ok((volume, mesh_volume, area * VOLUME_CHORD_MM))
}

/// v16 section 4.10: the import's volume check of solid `body`. `{"ratio", "exceeds", "volume_mm3", "mesh_volume_mm3",
/// "bound_mm3"}`, ratio |V − V_mesh| / (A c) ([`volumes`]), where it can be read; `exceeds` when the ratio is above 1
/// (equal passes, as in section 4.9), the warning, which leaves the body as it is. `{"checked": false, "reason"}` where it cannot: the body is not
/// closed ("open"), has no volume ("no_volume") or no display mesh ("no_mesh"); the listing adds "stopped" for a solid
/// it had no time to judge.
pub fn volume_check(body: &kernel::Body) -> Value {
    if !matches!(body.open_edge_count(), Ok(0)) {
        return json!({"checked": false, "reason": "open"});
    }
    match volumes(body) {
        Ok((volume, mesh_volume, bound)) => {
            let ratio = (volume - mesh_volume).abs() / bound;
            json!({"ratio": ratio, "exceeds": ratio > 1., "volume_mm3": volume, "mesh_volume_mm3": mesh_volume, "bound_mm3": bound})
        }
        Err(reason) => json!({"checked": false, "reason": reason}),
    }
}

/// [`kernel::failing_check`]'s answer for the body `v` was asked of, read from `v`'s own SMLib check, so the check is
/// not run again: `kernel::validity` and `failing_check` both check a copy of the body's one SMLib form at
/// `CheckLevel::All`, and the first gives the check's report as `SMLib check: <n> failed tests:\n<its text>`, from
/// whose lines the second makes its tests, each test's name up to its values or owner, its number, its owners and
/// how many times it failed, as `kernel::CheckFailure::of` does. `Some(None)` for a body the check passes; `None`
/// where `v` holds no such report (no SMLib check, a body SMLib refuses or a check that could not run): ask
/// `failing_check` then.
fn failure_of(v: &kernel::Validity) -> Option<Option<kernel::CheckFailure>> {
    let message = match v.smlib.as_ref()? {
        kernel::SmlibCheck::Valid => return Some(None),
        kernel::SmlibCheck::Invalid(message) => message,
        kernel::SmlibCheck::NotSupported(_) => return None,
    };
    let (head, text) = message.strip_prefix("SMLib check: ")?.split_once('\n')?;
    let failures: usize = head.strip_suffix(" failed tests:")?.parse().ok()?;
    let mut tests: Vec<kernel::FailedTest> = Vec::new();
    for line in text.lines().map(str::trim).filter(|l| !l.is_empty() && !l.starts_with("AssertValid skipped")) {
        let name = [line.find(" ("), line.find(" [owner")].into_iter().flatten().min().map_or(line, |end| line.get(..end).unwrap_or(line)).trim_end();
        let owner = line.rsplit_once("[owner ").and_then(|(_, rest)| rest.strip_suffix(']')).map(str::trim).filter(|o| !o.is_empty());
        let i = match tests.iter().position(|t| t.name == name) {
            Some(i) => i,
            None => {
                let number = name.split_once("Test #").and_then(|(_, rest)| {
                    let digits: String = rest.chars().take_while(char::is_ascii_digit).collect();
                    digits.parse().ok()
                });
                tests.push(kernel::FailedTest { name: name.to_string(), number, owners: Vec::new(), times: 0 });
                tests.len() - 1
            }
        };
        let t = &mut tests[i];
        t.times += 1;
        if let Some(owner) = owner.filter(|o| !t.owners.iter().any(|known| known == o)) {
            t.owners.push(owner.to_string());
        }
    }
    Some(Some(kernel::CheckFailure { failures, tests }))
}

/// The record's verdict and SMLib's failures of `body`: from `prior` when it is the full validity of this very body
/// (`kernel::validity`), else asked of the kernel again (the record's checks, then SMLib's check).
fn verdicts(body: &kernel::Body, prior: Option<&kernel::Validity>) -> (bool, Option<kernel::CheckFailure>) {
    let record_ok = match prior {
        Some(v) => v.record.is_ok(),
        None => record_validity(body).record.is_ok(),
    };
    let failure = match prior.and_then(failure_of) {
        Some(known) => known,
        None => kernel::failing_check(body).ok().flatten(),
    };
    (record_ok, failure)
}

/// What the import's own repair (section 4) makes of a closed solid.
enum Closed {
    Valid(Imported),
    /// Still failing the kernel's check: the `invalid` refusal's checks and message, and, where the only
    /// failures of the repaired body are SmBrep's tolerance tests (v16 section 4.4), that body with its face
    /// origin and what the repair did, and the failing tests' names.
    /// `acceptable`, when asked for (v16 section 4.9): the solid as read and the listing's `acceptable` for it,
    /// where it fails only tests an import may accept.
    Invalid {
        failed: Vec<&'static str>,
        message: String,
        tolerance: Option<(kernel::Body, Vec<u64>, Value, Vec<String>, f64)>,
        acceptable: Option<(kernel::Body, Value)>,
    },
}

/// What [`read_closed`] judges of a closed solid it cannot make valid, beside the refusal: whether it can be
/// handed to a following `repair` (v16 section 4.4) and whether an import may accept it as read (section
/// 4.9). Each asks the kernel more (a gap repair, a mesh), so each is judged only where its answer is used:
/// in the listing, and in an import followed by a `repair` or carrying `accept`.
#[derive(Clone, Copy)]
struct Ask {
    hand_over: bool,
    acceptable: bool,
    /// v16 section 4.11: whether a solid failing only its cones' apex tests and its spheres' vertex test is made valid
    /// by setting those rows onto their apexes and those vertices onto their poles. Not under `accept`, whose documents
    /// read their solids as before.
    apex: bool,
}

/// SmBrep's gap tests (`SmBrep::Test #0` to `#3`, named "Bad Gap": an edge or vertex apart from the faces it
/// bounds), which a closed solid handed to a `repair` may fail beside the tolerance tests (v16 section 4.4;
/// NIST FTC-11 fails only these).
const GAP_TESTS: [u32; 4] = [0, 1, 2, 3];

/// What a closed solid that fails the check is handed to a `repair` with (v16 section 4.4): the names of
/// the tests SMLib's check fails on `body`, in its order, and the largest gap the kernel finds, in mm,
/// when every failing test is a gap test or a tolerance test of section 5.1's Q14 (SmBrep's #0 to #3, #5,
/// #6, #59 and #82, by class, number and name), the record itself is valid, and the kernel's gap repair, asked
/// up to a repair's largest `gap_mm`, certifies a gap: the largest it covers. A solid whose failures are only its
/// cones' apex rows ([`crate::repair::answered_by_apex`]) is handed over with the largest move the apex repair makes
/// instead. Else `None`. `prior`, the full validity of this very body where the caller has it, answers for the record's
/// and SMLib's checks ([`verdicts`]).
fn hand_over_tests(body: &kernel::Body, prior: Option<&kernel::Validity>) -> Option<(Vec<String>, f64)> {
    let (record_ok, failure) = verdicts(body, prior);
    if !record_ok {
        return None;
    }
    let failure = failure?;
    let names: Vec<String> = failure.tests.iter().map(|t| t.name.clone()).collect();
    // a solid refused for its cones' apex rows alone: handed over with the largest move a repair needs (section 5.1,
    // method `apex`)
    if crate::repair::answered_by_apex(&failure.tests) {
        return crate::repair::apex_hand_over(body).map(|largest| (names, largest));
    }
    let counted = |t: &kernel::FailedTest| {
        crate::repair::brep_number(&t.name, t.number, "Bad Gap").is_some_and(|n| GAP_TESTS.contains(&n))
            || crate::repair::brep_number(&t.name, t.number, "Tolerance").is_some_and(|n| crate::repair::TOLERANCE_TESTS.contains(&n))
    };
    if failure.tests.is_empty() || !failure.tests.iter().all(counted) {
        return None;
    }
    let options = kernel::RepairOptions { gap: crate::repair::MAX_GAP_MM, patch_holes: false, heal_first: true };
    let gap = kernel::repair(body, &options).ok()?.1.gap_repaired.map(|g| g.largest_gap).filter(|g| g.is_finite() && *g > 0.)?;
    Some((names, gap))
}

/// The import's checks and own repair (section 4) of closed solid `body`; `smlib_known` when the import's
/// check already passed SMLib's whole check on this very body (only the record's checks run then).
fn read_closed(body: kernel::Body, face_origin: Vec<u64>, smlib_known: bool, ask: Ask) -> Closed {
    // v16 section 4.11: a refusal says why the read's fixes, where they were tried, did not make the solid valid
    let mut declined = None;
    match (read_closed_noting(body, face_origin, smlib_known, ask, &mut declined), declined) {
        (Closed::Invalid { failed, message, tolerance, acceptable }, Some(why)) => Closed::Invalid { failed, message: format!("{}; {why}", message.trim_end()), tolerance, acceptable },
        (closed, _) => closed,
    }
}

/// [`read_closed`], `declined` set to why the read's fixes did not apply where they were tried.
fn read_closed_noting(body: kernel::Body, face_origin: Vec<u64>, smlib_known: bool, ask: Ask, declined: &mut Option<String>) -> Closed {
    let checks = |b: &kernel::Body, smlib_known: bool, stage: &'static str| -> (Vec<&'static str>, String, kernel::Validity) {
        #[cfg(test)]
        tests::CHECKS_RUN.with(|run| run.borrow_mut().push((stage, smlib_known)));
        #[cfg(not(test))]
        let _ = stage;
        let v = if smlib_known { record_validity(b) } else { kernel::validity(b) };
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
        (names, message.join("; "), v)
    };
    // Each check's validity is kept for the judgments below on the same body (`hand_over_tests`, `acceptable`), which
    // read its SMLib report rather than check the body again ([`failure_of`]).
    let (failed, message, read_v) = checks(&body, smlib_known, "import");
    if failed.is_empty() {
        return Closed::Valid(Imported { body, face_origin, repaired: Value::Null, deferred: None, accepted: None, read_fix: None, transform: crate::tree::IDENTITY });
    }
    // v16 section 4.11: a solid whose record is valid and whose SMLib check fails only its cones' apex tests and its
    // sphere faces' vertex test, is made valid by setting those rows onto their apexes and those vertices onto their
    // poles, each within AUTO_APEX_MM, before the snap and repair below
    if ask.apex && read_v.record.is_ok() {
        if let Some(Some(failure)) = failure_of(&read_v) {
            match crate::repair::read_fixes(&body, &failure.tests) {
                Some(Ok((fixed, read_fix))) => {
                    let read_fix = Some(read_fix);
                    return Closed::Valid(Imported { body: fixed, face_origin, repaired: Value::Null, deferred: None, accepted: None, read_fix, transform: crate::tree::IDENTITY });
                }
                Some(Err(why)) => *declined = Some(why),
                None => {}
            }
        }
    }
    // v16 section 4.9: judged on the solid as read, before the snap and repair below change it, and given only
    // where they do not make it valid
    let as_read = ask.acceptable.then(|| body.clone());
    let read_full = (!smlib_known).then_some(&read_v);
    let judged_acceptable = || as_read.as_ref().and_then(|b| acceptable(b, read_full).map(|a| (b.clone(), a)));
    // Vertex gaps within the repair's gap closed first (section 4): a vertex moved to where its
    // edges' curves meet. A valid result is accepted with what was moved.
    const GAP_MM: f64 = 1e-3;
    let snapped = snap::snap_vertices(&body, GAP_MM);
    let moved = snapped.as_ref().map_or(0, |s| s.moved);
    let snap_gap = snapped.as_ref().map(|s| s.largest);
    // the validity of `body` as it goes on to the repair: the snapped body's where it is kept, else the body's as read
    let mut body_v: Option<kernel::Validity> = None;
    let body = match snapped {
        Some(s) => {
            let (still, _, snap_v) = checks(&s.body, false, "snap");
            if still.is_empty() && s.body.face_count() == face_origin.len() {
                let repaired = json!({
                    "rebuilt": 0, "refused": 0, "sewn": 0, "healed": false,
                    "moved_vertices": s.moved, "grown_vertices": 0, "grown_edges": 0,
                    "largest_gap_mm": s.largest,
                });
                return Closed::Valid(Imported { body: s.body, face_origin, repaired, deferred: None, accepted: None, read_fix: None, transform: crate::tree::IDENTITY });
            }
            if s.body.face_count() == face_origin.len() {
                body_v = Some(snap_v);
                s.body
            } else {
                body
            }
        }
        None => body,
    };
    let body_full = body_v.as_ref().or(read_full);
    // Repair once with the fixed options (section 4); a valid result is accepted.
    let options = kernel::RepairOptions { gap: GAP_MM, patch_holes: false, heal_first: true };
    // A repair that fails in the kernel leaves the body as read (snapped, where that kept its faces): it is
    // handed over when its failures are only the gap and tolerance tests and the kernel certifies its
    // largest gap, which the listing gives (v16 section 4.4, the coordinator's decision of 2026-12-23).
    let (repaired_body, report) = match kernel::repair(&body, &options) {
        Ok(done) => done,
        Err(e) => {
            if matches!(e, kernel::KernelError::Internal(_)) {
                unsure();
            }
            let tolerance = ask.hand_over.then(|| hand_over_tests(&body, body_full)).flatten().filter(|_| body.face_count() == face_origin.len()).map(|(names, gap)| {
                let repaired = if moved > 0 {
                    json!({"rebuilt": 0, "refused": 0, "sewn": 0, "healed": false, "moved_vertices": moved,
                           "grown_vertices": 0, "grown_edges": 0, "largest_gap_mm": snap_gap})
                } else {
                    Value::Null
                };
                (body, face_origin, repaired, names, gap)
            });
            return Closed::Invalid { failed, message, tolerance, acceptable: judged_acceptable() };
        }
    };
    let (still, after, repaired_v) = checks(&repaired_body, false, "repair");
    // Repair keeps the faces of the body it repairs, in order, unless it rebuilt them; the STEP
    // face of each face follows when the count is kept.
    if still.is_empty() && repaired_body.face_count() != face_origin.len() {
        return Closed::Invalid {
            failed,
            message: "Repair changed the faces of the solid, so its face references would not hold".into(),
            tolerance: None,
            acceptable: judged_acceptable(),
        };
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
    if !still.is_empty() {
        // v16 section 4.4: a solid failing only the tolerance tests can be handed to a following `repair`
        let tolerance = match ask.hand_over.then(|| hand_over_tests(&repaired_body, Some(&repaired_v))).flatten() {
            Some((names, gap)) if repaired_body.face_count() == face_origin.len() => Some((repaired_body, face_origin, repaired, names, gap)),
            _ => None,
        };
        return Closed::Invalid { failed: still, message: after, tolerance, acceptable: judged_acceptable() };
    }
    Closed::Valid(Imported { body: repaired_body, face_origin, repaired, deferred: None, accepted: None, read_fix: None, transform: crate::tree::IDENTITY })
}

// ---- Open shells and face sets (cad_document_v16.md section 4.4) ------------------------------

/// The STEP entity type of instance `#item` in `text` (`MANIFOLD_SOLID_BREP`, `SHELL_BASED_SURFACE_MODEL`,
/// ...; the first type of a complex instance), or `None` when the text has no such instance.
fn entity_type(text: &str, item: u64) -> Option<String> {
    let tag = format!("#{item}");
    let bytes = text.as_bytes();
    let mut from = 0;
    while let Some(at) = text[from..].find(&tag).map(|i| i + from) {
        from = at + tag.len();
        let before = if at == 0 { b';' } else { bytes[at - 1] };
        let after = text[from..].trim_start();
        let next_digit = bytes.get(from).is_some_and(u8::is_ascii_digit);
        if next_digit || !(before == b';' || before.is_ascii_whitespace()) || !after.starts_with('=') {
            continue;
        }
        let rest = after[1..].trim_start().trim_start_matches('(').trim_start();
        let name: String = rest.chars().take_while(|c| c.is_ascii_alphanumeric() || *c == '_').collect();
        return (!name.is_empty()).then_some(name);
    }
    None
}

/// What a solid that is not closed is (section 4.4), from the file's own entity: `surface_model` when the
/// file gives the faces without a solid, `open_solid` when it gives a solid whose shell does not close.
fn open_kind(text: &str, item: u64) -> &'static str {
    const SOLIDS: [&str; 4] = ["MANIFOLD_SOLID_BREP", "BREP_WITH_VOIDS", "FACETED_BREP", "SOLID_MODEL"];
    match entity_type(text, item) {
        Some(t) if SOLIDS.contains(&t.as_str()) => "open_solid",
        _ => "surface_model",
    }
}

/// A gap estimate rounded up to the next multiple of 1e-6 mm, never below the estimate (section 4.4).
pub fn round_up_gap(gap: f64) -> f64 {
    // in micrometres, divided back by the exact 1e6 so that 10000 um reads 0.01 mm to the bit
    let n = (gap * 1e6).ceil();
    let up = n / 1e6;
    // never below the estimate itself, whatever the rounding of the division
    if up < gap { (n + 1.0) / 1e6 } else { up }
}

pub type P3 = [f64; 3];

fn dist_point_segment(p: P3, a: P3, b: P3) -> f64 {
    let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let ap = [p[0] - a[0], p[1] - a[1], p[2] - a[2]];
    let len2 = ab[0] * ab[0] + ab[1] * ab[1] + ab[2] * ab[2];
    let t = if len2 > 0.0 { ((ap[0] * ab[0] + ap[1] * ab[1] + ap[2] * ab[2]) / len2).clamp(0.0, 1.0) } else { 0.0 };
    let q = [a[0] + t * ab[0] - p[0], a[1] + t * ab[1] - p[1], a[2] + t * ab[2] - p[2]];
    (q[0] * q[0] + q[1] * q[1] + q[2] * q[2]).sqrt()
}

/// The polyline's points and its segments' midpoints: where the distance to another edge is measured.
fn samples(line: &[P3]) -> Vec<P3> {
    let mut out = Vec::with_capacity(line.len() * 2);
    for w in line.windows(2) {
        out.push(w[0]);
        out.push([(w[0][0] + w[1][0]) / 2.0, (w[0][1] + w[1][1]) / 2.0, (w[0][2] + w[1][2]) / 2.0]);
    }
    out.extend(line.last().copied());
    out
}

/// The largest distance from a point along `a` to the polyline `b` (the directed Hausdorff distance).
fn reach(a: &[P3], b: &[P3]) -> f64 {
    samples(a)
        .into_iter()
        .map(|p| match b {
            [] => f64::INFINITY,
            [q] => dist_point_segment(p, *q, *q),
            _ => b.windows(2).map(|w| dist_point_segment(p, w[0], w[1])).fold(f64::INFINITY, f64::min),
        })
        .fold(0.0, f64::max)
}

fn length(line: &[P3]) -> f64 {
    line.windows(2).map(|w| dist_point_segment(w[1], w[0], w[0])).sum()
}

/// Whether the points lie in one plane: the plane through their centroid normal to the loop's Newell
/// normal, within 1e-6 of the loop's size.
pub fn planar(points: &[P3]) -> bool {
    let n = points.len();
    if n < 4 {
        return true;
    }
    let c = points.iter().fold([0.0; 3], |s, p| [s[0] + p[0], s[1] + p[1], s[2] + p[2]]).map(|v| v / n as f64);
    let sub = |a: P3, b: P3| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let dot = |a: P3, b: P3| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let cross = |a: P3, b: P3| [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    // A normal that does not depend on the points' order (a loop's points may come in any order): the
    // point farthest from the centroid, then the point farthest from the line through it and the centroid.
    let far = *points.iter().max_by(|a, b| dot(sub(**a, c), sub(**a, c)).total_cmp(&dot(sub(**b, c), sub(**b, c)))).unwrap_or(&c);
    let size = dot(sub(far, c), sub(far, c)).sqrt();
    let axis = sub(far, c);
    let off = |p: P3| {
        let k = cross(axis, sub(p, c));
        dot(k, k)
    };
    let side = *points.iter().max_by(|a, b| off(**a).total_cmp(&off(**b))).unwrap_or(&c);
    let normal = cross(axis, sub(side, c));
    let norm = dot(normal, normal).sqrt();
    if norm <= 1e-12 * size.max(1.0) * size.max(1.0) {
        return size <= 1e-9; // collinear points: a plane holds them, but no loop of edges is that
    }
    let u = normal.map(|v| v / norm);
    // within 1e-6 of the loop's size (v16 sections 4.4 and 5.1), however small the loop
    points.iter().all(|p| dot(sub(*p, c), u).abs() <= 1e-6 * size)
}

/// The section 4.4 keys of a listed solid: all `null` for a closed solid; for one that is not closed its
/// `open_kind` and, for an `open_solid`, the worker's own measures of its free edges (the edges of one face
/// only, the kernel's open-edge count): `free_edges`, `largest_gap_mm` (for each free edge, the directed
/// distance along it to the free edge nearest in that sense; the largest), `loops` (free edges joined at
/// their vertices, each `{"edges", "length_mm", "planar"}`) and `repairable_at_mm` (when every free edge
/// and the free edge nearest to it are each other's nearest and run alongside, the largest distance
/// between such a pair, at which sewing would join them all; else `null`). The edges are the kernel's
/// display polylines (chord 0.01 mm), which follow the exact curves.
pub fn open_report(text: &str, item: u64, closed: bool, body: &kernel::Body) -> Value {
    let none = json!({"open_kind": null, "free_edges": null, "largest_gap_mm": null, "loops": null, "repairable_at_mm": null});
    if closed {
        return none;
    }
    let kind = open_kind(text, item);
    if kind == "surface_model" {
        return json!({"open_kind": kind, "free_edges": null, "largest_gap_mm": null, "loops": null, "repairable_at_mm": null});
    }
    let mut out = open_measures(body);
    out["open_kind"] = json!(kind);
    out
}

/// The section 4.4 measures of a body that is not closed, from the body alone: `free_edges`,
/// `largest_gap_mm`, `loops` and `repairable_at_mm` (the `open` refusal of the import and of a
/// `repair`, section 5.1).
pub fn open_measures(body: &kernel::Body) -> Value {
    let free_edges = body.open_edge_count().ok();
    let Ok(mesh) = body.mesh(&kernel::MeshTolerance::chord(0.01)) else {
        return json!({"free_edges": free_edges, "largest_gap_mm": null, "loops": null, "repairable_at_mm": null});
    };
    let topo = body.topology();
    let free: Vec<usize> = (0..mesh.edges.len()).filter(|&e| mesh.edge_faces.get(e).is_some_and(|f| f.len() == 1)).collect();
    let lines: Vec<Vec<P3>> = free.iter().map(|&e| mesh.edges[e].iter().map(|q| [q.x, q.y, q.z]).collect()).collect();
    // Nearest free edge of each, by the distance along it.
    let k = lines.len();
    let mut near = vec![(usize::MAX, f64::INFINITY); k];
    for i in 0..k {
        for j in 0..k {
            if i != j {
                let d = reach(&lines[i], &lines[j]);
                if d < near[i].1 {
                    near[i] = (j, d);
                }
            }
        }
    }
    let largest = near.iter().map(|&(_, d)| d).filter(|d| d.is_finite()).fold(None, |m: Option<f64>, d| Some(m.map_or(d, |m| m.max(d))));
    // Loops: free edges joined at shared vertices (the topology's), in components.
    let ends: Vec<Option<[u32; 2]>> = free.iter().map(|&e| topo.edge_vertices(e).map(|v| [v[0] as u32, v[1] as u32])).collect();
    let mut seen = vec![false; k];
    let mut loops = Vec::new();
    for start in 0..k {
        if seen[start] {
            continue;
        }
        let mut stack = vec![start];
        let mut members = Vec::new();
        seen[start] = true;
        while let Some(i) = stack.pop() {
            members.push(i);
            for j in 0..k {
                let joined = matches!((ends[i], ends[j]), (Some(a), Some(b)) if a.iter().any(|v| b.contains(v)));
                if !seen[j] && joined {
                    seen[j] = true;
                    stack.push(j);
                }
            }
        }
        let points: Vec<P3> = members.iter().flat_map(|&i| lines[i].iter().copied()).collect();
        let total: f64 = members.iter().map(|&i| length(&lines[i])).sum();
        loops.push(json!({"edges": members.len(), "length_mm": total, "planar": planar(&points)}));
    }
    // Sewing pairs: each free edge and its nearest are each other's nearest and run alongside (their
    // distance at most half the shorter one's length).
    let paired = k > 0 && (0..k).all(|i| {
        let (j, d) = near[i];
        j != usize::MAX && near[j].0 == i && d.max(near[j].1) <= 0.5 * length(&lines[i]).min(length(&lines[j]))
    });
    // Rounded up (v16 section 4.4) to the next multiple of 1e-6 mm, so that the value read and typed in
    // pairs every edge the estimate pairs, the kernel measuring the same gap a few ulps wider (a lid lifted
    // 0.01 mm: estimate 0.009999999999999787, not sewn at it; sewn at 0.01).
    let repairable = paired.then(|| round_up_gap((0..k).map(|i| near[i].1.max(near[near[i].0].1)).fold(0.0, f64::max)));
    json!({"free_edges": free_edges, "largest_gap_mm": largest, "loops": loops, "repairable_at_mm": repairable})
}

#[cfg(test)]
mod tests {
    use super::planar;
    use std::cell::RefCell;

    thread_local! {
        /// Each check `import_with` ran on this thread: its stage (`import`, `snap`, `repair`) and
        /// whether SMLib's verdict came from the import's own check.
        pub(super) static CHECKS_RUN: RefCell<Vec<(&'static str, bool)>> = const { RefCell::new(Vec::new()) };
    }

    /// U7's box (tests/simcase/data/cad_step/box_vertex_off.step): its vertex #29 written at `x`
    /// instead of 20, and its z edge's line moved by `skew` mm in x.
    fn u7_box(x: &str, skew: f64) -> String {
        let base = include_str!("../../tests/simcase/data/cad_step/box_vertex_off.step");
        let text = base.replace("#29=CARTESIAN_POINT('',(20.0005,10.0,5.0));", &format!("#29=CARTESIAN_POINT('',({x},10.0,5.0));"));
        assert!(text != base || x == "20.0005", "the vertex #29");
        if skew == 0.0 {
            return text;
        }
        let moved = text.replace("#69=CARTESIAN_POINT('',(20.0,10.0,0.0));", &format!("#69=CARTESIAN_POINT('',({},10.0,0.0));", 20.0 + skew));
        assert!(moved != text, "the line #69");
        moved
    }

    /// The checks `import_with` ran on `text`'s item 164, and what it made of it.
    fn checks_of(text: &str) -> (Vec<(&'static str, bool)>, Result<serde_json::Value, String>) {
        CHECKS_RUN.with(|run| run.borrow_mut().clear());
        let made = super::import_with(text, 164, &[0], false, false, 1).map(|i| i.repaired).map_err(|e| format!("{e:?}"));
        (CHECKS_RUN.with(|run| run.borrow().clone()), made)
    }

    /// A 20 x 10 rectangle's outline at z = 5, sampled along its sides, in order.
    fn rectangle(scale: f64) -> Vec<[f64; 3]> {
        let mut p = Vec::new();
        for k in 0..10 {
            let t = k as f64 / 10.0;
            p.push([20.0 * t, 0.0, 5.0]);
            p.push([20.0, 10.0 * t, 5.0]);
            p.push([20.0 * (1.0 - t), 10.0, 5.0]);
            p.push([0.0, 10.0 * (1.0 - t), 5.0]);
        }
        p.into_iter().map(|q| q.map(|v| v * scale)).collect()
    }

    /// The name an accept verdict is kept under, which a listing now writes too (`keep_accepted`): every condition the
    /// verdict follows from is in it, so a verdict of another text, solid, read or worker is never read. The kernel's
    /// revision, the worker's own sources (which hold its check's settings) and the reply protocol are in the key with
    /// the text's SHA-256, the item, the occurrence, how the text is read, whether a repair follows and `accept`.
    #[test]
    fn an_accept_verdict_s_name_holds_every_condition_it_follows_from() {
        let Some(base) = super::accepted_name("text", 7, &[0, 1], false) else {
            // a worker built without the hash of its sources keeps nothing
            assert!(option_env!("OPENPHYSICS_CAD_WORKER_SOURCES").is_none());
            return;
        };
        assert!(base.ends_with(".accepted.json"));
        let others = [
            super::accepted_name("text ", 7, &[0, 1], false),
            super::accepted_name("text", 8, &[0, 1], false),
            super::accepted_name("text", 7, &[0, 2], false),
            super::accepted_name("text", 7, &[0], false),
            super::accepted_name("text", 7, &[0, 1], true),
        ];
        for other in &others {
            assert_ne!(other.as_deref(), Some(base.as_str()));
        }
        // a refusal of the same solid, with or without `accept`, is kept under another name
        assert_ne!(super::refusal_name("text", 7, &[0, 1], false, false, true).as_deref(), Some(base.as_str()));
        assert_ne!(super::refusal_name("text", 7, &[0, 1], false, false, false).as_deref(), Some(base.as_str()));
        // the same conditions give the same name, whoever writes it
        assert_eq!(super::accepted_name("text", 7, &[0, 1], false).as_deref(), Some(base.as_str()));
    }

    #[test]
    fn a_hand_over_is_judged_only_with_three_times_the_time_taken_left() {
        use std::time::Duration;
        let limit = Duration::from_secs(24);
        assert!(super::time_to_judge(Duration::from_millis(1500), limit));
        assert!(super::time_to_judge(Duration::from_secs(6), limit));
        assert!(!super::time_to_judge(Duration::from_millis(6001), limit));
        assert!(!super::time_to_judge(Duration::from_secs(30), limit)); // already past the limit
    }

    #[test]
    fn a_check_report_is_read_into_the_failures_the_check_gives() {
        use solidcraft_kernel as kernel;
        let report = "SMLib check: 3 failed tests:\nSmBrep::Test #61 Valid: Bad Edge fails pE->ValidateGeometry(FALSE) check [owner SmEdge]\n\
            SmBrep::Test #61 Valid: Bad Edge fails pE->ValidateGeometry(FALSE) check [owner SmEdge]\n\
            SmBrep::Test #82 Tolerance: Vertex tolerance is too wide to excuse by clearance (offset=0.15, tolerance=0.0001) [owner SmVertex]\n\
            AssertValid skipped: ValidatePointers failed\n";
        let v = kernel::Validity { record: Ok(()), smlib: Some(kernel::SmlibCheck::Invalid(report.into())) };
        let failure = super::failure_of(&v).expect("a report").expect("failures");
        assert_eq!(failure.failures, 3);
        let seen: Vec<(&str, Option<u32>, usize, Vec<String>)> =
            failure.tests.iter().map(|t| (t.name.as_str(), t.number, t.times, t.owners.clone())).collect();
        assert_eq!(seen, vec![
            ("SmBrep::Test #61 Valid: Bad Edge fails pE->ValidateGeometry(FALSE) check", Some(61), 2, vec!["SmEdge".to_string()]),
            ("SmBrep::Test #82 Tolerance: Vertex tolerance is too wide to excuse by clearance", Some(82), 1, vec!["SmVertex".to_string()]),
        ]);
        let valid = kernel::Validity { record: Ok(()), smlib: Some(kernel::SmlibCheck::Valid) };
        assert_eq!(super::failure_of(&valid), Some(None));
        // no report to read: the check is asked again
        let refused = kernel::Validity { record: Ok(()), smlib: Some(kernel::SmlibCheck::Invalid("SMLib: not a solid".into())) };
        assert_eq!(super::failure_of(&refused), None);
        assert_eq!(super::failure_of(&kernel::Validity { record: Ok(()), smlib: None }), None);
    }

    #[test]
    fn a_solid_the_listing_has_no_time_to_judge_says_judged_false() {
        // v16 sections 4.4 and 4.9: U7's box with a vertex 0.2 mm off fails the check after the import's repair, so the
        // listing judges it; with no time left it gives `"judged": false`, `acceptable` null and no hand-over keys,
        // and with time it gives no `judged` key at all
        let text = u7_box("20.2", 0.0);
        let sha = super::sha256_hex(text.as_bytes());
        let read = super::read_whole(&text, &sha, None).ok().expect("read");
        let imp = super::checked(&read).ok().expect("checked");
        let solid = |has_time: bool| {
            let judged = super::judged_once(&imp, None, &|_| has_time);
            let reply = super::list_reply(&imp, vec![None; imp.bodies.len()], judged, super::PROTOCOL, &text);
            reply["solids"][0].clone()
        };
        let skipped = solid(false);
        assert_eq!(skipped["judged"], serde_json::json!(false));
        assert!(skipped["acceptable"].is_null());
        assert!(skipped.get("hand_over").is_none() && skipped.get("checks").is_none() && skipped.get("hand_over_gap_mm").is_none());
        let judged = solid(true);
        assert!(judged.get("judged").is_none(), "a judged solid has no judged key: {judged}");
    }

    #[test]
    fn the_report_read_gives_what_the_kernel_s_failing_check_gives() {
        use solidcraft_kernel as kernel;
        // U7's box with its vertex moved 0.2 mm off its three lines: SMLib fails it on two tests, one twice
        let text = u7_box("20.2", 0.0);
        let sha = super::sha256_hex(text.as_bytes());
        let read = super::read_whole(&text, &sha, None).ok().expect("read");
        let body = &read.bodies[0].body;
        let v = kernel::validity(body);
        let read_back = super::failure_of(&v).expect("a report");
        assert!(read_back.is_some());
        assert_eq!(read_back, kernel::failing_check(body).ok().flatten());
    }

    #[test]
    fn a_printed_test_splits_into_class_number_name_and_label() {
        let printed = "SmBrep::Test #2 Bad Gap: Edge/Vertex gap across Edgeuse end larger than tol";
        assert_eq!(
            super::test_parts(printed),
            Some(("SmBrep", 2, "Bad Gap", "Bad Gap: Edge/Vertex gap across Edgeuse end larger than tol"))
        );
        assert_eq!(super::test_parts("SmBrep: no test here"), None);
        assert_eq!(super::test_parts("SmBrep::Test #x Bad Gap: y"), None);
    }

    #[test]
    fn only_listed_tests_by_class_number_and_name_are_accepted_in_the_listed_order() {
        let t = |s: &str, n: usize| (s.to_string(), n);
        let curve = "SmBSplineCurve::Test #14 Bad CurveCusp: 3D BSplineCurve Warning: Extremely small radius of curvature";
        let gap = "SmBrep::Test #1 Bad Gap: Vertex/Face gap across Edgeuse start larger than tol";
        let tests = super::accepted_tests(&[t(curve, 3), t(gap, 2)]).expect("both are listed");
        assert_eq!(tests.len(), 2);
        assert_eq!((tests[0]["class"].as_str(), tests[0]["number"].as_u64(), tests[0]["count"].as_u64()), (Some("SmBrep"), Some(1), Some(2)));
        assert_eq!(tests[1]["label"].as_str(), Some(curve.split_once("#14 ").unwrap().1));
        // A test outside the list (SmBrep #5, a tolerance test) refuses the whole solid.
        let tolerance = "SmBrep::Test #5 Tolerance: Face tolerance relative to brep tolerance";
        assert_eq!(super::accepted_tests(&[t(gap, 1), t(tolerance, 1)]), None);
        // A listed class and number under another name is another test.
        assert_eq!(super::accepted_tests(&[t("SmBrep::Test #2 Tolerance: Edge tolerance relative to brep tolerance", 1)]), None);
        // A listed number under its name in another class.
        assert_eq!(super::accepted_tests(&[t("SmFace::Test #0 Bad Gap: x", 1)]), None);
        assert_eq!(super::accepted_tests(&[]), None);
    }

    #[test]
    fn a_planar_loop_is_planar_in_any_order() {
        let mut p = rectangle(1.0);
        assert!(planar(&p));
        // the sides' samples interleaved, as a search over unoriented edges may give them
        p.sort_by(|a, b| (a[0] + 7.0 * a[1]).total_cmp(&(b[0] + 7.0 * b[1])));
        assert!(planar(&p));
        p.reverse();
        assert!(planar(&p));
    }

    #[test]
    fn a_point_off_the_plane_by_more_than_1e_6_of_the_size_is_not_planar() {
        // size: the farthest point from the centroid, sqrt(10^2 + 5^2) = 11.18 mm
        let mut p = rectangle(1.0);
        p[7][2] += 2e-5;
        assert!(!planar(&p));
        let mut p = rectangle(1.0);
        p[7][2] += 5e-6;
        assert!(planar(&p));
    }

    #[test]
    fn a_solid_imported_again_is_read_once() {
        let text = include_str!("../../tests/simcase/data/cad_step/nist/nist_ftc_11_asme1_rb.stp");
        let mut reads = super::Reads::default();
        let mut count = 0;
        for (file, analytic, open_ok, accept) in [
            ("file1", false, false, false), ("file1", false, false, false), ("file2", false, false, false), ("file1", false, true, false),
            ("file1", true, false, false), ("file1", false, false, false), ("file1", true, false, false), ("file1", false, false, true),
            ("file1", false, false, true),
        ] {
            let solid = reads.import(file, 189, &[0], analytic, open_ok, accept, |solids| {
                count += 1;
                super::import_file(text, 189, &[0], analytic, open_ok, accept, solids)
            });
            let Ok((solid, surfaces)) = solid else { panic!("refused") };
            assert_eq!((solid.face_origin.len(), surfaces.is_some()), (6, analytic));
        }
        assert_eq!(count, 5); // one for each file and option
    }

    #[test]
    fn the_units_of_a_file_are_read_once_and_are_those_each_solid_has() {
        let text = include_str!("../../tests/simcase/data/cad_step/two_solids.step");
        // an SI prefix that does not exist, for every solid
        let broken = text.replace(".MILLI.,.METRE.", ".MILI.,.METRE.");
        assert!(broken != text);
        for text in [text, &broken] {
            let sha = super::sha256_hex(text.as_bytes());
            let file = super::units::Units::read(text).unwrap();
            let items: Vec<u64> = super::read_whole(text, &sha, None).ok().unwrap().bodies.iter().map(|b| b.source_item).collect();
            assert!(items.len() == 2);
            for item in items {
                let alone = match file.of(item) {
                    super::units::Unit::Unreadable(why) => Some(why),
                    _ => None,
                };
                assert_eq!(alone.is_some(), text == broken);
                assert_eq!(super::unit_unreadable(text, &sha, item), alone);
            }
            assert_eq!(super::unit_unreadable(text, &sha, u64::MAX), None);
            assert_eq!(super::UNREADABLE.lock().unwrap().iter().filter(|(s, _)| *s == sha).count(), 1);
        }
    }

    #[test]
    fn what_is_made_of_a_text_is_made_once_and_a_failure_is_not_kept() {
        static MADE: super::PerText<usize> = super::PerText::new();
        let count = std::cell::Cell::new(0);
        let length = |t: &str| {
            count.set(count.get() + 1);
            if t.is_empty() { Err(()) } else { Ok(t.len()) }
        };
        for (text, made, calls) in [("one", Ok(3), 1), ("one", Ok(3), 1), ("", Err(()), 2), ("", Err(()), 3), ("three", Ok(5), 4), ("one", Ok(3), 4)] {
            assert_eq!((MADE.get(text, length).map(|n| *n), count.get()), (made, calls));
        }
    }

    #[test]
    fn only_a_verdict_on_the_solid_is_kept() {
        let refused = |reason: &str, message: &str| super::refused(reason, message, serde_json::json!({}));
        assert!(super::verdict(&refused("invalid", "SMLib check: 1 failed tests")) && super::verdict(&refused("open", "not closed")));
        for reason in ["read", "empty", "item", "units", "unmeasured", "nonmanifold"] {
            assert!(!super::verdict(&refused(reason, "")), "{reason}");
        }
        assert!(!super::verdict(&refused("invalid", "kernel internal error: a panic")));
        assert!(!super::verdict(&super::Error::new("CAD_WORKER", "", "stopped")));
        super::unsure();
        assert!(!super::verdict(&refused("invalid", "SMLib check: 1 failed tests")));
        super::UNSURE.store(false, std::sync::atomic::Ordering::Relaxed);
    }

    #[test]
    fn a_whole_read_is_held_for_the_request_without_a_cache() {
        // over 1 MiB of text, which the kernel does not keep by itself
        let text = include_str!("../../tests/simcase/data/cad_step/nist/nist_ftc_11_asme1_rb.stp");
        let text = text.replacen("DATA;", &format!("DATA;\n/* {} */", "x".repeat(1 << 20)), 1);
        let sha = super::sha256_hex(text.as_bytes());
        assert!(super::held(&sha).is_none());
        let first = super::read_whole(&text, &sha, None).ok().unwrap();
        let second = super::read_whole(&text, &sha, None).ok().unwrap();
        assert!(std::sync::Arc::ptr_eq(&first, &second) && super::held(&sha).is_some());
    }

    #[test]
    fn the_cache_directory_is_trimmed_to_its_limit_oldest_first() {
        let dir = std::env::temp_dir().join(format!("openphysics-trim-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let name = |k: usize| format!("{k:064x}");
        let mut all = vec![format!("{}.model.json", name(1)), format!("{}.slots.json", name(2)), name(3), "notes.txt".to_string()];
        for (k, file) in all.iter().enumerate() {
            std::fs::write(dir.join(file), [0u8; 100]).unwrap();
            let when = std::time::SystemTime::UNIX_EPOCH + std::time::Duration::from_secs(1000 + k as u64);
            std::fs::File::options().write(true).open(dir.join(file)).unwrap().set_modified(when).unwrap();
        }
        let left = || {
            let mut names: Vec<String> = std::fs::read_dir(&dir).unwrap().map(|f| f.unwrap().file_name().into_string().unwrap()).collect();
            names.sort();
            names
        };
        super::trim(&dir, 300, 300);
        all.sort();
        assert_eq!(left(), all); // at the limit: nothing removed, and a file of another name is not counted
        super::trim(&dir, 150, 150);
        assert_eq!(left(), [name(3), "notes.txt".to_string()]);
        // a kept defeature counts, and goes in its turn; another file of that beginning does not
        let kept = [format!("defeature-{}.bin", name(4)), format!("defeature-{}.bin", name(5)), "defeature-notes.txt".to_string()];
        for (k, file) in kept.iter().enumerate() {
            std::fs::write(dir.join(file), [0u8; 100]).unwrap();
            let when = std::time::SystemTime::UNIX_EPOCH + std::time::Duration::from_secs(2000 + k as u64);
            std::fs::File::options().write(true).open(dir.join(file)).unwrap().set_modified(when).unwrap();
        }
        super::trim(&dir, 300, 300);
        assert_eq!(left().len(), 5); // at the limit
        super::trim(&dir, 200, 200);
        assert_eq!(left(), [kept[0].clone(), kept[1].clone(), kept[2].clone(), "notes.txt".to_string()]);
        super::trim(&dir, 150, 150);
        assert_eq!(left(), [kept[1].clone(), kept[2].clone(), "notes.txt".to_string()]);
        // the files of replays past their own limit go first, oldest first, although an import is older
        let made = [format!("{}.model.json", name(6)), format!("{}.plc.json", name(7)), format!("{}.model.json", name(8))];
        for (k, file) in made.iter().enumerate() {
            std::fs::write(dir.join(file), [0u8; 100]).unwrap();
            let when = std::time::SystemTime::UNIX_EPOCH + std::time::Duration::from_secs(3000 + k as u64);
            std::fs::File::options().write(true).open(dir.join(file)).unwrap().set_modified(when).unwrap();
        }
        super::trim(&dir, 1000, 250);
        assert_eq!(left(), [made[1].clone(), made[2].clone(), kept[1].clone(), kept[2].clone(), "notes.txt".to_string()]);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn a_gap_estimate_rounds_up_to_a_micrometre() {
        use super::round_up_gap;
        assert_eq!(round_up_gap(0.009999999999999787), 0.01);
        assert_eq!(round_up_gap(0.5), 0.5);
        assert!((round_up_gap(0.05000000000000071) - 0.050001).abs() < 1e-15);
        for g in [1e-7, 0.0123456789, 0.25, 0.999999, 1.0] {
            let r = round_up_gap(g);
            assert!(r >= g && r - g <= 1e-6 + 1e-15, "{g} -> {r}");
        }
    }

    #[test]
    fn a_small_loop_is_held_to_1e_6_of_its_own_size() {
        // a 0.02 x 0.01 mm loop: 1e-6 of its size is about 1.1e-8 mm, not 1e-6 mm
        let mut p = rectangle(0.001);
        assert!(planar(&p));
        p[7][2] += 1e-7;
        assert!(!planar(&p));
    }

    #[test]
    fn a_body_the_import_checked_is_not_checked_by_smlib_again() {
        let (run, made) = checks_of(&u7_box("20.0", 0.0));
        assert!(made.is_ok(), "{made:?}");
        assert_eq!(run, [("import", true)]);
    }

    #[test]
    fn a_body_the_vertex_snap_moved_is_checked_whole_again() {
        // The import's check found the vertex off its edges, so the import's body is checked
        // whole too; the snapped body is a new one.
        let (run, made) = checks_of(&u7_box("20.0009", 0.0));
        let made = made.expect("the snapped box");
        assert_eq!(made["moved_vertices"], 1);
        assert_eq!(run, [("import", false), ("snap", false)]);
    }

    #[test]
    fn a_body_the_repair_changed_is_checked_whole_again() {
        // 0.0011 mm off is past the snap's gap: the kernel's repair runs, and SMLib's check of
        // what it made is the refusal's.
        let (run, made) = checks_of(&u7_box("20.0011", 0.0));
        assert_eq!(run, [("import", false), ("repair", false)]);
        let refusal = made.expect_err("the box stays invalid");
        assert!(refusal.contains("SMLib check: 1 failed tests") && refusal.contains("\"smlib\""), "{refusal}");
    }
}

