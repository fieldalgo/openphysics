// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! The reply of a `--plc` replay, kept in the import cache for the next run on the same geometry.
//!
//! A run on a mesh that Studio still has asks for the meshing input again: the mesh is found by it.
//! Changing a material, a load or a study changes nothing the replay makes, so the replay of the
//! commands, the contacts between the bodies and the sampling of their faces give the same reply. It is
//! kept under everything it follows from ([`geometry_key`], [`MeshInput::of`]). The worker still reads and
//! checks the whole document each time, and writes the document's own fixed temperatures into the kept
//! reply, so the reply is the same to the byte with and without the cache.
use super::{FixedTemperature, PROTOCOL, plc, step};
use serde_json::{Value, json};
use std::collections::HashMap;

/// The first bytes of an entry, before the checksum of the rest.
const MAGIC: &str = "openphysics mesh input 1\n";

/// The keys of a document that no `--plc` replay reads into its reply, beside the fixed temperatures that
/// [`put_conditions`] writes and the sizes of the `mesh_size` conditions' faces, which [`geometry`] adds: the name, the
/// next ID, and what the mesh, the solve and the studies read. Every
/// other key of the document counts, one added later included.
const NOT_GEOMETRY: [&str; 7] = ["name", "next_id", "materials", "bodies", "interfaces", "conditions", "studies"];

fn without(mut value: Value, keys: &[&str]) -> Value {
    if let Some(entry) = value.as_object_mut() {
        entry.retain(|k, _| !keys.contains(&k.as_str()));
    }
    value
}

/// `list` of `holder`, each entry without `keys`.
fn thin(holder: &mut Value, list: &str, keys: &[&str]) {
    for entry in holder.get_mut(list).and_then(Value::as_array_mut).into_iter().flatten() {
        *entry = without(entry.take(), keys);
    }
}

/// A part document's or a part definition's files without their names and text (the text's SHA-256 and size
/// are checked against it when the document is read), and its imports without the name and the appearance
/// that Studio shows (cad_document_v16.md section 4.1).
fn thin_part(part: &mut Value) {
    thin(part, "files", &["name", "text"]);
    for command in part.get_mut("commands").and_then(Value::as_array_mut).into_iter().flatten() {
        if command["op"] == json!("import") {
            *command = without(command.take(), &["name", "appearance"]);
        }
    }
}

/// What of a checked, upgraded document decides the reply of its `--plc` replay but for the fixed
/// temperatures.
#[cfg(test)]
fn geometry(doc: &Value) -> Value {
    with_sizes(shape(doc), doc)
}

/// [`geometry`] without the sizes: what decides the model before any of its faces is sampled (model.rs).
fn shape(doc: &Value) -> Value {
    let mut parts = doc.clone();
    // the text can be megabytes: dropped before anything else is copied again
    thin_part(&mut parts);
    let mut out = without(parts, &NOT_GEOMETRY);
    for part in out.get_mut("parts").and_then(Value::as_array_mut).into_iter().flatten() {
        thin_part(part);
        *part = without(part.take(), &["name", "next_id"]);
    }
    // an instance's name and its source (version 16 section 4.2.4) are not geometry
    thin(&mut out, "instances", &["name", "source"]);
    out
}

fn with_sizes(mut out: Value, doc: &Value) -> Value {
    // the size of each face of a `mesh_size` condition is what its faces are sampled to (section 23); the conditions'
    // own grouping, names and order are not. A document without one keeps the key it had.
    let mut sizes: Vec<(String, String)> = Vec::new();
    for c in doc["conditions"].as_array().into_iter().flatten().filter(|c| c["kind"] == json!("mesh_size")) {
        sizes.extend(c["faces"].as_array().into_iter().flatten().filter_map(Value::as_str).map(|f| (f.to_string(), c["size"].to_string())));
    }
    if let (false, Some(entry)) = (sizes.is_empty(), out.as_object_mut()) {
        sizes.sort();
        entry.insert("mesh_sizes".into(), json!(sizes));
    }
    out
}

/// The keys of a document's geometry.
#[derive(Clone)]
pub struct Keys {
    /// The SHA-256 of [`geometry`].
    geometry: String,
    /// The SHA-256 of [`shape`].
    shape: String,
}

/// `None`, and nothing is kept, without a cache.
pub fn keys(doc: &Value) -> Option<Keys> {
    std::env::var_os("OPENPHYSICS_CAD_STEP_CACHE")?;
    let hash = |v: &Value| step::sha256_hex(v.to_string().as_bytes());
    let shape = shape(doc);
    Some(Keys { shape: hash(&shape), geometry: hash(&with_sizes(shape, doc)) })
}

/// The name of an entry of `kind` for the geometry `key` and a request (`asked`, as Rust prints it: every field, each
/// number to the bit; `faces`, `--face-geometry`): with the kernel, the reply protocol, this worker's own sources (build.py) and
/// the kind of machine it was built for. `None` for a worker built without the hash of its sources.
fn entry_name(key: &str, asked: String, faces: bool, kind: &str) -> Option<String> {
    let sources = option_env!("OPENPHYSICS_CAD_WORKER_SOURCES")?;
    let machine = [std::env::consts::ARCH, std::env::consts::OS];
    let all = json!([sources, env!("SOLIDCRAFT_REVISION"), machine, PROTOCOL, asked, faces, key]);
    Some(format!("{}.{kind}.json", step::sha256_hex(all.to_string().as_bytes())))
}

/// The request part of a `--plc` entry's name: the request as Rust prints it, and for a document with pairs in contact
/// (protocol 12, whose replies carry those pairs' surfaces) the pairs in name order after it. A document without one
/// names its entry as before, and two documents that differ in a pair's state keep apart.
fn asked(request: &plc::Request, pairs: Option<&std::collections::BTreeSet<(String, String)>>) -> String {
    match pairs {
        Some(pairs) if !pairs.is_empty() => format!("{request:?} contact {pairs:?}"),
        _ => format!("{request:?}"),
    }
}

fn faces_asked() -> bool {
    super::placement::FACE_GEOMETRY.load(std::sync::atomic::Ordering::Relaxed)
}

/// Where the model of this geometry is kept ([`super::model::Place::of`]).
pub fn model_entry(keys: Option<&Keys>) -> Option<(std::path::PathBuf, String)> {
    let name = entry_name(&keys?.shape, "model".into(), false, "model")?;
    Some((step::cache()?, name))
}

/// Where the reply of this request is kept.
pub struct MeshInput {
    dir: std::path::PathBuf,
    name: String,
}

impl MeshInput {
    /// The entry of a `--plc` request on a geometry, with all its options ([`entry_name`]). `None` for another request,
    /// without a cache, or for a worker built without the hash of its sources.
    pub fn of(keys: Option<&Keys>, request: Option<&plc::Request>) -> Option<MeshInput> {
        let (keys, request) = (keys?, request?);
        let pairs = super::placement::CONTACT_PAIRS.get();
        let name = entry_name(&keys.geometry, asked(request, pairs), faces_asked(), "plc")?;
        Some(MeshInput { dir: step::cache()?, name })
    }

    /// The reply kept for this request with the document's conditions, or `None`: no entry, one that does not
    /// check out, or a condition on a face the model does not have, which the replay then refuses.
    pub fn take(&self, fixed: &[FixedTemperature], others: &[String]) -> Option<Value> {
        let bytes = step::cache_get(&self.dir, &self.name)?;
        put_conditions(read(&bytes)?, fixed, others)
    }

    /// Keep `reply`, written with the rest of the request's cache at its end and within its budget
    /// (`step::commit_cache`): only a model that has a meshing input, only when nothing was cut short for
    /// time, and only if `take` would give it back to the byte.
    pub fn keep(&self, reply: &Value, fixed: &[FixedTemperature], others: &[String]) {
        if reply["ok"] != json!(true) || reply.get("plc").is_none() || step::is_unsure() {
            return;
        }
        let entry = sealed(MAGIC, cleared(reply.clone()).to_string().as_bytes());
        let back = read(&entry).and_then(|r| put_conditions(r, fixed, others));
        if back.is_some_and(|b| b.to_string() == reply.to_string()) {
            step::cache_put(&self.dir, &self.name, entry);
        }
    }
}

/// An entry: the magic, the SHA-256 of the rest, the text.
pub fn sealed(magic: &str, text: &[u8]) -> Vec<u8> {
    [magic.as_bytes(), step::sha256_hex(text).as_bytes(), text].concat()
}

/// The text of an entry, or `None` for one that was cut short or changed.
pub fn opened<'a>(magic: &str, entry: &'a [u8]) -> Option<&'a [u8]> {
    let rest = entry.strip_prefix(magic.as_bytes())?;
    let (sum, text) = (rest.get(..64)?, rest.get(64..)?);
    (sum == step::sha256_hex(text).as_bytes()).then_some(text)
}

/// The reply of an entry.
fn read(entry: &[u8]) -> Option<Value> {
    serde_json::from_slice(opened(MAGIC, entry)?).ok()
}

fn rows(reply: &mut Value) -> impl Iterator<Item = &mut Value> {
    let bodies = reply.get_mut("bodies").and_then(Value::as_array_mut).into_iter().flatten();
    bodies.flat_map(|b| b.get_mut("face_table").and_then(Value::as_array_mut).into_iter().flatten())
}

/// A reply without the document's fixed temperatures.
pub fn cleared(mut reply: Value) -> Value {
    reply["prescribed_temperature"] = json!({});
    for row in rows(&mut reply) {
        row["kelvin"] = Value::Null;
    }
    reply
}

/// The reply with the fixed temperatures: in `prescribed_temperature`, and in the row of every face of that
/// reference (a group's names several), as faces.rs `model_faces` and placement.rs give them. `None` when a
/// condition names a face twice or one that no row has.
pub fn put_conditions(mut reply: Value, fixed: &[FixedTemperature], others: &[String]) -> Option<Value> {
    let mut kelvin: HashMap<&str, (f64, bool)> = HashMap::new();
    for c in fixed {
        if kelvin.insert(&c.face, (c.kelvin, false)).is_some() {
            return None;
        }
    }
    let mut missing: std::collections::HashSet<&str> = others.iter().map(String::as_str).collect();
    for row in rows(&mut reply) {
        let Some(reference) = row["reference"].as_str() else { continue };
        missing.remove(reference);
        if let Some((k, found)) = kelvin.get_mut(reference) {
            *found = true;
            row["kelvin"] = json!(*k);
        }
    }
    if !missing.is_empty() || kelvin.values().any(|(_, found)| !found) {
        return None;
    }
    reply["prescribed_temperature"] = Value::Object(fixed.iter().map(|c| (c.face.clone(), json!(format!("{} K", c.kelvin)))).collect());
    Some(reply)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_document_without_a_pair_in_contact_names_its_entry_as_before_and_the_pairs_keep_the_others_apart() {
        let request = &plc::Request::parse(["--plc".to_string(), "--h-mm=2.0".to_string()]).unwrap().unwrap()[0];
        let before = format!("{request:?}");
        assert_eq!(asked(request, None), before);
        assert_eq!(asked(request, Some(&Default::default())), before);
        let pairs = |list: &[(&str, &str)]| -> std::collections::BTreeSet<(String, String)> {
            list.iter().map(|(a, b)| (a.to_string(), b.to_string())).collect()
        };
        let one = asked(request, Some(&pairs(&[("body3", "body8")])));
        assert_ne!(one, before);
        assert_ne!(one, asked(request, Some(&pairs(&[("body3", "body9")]))));
        // the pairs in name order: the order of the interfaces does not count
        let two = pairs(&[("body3", "body8"), ("body13", "body3")]);
        assert_eq!(asked(request, Some(&two)), asked(request, Some(&pairs(&[("body13", "body3"), ("body3", "body8")]))));
    }

    fn document() -> Value {
        json!({"format": "openphysics-cad", "version": 16, "name": "p", "unit": "mm", "next_id": 9,
            "files": [{"id": "file1", "name": "a.step", "sha256": "00", "bytes": 3, "text": "abc"}],
            "workplanes": [], "materials": [{"id": "m"}], "bodies": [{"body": "body3", "mesh_size": 1.0}],
            "interfaces": [], "conditions": [], "studies": [],
            "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": 7, "occurrence": [0],
                "name": "lid", "appearance": {"color": "#ffffff"}},
                {"op": "fillet", "id": "fillet4", "body": "body3", "radius": 1.0, "edges": []}]})
    }

    #[test]
    fn the_key_leaves_out_what_the_reply_does_not_follow_from_and_nothing_else() {
        let same = geometry(&document());
        let at = |pointer: &str, value: Value| {
            let mut doc = document();
            *doc.pointer_mut(pointer).unwrap() = value;
            geometry(&doc)
        };
        for (pointer, value) in [
            ("/name", json!("q")), ("/next_id", json!(12)), ("/materials", json!([])), ("/bodies", json!([])),
            ("/interfaces", json!([1])), ("/conditions", json!([1])), ("/studies", json!([1])),
            ("/files/0/name", json!("b.step")), ("/files/0/text", json!("xyz")),
            ("/commands/0/name", json!("base")), ("/commands/0/appearance", json!({"color": "#000000"})),
        ] {
            assert_eq!(at(pointer, value), same, "{pointer}");
        }
        for (pointer, value) in [
            ("/version", json!(15)), ("/unit", json!("m")), ("/files/0/id", json!("file8")), ("/files/0/sha256", json!("01")),
            ("/workplanes", json!([1])), ("/commands/0/item", json!(8)), ("/commands/0/occurrence", json!([1])),
            ("/commands/0/id", json!("import5")), ("/commands/1/radius", json!(1.0000000000000002)), ("/commands", json!([])),
        ] {
            assert_ne!(at(pointer, value), same, "{pointer}");
        }
        // a key this file does not know counts, in the document and in a command
        let mut doc = document();
        doc["later"] = json!(1);
        assert_ne!(geometry(&doc), same);
        let mut doc = document();
        doc["commands"][0]["accept"] = json!("kernel_check");
        assert_ne!(geometry(&doc), same);
        // the size of a `mesh_size` condition's faces counts, each face's; the other conditions, and how the faces are
        // grouped and named, do not
        let sized = |conditions: Value| {
            let mut doc = document();
            doc["conditions"] = conditions;
            geometry(&doc)
        };
        let size = |id: &str, size: f64, faces: &[&str]| json!({"id": id, "kind": "mesh_size", "size": size, "faces": faces, "unresolved": []});
        let one = sized(json!([size("c1", 0.5, &["a", "b"])]));
        assert_ne!(one, same);
        assert_eq!(shape(&{ let mut doc = document(); doc["conditions"] = json!([size("c1", 0.5, &["a", "b"])]); doc }), same);
        assert_eq!(sized(json!([size("c7", 0.5, &["b"]), {"id": "c8", "kind": "fixed_temperature", "kelvin": 300, "faces": ["d"]}, size("c9", 0.5, &["a"])])), one);
        for other in [
            json!([size("c1", 0.25, &["a", "b"])]),
            json!([size("c1", 0.5000000000000001, &["a", "b"])]),
            json!([size("c1", 0.5, &["a"])]),
            json!([size("c1", 0.5, &["a", "c"])]),
            json!([size("c1", 0.5, &["a"]), size("c2", 0.25, &["b"])]),
        ] {
            assert_ne!(sized(other), one);
        }
        // only an import's name is display: another command's is kept
        let mut doc = document();
        doc["commands"][1]["name"] = json!("round");
        assert_ne!(geometry(&doc), same);
    }

    #[test]
    fn an_entry_cut_short_or_changed_is_not_used() {
        let reply = json!({"ok": true, "plc": {"x": 0.1}, "bodies": []});
        let entry = sealed(MAGIC, reply.to_string().as_bytes());
        assert_eq!(read(&entry), Some(reply));
        assert_eq!(opened("openphysics model 1\n", &entry), None);
        for n in [0, 10, MAGIC.len(), MAGIC.len() + 64, entry.len() - 1] {
            assert_eq!(read(&entry[..n]), None, "{n}");
        }
        for at in [0, MAGIC.len(), MAGIC.len() + 64, entry.len() - 3] {
            let mut bad = entry.clone();
            bad[at] ^= 1;
            assert_eq!(read(&bad), None, "{at}");
        }
    }

    #[test]
    fn the_conditions_go_on_the_kept_reply_or_the_replay_answers() {
        let table = |a: Value, b: Value| json!({"bodies": [{"face_table": [{"reference": "g", "kelvin": a}, {"reference": "g", "kelvin": a},
            {"reference": "h", "kelvin": b}, {"reference": null, "kelvin": null}]}]});
        let fixed = |list: &[(&str, f64)]| -> Vec<FixedTemperature> {
            list.iter().map(|(f, k)| FixedTemperature { face: f.to_string(), kelvin: *k }).collect()
        };
        let mut want = table(json!(300.5), Value::Null);
        want["prescribed_temperature"] = json!({"g": "300.5 K"});
        let empty = cleared(want.clone());
        assert_eq!(empty["prescribed_temperature"], json!({}));
        assert_eq!(put_conditions(empty.clone(), &fixed(&[("g", 300.5)]), &["h".into()]), Some(want));
        for (f, o) in [(fixed(&[("x", 300.)]), vec![]), (vec![], vec!["x".to_string()]), (fixed(&[("g", 300.), ("g", 300.)]), vec![])] {
            assert_eq!(put_conditions(empty.clone(), &f, &o), None);
        }
    }
}
