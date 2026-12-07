// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! CAD document version 4 (docs/packages/simcase/cad_document_v4.md): the input types, the
//! in-memory upgrade of versions 1-3 and the document checks with a refusal code and a JSON
//! pointer. Mirrors workspace-cad-schema.mjs.
use serde::Deserialize;
use serde_json::{Map, Value, json};
use std::collections::{HashMap, HashSet};

pub const VERSION: u64 = 4;
const MAX_SAFE: u64 = (1 << 53) - 1;

#[derive(Debug)]
pub struct Error {
    pub code: &'static str,
    pub message: String,
    pub path: Option<String>,
}
/// The worker's single refusal type: a stable code, an English sentence and, for a document
/// error, a JSON pointer.
impl Error {
    pub fn new(code: &'static str, path: impl Into<String>, message: impl Into<String>) -> Self {
        Error {
            code,
            message: message.into(),
            path: Some(path.into()),
        }
    }
    /// A refusal that points at no part of the document.
    #[allow(dead_code)]
    pub fn coded(code: &'static str, message: impl Into<String>) -> Self {
        Error {
            code,
            message: message.into(),
            path: None,
        }
    }
    /// The reply line: {"ok": false, "code", "refused", "path"?}.
    pub fn reply(&self) -> Value {
        let mut reply = json!({"ok":false,"code":self.code,"refused":self.message});
        if let Some(path) = self.path.as_ref().filter(|p| !p.is_empty()) {
            reply["path"] = json!(path);
        }
        reply
    }
}
/// Refuse with a code unless `ok`.
#[allow(dead_code)]
pub fn check(ok: bool, code: &'static str, message: &str) -> Result<()> {
    if ok {
        Ok(())
    } else {
        Err(Error::coded(code, message))
    }
}
/// A kernel or replay refusal without a more specific code yet.
impl From<&str> for Error {
    fn from(message: &str) -> Self {
        Error {
            code: "CAD_REPLAY",
            message: message.into(),
            path: None,
        }
    }
}
impl From<String> for Error {
    fn from(message: String) -> Self {
        Error {
            code: "CAD_REPLAY",
            message,
            path: None,
        }
    }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Document {
    #[allow(dead_code)]
    pub format: String,
    #[allow(dead_code)]
    pub version: u64,
    pub name: String,
    pub unit: String,
    #[allow(dead_code)]
    pub next_id: u64,
    #[allow(dead_code)]
    pub workplanes: Vec<Workplane>,
    pub commands: Vec<Command>,
    pub conditions: Vec<Condition>,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Workplane {
    #[allow(dead_code)]
    pub id: String,
    #[allow(dead_code)]
    pub origin: [f64; 3],
    #[allow(dead_code)]
    pub x_axis: [f64; 3],
    #[allow(dead_code)]
    pub normal: [f64; 3],
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Condition {
    #[allow(dead_code)]
    pub id: String,
    #[allow(dead_code)]
    pub kind: String,
    pub kelvin: f64,
    pub faces: Vec<String>,
    pub unresolved: Vec<Unresolved>,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Unresolved {
    pub face: String,
    #[allow(dead_code)]
    pub reason: String,
    pub candidates: Vec<String>,
}
#[derive(Deserialize)]
#[serde(tag = "op", rename_all = "snake_case", deny_unknown_fields)]
pub enum Command {
    Sketch {
        id: String,
        plane: String,
        points: Vec<Point>,
        lines: Vec<Line>,
        constraints: Vec<Rule>,
    },
    SplitSide {
        #[allow(dead_code)]
        id: String,
        line: String,
        children: [String; 2],
    },
    Extrude {
        id: String,
        sketch: String,
        body: String,
        depth: f64,
    },
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Point {
    pub id: String,
    pub xy: [f64; 2],
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Line {
    pub id: String,
    pub start: String,
    pub end: String,
}
#[derive(Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Rule {
    Fixed { id: String, point: String },
    Origin { id: String, point: String },
    Horizontal { id: String, line: String },
    Vertical { id: String, line: String },
    Length { id: String, line: String, value: f64 },
}

/// Exact millimetres per document unit.
pub fn unit_scale(unit: &str) -> Option<f64> {
    match unit {
        "mm" => Some(1.),
        "cm" => Some(10.),
        "m" => Some(1000.),
        "in" => Some(25.4),
        _ => None,
    }
}

type Result<T> = std::result::Result<T, Error>;
fn schema(path: &str) -> Error {
    Error::new(
        "CAD_SCHEMA",
        path,
        "The CAD document has an unknown, missing or wrongly typed entry.",
    )
}
fn key(path: &str, k: &str) -> String {
    format!("{path}/{}", k.replace('~', "~0").replace('/', "~1"))
}
fn object<'a>(
    v: &'a Value,
    path: &str,
    required: &[&str],
    optional: &[&str],
) -> Result<&'a Map<String, Value>> {
    let map = v.as_object().ok_or_else(|| schema(path))?;
    for k in map.keys() {
        if !required.contains(&k.as_str()) && !optional.contains(&k.as_str()) {
            return Err(Error::new(
                "CAD_SCHEMA",
                key(path, k),
                format!("Unknown key {k:?} in the CAD document."),
            ));
        }
    }
    for k in required {
        if !map.contains_key(*k) {
            return Err(Error::new(
                "CAD_SCHEMA",
                key(path, k),
                format!("Missing key {k:?} in the CAD document."),
            ));
        }
    }
    Ok(map)
}
fn list<'a>(v: &'a Value, path: &str, max: usize) -> Result<&'a Vec<Value>> {
    v.as_array()
        .filter(|a| a.len() <= max)
        .ok_or_else(|| schema(path))
}
fn text<'a>(v: &'a Value, path: &str) -> Result<&'a str> {
    v.as_str().ok_or_else(|| schema(path))
}
fn number(v: &Value, path: &str) -> Result<f64> {
    v.as_f64().ok_or_else(|| schema(path))
}
fn vector(v: &Value, path: &str, n: usize) -> Result<Vec<f64>> {
    let a = list(v, path, n)?;
    if a.len() != n {
        return Err(schema(path));
    }
    a.iter()
        .enumerate()
        .map(|(i, x)| number(x, &format!("{path}/{i}")))
        .collect()
}

const REASONS: [&str; 3] = ["split", "merge", "deleted"];
fn rule_keys(kind: &str) -> Option<&'static [&'static str]> {
    Some(match kind {
        "fixed" | "origin" => &["id", "kind", "point"],
        "horizontal" | "vertical" => &["id", "kind", "line"],
        "length" => &["id", "kind", "line", "value"],
        _ => return None,
    })
}
fn op_keys(op: &str, legacy: bool) -> Option<&'static [&'static str]> {
    Some(match (op, legacy) {
        ("sketch", _) => &["op", "id", "plane", "points", "lines", "constraints"],
        ("extrude", _) => &["op", "id", "sketch", "body", "depth"],
        ("split_side", true) => &["op", "line", "children"],
        ("split_side", false) => &["op", "id", "line", "children"],
        ("set_dimension", true) => &["op", "target", "value"],
        _ => return None,
    })
}

fn check_commands(v: &Value, legacy: bool) -> Result<()> {
    for (i, c) in list(v, "/commands", 128)?.iter().enumerate() {
        let path = format!("/commands/{i}");
        let op = c.get("op").and_then(Value::as_str).unwrap_or("");
        let keys = op_keys(op, legacy).ok_or_else(|| {
            Error::new(
                "CAD_SCHEMA",
                format!("{path}/op"),
                format!("Unknown CAD command {op:?}."),
            )
        })?;
        let map = object(c, &path, keys, &[])?;
        for k in ["id", "plane", "sketch", "body", "line", "target"] {
            if let Some(x) = map.get(k) {
                text(x, &key(&path, k))?;
            }
        }
        match op {
            "sketch" => {
                for (j, p) in list(&map["points"], &format!("{path}/points"), 64)?
                    .iter()
                    .enumerate()
                {
                    let q = format!("{path}/points/{j}");
                    let p = object(p, &q, &["id", "xy"], &[])?;
                    text(&p["id"], &format!("{q}/id"))?;
                    vector(&p["xy"], &format!("{q}/xy"), 2)?;
                }
                for (j, l) in list(&map["lines"], &format!("{path}/lines"), 64)?
                    .iter()
                    .enumerate()
                {
                    let q = format!("{path}/lines/{j}");
                    let l = object(l, &q, &["id", "start", "end"], &[])?;
                    for k in ["id", "start", "end"] {
                        text(&l[k], &format!("{q}/{k}"))?;
                    }
                }
                for (j, r) in list(&map["constraints"], &format!("{path}/constraints"), 192)?
                    .iter()
                    .enumerate()
                {
                    let q = format!("{path}/constraints/{j}");
                    let kind = r.get("kind").and_then(Value::as_str).unwrap_or("");
                    let keys = rule_keys(kind).ok_or_else(|| {
                        Error::new(
                            "CAD_SCHEMA",
                            format!("{q}/kind"),
                            format!("Unknown CAD constraint {kind:?}."),
                        )
                    })?;
                    let r = object(r, &q, keys, &[])?;
                    for k in ["id", "point", "line"] {
                        if let Some(x) = r.get(k) {
                            text(x, &format!("{q}/{k}"))?;
                        }
                    }
                    if kind == "length" {
                        number(&r["value"], &format!("{q}/value"))?;
                    }
                }
            }
            "extrude" => {
                number(&map["depth"], &format!("{path}/depth"))?;
            }
            "set_dimension" => {
                number(&map["value"], &format!("{path}/value"))?;
            }
            _ => {
                let children = list(&map["children"], &format!("{path}/children"), 2)?;
                if children.len() != 2 {
                    return Err(schema(&format!("{path}/children")));
                }
                for (j, x) in children.iter().enumerate() {
                    text(x, &format!("{path}/children/{j}"))?;
                }
            }
        }
    }
    Ok(())
}

/// Every entity ID with its JSON pointer, in document order.
fn entity_ids(doc: &Value) -> Vec<(String, String)> {
    let mut out = Vec::new();
    let s = |v: &Value| v.as_str().unwrap_or_default().to_string();
    for (i, c) in doc["commands"].as_array().into_iter().flatten().enumerate() {
        let path = format!("/commands/{i}");
        match c["op"].as_str() {
            Some("sketch") => {
                out.push((s(&c["id"]), format!("{path}/id")));
                for k in ["points", "lines", "constraints"] {
                    for (j, x) in c[k].as_array().into_iter().flatten().enumerate() {
                        out.push((s(&x["id"]), format!("{path}/{k}/{j}/id")));
                    }
                }
            }
            Some("extrude") => {
                out.push((s(&c["id"]), format!("{path}/id")));
                out.push((s(&c["body"]), format!("{path}/body")));
            }
            Some("split_side") => {
                if c.get("id").is_some() {
                    out.push((s(&c["id"]), format!("{path}/id")));
                }
                for (j, x) in c["children"].as_array().into_iter().flatten().enumerate() {
                    out.push((s(x), format!("{path}/children/{j}")));
                }
            }
            _ => {}
        }
    }
    for k in ["workplanes", "conditions"] {
        for (i, x) in doc
            .get(k)
            .and_then(Value::as_array)
            .into_iter()
            .flatten()
            .enumerate()
        {
            out.push((s(&x["id"]), format!("/{k}/{i}/id")));
        }
    }
    out
}

/// The integer suffix an ID raises next_id to. Suffixes beyond 2^53 - 1 cannot equal a generated name.
fn suffix(id: &str) -> u64 {
    let digits = id.len() - id.trim_end_matches(|c: char| c.is_ascii_digit()).len();
    id[id.len() - digits..]
        .parse::<u64>()
        .ok()
        .filter(|n| *n < MAX_SAFE)
        .unwrap_or(0)
}

/// Version 1-3 to version 4 (contract section 9), as workspace-cad-schema.mjs upgrades it.
fn upgrade(doc: &Value) -> Result<Value> {
    let version = doc["version"].as_u64().unwrap_or(0);
    let map = object(
        doc,
        "",
        &["format", "version", "name", "unit", "commands"],
        &["fixed_temperatures", "pending_temperatures"],
    )?;
    text(&map["name"], "/name")?;
    if !matches!(map["unit"].as_str(), Some("mm" | "m")) {
        return Err(Error::new(
            "CAD_UNIT",
            "/unit",
            "The CAD length unit must be mm, cm, m or in.",
        ));
    }
    check_commands(&map["commands"], true)?;
    let empty = Value::Array(vec![]);
    let fixed = list(
        map.get("fixed_temperatures").unwrap_or(&empty),
        "/fixed_temperatures",
        130,
    )?;
    let pending = list(
        map.get("pending_temperatures").unwrap_or(&empty),
        "/pending_temperatures",
        130,
    )?;
    for (i, c) in fixed.iter().enumerate() {
        let q = format!("/fixed_temperatures/{i}");
        let c = object(c, &q, &["face", "kelvin"], &[])?;
        text(&c["face"], &format!("{q}/face"))?;
        number(&c["kelvin"], &format!("{q}/kelvin"))?;
    }
    for (i, c) in pending.iter().enumerate() {
        let q = format!("/pending_temperatures/{i}");
        let c = object(c, &q, &["face", "kelvin", "reason", "candidates"], &[])?;
        text(&c["face"], &format!("{q}/face"))?;
        number(&c["kelvin"], &format!("{q}/kelvin"))?;
        if !REASONS.contains(&text(&c["reason"], &format!("{q}/reason"))?) {
            return Err(schema(&format!("{q}/reason")));
        }
        for (j, x) in list(&c["candidates"], &format!("{q}/candidates"), 128)?
            .iter()
            .enumerate()
        {
            text(x, &format!("{q}/candidates/{j}"))?;
        }
    }
    if fixed.len() + pending.len() > 130 {
        return Err(schema("/fixed_temperatures"));
    }
    let commands = map["commands"].as_array().unwrap();
    let split = commands.iter().any(|c| c["op"] == "split_side");
    if !fixed.is_empty() && version < 2 {
        return Err(Error::new(
            "CAD_VERSION",
            "/version",
            "Invalid CAD boundary condition list for this document version.",
        ));
    }
    if (version == 3) != (split || !pending.is_empty()) {
        return Err(Error::new(
            "CAD_VERSION",
            "/version",
            "Unsupported CAD document version for face edits.",
        ));
    }
    let ids = entity_ids(doc);
    let mut taken: HashSet<String> = ids.iter().map(|(id, _)| id.clone()).collect();
    let mut next_id = 1 + ids.iter().map(|(id, _)| suffix(id)).max().unwrap_or(0);
    let mut claim = |prefix: &str| -> Result<String> {
        let mut n = next_id;
        while taken.contains(&format!("{prefix}{n}")) {
            n += 1;
        }
        if n >= MAX_SAFE {
            return Err(Error::new(
                "CAD_RANGE",
                "/next_id",
                "A CAD length or temperature is outside its bounds.",
            ));
        }
        next_id = n + 1;
        taken.insert(format!("{prefix}{n}"));
        Ok(format!("{prefix}{n}"))
    };
    let mut out = Vec::new();
    // (output command, constraint) of each length, for folding set_dimension
    let mut lengths: HashMap<String, (usize, usize)> = HashMap::new();
    for (i, c) in commands.iter().enumerate() {
        match c["op"].as_str() {
            Some("set_dimension") => {
                let target = c["target"].as_str().unwrap();
                let (k, j) = *lengths.get(target).ok_or_else(|| {
                    Error::new(
                        "CAD_ID_UNKNOWN",
                        format!("/commands/{i}/target"),
                        "A dimension edit names a length that does not exist.",
                    )
                })?;
                let out_command: &mut Value = &mut out[k];
                out_command["constraints"][j]["value"] = c["value"].clone();
            }
            Some("split_side") => out.push(json!({"op":"split_side","id":claim("split")?,
                "line":c["line"],"children":c["children"]})),
            _ => {
                if c["op"] == "sketch" {
                    for (j, r) in c["constraints"].as_array().unwrap().iter().enumerate() {
                        if r["kind"] == "length" {
                            lengths.insert(r["id"].as_str().unwrap().into(), (out.len(), j));
                        }
                    }
                }
                out.push(c.clone());
            }
        }
    }
    let mut conditions = Vec::new();
    for c in fixed {
        conditions.push(json!({"id":claim("bc")?,"kind":"fixed_temperature","kelvin":c["kelvin"],
            "faces":[c["face"]],"unresolved":[]}));
    }
    for c in pending {
        conditions.push(json!({"id":claim("bc")?,"kind":"fixed_temperature","kelvin":c["kelvin"],"faces":[],
            "unresolved":[{"face":c["face"],"reason":c["reason"],"candidates":c["candidates"]}]}));
    }
    Ok(json!({"format":map["format"],"version":VERSION,"name":map["name"],"unit":map["unit"],
        "next_id":next_id,"workplanes":[],"commands":out,"conditions":conditions}))
}

fn id_ok(id: &str) -> bool {
    !id.is_empty()
        && id.len() <= 64
        && id
            .bytes()
            .all(|c| c.is_ascii_alphanumeric() || b"_-.".contains(&c))
}
fn reference(v: &Value, path: &str) -> Result<()> {
    match v.as_str() {
        Some(s) if !s.is_empty() && s.len() <= 300 => Ok(()),
        _ => Err(schema(path)),
    }
}
fn range(path: impl Into<String>, message: &str) -> Error {
    Error::new("CAD_RANGE", path, message)
}
fn length(value: f64, scale: f64, path: String) -> Result<()> {
    let mm = value * scale;
    if (1e-5..=1e6).contains(&mm) {
        Ok(())
    } else {
        Err(range(
            path,
            "Dimension must be between 0.00001 and 1000000 mm",
        ))
    }
}

fn check_plane(w: &Value, path: &str, scale: f64) -> Result<()> {
    if w.get("on_face").is_some() {
        object(w, path, &["id", "on_face"], &[])?;
        text(&w["id"], &format!("{path}/id"))?;
        return Err(Error::new(
            "CAD_PLANE_UNSUPPORTED",
            format!("{path}/on_face"),
            "Sketching on a face is not supported yet.",
        ));
    }
    object(w, path, &["id", "origin", "x_axis", "normal"], &[])?;
    text(&w["id"], &format!("{path}/id"))?;
    let origin = vector(&w["origin"], &format!("{path}/origin"), 3)?;
    let x = vector(&w["x_axis"], &format!("{path}/x_axis"), 3)?;
    let z = vector(&w["normal"], &format!("{path}/normal"), 3)?;
    if origin.iter().any(|c| (c * scale).abs() > 1e6) {
        return Err(range(
            format!("{path}/origin"),
            "A CAD length or temperature is outside its bounds.",
        ));
    }
    let norm = |v: &[f64]| v.iter().map(|c| c * c).sum::<f64>().sqrt();
    let (nx, nz) = (norm(&x), norm(&z));
    let dot = x.iter().zip(&z).map(|(a, b)| a * b).sum::<f64>() / (nx * nz);
    if !(nx > 0. && nz > 0. && nx.is_finite() && nz.is_finite() && dot.abs() <= 1e-9) {
        return Err(Error::new(
            "CAD_PLANE_INVALID",
            path,
            "A CAD workplane needs nonzero, perpendicular x and normal axes.",
        ));
    }
    Ok(())
}

/// Check a version 4 document; the error carries a code and a JSON pointer.
fn validate(doc: &Value) -> Result<()> {
    let map = object(
        doc,
        "",
        &[
            "format",
            "version",
            "name",
            "unit",
            "next_id",
            "workplanes",
            "commands",
            "conditions",
        ],
        &[],
    )?;
    if !matches!(map["name"].as_str(), Some(n) if !n.is_empty() && n.chars().count() <= 256) {
        return Err(schema("/name"));
    }
    let scale = map["unit"]
        .as_str()
        .and_then(unit_scale)
        .ok_or_else(|| {
            Error::new(
                "CAD_UNIT",
                "/unit",
                "The CAD length unit must be mm, cm, m or in.",
            )
        })?;
    let next = map["next_id"].as_f64().unwrap_or(0.);
    if !(next >= 1. && next <= MAX_SAFE as f64 && next.fract() == 0.) {
        return Err(schema("/next_id"));
    }
    for (i, w) in list(&map["workplanes"], "/workplanes", 32)?
        .iter()
        .enumerate()
    {
        check_plane(w, &format!("/workplanes/{i}"), scale)?;
    }
    check_commands(&map["commands"], false)?;
    for (i, c) in list(&map["conditions"], "/conditions", 130)?
        .iter()
        .enumerate()
    {
        let q = format!("/conditions/{i}");
        let c = object(c, &q, &["id", "kind", "kelvin", "faces", "unresolved"], &[])?;
        text(&c["id"], &format!("{q}/id"))?;
        if c["kind"] != "fixed_temperature" {
            return Err(schema(&format!("{q}/kind")));
        }
        number(&c["kelvin"], &format!("{q}/kelvin"))?;
        let faces = list(&c["faces"], &format!("{q}/faces"), 128)?;
        let mut unique = HashSet::new();
        for (j, f) in faces.iter().enumerate() {
            reference(f, &format!("{q}/faces/{j}"))?;
            if !unique.insert(f.as_str()) {
                return Err(Error::new(
                    "CAD_SCHEMA",
                    format!("{q}/faces"),
                    "A condition lists the same face twice.",
                ));
            }
        }
        for (j, u) in list(&c["unresolved"], &format!("{q}/unresolved"), 128)?
            .iter()
            .enumerate()
        {
            let p = format!("{q}/unresolved/{j}");
            let u = object(u, &p, &["face", "reason", "candidates"], &[])?;
            reference(&u["face"], &format!("{p}/face"))?;
            if !REASONS.contains(&u["reason"].as_str().unwrap_or("")) {
                return Err(schema(&format!("{p}/reason")));
            }
            for (k, x) in list(&u["candidates"], &format!("{p}/candidates"), 128)?
                .iter()
                .enumerate()
            {
                reference(x, &format!("{p}/candidates/{k}"))?;
            }
        }
    }
    let mut seen = HashSet::new();
    for (id, path) in entity_ids(doc) {
        if !id_ok(&id) {
            return Err(Error::new(
                "CAD_ID_INVALID",
                path,
                "A CAD ID must be 1 to 64 characters from A-Z, a-z, 0-9, _, . and -.",
            ));
        }
        if !seen.insert(id.clone()) {
            return Err(Error::new(
                "CAD_ID_DUPLICATE",
                path,
                format!("The CAD ID {id:?} is used twice."),
            ));
        }
    }
    let planes: HashSet<&str> = map["workplanes"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|w| w["id"].as_str())
        .collect();
    let unknown = |path: String| {
        Error::new(
            "CAD_ID_UNKNOWN",
            path,
            "A CAD entry refers to an ID that does not exist.",
        )
    };
    let (mut sketches, mut lines) = (HashSet::new(), HashSet::new());
    for (i, c) in map["commands"].as_array().unwrap().iter().enumerate() {
        let path = format!("/commands/{i}");
        let s = |k: &str| c[k].as_str().unwrap_or_default();
        match s("op") {
            "sketch" => {
                let plane = s("plane");
                if !matches!(plane, "XY" | "YZ" | "ZX") && !planes.contains(plane) {
                    return Err(unknown(format!("{path}/plane")));
                }
                let points: HashSet<&str> = c["points"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|p| p["id"].as_str().unwrap())
                    .collect();
                let own: HashSet<&str> = c["lines"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|l| l["id"].as_str().unwrap())
                    .collect();
                for (j, p) in c["points"].as_array().unwrap().iter().enumerate() {
                    if p["xy"]
                        .as_array()
                        .unwrap()
                        .iter()
                        .any(|v| (v.as_f64().unwrap() * scale).abs() > 1e6)
                    {
                        return Err(range(
                            format!("{path}/points/{j}/xy"),
                            "Sketch point out of bounds",
                        ));
                    }
                }
                for (j, l) in c["lines"].as_array().unwrap().iter().enumerate() {
                    for k in ["start", "end"] {
                        if !points.contains(l[k].as_str().unwrap()) {
                            return Err(unknown(format!("{path}/lines/{j}/{k}")));
                        }
                    }
                }
                for (j, r) in c["constraints"].as_array().unwrap().iter().enumerate() {
                    let q = format!("{path}/constraints/{j}");
                    if let Some(p) = r.get("point").and_then(Value::as_str) {
                        if !points.contains(p) {
                            return Err(unknown(format!("{q}/point")));
                        }
                    }
                    if let Some(l) = r.get("line").and_then(Value::as_str) {
                        if !own.contains(l) {
                            return Err(unknown(format!("{q}/line")));
                        }
                    }
                    if r["kind"] == "length" {
                        length(r["value"].as_f64().unwrap(), scale, format!("{q}/value"))?;
                    }
                }
                sketches.insert(s("id"));
                lines.extend(own);
            }
            "extrude" => {
                if !sketches.contains(s("sketch")) {
                    return Err(unknown(format!("{path}/sketch")));
                }
                length(c["depth"].as_f64().unwrap(), scale, format!("{path}/depth"))?;
            }
            _ => {
                if !lines.contains(s("line")) {
                    return Err(unknown(format!("{path}/line")));
                }
            }
        }
    }
    let mut owner = HashSet::new();
    for (i, c) in map["conditions"].as_array().unwrap().iter().enumerate() {
        let kelvin = c["kelvin"].as_f64().unwrap();
        if !(1.0..=2000.0).contains(&kelvin) {
            return Err(range(
                format!("/conditions/{i}/kelvin"),
                "Fixed temperature must be between 1 and 2000 K",
            ));
        }
        for (j, f) in c["faces"].as_array().unwrap().iter().enumerate() {
            if !owner.insert(f.as_str().unwrap()) {
                return Err(Error::new(
                    "CAD_CONDITION_OVERLAP",
                    format!("/conditions/{i}/faces/{j}"),
                    "A face is in two fixed-temperature conditions.",
                ));
            }
        }
    }
    Ok(())
}

/// Read a document of version 1-4 as a checked version 4 document.
pub fn read(raw: &[u8]) -> Result<Document> {
    let value: Value = serde_json::from_slice(raw).map_err(|e| {
        Error::new(
            "CAD_SCHEMA",
            "",
            format!("The CAD document is not valid JSON: {e}"),
        )
    })?;
    if value.get("format").and_then(Value::as_str) != Some("openphysics-cad") {
        return Err(schema("/format"));
    }
    let version = &value["version"];
    let doc = match version.as_u64() {
        Some(v) if v > VERSION => {
            return Err(Error::new(
                "CAD_VERSION_NEWER",
                "/version",
                format!(
                    "This CAD document is version {v}, newer than this Studio reads (version {VERSION}). Open it in a newer Studio."
                ),
            ));
        }
        Some(1..=3) => upgrade(&value)?,
        Some(VERSION) => value,
        _ => {
            return Err(Error::new(
                "CAD_VERSION",
                "/version",
                "Unsupported CAD document version",
            ));
        }
    };
    validate(&doc)?;
    serde_json::from_value(doc).map_err(|e| {
        Error::new(
            "CAD_SCHEMA",
            "",
            format!("The CAD document has a wrongly typed entry: {e}"),
        )
    })
}
