// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! IGES files (stage 8b): the `--iges-list` request and the import of an IGES solid.
//!
//! The pinned kernel reads IGES 5.3 by restating it as a STEP exchange (`iges_to_step`: manifold
//! solid B-reps, type 186, and trimmed or bounded surfaces, 144 and 143, sewn into shells) and
//! reading that with its STEP reader. The worker does the same in two steps, so that the STEP
//! path of `step.rs` (healing, the closed and valid checks, repair, the cache) applies unchanged,
//! and it adds three things of its own, all from the card layout of the IGES 5.3 specification:
//!
//! - a check of the file before translation: Fixed ASCII only (`CAD_IMPORT` `format` for the
//!   Compressed ASCII and Binary forms) and a model space scale (Global field 13) of 1
//!   (`CAD_IMPORT` `units`: the kernel does not apply it);
//! - the conic arcs (type 104) whose form number is 0 get the form their coefficients give
//!   (1 ellipse, 2 hyperbola, 3 parabola), in the text handed to the kernel only: the kernel reads
//!   form 1 alone, and form 0 is what some writers put;
//! - the names of the solids and faces by their IGES directory entry (DE) numbers: a solid of a
//!   manifold solid B-rep is its 186 entity, each of its faces its 510 entity. The translation
//!   writes the 186 solids in DE order and each solid's faces in the order of its shells' face
//!   lists (outer shell first, then the voids), leaving out the faces and solids it could not read
//!   with a warning that names their DE number; the face counts are checked against that.
//!
//! A body the translation sewed from trimmed surfaces has no DE of its own: it keeps the
//! translation's entity numbers, and `--iges-list` says so (`"naming": "translation"`). `names` keeps the
//! meaning it has in `--step-list`: the solid's product names.
use crate::document::Error;
use crate::step;
use serde_json::{Value, json};
use solidcraft_kernel as kernel;
use std::collections::HashMap;

fn refused(reason: &str, message: impl Into<String>, params: Value) -> Error {
    let mut params = params;
    params["reason"] = json!(reason);
    Error::coded("CAD_IMPORT", message).with_params(params)
}

/// Whether `text` is an IGES file: its first line has the Start section letter and sequence
/// number 1 in columns 73 to 80 (IGES 5.3 section 2.1, as the v16 contract section 3 decides it),
/// whatever its form letter: `S` (Fixed ASCII), `C` (Compressed ASCII) or a Binary file's flag.
/// The sequence number is a right-justified integer: columns 74 to 79 hold blanks or zeros (both
/// are common, `S      1` and `S0000001`) and column 80 the digit 1.
pub fn is_iges(text: &str) -> bool {
    let first = text.lines().next().unwrap_or("");
    let b = first.as_bytes();
    b.len() >= 80
        && matches!(b[72], b'S' | b'C' | b'B')
        && b[73..79].iter().all(|c| matches!(c, b' ' | b'0'))
        && b[79] == b'1'
}

/// The lines of a Fixed ASCII file, each padded to 80 columns (a writer may drop trailing blanks).
fn cards(text: &str) -> Vec<String> {
    text.lines().filter(|l| !l.is_empty()).map(|l| format!("{l:<80}")).collect()
}

/// Whether the cards of a section are numbered 1, 2, 3 and so on in columns 74 to 80, as IGES 5.3 section
/// 2.1 has them. A section with a number that is not one (a writer that leaves the columns blank) is not judged.
fn in_sequence(cards: &[String], letter: u8) -> bool {
    let numbers: Option<Vec<usize>> =
        cards.iter().filter(|l| l.as_bytes().get(72) == Some(&letter)).map(|l| l.get(73..80).and_then(|n| n.trim().parse().ok())).collect();
    numbers.is_none_or(|n| n.iter().enumerate().all(|(k, &v)| v == k + 1))
}

/// Splits the Global section's free-format data into its fields: `delim` between parameters,
/// `rdelim` at the end, Hollerith strings (`nH...`) read whole.
fn global_fields(data: &str) -> Vec<String> {
    let b: Vec<char> = data.chars().collect();
    let mut i = 0usize;
    // Fields 1 and 2 name the delimiters; a field left empty keeps the default (`,` and `;`).
    let mut delim = ',';
    let mut rdelim = ';';
    let read_delim = |i: &mut usize, delim: char| -> Option<char> {
        // "1Hx" then the delimiter, or the delimiter alone (empty field: default).
        if b.get(*i) == Some(&'1') && b.get(*i + 1) == Some(&'H') {
            let c = *b.get(*i + 2)?;
            *i += 3;
            if b.get(*i) == Some(&delim) || Some(&c) == b.get(*i) {
                *i += 1;
            }
            Some(c)
        } else {
            if b.get(*i) == Some(&delim) {
                *i += 1;
            }
            None
        }
    };
    if let Some(c) = read_delim(&mut i, delim) {
        delim = c;
    }
    if let Some(c) = read_delim(&mut i, delim) {
        rdelim = c;
    }
    let mut out = vec![delim.to_string(), rdelim.to_string()];
    let mut cur = String::new();
    while i < b.len() {
        let c = b[i];
        if c.is_ascii_digit() && cur.trim().is_empty() {
            // A Hollerith string: digits, H, then that many characters.
            let start = i;
            let mut j = i;
            while j < b.len() && b[j].is_ascii_digit() {
                j += 1;
            }
            if j < b.len() && b[j] == 'H' {
                let n: usize = b[start..j].iter().collect::<String>().parse().unwrap_or(0);
                // a declared length may be any number, up to the largest there is
                let end = (j + 1).saturating_add(n).min(b.len());
                cur = b[j + 1..end].iter().collect();
                i = end;
                continue;
            }
        }
        if c == delim || c == rdelim {
            out.push(std::mem::take(&mut cur));
            i += 1;
            if c == rdelim {
                break;
            }
            continue;
        }
        cur.push(c);
        i += 1;
    }
    out
}

/// A real field of IGES free format (`1.5`, `1.5D3`, `-2.E-1`, blank as `None`).
fn real(s: &str) -> Option<f64> {
    let t = s.trim().replace(['D', 'd'], "E");
    if t.is_empty() { None } else { t.parse().ok() }
}

/// The file's directory entries: `(sequence number, type, form, parameter line, line count)`,
/// with the index of each entry's second line among `cards`.
struct Entry {
    seq: usize,
    typ: i64,
    xform: i64,
    form: i64,
    param_line: usize,
    param_count: usize,
    second: usize,
}

fn field(line: &str, k: usize) -> &str {
    line.get(8 * k..8 * k + 8).unwrap_or("").trim()
}

fn directory(cards: &[String]) -> Vec<Entry> {
    let d: Vec<usize> = (0..cards.len()).filter(|&i| cards[i].as_bytes().get(72) == Some(&b'D')).collect();
    d.chunks(2)
        .filter(|pair| pair.len() == 2)
        .enumerate()
        .map(|(k, pair)| Entry {
            seq: 2 * k + 1,
            typ: field(&cards[pair[0]], 0).parse().unwrap_or(0),
            xform: field(&cards[pair[0]], 6).parse().unwrap_or(0),
            form: field(&cards[pair[1]], 4).parse().unwrap_or(0),
            param_line: field(&cards[pair[0]], 1).parse().unwrap_or(0),
            param_count: field(&cards[pair[1]], 3).parse().unwrap_or(0),
            second: pair[1],
        })
        .collect()
}

/// The parameters of an entry (columns 1 to 64 of its Parameter lines), split at `delim`.
fn parameters(cards: &[String], p_start: usize, e: &Entry, delim: char, rdelim: char) -> Vec<String> {
    let mut data = String::new();
    for k in 0..e.param_count {
        if let Some(line) = cards.get(p_start + e.param_line.saturating_sub(1) + k) {
            data.push_str(line.get(0..64).unwrap_or(""));
        }
    }
    let data = data.split(rdelim).next().unwrap_or("");
    data.split(delim).map(|s| s.trim().to_string()).collect()
}

/// What the worker hands the kernel and how its result is named.
pub struct Prepared {
    /// The STEP exchange the kernel restated the file as.
    pub step: String,
    /// The translation's warnings, then the worker's notes (a conic's form set).
    pub warnings: Vec<String>,
    /// Per translated solid item: the 186 DE number, and per face (in the solid's face order) the
    /// 510 DE number; `None` for a body sewn from surfaces (named by the translation).
    pub solids: HashMap<u64, (u64, Vec<u64>)>,
    /// The file's length unit (Global fields 14 and 15), v16 section 4.6's `unit`.
    pub unit: Option<String>,
    /// [`face_names`] of every solid of `solids`, made when the first is asked for: it takes the whole text.
    names: std::sync::OnceLock<HashMap<u64, HashMap<u64, u64>>>,
}

/// The translation of each file imported from: it takes the whole file, and serves every solid of it.
static PREPARED: step::PerText<Prepared> = step::PerText::new();

/// The checks and the conic forms, then the translation and its names (module comment).
pub fn prepare(text: &str) -> Result<Prepared, Error> {
    let first = text.lines().next().unwrap_or("").as_bytes();
    match first.get(72) {
        Some(b'C') => return Err(refused("format", "Compressed ASCII IGES files are not read; save the file as Fixed ASCII IGES", json!({"format": "iges", "form": "compressed"}))),
        Some(b'B') => return Err(refused("format", "Binary IGES files are not read; save the file as Fixed ASCII IGES", json!({"format": "iges", "form": "binary"}))),
        _ => {}
    }
    let mut cards = cards(text);
    // The Global section states the unit and the delimiters: with a card missing, doubled or out of place its
    // fields shift, and another field is read as the unit.
    if !in_sequence(&cards, b'G') {
        let message = "The IGES file is damaged: the cards of its Global section, which states its unit, are not numbered 1, 2, 3 and so on (a card is missing, doubled or out of place)";
        return Err(refused("read", message, json!({"message": message, "section": "G"})));
    }
    // Entities are pairs of Directory cards, named by their place, and every pointer in the file is such a
    // place: with one card too few or too many the wrong halves are paired from there on, and what they were (a
    // solid, say) is lost or becomes something else.
    let d_cards = cards.iter().filter(|l| l.as_bytes().get(72) == Some(&b'D')).count();
    if d_cards % 2 == 1 || !in_sequence(&cards, b'D') {
        let message = "The IGES file is damaged: the cards of its Directory section, which lists its entities, are not pairs numbered 1, 2, 3 and so on (a card is missing, doubled or out of place)";
        return Err(refused("read", message, json!({"message": message, "section": "D"})));
    }
    let global: String = cards.iter().filter(|l| l.as_bytes().get(72) == Some(&b'G')).map(|l| l.get(0..72).unwrap_or("")).collect();
    let g = global_fields(&global);
    let delim = g[0].chars().next().unwrap_or(',');
    let rdelim = g[1].chars().next().unwrap_or(';');
    // Global field 13 (model space scale): fields are numbered from 1, the delimiters are 1 and 2.
    // Blank, it is 1; anything else that is not a number leaves the lengths' size unknown.
    let stated = g.get(12).map(|s| s.trim()).filter(|s| !s.is_empty());
    let scale = stated.map_or(Some(1.0), real).unwrap_or(f64::NAN);
    if !((scale - 1.0).abs() <= 1e-12) {
        return Err(refused(
            "units",
            format!("The IGES file's model space scale is {}, not 1; it is not applied, so the file is not read", stated.unwrap_or("")),
            json!({"scale": if scale.is_finite() { json!(scale) } else { Value::Null }}),
        ));
    }
    let p_start = cards.iter().position(|l| l.as_bytes().get(72) == Some(&b'P')).unwrap_or(cards.len());
    let des = directory(&cards);
    rigid(&cards, p_start, &des, delim, rdelim)?;
    let unit = unit_name(g.get(13).map(String::as_str).unwrap_or(""), g.get(14).map(String::as_str).unwrap_or(""));
    let mut notes = Vec::new();
    for e in des.iter().filter(|e| e.typ == 104 && e.form == 0) {
        let p = parameters(&cards, p_start, e, delim, rdelim);
        let c = |k: usize| p.get(k).and_then(|s| real(s)).unwrap_or(0.0);
        let (a, b, cc) = (c(1), c(2), c(3));
        let disc = b * b - 4.0 * a * cc;
        let scale = (b * b).abs().max((4.0 * a * cc).abs()).max(f64::MIN_POSITIVE);
        let form = if disc.abs() <= 1e-12 * scale { 3 } else if disc < 0.0 { 1 } else { 2 };
        let line = &mut cards[e.second];
        line.replace_range(32..40, &format!("{form:>8}"));
        notes.push(format!("IGES DE {}: conic arc of form 0 read as form {form}", e.seq));
    }
    profiles(&mut cards, p_start, &des, delim, rdelim, &mut notes);
    // The rewrites above changed directory entries in place; read them again for the arcs, which
    // add entries, then once more for the names below.
    let des = directory(&cards);
    let mut edits = Edits::new(&des);
    mirrored_arcs(&cards, p_start, &des, delim, rdelim, &mut edits, &mut notes);
    closed_pieces(&cards, p_start, &des, delim, rdelim, &mut edits, &mut notes);
    two_piece_loops(&cards, p_start, &des, delim, rdelim, mm_per_unit(unit.as_deref()), &mut edits, &mut notes);
    edits.apply(&mut cards, &des, delim, rdelim);
    let p_start = cards.iter().position(|l| l.as_bytes().get(72) == Some(&b'P')).unwrap_or(cards.len());
    let des = directory(&cards);
    let fixed: String = cards.iter().map(|l| format!("{l}\n")).collect();
    let (step_text, mut warnings) = kernel::iges_to_step(&fixed).map_err(|e| refused("read", e.clone(), json!({"message": e})))?;
    // The kernel says which unit a file not in millimetres is in ("IGES units: flag 1, label "IN",
    // 25.4 mm per unit"); the listing gives it as each solid's `unit` (v16 section 4.6), so the line
    // is left out. Its warnings that the unit fields disagree or name no unit stay.
    warnings.retain(|w| !w.starts_with("IGES units: "));
    warnings.extend(notes);
    let solids = names(&cards, p_start, &des, delim, rdelim, &step_text, &warnings);
    Ok(Prepared { step: step_text, warnings, solids, unit, names: std::sync::OnceLock::new() })
}

/// The 3 x 4 matrix (rows of R and T) of entity `seq`'s own transform, its 124 chain composed;
/// the identity when it has none.
fn own_matrix(cards: &[String], p_start: usize, by_seq: &HashMap<usize, &Entry>, seq: usize, delim: char, rdelim: char) -> [[f64; 4]; 3] {
    let mut m = [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]];
    let mut next = by_seq.get(&seq).map(|e| e.xform).unwrap_or(0);
    for _ in 0..64 {
        let Some(t) = usize::try_from(next).ok().filter(|t| *t > 0).and_then(|t| by_seq.get(&t)).filter(|t| t.typ == 124) else { break };
        let p = parameters(cards, p_start, t, delim, rdelim);
        let a = |k: usize| p.get(1 + k).and_then(|s| real(s)).unwrap_or(0.0);
        let outer = [[a(0), a(1), a(2), a(3)], [a(4), a(5), a(6), a(7)], [a(8), a(9), a(10), a(11)]];
        // the chain applies the inner matrix first: m = outer * m
        let mut out = [[0.0; 4]; 3];
        for i in 0..3 {
            for j in 0..4 {
                out[i][j] = (0..3).map(|k| outer[i][k] * m[k][j]).sum::<f64>() + if j == 3 { outer[i][3] } else { 0.0 };
            }
        }
        m = out;
        next = t.xform;
    }
    m
}

fn apply(m: &[[f64; 4]; 3], p: [f64; 3]) -> [f64; 3] {
    [0, 1, 2].map(|i| m[i][0] * p[0] + m[i][1] * p[1] + m[i][2] * p[2] + m[i][3])
}

/// A free-format parameter record of `tokens` cut into lines of at most 64 columns, each piece
/// whole (a parameter is never split across lines), the last ended by `rdelim`.
fn records(tokens: &[String], delim: char, rdelim: char) -> Vec<String> {
    let mut out = vec![String::new()];
    for (k, t) in tokens.iter().enumerate() {
        let piece = format!("{t}{}", if k + 1 == tokens.len() { rdelim } else { delim });
        if out.last().is_some_and(|r| !r.is_empty() && r.len() + piece.len() > 64) {
            out.push(String::new());
        }
        if let Some(r) = out.last_mut() {
            r.push_str(&piece);
        }
    }
    out
}

/// Edits to the text handed to the kernel, applied together by [`Edits::apply`]: entities whose
/// parameters are rewritten in place (their directory entry points at new Parameter lines appended
/// to the section, the old lines left unread), and new entities copied from an existing entry's
/// directory fields with parameters of their own, appended to the Directory section. The kernel reads
/// a parameter record by its entry's pointer and line count, and numbers entries by their place, so
/// every entity that names an entry by its number sees the rewritten one.
struct Edits {
    /// (DE, new type, new form, the record's tokens, its type first, a new transform DE if any)
    rewrites: Vec<(usize, i64, i64, Vec<String>, Option<usize>)>,
    /// (the entry to copy, the record's tokens, a new transform DE if any, a new form if any): the
    /// k-th gets DE `first_new + 2k`; its type is the record's first token
    copies: Vec<(usize, Vec<String>, Option<usize>, Option<i64>)>,
    first_new: usize,
}

impl Edits {
    fn new(des: &[Entry]) -> Self {
        Edits { rewrites: Vec::new(), copies: Vec::new(), first_new: 2 * des.len() + 1 }
    }

    /// The DE number the next copy gets.
    fn copy(&mut self, from: usize, tokens: Vec<String>, xform: Option<usize>, form: Option<i64>) -> usize {
        self.copies.push((from, tokens, xform, form));
        self.first_new + 2 * (self.copies.len() - 1)
    }

    fn apply(self, cards: &mut Vec<String>, des: &[Entry], delim: char, rdelim: char) {
        if self.rewrites.is_empty() && self.copies.is_empty() {
            return;
        }
        let by_seq: HashMap<usize, &Entry> = des.iter().map(|e| (e.seq, e)).collect();
        let is = |l: &String, c: u8| l.as_bytes().get(72) == Some(&c);
        let last_p = cards.iter().rposition(|l| is(l, b'P')).unwrap_or(cards.len().saturating_sub(1));
        let zeros = cards.get(last_p).and_then(|l| l.get(73..74)) == Some("0");
        let seq_field = |n: usize| if zeros { format!("{n:0>7}") } else { format!("{n:>7}") };
        let mut p_count = cards.iter().filter(|l| is(l, b'P')).count();
        let mut d_count = cards.iter().filter(|l| is(l, b'D')).count();
        let mut new_p = Vec::new();
        let mut put = |de: usize, tokens: &[String], new_p: &mut Vec<String>| -> (usize, usize) {
            let lines = records(tokens, delim, rdelim);
            let first = p_count + 1;
            for r in &lines {
                p_count += 1;
                new_p.push(format!("{r:<64}{de:>8}P{}", seq_field(p_count)));
            }
            (first, lines.len())
        };
        // Directory fields are right-justified integers; blanks before them are always read.
        for (seq, typ, form, tokens, xform) in &self.rewrites {
            let Some(e) = by_seq.get(seq) else { continue };
            let (first, n) = put(*seq, tokens, &mut new_p);
            let (one, two) = (e.second - 1, e.second);
            cards[one].replace_range(0..16, &format!("{typ:>8}{first:>8}"));
            if let Some(x) = xform {
                cards[one].replace_range(48..56, &format!("{x:>8}"));
            }
            cards[two].replace_range(0..8, &format!("{typ:>8}"));
            cards[two].replace_range(24..40, &format!("{n:>8}{form:>8}"));
        }
        let mut new_d = Vec::new();
        for (k, (from, tokens, xform, form)) in self.copies.iter().enumerate() {
            let Some(e) = by_seq.get(from) else { continue };
            let de = self.first_new + 2 * k;
            let (first, n) = put(de, tokens, &mut new_p);
            let (mut one, mut two) = (cards[e.second - 1].clone(), cards[e.second].clone());
            let typ: i64 = tokens.first().and_then(|t| t.parse().ok()).unwrap_or(0);
            one.replace_range(0..16, &format!("{typ:>8}{first:>8}"));
            two.replace_range(0..8, &format!("{typ:>8}"));
            if let Some(x) = xform {
                one.replace_range(48..56, &format!("{x:>8}"));
            }
            two.replace_range(24..32, &format!("{n:>8}"));
            if let Some(f) = form {
                two.replace_range(32..40, &format!("{f:>8}"));
            }
            for line in [&mut one, &mut two] {
                d_count += 1;
                line.replace_range(73..80, &seq_field(d_count));
            }
            new_d.extend([one, two]);
        }
        let at = last_p + 1;
        cards.splice(at..at, new_p);
        if !new_d.is_empty() {
            let last_d = cards.iter().rposition(|l| is(l, b'D')).unwrap_or(0);
            cards.splice(last_d + 1..last_d + 1, new_d);
        }
        if let Some(t) = cards.iter_mut().find(|l| is(l, b'T')) {
            for (at, count) in [(16, d_count), (24, p_count)] {
                if t.get(at..at + 1).is_some_and(|c| c == "D" || c == "P") {
                    t.replace_range(at + 1..at + 8, &seq_field(count));
                }
            }
        }
    }
}

/// The kernel restates a circular arc (100) under a frame M (its 124 chain) as a STEP circle about
/// M z from M x, which turns right-handed about M z; a mirror (determinant below 0) maps the arc's
/// counter-clockwise turn to the other way about M z, so the circle the kernel writes runs against
/// the arc as the file traverses it, while the points it samples along the arc to match shared
/// edges run with it. A closed arc (a full circle) then joins its neighbours the wrong way round:
/// the reader turns faces over by their loops, which does not always hold (NIST CTC-03 written by
/// OCCT: a hole's full circle used the same way as the plate it bounds, SMLib's check failing it and
/// the volume off). Such an arc is handed over under M' = M diag(1, 1, -1), a proper frame, with
/// its height ZT negated: M' (x, y, -ZT) = M (x, y, ZT), the same points along the same turn. One
/// new 124 is written per mirrored frame (a copy of the frame's last 124 with the composed matrix),
/// and the arc's directory entry points at it.
fn mirrored_arcs(cards: &[String], p_start: usize, des: &[Entry], delim: char, rdelim: char, edits: &mut Edits, notes: &mut Vec<String>) {
    let by_seq: HashMap<usize, &Entry> = des.iter().map(|e| (e.seq, e)).collect();
    let mut frames: HashMap<i64, usize> = HashMap::new();
    for e in des.iter().filter(|e| e.typ == 100 && e.xform > 0) {
        let m = own_matrix(cards, p_start, &by_seq, e.seq, delim, rdelim);
        let det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
        if !(det < 0.0) {
            continue;
        }
        let mut p = parameters(cards, p_start, e, delim, rdelim);
        let Some(zt) = p.get(1).and_then(|s| real(s)) else { continue };
        let frame = match frames.get(&e.xform) {
            Some(f) => *f,
            None => {
                // M diag(1, 1, -1): the third column negated, the translation kept
                let mut tokens = vec!["124".to_string()];
                for row in &m {
                    tokens.extend([row[0], row[1], -row[2], row[3]].map(|v| format!("{v:?}")));
                }
                // form 0: a proper rotation and a translation
                let f = edits.copy(e.xform as usize, tokens, Some(0), Some(0));
                frames.insert(e.xform, f);
                f
            }
        };
        p[1] = format!("{:?}", -zt);
        notes.push(format!("IGES DE {}: a circular arc under a mirror frame read under a proper frame (DE {frame})", e.seq));
        edits.rewrites.push((e.seq, 100, e.form, p, Some(frame)));
    }
}

/// A curve on a surface (142) gives its curve twice, in the surface's parameter space (B) and in
/// model space (C), piece for piece. The kernel takes C and turns its pieces to run on from one
/// another by their ends; a closed piece (a full circle) has no ends to go by and keeps the
/// direction it is written in. Some writers (OCCT) write every piece of C in its own direction and
/// leave the loop's direction to B, so a full circle the loop runs the other way round is read
/// backwards: the face winds wrongly and is left out, or meets its neighbour the wrong way round
/// (NIST CTC-03 written by OCCT: a hole wall's full circle, SMLib's check failing the solid).
///
/// On a surface of revolution (120) the loop's turn about the axis along a closed piece is the sign
/// of the angle's change along its B piece, times the handedness of the surface's frame. A closed
/// circular arc (100) of C that turns the other way about the axis is replaced, in that C only, by
/// the same circle turning the other way: a copy under its frame times diag(1, -1, -1) with y and
/// ZT negated, M' (x, -y, -ZT) = M (x, y, ZT) along the opposite turn (diag(1, -1, 1) and y alone
/// when its frame mirrors, so that the copy's frame is proper).
fn closed_pieces(cards: &[String], p_start: usize, des: &[Entry], delim: char, rdelim: char, edits: &mut Edits, notes: &mut Vec<String>) {
    let by_seq: HashMap<usize, &Entry> = des.iter().map(|e| (e.seq, e)).collect();
    let rec = |e: &Entry| parameters(cards, p_start, e, delim, rdelim);
    let num = |v: &[String], k: usize| v.get(k).and_then(|s| real(s));
    let ptr = |v: &[String], k: usize| v.get(k).and_then(|s| s.parse::<usize>().ok()).and_then(|s| by_seq.get(&s).copied());
    let det3 = |m: &[[f64; 4]; 3]| {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let then = |outer: &[[f64; 4]; 3], inner: &[[f64; 4]; 3]| -> [[f64; 4]; 3] {
        let mut out = [[0.0; 4]; 3];
        for i in 0..3 {
            for j in 0..4 {
                out[i][j] = (0..3).map(|k| outer[i][k] * inner[k][j]).sum::<f64>() + if j == 3 { outer[i][3] } else { 0.0 };
            }
        }
        out
    };
    let own = |seq: usize| own_matrix(cards, p_start, &by_seq, seq, delim, rdelim);
    // the trimmed surface (144) that each curve on a surface bounds
    let mut user: HashMap<usize, usize> = HashMap::new();
    for e in des.iter().filter(|e| e.typ == 144) {
        let p = rec(e);
        let n2 = num(&p, 3).unwrap_or(0.0).max(0.0) as usize;
        for k in std::iter::once(4).chain(5..5 + n2.min(10_000)) {
            if let Some(c) = ptr(&p, k) {
                user.entry(c.seq).or_insert(e.seq);
            }
        }
    }
    let pieces = |e: &Entry| -> Vec<usize> {
        if e.typ == 102 {
            let p = rec(e);
            let n = num(&p, 1).unwrap_or(0.0).max(0.0) as usize;
            (0..n.min(10_000)).filter_map(|k| p.get(2 + k).and_then(|s| s.parse().ok())).collect()
        } else {
            vec![e.seq]
        }
    };
    for cos in des.iter().filter(|e| e.typ == 142) {
        let p = rec(cos);
        let (Some(surface), Some(b), Some(c), Some(&face)) = (ptr(&p, 2), ptr(&p, 3), ptr(&p, 4), user.get(&cos.seq)) else { continue };
        if surface.typ != 120 {
            continue;
        }
        let sp = rec(surface);
        let Some(axis) = ptr(&sp, 1).filter(|a| a.typ == 110) else { continue };
        let (bp, cp) = (pieces(b), pieces(c));
        if bp.len() != cp.len() {
            continue;
        }
        let face_m = own(face);
        let surf_m = then(&face_m, &own(surface.seq));
        let handed = det3(&surf_m).signum();
        let ap = rec(axis);
        let (Some(a), Some(z)) = ((1..4).map(|k| num(&ap, k)).collect::<Option<Vec<f64>>>(), (4..7).map(|k| num(&ap, k)).collect::<Option<Vec<f64>>>()) else { continue };
        let axis_m = then(&surf_m, &own(axis.seq));
        let o = apply(&axis_m, [a[0], a[1], a[2]]);
        let top = apply(&axis_m, [z[0], z[1], z[2]]);
        let d = [top[0] - o[0], top[1] - o[1], top[2] - o[2]];
        let curve_m = then(&face_m, &own(cos.seq));
        let mut replaced: Vec<(usize, usize)> = Vec::new();
        for (k, (&bk, &ck)) in bp.iter().zip(&cp).enumerate() {
            let (Some(be), Some(ce)) = (by_seq.get(&bk), by_seq.get(&ck)) else { continue };
            if ce.typ != 100 {
                continue;
            }
            let q = rec(ce);
            let Some(v) = (1..8).map(|i| num(&q, i)).collect::<Option<Vec<f64>>>() else { continue };
            let (zt, cx, cy, sx, sy, ex, ey) = (v[0], v[1], v[2], v[3], v[4], v[5], v[6]);
            let r = (sx - cx).hypot(sy - cy);
            if !(r > 0.0) || (ex - sx).hypot(ey - sy) > 1e-9 * (1.0 + r) {
                continue; // not a full circle
            }
            // the B piece's ends in (u, v)
            let bq = rec(be);
            let ends = match be.typ {
                110 => (num(&bq, 2), num(&bq, 5)),
                100 => (num(&bq, 5), num(&bq, 7)),
                126 => {
                    let kk = num(&bq, 1).unwrap_or(0.0) as usize;
                    let m = num(&bq, 2).unwrap_or(0.0) as usize;
                    let at = 7 + (kk + m + 2) + (kk + 1);
                    (num(&bq, at + 1), num(&bq, at + 3 * kk + 1))
                }
                _ => (None, None),
            };
            let (Some(v0), Some(v1)) = ends else { continue };
            let dv = v1 - v0;
            if !(dv.abs() > 1e-9) {
                continue;
            }
            let loop_turn = dv.signum() * handed;
            let cm = then(&curve_m, &own(ce.seq));
            let a0 = (sy - cy).atan2(sx - cx);
            let p0 = apply(&cm, [sx, sy, zt]);
            let p1 = apply(&cm, [cx + r * (a0 + std::f64::consts::FRAC_PI_2).cos(), cy + r * (a0 + std::f64::consts::FRAC_PI_2).sin(), zt]);
            let (w0, w1) = ([p0[0] - o[0], p0[1] - o[1], p0[2] - o[2]], [p1[0] - o[0], p1[1] - o[1], p1[2] - o[2]]);
            let cr = [w0[1] * w1[2] - w0[2] * w1[1], w0[2] * w1[0] - w0[0] * w1[2], w0[0] * w1[1] - w0[1] * w1[0]];
            let circle_turn = (cr[0] * d[0] + cr[1] * d[1] + cr[2] * d[2]).signum();
            if circle_turn == 0.0 || circle_turn == loop_turn {
                continue;
            }
            // the same circle the other way round, under a proper frame: its own frame M times
            // diag(1, -1, -1) (y and ZT negated), or diag(1, -1, 1) when M mirrors (y negated)
            let m = own(ce.seq);
            let zs = if det3(&m) < 0.0 { 1.0 } else { -1.0 };
            let mut frame = vec!["124".to_string()];
            for row in &m {
                frame.extend([row[0], -row[1], zs * row[2], row[3]].map(|x| format!("{x:?}")));
            }
            let f = edits.copy(ce.seq, frame, Some(0), Some(0));
            let tokens: Vec<String> = std::iter::once("100".to_string()).chain([zs * zt, cx, -cy, sx, -sy, ex, -ey].map(|x| format!("{x:?}"))).collect();
            let copy = edits.copy(ce.seq, tokens, Some(f), Some(0));
            replaced.push((k, copy));
            notes.push(format!(
                "IGES DE {}: the full circle DE {} of its model-space curve runs against its parameter-space curve; read the other way round (DE {copy})",
                cos.seq, ce.seq
            ));
        }
        if replaced.is_empty() {
            continue;
        }
        if c.typ == 102 {
            let mut record = rec(c);
            for (k, copy) in replaced {
                if let Some(slot) = record.get_mut(2 + k) {
                    *slot = copy.to_string();
                }
            }
            edits.rewrites.push((c.seq, 102, c.form, record, None));
        } else if let Some((_, copy)) = replaced.first() {
            let mut record = p.clone();
            record[4] = copy.to_string();
            edits.rewrites.push((cos.seq, 142, cos.form, record, None));
        }
    }
}

/// Millimetres per unit of the file's length unit ([`unit_name`]); 1 when it is not known.
fn mm_per_unit(unit: Option<&str>) -> f64 {
    match unit {
        Some("in") => 25.4,
        Some("ft") => 304.8,
        Some("mi") => 1_609_344.0,
        Some("m") => 1000.0,
        Some("km") => 1e6,
        Some("mil") => 0.0254,
        Some("um") => 0.001,
        Some("cm") => 10.0,
        Some("uin") => 2.54e-5,
        _ => 1.0,
    }
}

/// A loop of two pieces sharing both ends, each a circular arc (100) or a line (110), given in model
/// space alone (a curve on a surface, 142, with no parameter-space curve), has its direction decided
/// by rounding. The kernel
/// turns a loop's pieces to run on by their ends; with no parameter-space curve to start from, it
/// starts the first piece at its end away from the second, and with two pieces sharing both ends it
/// compares two distances that are both rounding noise: where the first piece's start comes out the
/// nearer, by a few 1e-14 mm, it runs the first arc backwards and the loop the other way round. A
/// hole of two arcs then ran the way its face's outer loop runs while the face's other holes ran
/// against it; the kernel's orientation pass turns whole faces only, so one edge was used the same
/// way by both of its faces (NIST CTC-02, 03 and 04 written by OCCT: SMLib's Test #98).
///
/// The second piece's end at the first piece's start is moved back along it (an arc along its circle,
/// a line along itself) by 1e-7 mm (plus four times the gap at the pieces' other shared end, up to
/// 1e-6 mm; the kernel sews ends within at least 1e-5 mm), in a copy the 102 is rewritten to name: the
/// first piece's start is then the farther end, and the kernel keeps the loop as the file writes it,
/// its first piece forward. An arc and its chord (a D-shaped loop, NIST CTC-02) come down to rounding
/// the same way. Pieces under a mirror frame are left to [`mirrored_arcs`].
fn two_piece_loops(cards: &[String], p_start: usize, des: &[Entry], delim: char, rdelim: char, mm: f64, edits: &mut Edits, notes: &mut Vec<String>) {
    let by_seq: HashMap<usize, &Entry> = des.iter().map(|e| (e.seq, e)).collect();
    let rec = |e: &Entry| parameters(cards, p_start, e, delim, rdelim);
    let num = |v: &[String], k: usize| v.get(k).and_then(|s| real(s));
    let ptr = |v: &[String], k: usize| v.get(k).and_then(|s| s.parse::<usize>().ok()).and_then(|s| by_seq.get(&s).copied());
    let det3 = |m: &[[f64; 4]; 3]| {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let dist = |a: [f64; 3], b: [f64; 3]| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt();
    let mut done: Vec<usize> = Vec::new();
    for cos in des.iter().filter(|e| e.typ == 142) {
        let p = rec(cos);
        if ptr(&p, 3).is_some() {
            continue;
        }
        let Some(c) = ptr(&p, 4).filter(|c| c.typ == 102) else { continue };
        if done.contains(&c.seq) {
            continue;
        }
        let q = rec(c);
        if num(&q, 1) != Some(2.0) {
            continue;
        }
        let (Some(a), Some(b)) = (ptr(&q, 2), ptr(&q, 3)) else { continue };
        if !matches!(a.typ, 100 | 110) || !matches!(b.typ, 100 | 110) {
            continue;
        }
        // each piece's parameters and frame; its ends in the 102's frame
        let piece = |e: &Entry| -> Option<(Vec<f64>, [[f64; 4]; 3])> {
            let v = rec(e);
            let n = if e.typ == 100 { 7 } else { 6 };
            let x = (1..=n).map(|i| num(&v, i)).collect::<Option<Vec<f64>>>()?;
            Some((x, own_matrix(cards, p_start, &by_seq, e.seq, delim, rdelim)))
        };
        let (Some((va, ma)), Some((vb, mb))) = (piece(a), piece(b)) else { continue };
        if det3(&ma) < 0.0 || det3(&mb) < 0.0 {
            continue;
        }
        let ends = |e: &Entry, v: &[f64], m: &[[f64; 4]; 3]| {
            if e.typ == 100 {
                (apply(m, [v[3], v[4], v[0]]), apply(m, [v[5], v[6], v[0]]))
            } else {
                (apply(m, [v[0], v[1], v[2]]), apply(m, [v[3], v[4], v[5]]))
            }
        };
        let ((sa, ea), (sb, eb)) = (ends(a, &va, &ma), ends(b, &vb, &mb));
        if dist(sa, ea) * mm <= 1e-6 || dist(sb, eb) * mm <= 1e-6 {
            continue; // a closed piece (a full circle) is not one of two pieces
        }
        // which end of the second piece meets the first piece's start, and the gap at the other shared end
        let (at_start, gap_s, gap_m) = if dist(sa, eb) + dist(ea, sb) <= dist(sa, sb) + dist(ea, eb) {
            (false, dist(sa, eb), dist(ea, sb))
        } else {
            (true, dist(sa, sb), dist(ea, eb))
        };
        let delta = 1e-7 + 4.0 * gap_m * mm;
        if gap_s * mm > 1e-6 || delta > 1e-6 {
            continue; // not one loop, or its ends too far apart to settle
        }
        // move that end back along the second piece by delta (in the file's unit)
        let mut tokens = rec(b);
        if b.typ == 100 {
            let rb = (vb[3] - vb[1]).hypot(vb[4] - vb[2]);
            if !(rb > 0.0) {
                continue;
            }
            let turn = (delta / mm) / rb * if at_start { 1.0 } else { -1.0 };
            let (k, cx, cy) = (if at_start { 3 } else { 5 }, vb[1], vb[2]);
            let (x, y) = (vb[k] - cx, vb[k + 1] - cy);
            let (sn, cs) = turn.sin_cos();
            tokens[k + 1] = format!("{:?}", cx + x * cs - y * sn);
            tokens[k + 2] = format!("{:?}", cy + x * sn + y * cs);
        } else {
            let (from, to) = if at_start { (0, 3) } else { (3, 0) };
            let d: Vec<f64> = (0..3).map(|i| vb[to + i] - vb[from + i]).collect();
            let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            if !(len * mm > 10.0 * delta) {
                continue;
            }
            for i in 0..3 {
                tokens[from + i + 1] = format!("{:?}", vb[from + i] + d[i] / len * (delta / mm));
            }
        }
        let copy = edits.copy(b.seq, tokens, None, None);
        let mut record = q.clone();
        record[3] = copy.to_string();
        edits.rewrites.push((c.seq, 102, c.form, record, None));
        done.push(c.seq);
        let kind = |e: &Entry| if e.typ == 100 { "an arc" } else { "a line" };
        notes.push(if a.typ == 100 && b.typ == 100 {
            format!(
                "IGES DE {}: the loop of two arcs DE {} and {} read as written, the second arc's end at the first's start moved back {:.1e} mm (DE {copy})",
                cos.seq, a.seq, b.seq, delta
            )
        } else {
            format!(
                "IGES DE {}: the loop of {} and {} DE {} and {} read as written, the second piece's end at the first's start moved back {:.1e} mm (DE {copy})",
                cos.seq, kind(a), kind(b), a.seq, b.seq, delta
            )
        });
    }
}

/// The kernel restates a surface of revolution (120) whose profile is a line (110) as a STEP
/// surface of revolution of an unbounded line, and the reader then finds no pole where the profile
/// meets the axis: a face with one bound there (a cone's side up to its apex) is refused ("a face
/// around an open surface of revolution with one bound"). Such a line, with an end on the axis
/// (within 1e-9 of the distance, as the reader's pole), is restated here as the same segment written
/// as a B-spline of degree 1 (126, knots 0 0 1 1, its two end points), whose ends the reader keeps:
/// its directory entry takes the new type and parameter lines, appended to the Parameter section,
/// so every entity that names it sees the same segment.
fn profiles(cards: &mut Vec<String>, p_start: usize, des: &[Entry], delim: char, rdelim: char, notes: &mut Vec<String>) {
    let by_seq: HashMap<usize, &Entry> = des.iter().map(|e| (e.seq, e)).collect();
    let mut lines: Vec<(usize, Vec<String>)> = Vec::new();
    for e in des.iter().filter(|e| e.typ == 120) {
        let p = parameters(cards, p_start, e, delim, rdelim);
        let entry = |k: usize| p.get(k).and_then(|s| s.parse::<usize>().ok()).and_then(|s| by_seq.get(&s).copied());
        let (Some(axis), Some(line)) = (entry(1), entry(2)) else { continue };
        if axis.typ != 110 || line.typ != 110 || lines.iter().any(|(s, _)| *s == line.seq) {
            continue;
        }
        let ends = |e: &Entry| -> Option<([f64; 3], [f64; 3], Vec<String>)> {
            let q = parameters(cards, p_start, e, delim, rdelim);
            let v: Vec<f64> = (1..7).map(|k| q.get(k).and_then(|s| real(s))).collect::<Option<_>>()?;
            let m = own_matrix(cards, p_start, &by_seq, e.seq, delim, rdelim);
            Some((apply(&m, [v[0], v[1], v[2]]), apply(&m, [v[3], v[4], v[5]]), q[1..7].to_vec()))
        };
        let (Some((o, b, _)), Some((g0, g1, text))) = (ends(axis), ends(line)) else { continue };
        let d = [b[0] - o[0], b[1] - o[1], b[2] - o[2]];
        let dn = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        if !(dn > 0.0) {
            continue;
        }
        let on_axis = |q: [f64; 3]| {
            let w = [q[0] - o[0], q[1] - o[1], q[2] - o[2]];
            let t = (w[0] * d[0] + w[1] * d[1] + w[2] * d[2]) / (dn * dn);
            let off = [w[0] - t * d[0], w[1] - t * d[1], w[2] - t * d[2]];
            let len = (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt();
            (off[0] * off[0] + off[1] * off[1] + off[2] * off[2]).sqrt() <= 1e-9 * (1.0 + len)
        };
        if on_axis(g0) || on_axis(g1) {
            notes.push(format!("IGES DE {}: the line profile of the surface of revolution DE {} read as a B-spline of degree 1 (an end on the axis)", line.seq, e.seq));
            lines.push((line.seq, text));
        }
    }
    if lines.is_empty() {
        return;
    }
    let last_p = cards.iter().rposition(|l| l.as_bytes().get(72) == Some(&b'P')).unwrap_or(cards.len().saturating_sub(1));
    let zeros = cards.get(last_p).and_then(|l| l.get(73..74)) == Some("0");
    let mut count = cards.iter().filter(|l| l.as_bytes().get(72) == Some(&b'P')).count();
    let mut added = Vec::new();
    for (seq, text) in lines {
        let Some(e) = by_seq.get(&seq) else { continue };
        // K = 1, degree 1, planar, open, polynomial, not periodic; knots, weights, the two ends,
        // parameters 0 to 1, a zero normal.
        let mut tokens: Vec<String> = ["126", "1", "1", "1", "0", "1", "0", "0.", "0.", "1.", "1.", "1.", "1."].map(String::from).to_vec();
        tokens.extend(text);
        tokens.extend(["0.", "1.", "0.", "0.", "0."].map(String::from));
        let mut records = vec![String::new()];
        let n = tokens.len();
        for (k, t) in tokens.into_iter().enumerate() {
            let piece = format!("{t}{}", if k + 1 == n { rdelim } else { delim });
            if records.last().is_some_and(|r| r.len() + piece.len() > 64) {
                records.push(String::new());
            }
            if let Some(r) = records.last_mut() {
                r.push_str(&piece);
            }
        }
        let first = count + 1;
        for r in &records {
            count += 1;
            added.push(if zeros { format!("{r:<64}{seq:>8}P{count:0>7}") } else { format!("{r:<64}{seq:>8}P{count:>7}") });
        }
        // Directory fields are right-justified integers; blanks before them are always read.
        let (one, two) = (e.second - 1, e.second);
        cards[one].replace_range(0..16, &format!("{:>8}{first:>8}", 126));
        cards[two].replace_range(0..8, &format!("{:>8}", 126));
        cards[two].replace_range(24..40, &format!("{:>8}{:>8}", records.len(), 0));
    }
    let at = last_p + 1;
    cards.splice(at..at, added);
    if let Some(t) = cards.iter_mut().find(|l| l.as_bytes().get(72) == Some(&b'T')) {
        if t.get(24..25) == Some("P") {
            t.replace_range(25..32, &if zeros { format!("{count:0>7}") } else { format!("{count:>7}") });
        }
    }
}

/// The length unit of Global fields 14 (flag) and 15 (name), as v16 section 4.6's `unit`: the flag's
/// unit (IGES 5.3 table 3), the name for flag 3, `None` when neither is known.
fn unit_name(flag: &str, name: &str) -> Option<String> {
    let known = ["in", "mm", "", "ft", "mi", "m", "km", "mil", "um", "cm", "uin"];
    let from_name = |n: &str| -> Option<String> {
        let n = n.trim().to_ascii_lowercase();
        let n = match n.as_str() { "inch" => "in", "mm" | "in" | "ft" | "mi" | "m" | "km" | "mil" | "um" | "cm" | "uin" => n.as_str(), _ => return None };
        Some(n.to_string())
    };
    match flag.trim().parse::<usize>() {
        Ok(3) => from_name(name),
        Ok(k) if (1..=11).contains(&k) && !known[k - 1].is_empty() => Some(known[k - 1].to_string()),
        _ => from_name(name),
    }
}

/// v16 section 4.6: the transformation matrices (124) that place bodies must be proper rigid
/// motions: a mirror (determinant -1) or a scale (a column not of unit length within 1e-9) is
/// `CAD_IMPORT` `placement`, `params` `{"occurrence", "determinant", "scale"}` as section 4.2's,
/// `occurrence` null (the matrix is the entity's own, not a product's) and `scale` the three column
/// lengths. A body is placed by the transform (directory entry field 7) of a solid (186), a subfigure
/// definition or instance (308, 408) or a group (402), and by the 124s that such a 124 is itself
/// transformed by. A 124 that only frames a curve, a point or a surface (a surface of revolution's,
/// say) is geometry, not a placement: the kernel maps the entity's points through it, a mirror
/// included, so it is read and not checked (maintainer decision 2026-12-22; an OCCT-written NIST
/// CTC-01, whose surfaces of revolution are framed by mirrors, reads to its validation volume).
fn rigid(cards: &[String], p_start: usize, des: &[Entry], delim: char, rdelim: char) -> Result<(), Error> {
    let by_seq: HashMap<usize, &Entry> = des.iter().map(|e| (e.seq, e)).collect();
    let mut used = std::collections::BTreeSet::new();
    let mut next: Vec<usize> =
        des.iter().filter(|e| matches!(e.typ, 186 | 308 | 402 | 408) && e.xform > 0).map(|e| e.xform as usize).collect();
    while let Some(seq) = next.pop() {
        if !used.insert(seq) {
            continue;
        }
        if let Some(e) = by_seq.get(&seq).filter(|e| e.typ == 124 && e.xform > 0) {
            next.push(e.xform as usize);
        }
    }
    for e in des.iter().filter(|e| e.typ == 124 && used.contains(&e.seq)) {
        let p = parameters(cards, p_start, e, delim, rdelim);
        let m = |k: usize| p.get(1 + k).and_then(|s| real(s)).unwrap_or(0.0);
        // rows (R11 R12 R13 T1), (R21 R22 R23 T2), (R31 R32 R33 T3)
        let r = [[m(0), m(1), m(2)], [m(4), m(5), m(6)], [m(8), m(9), m(10)]];
        let det = r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1]) - r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0])
            + r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0]);
        let cols: Vec<f64> = (0..3).map(|j| (0..3).map(|i| r[i][j] * r[i][j]).sum::<f64>().sqrt()).collect();
        if det < 0.0 || cols.iter().any(|c| (c - 1.0).abs() > 1e-9) {
            return Err(refused(
                "placement",
                format!("IGES DE {}: the transformation matrix is not a proper rigid motion (determinant {det})", e.seq),
                json!({"occurrence": null, "determinant": det, "scale": cols}),
            ));
        }
    }
    Ok(())
}

/// The translated solids that come from 186 entities, by item: the DE of each and of its faces.
fn names(cards: &[String], p_start: usize, des: &[Entry], delim: char, rdelim: char, step_text: &str, warnings: &[String]) -> HashMap<u64, (u64, Vec<u64>)> {
    let by_seq: HashMap<usize, &Entry> = des.iter().map(|e| (e.seq, e)).collect();
    let ints = |e: &Entry| -> Vec<i64> { parameters(cards, p_start, e, delim, rdelim).iter().map(|s| s.parse().unwrap_or(0)).collect() };
    let unread_solid = |seq: usize| warnings.iter().any(|w| w.contains(&format!(", DE {seq} (type 186")) && w.contains("not read"));
    let unread_face = |seq: i64| warnings.iter().any(|w| w.starts_with(&format!("face {seq}: not read")));
    // The faces of a 514 shell, in list order, without those the translation could not read.
    let shell_faces = |shell: i64| -> Vec<u64> {
        let Some(e) = usize::try_from(shell).ok().and_then(|s| by_seq.get(&s)) else { return Vec::new() };
        if e.typ != 514 {
            return Vec::new();
        }
        let p = ints(e);
        let n = p.get(1).copied().unwrap_or(0).max(0) as usize;
        (0..n).filter_map(|k| p.get(2 + 2 * k).copied()).filter(|&f| !unread_face(f)).map(|f| f as u64).collect()
    };
    let expected: Vec<(u64, Vec<u64>)> = des
        .iter()
        .filter(|e| e.typ == 186 && !unread_solid(e.seq))
        .map(|e| {
            let p = ints(e);
            let mut faces = shell_faces(p.get(1).copied().unwrap_or(0));
            let voids = p.get(3).copied().unwrap_or(0).clamp(0, 10_000) as usize;
            for k in 0..voids {
                faces.extend(shell_faces(p.get(4 + 2 * k).copied().unwrap_or(0)));
            }
            (e.seq as u64, faces)
        })
        .collect();
    // The translation's solids in order, each with its faces in order. The kernel writes the 186
    // solids first, in DE order, so their entity numbers rise in that order; the entities are a
    // map, so they are sorted by number before they are matched.
    let entities = step_entities(step_text);
    let mut solid_items: Vec<u64> = entities
        .iter()
        .filter(|(_, t)| t.starts_with("MANIFOLD_SOLID_BREP(") || t.starts_with("BREP_WITH_VOIDS("))
        .map(|(n, _)| *n)
        .collect();
    solid_items.sort_unstable();
    solid_items.truncate(expected.len());
    let mut out = HashMap::new();
    for (item, (de, faces)) in solid_items.into_iter().zip(expected) {
        let got = solid_faces(&entities, item);
        // The names hold only when the counts agree (a face with no bounds is left out silently).
        if got.len() == faces.len() {
            out.insert(item, (de, faces));
        }
    }
    out
}

/// `#n=TEXT;` lines of a STEP exchange the kernel wrote (one entity per line).
fn step_entities(text: &str) -> HashMap<u64, String> {
    text.lines()
        .filter_map(|l| {
            let l = l.strip_prefix('#')?;
            let (n, rest) = l.split_once('=')?;
            Some((n.parse().ok()?, rest.trim_end_matches(';').to_string()))
        })
        .collect()
}

/// The references `#k` of a STEP entity's text, in order.
fn refs(text: &str) -> Vec<u64> {
    let mut out = Vec::new();
    let b = text.as_bytes();
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'#' {
            let j = (i + 1..b.len()).find(|&j| !b[j].is_ascii_digit()).unwrap_or(b.len());
            if let Ok(n) = text[i + 1..j].parse() {
                out.push(n);
            }
            i = j;
        } else {
            i += 1;
        }
    }
    out
}

/// The ADVANCED_FACE entities of a translated solid, outer shell first, in their shells' order.
fn solid_faces(entities: &HashMap<u64, String>, item: u64) -> Vec<u64> {
    let Some(solid) = entities.get(&item) else { return Vec::new() };
    let mut faces = Vec::new();
    for shell in refs(solid) {
        if let Some(t) = entities.get(&shell).filter(|t| t.starts_with("CLOSED_SHELL(") || t.starts_with("ORIENTED_CLOSED_SHELL(")) {
            faces.extend(refs(t).into_iter().filter(|f| entities.get(f).is_some_and(|t| t.starts_with("ADVANCED_FACE("))));
        }
    }
    faces
}

/// `--iges-list`: input `{"protocol": 8, "text"}`; the reply of `--step-list` for the file's
/// translation, with `"format": "iges"`, each solid's `item` its 186 DE number and `"naming":
/// "de"`, or its translation's item and `"naming": "translation"` for a body sewn from surfaces.
/// `names` stays the product names of `--step-list` (version 7 section 4), and `occurrence` and
/// `names` leave out the restatement's own root product (`unroot`).
pub fn list(raw: &[u8]) -> Result<Value, Error> {
    let input: Value = serde_json::from_slice(raw).map_err(|e| Error::new("CAD_SCHEMA", "", format!("Invalid IGES list request: {e}")))?;
    let object = input.as_object().ok_or_else(|| Error::new("CAD_SCHEMA", "", "An IGES list request is an object"))?;
    if let Some(key) = object.keys().find(|k| !matches!(k.as_str(), "protocol" | "text")) {
        return Err(Error::new("CAD_SCHEMA", format!("/{key}"), "Unknown key in an IGES list request"));
    }
    if object.get("protocol") != Some(&json!(step::PROTOCOL)) {
        return Err(Error::new("CAD_WORKER", "/protocol", format!("An IGES list request takes protocol {}", step::PROTOCOL)));
    }
    let text = object.get("text").and_then(Value::as_str).ok_or_else(|| Error::new("CAD_SCHEMA", "/text", "An IGES list request needs its text"))?;
    step::listing_started(text.len());
    if !is_iges(text) {
        return Err(refused("format", "The file is not an IGES file", json!({"format": null, "found": text.chars().take(80).collect::<String>()})));
    }
    let prepared = prepare(text)?;
    let mm = mm_per_unit(prepared.unit.as_deref());
    // The STEP listing's reply (step::list_reply): the same keys, `measure_reliable` and the structured
    // `issues` included, for the translation's solids.
    let mut reply = step::listing(&prepared.step).map_err(|e| nonmanifold_reason(e, text, &prepared.step, mm))?;
    reply["format"] = json!("iges");
    let mut warnings = prepared.warnings.clone();
    if let Some(w) = reply["warnings"].as_array() {
        warnings.extend(w.iter().filter_map(Value::as_str).map(String::from));
    }
    reply["warnings"] = json!(warnings);
    // The translation's own warnings and the worker's notes, first (in the same order as their strings):
    // a note of the worker's pre-pass is `repaired`, its item the IGES DE it names; the translation's own
    // are whole-file issues. The kernel's issues after them, their items the 186 DE numbers where the
    // solids' are.
    let mut issues: Vec<Value> = prepared
        .warnings
        .iter()
        .map(|w| match repaired_note(w) {
            Some(de) => step::issue("repaired", Some(de), None, &[], json!({"times": 1}), w),
            None => step::issue("file", None, None, &[], json!({"times": 1}), w),
        })
        .collect();
    if let Some(found) = reply["issues"].as_array() {
        for i in found {
            let mut i = i.clone();
            if let Some((de, _)) = i["item"].as_u64().and_then(|item| prepared.solids.get(&item)) {
                i["item"] = json!(de);
            }
            issues.push(i);
        }
    }
    reply["issues"] = json!(issues);
    if let Some(solids) = reply["solids"].as_array_mut() {
        for s in solids {
            unroot(s)?;
            s["unit"] = json!(prepared.unit);
            let item = s["item"].as_u64().unwrap_or(0);
            match prepared.solids.get(&item) {
                Some((de, _)) => {
                    s["item"] = json!(de);
                    s["naming"] = json!("de");
                    // cad_document_v16.md section 4.5: a face colour or a converted face names its face as the solid's naming
                    // does, here the face's 510 DE (from the translation's face, by the translated item)
                    let names = face_names(&prepared, item);
                    for list in ["face_colors", "converted_faces"] {
                        for c in s.get_mut(list).and_then(Value::as_array_mut).into_iter().flatten() {
                            if let Some(de) = c["face"].as_u64().and_then(|f| names.get(&f)) {
                                c["face"] = json!(de);
                            }
                        }
                    }
                }
                None => s["naming"] = json!("translation"),
            }
        }
    }
    Ok(reply)
}

/// The kernel's restatement hangs everything it reads under one root product of its own, named
/// "Import", which the IGES file does not have: every solid's occurrence starts with that root's
/// index 0 and its names with "Import". The listing leaves the root out, so that a solid outside
/// the file's own products (402, 308) has the occurrence `[]` and the names `[]`, as a STEP solid
/// outside every product (version 7 section 4); `import` puts the 0 back. A path that does not
/// start at that root would be a restatement this worker does not know, and is refused.
fn unroot(solid: &mut Value) -> Result<(), Error> {
    let starts = solid["occurrence"].as_array().and_then(|o| o.first()).and_then(Value::as_u64) == Some(0)
        && solid["names"].as_array().and_then(|n| n.first()).and_then(Value::as_str) == Some(ROOT);
    if !starts {
        return Err(Error::new("CAD_WORKER", "", "The IGES restatement has no root product of its own"));
    }
    for key in ["occurrence", "names"] {
        if let Some(a) = solid[key].as_array_mut() {
            a.remove(0);
        }
    }
    Ok(())
}

/// The name of the kernel restatement's root product (`unroot`).
const ROOT: &str = "Import";

/// The sentence an IGES import's refusal for a part that does not close ends with (v16 section 4.6, Q13).
pub const STEP_HINT: &str = "The IGES file is read at the resolution it states; the same part saved as a STEP file, which keeps its system's own tolerances, may read where this file does not.";

/// The solid `item` at `occurrence` of IGES `text`: `step::import_with` of the translation, with its
/// faces named by their 510 DE numbers when `item` is a 186 DE (`--iges-list`'s `"naming": "de"`),
/// else by the translation's face numbers. With `open_ok` (a `repair` of its body follows, v16
/// sections 4.4 and 5.1), a solid that is not closed is kept as read rather than refused `open`.
pub fn import_with(text: &str, item: u64, occurrence: &[usize], analytic: bool, open_ok: bool, accept: bool, solids: usize) -> Result<(step::Imported, Option<Value>), Error> {
    let prepared = PREPARED.get(text, prepare)?;
    let found = prepared.solids.iter().find(|(_, (de, _))| *de == item).map(|(t, (_, faces))| (*t, faces.clone()));
    let (translated, faces) = match found {
        Some((t, faces)) => (t, Some(faces)),
        None => (item, None),
    };
    // The listed occurrence leaves out the restatement's root (`unroot`): put its index back.
    let rooted: Vec<usize> = std::iter::once(0).chain(occurrence.iter().copied()).collect();
    let mm = mm_per_unit(prepared.unit.as_deref());
    let (mut imported, surfaces) = step::import_read(&prepared.step, translated, &rooted, analytic, open_ok, accept, solids).map_err(|e| nonmanifold_reason(e, text, &prepared.step, mm)).map_err(|mut e| {
        if let Some(p) = e.params.as_mut().filter(|p| p.get("occurrence").is_some()) {
            p["occurrence"] = json!(occurrence);
        }
        // v16 section 4.6 (Q13): the part is read at the resolution the file states, and a part that does not
        // close there is refused; the same part saved as STEP, with its system's own tolerances, may read.
        let reason = e.params.as_ref().and_then(|p| p.get("reason")).and_then(Value::as_str);
        if e.code == "CAD_IMPORT" && matches!(reason, Some("invalid" | "open")) {
            let sep = match e.message.trim_end_matches(' ').chars().last() {
                None | Some('\n') => "",
                Some('.') => " ",
                Some(_) => ". ",
            };
            let kept = e.message.trim_end_matches(' ').len();
            e.message.truncate(kept);
            e.message.push_str(sep);
            e.message.push_str(STEP_HINT);
        }
        e
    })?;
    if faces.is_some() {
        let to_de = face_names(&prepared, translated);
        imported.face_origin = imported.face_origin.iter().map(|f| to_de.get(f).copied().unwrap_or(*f)).collect();
    }
    Ok((imported, surfaces))
}

/// v16 section 4.4: a translation with no solid whose faces share edges three ways or more is refused
/// as `nonmanifold`, its faces named by their IGES numbers (144 or 143 directory entries): each
/// restated face is the trimmed or bounded surface whose boundary pieces' end points cover the most of
/// its vertices (within 0.11 mm: the reader joins a boundary's pieces across gaps up to 0.1 mm), then
/// the most of whose end points it covers, then the lowest number. `None` when no edge is used three
/// times or more.
/// A STEP-path refusal of the translation, its faces renamed when it is `nonmanifold`.
fn nonmanifold_reason(e: Error, text: &str, step_text: &str, mm: f64) -> Error {
    let nonmanifold = e.params.as_ref().and_then(|p| p.get("reason")).and_then(Value::as_str) == Some("nonmanifold");
    if nonmanifold { nonmanifold_des(text, step_text, mm).unwrap_or(e) } else { e }
}

fn nonmanifold_des(text: &str, step_text: &str, mm: f64) -> Option<Error> {
    let (n, faces) = step::edges_over_two(step_text)?;
    let entities = step_entities(step_text);
    let point = |id: u64| -> Option<[f64; 3]> {
        let mut t = entities.get(&id)?;
        if t.starts_with("VERTEX_POINT") {
            t = entities.get(refs(t).first()?)?;
        }
        let inner = t.rsplit_once('(')?.1.split_once(')')?.0;
        let v: Vec<f64> = inner.split(',').filter_map(|x| x.trim().parse().ok()).collect();
        (v.len() == 3).then(|| [v[0], v[1], v[2]])
    };
    let kind = |id: &u64, k: &str| entities.get(id).is_some_and(|t| t.starts_with(k));
    let vertices = |face: u64| -> Vec<[f64; 3]> {
        let mut out = Vec::new();
        for b in entities.get(&face).map(|t| refs(t)).unwrap_or_default().iter().filter(|b| kind(b, "FACE_BOUND") || kind(b, "FACE_OUTER_BOUND")) {
            let Some(l) = entities.get(b).and_then(|t| refs(t).into_iter().find(|l| kind(l, "EDGE_LOOP"))) else { continue };
            for oe in entities.get(&l).map(|t| refs(t)).unwrap_or_default().iter().filter(|o| kind(o, "ORIENTED_EDGE")) {
                let Some(e) = entities.get(oe).and_then(|t| refs(t).into_iter().find(|e| kind(e, "EDGE_CURVE"))) else { continue };
                for v in entities.get(&e).map(|t| refs(t)).unwrap_or_default().into_iter().take(2) {
                    if let Some(p) = point(v) {
                        out.push(p);
                    }
                }
            }
        }
        out
    };
    let surfaces = surface_ends(text, mm);
    let near = |p: &[f64; 3], set: &[[f64; 3]]| set.iter().any(|q| ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt() <= 0.11);
    let mut des: Vec<u64> = faces
        .iter()
        .filter_map(|&f| {
            let vs = vertices(f);
            surfaces
                .iter()
                .map(|(de, ends)| {
                    let covered = vs.iter().filter(|v| near(v, ends)).count();
                    let back = ends.iter().filter(|q| near(q, &vs)).count() as f64 / ends.len().max(1) as f64;
                    (covered, back, std::cmp::Reverse(*de))
                })
                .filter(|(covered, _, _)| *covered > 0)
                .max_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)).then(a.2.cmp(&b.2)))
                .map(|(_, _, std::cmp::Reverse(de))| de)
        })
        .collect();
    des.sort_unstable();
    des.dedup();
    des.truncate(step::MAX_NONMANIFOLD_FACES);
    Some(step::nonmanifold(n, &des))
}

/// Each trimmed (144) or bounded (143) surface of an IGES text with the end points of its boundary
/// curves' pieces in model space, in millimetres (`mm` per file unit): lines (110), circular arcs
/// (100), conic arcs (104), B-splines (126, their end control points) and composites (102) of them,
/// each under its 124 chain and its boundary's and surface's.
fn surface_ends(text: &str, mm: f64) -> Vec<(u64, Vec<[f64; 3]>)> {
    let cards = cards(text);
    let p_start = cards.iter().position(|l| l.as_bytes().get(72) == Some(&b'P')).unwrap_or(cards.len());
    let global: String = cards.iter().filter(|l| l.as_bytes().get(72) == Some(&b'G')).map(|l| l.get(0..72).unwrap_or("")).collect();
    let g = global_fields(&global);
    let delim = g.first().and_then(|f| f.chars().next()).unwrap_or(',');
    let rdelim = g.get(1).and_then(|f| f.chars().next()).unwrap_or(';');
    let des = directory(&cards);
    let by_seq: HashMap<usize, &Entry> = des.iter().map(|e| (e.seq, e)).collect();
    let rec = |seq: usize| by_seq.get(&seq).map(|e| parameters(&cards, p_start, e, delim, rdelim)).unwrap_or_default();
    let own = |seq: usize| own_matrix(&cards, p_start, &by_seq, seq, delim, rdelim);
    let then = |outer: &[[f64; 4]; 3], inner: &[[f64; 4]; 3]| -> [[f64; 4]; 3] {
        let mut out = [[0.0; 4]; 3];
        for i in 0..3 {
            for j in 0..4 {
                out[i][j] = (0..3).map(|k| outer[i][k] * inner[k][j]).sum::<f64>() + if j == 3 { outer[i][3] } else { 0.0 };
            }
        }
        out
    };
    let num = |v: &[String], k: usize| v.get(k).and_then(|s| real(s));
    let ptr = |v: &[String], k: usize| v.get(k).and_then(|s| s.parse::<usize>().ok()).filter(|s| by_seq.contains_key(s));
    fn ends_of(
        seq: usize,
        m: [[f64; 4]; 3],
        depth: usize,
        out: &mut Vec<[f64; 3]>,
        typ: &dyn Fn(usize) -> i64,
        rec: &dyn Fn(usize) -> Vec<String>,
        own: &dyn Fn(usize) -> [[f64; 4]; 3],
        then: &dyn Fn(&[[f64; 4]; 3], &[[f64; 4]; 3]) -> [[f64; 4]; 3],
    ) {
        let v = rec(seq);
        let m = then(&m, &own(seq));
        let num = |k: usize| v.get(k).and_then(|s| real(s));
        let mut put = |p: [f64; 3]| out.push(apply(&m, p));
        match typ(seq) {
            102 if depth < 8 => {
                let n = num(1).unwrap_or(0.0).max(0.0) as usize;
                for k in 0..n.min(10_000) {
                    if let Some(c) = v.get(2 + k).and_then(|s| s.parse::<usize>().ok()) {
                        ends_of(c, m, depth + 1, out, typ, rec, own, then);
                    }
                }
            }
            110 => {
                if let (Some(a), Some(b), Some(c), Some(d), Some(e), Some(f)) = (num(1), num(2), num(3), num(4), num(5), num(6)) {
                    put([a, b, c]);
                    put([d, e, f]);
                }
            }
            100 => {
                if let (Some(z), Some(sx), Some(sy), Some(ex), Some(ey)) = (num(1), num(4), num(5), num(6), num(7)) {
                    put([sx, sy, z]);
                    put([ex, ey, z]);
                }
            }
            104 => {
                if let (Some(z), Some(sx), Some(sy), Some(ex), Some(ey)) = (num(7), num(8), num(9), num(10), num(11)) {
                    put([sx, sy, z]);
                    put([ex, ey, z]);
                }
            }
            126 => {
                let k = num(1).unwrap_or(0.0).max(0.0) as usize;
                let mm_ = num(2).unwrap_or(0.0).max(0.0) as usize;
                let at = 7 + (k + mm_ + 2) + (k + 1);
                for i in [at, at + 3 * k] {
                    if let (Some(a), Some(b), Some(c)) = (num(i), num(i + 1), num(i + 2)) {
                        put([a, b, c]);
                    }
                }
            }
            _ => {}
        }
    }
    let typ = |seq: usize| by_seq.get(&seq).map(|e| e.typ).unwrap_or(0);
    let mut out = Vec::new();
    for e in des.iter().filter(|e| e.typ == 144 || e.typ == 143) {
        let p = rec(e.seq);
        let m = own(e.seq);
        let mut ends = Vec::new();
        // the boundaries' model-space curves: a 144's outer and inner 142s (their C), a 143's 141s
        let bounds: Vec<usize> = if e.typ == 144 {
            let n2 = num(&p, 3).unwrap_or(0.0).max(0.0) as usize;
            std::iter::once(4).chain(5..5 + n2.min(10_000)).filter_map(|k| ptr(&p, k)).collect()
        } else {
            let n = num(&p, 3).unwrap_or(0.0).max(0.0) as usize;
            (4..4 + n.min(10_000)).filter_map(|k| ptr(&p, k)).collect()
        };
        for b in bounds {
            let q = rec(b);
            let mb = then(&m, &own(b));
            match typ(b) {
                142 => {
                    if let Some(c) = ptr(&q, 4) {
                        ends_of(c, mb, 0, &mut ends, &typ, &rec, &own, &then);
                    }
                }
                141 => {
                    let n = num(&q, 4).unwrap_or(0.0).max(0.0) as usize;
                    let mut idx = 5;
                    for _ in 0..n.min(10_000) {
                        if let Some(c) = ptr(&q, idx) {
                            ends_of(c, mb, 0, &mut ends, &typ, &rec, &own, &then);
                        }
                        let k = num(&q, idx + 2).unwrap_or(0.0).max(0.0) as usize;
                        idx += 3 + k;
                    }
                }
                _ => ends_of(b, mb, 0, &mut ends, &typ, &rec, &own, &then),
            }
        }
        let ends: Vec<[f64; 3]> = ends.into_iter().map(|p| [p[0] * mm, p[1] * mm, p[2] * mm]).collect();
        out.push((e.seq as u64, ends));
    }
    out
}

/// The IGES DE a note of the worker's pre-pass names ("IGES DE n: …", what it rewrote before the
/// kernel read the file), or `None` for any other warning.
fn repaired_note(w: &str) -> Option<u64> {
    const NOTES: [&str; 6] = [
        ": conic arc of form 0 read as form ",
        ": the line profile of the surface of revolution DE ",
        ": a circular arc under a mirror frame read under a proper frame ",
        " of its model-space curve runs against its parameter-space curve; read the other way round ",
        " read as written, the second arc's end at the first's start moved back ",
        " read as written, the second piece's end at the first's start moved back ",
    ];
    let rest = w.strip_prefix("IGES DE ")?;
    let digits: String = rest.chars().take_while(char::is_ascii_digit).collect();
    if NOTES.iter().any(|n| w.contains(n)) { digits.parse().ok() } else { None }
}

/// The face numbers of the translated solid `translated` as its listing names them: each restated
/// STEP face (ADVANCED_FACE) to the 510 DE it came from, for a solid named by its 186 (`"naming":
/// "de"`); empty for one named by the translation, whose faces keep the restated numbers. For any
/// per-face value a listing or an import gives by face (face references, `face_colors`).
pub fn face_names(prepared: &Prepared, translated: u64) -> HashMap<u64, u64> {
    let all = prepared.names.get_or_init(|| {
        let entities = step_entities(&prepared.step);
        prepared.solids.iter().map(|(&t, (_, faces))| (t, solid_faces(&entities, t).into_iter().zip(faces.iter().copied()).collect())).collect()
    });
    all.get(&translated).cloned().unwrap_or_default()
}
