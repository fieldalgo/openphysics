// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! The length unit a STEP file states for each of its solids (cad_document_v16.md section 4.6).
//!
//! The kernel converts every length to millimetres and reads a unit it cannot make out as
//! millimetres (or, for an SI prefix it does not know, metres) without saying so, and keeps no
//! record of what it read. A part would then come in a thousand times too large, or 25.4 times too
//! small, as a success. This module reads the unit from the file itself, with the kernel's own
//! Part 21 parser, and tells apart a unit that is stated and readable, one that is stated and is
//! not, and none.
use crate::document::Error;
use serde_json::{Value, json};
use solidcraft_kernel as kernel;
use solidcore_step::p21::{Entity, Exchange, Param, parse};

/// What a file says about the length unit of one solid.
#[derive(Clone, Debug, PartialEq)]
pub enum Unit {
    /// Millimetres per unit.
    Stated(f64),
    /// A unit is stated and cannot be used: why, in words.
    Unreadable(String),
    /// No length unit is stated for the solid.
    Missing,
}

/// The names of v16 section 4.6, by millimetres per unit.
const NAMES: [(&str, f64); 10] = [
    ("in", 25.4), ("mm", 1.0), ("ft", 304.8), ("mi", 1_609_344.0), ("m", 1000.0), ("km", 1e6),
    ("mil", 0.0254), ("um", 1e-3), ("cm", 10.0), ("uin", 25.4e-6),
];

fn same(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * a.abs().max(b.abs())
}

impl Unit {
    /// The unit's name when it is one of section 4.6's.
    pub fn name(&self) -> Option<&'static str> {
        match self {
            Unit::Stated(mm) => NAMES.iter().find(|(_, f)| same(*mm, *f)).map(|(n, _)| *n),
            _ => None,
        }
    }
}

/// The metres of an SI prefix (ISO 10303-41 `si_prefix`); `None` for a word that is not one.
fn prefix(p: Option<&Param>) -> Option<f64> {
    let Some(word) = p.and_then(Param::as_enum) else {
        return matches!(p, Some(Param::Null)).then_some(1.0);
    };
    const PREFIXES: [(&str, f64); 16] = [
        ("EXA", 1e18), ("PETA", 1e15), ("TERA", 1e12), ("GIGA", 1e9), ("MEGA", 1e6), ("KILO", 1e3), ("HECTO", 1e2), ("DECA", 1e1),
        ("DECI", 1e-1), ("CENTI", 1e-2), ("MILLI", 1e-3), ("MICRO", 1e-6), ("NANO", 1e-9), ("PICO", 1e-12), ("FEMTO", 1e-15), ("ATTO", 1e-18),
    ];
    PREFIXES.iter().find(|(n, _)| *n == word).map(|(_, f)| *f)
}

/// Millimetres per length unit `#id`, or why it cannot be read.
fn millimetres(ex: &Exchange, id: u64, depth: usize) -> Result<f64, String> {
    let e = ex.get(id).ok_or_else(|| format!("#{id} is not in the file"))?;
    if depth > 4 {
        return Err(format!("#{id} is defined through itself"));
    }
    if let Some(si) = e.record("SI_UNIT") {
        if si.get(1).and_then(Param::as_enum) != Some("METRE") {
            return Err(format!("#{id} is an SI unit of length that is not the metre"));
        }
        return prefix(si.first()).map(|f| 1000.0 * f).ok_or_else(|| format!("#{id} has an SI prefix that does not exist"));
    }
    if let Some(cb) = e.record("CONVERSION_BASED_UNIT") {
        let factor = cb.get(1).and_then(Param::as_ref_id).and_then(|m| ex.get(m)).map(Entity::params).unwrap_or(&[]);
        let value = factor.first().and_then(Param::as_f64).filter(|v| v.is_finite() && *v > 0.0);
        let (Some(value), Some(base)) = (value, factor.get(1).and_then(Param::as_ref_id)) else {
            return Err(format!("the conversion factor of #{id} is not a positive number of another unit"));
        };
        let mm = value * millimetres(ex, base, depth + 1)?;
        return if mm.is_finite() && mm > 0.0 { Ok(mm) } else { Err(format!("the size of #{id} is out of range")) };
    }
    Err(format!("#{id} names no size"))
}

/// The length unit of the representation context `id`.
fn of_context(ex: &Exchange, id: u64) -> Unit {
    let Some(e) = ex.get(id) else { return Unit::Unreadable(format!("the context #{id} is not in the file")) };
    let Some(listed) = e.record("GLOBAL_UNIT_ASSIGNED_CONTEXT").and_then(|r| r.first()).and_then(Param::as_list) else { return Unit::Missing };
    let mut found: Option<f64> = None;
    let mut absent = None;
    for id in listed.iter().filter_map(Param::as_ref_id) {
        match ex.get(id) {
            None => absent = Some(id),
            Some(u) if u.has("LENGTH_UNIT") => match millimetres(ex, id, 0) {
                Err(why) => return Unit::Unreadable(why),
                Ok(mm) => match found {
                    Some(other) if !same(mm, other) => return Unit::Unreadable(format!("two length units, of {other} mm and {mm} mm, are stated together")),
                    _ => found = Some(mm),
                },
            },
            Some(_) => {}
        }
    }
    match (found, absent) {
        (Some(mm), _) => Unit::Stated(mm),
        // a unit the list names and the file lacks may be the length unit
        (None, Some(id)) => Unit::Unreadable(format!("the unit #{id} is not in the file")),
        (None, None) => Unit::Missing,
    }
}

/// A STEP file as this module reads it: the contexts of the representations that hold each item.
pub struct Units {
    ex: Exchange,
    contexts: std::collections::HashMap<u64, Vec<u64>>,
}

impl Units {
    /// `None` when the text does not parse (the kernel's reader refuses it itself).
    pub fn read(text: &str) -> Option<Units> {
        let ex = parse(text).ok()?;
        let mut contexts: std::collections::HashMap<u64, Vec<u64>> = std::collections::HashMap::new();
        for e in ex.entities.values() {
            // (name, items, context): a SHAPE_REPRESENTATION or any of its subtypes
            for r in e.records.iter().filter(|r| r.name.ends_with("REPRESENTATION")) {
                let (Some(items), Some(context)) = (r.params.get(1).and_then(Param::as_list), r.params.get(2).and_then(Param::as_ref_id)) else { continue };
                for item in items.iter().filter_map(Param::as_ref_id) {
                    contexts.entry(item).or_default().push(context);
                }
            }
        }
        Some(Units { ex, contexts })
    }

    /// The length unit of the solid `item`: the one its representations agree on.
    pub fn of(&self, item: u64) -> Unit {
        let mut found = Unit::Missing;
        for &c in self.contexts.get(&item).into_iter().flatten() {
            match (of_context(&self.ex, c), &found) {
                (Unit::Unreadable(why), _) => return Unit::Unreadable(why),
                (Unit::Stated(a), Unit::Stated(b)) if !same(a, *b) => {
                    return Unit::Unreadable(format!("the solid is given in units of {b} mm and of {a} mm"));
                }
                (Unit::Stated(a), _) => found = Unit::Stated(a),
                (Unit::Missing, _) => {}
            }
        }
        found
    }

    /// Every item of a representation whose length unit cannot be read, with why (`of` gives them the same).
    pub fn unreadable(&self) -> std::collections::HashMap<u64, String> {
        self.contexts
            .keys()
            .filter_map(|&item| match self.of(item) {
                Unit::Unreadable(why) => Some((item, why)),
                _ => None,
            })
            .collect()
    }

    /// The solids the file defines, by entity number.
    fn solids(&self) -> impl Iterator<Item = u64> + '_ {
        const KINDS: [&str; 3] = ["MANIFOLD_SOLID_BREP", "BREP_WITH_VOIDS", "FACETED_BREP"];
        self.ex.entities.iter().filter(|(_, e)| KINDS.iter().any(|k| e.has(k))).map(|(id, _)| *id)
    }

    /// The entities the file refers to and does not hold.
    fn dangling(&self) -> std::collections::BTreeSet<u64> {
        let mut out = std::collections::BTreeSet::new();
        let mut stack: Vec<&Param> = self.ex.entities.values().flat_map(|e| &e.records).flat_map(|r| &r.params).collect();
        while let Some(p) = stack.pop() {
            match p {
                Param::Ref(id) if self.ex.get(*id).is_none() => {
                    out.insert(*id);
                }
                Param::List(inner) => stack.extend(inner),
                Param::Typed(_, inner) => stack.extend(inner),
                _ => {}
            }
        }
        out
    }

    /// Whether the file places products in one another.
    pub fn assembly(&self) -> bool {
        self.ex.entities.values().any(|e| e.has("NEXT_ASSEMBLY_USAGE_OCCURRENCE"))
    }
}

/// `CAD_IMPORT` `units` (v16 section 4.6) for a STEP solid whose unit is stated and cannot be read.
pub fn refusal(item: u64, why: &str) -> Error {
    Error::coded("CAD_IMPORT", format!("The STEP file's length unit cannot be read, so the size of the solid is unknown: {why}"))
        .with_params(json!({"reason": "units", "format": "step", "item": item, "message": why}))
}

fn count(n: usize, one: &str, many: &str) -> String {
    format!("{n} {}", if n == 1 { one } else { many })
}

/// `#12, #15, #18 and 4 more`: at most five.
fn first_few<'a>(ids: impl ExactSizeIterator<Item = &'a u64>) -> String {
    let n = ids.len();
    let shown: Vec<String> = ids.take(5).map(|id| format!("#{id}")).collect();
    if n > 5 { format!("{} and {} more", shown.join(", "), n - 5) } else { shown.join(", ") }
}

/// Puts what the file says of its units into a `--step-list` reply: each solid's `unit`, and an issue
/// (with its line among the `warnings`) for a solid without one, for one whose unit cannot be read
/// (its measures are then not reliable, and importing it is refused) and for one that hangs outside
/// the file's assembly; and whole-file issues for entities the file refers to and lacks, and for solids it
/// defines that are not listed. Refused when no solid has a unit that can be used and one is unreadable.
pub fn into_listing(reply: &mut Value, units: &Units) -> Result<(), Error> {
    let assembly = units.assembly();
    let mut notes: Vec<(&str, u64, String, String)> = Vec::new();
    let mut unreadable = None;
    let mut usable = false;
    let mut seen = std::collections::HashSet::new();
    for s in reply["solids"].as_array_mut().into_iter().flatten() {
        let item = s["item"].as_u64().unwrap_or(0);
        let name = s["name"].as_str().unwrap_or("").to_string();
        let unit = units.of(item);
        s["unit"] = json!(unit.name());
        let first = seen.insert(item);
        match &unit {
            Unit::Stated(_) => usable = true,
            Unit::Missing => {
                usable = true;
                if first {
                    notes.push(("unit_missing", item, name.clone(), format!("solid #{item}: the file states no length unit for it; it is read in millimetres")));
                }
            }
            Unit::Unreadable(why) => {
                s["measure_reliable"] = json!(false);
                if first {
                    notes.push(("unit_unreadable", item, name.clone(), format!("solid #{item}: its length unit cannot be read ({why}), so it cannot be imported")));
                }
                unreadable.get_or_insert((item, why.clone()));
            }
        }
        if first && assembly && s["occurrence"].as_array().is_some_and(Vec::is_empty) {
            notes.push(("outside_products", item, name, format!("solid #{item}: it belongs to none of the file's products, so its places in the assembly are not known; it is read once, where it is drawn")));
        }
    }
    // What the file holds and the listing does not: a damaged file loses solids and placements this way, and the
    // reader says nothing of a solid that no representation it reads names.
    let mut whole = Vec::new();
    let absent = units.dangling();
    if !absent.is_empty() {
        whole.push(format!("the file refers to {} that it does not hold ({}): it is damaged or incomplete, so solids or their places may be missing",
            count(absent.len(), "entity", "entities"), first_few(absent.iter())));
    }
    let named: std::collections::HashSet<u64> = reply["issues"].as_array().into_iter().flatten().filter_map(|i| i["item"].as_u64()).collect();
    let lost: Vec<u64> = units.solids().filter(|id| !seen.contains(id) && !named.contains(id)).collect();
    // a listing cut at the reader's limit says so itself
    if !lost.is_empty() && reply["solids"].as_array().is_some_and(|s| s.len() < kernel::IMPORT_MAX_BODIES) {
        whole.push(format!("{} of the file ({}) could not be reached through its products and representations, and {} not listed",
            count(lost.len(), "solid", "solids"), first_few(lost.iter()), if lost.len() == 1 { "is" } else { "are" }));
    }
    if let (Some((item, why)), false) = (&unreadable, usable) {
        return Err(refusal(*item, why));
    }
    for message in whole {
        if let Some(issues) = reply["issues"].as_array_mut() {
            issues.push(crate::step::issue("file", None, None, &[], json!({"times": 1}), &message));
        }
        if let Some(warnings) = reply["warnings"].as_array_mut() {
            warnings.push(json!(message));
        }
    }
    for (code, item, part, message) in notes {
        if let Some(issues) = reply["issues"].as_array_mut() {
            issues.push(crate::step::issue(code, Some(item), Some(&part), &[], json!({"times": 1}), &message));
        }
        if let Some(warnings) = reply["warnings"].as_array_mut() {
            warnings.push(json!(message));
        }
    }
    Ok(())
}
