// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! Translate native extrusion history into document-owned face sources and references.
//!
//! A face's `sources` are the document-level origins that SolidCore's extrusion history
//! reports for it: `<extrude>/cap/start`, `<extrude>/cap/end`, `<sketch>/line/<line>` for a
//! side swept by a whole sketch line and `<sketch>/line/<line>/<child>` for one half of a
//! split side. A reference is derived from a face's sources, never from its kernel index.
use super::{Error, FixedTemperature};
use crate::refusal::{Refusal, check};
use kernel::{
    Body,
    api::record::{Region2, Seg2, Vec2},
    history::FaceOrigin,
};
use serde::Serialize;
use solidcraft_kernel as kernel;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

pub struct SketchLine {
    pub id: String,
    pub a: Vec2,
    pub b: Vec2,
}

#[derive(Serialize)]
pub struct BoundaryFace {
    pub index: usize,
    pub reference: Option<String>,
    pub sources: Vec<String>,
    pub area_mm2: f64,
    pub centroid_mm: [f64; 3],
    pub kelvin: Option<f64>,
}

pub struct Naming<'a> {
    pub body: &'a str,
    pub feature: &'a str,
    pub sketch: &'a str,
}

impl Naming<'_> {
    fn prefix(&self) -> String {
        format!("{}/{}/{}", self.body, self.feature, self.sketch)
    }

    fn cap(&self, end: bool) -> String {
        format!("{}/cap/{}", self.feature, if end { "end" } else { "start" })
    }

    /// The face reference that one source names (contract section 5 grammar).
    fn reference(&self, source: &str) -> Option<String> {
        let parts: Vec<_> = source.split('/').collect();
        match parts.as_slice() {
            [f, "cap", end @ ("start" | "end")] if *f == self.feature => {
                Some(format!("{}/{end}", self.prefix()))
            }
            [s, "line", line] if *s == self.sketch => Some(format!("{}/side/{line}", self.prefix())),
            [s, "line", _, child] if *s == self.sketch => {
                Some(format!("{}/side/{child}", self.prefix()))
            }
            _ => None,
        }
    }
}

/// Name the oriented segments passed to the kernel. Child 0 always starts at the
/// authored line's start point, even when the solved outer wire runs backwards.
pub fn extrusion_profile(
    region: &Region2,
    lines: &[SketchLine],
    splits: &HashMap<String, [String; 2]>,
    sketch: &str,
) -> Result<(Region2, Vec<Option<String>>), Error> {
    let near = |a: Vec2, b: Vec2| {
        (a.x - b.x).hypot(a.y - b.y)
            <= 1e-9 + 32. * f64::EPSILON * a.x.hypot(a.y).max(b.x.hypot(b.y))
    };
    let mut result = region.clone();
    result.outer.segs.clear();
    let mut sources = Vec::new();
    let mut applied = 0;
    for seg in &region.outer.segs {
        let Seg2::Line { a, b } = *seg else {
            return Err(Refusal::new(
                "CAD_SKETCH_PROFILE",
                "Expected a straight profile edge",
            ));
        };
        let mut matches = lines
            .iter()
            .filter(|l| (near(l.a, a) && near(l.b, b)) || (near(l.a, b) && near(l.b, a)));
        let line = matches.next().filter(|_| matches.next().is_none());
        if let Some((l, ids)) = line.and_then(|l| splits.get(&l.id).map(|ids| (l, ids))) {
            let m = Vec2::new((a.x + b.x) * 0.5, (a.y + b.y) * 0.5);
            result
                .outer
                .segs
                .extend([Seg2::Line { a, b: m }, Seg2::Line { a: m, b }]);
            let first = usize::from(!near(l.a, a));
            let half = |k: usize| Some(format!("{sketch}/line/{}/{}", l.id, ids[k]));
            sources.extend([half(first), half(1 - first)]);
            applied += 1;
        } else {
            result.outer.segs.push(seg.clone());
            sources.push(line.map(|l| format!("{sketch}/line/{}", l.id)));
        }
    }
    check(
        applied == splits.len(),
        "CAD_REF_UNRESOLVED",
        "Split side does not resolve to one sketch line",
    )?;
    Ok((result, sources))
}

/// The face table, and the expected sources that do not name exactly one face of their own.
pub fn boundary_faces(
    body: &Body,
    naming: &Naming,
    sources: &[Option<String>],
    conditions: &[FixedTemperature],
) -> Result<(Vec<BoundaryFace>, Vec<String>), Error> {
    let history = body.history();
    let mut table = Vec::new();
    for f in body.faces(0.001).map_err(|e| e.to_string())? {
        let origins = history
            .and_then(|h| h.faces.get(f.index))
            .map(|f| f.origins.as_slice())
            .unwrap_or_default();
        let named: BTreeSet<String> = origins
            .iter()
            .filter_map(|o| match o {
                FaceOrigin::Cap { end } => Some(naming.cap(*end)),
                FaceOrigin::Profile { segment } => sources.get(*segment).cloned().flatten(),
                _ => None,
            })
            .collect();
        table.push(BoundaryFace {
            index: f.index,
            reference: None,
            sources: named.into_iter().collect(),
            area_mm2: f.area,
            centroid_mm: [f.centroid.x, f.centroid.y, f.centroid.z],
            kelvin: None,
        });
    }
    table.sort_unstable_by_key(|f| f.index);
    check(
        table.len() == body.face_count() && table.iter().enumerate().all(|(i, f)| f.index == i),
        "CAD_EXTRUDE",
        "Incomplete CAD face table",
    )?;
    let expected: BTreeSet<String> = [naming.cap(false), naming.cap(true)]
        .into_iter()
        .chain(sources.iter().flatten().cloned())
        .collect();
    let mut carriers: BTreeMap<&str, usize> = expected.iter().map(|s| (s.as_str(), 0)).collect();
    for f in &table {
        for s in &f.sources {
            *carriers.entry(s.as_str()).or_default() += 1;
        }
    }
    // A face is named only by a source it alone carries and shares with no other source.
    let mut references = HashMap::new();
    for f in &table {
        if let [s] = f.sources.as_slice()
            && carriers[s.as_str()] == 1
            && let Some(r) = naming.reference(s)
        {
            *references.entry(r).or_insert(0usize) += 1;
        }
    }
    let mut resolved = HashSet::new();
    for f in &mut table {
        if let [s] = f.sources.as_slice()
            && carriers[s.as_str()] == 1
            && let Some(r) = naming.reference(s)
            && references[&r] == 1
        {
            resolved.insert(s.clone());
            f.reference = Some(r);
        }
    }
    let unresolved = carriers
        .keys()
        .filter(|s| !resolved.contains(**s))
        .map(|s| s.to_string())
        .collect();
    let mut seen = HashSet::new();
    for c in conditions {
        check(
            (1.0..=2000.0).contains(&c.kelvin),
            "CAD_RANGE",
            "Fixed temperature must be between 1 and 2000 K",
        )?;
        check(
            seen.insert(&c.face),
            "CAD_CONDITION_OVERLAP",
            "Duplicate CAD boundary condition",
        )?;
        let face = table
            .iter_mut()
            .find(|f| f.reference.as_ref() == Some(&c.face))
            .ok_or_else(|| {
                Refusal::new(
                    "CAD_REF_UNRESOLVED",
                    "CAD boundary reference does not resolve to one face",
                )
            })?;
        face.kelvin = Some(c.kelvin);
    }
    Ok((table, unresolved))
}
