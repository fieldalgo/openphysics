// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! Translate native extrusion history into document-owned boundary names.
use super::{Error, FixedTemperature, require};
use kernel::{
    Body,
    api::record::{Region2, Seg2, Vec2},
    history::FaceOrigin,
};
use serde::Serialize;
use solidcraft_kernel as kernel;
use std::collections::{HashMap, HashSet};

pub struct SketchLine {
    pub id: String,
    pub a: Vec2,
    pub b: Vec2,
}

#[derive(Serialize)]
pub struct BoundaryFace {
    pub index: usize,
    pub reference: Option<String>,
    pub area_mm2: f64,
    pub centroid_mm: [f64; 3],
    pub kelvin: Option<f64>,
}

pub fn boundary_faces(
    body: &Body,
    prefix: &str,
    region: &Region2,
    lines: &[SketchLine],
    conditions: &[FixedTemperature],
) -> Result<Vec<BoundaryFace>, Error> {
    // The native Profile origin numbers the oriented region passed to extrude. Its
    // segments can run backwards or in a different order from the document lines.
    let sources: Vec<_> = region
        .outer
        .segs
        .iter()
        .map(|seg| {
            let Seg2::Line { a: p, b: q } = *seg else {
                return None;
            };
            let near = |a: Vec2, b: Vec2| {
                (a.x - b.x).hypot(a.y - b.y)
                    <= 1e-9 + 32. * f64::EPSILON * a.x.hypot(a.y).max(b.x.hypot(b.y))
            };
            let mut matching = lines
                .iter()
                .filter(|l| (near(l.a, p) && near(l.b, q)) || (near(l.a, q) && near(l.b, p)));
            let line = matching.next()?;
            matching.next().is_none().then_some(line.id.as_str())
        })
        .collect();
    let history = body.history();
    let mut counts = HashMap::new();
    let mut table = Vec::new();
    for f in body.faces(0.001).map_err(|e| e.to_string())? {
        let origin = history
            .and_then(|h| h.faces.get(f.index))
            .map(|f| f.origins.as_slice());
        let reference = match origin {
            Some([FaceOrigin::Cap { end }]) => {
                Some(format!("{prefix}/{}", if *end { "end" } else { "start" }))
            }
            Some([FaceOrigin::Profile { segment }]) => sources
                .get(*segment)
                .copied()
                .flatten()
                .map(|id| format!("{prefix}/side/{id}")),
            _ => None,
        };
        if let Some(r) = &reference {
            *counts.entry(r.clone()).or_insert(0usize) += 1;
        }
        table.push(BoundaryFace {
            index: f.index,
            reference,
            area_mm2: f.area,
            centroid_mm: [f.centroid.x, f.centroid.y, f.centroid.z],
            kelvin: None,
        });
    }
    table.sort_unstable_by_key(|f| f.index);
    require(
        table.len() == body.face_count() && table.iter().enumerate().all(|(i, f)| f.index == i),
        "Incomplete CAD face table",
    )?;
    // A merged, split or otherwise ambiguous source cannot receive an assignment.
    for f in &mut table {
        if f.reference.as_ref().is_some_and(|r| counts[r] != 1) {
            f.reference = None;
        }
    }
    let mut seen = HashSet::new();
    for c in conditions {
        require(
            (1.0..=2000.0).contains(&c.kelvin),
            "Fixed temperature must be between 1 and 2000 K",
        )?;
        require(seen.insert(&c.face), "Duplicate CAD boundary condition")?;
        let face = table
            .iter_mut()
            .find(|f| f.reference.as_ref() == Some(&c.face))
            .ok_or("CAD boundary reference does not resolve to one face")?;
        face.kelvin = Some(c.kelvin);
    }
    Ok(table)
}
