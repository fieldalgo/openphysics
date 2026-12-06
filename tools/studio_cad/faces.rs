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

/// Name the oriented segments passed to the kernel. Child 0 always starts at the
/// authored line's start point, even when the solved outer wire runs backwards.
pub fn extrusion_profile(
    region: &Region2,
    lines: &[SketchLine],
    splits: &HashMap<String, [String; 2]>,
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
            return Err("Expected a straight profile edge".into());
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
            sources.extend([Some(ids[first].clone()), Some(ids[1 - first].clone())]);
            applied += 1;
        } else {
            result.outer.segs.push(seg.clone());
            sources.push(line.map(|l| l.id.clone()));
        }
    }
    require(
        applied == splits.len(),
        "Split side does not resolve to one sketch line",
    )?;
    Ok((result, sources))
}

pub fn boundary_faces(
    body: &Body,
    prefix: &str,
    sources: &[Option<String>],
    conditions: &[FixedTemperature],
) -> Result<Vec<BoundaryFace>, Error> {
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
                .and_then(|id| id.as_deref())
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
