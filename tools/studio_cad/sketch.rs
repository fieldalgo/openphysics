// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! The sketch steps of a replay: the points, lines and constraints of a sketch command, the solve,
//! the profile and the reply of a document that holds a sketch but no solid.
//!
//! This worker builds the version 4 shape class: one sketch on the XY plane with one closed
//! straight-edged outline. A version 5 construct it cannot build yet (arcs, circles, construction
//! curves, the constraints that version 5 adds) is refused with `CAD_REPLAY` and its path.
use super::{Error, length, register, require};
use crate::document::{Arc, Circle, Line, Point, Rule, check};
use kernel::api::record::Vec2;
use serde_json::{Value, json};
use solidcraft_kernel as kernel;
use solidcraft_sketch::{
    ConstraintKind, ProfileSearch, Sketch, SolveReport, find_profiles_checked, solve,
};
use std::collections::{HashMap, HashSet};

/// The sketch state that the command loop builds.
pub struct Sketcher {
    pub sk: Sketch,
    /// The ID of the one sketch built so far.
    pub id: Option<String>,
    /// (line ID, start point, end point) by solver index, in authored order.
    pub lines: Vec<(String, usize, usize)>,
    /// (point ID, solver index) in authored order, for the solved positions in the reply.
    point_ids: Vec<(String, usize)>,
    dimensions: HashMap<String, f64>,
    lengths: Vec<(String, usize)>,
}

/// A solved sketch with its one profile.
pub struct Solved {
    pub report: SolveReport,
    pub profiles: ProfileSearch,
    /// Solved sketch points by ID in mm: Studio edits the outline from them (vertex insert/remove).
    pub points_mm: serde_json::Map<String, Value>,
}

/// A version 5 construct this worker cannot build yet.
fn unsupported(path: String, what: &str) -> Error {
    Error::new(
        "CAD_REPLAY",
        path,
        format!("The CAD worker cannot build {what} yet."),
    )
}

impl Sketcher {
    pub fn new() -> Self {
        Sketcher {
            sk: Sketch::new(),
            id: None,
            lines: Vec::new(),
            point_ids: Vec::new(),
            dimensions: HashMap::new(),
            lengths: Vec::new(),
        }
    }

    /// Add a sketch command at `index` (contract sections 4 and 5).
    #[allow(clippy::too_many_arguments)]
    pub fn add(
        &mut self,
        ids: &mut HashSet<String>,
        index: usize,
        id: String,
        plane: String,
        points: Vec<Point>,
        lines: Vec<Line>,
        arcs: Vec<Arc>,
        circles: Vec<Circle>,
        constraints: Vec<Rule>,
        scale: f64,
    ) -> Result<(), Error> {
        let sk = &mut self.sk;
        if plane != "XY" {
            return Err(Error::new(
                "CAD_PLANE_UNSUPPORTED",
                format!("/commands/{index}/plane"),
                "The CAD worker builds sketches on the XY plane only.",
            ));
        }
        if self.id.is_some() {
            return Err(unsupported(format!("/commands/{index}"), "a second sketch"));
        }
        if !arcs.is_empty() {
            return Err(unsupported(format!("/commands/{index}/arcs"), "arcs"));
        }
        if !circles.is_empty() {
            return Err(unsupported(format!("/commands/{index}/circles"), "circles"));
        }
        if let Some(j) = lines.iter().position(|l| l.construction) {
            return Err(unsupported(
                format!("/commands/{index}/lines/{j}/construction"),
                "construction lines",
            ));
        }
        require(
            (3..=64).contains(&points.len()) && lines.len() == points.len(),
            "Expected a closed outline",
        )?;
        require(constraints.len() <= 192, "Too many constraints")?;
        register(ids, &id)?;
        self.id = Some(id);
        let mut pts = HashMap::new();
        for Point { id, xy } in points {
            register(ids, &id)?;
            require(
                xy.iter().all(|c| (c * scale).abs() <= 1e6),
                "Sketch point out of bounds",
            )?;
            let index = sk
                .add_point(Vec2::new(xy[0] * scale, xy[1] * scale), None)
                .map_err(|e| e.to_string())?;
            self.point_ids.push((id.clone(), index));
            pts.insert(id, index);
        }
        let mut segments = HashMap::new();
        let mut degree = HashMap::new();
        for Line { id, start, end, .. } in lines {
            register(ids, &id)?;
            let a = *pts.get(&start).ok_or("Unknown start point")?;
            let b = *pts.get(&end).ok_or("Unknown end point")?;
            require(a != b, "Zero length edge")?;
            *degree.entry(a).or_insert(0) += 1;
            *degree.entry(b).or_insert(0) += 1;
            self.lines.push((id.clone(), a, b));
            segments.insert(id, sk.add_line_pts(a, b, None).map_err(|e| e.to_string())?);
        }
        check(
            degree.len() == pts.len() && degree.values().all(|n| *n == 2),
            "CAD_SKETCH_OPEN",
            "Open sketch outline",
        )?;
        for (j, rule) in constraints.into_iter().enumerate() {
            use ConstraintKind as C;
            let segment = |id: &str| segments.get(id).copied().ok_or("Unknown constraint line");
            let (id, kind) = match rule {
                Rule::Fixed { id, point } => (
                    id,
                    C::Fix {
                        p: *pts.get(&point).ok_or("Unknown constrained point")?,
                    },
                ),
                Rule::Origin { id, point } => (
                    id,
                    C::Coincident {
                        p: *pts.get(&point).ok_or("Unknown constrained point")?,
                        q: 0,
                    },
                ),
                Rule::Horizontal { id, line } => (id, C::Horizontal { l: segment(&line)? }),
                Rule::Vertical { id, line } => (id, C::Vertical { l: segment(&line)? }),
                Rule::Length { id, line, value } => {
                    register(ids, &id)?;
                    self.dimensions.insert(id.clone(), length(value, scale)?);
                    self.lengths.push((id, segment(&line)?));
                    continue;
                }
                _ => {
                    return Err(unsupported(
                        format!("/commands/{index}/constraints/{j}"),
                        "this sketch constraint",
                    ));
                }
            };
            register(ids, &id)?;
            sk.add_constraint(kind, None).map_err(|e| e.to_string())?;
        }
        Ok(())
    }

    /// Solve the sketch after the command loop and find its one simple closed profile.
    pub fn solve(&mut self) -> Result<Solved, Error> {
        let sk = &mut self.sk;
        for (id, line) in self.lengths.drain(..) {
            sk.add_constraint(
                ConstraintKind::Length {
                    l: line,
                    value: self.dimensions[&id],
                },
                Some(id),
            )
            .map_err(|e| e.to_string())?;
        }
        let report = solve(sk);
        check(
            report.ok() && report.dof == 0 && report.failing.is_empty() && report.redundant.is_empty(),
            "CAD_SKETCH_CONSTRAINTS",
            "Sketch has conflicting, redundant or missing constraints",
        )?;
        let profiles = find_profiles_checked(sk);
        check(
            !profiles.incomplete && profiles.profiles.len() == 1,
            "CAD_SKETCH_PROFILE",
            "Expected one closed sketch profile",
        )?;
        let profile = &profiles.profiles[0];
        check(
            profile.hole_curves.is_empty() && profile.outer_curves.len() == sk.curves.len(),
            "CAD_SKETCH_PROFILE",
            "Expected one simple closed outline",
        )?;
        let points_mm = self
            .point_ids
            .iter()
            .map(|(id, i)| (id.clone(), json!([sk.points[*i].pos.x, sk.points[*i].pos.y])))
            .collect();
        Ok(Solved {
            report,
            profiles,
            points_mm,
        })
    }

    /// The reply of a document whose commands end with a sketch and no solid.
    pub fn reply(self, mut header: Value, solved: Solved) -> Value {
        let sk = &self.sk;
        let xy = |i: usize| [sk.points[i].pos.x, sk.points[i].pos.y];
        let lines: Vec<_> = self.lines.iter().map(|(_, a, b)| [xy(*a), xy(*b)]).collect();
        header["stage"] = json!("sketch");
        header["lines_mm"] = json!(lines);
        header["points_mm"] = json!(solved.points_mm);
        header["closed_profiles"] = json!(solved.profiles.profiles.len());
        header["area_mm2"] = json!(solved.profiles.profiles[0].area);
        header["degrees_of_freedom"] = json!(solved.report.dof);
        header
    }
}
