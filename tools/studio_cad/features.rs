// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! The feature steps of a replay: side splits and the extrusion, the SolidCore body, its named
//! faces and the reply of a solid.
//!
//! This worker builds the version 4 shape class: one new extrusion of the one sketch along its
//! normal, with optional side splits. A version 5 construct it cannot build yet (another
//! operation, a flipped extrusion, a revolve, a hole, a boolean) is refused with `CAD_REPLAY` and
//! its path.
use super::{Error, FixedTemperature, PROTOCOL, faces, length, register, require};
use crate::document::{Operation, Unresolved, check};
use crate::planes::FaceLookup;
use crate::sketch::{Curve, Sketches};
use kernel::api::{OpKind, record::Seg2};
use serde_json::{Value, json};
use solidcraft_kernel as kernel;
use std::collections::{HashMap, HashSet};

/// The feature state that the command loop builds.
#[derive(Default)]
pub struct Features {
    /// (feature ID, body ID, depth in mm, sketch ID, command index) of the one extrusion.
    extrusion: Option<(String, String, f64, String, usize)>,
    /// The two children of each split sketch line.
    splits: HashMap<String, [String; 2]>,
}

/// A version 5 construct this worker cannot build yet.
pub fn unsupported(path: String, what: &str) -> Error {
    Error::new(
        "CAD_REPLAY",
        path,
        format!("The CAD worker cannot build {what} yet."),
    )
}

impl Features {
    pub fn has_extrusion(&self) -> bool {
        self.extrusion.is_some()
    }

    /// Whether a face reference resolves in the model built so far, and what made it. This
    /// worker builds its one extrusion after the command loop, so no face exists while a
    /// sketch is placed: a plane on a face is unresolved.
    pub fn lookup(&self, _reference: &str) -> FaceLookup {
        FaceLookup::Unresolved
    }

    /// A `split_side` command: one extruded sketch line in two halves.
    pub fn split_side(
        &mut self,
        ids: &mut HashSet<String>,
        sketches: &Sketches,
        line: String,
        children: [String; 2],
    ) -> Result<(), Error> {
        let extruded = self.extrusion.as_ref().and_then(|e| sketches.get(&e.3));
        require(
            extruded.is_some_and(|e| matches!(e.solved.curve(&line), Some(Curve::Line { .. }))),
            "Select an original extruded side",
        )?;
        for id in &children {
            register(ids, id)?;
        }
        require(
            self.splits.insert(line, children).is_none(),
            "Side is already divided",
        )
    }

    /// An `extrude` command of the preceding sketch.
    #[allow(clippy::too_many_arguments)]
    pub fn extrude(
        &mut self,
        ids: &mut HashSet<String>,
        sketches: &Sketches,
        index: usize,
        id: String,
        sketch: String,
        body: String,
        operation: Operation,
        depth: f64,
        flip: bool,
        scale: f64,
    ) -> Result<(), Error> {
        if operation != Operation::New {
            return Err(unsupported(
                format!("/commands/{index}/operation"),
                "this extrusion operation",
            ));
        }
        if flip {
            return Err(unsupported(
                format!("/commands/{index}/flip"),
                "a flipped extrusion",
            ));
        }
        if self.extrusion.is_some() {
            return Err(unsupported(format!("/commands/{index}"), "a second feature"));
        }
        require(
            sketches.get(&sketch).is_some(),
            "Expected one extrusion of a preceding sketch",
        )?;
        register(ids, &id)?;
        register(ids, &body)?;
        self.extrusion = Some((id, body, length(depth, scale)?, sketch, index));
        Ok(())
    }

    /// Build the extrusion of the solved sketch and reply with its named faces, or with the
    /// planar boundary for meshing.
    pub fn build(
        self,
        sketches: &Sketches,
        conditions: &[FixedTemperature],
        pending: Vec<(usize, usize, &Unresolved)>,
        for_mesh: bool,
    ) -> Result<Value, Error> {
        let (feature, body_id, depth, sketch_id, index) =
            self.extrusion.ok_or("Missing extrusion")?;
        let splits = self.splits;
        let entry = sketches.get(&sketch_id).ok_or("Missing sketch")?;
        let regions = entry.profile(&format!("/commands/{index}"))?;
        // Temporary guard: faces.rs names the faces of one straight-edged outline (the version
        // 4 shape class) until it names arc and circle sides, holes and several regions.
        let straight = |r: &crate::sketch::Region| {
            r.region.holes.is_empty() && r.region.outer.segs.iter().all(|s| matches!(s, Seg2::Line { .. }))
        };
        if !(regions.len() == 1 && straight(&regions[0])) {
            return Err(unsupported(
                format!("/commands/{index}"),
                "an extrusion of arcs, circles, holes or several regions",
            ));
        }
        let profile = &regions[0];
        check(
            kernel::which(OpKind::Extrude) == kernel::Which::Solidcore,
            "CAD_EXTRUDE",
            "SolidCore backend unavailable",
        )?;
        let source_lines = entry
            .solved
            .curves
            .iter()
            .filter_map(|(id, curve, construction)| match curve {
                Curve::Line { a, b } if !construction => Some(faces::SketchLine {
                    id: id.clone(),
                    a: *a,
                    b: *b,
                }),
                _ => None,
            })
            .collect::<Vec<_>>();
        let sketch_id = &sketch_id;
        let (region, sources) =
            faces::extrusion_profile(&profile.region, &source_lines, &splits, sketch_id)?;
        let outline: Vec<_> = region
            .outer
            .segs
            .iter()
            .filter_map(|seg| match seg {
                Seg2::Line { a, .. } => Some([a.x, a.y]),
                _ => None,
            })
            .collect();
        // faces.rs has oriented the region's segments for naming; sweep that region.
        let tool = crate::sketch::Region {
            region,
            sources: profile.sources.clone(),
            area: profile.area,
        };
        let bodies = crate::sketch::extrude_tool(std::slice::from_ref(&tool), &entry.plane, depth, false)?;
        check(
            bodies.len() == 1 && bodies[0].validity().is_empty(),
            "CAD_EXTRUDE",
            "Invalid extrusion",
        )?;
        let body = &bodies[0];
        let measure =
            kernel::measure(body).map_err(|e| Error::coded("CAD_EXTRUDE", e.to_string()))?;
        check(
            measure.measured_by == "smlib" && measure.volume > 0.,
            "CAD_EXTRUDE",
            "SolidCore mass properties unavailable",
        )?;
        let naming = faces::Naming {
            body: &body_id,
            feature: &feature,
            sketch: sketch_id,
        };
        let prefix = format!("{body_id}/{feature}/{sketch_id}");
        let (face_table, unresolved_sources) =
            faces::boundary_faces(body, &naming, &sources, conditions)?;
        for (i, j, u) in pending {
            if !(u.face.starts_with(&format!("{prefix}/"))
                && u.candidates
                    .iter()
                    .all(|r| face_table.iter().any(|f| f.reference.as_ref() == Some(r))))
            {
                return Err(Error::new(
                    "CAD_REF_UNRESOLVED",
                    format!("/conditions/{i}/unresolved/{j}"),
                    "Invalid unresolved temperature boundary",
                ));
            }
        }
        // Same named-boundary input as thermal.steady3d; every key has resolved above.
        let prescribed_temperature: serde_json::Map<String, Value> = conditions
            .iter()
            .map(|c| (c.face.clone(), json!(format!("{} K", c.kelvin))))
            .collect();
        if for_mesh {
            // This document grammar produces straight-edged, planar extrusion faces.
            // Read shared B-rep vertices and the ordered edge uses of each named face.
            let topo = body.topology();
            let vertices: Vec<_> = (0..body.vertex_count())
                .map(|i| {
                    let v = body.vertex_point(i).ok_or("Missing CAD vertex")?;
                    Ok::<_, Error>([v.x, v.y, v.z])
                })
                .collect::<Result<_, _>>()?;
            let mut facets = Vec::new();
            for f in &face_table {
                check(
                    f.reference.is_some(),
                    "CAD_REF_UNRESOLVED",
                    "Missing or ambiguous CAD face reference",
                )?;
                let mut facet = Vec::new();
                for edges in topo
                    .face_edge_loops(f.index)
                    .ok_or("Missing CAD face loops")?
                {
                    let mut ring = Vec::new();
                    for (edge, forward) in edges {
                        let ends = topo
                            .edge_vertices(edge as usize)
                            .ok_or("Missing CAD edge")?;
                        ring.push(ends[usize::from(!forward)]);
                    }
                    require(ring.len() >= 3, "Incomplete CAD face loop")?;
                    facet.push(ring);
                }
                require(facet.len() == 1, "Expected one polygon per extrusion face")?;
                facets.push(facet);
            }
            return Ok(
                json!({"ok":true,"protocol":PROTOCOL,"kernel_commit":env!("SOLIDCRAFT_REVISION"),
                "body":body_id,"measure":measure,"face_table":face_table,"unresolved_sources":unresolved_sources,"depth_mm":depth,
                "plc":{"version":1,"vertices_mm":vertices,"facets":facets}}),
            );
        }
        let mesh = body
            .mesh(&kernel::MeshTolerance::chord(0.01))
            .map_err(|e| e.to_string())?;
        Ok(
            json!({"ok":true,"protocol":PROTOCOL,"kernel_commit":env!("SOLIDCRAFT_REVISION"),
            "body":body_id,"feature":feature,"unresolved_sources":unresolved_sources,"degrees_of_freedom":entry.solved.diagnostics.degrees_of_freedom,"residual":entry.solved.residual,"sketches":sketches.diagnostics(),
            "area_mm2":profile.area,"depth_mm":depth,"measure":measure,"face_table":face_table,"prescribed_temperature":prescribed_temperature,
            "outline_mm":outline,"points_mm":sketches.points_mm(),"mesh":{"vertices_mm":mesh.positions,"triangles":mesh.triangles,"owners":mesh.tri_face,
                    "edges_mm":mesh.edges,"edge_faces":mesh.edge_faces}}),
        )
    }
}
