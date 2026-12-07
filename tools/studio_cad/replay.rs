// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! Replay one bounded Studio CAD document, reading stdin and writing one JSON reply.
mod faces;
mod refusal;
use kernel::api::{
    OpKind,
    record::{Plane, Seg2, Vec2},
};
use serde::Deserialize;
use serde_json::{Value, json};
use solidcraft_kernel as kernel;
use solidcraft_sketch::{ConstraintKind, Sketch, find_profiles_checked, solve};
use std::{
    collections::{HashMap, HashSet},
    io::{self, Read},
};

/// Studio accepts this reply protocol only from a worker at the pinned revision.
const PROTOCOL: u32 = 3;
type Error = refusal::Refusal;
use refusal::check;
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Document {
    format: String,
    version: u32,
    name: String,
    unit: String,
    commands: Vec<Command>,
    #[serde(default)]
    fixed_temperatures: Vec<FixedTemperature>,
    #[serde(default)]
    pending_temperatures: Vec<PendingTemperature>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct FixedTemperature {
    face: String,
    kelvin: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct PendingTemperature {
    face: String,
    kelvin: f64,
    reason: String,
    candidates: Vec<String>,
}
#[derive(Deserialize)]
#[serde(tag = "op", rename_all = "snake_case", deny_unknown_fields)]
enum Command {
    Sketch {
        id: String,
        plane: String,
        points: Vec<Point>,
        lines: Vec<Line>,
        constraints: Vec<Rule>,
    },
    SplitSide {
        line: String,
        children: [String; 2],
    },
    SetDimension {
        target: String,
        value: f64,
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
struct Point {
    id: String,
    xy: [f64; 2],
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Line {
    id: String,
    start: String,
    end: String,
}
#[derive(Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
enum Rule {
    Fixed {
        id: String,
        point: String,
    },
    Origin {
        id: String,
        point: String,
    },
    Horizontal {
        id: String,
        line: String,
    },
    Vertical {
        id: String,
        line: String,
    },
    Length {
        id: String,
        line: String,
        value: f64,
    },
}
fn require(ok: bool, message: &str) -> Result<(), Error> {
    if ok { Ok(()) } else { Err(message.into()) }
}
fn register(ids: &mut HashSet<String>, id: &str) -> Result<(), Error> {
    require(
        !id.is_empty()
            && id.len() <= 64
            && id
                .bytes()
                .all(|c| c.is_ascii_alphanumeric() || b"_-.".contains(&c)),
        "Invalid entity ID",
    )?;
    require(ids.insert(id.into()), "Duplicate entity ID")
}
fn length(value: f64, scale: f64) -> Result<f64, Error> {
    let mm = value * scale;
    require(
        (1e-5..=1e6).contains(&mm),
        "Dimension must be between 0.00001 and 1000000 mm",
    )?;
    Ok(mm)
}
fn replay(doc: Document, for_mesh: bool) -> Result<Value, Error> {
    require(
        doc.format == "openphysics-cad" && (1..=3).contains(&doc.version),
        "Unsupported CAD document version",
    )?;
    require(
        !doc.name.is_empty() && doc.name.len() <= 256,
        "Invalid CAD name",
    )?;
    let scale = match doc.unit.as_str() {
        "mm" => 1.,
        "m" => 1000.,
        _ => return Err("Expected mm or m".into()),
    };
    require(doc.commands.len() <= 128, "Too many CAD commands")?;
    let conditions = &doc.fixed_temperatures;
    require(
        conditions.len() + doc.pending_temperatures.len() <= 130
            && (conditions.is_empty() || doc.version >= 2),
        "Invalid CAD boundary condition list",
    )?;
    let pending = &doc.pending_temperatures;
    let partitioned = doc
        .commands
        .iter()
        .any(|c| matches!(c, Command::SplitSide { .. }));
    require(
        (doc.version == 3) == (partitioned || !pending.is_empty()),
        "Unsupported CAD document version for face edits",
    )?;
    if for_mesh && !pending.is_empty() {
        return Err(refusal::Refusal::new(
            "CAD_UNRESOLVED",
            "Reselect unresolved temperature boundaries before meshing or solving",
        ));
    }
    if !conditions.is_empty() || !pending.is_empty() {
        require(
            doc.commands
                .iter()
                .any(|c| matches!(c, Command::Extrude { .. })),
            "A CAD boundary condition requires a solid",
        )?;
    }
    let header = json!({"ok":true,"protocol":PROTOCOL,"kernel_commit":env!("SOLIDCRAFT_REVISION")});
    if doc.commands.is_empty() {
        let mut reply = header;
        reply["stage"] = json!("empty");
        return Ok(reply);
    }
    let mut sketch_lines = Vec::new();
    let mut ids = HashSet::new();
    let mut sk = Sketch::new();
    let mut sketch_id = None;
    let mut extrusion = None;
    let mut splits = HashMap::new();
    let mut dimensions = HashMap::new();
    let mut lengths = Vec::new();
    for cmd in doc.commands {
        match cmd {
            Command::Sketch {
                id,
                plane,
                points,
                lines,
                constraints,
            } => {
                require(
                    sketch_id.is_none() && plane == "XY",
                    "Expected one XY sketch",
                )?;
                require(
                    (3..=64).contains(&points.len()) && lines.len() == points.len(),
                    "Expected a closed outline",
                )?;
                require(constraints.len() <= 192, "Too many constraints")?;
                register(&mut ids, &id)?;
                sketch_id = Some(id);
                let mut pts = HashMap::new();
                for Point { id, xy } in points {
                    register(&mut ids, &id)?;
                    require(
                        xy.iter().all(|c| (c * scale).abs() <= 1e6),
                        "Sketch point out of bounds",
                    )?;
                    pts.insert(
                        id,
                        sk.add_point(Vec2::new(xy[0] * scale, xy[1] * scale), None)
                            .map_err(|e| e.to_string())?,
                    );
                }
                let mut segments = HashMap::new();
                let mut degree = HashMap::new();
                for Line { id, start, end } in lines {
                    register(&mut ids, &id)?;
                    let a = *pts.get(&start).ok_or("Unknown start point")?;
                    let b = *pts.get(&end).ok_or("Unknown end point")?;
                    require(a != b, "Zero length edge")?;
                    *degree.entry(a).or_insert(0) += 1;
                    *degree.entry(b).or_insert(0) += 1;
                    sketch_lines.push((id.clone(), a, b));
                    segments.insert(id, sk.add_line_pts(a, b, None).map_err(|e| e.to_string())?);
                }
                check(
                    degree.len() == pts.len() && degree.values().all(|n| *n == 2),
                    "CAD_SKETCH_OPEN",
                    "Open sketch outline",
                )?;
                for rule in constraints {
                    use ConstraintKind as C;
                    let segment =
                        |id: &str| segments.get(id).copied().ok_or("Unknown constraint line");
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
                            register(&mut ids, &id)?;
                            dimensions.insert(id.clone(), length(value, scale)?);
                            lengths.push((id, segment(&line)?));
                            continue;
                        }
                    };
                    register(&mut ids, &id)?;
                    sk.add_constraint(kind, None).map_err(|e| e.to_string())?;
                }
            }
            Command::SplitSide { line, children } => {
                require(
                    extrusion.is_some() && sketch_lines.iter().any(|(id, _, _)| *id == line),
                    "Select an original extruded side",
                )?;
                for id in &children {
                    register(&mut ids, id)?;
                }
                require(
                    splits.insert(line, children).is_none(),
                    "Side is already divided",
                )?;
            }
            Command::SetDimension { target, value } => {
                *dimensions
                    .get_mut(&target)
                    .ok_or("Unknown driving dimension")? = length(value, scale)?;
            }
            Command::Extrude {
                id,
                sketch,
                body,
                depth,
            } => {
                require(
                    extrusion.is_none() && sketch_id.as_ref() == Some(&sketch),
                    "Expected one extrusion of the preceding sketch",
                )?;
                register(&mut ids, &id)?;
                register(&mut ids, &body)?;
                extrusion = Some((id, body, length(depth, scale)?));
            }
        }
    }
    for (id, line) in lengths {
        sk.add_constraint(
            ConstraintKind::Length {
                l: line,
                value: dimensions[&id],
            },
            Some(id),
        )
        .map_err(|e| e.to_string())?;
    }
    let solved = solve(&mut sk);
    check(
        solved.ok() && solved.dof == 0 && solved.failing.is_empty() && solved.redundant.is_empty(),
        "CAD_SKETCH_CONSTRAINTS",
        "Sketch has conflicting, redundant or missing constraints",
    )?;
    let profiles = find_profiles_checked(&sk);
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
    let Some((feature, body_id, depth)) = extrusion else {
        let mut reply = header;
        let xy = |i: usize| [sk.points[i].pos.x, sk.points[i].pos.y];
        let lines: Vec<_> = sketch_lines
            .into_iter()
            .map(|(_, a, b)| [xy(a), xy(b)])
            .collect();
        reply["stage"] = json!("sketch");
        reply["lines_mm"] = json!(lines);
        reply["closed_profiles"] = json!(profiles.profiles.len());
        reply["area_mm2"] = json!(profile.area);
        reply["degrees_of_freedom"] = json!(solved.dof);
        return Ok(reply);
    };
    check(
        kernel::which(OpKind::Extrude) == kernel::Which::Solidcore,
        "CAD_EXTRUDE",
        "SolidCore backend unavailable",
    )?;
    let source_lines = sketch_lines
        .into_iter()
        .map(|(id, a, b)| faces::SketchLine {
            id,
            a: sk.points[a].pos,
            b: sk.points[b].pos,
        })
        .collect::<Vec<_>>();
    let sketch_id = sketch_id.ok_or("Missing sketch")?;
    let (region, sources) =
        faces::extrusion_profile(&profile.region, &source_lines, &splits, &sketch_id)?;
    let outline: Vec<_> = region
        .outer
        .segs
        .iter()
        .filter_map(|seg| match seg {
            Seg2::Line { a, .. } => Some([a.x, a.y]),
            _ => None,
        })
        .collect();
    let bodies = kernel::extrude(&Plane::XY, std::slice::from_ref(&region), 0., depth)
        .map_err(|e| refusal::Refusal::new("CAD_EXTRUDE", e.to_string()))?;
    check(
        bodies.len() == 1 && bodies[0].validity().is_empty(),
        "CAD_EXTRUDE",
        "Invalid extrusion",
    )?;
    let body = &bodies[0];
    let measure =
        kernel::measure(body).map_err(|e| refusal::Refusal::new("CAD_EXTRUDE", e.to_string()))?;
    check(
        measure.measured_by == "smlib" && measure.volume > 0.,
        "CAD_EXTRUDE",
        "SolidCore mass properties unavailable",
    )?;
    let naming = faces::Naming {
        body: &body_id,
        feature: &feature,
        sketch: &sketch_id,
    };
    let prefix = format!("{body_id}/{feature}/{sketch_id}");
    let (face_table, unresolved_sources) =
        faces::boundary_faces(body, &naming, &sources, conditions)?;
    for c in pending {
        check(
            c.face.starts_with(&format!("{prefix}/"))
                && c.face.len() <= 300
                && (1.0..=2000.0).contains(&c.kelvin)
                && matches!(c.reason.as_str(), "split" | "merge" | "deleted")
                && c.candidates.len() <= 128
                && c.candidates
                    .iter()
                    .all(|r| face_table.iter().any(|f| f.reference.as_ref() == Some(r))),
            "CAD_REF_UNRESOLVED",
            "Invalid unresolved temperature boundary",
        )?;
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
        "body":body_id,"feature":feature,"unresolved_sources":unresolved_sources,"degrees_of_freedom":solved.dof,"residual":solved.max_residual,
        "area_mm2":profile.area,"depth_mm":depth,"measure":measure,"face_table":face_table,"prescribed_temperature":prescribed_temperature,
        "outline_mm":outline,"mesh":{"vertices_mm":mesh.positions,"triangles":mesh.triangles,"owners":mesh.tri_face,
                "edges_mm":mesh.edges,"edge_faces":mesh.edge_faces}}),
    )
}
fn main() {
    let mut raw = Vec::new();
    let result = io::stdin()
        .take(131073)
        .read_to_end(&mut raw)
        .map_err(|e| Error::from(e.to_string()))
        .and_then(|n| require(n <= 131072, "CAD document too large"))
        .and_then(|()| serde_json::from_slice(&raw).map_err(|e| Error::from(e.to_string())))
        .and_then(|doc| replay(doc, std::env::args().nth(1).as_deref() == Some("--plc")));
    println!(
        "{}",
        result.unwrap_or_else(|e| e.reply())
    );
}
