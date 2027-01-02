// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! Replay one bounded Studio CAD document, reading stdin and writing one JSON reply.
//!
//! This file is the dispatcher: it reads the document (document.rs), checks the conditions and
//! hands each command to the sketch steps (sketch.rs) or the feature steps (features.rs), which
//! name faces through faces.rs.
mod analytic;
mod placement;
mod blend;
mod defeature;
mod document;
mod faces;
mod features;
mod mesh_input;
mod model;
mod planes;
mod plc;
mod region;
mod repair;
mod sketch;
mod iges;
mod snap;
mod step;
mod sweeps;
mod tree;
mod units;
use document::{Command, Direction, Document, Error, Hand, PatternKind, PlaneAxis, SweepPath};
use solidcraft_kernel::api::record::{Plane, Vec3};
use serde_json::{Value, json};
use std::{
    collections::HashSet,
    io::{self, Read},
};

/// Studio accepts this reply protocol only from a worker at the pinned revision (12: CAD document
/// version 17 section 11, the surfaces of a pair in contact; 11: version 17 section 12, an assembly's
/// display meshes shared; 10: CAD stage 7c section 1.1, every model reply, a part document's and an
/// assembly's; the STEP requests keep step::PROTOCOL).
pub const PROTOCOL: u32 = 12;

/// One fixed face of a condition, as faces.rs assigns it.
pub struct FixedTemperature {
    pub face: String,
    pub kelvin: f64,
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
/// A plane that a pattern or a draft names (version 8 section 3): a built-in plane or a workplane.
fn named_plane(workplanes: &[document::Workplane], model: &features::Features, name: &str, scale: f64, path: String) -> Result<Plane, Error> {
    if let Some(builtin) = planes::builtin(name) {
        return Ok(builtin);
    }
    let (w, workplane) = workplanes
        .iter()
        .enumerate()
        .find(|(_, w)| planes::workplane_id(w) == name)
        .ok_or_else(|| Error::new("CAD_ID_UNKNOWN", path, "Unknown plane"))?;
    model.frames.workplane(&planes::Workplane::from(workplane), w, scale, &|r| model.lookup(r))
}

/// A direction or an axis (version 8 section 3) at `path`: a point of its line and its unit
/// direction. An axis needs a face with an axis line (a cylinder or a cone).
fn resolve_direction(
    workplanes: &[document::Workplane],
    model: &features::Features,
    direction: &Direction,
    scale: f64,
    path: &str,
    axis: bool,
) -> Result<(Vec3, Vec3), Error> {
    let (point, along, flip) = match direction {
        Direction::Plane { plane, axis, flip } => {
            let p = named_plane(workplanes, model, plane, scale, format!("{path}/plane"))?;
            let along = match axis {
                PlaneAxis::X => p.x,
                PlaneAxis::Y => p.y,
                PlaneAxis::Normal => planes::normal(&p),
            };
            (p.origin, along, *flip)
        }
        Direction::Face { face, flip } => {
            let at = format!("{path}/face");
            let no_direction = || {
                Error::new(
                    "CAD_PLANE_FACE",
                    at.clone(),
                    "This face gives no direction: a copy, an inner wall, a drafted face, or a face that is neither planar nor on a cylinder or a cone",
                )
            };
            match model.face_direction(face) {
                Err(features::NoDirection::Unresolved) => {
                    return Err(Error::new("CAD_REF_UNRESOLVED", at, "The face is not in the model"));
                }
                Err(features::NoDirection::None) => return Err(no_direction()),
                Ok((_, _, false)) if axis => {
                    return Err(Error::new("CAD_PLANE_FACE", at, "A planar face has no axis"));
                }
                Ok((point, along, _)) => (point, along, *flip),
            }
        }
    };
    let along = if flip { planes::scaled(along, -1.) } else { along };
    Ok((point, along))
}

/// Replay the commands of a part document or of one part definition (version 13 section 9) into
/// `model` and `sketches`.
pub fn replay_commands(
    commands: Vec<Command>,
    workplanes: &[document::Workplane],
    files: &[document::FileEntry],
    scale: f64,
    model: &mut features::Features,
    sketches: &mut sketch::Sketches,
) -> Result<(), Error> {
    let mut ids = HashSet::new();
    // Version 16 section 4.4: an import whose solid is not closed is refused `open`, unless the first
    // command after it that names its body is a `repair`, which then answers for it (section 5.1).
    let handed: HashSet<usize> = commands
        .iter()
        .enumerate()
        .filter_map(|(i, c)| match c {
            Command::Import { body, .. } => commands[i + 1..]
                .iter()
                .find(|n| names_body(n, body))
                .is_some_and(|n| matches!(n, Command::Repair { .. }))
                .then_some(i),
            _ => None,
        })
        .collect();
    for (index, cmd) in commands.into_iter().enumerate() {
        model.forget_changed_cuts();
        match cmd {
            Command::Sketch {
                id,
                plane,
                points,
                lines,
                arcs,
                circles,
                constraints,
            } => {
                let plane = match planes::builtin(&plane) {
                    Some(builtin) => builtin,
                    None => {
                        let (w, workplane) = workplanes
                            .iter()
                            .enumerate()
                            .find(|(_, w)| planes::workplane_id(w) == plane)
                            .ok_or_else(|| {
                                Error::new(
                                    "CAD_REF_UNRESOLVED",
                                    format!("/commands/{index}/plane"),
                                    "Unknown sketch plane",
                                )
                            })?;
                        model.frames.workplane(&planes::Workplane::from(workplane), w, scale, &|r| model.lookup(r))?
                    }
                };
                sketches.add(
                    &mut ids,
                    index,
                    id,
                    plane,
                    points,
                    lines,
                    arcs,
                    circles,
                    constraints,
                    scale,
                )?
            }
            Command::SplitSide { line, children, .. } => {
                model.split_side(&mut ids, &sketches, line, children)?
            }
            Command::Extrude {
                id,
                sketch: of,
                body,
                operation,
                depth,
                flip,
            } => model.extrude(
                &mut ids,
                &sketches,
                index,
                id,
                of,
                body,
                operation,
                depth,
                flip,
                scale,
            )?,
            Command::Revolve {
                id,
                sketch: of,
                body,
                operation,
                axis,
                angle,
                flip,
            } => model.revolve(
                &mut ids, &sketches, index, id, of, body, operation, axis, angle, flip,
            )?,
            Command::Hole {
                id,
                sketch: of,
                body,
                diameter,
                depth,
            } => model.hole(
                &mut ids, &sketches, index, id, of, body, diameter, depth, scale,
            )?,
            Command::Boolean {
                id,
                body,
                operation,
                tools,
            } => model.boolean(&mut ids, index, id, body, operation, tools)?,
            // Version 7 sections 4 to 7 (step.rs, blend.rs).
            Command::Import {
                id,
                file,
                body,
                item,
                occurrence,
                surfaces,
                accept,
                unplaced,
                .. // version 16's name and appearance are display only
            } => {
                let open_ok = handed.contains(&index);
                let unplaced = unplaced == Some(true);
                model.import(&mut ids, files, index, id, file, body, item, occurrence, surfaces.is_some(), open_ok, accept.is_some(), unplaced)?
            }
            Command::Fillet { id, body, radius, edges } => {
                model.blend(&mut ids, index, features::Blend::Fillet, id, body, radius, edges, scale)?
            }
            Command::Chamfer { id, body, distance, edges } => {
                model.blend(&mut ids, index, features::Blend::Chamfer, id, body, distance, edges, scale)?
            }
            Command::OffsetFaces { id, body, distance, faces } => {
                model.edit_faces(&mut ids, index, id, body, Some(distance), faces, scale)?
            }
            Command::DeleteFaces { id, body, faces } => {
                model.edit_faces(&mut ids, index, id, body, None, faces, scale)?
            }
            // Version 9 sections 3 and 4.
            Command::Sweep { id, sketch, body, operation, path } => {
                let path = match path {
                    SweepPath::Sketch { sketch } => sweeps::PathIn::Sketch(sketch),
                    SweepPath::Helix { axis, pitch, turns, hand } => {
                        let at = format!("/commands/{index}/path");
                        let (origin, along) = resolve_direction(&workplanes, &model, &axis, scale, &format!("{at}/axis"), true)?;
                        sweeps::PathIn::Helix {
                            origin,
                            axis: along,
                            pitch: length(pitch, scale)?,
                            turns,
                            left: hand == Hand::Left,
                        }
                    }
                };
                model.sweep(&mut ids, &sketches, index, id, sketch, body, operation, path, scale)?
            }
            Command::Loft { id, body, operation, sections } => {
                let sections = sections.into_iter().map(|s| s.sketch).collect();
                model.loft(&mut ids, &sketches, index, id, body, operation, sections)?
            }
            // Version 8 section 4.
            Command::Shell { id, body, thickness, open } => {
                model.shell(&mut ids, index, id, body, length(thickness, scale)?, open)?
            }
            Command::Draft { id, body, angle, neutral, flip, faces } => {
                let neutral = named_plane(&workplanes, &model, &neutral, scale, format!("/commands/{index}/neutral"))?;
                model.draft(&mut ids, index, id, body, angle, neutral, flip, faces)?
            }
            // Version 16 sections 5 and 6 (defeature.rs, repair.rs, region.rs).
            Command::Repair { id, body, gap_mm, short_edge_mm, sliver_mm, patch_holes } => {
                repair::repair(model, &mut ids, index, id, body, gap_mm, short_edge_mm, sliver_mm, patch_holes, scale)?
            }
            Command::Defeature { id, body, holes_mm, fillets_mm, chamfers_mm, keep } => {
                defeature::defeature(model, &mut ids, index, id, body, holes_mm, fillets_mm, chamfers_mm, keep, scale)?
            }
            Command::Enclosure { id, body, shape, around, margin, axis, subtract } => {
                region::enclosure(model, &mut ids, index, id, body, shape, around, margin, axis, subtract, scale)?
            }
            Command::Cavity { id, body, from, void } => region::cavity(model, &mut ids, index, id, body, from, void, scale)?,
            Command::Pattern { id, body, features, kind, direction, spacing, axis, angle, count, plane } => {
                let path = format!("/commands/{index}");
                let missing = || Error::new("CAD_SCHEMA", path.clone(), "A pattern lacks a field of its kind");
                let count = count.unwrap_or(2);
                let places: Vec<features::Placement> = match kind {
                    PatternKind::Linear => {
                        let d = direction.as_ref().ok_or_else(missing)?;
                        let (_, along) = resolve_direction(&workplanes, &model, d, scale, &format!("{path}/direction"), false)?;
                        let spacing = length(spacing.ok_or_else(missing)?, scale)?;
                        (1..count)
                            .map(|k| features::Placement::Rigid {
                                translate: planes::scaled(along, k as f64 * spacing),
                                origin: Vec3::ZERO,
                                axis: Vec3::Z,
                                angle: 0.,
                            })
                            .collect()
                    }
                    PatternKind::Circular => {
                        let a = axis.as_ref().ok_or_else(missing)?;
                        let (origin, along) = resolve_direction(&workplanes, &model, a, scale, &format!("{path}/axis"), true)?;
                        let angle = angle.ok_or_else(missing)?;
                        let step = if angle == 360. { 360. / count as f64 } else { angle / (count - 1) as f64 };
                        (1..count)
                            .map(|k| features::Placement::Rigid {
                                translate: Vec3::ZERO,
                                origin,
                                axis: along,
                                angle: (k as f64 * step).to_radians(),
                            })
                            .collect()
                    }
                    PatternKind::Mirror => {
                        let plane = plane.as_ref().ok_or_else(missing)?;
                        let mirror = named_plane(&workplanes, &model, plane, scale, format!("{path}/plane"))?;
                        vec![features::Placement::Mirror { point: mirror.origin, normal: planes::normal(&mirror) }]
                    }
                };
                model.pattern(&mut ids, index, id, body, features, places)?
            }
        }
    }
    Ok(())
}

fn replay(doc: Document, request: Option<plc::Request>, export: bool, survey: Option<&str>) -> Result<Value, Error> {
    replay_keyed(doc, request.map(|r| vec![r]), export, Vec::new(), survey, Vec::new(), None)?.remove(0)
}

/// The import commands of `doc` alone, in an assembly of each part definition, with the repairs of the bodies they make: a
/// repair may take an import the replay would refuse (`replay_commands`). What the reply says is only that they were made;
/// the solids are left in the import cache.
fn replay_imports(doc: Document) -> Result<Value, Error> {
    let scale = document::unit_scale(&doc.unit).ok_or("Unknown CAD unit")?;
    let mut imports = 0;
    let mut alone = |commands: Vec<Command>, files: &[document::FileEntry]| -> Result<(), Error> {
        let made: HashSet<String> = commands.iter().filter_map(|c| if let Command::Import { body, .. } = c { Some(body.clone()) } else { None }).collect();
        let kept: Vec<Command> = commands
            .into_iter()
            .filter(|c| match c {
                Command::Import { .. } => true,
                Command::Repair { body, .. } => made.contains(body),
                _ => false,
            })
            .collect();
        imports += kept.iter().filter(|c| matches!(c, Command::Import { .. })).count();
        let mut model = features::Features::new(&kept);
        replay_commands(kept, &[], files, scale, &mut model, &mut sketch::Sketches::default())
    };
    match doc.kind {
        document::Kind::Assembly => {
            for part in &doc.parts {
                let part = part.document(&part.name, &doc.unit, &doc.files);
                alone(part.commands, &part.files)?;
            }
        }
        document::Kind::Part => alone(doc.commands, &doc.files)?,
    }
    Ok(json!({"ok": true, "protocol": PROTOCOL, "kernel_commit": env!("SOLIDCRAFT_REVISION"), "imports": imports}))
}

/// Each face of the `mesh_size` conditions with its size in mm (cad_document_v16.md section 23).
fn face_sizes(conditions: &[document::Condition], scale: f64) -> Result<Vec<plc::FaceSize>, Error> {
    let mut out = Vec::new();
    for (at, c) in conditions.iter().enumerate().filter(|(_, c)| c.kind == "mesh_size") {
        let size = length(c.size.unwrap_or_default(), scale)?;
        out.extend(c.faces.iter().map(|face| plc::FaceSize { face: face.clone(), size, condition: (at, c.id.clone()) }));
    }
    Ok(out)
}

/// One reply per size of a `--plc` request (`--h-list`), from replies that may stand for every size at once:
/// a refusal before the sampling, or a reply that has no sampling (an empty model, sketches only).
fn each_size(n: usize, replies: Result<Vec<Result<Value, Error>>, Error>) -> Vec<String> {
    let lines: Vec<String> = match replies {
        Ok(replies) => replies.into_iter().map(|r| r.unwrap_or_else(|e| e.reply()).to_string()).collect(),
        Err(e) => vec![e.reply().to_string()],
    };
    match lines.len() {
        1 => vec![lines[0].clone(); n],
        _ => lines,
    }
}

/// [`replay`], with the key of the state after each command (`document::read_keyed`) for the
/// defeature's result cache. With `survey`, the defeature survey of that body follows the reply
/// (cad_document_v16.md section 5.2), computed after the rest of it, which is the same as without. `kept` is
/// where each of a `--plc` request's replies is kept (mesh_input.rs), in the order of its sizes, and `place` where
/// the model they are sampled from is (model.rs). A `--plc` request gives one reply per size, except where one stands for every size ([`each_size`]).
fn replay_keyed(
    doc: Document,
    requests: Option<Vec<plc::Request>>,
    export: bool,
    step_keys: Vec<String>,
    survey: Option<&str>,
    kept: Vec<Option<mesh_input::MeshInput>>,
    place: Option<model::Place>,
) -> Result<Vec<Result<Value, Error>>, Error> {
    let request = requests.as_ref().and_then(|r| r.first().copied());
    let unknown = |body: &str| Error::new("CAD_ID_UNKNOWN", "/defeature_survey", "The document makes no body of this ID.").with_params(json!({"body": body}));
    // document::read has checked the schema, IDs, ranges, planes and condition overlaps.
    require(!doc.name.is_empty(), "Invalid CAD name")?;
    let scale = document::unit_scale(&doc.unit).ok_or("Unknown CAD unit")?;
    // Each face of a fixed temperature is assigned on its own; an unresolved item of any kind is
    // checked below. The other kinds of version 6 are read by the mesh and the solve, not here.
    let conditions: Vec<FixedTemperature> = doc
        .conditions
        .iter()
        .filter(|c| c.kind == "fixed_temperature")
        .flat_map(|c| {
            c.faces.iter().map(|face| FixedTemperature {
                face: face.clone(),
                kelvin: c.kelvin.unwrap_or_default(),
            })
        })
        .collect();
    // The faces of the other kinds are read by the mesh and the solve; here they must resolve.
    let others: Vec<String> = doc
        .conditions
        .iter()
        .filter(|c| c.kind != "fixed_temperature")
        .flat_map(|c| c.faces.iter().cloned())
        .collect();
    let sizes = face_sizes(&doc.conditions, scale)?;
    let pending: Vec<(usize, usize, &document::Unresolved)> = doc
        .conditions
        .iter()
        .enumerate()
        .flat_map(|(i, c)| c.unresolved.iter().enumerate().map(move |(j, u)| (i, j, u)))
        .collect();
    if request.is_some() {
        if let Some((i, _, _)) = pending.first() {
            return Err(Error::new(
                "CAD_UNRESOLVED",
                format!("/conditions/{i}/unresolved"),
                "Reselect unresolved boundary conditions before meshing or solving",
            ));
        }
    }
    // A condition that names faces needs a solid; one left with unresolved items only (after its
    // feature was deleted) does not, so the model stays editable and savable.
    if doc.conditions.iter().any(|c| !c.faces.is_empty()) {
        require(
            doc.commands
                .iter()
                .any(|c| matches!(c, Command::Extrude { .. } | Command::Revolve { .. } | Command::Import { .. } | Command::Sweep { .. } | Command::Loft { .. } | Command::Enclosure { .. } | Command::Cavity { .. })),
            "A CAD boundary condition requires a solid",
        )?;
    }
    let header = json!({"ok":true,"protocol":PROTOCOL,"kernel_commit":env!("SOLIDCRAFT_REVISION")});
    let name = doc.name.clone();
    if export && doc.commands.is_empty() {
        return Ok(vec![step::export(&name, &[])]);
    }
    if doc.commands.is_empty() {
        if let Some(body) = survey {
            return Err(unknown(body));
        }
        let mut reply = header;
        reply["stage"] = json!("empty");
        return Ok(vec![Ok(reply)]);
    }
    // the sizes whose reply is kept; the replay is for the others
    let taken: Vec<Option<Value>> = (0..requests.as_ref().map_or(1, Vec::len))
        .map(|i| kept.get(i).and_then(Option::as_ref).and_then(|k| k.take(&conditions, &others)))
        .collect();
    if taken.iter().all(Option::is_some) {
        return Ok(taken.into_iter().flatten().map(Ok).collect());
    }
    let requests = requests.map(|r| r.into_iter().zip(&taken).filter(|(_, t)| t.is_none()).map(|(r, _)| r).collect::<Vec<_>>());
    // the model kept for another size, or for a change that is not of the geometry
    if let Some((place, model)) = place.as_ref().and_then(|p| Some((p, p.take(&conditions, &others, &sizes)?))) {
        match &requests {
            Some(requests) if model.is_meshable() => {
                let prepared = model.is_prepared();
                let mut replies = placement::model_replies(&model, requests, taken, &kept, &conditions, &others);
                if !prepared && model.is_prepared() {
                    place.keep(&model, &mut replies);
                }
                return Ok(replies);
            }
            None if model.has_faces(pending.iter().flat_map(|(_, _, u)| &u.candidates)) => return Ok(vec![model.drawn()]),
            _ => {}
        }
    }
    let mut sketches = sketch::Sketches::default();
    let mut model = features::Features::new(&doc.commands);
    // A replay for meshing counts the time estimate F of version 9 section 7 and refuses above it.
    model.time_limit = request.is_some().then_some(features::TIME_LIMIT);
    model.step_keys = step_keys;
    replay_commands(doc.commands, &doc.workplanes, &doc.files, scale, &mut model, &mut sketches)?;
    if export {
        return Ok(vec![step::export(&name, &model.export_bodies())]);
    }
    if !model.has_solid() {
        if let Some(body) = survey {
            return Err(unknown(body));
        }
        return Ok(vec![Ok(sketches.reply(header))]);
    }
    // the survey's body and face names, before the build takes the model (it runs after the reply)
    let surveyed = survey.map(|body| model.survey_input(body).ok_or_else(|| unknown(body)));
    let replies = model.build(&sketches, &conditions, &doc.conditions, pending, &sizes, requests, place.as_ref())?;
    // Every face of a condition of the other kinds resolves to a face of the model, as the faces of
    // a fixed temperature do in faces.rs (version 6 section 6: the transfer rule applies to every kind).
    let resolved = |reply: &Value| {
        let named: HashSet<&str> = reply["bodies"]
            .as_array()
            .into_iter()
            .flatten()
            .flat_map(|b| b["face_table"].as_array().into_iter().flatten())
            .filter_map(|f| f["reference"].as_str())
            .collect();
        faces::unresolved_conditions(&doc.conditions, &|f| named.contains(f))
    };
    // the survey once, after the sampling, for every size's reply that has come so far
    let surveyed = match (survey, surveyed) {
        (Some(body), Some(input)) if replies.iter().any(Result::is_ok) => Some(input.and_then(|(solid, names)| defeature::survey(body, &solid.body, &|f| names[f].clone()))),
        _ => None,
    };
    let mut fresh = replies.into_iter().map(|reply| {
        let mut reply = reply?;
        resolved(&reply)?;
        if let Some(survey) = &surveyed {
            reply["defeature_survey"] = survey.clone()?;
        }
        Ok(reply)
    });
    // in the order of the sizes: a kept reply where there is one, else the replay's, kept for next time
    Ok(taken
        .into_iter()
        .enumerate()
        .map(|(i, t)| match t {
            Some(reply) => Ok(reply),
            None => {
                let reply = fresh.next().expect("a reply for every size not kept");
                if let (Ok(reply), Some(Some(kept))) = (&reply, kept.get(i)) {
                    kept.keep(reply, &conditions, &others);
                }
                reply
            }
        })
        .collect())
}
/// The largest request: a document of 131 072 bytes without its files' text, and the text of up
/// to 10 MiB of STEP files, escaped in JSON (version 7 section 10: at most twice its bytes).
const MAX_INPUT: u64 = 131_072 + 2 * 10_485_760;
fn read_input(raw: &mut Vec<u8>) -> Result<(), Error> {
    io::stdin()
        .take(MAX_INPUT + 1)
        .read_to_end(raw)
        .map_err(|e| Error::new("CAD_WORKER", "", e.to_string()))
        .and_then(|n| {
            if n as u64 <= MAX_INPUT {
                Ok(())
            } else {
                Err(Error::new("CAD_SIZE", "", "CAD document too large"))
            }
        })
}
/// The third-party notices of this executable (tools/studio_cad/THIRD_PARTY_NOTICES, written by
/// tools/studio_cad/build_worker_notices.py), carried inside it so that a copy of the executable alone can
/// still give them.
const NOTICES: &str = include_str!("THIRD_PARTY_NOTICES");

fn main() {
    // The request's start: the import cache keeps what it read only if it ended within the budget.
    let started = std::time::Instant::now();
    let mut raw = Vec::new();
    // --notices: the third-party notices as plain text; no input and no option. Not part of the
    // worker protocol: Studio never asks for them.
    if std::env::args().nth(1).as_deref() == Some("--notices") {
        if let Some(arg) = std::env::args().nth(2) {
            println!("{}", Error::new("CAD_WORKER", "", format!("Unknown worker option {arg}")).reply());
            return;
        }
        print!("{NOTICES}");
        return;
    }
    // --upgrade: the checked version 6 form of a version 1-6 document, keys in the writer's order
    // (cad_document_v6.md section 13); the heat route embeds it in a record.
    if std::env::args().nth(1).as_deref() == Some("--upgrade") {
        // --upgrade takes no option: anything after it is refused before the document is read,
        // as plc::Request::parse refuses an unknown option of --plc.
        let extra = match std::env::args().nth(2) {
            Some(arg) => Err(Error::new("CAD_WORKER", "", format!("Unknown worker option {arg}"))),
            None => Ok(()),
        };
        match extra
            .and_then(|()| read_input(&mut raw))
            .and_then(|()| document::upgrade(&raw))
        {
            Ok(doc) => println!(
                "{{\"ok\":true,\"protocol\":{PROTOCOL},\"kernel_commit\":{},\"document\":{}}}",
                Value::from(env!("SOLIDCRAFT_REVISION")),
                document::write(&doc)
            ),
            Err(e) => println!("{}", e.reply()),
        }
        return;
    }
    // --assembly-diagnostics: the constraint diagnostics of an assembly (version 13 section 5) from its
    // stored placements and the face tables given with it, `{"document", "faces"}` with `faces` a
    // protocol 9 reply or its `bodies`; nothing is replayed or written. Not part of the worker protocol:
    // the tests compare it with Studio's cadAssemblyDiagnostics.
    if std::env::args().nth(1).as_deref() == Some("--assembly-diagnostics") {
        let extra = match std::env::args().nth(2) {
            Some(arg) => Err(Error::new("CAD_WORKER", "", format!("Unknown worker option {arg}"))),
            None => Ok(()),
        };
        let reply = extra.and_then(|()| read_input(&mut raw)).and_then(|()| {
            let input: Value = serde_json::from_slice(&raw)
                .map_err(|e| Error::new("CAD_SCHEMA", "", format!("Invalid JSON: {e}")))?;
            let text = serde_json::to_vec(&input["document"]).unwrap_or_default();
            let doc = document::read(&text)?;
            let faces = document::constraints::face_geometry(&input["faces"])?;
            document::constraints::diagnostics(&doc, &faces)
        });
        match reply {
            Ok(d) => println!("{}", serde_json::json!({"ok": true, "diagnostics": d})),
            Err(e) => println!("{}", e.reply()),
        }
        return;
    }
    // --step-export: the replayed model as one STEP file (version 7 section 9); no option.
    if std::env::args().nth(1).as_deref() == Some("--step-export") {
        let extra = match std::env::args().nth(2) {
            Some(arg) => Err(Error::new("CAD_WORKER", "", format!("Unknown worker option {arg}"))),
            None => Ok(()),
        };
        let reply = extra
            .and_then(|()| read_input(&mut raw))
            .and_then(|()| document::read(&raw))
            .map(|doc| {
                // the same limits as a replay's (a defeature's removal that would end past the server's limit
                // is refused by name rather than cut off)
                limit_request(started, &doc);
                doc
            })
            .and_then(|doc| match doc.kind {
                // Version 13 section 9: an assembly is not exported as STEP; nothing is written.
                document::Kind::Assembly => Err(Error::new("CAD_EXPORT", "/kind", "An assembly cannot be exported as STEP.")
                    .with_params(json!({"reason": "assembly"}))),
                document::Kind::Part => replay(doc, None, true, None),
            });
        step::commit_cache(started.elapsed());
        println!("{}", reply.unwrap_or_else(|e| e.reply()));
        return;
    }
    // --imports-only: the document's imported solids read and checked, for the import cache (version 7 section 4).
    if std::env::args().nth(1).as_deref() == Some("--imports-only") {
        let extra = match std::env::args().nth(2) {
            Some(arg) => Err(Error::new("CAD_WORKER", "", format!("Unknown worker option {arg}"))),
            None => Ok(()),
        };
        let reply = extra.and_then(|()| read_input(&mut raw)).and_then(|()| document::read(&raw)).and_then(|doc| {
            limit_request(started, &doc);
            replay_imports(doc)
        });
        step::commit_cache(started.elapsed());
        println!("{}", reply.unwrap_or_else(|e| e.reply()));
        return;
    }
    // --step-list: the solids of one STEP file (version 7 section 4); it takes no option.
    if std::env::args().nth(1).as_deref() == Some("--step-list") {
        let extra = match std::env::args().nth(2) {
            Some(arg) => Err(Error::new("CAD_WORKER", "", format!("Unknown worker option {arg}"))),
            None => Ok(()),
        };
        let reply = extra.and_then(|()| read_input(&mut raw)).and_then(|()| step::list(&raw));
        step::commit_cache(started.elapsed());
        println!("{}", reply.unwrap_or_else(|e| e.reply()));
        return;
    }
    // --iges-list: the solids of one IGES file (stage 8b, iges.rs); it takes no option.
    if std::env::args().nth(1).as_deref() == Some("--iges-list") {
        let extra = match std::env::args().nth(2) {
            Some(arg) => Err(Error::new("CAD_WORKER", "", format!("Unknown worker option {arg}"))),
            None => Ok(()),
        };
        let reply = extra.and_then(|()| read_input(&mut raw)).and_then(|()| iges::list(&raw));
        // the translation's whole read and slot index, as --step-list keeps them (step::commit_cache)
        step::commit_cache(started.elapsed());
        println!("{}", reply.unwrap_or_else(|e| e.reply()));
        return;
    }
    // --defeature-survey=<body> (cad_document_v16.md section 5.2): taken out before the other options.
    let mut survey: Option<String> = None;
    let mut others = Vec::new();
    for arg in std::env::args().skip(1) {
        if arg == "--face-geometry" {
            // cad_document_v16.md section 10: face-table rows carry their surface's geometry
            placement::FACE_GEOMETRY.store(true, std::sync::atomic::Ordering::Relaxed);
            continue;
        }
        match arg.strip_prefix("--defeature-survey=") {
            Some(body) => survey = Some(body.to_string()),
            None => others.push(arg),
        }
    }
    let survey_form = match &survey {
        Some(b) if b.is_empty() || b.len() > 64 || !b.bytes().all(|c| c.is_ascii_alphanumeric() || b"_.-".contains(&c)) => {
            Err(Error::new("CAD_WORKER", "", "--defeature-survey names a body by its ID"))
        }
        _ => Ok(()),
    };
    let requests = survey_form.and_then(|()| plc::Request::parse(others));
    // a `--plc` request gives one reply line per size, in the order of its sizes (`--h-list`)
    let n = requests.as_ref().ok().and_then(Option::as_ref).map_or(1, Vec::len);
    let result = requests.and_then(|requests| {
        read_input(&mut raw).and_then(|()| document::read_keyed(&raw)).and_then(|(doc, keys, geometry)| {
            limit_request(started, &doc);
            // protocol 12: the pairs in contact, whose contacts carry their faces' surfaces
            let pairs = doc.interfaces.iter().filter(|x| x.state == "contact").map(|x| {
                let [a, b] = x.bodies.clone();
                if a <= b { (a, b) } else { (b, a) }
            });
            let _ = placement::CONTACT_PAIRS.set(pairs.collect());
            // a reply with a survey is not kept: the survey is not part of the key
            let (kept, place) = match (&requests, &survey) {
                (Some(asked), None) => (asked.iter().map(|r| mesh_input::MeshInput::of(geometry.as_ref(), Some(r))).collect(), model::Place::of(geometry.as_ref())),
                (None, None) => (Vec::new(), model::Place::of(geometry.as_ref())),
                _ => (Vec::new(), None),
            };
            Ok((doc, keys, kept, place))
        }).and_then(|(doc, keys, kept, place)| match doc.kind {
            // Version 13: an assembly document goes to protocol 9 (assembly.rs).
            // An assembly's bodies have qualified IDs only, which the option's ID form does not take: a
            // survey names no body of an assembly (cad_document_v16.md section 5.2).
            document::Kind::Assembly => match survey.as_deref() {
                Some(body) => Err(Error::new("CAD_ID_UNKNOWN", "/defeature_survey", "The document makes no body of this ID.")
                    .with_params(json!({"body": body}))),
                None => placement::replay(doc, requests, kept, place),
            },
            document::Kind::Part => replay_keyed(doc, requests, false, keys, survey.as_deref(), kept, place),
        })
    });
    step::commit_cache(started.elapsed());
    for line in each_size(n, result) {
        println!("{line}");
    }
}

/// The server's limit on a request that replays `doc`, started at `started` (cad_document_v7.md section 10,
/// [`step::request_limit_s`]), given to every step that bounds its own work by it: a defeature's search
/// (defeature.rs), an import's second read (analytic.rs) and the samplings again that lift a refusal of a face
/// (sample.rs). Each such step then ends with its own answer before the server stops the request. Every entry
/// point that replays a document calls it (`every_replaying_entry_point_sets_the_request_s_limits`).
fn limit_request(started: std::time::Instant, doc: &document::Document) {
    let text = doc.file_text_bytes();
    let limit_s = step::request_limit_s(text);
    step::set_started(started);
    defeature::set_time_limit(started, limit_s);
    analytic::set_time_limit(started, limit_s);
    // a test's own limit on the samplings alone (tests/simcase/test_studio_cad_h_list.py), never set by Studio
    let sampling_s = std::env::var(SAMPLING_LIMIT_TEST_ENV).ok().and_then(|s| s.parse::<f64>().ok()).unwrap_or(limit_s);
    plc::set_time_limit(started, sampling_s);
}

/// A test's limit (s) on a request's samplings in place of the server's, so that a test can ask for a sampling
/// without the time for it and see the request's named refusal ([`plc::set_time_limit`]). Studio never sets it.
const SAMPLING_LIMIT_TEST_ENV: &str = "OPENPHYSICS_CAD_TEST_SAMPLING_LIMIT_S";

/// Whether command `c` names body `b` (as its own body, a Boolean tool, an enclosure's `around`, `"all"`
/// included, or a cavity's `from`): the commands that would see an open import's body.
fn names_body(c: &Command, b: &str) -> bool {
    match c {
        Command::Sketch { .. } | Command::SplitSide { .. } => false,
        Command::Boolean { body, tools, .. } => body == b || tools.iter().any(|t| t == b),
        Command::Enclosure { body, around, .. } => {
            body == b || matches!(around, document::Around::All) || matches!(around, document::Around::Bodies(v) if v.iter().any(|t| t == b))
        }
        Command::Cavity { body, from, .. } => body == b || from == b,
        Command::Extrude { body, .. }
        | Command::Revolve { body, .. }
        | Command::Hole { body, .. }
        | Command::Import { body, .. }
        | Command::Fillet { body, .. }
        | Command::Chamfer { body, .. }
        | Command::OffsetFaces { body, .. }
        | Command::DeleteFaces { body, .. }
        | Command::Sweep { body, .. }
        | Command::Loft { body, .. }
        | Command::Shell { body, .. }
        | Command::Pattern { body, .. }
        | Command::Draft { body, .. }
        | Command::Repair { body, .. }
        | Command::Defeature { body, .. } => body == b,
    }
}

#[cfg(test)]
mod tests {
    /// Every worker option in `main` whose block replays a document (`replay(`, `replay_keyed(`, or an
    /// assembly's `placement::replay(`) sets the request's limits first ([`super::limit_request`]): a step that
    /// bounds its own work by the server's limit (a defeature's removal, an import's second read, a sampling
    /// again) otherwise gets its own fixed budget, and the server cuts the request off with no reason given (the
    /// STEP export did, after an import of 25 s).
    /// An assembly keeps its file texts in its part definitions: the request's limit counts them as the server's
    /// time limit does (cad_replay.py `_file_text_bytes`), each file entry once, so both stop the same request at the
    /// same time.
    #[test]
    fn an_assembly_s_limit_counts_every_part_definition_s_text() {
        let file = |id: &str, text: &str| {
            serde_json::json!({"id": id, "name": "a.step", "sha256": "0".repeat(64), "bytes": text.len(), "text": text})
        };
        let part = |id: &str, text: &str| {
            serde_json::json!({"id": id, "name": "P", "next_id": 4, "files": [file("file1", text)], "workplanes": [],
                               "commands": []})
        };
        let doc: crate::document::Document = serde_json::from_value(serde_json::json!({
            "format": "openphysics-cad", "version": 16, "kind": "assembly", "name": "A", "unit": "mm", "next_id": 9,
            "parts": [part("partdef1", "ISO-10303-21;\n\u{d55c}"), part("partdef5", "ISO-10303-21;\n")],
            "instances": [], "constraints": [], "materials": [], "bodies": [], "interfaces": [], "conditions": [],
            "studies": []}))
        .expect("an assembly");
        // 14 + 3 (one Hangul character in UTF-8) and 14 bytes
        assert_eq!(doc.file_text_bytes(), 31);
    }

    #[test]
    fn every_replaying_entry_point_sets_the_request_s_limits() {
        let source = include_str!("replay.rs");
        let start = source.find("\nfn main() {").expect("main");
        let end = start + source[start..].find("\n/// The server's limit on a request that replays").expect("the end of main");
        let main = &source[start..end];
        let blocks: Vec<&str> = main.split("if std::env::args().nth(1).as_deref() == Some(\"").collect();
        let mut replaying = 0;
        for block in &blocks {
            let replays = ["replay(doc", "replay_keyed(", "placement::replay("].iter().any(|r| block.contains(r));
            if replays {
                replaying += 1;
                let option = block.split('"').next().unwrap_or("the default path");
                assert!(block.contains("limit_request(started, &doc)"), "{option} replays without the request's limits");
            }
        }
        // the STEP export and the default path (--plc, the replay itself) at least
        assert!(replaying >= 2, "{replaying} replaying blocks found");
    }
}
