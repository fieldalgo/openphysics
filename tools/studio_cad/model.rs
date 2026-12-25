// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! A replayed model as a plain replay draws it and a `--plc` request samples it, at one size after another, and its place
//! in the import cache.
//!
//! The replay of the commands, the exact measures, the contacts between the bodies and the points the sampling starts
//! from do not depend on the size, a material, a condition or a study, and on a part of a few hundred faces with an
//! enclosure around it they take most of the request. They are kept under the document's geometry without the sizes
//! (mesh_input.rs), so that a plain replay of the same geometry draws the kept model, and a request at another size, curve
//! tolerance or size of a face samples it. A plain replay keeps the model without the points, which the first `--plc`
//! request adds. A kept body is the kernel's own native form,
//! exact to the bit; a model that would not read back the same is not kept. The worker still reads and checks the
//! whole document each time. The reply is the same to the byte with and without the cache.
use super::plc::{self, Contact, Meeting, Prepared};
use super::{Error, FixedTemperature, features, mesh_input, placement, step};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use solidcraft_kernel as kernel;

/// The first bytes of an entry, before the checksum of the rest.
const MAGIC: &str = "openphysics model 1\n";

/// The model, checked for everything that is refused before the sampling.
pub struct Model {
    /// The reply but for its `plc` or display meshes, its `contacts` and a part's `geometry` rows ([`Model::reply`]).
    reply: Value,
    ids: Vec<String>,
    /// The name of each face of each body, by the kernel's order.
    names: Vec<Vec<String>>,
    bodies: Vec<kernel::Body>,
    meeting: Meeting,
    /// The contacts (their two bodies) whose sides one operation made.
    one_operation: Vec<(usize, usize)>,
    /// An assembly refuses a face in a contact that it cannot sample as the contact.
    assembly: bool,
    /// Whether a `--plc` request on it is refused before the sampling: the replay then says why.
    meshable: bool,
    /// Of a kept model: the areas of its bodies' faces measured before ([`plc::measured_areas`]).
    areas: Vec<Vec<Option<f64>>>,
    prepared: std::cell::OnceCell<Prepared>,
}

/// An entry's text: this as one line of JSON, then the bodies in the kernel's native form, one after another.
#[derive(Serialize, Deserialize)]
struct Entry {
    reply: Value,
    ids: Vec<String>,
    names: Vec<Vec<String>>,
    /// The length of each body: the model's in order, then those that its contacts cut.
    lengths: Vec<usize>,
    contacts: Vec<Contact>,
    one_operation: Vec<(usize, usize)>,
    assembly: bool,
    meshable: bool,
    areas: Vec<Vec<Option<f64>>>,
    prepared: Option<plc::Kept>,
}

impl Model {
    pub fn new(
        reply: Value,
        ids: &[&str],
        bodies: &[&kernel::Body],
        meeting: Meeting,
        name: &dyn Fn(usize, usize) -> String,
        one_operation: &dyn Fn(&Contact) -> bool,
        assembly: bool,
    ) -> Model {
        Model {
            reply,
            ids: ids.iter().map(|id| id.to_string()).collect(),
            names: bodies.iter().enumerate().map(|(k, b)| (0..b.face_count()).map(|f| name(k, f)).collect()).collect(),
            bodies: bodies.iter().map(|b| (*b).clone()).collect(),
            one_operation: meeting.contacts.iter().filter(|c| one_operation(c)).map(|c| (c.a, c.b)).collect(),
            meeting,
            assembly,
            meshable: true,
            areas: Vec::new(),
            prepared: std::cell::OnceCell::new(),
        }
    }

    pub fn meshable(self, meshable: bool) -> Model {
        Model { meshable, ..self }
    }

    pub fn is_meshable(&self) -> bool {
        self.meshable
    }

    /// Whether the sampling has what it starts from.
    pub fn is_prepared(&self) -> bool {
        self.prepared.get().is_some()
    }

    /// Whether the model has every face of `references`.
    pub fn has_faces<'a>(&self, mut references: impl Iterator<Item = &'a String>) -> bool {
        let names: std::collections::HashSet<&str> = self.names.iter().flatten().map(String::as_str).collect();
        references.all(|r| names.contains(r.as_str()))
    }

    /// The reply but for its `plc` or display meshes; `pair_areas`: `--contact-pairs`.
    fn reply(&self, pair_areas: bool) -> Result<Value, Error> {
        let ids: Vec<&str> = self.ids.iter().map(String::as_str).collect();
        let mut reply = self.reply.clone();
        reply["contacts"] = plc::contacts_json(&self.meeting, &ids, &|k, f| self.names[k][f].clone(), pair_areas);
        // --face-geometry (cad_document_v16.md section 10): each row of a plane, cylinder, cone or sphere; an assembly's
        // rows have it already
        if !self.assembly && placement::FACE_GEOMETRY.load(std::sync::atomic::Ordering::Relaxed) {
            for (body, entry) in self.bodies.iter().zip(reply["bodies"].as_array_mut().into_iter().flatten()) {
                let geometry = placement::face_geometry(body)?;
                for row in entry["face_table"].as_array_mut().into_iter().flatten() {
                    if let Some(g) = row["index"].as_u64().and_then(|i| geometry.get(i as usize)).cloned().flatten() {
                        row["geometry"] = g;
                    }
                }
            }
        }
        Ok(reply)
    }

    /// A part's reply to a plain replay: the display meshes, one per body, made at once on up to as many threads as the
    /// machine has cores, and read in body order (the first failure in that order is the answer).
    pub fn drawn(&self) -> Result<Value, Error> {
        let mut reply = self.reply(false)?;
        let bodies = &self.bodies;
        let meshes = plc::each_at_once(bodies.len(), |k| bodies[k].mesh(&kernel::MeshTolerance::chord(0.01)));
        for (k, mesh) in meshes.into_iter().enumerate() {
            let mesh = mesh.map_err(|e| e.to_string())?;
            if let Some(face) = features::undrawn(mesh.tri_face.iter().map(|&f| f as usize), 0..self.names[k].len()) {
                return Err(features::undrawn_error(self.names[k][face].clone()));
            }
            reply["bodies"][k]["mesh"] = json!({"vertices_mm":mesh.positions,"triangles":mesh.triangles,"owners":mesh.tri_face,
                "edges_mm":mesh.edges,"edge_faces":mesh.edge_faces});
        }
        Ok(reply)
    }

    /// The reply at the size of `request`: PLC version 2 (contract version 6, section 8), curved edges and faces sampled.
    pub fn sampled(&self, request: &plc::Request) -> Result<Value, Error> {
        let ids: Vec<&str> = self.ids.iter().map(String::as_str).collect();
        let bodies: Vec<&kernel::Body> = self.bodies.iter().collect();
        let name = |k: usize, f: usize| self.names[k][f].clone();
        let meeting = &self.meeting;
        let sizing = plc::Sizing {
            h: request.h_mm,
            tolerance: Some(request.curve_tolerance_mm.unwrap_or(plc::DEFAULT_CURVE_TOLERANCE_MM.min(request.h_mm))),
            edge_points: request.edge_points,
            contact_pairs: request.contact_pairs,
        };
        // a face sampled on its spline although the kernel reads it as a torus counts as free-form (version 16
        // sections 6.3 and 11), with this size's tolerance and first chord, as its sampling has them
        let loose = plc::loose_faces(&bodies, &sizing, meeting);
        let made = |c: &Contact| self.one_operation.contains(&(c.a, c.b));
        if let Some(refused) = plc::on_loose_torus(&ids, &name, meeting, &loose, sizing.tolerance, &made) {
            return Err(refused);
        }
        let prepared = self.prepared.get_or_init(|| Prepared::new(&bodies, meeting, &self.areas));
        let (k, face, cause, off) = match plc::plc(&ids, &bodies, prepared, &name, sizing)? {
            Ok(built) => {
                let mut reply = self.reply(request.contact_pairs)?;
                reply["plc"] = built;
                return Ok(reply);
            }
            Err(plc::Unsampled(k, face, cause, off)) => (k, face, cause, off),
        };
        Err(match (cause, off) {
            // more triangles than the sampling may make (cad_document_v16.md section 21.1): no face is to blame
            (Some(plc::TRIANGLES), _) => plc::too_many_triangles(face),
            // a contact on free-form faces that are not the same
            (Some(cause @ (plc::APART | plc::RIM)), Some(off)) => plc::off_partner(&bodies, &ids, &name, cause, &off),
            // the sampling and the contacts do not agree on a shared face
            (Some(plc::UNSHARED), _) => {
                let pair = meeting.contact_at(k, face).map_or([ids[k], ids[k]], |c| [ids[c.a], ids[c.b]]);
                Error::coded("CAD_MESH_UNSUPPORTED", format!("The contact area of two bodies cannot be computed at face {}.", name(k, face)))
                    .with_params(json!({"reason": "contact", "bodies": pair, "face": name(k, face)}))
            }
            (cause, off) => {
                // A thin penetration (version 13 section 7): the face that cannot be sampled lies in a contact.
                let touches = |c: &&Contact| (c.a == k && c.pieces_a.iter().any(|p| p.face == face)) || (c.b == k && c.pieces_b.iter().any(|p| p.face == face));
                if let Some(c) = meeting.contacts.iter().find(touches).filter(|_| self.assembly) {
                    return Err(plc::contact_refused([ids[c.a], ids[c.b]], None));
                }
                let mut params = json!({"reason": "surface", "face": name(k, face)});
                if let Some(cause) = cause {
                    params["cause"] = json!(cause);
                }
                // cause off_surface: how far the edge's sample lies off the face, and the edge's faces
                if let Some(off) = off {
                    params["distance_mm"] = json!(off.distance);
                    params["edge_faces"] = json!(off.edge_faces.iter().map(|&(k, f)| name(k, f)).collect::<Vec<_>>());
                }
                Error::coded("CAD_MESH_UNSUPPORTED", format!("The worker cannot sample face {} for meshing.", name(k, face))).with_params(params)
            }
        })
    }

    /// The entry's text, or `None` for a model that the kernel does not write whole.
    fn text(&self) -> Option<Vec<u8>> {
        let mut bodies = self.bodies.clone();
        let areas = bodies.iter().enumerate().map(|(k, b)| plc::measured_areas(b, self.areas.get(k).map_or(&[], Vec::as_slice))).collect();
        let prepared = match self.prepared.get() {
            Some(prepared) => Some(prepared.kept(&mut bodies)?),
            None => None,
        };
        // a face left unproved by the operation that made it is not said in the native form
        if bodies.iter().any(|b| !b.unchecked_faces().is_empty()) {
            return None;
        }
        let written: Vec<Vec<u8>> = bodies.iter().map(|b| kernel::encode_native_body(b).ok()).collect::<Option<_>>()?;
        let entry = Entry {
            reply: mesh_input::cleared(self.reply.clone()),
            ids: self.ids.clone(),
            names: self.names.clone(),
            lengths: written.iter().map(Vec::len).collect(),
            contacts: self.meeting.contacts.clone(),
            one_operation: self.one_operation.clone(),
            assembly: self.assembly,
            meshable: self.meshable,
            areas,
            prepared,
        };
        let mut text = serde_json::to_vec(&entry).ok()?;
        text.push(b'\n');
        text.extend(written.into_iter().flatten());
        Some(text)
    }

    /// The model of an entry's text with the document's conditions and `sizes`.
    fn read(text: &[u8], fixed: &[FixedTemperature], others: &[String], sizes: &[plc::FaceSize]) -> Option<Model> {
        let line = text.iter().position(|&c| c == b'\n')?;
        let Entry { reply, ids, names, lengths, contacts, one_operation, assembly, meshable, areas, prepared } = serde_json::from_slice(&text[..line]).ok()?;
        let reply = mesh_input::put_conditions(reply, fixed, others)?;
        let mut rest = &text[line + 1..];
        let mut bodies = Vec::with_capacity(lengths.len());
        for n in lengths {
            let (one, after) = rest.split_at_checked(n)?;
            bodies.push(kernel::decode_native_body(one).ok()?);
            rest = after;
        }
        let all = bodies.clone();
        bodies.truncate(ids.len());
        let mut meeting = Meeting { contacts, ..Meeting::default() };
        meeting.size_faces(sizes, &bodies.iter().map(|b| b.face_count()).collect::<Vec<_>>(), &|k, f| names[k][f].clone());
        let prepared = match prepared {
            Some(kept) => std::cell::OnceCell::from(Prepared::again(kept, &all, &meeting)?),
            None => std::cell::OnceCell::new(),
        };
        Some(Model { reply, ids, names, bodies, meeting, one_operation, assembly, meshable, areas, prepared })
    }
}

/// Where the model of a document's geometry is kept.
pub struct Place(std::path::PathBuf, String);

impl Place {
    /// The same for every request on a part's geometry; for an assembly, whose rows it changes, `--face-geometry` counts.
    pub fn of(keys: Option<&mesh_input::Keys>, assembly: bool) -> Option<Place> {
        mesh_input::model_entry(keys, assembly).map(|(dir, name)| Place(dir, name))
    }

    /// The kept model with the document's conditions, or `None`: no entry, one that does not check out, or a condition on
    /// a face the model does not have, which the replay then refuses.
    pub fn take(&self, fixed: &[FixedTemperature], others: &[String], sizes: &[plc::FaceSize]) -> Option<Model> {
        let bytes = step::cache_get(&self.0, &self.1)?;
        Model::read(mesh_input::opened(MAGIC, &bytes)?, fixed, others, sizes)
    }

    /// Keep `model`, written with the rest of the request's cache at its end and within its budget (`step::commit_cache`):
    /// only when nothing was cut short for time, and only if its text reads back the same.
    /// A sampling of `replies` that was refused for want of time then says that the model is kept: asked again, the request
    /// starts from it and has that much more time.
    pub fn keep(&self, model: &Model, replies: &mut [Result<Value, Error>]) {
        if step::is_unsure() {
            return;
        }
        let Some(text) = model.text() else { return };
        let back = Model::read(&text, &[], &[], &[]).and_then(|m| m.text());
        if back.is_some_and(|b| b == text) {
            step::cache_put(&self.0, &self.1, mesh_input::sealed(MAGIC, &text));
            for params in replies.iter_mut().filter_map(|r| r.as_mut().err()?.params.as_mut()).filter(|p| p["during"] == json!("sampling")) {
                params["model_kept"] = json!(true);
            }
        }
    }
}
