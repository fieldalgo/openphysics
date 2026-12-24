// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! A replayed model as a `--plc` request samples it, at one size after another, and its place in the import cache.
//!
//! The replay of the commands, the exact measures, the contacts between the bodies and the points the sampling starts
//! from do not depend on the size, and on a part of a few hundred faces with an enclosure around it they take most of the
//! request. They are kept under the document's geometry without the sizes (mesh_input.rs), so that another size, curve
//! tolerance or size of a face samples the kept model. A kept body is the kernel's own native form,
//! exact to the bit; a model that would not read back the same is not kept. The worker still reads and checks the
//! whole document each time. The reply is the same to the byte with and without the cache.
use super::plc::{self, Contact, Meeting, Prepared};
use super::{Error, FixedTemperature, mesh_input, step};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use solidcraft_kernel as kernel;

/// The first bytes of an entry, before the checksum of the rest.
const MAGIC: &str = "openphysics model 1\n";

/// The model, checked for everything that is refused before the sampling.
pub struct Model {
    /// The reply but for its `plc`.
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
    prepared: plc::Kept,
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
            prepared: std::cell::OnceCell::new(),
        }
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
        let prepared = self.prepared.get_or_init(|| Prepared::new(&bodies, meeting));
        let (k, face, cause, off) = match plc::plc(&ids, &bodies, prepared, &name, sizing)? {
            Ok(built) => {
                let mut reply = self.reply.clone();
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

    /// The entry's text, or `None` for a model that was not sampled yet or that the kernel does not write whole.
    fn text(&self) -> Option<Vec<u8>> {
        let mut bodies = self.bodies.clone();
        let prepared = self.prepared.get()?.kept(&mut bodies)?;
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
        let Entry { reply, ids, names, lengths, contacts, one_operation, assembly, prepared } = serde_json::from_slice(&text[..line]).ok()?;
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
        let prepared = Prepared::again(prepared, &all, &meeting)?;
        Some(Model { reply, ids, names, bodies, meeting, one_operation, assembly, prepared: std::cell::OnceCell::from(prepared) })
    }
}

/// Where the model of a request's geometry is kept.
pub struct Place(std::path::PathBuf, String);

impl Place {
    pub fn of(keys: Option<&mesh_input::Keys>, requests: Option<&Vec<plc::Request>>) -> Option<Place> {
        mesh_input::model_entry(keys, requests).map(|(dir, name)| Place(dir, name))
    }

    /// The kept model with the document's conditions, or `None`: no entry, one that does not check out, or a condition on
    /// a face the model does not have, which the replay then refuses.
    pub fn take(&self, fixed: &[FixedTemperature], others: &[String], sizes: &[plc::FaceSize]) -> Option<Model> {
        let bytes = step::cache_get(&self.0, &self.1)?;
        Model::read(mesh_input::opened(MAGIC, &bytes)?, fixed, others, sizes)
    }

    /// Keep `model`, written with the rest of the request's cache at its end and within its budget (`step::commit_cache`):
    /// only one that was sampled, only when nothing was cut short for time, and only if its text reads back the same.
    pub fn keep(&self, model: &Model) {
        if step::is_unsure() {
            return;
        }
        let Some(text) = model.text() else { return };
        let back = Model::read(&text, &[], &[], &[]).and_then(|m| m.text());
        if back.is_some_and(|b| b == text) {
            step::cache_put(&self.0, &self.1, mesh_input::sealed(MAGIC, &text));
        }
    }
}
