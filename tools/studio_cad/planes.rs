// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! Sketch planes: the built-in planes, explicit workplanes and workplanes on a planar face with
//! an offset (contract section 4).
//!
//! A face-attached plane takes its frame from the feature that created the face, recorded here
//! when the feature replays, never from the trimmed face or a kernel index. Whether the face
//! reference resolves in the model built so far is the face table's answer (`FaceLookup`).
use super::Error;
use crate::document;
use kernel::api::record::{Plane, Vec2, Vec3};
use solidcraft_kernel as kernel;
use std::collections::HashMap;

fn add(a: Vec3, b: Vec3) -> Vec3 {
    Vec3::new(a.x + b.x, a.y + b.y, a.z + b.z)
}
pub fn scaled(a: Vec3, k: f64) -> Vec3 {
    Vec3::new(a.x * k, a.y * k, a.z * k)
}
fn dot(a: Vec3, b: Vec3) -> f64 {
    a.x * b.x + a.y * b.y + a.z * b.z
}
fn cross(a: Vec3, b: Vec3) -> Vec3 {
    Vec3::new(
        a.y * b.z - a.z * b.y,
        a.z * b.x - a.x * b.z,
        a.x * b.y - a.y * b.x,
    )
}
fn unit(a: Vec3) -> Option<Vec3> {
    let n = dot(a, a).sqrt();
    (n.is_finite() && n > 0.).then(|| scaled(a, 1. / n))
}

/// The normal of a plane, `x × y`.
pub fn normal(plane: &Plane) -> Vec3 {
    cross(plane.x, plane.y)
}
/// The world point of sketch point `p`.
pub fn point(plane: &Plane, p: Vec2) -> Vec3 {
    add(
        plane.origin,
        add(scaled(plane.x, p.x), scaled(plane.y, p.y)),
    )
}
/// The world direction of sketch direction `d`.
pub fn direction(plane: &Plane, d: Vec2) -> Vec3 {
    add(scaled(plane.x, d.x), scaled(plane.y, d.y))
}

/// The plane through `origin` with in-plane `x` and `normal`; `y = normal × x`.
fn frame(origin: Vec3, x: Vec3, normal: Vec3) -> Plane {
    Plane {
        origin,
        x,
        y: cross(normal, x),
    }
}

/// A built-in plane (contract version 4 section 4).
pub fn builtin(name: &str) -> Option<Plane> {
    let (x, normal) = match name {
        "XY" => (Vec3::X, Vec3::Z),
        "YZ" => (Vec3::Y, Vec3::X),
        "ZX" => (Vec3::Z, Vec3::Y),
        _ => return None,
    };
    Some(frame(Vec3::ZERO, x, normal))
}

/// An explicit workplane; `origin` is in the document unit. document.rs has checked that both
/// axes are nonzero and perpendicular.
pub fn explicit(origin: [f64; 3], x_axis: [f64; 3], normal: [f64; 3], scale: f64) -> Option<Plane> {
    let x = unit(Vec3::new(x_axis[0], x_axis[1], x_axis[2]))?;
    let n = unit(Vec3::new(normal[0], normal[1], normal[2]))?;
    // Remove any perpendicularity residue (at most 1e-9) so the frame is orthonormal.
    let x = unit(add(x, scaled(n, -dot(x, n))))?;
    Some(frame(
        scaled(Vec3::new(origin[0], origin[1], origin[2]), scale),
        x,
        n,
    ))
}

/// What a feature records for the planes that may be attached to its faces. The feature steps
/// (features.rs) build these as each feature replays.
#[allow(dead_code)]
pub enum FeatureFrame {
    Extrude {
        plane: Plane,
        /// Along the sketch normal, negative for a flipped extrusion (mm).
        signed_depth: f64,
        /// Sketch line ID → solved start, end and outward in-plane unit normal.
        sides: HashMap<String, (Vec2, Vec2, Vec2)>,
    },
    Revolve {
        plane: Plane,
        axis_point: Vec2,
        axis_direction: Vec2,
        /// Counterclockwise about the axis direction, negative when flipped (radians).
        signed_angle: f64,
        /// Any point inside the profile: its motion gives the outward side of each cap.
        profile_point: Vec2,
    },
    Hole {
        plane: Plane,
        /// The floor depth from the sketch plane (mm); none for a through hole.
        depth: Option<f64>,
        /// Point ID → hole centre on the sketch plane.
        centres: HashMap<String, Vec2>,
    },
    /// The caps of a sweep or loft (version 9 section 5) that a plane may stand on: the sketch
    /// plane each lies in and the cap's outward normal. A sweep's end cap has none.
    Caps {
        start: Option<(Plane, Vec3)>,
        end: Option<(Plane, Vec3)>,
    },
}

/// Frames of the features replayed so far, by feature ID.
#[derive(Default)]
pub struct Frames(pub HashMap<String, FeatureFrame>);

/// What made a face, as the face table reports it.
#[allow(dead_code)]
pub enum FaceRole {
    ExtrudeStart,
    ExtrudeEnd,
    /// The side of sketch line `line`, or of its split child `child`.
    ExtrudeSide {
        line: String,
        child: Option<String>,
    },
    RevolveStart,
    RevolveEnd,
    HoleFloor {
        point: String,
    },
    /// The start or end cap of a sweep or loft.
    CapStart,
    CapEnd,
    /// The side of an arc or circle, a revolve side or a hole wall: no frame rule.
    Other,
}

/// The face table's answer for a reference in the model built so far. An ambiguous, merged
/// or split face is unresolved: it cannot host a workplane.
#[allow(dead_code)]
pub enum FaceLookup {
    Unresolved,
    /// A face of a pattern copy, a shell's inner wall or a drafted face: it hosts no plane in
    /// version 8 (section 3).
    Derived,
    Resolved {
        planar: bool,
        feature: String,
        role: FaceRole,
    },
}

/// A workplane as the document stores it (lengths in the document unit).
pub enum Workplane {
    Explicit {
        origin: [f64; 3],
        x_axis: [f64; 3],
        normal: [f64; 3],
    },
    OnFace {
        on_face: String,
        offset: f64,
    },
}

impl From<&document::Workplane> for Workplane {
    fn from(w: &document::Workplane) -> Self {
        match w {
            document::Workplane::Explicit(p) => Workplane::Explicit {
                origin: p.origin,
                x_axis: p.x_axis,
                normal: p.normal,
            },
            document::Workplane::OnFace(p) => Workplane::OnFace {
                on_face: p.on_face.clone(),
                offset: p.offset,
            },
        }
    }
}

/// The ID of a document workplane.
pub fn workplane_id(w: &document::Workplane) -> &str {
    match w {
        document::Workplane::Explicit(p) => &p.id,
        document::Workplane::OnFace(p) => &p.id,
    }
}

fn rotate(v: Vec3, axis: Vec3, angle: f64) -> Vec3 {
    // Rodrigues' rotation of v about the unit axis.
    let (s, c) = angle.sin_cos();
    add(
        add(scaled(v, c), scaled(cross(axis, v), s)),
        scaled(axis, dot(axis, v) * (1. - c)),
    )
}

impl Frames {
    /// The frame of a planar face from the table of contract section 4; `None` when the
    /// face's kind has no frame rule.
    fn face_frame(&self, feature: &str, role: &FaceRole) -> Option<Plane> {
        match (self.0.get(feature)?, role) {
            (
                FeatureFrame::Extrude {
                    plane,
                    signed_depth,
                    ..
                },
                FaceRole::ExtrudeEnd,
            ) => {
                let n = normal(plane);
                Some(frame(
                    add(plane.origin, scaled(n, *signed_depth)),
                    plane.x,
                    scaled(n, signed_depth.signum()),
                ))
            }
            (
                FeatureFrame::Extrude {
                    plane,
                    signed_depth,
                    ..
                },
                FaceRole::ExtrudeStart,
            ) => Some(frame(
                plane.origin,
                plane.x,
                scaled(normal(plane), -signed_depth.signum()),
            )),
            (FeatureFrame::Extrude { plane, sides, .. }, FaceRole::ExtrudeSide { line, .. }) => {
                let (a, b, outward) = sides.get(line)?;
                let x = unit(direction(plane, Vec2::new(b.x - a.x, b.y - a.y)))?;
                Some(frame(
                    point(plane, *a),
                    x,
                    unit(direction(plane, *outward))?,
                ))
            }
            (
                FeatureFrame::Revolve {
                    plane,
                    axis_point,
                    axis_direction,
                    signed_angle,
                    profile_point,
                },
                FaceRole::RevolveStart | FaceRole::RevolveEnd,
            ) => {
                if signed_angle.abs() >= std::f64::consts::TAU {
                    return None;
                }
                let n = normal(plane);
                let a = point(plane, *axis_point);
                let d = unit(direction(plane, *axis_direction))?;
                let motion = cross(d, add(point(plane, *profile_point), scaled(a, -1.)));
                let side = (dot(motion, n) * signed_angle.signum()).signum();
                if matches!(role, FaceRole::RevolveStart) {
                    return Some(frame(plane.origin, plane.x, scaled(n, -side)));
                }
                let turn = |v: Vec3| rotate(v, d, *signed_angle);
                let origin = add(a, turn(add(plane.origin, scaled(a, -1.))));
                Some(frame(origin, turn(plane.x), scaled(turn(n), side)))
            }
            (
                FeatureFrame::Hole {
                    plane,
                    depth: Some(depth),
                    centres,
                },
                FaceRole::HoleFloor { point: id },
            ) => {
                let n = normal(plane);
                let c = point(plane, *centres.get(id)?);
                Some(frame(add(c, scaled(n, -depth)), plane.x, n))
            }
            (FeatureFrame::Caps { start: Some((plane, outward)), .. }, FaceRole::CapStart)
            | (FeatureFrame::Caps { end: Some((plane, outward)), .. }, FaceRole::CapEnd) => {
                Some(frame(plane.origin, plane.x, *outward))
            }
            _ => None,
        }
    }

    /// The plane of a sketch: a built-in plane, or workplane `index` of the document.
    pub fn workplane(
        &self,
        wp: &Workplane,
        index: usize,
        scale: f64,
        lookup: &dyn Fn(&str) -> FaceLookup,
    ) -> Result<Plane, Error> {
        match wp {
            Workplane::Explicit {
                origin,
                x_axis,
                normal,
            } => explicit(*origin, *x_axis, *normal, scale).ok_or_else(|| {
                Error::new(
                    "CAD_SCHEMA",
                    format!("/workplanes/{index}"),
                    "Invalid workplane axes",
                )
            }),
            Workplane::OnFace { on_face, offset } => {
                let path = format!("/workplanes/{index}/on_face");
                let not_planar = || {
                    Error::new(
                        "CAD_PLANE_FACE",
                        format!("/workplanes/{index}"),
                        "A sketch plane needs a planar face of an extrusion end, start or line side, a revolve cap or a hole floor",
                    )
                };
                match lookup(on_face) {
                    FaceLookup::Unresolved => Err(Error::new(
                        "CAD_REF_UNRESOLVED",
                        path.clone(),
                        "The workplane's face is not in the model",
                    )),
                    FaceLookup::Derived => Err(Error::new(
                        "CAD_PLANE_FACE",
                        path.clone(),
                        "A face of a pattern copy, a shell's inner wall or a drafted face cannot host a workplane",
                    )),
                    FaceLookup::Resolved { planar: false, .. } => Err(not_planar()),
                    FaceLookup::Resolved {
                        planar: true,
                        feature,
                        role,
                    } => {
                        let mut plane = self.face_frame(&feature, &role).ok_or_else(not_planar)?;
                        plane.origin = add(plane.origin, scaled(normal(&plane), offset * scale));
                        Ok(plane)
                    }
                }
            }
        }
    }
}
