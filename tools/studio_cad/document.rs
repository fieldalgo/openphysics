// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//! CAD document version 9 (docs/packages/simcase/cad_document_v9.md, extending version 8): the
//! input types, the in-memory upgrade of versions 1-8 and the document checks with a refusal code and a JSON
//! pointer. Mirrors workspace-cad-schema.mjs: both give the same code and pointer for each
//! document error (tests/simcase/studio_cad_schema.cjs).
use serde::Deserialize;
use serde_json::{Map, Value, json};
use std::cell::RefCell;
use std::collections::{HashMap, HashSet};

/// The constraint diagnostics of an assembly (version 13 section 5), mirroring workspace-cad-assembly.mjs.
#[path = "assembly_constraints.rs"]
pub mod constraints;

pub const VERSION: u64 = 17;
const MAX_SAFE: u64 = (1 << 53) - 1;

#[derive(Clone, Debug)]
pub struct Error {
    pub code: &'static str,
    pub message: String,
    pub path: Option<String>,
    /// Values that Studio uses to word the message (contract section 11); sent only when set.
    pub params: Option<Value>,
}
/// The worker's single refusal type: a stable code, an English sentence and, for a document
/// error, a JSON pointer.
impl Error {
    pub fn new(code: &'static str, path: impl Into<String>, message: impl Into<String>) -> Self {
        Error {
            code,
            message: message.into(),
            path: Some(path.into()),
            params: None,
        }
    }
    /// The same refusal with `params`.
    #[allow(dead_code)]
    pub fn with_params(mut self, params: Value) -> Self {
        self.params = Some(params);
        self
    }
    /// A refusal that points at no part of the document.
    #[allow(dead_code)]
    pub fn coded(code: &'static str, message: impl Into<String>) -> Self {
        Error {
            code,
            message: message.into(),
            path: None,
            params: None,
        }
    }
    /// The reply line: {"ok": false, "code", "refused", "path"?, "params"?}.
    pub fn reply(&self) -> Value {
        let mut reply = json!({"ok":false,"code":self.code,"refused":self.message});
        if let Some(path) = self.path.as_ref().filter(|p| !p.is_empty()) {
            reply["path"] = json!(path);
        }
        if let Some(params) = &self.params {
            reply["params"] = params.clone();
        }
        reply
    }
}
/// Refuse with a code unless `ok`.
#[allow(dead_code)]
pub fn check(ok: bool, code: &'static str, message: &str) -> Result<()> {
    if ok {
        Ok(())
    } else {
        Err(Error::coded(code, message))
    }
}
/// A kernel or replay refusal without a more specific code yet.
impl From<&str> for Error {
    fn from(message: &str) -> Self {
        Error {
            code: "CAD_REPLAY",
            message: message.into(),
            path: None,
            params: None,
        }
    }
}
impl From<String> for Error {
    fn from(message: String) -> Self {
        Error {
            code: "CAD_REPLAY",
            message,
            path: None,
            params: None,
        }
    }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Document {
    #[allow(dead_code)]
    pub format: String,
    #[allow(dead_code)]
    pub version: u64,
    /// A part document or an assembly (version 13 section 1); absent is a part document.
    #[serde(default)]
    #[allow(dead_code)]
    pub kind: Kind,
    pub name: String,
    pub unit: String,
    #[allow(dead_code)]
    pub next_id: u64,
    /// A part document's files, workplanes and commands; an assembly has none (its part definitions do).
    #[serde(default)]
    #[allow(dead_code)]
    pub files: Vec<FileEntry>,
    #[serde(default)]
    #[allow(dead_code)]
    pub workplanes: Vec<Workplane>,
    #[serde(default)]
    pub commands: Vec<Command>,
    /// An assembly's part definitions, instances and constraints (version 13 sections 1, 4 and 5);
    /// empty for a part document.
    #[serde(default)]
    #[allow(dead_code)]
    pub parts: Vec<PartDef>,
    #[serde(default)]
    #[allow(dead_code)]
    pub instances: Vec<Instance>,
    #[serde(default)]
    #[allow(dead_code)]
    pub constraints: Vec<AssemblyConstraint>,
    #[allow(dead_code)]
    pub materials: Vec<Material>,
    #[allow(dead_code)]
    pub bodies: Vec<BodyEntry>,
    #[allow(dead_code)]
    pub interfaces: Vec<Interface>,
    pub conditions: Vec<Condition>,
    #[allow(dead_code)]
    pub studies: Vec<Study>,
}
impl Document {
    /// The UTF-8 bytes of every file's text the document carries, an assembly's part definitions' included:
    /// what the server's time limit of a request counts (cad_document_v7.md section 10, cad_replay.py).
    pub fn file_text_bytes(&self) -> usize {
        self.files.iter().chain(self.parts.iter().flat_map(|p| p.files.iter())).map(|f| f.text.len()).sum()
    }
}
/// The kind of a version 13 document (section 1).
#[derive(Deserialize, Clone, Copy, PartialEq, Eq, Debug, Default)]
#[serde(rename_all = "snake_case")]
pub enum Kind {
    #[default]
    Part,
    Assembly,
}
/// A part definition of an assembly: the geometry of a version 12 document (version 13 section 1).
#[derive(Deserialize, Clone)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
pub struct PartDef {
    pub id: String,
    pub name: String,
    pub next_id: u64,
    pub files: Vec<FileEntry>,
    pub workplanes: Vec<Workplane>,
    pub commands: Vec<Command>,
}
#[allow(dead_code)]
impl PartDef {
    /// The part document of this part definition (version 13 section 1): the version 12 shape with the
    /// assembly's name for the document, the assembly's unit, version 13 and empty physics, as the worker
    /// replays it.
    pub fn document(&self, name: &str, unit: &str, shared: &[FileEntry]) -> Document {
        // version 16 section 4.2.4: the assembly's files that this part definition's imports name
        let mut files = self.files.clone();
        for f in shared {
            let named = self.commands.iter().any(|c| matches!(c, Command::Import { file, .. } if *file == f.id));
            if named && !files.iter().any(|g| g.id == f.id) {
                files.push(f.clone());
            }
        }
        Document {
            format: "openphysics-cad".into(),
            version: VERSION,
            kind: Kind::Part,
            name: name.into(),
            unit: unit.into(),
            next_id: self.next_id,
            files,
            workplanes: self.workplanes.clone(),
            commands: self.commands.clone(),
            parts: vec![],
            instances: vec![],
            constraints: vec![],
            materials: vec![],
            bodies: vec![],
            interfaces: vec![],
            conditions: vec![],
            studies: vec![],
        }
    }
}
/// An instance of a part definition (version 13 section 4).
#[derive(Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
pub struct Instance {
    pub id: String,
    pub name: Option<String>,
    pub part: String,
    pub placement: Option<Placement>,
    /// Version 16 section 4.2.4: the file and occurrence the instance came from; not geometry.
    #[serde(default)]
    pub source: Option<Source>,
}
/// Where an instance came from (version 16 section 4.2.4): a file of the assembly and an occurrence.
#[derive(Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
pub struct Source {
    pub file: String,
    pub occurrence: Vec<u64>,
}
/// A placement as written (version 13 section 4): not normalized; absent fields are the identity.
#[derive(Deserialize, Clone, Debug, Default)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
pub struct Placement {
    pub translation: Option<[f64; 3]>,
    pub rotation: Option<Rotation>,
}
/// A right-handed turn by `angle` degrees about `axis` through the part definition's origin, as written.
#[derive(Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
pub struct Rotation {
    pub axis: [f64; 3],
    pub angle: f64,
}
/// An assembly constraint (version 13 section 5): `fixed` names an instance, `mate` and `concentric`
/// two instance-qualified faces; `unresolved` names a face of the two that no longer resolves.
#[derive(Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
pub struct AssemblyConstraint {
    pub id: String,
    pub kind: String,
    pub instance: Option<String>,
    #[serde(default)]
    pub faces: Vec<String>,
    pub offset: Option<f64>,
    #[serde(default)]
    pub unresolved: Vec<Unresolved>,
}
/// A study: named analysis settings (version 10 section 5).
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
pub struct Study {
    pub id: String,
    pub name: String,
    pub kind: String,
    pub initial_kelvin: Option<f64>,
    pub time: Option<StudyTime>,
    /// A thermo-structural study's stress-free temperature and heat study (version 11 section 5).
    pub reference_kelvin: Option<f64>,
    pub heat: Option<String>,
    /// A sweep's study, parameter and values (version 12 section 5).
    pub study: Option<String>,
    pub parameter: Option<Value>,
    pub values: Option<Vec<f64>>,
    /// How many natural frequencies a modes study finds, or load factors a buckling study (version 17 sections 2
    /// and 17.2); a whole number that JSON may
    /// write with a fraction of zero, checked by the raw pass before this is read.
    pub count: Option<f64>,
    /// A structural or thermo_structural study's element order, 1 or 2 (version 16 section 15.1); a whole
    /// number that JSON may write with a fraction of zero.
    pub element_order: Option<f64>,
    /// A second-order structural or thermo_structural study's edge shape, "curved" (version 16 section
    /// 17.1); absent, the edges are straight.
    pub element_shape: Option<String>,
    /// The bodies a structural or thermo_structural study's elastic solve takes (version 16 section 18.1);
    /// absent, every body.
    pub bodies: Option<Vec<String>>,
    /// A structural or thermo_structural study's acceleration in m/s² (version 16 section 19.1), the body force
    /// being each body's density times it; the worker reads no more of it than its place and type.
    pub acceleration_m_s2: Option<Vec<f64>>,
    /// The study's mesh settings, a joule study's electric part's and a thermo_structural study's own
    /// heat part's (version 15 section 5).
    pub mesh: Option<MeshSettings>,
    pub electric_mesh: Option<MeshSettings>,
    pub heat_mesh: Option<MeshSettings>,
    /// A joule or thermo_structural study's coupling (version 14 section 5).
    pub coupling: Option<Coupling>,
}
/// A study's mesh settings (version 15 section 5), checked by the raw pass before this is read; absent
/// keys take the run's settings.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
pub struct MeshSettings {
    pub h_mm: Option<f64>,
    pub curve_tolerance_mm: Option<f64>,
}
/// The coupling of a study (version 14 section 5), checked by the raw pass before this is read; absent
/// keys take their defaults. The iteration count is a whole number that JSON may write with a fraction
/// of zero.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
pub struct Coupling {
    pub thermoelastic: Option<bool>,
    pub tolerance_k: Option<f64>,
    pub iterations: Option<f64>,
    pub relaxation: Option<f64>,
}
/// The uniform time grid of a transient study (version 10 section 5); the counts are whole numbers
/// that JSON may write with a fraction of zero.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
pub struct StudyTime {
    pub end_s: f64,
    pub steps: f64,
    pub save_every: Option<f64>,
}
/// A STEP file kept in the document (version 7 section 3).
#[derive(Deserialize, Clone)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
pub struct FileEntry {
    pub id: String,
    pub name: String,
    pub sha256: String,
    pub bytes: u64,
    pub text: String,
}
/// An edge of a fillet or chamfer, named by the two faces that meet there (version 7 section 6).
#[derive(Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
pub struct Edge {
    pub id: String,
    pub faces: [String; 2],
}
/// A material (version 6 section 4); physical values in SI units.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
pub struct Material {
    pub id: String,
    pub name: String,
    pub thermal_conductivity: f64,
    /// Version 10 section 4.
    pub density: Option<f64>,
    pub specific_heat: Option<f64>,
    pub electrical_conductivity: Option<Property>,
    /// Version 11 section 4.
    pub young_modulus: Option<Property>,
    pub poisson_ratio: Option<f64>,
    pub thermal_expansion: Option<Property>,
    /// Version 17 section 17.6 (read by buckling only).
    pub yield_strength: Option<f64>,
}
/// A property that version 14 section 4 lets take a temperature table: a number, or
/// `{"kelvin": [...], "values": [...]}` (checked by the raw pass before this is read).
#[derive(Deserialize, Clone, Debug)]
#[serde(untagged)]
#[allow(dead_code)]
pub enum Property {
    Value(f64),
    Table(PropertyTable),
}
/// The points of a temperature table (version 14 section 4).
#[derive(Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
pub struct PropertyTable {
    pub kelvin: Vec<f64>,
    pub values: Vec<f64>,
}
/// The settings of one body (version 6 section 4).
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
pub struct BodyEntry {
    pub body: String,
    pub material: Option<String>,
    pub heat_source_density: Option<f64>,
    pub mesh_size: Option<f64>,
}
/// A separated pair of bodies (version 6 section 5), or from version 17 a pair in contact (version 17 section 11).
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
pub struct Interface {
    pub bodies: [String; 2],
    pub state: String,
}
/// An explicit plane, or a plane on a planar face moved by `offset` along its outward normal.
#[derive(Deserialize, Clone)]
#[serde(untagged)]
#[allow(dead_code)]
pub enum Workplane {
    OnFace(FacePlane),
    Explicit(ExplicitPlane),
}
#[derive(Deserialize, Clone)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
pub struct ExplicitPlane {
    pub id: String,
    pub origin: [f64; 3],
    pub x_axis: [f64; 3],
    pub normal: [f64; 3],
}
#[derive(Deserialize, Clone)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
pub struct FacePlane {
    pub id: String,
    pub on_face: String,
    pub offset: f64,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Condition {
    #[allow(dead_code)]
    pub id: String,
    pub kind: String,
    /// The value fields of the kind (version 6 section 6); the others are absent.
    pub kelvin: Option<f64>,
    #[allow(dead_code)]
    pub coefficient: Option<f64>,
    #[allow(dead_code)]
    pub ambient_kelvin: Option<f64>,
    #[allow(dead_code)]
    pub flux: Option<f64>,
    pub size: Option<f64>,
    /// A `potential` condition's value (version 10 section 6).
    #[allow(dead_code)]
    pub volts: Option<f64>,
    /// The structural values (version 11 section 6): a displacement's components in the document
    /// unit, a pressure in Pa, a force in N.
    #[allow(dead_code)]
    pub dx: Option<f64>,
    #[allow(dead_code)]
    pub dy: Option<f64>,
    #[allow(dead_code)]
    pub dz: Option<f64>,
    #[allow(dead_code)]
    pub pa: Option<f64>,
    #[allow(dead_code)]
    pub fx: Option<f64>,
    #[allow(dead_code)]
    pub fy: Option<f64>,
    #[allow(dead_code)]
    pub fz: Option<f64>,
    pub faces: Vec<String>,
    pub unresolved: Vec<Unresolved>,
}
#[derive(Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
pub struct Unresolved {
    /// Read so that the document schema accepts it (deny_unknown_fields); the worker checks the
    /// candidates only.
    #[allow(dead_code)]
    pub face: String,
    #[allow(dead_code)]
    pub reason: String,
    pub candidates: Vec<String>,
    /// For the reason `replaced`, the part definition the instance had (version 13 section 6).
    #[allow(dead_code)]
    pub part: Option<String>,
}
/// An import's appearance (version 16 section 4.1): `{"color": [r, g, b]}`, each in [0, 1].
#[derive(Deserialize, Clone)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
pub struct Appearance {
    pub color: [f64; 3],
}
#[derive(Deserialize, Clone)]
#[serde(tag = "op", rename_all = "snake_case", deny_unknown_fields)]
#[allow(dead_code)]
pub enum Command {
    Sketch {
        id: String,
        plane: String,
        points: Vec<Point>,
        lines: Vec<Line>,
        arcs: Vec<Arc>,
        circles: Vec<Circle>,
        constraints: Vec<Rule>,
    },
    SplitSide {
        id: String,
        line: String,
        children: [String; 2],
    },
    Extrude {
        id: String,
        sketch: String,
        body: String,
        operation: Operation,
        depth: f64,
        flip: bool,
    },
    Revolve {
        id: String,
        sketch: String,
        body: String,
        operation: Operation,
        axis: String,
        angle: f64,
        flip: bool,
    },
    Hole {
        id: String,
        sketch: String,
        body: String,
        diameter: f64,
        depth: HoleDepth,
    },
    Boolean {
        id: String,
        body: String,
        operation: BooleanOperation,
        tools: Vec<String>,
    },
    /// Version 7 section 4: one solid of a STEP file as a new body.
    Import {
        id: String,
        file: String,
        body: String,
        item: u64,
        occurrence: Vec<u64>,
        /// Version 16 section 4.1: `"analytic"` reads revolved lines as cylinders, cones and planes; absent,
        /// the file is read as before.
        #[serde(default)]
        surfaces: Option<String>,
        /// Version 16 section 4.9: `"kernel_check"` imports a solid that fails only the kernel's tests an
        /// import may accept, as read; absent, such a solid is refused `invalid` as before.
        #[serde(default)]
        accept: Option<String>,
        /// Version 16 section 4.1: the solid's display name; display only, the replay ignores it.
        #[serde(default)]
        name: Option<String>,
        /// Version 16 section 4.1: the solid's display colour; display only, the replay ignores it.
        #[serde(default)]
        appearance: Option<Appearance>,
        /// Version 16 section 4.2.3: `true` moves the solid read at `occurrence` back by that occurrence's
        /// composed placement (the product's own geometry). The reader takes it; the worker's read of it comes
        /// with the listing's `tree`.
        #[serde(default)]
        unplaced: Option<bool>,
    },
    /// Version 7 section 7: the edits of an existing body.
    Fillet {
        id: String,
        body: String,
        radius: f64,
        edges: Vec<Edge>,
    },
    Chamfer {
        id: String,
        body: String,
        distance: f64,
        edges: Vec<Edge>,
    },
    OffsetFaces {
        id: String,
        body: String,
        distance: f64,
        faces: Vec<String>,
    },
    DeleteFaces {
        id: String,
        body: String,
        faces: Vec<String>,
    },
    /// Version 9 section 4: every closed region of `sketch` moved along `path`.
    Sweep {
        id: String,
        sketch: String,
        body: String,
        operation: Operation,
        path: SweepPath,
    },
    /// Version 9 section 4: one solid skinned through `sections` in order.
    Loft {
        id: String,
        body: String,
        operation: Operation,
        sections: Vec<Section>,
    },
    /// Version 8 section 4: a body hollowed to a wall of constant thickness, open through `open`.
    Shell {
        id: String,
        body: String,
        thickness: f64,
        open: Vec<String>,
    },
    /// Version 8 section 4: earlier features repeated along a line, about an axis or in a plane.
    /// The fields of each kind are present exactly for that kind (checked before reading).
    Pattern {
        id: String,
        body: String,
        features: Vec<String>,
        kind: PatternKind,
        #[serde(default)]
        direction: Option<Direction>,
        #[serde(default)]
        spacing: Option<f64>,
        #[serde(default)]
        axis: Option<Direction>,
        #[serde(default)]
        angle: Option<f64>,
        #[serde(default)]
        count: Option<u64>,
        #[serde(default)]
        plane: Option<String>,
    },
    /// Version 8 section 4: faces tilted about their line with the neutral plane.
    Draft {
        id: String,
        body: String,
        angle: f64,
        neutral: String,
        flip: bool,
        faces: Vec<String>,
    },
    /// Version 16 section 5.1: gaps sewn, and short edges and slivers healed, on one body in place.
    Repair {
        id: String,
        body: String,
        gap_mm: f64,
        #[serde(default)]
        short_edge_mm: Option<f64>,
        #[serde(default)]
        sliver_mm: Option<f64>,
        #[serde(default)]
        patch_holes: bool,
    },
    /// Version 16 section 5.2: small holes, fillets and chamfers removed by size from one body in place.
    Defeature {
        id: String,
        body: String,
        #[serde(default)]
        holes_mm: Option<f64>,
        #[serde(default)]
        fillets_mm: Option<f64>,
        #[serde(default)]
        chamfers_mm: Option<f64>,
        /// Face references never removed; absent is none.
        #[serde(default)]
        keep: Vec<String>,
    },
    /// Version 16 section 6.1: a new body, a box, cylinder or sphere around other bodies.
    Enclosure {
        id: String,
        body: String,
        shape: EnclosureShape,
        around: Around,
        margin: Margin,
        #[serde(default)]
        axis: Axis,
        #[serde(default = "default_subtract")]
        subtract: bool,
    },
    /// Version 16 section 6.2: a new body, the void inside the body `from` (the first by the kernel's
    /// shell order when `void` is absent).
    Cavity {
        id: String,
        body: String,
        from: String,
        #[serde(default)]
        void: Option<u64>,
    },
}
/// An enclosure subtracts the bodies it is built around unless it says otherwise (version 16 section 6.1).
fn default_subtract() -> bool {
    true
}
/// The shape of an enclosure (version 16 section 6.1).
#[derive(Deserialize, Clone, Copy, PartialEq, Eq, Debug)]
#[serde(rename_all = "snake_case")]
#[allow(dead_code)]
pub enum EnclosureShape {
    Box,
    Cylinder,
    Sphere,
}
/// A cylinder enclosure's axis (version 16 section 6.1), z when absent.
#[derive(Deserialize, Clone, Copy, PartialEq, Eq, Debug, Default)]
#[serde(rename_all = "snake_case")]
#[allow(dead_code)]
pub enum Axis {
    X,
    Y,
    #[default]
    Z,
}
/// The bodies an enclosure is built around (version 16 section 6.1): IDs, or every body (`"all"`).
#[derive(Deserialize, Clone, Debug, PartialEq, Eq)]
#[serde(try_from = "AroundIn")]
#[allow(dead_code)]
pub enum Around {
    All,
    Bodies(Vec<String>),
}
#[derive(Deserialize)]
#[serde(untagged)]
enum AroundIn {
    Bodies(Vec<String>),
    Word(String),
}
impl TryFrom<AroundIn> for Around {
    type Error = String;
    fn try_from(v: AroundIn) -> std::result::Result<Self, String> {
        match v {
            AroundIn::Bodies(ids) => Ok(Around::Bodies(ids)),
            AroundIn::Word(w) if w == "all" => Ok(Around::All),
            AroundIn::Word(w) => Err(format!("an enclosure is built around body IDs or \"all\", not {w:?}")),
        }
    }
}
/// An enclosure's margin in the document unit (version 16 section 6.1): one length (a box or a
/// sphere), `[low, high]` per axis (a box), or radial and axial (a cylinder).
#[derive(Deserialize, Clone, Debug, PartialEq)]
#[serde(untagged, deny_unknown_fields)]
#[allow(dead_code)]
pub enum Margin {
    Length(f64),
    Box { x: [f64; 2], y: [f64; 2], z: [f64; 2] },
    Cylinder { radial: f64, axial: [f64; 2] },
}
/// The path of a sweep (version 9 sections 3 and 4): a path sketch, or a helix about an axis.
#[derive(Deserialize, Clone, Debug)]
#[serde(untagged)]
#[allow(dead_code)]
pub enum SweepPath {
    Sketch {
        sketch: String,
    },
    Helix {
        axis: Direction,
        pitch: f64,
        turns: f64,
        hand: Hand,
    },
}
/// The sense in which a helix turns about its axis (version 9 section 3).
#[derive(Deserialize, Clone, Copy, PartialEq, Eq, Debug)]
#[serde(rename_all = "snake_case")]
#[allow(dead_code)]
pub enum Hand {
    Right,
    Left,
}
/// A section of a loft (version 9 section 4).
#[derive(Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
pub struct Section {
    pub sketch: String,
}
/// The kind of a pattern (version 8 section 4).
#[derive(Deserialize, Clone, Copy, PartialEq, Eq, Debug)]
#[serde(rename_all = "snake_case")]
#[allow(dead_code)]
pub enum PatternKind {
    Linear,
    Circular,
    Mirror,
}
/// A direction or an axis (version 8 section 3): a built-in plane's or a workplane's axis, or a face.
#[derive(Deserialize, Clone, Debug)]
#[serde(untagged)]
#[allow(dead_code)]
pub enum Direction {
    Plane {
        plane: String,
        axis: PlaneAxis,
        flip: bool,
    },
    Face {
        face: String,
        flip: bool,
    },
}
/// The axis of a plane that a direction names.
#[derive(Deserialize, Clone, Copy, PartialEq, Eq, Debug)]
#[serde(rename_all = "snake_case")]
#[allow(dead_code)]
pub enum PlaneAxis {
    X,
    Y,
    Normal,
}
/// How an extrusion or a revolve combines its solid with `body`.
#[derive(Deserialize, Clone, Copy, PartialEq, Eq, Debug)]
#[serde(rename_all = "snake_case")]
pub enum Operation {
    New,
    Join,
    Cut,
    Intersect,
}
#[derive(Deserialize, Clone, Copy, PartialEq, Eq, Debug)]
#[serde(rename_all = "snake_case")]
#[allow(dead_code)]
pub enum BooleanOperation {
    Union,
    Cut,
    Intersect,
}
/// A hole's depth: a length from the sketch plane, or "through".
#[derive(Deserialize, Clone, Debug)]
#[serde(untagged)]
#[allow(dead_code)]
pub enum HoleDepth {
    Length(f64),
    Through(String),
}
#[derive(Deserialize, Clone)]
#[serde(deny_unknown_fields)]
pub struct Point {
    pub id: String,
    pub xy: [f64; 2],
}
#[derive(Deserialize, Clone)]
#[serde(deny_unknown_fields)]
pub struct Line {
    pub id: String,
    pub start: String,
    pub end: String,
    #[serde(default)]
    pub construction: bool,
}
#[derive(Deserialize, Clone)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
pub struct Arc {
    pub id: String,
    pub center: String,
    pub start: String,
    pub end: String,
    #[serde(default)]
    pub construction: bool,
}
#[derive(Deserialize, Clone)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
pub struct Circle {
    pub id: String,
    pub center: String,
    pub r: f64,
    #[serde(default)]
    pub construction: bool,
}
#[derive(Deserialize, Clone)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
#[allow(dead_code)]
pub enum Rule {
    Fixed { id: String, point: String },
    Origin { id: String, point: String },
    Coincident { id: String, points: [String; 2] },
    PointOn { id: String, point: String, curve: String },
    Midpoint { id: String, point: String, line: String },
    Horizontal { id: String, line: String },
    Vertical { id: String, line: String },
    Parallel { id: String, lines: [String; 2] },
    Perpendicular { id: String, lines: [String; 2] },
    Equal { id: String, curves: [String; 2] },
    Tangent { id: String, curves: [String; 2] },
    Concentric { id: String, curves: [String; 2] },
    Length { id: String, line: String, value: f64 },
    Coordinate { id: String, point: String, axis: String, value: f64 },
    Distance { id: String, from: String, to: String, value: f64 },
    Radius { id: String, curve: String, value: f64 },
    Diameter { id: String, curve: String, value: f64 },
    Angle { id: String, lines: [String; 2], value: f64 },
}

/// Exact millimetres per document unit.
pub fn unit_scale(unit: &str) -> Option<f64> {
    match unit {
        "mm" => Some(1.),
        "cm" => Some(10.),
        "m" => Some(1000.),
        "in" => Some(25.4),
        _ => None,
    }
}

type Result<T> = std::result::Result<T, Error>;
fn schema(path: &str) -> Error {
    Error::new(
        "CAD_SCHEMA",
        path,
        "The CAD document has an unknown, missing or wrongly typed entry.",
    )
}
fn key(path: &str, k: &str) -> String {
    format!("{path}/{}", k.replace('~', "~0").replace('/', "~1"))
}
fn object<'a>(
    v: &'a Value,
    path: &str,
    required: &[&str],
    optional: &[&str],
) -> Result<&'a Map<String, Value>> {
    let map = v.as_object().ok_or_else(|| schema(path))?;
    for k in map.keys() {
        if !required.contains(&k.as_str()) && !optional.contains(&k.as_str()) {
            return Err(Error::new(
                "CAD_SCHEMA",
                key(path, k),
                format!("Unknown key {k:?} in the CAD document."),
            ));
        }
    }
    for k in required {
        if !map.contains_key(*k) {
            return Err(Error::new(
                "CAD_SCHEMA",
                key(path, k),
                format!("Missing key {k:?} in the CAD document."),
            ));
        }
    }
    Ok(map)
}
/// A list of at most `max` entries. One a user grows (a limit of 16 or more) that is longer says how long it is and
/// the limit, `params` {count, limit}, as Studio's reader does; a short fixed list (a pair, a vector) is refused as a
/// shape, without them.
fn list<'a>(v: &'a Value, path: &str, max: usize) -> Result<&'a Vec<Value>> {
    let a = v.as_array().ok_or_else(|| schema(path))?;
    if a.len() > max {
        let refusal = schema(path);
        return Err(if max >= 16 { refusal.with_params(json!({"count": a.len(), "limit": max})) } else { refusal });
    }
    Ok(a)
}
fn text<'a>(v: &'a Value, path: &str) -> Result<&'a str> {
    v.as_str().ok_or_else(|| schema(path))
}
fn number(v: &Value, path: &str) -> Result<f64> {
    v.as_f64().ok_or_else(|| schema(path))
}
fn vector(v: &Value, path: &str, n: usize) -> Result<Vec<f64>> {
    let a = list(v, path, n)?;
    if a.len() != n {
        return Err(schema(path));
    }
    a.iter()
        .enumerate()
        .map(|(i, x)| number(x, &format!("{path}/{i}")))
        .collect()
}
/// Two names, as a constraint's `points`, `lines` or `curves`.
fn pair(v: &Value, path: &str) -> Result<()> {
    let a = list(v, path, 2)?;
    if a.len() != 2 {
        return Err(schema(path));
    }
    for (k, x) in a.iter().enumerate() {
        text(x, &format!("{path}/{k}"))?;
    }
    Ok(())
}
fn construction(curve: &Map<String, Value>, path: &str) -> Result<()> {
    match curve.get("construction") {
        Some(v) if !v.is_boolean() => Err(schema(&format!("{path}/construction"))),
        _ => Ok(()),
    }
}

const REASONS: [&str; 3] = ["split", "merge", "deleted"];
const OPERATIONS: [&str; 4] = ["new", "join", "cut", "intersect"];
const BOOLEANS: [&str; 3] = ["union", "cut", "intersect"];
/// Constraint values that are lengths, bounded 1e-5 to 1e6 mm.
const LENGTH_KINDS: [&str; 4] = ["length", "distance", "radius", "diameter"];

/// The keys of a constraint kind in a grammar: 3 (versions 1-3), 4, or 5 and later.
fn rule_keys(kind: &str, grammar: u64) -> Option<&'static [&'static str]> {
    Some(match (kind, grammar >= 5) {
        ("fixed" | "origin", _) => &["id", "kind", "point"],
        ("horizontal" | "vertical", _) => &["id", "kind", "line"],
        ("length", _) => &["id", "kind", "line", "value"],
        ("coincident", true) => &["id", "kind", "points"],
        ("point_on", true) => &["id", "kind", "point", "curve"],
        ("midpoint", true) => &["id", "kind", "point", "line"],
        ("parallel" | "perpendicular", true) => &["id", "kind", "lines"],
        ("equal" | "tangent" | "concentric", true) => &["id", "kind", "curves"],
        ("coordinate", true) => &["id", "kind", "point", "axis", "value"],
        ("distance", true) => &["id", "kind", "from", "to", "value"],
        ("radius" | "diameter", true) => &["id", "kind", "curve", "value"],
        ("angle", true) => &["id", "kind", "lines", "value"],
        _ => return None,
    })
}
/// The keys of a pattern by its kind (version 8 section 4).
fn pattern_keys(kind: &str) -> Option<&'static [&'static str]> {
    Some(match kind {
        "linear" => &["op", "id", "body", "features", "kind", "direction", "spacing", "count"],
        "circular" => &["op", "id", "body", "features", "kind", "axis", "angle", "count"],
        "mirror" => &["op", "id", "body", "features", "kind", "plane"],
        _ => return None,
    })
}
/// The keys an import may carry after the version 7 keys, in the writers' order, each with the version
/// that brought it: how its surfaces are read, then `name` and `appearance` (version 16 section 4.1), which
/// are display only (no mesh key or record reads them).
const IMPORT_OPTIONAL_KEYS: [(&str, u64); 5] = [
    ("surfaces", SURFACES_VERSION),
    ("accept", ACCEPT_VERSION),
    ("name", 16),
    ("appearance", 16),
    ("unplaced", STEP_ASSEMBLY_SINCE),
];
/// The document version that brings the keys of a STEP assembly read as an assembly document (version 16
/// section 4.2): an import's `unplaced`, an assembly's own `files` and an instance's `source`. One constant for
/// the three, as in Studio's reader.
pub const STEP_ASSEMBLY_SINCE: u64 = 16;
/// The document version that brings an import's `accept` (version 16 section 4.9): `"kernel_check"`
/// accepts a solid that fails only the kernel's named strict tests. One constant, as in Studio's reader.
const ACCEPT_VERSION: u64 = 16;
/// The document version that brings an import's `surfaces`: a version is frozen once a release writes it,
/// so this moves if one is published first.
const SURFACES_VERSION: u64 = 16;
/// The first version whose documents hold up to 512 commands and 512 body entries (version 16
/// section 7); before it, 128 each.
const LONG_LISTS_VERSION: u64 = 16;
/// The most commands, or body entries, a document of this grammar holds.
fn list_limit(grammar: u64) -> usize {
    if grammar >= LONG_LISTS_VERSION {
        512
    } else {
        128
    }
}
/// The optional keys of an import in a document of `version`.
fn import_optional(version: u64) -> Vec<&'static str> {
    IMPORT_OPTIONAL_KEYS.iter().filter(|(_, from)| version >= *from).map(|(k, _)| *k).collect()
}
/// An import's appearance at `path` (version 16 section 4.1): exactly {color}, CAD_SCHEMA at the object
/// (or at the unknown or missing key); `color` an array of 3 finite numbers, CAD_SCHEMA at `path`/color
/// (or at `path`/color/i); then each component in [0, 1], CAD_RANGE at `path`/color/i.
fn check_appearance(v: &Value, path: &str) -> Result<()> {
    let map = object(v, path, &["color"], &[])?;
    let color = vector(&map["color"], &format!("{path}/color"), 3)?;
    for (i, x) in color.iter().enumerate() {
        if !(*x >= 0. && *x <= 1.) {
            return Err(range(format!("{path}/color/{i}"), "A colour component is a number from 0 to 1."));
        }
    }
    Ok(())
}
/// The limits of version 16 section 7: face references in a defeature's `keep`, bodies an enclosure is
/// built around, the largest repair gap (mm) and the largest enclosure margin (mm).
const KEEP_LIMIT: usize = 128;
const AROUND_LIMIT: usize = 64;
const GAP_LIMIT_MM: f64 = 1.;
const MARGIN_LIMIT_MM: f64 = 1e6;
/// The sizes of a defeature, at least one of which is given (version 16 section 5.2).
const DEFEATURE_SIZES: [&str; 3] = ["holes_mm", "fillets_mm", "chamfers_mm"];
/// The lengths of an enclosure's margin with their pointers under `q`, in the writers' order (version 16
/// section 6.1): one length; radial, axial low and high; or the low and high of x, y and z. The form is
/// checked first (check_margin).
fn margin_lengths(m: &Value, q: &str) -> Vec<(f64, String)> {
    let at = |v: &Value| v.as_f64().unwrap_or(f64::NAN);
    if m.is_number() {
        return vec![(at(m), q.to_string())];
    }
    if m.get("radial").is_some() {
        return vec![
            (at(&m["radial"]), format!("{q}/radial")),
            (at(&m["axial"][0]), format!("{q}/axial/0")),
            (at(&m["axial"][1]), format!("{q}/axial/1")),
        ];
    }
    ["x", "y", "z"]
        .iter()
        .flat_map(|k| [(at(&m[*k][0]), format!("{q}/{k}/0")), (at(&m[*k][1]), format!("{q}/{k}/1"))])
        .collect()
}
/// The optional keys of the commands of version 16 sections 5 and 6, in the writers' order after
/// their required keys (op_keys); none for any other command.
fn op_optional(op: &str) -> &'static [&'static str] {
    match op {
        "repair" => &["short_edge_mm", "sliver_mm", "patch_holes"],
        "defeature" => &["holes_mm", "fillets_mm", "chamfers_mm", "keep"],
        "enclosure" => &["axis", "subtract"],
        "cavity" => &["void"],
        _ => &[],
    }
}
/// An enclosure's margin at `path` for its shape (version 16 section 6.1): the form only; the
/// ranges are checked with the references.
fn check_margin(v: &Value, shape: &str, path: &str) -> Result<()> {
    match (shape, v) {
        ("box" | "sphere", Value::Number(_)) => Ok(()),
        ("box", Value::Object(_)) => {
            let m = object(v, path, &["x", "y", "z"], &[])?;
            for k in ["x", "y", "z"] {
                vector(&m[k], &format!("{path}/{k}"), 2)?;
            }
            Ok(())
        }
        ("cylinder", _) => {
            let m = object(v, path, &["radial", "axial"], &[])?;
            number(&m["radial"], &format!("{path}/radial"))?;
            vector(&m["axial"], &format!("{path}/axial"), 2)?;
            Ok(())
        }
        _ => Err(schema(path)),
    }
}
fn op_keys(op: &str, grammar: u64) -> Option<&'static [&'static str]> {
    Some(match (op, grammar) {
        ("sweep", 9) => &["op", "id", "sketch", "body", "operation", "path"],
        ("loft", 9) => &["op", "id", "body", "operation", "sections"],
        // version 16 sections 5 and 6: the required keys; op_optional has the others
        ("repair", 16) => &["op", "id", "body", "gap_mm"],
        ("defeature", 16) => &["op", "id", "body"],
        ("enclosure", 16) => &["op", "id", "body", "shape", "around", "margin"],
        ("cavity", 16) => &["op", "id", "body", "from"],
        (_, 17) => return op_keys(op, 16),
        (_, 16) => return op_keys(op, 15),
        (_, 15) => return op_keys(op, 14),
        (_, 14) => return op_keys(op, 13),
        (_, 13) => return op_keys(op, 12),
        (_, 12) => return op_keys(op, 11),
        (_, 11) => return op_keys(op, 10),
        (_, 10) => return op_keys(op, 9),
        (_, 9) => return op_keys(op, 8),
        ("shell", 8) => &["op", "id", "body", "thickness", "open"],
        ("draft", 8) => &["op", "id", "body", "angle", "neutral", "flip", "faces"],
        // a pattern's keys depend on its kind (pattern_keys); these are the linear ones
        ("pattern", 8) => pattern_keys("linear").unwrap(),
        (_, 8) => return op_keys(op, 7),
        ("import", 7) => &["op", "id", "file", "body", "item", "occurrence"],
        ("fillet", 7) => &["op", "id", "body", "radius", "edges"],
        ("chamfer", 7) => &["op", "id", "body", "distance", "edges"],
        ("offset_faces", 7) => &["op", "id", "body", "distance", "faces"],
        ("delete_faces", 7) => &["op", "id", "body", "faces"],
        (_, 7) => return op_keys(op, 5),
        ("sketch", 5) => &[
            "op",
            "id",
            "plane",
            "points",
            "lines",
            "arcs",
            "circles",
            "constraints",
        ],
        ("sketch", _) => &["op", "id", "plane", "points", "lines", "constraints"],
        ("extrude", 5) => &["op", "id", "sketch", "body", "operation", "depth", "flip"],
        ("extrude", _) => &["op", "id", "sketch", "body", "depth"],
        ("revolve", 5) => &[
            "op",
            "id",
            "sketch",
            "body",
            "operation",
            "axis",
            "angle",
            "flip",
        ],
        ("hole", 5) => &["op", "id", "sketch", "body", "diameter", "depth"],
        ("boolean", 5) => &["op", "id", "body", "operation", "tools"],
        ("split_side", 3) => &["op", "line", "children"],
        ("split_side", _) => &["op", "id", "line", "children"],
        ("set_dimension", 3) => &["op", "target", "value"],
        _ => return None,
    })
}

/// A shell's `open` or a draft's `faces`: 1-128 face references, none twice (version 8 section 4).
fn face_list(v: &Value, path: &str, message: &str) -> Result<()> {
    let faces = list(v, path, 128)?;
    for (k, f) in faces.iter().enumerate() {
        reference(f, &format!("{path}/{k}"))?;
    }
    let mut unique = HashSet::new();
    if faces.is_empty() || !faces.iter().all(|f| unique.insert(f.as_str().unwrap())) {
        return Err(Error::new("CAD_SCHEMA", path, message));
    }
    Ok(())
}
/// A direction or an axis: exactly {plane, axis, flip} or {face, flip} (version 8 section 3).
fn direction(v: &Value, path: &str) -> Result<()> {
    let map = if v.get("face").is_some() && v.is_object() {
        let map = object(v, path, &["face", "flip"], &[])?;
        reference(&map["face"], &format!("{path}/face"))?;
        map
    } else {
        let map = object(v, path, &["plane", "axis", "flip"], &[])?;
        text(&map["plane"], &format!("{path}/plane"))?;
        if !matches!(map["axis"].as_str(), Some("x" | "y" | "normal")) {
            return Err(schema(&format!("{path}/axis")));
        }
        map
    };
    if !map["flip"].is_boolean() {
        return Err(schema(&format!("{path}/flip")));
    }
    Ok(())
}

/// Keys and types of the commands of one grammar; pointers into the file as written. Version 6
/// keeps the commands of version 5; version 7 adds the import and the edits of any body; version 8
/// shells, patterns and drafts.
fn check_commands(v: &Value, grammar: u64) -> Result<()> {
    // version 16 adds the commands of sections 5 and 6; before it they are unknown commands
    let ops = if grammar >= 16 {
        16
    } else if grammar >= 7 {
        grammar.min(9)
    } else {
        grammar.min(5)
    };
    // version 16 section 4.1: an import's display keys (unknown keys before grammar 16)
    let display = import_optional(grammar);
    let display = display.as_slice();
    let limit = list_limit(grammar);
    let grammar = grammar.min(5);
    for (i, c) in list(v, "/commands", limit)?.iter().enumerate() {
        let path = format!("/commands/{i}");
        let op = c.get("op").and_then(Value::as_str).unwrap_or("");
        let keys = op_keys(op, ops).ok_or_else(|| {
            Error::new(
                "CAD_SCHEMA",
                format!("{path}/op"),
                format!("Unknown CAD command {op:?}."),
            )
        })?;
        let keys = if op == "pattern" {
            let kind = c.get("kind").and_then(Value::as_str).unwrap_or("");
            pattern_keys(kind).ok_or_else(|| {
                Error::new(
                    "CAD_SCHEMA",
                    format!("{path}/kind"),
                    format!("Unknown CAD pattern kind {:?}.", c.get("kind").unwrap_or(&Value::Null)),
                )
            })?
        } else {
            keys
        };
        let optional = if op == "import" { display } else { op_optional(op) };
        let map = object(c, &path, keys, optional)?;
        // a pattern's axis is an object (version 8 section 3); every other of these keys is text
        for k in ["id", "plane", "sketch", "body", "line", "target", "axis", "neutral"] {
            if let Some(x) = map.get(k).filter(|_| !(op == "pattern" && k == "axis")) {
                text(x, &key(&path, k))?;
            }
        }
        match op {
            "sketch" => {
                for (j, p) in list(&map["points"], &format!("{path}/points"), 64)?
                    .iter()
                    .enumerate()
                {
                    let q = format!("{path}/points/{j}");
                    let p = object(p, &q, &["id", "xy"], &[])?;
                    text(&p["id"], &format!("{q}/id"))?;
                    vector(&p["xy"], &format!("{q}/xy"), 2)?;
                }
                let optional: &[&str] = if grammar == 5 { &["construction"] } else { &[] };
                let curves: &[(&str, &[&str])] = if grammar == 5 {
                    &[
                        ("lines", &["id", "start", "end"]),
                        ("arcs", &["id", "center", "start", "end"]),
                        ("circles", &["id", "center", "r"]),
                    ]
                } else {
                    &[("lines", &["id", "start", "end"])]
                };
                for (name, keys) in curves {
                    for (j, l) in list(&map[*name], &format!("{path}/{name}"), 64)?
                        .iter()
                        .enumerate()
                    {
                        let q = format!("{path}/{name}/{j}");
                        let l = object(l, &q, keys, optional)?;
                        for k in keys.iter().filter(|k| **k != "r") {
                            text(&l[*k], &format!("{q}/{k}"))?;
                        }
                        if *name == "circles" {
                            number(&l["r"], &format!("{q}/r"))?;
                        }
                        construction(l, &q)?;
                    }
                }
                for (j, r) in list(&map["constraints"], &format!("{path}/constraints"), 192)?
                    .iter()
                    .enumerate()
                {
                    let q = format!("{path}/constraints/{j}");
                    let kind = r.get("kind").and_then(Value::as_str).unwrap_or("");
                    let keys = rule_keys(kind, grammar).ok_or_else(|| {
                        Error::new(
                            "CAD_SCHEMA",
                            format!("{q}/kind"),
                            format!("Unknown CAD constraint {kind:?}."),
                        )
                    })?;
                    let r = object(r, &q, keys, &[])?;
                    for k in ["id", "point", "line", "curve", "from", "to", "axis"] {
                        if let Some(x) = r.get(k) {
                            text(x, &format!("{q}/{k}"))?;
                        }
                    }
                    for k in ["points", "lines", "curves"] {
                        if let Some(x) = r.get(k) {
                            pair(x, &format!("{q}/{k}"))?;
                        }
                    }
                    if kind == "coordinate" && !matches!(r["axis"].as_str(), Some("x" | "y")) {
                        return Err(schema(&format!("{q}/axis")));
                    }
                    if let Some(x) = r.get("value") {
                        number(x, &format!("{q}/value"))?;
                    }
                }
            }
            "extrude" | "revolve" => {
                if grammar == 5 {
                    if !OPERATIONS.contains(&map["operation"].as_str().unwrap_or("")) {
                        return Err(schema(&format!("{path}/operation")));
                    }
                    if !map["flip"].is_boolean() {
                        return Err(schema(&format!("{path}/flip")));
                    }
                }
                let k = if op == "extrude" { "depth" } else { "angle" };
                number(&map[k], &format!("{path}/{k}"))?;
            }
            "hole" => {
                number(&map["diameter"], &format!("{path}/diameter"))?;
                if map["depth"] != "through" {
                    number(&map["depth"], &format!("{path}/depth"))?;
                }
            }
            "boolean" => {
                if !BOOLEANS.contains(&map["operation"].as_str().unwrap_or("")) {
                    return Err(schema(&format!("{path}/operation")));
                }
                let tools = list(&map["tools"], &format!("{path}/tools"), 32)?;
                let mut unique = HashSet::new();
                for (k, x) in tools.iter().enumerate() {
                    unique.insert(text(x, &format!("{path}/tools/{k}"))?);
                }
                // At least one tool, none twice and not its own body (contract section 6).
                if tools.is_empty()
                    || unique.len() != tools.len()
                    || map["body"].as_str().is_some_and(|b| unique.contains(b))
                {
                    return Err(Error::new(
                        "CAD_SCHEMA",
                        format!("{path}/tools"),
                        "A boolean needs distinct tool bodies other than its own body.",
                    ));
                }
            }
            "set_dimension" => {
                number(&map["value"], &format!("{path}/value"))?;
            }
            "import" => {
                text(&map["file"], &format!("{path}/file"))?;
                if !safe_integer(&map["item"]).is_some_and(|n| n >= 1) {
                    return Err(Error::new(
                        "CAD_SCHEMA",
                        format!("{path}/item"),
                        "A STEP item is a positive entity number.",
                    ));
                }
                for (k, x) in list(&map["occurrence"], &format!("{path}/occurrence"), 64)?
                    .iter()
                    .enumerate()
                {
                    if safe_integer(x).is_none() {
                        return Err(schema(&format!("{path}/occurrence/{k}")));
                    }
                }
                // version 16 section 4.1: how the surfaces are read, the display name and appearance
                if map.get("surfaces").is_some_and(|s| s != "analytic") {
                    return Err(Error::new(
                        "CAD_SCHEMA",
                        format!("{path}/surfaces"),
                        "An import's surfaces are \"analytic\", or the key is left out.",
                    ));
                }
                // version 16 section 4.9: a solid that fails only the kernel's named strict tests
                if map.get("accept").is_some_and(|s| s != "kernel_check") {
                    return Err(Error::new(
                        "CAD_SCHEMA",
                        format!("{path}/accept"),
                        "An import's accept is \"kernel_check\", or the key is left out.",
                    ));
                }
                // version 16 section 4.2.3: the solid read at its occurrence, then moved back by its placement
                let occurrences = map["occurrence"].as_array().map_or(0, Vec::len);
                if map.get("unplaced").is_some_and(|u| *u != Value::Bool(true) || occurrences == 0) {
                    return Err(Error::new(
                        "CAD_SCHEMA",
                        format!("{path}/unplaced"),
                        "An import's unplaced is true, on an import with an occurrence, or the key is left out.",
                    ));
                }
                if map.get("name").is_some_and(|n| !material_name(n)) {
                    return Err(Error::new(
                        "CAD_SCHEMA",
                        format!("{path}/name"),
                        "An import name is 1 to 80 characters, not only spaces.",
                    ));
                }
                if let Some(a) = map.get("appearance") {
                    check_appearance(a, &format!("{path}/appearance"))?;
                }
            }
            "fillet" | "chamfer" => {
                let size = if op == "fillet" { "radius" } else { "distance" };
                number(&map[size], &format!("{path}/{size}"))?;
                let edges = list(&map["edges"], &format!("{path}/edges"), 64)?;
                if edges.is_empty() {
                    return Err(Error::new(
                        "CAD_SCHEMA",
                        format!("{path}/edges"),
                        "A fillet or chamfer names at least one edge.",
                    ));
                }
                let mut pairs = HashSet::new();
                for (j, e) in edges.iter().enumerate() {
                    let q = format!("{path}/edges/{j}");
                    let e = object(e, &q, &["id", "faces"], &[])?;
                    text(&e["id"], &format!("{q}/id"))?;
                    pair(&e["faces"], &format!("{q}/faces"))?;
                    let faces = e["faces"].as_array().unwrap();
                    for (k, f) in faces.iter().enumerate() {
                        reference(f, &format!("{q}/faces/{k}"))?;
                    }
                    if faces[0] == faces[1] {
                        return Err(Error::new(
                            "CAD_SCHEMA",
                            format!("{q}/faces"),
                            "An edge is named by two different faces.",
                        ));
                    }
                    let mut key = [faces[0].as_str().unwrap(), faces[1].as_str().unwrap()];
                    key.sort_unstable();
                    if !pairs.insert(key.join("\n")) {
                        return Err(Error::new(
                            "CAD_SCHEMA",
                            format!("{path}/edges"),
                            "An edge is named twice.",
                        ));
                    }
                }
            }
            "shell" => {
                number(&map["thickness"], &format!("{path}/thickness"))?;
                face_list(
                    &map["open"],
                    &format!("{path}/open"),
                    "A shell opens through at least one face, each named once.",
                )?;
            }
            "draft" => {
                number(&map["angle"], &format!("{path}/angle"))?;
                if !map["flip"].is_boolean() {
                    return Err(schema(&format!("{path}/flip")));
                }
                face_list(
                    &map["faces"],
                    &format!("{path}/faces"),
                    "A draft names at least one face, each once.",
                )?;
            }
            "sweep" | "loft" if !matches!(map["operation"].as_str(), Some(o) if OPERATIONS.contains(&o)) => {
                return Err(schema(&format!("{path}/operation")));
            }
            "sweep" => {
                // exactly {sketch} or {axis, pitch, turns, hand} (version 9 section 4)
                let q = format!("{path}/path");
                let p = &map["path"];
                if p.get("sketch").is_some() && p.is_object() {
                    let p = object(p, &q, &["sketch"], &[])?;
                    text(&p["sketch"], &format!("{q}/sketch"))?;
                } else {
                    let p = object(p, &q, &["axis", "pitch", "turns", "hand"], &[])?;
                    direction(&p["axis"], &format!("{q}/axis"))?;
                    number(&p["pitch"], &format!("{q}/pitch"))?;
                    number(&p["turns"], &format!("{q}/turns"))?;
                    if !matches!(p["hand"].as_str(), Some("right" | "left")) {
                        return Err(schema(&format!("{q}/hand")));
                    }
                }
            }
            "loft" => {
                let sections = list(&map["sections"], &format!("{path}/sections"), 16)?;
                let mut unique = HashSet::new();
                for (j, x) in sections.iter().enumerate() {
                    let q = format!("{path}/sections/{j}");
                    let x = object(x, &q, &["sketch"], &[])?;
                    unique.insert(text(&x["sketch"], &format!("{q}/sketch"))?);
                }
                if sections.len() < 2 || unique.len() != sections.len() {
                    return Err(Error::new(
                        "CAD_SCHEMA",
                        format!("{path}/sections"),
                        "A loft names 2 to 16 sections, each sketch once.",
                    ));
                }
            }
            "pattern" => {
                let features = list(&map["features"], &format!("{path}/features"), 64)?;
                for (k, x) in features.iter().enumerate() {
                    text(x, &format!("{path}/features/{k}"))?;
                }
                let mut unique = HashSet::new();
                if features.is_empty() || !features.iter().all(|f| unique.insert(f.as_str().unwrap())) {
                    return Err(Error::new(
                        "CAD_SCHEMA",
                        format!("{path}/features"),
                        "A pattern names at least one feature, each once.",
                    ));
                }
                match map["kind"].as_str() {
                    Some("linear") => {
                        direction(&map["direction"], &format!("{path}/direction"))?;
                        number(&map["spacing"], &format!("{path}/spacing"))?;
                    }
                    Some("circular") => {
                        direction(&map["axis"], &format!("{path}/axis"))?;
                        number(&map["angle"], &format!("{path}/angle"))?;
                    }
                    _ => {}
                }
                if map["kind"] != "mirror" {
                    number(&map["count"], &format!("{path}/count"))?;
                }
            }
            // version 16 sections 5 and 6: keys and types; ranges and references come later
            "repair" => {
                number(&map["gap_mm"], &format!("{path}/gap_mm"))?;
                for k in ["short_edge_mm", "sliver_mm"] {
                    if let Some(x) = map.get(k) {
                        number(x, &format!("{path}/{k}"))?;
                    }
                }
                if map.get("patch_holes").is_some_and(|x| !x.is_boolean()) {
                    return Err(schema(&format!("{path}/patch_holes")));
                }
            }
            "defeature" => {
                let mut sizes = 0;
                for k in DEFEATURE_SIZES {
                    if let Some(x) = map.get(k) {
                        number(x, &format!("{path}/{k}"))?;
                        sizes += 1;
                    }
                }
                if sizes == 0 {
                    return Err(Error::new(
                        "CAD_SCHEMA",
                        path,
                        "A defeature gives at least one of holes_mm, fillets_mm and chamfers_mm.",
                    ));
                }
                if let Some(keep) = map.get("keep") {
                    for (k, f) in list(keep, &format!("{path}/keep"), KEEP_LIMIT)?.iter().enumerate() {
                        reference(f, &format!("{path}/keep/{k}"))?;
                    }
                }
            }
            "enclosure" => {
                let shape = map["shape"].as_str().unwrap_or("");
                if !matches!(shape, "box" | "cylinder" | "sphere") {
                    return Err(schema(&format!("{path}/shape")));
                }
                let around = &map["around"];
                if *around != "all" {
                    let around = list(around, &format!("{path}/around"), AROUND_LIMIT)?;
                    let mut unique = HashSet::new();
                    for (k, x) in around.iter().enumerate() {
                        unique.insert(text(x, &format!("{path}/around/{k}"))?);
                    }
                    if unique.len() != around.len() {
                        return Err(Error::new(
                            "CAD_SCHEMA",
                            format!("{path}/around"),
                            "An enclosure names each body once.",
                        ));
                    }
                }
                check_margin(&map["margin"], shape, &format!("{path}/margin"))?;
                // version 16 section 6.1: only a cylinder has an axis; a box's or sphere's would have no effect
                if map.get("axis").is_some_and(|a| shape != "cylinder" || !matches!(a.as_str(), Some("x" | "y" | "z"))) {
                    return Err(schema(&format!("{path}/axis")));
                }
                if map.get("subtract").is_some_and(|x| !x.is_boolean()) {
                    return Err(schema(&format!("{path}/subtract")));
                }
            }
            "cavity" => {
                text(&map["from"], &format!("{path}/from"))?;
                if map.get("void").is_some_and(|x| safe_integer(x).is_none()) {
                    return Err(schema(&format!("{path}/void")));
                }
            }
            "offset_faces" | "delete_faces" => {
                if op == "offset_faces" {
                    number(&map["distance"], &format!("{path}/distance"))?;
                }
                let faces = list(&map["faces"], &format!("{path}/faces"), 128)?;
                let mut unique = HashSet::new();
                for (k, f) in faces.iter().enumerate() {
                    reference(f, &format!("{path}/faces/{k}"))?;
                }
                if faces.is_empty() || !faces.iter().all(|f| unique.insert(f.as_str().unwrap())) {
                    return Err(Error::new(
                        "CAD_SCHEMA",
                        format!("{path}/faces"),
                        "A face edit names at least one face, each once.",
                    ));
                }
            }
            _ => {
                let children = list(&map["children"], &format!("{path}/children"), 2)?;
                if children.len() != 2 {
                    return Err(schema(&format!("{path}/children")));
                }
                for (j, x) in children.iter().enumerate() {
                    text(x, &format!("{path}/children/{j}"))?;
                }
            }
        }
    }
    Ok(())
}

/// Whether a feature creates the body it names: every extrusion before version 5, an extrusion,
/// revolve, sweep or loft with operation new, and an import (versions 5, 7 and 9).
fn creates_body(c: &Value) -> bool {
    // version 16 section 6: an enclosure and a cavity are new bodies
    matches!(c["op"].as_str(), Some("import" | "enclosure" | "cavity"))
        || matches!(c["op"].as_str(), Some("extrude" | "revolve" | "sweep" | "loft"))
            && matches!(c.get("operation").and_then(Value::as_str), None | Some("new"))
}

// ---- paths and sections by topology (version 9 section 3) -----------------------------------------
/// The sketch's non-construction lines and arcs as edges between nodes: point IDs, with the points
/// of a `coincident` constraint as one node; and its non-construction circles.
struct CurveGraph<'a> {
    edges: Vec<(String, String)>,
    circles: Vec<&'a str>,
    node: HashMap<String, String>,
}
fn find(parent: &mut HashMap<String, String>, x: &str) -> String {
    let mut x = x.to_string();
    while parent.get(&x).is_some_and(|p| *p != x) {
        let p = parent[&x].clone();
        let gp = parent.get(&p).cloned().unwrap_or(p.clone());
        parent.insert(x.clone(), gp.clone());
        x = gp;
    }
    x
}
fn curve_graph(sketch: &Value) -> CurveGraph<'_> {
    let arr = |k: &str| sketch.get(k).and_then(Value::as_array).cloned().unwrap_or_default();
    let mut parent: HashMap<String, String> = HashMap::new();
    for p in sketch["points"].as_array().into_iter().flatten() {
        let id = p["id"].as_str().unwrap_or_default().to_string();
        parent.insert(id.clone(), id);
    }
    for r in sketch["constraints"].as_array().into_iter().flatten() {
        if r["kind"] == "coincident" {
            let a = find(&mut parent, r["points"][0].as_str().unwrap_or_default());
            let b = find(&mut parent, r["points"][1].as_str().unwrap_or_default());
            if a != b {
                parent.insert(a, b);
            }
        }
    }
    let solid = |x: &Value| x.get("construction") != Some(&Value::Bool(true));
    let mut edges = Vec::new();
    for x in arr("lines").iter().chain(arr("arcs").iter()).filter(|x| solid(x)) {
        let a = find(&mut parent, x["start"].as_str().unwrap_or_default());
        let b = find(&mut parent, x["end"].as_str().unwrap_or_default());
        edges.push((a, b));
    }
    let circles = sketch
        .get("circles")
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
        .filter(|x| solid(x))
        .map(|x| x["id"].as_str().unwrap_or_default())
        .collect();
    let node = parent
        .keys()
        .cloned()
        .collect::<Vec<_>>()
        .into_iter()
        .map(|k| (k.clone(), find(&mut parent, &k)))
        .collect();
    CurveGraph { edges, circles, node }
}
/// The connected pieces of a curve graph.
fn pieces(edges: &[(String, String)]) -> usize {
    let mut parent: HashMap<String, String> = HashMap::new();
    for (a, b) in edges {
        parent.entry(a.clone()).or_insert_with(|| a.clone());
        parent.entry(b.clone()).or_insert_with(|| b.clone());
        let (ra, rb) = (find(&mut parent, a), find(&mut parent, b));
        if ra != rb {
            parent.insert(ra, rb);
        }
    }
    let keys: Vec<String> = parent.keys().cloned().collect();
    keys.iter().map(|k| find(&mut parent, k)).collect::<HashSet<_>>().len()
}
/// Why a path sketch is not one open chain of lines and arcs, or None: in the order circle, empty,
/// branch, several, closed (version 9 section 3), with the params Studio's reader gives.
fn path_chain(sketch: &Value) -> Option<Value> {
    let g = curve_graph(sketch);
    if let Some(curve) = g.circles.first() {
        return Some(json!({"cause": "circle", "curve": curve}));
    }
    if g.edges.is_empty() {
        return Some(json!({"cause": "empty"}));
    }
    let mut degree: HashMap<&str, usize> = HashMap::new();
    for (a, b) in &g.edges {
        *degree.entry(a.as_str()).or_default() += 1;
        *degree.entry(b.as_str()).or_default() += 1;
    }
    for p in sketch["points"].as_array().into_iter().flatten() {
        let id = p["id"].as_str().unwrap_or_default();
        if g.node.get(id).is_some_and(|n| degree.get(n.as_str()).copied().unwrap_or(0) >= 3) {
            return Some(json!({"cause": "branch", "point": id}));
        }
    }
    if pieces(&g.edges) > 1 {
        return Some(json!({"cause": "several"}));
    }
    if !degree.values().any(|d| *d == 1) {
        return Some(json!({"cause": "closed"}));
    }
    None
}
/// The closed loops of a sketch by topology: independent cycles of its non-construction lines and
/// arcs (edges − nodes + pieces) and its non-construction circles (version 9 section 3).
fn closed_loops(sketch: &Value) -> usize {
    let g = curve_graph(sketch);
    let nodes: HashSet<&str> = g.edges.iter().flat_map(|(a, b)| [a.as_str(), b.as_str()]).collect();
    let pieces = if g.edges.is_empty() { 0 } else { pieces(&g.edges) };
    g.edges.len() + pieces - nodes.len() + g.circles.len()
}
/// A JSON number that is a safe integer >= 0, as JavaScript's Number.isSafeInteger reads it (3.0 is 3).
fn safe_integer(v: &Value) -> Option<u64> {
    let x = v.as_f64()?;
    (x >= 0. && x <= MAX_SAFE as f64 && x.fract() == 0.).then_some(x as u64)
}

/// Every entity ID with its JSON pointer, in document order.
fn entity_ids(doc: &Value) -> Vec<(String, String)> {
    let mut out = Vec::new();
    let s = |v: &Value| v.as_str().unwrap_or_default().to_string();
    for (i, f) in doc["files"].as_array().into_iter().flatten().enumerate() {
        out.push((s(&f["id"]), format!("/files/{i}/id")));
    }
    for (i, c) in doc["commands"].as_array().into_iter().flatten().enumerate() {
        let path = format!("/commands/{i}");
        match c["op"].as_str() {
            Some("sketch") => {
                out.push((s(&c["id"]), format!("{path}/id")));
                for k in ["points", "lines", "arcs", "circles", "constraints"] {
                    for (j, x) in c
                        .get(k)
                        .and_then(Value::as_array)
                        .into_iter()
                        .flatten()
                        .enumerate()
                    {
                        out.push((s(&x["id"]), format!("{path}/{k}/{j}/id")));
                    }
                }
            }
            Some("split_side") => {
                if c.get("id").is_some() {
                    out.push((s(&c["id"]), format!("{path}/id")));
                }
                for (j, x) in c["children"].as_array().into_iter().flatten().enumerate() {
                    out.push((s(x), format!("{path}/children/{j}")));
                }
            }
            Some("set_dimension") => {}
            _ => {
                out.push((s(&c["id"]), format!("{path}/id")));
                if creates_body(c) {
                    out.push((s(&c["body"]), format!("{path}/body")));
                }
                if matches!(c["op"].as_str(), Some("fillet" | "chamfer")) {
                    for (j, e) in c["edges"].as_array().into_iter().flatten().enumerate() {
                        out.push((s(&e["id"]), format!("{path}/edges/{j}/id")));
                    }
                }
            }
        }
    }
    for k in ["workplanes", "materials", "conditions", "studies"] {
        for (i, x) in doc
            .get(k)
            .and_then(Value::as_array)
            .into_iter()
            .flatten()
            .enumerate()
        {
            out.push((s(&x["id"]), format!("/{k}/{i}/id")));
        }
    }
    out
}

/// The integer suffix an ID raises next_id to. Suffixes beyond 2^53 - 1 cannot equal a generated name.
fn suffix(id: &str) -> u64 {
    let digits = id.len() - id.trim_end_matches(|c: char| c.is_ascii_digit()).len();
    id[id.len() - digits..]
        .parse::<u64>()
        .ok()
        .filter(|n| *n < MAX_SAFE)
        .unwrap_or(0)
}
/// Version 1-3 to version 4 (version 4 contract section 9), as workspace-cad-schema.mjs upgrades it.
fn upgrade_legacy(doc: &Value) -> Result<Value> {
    let version = doc["version"].as_u64().unwrap_or(0);
    let map = object(
        doc,
        "",
        &["format", "version", "name", "unit", "commands"],
        &["fixed_temperatures", "pending_temperatures"],
    )?;
    text(&map["name"], "/name")?;
    if !matches!(map["unit"].as_str(), Some("mm" | "m")) {
        return Err(Error::new(
            "CAD_UNIT",
            "/unit",
            "The CAD length unit must be mm, cm, m or in.",
        ));
    }
    check_commands(&map["commands"], 3)?;
    let empty = Value::Array(vec![]);
    let fixed = list(
        map.get("fixed_temperatures").unwrap_or(&empty),
        "/fixed_temperatures",
        130,
    )?;
    let pending = list(
        map.get("pending_temperatures").unwrap_or(&empty),
        "/pending_temperatures",
        130,
    )?;
    for (i, c) in fixed.iter().enumerate() {
        let q = format!("/fixed_temperatures/{i}");
        let c = object(c, &q, &["face", "kelvin"], &[])?;
        text(&c["face"], &format!("{q}/face"))?;
        number(&c["kelvin"], &format!("{q}/kelvin"))?;
    }
    for (i, c) in pending.iter().enumerate() {
        let q = format!("/pending_temperatures/{i}");
        let c = object(c, &q, &["face", "kelvin", "reason", "candidates"], &[])?;
        text(&c["face"], &format!("{q}/face"))?;
        number(&c["kelvin"], &format!("{q}/kelvin"))?;
        if !REASONS.contains(&text(&c["reason"], &format!("{q}/reason"))?) {
            return Err(schema(&format!("{q}/reason")));
        }
        for (j, x) in list(&c["candidates"], &format!("{q}/candidates"), 128)?
            .iter()
            .enumerate()
        {
            text(x, &format!("{q}/candidates/{j}"))?;
        }
    }
    if fixed.len() + pending.len() > 130 {
        return Err(schema("/fixed_temperatures"));
    }
    let commands = map["commands"].as_array().unwrap();
    let split = commands.iter().any(|c| c["op"] == "split_side");
    if !fixed.is_empty() && version < 2 {
        return Err(Error::new(
            "CAD_VERSION",
            "/version",
            "Invalid CAD boundary condition list for this document version.",
        ));
    }
    if (version == 3) != (split || !pending.is_empty()) {
        return Err(Error::new(
            "CAD_VERSION",
            "/version",
            "Unsupported CAD document version for face edits.",
        ));
    }
    let ids = entity_ids(doc);
    let mut taken: HashSet<String> = ids.iter().map(|(id, _)| id.clone()).collect();
    let mut next_id = 1 + ids.iter().map(|(id, _)| suffix(id)).max().unwrap_or(0);
    let mut claim = |prefix: &str| -> Result<String> {
        let mut n = next_id;
        while taken.contains(&format!("{prefix}{n}")) {
            n += 1;
        }
        if n >= MAX_SAFE {
            return Err(Error::new(
                "CAD_RANGE",
                "/next_id",
                "A CAD length or temperature is outside its bounds.",
            ));
        }
        next_id = n + 1;
        taken.insert(format!("{prefix}{n}"));
        Ok(format!("{prefix}{n}"))
    };
    let mut out = Vec::new();
    // (output command, constraint) of each length, for folding set_dimension
    let mut lengths: HashMap<String, (usize, usize)> = HashMap::new();
    for (i, c) in commands.iter().enumerate() {
        match c["op"].as_str() {
            Some("set_dimension") => {
                let target = c["target"].as_str().unwrap();
                let (k, j) = *lengths.get(target).ok_or_else(|| {
                    Error::new(
                        "CAD_ID_UNKNOWN",
                        format!("/commands/{i}/target"),
                        "A dimension edit names a length that does not exist.",
                    )
                })?;
                let out_command: &mut Value = &mut out[k];
                out_command["constraints"][j]["value"] = c["value"].clone();
            }
            Some("split_side") => out.push(json!({"op":"split_side","id":claim("split")?,
                "line":c["line"],"children":c["children"]})),
            _ => {
                if c["op"] == "sketch" {
                    for (j, r) in c["constraints"].as_array().unwrap().iter().enumerate() {
                        if r["kind"] == "length" {
                            lengths.insert(r["id"].as_str().unwrap().into(), (out.len(), j));
                        }
                    }
                }
                out.push(c.clone());
            }
        }
    }
    let mut conditions = Vec::new();
    for c in fixed {
        conditions.push(json!({"id":claim("bc")?,"kind":"fixed_temperature","kelvin":c["kelvin"],
            "faces":[c["face"]],"unresolved":[]}));
    }
    for c in pending {
        conditions.push(json!({"id":claim("bc")?,"kind":"fixed_temperature","kelvin":c["kelvin"],"faces":[],
            "unresolved":[{"face":c["face"],"reason":c["reason"],"candidates":c["candidates"]}]}));
    }
    Ok(json!({"format":map["format"],"version":4,"name":map["name"],"unit":map["unit"],
        "next_id":next_id,"workplanes":[],"commands":out,"conditions":conditions}))
}

fn id_ok(id: &str) -> bool {
    !id.is_empty()
        && id.len() <= 64
        && id
            .bytes()
            .all(|c| c.is_ascii_alphanumeric() || b"_-.".contains(&c))
}
fn reference(v: &Value, path: &str) -> Result<()> {
    match v.as_str() {
        Some(s) if !s.is_empty() && s.len() <= 300 => Ok(()),
        _ => Err(schema(path)),
    }
}
fn range(path: impl Into<String>, message: &str) -> Error {
    Error::new("CAD_RANGE", path, message)
}
fn length(value: f64, scale: f64, path: String) -> Result<()> {
    let mm = value * scale;
    if (1e-5..=1e6).contains(&mm) {
        Ok(())
    } else {
        Err(range(
            path,
            "Dimension must be between 0.00001 and 1000000 mm",
        ))
    }
}

/// A length of version 7 and 8 features: 10^-3 to 10^3 mm after conversion.
fn size(value: f64, scale: f64, path: String, message: &str) -> Result<()> {
    let mm = value * scale;
    if (1e-3..=1e3).contains(&mm) {
        Ok(())
    } else {
        Err(range(path, message))
    }
}
/// A fillet radius, a chamfer distance or the size of an offset (version 7 section 7).
fn blend(value: f64, scale: f64, path: String) -> Result<()> {
    size(
        value,
        scale,
        path,
        "A fillet, chamfer or offset size must be between 0.001 and 1000 mm.",
    )
}
/// The feature applications that the patterns of one document may make together (version 8 section 4).
const PATTERN_LIMIT: u64 = 256;

/// SHA-256 as lowercase hexadecimal, from the `sha2` crate of the pinned kernel build; the same as
/// workspace-cad-sha256.mjs.
pub fn sha256_hex(data: &[u8]) -> String {
    use sha2::{Digest, Sha256};
    Sha256::digest(data).iter().map(|b| format!("{b:02x}")).collect()
}
/// The largest document without its file texts, in bytes of compact JSON (version 7 section 10).
const DOCUMENT_LIMIT: usize = 131072;
/// A document without the `text` of its files, serialized compact as it is sent to the worker, is at
/// most DOCUMENT_LIMIT bytes (CAD_SIZE). Key order does not change the length; the server has the
/// last word, since number spellings can differ by a few bytes between writers.
fn check_document_size(doc: &Value) -> Result<()> {
    let mut textless = doc.clone();
    let bare = |holder: &mut Value| {
        if let Some(files) = holder.get_mut("files").and_then(Value::as_array_mut) {
            for f in files.iter_mut().filter_map(Value::as_object_mut) {
                f.remove("text");
            }
        }
    };
    bare(&mut textless);
    // an assembly's part definitions hold files of their own (version 13 section 1)
    for part in textless.get_mut("parts").and_then(Value::as_array_mut).into_iter().flatten() {
        bare(part);
    }
    if serde_json::to_string(&textless).map(|t| t.len()).unwrap_or(usize::MAX) > DOCUMENT_LIMIT {
        return Err(Error::new("CAD_SIZE", "", "The CAD document exceeds 128 KiB."));
    }
    Ok(())
}
/// Keys and types of the file entries (version 7 section 3).
fn check_file_keys(v: &Value) -> Result<()> {
    for (i, f) in list(v, "/files", 64)?.iter().enumerate() {
        let q = format!("/files/{i}");
        let f = object(f, &q, &["id", "name", "sha256", "bytes", "text"], &[])?;
        text(&f["id"], &format!("{q}/id"))?;
        if !matches!(f["name"].as_str(), Some(n) if (1..=255).contains(&n.chars().count())) {
            return Err(Error::new(
                "CAD_SCHEMA",
                format!("{q}/name"),
                "A file name is 1 to 255 characters.",
            ));
        }
        if !matches!(f["sha256"].as_str(), Some(h) if h.len() == 64 && h.bytes().all(|c| c.is_ascii_digit() || (b'a'..=b'f').contains(&c)))
        {
            return Err(schema(&format!("{q}/sha256")));
        }
        if safe_integer(&f["bytes"]).is_none() {
            return Err(schema(&format!("{q}/bytes")));
        }
        text(&f["text"], &format!("{q}/text"))?;
    }
    Ok(())
}
/// The text, size and hash of each file, then their total (version 7 section 3).
fn check_file_texts(files: &[Value]) -> Result<()> {
    let mut total = 0u64;
    for (i, f) in files.iter().enumerate() {
        let q = format!("/files/{i}");
        let text = f["text"].as_str().unwrap();
        if text
            .chars()
            .any(|c| c < '\u{20}' && !matches!(c, '\t' | '\n' | '\r'))
        {
            return Err(Error::new(
                "CAD_IMPORT",
                q,
                "A STEP file holds a control character or is not UTF-8.",
            )
            .with_params(json!({"reason": "encoding"})));
        }
        let bytes = text.len() as u64;
        if Some(bytes) != safe_integer(&f["bytes"]) {
            return Err(Error::new(
                "CAD_IMPORT",
                q,
                "The size of a STEP file does not match its text.",
            )
            .with_params(json!({"reason": "hash", "field": "bytes"})));
        }
        if f["sha256"].as_str() != Some(sha256_hex(text.as_bytes()).as_str()) {
            return Err(Error::new(
                "CAD_IMPORT",
                q,
                "The SHA-256 of a STEP file does not match its text.",
            )
            .with_params(json!({"reason": "hash", "field": "sha256"})));
        }
        total += bytes;
    }
    if total > FILE_LIMIT {
        return Err(Error::new(
            "CAD_IMPORT",
            "/files",
            format!("The STEP files hold {total} bytes, more than {FILE_LIMIT}."),
        )
        .with_params(json!({"reason": "size", "bytes": total, "limit": FILE_LIMIT})));
    }
    Ok(())
}

/// Version 4 to version 5 (contract section 12): each sketch gains empty arcs and circles, each
/// extrusion operation new and flip false. Nothing else changes.
fn upgrade_v4(doc: &Value) -> Value {
    let mut out = doc.clone();
    out["version"] = json!(5);
    for c in out["commands"].as_array_mut().into_iter().flatten() {
        match c["op"].as_str() {
            Some("sketch") => {
                c["arcs"] = json!([]);
                c["circles"] = json!([]);
            }
            Some("extrude") => {
                c["operation"] = json!("new");
                c["flip"] = json!(false);
            }
            _ => {}
        }
    }
    out
}

/// Version 5 to version 6 (version 6 section 11): `version` becomes 6 and `materials`, `bodies` and
/// `interfaces` are inserted as [] after `commands`. Nothing else changes.
fn upgrade_v5(doc: &Value) -> Value {
    let mut out = doc.clone();
    out["version"] = json!(6);
    for k in ["materials", "bodies", "interfaces"] {
        out[k] = json!([]);
    }
    out
}
/// Version 6 to version 7 (version 7 section 11): `version` becomes 7 and `files` is [] (written
/// after `next_id`). Nothing else changes.
fn upgrade_v6(doc: &Value) -> Value {
    let mut out = doc.clone();
    out["version"] = json!(7);
    out["files"] = json!([]);
    out
}
/// Version 8 to version 9 (version 9 section 9): `version` becomes 9. Nothing else changes.
fn upgrade_v8(doc: &Value) -> Value {
    let mut out = doc.clone();
    out["version"] = json!(9);
    out
}
/// Version 9 to version 10 (version 10 section 12): `version` becomes 10 and `studies` is [] (written
/// after `conditions`). Nothing else changes.
fn upgrade_v9(doc: &Value) -> Value {
    let mut out = doc.clone();
    out["version"] = json!(10);
    out["studies"] = json!([]);
    out
}
/// Version 10 to version 11 (version 11 section 12): `version` becomes 11. Nothing else changes.
fn upgrade_v10(doc: &Value) -> Value {
    let mut out = doc.clone();
    out["version"] = json!(11);
    out
}
/// Version 11 to version 12 (version 12 section 12): `version` becomes 12. Nothing else changes.
fn upgrade_v11(doc: &Value) -> Value {
    let mut out = doc.clone();
    out["version"] = json!(12);
    out
}
/// Version 12 to version 13 (version 13 section 12): `version` becomes 13; the document is a part
/// document. Nothing else changes.
fn upgrade_v12(doc: &Value) -> Value {
    let mut out = doc.clone();
    out["version"] = json!(13);
    out
}
/// Version 13 to version 14 (version 14 section 12): `version` becomes 14; a part document or an
/// assembly keeps its kind. Nothing else changes.
fn upgrade_v13(doc: &Value) -> Value {
    let mut out = doc.clone();
    out["version"] = json!(14);
    out
}
/// Version 14 to version 15 (version 15 section 12): `version` becomes 15; a part document or an
/// assembly keeps its kind. Nothing else changes.
fn upgrade_v14(doc: &Value) -> Value {
    let mut out = doc.clone();
    out["version"] = json!(15);
    out
}
/// Version 15 to version 16 (version 16 section 11): `version` becomes 16; a part document or an
/// assembly keeps its kind. Nothing else changes.
fn upgrade_v15(doc: &Value) -> Value {
    let mut out = doc.clone();
    out["version"] = json!(16);
    out
}

/// Version 16 to version 17 (version 17 section 1): `version` becomes 17; a part document or an
/// assembly keeps its kind. Nothing else changes.
fn upgrade_v16(doc: &Value) -> Value {
    let mut out = doc.clone();
    out["version"] = json!(17);
    out
}
/// Version 7 to version 8 (version 8 section 9): `version` becomes 8. Nothing else changes.
fn upgrade_v7(doc: &Value) -> Value {
    let mut out = doc.clone();
    out["version"] = json!(8);
    out
}
fn check_plane(w: &Value, path: &str, scale: f64, grammar: u64) -> Result<()> {
    if w.get("on_face").is_some() {
        if grammar == 4 {
            object(w, path, &["id", "on_face"], &[])?;
            text(&w["id"], &format!("{path}/id"))?;
            return Err(Error::new(
                "CAD_PLANE_UNSUPPORTED",
                format!("{path}/on_face"),
                "Sketching on a face is not supported in version 4.",
            ));
        }
        object(w, path, &["id", "on_face", "offset"], &[])?;
        text(&w["id"], &format!("{path}/id"))?;
        reference(&w["on_face"], &format!("{path}/on_face"))?;
        let offset = number(&w["offset"], &format!("{path}/offset"))?;
        if (offset * scale).abs() > 1e6 {
            return Err(range(
                format!("{path}/offset"),
                "A CAD length or temperature is outside its bounds.",
            ));
        }
        return Ok(());
    }
    object(w, path, &["id", "origin", "x_axis", "normal"], &[])?;
    text(&w["id"], &format!("{path}/id"))?;
    let origin = vector(&w["origin"], &format!("{path}/origin"), 3)?;
    let x = vector(&w["x_axis"], &format!("{path}/x_axis"), 3)?;
    let z = vector(&w["normal"], &format!("{path}/normal"), 3)?;
    if origin.iter().any(|c| (c * scale).abs() > 1e6) {
        return Err(range(
            format!("{path}/origin"),
            "A CAD length or temperature is outside its bounds.",
        ));
    }
    let norm = |v: &[f64]| v.iter().map(|c| c * c).sum::<f64>().sqrt();
    let (nx, nz) = (norm(&x), norm(&z));
    let dot = x.iter().zip(&z).map(|(a, b)| a * b).sum::<f64>() / (nx * nz);
    if !(nx > 0. && nz > 0. && nx.is_finite() && nz.is_finite() && dot.abs() <= 1e-9) {
        return Err(Error::new(
            "CAD_PLANE_INVALID",
            path,
            "A CAD workplane needs nonzero, perpendicular x and normal axes.",
        ));
    }
    Ok(())
}

/// The feature part of a face reference `<body>/<feature>/...`; "" if it has none.
pub fn reference_feature(reference: &str) -> &str {
    reference.split('/').nth(1).unwrap_or("")
}

const TOP4: [&str; 8] = [
    "format",
    "version",
    "name",
    "unit",
    "next_id",
    "workplanes",
    "commands",
    "conditions",
];
const TOP6: [&str; 11] = [
    "format",
    "version",
    "name",
    "unit",
    "next_id",
    "workplanes",
    "commands",
    "materials",
    "bodies",
    "interfaces",
    "conditions",
];
const TOP7: [&str; 12] = [
    "format",
    "version",
    "name",
    "unit",
    "next_id",
    "files",
    "workplanes",
    "commands",
    "materials",
    "bodies",
    "interfaces",
    "conditions",
];
/// Version 10 appends `studies` after `conditions` (version 10 section 1).
const TOP10: [&str; 13] = [
    "format",
    "version",
    "name",
    "unit",
    "next_id",
    "files",
    "workplanes",
    "commands",
    "materials",
    "bodies",
    "interfaces",
    "conditions",
    "studies",
];
/// The optional material properties of version 10 (section 4), in the order writers use.
const MATERIAL_PROPERTIES: [&str; 3] = ["density", "specific_heat", "electrical_conductivity"];
/// The elastic material properties of version 11 (section 4), after those of version 10.
const ELASTIC_PROPERTIES: [&str; 3] = ["young_modulus", "poisson_ratio", "thermal_expansion"];
/// The version of the material property `yield_strength` (version 17 section 17.6).
const YIELD_SINCE: u64 = 17;
/// The optional material properties of a grammar, in the order writers use.
fn properties_of(grammar: u64) -> Vec<&'static str> {
    let mut out = Vec::new();
    if grammar >= 10 {
        out.extend_from_slice(&MATERIAL_PROPERTIES);
    }
    if grammar >= 11 {
        out.extend_from_slice(&ELASTIC_PROPERTIES);
    }
    if grammar >= YIELD_SINCE {
        out.push("yield_strength");
    }
    out
}
/// The CAD_RANGE messages of the version 10, 11 and 17 properties.
const PROPERTY_RANGES: [(&str, &str); 7] = [
    ("density", "A density must be above 0 and at most 100000 kg/m³."),
    ("specific_heat", "A specific heat must be above 0 and at most 100000 J/(kg·K)."),
    ("electrical_conductivity", "An electrical conductivity must be above 0 and at most 10^9 S/m."),
    ("young_modulus", "Young's modulus must be above 0 and at most 10^13 Pa."),
    ("poisson_ratio", "Poisson's ratio must be at least 0 and below 0.5."),
    ("thermal_expansion", "A thermal expansion coefficient must be between -10^-4 and 10^-3 1/K."),
    ("yield_strength", "A yield strength must be above 0 and at most 10^10 Pa."),
];
/// The properties that take a temperature table from version 14 on (version 14 section 4).
const TABLE_PROPERTIES: [&str; 3] = ["electrical_conductivity", "young_modulus", "thermal_expansion"];
/// The study kinds that take `coupling` from version 14 on, with its keys in the writers' order (section 5).
fn coupling_keys(kind: &str) -> Option<&'static [&'static str]> {
    match kind {
        "joule" => Some(&["tolerance_k", "iterations", "relaxation"]),
        "thermo_structural" => Some(&["thermoelastic", "tolerance_k", "iterations", "relaxation"]),
        _ => None,
    }
}
thread_local! {
    /// The key order, as written, of the objects whose order version 14 fixes (a material's temperature
    /// table, a study's `coupling`), by JSON pointer, for the document being read: serde_json's maps do
    /// not keep it. Empty when no document is being read (a check of a built value).
    static KEY_ORDERS: RefCell<HashMap<String, Vec<String>>> = RefCell::new(HashMap::new());
}
/// Whether the key order of the object at `path` is part of the grammar: a study's, for its
/// `element_order` (version 16 section 15.1), and those below.
fn ordered_path(path: &str) -> bool {
    let p: Vec<&str> = path.split('/').collect();
    if p.len() == 3 && p[1] == "studies" && p[2].parse::<usize>().is_ok() {
        return true;
    }
    p.len() == 4
        && p[2].parse::<usize>().is_ok()
        && ((p[1] == "materials" && TABLE_PROPERTIES.contains(&p[3]))
            || (p[1] == "studies" && (p[3] == "coupling" || ["mesh", "electric_mesh", "heat_mesh"].contains(&p[3]))))
}
/// A pass over the raw document that records the key order of the objects of `ordered_path`.
struct Orders<'a> {
    path: String,
    out: &'a mut HashMap<String, Vec<String>>,
}
impl<'de> serde::de::DeserializeSeed<'de> for Orders<'_> {
    type Value = ();
    fn deserialize<D: serde::Deserializer<'de>>(self, d: D) -> std::result::Result<(), D::Error> {
        d.deserialize_any(self)
    }
}
impl<'de> serde::de::Visitor<'de> for Orders<'_> {
    type Value = ();
    fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str("a JSON value")
    }
    fn visit_bool<E>(self, _: bool) -> std::result::Result<(), E> {
        Ok(())
    }
    fn visit_i64<E>(self, _: i64) -> std::result::Result<(), E> {
        Ok(())
    }
    fn visit_u64<E>(self, _: u64) -> std::result::Result<(), E> {
        Ok(())
    }
    fn visit_f64<E>(self, _: f64) -> std::result::Result<(), E> {
        Ok(())
    }
    fn visit_str<E>(self, _: &str) -> std::result::Result<(), E> {
        Ok(())
    }
    fn visit_unit<E>(self) -> std::result::Result<(), E> {
        Ok(())
    }
    fn visit_seq<A: serde::de::SeqAccess<'de>>(self, mut seq: A) -> std::result::Result<(), A::Error> {
        let Orders { path, out } = self;
        let mut i = 0;
        while seq.next_element_seed(Orders { path: format!("{path}/{i}"), out: &mut *out })?.is_some() {
            i += 1;
        }
        Ok(())
    }
    fn visit_map<A: serde::de::MapAccess<'de>>(self, mut map: A) -> std::result::Result<(), A::Error> {
        let Orders { path, out } = self;
        let mut keys = Vec::new();
        while let Some(k) = map.next_key::<String>()? {
            map.next_value_seed(Orders { path: format!("{path}/{k}"), out: &mut *out })?;
            keys.push(k);
        }
        if ordered_path(&path) {
            out.insert(path, keys);
        }
        Ok(())
    }
}
/// The key order of the object at `path` as written in the document being read, when known.
fn written_order(path: &str) -> Option<Vec<String>> {
    KEY_ORDERS.with(|k| k.borrow().get(path).cloned())
}
/// The shape and types of a temperature table at `path` (version 14 section 4, faults 1 and 2).
fn check_table_shape(v: &Value, path: &str) -> Result<()> {
    let fault = || {
        Error::new(
            "CAD_SCHEMA",
            path,
            "A temperature table is {\"kelvin\": [...], \"values\": [...]} with 2 to 64 temperatures and as many values.",
        )
    };
    let map = v.as_object().ok_or_else(fault)?;
    let in_order = written_order(path).is_none_or(|k| k == ["kelvin", "values"]);
    let (Some(kelvin), Some(values)) = (map.get("kelvin").and_then(Value::as_array), map.get("values").and_then(Value::as_array))
    else {
        return Err(fault());
    };
    if map.len() != 2 || !in_order || !(2..=64).contains(&kelvin.len()) || values.len() != kelvin.len() {
        return Err(fault());
    }
    for (k, x) in kelvin.iter().enumerate() {
        number(x, &format!("{path}/kelvin/{k}"))?;
    }
    for (k, x) in values.iter().enumerate() {
        number(x, &format!("{path}/values/{k}"))?;
    }
    Ok(())
}
/// The ranges of a temperature table of property `key` (version 14 section 4, faults 3 to 5).
fn check_table_ranges(v: &Value, path: &str, key: &str, message: &str) -> Result<()> {
    let kelvin: Vec<f64> = v["kelvin"].as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect();
    for (k, t) in kelvin.iter().enumerate() {
        if !(1.0..=5000.0).contains(t) {
            return Err(range(format!("{path}/kelvin/{k}"), "A table temperature lies between 1 and 5000 K."));
        }
    }
    for k in 1..kelvin.len() {
        if kelvin[k] <= kelvin[k - 1] {
            return Err(Error::new(
                "CAD_SCHEMA",
                format!("{path}/kelvin/{k}"),
                "The temperatures of a table increase, each different.",
            ));
        }
    }
    for (k, x) in v["values"].as_array().unwrap().iter().enumerate() {
        if !in_bounds(key, x.as_f64().unwrap()) {
            return Err(range(format!("{path}/values/{k}"), message));
        }
    }
    Ok(())
}
/// A study's `coupling` at `path` (version 14 section 5): an object whose keys the kind takes, in the
/// writers' order (CAD_SCHEMA at the coupling); then each value's type, then its range, the first key
/// in that order.
fn check_coupling(c: &Value, path: &str, allowed: &[&str]) -> Result<()> {
    let map = c.as_object().ok_or_else(|| Error::new("CAD_SCHEMA", path, "A coupling is an object."))?;
    let keys: Vec<String> = match written_order(path) {
        Some(k) => k,
        None => allowed.iter().filter(|k| map.contains_key(**k)).map(|k| k.to_string()).collect(),
    };
    let at = |k: &str| allowed.iter().position(|a| *a == k);
    let known = keys.iter().all(|k| at(k).is_some()) && map.keys().all(|k| at(k).is_some());
    if !known || keys.windows(2).any(|w| at(&w[1]) < at(&w[0])) {
        return Err(Error::new(
            "CAD_SCHEMA",
            path,
            format!("A coupling takes {}, in this order.", allowed.join(", ")),
        ));
    }
    let safe = |x: f64| x.fract() == 0. && x.abs() <= MAX_SAFE as f64;
    for k in &keys {
        let v = &map[k];
        let typed = match k.as_str() {
            "thermoelastic" => v.is_boolean(),
            "iterations" => v.as_f64().is_some_and(safe),
            _ => v.as_f64().is_some(),
        };
        if !typed {
            return Err(Error::new("CAD_SCHEMA", format!("{path}/{k}"), format!("The coupling's {k} has the wrong type.")));
        }
    }
    for k in &keys {
        let x = map[k].as_f64().unwrap_or(0.);
        let (ok, words) = match k.as_str() {
            "tolerance_k" => ((1e-12..=1.0).contains(&x), "A coupling tolerance lies between 10^-12 and 1 K."),
            "iterations" => ((1.0..=200.0).contains(&x), "A coupling takes 1 to 200 iterations."),
            "relaxation" => (x > 0. && x <= 1., "A relaxation lies above 0 and at most 1."),
            _ => (true, ""),
        };
        if !ok {
            return Err(range(format!("{path}/{k}"), words));
        }
    }
    Ok(())
}
/// The mesh settings a study kind takes from version 15 on, in the writers' order (version 15 section 5):
/// `mesh` on every kind but a sweep, a `joule` study's `electric_mesh` and a `thermo_structural` study's
/// `heat_mesh` (only without `heat`).
fn study_mesh_keys(kind: &str) -> &'static [&'static str] {
    match kind {
        "joule" => &["mesh", "electric_mesh"],
        "thermo_structural" => &["mesh", "heat_mesh"],
        "sweep" => &[],
        _ => &["mesh"],
    }
}
/// The study kinds that take `element_order` from version 16 on (version 16 section 15.1).
const ELEMENT_ORDER_KINDS: [&str; 2] = ["structural", "thermo_structural"];
/// The first document version whose studies take `element_order` (version 16 section 15.1). It is one
/// constant so that moving the key to a later version, should version 16 be released without it, is one
/// change (version 16 section 11).
const ELEMENT_ORDER_SINCE: u64 = 16;
/// The first document version that knows the study kind `modes`, the natural frequencies of a part or assembly
/// (version 17 section 2). One constant, so that moving the kind to a later version is one change.
const MODES_SINCE: u64 = 17;
/// The first document version that knows the study kind `buckling`, linear buckling (version 17 section 17.2). One
/// constant, so that moving the kind to a later version is one change.
const BUCKLING_SINCE: u64 = 17;
/// The first document version whose interfaces take the state `contact`, frictionless contact (version 17 section
/// 11). One constant, so that moving the state to a later version is one change.
const CONTACT_SINCE: u64 = 17;
/// The fewest and most frequencies a `modes` study finds (version 17 section 2).
const MODES_COUNT: [f64; 2] = [1., 40.];
/// The first document version whose structural and thermo_structural studies take `element_shape`, and the
/// one value it takes (version 16 section 17.1). One constant, so that moving the key to version 17,
/// should version 16 be released first, is one change.
const ELEMENT_SHAPE_SINCE: u64 = 16;
const ELEMENT_SHAPES: [&str; 1] = ["curved"];
/// The first document version whose structural and thermo_structural studies take `bodies` (version 16
/// section 18.1). One constant, so that moving the key to version 17, should version 16 be released first, is
/// one change.
const STUDY_BODIES_SINCE: u64 = 16;
/// The first document version whose structural and thermo_structural studies take `acceleration_m_s2`
/// (version 16 section 19.1). One constant, so that moving the key to version 17, should version 16 be
/// released first, is one change.
const ACCELERATION_SINCE: u64 = 16;
/// The keys that follow a study's `bodies`: its mesh settings, then its coupling (version 16 section 18.1).
const AFTER_STUDY_BODIES: [&str; 4] = ["mesh", "electric_mesh", "heat_mesh", "coupling"];
/// The keys that follow a study's `element_order`: its mesh settings, then its coupling (version 15 section 5,
/// version 16 section 15.1). Its `element_shape` and `bodies` come between and are checked on their own.
const AFTER_ELEMENT_ORDER: [&str; 4] = AFTER_STUDY_BODIES;
/// A structural or thermo_structural study's `bodies` (version 16 section 18.1), all CAD_SCHEMA: after the
/// study's other keys, its `element_order` and `element_shape`, and before its mesh settings and coupling (at
/// `q/bodies`, when the document being read gives its key order); a list of one or more (at `q/bodies`); each
/// entry a string named once (at `q/bodies/<j>`). Whether each names a body of the model is checked with the
/// bodies ([`check_study_body_names`]).
fn check_study_bodies(map: &Map<String, Value>, q: &str) -> Result<()> {
    let path = format!("{q}/bodies");
    if let Some(keys) = written_order(q) {
        let at = keys.iter().position(|k| k == "bodies").unwrap_or(0);
        let after = |k: &String| AFTER_STUDY_BODIES.contains(&k.as_str());
        let later = |k: &String| after(k) || k == "acceleration_m_s2";
        if keys[..at].iter().any(later) || !keys[at + 1..].iter().all(later) {
            return Err(Error::new(
                "CAD_SCHEMA",
                path,
                "A study's bodies follow its other keys and its element order and shape, and come before its acceleration, mesh settings and coupling.",
            ));
        }
    }
    let Some(list) = map["bodies"].as_array().filter(|l| !l.is_empty()) else {
        return Err(Error::new("CAD_SCHEMA", path, "A study's bodies are a list of one or more bodies, or the key is left out."));
    };
    for (j, b) in list.iter().enumerate() {
        let Some(b) = b.as_str() else {
            return Err(Error::new("CAD_SCHEMA", format!("{path}/{j}"), "A study's bodies are body IDs."));
        };
        if list[..j].iter().any(|x| x.as_str() == Some(b)) {
            return Err(Error::new("CAD_SCHEMA", format!("{path}/{j}"), format!("A study names the body {b} twice.")));
        }
    }
    Ok(())
}
/// A structural or thermo_structural study's `acceleration_m_s2` (version 16 section 19.1), all CAD_SCHEMA at
/// `q/acceleration_m_s2`: after the study's other keys, its element order and shape and its `bodies`, and
/// before its mesh settings and coupling (when the document being read gives its key order); a list of three
/// numbers (JSON numbers are finite; a boolean is not a number). The zero vector is accepted, and solves as
/// without the key.
fn check_acceleration(map: &Map<String, Value>, q: &str) -> Result<()> {
    let path = format!("{q}/acceleration_m_s2");
    if let Some(keys) = written_order(q) {
        let at = keys.iter().position(|k| k == "acceleration_m_s2").unwrap_or(0);
        let after = |k: &String| AFTER_STUDY_BODIES.contains(&k.as_str());
        if keys[..at].iter().any(after) || !keys[at + 1..].iter().all(after) {
            return Err(Error::new(
                "CAD_SCHEMA",
                path,
                "A study's acceleration follows its other keys, its element order and shape and its bodies, and comes before its mesh settings and coupling.",
            ));
        }
    }
    let three = map["acceleration_m_s2"].as_array().filter(|l| l.len() == 3 && l.iter().all(Value::is_number));
    if three.is_none() {
        return Err(Error::new(
            "CAD_SCHEMA",
            path,
            "A study's acceleration is a list of three numbers in m/s², or the key is left out.",
        ));
    }
    Ok(())
}
/// Each entry of every study's `bodies` names a body of the model, `live` the model's bodies (version 16
/// section 18.1; in an assembly, `<instance>:<body>`), else CAD_SCHEMA at `/studies/<i>/bodies/<j>`.
fn check_study_body_names(studies: &[Value], live: &HashSet<String>) -> Result<()> {
    for (i, x) in studies.iter().enumerate() {
        for (j, b) in x.get("bodies").and_then(Value::as_array).into_iter().flatten().enumerate() {
            let b = b.as_str().unwrap_or_default();
            if !live.contains(b) {
                return Err(Error::new(
                    "CAD_SCHEMA",
                    format!("/studies/{i}/bodies/{j}"),
                    format!("The study names {b:?}, which is no body of the model."),
                ));
            }
        }
    }
    Ok(())
}
/// A `modes` or `buckling` study's `count` at `q/count` (version 17 sections 2 and 17.2): right after the study's
/// `id`, `name` and `kind` and before its other keys (CAD_SCHEMA, when the document being read gives its key order),
/// a whole number (CAD_SCHEMA, as `element_order` is judged), 1 to 40 (CAD_RANGE). Its presence is checked with the
/// study's keys.
fn check_count(map: &Map<String, Value>, q: &str, kind: &str) -> Result<()> {
    let path = format!("{q}/count");
    let (tail_keys, order, whole, span): (&[&str], &str, &str, &str) = if kind == "buckling" {
        (
            &["element_order", "bodies", "acceleration_m_s2", "mesh"],
            "A buckling study's count follows its id, name and kind, and comes before its element order, bodies, acceleration and mesh.",
            "A buckling study's count is a whole number.",
            "A buckling study finds 1 to 40 load factors.",
        )
    } else {
        (
            &["element_order", "bodies", "mesh"],
            "A modes study's count follows its id, name and kind, and comes before its element order, bodies and mesh.",
            "A modes study's count is a whole number.",
            "A modes study finds 1 to 40 frequencies.",
        )
    };
    if let Some(keys) = written_order(q) {
        let at = keys.iter().position(|k| k == "count").unwrap_or(0);
        let head = keys[..at].iter().all(|k| ["id", "name", "kind"].contains(&k.as_str()));
        let tail = keys[at + 1..].iter().all(|k| tail_keys.contains(&k.as_str()));
        if !head || !tail {
            return Err(Error::new("CAD_SCHEMA", path, order));
        }
    }
    let safe = |x: f64| x.fract() == 0. && x.abs() <= MAX_SAFE as f64;
    let Some(x) = map["count"].as_f64().filter(|x| safe(*x)) else {
        return Err(Error::new("CAD_SCHEMA", path, whole));
    };
    let [least, most] = MODES_COUNT;
    if x < least || x > most {
        return Err(range(path, span));
    }
    Ok(())
}
/// A structural or thermo_structural study's `element_order` at `q/element_order` (version 16 section
/// 15.1): after the study's other keys and before its mesh settings and coupling, a whole number
/// (CAD_SCHEMA), 1 or 2 (CAD_RANGE). A whole number is judged as a coupling's iterations are. The key
/// order is checked when the document being read gives it.
fn check_element_order(map: &Map<String, Value>, q: &str) -> Result<()> {
    let path = format!("{q}/element_order");
    if let Some(keys) = written_order(q) {
        let keys: Vec<&String> =
            keys.iter().filter(|k| *k != "element_shape" && *k != "bodies" && *k != "acceleration_m_s2").collect();
        let at = keys.iter().position(|k| *k == "element_order").unwrap_or(0);
        let after = |k: &&String| AFTER_ELEMENT_ORDER.contains(&k.as_str());
        if keys[..at].iter().any(after) || !keys[at + 1..].iter().all(after) {
            return Err(Error::new(
                "CAD_SCHEMA",
                path,
                "A study's element_order follows its other keys and comes before its mesh settings and coupling.",
            ));
        }
    }
    let safe = |x: f64| x.fract() == 0. && x.abs() <= MAX_SAFE as f64;
    let Some(x) = map["element_order"].as_f64().filter(|x| safe(*x)) else {
        return Err(Error::new("CAD_SCHEMA", path, "A study's element_order is a whole number."));
    };
    if x != 1. && x != 2. {
        return Err(range(path, "A study's element_order is 1 or 2."));
    }
    Ok(())
}
/// A structural or thermo_structural study's `element_shape` at `q/element_shape` (version 16 section
/// 17.1), all CAD_SCHEMA: right after an `element_order` of 2, and "curved". Its `element_order` is
/// checked first. The key order is checked when the document being read gives it.
fn check_element_shape(map: &Map<String, Value>, q: &str) -> Result<()> {
    let path = format!("{q}/element_shape");
    let second = map.get("element_order").and_then(Value::as_f64) == Some(2.);
    let next = written_order(q).is_none_or(|keys| {
        let at = keys.iter().position(|k| k == "element_order");
        at.and_then(|at| keys.get(at + 1)).is_some_and(|k| k == "element_shape")
    });
    if !second || !next {
        return Err(Error::new("CAD_SCHEMA", path, "A study's element_shape comes right after an element_order of 2."));
    }
    if !map["element_shape"].as_str().is_some_and(|v| ELEMENT_SHAPES.contains(&v)) {
        return Err(Error::new("CAD_SCHEMA", path, "A study's element_shape is \"curved\", or the key is left out."));
    }
    Ok(())
}
/// The keys of a study's mesh settings, in the writers' order (version 15 section 5).
const MESH_SETTING_KEYS: [&str; 2] = ["h_mm", "curve_tolerance_mm"];
/// A study's mesh settings at `path` (version 15 section 5): an object of `h_mm` and
/// `curve_tolerance_mm`, either optional, in this order (CAD_SCHEMA at the object); then each value a
/// finite number (CAD_SCHEMA at the value); then the run request's range for the same setting (CAD_RANGE
/// at the value): a target size above 0, a curve tolerance above 0 and, beside a size, at most it.
fn check_mesh_settings(m: &Value, path: &str) -> Result<()> {
    let map = m.as_object().ok_or_else(|| Error::new("CAD_SCHEMA", path, "Mesh settings are an object."))?;
    let keys: Vec<String> = match written_order(path) {
        Some(k) => k,
        None => MESH_SETTING_KEYS.iter().filter(|k| map.contains_key(**k)).map(|k| k.to_string()).collect(),
    };
    let at = |k: &str| MESH_SETTING_KEYS.iter().position(|a| *a == k);
    let known = keys.iter().all(|k| at(k).is_some()) && map.keys().all(|k| at(k).is_some());
    if !known || keys.windows(2).any(|w| at(&w[1]) < at(&w[0])) {
        return Err(Error::new(
            "CAD_SCHEMA",
            path,
            format!("Mesh settings take {}, in this order.", MESH_SETTING_KEYS.join(", ")),
        ));
    }
    for k in &keys {
        number(&map[k], &format!("{path}/{k}"))?;
    }
    let h = map.get("h_mm").and_then(Value::as_f64);
    if h.is_some_and(|h| !(h > 0.)) {
        return Err(range(format!("{path}/h_mm"), "Provide a positive target size in mm."));
    }
    if let Some(t) = map.get("curve_tolerance_mm").and_then(Value::as_f64) {
        if !(t > 0. && h.is_none_or(|h| t <= h)) {
            return Err(range(
                format!("{path}/curve_tolerance_mm"),
                "Provide a curve tolerance in mm that is positive and at most the target size.",
            ));
        }
    }
    Ok(())
}
/// The electric condition kinds (version 10 section 6).
const ELECTRIC_KINDS: [&str; 1] = ["potential"];
/// The structural condition kinds (version 11 section 6): supports, then loads.
const STRUCTURAL_KINDS: [&str; 5] = ["fixed", "displacement", "symmetry", "pressure", "force"];
/// The study kinds a thermo-structural study's `heat` may name (version 11 section 5).
const HEAT_SOURCES: [&str; 2] = ["transient_heat", "joule"];
/// The first grammar that knows a condition kind.
fn condition_since(kind: &str) -> u64 {
    if STRUCTURAL_KINDS.contains(&kind) {
        11
    } else if ELECTRIC_KINDS.contains(&kind) {
        10
    } else {
        6
    }
}
/// The optional value fields of a condition kind: a displacement prescribes one to three components.
fn condition_optional(kind: &str) -> &'static [&'static str] {
    if kind == "displacement" {
        &["dx", "dy", "dz"]
    } else {
        &[]
    }
}
/// The value fields a condition holds, in the writers' order.
fn condition_values<'a>(c: &'a Value, kind: &str) -> Vec<&'static str> {
    let mut out = condition_fields(kind).unwrap_or(&[]).to_vec();
    out.extend(condition_optional(kind).iter().filter(|k| c.get(**k).is_some()));
    out
}
/// The most studies of a document and the most steps of a study's grid (version 10 sections 3 and 5).
const STUDY_LIMIT: usize = 16;
const STEP_LIMIT: f64 = 10000.;
/// The most times a study's grid saves: t_0, every `save_every`-th step and t_end (version 10 section 5).
const SAVED_LIMIT: f64 = 201.;
/// The keys of each study kind (version 10 section 5, version 11 section 5) in `grammar`; a `joule`
/// study takes `initial_kelvin` and `time` together or not at all.
fn study_keys(kind: &str, grammar: u64) -> Option<&'static [&'static str]> {
    Some(match kind {
        "transient_heat" => &["id", "name", "kind", "initial_kelvin", "time"],
        "electric" | "joule" => &["id", "name", "kind"],
        "structural" if grammar >= 11 => &["id", "name", "kind"],
        "thermo_structural" if grammar >= 11 => &["id", "name", "kind", "reference_kelvin"],
        "sweep" if grammar >= 12 => &["id", "name", "kind", "parameter", "values"],
        "modes" if grammar >= MODES_SINCE => &["id", "name", "kind", "count"],
        "buckling" if grammar >= BUCKLING_SINCE => &["id", "name", "kind", "count"],
        _ => return None,
    })
}
/// The optional keys of a study kind.
fn study_optional(kind: &str) -> &'static [&'static str] {
    match kind {
        "joule" => &["initial_kelvin", "time"],
        "thermo_structural" => &["heat"],
        "sweep" => &["study"],
        _ => &[],
    }
}
/// Keys and types of a study: its kind first, then its keys, then their types.
fn check_study(x: &Value, q: &str, grammar: u64, assembly: bool) -> Result<()> {
    if !x.is_object() {
        return Err(schema(q));
    }
    let kind = x["kind"].as_str().unwrap_or("");
    let keys = study_keys(kind, grammar).ok_or_else(|| {
        Error::new(
            "CAD_SCHEMA",
            format!("{q}/kind"),
            format!("Unknown CAD study {:?}.", x["kind"]),
        )
    })?;
    let allowed = if grammar >= 14 { coupling_keys(kind) } else { None };
    let meshes: &[&str] = if grammar >= 15 { study_mesh_keys(kind) } else { &[] };
    // a modes study takes `element_order` and `bodies` like the kinds of version 16, not `element_shape` or
    // `acceleration_m_s2` (version 17 section 2)
    let modes = kind == "modes" && grammar >= MODES_SINCE;
    // a buckling study takes `element_order`, `bodies` and `acceleration_m_s2`, not `element_shape`, `heat`,
    // `coupling` or `reference_kelvin` (version 17 section 17.2)
    let buckling = kind == "buckling" && grammar >= BUCKLING_SINCE;
    let ordered = grammar >= ELEMENT_ORDER_SINCE && ELEMENT_ORDER_KINDS.contains(&kind) || modes || buckling;
    let mut optional = study_optional(kind).to_vec();
    if ordered {
        optional.push("element_order");
    }
    if ordered && grammar >= ELEMENT_SHAPE_SINCE && ELEMENT_ORDER_KINDS.contains(&kind) {
        optional.push("element_shape");
    }
    if grammar >= STUDY_BODIES_SINCE && ELEMENT_ORDER_KINDS.contains(&kind) || modes || buckling {
        optional.push("bodies");
    }
    if grammar >= ACCELERATION_SINCE && ELEMENT_ORDER_KINDS.contains(&kind) || buckling {
        optional.push("acceleration_m_s2");
    }
    optional.extend_from_slice(meshes);
    if allowed.is_some() {
        optional.push("coupling");
    }
    let map = object(x, q, keys, &optional)?;
    text(&map["id"], &format!("{q}/id"))?;
    if modes || buckling {
        check_count(map, q, kind)?;
    }
    if map.contains_key("element_order") {
        check_element_order(map, q)?;
    }
    if map.contains_key("element_shape") {
        check_element_shape(map, q)?;
    }
    // the acceleration before the bodies, as Studio's reader: a key written before `bodies` is named at its own path
    if map.contains_key("acceleration_m_s2") {
        check_acceleration(map, q)?;
    }
    if map.contains_key("bodies") {
        check_study_bodies(map, q)?;
    }
    for k in meshes {
        if let Some(m) = map.get(*k) {
            if *k == "heat_mesh" && map.contains_key("heat") {
                return Err(Error::new(
                    "CAD_SCHEMA",
                    format!("{q}/heat_mesh"),
                    "A thermo-structural study with a heat study meshes its heat with that study's mesh.",
                ));
            }
            check_mesh_settings(m, &format!("{q}/{k}"))?;
        }
    }
    if let (Some(c), Some(allowed)) = (map.get("coupling"), allowed) {
        check_coupling(c, &format!("{q}/coupling"), allowed)?;
    }
    if !material_name(&map["name"]) {
        return Err(Error::new(
            "CAD_SCHEMA",
            format!("{q}/name"),
            "A study name is 1 to 80 characters, not only spaces.",
        ));
    }
    if kind == "joule" && map.contains_key("initial_kelvin") != map.contains_key("time") {
        return Err(Error::new(
            "CAD_SCHEMA",
            q,
            "A Joule study has an initial temperature and a time grid together, or neither.",
        ));
    }
    if let Some(v) = map.get("initial_kelvin") {
        number(v, &format!("{q}/initial_kelvin"))?;
    }
    if let Some(v) = map.get("reference_kelvin") {
        number(v, &format!("{q}/reference_kelvin"))?;
    }
    if let Some(v) = map.get("heat") {
        text(v, &format!("{q}/heat"))?;
    }
    if kind == "sweep" {
        check_sweep(map, q, assembly)?;
    }
    if let Some(t) = map.get("time") {
        let p = format!("{q}/time");
        let t = object(t, &p, &["end_s", "steps"], &["save_every"])?;
        number(&t["end_s"], &format!("{p}/end_s"))?;
        for k in ["steps", "save_every"] {
            if let Some(v) = t.get(k) {
                if number(v, &format!("{p}/{k}"))?.fract() != 0. {
                    return Err(Error::new(
                        "CAD_SCHEMA",
                        format!("{p}/{k}"),
                        format!("A study's {k} is a whole number."),
                    ));
                }
            }
        }
    }
    Ok(())
}
/// The keys of each kind of sweep parameter, after `kind` (version 12 section 5).
fn sweep_parameter_keys(kind: &str) -> Option<&'static [&'static str]> {
    Some(match kind {
        "dimension" => &["sketch", "constraint"],
        "feature" => &["feature", "key"],
        "material" => &["material", "key"],
        "condition" => &["condition", "key"],
        "body" => &["body", "key"],
        _ => return None,
    })
}
/// The numeric fields of a command that a sweep may name (version 12 section 5).
const SWEEP_FEATURE_KEYS: [&str; 10] = [
    "depth", "angle", "diameter", "radius", "distance", "thickness", "spacing", "count", "pitch", "turns",
];
/// The most values of a sweep (version 12 section 5).
const SWEEP_LIMIT: usize = 16;
/// Keys and types of a sweep: its study, its parameter (kind first) and its increasing values.
fn check_sweep(map: &Map<String, Value>, q: &str, assembly: bool) -> Result<()> {
    if let Some(v) = map.get("study") {
        text(v, &format!("{q}/study"))?;
    }
    let p = format!("{q}/parameter");
    let r = &map["parameter"];
    let keys = r
        .get("kind")
        .and_then(Value::as_str)
        .and_then(sweep_parameter_keys)
        .filter(|_| r.is_object())
        .ok_or_else(|| {
            Error::new(
                "CAD_SCHEMA",
                format!("{p}/kind"),
                format!("Unknown sweep parameter {:?}.", r.get("kind").unwrap_or(&Value::Null)),
            )
        })?;
    // in an assembly a dimension or feature parameter also names its part definition (version 13 section 10)
    let mut keys: Vec<&str> = keys.to_vec();
    if assembly && matches!(r["kind"].as_str(), Some("dimension" | "feature")) {
        keys.insert(0, "part");
    }
    let mut all = vec!["kind"];
    all.extend_from_slice(&keys);
    let r = object(r, &p, &all, &[])?;
    for k in &keys {
        text(&r[*k], &format!("{p}/{k}"))?;
    }
    let values = match map["values"].as_array() {
        Some(v) if (2..=SWEEP_LIMIT).contains(&v.len()) => v,
        _ => {
            return Err(Error::new(
                "CAD_SCHEMA",
                format!("{q}/values"),
                format!("A sweep has 2 to {SWEEP_LIMIT} values."),
            ))
        }
    };
    let mut last = f64::NEG_INFINITY;
    for (k, v) in values.iter().enumerate() {
        let v = number(v, &format!("{q}/values/{k}"))?;
        if k > 0 && !(v > last) {
            return Err(Error::new(
                "CAD_SCHEMA",
                format!("{q}/values/{k}"),
                "The values of a sweep increase, each different.",
            ));
        }
        last = v;
    }
    Ok(())
}
/// Where a sweep's parameter writes its value: the JSON pointer of the field, the pointer of the object
/// that holds it and the key; or a refusal at the parameter (version 12 section 5).
fn sweep_target(doc: &Map<String, Value>, x: &Value, q: &str) -> Result<(String, String, String)> {
    let r = &x["parameter"];
    let p = format!("{q}/parameter");
    let s = |k: &str| r[k].as_str().unwrap_or("").to_string();
    let unknown = |k: &str, what: &str| {
        Error::new("CAD_ID_UNKNOWN", format!("{p}/{k}"), format!("No {what} {:?}.", s(k)))
    };
    let kind = s("kind");
    let key = s("key");
    let takes = |ok: bool| -> Result<()> {
        if ok {
            Ok(())
        } else {
            Err(Error::new(
                "CAD_SCHEMA",
                format!("{p}/key"),
                format!("The {kind} cannot take a value for {key:?}."),
            ))
        }
    };
    let find = |list: &str, field: &str, id: &str| {
        doc[list].as_array().unwrap().iter().position(|e| e[field] == id)
    };
    // in an assembly the commands are those of the named part definition (version 13 section 10)
    let (holder, base) = if doc.get("kind").is_some_and(|k| k == "assembly") && matches!(kind.as_str(), "dimension" | "feature") {
        let k = doc["parts"]
            .as_array()
            .unwrap()
            .iter()
            .position(|d| d["id"] == s("part").as_str())
            .ok_or_else(|| unknown("part", "part definition"))?;
        (doc["parts"][k].as_object().unwrap(), format!("/parts/{k}"))
    } else {
        (doc, String::new())
    };
    match kind.as_str() {
        "dimension" => {
            let commands = holder["commands"].as_array().unwrap();
            let i = commands
                .iter()
                .position(|c| c["op"] == "sketch" && c["id"] == s("sketch").as_str())
                .ok_or_else(|| unknown("sketch", "sketch"))?;
            let rules = commands[i]["constraints"].as_array().unwrap();
            let j = rules
                .iter()
                .position(|c| c["id"] == s("constraint").as_str())
                .ok_or_else(|| unknown("constraint", "constraint"))?;
            let rk = rules[j]["kind"].as_str().unwrap_or("");
            if !(LENGTH_KINDS.contains(&rk) || rk == "coordinate" || rk == "angle") {
                return Err(Error::new(
                    "CAD_SCHEMA",
                    format!("{p}/constraint"),
                    format!("{} is a {rk} constraint, not a dimension.", s("constraint")),
                ));
            }
            let at = format!("{base}/commands/{i}/constraints/{j}");
            Ok((format!("{at}/value"), at, "value".into()))
        }
        "feature" => {
            let i = holder["commands"]
                .as_array()
                .unwrap()
                .iter()
                .position(|e| e["id"] == s("feature").as_str())
                .ok_or_else(|| unknown("feature", "feature"))?;
            let c = &holder["commands"][i];
            let helix = (key == "pitch" || key == "turns") && c["op"] == "sweep" && c["path"].get(&key).is_some();
            takes(
                SWEEP_FEATURE_KEYS.contains(&key.as_str())
                    && (helix || (key != "pitch" && key != "turns" && c[&key].is_number())),
            )?;
            let at = if helix { format!("{base}/commands/{i}/path") } else { format!("{base}/commands/{i}") };
            Ok((format!("{at}/{key}"), at, key.clone()))
        }
        "material" => {
            let i = find("materials", "id", &s("material")).ok_or_else(|| unknown("material", "material"))?;
            let mut known = vec!["thermal_conductivity"];
            // yield_strength is not swept (version 17 section 17.6)
            known.extend(properties_of(VERSION).into_iter().filter(|k| *k != "yield_strength"));
            takes(known.contains(&key.as_str()))?;
            // a property that holds a temperature table is not swept in version 14 (section 7)
            if doc["materials"][i][key.as_str()].is_object() {
                return Err(Error::new(
                    "CAD_SCHEMA",
                    p.clone(),
                    format!("The {key} of {} is a temperature table, which a sweep does not vary.", s("material")),
                ));
            }
            let at = format!("/materials/{i}");
            Ok((format!("{at}/{key}"), at, key.clone()))
        }
        "condition" => {
            let i = find("conditions", "id", &s("condition")).ok_or_else(|| unknown("condition", "condition"))?;
            let c = &doc["conditions"][i];
            // a mesh_size condition's size changes the mesh key, so it is not swept (version 12 section 5)
            takes(c["kind"] != "mesh_size" && condition_values(c, c["kind"].as_str().unwrap_or("")).contains(&key.as_str()))?;
            let at = format!("/conditions/{i}");
            Ok((format!("{at}/{key}"), at, key.clone()))
        }
        _ => {
            let i = find("bodies", "body", &s("body")).ok_or_else(|| unknown("body", "body entry"))?;
            takes(key == "heat_source_density")?;
            let at = format!("/bodies/{i}");
            Ok((format!("{at}/{key}"), at, key.clone()))
        }
    }
}
/// The values of a sweep (version 12 section 5): its study, its parameter's target, and each value
/// against the range of the field it is written to, by checking a copy of the document without its
/// sweeps with the value written there; a refusal at that field is the value's, at
/// /studies/<i>/values/<k> with the field's code and words.
fn sweep_ranges(doc: &Value, x: &Value, q: &str, grammar: u64) -> Result<()> {
    let map = doc.as_object().unwrap();
    let studies = map["studies"].as_array().unwrap();
    if let Some(id) = x.get("study").and_then(Value::as_str) {
        let base = studies.iter().find(|s| s["id"] == id).ok_or_else(|| {
            Error::new("CAD_ID_UNKNOWN", format!("{q}/study"), format!("The study {id:?} does not exist."))
        })?;
        if base["kind"] == "sweep" {
            return Err(Error::new("CAD_SCHEMA", format!("{q}/study"), "A sweep runs a study that is not a sweep."));
        }
    }
    let (path, at, key) = sweep_target(map, x, q)?;
    let mut plain = doc.clone();
    plain["studies"] = Value::Array(studies.iter().filter(|s| s["kind"] != "sweep").cloned().collect());
    let count = x["parameter"]["kind"] == "feature" && x["parameter"]["key"] == "count";
    for (k, value) in x["values"].as_array().unwrap().iter().enumerate() {
        if count && value.as_f64().unwrap().fract() != 0. {
            return Err(Error::new("CAD_SCHEMA", format!("{q}/values/{k}"), "A count is a whole number."));
        }
        let mut copy = plain.clone();
        copy.pointer_mut(&at).unwrap().as_object_mut().unwrap().insert(key.clone(), value.clone());
        if let Err(e) = validate(&copy, grammar) {
            if e.path.as_deref() == Some(path.as_str()) {
                return Err(Error {
                    path: Some(format!("{q}/values/{k}")),
                    ..e
                });
            }
        }
    }
    Ok(())
}
/// The values of a study (version 10 section 3, version 11 sections 3 and 5), after the conditions.
fn study_ranges(x: &Value, q: &str, studies: &[Value]) -> Result<()> {
    if let Some(v) = x.get("initial_kelvin").and_then(Value::as_f64) {
        if !in_bounds("initial_kelvin", v) {
            return Err(range(format!("{q}/initial_kelvin"), "An initial temperature must be between 1 and 2000 K."));
        }
    }
    if let Some(v) = x.get("reference_kelvin").and_then(Value::as_f64) {
        if !in_bounds("reference_kelvin", v) {
            return Err(range(format!("{q}/reference_kelvin"), "A reference temperature must be between 1 and 2000 K."));
        }
    }
    if let Some(heat) = x.get("heat").and_then(Value::as_str) {
        let Some(source) = studies.iter().find(|s| s["id"] == heat) else {
            return Err(Error::new(
                "CAD_ID_UNKNOWN",
                format!("{q}/heat"),
                format!("The study {heat:?} does not exist."),
            ));
        };
        let kind = source["kind"].as_str().unwrap_or("");
        if !HEAT_SOURCES.contains(&kind) {
            return Err(Error::new(
                "CAD_SCHEMA",
                format!("{q}/heat"),
                format!("A thermo-structural study takes its temperature from a transient heat or Joule study, not {kind}."),
            ));
        }
    }
    let Some(t) = x.get("time") else { return Ok(()) };
    let p = format!("{q}/time");
    if !in_bounds("end_s", t["end_s"].as_f64().unwrap()) {
        return Err(range(format!("{p}/end_s"), "A study ends between 10^-6 and 10^9 s."));
    }
    let steps = t["steps"].as_f64().unwrap();
    if !(1. ..=STEP_LIMIT).contains(&steps) {
        return Err(range(format!("{p}/steps"), "A study takes 1 to 10000 time steps."));
    }
    let every = t.get("save_every").and_then(Value::as_f64).unwrap_or(1.);
    if !(1. ..=steps).contains(&every) {
        return Err(range(format!("{p}/save_every"), "A study saves every 1 to its number of steps."));
    }
    let saved = 1. + (steps / every).floor() + if steps % every != 0. { 1. } else { 0. };
    if saved > SAVED_LIMIT {
        return Err(range(format!("{p}/save_every"), "A study saves at most 201 times; save less often."));
    }
    Ok(())
}
/// The total size of a document's files (version 7 section 3).
const FILE_LIMIT: u64 = 10 * 1024 * 1024;
const BODY_FIELDS: [&str; 3] = ["material", "heat_source_density", "mesh_size"];
/// The value fields of each condition kind (version 6 section 6); versions 4 and 5 know the first.
fn condition_fields(kind: &str) -> Option<&'static [&'static str]> {
    Some(match kind {
        "fixed_temperature" => &["kelvin"],
        "convection" => &["coefficient", "ambient_kelvin"],
        "heat_flux" => &["flux"],
        "mesh_size" => &["size"],
        "potential" => &["volts"],
        // version 11 section 6; a displacement's components are optional (condition_optional)
        "fixed" | "displacement" | "symmetry" => &[],
        "pressure" => &["pa"],
        "force" => &["fx", "fy", "fz"],
        _ => return None,
    })
}
/// Whether a physical value lies within its bounds (version 6 section 3).
fn in_bounds(key: &str, v: f64) -> bool {
    match key {
        "thermal_conductivity" => v > 0. && v <= 1e5,
        "heat_source_density" => (0.0..=1e12).contains(&v),
        "coefficient" => v > 0. && v <= 1e6,
        "kelvin" | "ambient_kelvin" => (1.0..=2000.0).contains(&v),
        "flux" => (-1e9..=1e9).contains(&v),
        // version 10 section 3
        "density" | "specific_heat" => v > 0. && v <= 1e5,
        "electrical_conductivity" => v > 0. && v <= 1e9,
        "volts" => (-1e6..=1e6).contains(&v),
        "initial_kelvin" => (1.0..=2000.0).contains(&v),
        "end_s" => (1e-6..=1e9).contains(&v),
        // version 11 section 3
        "young_modulus" => v > 0. && v <= 1e13,
        "poisson_ratio" => (0.0..0.5).contains(&v),
        "thermal_expansion" => (-1e-4..=1e-3).contains(&v),
        // version 17 section 17.6
        "yield_strength" => v > 0. && v <= 1e10,
        "reference_kelvin" => (1.0..=2000.0).contains(&v),
        "pa" => (-1e10..=1e10).contains(&v),
        "fx" | "fy" | "fz" => (-1e9..=1e9).contains(&v),
        _ => false,
    }
}
/// Whether a material name is 1-80 code points and not only white space (version 6 section 4).
fn material_name(v: &Value) -> bool {
    matches!(v.as_str(), Some(n) if (1..=80).contains(&n.chars().count()) && !n.chars().all(char::is_whitespace))
}
/// Keys and types of a condition of `grammar`; its value fields by kind.
fn check_condition(c: &Value, q: &str, grammar: u64, assembly: bool) -> Result<()> {
    let kind = if grammar < 6 {
        let map = object(c, q, &["id", "kind", "kelvin", "faces", "unresolved"], &[])?;
        text(&map["id"], &format!("{q}/id"))?;
        if map["kind"] != "fixed_temperature" {
            return Err(schema(&format!("{q}/kind")));
        }
        "fixed_temperature"
    } else {
        if !c.is_object() {
            return Err(schema(q));
        }
        let kind = c["kind"].as_str().unwrap_or("");
        let known = grammar >= condition_since(kind);
        let fields = condition_fields(kind).filter(|_| known).ok_or_else(|| {
            Error::new(
                "CAD_SCHEMA",
                format!("{q}/kind"),
                format!("Unknown CAD condition {:?}.", c["kind"]),
            )
        })?;
        let mut keys = vec!["id", "kind"];
        keys.extend_from_slice(fields);
        keys.extend_from_slice(&["faces", "unresolved"]);
        object(c, q, &keys, condition_optional(kind))?;
        text(&c["id"], &format!("{q}/id"))?;
        kind
    };
    let values = condition_values(c, kind);
    for k in &values {
        number(&c[*k], &format!("{q}/{k}"))?;
    }
    if kind == "displacement" && values.is_empty() {
        return Err(Error::new(
            "CAD_SCHEMA",
            q,
            "A displacement condition prescribes at least one of dx, dy and dz.",
        ));
    }
    let faces = list(&c["faces"], &format!("{q}/faces"), 128)?;
    let mut unique = HashSet::new();
    for (j, f) in faces.iter().enumerate() {
        reference(f, &format!("{q}/faces/{j}"))?;
        if !unique.insert(f.as_str()) {
            return Err(Error::new(
                "CAD_SCHEMA",
                format!("{q}/faces"),
                "A condition lists the same face twice.",
            ));
        }
    }
    for (j, u) in list(&c["unresolved"], &format!("{q}/unresolved"), 128)?
        .iter()
        .enumerate()
    {
        check_unresolved_item(u, &format!("{q}/unresolved/{j}"), assembly)?;
    }
    Ok(())
}
/// An unresolved item {face, reason, candidates} (version 4 section 6); in an assembly also the reason
/// `replaced`, whose item holds `part`, the part definition replaced (version 13 section 6).
fn check_unresolved_item(u: &Value, p: &str, assembly: bool) -> Result<()> {
    let u = object(u, p, &["face", "reason", "candidates"], if assembly { &["part"] } else { &[] })?;
    reference(&u["face"], &format!("{p}/face"))?;
    let reason = u["reason"].as_str().unwrap_or("");
    if !(REASONS.contains(&reason) || (assembly && reason == "replaced")) {
        return Err(schema(&format!("{p}/reason")));
    }
    if assembly && u.contains_key("part") != (reason == "replaced") {
        return Err(Error::new(
            "CAD_SCHEMA",
            format!("{p}/part"),
            "An item replaced with its instance's part definition names that part definition, and only that item.",
        ));
    }
    if let Some(v) = u.get("part") {
        text(v, &format!("{p}/part"))?;
    }
    for (k, x) in list(&u["candidates"], &format!("{p}/candidates"), 128)?
        .iter()
        .enumerate()
    {
        reference(x, &format!("{p}/candidates/{k}"))?;
    }
    Ok(())
}
/// Keys and types of the version 6 lists: materials, body entries and interfaces (sections 4-5); the
/// material properties of version 10 (section 4).
fn check_physics(map: &Map<String, Value>, grammar: u64) -> Result<()> {
    let properties = properties_of(grammar);
    let properties: &[&str] = &properties;
    for (i, m) in list(&map["materials"], "/materials", 128)?
        .iter()
        .enumerate()
    {
        let q = format!("/materials/{i}");
        let m = object(m, &q, &["id", "name", "thermal_conductivity"], properties)?;
        text(&m["id"], &format!("{q}/id"))?;
        if !material_name(&m["name"]) {
            return Err(Error::new(
                "CAD_SCHEMA",
                format!("{q}/name"),
                "A material name is 1 to 80 characters, not only spaces.",
            ));
        }
        number(&m["thermal_conductivity"], &format!("{q}/thermal_conductivity"))?;
        for k in properties {
            if let Some(v) = m.get(*k) {
                if grammar >= 14 && TABLE_PROPERTIES.contains(k) && v.is_object() {
                    check_table_shape(v, &format!("{q}/{k}"))?;
                } else {
                    number(v, &format!("{q}/{k}"))?;
                }
            }
        }
    }
    for (i, b) in list(&map["bodies"], "/bodies", list_limit(grammar))?.iter().enumerate() {
        let q = format!("/bodies/{i}");
        let b = object(b, &q, &["body"], &BODY_FIELDS)?;
        text(&b["body"], &format!("{q}/body"))?;
        if let Some(m) = b.get("material") {
            text(m, &format!("{q}/material"))?;
        }
        for k in ["heat_source_density", "mesh_size"] {
            if let Some(v) = b.get(k) {
                number(v, &format!("{q}/{k}"))?;
            }
        }
    }
    for (i, x) in list(&map["interfaces"], "/interfaces", 128)?
        .iter()
        .enumerate()
    {
        let q = format!("/interfaces/{i}");
        let x = object(x, &q, &["bodies", "state"], &[])?;
        pair(&x["bodies"], &format!("{q}/bodies"))?;
        let contact = grammar >= CONTACT_SINCE;
        if x["state"] != "separated" && !(contact && x["state"] == "contact") {
            return Err(Error::new(
                "CAD_SCHEMA",
                format!("{q}/state"),
                if contact {
                    "An interface entry records a separated pair or a pair in contact."
                } else {
                    "An interface entry records a separated pair."
                },
            ));
        }
    }
    Ok(())
}
/// The body references of the version 6 lists (sections 4-5), in document order.
fn check_bodies(
    map: &Map<String, Value>,
    scale: f64,
    consumed: &HashMap<String, String>,
) -> Result<()> {
    let defs = definitions(map["commands"].as_array().unwrap());
    let materials: HashSet<&str> = map["materials"]
        .as_array()
        .unwrap()
        .iter()
        .map(|m| m["id"].as_str().unwrap())
        .collect();
    for (i, m) in map["materials"].as_array().unwrap().iter().enumerate() {
        if !in_bounds("thermal_conductivity", m["thermal_conductivity"].as_f64().unwrap()) {
            return Err(range(
                format!("/materials/{i}/thermal_conductivity"),
                "Thermal conductivity must be above 0 and at most 100000 W/(m·K).",
            ));
        }
        for (k, message) in PROPERTY_RANGES {
            match m.get(k) {
                Some(t) if t.is_object() => check_table_ranges(t, &format!("/materials/{i}/{k}"), k, message)?,
                Some(v) => {
                    if !in_bounds(k, v.as_f64().unwrap()) {
                        return Err(range(format!("/materials/{i}/{k}"), message));
                    }
                }
                None => {}
            }
        }
    }
    // Steps 1 and 2: made by a new feature, and not consumed by a boolean.
    let live = |body: &str, q: &str, field: &str| -> Result<()> {
        if !defs.bodies.contains_key(body) {
            return Err(Error::new(
                "CAD_ID_UNKNOWN",
                format!("{q}{field}"),
                format!("No feature makes the body {body:?}."),
            ));
        }
        if let Some(by) = consumed.get(body) {
            return Err(Error::new(
                "CAD_FEATURE_ORDER",
                q,
                format!("The body {body} was consumed by {by}."),
            )
            .with_params(json!({"body": body, "consumed_by": by})));
        }
        Ok(())
    };
    let mut entries = HashSet::new();
    for (i, b) in map["bodies"].as_array().unwrap().iter().enumerate() {
        let q = format!("/bodies/{i}");
        let body = b["body"].as_str().unwrap();
        live(body, &q, "/body")?;
        if entries.contains(body) {
            return Err(Error::new(
                "CAD_SCHEMA",
                q,
                format!("The body {body} has two entries."),
            ));
        }
        if !BODY_FIELDS.iter().any(|k| b.get(*k).is_some()) {
            return Err(Error::new(
                "CAD_SCHEMA",
                q,
                "A body entry sets a material, a heat source density or a mesh size.",
            ));
        }
        entries.insert(body);
        if let Some(m) = b.get("material").and_then(Value::as_str) {
            if !materials.contains(m) {
                return Err(Error::new(
                    "CAD_ID_UNKNOWN",
                    format!("{q}/material"),
                    format!("The material {m:?} does not exist."),
                ));
            }
        }
        if let Some(v) = b.get("heat_source_density").and_then(Value::as_f64) {
            if !in_bounds("heat_source_density", v) {
                return Err(range(
                    format!("{q}/heat_source_density"),
                    "A heat source density must be between 0 and 10^12 W/m³.",
                ));
            }
        }
        if let Some(v) = b.get("mesh_size").and_then(Value::as_f64) {
            length(v, scale, format!("{q}/mesh_size"))?;
        }
    }
    let mut pairs = HashSet::new();
    for (i, x) in map["interfaces"].as_array().unwrap().iter().enumerate() {
        let q = format!("/interfaces/{i}");
        let names: Vec<&str> = x["bodies"]
            .as_array()
            .unwrap()
            .iter()
            .map(|b| b.as_str().unwrap())
            .collect();
        for (k, body) in names.iter().enumerate() {
            live(body, &q, &format!("/bodies/{k}"))?;
        }
        let mut key = names.clone();
        key.sort_unstable();
        if names[0] == names[1] || !pairs.insert(key.join("|")) {
            return Err(Error::new(
                "CAD_SCHEMA",
                q,
                "An interface names two different bodies, and a pair once.",
            ));
        }
    }
    Ok(())
}
/// Condition values and overlap per category (version 6 sections 3 and 6), in document order.
fn check_conditions(map: &Map<String, Value>, scale: f64) -> Result<()> {
    // face -> (condition, kind), one map per category
    let mut thermal: HashMap<&str, (&str, &str)> = HashMap::new();
    let mut sizes: HashMap<&str, (&str, &str)> = HashMap::new();
    let mut electric: HashMap<&str, (&str, &str)> = HashMap::new();
    let mut structural: HashMap<&str, (&str, &str)> = HashMap::new();
    for (i, c) in map["conditions"].as_array().unwrap().iter().enumerate() {
        let q = format!("/conditions/{i}");
        let kind = c["kind"].as_str().unwrap();
        for k in condition_values(c, kind) {
            let v = c[k].as_f64().unwrap();
            if k == "size" {
                length(v, scale, format!("{q}/size"))?;
            } else if matches!(k, "dx" | "dy" | "dz") {
                if !((v * scale).abs() <= 1e6) {
                    return Err(range(
                        format!("{q}/{k}"),
                        "A prescribed displacement is at most 10^6 mm in magnitude.",
                    ));
                }
            } else if !in_bounds(k, v) {
                let message = match k {
                    "kelvin" => "Fixed temperature must be between 1 and 2000 K".to_string(),
                    "ambient_kelvin" => "Ambient temperature must be between 1 and 2000 K".to_string(),
                    "volts" => "A potential must be between -1000000 and 1000000 V.".to_string(),
                    "pa" => "A pressure must be between -10^10 and 10^10 Pa.".to_string(),
                    "fx" | "fy" | "fz" => "A force component must be between -10^9 and 10^9 N.".to_string(),
                    _ => format!("The value of {k} is outside its bounds."),
                };
                return Err(range(format!("{q}/{k}"), &message));
            }
        }
        let owner = if kind == "mesh_size" {
            &mut sizes
        } else if ELECTRIC_KINDS.contains(&kind) {
            &mut electric
        } else if STRUCTURAL_KINDS.contains(&kind) {
            &mut structural
        } else {
            &mut thermal
        };
        let id = c["id"].as_str().unwrap();
        for (j, f) in c["faces"].as_array().unwrap().iter().enumerate() {
            let f = f.as_str().unwrap();
            if let Some((first, first_kind)) = owner.get(f) {
                return Err(Error::new(
                    "CAD_CONDITION_OVERLAP",
                    format!("{q}/faces/{j}"),
                    format!("Face {f} is already in condition {first}."),
                )
                .with_params(json!({"face": f, "condition": first, "kind": first_kind})));
            }
            owner.insert(f, (id, kind));
        }
    }
    Ok(())
}
/// Check a document of `grammar` 4 to 12; the error carries a code and a JSON pointer.
fn validate(doc: &Value, grammar: u64) -> Result<()> {
    if doc["version"].as_u64() != Some(grammar) || doc["version"].is_f64() {
        return Err(Error::new(
            "CAD_VERSION",
            "/version",
            "Unsupported CAD document version",
        ));
    }
    // version 13 section 1: `kind` tells a part document (absent or "part") from an assembly
    if grammar >= 13 && doc["kind"] == "assembly" {
        return validate_assembly(doc, grammar);
    }
    if grammar >= 13 && doc.get("kind").is_some_and(|k| k != "part") {
        return Err(Error::new(
            "CAD_SCHEMA",
            "/kind",
            format!("Unknown CAD document kind {}.", doc["kind"]),
        ));
    }
    let (v6, v7, v10) = (grammar >= 6, grammar >= 7, grammar >= 10);
    let top: &[&str] = if v10 {
        &TOP10
    } else if v7 {
        &TOP7
    } else if v6 {
        &TOP6
    } else {
        &TOP4
    };
    let map = object(doc, "", top, if grammar >= 13 { &["kind"] } else { &[] })?;
    if !matches!(map["name"].as_str(), Some(n) if !n.is_empty() && n.encode_utf16().count() <= 256) {
        return Err(schema("/name"));
    }
    let scale = map["unit"]
        .as_str()
        .and_then(unit_scale)
        .ok_or_else(|| {
            Error::new(
                "CAD_UNIT",
                "/unit",
                "The CAD length unit must be mm, cm, m or in.",
            )
        })?;
    let next = map["next_id"].as_f64().unwrap_or(0.);
    if !(next >= 1. && next <= MAX_SAFE as f64 && next.fract() == 0.) {
        return Err(schema("/next_id"));
    }
    if v7 {
        check_file_keys(&map["files"])?;
        check_document_size(doc)?;
    }
    for (i, w) in list(&map["workplanes"], "/workplanes", 32)?
        .iter()
        .enumerate()
    {
        check_plane(w, &format!("/workplanes/{i}"), scale, grammar)?;
    }
    check_commands(&map["commands"], grammar)?;
    if v6 {
        check_physics(map, grammar)?;
    }
    for (i, c) in list(&map["conditions"], "/conditions", 130)?
        .iter()
        .enumerate()
    {
        check_condition(c, &format!("/conditions/{i}"), grammar, false)?;
    }
    if v10 {
        for (i, x) in list(&map["studies"], "/studies", STUDY_LIMIT)?.iter().enumerate() {
            check_study(x, &format!("/studies/{i}"), grammar, false)?;
        }
    }
    let mut seen = HashSet::new();
    for (id, path) in entity_ids(doc) {
        if !id_ok(&id) {
            return Err(Error::new(
                "CAD_ID_INVALID",
                path,
                "A CAD ID must be 1 to 64 characters from A-Z, a-z, 0-9, _, . and -.",
            ));
        }
        if !seen.insert(id.clone()) {
            return Err(Error::new(
                "CAD_ID_DUPLICATE",
                path,
                format!("The CAD ID {id:?} is used twice."),
            ));
        }
    }
    if v7 {
        check_file_texts(map["files"].as_array().unwrap())?;
    }
    let consumed = check_features(map, scale, grammar)?;
    if v6 {
        check_bodies(map, scale, &consumed)?;
    }
    if grammar >= STUDY_BODIES_SINCE {
        let defs = definitions(map["commands"].as_array().unwrap());
        let live: HashSet<String> = defs.bodies.keys().filter(|b| !consumed.contains_key(**b)).map(|b| b.to_string()).collect();
        check_study_body_names(map["studies"].as_array().unwrap(), &live)?;
    }
    check_conditions(map, scale)?;
    if v10 {
        let studies = map["studies"].as_array().unwrap();
        for (i, x) in studies.iter().enumerate() {
            study_ranges(x, &format!("/studies/{i}"), studies)?;
        }
        if grammar >= 12 {
            for (i, x) in studies.iter().enumerate() {
                if x["kind"] == "sweep" {
                    sweep_ranges(doc, x, &format!("/studies/{i}"), grammar)?;
                }
            }
        }
    }
    Ok(())
}
// ---- assemblies (version 13) ---------------------------------------------------------------------------
/// The keys of an assembly document (version 13 section 1).
const TOP_ASSEMBLY: [&str; 14] = [
    "format", "version", "kind", "name", "unit", "next_id", "parts", "instances", "constraints", "materials",
    "bodies", "interfaces", "conditions", "studies",
];
/// The writers' order of an assembly's keys: version 16 section 4.2.4's own `files` after `next_id`.
const TOP_ASSEMBLY_WRITTEN: [&str; 15] = [
    "format", "version", "kind", "name", "unit", "next_id", "files", "parts", "instances", "constraints", "materials",
    "bodies", "interfaces", "conditions", "studies",
];
/// The keys of a part definition (version 13 section 1).
const PART_KEYS: [&str; 6] = ["id", "name", "next_id", "files", "workplanes", "commands"];
/// The limits of an assembly (version 13 section 9): instances (at least 1), part definitions, bodies.
const INSTANCE_LIMIT: usize = 64;
const PART_LIMIT: usize = 32;
const ASSEMBLY_BODY_LIMIT: usize = 256;
/// The longest instance ID (version 13 section 2).
const INSTANCE_ID_LIMIT: usize = 32;
/// An instance-qualified ID or reference split at its first `:` (version 13 section 2).
pub fn qualified(text: &str) -> (Option<&str>, &str) {
    match text.find(':') {
        Some(k) if k > 0 => (Some(&text[..k]), &text[k + 1..]),
        _ => (None, text),
    }
}
/// The part document of a part definition as JSON (version 13 section 1): the version 12 shape with the
/// assembly's version and unit and empty physics.
fn part_document(assembly: &Map<String, Value>, part: &Value) -> Value {
    json!({
        "format": "openphysics-cad", "version": assembly["version"], "name": part["name"], "unit": assembly["unit"],
        "next_id": part["next_id"], "files": part_files(assembly.get("files"), part), "workplanes": part["workplanes"],
        "commands": part["commands"], "materials": [], "bodies": [], "interfaces": [], "conditions": [],
        "studies": [],
    })
}
/// A part definition's files, then the assembly's files its imports name (version 16 section 4.2.4), in the
/// assembly's order: the files its replay reads.
fn part_files(shared: Option<&Value>, part: &Value) -> Value {
    let (Some(shared), Some(own), Some(commands)) =
        (shared.and_then(Value::as_array), part["files"].as_array(), part["commands"].as_array())
    else {
        return part["files"].clone();
    };
    let ids: HashSet<&Value> = own.iter().map(|f| &f["id"]).collect();
    let named: HashSet<&Value> = commands.iter().filter(|c| c["op"] == "import").map(|c| &c["file"]).collect();
    let mut out = own.clone();
    out.extend(shared.iter().filter(|f| named.contains(&f["id"]) && !ids.contains(&f["id"])).cloned());
    Value::Array(out)
}
/// The bodies a checked part document makes and those consumed, and the live ones in the order of their
/// new features.
struct BodyFacts {
    made: HashSet<String>,
    consumed: HashMap<String, String>,
    live: Vec<String>,
}
fn body_facts(doc: &Value, grammar: u64) -> Result<BodyFacts> {
    let map = doc.as_object().unwrap();
    let scale = map["unit"].as_str().and_then(unit_scale).unwrap();
    let consumed = check_features(map, scale, grammar)?;
    let defs = definitions(map["commands"].as_array().unwrap());
    let mut order: Vec<(&str, usize)> = defs.bodies.iter().map(|(b, i)| (*b, *i)).collect();
    order.sort_by_key(|x| x.1);
    let live = order.iter().filter(|(b, _)| !consumed.contains_key(*b)).map(|(b, _)| b.to_string()).collect();
    Ok(BodyFacts { made: defs.bodies.keys().map(|b| b.to_string()).collect(), consumed, live })
}
/// A placement (version 13 section 4): the translation's range, the rotation's axis and angle.
fn check_placement(pl: &Value, q: &str, scale: f64) -> Result<()> {
    let pl = object(pl, q, &[], &["translation", "rotation"])?;
    if let Some(t) = pl.get("translation") {
        let p = format!("{q}/translation");
        for (k, v) in vector(t, &p, 3)?.iter().enumerate() {
            if !((v * scale).abs() <= 1e6) {
                return Err(range(format!("{p}/{k}"), "A translation component is at most 10^6 mm in magnitude."));
            }
        }
    }
    if let Some(r) = pl.get("rotation") {
        let p = format!("{q}/rotation");
        let r = object(r, &p, &["axis", "angle"], &[])?;
        let axis = vector(&r["axis"], &format!("{p}/axis"), 3)?;
        if axis.iter().all(|v| *v == 0.) {
            return Err(Error::new("CAD_SCHEMA", format!("{p}/axis"), "A rotation axis is not zero."));
        }
        let angle = r["angle"].as_f64().filter(|a| *a > 0. && *a <= 180.).ok_or_else(|| {
            Error::new("CAD_SCHEMA", format!("{p}/angle"), "A rotation angle is above 0 and at most 180 degrees.")
        })?;
        if angle == 180. && !(axis.iter().find(|v| **v != 0.).copied().unwrap_or(0.) > 0.) {
            return Err(Error::new(
                "CAD_SCHEMA",
                format!("{p}/axis"),
                "At 180 degrees the first nonzero component of the axis is positive.",
            ));
        }
    }
    Ok(())
}
/// Keys and types of an assembly constraint (version 13 section 5).
fn check_constraint(c: &Value, q: &str) -> Result<()> {
    if !c.is_object() {
        return Err(schema(q));
    }
    let (keys, optional): (&[&str], &[&str]) = match c["kind"].as_str() {
        Some("fixed") => (&["id", "kind", "instance"], &[]),
        Some("mate") => (&["id", "kind", "faces"], &["offset", "unresolved"]),
        Some("concentric") => (&["id", "kind", "faces"], &["unresolved"]),
        _ => {
            return Err(Error::new(
                "CAD_SCHEMA",
                format!("{q}/kind"),
                format!("Unknown assembly constraint {}.", c["kind"]),
            ))
        }
    };
    let map = object(c, q, keys, optional)?;
    text(&map["id"], &format!("{q}/id"))?;
    if c["kind"] == "fixed" {
        text(&map["instance"], &format!("{q}/instance"))?;
        return Ok(());
    }
    pair(&map["faces"], &format!("{q}/faces"))?;
    let faces = map["faces"].as_array().unwrap();
    for (k, f) in faces.iter().enumerate() {
        reference(f, &format!("{q}/faces/{k}"))?;
    }
    if let Some(v) = map.get("offset") {
        number(v, &format!("{q}/offset"))?;
    }
    if let Some(list_) = map.get("unresolved") {
        for (j, u) in list(list_, &format!("{q}/unresolved"), 2)?.iter().enumerate() {
            let p = format!("{q}/unresolved/{j}");
            check_unresolved_item(u, &p, true)?;
            // a constraint keeps its two faces in place; an item names the one that no longer resolves
            if !faces.contains(&u["face"]) {
                return Err(Error::new(
                    "CAD_SCHEMA",
                    format!("{p}/face"),
                    "An unresolved item of a constraint names one of its faces.",
                ));
            }
        }
    }
    Ok(())
}
/// An instance's `source` (version 16 section 4.2.4): a file of the assembly and an occurrence of 1 to 32
/// integers from 0; CAD_SCHEMA at the key otherwise, CAD_ID_UNKNOWN at its file for a file the assembly lacks.
fn check_source(v: &Value, q: &str, files: &HashSet<&str>) -> Result<()> {
    let ok = v.as_object().is_some_and(|m| {
        m.len() == 2
            && m.get("file").is_some_and(Value::is_string)
            && m.get("occurrence").and_then(Value::as_array).is_some_and(|o| {
                (1..=32).contains(&o.len()) && o.iter().all(|x| safe_integer(x).is_some())
            })
    });
    if !ok {
        return Err(Error::new(
            "CAD_SCHEMA",
            q,
            "An instance's source is {file, occurrence}: a file of the assembly and 1 to 32 integers from 0.",
        ));
    }
    let file = v["file"].as_str().unwrap();
    if !files.contains(file) {
        return Err(Error::new("CAD_ID_UNKNOWN", format!("{q}/file"), format!("The assembly has no file {file:?}.")));
    }
    Ok(())
}
/// Check an assembly document of version 13 (sections 1 to 11): the grammar, each part definition as a
/// part document (its refusal at its path under /parts/<i>), the ID namespace, the references, the
/// ranges and, last, the limits of section 9 — as Studio's reader does, step for step.
fn validate_assembly(doc: &Value, grammar: u64) -> Result<()> {
    let sharing = grammar >= STEP_ASSEMBLY_SINCE;
    let map = object(doc, "", &TOP_ASSEMBLY, if sharing { &["files"] } else { &[] })?;
    if !matches!(map["name"].as_str(), Some(n) if !n.is_empty() && n.encode_utf16().count() <= 256) {
        return Err(schema("/name"));
    }
    let scale = map["unit"].as_str().and_then(unit_scale).ok_or_else(|| {
        Error::new("CAD_UNIT", "/unit", "The CAD length unit must be mm, cm, m or in.")
    })?;
    let next = map["next_id"].as_f64().unwrap_or(0.);
    if !(next >= 1. && next <= MAX_SAFE as f64 && next.fract() == 0.) {
        return Err(schema("/next_id"));
    }
    check_document_size(doc)?;
    // version 16 section 4.2.4: the assembly's own files, checked at their paths before a part definition reads one
    let empty = Vec::new();
    let shared = if map.contains_key("files") {
        check_file_keys(&map["files"])?;
        check_file_texts(map["files"].as_array().unwrap())?;
        map["files"].as_array().unwrap()
    } else {
        &empty
    };
    let shared_ids: HashSet<&str> = shared.iter().filter_map(|f| f["id"].as_str()).collect();
    let mut facts: HashMap<String, BodyFacts> = HashMap::new();
    for (i, part) in list(&map["parts"], "/parts", usize::MAX)?.iter().enumerate() {
        let q = format!("/parts/{i}");
        let part_map = object(part, &q, &PART_KEYS, &[])?;
        let id = text(&part_map["id"], &format!("{q}/id"))?.to_string();
        for (j, f) in part_map["files"].as_array().into_iter().flatten().enumerate() {
            if let Some(fid) = f["id"].as_str().filter(|fid| shared_ids.contains(fid)) {
                return Err(Error::new(
                    "CAD_SCHEMA",
                    format!("{q}/files/{j}/id"),
                    format!("The file ID {fid:?} is a file of the assembly."),
                ));
            }
        }
        let syn = part_document(map, part);
        validate(&syn, grammar).map_err(|e| Error {
            path: Some(format!("{q}{}", e.path.clone().unwrap_or_default())),
            ..e
        })?;
        if !facts.contains_key(&id) {
            facts.insert(id, body_facts(&syn, grammar)?);
        }
    }
    // version 7 section 3's 10 MiB, each file once: the assembly's and every part definition's own
    let texts: u64 = shared
        .iter()
        .chain(map["parts"].as_array().unwrap().iter().flat_map(|p| p["files"].as_array().into_iter().flatten()))
        .map(|f| f["bytes"].as_u64().unwrap_or(0))
        .sum();
    if texts > FILE_LIMIT {
        return Err(Error::new(
            "CAD_IMPORT",
            "/files",
            format!("The STEP files hold {texts} bytes, more than {FILE_LIMIT}."),
        )
        .with_params(json!({"reason": "size", "bytes": texts, "limit": FILE_LIMIT})));
    }
    let instance_keys: &[&str] = if sharing { &["name", "placement", "source"] } else { &["name", "placement"] };
    for (i, x) in list(&map["instances"], "/instances", usize::MAX)?.iter().enumerate() {
        let q = format!("/instances/{i}");
        let x = object(x, &q, &["id", "part"], instance_keys)?;
        let id = text(&x["id"], &format!("{q}/id"))?;
        if id.encode_utf16().count() > INSTANCE_ID_LIMIT {
            return Err(Error::new(
                "CAD_SCHEMA",
                format!("{q}/id"),
                format!("An instance ID is 1 to {INSTANCE_ID_LIMIT} characters."),
            ));
        }
        if let Some(n) = x.get("name") {
            if !material_name(n) {
                return Err(Error::new(
                    "CAD_SCHEMA",
                    format!("{q}/name"),
                    "An instance name is 1 to 80 characters, not only spaces.",
                ));
            }
        }
        text(&x["part"], &format!("{q}/part"))?;
        if let Some(pl) = x.get("placement") {
            check_placement(pl, &format!("{q}/placement"), scale)?;
        }
        if let Some(source) = x.get("source") {
            check_source(source, &format!("{q}/source"), &shared_ids)?;
        }
    }
    for (i, c) in list(&map["constraints"], "/constraints", usize::MAX)?.iter().enumerate() {
        check_constraint(c, &format!("/constraints/{i}"))?;
    }
    check_physics(map, grammar)?;
    for (i, c) in list(&map["conditions"], "/conditions", 130)?.iter().enumerate() {
        check_condition(c, &format!("/conditions/{i}"), grammar, true)?;
    }
    for (i, x) in list(&map["studies"], "/studies", STUDY_LIMIT)?.iter().enumerate() {
        check_study(x, &format!("/studies/{i}"), grammar, true)?;
    }
    // identifiers: the assembly's own namespace (section 2)
    let mut seen = HashSet::new();
    for list_ in ["parts", "instances", "constraints", "materials", "conditions", "studies", "files"] {
        for (i, x) in map.get(list_).and_then(Value::as_array).into_iter().flatten().enumerate() {
            let id = x["id"].as_str().unwrap();
            let path = format!("/{list_}/{i}/id");
            if !id_ok(id) {
                return Err(Error::new(
                    "CAD_ID_INVALID",
                    path,
                    "A CAD ID must be 1 to 64 characters from A-Z, a-z, 0-9, _, . and -.",
                ));
            }
            if !seen.insert(id.to_string()) {
                return Err(Error::new("CAD_ID_DUPLICATE", path, format!("The CAD ID {id:?} is used twice.")));
            }
        }
    }
    // references (sections 4 to 7)
    let mut part_of: HashMap<&str, &str> = HashMap::new();
    for (i, x) in map["instances"].as_array().unwrap().iter().enumerate() {
        let part = x["part"].as_str().unwrap();
        if !facts.contains_key(part) {
            return Err(Error::new(
                "CAD_ID_UNKNOWN",
                format!("/instances/{i}/part"),
                format!("No part definition {part:?}."),
            ));
        }
        part_of.insert(x["id"].as_str().unwrap(), part);
    }
    let instance_of = |r: &str, path: String| -> Result<()> {
        match qualified(r).0 {
            Some(owner) if part_of.contains_key(owner) => Ok(()),
            _ => Err(Error::new("CAD_ID_UNKNOWN", path, format!("{r:?} names no instance."))),
        }
    };
    for (i, c) in map["constraints"].as_array().unwrap().iter().enumerate() {
        let q = format!("/constraints/{i}");
        if c["kind"] == "fixed" {
            let id = c["instance"].as_str().unwrap();
            if !part_of.contains_key(id) {
                return Err(Error::new("CAD_ID_UNKNOWN", format!("{q}/instance"), format!("No instance {id:?}.")));
            }
            continue;
        }
        let faces: Vec<&str> = c["faces"].as_array().unwrap().iter().map(|f| f.as_str().unwrap()).collect();
        for (k, f) in faces.iter().enumerate() {
            instance_of(f, format!("{q}/faces/{k}"))?;
        }
        if qualified(faces[0]).0 == qualified(faces[1]).0 {
            return Err(Error::new("CAD_SCHEMA", format!("{q}/faces"), "A constraint ties faces of two different instances."));
        }
        for (j, u) in c.get("unresolved").and_then(Value::as_array).into_iter().flatten().enumerate() {
            for (k, x) in u["candidates"].as_array().unwrap().iter().enumerate() {
                instance_of(x.as_str().unwrap(), format!("{q}/unresolved/{j}/candidates/{k}"))?;
            }
        }
        if let Some(v) = c.get("offset").and_then(Value::as_f64) {
            if !((v * scale).abs() <= 1e6) {
                return Err(range(format!("{q}/offset"), "A mate offset is at most 10^6 mm in magnitude."));
            }
        }
    }
    check_assembly_bodies(map, scale, &facts, &part_of)?;
    if grammar >= STUDY_BODIES_SINCE {
        let live: HashSet<String> = map["instances"]
            .as_array()
            .unwrap()
            .iter()
            .flat_map(|x| {
                let id = x["id"].as_str().unwrap();
                facts[x["part"].as_str().unwrap()].live.iter().map(move |b| format!("{id}:{b}"))
            })
            .collect();
        check_study_body_names(map["studies"].as_array().unwrap(), &live)?;
    }
    for (i, c) in map["conditions"].as_array().unwrap().iter().enumerate() {
        let q = format!("/conditions/{i}");
        for (j, f) in c["faces"].as_array().unwrap().iter().enumerate() {
            instance_of(f.as_str().unwrap(), format!("{q}/faces/{j}"))?;
        }
        for (j, u) in c["unresolved"].as_array().unwrap().iter().enumerate() {
            instance_of(u["face"].as_str().unwrap(), format!("{q}/unresolved/{j}/face"))?;
            for (k, x) in u["candidates"].as_array().unwrap().iter().enumerate() {
                instance_of(x.as_str().unwrap(), format!("{q}/unresolved/{j}/candidates/{k}"))?;
            }
        }
    }
    check_conditions(map, scale)?;
    let studies = map["studies"].as_array().unwrap();
    for (i, x) in studies.iter().enumerate() {
        study_ranges(x, &format!("/studies/{i}"), studies)?;
    }
    for (i, x) in studies.iter().enumerate() {
        if x["kind"] == "sweep" {
            sweep_ranges(doc, x, &format!("/studies/{i}"), grammar)?;
        }
    }
    // limits, after the grammar (section 9)
    let n = part_of.len().max(map["instances"].as_array().unwrap().len());
    if n < 1 || n > INSTANCE_LIMIT {
        return Err(Error::new(
            "CAD_ASSEMBLY_LIMIT",
            "/instances",
            format!("An assembly has 1 to {INSTANCE_LIMIT} instances."),
        )
        .with_params(json!({"reason": "instances", "count": n, "limit": INSTANCE_LIMIT})));
    }
    let parts = map["parts"].as_array().unwrap().len();
    if parts > PART_LIMIT {
        return Err(Error::new(
            "CAD_ASSEMBLY_LIMIT",
            "/parts",
            format!("An assembly has at most {PART_LIMIT} part definitions."),
        )
        .with_params(json!({"reason": "parts", "count": parts, "limit": PART_LIMIT})));
    }
    let bodies: usize = map["instances"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| facts[x["part"].as_str().unwrap()].live.len())
        .sum();
    if bodies > ASSEMBLY_BODY_LIMIT {
        return Err(Error::new(
            "CAD_ASSEMBLY_LIMIT",
            "/instances",
            format!("An assembly has at most {ASSEMBLY_BODY_LIMIT} bodies over all instances."),
        )
        .with_params(json!({"reason": "bodies", "count": bodies, "limit": ASSEMBLY_BODY_LIMIT})));
    }
    Ok(())
}
/// The body entries and interfaces of an assembly (version 13 section 7): a body entry names
/// `<instance>:<body>` or `<part definition>:<body>`, told apart by the list that holds the ID; an
/// interface names two instance bodies. The checks of version 6 section 4 follow, in their order.
fn check_assembly_bodies(
    map: &Map<String, Value>,
    scale: f64,
    facts: &HashMap<String, BodyFacts>,
    part_of: &HashMap<&str, &str>,
) -> Result<()> {
    for (i, m) in map["materials"].as_array().unwrap().iter().enumerate() {
        if !in_bounds("thermal_conductivity", m["thermal_conductivity"].as_f64().unwrap()) {
            return Err(range(
                format!("/materials/{i}/thermal_conductivity"),
                "Thermal conductivity must be above 0 and at most 100000 W/(m·K).",
            ));
        }
        for (k, message) in PROPERTY_RANGES {
            match m.get(k) {
                Some(t) if t.is_object() => check_table_ranges(t, &format!("/materials/{i}/{k}"), k, message)?,
                Some(v) => {
                    if !in_bounds(k, v.as_f64().unwrap()) {
                        return Err(range(format!("/materials/{i}/{k}"), message));
                    }
                }
                None => {}
            }
        }
    }
    let materials: HashSet<&str> = map["materials"].as_array().unwrap().iter().map(|m| m["id"].as_str().unwrap()).collect();
    let live = |text: &str, q: &str, field: &str, instances_only: bool| -> Result<()> {
        let (owner, body) = qualified(text);
        let part = owner.and_then(|o| {
            part_of.get(o).copied().or_else(|| (!instances_only && facts.contains_key(o)).then_some(o))
        });
        let Some(part) = part else {
            return Err(Error::new(
                "CAD_ID_UNKNOWN",
                format!("{q}{field}"),
                format!("{text:?} names no instance{}.", if instances_only { "" } else { " or part definition" }),
            ));
        };
        let f = &facts[part];
        if !f.made.contains(body) {
            return Err(Error::new(
                "CAD_ID_UNKNOWN",
                format!("{q}{field}"),
                format!("No feature of {part} makes the body {body:?}."),
            ));
        }
        if let Some(by) = f.consumed.get(body) {
            return Err(Error::new("CAD_FEATURE_ORDER", q, format!("The body {text} was consumed by {by}."))
                .with_params(json!({"body": text, "consumed_by": by})));
        }
        Ok(())
    };
    let mut entries = HashSet::new();
    for (i, b) in map["bodies"].as_array().unwrap().iter().enumerate() {
        let q = format!("/bodies/{i}");
        let body = b["body"].as_str().unwrap();
        live(body, &q, "/body", false)?;
        if entries.contains(body) {
            return Err(Error::new("CAD_SCHEMA", q, format!("The body {body} has two entries.")));
        }
        if !BODY_FIELDS.iter().any(|k| b.get(*k).is_some()) {
            return Err(Error::new("CAD_SCHEMA", q, "A body entry sets a material, a heat source density or a mesh size."));
        }
        entries.insert(body);
        if let Some(m) = b.get("material").and_then(Value::as_str) {
            if !materials.contains(m) {
                return Err(Error::new("CAD_ID_UNKNOWN", format!("{q}/material"), format!("The material {m:?} does not exist.")));
            }
        }
        if let Some(v) = b.get("heat_source_density").and_then(Value::as_f64) {
            if !in_bounds("heat_source_density", v) {
                return Err(range(format!("{q}/heat_source_density"), "A heat source density must be between 0 and 10^12 W/m³."));
            }
        }
        if let Some(v) = b.get("mesh_size").and_then(Value::as_f64) {
            length(v, scale, format!("{q}/mesh_size"))?;
        }
    }
    let mut pairs = HashSet::new();
    for (i, x) in map["interfaces"].as_array().unwrap().iter().enumerate() {
        let q = format!("/interfaces/{i}");
        let names: Vec<&str> = x["bodies"].as_array().unwrap().iter().map(|b| b.as_str().unwrap()).collect();
        for (k, body) in names.iter().enumerate() {
            live(body, &q, &format!("/bodies/{k}"), true)?;
        }
        let mut key = names.clone();
        key.sort_unstable();
        if names[0] == names[1] || !pairs.insert(key.join("|")) {
            return Err(Error::new("CAD_SCHEMA", q, "An interface names two different bodies, and a pair once."));
        }
    }
    Ok(())
}
fn unknown(path: String) -> Error {
    Error::new(
        "CAD_ID_UNKNOWN",
        path,
        "A CAD entry refers to an ID that does not exist.",
    )
}

/// The command index that first defines each sketch, feature, created body and sketch line.
#[derive(Default)]
struct Definitions<'a> {
    sketches: HashMap<&'a str, usize>,
    features: HashMap<&'a str, usize>,
    bodies: HashMap<&'a str, usize>,
    lines: HashMap<&'a str, usize>,
}
fn definitions(commands: &[Value]) -> Definitions<'_> {
    fn s(v: &Value) -> &str {
        v.as_str().unwrap_or_default()
    }
    let mut d = Definitions::default();
    for (i, c) in commands.iter().enumerate() {
        match s(&c["op"]) {
            "sketch" => {
                d.sketches.entry(s(&c["id"])).or_insert(i);
                for l in c["lines"].as_array().into_iter().flatten() {
                    d.lines.entry(s(&l["id"])).or_insert(i);
                }
            }
            "split_side" | "set_dimension" => {}
            _ => {
                d.features.entry(s(&c["id"])).or_insert(i);
                if creates_body(c) {
                    d.bodies.entry(s(&c["body"])).or_insert(i);
                }
            }
        }
    }
    d
}

/// The references between commands, and the sketch contents (version 5 sections 4-6). Returns the
/// consumed bodies, each with the boolean that consumed it.
fn check_features(
    map: &Map<String, Value>,
    scale: f64,
    grammar: u64,
) -> Result<HashMap<String, String>> {
    let v5 = grammar >= 5;
    let commands = map["commands"].as_array().unwrap();
    let defs = definitions(commands);
    let planes: HashMap<&str, &Value> = map["workplanes"]
        .as_array()
        .unwrap()
        .iter()
        .map(|w| (w["id"].as_str().unwrap(), w))
        .collect();
    let mut used = HashSet::new();
    let files: HashSet<&str> = map
        .get("files")
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
        .map(|f| f["id"].as_str().unwrap_or_default())
        .collect();
    // Bodies that an earlier boolean consumed, with the boolean (contract section 6).
    let mut consumed: HashMap<&str, &str> = HashMap::new();
    let alive = |consumed: &HashMap<&str, &str>, body: &str, i: usize, path: &str| -> Result<()> {
        match consumed.get(body) {
            Some(by) => Err(Error::new(
                "CAD_FEATURE_ORDER",
                path,
                format!("Command {i} names {body:?}, which {by} consumed."),
            )
            .with_params(json!({"body": body, "consumed_by": by}))),
            None => Ok(()),
        }
    };
    // A name defined by a later command is out of order; a name defined nowhere is unknown.
    let earlier =
        |table: &HashMap<&str, usize>, id: &str, i: usize, path: &str, field: &str| -> Result<()> {
            match table.get(id) {
                Some(at) if *at < i => Ok(()),
                Some(_) if v5 => Err(Error::new(
                    "CAD_FEATURE_ORDER",
                    path,
                    format!("Command {i} refers to {id:?}, which a later command defines."),
                )),
                _ => Err(unknown(format!("{path}{field}"))),
            }
        };
    // A named face belongs to an earlier feature; whether it resolves is the worker's (version 7
    // section 6).
    let face_order = |r: &str, i: usize, path: &str| -> Result<()> {
        let feature = reference_feature(r);
        if defs.features.get(feature).is_some_and(|at| *at >= i) {
            return Err(Error::new(
                "CAD_FEATURE_ORDER",
                path,
                format!("Command {i} names a face of {feature}, which a later command makes."),
            ));
        }
        Ok(())
    };
    // A plane: built in, or a workplane whose face belongs to an earlier feature (version 8 section 3).
    let plane_order = |name: &str, i: usize, path: &str, field: &str| -> Result<()> {
        if matches!(name, "XY" | "YZ" | "ZX") {
            return Ok(());
        }
        let w = planes.get(name).ok_or_else(|| {
            Error::new(
                "CAD_ID_UNKNOWN",
                format!("{path}{field}"),
                format!("The plane {name:?} does not exist."),
            )
        })?;
        match w.get("on_face").and_then(Value::as_str) {
            Some(face) => face_order(face, i, path),
            None => Ok(()),
        }
    };
    let direction_order = |d: &Value, i: usize, path: &str, field: &str| -> Result<()> {
        match d.get("face").and_then(Value::as_str) {
            Some(face) => face_order(face, i, path),
            None => plane_order(d["plane"].as_str().unwrap(), i, path, &format!("{field}/plane")),
        }
    };
    // Any command may be named by a pattern; one it cannot repeat is refused by its kind.
    let mut command_at: HashMap<&str, usize> = HashMap::new();
    for (i, c) in commands.iter().enumerate() {
        if let Some(id) = c.get("id").and_then(Value::as_str) {
            command_at.entry(id).or_insert(i);
        }
    }
    let mut applications: u64 = 0;
    // The sketches whose sides make a sweep's or loft's walls (version 9 section 4: no split side).
    let mut profiles: HashMap<&str, &str> = HashMap::new();
    for c in commands {
        let id = c["id"].as_str().unwrap_or_default();
        match c["op"].as_str() {
            Some("sweep") => {
                if let Some(sk) = c["sketch"].as_str() {
                    profiles.insert(sk, id);
                }
            }
            Some("loft") => {
                if let Some(sk) = c["sections"][0]["sketch"].as_str() {
                    profiles.insert(sk, id);
                }
            }
            _ => {}
        }
    }
    for (i, c) in commands.iter().enumerate() {
        let path = format!("/commands/{i}");
        let s = |k: &str| c[k].as_str().unwrap_or_default();
        match s("op") {
            "sketch" => {
                let plane = s("plane");
                if !matches!(plane, "XY" | "YZ" | "ZX") {
                    let w = planes
                        .get(plane)
                        .ok_or_else(|| unknown(format!("{path}/plane")))?;
                    if let (true, Some(face)) = (v5, w.get("on_face").and_then(Value::as_str)) {
                        let feature = reference_feature(face);
                        if defs.features.get(feature).is_some_and(|at| *at >= i) {
                            return Err(Error::new(
                                "CAD_FEATURE_ORDER",
                                path,
                                format!("The sketch lies on a face of {feature}, which a later command makes."),
                            ));
                        }
                    }
                }
                check_sketch(c, &path, scale)?;
            }
            op @ ("extrude" | "revolve" | "hole") => {
                let sketch = s("sketch");
                earlier(&defs.sketches, sketch, i, &path, "/sketch")?;
                if v5 && used.contains(sketch) {
                    return Err(Error::new(
                        "CAD_SKETCH_REUSED",
                        path,
                        format!("Sketch {sketch} is used by two features."),
                    ));
                }
                used.insert(sketch);
                if !creates_body(c) {
                    earlier(&defs.bodies, s("body"), i, &path, "/body")?;
                    alive(&consumed, s("body"), i, &path)?;
                }
                if op == "extrude" {
                    length(c["depth"].as_f64().unwrap(), scale, format!("{path}/depth"))?;
                }
                if op == "revolve" {
                    let axis = s("axis");
                    let lines = &commands[defs.sketches[sketch]]["lines"];
                    if !matches!(axis, "x" | "y")
                        && !lines.as_array().unwrap().iter().any(|l| l["id"] == axis)
                    {
                        return Err(unknown(format!("{path}/axis")));
                    }
                    let angle = c["angle"].as_f64().unwrap();
                    if !(angle > 0. && angle <= 360.) {
                        return Err(range(
                            format!("{path}/angle"),
                            "A revolve angle must be above 0 and at most 360 degrees.",
                        ));
                    }
                }
                if op == "hole" {
                    length(c["diameter"].as_f64().unwrap(), scale, format!("{path}/diameter"))?;
                    if let Some(depth) = c["depth"].as_f64() {
                        length(depth, scale, format!("{path}/depth"))?;
                    }
                }
            }
            "boolean" => {
                earlier(&defs.bodies, s("body"), i, &path, "/body")?;
                alive(&consumed, s("body"), i, &path)?;
                let tools = c["tools"].as_array().unwrap();
                for (k, t) in tools.iter().enumerate() {
                    let t = t.as_str().unwrap();
                    earlier(&defs.bodies, t, i, &path, &format!("/tools/{k}"))?;
                    alive(&consumed, t, i, &path)?;
                }
                for t in tools {
                    consumed.insert(t.as_str().unwrap(), c["id"].as_str().unwrap());
                }
            }
            "split_side" => {
                earlier(&defs.lines, s("line"), i, &path, "/line")?;
                let of = commands[defs.lines[s("line")]]["id"].as_str().unwrap_or_default();
                if let Some(feature) = profiles.get(of) {
                    return Err(Error::new(
                        "CAD_SCHEMA",
                        path,
                        format!(
                            "The side {} lies on {of}, the profile of {feature}, which this version does not split.",
                            s("line")
                        ),
                    ));
                }
            }
            op @ ("sweep" | "loft") => {
                // Every sketch a sweep or loft names is before it and used by this feature only.
                let mut sketch_of = |id: &'_ str, field: &str| -> Result<&Value> {
                    earlier(&defs.sketches, id, i, &path, field)?;
                    if used.contains(id) {
                        return Err(Error::new(
                            "CAD_SKETCH_REUSED",
                            path.clone(),
                            format!("Sketch {id} is used by two features."),
                        ));
                    }
                    used.insert(defs.sketches.get_key_value(id).unwrap().0);
                    Ok(&commands[defs.sketches[id]])
                };
                if op == "sweep" {
                    sketch_of(s("sketch"), "/sketch")?;
                }
                if !creates_body(c) {
                    earlier(&defs.bodies, s("body"), i, &path, "/body")?;
                    alive(&consumed, s("body"), i, &path)?;
                }
                if op == "sweep" {
                    let p = &c["path"];
                    if let Some(sketch) = p.get("sketch").and_then(Value::as_str) {
                        let sk = sketch_of(sketch, "/path/sketch")?;
                        if let Some(mut problem) = path_chain(sk) {
                            let cause = problem["cause"].as_str().unwrap_or_default().to_string();
                            problem["reason"] = json!("path");
                            let mut params = Map::new();
                            params.insert("reason".into(), json!("path"));
                            for (k, v) in problem.as_object().unwrap() {
                                if k != "reason" {
                                    params.insert(k.clone(), v.clone());
                                }
                            }
                            return Err(Error::new(
                                "CAD_SWEEP",
                                format!("{path}/path"),
                                format!("The path sketch {sketch} is not one open chain of lines and arcs ({cause})."),
                            )
                            .with_params(Value::Object(params)));
                        }
                    } else {
                        direction_order(&p["axis"], i, &path, "/path/axis")?;
                        size(
                            p["pitch"].as_f64().unwrap(),
                            scale,
                            format!("{path}/path/pitch"),
                            "A helix pitch must be between 0.001 and 1000 mm.",
                        )?;
                        let turns = p["turns"].as_f64().unwrap();
                        if !(0.1..=20.).contains(&turns) {
                            return Err(range(format!("{path}/path/turns"), "A helix makes 0.1 to 20 turns."));
                        }
                    }
                }
                if op == "loft" {
                    for (j, x) in c["sections"].as_array().unwrap().iter().enumerate() {
                        let sketch = x["sketch"].as_str().unwrap();
                        let loops = closed_loops(sketch_of(sketch, &format!("/sections/{j}/sketch"))?);
                        if loops != 1 {
                            return Err(Error::new(
                                "CAD_LOFT",
                                format!("{path}/sections/{j}"),
                                format!("The section {sketch} has {loops} closed loops; a section has one."),
                            )
                            .with_params(json!({"reason": "section", "sketch": sketch,
                                "cause": if loops == 0 { "none" } else { "several" }})));
                        }
                    }
                }
            }
            "import" => {
                if !files.contains(s("file")) {
                    return Err(Error::new(
                        "CAD_ID_UNKNOWN",
                        format!("{path}/file"),
                        format!("The file {:?} does not exist.", s("file")),
                    ));
                }
            }
            op @ ("fillet" | "chamfer" | "offset_faces" | "delete_faces") => {
                earlier(&defs.bodies, s("body"), i, &path, "/body")?;
                alive(&consumed, s("body"), i, &path)?;
                // A named face belongs to an earlier feature; whether it resolves is the worker's.
                let refs: Vec<&str> = if matches!(op, "fillet" | "chamfer") {
                    c["edges"]
                        .as_array()
                        .unwrap()
                        .iter()
                        .flat_map(|e| e["faces"].as_array().unwrap().iter())
                        .map(|f| f.as_str().unwrap())
                        .collect()
                } else {
                    c["faces"]
                        .as_array()
                        .unwrap()
                        .iter()
                        .map(|f| f.as_str().unwrap())
                        .collect()
                };
                for r in refs {
                    face_order(r, i, &path)?;
                }
                match op {
                    "fillet" => blend(c["radius"].as_f64().unwrap(), scale, format!("{path}/radius"))?,
                    "chamfer" | "offset_faces" => blend(
                        c["distance"].as_f64().unwrap().abs(),
                        scale,
                        format!("{path}/distance"),
                    )?,
                    _ => {}
                }
            }
            op @ ("shell" | "draft") => {
                earlier(&defs.bodies, s("body"), i, &path, "/body")?;
                alive(&consumed, s("body"), i, &path)?;
                let faces = if op == "shell" { &c["open"] } else { &c["faces"] };
                for r in faces.as_array().unwrap() {
                    face_order(r.as_str().unwrap(), i, &path)?;
                }
                if op == "shell" {
                    size(
                        c["thickness"].as_f64().unwrap(),
                        scale,
                        format!("{path}/thickness"),
                        "A shell thickness must be between 0.001 and 1000 mm.",
                    )?;
                } else {
                    plane_order(s("neutral"), i, &path, "/neutral")?;
                    let angle = c["angle"].as_f64().unwrap();
                    if !(0.1..=45.).contains(&angle) {
                        return Err(range(
                            format!("{path}/angle"),
                            "A draft angle must be between 0.1 and 45 degrees.",
                        ));
                    }
                }
            }
            "pattern" => {
                earlier(&defs.bodies, s("body"), i, &path, "/body")?;
                alive(&consumed, s("body"), i, &path)?;
                let features = c["features"].as_array().unwrap();
                for (k, id) in features.iter().enumerate() {
                    let id = id.as_str().unwrap();
                    earlier(&command_at, id, i, &path, &format!("/features/{k}"))?;
                    let f = &commands[command_at[id]];
                    let cause = if !matches!(f["op"].as_str(), Some("extrude" | "revolve" | "hole")) {
                        Some("kind")
                    } else if creates_body(f) {
                        Some("new")
                    } else if f["body"] != c["body"] {
                        Some("body")
                    } else {
                        None
                    };
                    if let Some(cause) = cause {
                        return Err(Error::new(
                            "CAD_PATTERN",
                            path,
                            format!("The pattern {} cannot repeat {id} ({cause}).", s("id")),
                        )
                        .with_params(json!({"reason": "feature", "feature": id, "cause": cause})));
                    }
                }
                let kind = s("kind");
                if kind == "linear" {
                    direction_order(&c["direction"], i, &path, "/direction")?;
                    size(
                        c["spacing"].as_f64().unwrap(),
                        scale,
                        format!("{path}/spacing"),
                        "A pattern spacing must be between 0.001 and 1000 mm.",
                    )?;
                }
                if kind == "circular" {
                    direction_order(&c["axis"], i, &path, "/axis")?;
                    let angle = c["angle"].as_f64().unwrap();
                    if !(1.0..=360.).contains(&angle) {
                        return Err(range(
                            format!("{path}/angle"),
                            "A circular pattern angle must be between 1 and 360 degrees.",
                        ));
                    }
                }
                if kind == "mirror" {
                    plane_order(s("plane"), i, &path, "/plane")?;
                }
                let count = if kind == "mirror" {
                    2
                } else {
                    let n = c["count"].as_f64().unwrap();
                    if !(n.fract() == 0. && (2. ..=64.).contains(&n)) {
                        return Err(range(
                            format!("{path}/count"),
                            "A pattern count must be a whole number from 2 to 64.",
                        ));
                    }
                    n as u64
                };
                applications += (count - 1) * features.len() as u64;
                if applications > PATTERN_LIMIT {
                    return Err(Error::new(
                        "CAD_PATTERN",
                        path,
                        format!(
                            "The patterns make {applications} feature applications, more than {PATTERN_LIMIT}."
                        ),
                    )
                    .with_params(json!({"reason": "limit", "applications": applications, "limit": PATTERN_LIMIT})));
                }
            }
            // version 16 section 5: an edit of an earlier body in place
            op @ ("repair" | "defeature") => {
                earlier(&defs.bodies, s("body"), i, &path, "/body")?;
                alive(&consumed, s("body"), i, &path)?;
                if op == "repair" {
                    let gap = c["gap_mm"].as_f64().unwrap_or(f64::NAN);
                    if !(gap > 0. && gap <= GAP_LIMIT_MM) {
                        return Err(range(format!("{path}/gap_mm"), "A repair gap must be above 0 and at most 1 mm."));
                    }
                    for k in ["short_edge_mm", "sliver_mm"] {
                        if c.get(k).is_some_and(|v| !(v.as_f64().unwrap_or(f64::NAN) >= 0.)) {
                            return Err(range(format!("{path}/{k}"), &format!("A repair's {k} must be at least 0 mm.")));
                        }
                    }
                } else {
                    for k in DEFEATURE_SIZES {
                        if c.get(k).is_some_and(|v| !(v.as_f64().unwrap_or(f64::NAN) > 0.)) {
                            return Err(range(format!("{path}/{k}"), &format!("A defeature's {k} must be above 0 mm.")));
                        }
                    }
                    for r in c.get("keep").and_then(Value::as_array).into_iter().flatten() {
                        face_order(r.as_str().unwrap_or_default(), i, &path)?;
                    }
                }
            }
            // version 16 section 6.1: the bodies before it that it is built around, and its margin's lengths
            "enclosure" => {
                if c["around"] == "all" {
                    if !defs.bodies.iter().any(|(b, at)| *at < i && !consumed.contains_key(b)) {
                        return Err(Error::new(
                            "CAD_ENCLOSURE",
                            path,
                            "There is no body before the enclosure to build it around.",
                        )
                        .with_params(json!({"reason": "empty"})));
                    }
                } else {
                    let around = c["around"].as_array().unwrap();
                    for (k, b) in around.iter().enumerate() {
                        let b = b.as_str().unwrap_or_default();
                        earlier(&defs.bodies, b, i, &path, &format!("/around/{k}"))?;
                        alive(&consumed, b, i, &path)?;
                    }
                    if around.is_empty() {
                        return Err(Error::new("CAD_ENCLOSURE", path, "An enclosure is built around at least one body.")
                            .with_params(json!({"reason": "empty"})));
                    }
                }
                for (value, q) in margin_lengths(&c["margin"], &format!("{path}/margin")) {
                    let mm = value * scale;
                    if !(value >= 0. && mm <= MARGIN_LIMIT_MM) {
                        return Err(range(q, "An enclosure margin must be between 0 and 1000000 mm.").with_params(
                            json!({"value": value, "value_mm": mm, "limit_mm": if value < 0. { 0. } else { MARGIN_LIMIT_MM }}),
                        ));
                    }
                }
            }
            // version 16 section 6.2: the void of an earlier body
            "cavity" => {
                earlier(&defs.bodies, s("from"), i, &path, "/from")?;
                alive(&consumed, s("from"), i, &path)?;
            }
            _ => {}
        }
    }
    Ok(consumed
        .into_iter()
        .map(|(b, by)| (b.to_string(), by.to_string()))
        .collect())
}

/// A sketch refers only to its own entities, with values within their bounds.
fn check_sketch(c: &Value, path: &str, scale: f64) -> Result<()> {
    let ids = |k: &str| -> HashSet<&str> {
        c.get(k)
            .and_then(Value::as_array)
            .into_iter()
            .flatten()
            .map(|x| x["id"].as_str().unwrap())
            .collect()
    };
    let points = ids("points");
    let lines = ids("lines");
    let round: HashSet<&str> = ids("arcs").union(&ids("circles")).copied().collect();
    let curves: HashSet<&str> = lines.union(&round).copied().collect();
    let ends: HashSet<&str> = points.union(&lines).copied().collect();
    let own = |set: &HashSet<&str>, v: &Value, at: String| -> Result<()> {
        if set.contains(v.as_str().unwrap()) {
            Ok(())
        } else {
            Err(unknown(at))
        }
    };
    let items = |k: &str| c.get(k).and_then(Value::as_array).into_iter().flatten();
    for (j, p) in items("points").enumerate() {
        if p["xy"]
            .as_array()
            .unwrap()
            .iter()
            .any(|v| (v.as_f64().unwrap() * scale).abs() > 1e6)
        {
            return Err(range(
                format!("{path}/points/{j}/xy"),
                "Sketch point out of bounds",
            ));
        }
    }
    for (name, keys) in [
        ("lines", &["start", "end"][..]),
        ("arcs", &["center", "start", "end"][..]),
        ("circles", &["center"][..]),
    ] {
        for (j, x) in items(name).enumerate() {
            for k in keys {
                own(&points, &x[*k], format!("{path}/{name}/{j}/{k}"))?;
            }
            if name == "circles" {
                length(x["r"].as_f64().unwrap(), scale, format!("{path}/circles/{j}/r"))?;
            }
        }
    }
    for (j, r) in items("constraints").enumerate() {
        let q = format!("{path}/constraints/{j}");
        let kind = r["kind"].as_str().unwrap();
        for (k, set) in [("point", &points), ("from", &points), ("to", &ends), ("line", &lines)] {
            if let Some(x) = r.get(k) {
                own(set, x, format!("{q}/{k}"))?;
            }
        }
        if let Some(x) = r.get("curve") {
            own(if kind == "point_on" { &curves } else { &round }, x, format!("{q}/curve"))?;
        }
        for (k, set) in [("points", &points), ("lines", &lines)] {
            for (n, x) in r.get(k).and_then(Value::as_array).into_iter().flatten().enumerate() {
                own(set, x, format!("{q}/{k}/{n}"))?;
            }
        }
        if let Some(pair) = r.get("curves").and_then(Value::as_array) {
            let set = if kind == "concentric" { &round } else { &curves };
            for (n, x) in pair.iter().enumerate() {
                own(set, x, format!("{q}/curves/{n}"))?;
            }
            let straight = pair
                .iter()
                .filter(|x| lines.contains(x.as_str().unwrap()))
                .count();
            if (kind == "equal" && straight == 1) || (kind == "tangent" && straight == 2) {
                return Err(Error::new(
                    "CAD_SCHEMA",
                    format!("{q}/curves"),
                    format!("A {kind} constraint cannot join these two curves."),
                ));
            }
        }
        let value = r.get("value").and_then(Value::as_f64);
        if LENGTH_KINDS.contains(&kind) {
            length(value.unwrap(), scale, format!("{q}/value"))?;
        }
        if kind == "coordinate" && (value.unwrap() * scale).abs() > 1e6 {
            return Err(range(format!("{q}/value"), "Sketch point out of bounds"));
        }
        if kind == "angle" && !(value.unwrap() > 0. && value.unwrap() < 180.) {
            return Err(range(
                format!("{q}/value"),
                "An angle constraint must lie strictly between 0 and 180 degrees.",
            ));
        }
    }
    Ok(())
}

/// Read a document of version 1-10 as a checked version 10 document.
/// [`read`], with the key of the state after each command of a part document: the SHA-256 of
/// the worker's sources (taken when it was built), the document's version, unit, workplanes and
/// files (by ID, SHA-256 and size; the text's hash is checked against it) and its commands up to
/// and including that one, each as JSON with its keys in order. Two documents that agree on all of
/// that make the same state after that command. No keys (an empty list) without a cache to keep
/// results in (`OPENPHYSICS_CAD_STEP_CACHE`), for an assembly, or for a worker built without its
/// sources' hash. Then the keys of the document's geometry (`mesh_input::keys`).
pub fn read_keyed(raw: &[u8]) -> Result<(Document, Vec<String>, Option<crate::mesh_input::Keys>)> {
    let value = upgrade(raw)?;
    let keys = step_keys(&value);
    let geometry = crate::mesh_input::keys(&value);
    let doc = serde_json::from_value(value).map_err(|e| {
        Error::new(
            "CAD_SCHEMA",
            "",
            format!("The CAD document has a wrongly typed entry: {e}"),
        )
    })?;
    Ok((doc, keys, geometry))
}

fn step_keys(doc: &Value) -> Vec<String> {
    use sha2::{Digest, Sha256};
    let Some(sources) = option_env!("OPENPHYSICS_CAD_WORKER_SOURCES") else { return Vec::new() };
    if std::env::var_os("OPENPHYSICS_CAD_STEP_CACHE").is_none() || doc.get("kind").and_then(Value::as_str) == Some("assembly") {
        return Vec::new();
    }
    let Some(commands) = doc.get("commands").and_then(Value::as_array) else { return Vec::new() };
    let files: Vec<Value> = doc
        .get("files")
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
        .map(|f| json!({"id": f.get("id"), "sha256": f.get("sha256"), "bytes": f.get("bytes")}))
        .collect();
    let head = json!({"worker": sources, "revision": env!("SOLIDCRAFT_REVISION"), "version": doc.get("version"),
        "unit": doc.get("unit"), "workplanes": doc.get("workplanes"), "files": files});
    let mut hash = Sha256::new();
    hash.update(head.to_string().as_bytes());
    commands
        .iter()
        .map(|c| {
            hash.update(b"\n");
            hash.update(c.to_string().as_bytes());
            hash.clone().finalize().iter().map(|b| format!("{b:02x}")).collect()
        })
        .collect()
}

pub fn read(raw: &[u8]) -> Result<Document> {
    serde_json::from_value(upgrade(raw)?).map_err(|e| {
        Error::new(
            "CAD_SCHEMA",
            "",
            format!("The CAD document has a wrongly typed entry: {e}"),
        )
    })
}
/// A document of version 1-13, checked and upgraded to version 13, as JSON (version 13 section 12).
pub fn upgrade(raw: &[u8]) -> Result<Value> {
    // the key order of the objects whose order the grammar fixes, for the checks of this read only
    let mut orders = HashMap::new();
    let mut de = serde_json::Deserializer::from_slice(raw);
    let _ = serde::de::DeserializeSeed::deserialize(Orders { path: String::new(), out: &mut orders }, &mut de);
    KEY_ORDERS.with(|k| *k.borrow_mut() = orders);
    let out = upgrade_value(raw);
    KEY_ORDERS.with(|k| k.borrow_mut().clear());
    out
}
fn upgrade_value(raw: &[u8]) -> Result<Value> {
    let value: Value = serde_json::from_slice(raw).map_err(|e| {
        Error::new(
            "CAD_SCHEMA",
            "",
            format!("The CAD document is not valid JSON: {e}"),
        )
    })?;
    if value.get("format").and_then(Value::as_str) != Some("openphysics-cad") {
        return Err(schema("/format"));
    }
    let version = &value["version"];
    let doc = match version.as_u64() {
        Some(v) if v > VERSION => {
            return Err(Error::new(
                "CAD_VERSION_NEWER",
                "/version",
                format!(
                    "This CAD document is version {v}, newer than this Studio reads (version {VERSION}). Open it in a newer Studio."
                ),
            ));
        }
        Some(1..=3) => upgrade_v16(&upgrade_v15(&upgrade_v14(&upgrade_v13(&upgrade_v12(&upgrade_v11(&upgrade_v10(&upgrade_v9(&upgrade_v8(&upgrade_v7(&upgrade_v6(&upgrade_v5(&upgrade_v4(&upgrade_legacy(&value)?))))))))))))),
        Some(4) => {
            validate(&value, 4)?;
            upgrade_v16(&upgrade_v15(&upgrade_v14(&upgrade_v13(&upgrade_v12(&upgrade_v11(&upgrade_v10(&upgrade_v9(&upgrade_v8(&upgrade_v7(&upgrade_v6(&upgrade_v5(&upgrade_v4(&value)))))))))))))
        }
        Some(5) => {
            validate(&value, 5)?;
            upgrade_v16(&upgrade_v15(&upgrade_v14(&upgrade_v13(&upgrade_v12(&upgrade_v11(&upgrade_v10(&upgrade_v9(&upgrade_v8(&upgrade_v7(&upgrade_v6(&upgrade_v5(&value))))))))))))
        }
        Some(6) => {
            validate(&value, 6)?;
            upgrade_v16(&upgrade_v15(&upgrade_v14(&upgrade_v13(&upgrade_v12(&upgrade_v11(&upgrade_v10(&upgrade_v9(&upgrade_v8(&upgrade_v7(&upgrade_v6(&value)))))))))))
        }
        Some(7) => {
            validate(&value, 7)?;
            upgrade_v16(&upgrade_v15(&upgrade_v14(&upgrade_v13(&upgrade_v12(&upgrade_v11(&upgrade_v10(&upgrade_v9(&upgrade_v8(&upgrade_v7(&value))))))))))
        }
        Some(8) => {
            validate(&value, 8)?;
            upgrade_v16(&upgrade_v15(&upgrade_v14(&upgrade_v13(&upgrade_v12(&upgrade_v11(&upgrade_v10(&upgrade_v9(&upgrade_v8(&value)))))))))
        }
        Some(9) => {
            validate(&value, 9)?;
            upgrade_v16(&upgrade_v15(&upgrade_v14(&upgrade_v13(&upgrade_v12(&upgrade_v11(&upgrade_v10(&upgrade_v9(&value))))))))
        }
        Some(10) => {
            validate(&value, 10)?;
            upgrade_v16(&upgrade_v15(&upgrade_v14(&upgrade_v13(&upgrade_v12(&upgrade_v11(&upgrade_v10(&value)))))))
        }
        Some(11) => {
            validate(&value, 11)?;
            upgrade_v16(&upgrade_v15(&upgrade_v14(&upgrade_v13(&upgrade_v12(&upgrade_v11(&value))))))
        }
        Some(12) => {
            validate(&value, 12)?;
            upgrade_v16(&upgrade_v15(&upgrade_v14(&upgrade_v13(&upgrade_v12(&value)))))
        }
        Some(13) => {
            validate(&value, 13)?;
            upgrade_v16(&upgrade_v15(&upgrade_v14(&upgrade_v13(&value))))
        }
        Some(14) => {
            validate(&value, 14)?;
            upgrade_v16(&upgrade_v15(&upgrade_v14(&value)))
        }
        Some(15) => {
            validate(&value, 15)?;
            upgrade_v16(&upgrade_v15(&value))
        }
        Some(16) => {
            validate(&value, 16)?;
            upgrade_v16(&value)
        }
        Some(VERSION) => value,
        _ => {
            return Err(Error::new(
                "CAD_VERSION",
                "/version",
                "Unsupported CAD document version",
            ));
        }
    };
    validate(&doc, VERSION)?;
    Ok(doc)
}

/// Where an object lies in a document: it decides the order of its keys.
#[derive(Clone, Copy)]
enum Place {
    Top,
    File,
    Edge,
    Direction,
    Path,
    Section,
    Margin,
    Workplane,
    Command,
    Point,
    Line,
    Arc,
    Circle,
    Rule,
    Material,
    Body,
    Interface,
    Condition,
    Unresolved,
    Study,
    Time,
    Parameter,
    Part,
    Instance,
    Placement,
    Rotation,
    Constraint,
    Coupling,
    MeshSettings,
    Other,
}
/// The keys of an object in the order a writer uses (version 6 section 1, and version 5 for the
/// commands and their entities); keys not listed follow in sorted order.
fn key_order(place: Place, map: &Map<String, Value>) -> Vec<&'static str> {
    let s = |k: &str| map.get(k).and_then(Value::as_str).unwrap_or("");
    match place {
        Place::Top if s("kind") == "assembly" => TOP_ASSEMBLY_WRITTEN.to_vec(),
        Place::Top => {
            // version 13 section 1: a part document's optional kind follows the version
            let mut keys = TOP10.to_vec();
            keys.insert(2, "kind");
            keys
        }
        Place::Part => PART_KEYS.to_vec(),
        Place::Instance => vec!["id", "name", "part", "source", "placement"],
        Place::Placement => vec!["translation", "rotation"],
        Place::Rotation => vec!["axis", "angle"],
        Place::Constraint => vec!["id", "kind", "instance", "faces", "offset", "unresolved"],
        Place::File => vec!["id", "name", "sha256", "bytes", "text"],
        Place::Edge => vec!["id", "faces"],
        Place::Workplane if map.contains_key("on_face") => vec!["id", "on_face", "offset"],
        Place::Workplane => vec!["id", "origin", "x_axis", "normal"],
        Place::Command if s("op") == "pattern" => pattern_keys(s("kind")).unwrap_or(&[]).to_vec(),
        Place::Path if map.contains_key("sketch") => vec!["sketch"],
        Place::Path => vec!["axis", "pitch", "turns", "hand"],
        Place::Section => vec!["sketch"],
        // version 16 section 6.1: a cylinder's margin, or a box's per axis
        Place::Margin if map.contains_key("radial") => vec!["radial", "axial"],
        Place::Margin => vec!["x", "y", "z"],
        // version 16 section 4.1: an import's display keys follow its version 7 keys
        Place::Command if s("op") == "import" => {
            let mut keys = op_keys("import", VERSION).unwrap_or(&[]).to_vec();
            keys.extend(import_optional(VERSION));
            keys
        }
        Place::Command => {
            let mut keys = op_keys(s("op"), VERSION).unwrap_or(&[]).to_vec();
            keys.extend_from_slice(op_optional(s("op")));
            keys
        }
        Place::Direction if map.contains_key("face") => vec!["face", "flip"],
        Place::Direction => vec!["plane", "axis", "flip"],
        Place::Point => vec!["id", "xy"],
        Place::Line => vec!["id", "start", "end", "construction"],
        Place::Arc => vec!["id", "center", "start", "end", "construction"],
        Place::Circle => vec!["id", "center", "r", "construction"],
        Place::Rule => rule_keys(s("kind"), 5).unwrap_or(&[]).to_vec(),
        Place::Material => {
            let mut keys = vec!["id", "name", "thermal_conductivity"];
            keys.extend(properties_of(VERSION));
            keys
        }
        Place::Body => vec!["body", "material", "heat_source_density", "mesh_size"],
        Place::Interface => vec!["bodies", "state"],
        Place::Condition => {
            let mut keys = vec!["id", "kind"];
            keys.extend_from_slice(condition_fields(s("kind")).unwrap_or(&[]));
            keys.extend_from_slice(condition_optional(s("kind")));
            keys.extend_from_slice(&["faces", "unresolved"]);
            keys
        }
        Place::Unresolved => vec!["face", "reason", "candidates", "part"],
        Place::Study => vec!["id", "name", "kind", "initial_kelvin", "time", "reference_kelvin", "heat", "study", "parameter", "values", "count", "element_order", "element_shape", "bodies", "acceleration_m_s2", "mesh", "electric_mesh", "heat_mesh", "coupling"],
        // version 14 section 5
        Place::Coupling => vec!["thermoelastic", "tolerance_k", "iterations", "relaxation"],
        // version 15 section 5
        Place::MeshSettings => MESH_SETTING_KEYS.to_vec(),
        Place::Parameter => vec!["kind", "part", "sketch", "constraint", "feature", "material", "condition", "body", "key"],
        Place::Time => vec!["end_s", "steps", "save_every"],
        Place::Other => vec![],
    }
}
/// The place of the values under `key` of an object at `place`.
fn child(place: Place, key: &str) -> Place {
    match (place, key) {
        (Place::Top, "files") => Place::File,
        (Place::Command, "edges") => Place::Edge,
        (Place::Command, "direction" | "axis") => Place::Direction,
        (Place::Command, "path") => Place::Path,
        (Place::Command, "margin") => Place::Margin,
        (Place::Path, "axis") => Place::Direction,
        (Place::Command, "sections") => Place::Section,
        (Place::Top, "workplanes") => Place::Workplane,
        (Place::Top, "commands") => Place::Command,
        (Place::Top, "materials") => Place::Material,
        (Place::Top, "bodies") => Place::Body,
        (Place::Top, "interfaces") => Place::Interface,
        (Place::Top, "conditions") => Place::Condition,
        (Place::Command, "points") => Place::Point,
        (Place::Command, "lines") => Place::Line,
        (Place::Command, "arcs") => Place::Arc,
        (Place::Command, "circles") => Place::Circle,
        (Place::Command, "constraints") => Place::Rule,
        (Place::Condition, "unresolved") => Place::Unresolved,
        (Place::Top, "studies") => Place::Study,
        (Place::Study, "time") => Place::Time,
        (Place::Study, "parameter") => Place::Parameter,
        (Place::Study, "coupling") => Place::Coupling,
        (Place::Study, "mesh" | "electric_mesh" | "heat_mesh") => Place::MeshSettings,
        (Place::Top, "parts") => Place::Part,
        (Place::Part, "files") => Place::File,
        (Place::Part, "workplanes") => Place::Workplane,
        (Place::Part, "commands") => Place::Command,
        (Place::Top, "instances") => Place::Instance,
        (Place::Instance, "placement") => Place::Placement,
        (Place::Placement, "rotation") => Place::Rotation,
        (Place::Top, "constraints") => Place::Constraint,
        (Place::Constraint, "unresolved") => Place::Unresolved,
        _ => Place::Other,
    }
}
fn write_at(out: &mut String, v: &Value, place: Place) {
    match v {
        Value::Object(map) => {
            let listed = key_order(place, map);
            let mut keys: Vec<&str> = listed.iter().copied().filter(|k| map.contains_key(*k)).collect();
            let mut rest: Vec<&str> = map.keys().map(String::as_str).filter(|k| !listed.contains(k)).collect();
            rest.sort_unstable();
            keys.extend(rest);
            out.push('{');
            for (i, k) in keys.iter().enumerate() {
                if i > 0 {
                    out.push(',');
                }
                out.push_str(&Value::from(*k).to_string());
                out.push(':');
                write_at(out, &map[*k], child(place, k));
            }
            out.push('}');
        }
        Value::Array(items) => {
            out.push('[');
            for (i, x) in items.iter().enumerate() {
                if i > 0 {
                    out.push(',');
                }
                write_at(out, x, place);
            }
            out.push(']');
        }
        _ => out.push_str(&v.to_string()),
    }
}
/// A checked document of the current version as compact JSON with every object's keys in the order a writer
/// uses, as Studio writes it; serde_json alone would sort them.
pub fn write(doc: &Value) -> String {
    let mut out = String::new();
    write_at(&mut out, doc, Place::Top);
    out
}


#[cfg(test)]
mod acceleration_tests {
    //! A structural or thermo_structural study's `acceleration_m_s2` (version 16 section 19.1), read by
    //! [`super::upgrade`]: three numbers after the study's `bodies` and before its mesh settings, refused with
    //! CAD_SCHEMA at `/studies/0/acceleration_m_s2` otherwise.
    use serde_json::Value;

    /// The one-body version 16 document of tests/simcase/cad_v16_element_order.json, without studies.
    const BASE: &str = r##"{"format":"openphysics-cad","version":16,"name":"Second-order plate","unit":"mm","next_id":20,"files":[],"workplanes":[],"commands":[{"op":"sketch","id":"sketch1","plane":"XY","points":[{"id":"a","xy":[0.4,-0.2]},{"id":"b","xy":[20.7,0.9]},{"id":"c","xy":[19.4,10.3]},{"id":"d","xy":[-0.5,9.2]}],"lines":[{"id":"bottom","start":"a","end":"b"},{"id":"right","start":"b","end":"c"},{"id":"top","start":"c","end":"d"},{"id":"left","start":"d","end":"a"}],"arcs":[],"circles":[],"constraints":[{"id":"origin","kind":"origin","point":"a"},{"id":"align-bottom","kind":"horizontal","line":"bottom"},{"id":"align-right","kind":"vertical","line":"right"},{"id":"align-top","kind":"horizontal","line":"top"},{"id":"align-left","kind":"vertical","line":"left"},{"id":"width","kind":"length","line":"bottom","value":20},{"id":"height","kind":"length","line":"right","value":10}]},{"op":"extrude","id":"extrude2","sketch":"sketch1","body":"body3","operation":"new","depth":5,"flip":false}],"materials":[{"id":"mat10","name":"Steel","thermal_conductivity":45.0,"density":7850.0,"specific_heat":470.0,"young_modulus":200000000000.0,"poisson_ratio":0.3,"thermal_expansion":1.2e-05}],"bodies":[{"body":"body3","material":"mat10"}],"interfaces":[],"conditions":[{"id":"bc11","kind":"fixed","faces":["body3/extrude2/sketch1/start"],"unresolved":[]},{"id":"bc12","kind":"pressure","pa":1000000.0,"faces":["body3/extrude2/sketch1/end"],"unresolved":[]},{"id":"bc13","kind":"fixed_temperature","kelvin":350.0,"faces":["body3/extrude2/sketch1/start"],"unresolved":[]},{"id":"bc14","kind":"fixed_temperature","kelvin":300.0,"faces":["body3/extrude2/sketch1/end"],"unresolved":[]}],"studies":[]}"##;

    /// The document with one study written as `study` (its keys in that order), at `version`.
    fn read(study: &str, version: u64) -> super::Result<Value> {
        // edited as text, so that every key keeps the place it is written in
        let text = BASE
            .replacen("\"version\":16", &format!("\"version\":{version}"), 1)
            .replacen("\"studies\":[]", &format!("\"studies\":[{study}]"), 1);
        super::upgrade(text.as_bytes())
    }

    fn refused_at(study: &str, version: u64) -> String {
        match read(study, version) {
            Ok(_) => panic!("read: {study}"),
            Err(e) => {
                assert_eq!(e.code, "CAD_SCHEMA", "{study}: {}", e.message);
                e.path.unwrap_or_default()
            }
        }
    }

    const AT: &str = "/studies/0/acceleration_m_s2";
    const HEAD: &str = r#""id":"study9","name":"S","kind":"structural""#;

    #[test]
    fn three_numbers_are_read_back_in_place() {
        let doc = read(&format!(r#"{{{HEAD},"acceleration_m_s2":[0,0,-9.80665]}}"#), 16).unwrap();
        let numbers: Vec<f64> = doc["studies"][0]["acceleration_m_s2"].as_array().unwrap().iter().filter_map(Value::as_f64).collect();
        assert_eq!(numbers, [0.0, 0.0, -9.80665]);
        read(&format!(r#"{{{HEAD},"element_order":2,"bodies":["body3"],"acceleration_m_s2":[0,0,0],"mesh":{{"h_mm":2}}}}"#), 16)
            .unwrap();
        let warm = r#"{"id":"study9","name":"S","kind":"thermo_structural","reference_kelvin":300,"acceleration_m_s2":[1,2,3]}"#;
        read(warm, 16).unwrap();
    }

    #[test]
    fn a_value_that_is_not_three_numbers_is_refused() {
        for value in ["[0,0]", "[0,0,0,0]", "[0,0,true]", "[0,\"0\",0]", "9.80665", "null", "{}", "[0,0,null]"] {
            assert_eq!(refused_at(&format!(r#"{{{HEAD},"acceleration_m_s2":{value}}}"#), 16), AT, "{value}");
        }
    }

    #[test]
    fn the_key_out_of_its_place_is_refused() {
        // before bodies, before element_order, and after the mesh settings
        let before_bodies = format!(r#"{{{HEAD},"acceleration_m_s2":[0,0,-1],"bodies":["body3"]}}"#);
        assert_eq!(refused_at(&before_bodies, 16), AT);
        let before_order = format!(r#"{{{HEAD},"acceleration_m_s2":[0,0,-1],"element_order":2}}"#);
        assert_eq!(refused_at(&before_order, 16), AT);
        let after_mesh = format!(r#"{{{HEAD},"mesh":{{"h_mm":2}},"acceleration_m_s2":[0,0,-1]}}"#);
        assert_eq!(refused_at(&after_mesh, 16), AT);
    }

    #[test]
    fn other_kinds_and_earlier_versions_do_not_take_the_key() {
        let heat = r#"{"id":"study9","name":"S","kind":"transient_heat","initial_kelvin":300,"time":{"end_s":1,"steps":1},"acceleration_m_s2":[0,0,-1]}"#;
        assert!(read(heat, 16).is_err());
        let path = refused_at(&format!(r#"{{{HEAD},"acceleration_m_s2":[0,0,-1]}}"#), 15);
        assert!(path.starts_with("/studies/0"), "{path}");
    }
}

#[cfg(test)]
mod list_limit_tests {
    //! A list over its limit (version 16 section 7): one a user grows says its length and the limit, as Studio's
    //! reader does; a short fixed list is refused as a shape.
    use serde_json::json;

    #[test]
    fn a_grown_list_over_its_limit_says_its_count_and_limit() {
        let long = json!((0..65).collect::<Vec<_>>());
        let e = super::list(&long, "/commands/2/occurrence", 64).unwrap_err();
        assert_eq!((e.code, e.path.as_deref()), ("CAD_SCHEMA", Some("/commands/2/occurrence")));
        assert_eq!(e.params, Some(json!({"count": 65, "limit": 64})));
        let at = json!((0..16).collect::<Vec<_>>());
        assert_eq!(super::list(&at, "/studies", 16).unwrap().len(), 16);
    }

    #[test]
    fn a_short_fixed_list_and_a_non_list_carry_no_params() {
        let e = super::list(&json!([1, 2, 3]), "/p", 2).unwrap_err();
        assert_eq!((e.code, e.params), ("CAD_SCHEMA", None));
        let e = super::list(&json!({"a": 1}), "/commands", 192).unwrap_err();
        assert_eq!((e.code, e.params), ("CAD_SCHEMA", None));
    }
}
