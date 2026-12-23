# CAD document version 11: linear structures and heat to structure

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_document_v11.md)

[Documentation home](../../README.md) · [Experimental workspace](workspace.md#dimensioned-cad-documents) · [Version 10](cad_document_v10.md) · [Version 6](cad_document_v6.md) · [Version 12](cad_document_v12.md)

**Status: contract, implemented.** This page is the contract for the second part of the sixth stage of
Studio CAD (6b): static linear elasticity on every model that version 10 can build, and the one-way
coupling of a heat solve's temperature into it (thermal stress), with the materials, face selections,
meshes, studies and run jobs of version 10. Studio and the CAD worker read and validate version 11 and
upgrade it to the current version. Of the 22 cases registered for it in the
[structure acceptance corpus](cad_structure_acceptance.md), 21 are wired and run; RF8 stays registered
until the rounding floor of section 14 is decided. A later change may amend this page. The amending change must edit this page, its Korean counterpart
and the affected tests together.

Version 11 extends [version 10](cad_document_v10.md). Where this page does not restate a rule, the
version 10 section applies unchanged, and through it versions 9 to 4. Version 11 adds:

- elastic material properties: `young_modulus`, `poisson_ratio` and `thermal_expansion`;
- two study kinds: `structural` (static linear elasticity under the structural conditions) and
  `thermo_structural` (the same, loaded by the thermal strain of a temperature field that a heat solve of
  the same run gives: steady heat, or a named transient heat or Joule study at its end time);
- the **structural** condition category: `fixed`, `displacement`, `symmetry`, `pressure` and `force`;
- the refusal of models that are free to move or turn, and the result record `cad-structural-v1` with
  displacement, von Mises and principal stress fields, reaction sums, a force balance and a work check.

Large deformation, contact between bodies, plasticity, orthotropic materials, body forces (gravity),
loads that vary over a face or in time, dynamics (modes, transients), buckling, two-way coupling
(deformation changing the heat solve) and bolt pretension are not in this version (section 14).

**Why a new version.** Version 10 readers refuse unknown keys at every level. The elastic properties,
the study kinds and the condition kinds are new keys and values, so a version 10 file that used them
would be refused by every version 10 reader in place, and silently changing what version 10 means is
not allowed once it lands (stage 6a lands before 6b). A version 11 file is refused by version 10 readers
with `CAD_VERSION_NEWER`. The upgrade from version 10 changes only the version.

## 1. Document

```json
{
  "format": "openphysics-cad",
  "version": 11,
  "name": "Bracket",
  "unit": "mm",
  "next_id": 14,
  "files": [],
  "workplanes": [],
  "commands": [
    {"op": "sketch", "id": "sketch1", "plane": "XY", "points": [], "lines": [], "arcs": [],
     "circles": [], "constraints": []},
    {"op": "extrude", "id": "extrude2", "sketch": "sketch1", "body": "body3", "operation": "new",
     "depth": 10, "flip": false}
  ],
  "materials": [
    {"id": "mat4", "name": "Aluminium", "thermal_conductivity": 167, "density": 2700,
     "specific_heat": 896, "young_modulus": 69000000000, "poisson_ratio": 0.33,
     "thermal_expansion": 0.0000231}
  ],
  "bodies": [{"body": "body3", "material": "mat4"}],
  "interfaces": [],
  "conditions": [
    {"id": "bc5", "kind": "fixed", "faces": ["body3/extrude2/sketch1/side/left"], "unresolved": []},
    {"id": "bc6", "kind": "force", "fx": 0, "fy": -500, "fz": 0,
     "faces": ["body3/extrude2/sketch1/side/right"], "unresolved": []},
    {"id": "bc7", "kind": "fixed_temperature", "kelvin": 373.15,
     "faces": ["body3/extrude2/sketch1/side/left"], "unresolved": []},
    {"id": "bc8", "kind": "convection", "coefficient": 20, "ambient_kelvin": 293.15,
     "faces": ["body3/extrude2/sketch1/side/top"], "unresolved": []},
    {"id": "bc9", "kind": "symmetry", "faces": ["body3/extrude2/sketch1/start"], "unresolved": []}
  ],
  "studies": [
    {"id": "study10", "name": "Tip load", "kind": "structural"},
    {"id": "study11", "name": "Hot wall", "kind": "thermo_structural", "reference_kelvin": 293.15},
    {"id": "study12", "name": "Warm-up", "kind": "transient_heat", "initial_kelvin": 293.15,
     "time": {"end_s": 120, "steps": 60, "save_every": 10}},
    {"id": "study13", "name": "Stress after warm-up", "kind": "thermo_structural",
     "reference_kelvin": 293.15, "heat": "study12"}
  ]
}
```

The sketch is abbreviated (a 100 × 20 mm rectangle whose sides are `bottom`, `right`, `top` and `left`,
extruded 10 mm). The left face is clamped and held at 373.15 K; a 500 N load pulls the right face down;
the `start` cap lies on the model's plane of symmetry. `study10` solves the tip load; `study11` solves
the steady temperature of the thermal conditions and the stress it causes together with the tip load;
`study13` solves `study12`'s warm-up and the stress of its final temperature.

The keys are written in the order shown. Readers refuse unknown keys at every level, as in version 10.

## 2. Identifiers

Version 10 section 2 applies.

## 3. Units

Version 10 section 3 applies. Physical values are in fixed SI units, except prescribed displacements,
which are lengths in the document unit like every other length. The new fields:

| Field | Unit | Range |
|---|---|---|
| `young_modulus` | Pa | (0, 10¹³] |
| `poisson_ratio` | 1 | [0, 0.5) |
| `thermal_expansion` | 1/K | [−10⁻⁴, 10⁻³] |
| `reference_kelvin` | K | [1, 2000] |
| `dx`, `dy`, `dz` (displacement) | document unit | at most 10⁶ mm in magnitude after conversion; 0 allowed |
| `pa` (pressure) | Pa, positive pushing into the solid | [−10¹⁰, 10¹⁰] |
| `fx`, `fy`, `fz` (force) | N | [−10⁹, 10⁹] |

A unit change scales `dx`, `dy` and `dz` and nothing else of this page. A negative Poisson ratio, which
galerkin accepts, is left out: no registered material needs it, and it hides input errors.

## 4. Materials

`materials` entries take `young_modulus`, `poisson_ratio` and `thermal_expansion` after the version 10
properties, optional and in this order. A structural solve needs `young_modulus` and `poisson_ratio` on
the material of every body; a `thermo_structural` solve also needs `thermal_expansion`, and its heat
solve needs what version 10 says that kind of heat solve needs.

## 5. Studies

Version 11 adds two kinds:

| Kind | Fields after `id`, `name`, `kind` | Solves |
|---|---|---|
| `structural` | — | static linear elasticity under the structural conditions |
| `thermo_structural` | `reference_kelvin`, and optionally `heat` | a heat solve, then static linear elasticity under the structural conditions and the thermal strain `thermal_expansion × (T − reference_kelvin)` |

- `reference_kelvin` is the stress-free temperature of the whole model.
- Without `heat`, the temperature is the steady heat of the thermal conditions (the version 6 solve).
  With `heat`, it names a `transient_heat` or `joule` study of the document, which the run solves first;
  the load is its temperature at `t_end` (transient) or its steady temperature (steady Joule). A `heat`
  that names no such study is `CAD_ID_UNKNOWN` at the field, or `CAD_SCHEMA` when it names a study of
  another kind. A study named by `heat` cannot be deleted (`CAD_FEATURE_IN_USE` at `/studies/<i>`,
  `params` `{study, dependents}`).
- A `structural` study reads only the structural conditions; a `thermo_structural` study reads them and
  the conditions its heat solve reads.

## 6. Conditions

Version 11 adds the **structural** category:

| Kind | Value fields | Meaning |
|---|---|---|
| `fixed` | — | every displacement component 0 on the exposed part of the faces |
| `displacement` | one to three of `dx`, `dy`, `dz` | those components prescribed (global axes); the others free |
| `symmetry` | — | the displacement normal to the faces 0; the faces must be planar and normal to x, y or z |
| `pressure` | `pa` | a uniform pressure on the exposed part, positive into the solid |
| `force` | `fx`, `fy`, `fz` | a total force spread uniformly over the exposed area of the faces |

A face without a structural condition is free (traction-free). Each face may carry one structural
condition besides its thermal, electric and mesh size conditions.

- **Supports and loads.** `fixed`, `displacement` and `symmetry` are **supports**; `pressure` and
  `force` are **loads**.
- **Meeting supports.** Two supports whose exposed parts meet (after the node split of version 6
  section 8) and prescribe different values for one displacement component at a shared node are
  refused for a structural solve with `CAD_CONDITION_CONFLICT` and `params.faces`. Meeting supports
  that agree (two `fixed`, or `fixed` and `symmetry`) are allowed.
- **Symmetry faces.** A `symmetry` face is refused for a structural solve with `CAD_CONDITION_SYMMETRY`
  and `params` `{face, reason}`: `reason` `not_planar` when the worker's face table gives a surface other
  than `plane`, `not_axis_aligned` when the nodes of its exposed part do not all share one coordinate,
  x, y or z, within 10⁻⁹ of the model's size (the axis is chosen by the area-weighted normal of its PLC
  facets; the worker places the points of a plane face normal to an axis exactly on it). galerkin prescribes Cartesian components only, so a support normal to a tilted plane cannot be
  held exactly; such supports are left for a later version.
- **Following faces** and **blocking** are those of version 6 section 6; a structural condition on a
  face with no exposed part is `CAD_CONDITION_INTERFACE`.

## 7. Editing operations and undo

Version 10 section 7 applies to the new keys alike: `setMaterialProperty` takes the three elastic
properties; `applyCondition`, `replaceCondition` and `removeConditionFaces` take the structural
category (a `displacement` condition writes only the components given); `addStudy` and `editStudy`
take the new kinds and `reference_kelvin` and `heat`. A unit change scales `dx`, `dy` and `dz`.

## 8. Meshing

Version 10 section 8 applies: one kept mesh serves every study. Tetrahedra are linear (P1); stress is
constant in each tetrahedron.

## 9. The solves

**Order of refusals.** After the document checks, a structural run checks, each naming the first
offending item in document order:

1. for `thermo_structural`, the heat solve's own checks of version 10 section 9, steps 1–6;
2. `CAD_UNRESOLVED`, `CAD_MESH_UNSUPPORTED` and `CAD_CONDITION_INTERFACE` for the structural conditions;
3. `CAD_CONDITION_CONFLICT` for meeting supports;
4. `CAD_MATERIAL_MISSING`, then `CAD_MATERIAL_PROPERTY` for `young_modulus`, `poisson_ratio` and,
   for `thermo_structural`, `thermal_expansion`;
5. `CAD_STRUCTURE_ANCHOR` with `reason` `none` and `params.bodies` for a **structural group** (bodies
   joined by bonded contact areas) without an exposed face of a support. Bodies that touch but are not
   bonded are separate groups, each needing its own support;
6. `CAD_CONDITION_SYMMETRY` (from the face table and the PLC);
7. `CAD_MESH_LIMIT`, meshing and `CAD_MESH_QUALITY`;
8. the heat solve (for `thermo_structural`), then the elastic solve: `CAD_STRUCTURE_ANCHOR` with
   `reason` `rigid`, `params.bodies` and `params.free` when the supports of a connected part of the mesh
   hold fewer than the six rigid motions (one symmetry plane alone, a support on one line), and
   `CAD_STRUCTURE` with `reason` `balance` when the checks of section 10 fail.

**Free motions.** `params.free` lists the rigid motions the supports of the part leave free, as a basis
of the null space of their constraints over the six motions: translations along x, y and z and
rotations about the x, y and z axes through the part's centroid (mm), reduced to row echelon form in the
order tx, ty, tz, rx, ry, rz and normalized. Each motion is
`{"kind": "translation", "axis": "x" | "y" | "z"}`,
`{"kind": "rotation", "axis": "x" | "y" | "z", "point_mm": [x, y, z]}` (a rotation about the line
through the point parallel to the axis), or, for a combination that neither names (a rotation about a tilted axis, a screw motion),
`{"kind": "other", "rotation": [ωx, ωy, ωz], "translation_mm": [x, y, z]}` normalized to length 1. One
symmetry plane z = 0 alone leaves `tx`, `ty` and a rotation about z through a point of the plane; a
support on one line leaves the rotation about that line. Studio names the kinds and axes; `point_mm` is
optional to show. A `reason` `none` refusal has no `free` (all six motions are free).

**Equation.** On every body, `div σ = 0` with `σ = C(ε(u) − α (T − T_ref) I)`, C isotropic from the
body's `young_modulus` and `poisson_ratio`, α its `thermal_expansion` (0 in a `structural` study), T
the heat solve's temperature and `T_ref` the study's `reference_kelvin`. On the P1 mesh the thermal
strain of a tetrahedron uses the mean of its four nodal temperatures, `σ_e = C(ε_e − α (T̄_e − T_ref) I)`,
as galerkin computes it; the record's stresses are these. Supports prescribe their
components at the nodes of their exposed faces; loads apply their traction to the exposed faces; every
other face, and the covered parts of separated pairs, is traction-free. Bonded contacts share
displacement (one node); separated pairs transfer nothing, so touching separated bodies may overlap
under load (no contact in this version). Such a run is not refused: the record reports the overlap of
each separated pair (section 10), and Studio says so before the run and with the result.

**Loads.** A `pressure` is the traction `−pa · n` (n the outward normal), exact on P1 faces. A `force`
is the traction `F / A`, A the exposed area of the condition's faces on the mesh, so that the applied
force sums to F exactly.

**Engine connection.** As in version 10, Studio reaches the engines only through simcase's public API,
and the document-level `solve_elasticity3d` and `solve_thermoelastic3d` (format 0.3 documents) are not
used. The solve part adds a mesh-level wrapper beside `solve_steady_heat3d`:

- `solve_linear_elastic3d(mesh, prescribed_displacement, youngs_modulus, poisson_ratio, traction=None,
  temperature=None, stress_free_temperature=None, linear_expansion_coefficient=None)`: galerkin's
  `elasticity3d.solve_elasticity_3d`, or `thermoelasticity3d.solve_thermoelasticity_3d` when a
  temperature is given. Returns `(solution, solver_version)`. Before the solve it checks, as galerkin
  does, that the prescribed components of each connected part of the mesh hold all six rigid motions,
  and raises `ValueError` with `bodies` (the region names of a part that does not; galerkin's own
  message names only an internal component number); after the solve it checks the force balance and
  the work of section 10 and raises `ValueError` with `balance_error` when one fails. There is no body
  force in this version, so the wrapper takes none.

Bonded bodies share nodes after the node split of version 6 section 8, so galerkin's
`bonded_interfaces` are not used. The solve part confirmed this signature (it may still record a final form in
section 15).

## 10. Results

**Record.** A structural run saves `{"result": "cad-structural-v1", "run", "document", "study",
"settings", "mesh_key", "mesh", "versions", "values", "maps", "field", "surface"}`, as version 10's
records do, `versions` with `analysis_adapter` (2 from this version; 3 in a record whose surface does split a
node into one vertex per body, below, and 2 in every other record, a record without its surface included;
readers accept 2 and 3).

**Values.** For a `structural` study, `values` holds the structure part below; for `thermo_structural`,
`{"heat", "structure"}` with the heat part of the heat solve exactly as version 10 records it (steady:
the `-v3` values; transient: the transient values).

- `reactions_n`: per support condition ID, the total reaction force `[x, y, z]` in N on its exposed
  faces (the force the support exerts on the solid). Each prescribed component of a node counts for the
  first support in document order that prescribes that component there: where two supports prescribe
  the same component, the first one takes it; where they prescribe different components (one `dx`, the
  other `dy`), each takes its own. The reactions of all supports sum to the total reaction;
- `loads_n`: per load condition ID, the total applied force `[x, y, z]` in N;
- `force_balance_n`: the sum of all reactions and loads, `[x, y, z]`, zero up to the solver's precision
  (no body forces in this version);
- `load_time_s` (`thermo_structural` only): the time of the heat solve whose temperature loads the
  structure, `t_end` for a transient one, `null` for a steady one;
- `thermal_force_n` and `thermal_work_j` (`thermo_structural` only): the size of the thermal load, for
  the checks below. `thermal_force_n` is `Σ_e Σ_a V_e |C ε_th,e · ∇N_a|` over the tetrahedra e and their
  nodes a (the magnitude of the nodal forces the thermal strain makes); `thermal_work_j` is
  `Σ_e V_e |C ε_th,e : ε_e|` (the magnitude of the work of the thermal stress on the total strain);
- `overlaps`: per contact tag of a separated pair (`"~a|b"`, as version 10 names the pair), every
  separated pair that touches, `{"max_overlap_mm"}`: the largest overlap of the pair's coincident nodes
  (the two nodes the node split of version 6 section 8 places at one point) after the solve,
  `max(0, −(u_b − u_a) · n_a)` over them, n_a body a's outward normal at the node, the area-weighted
  mean of the normals of a's triangles around it; 0 when the pair parts;
- `bodies`: per body, `volume_mm3`, `max_displacement_mm` (the largest nodal displacement magnitude),
  `max_von_mises_pa`, `min_principal_pa` and `max_principal_pa` (over its tetrahedra), and, in a
  `structural` study only, `strain_energy_j` (`½ ∫ σ : ε dV`; it adds no independent check, since it is
  computed from the same element stresses as `stress_work_j`, and is kept for display);
- `load_work_j`: `Σ (f_applied + f_reaction) · u` over the nodes, without a factor ½; the applied force
  holds the loads of the conditions, not the thermal strain;
- `stress_work_j`: `∫ σ : ε(u) dV` with σ the physical stress `C(ε − ε_th)` and ε the total strain,
  exact as `Σ V_e σ_e : ε_e` on P1 tetrahedra; it equals `load_work_j` (the discrete equilibrium tested
  with the solution itself, also with prescribed nonzero displacements and in a `thermo_structural`
  study, where it may be negative), and in a `structural` study it equals twice the sum of
  `strain_energy_j` (Clapeyron). The solve part measured both equalities to better than 10⁻¹² on a two-material mesh;
  with galerkin's iterative solve, on a box of 35,721 nodes (about 105,000 free components), the work
  differed by 3.6·10⁻¹² (elastic) and 4.3·10⁻¹¹ (thermo-elastic) and the force balance by 7.7·10⁻¹³ and
  1.4·10⁻¹³, the thermo-elastic work gap growing with the mesh.

**Fields.** `field` keeps the mesh as version 10 does and adds `displacement_m` (three numbers per
node), `von_mises_pa` and `principal_stress_pa` (one and three numbers per tetrahedron, the principal
stresses in decreasing order), and for `thermo_structural` `temperature_k` (the load, one nodal array).
`surface` adds `displacement` (three numbers per vertex in m, packed as 32-bit floats like the surface
temperature, for a deformed view drawn as `positions` plus a scale times `displacement`), `von_mises`,
`principal_max` and `principal_min` (per vertex in Pa, the volume-weighted mean of the tetrahedra of that body
around the node), and the ranges of these vertex values `von_mises_min`, `von_mises_max`, `principal_min_min` and
`principal_max_max` (`{"value", "unit": "Pa"}`). The stress jumps across a bonded contact, so in a structural
record a node that the exposed faces of several bodies share (the rim of the contact) is one surface vertex of
each of them: the same position, displacement and temperature, each with its own body's stress, and each triangle
has the vertices of its own body. The surface can therefore have more vertices than the mesh has nodes (only in such records). Records
of `analysis_adapter` 2 have one vertex there, with the mean over the tetrahedra of every body around it; for `thermo_structural` also `temperature` (one array:
the load, at `load_time_s`) and its `temperature_min` and `temperature_max`.

**Checks.** The record is refused at the solve with `CAD_STRUCTURE` `reason` `balance` and the ratio in
`params.error_rel` when a component of `force_balance_n` exceeds 10⁻⁹ of the force scale, or when
`stress_work_j` and `load_work_j` differ by more than 10⁻⁹ of the work scale. The force scale is the sum
of the magnitudes of the reactions and loads, plus `thermal_force_n`; the work scale is the largest of
`|stress_work_j|`, `|load_work_j|` and `thermal_work_j`. Without thermal strain the extra terms are 0;
with it they keep a run whose exact solution is stress-free (a freely heated bar: reactions, loads and
work all at rounding level) from being refused for rounding alone, as galerkin's own residual check
scales by `|K||u| + |f|`. The threshold of 10⁻⁹ is set by the solve part's measurement on every registered mesh
of the acceptance cases EL3, EL7 and TE4: no force or work ratio exceeds 1.5·10⁻¹¹ (the largest, the work of EL3 at
h 4 mm), and the finest mesh (TE4 at h 0.5 mm, 24,309 nodes and 112,414 tetrahedra) gives 2.8·10⁻¹⁷ for
the force and 9.7·10⁻¹⁴ for the work, a margin of at least 67 (the gap grows like the condition number
of the stiffness times the rounding unit). Readers check the same relations (and `stress_work_j = 2 Σ strain_energy_j` for
`structural`), the record's fields, and that `reactions_n` and `loads_n` name exactly the document's
supports and loads.

**Runs and history.** Runs are jobs as in version 10 section 10, with the phases `mesh`, `heat` (for
`thermo_structural`) and `structure`; the size limits of version 10 apply to a transient heat solve
named by `heat`. A record is current under the version 10 rule, a structural study reading the
structural conditions, the elastic properties and, for `thermo_structural`, everything its heat solve
reads; `cadRecordView` follows.

## 11. Refusal codes

The version 10 codes apply. New and changed codes:

| Code | Meaning |
|---|---|
| `CAD_STRUCTURE_ANCHOR` | a structural group free to move or turn; `params` `{reason, bodies}`, `reason` `none` (no support) or `rigid` (supports that leave a rigid motion free, with `free`, section 9) |
| `CAD_STRUCTURE` | the elastic solve failed; with `params.reason` `balance`, `params.error_rel` the force or work ratio that failed (refused above 10⁻⁹) |
| `CAD_CONDITION_SYMMETRY` | a symmetry face that cannot be held exactly; `params` `{face, reason}`, `reason` `not_planar` or `not_axis_aligned` |
| `CAD_MATERIAL_PROPERTY` | also for `young_modulus`, `poisson_ratio` and `thermal_expansion` |
| `CAD_CONDITION_CONFLICT` | also for meeting supports that prescribe different values for one component |
| `CAD_FEATURE_IN_USE` | also for deleting a study that a `thermo_structural` study's `heat` names; `params` `{study, dependents}` |

## 12. Compatibility

- **Reading.** Readers accept versions 1–11. A version 10 file is checked against the version 10
  grammar first, then only its version becomes 11.
- **Saving** writes version 11. Version 10 records (`cad-steady-heat-v3` and the three study records)
  keep their meaning; their readers accept an embedded document of version 10 or 11.
- **Older Studio builds** read at most version 10 and refuse version 11 with `CAD_VERSION_NEWER`.
- **Worker.** Protocol 8 and the PLC are unchanged (the face table's `surface` already tells planar
  faces; the symmetry normal comes from the mesh's triangles).

## 13. Who changes what

| Part | Owns | Delivers |
|---|---|---|
| Schema and editing | as in version 10 | Version 11 read, validate and save in Studio and the worker; the upgrade; sections 3–7; the record reader of section 10 and `cadRecordView` for the new kinds |
| Worker | `tools/studio_cad/` outside `document.rs` | No change expected; the worker part reviews that supports and loads reach the worker's faces as thermal conditions do |
| Solve | `cad_study.py`, the new wrapper | The refusal order; supports, loads and symmetry on the mesh; the elastic and thermo-elastic solves; reactions, loads, energies, stress fields; the record and its checks; the jobs' new phases |
| Studio | as in version 10 | Elastic properties; structural conditions on faces (with the component choice of `displacement` and the force vector); the new study kinds and `heat`; results: deformed view with a scale, von Mises and principal stress maps, reactions per support, the balance and work check shown; the new refusals in English and Korean |
| Acceptance | the stage 6b corpus | Cases with independent values: a bar in tension (δ = FL/(EA)), a cantilever tip deflection (Euler–Bernoulli with a shear correction, converged), a plate with a hole (Kirsch, stress concentration 3), a thick cylinder under pressure (Lamé), a free bar heated uniformly (no stress, δ = αLΔT), a clamped bar heated uniformly (σ = −EαΔT), a bimaterial strip (Timoshenko), symmetry halves equal to the whole, a patch test, a thermo-structural slab loaded by the stage 6a slab's temperature, Lamé at ν = 0.49, the refusals of section 11, and mesh convergence |

## 14. Questions for review and their answers

- **Q1 Benchmarks and tolerances.** Answered: the set of section 13 stands. Exact for P1 (to 10⁻⁹):
  the bar in tension and the free and the clamped heated bars, with axial-only supports
  (`displacement` with one component) so that the field is linear, and a patch test (a boundary from a
  linear field reproduced inside). By convergence: Lamé and Kirsch (Heywood's finite-width factor). By
  comparison with stored quadratic values and theory: the cantilever and the bimaterial strip (P1 is
  stiff in bending). Also a `thermo_structural` case loaded by the stage 6a slab's final temperature,
  and Lamé at ν = 0.49 to register the volumetric locking of P1. Section 8 keeps P1.
- **Q2 Wrapper.** Answered: the signature of section 9, without a body force; the wrapper checks
  rigid motions itself to name the bodies, and checks the balance and the work.
- **Q3 Work check.** Answered by the solve part's measurement (section 10): both equalities hold to better than
  10⁻¹²; the thermo-elastic stored energy is left out. The acceptance part notes that `2 Σ strain_energy_j` is an identity
  with the same element stresses, and that 10⁻⁹ may be tight at the finest meshes: the solve part's measurement on
  every registered mesh sets it, with a margin of at least 67 (section 10).
- **Q4 Displacement components.** Answered: one condition with one to three components (one
  structural condition per face); Studio shows an omitted component as free and offers `fixed` when all
  three are 0.
- **Q5 Results.** Answered: the scale is Studio's and not stored (automatic by default, shown on
  screen); von Mises is the default map; reactions per support with their magnitude. The surface gains
  the principal stresses and the ranges Studio asked for (section 10).
- **Q6 Symmetry normal.** Answered: the mesh is enough, by node coordinates (section 6); the face
  table stays as it is.
- **Q7 `heat` at `t_end` only.** Answered: yes in this version; the record states the time
  (`load_time_s`). A chosen or worst time is left for later.
- **Q8 Separated bodies.** Answered: allowed and reported: `overlaps` gives each separated pair's
  largest overlap; a refusal would block common assemblies.
- **Q9 Poisson ratio range.** Answered: [0, 0.5) in this version; negative ratios stay an open item.
- **Q10 The free motion.** Answered: yes. The wrapper builds the constraint matrix of the
  prescribed components over the six rigid motions per part, as galerkin's own check does, and gives a
  basis of its null space as `params.free` (section 9).
- **The solve part's notes on section 10.** Every touching separated pair is recorded in `overlaps`, 0 included;
  `load_time_s` is `t_end` or `null`; the thermal strain uses the tetrahedron's mean temperature
  (section 9), so the record's stresses equal galerkin's exactly. The solve part's measurement on the acceptance part's registered
  meshes, the finest included, sets the 10⁻⁹ threshold (section 10). The scales of the checks include the thermal load (the solve part's proposal; the
  record carries `thermal_force_n` and `thermal_work_j` so that readers can apply the same checks).
- **Open: a solution whose exact work is zero.** Separated bodies moved rigidly by prescribed
  displacements (the acceptance overlap case) have reactions, loads and work at rounding level, which the thermal
  scales do not cover: the relative checks of section 10 refuse such a run for rounding alone (a real
  run gave `error_rel` 1.0, with a load work of 10⁻¹⁷ to 10⁻¹⁶ J and a stress work of 10⁻²⁹ J). The solve part
  measured the rounding of rigid motions at 1·10⁻¹⁸ to 5·10⁻¹⁸ of the bounds `|u|ᵀ|K||u|` (work) and
  `|K||u|` (force), and proposes adding a floor of 10⁻¹⁵ times these bounds to the relative criteria, as
  galerkin's residual check does. On loaded runs that floor widens the work test by 10⁻¹¹ of the work in
  tension and by up to 10⁻⁹ in a cantilever (so up to twice the 10⁻⁹ criterion). The decision is pending;
  until then such a run is refused.

## 15. Implementation notes

Added by the parts as they land, in the order schema, worker, solve, Studio.

- **Reader and writer.** `workspace-cad-schema.mjs` (Studio) and `tools/studio_cad/document.rs`
  (worker) apply the same checks and the same upgrade and give the same code, pointer and `params` for
  each document error (`tests/simcase/studio_cad_schema.cjs`, also against the worker, and
  `tests/simcase/test_studio_cad_upgrade.py`). A version 10 file is checked against the version 10
  grammar first: a structural condition is `CAD_SCHEMA` at its `kind`, a structural study `CAD_SCHEMA`
  at its `kind`, an elastic property an unknown key; then only the version changes.
- **Order of checks.** The elastic properties are typed with their material after the version 10
  properties. A structural condition is typed with its kind's keys; a `displacement` without any of
  `dx`, `dy` and `dz` is `CAD_SCHEMA` at the condition, after its components are typed. A study's
  `reference_kelvin` and `heat` are typed after Joule's rule. Ranges come after the features, body
  entries and conditions: the elastic properties with the other material values; `dx`, `dy` and `dz`
  (in mm after the unit), `pa`, `fx`, `fy` and `fz` with the condition values; a face's structural
  condition is checked for overlap within its own category; then, per study in document order,
  `initial_kelvin`, `reference_kelvin`, `heat` (`CAD_ID_UNKNOWN`, then `CAD_SCHEMA` for a study of
  another kind) and the time grid.
- **Editing.** `setMaterialProperty` takes the elastic properties (written after the version
  10 ones). `applyCondition` and `replaceCondition` write the `displacement` components given, in the
  order `dx`, `dy`, `dz`, and replace the components of a condition they change rather than merge them;
  `removeConditionFaces` takes the `structural` category. `addStudy` and `editStudy` take the new kinds,
  `reference_kelvin` and `heat` (null clears `heat`); a kind change drops what the new kind does not take.
  `deleteStudy` refuses a study that a `heat` names (`CAD_FEATURE_IN_USE` at `/studies/<i>`, `params`
  `{study, dependents}`, the dependents in document order). A unit change scales `dx`, `dy` and `dz`.
- **History comparison.** `cadRecordView(doc, study)` keeps the structural conditions and the
  elastic properties for a `structural` study (`thermal_expansion` aside); for a `thermo_structural`
  study it also keeps what its heat solve reads: the steady heat's view without `heat`, or the view of
  the named study, which is kept in `studies`. Every other run drops the elastic properties.
- **Worker (the schema part's share).** `cad_replay.DOCUMENT_VERSION` is 11; `cad_heat.upgrade_v6` (the solve part's file)
  takes a version 6 document to it, a `-v3` heat record embeds a document of version 6 to 11, and a study
  record of version 10 accepts an embedded document of version 10 or 11.
- **Record reader.** `isCadStructuralRecord` in `workspace-cad-heat-record.mjs` reads
  `cad-structural-v1` (`isCadStructureType` names it; `isCadStudyRecord` does not take it). Besides the
  fields, it checks that the study is `structural` or `thermo_structural` and that every body's
  material has the elastic properties it needs; that `reactions_n` and `loads_n` name exactly the
  supports and loads, a `force` load equals its condition's force, `force_balance_n` is their sum and
  within 10⁻⁹ of the force scale, the two works agree within 10⁻⁹ of the work scale (both scales with
  `thermal_force_n` and `thermal_work_j` for `thermo_structural`), and a `structural` study's stress work
  is twice its strain energy; that `overlaps` names separated pairs only; that a `thermo_structural`
  record's heat part reads as version 10's (with its electric part for a Joule heat study) and its
  `load_time_s` is the heat solve's end time or null; and, with maps kept, that the principal stresses of
  each tetrahedron decrease and the surface ranges are the extremes of the vertex values (to 32-bit
  precision). The tests read the solve part's records (`tests/simcase/cad_structure_records.json`) and check
  them against closed forms: the work of a bar in tension, a freely heated plate (no stress, a corner
  displacement of `α ΔT` times its distance, the thermal work scale), a plate heated between two
  clamps (`σ = −E α ΔT`) and two separated plates heating into each other (`2 α ΔT` times their width).
- **Solve (`claude/cad6b-solve`: the wrapper 889e808b, the structural run 41b10590, the tip 343f86d9).**
  `simcase.solve_linear_elastic3d(mesh, prescribed_displacement, youngs_modulus, poisson_ratio, traction=None, temperature=None, stress_free_temperature=None, linear_expansion_coefficient=None)`
  returns `(solution, solver_version)` as section 9 states; it is in
  `simcase.__all__`. Its support check builds, for each connected part of the mesh (tetrahedra joined
  through shared nodes), the rows `[e_j, r × e_j]` of the prescribed components (r from the part's
  centroid, scaled by its largest extent) and takes the null space by SVD at 10⁻⁹ of the largest
  singular value; `free` is that null space in row echelon form (pivots in the order tx, ty, tz, rx, ry,
  rz, tolerance 10⁻¹²). A pressure is the traction `−pa · n` given to galerkin as a field of the face
  normals; a force is `F / A` with A the summed triangle area of the condition's exposed faces, and
  `loads_n` is computed from the same tractions. A symmetry face takes its axis from the Newell normal
  of its PLC facets. The heat part of a `thermo_structural` run uses the version 10 solve unchanged, and
  its temperature at the last time loads the structure. Measured on a plate of 20 × 10 × 5 mm at h 2 mm,
  the following match their closed forms to 10⁻⁹: a bar in tension, a pressure on symmetry planes, free
  and held heated bars, and two separated blocks heated into each other (overlap `2 α ΔT · 5 mm`). A
  block moved rigidly by its supports is refused (the open item of section 14).
