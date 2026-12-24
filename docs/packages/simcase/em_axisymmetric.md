# Axisymmetric electromagnetic documents (`em.eddy_current_axisymmetric`, `em.tm0_axisymmetric`)

[한국어](../../locales/ko/pages/packages/simcase/em_axisymmetric.md)

Two document kinds solve bodies of revolution in the (r, z) meridian plane:

- `em.eddy_current_axisymmetric` gives the **impedance matrix of stranded coils** over conducting
  bodies at one or several frequencies, through
  `galerkin.eddy_current_axisymmetric.coil_impedance_matrix`
  ([axisymmetric eddy currents](../galerkin/eddy_current_axisymmetric.md));
- `em.tm0_axisymmetric` gives the **scattering parameters of coaxial and radial ports**, with an
  optional open (radiating) sphere, through `galerkin.axisymmetric_tm0.solve_axisymmetric_tm0`
  ([axisymmetric TM0](../galerkin/axisymmetric_tm0.md)).

Both read a format 0.3 document with one version 1 `axisymmetric` geometry component meshed by
`mesh.element_size`: the component's (x, y) are (r, z), and the mesh is built by the
[stage 2 engine](geometry_engine.md) and meshine as for
[axisymmetric heat documents](thermal_regions2d.md#axisymmetric-documents). Complex values follow
exp(−iωt). simcase converts nothing between conventions: the solvers take and return exp(−iωt).

## Coil impedance (`em.eddy_current_axisymmetric`)

```json
{"openphysics": "0.3", "name": "Coil around a copper rod",
 "geometry": {"version": 1, "components": {"rod_and_coil": {
   "dimension": "axisymmetric", "length_unit": "mm",
   "domain": {"xmin": 0, "xmax": 3, "ymin": 0, "ymax": 0.5},
   "background": {"material": "air"},
   "features": [{"name": "rod", "type": "rect", "x": 0, "y": 0, "w": 1, "h": 0.5, "material": "copper"},
                {"name": "winding", "type": "rect", "x": 2, "y": 0, "w": 0.2, "h": 0.5, "material": "wire"}]}}},
 "materials": {"air": {}, "copper": {"electrical_conductivity": "58 MS/m"}, "wire": {}},
 "physics": {"coil": {"type": "em.eddy_current_axisymmetric",
                      "frequency": {"unit": "kHz", "values": [0, 1, 10, 100]},
                      "coils": {"winding": {"region": "winding", "turn_count": 1}}}},
 "mesh": {"element_size": "0.1 mm", "minimum_angle": "28 deg",
          "controls": [{"select": "rod", "element_size": "0.025 mm"}]}}
```

This is the shipped example `coil_cylinder_impedance` (`python -m simcase example coil_cylinder_impedance`).

| Key | Meaning |
|---|---|
| `frequency` | One frequency (`"1 kHz"`) or a tagged array (`{"unit": "kHz", "values": [...]}`), each ≥ 0. All are solved on one mesh. |
| `coils.<name>.region` | The material region that is the winding's cross-section (a feature name, or `background`). Two coils may not share a region. |
| `coils.<name>.turn_count` | The turns N > 0, a whole number. The current N I is spread uniformly over the region. |
| `flux_walls` | Boundary names held at A_φ = 0 (a flux wall: no flux crosses it). Optional. |
| `materials.<m>.electrical_conductivity` | σ in S/m, default `0 S/m`. A coil's material must have σ = 0: a stranded winding carries no eddy current. |
| `materials.<m>.relative_permeability` | A real μr > 0, default 1. `{re, im}` is refused (the solver is linear and lossless in μ). |

The symmetry axis r = 0 holds A_φ = 0 by itself and is not a boundary name. Every exterior boundary
that is not a flux wall is natural (zero tangential H). Every connected part of the mesh must touch the
axis or a flux wall (an annulus with no flux wall is refused by the solver).

**Result.** `run` returns an `EddyAxisymmetricRunResult`: `coils` in document order, `frequency` (F,) in
Hz, `impedance` (F, n, n) **Z = R − iωL** in Ω, `resistance` (F, n, n) R in Ω (the eddy-current loss) and
`inductance` (F, n, n) L in H; entry (i, j) is the voltage of coil i for 1 A in coil j. It is galerkin's
`CoilImpedanceMatrix` (`result.matrix`) unchanged. At 0 Hz R = 0 and L is the magnetostatic inductance.
The winding wire's own resistance is not modelled.

**Mesh against skin depth.** A run warns with `W-SKIN-DEPTH` when a conducting region has less than one element per skin depth at its
surface, at the highest frequency: the resistance is then too low. The rule, and what it does not see, are those of
[`em.eddy_current2d`](em_eddy_current2d.md). `accept` it at `mesh.element_size`; `--strict` ends with 3.

**Files** (`simcase run`, `result.save`): `summary.json` (result format
`simcase-em-eddy-axisymmetric-result/1`), `log.txt`, `model.json`, `fields.npz` (the mesh, the
frequencies and the three matrices, each described by the summary's `field_units` and `field_shapes`; the coil
names are the summary's `coils`; no field) and the layout `em-eddy-axisymmetric-z-v1`:
`impedance.json` (per frequency Z[i][j] as `{re, im}`, R and L) and `impedance.csv` (one row per
frequency and coil pair: `frequency_hz, coil_out, coil_in, impedance_re_ohm, impedance_im_ohm,
resistance_ohm, inductance_h`). Numbers are written with `repr`, so reading them back gives the same
floats (`read_impedance_json`). `results.save_fields` is refused: the kind has no field to save.

A name that starts with "=", "@", a tab or a carriage return is refused (`E-NAME-FORMULA`), because a spreadsheet reads such a cell as a formula; the CSV holds every name exactly as written. A name may start with "+" or "-" (`+x`, `-x face`), and a spreadsheet may read that as a formula too: import the name column as text.

## TM0 ports (`em.tm0_axisymmetric`)

```json
{"openphysics": "0.3", "name": "Coaxial line with a dielectric section",
 "geometry": {"version": 1, "components": {"coax": {
   "dimension": "axisymmetric", "length_unit": "mm",
   "domain": {"xmin": 0.2, "xmax": 0.5, "ymin": 0, "ymax": 10},
   "background": {"material": "air"},
   "features": [{"name": "section", "type": "rect", "x": 0.2, "y": 3.5, "w": 0.3, "h": 3,
                 "material": "dielectric"}]}}},
 "materials": {"air": {}, "dielectric": {"relative_permittivity": 4}},
 "physics": {"line": {"type": "em.tm0_axisymmetric", "frequency": {"unit": "GHz", "values": [10, 20, 30]},
                      "ports": ["bottom", "top"]}},
 "mesh": {"element_size": "0.05 mm", "minimum_angle": "28 deg"},
 "results": {"save_fields": false}}
```

This is the shipped example `tm0_coax_slab`. The domain starts at r = 0.2 mm, so its `left` side is the
inner conductor and `right` the outer one; both are conducting walls because they are not named.

| Key | Meaning |
|---|---|
| `frequency` | One frequency or a tagged array, each > 0. |
| `ports` | Boundary names in S-matrix order; at least one. A port on a straight segment z = const between radii a > 0 and b is a coaxial port (TEM mode); on a segment r = R between two plates, a radial port (radial TEM mode). The medium next to a port must be uniform, a radial port's lossless. |
| `open_boundary` | The boundary name of an arc of a sphere centred on the axis (axis to axis), or of a hemisphere from the axis to the plane through its centre, outside which space is homogeneous and unbounded. Optional. |
| `magnetic_walls` | Boundary names with n × H = 0 (a magnetic wall or symmetry plane). Optional. |
| `reference_impedance.<port>` | A real reference impedance (`"50 Ohm"`) of a coaxial port; the others keep their Z0. Optional. |
| `accept` | `{code: reason}`: acknowledges `W-PORT-NEAR` or `W-WAVELENGTH-MESH` below, so that `run --strict` passes it. Optional. |
| `materials.<m>.relative_permittivity`, `relative_permeability` | A number or `{re, im}` with Re > 0 and Im ≥ 0 (loss under exp(−iωt)); default 1. |
| `materials.<m>.electrical_conductivity` | σ ≥ 0 in S/m, default `0 S/m`; it adds iσ/ω to the permittivity. |

**Conductors.** Perfect conductors are holes in the mesh: void features (`"material": null`) and a void
background (`"background": {"material": null}`). Every exterior boundary that is not a port, the open
boundary, a magnetic wall or the axis is a conducting wall (tangential E = 0). An open problem is a
dielectric circle feature centred on the axis inside a void background, its arc tagged with
`boundary_tags` (`{"tag": "arc", "select": {"boundary": "<circle feature>.boundary"}}`); the circle's
nodes then lie on the exact circle.

**Result.** `run` returns a `TM0AxisymmetricRunResult` (galerkin's `AxisymmetricTM0Result` as
`result.solved`): `ports` in document order; `frequency` (F,) Hz; `scattering_parameter` (F, P, P), S[f, i, j]
= b_i / a_j for a unit incident wave at port j with the others matched (voltage waves on Z0, or the
reference impedance, on coaxial ports; unit-power Hankel waves on radial ports); `input_impedance`
(F, P) Ω (NaN on radial ports, `null` in JSON); `characteristic_impedance` (F, P) Ω; `propagation_constant`
(F, P) 1/m; `incident_power`, `radiated_power` (through the open boundary) and `joule_power` (F, P) W;
with fields saved (the default), `magnetic_field` (F, P, M) H_φ in A/m and `electric_field` (F, P, M, 2)
(E_r, E_z) in V/m at the triangle centroids, for each driven port.

**Is a port far enough from a discontinuity?** A port knows only its TEM mode and is a magnetic wall to the others. Modes above
TEM from a step or a dielectric that reach it are thrown back, and the solve converges to a wrong S: 0.84 off with the ports
0.1 mm from a step of the outer radius from 0.5 to 1.0 mm on a 0.2 mm wire at 180 GHz, 0.94 of the cutoff, on every mesh. A run
measures five higher modes on each port and warns with `W-PORT-NEAR` (at `physics.<name>.ports`; `--strict` ends with 3) when
the solver's `higher_mode_error` adds up to more than 0.03 at some frequency, with the length of line to add at each port.

| Judged on 150 random coaxial steps against mode matching (ports 0.05 to 3 gaps away, 0.05 to 0.95 of the cutoff) | Threshold | Measured |
|---|---|---|
| S off by more than 0.05 without the warning | none | 0 of 33 (the largest error was 0.56) |
| off by 0.01 or less with it | ≤ 5 % | 1 of 71 |
| 61 warned steps solved again with the lengths to try | no warning, off by ≤ 0.05 | **not met**: 4 still warn, 1 is 0.065 off |

The one still off is a matter of its mesh, 0.074 off with the ports 4 gaps farther away. The lengths assume that the
discontinuity sends out the same modes when the port moves; solve again, and a warning that stays names what is left.

**Is the mesh fine enough?** S is a quadratic functional of the field, so its error is that functional of the field's error. A run
estimates the latter by the difference between the field of each triangle and its averages at the nodes, and warns with
`W-WAVELENGTH-MESH` (at `mesh.element_size`), the region that brings the largest part and a size to try when

```text
max over q, d of omega / 4 |integral of (mu e_H,q e_H,d + eps e_E,q . e_E,d) dV| > 0.035
```

for unit incidence of 1 W at some frequency. 0.035 was chosen on 200 other documents, where the error was 0.73 of the estimate
in the median and 0.29 to 1.29 of it in nine of ten.

| Judged on 200 new coaxial steps and dielectric sections with far ports, against closed forms | Threshold | Measured |
|---|---|---|
| S off by more than 0.05 without the warning | none | 0 of 23 (the largest error was 0.17) |
| off by 0.01 or less with it | ≤ 5 % | 0 of 105 |
| 42 warned documents solved again at the size to try | no warning, off by ≤ 0.05 | all; the largest is 0.038 |

On 200 documents before these, 1 of 23 errors above 0.05 was silent, at 0.052, and 3 of 53 still warned at the size to try
(**registered, not met**). The size then took the error to fall as h²; at the right-angled edge of a step it falls as h^(4/3), and the
size now follows that.

The size to try is never below a quarter of the present one: on a mesh that is far too coarse the estimate is above 1 and says little of the
size (it once gave 44 nm where 0.02 mm was enough). Such a run is told to take a first step, and the next one warns again if it must. Where an entry
of `mesh.controls` holds the named region coarser than the `element_size`, the size is for that entry.

| 120 new documents (steps, sections, sections with a region held by `mesh.controls`), followed for at most three steps | Threshold | Measured |
|---|---|---|
| warned documents that end without the warning, off by more than 0.05 | none | 0 of 59 (38 took one step, 17 two, 4 three) |
| warned documents that do not end within three steps or 25,000 triangles | ≤ 10 % | 4 of 63, each off by 0.02 or less at the last solve |
| triangles of a step over those before it | ≤ 25 | at most 20 |

**Registered, not met** on 120 documents before these, with the region's length taken as the plain mean of its edges: 1 of 47 errors above 0.05 was
silent, at 0.053, and 2 of 58 warned documents ended without the warning at 0.053. The rule for the warning itself has not changed since.

**Files:** `summary.json` (result format `simcase-em-tm0-axisymmetric-result/1`), `log.txt`,
`model.json`, `fields.npz` (mesh, frequencies, every quantity above, described by the summary's `field_units`
and `field_shapes`, the port names being the summary's `ports`; the field arrays under the
layout `em-tm0-axisymmetric-centroid-v1` when saved) and the layout `em-tm0-axisymmetric-s-v1`:
`scattering.json` and `scattering.csv` (`frequency_hz, port_out, port_in, magnitude, phase_degrees, re,
im`; `read_scattering_json` reads the JSON back to the same floats).

## Boundary names

A boundary name is a domain side other than the axis (`right`, `bottom`, `top`, and `left` when
`xmin > 0`), a declared exterior tag (a `boundary_tags` tag, `outer` on the border of a void), or an
exterior boundary selection. The mesh tags its edges under that name, which is the tag the solver
receives, so the solvers' own messages name the document's boundaries.

## Refusals

Before meshing, by name and path: a format 0.2 document (`E-FORMAT`); a geometry that is not one
version 1 `axisymmetric` component; `subdivision_count`, a missing `element_size`; a study other than
`{"type": "single"}` (frequencies are physics values); `results.plots`; a material that is not
`"physmat:vacuum"` or a local record (`E-MATERIAL-UNKNOWN`); a boundary name the component does not have
(`E-SELECTION-UNKNOWN`), the axis (`axis`) or an interface selection given as a boundary, a name listed
twice or under two conditions. Eddy currents: no coil, a coil region that is not a material region or
that two coils share, `turn_count` < 1, a conducting coil material, a complex permeability, a void
background, `results.save_fields`. TM0: no port, a frequency of 0, a gain material (Im < 0) or a real part
≤ 0, a `reference_impedance` for a name that is not a port.

After meshing: a region or boundary name with no mesh element (covered by later features, or a side
that borders a void only) is refused by name (`E-SELECTION-UNKNOWN`). The solvers' own checks — a
part that touches neither the axis nor a flux wall, a port that is not a straight segment z = const or
r = R, a non-uniform medium at a port, a frequency at or above a port's first higher mode, an open
boundary that is not on one sphere centred on the axis, an ill-conditioned solve — come back as
`E-CONTRACT` at the physics entry in the solver's words. `build_mesh` and `solve_point` refuse both
kinds (`use run(document)`). Studio does not open these documents.

## Validation

Criteria were registered before the document path produced any result; the engine-level validation is
on the [eddy-current](../galerkin/eddy_current_axisymmetric.md) and [TM0](../galerkin/axisymmetric_tm0.md)
pages. Tests: `tests/simcase/test_em_eddy_axisymmetric_document.py` and
`tests/simcase/test_em_tm0_axisymmetric_document.py` (the refsol and convergence gates are `slow`).

| Check | Criterion |
|---|---|
| D1 identity | The document result equals the solver called on the document's own mesh with the same SI inputs, bit for bit (Z, R, L; S, impedances, k, powers, fields) |
| D2 unchanged | Existing documents and examples give the same results; the slot table only gains the new kinds' lines |
| E1 X-E1 | A copper rod in a long solenoid against refsol `coil_on_cylinder_impedance`, δ/a ∈ {1, 0.3}, three levels: finest R and L within 5e-3, errors strictly decreasing, observed order ≥ 1.5 |
| E2 0 Hz | R = 0 and L equal to `galerkin.magnetostatics.inductance_matrix` × N² on the same mesh within 1e-10 (μr = 100) |
| E3 identities | Two coils over a plate at 0, 3 and 30 kHz: Z and L symmetric within 1e-12, R and L positive semidefinite |
| T1 coax line | refsol `coax_cascade`, air, lossy and μr = 2 lines, three levels: Z0 and k within 1e-12, finest S21 and S11 within 2e-3, order ≥ 1.5 |
| T2 slab | refsol `coax_cascade` of three sections: finest S11 and S21 within 2e-3, order ≥ 1.5 |
| T4 radial line | refsol `radial_line`, matched and shorted: finest Z_in within 2e-3, order ≥ 1.5; the rim port's Z0 within 1e-12 |
| T6 open flange | A coax opening into a hemisphere: power balance 1 − abs(S11)² − P_rad/P_inc within 1e-10 at every level and frequency; S11 changes strictly decreasing over three levels |

Measured values: see the section below.

### Measured

Measured on 2026-12-14 (Linux x86_64, Python 3.12, the pinned environment), every criterion below met except as stated. Errors are
relative (E1, T4) or absolute in S (T1, T2), listed coarsest to finest; the order is that of the last pair.

| Check | Measured |
|---|---|
| D1 identity | bit for bit for every compared array (two eddy documents, three TM0 documents: lossy coax with a slab, radial line, open flange) |
| D2 unchanged | `slot_table.json` keeps every earlier line in order, its header's kinds map gains the two kinds (the registered wording, "only added lines", is not met for the header line); the 35 earlier examples, run with `python -m simcase run` on the base and on this change: the same output files (the two new examples add theirs); every file identical after removing wall times and the output path; byte for byte, every file is identical except those that also differ between two runs of the base, and two `log.txt` files (`hadley_rib`, `vector_slab`) whose only difference is a wall time that two base runs happened to print alike (registered, not met in letter for those two files) |
| E1 δ/a = 1 | R 9.0e-4, 2.1e-4, 5.1e-5 (order 2.02); L −2.1e-3, −5.1e-4, −1.2e-4 (2.03); 520 to 8,418 triangles |
| E1 δ/a = 0.3 | R 1.3e-3, 3.4e-4, 8.4e-5 (1.99); L −2.6e-3, −6.3e-4, −1.5e-4 (2.03); 1,450 to 22,892 triangles |
| E2 | R = 0 exactly; L equal to N² × the magnetostatic inductance (difference 0.0) |
| E3 | Z asymmetry ≤ 1.5e-16 max abs(Z), L asymmetry ≤ 1.7e-16; smallest eigenvalue of R ≥ 0, of L 4.0e-6 H or more |
| T1 air, 30 GHz | S21 1.3e-3, 3.1e-4, 8.5e-5 (1.88); S11 5.6e-7 at the finest; Z0 and k exact to 2.2e-16 |
| T1 εr 4 + 0.08i, 15 GHz | S21 1.3e-3, 2.9e-4, 8.0e-5 (1.88); S11 3.5e-6 |
| T1 μr 2 | S21 1.3e-3, 3.1e-4, 8.5e-5 (1.88); S11 5.6e-7 |
| T2 slab | S11 8.7e-4, 2.0e-4, 5.6e-5; S21 1.6e-3, 4.2e-4, 1.1e-4 (1.98) |
| T4 shorted | 2.3e-4, 7.5e-5, 1.8e-5 (2.04) |
| T4 matched | 8.3e-5, 2.3e-5, 5.7e-6 (1.99); rim Z0 within 3.4e-16 |
| T6 open flange | power balance 5.7e-15, 2.0e-14, 4.5e-13; largest S11 change between levels 0.093, 0.040 (decreasing) |

The T1, T2, T4 and T6 values come from a script that makes the same computations as the `slow` tests; those
tests have not been run end to end under pytest (unverified under pytest). D1, E1, E2, E3 and the refusals ran
under pytest.

The engine's own reference-tool record: a scikit-fem P1 comparison of the eddy-current forms
(`tests/galerkin/test_crosscheck_skfem_eddy_current_axisymmetric.py`, X-E5, 1.4e-12). No independent-tool record
of the TM0 solver has landed; its page lists values for a separate comparison.

**Solve time.** The TM0 solve on these unstructured meshes is dominated by the sparse LU of the solver's
gauge-reduced system and grows about as n^2.1 with the triangle count n: the T1 line takes 0.9 s at 0.05 mm
(4,658 triangles) and 16 s at 0.025 mm (19,014) on one idle Linux machine. The document's own meshing stays
below 1 s. Choose `element_size` with this in mind.

## Limits

- **Coils around iron need a fine mesh.** `em.eddy_current_axisymmetric` gives `W-AXISYMMETRIC-FLUX` when the mesh loses more than about 2 % of the flux beside a
  large permeability: L and R are then too low, roughly by the share it names
  ([why, and how large](../galerkin/magnetostatics.md#flux-beside-a-large-permeability)). It does not see a skin depth thinner than the elements.

- One axisymmetric component; fields that vary with φ, nonlinear media and the time domain are out of
  scope (the solvers' scope).
- Eddy currents: stranded coils with a uniform current only (no solid, voltage-driven conductors);
  no winding resistance; real μr. No field output: the kind returns the impedance matrix.
- TM0: coaxial and radial ports only; ports see only their TEM mode, so place them where the
  evanescent modes are small. Fields are saved at the triangle centroids; there is no VTU export yet.
- Materials are local records or `"physmat:vacuum"`; other library materials are refused.

[Published problems as documents](published_problems.md) compares this page's documents with published values.
