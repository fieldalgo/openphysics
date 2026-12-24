# Driven 3D guide documents (`em.driven3d`)

[한국어](../../locales/ko/pages/packages/simcase/em_driven3d.md)

`em.driven3d` solves the driven time-harmonic electric field in a 3D guide with rectangular TE10 ports
and reports the scattering matrix of the ports. It runs `galerkin.maxwell3d`
([3D Maxwell](../galerkin/maxwell3d.md)) on the mesh of one version 1 `3d` geometry component, meshed by
`mesh.element_size` as `thermal.steady3d` and `em.cavity3d`'s mesh route mesh it. Complex values follow
exp(−iωt).

The example [`examples/simcase/em_driven3d_dielectric_slab.json`](../../../examples/simcase/em_driven3d_dielectric_slab.json)
is a 20 mm × 10 mm guide, 40 mm long, with a full cross-section slab (ε_r = 2.2 + 0.02i, z from 15 to 25 mm)
between two ports at 10 GHz, element order 2. Its scattering matrix is within 2.4e-3 of the TE10
transmission-line closed form at its 5 mm elements, and within 2.4e-4 at 2.5 mm. The lost power fraction
1 − Σ_q |S_qd|² of each port is 0.0328, as the closed form's (0.03277).

```sh
python -m simcase run examples/simcase/em_driven3d_dielectric_slab.json -o out/slab
```

## Document

```json
{"openphysics": "0.3", "name": "rectangular guide",
 "geometry": {"version": 1, "components": {"guide": {
   "dimension": "3d", "length_unit": "m",
   "domain": {"xmin": 0, "xmax": 0.02, "ymin": 0, "ymax": 0.01, "zmin": 0, "zmax": 0.04},
   "background": {"material": "physmat:vacuum"}, "features": [],
   "selections": {"port_in": {"boundary": "domain.z0"}, "port_out": {"boundary": "domain.z1"}}}}},
 "physics": {"em1": {"type": "em.driven3d", "frequency": "10 GHz", "ports": ["port_in", "port_out"]}},
 "mesh": {"element_size": "2.5 mm"}}
```

| Key | Meaning |
|---|---|
| `frequency` | One frequency with its unit (`"10 GHz"`). One document solves one frequency; a sweep is refused. |
| `ports` | Boundary names (box tags, named selections, provenance names), in S-matrix order. At least one. A port name names VTU arrays, so it holds letters, digits, `_`, `-` and `.` only. |
| `absorbing` | Boundary names with the first-order absorbing condition. Optional. |
| `element_order` | `1` (Whitney edges, the default) or `2` (second-order Nédélec). |
| `accept` | `{code: reason}`: acknowledges the run's `W-PORT-NEAR` or `W-WAVELENGTH-MESH`, so that `run --strict` passes it. Optional. |
| `materials.*.relative_permittivity` | A number or `{re, im}` with Im ≥ 0 (loss). |

Every other outer face is a perfect electric conductor. The solver takes μr = 1, so
`relative_permeability` is refused by name.

## Refusals

Before meshing (`E-CONTRACT` unless noted): no port (`E-KEY-MISSING`); a name that is not a boundary name
(`E-SELECTION-UNKNOWN`); a port name with a character other than letters, digits, `_`, `-` and `.`; a name
listed twice, or both as a port and as an absorbing face; an
`element_order` other than 1 or 2 (`E-VALUE-FORM`); a gain material (`E-GAIN`); a
`relative_permeability`; a study other than a single point; a geometry that is not one `3d` component
meshed by `mesh.element_size`; cylinders or spheres.

After meshing, before any factorization (`E-CONTRACT`, naming the port): a port that is not a planar
rectangle perpendicular to an axis; a square port; a port or absorbing face touching a non-vacuum region;
a frequency outside the single-mode band of a port, with both cutoffs in Hz. These come from the solver's
own checks; the kind replaces the solver's face tags by the document's boundary names. Two names that share a mesh face are refused before them, at the second name's path. Before those, a
mesh with more free unknowns than the limit of its element order is refused (`E-MESH-COUNT` on
`mesh.element_size`, see Limits); the count comes from the mesh alone, before any assembly.

## Is the mesh fine enough?

After the solve the run estimates the error of the scattering matrix from the field it has found, and warns with
`W-WAVELENGTH-MESH` (at `mesh.element_size`, where `accept` acknowledges it; `--strict` ends with 3) when S may be off by more than
0.05. S is a quadratic functional of the field, so its error is that functional of the field's error e:

```text
|dS_qd| = | integral of (curl e_q . curl e_d - k^2 eps_r e_q . e_d) dV | / (beta a b)
```

with e taken as the difference between the field in each tetrahedron and its averages at the nodes, over the tetrahedra of the same
material; q and d are the ports, a and b the sides of the port and β its TE10 constant. It is `mesh_error` of
[`scattering_matrix_3d`](../galerkin/maxwell3d.md#limits). The run warns above 0.02 at `element_order` 1 and 0.015 at order 2. **These limits are
chosen, not derived:** at order 1 the error was 0.37 to 2.3 times the estimate in nine of ten guides, at order 2 0.91 to 5.0 times.

The message names the region with the fewest elements per wavelength and a size to try: at order 1 it scales the size with the error
to the power 3/4, at order 2 to the power 1/3, and to an order-1 document it also offers order 2. Where order 2 needs more than one step,
that run warns again with a size of its own.

| Judged on new random guides against mode matching | Threshold | Measured |
|---|---|---|
| order 1, 300 guides with a slab over a part of the width: off by more than 0.05 without the warning | none | **not met**: 1 of 72, off by 0.088 |
| order 2, the same with 300 others | none | **not met**: 1 of 71, off by 0.072 |
| order 1, off by 0.01 or less with the warning | ≤ 5 % | **not met**: 5 of 61 |
| order 2, the same | ≤ 5 % | 0 of 165 |
| 100 documents, hollow or with a slab that fills the cross-section, both orders: the same two | none; ≤ 5 % | 0 of 41; 0 of 42 |
| 76 warned order-1 documents with a slab over a part of the width, solved again as the message says, at most twice: off by more than 0.05 without the warning | none | 0 of 73, at most 0.029 (3 of them took two steps) |
| the documents of these 80 that end with a warning, without a size to try or refused | ≤ 10 % | 4: 3 have no size to try, 1 was refused |
| the estimate's part of the solve's time | ≤ 5 % | **not met**: at order 1 with 6, 8, 10, 14 and 18 cells over the width 18, 9.5, 8.7, 4.9 and 2.6 %; at order 2 with 6, 8 and 10 cells 8.1, 6.1 and 4.5 % |
| the scattering matrix of the shipped example | unchanged | bit for bit |

In the silent guide at order 1 the two terms of the integral, 0.14 each, cancel to 0.009; at order 2 the estimate, 0.012, lies just under
the limit. So compare two meshes where the answer matters.

**The rules before this one: registered, not met.** An estimate of the phase error from the elements per wavelength left 3 of 36 wrong guides
silent when the slabs filled the cross-section, warned 5 of 50 right ones, and of 53 solved again 3 still warned and one was 0.105 off.
With a slab over a part of the width it was silent for 12 of 33 wrong guides at order 2, by up to 0.264. The first form of the present
rule, at order 1 alone with the limit 0.03, was silent for 3 of 77, and 10 of its 80 documents ended up to 0.138 off at order 2. The second
gave 5 of 13 documents no size to try and was stopped there.

## Is a port far enough from the dielectric?

An obstacle that does not fill the cross-section, or not evenly, sends out higher modes besides TE10. The ports absorb each of
them, up to a cutoff wavenumber of 5.5 π/a, with its own constant (`higher_modes=True` of the solver), so a port may be near the
dielectric. Until this was so they were absorbed with the constant of TE10, and the solve converged to a wrong scattering
matrix: with a slab of half the width 0.2 widths from the ports it was 0.54 off on a mesh whose own error was 2e-4, and near the
second cutoff 0.5 off with a thin slab.

| Judged on 200 new random guides with a slab over a part of the width, against mode matching (136 solved; the 60 whose own mesh error is ≤ 0.02 count) | Threshold | Measured |
|---|---|---|
| largest error of S | ≤ 0.03 | **not met**: 1 of 60, 0.104 (0.302 before; 8 of 60 were above 0.03) |
| the same at 0.90 to 0.98 of the next cutoff, 60 guides (39 solved, 19 count) | ≤ 0.03 | 0.018 (0.116 before) |
| S12 = S21 | ≤ 1e-9 | 1.5e-13 |
| lossless power, the sum of \|S\|² less 1 | ≤ 1e-9 | **not met**: at most 6.1e-2 at order 1 and 1.1e-2 at order 2, median 1.5e-2 and 3.6e-4 (up to 0.40 before) |
| change of S with far ports (39 guides) | ≤ 1e-3 | 5.9e-5 |
| change of S with the modes up to 8 π/a | ≤ 0.005 | **not met**: 1 of 175, 0.0079 on a mesh that is itself 1.0 off |
| time and memory on four hollow guides | ≤ 10 %, ≤ 5 % | **not met**: 1 to 28 % more time; memory within 1 % |

The one guide above 0.03 has a narrow resonance, where 0.1 % of the frequency changes the exact S by 0.043; its error falls with
the mesh, 0.111, 0.104 and 0.050. The power is short by the part of the field on the port that the mesh does not resolve into
modes; it falls with the mesh and was more than the error of S in one of 106 lossless guides. Ports built of the modes alone keep the power to 1e-14 with
the same error of S, but took 155 s for 92 s on an order-2 guide of 15,360 tetrahedra.

A run still measures the modes that are left out, up to 8 π/a, and warns with `W-PORT-NEAR` (at `physics.<name>.ports`;
`--strict` ends with 3) when

```text
sum over ports and modes of |gamma - beta| / (2 beta) |c|^2 / (a b / 2) > 0.03
```

for some driven port, with c the mode's amplitude on the port, gamma its own constant and beta that of TE10. The largest value
on 32 guides with a box 0.005 to 0.1 widths from a port was 0.016. Judged on 191 guides while the ports still absorbed every
mode with the TE10 constant, the warning missed 0 of 36 changes of S above 0.05 and was false in 0 of 119 below 0.01; 1 of 58
warned guides still warned at the lengths to try, where none should have (**registered, not met**).

## Results

`run` returns a `DrivenRunResult`: `scattering_parameter` (P × P, S[q, d] the TE10 amplitude at port q
for unit incidence at port d, ports in document order), `frequency` (Hz), `element_order` and `ports`.
The scattering matrix comes from `scattering_matrix_3d`, one factorization for all ports. With
`results.save_fields` (the default) the driven field of each port in turn is also solved
(`solve_time_harmonic_electric_field_3d`, one factorization per port): edge line integrals (V) and the
field at tetrahedron centroids (V/m).

`simcase.solve_em_driven3d(doc, mesh)` solves on an existing mesh: `build_thermal3d_mesh`'s result for the
document, or that mesh read back by `mesh3d_from_arrays`. Its result is `run`'s, bit for bit, with no mesh
time. `simcase.check_em_driven3d(doc, mesh)` refuses as `run` does before any solve: a port or absorbing face
that selects no mesh face, and the `E-MESH-COUNT` bound. The solver's own port checks (a planar rectangle
that is not square, in vacuum, inside the single-mode band) come with the solve, as the kind's `E-CONTRACT`.

`save` writes `summary.json` (result format `simcase-em-driven3d-result/1`, the S matrix as `{re, im}`
pairs, the time convention, the ports, the mesh counts and `field_units`, the unit of each saved array), `log.txt`, `model.json`, `fields.npz`
(node coordinates, tetrahedra, the region of each tetrahedron as `tetrahedron_regions`, an index into `region_names`, the S matrix, the
ports, the frequency, the element order and, when saved,
the fields stacked by driven port) and the scattering layout.

**Scattering layout `em-driven3d-s-v1`:** `scattering.json` holds the ports, the frequencies (Hz), the
element order, the time convention and, per frequency, `S[q][d]` as `{re, im}`. `scattering.csv` has one
row per frequency and port pair: `frequency_hz, port_out, port_in, magnitude, phase_degrees, re, im`,
every number written with `repr`, so reading it back gives the same floats.
`simcase.em_driven3d.read_scattering_json` and `read_scattering_csv` read them.

**Field layout `em-driven3d-centroid-v1`:** with saved fields, `simcase.export.export_fields` writes a VTU
of the tetrahedra with cell data `E_re_<port>` and `E_im_<port>` per driven port (V/m at centroids,
exp(−iωt)) and `tetrahedron_regions`. Its FieldData block holds the units and the conventions: the time convention, the element
order, the port order and the region names. Files saved before the regions were export without them.

## Limits

- Boxes and slab layers only; no cylinders, spheres or void features.
- One frequency per document; no sweep runner.
- A mesh with more free unknowns than 27,000 (element_order 1) or 83,000 (element_order 2) is refused after
  meshing and before the solve (`E-MESH-COUNT`): 0.8 × the count at a measured 4 GiB peak on one thread.
  Peak memory also depends on the mesh's shape and the BLAS build, so the limit is a guard, not a guarantee.
- TE10 ports only, on rectangles that are not square, in vacuum.
