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

[`examples/simcase/em_driven3d_inductive_window.json`](../../../examples/simcase/em_driven3d_inductive_window.json) has a
metal window, 2 mm thick and open over the middle 10 mm, in the same guide at 11.25 GHz: see [Metal inside the guide](#metal-inside-the-guide).
[`examples/simcase/em_driven3d_matched_layer.json`](../../../examples/simcase/em_driven3d_matched_layer.json) has an iris on one side and a guide that goes on behind it:
see [A matched layer](#a-matched-layer-the-guide-goes-on-or-opens-into-space).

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
| `pml.pml_thickness` | `{side: thickness}`: a [matched layer](#a-matched-layer-the-guide-goes-on-or-opens-into-space) inside sides `x0` to `z1` of the domain. Optional. |
| `element_order` | `1` (Whitney edges, the default) or `2` (second-order Nédélec). |
| `accept` | `{code: reason}`: acknowledges the run's `W-PORT-NEAR`, `W-WAVELENGTH-MESH`, `W-LAYER-RETURN` or `W-ABSORBING-GUIDE` ([an absorbing face at the end of a guide](../galerkin/wave_cells.md#an-absorbing-face-at-the-end-of-a-guide)), so that `run --strict` passes it. Optional. |
| `materials.*.relative_permittivity` | A number or `{re, im}` with Im ≥ 0 (loss). |
| `mesh.conductor_edge_size` | The element size at the sharp edges of the metal inside the guide. Optional: 1/8 of the element size there. |

Every other outer face is a perfect electric conductor, and so is a feature with `"material": null`. The solver takes μr = 1, so
`relative_permeability` is refused by name.

## Refusals

Before meshing (`E-CONTRACT` unless noted): no port (`E-KEY-MISSING`); a name that is not a boundary name
(`E-SELECTION-UNKNOWN`); a port name with a character other than letters, digits, `_`, `-` and `.`; a name
listed twice, or both as a port and as an absorbing face; an
`element_order` other than 1 or 2 (`E-VALUE-FORM`); a gain material (`E-GAIN`); a
`relative_permeability`; a study other than a single point; a geometry that is not one `3d` component
meshed by `mesh.element_size`; `mesh.conductor_edge_size` without metal inside the guide; metal with a sloped side; footprint layers; `mesh.minimum_angle` or `mesh.grading` (`E-KEY-UNKNOWN`); cylinders or spheres.

After meshing, before any factorization (`E-CONTRACT`, naming the port): a port that is not a planar
rectangle perpendicular to an axis; a square port; a port or absorbing face touching a non-vacuum region;
a frequency outside the single-mode band of a port, with both cutoffs in Hz. These come from the solver's
own checks; the kind replaces the solver's face tags by the document's boundary names. Two names that share a mesh face are refused before them, at the second name's path. Before those, a
mesh with more free unknowns than the limit of its element order is refused (`E-MESH-COUNT` on
`mesh.element_size`, see Limits); the count comes from the mesh alone, before any assembly.

## Metal inside the guide

A box, a slab layer or a rect extrude with `"material": null` is a perfect conductor: a post, an iris, a step or a window.
It is not meshed, and the tangential electric field is zero on its faces.

```json
"features": [{"name": "left_iris", "type": "box", "xmin": 0, "xmax": 5, "ymin": 0, "ymax": 10, "zmin": 20, "zmax": 22, "material": null}]
```

**The mesh is made small at the sharp edges without being asked.** At an edge that points into the field the electric field is
unbounded, and even elements converge slowly there at either order. The run finds these edges from the exact geometry, makes
the elements there 1/8 of the element size beside the edge, and lets them grow by the distance from it. It says so with
`I-MESH-CONDUCTOR-EDGES`, in the log and in the summary (`mesh.conductor_edges`: the number of sharp edges and the size there, a value with its unit).
`mesh.conductor_edge_size` sets another size; the element size or more turns the grading off. An edge flush with a wall, or
between two bodies that touch along it, is a right angle of field and is not graded. When a port takes only a part of a flat metal wall, the mesh is graded to the rim of that port.

**Use `element_order` 2.** Order 1 beside a sharp edge warns with `W-EDGE-ORDER`.

The cases below were registered before they were solved. They are a 20 × 10 mm guide with ports 20 mm from the obstacle, `element_size`
4 mm; the first five are compared with mode matching (160 modes, no finite elements), and the error is the largest of |ΔS| over all entries.

| Obstacle, frequency over the TE10 cutoff | Default, order 2 | Free unknowns | Not graded, order 2 | Default, order 1 |
|---|---|---|---|---|
| window open from 5 to 15 mm in x, 2 mm thick, 1.5 (seen before the rule was chosen) | 0.0077 | 16,648 | 0.036 | 0.066 |
| iris on one side, open from 0 to 12 mm in x, 1 mm thick, 1.3 | 0.0051 | 11,248 | 0.013 | 0.044 |
| centred post, 4 mm wide in x, 3 mm thick, 1.7 | 0.0070 | 17,104 | 0.030 | 0.037 |
| step from the floor, open from 4 to 10 mm in y, 5 mm thick, 1.4 | 0.0029 | 17,816 | 0.019 | 0.091 |
| thin window, open from 2 to 6 mm in y, 0.5 mm thick, 1.6 | 0.0082 | 36,100 | 0.015 | 0.14 |
| post on the floor, 4 × 3 mm, 6 mm high, 1.5; against its own mesh with 0.125 mm at the edges (73,000 unknowns) | 0.0025 | 21,038 | 0.059 | 0.086 |

- The bound was 0.015. With half the size at the edges the iris came to 0.0013 and the step to 0.0013. At `element_size` 6 mm they gave 0.0075 and 0.0024.
- The grading was to gain a factor of 2.5 or more. It did in four of the first five cases and gained 1.8 in the thin window, whose elements are small already
  because the metal is.
- **Bodies with corners were checked against a finer mesh only** (the last row). The others run straight from wall to wall.
- Lossless metal should keep the power, |S11|² + |S21|² = 1. **Registered, not met:** to 1e-6; measured 6e-5 to 1.6e-4 at order 2.

**A lost power of about 1e-4 is not a fault, and it is not power absorbed by the metal.** Studio shows it as the lost power fraction. It has two causes:

- The part of the wave that the elements do not resolve reaches the ports as higher modes and is absorbed there. An empty guide on 4 mm elements loses 8e-5, and on 2.5 mm 7e-6.
- An obstacle sends out decaying modes, and a port absorbs what is left of them. **Give the ports room behind an obstacle that is not symmetric:** the iris on one side at
  2.5 mm loses 7.5e-5 with ports 20 mm away and 1.4e-5 with ports 30 mm away. Mode matching gives 7.2e-5 and 6e-7 for the decaying modes.

On 2.5 mm elements the losses of the iris, the centred post, the step and the thin window were each the sum of the two to within twice the empty
guide's loss, a gate registered before those runs.

These are the losses of these cases, not a limit: ports near a strong obstacle lose several times more (up to 1e-3 was measured with ports 20 mm away).
**A clearly negative lost power is never explained by this.** Lossless metal does not add power; report it.

**A body may reach a port plane and make that port smaller.** S is normalized to power, so S12 = S21 and the lost power keeps its meaning.
Three such steps were within 0.0030 of mode matching, and up to 1.04e-3 of the power was lost at the ports: see
[Ports of different size](../galerkin/maxwell3d.md#ports-of-different-size).

Sides must lie along the axes. A mesh over a limit is refused, never coarsened: the message gives the size at the edges, the
count with and without the grading, and what to change. Not here yet: metal with finite conductivity, cylinders, spheres and sloped sides,
and a grading to the edges of dielectrics.

## A matched layer: the guide goes on, or opens into space

`pml.pml_thickness` puts a perfectly matched layer inside sides of the domain. It takes in what leaves, so that the guide has no end there:

```json
"pml": {"pml_thickness": {"z1": "15 mm"}}
```

The sides are `x0`, `x1`, `y0`, `y1`, `z0` and `z1`. **The domain includes the layer**: a guide with 20 mm in front of the layer above is 35 mm long. The mesh gets a plane at the inner face, and
3 elements through the layer at `element_order` 2, 6 at order 1. Its strength is fixed: along its normal an ideal layer returns 1e-8 of a wave.

**The result says how much came back.** The run solves twice more with a stronger layer (1.25 and 2 times) and gives the largest change of S: `layer_return` in the summary, a line in the log and in Studio. Above 0.02 it
warns with `W-LAYER-RETURN`. It is an estimate, not a bound, and it sees the layer only: what a coarse mesh sends back is
[another warning's](#is-the-mesh-fine-enough) (at order 1, 1.2 times the cutoff and 5 mm elements, |S11| was 0.074 with 0.005 from the layer).

The cases below were registered before they were solved: a 20 × 10 mm guide, port 20 mm before the obstacle or the end, layer 15 mm, order 2, `element_size` 5 mm. The error is |ΔS11| against the
exact 0 of an empty guide, mode matching, or a spectral integral for the opening.

| Case, frequency over the TE10 cutoff | Error | `layer_return` | Error with an absorbing face instead |
|---|---|---|---|
| empty guide, 1.05 | 0.0044 | 0.0025 | 0.53 |
| empty guide, 1.1 | 0.0017 | 0.0025 | 0.41 |
| empty guide, 1.5 | 0.0021 | 0.0014 | 0.15 |
| empty guide, 1.95 | 0.0003 | 0.0026 | 0.076 |
| iris open from 0 to 12 mm in x, layer 5 mm behind it, 1.3 | 0.0060 | 0.0004 | 0.055 |
| the same, 1.95 | 0.0069 | 0.011 | 0.14 |
| guide widened to 34 mm, layer 15 mm behind the step, 1.6 | 0.0016 | 0.0021 | 0.067 |
| the same, 1.74 | 0.0020 | 0.0021 | 0.069 |
| the same, 1.8 | 0.0026 | 0.0016 | 0.066 |
| guide open through a conducting plane into 40 × 30 × 20 mm, layer on five sides, 1.4 | 0.0014 | 0.0013 | 0.0088 |
| the same, 1.7 | 0.0018 | 0.0012 | 0.0060 |
| **empty guide, 1.01** | **0.074** | 0.071, warned | 0.75 |
| **guide widened to 34 mm, 1.17** | **0.025** | 0.028, warned | 0.065 |

- **Near a cutoff no such layer absorbs well**, on any mesh. A wave with the share q of the wavenumber along the normal comes back as 1e-8^q: 0.025 at 1.02 times the cutoff, 0.075 at 1.01. The same
  holds for every mode of a wider part in front of the layer: 15 mm of layer 15 mm behind the step returned up to 0.04 of S from 1.10 to 1.18, around the cutoff of its second mode. Raise the frequency, put the layer farther away, or make it thicker.
- The bound was 0.02, and 0.005 for the widened guide; every case above the last two met it. The error was to stay below 2 `layer_return` + 0.01. It did in every case of the table and in a thin layer in front of the opening.
- In a layer 3 mm thick with one element through it, which no document gets, that failed. **Registered, not met:** the error was 0.105, and 2 `layer_return` + 0.01 was 0.078. The run warned.
- **When `W-LAYER-RETURN` comes, the error can be more than twice the number it gives.** Change the layer; do not correct S by it.
- Ports still absorb the decaying modes that reach them: keep them away from the obstacle as before.

**Metal in the layer** must go through it: a guide's wall, a ridge, a conducting plane. It may begin or end at the inner face. A conductor face across the layer inside it is refused, and so are a material other than vacuum, a port or an absorbing
face that touches the layer, and a thickness that leaves no domain (`E-CONTRACT`).

An opening in a conducting plane, as in the last registered pair:

```json
"domain": {"xmin": -25, "xmax": 45, "ymin": -25, "ymax": 35, "zmin": 0, "zmax": 55},
"features": [{"name": "plane", "type": "box", "xmin": -25, "xmax": 45, "ymin": -25, "ymax": 35, "zmin": 0, "zmax": 20, "material": null},
             {"name": "throat", "type": "box", "xmin": 0, "xmax": 20, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 20, "material": "physmat:vacuum"}],
"selections": {"port": {"boundary": "throat.z0"}}
```

with `"pml": {"pml_thickness": {"x0": "15 mm", "x1": "15 mm", "y0": "15 mm", "y1": "15 mm", "z1": "15 mm"}}`. 1 − |S11|² is the radiated share of the power. Not here yet: the radiation pattern, dielectric in the layer.

- **Open space is expensive here.** The last pair has 80,648 free unknowns, close to the [limit](#limits). A run was to take 120 s or less on one thread. **Registered, not met:** 137 s and 3.6 GiB,
  most of it for the two solves that measure what came back.

## Is the mesh fine enough?

A guided wave on elements that are too long travels at the wrong speed, and the phase error grows along the guide. The run
estimates it from the mesh and warns with `W-WAVELENGTH-MESH` (at `mesh.element_size`, where `accept` acknowledges it;
`--strict` ends with 3) when the scattering parameters may be off by more than 0.05. The estimate adds, over the tetrahedra,

```text
C (k h)^(2p) k^2 V / (2 beta A),   C = 0.02 at element_order p = 1, 3e-4 at p = 2
```

with k = 2π √Re ε_r / λ in the tetrahedron's own material, h its mean edge, V its volume, β the TE10 constant there and A the
port's area. A lossy region counts over the length in which the wave decays. The message names the region that costs most and
a size to try, at order 2 where order 1 would need more unknowns than the kind takes. **C is chosen, not derived:** on hollow guides the error scatters by a factor of 50 about it.

| Judged on new random guides (120 solved: hollow, one slab, two slabs, an absorbing end; ε_r 1 to 10) | Threshold | Measured |
|---|---|---|
| off by more than 0.05 without the warning | none | **not met**: 3 of 36, off by 0.051 to 0.056 |
| off by 0.01 or less with it | ≤ 5 % | **not met**: 5 of 50 |
| 53 of the 58 warned guides solved again at the size to try (the other 5 were refused, `E-MESH-COUNT`) | no warning, off by ≤ 0.05 | **not met**: 3 still warn, the largest error is 0.105 |

**These numbers are for slabs that fill the cross-section.** A dielectric that fills a part of it guides the wave in itself, with
more field there than the estimate assumes, and an error of 0.16 can stay silent: a 20 × 10 mm guide at 8.909 GHz with ε_r 9.25
in half its width, order 2 at 4.2 mm, gives |S11| 0.162 where a fine mesh gives 0.325. Always compare two meshes there.

Before, 52 of 60 random guides were off by more than 0.05, up to 1.4, in silence. So the warning finds a wrong answer nearly
always, and the size it gives is a first step: halve `element_size` once more, or go to `element_order` 2, and compare. A guide
in resonance between two reflections can be off by more than the estimate.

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
| time and memory on four hollow guides | ≤ 10 %, ≤ 5 % | **not met**: 1 to 28 % more time, memory within 1 %; more on [other meshes](#what-the-ports-cost) |

The one guide above 0.03 has a narrow resonance, where 0.1 % of the frequency changes the exact S by 0.043; its error falls with
the mesh, 0.111, 0.104 and 0.050. The power is short by the part of the field on the port that the mesh does not resolve into
modes; it falls with the mesh and was more than the error of S in one of 106 lossless guides. Ports built of the modes alone keep the power to 1e-14 with
the same error of S, but took 155 s for 92 s on an order-2 guide of 15,360 tetrahedra. The shipped examples keep S to 2.3e-5.

A run still measures the modes that are left out, up to 8 π/a, and warns with `W-PORT-NEAR` (at `physics.<name>.ports`;
`--strict` ends with 3) when

```text
sum over ports and modes of |gamma - beta| / (2 beta) |c|^2 / (a b / 2) > 0.03
```

for some driven port, with c the mode's amplitude on the port, gamma its own constant and beta that of TE10. The largest value
on 32 guides with a **dielectric** box 0.005 to 0.1 widths from a port was 0.016; metal goes higher (below). Judged on 191 guides while the ports still absorbed every
mode with the TE10 constant, the warning missed 0 of 36 changes of S above 0.05 and was false in 0 of 119 below 0.01; 1 of 58
warned guides still warned at the lengths to try, where none should have (**registered, not met**).

### Metal right in front of a port

**Keep metal edges at least 0.15 widths from a port.** The field at an edge holds modes above 5.5 π/a. The port still absorbs
those with the constant of TE10: power is lost and S is wrong, and halving the elements hardly helps (S 0.20 off became 0.17 in
an independent review). Post hoc, twelve of the guides that warned in a random
search, with a metal block 0.01 to 0.02 widths from a port, at order 2:

| | Range |
|---|---|
| S off, against the same block 25 mm from the port | 0.05 to 0.56 |
| power lost without any lossy material | 7 to 37 % |
| the size that `W-PORT-NEAR` gave | 0.03 to 0.19 |
| power lost at the length that it advised | at most 0.03 % |

- **The size in the warning can be too small**, here up to 3.4 times: it does not count the modes above 8 π/a.
- **The length that it advises is longer than needed.** It is reckoned from the slowest higher mode, which the port now absorbs.
  With 0.4 of the length no guide warned and at most 1 % of the power was lost.
- Without a warning up to 10 % of the power was lost in other guides like these. In a lossless guide look at |S11|² + |S21|².

### What the ports cost

Each port solves once more for each of its modes: 22 modes at a height of half the width, 42 at 0.9 of it. Hollow guides with
two ports, the best of three runs on four cores:

| Height / width, order, tetrahedra | Time before → now | Peak memory before → now |
|---|---|---|
| 0.5, order 2, 2,304 | 0.77 → 1.28 s (+66 %) | 247 → 247 MB |
| 0.5, order 2, 8,640 | 5.24 → 8.06 s (+54 %) | 841 → 914 MB (+9 %) |
| 0.5, order 2, 16,896 | 15.7 → 21.5 s (+37 %) | 1,902 → 2,005 MB (+5 %) |
| 0.9, order 2, 2,016 | 0.96 → 1.62 s (+69 %) | 238 → 296 MB (+24 %) |
| 0.9, order 2, 9,504 | 7.60 → 13.1 s (+72 %) | 1,041 → 1,380 MB (+33 %) |
| 0.5, order 1, 16,896 | 1.10 → 1.53 s (+39 %) | 221 → 259 MB (+17 %) |
| 0.5, order 1, 69,120 | 7.63 → 9.61 s (+26 %) | 977 → 1,095 MB (+12 %) |

An independent review measured up to 97 % more time (a height of 0.9 widths, 0.76 → 1.50 s). The shipped examples take 14 to 44 %
longer.

## Results

`run` returns a `DrivenRunResult`: `scattering_parameter` (P × P, S[q, d] the TE10 power wave leaving at port q
for unit incident power at port d, ports in document order), `frequency` (Hz), `element_order` and `ports`.
Ports may have different sizes: |S[q, d]|² is a ratio of powers, so S[q, d] = S[d, q] and, without loss, each column adds up to 1.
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

A name that starts with "=", "@", a tab or a carriage return is refused (`E-NAME-FORMULA`), because a spreadsheet reads such a cell as a formula; the CSV holds every name exactly as written. A name may start with "+" or "-" (`+x`, `-x face`), and a spreadsheet may read that as a formula too: import the name column as text.

**Field layout `em-driven3d-centroid-v1`:** with saved fields, `simcase.export.export_fields` writes a VTU
of the tetrahedra with cell data `E_re_<port>` and `E_im_<port>` per driven port (V/m at centroids,
exp(−iωt)) and `tetrahedron_regions`. Its FieldData block holds the units and the conventions: the time convention, the element
order, the port order and the region names. Files saved before the regions were export without them.

## Limits

- Boxes, slab layers and extrudes only; no cylinders or spheres. Metal is perfectly conducting, with sides along the axes.
- One frequency per document; no sweep runner.
- A mesh with more free unknowns than 27,000 (element_order 1) or 83,000 (element_order 2) is refused after
  meshing and before the solve (`E-MESH-COUNT`): 0.8 × the count at a measured 4 GiB peak on one thread.
  Peak memory also depends on the mesh's shape and the BLAS build, so the limit is a guard, not a guarantee.
- TE10 ports only, on rectangles that are not square, in vacuum.
