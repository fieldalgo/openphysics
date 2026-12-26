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
- Lossless metal should keep the power, |S11|² + |S21|² = 1, to 1e-6. Until 2026-12-26 it did not (6e-5 to 1.6e-4 at order 2), because the ports
  absorbed what their modes do not hold. Now they do not ([how](#is-a-port-far-enough-from-the-dielectric)): at most 3.7e-12 on 160 guides with a metal body.

**So a lost power above about 1e-9 in a guide without lossy material is a fault; report it.** Studio shows the lost power fraction. It says nothing
about the error of S: a coarse mesh or a port too near keeps the power too.

**A body may reach a port plane and make that port smaller.** S is normalized to power, so S12 = S21 and the lost power keeps its meaning.
Three such steps were within 0.0030 of mode matching, measured before 2026-12-26: see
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
them, up to a cutoff wavenumber of 5.5 π/a, with its own constant, and nothing else (`higher_modes=True` of the solver), so a port
may be near the dielectric, and a guide without loss keeps its power. Until this was so they were absorbed with the constant of TE10, and the solve converged to a wrong scattering
matrix: with a slab of half the width 0.2 widths from the ports it was 0.54 off on a mesh whose own error was 2e-4, and near the
second cutoff 0.5 off with a thin slab.

| Judged on 200 new random guides with a slab over a part of the width, against mode matching (136 solved; the 60 whose own mesh error is ≤ 0.02 count) | Threshold | Measured |
|---|---|---|
| largest error of S | ≤ 0.03 | **not met**: 1 of 60, 0.104 (0.302 before; 8 of 60 were above 0.03) |
| the same at 0.90 to 0.98 of the next cutoff, 60 guides (39 solved, 19 count) | ≤ 0.03 | 0.018 (0.116 before) |
| S12 = S21 | ≤ 1e-9 | 1.5e-13 |
| lossless power, the sum of \|S\|² less 1 | ≤ 1e-9 | met since the change below: at most 5.4e-12 on 287 new guides (first 6.1e-2; 0.40 before) |
| change of S with far ports (39 guides) | ≤ 1e-3 | 5.9e-5 |
| change of S with the modes up to 8 π/a | ≤ 0.005 | **not met**: 1 of 175, 0.0079 on a mesh that is itself 1.0 off |
| time and memory on four hollow guides | ≤ 10 %, ≤ 5 % | **not met**: on seven guides 24 % less to 20 % more time, 3 % more to 20 % less memory ([table](#what-the-ports-cost)) |

The one guide above 0.03 has a narrow resonance, where 0.1 % of the frequency changes the exact S by 0.043; its error falls with
the mesh, 0.111, 0.104 and 0.050. The shipped examples keep S to 1e-4.

**The change of 2026-12-26.** The rows above, but for the power and the cost, are from before it. The ports then still absorbed with
the constant of TE10 whatever their modes do not hold, and lost power by it. Now that part meets a magnetic wall. Judged on new random guides,
order 2 unless said; "off" is the error of S:

| | Guides | Bound | Before → now |
|---|---|---|---|
| metal over the whole height, 0.01 to 0.05 widths from a port, against mode matching | 60 | off ≤ 0.05, none worse by 1e-3 | largest 0.024 → 0.024, none worse |
| blocks of metal or dielectric, against the same mesh with the guide drawn out | 48 (12 more were too large to solve) | none worse by 1e-3 | largest 0.049 → 0.027, none worse |
| the same at order 1 | 40 | none worse by 0.005 | largest 0.103 → 0.083, worse by at most 0.0027 |
| slabs over the whole height, against mode matching (post hoc) | 55 | none | largest 0.112 → 0.117; 2 worse by more than 1e-3 |
| S12 = S21 | 208 | ≤ 1e-9 | 5.7e-12 |

A run still measures the modes that are left out, up to 8 π/a, and warns with `W-PORT-NEAR` (at `physics.<name>.ports`;
`--strict` ends with 3) when

```text
sum over ports and modes of |gamma| / (2 beta) |c|^2 / (a b / 2) > 0.02
```

for some driven port, with c the mode's amplitude on the port, gamma its own constant and beta that of TE10. The length that it
advises is reckoned from the decay of the slowest mode left out. The limit was 0.03 first. On the 248 guides of this section and the next, it was to miss no S off by more than 0.05
(**registered, not met**: 1 of 7, at order 1 near the second cutoff), and a review found three more with metal 0.2 mm from a port. The limit of 0.02 was then judged
on 208 new guides at order 2 with a block of metal or dielectric 0.01 to 0.03 widths from a port: it missed 0 of 16 off by more than 0.05 and was false
in 1 of 105 off by less than 0.01 (bounds 0 and 5 %).

### Metal right in front of a port

**Keep metal edges at least 0.15 widths from a port.** The field at an edge holds modes above 5.5 π/a, which the port does not
absorb. Measured post hoc on 100 new random guides with a metal block 0.01 to 0.05 widths from a port, order 2, against the
same block 25 mm from the port:

| | Before 2026-12-26 | Now |
|---|---|---|
| S off, median and largest | 0.011, 0.61 | 0.0047, 0.56 |
| off by more than 0.03, more than 0.05 | 18, 12 | 7, 6 |
| largest lost power | 46 % | 2e-13 |

- One guide of the 100 is worse by more than 1e-3 (0.0019 → 0.0029). **Of twelve hard guides picked earlier one got much worse, 0.35 → 0.64**, and
  the other eleven better. That one has a narrow resonance near 11.47 GHz. The lost power used to wipe it out of S; now S shows it, but about 0.3 % too high in
  frequency. So S is worse from 11.48 to 11.58 GHz and better elsewhere. Beside a narrow resonance keep the ports far away.
- With a matched layer and metal together 5 of 80 guides of a review got worse by more than 1e-3, at most 0.0087 → 0.0152.
- **No power is lost now, so the power no longer shows a port that is too near. Heed `W-PORT-NEAR`.** The size that it gives can be too small, down to
  a fifth of the error on the 208 guides above.
- At the length that it advises, 0.8 to 3.4 mm on those guides, none of the 53 warned ones warned again. 49 were then within 0.05, four still 0.06, 0.10, 0.15 and
  0.51 off: lengthen once more and compare.

### What the ports cost

Each port solves once for each of its modes: 23 modes at a height of half the width, 43 at 0.9 of it. In return the matrix without
its ports is real where nothing in the guide is lossy, absorbing or a matched layer, which halves the work of its factor. Hollow guides with
two ports, the best of three runs on four cores; "plain" ports absorb everything with the constant of TE10:

| Height / width, order, tetrahedra | Time, plain → now | Peak memory, plain → now |
|---|---|---|
| 0.5, order 2, 2,304 | 0.84 → 0.94 s (+12 %) | 242 → 224 MB |
| 0.5, order 2, 8,640 | 5.80 → 5.40 s (−7 %) | 844 → 721 MB |
| 0.5, order 2, 16,896 | 20.3 → 15.5 s (−24 %) | 1,898 → 1,557 MB |
| 0.9, order 2, 2,016 | 1.07 → 1.28 s (+20 %) | 234 → 241 MB |
| 0.9, order 2, 9,504 | 10.3 → 9.64 s (−7 %) | 1,059 → 996 MB |
| 0.5, order 1, 16,896 | 1.38 → 1.18 s (−14 %) | 224 → 211 MB |
| 0.5, order 1, 69,120 | 9.38 → 7.48 s (−20 %) | 969 → 771 MB |

**With loss, an absorbing face or a matched layer the matrix is complex, and a run takes longer than with plain ports:** with a lossy slab 30 to 71 % more time and
15 to 44 % more memory on four guides of 2,304 to 69,120 tetrahedra. The shipped examples take 1.1, 4.8 and 5.2 s for 0.85, 5.5 and 4.2 s.

The matrix without its ports is that of a closed cavity. At a resonance of that cavity it is singular, though the guide is not. Every solve is
checked by its residual, and where that fails (within about 1e-13 of such a frequency) a second factor and an iteration answer.
On 44 such resonances, and beside them at 1e-15 to 1e-3 of the frequency, S was within 1.3e-10 of the solve with the ports written into the matrix; with loss, an absorbing face or three
ports, within 5.5e-11.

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
