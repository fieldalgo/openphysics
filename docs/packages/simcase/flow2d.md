# Steady 2D flow documents (`flow.stokes2d`, `flow.navier_stokes2d`)

[한국어](../../locales/ko/pages/packages/simcase/flow2d.md)

`flow.stokes2d` solves steady creeping (Stokes) flow of an incompressible viscous fluid on the
material regions of one version 1 component: `2d` (per metre of depth, with totals for the
component's `depth`) or `axisymmetric` ((r, z), no swirl, totals over the full revolution). The
solve is galerkin's [`solve_stokes`](../galerkin/stokes.md) on Taylor–Hood triangles: quadratic
(P2) velocity and linear (P1) pressure. Inertia is absent: the model holds for Reynolds numbers
well below 1. [Where it matters](#inertia-that-creeping-flow-leaves-out) the run says so, if the material gives a density.

```json
{
  "openphysics": "0.3",
  "name": "Creeping flow past a post in a channel",
  "geometry": {"version": 1, "components": {"channel": {
    "dimension": "2d", "length_unit": "mm", "depth": "40 mm",
    "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 4},
    "background": {"material": "glycerol"},
    "features": [{"name": "post", "type": "circle", "cx": 6, "cy": 2, "r": 0.6, "material": null}]}}},
  "materials": {"glycerol": {"dynamic_viscosity": "1.41 Pa s"}},
  "physics": {"flow": {
    "type": "flow.stokes2d",
    "prescribed_velocity": {
      "bottom": ["0 mm/s", "0 mm/s"], "top": ["0 mm/s", "0 mm/s"], "outer": ["0 mm/s", "0 mm/s"],
      "left": ["1 mm/s", "0 mm/s"]},
    "traction": {"right": ["0 Pa", "0 Pa"]}}},
  "mesh": {"element_size": "0.5 mm"}
}
```

This is `examples/simcase/flow_channel_post.json`; `examples/simcase/flow_pipe_axisymmetric.json` is
a pipe on an axisymmetric component.

## Navier–Stokes (`flow.navier_stokes2d`)

`flow.navier_stokes2d` takes the same documents with `"type": "flow.navier_stokes2d"` and a
`mass_density` (kg/m³, > 0) for every fluid material, and solves steady flow with inertia with
galerkin's [`solve_navier_stokes`](../galerkin/navier_stokes.md): Picard steps from the Stokes flow,
then Newton steps to a normalized residual of 1e-10. The summary adds `newton_residuals` (every step,
Picard first) and `iteration_count`. An iteration that does not converge is refused, `E-DOMAIN` at
`physics.<n>`, with the number of steps and the last residual; lower the Reynolds number. There is
no continuation from a lower Reynolds number in a document. A converged result is a steady laminar solution: there is
no turbulence model, and the solve can converge where the real flow is unsteady or turbulent. In a pipe or a channel
[the result gives the Reynolds number and warns](#reynolds-number-of-a-pipe-or-channel); in any other shape check
Re = ρUL/μ yourself. `examples/simcase/flow_lid_cavity.json`
is the lid-driven cavity at Re = ρUL/μ = 100 (element L/32; 6 steps, last residual 7.7e-15). A
`flow.stokes2d` document reports a `mass_density` as unused (`I-UNUSED-PROPERTY`).

## Reynolds number of a pipe or channel

A `flow.navier_stokes2d` result of one fluid in a straight duct gives `duct_flow` in the summary, and a line in the log:

| `shape` | Domain | Hydraulic diameter D_h |
|---|---|---|
| `pipe` | axisymmetric from r = 0, `right` a wall | 2 R |
| `annulus` | axisymmetric, `left` and `right` walls | 2 (R_o − R_i) |
| `plane channel` | `2d`, two opposite sides walls | 2 H |

`pressure_loss` is the mean pressure of the end where the fluid enters less that of the other, the entrance included. A `flow.stokes2d`
document, whose solve reads no density and gives no `duct_flow`, is warned as well when its material gives a `mass_density`.

A wall is a side held at [0, 0] over its whole length. `mean_speed` is the solved flow rate over the flow area, and
`reynolds_number` is ρ v D_h / μ. **Above `laminar_limit`, 2300, `simcase validate` and the run warn with `W-LAMINAR-LIMIT`**,
before the solve when a uniform velocity is given at an end: the laminar solution may not be the real pressure loss. Nothing is refused, and the solution is the same with or without the warning. If the check itself fails after the solve, the solution is returned all the same, with `W-CHECK-FAILED` at the physics entry in place of the Reynolds number; this holds for every kind that makes the check, and a document written wrongly is still refused before the solve.
2300 is the upper end of the pipe transition values collected by Dou (2005, arXiv:nlin/0501049, 1760 to 2300 on the
mean speed and the diameter), not a sharp bound. Patel and Head (1969, *J. Fluid Mech.* 38, 181–201) found transition
at 2000 in a pipe and at 1350 in a plane channel, the latter on the mean speed and the channel's full width 2h (Dou's
definition, Re = ρ U L / μ with L = 2h). On the hydraulic diameter 4h that is 2700, so for a plane channel 2300 warns
somewhat early; the value is kept for every shape. A disturbed inlet can become turbulent below these values, a very
smooth one can stay laminar far above them.

No number is given, and no warning, for any other domain (a void feature, a driven or moving wall, a side without a
wall, two different fluids) or for flow between the plates of an axisymmetric component. A `flow.stokes2d` run gives no
`duct_flow` (its solve reads no density): it is warned by reading the document, from the uniform velocity given at an
end, when its material gives a `mass_density`, and its run is judged by the creeping-flow inertia below. The [3D flow
documents](flow3d.md#reynolds-number-of-a-straight-duct) judge a round or rectangular duct.

### What the laminar limit does not judge

Every kind that solves a laminar flow judges it by this limit only in a straight pipe, annulus, plane channel or 3D
duct, empty of anything else: `flow.stokes2d`, `flow.navier_stokes2d`, `flow.stokes3d`, `flow.navier_stokes3d`, the
transient flows, the conjugate heat kinds, the fluid–structure kinds, the `flow` block of
[`species.transport2d`](species_transport2d.md) and the flow of [`flow.particles3d`](tracing3d.md). Not judged, with no
word:

- **a duct with something inside it** (a block to cool, a step, a post): it is not a straight duct, whatever its
  Reynolds number;
- **flow around a body** (a cylinder, a wing, an outer flow): it has no duct, and a transient flow past a body that sheds
  vortices at Reynolds 100 to 200 is a correct laminar flow, so a transient flow is judged only when it is a straight
  duct;
- **`flow.mhd2d` in a plane channel**, whose magnetic field can keep a flow laminar well above 2300: only the
  [duct kinds](mhd2d.md) judge that, by the Reynolds number over the Hartmann number. A `flow.mhd2d` run beyond its
  reach stops without converging, and its refusal does not name the Reynolds number.

Where the flow is not judged, compare the solved flow with a friction-factor or a published correlation before using
it, or refine the question to a duct that is.

## Inertia that creeping flow leaves out

`flow.stokes2d` and [`flow.stokes3d`](flow3d.md) solve slow flow. How much they miss depends on the shape more than on the Reynolds number. The pressure
drop against Navier–Stokes on the same mesh, at the Reynolds number of the entrance:

| Shape | Re 10 | Re 30 | Re 100 |
|---|---|---|---|
| a step or a sudden widening | 6 to 10 % | 19 to 27 % | 85 to 133 % |
| an orifice, a pipe that narrows to half | 7 to 9 % | 19 to 29 % | 44 to 62 % |
| a bend, a rib, a post | 1 % or less | 2 to 5 % | 7 to 25 % |
| a straight channel, uniform inlet, 10 gaps long | 1 % | 4 % | 11 % |
| a straight channel, developed inlet, 10 gaps long | 0.1 % | 0.4 % | 0.8 % |

**When the material gives a `mass_density`, the run judges this from the solved field and warns with `W-CREEPING-INERTIA`.** Nothing is solved again and the
result does not change. The pressure drop is then likely to be off by more than about 1 %, and by more as the speed grows; if a stress is given at both ends, it is the
flow rate. Take `flow.navier_stokes2d` or `flow.navier_stokes3d`, which read the same `mass_density`. At a high Reynolds number their steady laminar flow may not converge, or
may not be the real one.

The summary's `inertia_check` gives the `number`, its `limit` 0.0447 and the two parts, of which the larger counts:

- `first_order`: the kinetic energy the flow gains from the entrance to the outlet, over the friction. Where the fluid enters through an opening with a given traction, it
  also has to be brought up from a uniform profile.
- `second_order`: the square of inertia over friction in the whole flow, which is what remains in a bend or behind a post, where the two ends are alike.

The last stretch before a stress-free outlet is left out if the walls are straight there: creeping flow changes its profile at such an end, the real flow does not.

**What the limit was tested on.** It was fixed on 17 shapes and then held on 12 others in 2D, axisymmetric and 3D, 183 flows compared with Navier–Stokes: none that was more than 5 % off stayed
silent, none that was less than 1 % off was warned about. Of the 38 between, 10 were. In a duct shorter than about two gaps it can speak below 1 %.
It can also speak where two errors of opposite sign happen to cancel.

**Not judged**, with the reason in `inertia_check` (`"judged": false`) and in the log; this does not mean that the inertia is small:

- a material without a `mass_density`, or more than one fluid;
- a flow without exactly one entrance and one outlet, each one flat face: a driven lid, a moving wall, several outlets, a side left open;
- a velocity prescribed on a part of an opening only; a body force.

A check that fails on an error of its own (not one of these reasons) is not judged either, and `W-CHECK-FAILED` says so;
the result stands.

Peak speeds are not judged: no number that was tried told their error. The `flow` block of
[`species.transport2d`](species_transport2d.md) and the `"stokes"` flow of [`flow.particles3d`](tracing3d.md) are judged
the same way; `thermal.conjugate2d` and `thermal.conjugate3d`, which can also use a creeping flow, have no such check.

## Shared corners: the order of `prescribed_velocity` decides

This holds for single shared points. Two names that share whole mesh edges, such as a side and a selection on it, must give them the
same velocity; different ones are refused, and so is a traction on edges with a prescribed velocity, where it would have no effect.

**A point that two `prescribed_velocity` names both hold takes the value of the name written first
in the document.** Such points are the corners where an inlet meets a wall and the two top corners of
a driven lid. galerkin itself refuses two values at one point, so without this rule an inlet next to a
wall could not be written. Write the walls first:

```json
"prescribed_velocity": {
  "left": ["0 m/s", "0 m/s"], "right": ["0 m/s", "0 m/s"], "bottom": ["0 m/s", "0 m/s"],
  "top": ["1 mm/s", "0 mm/s"]
}
```

Here the lid's two corners are at rest (`[0, 0]`) and the rest of the lid moves at 1 mm/s. Written
with `top` first, the corners move with the lid. The summary's `corner_points_taken_from` says, for
each name, how many of its points took another name's value (`{"top": {"left": 1, "right": 1}}`).
JSON objects keep their key order when simcase reads and writes them (`model.json` included).

**An inlet beside a wall still carries the flow you prescribe.** Its corner point is at rest, so the quadratic velocity
falls to zero across the inlet's last element, and that alone would lose h/(3R) of a pipe's flow or h/(6H) at each wall
of a channel (h is that element's edge: 4.2 % at 0.8 mm in a 10 mm pipe). The velocity at the midpoint of that edge is
therefore raised, along the normal only, until the edge carries its part of v A: to 1.25 v on a planar component,
slightly more in the 2πr measure. The fields show this value there. Nothing is changed where the prescribed normal
velocity at the corner is already the wall's: a driven lid keeps its solution bit for bit.

The summary's `prescribed_flow` gives, for each name whose velocity has a net flow, the `requested` and the `actual` outward
flow rate and the number of `corrected_points`. An edge is left as written (`uncorrected_points`) when it is the whole
inlet, or when the change would exceed half the prescribed velocity. If the actual flow is then more than 1 % off, the run
adds the warning `W-PRESCRIBED-FLOW`; use a smaller `mesh.element_size`.

`prescribed_flow` does not show a leak through a wall. With the inlet written before the walls and a velocity that is not
parallel to them, the walls' corner points move with the inlet and fluid crosses the walls there: 1.6 % of the inlet's flow
through each wall of a 4 mm channel at 0.8 mm for a velocity of (1, 0.5) mm/s. A leak above 1 % of the largest
prescribed flow rate adds `W-PRESCRIBED-FLOW` at the wall. Write the walls first.

The [3D flow documents](flow3d.md) correct
the whole inlet by one factor instead.

## Input

- **Geometry**: one version 1 component, `2d` or `axisymmetric`, with a background material (the
  fluid). A void feature (`material: null`) is an obstacle; its border is the boundary `outer`. The
  mesh is the region mesh of the heat documents (`mesh.element_size`, `minimum_angle`, `controls`).
- **Materials**: `dynamic_viscosity` (Pa s, > 0), per region.
- **`prescribed_velocity`** (at least one name): `{boundary: vector}`, a constant `[x, y]` (on an
  axisymmetric component `[r, z]`) in the mechanics vector form, `["1 mm/s", "0 mm/s"]` or
  `{"unit": "mm/s", "values": [1, 0]}`. A wall is `[0, 0]`. An inlet may give a [velocity profile](#velocity-profiles)
  instead of a constant.
- **`traction`**: `{boundary: vector}` in Pa, `sigma n` with `n` outward, constant. A pressure outlet
  on a straight boundary is `-p n` written out (for `p = 2 Pa` on `right`, `["-2 Pa", "0 Pa"]`). Boundaries that share mesh
  edges, such as a side and a selection on it, may not both have one.
  A pressure-only end does not give developed (Poiseuille) flow next to it: the developed flow also has a viscous
  shear stress μ ∂u/∂n on that end, which varies across it and cannot be written as a constant traction. Expect the
  flow to turn near such an end; a longer channel keeps it away from the region of interest.
- **`body_force_density`**: a constant vector in N/m³.
- A boundary name is a side of the domain, a `boundary_tags` tag, `outer` or an exterior boundary
  selection. A boundary that no key names is **stress-free** (traction 0), so fluid may cross it;
  each one is reported as `I-DEFAULT-BOUNDARY` at `physics.<n>.traction.<boundary>`. Name the border
  of an obstacle as a wall.
- On an axisymmetric component the symmetry axis is not a boundary: galerkin sets `u_r = 0` on it,
  and a name `axis` is refused.
- The pressure has a zero mean (in the 2πr measure on an axisymmetric component) when every
  exterior boundary but the axis has a prescribed velocity; otherwise the stress-free and traction
  boundaries set it. The summary says which (`pressure_gauge`).

## Velocity profiles

A name in `prescribed_velocity` may hold a profile along its boundary instead of a constant vector. The documents that take
it are `flow.stokes2d`, `flow.navier_stokes2d`, [`flow.transient_navier_stokes2d`](transient_flow.md),
[`fsi.steady2d` and `fsi.transient2d`](fsi2d.md), and the `flow` block of [`thermal.conjugate2d`](conjugate_heat.md),
[`thermal.buoyant2d`](buoyant_flow.md), [`thermal.transient_buoyant2d`](transient_buoyant_flow.md) (constant in time) and
[`species.transport2d`](species_transport2d.md). The 3D documents take constants only.

```json
"left": {"profile": "fully_developed", "mean_velocity": ["0.2 m/s", "0 m/s"]}
```

```json
"left": {"profile": "table",
         "position": [["0 m", "0 m"], ["0 m", "0.1 m"], ["0 m", "0.41 m"]],
         "values": [["0 m/s", "0 m/s"], ["0.2 m/s", "0 m/s"], ["0 m/s", "0 m/s"]]}
```

- **`fully_developed`** is the laminar flow developed between two walls. `mean_velocity` is its mean over the section, not
  its largest value:

  | Section | Velocity | Largest |
  |---|---|---|
  | plane channel | 6 V s (1 − s), s from 0 to 1 across it | 1.5 V |
  | pipe (axisymmetric, reaching the axis) | 2 V (1 − (r/R)²) | 2 V |
  | annulus (axisymmetric) | the exact logarithmic profile | about 1.5 V |

  In a transient document `mean_velocity` may have time tables, like any velocity there; the shape stays.
- **`table`** gives velocities at points of the boundary, linear in between and constant in time. The points include both
  ends of the boundary and run along it in one direction, either one.
- **The boundary is one straight unbroken run of edges** of the fluid. Name each piece of a bent or interrupted inlet on its
  own.
- **The ends of a developed flow are walls:** each end lies on a boundary with the velocity `[0, 0]`, on a solid, or on the
  symmetry axis. An end at an open boundary, a moving wall or another inlet is refused: the developed flow is zero there, and
  the real one is not. Give such an inlet by a table, and an oblique one too: `mean_velocity` is
  normal to the boundary. A planar document has no symmetry side or slip wall, so half a channel cannot be written with this
  profile either.
- **Flow rate:** in the summary of the `flow` and `fsi` documents, `prescribed_flow` gives the exact flow rate of the profile as `requested`. A channel's and a pipe's profile
  is carried exactly on any mesh; an annulus or a table is interpolated between the mesh's points, and a difference above 1 %
  adds `W-PRESCRIBED-FLOW`.
- A profile that is zero at the walls does not depend on the order of the names. A table with another value at a wall follows
  the [shared-corner rule](#shared-corners-the-order-of-prescribed_velocity-decides).
- Not offered: formulas, tables that change in time, curved inlets. [Studio](workspace.md#2d-physics) opens, shows and runs
  such documents; it has no fields to edit a profile.

What it measured (registered before the code, 2026-12-23; `tests/simcase/test_velocity_profile.py`):

| Check | Criterion | Measured |
|---|---|---|
| Plane channel and pipe between two developed ends, Stokes and Re 100, even and uneven meshes | velocity within 1e-9 of the largest, pressure gradient within 1e-8 of 12 μV/H² and 8 μV/R² | met (3e-15 on the channel) |
| Annulus, radii 0.5 and 1, three meshes | order ≥ 2.7 in L2, at most 1e-4 on the third; gradient within 1e-3 | met: 3.10 and 2.96, 1.2e-5 |
| Flow rates: `requested` against the integral, `actual` against `requested` | 1e-12; 1e-9 (annulus 1e-4) | met |
| A table of the developed flow at the inlet's points, in either direction | the developed answer within 1e-12; the same bytes | met |
| A mean in time; a constant mean held | the flow rate at every time within 1e-9; the steady answer within 1e-6 | met |
| FSI1 written [as a document](fsi2d.md#validation) | inside the published values' bounds | met |
| Other units; a similar channel at the same Reynolds number | the same bytes; 1e-12 | met |
| The shipped examples of the eight kinds | the same bytes as before | met |
| The flow of `thermal.conjugate2d`, `thermal.buoyant2d` without gravity and `species.transport2d` | that of `flow.navier_stokes2d` within 1e-9 | met |
| A species inlet beside a wall of another concentration | the inflow c V H and the balance within 1e-9, either order the same bytes | met |
| Five injected faults | each fails a test | four at first; reading a table by its nearest point passed, and a test was added (post hoc) |

## Example: pressure loss in a pipe

```json
{
  "openphysics": "0.3",
  "name": "Water in a 10 mm pipe, 0.05 m/s",
  "geometry": {"version": 1, "components": {"pipe": {
    "dimension": "axisymmetric", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 5, "ymin": 0, "ymax": 500},
    "background": {"material": "water"}}}},
  "materials": {"water": {"dynamic_viscosity": "1.002e-3 Pa s", "mass_density": "998 kg/m^3"}},
  "physics": {"flow": {
    "type": "flow.navier_stokes2d",
    "prescribed_velocity": {"right": ["0 m/s", "0 m/s"], "bottom": ["0 m/s", "0.05 m/s"]},
    "traction": {"top": ["0 Pa", "0 Pa"]}}},
  "mesh": {"element_size": "0.8 mm"}
}
```

This is `examples/simcase/flow_pipe_pressure_loss.json`. `python -m simcase example flow_pipe_pressure_loss -o pipe.json` and
`python -m simcase run pipe.json` print `pressure loss between the ends of the pipe: 9.63301 Pa`. The run gives a flow that develops along the pipe. Take the
loss per metre from the pressure away from both ends, and check it against Hagen–Poiseuille, 128 μ Q / (π D⁴):

```python
import json, math
import numpy as np
f = np.load("pipe_results/fields.npz")
summary = json.load(open("pipe_results/summary.json"))
z, p = f["node_coordinates"][:, 1], f["pressure"]
mean = lambda at: p[abs(z - at) < 1e-3].mean()                       # the pressure is uniform across a developed pipe
slope = (mean(0.35) - mean(0.45)) / 0.10                             # Pa/m, away from both ends
flow = summary["volumetric_flow_rate"]["top"]["value"]               # m^3/s
print("pressure loss", slope, "Pa/m; Hagen-Poiseuille", 128 * 1.002e-3 * flow / (math.pi * 0.010**4), "Pa/m")
print("flow over the inlet's v A", flow / (0.05 * math.pi * 0.005**2))
```

```text
pressure loss 16.098789173331333 Pa/m; Hagen-Poiseuille 16.032000000000004 Pa/m
flow over the inlet's v A 1.0
```

- **The flow is v A**, although the wall holds the inlet's corner point at rest: see
  [shared corners](#shared-corners-the-order-of-prescribed_velocity-decides). The last digits of both numbers can differ on
  another computer.
- **The gradient is 0.4 % above Hagen–Poiseuille** because the flow is still developing slightly there: a laminar profile
  needs about 0.06 Re D, here 0.3 m.
- **The whole pressure drop**, 9.63 Pa here, **is larger** than the slope times the length by the entrance loss, where the profile develops.
  It rises with a finer mesh at the inlet corner: 9.70 Pa at 0.4 mm, 9.75 Pa at 0.25 mm.
- **Laminar only.** The summary gives Re = ρ v D / μ of the solved flow (`duct_flow`, here 498). Above
  about 2300 a real pipe flow is turbulent, but the solve still converges to a laminar one, with the warning
  `W-LAMINAR-LIMIT`: at 1 m/s (Re 9960) this pipe, 1 m long, loses 750 Pa between the mean
  pressures of its ends where the Blasius friction factor gives 1580 Pa. Use a friction-factor formula there; the
  [Spalart–Allmaras solver](../galerkin/rans.md) is experimental and planar.

## A shallow channel: the floor and the ceiling are not in 2D

**`depth` only multiplies the totals.** A channel drawn from above has walls at its sides, but no floor and no ceiling, and their
friction is missing however small `depth` is. A microchannel 200 µm wide, 50 µm deep and 20 mm long takes 1,899 Pa to pass 10 µL of
water in a minute (the exact series of a rectangular duct). Drawn from above with `"depth": "50 um"` it comes out at 103 Pa, with the right flow rate.

`W-SHALLOW-DEPTH` says so when a floor and a ceiling would add more than 10 % to the pressure loss, which in a
straight channel is up to a depth of about 7 widths. It gives the factor, 19 here. What to do:

- **Closed below and above**: solve it in 3D. In [`flow_duct_stokes3d.json`](../../../examples/simcase/flow_duct_stokes3d.json) set
  `length_unit` to `um`, the section to 200 × 50, a length and layer `thickness` of 400, the inlet speed to 16.667 mm/s (flow rate / area)
  and `element_size` to 16 µm. The pressure falls by 95 Pa per millimetre between 0.14 and 0.35 mm, or 1,900 Pa over 20 mm. Read the slope there: the largest pressure and the `pressure_loss` of the run hold the entrance.
- **Much wider than deep**: draw the side view, so that the 2D width is the gap. For this channel that gives 1,600 Pa, 16 % low.
- **Open below and above**, or a slice of something long: write `"depth": null`.

The factor comes from the solved 2D flow: the friction that its speeds would have in a gap of this depth, against its own. It is exact for a long straight
channel. In 10 channels with posts, necks, bends, a split and dead-end grooves, most at two depths, it was 0.99 to 1.13 times the 3D value (the ratio of the
viscous dissipations). It was compared on slow flows only: it weighs friction alone, so in a faster flow, where inertia takes part of the pressure, it can
say too much. A flow in the open, around a body or over one plate, is not warned about.

## Corner triangles are split

Taylor–Hood loses its inf-sup stability on a triangle whose three vertices all lie on
prescribed-velocity boundaries, and galerkin refuses such a triangle. The mesher makes one where
two prescribed boundaries meet (an inlet and a wall), and in a channel one element layer thick. For
the shipped documents at ten element sizes from 1 mm to 0.2 mm, the solver refused 6 of 10 pipe
meshes and 9 of 10 channel meshes before this step. So, before the solve, each such triangle is
split at its centroid into three; the new node is interior and has no prescribed velocity, the
triangles keep their region, and the boundary is unchanged. **The saved mesh (`node_coordinates`,
`triangles`, `triangle_regions`) is the split mesh**; the summary's `split_corner_triangles` gives
the count (0–2 for the shipped documents). The split is deterministic, and only this solve uses
it: the document's region mesh, which other kinds read, is not changed.

## Refusals

Before the solve: no `prescribed_velocity` (`E-KEY-MISSING`); an unknown boundary name
(`E-SELECTION-UNKNOWN`); the axis; a vector without exactly two entries (`E-VALUE-FORM`); one name in
both keys; a viscosity ≤ 0 (`E-DOMAIN`) or missing (`E-PROPERTY-MISSING`); no background material; a
flat geometry block; a [velocity profile](#velocity-profiles) with missing, unknown or unequal entries, at its key; a study other than `{"type": "single"}`; `results.plots`. After meshing,
galerkin's own refusals at `physics.<n>` (`E-CONTRACT`) in its words: a nonzero net flux through a
boundary that is prescribed everywhere, a disconnected mesh. A profile whose boundary is bent or in pieces, whose ends are
not walls, that does not cross its boundary, or whose points miss it is refused at its name (`E-CONTRACT`).

## Mesh once, solve on it (Python)

`simcase.flow2d_mesh(doc)` returns `(mesh, {region: material})`, the region mesh `run` meshes (before its corner
split), and `simcase.solve_flow2d(doc, meshed)` solves on it: the corner split, galerkin's solve and the result, equal
to `run`'s arrays bit for bit (`tests/simcase/test_flow2d_exports.py`). A boundary name without mesh edges is refused
by both, as by `run`.

## Results

`result_format` `flow.stokes2d-result-v1` or `flow.navier_stokes2d-result-v1`, `field_layout` `flow2d-taylor-hood-p2p1-v1` (planar) or
`flow-axisymmetric-taylor-hood-p2p1-v1`. `fields.npz`:

| Array | Shape | Unit / meaning |
|---|---|---|
| `node_coordinates` | (N, 2) | m; (x, y), or (r, z) |
| `triangles`, `triangle_regions` | (M, 3), (M,) | connectivity; region index (`region_names` in the summary) |
| `edges` | (E, 2) | the node pairs of the P2 edge midpoints |
| `velocity` | (N + E, 2) | m/s at the nodes, then the midpoints of `edges` |
| `pressure` | (N,) | Pa at the nodes |
| `pressure_error_estimate` | (N,) | Pa, the estimated error of `pressure` ([error of the pressure](../galerkin/stokes.md#error-of-the-pressure)); saved only with the warning below |

The summary adds `pressure_gauge`, `corner_points_taken_from`, `split_corner_triangles`, `prescribed_flow`, the
minimum and maximum pressure, `maximum_pressure_error_estimate` (Pa; the run adds `W-PRESSURE-UNCERTAIN` when it is too large
for a region or a reaction force), the outward volumetric flow rate through every boundary tag
(`volumetric_flow_rate_per_depth` in m²/s with `volumetric_flow_rate` for the depth; m³/s over the
revolution on an axisymmetric component), the minimum and maximum wall shear stress along each
prescribed-velocity name (`wall_shear_stress_range`, Pa; the same sign whether a side or a selection names the wall; before the
2026-12-23 correction the sign of a selection's values could differ from edge to edge), the viscous dissipation, `duct_flow` of a
[pipe or channel](#reynolds-number-of-a-pipe-or-channel), and on an
axisymmetric component the axial `reaction_force` per prescribed name. Studio runs these documents on
its [2D physics](workspace.md#2d-physics) page (edit, run, Cancel, field maps, arrows, streamlines, boundary flow
rates and forces), and `export_fields` refuses the layout by name.

**`I-CORNER-MAXIMA`: the largest pressure and wall shear grow with the mesh.** Where two prescribed velocities that differ meet, an inlet or
a moving lid beside a wall, the exact stress grows as one over the distance to the corner and has no limit. The summary's largest and smallest pressure
and wall shear are then those of the last element, and grow with every refinement: in `flow_channel_post` the largest pressure is 60, 75 and
126 Pa with elements of 0.5, 0.25 and 0.125 mm. In a long channel its own pressure loss is most of the largest pressure, and the growth is less: 7 to 10 %
per halving at a length of 60 heights, in a review. The forces on the walls that meet there and the dissipation grow too, by a few per cent per
halving. Read flow rates, or the pressure and the shear away from these corners. The note names the corners; it is also given by
[`flow.stokes3d` and `flow.navier_stokes3d`](flow3d.md), the [transient kinds](transient_flow.md) (where the velocities differ at any output time), `flow.particles3d`, [`flow.mhd2d`](mhd2d.md) and the `flow` block of [`species.transport2d`](species_transport2d.md).
Two other corners have an extreme value that depends on the mesh, without this note: where a wall meets an open end, and a wall corner that
points into the flow, such as the edge of a step (in a review, the smallest pressure of a step channel went from -0.010 to -0.161 Pa between 0.25 and 0.031 mm).

## Validation (2026-12-15)

Registered before the implementation, with an addendum for the corner split;
`tests/simcase/test_flow2d_stokes.py`.

| Check | Result |
|---|---|
| F1: `run` against a direct galerkin call on the mesh `run` passed, with the test's own arguments and corner callbacks; SHA-256 of velocity and pressure | equal: the channel and the pipe (since 2026-12-23 the test's own arguments include the inlet correction) |
| F2: closed forms P2–P1 holds exactly, to 1e-10 of their scales: planar Couette with end tractions ±μU/H (velocity, pressure, flow rate UH/2, wall shear μU/H); hydrostatic box, planar and axisymmetric (zero-mean pressure −ρg(y − ȳ)); axisymmetric rigid translation; key order on a driven lid | met |
| F3: each refusal above (the engine not called before the solve); a nonzero net flux through a closed boundary, real input | met |
| F4: Studio routes and VTU export refuse as described | met (2026-12-15; since 2026-12-22 Studio runs these documents on its 2D physics page) |
| F5: both shipped documents at ten sizes solve; the count equals the test's own count; none remains; region areas kept to 1e-12; Couette exact on a mesh with 16 split triangles | met; counts channel 2, 1, 2, 0, 2, 2, 2, 2, 2, 2 and pipe 0, 1, 1, 0, 1, 1, 1, 0, 0, 1 (1 mm to 0.2 mm) |

The Navier–Stokes type (`tests/simcase/test_flow2d_navier_stokes.py`): F1 bit equality for the channel with
water at Re 12 on the post (met); planar Couette at Re 100 exact to 1e-10 (met); `mass_density` missing, 0 or
negative refused, and a stand-in non-converging iteration refused at `physics.<n>` (met). Recorded (expected
before the run): R1, the lid-driven cavity at Re 100, minimum u/U on the vertical centre line −0.21404 at
y/L = 0.458 against Ghia, Ghia & Shin (1982) −0.21090 at 0.4531 (1.5 %, expected within 2 %); R2, 6
nonlinear steps for the cavity and for the channel, last residuals 7.7e-15 and 6.6e-15.

The inlet flow correction (2026-12-23, registered before the implementation; `tests/simcase/test_flow2d_prescribed_flow.py`):

| Check | Result |
|---|---|
| Q1: the solved flow rate is v A within 1e-12, pipe and channel, three element sizes, both types | met |
| Q2: Stokes flow more than three diameters from the inlet has the Poiseuille pressure gradient at v A within 1e-4, three element sizes | **registered, not met** as first measured: 1.2e-4 for the channel at 1.6 mm, every other case met. The window ended 1 H from the outlet, whose stress-free end turns the flow. Post hoc, in a longer channel with the window ending 2 H from the outlet: 1.5e-8 |
| Q3: a downstream gradient of a developing Navier–Stokes channel changes by half or less at each halving of the element, the last change under 1 % | **registered, not met** at the first halving since the mesher keeps its triangles Delaunay while it smooths: 21.452, 21.327, 21.140, 21.081 Pa/m at 1, 0.5, 0.25, 0.125 mm, changes 0.125, 0.187, 0.059. The 1 mm mesh is now nearer the limit, so its change is small; from 0.5 mm on the criterion holds. On the earlier meshes it was met: 21.804, 21.329, 21.139, 21.080 Pa/m |
| Q4: a driven lid is bit for bit the solution of the corner rule alone, whichever name is first | met |
| Q5: a parabola that is zero at the wall is changed by exactly zero (function `boundary_values`) | met |
| Q6: one element across the inlet, or a change above one half, leaves the prescribed values and warns above 1 % | met |

Also checked: a JSON round trip (and `model.json`) keeps the key order, the corner counts and the
result bit for bit; the split leaves the region mesh unsplit; two runs give the same split mesh.

## Limits

- Steady flow only ([transient](transient_flow.md) flow has its own kinds). Only a velocity may vary along a boundary
  ([profiles](#velocity-profiles)); tractions and body forces are constant. No outlet backflow treatment.
- P2 velocity on straight-sided triangles: a curved boundary is its polygon.
- The wall shear is galerkin's value at the edge midpoints; the summary gives its range, not a force.
- Not in multiphysics documents, the shape derivative or VTU export. Studio runs them on its
  [2D physics](workspace.md#2d-physics) page.
