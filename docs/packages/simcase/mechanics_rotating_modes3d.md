# Vibration of a spinning 3D component (`mechanics.rotating_modes3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_rotating_modes3d.md)

[Documentation home](../../README.md)

`mechanics.rotating_modes3d` finds how the natural frequencies of one supported `3d` component change with its rotation
speed (the Campbell diagram), which way each mode whirls, whether it is stable, and the critical speeds. It takes the
stress of the centrifugal force, spin softening and the Coriolis force into account.
[`galerkin.rotating_modes3d`](../galerkin/rotating_modes3d.md) holds the method and its limits. Geometry, mesh routes,
boundary names, supports and mechanical loads are those of
[`mechanics.prestressed_modes3d`](mechanics_prestressed_modes3d.md). [Studio](studio_3d.md#spinning-components)
opens, edits and runs this type.

The example [`rotating_overhung_rotor.json`](../../../examples/simcase/rotating_overhung_rotor.json) is a
10 × 10 × 100 mm steel shaft held at one end, which spins about its own axis:

```json
{
  "openphysics": "0.3",
  "name": "Square shaft that spins about its own axis, held at one end",
  "geometry": {"version": 1, "components": {"rotor": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 100},
    "background": {"material": null},
    "features": [{"name": "rotor", "type": "layers", "z0": 0,
                  "layers": [{"name": "rotor", "thickness": 100, "material": "steel"}]}]}}},
  "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3"}},
  "physics": {"rotor": {
    "type": "mechanics.rotating_modes3d",
    "supports": {"z0": "fixed"},
    "rotation_axis": [0, 0, 1],
    "position": ["5 mm", "5 mm", "0 mm"],
    "angular_velocity": {"unit": "rpm", "values": [0, 15000, 30000, 45000, 60000]},
    "axisymmetric_rotor": true,
    "critical_speed_count": 2,
    "mode_shape_speed": "30000 rpm",
    "mode_count": 4,
    "element_order": 2}},
  "mesh": {"element_size": "5 mm"}
}
```

```sh
python -m simcase run examples/simcase/rotating_overhung_rotor.json -o rotor
```

```python
from simcase import Document, run
result = run(Document.load("examples/simcase/rotating_overhung_rotor.json"))
result.frequency[2]                 # Hz in the rotating frame at 30000 rpm: 316.5, 1312.7, 4397.1, 5373.2
result.critical_angular_velocity    # rad/s: 5137.7, 5137.7 (49062 rpm), one for each bending plane
```

[`rotating_blade_oblique.json`](../../../examples/simcase/rotating_blade_oblique.json) is a blade at 45° to its rotation
axis, which its own spin bends far; it uses `"static_deformation": "large"`. Its 10 mm mesh is chosen for a short run.

## Keys

| Key | Meaning |
|---|---|
| `materials.<m>.youngs_modulus`, `.poisson_ratio`, `.mass_density` | as in [`mechanics.modes3d`](mechanics_modes3d.md) |
| `physics.<name>.rotation_axis` | required: the direction `[x, y, z]` of the axis, of any length. The body turns about it by the right-hand rule |
| `physics.<name>.position` | required: one point on the axis, with units. It has no default, because an axis through the origin is seldom meant |
| `physics.<name>.angular_velocity` | required: one speed, or `{"unit": "rpm", "values": [...]}` with 1 to 100 different speeds, each at least 0. In `rpm`, `deg/s` or `rad/s`; to turn the other way, reverse `rotation_axis` |
| `physics.<name>.supports` | `{boundary: "fixed" \| "roller"}`; this key or the next is required. The supports turn with the body |
| `physics.<name>.prescribed_displacement` | [single components](#supports-by-component) held at 0, such as `{"x0": {"y": "0 mm", "z": "0 mm"}}` |
| `physics.<name>.prestress_supports`, `.prestress_displacement`, `.traction`, `.gauge_pressure`, `.body_force_density` | optional static supports and loads, as in `mechanics.prestressed_modes3d`. They turn with the body, so its weight is not such a load unless the axis is vertical |
| `physics.<name>.static_deformation` | `"small"` (default) or `"large"`, [see below](#small-or-large-static-deformation) |
| `physics.<name>.critical_speed_count` | how many critical speeds to find, 0 (default) to 20; with `"small"` only |
| `physics.<name>.mode_shape_speed` | one of the speeds: the mode shapes and the static displacement are saved there. Absent, no shapes are saved |
| `physics.<name>.axisymmetric_rotor` | `true` declares that body and supports are axisymmetric about the axis, or have equal stiffness and inertia across it like a square shaft. The summary then gives [stationary-frame values](#two-frames) |
| `physics.<name>.mode_count` | required: how many modes of lowest frequency at each speed, 1 to 100 |
| `physics.<name>.element_order` | required: `1` (four-node tetrahedra) or `2` (ten-node tetrahedra). Linear tetrahedra lock in bending |
| `mesh.element_size` | required |

Heat keys are refused; a thermal prestress belongs to `mechanics.prestressed_modes3d`.

## Two frames

**Every `frequency` is measured in the frame that turns with the body.** A strain gauge on the rotor sees it; a probe on
the ground does not. `whirl` is the sense of the motion in that same frame: +1 a circle in the sense of the rotation, −1
against it, 0 no whirl.

With `"axisymmetric_rotor": true` the summary adds `stationary_frame` to each mode that is a circular whirl of the whole
section (|`whirl`| at least 0.95): the frequency \|Ω ± ω\| that a probe on the ground sees, and its `direction`,
`forward` or `backward`. The two senses are not the same thing. Above its critical speed a forward whirl is slower than
the body and therefore turns backward in the rotating frame: at 60000 rpm mode 1 of the example has `whirl` −1, and in
the stationary frame it runs forward at 818 Hz.

Other modes have `"stationary_frame": null` and the reason. Without the declaration there is no such value at all: a
body with two different bending stiffnesses has several frequencies in the stationary frame for one mode. The
declaration is yours; the run refuses it only when the two moments of inertia across the axis differ by more than 1 %.

## Critical speeds and stability

At a critical speed a frequency in the rotating frame is zero, so a force that turns with the body, such as an unbalance,
is in resonance. For an axisymmetric rotor this is the forward synchronous whirl. They are found directly, not from the
list of speeds.

Between the two critical speeds of a shaft with unequal bending stiffness a mode grows. That is a result, not an error:
`growth_rate` is positive, `stable` is `false`, and `unstable_speeds` lists the speed. Only the given speeds are checked.

## Small or large static deformation

`"small"` vibrates about the undeformed body with the stress of linear statics. That is right for a rotor that spins
about its own axis. A blade inclined to the axis is bent by its spin, and this form then gives wrong frequencies. When
the static solution turns or strains the body by more than 0.01, the run warns `W-LARGE-STATIC-DEFORMATION`, and
`static_deformation.first_speed_outside_range` in the summary names the lowest such speed of the list. Set
`"static_deformation": "large"` then: it finds the static shape at large rotations and vibrates about it. It takes several
times longer and warns above a strain of 0.05, where the linear stress-strain law ends.

The warning comes after the solve; `run --strict` then exits with 3, and `accept` acknowledges it. The same holds for `W-P1-LOCKING`
and `W-P2-THIN-PLATE`, of [too few elements in bending](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending), which come before the solve.

## Supports by component

```json
"prescribed_displacement": {"x0": {"y": "0 mm", "z": "0 mm"}, "x1": {"x": "0 mm"}}
```

- **The components are the global x, y and z of the frame that turns with the body**, not radial and tangential ones.
- **Both components across the axis** hold a face against every motion in its plane. It then can neither widen under the
  centrifugal force nor twist. It may still tilt and slide along the axis: a pinned end, not a bearing with a clearance or a
  stiffness.
- **One component across the axis** gives a support that is stiff in one direction and turns with the body. That is not a
  stationary bearing that is stiffer in one direction. It is refused with `"axisymmetric_rotor": true`, because the
  declaration would then be wrong.

**A shaft on two pinned ends** slides along its axis, and the document is refused with the name of that motion. Solve half
of the length and hold the axial component on the middle face, as above (`x1` is the middle).

> **Half a model leaves out critical speeds.** It has only the modes symmetric about the middle. The second, fourth, …
> critical speeds of the whole shaft are missing from the result, and nothing in the list shows the gap. Do not choose an
> operating range from such a list alone. The static loads must be symmetric about the middle too: half a model cannot hold
> any other load.

## A static state of its own supports

`prestress_supports` and `prestress_displacement` let the static solve hold the body in another way than the vibration does. Two things can then go
wrong, and each has a warning at `physics.<name>.prestress_supports`:

- `W-PRESTRESS-SUPPORT-RELEASED`: the static solve holds a face, or a component of one, that the vibration lets go. Its reaction is taken to stay on
  as a constant load.
- `W-PRESTRESS-UNSTABLE`, after the solve: the static loads and the centrifugal force have already buckled the body on
  `prestress_supports` alone, so the result belongs to no real state. `unstable_static_modes` at each speed counts the
  modes: the negative eigenvalues of the elastic and stress stiffness. Spin softening is left out, because a rotor above its
  critical speed has not buckled. With `"large"` the shape found is checked in the same way; a straight bar can be found
  straight although it has buckled.

The check costs one more factorization at each speed, only when `prestress_supports` is given.

## Results

The result format is `mechanics.rotating_modes3d-result-v1`, layout `rotating-modes3d-p1-node-regions-v1`
(`…-p2-node-regions-v1` at `element_order: 2`). `fields.npz` holds the mesh and the held components as in
`mechanics.prestressed_modes3d`, and

- `angular_velocity` (speeds,), `frequency`, `growth_rate` and `whirl` (speeds, modes);
- with `critical_speed_count`: `critical_angular_velocity` (count,) and `critical_displacement` (count, nodes, 3);
- with `mode_shape_speed`: the complex `mass_normalized_displacement` (modes, nodes, 3), time factor exp(−iωt), the static
  `displacement` (nodes, 3) and `relative_residual` (modes,).

`summary.json` has a table `speeds` with every mode's values. Each speed is sorted on its own: **the same index at two
speeds need not be the same mode**, and lines that cross are not followed.

A run and the direct engine calls on the same mesh give identical arrays. `simcase.solve_rotating_modes3d(doc, mesh)`
solves on an existing mesh or its read-back, and `simcase.check_rotating_modes3d` refuses what `run` refuses before the
solves. Export to other formats refuses this layout; read `fields.npz`.

Known only after a solve, and then refused with `E-DOMAIN` at `physics.<name>`: fewer critical speeds than asked, no
static equilibrium of the `"large"` form, a speed that is exactly a critical speed.

## Cost

Ten-node tetrahedra, four modes, one BLAS thread, Linux container, each case run alone. The time is that of the solves,
without meshing; the memory is the peak of the whole process.

| Case | Nodes | Speeds | Two critical speeds and mode shapes | Solve | Memory |
|---|---|---|---|---|---|
| example shaft, 5 mm | 1,681 | 1 | no | 0.9 s | 0.23 GB |
| example shaft, 5 mm | 1,681 | 20 | yes | 9.3 s | 0.24 GB |
| example shaft, 2.5 mm | 11,745 | 1 | no | 17 s | 2.3 GB |
| example shaft, 2.5 mm | 11,745 | 2 | yes | 76 s | 2.4 GB |
| shaft 210 mm long, 2.5 mm | 24,505 | 1 | no | 34 s | 4.7 GB |
| shaft 210 mm long, 2.5 mm | 24,505 | 2 | yes | 127 s | 4.8 GB |
| example blade, 5 mm, `"large"` | 5,589 | 1 | no | 5.9 s | 0.74 GB |

Each further speed is one more solve and needs no more memory. On the two larger meshes the critical speeds and the shapes
together took about as long as two further speeds. The size bound at `element_order: 2` is 25,333 nodes, and the largest case here is just below it. These
bodies are slender. **A compact body needs far more for the same number of nodes**: a 20 mm cube held on one face, at one
speed with its mode shapes, took 16 s and 0.85 GB with 3,179 nodes, and 184 s and 4.5 GB with 9,265 nodes. A compact body
near the size bound was not measured, nor was the bound of `element_order: 1`, 33,333 nodes.

## Validation

[Published problems as documents](verification_documents.md) compares this page's documents with published values.

Fixed before implementation (2026-12-23), in `tests/simcase/test_mechanics_rotating_modes3d.py` and
`tests/simcase/test_crosscheck_skfem_rotating_modes3d_documents.py`. Measured on Linux, Python 3.12, one OpenBLAS thread.
All are met. The beam is a geometrically exact one written for the tests; it shares no code with galerkin.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| RM1 | Both examples, and two materials with a traction and other static supports, both element orders, `"small"` and `"large"`, against engine calls with SI inputs written in the test; also on a read-back mesh and as saved | every array identical | identical |
| RM2 | A square shaft, L/b = 10, ν = 0, held at one end, ten-node tetrahedra of b/2, at 0, 0.5 and 1.5 times its first critical speed: four frequencies against the beam, relative to those at rest | ≤ 1 % | 0.067 % |
| RM3 | Its first two critical speeds | ≤ 1 % | 0.0084 % |
| RM4 | Its stationary-frame frequencies and directions | ≤ 1 %; every direction | 0.067 %; all |
| RM5 | The motion of its tip, rebuilt in the stationary frame from the saved shapes | frequency ≤ 1e-9; direction | 2.6e-15; all |
| RM6 | A b × 1.2b shaft between its two critical speeds: growth rate against the beam | ≤ 5 % | 0.010 % |
| RM7 | The blade of the example (5 mm mesh) at 810 rad/s, where its tip moves by a fifth of its length: `"large"` against the beam; `"small"` warns, the shaft of RM2 does not | ≤ 1 % | 0.43 % |
| RM8 | Two materials, an oblique axis and a traction against scikit-fem 12.0.2 on the saved mesh (its own static stress and matrices), six modes, both element orders | ≤ 1e-8 | 5.1e-15 |
| RM9 | At rest, against `solve_prestressed_modes_3d` with the same loads | ≤ 1e-9 | 1.1e-14 |
| RM10 | The rotor in mm, GPa and rpm, or m, Pa and deg/s | ≤ 1e-9 | identical |
| RM11 | Every shipped example of the other types before and after the change | every array identical | identical (98 documents, 1243 arrays) |
| RM12 | A 10 × 10 × 200 mm bar pressed at 600 MPa as a cantilever, then held at both ends and spun at 0 and 1000 rpm | warned; two unstable modes, as Euler's loads of 103 and 925 MPa give | as required |
| RM13 | The same just below and above the factor of a `mechanics.buckling3d` document (×(1 ∓ 1e-6)) | none; at least one | as required |
| RM14 | The shaft of RM2 with its supports repeated as `prestress_supports`, also above its critical speed | no warning; frequencies ≤ 1e-12 | none; within it |
| RM15 | The bar of RM12 at 150 and 600 MPa with `"large"` | not silent | warned, two unstable modes each |
| RM16 | A bar pressed by its own spin: the count at five speeds against a dense eigenvalue solve | equal | equal |
| RM17 | A face that only the static solve holds | warned, and listed as free | as required |
| RM18 | Both examples, and that of `mechanics.prestressed_modes3d`, before and after this check | every array identical | identical |
| P4 | A square shaft (20 × 20 × 400 mm, ν = 0) on two pinned ends, half of it, ten-node tetrahedra of b and b/2: its first critical speed, 17141.3 rpm for Timoshenko's beam | ≤ 1 %, falling | 0.075 %, 0.0044 % |
| P5 | Its next symmetric critical speed, 152,472 rpm | ≤ 2 %, falling | 0.66 %, 0.042 % |

P4 and P5 belong to the supports by component, registered later the same day; the other checks are in
`tests/simcase/test_mechanics_prestress_component_supports3d.py`. They check the supports: the gyroscopic term changes the two
speeds by 0.2 and 1.7 % only. RM12 to RM18 were fixed later the same day, before the check of the static state was written. RM1, RM9 to RM11, RM16 and
RM18 check consistency, not accuracy. RM2 on meshes of b, b/2 and b/4: 0.63 %, 0.067 %, 0.019 %.
Nineteen deliberate mistakes were tried one at a time, among them a reversed axis, `position` ignored, a load or a warning
dropped, table rows shifted against the speeds, and the rotating frame's sense written as the stationary one. Each made the
test file fail.

## Limitations

- **The supports turn with the body.** A stationary bearing cannot be written when it is stiffer in one direction than
  in another, nor can bearing or internal damping, which decide the stability of real rotors above their critical speed.
- Supports hold every node of a face. A shaft on two pinned ends can only be solved for its
  [symmetric modes](#supports-by-component).
- Constant speed only: no run-up, no unbalance response.
- Without `prestress_supports` a buckled static state has no warning of its own: it shows as an unstable mode
  (`stable: false`), unless the spin stabilizes it.
- With `"large"`, a critical speed is only seen as a frequency that falls to zero between two listed speeds.
- The size bound is 100,000 displacement unknowns, or 76,000 at `element_order: 2`. The matrices are assembled again for
  the critical speeds and for the shapes.
- Constant isotropic materials, bonded at every interface. Studio has a smaller limit of its own. Verified on Linux.
