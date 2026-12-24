# State-space models of structures

**English** | [한국어](../../locales/ko/pages/packages/galerkin/structural_state_space3d.md)

`galerkin.structural_state_space3d.reduce_structure_3d` turns the small vibrations of a 3D solid into a few dozen equations with named forces in and named motions
out. `join_state_space` joins such models of several parts, so that a changed part is reduced again without the others. **A joined model carries no error
estimate of its own**; check that of each part.

```python
import numpy as np

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.structural_state_space3d import RigidInterface, join_state_space, reduce_structure_3d


def bar(start, length):                                           # quadratic elements: linear ones are far too stiff in bending
    box = box_mesh(length, 0.03, 0.02, 6, 2, 1)
    return QuadraticMesh3D(Mesh3D(box.nodes + [start, 0, 0], box.tets, tagged_faces=box.tagged_faces))


steel = dict(youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7850.0, stiffness_proportional_damping_coefficient=1e-6)
root, tip = bar(0.0, 0.2), bar(0.2, 0.1)
clamp = {(int(n), a): 0.0 for n in root.boundary["x0"] for a in range(3)}
seam = (0.2, 0.015, 0.01)                                         # both parts name the same reference point

first = reduce_structure_3d(root, rigid_interfaces={"seam": RigidInterface("x1", position=seam)}, mode_count=8,
                            prescribed_displacement=clamp, **steel)
second = reduce_structure_3d(tip, rigid_interfaces={"seam": RigidInterface("x0", position=seam), "end": RigidInterface("x1")},
                             mode_count=8, **steel)
arm = join_state_space({"root": first, "tip": second}, connections=[("root.seam", "tip.seam")])
print(arm.natural_frequency[:3], arm.frequency_limit)             # Hz

time = np.linspace(0.0, 0.05, 1001)
force = {name: 0.0 for name in arm.input_names}
force["tip.end.force_z"] = np.sin(2 * np.pi * 150.0 * time)       # N
history = arm.simulate(time=time, inputs=force)
deflection = history.output[:, arm.output_names.index("tip.end.displacement_z")]
print(abs(deflection).max(), arm.rebuild(history.state[-1], body="tip").shape)
```

## The model

    q'' + damping_rate q' + (2 pi natural_frequency)^2 q = input_matrix u,    y = output_matrix q

- A **`RigidInterface`** makes the faces of a tag move as one rigid body with a reference point (default: their centroid). It gives six inputs, `name.force_x` ...
  `name.moment_z` (N, N m), and six outputs, `name.displacement_x` ... `name.rotation_z` (m, rad). **Rigid faces stiffen the body**; use them where a
  stiff flange or bolted block sits.
- Further **inputs**: `TractionInput` (Pa) on faces and `BodyForceInput` (N/m³), each along a direction. Further **outputs**: `PointDisplacementOutput` (m) along a direction. The length of `direction` does not count: (0, 0, 2) means the same as (0, 0, 1).
- **Supports**: `prescribed_displacement` with zeros. A part with an interface may be free; its rigid motions come first, with frequency exactly 0.
- **Damping**: `mass_proportional_damping_coefficient` and `stiffness_proportional_damping_coefficient` as in the [harmonic solver](structural_harmonic3d.md), or one
  `modal_damping_ratio` for all modes.
- **Joining**: the reference points must coincide. Damping is kept when all parts have the same two proportional coefficients; otherwise give `modal_damping_ratio` to
  `join_state_space`.

`simulate` starts from rest and is exact for inputs that vary linearly between the times, or stay constant with `hold=True`. `frequency_response` uses the time factor
exp(−iωt). `rebuild(state)` gives the displacement of all nodes.

## Range and accuracy

The model holds the static shapes of the interface motions and loads, their first correction for inertia, and the `mode_count` lowest modes with
the interfaces held. The static response is that of the full mesh.

- `frequency_limit` is a third of the lowest such mode left out. Requests above it give a `StateSpaceRangeWarning`, and
  so do inputs that change by more than half their range within 1/(2π `frequency_limit`), in any number of steps, or have more than a tenth of their root mean square above it, and histories shorter than a fifth of a period of it.
  **These rules do not bound the error**: 9.9 % of an input on a resonance that the model leaves out gives an error of 81 % at 0.1 % damping.
- `estimated_relative_error` compares with full solves at five or six frequencies, with the damping of the model: the resonances whose
  error matters most, and always the lowest one. A model without damping has no finite response there, so it is checked with a trial damping ratio of 2 %. **It is measured there; it is an order of magnitude and not a bound**: at a checked resonance a review found it 2.5 times too small. With one `modal_damping_ratio` it leaves out what the ratio means for the modes that are
  not kept (at most 6e-5 in the cases below). **That was checked for a ratio of 2 % only**: at a ratio of 0.5, a review found an estimate of 1e-6 where the
  model was 1e-3 off. A joined model has no estimate.
- A load or an output point that supports hold in its direction does nothing: a `NoEffectWarning` names it, and its error is 0.
- The error of the mesh is not included. A `LockingWarning` tells when linear tetrahedra are much too stiff in the modes up to the
  limit or in the static response to an input, as in a rubber pad under a plate; use a `QuadraticMesh3D` for bending and for nearly incompressible bodies.
  For a static response it warns when its estimate reaches 10 % and says how much; for a mode from a frequency about 12 % too high. **No warning does not mean less than 10 %**: [a block or pad that moves 31 % too little passed](#linear-tetrahedra).

## Validation

The criteria were registered before the first run. "Full" is the full discrete problem with the same rigid faces, assembled in the test. The bar is
0.4 × 0.03 × 0.02 m, quadratic, clamped or free, with 5, 10 and 20 modes kept. Tests: `tests/galerkin/test_state_space_structure3d.py`.

| Case | Reference | Measured | Criterion |
|---|---|---|---|
| Natural frequencies up to the limit | full | 1.8e-7 | 5e-3, never below beyond rounding |
| Static response, condition number 4e7 | full | 2.2e-10 | 1e-9 |
| Clamped beam with a tip mass of 0.1 and 1 kg, 20 / 40 cells | beam theory | 0.48 / 0.24 % | 0.5 %, falling |
| Frequency response, 50 frequencies, 2 % damping | full | 4.5e-5 | 1e-2 of the largest response of each output |
| The same, clamped rod in tension | closed form | 3.0e-5 | 1e-2 |
| The same, beam with a tip mass | beam theory | 9 % | 1e-2: not met, see below |
| Error estimate against 50 other frequencies and all resonances, damping 0.1 %, 2 % and proportional | full | up to 1.7 times the estimate; with 2 % per mode 6e-5 above it | 3 times the estimate |
| Two parts joined: frequencies / response | full, one mesh with a rigid section | 1.6e-6 / 1.9e-7 | 5e-3 / 1e-2 |
| Rubber pad 10 × 100 × 100 mm between a held face and a rigid plate, linear, Poisson ratio 0.49, 0.499, 0.4999 / 0, 0.3 | – | warns / silent | warns / silent |
| The same pad, quadratic, 0.3 to 0.4999 | – | silent | silent |
| Pad 1 × 1 × 0.1 m under a traction, no interface: linear 0.4999 / linear 0.3 / quadratic 0.4999 | – | warns / silent / silent | warns / silent / silent |
| 20 random boxes: stored energy against the work put in | itself | never above | 1e-12 |
| Metres against millimetres; names in another order | itself | 1.7e-11, 1.8e-11 | 1e-9 |

The first run missed the frequency-response criterion against the full problem by up to 17 %, because the static shapes had no correction for inertia. It was added after that
result (post hoc), and the table shows the second run.

In that pad at 0.4999 the plate moves 5.8e-10 m per newton with linear and 1.73e-8 m with quadratic tetrahedra, 30 times as much.

Reviews found silent errors in earlier versions, which are fixed: that pad without a warning, since only modes were examined, a jump spread over several steps, a well-sampled input far above the limit (52 % off), and a slender part joined to a tiny
stiff one (17 % off in frequency).

**Registered, not met:** the response of the beam with a tip mass was to agree with beam theory within 1 % of its largest value. It is off by 9 % on 40 cells and 19 % on
20, at the first resonance. The first frequencies differ by 0.24 %, since beam theory leaves out shear and the held cross-section, and a resonance with 2 %
damping amplifies that difference many times.

Compared at equal fractions of each model's own first frequency (a comparison chosen after that result), the two responses differ by 0.5 % on 40 cells and 0.9 % on 20.

**Registered, not met:** a finer linear mesh of the pad, 20 × 50 × 50 cells at a Poisson ratio of 0.49 (about 164,000 components), was expected to give a
`LockingWarning`. It gave none. The expectation was wrong: with that mesh the plate moves only 1.2 % less than with quadratic tetrahedra on 4 × 24 × 24 cells.
With 4 × 16 × 16 linear cells it moves 11 % less, also without a warning (it gives one since the limit was lowered, see below); with 2 × 8 × 8 it moves 29 % less, with one. The large mesh was run once, outside the tests,
without the error estimate, whose factors did not fit in 11 GB.

### Linear tetrahedra

"Too stiff" is the part of the motion that is missing against quadratic elements on the same mesh, for the worst load of the model. The warning estimates it from the stress jumps
between elements and is given when that estimate reaches 10 %. **The estimate is too low**: read it as "moves too little by at least roughly that much". The pads are 10 × 100 × 100 mm; the numbers after the name are the Poisson ratio and the cells.

| Case | Too stiff | Estimated | Warning |
|---|---|---|---|
| Rubber pad, 0.49, 2 × 8 × 8 | 49 % | 31 % | yes |
| Rubber pad, 0.49, 4 × 16 × 16 | 24 % | 19 % | yes |
| Rubber pad, 0.47, 4 × 16 × 16, held out | 12 % | 9 % | no |
| Rubber pad, 0.45, 4 × 16 × 16 | 8 % | 6 % | no |
| Rubber pad, 0.3, 4 × 16 × 16 | 2 % | 2 % | no |
| Steel bar 100 × 20 × 10 mm, 4 / 8 cells through | 21 / 11 % | 20 / 11 % | yes |
| Steel plate 200 × 200 × 10 mm, 2 / 4 cells through, held out | 60 / 53 % | 52 / 46 % | yes |
| Steel L, 4 / 8 cells through, held out | 22 / 7 % | 21 / 7 % | yes / no |

**Registered, not met:** every case that is 10 % or more too stiff was to warn, also those held out. The pad at 0.47 is 12 % too stiff and gives no warning, since the estimate is 9 %. The limit was not moved after this result.

**Cases without a warning.** A review compared 102 pads and blocks under a uniform traction, linear against quadratic elements on the same mesh. It found no false alarm, but 50 cases that are
at least 10 % too stiff and silent, 39 of them at least 12 %. The estimate goes down to 0.24 of the true value in pads and 0.28 in coarse blocks:

| Case without a warning | Cells | Too stiff | Estimated |
|---|---|---|---|
| Steel block 50 × 100 × 100 mm sheared along its face, Poisson ratio 0.3 | 1 / 2 / 3 a side | 17 / 17.5 / 15 % | 4.8 / 6.2 / 6.8 % |
| The same, Poisson ratio 0 | 1 / 2 / 3 a side | 24 / 21 / 16 % | not recorded |
| Pad 5 × 100 × 100 mm, 0.48 | 1 × 5 × 5 | 31 % | 8 % |
| Pad 10 × 100 × 100 mm, 0.49 | 6 × 12 × 12 | 20.5 % | 9.7 % |

With linear tetrahedra, compare once with a `QuadraticMesh3D` before you trust a number.

### Very slender bodies

In a very slender body the motion is large and the strain small, so rounding matters. The stiffness therefore acts on the differences between nodes, in the
reduction and in the full solves of the estimate, which are corrected with it. Aluminium strips, 40 mm × 1 mm, one end held, rigid tip, 2 % damping:

| Strip, cells along it | Estimated error before | now | Static motion of the tip, error before | now | Response up to the limit, error before | now |
|---|---|---|---|---|---|---|
| 1 m, 25 | 1.9 % | 1.8e-5 | 9e-5 | 1.3e-6 | not measured | not measured |
| 2 m, 50 | 39 % | 1.3 % | 5e-3 | 1e-5 | 13 % | 0.02 % |
| 2 m, 100 | 60 % | 0.37 % | 5e-4 | 4e-5 | 1.5 % | 0.08 % |
| 4 m, 100 | 311 % | 32 % | 2.3e-2 | 3.5e-4 | 51 % | 0.7 % |
| L of 1.5 m and 1.5 m, 73 | 41 % | 0.05 % | 2.2e-2 | 4e-6 | 48 % | 0.008 % |

The last four columns compare with the same formulation in 80-bit arithmetic. The criteria for the strips (static 1e-4, 1e-3 and 3e-3 at 1, 2 and 4 m; estimate 1e-3 at 1 m, 3 % and
1 % at 2 m) were chosen after the study; that of the L (2e-3) before it was run. All are met.

**At 4 m the estimate is far too large**: the full solve that it compares with no longer settles at the first resonance. The strip of 8 m is refused.

**A stiff body on a soft support** behaves in the same way, and it need not be slender. The differences remove the rounding of a translation, not that of a rotation. Strip of
200 × 40 × 1 mm on a pad 10 mm long, or two 40 mm cubes joined by a blade 20 mm long; rigid tip, 4 modes:

| Case | Damping | Error | Estimate without the lowest resonance | now |
|---|---|---|---|---|
| Pad of 2 MPa | mass-proportional, 0.05 % at the first mode | 2.2 % | 0.47 % | 72 % |
| Pad of 7 MPa | 0.1 % | 0.18 % | 2.2e-5 | 56 % |
| Pad of 3 MPa | 0.1 % | 0.21 % | 3.8e-5 | 80 % |
| Blade of 0.1 mm | 0.1 % | 0.040 % | 8.8e-7 | 0.053 % |
| Blade of 0.04 mm | 0.1 % | 0.40 % | 5.3e-8 | 33 % |

Until 2026-12-23 the lowest resonance was checked only when it was among the five worst, so some of these errors were silent. A warning here is often a false alarm, but not always. With
much softer supports the model itself fails, and **a model with an estimate above 10 is refused**. The strip on the pad, damping 0.1 %:

| Pad | Error | Estimate | Result |
|---|---|---|---|
| 1 MPa | 0.4 % | 2.7 | given, with a large estimate |
| 300 kPa | 2 % | 9.6 | given, close to the limit |
| 70 kPa | 28 % | 17 | refused |
| 7 kPa | 96 % | 130 | refused |
| 700 Pa | 110 % | 1700 | refused |

**These numbers are for one mesh.** Rounding decides them, so they jump from mesh to mesh: on six meshes the error was 1.8 to 31 % at 70 kPa and 0.9 to 19 % at 300 kPa, with estimates of 13 to
150 and 1.7 to 16. At 70 kPa all six were refused, at 300 kPa two, and at 1 MPa none (error 0.4 to 2 %). The error at the resonance also falls with damping: on the mesh of the table, at 70 kPa,
28 % at a ratio of 0.1 %, 5.8 % at 0.5 % and 1.5 % at 2 %; the last two are given, with a warning.

**A model with an estimate below 10 is given and can still be useless.** A review found these errors on bodies of this kind; the first is the two cubes on a blade of 10 µm with 0.1 % damping:

| Estimate | Error |
|---|---|
| 7.0 | 290 % |
| 2.4 | 22 % |
| 1.2 | 57 % |
| 0.72 % | 1.6 %, without a warning |

Do not use a model whose estimate is far above 1 % without a comparison. A `simcase` document warns above 1 % (`W-MODEL-ERROR`), and `simcase run --strict` then fails; in Python read `estimated_relative_error`.

The rule was registered after the numbers of the table were seen. Two cases were held out: a 100 mm steel cube on a rubber pad 5 mm thick of 1 MPa, 10 kPa and 100 Pa, and a steel block on two unequal
rubber feet. Their errors are at most 1.2e-5 and none is refused: a soft support alone does no harm. **A model without damping is judged with a trial damping ratio of 2 %**, by the
same limits; with less damping than that the error at a resonance is larger. Until 2026-12-24 no resonance was checked without damping. The strip on a pad of 700 Pa, with a static
answer 5.4 % off, had an estimate of 2.2e-6 and is now refused, as are the two cubes on a blade of 5 µm (24 % off, estimate 7.4e-8).

**Registered, not met:** no estimate was to become smaller when the lowest resonance was added. For the shipped arm with a limit of 30 kHz the largest fell from 2.2e-5 to 1.6e-5.
The estimate is relative to the largest response, which is at that resonance and was not seen before.

Building takes 1.14 times as long with 28,431 components (criterion 1.3), and 1.12 times that when a sixth frequency is checked (criterion 1.25).

**Registered, not met:** the responses of the shipped example `state_space_arm` were to stay within 1e-9 of those before this change. One differs by 1.2e-9 at the first resonance.
The earlier result is itself 1.1e-9 away from the 80-bit one, the new one 2.9e-10.

Time on one core (reported, no criterion): with 7,749 displacement components 7 s to build, with 28,431 components 28 s; then 0.03 s for 2,000 steps.
A solid cube is the costly shape: a quadratic one with 46,875 components took 5 to 6 minutes and 3.2 GB, and one with 107,811 did not fit in 13 GB.

## Limits

- Isotropic linear elasticity and small motions: no contact, prestress, spin or changing interfaces, and no stress outputs.
- Interfaces are rigid and must not share nodes. [Craig–Bampton substructuring](substructuring3d.md) keeps every interface node elastic, but gives frequencies only.
- Material and geometry are fixed in the model.

[Files and FMUs](state_space_export.md) · [State-space models of heat](state_space3d.md) · [Structural modes](structural_modes3d.md) · [Harmonic response](structural_harmonic3d.md)
