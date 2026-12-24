# Example gallery

**English** | [한국어](locales/ko/pages/gallery.md)

Three small examples, each drawn by one script from inputs in this repository.
They show what the features produce. They are not acceptance evidence: each
item links to the validation report that holds the fixed gates.

Regenerate every picture from the repository root, after the
[installation](overview.md) with the test extra (`galerkin-refsol`) and, for the
ParaView output, the export extra (`meshio`):

```bash
python examples/simcase/gallery.py gallery-out
```

The output directory must be new or empty. The script also writes
`gallery.json` with the numbers quoted below; `--quick` uses coarse meshes and
is what the test suite runs. The pictures here were produced on Linux with
Python 3.12, NumPy 2.5, SciPy 1.18, Matplotlib 3.11 and Pillow 12.3.

## Transient heat in a plate

![Temperature of an internally heated plate over 60 s](gallery/heated_plate.webp)

A 10 cm square plate with uniform internal heating of 2 MW/m³. The left and
bottom edges are held at 300 K and the other two edges are insulated; the plate
starts at 300 K. The conductivity 237 W/(m K) and volumetric heat capacity
2.42 MJ/(m³ K) are typical handbook values for aluminium, used as approximate
example inputs. The 32 × 32 mesh is solved at 81 stored times up to 60 s; the
far corner reaches 323.3 K (+23.3 K) and is still rising slowly.

- Input: [`gallery_heated_plate.json`](../examples/simcase/gallery_heated_plate.json)
  (`thermal.transient2d`). A [still of the last frame](gallery/heated_plate.png)
  is also kept.
- With `meshio` installed the script also writes
  `heated_plate_paraview/fields.pvd`, the same result as a ParaView time series
  (see [Viewing in ParaView](packages/simcase/overview.md#viewing-in-paraview)).
- Validation: [transient heat validation](packages/galerkin/transient_heat_validation.md).
  This particular case was not checked for mesh or time-step convergence.

## Coaxial electrostatics and mesh convergence

![Potential between coaxial conductors and the L2 error under refinement](gallery/coax.png)

The potential between an inner conductor (radius 1, 1 V) and an outer conductor
(radius 3, 0 V) has the exact solution V = ln(3/r)/ln 3. The script solves it with
P1 elements on four meshes and plots the L2 error against the radial element
size. The error falls from 2.4 × 10⁻² to 4.1 × 10⁻⁴ and the last rate is 1.99,
matching the expected second order.

- Inputs: Python API (`annulus_mesh`, `l2_error` and the internal kernels
  `galerkin.kernels.assemble_stiffness` and `solve_dirichlet`), as in [`coax_convergence.py`](../examples/galerkin/coax_convergence.py).
- Validation: milestone M1 in [solver validation](packages/galerkin/milestone_validation.md).

## Modes of a 3D box cavity

![Electric field magnitude of four cavity modes on the mid-plane](gallery/box_cavity.png)

A vacuum box of 1 × 0.6 × 0.4 m with perfectly conducting walls, meshed with
30 × 18 × 12 subdivisions, and the four modes nearest 300 MHz. The panels show
|E| averaged over the tetrahedra crossing the mid-plane z = 0.2 m, normalized per
mode. The box sides differ, so these four modes are not degenerate. Their
frequencies are compared with the analytical box modes from `galerkin-refsol`:

| Mode (m, n, p) | Computed [MHz] | Analytical [MHz] | Relative difference |
|---|---|---|---|
| (1, 1, 0) | 291.27 | 291.35 | −0.027% |
| (2, 1, 0) | 390.13 | 390.24 | −0.030% |
| (1, 0, 1) | 403.26 | 403.61 | −0.086% |
| (0, 1, 1) | 450.13 | 450.38 | −0.056% |

- Input: [`gallery_box_cavity.json`](../examples/simcase/gallery_box_cavity.json)
  (`em.cavity3d`, `near_target` search; see its
  [search semantics](packages/simcase/cavity3d.md#search-and-failure-semantics)).
- Validation: [cavity API, units and convergence](packages/galerkin/cavity_solver.md).

## Guided examples

Each guide has one script, the picture it computes and a page that explains the input, the result and the
limits. Each script is run on its own and writes one PNG.

| Guide | Script | What the picture shows |
|---|---|---|
| [First cooling calculation: a chip in an air channel](packages/galerkin/conjugate_heat_tutorial.md) | [`chip_cooling_channel.py`](../examples/galerkin/chip_cooling_channel.py) | Air speed, and temperature in the air, board and chip |
| [First induction heating calculation: a rod in a coil](packages/galerkin/induction_heating_tutorial.md) | [`induction_heated_rod.py`](../examples/galerkin/induction_heated_rod.py) | Eddy-current loss density in the rod, and the steady temperature |
| [First layout optimization: a stiff cantilever](packages/galerkin/topology_optimization_tutorial.md) | [`cantilever_layout.py`](../examples/galerkin/cantilever_layout.py) | Optimized material layout, and compliance per update |
| [First motor calculation: flux lines and torque](packages/galerkin/rotating_machine_tutorial.md) | [`magnet_motor_torque.py`](../examples/galerkin/magnet_motor_torque.py) | Flux lines, and torque against rotor angle |
| [First acoustics calculation: a muffler](packages/galerkin/acoustics3d_tutorial.md) | [`muffler_transmission_loss.py`](../examples/galerkin/muffler_transmission_loss.py) | Pressure inside a muffler, and transmission loss against the plane-wave formula |
| [First freezing calculation: ice growing from a cold wall](packages/galerkin/phase_change_tutorial.md) | [`freezing_front.py`](../examples/galerkin/freezing_front.py) | Temperature and ice thickness, computed and exact |
| [First contact calculation: a roller on a block](packages/galerkin/contact2d_tutorial.md) | [`roller_contact.py`](../examples/galerkin/roller_contact.py) | Shear stress under the roller, and contact pressure against Hertz |
| [First electrostatics calculation: two traces on a circuit board](packages/galerkin/electrostatics_tutorial.md) | [`coupled_traces.py`](../examples/galerkin/coupled_traces.py) | Potential around two traces, and coupling against the gap |
| [First flow in time: oil around a shaft that starts to turn](packages/galerkin/transient_navier_stokes_tutorial.md) | [`shaft_spin_up.py`](../examples/galerkin/shaft_spin_up.py) | Oil speed at three instants, computed and exact |
| [First large deformation: a soft strip bent far](packages/galerkin/hyperelasticity3d_tutorial.md) | [`soft_strip_bending.py`](../examples/galerkin/soft_strip_bending.py) | Bent shapes, and tip drop against linear theory |
| [First vibration under load: a strip that changes pitch](packages/galerkin/prestressed_modes3d_tutorial.md) | [`heated_strip_modes.py`](../examples/galerkin/heated_strip_modes.py) | First frequency of a strip, and its square, against warming |
| [First spinning part: when does a blade resonate?](packages/galerkin/rotating_modes3d_tutorial.md) | [`spinning_blade.py`](../examples/galerkin/spinning_blade.py) | Campbell diagram of a blade, and its first frequency against speed |
| [First electrostatic actuator: a beam that snaps down](packages/galerkin/electrostatic_actuation_tutorial.md) | [`beam_pull_in.py`](../examples/galerkin/beam_pull_in.py) | A beam at pull-in, and its drop against voltage |
| [First ray tracing: a flat rod that focuses light](packages/galerkin/ray_tracing_tutorial.md) | [`graded_rod_lens.py`](../examples/galerkin/graded_rod_lens.py) | Rays through a graded rod, and focus against entry height |
| [First 3D heat document: a chip on a cooled plate](packages/simcase/thermal_steady3d_tutorial.md) | [`chip_stack.py`](../examples/simcase/chip_stack.py) | Temperature through the layers under a chip, run and by hand |
| [First 3D stress document: a loaded steel arm](packages/simcase/mechanics_elasticity3d_tutorial.md) | [`elastic_arm.py`](../examples/simcase/elastic_arm.py) | A bent arm with its stress, and its deflection against beam theory |
| [First 3D heat document in time: a chip that warms up](packages/simcase/thermal_transient3d_tutorial.md) | [`chip_warmup.py`](../examples/simcase/chip_warmup.py) | Temperature of a chip after it is switched on, run and by hand, with short and long time steps |
| [First 3D thermal stress document: a strip of two metals](packages/simcase/mechanics_thermoelastic3d_tutorial.md) | [`bimetal_strip.py`](../examples/simcase/bimetal_strip.py) | A warmed steel and brass strip: its deflection, and the stress through both metals |
| [First 3D vibration document: how a steel arm rings](packages/simcase/mechanics_modes3d_tutorial.md) | [`arm_modes.py`](../examples/simcase/arm_modes.py) | The six lowest motions of an arm held at one end, with their frequencies |
| [First 3D Joule heating documents: a copper strip that carries 232 A](packages/simcase/joule3d_tutorial.md) | [`current_strip.py`](../examples/simcase/current_strip.py) | Temperature along a strip that carries a current, and its warming and cooling |
| [First moisture documents: plastic on copper in damp air](packages/simcase/moisture3d_tutorial.md) | [`damp_strip.py`](../examples/simcase/damp_strip.py) | Moisture in a compound over four weeks, and the bending of a strip that swells |
| [First unit cell: a circuit board with copper vias](packages/simcase/homogenization_tutorial.md) | [`via_cell.py`](../examples/simcase/via_cell.py) | Temperature around the vias of a board, and its conductivity along and across them |
| [First busbar calculation: alternating current in two copper bars](packages/simcase/em_eddy_current_tutorial.md) | [`busbar_losses.py`](../examples/simcase/busbar_losses.py) | Current density in two bars at two frequencies, and their loss |
| [First insulation calculation: a direct voltage on oil and pressboard](packages/simcase/em_electroquasistatic_tutorial.md) | [`charging_insulation.py`](../examples/simcase/charging_insulation.py) | Field in two insulation layers over time, run and formula |

## Limits

- The script guards against a broken picture: the heated plate must warm up, the
  coax rate must exceed 1.8 and the cavity frequencies must agree within 1%.
  These are not the validation thresholds.
- Region-material results are not pictured in this gallery. Saved steady and
  transient region results do support [VTU/PVD export](packages/simcase/thermal_regions2d.md#vtu-and-pvd-export).
- Picture files are listed in the [asset inventory](assets.md).
