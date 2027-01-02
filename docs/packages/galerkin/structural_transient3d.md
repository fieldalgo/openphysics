# Transient structural response in 3D

**English** | [한국어](../../locales/ko/pages/packages/galerkin/structural_transient3d.md)

Use `galerkin.structural_transient3d.solve_structural_transient_3d` to calculate
how a solid moves under a time-dependent mechanical load or after release from
an initial displacement. The model uses small-strain isotropic linear
elasticity, consistent tetrahedral mass and optional Rayleigh damping. A pulse
can excite several modes at once. The mesh is a `Mesh3D` (linear tetrahedra, which
are too stiff in bending) or a straight-sided `QuadraticMesh3D` (ten-node
tetrahedra); on the latter N counts the edge nodes too, supports must hold them, the
stress is the volume mean of each element, and `section_resultant` is refused.

```python
import numpy as np
from galerkin import box_mesh
from galerkin.structural_transient3d import solve_structural_transient_3d

mesh = box_mesh(0.12, 0.018, 0.012, 12, 2, 2)
clamp = {(int(n), a): 0.0 for n in mesh.boundary["x0"] for a in range(3)}
time = np.linspace(0.0, 0.006, 601)
end_area = 0.018 * 0.012

def end_load(t):
    duration = 0.0005
    force = 0.5 * (1.0 - np.cos(2 * np.pi * t / duration)) if t <= duration else 0.0
    return (0.0, 0.0, -force / end_area)  # Pa, maximum total force 1 N

response = solve_structural_transient_3d(
    mesh, youngs_modulus=70e9, poisson_ratio=0., mass_density=2700.,
    prescribed_displacement=clamp, time=time, traction={"x1": end_load},
    mass_proportional_damping_coefficient=16.,
    stiffness_proportional_damping_coefficient=8e-6,
    sample_indices=[0, 50, 100, 300, 600],
)
```

Enter coordinates in m, Young's modulus in Pa, density in kg/m³ and endpoint
times in s. Young's modulus, Poisson's ratio and density may vary by tagged
material region. Each prescribed displacement component is stationary and
zero. An empty support mapping allows free rigid motion. Give real
`initial_displacement` and `initial_velocity` as nodal arrays of shape
`(node_count, 3)`; omitted fields start at zero. Their held components must
be zero. Initial acceleration follows from mass equilibrium with the load at
the first supplied time.

`body_force_density` (N/m³) is uniform over the volume and `traction` (Pa)
maps exterior face tags to loads. For either, give a Cartesian vector, a
sequence of vectors with one row per time, or a function returning a vector
at each supplied time. Include changes in load on the time grid. The stored
indices select outputs from the complete integration. The grid can be
nonuniform. State and load histories use the supplied time origin.

| Result at each stored time | Unit |
| --- | --- |
| Nodal displacement, velocity and acceleration | m, m/s, m/s² |
| Element stress tensor | Pa |
| Applied nodal force and external support reaction | N |
| Kinetic energy, elastic strain energy, cumulative dissipated energy and signed external work | J |

The support reaction includes inertia, damping, elastic force and applied
loading. With **M**, **K** and **C** denoting mass, stiffness and damping, the
system is **M a + C v + K u = f + reaction**. Rayleigh damping uses
**C = αM + βK**, with α in 1/s and β in s. Setting both coefficients to zero
gives undamped motion.

Time integration uses the average-acceleration Newmark method (γ = 1/2,
β<sub>N</sub> = 1/4). For a linear model the undamped method introduces
no numerical damping. Select the time step by checking the period, amplitude
and other outputs under refinement. The [Newmark method description](https://opensees.github.io/OpenSeesDocumentation/user/manual/analysis/integrator/Newmark.html)
provides the update equations. The matrices are symmetric positive definite and are factored with a symmetric ordering
without partial pivoting, except those of a body with a free rigid motion, whose rigid coordinates make dense rows: they
keep the previous factor (COLAMD) and its bits. The change to it on 2026-12-24 moved the results by rounding, about as much as they already
differed between processors: by at most 2.5e-11 of the largest displacement, stress and reaction in the compared cases
and 3.7e-8 of the acceleration of a thin plate.

At any stored time, kinetic plus strain energy plus cumulative dissipation
equals initial kinetic plus strain energy plus signed external work, up to
solver roundoff. Work uses mean endpoint load times step displacement.
Dissipation uses midpoint velocity and the Rayleigh damping matrix over
each step. This balance includes steps between the selected outputs.

## Too few time steps

`FewStepsWarning` follows the solve when the motion has fewer than 10 time steps per period (`steps_per_period` on the warning). The
method then lengthens the period by π/N / atan(π/N) − 1, for N steps per period, and the times saved can miss the peaks:

| Steps per period | 4 | 5 | 8 | 10 | 20 | 40 |
|---|---|---|---|---|---|---|
| Period too long by | 18 % | 12 % | 4.9 % | 3.2 % | 0.8 % | 0.2 % |

The method keeps the velocity and displacement amplitudes of a mode in the exact ratio ω at any step, so the period is read from
the solution itself, weighted by displacement. On a bar with a step load it read 3.85, 9.94 and 19.65 steps for a true 4,
10 and 20.

- **The lag adds up over many periods.** At 20 steps per period a history is a sixth of a period late after 20 periods. The warning
  is also given with more than 10 steps per period, in other words, when the lag puts the displacement at a given time off by more
  than 20 % of the largest one (`history_error`, an estimate, 1.4 times the true error in the median). The largest displacement is right then: in 151 such
  runs it was within 3.2 %. The estimate takes the lag of each step at the period of the motion and the amplitude that damping has left. Of 620
  new runs that were off by more than 20 % one stayed silent, and 5 of 372 within 10 % were told (2026-12-24); those were boxes under a step load. It is
  not made for a load that varies in time, which the motion can follow without a lag.
- **registered, not met**: at most 5 % of the histories off by more than 20 % stay silent. In an independent check on bodies in which several
  modes mix (angles, plates held on two edges, a bar with a heavy tip, frames; step loads, releases and initial velocities) 67 of 962
  did (7 %), under step loads 20 of 273, off by up to 33 %. None of 170 within 10 % was told. The estimate has one period for the whole motion.
- `time_step` on the warning is the longest step advised: 20 per period, or fewer seconds where the history should come within about 10 %. It is an
  estimate: solved again with it, 185 late runs of the boxes came within 7 % in the median and 27 % at worst, and 247 of the other bodies under step
  loads within 14 % and 36 %, 57 of them still off by more than 20 % and mostly without a warning. Halve it once and compare.
- **Support reactions can miss their peak without a warning.** Faster modes set them than the displacement, by which the period is
  weighted: of 246 runs whose largest reaction was off by more than 10 %, 60 were silent, by up to 39 % in another sample. Halve the step once and
  compare when they matter.
- One number is given for the whole model: a fast part that moves little beside a slow one is not reported.
- A run shorter than half a period reads too few steps (9.5 for a true 20 in a quarter period), and a run that is meant to
  reach rest in a few long steps is reported.

Four-node tetrahedra are too stiff for a slender or thin solid: with fewer than 6 across the thickness, deflections come out
too small and frequencies too high, and the solver [warns](slender_solid3d.md).

## Slender bodies

Every step and every endpoint is checked for equilibrium. In a body much longer than it is thick the rounding of the
assembled stiffness alone fails these checks: a bar of 40 cells 200 times as long as thick was refused with 20 steps a
period although its displacement was right to 2e-7. When a check fails, the path is now taken again from the start. All
elastic forces are then those of the element stresses, from displacements relative to each element's first vertex, and
every step is corrected with its factor until it settles, as in
[static solves](elasticity3d.md#rounding-in-slender-bodies). The acceleration follows from the change of the velocity over the
step, because solving for it would amplify the last digits of the displacement. Load functions are called a second time.

`rounding_correction` is empty for a path without corrections. Otherwise it is `(velocity, strain rate)`: the largest that one
step left uncorrected, relative. A path is refused when more than 1e-4 or 1e-2 is left. Paths that pass every check keep their
result bit for bit.

Criteria registered before the implementation (2026-12-23), for bars 300 to 5000 times as long as thick, held at one end or
both, Poisson ratios 0.3 and 0.49, with and without damping, 20, 200 and 2000 steps a period, in metres and millimetres, on
OpenBLAS's SkylakeX, Haswell and Prescott kernels, against the same steps with element forces in 80-bit arithmetic:

| Check | Criterion | Measured |
|---|---|---|
| Range, 40 steps | no refusal | met, 360 paths |
| Displacement of corrected paths | ≤ 1e-9 of its largest | 2.0e-12 |
| 400 steps, with and without damping | the same, and the energy balance holds | 2.9e-13; met |
| Free bars of ratio 100 to 3000 | no refusal, momentum within 1e-10, displacement within 1e-9 | 2.9e-15 and 1.9e-14; none needed a correction |
| Estimate | no error above 1e-12 is more than 10 times it | **registered, not met**: one of 329 corrected paths, an error of 2.0e-12 with an estimate of 1.9e-13 |
| Time | at most 3 % more without a correction | within the scatter; corrected paths took 4.5 and 5.0 times as long at 11,325 and 44,247 unknowns |

The acceleration of corrected paths was within 1.4e-9 (not a registered criterion). That of a slender path that passes the
checks is less exact than its displacement: up to 2.6e-5 off, with a displacement 1.1e-7 off.

**A slender path that passes the checks is not corrected and can be less exact than that**, with an empty `rounding_correction`,
above all when the body moves far. A bar released from a bent shape 0.1 x² m (1 m long) was off by, in displacement:

| Length/thickness | 60 steps of T/20 | 600 steps of T/20 | 600 steps of T/200 |
|---|---|---|---|
| 300 | 1.7e-6 | 1.7e-5 | 6.5e-7 |
| 1000 | 1.3e-5 | 7.8e-5 | 6.9e-5 |

T is the first period. The error grows with the number of steps. Shorten the path, or use a frame document for such a body.

The [3D section loads guide](solid_section3d.md) shows how to measure force and moment through a solid.

## Pulse and release of a cantilever

The [runnable example](../../../examples/galerkin/structural_transient_3d.py)
clamps one end of a 120 × 18 × 12 mm beam. The free end receives a smooth
downward force with a maximum of 1 N over 0.5 ms. Its impulse is 0.25 mN·s.
The assumed material has Young's modulus 70 GPa, density 2,700 kg/m³ and
Poisson's ratio zero. The Rayleigh coefficients are 16 s⁻¹ and 8 µs.

```sh
python examples/galerkin/structural_transient_3d.py --refined
python examples/galerkin/structural_transient_3d.py --undamped
```

With Galerkin installed from a wheel, download the linked single Python file
from the matching version and run `python structural_transient_3d.py --refined`
in its directory. It imports the packaged solver and requires no other example files.

| Measured quantity | 384 ten-node tetrahedra (`--refined`) | Independent quadratic-element reference |
| --- | ---: | ---: |
| First bending frequency | 681.10 Hz | 680.99 Hz |
| Period from tip motion after release | 1.4686 ms | 1.4687 ms |
| Peak downward tip motion | 2.985 µm, stored samples | 2.989 µm, continuous peak |
| First-mode damping estimate from tip decay | 1.899% | 1.899% |
| Mechanical energy remaining at 8 ms | 0.436 µJ | 0.436 µJ |
| Energy dissipated by 8 ms | 1.077 µJ | 1.077 µJ |

The calculation takes 64 time steps over the pulse. Without `--refined` it uses 48 ten-node
tetrahedra and 32 steps and gives 682.10 Hz and 2.981 µm. The reference model
uses 29,835 mechanical degrees of freedom and a 48-mode solution driven by the
continuous pulse. Refining its mesh changed the first frequency by 0.0013%.
Until 2027-01-02 the example used linear tetrahedra, which are too stiff in bending: 24,576 of them gave 703.35 Hz and 2.870 µm,
and at 8 ms a tip motion of +0.479 µm instead of +1.615 µm, because the error of the period adds up. The tip peaks can also include beating between modes. In an undamped
run the post-release total energy also checks energy conservation.

A separate comparison uses independently assembled scikit-fem operators and
adaptive DOP853 integration on a common mesh. Analytical tests check free
oscillation, forced phase and amplitude, reactions and pulse work. On a
two-period free-oscillation test with alternating step sizes, 48, 96 and
192 intervals gave phase errors of 0.1043, 0.0264 and 0.00663 rad.

For a free or partially supported solid, a rigid translation or rotation has
zero elastic strain. The solver represents these motions separately so that
stiffness-proportional damping acts only on deformation. The tests include a
free rotating body, a point support and a small elastic velocity perturbation
on a rigid spin. During initialization, the solver evaluates the difference
between the input motion and its fitted rigid motion with extended-precision
products and sums. It corrects the fit at the selected nodal coordinates before
using the remaining velocity to calculate stiffness damping.

The [3D section loads guide](solid_section3d.md) shows how to measure force and moment through a solid.
