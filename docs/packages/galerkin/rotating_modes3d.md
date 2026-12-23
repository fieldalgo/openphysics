# Natural frequencies and critical speeds of a spinning 3D solid

**English** | [한국어](../../locales/ko/pages/packages/galerkin/rotating_modes3d.md)

`galerkin.rotating_modes3d` finds the vibration modes of a solid that spins at a constant
speed, with centrifugal stress, spin softening and the Coriolis force:

- `solve_rotating_modes_3d`: the modes at one speed;
- `campbell_diagram_3d`: frequencies, growth rates and whirl senses over many speeds;
- `critical_speeds_3d`: the speeds at which a frequency falls to zero, without a sweep.

**All results are in the frame that turns with the solid.** A strain gauge on the rotor
sees these frequencies; a probe on the ground does not (see [below](#fixed-frame-frequencies)).

```python
import numpy as np

from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.rotating_modes3d import campbell_diagram_3d

# a steel blade along x, clamped at x = 0, turning about the z axis
mesh = QuadraticMesh3D.from_mesh(box_mesh(0.2, 0.02, 0.005, 20, 2, 1))
clamp = {(int(n), a): 0.0 for n in np.flatnonzero(mesh.nodes[:, 0] == 0) for a in range(3)}
diagram = campbell_diagram_3d(
    mesh, youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7850.0, prescribed_displacement=clamp,
    rotation_axis=(0, 0, 1), position=(0, 0, 0), angular_velocity=[0.0, 200.0, 400.0], mode_count=3)
print(diagram.frequency)
```

The mesh, materials, supports and static loads are those of
[natural frequencies under static load](prestressed_modes3d.md). `angular_velocity`
(rad/s) turns the solid by the right-hand rule about the direction `rotation_axis`
through the point `position` (m). The supports turn with the solid. The static loads are fixed in the
rotating frame, and `prestress_displacement` gives other supports for the static stress.

## Results

| Field | Meaning |
|---|---|
| `frequency` | Re ω/2π in Hz, in the rotating frame; modes are in ascending \|ω\| |
| `growth_rate` | Im ω in 1/s; positive means the motion grows: the solid is unstable at this speed |
| `mass_normalized_displacement` | complex shapes `(mode, node, 3)` under exp(−iωt), with φᴴMφ = 1 |
| `whirl` | +1 for circles in the sense of the spin, −1 against it, 0 for motion along a line (rotating frame) |
| `relative_residual` | unbalanced force of each mode over the sum of its forces; above 1e-6 the call fails |

An unstable solid is returned, not refused. A growing mode has a decaying twin, which is left out; growth
rates below 1e-6 |ω| are round-off. A Campbell diagram has the arrays `(speed, mode)`; each speed is sorted on
its own, so lines that cross are not followed.

`critical_speeds_3d` returns `angular_velocity` (rad/s) and real shapes scaled to a largest
component of 1. At such a speed a force that is fixed in the rotating frame, such as an
unbalance, is in resonance. For a rotor that is axisymmetric, or bends equally in both
planes, this is the forward synchronous whirl. A rotor with unequal bending stiffness
is unstable between the critical speeds of its two planes. If fewer critical speeds exist than asked for, or
none, as for a blade that can only flap, the call raises a `ValueError`.

### Fixed-frame frequencies

Only for a rotor that is axisymmetric (or bends equally in both planes) and is held on its
axis, a lateral whirl of rotating-frame frequency ω with `whirl` = s = ±1 has the
fixed-frame angular frequency |Ω + sω|. No single fixed-frame frequency exists for
other solids, and the module does not convert.

## Method

With M the consistent mass, K the elastic stiffness and W the angular velocity vector:

M ü + C u̇ + (K + K_σ(σ₀) − K_c) u = 0, C = 2∫ρNᵀ[W]×N, K_c = ∫ρNᵀ(|W|²I − WWᵀ)N.

σ₀ is the linear static stress of the centrifugal force ρ(|W|²I − WWᵀ)(x − x₀), plus that of the other
loads. The force acts at the undeformed positions, so its stress is exactly proportional to the speed squared, and a
sweep needs one static solution. Part of the gyroscopic effect comes from this stress: in a spinning
shaft, ∫σ₀ over the section supplies half of the polar inertia term.

The modes are found by inverting K + K_σ − K_c in a real first-order form (ARPACK). At real ω the
number of negative eigenvalues of the dynamic stiffness changes by one at each mode, down or up by the mode's
sign; this balance is checked just below the highest returned frequency, and the search is repeated if it does not
close. Below the first critical speed all signs are equal and the check proves that no mode is missing. Above it, two
missing modes of opposite sign would cancel, and unstable modes are never counted, so it finds most losses but
proves nothing; ask for a few more modes than you need there. Critical speeds solve
(K + K_σ(loads)) φ = Ω²(K_c − K_σ) φ, both per unit speed.

## Validation

Steel, E = 200 GPa, ν = 0.3, ρ = 7850 kg/m³, ten-node tetrahedra. Criteria were fixed before the first run. ω₀ is a mode's
frequency at rest. Tests: `tests/galerkin/test_rotating_modes3d.py` and
`tests/galerkin/test_crosscheck_calculix_rotating_modes3d.py`.

| Case | Reference | Measured | Criterion |
|---|---|---|---|
| Square shaft pinned at both ends, L/b = 10, at 0.3, 0.8 and 1.5 of the first critical speed, first two whirl pairs, 4 cells across | Timoshenko beam with the gyroscopic moment, fixed frame, minus Ω | ≤ 0.13 % of ω₀, growth ≤ 1e-13 ω₀ | ≤ 0.5 %, ≤ 1e-6 |
| Its gyroscopic split alone, second pair | the same | 0.80 % | ≤ 3 % |
| Its critical speeds, first two pairs, 2 cells across | closed form | ≤ 0.28 % | ≤ 0.5 % |
| A sweep across the first critical speed | `critical_speeds_3d` | bracketed within 1e-5 | 1e-5 |
| Shaft of section b × 1.2b: ends of the unstable range; growth rate in its middle, 2 cells across | closed form; 4 × 4 beam pencil | 0.07 %; 0.09 % | ≤ 0.5 %; ≤ 3 % |
| Square blade L/b = 20 turning about its root, Ω√(ρAL⁴/EI) = 2 and 5, flap and lag, 4 cells across | Euler–Bernoulli blade by Legendre–Ritz | ≤ 0.30 %; (ω² − ω₀²)/Ω² within 0.005 | ≤ 1 %; 0.02 |
| Free ring, thickness/radius 0.05, in-plane waves n = 2 and 3 | thin-ring closed form | ≤ 0.11 %; split 4nΩ/(n²+1) within 0.16 % | ≤ 2 %; ≤ 1 % |
| Mesh convergence, 1, 2, 4 cells across | observed order | shaft ≥ 3.3, blade ≥ 2.0 | ≥ 3; ≥ 1.8 |
| Free two-material block: virial of the centrifugal stress; small turn about the spin axis at zero force; translation at ω = Ω; P1 and P2 | exact on any mesh | ≤ 3e-15; ≤ 2e-13; ≤ 2e-13 | 1e-9; 1e-9; 1e-8 |
| Rest, reversed spin, turned mesh and axis; length 1e-9 to 1e3 m, force unit 1e-9 to 1e3 | the same solid | ≤ 9e-12 | 1e-8 |
| Small bar of section b × 1.2b, the eight lowest modes at 0.5, 1.3 and 3 times the first critical speed and inside the unstable range | dense solution of the whole spectrum | 3e-12 in ω; none missing | ≤ 1e-7 |
| K_σ, K_c or C left out, C reversed | the first or the blade criterion | all seen | must fail |

### Against CalculiX

A 120 × 18 × 12 mm steel block clamped at one end, on the same ten-node mesh in
CalculiX 2.21 (stored values), six modes. The criterion was 0.1 % on the frequencies and 1 % on
their shifts from rest.

| Axis | Speed | Largest frequency difference | Criterion |
|---|---|---|---|
| at rest | 0 | 0.0012 % | met |
| oblique to the block, off its centre (the registered case) | 1000 rad/s | 0.110 %; first shift 8.8 % | **registered, not met: 0.110 % > 0.1 %, 8.8 % > 1 %** |
| the same | 2000 rad/s | 1.37 %; first shift 26 % | **registered, not met: 1.37 % > 0.1 %, 26 % > 1 %** |
| across the block (added afterwards) | 1000, 2000 rad/s | 0.024 %, 0.097 % | frequencies met |
| across, off its centre (added afterwards) | 1000, 2000 rad/s | 0.041 %, 0.16 % (the axial mode; the other five 0.066 %) | met; **not met** for the axial mode at 2000 rad/s |

The cause is the static bending, confirmed by a separate calculation: CalculiX's perturbation step includes the
static deformation, and this module vibrates about the undeformed block. An independent large-displacement
code took only the stiffness at the shape bent by the linear static displacement, with the same Coriolis force and spin
softening; the largest difference from CalculiX fell from 1.4 % to 0.018 % at 2000 rad/s and from 0.11 % to 0.008 % at
1000 rad/s. The verdicts in the table stand, because this module does not include that bending. About the oblique axis the centrifugal force has a part across the block, which bends it by 1.9 mm and
7.7 mm at the tip; the block's axis then turns away from the spin axis and the Coriolis
coupling of its two bending planes falls. On a mesh moved by that static displacement this module's first two
differences at 2000 rad/s, −1.37 % and +1.12 %, become −0.25 % and −0.42 %, and all six lie
between −0.25 % and −0.67 %: moving the mesh by a linear displacement stretches it and adds mass. Across the block the shifts of the four bending
modes agree within 1 %, except the first at 1000 rad/s (2.2 % of 3.4 Hz); the shifts of the torsional and axial
modes, a few hertz, do not, probably because they feel the static strain.

### Reading the checks

The free block and the last three rows of the first table check the assembly, not its accuracy. Reversing C leaves every frequency
unchanged and only swaps the whirl senses, so the tests check those as well.

Two test conditions were changed after the first results; the criteria were not. The block first turned about an arbitrary
axis, where the centrifugal force leaves a net moment and the identities do not hold; it now turns about a
principal axis of inertia through its mass centre, in a general orientation. The zero in the sweep was first extrapolated,
which fails for two critical speeds this close; it is now bracketed.

## Limits

- The supports turn with the solid. Bearings on the ground that are not equal in all
  directions, and models with both turning and standing parts, need a fixed frame or
  time-periodic coefficients and are not covered.
- Constant speed (no Euler force), no damping, no contact, tetrahedra only.
- Vibration about the undeformed solid. The static displacement must stay small against the thickness: when the
  centrifugal force bends the solid, for example about an axis oblique to a slender blade, its axis tilts and
  the Coriolis coupling changes. That causes the 1.4 % in frequency found at a tip deflection of
  7.7 mm for a 12 mm thick block ([above](#against-calculix)). Check the static deflection first.
- Critical speeds of a solid that is not axisymmetric are resonances of loads fixed in the
  rotating frame, not of loads fixed on the ground.

[Natural frequencies under static load](prestressed_modes3d.md) · [Linear buckling](buckling3d.md)
