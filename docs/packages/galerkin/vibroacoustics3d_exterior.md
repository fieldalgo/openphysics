# A solid vibrating in an unbounded fluid

[한국어](../../locales/ko/pages/packages/galerkin/vibroacoustics3d_exterior.md)

`galerkin.vibroacoustics3d_exterior` computes the forced vibration of an elastic solid in air or water, and the sound it
radiates or scatters, both ways coupled. It needs a tetrahedral mesh of the **solid only**. For a fluid inside a closed
region, use [`galerkin.vibroacoustics3d`](vibroacoustics3d.md), which meshes the fluid. As a document:
[`mechanics.vibroacoustic_exterior3d`](../simcase/mechanics_vibroacoustic_exterior3d.md).

## Example

A free polymer block in water, pushed on one face at 100 Hz. The test suite runs this code. On edges
a half and a quarter as long the displacement converges: this mesh is 3.3 % and the next 1.2 % from the finest, the radiated
power 0.6 % and 0.2 %. At 300 Hz a bending resonance in water lies close, and the same mesh is 53 % and 5 % from the
finest. The solver [warns of that](#a-mesh-that-moves-the-response); compare two meshes at your own frequency.

```python
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.vibroacoustics3d_exterior import solve_vibroacoustic_exterior_3d

mesh = QuadraticMesh3D.from_mesh(box_mesh(1.0, 0.8, 0.3, 4, 3, 1))
result = solve_vibroacoustic_exterior_3d(
    mesh, frequency=100.0, mass_density=1200.0, youngs_modulus=3e9, poisson_ratio=0.35,
    fluid_mass_density=1000.0, speed_of_sound=1500.0, traction={"z0": (0.0, 0.0, 100.0)})

result.displacement[0]                                      # (N, 3) m, complex
result.acoustic_pressure[0]                                 # Pa at result.surface.nodes
result.exterior[0].acoustic_pressure_at([[0.5, 0.4, 3.0]])  # Pa in the fluid
result.radiated_power[0], result.input_power[0]             # W
```

## Contract

- **Solid.** `Mesh3D` (P1) or `QuadraticMesh3D` (P2, straight-sided), isotropic and linear, with material values as
  scalars or `{region: value}`, constant tractions on face tags, a constant body force, zero displacements where held,
  and the Rayleigh damping of [`structural_harmonic3d`](structural_harmonic3d.md). No support is needed. Use P2 where the
  solid bends: P1 is far too stiff there (see [Validation](#validation)).
- **Wet surface.** Every closed boundary that faces the outside. The walls of inner cavities face a vacuum. The surface
  must pass the checks of [`ClosedSurface3D`](acoustics3d_boundary.md#contract).
- **Fluid.** `fluid_mass_density` and `speed_of_sound`, unbounded, lossless, and optionally an incident `PlaneWave`.
- **`fluid_loading=False`** leaves out the force of the radiated sound on the solid: the solid moves as in a vacuum and
  then radiates (one-way coupling). That is a good approximation for heavy solids in air and a poor one in water.
- **Result.** Displacement, wet pressure, one `AcousticExterior3DResult` per frequency, and the powers: fed by the loads,
  lost to the solid's damping, and given to the fluid (negative where an incident wave drives the solid).
- **Diagnostics.** `power_balance` compares the three powers. With `fluid_loading=False` it is not near zero, because the solid
  does not feel the power it radiates. `dissipation_correction` is the share of the fluid's force
  that the step below changed; it is a discretization error and falls as the surface is refined.
- **Memory.** The estimate of the fluid's dense matrices, about 48 bytes per pair of wet nodes, is compared with
  `memory_limit` (default 4 GiB) before they are allocated. The solid's sparse factor is **not** in it, and for P2 solids
  it is usually the larger part. On one core of the test machine, with P2 solids of about 155,000
  unknowns, 1,442 wet nodes and four layers of tetrahedra took 451 s and 8.9 GiB, 2,562 and two layers 176 s and 5.4 GiB. The fluid's matrices were 184 and
  307 MiB of that (estimated 404 and 635 MiB) and took 11 and 39 s.
- **Warnings.** Those of [the exterior acoustics](acoustics3d_boundary.md#contract), `dissipation_correction` over 0.1,
  and more than 100 iterations. The solid has a warning of its own: a tetrahedron whose longest edge exceeds a sixth (P1)
  or a third (P2) of the shear wavelength √(G/ρ)/f of its region, at the highest frequency. Rubber at 300 Hz has 0.19 m,
  water 5 m, so the solid sets the mesh.
- **The mesh against the response.** `check_mesh=True` (the default) estimates on the same mesh how far a finer one would move the response, and warns
  above 3 %: [A mesh that moves the response](#a-mesh-that-moves-the-response). It changes no result.
- **Slow iterations.** A solid whose shear wavelength is shorter than the body has many resonances close together. A block of
  1e8 Pa in water took 152, 122 and 44 iterations with damping ratios 0, 0.1 and 0.5; on edges half as long, 179 and 51, and
  without damping it did not converge. Give the solid its real damping. The message says which case applies; it
  compares each region of each body with its own size.

Not in this version: a fluid inside cavities, coupled modes, shell elements, non-matching meshes and matrix compression.

## Method

The solid's dynamic stiffness is factored by a sparse LU and the fluid's boundary-element matrix by a dense one. With
q = ρω² u·n constant per triangle, the fluid pushes on each wet triangle with its area times the mean pressure, Z q. The
coupling is iterated by GMRES on the normal displacement and its residual recomputed.

- **The fluid must not give energy.** Exactly, the fluid only takes energy, the power that radiates. At low frequency
  that part of Z is far smaller than its discretization error, so the plain Z can feed the solid. Where radiation is the
  only damping, that error then decides the answer: at an undamped resonance of a soft shell (ka = 0.11) the plain
  coupling gave a **negative** power fed by the load. The solver keeps the reactive part (Z + Zᴴ)/2 and takes the
  dissipative part from the far field, k ΦᴴWΦ, with Φ the map from the motion to the far-field amplitude and W the weights
  of all directions. That form can only take energy, and it makes the fed power, less the solid's loss, equal to the
  radiated power up to the accuracy of the solve.
- **Resonances of the solid in a vacuum.** There its matrix is singular although the coupled problem is not. Each wet
  triangle's force in a spherical wave is therefore factored with the solid, and the iteration carries the rest.

## A mesh that moves the response

A coarse mesh makes the solid and the fluid it carries a little too stiff or too heavy, and shifts the resonances by a few per cent. Near one, that changes the
response by tens of per cent. After the solve the solver therefore estimates the change to first order, without a second mesh:

- **The solid.** Every tetrahedron is too stiff by the share of its strain energy that lies in the difference between its strain and the average of the strains about its nodes.
- **The fluid.** Its force, the force of an incident wave and the sound are computed again with every wet triangle split in four, which follows the solid's motion
  instead of its mean on each triangle.
- **The response** to both changes is solved with the matrix that is already factored.

If the largest displacement or the radiated power changes by more than 3 %, a warning gives both changes and, within 20 % of the frequency, the nearest resonance and its
distance. The resonance is found by inverse iteration and includes the fluid. With more than 8 frequencies, only the 8 where a stiffness error weighs most are
checked. Above 1,500 wet nodes, or where the split surface would exceed `memory_limit`, only the solid's part is estimated. `check_mesh=False` leaves it out.

Judged on new random documents, registered before the run (2026-12-24): blocks of four solids in water or air, 0.05 to 1 m, elements 0.12 to 0.35 m, damping ratios 0.5 to 5 %,
loaded by a pressure or a plane wave, against elements a third as long. Wrong means more than 5 % off in the radiated power, the pressure at three points or the largest displacement.

| Sample | Compared | Wrong | Silent before | Silent now | Largest silent error before |
|---|---|---|---|---|---|
| one solid, ten-node | 88 | 33 | 23 | 0 | 45 % |
| two layers of different solids, ten-node | 26 | 10 | 6 | 1 | 44 % |
| one solid, four-node (`Mesh3D`) | 33 | 17 | 11 | 2 | over 100 % |
| ten frequencies, ten-node | 12 | 4 | 3 | 0 | 12 % |

| Check | Registered | Measured |
|---|---|---|
| wrong answers without any warning, all four samples | at most 5 % | 3 of 64: met |
| answers within 1 % that the new warning names | at most 10 % | 2 of 20: met |
| time of a run, one solid, over that without the check, median | at most 3 times | 2.4, at most 3.5: met |

Of the 75 answers that are 1 to 5 % off, 28 have the warning as well, and `--strict` ends with 3 on them.

## Validation

The criteria were registered before the code. The reference is the series of an elastic sphere or spherical shell in a
fluid, in 3D elasticity (no thin-shell theory). The shell has radii 0.8 and 1 m; steel is 210 GPa, 0.3, 7,800 kg/m³, the
polymer 3 GPa, 0.35, 1,200 kg/m³, water 1,000 kg/m³ and 1,500 m/s. Errors are relative L2 norms on the wet surface, orders
those of the last halving. "Finest" is 1,442 wet nodes.

| Criterion | Threshold | Measured |
|---|---|---|
| P2 steel shell in water, plane wave, ka = 1, 2, 3, finest | order ≥ 1.7; pressure ≤ 2e-3, 5e-3, 1.5e-2 | pressure 7.9e-4, 2.5e-3, 8.2e-3; displacement 9.3e-4, 8.9e-3, 1.2e-2; orders 1.97 to 2.08 |
| the same shell under a uniform body force, ka = 0.3, 1, 3 | order ≥ 1.7; pressure ≤ 1.5e-2 | pressure 5.7e-4, 9.3e-4, 1.7e-3; displacement at most 2.3e-4; orders 1.93 to 2.14 |
| P2 solid polymer sphere in water, plane wave, ka = 1 | order ≥ 1.7; ≤ 1e-2 | pressure 1.3e-3, displacement 7.5e-3; orders 2.02, 2.01 |
| the same at ka = 2 | same | **not met**: 7.1e-2 and 7.2e-2, orders 2.96, 2.97. A resonance of degree 3 lies at ka = 1.906 with damping 0.022: see [limitations](#limitations) |
| P1 steel shell in water, plane wave, ka = 1 | order ≥ 1.7 | pressure 7.1e-4, order 1.99; displacement 4.0e-3, 1.76 |
| the same at ka = 2 and 3 | recorded only | pressure 1.2e-2 and 1.1e-1; displacement 7.1e-2 and 1.8e-1 |
| fed less dissipated power equals the radiated one | ≤ 1e-8 of their sum | in water at most 1.3e-9. **Not met** for the free steel shell in air at ka ≤ 0.43 (6 of 61 frequencies, at most 4.0e-6), nor without damping in a fluid of 1e-9 kg/m³ (0.33): see [limitations](#limitations) |
| GMRES, steel shell in water and in air, 61 frequencies, ka = 0.1 to 4 | ≤ 200 iterations, recomputed residual ≤ 1e-9 | at most 16; 2.2e-13 |
| P2 steel shell in water, plane wave, at an inner resonance of its surface, ka = 3.1778 (162 nodes): the uncoupled boundary equation against the solver | at least 5 times the error, or the case does not decide; solver ≤ 1.1 times the mean error at 0.97 and 1.03 times the frequency | **not decidable**: 3.3 times; 0.94. The mesh error of the shell hides the difference between the equations. On a solid steel sphere, chosen after this result: 6.3 times; 1.00 |
| undamped shell, E = 1e8 Pa, 21 frequencies about its resonance of degree 2: fed power | positive | positive at all; the plain coupling is negative at all |
| polymer shell in water, resonance of degree 2, 642 nodes, against the exact complex pole | ka ≤ 1.5e-2, damping ≤ 10 %, order ≥ 1.7 | 5.6e-3, order 2.09; 1.4 %, order 2.36 |
| at a resonance the solid has in a vacuum: error over the mean of those at 0.97 and 1.03 times the frequency | ≤ 1.1 | pressure 0.88, displacement 0.94 |
| fluid of density 1e-9 kg/m³ against `solve_structural_harmonic_3d` | ≤ 1e-6 | 4.3e-14 |
| very stiff and heavy solid against the rigid body of `acoustics3d_boundary` | ≤ 1e-5 | 1.5e-7 |
| change that fluid loading makes, steel in water, ka = 0.3, 1, 3, against the series | ≤ 10 % of the change | 0.04, 0.3, 1.5 %; the loading changes the displacement by 14, 16, 6.6 % (in air by 0.01 to 0.02 %) |
| L-shaped solid in water against scikit-fem 12.0.2 with Bempp-cl 0.4.2 on the same mesh | finer quadrature ≤ 1e-4; default ≤ 1e-2 | displacement 8.8e-6, pressure 1.3e-5; default 9.4e-5, 1.9e-4 |
| reciprocity of two solids in water | ≤ 1e-2 | 9.99e-3 (3.2e-2 one mesh coarser) |
| the solid's mesh warning, P2, damping ratio 0.1, 18 cells of a block (0.03 to 3 GPa) and an L shape (500 to 4,000 Hz): displacement 20 % or more off without a warning; 2 % or less off with one | none; none | **not met**: 3 of 18, all on the block with 3.9 to 7.8 edges per shear wavelength, off by 31 to 70 %; none. The coarse surface shifts a resonance in water: without the fluid's force the same three are off by 0.3 to 4.6 %. A stricter rule would warn on the example's mesh at 300 Hz, where the edges are 6.8 to a wavelength |

The long runs are in `studies/vibroacoustics3d_exterior_judgement.py`.

## Limitations

- **Very small powers are lost in rounding.** For a free solid in a light fluid at low frequency the powers are 1e-7 of
  the load times the speed. The balance is then only as good as the rounding of that product (2e-12 of it at ka = 0.1).
  `power_balance` shows it.
- **Resonances shift with the mesh.** The damping by radiation grows with a high power of frequency, so an error in a
  resonance's frequency is multiplied in its damping (see the table).
  For the solid polymer sphere of 362 nodes the error is 5 % at ka = 1.7, 155 % at 1.95 and 15 % at 2.1, about the
  resonance at 1.906. Refine until the response stops moving.
- **No warning does not mean a fine enough mesh.** The estimate is of first order, of the largest displacement and the radiated power; the field at one point and the phase can be
  further off. A plate of 0.6 × 0.6 × 0.06 m on 8 × 8 × 2 cells at 900 Hz is 35 % off in the displacement field, a cube of 0.4 m on 4 × 4 × 4 cells at 1,600 Hz 28 %,
  and the example at 300 Hz 53 %; all three warn, with estimates of 16, 7 and 5 %.
- **Four-node tetrahedra hide their error.** They are so stiff in bending that a bending resonance lies far too high and hardly moves, and then the estimate does not see it: the
  example's block at 300 Hz is 23 % off and estimated at 1 %. Use `QuadraticMesh3D`.
- Thin shells (thickness under 0.05 of the radius) were not tested.
- Bodies far apart need many directions for the far field; their matrices are in the memory estimate.
- Every frequency is assembled and factored again. macOS and Windows are not measured here.
