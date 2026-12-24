# Forced vibration of a supported 3D solid

[한국어](../../locales/ko/pages/packages/galerkin/structural_harmonic3d.md)

Use `galerkin.structural_harmonic3d.solve_structural_harmonic_3d` to calculate the steady periodic displacement and elastic stress produced by a sinusoidal load. Each frequency solves a linear system on the tetrahedral mesh.

```python
import numpy as np
from galerkin.mesh3d import box_mesh
from galerkin.structural_harmonic3d import solve_structural_harmonic_3d

mesh = box_mesh(.12, .018, .012, 32, 4, 4)
clamp = {(n, a): 0.0 for n in mesh.boundary["x0"] for a in range(3)}
response = solve_structural_harmonic_3d(
    mesh, youngs_modulus=70e9, poisson_ratio=0., mass_density=2700.,
    prescribed_displacement=clamp, frequency=[0., 500., 700., 900.],
    traction={"x1": (0., 0., 1000.)}, stiffness_proportional_damping_coefficient=1e-5,
)
tip = response.displacement[:, mesh.boundary["x1"], 2].mean(axis=1)
print(np.abs(tip) * 1e6, np.angle(tip, deg=True))  # micrometres and degrees
```

Lengths are in metres. Supply Young's modulus (Pa), Poisson ratio and mass density (kg/m³) as scalars or named-region mappings, with zero prescribed displacement on the supports. Each connected solid must have its rigid motions restrained. The one-dimensional `frequency` input accepts nonnegative Hz in the order to be returned. A single Cartesian body force density (N/m³) and constant Cartesian tractions (Pa) on named exterior faces may have complex amplitudes. They apply across the sweep. Each force component is a peak phasor under the convention $f(t)=\operatorname{Re}(\hat f e^{-i\omega t})$.

With $\omega=2\pi f$, the solver uses $[K-\omega^2 M-i\omega C]\hat u=\hat F$. Rayleigh damping uses $C=\alpha M+\beta K$. The two nonnegative coefficients are `mass_proportional_damping_coefficient` ($\alpha$, s⁻¹) and `stiffness_proportional_damping_coefficient` ($\beta$, s). Omitting a coefficient or giving `None` sets its contribution to zero. At zero frequency the operator reduces to static elasticity. At an undamped natural frequency a unique steady response does not exist. Supply physical damping for a finite resonant response.

| Result | Shape | Meaning |
|---|---|---|
| `frequency` | (F,) | Hz in input order |
| `displacement` | (F,N,3) | Complex nodal displacement in m |
| `stress` | (F,T,3,3) | Complex symmetric elastic stress in Pa, tension positive |
| `reaction_force` | (F,N,3) | Dynamic support reaction in N, zero on free components |
| `relative_residual` | (F,) | Dimensionless equilibrium check on the free components |
| `rounding_correction` | (F,) or empty | [Slender bodies](#slender-bodies) and [resonances](#beside-a-resonance): what a correction left; empty when no frequency needed one |

Here F, N and T are the counts of frequencies, nodes and tetrahedra. Stress is recovered from the elastic strain. The support reactions also include inertia and Rayleigh damping. For a component driven by a real positive reference load, a positive displacement phase in this convention denotes a time lag. For each frequency the residual is divided by the sum of the norms of the stiffness, inertia and applied-load terms, including their damping weights. Above a relative residual of 1e−6, and [beside a resonance](#beside-a-resonance), the frequency is corrected as described [below](#slender-bodies), or refused. This linear model assumes small strain about an unstressed configuration.

The runnable example applies a 1 N downward load to the end of a 120 × 18 × 12 mm cantilever. Its 10,368-tetrahedron mesh gives a first bending frequency of 719.92 Hz. With 2% damping specified for that mode, the mean downward tip displacement has an amplitude of 2.855 µm at zero frequency and 69.197 µm at the first natural frequency, where it lags the load by 89.92°. At 34,992 tetrahedra (refinement 9), the first frequency is 698.76 Hz. The corresponding static and resonant amplitudes are 3.033 and 73.518 µm. The tests also refine a rod against its analytical axial wave solution and compare displacement, elastic stress and support reactions on a two-material solid with an independent scikit-fem modal expansion.

## Slender bodies

In a body much longer than it is thick the rounding of the assembled stiffness alone lifts the residual above 1e−6. A bar of 40 cells 1500 times as long as thick was refused for that reason although its displacement was right to 1.6e−6. A frequency above 1e−6 is now judged by the forces of the element stresses, taken from displacements relative to each element's first vertex, and its solution corrected with the same factor until it settles, as in [static solves](elasticity3d.md#rounding-in-slender-bodies). `rounding_correction` then has `(displacement, strain)` for that frequency, how far rounding can still have moved both, relative, and `()` for the others. The frequency is refused when more than 1e−4 of the displacement or 1e−2 of the strain is left. The residual of a corrected frequency can stay above 1e−6, since the last digits of the displacement unbalance the forces that much. A frequency that passes the first check is corrected only where [the correction is large](#beside-a-resonance).

Criteria registered before the implementation (2026-12-23), for bars 300 to 5000 times as long as thick, held at one end or both, Poisson ratios 0.3 and 0.49, with and without damping, in metres and millimetres, on OpenBLAS's SkylakeX, Haswell and Prescott kernels, against the same mesh with element forces in 80-bit arithmetic:

| Check | Criterion | Measured |
|---|---|---|
| Range: 0, 0.5, 0.99, 1.01 and 2.5 times the first frequency | no refusal | **registered, not met**: 12 of 840 refused as "numerically singular", an undamped cantilever of ratio 5000 at a Poisson ratio of 0.49 within 1 % of its resonance |
| Error of corrected frequencies | ≤ 1e−9 of the largest displacement | 8.8e−12 |
| 1e−3, 1e−5 and 1e−7 from the first frequency, undamped | right to 1e−6 or refused | met since every frequency is judged by its correction ([below](#beside-a-resonance)); before, up to 4.3e−3 wrong |
| Estimate | no error above 1e−12 is more than 10 times it | **registered, not met**: 2 of 372 corrected frequencies, errors 7.9e−12 and 3.9e−11 with estimates of 4.0e−13 and 5.7e−13 |
| Time | at most 3 % more without a correction | within the scatter; a corrected sweep of 44,247 unknowns took 1.6 times an uncorrected one |

## Beside a resonance

Beside an undamped or lightly damped resonance a small residual does not mean a right answer. The rounding of the assembled
stiffness moves the resonance itself, and the response changes by that shift over the distance to the resonance. Bars 5 to
5000 times as long as thick, 1e−3 to 1e−7 from their first frequency, used to pass the check of 1e−6 with displacements wrong by
up to a factor of 10; at a length/thickness of 100 and 1e−5 the error was 1e−4.

Every frequency is therefore judged by the correction that the element stresses still ask for. At most 1e−8 of the largest
displacement and 1e−6 of the strain, the solution is returned as solved, bit for bit. Above that it is corrected with the same
factor (a few steps of GMRES) until it settles, `rounding_correction` says what is left, and the frequency is refused above the limits of
[slender bodies](#slender-bodies). The estimate includes what the rounding of the element stresses themselves can move: eps
times about the slenderness, amplified by the resonance.

Criteria registered before the implementation (2026-12-23), for bars of 5 to 5000 thicknesses, held at one end or both, Poisson
ratios 0.3 and 0.49, metres and millimetres, damping ratios 0, 1e−8, 1e−6 and 1e−4, ±1e−3 to ±1e−7 from the first frequency
of the mesh, on the same three kernels and against the same reference:

| Check | Criterion | Measured |
|---|---|---|
| Error of an accepted answer | ≤ 1e−7 of the displacement | **registered, not met** by 71 of 6090 answers, all with a damping ratio of 1e−8 or 1e−6, from 300 thicknesses on and within 1e−6 of the resonance: up to 1.2e−6, each reported in `rounding_correction` to within a factor of 8.9. Undamped: at most 5.8e−8. Without a reported correction: at most 1.1e−8 |
| Refusals up to 1000 thicknesses, 1e−5 or more from the resonance | none | **registered, not met**: 60 undamped solves, from 300 thicknesses on, refused as "numerically singular", as before |
| Solutions without a correction | same bits | met; none of the 157 solves of the existing tests is corrected |
| Time per frequency without a correction, 12,300 and 43,875 unknowns | at most 10 % more | 3.0 % and 1.1 %; at 1275 unknowns 12 to 21 % |
| Estimate | no error above 1e−11 is more than 10 times it | **registered, not met**: 2 answers, errors of 6.2e−9 and 8.6e−9 with estimates of 5.5e−10 and 7.7e−10 |
| Metres and millimetres | same decision | **registered, not met**: in 131 of 3360 pairs one is corrected and the other is not; no pair has one refused |
| Three other orderings of the factorization | same error bound | met: 1.7e−8 |

Why the misses, and what to do about them:

- **The errors above 1e−7** are the rounding of the element stresses themselves, multiplied by the resonance: at 1000
  thicknesses and a distance of 1e−7 that is about 1e−6 of the answer. Only higher precision would lower it. `mechanics.harmonic3d`
  warns (`W-ROUNDING-UNCERTAIN`) when the estimate is above 1e−6.
- **The refusals** come from the check that the factorization is unique, which does not depend on the load. It counts the rounding
  of the assembled matrices, although the correction could resolve many of these. Give the damping, or move the frequency.
- **Whether a solution near the limit of 1e−8 is corrected** depends on the last digits of the coordinates, and so on the unit of
  length: moving them by one unit in the last place, with the same unit of length, changes the decision as often. The answers
  agree either way.

A real part has damping, and its resonance is known far less closely than 1e−5. Give the damping, or compare two meshes and two
nearby frequencies.

[Runnable cantilever sweep](../../../examples/galerkin/cantilever_frequency_response_3d.py) · [Analytical tests](../../../tests/galerkin/test_structural_harmonic3d.py) · [Independent finite element comparison](../../../tests/galerkin/test_crosscheck_skfem_structural_harmonic3d.py) · [Natural frequencies and mode shapes](structural_modes3d.md)
