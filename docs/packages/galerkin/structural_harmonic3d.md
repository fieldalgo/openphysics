# Forced vibration of a supported 3D solid

[한국어](../../locales/ko/pages/packages/galerkin/structural_harmonic3d.md)

Use `galerkin.structural_harmonic3d.solve_structural_harmonic_3d` to calculate the steady periodic displacement and elastic stress produced by a sinusoidal load. Each frequency solves a linear system on the tetrahedral mesh: a `Mesh3D` (linear tetrahedra, which are too stiff in bending) or a straight-sided `QuadraticMesh3D` (ten-node tetrahedra; then N counts edge nodes too, supports must hold them, and the stress is each element's volume mean).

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

Here F, N and T are the counts of frequencies, nodes and tetrahedra. Stress is recovered from the elastic strain. The support reactions also include inertia and Rayleigh damping. For a component driven by a real positive reference load, a positive displacement phase in this convention denotes a time lag. For each frequency the residual is divided by the sum of the norms of the stiffness, inertia and applied-load terms, including their damping weights. The calculation raises an error above a relative residual of 1e−6. This linear model assumes small strain about an unstressed configuration.

On all but small and slender meshes the complex symmetric matrix of each frequency is factored with diagonal pivots in a nested-dissection order made once from the node positions, and every solve takes one step of iterative refinement: one frequency on 11,000 nodes went from 18 to 6.7 s and from 1.19 to 0.83 GB. A factor that fails its pivot test or a check solve is made again in SciPy's default ordering, as before 2026-12-24. The refusals at an undamped natural frequency were the same in 144 cases within 1e-9 of one. Results changed by rounding, by at most 7e-13 of the largest value on compact solids. On thin plates (thickness 0.002 to 0.03 of the length) they changed by up to 4.5e-7: the criterion registered for the change, 1e-10, is **registered, not met** there. Those systems are ill-conditioned: in 60 plate solves the previous factor was off by up to 5.0e-7 and the new one by up to 3.0e-7 from an iteratively refined solution, the new one closer in 37 and more than twice as far in 8 (on another processor kernel 35 and 11).

The runnable example applies a 1 N downward load to the end of a 120 × 18 × 12 mm cantilever. Its 10,368-tetrahedron mesh gives a first bending frequency of 719.92 Hz. With 2% damping specified for that mode, the mean downward tip displacement has an amplitude of 2.855 µm at zero frequency and 69.197 µm at the first natural frequency, where it lags the load by 89.92°. At 34,992 tetrahedra (refinement 9), the first frequency is 698.76 Hz. The corresponding static and resonant amplitudes are 3.033 and 73.518 µm. The tests also refine a rod against its analytical axial wave solution and compare displacement, elastic stress and support reactions on a two-material solid with an independent scikit-fem modal expansion.

[Runnable cantilever sweep](../../../examples/galerkin/cantilever_frequency_response_3d.py) · [Analytical tests](../../../tests/galerkin/test_structural_harmonic3d.py) · [Independent finite element comparison](../../../tests/galerkin/test_crosscheck_skfem_structural_harmonic3d.py) · [Natural frequencies and mode shapes](structural_modes3d.md)

Four-node tetrahedra are too stiff for a slender or thin solid: with fewer than 6 across the thickness, deflections come out
too small and frequencies too high, and the solver [warns](slender_solid3d.md).
## A resonance between the frequencies

A sweep shows only the frequencies it is given. In 40 boxes with 2 % damping, 20 frequencies from 0.3 to 6 times the first resonance
missed the largest amplitude in that range by more than 10 % in 33, by 66 % in the median (2026-12-24).

```python
from galerkin.structural_harmonic3d import skipped_resonance
found = skipped_resonance(mesh, response=response, **inputs)     # the inputs of the solve without frequency; None without one
found.frequency, found.displacement_amplitude                    # Hz, and the largest |u| there in m
```

It finds the 20 lowest modes, takes the one between the frequencies that would move most on its own, and solves the harmonic problem
at that frequency, so the amplitude is that of the whole body. Without damping it has no limit and is `None`. The search takes about as
long as two frequencies of the response. `searched_to` tells how far up it went when that is short of the last frequency. Told when the
amplitude is 10 % above the largest of the sweep, it missed none of 1,300 sweeps that were more than 10 % low and named none of 811
that were within 2 % (new boxes, 3 to 50 frequencies, 0.2 to 10 % damping). A frequency every 0.8 ζ f around a peak shows it within
7 %, with ζ the damping ratio there. A `mechanics.harmonic3d` document does this by itself
([in simcase](../simcase/mechanics_harmonic3d.md#finding-a-resonance)).

## What Rayleigh damping does away from the two frequencies it was set at

The two coefficients give the damping ratio ζ = α/(2ω) + βω/2. It has a chosen value at two frequencies only, is lower between them
and higher outside. Set at 2 % for modes 1 and 3 of those 40 boxes, it was 3 to 14 % at mode 8, whose peak came out 38 % lower in the
median and 85 % lower at worst than with 2 % for every mode; mode 2 came out up to 46 % higher. The largest displacement after a
step load changed by 11 % at most, the largest stress by 15 %. Nothing warns of it: the coefficients are an input. Set them at the two ends of the
range of frequencies that matters.

## When linear tetrahedra are too stiff

On linear tetrahedra the solve gives a `LockingWarning` when the response is wrong by roughly more than 7 % at half of the frequencies
or more, or when at one of them more than 10 % of the strain energy lies in the stress jumps between elements. A document reports it as
`W-P1-LOCKING`.

The estimate at a frequency is that energy over the work of the load, |f·u|: a stiffness too large by δK changes f·u by −u·δK·u to
first order, and the energy of the jumps stands for u·δK·u. It has no fitted constant; the 7 % was chosen on 170 cases. It sees bending
on few elements and too few elements to a wavelength alike: rods needed 10 to 16 elements to a wavelength, bent bars 8 through the
thickness. Near a resonance |f·u| is small beside the energy, and a small error of the stiffness is a large one of the response. A sweep
crosses such places on any mesh, so a few of them alone do not warn: **on a fine mesh the response close to an undamped resonance can
still be far off without a warning.** In 200 new rods and cantilevers all 118 that were more than 10 % wrong were reported, for a sweep
by its median error, and none of the 59 within 2 %.

**A bending beside a strong pull goes unnoticed**, here and in the solves below, because the estimate judges the energy: a cantilever 8
thicknesses long on 2 elements, with a side load and a pull 30 times as large, moves sideways 0.53 to 0.55 of the true amount without a
warning. Nor is the small sideways drift seen that a mesh cut in one direction gives a straight bar pulled along its axis.

`solve_vibroacoustic_3d` does the same for its solid. `solve_structural_transient_3d` warns above 7 % of the strain energy, at the
stored time with the most of it, `solve_explicit_dynamics_3d` likewise until the material yields,
and `solve_linear_buckling_3d` above 7 % in a mode.
