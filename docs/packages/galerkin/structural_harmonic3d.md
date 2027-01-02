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
| `rounding_correction` | (F,) or empty | [Slender bodies](#slender-bodies) and [resonances](#beside-a-resonance): what a correction left; empty when no frequency needed one |

Here F, N and T are the counts of frequencies, nodes and tetrahedra. Stress is recovered from the elastic strain. The support reactions also include inertia and Rayleigh damping. For a component driven by a real positive reference load, a positive displacement phase in this convention denotes a time lag. For each frequency the residual is divided by the sum of the norms of the stiffness, inertia and applied-load terms, including their damping weights. Above a relative residual of 1e−6, and [beside a resonance](#beside-a-resonance), the frequency is corrected as described [below](#slender-bodies), or refused. This linear model assumes small strain about an unstressed configuration.

On all but small and slender meshes the complex symmetric matrix of each frequency is factored with diagonal pivots in a nested-dissection order made once from the node positions, and every solve takes one step of iterative refinement: one frequency on 11,000 nodes went from 18 to 6.7 s and from 1.19 to 0.83 GB. A factor that fails its pivot test or a check solve is made again in SciPy's default ordering, as before 2026-12-24, and so is that of a system within 1e-12 of singular. The refusals at an undamped natural frequency were the same in 144 cases within 1e-9 of one. Results changed by rounding, by at most 7e-13 of the largest value on compact solids. On thin plates (thickness 0.002 to 0.03 of the length) they changed by up to 4.5e-7: the criterion registered for the change, 1e-10, is **registered, not met** there. Those systems are ill-conditioned: in 60 plate solves the previous factor was off by up to 5.0e-7 and the new one by up to 3.0e-7 from an iteratively refined solution, the new one closer in 37 and more than twice as far in 8 (on another processor kernel 35 and 11).

The runnable example applies a 1 N downward load to the end of a 120 × 18 × 12 mm cantilever. Its 384 ten-node tetrahedra give a first bending frequency of 681.10 Hz. With 2% damping specified for that mode, the mean downward tip displacement has an amplitude of 3.193 µm at zero frequency and 77.417 µm at the first natural frequency, where it lags the load by 89.93°. At 1,296 of them (refinement 3) the values are 681.01 Hz, 3.194 and 77.426 µm. Linear tetrahedra are too stiff here: 10,368 of them give 719.92 Hz, 2.855 and 69.197 µm. The tests also refine a rod against its analytical axial wave solution and compare displacement, elastic stress and support reactions on a two-material solid with an independent scikit-fem modal expansion.

[Runnable cantilever sweep](../../../examples/galerkin/cantilever_frequency_response_3d.py) · [Analytical tests](../../../tests/galerkin/test_structural_harmonic3d.py) · [Independent finite element comparison](../../../tests/galerkin/test_crosscheck_skfem_structural_harmonic3d.py) · [Natural frequencies and mode shapes](structural_modes3d.md)

Four-node tetrahedra are too stiff for a slender or thin solid: with fewer than 6 across the thickness, deflections come out
too small and frequencies too high, and the solver [warns](slender_solid3d.md).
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

### On ten-node tetrahedra and against the solver before

Measured again (2026-12-24) when the two solves had taken ten-node tetrahedra: bars of 40 cells, 20 to 5000 times as long as thick, turned
and moved at random, Poisson ratios 0 to 0.45, damping ratios 0, 1e−8 and 1 %, seven frequencies from 0 to 2.5 times the first one and
down to 1e−5 beside it, against the same mesh with element forces in 80-bit arithmetic.

| | Linear | Ten-node |
|---|---|---|
| Solves | 630 | 420 |
| Answers off by more than 1e−6 of the displacement, before | 162, up to 2.1e−2 | 41, up to 9.9e−4 |
| now | 0, at most 1.6e−8 | 2, at most 1.6e−6, both with `W-ROUNDING-UNCERTAIN` in a document |
| Refused, before | 165 | 304 |
| now, all of them refused before too | 40 | 103 |
| Paths of 60 steps refused, before and now | 16 of 60, 0 | 24 of 40, 0 |

- **registered, not met**: accepted answers right to 1e−6 on ten-node tetrahedra; 2 of 317 are not.
- **registered, not met**: no refusal up to 1000 thicknesses and 1e−4 or more from the resonance on ten-node tetrahedra; 20 of 205 undamped
  solves from 168 thicknesses on are "numerically singular". On linear tetrahedra there is none.
- **registered, not met**: no error more than 10 times its estimate; one of 1.6e−7 with an estimate of 8.1e−9. A review (1453 solves of
  eight other bodies) found 4 on one CPU kernel and 7 on another, up to 27 times, all with a damping ratio of at most 1e−8 and within 1e−5
  of the resonance. Of all its answers 2 and 4 are off by more than 1e−6 without a warning, by 1.1e−6 and 3.1e−6 at most, within 1e−7 of it.
- **registered, not met**: at most 10 % more time for a frequency without a correction. At 5,535 unknowns it took 10 to 21 % more, at
  14,739 on linear tetrahedra 8 to 9 %, at 10,125 on ten-node ones it was within the scatter of 3 %: the added solve and element
  forces are a smaller part of a larger factorization.

The two answers above 1e−6, at 3500 and 3900 thicknesses and 1e−5 from the resonance, are the rounding of the element stresses
themselves, multiplied by the resonance. The check that the factorization is unique counts the rounding of the assembled matrices, which is larger for ten-node tetrahedra;
the correction could resolve many of these. Give the damping, or move the frequency. In the review it began at a length of 160 thicknesses
1e−3 from an undamped resonance, at 35 thicknesses 1e−5 from it, and at 787 thicknesses at 0 Hz, a static solve, where only a frame, plate or shell model
helps. Near these limits the last digits decide: 11 of the 1453 solves, on the resonance itself with a damping ratio of 1e−10 or 1e−8, were refused on one of the two
CPU kernels and answered on the other, off by 7.7e−6 to 3.6e−4 and each with an estimate above 1e−6, of which a document warns.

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
long as two frequencies of the response from about 5,000 unknowns on, and up to 7 on a small mesh of linear tetrahedra. `searched_to` tells how far up it went when that is short of the last frequency. Told when the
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
and `solve_linear_buckling_3d` above 7 % in a mode. `solve_piezoelectric_modes_3d` warns above 10 % in a mode, on the jumps of c^E times
the strain; `solve_piezoelectric_harmonic_3d` has [limits of its own](../simcase/piezoelectric_harmonic3d.md).
