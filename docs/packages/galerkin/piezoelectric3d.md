# 3D piezoelectricity

**English** | [한국어](../../locales/ko/pages/packages/galerkin/piezoelectric3d.md)

`galerkin.piezoelectric3d` solves linear static piezoelectricity in 3D, in SI units, on P1
(four-node) or P2 (ten-node) tetrahedra, with the same order for displacement and potential. It
is the 3D counterpart of the plane-strain solver [`galerkin.piezoelectric`](piezoelectric.md) and
keeps its boundary and electrode contract.

```text
-div sigma = f,     div D = rho,
sigma = c^E S - e^T E,     D = e S + eps^S E,     E = -grad phi
```

The constitutive law is the e-form with Voigt order 1 = xx, 2 = yy, 3 = zz, 4 = yz, 5 = xz,
6 = xy and engineering shear strain (`S4 = 2 eps_yz`). The constants are taken **in the mesh
axes** and are fully anisotropic: no symmetry class is assumed. A ceramic poled along `+z` has its
usual 6mm constants; a crystal or a ceramic poled along another direction is given by its rotated
tensors.

```python
from galerkin.piezoelectric3d import (solve_piezoelectric_3d, solve_piezoelectric_harmonic_3d,
                                      solve_piezoelectric_modes_3d)
```

Three solves share the inputs below: the static `solve_piezoelectric_3d`, the natural frequencies
`solve_piezoelectric_modes_3d` and the harmonic response `solve_piezoelectric_harmonic_3d`
([Modes and harmonic response](#modes-and-harmonic-response)).

## Inputs

| Argument | Meaning |
|---|---|
| `mesh` | a connected `galerkin.Mesh3D` in metres with `tagged_faces` |
| `elasticity_tensor` | `c^E`, Voigt `(6, 6)` in Pa; a constant or an exact region table. Symmetric positive definite. |
| `piezoelectric_stress_coefficient` | `e`, Voigt `(3, 6)` in C/m²; constant or region table. |
| `relative_permittivity` | `eps^S / eps0`, `(3, 3)` or an isotropic scalar; constant or region table. Symmetric positive definite. |
| `electrodes` | `{name: (where, volts)}`. `where` is a face tag, a list of tags, or node ids (with `element_order=2` the midpoints of the mesh edges between two of the nodes join, unless the ids name edge nodes themselves, from `mesh.num_nodes` on as in `QuadraticMesh3D(mesh)`). `volts` is a real scalar (a prescribed potential) or `None`: a floating electrode, one unknown potential shared by all its degrees of freedom, with zero total charge (open circuit). Electrodes may not share a node. |
| `prescribed_displacement` | `{face tag or node id: (u_x, u_y, u_z)}` in m, any component `None` to leave it free (a roller), or a callback `(x, y, z) -> (..., 3)`. A node id holds that node only (point supports; with `element_order=2` also an edge node). The supports must remove the six rigid-body modes. |
| `prescribed_electric_potential` | `{tag: V or callback (x, y, z) -> (...)}`: a potential that need not be uniform (no charge is reported for it). It may not share a node with an electrode. |
| `traction` | `{tag: (3,) Pa or callback (x, y, z) -> (..., 3)}`, `sigma n` with `n` outward. |
| `surface_charge_density` | `{tag: C/m² or callback}` on faces that are not an electrode's or a prescribed potential's (`-D . n`, `n` outward). |
| `body_force_density` | `f` in N/m³: a constant 3-vector or a callback. |
| `free_charge_density` | `rho` in C/m³: a constant or a callback. |
| `element_order` | `1` or `2`, for displacement and potential alike. |

Faces in none of the mappings are traction free with zero normal `D`. The potential needs an
electrode with a voltage or a prescribed potential; floating electrodes do not fix it.

## Results

`Piezoelectric3DResult` (frozen; arrays read-only; `.units` maps each quantity field to its unit):

| Field | Shape | Unit / meaning |
|---|---|---|
| `element_order` | int | 1 or 2 |
| `dof_coordinates` | `(D, 3)` | m: the mesh nodes, then (P2) the edge midpoints in `galerkin.QuadraticMesh3D`'s order |
| `displacement` | `(D, 3)` | m at the degrees of freedom |
| `electric_potential` | `(D,)` | V at the same places |
| `strain` | `(T, 6)` | Voigt `(xx, yy, zz, yz, xz, xy)`, engineering shear |
| `stress` | `(T, 6)` | Pa, the same order |
| `electric_field` | `(T, 3)` | V/m |
| `electric_flux_density` | `(T, 3)` | `D`, C/m² |
| `charge` | dict | `{electrode: C}`, the free charge on each electrode (the consistent reaction); zero on a floating electrode up to round-off |
| `electrode_potential` | dict | `{electrode: V}`, including the floating electrodes' solved potentials |
| `reaction_force` | `(D, 3)` | N at the prescribed displacement components, zero elsewhere |
| `stored_energy` | float | `1/2 int (sigma:S + D.E)`, J |

The element fields are constant on P1 tetrahedra and the volume mean (the centroid value) on P2
ones. On P2 the stored energy is therefore not the sum of `1/2 V (sigma.S + D.E)` of the element
fields; integrate from the degrees of freedom instead.

## Modes and harmonic response

`solve_piezoelectric_modes_3d(mesh, *, <materials>, mass_density, electrodes,
prescribed_displacement=None, mode_count=1, element_order=1)` returns the `mode_count` lowest undamped
natural frequencies. An electrode at `0` V is shorted and an electrode with `volts=None` is open
(floating); other voltages and `prescribed_electric_potential` are refused. Supports are optional and
are held at zero; a body free to move has rigid-body modes near 0 Hz. The potential is condensed
exactly, `K* = K + G M^-1 G^T`, and `K* x = omega² M_u x` (`M_u` the consistent mass, `mass_density` in
kg/m³, a scalar or a region table) is solved densely below 600 free displacement components and by
shift-invert Lanczos above; there the modes below the highest one are counted and any skipped are
looked for again (until 2026-12-24 a square body held on one face could lose one: 3 of 288 solves). The count takes one more factorization: about 1.5 times the
time of the solve before (1.31 to 1.55 measured), on 4,096 to 6,859 nodes. A mode closer than about 1e-6 (in frequency squared) to the highest
returned one can still be exchanged for it. With the electrodes shorted the frequencies are the resonances `f_r`; with
the driven electrode open they are the antiresonances `f_a`.

`PiezoelectricModes3DResult`: `frequency` `(K,)` Hz ascending; `mass_normalized_displacement`
`(K, D, 3)` in `1/kg^(1/2)` (`u^T M_u u = 1`); `mass_normalized_electric_potential` `(K, D)` and
`electrode_potential` `{electrode: (K,)}` with the same scaling; `relative_residual` `(K,)`,
`|K x + G phi - lambda M x| / (|K x| + (|lambda| + k) |M x|)` with `k = max diag K / max diag M`.

`solve_piezoelectric_harmonic_3d(mesh, *, <materials>, mass_density, frequency, <the static boundary
inputs>, element_order=1)` solves `[[K - omega² M_u, G], [G^T, -M]]` at each frequency of a nonempty 1D
sequence in Hz. Loads and voltages are real amplitudes in phase with `exp(-i omega t)`. Supports are
optional above 0 Hz. Without loss, an undamped resonance makes the system singular and is refused.
[Beside a resonance](#beside-a-resonance) the solution is corrected or refused.

`PiezoelectricHarmonic3DResult`: `frequency` `(F,)`; complex `displacement` `(F, D, 3)` m,
`electric_potential` `(F, D)` V and `reaction_force` `(F, D, 3)` N; `charge` `{electrode: (F,)}` C,
`electrode_potential` `{electrode: (F,)}` V and `electrode_current` `{electrode: (F,)}` A,
`-i omega charge`, the current into the electrode. The admittance of a driven electrode is
`electrode_current / V`. Lossless materials give real phasors.

**Material loss.** Two keyword arguments add frequency-independent loss. Each is a scalar or a region table with
values in `[0, 1]`, default `None`:

- `mechanical_loss_factor` `eta`: `c^E (1 - i eta)`. It is the reciprocal of the mechanical quality factor `Q_m`.
- `loss_tangent` `tan delta`: `eps^S (1 + i tan delta)`.

These are the passive signs in `exp(-i omega t)`. The piezoelectric coefficients `e` stay real. With loss, each
frequency solves `[[K - i K_eta - omega² M_u, G], [G^T, -(M + i M_delta)]]`, where `K_eta` and `M_delta` are `K`
and `M` assembled again with each tetrahedron's element matrix weighted by its region's factor. The response is
finite at resonance. The system is assembled in `exp(-i omega t)` directly, so no value is conjugated. When both
arguments are `None` or zero everywhere, the lossless real solve runs.

Refused with `ValueError` before any factorization: a negative, non-finite or complex value, a boolean, a value
above 1, and a region table that misses or adds a region. Text is refused with `TypeError`, as for every argument.
The modes stay undamped.

### Beside a resonance

The rounding of the assembled matrices moves the resonances of a slender body, and the residual check does not see it. Beside an
undamped or lightly damped resonance the response was therefore wrong without a sign of it: on a clamped bar 1000 times as long
as thick, 1e-5 from its first resonance, by up to 7 %, and closer to it or on longer bars by many times.

Every frequency is now judged by the stresses and flux densities of the elements, taken from differences to each element's first
node. When the correction they still ask for is at most 1e-8 of the largest displacement and of the largest potential, the
solution is returned as solved. Otherwise it is corrected with the same factor (a few steps of GMRES) until it settles. The
frequency is refused when rounding can still move the solution by more than 1e-6 of itself. A displacement or potential that is zero but for rounding, such as the potential between two
shorted electrodes under uniaxial stress, is compared with 1e-3 of what the electric field or the strain would cause across
one element.

Criteria registered on 2026-12-24 before the implementation, for clamped bars of a coupled material, 5 to 5000 (P1) and 5 to 300
(P2) times as long as thick, with 1 V and an end load, their electrodes shorted or open, mechanical loss factors 0, 1e-8 and
1e-4, metres and millimetres, ±1e-3 to ±1e-7 from the first resonance of the mesh, on OpenBLAS's SkylakeX, Haswell and Prescott
kernels, against the same mesh with element forces in 80-bit arithmetic:

| Check | Criterion | Measured |
|---|---|---|
| Error of displacement, potential and charge | `<= 1e-6` | **registered, not met**: the 3832 accepted solves with a reference were within 1.9e-7 (127 more had none), but 4 of 2299 in an independent review were 1.1e-6 to 2.9e-6 off. The charge was judged on shorted electrodes; an open one has none. Where the parts of an electrode's charge nearly cancel, compare it with the sum of their sizes: against the small total it can be 0.3 % off. Before, 816 of the same displacements were more than 1 % off |
| Refusals up to 1000 thicknesses, 1e-4 or more from the resonance | none | met; one of the 3960 solves was refused, or five when these small meshes are factored in the nested-dissection order too: P2 bars of ratio 100 at 1e-7 |
| Solutions without a correction | same bits | met |
| Solves of the existing tests | none corrected | **registered, not met**: 9 of 1982, whose measured correction was 1.1e-8 to 2.0e-7, at a thousandth of the resonance |
| Time per frequency without a correction, 12,100 and 41,984 unknowns | at most 10 % more | met: 4.2 % and 2.4 %, with the matrices factored in the nested-dissection order; 9 to 11 % at 704 unknowns |
| Metres and millimetres | same decision | **registered, not met**: those refusals |

A free body far below its first resonance moves almost rigidly, and its strain is lost in the rounding of that motion: it is
refused in the same way. A 1 cm cube spun by a load is refused at 1 Hz and below.

## Formulation

The weak form and the symmetric indefinite system `[[K, G], [G^T, -M]] [u; phi] = [F; -Q]` are
those of the plane-strain solver, with the 6-component Voigt strain. The potential is scaled by
`s = sqrt(max|c| / max|eps|)`, floating electrodes are condensed into one unknown each, and the
system is solved by sparse LU (SuperLU) with two iterative-refinement steps and a normalised
residual check (`1e-10`). From a certain mesh size on (a cube of 7 P1 or 4 P2 cells a side; the
cells are counted along each axis, whatever their shape), the matrix, and those of the modal solve, are
factored with diagonal pivots in a nested-dissection order of the node positions, made once for
all the frequencies of a harmonic solve. A factor with a rounding-sized pivot, or with a backward
error above `1e-10` on a check solve, is made again in SuperLU's `MMD_AT_PLUS_A` order with
partial pivoting. That is also the factor of smaller and slender meshes, whose results are
bit-for-bit those before 2026-12-23; the others changed by rounding. In thin plates rounding is
large: a bent second-order plate one cell thick changed by 5e-12 of its largest displacement at a
length of 20 thicknesses, 4e-9 at 100 and 1.1e-6 at 300, where the errors against an iteratively
refined solution are 2e-9 (former) and 5e-9 (new) at 100, and 3e-7 and 8e-7 at 300.

The criterion registered for the change, a difference of at most 1e-10 between the two factors, is
**registered, not met** on seven of the 28 meshes it was judged on, all thin plates. Their stiffness
is ill-conditioned, so the former solution is not accurate to 1e-10 either (except on the second mesh,
barely): the errors below are against an iteratively refined solution, for a right-hand side
sin(1 + 1.3 k), relative to the largest entry. Neither factor is the better one throughout.

| Plate (sides; cells; order) | Error, former factor | Error, new factor |
|---|---|---|
| 1:1:0.01; 28 × 28 × 3; P1 | 1.5e-10 | 3.3e-10 |
| 4:1:0.05; 42 × 13 × 4; P1 | 7.7e-11 | 5.2e-10 |
| 2:1:0.02; 25 × 13 × 6; P1 | 1.7e-9 | 4.7e-10 |
| 1:1:0.02; 13 × 13 × 3; P2 | 5.5e-10 | 1.7e-9 |
| 1:1:0.01; 18 × 18 × 2; P2 | 9.8e-9 | 8.9e-9 |
| 4:1:0.05; 27 × 8 × 2; P2 | 7.0e-9 | 3.2e-9 |
| 2:1:0.02; 16 × 8 × 4; P2 | 6.7e-8 | 1.5e-7 |

Stiffness integrals use the one-point rule (P1)
or the positive four-point degree-2 rule (P2), both exact for element-constant materials. Loads
and callbacks use collapsed Gauss rules: degree 5 in the volume and degree 6 on faces. An
electrode's charge is the sum of `M phi - G^T u - q` over its degrees of freedom, with the sign
of the conductor charges of galerkin's electrostatics.

## Validation

Cases and criteria were registered before results, before any engine code existed (pre-registration of
2026-12-15). Tests are in `tests/galerkin/test_piezoelectric3d_exact.py`,
`test_piezoelectric3d_convergence.py` (with the slow P2 files `..._p2_dirichlet.py` and
`..._p2_mixed.py`), `test_piezoelectric3d_dynamics.py`, `test_crosscheck_skfem_piezoelectric3d.py` and
`test_piezoelectric3d_inputs.py`. Materials, meshes and closed forms are in
`tests/galerkin/piezoelectric3d_cases.py`. "Rotated PZT-4" is PZT-4 (the constants of the
plane-strain page) rotated as tensors about `(1, 2, 3)/sqrt(14)` by 0.9 rad, so every Voigt entry
is nonzero.

| Row | Case | Criterion | Measured |
|---|---|---|---|
| S1 | uniform patch, rotated PZT-4, P1 and P2: (a) `u`, `phi` on all faces; (b) on `x = 0`, with traction and surface charge elsewhere | `u`, `phi` `<= 1e-10`; stress, `D` `<= 1e-9` | met; worst P2 (b) `9.7e-14` |
| S2 | quadratic patch with constant body force and free charge | P2 `u`, `phi` `<= 1e-10`; P1 control error `> 1e-6` | P2 met (`7.4e-14`); P1 control (b) `0.23` met; **(a) `1.8e-16`, not met** (see below) |
| S2d | S2(a) on `4 × 4 × 4` cells whose 27 interior nodes move by up to 0.15 cell (registered 2026-12-22 after S2(a)) | P2 `u`, `phi` `<= 1e-10`; P1 control error `> 1e-6` | met: `1.2e-15`, `3.8e-15`; P1 `2.7e-3` |
| S3 | thickness modes against `refsol.thickness_mode` (voltage, short circuit, open circuit), rollers on the sides, P1 and P2 | `u_z`, `phi`, top charge, open-circuit potential `<= 1e-10` | met; worst `9.1e-15` |
| S4 | electrode bookkeeping: grounded bottom, a 50 V and a floating top electrode, side traction, P1 and P2 | floating potential exactly shared; floating charge and charge balance `<= 1e-10`; energy identity `<= 1e-9`; stored energy from the element fields `<= 1e-9` | met (`5.8e-16` or less); **the element-field energy on P2: `7.1e-2`, not met** (see below) |
| S5 | manufactured solution on the 1 mm cube, rotated PZT-4: (a) Dirichlet on all faces; (b) traction and surface charge on `z = L`; P1 `n = 4, 8, 16`, P2 `n = 3, 6, 12` | orders of the two finest: P1 L2 `>= 1.8`, H1 `>= 0.85`; P2 L2 `>= 2.7`, H1 `>= 1.75` (`u` and `phi`) | P1 (a) 1.95 / 1.00 / 1.91 / 1.01, (b) 1.91 / 1.00 / 1.90 / 1.34; P2 (a) 3.03 / 1.99 / 3.36 / 2.20, (b) 3.06 / 1.99 / 3.45 / 2.28 (L2 u, H1 u, L2 phi, H1 phi) |
| S6a | plane-strain limit: a quadratic plane-strain field in a slab with rollers on its `y` faces, against `galerkin.piezoelectric` (P2) | `u`, `phi` `<= 1e-10` against the 2D engine and the closed form; `sigma_yy` and the 2D `stress_zz` `<= 1e-9` | met; worst `1.4e-14` |
| S6b | report only: the 2D cross-check strip extruded as a one-cell slab, three refinements | no gate | P2 finest: tip `6.5e-5`, charges `5.2e-6`, floating potential `6.6e-4` relative difference, decreasing with refinement |
| S7 | stored values of an independent scikit-fem 12.0.2 mixed `(u, phi)` solve on the same mesh (two regions: rotated PZT-4 under PZT-5H; a grounded, a 100 V and a floating electrode; traction and surface charge), computed before the engine existed | `u`, `phi`, charges, floating potential `<= 1e-9` | met: P1 `9.5e-15`, `9.9e-16`, `3.1e-15`, `4.0e-16`; P2 `4.0e-13`, `3.2e-14`, `1.1e-14`, `1.3e-14` |
| — | discrimination: `e` with its sign flipped, `e` rotated by `R^T` | S3 and S1(b) must fail by far | `2.0` and `0.45` relative error |
| M1 | thickness modes of a free `0.25 × 0.25 × 1` mm column (rollers on the sides), open (`f_a`) and shorted (`f_r`) against `sqrt(c33^D/rho)/(2t)` and the root of the `k_t²` relation (`refsol.thickness_mode_resonance` and `brentq`); P1 `nz = 16, 32, 64`, P2 `nz = 4, 8, 16` | P2 `nz = 16`: `f_a`, `f_r` `<= 1e-6`, `k_t` from `(f_r, f_a)` `<= 1e-5`; P1 `nz = 64` `<= 1e-3`; orders P1 `>= 1.8`, P2 `>= 3.5` | met: P2 `5.3e-7`, `4.2e-7`, `k_t` `3.8e-7`, orders 4.00 / 4.00; P1 `4.6e-5`, `3.6e-5`, orders 2.00 / 2.00 |
| M2 | harmonic admittance of the same column against `i omega C0 / (1 - k_t² tan(g)/g)` at `f/f_a = 0.3, 0.6, 1.2, 1.5`, and the static capacitance at `f = 1e-3 f_a` | P2 `nz = 16` `<= 1e-5`, P1 `nz = 64` `<= 2e-3`; static `<= 1e-6` | met: P2 worst `1.8e-6`, P1 worst `1.5e-4`; static `2.9e-7` |
| M3 | `k_33` from two static solves of a `1 × 1 × 4` mm bar (end electrodes, end traction), short and open | `u_top`, `k33²` `<= 1e-10` | met: worst `1.1e-13` |
| M3 report | the first length mode of the free bar (aspect 4), `k_33` from its `(f_r, f_a)` | no gate | dynamic `0.695`, static `0.693` |
| M4 | stored scikit-fem frequencies of the S7 block (dense Schur complement), six lowest modes, drive and ground shorted, float open | each `<= 1e-8` | met: P1 `5.7e-13`, P2 `1.2e-12` |

**Registered, not met.** Both misses are reported by the tests and not asserted; the gates are
unchanged.

- S2(a), the P1 control. On the all-Dirichlet quadratic patch the P1 error is `1.8e-16`, not
  above `1e-6`. The `3 × 2 × 2` Kuhn mesh has two interior vertices, and the constant-coefficient P1
  stencil of this translation-invariant mesh reproduces the quadratic field there. The mixed
  variant (b) separates P1 (`0.23`) from P2, and so does the disturbed mesh of S2d (`2.7e-3`).
- S4(iv) on P2. The P2 element fields are volume means, and the mean of a product is not the
  product of the means, so the registered metric holds only for P1 (`4.1e-16`, met). Post hoc, the
  same integral taken by quadrature from the degree-of-freedom values agrees to `1.5e-15`.

**Changes during development** (before the verdict, criteria unchanged): the check that refuses
surface charge on an electrode or a prescribed potential first compared degrees of freedom. It
refused a face whose three corners lay on neighbouring Dirichlet faces. It now compares faces.

### Material loss (registered 2026-12-20)

`tests/galerkin/test_piezoelectric3d_damping.py`. The references are the lossless closed forms with complex
constants `c* = c^E (1 - i eta)` and `eps^S* = eps^S (1 + i tan delta)`, written in the test:

- the thickness mode of a laterally rolled `0.0625 × 0.0625 × 1` mm PZT-4 column,
  `Q/V = C0* / (1 - k_t*² tan(g)/g)`;
- the 1D 31 length bar, `Y = -i omega (w L/t) eps33^T* [1 - k31*² + k31*² tan(kappa L/2)/(kappa L/2)]`.

Losses are `eta = 0.01` and `tan delta = 0.004`. The peak is the maximum of the conductance `Re Y`, and the width is
the distance between its half-power points.

| Row | Check | Gate | Result |
|---|---|---|---|
| D0 | `None`, `0`, `0.0` and all-zero tables against the call without loss arguments, P1 and P2, SHA-256 of every output | identical | met |
| DT1 | `Q/V` at `f/f_a = 0.3, 0.6, 1.2, 1.5` and at the lossless `f_r`, `f_a`; cases `eta`, `tan delta`, both | P2 `nz = 16` `<= 1e-5`, resonance points `<= 5e-4`; P1 `nz = 64` `<= 2e-3`, `<= 5e-2` | off resonance met: P2 worst `1.9e-6`, P1 `2.6e-4`; resonance points met with `eta`: P2 `9.4e-5`, `1.6e-4`, P1 `1.3e-2`, `2.2e-2` |
| DT2 | convergence at `f_r`, `eta` only; P2 `nz = 4, 8, 16`, P1 `16, 32, 64` | errors fall; order P2 `>= 3.5`, P1 `>= 1.8` | met: P2 4.17 (`3.3e-2`, `1.7e-3`, `9.4e-5`), P1 2.00 |
| DW1 | thickness peak and width, both losses, P2 `nz = 16` | peak `<= 1e-5`, width `<= 1e-3` | met: `4.5e-7`, `5.7e-7` |
| DW2 | quarter of a `20 × 2 × 0.5` mm 31 bar, P2 `h = 0.25` mm, `eta` only, against the 1D form (model tolerance); `Delta f / (eta f_peak)` | peak 1 %, width 5 %; `1 ± 5 %` | met: 0.049 %, 0.049 %; 1D `1.00044`, 3D `1.00044` |
| DR | two-layer column: `{lower: eta, upper: eta}` against scalar `eta`; `eta` in the lower half only, width over the uniform width | identical; `0.4` to `0.6` | met; `0.49999` |
| DP | `Re Y` over `0.1` to `1.6 f_a` (40 frequencies, P1 `nz = 16`), nine pairs of `eta, tan delta` in `{0, 0.004, 0.01}` | `> 0` with loss, exactly 0 without | met: smallest `Re Y / |Y|` with loss `4.4e-4` |
| DI | refusals before any factorization, the argument named | `ValueError`; text `TypeError` | met |
| — | fault injections: either sign flipped, `eta` on the mass, viscous `eta f / 1 MHz`, one region's `eta` for all, `tan delta` on `e`, `eta` on `c33` only | each fails a row | caught by DT1, DT2, DW1, DW2, DR or DP. Zero loss sent through the complex path gives identical bytes, so D0 cannot tell it (expected when registered) |

**Registered, not met.** DT1 with `tan delta` alone at the resonance points. The errors at `f_r` and `f_a` are P2
`6.1e-3` and `1.1e-3` (gate `5e-4`) and P1 `0.64` and `0.15` (gate `5e-2`). They are reported by the test and not
asserted; the gate is unchanged. The dielectric loss alone barely damps the resonance: the closed form's
`|d ln(Q/V) / d ln f|` at `f_r` is about `1.3e4`, against about 200 with `eta = 0.01`. The discretization's frequency
error is therefore amplified far beyond the `2/eta` the gate assumed. The P2 error at `f_r` falls at order 4.0 from
`nz = 8` to `64`: `1.1e-1`, `6.1e-3`, `3.7e-4`, `2.3e-5`.

Records: with `eta = 0.002` (`Q_m = 500`), P2 errors at `f_r` and `f_a` are `8.5e-3` and `1.4e-2` at `nz = 8`, and
`4.7e-4` and `7.8e-4` at `nz = 16`. The thickness mode's width over `eta f_peak` is `0.978`, closed form and FE. No
textbook relation is claimed for the piezoelectrically stiffened mode.

## Limits

- The static solve, and the harmonic one at 0 Hz, refuse a part that meets the rest only along a line or at a point and that no support holds: the piezoelectric
  coupling does not resist a rigid motion.
- Linear; static, modal and harmonic. Loss is two frequency-independent material factors, harmonic only.
  There is no viscous (Rayleigh) damping and no piezoelectric loss factor. A lossless harmonic solve at an
  undamped resonance, or [too close to one](#beside-a-resonance), is refused. Straight-sided tetrahedra only; NumPy and SciPy only, with no derivatives.
- The direct solve's fill grows quickly in 3D. The P2 manufactured case at `n = 12` (48,668
  unknowns) and its half-size mesh take 17 s and 2.1 GB for the whole test on one thread (70 s before the
  nested-dissection order). There is no iterative path.
- An electrode is an equipotential set of mesh degrees of freedom; it has no thickness or
  stiffness of its own.
- Electrode charges lose digits when permittivities differ greatly and no check reports it. Two dielectric layers in
  series without piezoelectric coupling, the dense one on the driven electrode (four cells a layer): relative charge
  error up to `2e-11` at a ratio of `1e4`, `5e-9` at `1e6` and `4e-7` at `1e8`.
