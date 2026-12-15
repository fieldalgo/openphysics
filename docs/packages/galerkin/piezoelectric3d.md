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
| `electrodes` | `{name: (where, volts)}`. `where` is a face tag, a list of tags, or node ids (with `element_order=2` the midpoints of the mesh edges between two of the nodes join). `volts` is a real scalar (a prescribed potential) or `None`: a floating electrode, one unknown potential shared by all its degrees of freedom, with zero total charge (open circuit). Electrodes may not share a node. |
| `prescribed_displacement` | `{face tag or node id: (u_x, u_y, u_z)}` in m, any component `None` to leave it free (a roller), or a callback `(x, y, z) -> (..., 3)`. A node id holds that vertex only (point supports). The supports must remove the six rigid-body modes. |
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
shift-invert Lanczos above. With the electrodes shorted the frequencies are the resonances `f_r`; with
the driven electrode open they are the antiresonances `f_a`.

`PiezoelectricModes3DResult`: `frequency` `(K,)` Hz ascending; `mass_normalized_displacement`
`(K, D, 3)` in `1/kg^(1/2)` (`u^T M_u u = 1`); `mass_normalized_electric_potential` `(K, D)` and
`electrode_potential` `{electrode: (K,)}` with the same scaling; `relative_residual` `(K,)`,
`|K x + G phi - lambda M x| / (|K x| + (|lambda| + k) |M x|)` with `k = max diag K / max diag M`.

`solve_piezoelectric_harmonic_3d(mesh, *, <materials>, mass_density, frequency, <the static boundary
inputs>, element_order=1)` solves `[[K - omega² M_u, G], [G^T, -M]]` at each frequency of a nonempty 1D
sequence in Hz. Loads and voltages are real amplitudes in phase with `exp(-i omega t)`. Supports are
optional above 0 Hz. An undamped resonance makes the system singular and is refused.

`PiezoelectricHarmonic3DResult`: `frequency` `(F,)`; complex `displacement` `(F, D, 3)` m,
`electric_potential` `(F, D)` V and `reaction_force` `(F, D, 3)` N; `charge` `{electrode: (F,)}` C,
`electrode_potential` `{electrode: (F,)}` V and `electrode_current` `{electrode: (F,)}` A,
`-i omega charge`, the current into the electrode. The admittance of a driven electrode is
`electrode_current / V`. Materials are lossless, so the phasors are real.

## Formulation

The weak form and the symmetric indefinite system `[[K, G], [G^T, -M]] [u; phi] = [F; -Q]` are
those of the plane-strain solver, with the 6-component Voigt strain. The potential is scaled by
`s = sqrt(max|c| / max|eps|)`, floating electrodes are condensed into one unknown each, and the
system is solved by sparse LU (SuperLU, `MMD_AT_PLUS_A` ordering) with two iterative-refinement
steps and a normalised residual check (`1e-10`). Stiffness integrals use the one-point rule (P1)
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
  variant (b) separates P1 (`0.23`) from P2.
- S4(iv) on P2. The P2 element fields are volume means, and the mean of a product is not the
  product of the means, so the registered metric holds only for P1 (`4.1e-16`, met). Post hoc, the
  same integral taken by quadrature from the degree-of-freedom values agrees to `1.5e-15`.

**Changes during development** (before the verdict, criteria unchanged): the check that refuses
surface charge on an electrode or a prescribed potential first compared degrees of freedom. It
refused a face whose three corners lay on neighbouring Dirichlet faces. It now compares faces.

## Limits

- Linear; static, modal and harmonic. There is no loss model, so a harmonic solve at an undamped
  resonance is refused and the phasors are real. Straight-sided tetrahedra only; NumPy and SciPy
  only, with no derivatives.
- The direct solve's fill grows quickly in 3D. The P2 manufactured case at `n = 12` (48,668
  unknowns) takes about 35 s and about 1 GB in SuperLU on one thread. There is no iterative path.
- An electrode is an equipotential set of mesh degrees of freedom; it has no thickness or
  stiffness of its own.
