# 2D plane-strain piezoelectricity

**English** | [한국어](../../locales/ko/pages/packages/galerkin/piezoelectric.md)

`galerkin.piezoelectric` solves linear static piezoelectricity in 2D plane strain, per metre of
depth, in SI units, on P1 or P2 triangles (the same order for displacement and potential).

```text
-div sigma = f,     div D = rho,
sigma = c^E S - e^T E,     D = e S + eps^S E,     E = -grad phi
```

The constitutive law is the e-form with Voigt order 1 = xx, 2 = yy, 3 = zz, 4 = yz, 5 = xz,
6 = xy of the material axes. The mesh plane (x, y) is the material (1, 3) plane, and material
axis 2 is out of plane, with `S2 = S4 = S6 = 0` and `E2 = 0`. The in-plane engineering strain
`(S_xx, S_yy, gamma_xy)` is `(S1, S3, S5)` and the field `(E_x, E_y)` is `(E1, E3)`. A ceramic
poled along `+y` therefore has its poling axis 3 along `y`; poling along `-y` is expressed by the
sign of `e`.

```python
from galerkin.piezoelectric import solve_piezoelectric
```

## Inputs

| Argument | Meaning |
|---|---|
| `elasticity_tensor` | `c^E`, Voigt `(6, 6)` in Pa; a constant or an exact region table. Symmetric and positive definite on `(S1, S3, S5)`. |
| `piezoelectric_stress_coefficient` | `e`, Voigt `(3, 6)` in C/m²; constant or region table. |
| `relative_permittivity` | `eps^S / eps0`, `(3, 3)` or an isotropic scalar; constant or region table. Symmetric and positive definite on `(1, 3)`. `eps0` is `scipy.constants.epsilon_0`, as in `galerkin.electrostatics`. |
| `electrodes` | `{name: (where, volts)}`. `where` is a boundary tag, a list of tags, or node ids (with `element_order=2` the midpoints of the mesh edges between two of the nodes join). `volts` is a real scalar (a prescribed potential; an array, even of one element, raises `ValueError`) or `None`: a floating electrode, one unknown potential shared by all its degrees of freedom, with zero total charge (open circuit). Electrodes may not share a node. |
| `prescribed_displacement` | `{tag: (u_x, u_y)}` in m, either component `None` to leave it free (a roller), or a callback `(x, y) -> (..., 2)`. A point on two tags keeps its first value; values that differ by more than `1e-12` relative are refused. The supports must remove the three rigid-body modes. |
| `prescribed_electric_potential` | `{tag: V or callback (x, y) -> (...)}`: a potential that need not be uniform (no charge is reported for it). It may not share a node with an electrode. |
| `traction` | `{tag: (2,) Pa or callback (x, y) -> (..., 2)}`, `sigma n` with `n` outward. |
| `surface_charge_density` | `{tag: C/m² or callback (x, y) -> (...)}`, free charge on boundary edges that are not an electrode's (`-D . n` with `n` outward). |
| `body_force_density` | `f` in N/m³: a constant 2-vector or a callback. |
| `free_charge_density` | `rho` in C/m³: a constant or a callback. |
| `element_order` | `1` or `2`, for displacement and potential alike. |

Boundaries in none of the mappings are traction free with zero normal `D`. The potential needs
an electrode with a voltage or a prescribed potential; floating electrodes do not fix it.

## Results

`PiezoelectricResult` (frozen; arrays read-only; `.units` maps each quantity field to its unit):

| Field | Shape | Unit / meaning |
|---|---|---|
| `displacement` | `(N + E, 2)` | m at the degrees of freedom: the `N` nodes, then (P2) the midpoints of `edges` |
| `electric_potential` | `(N + E,)` | V at the same places |
| `edges` | `(E, 2)` | the node pairs (low, high) of those midpoints; empty for P1 |
| `strain` | `(T, 3)` | `(S_xx, S_yy, gamma_xy)` |
| `stress` | `(T, 3)` | Pa, `(sigma_xx, sigma_yy, sigma_xy)` |
| `stress_zz` | `(T,)` | Pa, the out-of-plane normal stress `sigma2 = c21 S1 + c23 S3 + c25 S5 - e12 E1 - e32 E3` |
| `electric_field` | `(T, 2)` | V/m |
| `electric_flux_density` | `(T, 2)` | `D`, C/m² |
| `charge_per_depth` | dict | `{electrode: C/m}`, the free charge on each electrode (`-int D . n ds`, the consistent reaction); zero on a floating electrode up to round-off |
| `electrode_potential` | dict | `{electrode: V}`, including the floating electrodes' solved potentials |
| `reaction_force_per_depth` | `(N + E, 2)` | N/m at the prescribed displacement components, zero elsewhere |
| `stored_energy_per_depth` | float | `1/2 int (sigma:S + D.E)`, J/m |

The element fields are constant on P1 triangles. On P2 triangles they are taken at the centroid,
as the element fields of galerkin's quadratic electrostatics are.

## Formulation

With `a(u, v) = int S(v):c S(u)`, `g(v, phi) = int grad phi . e S(v)`, `m(phi, psi) =
int eps grad phi . grad psi`, `F(v) = int f.v + int t.v` and `Q(psi) = int rho psi + int sigma_s
psi`, the weak form is `a(u, v) + g(v, phi) = F(v)` and `m(phi, psi) - g(u, psi) = Q(psi)`. The
electrical rows are multiplied by `-1`, which makes the system symmetric and indefinite:
`[[K, G], [G^T, -M]] [u; phi] = [F; -Q]`. `K` is positive definite once the supports hold,
and `M` is positive definite.

The potential is scaled by `s = sqrt(max|c2| / max|eps2|)` to balance the blocks. Floating
electrodes are condensed into one unknown each. The system is solved by sparse LU with two
iterative-refinement steps and a normalised residual check (`1e-10`). Element integrals use the
6×6 Gauss–Duffy product rule, exact for the polynomial integrands with element-constant
materials. Edge loads use 5-point Gauss. An electrode's charge is the sum of
`M phi - G^T u - q` over its degrees of freedom, with the same sign as the conductor charge of
`galerkin.electrostatics`.

## Validation

Cases and criteria were registered before results (pre-registration of 2026-12-07). Tests are in
`tests/galerkin/test_piezoelectric_solver.py`, with the material, meshes and closed forms in
`tests/galerkin/piezoelectric_cases.py`. The material inputs are PZT-4-type constants: `c11 =
139`, `c12 = 77.8`, `c13 = 74.3`, `c33 = 115`, `c44 = c55 = 25.6`, `c66 = 30.6` GPa; `e31 =
-5.2`, `e33 = 15.1`, `e15 = 12.7` C/m²; `eps11/eps0 = 730`, `eps33/eps0 = 635`. Their source
is not evidence; they are inputs.

| Case | Criterion | Measured |
|---|---|---|
| (i) uniform-field patch, perturbed unstructured mesh, P1 and P2: (a) affine `u`, `phi` on the whole boundary; (b) the same state by tractions and surface charge with three held displacement components and one potential node | `u`, `phi`, `S`, `sigma`, `sigma_zz`, `E`, `D` exact to `1e-12`; every coefficient (`c11, c13, c33, c55, e31, e33, e15, eps11, eps33`) in use | pass |
| (ii) thickness modes on a `20 mm × 2 mm` plate, electrodes at `y = 0` (ground) and `y = h`, P1 and P2: T1 voltage-driven with rollers; T2 short circuit under `sigma_yy = -P`; T3 open circuit (floating top electrode) under `-P`; T4 transverse (31) mode, sides free | closed forms to `1e-12` (displacement, stresses, `sigma_zz`, field, charges, open-circuit voltage) | pass |
| (iii) manufactured solution, unit square, `n = 8 ... 64`, P1 and P2 | last orders P1 L2 `>= 1.8`, H1 `>= 0.9`; P2 L2 `>= 2.8`, H1 `>= 1.8` (`u` and `phi`); finest errors `<= C` × interpolation error | P1: 2.00 / 1.00 / 2.00 / 1.00 (L2 u, H1 u, L2 phi, H1 phi); P2: 3.00 / 2.00 / 3.00 / 2.00; finest errors 0.91–1.29 × the interpolation errors |
| (iv) Clapeyron `int (sigma:S + D.E) = F.u + Q.phi + sum V_k Q_k + reactions . prescribed values`, four setups, P1 and P2; reciprocity `(load_B . u_A) = V Q_B` | `1e-10` | pass |
| (v) uncoupled limit `e = 0`: P1 displacement, stress and reactions against `galerkin.elasticity` (plane strain, isotropic `c`); P1 and P2 potential and charges against `galerkin.electrostatics` | `1e-12` | pass |
| (vi) refusals | named errors | pass |
| Stored values of an independent scikit-fem mixed `(u, phi)` solve on the same mesh, P1 and P2 (a `20 mm × 2 mm` strip, a driven, a grounded and a floating electrode, traction and surface charge; `tests/galerkin/test_crosscheck_skfem_piezoelectric2d.py`) | displacement, potential, electrode charges, floating potential: `max |difference| / max |stored| <= 1e-10` | P1: `8.2e-11`, `3.3e-11`, `5.2e-13`, `5.4e-12`, met. P2: potential `5.4e-11`, charges `3.1e-12`, floating `6.8e-12`, met; **displacement `1.18e-10`, not met** (reported, not asserted) |
| Registered next comparison on a new case: stored values of an independent scikit-fem solve of a `10 mm × 1 mm` PZT-5H bimorph (layers poled `+y` and `-y`, clamped left, electrodes `+50 V` top, `-50 V` bottom, `0 V` on the middle plane), P1 and P2 (`tests/galerkin/test_crosscheck_skfem_piezoelectric_bimorph.py`) | the same four metrics plus the tip deflection instead of the floating potential, each within `max(1e-10, 10 ×` (this engine's + the independent solve's round-off floor)`)`, floors measured before the values | met: P1 `3.1e-11`, `3.5e-12`, `5.4e-12`, `3.1e-11` against `2.5e-9`, `2.7e-10`, `3.7e-10`, `2.5e-9`; P2 `1.15e-9`, `1.60e-10`, `1.95e-10`, `1.15e-9` against `1.24e-8`, `1.69e-9`, `2.08e-9`, `1.25e-8` |

The closed forms (registered signs) are as follows. T1 has `E3 = -V/h`, `S3 = e33 E3/c33` and
top charge `Q = L (eps33 + e33²/c33) V/h`. T2 has `S3 = -P/c33` and `Q_top = +L e33 P/c33`. T3
has `S3 = -P/(c33 + e33²/eps33)` and open-circuit voltage `(e33/eps33) S3 h`. T4 solves
`sigma_xx = sigma_yy = 0` for `S1`, `S3` and checks `sigma_zz = c12 S1 + c13 S3 - e31 E3`.

The threshold constant `C = max(3, 1/(1 - k²_max)) = 39.61`. `k²_max = 0.975` is the largest
plane-strain e-form coupling `e²/(c^E eps^S)`, dominated by the shear term `e15²/(c55 eps11)`.
The coupled system is indefinite, so Céa's lemma does not apply as such. `C` is therefore an
upper-bound estimate, not a prediction; the orders are the operative criterion.

**Stored comparison, P2 displacement not met.** The registered gate was a fixed `1e-10`. The
round-off floors of the two solves, measured before the values were compared, sum to about
`7.6e-11` for the P2 displacement, so the gate left a margin of 1.3 times. The largest difference, `7.9e-16` m at the
free corner against `max |u| = 6.7e-6` m, is of the size of that floor. This explanation came after
the result and does not change the verdict: the gate stays `1e-10`, the stored values are unchanged,
and the test reports the P2 displacement without asserting it.

**Stored comparison, bimorph: threshold sizes.** The bimorph's thresholds follow its round-off floors,
which are large: the P2 displacement floor of this engine is `1.1e-9` (the coupled system mixes
`u ~ 1e-6` m with `phi ~ 1e2` V and `c ~ 1e11` Pa with `eps ~ 1e-8` F/m). The P2 displacement and tip
thresholds are therefore `1.24e-8` and `1.25e-8`, and the measured differences sit at about one
floor. This comparison catches only defects larger than about `1e-8` relative in the P2 displacement
and tip deflection (`2.5e-9` for P1); smaller defects are left to the analytical and
manufactured-solution tests above.

**Changes after results** (criteria and thresholds unchanged):

1. A quantity whose exact value is zero is compared against a stated natural scale instead of
   itself, still to `1e-12`. This covers the field in short circuit, `sigma_xx` and `sigma_yy` in
   T4, and `sigma_xy`. The scale is `c33 |S3|` for stress and `e33 |S3| / eps33` for the field.
2. In (v) the P2 potential is compared at the mesh nodes only, because `galerkin.electrostatics`
   does not report its P2 midpoint values.

## Limits

- Linear, static, plane strain in the material (1, 3) plane. There is no plane-stress or
  generalised plane-strain form, no in-plane rotation of the poling axis, no dynamics and no
  losses.
- Materials whose in-plane and antiplane parts couple are refused (for example a ceramic poled
  out of plane).
- Straight-sided triangles; NumPy only, no derivatives.
- An electrode is an equipotential set of mesh degrees of freedom; it has no thickness or
  stiffness of its own.
- Electrode charges lose digits when permittivities differ greatly and no check reports it. Two dielectric layers in
  series without piezoelectric coupling, the dense one on the driven electrode: relative charge error up to `2e-10`
  at a ratio of `1e4`, `2e-8` at `1e6` and `7e-6` at `1e8`.
