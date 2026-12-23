# Axisymmetric inductance of a loop current (H_phi)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/axisymmetric_inductance.md)

`galerkin.axisymmetric_inductance.solve_axisymmetric_inductance` computes the
inductance, the azimuthal field and the direct-current resistance of a current that
flows in the (r, z) plane of a body of revolution: along a via barrel, out across a
plate, back along a coaxial return. The field of such a current is `H = H_phi(r, z) e_phi`.
This is a different problem from a ring current `J_phi`, whose field lies in the
(r, z) plane.

```python
import numpy as np
from galerkin import Mesh, rectangle_mesh
from galerkin.axisymmetric_inductance import solve_axisymmetric_inductance

base = rectangle_mesh(4e-3, 3e-3, 32, 24)                  # the (r, z) half plane in metres
r, z = base.nodes[base.triangles].mean(axis=1).T
names = ["barrel", "gap", "return", "plate", "outside"]    # a barrel and a tube joined by a plate at the top
regions = np.select([(z > 2.5e-3) | (r > 3.5e-3), z > 2e-3, r < 1e-3, r < 3e-3], [4, 3, 0, 1], default=2)
mesh = Mesh(base.nodes, base.triangles, base.boundary, base.boundary_edges, regions, names)

result = solve_axisymmetric_inductance(
    mesh, current=1.0, conductors=("barrel", "plate", "return"), enclosed_regions=("gap",),
    electrical_conductivity=5.8e7, relative_permeability=1.0, limit="direct_current")
result.inductance, result.resistance        # H, Ohm over the full revolution
```

## Formulation

Ampère's law over the disk of radius r at height z gives `psi = r H_phi = I_enc / (2 pi)`,
the current that crosses the disk divided by `2 pi`. `psi` is a stream function of
`r J`: `J_z = (1/r) d psi/dr`, `J_r = -(1/r) d psi/dz`.

- **Current-free regions.** `J = 0` gives `grad psi = 0`, so `psi` is one constant per
  region: `I / (2 pi)` in a region inside the loop (`enclosed_regions`), 0 outside it
  and on the axis. `H_phi = psi / r` does not depend on the permeability (`B_phi` has
  no divergence, and `H_phi` is tangential to every material interface). No equation is
  solved there: the energy `pi mu psi^2 int dr dz / r` is integrated exactly. On a
  straight-sided triangle the divergence theorem with `F = (ln r, 0)` turns `int 1/r`
  into closed-form edge integrals of `ln r`, so straight boundaries leave no mesh error.
- **Conductors at direct current.** `curl(J / sigma) = 0` decides how the current
  spreads. In `psi` it reads `div((1/(sigma r)) grad psi) = 0`, but P1 `psi` puts
  `|grad psi|^2 / r` on triangles that touch the axis, and that integral diverges.
  The solver therefore takes `h = H_phi` itself as the P1 unknown, with the weak form
  `int (1/sigma) curl(h e_phi) . curl(v e_phi) 2 pi r dr dz = 0`,
  `curl(h e_phi) = (-dh/dz, dh/dr + h/r)`, integrated with the 12-point degree-6
  rule. The held values are `h = 0` on the axis and `h = psi_k / r` on conductor nodes
  that touch current-free region k. A conductor edge on the mesh's outer boundary away
  from the axis is a terminal face: the natural condition is zero tangential `E`, so
  the current crosses it normally. A closed loop is driven by an infinitesimal gap.
- **Perfect conductors** (`limit="perfect_conductor"`): no field inside conductors,
  only the current-free regions store energy.

`L = 2 W / I^2`, `W = 1/2 int mu H_phi^2 dV`. At direct current the dissipated power
is reported twice: `joule_power` is the quadratic form `int |J|^2 / sigma dV`, and
`electric_power` is the power that enters through the held nodes (the reactions times
the held values, the discrete Poynting flux). They agree to solver precision;
`resistance = joule_power / I^2`.

Solving for the potential `V` with the axisymmetric electrostatic solver (with sigma
in place of the permittivity) was considered and not used: around a closed loop `V`
is multivalued and the loop would have to be cut into terminals.

## Contract

- `mesh`: a conforming P1 triangle mesh of the (r, z) half plane in metres with
  `mesh.regions` and `mesh.region_names`; `r >= 0`; nodes with `r = 0` are on the axis.
- `current`: I in A, finite and nonzero. The inductance does not depend on it.
- `conductors`: region names that carry current; every other region is current-free.
- `enclosed_regions`: the current-free regions inside the loop. They may not touch the
  axis, share an edge with a not-enclosed current-free region (that would be a current
  sheet in a non-conductor) or meet one at a node (a point gap, infinite field energy).
- `electrical_conductivity`: sigma in S/m > 0, a scalar or `{conductor region: sigma}`
  naming exactly the conductors. Required at direct current, `None` for perfect conductors.
- `relative_permeability`: mu_r > 0, a scalar or an exact region-name table (conductors
  included); linear and real.
- `limit`: `"direct_current"` (default) or `"perfect_conductor"`.
- Every edge-connected conductor component must touch the axis or a current-free
  region; a conductor whose whole boundary is terminal faces is refused.

The result, `AxisymmetricInductanceResult`, holds `magnetic_field` (N,) `H_phi` in A/m
at the nodes (in the perfect-conductor limit 0 inside conductors and the current-free
value on their surfaces), `relative_permeability` (M,), `magnetic_energy` J, `inductance`
H, `current` A, `resistance` Ohm (0 for perfect conductors), `joule_power` and
`electric_power` W, and `limit`. Arrays are read-only; `.units` maps fields to SI units.
A `str` for a quantity raises `TypeError`.

## Limits

- No frequency dependence: no skin effect, no eddy currents; direct current and the
  perfect-conductor limit only, one limit for all conductors.
- No plate-pair resonance and no displacement current: the result is a lumped static
  inductance.
- The return must be axisymmetric: a ring of discrete ground vias is not modelled.
- Linear real `mu_r`, NumPy, P1 only; one loop current.

## Validation

The cases and gates were registered before any result was computed. References are
closed forms derived from Ampère's law in `tests/galerkin/test_axisymmetric_inductance.py`.
Levels halve every cell; material interfaces are mesh lines.

| Case | Definition | Reference | Gate | Measured |
|---|---|---|---|---|
| HP | solid wire `r < a = 1 mm` (sigma 5.8e7, mu_r 1 or 50) inside a current-free gap to `b = 3 mm`, length 2 mm, terminal ends | `L = mu0 h/(2 pi)(mu_w/4 + ln(b/a))`, `R = h/(sigma pi a^2)`; `H_phi` linear, so P1 is exact | L, R, nodal H ≤ 1e-10 at 4 levels | ≤ 2.5e-15 |
| H1 | perfect-conductor coax `a = 1`, `b = 3 mm`, `h = 2 mm`: uniform, radial mu_r split (1, 100) at 2 mm, axial split at 1 mm, slanted outer wall `b(z)` 3 → 2.5 mm | `mu0/(2 pi) int ln(b(z)/a) dz` with the per-layer `mu` | ≤ 1e-10 at 4 levels | ≤ 3.6e-15 |
| H2 (i) | DC coax, outer conductor `b..c = 3..3.5 mm`, sigma 5.8e7 / 3.5e7, air to 5 mm, all mu_r 1 | `L = mu0 h/(2 pi)[mu_i/4 + mu_d ln(b/a) + mu_o(c^4 ln(c/b)/(c^2-b^2)^2 - (3c^2-b^2)/(4(c^2-b^2)))]`, `R` of both conductors | finest ≤ 2e-3, order ≥ 1.8, Richardson ≤ 2e-4 | L 7.1e-6, R 3.6e-6, orders 2.00, 2.00, Richardson 5.6e-9 |
| H2 (ii) | as (i), inner mu_r 50, outer conductor mu_r 20 | same | same | L 1.4e-5, R 3.6e-6, orders 2.00, 2.00, Richardson 1.1e-8 |
| H3 | via loop: plated barrel `r` 0.100–0.125 mm, `z` 0–1 mm; plates 35 µm thick to `r = 1.1 mm`; return cylinder 1.0–1.1 mm; gap enclosed; air box `r ≤ 1.5`, `z` −0.4–1.4 mm | perfect: `mu0 (1 mm)/(2 pi) ln(1.0/0.125)`; DC: bounds by the maximum principle `0 ≤ psi ≤ I/(2 pi)` | perfect ≤ 1e-10; `L_PEC < L_DC < L_PEC(gap + conductors)`, both on the same mesh (the upper one summed from the exact `int 1/r`, equal to `mu0/(2 pi)(1 mm + 2t) ln(1.1/0.1)`); last change ≤ 2e-3 | perfect ≤ 3.1e-15; bounds hold; last change 1.2e-5 |

The power identity `joule_power = electric_power` holds to ≤ 1e-10 (measured ≤ 8e-15)
in every direct-current case. H2 levels have 189 to 10,465 nodes and take under 0.1 s.
H3 at direct current, levels 0–3 (17,787 to 1,123,409 nodes):

| Level | L_DC (H) | R (Ohm) |
|---|---|---|
| 0 | 4.45354e-10 | 1.36537e-3 |
| 1 | 4.45389e-10 | 1.36115e-3 |
| 2 | 4.45386e-10 | 1.35961e-3 |
| 3 | 4.45381e-10 | 1.35903e-3 |

`L_PEC = 4.15888e-10` H; the DC value is 7.1 % higher, the field inside the 25 µm
barrel and 35 µm plates. The convergence of H3 is not monotone and slower than second
order (the conductor has re-entrant corners where the current crowds); its order was
registered as reported only. Level 3 takes about 2.4 s.

Refusals are tested: text quantities, a zero, infinite, complex or boolean current,
nonpositive or complex conductivity and permeability, a conductivity table that does
not name exactly the conductors, a missing conductivity at direct current or a given
one for perfect conductors, unknown limits, unknown or repeated regions, a region both
conductor and enclosed, an enclosed region on the axis, a current sheet between
current-free regions, a point gap, a conductor with only terminal faces, and `r < 0`.
