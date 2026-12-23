# refsol.moisture — closed-form Fickian moisture in layers

**English** | [한국어](../../locales/ko/pages/packages/galerkin-refsol/moisture.md)

[galerkin-refsol overview](overview.md)

Exact relative humidity w = C / C_sat through one and two layers, for grading moisture solvers. No engine imports.

| function | result |
|---|---|
| `two_layer_uptake(points, thickness, diffusion_coefficient, saturated_moisture_concentration, time)` | w of two layers, dry at t = 0, with w = 1 on both faces after: the eigenfunction series of the composite sheet |
| `two_layer_steady(points, ..., relative_humidity=(w0, w1))` | (w, mass flux) between two face values |
| `one_sided_uptake(points, thickness, diffusion_coefficient, time, strain)` | (w, curvature of the free plate) of a layer exposed at x = 0 and sealed at the other face |

`two_layer_uptake` refuses layers whose diffusion times L/√D are commensurate (such as 4 : 1): a mode then vanishes
from the usual form of the series, and the sum would be wrong (by 0.05 in one case).

**Checks** (`tests/refsol/test_moisture_reference.py`): the two-layer series against a separate finite-volume
solve, exact in time, to 3e-6; flux continuity; the curvature against quadrature.
