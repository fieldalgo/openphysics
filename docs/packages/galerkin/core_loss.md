# Core loss of a magnetic field solve

**English** | [한국어](../../locales/ko/pages/packages/galerkin/core_loss.md)

`galerkin.core_loss` computes the magnetic loss of a core from a flux density that is already known: the
result of a 2D or axisymmetric solve ([eddy currents](eddy_current.md),
[axisymmetric eddy currents](eddy_current_axisymmetric.md), [transient eddy currents](transient_eddy_current.md),
[rotating machine](rotating_machine.md)). It is post-processing in SI units with NumPy; it changes no solver and no field.
As a document: the `core_loss` block of [`em.eddy_current2d`](../simcase/em_eddy_current2d.md#core-loss) and
[`em.transient_eddy2d`](../simcase/em_transient_eddy2d.md#core-loss).

```python
import numpy as np
from galerkin import Mesh, rectangle_mesh
from galerkin.core_loss import SteinmetzLoss, core_loss_total, sinusoidal_core_loss
from galerkin.eddy_current import solve_eddy_current

base = rectangle_mesh(0.06, 0.06, 30, 30)                  # a copper bar in a steel ring in air, metres
radius = np.max(np.abs(base.nodes[base.triangles].mean(axis=1) - 0.03), axis=1)
regions = np.select([radius < 0.006, (radius > 0.012) & (radius < 0.018)], [0, 1], default=2)
mesh = Mesh(base.nodes, base.triangles, base.boundary, base.boundary_edges, regions, ["bar", "core", "air"])

steel = SteinmetzLoss(reference_core_loss_density=1.0e4, reference_frequency=50.0,       # invented numbers
                      reference_magnetic_flux_density=1.0, frequency_exponent=1.4, flux_density_exponent=2.0)
field = solve_eddy_current(mesh, frequency=400.0,                                         # sigma = 0 in the core
                           electrical_conductivity={"bar": 5.8e7, "core": 0.0, "air": 0.0},
                           relative_permeability={"bar": 1.0, "core": 1000.0, "air": 1.0},
                           conductors={"bar": "bar"}, current={"bar": 50.0},
                           prescribed_magnetic_vector_potential={t: 0.0 for t in ("left", "right", "bottom", "top")})
loss = sinusoidal_core_loss(magnetic_flux_density=field.magnetic_flux_density, frequency=400.0,
                            loss={"core": steel}, mesh=mesh)
core_loss_total(mesh, core_loss_density=loss.core_loss_density)                           # W/m
```

## Which function for which field

| Field | Function | Steinmetz coefficients are used in |
|---|---|---|
| sinusoidal, peak phasors `(M, 2)` | `sinusoidal_core_loss` | the Steinmetz equation |
| any other periodic waveform, `(S+1, M, 2)` | `waveform_core_loss` | the improved generalized Steinmetz equation (iGSE) |

The Steinmetz equation holds for sinusoidal flux only. The iGSE uses the same coefficients, gives the same loss for a sine and
extends it to other waveforms. Both hold only in the range of frequency and flux density in which the coefficients were fitted; nothing
checks that range.

## Loss laws

**`SteinmetzLoss`** is a total: `P = P_ref (f/f_ref)^alpha (B/B_ref)^beta` with `B` the peak of a sine and `1 <= alpha <= beta`.

**`BertottiLoss`** separates three parts, for a sine

```text
hysteresis   P_h (f/f_ref) (B/B_ref)^beta
classical    pi^2 sigma d^2 f^2 B^2 / 6
excess       P_e (f/f_ref)^1.5 (B/B_ref)^1.5
```

with the lamination's `electrical_conductivity` `sigma` and `thickness` `d`. For a waveform the classical part is
`(sigma d^2 / 12) mean |dB/dt|^2`, the excess part proportional to `mean |dB/dt|^1.5`, and the hysteresis part the iGSE with `alpha = 1`,
which depends only on the reversals.

**Coefficients and units.** The usual `k` of `P = k f^alpha B^beta` has the unit `W/m^3 Hz^-alpha T^-beta`, which changes with the exponents. The laws
therefore take the loss in W/m³ at one reference point:

| Given | Use |
|---|---|
| `k` in SI (Hz, T, W/m³) | `reference_core_loss_density = k f_ref^alpha B_ref^beta` at any `f_ref`, `B_ref` |
| `k` for kHz, T and mW/cm³ | the value of the formula at `f_ref` and `B_ref` in those units, times 1000 (1 mW/cm³ = 1000 W/m³) |
| W/kg | times the mass density in kg/m³ |

The package ships no coefficients. Take them from your own measurement or a data sheet whose terms allow it.

## Functions

| Argument | Meaning |
|---|---|
| `magnetic_flux_density` | `(M, 2)` peak phasors, real or complex (either time convention), or `(S+1, M, 2)` real values at `time`, in T |
| `frequency` | Hz, `>= 0` |
| `time` | `(S+1,)` strictly increasing, at least 3 instants, exactly one period with both ends; B is linear in between |
| `loss` | one law for every element, or `{region name: law}`; elements of regions not named get 0 |
| `mesh` | the mesh of the elements; needed for a region table |

Both return a frozen `CoreLossResult`: `core_loss_density` (M,) W/m³, a time average; `hysteresis_loss_density`, `classical_loss_density` and
`excess_loss_density`, None unless every law is a `BertottiLoss`; and `periodicity_gap` (M,), None for a sinusoidal field.

`core_loss_total(mesh, core_loss_density=..., regions=None, axisymmetric=False)` integrates a density: W/m for a planar mesh, W over the full
revolution for an `(r, z)` mesh. Where laminations fill only part of the volume, multiply by the stacking factor, and mind that the
steel then carries a higher `B` than the smeared field.

## Method

**iGSE.** Along one axis `P = (1/T) int k_i |dB/dt|^alpha (Delta B)^(beta - alpha) dt` with
`k_i = k / ((2 pi)^(alpha - 1) int_0^{2 pi} |cos x|^alpha 2^(beta - alpha) dx)` (read in Mühlethaler, Biela, Kolar and Ecklebe,
IEEE Trans. Power Electron. 27 (2012) 964, Eqs. 1–3). The path starts at its largest value. When it leaves a branch, turns and comes back to the
value it left, that closed minor loop is cut out and charged with its own `Delta B` and its own time; loops may be nested. Where the largest value is reached again, the path is divided and each excursion is closed by
itself, so the loss does not depend on the instant the period starts at. The idea of splitting
minor loops is attributed there to Venkatachalam et al. (2002), which was not read; the rule is this module's own statement of it. Bertotti's
book was not read either: the excess term is the commonly quoted form, and its coefficient is defined only by the reference point.

**Two components.** A sinusoidal field traces an ellipse with semi-axes `a >= b`; the hysteresis and Steinmetz losses are `P(a) + P(b)`. A waveform is
split along the principal axes of its time covariance, and the two losses are added. The result does not depend on the orientation of the
coordinate axes. The classical and excess parts use the magnitude of `dB/dt`.

**One period.** `B(T) - B(0)` is removed as a linear drift and reported per element as `periodicity_gap`, relative to the range. Above 1e-2 the call is
refused, unless the element's range is below 1e-6 of the largest. At 1e-2 a decaying start offset changes the loss by 7e-4, and a linear drift not at all.

## Limits

- **No feedback.** The loss does not change the field, the coil's resistance or current, or the energy balance of the solve. The impedance and the power
  balance of the solvers do not contain it. This is acceptable while the core loss is small against the apparent power.
- **A small `periodicity_gap` does not prove a settled solution.** An amplitude that still grows by about 5 % per period can give a gap of 1e-2 and a loss 7 % off,
  and a period that starts at a zero crossing can give no gap at all. The first period after a circuit is switched on usually has a gap of 6e-2 or more and is refused; its
  loss would be 3 % to 29 % low. Compare the loss of two successive periods.
- **Minor loops: an uncertainty of the method.** How a minor loop is cut out is a convention, and it shows in irregular waveforms: played backwards, the same random waveform (40 steps, exponents 1.45 and
  2.6) gives a loss that differs by 1.7 % in the median and 8.6 % at most in one sample of 100 waveforms, although nothing physical in the law prefers a direction. That maximum is not a bound: an independent sample of 100 other waveforms
  gave 2.3 % and 13.1 %, and other waveforms can differ more. Read the loss of a waveform with many minor loops with that
  uncertainty, on top of that of the coefficients. Without minor loops, and in the Bertotti hysteresis part, there is none.
- **Nearly equal peaks: a jump.** Values within 1e-6 of the range count as equal, and a peak reached twice divides the period there. Peaks that symmetry makes equal therefore stay equal through the rounding of a solve (up to 1.6e-10 of the range in a linear transient solve); treating levels as equal
  changes the loss by about 1e-6. When two peaks differ by more than that, the lower one belongs to a minor loop or not depending on which comes
  first, so the loss can jump as they cross: by up to 0.13 %, 2.4 % and 4.3 % for the two peaks of
  `sin wt + h sin 3wt` with `h` = 0.15, 0.3 and 0.5, and by 8.7 % for the path 1, 0, 1, −1, 1 T with steps of 1, 1, 8 and 10 ms. The same holds for any two levels inside a loop. On 300 waveforms with many equal levels, a noise of 1e-5 to 1e-4 T on levels up to 2 T
  changed the loss by up to 5 % with even steps and up to 48 % with steps from 1e-9 to 1 s; a noise of 1e-7 T changed it by at most 1.4e-7.
- **Rotating fields: a convention.** A circular field loses twice the linear loss. Real rotational hysteresis loss falls near saturation.
- **No principal axis, no unique split.** When the covariance is the same in every direction the two-axis sum depends on an arbitrary axis. Over all axis
  angles the loss changes by 0 for a circle, −2.2 % to +1.2 % for a circle with 10 % seventh harmonic, −4.3 % to +2.1 % with 20 % counter-rotating fifth harmonic
  and −39 % to +22 % for a square path.
- **Do not count eddy currents twice.** The classical part is for laminations the mesh does not resolve. Where the field solve has `sigma > 0`, its Joule loss already
  holds them: use no `BertottiLoss` there.
- **The classical part assumes `delta >> d`.** The exact factor is `3 (sinh x - sin x) / (x (cosh x - cos x))` with `x = d/delta`: −1.3e-5 at 0.3, −1.6e-3 at 1, −11 % at 3. The code does
  not apply it, and nothing here warns: a `BertottiLoss` does not know the permeability. The documents do ([core loss](../simcase/em_eddy_current2d.md#core-loss)).
- DC bias has no effect and an interval of constant flux no loss, though both are measured in ferrites (relaxation, same paper). No temperature dependence, no hysteresis
  model, no fitting. 2D and axisymmetric fields only.
- Cost: elements whose waveform has no minor loop are computed together (0.05 s for 2,000 elements and 200 steps, both axes); each one with minor loops takes a Python loop (0.4 s for 2,000 such elements).

## Refusals

`ValueError` (`TypeError` for text and JAX/PyTorch values): `alpha < 1`, `beta < alpha` (`beta < 1` for `BertottiLoss`); a reference frequency or flux density, conductivity or
thickness that is not positive; a negative loss; a non-increasing time grid or fewer than 3 instants; a waveform that does not close; wrong shapes, nonfinite
or boolean values; an unknown region, a table without a mesh, a mesh of another size.

## Validation

Criteria C1–C18 were registered on 2026-12-22 before the module existed, most of them after a prototype had been measured, so they are not blind; the invariances of C5, and C6, C9, C10
and C14 had not been measured. Tests: `tests/galerkin/test_core_loss.py`. Exponents 1.45 and 2.6 unless stated; all coefficients are invented.

| Check | Criterion | Measured |
|---|---|---|
| C1 Steinmetz law; rotated linear phasors | `<= 1e-13`; `<= 1e-12` | 0; 0 |
| C2 iGSE of triangles, duty 0.5 and 0.2, against the closed form with `k_i` by quadrature | `<= 1e-12` | `4.4e-16` |
| C3 iGSE of a sine with 400 samples against Steinmetz; gain from 100 samples | `<= 1e-4`; `>= 8` | `1.6e-5`; 22 |
| C4 one minor loop against a hand calculation (not splitting it: `1.1e-1` off) | `<= 1e-12` | `4.4e-16` |
| C5 100 random waveforms: path and time kept, starting sample, offset | `<= 1e-11` | `1.8e-15` |
| C5 200 waveforms with many equal extrema: every starting sample, sign, axes rotated by 30° | `<= 1e-11` | `1.3e-15` |
| C6 classical part against the solved lamination of [the applied-field cases](eddy_current.md#applied-field), `delta/d = 10` | `<= 1e-4` | `1.6e-7` |
| C7 excess part: ellipses by quadrature; a sampled sine | `<= 1e-12`; `<= 1e-4` | pass; `1.5e-5` |
| C8 hysteresis part of three waveforms with the same reversals | `<= 1e-12` | `1.1e-16` |
| C9 axes rotated by 30°, two-harmonic waveform and ellipse | `<= 1e-11` | `<= 2.2e-16` |
| C10 circular field, 400 samples, against twice the linear loss | `<= 1e-3` | `1.4e-5` |
| C11 ring core around a wire, time-harmonic solve, four levels; order | `<= 1e-3`; `>= 1.8` | `1.5e-4`; 2.00 |
| C12 the same ring, transient solve with a triangular current, level 1; ratio | `<= 5e-3`; `>= 3` | `2.4e-3`; 4.0 |
| C13 totals of a uniform density, planar and axisymmetric | `<= 1e-13` | pass |
| C14 PyOpenMagnetics 1.8.0, run outside this repository: iGSE of triangles (duty 0.5, 0.2) over the loss of a sine, three coefficient sets read from the tool | `<= 1e-2` | `1.9e-5`, `2.0e-3` |
| C15 six injected errors, each caught at ten times its bound or more | all | all |
| C18 a linear drift removed; a switched-on first period refused | `<= 1e-12`; refused | `2.2e-16`; refused |

The starting sample was first tested without equal extrema. An independent review found that a largest value reached twice made the loss depend on the start (8.7 % in its example); the division above corrects it. The width of
"equal" was then set from measurements: with 1e-12, elements of a ring core that carry the same waveform differed by up to 2.2 % after a transient solve; with 1e-6 they agree to 1e-10. No measured value in this table changed.

C5 under time reversal: registered, not met. Reversing a random waveform changes its loss by up to 8.6e-2 > 1e-11 in this sample (median 1.7e-2), because a minor loop closes on the return to the value it left, so
another piece of the reversed path closes it. The expectation was wrong and the rule was kept. Waveforms without minor loops and the Bertotti hysteresis part do not depend on the direction.
