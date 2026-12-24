# Fatigue life from a load history

[한국어](../../locales/ko/pages/packages/galerkin/fatigue.md)

`galerkin.fatigue` turns a stress or plastic-strain history into a fatigue damage. It counts cycles
with the rainflow method, takes each cycle's life from an S–N or strain–life law, and adds the
damages with Miner's rule. It is post-processing: it reads histories you already have, for example the
element stresses of a [3D thermal-stress history](thermoelasticity3d.md), and solves nothing.

```python
import numpy as np
from galerkin.mesh3d import box_mesh
from galerkin.transient_thermoelasticity3d import solve_thermoelasticity_history_3d
from galerkin.fatigue import basquin_damage, equivalent_stress

mesh = box_mesh(2.0, 1.0, 1.0, 4, 2, 2)
fixed = {}
for tag, axis in (("x0", 0), ("x1", 0), ("y0", 1), ("z0", 2)):   # a bar held between two walls
    fixed.update({(int(node), axis): 0.0 for node in mesh.boundary[tag]})
time = np.arange(33.0)                                            # two thermal cycles, 16 samples each
temperature = 300.0 + 80.0 * np.sin(2 * np.pi * time / 16)
history = solve_thermoelasticity_history_3d(
    mesh, time=time, temperature=np.repeat(temperature[:, None], mesh.num_nodes, axis=1),
    stress_free_temperature=300.0, linear_expansion_coefficient=12e-6, youngs_modulus=200e9,
    poisson_ratio=0.3, prescribed_displacement=fixed)

stress = np.stack([step.stress for step in history.steps])       # (S, elements, 3, 3), Pa
signed = equivalent_stress(stress=stress, measure="signed_von_mises")   # (S, elements), Pa
damage = basquin_damage(stress=signed, fatigue_strength_coefficient=900e6, fatigue_strength_exponent=-0.09,
                        mean_stress_correction="goodman", ultimate_tensile_strength=600e6, periodic=True)
print(damage.miner_sum.max(), damage.repeats_to_failure.min())   # worst element: D per period, periods to failure
```

All inputs are SI numbers. The fatigue constants above are for illustration only. Use measured values
for your material.

## Functions

| Function | Input | Returns |
|---|---|---|
| `rainflow_count(values, *, periodic=False)` | a 1D series in any unit | `RainflowCycles` |
| `basquin_damage(*, stress, fatigue_strength_coefficient, fatigue_strength_exponent, mean_stress_correction=None, ultimate_tensile_strength=None, periodic=False)` | a stress history (S,) or (S, P), Pa | `FatigueDamage` |
| `coffin_manson_damage(*, plastic_strain, fatigue_ductility_coefficient, fatigue_ductility_exponent, periodic=False)` | a plastic strain history (S,) or (S, P) | `FatigueDamage` |
| `equivalent_stress(*, stress, measure)` | stress tensors (..., 3, 3), Pa | signed scalars (...), Pa |
| `reference_stress(*, stress, measure)` | a stress history (S, ..., 3, 3), Pa | signed scalars (S, ...), Pa |

`RainflowCycles` holds one entry per counted range, in counting order:

- `range`, |a − b|, and `mean`, (a + b)/2, in the unit of the series;
- `count`, 1.0 for a full cycle and 0.5 for a half cycle;
- `start_index` and `end_index`, the indices in the given series of the two reversals a and b;
- `periodic`.

`FatigueDamage` holds `miner_sum` (D), `repeats_to_failure` (1/D, inf when D = 0), `cycles` and
`cycle_damage` (the damage of each counted cycle). For a (S,) history these are a float, a float, one
`RainflowCycles` and one array. For a (S, P) history each column is a separate history and the fields
are (P,) arrays and tuples of P entries.

## Cycle counting

`rainflow_count` uses the 3-point rainflow method of ASTM E1049-85, *Standard Practices for Cycle
Counting in Fatigue Analysis* (section 5.4.4). The 4-point method is not implemented.

1. The series is reduced to its reversals. A run of equal values keeps its first point. A point inside
   a monotone run is dropped.
2. Let X be the newest range and Y the one before it. When |X| ≥ |Y|:
   - if Y contains the starting point, Y is a half cycle, its first point is dropped and the start
     moves to its second point;
   - otherwise Y is a full cycle and both of its points are dropped.
3. At the end, every range left is a half cycle.

With `periodic=True` the series is one period of a history that repeats. It is rotated to start at its
value of largest magnitude, and that value is appended at the end. The same comparisons then count every
range as a full cycle. One period with R reversals gives R/2 cycles. Use it for a load block that
repeats, such as a daily thermal cycle; `miner_sum` is then the damage per period.

With `periodic=False` the history is counted once, and R reversals give (R − 1)/2 cycles. The ends of
the history then add half cycles, so a block counted this way does not give exactly the damage per
period of a repeating block.

No hysteresis gate is applied and ranges are not binned. Filter small ranges out of the series yourself
if they come from noise.

## Damage

A cycle of range r and mean S_m has amplitude S_a = r/2. A cycle counted n times (1 or 1/2) adds
n / N_f to Miner's sum D.

- **Basquin (S–N):** S_a = σ_f′ (2 N_f)^b, with `fatigue_strength_coefficient` σ_f′ > 0 and
  `fatigue_strength_exponent` b < 0. Then N_f = ½ (S_a / σ_f′)^(1/b).
- **Coffin–Manson (low-cycle, for solder joints):** Δε_p / 2 = ε_f′ (2 N_f)^c, with
  `fatigue_ductility_coefficient` ε_f′ > 0 and `fatigue_ductility_exponent` c < 0. The rainflow range
  of the plastic strain history is Δε_p. Only this plastic part of the strain–life law is used.

`mean_stress_correction` replaces S_a in the Basquin law with a fully reversed amplitude S_ar:

| Correction | S_ar | Where it applies |
|---|---|---|
| `None` | S_a | always |
| `"goodman"` | S_a / (1 − S_m/S_u) | S_m ≥ 0. S_m < 0 uses S_a (no credit for compression). S_m ≥ S_u gives infinite damage. |
| `"gerber"` | S_a / (1 − (S_m/S_u)²) | as Goodman |
| `"swt"` (Smith–Watson–Topper) | √(S_max S_a), S_max = S_m + S_a | S_max > 0. A cycle with S_max ≤ 0 does no damage. |

Goodman and Gerber need `ultimate_tensile_strength` S_u > 0. Passing it with `None` or `"swt"` is
refused.

## Equivalent stress

A rainflow count needs one signed number per time. `equivalent_stress` reduces each stress tensor
(the symmetric part) to one value:

- `"signed_von_mises"` is the von Mises stress with the sign of the trace (a zero trace counts as
  positive). It keeps tension and compression apart, so a mean stress correction sees the sign.
- `"maximum_principal"` is the algebraically largest principal stress.

Neither follows every change: `"maximum_principal"` reads compression as 0, `"signed_von_mises"` reads both senses of a pure
shear as positive, and a constant stress across the one that swings hides a part of either. `reference_stress(stress=..., measure=...)`
takes a whole history (S, …, 3, 3) and finds, for each point, the two states that lie farthest apart. Along their change D it gives the
normal stress on the plane of D's largest principal value, or the part of the deviator along D's in von Mises stress. For a
stress that swings along one direction, with any constant stress added, the range is then the true one. Of 4,000 random
histories none was missed whose true range was over 5 % larger than the measure's; for stresses out of step the pair found can fall
short of the farthest one. Compare the two damages.

This is a scalar reduction, not a multiaxial fatigue criterion. When the principal directions rotate
during the history, both reductions can miss damage that a critical-plane method would find.

## Validation

`tests/galerkin/test_fatigue.py` checks the criteria below. They were fixed before the code was
written. Measurements are on Linux, Python 3.12.3, NumPy 2.5.4, SciPy 1.18.1, with one OpenBLAS thread
under the Haswell and SkylakeX kernels. The verdicts are the same on both kernels.

**Published example.** ASTM E1049-85 (reapproved 2017) counts the history −2, 1, −3, 5, −1, 3, −4, 4, −2
(load units) as: range 3, 0.5 cycles; range 4, 1.5; range 6, 0.5; range 8, 1.0; range 9, 0.5. These
numbers were read from a reproduction of the standard's Fig. 6 in public course notes, not from the
standard itself. `rainflow_count` gives exactly these counts. It also gives the same ranges, each as a
half or full cycle and bounded by the same reversals as the standard's worked steps. Each mean is
exactly (a + b)/2.

**Counting.** Checked on the example and on 200 seeded random histories of 2 to 300 points:

- Half-cycle totals are (R − 1)/2, or R/2 full cycles with `periodic=True`.
- With `periodic=True`, every random history matches a separate brute-force rainflow definition
  written in the test, exactly. That definition is the toplevel-up-crossing form attributed to Rychlik
  (1987). For each local maximum it takes, as the cycle's minimum, the larger of the lowest values
  reached on either side before the series rises above that maximum.

**Invariance.** Inserting points inside monotone runs and repeating points changes no range, mean or
count. A repeating history gives the same cycles from every starting point. Scaling by 2 or −0.5 maps
ranges and means within 1e-14 (relative) and keeps the counts.

Registered, not met: the 1e-14 relative criterion for a shifted map a·x + c. Rounding the mapped input
gives a range error of up to 9.9e-13 (relative) on a nearly cancelling range at a = 3.7, c = −40. The
counted reversal pairs and counts stay identical. Every range and mean stays within 2.1e-16 ×
(|a| max|x| + |c|), and a post hoc test bounds this at 1e-15.

**Damage against closed forms** (gate 1e-12, relative):

| Case | Closed form | Largest error |
|---|---|---|
| Constant amplitude, 1, 7 and 50 periods, repeating | n / N_f(S_a) | 2.2e-16 |
| The same counted once, starting and ending at zero | (n − ½)/N_f(S_a) + 1/N_f(S_a/2) | 2.2e-16 |
| Two blocks, n₁ cycles at S_a1 then n₂ at S_a2, up to (10, 1000) | n₁/N_f(S_a1) + n₂/N_f(S_a2) | 7.1e-16 |
| Means −0.3, 0, 0.2, 0.5 S_u, each correction | n / N_f(S_ar) | 1.6e-16 |
| Coffin–Manson, repeating | n · 2 (ε_a/ε_f′)^(−1/c) | 0 |

S_m ≥ S_u gives infinite damage with Goodman and Gerber. SWT with S_max ≤ 0 gives zero. A (S, P)
history equals P separate calls bit for bit.

**Applied to a solver result.** The example above, held only along x between rigid walls, has
σ_xx = −E α (T − T₀) and no other stress, exactly. With 96 elements over two thermal cycles:

- both equivalent stresses agree with the closed form to 1.8e-15 of E α ΔT (gate 1e-9);
- Miner's sum of every element agrees with (2 − ½)/N_f(E α ΔT) + 1/N_f(E α ΔT/2) to 1.5e-14
  (relative; gate 1e-9).

**Error injection.** Each of 11 deliberate mistakes makes the test file fail, with 2 to 32 failing
tests:

- the half-cycle rule removed;
- X > Y in place of X ≥ Y;
- the final residue dropped;
- the mean taken as half the range;
- Goodman written with a square;
- N_f in place of 2 N_f;
- monotone-run points kept;
- the periodic rotation started at the first point;
- the sign of the trace flipped;
- SWT without the mean;
- Coffin–Manson on the range instead of the amplitude.

## Limits

- No endurance limit or S–N knee: every cycle does damage. No surface, size or reliability factors.
- No hysteresis gate, range binning or rainflow matrix, and no 4-point method.
- No multiaxial or critical-plane criterion. Spectral fatigue from a [random vibration](random_vibration3d.md)
  PSD is not provided.
- Strain–life: only the plastic Coffin–Manson term. There is no elastic term, notch (Neuber)
  correction, temperature or frequency dependence, or Engelmaier/Darveaux solder model.
- No crack growth here: see [crack_growth](crack_growth.md).
- The fatigue constants are inputs. physmat carries no fatigue material data.
- Counting is a Python loop per history. A (S, P) history with many points takes time in proportion to
  S × P.
- Not available from Studio. In simcase documents, `basquin_damage` is
  [`results.fatigue`](../simcase/fatigue_life.md); `coffin_manson_damage` is Python only.
- Verified on Linux only.
