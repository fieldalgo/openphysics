# Fatigue crack growth life by the Paris law

[한국어](../../locales/ko/pages/packages/galerkin/crack_growth.md)

`galerkin.crack_growth.crack_growth_life` takes a table of stress intensity factors at several crack lengths and a load history, and returns how many passes of the history grow the crack from the first to the last length. It is post-processing: it solves nothing and changes no mesh. The table can come from a handbook, or from one solve per crack length with [`fracture3d`](fracture3d.md) or [`fracture`](fracture2d.md).

```python
from galerkin.crack_growth import crack_growth_life

life = crack_growth_life(
    crack_length=[1e-3, 2e-3, 4e-3, 8e-3],                        # m
    stress_intensity_factor=[6.3e6, 9.1e6, 13.6e6, 21.8e6],       # Pa m^(1/2), at a load factor of 1
    load_factor=[0.1, 1.0, 0.4, 0.8],                             # one pass of the history
    reference_growth_rate=6.9e-12, reference_stress_intensity_range=1e6, paris_exponent=3.0,
    threshold_stress_intensity_range=2e6, fracture_toughness=60e6)
life.status, life.repeats_to_end                                  # "final_length", passes of the history
life.crack_length_after(load_repeats=1e4)                         # m
```

The material constants above are for illustration only. Use measured values for your material.

## The law and its units

    da/dN = v (ΔK / ΔK_ref)^m

- `reference_growth_rate` v is the growth in **m per cycle** at `reference_stress_intensity_range` ΔK_ref (Pa·m^(1/2)). This avoids a coefficient whose unit depends on m.
- **From a published coefficient C** with da/dN = C ΔK^m: v = C ΔK_ref^m, with ΔK_ref in the unit that C uses. For C in m/cycle and MPa·m^(1/2), v = C and ΔK_ref = 1e6. For C in mm/cycle and MPa·m^(1/2), v = 1e-3 C and ΔK_ref = 1e6.
- `load_factor` multiplies the load at which the K table was computed.
- **Every K is in Pa·m^(1/2).** Papers mostly use MPa·m^(1/2): 6.3 there is 6.3e6 here.

### When a value looks like another unit

A K table entered in MPa·m^(1/2) would stay below the threshold and end as `"arrested"` with an endless life. So a `CrackGrowthScaleWarning` names the values and asks for the unit when one of these holds. The result is not changed.

- The largest ΔK and `threshold_stress_intensity_range`, or the largest K and `fracture_toughness`, differ by more than a factor of 1000.
- The largest ΔK is below 1/1000 of `reference_stress_intensity_range`. The other side is not judged, because ΔK_ref = 1 is right for a C published for Pa·m^(1/2).
- One cycle grows the crack by less than 1e-16 of its length at every table length, or by more than a tenth of its length at any table length where it has not broken yet. The warning then asks for the units of `crack_length` and `reference_growth_rate` too.

K here is the table times the load, so a table per 1 Pa with `load_factor` in Pa is judged correctly. The bounds were chosen for plausibility and are not from a publication. **No warning does not prove that the units are right**: a factor of 1000 or less is not noticed, and neither is a slip common to all the values, which leaves the result right as long as v fits. A real load that is a thousand times too small to grow the crack also warns.

**Lengths or `reference_growth_rate` in mm are hardly ever noticed, and make the life 1000 times wrong**: 1000 times too long with `crack_length` in mm, 1000 times too short with the rate in mm per cycle. Check these two yourself.

To go without a threshold or a toughness, leave the argument out. A very small threshold or a very large toughness in its place gives the warning.

## Cycles

The cycles of one pass are counted by [`rainflow_count`](fatigue.md#cycle-counting). `periodic=True` (the default) is for a history that repeats, and `periodic=False` counts it once, with half cycles. For a cycle between load factors P_min and P_max:

- The part below zero is left out: ΔK = K (P_max − max(P_min, 0)). A cycle that never opens the crack does nothing.
- A cycle with ΔK at or below `threshold_stress_intensity_range` does nothing.
- `walker_exponent` γ replaces ΔK in the law by ΔK / (1 − R)^(1−γ), with R = max(P_min, 0) / P_max. The threshold is compared with ΔK itself.
- The growth of one pass is the sum over its cycles, all at the same crack length. The order of the cycles has no effect.

Between table lengths log K is linear in log a, so the passes are a closed form on each piece and nothing is stepped. A table of K ∝ √a is integrated exactly.

## How the growth ends

`status` is one of three words. Read it before the number:

| `status` | Meaning | `repeats_to_end` |
|---|---|---|
| `"final_length"` | the table's last length was reached | passes to it |
| `"fracture"` | the largest K reached `fracture_toughness` at `final_crack_length` | passes to it, 0 if at the start |
| `"arrested"` | every cycle is at or below the threshold at `final_crack_length` | inf |

`crack_length` and `repeats` give the path. `crack_length_after(load_repeats=n)` gives the length after n passes and refuses n beyond the end.

## Limits

- In a JSON document for a full-width, circular or surface crack in a box: [`results.crack_growth`](../simcase/crack_life.md).
- One crack length. A surface crack whose depth and length grow at different rates needs two, which is not provided.
- No mesh update, growth direction or mixed-mode combination: you choose the K to tabulate. From [a 3D crack front](fracture3d.md) take the averaged fields, not the `vertex_` ones, and `np.nanmax` for the largest K: ends at a free surface are nan. A table with K ≤ 0 is refused, because such a crack is closed.
- No overload retardation, crack closure model beyond the cut at zero load, short-crack or environmental effect.
- The life is only as good as the table. An error of x % in K gives about m x % in the life.
- physmat carries no crack growth data.

## Validation

`tests/galerkin/test_crack_growth.py`. The criteria were registered on 2026-12-23, before the results.

- **Closed form** of K = Y σ √(πa), m = 2 (logarithm), 2.5, 3 and 4, with lengths from 1e-9 to 1e3 m: within 1e-12.
- **Independent integration.** A K table that is not a power of a and a ten-point history with five different cycles counted by hand, with and without a threshold, the Walker correction and fracture: within 1e-8 of `scipy.integrate.solve_ivp` at a relative tolerance of 1e-12.
- **Table refinement** of a smooth K(a): observed order at least 1.8.
- **From solved K values.** A circular crack at four radii in one body, solved at h = 0.1 with P2 tetrahedra, m = 3: life within 1.9 % of the closed form (registered 6.1 %, three times the 2 % allowed for K).
- The three ways the growth ends, and the refusals.
- **The unit warning**, registered on 2026-12-23 before it was written. In 20,000 random right inputs it came twice, where one cycle grows the crack by 10 and 11 % of its length (registered: never; K range 0.5 to 100 MPa·m^(1/2), m 2 to 4, lengths from 1e-5 m, ΔK_ref 1 Pa·m^(1/2), 1 MPa·m^(1/2) or the toughness). With one value in another unit it came in:

| Slip | Warned | Registered |
|---|---|---|
| K table in MPa·m^(1/2), with a threshold, a toughness or ΔK_ref = 1e6 | 100 % | 100 % |
| threshold or toughness in MPa·m^(1/2) | 100 % | 100 % |
| ΔK_ref = 1 in place of 1e6 | **77.0 %** | 99 % |
| K table in ksi·in^(1/2), with the same constants as in the first row | 100 % | none |
| K table in N/mm^(3/2), likewise | 98.6 % | none |

Registered, not met: ΔK_ref = 1 in place of 1e6, and no warning in right inputs. In this sample the cracks without a warning never start, so ΔK_ref is not used and the answer is right. Counting only cracks that grow, which was decided after the result, it came in all 6741.

**That does not hold everywhere.** An independent review found long cracks at a low K, outside this sample, where ΔK_ref = 1 gave 1.46 passes in place of 5.0e12 without a warning. The bound on the growth of one cycle was then lowered from the whole length at the first table length to a tenth at any. In 40,000 wider inputs (ΔK from 0.1 MPa·m^(1/2), lengths from 1e-5 to 10 m) ΔK_ref = 1 still gives a wrong life without a warning in 53, the shortest 11 passes in place of 1.3e13. Lengths in mm are noticed in 6 % of them, and a rate in mm per cycle in 3 %. In 1 % of the right ones the warning comes too.

Each of these faults, put in on purpose, fails a test: the amplitude used for the range, a negative K_min kept, and half cycles counted as full.

Changed after the registration: the registered coefficient C in (m/cycle)/(Pa·m^(1/2))^m became v and ΔK_ref, because a unit that depends on m cannot be registered as a quantity. The law is the same.
