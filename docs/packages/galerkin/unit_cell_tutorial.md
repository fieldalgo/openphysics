# Effective properties of one cell, against laminate theory

**English** | [한국어](../../locales/ko/pages/packages/galerkin/unit_cell_tutorial.md)

Compute the conductivity, stiffness and thermal expansion of one copper-in-resin cell, check them on a case with an exact
answer, and see how far laminate theory is off once the copper is cut into pads.

## 1. Run the example

From the repository root, in an activated Python 3.12 environment:

```sh
python -m pip install -e packages/galerkin -e packages/galerkin-refsol
python examples/galerkin/unit_cell_laminate.py
```

It takes a few seconds and prints:

```text
                            sheet cell    laminate    pad cell   laminate*
k in plane, W/(m K)             160.15      160.15       0.867      102.59
k through, W/(m K)             0.41649     0.41649     0.40821     0.33595
E in plane, GPa                   50.1        50.1       11.45      33.324
E through, GPa                  8.5947      8.5947      7.1262      6.8941
expansion in plane, ppm/K       18.829      18.829      36.664      20.408
expansion through, ppm/K        68.649      68.649      58.414      79.816
* the copper of the pad, spread into a sheet
```

The [cell](../../../examples/galerkin/unit_cell_laminate.py) is a 100 µm cube of resin with a 40 µm copper layer in the
middle, repeated without end in x, y and z. The material constants are approximate example inputs.

| Column | Copper layer | Method |
|---|---|---|
| `sheet cell` | full sheet, 40 % copper | [periodic cell](homogenization.md) |
| `laminate` | the same | closed forms for flat layers |
| `pad cell` | 80 µm square pads, 20 µm apart, 25.6 % copper | periodic cell |
| `laminate*` | the pads' copper spread into a sheet | closed forms for flat layers |

## 2. Check the case with a known answer

A full sheet is a laminate, so the first two columns must agree. They do, on any mesh whose element faces follow the layers:
the exact fields are linear in each layer. Run such a case first with your own materials. It catches wrong units and swapped
regions, but not a mesh that is too coarse, because this case has no mesh error.

## 3. Read the pad cell

![Stress in the pad cell and ratio of each property to the laminate](../../gallery/unit_cell_laminate.png)

- **In-plane conductivity is about 1 W/(m K), not 103.** Heat must cross the resin gaps between the pads. The laminate has a
  continuous copper path, which the pads do not.
- **In-plane stiffness is about a third, and in-plane expansion almost twice, the laminate value.** The resin gaps
  stretch, so the copper holds the resin back less.
- **Through the thickness the laminate is closer:** within a few percent for the modulus, 20 % for the conductivity and 27 %
  for the expansion. The pads are thicker than the spread sheet, so less resin lies above and below them.

The left picture is the stress left in the cell when it is 1 K warmer and free to expand. The average is zero; the local
stress is not, and it peaks at the pad corners.

## 4. Check the mesh

The figure uses 20 cubes per side instead of 10 (about 80 s; needs matplotlib):

```sh
python examples/galerkin/unit_cell_laminate.py --cells 20 --figure unit_cell_laminate.png
```

| Pad cell | 10 per side | 20 per side | Change |
|---|---|---|---|
| k in plane, W/(m K) | 0.867 | 0.823 | −5.1 % |
| k through, W/(m K) | 0.408 | 0.403 | −1.2 % |
| E in plane, GPa | 11.45 | 10.68 | −6.7 % |
| E through, GPa | 7.13 | 6.84 | −4.0 % |
| expansion in plane, ppm/K | 36.7 | 37.4 | +2.0 % |
| expansion through, ppm/K | 58.4 | 58.2 | −0.4 % |

Conductivity and stiffness come down towards the exact value as the mesh is refined. The expansion can move either way. These
values are not converged to 1 %; the conclusions of section 3 do not depend on that. The stress at the pad corners keeps
growing with refinement, so do not read a peak value from it.

## 5. Use the result

The tensors go into a 3D solve that treats the whole region as one material:

```python
import sys
sys.path.insert(0, "examples/galerkin")
from unit_cell_laminate import PAD, cell, solve
_, solid = solve(cell(PAD, 10))
stiffness, expansion = solid.elasticity_tensor, solid.linear_expansion_coefficient
```

Pass them as `elasticity_tensor` and `linear_expansion_coefficient` to
[`solve_thermoelasticity_3d`](thermoelasticity3d.md). This is meaningful only when the part is much larger than the cell. It
gives average stress and strain, not the local stress at a pad.
