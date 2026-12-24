# First 3D stress document: a loaded steel arm

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_elasticity3d_tutorial.md)

[Documentation home](../../README.md)

Write a 3D stress model as one JSON file, run it, and see how far to trust the answer.

**You need** `simcase`. The run took about 2 s on one thread of a Linux container. From the repository root:

```sh
python -m pip install -e packages/galerkin -e packages/meshine -e packages/physmat -e packages/simcase
```

## 1. Define the problem

A steel arm, 80 mm long, 4 mm wide and 10 mm high, is held at its left end. A load of 40 N pushes its right end down.

Open [`elastic_arm3d.json`](../../../examples/simcase/elastic_arm3d.json) and read it in this order:

| Part | Meaning |
|---|---|
| `geometry` | one layer of steel that fills a box of 80 × 4 × 10 mm |
| `materials` | Young's modulus 200 GPa and Poisson ratio 0.3 |
| `supports` | the face `left` (x = 0) is `fixed`: it cannot move in any direction |
| `traction` | on the face `right` (x = 80 mm), −1 MPa in z. Times its area, 40 mm², that is 40 N downwards |
| `mesh.element_size` | 1 mm, so 10 elements through the height |

`left` and `right` are the sides at the smallest and largest x, `bottom` and `top` those in y, `z0` and `z1` those in z. A face that no
key names is free.

## 2. Work it out by hand

Beam theory gives the deflection of the end and the stress on the upper face:

```text
I     = 4 x 10^3 / 12 = 333.3 mm^4
bend  = F L^3 / (3 E I)              = 102.4 um
shear = F L / (5/6 A G)              =   1.2 um
total                                = 103.6 um
stress at half length = F (L/2) (h/2) / I = 24.0 MPa
```

## 3. Run and compare

```sh
python -m simcase run examples/simcase/elastic_arm3d.json -o out/arm
```

The run gives no warning. The [script](../../../examples/simcase/elastic_arm.py) runs the same document, adds the beam theory
and draws the picture:

```sh
python examples/simcase/elastic_arm.py --output elastic_arm.png
```

![Bent arm coloured by the stress along it, and its deflection against beam theory](../../gallery/elastic_arm.png)

- **Top:** the upper side is stretched (red) and the lower side is pressed (blue). Both grow towards the support.
- **Bottom:** the arm of the run bends a little less than beam theory says.

| Quantity | Run | Beam theory |
|---|---|---|
| Deflection of the end | 99.5 µm | 103.6 µm |
| Stress on the upper face at half length | 22.3 MPa | 24.0 MPa |
| Force of the support | 40.000 N upwards | 40 N |

**The force agrees and the deflection is 4 % low.** The balance of forces does not tell you whether the mesh is fine enough. This document
type has elements that are too stiff in bending, and only a finer mesh shows by how much:

| `element_size` | Through the height | Deflection of the end | Off by | Time |
|---|---|---|---|---|
| 5 mm | 2 | 66.1 µm | −36 % | under 0.1 s |
| 2.5 mm | 4 | 82.6 µm | −20 % | 0.1 s |
| 2 mm | 5 | 89.9 µm | −13 % | 0.1 s |
| 1 mm | 10 | 99.5 µm | −4 % | 1.2 s |
| 0.8 mm | 13 | 100.7 µm | −3 % | 3.0 s |

The first three runs warn with `W-P1-LOCKING`. The last two do not, and are still a few percent off. Always compare two meshes.

## 4. Change one input

Copy the JSON file, change one value and run the copy.

| Change | Deflection of the end | Beam theory |
|---|---|---|
| Original | 99.5 µm | 103.6 µm |
| Height 12 mm: `zmax` and `thickness` | 70.2 µm | 72.4 µm |
| Length 60 mm: `xmax` | 42.1 µm | 44.1 µm |
| Width 8 mm: `ymax` (the load doubles too) | 99.3 µm | 103.6 µm |
| Aluminium: 70 GPa | 284.4 µm | 296.1 µm |

A little more height saves much deflection. The stress of the aluminium arm is that of the steel arm: with one material, the
load and the shape alone decide it.

**What can go wrong**

- **The largest stress at the support.** The summary gives a largest von Mises stress of 51.1 MPa, at the held end. It depends on the mesh,
  because an ideally held edge has no upper limit of stress. Do not quote it. Read the stress a height or more away from the support.
- **A force in place of a traction.** `traction` is force per area. Divide the force by the area of the face.
- **Too few supports.** If the body can still slide or turn, the run is refused and names the free motion.

## 5. Know the limits

- **Small deflections.** The run warns with `W-SMALL-STRAIN` when the arm turns too far for this theory.
- **No yield.** The stress grows with the load without end. Compare it with the strength of your material yourself, or use
  [`mechanics.plasticity3d`](mechanics_plasticity3d.md). That type also has second-order elements, which bend correctly on a
  coarse mesh.
- **Loads that do not change in time.** For vibration use [`mechanics.modes3d`](mechanics_modes3d.md).
- **Thin plates and long frames** are cheaper and more accurate as [shells](mechanics_shell.md) and [frames](frame3d.md).

Continue with the [contract of `mechanics.elasticity3d`](mechanics_elasticity3d.md) and its
[validation](mechanics_elasticity3d.md#validation), or with [the first 3D heat document](thermal_steady3d_tutorial.md).
