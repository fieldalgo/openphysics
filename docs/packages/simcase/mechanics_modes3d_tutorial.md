# First 3D vibration document: how a steel arm rings

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_modes3d_tutorial.md)

[Documentation home](../../README.md)

Find the natural frequencies of a part, and see which way it moves at each.

**You need** `simcase`. The run took about 2 s on one thread of a Linux container. From the repository root:

```sh
python -m pip install -e packages/galerkin -e packages/meshine -e packages/physmat -e packages/simcase
```

## 1. Define the problem

A steel arm, 80 mm long, 4 mm wide and 10 mm high, is held at its left end. Strike it and it rings at its natural frequencies. A motor that
shakes it at one of them makes it move far more than at others.

Open [`modes_arm3d.json`](../../../examples/simcase/modes_arm3d.json) and read it in this order:

| Part | Meaning |
|---|---|
| `geometry`, `supports` | the arm of [the first 3D stress document](mechanics_elasticity3d_tutorial.md), held at the face `left`. The plain numbers of the geometry are in its `length_unit`, mm |
| `materials` | Young's modulus 200 GPa, Poisson ratio 0.3 and `mass_density` 7850 kg/m³ |
| `mode_count` | the six lowest frequencies |
| `element_order` | 2: ten-node elements, which bend correctly on a coarse mesh |
| `mesh.element_size` | 2.5 mm |

There is no load. Natural frequencies belong to the shape, the material and the support alone.

## 2. Work it out by hand

Beam theory gives the bending frequencies. The side of the arm in the direction of the motion counts, so it rings lower sideways (4 mm)
than up and down (10 mm):

```text
c        = sqrt(E / density)                          = 5048 m/s
sideways = 1.875^2 / (2 pi L^2) x c x 4 mm / sqrt(12)  =  510 Hz
up, down = 1.875^2 / (2 pi L^2) x c x 10 mm / sqrt(12) = 1274 Hz
```

With 4.694 and 7.855 in place of 1.875 you get the next bending motions. The script also works out the lowest twist, 6280 Hz.

## 3. Run and compare

```sh
python -m simcase run examples/simcase/modes_arm3d.json -o out/modes
```

The run gives no warning. The [script](../../../examples/simcase/arm_modes.py) runs the same document, names each motion, compares it with the
hand calculation and draws the picture:

```sh
python examples/simcase/arm_modes.py --output arm_modes.png
```

![The six lowest motions of the arm, coloured by the size of the motion](../../gallery/arm_modes.png)

Dark places stay at rest and yellow ones move most. The grey lines are the arm at rest.

| Motion | Run | By hand | Difference |
|---|---|---|---|
| Sideways | 512.0 Hz | 509.6 Hz | +0.5 % |
| Up and down | 1263.5 Hz | 1274.0 Hz | −0.8 % |
| Sideways, one resting place | 3172.3 Hz | 3193.7 Hz | −0.7 % |
| Twist | 6448.3 Hz | 6280.1 Hz | +2.7 % |
| Up and down, one resting place | 7411.1 Hz | 7984.3 Hz | −7.2 % |
| Sideways, two resting places | 8733.0 Hz | 8942.5 Hz | −2.3 % |

**The 7 % is a limit of the hand calculation.** Its beam bends but does not shear. That is fine for a long wave in a thin arm and
poor for a short wave in a high one.

**The size of the motion has no meaning.** A mode tells the shape and the frequency, not how far the arm moves. For that you need the
load and the damping.

## 4. Check the mesh

| Elements | Lowest frequency | Warning | Time |
|---|---|---|---|
| `element_order` 2, 5 mm | 513.4 Hz | none | 0.1 s |
| `element_order` 2, 2.5 mm | 512.0 Hz | none | 0.5 s |
| `element_order` 2, 2 mm | 511.8 Hz | none | 2.3 s |
| `element_order` 1, 2.5 mm | 648.5 Hz | `W-P1-LOCKING` | 0.1 s |
| `element_order` 1, 1 mm | 533.0 Hz | none | 2.3 s |

Linear elements (`element_order` 1, the default) are too stiff in bending, so the arm rings too high. Even the 1 mm mesh, which gives no
warning, is 4 % off. Use `element_order` 2 for parts that bend.

## 5. Change one input

Copy the JSON file, change one value and run the copy.

| Change | Lowest frequency | By hand |
|---|---|---|
| Original | 512.0 Hz | 509.6 Hz |
| Length 60 mm: `xmax` | 911.1 Hz | 906.0 Hz |
| Width 8 mm: `ymax` | 1017.4 Hz | 1019.2 Hz |
| Aluminium: 70 GPa, 0.33, 2700 kg/m³ | 517.2 Hz | 514.1 Hz |

Make the arm shorter or wider to move it away from a motor. Aluminium barely helps: it is softer, but lighter by almost the same factor.

**What can go wrong**

- **A support that is stiffer than the real one.** Here the whole end face cannot move. A screw or a weld gives way a little, and the
  real part rings lower.
- **Missing mass.** Anything bolted to the arm lowers its frequencies. Put it into the geometry with its density.
- **Too few modes.** Ask for all modes up to well above the highest frequency that shakes the part.

## 6. Know the limits

- **No damping**, so the run does not say how long the arm rings. For the motion under a shaking load use
  [`mechanics.harmonic3d`](mechanics_harmonic3d.md).
- **No load.** A pull raises the frequencies and a push lowers them: use
  [`mechanics.prestressed_modes3d`](mechanics_prestressed_modes3d.md). For spinning parts use
  [`mechanics.rotating_modes3d`](mechanics_rotating_modes3d.md).
- **The part must be held.** A free body is refused.

Continue with the [contract of `mechanics.modes3d`](mechanics_modes3d.md) and its [validation](mechanics_modes3d.md#validation), or
with [the first vibration under load](../galerkin/prestressed_modes3d_tutorial.md).
