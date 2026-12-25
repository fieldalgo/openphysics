# First acoustics calculation: a muffler

**English** | [한국어](../../locales/ko/pages/packages/galerkin/acoustics3d_tutorial.md)

Send sound through a duct with an expansion chamber, measure how much the chamber holds back, and see where the
textbook formula stops working.

**You need** `galerkin` with its `figures` extra (Matplotlib). The full run took about 25 s and `--quick`
about 2 s, on one thread of a Linux container. From the repository root:

```sh
python -m pip install -e "packages/galerkin[figures]"
```

## 1. Define the problem

A square pipe of 40 mm side opens into a square chamber of 120 mm side and 240 mm length, then narrows again. The
pipe is 100 mm long on each side. Air has density 1.2 kg/m³ and sound speed 343 m/s (approximate example inputs).

| Boundary | Condition | Meaning |
|---|---|---|
| `inlet` | `outward_normal_velocity` of −0.01 m/s | A piston moves into the air; outward is positive |
| `outlet` | `specific_acoustic_impedance` of ρc | A plane wave leaves without reflection |
| `wall` | None given | Rigid. This includes the two symmetry planes |

The [script](../../../examples/galerkin/muffler_transmission_loss.py) meshes one quarter of the section and calls
`solve_acoustic_pressure_3d` once per frequency with second-order elements.

**Transmission loss** compares the power that travels towards the muffler with the power that leaves it, in dB.
The script takes the wave travelling inwards from the inlet pressure and the piston speed, `(p + ρ c v) / 2`.

If only plane waves exist, the area ratio `m = 9` and the chamber length `L` give the loss:
`TL = 10 log10(1 + ((m − 1/m) / 2)² sin²(2π f L / c))`.

**Valid range.** The formula needs every other wave shape to die out. A pipe centred on the chamber can first
excite a travelling cross wave at `c / 0.12 m = 2858 Hz`. Above that frequency the formula does not apply. Below
it, waves that die out still sit at the two steps in area, and their effect grows with frequency.

## 2. Run and read the pictures

```sh
python examples/galerkin/muffler_transmission_loss.py --output muffler_transmission_loss.png
```

![Pressure amplitude inside the muffler at 1050 Hz, and transmission loss against frequency](../../gallery/muffler_transmission_loss.png)

- **Top:** the incoming and reflected waves add up to a strong standing wave in the inlet pipe. The outlet pipe has
  one even colour because its wave only travels outwards. The curved fronts at the chamber entrance are not plane.
- **Bottom:** the loss rises and falls with the chamber length. It is lowest near 715 Hz and its multiples, where
  the chamber is a whole number of half waves long and lets the sound pass.

| Frequency range | Largest difference from the formula | Reading |
|---|---|---|
| 150–1200 Hz | 0.68 dB (at 1200 Hz) | The formula is a good estimate |
| 1350–2100 Hz | 2.93 dB (at 2100 Hz) | The minima have moved |
| 2250–2850 Hz | 7.75 dB (at 2850 Hz) | Close to the limit; do not use the formula |
| 3000–3150 Hz | 11.10 dB (at 3150 Hz) | Formula not valid |

These differences are mostly physics, not mesh error. Between the drawn mesh (5664 tetrahedra) and a finer one
(19116), the computed loss changes by 0.01 dB at 1000 and 2200 Hz and by 0.10 dB at 2700 Hz.

## 3. Change one input

Edit one constant at the top of a copy of the script. With `CHAMBER_LENGTH = 0.12`, on the same cell size:

| Frequency | Computed | Formula |
|---|---|---|
| 357.3 Hz | 10.29 dB | 10.37 dB |
| 714.6 Hz | 13.34 dB | 13.17 dB |
| 1429.2 Hz | 0.34 dB | 0.00 dB |

Half the length moves the first maximum from 357 Hz to 715 Hz. The height of the maximum stays, because it depends
only on the area ratio. To get more loss, change `CHAMBER` or `PIPE` instead.

## 4. Know the limits

- **No mean flow, no losses.** Exhaust flow and wall friction are left out. Narrow ducts have a separate
  [model](acoustics3d.md#narrow-tubes-and-slits-viscous-and-thermal-losses).
- **Rigid walls.** A thin metal shell vibrates and radiates sound.
- **The outlet condition suits plane waves only.** That holds here, because the narrow pipe carries nothing else
  below about 8.6 kHz. Above that the solver [warns](wave_cells.md#the-impedance-ρc-at-the-end-of-a-duct).
- **Mesh for the wavelength.** Keep several second-order elements per wavelength at the highest frequency.
- The contract page records registered criteria that this engine missed, with their numbers, among them
  convergence orders on tube meshes. Read [its validation](acoustics3d.md#validation) and
  [limits](acoustics3d.md#limits) before relying on a result. This example is an illustration, not acceptance
  evidence.

For the loss of a silencer without the two waves taken apart by hand, and above the cut-on too, use [duct ports](acoustic_ports.md).

Continue with the [3D acoustics contract](acoustics3d.md), the
[acoustics documents](../simcase/acoustics3d.md) or [vibro-acoustics](vibroacoustics3d.md).
