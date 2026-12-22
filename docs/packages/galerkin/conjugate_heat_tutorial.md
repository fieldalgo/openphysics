# First cooling calculation: a chip in an air channel

**English** | [한국어](../../locales/ko/pages/packages/galerkin/conjugate_heat_tutorial.md)

Solve the air flow in a channel, let that flow carry heat away from a chip, and read the two pictures.

**You need** `galerkin` with its `figures` extra (Matplotlib). The full run took about 12 s and `--quick`
about 3 s, on one thread of a Linux container. From the repository root:

```sh
python -m pip install -e "packages/galerkin[figures]"
```

## 1. Define the problem

A 60 mm long channel has an 8 mm air gap above a 2 mm board. A 10 mm long, 1 mm thick chip sits in the top of
the board and releases 10 W per metre of depth. Air enters on the left at 293.15 K with a parabolic profile of
0.5 m/s mean speed. The top wall and the underside of the board are insulated.

| Input | Air | Board | Chip |
|---|---|---|---|
| Thermal conductivity [W/(m K)] | 0.026 | 0.3 | 150 |
| Heat capacity per volume [J/(m³ K)] | 1206 | 0 (does not move) | 0 (does not move) |

The air has density 1.2 kg/m³ and viscosity 1.8 × 10⁻⁵ Pa s. All values are approximate example inputs.
The Reynolds number with the gap height is 267, so a laminar solve is appropriate.

The [script](../../../examples/galerkin/chip_cooling_channel.py) makes two calls:

1. `solve_navier_stokes` on the air alone. `region_submesh` cuts the air out of the full mesh and tags its edge
   against the solids `"interface"`, where the air stands still.
2. `solve_conjugate_heat` on the full mesh, with the flow result as `prescribed_velocity`. Temperature and heat
   flux are continuous across the air–solid surface without extra input, so no heat transfer coefficient is needed.

## 2. Run and read the pictures

```sh
python examples/galerkin/chip_cooling_channel.py --output chip_cooling_channel.png
```

![Air speed in the channel, and temperature rise in the air, board and chip](../../gallery/chip_cooling_channel.png)

- **Top:** the speed is zero at both walls and largest, 0.75 m/s, in the middle of the gap.
- **Bottom:** the chip is almost uniformly hot because it conducts well. The warm layer in the air starts just
  before the chip and thickens downstream. The board spreads heat along its length, upstream too.

| Printed quantity | Value | Meaning |
|---|---|---|
| Chip temperature rise | 27.26, 27.30, 27.31 K | On 1200, 4800 and 19200 triangles; the last change is about 0.01 K |
| Pressure drop | 101.25 mPa | Equals 12 μ U L / H² for flow between parallel plates |
| Heat leaving with the air | 9.955 W/m of 10 W/m | The rest is conducted to the inlet, which is held at 293.15 K |
| Mean outlet rise | 2.07 K | 10 W/m divided by the heat capacity flow of the air |

The mean outlet rise is far below the chip's rise: most of the air never touches the warm layer.

## 3. Change one input

Edit one constant at the top of a copy of the script. These values are from the 4800-triangle mesh.

| Change | Chip temperature rise |
|---|---|
| `MEAN_SPEED = 0.25` | 33.13 K |
| Original | 27.30 K |
| `MEAN_SPEED = 1.0` (Reynolds number 533) | 22.46 K |
| Board conductivity 3.0 instead of 0.3 | 13.74 K |

Four times the speed removes about a third of the rise. A better conducting board helps more here, because it
spreads the heat over a longer surface. In that last case the board also carries 24% of the heat to the
fixed-temperature inlet end, so a longer upstream section would be needed before relying on the number.

## 4. Know the limits

- **No buoyancy and no turbulence.** The flow does not depend on temperature. Here the ratio of buoyancy to
  inertia, Gr/Re², is about 0.03, so leaving buoyancy out is reasonable; at lower speed it grows quickly.
- **Two dimensions, steady, constant properties, no radiation.** A real chip also loses heat sideways.
- **The outlet matters.** The script gives the outlet the shear of the developed profile. The default stress-free
  outlet disturbs developed flow over about two channel heights.
- **Resolve the warm layer.** On coarse meshes, thin layers can over- or undershoot even with stabilization.
- The contract page records registered criteria that this engine missed, with their numbers. They include the
  order of P1 elements with stabilization and the 1% mesh criterion of its own chip case. Read
  [its validation](conjugate_heat.md#validation) and [limits](conjugate_heat.md#limits) before relying on a result.
  This example uses quadratic (P2) temperature elements, and it is an illustration, not acceptance evidence.

Continue with the [conjugate heat contract](conjugate_heat.md), the [Navier–Stokes contract](navier_stokes.md) or
[conjugate heat in 3D](conjugate_heat3d.md).
