# First electrostatics calculation: two traces on a circuit board

**English** | [한국어](../../locales/ko/pages/packages/galerkin/electrostatics_tutorial.md)

Compute the capacitance of a trace on a circuit board, and how strongly it couples to its neighbour.

**You need** `galerkin` with its `figures` extra (Matplotlib). The full run took about 20 s and `--quick`
about 2 s, on one thread of a Linux container. From the repository root:

```sh
python -m pip install -e "packages/galerkin[figures]"
```

## 1. Define the problem

Two traces, each 3 mm wide, lie side by side on a board of 1.6 mm thickness with a 1 mm gap between them. The whole
underside of the board is a ground plane. The board has a relative permittivity of 4.3, a typical value for FR-4 (an
approximate example input), and there is air above. The model is a cross-section, so capacitance is per metre of trace.

Two choices matter:

- **The traces have no thickness.** Each is a row of mesh nodes on the board's surface. A conductor is only a set of
  nodes that share one potential.
- **The air ends 40 mm away.** The outer edges are insulated. With 80 mm instead, the capacitance of a trace changes
  by 0.03 pF/m, so the edge is far enough.

The [script](../../../examples/galerkin/coupled_traces.py) calls `capacitance_matrix` for the numbers and
`solve_electrostatics` for the picture.

## 2. Run and read the pictures

```sh
python examples/galerkin/coupled_traces.py --output coupled_traces.png
```

![Potential around two traces with the left one at 1 V, and coupling against the gap](../../gallery/coupled_traces.png)

- **Left:** the left trace is at 1 V, and the right trace and the ground plane are at 0 V. Lines of equal potential are
  0.1 V apart. They crowd together in the board under the trace and in the gap, where the field is strongest.
- **Right:** the share of the left trace's charge that has its counterpart on the right trace. It falls quickly with the
  gap: 20.3% at 0.5 mm, 13.0% at 1 mm, 3.5% at 3 mm and 0.6% at 8 mm.

The matrix has one row per trace. For the 1 mm gap:

| Mesh | Trace, all charge `C[0, 0]` | Trace to trace `-C[0, 1]` | Trace to ground, row sum |
|---|---|---|---|
| 2852 triangles | 125.79 pF/m | 17.548 pF/m | 108.24 pF/m |
| 11408 triangles | 123.22 pF/m | 16.367 pF/m | 106.85 pF/m |
| 45632 triangles (drawn) | 122.10 pF/m | 15.867 pF/m | 106.23 pF/m |

**The values are still falling.** The field is very strong at the sharp trace edges, so each halving of the cells
only halves the error. One more level (182528 triangles, not part of the script) gave 121.57 pF/m, and the trend
points to about 121 pF/m. The drawn mesh is therefore about 1% high for the trace, and about 3% high for the trace to
trace value.

The off-diagonal entries are negative. That is the convention of this (Maxwell) matrix, not an error: 1 V on one trace
draws opposite charge onto the other.

The textbook plate formula `ε₀ ε_r w / h` gives 71.39 pF/m. It leaves out the field at the edges and in the air, which
matters a great deal for a trace that is only twice as wide as the board is thick.

## 3. Change one input

Edit one constant at the top of a copy of the script. These values are from the 45632-triangle mesh.

| Change | `C[0, 0]` | Coupled share | Plate formula |
|---|---|---|---|
| Original | 122.10 pF/m | 13.0% | 71.39 pF/m |
| `BOARD = 0.8e-3` (half the thickness) | 194.29 pF/m | 4.6% | 142.77 pF/m |
| `BOARD_PERMITTIVITY = 1.0` (air) | 38.85 pF/m | 22.0% | 16.60 pF/m |

A thinner board ties the trace more closely to the ground plane, so coupling to the neighbour drops to about a third.
The plate formula also gets closer, because the trace is now wide compared with the thickness.

## 4. Know the limits

- **Capacitance only.** For a line without losses a second run with every permittivity at 1 also gives the
  [impedance and the signal speed](../simcase/em_electrostatics2d.md#example-the-impedance-of-a-circuit-board-trace). For losses see the
  [sipi package](../sipi/overview.md).
- **Real traces have thickness,** usually about 0.035 mm, which adds some capacitance.
- **Two dimensions.** Trace ends, bends and vias are left out.
- **Fixed permittivity.** It does not depend on field strength, and here not on frequency.
- Read the contract's [validation](electrostatics.md#validation) and [limits](electrostatics.md#limits) before relying
  on a result. Its check of derivatives with JAX and PyTorch was skipped and is unverified there. This example is an
  illustration, not acceptance evidence.

Continue with the [2D electrostatics contract](electrostatics.md), [electrostatics in 3D](electrostatics_3d.md) or the
[electrostatics documents](../simcase/em_electrostatics2d.md).
