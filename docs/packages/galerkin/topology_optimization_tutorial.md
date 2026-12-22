# First layout optimization: a stiff cantilever

**English** | [한국어](../../locales/ko/pages/packages/galerkin/topology_optimization_tutorial.md)

Give the solver a rectangle, a support, a load and an amount of material. It returns where the material should go.

**You need** `galerkin` with its `figures` extra (Matplotlib). The full run took about 11 s and `--quick`
about 1.5 s, on one thread of a Linux container. From the repository root:

```sh
python -m pip install -e "packages/galerkin[figures]"
```

## 1. Define the problem

A 2 m × 1 m plate is clamped along its left edge and pulled down by 1 MPa of shear along its right edge. The
material has a Young's modulus of 200 GPa and a Poisson ratio of 0.3 (approximate example inputs).

| Input | Value | Meaning |
|---|---|---|
| `volume_fraction` | 0.4 | Only 40% of the plate may be solid |
| `filter_radius` | 0.08 m | Members much thinner than this cannot form |
| `relative_tolerance` | 0.01 | Stop when no design value changes by more than this in one update |
| `iteration_limit` | 1000 | Stop here in any case, and say so |

The [script](../../../examples/galerkin/cantilever_layout.py) calls `optimize_compliance`. **Compliance** is the
work done by the load. For a fixed load, lower compliance means a stiffer part.

## 2. Run and read the pictures

```sh
python examples/galerkin/cantilever_layout.py --output cantilever_layout.png
```

![Optimized cantilever layout and the fall of compliance with each update](../../gallery/cantilever_layout.png)

- **Left:** black is solid, white is empty. The blue bar marks the clamped edge and the arrow the load. Two thick
  outer members carry bending, and crossing members carry shear. Grey edges come from the filter.
- **Right:** most of the gain comes in the first 20 updates. The rest settles the details.

| Mesh | Updates | Compliance, start → end | Volume fraction | Stopped by |
|---|---|---|---|---|
| 1600 triangles | 99 | 2932.66 → 530.876 J/m | 0.400000 | `converged` |
| 6400 triangles (drawn) | 184 | 2953.75 → 540.256 J/m | 0.400000 | `converged` |

The start is a uniform grey plate with the same amount of material. Check `reason` in every run: a result that
stopped at `iteration_limit` still looks like a layout, but it is not finished. `--quick` stops that way on
purpose, prints `NOT CONVERGED` and writes it in the picture. Do not use that layout.

## 3. Change one input

Edit one constant at the top of a copy of the script. These values are from the 1600-triangle mesh, and each run
converged.

| Change | Compliance |
|---|---|
| Original | 530.9 J/m |
| `VOLUME_FRACTION = 0.2` | 2075.7 J/m |
| `FILTER_RADIUS = 0.04` | 426.6 J/m |

Half the material makes the part almost four times as compliant. A smaller filter radius allows thinner members
and sharper edges. Part of that gain is less grey material, which the model treats as very soft.

## 4. Know the limits

- **The result is a local optimum.** Another start, filter radius or move limit can give another layout.
- **Stiffness only.** Stress, buckling, fatigue and how the part is made are not considered.
- **Grey material is not real.** A buildable part needs a cut-off that turns grey into solid or empty, and that
  changes the compliance. Solve the final shape again.
- **One load case, two dimensions, one linear elastic material.**
- The contract page records registered criteria that this engine missed, with their numbers. One of them is
  convergence of a finer beam within 300 updates. Read [its validation](topology_optimization.md#validation) and
  [limitations](topology_optimization.md#limitations) before relying on a result. This example is an illustration,
  not acceptance evidence.

Continue with the [topology optimization contract](topology_optimization.md) or
[topology optimization in 3D](topology_optimization3d.md).
