# First ray tracing: a flat rod that focuses light

**English** | [한국어](../../locales/ko/pages/packages/galerkin/ray_tracing_tutorial.md)

Send parallel light through a glass rod with flat ends, watch it come to a focus, and see why the focus is not a perfect point.

A **ray** is the path that light takes. The **refractive index** says how much slower light travels in a material than in vacuum: 1.0
in air, about 1.5 in common glass. Where the index changes, rays bend. The **focus** is where they come together.

**You need** `galerkin` with its `figures` extra (Matplotlib). The full run took about 1.5 s and `--quick`
about 1.5 s, on one thread of a Linux container. From the repository root:

```sh
python -m pip install -e "packages/galerkin[figures]"
```

## 1. Define the problem

A glass rod 4 mm long has flat ends, so it does not look like a lens. Its refractive index is highest on the axis, 1.6, and falls
outwards as `n(r) = 1.6 √(1 − (300 r)²)`, with `r` in metres. Light bends towards the higher index, so rays that enter parallel
to the axis are drawn inwards. All values are approximate example inputs. The rod is modelled with a square section of 2.4 mm.

| Input of `trace_rays_3d` | Value | Meaning |
|---|---|---|
| `position`, `ray_direction` | 18 starting points, `(1, 0, 0)` | Rays 0.1 to 0.9 mm from the axis, on both sides |
| `refractive_index` | 1.0 in `"air"`, a function in `"rod"` | The function returns the index and its gradient |
| `step_length` | 0.05 mm | Needed because rays are curved in the rod |

In the air, where the index is constant, rays are straight and the mesh and step length do not matter. The [script](../../../examples/galerkin/graded_rod_lens.py) keeps the
mesh coarse: the index comes from the function, not from the mesh.

## 2. Run and read the pictures

```sh
python examples/galerkin/graded_rod_lens.py --output graded_rod_lens.png
```

![Rays bending inside the rod and crossing behind it, and focus position against entry height](../../gallery/graded_rod_lens.png)

- **Left:** the rays curve inside the rod, bend once more at its far face, and cross about 0.7 mm behind it.
- **Right:** rays far from the axis cross earlier than rays near it, 0.639 mm against 0.808 mm behind the rod. This is called
  spherical aberration. A screen placed anywhere shows a small disc, never a point.

| `step_length` | Outermost ray crosses at | Innermost ray | Largest error |
|---|---|---|---|
| 0.40 mm | 0.6363 mm | 0.8047 mm | 3.18 µm |
| 0.20 mm | 0.6386 mm | 0.8071 mm | 0.80 µm |
| 0.10 mm | 0.6392 mm | 0.8077 mm | 0.20 µm |
| 0.05 mm (drawn) | 0.6393 mm | 0.8078 mm | 0.05 µm |
| Exact | 0.6394 mm | 0.8079 mm | — |

This index profile has an exact solution, in which a ray swings about the axis like a pendulum. Half the step gives a quarter of the
error. Check the step in this way whenever the index varies.

## 3. Change one input

Edit one constant at the top of a copy of the script. Keep the three lengths along x whole millimetres, because the mesh cells are
1 mm long. The two changes move the focus further out, so also set `BEHIND = 6e-3`.

| Change | Outermost ray crosses at | Innermost ray |
|---|---|---|
| Original | 0.639 mm | 0.808 mm |
| `ROD = 3e-3` (shorter rod) | 1.443 mm | 1.651 mm |
| `GRADING = 200.0` (weaker grading) | 2.890 mm | 3.033 mm |

A shorter or weaker rod focuses further away. With the weaker grading the rays spread less over the focus, because they stay in a
region where the index changes little.

**What can go wrong**

- **A wrong gradient.** Your index function returns the index **and** its gradient, and the solver bends the rays by the gradient. It
  does not compare the two. In a trial with the right index and a gradient of zero, all rays went straight on, without any message. Check
  your gradient against differences of the index.
- **Steps that are too long.** The result looks smooth and is still shifted, as the table above shows. Halve the step and compare.
- **The rod's ends miss the mesh faces.** The index belongs to whole tetrahedra. If no mesh face lies at the end of the rod, the rod gets
  another length.

## 4. Know the limits

- **Paths, not brightness.** There is no reflection loss, polarization or absorption, and rays do not split at a surface.
- **No diffraction.** Even perfect rays do not focus to a point: a real spot is at least about a wavelength wide. Use rays only for
  parts much larger than the wavelength.
- **One colour.** Give the index at your wavelength.
- **Curved glass surfaces need care.** Here the faces are flat. For a ball or a lens, the flat triangles of the mesh turn the ray
  slightly wrong; the contract page explains `surface_normals`.
- The contract page records one registered criterion that this module missed, on how exactly direction and index stay consistent along
  a ray. Read [its limitations](ray_tracing.md#limitations) and [validation](ray_tracing.md#validation) before relying on a result.
  This example is an illustration, not acceptance evidence.

Continue with the [ray tracing contract](ray_tracing.md), [particle tracing](particle_tracing.md) or the
[particle and ray documents](../simcase/tracing3d.md).
