# Panel electrostatics: the public SI API

[한국어](../../locales/ko/pages/packages/galerkin/panel_electrostatics.md)

`galerkin.panel_electrostatics` is the public API of galerkin's homogeneous 2D
Laplace boundary-panel solvers. It follows the units convention of the other public
modules: the one quantity, `box_size`, is a keyword-only SI value under its
`physmat.units` registry name, and text in its place raises `TypeError`.

The module only wraps. Each function reads `box_size`, renames the conductor
selection, and calls an internal solver with the same numbers, so the result is
the internal solver's result object, bit for bit. The internal modules
(`galerkin.laplace_boundary`, `galerkin.laplace_two_ground`,
`galerkin.laplace_open_box`, `galerkin.laplace_corner_*`) are unchanged and stay
internal: they keep their names and their consistent units, and carry no promise.

```python
from galerkin.panel_electrostatics import solve_two_ground_rectangle

result = solve_two_ground_rectangle(
    [[[0.0038, 0.000975], [0.0042, 0.000975],
      [0.0042, 0.001025], [0.0038, 0.001025]]],
    box_size=(0.008, 0.002), panels_per_edge=64,
    ground_modes=128, interpolation_degree=12,
)
result.capacitance_per_permittivity   # dimensionless; times permittivity in F/m gives C' in F/m
```

## Solvers

| Public function | Walls | Internal solver (contract and validation) |
|---|---|---|
| `solve_grounded_rectangle` | grounded bottom; other walls zero normal flux | [`laplace_boundary`](laplace_boundary.md) |
| `solve_grounded_rectangle_edges` | as above, with straight-edge currents | `laplace_boundary`; [edge currents](#edge-currents) |
| `solve_two_ground_rectangle` | grounded bottom and top; side walls zero normal flux | [`laplace_two_ground`](two-ground.md) |
| `solve_two_ground_rectangle_edges` | as above, with straight-edge currents | [`laplace_two_ground`](two-ground-edges.md) |
| `solve_two_ground_corner_rectangle_edges` | as above, corner-power densities, 1–2 active conductors | `laplace_two_ground` |
| `solve_two_ground_linear_corner_rectangle_edges` | as above, linear corner-power densities | `laplace_corner_linear_field` |
| `solve_two_ground_harmonic_corner_three_active_edges` | as above, three active conductors | [`laplace_corner_harmonic_field`](laplace_corner_harmonic_field.md) |
| `solve_two_ground_harmonic_corner_guard_edges` | as above, two active conductors and one zero-potential guard | [`laplace_corner_harmonic_guard_field`](laplace_corner_harmonic_guard_field.md) |
| `solve_two_ground_harmonic_corner_single_active_edges` | as above, one active conductor and two guards | [`laplace_corner_harmonic_single_active_field`](laplace_corner_harmonic_single_active_field.md) |
| `solve_open_rectangle` | all four walls zero normal flux; grounded conductors are the reference | [`laplace_open_box`](open-box.md) |
| `solve_open_rectangle_edges` | as above, with straight-edge currents | `laplace_open_box`; [edge currents](#edge-currents) |

The admitted geometry, the discretization limits, the default counts, the
consistency gates and their thresholds, and the limitations are the internal
solver's, unchanged; the linked pages state them.

## Arguments

| Public argument | Internal argument | Meaning |
|---|---|---|
| `polygons` (positional) | `polygons` | The conductor boundaries: each an (n, 2) array of vertices in m, strictly convex, without a closing duplicate. |
| `box_size` (keyword) | `width`, `height` | The rectangle's two side lengths (width, height) in m; the rectangle is [0, width] × [0, height], as `box_size` of `galerkin.cavity` starts at the origin in 3D. For the two-ground solvers the height is the separation of the grounded planes. |
| `panels_per_edge`, `ground_modes`, `interpolation_degree` | same | Discretization counts; the defaults are the internal solver's. `solve_two_ground_rectangle` and `solve_two_ground_rectangle_edges` still check `ground_modes` (an integer in 64–4096), so existing calls and stored controls keep working, but their results do not depend on it: the grounded planes' current Gram is integrated in physical space. The corner solvers still use it as their Fourier count. |
| `ground_indices` | `grounds` | `solve_open_rectangle` and `solve_open_rectangle_edges`: the indices into `polygons` of the conductors held at zero potential. |
| `signal_indices` | `signals` | `solve_two_ground_harmonic_corner_guard_edges`: two ordered indices of the active conductors. |
| `signal_index` | `signal` | `solve_two_ground_harmonic_corner_single_active_edges`: the index of the active conductor. |

`box_size` must hold exactly two finite positive numbers (a sequence or an array
of shape (2,)); otherwise the call raises `ValueError` naming `box_size`. Refusals
from the internal solvers name the public arguments (`box_size`, `ground_indices`,
`signal_indices`, `signal_index`).

The registry has no single-length names for a rectangle's width or height, and
`box_size` is the registry's name for the side lengths of an axis-aligned box with
one corner at the origin, so the panel API uses it rather than adding two names.
`polygons`, the counts and the conductor indices are structural names, scoped to
this module (`tests/_support/api_units_structural.json`).

## Results

The six result classes, `RectangleBoundaryResult`, `RectangleBoundaryEdgesResult`,
`TwoGroundRectangleResult`, `TwoGroundRectangleEdgesResult` (all two-ground edge
solvers), `OpenRectangleResult` and `OpenRectangleEdgesResult`, are
the internal modules' frozen records, re-exported unchanged and listed as result
classes of the units scan. `capacitance_per_permittivity` is the capacitance matrix
per unit depth divided by the absolute permittivity of the homogeneous medium: it is
dimensionless, and multiplying it by the permittivity in F/m gives the capacitance
per length in F/m. The field names stay as they are until the result-surface check
(P3-11).

## Edge currents

The three `*_rectangle_edges` solvers of the constant-panel methods return one record
shape: `whole` (the plain solver's result, bit for bit, from one solve) and, per straight
conductor edge, `edge_owners` (the conductor index), `edge_starts` and `edge_ends` (m),
`edge_current_gram` (1/m) and `edge_current_integrals` (dimensionless), with the measured
`partition_error`. Edges follow conductor order and each conductor's admitted
counter-clockwise boundary: a rectangle given as lower-left, lower-right, upper-right,
upper-left lists its bottom, right, top and left faces. A clockwise input is reversed;
the first vertex is not otherwise moved.

`edge_current_gram[e, i, j]` is the integral of j_i j_j over edge e, where j_i is the
surface current density for unit integrated current on conductor i (for the open box,
on signal i with its return on the grounds). It is summed from the panel currents the
plain solve already holds, so nothing is solved again and the plain solvers do no extra
work. The edge sums must reproduce each whole conductor at entrywise relative 1e-10
(without a diagonal floor), the signed sums at absolute 1e-10, and each edge Gram must be
symmetric and positive semidefinite at scaled 1e-10; otherwise the call raises
`ValueError`. Multiplying an edge Gram by that face's surface resistance and summing
gives a conductor loss with a different surface model on each face.

```python
from galerkin.panel_electrostatics import solve_grounded_rectangle_edges

strip = [[2.85e-3, 0.2e-3], [3.15e-3, 0.2e-3], [3.15e-3, 0.235e-3], [2.85e-3, 0.235e-3]]
result = solve_grounded_rectangle_edges([strip], box_size=(6e-3, 3e-3), panels_per_edge=64)
bottom, right, top, left = result.edge_current_gram[:, 0, 0]   # 1/m, the strip's four faces
ground = result.whole.current_gram[-1, 0, 0]                   # 1/m, the grounded bottom
```

- **Grounded bottom** (`solve_grounded_rectangle_edges`): every conductor is split. The
  grounded wall is one surface, the last of `whole.current_gram`; its induced current is
  a cosine series over the whole wall and is not divided into parts (for example under
  and beside a strip).
- **Open box** (`solve_open_rectangle_edges`): every conductor is split, the grounds
  included. Their edges are in the same arrays as the signals': the rows whose
  `edge_owners` is in `whole.ground_indices` are the faces of the reference conductors,
  which carry the return current. `whole.current_gram` has no wall surface.
- **Two grounds** (`solve_two_ground_rectangle_edges`): see [two-ground edges](two-ground-edges.md).

Measured on 2026-11-29 (Linux, Python 3.12.3, NumPy 2.5.4, SciPy 1.18.1), in
`tests/galerkin/test_panel_edge_currents.py`, which also runs one polygon list through
all three edge solvers and requires the same owners and endpoints edge for edge; the strip is 0.3 mm × 35 µm, 0.2 mm above
the bottom of a 6 mm × 3 mm box unless stated:

| Check | Measured | Test bound |
|---|---|---|
| Edge sums against the whole conductor (Gram, relative; current, absolute) | ≤ 2.9e-15; ≤ 4.5e-16 | 1e-13 |
| Left against right face of a centred strip, 32 and 128 panels per edge | 1.0e-13; 1.5e-11 | 1e-9 |
| Mirrored coupled strips, faces exchanged | 8.8e-13 | 1e-9 |
| Open box, signal between two equal grounds at mid-height: top against bottom, left against right | ≤ 9.5e-12 | 1e-9 |
| Bottom-face share of the strip's Gram at width/gap 0.5, 2, 8, 16 (gap 0.1 mm) | 0.356, 0.520, 0.762, 0.858 | increasing, last above 0.8 |
| Pair with equal and opposite currents against the open box, 0.2, 0.4, 0.8, 1.6 mm above the bottom (pair extent 0.3 mm) | 0.35, 0.15, 0.049, 0.012; order 2.00 | decreasing, last ≤ 0.02, order 1.5–2.5 |
| Two-ground edges against grounded-bottom edges, plane separation 4, 8, 16 mm (4 mm wide box) | bottom 1.6e-2, 8.0e-3, 4.0e-3; top 2.5e-2, 1.3e-2, 6.3e-3; sides 7.1e-4, 3.6e-4, 1.8e-4; order 0.984–0.999 | last ≤ 0.01, order 0.9–1.1 |
| Change from 64 to 128 panels per edge: edge Grams; whole conductors | 6.8e-3 (single), 7.0e-3 (coupled); 7.0e-4, 4.0e-3 | 0.01; 5e-3 |

The two-ground comparison is first order, not exponential: between zero-flux side walls
a top plane at separation H keeps the fraction (strip height)/H of the return current
however far it is (measured 2.0 % below 0.2175 mm / H). A grounded-bottom result is
therefore not a two-ground result with a distant top plane, and the other way round.

Limitations. The edge Grams are the constant-panel solve's own and carry its resolution:
from 64 to 128 panels per edge the faces of the strip change by 2.4e-3 (bottom), 3.7e-3
(top) and 6.8e-3 (sides), more than the whole conductor (7.0e-4), because the corner
density is divided between two edges; refine `panels_per_edge` for the faces you use. No
corner-power density is offered for these two wall conditions. The grounded wall's
current is one surface and has no spatial split. The checks above are
closed relations and comparisons between the three panel kernels.

**Against a volume solution.** The per-edge values of all three wall conditions were then
compared with quadratic finite elements on grids graded to the conductor corners
([plan, criterion and tables](../../../benchmarks/panel_edge_currents_volume.md); the
criterion was committed before the results). On a microstrip, coupled microstrips, an
open-box coplanar line and a stripline, all with 35 µm strips, the 44 face entries at 128
panels per edge differ from the volume reference by 1.3e-5 – 6.7e-3, within the reference
uncertainty (1.0e-3 – 5.4e-3) plus the panels' own change from 64 to 128 for every entry.
The panel error dominates: the values converge at first order in the panel count, and
their limit from 64, 128 and 256 panels agrees with the reference to 4.6e-6 – 4.0e-4. Side
faces converge from above and wide faces from below, so at 128 panels the side faces'
share is about 0.6 % too large. Linear elements at cells of 1/2 to 1/8 of the strip
thickness put 6 – 25 % too much of a strip's Gram on its wide face towards the ground and
7 – 38 % too little on its side faces while their capacitance is within 0.2 – 2 %, which is
the size of an earlier 10 % difference between a P1 volume path and the panel values; that
path's own mesh was not reproduced.
`tests/galerkin/test_crosscheck_skfem_panel_edge_currents.py` runs a small version (two
grid levels, 64 and 128 panels) on the microstrip and the open box: the values at those
resolutions agree to 1.1e-2 (bound 2e-2) and the limits of the two sequences to 7.8e-4
(bound 2e-3). Solve time is
unchanged for the plain solvers and the same with edges (best of three, interleaved
runs, before / after / with edges, s): strip at 64 panels 0.384 / 0.394 / 0.393, coupled
strips at 64 0.957 / 0.943 / 0.967, 1.6 mm strip at 128 0.869 / 0.870 / 0.867, open
coplanar line at 64 0.738 / 0.701 / 0.715; the whole results are bit-identical before and
after.

## Validation

`tests/galerkin/test_panel_electrostatics.py` runs the eight fast solvers through the
public function and the internal solver on the same inputs and requires every array
of the results to be equal byte for byte. For all eleven solvers it checks that the
internal solver receives the caller's own `polygons`, width, height and counts (the
same objects), and that the defaults match. The three harmonic corner solvers take
about 27 s each at their smallest admitted size, so their numerical results are not
run twice there; their own tests, linked above, run them. The physics validation is
the internal solvers' and is not repeated.
