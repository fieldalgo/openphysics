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
| `solve_grounded_corner_rectangle_edges` | as above, corner-power densities, three-level extrapolation (two levels selectable) | `laplace_boundary`; [grounded corner panels](#grounded-corner-panels) |
| `solve_grounded_rectangle_ground_bands`, `solve_grounded_corner_rectangle_ground_bands` | the two solvers above, with the grounded bottom split into x bands | `laplace_boundary`; [ground-plane bands](#ground-plane-bands) |
| `solve_two_ground_rectangle` | grounded bottom and top; side walls zero normal flux | [`laplace_two_ground`](two-ground.md) |
| `solve_two_ground_rectangle_edges` | as above, with straight-edge currents | [`laplace_two_ground`](two-ground-edges.md) |
| `solve_two_ground_corner_rectangle_edges` | as above, corner-power densities, 1–2 active conductors | `laplace_two_ground` |
| `solve_two_ground_rectangle_ground_bands`, `solve_two_ground_corner_rectangle_ground_bands` | `solve_two_ground_rectangle_edges` and the solver above, with both grounded planes split into x bands | `laplace_two_ground`; [ground-plane bands](#ground-plane-bands) |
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
| `ground_breaks` | same | The four ground-band solvers: 1–64 strictly increasing x positions in m strictly inside (0, width) where the grounded bottom (and, for the two-ground solvers, the top plane at the same positions) is split. |

`box_size` must hold exactly two finite positive numbers (a sequence or an array
of shape (2,)); otherwise the call raises `ValueError` naming `box_size`. Refusals
from the internal solvers name the public arguments (`box_size`, `ground_indices`,
`signal_indices`, `signal_index`).

The registry has no single-length names for a rectangle's width or height, and
`box_size` is the registry's name for the side lengths of an axis-aligned box with
one corner at the origin, so the panel API uses it rather than adding two names.
`polygons`, `ground_breaks`, the counts and the conductor indices are structural names, scoped to
this module (`tests/_support/api_units_structural.json`).

## Results

The seven result classes, `RectangleBoundaryResult`, `RectangleBoundaryEdgesResult`,
`RectangleBoundaryGroundBandsResult`,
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
density is divided between two edges; refine `panels_per_edge` for the faces you use. For the
grounded bottom, [`solve_grounded_corner_rectangle_edges`](#grounded-corner-panels) adds
corner-power densities; none is offered for the open box. The grounded wall's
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

## Grounded corner panels

`solve_grounded_corner_rectangle_edges` has the grounded-bottom wall condition and the
edge-result record of `solve_grounded_rectangle_edges`, with a corner-power density
`p·u^(p−1)` (p = π/(2π − interior angle), 2/3 at a right-angled corner) on the first and
last panel of every edge and constant panels between them. Each edge has `panels_per_edge`
cubic subdivisions, the first and last four merged into the corner panels (n − 6 panels
per edge, at most 4096 panels). A conductor cluster at least its own extent away from the
side and top walls interpolates the smooth wall-image part of the kernel on one tensor box; a
closer cluster uses the wall-scaled boxes of the constant-panel solver (each conductor split
along x into boxes no wider than its wall distance, at most 256, as `wall_labels` does), with
every box pair's block centred on one centre of the whole cluster
([near the walls](#grounded-corner-panels-near-the-walls)). The internal gates are those of the constant-panel solvers
(1e-10, condition < 1e10) plus interpolation degree 24 against 20 and bottom quadrature of
order 16 against 32.

The corner panels fix the side faces of a thin strip (observed order 3.0 – 3.3 in the panel
count instead of 1), but the constant panels next to them keep a first-order error on the
wide faces (observed order 0.6 – 1.2). With `extrapolate=True`, the default, the solve is
therefore repeated at half and twice `panels_per_edge` (which is then a multiple of 4 in
32..256) and every capacitance, Gram and signed-integral entry is returned as
(value(n/2) − 18·value(n) + 32·value(2n)) / 15, which cancels the 1/n and 1/n⁴ terms of the
level error (`extrapolation_stages=3`, the default since 2026-12-07; see
[near the walls](#grounded-corner-panels-near-the-walls) for why). `extrapolation_stages=2`
returns 2·value(2n) − value(n) (`panels_per_edge` 16..256), the earlier default, bit for bit.
The combined record is checked again (symmetry, PSD, conservation, edge partition at 1e-10);
its `panel_count` is the finest solve's and the other gates report the largest over the
solves. `extrapolate=False` returns the single solve.

Against the stored volume references of the [edge-current study](../../../benchmarks/panel_edge_currents_volume.md),
on its microstrip and coupled-microstrip cases (35 µm strips, 28 face entries), with a
criterion committed before the results (openphysics-lab, grounded corner panel study,
2026-12-06):

| At `panels_per_edge` = 64 | Single solve | Two levels | Three levels (default) | Criterion |
|---|---|---|---|---|
| Face entries within the volume uncertainty U_vol | 27 of 28 | 28 of 28 (largest error/U_vol 0.48) | 28 of 28 (0.34) | all 28 |
| Largest relative error, wide faces; side faces | 2.0e-3; 1.5e-4 | 5.8e-4; 5.2e-4 | 6.8e-4; 3.0e-4 | — |
| Largest change of the face values, 64 → 128 | 1.1e-3 | 3.6e-4 | 1.5e-4 | 1e-3 |
| Capacitance against the finest volume level | — | 1.6e-6 (at 128) | 1.6e-6 (at 128) | 2e-5 |

The combination of two solves is not positive semidefinite by construction: where a
face Gram is nearly rank one (a signal between two ground strips: scaled smallest
eigenvalue about 1e-8), a coarse extrapolation can fall below the −1e-10 gate and is then
refused, not repaired (measured with two levels: 16 subdivisions refused; 32 and 64 pass;
single solves pass; with three levels, 32 passes on the six study cases). The extrapolation
was chosen after the single solve had failed that criterion and is disclosed as such;
first-order extrapolation over-corrects the side faces (1.5e-4 → 5.2e-4), still within every
criterion. The three-level columns are from the near-wall accuracy study (2026-12-07), which
checked these 28 entries again with the same criteria; its largest change from the two-level
values is 2.3e-4 of the entry. The pass is against those references on those two cases, not
a general accuracy statement. Time on a Linux x86_64 container (Python 3.13, NumPy 2.5):
about 8 s for the single strip and 15 s for the coupled pair at 64 with two levels (measured
before the speed changes below; three levels: see [solve time](#grounded-corner-solve-time)),
against about 0.4 s and 1 s for the constant-panel `solve_grounded_rectangle_edges` at 64.
A corner exponent holds only in a homogeneous exterior medium; dielectric-interface corners
and finite-metal diffusion are not modelled, and the grounded bottom's current is one
surface without a spatial split. Other solvers, their resolutions and defaults are unchanged.
`tests/galerkin/test_laplace_grounded_corner_field.py` checks the 28 entries against the
stored references (not rerun) with both combinations, each combination against its single
solves, the gates,
mirror symmetry, physical scale and the refusals.

### Grounded corner panels near the walls

Clusters closer to the side or top walls than their own extent, such as a grounded coplanar
line in a box four times its signal-to-ground width, were refused until wall-scaled boxes were
added; clusters away from the walls keep the one-box path, and their results are bit-for-bit
those of the earlier solver (checked on the microstrip and coupled microstrip at 16, 64 and 128
subdivisions). The near-wall path was evaluated against independent structured volume
references on four cases (grounded coplanar and coupled grounded coplanar lines with SIPI's
default boxes, a coupled microstrip in a 2 mm box and a microstrip 0.15 mm under the top wall;
88 face entries), with criteria committed before the results (openphysics-lab, grounded corner
wall-box study, 2026-12-06). With the three-level default (since 2026-12-07) it passes all of
them; the earlier two-level default failed one, and that result is kept below as the record.

| Criterion | Three levels (default) | Two levels (`extrapolation_stages=2`) |
|---|---|---|
| `\|G_64 − v\| ≤ U_vol`, every entry | pass, 88 of 88 (largest error/U_vol 0.37) | pass, 88 of 88 (0.62) |
| `\|G_128 − G_64\|/\|v\| ≤ 1e-3`, every entry | **pass**, 88 of 88 (largest 2.9e-4) | **fail**, 84 of 88: the bottom faces of the two ground strips of the coupled grounded coplanar line reach 1.03e-3 and 1.11e-3 (small entries, 4 % of U_vol) |
| `\|G_128 − L\|/\|v\| ≤ 1e-3` against the constant-panel limit, where it exists | pass, 28 of 28 (largest 2.0e-4) | pass, 28 of 28 (2.0e-4) |
| Capacitance at 128 against the finest volume level, within 2e-5 | pass (largest 9.5e-7) | pass (9.3e-7) |
| Closed checks at 64 and 128 within 1e-10 | pass (largest 5.2e-14) | pass (4.7e-14) |
| Clusters away from the walls | changed by at most 2.3e-4 of the entry, all earlier criteria still met | bit-for-bit unchanged |

Why the two-level default failed (openphysics-lab, grounded corner near-wall accuracy study,
2026-12-07, with its observations and decision rules committed before measuring): not the wall
boxes — one box over the cluster gives the same entries to 1e-13, and the same cluster in an
8 mm × 3 mm box clear of the walls fails by the same ratio — and not the interpolation degree.
On the bottom face of a ground strip next to a signal, 0.2 mm above the grounded bottom, the
single-solve values change by +0.23, +0.018, −0.0005, −0.0010 from 16 to 256 subdivisions: a
term that decays like 1/n⁴ with the opposite sign of the first-order one is still large at 64,
and 2·value(2n) − value(n) leaves about 1e-3 of such small entries; 71 % of the change sits in
the corner-panel spans next to the signal. The three-level combination removes that term. The
two-level study had no ground strips, so it could not show this.

So near the walls the default 64 subdivisions are within the volume uncertainty on every entry
and change by at most 2.9e-4 from 64 to 128; the constant panels at 128 differ from the corner
result by up to 1.1e-2 on the same cases. The near-wall path is slower than the constant panels
(about 1 s): see [solve time](#grounded-corner-solve-time). A cluster that would need more than
256 boxes is refused.

### Grounded corner solve time

The extrapolation levels reuse one set of smooth image kernels (their grids depend on the
conductors' extent, not on the subdivision), the kernel evaluates its vertical cosines once per
call, both Gauss orders of the constant half-space matrices are formed in one pass, near pairs
whose constant-panel values the corner integrals replace are no longer computed, and
`math.fsum` receives Python floats. Every operation that reaches the result is unchanged: on
SIPI's four `/12` default inputs every array and scalar of the result is bit-for-bit that of the
previous solver. One consequence: the skipped near-pair formula's own convergence refusal no
longer runs on the corner path; those entries are computed and checked by the corner integrals.

Measured on a Linux x86_64 container (4 CPUs, Python 3.12, NumPy 2.5.4, SciPy 1.18.1), median
of three runs alternating with the previous solver, one solve at 64 with two levels (the
default when this was measured; extrapolated to 128):

| Input | Before | After | Ratio | Peak memory |
|---|---|---|---|---|
| microstrip, 2 mm box (one box) | 7.35 s | 4.21 s | 0.57 | 1.05× |
| coupled microstrip, 2 mm box (2 wall boxes) | 17.27 s | 9.80 s | 0.57 | 1.12× |
| grounded coplanar, v1 default box (3 wall boxes) | 40.43 s | 24.40 s | 0.60 | 1.16× |
| grounded coplanar, 16 mm box (one box) | 21.56 s | 15.70 s | 0.73 | 1.08× |

The goal committed before these measurements, at most 0.5 times the previous time on each of
the microstrip, the coupled microstrip and the 16 mm grounded coplanar line, was **not met**
(the v1-box grounded coplanar line, SIPI's timing input, was measured afterwards); the
bit-identity and memory (≤ 1.25×) criteria were met. Most of the remaining time is in the half-space pair integrals, which cannot
be shortened further without changing the result's bits in one thread.

The three-level default adds a solve at n/2; the cached smooth kernels serve it too. Measured on
a Linux x86_64 container (4 CPUs, Python 3.13, NumPy 2.5.3, SciPy 1.18.1), each solve in its own
process, the two combinations alternating, median of three, one solve at 64 (openphysics-lab,
grounded corner near-wall accuracy study, 2026-12-07):

| Input | Three levels (default) | Two levels | Ratio |
|---|---|---|---|
| microstrip, 6 mm × 3 mm box (one box) | 5.0 s | 4.6 s | 1.09 |
| coupled microstrip, 6 mm × 3 mm box (one box) | 11.9 s | 10.3 s | 1.15 |
| coupled microstrip, 2 mm box (2 wall boxes) | 14.1 s | 12.3 s | 1.15 |
| microstrip 0.15 mm under the top wall (3 wall boxes) | 7.8 s | 7.6 s | 1.04 |
| grounded coplanar, SIPI v1 default box (3 wall boxes) | 26.4 s | 22.7 s | 1.16 |
| coupled grounded coplanar, SIPI v1 default box (4 wall boxes) | 45.3 s | 42.0 s | 1.08 |

### Worker threads

`OPENPHYSICS_GALERKIN_THREADS` (an integer 1 to 64, or `auto` for the CPUs the process may use;
unset means 1) lets the corner solves run independent pieces of their assembly on worker threads:
the 128-row blocks of the constant half-space matrices, the 512-pair chunks of the near constant
pairs, the two interpolation degrees, the two ground-series orders and the side-wall image terms
of the smooth kernel. Each piece runs the operations it runs in one thread and the results are
combined in the same order, so every result is bit-for-bit the same at any thread count (checked
at 1, 2, 4 and 8 threads, two and three levels, on SIPI's four timing inputs: 68 arrays each).
An invalid value is refused with `ValueError`. WebAssembly builds such as Pyodide, and a process
that cannot start a thread, run serially. The default is unchanged: one thread.

Measured on a Linux x86_64 container (4 CPUs, Python 3.12, NumPy 2.5.4), one solve with the
defaults (64, three levels), median of three runs alternating with the previous solver:

| Input | Previous solver | 1 thread | 4 threads | Peak memory, 4 threads |
|---|---|---|---|---|
| microstrip, 2 mm box (one box) | 5.16 s | 5.20 s (1.01) | 3.77 s (0.73) | 1.80× |
| coupled microstrip, 2 mm box (2 wall boxes) | 14.11 s | 14.20 s (1.01) | 10.78 s (0.76) | 1.79× |
| grounded coplanar, SIPI v1 default box (3 wall boxes) | 27.27 s | 27.35 s (1.00) | 19.44 s (0.71) | 1.50× |

The criteria committed before these measurements were met for bit identity and for one thread
(at most 1.05 times), and **not met** at four threads: the time goal was at most 0.6 times and
the memory limit 1.5 times. Most of the remaining time (power-panel pairs, the exact `math.fsum`
residual sums) is Python-level work that threads do not shorten.

## Ground-plane bands

`solve_grounded_rectangle_ground_bands(polygons, *, box_size, ground_breaks, ...)` and
`solve_grounded_corner_rectangle_ground_bands(polygons, *, box_size, ground_breaks, ...)` take the
arguments and defaults of `solve_grounded_rectangle_edges` and
`solve_grounded_corner_rectangle_edges`, plus `ground_breaks`. They return
`RectangleBoundaryGroundBandsResult`:

| Field | Meaning |
|---|---|
| `edges` | the edges result of the same arguments, bit for bit |
| `band_starts`, `band_ends` | each band's x extent in m, left to right, covering [0, width] |
| `band_current_gram` | (bands, n, n): the integral over the band of j_i j_j dx, 1/m, for unit current on conductor i (the whole-bottom entry of `edges.whole.current_gram`, split) |
| `band_current_integrals` | (bands, n): the integral of j_i over the band; each conductor's bands sum to −1 |
| `band_partition_error`, `band_refinement_error` | the measured band-sum residual against the whole bottom and the band change between the solver's Fourier/quadrature levels |

The bottom's current density is the solver's own Neumann cosine series, the one its whole-bottom
Gram already sums by Parseval; each band integrates it in closed form, so no approximation is added
and the bands sum to the whole bottom up to rounding (checked at 1e-12). Each band is checked against
the coarser series the solver already compares (1e-10 of the band's own scale), for symmetry and
positive semidefiniteness; the corner variant combines each level's bands with the same weights as
the edges result. A failure raises `ValueError`. The band computation adds about 8–18 % to the
default corner solve of a microstrip (measured, Linux; single timings vary by about ±10 %).

Volume comparison (openphysics-lab study "ground-plane bands", 2026-12-08, criteria fixed before any
result): a microstrip and a coupled microstrip (strips 0.3 mm wide, 35 µm thick, 0.2 mm over the
bottom, box 6 mm × 3 mm), bands at the strip edges and h, 3h beyond them, against a graded quadratic
volume solve over three levels. All 34 band Gram entries of the corner solver at 64 lie within the
reference's own uncertainty; the largest difference is 3.4e-4 of the band's sqrt(G_ii G_jj), and the
band currents within 2.0e-5. Constant panels at 128 agree with the corner solver to 2e-7. The
pre-registered verdict is **withheld**: the volume reference did not meet its own pre-registered
self-checks at 1e-6 (its band currents sum to −1 only within 1.6e-5, and mirror bands differ by
1.1e-5), so these numbers are a measured agreement on two cases, not a pass.

### Both planes of the two-ground rectangle

`solve_two_ground_rectangle_ground_bands(polygons, *, box_size, ground_breaks, ...)` and
`solve_two_ground_corner_rectangle_ground_bands(polygons, *, box_size, ground_breaks, ...)` split the
bottom and the top plane at the same `ground_breaks` and return `TwoGroundRectangleGroundBandsResult`:
the fields above, with `edges` the two-ground edges result of the same arguments, bit for bit, and a
leading plane axis on `band_current_gram` (2, bands, n, n) and `band_current_integrals` (2, bands, n),
plane 0 the bottom and 1 the top. The checks are those above, per plane, against that plane's whole
entry of `edges.whole.current_gram`.

- Constant panels: the whole planes are integrated in physical space (strip Poisson kernel with
  side-wall images, Gauss 16 against 12 on x intervals sized to the distance from the sources). Each
  band uses the same density and rules on intervals at two thirds of that size (fraction 0.5 instead
  of 0.75) with the band breaks added, so a small band far from the conductors also meets the 1e-10
  check on its own scale.
- Corner panels: each plane's order-32 cosine coefficients, the ones the whole-plane Gram sums by
  Parseval, are integrated over each band in closed form and checked against order 16 and half of
  `ground_modes`. `ground_modes` defaults to 512 here (256 for the edges solver): with 256 a band's
  value changed by 1e-7 of its scale between 128 and 256 modes for a strip 0.2 mm over the bottom of
  a 6 mm box, and the check refuses that; with 512 the change was 3e-14.

The open box (`solve_open_rectangle*`) has no grounded plane, so it has no ground bands. Volume
comparison: openphysics-lab study "ground bands of the two-ground planes" (2026-12-09), criteria fixed
before any result.

## Validation

`tests/galerkin/test_panel_electrostatics.py` runs the thirteen fast solvers through the
public function and the internal solver on the same inputs and requires every array
of the results to be equal byte for byte. For all sixteen solvers it checks that the
internal solver receives the caller's own `polygons`, width, height and counts (the
same objects), and that the defaults match. The three harmonic corner solvers take
about 27 s each at their smallest admitted size, so their numerical results are not
run twice there; their own tests, linked above, run them. The physics validation is
the internal solvers' and is not repeated.
