# Panel edge currents against a volume solution: plan and pass criterion

Everything above [Results](#results) was committed before the study was run. It states what is compared, how the
volume reference and its uncertainty are obtained, and what difference counts as agreement.
The results are added below the plan in a later commit; the plan is not edited afterwards
except to mark deviations, each with its reason.

## Question

`galerkin.panel_electrostatics` returns each conductor's current Gram split over its straight
edges (`edge_current_gram`, 1/m) for three wall conditions. Their tests are closed relations
and comparisons between the three panel kernels. This study compares the per-edge values with
a volume (Laplace) solution of the same cross-section, which shares no code with the panel
solvers, and answers whether an earlier difference of about 10 % between per-face shares of a
linear (P1) volume solve and the panel values was the P1 solve's corner convergence.

## Quantity

For conductor voltages one at a time the volume solution gives the surface charge density on
each conductor face, sigma = -dphi/dn. With the capacitance matrix C from the stored energy,
s_i = sum_k sigma_k (C^-1)_ki is the density for unit charge on conductor i (for the open box:
on signal i with the grounds at zero potential), which is the panel solvers' unit-current
normalization. The compared values are G_face[i, j] = integral over the face of s_i s_j dl:
the diagonal entries, and for coupled conductors the mutual entry.

At a right-angled metal corner sigma behaves as r^(-1/3), so sigma^2 as r^(-2/3): integrable,
but a direct sum over the boundary of a finite-element solution converges slowly.

## Volume reference

1. **Primary: structured grid.** Quadratic quadrilateral elements (scikit-fem, a third-party
   package) on a tensor-product grid whose lines are graded geometrically toward every
   conductor corner coordinate, down to a smallest cell r0. Levels refine the grading ratio
   (1, 2, 4, ... lines per octave), with r0 fixed.
2. **Corner tail.** On each face F(rho) is the integral of s_i s_j over the face without the
   two end pieces of length rho. The corner series (exponents -1/3, 1/3, 1 of r in sigma)
   gives F(rho) = F0 - a rho^(1/3) - b rho - c rho^(5/3). F0 is fitted by least squares over
   rho in a window where the grid resolves the field. The estimate is F0.
3. **Level extrapolation.** With F0 at three successive levels, the observed order
   p = log2((v1 - v2)/(v2 - v3)) and the Richardson limit v = v3 + (v3 - v2)/(2^p - 1) are
   reported. If the three values are not monotone or p is outside [0.5, 6], no limit is taken:
   v = v3.
4. **Uncertainty U_vol** of a face value: the sum of
   - |v - v3| if a limit was taken, else |v3 - v2|;
   - the spread (max - min) of F0 at the finest level over the fit windows and term counts
     listed in the script (at least four combinations).
5. **Cross-check: unstructured triangles.** Quadratic triangles on a mesh graded toward the
   corners with the algebraic law h (d/L)^(1 - alpha/2), alpha = 2/3 (the law of
   `meshine.shapes.corner_graded`, from the branch that adds it), with the same tail fit. Its
   values and their change between its two finest meshes are reported next to the primary
   reference. It does not enter the pass criterion; a disagreement beyond the two
   uncertainties is reported as a finding.
6. Checks of the reference itself, reported per case: capacitance against the panel value;
   each face's integrated s_i summed over a conductor against 1; mirror-symmetric faces.

## Cases

Strip thickness 35 um throughout.

| Case | Solver | Section |
|---|---|---|
| microstrip | `solve_grounded_rectangle_edges` | strip 0.3 mm, 0.2 mm above the bottom, box 6 mm x 3 mm |
| coupled microstrip | `solve_grounded_rectangle_edges` | two such strips 0.2 mm apart, same box |
| coplanar, open box | `solve_open_rectangle_edges` | signal 0.2 mm between two 0.3 mm grounds, gaps 0.2 mm, box 4 mm x 2 mm, mid-height |
| stripline | `solve_two_ground_rectangle_edges` | strip 0.3 mm centred between planes 0.5 mm apart, box 6 mm wide |

## Pass criterion

For every compared entry, with g64 and g128 the panel values at 64 and 128 panels per edge:

    |g128 - v| <= U_vol + |g128 - g64|

The table also gives each side separately, so that it shows which error dominates: the panel
resolution (|g128 - g64|, and the panel values at 256 for the trend) or the reference (U_vol).
An entry that fails is reported as it is; no solver code is changed in this study.

## P1 question

The same sections are solved with linear triangles on uniform meshes of edge length t/2, t/4
and t/8 (t the strip thickness), and the per-face shares G_face / sum of faces are compared
with the reference, summed directly over the boundary as a plain post-processing would.
The answer is "yes, corner convergence" if those shares differ from the reference by several
per cent at these sizes and the difference shrinks with the mesh.

## Seen before this plan was written

A prototype on the single microstrip (quadratic triangles, algebraic grading, direct sum and a
pointwise tail fit) had been run: the direct sums of the bottom face were 881, 967, 1030 and
1048 1/m on four meshes against a panel value of 1068 (128 panels), and tail-fitted values
were within about 0.5 % of the panel values with a scatter of about 1 % between fit windows.
The capacitance agreed to 7e-7. No structured-grid result and no other case had been seen.

## Results

Run on 2026-11-29 with `benchmarks/benchmark_panel_edge_currents.py` at its defaults (Linux,
4 logical CPUs, Python 3.12.3, NumPy 2.5.4, SciPy 1.18.1, scikit-fem 12.0.2; checkout f94ae68 with
the script and this file's results uncommitted; meshine from the branch that adds
`shapes.corner_graded`, on the import path). The full tables are at the end.

### Pass criterion

All 44 compared entries pass |g128 - v| <= U_vol + |g128 - g64|: 4 of the microstrip, 24 of the
coupled microstrip (both conductors' faces, self and mutual), 12 of the open box (signal and
both grounds) and 4 of the stripline. The largest ratio of the left side to the right side is
0.81. No defect was found in the panel solvers.

| Case | Entries | abs(g128 − v)/v | abs(g128 − g64)/v | U_vol/v | Volume order | abs(panel limit − v)/v | Panel order |
|---|---|---|---|---|---|---|---|
| microstrip | 4 | 2.5e-3 – 6.5e-3 | 2.4e-3 – 6.9e-3 | 1.3e-3 – 4.5e-3 | 1.85 – 1.92 | 2.2e-5 – 7.5e-5 | 0.96 – 1.05 |
| coupled microstrip | 24 | 1.3e-5 – 6.7e-3 | 1.7e-4 – 7.1e-3 | 1.0e-3 – 5.4e-3 | 1.31 – 2.36 (23 of 24) | 4.6e-6 – 4.0e-4 | 0.92 – 1.49 |
| coplanar, open box | 12 | 3.5e-3 – 6.6e-3 | 3.0e-3 – 7.0e-3 | 1.1e-3 – 3.7e-3 | 1.73 – 2.00 | not available | not available |
| stripline (two grounds) | 4 | 2.7e-3 – 6.5e-3 | 2.8e-3 – 6.9e-3 | 1.2e-3 – 2.1e-3 | 1.91 – 2.11 | 7.8e-5 – 1.9e-4 | 0.97 – 1.05 |

"Panel limit" is the Richardson limit of the panel values at 64, 128 and 256 panels per edge
with their observed order. It is not part of the criterion; it is the sharper statement.

### Which error dominates

The panel resolution. At 128 panels per edge the faces differ from the volume reference by
2.5e-3 (wide faces towards a ground) to 6.7e-3 (the 35 um side faces), and that difference is
the panels' own remaining error: it equals the change from 64 to 128 panels to within the
reference uncertainty, the panel values converge at first order (0.92 to 1.05 for every entry
but the bottom-face mutual entry of the coupled pair, whose changes are 2e-4 and smaller), and
their limit agrees with the volume reference to 4.6e-6 – 4.0e-4, below U_vol (1.0e-3 – 5.4e-3)
everywhere. The side faces converge from above and the wide faces from below, so face shares
at a finite panel count are biased towards the side faces by about half a per cent at 128.

The reference uncertainty is the level step (2.0e-4 – 1.9e-3 of the value) plus the spread over
fit windows and term counts (8e-5 – 4.8e-3; largest on the wide faces, where the window reaches
furthest from the corner). The capacitance of the finest level agrees with the panel value to
1.7e-6 (microstrip), 1.4e-6 (coupled), 2.0e-6 (open box) and 4.3e-7 (stripline). The integrated
unit-charge density summed directly over a conductor's faces is 0.99933 – 0.99948 instead of 1
(the direct sum misses part of each corner), and mirror-symmetric faces of the reference agree
to 4e-5 – 4e-4 (the triangles' diagonals break the mirror symmetry of the grid).

### Cross-check on unstructured triangles

The algebraically graded meshes (`meshine.shapes.corner_graded`, alpha = 2/3, length 0.2 mm)
do not reach the reference's accuracy at the sizes run, and their values still move:

| Microstrip face | Reference | Triangles, h = 50, 25, 12.5 um (F0) | Direct sums on the same meshes |
|---|---|---|---|
| bottom | 1070.82 | 994.9, 1075.8, 1072.3 | 967.1, 1029.5, 1047.7 |
| right | 399.72 | 318.5, 368.4, 395.9 | 314.8, 358.8, 378.4 |
| top | 389.33 | 357.8, 389.5, 390.2 | 338.4, 364.1, 376.3 |
| left | 399.73 | 321.8, 384.8, 394.8 | 318.1, 369.2, 378.2 |

At 913 326 unknowns (152 s, most of it mesh generation) the wide faces are within 1.4e-3 and
2.1e-3 of the reference and the 35 um side faces are 1.0e-2 and 1.2e-2 below it, still rising.
The shortest edge of that mesh is 2.4e-8 m, against 3.5e-11 m of the structured grid and a
fit window that starts at 3.5e-9 m on the side faces: the triangulation's resolution limit near
a point (1e-6 of the domain extent, 6e-9 m here) is what stops it. On the other three cases the
two default sizes (50 and 25 um) leave the triangles 9e-4 – 8.4e-2 from the reference with
changes of 3e-3 – 1.6e-1 between the two meshes, so they neither confirm nor contradict it
beyond that. The capacitance of the 12.5 um mesh agrees with the panel value to 5.4e-7. This is
reported as a finding about the cross-check, not about the panel solvers: the unstructured
meshes are consistent with the reference in direction and within their own change, and would
need a finer corner resolution than the triangulation allows to test it at 1e-3.

### P1 question

Yes: a difference of about 10 % in per-face shares is what linear elements give at ordinary
mesh sizes, and it is corner convergence. With cells of t/2, t/4 and t/8 near the conductors
(t = 35 um) and a direct boundary sum, the shares of the signal conductor's faces are, relative
to the reference:

| Case | Wide face towards the ground (bottom) | Side faces | Capacitance |
|---|---|---|---|
| microstrip | +24.7 %, +17.3 %, +12.4 % | −38 % and −26 %, −27 % and −17 %, −20 % and −12 % | +1.06 %, +0.47 %, +0.23 % |
| coupled microstrip | +24.3 %, +17.0 %, +12.2 % | −36 % and −25 %, −26 % and −17 %, −19 % and −12 % | +1.26 %, +0.53 %, +0.24 % |
| coplanar, open box | +13.1 %, +8.5 %, +5.8 % | −16 % and −17 %, −11 %, −7.4 % | +1.97 %, +0.80 %, +0.35 % |
| stripline | +17.3 %, +12.1 %, +8.6 % | −30.8 %, −21.4 %, −15.2 % | +1.17 %, +0.49 %, +0.22 % |

The share errors shrink by a factor of about 0.7 per halving of the cell (order about 0.5),
while the capacitance of the same solutions is already within 0.2 – 2 %: a P1 solve whose
capacitance looks converged still moves several per cent of the squared current from the side
faces to the wide faces. The two side faces of one strip differ on these grids because the
triangles' diagonals are not mirror symmetric. The panel shares at 128 panels per edge are
within 0.6 % of the reference (0.4725 against 0.4739 for the microstrip's bottom face), and the
quadratic direct sums on the corner-graded structured grid within 0.16 %.

Not established: that the earlier 10 % observation used meshes and a boundary sum like these.
Its mesh and post-processing were not reproduced; the statement is that P1 at these sizes
produces differences of that size and sign on every section here.

### Deviations from the plan

- **Triangles, not quadrilaterals, on the structured grid.** Each grid cell is split into two
  quadratic triangles. scikit-fem's quadrilateral map is inverted by a Newton iteration with an
  absolute tolerance of 1e-12, which does not converge for cells of 3.5e-11 m at coordinates of
  3e-3 m; the triangles' affine maps need no iteration. Same grid lines, same polynomial degree.
- **No 256-panel value for the open box.** Three conductors with 256 panels per edge are 3072
  panels, above the solvers' limit of 2048, so the panel limit and order are not available for
  that case. The criterion needs only 64 and 128.
- **P1 grids are uniform near the conductors only.** Cells have the stated size within 0.1 mm
  of a conductor edge coordinate and grow by a factor 1.2 per cell beyond, on a tensor grid
  without corner grading. A uniform mesh of the whole box at t/8 would have about two million
  triangles and would not change the corner resolution.
- **A third triangle mesh** (12.5 um) was run for the microstrip only, after the first two
  showed the cross-check was not converged.
- **Fit settings**, fixed before the four-case run: windows (rho / face length) [1e-4, 1e-1],
  [1e-3, 1e-1], [1e-4, 3e-2], [1e-3, 2e-1], [1e-5, 1e-1], each with three and four terms after
  F0 (the plan's three, and rho^(7/3) added); the reported F0 is the first window with four
  terms; r0 = 1e-6 of the strip thickness; levels 1, 2 and 4 grid lines per octave. The single
  microstrip had been run once with these settings before the other cases.

### Cost

Structured reference at 1, 2 and 4 lines per octave: 34 258 / 129 930 / 505 786 unknowns in
0.5 / 4 / 37 s (microstrip), up to 1 271 226 unknowns in 133 s (open box). Panel solves: 0.4 –
1.0 s at 64 and 0.9 – 2.5 s at 128 panels per edge.

### Tables

"Volume levels" are F0 at 1, 2 and 4 grid lines per octave; entries are (i, j) of the
unit-current basis; values in 1/m.

### microstrip

Capacitance per permittivity: panel (128) 3.8808087; structured levels 3.8821951, 3.8809039, 3.8808152.
Structured unknowns [34258, 129930, 505786], seconds 0, 4, 37.

| Conductor, face, entry | Volume levels (F0) | Order | Reference v | U_vol (step + spread) | Panel 64 | 128 | 256 | Panel limit (order) | abs(g128 − g64)/v | abs(g128 − v)/v | U_vol/v | Pass | abs(panel limit − v)/v | Triangles (F0) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 bottom (0, 0) | 1054.24, 1066.43, 1069.66 | 1.92 | 1070.82 | 1.7 (1.2 + 0.59) | 1065.66 | 1068.18 | 1069.46 | 1070.79 (0.974) | 2.4e-03 | 2.5e-03 | 1.6e-03 | yes | 2.2e-05 | 994.853, 1075.78 |
| 0 right (0, 0) | 393.236, 397.999, 399.262 | 1.91 | 399.718 | 0.5 (0.46 + 0.046) | 405.094 | 402.324 | 400.989 | 399.748 (1.05) | 6.9e-03 | 6.5e-03 | 1.3e-03 | yes | 7.5e-05 | 318.547, 368.408 |
| 0 top (0, 0) | 381.038, 387.05, 388.705 | 1.86 | 389.333 | 1.8 (0.63 + 1.1) | 386.359 | 387.797 | 388.537 | 389.321 (0.959) | 3.7e-03 | 3.9e-03 | 4.5e-03 | yes | 2.9e-05 | 357.794, 389.496 |
| 0 left (0, 0) | 393.66, 398.054, 399.269 | 1.85 | 399.734 | 0.51 (0.46 + 0.046) | 405.094 | 402.324 | 400.989 | 399.748 (1.05) | 6.9e-03 | 6.5e-03 | 1.3e-03 | yes | 3.5e-05 | 321.775, 384.787 |

Shares of conductor 0's faces (face / sum of its four faces), direct boundary sums:

| Face | Reference | Panel 128 | P1 h = 17.5 µm | P1 h = 8.75 µm | P1 h = 4.38 µm | quadratic, level 1 | quadratic, level 2 | quadratic, level 4 |
|---|---|---|---|---|---|---|---|---|
| bottom | 0.4739 | 0.4725 | 0.5908 | 0.5558 | 0.5326 | 0.4749 | 0.4746 | 0.4745 |
| right | 0.1769 | 0.1780 | 0.1101 | 0.1289 | 0.1420 | 0.1767 | 0.1766 | 0.1766 |
| top | 0.1723 | 0.1715 | 0.1676 | 0.1689 | 0.1695 | 0.1714 | 0.1720 | 0.1722 |
| left | 0.1769 | 0.1780 | 0.1315 | 0.1465 | 0.1559 | 0.1770 | 0.1767 | 0.1767 |

### coupled microstrip

Capacitance per permittivity: panel (128) 4.1154426; structured levels 4.1166519, 4.1155279, 4.1154485.
Structured unknowns [62213, 232777, 905577], seconds 1, 8, 86.

| Conductor, face, entry | Volume levels (F0) | Order | Reference v | U_vol (step + spread) | Panel 64 | 128 | 256 | Panel limit (order) | abs(g128 − g64)/v | abs(g128 − v)/v | U_vol/v | Pass | abs(panel limit − v)/v | Triangles (F0) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 bottom (0, 0) | 1043.64, 1055.88, 1059.12 | 1.92 | 1060.28 | 1.8 (1.2 + 0.6) | 1055.1 | 1057.63 | 1058.92 | 1060.26 (0.973) | 2.4e-03 | 2.5e-03 | 1.7e-03 | yes | 2.2e-05 | 989.524, 1062.01 |
| 0 bottom (0, 1) | 108.29, 108.21, 108.232 | — | 108.232 | 0.13 (0.022 + 0.11) | 108.214 | 108.233 | 108.24 | 108.244 (1.49) | 1.7e-04 | 1.3e-05 | 1.2e-03 | yes | 1.1e-04 | 108.031, 107.672 |
| 0 bottom (1, 1) | 27.4885, 27.6086, 27.6397 | 1.95 | 27.6505 | 0.14 (0.011 + 0.13) | 27.503 | 27.5741 | 27.6116 | 27.6537 (0.921) | 2.6e-03 | 2.8e-03 | 5.2e-03 | yes | 1.1e-04 | 25.4605, 27.677 |
| 0 right (0, 0) | 415.116, 420.381, 421.723 | 1.97 | 422.181 | 0.51 (0.46 + 0.048) | 427.843 | 424.937 | 423.536 | 422.234 (1.05) | 6.9e-03 | 6.5e-03 | 1.2e-03 | yes | 1.2e-04 | 340.906, 396.781 |
| 0 right (0, 1) | -124.435, -125.753, -126.105 | 1.91 | -126.232 | 0.14 (0.13 + 0.013) | -127.724 | -126.956 | -126.586 | -126.242 (1.05) | 6.1e-03 | 5.7e-03 | 1.1e-03 | yes | 7.5e-05 | -103.811, -121.564 |
| 0 right (1, 1) | 41.181, 41.5541, 41.6595 | 1.82 | 41.701 | 0.045 (0.042 + 0.0034) | 42.1864 | 41.935 | 41.8141 | 41.7022 (1.06) | 6.0e-03 | 5.6e-03 | 1.1e-03 | yes | 2.8e-05 | 34.1222, 40.7196 |
| 0 top (0, 0) | 388.27, 394.396, 396.084 | 1.86 | 396.726 | 1.8 (0.64 + 1.1) | 393.68 | 395.153 | 395.911 | 396.715 (0.958) | 3.7e-03 | 4.0e-03 | 4.5e-03 | yes | 3.0e-05 | 361.61, 401.758 |
| 0 top (0, 1) | -70.0754, -70.8664, -71.1306 | 1.58 | -71.2631 | 0.14 (0.13 + 0.0061) | -70.7215 | -70.9699 | -71.0981 | -71.2347 (0.955) | 3.5e-03 | 4.1e-03 | 1.9e-03 | yes | 4.0e-04 | -64.5739, -74.9226 |
| 0 top (1, 1) | 33.4863, 33.8859, 34.0174 | 1.6 | 34.082 | 0.068 (0.065 + 0.0035) | 33.7659 | 33.9107 | 33.9869 | 34.0713 (0.927) | 4.2e-03 | 5.0e-03 | 2.0e-03 | yes | 3.1e-04 | 30.2176, 35.4676 |
| 0 left (0, 0) | 384.258, 388.473, 389.654 | 1.83 | 390.114 | 0.51 (0.46 + 0.045) | 395.339 | 392.635 | 391.333 | 390.121 (1.05) | 6.9e-03 | 6.5e-03 | 1.3e-03 | yes | 1.7e-05 | 334.201, 370.198 |
| 0 left (0, 1) | 60.2259, 60.8415, 61.0215 | 1.77 | 61.0959 | 0.081 (0.074 + 0.0071) | 61.9143 | 61.4891 | 61.2843 | 61.094 (1.05) | 7.0e-03 | 6.4e-03 | 1.3e-03 | yes | 3.0e-05 | 52.3404, 58.1034 |
| 0 left (1, 1) | 9.64344, 9.73609, 9.76436 | 1.71 | 9.77678 | 0.014 (0.012 + 0.0011) | 9.91042 | 9.84069 | 9.80713 | 9.77598 (1.05) | 7.1e-03 | 6.5e-03 | 1.4e-03 | yes | 8.1e-05 | 8.34557, 9.30428 |
| 1 bottom (0, 0) | 27.5613, 27.618, 27.6409 | 1.31 | 27.6564 | 0.15 (0.016 + 0.13) | 27.503 | 27.5741 | 27.6116 | 27.6537 (0.921) | 2.6e-03 | 3.0e-03 | 5.4e-03 | yes | 9.9e-05 | 25.918, 27.6813 |
| 1 bottom (0, 1) | 107.635, 108.126, 108.221 | 2.36 | 108.244 | 0.14 (0.023 + 0.11) | 108.214 | 108.233 | 108.24 | 108.244 (1.49) | 1.7e-04 | 1.0e-04 | 1.3e-03 | yes | 4.6e-06 | 109.481, 107.629 |
| 1 bottom (1, 1) | 1043.75, 1055.9, 1059.12 | 1.91 | 1060.29 | 1.8 (1.2 + 0.6) | 1055.1 | 1057.63 | 1058.92 | 1060.26 (0.973) | 2.4e-03 | 2.5e-03 | 1.7e-03 | yes | 2.6e-05 | 1003.95, 1062.17 |
| 1 right (0, 0) | 9.61856, 9.73288, 9.76395 | 1.88 | 9.77555 | 0.013 (0.012 + 0.0011) | 9.91042 | 9.84069 | 9.80713 | 9.77598 (1.05) | 7.1e-03 | 6.7e-03 | 1.3e-03 | yes | 4.4e-05 | 7.73119, 9.04762 |
| 1 right (0, 1) | 60.1127, 60.8269, 61.0197 | 1.89 | 61.0909 | 0.078 (0.071 + 0.0071) | 61.9143 | 61.4891 | 61.2843 | 61.094 (1.05) | 7.0e-03 | 6.5e-03 | 1.3e-03 | yes | 5.1e-05 | 48.9888, 56.5579 |
| 1 right (1, 1) | 383.847, 388.42, 389.647 | 1.9 | 390.098 | 0.5 (0.45 + 0.045) | 395.339 | 392.635 | 391.333 | 390.121 (1.05) | 6.9e-03 | 6.5e-03 | 1.3e-03 | yes | 5.9e-05 | 315.984, 360.529 |
| 1 top (0, 0) | 33.206, 33.8492, 34.0127 | 1.98 | 34.0685 | 0.059 (0.056 + 0.0035) | 33.7659 | 33.9107 | 33.9869 | 34.0713 (0.927) | 4.3e-03 | 4.6e-03 | 1.7e-03 | yes | 8.4e-05 | 34.0027, 33.5283 |
| 1 top (0, 1) | -69.3048, -70.7661, -71.1178 | 2.05 | -71.2293 | 0.12 (0.11 + 0.0061) | -70.7215 | -70.9699 | -71.0981 | -71.2347 (0.955) | 3.5e-03 | 3.6e-03 | 1.7e-03 | yes | 7.6e-05 | -72.9473, -69.6448 |
| 1 top (1, 1) | 388.148, 394.381, 396.082 | 1.87 | 396.722 | 1.8 (0.64 + 1.1) | 393.68 | 395.153 | 395.911 | 396.715 (0.958) | 3.7e-03 | 4.0e-03 | 4.5e-03 | yes | 1.8e-05 | 385.18, 396.01 |
| 1 left (0, 0) | 41.1001, 41.5436, 41.6582 | 1.95 | 41.6981 | 0.043 (0.04 + 0.0034) | 42.1864 | 41.935 | 41.8141 | 41.7022 (1.06) | 6.0e-03 | 5.7e-03 | 1.0e-03 | yes | 9.9e-05 | 33.65, 39.0209 |
| 1 left (0, 1) | -124.332, -125.74, -126.103 | 1.96 | -126.229 | 0.14 (0.13 + 0.013) | -127.724 | -126.956 | -126.586 | -126.242 (1.05) | 6.1e-03 | 5.8e-03 | 1.1e-03 | yes | 1.0e-04 | -102.513, -117.643 |
| 1 left (1, 1) | 415.532, 420.435, 421.73 | 1.92 | 422.194 | 0.51 (0.46 + 0.048) | 427.843 | 424.937 | 423.536 | 422.234 (1.05) | 6.9e-03 | 6.5e-03 | 1.2e-03 | yes | 9.5e-05 | 336.741, 387.87 |

Shares of conductor 0's faces (face / sum of its four faces), direct boundary sums:

| Face | Reference | Panel 128 | P1 h = 17.5 µm | P1 h = 8.75 µm | P1 h = 4.38 µm | quadratic, level 1 | quadratic, level 2 | quadratic, level 4 |
|---|---|---|---|---|---|---|---|---|
| bottom | 0.4672 | 0.4658 | 0.5808 | 0.5467 | 0.5241 | 0.4682 | 0.4679 | 0.4678 |
| right | 0.1860 | 0.1872 | 0.1186 | 0.1376 | 0.1508 | 0.1858 | 0.1858 | 0.1858 |
| top | 0.1748 | 0.1740 | 0.1721 | 0.1728 | 0.1731 | 0.1740 | 0.1746 | 0.1747 |
| left | 0.1719 | 0.1729 | 0.1284 | 0.1429 | 0.1520 | 0.1720 | 0.1718 | 0.1717 |

### coplanar, open box

Capacitance per permittivity: panel (128) 2.8614665; structured levels 2.8626387, 2.8615508, 2.8614722.
Structured unknowns [87486, 328082, 1271226], seconds 2, 11, 133.

| Conductor, face, entry | Volume levels (F0) | Order | Reference v | U_vol (step + spread) | Panel 64 | 128 | 256 | Panel limit (order) | abs(g128 − g64)/v | abs(g128 − v)/v | U_vol/v | Pass | abs(panel limit − v)/v | Triangles (F0) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 bottom (0, 0) | 892.101, 903.729, 907.24 | 1.73 | 908.758 | 2.2 (1.5 + 0.71) | 902.853 | 905.585 | — | — (—) | 3.0e-03 | 3.5e-03 | 2.4e-03 | yes | — | 874.023, 900.944 |
| 0 right (0, 0) | 701.246, 709.497, 711.656 | 1.93 | 712.421 | 0.84 (0.76 + 0.078) | 718.628 | 715.412 | — | — (—) | 4.5e-03 | 4.2e-03 | 1.2e-03 | yes | — | 576.932, 672.36 |
| 0 top (0, 0) | 892.101, 903.729, 907.24 | 1.73 | 908.758 | 2.2 (1.5 + 0.71) | 902.853 | 905.585 | — | — (—) | 3.0e-03 | 3.5e-03 | 2.4e-03 | yes | — | 784.824, 890.063 |
| 0 left (0, 0) | 701.246, 709.497, 711.656 | 1.93 | 712.421 | 0.84 (0.76 + 0.078) | 718.628 | 715.412 | — | — (—) | 4.5e-03 | 4.2e-03 | 1.2e-03 | yes | — | 574.627, 675.174 |
| 1 bottom (0, 0) | 214.268, 218.52, 219.585 | 2 | 219.94 | 0.78 (0.36 + 0.42) | 218.12 | 219.006 | — | — (—) | 4.0e-03 | 4.2e-03 | 3.5e-03 | yes | — | 190.679, 221.505 |
| 1 right (0, 0) | 368.219, 372.355, 373.438 | 1.93 | 373.823 | 0.42 (0.38 + 0.038) | 378.431 | 376.06 | — | — (—) | 6.3e-03 | 6.0e-03 | 1.1e-03 | yes | — | 304.482, 359.981 |
| 1 top (0, 0) | 215.742, 218.712, 219.609 | 1.73 | 219.998 | 0.81 (0.39 + 0.42) | 218.12 | 219.006 | — | — (—) | 4.0e-03 | 4.5e-03 | 3.7e-03 | yes | — | 192.402, 225.242 |
| 1 left (0, 0) | 26.1487, 26.4774, 26.5623 | 1.95 | 26.5917 | 0.032 (0.029 + 0.003) | 26.9524 | 26.7671 | — | — (—) | 7.0e-03 | 6.6e-03 | 1.2e-03 | yes | — | 21.6563, 24.3621 |
| 2 bottom (0, 0) | 215.742, 218.712, 219.609 | 1.73 | 219.997 | 0.81 (0.39 + 0.42) | 218.12 | 219.006 | — | — (—) | 4.0e-03 | 4.5e-03 | 3.7e-03 | yes | — | 186.977, 216.765 |
| 2 right (0, 0) | 26.1487, 26.4774, 26.5623 | 1.95 | 26.5917 | 0.032 (0.029 + 0.003) | 26.9524 | 26.7671 | — | — (—) | 7.0e-03 | 6.6e-03 | 1.2e-03 | yes | — | 21.3268, 25.181 |
| 2 top (0, 0) | 214.268, 218.52, 219.585 | 2 | 219.94 | 0.78 (0.36 + 0.42) | 218.12 | 219.006 | — | — (—) | 4.0e-03 | 4.2e-03 | 3.5e-03 | yes | — | 195.26, 216.832 |
| 2 left (0, 0) | 368.219, 372.355, 373.438 | 1.93 | 373.823 | 0.42 (0.38 + 0.038) | 378.431 | 376.06 | — | — (—) | 6.3e-03 | 6.0e-03 | 1.1e-03 | yes | — | 300.627, 344.875 |

Shares of conductor 0's faces (face / sum of its four faces), direct boundary sums:

| Face | Reference | Panel 128 | P1 h = 17.5 µm | P1 h = 8.75 µm | P1 h = 4.38 µm | quadratic, level 1 | quadratic, level 2 | quadratic, level 4 |
|---|---|---|---|---|---|---|---|---|
| bottom | 0.2803 | 0.2793 | 0.3170 | 0.3042 | 0.2965 | 0.2801 | 0.2802 | 0.2803 |
| right | 0.2197 | 0.2207 | 0.1840 | 0.1956 | 0.2034 | 0.2199 | 0.2198 | 0.2197 |
| top | 0.2803 | 0.2793 | 0.3174 | 0.3042 | 0.2965 | 0.2801 | 0.2802 | 0.2803 |
| left | 0.2197 | 0.2207 | 0.1815 | 0.1959 | 0.2036 | 0.2199 | 0.2198 | 0.2197 |

### stripline

Capacitance per permittivity: panel (128) 4.7537809; structured levels 4.7542003, 4.7538075, 4.7537829.
Structured unknowns [58152, 220472, 863344], seconds 1, 8, 127.

| Conductor, face, entry | Volume levels (F0) | Order | Reference v | U_vol (step + spread) | Panel 64 | 128 | 256 | Panel limit (order) | abs(g128 − g64)/v | abs(g128 − v)/v | U_vol/v | Pass | abs(panel limit − v)/v | Triangles (F0) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 bottom (0, 0) | 668.531, 677.547, 679.641 | 2.11 | 680.274 | 1.5 (0.63 + 0.83) | 676.54 | 678.429 | 679.394 | 680.403 (0.969) | 2.8e-03 | 2.7e-03 | 2.1e-03 | yes | 1.9e-04 | 657.244, 673.577 |
| 0 right (0, 0) | 376.924, 381.392, 382.583 | 1.91 | 383.016 | 0.47 (0.43 + 0.041) | 388.146 | 385.503 | 384.23 | 383.045 (1.05) | 6.9e-03 | 6.5e-03 | 1.2e-03 | yes | 7.8e-05 | 310.23, 352.543 |
| 0 top (0, 0) | 668.531, 677.547, 679.641 | 2.11 | 680.274 | 1.5 (0.63 + 0.83) | 676.54 | 678.429 | 679.394 | 680.403 (0.969) | 2.8e-03 | 2.7e-03 | 2.1e-03 | yes | 1.9e-04 | 657.244, 678.159 |
| 0 left (0, 0) | 376.924, 381.392, 382.583 | 1.91 | 383.016 | 0.47 (0.43 + 0.041) | 388.146 | 385.503 | 384.23 | 383.045 (1.05) | 6.9e-03 | 6.5e-03 | 1.2e-03 | yes | 7.8e-05 | 310.228, 353.3 |

Shares of conductor 0's faces (face / sum of its four faces), direct boundary sums:

| Face | Reference | Panel 128 | P1 h = 17.5 µm | P1 h = 8.75 µm | P1 h = 4.38 µm | quadratic, level 1 | quadratic, level 2 | quadratic, level 4 |
|---|---|---|---|---|---|---|---|---|
| bottom | 0.3199 | 0.3188 | 0.3754 | 0.3585 | 0.3473 | 0.3200 | 0.3202 | 0.3202 |
| right | 0.1801 | 0.1812 | 0.1246 | 0.1415 | 0.1527 | 0.1800 | 0.1798 | 0.1798 |
| top | 0.3199 | 0.3188 | 0.3754 | 0.3585 | 0.3473 | 0.3200 | 0.3202 | 0.3202 |
| left | 0.1801 | 0.1812 | 0.1246 | 0.1415 | 0.1527 | 0.1800 | 0.1798 | 0.1798 |
