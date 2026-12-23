# Registration: a warning for curved shells on coarse flat facets

2026-12-23, version 2, approved by the coordinator with the changes written in here. When this text was sent no code of
this piece existed and no shell solve had been run for it.
Place: openphysics-lab, studies/galerkin-shell-facet-warning/. Engine: galerkin.shell.solve_shell, openphysics branch
claude/batch-2026-12-23m-preview-2 @ 70b127c8.

## Already known, so not blind
- Sphere part, 16 x 16 cells, pressure: u_r 0.86 to 1.15 of exact at R/h = 200, 0.43 to 1.57 at 800.
- Cylinder, R/h = 100, 8 x 16 cells: 0.98 to 1.02 with alternating diagonals, 0.49 to 1.48 in one direction.
- docs/packages/galerkin/shell.md: on the sphere octant the error over R/h is constant within 5 % and falls at order 2;
  away from the pole the (theta, phi) grid is 2.3 to 5.9 times more accurate than a cube-face octant of about the same
  edge length. One threshold may therefore not separate good meshes from bad ones.

## Indicator 1: chi, facets too coarse
- Interior edge: theta = angle between the two facet normals, d = distance between the centroids measured across the
  edge, h = thickness; chi = theta d / h. With 1/R = theta/d this is (R/h) theta^2 = d^2/(R h).
- chi of a mesh: 95th percentile over edges, weighted by the area of the two facets. The maximum is reported beside it.
- An edge with theta > 30 deg is a fold and is left out. If more than half of the edges with theta > 1 deg are left
  out, the message says that the mesh is too coarse to judge.
- chi must not depend on position, orientation or unit: V1 below.

## Indicator 2: omega, diagonals that run one way
Definition, from the triangles alone (no grid indices):
- Quad pairing: an interior edge is a diagonal when it is the longest edge of both of its triangles and the
  quadrilateral of the two is convex in the mean plane. On a tie the edge with the larger length over the two centroid
  heights is taken; triangles left without a partner count as unpaired. p = paired area / total area.
- Handedness of a pair: with the quadrilateral's two mid-lines m1, m2 (joining midpoints of opposite sides) and the
  diagonal t, s = sign((t . m1)(t . m2)) for (m1, m2, n) right-handed. The mirrored cut gives -s.
- Neighbouring pairs share a side; s is compared across it after matching their mid-lines through that side, so that
  the choice of m1 in each pair does not matter. a = area-weighted mean of s s' over the shared sides: +1 when every
  neighbour runs the same way, -1 for a checkerboard, near 0 for a random cut.
- omega = p max(a, 0). A quadrilateral with equal diagonals (a square) still has a handedness, which a signed
  difference of the diagonals would miss; that is why the sign is used and not the length.
- One-way diagonals matter only on a curved surface: the second warning needs omega > omega* and chi > chi2*.
If the definition proves ill-posed on C1 or C2 (pairs not found on the known grids, or alternating and one-direction
grids not at least 0.5 apart in omega), that is reported before any other definition is tried.

## Error
- Pressure: e = max over vertices of |u_n - exact| / |exact u_n|.
- Bending: e = max over vertices of |u - reference| / max |reference|.
- The maximum decides. The area-weighted rms is reported beside it. No vertex is left out; the value without pole-fan
  vertices is reported and does not decide.

## Cases
E = 1, nu = 0.3 unless stated; R/h in {25, 50, 100, 200, 400, 800}; 8, 16, 32 cells a side; alternating diagonals unless
stated. 18 runs per case and cut.
Calibration of chi* (36 runs):
- C1 cylinder panel, pressure, symmetry conditions, ends free to slide: u_r = p R^2/(E h).
- C2 sphere part away from the pole, pressure, symmetry conditions: u_r = p R^2 (1 - nu)/(2 E h).
Calibration of omega* and chi2* (36 more runs): C1 and C2 with one-direction diagonals, against the 36 above.
Held out, run only after the thresholds are frozen:
- H1 shallow hyperbolic paraboloid z = k x y, normal pressure p, in-plane displacement held and w free on the edges:
  N_xy = -p/(2k), w = p (1 + nu)/(2 k^2 E h). R = 1/k for the indicator. Slope at most 0.05; the neglected terms are
  checked first on a fine mesh. 18 runs.
- H2 sphere octant with its pole fan, pressure. 18 runs. The pole fan is expected to dominate the maximum: the fan's
  facets carry little area, so chi as a 95th percentile may stay low where e is large. A miss here is likely, and it
  counts against W1.
- H3 cylinder panel bent by an end moment, nu = 0, clamped on one straight edge: curved-beam closed form. 18 runs with
  alternating and 18 with one-direction diagonals.
- H4 pinched hemisphere with a hole; H5 hyperbolic paraboloid clamped on one edge under its own weight. 18 runs each. No
  closed form here: the reference is the same mesh family refined until two levels agree within 1 %; a thickness for
  which they do not is dropped and recorded, and the counts below fall with it.
- H7 cylinder panel C1 with cells refined in one direction only, aspect ratio 5, in both orientations (fine around the
  circumference, fine along the axis): 2 x 18 runs, 8, 16, 32 cells in the coarse direction. The coarse edges across the
  curvature may be few in area, so the percentile may miss them.
- H8 an unstructured cylinder panel (meshine triangles mapped onto the surface), pressure as C1, at the edge lengths of
  8, 16 and 32 cells: 18 runs. Indicator 2 must stay silent on it. Indicator 1 is judged as everywhere else.
- H6 flat plate, and a box with 90 deg folds: 2 runs, chi = 0.
Main set, judged by W1, W2, W4, W5: H1, H2, H3 alternating, H4, H5, H7, H8: 18 x 8 = 144 runs at most.

## Thresholds
- chi* = the largest chi for which every alternating calibration run at or below it has e <= 5 %, rounded down to two
  digits.
- omega* = the middle between the largest omega of the alternating and the smallest omega of the one-direction runs.
- chi2* = the largest chi for which every one-direction calibration run at or below it has e <= 5 %, rounded down to
  two digits.
- "Separated cleanly" means: omega of the two cuts at least 0.5 apart on every calibration grid. If not, I report it
  before any product code.
All frozen before the held-out runs.

## Criteria
Each result states the number of runs in its class. W1 and W2 are judged only if their class holds at least 20 runs;
otherwise the class is reported only and the criterion is recorded as not judged.
- W1 (runs of the main set with e > 10 %): at least 95 % warn. Every run with e > 20 % warns.
- W2 (runs of the main set with e < 5 %): at most 10 % warn. Runs between 5 and 10 % are reported only.
- W3 (2 runs): H6 is silent.
- W4 (runs of the main set that warn): the message's estimate c chi, c fitted on the calibration runs, is within a
  factor of 3 of e in at least 80 %.
- W5 (the same runs, solved again on the mesh of the recommended size): e <= 5 % in at least 90 %. A recommended mesh
  above 128 cells a side is not run; it is counted and reported apart.
- W6 (2 runs, C1 and H3): result arrays are bit-identical with and without the warning.
- W7 (all calibration and main-set runs with R/h = 25, at most 12 + 24 = 36): no warning of either kind where e < 5 %.
  chi is small there on all but the coarsest grids. A run with e >= 5 % may warn and is listed.
- W8 (18 runs, H3 one-direction): the second warning is given on every run with e > 10 %, and on at most 10 % of those
  with e < 5 %. Both counts are stated; classes below 20 runs cannot be avoided here, so W8 is reported, and judged
  only on the statement "every run with e > 20 % warns".
- W9 (18 runs, H8): the second warning is silent on every one.
- V1 (4 meshes: C1, C2, H1, H8 at 16 cells; each rotated by a random rotation, shifted, and written in mm with h in mm):
  chi and omega equal to 1e-12 relative (omega absolute).
Unmet criteria are recorded as "registered, not met" with numbers. No threshold moves after the held-out runs.

## Message
One ShellFacetWarning per solve; in documents a line in the summary and the log: chi, the estimated size of the local
error in per cent, and the size to use: at most sqrt(chi* R h), as a length and as a factor ceil(sqrt(chi/chi*)) on the
cell counts. When the second indicator fires, the message says that the diagonals run one way and to alternate them
(parametric_shell_mesh does). Pressure or bending is named only if the calibration shows that they differ.

## If W1 or W2 fails, or the cuts do not separate
The numbers go to the coordinator before any product code. Proposed fallback: a note without an error estimate.
