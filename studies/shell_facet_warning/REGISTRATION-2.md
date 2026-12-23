# Registration 2: a warning from the solved field

2026-12-23. Follows registration 1 (README.md), whose geometric indicator is "registered, not met" (RESULTS.md). When this
text was committed no held-out case of it had been run and no threshold had been fixed.

## Known before, so not blind
- All runs of registration 1, and the post hoc values of a first form of eta on 102 of them (probe_eta.txt): with a
  limit of 2 % it warned on 54 of 58 runs with e > 10 % and on 3 of 36 with e < 5 %.
- 60 pairs of runs with n and 2n cells (twice.py).
These serve calibration only.

## Two candidates
Common: x are the vertices, u their displacement, A_v a third of the area of the facets round vertex v. A facet edge with
an angle above 30 degrees is a fold; nothing is fitted or averaged across a fold.

**eta, roughness of the displacement.** First the best rigid motion a + b x (x - x0) is removed from u, by least squares
weighted with A_v; r is what remains. For each vertex, r on its two rings of neighbours is fitted by a full quadratic in
two tangent coordinates (least squares, unweighted). eta = the largest misfit norm at any vertex of any patch, over
max |r|.

**z, energy estimate from recovered resultants (Zienkiewicz-Zhu).** The membrane forces N and the moments M of each facet
are turned into symmetric 3 x 3 tensors in global axes. At each vertex they are averaged over its facets, weighted by area.
In each facet the averages are turned back into its frame and interpolated linearly (N*, M*). With the plane-stress compliances
S_m = 1/(E h) (...) and S_b = 12/(E h^3) (...):
z_m^2 = sum over facets of the integral of (N* - N) : S_m : (N* - N) / (2 U), z_b^2 the same with M and S_b, U the strain
energy of the solve. z = sqrt(z_m^2 + z_b^2) decides; z_m and z_b are reported apart. Both are divided by the total energy: in a
nearly pure membrane state the bending energy is close to zero, and a ratio to it would measure rounding.

## Error
- e = max over vertices of |u - reference| / max |reference|, after the best rigid motion of the reference has been removed from
  both. Without that, a dominating rigid motion hides the error of the deformation.
- Where the exact deformation is uniform (pressure on cylinder and sphere) this agrees with the first registration up to
  the tangential part, which now counts. Every calibration run is therefore computed again with this e.
- The maximum decides; the area-weighted rms is reported beside it.

## Calibration
All cases of registration 1 (C1, C2, H2, H3 with both cuts, H7 in both orientations, H8) at n = 8, 16, 32 and
R/h = 25, 100, 400; H7 at n = 8, 16 only. H1 is left out: its error never exceeds 0.11 %.
For each candidate the threshold t is the largest value at which, on the calibration runs, at least 95 % of those with
e > 10 % warn and every one with e > 20 % warns, rounded down to two digits. The candidate with the smaller share of
warnings among the runs with e < 5 % is taken; if the two shares are within 2 points of each other, the cheaper one.
If neither share is at most 10 %, I stop and report. The choice and t are frozen and sent before any held-out run.

## Held-out cases
n = 8, 16, 32 and R/h = 25, 100, 400 (9 runs) unless stated; nu = 0.3; alternating diagonals unless stated.
Reference "refined": the same case at 48 and 64 cells; used if the two agree within 0.5 % in the measure e, which at order 2
puts the finer one within about 0.7 %. Otherwise the thickness is dropped, recorded, and the counts fall.

False-alarm risks:
- K1 quarter cylinder, both ends clamped, pressure. Refined. The bending layer at the clamp is sharp in the true solution.
- K2 pinched hemisphere with an 18 degree hole, point forces. Refined.
- K3 the step in thickness asked for cannot be run: solve_shell takes one thickness for the whole shell. In its place
  a step in the load: the quarter cylinder of K1 with pressure on one axial half only. Refined.
- K4 quarter cylinder clamped at one end, a line load on the free end (nodal forces from the edge lengths). Refined.
- K5 rigid motion: H3, and C1 with its symmetry edges, solved with every support moved by one rigid rotation that makes the
  largest displacement 1000 times that of the deformation. n = 16, R/h = 100. Closed forms.
- K6 flat plate, clamped, uniform pressure, h/a = 0.01, n = 8, 16, 32 (3 runs), against the converged plate solution. No facet
  error exists; the discretization error of the plate does.

Other shapes and meshes:
- K7 deep hyperbolic paraboloid z = x^2 - y^2, clamped on one edge, own weight. Refined.
- K8 Scordelis-Lo roof, own thickness and a quarter of it, n = 8, 16, 32 (6 runs). Refined.
- K9 truly unstructured meshes: points placed at random with a least distance and triangulated (Delaunay), mapped on the quarter
  cylinder; pressure (9 runs) and pure bending (9 runs). Closed forms. The mesh counts as unstructured when at least 25 % of
  the interior vertices do not have valence 6 and omega's neighbour measure lies between -0.5 and 0.5; both are printed. A
  mesh that fails is drawn again with the next seed before any solve.
- K10 diagonals in one direction at values not used before: cylinder and sphere part under pressure, n = 12, 24, R/h = 70, 300
  (8 runs). Closed forms.

Main set: K1 to K4, K6 to K10: 5 x 9 + 3 + 6 + 18 + 8 = 80 runs at most.

## Criteria
Each states its class size. V1 and V2 are judged only if the class holds at least 20 runs; otherwise it is reported only.
- V1: of the main-set runs with e > 10 % at least 95 % warn, and none with e > 20 % is silent.
- V2: of the main-set runs with e < 5 % at most 10 % warn. Runs between 5 and 10 % are reported only.
- V3: the same two counts for n = 32 alone, reported.
- V4: K5 (2 runs): the indicator agrees with that of the run without the rigid motion to 1e-6 relative, and so does the decision.
- V5: C1, K9 and K7 at n = 16, R/h = 100, rotated, shifted and written in mm: the indicator agrees to 1e-6 relative.
- V6: the indicator costs at most 5 % of the solve, median of five runs, at n = 16 and at n = 32.
- V7: result arrays are bit-identical with and without the warning.
Unmet criteria are recorded as "registered, not met" with numbers; no threshold moves after the held-out runs.

## Message
It does not promise an error. It says that the solved displacement (or the stress resultants) is rough at the scale of the
mesh, that errors of about 10 % or more were usual in such runs, and to solve again with twice the cells and compare.
