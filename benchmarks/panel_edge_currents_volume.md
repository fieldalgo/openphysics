# Panel edge currents against a volume solution: plan and pass criterion

This file was committed before the study was run. It states what is compared, how the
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
