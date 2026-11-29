# P1 against P2 on PCB line cross-sections

Results of `benchmarks/benchmark_line_sections.py` (2026-11-29): zero-thickness
stripline (closed form), microstrip of zero and 35 µm thickness on a 0.2 mm
`eps_r = 4.4` substrate in a grounded box, and a coupled zero-thickness microstrip
pair (even and odd modes). Each case is solved with `capacitance_matrix` (C and the
air C0) at `element_order` 1 and 2. There are two mesh families: a uniform edge
length `h`, and the same `h` graded algebraically toward the strip edges and corners
(`h (d/L)^mu`, `mu = 1 - alpha/p`, floored at `1e-4 L`). The script's docstring has
the method. "unknowns" counts the nodes for P1 and the nodes plus edges for P2.
Solve times include the assembly of both C and C0 in one process; mesh times are
meshine's. Times are single runs on a shared 4-CPU container: read the ratios, not
the seconds.

## Answers

- **Uniform meshes: the singularity sets the order, and P2 gains only a constant.**
  Near a zero-thickness edge the field behaves as `r^(-1/2)` (the potential as
  `r^(1/2)`), and near the thick strip's corners as `r^(-1/3)`. On uniform meshes
  the Z0 error therefore falls at about `h^1` for both P1 and P2: 0.4 to 0.7 per
  unknown, where the smooth P2 rate would be 2. At the same mesh, P2 is 2 to 4
  times more accurate than P1, but it has four times the unknowns and takes about
  ten times the solve time. Per second, uniform P2 is no better than uniform P1.
  Neither reaches 1e-3 in Z0 by `h = 0.0125 mm` (44,000 nodes) on the microstrips.
- **Graded meshes restore P2.** With the grading for P2 (`mu = 3/4` at an edge), the
  graded P2 error falls at 1.8 to 2.9 per unknown on the microstrips and the pair,
  which is the smooth order 4 in `h`. On the stripline it reaches 1.2e-5 against
  the closed form at 23,500 unknowns. Graded P1 stays at about 0.9 per unknown, its
  own smooth limit.
- **Time to a target accuracy** (solve seconds, interpolated; "—" where the meshes
  run did not reach it):

  | case | 0.1 % graded P1 | 0.1 % graded P2 | 0.01 % graded P1 | 0.01 % graded P2 |
  |---|---|---|---|---|
  | stripline (Z0) | — (1.4e-3 at 14,500 unknowns, 0.52 s) | 0.20 | — | 0.74 |
  | microstrip (Z0) | 2.02 | 0.51 | — | 1.70 |
  | microstrip, 35 µm (Z0) | — (1.35e-3 at 45,900, 2.0 s) | 0.45 | — | 1.89 |
  | coupled pair (Z0 odd) | — (1.26e-3 at 50,200, 2.4 s) | 0.72 | — | 2.23 |

  At 0.1 %, graded P2 is about 4 times faster than graded P1 on the microstrip, and
  more than 4 times where P1 did not get there. At 0.01 %, extrapolating graded P1 at
  its observed 0.9 per unknown asks for about ten times its finest mesh, roughly
  500,000 unknowns and 20 to 30 s of solve, against about 2 s for graded P2: some
  10 to 15 times. Uniform meshes of either order reach neither target here.
- **Meshing becomes the cost.** Generating the finest graded meshes took 12 to 15 s in
  meshine, as long as the P2 solve. For SIPI line sections, graded P2 to 1e-4 at
  about 50,000 unknowns costs a few seconds of mesh and solve together.
- **For SIPI.** P2 is worth using on line cross-sections only together with corner
  grading: corner-graded P2 meets 0.1 % in about half a second and 0.01 % in about
  two. Uniform P2 should not replace uniform P1.

## Mesh generation time

The finest graded P2 mesh of the zero-thickness microstrip (`h = 0.0125 mm`, 53,410
nodes) was timed by stage. Each column is the faster of two runs. The functions are
wrapped with timers: Qhull is the `scipy.spatial.Delaunay` call of every round, and the
rest is `generate`'s own loops.

| stage | this branch (on `cabaa25`) | with the same-mesh speed-up (`2216eb1`, read only) |
|---|---|---|
| Qhull Delaunay, every round | 6.92 s in 35 rounds | 6.75 s in 34 rounds |
| `_classify` | 1.86 s | 0.80 s |
| `_edge_keys` | 1.10 s | (removed: edges from Qhull adjacency) |
| `_triangle_data` | 0.75 s | 0.79 s |
| `_separate` | 0.44 s | 0.14 s |
| `_laplacian_smooth` | 0.25 s | 0.25 s |
| rest of `generate` | 1.78 s | 1.11 s |
| total (`generate` and `from_mesher`) | 13.12 s | 9.87 s (−25 %) |

The two meshes are identical node for node and triangle for triangle. With the
speed-up, Qhull's full re-triangulation of every point in every round is 68 % of the
time. The next gain would come from inserting each round's points into the previous
triangulation instead of re-triangulating. That changes how cocircular ties are broken,
so its meshes would have to be checked against the current ones first.

## Notes on the numbers

- The stripline reference is `eta0/(4 sqrt(eps_r)) K(k)/K(k')`, `k = sech(pi w/2b)`,
  with `eta0 = mu0 c`. The common form `30 pi/sqrt(eps_r) ...` rounds `eta0` to
  `120 pi`, which alone is 6.9e-4 high; FEM on two independent mesh families
  converged to the exact form.
- The other references are the finest graded P2 mesh (`h/2` of the last row). The
  last graded P2 row sits close to its own reference, so its rate is biased. Rates
  are over the last two meshes of each family.
- The stripline's finest graded P2 row stops at 1.1e-5 because the `1e-4 L` floor
  (meshine cannot separate boundary points much closer to a strip edge) limits the
  grading at that `h`. Its last rate (0.07) reflects that floor, not the method.
- `eps_eff` is exactly 4.4 for the homogeneous stripline at every mesh.

## Tables

Commit `cabaa25a8d95` (dirty checkout); Intel(R) Xeon(R) Processor @ 2.10GHz, 4 CPUs; Python 3.13.18; NumPy 2.5.4, SciPy 1.18.1. Times are single runs.

### stripline, zero thickness

Reference (closed form): Z0 = 31.1561, eps_eff = 4.4.

| family | order | h (mm) | nodes | unknowns | mesh s | solve s | Z0 error | eps_eff error |
|---|---|---|---|---|---|---|---|---|
| uniform | P1 | 0.4 | 175 | 175 | 0.04 | 0.02 | -1.30e-01 | +0.00e+00 |
| uniform | P1 | 0.2 | 673 | 673 | 0.09 | 0.04 | -6.47e-02 | +0.00e+00 |
| uniform | P1 | 0.1 | 2679 | 2679 | 0.19 | 0.09 | -3.49e-02 | +4.44e-16 |
| uniform | P1 | 0.05 | 10389 | 10389 | 0.68 | 0.39 | -1.72e-02 | -4.44e-16 |
| uniform | P2 | 0.4 | 175 | 625 | 0.02 | 0.04 | -4.24e-02 | +2.22e-16 |
| uniform | P2 | 0.2 | 673 | 2541 | 0.05 | 0.16 | -2.07e-02 | -4.44e-16 |
| uniform | P2 | 0.1 | 2679 | 10266 | 0.16 | 0.96 | -1.13e-02 | -1.67e-15 |
| uniform | P2 | 0.05 | 10389 | 40752 | 0.61 | 4.24 | -5.52e-03 | +3.33e-15 |
| graded | P1 | 0.4 | 253 | 253 | 0.04 | 0.02 | -5.37e-02 | -4.44e-16 |
| graded | P1 | 0.2 | 939 | 939 | 0.10 | 0.03 | -1.67e-02 | +0.00e+00 |
| graded | P1 | 0.1 | 3721 | 3721 | 0.59 | 0.12 | -4.78e-03 | +1.33e-15 |
| graded | P1 | 0.05 | 14503 | 14503 | 1.98 | 0.52 | -1.38e-03 | -9.99e-16 |
| graded | P2 | 0.4 | 407 | 1541 | 0.07 | 0.11 | -2.81e-03 | -9.99e-16 |
| graded | P2 | 0.2 | 1555 | 6037 | 0.37 | 0.53 | -1.84e-04 | -2.44e-15 |
| graded | P2 | 0.1 | 5999 | 23525 | 1.50 | 2.24 | -1.24e-05 | +8.88e-16 |
| graded | P2 | 0.05 | 23654 | 93743 | 5.46 | 9.93 | -1.12e-05 | +8.88e-16 |

| family | order | Z0 rate in unknowns (h order = 2x) | solve s to 1e-3 | solve s to 1e-4 |
|---|---|---|---|---|
| uniform | P1 | 0.52 | — | — |
| uniform | P2 | 0.52 | — | — |
| graded | P1 | 0.91 | — | — |
| graded | P2 | 0.07 | 0.20 | 0.74 |

### microstrip, zero thickness

Reference (finest graded P2 mesh): Z0 = 50.9282, eps_eff = 3.23794; its difference to the next finest graded P2 mesh: Z0 6.2e-07, eps_eff 2.3e-07.

| family | order | h (mm) | nodes | unknowns | mesh s | solve s | Z0 error | eps_eff error |
|---|---|---|---|---|---|---|---|---|
| uniform | P1 | 0.1 | 785 | 785 | 0.10 | 0.04 | -7.01e-02 | +7.96e-03 |
| uniform | P1 | 0.05 | 2920 | 2920 | 0.17 | 0.11 | -3.65e-02 | +3.18e-03 |
| uniform | P1 | 0.025 | 11259 | 11259 | 0.84 | 0.43 | -2.05e-02 | +2.88e-03 |
| uniform | P1 | 0.0125 | 44283 | 44283 | 3.82 | 2.05 | -8.55e-03 | +7.54e-04 |
| uniform | P2 | 0.1 | 785 | 3010 | 0.06 | 0.19 | -2.20e-02 | +2.08e-03 |
| uniform | P2 | 0.05 | 2920 | 11436 | 0.20 | 0.98 | -1.16e-02 | +9.23e-04 |
| uniform | P2 | 0.025 | 11259 | 44558 | 0.83 | 4.68 | -6.52e-03 | +9.61e-04 |
| uniform | P2 | 0.0125 | 44283 | 176217 | 3.72 | 24.61 | -2.49e-03 | +1.83e-04 |
| graded | P1 | 0.1 | 826 | 826 | 0.08 | 0.03 | -4.03e-02 | +3.49e-03 |
| graded | P1 | 0.05 | 3107 | 3107 | 0.23 | 0.13 | -1.11e-02 | +9.90e-04 |
| graded | P1 | 0.025 | 12037 | 12037 | 1.06 | 0.48 | -3.53e-03 | +4.44e-04 |
| graded | P1 | 0.0125 | 47339 | 47339 | 5.40 | 2.06 | -9.83e-04 | +1.19e-04 |
| graded | P2 | 0.1 | 930 | 3590 | 0.12 | 0.30 | -2.50e-03 | +2.29e-04 |
| graded | P2 | 0.05 | 3536 | 13900 | 0.49 | 1.24 | -1.97e-04 | +2.94e-05 |
| graded | P2 | 0.025 | 13632 | 54050 | 2.71 | 5.57 | -7.49e-06 | +7.29e-07 |
| graded | P2 | 0.0125 | 53410 | 212723 | 12.38 | 28.58 | +6.20e-07 | -2.31e-07 |

| family | order | Z0 rate in unknowns (h order = 2x) | solve s to 1e-3 | solve s to 1e-4 |
|---|---|---|---|---|
| uniform | P1 | 0.64 | — | — |
| uniform | P2 | 0.70 | — | — |
| graded | P1 | 0.93 | 2.02 | — |
| graded | P2 | 1.82 | 0.51 | 1.70 |

### microstrip, t = 35 um

Reference (finest graded P2 mesh): Z0 = 48.3711, eps_eff = 3.10597; its difference to the next finest graded P2 mesh: Z0 1.4e-06, eps_eff 2.2e-06.

| family | order | h (mm) | nodes | unknowns | mesh s | solve s | Z0 error | eps_eff error |
|---|---|---|---|---|---|---|---|---|
| uniform | P1 | 0.1 | 774 | 774 | 0.10 | 0.04 | -4.74e-02 | +1.71e-02 |
| uniform | P1 | 0.05 | 2917 | 2917 | 0.25 | 0.14 | -2.41e-02 | +1.12e-02 |
| uniform | P1 | 0.025 | 11317 | 11317 | 0.79 | 0.49 | -1.06e-02 | +6.05e-03 |
| uniform | P1 | 0.0125 | 44177 | 44177 | 3.66 | 2.04 | -4.81e-03 | +3.12e-03 |
| uniform | P2 | 0.1 | 774 | 2959 | 0.07 | 0.21 | -1.11e-02 | +6.94e-03 |
| uniform | P2 | 0.05 | 2917 | 11402 | 0.18 | 0.85 | -5.62e-03 | +4.09e-03 |
| uniform | P2 | 0.025 | 11317 | 44752 | 0.76 | 4.04 | -2.42e-03 | +2.04e-03 |
| uniform | P2 | 0.0125 | 44177 | 175716 | 3.60 | 20.13 | -1.06e-03 | +9.40e-04 |
| graded | P1 | 0.1 | 784 | 784 | 0.07 | 0.03 | -3.87e-02 | +1.39e-02 |
| graded | P1 | 0.05 | 3024 | 3024 | 0.19 | 0.12 | -1.24e-02 | +6.28e-03 |
| graded | P1 | 0.025 | 11731 | 11731 | 0.77 | 0.42 | -3.81e-03 | +2.31e-03 |
| graded | P1 | 0.0125 | 45893 | 45893 | 3.76 | 2.02 | -1.35e-03 | +1.05e-03 |
| graded | P2 | 0.1 | 864 | 3305 | 0.08 | 0.25 | -2.39e-03 | +1.94e-03 |
| graded | P2 | 0.05 | 3397 | 13278 | 0.31 | 1.13 | -2.50e-04 | +2.86e-04 |
| graded | P2 | 0.025 | 13263 | 52405 | 1.77 | 4.97 | -1.77e-05 | +2.32e-05 |
| graded | P2 | 0.0125 | 51856 | 206161 | 13.24 | 26.18 | -1.43e-06 | +2.23e-06 |

| family | order | Z0 rate in unknowns (h order = 2x) | solve s to 1e-3 | solve s to 1e-4 |
|---|---|---|---|---|
| uniform | P1 | 0.58 | — | — |
| uniform | P2 | 0.60 | — | — |
| graded | P1 | 0.76 | — | — |
| graded | P2 | 1.84 | 0.45 | 1.89 |

### coupled microstrip pair, zero thickness

Reference (finest graded P2 mesh): Z0_even = 56.1018, eps_eff_even = 3.41717, Z0_odd = 45.0817, eps_eff_odd = 3.00141; its difference to the next finest graded P2 mesh: Z0_even 3.2e-08, eps_eff_even 5.8e-09, Z0_odd 1.4e-07, eps_eff_odd 1.4e-08.

| family | order | h (mm) | nodes | unknowns | mesh s | solve s | Z0_even error | eps_eff_even error | Z0_odd error | eps_eff_odd error |
|---|---|---|---|---|---|---|---|---|---|---|
| uniform | P1 | 0.1 | 800 | 800 | 0.09 | 0.04 | -5.40e-02 | +1.01e-02 | -8.93e-02 | +1.42e-03 |
| uniform | P1 | 0.05 | 2971 | 2971 | 0.23 | 0.10 | -2.94e-02 | +5.49e-03 | -4.94e-02 | +5.16e-04 |
| uniform | P1 | 0.025 | 11304 | 11304 | 0.94 | 0.48 | -1.41e-02 | +2.36e-03 | -2.23e-02 | -1.79e-04 |
| uniform | P1 | 0.0125 | 44130 | 44130 | 4.18 | 2.47 | -7.77e-03 | +1.45e-03 | -1.27e-02 | +3.69e-04 |
| uniform | P2 | 0.1 | 800 | 3064 | 0.09 | 0.29 | -1.68e-02 | +3.14e-03 | -2.66e-02 | +5.73e-04 |
| uniform | P2 | 0.05 | 2971 | 11642 | 0.17 | 0.92 | -9.04e-03 | +1.71e-03 | -1.56e-02 | +2.57e-04 |
| uniform | P2 | 0.025 | 11304 | 44763 | 0.86 | 4.68 | -4.15e-03 | +6.70e-04 | -6.49e-03 | -8.46e-05 |
| uniform | P2 | 0.0125 | 44130 | 175609 | 3.78 | 23.10 | -2.40e-03 | +4.59e-04 | -3.91e-03 | +1.43e-04 |
| graded | P1 | 0.1 | 859 | 859 | 0.08 | 0.03 | -3.21e-02 | +5.78e-03 | -5.53e-02 | +4.22e-04 |
| graded | P1 | 0.05 | 3323 | 3323 | 0.22 | 0.12 | -9.69e-03 | +1.80e-03 | -1.62e-02 | +4.48e-04 |
| graded | P1 | 0.025 | 12838 | 12838 | 1.72 | 0.53 | -2.77e-03 | +5.11e-04 | -4.46e-03 | +1.77e-04 |
| graded | P1 | 0.0125 | 50202 | 50202 | 6.20 | 2.41 | -7.85e-04 | +1.07e-04 | -1.26e-03 | -9.83e-06 |
| graded | P2 | 0.1 | 1053 | 4076 | 0.12 | 0.37 | -2.33e-03 | +4.90e-04 | -3.72e-03 | +1.89e-04 |
| graded | P2 | 0.05 | 4148 | 16350 | 0.70 | 1.52 | -1.47e-04 | +1.81e-05 | -2.34e-04 | -1.36e-06 |
| graded | P2 | 0.025 | 15973 | 63437 | 2.89 | 7.09 | -4.70e-06 | +6.18e-07 | -7.66e-06 | -3.30e-07 |
| graded | P2 | 0.0125 | 62276 | 248193 | 15.40 | 33.60 | -3.24e-08 | +5.82e-09 | -1.44e-07 | +1.38e-08 |

| family | order | Z0_odd rate in unknowns (h order = 2x) | solve s to 1e-3 | solve s to 1e-4 |
|---|---|---|---|---|
| uniform | P1 | 0.42 | — | — |
| uniform | P2 | 0.37 | — | — |
| graded | P1 | 0.92 | — | — |
| graded | P2 | 2.92 | 0.72 | 2.23 |
