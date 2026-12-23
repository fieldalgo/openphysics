# 2D Stokes flow (Taylor–Hood)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/stokes.md)

`galerkin.stokes` solves steady, creeping (Stokes) flow of an incompressible viscous fluid in
2D, per metre of depth, in SI units, on Taylor–Hood triangles: quadratic (P2) velocity and
linear (P1) pressure.

```text
-div(2 mu eps(u)) + grad p = f,     div u = 0,     eps(u) = (grad u + grad u^T) / 2
```

The symmetric-gradient form makes the natural boundary condition the physical traction
`sigma n = (-p I + 2 mu eps(u)) n`: a boundary left free is stress-free, and a pressure outlet
is the traction `-p_out n`. Inertia (the convective term of Navier–Stokes) is absent: the model
holds for Reynolds numbers well below 1.

```python
from galerkin.stokes import solve_stokes
```

## Inputs

| Argument | Meaning |
|---|---|
| `dynamic_viscosity` | `mu` in Pa s: a positive real scalar or an exact region table. |
| `prescribed_velocity` | `{tag: velocity}` in m/s on tags of `mesh.boundary_edges` (their nodes and edge midpoints) or `mesh.boundary` (the nodes, and the midpoints of exterior edges between two of them): a constant `(u_x, u_y)` or a callback `(x, y) -> (..., 2)`. A point on two tags (a corner) keeps its first value; values that differ by more than `1e-12` of the larger of the two (or of the largest speed prescribed on the tags so far, this one included) are refused. |
| `traction` | `{tag: traction}` in Pa on exterior boundary tags: `sigma n`, `n` outward, constant or callback. Boundaries in neither mapping are stress-free. Two tags that hold the same edge may not both have a traction, and an edge with a prescribed velocity takes none: it would have no effect. |
| `body_force_density` | `f` in N/m³: a constant 2-vector or a callback `(x, y) -> (..., 2)`. |
| `element_order` | `2`, Taylor–Hood, the only element offered. |

When the velocity is prescribed on the whole boundary, the pressure is fixed by a zero mean
(`int p = 0`, one Lagrange multiplier) and the prescribed velocity must carry zero net flux.
Otherwise any natural boundary fixes the pressure. The multiplier and the mean are solved exactly,
outside the sparse LU, because their dense row and column would make its factors several times larger.

**What counts as zero.** A net flux `F` is refused when it is larger than both of these:

- `1e-12 int |u . n|` (`1e-10` in 3D);
- `4 eps R`, the flux that rounded coordinates alone can make: `eps = 2.2e-16`, and `R` is the root of the sum of squares over
  the boundary edges of (largest speed) x (largest distance from the origin), times `2 pi r` in the axisymmetric form and
  times the longest edge of the face in 3D.

The second bound is for walls that slide along themselves. There `int |u . n|` is itself rounding, so the first bound alone would refuse
the lid of a turned cavity. On 3,024 such cases `F` was at most 0.55 `eps R`, and it falls as the mesh gets finer.
A small inlet beside a sliding wall is still refused. How small depends on the shape and on the distance from the origin. Measured with an inlet
through a whole end of the domain and its other walls sliding, the slowest inlet that is refused, as a fraction of the wall's speed:

| Domain (length : width) | Near the origin | 1e6 lengths away |
|---|---|---|
| 2D, 1 : 1 | 1e-14 | 1e-8 |
| 2D, 1,000 : 1 | 1e-11 | 1e-5 |
| 3D, 1 : 1 : 1 | 6e-15 | 5e-9 |
| 3D, 1,000 : 1 : 1 | 2e-9 | 3e-3 |

A slower inlet passes as rounding. A long, narrow domain loses more, because its end is small beside its length. So move a mesh that lies far from
the origin back to it, a long one above all.

Coordinates that are off by more than rounding, such as a mesh file written with 15 digits or fewer, can still make a sliding
wall fail the check (a turned square did at 15, 14 and 12 digits). Write 17 digits, or put the nodes back on the line or plane.
The error says so when the flux is at most 1e-6 of `int |u|` over the boundary.

## Units and thin domains

`A` grows with the viscosity and `B` with the mesh size, and in a long thin gap the entries of `B` along the gap are smaller
than those across it. The direct solve therefore multiplies the pressure and the continuity rows by
`2^-3 a max|A| / max|B|`, rounded to a power of two. `a` is the aspect ratio of the domain, read from `B` in a way that does
not depend on the axes. The mean-pressure condition stays outside the factors, in 2D and 3D. Units that differ by powers of two give the same
bits. The direct solves of the 2D and 3D Navier–Stokes, non-Newtonian and two-phase flows use the same scales.

Before 2026-12-23 the system was factored without this. A velocity in a 12×12 cavity was `3e-6` off at a viscosity over
size of `1e13 Pa s/m` and wrong by 55 lid speeds at `1e15` (the Earth's mantle), without an error; so were flows in long
thin gaps.

An answer is accepted only when both of these hold; otherwise the solve raises `ValueError`:
- it satisfies momentum and continuity, each to `1e-10` of its own terms;
- its velocity is estimated to be right to `1e-4` of the largest speed; in a time step, now or in the states the step starts
  from, because a flow that turns back is nearly still for a moment. The estimate is the correction of one more
  refinement step, which is not added to the answer. In the cases below it was within a factor of about 3 of the error. It says
  nothing about the pressure.

A fluid at rest is the exception to the second: when every prescribed velocity is zero and the largest speed is at the rounding of the
loads (at most 100 machine epsilons of the speed they would drive), the answer is accepted whatever the estimate. Do not rely on such a
velocity. In a closed 1 m cavity of viscosity `1e-3 Pa s` under the body force `-9810 + a sin(πx)` N/m³, the velocity was right to
`2e-5` at `a = 1e-6` and refused at `1e-8`; at `1e-10` and below it was accepted with errors from a tenth of itself to many times itself.

**What the one scale cannot do.** The aspect ratio is that of the whole domain, so two kinds of problem stay ill-conditioned. Their
accepted velocities are right to the estimate, and the others are refused:
- **a thin channel joined to a bulk.** A flow squeezed from a unit square into a channel of height `h` had errors of `2e-11` at
  `h = 1e-2`, `4e-7` at `1e-4` and `2e-5` at `1e-6`, and is refused at `1e-8`; with a channel 10 long it is refused from `2e-6`,
  with 100 from `5e-6`. A flow through the channel is refused from `1e-6` and `5e-6`. A lid-driven bulk, whose channel hardly moves, was right to `2e-6` at `1e-8`;
- **a large viscosity contrast.** Two layers under a lid, on 6×6 to 40×40 cells, were accepted with errors of at most `1e-10` up to a
  contrast of `1e12`. With partial pivoting, on smaller meshes, they can be refused from `1e13`, earlier on fine meshes and with the thin fluid on top. Units that
  differ by powers of two always give the same verdict; with other units it can differ between `1e13` and `4e15`, but an accepted
  velocity is right in every one. The nested dissection of larger systems accepts higher contrasts: on 12×12 cells the velocity was within `3e-12` of its
  limit up to `1e20`, and `1e25` was refused. The pressure is then far off in the stiff layer, and the solve
  [warns with its size](#error-of-the-pressure).

| Check (registered 2026-12-23) | Criterion | Measured |
|---|---|---|
| The same cavity in 2D and 3D from `1e-15` to `1e18 Pa s/m`, and `1e10 Pa s` over 1 µm, `1e21 Pa s` over 1000 km | velocity within `1e-12` | `3e-15`: met |
| Developed channel flow, length over gap `r` from 1 to `1e12`, viscosity over gap `1e-9` to `1e15 Pa s/m`, three kinds of ends | velocity error at most `1e-15 r + 1e-12`, or refused | `3e-12` at `1e4`, `4e-10` at `1e6`, `3e-6` at `1e10`; mostly refused at `1e12`: met. **At `r = 1e8` and `1e7`: registered, not met** (up to `1.34e-7` against `1.00e-7`; the bound was set from a value rounded to one digit. At `1e7`, `1.15e-8` against `1.00e-8` with OpenBLAS's AVX2 kernels, `5.6e-9` with AVX-512) |
| The channel turned by 0.3 rad and 45°, `r = 1e6` | `1e-8` | `1e-9`: met |
| A thin channel on a bulk (`h` from `1e-2` to `1e-10`, length 1, 10, 100) and two layers (contrast `1e6` to `1e18`, five units), against the same system refined with 80-bit residuals | an accepted velocity within `1e-3`; contrast `1e14` on 12×12 cells accepted within `1e-12` | `2e-4`; `1e-15`: met |
| Fill of the factors, 64×64 and 96×96 cavities and boxes to 8³ | not above the unscaled solve | with the mean pressure outside the factors 14.2 against 79.0 million (closed 64×64), 41.3 against 118.1 (closed 96×96), 14.6 against 20.4 (open 64×64), 15.7 against 20.7 (8³): met |

At `r = 1e7` with the AVX2 kernels the error stays at `1.10e-8` when the system is refined with 80-bit residuals (measured
2026-12-24), so a more accurate factor does not bring it below the bound. Presumably the rest comes from rounding when the
matrix is assembled; that was not measured apart.

### Error of the pressure

An accepted velocity can come with a wrong pressure. In the lid-driven bulk above, only the thin channel ties the pressure to the
outlet, and the rounding of the flux times the channel's resistance shifts the whole bulk by a constant: by `7e-3` of its
largest pressure at `h = 1e-5` with a channel of length 1, and by `0.3` with length 100. Differences inside the bulk
stayed right to `5e-12`. In two layers of very different viscosity the thin fluid's level can be off in the same way. The matrices themselves are rounded
there, so no solver fixes the level.

The result therefore gives `pressure_error_estimate` (Pa, one value per pressure node): an estimated error, computed minus exact.
The last factors are applied to four right-hand sides: what the returned velocity and pressure leave of the equations, and three
roundings of the size every row can have (its sum of absolute terms times `2^-52`) with random signs. One residual alone
can be small by chance just where the system is sensitive. The signs are drawn from a fixed seed, so the same input gives the same
answer. The field is the largest of the four, whole, so that differences of it are those of one possible error.
It is an estimate, not a bound, and it errs on the large side: typically ten times the error, a few hundred times now and then. The solve is not refused and no value changes. It gives one `RuntimeWarning` when in some mesh region the estimate exceeds
`1e-4` of that region's scale, the largest of:
- the mean of `|p|` over the region (not the largest `|p|`, which grows without bound at a lid's corner as the mesh is refined);
- the mean over the elements of their largest viscous stress;
- viscosity × largest speed / region size.

The text says whether only the level is uncertain or also the differences inside the region, which are held against the pressure without its
mean (this last rule was added after the results were seen, post hoc; it only adds warnings). The four estimates must agree that the
differences hold. A region that holds both a bulk and its thin channel is reported as "differences", because the drop along the channel is
wrong. On axisymmetric meshes the warning also names every `reaction_force` whose estimated error exceeds `1e-4` of its value
(and the rounding of the terms the forces are summed from, `100 × 2^-52` of the largest such sum, so that a force that is zero is not named); the
force on a closed body does not feel the level. The 3D and Navier–Stokes, non-Newtonian and two-phase direct solves do the same,
each with its nonlinear equations (the two-phase flow by phase); the iterative 3D solvers give `None`, and the
transient Navier–Stokes and turbulent flows give no estimate yet.

| Check (registered 2026-12-23 before the implementation; the thresholds set knowing a prototype's measurements) | Criterion | Measured |
|---|---|---|
| 152 chosen regions (the first version, one residual): bulk with a channel in 2D and 3D, two layers, developed channels, Couette, hydrostatic and uniform flow, lid corners refined to `5e-5`, Navier–Stokes at Re 1 and 100, one step of a two-phase flow with ratios of 1000 | an error over `1e-3` of the scale always reported, one under `1e-6` never | none missed, none false: met. **Registered, not met beyond these**: two independent reviews found 9 of 3,990 random regions, and 19 of 547 renumberings of one mesh, missed. The four samples answer that |
| Four samples, registered before measuring: 1,061 new random regions and 286 renumbered ones, with an exact enough reference of the same matrices | at most 0.1 % of the regions missed, at most 0.1 % false | none missed; 1 false, its error `3e-7` of the scale (0.09 %): met. Left out because the reference was too coarse: 139 and 214 more regions |
| Four samples on 1,043 further renumbered regions, post hoc: drawn after the result above because so many had been left out; none left out here | (not registered) | none of 176 missed (one residual: 4); 3 false (0.29 %, over the registered 0.1 %), their errors 5 to `6e-7` of the scale |
| Four samples on the 152 chosen regions | none missed, none false | met |
| Four samples on the review's 3,990 random regions, against its own reference with 80-bit matrices | (not registered) | none missed (9 before), 1 false, none understated more than 20 times |
| The registered sample: errors over `1e-4` understated more than 20 times | at most 1 % | none of 432: met. Overstated: median 9 to 10 times, 99th percentile 220 to 310 |
| The 152 regions, one residual | estimate over error between 0.05 and 20 where the error exceeds `1e-10` | met there; outside for 62 of 563 in the review |
| A block in a container behind a channel, `h` to `1e-6` | its force not reported and right to `1e-4` | right to `6e-11`: met |
| Velocity and pressure of six flows | the same bits as before | met |
| CPU time added to a 64×64 Stokes solve | at most 1 %, with four samples at most 5 % | 3.8 % (median of 7): met. One residual: first 4.2 %, not met, then 0.86 % |
| Viscosity in units that differ by powers of two | the same bits and the same verdict | met; with other units the verdict can differ where the estimate is near `1e-4` |

## Results

`StokesResult` (frozen; `.units` maps each quantity field to its unit):

| Field | Shape | Unit / meaning |
|---|---|---|
| `velocity` | `(N + E, 2)` | m/s at the P2 degrees of freedom: the `N` nodes, then the midpoints of `edges` |
| `edges` | `(E, 2)` | the node pairs (low, high) of those midpoints |
| `pressure` | `(N,)` | Pa at the nodes |
| `volumetric_flow_rate_per_depth` | dict | `{tag: m²/s}`, the outward flux `int u . n ds` through every boundary edge tag |
| `wall_shear_stress` | dict | `{tag: (E_tag,) Pa}`, the shear the fluid exerts on the wall: the component of the wall traction `-sigma n` (`n` the fluid's outward normal) along each edge as listed in `mesh.boundary_edges[tag]` (first node to second), at the edge midpoints. With edges listed along `+x`: `+mu du/dy` on a lower wall, `-mu du/dy` on an upper wall |
| `viscous_dissipation_per_depth` | float | `int 2 mu eps(u):eps(u)`, W/m |
| `pressure_error_estimate` | (N,) | Pa, the estimated error of `pressure` ([Error of the pressure](#error-of-the-pressure)) |

## Stability and refusals

Taylor–Hood P2–P1 satisfies the discrete inf-sup (LBB) condition on meshes in which every
triangle has a vertex off the velocity-prescribed boundary. An equal-order P1–P1 pair does not
and is not offered (`element_order=1` is refused). A triangle whose three vertices all carry
prescribed velocity — typically a corner triangle with two boundary edges — loses the condition
locally and leaves a spurious pressure mode; it is refused with a message to split or flip it
(`galerkin.mesh.rectangle_mesh` has such triangles at two corners). Also refused (`ValueError`;
`TypeError` for text): `mu <= 0` or complex, a point with two prescribed values (beyond the `1e-12` tolerance above), a nonzero net
flux through a fully prescribed boundary, unknown tags, nonfinite data, JAX/PyTorch values, a
disconnected mesh.

Velocity conditions that leave the fluid a rigid motion are refused too: a uniform velocity or a rotation has no viscous
stress, so a steady flow without a held velocity, driven by tractions alone, is not unique. Until 2026-12-24 such a flow
was returned with an arbitrary velocity, up to `1e13 m/s` and more. The axisymmetric form only needs a velocity held
along the axis.

## Formulation

`A = int 2 mu eps(phi_i):eps(phi_j)`, `B = -int psi_q div phi_j` and the loads are integrated by the
6×6 Gauss–Duffy product rule of galerkin's quadratic elements (exact for the polynomial
integrands with element-constant `mu`; a callback force is sampled at its points), traction
loads by 5-point Gauss on each edge. The saddle-point system `[[A, B^T], [B, 0]]` (with the mean
constraint when needed) is solved by sparse LU followed by two steps of iterative refinement,
with a normalised residual check (`1e-10`), for momentum and continuity each against its own terms.
From 12,000 unknowns and about 43 cells across the shorter side on (7,000 and about 21 after a first solve, when a nonlinear
or transient solver repeats it) the unknowns are
eliminated by nested dissection of the mesh with diagonal pivots, the velocities of a part before its pressures; below,
and when that solution fails the check or its velocity is estimated to be off by more than `1e-10` of the largest speed
(in very thin domains diagonal pivots are less accurate), SuperLU orders by COLAMD with partial pivoting, as everywhere before 2026-12-24.
A solve that went back to partial pivoting takes longer and is as good; the `galerkin` logger records it at level INFO.
Because the constant is in the pressure space, `int div u_h = 0` holds exactly when the net
boundary flux is zero; the mean-pressure multiplier `lambda` then vanishes
(`int div u_h + lambda |Omega| = 0`). The dissipation equals the work of the body force and the
boundary tractions (and of the reactions where velocity is prescribed) exactly in the discrete
problem.

## Validation

Cases and criteria were registered before results (pre-registration of 2026-12-07). Tests:
`tests/galerkin/test_stokes_solver.py`, meshes and exact solutions in `tests/galerkin/stokes_cases.py`.

| Case | Criterion | Measured |
|---|---|---|
| S1a Poiseuille, velocity prescribed everywhere, zero-mean pressure | velocity, pressure, flow rate, wall shear exact to `1e-12` | pass |
| S1b Poiseuille, outlet traction | as S1a | pass |
| S2 Couette | exact to `1e-12`, `p = 0` | pass |
| S4 two-layer Couette, region viscosities `1e-3` / `5e-3` Pa s | exact to `1e-12` | pass |
| S3 manufactured `u = (pi sin²(pi x) sin(2 pi y), -pi sin(2 pi x) sin²(pi y))`, `p = cos(pi x) cos(pi y)`, `n = 8 ... 64` | last orders velocity L2 `>= 2.8`, H1 `>= 1.8`, pressure L2 `>= 1.8`; finest within `5.6e-4`, `3.0e-2`, `6.95e-2` | orders 2.99, 2.00, 2.98; finest `2.80e-5`, `9.80e-3`, `1.86e-4` (pressure error / interpolation error 0.76, reported) |
| `int div u_h`, net flux, multiplier | `<= 1e-12` of the scale | pass; `|lambda| <= 1.9e-13` |
| dissipation = body force + boundary work | `<= 1e-10` | pass (four setups, one with stress-free boundaries) |
| refusals | named errors | pass |

The S3 thresholds were derived before results from the interpolation errors of the exact
solution on the same meshes (velocity L2 `2.09e-5`, H1 `1.00e-2`, pressure L2 `2.46e-4` at
`n = 64`) and the discrete inf-sup constants of the mesh family (`beta_h` = 0.444, 0.441, 0.439,
0.437 for `n` = 8 ... 64): `||p - p_h|| <= 3 (mu |u - Iu|_1 / beta_h + ||p - Ip||)` and
`||u - u_h|| <= 3 (||u - Iu|| + (h/pi)(|u - Iu|_1 + ||p - Ip||/mu)/beta_h)`. The pressure
converged faster than its required order (2.98) on these structured meshes.

**Not judgeable as registered, post-result check:** the divergence criterion's registered scale,
`int |u . n|` over the boundary, is zero in S3 (the velocity vanishes on the boundary), so the
registered criterion reads `0 <= 0` and cannot judge. A post-result check with the scale
`int |div u_h|` passes (measured `|int div u_h| = 3.2e-16`); it is not the registered criterion.

**Changes after results** (criteria unchanged): (1) the wall shear on an upper wall had the wrong
sign — it was the component along the counterclockwise edge tangent, which runs `-x` there. The
comparison with the independent `refsol.stokes` channel solutions found it; the registered tests had
checked the upper wall against an expectation derived from that same tangent convention, so they agreed
with it. The value is now taken along each edge as listed. (2) Coinciding prescribed values at a corner
are compared to a relative `1e-12` instead of exactly, so a callback such as `U y / h` that differs from
the wall value `U` only by rounding is accepted (a usability change; a real conflict, e.g. `1e-9`
relative, is still refused). (3) Two steps of iterative refinement follow the sparse LU solve. A
round-off spread measurement made after the results found the problem: the S3 pressure (`n = 16`)
moved by up to `3.9e-10` relative between SuperLU column orderings (`MMD_AT_PLUS_A` against the default
`COLAMD`; velocity `5.4e-13`), so a platform with a different ordering could have come close to the
`1e-10` stored-value gate. With refinement the spread is at most `1.3e-13` (velocity `1.4e-15`), and
the refined pressure differs from the earlier solve by `6.5e-12`. No threshold changed; a post-result
test holds the spread over four orderings to `1e-12` (a threshold set after that measurement).

## Axisymmetric form

`coordinate_system="axisymmetric"` solves flow without swirl in the meridional `(r, z)` half plane, with
`r >= 0` and velocity `(u_r, u_z)`. It applies to `solve_stokes` and to
[`solve_navier_stokes`](navier_stokes.md).

- **Measure:** `2 pi r dr dz`. The viscous form gains the hoop strain `u_r / r`, and the divergence
  form gains the term `-int q v_r 2 pi` that comes from the weight `r`. Every term except the hoop
  term is a polynomial and is integrated exactly by the 6×6 rule. The hoop term
  `4 pi mu int N_i N_j / r` uses a 12×12 Gauss–Duffy rule collapsed at each triangle's first vertex in
  `(r, z)` order (smallest `r`, ties by smallest `z`), so the rule does not depend on the vertex order. Before any results, the registration measured the 6×6 rule against 12×12 at up to
  `4.3e-7` and 12×12 against 24×24 at `<= 1.1e-14`.
- **Axis:** every velocity degree of freedom on `r = 0` gets `u_r = 0` automatically. `u_z` and the
  pressure are natural there. The axis is not a boundary, so a traction on it, a nonzero `u_r`
  prescribed there and nodes with `r < 0` are refused. With velocity prescribed on every other
  boundary, the pressure has a zero mean in the `2 pi r` measure. The axis is detected by the exact
  test `r == 0.0` on the degree-of-freedom coordinates, so nodes meant to lie on the axis must have
  `r` exactly `0.0`; a node at `r = 1e-17` is treated as off the axis.
- **Result:** `AxisymmetricStokesResult` (and `AxisymmetricNavierStokesResult`), with totals over the
  revolution:
  - `volumetric_flow_rate` (m³/s);
  - `viscous_dissipation` (W, the hoop strain included);
  - `reaction_force` {tag: N}, the axial reaction at the tag's prescribed degrees of freedom, which is
    the force the boundary exerts on the fluid. The drag on a body held by that tag is its negative.

**Validation.** The cases and criteria were registered before results on 2026-12-08, with two
revisions also made before results. The tests are in `tests/galerkin/test_axisymmetric_stokes.py`,
and every error norm carries the measure `2 pi r`, with the hoop term in the H1 seminorm.

| Case | Criterion | Measured |
|---|---|---|
| Hagen–Poiseuille pipe, Stokes and Navier–Stokes (Re 1, 100) | exact to `1e-12`; Navier–Stokes equals Stokes | pass |
| Axial Couette flow between cylinders (`r = 0.5 ... 1`) | last orders velocity L2 `>= 2.7`, H1 `>= 1.8` | 3.00 / 2.00 |
| Manufactured solution regular on the axis, traction edge `z = 1`, Stokes and Navier–Stokes | last orders `>= 2.7 / 1.8 / 1.8` | 3.00 / 1.99 / 2.00 (both) |
| Stokes flow past a sphere, drag from the consistent reactions against `6 pi mu a U` | last order `>= 1.8` | **missed**: 1.51 (relative errors `1.1e-2`, `4.5e-4`, `8.5e-4`, `3.0e-4`) |
| The same drag, registered next attempt after the miss on a new geometric ladder (`R_o = 8`, radii graded geometrically, `(6, 12) ... (48, 96)`, mesh hashes fixed first; `test_a4_graded_sphere_drag_order`) | one error sign on the three finest levels, both their orders `>= 1.8`, each error `>= 10 ×` its round-off floor | met: orders 1.27, 1.82, 1.94 (relative errors `-3.9e-3`, `-1.6e-3`, `-4.6e-4`, `-1.2e-4`; floors `<= 2.8e-14`) |
| Navier–Stokes Jacobian; Newton's quadratic convergence (`r_{k+1} / r_k²` bounded); energy identity | `1e-10`; registered ratio rule | pass |
| Injections: hoop term off; the `v_r` divergence term off; the pressure dropped from the traction data | each breaks its criterion | pass |
| Blind comparison of the sphere case on the `(8, 16)` mesh with an independent scikit-fem implementation, Stokes and Navier–Stokes (`rho = 1`, `mu = 0.1`) | every quantity within `1e-10` (both round-off floors `< 2e-14`) | **missed**: Stokes velocity `6.7e-7`, pressure `7.6e-6`, drag `1.9e-9`, axis `u_z` `1.3e-7`; Navier–Stokes velocity `1.5e-6`, pressure `9.7e-6`, drag `2.8e-10`, axis `u_z` `1.2e-6` |
| The same blind comparison, retried after a new registration fixed a common hoop rule on both sides (a 12×12 Duffy rule on every triangle, collapsed at its first vertex in `(r, z)` order) | every quantity within `1e-10` (both round-off floors `<= 2.9e-14`) | met: largest difference `1.2e-14` (Stokes pressure), every other quantity `<= 9.5e-15` |
| Injection: the axis condition off | must break the manufactured case | **not met**: still converges at 2.90 and 2.98 |
| The same injection, registered next attempt on a new manufactured solution (`psi = r² (1 - r²) cos(2 z)`, `n = 8, 16, 32`), with a threshold on the axis values of `u_r` derived from the hoop and viscous diagonals before the run | the axis values of `u_r` or the H1 order must reveal the missing condition | **not met**: orders unchanged (L2 2.97 / 2.99, H1 1.99 / 2.00), largest axis `u_r` `6.5e-6` at `n = 32`, below its threshold |
| The condition itself, registered 2026-12-22 after those two: the second manufactured solution at `n = 8, 16`, Stokes and Navier–Stokes (`rho = 1`) | `u_r` exactly `0.0` at every axis point; with the condition off, largest axis `u_r` `>= 1e-9` of the largest speed | met: `0.0`; with the condition off `6.8e-5` to `6.3e-4` m/s against a largest speed of 2 m/s |

These diagnoses were made after results and do not replace the judgement:
- **Sphere drag:** the drag error changes sign after the coarsest mesh. This suggests that the
  straight-edge geometric error and the discretization error partly cancel on the registered
  meshes. A finer mesh outside the registered ladder, `(64, 128)`, gives `8.2e-5` and an order of
  1.86.
- **Axis condition:** the hoop integral of an axis basis function, `int N_i² / r`, diverges
  logarithmically. Its large quadrature value acts as a weak penalty on `u_r` at the axis, which
  explains why turning the condition off does not break the case.
- **Blind comparison:** the differences are of the size of the hoop-quadrature difference between
  6×6 and 12×12 Duffy rules (up to `4.3e-7`). This engine's solution changes by at most `2e-9` with a
  6×6 hoop rule and by round-off with 24×24 or 40×40, so it is converged in its own quadrature. The
  other terms are polynomial in the `2 pi r` measure and integrated exactly (6×6 Gauss–Duffy on
  triangles, 5-point Gauss on edges). The independent side had integrated the hoop term with its
  16-point degree-8 triangle rule, which is not exact for that non-polynomial integrand. The retry,
  registered before it ran, fixed the hoop rule on both sides and met its threshold; the first comparison
  stays missed.

## Limits

- Steady creeping flow only: no inertia (Navier–Stokes), no time dependence, no free surface.
- Planar 2D or axisymmetric without swirl, Newtonian, incompressible; no 3D form; no slip or Navier-slip
  boundaries; no stabilised equal-order elements.
- Thin domains and large viscosity contrasts: the velocity error of the direct solve grows with the length over the gap, about `3e-16` times it
  ([Units and thin domains](#units-and-thin-domains)).
- Straight-sided triangles (no curved isoparametric edges); NumPy only, no derivatives.
- Very flat cells lose pressure digits to rounding. In an enclosed axisymmetric pipe flow (`8 × 8` rectangles split into
  triangles, radius over length raised) the relative pressure error is `4e-9` at a cell aspect ratio of 100, `8e-5` at
  1,000 and `1e-2` at 3,000; the velocity stays within `3e-13`. Factorizing the mean-pressure condition with the rest
  gives errors of the same size (`5e-9`, `5e-5`, `6e-3`).
- Axisymmetric form: the convergence orders do not show a missing axis condition `u_r = 0`. Two registered
  injections that turn it off were not met: on these smooth cases the hoop term's large axis entries act as a penalty
  that holds `u_r` near zero by itself, so the condition and its absence give the same orders. The
  condition is always imposed; a test that reads `u_r` on the axis detects its absence. The registered sphere-drag order was not met on the first ladder (1.51) and met on the
  registered next ladder (1.82, 1.94); the first verdict stands.
- The S3 pressure comparison with the stored scikit-fem values is `8.0e-11`, inside the `1e-10`
  threshold but with a margin of only 1.25×. Whether it holds with another operating system's libm
  or BLAS has not been checked: independent implementations differ by `4–8e-11` in pressure and about
  `1e-13` in velocity.
