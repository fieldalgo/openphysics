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
| `prescribed_velocity` | `{tag: velocity}` in m/s on tags of `mesh.boundary_edges` (their nodes and edge midpoints) or `mesh.boundary` (the nodes, and the midpoints of exterior edges between two of them): a constant `(u_x, u_y)` or a callback `(x, y) -> (..., 2)`. A point on two tags (a corner) keeps its first value; values that differ by more than `1e-12` of the larger of the two (or of the tag's largest boundary speed) are refused. |
| `traction` | `{tag: traction}` in Pa on exterior boundary tags: `sigma n`, `n` outward, constant or callback. Boundaries in neither mapping are stress-free. |
| `body_force_density` | `f` in N/m³: a constant 2-vector or a callback `(x, y) -> (..., 2)`. |
| `element_order` | `2`, Taylor–Hood, the only element offered. |

When the velocity is prescribed on the whole boundary, the pressure is fixed by a zero mean
(`int p = 0`, one Lagrange multiplier) and the prescribed velocity must carry zero net flux.
Otherwise any natural boundary fixes the pressure.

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

## Formulation

`A = int 2 mu eps(phi_i):eps(phi_j)`, `B = -int psi_q div phi_j` and the loads are integrated by the
6×6 Gauss–Duffy product rule of galerkin's quadratic elements (exact for the polynomial
integrands with element-constant `mu`; a callback force is sampled at its points), traction
loads by 5-point Gauss on each edge. The saddle-point system `[[A, B^T], [B, 0]]` (with the mean
constraint when needed) is solved by sparse LU followed by two steps of iterative refinement,
with a normalised residual check (`1e-10`).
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

## Limits

- Steady creeping flow only: no inertia (Navier–Stokes), no time dependence, no free surface.
- Planar 2D, Newtonian, incompressible; no axisymmetric or 3D form; no slip or Navier-slip
  boundaries; no stabilised equal-order elements.
- Straight-sided triangles (no curved isoparametric edges); NumPy only, no derivatives.
- The S3 pressure comparison with the stored scikit-fem values is `8.0e-11`, inside the `1e-10`
  threshold but with a margin of only 1.25×. Whether it holds with another operating system's libm
  or BLAS has not been checked: independent implementations differ by `4–8e-11` in pressure and about
  `1e-13` in velocity.
