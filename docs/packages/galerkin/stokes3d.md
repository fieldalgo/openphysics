# 3D Stokes flow on Taylor–Hood tetrahedra

[한국어](../../locales/ko/pages/packages/galerkin/stokes3d.md)

`galerkin.stokes3d.solve_stokes_3d` solves steady, incompressible creeping flow in 3D,

    -div(2 mu eps(u)) + grad p = f,     div u = 0,     eps(u) = (grad u + grad u^T)/2,

with P2 velocity and P1 pressure (Taylor–Hood) on straight-sided tetrahedra. It follows the contract of the
2D [`solve_stokes`](stokes.md).

```python
from galerkin.mesh3d import box_mesh
from galerkin.stokes3d import solve_stokes_3d

mesh = box_mesh(2.0, 1.0, 0.5, 4, 2, 1)
result = solve_stokes_3d(
    mesh, dynamic_viscosity=1.0,
    prescribed_velocity={"y0": (0.0, 0.0, 0.0), "y1": (0.0, 0.0, 0.0),
                         "z0": (None, None, 0.0), "z1": (None, None, 0.0)},   # slip side walls
    traction={"x0": (2.0, 0.0, 0.0), "x1": (0.0, 0.0, 0.0)})
result.velocity, result.pressure, result.volumetric_flow_rate["x1"]
```

## Formulation

- **Form and boundaries.** The symmetric-gradient form makes the natural boundary condition the physical
  traction `sigma n = (-p I + 2 mu eps(u)) n`: zero traction is stress free and `-p_out n` is a pressure outlet.
- **Prescribed velocity.** `prescribed_velocity` fixes every P2 node of a tag's faces, from a constant vector or
  a callable of the node points. A component given as `None` stays free, with a natural traction component;
  on an axis-aligned face `(None, None, 0)` is a slip wall.
- **Pressure gauge.** With every component prescribed on the whole boundary, the pressure has a zero mean (one
  Lagrange multiplier), and a non-zero net boundary flux is refused.
- **Viscosity, mesh and loads.** `dynamic_viscosity` is a positive constant or a region table. `mesh` is a
  `Mesh3D` (lifted internally) or a `QuadraticMesh3D`. Body forces and tractions are integrated by collapsed
  Gauss–Legendre rules (5 × 5 × 5 in volume, 6 × 6 on faces).
- **Result.** `Stokes3DResult` holds the velocity at the vertices and edge midpoints and the pressure at the
  vertices. It also gives the outward `volumetric_flow_rate` per face tag, the `wall_shear_stress` (the
  tangential part of `-sigma n` at each face centroid) and the `viscous_dissipation` in W.
- **Solver.** A sparse LU of the saddle-point system (COLAMD ordering, two refinement steps).

Refusals:
- an element order other than 2: equal-order P1–P1 fails the discrete inf-sup condition;
- a tetrahedron whose four vertices all carry a fully prescribed velocity, a local loss of inf-sup stability
  (box meshes have them along wall corners; split them, see Validation);
- a non-zero net flux with the velocity prescribed on the whole boundary;
- more than 300,000 unknowns;
- a disconnected mesh, non-exterior or empty tags, a tag with every component `None`;
- a non-positive viscosity, and text for a quantity (TypeError).

The P2 basis, the viscous stiffness and the tetrahedron geometry come read-only from galerkin's quadratic
elasticity, through one adapter, `galerkin/_stokes3d_adapter.py`.

## Limits

- Stokes only: no inertia (Navier–Stokes), transients, curved P2 geometry, slip on faces that are not
  axis-aligned, periodic boundaries or iterative solvers.
- **Memory of the direct solve.**
  - Measured on the manufactured case at n = 16 (115,700 unknowns): 617 s and a peak of 8.7 GB.
  - The square duct at n = 16 (about 2.2e5 unknowns) exceeded a 15 GB limit.
  - The 300,000-unknown refusal was set without a memory measurement. Larger 3D Stokes systems can run out of
    memory on a 15 GB machine before the refusal applies.
- Taylor–Hood is weakly, not locally, divergence free. The element integrals of `div u` are about 1e-2 of
  `|u| h^2` (duct, n = 4).

## Validation

The cases and gates were registered before any code or result. Two amendments were made before any result:
- **Corner split.** The box meshes of D1 and D2 have tetrahedra with four wall vertices along two corner edges
  (24 to 192 per mesh). Each is split at its centroid into four.
- **Closed-form tractions.** The inlet and outlet tractions are the full closed-form `sigma n` (pressure and
  shear).

The cases:
- **D1 rectangular duct Poiseuille:** L = 2, cross-section 1 × b (b = 1, 0.5), mu = 1, G = 1. The exact profile is
  the Fourier series with 10,001 terms; the truncation tail is below 1e-8 of the centreline speed.
- **D2 manufactured 3D flow:** unit cube, with `u = w/mu` and `w = curl(phi, 0, phi)`,
  `phi = (x - 1/2)^2 sin(pi x) sin(pi y) sin(pi z)`, and `p = cos(pi x) sin(pi y) z`. There are five Dirichlet
  faces and a traction on z1. mu = 1, and also mu = (1, 3) split at x = 1/2, where the stress stays continuous.
- **E1 extruded plane Poiseuille:** no-slip on y, slip on z, closed-form tractions on x.

Relative errors and observed orders (finest pair 8 → 16; gates ≥ 2.8, ≥ 1.8, ≥ 1.8):

| Case | n = 16: velocity L2, H1, pressure | Orders 8 → 16 | Result |
|---|---|---|---|
| D2, mu = 1 | 8.7e-4, 1.0e-2, 1.6e-2 | 3.02, 1.98, 2.92 | pass |
| D2, mu = (1, 3) | 8.7e-4, 1.0e-2, 1.6e-2 | 3.01, 1.97, 2.92 | pass |
| D1, b = 0.5 | 6.0e-4, 1.1e-2, 7.6e-5 | 2.84, 1.81, 2.44 | orders pass |
| D1, b = 1 | n = 16 not evaluable (memory) | 4 → 8, not a gate: 2.83, 1.80, 2.46 | not evaluable |

- **Flow rate.** At n = 16 the gate was ≤ 1e-4. The aspect-2 duct gives −1.17e-4, so **this clause is not met**
  (prediction about 1e-5). The failing assertion is kept in a separate commit outside the batch. The square duct
  at n = 16 is not evaluable, and neither is its wall-shear report.
- **E1.** Exact: velocity 2.4e-15 and pressure 6.7e-16 of their scales, sections at z = 0, 0.25, 0.5 ≤ 2.4e-15.
  The 2D `solve_stokes` on the matching triangles gives 4.0e-15.
- **Identities.** Weak divergence ≤ 3.1e-16. Global divergence against the net flux ≤ 6.2e-16 of `int |u.n|`.
  The energy identity (dissipation against load and reaction power) ≤ 5.0e-16.
- **inf-sup (reported).** beta_h is 0.323 and 0.328 (enclosed cube, n = 2, 4) and 0.258 and 0.269 (open duct),
  inside the prediction of 0.2 to 0.45 with no fall.
- **Independent comparison.** An independent scikit-fem P2–P1 solve, computed blind from written definitions on
  the same meshes, data and quadrature (`tests/galerkin/reference_values/scikit-fem/stokes3d_taylor_hood.json`),
  agrees to 4.9e-15 (duct), 6.0e-15 (manufactured) and 3.3e-15 (extruded). The threshold is 1e-10, fixed before
  the values from both sides' rounding floors (≤ 4.5e-15). The mesh hashes are checked first.
- **Test runtime.** The default run takes about 2.5 minutes. The n = 16 levels are in the slow job: about 10
  minutes and 9 GB each.
