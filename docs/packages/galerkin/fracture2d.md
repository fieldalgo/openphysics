# Crack-tip J-integral and stress intensity factors (2D)

[한국어](../../locales/ko/pages/packages/galerkin/fracture2d.md)

`galerkin.fracture.crack_tip_integrals` post-processes a [2D elasticity](elasticity2d.md) result at a crack tip. For each integration annulus it returns:

- the J-integral (N/m)
- the stress intensity factors K_I (opening) and K_II (sliding), in N/m^(3/2), the same as Pa·m^(1/2)
- the energy release rate from them, (K_I^2 + K_II^2) / E'

Import the submodule explicitly.

```python
import numpy as np
from galerkin.elasticity import solve_elasticity
from galerkin.fracture import crack_tip_integrals
from galerkin.mesh import Mesh, rectangle_mesh

grid = rectangle_mesh(2.0, 2.0, 40, 40)
nodes, triangles = grid.nodes - 1.0, grid.triangles.copy()
slit = np.flatnonzero((np.abs(nodes[:, 1]) < 1e-12) & (nodes[:, 0] < -1e-12))     # the crack: x < 0 on y = 0
copy = np.arange(len(nodes))
copy[slit] = len(nodes) + np.arange(len(slit))                                    # its lower face gets its own nodes
below = nodes[triangles].mean(axis=1)[:, 1] < 0
triangles[below] = copy[triangles[below]]
nodes = np.vstack([nodes, nodes[slit] - [0.0, 1e-9]])
edges = {side: grid.boundary_edges[side] for side in ("bottom", "top")}
mesh = Mesh(nodes, triangles, {side: np.unique(e) for side, e in edges.items()}, edges, grid.regions, grid.region_names)

right = int(np.argmin(np.hypot(*(nodes - [1.0, 0.0]).T)))
upper = int(np.argmin(np.hypot(*(nodes - [1.0, 1.0]).T)))
supports = {(right, 0): 0.0, (right, 1): 0.0, (upper, 0): 0.0}                    # only the rigid motion
loads = {"top": (0.0, 1e6), "bottom": (0.0, -1e6)}
result = solve_elasticity(mesh, youngs_modulus=200e9, poisson_ratio=0.3, plane="strain",
                          prescribed_displacement=supports, traction=loads)
tip = crack_tip_integrals(result, mesh, position=(0.0, 0.0), crack_direction=(1.0, 0.0),
                          youngs_modulus=200e9, poisson_ratio=0.3, plane="strain",
                          integration_annulus_radii=[(0.2, 0.6)], traction=loads)
tip.j_integral, tip.opening_stress_intensity_factor, tip.sliding_stress_intensity_factor
```

## The crack in the mesh

The crack is part of the mesh: its two faces are boundary edges, and the nodes of the two faces are distinct. galerkin's 2D mesh check refuses coincident nodes, so a crack given as a slit with coincident nodes is refused before any solve. **Give it as a notch:** move the nodes of one face a small distance δ off the other. The faces meet at the tip node, which they share.

- The validation below uses δ = 1e-9 of the body size.
- The two faces must lie within 1e-6 of the tip's element size of the crack line behind the tip. That is how a crack face is recognised.
- Changing the mesh check to accept slits is a separate change, not made here.

## Equations

In crack-tip coordinates (x1 along `crack_direction`, x2 to its left), with a weight q equal to 1 inside r_in, 0 outside r_out and linear in between (the P1 interpolant of its nodal values):

    J   = sum over triangles of area * (sigma_ij du_i/dx1 - W delta_1j) dq/dxj,   W = sigma : epsilon / 2
    I_m = integral of (sigma_ij du^aux_i/dx1 + sigma^aux_ij du_i/dx1 - sigma : epsilon^aux delta_1j) dq/dxj
    K_I = E' I_1 / 2,  K_II = E' I_2 / 2,  E' = E (plane stress) or E / (1 - nu^2) (plane strain)

- The auxiliary fields are the Williams near-tip fields of unit K_I and of unit K_II, with κ = 3 − 4ν (plane strain) or (3 − ν)/(1 + ν) (plane stress).
- On a P1 triangle the stress, the strain and the displacement gradient are constant, and so is the gradient of q. **One point per triangle integrates J exactly.**
- The auxiliary fields are smooth where dq/dx is not zero (r_in ≤ r ≤ r_out). They are integrated with Dunavant's 7-point rule of degree 5.

## What is checked (refused with `ValueError`)

- `position` must be a mesh node, and `crack_direction` a unit vector (to 1e-12).
- r_in must exceed the largest edge of the triangles at the tip, and r_out must exceed r_in.
- The annulus may meet the boundary only along the crack faces. Behind the tip, both faces must reach r_out.
- Material: on every triangle with a node inside r_out, the result's stress must be the given E, ν and plane times its strain, to 1e-9 of the largest stress there. That is what J's path independence needs. It refuses:
  - a region of another material, even one 1e-6 off in E
  - a result solved for the other plane
  
  Regions themselves are not counted: a notched mesh is often two regions of one material.
- Loads: a non-zero body force on a triangle inside r_out, or a non-zero traction on a crack face inside r_out, is refused when the load definition is given, as `body_force_density` and `traction` in `solve_elasticity`'s form. When neither is given, the result says `loads_checked=False`.

Text quantities, JAX and PyTorch values and 3D meshes raise `TypeError`.

## A thermal strain

`result` may also be a [`solve_thermoelasticity`](thermoelastic_tutorial.md) result, with no other argument. The temperature rise θ = T − T_ref (the snapshot's nodal values) and α are read from it. `youngs_modulus`, `poisson_ratio` and `plane` must be the result's own, and region tables are refused. J gains the thermal term, and so does each interaction integral:

    J = ∫ (σ_ij ∂u_i/∂x1 − W δ_1j) ∂q/∂x_j dA + ∫ α σ_kk ∂θ/∂x1 q dA,   W = ½ σ_ij ε^m_ij,  ε^m = ε − α θ δ_ij
    I = ∫ (σ_ij ∂u^aux_i/∂x1 + σ^aux_ij ∂u_i/∂x1 − σ_kl ε^aux_kl δ_1j) ∂q/∂x_j dA + ∫ α σ^aux_kk ∂θ/∂x1 q dA

- The thermal terms carry q itself, not ∂q/∂x. They are integrated over the whole disc r < r_out (every triangle with a node where q > 0), the triangles at the tip included, not only over the annulus where ∂q/∂x ≠ 0. Integrated over the annulus alone, J would depend on the path.
- Inside r_in the auxiliary trace σ^aux_kk grows like r^(−1/2). The 7-point rule integrates it there only approximately, which is part of the discretization error the validation measures.
- σ_kk is the 3D trace: σ_zz enters in plane strain, and so does W's zz term.
- The stress is linear inside a triangle, so every term is evaluated at the 7 Dunavant points.
- The material check becomes stress = D (ε − ε^th).
- The derivation is in the module docstring: the divergence of the J integrand, and the validation's closed form for an insulated crack in a uniform heat flux, K_II = −√π E α q0 a^(3/2) / (4k), divided by 1 − ν in plane strain.

The thermal path's own limits:
- On a notched mesh whose lower face is δ off the crack line, a uniform temperature change (free expansion: no in-plane stress, and σ_zz = −E α θ in plane strain) does not give zero. Measured on the validation discs (h = R/32 and R/64):
  - J in plane strain: the zz term of the energy density, W = ½ E (α θ)², times the slant of the lower face's first segment at the tip, J = W δ. That is ½(1 − ν²) δ/R of E′ (α θ)² R, 0.455 δ/R at ν = 0.3. In plane stress J is at rounding level.
  - K_II: the auxiliary field's traction on the notch face against the free-expansion displacement gradient, 0.65 δ/R (plane stress) to 0.85 δ/R (plane strain) of E′ α |θ| √R. K_I is at rounding level.
  - Both scale with δ: at δ = 1e-9 R they are below 1e-9 of those scales.
- Where two loads' K partly cancel, J against (K_I² + K_II²)/E′ can differ by a few percent, because the difference is relative to a small J.

## Is the mesh fine enough?

`crack_tip_error_estimate(result, mesh, position=..., crack_direction=..., youngs_modulus=..., poisson_ratio=..., plane=...,
integration_annulus_radii=..., prescribed_displacement=supports)` estimates how far K_I and K_II are off because of the mesh. It
returns two arrays of shape (annuli, 2), in N/m^(3/2), with a column each for K_I and K_II.

- K is a linear functional of the displacement. Its error is therefore the energy product of two errors: that of the solution, and that
  of the solution loaded by the functional. Each is taken as the nodal average of the stress less the stress.
- The first array, `sums`, adds the products of all triangles. It has the sign of the exact value less the computed one.
- The second, `sizes`, adds their absolute values. Where it is many times `sums`, parts of the error cancel and `sums` says little.
- It is an indicator, not a bound. On the edge cracks of the [`edge_crack` documents](../simcase/mechanics2d.md#grids-too-coarse-for-the-crack), the
  error of K_I was 1.4 to 2.2 times `sums` in 80 % of 224 cases with nine loads, and 0.55 to 3.6 times in 90 % of 141 cases of a review whose loads mostly cancel or lean. Those documents warn on 1.5 |`sums`| + 0.4 `sizes`.
- It factors the stiffness of the whole body once more. It takes one material in the whole body and no thermal strain.

## Limits

- 2D, P1, small strain, homogeneous isotropic linear elasticity around the tip, a straight crack inside the annulus.
- No interface (bimaterial) crack, the delamination case.
- No crack growth here: [crack_growth](crack_growth.md) takes a table of K values.
- 2D only: for a 3D crack front see [fracture3d](fracture3d.md).
- On quasi-uniform meshes, J and K converge at first order in h: the crack-tip singularity limits every element order. Quarter-point and enriched elements are not provided.

## Validation

The criteria were registered on 2026-12-08, before any result:

- **Modified boundary layer:** a disc of radius R with a notch along θ = π, the Williams displacement of modes I, II and mixed prescribed on its outer nodes, plane strain and plane stress.
  - At h = R/128 on the annulus (0.2 R, 0.6 R):
    - J, K_I and K_II within 1 % of exact
    - the mixed phase angle within 0.5°
    - the spurious mode within 1 % of the other
  - the three annuli within 1 % of each other
  - J against (K_I^2 + K_II^2)/E' within 1e-2
  - the observed order of the J error between R/64 and R/128 in [0.75, 1.35]
- **Comparison:** a center-cracked plate against the Tada–Paris–Irwin handbook form, reported only, plus a blind same-mesh comparison with stored scikit-fem values, run in the suite (see below).

`tests/galerkin/test_fracture2d.py` runs the R/128 gates in every full run (marked `slow`, about 70 s on one thread). Every run checks:
- the auxiliary fields against their constitutive law
- the quadrature
- the refusals
- that two processes give the same bytes

At R/128, J, K_I and K_II are within 0.39 % of exact, the mixed phase angle within 0.002°, the spurious mode at most 1.2e-5 of the other, the three annuli within 2.5e-6 of each other, J against (K_I^2 + K_II^2)/E' within 6.3e-4 on every mesh, and the observed order of the J error 1.06 (plane strain and plane stress). `tests/galerkin/test_crosscheck_skfem_fracture2d.py` compares J, K_I and K_II with stored scikit-fem values (an independent P1 solve with its own integrals, scikit-fem not imported by the test) on the same meshes, which it rebuilds with meshine `candidate_order="canonical"` and checks by SHA-256 first; threshold 1e-10, fixed before the comparison. It agrees to 2.4e-13 (2026-12-13, the same on Linux x86_64 with numpy's AVX-512, AVX2 and baseline kernels; macOS and Windows not measured, a platform that meshes differently fails the hash check). The first comparison (2026-12-08, 1.04e-12) used meshes from meshine's former candidate order, which depended on the CPU's SIMD level, so it could not run in the suite; the stored values were regenerated on the canonical meshes after the maintainer's approval, the threshold unchanged. All the criteria above are met.

The thermal path's criteria were registered on 2026-12-08, before any result, and are checked by `tests/galerkin/test_fracture2d_thermal.py`. Met:
- the insulated crack in a uniform heat flux at h_tip = a/128: K_II within 0.33 % of the closed form (registered 3 %), the spurious K_I below 2e-6 of K_II
- the observed order of the K_II error between a/64 and a/128: 0.80 (plane strain) and 0.78 (plane stress), window [0.6, 1.4]
- the three annuli within 1.03e-3 of each other at a/64 (registered 1 %)
- linearity of K for a thermal plus a shear load to 1e-10
- the thermal term's sign flipped, doubled and dropped each detected

Not met, and reported rather than asserted:
- free expansion on the notched mesh gives J and K of 4.6e-10 to 8.5e-10 of their scales, against the registered 1e-10 (the notch face's offset; see the thermal path's limits)
- for a thermal plus shear load whose K_II partly cancel, J against (K_I² + K_II²)/E′ differs by 2.4e-2 in plane strain, against the registered 2e-2

A second registration, also made before its results, checked by `tests/galerkin/test_fracture2d_thermal_retry.py`, does not replace the two unmet rows:
- the slit limit (met): free expansion at notch widths 1e-9, 1e-10 and 1e-11 R, extrapolated to zero width by least squares, gives J and K of at most 2.84e-12 of their scales, against 1e-10
- loads that add (not met): with the shear reversed so the thermal and shear K_II add, J against (K_I² + K_II²)/E′ is 2.51e-3 (plane strain) and 3.92e-3 (plane stress), within 2e-2, but a doubled thermal term in plane strain moves it only to 9.47e-3, not above 2e-2, so this check does not detect that fault

Why that check does not see the fault (measured after the results): in plane strain, with loads that add, doubling the thermal terms raises J by 0.620 and (K_I² + K_II²)/E′ by 0.633 of the correct J, so their difference hardly moves. The same fault is caught by the first registration's checks, where it puts K_II 66 % off the closed form (gate 3 %) and spreads the annuli by 49 % (gate 1 %).

## Platform limits

Recorded from the report-only platform run 49446883313; the test is unchanged, so on macOS and Windows it fails
in report-only runs. `tests/galerkin/test_crosscheck_skfem_fracture2d.py::test_stored_skfem_crack_tip_integrals`
first checks that the disc mesh is the one the stored scikit-fem integrals were computed on. On macOS-15 the disc
mesh has 25,174 nodes and on Windows-2022 25,075, against 25,083 on Linux, and its triangles and region tags
differ, so the mesh check fails before the integrals are compared.
