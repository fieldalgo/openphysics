# J-integral and stress intensity factors along a 3D crack front

[한국어](../../locales/ko/pages/packages/galerkin/fracture3d.md)

`galerkin.fracture3d.crack_front_integrals` post-processes a [3D elasticity](elasticity3d.md) result at the front of a planar crack. For each vertex of the front it returns:

- the J-integral (N/m)
- K_I (opening), K_II (sliding) and K_III (tearing), in N/m^(3/2), the same as Pa·m^(1/2)
- the energy release rate from them, (K_I² + K_II²)(1 − ν²)/E + K_III²(1 + ν)/E

The mesh is yours: nothing here makes or changes a mesh. Import the submodule explicitly.

```python
from galerkin import QuadraticMesh3D
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.fracture3d import crack_front_integrals

solid = QuadraticMesh3D.from_mesh(mesh)              # mesh: a Mesh3D with the crack as a slit
result = solve_elasticity_3d(solid, youngs_modulus=200e9, poisson_ratio=0.3,
                             prescribed_displacement=supports, traction=loads)
front = crack_front_integrals(result, solid, crack_faces=("crack_top", "crack_bottom"),
                              youngs_modulus=200e9, poisson_ratio=0.3,
                              integration_annulus_radii=[(0.2e-3, 0.4e-3)], traction=loads)
front.position, front.opening_stress_intensity_factor[0]      # (P, 3) in m, (P,) for the first pair of radii
```

## The crack in the mesh

- The crack is a slit in one plane. Its two faces are two exterior face tags with coincident but distinct vertices. They share only the vertices of the front, which is how the front is found.
- `crack_faces` is (upper, lower). The normal e2 points from the lower to the upper side, e1 in the crack plane away from the crack, and e3 = e1 × e2 along the front. K_I > 0 opens the crack. K_II > 0 and K_III > 0 move the upper side along +e1 and +e3.
- A front may be open or closed, and there may be several. `front_index` numbers them.
- An open front must end inside one flat exterior face. Those vertices are marked in `front_end`.
  - **Symmetry plane** (the front meets it at a right angle, to 4°, and it holds only the normal displacement) or **antisymmetry plane** (only the tangential displacement): the end gets the value of the whole body, and the K that is zero by symmetry is exactly 0.
  - **Any other face**, such as a free surface: the values at that end are not to be used, see [Limits](#limits). `on_symmetry_plane` is True only for ends of the first kind.
- An element edge inside the crack that joins two front vertices is refused. On quadratic tetrahedra its single midpoint would tie the two faces together.

Use `QuadraticMesh3D`. On the same mesh, linear tetrahedra are far less accurate (see [Accuracy](#accuracy-against-closed-forms)).

## Choosing the radii

The tube between r_in and r_out may meet only the crack faces and the faces at the ends of the front. r_out must also stay below 0.9 of the front's smallest radius of curvature. r_in must lie outside the first layer of elements at the front (`front_element_size`), otherwise the call is refused.

Measured on P2 meshes (with the refusal switched off): with r_in inside the first layer, K is up to 4.0 % off where r_in at one layer gives 1.2 %. On the circular crack below it is 1.9 % against 0.13 %. From one layer outward, K changes by less than 0.05 %. **Take r_in at 1 to 2 layers and r_out at 2 to 4 layers**, and give two pairs to see that they agree. On linear tetrahedra K keeps drifting with the radius.

Agreement between radii does not show that the mesh is fine enough: on the straight front the three tubes agree within 0.001 % while the error is 0.3 %.

## Equations

In crack-front coordinates, with q a vector field in the crack plane that is e1 on one front vertex, falls to zero at its neighbours along the front and between r_in and r_out, and is tangent to the end faces:

    J   = (1/A) ∫ (σ_ij ∂u_i/∂x_k − W δ_jk) ∂q_k/∂x_j dV,     W = σ : ε / 2,     A = the area the front sweeps under q
    I_m = (1/A) [ ∫ P_jk ∂q_k/∂x_j dV + ∫ (σ_ij ∂D_ij/∂x_k + ∂σ^a_ij/∂x_j ∂u_i/∂x_k) q_k dV − ∫ P_jk q_k n_j dA ]
    P_jk = σ_ij ∂u^a_i/∂x_k + σ^a_ij ∂u_i/∂x_k − σ : ε^a δ_jk,     D = sym grad u^a − ε^a
    K_I = E' I_1 / 2,   K_II = E' I_2 / 2,   K_III = μ I_3,   E' = E / (1 − ν²)

- The auxiliary fields (a) are the plane-strain and antiplane near-tip fields of unit K, carried along the circle that osculates the front.
- The second integral is the correction for a curved front, where those fields are neither compatible nor in equilibrium. J needs none.
- The last integral runs over the faces at the ends of the front, whose conditions the auxiliary field does not satisfy. On a symmetry plane it is left out: it would be zero in the exact solution, and the finite-element stress only adds error.
- The derivation is in the module docstring.

## What is checked (refused with `ValueError`)

- the tags, the shared front, one plane, faces that face each other, one flat face at each end
- the radii, as above, and a tube that reaches another front
- the material: inside r_out the result's stress must be the given E and ν times its strain, to 1e-9. A second material or a thermal strain is refused.
- the loads: any nodal load of the result inside r_out (a body force, or a traction on a crack face or on the face at the end of the front), whether or not you mention it, and a face at the end of the front that is held at a displacement varying over it. J is wrong for each of these. `traction` and `body_force_density` are checked as well when given. `loads_checked` is True only when you gave both (`traction={}` if there is none).

**Overlapping faces.** A linear solution lets the crack faces pass through each other. Where K_I is below −1 % of the front's largest |K|, `faces_overlap` is set and one `CrackClosureWarning` is issued. The values are not changed, and they do not describe a closed crack.

## Limits

- Planar cracks in one isotropic, linear elastic material. No interface crack, no crack-face load, no thermal strain, no contact between the faces.
- No half model that uses the crack plane as a symmetry plane, no quarter-point or enriched elements, no crack growth direction.
- **At a free surface neither K nor J is defined at the end of the front.** The singularity at such a corner is not the square-root one, so K has no meaning there and J depends on the size of the elements. The result still holds numbers for those vertices (`front_end` True, `on_symmetry_plane` False): averages over the last element edge. Do not use them, also not as the largest K of the front. The accuracy tests leave them out.
- **Single vertices scatter with the shape of the elements around them**, and less with distance from the front's ends. The scatter depends on the element size at the front, h, over the spacing of the front's vertices, Δs. On the straight front below (P2, h = Δs = 0.1 of the radius) J is off by 2.65 % at one inner vertex and 0.44 % at the other, while the mean over the front is 1.36 % off. When the mesh was rebuilt with the element diagonals mirrored from layer to layer, the error of J alternated between +7.5 and −4.9 % with nearly the same mean, and with Δs halved between +11.4 and −8.7 %. Refining h at fixed Δs reduces it. Compare neighbours before trusting one vertex, and average along the front if they alternate.
- NumPy results only. Verified on Linux only. Not available from simcase documents or Studio.

## Validation

The criteria were registered on 2026-12-23, before any J or K was computed. Errors are relative to the largest exact value on the front. The ends of a front are judged where they lie on a symmetry plane, and left out at a free surface. E and the lengths are scaled out; ν = 0.3 unless stated. h is the element size at the front.

### Accuracy against closed forms

A straight front in a cylinder of radius R (exact displacement on the surface), and a circular crack of radius a in a body of half width 8 a. P2, tube (0.2, 0.6) R or a (0.3, 0.6 at h = 0.2 a):

| Case | h | K error | K error, ends left out | J error | Registered at the finest h |
|---|---|---|---|---|---|
| Straight, mode I | R/10, R/20, R/40 | 2.40, 1.14, 0.53 % | 1.26, 0.63, 0.31 % | 5.06, 2.35, 1.07 % | K ≤ 1 %, J ≤ 2 % |
| Straight, mode II | same | 2.59, 1.26, 0.60 % | 1.31, 0.68, 0.35 % | 5.32, 2.58, 1.21 % | same |
| Straight, mode III | same | 3.51, 1.94, 0.97 % | 1.21, 0.80, 0.45 % | 7.50, 4.06, 1.96 % | same |
| Straight, K_I : K_II : K_III = 1 : 0.6 : 0.8 | R/20 | — | 0.65 % | 1.43 % | K ≤ 1 %, J ≤ 2 % |
| Circular, tension | a/5, a/10, a/20 | 0.56, 0.49, 0.36 % | 0.39, 0.36, 0.25 % | 5.07, 2.62, 1.32 % | K ≤ 2 %, J ≤ 4 % |
| Circular, shear | same | 1.05, 0.67, 0.62 % | 0.35, 0.20, 0.15 % | 7.17, 4.04, 2.56 % | same |
| Circular, bending | a/20 | 0.29 % | 0.29 % | 2.97 % | K ≤ 3 % |
| Circular, torsion | a/20 | 0.86 % | 0.62 % | 3.45 % | K ≤ 3 % |
| Embedded ellipse, a/c = 0.5, tube (0.2, 0.4) a | a/20 | 0.23 % | — | 1.37 % | K ≤ 3 % |

- The last observed orders of the straight front's J error are 1.13, 1.09 and 1.05 (registered ≥ 0.75). Convergence is first order at best, because the singularity limits every element order.
- On the straight front the other modes stay below 0.04 %, and G from K agrees with J to 0.05 %. On the circular crack G and J differ by up to 1.3 % in tension and 1.96 % in shear (registered 2 %).
- Circular crack in shear at h = a/10: K within 1.15, 0.67 and 0.96 % at ν = 0, 0.3 and 0.45 (registered 4 %). A body twice as wide changes K by 0.17 % (registered 0.5 %).

- **Three results hold only for the meshes of the tests** (front spacing Δs = 0.1 R and 0.098 a): the straight front in mode III, and G against J of the circular crack in shear. See the table below. The meshes are built with NumPy from closed formulas, so no mesher version can move them.
- The three tubes of the circular crack agree within 0.04 % in K at the finest mesh, in shear too. Without the terms for a curved front K_I would be 4 to 6 % off, K_II 35 to 56 % and K_III 8 to 9 % (h = a/10), and each would change from tube to tube.

**Other arrangements of the elements at the same h.** The registration gave h only. An independent review solved these cases again with the diagonals of the tetrahedra or the front spacing changed; the changed spacing was solved again here.

| Quantity, finest h | Limit | Mesh of the test | Diagonals changed | Δs halved |
|---|---|---|---|---|
| Straight, mode III, K | 1 % | 0.97 % (Δs = 0.1 R) | 0.41 and 0.97 % | **1.86 %** (Δs = 0.05 R) |
| Straight, mode III, J | 2 % | 1.96 % | 0.83 and 1.96 % | **3.87 %** |
| Circular, shear, G against J | 2 % | 1.96 % (Δs = 0.098 a) | **2.82 to 2.88 %** | not measured |

Registered, not met with other element arrangements: the straight front in mode III with Δs = 0.05 R gives K 1.86 % (limit 1 %) and J 3.87 % (limit 2 %), and G against J of the circular crack in shear with other diagonals gives 2.82 to 2.88 % (limit 2 %). The cause is the scatter of single vertices described under [Limits](#limits). An average along the front is planned.

**What to expect:** with P2 tetrahedra and h about 1/20 to 1/40 of the crack size, count on about 2 % in K and 4 % in J at a single vertex, not on the smaller numbers above.

**Linear tetrahedra**, reported without a criterion, on the same meshes:

| Case | h | K error | K error, ends left out | J error |
|---|---|---|---|---|
| Straight, mode I | R/10, R/20, R/40 | 12.5, 7.33, 4.45 % | 4.96, 2.31, 1.22 % | 25.6, 15.1, 9.07 % |
| Straight, mode II | same | 12.0, 7.33, 4.54 % | 4.32, 2.21, 1.22 % | 24.8, 14.9, 9.16 % |
| Straight, mode III | same | 10.6, 7.88, 5.48 % | 2.20, 1.61, 1.30 % | 21.7, 16.0, 11.1 % |
| Circular, tension | a/5, a/10, a/20 | 4.92, 3.61, 3.07 % | 2.75, 2.62, 2.55 % | 24.9, 15.8, 10.2 % |
| Circular, shear | same | 4.91, 3.53, 2.90 % | 2.92, 2.42, 2.01 % | 24.5, 15.3, 10.6 % |

The closed forms of the circular crack are equations (46), (54), (55), (60) and (68) of Nishioka, Zhou and Fujimoto, *J. Comput. Sci. Technol.* 2(1), 2008, 34–45. The ellipse is the infinite-body limit of equation (3) of the report below.

### Semi-elliptical surface crack

Newman and Raju, NASA TM-83200 (1981), equations (2a), (10), (11) and (16)–(21): a plate in tension, crack depth a, surface half length c, thickness t. The authors give the range 0 ≤ a/c ≤ 2, c/b < 0.5, and a/t < 1 for a/c > 0.2. They state agreement within about 5 % of their own finite-element results for a/t ≤ 0.8, except where the front meets the free surface. **So this comparison cannot show an accuracy better than 5 %.** Table I of NASA TP-1578 (1979) holds those finite-element results; the equation was fitted to them, so the two are not independent.

h = a/20 at the deepest point, c/b = c/h = 0.2, registered within 5 % of the equation for 2φ/π ≥ 0.25 (φ = 0 at the surface):

| a/c, a/t | Tube | K_I against the equation, 2φ/π from 0.25 to 1 | against table I, same range |
|---|---|---|---|
| 1, 0.2 | (0.30, 0.60) a | +1.0 to −0.1 % | +0.3 to +0.6 % |
| 0.6, 0.4 | (0.26, 0.51) a | −0.8 to −2.0 % | −0.1 to +0.7 % |
| 0.4, 0.6 | (0.17, 0.34) a | −2.4 to −4.2 % | −2.2 to −3.2 % |

Nearer the surface, where nothing is judged, K_I is within 2.7 % of the equation and 4.1 % of the table. The tube shrinks with the front's radius of curvature at the surface, a²/c.

### Identities and an independent code

- **J is the derivative of the discrete energy.** Moving the mesh by ±δq changes the potential energy by −J A within 1e-6 (registered), for a straight and a circular front, P1 and P2, mixed loads.
- **Independent code.** Stored scikit-fem 12.0.2 values on two small P2 meshes with mixed loads. Its integrals are written in Cartesian axes with automatic derivatives, without the curvature formulas used here. Displacement agrees to 1.8e-13 and J and K to 2.4e-13 (registered 1e-8 and 1e-7). Both codes have the same author; the stored values were committed before the comparison.
- **Ends at free faces** with ν = 0, where the plane-strain field leaves the end faces free and K is exact up to the ends: within 1.5 % at h = 0.1 R (test limit 3 %). Without the end-face integral a false K_III of 64 % appears.
- **Curvature terms** against finite differences of the auxiliary fields.
- Loads add and scale, rigid motion and renumbering change nothing, and lengths from 1e-9 to 1e3 m and stresses from 1e-6 to 1e12 Pa give the same dimensionless values, all to 1e-9.

Each of these faults, put in on purpose, fails a test: the W term of J dropped, the gradient of q along the front dropped, the curvature terms dropped, the end-face integral dropped, K_II and K_III swapped, E' used for K_III, the plane-stress modulus, q not made tangent to the end faces, symmetry planes treated as any face, K_I and K_II not set to 0 on an antisymmetry plane, the front taken as straight, and the hat function's area replaced by the whole front's.

### Changed after the registration

- **Loads are now found from the result's nodal forces.** An independent review showed that a traction on the face at the end of the front gave a wrong J there (−0.35 for 2.23) with `loads_checked=True`, and that `loads_checked` was True when only one of the two loads had been given.
- **The ends on symmetry planes were first left out of the judgement.** An independent review pointed out that the largest K_II and K_III of the shear case lie there. Judged with the first version, they failed: circular crack in shear 4.8 % (limit 2 %), straight front 2.4 % (limit 1 %), at the finest meshes. The treatment of symmetry planes above was then added, and the thresholds were not changed.
- The end-face integral of I was missing from the first version, which gave K_III 7.6 % off next to a symmetry plane in shear. It was derived and added before the results above.
- A position along the front is now measured between the normal planes of its vertices. The first version took the nearest point of the front polygon, which jumps at the vertices.
- The straight front's meshes refine everywhere from level to level (the rings' growth factor is 1.4, 1.4^½, 1.4^¼), not only at the front. The registration gave h only.
- **Shear, bending and the ellipse's tension are applied as displacements.** The outer faces get the displacement of the uncracked body, not a traction. Under tractions the conjugate gradients reached their cap on the finest mesh, and factoring it took over 7 GB. Shear under tractions, factored, gave 0.14 % without the ends. The circular crack in tension keeps its tractions: with displacements its K error was 0.47, 0.42 and 0.51 %, so it did not fall at every step as registered, because the influence of the finite body then exceeds the mesh error.
- The ellipse uses the tube (0.2, 0.4) a: its smallest radius of curvature is a/2, so the registered (0.2, 0.6) a cannot be used.

```sh
python -m pytest -q tests/galerkin/test_fracture3d.py tests/galerkin/test_crosscheck_skfem_fracture3d.py
python -m pytest -q -s tests/galerkin/test_fracture3d_accuracy.py                                  # about 9 minutes
OPENPHYSICS_CRACK3D_FULL=1 python -m pytest -q -s tests/galerkin/test_fracture3d_accuracy.py       # every case above
```

The default run judges the straight front in mode III and in mixed mode, shear at h = a/10 for three values of ν, the surface crack a/c = 0.4, a/t = 0.6, and the life of [crack growth](crack_growth.md). The other cases of the tables run only with `OPENPHYSICS_CRACK3D_FULL=1`: about 50 minutes on one thread, up to 5.2 GB. The tables hold the results of the last full run (2026-12-23, Linux, Python 3.12).
