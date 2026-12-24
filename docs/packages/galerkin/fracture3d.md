# J-integral and stress intensity factors along a 3D crack front

[한국어](../../locales/ko/pages/packages/galerkin/fracture3d.md)

`galerkin.fracture3d.crack_front_integrals` post-processes a [3D elasticity](elasticity3d.md) result at the front of a planar crack. For each vertex of the front it returns, averaged over the front's edges near it:

- the J-integral (N/m)
- K_I (opening), K_II (sliding) and K_III (tearing), in N/m^(3/2), the same as Pa·m^(1/2)
- the energy release rate from them, (K_I² + K_II²)(1 − ν²)/E + K_III²(1 + ν)/E

The values of single vertices are there too, under names that begin with `vertex_`. They are for checking, see [Averages along the front](#averages-along-the-front).

The mesh is yours: nothing here makes or changes a mesh. Import the submodule explicitly.

```python
import numpy as np
from galerkin import Mesh3D, QuadraticMesh3D
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.fracture3d import crack_front_integrals
from galerkin.mesh3d import box_mesh, tag_faces_by_node_sets

# a strip 20 mm wide (x), 4 mm thick (y) and 40 mm high (z), with an edge crack 10 mm deep at half its height.
# The crack tip must lie on a plane of vertices: here every 2 mm in x. For another depth change the divisions too.
box = box_mesh(20e-3, 4e-3, 40e-3, 10, 2, 20)
x, z, middle = box.nodes[:, 0], box.nodes[:, 2], np.isclose(box.nodes[:, 2], 20e-3)
lower = np.flatnonzero(middle & (x < 9.9e-3))        # the vertices of the crack, without its front
copy = np.arange(len(x))
copy[lower] = len(x) + np.arange(len(lower))         # the same places again, for the elements above the crack
nodes, tets = np.vstack([box.nodes, box.nodes[lower]]), box.tets.copy()
above = z[tets].mean(axis=1) > 20e-3
tets[above] = copy[tets[above]]
tip = np.flatnonzero(middle & np.isclose(x, 10e-3))
sides = {name: np.union1d(on, copy[on]) for name, on in box.boundary.items()}
mesh = Mesh3D(nodes, tets, tagged_faces=tag_faces_by_node_sets(Mesh3D(nodes, tets), {
    **sides, "crack_top": np.union1d(copy[lower], tip), "crack_bottom": np.union1d(lower, tip)}))

solid = QuadraticMesh3D.from_mesh(mesh)
rollers = {(int(n), 1): 0.0 for n in np.flatnonzero(np.isin(solid.nodes[:, 1], [0.0, 4e-3]))}      # plane strain
corners = {(int(sides["x1"][0]), 0): 0.0, (int(sides["x1"][0]), 2): 0.0, (int(sides["x1"][-1]), 0): 0.0}
loads = {"z0": (0, 0, -100e6), "z1": (0, 0, 100e6)}                                                # Pa
steel = dict(youngs_modulus=200e9, poisson_ratio=0.3)
result = solve_elasticity_3d(solid, **steel, prescribed_displacement={**rollers, **corners}, traction=loads)
front = crack_front_integrals(result, solid, crack_faces=("crack_top", "crack_bottom"), **steel,
                              integration_annulus_radii=[(3e-3, 6e-3)], traction=loads)
print(front.position[:, 1])                                # m, along the front
print(front.opening_stress_intensity_factor[0] / 1e6)      # MPa m^(1/2), for the first pair of radii: 47.4 to 47.7
```

Tada's handbook equation for this strip gives 49.9 MPa·m^(1/2). The mesh above is coarse, only five elements deep in the crack, so K is 4.6 % low.

## The crack in the mesh

- The crack is a slit in one plane. Its two faces are two exterior face tags with coincident but distinct vertices. They share only the vertices of the front, which is how the front is found.
- `crack_faces` is (upper, lower). The normal e2 points from the lower to the upper side, e1 in the crack plane away from the crack, and e3 = e1 × e2 along the front. K_I > 0 opens the crack. K_II > 0 and K_III > 0 move the upper side along +e1 and +e3.
- A front may be open or closed, and there may be several. `front_index` numbers them.
- An open front must end inside one flat exterior face. Those vertices are marked in `front_end`.
  - **Symmetry plane** (the front meets it at a right angle, to 4°, and it holds only the normal displacement) or **antisymmetry plane** (only the tangential displacement): the end gets the value of the whole body, and the K that is zero by symmetry is exactly 0.
  - **Any other face**, such as a free surface: the values at that end are nan, see [Limits](#limits). `on_symmetry_plane` is True only for ends of the first kind. It is one mark for all pairs of radii: if the face carries a load that only the larger tubes reach, it is False, although the smaller tubes still give the right values of the symmetry plane there. `end_loaded` tells the pairs apart.
- An element edge inside the crack that joins two front vertices is refused. On quadratic tetrahedra its single midpoint would tie the two faces together.

Use `QuadraticMesh3D`. On the same mesh, linear tetrahedra are far less accurate (see [Accuracy](#accuracy-against-closed-forms)), and a `LinearCrackElementsWarning` says so: in the example above K falls from 47.6 to 41.1 MPa·m^(1/2).

## Choosing the radii

The tube between r_in and r_out may meet only the crack faces and the faces at the ends of the front. r_out must also stay below 0.9 of the front's smallest radius of curvature R, or the call is refused. The elements that r_out cuts reach beyond it. Where an integration point comes nearer than 0.1 R to the centre of curvature, a `CrackCurvatureWarning` says so: the auxiliary fields are singular there. K_II and K_III at the ends of flat ellipses in shear were up to 1.5 times the front's largest K off, while J was right. Take a smaller r_out or smaller elements then. In the cracks measured, K was within 0.5 % of a smaller tube's wherever the points stayed 0.06 R away. r_in must lie outside the first layer of elements at the front (`front_element_size`), otherwise the call is refused.

Measured on P2 meshes (with the refusal switched off): with r_in inside the first layer, K is up to 4.0 % off where r_in at one layer gives 1.2 %. On the circular crack below it is 1.9 % against 0.13 %. From one layer outward, K changes by less than 0.05 %. **Take r_in at 1 to 2 layers and r_out at 2 to 4 layers**, and give two pairs to see that they agree. On linear tetrahedra K keeps drifting with the radius.

Agreement between radii does not show that the mesh is fine enough: on the straight front the three tubes agree within 0.001 % while the error of single vertices is 0.5 %.

## Averages along the front

K at a single vertex depends on the shape of the few elements around it. From vertex to vertex it can jump by several percent with an unchanged mean, and a finer mesh hardly helps when the shapes repeat. So `j_integral`, the three K, `energy_release_rate` and `faces_overlap` are averages along the front: at each vertex s_k a straight line m + n (s − s_k) is fitted to the vertex values v_i near it, and its value there, m, is returned.

    minimize Σ_i w_i (v_i − m − n (s_i − s_k))²,     w_i = max(1 − |s_i − s_k| / L, 0) · A_i

s is the length along the front, A_i the area that vertex i sweeps, and L the half width of the window.

- **`front_averaging_length`** is L in m. By default L is twice the mean length of the front's edges at the vertex. 0 gives the values of single vertices. More than half the front's smallest radius of curvature is refused. A window with fewer than three points is widened to three.
- **At a symmetry or antisymmetry plane** the front is continued by its mirror image, with the sign each K has there. A closed front continues around.
- **At any other end**, such as a free surface, the value of the end vertex is not used and the average there is nan. The averages of the other vertices, `front_scatter` and the reference of `faces_overlap` leave that end out, so nothing they report covers it. Take the largest K of a front with `np.nanmax`, and say that the ends in `front_end & ~on_symmetry_plane` are missing from it.
- **`front_scatter`** is, for each pair of radii, the largest difference between a vertex value of K and its average, over the front's largest |K|. A large value asks for better elements at the front.
- `vertex_j_integral`, `vertex_opening_stress_intensity_factor`, `vertex_sliding_stress_intensity_factor` and `vertex_tearing_stress_intensity_factor` hold the values of single vertices.

The average costs a little where K varies along the front: for K ∝ cos θ on a quarter circle of 16 edges it is off by 0.24 %, and with 32 edges by 0.06 %. On coarse, regular meshes this can exceed what it removes: the K error of the circular crack in shear at h = a/5 is 2.17 % averaged and 1.05 % at single vertices.

On an unstructured mesh a wider window can help. For the Gmsh mesh below in shear, L = 0.3 a gave 1.60 % in place of 2.61 %, and 0.4 a gave 1.98 %. These two widths were tried after the result was known.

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
- the loads: any nodal load of the result inside r_out (a body force, or a traction on a crack face), whether or not you mention it, and a support inside r_out that holds the body anywhere but on a face at the end of the front (crack faces pushed open by a prescribed displacement, or held points inside the body). J is wrong for each of these. The supports are found from the result's reactions, down to 1e-9 of the largest. `traction` and `body_force_density` are checked as well when given. `loads_checked` is True only when you gave both (`traction={}` if there is none).
- a face at the end of the front that carries a load inside r_out, or is held at a displacement that varies over it, if the front meets it obliquely. At a right angle only the values at that end are wrong, so they are nan, the `vertex_` ones too, and the other vertices keep theirs. `end_loaded` or `end_held_unevenly` marks such an end, and a `CrackEndWarning` names its vertex and the reason. A loaded face is not treated as a symmetry plane. "Varies" means by more than 1e-10 of the largest displacement, on a face whose reaction exceeds 1e-9 of the largest.

**Overlapping faces.** A linear solution lets the crack faces pass through each other. Where K_I is below −1 % of the front's largest |K|, `faces_overlap` is set and one `CrackClosureWarning` is issued. The values are not changed, and they do not describe a closed crack.

## Limits

- Planar cracks in one isotropic, linear elastic material. No interface crack, no crack-face load, no thermal strain, no contact between the faces.
- No half model that uses the crack plane as a symmetry plane, no quarter-point or enriched elements, no crack growth direction.
- **At a free surface neither K nor J is defined at the end of the front.** The singularity at such a corner is not the square-root one, so K has no meaning there and J depends on the size of the elements. The averages are nan there (`front_end` True, `on_symmetry_plane` False). The `vertex_` fields still hold numbers for that vertex: do not use them. They are nan as well where the end face carries a load or is held at a displacement that varies over it.
- **Single vertices scatter with the shape of the elements around them.** With the element diagonals turned over from layer to layer, the K of single vertices on the straight front below is up to 6.2 % off and J up to 13.7 %, at h = 0.1 R and hardly less at 0.05 R. The averages of the same results are within 0.66 % and 1.33 %, and halve with h.
- **On unstructured meshes count on less accuracy.** On a Gmsh mesh with h = a/10, K of the circular crack in shear is 2.61 % off and misses its registered limit of 2 %. Elements repeated along the front help most, see [Accuracy](#accuracy-against-closed-forms).
- NumPy results only. Verified on Linux only. Not in Studio. For a crack in a box, [`mechanics.crack3d`](../simcase/mechanics_crack3d.md) documents make the mesh and call this function.

## Validation

The criteria were registered on 2026-12-23, before any J or K was computed. Errors are relative to the largest exact value on the front. The averages along the front are judged, at the ends too where they lie on a symmetry plane. A free surface is left out. E and the lengths are scaled out; ν = 0.3 unless stated. h is the element size at the front.

### Accuracy against closed forms

A straight front in a cylinder of radius R (exact displacement on the surface), and a circular crack of radius a in a body of half width 8 a. P2, tube (0.2, 0.6) R or a (0.3, 0.6 at h = 0.2 a):

| Case | h | K error | J error | Registered at the finest h | K, J error of single vertices at the finest h |
|---|---|---|---|---|---|
| Straight, mode I | R/10, R/20, R/40 | 1.33, 0.61, 0.29 % | 2.75, 1.24, 0.58 % | K ≤ 1 %, J ≤ 2 % | 0.53, 1.07 % |
| Straight, mode II | same | 1.48, 0.71, 0.34 % | 3.00, 1.43, 0.68 % | same | 0.60, 1.21 % |
| Straight, mode III | same | 1.62, 0.83, 0.40 % | 3.40, 1.72, 0.81 % | same | 0.97, 1.96 % |
| Straight, K_I : K_II : K_III = 1 : 0.6 : 0.8, ends left out | R/20 | 0.46 % | 0.88 % | K ≤ 1 %, J ≤ 2 % | — |
| Circular, tension | a/5, a/10, a/20 | 0.41, 0.36, 0.24 % | 4.74, 2.29, 0.96 % | K ≤ 2 %, J ≤ 4 % | 0.36, 1.31 % |
| Circular, shear | same | 2.17, 1.25, 0.48 % | 5.91, 3.14, 1.78 % | same | 0.62, 2.56 % |
| Circular, bending | a/20 | 0.16 % | 3.14 % | K ≤ 3 % | 0.29, 2.97 % |
| Circular, torsion | a/20 | 0.52 % | 2.58 % | K ≤ 3 % | 0.86, 3.45 % |
| Embedded ellipse, a/c = 0.5, tube (0.2, 0.4) a | a/20 | 0.34 % | 1.17 % | K ≤ 3 % | 0.23, 1.37 % |

- The last observed orders of the straight front's J error are 1.10, 1.06 and 1.09 (registered ≥ 0.75). Convergence is first order at best, because the singularity limits every element order.
- On the straight front the other modes stay below 0.03 %, and G from K agrees with J to 0.01 %. On the circular crack G and J differ by up to 1.26 % in tension and 1.23 % in shear (registered 2 %). Without a criterion: 3.3 % in torsion and 2.6 % for the ellipse.
- Circular crack in shear at h = a/10: K within 1.77, 1.25 and 1.41 % at ν = 0, 0.3 and 0.45 (registered 4 %). A body twice as wide changes K by 0.17 % (registered 0.5 %).
- The three tubes of the circular crack agree within 0.02 % in K at the finest mesh. Without the terms for a curved front K_I would be 4 to 6 % off, K_II 35 to 56 % and K_III 8 to 9 % (h = a/10), and each would change from tube to tube.

**Other arrangements of the elements.** The registration gave h only, and an independent review found three results that held for single vertices on one mesh but not on others. The averages were registered in answer, with these cases and the first limits, before any average was computed:

| Case | Limit | Averages | Single vertices |
|---|---|---|---|
| Straight, mode III, h = R/40, front spacing halved to 0.05 R | K 1 %, J 2 % | 0.63, 1.31 % | **1.86, 3.87 %** |
| Circular, shear, h = a/20, other diagonals: G against J | 2 % | 1.43 % | **2.14 %** |
| The same, prisms cut into tetrahedra in a random order, as in the review: G against J | 2 % | 1.35 to 1.43 % | **2.23 to 2.87 %** |
| Straight, modes I and III, diagonals turned over in every second layer, h = R/10 | K 2 %, J 4 % | 0.41 to 0.66, 0.83 to 1.33 % | **3.5 to 6.2, 7.5 to 13.7 %** |
| The same, h = R/20 | J order ≥ 0.75 | 0.20 to 0.29, 0.39 to 0.58 %, order ≥ 1.0 | **3.1 to 5.9, 6.7 to 13.3 %** |
| Gmsh mesh, circular, tension, h = a/10 | K 2 % | K 1.73, J 5.79 % | K **4.52**, J 10.96 % |
| Gmsh mesh, circular, shear, h = a/10 | K 2 % | K **2.61**, J 7.04 % | K **6.23**, J 13.44 % |

The random orders (three of them) were solved after the other averages were known. A fourth registered arrangement, every prism cut the other way round, is a mirror image of the test's mesh and gives its values, so it shows nothing new. The Gmsh mesh (4.15.2, 3860 tetrahedra) is stored with the tests, so that no mesher version can move the results; `studies/crack3d_unstructured_mesh.py` made it. The other meshes are built with NumPy from closed formulas.

Registered, not met on the unstructured mesh: K of the circular crack in shear with h = a/10 is 2.61 % off (limit 2 %). The main cause is the irregular arrangement of the elements around the front: with the elements within 0.35 a of the front repeated along it and the rest of the mesh left free, the error fell from 2.56 to 0.87 % (mean of five Gmsh meshes).

That study was registered before its results. The result depends on the mesh: six Gmsh meshes with sizes of 0.0985 to 0.102 a at the front gave 1.93 to 3.37 %. The size of the tube (0.09 % at most), the direction and curvature of the front, and the ends on symmetry planes are not the cause. A whole crack meshed without symmetry planes gave 2.5 to 2.8 %, at places that differ from mesh to mesh. Finer Gmsh meshes gave 2.44 to 2.46 %. Why both ends of the quarter model always came out low is not known.

**Repeat the elements along the front if you can.** Around the front, sweep one cross-section along it in equal steps (in Gmsh, `Extrude` a disc around the front with `Layers`) and leave the rest of the body to the free mesher. For the crack above, a tube of radius 0.35 a and 16 steps on a quarter circle were enough.

**What to expect:** with P2 tetrahedra and h about 1/20 to 1/40 of the crack size, count on about 1 % in K and 4 % in J on regular meshes. On an unstructured mesh with h = 1/10 count on 3 % in K and 7 % in J.

**Linear tetrahedra**, reported without a criterion, on the same meshes:

| Case | h | K error | J error |
|---|---|---|---|
| Straight, mode I | R/10, R/20, R/40 | 8.43, 4.36, 2.39 % | 17.2, 8.94, 4.87 % |
| Straight, mode II | same | 7.94, 4.36, 2.46 % | 16.1, 8.72, 4.92 % |
| Straight, mode III | same | 6.08, 4.04, 2.58 % | 12.6, 8.23, 5.21 % |
| Circular, tension | a/5, a/10, a/20 | 3.83, 3.12, 2.09 % | 23.2, 15.1, 9.47 % |
| Circular, shear | same | 5.05, 3.58, 2.03 % | 22.7, 14.4, 9.37 % |

The closed forms of the circular crack are equations (46), (54), (55), (60) and (68) of Nishioka, Zhou and Fujimoto, *J. Comput. Sci. Technol.* 2(1), 2008, 34–45. The ellipse is the infinite-body limit of equation (3) of the report below.

### Semi-elliptical surface crack

Newman and Raju, NASA TM-83200 (1981), equations (2a), (10), (11) and (16)–(21): a plate in tension, crack depth a, surface half length c, thickness t. The authors give the range 0 ≤ a/c ≤ 2, c/b < 0.5, and a/t < 1 for a/c > 0.2. They state agreement within about 5 % of their own finite-element results for a/t ≤ 0.8, except where the front meets the free surface. **So this comparison cannot show an accuracy better than 5 %.** Table I of NASA TP-1578 (1979) holds those finite-element results; the equation was fitted to them, so the two are not independent.

h = a/20 at the deepest point, c/b = c/h = 0.2, registered within 5 % of the equation for 2φ/π ≥ 0.25 (φ = 0 at the surface):

| a/c, a/t | Tube | K_I against the equation, 2φ/π from 0.25 to 1 | against table I, same range |
|---|---|---|---|
| 1, 0.2 | (0.30, 0.60) a | +1.1 to 0.0 % | +0.4 to +0.6 % |
| 0.6, 0.4 | (0.26, 0.51) a | −0.7 to −2.0 % | 0.0 to +0.7 % |
| 0.4, 0.6 | (0.17, 0.34) a | −2.5 to −4.2 % | −2.3 to −3.1 % |

Nearer the surface, where nothing is judged, K_I is within 2.5 % of the equation and 3.7 % of the table, and nan at the surface itself. The tube shrinks with the front's radius of curvature at the surface, a²/c.

### Identities and an independent code

- **J is the derivative of the discrete energy.** Moving the mesh by ±δq changes the potential energy by −J A within 1e-6 (registered), for a straight and a circular front, P1 and P2, mixed loads.
- **Independent code.** Stored scikit-fem 12.0.2 values on two small P2 meshes with mixed loads. Its integrals are written in Cartesian axes with automatic derivatives, without the curvature formulas used here. Displacement agrees to 1.8e-13 and J and K to 2.4e-13 (registered 1e-8 and 1e-7). Both codes have the same author; the stored values were committed before the comparison.
- **Ends at free faces** with ν = 0, where the plane-strain field leaves the end faces free and K is exact up to the ends: single vertices within 1.5 % at h = 0.1 R (test limit 3 %). Without the end-face integral a false K_III of 64 % appears.
- **An end face held at a varying displacement.** The other vertices agree with the derivative of the energy to 3.1e-7, while J at that end would be 23 % off.
- **A loaded end face** (normal, shear and varying traction, P1 and P2, two and four layers). The other vertices agree with the derivative of the energy to 3.3e-7 (registered 1e-6), while J at that end would be 9 to 290 % off.
- **Curvature terms** against finite differences of the auxiliary fields.
- Loads add and scale, rigid motion and renumbering change nothing, and lengths from 1e-9 to 1e3 m and stresses from 1e-6 to 1e12 Pa give the same dimensionless values, all to 1e-9.

Each of these faults, put in on purpose, fails a test: the W term of J dropped, the gradient of q along the front dropped, the curvature terms dropped, the end-face integral dropped, K_II and K_III swapped, E' used for K_III, the plane-stress modulus, q not made tangent to the end faces, symmetry planes treated as any face, K_I and K_II not set to 0 on an antisymmetry plane, the front taken as straight, the hat function's area replaced by the whole front's, and the check of the supports inside the tube dropped. In the averages: no distance weight, no area weight, the wrong sign of the mirrored odd modes, the value at a free end kept, and a constant fitted in place of a line.

### Changed after the registration

- **Averages along the front are now the main result**, and the criteria above are judged on them. Before, they were judged on single vertices, whose values stand in the last column. The limits were not changed.
- **Loads and supports are now found from the result's nodal forces.** An independent review showed that a traction on the face at the end of the front gave a wrong J there (−0.35 for 2.23) with `loads_checked=True`, and that `loads_checked` was True when only one of the two loads had been given. A second review found a wrong J when prescribed displacements hold the crack faces or points inside the tube open; this is refused now. A third review found that a held midpoint was missed on a quadratic mesh when only one end of its edge lies inside the tube (J 0.367 for 0.708); it counts now, and the ends of the front are checked at the midpoints too. A front with an end face held at a varying displacement was refused as a whole for a while; only the values at that end are wrong (J by up to 203 % in the mixed-mode case, 0.2 to 1.4 % at the other vertices), so only they are withheld. The same now holds for a loaded end face.
- **The ends on symmetry planes were first left out of the judgement.** An independent review pointed out that the largest K_II and K_III of the shear case lie there. Judged with the first version, they failed: circular crack in shear 4.8 % (limit 2 %), straight front 2.4 % (limit 1 %), at the finest meshes. The treatment of symmetry planes above was then added, and the thresholds were not changed.
- The end-face integral of I was missing from the first version, which gave K_III 7.6 % off next to a symmetry plane in shear. It was derived and added before the results above.
- A position along the front is now measured between the normal planes of its vertices. The first version took the nearest point of the front polygon, which jumps at the vertices.
- The straight front's meshes refine everywhere from level to level (the rings' growth factor is 1.4, 1.4^½, 1.4^¼), not only at the front. The registration gave h only.
- **Shear, bending and the ellipse's tension are applied as displacements.** The outer faces get the displacement of the uncracked body, not a traction. Under tractions the conjugate gradients reached their cap on the finest mesh, and factoring it took over 7 GB. Shear under tractions, factored, gave 0.14 % without the ends. The circular crack in tension keeps its tractions: with displacements its K error at single vertices was 0.47, 0.42 and 0.51 %, so it did not fall at every step as registered, because the influence of the finite body then exceeds the mesh error.
- The ellipse uses the tube (0.2, 0.4) a: its smallest radius of curvature is a/2, so the registered (0.2, 0.6) a cannot be used.

```sh
python -m pytest -q tests/galerkin/test_fracture3d.py tests/galerkin/test_crosscheck_skfem_fracture3d.py
python -m pytest -q -s tests/galerkin/test_fracture3d_accuracy.py                                  # about 10 minutes
OPENPHYSICS_CRACK3D_FULL=1 python -m pytest -q -s tests/galerkin/test_fracture3d_accuracy.py       # every case above
```

The default run judges the straight front in mode III and in mixed mode, the turned-over diagonals, the Gmsh mesh, shear at h = a/10 for three values of ν, the surface crack a/c = 0.4, a/t = 0.6, and the life of [crack growth](crack_growth.md). The other cases of the tables run only with `OPENPHYSICS_CRACK3D_FULL=1`: about an hour on one thread, up to 5.2 GB. The tables hold the results of the last full run (2026-12-23, Linux, Python 3.12).
