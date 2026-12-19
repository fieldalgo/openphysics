# User-defined PDEs as weak forms

**English** | [한국어](../../locales/ko/pages/packages/galerkin/weak_form.md)

`galerkin.weak_form` assembles and solves a linear PDE that you write as a weak form. You choose a
continuous Lagrange space, list bilinear and linear terms, and give Dirichlet data. It works for PDEs
that no physics module of galerkin covers, and it reproduces the steady heat and linear elasticity
engines. Import the submodule explicitly; `galerkin` does not re-export it.

## Worked example: advection, diffusion and reaction

Find u on the unit square with

    -div(k grad u) + beta . grad u + c u = f
    u = 0 on the left and bottom sides
    k grad u . n + h u = h u_a on the right side (Robin)
    k grad u . n = 0 on the top side

Multiply by a test function v that vanishes where u is prescribed, and integrate the diffusion term
by parts. The weak form is: for every such v,

    int k grad u . grad v + int (beta . grad u) v + int c u v + int_right h u v
        = int f v + int_right h u_a v

Each integral is one term:

```python
import numpy as np
from galerkin.mesh import rectangle_mesh
from galerkin.weak_form import (Advection, BoundaryMass, BoundarySource, Diffusion, FunctionSpace, Mass,
                                Source, solve)

mesh = rectangle_mesh(1.0, 1.0, 32, 32)
V = FunctionSpace(mesh, element_order=2)
k, beta, c = 0.05, np.array([1.0, 0.5]), 0.2
h, ambient = 2.0, 0.1


def f(x):
    return np.exp(-20.0 * ((x[:, 0] - 0.3) ** 2 + (x[:, 1] - 0.5) ** 2))


bilinear = [Diffusion(coefficient=k), Advection(coefficient=beta), Mass(coefficient=c),
            BoundaryMass(coefficient=h, boundary_tags="right")]
linear = [Source(coefficient=f), BoundarySource(coefficient=h * ambient, boundary_tags="right")]
u = solve(V, bilinear, linear, prescribed_values={"left": 0.0, "bottom": 0.0}).values
print(f"{V.size} unknowns, u from {u.min():.4f} to {u.max():.4f}")
```

The top side has no term, so its flux is zero (the natural condition). `u` holds one value per DOF,
numbered as described under [Spaces and DOF numbering](#spaces-and-dof-numbering). `V.points` gives
the coordinates of those DOFs. `tests/galerkin/test_weak_form_docs.py` runs this block from the
English and Korean pages, then on meshes two and four times as fine, and checks that the nodal values
converge at least at second order.

## Spaces and DOF numbering

`FunctionSpace(mesh, *, element_order=1, components=1)`:

| Argument | Values |
|---|---|
| `mesh` | `galerkin.Mesh` (triangles, 2D) or `galerkin.Mesh3D` (tetrahedra, 3D), straight-sided |
| `element_order` | 1 (linear P1) or 2 (quadratic P2) |
| `components` | 1 (scalar field) or the mesh dimension (vector field, e.g. a displacement) |

The DOF numbering is part of the contract:

- **P1.** The DOFs are the mesh nodes, in mesh order.
- **P2.** The DOFs are the mesh nodes, then one DOF per unique mesh edge, ordered by the edge's sorted
  node pair. galerkin's P2 solvers and `QuadraticMesh3D` number them the same way. The edge DOF's
  point is the edge midpoint.
- **Vector fields.** The DOFs are interleaved by node: `components * scalar_dof + component`, as in
  `solve_elasticity` and `solve_elasticity_3d`. `values.reshape(-1, components)` gives one row per
  scalar DOF.

The attributes are `size`, `cells`, `points`, `dimension`, `components` and `element_order`. `cells`
has shape (cells, local DOFs); its local index is `components * a + c` for local scalar DOF `a`.
`boundary_dofs(tags)` returns the sorted DOFs on tagged boundary facets.

## Terms

u is the trial function, v the test function. For a vector field, a dot sums over the components.

| Term | Integral | Coefficient shapes |
|---|---|---|
| `Mass(coefficient=1.0)` | `int c u.v`. This is also the reaction term. | scalar |
| `Diffusion(coefficient=1.0)` | scalar field: `int grad v . K grad u`; vector field: `int C[i,j,k,l] d_l u_k d_j v_i` | scalar field: scalar, or (d, d), not necessarily symmetric. Vector field: scalar (the Laplacian of each component), or (d, d, d, d), e.g. linear elasticity with `sigma_ij = C[i,j,k,l] eps_kl` |
| `Advection(coefficient=beta)` | `int (beta . grad u) v` (scalar fields only) | (d,) |
| `BoundaryMass(coefficient=h, boundary_tags=...)` | `int_Gamma h u.v`, the matrix part of a Robin condition | scalar |
| `Source(coefficient=f)` | `int f.v` | scalar field: scalar; vector field: (d,) |
| `BoundarySource(coefficient=g, boundary_tags=...)` | `int_Gamma g.v`: a Neumann flux `g = K grad u . n`, a traction `sigma n`, or the right side `h u_a` of a Robin condition | scalar field: scalar; vector field: (d,) |

A coefficient can be given in four ways:

- a number, or an array of the shape in the table;
- an array with one value per cell, (cells, *shape), or per boundary facet for the boundary terms, in
  the order of the tags' facets concatenated;
- a `{region name: value}` mapping that names every entry of `mesh.region_names` (cell terms only);
- a callable that receives the physical points as an (M, d) array and returns (M,) values, or
  (M, *shape).

`boundary_tags` names one or several tags of `mesh.boundary_edges` (2D) or `mesh.tagged_faces` (3D).

## Assembly

- `assemble_matrix(space, bilinear)` returns a SciPy `csr_array`. Row i is the test function of DOF
  i, column j the trial function of DOF j. The terms are summed.
- `assemble_vector(space, linear)` returns a NumPy array.

**Closed form.** A P1 `Mass` or `Diffusion` term with a cell-constant coefficient, and a 2D P1
`BoundaryMass` term with a constant or per-facet coefficient, use galerkin's closed-form element
matrices. A single such term gives the matrix of galerkin's assembly of the same kernel, bit for bit.

**Quadrature.** Every other term is integrated by quadrature. For a cell-constant coefficient, the
rule has the lowest degree here that is exact on straight-sided cells:

- 2D: 1, 3, 6 or 12 points (degree 1, 2, 4 or 6);
- 3D: 1 point, 4 points, or a 4x4x4 collapsed Gauss rule (degree 1, 2 or 5).

A callable coefficient uses the degree-6 rule on triangles and the degree-5 rule on tetrahedra.
Boundary facets use a 4-point Gauss–Legendre rule on edges and Dunavant's 12-point rule on faces.

## Prescribed values and solve

`solve(space, bilinear, linear, *, prescribed_values=None, solver="direct")` returns a
`WeakFormSolution` with these fields:

- `values`: the solution, one entry per DOF;
- `solver`: `"direct"` or `"amg"`, as asked;
- `iterations`: the conjugate-gradient iterations, 0 for the direct solve;
- `fallback`: True when `"amg"` was asked but the direct solve gave the values;
- `details`: the iteration counts.

`prescribed_values` maps each key to Dirichlet data:

| Key | Value |
|---|---|
| a boundary tag | Scalar field: a number, or a callable of the DOF points (M, d) returning (M,). Vector field: a (d,) vector, or a callable returning (M, d). |
| `(tag, component)` | Vector fields: a number, or a callable returning (M,) |
| an integer DOF index | a number |

A tag is looked up first in the facet tags: `mesh.boundary_edges` in 2D, `mesh.tagged_faces` in 3D.
If it is not a facet tag, the node sets of `mesh.boundary` are used, for P1 only. A facet tag fixes
the nodes of its facets and, for P2, its edge DOFs, which take the value at the edge midpoint. If
several keys name the same DOF, the last key gives its value.

**Solvers.**

- `solver="direct"` factors the free block with SuperLU.
- `solver="amg"` runs galerkin's conjugate-gradient path with one smoothed-aggregation V-cycle as
  preconditioner. It needs the optional PyAMG dependency: `pip install "galerkin[amg]"`.
  - The result is accepted when a correction is at most 1e-10 of the largest unknown, as in the 3D
    heat and elastic solves.
  - A 3D vector field uses the six rigid-body modes as near-null space.
  - If the iteration is not accepted, the direct solve gives the values and `fallback` is True.
  - The form must be symmetric. A form with `Advection`, or a matrix that is not symmetric to 1e-12
    of its largest entry, is refused with ValueError.

**Value types.** Values must be NumPy real float64. A JAX or PyTorch value, a complex value or a str is
refused with TypeError. A coefficient of the wrong shape, an unknown tag, or a region mapping that
misses a region is refused with ValueError, and the message names the argument.

## Units and API stability

The module is unit-agnostic. Coefficients, sources and prescribed values are numbers in the
consistent units of your PDE, and the solution has the units that make the form consistent. For
example, with SI conductivity, source and temperature, `Diffusion` + `Source` gives temperatures in K.

`FunctionSpace`, the six term classes, `WeakFormSolution`, `assemble_matrix`, `assemble_vector` and
`solve` are galerkin's public API. They are registered with the public-API units scan. The names,
keyword signatures and DOF numbering follow galerkin's release policy: a change appears in the
changelog of the version that makes it. The galerkin version is 0.0.x, so such a change can come in
any version.

## Out of scope

The module does not support:

- curved (isoparametric) P2 cells;
- mixed spaces (saddle points such as Stokes) and Nédélec or other non-Lagrange spaces;
- nonlinear forms and time stepping;
- complex values;
- JAX or PyTorch derivatives through the API;
- axisymmetric measures;
- quadrilateral and hexahedral cells;
- interior-face (DG) terms;
- advection of vector fields.

Use the physics modules for those.

## Validation

The criteria were registered before the code. "rel" is max |difference| / max |reference|. Tests:
`tests/galerkin/test_weak_form.py`, `test_weak_form_convergence.py` and `test_weak_form_docs.py`.

| | Criterion | Registered bound | Measured |
|---|---|---|---|
| C1 | P1 `Diffusion`/`Mass`/`BoundaryMass` (2D and 3D; scalar, per-cell, per-region and tensor coefficients) against `assemble_stiffness`, `assemble_mass`, `assemble_boundary_mass`, `assemble_stiffness_3d`, `assemble_mass_3d` | bit-identical | bit-identical |
| C2 | 2D P1 steady heat (per-region k, Dirichlet, flux, convection) against `solve_steady_heat` | rel ≤ 1e-12 | 8.5e-16 |
| C3 | the same, P2, against `element_order=2` (nodal values) | rel ≤ 1e-12 | 7.3e-15 |
| C4 | 3D P1 steady heat against `solve_steady_heat_3d` | rel ≤ 1e-12 | 1.3e-15 |
| C5 | 2D P1 elasticity, plane strain / stress, per-region E and ν, body force, traction, against `solve_elasticity` | rel ≤ 1e-12 (displacement and stiffness) | 2.0e-14 / 2.8e-14; stiffness 3.3e-16 / 1.9e-16 |
| C6 | 2D P2 elasticity (a 2 x 0.5 cantilever, 8 x 3 cells) against `element_order=2` | rel ≤ 1e-12 | **registered, not met: 1.02e-11** |
| C7 | 3D P1 elasticity against `solve_elasticity_3d` | rel ≤ 1e-12 | 3.5e-13 |
| C8 | 2D scalar manufactured solution: non-symmetric variable K, advection, reaction, Dirichlet, Neumann and Robin sides; n = 4…32 | P1 L2 ≥ 1.9, H1 ≥ 0.9; P2 L2 ≥ 2.9, H1 ≥ 1.9 | P1 2.00 / 1.00; P2 2.99 / 1.99 |
| C9 | the same in 3D, n = 2, 4, 8 | P1 L2 ≥ 1.85, H1 ≥ 0.9; P2 L2 ≥ 2.8, H1 ≥ 1.85 | P1 1.93 / 0.97; P2 2.97 / 1.95 |
| C10 | 2D isotropic elasticity manufactured solution, n = 4…32 | P1 L2 ≥ 1.9, H1 ≥ 0.9; P2 L2 ≥ 2.9, H1 ≥ 1.9 | P1 1.97 / 1.06; P2 3.02 / 2.00 |
| C11 | 3D elasticity, P1, n = 2, 4, 8 | L2 ≥ 1.85, H1 ≥ 0.9 | **registered, not met: L2 1.61** (H1 0.99) |
| C12 | linear (and P2 quadratic) patch tests on perturbed meshes, scalar and vector, 2D and 3D | max error ≤ 1e-12 max\|u\| | met |
| C13 | boundary sums: length/area, ∫x ds, ∫g ds | rel ≤ 1e-14 | met |
| C14 | `"amg"` against `"direct"`, 3D P1 Poisson, 14,375 free unknowns | rel ≤ 1e-9, no fallback | 5.8e-15, 40 iterations |
| C15 | the same for 3D P1 elasticity, 10,890 free unknowns | rel ≤ 1e-9, no fallback | 2.5e-13, 77 iterations |
| C16 | refusals (amg with non-symmetric forms, live, complex and str values, tags, regions, shapes, components, element_order) | raise | met |

Notes on the two criteria that were not met:

- **C6.** The stiffness alone agrees with the engine to 4.6e-13 (a prescribed end displacement and no
  load). Under load, the difference is rounding amplified by the cantilever's conditioning: the
  2-norm condition number of the free block is about 1.05e5, and eps × cond = 2.3e-11. A post hoc
  test bounds the difference by 4 eps cond(K_ff). That test is not C6.
- **C11.** The n = 2, 4, 8 meshes are coarse: the observed L2 rates are 1.23 and 1.61. Post hoc, one
  level finer (n = 4, 8, 16), the rates are L2 1.61 and 1.86 and H1 0.99 and 1.03. The slow test
  asserts the registered bounds on those meshes.

The tests also pass with OpenBLAS's Haswell and SkylakeX kernels on one thread, with C1 bit-identical
under both.
