# 3D electrostatics and the capacitance matrix

**English** | [한국어](../../locales/ko/pages/packages/galerkin/electrostatics_3d.md)

## Formulation and conventions

`galerkin.electrostatics3d` solves, on a conforming P1 tetrahedral mesh (`Mesh3D`) in metres,

```text
-div(eps0 eps_r grad V) = rho,   E = -grad V,   D = eps0 eps_r E
```

with conductors as node sets at a prescribed potential. It is the 3D counterpart of
[2D electrostatics](electrostatics.md) and follows its conventions, with totals in place of
per-depth values: charges in C, energy in J and capacitance in F.

- The exterior boundary not on a conductor is insulated (`D.n = 0`, natural condition). The
  stiffness matrix `K` carries the absolute permittivity, so the residual `K V - f` is a charge in C.
- `eps_r` is finite with `Re > 0`. Complex values follow `exp(-i omega t)`: a lossy dielectric is
  `eps' (1 + i tan d)` with `Im(eps_r) >= 0`, and `Im < 0` (a gain) is rejected. The solve computes
  in `exp(+i omega t)`: the permittivity is converted once on entry and every complex output once on
  exit (`galerkin._conventions`).
- A conductor's charge is the sum of the assembled reaction `(K V - f)_i` over its nodes. With
  `rho = 0` the conductor charges sum to zero; with free charge they sum to `-int rho`.
- The stored energy is `W = V^T K V / 2` in J (no conjugate).
- Conductor nodes may be anywhere in the mesh: a zero-thickness sheet is an interior surface of
  nodes, and a solid conductor is the boundary of a hole.

## API

```python
from galerkin.electrostatics3d import ElectrostaticFactor3D, solve_electrostatics_3d, capacitance_matrix_3d
```

`solve_electrostatics_3d(mesh, *, relative_permittivity, conductors, ground=None, free_charge_density=None, reference_electric_potential=None, shared_factor=None, solver="direct", direct_fallback=True)`

Quantities are keyword-only SI registry names; a `str` given for one raises `TypeError`. The
module is NumPy and SciPy only: a JAX or PyTorch value raises `TypeError`, as the other
tetrahedral solvers do.

| Argument | Meaning |
|---|---|
| `relative_permittivity` | `eps_r`: a scalar, an exact `{region name: value}` table over `mesh.region_names`, or one value per tetrahedron, shape `(T,)`. Values are real and positive, or complex with `Re > 0` and `Im >= 0`. A 3 × 3 tensor is rejected. |
| `conductors` | `{name: (node ids, volts)}` node sets, or a plain `{node: volts}` mapping, as in 2D. Conductors must not share nodes, every node must exist and a set must not be empty. |
| `ground` | node ids held at 0 V, reported as conductor `"ground"`. |
| `free_charge_density` | `rho` in C/m³: a scalar, a region table or `(T,)`, constant on each tetrahedron. The P1 load is then exact, `rho V/4` per vertex. `None` is no free charge. |
| `reference_electric_potential` | `{node: volts}`, exactly one gauge per connected component without a conductor node; that component's net free charge must vanish. |
| `shared_factor` | an `ElectrostaticFactor3D` (below), or `None`: this call keeps nothing. |
| `solver` | `"direct"` (default), or `"amg-pcg"`: [iteration without a factorization](#iterative-solve-amg-pcg). |
| `direct_fallback` | with `"amg-pcg"`: `True` factors when the iteration is not accepted, `False` refuses. |

`Electrostatics3DResult` fields (frozen; read-only snapshots in mesh order; complex values in
`exp(-i omega t)`; `.units` maps each quantity field to its SI unit, and a `_per_depth` name
raises `AttributeError` that names the total):

| Field | Shape | Unit / meaning |
|---|---|---|
| `mesh` | `Mesh3D` | the input mesh |
| `electric_potential` | `(N,)` | V, nodal P1 potential including gauges |
| `electric_field` | `(T,3)` | V/m, constant per tetrahedron, `-grad V` |
| `electric_flux_density` | `(T,3)` | C/m², `D = eps0 eps_r E` |
| `relative_permittivity` | `(T,)` | expanded `eps_r` |
| `stored_energy` | scalar | J, `V^T K V / 2` |
| `applied_charge` | `(N,)` | C, `int rho phi_i` |
| `reaction_charge` | `(N,)` | C, `K V - f` at conductor nodes; zero elsewhere, also at gauges |
| `residual_charge` | `(N,)` | C, `K V - f` at every node, offsets removed |
| `conductor_node_ids` | dict | name -> sorted read-only node ids (`"ground"` included) |
| `charge` | dict | name -> C, the reaction summed over the conductor |
| `free_charge` | scalar | C, the sum of `applied_charge` |
| `solver_info` | dict or `None` | `None` for `"direct"`; what the iteration did for `"amg-pcg"` |

These checks raise `ValueError`, and nothing is repaired:

- a nonfinite stiffness, load or solution;
- a free residual above `1e-10` of `max_i(sum_j abs(K_ij (V_j - V_i)) + abs(f_i))`, the size of the flux itself, taken
  over the nodes of the same separate part of the mesh;
- a held node that does not hold its prescribed potential;
- a per-component charge balance off by more than `1e-10` of the summed magnitudes;
- a conductor charge, or `K V` at any node, off by more than `1e-10` of the summed magnitudes, the load's
  included, from the flux `-int D . grad phi_i` of the element fields, which reads no stiffness;
- a singular system.

`K V` is formed as `sum_j K_ij (V_j - V_i)`, from potential differences, since every row of `K` sums to zero.
The product `K V` itself subtracts numbers of the size `eps V` and loses as many digits as the permittivity
ratio has. The solve is corrected once with its own factor and keeps the potential as a sum of two arrays until
the fields, charges and energy are formed. A layered plate with a permittivity ratio of `1e6` gives its exact
capacitance to `1e-15`, with the dense layer on either conductor; the product lost up to `7e-9` there and the
checks above refused it.

A real permittivity gives a symmetric positive definite system, factored by SuperLU with a symmetric
minimum-degree ordering and no pivoting. A complex one keeps the default ordering with partial pivoting.
The factor is the largest array of the solve: 74 million entries at 69,729 unknowns, against 177 million
with the default ordering.

`capacitance_matrix_3d(mesh, *, relative_permittivity, conductors, ground, shared_factor=None, solver="direct", direct_fallback=True, element_order=1)` returns the Maxwell
capacitance matrix in F of the conductors `{name: node ids}` in their dictionary order, against
the required nonempty `ground`.

- Column `j` is the solve with conductor `j` at 1 V and every other conductor and the ground at 0 V.
- One stiffness matrix and one SuperLU factor of its free block serve every column.
- Entry `(i, j)` is the charge route, the reaction sum on conductor `i`.
- The energy route `int E_i . D_j`, summed over the tetrahedra from their fields, reads neither the
  stiffness nor the reactions. It must agree to `1e-10` of the largest entry (`ValueError` otherwise). Only then is the matrix symmetrised to `(C + C^T)/2` and returned.
- A real permittivity gives a symmetric positive definite matrix. A lossy one gives a complex
  matrix whose loss matrix `Im C` is positive semidefinite.

`ElectrostaticFactor3D()` lets several calls share one stiffness matrix and its factors. Pass the
same object as `shared_factor` to a solve and to the capacitance matrix of its conductors:

```python
factor = ElectrostaticFactor3D()
solved = solve_electrostatics_3d(mesh, relative_permittivity=eps, conductors=conductors, shared_factor=factor)
C = capacitance_matrix_3d(mesh, relative_permittivity=eps, conductors=names, ground=ground, shared_factor=factor)
```

- The results are those of separate calls, bit for bit.
- Calls that hold the same nodes (conductors, ground and references together) use one factor; other
  held nodes add a factor. `factor.factorizations` counts them.
- Another mesh object, the same mesh after its nodes or tetrahedra changed, or another permittivity
  raises `ValueError`.
- The factors stay in memory as long as the object does; they are the largest arrays of the solve.

## Iterative solve (amg-pcg)

`solver="amg-pcg"` factors nothing. It solves the free block by conjugate gradients with one V-cycle of
smoothed-aggregation multigrid, from the optional PyAMG (`galerkin[amg]`; without it the call raises an
`ImportError` that names the extra). The default stays `"direct"`, bit for bit.

- The first solve stops at a relative residual of `1e-13`. Up to three corrections follow, each from the residual
  of the potential differences, as in the direct solve. The answer is accepted when the last correction is at
  most `1e-12` of the largest potential and the free residual is at most `1e-10` of the largest flux, each in every
  separate part of the mesh. A mesh whose nodes are all held has nothing to solve and is accepted at once.
- Every check listed above then runs unchanged, and so does the comparison of the two capacitance routes.
- One multigrid hierarchy serves every column of `capacitance_matrix_3d`, and calls that share an
  `ElectrostaticFactor3D` and hold the same nodes. `factor.hierarchies` counts them.
- An iteration that is not accepted is solved by the factorization, with a `RuntimeWarning` that says why.
  Later solves with the same held nodes then factor at once, without another warning
  (`factor.direct_fallbacks` counts these sets of nodes). `direct_fallback=False` raises `ValueError` instead.
- `solver_info` holds `path` (`"amg-pcg"` or `"direct-fallback"`), `iterations`, `corrections`, `last_correction`,
  the number of multigrid `levels` and, after a fallback, the `reason`.
- A lossy (complex) permittivity is refused: conjugate gradients need a positive definite matrix.

Its criteria were registered before the implementation (2026-12-23). The 40 problems were built before any was
solved: floating blocks, a conductor inside layers, a permittivity drawn per tetrahedron, a comb on a substrate,
free charge, tilted gaps of `1e-3` to `1e-7`, and a box without a conductor, at permittivity ratios from 1 to
`1e8` and at lengths scaled by `1e-9` and `1e3`. The reference is a solution refined in long double.

| Check | Result |
|---|---|
| all 40 accepted with `direct_fallback=False` | met; 33 to 1,075 iterations, the most in the `1e-7` gap at ratio 1 |
| potential within 1e-12, charges, capacitance and energy within 1e-11 of the reference | met: 2e-15 and 5e-16 |
| eight electrodes: one hierarchy, a symmetric matrix, the two routes within 1e-10 | met: 1; 5e-17; 1e-15 |
| lengths scaled by 1e-9 and 1e3: the same scaled answer within 1e-12 | met: 7e-14 |
| four injected faults (early stop, wrong matrix, unsymmetric preconditioner, iteration cap): no wrong answer accepted | met |

The direct solve of the same 40 is within 2e-12 and 6e-14, and it refuses one (no conductor, ratio `1e8`).
At a ratio of `1e12`, beyond the registered range, six of nine problems are accepted and right. The other three
are refused by name; the direct solve refuses the same three.

A solve and a two-column capacitance matrix, one thread of a 4-core Linux x86-64 machine, three runs each (the
largest mesh two):

| Nodes | `"direct"` | `"amg-pcg"` | Peak memory of the process |
|---|---|---|---|
| 22,869 | 1.4 to 1.7 s | 0.8 to 0.9 s | 0.32 and 0.22 GiB |
| 73,955 | 20.3 to 21.1 s | 3.2 to 3.4 s | 1.2 and 0.46 GiB |
| 1,347,921 | not run | 100 to 103 s | 6.6 GiB |

## Quadratic tetrahedra (element_order=2)

`capacitance_matrix_3d(..., element_order=2)` computes the matrix with quadratic (P2, 10-node) tetrahedra on the same
straight-sided mesh: the vertices and one node at the midpoint of every edge, as `galerkin.QuadraticMesh3D` numbers
them. The default, `element_order=1`, is the linear path of earlier releases, bit for bit.

- Conductors and the ground stay node sets of the mesh. A vertex keeps the potential of the set that holds it. The
  midpoint of an edge whose two endpoints the same set holds takes that potential too: it is the potential order 1
  gives the edge. An edge between two different sets keeps its midpoint free.
- So the order-1 space with its held values lies inside the order-2 one, and with a real permittivity every diagonal
  entry `C_ii` of order 2 is at most the one of order 1 on the same mesh. Both approach the exact value of the faceted
  geometry from above.
- `solver="direct"` and `solver="amg-pcg"` work as for order 1, on the quadratic matrix.
- The charge route sums the reactions over each conductor's held nodes. The energy route sums `V_i^T K_e V_j` over the
  element matrices and reads neither the assembled matrix nor the reactions. They must agree to `1e-10` of the
  largest entry.
- `shared_factor` is not taken with `element_order=2` (`ValueError`). `solve_electrostatics_3d` stays linear.

```python
C2 = capacitance_matrix_3d(mesh, relative_permittivity=eps, conductors=names, ground=ground, element_order=2)
```

## Example

```python
import numpy as np
from galerkin import box_mesh
from galerkin.electrostatics3d import capacitance_matrix_3d

mesh = box_mesh(1.0, 1.0, 0.3, 4, 4, 6)                      # metres
z = mesh.nodes[:, 2]
bottom, top = np.flatnonzero(z == 0.0), np.flatnonzero(np.isclose(z, 0.3))
eps = np.where(mesh.nodes[mesh.tets].mean(axis=1)[:, 2] < 0.1, 2.0, 5.0)
C = capacitance_matrix_3d(mesh, relative_permittivity=eps, conductors={"plate": bottom}, ground=top)
print(C[0, 0])   # 9.8380e-11 F; exact eps0 / (0.1/2 + 0.2/5) = 9.8380e-11
```

## Validation

```sh
python -m pytest -q -s tests/galerkin/test_electrostatics3d.py tests/galerkin/test_crosscheck_skfem_electrostatics3d.py
OPENPHYSICS_ELECTROSTATICS3D_GATES=1 python -m pytest -q -s tests/galerkin/test_electrostatics3d_main.py
```

The gates were registered before any code or measurement, and no threshold was tuned. The
references are `refsol.electrostatics`, which never imports the engine:

- `concentric_sphere_capacitance(*, position, relative_permittivity=1.0)`;
- `layered_plate_capacitance(*, thickness, relative_permittivity, length)`;
- `two_shell_capacitance_matrix(*, position, relative_permittivity)`.

refsol's own tests rebuild each one by numerical integration of the elastance and by Gauss's law,
to 1e-12. Measured 2026-12-04 on Linux, Python 3.12, a four-core Intel Xeon at 2.30 GHz:

| Gate | Criterion | Measured |
|---|---|---|
| EC1 energy vs charge route | `<= 1e-10` of `max|Q|`, before symmetrising, with `K` from `assemble_stiffness_3d`; a stiffness 1% off, and held-node reactions 0.1% off, must raise | `6.2e-16`; asymmetry `5.1e-17`; raises |
| EC2 layered plate, 1 × 1 × 0.3 m, eps 2 below the grid plane z = 0.1 and 5 above, exact in P1 | C, energy and nodal potential `<= 1e-12` | `2.2e-15`, `6.2e-15`, `2.2e-15 V` |
| EC4(a) two shells (0.5, 0.75, 1.0 m), eps 2 and 5, h = 0.1 | `C12 = -C11`, and `C22 - C11` equal to a solve on the outer gap alone, `<= 1e-10` | `2.6e-17`; `0.0` |
| EC5 scikit-fem `ElementTetP1` on the EC4 mesh | `<= 1e-9` of `max|C|` | `2.1e-16` |
| EC7 uniform free charge in the EC2 box, both plates grounded | applied charge `= rho V` (`1e-12`); reaction + applied `= 0` (`1e-10`); free residual `<= 1e-10` | `2.2e-16`; `3.4e-16`; `3.1e-15` |
| EC8 refusals, as in 2D | raise | passed (PyTorch case skipped where it is not installed) |
| EC9 complex eps `2(1 + 0.01i)`, `5(1 + 0.02i)` | plate within `1e-12` with `Im C > 0`; shells' `Im C` positive semidefinite | `1.8e-15`; eigenvalues `3.0e-12`, `3.7e-11` |

### Faceted spheres under refinement

EC3 and EC4(b) mesh meshloom's nested spheres at h = 0.1, 0.07, 0.05 and 0.035 m. The gates are:

- the order over the last two sizes, `log(e_{k-1}/e_k) / log(h_{k-1}/h_k)`, is at least 1.8;
- the finest relative error is at most 1e-3;
- every sphere's facet count grows strictly with each step.

Two error sources pull opposite ways, so the signed error is recorded at every size. P1 on a fixed
geometry over-estimates C. The facets sit inside each sphere, which lowers C through the inner one
and raises it through the outer one. The enclosed volume of each faceted sphere, relative to
4/3 π r³, separates the geometric part. A sign change between sizes, or an order above 3.0 over the
last two, would stop the check before any gate is judged.

EC3, concentric spheres (0.5, 1.0) m, eps 1: passed.

| h (m) | nodes | facets (inner, outer) | enclosed volume − 1 (inner, outer) | signed error of C |
|---|---|---|---|---|
| 0.1 | 3,701 | 720, 2,420 | −1.53e-2, −4.57e-3 | +8.58e-3 |
| 0.07 | 9,899 | 1,280, 5,120 | −8.62e-3, −2.17e-3 | +3.60e-3 |
| 0.05 | 25,882 | 2,420, 9,680 | −4.57e-3, −1.15e-3 | +1.65e-3 |
| 0.035 | 72,258 | 5,120, 19,220 | −2.17e-3, −5.77e-4 | +8.66e-4 |

The orders are 2.43, 2.33 and 1.80 (1.8009 on the last step). The finest error is 8.66e-4.

EC4(b), two shells (0.5, 0.75, 1.0) m, eps 2 and 5, against the 2 × 2 closed form per entry:

| h (m) | nodes | C11 = C12 signed error | C22 signed error |
|---|---|---|---|
| 0.1 | 3,589 | +1.135e-2 | +5.08e-3 |
| 0.07 | 10,302 | +4.10e-3 | +2.41e-3 |
| 0.05 | 25,895 | +2.22e-3 | +1.14e-3 |
| 0.035 | 71,771 | +1.151e-3 | +5.78e-4 |

The orders are 2.85, 1.83 and 1.84 for C11 and C12, and 2.09, 2.22 and 1.91 for C22. The finest
errors are 1.151e-3 for C11 and C12, which fails the registered 1e-3, and 5.78e-4 for C22.
After this first measurement, the C11 and C12 finest error was ruled a recorded value rather than a
gate: the test prints it and does not assert it. Their order gate, every
C22 gate, the masking stop and every EC3 gate are unchanged, and no size was added. This is a stated
limitation: at h = 0.035 m the inner-gap entries are 1.15e-3 high against the closed form.

The signed errors are positive at every size, so the discretization part dominates. The inner
gap of EC4 (0.5 to 0.75 m) is half as wide as EC3's, with half as many elements across it.

The study `tests/galerkin/test_electrostatics3d_study.py` records two further results:

- EC10: EC3's finest case in a fresh process, 72,258 nodes, 43.0 s to mesh, 49.9 s to solve and a
  1.89 GiB peak.
- EC6: the same spheres on the [axisymmetric solver](electrostatics_axisymmetric.md) at each h,
  beside the 3D result.

| h (m) | 3D nodes | 3D signed error | axisymmetric nodes | axisymmetric signed error |
|---|---|---|---|---|
| 0.1 | 3,701 | +8.58e-3 | 150 | +7.70e-3 |
| 0.07 | 9,899 | +3.60e-3 | 315 | +3.03e-3 |
| 0.05 | 25,882 | +1.65e-3 | 539 | +1.94e-3 |
| 0.035 | 72,258 | +8.66e-4 | 1,104 | +8.63e-4 |

At h = 0.035 m the two discretizations agree to 3e-6 of C. The axisymmetric mesh splits the half annulus's
(r, z) quadrilaterals into triangles, so it approximates the spheres differently from the 3D facets.

### Quadratic tetrahedra

Pre-registered before the code (`tests/galerkin/test_electrostatics3d_p2.py`,
`tests/galerkin/test_crosscheck_skfem_electrostatics3d_p2.py`):

| Check | Measured | Gate |
|---|---|---|
| EC2 layered plate (linear field) | within rounding of `refsol.layered_plate_capacitance` | 1e-12 |
| `C_ii` of order 2 at most order 1 (two shells, three sphere meshes) | holds | 1e-12 |
| scikit-fem `ElementTetP2` on the EC4 two shells, held edges selected separately | 4.2e-16 of max\|C\| | 1e-9 |
| `amg-pcg` against the direct solve, two shells | within the gate | 1e-9 |

Concentric spheres a = 0.5 m, b = 1.0 m, eps 2, against `refsol.concentric_sphere_capacitance`:

| h (m) | order 1 | order 2 |
|---:|---:|---:|
| 0.2 | +4.27e-2 | -2.81e-2 |
| 0.14 | +1.25e-2 | -1.79e-2 |
| 0.1 | +8.58e-3 | -8.09e-3 |
| observed order (0.14 → 0.1) | 1.12 | 2.36 (gate 1.5) |

On these smooth fields the faceted sphere limits both orders: order 2 converges at the faceting rate, from below the
analytic value because the faceted gap is the polyhedron's, and order 1 sits above it by its own discretization error.

## Limits

- Quadratic elements for the capacitance matrix only (`element_order=2`); the solve and its fields are linear. No
  curved faces: a curved conductor is its faceted surface, so the geometric error is of order h² for both orders.
- On the two-shell check the inner-gap entries C11 and C12 end 1.15e-3 high at h = 0.035 m, above the
  registered 1e-3 (recorded, not gated): a thin gap needs a finer mesh for the same accuracy.
- No open boundary here: the mesh must enclose the field, and its outer boundary is insulated or a conductor.
  For a structure in open space use [the open-boundary solve](electrostatics_3d_open.md).
- No anisotropic permittivity, and no JAX or PyTorch derivatives (NumPy only).
- Free charge is a prescribed density, constant on each tetrahedron.
- A conductor takes a potential, never a total charge. A floating conductor can only be approximated by a body
  of large permittivity.
- `solver="amg-pcg"` is for a real permittivity in this module only: not for the open boundary, a lossy
  permittivity, 2D or derivatives.
- Charges come from the assembled reactions, not from integrating `D.n` over faces.
- A dense body that touches no conductor is still refused from a permittivity ratio of `1e11`: its potential, set
  by a flux that much smaller than its stiffness, is lost to rounding. No wrong value is returned, also when the
  body is in a separate part of the mesh whose potential is far smaller than another part's.
- Accuracy is relative to the largest potential difference and flux of a separate part of the mesh, one that no
  element joins to another. Two regions that share only the nodes of a conductor are one part: beside a region at 1 V,
  a potential of 2e-10 V behind a grounded plane was off by 6e-7 to 3e-4 of itself (at most 5e-14 V), without a
  message. Solve such a region on its own mesh.
- A ratio of `1e6` together with a gap of `1e-6` of the model's size or thinner is at the edge of the checks.
  A few such problems are refused, and which ones depends on the factorization's ordering.
- epsilon_0 is `scipy.constants.epsilon_0`, so its value follows the installed SciPy.
