# Vacuum rectangular PEC cavity solver

[한국어](../../locales/ko/pages/packages/galerkin/cavity_solver.md)

```python
from galerkin import solve_cavity_box

result = solve_cavity_box(
    box_size=(1.0, 1.0, 1.0),       # m
    subdivision_count=(8, 8, 8),
    mode_count=6,
    target_frequency=210e6,         # Hz
)
print(result.resonant_frequency)    # Hz
```

This API solves a vacuum rectangular box starting at `(0, 0, 0)`, with a perfect
electric conductor on all six walls. It uses a conforming alternating Kuhn mesh (six
tetrahedra per Cartesian cell) and the existing lowest-order Nedelec edge elements. It has no
material, loss, open-boundary or sweep options. The same solver runs on a mesh built
elsewhere through `solve_cavity` ([External meshes](#external-meshes)).

The fixed cube and rectangular-box convergence gates below pass with the
alternating mesh. Algebraic residuals and continuum discretization error are
checked separately; a small residual alone does not certify mesh accuracy.

## Arguments and search

`solve_cavity_box(*, box_size, subdivision_count, mode_count=6, target_frequency)`
returns a `CavityResult`. Quantities are keyword-only SI registry names; text for
a quantity raises `TypeError`, other invalid values `ValueError` naming the quantity.

- `box_size`: three finite, strictly positive real side lengths in metres
  (Python or NumPy numeric scalars). JAX or PyTorch values give derivatives
  with respect to the lengths ([Derivatives](differentiation.md#box-cavity-derivatives-with-respect-to-the-lengths)).
- `subdivision_count`: three strictly positive integers.
- `mode_count`: strictly positive integer, counting individual eigenvectors and
  retaining repeated eigenvalues. Booleans are not accepted as numeric inputs.
- `target_frequency`: required finite, strictly positive frequency in Hz.

The vacuum PEC cavity is lossless: every result is real and carries no time
convention. The function is a thin public layer over the private body
`galerkin.cavity._solve_cavity_box`, which keeps the solver's code; there is no
kernel export of the cavity solvers.

Search is `near_target`. Among a finite set of computed physical candidates,
select the requested number nearest the target in **squared** wave number
(equivalently squared frequency). Return the selected modes in ascending frequency
order. This does not certify a complete lowest spectrum, all modes in an interval,
or every partner of a degenerate cluster. In particular, the smallest returned
frequency need not be the fundamental frequency.

The requested count is exact on success and may cut a cluster. Every result states
`cluster_completeness="not_certified"` and
`mode_count_policy="exact_count_may_split_cluster"`, even when a particular
validation example includes complete reference clusters. These strings describe
search limitations, not a diagnosis of whether that result has missing partners.

## Arrays, orientation and units

Let K be the requested mode count, E the total edge count, and T the tetrahedron
count. All modes are real standing waves. `CavityResult` is frozen; its fields are
registry names, and `result.units` maps each quantity field to its SI unit.

| Attribute | Shape / meaning | Units |
| --- | --- | --- |
| `mesh` | `Mesh3D`, nodes and tetrahedral connectivity | nodes in m |
| `space` | `EdgeSpace3D` on that same mesh | oriented topology |
| `resonant_frequency` | `(K,)`, positive and ascending | Hz |
| `wavenumber_squared` | `(K,)`, squared wave numbers | m^-2 |
| `mass_normalized_electric_field_line_integral` | `(E,K)`, full vectors including exact PEC zeros | m^-1/2 |
| `mass_normalized_electric_field` | `(K,T,3)`, vectors at tetrahedron centroids | m^-3/2 |
| `relative_residual` | `(K,)`, free-edge equations | dimensionless |
| `pec_edges` | indices into the full edge ordering | indices |
| `pec_faces` | the face tags that carry PEC | tags |
| `gradient_kernel_dimension` | the dimension of the discrete gradient kernel | count |
| `mode_count` | K | count |
| `target_frequency` | supplied target | Hz |
| `search` | `"near_target"` | metadata |

The two cluster-policy attributes above, like `search`, are constants of
`CavityResult`. The exact vacuum speed of light is `c0 = 299792458 m/s`, and
`f = c0 * sqrt(wavenumber_squared) / (2*pi)`.

Each global edge points from its lower node ID to its higher node ID.
`space.edges`, `space.tet_edges` and `space.signs` describe the ordering and the
local-to-global orientations. Boundary edges are those contained in boundary
faces. An interior edge whose endpoints both lie on the boundary remains free.

With Q the full coefficient array and M_SI the vacuum edge mass matrix on the
returned SI mesh, `Q.T @ M_SI @ Q = I` within the tolerance below. These coefficients
are line integrals under an arbitrary mathematical normalization; their units
are **not volts**, and the reconstructed field is **not calibrated V/m or power**.
The largest absolute edge coefficient of each mode is positive. When several coefficients are equally large (within a relative `1e-12`, as on a
symmetric mesh), the one with the lowest index is used, so rounding does not decide it. Degenerate
subspaces can rotate their basis between solves; individual polarization labels,
vector signs and eigenvectors are not unique physical identifiers.

Internally, coordinates are divided by `L=max(box_size)`. Returned coefficients
are `q_normalized/sqrt(L)`, eigenvalues `k2_normalized/L**2`, and centroid fields
`E_normalized/L**1.5`. A uniform physical enlargement by s divides frequency by s.
Reconstruct each centroid field of a NumPy result with
`galerkin.kernels.eval_edge_field_3d(result.space, result.mass_normalized_electric_field_line_integral[:, j])`;
it takes NumPy coefficients only. A result from JAX or PyTorch lengths already carries
its centroid fields, with derivatives, in `result.mass_normalized_electric_field`.

Serialization belongs to the caller. To preserve the technical field contract,
store SI coordinates, tetrahedra, edge ordering/orientation, PEC indices and full
raw coefficients with the declared normalization and search metadata. The 3D
layout identifier is `cavity3d-edge-v1`; NPZ readers must work with
`allow_pickle=False`. When fields are disabled, omit raw edge and centroid arrays
while retaining spectral results and their normalization/search metadata.

## Numerical method and failure policy

The mesh starts with `box_mesh` vertices and its six-tetrahedron Kuhn cell
pattern. Within cell `(i,j,k)`, reflect each local coordinate whose cell index is
odd. This alternates the body diagonals without changing vertices, Cartesian
cell counts, tetrahedron counts, or tetrahedron shapes. Shared faces use the same
tangential parities and therefore identical diagonals. Even subdivision counts
restore reflection symmetry across the corresponding box mid-plane. Odd counts
are also conforming, though they need not have that global reflection symmetry.
No eigenvalue, reference answer, target or requested mode count affects the mesh.

This mesh family avoids a single preferred body diagonal throughout the box.
It changes discretization errors rather than correcting computed eigenvalues.
The public `box_mesh` generator itself is unchanged. Consumers must use the
returned mesh and topology, rather than assuming the cavity has that generator's
original connectivity. A rectangular 111 doublet can still split: the rectangular
box's reflection symmetries do not enforce its accidental polarization degeneracy.

The free-edge generalized problem is `S q = k2 M q`. For this simply connected
PEC box, the gradient nullspace has dimension `(nx-1)*(ny-1)*(nz-1)`. Let C map
interior nodal potentials (zero on the boundary) to free-edge circulations,
`H=C.T @ M @ C`, and `P=I-C H^-1 C.T M`. H is positive definite.

For at most 256 free edges, compute the full dense generalized spectrum and check
its kernel dimension. Otherwise use symmetric projected shift-invert
`OPinv=P (S-sigma*M)^-1 P.T`, with `sigma=(2*pi*f_target*L/c0)**2`.
Then `OPinv M` annihilates gradients and preserves the physical transformed
eigenvalues `1/(k2-sigma)`. No penalty changes the Maxwell eigenproblem. Direct
sparse factorizations are used for H and the shifted matrix.

For N requested modes, the sparse candidate budget is
`min(max(2*N, N+8), physical_dofs, free_edges-1)`, with
`physical_dofs=free_edges-interior_nodes`. ARPACK uses
`ncv=min(free_edges,max(6*candidates,90))`, tolerance `1e-10`, at most 50000
iterations, and a seeded (`0`) random initial vector. A single bounded search is
performed; repeated eigenvalues are never deduplicated.

The kernel screen is `1e-8` times the analytic box fundamental k² in normalized
coordinates. This scale is independent of target and supplies no returned
eigenvalues. Selected vectors must satisfy:

- free-edge relative residual
  `||S q-lambda M q|| / (||S q||+abs(lambda)*||M q||) <= 1e-8`;
- maximum entrywise error in `Q.T M Q-I <= 1e-7`;
- M-norm of the gradient projection `<= 1e-9`.

These residuals exclude constrained boundary rows, which can carry wall reactions.
They measure the discrete equations, not error relative to the continuum answer.

Invalid arguments or unrepresentable internal scales raise `ValueError`.
Insufficient physical degrees of freedom/candidates, significant negative
eigenvalues, non-finite output, failed factorization, nonconvergence, or failed
quality checks raise `RuntimeError` with no partial result. A target at a discrete
eigenvalue can make the shifted factorization singular; choose a nearby target.
No silent count reduction, zero padding or tolerance relaxation is performed.

## External meshes

`solve_cavity(mesh, *, pec_faces=None, mode_count=6, target_frequency)` runs
the same assembly, projected search and checks on any tetrahedral mesh of the
[tetrahedral mesh format](mesh3d_format.md): a `galerkin.Mesh3D` with tagged
outward faces, from `from_mesher` of a meshine or gmshio mesh or from `box_mesh`,
coordinates in metres. The mesh is checked on entry (`Mesh3D.check`).

- `pec_faces`: the face tags that carry the perfect conductor; `None` means every
  tagged face. Faces left out keep the natural condition `n x curl E = 0`
  (perfect magnetic conductor). Unknown tags raise `ValueError`.
- `mode_count`, `target_frequency`: as above. JAX or PyTorch values raise
  `TypeError`: the derivative path exists only for `solve_cavity_box`'s `box_size`.
- The mesh is scaled by its longest bounding-box edge; the kernel cutoff
  `1e-8 * fundamental` uses the lowest TE resonance of that bounding box, so a
  domain much smaller than its bounding box has a lower (more conservative) cutoff.
- The result's `mesh` is the one given; `pec_faces` records the tags and
  `gradient_kernel_dimension` the counted kernel.

The gradient kernel is counted from the PEC surface instead of the box formula:
on the free edges the curl-curl kernel consists of the gradients of nodal
potentials that are constant on each connected component of the PEC surface
(nodes joined by PEC edges), modulo constants, so its dimension is
`(nodes not on PEC) + max(components, 1) - 1`. With all six walls PEC and a
connected boundary this is the number of interior nodes, the count the box
solver always used; with PEC on `z0` and `z1` only it is the free nodes plus one.
The dense path (<= 256 free edges) recounts the kernel from the spectrum and
refuses a mismatch; the projector uses the same potential basis. On meshes with
unconstrained holes (harmonic fields that are not gradients) the count is too
small and the dense check fails: such domains are outside this contract.

`tests/galerkin/test_cavity_mesh.py` grades the mesh route on meshes that
`meshine.extrude` builds from an unstructured footprint of the 1.0 x 0.8 x 0.6 m
box (no Gmsh), target the mean of the three lowest resonances:

| Gate | Requirement | Measured (Linux, this change) |
| --- | --- | --- |
| M1 TM110, TE101, TE011 against the analytic cavity at sizes 0.2, 0.1, 0.05 m | order >= 1.8 (least-squares slope of the worst relative error), finest <= 2e-3 | worst relative errors 2.34e-2, 6.26e-3, 1.64e-3; order 1.918 |
| M2 the box solver's own alternating Kuhn mesh (2,2,2 dense and 4,3,3 sparse) through both routes | relative frequency difference <= 1e-10 | 0 (bit-identical on both paths) |
| M2 extruded mesh against `solve_cavity_box` at matching subdivisions | difference decreases with refinement; orders reported | 1.83e-2, 5.16e-3, 1.38e-3; orders 1.83, 1.91 |
| Gradient kernel on the 2x2x2 box with PEC on all walls, on `z0`+`z1`, on `z0`, on none | counted kernel 1, 10, 18, 26 confirmed by the dense spectrum | passes |
| PEC on `z0`+`z1` only, PMC sides, 6x5x4 box | lowest two resonances c/(2a), c/(2b) within 2e-2 | passes |

The extruded mesh is not the alternating Kuhn mesh (the prism split follows the
vertex order, the Kuhn box reflects per cell parity), so the two routes agree
only in the limit; on the same mesh they agree to roundoff.

## Reproducible validation and convergence repair

From the repository root, with the local test dependencies installed:

```bash
python -m pytest -q tests/galerkin/test_cavity_solver.py
python -m pytest -q
```

Tests compare refsol TE/TM enumeration with independent transverse-amplitude
counting, complete dense discrete spectra, the 343-dimensional gradient kernel
in a low-target sparse search, full PEC zeros, SI reassembly and reconstruction,
physical scaling and degenerate subspaces, and injected numerical failures.

The fixed convergence sequence is `n=4,8,16` in every direction, target squared
wave number `1.3 * analytic_fundamental`, comparing complete clusters. With the
alternating mesh, at n=16:

| Box (m) | Cluster multiplicities | Last mean k² error orders | Maximum individual f error |
| --- | --- | --- | --- |
| `(1,1,1)` | `3,2,6` | `2.0880, 1.9627, 2.0639` | `0.1657%` |
| `(1,.8,.6)` | `1,1,1,2` | `1.9393, 2.0296, 1.9988, 1.8929` | `0.1881%` |

All mean errors decrease at every step and the final orders exceed the unchanged
**1.8** gate. The rectangular 111 cluster width contracts at order `2.0103`;
all three cube widths are at roundoff (relative width at most `2.1e-14`).
The rectangular 111 signed mean relative errors are `+0.0066232970`,
`+0.0025322041`, `+0.0006818301`.

The original parallel-diagonal Kuhn mesh failed this exact gate: its rectangular
111 signed mean errors were `-0.0038258485`, `+0.0007879605`, `+0.0003363018`,
giving final order **1.2284**. The negative/positive individual errors converged
at orders `2.2708` and `1.9130`; cancellation in their mean obscured the expected
rate on this fixed sequence. The repair changes the actual mesh family, with no
hidden refinement, spectral correction, tolerance change, skip or xfail. The
original fixed convergence test body is retained unchanged.

The [validation plan](cavity3d_validation.md), the exact-source
[mesh revalidation](cavity3d_alternating_validation.md) and the
[convergence diagnosis](cavity3d_convergence_diagnosis.md) are kept as historical
records next to this page. Their recorded commands use the paths of the time;
the diagnosis script is `studies/cavity3d_convergence_diagnosis.py`.

Separate diagnostics distinguish selection and eigensolver error from this mesh
error. At n=4 both mesh families agree with the complete dense generalized
spectrum within `4.7e-14` relative and both have exactly 27 gradient modes. Raising
the requested count from 5 to 11 leaves the first five values unchanged within
`6.7e-16` and preserves the 111 mass-normalized eigenspace to roundoff.

An independent volume quadrature compares the 111 field subspace with the exact
standing waves. Their amplitude vectors are perpendicular to `(pi/a,pi/b,pi/c)`
and normalized by `sqrt(8/(a*b*c))`. The comparison uses both singular values of
the continuous L2 overlap, rather than assigning unique TE/TM vectors. At n=8:

| Mesh | Two overlap singular values | Relative subspace projection error |
| --- | --- | --- |
| Parallel diagonals | `0.98605, 0.97110` | `0.20576` |
| Alternating diagonals | `0.98928, 0.98206` | `0.16866` |

At n=4 the alternating values are `0.95618, 0.92750` (parallel:
`0.93536, 0.86931`), confirming both polarizations even on the coarse mesh.
Five-point tensor Gauss quadrature under a tetrahedral Duffy map is checked
against six-point quadrature at absolute tolerance `1e-9`. The projection error
is `sqrt(1 - mean(singular_values**2))`. These checks, raw Maxwell residuals,
mesh conformity/reflection tests and the fixed spectral gates are complementary;
none is substituted for another.
