# 3D J2 (von Mises) plasticity

[한국어](../../locales/ko/pages/packages/galerkin/plasticity3d.md)

`galerkin.plasticity3d.solve_j2_plasticity_3d` follows a small-strain elastoplastic solid along a
path of load factors: loading past yield, unloading and reversed loading, with residual stress and
plastic strain at the end. Typical uses are metal parts loaded beyond yield: lead frames, clips,
pads, bolt heads, press fits.

```python
from galerkin.mesh3d import box_mesh
from galerkin.plasticity3d import solve_j2_plasticity_3d

mesh = box_mesh(1.0, 0.1, 0.1, 20, 2, 2)
clamp = {(int(n), c): 0.0 for n in mesh.boundary["x0"] for c in range(3)}
result = solve_j2_plasticity_3d(
    mesh, youngs_modulus=200e9, poisson_ratio=0.3, yield_stress=250e6,
    isotropic_hardening_modulus=10e9, kinematic_hardening_modulus=5e9,
    prescribed_displacement=clamp, traction={"x1": (0.0, -3e7, 0.0)},
    load_factors=[0.25, 0.5, 0.75, 1.0, 0.5, 0.0])      # load, then unload
result.equivalent_plastic_strain     # (T,) accumulated plastic strain
result.displacement                  # (N, 3) m, the permanent set after unloading
result.stress                        # (T, 3, 3) Pa, residual stress
```

## Model

Isotropic linear elasticity (E, nu), the von Mises yield function with linear isotropic hardening
`H_iso` and linear (Prager) kinematic hardening `H_kin`, and associative flow:

    f = |dev(sigma) - alpha| - sqrt(2/3) (sigma_y + H_iso ep)
    d eps_p = dgamma n,   d alpha = (2/3) H_kin dgamma n,   d ep = sqrt(2/3) dgamma,   n = (dev(sigma) - alpha)/|.|

In uniaxial stress this is a bilinear law: slope E, then `E H/(E + H)` with `H = H_iso + H_kin`,
yield at `|sigma - H_kin eps_p| = sigma_y + H_iso ep`. `H_iso = H_kin = 0` (the default) is perfect
plasticity. Each is a scalar or a mapping from region names, like E and nu.

- **Integration.** At every integration point the backward Euler radial return, in closed form for
  linear hardening: `dgamma = f_trial / (2G + (2/3)(H_iso + H_kin))`. The consistent tangent is
  `K 1⊗1 + 2G theta P_dev - 2G thetabar n⊗n` with `theta = 1 - 2G dgamma/|xi_trial|` and
  `thetabar = 1/(1 + (H_iso + H_kin)/(3G)) - (1 - theta)` (Simo and Hughes, Computational
  Inelasticity, 1998, section 3.3). It is symmetric.
- **Elements.** A `Mesh3D` gives linear tetrahedra with one point; a straight-sided
  `QuadraticMesh3D` gives ten-node tetrahedra with the positive four-point degree-2 rule and a
  plastic state per point.
- **Loads.** Prescribed displacement, body force and traction as in `solve_elasticity_3d` (vectors
  or callables), all multiplied by the load factor. `load_factors` is the path after the unloaded
  state, in order; it may fall and change sign. To give each load its own path, see
  [Loads with their own factors](#loads-with-their-own-factors).
- **Newton iteration.** At each factor the prescribed increment is spread through the tangent, then
  Newton's method with the consistent tangent and SciPy's sparse LU. Convergence: the free-residual
  norm at most `relative_tolerance` (1e-10) times the larger of the internal and applied force
  norms, at most 16 eps times the largest of that, the first residual and the elastic force of the
  total strain (the rounding of a stress-free plastic state, such as uniaxial unloading to zero
  stress), or 1e-9 below the first residual and no longer halving. The elastic force in that floor
  is capped by the larger of its value and the elastic force `2G |eps_p|` of the plastic strain at the
  converged start of the increment: an iterate's own elastic force grows with its displacement, so
  without the cap a diverging iterate beyond the limit load raised its own floor above its residual
  and was accepted (A1). Updates take the first fraction
  1, 1/2, ..., 1/256 that lowers the residual norm; an increment that fails is halved up to 8 times,
  then `PlasticityConvergenceError` carries the last converged state.

## Loads with their own factors

`load_cases` names the loads and `load_factors` then gives one sequence per name. It works the same way in this solver,
[`solve_chaboche_plasticity_3d`](chaboche_plasticity3d.md) and [`solve_drucker_prager_3d`](drucker_prager3d.md). A bar
is pulled to 1.2 times yield and held there, then sheared:

```python
result = solve_j2_plasticity_3d(
    mesh, youngs_modulus=200e9, poisson_ratio=0.3, yield_stress=250e6, isotropic_hardening_modulus=10e9,
    prescribed_displacement=clamp,                                   # supports only: zeros
    load_cases={"pull": {"traction": {"x1": (300e6, 0.0, 0.0)}},
                "shear": {"traction": {"x1": (0.0, 5e6, 0.0)}}},
    load_factors={"pull": [0.8, 0.9, 1, 1, 1], "shear": [0, 0, 0, 0.5, 1]})
result.load_factor                   # (5, 2), one column per case
result.load_case_names               # ("pull", "shear")
```

- Each case holds any of `traction`, `body_force_density` and `prescribed_displacement`, in the usual forms. Step k applies
  the sum over the cases of factor k × load. All sequences have the same length.
- **The first step starts from zero.** All factors move on a straight line from one step to the next, and from 0 to the
  first entries. If the first load alone makes the body yield, reach it in several steps, as `pull` does here.
- `prescribed_displacement` outside the cases holds only supports (zeros). A component that any case prescribes is held
  in every step, also while that case's factor is 0. Its value is the sum over the cases. To control a displacement
  only after another load is in place, give the first case the displacement that load causes, as the
  [triaxial example](../../../examples/galerkin/triaxial_test_3d.py) does.
- `traction` and `body_force_density` belong inside the cases. Unknown entries, names that differ between the two mappings
  and sequences of different lengths are refused, and the message lists them.
- An increment that fails is halved for all cases together, along the same line. `PlasticityConvergenceError.load_factor`
  has one entry per case.
- In the plastic range the order of loading changes the result. In the tests, 0.4 % axial strain and shear applied in
  three orders to the same end strain leave a shear stress of 0.58, 0.38 or 0.04 of the yield stress.
- There is no restart: every call starts free of stress. Put all stages into one call.

## Curved faces

`curved_faces={tag: (center, radius)}` makes tagged exterior faces of a `QuadraticMesh3D` spherical:
their vertices must lie on the sphere (to 1e-8 of the radius) and the midpoints of their edges move
radially onto it. Elements touching those faces use the isoparametric map: the Jacobian of the
ten-node map at each of the four points, |det J|-weighted element means, tractions on the six-node
curved surface map (Dunavant's degree-6 rule) and the body force with the 14-point rule. A map that
folds an element is refused (ValueError: refine the mesh at the curved face). `result.geometry_nodes`
gives the coordinates used. This is the three-dimensional counterpart of the curved-edge triangles of
galerkin's two-dimensional P2 solvers (`curved_edges`), kept inside this module; only spheres are
supported.

```python
result = solve_j2_plasticity_3d(mesh, ..., traction={"inner": lambda p, n: -p0 * n},
                                curved_faces={"inner": ((0, 0, 0), 0.1), "outer": ((0, 0, 0), 0.2)},
                                load_factors=factors)
```

## Residuals that stall at rounding

Displacements are stored to about 1e-16 of themselves, so the internal forces carry about `eps |K| |u|`. In a slender
body that is more than the tolerance: on ten-node bars from a length/thickness of 200 on, the residual never reached
1e-10 of the loads and right answers were refused. When the residual can no longer be reduced (no line-search fraction
does, or three steps in a row fail to halve it), a step is now accepted if

- the free residual norm is at most 16 eps times that of `|K| |u|`, so rounding explains it, and
- the Newton correction still asked for is at most 1e-6 of the largest displacement and its strain at most 1e-4 of the
  largest strain among similar elements.

`stopping_correction_history` keeps the two numbers of such a step, `()` for a step that met the tolerance. The first
estimates the error of the displacement. The rule is that of the [Chaboche](chaboche_plasticity3d.md),
[Drucker–Prager](drucker_prager3d.md), [finite-strain](finite_strain_plasticity3d.md) and
[hyperelastic](hyperelasticity3d.md) solvers too.

Checked with three OpenBLAS kernels, in metres and millimetres, against a separate Newton iteration with 80-bit forces:

| Registered | Result |
|---|---|
| Steel cantilevers of 200 to 1000 thicknesses, own weight and a deflection of 0.1 L, are solved | met at a Poisson ratio of 0.3, the only one registered: all 432. A review refused 6 of 151 right answers at 0.45 and 0.49, from 677 thicknesses on |
| An answer accepted by the rule is within 1e-5 | met: at most 1.5e-6, near a collapse load; the Ogden and finite-strain answers had no separate reference |
| An actual error above 1e-12 is at most 10 times the estimate | **registered, not met**: 8 answers, 1.5e-12 to 1.6e-11 off (up to 1.0e-10 in the review), had smaller estimates |
| Loads up to and beyond the collapse load of a perfectly plastic bar and the buckling load of a column | met: every accepted step is an equilibrium; none is accepted beyond the collapse load of the mesh |
| Forces with a random part of 1e-6 of the loads are refused | **registered, not met** in slender bars: refused at 20 thicknesses; at 300 and 1000 the rounding is larger than that part, and the accepted answers were at most 4e-8 off |
| 577 solves of the existing tests | met: identical to the bit |

At 3000 thicknesses some of these loads are solved and some refused, depending on the unit and the processor.

Rounding can also decide whether an increment is halved, and the answer of a perfectly plastic body depends on its increments.
Close to a collapse load the same document can therefore differ by about 1 % between processors or units: 1.6 % on a bar of
636 thicknesses at a Poisson ratio of 0.49.

## Results

`J2Plasticity3DResult` (`.units` gives each unit):

| Field | Shape | Unit |
|---|---|---|
| `displacement` | (N, 3) | m |
| `strain`, `stress`, `plastic_strain`, `back_stress` | (T, 3, 3) | 1, Pa, 1, Pa |
| `equivalent_plastic_strain`, `von_mises_stress` | (T,) | 1, Pa |
| `applied_force`, `reaction_force`, `residual_force` | (N, 3) | N |
| `load_factor`, `displacement_history`, `equivalent_plastic_strain_history`, `reaction_force_history` | (K,), (K, N, 3), (K, T), (K, N, 3) | 1, m, 1, N |
| `residual_history` | K tuples | N |
| `load_case_names` | `()`, or C names | — |

Per-element values are constant on linear tetrahedra and means of the four points on ten-node
tetrahedra (`von_mises_stress` is that of the mean stress). `applied_force` is the load at factor
1; `reaction_force` is the support force on the prescribed components, the internal force there
minus the load factor times `applied_force`. Histories include halved increments. With C load cases
`load_factor` is (K, C) and `applied_force` (C, N, 3), each case at factor 1.

## Validation

Criteria Q1–Q6 were registered before the solver existed (E = 200 GPa, nu = 0.3, sigma_y = 250 MPa;
hardening H_iso = 10 GPa, H_kin = 5 GPa where stated). Tests: `tests/galerkin/test_plasticity3d.py`,
`tests/galerkin/test_crosscheck_skfem_plasticity3d.py`.

| | Check | Criterion | Measured | |
|---|---|---|---|---|
| Q1 | uniaxial stress (displacement control, 0 → 4 eps_y → 0 → −4 eps_y → 0), pure shear (0 → 4 gamma_y → 0 → −4 gamma_y), uniform compression; P1 and P2, with and without hardening, against scalar return mappings | displacement, stress, plastic strain, back stress, reaction ≤ 1e-10 | ≤ 4.7e-15; compression: plastic strain exactly 0 | met |
| Q2 | Hill's pressurised thick sphere, a = 0.1 m, b = 0.2 m, perfect plasticity, pressures for plastic radii 1.2a and 1.5a; mean radial displacement of the inner and outer surfaces | at n = 16: P1 ≤ 1e-2, P2 ≤ 2e-3; falling with n = 4, 8, 16 | at n = 16: P1 1.2e-2 to 3.0e-2, P2 5.1e-3 to 6.0e-3; u(a) at the higher pressure P1 0.19, 0.083, 0.030 and P2 0.070, 0.020, 0.0055 for n = 4, 8, 16 (every error falls) | **registered, not met** (bound at n = 16); falling: met |
| Q3a | algorithmic tangent against central differences of the stress, 10 elastic and 10 plastic states, with and without hardening | ≤ 1e-6 | ≤ 3.7e-8 | met |
| Q3b | assembled tangent against central differences on the sphere (n = 4) in a partly plastic state | ≤ 1e-6; symmetry ≤ 1e-12 | ≤ 5.6e-9; ≤ 1.3e-16 | met |
| Q3c | Newton on the sphere, n = 8: pairs with e_k ≤ 1e-3, e_(k+1) ≥ 1e-10 | ≥ 90 % with ln-ratio ≥ 1.8, at least 10 pairs | every pair ≥ 1.88, but 5 (P1) and 6 (P2) pairs | **registered, not met** (count) |
| Q4a | uniform uniaxial, one step against 64 to 4 eps_y | ≤ 1e-12 | ≤ 1.8e-15 | met |
| Q4b | sphere P1 n = 8, 10 against 80 steps to p0 | u(a) ≤ 1e-3 | 6.5e-4 | met |
| Q5 | sphere n = 8 with hardening, loading to p0 and unloading, against stored scikit-fem 12.0.2 values (same mesh and P2 rule) | displacement, plastic strain, reaction ≤ 1e-8 | P1 ≤ 3.1e-15, P2 ≤ 1.0e-14 | met |

Q2: the sphere replaces the thick cylinder of the first proposal. For a compressible von Mises
material the pressurised thick cylinder (plane strain) has no closed form; the thick sphere has one
for any Poisson ratio (Hill, The Mathematical Theory of Plasticity, 1950): `sigma_theta - sigma_r =
sigma_y` in the plastic zone, `p = 2 sigma_y ln(c/a) + (2 sigma_y/3)(1 - c^3/b^3)`, Lamé outside the
plastic radius c, and inside it the displacement follows from the elastic volume change because
plastic flow is isochoric. Post hoc diagnosis (not a criterion): the same meshes in the elastic range
(p = 0.5 p_y, Lamé) give 0.88 % (P1) and 0.53 % (P2) at n = 16, falling at second order with the
inner-surface area of the faceted mesh (0.33 % short at n = 16). Under plasticity the P2 error is
that geometric error; P1 adds about as much again, the locking of linear tetrahedra under isochoric
plastic flow. The largest centroid radius of yielded elements reaches 0.148 m against c = 0.15 m.
The registered bounds did not allow for the faceted surface; they are kept. The P2 n = 16 row
(55,539 unknowns, 20 load factors) took 89 minutes on one machine; the registered rows run only
with `OPENPHYSICS_PLASTICITY3D_GATES=1`.

Q3c: every pair of the window is quadratic (1.88 to 2.53); Newton usually jumps from above 1e-3 to
below 1e-10 in one update, so the registered window holds only 5 and 6 pairs. A test checks the
ratio clause on n = 4.

Curved faces (follow-up criteria C1–C5, registered before the curved geometry existed; tests
`tests/galerkin/test_plasticity3d_curved.py`, `tests/galerkin/test_crosscheck_skfem_plasticity3d_curved.py`):

| | Check | Criterion | Measured | |
|---|---|---|---|---|
| C1 | thick sphere in the elastic range (p = 0.5 p_y, Lamé), curved P2, order of u(a) and u(b) from n = 8 to 16 | ≥ 2.8 | 2.81, 2.94 (straight P2: 1.90, 2.12) | met |
| C2 | the Q2 path on curved P2 at n = 16 | four errors ≤ 2e-3 | 5.0e-4 to 8.6e-4 (straight P2 Q2: 5.1e-3 to 6.0e-3); n = 4, 8: largest 3.3e-2, 5.5e-3 | met |
| C3 | straight results unchanged | ≤ 1e-14 | sphere n = 8, P1 and P2: identical (0) to the solver before the change | met |
| C4 | the Q5 case on curved P2 against stored scikit-fem 12.0.2 values (MeshTet2, midpoints moved by the same rule) | ≤ 1e-8 | displacement 2.2e-14, plastic strain 2.0e-14, reaction 3.4e-15 | met |
| C5 | assembled tangent on curved P2 against central differences; a folding map | ≤ 1e-6, symmetry ≤ 1e-12; refused | 5.4e-9, 7.1e-17; a one-layer octant is refused | met |

The C4 plastic strain is the equal-weight mean of the four points (scikit-fem's stored quantity);
the solver's |det J|-weighted element mean differs from it by 0.6 % on these curved elements.

Acceptance of a Newton iterate (follow-up criteria A1–A5, registered after a step beyond the limit
load was accepted on a diverged state and before the change; tests in
`tests/galerkin/test_plasticity3d.py`):

| | Check | Criterion | Measured | |
|---|---|---|---|---|
| A1 | perfect plasticity, rollers, traction 1.2 sigma_y (uniaxial, limit factor 5/6), factors 0.5, 1: a 129-node, 384-tetrahedron bar and `box_mesh` blocks of 1 and 8 x 2 x 2 cells | `PlasticityConvergenceError` at a factor in [0.5, 5/6); every accepted state below 5/6 and elastic, displacement ≤ 1e-10 from the uniaxial solution | raises at 0.83303 on each mesh; every accepted state ≤ 7.5e-15. Before the change the factor 1 was accepted with max\|u\| 6.4e8 m (bar), 1.9e11 m (one cell) | met |
| A1c | a clamped one-cell block under 1.2 sigma_y | raises below 1 | raises at 0.875, before and after the change (the defect does not occur there) | met |
| A2 | existing results | existing tests and stored scikit-fem values unchanged; result arrays bit-identical | every existing test passes unchanged; SHA-256 of all 55 solve results of the plasticity tests equal before and after, except the case past the limit | met |
| A3 | hardening block loaded to 1.5 sigma_y and unloaded to zero force (a stress-free plastic state) | accepted by the rounding clause; residual of the returned state in exact rational arithmetic ≤ that floor | float residual 3.4e-7 N, exact 3.3e-7 N, floor 5.2e-6 N (0.065). The iterate accepted before the change at 1.2 sigma_y: exact residual 2135 N (0.19 of the load), new floor there 1.2e-10 N | met |
| A4 | the tests catch five altered rules (cap removed, cap without the plastic term, cap from the iterate's plastic strain, rounding clause removed, floor without the elastic force) | each caught | four caught; **the cap without the plastic term is not caught**: on the registered path (0 → 2 → 0 → 1 eps_y) the residual is 0.19 of that smaller floor | **registered, not met** (one of five) |
| A5 | OpenBLAS Haswell and SkylakeX kernels, one thread and default threads | A1–A3 hold in each | hold | met |

Loads with their own factors, in all three solvers (criteria registered before the code; tests in
`tests/galerkin/test_plastic_load_cases3d.py`; J2 with E = 200 GPa, nu = 0.3, sigma_y = 250 MPa, the other models with the
constants of their pages):

| | Check | Criterion | Measured | |
|---|---|---|---|---|
| B1 | one-factor calls before and after the change, the three solvers and finite strain: SHA-256 of every result array, with halved increments and failed paths | identical | identical | met |
| B2 | one load case against the one-factor call | bit-identical | bit-identical | met |
| S1 | J2: axial strain held at yield, then shear, P1 and P2, 10 to 80 steps, closed form (Prandtl–Reuss) | stress and axial plastic strain ≤ 1e-9; shear strain and p: order 0.9 to 1.15, ≤ 1e-2 at 80 steps | 1.6e-14; order 1.01 and 1.02, 6.8e-3 and 8.4e-3 | met |
| S2 | Drucker–Prager: triaxial compression and extension under 1 and 3 MPa, against Mohr–Coulomb | ≤ 1e-9 | 9.3e-15 | met |
| S3 | the same with the axial load raised beyond the strength | stops with the confinement in place, below the strength and within 1 % | confinement factor 1, axial 0.99963 | met |
| S4 | strain paths with one case per strain component, Chaboche and Drucker–Prager, against a general root finder on the tensor equations | ≤ 1e-9 | 2.1e-13 | met |
| O1 | J2: three orders of loading to the same end strain, against the root finder | ≤ 1e-9; shear stresses differ by > 0.5 sigma_y | 4.1e-15; 0.54 | met |
| O2 | elastic range: order; two equal cases against one combined; order of the names | ≤ 1e-10 | 4.8e-16 | met |
| H1 | halved increments: on the straight line of all factors; rerun with the recorded factors | 1e-14; bit-identical | holds | met |
| C1 | a plastic body unloaded by an opposite case instead of a falling factor | ≤ 1e-9 | 0 | met |
| G1 | Drucker–Prager sphere under 3 MPa on both faces, then inner pressure to plastic radii 1.2a and 1.5a, curved P2, n = 4, 6, 8, closed form | at n = 8 ≤ 2e-2; falling; order ≥ 1 | largest 3.9e-2, 1.4e-2, 7.4e-3; order ≥ 2.4 | met |
| G2 | Chaboche sphere, inner and outer pressure out of phase for 1.25 turns in 40 steps, against a 1D solution | the same | largest 4.7e-2, 1.6e-2, 7.1e-3; order ≥ 2.2 | met |
| T1 | last residual pair of every plastic step of G2 at n = 4: e_(k+1)/e_k² | ≤ 20 | ≤ 5.3 | met |

The n = 8 rows of G1 and G2 run only with `OPENPHYSICS_PLASTIC_MODELS_GATES=1`.

## Limits

- **Parts that nothing holds are refused before the solve.** Every separate part, and every part that meets the rest only
  along a line or at a point, must be held by its supports; the `ValueError` gives the number of free motions. The rule
  is that of the [linear solve](elasticity3d.md). Earlier releases took a part hinged on an edge when the load did not turn it, with a turn that depended on the node numbers.
- `load_cases` covers loads of fixed direction and shape with separate factors. The body starts free of stress and there
  is no restart; a stress field cannot be given.

- Small strain only; no large rotations (see `galerkin.hyperelasticity3d` for large elastic
  deformation). Linear hardening only; no rate dependence, temperature, damage or contact.
- Linear tetrahedra lock when plastic flow (isochoric) dominates; prefer ten-node tetrahedra.
  Straight-sided meshes of curved surfaces also carry a geometric error (Q2); curve spherical
  faces with `curved_faces` (C1, C2). Other curved surfaces (cylinders, splines) are not supported.
- One sparse LU per Newton update. An increment whose starting tangent is bitwise that of the previous
  increment (while the body stays elastic) reuses that factor instead, with the same answers bit for bit. The
  kept factor is released before any other, so one factor is alive at a time. It is kept only up to an
  estimated 512 MiB: while kept, it is alive during the next tangent's assembly, which raised peak memory by
  about 17 % at 7,776 and 24,336 unknowns. A larger factor is freed after its solve. JAX and PyTorch values
  are refused (TypeError).
- Beyond the limit load of a perfectly plastic body there is no equilibrium: the solve raises
  `PlasticityConvergenceError` with the last converged factor, which lies below the limit by the
  last halved increment, not at it. The floor of the rounding clause is a bound of the rounding of
  the stress, not an estimate: a residual well below it (A3: 0.065 of it) is accepted, and the plastic
  term of its cap is a margin that no test separates (A4).
