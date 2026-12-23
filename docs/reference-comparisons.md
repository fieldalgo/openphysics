# Reference-tool comparisons

**English** | [한국어](locales/ko/pages/reference-comparisons.md)

Selected problems are solved twice: with galerkin and with an independent tool,
either run live in the tests or, for a tool too heavy for CI, read from stored
results. The comparison is recorded separately from each feature's
analytical acceptance references, which stay unchanged.

- **Same discretization** (same mesh, element, coefficients and boundary data):
  both tools must produce the same discrete solution. The relative difference is
  gated at `1e-9`, far above roundoff and far below any discretization error.
  This checks assembly, boundary handling and solvers, code against code.
- **Different discretization** (another element order or quadrature, or the
  tool's own mesh): the differences are reported. A gate is allowed only when the
  reference's own convergence self-check is gated in the same test. Even then, tool
  agreement is not our convergence evidence: that comes from our own refinement
  sequence and the analytical tests. The first such gate is
  `tests/simcase/test_crosscheck_skfem_thermal_steady3d.py`; see
  [Studio 3D heat cards](#studio-3d-heat-cards).

Agreement between tools is not convergence evidence. Convergence and accuracy
claims still come from analytical references and mesh-refinement studies.

## Tools

| Tool | Version | License | How it is used | Mode |
|---|---|---|---|---|
| [scikit-fem](https://github.com/kinnala/scikit-fem) | `>=12,<13`; CI pins 12.0.2 | BSD-3-Clause | Imported in tests from the test-only extra `galerkin[crosscheck]` | live |
| [symfem](https://github.com/mscroggs/symfem) | `==2025.12.0` (sympy 1.14.0 in CI) | MIT (sympy: BSD-3-Clause AND MIT) | Same; [element definitions](#element-definitions) only | live |
| [modesolver](https://github.com/thomas-e-murphy/modesolver) | 3.0.2, git `6f54c5e` | MIT | Vector finite differences; run in a separate environment, results stored ([below](#stored-comparisons)) | stored |

By choice, only permissively licensed tools are installed as test extras and
run in CI (see [third-party software](third-party.md)). Tools under weak
copyleft (LGPL, such as NGSolve) or GPL are not imported or installed by this
repository; if compared at all, they run as separately installed, unmodified
programs in their own environment and process, and only their numerical results
are reported. AGPL tools are not used.

## Running

```bash
python -m pip install -e "packages/galerkin[crosscheck]"
OPENPHYSICS_CROSSCHECK_DIR=.validation/crosscheck \
  python -m pytest -q tests/galerkin/test_crosscheck_skfem.py \
    tests/galerkin/test_crosscheck_skfem_lossy_cavity.py \
    tests/galerkin/test_crosscheck_skfem_multimaterial.py \
    tests/galerkin/test_crosscheck_symfem_elements.py \
    tests/galerkin/test_crosscheck_symfem_coefficients.py
```

Without the tool the tests skip locally. CI sets
`OPENPHYSICS_REQUIRE_CROSSCHECK=1`, so a missing tool fails instead, and keeps
each record in `.validation/crosscheck/` inside the Linux job's artifact. The
installed-wheel run keeps its records in `.validation/installed-crosscheck/`
inside the `installed-test-results` artifact.

## Record format

Each comparison emits one JSON record (schema `openphysics.crosscheck/1`),
printed into the JUnit output and optionally written to a file. The helper is
`tests/galerkin/crosscheck.py`.

| Field | Content |
|---|---|
| `case`, `physics` | Case identifier and the problem solved |
| `openphysics` | Distribution, installed version, API and discretization |
| `reference` | Tool, exact installed version, SPDX license, source URL, how it is used, its discretization |
| `matched` | Conditions made identical (mesh, element, coefficients, boundary data, forms) |
| `not_matched` | Known differences (element order, quadrature, eigensolver) |
| `observables` | Per quantity: name, unit, metric, value, gate (`null` = reported only), pass/fail |
| `analytical_acceptance` | Where the feature's analytical pass/fail lives; never replaced by the comparison |
| `wall_time_s` | Wall time of each tool's assembly and solve |
| `not_measured` | What the record does not cover (currently peak memory, which one shared process cannot separate per tool) |
| `environment` | Python, platform, numpy and scipy versions |
| `role` | Always `code-to-code comparison; not convergence evidence` |

## Current cases

Values from a local Linux run (Python 3.12, numpy 2.5.4, scipy 1.18.1,
scikit-fem 12.0.2). The CI records of each commit are authoritative.

| Case | galerkin | scikit-fem | Observable | Difference | Gate |
|---|---|---|---|---|---|
| `heat-p1-slab` | `thermal.solve_steady_heat`, P1 | `ElementTriP1` | nodal temperature; element heat flux | 2.1e-15; 4.0e-14 | 1e-9 |
| `elasticity-p1-plane-strain-cantilever` | `elasticity.solve_elasticity`, P1 | `ElementVector(ElementTriP1)` | nodal displacement | 4.5e-13 | 1e-9 |
| `elasticity-p1-plane-stress-cantilever` | same, plane stress | same | nodal displacement | 8.2e-14 | 1e-9 |
| `waveguide-vector-rect-core` | `kernels.solve_modes`, Nedelec x P1 | `ElementTriN1 * ElementTriP1` | effective index, 4 guided modes | 1.5e-15 | 1e-9 |
| `cavity-pec-box` | `cavity.solve_cavity_box`, Nedelec tetrahedra | `ElementTetN0` | lowest 8 eigenvalues k^2 | 1.4e-14 | 1e-9 |
| `cavity-lossy-slab` | `material_cavity.solve_material_cavity_box`, complex eps/mu per tetrahedron | `ElementTetN0`, per-material assembly | six complex k^2; Q | 4.1e-15; 9.2e-14 | 1e-9 |
| `cavity-impedance-walls` | same, Leontovich walls z1 and x0 | `ElementTetN0` + `FacetBasis` tangential mass, `T(k)` frozen at galerkin's `k0` | three complex k^2 at the fixed point | 6.8e-13 | 1e-9 |
| `heat-p1-three-region-wall` | `thermal.solve_steady_heat`, P1, region k and Q | `ElementTriP1`, per-triangle k and Q | nodal temperature; element heat flux | 2.0e-15; 3.1e-13 | 1e-9 |
| `elasticity-p1-plane-strain-three-region-bar` | `elasticity.solve_elasticity`, P1, region E and nu | `ElementVector(ElementTriP1)`, per-triangle Lame parameters | nodal displacement; element stress | 3.7e-13; 3.2e-13 | 1e-9 |
| `elasticity-p1-plane-stress-three-region-bar` | same, plane stress | same | nodal displacement; element stress | 1.6e-12; 1.0e-12 | 1e-9 |
| `thermoelasticity-p1-plane-strain-three-region-bar` | `thermoelasticity.solve_thermoelasticity`, P1, region alpha, E, nu | same, thermal load `beta (T_h - Tref) div v` | nodal displacement; element stress | 4.0e-13; 2.0e-13 | 1e-9 |
| `thermoelasticity-p1-plane-stress-three-region-bar` | same, plane stress | same | nodal displacement; element stress | 4.4e-13; 2.7e-13 | 1e-9 |
| `transient-heat-p1-three-region-wall` | `transient_heat.solve_transient_heat`, P1, region k, c and Q | `ElementTriP1` stiffness and consistent mass, backward Euler in the test | nodal temperature at every stored time | 1.2e-15 | 1e-9 |
| `heat-p1-flux-robin-mixed-slab` | `thermal.solve_steady_heat`, P1, Dirichlet left edge, outward-flux and convection edges (constant and polynomial data, one edge shared); `assemble_stiffness`, `assemble_boundary_mass` | `ElementTriP1`, `FacetBasis` order 7 on the same edges, matched by node pairs | nodal temperature; element heat flux; K, H, fQ, G, B and rhs; convective rate C; reaction | 1.2e-15; 3.8e-14; <= 4.2e-16; 3.2e-14; 3.1e-14 | 1e-9 |
| `heat-p1-flux-robin-robin-slab` | same, convection on the left edge instead of Dirichlet nodes (Robin support only) | same | nodal temperature; element heat flux; K, H, fQ, G, B and rhs; convective rate C | 1.6e-15; 8.7e-14; <= 4.2e-16; 5.4e-14 | 1e-9 |
| `heat-p1-surface-radiation-mms` | `thermal.solve_steady_heat(..., radiation=)`, P1, manufactured field: Dirichlet left edge, radiation, convection and flux on the right edge, radiation and flux on the top (Newton on the exact tangent) | `ElementTriP1`, `FacetBasis` order 7 on the same edges, radiation residual and tangent as forms, own Newton loop | nodal temperature; radiative rate R | 2.1e-15; 8.2e-15 | 1e-9 |
| `heat-tet-p1-surface-radiation-box` | `thermal3d.solve_steady_heat_3d(..., radiation=)`, P1 tetrahedra, fixed x0, radiation and convection on x1, radiation on y1, flux on z0 (Newton on the exact tangent) | `ElementTetP1`, `FacetBasis` order 6 on the same faces, radiation residual and tangent as forms, own Newton loop | nodal temperature; radiative rate R | 1.5e-15; 5.5e-15 | 1e-9 |
| `transient-heat-tet-p1-surface-radiation-box` | `transient_heat3d.solve_transient_heat_3d(..., radiation=)`, the same box from 700 K, consistent mass, five backward-Euler steps (Newton per step) | `ElementTetP1` mass and stiffness, `FacetBasis` order 6, backward Euler with its own Newton loop | nodal temperature at every stored time; radiative rate R per interval | 6.4e-16; 2.1e-15 | 1e-9 |
| `transient-heat-p1-radiation-ambient-time-rectangle` | `transient_heat.solve_transient_heat(..., radiation=)` with a `callback(time)` ambient on the top edge (radiation and convection on the right, flux on the bottom), five steps | `ElementTriP1` mass and stiffness, `FacetBasis` order 7, backward Euler with its own Newton loop, ambient at the end of each step | nodal temperature history; radiative rate R per step | 1.5e-15; 3.9e-15 | 1e-9 |
| `transient-heat-tet-p1-radiation-ambient-time-box` | `transient_heat3d.solve_transient_heat_3d(..., radiation=)` with a `callback(time)` ambient on y1, the box above | same with `ElementTetP1`, `FacetBasis` order 6 | same | 6.4e-16; 2.0e-15 | 1e-9 |
| `heat-tet-p1-natural-convection-box` | `thermal3d.solve_steady_heat_3d(..., natural_convection=)`, P1 tetrahedra, h0 \|T − T_amb\|^(1/4) (T − T_amb): fixed x0, natural convection and convection on x1, natural convection on y1, flux on z0 (Newton on the exact tangent; seven-point face rule) | `ElementTetP1`, `FacetBasis` order 6 on the same faces, residual and tangent as forms, own Newton loop | nodal temperature; natural convective rate | 9.8e-12; 4.2e-10 | 1e-9 |
| `heat-p1-natural-convection-square` | `thermal.solve_steady_heat(..., natural_convection=)`, P1, h0 \|T − T_amb\|^(1/4) (T − T_amb): fixed left edge, natural convection and convection on the right, natural convection on the top, flux on the bottom (Newton on the exact tangent) | `ElementTriP1`, `FacetBasis` order 7 (the same four-point Gauss) on the same edges, residual and tangent as forms, own Newton loop | nodal temperature; natural convective rate | 2.0e-15; 4.7e-15 | 1e-9 |
| `heat-p1-enclosure-radiation-rings` | `thermal.solve_steady_heat(..., enclosure_radiation=)`, P1, grey diffuse exchange across the gap of two concentric rings (1100 K inside, 320 K outside; patch-constant radiosity, view factors by crossed strings and piecewise Gauss, Newton on the exact tangent) | `ElementTriP1`, `FacetBasis` order 7 (the same four-point Gauss) on the same edges; view factors written in the test (clipped crossed strings, taut strings around the inner polygon), own radiosity solve and quasi-Newton loop | nodal temperature; exchanged rate | 1.7e-14; 3.6e-14 | 1e-9 |
| `heat-participating-radiation-p1-square` | `participating_radiation.solve_conduction_radiation(method="p1")`, conduction and radiation in a square with grey walls (1000 K and 400 K) | `ElementTriP1`; radiation eliminated by dense solves, dense Newton | nodal temperature; incident radiation; net radiation into each wall | 2.3e-16; 4.2e-16; 4.8e-16 | 1e-9 |
| `heat-participating-radiation-ordinates-square` | `participating_radiation.solve_conduction_radiation(method="discrete-ordinates")`, the same case, 4 × 8 directions | `ElementDG(ElementTriP1)`, upwind fluxes from both sides' interior facet traces; radiation eliminated by dense solves, dense Newton | nodal temperature; corner incident radiation; net radiation into each wall | 5.7e-16; 1.6e-15; 1.5e-15 | 1e-9 |
| `heat-tet-p1-enclosure-radiation-spherical-shells` | `thermal3d.solve_steady_heat_3d(..., enclosure_radiation=)`, P1 tetrahedra, grey diffuse exchange across the gap of two concentric spherical shells (1100 K inside, 320 K outside; face-constant radiosity, Newton on the exact tangent) | `ElementTetP1`, `FacetBasis` order 5 on the same faces; galerkin's view factor matrix as a shared input, own radiosity solve and quasi-Newton loop | nodal temperature; exchanged rate | 4.0e-15; 1.4e-14 | 1e-9 |
| `heat-p1-conductivity-model` | `thermal.solve_steady_heat(..., thermal_conductivity=ThermalConductivityModel)`, P1, k = 10 exp(2e-3 (T - 300 K)) on the element-mean temperature, Dirichlet left edge, convection right, source (Newton on the exact tangent) | `ElementTriP1`, k as a P0 field of the element means, own fixed-point loop | nodal temperature | 7.8e-15 | 1e-9 |
| `heat-p1-conductivity-model-radiation` | same, radiation on the top edge | same, `FacetBasis` order 7, radiation tangent as a form | nodal temperature | 1.9e-14 | 1e-9 |
| `heat-tet-p1-conductivity-model` | `thermal3d.solve_steady_heat_3d(..., thermal_conductivity=ThermalConductivityModel)`, P1 tetrahedra, k = 10 exp(2e-3 (T - 300 K)) on the tetrahedron-mean temperature, fixed x0, convection x1, source (Newton on the exact tangent) | `ElementTetP1`, k as a P0 field of the means, `FacetBasis` order 6, own fixed-point loop | nodal temperature | 2.0e-14 | 1e-9 |
| `heat-tet-p1-conductivity-model-radiation` | same, radiation on y1 | same, radiation tangent as a form | nodal temperature | 2.2e-14 | 1e-9 |
| `elasticity-p1-plane-strain-traction-plate` | `elasticity.solve_elasticity`, P1, body force, constant and polynomial traction edges, nonzero prescribed u_y | `ElementVector(ElementTriP1)`, `FacetBasis` order 7 traction loads on the same edges | nodal displacement; element stress; body plus traction load; reaction; strain energy | 5.8e-15; 6.1e-15; 2.9e-16; 4.8e-15; 2.2e-15 | 1e-9 |
| `elasticity-p1-plane-stress-traction-plate` | same, plane stress | same | same | 2.3e-14; 1.0e-14; 2.9e-16; 7.3e-15; 3.4e-16 | 1e-9 |
| `helmholtz-p1-abc-cylinder` | `assemble_stiffness`, `assemble_mass`, `assemble_boundary_mass`, `solve_dirichlet`, P1, absorbing term `-(ik - 1/(2R)) B` on the outer edges | `ElementTriP1`, `FacetBasis` boundary mass on the same edges | complex scattered field; its imaginary part; boundary mass B; integral of \|u_s\|^2 over the absorbing boundary | 2.1e-15; 2.1e-15; 8.0e-16; 0 | 1e-9 |
| `heat-p2-reference-slab` | P1 | `ElementTriP2` | vertex temperature: P1 vs P2; P1 vs exact; P2 vs exact | 3.7e-5; 3.6e-5; 1.5e-6 | reported |
| `elasticity-p2-reference-cantilever` | P1, plane stress | `ElementVector(ElementTriP2)` | tip deflection, P1 vs P2 | 1.7e-1 | reported |

The P2 rows show the expected effect of element order on coarse meshes (P1
triangles are stiff in bending); they are not accuracy claims for either tool.

### Studio 3D heat cards

`tests/simcase/test_crosscheck_skfem_thermal_steady3d.py` compares `thermal.steady3d`, run
through `simcase.run`, with scikit-fem on the two Studio 3D heat cards. Its thresholds were
fixed before measuring. Card 1 ("Via in a layer stack") has no analytical solution; card 2
("Copper via through a slab") has an exact one, gated elsewhere. Details and the full table:
[3D steady heat, independent reference](packages/simcase/thermal_steady3d.md#independent-reference-scikit-fem-on-the-studio-3d-cards).

| Check | Comparison | Gate | Result |
|---|---|---|---|
| X1 | same mesh: scikit-fem `ElementTetP1` on our card 1 (40 µm) and card 2 (0.1 m) meshes; nodal T and fixed-temperature heat rates | 1e-9 | passed (≤ 2.4e-12) |
| G0 | reference self-check: scikit-fem `ElementTetP2` on its own tensor grid, L1 to L2 | 2e-3 | passed (≤ 1.9e-3) |
| G3 | card 1 heat balance through `z0` (4 W) | 1e-9 | passed (≤ 1.5e-13) |
| G4 | card 1 mean top-layer rise between the 1D Voigt and Reuss bounds | closed form | passed |
| G1 | card 1 gap to the reference at h = 10 µm | 1e-2 | **not met** (1.7e-2 to 4.0e-2); now reported only |
| G2 | card 1 gap ratio e(10 µm) / e(40 µm) | 0.5 | **not met** for one of four quantities (0.73); now reported only |
| X2′ | card 1 with the oxide and via refined to 3.4, 2.4, 1.7 µm: e(1.7 µm) and e(1.7) / e(3.4) | 1e-2; 0.5 | **not met** for three of four quantities (1.2e-2 to 1.3e-2; 0.62 to 0.65); test removed |
| X1 (graded) | same mesh: scikit-fem `ElementTetP1` on our card 1 mesh graded from its via (near 2 µm, far 40 µm, distance 200 µm; 34,767 tetrahedra); nodal T and the `z0` heat rate | 1e-9 | passed (≤ 1.5e-14) |
| X3 D1 | card 1 graded from its via (near 1.5 µm): gap to the reference, q1–q4 | 1e-2 (a guard chosen after a prototype measurement) | passed (≤ 7.1e-3) |
| X3 D2 | the same at near 2, 1.5, 1 µm: the gap strictly decreasing for q1–q4; e(1 µm) / e(2 µm) | decreasing; 0.6 (a guard chosen after a prototype measurement) | passed (decreasing; 0.49 to 0.55) |
| R0 (a study, run once) | the reference one level finer: (L3 − L2) / L3, q1–q4 | 1e-3 | passed (5.3e-4 to 6.7e-4) |

G1 and G2 fail because the card's meshes resolve the 10 µm oxide with one or two tetrahedron
layers. The same-mesh comparison (X1) rules out the solver. X2′ fails because the Si next to the
via stays at 40 µm.

### 3D Joule heating and transient heat

`tests/simcase/test_crosscheck_skfem_joule_transient3d.py` compares `joule.steady3d` and
`thermal.transient3d`, run through `simcase.run`, with scikit-fem P1 on the same mesh. Its
thresholds were fixed before measuring. scikit-fem assembles its own stiffness, consistent mass,
loads and convection facet terms, and the test runs backward Euler itself. Coefficients come from
the document by an independent classification, and Dirichlet nodes and facets are found by
coordinate. These are code-to-code checks of the kind layer, not convergence evidence. The
analytical checks stay in `test_joule_steady3d.py` and `test_thermal_transient3d.py`.

| Case | Comparison | Gate | Result |
|---|---|---|---|
| XJ1 | `joule.steady3d`, card 2 at 0.1 m, σ 100 / 1 S/m, z1 convecting: nodal V; per-tetrahedron σ\|∇V\|²; nodal T; terminal currents; z0 reaction and z1 convective heat rates | 1e-9 | passed (≤ 6.1e-12) |
| XJ2 | `joule.steady3d`, three layers in series at 0.8 mm: the same quantities without convection | 1e-9 | passed (≤ 2.2e-12) |
| XJ3 | `joule.steady3d`, the XJ2 stack with 500 W/m² into z1: the XJ2 quantities and the applied flux rate against q A | 1e-9 | passed (≤ 5.4e-12) |
| XT1 | `thermal.transient3d`, card 1 at 40 µm, 300 K on z0, a pulse in `Si (top)`: the whole T history; stored heat; per-interval generated and z0 reaction rates | 1e-9 | passed (≤ 8.5e-15) |
| XT2 | `thermal.transient3d`, card 1 insulated, a uniform-rise pulse: the T history; stored heat; per-interval generated rate | 1e-9 | passed (≤ 1.2e-12) |
| XT3 | `thermal.transient3d`, card 1 at 40 µm, 300 K on z0, inward flux on z1, convection on x1, XT1's pulse: the T history; stored heat; per-interval generated, flux, convective and z0 reaction rates | 1e-9 | passed (≤ 8.0e-15) |
| XT4 | `thermal.transient3d`, the three-layer stack at 0.8 mm (extrude route), no fixed face, convection on z1, inward flux on z0, a core pulse: the same without a reaction | 1e-9 | passed (≤ 4.2e-15) |
| XT5 | `thermal.transient3d`, card 2 at 0.1 m (builder route), 300 K on z0, convection on z1, a via source on for two intervals and off for two: the T history; stored heat; per-interval generated and convective rates; the z0 reaction with the floor term | 1e-9; reaction max(1e-9 · max generated, 10 ε S) | passed (≤ 3.0e-14; reaction 5.3e-3 of the allowance) |

The history difference relative to the largest rise is reported only: 2.3e-14 (XT1),
1.2e-10 (XT2), 2.1e-14 (XT3), 5.6e-13 (XT4) and 4.1e-8 (XT5, where a rise of about 1e-4 K sits on 300 K). XT3 and XT4 were registered after XT1 and XT2
and before they were measured. The flux rate is outward positive, so an inward flux is negative. The z0 reaction rate of XT1 and
XT3 is gated per interval at |ΔR| ≤ max(1e-9 × the registered scale, 10 ε S). Here S is the sum
of the absolute values of the residual's terms on the fixed nodes' rows. A reaction is the small
difference of large capacity terms M/dt · T, so a pure ratio gate can fall below its round-off
floor. That happened for a joule.transient3d case. Here the floor changes nothing: both use
about 5e-6 of the allowance.

### 3D electrostatics

`tests/galerkin/test_crosscheck_skfem_electrostatics3d.py` compares
`galerkin.electrostatics3d.capacitance_matrix_3d` with scikit-fem `ElementTetP1` on the same mesh:
meshloom's nested spheres (0.5, 0.75, 1.0) m at h = 0.1, eps 2 in the inner gap and 5 in the outer
one, the inner and middle spheres as conductors against the grounded outer sphere. Its threshold was
fixed before measuring. scikit-fem classifies each tetrahedron's eps by its centroid radius and
finds each sphere's nodes by their radius, independently of the region names and the mesher's tags;
it holds the potentials with `condense` and sums the reaction over each conductor. This is a
code-to-code check; the analytical evidence is in `test_electrostatics3d.py` and
`test_electrostatics3d_main.py` ([3D electrostatics](packages/galerkin/electrostatics_3d.md#validation)).

| Check | Comparison | Gate | Result |
|---|---|---|---|
| EC5 | the 2 × 2 capacitance matrix: max difference over max \|C\| | 1e-9 | passed (2.1e-16) |

### Electroquasistatics

`tests/galerkin/test_crosscheck_skfem_electroquasistatic.py` compares `galerkin.electroquasistatic` and
`galerkin.electroquasistatic3d` with scikit-fem P1 matrices on the same mesh: a block of `eps_r` 4 and 1e-14 S/m inside
2 and 1e-11 S/m, between two plates. scikit-fem classifies the materials by its own cell centroids and solves for nodal
potentials; the long run is integrated by SciPy's Radau. The thresholds were fixed before measuring. The conductivities
differ by 1e3 only: at the ratio of copper to an insulator nodal potentials lose the answer
([electroquasistatics](packages/galerkin/electroquasistatic.md#validation)).

| Check | Comparison | Gate | Result, 2D; 3D |
|---|---|---|---|
| C9 | potential at one frequency, 1 V applied | 1e-9 V | passed (1.2e-15; 3.5e-15) |
| C9 | admittance, relative | 1e-9 | passed (3.7e-15; 9.8e-15) |
| C9 | potential after one backward-Euler step | 1e-10 V | passed (2.4e-15; 1.9e-15) |
| C9 | potential after two relaxation times, 320 steps | 1e-5 V | passed (4.0e-8; 2.9e-8) |

### 3D magnetostatics

`tests/galerkin/test_crosscheck_skfem_magnetostatics3d.py` compares
`galerkin.magnetostatics3d.solve_magnetostatics_3d` with scikit-fem `ElementTetN0` on the same
mesh: the T1 toroid source (`T = psi / (2 pi r) phi_hat`) in a Kuhn box at n = 8 with flux walls on
every face. scikit-fem uses its own element, quadrature and a different gauge, `eps M` on every free
edge (eps = 1e-10 nu / (1.4 m)^2) instead of the tree–cotree split, and the source form
`(T_h, curl v)` instead of `(curl T_h, v)`; the edge interpolant of T is computed along scikit-fem's
own edges. The 1e-6 gate was fixed before measuring. This is a code-to-code check; the analytical
evidence is in `test_magnetostatics3d.py` ([3D magnetostatics](packages/galerkin/magnetostatics_3d.md#validation)).

| Case | Comparison | Gate | Result |
|---|---|---|---|
| T1 toroid, n = 8 | inductance (linkage, energy); B per tetrahedron | 1e-6 | passed (≤ 4.6e-12) |

### 3D eddy currents

`tests/galerkin/test_crosscheck_skfem_eddy_current3d.py` compares
`galerkin.eddy_current3d.solve_eddy_current_3d` with scikit-fem `ElementTetN0` on the same mesh: case E2,
a round wire (a = 10 mm, 5.8e7 S/m) at a/delta = 3 in a perfectly conducting return of radius 3a,
driven at 1 V between terminals on the end walls. scikit-fem computes its own DC potential
(`ElementTetP1` in the wire, terminals found by coordinate), assembles the same A*–V system with its
own quadrature and fixes the gauge with `eps M` on the air edges (eps = 1e-10 nu / b^2) instead of the
air tree. The 1e-6 gate was fixed before measuring. This is a code-to-code check; the analytical
evidence is in `test_eddy_current3d.py` ([3D eddy currents](packages/galerkin/eddy_current_3d.md#validation)).

| Case | Comparison | Gate | Result |
|---|---|---|---|
| E2 wire, a/delta = 3, s = 1 | resistance, reactance, loss | 1e-6 | passed (≤ 1.5e-11) |

### 3D solid mechanics with loads

`tests/simcase/test_crosscheck_skfem_mechanics_elasticity3d.py` compares `mechanics.elasticity3d`,
run through `simcase.run`, with scikit-fem `ElementVector(ElementTetP1)` on the same mesh: the 3D view
card "Via in a layer stack" at 40 µm, `z0` fixed. Its thresholds were fixed before measuring.
scikit-fem assembles its own stiffness and loads. Each tetrahedron's E and ν come from its centroid
against the card's layers and via box. The loaded facets and the held nodes are found by
coordinate, and the pressure is written by hand as −p n. These are code-to-code checks of the kind
layer, not convergence evidence. The analytical checks and the convergence ladder are in
`test_mechanics_elasticity3d.py`.

| Case | Comparison | Gate | Result |
|---|---|---|---|
| traction | (1, 0.3, −0.2) MPa on x1: nodal u, the stress of every tetrahedron, the nodal reaction and the z0 reaction | 1e-9 | passed (≤ 5.8e-15) |
| pressure | 2 MPa gauge pressure on x1: the same quantities | 1e-9 | passed (≤ 7.1e-15) |
| body force | (0, 0, −1e9) N/m³: the same quantities | 1e-9 | passed (≤ 4.5e-15) |

### 3D structural modes

`tests/simcase/test_crosscheck_skfem_mechanics_modes3d.py` compares `mechanics.modes3d`, run through
`simcase.run`, with scikit-fem `ElementVector(ElementTetP1)` and its own consistent mass on the same
mesh: the 3D view card "Via in a layer stack" at 40 µm, `z0` fixed, six modes. Its thresholds were
fixed before measuring. Each tetrahedron's E, ν and ρ come from its centroid against the card's layers
and via box, and the held nodes are found by coordinate. Shapes are compared per cluster of equal
frequencies (relative gap below 1e-6), since a shape's sign and its basis inside a repeated frequency
are arbitrary. These are code-to-code checks; the convergence evidence is in `test_mechanics_modes3d.py`.

| Check | Comparison | Gate | Result |
|---|---|---|---|
| frequencies | the six lowest, against scipy's dense `eigh` of scikit-fem's matrices | 1e-9 | passed (5.8e-14) |
| orthonormality | our shapes under scikit-fem's mass matrix: max \|ΦᵀMΦ − I\| | 1e-10 | passed (1.3e-15) |
| subspaces | per cluster, 1 − the smallest singular value of Φ_refᵀ M Φ | 1e-8 | passed (5.6e-16) |
| equilibrium | per mode, \|Kφ − λMφ\| / \|λMφ\| with scikit-fem's K and M | 1e-8 | passed (6.2e-12) |

### Cavity modes on a meshed 3D component

`tests/simcase/test_crosscheck_skfem_cavity3d_mesh_route.py` compares `em.cavity3d` on a `3d` component
meshed by `mesh.element_size`, run through `simcase.run`, with scikit-fem's lowest-order Nédélec element
(`ElementTetN0`) on the same mesh: the unit cube at 0.24 m, (a) empty with every wall PEC and (b) with an
ε_r = 4 slab over its lower half. scikit-fem assembles its own curl-curl stiffness and ε-weighted mass, with
ε from each tetrahedron's centroid and the PEC edges from its own boundary facets. It solves the pencil
densely, drops the gradient null space (whose size must equal the interior node count) and keeps the
modes nearest the document's target. These are code-to-code checks; the analytic convergence of this route
is gated on main (`test_cavity3d_mesh_route_main.py`).

| Case | Comparison | Gate | Result |
|---|---|---|---|
| (a) empty PEC cube | the five k² nearest the target | 1e-9 | passed (5.5e-14) |
| (b) slab-loaded cube | the six k² nearest the target | 1e-9 | passed (9.8e-14) |

### Acoustic pressure and modes of a 3D fluid

`tests/simcase/test_crosscheck_skfem_acoustics3d_documents.py` compares `acoustics.pressure3d` and `acoustics.modes3d`,
run through `simcase.run`, with scikit-fem `ElementTetP1` assembling its own stiffness ∫(1/ρ)∇p·∇q, mass
∫pq/(ρc²), impedance face mass and velocity load on the same 50 mm meshes (air, c = 343 m/s, ρ = 1.2 kg/m³).
Its thresholds were fixed before measuring. The duct example (velocity 1 mm/s at z0, Z = ρc at z1, 200 and
343 Hz) is solved with scikit-fem's matrices; the rigid 0.5 × 0.4 × 0.3 m box's seven lowest eigenpairs come
from a dense `eigh`. These are code-to-code checks; the analytic convergence is in
`test_acoustics3d_documents.py` ([3D acoustics](packages/simcase/acoustics3d.md#validation)).

| Check | Comparison | Gate | Result |
|---|---|---|---|
| duct pressure | max \|p_ref − p\| / max \|p\| over both frequencies | 1e-9 | passed (1.0e-14) |
| box frequencies | the six nonzero of the seven lowest, relative | 1e-9 | passed (7.7e-15) |
| box shapes | per mode, 1 − the mass-weighted cosine with scikit-fem's mode | 1e-8 | passed (3.1e-15) |

## Element definitions

[symfem](https://github.com/mscroggs/symfem) builds finite elements from their
definitions and integrates in exact rational arithmetic (sympy); DefElement uses
it to verify other libraries. `test_crosscheck_symfem_elements.py` compares
galerkin's element definitions and element matrices with it on two small meshes
with rational coordinates and scrambled node ids: six triangles (obtuse, thin
and clockwise ones included) and four tetrahedra around one interior edge.
The engine never imports symfem (`test_independence.py`).

Conventions are fixed first, exactly and independently of both codes. Each
cell's vertices are passed to symfem in ascending global node id, and the
circulation of every symfem Nedelec function along every edge of the cell,
directed from the lower to the higher node id, is integrated here with sympy.
It equals the identity matrix, so symfem's degrees of freedom are galerkin's
(unit-tangent circulation, low node id to high node id) with no sign or scale
conversion. The P1 functions equal the Kronecker delta at the vertices. Both
checks are exact (gate 0). The test also asserts that galerkin's global edges
run from the lower to the higher node id and that both local orientations occur.

The global matrices are then compared entry by entry (relative gate `1e-12`;
float64 against exact rationals gives about `1e-16`). A sign flip in the
orientation rule, a wrong mass scale or a `1e-7` change in one P1 mass entry
each fail it.

| Case | Observable (galerkin API) | Difference | Gate |
|---|---|---|---|
| `elements-p1-nedelec-triangles` | edge circulations minus identity; P1 vertex values minus delta | 0; 0 | exact |
| | P1 gradients (`postprocess.element_gradient`); stiffness; mass | 1.1e-16; 9.8e-17; 1.0e-16 | 1e-12 |
| | Nedelec values at centroids (`edge.eval_edge_field`); curl-curl; mass; edge x P1 gradient coupling | 1.7e-16; 3.6e-16; 1.1e-16; 1.6e-16 | 1e-12 |
| `elements-p1-nedelec-tetrahedra` | edge circulations minus identity; P1 vertex values minus delta | 0; 0 | exact |
| | P1 gradients (`assembly3d.tet_gradients`); stiffness; mass | 2.0e-16; 1.6e-16; 7.8e-17 | 1e-12 |
| | Nedelec values at centroids (`edge3d.eval_edge_field_3d`); curl-curl; mass; edge x P1 gradient coupling | 2.3e-16; 1.0e-16; 1.2e-16; 1.5e-16 | 1e-12 |
| `elements-p1-load-boundary-mass-triangles` | off-edge vertex function integrated along the edge | 0 | exact |
| | P1 load (`assembly.assemble_load`), source constant per triangle; affine source against its cell means; total of the affine load | 1.6e-16; 2.8e-16; 1.3e-16 | 1e-12 |
| | P1 load, affine source, against its exact load (one-point rule error) | 2.1e-1 | reported |
| | P1 boundary mass (`assembly.assemble_boundary_mass`), per-edge coefficients | 2.0e-16 | 1e-12 |

The load and boundary-mass case uses the triangle mesh. galerkin's load uses
a one-point centroid rule, which is exact for a source that is constant on each
triangle, so that load is gated like the matrices. For an affine source the
rule is not exact: the load is gated against the exact load of the source's
cell means (equal to its centroid values), and its total against the exact
integral of the source; the difference from the exact load of the affine
source itself is the rule's quadrature error and is reported, not gated. The
boundary mass is taken on every boundary edge and one interior edge, with a
different coefficient on each edge and every other edge passed high to low;
the reference integrates the traces of the triangle's own symfem P1 functions
along the edge. A `1e-6` relative change of the load's `1/3` weight, sampling
the source at the first vertex instead of the centroid, or a `1e-9` change of
the boundary mass off-diagonal each fail it.

Values from a local Linux run with symfem 2025.12.0 and sympy 1.14.0. The
symbolic integration takes about 20 s on one core.

### Coefficients

`test_crosscheck_symfem_coefficients.py` uses the same meshes and conventions
and checks how the assembly applies coefficients. Each cell gets its own exact
coefficient: a scalar, a non-symmetric tensor (which fixes the side of the
tensor each function sits on, `grad phi_i . (C grad phi_j)` and
`W_e . (C W_f)`), a complex scalar or a complex tensor. symfem integrates the
basis components exactly once per cell, and the reference contracts them with
the exact coefficients. Every coefficient form a public function accepts is
compared twice, through the public function and through `galerkin.core.kernels`
with `core.forms.matrix`, so the check does not depend on which of the two
builds the other. Gate `1e-12` as above; the coefficients are rounded to
float64 once. Transposing the tensor in the edge x gradient coupling, or
dropping the imaginary part of a mass coefficient, each fails it.

| Case | Matrix | Coefficient forms | Largest difference | Gate |
|---|---|---|---|---|
| `elements-coefficients-triangles` | P1 stiffness | cells, tensor, complex cells, complex tensor | 1.8e-16 | 1e-12 |
| | P1 mass; Nedelec curl-curl | cells, complex cells | 1.7e-17; 5.3e-16 | 1e-12 |
| | Nedelec mass; edge x P1 gradient coupling | cells, tensor, complex cells, complex tensor | 2.1e-16; 2.1e-16 | 1e-12 |
| `elements-coefficients-tetrahedra` | P1 stiffness | cells, tensor | 3.0e-16 | 1e-12 |
| | P1 mass; Nedelec curl-curl; Nedelec mass; edge x P1 gradient coupling | cells | 6.8e-17; 1.8e-16; 1.1e-16; 2.7e-16 | 1e-12 |

The public and core routes gave the same differences. The 3D functions take
real scalar coefficients only (the P1 stiffness also takes tensors), so complex
3D coefficients are not compared. Same local run; about 20 s.

## Adding a case

1. Solve the same problem with the public galerkin API and the reference tool.
2. Match everything you can and list it in `matched`; list every remaining
   difference in `not_matched`.
3. If an integrand is not a polynomial on the element (an axisymmetric hoop term with 1/r, a curved-element
   map, a field-dependent coefficient), the two sides solve the same discrete problem only with the same
   quadrature. Register the rule for each such term before any value is seen, and list it in `matched`. Before
   floors and values, compare the quadrature point arrays of both sides (r or x, z or y, and weight per point,
   after putting each element's vertices in a canonical order; no solution values) and record the largest
   difference. If the point arrays differ, the comparison is different-discretization and is reported, not
   gated.
4. Gate only same-discretization observables, with `SAME = 1e-9`; report the
   others with `gate=None`.
5. Add the tool to `galerkin[crosscheck]`, the CI pins, the license inventory and
   [third-party software](third-party.md) if it is new.
6. Update this table in English and Korean.

## Stored comparisons

Comparisons without a live tool use the [stored reference values](stored-reference-values.md) contract.
scikit-fem and symfem currently run live; NGSolve and modesolver use stored results. Add each new stored tool and its record together.

| Case | OpenPhysics | modesolver 3.0.2 | Observable at 1.55 um | Difference | Gate |
|---|---|---|---|---|---|
| `soi_strip_modes` | `simcase` vector `em.modes2d`, edge and nodal finite elements, `soi_strip` mesh with every length halved | Vector finite differences, uniform grids h = 0.01, 0.005, 0.0025 um, Richardson-extrapolated | TE0 n_eff; TE0 n_g; TM0 n_eff | 3.6e-4; 7.8e-4; 1.3e-4 | reported |

The record is `tests/simcase/reference_values/modesolver/soi_strip_modes.json`.
The two tools share the geometry, PEC window, wavelengths and physmat material
indices; they differ in discretization, interface treatment and eigensolver.
TE0 n_eff converges from opposite sides: the finite differences fall to 2.44856
on the finest grid and the finite elements rise to 2.44634, while the two
extrapolations, 2.44670 and 2.44755, lie between them. On the example mesh
itself the TE0 difference is 2.6e-3. modesolver has no PyPI release, and its
finest grid takes about 5 minutes and 7.8 GB per solve, so it is not run in CI.

Absorbing scalar and vector waveguides are also compared against scikit-fem
12.0.2 complex assembly and dense QZ. The complex index and its imaginary part
separately retain the 1e-9 relative gate. Analytical acceptance, mesh/window
convergence and units are in [absorbing modes](packages/simcase/lossy_modes.md).
