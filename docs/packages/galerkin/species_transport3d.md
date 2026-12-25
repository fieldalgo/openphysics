# 3D transport of diluted species with reactions

**English** | [한국어](../../locales/ko/pages/packages/galerkin/species_transport3d.md)

`galerkin.species_transport3d` solves the transport of N diluted species with mass-action reactions on 3D
tetrahedral meshes (`galerkin.mesh3d.Mesh3D`). It is the 3D twin of the
[2D engine](species_transport.md): the same equations, records, kinetics, Newton solve, TR-BDF2 stepping, SUPG and
balance tables, the dimension-free parts being one shared code (`galerkin._species_core`). Inputs are SI, and balances
are totals (mol/s).

```python
from galerkin import species_transport as st          # the records: DilutedSpecies, MassActionReaction, ...
from galerkin import species_transport3d as st3
```

## Formulation

The equations, rate laws, boundary conditions and their signs are those of the
[2D page](species_transport.md#formulation): each species `c_i` (mol/m³) obeys
`∂c_i/∂t + u·∇c_i − ∇·(D_i ∇c_i) = R_i(c, T) + s_i` in the advective form, with mass-action rates. What is 3D:

- **Elements:** every unknown is P1 on the tetrahedra. Volume integrals (mass, advection, reaction, source and the
  SUPG terms, the divergence term) use the symmetric 4-point rule of degree 2 (barycentric (a, b, b, b),
  a = 0.5854101966249685, b = 0.1381966011250105, weights V/4), so the mass matrix is the consistent one. Face
  integrals (fluxes, mass transfer, surface reactions, the advective inflow of the balance) use Dunavant's 6-point
  rule of degree 4. The rule with points at the P2 nodes is exact for quadratics too, but its vertex weights are
  −V/20, so it is not used.
- **Diffusivity:** a scalar, a symmetric positive-definite 3 × 3 tensor, or `{region name: scalar or tensor}` over
  the mesh's regions.
- **Boundaries:** by face tag of `mesh.tagged_faces`. Every exterior face must carry a tag and every tagged face
  must be exterior, or the mesh is refused by name: the advective balance and the inflow warning read the boundary
  by tag, so an untagged face would drop out of them (review). `prescribed_concentration` holds the nodes of the tag's faces;
  a node on two prescribed tags takes the value of the tag given last. Two tags on the same faces may not both give
  one species a condition, nor both carry surface reactions; advective inflows count each face once (a tag table
  built without `Mesh3D.check` may overlap).
- **Velocity** (`advection_velocity`, m/s): a constant 3-vector, a callback `(x, y, z)` or `(x, y, z, t)` returning
  `(..., 3)`, a nodal `(N, 3)` array (its P1 interpolant), or a `Stokes3DResult` or `NavierStokes3DResult` on the same
  mesh (its P2 field at the volume points, its P2 trace on faces). A result on another mesh, a 2D flow result, a
  2-vector and a 2-argument callback are refused by name.
- **SUPG** (`stabilization="supg"`): the 2D τ with the 3D streamline length
  `h_K = 2|u_K| / Σ_a |u_K·∇λ_a|` (Tezduyar and Osawa 2000, Eq. (54)), from the centroid velocity, held per step in a
  transient run, with the consistent SUPG mass matrix (Burman 2010). τ does not depend on the step.
- **Heat of reaction:** as in 2D, `reaction_heat_source_density` (W/m³) at the nodes, one way.

### Solution

- **Newton and TR-BDF2** are the 2D engine's code: species scales, Armijo line search, the stopping test at 1e-10 of
  each species' scale (`NEWTON_TOLERANCE`, read when a solve starts), fixed or error-controlled steps.
- **Linear solves** (`linear_solver`):
  - `"direct"`: SuperLU with the 2D ordering (minimum degree on A + Aᵀ);
  - `"gmres"`: SciPy's GMRES, restart 50, preconditioned by SciPy's `spilu` (drop tolerance 1e-5, fill factor 15), to
    1e-12 of the right-hand side's norm in at most 2000 iterations; otherwise the solve raises
    `SpeciesTransportConvergenceError` naming the step;
  - `"auto"` (the default): direct up to `MAX_DIRECT_UNKNOWNS` = 50,000 unknowns (nodes × species), GMRES above.
  Each result says which path it took (`linear_solver`). A factorization that fails (a matrix singular to working
  precision) or a right-hand side that is not finite raises `SpeciesTransportConvergenceError` naming the step and
  the cause, in Newton and in the step's error estimate alike; an adaptive run then halves the step.
- **Balances** (`balance`): the 2D terms (diffusive and advective inflow per tag, divergence term, assembled
  advection, production, source, accumulation, closure, integration-by-parts defect), in mol/s (steady) or mol per
  step and summed over a run, per species and, with element compositions, per element.
- **Refusals and warnings:** the steady-level rule, the closure check after a steady solve (`STEADY_CLOSURE_LIMIT`;
  the scale's floor is D c l, l the cube root of the volume), the NaN rule, `CellPecletWarning`,
  `InflowWithoutInletValueWarning` and `MissingInitialConcentrationWarning` are the 2D engine's.
- **The 2D engine's refinements** (since 2026-12-25; before, the 3D engine ran without them and could be wrong without
  a word, as R1 to R3 under Validation show):
  - a steady species fed by a source or by the reactions starts at its well-mixed level, and a clearly negative
    steady root is solved again from the batch composition;
  - a solved concentration below `NEGATIVE_CONCENTRATION_TOLERANCE` (1e-3) of its species' largest |c| warns
    (`NegativeConcentrationWarning`), naming the point, the cell Péclet number and the likely cause;
  - an adaptive step is at most `MAX_STEP_SHARE` (1/8) of its output interval, or `time_step_limit`; no step crosses
    a time of `breakpoint_times`;
  - the time data (source and flux callbacks, a velocity callback) are sampled within every candidate step, at the
    volume rule's points and the face rule's points; a step that does not resolve them is halved, down to the step
    floor, where `LoadResolutionWarning` tells it;
  - the run's balance counts what the prescribed nodes take up at the first time (`first_instant_inflow`, each
    node's share being a quarter of the volume of each of its tetrahedra).

## API

```
solve_species_transport_3d(mesh, *, species, reactions=(), advection_velocity=None, temperature=None,
    prescribed_concentration=None, inward_species_flux=None, mass_transfer=None, surface_reactions=None,
    species_source_density=None, initial_concentration=None, time=None, time_stepping="adaptive",
    relative_tolerance=None, concentration_tolerance=None, stabilization="none", linear_solver="auto",
    time_step_limit=None, breakpoint_times=None)
```

- The records are `galerkin.species_transport`'s (`DilutedSpecies`, `MassActionReaction`, `ArrheniusRateConstant`,
  `MassTransfer`). Boundary inputs are `{face tag: {species: value}}`; `surface_reactions` is
  `{face tag: [MassActionReaction]}`; callbacks of fluxes and sources take `(points, time)` with points `(..., 3)`.
- `time=None` gives a `SpeciesTransport3DResult` (the fields of the 2D `SpeciesTransportResult` and
  `linear_solver`); a `time` sequence gives a `TransientSpeciesTransport3DResult` (`time`, `states`, `step_sizes`,
  `accepted_steps`, `rejected_steps`, `probe_cut_steps`, `time_step_limit`, `balance` over the run with
  `first_instant_inflow`). `time_step_limit` (s) and `breakpoint_times` (s) are those of the 2D engine.
- `MAX_DIRECT_UNKNOWNS` is read when a solve starts, as is `MAX_ESTIMATED_MEMORY` (8 GB; see Limits).
- `InflowFluxPecletWarning` names an inflow face without an inlet value whose tetrahedra have a cell Péclet number
  above `INFLOW_FLUX_PECLET_LIMIT` (1); the reason and the measurements are under Validation (S3c).

## Validation

The criteria S0–S9 and the injections I1–I5 were registered before the 3D code, with one amendment before any 3D
code or run (corrections to S2a's reference, meshes for every finest level, S2's inlet, a new S4c, Newton at 1e-12
for the closure gates, I4, a transient spatial order S3c, adaptive stepping S3d, `MAX_DIRECT_UNKNOWNS` = 50,000 and
the quadrature). Each gate was judged once on its registered case. The tests are
`tests/galerkin/test_species_transport3d_*.py`, with the cases in `tests/galerkin/species_transport3d_cases.py`. The
long cases (S2a and S2b on every level, S7c) are judged by hand with `studies/species_transport3d_long_cases.py`,
outside required CI; the tests keep S2a at n = 8 as a regression check (miss ≤ 3.0%, set from the reviewer's
measurement of 2.5%; not the judgment). S3b, S3c, S3d, S4 on the S3a, S3b and S3c runs, S4's surface-reaction case,
S4c at n = 8 and S7b are marked slow, to keep the default run within its budget; their gates are unchanged.
Criteria that are not met are reported by the tests, not asserted.

Measured on 2026-12-23, Linux x86-64, CPython 3.13, one thread, `OPENBLAS_CORETYPE=Haswell`. Orders are log2 of
the error ratio between levels that halve h.

| Id | Case | Gate | Measured |
|---|---|---|---|
| S0 | The 2D engine after the shared-core move | every species test passes; the results bitwise unchanged | the species suites, the scikit-fem cross-check and the simcase kind pass; a digest of 9 steady, Stokes-carried, transient and residual cases equals the base commit's bitwise: met |
| S1 | V1 Danckwerts reactor on a box 0.1 × 0.005 × 0.005 m, (32, 2, 2) to (128, 8, 8), Pe 1 and 10, Da 1 | exit ratio ≤ 1e-3 at (128, 8, 8); L2 order in [1.85, 2.15]; \|3D − 2D\| exit ratio ≤ the larger of their errors | exit 1.3e-6 (Pe 1), 9.9e-7 (Pe 10); orders 1.98, 1.99 and 1.93, 1.97; \|3D − 2D\| 1.6e-6, 1.3e-7, 9.8e-9 against 2.2e-5, 5.3e-6, 1.3e-6 (Pe 1) and 1.3e-5, 1.2e-6, 9.1e-8 against 2.7e-5, 4.7e-6, 9.9e-7 (Pe 10): met |
| S2a | Graetz, square duct, nodal Poiseuille series, Pe_h = 200, n = 8, 16, 24 (study) | decay rate within 1.0% of 11.910 at n = 24; the error falls | misses 2.525%, 0.714%, 0.381% (rates 12.2107, 11.9951, 11.9553); series against Chebyshev ≤ 1.5e-12: met |
| S2b | Graetz, round tube (quarter, symmetry planes), nr = 4, 8, 12 (study) | within 1.0% of 2λ0² = 14.627 at nr = 12; the error falls | misses 1.627%, 0.401%, 0.169%; λ0 = 2.7043644 (Kummer root, Brown 2.7044); polygonal-wall area defect 0.641%, 0.161%, 0.071%: met |
| S3a | Manufactured steady, A + B ⇌ C, D_A the full tensor D0, D_B by region, cell Péclet 2 on n = 4, n = 2 to 16 | for each species and stabilization: L2 order in [1.85, 2.15], H1 in [0.9, 1.1] on (4, 8) and (8, 16) | (8, 16): L2 2.052, 1.949, 2.067 (none) and 2.011, 1.929, 2.053 (SUPG), H1 0.968 to 0.993: met; (4, 8): see the next two rows |
| S3a | (4, 8), without SUPG | L2 order in [1.85, 2.15] | A 2.155, B 1.790, C 2.271: **registered, not met** (H1 0.98, 0.94, 1.03: met) |
| S3a | (4, 8), with SUPG | L2 in [1.85, 2.15], H1 in [0.9, 1.1] | B: L2 1.814, H1 0.895: **registered, not met** (A and C met) |
| S3b | Manufactured transient, n = 6, fixed steps T/4 to T/32 against T/512; (i) constant velocity, (ii) SUPG and u = U(1 + 0.5 sin(πt/T))(1, 0.5x, 0) | time order ≥ 1.85 on 3 pairs | (i) 2.07, 2.03, 2.02; (ii) 2.07, 2.04, 2.02: met |
| S3c | Transient spatial order with SUPG, one species, the S3b(ii) velocity, n = 4, 8, 16, Δt = T/(2n) | L2 order ≥ 1.85 on both pairs | errors 1.592, 0.552, 0.435, orders 1.53 and 0.34: **registered, not met** |
| S3d | Robertson kinetics on box_mesh(1, 1, 1, 2, 2, 2), adaptive | V5's bounds against Radau and against the 2D V5 run | against Radau 6.9e-5, 6.9e-5, 2.0e-5; against 2D ≤ 1.3e-14; spread 2.5e-14; 653 accepted and 2 rejected steps (2D: the same); element X closure 1.1e-13: met |
| S4 | Closures, Newton at 1e-12: every S1–S3 run and a surface-reaction case | steady ≤ 1e-10 of the largest term; transient run ≤ 1e-9 | S1 ≤ 2.5e-12, S3a ≤ 1.2e-13, surface case 1.3e-15 (steady) and 4.8e-14 (transient), S2 ≤ 2.0e-12, S3b ≤ 4.9e-12, S3c ≤ 6.3e-16: met |
| S4c | Integration by parts, u = (1 + y², z², x²) from `solve_stokes_3d`, n = 4 and 8 (flow changed before the run, below) | defect and divergence term ≤ 1e-12 of the largest term | P2 values equal u to 1.2e-14; defect 2.5e-16 and 1.9e-16, divergence term 1.3e-16 and 4.5e-17: met |
| S5 | Closed box, A + B → C with elements, 10 time constants, Newton at 1e-12 | element totals change ≤ 1e-10; element table closes to 1e-10 (of the total) | 3.2e-14; 3.1e-14 (X) and 1.9e-14 (Y): met |
| S6a | Layer-free reactor, Da 10, Pe 400 and 4000, box 1 × 0.1 × 0.1 m, (20, 2, 2) to (80, 8, 8) | with SUPG on every level min ≥ −0.01, max ≤ 1.01; L2 error falls; without SUPG `CellPecletWarning` | cell Péclet 10 (checked as reported): SUPG [3.8e-5, 0.9946], [5.4e-5, 0.9829], [5.7e-5, 0.9781], L2 0.0141, 0.00333, 0.000886: met; cell Péclet 100: L2 0.0149, 0.0034, 0.00074 and min ≥ 1.1e-5: met. Galerkin, reported: [5.4e-5, 0.9657] to [5.7e-5, 0.9762] and [4.3e-5, 0.9838] to [4.6e-5, 0.9967], with the warning |
| S6a | Cell Péclet 100, the maximum | max ≤ 1.01 on every level | SUPG 1.0124 on (20, 2, 2) (1.004 and 0.9994 on the finer levels): **registered, not met** |
| S6b | Outflow layer, c = 1 on x0, 0 on x1, the same meshes | with SUPG the L2 error falls; SUPG's larger excursion below Galerkin's on every level | cell Péclet 10: SUPG over 0.308, 0.279, 0.235, under 0, L2 0.114, 0.0712, 0.0379; Galerkin over 2.285, 1.682, 1.02, under 1.272, 0.500, 0; cell Péclet 100: SUPG over 0.334, 0.327, 0.320, L2 0.128, 0.0898, 0.0617; Galerkin over 4.43, 3.77, 3.21, under 4.17, 3.03, 2.55: met (V8b on the 2D page; no bound on SUPG's excursions) |
| S7a | Unit cube n = 16, S6a's first problem, SUPG: direct against GMRES | equal to 1e-8; Newton ±1; closure as S4; `"auto"` follows the limit | 2.5e-13; 1 and 1; 4.4e-15 and 8.0e-15; both paths as the limit names: met |
| S7b | The same at n = 38 (59,319 unknowns), `"auto"` (slow) | as S7a | 7.8e-12; 1 and 1; 5.6e-16 and 3.2e-15; `"auto"` took GMRES; direct 28.6 s and 1.8 GB, GMRES 7.0 s and 1.0 GB: met |
| S7c | n = 99 (1,000,000 unknowns) by GMRES (study) | peak RSS ≤ 8 GB, time reported | the process was killed by the memory limit at 13.3 GB resident, before a result: **registered, not met** (no time) |
| S8 | Uniform `Stokes3DResult` and `NavierStokes3DResult` (u on x0, the other faces stress free); a flow on another mesh | the same result as the constant velocity to 1e-12; refused | 5.9e-15 (none) and 6.5e-15 (SUPG) for both; divergence term 8e-18 mol/s; refused: met |
| S9 | Refusals and warnings by name | each refused or warned, as in 2D | met |

The 2D engine's refinements in 3D (R1 to R5) were registered on 2026-12-25, after an independent review found the
3D engine wrong without a word, and before their code; each gate was first run on the code before, as its control
(`tests/galerkin/test_species_transport3d_refinements.py`).

| Id | Case | Gate | Before | Measured |
|---|---|---|---|---|
| R1 | Steady A + B → 2B on box_mesh(1, 0.1, 0.1, 40, 1, 1), D 0.1, u = (1, 0, 0), x0 at A 1, B 0.001, k = 10 | non-negative root, no warning; A and B along x within 1e-2 of the 2D 40 × 1 line; exit within 1e-2 of the run in time to 20 s (0.00997, 0.99103) | B down to −0.254, A exit 1.255, no warning | B ≥ 0.001, profile 5e-5 off, exit A 0.00997, B 0.99103: met |
| R1 | The same, k = 20 and 50 | the branch recorded; the profile within 1e-2 where no warning | B down to −0.039 and −0.139, no warning | no warning; profile 1.2e-4 and 1.7e-4 off: met |
| R2 | Closed unit cube 2 × 2 × 2, D 1, outputs 0 and 10 s: a source of 1 from 5 to 5.4 s; on 0.3 s of every second; a flux pulse through x0; the pulse with `breakpoint_times` | 0.4 within 1e-3; 3 within 1e-2; 0.4 within 1e-3; 0.4 within 1e-6 | 0; 0.900; 0; no such argument | 0.39999999913; 2.99999995; 0.39999999999; 0.4 to 4e-16: met |
| R2 | The switching source and flux: the warnings | the same warnings as the 2D engine | none in 3D; 2D: `LoadResolutionWarning` | none in 3D; 2D still warns: **registered, not met** |
| R2 | A 1 × 0.1 × 0.1 channel (20 × 1 × 1), x0 at 1, D 0.01, SUPG, u = 10 m/s on 0.02 s of every second, [0, 5] | the mean within 1e-3 of the 2D engine | 0.632 against 0.902 | 0.90209 against 0.90183, 2.9e-4: met |
| R3 | 0.1 long, 10 cells, x0 at 1, D 0.01, 0.01 s: the run's inflow per unit section | within 1e-3 of 2D (0.012365, of which 0.005 at the first instant) | 0.007353 | 0.012353, first instant 0.005: met |
| R3 | The nodes' shares; a jittered 4 × 4 × 4 mesh | the shares add up to the volume, the first-instant inflow is the held value times the held nodes' shares, to 1e-12 | no shares | met |
| R4 | A decay at 2^30 s and in units of 2^-20 s (post hoc, in a commit of its own) | the run from 0 to 1e-12, the same steps | 8.3e-7 off; `UnboundLocalError` | met |
| R5 | Every gate S1 to S9 again; a run whose steps stay below the share | each at its registered threshold, the moved values reported; the run the same to the bit with the share unbounded | — | all pass; 56 of the 67 tests record the same values as before, 11 move at round-off (closures 1e-17 to 3e-9, e.g. S5's species closures 6.9e-14 → 1.3e-13 with 192 steps for 191; S3a, S3b and S3c's orders and errors unchanged); the bitwise run: met |

S9's transient NaN source is now refused as in 2D, by the time-data probe, naming the source and the time
(`ValueError`), before Newton would. Cost, reported and not asserted (a shared machine, old and new run side by
side): the runs with callback data that the probe samples take longer, S3b's 320 → 449 s and 316 → 482 s, S4 on the
S3b runs 335 → 508 s and 351 → 504 s, S4 on S3c 84 → 118 s; a smooth source callback on an 8 × 8 × 8 box calls the
callback 2080 times instead of 936 in the same 99 steps (12.9 s against 12.8 s); runs without callback data make no
probe calls.

The injections were each run once against their named gate:

| Injection | Gate | Outcome |
|---|---|---|
| I1, the SUPG mass term dropped | S3b (ii) and S3c must fail | S3b (ii): orders 2.07, 2.04, 2.03, the gate passes: **registered, not met** (not detected). S3c fails with and without it (with it: errors 0.656, 0.101, 0.175, orders 2.70, −0.80). Post hoc check P1 detects it (below) |
| I2, the face trace u·n from the three vertices (P1) | S4c must fail | defect 1.8e-3 (n = 4) and 4.6e-4 (n = 8): detected |
| I3, an ILU without fill (`fill_factor` 1) | S7b's GMRES must miss the tolerance in the cap, or take ≥ 5× the time | reached the tolerance in 3.6 s, against 6.9 s with the shipped ILU: **registered, not met** (not detected). No test guards it (below) |
| I4, C's rate in the assembly with the wrong sign | S5 must fail | element totals change by 1.68: detected |
| I5, a shared-core change on the 2D side (the step error norm weighing \|c₁\| only) | S0's digest must change | the two adaptive cases' digests change: detected |

### Deviations and decisions after the results

- **S4c's flow: changed before the run, because `solve_stokes_3d` refuses u prescribed on all six faces of
  `box_mesh` n = 4, 8** (tetrahedra with all four vertices on the fully prescribed boundary, a local loss of inf-sup
  stability, from the Kuhn cubes along the box's edges). The mixed split was fixed before the run: u prescribed on
  x0, y0 and z0, the exact traction μ(∇u + ∇uᵀ)n (p = 0) on x1, y1 and z1, the registered body force. The P2 values
  equal u to 1.2e-14, as the registered flow's would, and the gate is unchanged. The change was approved as an
  amendment to the registration.
- **S5's element closure scale (before the run):** in a closed box every term of the element table is about 0, so
  the closure is taken against the element's total, as S3d's is against its 1 mol.
- **Test helpers (before their gates were read):** S2a's cup-mixing plane areas (a NumPy 2 cross product of 2-vectors)
  and its inlet-flux check (the engine's advective inflow is `∫ c u·n`, and c is 0 on the inlet's wall nodes, so D is
  set from the inlet flux as the engine integrates it, checked against the P1 trace's exact integral).
- **Engine, after the S1, S3 and S6 runs:** the assembly pattern was rebuilt without an int64 copy of every element
  entry, for S7c's memory; the results are bitwise equal (S7b's GMRES solution compared).
- **galerkin's import rule:** `tests/galerkin/test_layers.py` failed from the S0 commit on (the 2D module imported the
  core's underscore names); the core's shared names lost their underscore, with S0's digest unchanged.
- **Time origin and step floor (2026-12-25, after the results; no gate depends on it):** the engine was registered
  counting the time itself, with a step floor of 1e-14·max(|t|, 1 s). A run of 2^-20 s that starts at 2^30 s then
  raised `UnboundLocalError` (its first interval was within 4 ulp of 2^30 s and never stepped), and a 1 s run at
  2^30 s differed by 8.3e-7 from the one at 0, where the 2D engine solved both. The steps now count the time from
  the run's start and the floor is measured by the run's length when it is below 1 s, as in 2D: a run that starts
  late or in other time units has the same steps and values, to 1e-12 (`test_species_transport3d_time_origin.py`).
  A run that starts at 0 and lasts at least 1 s is unchanged.

### Causes of the criteria not met

**R2, the warnings of the switching source and flux.** The 2D engine warns `LoadResolutionWarning` for the source on
0.3 s of every second because one of its steps is cut down to the step floor at a switch (from t = 3.3 s), not
because its result is worse: 3.0000008 in 2D against 2.99999995 in 3D, 0.40000003 and 0.39999999999 for the flux.
The 3D run takes 377 accepted steps against 380 and none of them reaches the floor at a switch. Whether a step lands
on the floor at a switch depends on where the steps fall, so the warning is not a property of the data. Next action:
none for the engine; a registration of a warning that does not depend on where the steps fall would be one for both
engines. Impact: a switching datum resolved by the steps warns in one engine and not in the other; neither result is
wrong.


**S3a, the pair (4, 8).** Every clause holds on (8, 16) (L2 1.93 to 2.07, H1 0.97 to 0.99). On (4, 8) the orders
are pre-asymptotic: the n = 4 level has four cells across B's region interface and C's wave, and the orders move into
the band from (2, 4) to (4, 8) to (8, 16) (B without SUPG 1.11, 1.79, 1.95; C 2.41, 2.27, 2.07). Not tested: a level
n = 32. Next action: none for this registration; the band is met on the finer pair.

**S3c.** The case gives only diffusive fluxes on its inflow faces x0 and y0, and its cell Péclet number is 2.5 to 10.
In the advective form a flux condition at an inflow boundary is not coercive (the 2D page's Limits), and the errors do
not come from the steps: on n = 4 with 64 steps instead of 8 the error is 1.614 (1.592 with 8); without SUPG 41.0; at
U = 1 m/s instead of 100 m/s, 0.013. Post hoc, as a diagnostic and not a gate
(`species_transport3d_long_cases.py s3c-inlet`): the same equation, velocity, levels and steps with a manufactured
solution whose time variation vanishes on x0 and y0, prescribed there, gives errors 0.0160, 0.00359, 0.000876, orders
2.16 and 2.03. Next action: a new registration of S3c with inlet values on the inflow faces.

**The coercive inflow condition, and a warning (after the review).** At a high cell Péclet number the inflow condition
that keeps the problem coercive is a prescribed inlet value (or a Danckwerts mass transfer with k_m = u·n): with it, the
post hoc S3c variant gives orders 2.16 and 2.03. A diffusive flux, or no condition, there is not: the inflow face adds
−½∮|u·n| c² to the energy, against about D c²/h of diffusion per unit area on the face's tetrahedra, a ratio of
2 Pe, so the face term wins above a cell Péclet number of about 1. On S3c's case (fluxes on every face, levels n = 4
and 8, the Péclet number below at n = 4 and n = 8): errors 0.0420 and 0.0106, order 1.98 at 0.5 and 0.25; 0.125 and
0.0317, order 1.98 at 1 and 0.5; 0.381 and 0.109, order 1.81 at 2 and 1; 0.728 and 0.331, order 1.14 at 4 and 2. So
`solve_species_transport_3d` warns with `InflowFluxPecletWarning` (an `InflowWithoutInletValueWarning`) when the
tetrahedra on an inflow face without an inlet value have a cell Péclet number above `INFLOW_FLUX_PECLET_LIMIT` = 1,
naming the face, the species and the number. The test checks 0.5 (no warning) and 2 (a warning) on a 4 × 1 × 1 box.

**S6a at cell Péclet 100.** SUPG overshoots by 1.24% on the coarsest level only (1.004 and 0.9994 on the finer ones;
cell Péclet 50 and 25 there). As the amendment recorded, SUPG's nodal exactness is a 1D property; with two cells
across the box, the Kuhn tetrahedra give a discrete solution that is not uniform across it, as in V8b. Not tested
further. Next action: none for this registration (the amendment fixed in advance how a miss is recorded).

**I1.** S3b measures the time order of a self-converged sequence on one mesh; dropping the SUPG mass changes the
spatial discretization, not the time order, so the orders stay 2.07 to 2.03. S3c, the gate meant to see it, fails
without the injection too (above). On the S3c diagnostic with inlet values the injection is not detected either
(orders 2.19 and 2.05 with it, 2.16 and 2.03 without): there the time derivative is small against the advection.
**Post hoc check P1** (registered after I1's run and before its own, labelled post hoc;
`species_transport3d_long_cases.py i1-posthoc`): the transient spatial order with SUPG on a wave
c = 1 + x²y sin(2πx − ωt), ω = 2πU, carried by u = U(1 + 0.5 sin(πt/T))(1, 0.5x, 0), U = 4 m/s, D = D0/100,
T = 0.25 s, c prescribed on the inflow faces x0 and y0, n = 4, 8, 16 with Δt = T/(2n), cell Péclet number 39.9,
20.2, 10.1 (reported). Rule, fixed before the run: valid when the shipped engine's L2 orders are ≥ 1.85 on both
pairs; I1 detected when an order falls below 1.85 with the SUPG mass dropped. Run once: shipped errors 0.0776,
0.0159, 0.00302, orders 2.29 and 2.40 (valid); with I1 errors 0.101, 0.0705, 0.0405, orders 0.51 and 0.80: I1 is
detected by P1. Next action: run P1 in the study whenever SUPG's time terms change (it takes about a minute and is
not a test).

**I3.** With a drop tolerance of 1e-5 the incomplete factor of this advection-dominated, SUPG-stabilized system is
already sparse, so a fill factor of 1 changes little: GMRES converged in 3.6 s against 6.9 s. **Post hoc check P3**
(registered after I3's run and before its own, labelled post hoc; `species_transport3d_long_cases.py i3-posthoc`):
on S7b's case, I3 is detected when the fill factor 1 takes more than twice the GMRES inner iterations of the
shipped ILU. Run once: 35 inner iterations (8.4 s) shipped, 51 (4.0 s) with fill factor 1: not detected. **No test
guards I3**: the weaker factor costs 1.5 times the iterations and half the time, so neither an iteration bound nor
a time bound separates it from the shipped one without also flagging harmless changes of the preconditioner; the
accuracy gates of S7 (equal to the direct solve to 1e-8) hold for both, since GMRES stops on the true residual.
Not tested: an ILU(0) proper (SciPy has none) or a larger drop tolerance. Next action: none; what I3 would break, the
solution, is guarded by S7's equality to the direct solve.

**S7c.** The engine keeps per-tetrahedron arrays for the whole mesh (the stiffness and mass blocks, the advection
operators of the last times, the rule's points and gradients, the Jacobian's element entries and their positions),
and the Jacobian is assembled from all elements at once. Post hoc, on n = 49 (125,000 unknowns, the same case): the
problem takes 0.74 GB, the first residual and Jacobian raise the peak to 1.51 GB, the incomplete factor holds 23.3
million entries (12.9 times the matrix's), and the run ends at 2.22 GB in 23 s. Eight times the elements at n = 99
put the assembly alone near 12 GB. Not tested: where in the n = 99 run the limit was reached. Next action: assemble in
blocks of elements without the stored per-element operators, then register S7c again.

## Limits

- **Advective form:** at an inflow boundary give the concentration or a Danckwerts mass transfer; a flux condition
  there is not coercive above a cell Péclet number of about 1 (S3c). `InflowWithoutInletValueWarning` names such
  faces, and `InflowFluxPecletWarning` those above `INFLOW_FLUX_PECLET_LIMIT`.
- **SUPG:** overshoots of up to 1.24% remain in a layer-free reactor at cell Péclet 100 on a coarse mesh (S6a), and
  up to 33% at an outflow layer (S6b), as in 2D. Check `minimum_concentration` and the maximum.
- **Prescribed values are constant in time** (functions of the nodes only), as in 2D.
- **Time data can still be missed** where they change between two samples of the probe, as in 2D: a pulse shorter
  than 0.193 of a step, with the default steps of at most an eighth of the output interval about 2.4 % of that
  interval, can add nothing without a word (independent review: a 0.1 s pulse in outputs [0, 10] added 0 for 0.025, a
  1 ms one 0 for 0.001). Give the switching times as `breakpoint_times` (the 1 ms pulse with them: 0.001000), or a
  smaller `time_step_limit`.
- **A steady solve with a reaction like A + B → 2B can stop with "Newton did not reach"** where a positive root
  exists: the restart from the batch composition is tried only when Newton reaches a negative root, not when it
  fails (independent review: six cases on a 40-cell line, in 3D and in 2D alike). A run in time gets there.
- **Direct solves** are limited by the factor's memory: S7b's 59,319 unknowns take 1.8 GB and 29 s, against 1.0 GB
  and 7 s by GMRES. Above `MAX_DIRECT_UNKNOWNS` "auto" takes GMRES.
- **Memory:** the assembly keeps per-tetrahedron arrays of the whole mesh: about 17.8 kB per unknown for one
  species by GMRES (2.22 GB peak at 125,000 unknowns; 3.0 kB per tetrahedron), and 1,000,000 unknowns did not fit
  in 13 GB (S7c). Before assembly the solve estimates its memory (2.1 kB × species + 1.0 kB × species² per
  tetrahedron, fitted to one species at 162,000 and 705,894 tetrahedra and three species at 24,576) and refuses a
  solve above `MAX_ESTIMATED_MEMORY` (8 GB, the registration's bound; read when a solve starts), naming the
  estimate; S7c's case is estimated at 18 GB. GMRES is preconditioned by an incomplete LU only.
- **P1 only;** no P2 concentrations. A face-tag table is needed for every boundary condition.
- The 2D page's other limits apply: diluted species only, no clipping, one-way heat, reactions in every region.
