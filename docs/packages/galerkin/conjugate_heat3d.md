# 3D steady conjugate heat transfer (advection–diffusion)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/conjugate_heat3d.md)

`galerkin.conjugate_heat3d` solves steady heat transport through solid and fluid regions together on one
tetrahedral mesh, in SI units. The fluid carries heat with a given velocity, and every region conducts:

```text
rho_c u . grad T - div(k grad T) = Q
```

The temperature `T` is one continuous field over the whole mesh, so at a fluid–solid interface temperature and
normal heat flux are continuous without any interface data. The coupling is one-way: the velocity is given (for
example a [`galerkin.navier_stokes3d`](navier_stokes3d.md) result) and does not depend on the temperature.

```python
from galerkin.conjugate_heat3d import region_submesh_3d, solve_conjugate_heat_3d
```

## Inputs

| Argument | Meaning |
|---|---|
| `thermal_conductivity` | `k` in W/(m K), `> 0`: a scalar or a region table. |
| `volumetric_heat_capacity` | `rho_c` in J/(m³ K), `>= 0`: a scalar or a region table (`0` in a solid is fine). |
| `prescribed_velocity` | The flow field everywhere, in m/s (not boundary values, as it is in `galerkin.stokes3d`). One of: a `Stokes3DResult` or `NavierStokes3DResult` solved on the mesh or on a sub-mesh of it; an `(N + E, 3)` array at the nodes of `QuadraticMesh3D(mesh)`; a callable of `(n, 3)` points returning `(n, 3)`; a constant 3-vector. |
| `prescribed_temperature` | `{face tag: K}` fixes every temperature dof of the tag's faces (P2 midpoints included); `{dof index: K}` fixes one vertex, or with `element_order=2` a node of `QuadraticMesh3D(mesh)`. With `element_order=2`, naming both ends of an exterior edge by index and not its midpoint is refused. |
| `heat_source_density` | `Q` in W/m³: a scalar, a region table, an array with one value per tetrahedron (such as the Joule heat of an electric solve) or a callable of `(n, 3)` points returning `(n,)`; `None` is 0. |
| `inward_heat_flux` | `{face tag: q}` in W/m², positive into the body. Scalars. A face with a prescribed temperature takes neither a flux nor a convection. |
| `convection` | `{face tag: (h, ambient_temperature)}`, `h >= 0` in W/(m² K). Scalars. |
| `element_order` | `1` (P1, the default) or `2` (P2). At equal unknowns `2` was faster, used less memory and was more accurate in all ten 2D and 3D cases measured; on the same mesh it takes 2 to 3 times as long. `temperature` then has N + E entries, the vertices first and then the edge midpoints, so `temperature.mean()` is no longer the mean over the nodes. |
| `stabilization` | `"supg"` (the default) or `"none"`. |

Exterior faces with no boundary data have zero conductive flux (an insulated wall; at an outlet, the usual outflow
condition). Every connected part of the mesh needs a prescribed temperature or a positive convection coefficient.
The system is solved by sparse LU and refused above 300,000 unknowns.

**The velocity field.** Inside every tetrahedron the velocity is the quadratic (P2) field of its values at the ten
P2 points. A flow result solved on a sub-mesh is matched to the mesh by node coordinates (to `1e-12` of the mesh
extent); its velocity is zero in the other tetrahedra, and a nonzero velocity (above `1e-12` of the largest speed)
at a node shared with them is refused: the fluid–solid interface must be a no-slip wall.

**A velocity that moves the solid.** The velocity acts wherever `rho_c > 0`. When one velocity moves every region
with `rho_c > 0`, and there is more than one, `AdvectedRegionsWarning` (from `galerkin.conjugate_heat`) names them,
as in 2D: a solid among them is carried with the flow. Give a flow result solved on the fluid's sub-mesh
(`region_submesh_3d`), which is zero outside it, or a velocity that is zero in the solid. A region with `rho_c > 0`
at rest, or a flow result on a sub-mesh, gives no warning.

**`region_submesh_3d(mesh, kept_regions, interface_tag="interface")`** returns the `Mesh3D` of the named regions,
for solving the flow on the fluid alone. Face tags keep the faces that are still exterior; the faces between the
kept regions and the rest are tagged `interface_tag`, so the flow can take a no-slip condition there.

**Meshes for the flow.** `solve_stokes_3d` and `solve_navier_stokes_3d` refuse a tetrahedron whose four vertices
all lie on faces with a fully prescribed velocity (a local loss of inf-sup stability). A `box_mesh` duct with an
inlet and no-slip walls has such tetrahedra along its corner edges (114 on a 16 × 4 × 4 duct). The validation below
splits each of them into four at its centroid; the faces are unchanged, so the mesh stays conforming and each new
tetrahedron has a free vertex. The same tetrahedra must be split in the whole (solid and fluid) mesh, so that the
fluid mesh stays a sub-mesh of it.

## Results

`ConjugateHeat3DResult` uses the names of [`galerkin.thermal3d`](thermal3d.md) where they mean the same thing;
heat rates are totals in W, per dof.

- `temperature`; `edges` (P2: the vertex pairs of the midpoints; `None` for P1); `element_order`, `stabilization`.
- `heat_flux` (T, 3): the conductive flux `-k grad T` at each tetrahedron's centroid, W/m².
- `generated_heat_rate`, `residual_heat_rate`, `reaction_heat_rate`, `outward_prescribed_heat_rate`,
  `ambient_convective_heat_rate`, `outward_convective_heat_rate`, as in the 3D heat results.
- `advective_heat_rate`: the rows of the advection and SUPG terms; they sum to `int rho_c u . grad T`, so
  `sum(generated) + sum(reaction) - sum(outward_prescribed) - sum(outward_convective) = sum(advective)`.
- `outward_enthalpy_flow` `{tag: int rho_c T u . n}` over each face tag; `exterior_enthalpy_outflow` over the whole
  exterior.
- `velocity_divergence_heat_rate` (`-int rho_c T div u`) and `interior_jump_heat_rate` (interior faces'
  `int [rho_c u . n] T`): the sum of the advective rates is the exterior outflow plus these two.
- `peclet_number` (T,): the cell Péclet number `rho_c |u_K| h_K / (2 k)` at each centroid.

With a P1 temperature and a Taylor–Hood velocity on the fluid, the divergence term vanishes to rounding (the P1
temperature is in the pressure space): inflow enthalpy, wall heat and sources equal the outflow enthalpy exactly.

## Discretization

Galerkin form `int rho_c (u . grad T) phi + int k grad T . grad phi` plus the boundary terms; with
`stabilization="supg"` each tetrahedron `K` adds `tau_K int_K (u . grad phi_i)(rho_c u . grad T - k lap T - Q)`, with
`u_K` the velocity at the centroid, `h_K = 2 |u_K| / sum_a |u_K . grad lambda_a|`, `Pe_K = rho_c |u_K| h_K / (2 p k)`
(`p` the element order) and `tau_K = h_K / (2 p |u_K|) (coth Pe_K - 1/Pe_K)`; `lap T` is zero for P1 and the
element Laplacian for P2. `tau_K` is zero where `u_K = 0` or `rho_c = 0`, so without flow the result is exactly the
Galerkin one. Volume integrals use the collapsed 5 × 5 × 5 Gauss rule and face integrals the collapsed 6 × 6 rule;
both are exact for these integrands. The system is solved for the rise over one anchor temperature (the mean
prescribed value) by sparse LU, and the normalized free residual must be at most `1e-10`.

## Validation

The criteria V1–V7 were registered on 2026-12-15 before any heat run; the scikit-fem values of V5 were stored before
this engine computed that case. A criterion that was not met is recorded with its numbers and is not asserted by the
tests; no threshold was changed. Tests: `tests/galerkin/test_conjugate_heat3d_manufactured.py`, `_channels.py`,
`_duct_flow.py`, `_balance.py` and `_chip.py`, and `tests/galerkin/test_crosscheck_skfem_conjugate_heat3d.py`
(stored scikit-fem values), with the cases in
`tests/galerkin/conjugate_heat3d_cases.py`.

| Case | Criterion | Measured |
|---|---|---|
| V1 manufactured solution, unit cube, `U = 0, 1, 50`, P1 `n = 4, 8, 16`, P2 `n = 2, 4, 8` | L2 / H1 orders: P1 `>= 1.85 / 0.9` (`U = 50` SUPG `1.5 / 0.85`, none `1.7 / 0.85`), P2 `>= 2.8 / 1.8` (`U = 50` SUPG `2.5 / 1.7`, none `2.7 / 1.7`) | met in every case (P1 1.92–2.03 / 0.97–1.00, P2 2.92–3.02 / 1.86–1.87); `U = 0` SUPG equals none bitwise |
| V2a uniform-flux plates (exact quartic, Nu = 140/17), box cells `(4n, n, 1)`, `n = 4, 8, 16` | nodal order P1 none `>= 1.85`, P2 `>= 2.8`; Nu within `2e-3` (P1) / `2e-5` (P2) | **not met**: orders P1 1.10, P2 2.33 (none), 2.52 (SUPG); Nu `3.1e-3` (P1), `1.5e-4` (P2) |
| V2b the same with 0.5 mm solid walls (k 200) | as V2a, interface error at the same orders | P2 interface orders 3.37 / 3.57 and Nu `5.6e-7` / `2.1e-7`: met; **not met**: nodal orders P1 0.97, P2 2.69 (none), 2.79 (SUPG); P1 interface 1.72 |
| V2c Graetz developing region, Pe_Dh 1000, no stabilization; reference series by Chebyshev collocation (N = 64 and 128 agree to `6e-14`; limit 7.54070) | mean Nu at `x* = 0.01, 0.02, 0.05` within 1% on the finest mesh, error shrinking | P1 `0.53%, 0.41%, 0.35%`, P2 `0.19%, 0.11%, 0.05%`: met |
| V2d square duct, uniform wall flux, Pe_Dh 10 | Nu within 1.5% of 3.091 (H2) | P1 `+0.25%`, P2 `-0.20%` (both stabilizations): met |
| V2e the same with 0.25 mm walls, `k_s / k = 1e4` | Nu between 3.091 and 3.608 and within 3% of 3.608 (H1) | **not met: 3.736 (+3.6%)** |
| V2f V2d with the velocity of `solve_navier_stokes_3d` (Re 10) | P2 Nu within 1.5% of 3.091 | `-0.23%`: met (P1 `+1.25%`, reported) |
| V3a every solve | both heat-rate identities to `1e-10` of the per-dof absolute sums | met (largest `1.3e-13`) |
| V3b P1 on a Taylor–Hood velocity (V2f, V6) | divergence term `<= 1e-10` of the throughput; outlet − inlet enthalpy = chip heat + inlet reaction | `<= 1.6e-16`; `<= 3e-13`: met |
| V3c P2 on the V6 velocity | divergence term `<= 1e-3` of the throughput on the finest mesh and shrinking | **not met (mesh refused, below)**; measured `1.65e-3`, `6.0e-4` on levels 0, 1; V6′ below |
| V4 `u = 0`, and `rho_c = 0` under a velocity, against `solve_steady_heat_3d` (P1) and the quadratic steady solver (P2) | temperature and shared rates to `1e-12` | met (`<= 2.2e-14`) |
| V5 scikit-fem 12.0.2, stored values of a blind solve of the same discretization (two regions, cell Pe up to 26) | `max |dT| / span <= 1e-9` for P1/P2 × none/SUPG | `5.0e-15`, `5.0e-15`, `1.4e-14`, `1.7e-14`: met |
| V6 heated chip in a duct, Navier–Stokes flow at Re 20, box cells `(16, 4, 4) × 2^l`, `l = 0, 1, 2` | chip rise and outlet bulk differences shrink by `>= 2` (P1) / `>= 3` (P2); P1 and P2 chip rise within 2% on `l = 2` | **not met (mesh refused)**: the `l = 2` flow has 423,328 unknowns, above the 300,000 limit; chip rise P1 84.8, 125.9 K, P2 136.8, 149.5 K on `l = 0, 1` |
| V6′ (registered after the V6 refusal, on a geometry not run before): chip 1 mm tall, box cells `(8, 2, 2) × 2^l`, `l = 0, 1, 2`; same criteria | as V6, and V3c on `l = 2` | P1 outlet bulk ratio 11.6: met; V3a, V3b: met; **not met**: chip rise ratio P1 0.53 (64.4, 100.7, 168.9 K), P2 1.33 (127.8, 178.5, 216.7 K); P2 bulk ratio 2.70 (23.77, 26.11, 25.24 K); P1 and P2 chip rise on `l = 2` 22% apart; V3c `2.18e-3` (`1.28e-2`, `4.5e-3`, `2.2e-3`) |

V3a–V3b are checked on every solve above; V4 and V5 were also run with OpenBLAS's Haswell and SkylakeX kernels.
V7 (the 3D slab against the 2D solver, auxiliary and not independent) is not a product test.

**Not met: the slab orders and Nusselt numbers (V2a, V2b).** The registered slab meshes keep one 1 mm cell in depth
while x and y refine, so the Kuhn tetrahedra become more and more stretched and lose the order. Post hoc (not part
of the verdict), refining the depth with y (`dz = dy`) gives P1 1.98 and P2 2.85 on V2a. The interface orders of the
P2 conjugate slab and its Nusselt number are met.

**Not met: the conjugate duct (V2e).** The peripheral wall temperature is uniform to `1e-3` K, as H1 assumes, but the
registered 4 mm duct is not thermally developed with walls this conductive: Nu falls along it (5.31, 4.03, 3.74 at
1, 2, 3 mm) and the bulk gradient is 9511 K/m against 10,000 K/m developed. Post hoc, an 8 mm duct gives `+0.38%`
at 5 mm and `+0.05%` at 7 mm. An independent finite-difference solve of the fully developed cross-section gives
`Nu_H1 = 3.6079`, confirming the reference and the Nusselt definition.

**Not met: V6 and V3c (mesh refused), and V6′.** As registered, the refused V6 is recorded and not replaced. V6′ was registered afterwards on a geometry nobody had run (a 1 mm chip, so that its faces lie on cell faces at every level of the coarser cells; the original V6 levels 0 and 1 had already been measured and are the cells of V6′'s levels 1 and 2 for the 0.5 mm chip). On it the outlet bulk temperature agrees with the energy balance (about 24 K for 4 W over `rho_c U_m A` = 0.167 W/K), but the chip temperature rise is still far from converged on cells of 0.25 mm: it depends on the thermal boundary layer in the water, which these meshes do not resolve.

**Decided after the results** (no threshold changed): two errors in the test helpers were fixed before their cases
were recorded — the wall perimeter average counted the corner cells' diagonal edges (V2d first gave `-2.2%`), and
the conjugate duct's axial gradient used the inner perimeter (V2e first gave 5.62); the series duct profile is set to
exactly zero on the walls so that the flow solver accepts the inflow. V2e's solid inlet and outlet carry the
developed conduction `-+k_s C`, as V2b's outlet does. A proposed helper for per-tag boundary heat flux was not added.

**The reference of V2d and V2f is 0.12 % high** (found 2026-12-23; the verdicts stand). A cosine series of the developed problem, written apart
from the engine, gives Nu = 3.08738 where the criteria use 3.091. Against it, at 3 mm, the quadratic errors with 4, 8 and 12 cells across are
`-0.52%`, `-0.083%`, `-0.021%` and the linear ones with 8, 16 and 24 cells `+1.41%`, `+0.37%`, `+0.17%`. The linear values fall through 3.091 on their way
down, so near it they looked better than the quadratic ones.

### Causes of the criteria not met

Each stated cause above was tested on 2026-12-22, and each miss has a next action. E1 on V2b, G1 and H1 were
registered before their runs and are new measurements. E1 on V2a and F1 re-register setups whose results were
known from the post hoc checks above. The verdicts above stay as recorded. Tests:
`tests/galerkin/test_conjugate_heat3d_causes.py` (E1's P1 orders and F1, marked slow). E1's P2 solves at `n = 16`,
G1 and H1 were measured outside the test suite (memory and time below).

| Experiment | Rule or criterion | Result |
|---|---|---|
| E1 V2a on box cells `(4n, n, n)`, `n = 4, 8, 16` (re-registered with the result known) | nodal order P1 none `>= 1.85`, P2 `>= 2.8`; Nu within `2e-3` (P1) / `2e-5` (P2) | orders P1 1.99, P2 2.88 (none), 3.15 (SUPG): met; **registered, not met: Nu `3.2e-3` (P1), `3.4e-5` / `3.2e-5` (P2)** |
| E1 V2b on the same cells | as V2a, and the interface error at the same orders | P1 2.02 (interface 2.46), Nu P2 `3.7e-7`: met; **registered, not met: P2 nodal order 2.66 (none); Nu P1 `3.2e-3`**; P2 SUPG at `n = 16` not evaluated (the LU ran out of a 13 GiB limit; `n = 4, 8` give 2.21, interface 3.59) |
| E1 cause rule | confirmed if every order criterion is met; refuted if an order is below 1.5 (P1) or 2.5 (P2) | not decided: the P1 orders and V2a's P2 orders recover, V2b's P2 nodal order stays 2.66 (2.69 with one cell in depth) |
| F1 V2e with an 8 mm duct, P2 on cells `(32, 8)` (re-registered with the result known) | Nu at 7 mm: (i) between 3.091 and 3.608; (ii) within 3% of 3.608 | 3.6096 (none), 3.6097 (SUPG): (ii) met; **registered, not met: clause (i), `+0.044%` above 3.608**, as written before the run |
| F1 cause rule | confirmed if clause (ii) holds and the bulk gradient over the millimetre before 7 mm is within 1% of 10,000 K/m | 9994 K/m (`-0.056%`): confirmed |
| G1 V6 on `l = 0, 1, 2` with the flow of `solve_navier_stokes_3d(..., solver="gmres")` | chip rise and outlet bulk differences shrink by `>= 2` (P1) / `>= 3` (P2) | chip P1 84.8, 125.9, 145.5 K (2.10), P2 136.8, 149.5, 151.3 K (6.9), bulk P1 11.32, 11.91, 11.96 K (12.9): met; **registered, not met: P2 bulk ratio 0.17** (12.33, 12.28, 12.02 K) |
| G1, the 2% criterion | P1 and P2 chip rise within 2% on `l = 2` | **registered, not met: `3.85%`** |
| G1, V3c | P2 divergence term `<= 1e-3` of the throughput on `l = 2` and shrinking | `1.65e-3`, `6.0e-4`, `1.03e-4`: met |
| H1 V6′ on `l = 1, 2`, uniform and graded toward the chip (same cells; the fluid cell next to each chip face half the uniform size) | cause confirmed if the graded `l = 2` P1–P2 chip-rise gap is at most 11% and the graded P2 change from `l = 1` to `l = 2` is smaller than the uniform one; refuted if the gap is at least 22% | uniform P1 100.7, 169.0 K, P2 178.5, 216.7 K (gap `22.0%`, as recorded); graded P1 131.6, 193.5 K, P2 207.3, 223.5 K (gap `13.4%`; P2 change 16.2 K against 38.2 K): not decided |

**Slab orders (E): cause not established.** Refining the depth with `y` restores the P1 orders of both slabs and
the P2 orders of V2a. V2b's P2 nodal order is 2.66 with refined depth and 2.69 with one cell in depth, so the
stretched cells do not account for it. Not tested: what does account for it. The Nusselt numbers converge at
second order (P1 `5.3e-2`, `1.3e-2`, `3.2e-3` on V2a) but are still above the bound at `n = 16`. Next action: a
setup change (depth refined with `y`) for the P1 orders, met. The P2 order of the conjugate slab and the Nusselt
numbers are a documented limit at these mesh sizes. Finer P2 meshes need an iterative heat solve.

**The conjugate duct (F): cause confirmed.** At 7 mm in the 8 mm duct the bulk gradient is within `0.06%` of
the developed value and Nu is within `0.05%` of 3.608. Clause (i) asks for Nu at or below 3.608, and the
measured value is `0.044%` above it. Whether a conjugate duct's Nu can exceed the H1 value at this wall
conductivity was not tested. Next action: a setup change (8 mm duct) for clause (ii), met. Clause (i)'s upper
bound is a separate question, recorded here.

**The refused 3D chip (G): the limit was the cause.** With the GMRES flow (423,328 unknowns; 20 minutes and a
peak of 7.7 GiB on one thread), V6 runs on `l = 2`. On `l = 0, 1` the GMRES flow equals the direct one to
`9e-10` of the largest speed, and the heat results equal the recorded ones. The P2 bulk temperature is the P1 bulk
plus the P2 divergence term over `rho_c` times the flow rate, on every level to `1e-6` (`1.00`, `0.37`, `0.063`
K). P1's bulk follows the energy balance, so the P2 bulk's differences mix two contributions of opposite sign,
and its ratio is 0.17. The P1 chip rise converges from below (ratio 2.10), and `3.85%` separates P1 and P2 on
`l = 2`. Next action: a setup change (the GMRES flow), met for the chip ratios and V3c. The P2 bulk ratio and the
2% criterion are recorded with these numbers.

**The V6′ chip rise (H): cause not established.** The thermal boundary layer over the chip is estimated as
`x Pe_x^(-1/3)` with `x` the chip length (2 mm): about 0.39 mm at the mean speed and 0.31 mm at twice it, the flow
squeezed over the 1 mm chip. The uniform `l = 2` cells are 0.25 mm and the graded ones 0.125 mm next to the chip.
Halving those cells cuts the P1–P2 gap from `22%` to `13.4%` and the P2 change from 38.2 K to 16.2 K. Both
point the stated way, but the gap stays above the registered 11%. Ruled out: the gap is not insensitive to the
cells next to the chip. Next action: a documented limit (the chip rise of V6′ is not converged on these meshes).
Finer graded meshes are the next setup to register.

## Limits

- Steady, one-way coupling: no buoyancy (Boussinesq), no time dependence, radiation or `k(T)`; NumPy only, no
  derivatives; straight-sided tetrahedra; direct sparse LU only, refused above 300,000 unknowns.
- **A cell Péclet number `rho_c |u| h / (2 k)` above 1 needs smaller cells or quadratic elements.** The linear default does not
  resolve a thin layer there, with or without SUPG. A 300 K stream over a 400 K plate falls to 273, 276, 280, 293 and
  299.96 K at cell Péclet numbers 50, 25, 12.5, 4 and 2 (one cell in depth). Quadratic elements give 279, 285, 290, 299.9 and
  300.0 K: they reduce the undershoot but do not remove it.
- `ConjugateHeat3DResolutionWarning`, issued once per solve, says so in two cases; the result is not changed. (1) Linear elements, a cell
  Péclet number above 1 and a temperature that changes by at least a tenth of its range inside such a cell: it names the number and
  the cell size to use. (2) A temperature more than 1 % of the range below every prescribed and ambient temperature without a heat sink, or above
  them without a heat source. A flow almost along its isotherms is not reported.
  A field outside its data does not always spoil the wall flux: the Graetz case V2c at cell Péclet number 187 overshoots by 1.5 % of its range
  and is reported, while its Nusselt number is right to 0.5 %. At cell Péclet number 1 a linear element is still 5 to 10 % off in a thin layer. No warning does not mean a converged result.
- Without stabilization the solution oscillates once the cell Péclet number exceeds about 1 near a layer (V5 P1
  without SUPG dips to 115 K against inlet and ambient temperatures of 300 and 290 K).
- SUPG adds streamline diffusion only; P1 SUPG loses accuracy where the solution has curvature at cell Péclet numbers
  above 1.
- Strongly stretched tetrahedra lose the convergence order (V2a, V2b).
- The direct LU's memory limits P2 well below the 300,000-unknown bound. The conjugate slab at 208,593 unknowns
  took 11.8 GiB without stabilization, and with SUPG it ran out of 13 GiB (E1).
- Boundary data are scalars per face tag (no callbacks).
