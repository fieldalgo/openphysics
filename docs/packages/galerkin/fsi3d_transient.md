# 3D transient fluid–structure interaction

**English** | [한국어](../../locales/ko/pages/packages/galerkin/fsi3d_transient.md)

[Documentation home](../../README.md)

> **Not yet for a dense fluid driven hard against a soft solid.** The Turek–Hron FSI3 bar extruded one layer
> (ρ_f = ρ_s = 1000 kg/m³, mean inflow 2 m/s against a fluid at rest, Δt 0.002) fails in its first step, at the
> prediction: the solid's Newton iteration does not converge in 30 updates under the first step's fluid load, so no
> restart rule can help. Such cases cannot be solved with this coupling now. The cases validated below are the
> plug column (added-mass ratio 100, a slow release) and the plate cavity.

`galerkin.fsi3d_transient` couples the transient incompressible flow of
[`galerkin.transient_navier_stokes3d`](transient_navier_stokes3d.md), on a mesh that moves with the solid, with a
dynamic St. Venant–Kirchhoff solid on straight-sided P2 tetrahedra, on one conforming tetrahedral mesh with a fluid
and a solid region, in SI units. It is the 3D counterpart of the transient coupling of [2D FSI](fsi.md), with the
same time integration and coupling, and it reuses the region handling, the interface and the mesh motion of
[steady 3D FSI](fsi3d.md). `solve_st_venant_kirchhoff_dynamic_3d` is the dynamic solid alone. There is no document
type.

```python
import numpy as np
from galerkin.fsi3d import region_submesh_3d
from galerkin.fsi3d_transient import solve_transient_fsi_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

# an elastic block (x from -0.1 to 0 m) clamped at its back pushes a column of fluid (0 to 10 m) in a duct 1 m x 1 m
# with slip walls: 4 cells in the block, 10 in the fluid
box = box_mesh(14.0, 1.0, 1.0, nx=14, ny=1, nz=1)
nodes = np.array(box.nodes)
nodes[:, 0] = np.where(nodes[:, 0] < 4, nodes[:, 0] / 40 - 0.1, nodes[:, 0] - 4)
mesh = Mesh3D(nodes, box.tets, tagged_faces=box.tagged_faces, region_names=["fluid", "solid"],
              regions=(nodes[box.tets, 0].mean(axis=1) < 0).astype(int))
slip = {"y0": (None, 0.0, None), "y1": (None, 0.0, None), "z0": (None, None, 0.0), "z1": (None, None, 0.0)}
solid = QuadraticMesh3D(region_submesh_3d(mesh, "solid")[0])
start = np.zeros((len(solid.nodes), 3))
start[:, 0] = -7.4e-7 * (solid.nodes[:, 0] + 0.1) / 0.1           # the block pressed back by 0.01 Pa, then released
result = solve_transient_fsi_3d(
    mesh, mass_density=1.0, dynamic_viscosity=0.047, prescribed_velocity=slip,          # the outlet x1 has no data
    youngs_modulus=1e3, poisson_ratio=0.3, solid_mass_density=1.0,
    prescribed_displacement={"x0": (0.0, 0.0, 0.0), **slip}, time=0.004 * np.arange(11),
    initial_displacement=start, spectral_radius=0.8, consistent_start=True)
on_face = np.abs(result.solid_mesh.nodes[:, 0]) < 1e-12
face = result.solid_displacement[:, on_face, 0].mean(axis=1)                             # swings at about 5.8 Hz
```

The run warns that the block's tetrahedra are 40 times as long as they are thick. That matters where a solid bends;
this block is only pressed.

## Equations

- Fluid, on the moving fluid domain (arbitrary Lagrangian–Eulerian, non-conservative form): ρ ∂u/∂t|_X +
  ρ ((u − w)·∇)u − ∇·(2μ ε(u)) + ∇p = 0, ∇·u = 0, with w the mesh velocity.
- Solid, total Lagrangian: ρ_s ü − Div P = 0 with P = F S, St. Venant–Kirchhoff S = λ tr(E) I + 2μ_s E and the
  Green–Lagrange strain formed from the displacement gradient H as E = ½(H + Hᵀ + HᵀH).
- Interface: the fluid velocity equals the velocity of the moving interface, the interface moves with the solid,
  and the fluid's traction acts on the solid.

## Discretization and solution

- **Elements.** Taylor–Hood P2/P1 for the fluid on the P2 lift of the moved fluid vertices (straight edges); P2
  displacement for the solid on the straight-sided `QuadraticMesh3D` of its region.
- **Fluid step.** BDF2, with backward Euler in the first step, of the nodal values on the moved mesh; the history is
  kept between steps. Every matrix is assembled on the new configuration. The mesh velocity of a vertex is the same
  scheme's difference of its positions (backward Euler in the first step), written with differences so that a
  vertex that does not move has exactly zero velocity; a midpoint takes the mean of its end vertices. The
  convecting velocity is u − w. Each step is solved by Newton's method with the exact Jacobian to a normalized
  residual of 1e-10 in at most 10 solves, each a sparse LU with two refinement steps; at most 300,000 flow unknowns.
- **Solid step.** Newmark's average acceleration (`spectral_radius=None`) or generalized-α (Chung and Hulbert 1993)
  with ρ∞ = `spectral_radius`: α_m = (2ρ∞ − 1)/(ρ∞ + 1), α_f = ρ∞/(ρ∞ + 1), γ = ½ − α_m + α_f,
  β = ¼(1 − α_m + α_f)². The external force, the fluid's included, is mixed at n+1−α_f. Newton's method with the
  exact tangent, the consistent P2 mass, and the stopping rule of the 2D solid (a largest free residual of 1e-10 of
  the force magnitudes, or of 1e3 ε times the magnitudes at which it rounds). The held displacement components are
  constant in time.
- **Interface force.** The step's discrete momentum residual, with its inertia (the BDF difference of the nodal
  velocities on the new mass matrix) and the convecting velocity u − w, at the fluid's interface P2 nodes. At an
  interface node that also lies on a face with a prescribed velocity the share of that face (the integral of its
  discrete traction in the components it holds) is left out, as in [steady 3D FSI](fsi3d.md); a traction's load is
  left out with the rest of the load.
- **Transfer.** The fluid's interface follows the linear interpolation of the solid's interface vertices (its P2
  mesh is the lift of the moved vertices), and each fluid interface P2 force loads the solid's P2 node at the same
  place (the default, as in 2D and steady 3D). `straight_interface=True` ties every solid interface edge midpoint to
  its chord, u_m = (u_a + u_b)/2 in all three components: the solid is solved in the reduced coordinates x = P q + c
  (the mass, the tangent and the loads reduced by the same P, the fluid's force through Pᵀ). A start displacement
  u₀ off the tie is replaced by the tied state nearest to it in the stiffness norm, Pᵀ(K₀ + sM)(Pq + c − u₀) = 0
  with s = 1e-10 of the largest diagonal ratio of K₀ to M (it only fixes the motions K₀ leaves free): its elastic
  force on the tied components is u₀'s, so a static shape of the untied solid becomes the tied static shape under
  the same load. Replacing each midpoint by its chord's mean instead leaves the solid out of its discrete
  equilibrium; a coupled start from there gained 9 times its energy in the first step (see
  [The energy check](#the-energy-check)). A start already on the tie is kept bit for bit. A start that the tie
  changes by more than 5 % (mass norm) warns (`UserWarning`), giving the change and the largest displacement before
  and after. With the tie the
  solid's interface moves exactly as the fluid's.
- **Mesh motion.** The extension of steady 3D FSI (a P1 Laplace problem per component, element stiffness 1/volume
  by default or uniform), from the reference mesh in every iteration; a component left free on a slip plane is free
  in the extension too.
- **Coupling.** A partitioned Dirichlet–Neumann iteration on the displacement d of the solid's interface vertices,
  as in `solve_transient_fsi_2d`:
  1. the prediction is d + Δt v in the first step and d + Δt (3vⁿ − vⁿ⁻¹)/2 after, from the solid velocity;
  2. d moves the fluid mesh, the fluid step runs with the interface velocity equal to the mesh velocity, its
     interface force loads the solid, and the solid step gives the new interface displacement;
  3. IQN-ILS (columns of this step and of the last `reuse_steps` steps, at most as many as unknowns, QR-filtered at
     1e-3, relaxation 0.1 without columns) or Aitken (from 0.5) updates d;
  4. a step stops when the change of d is at most `relative_tolerance` (1e-6) of its size, or 1e-14 of the fluid's
     extent; after `iteration_limit` (100) updates in one attempt `FsiConvergenceError` is raised.
- **Restarts.** An attempt restarts from the prediction, with no columns and the relaxation 0.1, when the interface
  residual grows more than tenfold between two iterates to above the attempt's first residual (not tested right
  after the fixed-relaxation first update of an attempt without columns), when a fluid or solid trial fails, or when
  the moved fluid mesh inverts a tetrahedron; at most `restarts` (2) times per step. A failure after the last restart, or one at the
  prediction itself, raises `FsiConvergenceError` naming the step, the time and the cause. When nothing restarts the
  result is the same, bit for bit, as with `restarts=0`. See [The restart trigger](#the-restart-trigger) for why
  the growth test is as it is.
- **Start.** `consistent_start=False` starts the solid from the acceleration in equilibrium with its own loads (no
  fluid force at time[0]). `consistent_start=True` solves the coupled accelerations at time[0]: the fluid's
  acceleration on the start mesh, equal to the interpolated interface acceleration on the interface, and its force
  on the solid are iterated by IQN-ILS with the solid's acceleration to `relative_tolerance`; for generalized-α the
  start's fluid force becomes the solid's force of the previous level. It needs the interface at rest at time[0].
  Start it from a static shape of this discretization: from a shape that is not in the solid's discrete
  equilibrium (one written by a formula) the start's acceleration holds stiff modes, its fluid force works on the
  first step's motion with no counterpart in the fluid's first (backward Euler) step, and the energy grows in that
  step (21 % on the plate under still fluid below; the run warns). A run continued from a saved state has a moving
  interface and needs `consistent_start=False`; that costs little: on the plate under still fluid, continuing at
  step 10 of 20 moved the amplitude by 0.35 % of the start amplitude after 10 steps.

## Inputs

| Argument | Meaning |
|---|---|
| `mesh` | a `galerkin.Mesh3D` with exactly the regions `fluid_region` and `solid_region` ("fluid", "solid"), every exterior face tagged |
| `mass_density`, `dynamic_viscosity` | the fluid's constants > 0 |
| `prescribed_velocity` | `{tag: value}` on the fluid's exterior face tags: a 3-vector with `None` for a free component, or a callable `(points, t)`; at least one fluid tag must leave its normal velocity free |
| `traction` | `{tag: value}` on fluid faces: the traction σn in Pa, a 3-vector or a callable `(points, t)` |
| `youngs_modulus`, `poisson_ratio`, `solid_mass_density` | the St. Venant–Kirchhoff solid's constants |
| `prescribed_displacement` | `{tag: (u_x, u_y, u_z)}` in m on the solid's exterior face tags, `None` for a free component; constant in time |
| `time` | (S+1,) uniform instants in s |
| `initial_velocity` | the fluid's (N_f + E_f, 3) array at its P2 nodes (zero by default) |
| `initial_displacement`, `initial_solid_velocity` | the solid's (N_s + E_s, 3) arrays at the P2 nodes of the solid region's `QuadraticMesh3D` (the numbering of `galerkin.fsi3d.region_submesh_3d`; zero by default); the fluid mesh starts at the extension of the initial interface displacement |
| `coupling` | "iqn-ils" (default) or "aitken" |
| `relative_tolerance`, `iteration_limit`, `reuse_steps`, `restarts` | 1e-6, 100, 8, 2 |
| `mesh_stiffness` | "volume" (default) or "uniform" |
| `spectral_radius` | None (Newmark) or ρ∞ in [0, 1] (generalized-α) |
| `consistent_start`, `straight_interface` | False, False |

Refused (ValueError): what `solve_fsi_steady_3d` refuses (no shared interface, a third region, a tag named
"interface", an enclosed fluid, tags of the wrong region), a time grid that is not uniform, more than 300,000 flow
unknowns, `consistent_start=True` with a moving interface at time[0], an initial displacement whose extension
inverts a fluid tetrahedron, and an interface node on a face with a prescribed velocity that moves against that
face's velocity. With the tie, a start displacement that the tie changes by more than 5 % warns. A step that fails
raises `FsiConvergenceError`; an inverted moved tetrahedron is named, and the text
adds the energy balance reached before the step and, when it had grown, the likely cause. A consistent start that
does not converge raises it too, saying that the fluid is likely too heavy for the solid. A run warns
(`EnergyBalanceWarning`, "W-FSI-ENERGY") at the first step where the coupled energy grows beyond what the given loads
supplied, naming the likely cause for the options in use (see [The energy check](#the-energy-check)). A moved fluid
tetrahedron below 0.3 of its reference volume warns at the end (`UserWarning`); the tie warns when a wetted solid
face has an aspect ratio (longest over shortest edge) above 2, as in 2D.

`solve_st_venant_kirchhoff_dynamic_3d(mesh, *, youngs_modulus, poisson_ratio, mass_density, time,
prescribed_displacement, initial_displacement=None, initial_velocity=None, force=None, spectral_radius=None)` steps
the solid alone on a `QuadraticMesh3D` with constant nodal forces.

## Results

`TransientFsi3DResult` holds, at every instant: `time`; the fluid's `node_coordinates` and `mesh_velocity` (vertices)
and `fluid_velocity` (P2 nodes), with `pressure[k]` at time[k+1]; the solid's `solid_displacement` and
`solid_velocity`; the `fluid_mesh`, `fluid_edges`, `solid_mesh` and the node maps; the solid's and the fluid's
interface P2 nodes (`interface_nodes`, `fluid_interface_nodes`) and the fluid's `interface_force` of every step; the
`coupling_iterations`, `coupling_histories` and `coupling_restarts` of every step and the consistent start's
`start_iterations`; the energies `solid_kinetic_energy`, `solid_strain_energy`, `fluid_kinetic_energy` (J) and the
powers `viscous_dissipation` (∫ 2μ ε:ε), `outflow_kinetic_flux` (∫ ½ρ|u|² (u − w)·n over the faces without a prescribed
velocity, w the mesh velocity), `inflow_kinetic_flux` (the same over the faces with a prescribed velocity but the
interface, negative where the flow enters), `interface_power_solid` (the interface force times the solid velocity) and `interface_power_fluid` (the
same force times the fluid's mesh velocity there) (W); and the `smallest_volume_ratio`. The two interface powers
part when the solid's interface midpoints move off their chords (see [Limits](#limits)).
`interface_work_mismatch` is the largest |∫(P_s − P_f) dt| over the run against the larger of ∫|P_s| dt and
∫|P_f| dt, the two interface powers' rule of the 2D document kind; it is recorded, not warned on (see
[The energy check](#the-energy-check)). `load_power` (W) is the power of the given loads on the fluid: the step's
momentum residual with its inertia, without the traction load, times the velocity, over every fluid component but
the interface's (the reaction where a velocity is prescribed, the traction where one is given; zero where every
prescribed velocity is zero). `energy_excess` is the largest, over the instants, of
E(t) + ∫ dissipation + ∫ outflow + ∫ inflow − ∫ `load_power` − E(0) (E the three energies, trapezoid rule) against
the larger of E(0) and ∫|`load_power`|; 0 when it never exceeds E(0).
`StVenantKirchhoffDynamic3DResult` holds the displacement, velocity, kinetic and strain energy and the quadratic
energy ½vᵀMv + ½uᵀK₀u.

## Validation

The cases, thresholds and predictions were registered before any coupled 3D transient run; no threshold was changed
afterwards. A gate that fails is marked in bold with its number, and its test records the number and does not assert
the bound. Unit gates (in the default test run, `tests/galerkin/test_fsi3d_transient.py`):

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| U-dyn, frequency: a P2 cantilever 1 × 0.1 × 0.1 m (10 × 2 × 2 Kuhn cells, clamped) released from its first mode at a largest strain of 1e-6, Newmark at 200 steps a period | within 1e-3 of `solve_structural_modes_3d` on the same mesh and mass | 8.2e-5 | met |
| U-dyn, energy: the same run, 100 steps | the quadratic energy ½vᵀMv + ½uᵀK₀u constant to 1e-8 | 5.7e-8; the St. Venant–Kirchhoff energy W + ½vᵀMv is constant to 9.1e-12 | **registered, not met** (5.7e-8): the quadratic energy is not an invariant of the nonlinear solid; its variation is of the order of the strain |
| U-ga: generalized-α, ρ∞ = 0.8, 20 steps a period, 3 periods | the amplitude ratio per period from the maxima within 2 % of the scheme's closed-form spectral radius | 0.999800 against 0.999869 (7e-5) | met; read as the loss per period the maxima give 2.0e-4 against 1.31e-4, within the parabola's amplitude error; the step root fitted to the modal signal (post hoc) gives 1.29805e-4 against 1.29804e-4 |
| U-gcl: a uniform flow (1, 0.5, 0.25) on a 2 × 2 × 2 Kuhn cube with an open outlet, its interior moved by 0.05 sin(2πt) a(x), 20 BDF2 steps | uniform to 1e-12 | 6.0e-15 | met |
| U-tie: F·(Pv) = (PᵀF)·v for random fields; PᵀKP symmetric; PᵀMP positive definite | 1e-12; 1e-13; > 0 | 2.4e-17; 3.2e-17; smallest eigenvalue 1.5e-4 | met |
| U-tie: an elastic block in uniaxial strain under a uniform pressure, through the tie | within 1e-6 of the closed form of St. Venant–Kirchhoff | 7.5e-12 | met |
| U-M3q: the plug column below, Δt 0.004, 6 steps, tied and untied | the face displacement of every step equals the one-degree-of-freedom reduction of the scheme within 1e-4 of d(0) | untied 3.51e-4, tied 2.89e-4 | **registered, not met** (3.51e-4, 2.89e-4): the reduction lumps the block's mass at its face; a P2 rod with its distributed mass in the same scheme differs from it by 2.8e-4 (3.1e-4 as the rod is refined), and the tied run equals that rod to about 1e-5. The untied run adds an alternating midpoint mode of about 1e-4 (see [Limits](#limits)) |
| R6-s: a solid whose four sides are free next to no-slip walls and zero-velocity inlets, the fluid at rest under an outlet pressure p = 0.01 Pa, the load of the first coupling iterate | the consistent load of p on the face within 1e-10 p·A at every node and component | 5.4e-17 p·A (total −1.0 p·A) | met |
| N, refusals: a consistent start with a moving interface, a non-uniform time grid, an enclosed fluid, a third region, a tag "interface", an inverted tetrahedron in a moved mesh | each refused with a named error (the inversion as `FsiConvergenceError` naming the step and the tetrahedron) | as registered | met |
| N, determinism: two runs of U-M3q; U-M3q with restarts 2 and 0 | bit-identical; bit-identical when no restart fires | bit-identical; bit-identical (untied, no restart) | met |

**The plug column.** An elastic block (ρ_s 1, E 1e3, ν 0.3, thickness 0.1 m) on rollers, clamped at its back,
pushes a fluid column (ρ_f 1, length 10 m) in a 1 × 1 m duct with slip walls and a traction-free outlet. The
continuum solution is one-dimensional and undamped: (kl) tan(kl) = ρ_s l/(ρ_f L), f = 5.82967548 Hz. The block is
released from its static state under a uniform pressure of 0.01 Pa with `consistent_start=True` and ρ∞ = 0.8. The
coupled gates on it (frequency against the closed form and against the reduced scheme, time order, energy, mesh
independence, one-dimensionality, tied against untied, iterations) were registered with their thresholds. Δt 0.004
is the default transfer and the tie with the restart rule of 2D, which gives the same bits as this rule there; Δt
0.002 and 0.001 fail with the 2D rule and are run with this rule (see [The restart trigger](#the-restart-trigger)):

| Run | f (Hz) | against the closed form | against the reduced scheme | energy loss per period λ_E (scheme) | largest E/E(0) | transverse fluid velocity / axial | face non-uniformity |
|---|---|---|---|---|---|---|---|
| Δt 0.004, untied | 5.789535 | −6.89e-3 | +5.4e-5 | 2.444e-2 (2.451e-2) | 1.0 | 6.5e-3 | 2.4e-4 |
| Δt 0.004, tied | 5.789192 | −6.94e-3 | −5.6e-6 | 2.452e-2 (2.451e-2) | 1.0 | 2.9e-5 | 3.7e-6 |
| Δt 0.002, untied | 6.217924 | +6.7e-2 | +6.9e-2 | −2.56e-2 (5.18e-3) | **188.7** | 0.52 | 24.9 |
| Δt 0.002, tied | 5.819331 | −1.77e-3 | −3.4e-6 | 5.181e-3 (5.177e-3) | 1.0 | 1.6e-3 | 2.5e-5 |
| Δt 0.001, tied | 5.827101 | −4.42e-4 | +2.4e-6 | 1.155e-3 (1.153e-3) | 1.0 | 1.3e-3 | 3.0e-5 |
| Δt 0.001, untied | fails at step 244 (t = 0.244 s) after 2 restarts, the residual growing 58.5-fold | | | | | | |

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| M3-a: f against the closed form | within 1e-2 at Δt 0.004, 3e-3 at Δt 0.001 | −6.89e-3 / −6.94e-3; −4.42e-4 (tied) | met |
| M3-b: the order of the error in f over Δt 0.004, 0.002, 0.001 | ≥ 1.7 | tied 1.97, 2.01; untied: the 0.001 run fails | tied met; untied **not decidable** |
| M3-c: f against the reduced scheme | within 1e-3 at each Δt | ≤ 5.4e-5 except untied Δt 0.002: 6.9e-2 | met except untied Δt 0.002: **registered, not met** (6.9e-2; a growing mode) |
| M3-E: no energy growth, λ_E within 10 % of the scheme | E ≤ (1 + 1e-6) E(0); 10 % | 1.0; −0.27 % to +0.18 % except untied Δt 0.002: E 188.7 E(0) | met except untied Δt 0.002: **registered, not met** (E 188.7 E(0)) |
| M3-h: f on the 2 × 2 cross-section against 1 × 1, Δt 0.004 | within 1e-5 | 1.13e-4 | **registered, not met** (1.13e-4) |
| M3-1D: transverse fluid velocity; the face's uniformity | 1e-10 of the axial; 1e-8 | 2.9e-5 to 0.52; 3.7e-6 to 24.9 | **registered, not met** (2.9e-5 at the best): on the Kuhn grid the discrete solution of the x-dependent dynamics is not x-only |
| M3-tie: f tied against untied | within 1e-8 | −5.9e-5 (Δt 0.004), −6.4e-2 (Δt 0.002) | **registered, not met** (5.9e-5): the untied runs carry the alternating midpoint mode |

The untied run at Δt 0.002 grows: its energy reaches 189 times the start while the face's mean displacement stays
within 1 % of its start's size, the signature of the alternating midpoint mode (see [Limits](#limits)); the
unrestarted iteration on that case grows in the same way. At Δt 0.001 the untied run fails.

**The plate cavity slab.** The cantilever plate in a cavity of [2D FSI](fsi.md) (plate 0.4 × 0.05 m, ρ_s 10,
E 2e3, ν 0.3; fluid ρ 1, μ 0.01, open on its right side) extruded one layer of 0.05 m, slip on the fluid's front and
back and plane strain in the solid; released from its static deflection (tip −0.03 m) with the consistent start and
ρ∞ 0.8, the default (untied) transfer, to t = 0.5 s. δ(t) = E_s + E_f + ∫2μ ε:ε + ∫ outflow kinetic flux − E(0).

| Δt | largest E/E(0) | largest \|δ\|/E(0) | tip u_y at 0.5 s (mean of front and back) | iterations a step | restarts | interface power check |
|---|---|---|---|---|---|---|
| 0.01 | 1.0 | 1.46e-3 | −6.0640e-3 | 3.30 | 0 | 2.2e-3 |
| 0.005 | 1.0 | 1.23e-3 | −5.9458e-3 | 2.96 | 0 | 2.1e-3 |
| 0.0025 | 1.0 | 1.35e-3 | −5.8855e-3 | 2.35 | 0 | 2.0e-3 |
| 0.00125 | **5.13** (above 1.01 from t = 0.42 s) | 5.28 | −5.8122e-3 | 3.54 | 0 | **0.55: warns** |

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| E3-stab: no growth at Δt 0.01, 0.005, 0.0025 | E ≤ 1.01 E(0) | 1.0 at all three | met |
| E3-size: the energy defect at the same Δt | ≤ 2e-3 of E(0) | 1.46e-3, 1.23e-3, 1.35e-3 | met |
| E3-leak: at Δt 0.00125 the untied run grows, with the midpoint work W_mid ≥ 0.8 of the interface work mismatch M = W_s − W_f and the same sign; stable at 0.0025 | E > 2 E(0) | E 5.13 E(0); W_mid = 1.38 M; 1.0 at 0.0025 | met |
| E3-leak-W: the interface-power rule of the 2D document kind (W-FSI-INTERFACE-POWER) on the 3D records at Δt 0.00125 | fires | mismatch 0.55: fires (2.0e-3 to 2.2e-3 at the stable steps) | met |
| E3-2D: against the 2D coupling on the same footprint, Δt 0.0025 | tip within 2 %; E(0) within 1e-3 | +0.66 %; −7.0e-4 | met |
| The tip's time order over Δt 0.01, 0.005, 0.0025 (reported) | — | 0.97 | reported (2D: 0.97) |

The plate's runs restart nowhere, so the restart rule of 2D gives the same results.

**The steady duct reached from rest.** Richter's plate in a duct of [steady 3D FSI](fsi3d.md) at its first level
(half domain, 28,549 flow unknowns) with the plate's shear modulus divided by 100, the inflow ramped by
½(1 − cos(πt/2)) over 2 s to its peak 0.2 m/s, Δt 0.5 s, 60 steps to 30 s, ρ∞ 0.8, from rest; against
`solve_fsi_steady_3d` on the same mesh (relative tolerance 1e-8). The drag is the x-sum of the coupling's interface
force in both.

| Quantity | transient at 30 s | steady | relative difference |
|---|---|---|---|
| u_x(A) | 5.68670e-3 m | 5.68667e-3 m | 5.6e-6 |
| u_y(A) | −3.64960e-5 m | −3.64646e-5 m | **8.6e-4** |
| u_z(A) | −9.68429e-5 m | −9.67860e-5 m | **5.9e-4** |
| drag | 1.361464 N | 1.361474 N | −7.6e-6 |

Registered: all four within 1e-4. u_x(A) and the drag are; u_y(A) and u_z(A) are **registered, not met** (8.6e-4,
5.9e-4): they are the small components (0.6 % and 1.7 % of |u(A)|), their differences 3.1e-8 m and 5.7e-8 m are 5.5e-6
and 1.0e-5 of |u(A)|, and the largest change of the solid's displacement over the last 5 steps is still 2.7e-5 of its
largest value, so the run had not settled to that level at 30 s. 3.7 coupling iterations a step (at most 9), one
restart (step 6, an overshoot above the attempt's first residual, so the same under either rule), largest
Green–Lagrange strain 0.026, smallest moved fluid cell 0.85 of its volume, 2.6 h, 1.0 GB.

## The restart trigger

An attempt restarts on growth when ‖r_k‖ > 10 ‖r_(k−1)‖ **and** ‖r_k‖ > ‖r_0‖, r_0 the attempt's first residual,
except at k = 1 of an attempt without IQN-ILS columns (the first attempt of a step with no kept columns, every
restarted attempt, every Aitken attempt), whose first update is the fixed relaxation (0.1, or Aitken's 0.5). The 2D
coupling restarts on any tenfold growth; that rule fails the added-mass cases at small steps, and in 3D for a reason
that can be read off the iterates:

- on the plug column (added-mass ratio ρ_f L/(ρ_s l) = 100) the interface map's slope J along the dominant plug mode
  is about −134 in the first step at Δt 0.001 and −153 to −310 in the BDF2 steps at Δt 0.002 and 0.001;
- a relaxed update changes the residual by about |1 + ω(J − 1)|: 12.5 to 30 there, above 10, and a restart repeats the
  same predictor, the same ω and so the same growth bit for bit. With the 2D rule the plug column fails at step 1
  (Δt 0.001) and at steps 23 and 4 (Δt 0.002, untied and tied) after its 2 restarts;
- once the iteration has one or two secant columns, the next mode grows the residual by about its own slope, far below
  r_0; that is not an overshoot either.

The second condition keeps the growth that brings the residual above the attempt's start, which is what an overshoot
does. Checked on the plug column at Δt 0.004: where the 2D rule restarts (3 steps) this rule restarts the same way,
bit for bit; a displacement multiplied by 3 after an update restarts the attempt at the next iterate (growth 60 and
3.4e6, the residual 60 times the first) and the step converges to 8.6e-8 of the undisturbed run. The runs at Δt 0.002
and 0.001 that the 2D rule fails complete, and the tied ones agree with the unrestarted iteration to 7.6e-7 and
6.9e-7 of the face displacement. A failure by growth names the interface map's slope along the attempt's first
update, estimated from its first two iterates.

`restarts=0` turns the safeguard off; a run that completes then has no protection against an overshoot.

## The energy check

Chosen after the runs below (post hoc; no registered verdict depends on it). A run computes after every step

  excess(t) = (E(t) + ∫ 2μ ε:ε + ∫ outflow and inflow kinetic flux − ∫ `load_power` − E(0)) / max(E(0), ∫|`load_power`|),

E the solid's kinetic and strain and the fluid's kinetic energy. While the reference is the start energy E(0) the run
warns (`EnergyBalanceWarning`, "W-FSI-ENERGY") at the first step where the excess passes 1e-2. While it is the work
of the given loads so far (a run driven from rest, or one where the loads have done more work than E(0)) the run
warns only when the excess has stayed above 2e-2 for 5 steps in a row: that reference is small in the first steps,
and the balance of a driven run holds only to about 1 %. In the first steps of an inflow's rise that reference is still near
zero and an accurate run can warn at step 5 however fine its step; if the excess later in the run is small
(0.001–0.002 on the plates measured), the warning, which names its step, came from the start
([Transient 2D FSI › the energy check](fsi.md#the-energy-check)). The warning gives the step, E(t)/E(0), the excess and the interface work mismatch, and
the likely cause for the options in use: in the first two steps of a consistent start, a start shape not in the
solid's discrete equilibrium (start from a static shape); in the first two steps with a spectral radius, the
generalized-α first-step overshoot on modes the step does not resolve (start from a static shape, or use Newmark);
with the default
(untied) transfer, its midpoint work, told apart as in [2D](fsi.md#the-energy-check): growing below a critical
time step (rerun with `straight_interface=True` or a larger step), not growing in a driven run (rerun with half the
step), and otherwise, or when the transfer's share is not at least half of the excess, no direction (compare two
runs with different steps). On the inflow plate below at 1 m/s and Δt 0.04 the share is −2.9e-5 against an excess of
2.7e-2, and the text names no direction; without that floor it named a larger step, where the largest deflection is
−22 % against Δt 0.005 (−9.5 % at 0.02); with the tie, the start or a step too large. An `FsiConvergenceError` adds the balance reached before the
failing step, with the reference and the bound in use. It replaces a warning on `interface_work_mismatch` above 5e-2 (the 2D document kind's rule), which
missed the worst case below and warned on correct runs with a heavy fluid.

The same check, rules and constants serve the 2D engine (`galerkin.fsi.solve_transient_fsi_2d`, see
[its energy check](fsi.md#the-energy-check)), which measured the two start mechanisms. The overshoot is also in 3D:
the dry plate of the case below, from its formula shape, gains 1.003 in its first step and at most 1.007 with ρ∞ 0.8
(1.167 with ρ∞ 0.5; Newmark 1.000; from its static shape at most 1.0013). The advice "pass
`consistent_start=False`" was taken out of the text: from a formula shape it removes the start force but not the
overshoot of generalized-α, and in 2D at Δt 0.005 it left a run that warned later for the midpoint work.

The kinetic energy that the flow carries through a face with a prescribed velocity is not in `load_power` (the
reaction times the velocity): the balance adds it (`inflow_kinetic_flux`, with the flow's velocity relative to the
mesh). Before, a correct run with an inflow warned: on the plate under a channel with an inflow from rest (a half
sine of 1 m/s across the fluid layer, ramped over 0.1 s, μ 0.01, E 1e7, ρ_s 1000, slip sides and lid, x = 1 open,
ρ∞ 0.8, to 1 s) the excess was 0.54, 0.61 and 0.65 at Δt 0.02, 0.01 and 0.005, the inflow's kinetic energy, and the
run warned; with it, 1.3e-5, 3.6e-4 and 5.8e-4. From 0.01 to 1 m/s, a plug-shaped inlet and an inflow that reverses
from t = 0.25 s, the excess is at most 5.9e-4 and no run warns. No other number changes: the arrays of the plug
column, the plate under still fluid and the plate pushed by a traction are the same bit for bit.

The plate under still fluid: a plate 1 × 0.1 m and 0.1 m thick (one layer of 6 × 1 cells) under a fluid layer
0.5 m high (three layers), every side on rollers, the fluid's top open; E 1e4, ν 0.3, ρ_s 10, ρ_f 1, μ 1e-4; started
at rest from its discrete static shape in cos(πx) (amplitude 1e-4 m), Δt 0.02. The closed form of its wet over dry
frequency is √(m/(m + ρ_f tanh(kH)/k)) = 0.8798 for m = ρ_s h. Before the stiffness-norm start on the tie, and after:

| run | steps | largest E/E(0) before | interface work mismatch | warned on it (5e-2) | largest E/E(0) after | excess after | warns after |
|---|---|---|---|---|---|---|---|
| tied, consistent, ρ∞ 0.8 | 60 | 9.27 | 0.070 | yes | 1.000 | 0 | no |
| tied, consistent, Newmark | 20 | 9.21 | 0.046 | **no** | 1.000 | 0 | no |
| tied, consistent, ρ∞ 0.8, Δt 0.005 | 20 | 1.23 | 0.175 | yes | 1.0002 | 2.2e-4 | no |
| tied, ρ∞ 0.8 / Newmark, default start | 20 | 1.31 / 1.03 | 0.669 / 0.669 | yes / yes | 1.000008 / 1.000 | 8.6e-6 / 3e-9 | no |
| untied, default or consistent (ρ∞ 0.8 or Newmark), Δt 0.02 or 0.0025 | 20–60 | 1.000 | ≤ 0.015 | no | unchanged | 0 | no |
| untied, consistent, ρ∞ 0.8, ρ_s 1 / 0.1, Δt 0.01 | 8 | 1.000 | 0.080 / 0.260 | yes / yes | unchanged | 0 | no |
| the same | 60 | 1.000 | 0.013 / 0.072 | no / yes | unchanged | 0 | no |
| untied, consistent, ρ∞ 0.8, a formula start shape | 10 | 1.21 | 0.248 | yes | unchanged | 0.21 | yes, step 1 |

The wet over dry frequency of the untied runs is 0.8777, 0.5044 and 0.1814 for ρ_s 10, 1 and 0.1 (the dry one the
eigenfrequency of the same mesh; closed forms 0.8798, 0.5051, 0.1820), and their energy falls: the heavy-fluid
runs are right, and the work mismatch there comes from the solid's power using its Newmark velocity and the
fluid's the mesh velocity of its own scheme. The tied run's 0.8734 (over the tied eigenfrequency) is within 0.5 %
of the untied.

The largest excess elsewhere: at most 1.4e-3 on the plate cavity at Δt 0.01 to 0.0025 and below zero on the plug
column (tied at Δt 0.004, 0.002, 0.001, untied at 0.004), against 5.3 on the plate cavity at Δt 0.00125 (warned at
step 239, while E/E(0) was still 0.85) and on the untied plug column at Δt 0.002 and 0.001 (warned at steps 132 and
157, where E/E(0) was 1.01 and the work mismatch 3e-3; both runs fail later, at steps 245 and 456, and the error
names the growth and the untied transfer). The threshold 1e-2 lies a factor 7 above the largest correct excess and
a factor 3 below the smallest wrong one (the tied Newmark run with the default start); all of these are judged
against E(0).

Driven from rest: the plate held at both ends under a slip lid (μ 1e-3), at rest, driven on x = 0 by an inflow
u_x = 0.01 sin(π(z − 0.1)/1) m/s (ramped linearly over 0.1 s at Δt 0.02, at once at Δt 0.02, over 0.5 s at Δt 0.1)
or by a traction of 1e-3 Pa (at once at Δt 0.02 and 0.005, at once with the tie and the consistent start, ramped
over 0.2 s), x = 1 open, ρ∞ 0.8, 15 to 40 steps. Their excess over the work done so far reaches 0.026, 0.032, 0.011,
0.023, 0.044, 0.032 and 0.004, in one or two steps at a time (0.024, 0.044, 0.019, 0.010 in the first four steps at
Δt 0.005), and ends between −0.003 and +0.008. The rule against E(0) warned on six of the seven; the driven rule
warns on none. Not checked: a driven run whose energy grows (none was found to test the driven rule against), and
the share of a long run: the reference grows with all the work done, so in a long driven run a gain that is large
for the solid but below 2 % of that work passes in silence. A driven run is not judged in its first 5 steps.

## The time-step check

`check_time_step_3d(mesh, result, arguments=kwargs)` runs the rule of the 2D documents
([the 2D engine page](fsi.md#the-time-step-check)) on a run of `solve_transient_fsi_3d(mesh, **kwargs)`: the largest
displacement of the solid's interface nodes (`interface_peak_3d`) against a run at twice the step, and the solid's
first period without fluid from `galerkin.structural_modes3d` on its straight-sided P2 tetrahedra with its held
components fixed (`solid_first_period_3d`; None when the modes cannot be found, and then the ringing line is not
given). It reads only the largest deflection; the engine does not call it.

## Cost

Measured on one thread (Linux, OMP_NUM_THREADS=1, one process): the six-step plug column (611 flow unknowns, 2 to
15 coupling iterations a step) takes about 5 s; `tests/galerkin/test_fsi3d_transient.py` takes 55 to 59 s. The
cost of a step is that of its coupling iterations, each one fluid step (one sparse LU per Newton solve) and one
solid step; the fluid dominates.

## Limits

- **Started inside a flowing fluid, a wrong start energy can be hidden.** When the fluid starts flowing and the start
  shape is not in discrete equilibrium, E(0) is mostly the fluid's: the still plate from w = 1e-4 sin²(πx) with the
  consistent start in a through-flow, Δt 0.02, gains 2.24 times its own energy in the first step at 0.05, 0.3 and
  1 m/s, and the fluid holds 99.6 % or more of E(0): over 0.2 s the check warns at 0.05 m/s (excess 0.0122) and is
  silent at 0.3 and 1 m/s (1.6e-3 and 4.9e-4). No check of the first steps against the solid's own energy separated wrong starts from
  correct ones in 2D ([Transient 2D FSI](fsi.md#limits)). Start such a run from rest or from a static shape.

- **The coupled energy can grow, and the run warns at the first step where it does.** With the default (untied)
  transfer below a critical time step, with no work entering: the plate cavity at Δt 0.00125 (5.1 times the start by
  0.5 s) and the plug column at Δt 0.002 and 0.001 (the runs fail). The face's mean displacement hardly shows it
  (within 1 % of its start on the plug column), so check the energy, not the displacement; the run warns
  (`EnergyBalanceWarning`) at the first step whose energy excess passes 1e-2 (see
  [The energy check](#the-energy-check)). Remedy: the tied option (`straight_interface=True`) or a larger step.
  With the consistent start from a shape that is not a static shape of this discretization the energy grows in
  the first step (21 % on the plate under still fluid) with either transfer, and generalized-α overshoots there
  too; start from a static shape.

- **The default (untied) transfer feeds a midpoint mode.** The fluid sees only the solid's interface vertices,
  while the solid's P2 interface midpoints receive the fluid's midpoint forces; the work of those forces on the
  bowing of an edge enters the solid with no counterpart in the fluid. In 2D this makes the coupled energy grow on
  the plate cavity below a critical Δt (0.00125 with the recommended settings), and on the plug column at Δt 0.004
  the untied run shows an alternating vertex–midpoint mode of about 1e-4 of the face displacement that the tied run
  does not. With the default (untied) transfer the coupled energy grows at Δt 0.00125 on the plate cavity (E3-leak: 5.1
  times the start by 0.5 s; stable at Δt 0.0025), and on the plug column it grows at Δt 0.002 and fails at Δt 0.001;
  the tied option or a larger step avoids it.
- **The tie stiffens a coarse wetted solid.** In 2D a plate with every edge wetted was 22 % stiffer under the tie;
  on square cells the cost was 0.6 % at four elements through the thickness. It warns above an aspect ratio of 2 of
  a wetted solid face. That does not measure the tie's error on a bending plate: on the plate under still fluid (6
  cells along 1 m, one through 0.1 m, wetted faces of aspect 1.94, no aspect warning) the tie raised the dry bending
  frequency by 26 % (1.876 against 1.489 Hz) and took 37 % off the start (its amplitude 108.4 → 68.6 µm). By mesh
  (cells along × through the plate) the start's change and the frequency's rise are: 6 × 1: 37 %, +26 %; 6 × 2:
  36 %, +25 %; 12 × 1: 8.7 %, +4.7 %; 12 × 2: 7.4 %, +3.9 %; 20 × 2: 1.9 % (and the aspect warning fires, at
  2.24). Cells through the thickness do not help; cells along the interface do. A start changed by more than 5 %
  warns (threshold chosen after these meshes); a run from rest has no start to measure, and nothing warns there
  (the static shape under a uniform pressure is not changed by the tie on this plate, so it is no substitute).
- See [The restart trigger](#the-restart-trigger) for the added-mass cases at small steps.
- The quadratic energy ½vᵀMv + ½uᵀK₀u varies by about the strain over a period (U-dyn); judge the energy of a run
  by the St. Venant–Kirchhoff energy, which the result reports.
- The consistent start needs the interface at rest at time[0]. The solid's held displacements are constant in time;
  the fluid has no body force; one fluid and one solid region; "direct" flow solves only (up to 300,000 unknowns),
  every Newton solve a new factorization.
- The fluid's interface edges are straight, the solid's are P2; without the tie their midpoints can differ by the
  bowing of an edge.
- The coupling is partitioned and the added-mass ratio sets how many iterations a step needs; a strongly added-mass
  dominated case at a small step may need the restarts off (see above) or fail.
