# Transient heat conduction in 3D

[한국어](../../locales/ko/pages/packages/galerkin/transient_heat3d.md)

Call `galerkin.transient_heat3d.solve_transient_heat_3d` with a conforming
`Mesh3D` in metres. The solver uses P1 tetrahedra, consistent heat capacity
and backward Euler. Set `thermal_conductivity` in W/(m K) and
`volumetric_heat_capacity` in J/(m³ K) as positive scalars or maps covering all
material regions; `thermal_conductivity` may also be a (3, 3) tensor, alone or in the map
([direction-dependent conductivity](thermal3d.md#direction-dependent-conductivity)), or a temperature-dependent
`ThermalConductivityModel`, alone or in the map ([k(T)](thermal_nonlinear_conductivity.md#transient-3d)), and
`volumetric_heat_capacity` may also be a positive `(T,)` array, one value per tetrahedron in `mesh.tets`
order (a capacity evaluated per tetrahedron). The strictly increasing `time` array contains at least two
times in seconds and can use unequal steps. Set `initial_temperature` to an
array of N Kelvin values.

The optional `prescribed_temperature` maps exterior nodes to fixed Kelvin
values that agree with the initial state. `inward_heat_flux` maps exterior
face tags to W/m² entering the body. `convection` maps tags to
`(h, ambient_temperature)` in W/(m² K) and K. These boundary data follow the
[steady solver contract](thermal3d.md). An entirely insulated body is valid.

`heat_source_density` is in W/m³ and accepts a scalar, region map or array
in tetrahedron order. A callable takes the interval midpoint in seconds and
returns one of these forms. Include each heater switching time in the time grid.
Steps whose sizes differ by less than about one part in 10¹² share one sparse factorization, as do
steps whose sizes differ only by the rounding of the time values (for example segments written as
`t_start + linspace(...)` far from `t = 0`). Precisely, a step of size `dt` ending at time `t`
reuses a held factorization of step size `k` when `|dt - k| <= 1e-12 k + 8 eps max(|t_0|, |t|)`,
with `t_0` the first time of the grid and `eps` the double precision epsilon (the rounding of the
times follows the grid's origin as well as the step's end), as long as that tolerance is at most
`1e-8 k`. One refinement solve with the step's own matrix `M/dt + K` follows. Its truncation
error, in the mass norm, is at most `(|dt - k|/dt)²` of the step's solution (at most `1e-16` at
the cap); the result agrees with an exact-key solve to the rounding of the solve. The tests check,
on a well-conditioned box started from 0 K, that the temperature and the heat storage rate agree
with an exact-key solve to `1e-14` of their largest values (of the rise); that is not a general
guarantee: on a nearly singular step the two differ by rounding alone, as an exact-key solve
differs from a more precise one. Times given in single precision are not grouped: their steps
differ by far more than the tolerance (`linspace(0, 7, 201)` in `float32` is factored 9 times, as
before).

Without thermal contact and a conductivity model, `M/dt + K` is symmetric positive definite and is factored with a
symmetric ordering and no partial pivoting. From about 500 cells in the section of the mesh on (a cube of 22 cells a side)
that is a nested-dissection order made once from the node positions: 100 steps on 42,315 nodes went from 17 to 10 s and
from 0.82 to 0.70 GB. A factor that fails its pivot test or a check solve is made again in the minimum-degree order,
which smaller and slender meshes keep with the same bits. The temperatures of the others changed by rounding on
2026-12-24, by at most 1e-15 of the largest in the compared cases.

At most four factorizations that have not been reused are held, and up to eight in all. A
factorization counts as reused once a later step uses it, or when its size matches one of the last
64 factored sizes. So a float grid such as `numpy.linspace(0, 7, 201)`, whose step sizes differ
only in their last bits, is factored once; a pulse train or cycle of up to four step sizes factors
each size once, and a fixed rotation (a cycle) of five to eight sizes at most twice each; a
geometric grid, which never reuses
a step, keeps at most four factorizations in memory. With thermal contact, and wherever `t/dt` is
so large that the rounding of `t` exceeds `1e-8 dt`, step sizes are exact keys with eight held (the
previous cache peaked at nine during a build): there the factorizations and the results are the
previous ones, bit for bit. Without thermal contact each step matrix `M/dt + K` is factored with a
symmetric ordering and no pivoting ([factor ordering](elasticity3d.md#factor-ordering)): the results agree
with the earlier ordering to rounding, not bit for bit.

Limitations: the rule can factor more often than the previous one. New step sizes that each return
after four newer ones are factored on every step: 20 sizes in 33 steps take 20 factorizations under
the previous rule and 33 now, and this family tends to 9/5 of the previous count. With exact step
sizes the count is at most twice the previous rule's: a factorization the previous rule would not
make can only follow the drop of one that had not been reused, that one was also a factorization
under the previous rule, and each causes at most one extra. A rotation of more than eight distinct
sizes refactors at every change, as before.
A grouped step costs a second triangular solve (the refinement), so a long run on a nearly
uniform float grid, where almost every step differs from the held one in its last bits, does
about twice the solves of the previous version while factoring once; step sizes and times that
are exactly representable (`k/2ⁿ` s from an exactly representable start, such as 0 or 10 s) need
no second solve, while `0.1 + k/32` s already needs a few. Measured once on one machine (2026-11-29, Linux
x86_64, Intel Xeon @ 2.10 GHz, 4 CPUs, Python 3.12.3, one BLAS thread), against the previous
version of the code:

| case | factorizations, previous → now | triangular solves | solve time | peak memory |
| --- | --- | --- | --- | --- |
| 15,625 nodes, binary grid, 200 steps | 1 → 1 | 200 → 200 | 6.34 → 6.82 s | 407.58 → 408.80 MiB |
| 15,625 nodes, `linspace(0, 7, 201)` | 7 → 1 | 200 → 392 | 15.05 → 9.53 s | 1134.84 → 408.76 MiB |
| 15,625 nodes, geometric grid, 200 steps | 200 → 200 | 200 → 200 | 282.28 → 265.23 s | 1638.14 → 919.65 MiB |
| 15,625 nodes, three step sizes cycling, 200 steps | 15 → 3 | 200 → 395 | 26.67 → 13.75 s | 1351.43 → 651.15 MiB |
| 2,197 nodes, `linspace(0, 7, 4001)` | 14 → 1 | 4000 → 7998 | 4.01 → 5.46 s | 585.45 → 553.72 MiB |
| 9,261 nodes, `linspace(0, 7, 3001)` | 13 → 1 | 3000 → 5998 | 29.11 → 32.11 s | 2008.23 → 1646.96 MiB |

The transient Joule solver shares this integration: on `linspace(0, 5, 101)` with a
temperature-dependent conductivity (1500 coupling iterations) it made 1500 heat solves with 8
factorizations before and makes 2970 with 1 now. Memory and time depend on the machine: only the
factorization and solve counts and the direction carry over. A memory guard registered after an
earlier result, (c′), failed as registered (919.50 against 885.30 MiB); its formula counted two
factorisations where one is alive, and no memory bound replaces it
([study](../../../studies/transient_heat3d_factorizations.py)).

`transient_heat_3d_factorization_plan(time=..., thermal_contact=False)` says what a solve on a
time grid factors before any mesh exists. It returns `step_size_groups` (distinct step sizes after
the grouping above: the factorizations a solve builds when none is dropped), `factorizations` (what
the solve builds) and `held_at_most` (the most held at once). It runs the solver's own
factorization cache over the steps, so the counts are the solver's, and it checks `time` as the
solver does. The counts depend only on the time grid and on whether the study has a thermal
contact; a study in which every node has a prescribed temperature builds no factorization, which
the plan, not knowing the mesh, cannot tell. On `numpy.linspace(0, 7, 201)` it gives (1, 1, 1), on
a geometric grid of 40 steps (40, 40, 4), and on 30 rotations (270 steps) of nine exact step sizes
(9, 270, 8). `solve_transient_joule_heat_3d` asks for an interval's factorization once per coupling
iteration, so its counts depend on its iterations per interval and are not given by the plan.

The result stores `time` (S,) and `temperature` (S, N), including the initial
state. Each nodal rate is (S−1, N) in W. For each interval, the sum of
`heat_storage_rate` equals the sum of `generated_heat_rate` plus
`reaction_heat_rate` minus `outward_prescribed_heat_rate` and
`outward_convective_heat_rate`, up to numerical residual. Multiplying by the
interval duration gives the change in `stored_heat` (J). Reaction is positive
into the body and vanishes at free nodes. `residual_heat_rate` is storage plus
conduction and outward rates minus generation before subtracting the reaction.
Each interval checks that its free residual is at most 1e-10 of the interval's
nodal heat-rate scale. That scale has the floor of the smallest normal double, as
the steady 3D solve's has, so a long relaxation whose flows decay toward zero
(a pulse followed by a geometric time grid to 1e5 s) is not stopped by subnormal
rounding: the threshold never falls below about 2.2e-318 W. The floor is an absolute
power, so it covers models whose stiffness entries stay below roughly 1e5 W/K; a much
stiffer or larger model (a 10 km block of k = 400 W/(m K) on a coarse mesh) can still stop
the same way late in a relaxation. A residual below that threshold (about 2.2e-318 W)
passes whatever the scale. This behaviour assumes gradual underflow, the default on Linux,
macOS and Windows: with flush-to-zero or denormals-are-zero set in the process, subnormal
flows become zero and the solve can stop earlier.

The solve works on the rise above a reference temperature. With one reference (the first node's
initial value), a highly conductive region held its small variation inside a large rise, and the
reactions, formed from `K u`, lost it: two solids of k = 1 and 1e8 on the halves of a 1 m cube,
300 K and 340 K on the ends, gave a hot-face reaction 4.9e-7 of the series heat rate off when
started from the steady solution, with no gate to refuse it. A body of several conductivities, or
of several solids in thermal contact, now gives each region of equal conductivity its own reference
inside its solid: its first prescribed temperature, as the steady solver does
([steady 3D heat](thermal3d.md#api-and-si-units)); a region without one moves its reference to its
current mean temperature before each interval, weighted by each node's conductance row
`sum_j |K_ij| + |H_ij|`, so it follows the region as it heats; the terms between regions enter the
load. Each face reaction is then within
8.2e-15 of the series value at every step, and from a start at 300 K inside within 7e-15 at the end
([tests](../../../tests/galerkin/test_transient_heat3d_high_contrast.py)). With a contact
conductance h between the two halves, started at 300 K inside, the last hot-face reaction was 3.1e-7
of the series heat rate off at k = 1e8 (the per-solid contact balance allows `eps |K| |u|` and
accepted it); the reactions and the contact rate are now within 8.3e-15 at every step for h = 1e2
and 1e8 ([tests](../../../tests/galerkin/test_transient_thermal_contact3d_high_contrast.py)). The
contact exchange follows absolute temperature jumps, so the references do not enter it, and a
hidden heat sink is still refused by the contact balance. With either solid, or both, held by
convection alone (h = 1e2 or 1e8), a reference fixed at the ambient or at the initial mean left the
hot-face rate up to 9.5e-9 of the series value off with contact and 5.4e-7 without it, and from
300 K inside the interval system with contact was refused at k = 1e8 in 10 of 48 cases (its LU
left a residual the size of the conductance rows on the jump rows); that system now takes one
refinement solve, and every rate is within 2.2e-14 with contact and 6.4e-15 without it. One solid
of one conductivity keeps the solve of before. Each interval splits its increment into the
conductance-weighted mean of every region without a prescribed temperature, which conducts only
across the edges to other regions and through convection, and the remainder, and refines the solve
once against that split (with contact the refinement takes its residual from the capacity rows of the
bordered system and that split's conduction, since the full interval matrix rounds as
`eps |K| |dT|` itself). With geometric steps from 1e-3 to 1e3 s from 300 K inside, held by
convection, every step now balances to 1.2e-11 of the throughput without contact and 1.3e-11 with it
(before: up to 3.3e-8 and 3.8e-8 at k = 1e8 and h = 1e2, 2.4e-7 with a fixed reference). An
interval that brings a stiff region far from its reference at its start close to it at its end
(the first step from 300 K inside) computes `K s0` and `K dT`, each rounding as `eps |K| |dT|`, and
their sum kept that rounding: the first 1e6 s step with both ends prescribed balanced to 1.6e-7 of
the throughput at k = 1e8 without contact and 2.2e-7 with it, held by convection to 3.2e-9 and
3.3e-7, and the first short step when the stiff body's end is prescribed to 1.4e-9. Since
2026-12-07, when `eps sum_i |K_i| (|s0_i| + |dT_i|)` reaches 1e-12 of an interval's absolute heat
rates and the end state rounds less, the interval is refined once in total form, `(M/dt + K) x1 =
f + M x0/dt` (with the contact rows), relative to the references of its end state, and its rates
follow from `K x1`: every first step of those 98 cases now balances to 1.4e-14 and the later steps
to 1.1e-13 ([tests](../../../tests/galerkin/test_transient_heat3d_high_contrast.py), which now check
the first step too). An interval below that bound keeps the increment form bit for bit (357 of the
38,234 intervals of the transient 3D tests took the total form); a coupled step (Joule heating)
keeps it always. Because the references follow the solution, a heat sink hidden in the
conductance would balance against them: each row of the assembled conductance must sum to zero
within `64 eps` of the row's absolute sum, or the solve is refused (before, a sink of 1e-6 to 1e-10
of the diagonal on two solids held by convection, without contact, was accepted).

Validation uses a switched insulated source with a closed-form temperature
and energy ledger, an independent consistent-mass tetrahedral eigenmode with
first-order time convergence, a linear mixed-boundary equilibrium and a cooling
case with a Robin boundary. A separate scikit-fem assembly cross-checks every
nodal temperature for a partially heated, two-material body with convection
and unequal time steps.

## The heat rate of a uniform shift

`galerkin.transient_heat3d.uniform_shift_terms(mesh, *, thermal_conductivity,
volumetric_heat_capacity, prescribed_temperature=None, convection=None)` takes the solve's inputs
of the same names and returns three sums of the system it integrates, with F the free nodes and
D the prescribed ones: the free capacity `1ᵀ M_FF 1` (J/K), the convection conductance among
free nodes `1ᵀ H_FF 1` (W/K) and the conduction from free to prescribed nodes `−1ᵀ K_FD 1` (W/K).
Over an interval Δt, raising every free node by 1 K takes the heat rate
`free capacity / Δt + convection + fixed coupling`. The matrices are assembled as the solve
assembles them, and each value is a sum of their entries: no difference of nearly equal numbers,
and exactly 0.0 with no convection or no prescribed node. A test compares the three values bit for
bit with the matrices one solve receives.

## A heat source chosen per interval by iteration

`solve_transient_heat_3d(..., interval_iteration=callback)` lets the caller choose each interval's heat
source by iteration, as the transient Joule solver does with its Joule heat. For interval `index` (from
0), `callback(index, start_temperature, attempt)` gets the read-only nodal temperature at the
interval's start and `attempt(density)`, which solves the interval with that source density (W/m³: a
scalar, a region map or one value per tetrahedron) and returns an `IntervalTrial` whose read-only
`temperature` is the end state. The callback may attempt any number of densities and returns the one
trial of this interval it accepts. That trial becomes the step: the rates, the stored heat and the
free-residual check are those of its source.

Every attempt reuses the solve's factorizations, one per step-size group as without the callback
(`transient_heat_3d_factorization_plan` gives the count): the conductivity, the capacity and the
prescribed temperatures are fixed for the whole call. `heat_source_density` must be `None`, since the
attempts give the whole source. Radiation, a `ThermalConductivityModel` and a callable density are
refused with `ValueError`, and so is a callback that returns anything but a trial of its own interval.
An interval accepted from its first attempt is the interval the plain solve gives for that source,
except that the plain solve may refine a stiff interval once in total form (when its increment form
rounds above 10⁻¹² of the interval's heat rates); the callback keeps the increment form, so the two
agree to that rounding. A test checks a fixed-point iteration on a source q₀(1 + γθ) in an insulated
box against backward Euler's closed form θₙ = (θₙ₋₁ + Δt q₀/C) / (1 − γ Δt q₀/C), and that every
attempt used the solve's single factorization.

## Finite thermal contact during a pulse

Pass the same `thermal_contact_conductance` map as in [steady thermal contact](thermal3d.md#finite-thermal-contact-between-solids). Each value is a constant conductance per unit area in W/(m² K) on two matching, separately numbered faces. Initial temperatures may differ across the interface. The bodies may be externally insulated because their heat capacities determine the time evolution. A zero coefficient insulates the contact.

`contact_heat_rate[i]` gives the nodal contact rates in watts at `time[i+1]`, positive out of each body. Opposing rates cancel in the combined energy balance. To find the energy crossing from a heater into the substrate for a pulse with a single contact on the heater, sum the heater-side rates and multiply by each interval duration.

```python
import numpy as np
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.transient_heat3d import solve_transient_heat_3d

# a substrate and a heater that touch, each with its own nodes
bottom = box_mesh(0.01, 0.008, 0.0015, 10, 8, 3)
top = box_mesh(0.01, 0.008, 0.0005, 10, 8, 1)
shift = len(bottom.nodes)
mesh = Mesh3D(np.vstack([bottom.nodes, top.nodes + [0.0, 0.0, 0.0015]]), np.vstack([bottom.tets, top.tets + shift]),
              tagged_faces={**{f"substrate_{tag}": f for tag, f in bottom.tagged_faces.items()},
                            **{f"heater_{tag}": f + shift for tag, f in top.tagged_faces.items()}},
              regions=np.repeat([0, 1], [len(bottom.tets), len(top.tets)]), region_names=["substrate", "heater"])
cold = {int(n): 300.0 for n in mesh.boundary["substrate_z0"]}
time = np.linspace(0.0, 1.0, 21)
result = solve_transient_heat_3d(
    mesh, thermal_conductivity={"substrate": 150.0, "heater": 20.0},
    volumetric_heat_capacity={"substrate": 1.6e6, "heater": 3.0e6}, time=time,
    initial_temperature=np.full(mesh.num_nodes, 300.0), prescribed_temperature=cold,
    heat_source_density={"substrate": 0.0, "heater": 5e7},                  # W/m^3, 2 W in all
    thermal_contact_conductance={("heater_z0", "substrate_z1"): 5000.0})    # W/(m^2 K)

dt = np.diff(result.time)
power_to_substrate = result.contact_heat_rate[:, mesh.boundary["heater_z0"]].sum(axis=1)
energy_to_substrate = np.dot(dt, power_to_substrate)  # J
```

The rate history has shape (S−1, N) and is read-only. Omitting the contact map gives `None`. The [pulsed heater example](../../../examples/galerkin/transient_thermal_contact_3d.py) uses the Joule solver and reads these fields from `result.heat`.

On the example's 2,304 tetrahedra, a 1 V pulse supplies 2 W for 1 s. With a contact area of 80 mm², conductance of 5,000 W/(m² K) and a base held at 300 K, the heater and substrate faces reach 306.386 K and 301.462 K at switch-off using a 1/128 s step. Electrical input then drops to zero. During the next second 0.4163 J crosses from the heater into the substrate. A 1/32 s step gives 0.4135 J for the same interval.

## Strong convection on coarse meshes

On coarse meshes near an edge where the surface temperature jumps, the heat through a convective or radiating face is
the larger error: +8.6 % at h dx/k = 1 and above +100 % at 50 in every engine measured, with or without a
temperature out of bounds. This solve issues `galerkin.TemperatureBoundWarning` after the solve and records
`temperature_bounds` on its result; no number changes. The measured table, the advice (h dx/k of about 1 or less
near an edge where the surface temperature jumps), the causes and the limits are in
[Steady 2D boundary heat flux and convection](thermal_flux_robin.md).
