# Transient heat conduction in 3D

[한국어](../../locales/ko/pages/packages/galerkin/transient_heat3d.md)

Call `galerkin.transient_heat3d.solve_transient_heat_3d` with a conforming
`Mesh3D` in metres. The solver uses P1 tetrahedra, consistent heat capacity
and backward Euler. Set `thermal_conductivity` in W/(m K) and
`volumetric_heat_capacity` in J/(m³ K) as positive scalars or maps covering all
material regions. The strictly increasing `time` array contains at least two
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
the cap); the result agrees with an exact-key solve to the rounding of the solve. Agreement to
`1e-12` of the largest temperature is what the tests check on a well-conditioned box, not a
general guarantee: on a nearly singular step the two differ by rounding alone, as an exact-key
solve differs from a more precise one.

At most four factorizations that have not been reused are held, and up to eight in all. A
factorization counts as reused once a later step uses it, or when its size matches one of the last
64 factored sizes. So a float grid such as `numpy.linspace(0, 7, 201)`, whose step sizes differ
only in their last bits, is factored once; a pulse train or cycle of up to four step sizes factors
each size once, and one of five to eight sizes at most twice; a geometric grid, which never reuses
a step, keeps at most four factorizations in memory. With thermal contact, and wherever `t/dt` is
so large that the rounding of `t` exceeds `1e-8 dt`, step sizes are exact keys with eight held (the
previous cache peaked at nine during a build): there the factorizations and the results are the
previous ones, bit for bit.

Limitations: each time a set of five to eight step sizes that were not factored before comes into
use, up to `(sizes - 4)` of them can be factored once more than under the previous rule, so at most
four extra per such set. The largest ratio to the previous rule found is 1.5 (8 → 12 for a newly
seen set of eight sizes used twice), in 40,000 random patterns and a structured scan; it is not a
proven bound. A rotation of more than eight distinct sizes refactors at every change, as before.
Measured once on one machine (2026-11-29, Linux x86_64, Intel Xeon @ 2.10 GHz, 4 CPUs, Python
3.12.3, one BLAS thread; 15,625-node box, 200 steps), peak memory was 408.75 MiB for an exactly
binary grid, 408.70 MiB for the linspace grid, 919.51 MiB for a geometric grid and 651.68 MiB for a
grid cycling through three step sizes, against 408.00, 1134.57, 1505.72 and 1257.18 MiB with every
step on the exact-key path of the same code; the three-size cycle factors 3 times instead of 15.
Memory and time depend on the machine: only the factorization counts and the direction carry
over. A memory guard registered after an earlier result, (c′), failed as registered (919.50
against 885.30 MiB); its formula counted two factorisations where one is alive, and no memory bound
replaces it ([study](../../../studies/transient_heat3d_factorizations.py)).

The result stores `time` (S,) and `temperature` (S, N), including the initial
state. Each nodal rate is (S−1, N) in W. For each interval, the sum of
`heat_storage_rate` equals the sum of `generated_heat_rate` plus
`reaction_heat_rate` minus `outward_prescribed_heat_rate` and
`outward_convective_heat_rate`, up to numerical residual. Multiplying by the
interval duration gives the change in `stored_heat` (J). Reaction is positive
into the body and vanishes at free nodes. `residual_heat_rate` is storage plus
conduction and outward rates minus generation before subtracting the reaction.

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

## Finite thermal contact during a pulse

Pass the same `thermal_contact_conductance` map as in [steady thermal contact](thermal3d.md#finite-thermal-contact-between-solids). Each value is a constant conductance per unit area in W/(m² K) on two matching, separately numbered faces. Initial temperatures may differ across the interface. The bodies may be externally insulated because their heat capacities determine the time evolution. A zero coefficient insulates the contact.

`contact_heat_rate[i]` gives the nodal contact rates in watts at `time[i+1]`, positive out of each body. Opposing rates cancel in the combined energy balance. To find the energy crossing from a heater into the substrate for a pulse with a single contact on the heater, sum the heater-side rates and multiply by each interval duration.

```python
import numpy as np

dt = np.diff(result.time)
power_to_substrate = result.contact_heat_rate[:, mesh.boundary["heater_z0"]].sum(axis=1)
energy_to_substrate = np.dot(dt, power_to_substrate)  # J
```

The rate history has shape (S−1, N) and is read-only. Omitting the contact map gives `None`. The [pulsed heater example](../../../examples/galerkin/transient_thermal_contact_3d.py) uses the Joule solver and reads these fields from `result.heat`.

On the example's 2,304 tetrahedra, a 1 V pulse supplies 2 W for 1 s. With a contact area of 80 mm², conductance of 5,000 W/(m² K) and a base held at 300 K, the heater and substrate faces reach 306.386 K and 301.462 K at switch-off using a 1/128 s step. Electrical input then drops to zero. During the next second 0.4163 J crosses from the heater into the substrate. A 1/32 s step gives 0.4135 J for the same interval.
