# 3D thermoelectric cooling and generation

**English** | [한국어](../../locales/ko/pages/packages/galerkin/thermoelectric3d.md)

`galerkin.thermoelectric3d` couples steady DC conduction and heat conduction in both directions on a metre-based
`Mesh3D` of P1 tetrahedra. It gives the temperature, potential, terminal currents and voltages, and the heat drawn
from each side of a thermoelectric cooler or generator.

```python
import numpy as np
from galerkin import box_mesh
from galerkin.thermoelectric3d import solve_steady_thermoelectric_3d

mesh = box_mesh(1.6e-3, 0.4e-3, 0.4e-3, 16, 4, 4)            # one leg along x; its end faces are "x0" and "x1"
held = {int(n): T for tag, T in (("x0", 280.0), ("x1", 300.0)) for n in np.unique(mesh.tagged_faces[tag])}
result = solve_steady_thermoelectric_3d(
    mesh, electrical_conductivity=1e5, thermal_conductivity=1.5, seebeck_coefficient=2e-4,
    prescribed_temperature=held, initial_temperature=300.0,
    prescribed_electric_potential={"x1": 0.0}, inward_current={"x0": 0.5})
print(result.reaction_heat_rate_on("x0"))    # 0.0125 W drawn from the cold side
print(result.inward_electric_power)          # 0.027 W supplied
```

Both are the closed form of a leg with constant properties: S T_c I − I²R/2 − K ΔT and I²R + S ΔT I, with R = L/(σA) and
K = kA/L. [`thermoelectric_cooler_3d.py`](../../../examples/galerkin/thermoelectric_cooler_3d.py)
puts the leg between copper plates. JSON documents of the same solve:
[`thermoelectric.steady3d` and `thermoelectric.transient3d`](../simcase/thermoelectric3d.md).

## Equations

    J = −σ (∇V + S ∇T),   q = −k ∇T + S T J,   ∇·J = 0,   ∇·q = −J·∇V

S is the Seebeck coefficient and T the absolute temperature. The term S T J contains the Peltier heat of a junction
(a jump of S) and the Thomson heat (T dS/dT along the current); neither is added again. The heat flux q includes S T J.
Leads outside the body have S = 0, so the heat at a terminal includes the Peltier heat of its contact with the lead.

## Inputs

Every quantity is a keyword-only SI number; a `str` raises `TypeError`.

- **Materials.** `electrical_conductivity` (S/m), `thermal_conductivity` (W/(m K)) and `seebeck_coefficient` (V/K, of
  either sign). Each is a constant, a model of the temperature (`ConductivityModel`, `ThermalConductivityModel`,
  `SeebeckModel`), or `{region name: either}`. A model is evaluated at each tetrahedron's mean nodal temperature, and
  every node must lie in its range. No material values ship with this solver.
- **Temperatures are absolute (K).** A value ≤ 0 is refused. A positive value in degrees Celsius cannot be recognized:
  25 is read as 25 K.
- **Heat.** `prescribed_temperature` maps exterior nodes (their numbers, not a face tag) to K, `convection` maps face tags to (h, ambient K), and
  `inward_heat_flux` maps face tags to the total normal heat flux entering, its Peltier part included. Other faces pass
  no heat. A terminal without a thermal condition is an insulated end.
- **Terminals** are exterior face tags, each an equipotential: `prescribed_electric_potential` `{tag: V}`,
  `inward_current` `{tag: total A}` (positive enters the body), and `external_resistor` `{(tag, tag): ohm}`, one
  resistor outside the body. Other faces are insulated.
- **Contacts** (`electrical_contact_conductance`, `thermal_contact_conductance`): see [below](#contact-resistance).
- **References.** Each connected part needs a prescribed potential (the resistor and electrical contacts connect parts)
  and a prescribed temperature or convection (thermal contacts connect parts). A part that floats is refused before the solve, named by its regions and terminals.
  Currents alone, or a resistor alone, do not set the potential.
- `initial_temperature` (K) is required. When several steady states exist, it selects the branch.

## Contact resistance

Bodies that touch with their own nodes exchange nothing until a contact joins them. Both inputs map pairs of face tags to
a conductance per area, with the mesh requirements of the [thermal contact](thermal3d.md#finite-thermal-contact-between-solids)
of the heat solve: `electrical_contact_conductance` g in S/m² (the inverse of the specific contact resistance; 1e-9 Ω m²
is 1e9 S/m²) and `thermal_contact_conductance` h in W/(m² K). For a perfect bond, share the nodes instead.

A contact is a layer of zero thickness with S = 0, the limit of a uniform thin layer. With j the current density from
a to b:

    j = g (V_a − V_b)
    total heat leaving a  = h (T_a − T_b) − j²/(2g)
    total heat entering b = h (T_a − T_b) + j²/(2g)

- **Half of the contact's Joule heat j²/g enters each side.**
- The temperature jumps, and each material's Peltier heat uses the temperature of its own side, S_a T_a j and S_b T_b j.
- The two inputs are independent. A pair with only g passes current and no conducted heat, and its Joule heat still
  enters both sides. A pair with only h passes no current. A conductance of 0 separates the bodies.
- Refused: a negative or infinite value, faces that do not match, a face in two pairs of one input, and a contact face
  that is also a terminal or carries convection or a heat flux.

The result adds `contact_heat_rate` (N,) (total heat leaving each side), `contact_current` (from the first tag of the
pair to the second) and `contact_joule_power`.

## Iteration and failure

Newton's method solves for V and T together, with one sparse direct solve of twice the nodes per step. A step is halved
until the residual falls, or the correction that it still asks for does, and every temperature stays positive and inside
the material ranges. The second test is for a body beside a much better conductor, such as a cooler with an insulated
metal plate: there a step can raise the residual although it all but solves the problem. The solve returns only
when the full step changes no temperature by more than `temperature_tolerance` (default 1e-9 of the largest
temperature), every free residual is at most 1e-10 of its row's absolute terms, and the energy balance

    heat entering through every boundary + Σ V I over the terminals = 0

holds to 1e-10 of the sum of the absolute rates; the two last tests allow for rounding, as the heat solves do.

Otherwise it raises `ThermoelectricConvergenceError` with `history` and `last_temperature`, never an intermediate state
as a result. That covers currents with no steady state: thermal runaway, and currents whose only solution has a
temperature below 0 K.

The error does not prove that no steady state exists. Far from the start, a solve can reach the default
`iteration_limit` of 50 although a solution exists; it then stops with the same error, not with a wrong answer. The
validation leg with an insulated end does so at −0.74 A and at 100 A (closed forms 36,190 K and 24,816 K), and solves
with a limit of 1000 in 72 and 62 steps. Raise the limit or start from a closer temperature.

## Result

`SteadyThermoelectric3DResult` holds the nodal potential and temperature, current density and heat flux per
tetrahedron, terminal potentials and currents, `reaction_heat_rate` (heat entering at each prescribed node, with
`reaction_heat_rate_on(tags)` for the sum over faces), the convective and prescribed boundary rates,
`inward_electric_power` (negative for a generator), `resistor_power`, the energy imbalance and the Newton records.
`.units` gives the unit of each field.

## Transients

`galerkin.transient_thermoelectric3d.solve_transient_thermoelectric_3d` takes the inputs above and adds
`volumetric_heat_capacity` c (J/(m³ K), a positive constant or `{region name: constant}`) and `time` (s, at least two
increasing values). `initial_temperature` is the state at `time[0]` and must equal the prescribed temperatures on their
nodes. It solves

    c ∂T/∂t + ∇·q = −J·∇V,   ∇·J = 0

by backward Euler, one Newton solve per interval, accepted by the steady criteria with the stored heat in the energy
balance. A potential or a current may be a callback of the time, sampled once per interval at its middle: put every
switching time in `time`. A body needs no temperature reference, because it stores heat.
`TransientThermoelectric3DResult` holds temperatures at every time and potentials, currents and rates at the end of every
interval. An interval without a solution raises `ThermoelectricStepError` with `time_index`, `time` and
`completed_temperature`, the temperatures of the earlier times; there is no result.

**Step size.** The method is first order in the step, and a long step hides part of a supercooling pulse. For the pulse
of U2 below, whose lowest temperature is 15.5 K under the steady one and comes after 0.02 τ (τ = c L²/k), the lowest
temperature was too high by 0.33 K with 10 steps up to it, 0.17 K with 20 and 0.083 K with 40. Take at least 20 steps up
to the event of interest, and halve the step to see what is left.

**Quasi-static potential.** The potential follows the currents at once. Charge relaxation (about ε/σ) and induction (about
μ₀ σ a² across a conductor of width a) are left out. With ε = 100 ε₀ and σ = 1e5 S/m the first is 9e-15 s; the second is
3e-7 s over 1.6 mm of the leg and 1e-5 s over 0.4 mm of copper. Use steps well above these times, 1e-4 s or more here.

## Limits

Isotropic, P1 tetrahedra, NumPy only. Not covered: temperature-dependent heat capacity, automatic step size and
higher-order time integration, contacts that depend on temperature or
pressure or have a Seebeck coefficient of their own, contacts between meshes that do not match, radiation, magnetic fields (Nernst, Hall), circuits beyond one resistor, 2D and axisymmetric models
and Studio.

**Very unequal conductors.** Where one material conducts electricity more than about a million times better than another,
the solve can stop at the first step with "singular or ill-conditioned Newton system" although an answer exists. Up to a hundred
thousand times, none of the random coolers and bars of these measurements did; at ten million, 29 of 52 did. Give the plate a smaller
conductivity: at a thousand times the leg's, a plate no longer than the leg adds a thousandth of its resistance.

**Refine where a cooled face meets an electrode.** The heat flux varies sharply there. On a 1.6 × 0.8 × 0.8 mm block
with 0.1 mm cells and two sides cooled at 2000 W/(m² K), nodal temperatures near that edge were wrong by up to 1.3 K
and the heat rate at the cold electrode by 1.6 %. With 0.05 mm cells these were 0.44 K and 0.4 %. The energy balance
holds on both meshes and does not show this error: compare two meshes.

## Validation

The gates were registered before the solver ran. The constants (σ 1e5 S/m, k 1.5 W/(m K), S 2e-4 V/K) are illustrative.
Bars are 1.6 × 0.4 × 0.4 mm with 8, 16 and 32 cells along the length, and orders use the last two meshes (gate 1.8).
Errors are those of the finest mesh. The registration did not fix the cells across the bar. The table refines them with
the length (2, 4, 8), chosen **post hoc** after two fixed cells gave an order near 1. The gates of the convection and
flux ends, the block, 10 A and −0.8 A, G side by side and the voltage unit were set later, before those cases ran.

| Id | Case and independent reference | Gate | Measured |
|---|---|---|---|
| A | One leg, 280/320 K, 0, 0.5 and 1 A: closed-form heat rates and voltage | 1e-3 | rounding (2e-16 W at most) |
| T1 | One leg, 0.3 A, its cold end cooled by convection (2000 W/(m² K), 290 K) or heated by 2e4 W/m²: closed-form end temperature | 0.05 K, hot heat rate 1e-3, L2 order 1.8 | 0.011 and 0.012 K; 4.8e-8; 1.97 and 1.95 |
| T2 | Two materials side by side with cooled sides, current and temperature gradient not parallel: scikit-fem P2 on 16 × 8 × 8 cells; 4, 8 and 16 cells | potential 1e-2 of the voltage, current and heat rates 1e-2, temperature 0.3 K, orders 1.8 | potential 7.7e-3, current 1e-14, hot heat rate 5.1e-3; the others below |
| B | Largest temperature difference, Z Tc²/2, insulated cold end at 229.6693 K | 0.05 K | 0.029 K |
| C | Constant Thomson coefficient 3e-4 V/K, ±1 A: exponential solution | 0.1 K, order 1.8 | 0.052 K, order 1.99 |
| D | Spherical sector, σ(T), k(T) and S(T), 0 and ±600 A/m: exact reduction to an ordinary differential equation; 4, 8 and 16 cells | heat rates and voltage 1e-2, temperature 0.3 K | heat rates 1.0e-3, order 1.99; voltage 4.5e-4, order 1.98; temperature 0.13 K |
| E | Two materials in series, ±0.3 A: junction Peltier heat, closed form | junction 0.05 K, heat rates 1e-3 | 0.0052 K; 6.6e-7 |
| L | Generator, 500/300 K, external resistor of 0.5, 1 and 2 times the leg's resistance: current, power, efficiency | 1e-3 | 5e-15 |
| M | Leg between copper plates (σ 600 times, k 250 times the leg's), 280/320 K, 0 and ±0.5 A: closed form | junction 0.05 K, heat rates 1e-3 | 2.1e-4 K; 6.6e-9 |
| N1 | No positive temperature: two materials at 3 A (−6300 K) and an insulated end at −0.8 A (about −7700 K) | an error | an error |
| N3 | The same insulated end at 10 A: large, and a solution, 2346.5 K | 1e-2 | 1.3e-3 |
| N2 | Thermal runaway (Frank-Kamenetskii slab): δ = 0.5 and 0.8 against the closed form; δ = 1 has no steady state | peak 0.1 K; an error | 0.012 K at 0.5; an error at 1 |
| G | Onsager reciprocity, T ∂I/∂T = ∂Q/∂V, in an unsymmetric block of two materials, in series and side by side | 1e-6 | met; 9.7e-11 in series |
| I | The same discrete equations assembled by scikit-fem with its own iteration: the sector of D, and the block of T2 (post hoc) | 1e-8 | 4.5e-14 (V), 2.7e-15 (T); block met |
| J | Length unit 1e-9 to 1e3 m; σ and k together 1e-6 and 1e6 times; voltage unit 1e-6 and 1e6 times | 1e-9 | met; 9e-15 for the length |
| K | Jacobian against central differences; last order of Newton | 1e-7; 1.8 | met; 2.2 |

A and L have no discretization error on these meshes: they check signs and terms, not accuracy. Two more checks say
nothing about accuracy. The energy balance (F, gate 1e-10, measured 9e-16) is an identity of the discrete
equations, and at S = 0 the solver reproduces the [Joule heating solve](steady_joule_heat3d.md) (H, 1e-7 K and 1e-9).

### Contact resistance

Gates registered before these cases ran. The bar of E with a contact in the middle, g = 1e8 S/m² and h = 5e3 W/(m² K)
unless given; 8, 16 and 32 cells along the length.

| Id | Case and independent reference | Gate | Measured |
|---|---|---|---|
| C1 | ±0.3 A, and 0 A with 300/340 K: closed form of three layers in series; jumps of 10.1, 5.9 and 8 K | contact faces 0.1 K, heat rates and voltage 1e-3, L2 order 1.8 | 0.017 K, 3.0e-9, 2.01 |
| C2 | Insulated copper plate on the leg at its best current, h = 5e4: 260.16 K instead of 229.67 K without the contact | 0.1 K | 0.004 K |
| C3 | g = 1e12, h = 1e9 against the closed form and the bonded mesh | 0.1 K; 1e-3 K from the bond | 0.016 K; 7.5e-4 K |
| C4 | A real layer of thickness L/40 and L/80 in the solver without contacts | 0.1 K | 0.015 K with 8 cells through the layer |
| C9 | A patch contact with 3D spreading: the same discrete equations assembled by scikit-fem | 1e-8 | 5.4e-14 |
| C10 | Electrical contact alone, ±0.3 A: closed form | 0.1 K, 1e-3 | 0.021 K, 1.5e-9 |
| C11 | Four wrong copies: Joule heat on one side only, no Joule heat, Peltier heat at the mean temperature, at one side's temperature | each detected | the first is wrong by 1.8 and 2.1 K; the energy balance refuses the others |

The registration did not say how many cells go through the layer of C4. Two cells gave 0.110 and 0.113 K, over the gate;
that layered solve is itself 0.16 K off the closed form, and eight cells were chosen **post hoc**. The order of the
largest nodal error at the contact is 1.63, reported without a gate. The results also hold to 1e-9 in units of length
from 1e-9 to 1e3 m and of voltage 1e-6 and 1e6 times. With no current, the solver reproduces the heat solve's contact to
1e-9, which is no evidence of accuracy.

### Transients

Gates registered before these cases ran. The leg of A with c = 1.2e6 J/(m³ K), so τ = 2.048 s.

| Id | Case and independent reference | Gate | Measured |
|---|---|---|---|
| U1 | 0.45934 A switched on, insulated cold end: eigenfunction series at 0.02, 0.1, 0.5 and 2 τ; 32 cells, 100 steps to each time from the one before | largest nodal error 0.3 K | 0.16, 0.10, 0.095, 0.031 K |
| U1 | L2 order in space at 0.5 τ against the same steps in one dimension; 8, 16 and 32 cells | 1.8 | 1.96 |
| U2 | 2.5 times that current for 0.2 τ from the steady state: one-dimensional finite volumes, lowest 214.212 K at 0.0198 τ; 32 cells, 400 steps | 0.5 K, 0.002 τ | 0.10 K, 0.0002 τ |
| U3 | The same pulse with σ(T), k(T) and S(T) of D: lowest 213.117 K at 0.0319 τ | 0.5 K, 0.003 τ | 0.076 K, 0.0001 τ |
| U7 | One interval of the cooled block, current and temperature gradient not parallel: the same discrete equations assembled by scikit-fem | 1e-8 | 1.6e-12 |
| U8 | Length 1e-9 to 1e3 m with time as its square; 1e3 times the capacity and the time | 1e-9 | met |
| U9 | Thermal runaway in time | an error naming the interval | an error |

Which error remains, in K. Each column of the pulse is the excess of its lowest temperature; the error in time is that of
a one-dimensional solve with the same steps.

| Cells, steps | U1 cold end at 0.02 τ: total | of it in space | Pulse: total | in time | in space |
|---|---|---|---|---|---|
| 8, 100 | 0.380 | 0.344 | 0.635 | 0.330 | 0.305 |
| 16, 100 | 0.124 | 0.088 | 0.413 | 0.330 | 0.083 |
| 16, 200 | – | – | 0.246 | 0.166 | 0.080 |
| 16, 400 | – | – | 0.162 | 0.083 | 0.079 |
| 32, 100 | 0.058 | 0.022 | – | – | – |
| 32, 400 | – | – | 0.103 | 0.083 | 0.020 |

On 32 cells the time step dominates. Three more checks are no evidence of accuracy: the balance of every interval (1e-10),
the steady state after 20 τ (1e-6 K) and the Joule heating solve at S = 0 (1e-9).

### Registered and not met

- **Order of the largest nodal temperature error (B, D, E, M), gate 1.8: registered, not met.** 1.66 (B), 1.61 to 1.64 (D), 1.64 (E) and 1.61 (M). The main-branch heat solver shows the same 1.66 on the same meshes with a uniform source, so the cause is the P1 element at insulated ends, junctions and edges, not the coupling. The norm was missing from the registration; the L2 order was added knowing these results. The L2 errors fall at 1.95 (B), 1.93 to 1.94 (D), 1.96 (E) and 1.93 (M), and one mesh finer the largest errors of B and E fall at 1.72 and 1.71.
- **Peak temperature at δ = 0.8 (N2), gate 0.1 K on 32 cells: registered, not met.** 0.113 K, order 1.96. Post hoc: 0.028 K on 64 cells.

- **Block with cooled sides (T2), 16 × 8 × 8 cells: registered, not met.** Largest nodal temperature difference 1.29 K (gate 0.3 K), cold heat rate 1.6e-2 (gate 1e-2), rms orders 1.45 for the temperature and 1.50 for the potential (gate 1.8); the reference's own change from 8 to 16 cells, 0.024 K, exceeds a fifth of the finest error, 0.083 K. The difference sits on the edge where the two cooled sides approach the hot electrode, where the heat flux varies sharply. Post hoc: against P2 on 24 cells, which moves the 16-cell reference by 0.0016 K rms, the orders on common nodes are 1.73 and 1.84; on 32 × 16 × 16 cells the largest difference is 0.44 K and the cold heat rate 4e-3.
- **Order in time against the series (U1), 32 cells, gate 0.9: registered, not met** at 0.02 and 0.1 τ: 0.69 and 0.87, against 0.99 and 1.07 at 0.5 and 2 τ. The comparison holds the error in space, 0.022 and 0.009 K there, which does not fall with the step. Post hoc: the differences between the runs on one mesh fall at 1.00, 0.99, 0.98 and 1.16.

With two cells across on every mesh, B is 0.072 K, above its gate, and the orders of B, E and M are 1.0: refine across a
leg as well as along it.

The tests hold these items to loose regression guards near the measured values. The guards do not replace the
registered gates; they only fail when a later change makes the results worse.

Tests: `tests/galerkin/test_thermoelectric3d.py`, `tests/galerkin/test_thermoelectric3d_references.py`,
`tests/galerkin/test_thermoelectric3d_contact.py` and `tests/galerkin/test_transient_thermoelectric3d.py`.
