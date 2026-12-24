# 2D transient eddy currents (time domain)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/transient_eddy_current.md)

`galerkin.transient_eddy_current` solves eddy currents in the time domain on conforming P1 triangles, in SI units: the
planar longitudinal vector potential `A_z(x, y)` per metre of depth, as the time-harmonic
[planar eddy-current solver](eddy_current.md), and the axisymmetric hoop potential `A_phi(r, z)` over the full
revolution, as the time-harmonic [axisymmetric solver](eddy_current_axisymmetric.md). Use it for switching transients,
pulses and non-sinusoidal waveforms; for a single frequency the time-harmonic solvers are cheaper. As a document:
[`em.transient_eddy2d`](../simcase/em_transient_eddy2d.md). In 3D:
[3D transient eddy currents](transient_eddy_current_3d.md).

```python
from galerkin.transient_eddy_current import solve_transient_eddy_current, solve_transient_axisymmetric_eddy_current
```

## Formulation

Planar, per metre of depth:

```text
-div((1/mu) grad A) + sigma dA/dt = sigma e_k(t)     in conductor k,
-div((1/mu) grad A)               = 0                outside the conductors.
```

Each conductor has one longitudinal electric field `e_k(t)` (V/m, the voltage drop per metre). Either its net current
`I_k = int_k sigma (e_k - dA/dt) dS` is prescribed (`current`), and `e_k` is solved for, or `e_k` itself is given
(`electric_field`). `B = (dA/dy, -dA/dx)`.

Axisymmetric, over the full revolution:

```text
curl((1/mu) curl(A e_phi)) + sigma dA/dt e_phi = J_s(t) e_phi.
```

Conducting bodies are solid bodies of revolution without a cut (`E_phi = -dA/dt`, induced currents only). Sources
are stranded coils of `N` turns over a cross-section `S` (`J_s = N I / S`), each driven by its current
(`current`) or by a terminal voltage (`electric_potential`) through its winding resistance (`resistance`):
`V_k = R_k I_k + dPsi_k/dt`, `Psi_k = int_k (N_k/S_k) A 2 pi r dS`. `A_phi = 0` on the axis; the `A/r` terms and the
weighted mass are integrated exactly as in [magnetostatics](magnetostatics.md).

**Time integration.** A uniform grid, starting from rest (`A = 0` at `time[0]`; every source and wall value acts from
the first step). `time_integration="bdf2"` (the default): one backward-Euler step, then BDF2,
`(3 A^{n+1} - 4 A^n + A^{n-1}) / (2 dt)`; `"backward_euler"` is first order. Each step is one coupled linear system for
`A` and the circuit unknowns (the fields `e_k` of current-driven conductors, the currents of voltage-driven coils);
each distinct step coefficient is factorized once (sparse LU), so a run costs at most two factorizations. `dA/dt` in
the currents, losses and coil voltages is the scheme's own difference quotient. A step whose solution is not finite
is refused.

Displacement current is absent; `mu_r` and `sigma` are real, linear and constant per region.

## Inputs

| Argument | Planar | Axisymmetric |
|---|---|---|
| `time` | `(S+1,)` instants in s, strictly increasing and uniform ([time grid](#time-grid)) | same |
| `electrical_conductivity`, `relative_permeability` | as in `solve_eddy_current` | as in `solve_axisymmetric_eddy_current` |
| conductors / `coils` | `conductors` as in `solve_eddy_current` | `coils` as in `solve_axisymmetric_eddy_current` (may be empty) |
| `current` | `{conductor: A}`, a number or a callback `t -> A` | `{coil: A}`, likewise |
| `electric_field` / `electric_potential` | `{conductor: V/m}`, the longitudinal field | `{coil: V}`, the terminal voltage |
| `resistance` | — | `{coil: Ohm > 0}`: required for a voltage-driven coil, optional otherwise |
| `prescribed_magnetic_vector_potential` | flux walls `{tag: Wb/m}`, a number or a callback `(x, y, t)`; required | `{tag: Wb/m}` on boundaries with `r > 0`, a number or a callback `(r, z, t)` |
| `time_integration` | `"bdf2"` (default) or `"backward_euler"` | same |

A conductor or coil given neither a current nor a voltage carries 0 A; none may be given both.

### Time grid

The solvers with a fixed step share one test of the grid: this one, the [3D](transient_eddy_current_3d.md),
[rotating-machine](rotating_machine.md), [circuit](circuit_eddy_current.md), [level-set](level_set.md),
[solid-dynamics](fsi.md), porous-media ([flow](porous_flow.md) and [poroelasticity](poroelasticity.md) under BDF2)
and transient Navier–Stokes ([2D](transient_navier_stokes.md),
[3D](transient_navier_stokes3d.md)) solvers. Steps equal to 1e-12 of the
first are uniform. A long grid from `numpy.linspace` or `numpy.arange` misses that from about 8,000 steps on, only
because its instants are rounded. It is accepted when every step is within `4 eps max|t|` of the mean step and within
1e-9 of a step. The step used is `time[1] - time[0]`.

Still refused are uneven grids, instants in single precision or in short decimal text, and long grids that start far
from 0, where rounding alone exceeds 1e-9 of a step (`eps max|t|` above about 2e-10 of a step). Start such a run at 0.

## Results

Arrays are read-only; `.units` maps each field to its SI unit; index 0 is the rest state at `time[0]`.

- Planar `TransientEddyCurrentResult`: `time`; `magnetic_vector_potential` `(S+1, N)` Wb/m;
  `magnetic_flux_density` `(S+1, M, 2)` T per element; `current_density` `(S+1, M)` the element mean of
  `J = sigma (e_k - dA/dt)` in A/m²; `current` and `electric_field` `{conductor: (S+1,)}` in A and V/m;
  `joule_power_per_depth` `(S+1,)` the instantaneous loss `int J²/sigma` in W/m; `magnetic_energy_per_depth` `(S+1,)`
  `1/2 ∫ν|∇A|²` in J/m, summed element by element.
- Axisymmetric `TransientAxisymmetricEddyCurrentResult`: the same fields per revolution (`joule_power` in W, the
  induced loss only; `magnetic_energy` in J), with `current` and `electric_potential` `{coil: (S+1,)}` in A and V
  (`R I + dPsi/dt`; `dPsi/dt` alone for a current-driven coil without a resistance). `current_density` includes the
  coils' `N I / S`.

Refused: a non-uniform or decreasing time grid, fewer than two instants, an unknown `time_integration`, a planar run
without flux walls (the return conductor `ground` of the time-harmonic solver is not offered), a conductor or coil
with both a current and a voltage, a voltage-driven coil without a positive resistance, conductivity in a coil,
non-finite or text values, and what the time-harmonic solvers refuse.

## Validation

The cases, closed forms and gates were registered before the code. Linux container, one BLAS thread; copper
`sigma = 5.8e7 S/m`, `mu_r = 1`, `D = 1/(mu0 sigma)`, `tau = d²/D`. Tests:
`tests/galerkin/test_transient_eddy_current.py` and `test_transient_eddy_current_steady.py`.

| Id | Case | Gate | Measured |
|---|---|---|---|
| T1 | Planar slab `|x| < d = 0.01 m`, flux step `A(±d) = ∓B₀d`, net current 0, against its Fourier series (4,000 terms) at `0.2 tau`, BDF2 400 steps | max nodal error ≤ 5e-4 of `B₀d` at nx = 32; order 32 → 64 ≥ 1.8 | 2.9e-4, 7.6e-5; order 1.91: met |
| T2 | Its loss per depth against the series at 0.05, 0.1, 0.2 tau (nx = 64) | ≤ 2e-2 | 5.1e-4, 1.7e-4, 1.6e-3: met |
| T3 | A deep slab (`d = 0.04 m`) stepped on one face with `e` held at 0, against `erfc` at 0.001 and 0.002 `tau_d` | ≤ 2e-3 of the step | 5.0e-4, 2.1e-4: met |
| T4 | Axisymmetric cylinder `r < a = 0.01 m`, flux step `A_phi(a) = B₀a/2`, against the `J₁` series (2,000 terms) at 0.2 tau | max nodal error ≤ 1e-3 of `B₀a/2` at n_r = 32; order 32 → 64 ≥ 1.8 | 3.6e-5, 1.4e-5; **order 1.36: registered, not met** |
| T5 | Time orders on T1 (nx = 64), 25 to 200 steps, from differences of successive halvings | BDF2 ≥ 1.8; backward Euler ≥ 0.9 | 2.04; 0.99: met |
| T6 | Two copper bars 4 × 4 mm in a 40 × 40 mm flux-wall box, `I₁ = −I₂ = cos(omega t)`, 2 kHz, ten periods at 200 steps per period: the last period's Fourier coefficient against `solve_eddy_current` | A (L2), `e₁` and mean loss ≤ 2e-3 | 3.6e-5, 2.8e-4, 1.0e-4: met |
| T7 | T6 at 100 and 200 steps per period | differences fall ≥ 3 times | 4.00, 4.00, 3.96: met |
| T8 | A 20-turn coil over a copper plate (axisymmetric), 1 kHz, against `solve_axisymmetric_eddy_current` and `coil_impedance_matrix` | A, coil voltage, mean loss ≤ 2e-3 | 6.2e-5, 3.1e-4, 1.7e-4: met |
| T9 | The coil of T8 in air, 1 V step through 0.1 Ω, against `(V/R)(1 − e^{−Rt/L})` with `L` from `coil_impedance_matrix` at 0 Hz, `tau_L/200` steps | ≤ 1e-4 at 1, 2, 5 `tau_L` | 6.1e-6, 3.3e-7, 1.6e-7: met |
| T10 | T6 driven by its own `e₁(t)`, `e₂(t)` through `electric_field` | recovered currents ≤ 1e-9 of the peak | 1.5e-13: met |
| T11 | Energy balance over the run, `int Σ e I dt − W(T) − int P dt` relative to the input (BDF2, 200 steps per period; the residual is the scheme's numerical dissipation plus the trapezoidal quadrature, nothing else subtracted) | ≤ 1e-2 | T6 −2.9e-4, T8 1.1e-5: met. Backward Euler (reported): 5.2e-2 and 2.2e-1 |
| T12 | Injected faults: no mass term; BDF2 coefficient 1.45; current constraint sign flipped; coil resistance ignored | each detected | refused as not finite; order −6.2; error 1.0; error 4.0: all detected |
| T13 | Identical bytes in one process and in a fresh process | identical | met |
| T14 | Refusals: non-uniform, too short or decreasing time; an unknown scheme; no return path; both drives on one conductor; unknown names; non-finite or non-numeric values; text; a voltage-driven coil without a resistance > 0; a conductivity on a coil | named errors | 14 cases: met |
| T15 | Zero sources and walls stay at exactly zero | 0 | met |
| T16 | T6's bars with a constant 1 A after 20 ms, against `solve_eddy_current` at 0 Hz | ≤ 1e-6 | 1.1e-14 (A), 2.5e-14 (`e`): met |

**T4, the cylinder order.** The error is small (3.6e-5 against the gate 1e-3) but falls more slowly than `h²`, and
more slowly still on finer meshes. With 1,600 steps the maximum over all nodes is 1.29e-4, 3.52e-5, 1.40e-5, 6.52e-6
at n_r = 16, 32, 64, 128 (orders 1.87, 1.33, 1.10). It sits at r ≈ 0.63a–0.69a on the two coarse meshes and next to
the axis (r ≈ 0.11a–0.13a) on the two fine ones. Away from the axis (r ≥ a/4) the maximum is 1.29e-4, 3.52e-5,
1.20e-5, 5.66e-6, so the slow order is not confined to the axis. The time step is not the cause (the same values to
three digits with 400, 1,600 and 6,400 steps), and the steady state `A_phi = B₀ r/2` is reproduced to 9e-16. This
diagnosis was made after the result (*post hoc*); the cause of the slow order is not determined. The tests assert
the met clauses and record the order; the assertion of the order is kept outside the test suite.

## Limits

- P1 triangles only; uniform time steps; the run starts from rest.
- Planar runs need flux walls; the return conductor `ground` of the time-harmonic solver is not offered yet.
- No nonlinear (saturating) materials or motion, and one winding resistance per coil at most; circuits with inductors,
  capacitors and several sources are in [circuits coupled to 2D transient eddy currents](circuit_eddy_current.md).
  Winding losses are not part of `joule_power`.
- The axisymmetric maximum nodal error converges more slowly than second order, between orders 1.1 and 1.9 on the
  meshes tried (T4).
- Backward Euler is strongly dissipative at the step sizes that suit BDF2 (T11).
- **A current step into a coil gives an impulse in its terminal voltage,** which grows as `1/dt`. With BDF2 a false impulse
  of the opposite sign follows in the second step. In units of the exact impulse over one step (`L I/dt`) the induced voltage is 1 and −0.5 after a step at `time[0]`, constant currents included, and 1.5 and −0.5 after a later one; backward
  Euler gives 1 and 0. The flux linkage is right in both. Voltage times current of the second step has the wrong sign, and after a
  step at `time[0]` the voltage summed over the steps gives half of the linkage. A solid conductor's `electric_field` shows the same:
  −0.42 of the first step's value in the second, against +0.05 with backward Euler (T6's bars, 1 µs steps). Use `"backward_euler"`
  for such drives or ramp the current over several steps.
