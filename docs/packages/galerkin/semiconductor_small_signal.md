# 2D semiconductor drift–diffusion: small-signal AC analysis

**English** | [한국어](../../locales/ko/pages/packages/galerkin/semiconductor_small_signal.md)

`solve_drift_diffusion(..., frequency=f)` linearises each converged bias point of the
[steady drift–diffusion solver](semiconductor.md) and returns the small-signal admittance matrix of its contacts,
per metre of depth.

## Convention

Complex values are in `exp(-i omega t)`, as everywhere in galerkin:

`Y(omega) = G - i omega C`, so a capacitance is positive when `Im Y_kk < 0`.

In the engineering convention `exp(+j omega t)` the same admittance is `Y_eng = conj(Y) = G + j omega C`. Take the
complex conjugate to compare with a circuit simulator or DEVSIM. `Y[i, j]` is the current entering the device
through contact `i` per volt of a small-signal voltage on contact `j`, all other contacts held at their DC values.

## Equations

At a converged bias point the system is `(J + s M) x = b v`, with `s = -i omega`.
- `J` is the steady Newton Jacobian in `(psi, delta_n, delta_p)` (in `V_T` units).
- `M` is the derivative of the lumped box charges `e V_i n_i` and `e V_i p_i`, including their `psi` columns, with
  the same box volumes as Poisson.
- `ref` stays at its DC value.
- A small-signal voltage `v` (volts) on an ohmic contact sets `psi = delta_n = delta_p = v / V_T` on its nodes. On a
  gate it sets `psi = v / V_T`.

The terminal current is `I_k = I_cond,k - i omega Q_k`.
- `I_cond,k` is the linearised carrier residual summed over the contact's nodes.
- `Q_k` is the electrode charge: the Poisson residual summed over those nodes, by Gauss's law on their boxes.

How it is computed:
- One factorisation per frequency serves every contact. Rows are equilibrated by the modulus of the complex row.
- A rigid shift of every unknown is an exact null vector of `J` and `M`, so each row of `Y` sums to zero. An ohmic
  contact's diagonal entry is taken as minus the sum of its row's other entries. That avoids the cancellation of its
  own linearised fluxes, which matters for reverse currents far below the majority-carrier flow. A gate's diagonal
  is read directly.
- The quasi-static limit `Y = G - i omega C + O(omega^2)` comes from two real solves: `J x0 = b` and
  `J x1 = -M x0`.

## Inputs

| Argument | Meaning |
|---|---|
| `frequency` | small-signal frequency `f` (Hz), one positive value or a sequence; None (the default) runs no analysis |
| `small_signal_contacts` | the contacts whose voltage gives the admittance's columns; None is every contact |
| `find_corner_frequency` | True also searches each such contact's corner frequency |

Text, live (JAX or PyTorch) values, non-positive or non-finite frequencies, and unknown or repeated contacts are
refused by name. A bias point that does not converge raises `DriftDiffusionConvergenceError` before any
small-signal analysis.

## Results

Each `DriftDiffusionResult` (the equilibrium included) carries `small_signal`, a `SmallSignalResult`:

| Field | Unit | Meaning |
|---|---|---|
| `frequency`, `angular_frequency` | Hz, rad/s | the requested frequencies, `omega = 2 pi f` |
| `contacts`, `driven_contacts` | — | row and column order |
| `admittance_per_depth` | S/m | `Y[f, i, j]`, complex |
| `admittance_rounding_scale_per_depth` | S/m | the rounding scale of `Re Y` in the real part and of `Im Y` in the imaginary part |
| `small_signal_conductance_per_depth`, `capacitance_per_depth` | S/m, F/m | `Re Y` and `-Im Y / omega` |
| `quasi_static_conductance_per_depth`, `quasi_static_capacitance_per_depth` | S/m, F/m | the `omega -> 0` limit |
| `weighted_admittance_per_depth`, `weighted_admittance_rounding_scale_per_depth` | S/m | a weighted-residual cross-check of each entry |
| `corner_frequency`, `corner_frequencies`, `corner_count` | Hz, Hz, — | with `find_corner_frequency`, per driven contact |

The rounding scale is `64 eps` times the summed magnitudes of the contact's flux and displacement terms, plus the
contact's share of the linear solve's residual.

The corner frequency is where `-Im Y_kk = Re Y_kk`, in the bracket [1 Hz, 1e13 Hz]. The search uses a logarithmic
grid of 20 points per decade, and each sign change is refined by bisection to a relative 1e-9. `corner_frequency` is
the lowest crossing or None, and `corner_count` is the number found. Crossings closer together than one grid step
(a factor 1.122) can be missed. It is not a transistor's `f_T`.

## Limits

- **Strong inversion is not covered.** The steady solve does not converge there (see the
  [semiconductor page](semiconductor.md#limits)).
- **High frequencies.** Above about 1e12 rad/s, quasi-static drift–diffusion is a property of the model, not of
  silicon.
- **Reverse-bias rounding scale.** The reported rounding scale of a reverse current can exceed the current itself.
  The scale counts the linear solve's residual in the majority-carrier rows. At -1 V on the long diode below, the
  conductance agrees with the DC derivative to 1.2e-6 while its scale is larger than the value.
- **Not covered:** interface traps and oxide charge, Fermi–Dirac statistics, Schottky contacts, tunnelling,
  transistor `f_T` and `f_max`, noise, large-signal and harmonic analysis.

## Validation

The gates S1–S15 and injections SJ1–SJ8 were registered before the code. Amendment 1 (before the code) added:
- the corner frequency and its bracket;
- the cost gate against one complex factorisation;
- Richardson differences for S4a at -1 V;
- one contact convention, and hertz as the input;
- skipping entries under the rounding scale in S3;
- injection SJ9.

Two choices were made after the first S4a and S8 measurements (*post hoc*):
- the quasi-static solves use the same row equilibration as the AC solve;
- ohmic diagonals come from the row sums.

Material numbers are test inputs ("silicon-like").

| Id | Case | Gate | Measured |
|---|---|---|---|
| S1 | Uniform n bar, 0.01 and 1 V, `omega / omega_d` = 1e-3, 1, 1e3 | `Y = (sigma - i omega eps) H / L` within 1e-10; corner at `sigma / (2 pi eps)` within 1e-8 | 1.7e-14 to 3.4e-12; corner within 1e-8, one crossing: met |
| S2 | Row and column sums | within 1e-12 of max abs Y plus the rounding scales | met |
| S3 | Three-contact diode at 0 V, 15 frequencies 1e2–1e14 rad/s | `Y = Y^T` within 1e-10; Hermitian part >= -1e-12; `Re Y_kk` not decreasing, `C_kk` not increasing | asymmetry <= 9e-15, Hermitian part >= -8e-14, monotonic; no entry under its rounding scale: met |
| S4a | Long diode, `Re Y(0)` against the DC current's derivative | within 1e-5 | 0.2 and 0.3 V: 2.5e-6: met. **-1 V: not decidable** (the DC currents' rounding scale is 3.6e-9 of the current, above the amendment's 2e-9); the values agree to 1.2e-6 |
| S4b | Reverse-biased junction, `-Im Y / omega` at 1 kHz against `C(0)` | within 1e-6 | about 5e-10: met |
| S4c | MOS strip, 3.9 / 0 at -1, 0, 0.5 V, `C_gg(0)` against the gate charge's derivative | within 1e-5 | met |
| S4d | Reverse-biased junction, 1, 5, 20 V, `C(0)` against the derivative of the p-side charge | within 1e-5 | 3e-9 to 4e-8: met |
| S5 | Depletion capacitance, h = 5, 2.5, 1.25 nm, reverse 0–20 V | within 1e-3 on the finest mesh, order >= 1.8 | 1.3e-5, 5.7e-6, 1.7e-6, 4.8e-7 at 0, 1, 5, 20 V; order 2.00: met (`studies/semiconductor_small_signal_s5.py`, 26 minutes) |
| S5r | S5 reduced (*post hoc*, for the time limit): reverse 0, 1, 5 V, h = 10, 5, 2.5 nm | as S5 | 5.2e-5, 2.3e-5, 7.0e-6; order 2.00: met (the slow test, 3 minutes) |
| S6 | Short diode without SRH, `kW coth kW` | Re ratio within 5e-3, Im difference within 1e-2, `Re Y(0)` within 1e-2 | 8.7e-4, 1.3e-3, 9.4e-4: met |
| S7 | Long diode with a layer without SRH, layered closed form | as S6 | 1.4e-3, 1.0e-3, 2e-4: met |
| S8 | MOS low-frequency C–V against the first integral, three levels | within 1e-3 on the finest level, falling | met in five cases (1e-6 to 4.4e-4). **Registered, not met:** 3.9 / 0 at -1 V 1.0e-3 and 11.7 / 0 at -1 V 6.6e-3 (strong accumulation), 3.9 / -0.9 at 0 V 2.3e-3, all falling as h^2; 11.7 / -0.9 at 0 V 9.8e-3, not falling |
| S9a, S9b | MOS high-frequency plateau | `C(1e7) / C(1e9)` and `C(1e8) / C(0)` within 1e-4 (rad/s) | <= 1.9e-5 and <= 1.9e-7: met |
| S9c | Weak inversion, `C(0) - C(1e8)` against the frozen-electron-number reference (Brews), by quadrature on the first-integral profile | within 5e-2 of the difference | 8.07e-6 against 8.01e-6 of C: 7.4e-3: met |
| S10 | Stored DEVSIM small-signal record | within 1e-6 | reference not run (DEVSIM's environment is not set up here); the closed forms and the solver's own DC derivatives stand as the comparisons |
| S11 | Weighted-residual estimate | within the larger rounding scale | 4.2e-3 of it: met |
| S12 | Every capacitive case | `C > 0` | met |
| S13 | No regression | the steady gates as recorded | met |
| S14 | Refusals | named errors | met |
| S15 | Cost, 20,301-node diode | one AC solve <= 1.5 complex factorisations | 1.18: met |
| SJ1–SJ9 | Injections | each fails its gate | met, except that SJ1 (storage without its `psi` columns) fails S2 and S3 but **not S4c, registered, not met**: a gate's quasi-static capacitance does not involve the storage |

**Causes and next steps.**
- S8: strong accumulation and the onset of inversion need finer cells at the interface, as G10 at -1 V. The error
  falls as h^2 except nearest strong inversion. A graded interface mesh is the next step.
- S4a at -1 V: the DC current's rounding scale is the limit of the decision, not the agreement.

Tests: `tests/galerkin/test_semiconductor_small_signal.py` (S4d, S5r and S15 are slow).
