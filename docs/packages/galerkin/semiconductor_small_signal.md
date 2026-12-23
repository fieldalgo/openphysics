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
linear solve's residual carried to the contact's current through its adjoint: `|mu_k|^T |r_j|`, where
`(J + sM)^T mu_k = c_k` and `c_k` is contact k's current functional. That takes one transposed solve with the same
factor, which costs 1.14 times one AC solve on the 20,301-node diode. Before 2026-12-23 the residual was weighted
by the contacts' harmonic weights instead. Those do not follow the current's sensitivity: on a wide-gap diode they
gave 1e-12 S/m against entries that are right to 1e-21, and a gate's row had no residual share at all.

The corner frequency is where `-Im Y_kk = Re Y_kk`, in the bracket [1 Hz, 1e13 Hz]. The search uses a logarithmic
grid of 20 points per decade, and each sign change is refined by bisection to a relative 1e-9. `corner_frequency` is
the lowest crossing or None, and `corner_count` is the number found. Crossings closer together than one grid step
(a factor 1.122) can be missed. It is not a transistor's `f_T`.

A sign change of `-Im Y_kk / Re Y_kk - 1` is a crossing only if both parts of `Y_kk` are above their rounding scales
at the end of its bisection, and the value there is within 1e-6 of 0. Where `Re Y_kk` passes through zero, the ratio
changes sign without a crossing (a pole), and that is not counted. Where a part is below its scale, no decision is
possible, and a `RuntimeWarning` gives the number of such sign changes.

A `RuntimeWarning` also names each driven contact whose `Re Y_kk` is below its rounding scale at a requested
frequency. There the conductance, its sign included, is rounding. One case is a wide gap: a diode with
`ni` = 1e4 m^-3 and 1e22 m^-3 on both sides gives `Re Y_kk` of 1e-21 and 4e-14 S/m on its two contacts, which should
be equal, under scales of about 1e-12 S/m. Before this check, it gave its right contact eight "corners" between 300 Hz
and 7 kHz.

## Limits

- **Strong inversion needs fine interface cells**, as the steady solve does (see the
  [semiconductor page](semiconductor.md#limits)). S8s and S9s are measured on a graded interface layer of
  0.08–0.02 nm cells.
- **High frequencies.** Above about 1e12 rad/s, quasi-static drift–diffusion is a property of the model, not of
  silicon.
- **Rounding scale.** At -1 V on the long diode below, the scale is 4.0e-6 of the conductance. With the harmonic
  weights it was larger than the value, though the value agreed with the DC derivative to 1.2e-6.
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

A second review led to amendment 2, also *post hoc*, with no threshold changed:
- S4a at -1 V removed (the current changes by 1.3e-7 of itself over 2e-4 V, which double precision cannot decide);
- S3 judged per entry, real and imaginary parts apart;
- S10 judged on `Re Y` and `Im Y` apart;
- new gates S8g (a graded mesh at the interface), S9d (the high-frequency capacitance itself), S16 and S17;
- S2 and S3 also on a graded three-contact diode, where SJ3 must fail;
- one gate per injection, and a new injection SJ10.

Amendment 3, written before any run in strong inversion, follows the steady solver's elimination order. The `J + sM`
and quasi-static solves take the same SuperLU options as the Newton step: `MMD_AT_PLUS_A`, diagonal pivots and
`SymmetricMode`, with SciPy's default for an exactly singular factor. It adds S8s, S9s and SJ11, and no threshold
changes. With this order, the wide-gap diode's two contacts give equal `Re Y_kk` (1.2e-21 S/m, where SciPy's default
gave 1e-21 and 4e-14), and its corner search finds no sign change at all. The ni 1e16 diode's two corner frequencies
are now equal (3.6252062 Hz; the right contact gave 3.6252382 Hz before).

Material numbers are test inputs ("silicon-like").

| Id | Case | Gate | Measured |
|---|---|---|---|
| S1 | Uniform n bar, 0.01 and 1 V, `omega / omega_d` = 1e-3, 1, 1e3 | `Y = (sigma - i omega eps) H / L` within 1e-10; corner at `sigma / (2 pi eps)` within 1e-8 | 1.7e-14 to 3.4e-12; corner within 1e-8, one crossing: met |
| S2 | Row and column sums | within 1e-12 of max abs Y plus the rounding scales | met |
| S3 | Three-contact diode at 0 V (third contact on the left side, 0.5–1.0 um above the bottom), 15 frequencies 1e2–1e14 rad/s | per entry, `abs(Re Y_kj - Re Y_jk) <= 1e-10 abs(Re Y_kj)` plus the two rounding scales, and the same for `Im Y`; Hermitian part >= -1e-12; `Re Y_kk` not decreasing, `C_kk` not increasing | worst asymmetry 1.26e-5 of a small real entry, inside its rounding scales; Hermitian part >= -8e-14, monotonic: met. Also met on the graded diode (1.5 um at 0.05 um, then 2.5 um at 0.1 um), with S2 |
| S4a | Long diode, `Re Y(0)` against the DC current's derivative | within 1e-5 | 0.2 and 0.3 V: 2.5e-6: met. -1 V removed in amendment 2; S4d covers reverse bias |
| S4b | Reverse-biased junction, `-Im Y / omega` at 1 kHz against `C(0)` | within 1e-6 | about 5e-10: met |
| S4c | MOS strip, 3.9 / 0 at -1, 0, 0.5 V, `C_gg(0)` against the gate charge's derivative | within 1e-5 | met |
| S4d | Reverse-biased junction, 1, 5, 20 V, `C(0)` against the derivative of the p-side charge | within 1e-5 | 3e-9 to 4e-8: met |
| S5 | Depletion capacitance, h = 5, 2.5, 1.25 nm, reverse 0–20 V | within 1e-3 on the finest mesh, order >= 1.8 | 1.3e-5, 5.7e-6, 1.7e-6, 4.8e-7 at 0, 1, 5, 20 V; order 2.00: met (`studies/semiconductor_small_signal_s5.py`, 26 minutes) |
| S5r | S5 reduced (*post hoc*, for the time limit): reverse 0, 1, 5 V, h = 10, 5, 2.5 nm | as S5 | 5.2e-5, 2.3e-5, 7.0e-6; order 2.00: met (the slow test, 3 minutes) |
| S6 | Short diode without SRH, `kW coth kW` | Re ratio within 5e-3, Im difference within 1e-2, `Re Y(0)` within 1e-2 | 8.7e-4, 1.3e-3, 9.4e-4: met |
| S7 | Long diode with a layer without SRH, layered closed form | as S6 | 1.4e-3, 1.0e-3, 2e-4: met |
| S8 | MOS low-frequency C–V against the first integral, three levels | within 1e-3 on the finest level, falling | met in five cases (1e-6 to 4.4e-4). **Registered, not met:** 3.9 / 0 at -1 V 1.0e-3 and 11.7 / 0 at -1 V 6.6e-3 (strong accumulation), 3.9 / -0.9 at 0 V 2.3e-3, all falling as h^2; 11.7 / -0.9 at 0 V 9.8e-3, not falling. These cells were 0.5 nm against a surface Debye length of 0.8–2 nm |
| S8g | S8's nine cases with a graded 10 nm layer at the interface, h = 0.08, 0.04, 0.02 nm | as S8 | <= 7.4e-4 on the finest level, falling: met |
| S9a, S9b | MOS high-frequency plateau | `C(1e7) / C(1e9)` and `C(1e8) / C(0)` within 1e-4 (rad/s) | <= 1.9e-5 and <= 1.9e-7: met |
| S9c | Weak inversion, `C(0) - C(1e8)` against the frozen-electron-number reference (Brews), by quadrature on the first-integral profile | within 5e-2 of the difference | 8.07e-6 against 8.01e-6 of C: 7.4e-3: met |
| S9d | `C(1e8 rad/s)` against the frozen-number reference, three levels, gate 0 V, phi -0.9 V, eps_ox 11.7 and 3.9 | within 2.5e-3 on the finest level | 11.7: 2.3e-3, 1.1e-3, 3.8e-4; 3.9: 3.1e-4, 8.3e-5, 2.1e-5: met |
| S8s | `C_gg(0)` in strong inversion, gates 1 and 2 V, the four G10 cases on S8g's graded mesh, three levels (amendment 3) | within 1e-3 on the finest level, falling | <= 7.1e-5, falling about 4 times per level: met |
| S9s | Same cases: `C(1e8 rad/s)` against the frozen-number reference; `C(1e7) / C(1e9)` | within 2.5e-3; within 1e-4 | <= 8.4e-6; <= 6.6e-6: met |
| SJ11 | SciPy's default order in the small-signal solves at the S8s points (reported) | — | S9s unchanged. S8s moves with the OpenBLAS kernel (the symmetric order's numbers are the same on both): at 3.9 / -0.9, 1 V, 7.7e-5 then -8.0e-5 with Haswell (not falling: it fails S8s), 8.1e-5 then -8.0e-5 with Sandybridge, about 4 times the symmetric order's at level 2; at 3.9 / 0, 1 V level 1 is -7.0e-3 against 3.8e-5 |
| R1–R3 | The adjoint rounding scale (registered in three lines): R1 the wide-gap diode's two `Re Y_kk` above their scales and equal within them; R2 the new scale at most the old one on every case; R3 a 1e-6 relative error in `x` above every changed entry's scale; cost at most 1.2 times one AC solve | as stated | R1: 1.2e-21 against scales of 8.5e-23: met. **R2: registered, not met.** The gate assumed the adjoint bound never exceeds the harmonic share. It does where `abs(mu)` exceeds the weights: the bar 1.0005 times, the three-contact diode up to 1.50 times, the MOS 1.003 times, and the MOS gate row's old share was 0. R3: met. Cost 1.14: met |
| S10 | Stored DEVSIM small-signal record, 0.6 V, 1 kHz | `Re Y` and `Im Y` each within 1e-6 of itself | reference not run (DEVSIM's environment is not set up here); the closed forms and the solver's own DC derivatives stand as the comparisons |
| S11 | Weighted-residual estimate | within the larger rounding scale | 4.2e-3 of it: met |
| S12 | Every capacitive case | `C > 0` | met |
| S13 | No regression | the steady gates as recorded | met |
| S14 | Refusals | named errors | met |
| S15 | Cost, 20,301-node diode | one AC solve <= 1.5 complex factorisations | 1.18: met |
| S16 | Three-contact diode at 0.3 V, the whole `Re Y(0)` matrix against DC central differences, `dV` = 1e-4 V | each entry within 1e-5 of itself | <= 2.4e-6: met |
| S17 | Partial gate (0.4 um of a 1 um top, 10 nm oxide, p silicon, gate 0.2 V), the gate row of `C(0)` against `dQ_g / dV_j` | within 1e-5 of `C_gg` | <= 2.3e-9: met |
| SJ1–SJ10 | Injections | each fails its gate | met, except: SJ1 (storage without its `psi` columns) fails S2 and S3 but **not S4c, registered, not met**: a gate's quasi-static capacitance does not involve the storage. **SJ8 (`C` from `Im Y / omega` at 1e-12 rad/s): registered, not met.** It does not fail S4b (1.5e-15 off), and with the adjoint scale `Im Y` (4.8e-24 S/m) is above its scale (2.7e-25), so nothing catches it: the value is right with this solver. The harmonic scale had flagged it. SJ9 (local density frozen) fails S9d at 11.7 (1.0e-2 off) but **not at 3.9 (2.1e-4 off), registered, not met**. SJ3 fails S2 or S3 on the graded diode; SJ7 and SJ10 fail S1 |

**Causes and next steps.**
- S8: strong accumulation and the onset of inversion need finer cells at the interface, as G10 at -1 V. S8g shows
  that a graded interface mesh meets the gate in all nine cases.
- SJ9 at eps_ox 3.9: the thinner surface charge makes the two frozen limits differ by only 2e-4, below S9d's gate.

Tests: `tests/galerkin/test_semiconductor_small_signal.py` (S4d, S5r, S8g, S9d, S15 and SJ9's S9d check are slow).
