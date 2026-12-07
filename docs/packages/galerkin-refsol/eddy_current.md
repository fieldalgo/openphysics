# refsol.eddy_current — closed-form 2D eddy-current impedance

**English** | [한국어](../../locales/ko/pages/packages/galerkin-refsol/eddy_current.md)

[galerkin-refsol overview](overview.md) · [refsol.magnetostatics](magnetostatics.md)

Closed-form references for time-harmonic planar eddy currents, derived without the galerkin
solver they grade. Each conductor is driven by a uniform applied field `E_k` (its voltage per
metre) that makes its total current the prescribed `I`:

```text
-div((1/mu) grad A_z) = J_z,   J_z = sigma (E_k - i omega A_z)   (written in exp(+i omega t))
Z = (E_k,1 - E_k,2) / I   (Ohm/m),   B = (dA/dy, -dA/dx)
```

Inside a conductor `Laplacian J = q^2 J` with `q^2 = i omega mu sigma`, `q = (1 + i)/delta` and
skin depth `delta = sqrt(2/(omega mu sigma))`.

**Phase convention.** Public complex values follow `exp(-i omega t)`, as the rest of refsol: the
closed forms are computed in `exp(+i omega t)` and conjugated once through `refsol._conventions`.
A public impedance (`SeriesImpedance.impedance_per_length`, Ohm/m) is therefore `Z = R - i omega L`. `SeriesImpedance` also returns
`resistance_per_length` (Ohm/m) and `inductance_per_length` (H/m) as real numbers, which do not
depend on the convention, and `skin_depth`. A complex `current` is a public phasor and the fields
(`EddyCurrentFields`: `magnetic_vector_potential`, `magnetic_flux_density`, `magnetic_field`,
`current_density`) scale with it. Phasors are peak values: the loss per metre is `Re(Z) |I|^2 / 2`.

Inputs are SI under registry names (`radius`, `position`, `thickness`, `length`,
`electrical_conductivity`, `relative_permeability` (real, > 0), `frequency` in Hz, `current`),
keyword-only after `points`; a `str` raises `TypeError`.

## Cases

| function | geometry and boundary | closed form |
|---|---|---|
| `wire_impedance`, `wire_fields` | round wire of radius a, vacuum outside, gauge `A(a) = 0` | `Z_int = q I0(qa) / (2 pi a sigma I1(qa))` |
| `wire_return_impedance`, `wire_return_fields` | the wire inside an ideal return `A = 0` on `r = b`, vacuum gap | `Z = Z_int + i omega mu0 ln(b/a)/(2 pi)` |
| `coax_impedance`, `coax_fields` | `+I` in `r < a`, vacuum gap, `-I` in `b < r < c`, gauge `A(c) = 0` | `Z = Z_inner + i omega mu0/(2 pi) ln(b/a) + Z_outer` |
| `slot_bar_impedance`, `slot_bar_fields` | bar `0 <= x <= t` of width w behind a vacuum gap `-g <= x <= 0` (`thickness = t` or `(t, g)`), `A = 0` at `x = -g`, natural elsewhere | `Z = q coth(q t) / (sigma w) + i omega mu0 g / w` |

## Derivations

- **Current equation.** With `E_k` constant, `Laplacian J = -i omega sigma Laplacian A = i omega mu sigma J`.
  Faraday gives `dJ/dn = q^2 H_t` across the field lines, so `H = J'/q^2`.
- **Wire.** `J = C I0(qr)` (regular on the axis), `H_phi = C I1(qr)/q`, and `2 pi a H_phi(a) = I` fixes C.
  With `A(a) = 0`, `E_k = J(a)/sigma`, so `Z_int = J(a)/(sigma I)`. This is the textbook
  `k J0(ka)/(2 pi a sigma J1(ka))` with `k^2 = -q^2` (`I_n(x) = i^-n J_n(i x)`). Small `qa`:
  `R -> 1/(sigma pi a^2)`, `L -> mu/(8 pi)`; large `qa`: `Z -> (1 + i)/(2 pi a sigma delta)` (kernel convention).
- **Coax.** The inner conductor is the wire. In the outer conductor `J = C1 I0(qr) + C2 K0(qr)`,
  `H = (C1 I1 - C2 K1)/q`, with `H(b) = I/(2 pi b)` and `H(c) = 0` (net current zero). `Z_outer = -J(b)/(sigma I)`.
  The gap adds `A(a) - A(b) = mu0 I/(2 pi) ln(b/a)`. With zero net current `H_phi(c) = 0`, so a natural
  boundary and `A = 0` on `r = c` give the same fields up to the constant in A, and the same Z.
- **Slot bar.** 1D: `H_y' = J`, `J' = q^2 H_y`, `H_y(t) = 0` at the free face (natural), so
  `J = C cosh(q (t - x))`, `H_y = -C sinh(q (t - x))/q`; Ampère gives `H_y = -I/w` at `x = 0` and through
  the gap, where `A = mu0 I (x + g)/w`. `Z = J(0)/(sigma I) + i omega A(0)/I = q coth(qt)/(sigma w) + i omega mu0 g/w`;
  small `qt`: `R -> 1/(sigma w t)`, `L -> mu t/(3 w) + mu0 g/w`. In terms of `k = sqrt(-i omega mu sigma)`
  (`q = i k`) the conductor term is `k cot(k t)/(sigma w)`, not `k coth(k t)`, which would give a negative L.
- **Wire with a return.** `A = 0` on `r = b` shifts the wire's potential by `mu0 I ln(b/a)/(2 pi)`; the return
  has `J = 0` and `A = 0`, so its `E_k` is 0 and `Z = E_k,wire / I`.
- **Coax in J/Y form.** With `k`, `Z_outer = -k [J0(kb) Y1(kc) - Y0(kb) J1(kc)] / (2 pi b sigma [J1(kb) Y1(kc) - Y1(kb) J1(kc)])`;
  the leading minus is required (without it the DC resistance would be `R_in - R_out`). Unscaled `J`/`Y` overflow
  near `a/delta = 10`; the module uses scaled `I`/`K`.
- **Numerics.** `I_n` and `K_n` are evaluated as `scipy.special.ive`/`kve` with their exponents factored
  per region, and `1 - exp(-2qd)` as `2 exp(-qd) sinh(qd)` at small `qd`, so neither large `a/delta`
  (tested to `1e5`) nor the DC limit loses precision.

## Self-checks

`tests/refsol/test_eddy_current.py`: on the public fields, `-(1/mu) Laplacian A = J`, `B = curl A` and,
in each conductor, `Laplacian J = -i omega mu sigma J` and a single `sigma E_k = J - i omega sigma A`, by
fourth-order central differences; `A` and tangential `H` continuous at `r = a, b`; the boundary
conditions; the total current of each conductor; the loss `integral |J|^2/(2 sigma) = Re(Z)|I|^2/2` and the
inductance `integral mu |H|^2 / |I|^2 = L` by `scipy.integrate`; `Z` from the fields' `E_k`; the DC limits
against `refsol.magnetostatics` (P1 with a thin return, P2, P3 with a gap layer) and the closed DC forms;
the surface-impedance limits; the textbook `J0/J1`, `J/Y` and `k cot(kt)` forms; refusals.

## Limits

Linear, real, piecewise-constant `mu_r`, one conductivity per case, the gap vacuum; no proximity
effect between separate conductors, no edge effects of a finite strip, no displacement current.
