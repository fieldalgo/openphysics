# refsol.eddy_current_axisymmetric — axisymmetric eddy-current coil impedances

**English** | [한국어](../../locales/ko/pages/packages/galerkin-refsol/eddy_current_axisymmetric.md)

[galerkin-refsol overview](overview.md) · [refsol.eddy_current_3d](eddy_current_3d.md)

Coil impedances for grading an axisymmetric time-harmonic eddy-current solver: a coil wound on a long
conducting cylinder, and a coil above a layered plate (Dodd and Deeds). Derived independently of the solver.

**Convention.** Public `exp(-i omega t)`, written directly: `Z = R - i omega L`; `resistance` and `inductance`
are also returned as real numbers. Quasi-static, `k^2 = i omega mu sigma`. **Every impedance is for one turn**;
for N turns multiply Z, R and L by `N^2`.

## Functions

| function | case | result |
|---|---|---|
| `coil_on_cylinder_impedance`, `coil_on_cylinder_fields` | cylinder of radius a (sigma, mu_r), vacuum a..b, uniform winding b..c with one turn per `length` h, infinite length, no field outside c; `position = (a, b, c)` | `CoilImpedance` (impedance, resistance, inductance, skin depth); fields at (r, z) |
| `coil_above_plate_impedance` | coil `position = (r1, r2)`, `length = (l1, l2)` (l1 the lift-off) above a plate: `thickness` per layer from the top (empty for a half-space), `electrical_conductivity` and `relative_permeability` per layer plus the bottom half-space | `PlateImpedance` (impedance change, its resistance and inductance change, the coil's air inductance) |

## Derivations

- **Coil on a cylinder.** Ampère gives `H_z = H0 = I/h` for r < b and `H0 (c - r)/(c - b)` across the winding.
  Inside the cylinder `H_z = H0 J0(kr)/J0(ka)`, so the flux inside the cylinder is
  `Phi_cyl = 2 pi a mu H0 J1(ka)/(k J0(ka))`.
  - The turn links the mean flux across the winding:
    `Lambda/I = [Phi_cyl/H0 + pi mu0 (b^2 - a^2) + 2 pi mu0 M/(c - b)^2]/h`, with
    `M = integral_b^c [c(r^2 - b^2)/2 - (r^3 - b^3)/3] dr`.
  - `Z = -i omega Lambda/I`.
- **Skin limit** (derived before the results). As `Im z -> infinity`, `J_nu ~ H_nu^(2)/2` with `a_1(0) = -1/8` and
  `a_1(1) = 3/8`, so `J1(z)/J0(z) = i + 1/(2z) + O(z^-2)`. Then
  `Z_cyl = (omega pi a mu delta/h)(1 - i)[1 - (1 + i) delta/(4a) + O((delta/a)^2)]`; the leading resistance is
  `2 pi a/(sigma delta h)`.
- **Coil above a plate.** A source ring has `A_phi = (mu0 I r'/2) integral J1(alpha r) J1(alpha r') e^{-alpha |z - z'|} d alpha`;
  the plate reflects each alpha with `Gamma(alpha)` from the image at `-z'`.
  - Integrating over both cross-sections (`n = 1/((r2 - r1)(l2 - l1))`):
    `Delta Z = -i omega pi mu0 n^2 integral P^2/alpha^6 (e^{-alpha l1} - e^{-alpha l2})^2 Gamma d alpha` and
    `L_air = 2 pi mu0 n^2 integral P^2/alpha^5 [(l2 - l1) + (e^{-alpha (l2 - l1)} - 1)/alpha] d alpha`.
  - `P(alpha) = integral_{alpha r1}^{alpha r2} x J1(x) dx` in Struve functions.
  - `Gamma` comes from a layer recursion. With `alpha_j = sqrt(alpha^2 - i omega mu_j sigma_j)`, A and
    `(1/mu) dA/dz` are continuous, so `Y = (1/mu) A'/A` at the top of a layer of thickness t is
    `(alpha_j/mu_j)(y + tanh(alpha_j t))/(1 + y tanh(alpha_j t))`, where `y = Y_below mu_j/alpha_j`, starting
    from `alpha_N/mu_N`.
  - `Gamma = (alpha/mu0 - Y)/(alpha/mu0 + Y)`.
- **Plate limits.**
  - Half-space: `(alpha - alpha_1)/(alpha + alpha_1)`.
  - DC magnetic half-space: `(mu_r - 1)/(mu_r + 1)` (the image method).
  - Perfect conductor: `-1` (the mirror coil).
  - Skin limit (derived before the results): `Gamma = -1 + (1 + i) alpha delta + O((alpha delta)^2)`.

## Source of the Dodd–Deeds form

- **Original:** C. V. Dodd and W. E. Deeds, J. Appl. Phys. 39, 2829 (1968) / ORNL-TM-1987 — **not read**.
- **Grade: secondary transcription.** S. K. Lehman et al., *Eddy Current Model of a Coil Over An Infinite Perfectly
  Electrical Conductor (PEC) Half-Plane*, LLNL-TR-830542 (2021), OSTI 1838597, Eqs. (1) (two layers, "[1] Eqn 115"),
  (6) (half-space) and (8) (air). They are written in `e^{j omega t}` with one mu for all layers.
- **Where read:** downloaded on 2026-12-07 from https://www.osti.gov/servlets/purl/1838597 and read in a local
  text extraction.
- **How it is used:** the tests implement that transcription separately, with its own quadrature, and compare.

## Self-checks

`tests/refsol/test_eddy_current_axisymmetric.py`:
- **Coil on a cylinder:**
  - R and L equal `scipy.integrate` integrals of `|J|^2/sigma` and `mu |H|^2` from the fields (1e-9).
  - The governing equation, `J = -dH_z/dr`, `B = curl A` and `E = J/sigma` hold by fourth-order differences;
    H and A are continuous at a, b, c, and H is zero outside.
  - DC limit (1e-5), and R grows as omega^2.
  - Skin limit within `5 (delta/a)^2` of the first-order form at `a/delta` 100 and 1000, for mu_r 1 and 100.
  - Finite at `a/delta = 1e4`.
- **Coil above a plate:**
  - The transcribed Eqs. (1) and (6) agree with this module (1e-10 for the integral, 1e-12 for Gamma point by point),
    for a 1 mm plate and a half-space at `delta/c` 3, 1 and 0.3.
  - `L_air` agrees with a second quadrature of Eq. (8) (1e-10) and with `n^2 integral integral M dS dS'` from
    Maxwell's elliptic M (1e-8).
  - The perfect-conductor change is minus the mirror-coil mutual inductance (1e-8), and the skin limit is within
    `5 (delta/l1)^2` of the first-order form.
  - sigma = 0 gives no change; the DC magnetic half-space gives `Delta L = (mu_r - 1)/(mu_r + 1) M_mirror`; a thick
    plate equals the half-space; R > 0 and `Delta L < 0` for a nonmagnetic plate.
  - Two quadratures agree (1e-10).
- **Refusals.**

## Limits

Quasi-static, real mu_r, uniform current over the coil cross-section (no proximity or skin effect in the winding),
infinite cylinder and infinite plate.
