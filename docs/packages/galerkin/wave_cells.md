# Cells for waves and for the skin depth

**English** | [한국어](../../locales/ko/pages/packages/galerkin/wave_cells.md)

A mesh that shows a geometry well can still be too coarse for a wave in it, or for the thin layer in which a current flows. The 3D
solvers report this from their own solution. No result changes.

| Solver | Warning | In documents |
|---|---|---|
| `solve_acoustic_pressure_3d`, `solve_acoustic_modes_3d` | `AcousticCellsWarning` | `W-WAVE-CELLS`: `acoustics.pressure3d`, `acoustics.modes3d` |
| `solve_eddy_current_3d` | `SkinDepthWarning` | `W-SKIN-DEPTH`: `em.eddy_current3d`, `em.induction_heating3d`, and `em.transient_eddy3d` when every drive is a sine |
| `scattering_matrix_3d`, `solve_time_harmonic_electric_field_3d` | `AbsorbingFaceWarning` | `W-ABSORBING-GUIDE`: `em.driven3d` |

In documents each can be acknowledged with `accept` in the physics entry; otherwise `simcase run --strict` exits 3.

## Driven sound

Linear cells make a wave run ahead: by about (k h)²/24 of its wavenumber k along cells of length h, 0.4 % at 20 cells per wavelength.
After 15 wavelengths that is 0.37 rad, and the complex pressure is 37 % off although its amplitude is right.

The lead e is estimated from the cells and the computed pressure, for every fluid. The change of the solution for that change of the speed of sound
is its error. With A the matrix of the solve and Mₑ the mass matrix weighted with e,

```
A δp = −2 ω² Mₑ p        error = rms(δp) / rms(p)
```

which is one more right-hand side per fluid on the factorization that exists. The path, bends, reflections, losses at the ends and a
nearby resonance are all in it. **Above 0.1 the solver warns**; from 0.5 on it calls the pressure not usable and gives no number.
`result.cell_error` holds the estimate, and `result.largest_fluid_cell_error` the largest part that one fluid makes alone: when it is
above the first, the parts of several fluids cancel in it. The summary of a document has both for each frequency.

| Case, 1 kHz in air | true error | estimate |
|---|---|---|
| absorbing end, 1 m, 20 / 10 / 6 cells per wavelength | 0.041 / 0.154 / 0.406 | 0.041 / 0.149 / 0.391 |
| the same, 5 m, 20 / 10 cells | 0.210 / 0.749 | 0.207 / 0.747 |
| hard end 1.21 m away, close to a resonance, 20 cells | 0.99 | 0.99 |
| two fluids, the second at half the speed | 0.190 | 0.199 |
| irregular cells, 5.7 / 8.6 / 13.7 per wavelength | 0.118 / 0.062 / 0.023 | 0.134 / 0.062 / 0.023 |
| held out: bend of 90°, two arms of 1 m, 10 cells | 0.333 | 0.365 |
| held out: the same with arms of 0.2 m, 20 cells | 0.021 | 0.018 |
| held out: close to a resonance, partly absorbing end, 20 cells | 0.70 | 0.80 |
| held out: air and a light gas, 7 cells in air, 1 or 2 across | 0.032 | 0.053 |

With `solver="gmres"` there is no factorization. The estimate is then the lead times the size of the domain (the three sides of the
box around each fluid part, added). That is enough for a wave that crosses once, and too small in a folded duct or near a resonance.

The check takes 0.05 s on 6,000 cells, and 8 % and 2 % of the solve on 48,000 and 162,000 (modes: 11 % on 48,000, ten modes).

## Acoustic modes

A mode comes out too high in frequency by at most about the same e. **Above 5 % the solver warns** and names the modes. The estimate is
1.6 to 2.8 times too strict: true 0.8 / 5.0 / 5.5 / 15 % give 2.2 / 9.2 / 8.6 / 36 %.

## Skin depth

The current of a conductor flows in a layer of depth √(2/(ω μ σ)). Judged is the median height of the conductor's cells that have a face on a
non-conductor, for each region. **Above half a skin depth the solver warns.**

| Height / skin depth | 0.31 | 0.63 | 1.25 | 2.5 | 5.2 |
|---|---|---|---|---|---|
| Resistance or loss of a round rod | +1.7 % | +5 to 7 % | +9 to 13 % | −4 to −7 % | −40 % |

**The error changes sign, so two meshes can agree and both be wrong.** Compare the cell with the skin depth, not two meshes. Held out: a square bar with cells of 0.74 depths is 4.9 % off and warns,
with cells for 0.3 depths 0.4 % off and silent.

Of the transient documents **only sines are judged**, at the highest frequency. For other currents the rise time was tried as the time scale and left
out: on the shipped rod with a current step it would warn although the loss is 1.2 % off.

## An absorbing face at the end of a guide

The absorbing condition of the 3D Maxwell solver takes in a wave of free space along the normal. A guided wave has the smaller wavenumber
β = √(k₀² − (π/a)²), and (k₀ − β)/(k₀ + β) of it comes back, on any mesh: 0.48 / 0.20 / 0.08 in a guide 20 mm wide at 8 / 10 / 14 GHz.
**When an absorbing face has the cross-section of a port and reflects more than 0.05, the solver warns.** Within the single-mode band of a
port that is always so. End the guide with a port.

## Not reported

- **The cells of a driven guide (`em.driven3d`).** Two estimates were tried and were wrong by large factors. Judge the cells per wavelength
  inside the dielectric, by the longest edge: with order 1 the reflection of a slab was 4.9 % off at 4.2 cells, 16 % at 2.8 and 35 % at 2.0; with order 2
  0.4 % at 2.8, 1.5 % at 2.0 and 66 % at 1.3. The phase is worse than the amplitude.
- **Cavity modes** (`em.cavity3d`): −1.4 % at 4.2 cells per wavelength, −11 % at 2.8.
- Round walls made flat, a thin PML, and what happens in a PML or a narrow duct.
- A quiet point: the error is a mean over the domain.
- Saturated iron: the depth uses the given permeability, and regions with a `bh_model` are not judged. A conductor thinner than its cells is judged by those cells only.

Tests: `tests/galerkin/test_wave_cells.py`, `tests/simcase/test_wave_cells_diagnostic.py`.
