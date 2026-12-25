# Cells for waves and for the skin depth

**English** | [한국어](../../locales/ko/pages/packages/galerkin/wave_cells.md)

A mesh that shows a geometry well can still be too coarse for a wave in it, or for the thin layer in which a current flows. The 3D
solvers report this from their own solution. No result changes.

**One fault gives no warning:** too few cells across a narrow neck or slit, for [sound](#driven-sound) (the pressure can be a third off).

| Solver | Warning | In documents |
|---|---|---|
| `solve_acoustic_pressure_3d`, `solve_acoustic_modes_3d` | `AcousticCellsWarning` | `W-WAVELENGTH-MESH`: `acoustics.pressure3d`, `acoustics.modes3d` |
| `solve_acoustic_pressure_3d` | `AcousticEndWarning` | `W-ABSORBING-GUIDE`: `acoustics.pressure3d` |
| `solve_eddy_current_3d` | `SkinDepthWarning` | `W-SKIN-DEPTH`: `em.eddy_current3d`, `em.induction_heating3d`, and `em.transient_eddy3d` when every drive is a sine |
| `solve_eddy_current_3d`, without motion | `ConductorLossWarning` | `W-CONDUCTOR-LOSS-MESH`: `em.eddy_current3d`, `em.induction_heating3d` |
| `scattering_matrix_3d`, `solve_time_harmonic_electric_field_3d` | `AbsorbingFaceWarning` | `W-ABSORBING-GUIDE`: `em.driven3d` |

Three neighbours have rules of their own: [transient sound](acoustics3d.md#limits), the cells of a [driven guide](../simcase/em_driven3d.md#is-the-mesh-fine-enough) and of a
[cavity](../simcase/cavity3d.md#is-the-mesh-fine-enough).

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
`result.wave_speed_error` holds the estimate, and `result.largest_fluid_wave_speed_error` the largest part that one fluid makes alone: when it is
above the first, the parts of several fluids cancel in it. The summary of a document has both for each frequency.

**This is the error of the waves' speed only, not the whole error.** A neck, slit, hole or edge with too few cells across it is wrong for another reason,
and nothing warns: a cavity of 0.1 m behind a neck 20 mm wide and long, driven at 180 Hz, gave

| Cells across the neck | 1 | 2 | 3 | 4 |
|---|---|---|---|---|
| Pressure in the cavity (Pa) | 2376 | 3060 | 3356 | 3503 |
| `wave_speed_error` | 0.0006 | 0.0002 | 0.0001 | 0.0001 |

Compare two meshes there, with other numbers of cells across the opening.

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

The speed of its waves alone puts a mode too high in frequency by up to about the same e; the neck of a resonator can put it further off. **Above 5 % the solver warns** and names the modes. The estimate is
1.6 to 2.8 times too strict: true 0.8 / 5.0 / 5.5 / 15 % give 2.2 / 9.2 / 8.6 / 36 %.

## Skin depth

The current of a conductor flows in a layer of depth √(2/(ω μ σ)). Judged is the median height of the conductor's cells that have a face on a
non-conductor, for each region. **Above half a skin depth the solver warns.**

| Height / skin depth | 0.31 | 0.63 | 1.25 | 2.5 | 5.2 |
|---|---|---|---|---|---|
| Resistance or loss of a round rod | +1.7 % | +5 to 7 % | +9 to 13 % | −4 to −7 % | −40 % |

**In a conductor thicker than a skin depth the error changes sign, so two meshes can agree and both be wrong.** Compare the cell with the skin depth, not two meshes. Held out: a square bar with cells of 0.74 depths is 4.9 % off and warns,
with cells for 0.3 depths 0.4 % off and silent.

Of the transient documents **only sines are judged**, at the highest frequency. For other currents the rise time was tried as the time scale and left
out: on the shipped rod with a current step it would warn although the loss is 1.2 % off.

## Thin sheets

In a sheet thinner than a skin depth (a lamination, foil or bus bar) in a field along it, the current runs one way on one side and back on the other. The lowest-order
elements cannot hold all of that, and the loss comes out too high. With n cells through the thickness d and cells of length l along the current it is about ½ (1/n² + (l/d)²): 53 / 16 / 6 % with
1 / 2 / 4 cells of l = d/4, but still 50 % with 8 cells of l = d. **Refining through the thickness alone settles on a wrong loss; refine both.** The same happens across the width of a strip.

`loss_excess` of the result estimates it for each excitation. Given B, the true field E has the least loss that a gradient can give it, the computed one the least that piecewise linear functions can.
For a shear ω|B| the difference is found cell by cell, from the corner values of a quadratic, without a fitted number and without the thickness of the sheet. **The solver warns when the loss of a region that has more than 1 % of the total is
estimated to be more than 5 % too high**, and names the region that adds most.

| Case (truth: closed forms, or 48 cells across) | Threshold | Measured |
|---|---|---|
| 31 strips, foils with their own current, tubes and rods: silent though the loss is more than 10 % off | 0 | 0 |
| The same: warned though it is less than 2 % off | ≤ 5 % | 0 of 14 (the skin depth rule warned of 2) |
| Sheets up to one skin depth thick in regular cells: estimate / true | ≥ 0.9 | **not met:** 0.94 to 1.02, but 0.61 to 0.84 with cells as long as the sheet is thick and 2 or 4 through it |
| 40 sheets in irregular cells: between 0.6 and 1.6 | 38 | **not met: 35.** The other five have more than twice the true loss, and 0.35 to 0.51; below a true error of 50 %, 1.05 to 1.25 |
| Run once: three laminations with narrow gaps; a sheet with a square hole, four meshes | no miss | 1.8 % true, 1.4 % estimated; 27 / 94 / 183 / 224 % true, 27 / 55 / 154 / 72 % estimated |

- The direction of the current is read from the cells around, which is far off in cells as long as the sheet is thick. So read a large value as "at least": the words say "or more" from 30 %.
- **In metal thicker than a skin depth the estimate has no basis**: it was right within 4 % in two of five sheets of 2 to 4 skin depths, and in two others said 84 % where the loss was right to 0.5 and 3 %. Where the skin depth rule speaks about a region, this one is silent.
- Not estimated: moving conductors, `em.transient_eddy3d`, the 2D solvers.
- It took 2.9 % of the solve on 10,000 cells and 1.6 % on 48,000.

## An absorbing face at the end of a guide

The absorbing condition of the 3D Maxwell solver takes in a wave of free space along the normal. A guided wave has the smaller wavenumber
β = √(k₀² − (π/a)²), and (k₀ − β)/(k₀ + β) of it comes back, on any mesh: 0.48 / 0.20 / 0.08 in a guide 20 mm wide at 8 / 10 / 14 GHz.
**When an absorbing face has the cross-section of a port and reflects more than 0.05, the solver warns.** Within the single-mode band of a
port that is always so. End the guide with a port, or with a perfectly matched layer ([in a document](../simcase/em_driven3d.md#a-matched-layer-the-guide-goes-on-or-opens-into-space)).

## The impedance ρc at the end of a duct

`specific_acoustic_impedance` of ρc takes in a plane wave along the normal. Above its cut-on a duct carries other shapes too, and of a shape with the
wavenumber kₙ along the duct (1 − c)/(1 + c) comes back, c = kₙ/k, on any mesh: 0.53 / 0.29 / 0.15 at 1.05 / 1.2 / 1.5 times its cut-on frequency.
**`solve_acoustic_pressure_3d` warns when such an end sends back 5 % or more** of the amplitude of the waves that meet it.

- It takes the pressure on the end apart into the section's own shapes, so a small share counts by what it does: 1 % of the squared pressure in a shape 1.02 times above its cut-on is a returning wave of 20 %.
- **An end too near a step or a source** is reported with a text of its own: a near field that does not travel reaches it, and at least half of that comes back.
- A face counts as such an end when its impedance is within 5 % of ρc of the gas before it. If it is a real surface with this impedance, nothing is wrong: `accept` it.
- Remedies: a [duct port](acoustic_ports.md) in place of the end, which takes in every shape; a `PMLBox`, a frequency below the cut-on, or a longer duct for the near field.
- Judged are faces that are flat to 1 % of their size, as ends of ducts with rigid sides. The sides of a box count one by one, also under one name. One warning speaks of the worst and names the others.
- **Before open space** the impedance ρc is a rough stand-in: for a small piston in a floor with five such sides around it the pressure was off by 38 to 63 % where the warning said 15 to 29 %. Use a `PMLBox`.
- Above 150 travelling shapes the number is a lower bound, and the text says so.
- **Not judged:** curved faces, ends in a porous or narrow region, `solve_acoustic_transient_3d` and `solve_vibroacoustic_3d`.

| Check, fixed before the code | Threshold | Measured |
|---|---|---|
| W1 first cross shape at 1.05, 1.2, 1.5 times its cut-on, against the closed form | 5 % | 0.02 % |
| W2 the same against both waves fitted to the field | 5 % | 0.05 % |
| W3 plane waves, and every acoustic test and example of the repository | silent, or explained | 1,200 tests and three examples: silent but for seven tests, whose faces are side walls made absorbing or lie beside plates or the source |
| W4 1 % of the squared pressure at 1.02 times the cut-on: 0.196 | 5 % | met |
| AE1 the five sides of a box under one name, or named one by one (after a review) | the same | met |
| W5 an end 5 mm behind a step, and 200 mm | warns; silent | met |

## Not reported

- Round walls made flat, a thin PML, and what happens in a PML, a narrow duct or a [porous region](porous_acoustics.md). A mesh with a moving frame is not judged at all.
- Necks, slits, holes and edges, for sound (above).
- A quiet point: the error is a mean over the domain.
- Where the loss is: the median counts cells, so large cells away from the source can warn without need, and large cells near it can hide among many small ones.
- A conductor whose surface is the outer boundary of the mesh, with no non-conductor beside it.
- Saturated iron: the depth uses the given permeability, and regions with a `bh_model` are not judged. A conductor thinner than its cells is judged by those cells only.

Tests: `tests/galerkin/test_wave_cells.py`, `tests/galerkin/test_acoustic_ends.py`, `tests/galerkin/test_conductor_cells.py`,
`tests/simcase/test_wave_cells_diagnostic.py`.
