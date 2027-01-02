# Thermoviscous acoustics, planar and axisymmetric

[한국어](../../locales/ko/pages/packages/galerkin/thermoviscous_acoustics.md)

`galerkin.thermoviscous_acoustics` computes time-harmonic sound in a gas where friction and heat conduction at the walls
matter: narrow channels, microphones, perforated plates, hearing devices. It has two models:

- `solve_thermoviscous_acoustics` solves the linearised Navier–Stokes, continuity and energy equations. It holds in
  channels of any width, and the mesh must resolve the boundary layers.
- `solve_boundary_layer_acoustics` solves the Helmholtz equation with the layers replaced by a wall condition. It needs
  no layer mesh, and holds where walls are far apart and gently curved compared with the layers.

For a 3D network of tubes and slits, [`NarrowDuct`](acoustics3d.md#narrow-tubes-and-slits-viscous-and-thermal-losses)
replaces the gas by an equivalent fluid.

## Example

A slit 1 mm wide and 20 mm long at 2 kHz, driven by 1 Pa. The test suite runs this code.

```python
import numpy as np
from galerkin.mesh import rectangle_mesh
from galerkin.thermoviscous_acoustics import solve_boundary_layer_acoustics, solve_thermoviscous_acoustics

air = dict(frequency=2000.0, mass_density=1.2043, speed_of_sound=343.2, dynamic_viscosity=1.814e-5,
           thermal_conductivity=0.02587, specific_heat_capacity=1006.0, ambient_temperature=293.15)
ends = dict(prescribed_acoustic_pressure={"left": 1.0}, specific_acoustic_impedance={"right": 1.2043 * 343.2})

mesh = rectangle_mesh(20e-3, 1e-3, 60, 24)                                     # finer at the walls and at the ends:
mesh.nodes[:] = np.array([10e-3, 0.5e-3]) * (1 - np.cos(np.pi * mesh.nodes / [20e-3, 1e-3]))
full = solve_thermoviscous_acoustics(mesh, **air, **ends)                      # "top" and "bottom" are no-slip walls
wall_loss = full.viscous_dissipation_per_depth + full.thermal_dissipation_per_depth
loss = (wall_loss + full.impedance_absorbed_power_per_depth) / full.acoustic_input_power_per_depth       # 1

coarse = solve_boundary_layer_acoustics(rectangle_mesh(20e-3, 1e-3, 20, 2), **air, **ends)
ratio = (coarse.viscous_dissipation_per_depth + coarse.thermal_dissipation_per_depth) / wall_loss
print(f"wall losses {wall_loss:.3e} W/m, the wall condition gives {ratio:.4f} of them")
```

## Equations

Complex amplitudes follow exp(−iωt). u, p and T are small changes about a gas at rest with density ρ and temperature T0:

- −iωρ u = ∇·σ, with σ = −p I + μ(∇u + ∇uᵀ) + (μ_B − 2μ/3)(∇·u) I;
- ∇·u = iω(κ_T p − α T), with κ_T = γ/(ρc²) and γ = 1 + α²c²T0/c_p;
- −iωρc_p T + iωαT0 p = ∇·(k∇T).

The layers are δ_v = √(2μ/(ρω)) and δ_t = √(2k/(ρc_pω)) thick: 69 µm and 82 µm in air at 1 kHz, falling as 1/√f.
Velocity and temperature are quadratic and the pressure linear on each triangle (Taylor–Hood). A sparse LU solves the
complex symmetric system.

The wall condition of the second model is, with n out of the gas and Δ_t the Laplacian along the wall,

∂p/∂n = −(1 + i)/2 · [δ_v Δ_t p − (γ − 1) δ_t k² p].

It is that of Berggren, Bernland and Noreland, *J. Comput. Phys.* **371**, 633 (2018), eq. (26b), conjugated because they
use exp(+iωt).

## Inputs

| Input | Condition |
|---|---|
| (none) | rigid wall: full model u = 0 and T = 0; second model the wall condition |
| `prescribed_velocity` {tag: (u_x, u_y)}, full model | complex, or a callback (x, y); T = 0 |
| `outward_normal_velocity` {tag: v_n}, second model | positive leaves the gas |
| `prescribed_acoustic_pressure` {tag: p} | full model: normal stress −p n, no shear, no heat flux |
| `specific_acoustic_impedance` {tag: Z} | full model: normal stress −Z (u·n) n, no shear, no heat flux; Re Z ≥ 0 |
| `slip_walls` (tags) | rigid without shear or heat flux: symmetry lines and lossless walls; parallel to an axis |
| `adiabatic_walls` (tags) | rigid no-slip walls without heat flux; the second model keeps the viscous part of its condition only |
| `porous_regions` {region: material}, second model | sound absorbers in mesh regions; a wall beside one is plain rigid ([porous absorbers](porous_acoustics.md)) |
| `interior_impedances` {tag of edges inside the mesh: plate or Z}, second model | a thin layer across which the pressure jumps, p1 − p2 = Z v_n ([perforated plates](perforated_plates.md)) |
| `bonded_walls`, `sliding_walls` (tags), `surface_mass_density` {tag of edges inside the mesh: kg/m²}, second model | how a `MovingFrame` of `porous_regions` sits on its walls, and airtight sheets glued to it ([moving frame](moving_frame.md)) |
| `frame_contact` {tag of `interior_impedances`: `"bonded"`, `"gap"` or `"carried"`}, second model | how a plate or a cloth meets a moving frame ([which](moving_frame.md#a-cloth-or-a-plate-on-the-face)) |

- A tag takes one condition, and two tags with a condition may not share an edge. At a corner a drive shares with a no-slip wall it keeps its component along the
  wall, so a piston delivers its full volume velocity; the component into the wall is stopped. A drive wins over a slip wall. The delivered flow is
  in `acoustic_volume_velocity`.
- An impedance end of the full model asks for a flat velocity, but the gas is at rest where the end meets a no-slip wall. The solve makes up for
  the flow of that corner element: over each connected piece of the end, a uniform pressure p drives the mean velocity p/Z on any mesh.
- Pressure boundaries that touch divide the flow at the node they share; their flows add up to that of the whole.
- Drives and fields are complex peak amplitudes, not rms values; powers are time averages.
- `coordinate_system="axisymmetric"` reads the mesh as (r, z). The axis r = 0 needs no condition, and powers are totals
  over the revolution (`viscous_dissipation`, W) instead of per metre of depth (`viscous_dissipation_per_depth`, W/m).
- `bulk_viscosity` μ_B is 0 when omitted. `isobaric_expansion_coefficient` α is the ideal gas's 1/T0 when omitted. That is
  refused where it gives γ > 1.70, which no gas has: a liquid needs its own value. Water would get 2.79 instead of 1.007.
- The full model refuses a triangle with all three vertices on no-slip or driven edges. Its pressure is unstable there.
  `rectangle_mesh` has such corner triangles when two neighbouring sides are walls: flip their diagonal.

## Results

`particle_velocity` and `temperature_change` are at the nodes, then at the midpoints of `edges`. `acoustic_pressure` is at
the nodes, and in the second model at the midpoints too. Powers are time averages:

input = viscous + thermal + impedance-absorbed.

`acoustic_volume_velocity` (`_per_depth` in 2D) is the complex flow ∫ v_n dS out of the gas through every driven and impedance tag.

The power balance holds to rounding on any mesh, coarse ones included. It checks the bookkeeping, **not** the accuracy.

## Mesh

- At a wall use elements at most **half a layer** high, growing by at most 1.5 from one to the next out to five layers.
  A fine first element is not enough: half a layer followed by 9.5 overstates the attenuation by a third. The solve warns when an element that
  reaches within two layers of the wall is over 2.5 layers high.
- Along a wall the sound sets the size: at least 10 elements per wavelength, and in a **narrow channel** elements shorter than about
  0.3/|K|, K the channel's own wavenumber. In a channel thinner than the layers |K| is far above the free ω/c: 918 against 18 1/m in a
  4 µm slit at 1 kHz. There, |K|h = 0.3, 0.9 and 1.8 gave the end pressure of a closed 20 mm channel 0.7, 8 and 53 % off. The solve
  estimates |K| from the distance between the walls and warns above 0.3.
- The layer needs more where a wall meets a driven or open end or a corner: it
  starts abruptly there, and elements at most a layer long are needed. In the example, elements 0.5 mm long at the ends
  (ten layers) raise the wall losses by 2.2 %; one layer long, by 0.4 %.
- `boundary_layer_resolution` gives the largest wall element over the thinner layer for each wall tag. Above 1 the solve
  warns (`ThermoviscousResolutionWarning`). `boundary_layer_end_resolution` is the length of the elements along each wall where it
  meets a driven or open end, over the same layer, with the same limit; corners between two walls are not checked. The solve also warns below 10 elements per wavelength (5 in the second model).

| Wall element / layer | 2 | 1 | 1/2 | 1/4 |
|---|---|---|---|---|
| Error of the attenuation, slit of half-gap 10 δ_v | 4.1e-2 | 2.9e-3 | 4.3e-4 | 2.1e-4 |

## Range of the wall condition

The condition drops the wall's curvature. In a tube its own error in the attenuation, whatever the mesh, is

| Radius / δ_v | 5 | 10 | 30 |
|---|---|---|---|
| Error of the attenuation | 11 % | 5.6 % | 1.8 % |

In a slit it is below 1e-4 from a half-gap of 5 δ_v. The solve warns when two walls, or a wall's radius of curvature, are within ten
layers. Losses at corners and edges are not covered, and nothing warns about them. In the resonator below, whose neck has
sharp edges, both models still agree on Q to 1.8 %.

## Validation

The criteria were fixed before the solver was written. K is the complex wavenumber of a duct, a its half-gap or radius. Im K
is the attenuation, judged on its own because |K| hides it in wide ducts. The exact duct mode is Kirchhoff's for the tube and Rayleigh's for the
slit, derived for these tests apart from the solver.

| Test | Threshold | Measured |
|---|---|---|
| G1 slit, a/δ_v = 0.05, 0.5, 1, 3, 10, 30, 1 kHz: K, Im K against the exact mode | 1e-3, 5e-3 | 1.5e-4, 5.5e-4 |
| G2 tube, the same | 1e-3, 5e-3 | 1.7e-4, 3.8e-4 |
| G1, G2 characteristic impedance against Zwikker–Kosten, all but a/δ_v = 3 | 2e-3 | 1.7e-3 |
| G1, G2 characteristic impedance at a/δ_v = 3 | 2e-3 | **registered, not met**: 4.4e-3 (slit), 5.4e-3 (tube) |
| G3 order of the K error, a/δ_v = 3, third refinement; its error | ≥ 1.8; 1e-5 | 3.4 and 3.2; 2.2e-7 and 2.7e-7 |
| G4 1 MHz, a/δ_v = 3, μ_B = 0 and 0.6 μ: Im K against the exact mode | 5e-4 | 2.4e-4 |
| G4 the same, slit: K | 5e-5 | 3.8e-5 |
| G4 the same, tube: K | 5e-5 | **registered, not met**: 5.4e-5 (μ_B = 0), 5.3e-5 (0.6 μ) |
| G5 attenuation with wall elements of 1 and 1/2 layer | 1e-2, 1e-3 | 2.9e-3, 4.3e-4 |
| G6 power identity, both models | 1e-10 | 5.4e-13 |
| G7 viscous and thermal loss of a duct segment, each, against the exact mode | 2e-3 | 4.3e-4 |
| G8 viscosity and conductivity × 1e-4, slip walls, against `acoustics3d` | 1e-3 | 4.9e-4 |
| G9 pulsating and translating sphere, a = 3 δ_v: order of u and T; finest error | ≥ 1.8; 1e-2 | 3.9; 3.3e-5 |
| G10 wall condition in ducts against its own 2D solution: K, Im K | 1e-6, 1e-5 | 4.4e-9, 1.8e-7 |
| G11 wall condition against Zwikker–Kosten, slit, 10 and 30: Im K | 1e-4 | 2.4e-5 |
| G11 the same, tube, 10 and 30: Im K | 6e-2, 2e-2 | 5.6e-2, 1.8e-2 |
| G12 Helmholtz resonator, wall condition against the full model: resonance, Q | 1 %, 10 % | 0.05 %, 1.8 % |
| D6 adiabatic slit, a/δ_v = 1, 3, 10, against k/√(1 − f_v): K, Im K; thermal over viscous loss | 1e-3, 5e-3; 1e-3 | 1.4e-4, 6.5e-4; 9.1e-6 |
| D13 wall loss with end elements of one layer, and of ten; warning | ≤ 5e-3, none; ≥ 1e-2, warns | 4.2e-3, none; 2.2e-2, warns |
| G13 wall condition's solver with slip walls only against `acoustics3d` | 1e-4 | 5.3e-6 |

**The two misses.** Both come from the coarse registered mesh, four elements across the duct. After the results, refining
across the duct alone gave an impedance error of 1.6e-3 (slit) and 1.7e-3 (tube), and a K error of 3.5e-6 for the 1 MHz tube. These runs came
later and do not change the verdicts. Next step: register both again with eight elements across the duct.

**What the gates can tell apart.** Eleven registered errors were tried, ten in the solver: a conjugated time convention, adiabatic walls, Pr = 1, the −2μ/3 term
or μ_B left out, each hoop term left out, the αp term left out, and δ_v and δ_t swapped or a sign flipped in the wall condition; the eleventh takes the gap for the half-gap. Each
fails its gate. One expectation was wrong: without the αp term the power identity G6 still holds, because T is then zero everywhere. G1 catches it.

`tests/galerkin/test_thermoviscous_acoustics.py` runs the gates in about a minute. The third refinement of G3, the finest sphere mesh and
all fifteen frequencies of G12 are in `studies/thermoviscous_acoustics_judgement.py`.

## Limits

- The gas is at rest and the sound is linear: no mean flow, no jets at sharp edges at high level.
- Walls are rigid: isothermal, adiabatic or lossless. No slip or temperature jump: at 1 MHz in a 6.6 µm channel (G4) real air has
  slip effects of about 1 %, so that gate checks the code, not real air.
- One gas fills the mesh. 3D, elastic walls and open space without an impedance end are not covered. Porous regions are in the boundary-layer model only. JSON documents run through
  [`acoustics.thermoviscous2d`](../simcase/acoustics_thermoviscous2d.md).
- No published table of numbers was available for comparison: the references are closed forms and `acoustics3d`.
- macOS and Windows are not verified.
