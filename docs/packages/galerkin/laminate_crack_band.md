# Laminate damage with fracture energies

**English** | [한국어](../../locales/ko/pages/packages/galerkin/laminate_crack_band.md)

`galerkin.laminate_crack_band` follows a laminated shell or flat plate through damage to its ultimate load and beyond.
Each ply softens over a strain that depends on the size of the triangle, so that a crack costs the same energy per area
on every mesh that is fine enough. With [ply discount](laminate_failure.md#a-whole-shell) that cost falls with the
element size, and so does the ultimate load.

> **Experimental.** For coupons with 6 and 10 mm holes the strength calculated with 10 teeth is 16 to 29 % above the tests, with a
> 2 mm hole and enough teeth about 20 %, and a shear
> crack that crosses the mesh lines costs up to 12 times its energy (see [Validation](#validation) and [Limits](#limits)).
> Every result with damage gives `CrackBandExperimentalWarning`. Do not use the ultimate load for allowables.

You give five strengths and five fracture energies per ply. OpenPhysics ships no values for either.

```python
import numpy as np
from galerkin.laminate_crack_band import PlyFractureEnergy, solve_crack_band_shell
from galerkin.laminate_failure import PlyStrength
from galerkin.laminated_plate import OrthotropicPly
from galerkin.mesh import rectangle_mesh
from galerkin.shell import planar_shell_mesh

ply = dict(thickness=0.131e-3, youngs_modulus=(171.42e9, 9.08e9), poisson_ratio=0.32,
           shear_modulus=(5.29e9, 5.29e9, 3e9))
layers = [OrthotropicPly(**ply, rotation=np.deg2rad(a)) for a in (0, 90, 90, 0)]
strength = PlyStrength(longitudinal_tensile_strength=2326e6, longitudinal_compressive_strength=1200e6,
                       transverse_tensile_strength=62.3e6, transverse_compressive_strength=199.8e6,
                       in_plane_shear_strength=92.3e6)
energy = PlyFractureEnergy(fiber_tension_fracture_energy=81.5e3, fiber_compression_fracture_energy=106.3e3,
                           matrix_tension_fracture_energy=277.4, matrix_compression_fracture_energy=1309.0,
                           shear_fracture_energy=787.9)                       # J/m^2

plate = planar_shell_mesh(rectangle_mesh(4e-3, 4e-3, 8, 8))
result = solve_crack_band_shell(plate, layers=layers, strengths=strength, fracture_energies=energy, tooth_count=10,
                                material_axis=(1.0, 0.0, 0.0), gauge_pressure=1e6, load_factor_window=0.02,
                                held={side: "clamped" for side in ("left", "right", "bottom", "top")}, step_limit=50)
result.load_factor, result.dissipated_energy                  # one value per step
result.event_facet, result.event_ply, result.event_mode       # what failed, and in which event_step
result.matrix_damage, result.size_ratio
```

## Method

- **Criterion.** `"hashin_rotem"` (default): fibre |s11|/X = 1; matrix (s22/Y)² + (s12/S)² = 1. `"maximum_stress"`
  is the other choice. A fracture energy needs a mode that one stress drives. Hashin's fibre tension also contains the
  shear stress, and Tsai–Wu names no mode, so those criteria are refused.
- **Stress enters as its mean square over the triangle**, not as its value at the centre. Beside a zigzag crack a
  triangle can be strained at its corners and not at its centre. For uniform stress there is no difference; elsewhere
  the first damage comes slightly earlier than in `solve_progressive_shell`.
- **Softening.** After failure a ply's stress falls along a line that encloses the energy G/l per volume. l is the
  extent of the triangle across the crack: along the fibres for a fibre crack, across them for a matrix crack. Fibre
  damage takes E₁ and ν₁₂; matrix damage takes E₂, G₁₂, G₁₃ and G₂₃.
- **Teeth.** The line is replaced by `tooth_count` sudden drops in stiffness and strength that dissipate exactly G/l
  together. Between drops the shell is linear, so every point of the path is solved directly, with nothing to converge.
  The first drop is at the ply's own strength. When tension and shear act together, G is weighted by their shares of
  the energy at the first drop and then kept.
  Fewer than 28 teeth give a warning: against 80 teeth the largest load of a [coupon with a hole](../simcase/mechanics_laminate_damage2d.md#teeth)
  was 15 % too low with 5, 10 % with 10 and 5.5 % with 20.
- **Path.** Each step finds the load factor at which the next tooth breaks. It may be lower than the one before; the
  path then follows the weakening shell. Temperatures are held. A step at load factor 0 means that the temperature
  alone broke a tooth.
- **Damaged triangles** also lose the element's artificial drilling stiffness, which would carry load across a crack.

### How small must a triangle be?

A triangle must not store more energy than the crack may dissipate: **l < 2 E G / X²**, for each mode. A larger one is
refused, naming the ply, the mode, its size and the limit. For IM7/8552 the limits are

| Fibre tension | Fibre compression | Matrix tension | Matrix compression | Shear |
|---|---|---|---|---|
| 5.2 mm | 25 mm | 1.3 mm (0.20 mm with the higher strength of a thin embedded ply) | 0.60 mm | 0.98 mm |

With `"maximum_stress"`, transverse stress and shear can reach their strengths together. Their stored energies then add,
so the limit for the matrix is lower: 0.39 mm with compression and 0.67 mm with tension.

`largest_facet_extent` gives these limits for your plies and criterion, before you make a mesh.

The method therefore suits coupons, holes and details of some centimetres, not whole panels.
`oversized_facets="lower_strength"` lowers the strength of a large triangle until it fits, with a warning. Damage then
starts too early there. `size_ratio` gives the largest size over the limit for every ply and mode, and
`strength_factor` the lowest strength used over the one given.

### Reading the result

- `ultimate_load_factor` belongs to the largest load carried. It is `None` unless the path passed that load.
- `load_carried` is the load factor. With prescribed values it is the force they need, over that of the undamaged
  shell at load factor 1.
- **Force in newtons.** If one edge is moved by d at load factor 1, the force along d is `load_carried * intact_load / d`.
  It includes the force of the held temperatures, so it need not be zero at load factor 0.
- `end` says how the path ended and `end_reason` says why, in words. `"load_drop"`: the load stayed below
  `end_load_ratio` (default 0.5) of its maximum for 10 `tooth_count` steps. `"collapse"`: almost no stiffness is left.
  `"energy_balance"`: a step missed the balance of work and energy by more than 1e-6; it is dropped. The others are
  `"no_failure"` and `"step_limit"`.
- `dissipated_energy` is what the cracks take. `released_energy` is what the shell gives up at the drops. It is larger,
  because a weakened triangle stretches while its neighbours unload, and the difference shrinks with more teeth. A
  large difference asks for more teeth.
- `load_factor_window` saves solves by letting triangles near failure lose a tooth together. Where the stress is nearly
  uniform, many rows break at once: a strip pulled across its fibres dissipated 23.8 times one crack's energy with a
  window of 0.02 and 1.19 times without, at the same ultimate load. Do not read `dissipated_energy` with a window there.
- The path goes up and down with every tooth. The largest load sits on such a peak: from 5 to 40 teeth it moved by
  2.6 % in the case below. Check it with twice as many teeth.

## Validation

The criteria were fixed before results, except where a row says post hoc; "registered, not met" marks a criterion
measured and reported, not asserted. Tests: `tests/galerkin/test_laminate_crack_band.py`. The material is IM7/8552 with
the moduli, strengths and energies of P. P. Camanho, P. Maimí and C. G. Dávila, NASA 20070035071. That report gives no
energy for matrix compression; 1.309 kJ/m² is an **assumption**, its shear energy over cos 53°, the first term of
eq. 43 of Maimí et al., NASA 20060008658. D is the dissipated energy, G the given one, w t the area of a straight crack.

**Two changes were made after first results.** Taking stress at the triangle's centre let a strip with a crack at
45° to the mesh lines dissipate 58.7 G, so the mean square replaced it; the drilling stiffness still gave 7.5 G, so
damaged triangles lose it. No criterion was changed.
Every run of the crack band below used `"hashin_rotem"`.

### The method

| Case | Criterion | Result |
|---|---|---|
| One square cell, five modes, two sizes, two mesh orientations, 2 to 20 teeth | D = G V/l within 1e-5; peak stress is the strength within 1e-9 | 1e-13; 1e-15 |
| One cell with `"maximum_stress"`, transverse stress and shear at their strengths together, 0.3, 0.58, 0.9 mm (post hoc) | D is the mix of the two energies | within 1e-5; the two larger ones need lowered strengths. Before the stricter limit the 0.58 mm cell passed unlowered and dissipated 1742 J/m² where 1309 and 788 were given |
| Force of a uniformly strained sheet, [0] with ν₁₂ = 0 and [30/−30], with and without cooling, against Σ t Q̄ (ε − α ΔT) (post hoc) | 1e-9 | met |
| First damage of [0] and [0/90]s sheets heated or cooled first, both criteria, against laminate theory (post hoc) | 1e-9 | met. Before, a ply whose residual stress was above the strength of the opposite sign broke where its stress changed sign, up to 43 % too early |
| The load factor of the criterion for 400 random states, against a scan (post hoc) | the scan's step | met |
| Every run: work = strain energy + released energy | 1e-6 | 1e-9 or better |
| Notched strip, (released − dissipated)/work with 5, 10, 20, 40 teeth | not negative, falling | 0.188, 0.099, 0.051, 0.027 |
| Strip, weak row along the mesh lines, tension on matrix and on fibres, 0.5, 0.25, 0.125 mm | D/(G w t) within 2 % of 1 | 1.000 at all sizes |
| Strip in shear with clamped ends, weak row along the mesh lines, 0.5 and 0.25 mm | D/(G w t) within 2 % of 1 | **registered, not met: 1.009, 1.756**; cracks open at the clamped corners |
| Strip in pure shear (movement across it held), weak row along the mesh lines, 0.5 and 0.25 mm | D/(G w t) within 2 % of 1 | **registered, not met: 1.000, 1.023** |
| Strip, weak row at 45° to the mesh lines, tension on fibres, 0.5 and 0.25 mm | D/(G w t) within 10 % of 1 | 1.030, 1.011 |
| Strip, weak row at 45° to the mesh lines, tension on matrix, 0.5 and 0.25 mm | D/(G w t) within 10 % of 1 | **registered, not met: 1.119, 1.043** |
| Strip in shear with clamped ends, weak row at 45° to the mesh lines, 0.5 and 0.25 mm | D/(G w t) within 10 % of 1 | **registered, not met: 1.92, 2.00** |
| Strip in pure shear, weak row at 45° to the mesh lines, 0.5 and 0.25 mm | D/(G w t) within 10 % of 1 | **registered, not met: 6.37, 7.26**; the zigzag crack stretches the fibres, and the mesh locks |
| The same on an irregular mesh of 0.5 mm, by a [document](../simcase/mechanics_laminate_damage2d.md#validation) (reported) | — | 11.8; still 12.0 and 9.7 with a row 20 and 50 % weaker, 7.0 with E₁ = E₂ |
| [45] strip pulled along its length, 0.25 mm (reported) | — | D over G times the inclined crack's area: 2.06 with mesh lines along the strip, 1.41 with mesh lines along the fibres |
| Notched strip ([90], 12 mm wide, 6 mm hole), 5, 10, 20, 40 teeth: last change of the peak load | 2 % | 1.2 % (13.74, 14.08, 13.94, 14.11 N) |
| Notched strip, changes of the peak load from one tooth count to the next | falling | **registered, not met: 2.5, 1.0, 1.2 %** |
| Notched strip, 0.38, 0.25, 0.125 mm: peak load, two finest | 3 % | 0.8 % (13.81, 13.94, 13.83 N). Ply discount: 13.81, 13.39, 12.97 N |
| Notched strip, dissipated energy, change between 0.25 and 0.125 mm | 5 % | **registered, not met: 5.8 %** |
| Notched strip, 0.125 mm, mesh turned by 45° (reported) | — | peak load 14.17 N |
| Centre crack along the fibres of a [0] sheet: peak load, 0.25 and 0.125 mm | 3 % | 2.0 % |
| Centre crack, peak load at 0.125 mm | linear elastic fracture mechanics within 10 % | **registered, not met: 1.106 times it**; falling with the mesh: 1.262, 1.128, 1.106 |
| Clamped [0/90]s plate, 40 mm wide, 2 mm thick, under pressure, 0.59 and 0.5 mm: ultimate pressure | 5 % | 2.2 % (8.94, 8.74 MPa); the deflection there equals the thickness, too much for small displacements, so this tests the mesh and not the strength of such a plate |
| Millimetres and megapascals against SI | 1e-9 | met |

### Open holes, against tests

[90/0/±45]3s IM7/8552 with a hole, pulled to failure, cooled by 155 K first, 10 teeth, element size at the hole as
given. Measured strengths are those of NASA 20070035071: 555.7, 438.7 and 373.7 MPa. The criterion was 15 %.

| Hole | Element | Calculated, 10 teeth | Against the test | With enough teeth |
|---|---|---|---|---|
| 2 mm | 0.4 mm | 582.9 MPa | +4.9 % | +18 % (estimate) |
| 2 mm | 0.2 mm | 609.9 MPa | +9.8 % | +24 % (estimate) |
| 2 mm | 0.1 mm (post hoc) | 581.8 MPa | +4.7 % | +18 % (estimate) |
| 2 mm, mesh turned by 45° | 0.2 mm | 592.8 MPa | +6.7 % | +20 % (estimate) |
| 6 mm | 0.4 mm | 534.6 MPa | **registered, not met: +21.9 %** | not run |
| 6 mm | 0.2 mm | 521.9 MPa | **registered, not met: +19.0 %** | not run |
| 10 mm | 0.4 mm | 476.8 MPa | **registered, not met: +27.6 %** | not run |

- **The size effect is too weak.** The strength falls with the hole, as it should, but the 10 mm coupon keeps 0.818 of
  the 2 mm strength where the tests keep 0.672: **registered, not met: 0.818 (0.672 ± 0.05)**. The error grows with the
  hole and is on the unsafe side. Do not use this method for the strength of a laminate with larger holes without tests
  of your own. The cause is not established; delamination is not modelled.
- **Splits that lock in the mesh are not the main cause** (post hoc, 6 mm hole, 0.2 mm, by a rule written before the runs). With
  the mesh lines along the ±45° fibres the coupon still carried 527.2 MPa (+20 %), although the energy per length of the ±45°
  splits fell to 0.58 of that with mesh lines along 0° and 90°. That control mesh gave 564.0 MPa (+29 %), so the strength
  depends on the mesh by 8 %. Open are the missing delamination and locking in several plies at once, which no single mesh
  can rule out.
- **All of these were run with the registered 10 teeth and are too low because of it.** The verdicts stand as registered. The same
  2 mm coupon as a [document](../simcase/mechanics_laminate_damage2d.md#teeth) rises from 592 to 656 MPa with 80 teeth and to about 668
  in the end, 13 % more. The estimates in the last column apply that factor to the 2 mm rows; none of them was rerun, and by them the 2 mm
  rows would be 18 to 24 % above the test and not met either.
- **It is not converged at 0.4 mm.** At 2 mm the strength moves up and down by 5 % as the mesh is refined, without a
  trend.
- The 2 mm hole had been predicted to miss, because linear softening is known to overestimate small holes. It is the
  only one that is met.
- The coupons need `oversized_facets="lower_strength"`: matrix strengths were lowered in every triangle of the 0.4 mm
  meshes. Changing the matrix strengths by +20 % and −20 % gave 622.9 and 601.1 MPa against 609.9 (2 mm hole, 0.2 mm).
- Some triangles failed in matrix compression, so the assumed energy takes part.
- Without a hole: 751.1 MPa against the measured 845.1 MPa (reported).

Eleven deliberate errors in the code, such as a crack size taken along the crack, were each caught by a test; two of
them only after a test was added.

## Limits

**It overestimates the strength of open holes: +16 to +29 % at 6 and 10 mm with 10 teeth, and more with more teeth; about +20 % at
2 mm when converged. Do not use it for allowables.**

- The shear stiffness across the thickness is that of the intact layers' equilibrium, each ply lowering it by the shear energy it held
  ([why, and what it leaves out](laminate_failure.md#the-shear-stiffness-of-damaged-layers)).
- **Mesh lines must follow the fibres wherever a ply may split along them.** Across the mesh lines a shear crack costs
  up to twelve times its energy, and with several fibre directions one mesh cannot follow them all.
- No delamination: plies crack independently and stay bonded.
- A closed crack does not regain its stiffness. Cracks run along or across the fibres only.
- The mix of transverse and shear energy is fixed when a crack starts. If the other stress then takes over, the crack costs
  the wrong energy. Estimated from the formulas for one cell: a crack that starts in tension and ends in shear costs up to 1281 J/m²
  where 788 were given (1045 if it starts in pure tension), one that starts in shear and ends in tension 209 where 277 were given.
- Small displacements; one load factor, with temperatures held.
- Triangles must be below the size limit above, or their strength is lowered.
- Cost: every tooth is a step. The 2 mm hole took 1.5 minutes at 0.4 mm and 33 minutes at 0.1 mm, the 10 mm hole
  111 minutes at 0.4 mm and the plate under pressure 128 minutes at 0.5 mm, on one thread.
- NumPy numbers only.
