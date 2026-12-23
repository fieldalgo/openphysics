# Laminate damage with fracture energies

**English** | [한국어](../../locales/ko/pages/packages/galerkin/laminate_crack_band.md)

`galerkin.laminate_crack_band` follows a laminated shell or flat plate through damage to its ultimate load and beyond.
Each ply softens over a strain that depends on the size of the triangle, so that a crack costs the same energy per area
on every mesh that is fine enough. With [ply discount](laminate_failure.md#a-whole-shell) that cost falls with the
element size, and so does the ultimate load.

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

The method therefore suits coupons, holes and details of some centimetres, not whole panels.
`oversized_facets="lower_strength"` lowers the strength of a large triangle until it fits, with a warning. Damage then
starts too early there. `size_ratio` gives the largest size over the limit for every ply and mode.

### Reading the result

- `ultimate_load_factor` belongs to the largest load carried. It is `None` unless the path passed that load.
- `load_carried` is the load factor. With prescribed values it is the force they need, over that of the undamaged
  shell at load factor 1.
- The path ends with `"load_drop"` when the load has stayed below `end_load_ratio` (default 0.5) of its maximum for
  10 `tooth_count` steps, or with `"collapse"`, `"no_failure"` or `"step_limit"`.
- `dissipated_energy` is what the cracks take. `released_energy` is what the shell gives up at the drops. It is larger,
  because a weakened triangle stretches while its neighbours unload, and the difference shrinks with more teeth. A
  large difference asks for more teeth.
- The path goes up and down with every tooth. The largest load sits on such a peak: from 5 to 40 teeth it moved by
  2.6 % in the case below. Check it with twice as many teeth.

