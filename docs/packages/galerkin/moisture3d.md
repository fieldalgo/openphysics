# Moisture diffusion and hygroscopic swelling in 3D

**English** | [한국어](../../locales/ko/pages/packages/galerkin/moisture3d.md)

[galerkin overview](overview.md)

`galerkin.moisture3d` computes the moisture a solid absorbs (Fick's law) and the stresses of its swelling, with
or without a temperature change: `solve_transient_moisture_3d`, `solve_steady_moisture_3d` and
`solve_hygrothermal_elasticity_3d`.

```python
import numpy as np
from galerkin import box_mesh
from galerkin.mesh3d import Mesh3D
from galerkin.moisture3d import solve_hygrothermal_elasticity_3d, solve_transient_moisture_3d

box = box_mesh(5e-3, 5e-3, 1.5e-3, 5, 5, 6)                       # 1 mm of compound on 0.5 mm of copper
upper = box.nodes[box.tets].mean(axis=1)[:, 2] > 0.5e-3
mesh = Mesh3D(box.nodes, box.tets, tagged_faces=box.tagged_faces, regions=upper.astype(int),
              region_names=["copper", "compound"])
exposed = {int(i): 0.85 for i in np.unique(mesh.tagged_faces["z1"])}           # 85 % relative humidity on top
moisture = solve_transient_moisture_3d(
    mesh, diffusion_coefficient=1e-12, saturated_moisture_concentration=4.0, impermeable_regions=("copper",),
    time=np.linspace(0, 6.0e5, 61), initial_relative_humidity=0.0, prescribed_relative_humidity=exposed)
held = {(int(i), k): 0.0 for i in np.unique(mesh.tagged_faces["z0"]) for k in range(3)}
stress = solve_hygrothermal_elasticity_3d(
    mesh, relative_humidity=moisture.relative_humidity[-1], saturated_moisture_concentration=4.0,
    hygroscopic_expansion_coefficient=2e-4, impermeable_regions=("copper",),
    youngs_modulus={"copper": 120e9, "compound": 24e9}, poisson_ratio={"copper": 0.34, "compound": 0.3},
    prescribed_displacement=held)
```

## Model

The concentration C (kg/m³) jumps where two materials meet. The unknown is w = C / C_sat, with C_sat
(`saturated_moisture_concentration`) the concentration a material holds at 100 % relative humidity. By Henry's
law w is a relative humidity and continuous, and with constant coefficients in each material

C_sat ∂w/∂t = ∇·(D C_sat ∇w).

This is heat conduction with conductivity D C_sat and heat capacity C_sat; it is solved by the
[steady](thermal3d.md) and [transient](transient_heat3d.md) heat solvers (linear tetrahedra, backward Euler,
consistent storage). The free strain is β C_sat (w − w_ref) + α (T − T_ref), with β
(`hygroscopic_expansion_coefficient`, m³/kg) a scalar or, with `elasticity_tensor`, six components in the
conventions of [anisotropic solids](anisotropic_elasticity3d.md#conventions). The coupling is one way: stress
does not move moisture.

- **Materials.** D and C_sat are positive scalars or mappings over the permeable region names: every name of the
  mesh, also of a region without tetrahedra, except those in `impermeable_regions`. D may also be a symmetric positive
  definite (3, 3) tensor in m²/s on the global axes, alone or beside scalars: a laminate or a fibre-filled compound
  conducts moisture better along its plane. `galerkin.anisotropic_material.principal_tensor(principal_values=(D1, D2, D3),
  orientation=R)` makes it from the values along the material axes, the columns of R.
- **`impermeable_regions`** names what takes up no moisture (metals, dies). These elements are left out of the
  diffusion, and in the mechanics they do not swell although the nodes they share with a permeable material are
  humid. Zero is not accepted for D or C_sat.
- **Boundaries.** `prescribed_relative_humidity` maps exterior nodes to values in [0, 1], held from the first
  time on. Every other surface is sealed. To dry a body, solve again from the last state.
- **Split interfaces.** Where the nodes of an interface are numbered twice, the diffusion takes both sides as sealed
  surfaces, although `bonded_interfaces` or an elastic interface joins the same two bodies in the mechanics. The
  transient solve gives no message. For moisture to pass, mesh the materials with shared nodes.
- **Results.** `relative_humidity` (S, N); it is 0 at nodes of impermeable regions alone.
  `moisture_concentration(sample_index)` gives (T, 4) kg/m³ at the vertices of each tetrahedron, so it keeps the
  jump between materials. `moisture_mass` is in kg and `inward_moisture_mass_rate` in kg/s per node.
- **Sudden exposure.** Where the prescribed value differs from the initial one, the node takes it at once. Sample
  0 stays the initial state as given, and what the mesh stores by that change is reported as `exposure_mass`
  (it vanishes with the mesh size), so that at every sample

  `moisture_mass[k] - moisture_mass[0] = exposure_mass + Σ Δt Σ inward_moisture_mass_rate`.
- **Mechanics.** `solve_hygrothermal_elasticity_3d` takes a Mesh3D or a QuadraticMesh3D (the humidity on the
  original vertices or on all nodes) and every mechanical argument of
  [`solve_thermoelasticity_3d`](thermoelasticity3d.md); section resultants include the swelling. Give all three
  thermal arguments or none.

## Limits

- **Values outside [0, 1].** With intervals shorter than about h²/(6 D), h the element size, the nodes next to a
  sudden exposure can leave [0, 1]; the largest excursion in the tests below was 0.060. The values are returned
  as they are, and the mechanical solve accepts any finite humidity.
- **Resolve the thickness.** To get the curvature of a plate exposed on one face within 1 %, about 32 layers through
  the thickness were needed: with flat tetrahedra 2.5 mm wide in a 1 mm plate it is 2.9 % off with 8 layers, 1.2 %
  with 16 and 0.5 % with 32 (table, M8).
- **And the width, near side faces.** Flat tetrahedra are least accurate at the nodes of the sealed side faces, and
  layers alone help little there. In that plate at 2e5 s with 16 layers the largest error of w is 0.023 on the side
  faces and 0.002 inside; with 32 layers it is still 0.011 on the side faces, and in a block of elements as wide as
  they are high (16 layers) 0.003. Refine in the plane too where values near an edge matter.
- C_sat and D are constant in each material: no dependence on temperature or concentration, no non-Fickian
  uptake, and one uniform temperature during the diffusion.
- Not covered: surface mass-transfer coefficients, prescribed humidity histories, vapour pressure and
  delamination (popcorn cracking), properties that change with moisture, plane and shell models, derivatives.
- JSON documents: [`moisture.transient3d` and `mechanics.hygrothermal3d`](../simcase/moisture3d.md).

## Validation

The criteria were fixed before the implementation. References: [`refsol.moisture`](../galerkin-refsol/moisture.md)
and `refsol.laminated_plate`. Layer a: D 1e-12 m²/s, C_sat 4 kg/m³, 1 mm; layer b: 3e-12, 10, 0.5 mm. Errors are
relative. Tests: `tests/galerkin/test_moisture3d.py`, `test_moisture3d_anisotropic.py` (F4 to F6) and
`test_crosscheck_skfem_moisture3d.py`.

| | case | criterion | measured |
|---|---|---|---|
| M0 | the 150 elastic and thermoelastic arrays of [A0](anisotropic_elasticity3d.md#validation), and steady and transient heat solves | the same bytes as before | the same bytes |
| M1 | one layer exposed on both faces, 1e5 s, 8, 16, 32 elements, Δt ∝ h²; 10, 20, 40 intervals on 128 elements | L2 order ≥ 1.8, order in time ≥ 0.9, finest ≤ 0.5 % | 1.97; 0.99; 0.059 % |
| M2 | two layers exposed on both faces at 2e4, 5e4 and 2e5 s, eigenfunction series | order ≥ 1.8, finest ≤ 0.5 % | 1.85, 1.95, 1.97; 0.078 %, 0.026 %, 0.008 % |
| M3 | steady flow through two layers: w, flux, C ratio at the interface | ≤ 1e-11; ratio to 1e-12 | met |
| M4 | mass balance with an impermeable block, uneven initial state and sudden exposure; a sealed body | ≤ 1e-10 | met |
| M5 | a body with an impermeable block against the permeable part alone | ≤ 1e-12; concentration, swelling and clamped stress of the block exactly 0 | met |
| M6 | uniform swelling and heating together, free and clamped, isotropic and triclinic, P1 and P2 | free stress ≤ 1e-10, clamped ≤ 1e-11, section ≤ 1e-9 | met |
| M7 | a swollen layer (24 GPa, 0.3, β C_sat 8e-4) on an impermeable one (120 GPa, 0.34): curvature 0.79646 1/m | ≤ 1 % | 0.009 % |
| M8 | a layer exposed on one face: curvature at 1e5, 2e5 and 4e5 s, 8, 16, 32 layers | ≤ 1 % | met, **mesh chosen after results**: largest error 2.85 %, 1.20 %, 0.51 % with 640 intervals. First tries: −1.26 % (6 layers, 160 intervals), −1.33 % (8, 400), and 0.98 % (16, 160) by cancellation, not used |
| M9 | scikit-fem 12.0.2 weak forms of the diffusion and of the swelling, two materials | ≤ 1e-10 | 1.0e-15 (w), 2.3e-14 |
| M10 | five faults: C continuous, β times w, no reference humidity, tensor shear, impermeable elements that swell | each is caught | each is caught |
| M11 | refusals: humidity inputs outside [0, 1], coefficients ≤ 0, humidity on an impermeable surface, no permeable element, region names, a steady body with no prescribed humidity (named by its regions, an island behind an impermeable layer included), partial thermal arguments, text, JAX and PyTorch values | exception and message | met |

M9 uses the same mesh and intervals on both sides, so it compares the discrete equations and cannot see a
discretization error; convergence rests on M1 and M2. The registration of M8 did not fix a mesh, and the ladder in
the table was chosen after the first tries missed the limit. With 16 layers and 160 intervals the error in time
offsets the one in space; the ladder uses intervals short enough to exclude that. The limit was not changed.
| F4 | a 1 mm cube, D (4, 2, 1)e-12 m²/s along x, y, z, exposed on all six faces: the product of three series at 1e4 and 5e4 s, an eighth with 16³ cells, 250 s steps | L2 ≤ 1 % | 0.17 %, 0.035 % |
| F5 | the same mesh and tensor turned together by 30° and 40° | ≤ 1e-11 of F4 | 6.8e-15 |
| F6 | scikit-fem weak form, two materials with turned tensors, same mesh and steps (no evidence of convergence) | ≤ 1e-9 | met |
