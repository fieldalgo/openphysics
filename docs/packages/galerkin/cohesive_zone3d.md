# Cohesive-zone delamination of 3D elastic bodies

**English** | [한국어](../../locales/ko/pages/packages/galerkin/cohesive_zone3d.md)

`galerkin.cohesive_zone3d.solve_cohesive_zone_3d` follows the quasi-static separation of two
bodies of ten-node tetrahedra along a matching interface surface, under small strain. The
delamination front may take any shape in the surface. The interface law, the control of the load
and the numerical method are those of the [2D module](cohesive_zone2d.md); this page states what
differs.

```python
from galerkin.cohesive_zone3d import CohesiveLaw3D, solve_cohesive_zone_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D

mesh = QuadraticMesh3D.from_mesh(two_body_mesh)      # a Mesh3D with tags "lower" and "upper" on the interface
law = CohesiveLaw3D(cohesive_stiffness=1e16, cohesive_normal_strength=30e6,
                    cohesive_shear_strength=42.4e6, mode_i_fracture_energy=300.0,
                    mode_ii_fracture_energy=600.0, mixed_mode_exponent=2.0)
opening = {("upper_end", 2): 1.0, ("lower_end", 2): -1.0}
result = solve_cohesive_zone_3d(mesh, youngs_modulus=70e9, poisson_ratio=0.3,
                                cohesive_interface=("lower", "upper"), cohesive_law=law,
                                prescribed_displacement={("clamped", c): 0.0 for c in range(3)},
                                load_pattern=opening, control_pattern=opening,
                                control_displacement=steps, initial_damage=precrack)
result.force                # (S,) N, the load factor P
result.delaminated_area     # (S,) m^2, interface area with damage 1
result.dissipated_energy    # (S,) J
```

## Inputs

- `mesh`: a `QuadraticMesh3D`, that is straight-sided ten-node tetrahedra. Linear tetrahedra are refused: they
  are too stiff in the bending that drives most delaminations.
- `cohesive_interface`: `(lower, upper)`, two exterior face tags whose triangles coincide one to one, with separate
  node numbers on each side. The normal points out of the lower body into the upper one.
- `cohesive_law`: a `CohesiveLaw3D`, with the fields of the 2D law.
- `prescribed_displacement`: homogeneous supports, {(node or face tag, component): 0.0}, components 0, 1, 2.
- `load_pattern` f and `control_pattern` c: {(node or face tag, component): weight}, dimensionless. A tag's weight is
  spread like a uniform traction and its nodal weights sum to the given one. The applied forces are P f, P in N.
- `control_displacement`: the values (m) of c · u, one per load step; they may rise, fall and rise again.
- `initial_damage`: None, or one value in [0, 1] per row of `mesh.tagged_faces[lower]`; 1 makes a pre-crack.
- `relative_tolerance` (default 1e-8) and `iteration_limit` (default 30) of Newton's method.

## Interface elements

A pair of six-node triangles is one element. Its separation is `[sliding 1, sliding 2, opening]` along two unit
tangents and the normal, given in `interface_axes`. The law takes the length of the sliding vector for the sliding of the 2D
law, so it does not depend on the choice of tangents; modes II and III have the same strength and toughness.

The traction acts at the three edge midpoints, each with a third of the area. The corner shape functions of a six-node
triangle integrate to zero, so this is its nodal (Newton–Cotes) rule, the counterpart of the end-point rule in 2D. The corner nodes
of the interface carry no interface traction of their own; the bodies hold them.

## Solution

- Each load step solves equilibrium with c · u prescribed, by Newton's method with the consistent tangent (sparse LU of the
  body and interface stiffness), then in halved substeps, then with the damage held fixed, then under dissipation control.
- A dissipation-controlled substep counts only if its damage releases at least a tenth of the energy asked for and it does not
  pass the step's target, so the solution cannot unload to near the origin or come back from a more damaged state. If no
  such substep is found the step ends in `CohesiveConvergenceError`, which names it.
- The residual may also be accepted at four rounding units of the summed force magnitudes: after a complete separation the remaining
  force can be too small for a relative tolerance.
- The dissipated energy of a substep is the mean of the integrals of (K λ²/2) dd at the mode mixity where the point's damage last grew
  and at the end of the substep.
- A `RuntimeWarning` names the load step that moves external work minus strain and dissipated energy by more than 10 % of the final
  dissipated energy: the step is too large for the work integral, or the solution left the loading path.

## Results

`CohesiveZone3DResult`, S steps and E interface elements. Element e is row e of `mesh.tagged_faces[lower]`; its points
are the midpoints of the edges 01, 12 and 20 of that row.

| Field | Shape | Unit | Meaning |
|---|---|---|---|
| `control_displacement` | (S,) | m | c · u |
| `force` | (S,) | N | the load factor P |
| `load_point_displacement` | (S,) | m | f · u, the work conjugate of P |
| `damage`, `mean_damage` | (S, E, 3), (S, E) | 1 | damage at the points, and its mean per element |
| `delaminated_area`, `process_zone_area` | (S,) | m² | area with damage 1 (the initial damage included), and with 0 < damage < 1 |
| `dissipated_energy`, `external_work`, `strain_energy` | (S,) | J | energies since the start of the load path; bodies plus elastic interface |
| `iteration_count`, `substep_count`, `dissipation_control_substep_count` | (S,) | 1 | Newton iterations and substeps of the step |
| `displacement` | (N, 3) | m | last step |
| `interface_separation`, `interface_traction` | (E, 3, 3) | m, Pa | last step, [sliding 1, sliding 2, opening] at the points |
| `interface_axes` | (E, 3, 3) | 1 | rows: the two unit tangents and the unit normal |

## Validation

Registered before the implementation, with the references and the tolerances. E = 70 GPa, ν = 0.3, K = 1e16 Pa/m,
N = 30 MPa, S = N√2, G_Ic = 300 N/m, G_IIc = 600 N/m, η = 2. Measured on Linux with one BLAS thread by
`tests/galerkin/test_cohesive_zone3d.py`.

| Criterion | Registered | Result |
|---|---|---|
| M1 area under the curve = G_Ic + (G_IIc − G_Ic)B^η, peak = Kδ₀, for five mixities | 1e-9, 1e-12 | met |
| M2 tangent against central differences, 2000 random states less those at a kink | ≤ 1e-6 K | met |
| M3 turned tangent axes; one sliding component against `CohesiveLaw2D` | 1e-12 | met |
| M4 damage never falls, unloading is secant | 1e-12 | met |
| M5 a mixed-mode DCB turned about the interface normal and cyclically: force, dissipated energy | 1e-7 | 6.1e-13, 1.6e-12 |
| P1 uniform traction on an oblique interface: separation = traction/K at every point | 1e-8 | met |
| P2 a pair of elements separated in opening, in sliding along three tangents, and at B = 0.5: dissipated energy = G_c(B) × area | 1e-6 | 4.6e-13 |
| P3 the same in one load step past the final separation | 1e-6 | 4.6e-13 |
| I on a 14 mm DCB: damage unchanged through unloading to zero and reloading | 1e-12 | 2.2e-16 |
| the same: unloading line through the origin | 1e-6 | 2.4e-12 |
| the same: force left at zero displacement, of the peak (set knowing the 2D value, 1.05e-4) | 5e-4 | 8.6e-5 |
| the same: force after the cycle and in one step from zero | 1e-6 | 1.7e-12 |
| U the same path for specimens of 1e-9, 1e-6, 1 and 1e3 m, and for forces times 1e-9 and 1e3: force, damage, dissipated energy | 1e-6 | 8.0e-12 |

The registered P2 and P3 bodies had to be changed after the first run (post hoc; the tolerances stayed): a free block turned while it
separated, and a fully separated one floated. The block is now guided along the separation and hangs from a layer of 1 Pa.

Not measured yet: the registered double cantilever beam (DCB) and end-notched flexure (ENF) studies against 3D linear elastic
fracture mechanics with a curved front, beam theory and the 2D engine, mesh convergence, the work balance under one-sided loading and
solution times. Until then the accuracy of a delamination front and the number of elements it needs are not established.

## Limits

- Straight-sided ten-node tetrahedra, isotropic linear elastic regions, small displacements and rotations.
- One pair of tags per call, matching triangle to triangle.
- Resolve the cohesive zone, of length about (E G_Ic/N²)^{1/4} H^{3/4} for arms of thickness H, with several elements.
- `external_work` is a trapezoidal sum over the substeps: take small steps where the force changes, and a step at the earlier maximum
  when reloading.
- A direct solver factors the whole model in every Newton iteration, so time and memory grow fast with the model.
- No friction on closed faces, no rate effects, fatigue, thermal or moisture loads, and no nonzero prescribed displacements.
- NumPy values only (no JAX or PyTorch derivatives).
