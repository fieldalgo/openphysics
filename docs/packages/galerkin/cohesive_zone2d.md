# Cohesive-zone delamination of planar elastic bodies

**English** | [한국어](../../locales/ko/pages/packages/galerkin/cohesive_zone2d.md)

`galerkin.cohesive_zone2d.solve_cohesive_zone_2d` follows the quasi-static separation of
two regions of a planar P1 mesh along a straight-edged interface, under small strain, in
plane strain or plane stress. Zero-thickness interface elements carry a bilinear
traction–separation law with mixed-mode (I and II) onset and propagation and damage that
never heals. The load is a pattern of nodal forces times an unknown load factor, driven
by a controlled displacement: the load-point displacement, or an indirect one such as
the sliding at a crack mouth. Results per load step: the load–displacement curve, the
damage of every interface element, the delaminated and process-zone lengths, and the
dissipated energy, the external work and the strain energy.

```python
from galerkin.cohesive_zone2d import (CohesiveLaw2D, solve_cohesive_zone_2d,
                                      split_mesh_at_interface)

mesh, interface = split_mesh_at_interface(two_region_mesh, lower_region="lower",
                                          upper_region="upper")
law = CohesiveLaw2D(cohesive_stiffness=1e16, cohesive_normal_strength=30e6,
                    cohesive_shear_strength=42.4e6, mode_i_fracture_energy=300.0,
                    mode_ii_fracture_energy=600.0, mixed_mode_exponent=2.0)
arms = {("top_end", 1): 1.0, ("bottom_end", 1): -1.0}   # opening a double cantilever beam
result = solve_cohesive_zone_2d(mesh, youngs_modulus=70e9, poisson_ratio=0.3, plane="strain",
                                interface=interface, cohesive_law=law,
                                prescribed_displacement={("right", 0): 0.0, ("right", 1): 0.0},
                                load_pattern=arms, control_pattern=arms,
                                control_displacement=steps, initial_damage=precrack)
result.force_per_depth            # (S,) N/m, the load factor P
result.load_point_displacement    # (S,) m, the displacement work-conjugate to P
result.mean_damage                # (S, E) damage of each interface element
result.delaminated_length         # (S,) m, interface length with damage 1
result.dissipated_energy_per_depth   # (S,) J/m
```

## Inputs

- `mesh`: a `galerkin.mesh.Mesh` whose interface nodes are duplicated: each side of the
  interface has its own nodes at the same coordinates. `split_mesh_at_interface(mesh,
  lower_region=, upper_region=)` makes one from a mesh with named regions: every node of
  an edge the two regions share gets a copy for the triangles of the upper region (a
  triangle of a third region may not touch those nodes). Boundary node sets keep the
  original nodes and gain the copies; a boundary edge of an upper triangle is renumbered,
  so tags such as an arm's end edge follow the arm.
- `interface`: a `CohesiveInterface2D(lower_edges=, upper_edges=)`, matching (E, 2) node
  pairs: edge e of the lower side and edge e of the upper side have the same reference
  coordinates, end j at end j. Each side must be an edge of exactly one triangle. The
  normal points from the lower region into the upper one.
- `youngs_modulus` (Pa) and `poisson_ratio`: scalars or {region name: value};
  `plane`: `"strain"` or `"stress"`. Isotropic linear elastic regions.
- `cohesive_law`: a `CohesiveLaw2D`, see the next section.
- `prescribed_displacement`: homogeneous supports, {(node or `boundary_edges` tag,
  component): 0.0}. A nonzero value is refused: the load enters through the patterns.
- `load_pattern` f and `control_pattern` c: {(node or `boundary_edges` tag, component):
  weight}, dimensionless. A tag's weight is spread over its edges in proportion to length
  (the nodal weights of a uniform traction), so the weights of a tag sum to the given
  weight. The applied nodal forces are P f, with P (N/m) unknown.
- `control_displacement`: the sequence of values s (m) of c · u, one per load step; it may
  rise, fall (unloading) and rise again.
- `initial_damage`: None, or (E,) values in [0, 1] per interface element; 1 makes a
  pre-crack, which still resists interpenetration.
- `relative_tolerance` (default 1e-8) and `iteration_limit` (default 30) of Newton's method.

NumPy values only; text in place of a number raises `TypeError` and JAX or PyTorch values
are refused.

## The cohesive law

The separation of an interface point is `[sliding, opening]` = R (u_upper − u_lower), R the
rows (t, n) of the reference edge. With one initial stiffness K for both modes
(`cohesive_stiffness`), the normal and shear strengths N and S, the toughnesses G_Ic and
G_IIc and the exponent η ≥ 1, the law of Camanho and Dávila (NASA/TM-2002-211737) in the
form of Turon, Camanho, Costa and Dávila (Mech. Mater. 38 (2006) 1072) is

- equivalent separation λ = sqrt(⟨opening⟩² + sliding²), mode mixity B = sliding²/λ²;
- onset δ₀² = (N/K)² + ((S/K)² − (N/K)²) B^η;
- final separation δ_f = [(N/K)(2G_Ic/N) + ((S/K)(2G_IIc/S) − (N/K)(2G_Ic/N)) B^η] / δ₀;
- damage d = max over the history of δ_f (λ − δ₀) / (λ (δ_f − δ₀)), clipped to [0, 1];
- traction (1 − d) K · sliding and (1 − d) K · opening when the opening is not negative; a
  negative opening (interpenetration) takes the undamaged K whatever d (penalty contact).

The area under the curve along a proportional path is K δ₀ δ_f / 2 = G_Ic + (G_IIc − G_Ic) B^η,
the Benzeggagh–Kenane toughness. Each pure mode needs 2 G_c / strength > strength / K.
Turon et al. (Compos. A 41 (2010) 1857) show that S = N sqrt(G_IIc/G_Ic) keeps the
mixed-mode law free of energy created by a change of mode mixity; the law does not impose
it. `CohesiveLaw2D.evaluate(interface_separation=, damage=)` returns the traction, the
updated damage and the consistent tangent at given separations.

## Discretisation and solution

- Interface elements are pairs of straight edges with linear displacement, integrated at
  their two end nodes (Newton–Cotes, weight L/2 each), which avoids the traction
  oscillations Gauss integration shows with a stiff interface (Schellekens and de Borst,
  Int. J. Numer. Meth. Eng. 36 (1993) 43). Damage lives at these points.
- Each load step solves equilibrium with the constraint c · u = s by Newton's method on the
  bordered system [[K_t, −f], [cᵀ, 0]] (sparse LU), K_t the bulk stiffness plus the consistent
  tangent of the interface. A point on its damage surface takes the softening tangent.
- A step that does not converge is taken in adaptive substeps: the increment is halved,
  converged substeps are kept and the increment doubles again after a success, down to
  1/1024 of the step. Below that the controlled displacement itself snaps back (on a coarse
  interface mesh one point's failure releases more energy than the step can take), and the
  step continues under dissipation control, the arc-length method of Gutiérrez (Commun. Numer.
  Meth. Eng. 20 (2004) 19) and Verhoosel, Remmers and Gutiérrez (Int. J. Numer. Meth. Eng. 77
  (2009) 1290): the constraint (P₀ f · u − P f · u₀)/2 = τ fixes the energy the substep
  releases. After each such substep Newton tries the step's control value again from the
  more damaged state. `substep_count` and `dissipation_control_substep_count` report both.
- An indirect control follows a snap-back of the load-point displacement as long as the
  controlled quantity keeps growing: in an end-notched flexure test the crack-mouth sliding
  does, while the load-point deflection falls.

## Results

`CohesiveZone2DResult` (planar: forces and energies per metre of depth), S steps and E
interface elements:

| Field | Shape | Unit | Meaning |
|---|---|---|---|
| `control_displacement` | (S,) | m | c · u |
| `force_per_depth` | (S,) | N/m | the load factor P |
| `load_point_displacement` | (S,) | m | f · u, the work conjugate of P |
| `damage` | (S, E, 2) | 1 | damage at the two end points of each element |
| `mean_damage` | (S, E) | 1 | their mean, the damage of the element |
| `delaminated_length` | (S,) | m | interface length with damage 1 (the initial damage included) |
| `process_zone_length` | (S,) | m | interface length with 0 < damage < 1 |
| `dissipated_energy_per_depth` | (S,) | J/m | ∫ (K λ²/2) dd along each point's loading branch, exact at the substep's mode mixity |
| `external_work_per_depth` | (S,) | J/m | trapezoidal ∫ P d(f · u) over all substeps |
| `strain_energy_per_depth` | (S,) | J/m | bulk energy plus elastic interface energy |
| `iteration_count`, `substep_count`, `dissipation_control_substep_count` | (S,) | 1 | Newton iterations and substeps of the step |
| `displacement` | (N, 2) | m | last step |
| `interface_separation`, `interface_traction` | (E, 2, 2) | m, Pa | last step, [sliding, opening] at the two points |

A fully damaged point has dissipated exactly G_c(B) times its length, so the dissipated
energy divided by the toughness counts new crack length plus the partly spent process zone;
external work minus strain energy equals it within the trapezoidal error of the work.

## Validation

Pre-registered before measurement (criteria, references and tolerances) with one amendment
before measurement that added the dissipation-controlled fallback and a rounding clause.
Material: E = 70 GPa, ν = 0.3, plane strain, unit depth; K = 1e16 Pa/m, N = 30 MPa,
S = N sqrt(2), G_Ic = 300 N/m, G_IIc = 600 N/m, η = 2. Arms H = 2 mm thick; structured meshes
of square cells H/n_t, n_t = 4, 8, 16. Double cantilever beam (DCB): 60 mm long, pre-crack
20 mm, clamped far end, opened by uniform end tractions. End-notched flexure (ENF): span
100 mm, pre-crack 30 mm (a₀/L = 0.6, unstable under load-point control), loaded on a 1 mm
patch at mid-span, driven by the crack-mouth sliding.

Independent references:

- Beam theory, derived in the registration: DCB C = 8a³/(E'H³), G = 12P²a²/(E'H³),
  propagation curve P(δ) = [2(G_Ic E'I)^{3/2}/(3E'Iδ)]^{1/2} — unchanged by any constant
  crack-length correction, so it is the beam reference for the propagation branch;
  corrected beam theory (Williams 1989); ENF C = (3a³ + 2L³)/(8E'H³), G_II = 9P²a²/(16E'H³)
  (Castigliano) and its correction (Wang and Williams 1992).
- The LEFM continuum: `galerkin.elasticity.solve_elasticity` on the same meshes with a
  traction-free slit of length a, compliance from the solution and G from the J-integral of
  `galerkin.fracture.crack_tip_integrals`, on a grid of a. For ENF the free slit interpenetrates
  (K_I/K_II = +1.2), so its faces are tied in the normal direction (frictionless bilateral
  contact; then |K_I/K_II| ≤ 0.011).
- The extrapolated continuum (n_t = 16 and 32, order 2) differs from corrected beam theory by
  −6.5 % in DCB compliance and +2.3 % in DCB critical load, so those are reported, not pass/fail;
  the ENF beam formulas agree with it within 1.3 %.

No permissive reference solver with this cohesive formulation was found, so the comparisons
are analytical and against galerkin's independent LEFM path.

The registered study's results are in [the validation results](#validation-results).

## Validation results

Pending the registered measurement.

## Limits

- 2D, P1 triangles, plane strain or plane stress, isotropic linear elastic regions.
- Small displacements and rotations: the interface frame is the reference one and the bulk is
  linear (a DCB arm rotates about 0.05 rad in the study, where the references are linear too).
- P1 triangles are stiff in bending: with 4 elements through a 2 mm arm the DCB compliance is
  19 % below the extrapolated continuum, so beam-theory accuracy needs fine meshes; resolve the
  cohesive zone with several interface elements (the study used 7.6 to 43 per estimated
  cohesive-zone length).
- Straight interface edges matching node to node; one interface per call (several disjoint
  interface segments may be listed in it).
- No viscous regularisation, no rate effects, no friction on closed crack faces, no
  thermal or moisture loads, no fatigue.
- The dissipation-controlled fallback follows a snap-back of the controlled displacement;
  a turning point of the dissipation itself is not followed.
- Supports are homogeneous; the load enters only through the load pattern.
- NumPy values only (no JAX or PyTorch derivatives).
