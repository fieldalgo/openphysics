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
import numpy as np
from galerkin import Mesh, rectangle_mesh
from galerkin.cohesive_zone2d import (CohesiveLaw2D, solve_cohesive_zone_2d,
                                      split_mesh_at_interface)

base = rectangle_mesh(30e-3, 4e-3, 60, 8)                  # two arms, each 2 mm thick, bonded along y = 2 mm
left, middle = base.boundary_edges["left"], 2e-3
edges = {**base.boundary_edges, "top_end": left[base.nodes[left, 1].mean(axis=1) > middle],
         "bottom_end": left[base.nodes[left, 1].mean(axis=1) < middle]}
above = base.nodes[base.triangles].mean(axis=1)[:, 1] > middle
two_region_mesh = Mesh(base.nodes, base.triangles, base.boundary, edges, above.astype(int), ["lower", "upper"])

mesh, interface = split_mesh_at_interface(two_region_mesh, lower_region="lower",
                                          upper_region="upper")
precrack = (mesh.nodes[interface.lower_edges].mean(axis=1)[:, 0] < 10e-3).astype(float)   # open over the first 10 mm
steps = np.concatenate([[0.02e-3, 0.04e-3], np.arange(0.05e-3, 0.3e-3, 0.01e-3)])         # m, the opening at the end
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
- traction (1 − d) K · sliding and (1 − d) K · opening + d K c(opening): a negative opening
  (interpenetration) takes the undamaged K whatever d (penalty contact), c = min(opening, 0) made C¹
  over |opening| < ε = 0.01 N/K (`CONTACT_BAND`): c = −(ε − opening)²/(4ε) inside. Exact penalty contact
  makes Newton's method cycle when many damaged points sit at nearly zero gap (pre-crack faces in an ENF
  test); the band removes that, and a damaged point at zero gap carries a closing traction d K ε/4
  (75 kPa for the data below, 0.25 % of N).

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
  bordered system [[K_t, −f], [cᵀ, 0]] (sparse LU of K_t), K_t the bulk stiffness plus the consistent
  tangent of the interface. A displacement-controlled step starts from the secant tangent (the elastic
  predictor); later iterations, and the dissipation-controlled substeps from their start, give a point on
  its damage surface the softening tangent.
- A step that does not converge is taken in adaptive substeps: the increment is halved,
  converged substeps are kept and the increment doubles again after a success, down to
  1/1024 of the step. Below that the rest of the step, then its half and so on down to the same limit, is tried with the damage held fixed: a
  convex problem, solved by Newton's method with a line search on its potential less the work of the
  load, for at most 200 iterations. It counts only when the law leaves every damage value unchanged
  there; otherwise nothing of it is kept or counted. It reopens faces that lie inside the closing band
  of a fully unloaded state, where the plain iteration cycles. If it does not apply, the controlled
  displacement itself snaps back (on a coarse
  interface mesh one point's failure releases more energy than the step can take), and the
  step continues under dissipation control, the arc-length method of Gutiérrez (Commun. Numer.
  Meth. Eng. 20 (2004) 19) and Verhoosel, Remmers and Gutiérrez (Int. J. Numer. Meth. Eng. 77
  (2009) 1290): the constraint (P₀ f · u − P f · u₀)/2 = τ fixes the energy the substep
  releases. The constraint also holds near the origin, where the interface has only unloaded, so a
  substep is taken only if its damage releases at least a tenth of τ (`RELEASED_FRACTION`), and one that passes the
  step's target is not taken: τ is halved instead, down to 1e-5 of its first value, then the step ends in a
  `CohesiveConvergenceError`. When the damage grows with the controlled displacement again (past the snap-back), the displacement
  control goes on from there. `substep_count` and `dissipation_control_substep_count` report both.
- An increment that may have passed over part of the path is halved, and the last point of a snap-back is let go; [the 3D page](cohesive_zone3d.md#solution)
  gives both rules. They act mostly on interfaces with few elements across the softening zone and in snap-backs.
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
| `delaminated_length` | (S,) | m | the summed length of the interface where the damage is 1, the initial damage included; not the position of a crack tip, and without the process zone ahead of it |
| `process_zone_length` | (S,) | m | interface length with 0 < damage < 1 |
| `dissipated_energy_per_depth` | (S,) | J/m | ∫ (K λ²/2) dd along each point's loading branch: the mean of the exact integrals at the mode mixity where its damage last grew and at the end of the substep |
| `external_work_per_depth` | (S,) | J/m | trapezoidal ∫ P d(f · u) over all substeps |
| `strain_energy_per_depth` | (S,) | J/m | bulk energy plus elastic interface energy |
| `softening_zone_element_count` | (S,) | 1 | fewest interface elements across the zone where the traction falls to zero, in any substep of the step, a real number; 0 if the zone is shorter than an element, inf while nothing softens |
| `iteration_count`, `substep_count`, `dissipation_control_substep_count` | (S,) | 1 | Newton iterations and substeps of the step |
| `displacement` | (N, 2) | m | last step |
| `interface_separation`, `interface_traction` | (E, 2, 2) | m, Pa | last step, [sliding, opening] at the two points |

At a constant mode mixity B a fully damaged point has dissipated exactly G_c(B) times its length, so the dissipated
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

Engine as measured: this module at the commit that adds the closing band (the registration's second
amendment); every registered run used it. The first launch, on the engine without the band, stopped in
ENF (n_t = 8, 16) and in the unloading run; its three finished runs were discarded without evaluation
(only their log lines were seen). The measured module's code has sha256 d915080b…9cff; the committed file
differs from it only in the module docstring. The first amendment, before measurement, loosened the
bitwise check of damage at the return to δ₁ to 1e-12 after a smoke test, and disclosed a 0.45 % snap-back
drop seen on the ENF n_t = 4 geometry before the registered runs.

| Criterion | Registered | Result | Verdict |
|---|---|---|---|
| M1 law: area = G_Ic + (G_IIc − G_Ic)B^η, peak = Kδ₀ (B = 0 … 1) | 1e-9, 1e-12 | ≤ 2.8e-13, ≤ 1.1e-16 | met |
| M2 tangent vs central differences, 2000 states | ≤ 1e-6 K | 2.8e-9 K | met |
| M3 unloading is secant, damage unchanged | 1e-12 | exact at the 9 openings beyond the band; at zero opening the traction is −dKε/4 = −74 989 Pa (d = 0.99985) instead of 0 | met on the criterion narrowed by the second amendment (the band; after the first launch, before any verdict) |
| D1 DCB first-step compliance vs same-mesh LEFM, n_t = 4/8/16 | ≤ 0.5 % | +0.046 / +0.057 / +0.065 % | met |
| D2 DCB P_max / P_c,LEFM(a₀), n_t = 8/16 | [0.90, 1.02] | 0.916 / 0.925 | met |
| D3 DCB propagation vs same-mesh LEFM, n_t = 8/16 | ≤ 2 % | 2.25 % / 0.57 % | registered, not met (n_t = 8) |
| D4 DCB propagation vs beam closed form P(δ), n_t = 16 | ≤ 2.5 % | 0.54 % | met |
| D5 DCB compliance vs extrapolated continuum, n_t = 16 | ≤ 2.5 % | −1.70 % | met |
| D6 cohesive mesh convergence: r(8) − r(16); e3(16) ≤ e3(8) + 0.002 | ≤ 0.01 | −0.0094; 0.57 % ≤ 2.45 % | met |
| D7 load-step halving (5 → 2.5 µm), n_t = 8 | ≤ 0.1 % | P 0.061 %, P_max 1.4e-12, delaminated length identical | met |
| L LEFM limit, n_t = 16, N = 15/30/60 MPa | e_peak decreasing; e3(60) ≤ e3(15); e_peak(60) ≤ 4 % | e_peak 11.7 / 7.5 / 4.5 %; e3 0.48 / 0.57 / 0.70 % | registered, not met (e3(60) > e3(15); e_peak(60) 4.5 % > 4 %) |
| N1 ENF first-step compliance vs tied LEFM, n_t = 4/8/16; vs SBT at 16 | ≤ 0.5 %; ≤ 3 % | +0.014 / +0.018 % / not decidable (damage at the first step); +0.51 % | met where decidable |
| N2 ENF P_max / P_c,LEFM(a₀), n_t = 8/16; vs SBT | [0.90, 1.02]; [0.88, 1.03] | 0.890 / 0.901; 0.901 | registered, not met (n_t = 8) |
| N3 ENF P(CSD) vs tied LEFM, n_t = 16/8 | ≤ 3 % / 4 % | 0.58 % / 2.26 % | met |
| N4 ENF load-point deflection drops after the peak, n_t = 4/8/16 | ≥ 0.5 % | 0.78 / 0.20 / 0.10 % (LEFM: 3.8 / 2.2 / 1.8 %) | registered, not met (n_t = 8, 16) |
| E1 W − U − D, DCB and ENF (n_t = 16) | ≤ 0.5 % of D | 1.0e-4, 6.5e-5 | met |
| E2 D increment vs G_c × new crack length (DCB 16.4 mm, ENF 10.8 mm) | ≤ 3 % | −0.22 %, −0.23 % (W − U: −0.22 %, −0.23 %) | met |
| I irreversibility under unloading and reloading, n_t = 8 | I1–I4 (I3: \|P(0)\| ≤ 1e-6 P_max) | the run stopped at its first reload step from δ = 0; post hoc to δ = 0: \|P(0)\| = 1.05e-4 P_max | registered, not decidable (I3's second clause would be registered, not met) |
| C every registered run finishes | — | all but the unloading run; dissipation-controlled substeps: DCB n_t = 4/8 60/48, DCB n_t = 16 at 60 MPa 468, step-halving run 128, others 0 | registered, not met |

**Judged again after the reload fix.** On 2026-12-22 the solve with the damage held fixed (above) was added, and
the criteria I and C were judged again as registered, on the original run (n_t = 8, to δ₁ = 1.18 mm, to 0, to δ₁,
on to 1.555 mm). The verdicts above stay as the record of the first engine. The other rows were registered before
their runs; the ENF row failed on the first version of the fix, whose line search left out the work of the load,
and was met after that correction (post hoc). All values are the larger of OpenBLAS's Haswell and SkylakeX kernels.

| Criterion | Registered | Result | Verdict |
|---|---|---|---|
| C the unloading run finishes | — | finishes; the first reload step takes 38 iterations | met |
| I1, I2 damage never decreases, unchanged through unloading and reloading | exact; 1e-12 at the return to δ₁ | exact; 6.4e-14 | met |
| I3 linear through the origin | ≤ 1e-6 | 9.2e-11 | met |
| I3, force at δ = 0 | ≤ 1e-6 P_max | 1.05e-4 P_max, the closing band's force | registered, not met |
| I4 damage grows again past δ₁; P at 1.555 mm against the run without unloading | ≤ 0.5 % | grows; 5.1e-11 | met |
| ENF, n_t = 4, unloaded to 0 and reloaded in 10 steps each after the peak | finishes; I1–I3 with ≤ 1e-12, 1e-6 | finishes; 6.0e-14, 3.4e-9 | met (post hoc) |
| Reload from 0 to 0.59 mm in 1, 5 and 20 steps, DCB n_t = 4 | P equal within 1e-6 | 3.2e-11 | met |
| That state against scikit-fem 12.0.2 (its own P1 assembly, secant springs of the reported damage) | P within 1e-6 | 7.3e-11 | met |
| Runs that already converged (DCB n_t = 4 and 8, ENF n_t = 4, the fast tests) | every result array bit-identical | identical by SHA-256; the new solve was tried and dropped 111, 89, 0 and 28 times in them (with the halving), so the ENF run does not exercise it | met |
| One step from 0, or from 0.3 δ₁, to δ₁ (registered later the same day, after such a step was found to fail; DCB n_t = 4 and 8, ENF n_t = 4 from 0) | finishes; P within 1e-6 of the secant force, damage within 1e-12 | finishes; 7.7e-11, 2.0e-13 | met |
| One step from 0 to the maximum with both arms controlled and only the upper one loaded (mixed mode), DCB n_t = 4, maximum 0.80, 0.85 and 0.90 mm (added by a review) | the same | finishes; 3.4e-11, 2.1e-13 | met |
| The row before the last to 1.05 δ₁, against a run never unloaded | finishes; P within 0.5 %, dissipated energy and damage within 1e-6 | finishes; 6.0e-11, 1.5e-10, 2.8e-10 | met |
| Work balance after 0, δ₁ and 1, 2, 4, 8 steps to 1.05 δ₁ (DCB and ENF n_t = 4) | ≤ 0.5 % of the dissipated energy at 8 steps | 0.12 % | met |
| The same, sequence over 1, 2, 4, 8 steps | never increases | DCB falls; ENF 0.117, 0.117, 0.127, 0.117 %, as in the run never unloaded | registered, not met (ENF) |

The first version of the fix tried the rest of the step only once, so a single step from 0 to δ₁ or beyond still
failed; the halving was added for it. Any accepted substep but the last advances by at least 1/1024 of the step.

Two altered solvers were run as well: without the new solve the unloading run and the ENF reload stop at their
first reload step, and with its damage check removed a DCB's force is off by 13 % and its energy balance by
0.81 % of the dissipation (gate 0.5 %).

What the numbers say:

- The cohesive engine reproduces the LEFM continuum and the beam closed form on the
  propagation branch at 30 elements per cohesive-zone length (D3, D4 at n_t = 16: 0.6 %), and
  dissipates G_c per unit of new crack within 0.25 % in mode I and in mode II (E2).
- At 15 elements per zone (n_t = 8) the propagation curve saws: 2.25 % against the 2 % registered
  for it, and the ENF peak falls 11 % below LEFM (N2). At 7.6 per zone (n_t = 4) the DCB error is
  6.9 %. Use about 30 interface elements per estimated cohesive-zone length.
- The peak loads lie 7–11 % below LEFM because the process zone forms before the peak (D2, N2).
- The ENF snap-back of the load-point deflection is followed under crack-mouth control (all steps
  converged), but its size is 0.1–0.8 % instead of LEFM's 1.8–3.8 %: the 7 mm mode-II process zone
  rounds it off (N4). This size was observed at n_t = 4 (0.45 %, coarser steps) before the
  registered runs and disclosed then; the threshold stayed.
- Unloading is exactly secant and damage is unchanged in a post hoc rerun of the unloading run up
  to δ = 0 (deviation 7e-11; the force at δ = 0 is −1.05e-4 P_max, from the closing band), but the
  first engine did not converge when reloading from the fully unloaded state; with the fix it does, and the
  force then follows the run that was never unloaded. The fast tests check this on a smaller DCB and an ENF.
- Corrected beam theory is reported only: the DCB compliance is 8.1 % below it and P_max 4.3 % below
  (the continuum itself is 6.5 % and +2.3 % from it, see the references above).

### Dissipated energy in mixed mode

Until 2026-12-23 each substep was integrated at the mode mixity of its end alone. Where the mixity changes while the
damage grows, that is a first-order error and the dissipated energy came out low. The mean of the mixity where the
point's damage last grew and that of the end replaces it (post hoc: the form was chosen after the defects of the first two
rows had been seen). Nothing in the solution uses this energy: force, damage, displacement and every other field
are bit-identical in all the runs below. D is the final dissipated energy (J/m); the defect is external work minus strain
and dissipated energy at the last step, in % of D. DCB 30 mm long, n_t = 4, to 0.85 mm.

| Run | Load step | D before → after | Defect before → after |
|---|---|---|---|
| Upper arm loaded, both controlled | 10 / 5 / 2.5 µm | 4.9594 / 4.9937 / 5.0134 → 5.0403 / 5.0371 / 5.0363 | 1.53 / 0.82 / 0.45 → −0.100 / −0.043 / −0.008 |
| Upper arm loaded and controlled | 10 / 5 / 2.5 µm | 4.6070 / 4.6491 / 4.6693 → 4.7370 / 4.7262 / 4.7241 | 2.59 / 1.60 / 1.17 → −0.222 / −0.054 / −0.007 |
| The same, n_t = 8 | 10 µm | 4.2887 → 4.4120 | 2.44 → −0.42 |
| Both arms loaded and controlled | 10 / 5 µm | 3.61931 / 3.61931 → 3.61932 / 3.61932 | 0.018 / 0.104 → 0.018 / 0.104 |
| ENF, n_t = 4, to 1.8 × the critical sliding | 1/50 of it | 12.17666 → 12.17650 | −0.103 → −0.101 |
| Reload to 1.05 δ₁, 1 / 2 / 4 / 8 steps, DCB | | 3.97530 → 3.97531 | 0.058 / 0.020 / 0.039 / 0.049 → 0.058 / 0.020 / 0.039 / 0.049 |
| The same, ENF | | 10.32349 → 10.32333 | 0.078 / 0.115 / 0.127 / 0.110 → 0.077 / 0.113 / 0.125 / 0.108 |
| Registered DCB, n_t = 16 (E2 unchanged, −0.22 %) | 5 µm | 5.7927329 → 5.7927332 | E1 1.03e-4 of D → 1.03e-4 |
| Registered ENF, n_t = 16 (E2 unchanged, −0.23 %) | registered | 8.358188 → 8.358183 | E1 6.5e-5 of D → 6.5e-5 |

With a law that does not depend on the mixity (S = N, G_IIc = G_Ic) the old form leaves 0.08 % in the first two
rows' runs (10 µm), so the mixity is what it lost. The mixity of the previous substep would not do in place of the one where the
damage last grew: after an unloading it belongs to a closed point.

### Dissipation control that left the path

Found while the dissipated energy was checked, and corrected on 2026-12-23. The dissipation control could converge
to an almost unloaded state, go on to a reversed load, pass the step's target and unload back to it, and the
solver returned that state without an error. In a 30 mm DCB (n_t = 8) with only the upper arm loaded and controlled, in 5 µm
steps, the force was too low from 0.555 mm (by 18.5 %) to 0.61 mm and the crack up to 1.75 mm too long; from 0.65 mm the force was
right again. With the two rules above:

| Run (dissipation-controlled substeps) | Before | After |
|---|---|---|
| Upper arm, n_t = 8, 5 µm: P at 0.56 mm; the run in 10 µm steps gives 13 991.6 N/m | 11 674.3 N/m | 13 991.6 N/m |
| The same: work balance at 0.85 mm, in % of the dissipated energy | −56.8 % | −0.064 % (19) |
| Registered DCB, n_t = 4, 5 µm (60) and ENF, n_t = 4 and 8 (none) | | every field bit-identical |
| Registered DCB, n_t = 8, 5 µm (48): force, in 11 of the 441 steps | up to 0.21 % too low | |
| The same: D3 (registered ≤ 2 %) | 2.25 % | 2.07 %, still not met |
| The same: D2, delaminated length of every step | 0.916 | 0.916, identical |
| Registered DCB, n_t = 8, 2.5 µm (128): D7, force against the 5 µm steps (registered ≤ 0.1 %) | 0.061 % | 2.6e-8 % |

D3's rest is the sawing of the propagation curve at 15 elements per cohesive zone; use about 30 of them.

The registered table above keeps the first engine's numbers. The 60 MPa run (n_t = 16), solved again after the correction
of the dissipated energy, gives e_peak 4.5 % as before and e3 0.68 % (0.70 % in the table): L is still not met. The runs at 15 and
30 MPa were not repeated.

The least share of τ hardly matters: 0.03, 0.1 and 0.3 give the same result to every printed digit in the upper-arm run.

A `RuntimeWarning` now names the load step that moves external work minus strain and dissipated energy by more than 10 % of the
energy dissipated up to that step (`WORK_BALANCE_WARNING`) and by more than 5 % of the largest external work so far
(`WORK_BALANCE_WORK_SHARE`). In the registered DCB (n_t = 4 and 8) and ENF (n_t = 4 and 8) runs no step moves it by more than 0.014 % of the final dissipated energy, and in the runs with one large reload step by at most 8.2 %, which the force and the damage survive. The step above moved it by 56 %.

The second condition was added on 2026-12-23. A first step that already damages the interface moves the balance by exactly
what it dissipates, however small it is: its trapezoidal work from the origin equals the strain energy. The force and the
damage are right. In the shipped DCB document, one-step paths to 0.03, 0.05 and 0.1 mm move it by 1.8, 2.6 and 4.97 % of the work and no longer
warn; a step to 0.2 mm (10.8 %) does. Larger first steps, where the crack grows, are now halved until their energy balances (see the solution rules): a step to 0.3 or
0.4 mm moves it by 2.5 and 3.7 % (37 and 73 % before) at the same force, and does not warn. When the first step is the one, the text asks for
a step that stays elastic first.

The first condition took the final dissipated energy until later on 2026-12-23, so a longer path could silence a warning: that document
to 0.2, 0.3 and 0.36 mm warned of its first step, and ten steps from 0.2 to 0.5 mm did not. Both warn now.

**The energy balance of a step need not show a jump to another equilibrium.** A step can end on a different branch, one that balances
its energies as well. Until 2026-12-23, in a 30 mm DCB (n_t = 2) with both arms loaded the same way, 0.7 above and 0.3 below, and controlled at
the load point, the last step to 770 µm gave:

| Step | Force at 770 µm | Delaminated length | Largest imbalance, of the external work | Warning |
|---|---|---|---|---|
| 10 µm | 20 055 N/m | 21.5 mm (11.5 mm more in that step) | 0.07 % | none |
| 5, 2.5, 1 and 0.5 µm | 35 624 N/m | 10.5 mm | ≤ 0.01 % | none |

The increments are checked since then ([rules](cohesive_zone3d.md#solution)), and steps of 10 µm give 35 624 N/m too. The checks cannot find every jump:
compare the force and the damage with a run in smaller steps, above all where the delaminated length jumps in one step.
A missing warning is no evidence that the path was followed.

### One solver with the 3D module

Since 2026-12-23 the law and the solution of the load path are those of the [3D module](cohesive_zone3d.md). The rules are the same as
before; the order of the sums and the factorization differ (K_t alone is factored, not the bordered system), and a residual at the rounding
error of the internal forces is accepted. The results are therefore not bit-identical. Old against new:

| Run | Largest change | Verdict |
|---|---|---|
| Registered DCB, n_t = 4 and 8, 5 µm: force; delaminated length | 2.7e-10; none | D3 2.07 %, D2 0.916, unchanged |
| Registered ENF, n_t = 4 and 8: force; delaminated length | 3.5e-10; none | unchanged |
| Registered DCB, n_t = 8, 2.5 µm: force; delaminated length | 3.6e-10; none | D7 3.2e-8 % (before 2.6e-8 %), met |
| Registered DCB at 60 MPa, n_t = 16: force; delaminated length | 6.6e-10; none | e_peak 4.5 %, e3 0.68 %: L unchanged, see [above](#dissipation-control-that-left-the-path) |
| Every solve of the test file: force, damage, interface traction | 1.2e-10, 5.1e-10, 1.1e-9 | tests unchanged |
| One of them, a 60 mm DCB reloaded from zero with a long crack: external work | 2.5e-5 | 125 dissipation-controlled substeps instead of 124; force within 1.5e-11 |

A path now ends where a part of the body that no support holds comes off, with `CohesiveConvergenceError.separated` true, by the rule of the
[3D module](cohesive_zone3d.md#solution). Paths whose supports hold both arms are not affected. Without this rule the
shared solver took an upper arm that floats away for a solution where only the lower arm is held: no force from 0.09 mm on, instead of
6,572 N/m. With it, eight such runs agree with the module's first solver to 5e-12 of the largest force up to the separation. That is the
value of those runs, not a bound: over 37 other runs of an independent review the force differs by up to 1e-8 and the damage by up to 3e-5. In one more, where the end
of the upper arm is pressed down, the first solver itself had jumped to a separated state and lost 14 % of the work; there the answer changes.

The module now also gives a `RuntimeWarning` when fewer than 2 interface elements lie across the softening zone, by the count of the
[3D page](cohesive_zone3d.md#solution). In the runs above the fewest are 5.6 (DCB, n_t = 4), 10.7 (n_t = 8), 12 and 23 (ENF), so none
warns. The jump to another equilibrium described above had 6 and did not warn either.

### A crack that the mesh cannot show

The stress ahead of a crack reaches the strength over the length of the softening zone only. Its mean over a much longer interface element can
stay below the strength at any load. Then nothing softens, the crack never grows, the force rises without limit, and the count above has nothing to
count: a document whose crack had to grow ended with damage 0 and no word.

A path that starts with a crack and ends without any new damage is therefore checked once, at the step with the largest load. The cracks are lengthened by the
row of interface elements next to them, which releases ½P²·ΔC with the compliance C = f·u/P. That energy is divided among the crack fronts by the traction before times the separation after (crack closure), and
each front's part over the area of its row, G, is compared with the fracture energy of the law at the mode mixity of that row. A larger G gives a `RuntimeWarning` with the ratio, the load step and an element length to try. The check is two linear solves (0.16 s on
the shipped DCB document with 60 times its strength); a path that softens anywhere is not checked and keeps its time and its bits.

Criteria registered before the runs, with random DCB, one-arm and end-loaded split documents of a zone far shorter than their elements. The true ratio is that of the same document on a mesh of a
quarter (2D) or half (3D) of the element size:

| Check | Threshold | Measured |
|---|---|---|
| U1 told where the true ratio is above 1.5 | all | 2D 18 of 18, 3D 5 of 5 |
| U2 told where the true ratio is below 0.7, 3D | none | 0 of 10 |
| U2 told where the true ratio is below 0.7, 2D | none | 1 of 23: **registered, not met** |
| U4 told without an initial crack, 2D | none | 0 of 40 |
| M1 two cracks, told where the true ratio is above 1.5, 2D | all | 13 of 13 |
| M2 two cracks, told where the true ratio is below 0.7, 2D | none | 1 of 16: **registered, not met** |

The false alarm of M2 has 1.1 triangles through each arm, that of U2 1.8. Such arms are too stiff: in U2, at the same displacement the force was 42 % and the ratio 1.8 times too large, 1.10
instead of 0.60. The ratio is that of the given mesh, 0.90 to 2.02 times the true one in 2D and 0.97 to 1.35 times in 3D, whose elements are quadratic. Next: refine the arms before reading a ratio between 1 and 2.
Five of the 60 documents in 2D and two of the 24 in 3D softened on their own mesh and were left out. A path whose crack grows on one part of its front only is not checked.
The division among the fronts came after an independent review: averaged over all rows, a second crack without load hid the first in 2 of 11 documents. M1 and M2 were registered on new documents after it.

## Limits

- 2D, P1 triangles, plane strain or plane stress, isotropic linear elastic regions.
- Small displacements and rotations: the interface frame is the reference one and the bulk is
  linear (a DCB arm rotates about 0.05 rad in the study, where the references are linear too).
- P1 triangles are stiff in bending: with 4 elements through a 2 mm arm the DCB compliance is
  19 % below the extrapolated continuum, so beam-theory accuracy needs fine meshes; resolve the
  cohesive zone with several interface elements (the study used 7.6 to 43 per estimated
  cohesive-zone length).
- With few interface elements across the softening zone, where the traction falls from its peak to zero, the force saws and a step can end in
  `CohesiveConvergenceError`; divide the path into more load steps, or use smaller interface elements. Fewer than two give a `RuntimeWarning`, and so does
  a crack that should have grown while [nothing softened](#a-crack-that-the-mesh-cannot-show).
- Straight interface edges matching node to node; one interface per call (several disjoint
  interface segments may be listed in it).
- No viscous regularisation, no rate effects, no friction on closed crack faces, no
  thermal or moisture loads, no fatigue.
- The dissipation-controlled fallback follows a snap-back of the controlled displacement;
  a turning point of the dissipation itself is not followed.
- Supports are homogeneous; the load enters only through the load pattern.
- `external_work_per_depth` is a trapezoidal sum over the substeps, so one large step that both reloads and adds
  damage makes it wrong: from zero to 1.05 times the largest earlier displacement in one step, by 2.0 % to 5.6 %
  of the dissipated energy in the runs below; from 0.3 times, by up to 8.2 %. The force, damage and dissipated energy are
  not affected. Put a step at the earlier maximum when you need the work: the balance then closes within 0.13 % in those runs.
- `dissipated_energy_per_depth` averages two mode mixities per substep, so where the mixity changes while the damage
  grows it keeps an error that falls with the load step ([measured](#dissipated-energy-in-mixed-mode)).
- The first reload step from zero is slow, since every smaller plain step is tried first.
- The closing band leaves a small force at zero load after unloading (1e-4 of the peak in the study).
- NumPy values only (no JAX or PyTorch derivatives).
