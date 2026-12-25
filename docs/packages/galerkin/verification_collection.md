# Verification collection: published problems to run yourself

**English** | [한국어](../../locales/ko/pages/packages/galerkin/verification_collection.md)

Each problem here has a published answer and one short script that solves it and prints the computed value beside
the published one. The scripts use only the public functions of `galerkin`. They are meant to be read: copy one and change
the geometry to start your own model. More published problems are in
[public-reference benchmarks](public_benchmarks.md); the table below lists both pages.

## Run one

From the repository root, in an environment with the packages installed ([getting started](../../getting-started/index.md)):

```sh
python examples/galerkin/verification_radiating_bar.py
```

- without an option it solves the full mesh ladder of this page;
- `--quick` solves the shorter ladder of the test suite, `--smoke` only the coarsest mesh;
- `--json FILE` also writes the numbers;
- `python examples/galerkin/verification_common.py` lists the problems.

Problems that are solved from one JSON file without Python are on [Published problems as documents](../simcase/verification_documents.md).

## All problems by field

"This page" links to a section below; the others are on the [public-reference benchmarks](public_benchmarks.md) page.

| Field | Problem | Script |
|---|---|---|
| Structure | [NAFEMS fracture tests 1.1, 2.1 and 3: cracks in plates](#nafems-fracture-tests-11-21-and-3-cracks-in-plates) (this page) | [`verification_plate_cracks.py`](../../../examples/galerkin/verification_plate_cracks.py) |
| Structure | [NAFEMS LE6: a skew plate under pressure](#nafems-le6-a-skew-plate-under-pressure) (this page) | [`verification_skew_plate.py`](../../../examples/galerkin/verification_skew_plate.py) |
| Structure | [MacNeal–Harder twisted beam](#macnealharder-twisted-beam) (this page) | [`verification_twisted_beam.py`](../../../examples/galerkin/verification_twisted_beam.py) |
| Structure | [NAFEMS test 21: frequencies of a thick plate](#nafems-test-21-frequencies-of-a-thick-plate) (this page) | [`verification_thick_plate_modes.py`](../../../examples/galerkin/verification_thick_plate_modes.py) |
| Structure | [NAFEMS tests 5, 5H and 5T: vibration of a deep beam](#nafems-tests-5-5h-and-5t-vibration-of-a-deep-beam) (this page) | [`verification_deep_beam_vibration.py`](../../../examples/galerkin/verification_deep_beam_vibration.py) |
| Structure | [MacNeal–Harder curved beam with hexahedra](#macnealharder-curved-beam-with-hexahedra) (this page) | [`verification_curved_beam.py`](../../../examples/galerkin/verification_curved_beam.py) |
| Structure | [MacNeal–Harder thick cylinder near incompressibility](#macnealharder-thick-cylinder-near-incompressibility) (this page) | [`verification_incompressible_cylinder.py`](../../../examples/galerkin/verification_incompressible_cylinder.py) |
| Structure | [NAFEMS R0031 test 1: a laminated strip in bending](#nafems-r0031-test-1-a-laminated-strip-in-bending) (this page) | [`verification_laminated_strip.py`](../../../examples/galerkin/verification_laminated_strip.py) |
| Structure | [NAFEMS R0031 test 2: a wrapped thick cylinder](#nafems-r0031-test-2-a-wrapped-thick-cylinder) (this page) | [`verification_wrapped_cylinder.py`](../../../examples/galerkin/verification_wrapped_cylinder.py) |
| Structure | [Plastic flow on a bent path of tension and shear](#plastic-flow-on-a-bent-path-of-tension-and-shear) (this page) | [`verification_tension_shear_path.py`](../../../examples/galerkin/verification_tension_shear_path.py) |
| Structure | [Bearing capacity of a strip footing](#bearing-capacity-of-a-strip-footing) (this page) | [`verification_strip_footing.py`](../../../examples/galerkin/verification_strip_footing.py) |
| Structure | [NAFEMS test 5 assembled from reduced parts](#nafems-test-5-assembled-from-reduced-parts) (this page) | [`verification_assembled_beam.py`](../../../examples/galerkin/verification_assembled_beam.py) |
| Structure | [NAFEMS FV2: a pin-ended double cross](#nafems-fv2-a-pin-ended-double-cross) (this page) | [`verification_double_cross.py`](../../../examples/galerkin/verification_double_cross.py) |
| Structure | [A blade on a spinning wheel](#a-blade-on-a-spinning-wheel) (this page) | [`verification_rotating_blade.py`](../../../examples/galerkin/verification_rotating_blade.py) |
| Structure | [A round bar under tension](#a-round-bar-under-tension) (this page) | [`verification_tensioned_bar.py`](../../../examples/galerkin/verification_tensioned_bar.py) |
| Structure | [NAFEMS FV15, FV16 and FV22: vibration of plates](#nafems-fv15-fv16-and-fv22-vibration-of-plates) (this page) | [`verification_plate_modes.py`](../../../examples/galerkin/verification_plate_modes.py) |
| Structure | [Lateral buckling of an L-bracket](#lateral-buckling-of-an-l-bracket) (this page) | [`verification_l_bracket.py`](../../../examples/galerkin/verification_l_bracket.py) |
| Structure | [NAFEMS test 5R: random vibration of a deep beam](#nafems-test-5r-random-vibration-of-a-deep-beam) (this page) | [`verification_random_beam.py`](../../../examples/galerkin/verification_random_beam.py) |
| Structure | [Biggs' beam under a response spectrum](#biggs-beam-under-a-response-spectrum) (this page) | [`verification_spectrum_beam.py`](../../../examples/galerkin/verification_spectrum_beam.py) |
| Structure | [Boron fibres in aluminium: effective constants](#boron-fibres-in-aluminium-effective-constants) (this page) | [`verification_fibre_composite.py`](../../../examples/galerkin/verification_fibre_composite.py) |
| Structure | [Critical speed of a spinning disc](#critical-speed-of-a-spinning-disc) (this page) | [`verification_spinning_disc.py`](../../../examples/galerkin/verification_spinning_disc.py) |
| Structure | [Buckling of a laminated panel with a hole](#buckling-of-a-laminated-panel-with-a-hole) (this page) | [`verification_panel_with_hole.py`](../../../examples/galerkin/verification_panel_with_hole.py) |
| Structure | [Buckling of a long cylinder under axial compression](#buckling-of-a-long-cylinder-under-axial-compression) (this page) | [`verification_long_cylinder_buckling.py`](../../../examples/galerkin/verification_long_cylinder_buckling.py) |
| Structure | [Peeling of a 3D double cantilever beam](#peeling-of-a-3d-double-cantilever-beam) (this page) | [`verification_cohesive_beam.py`](../../../examples/galerkin/verification_cohesive_beam.py) |
| Structure | [A square pad on a large block](#a-square-pad-on-a-large-block) (this page) | [`verification_square_pad.py`](../../../examples/galerkin/verification_square_pad.py) |
| Structure | [NAFEMS LE1: elliptic membrane](public_benchmarks.md) | — |
| Structure | [NAFEMS LE10: thick plate](public_benchmarks.md) | — |
| Structure | [Measured warpage of a silicon strip with copper](public_benchmarks.md) | — |
| Heat | [NAFEMS T2: a bar that radiates from its end](#nafems-t2-a-bar-that-radiates-from-its-end) (this page) | [`verification_radiating_bar.py`](../../../examples/galerkin/verification_radiating_bar.py) |
| Heat | [NAFEMS T3: a bar with an oscillating end temperature](#nafems-t3-a-bar-with-an-oscillating-end-temperature) (this page) | [`verification_transient_bar.py`](../../../examples/galerkin/verification_transient_bar.py) |
| Heat | [NAFEMS axisymmetric transient: a cylinder heated at its surface](#nafems-axisymmetric-transient-a-cylinder-heated-at-its-surface) (this page) | [`verification_cylinder_heating.py`](../../../examples/galerkin/verification_cylinder_heating.py) |
| Heat | [NAFEMS axisymmetric steady: an annulus with a heated band](#nafems-axisymmetric-steady-an-annulus-with-a-heated-band) (this page) | [`verification_heated_annulus.py`](../../../examples/galerkin/verification_heated_annulus.py) |
| Heat | [Moisture uptake of a plate](#moisture-uptake-of-a-plate) (this page) | [`verification_moisture_plate.py`](../../../examples/galerkin/verification_moisture_plate.py) |
| Heat | [NAFEMS T4: conduction with convection](public_benchmarks.md) | — |
| Flow | [A skewed lid-driven cavity](#a-skewed-lid-driven-cavity) (this page) | [`verification_skewed_cavity.py`](../../../examples/galerkin/verification_skewed_cavity.py) |
| Flow | [A triangular lid-driven cavity](#a-triangular-lid-driven-cavity) (this page) | [`verification_triangular_cavity.py`](../../../examples/galerkin/verification_triangular_cavity.py) |
| Flow | [Flow over a backward-facing step at Re = 800](#flow-over-a-backward-facing-step-at-re--800) (this page) | [`verification_backward_step.py`](../../../examples/galerkin/verification_backward_step.py) |
| Flow | [Schäfer–Turek 2D-1 and 3D-1Z: flow past a cylinder](public_benchmarks.md) | — |
| Flow | [Lid-driven cavity at Re = 1000](public_benchmarks.md) | — |
| Electromagnetics | [Resonances of the thick L-shape](#resonances-of-the-thick-l-shape) (this page) | [`verification_l_cavity_maxwell.py`](../../../examples/galerkin/verification_l_cavity_maxwell.py) |
| Electromagnetics | [Resonances of a cavity with a Fichera corner](#resonances-of-a-cavity-with-a-fichera-corner) (this page) | [`verification_fichera_cavity.py`](../../../examples/galerkin/verification_fichera_cavity.py) |
| Electromagnetics | [Variant of TEAM problem 6: a hollow sphere in a uniform field](#variant-of-team-problem-6-a-hollow-sphere-in-a-uniform-field) (this page) | [`verification_sphere_shell_eddy.py`](../../../examples/galerkin/verification_sphere_shell_eddy.py) |
| Electromagnetics | [TEAM problem 30: a three-phase induction motor](#team-problem-30-a-three-phase-induction-motor) (this page) | [`verification_induction_motor.py`](../../../examples/galerkin/verification_induction_motor.py) |
| Electromagnetics | [TEAM problem 6 as posed: a hollow sphere in an applied field](#team-problem-6-as-posed-a-hollow-sphere-in-an-applied-field) (this page) | [`verification_sphere_applied_field.py`](../../../examples/galerkin/verification_sphere_applied_field.py) |
| Electromagnetics | [TEAM problem 30 fed by voltage through a circuit](#team-problem-30-fed-by-voltage-through-a-circuit) (this page) | [`verification_motor_circuit.py`](../../../examples/galerkin/verification_motor_circuit.py) |
| Electromagnetics | [Stability of a quadrupole mass filter](#stability-of-a-quadrupole-mass-filter) (this page) | [`verification_quadrupole_filter.py`](../../../examples/galerkin/verification_quadrupole_filter.py) |
| Acoustics | [A rigid cavity with a half-height wall](#a-rigid-cavity-with-a-half-height-wall) (this page) | [`verification_baffled_cavity.py`](../../../examples/galerkin/verification_baffled_cavity.py) |
| Acoustics | [An L-shaped cavity with pressure-release sides](#an-l-shaped-cavity-with-pressure-release-sides) (this page) | [`verification_l_cavity_acoustics.py`](../../../examples/galerkin/verification_l_cavity_acoustics.py) |
| Acoustics | [End correction of a flanged pipe](#end-correction-of-a-flanged-pipe) (this page) | [`verification_flanged_pipe.py`](../../../examples/galerkin/verification_flanged_pipe.py) |
| Acoustics | [Added mass of an oscillating cube](#added-mass-of-an-oscillating-cube) (this page) | [`verification_cube_added_mass.py`](../../../examples/galerkin/verification_cube_added_mass.py) |
| Coupled | [NAFEMS T1: thermal stress around a hot spot](#nafems-t1-thermal-stress-around-a-hot-spot) (this page) | [`verification_hot_spot.py`](../../../examples/galerkin/verification_hot_spot.py) |
| Coupled | [NAFEMS fracture test 1.2: a crack opened by temperature](#nafems-fracture-test-12-a-crack-opened-by-temperature) (this page) | [`verification_thermal_crack.py`](../../../examples/galerkin/verification_thermal_crack.py) |
| Coupled | [Resonance of a piezoelectric cube](#resonance-of-a-piezoelectric-cube) (this page) | [`verification_piezoelectric_cube.py`](../../../examples/galerkin/verification_piezoelectric_cube.py) |
| Coupled | [Buoyant air in a square cavity](#buoyant-air-in-a-square-cavity) (this page) | [`verification_natural_convection.py`](../../../examples/galerkin/verification_natural_convection.py) |
| Coupled | [A thermoelectric cooler and generator](#a-thermoelectric-cooler-and-generator) (this page) | [`verification_thermoelectric_couple.py`](../../../examples/galerkin/verification_thermoelectric_couple.py) |
| Coupled | [A thermoelectric leg between copper electrodes](#a-thermoelectric-leg-between-copper-electrodes) (this page) | [`verification_thermoelectric_leg.py`](../../../examples/galerkin/verification_thermoelectric_leg.py) |
| Coupled | [A thermoelectric generator with temperature-dependent properties](#a-thermoelectric-generator-with-temperature-dependent-properties) (this page) | [`verification_thermoelectric_generator.py`](../../../examples/galerkin/verification_thermoelectric_generator.py) |
| Coupled | [Supercooling of a Peltier couple by a current pulse](#supercooling-of-a-peltier-couple-by-a-current-pulse) (this page) | [`verification_peltier_pulse.py`](../../../examples/galerkin/verification_peltier_pulse.py) |
| Coupled | [A microresonator pulled by an electrode](#a-microresonator-pulled-by-an-electrode) (this page) | [`verification_biased_resonator.py`](../../../examples/galerkin/verification_biased_resonator.py) |
| Coupled | [Thermal expansion of an alloy filled with ceramic spheres](#thermal-expansion-of-an-alloy-filled-with-ceramic-spheres) (this page) | [`verification_filled_alloy.py`](../../../examples/galerkin/verification_filled_alloy.py) |
| Coupled | [Timoshenko bimetal strip](public_benchmarks.md) | — |
| Coupled | [NAFEMS LE11: thermal stress in a solid](public_benchmarks.md) | — |
| Optics | [Focal length of a Cooke triplet](#focal-length-of-a-cooke-triplet) (this page) | [`verification_cooke_triplet.py`](../../../examples/galerkin/verification_cooke_triplet.py) |
| Optics | [Focal lengths of an achromatic doublet](#focal-lengths-of-an-achromatic-doublet) (this page) | [`verification_achromatic_doublet.py`](../../../examples/galerkin/verification_achromatic_doublet.py) |

## How to read the results

- **Where a published value comes from.** Most original reports are sold or not freely available, and we did not read
  them. Each section names the document the number was taken from. "The NAFEMS target quoted by ..." means that
  document's quotation; it does not mean that NAFEMS checked this software. Only numbers are quoted.
- **Criteria.** The tolerances and mesh ladders were fixed before the first run. A criterion outside its bound stays on
  the page with its number and is listed in the [register](../../validation/registered-not-met.md). A change made after a result is
  marked *post hoc* and does not change the verdict.
- **Tests.** The gates are in `tests/galerkin/test_verification_*.py`. They run the `--quick` ladder with coarser bounds,
  given in each section.
- **Machine.** The numbers were computed on Linux, Python 3.12, one thread. Times are from that machine only.

## Structure

### NAFEMS fracture tests 1.1, 2.1 and 3: cracks in plates

Plates of steel (E = 207 GPa, ν = 0.3, plane strain) with a crack are pulled with 100 MPa. The stress intensity factors come
from `crack_tip_integrals` and are divided by K0 = σ √(π a). **Compared with the NAFEMS R0020 targets quoted by the Abaqus
Benchmarks Guide 2016, 4.7.1, 4.7.3 and 4.7.4.**

| Plate | Quantity | Target | a/20 | a/40 | a/80 |
|---|---|---|---|---|---|
| 1.1, centre crack, a/b = 0.5, h/b = 1 | K_I/K0 | 1.325 | 1.3117 | 1.3191 | 1.3225 |
| 2.1, edge crack, a/b = 0.5, h/b = 0.5 | K_I/K0 | 3.0 | 2.8781 | 2.9169 | 2.9538 |
| 3, crack at 22.5° to the load, first model | K_I/K0 | 0.190 | 0.1785 | 0.1796 | 0.1798 |
| | K_II/K0 | 0.405 | 0.4049 | 0.4066 | 0.4076 |
| 3, crack at 67.5° to the load, first model | K_I/K0 | 1.030 | 1.0507 | 1.0559 | 1.0585 |
| | K_II/K0 | 0.370 | 0.3945 | 0.3961 | 0.3978 |
| 3, 22.5°, corrected model, *post hoc* | K_I/K0 | 0.190 | 0.1833 | 0.1845 | 0.1848 |
| | K_II/K0 | 0.405 | 0.4002 | 0.4018 | 0.4027 |
| 3, 67.5°, corrected model, *post hoc* | K_I/K0 | 1.030 | 1.0428 | 1.0478 | 1.0502 |
| | K_II/K0 | 0.370 | 0.3709 | 0.3720 | 0.3734 |

The columns give the element size at the crack tip. The rest of the plate keeps its mesh.

| Criterion, fixed before the run | Measured at a/80, first model | Verdict | Corrected model, *post hoc* |
|---|---|---|---|
| S5-a, centre crack: within 1 % | 0.19 % | met | unchanged |
| S5-a, edge crack: within 1 % | 1.54 % | **registered, not met** | unchanged |
| S5-b, 22.5°: K_I and K_II within 0.015 | 0.0102, 0.0026 | met | 0.0052, 0.0023 |
| S5-b, 67.5°: K_I within 0.015 | 0.0285 | **registered, not met** | 0.0202 |
| S5-b, 67.5°: K_II within 0.015 | 0.0278 | **registered, not met** | 0.0034 |
| S5-c: two integration rings agree to 0.5 % of K0 | 0.12 % at most | met | 0.12 % at most |

- **Edge crack.** Refining only the tip leaves the error of the coarse plate. *Post hoc*, with the whole plate refined
  too (`plate("edge crack", 80, bulk=64)`), it is 2.9823, 0.59 % below the target.
- **Support of test 3.** Our first model pulled the lower edge as well (`plate(name, 80, rollers=False)`). The source holds that edge on
  rollers, so the model was wrong, and we saw that only after the first results. The verdicts stay with the first model. The corrected model, which
  the script now uses, would bring K_II at 67.5° inside its bound; K_I stays outside.
- **67.5° crack.** Refining the whole plate does not help the corrected model either: 1.0548. On rollers the two crack
  tips differ, and the source does not say which one it means. The table gives the upper tip. The lower tip gives
  K_I 1.0275 and K_II 0.3920 on the refined plate, so there K_II is the one outside 0.015. An independent review with another method found the same:
  1.057 and 0.375 at the upper tip, 1.030 and 0.393 at the lower one. Neither tip matches both targets.
- **Centre crack.** Part of the 0.19 % is chance. The reviewer's own solution is 1.334, 0.65 % above the target, and with the whole plate refined ours passes the
  target too, to 1.3299. Both stay within 1 %.

The test runs the centre crack at a/20 and a/40 and allows 3 %.

### NAFEMS LE6: a skew plate under pressure

A rhombus with 1 m sides and angles of 30° and 150° is 0.01 m thick and carries 0.7 kPa (E = 210 GPa, ν = 0.3). Its edges are
held in deflection only. **Compared with the NAFEMS target 0.802 MPa, the largest principal stress on the lower surface at the
centre, quoted by the Abaqus Benchmarks Guide 2016, 4.2.6.**

The text of that guide prints 7.0 kPa. Its input files apply 0.7 kPa, and so does another published model of the test (Altair OS-V 0050).
We noticed this only after the first run. We had copied 7 kPa from the text into the criteria, and the first run gave 8.196 MPa at n = 128, ten times the target. We
then corrected the load to 0.7 kPa. The problem is linear, so the first run gives the values below times ten, and the result is outside both criteria with either load.

| Elements per side | Principal stress | Difference |
|---|---|---|
| 16 | 0.81298 MPa | +1.37 % |
| 32 | 0.81595 MPa | +1.74 % |
| 64 | 0.81765 MPa | +1.95 % |
| 128 | 0.81959 MPa | +2.19 % |

| Criterion, fixed before the run | Measured | Verdict |
|---|---|---|
| S1-a: within 2 % at n = 128 | 2.19 % | **registered, not met** |
| S1-b: last change at most 0.7 of the one before | 1.13 | **registered, not met** |

The verdicts stand. We looked for the cause afterwards, so what follows is *post hoc*. **This model and the target do not have the same answer.**

- **The target agrees with thin-plate theory.** A series solution of the thin-plate equation, made without `galerkin`, gives 0.8006 MPa at the centre,
  0.17 % below the target. (Its script is not part of this repository.)
- **A plate 10 mm thick, held in deflection only, gives more.** With small cells along the edges (`edge_graded`, smallest cell 0.5 mm) the values settle: 0.8168,
  0.8198 and 0.8209 MPa, 2.4 % above the target. For plates from 1 to 40 mm thick, the part above 0.8006 follows a·t^0.4 + b·t to 0.5 %. The power 0.4 is the one that the
  thin-plate singularity at a 150° corner predicts.
- **The equal cells of the ladder do not resolve the edges.** The effect lives in a strip about 3 mm wide, and the smallest cell of the ladder is 7.8 mm.
  Each refinement shows a little more of it, so the changes do not fall. Refining further moves the value away from the target: 0.8208 MPa at n = 256.
- **The measuring point is not the cause.** The centre is a node of every mesh, the shape is the same on every mesh, and the solution is smooth there. The moments of the
  six triangles around it differ by less than 0.1 % at n = 64.
- **A second code points the same way.** A separate scikit-fem program for the same model, with quartic elements, comes down from above: 0.8549, 0.8401, 0.8303,
  0.8236 and 0.8221 MPa. Its last value is 0.14 % above ours and still falls a little, so it supports the 2.4 % but does not settle the third digit.

Holding also the rotation along the edges (`solve(n, 'simply_supported')`) removes most of the thickness effect: 0.7996 MPa at n = 128 and 0.8016 MPa on the finest
graded mesh, 0.05 % below the target. The source holds the deflection only, so the verdict stays with that model. The test runs n = 16 and 32 and allows 6 %.

### MacNeal–Harder twisted beam

A beam 12 in long and 1.1 in wide twists by 90° from its clamped root to its tip (E = 29·10⁶ psi, ν = 0.22). A load of 1 lb acts at
the centre of the tip, along the tip's width (in plane) or across it (out of plane). `solve_shell` works in SI; the script converts.
**Compared with the values of MacNeal and Harder (1985) and Simo et al. (1989) quoted by the Abaqus Benchmarks Guide 2016, 2.3.7.**

| Tip displacement | Quoted | 2 × 12 | 4 × 24 | 8 × 48 | 16 × 96 | Difference |
|---|---|---|---|---|---|---|
| h = 0.32 in, in plane | 5.424·10⁻³ in | 5.4140 | 5.4255 | 5.4266 | 5.4275 | +0.06 % |
| h = 0.32 in, out of plane | 1.754·10⁻³ in | 1.7422 | 1.7529 | 1.7550 | 1.7556 | +0.09 % |
| h = 0.05 in, in plane | 1.390 in | 1.2222 | 1.3774 | 1.3871 | 1.3875 | −0.18 % |
| h = 0.05 in, out of plane | 0.3431 in | 0.3052 | 0.3397 | 0.3426 | 0.3429 | −0.07 % |

| Criterion, fixed before the run | Measured | Verdict |
|---|---|---|
| S2-a: all four within 2 % on 16 × 96 | 0.18 % at most | met |
| S2-b: the last change is smaller than the one before, for all four | yes | met |

The test runs the thick beam on the first two meshes and allows 10 %.

### NAFEMS test 21: frequencies of a thick plate

A simply supported plate of 10 × 10 × 1 m (E = 200 GPa, ν = 0.3, 8000 kg/m³) is solved as a solid with linear tetrahedra.
**Compared with the NAFEMS R0016 test 21 values quoted by the Abaqus Benchmarks Guide 2016, 4.5.9.** They come from thick-plate theory, so a
solid need not reproduce them exactly.

The text of that guide prints a thickness of 0.05 m. Its input files use 1.0 m, and so does another published model of the test (Altair OS-V 0470). A plate 0.05 m thick would have its first frequency near 2.4 Hz, not 45.9 Hz. We used 1 m from the start.

| Mode | Quoted | 2 elements in thickness | 4 | 8 | Extrapolated | Order | Difference of the extrapolated value |
|---|---|---|---|---|---|---|---|
| (1, 1) | 45.897 Hz | 59.49 | 49.85 | 46.99 | 45.78 | 1.75 | −0.26 % |
| (2, 1) | 109.41 Hz | 146.44 | 120.64 | 112.70 | 109.17 | 1.70 | −0.22 % |
| (2, 2) | 167.89 Hz | 219.83 | 183.81 | 172.76 | 167.88 | 1.71 | −0.01 % |

| Criterion, fixed before the run | Measured | Verdict |
|---|---|---|
| S3-a: extrapolated values within 1 % | 0.26 % at most | met |
| S3-b: order at least 1.5 | 1.70 at least from the three values, 1.71 at least from the errors against the quoted values | met |
| S3-c: the finest mesh within 4 % | 3.00 % at most | met |

Linear tetrahedra are too stiff in bending, so every frequency comes from above; look at the extrapolated column, not at one mesh. The model is a
quarter of the upper half of the plate, with symmetry conditions that pick one mode each. The test runs the first two meshes and allows 12 %
for the first mode.

### NAFEMS tests 5, 5H and 5T: vibration of a deep beam

A simply supported beam 10 m long with a 2 × 2 m section (E = 200 GPa, ν = 0.3, 8000 kg/m³) vibrates freely, under a harmonic load and under
a load that appears at once. The load is 1 MN/m and the damping 2 % of critical at the first mode. **Compared with the NAFEMS R0016
values quoted by the Abaqus Benchmarks Guide 2016, 4.5.1 to 4.5.3.** The beam is solved as a solid with linear tetrahedra.

| Quantity | Quoted | 2 per m | 4 per m | 8 per m | Extrapolated | Difference of the extrapolated value |
|---|---|---|---|---|---|---|
| first bending frequency | 42.65 Hz | 47.86 | 44.11 | 43.06 | 42.65 | +0.00 % |
| static displacement | 0.538 mm | 0.4229 | 0.4997 | 0.5253 | 0.5381 | +0.01 % |
| harmonic peak displacement | 13.45 mm | 10.57 | 12.57 | 13.22 | 13.53 | +0.61 % |
| harmonic peak stress | 241.9 MPa | 214.6 | 234.3 | 240.9 | 244.3 | +0.98 % |
| step-load peak displacement | 1.043 mm | 0.8223 | 0.9715 | 1.021 | 1.046 | +0.30 % |
| step-load peak stress | 18.76 MPa | 16.46 | 17.85 | 18.34 | 18.61 | −0.80 % |

The step response peaks after 0.0116 s on the finest mesh; the quoted time is 0.0117 s.

| Criterion, fixed before the run | Measured | Verdict |
|---|---|---|
| S4-a: extrapolated frequency within 1 % | 0.00 % | met |
| S4-b: extrapolated harmonic peak within 3 % | 0.61 % | met |
| S4-c: extrapolated step peak and static displacement within 2 % | 0.30 % and 0.01 % | met |
| S4-c: time of the peak on the finest mesh within 4 % | 0.9 % | met |
| S4-d: extrapolated stresses at the extreme fibre within 5 % | 0.98 % and 0.80 % | met |

One mesh is not enough here either: on the finest one the displacements are still about 2 % low. The harmonic peak is taken around the
model's own resonance. The test runs the first two meshes for the frequency (10 %) and the coarsest for the loaded cases.

### MacNeal–Harder curved beam with hexahedra

A quarter circle with radii 4.12 and 4.32 and thickness 0.1 is clamped at one end and carries a unit force at the other (E = 10⁷, ν = 0.25).
**Compared with the tip displacements of MacNeal and Harder (1985), Finite Elem. Anal. Des. 1, 3–20** (read in the paper).

| Load | Hexahedra | Published | 6 cells | 12 | 24 | 48 | Difference |
|---|---|---|---|---|---|---|---|
| in the plane | 27-node | 0.08734 | 0.08786 | 0.08832 | 0.08844 | 0.08849 | +1.31 % |
| across the plane | 27-node | 0.5022 | 0.4676 | 0.4748 | 0.4942 | 0.4950 | −1.43 % |
| in the plane | 8-node | 0.08734 | 0.07695 | 0.08696 | 0.08805 | 0.08834 | +1.15 % |
| across the plane | 8-node | 0.5022 | 0.4069 | 0.4685 | 0.4885 | 0.4952 | −1.39 % |

The section has 1 × 1 cells of 27 nodes up to 12 along the arc and 2 × 2 from 24; with 8 nodes it has n/6 × n/6.

| Criterion, fixed before the run | Measured | Verdict |
|---|---|---|
| H1-a: 27-node cells within 2 % at n = 48, both loads | 1.43 % at most | met |
| H1-b: 8-node cells within 3 % at n = 48, both loads | 1.39 % at most | met |
| H1-c: the change falls at every refinement, 27-node, both loads | across the plane 0.0072, 0.0194, 0.0008 | **registered, not met** |

- **H1-c** fails because our ladder changes the section at n = 24. *Post hoc*, with 2 × 2 cells throughout, the values are 0.4829, 0.4914, 0.4942, 0.4950 and
  the changes fall. With one cell over the section the load across the plane converges to 0.4779, 4.8 % low: the beam also twists, and one 27-node
  cell cannot follow the warping of the section. Use at least two.
- The 8-node cells of the first two meshes are tapered enough for the solver's `HexDistortionWarning`.

The test runs the 27-node cells at n = 6 and 12 and allows 2 % and 7 %.

### MacNeal–Harder thick cylinder near incompressibility

A cylinder with radii 3 and 9 in plane strain carries a unit pressure inside (E = 1000). Poisson's ratio comes close to 0.5, where an
element that locks turns far too stiff. **Compared with the displacements of the inner surface in the same paper of MacNeal and Harder (1985)**
(read in the paper; Lamé's formula gives the same digits).

| ν | Hexahedra | Published | 5 cells | 10 | 20 | Difference |
|---|---|---|---|---|---|---|
| 0.49 | 27-node | 5.0399·10⁻³ | 4.9493 | 5.0182 | 5.0346 | −0.11 % |
| 0.499 | 27-node | 5.0602·10⁻³ | 4.9690 | 5.0384 | 5.0549 | −0.11 % |
| 0.4999 | 27-node | 5.0623·10⁻³ | 4.9710 | 5.0404 | 5.0569 | −0.11 % |
| 0.49 | 8-node | 5.0399·10⁻³ | 4.9621 | 5.0202 | 5.0350 | −0.10 % |
| 0.499 | 8-node | 5.0602·10⁻³ | 4.9806 | 5.0400 | 5.0552 | −0.10 % |
| 0.4999 | 8-node | 5.0623·10⁻³ | 4.9824 | 5.0420 | 5.0572 | −0.10 % |

| Criterion, fixed before the run | Measured | Verdict |
|---|---|---|
| H2-a: within 0.5 % on 20 cells, all six | 0.11 % at most | met |
| H2-b: on 5 cells the ratio to the published value at ν = 0.4999 and at 0.49 differs by at most 1 % | 0.04 % at most | met |

Neither element locks. What is left is the same for every ν; it falls with the square of the cell size. Both kinds of cell have straight sides here. The
test runs 5 and 10 cells and allows 1 %.

### NAFEMS R0031 test 1: a laminated strip in bending

A strip of seven plies (0/90/0/90/0/90/0, 50 × 10 × 1 mm) lies on two supports and carries a line load of 10 N/mm in the middle. Every ply is
a solid of quadratic tetrahedra with the ply's own anisotropic stiffness. **Compared with the NAFEMS R0031 values quoted by the Abaqus Benchmarks Guide 2016,
4.9.1.** They come from laminate theory.

| Quantity, middle of the lower face | Quoted | 2.5 mm | 1.25 mm | 0.625 mm | Difference |
|---|---|---|---|---|---|
| bending stress | 684 MPa | 677.5 | 683.9 | 684.8 | +0.12 % |
| deflection | −1.06 mm | −1.0563 | −1.0571 | −1.0576 | −0.23 % |

| Criterion, fixed before the run | Measured at 0.625 mm | Verdict |
|---|---|---|
| N1-a: stress within 5 % | 0.12 % | met |
| N1-b: deflection within 5 % | 0.23 % | met |
| N1-c: the change falls at every refinement | 6.4, then 0.9 MPa; 0.0008, then 0.0005 mm | met |

The load is spread over 0.5 mm on each side of the middle. We do not compare the shear stress at the point D of the test: the document prints two values there
for its own solid models, and it is not clear which ply is meant. The finest mesh takes about five minutes. The test runs the coarsest and allows 5 %.

### NAFEMS R0031 test 2: a wrapped thick cylinder

A metal cylinder (23 to 25 mm) is wound with fibres that run around it (25 to 27 mm). It carries 200 MPa inside; the second case adds a temperature
rise of 130 K. **Compared with the hoop stresses at mid-length of NAFEMS R0031 (issue 2) quoted by the Abaqus Benchmarks Guide 2016,
4.9.2.** The script also has a closed form of a long cylinder with free ends.

| Case | Point (mm) | Quoted, MPa | Closed form | 1 cell a layer | 2 | 4 | Difference | 4 cells, *post hoc* reading | Difference |
|---|---|---|---|---|---|---|---|---|---|
| pressure | metal, r = 23 | 1565 | 1565.1 | 1560.5 | 1561.5 | 1562.0 | −0.19 % | 1564.8 | −0.01 % |
| pressure | metal, r = 25 | 1430 | 1429.5 | 1415.9 | 1425.2 | 1426.5 | −0.25 % | 1429.4 | −0.04 % |
| pressure | winding, r = 25 | 875 | 880.1 | 846.0 | 862.9 | 866.1 | −1.02 % | 878.4 | +0.39 % |
| pressure | winding, r = 27 | 759 | 755.6 | 745.8 | 742.0 | 743.4 | −2.06 % | 756.2 | −0.36 % |
| pressure and heating | metal, r = 23 | 1381 | 1380.5 | 1379.2 | 1378.0 | 1378.0 | −0.22 % | 1380.4 | −0.04 % |
| pressure and heating | metal, r = 25 | 1260 | 1259.2 | 1245.8 | 1255.5 | 1256.5 | −0.27 % | 1259.1 | −0.07 % |
| pressure and heating | winding, r = 25 | 1096 / 1056 | 1062.4 | 1021.9 | 1042.0 | 1045.6 | — | 1060.4 | — |
| pressure and heating | winding, r = 27 | 936 | 932.5 | 922.3 | 916.4 | 917.9 | −1.94 % | 933.3 | −0.29 % |

| Criterion, fixed before the run | Measured on 4 cells a layer | Verdict | Quadratic reading, *post hoc* |
|---|---|---|---|
| N2-a: the seven values within 2 % | 2.06 % at most | **registered, not met** | 0.39 % at most |
| N2-b: the change falls at every refinement | all seven | met | — |

- **N2-a.** The element stresses have to be carried from the middle of the elements to the surface of the layer. Our first reading fitted a straight line over the
  whole layer. In the winding the stress falls along a curve, so that reading stays about 1.6 % below the closed form on any mesh. A parabola,
  chosen after we had seen the result, follows it. The script prints the parabola and writes the straight line to `--json` too. The verdict stays with the first reading.
- **The excluded value.** For the heated case at r = 25 mm in the winding the guide prints 1096 MPa and another published model of the test (Altair) 1056 MPa. We therefore
  gave it no verdict. The closed form gives 1062 MPa and the finest mesh 1060 MPa.
- The finest mesh takes about 15 minutes. The test runs one cell a layer and allows 5 %, and holds the closed form to 1 % of the quoted values.

### Plastic flow on a bent path of tension and shear

A metal (E = 195 GPa, ν = 0.3, yield stress 181 MPa, tangent modulus 1930 MPa) is loaded on straight lines through A, B and C in the plane of tensile and shear stress. At A
the path bends, so the plastic flow turns. **Compared with the strains of the Code_Aster validation manual, V6.03.015
(isotropic hardening, analytical) and V6.03.014 (kinematic hardening, the mean of results of several codes).** Tension and shear have load paths of
their own (`load_cases`). The script also integrates the rate equations without finite elements.

| Hardening, point | Strain | Published | 25 steps a line | 50 | 100 | Rate equations | Difference from the published value |
|---|---|---|---|---|---|---|---|
| isotropic, A | xx | 1.4830·10⁻² | 1.48297 | 1.48297 | 1.48297 | 1.48297 | −0.00 % |
| | xy | 1.3601·10⁻² | 1.36014 | 1.36014 | 1.36014 | 1.36014 | +0.00 % |
| isotropic, B | xx | 3.5265·10⁻² | 3.5360 | 3.5313 | 3.5289 | 3.5265 | +0.07 % |
| | xy | 2.0471·10⁻² | 2.0281 | 2.0375 | 2.0423 | 2.0471 | −0.24 % |
| | plastic | 4.2329·10⁻² | 4.2329 | 4.2329 | 4.2329 | 4.2329 | +0.00 % |
| kinematic, B | xx | 4.066·10⁻² | 4.0716 | 4.0704 | 4.0698 | 4.0693 | +0.09 % |
| | xy | 1.978·10⁻² | 1.9748 | 1.9886 | 1.9956 | 2.0027 | +0.89 % |
| kinematic, C | xx | 4.4103·10⁻² | 4.4143 | 4.4182 | 4.4202 | 4.4222 | +0.22 % |
| | xy | 1.8913·10⁻² | 1.9057 | 1.9194 | 1.9264 | 1.9335 | +1.86 % |

| Criterion, fixed before the run | Measured at 100 steps | Verdict |
|---|---|---|
| P1-a: isotropic hardening within 0.5 % | 0.24 % at most | met |
| P1-b: kinematic hardening within 0.5 % | 1.86 % at most | **registered, not met** |
| P1-c: the difference from the rate equations falls with the steps | it halves with every doubling | met |

**P1-b: what the published numbers rest on.** We read the manual again after the result. *Post hoc*; the verdict does not change.

- **The definitions are the same.** At A our strains (tensor components, xy without the factor 2) and the back stress (18.264 and 16.869 MPa, X = 2/3 C ε_p with C = E E_T/(E − E_T)) are the
  manual's to every digit it prints. The path to A is straight, so the number of steps does not matter there.
- **Point B is a result of finite steps.** The manual says that its reference strains are the mean of the results of several codes and that each of the lines AB and BC needs at least 30 steps. Its
  first model takes 30 on each, and its tables mark the strains as non-regression values. Backward Euler with 30 steps gives its values at B exactly (4.066 and 1.978) when the tensile stress there is 257.2 MPa, the
  value of the isotropic manual. The path table of the kinematic manual says 257.3 MPa. `solve_chaboche_plasticity_3d` gives the same two numbers for 30 steps and 257.2 MPa.
- **Point C** is not explained in full. 30 steps from B give 4.4151 and 1.9085, against 4.4103 and 1.8913 in the manual; one step gives 4.4084 and 1.8847, two steps 4.4106 and 1.8924.
- **The manual's own models differ by more than our bound.** Its other element types list 4.0444 and 1.9917 at B and 4.4177 and 1.9205 at C.

So the published strains carry the error of their steps, and more steps lead away from them to the rate equations, which differ from them by 1.2 % at B and 2.2 % at C in shear. After a bend in the path,
refine the load steps: the update is of first order. The test runs 25 and 50 steps.

### Bearing capacity of a strip footing

A smooth strip of width B is pushed into weightless soil with cohesion c, a friction angle of 20° and associated flow. **Compared with Prandtl's
bearing capacity N_c = 14.83, the value 14.8 in Salençon (2002), C. R. Mécanique 330, Fig. 4** (read in the paper; 14.83 is the formula itself). The soil is a slab of quadratic tetrahedra, 6 B by 5 B, with the
Drucker–Prager cone for plane strain.

| Cells in the width B | Mean pressure / c at the last settlement | Difference |
|---|---|---|
| 4 | 16.166 | +8.98 % |
| 8 | 15.514 | +4.58 % |
| 16 | 15.257 | +2.84 % |

| Criterion, fixed before the run | Measured on 16 cells | Verdict |
|---|---|---|
| P2-a: within 3 % | 2.84 % | met |
| P2-b: from above, falling with refinement | yes | met |
| P2-c: the pressure changes by less than 0.5 % over the last fifth of the settlement | 0.08 % | met |

The plateau always lies above the exact load, because the edge of the footing is a singular point that a mesh rounds off. One mesh therefore overestimates the capacity,
by 9 % with four cells. The settlement is 0.06 B with E = 2000 c. The test runs 4 cells and allows 10 %.

### NAFEMS test 5 assembled from reduced parts

The deep beam of NAFEMS test 5 is cut into five bodies of 2 m. Three parts are reduced to their cut faces and 20 modes (Craig–Bampton): the left end, the right
end and one middle part that is used three times. **Compared with the NAFEMS R0016 value quoted by the Abaqus Benchmarks Guide 2016, 4.5.1.**

| First bending frequency, Hz | Quoted | 2 per m | 4 per m | 8 per m | Extrapolated | Difference of the extrapolated value |
|---|---|---|---|---|---|---|
| five reduced parts | 42.65 | 47.796 | 44.061 | 43.043 | 42.66 | +0.03 % |
| the whole beam on the same mesh | 42.65 | 47.796 | 44.061 | 43.043 | 42.66 | +0.03 % |

| Criterion, fixed before the run | Measured | Verdict |
|---|---|---|
| S6-a: extrapolated frequency within 1 % | 0.03 % | met |
| S6-b: within 0.1 % of the whole beam on the same mesh | 0.0003 % at most | met |
| S6-c: the change falls at every refinement | 3.74, then 1.02 Hz | met |

A support belongs to a part, which is why the two ends are parts of their own. The coarse frequencies differ a little from those of the section above: there half the
span is solved. The test runs the first two meshes and allows 4 %.

### NAFEMS FV2: a pin-ended double cross

Eight arms of 5 m with a 125 × 125 mm section meet at a point; their ends are pinned and they vibrate in their plane (E = 200 GPa, ν = 0.3, 8000 kg/m³).
**Compared with the NAFEMS values quoted by the Abaqus Benchmarks Guide 2016, 4.4.1.**

| Modes | Quoted | 2 members an arm | 4 | 8 | Largest difference |
|---|---|---|---|---|---|
| 1 | 11.336 Hz | 11.371 | 11.328 | 11.325 | −0.10 % |
| 2–8 | 17.709 Hz | 17.806–17.835 | 17.650–17.679 | 17.639–17.667 | −0.40 % |
| 9 | 45.345 Hz | 50.277 | 45.361 | 45.176 | −0.37 % |
| 10–16 | 57.390 Hz | 66.509–66.921 | 57.095–57.410 | 56.732–57.042 | −1.15 % |

| Criterion, fixed before the run | Measured with 8 members an arm | Verdict |
|---|---|---|
| V2-a: all 16 frequencies within 1 % | 1.15 % at most | **registered, not met** |
| V2-b: groups of 1, 7, 1 and 7 modes, each spread over at most 0.5 % | 0.16 % and 0.55 % | **registered, not met** |
| V2-c: the change falls at every refinement | yes | met |

**Why.** The quoted numbers are those of slender beams that do not bend in shear: a beam pinned at both ends gives 11.336 and 45.345 Hz by Euler and Bernoulli's formula, and
one clamped at the hub 17.709 and 57.390 Hz. `frame3d` includes shear and rotary inertia, and its hub can move because the arms stretch; both lower the frequencies.
*Post hoc*, with arms a tenth as thick, ten times the frequencies are 11.336, 17.709–17.710, 45.355 and 57.407–57.410 Hz. The test runs all three meshes and allows 1.5 %.

### A blade on a spinning wheel

A steel plate (328 × 28 × 3 mm, E = 217 GPa, 7850 kg/m³) stands on the rim of a rigid wheel of radius 150 mm. In case A it bends along the wheel's axis. In case B it
bends in the wheel's plane, where the centrifugal force also softens it. **Compared with the Rayleigh quotient of Lindberg (1986) quoted by the Abaqus Benchmarks Guide
2016, 1.4.7.** The elements are quadratic tetrahedra, one through the thickness.

| First frequency, Hz | Quoted | 10 × 1 cells | 20 × 2 | 40 × 2 | Difference |
|---|---|---|---|---|---|
| at rest | 23.68 | 24.36 | 24.02 | 23.92 | +1.02 % |
| A, 25 rev/s | 41.74 | 42.24 | 42.00 | 41.92 | +0.43 % |
| A, 50 rev/s | 72.10 | 72.48 | 72.24 | 72.15 | +0.07 % |
| A, 75 rev/s | 104.27 | 104.37 | 104.07 | 103.95 | −0.31 % |
| B, 25 rev/s | 33.42 | 34.04 | 33.75 | 33.65 | +0.68 % |
| B, 50 rev/s | 51.95 | 52.46 | 52.13 | 52.00 | +0.10 % |
| B, 75 rev/s | 72.44 | 72.53 | 72.10 | 71.93 | −0.70 % |

| Criterion, fixed before the run | Measured on 40 × 2 cells | Verdict |
|---|---|---|
| R1-a: all seven within 2 % | 1.02 % at most | met |
| R1-b: the change falls at every refinement | yes | met |

A Rayleigh quotient with an assumed shape lies above the exact frequency of the beam. A plate this wide is a little stiffer than a beam, which raises our value at rest. The
test runs the first mesh and allows 3 %.

### A round bar under tension

A steel bar (127 mm long, radius 2.54 mm) with simply supported ends vibrates in bending, free of load and under a tension of 4448 N. **Compared with Timoshenko (1937), quoted
by the Abaqus Benchmarks Guide 2016, 1.4.2.**

| Frequency, Hz | Quoted | 8 chords | 16 | 24 | Difference |
|---|---|---|---|---|---|
| no load, mode 1 | 596.1 | 595.8 | 595.0 | 595.0 | −0.19 % |
| no load, mode 2 | 2384.3 | 2371.4 | 2366.9 | 2366.7 | −0.74 % |
| no load, mode 3 | 5364.7 | 5293.3 | 5277.9 | 5276.9 | −1.64 % |
| tension, mode 1 | 883.0 | 885.7 | 884.0 | 883.7 | +0.08 % |
| tension, mode 2 | 2717.1 | 2709.5 | 2704.1 | 2703.5 | −0.50 % |
| tension, mode 3 | 5709.6 | 5646.5 | 5630.4 | 5629.2 | −1.41 % |

| Criterion, fixed before the run | Measured with 24 chords | Verdict |
|---|---|---|
| R2-a: modes 1, 2 and 3 within 0.5, 1.5 and 2.5 % | 0.19, 0.74 and 1.64 % | met |
| R2-b: the change falls at every refinement | yes | met |

The quoted values are those of a slender beam. Shear and rotary inertia lower the third mode of this bar by about 1.8 % by Timoshenko's own correction, so the bounds widen with
the mode. The section is a polygon with the area of the circle. The test runs 8 chords with the same bounds.

### NAFEMS FV15, FV16 and FV22: vibration of plates

Three plates with sides of 10 m (E = 200 GPa, ν = 0.3, 8000 kg/m³): a clamped rhombus of 45°, 0.05 m thick (FV15) and 1 m thick (FV22), and a square clamped on
one side (FV16, 0.05 m). **Compared with the NAFEMS values quoted by the Abaqus Benchmarks Guide 2016, 4.4.4 to 4.4.6.**

| Plate | Mode | Quoted, Hz | 32 × 32, first model | Difference | 32 × 32, short diagonal, *post hoc* | Difference |
|---|---|---|---|---|---|---|
| FV15 | 1 | 7.938 | 7.758 | −2.27 % | 7.854 | −1.06 % |
| FV15 | 2 | 12.835 | 12.569 | −2.08 % | 12.727 | −0.84 % |
| FV15 | 3 | 17.941 | 17.498 | −2.47 % | 17.711 | −1.28 % |
| FV15 | 4 | 19.133 | 18.245 | −4.64 % | 18.724 | −2.14 % |
| FV15 | 5 | 24.009 | 23.251 | −3.16 % | 23.490 | −2.16 % |
| FV15 | 6 | 27.922 | 26.584 | −4.79 % | 27.294 | −2.25 % |
| FV16 | 1 to 6 | 0.421, 1.029, 2.582, 3.306, 3.753, 6.555 | 0.418, 1.023, 2.559, 3.273, 3.722, 6.515 | −1.00 % at most | the same | — |
| FV22 | 1 | 133.95 | 131.96 | −1.49 % | 132.91 | −0.78 % |
| FV22 | 2 | 201.41 | 200.37 | −0.51 % | 201.27 | −0.07 % |
| FV22 | 3 | 265.81 | 266.44 | +0.24 % | 266.31 | +0.19 % |
| FV22 | 4 | 282.74 | 276.24 | −2.30 % | 279.58 | −1.12 % |
| FV22 | 5 | 334.45 | 338.29 | +1.15 % | 335.78 | +0.40 % |

| Criterion, fixed before the run | Measured on 32 × 32, first model | Verdict | Short diagonal, *post hoc* |
|---|---|---|---|
| P3-a: FV15 within 1.5 % | 4.79 % at most | **registered, not met** | 2.25 % at most |
| P3-a: FV16 within 1.5 % | 1.00 % at most | met | unchanged |
| P3-b: FV22 within 2 % | 2.30 % at most | **registered, not met** | 1.12 % at most |
| P3-c: the shell gives the plate's frequencies on FV16 to 1e-3 | 2·10⁻¹⁰ | met | unchanged |

**Mind the triangles.** Our first mesh cut the rhombus along its long diagonal, so every triangle had an angle of 135°. For FV15 the bound itself also leaves almost no room for a mesh: a Ritz solution of the plate with shear, which needs none, converges to 7.900, 12.812, 17.838, 18.911, 23.660 and 27.590 Hz, up to 1.45 % below the quoted values. Cut along the short diagonal, the same number of unknowns gives half the
error; the script does that now, and `solve(n, short_diagonal=False)` is the first model. This plate element is too soft on a coarse mesh and comes from below, slowly: on 64 × 64 cells with the short
diagonal the six frequencies of FV15 are 7.887, 12.789, 17.803, 18.860, 23.612 and 27.507 Hz, still up to 1.65 % low. Extrapolated from 16, 32 and 64 cells, modes 4 to 6 are 1.0 to 1.3 % below the quoted
values. The test runs 8 and 16 cells with the short diagonal and allows 5 % (FV15), 1.5 % (FV16) and 3 % (FV22).

### Lateral buckling of an L-bracket

An aluminium strip, 30 mm wide and 0.6 mm thick, forms an L with legs of 240 mm on the centre line. One end is clamped, a force in the plane pulls at the other, and
the bracket buckles sideways. **Compared with the bifurcation loads of Argyris et al. (1979), 1.155 N, and Simo et al. (1990), 1.137 N, quoted by the Abaqus
Benchmarks Guide 2016, 1.2.5.**

| Cells across a leg | Buckling load, N | Difference from 1.155 N |
|---|---|---|
| 2 | 1.18438 | +2.54 % |
| 4 | 1.18503 | +2.60 % |
| 8 | 1.18521 | +2.61 % |

| Criterion, fixed before the run | Measured with 8 cells | Verdict |
|---|---|---|
| B1-a: within 5 % of 1.155 N | 2.61 % | met |
| B1-b: the change falls at every refinement | 0.00065, then 0.00018 N | met |

The result has converged, so the difference is not the mesh. The two published loads come from nonlinear calculations and differ from each other by 1.6 %; ours is a linear
buckling load, which ignores the deflection before buckling. The guide's own shell models give 1.18 to 1.22 N. The test runs 2 and 4 cells and allows 5 %.

### NAFEMS test 5R: random vibration of a deep beam

The deep beam of NAFEMS test 5 carries a uniform random force of 1 MN/m with a spectral density of 1 per Hz and 2 % damping. **Compared with the NAFEMS R0016 values
quoted by the Abaqus Benchmarks Guide 2016, 4.5.4.** `solve_random_vibration_3d` shakes the supports instead: a base acceleration of 31.25 m/s² makes the
same force on the beam's mass, and the displacement relative to the supports is the one asked for.

| Quantity | Quoted | 2 per m | 4 per m | 8 per m | Extrapolated | Difference of the extrapolated value |
|---|---|---|---|---|---|---|
| peak displacement density, mm²/Hz | 180.90 | 113.2 | 158.0 | 174.6 | 184.4 | +1.9 % |
| peak stress density, (N/mm²)²/Hz | 58516 | 46372 | 54670 | 57921 | 60014 | +2.6 % |
| frequency of the peak, Hz | 42.65 | 47.86 | 44.09 | 43.05 | 42.65 | −0.01 % |

| Criterion, fixed before the run | Measured | Verdict |
|---|---|---|
| D1-a: extrapolated displacement density within 4 % | 1.9 % | met |
| D1-b: extrapolated stress density within 8 % | 2.6 % | met |
| D1-c: frequency within 1 % | 0.94 % on the finest mesh, 0.01 % extrapolated | met |

A density grows with the square of the amplitude, so its error is twice that of the harmonic response of the same beam. The document type `mechanics.random_vibration3d` calls this solver; it
offers no support that holds a face only across the beam, so the script calls the solver itself. The test runs the first two meshes and allows 15 %.

### Biggs' beam under a response spectrum

A steel beam (240 in long, section 1.4577 × 14 in) stands on two supports that move together; the response spectrum is that of a base acceleration that falls from +g to −g
in 0.1 s. **Compared with Biggs (1964), Introduction to Structural Dynamics, quoted by the Abaqus Benchmarks Guide 2016, 1.4.8.** Only the first mode is used.

| Quantity | Quoted | 2 cells over half the depth | 4 | 8 | Extrapolated | Difference of the extrapolated value |
|---|---|---|---|---|---|---|
| frequency, Hz | 6.1 | 6.809 | 6.260 | 6.115 | 6.062 | −0.6 % |
| participation factor | 1.27324 | 1.2697 | 1.2699 | 1.2701 | — | −0.25 % (finest) |
| displacement at mid-span, mm | 14.2 | 10.00 | 12.87 | 13.81 | 14.27 | +0.5 % |
| stress at mid-span, MPa | 140.4 | 109.0 | 128.1 | 134.7 | 138.1 | −1.6 % |

| Criterion, fixed before the run | Measured | Verdict |
|---|---|---|
| D2-a: extrapolated frequency within 1 % | 0.6 % | met |
| D2-b: extrapolated displacement and stress within 3 % | 0.5 % and 1.6 % | met |
| D2-c: participation factor within 1 % | 0.25 % | met |

The linear tetrahedra are too stiff in bending: on the finest mesh the displacement is still 2.7 % and the stress 4.1 % low. The spectrum itself changes with the frequency, which adds to the error. As above, the script calls the
solver of the document type `mechanics.response_spectrum3d`. The test runs 4 cells and allows 12 %.

### Boron fibres in aluminium: effective constants

A square array of boron fibres (379.3 GPa, ν = 0.1) fills 47 % of an aluminium matrix (68.3 GPa, ν = 0.3). `homogenize_elasticity` gives the stiffness of the composite from one periodic cell.
**Compared with the values of Sun and Vaidya (1996) quoted in arXiv:1703.03930, Table 3.** Axis 1 lies along the fibres here. The table has the fibres along axis 3, so its G23 is our G12 (54.2 GPa) and its G12 our G23 (45.7 GPa).

| Constant | Quoted | 16 cells around the fibre | 32 | 64 | Difference |
|---|---|---|---|---|---|
| E₁ | 214 GPa | 215.46 | 215.37 | 215.34 | +0.63 % |
| E₂ | 143 GPa | 149.06 | 145.52 | 144.38 | +0.96 % |
| G₁₂ | 54.2 GPa | 55.72 | 54.71 | 54.46 | +0.48 % |
| G₂₃ | 45.7 GPa | 48.65 | 46.62 | 46.03 | +0.73 % |
| ν₁₂ | 0.195 | 0.1929 | 0.1941 | 0.1944 | −0.29 % |
| ν₂₃ | 0.253 | 0.2364 | 0.2492 | 0.2535 | +0.20 % |

| Criterion, fixed before the run | Measured with 64 cells | Verdict |
|---|---|---|
| M3-a: all six within 3 % | 0.96 % at most | met |
| M3-b: the change falls at every refinement | yes | met |

The authors quoted in that table differ by up to 15 % in the shear moduli, so an agreement below 1 % says that the models are the same, not that a real composite is known that well. The test runs 16 and 32
cells and allows 3 %.

### Critical speed of a spinning disc

A steel disc, 24 in across and 0.12 in thick, is clamped on a hub of 6 in and spins. A load that stands still in space excites the mode with two nodal diameters when its frequency on the disc is twice the speed.
**Compared with Dugdale (1966), quoted by the Ansys Verification Manual 2026 R1, VM301.** One quadratic tetrahedron lies through the thickness.

| Cells along the radius × around | Critical speed, rpm | Difference from 2650 rpm |
|---|---|---|
| 4 × 24 | 3296.8 | +24.4 % |
| 8 × 48 | 2756.9 | +4.0 % |
| 16 × 96 | 2653.8 | +0.14 % |

| Criterion, fixed before the run | Measured on 16 × 96 | Verdict |
|---|---|---|
| K1-a: within 1.5 % | 0.14 % | met |
| K1-b: the change falls at every refinement | 540, then 103 rpm | met |

A thin disc needs a fine mesh in its plane: tetrahedra much wider than thick are too stiff. The last change is still 4 %, so the small difference on the finest mesh is partly luck; the manual's own models give 2631 rpm (shell) and
2673 rpm (solid). This speed is not one of `critical_speeds_3d`, where the frequency on the disc is zero. The full ladder takes about three minutes. The test runs 8 × 48 cells and allows 5 %.

### Buckling of a laminated panel with a hole

A graphite-epoxy panel of 16 plies (radius 15 in, 14 in long) with a hole of 2 in is shortened between its ends. **Compared with the shell elements S9R5 of the Abaqus Example Problems Guide 2016, 1.2.2; both that model and
Stanley's (1985) are computed values.** The membrane forces of the shortened panel are given to the buckling solution.

| Quantity | S9R5 | Stanley | 4 rings of cells | 8 | 16 | Difference from S9R5 | 32, *post hoc* |
|---|---|---|---|---|---|---|---|
| force at 0.803 mm, kN | 100.2 | 100 | 90.17 | 98.09 | 99.87 | −0.33 % | 100.15 |
| first load, kN | 113.4 | 107.0 | 85.88 | 101.55 | 108.26 | −4.54 % | 109.97 |
| second load, kN | 117.6 | 109.6 | 87.52 | 104.23 | 111.00 | −5.61 % | 112.46 |
| third load, kN | 120.3 | 116.2 | 92.75 | 108.02 | 115.32 | −4.14 % | 117.34 |

| Criterion, fixed before the run | Measured on 16 rings | Verdict |
|---|---|---|
| L1-a: force within 1.5 % | 0.33 % | met |
| L1-b: first load within 5 % of S9R5 | 4.54 % | met |
| L1-c: second and third load within 5 % of S9R5 | 5.61 % and 4.14 % | **registered, not met** |
| L1-d: the change of the first load falls at every refinement | 15.7, then 6.7 kN | met |

The loads rise with the mesh, and 16 rings are not yet enough. On 32 rings, solved afterwards, the second load is 4.4 % below S9R5. No change is planned: the full ladder stays at 16 rings. On 32 rings all our loads lie between the two published sets, which differ from each other by up to 7 %. Two choices of
ours matter. The end that moves is held while the panel buckles, although the reference lets it move as a whole; this can only raise the loads. The plies' angles count from the hoop direction, as Abaqus takes them when its input names no
direction; counted from the axis, the first load on 16 rings is 105.9 kN. The test runs 8 rings and allows 13 %.

### Buckling of a long cylinder under axial compression

A steel cylinder (20.32 m long, radius 2.54 m, wall 6.35 mm) is pressed along its axis. **Compared with the table of Timoshenko and Gere (1961) in the Abaqus Benchmarks Guide 2016, 1.2.3:** 0.281 GPa, with four waves around and one half-wave
along. A quarter of the circumference and half of the length are solved. This model leaves out odd numbers of waves around and even numbers of half-waves along. Its next value in the table is 0.305 GPa; that of the whole cylinder is 0.298 GPa, with five waves and two half-waves.

| Cells around the quarter | Critical stress, GPa | Difference from 0.281 GPa | Mode |
|---|---|---|---|
| 16 | 0.2775 | −1.23 % | (4, 1) |
| 32 | 0.2799 | −0.40 % | (4, 1) |
| 64 | 0.2805 | −0.17 % | (4, 1) |

| Criterion, fixed before the run | Measured with 64 cells | Verdict |
|---|---|---|
| C1-a: within 2 % | 0.17 % | met |
| C1-b: four waves around, one half-wave along | the same | met |
| C1-c: the change falls at every refinement | 0.0023, then 0.0006 GPa | met |

This is the load of the perfect cylinder. A real one can fail far below it. A sector whose symmetry planes are oblique cannot be held, so a quarter is the smallest model. The full ladder takes about half an hour and 5.5 GB, nearly all of it on 64 cells; `--quick` takes two minutes.
The test runs 16 cells and allows 3 %.

### Peeling of a 3D double cantilever beam

Two arms (20 mm long, 6 mm wide, 1.95 mm thick, E = 100 MPa, ν = 0) are bonded except for 5 mm and pulled apart. **Compared with Code_Aster, validation manual V6.04.199 (SSNV199), models E and F. These are another program's
solutions, not measurements.** The table gives the force on an arm in N.

| Opening of an arm, mm | Code_Aster | Elements of 1 mm | 0.5 mm | Difference | 1/3 mm, *post hoc* |
|---|---|---|---|---|---|
| 5.008 (E) | 6.7885 | 6.6449 | 6.7903 | +0.03 % | 6.8029 |
| 6.973 (E) | 5.7577 | 5.9404 | 5.6997 | −1.01 % | 5.7381 |
| 9.126 (E) | 4.9328 | 4.9930 | 5.0045 | +1.45 % | 5.0182 |
| 4.851 (F) | 6.8909 | 6.7901 | 6.9248 | +0.49 % | 6.9096 |
| 6.746 (F) | 5.8339 | 5.8799 | 5.8361 | +0.04 % | 5.8404 |
| 8.928 (F) | 5.0648 | 5.0494 | 5.0557 | −0.18 % | 5.0700 |

| Criterion, fixed before the run | Measured | Verdict |
|---|---|---|
| I1-a: within 3 % at the first two openings of each model, 4 % at the third | 1.01 % and 1.45 % at most, 0.5 mm | met |
| I1-b: the two meshes differ by less than 1 % | 4.2 % at most | **registered, not met** |

Elements of 1 mm are too long for this interface: the force rises and falls a little each time the crack passes a row of elements. Between 0.5 and 1/3 mm, solved afterwards, the largest change is 0.7 %. No change is planned: the full ladder stays at 1 and 0.5 mm. The manual says that half a beam needs half the
fracture energy, but its input gives the half model the full 0.9 N/mm; the whole interface therefore has 1.8 N/mm here. The test runs elements of 1 mm and allows 4 %.

### A square pad on a large block

A uniform pressure acts on a square of side 2a on the flat top of an elastic block (ν = 0.3). **Compared with Steinbrenner's factors for a half-space as tabulated by Bowles, *Foundation Analysis and Design*, table 5-2.** The book itself was not checked: the table was read as text in a copy of its pages at slideshare.net
(document 120123880), and its rows used here agree with Steinbrenner's closed form. The adaptive solver starts from cells of 4a, so the first meshes do not even resolve the pad. Settlements are in units of a p (1 − ν²)/E.

| Difference of settlement | Published | 5,592 nodes | 18,071 | 60,337 | Difference |
|---|---|---|---|---|---|
| centre minus the point a below it | 0.7577 | 0.7592 | 0.7582 | 0.7585 | +0.10 % |
| centre minus the point 2a below it | 1.2863 | 1.2819 | 1.2858 | 1.2867 | +0.03 % |
| centre minus corner | 1.120 | 1.1190 | 1.1210 | 1.1218 | +0.16 % |
| the same, closed form for infinite depth (our own) | 1.1222 | 1.1190 | 1.1210 | 1.1218 | −0.03 % |

| Criterion, fixed before the run | Measured on the finest | Verdict |
|---|---|---|
| S1-a: centre minus 2a below within 2 % | 0.03 % | met |
| S1-b: centre minus a below within 3 % | 0.10 % | met |
| S1-c: centre minus corner within 2 % | 0.16 % | met |
| S1-d: the change of each falls | 0.0010 to 0.0003; 0.0039 to 0.0009; 0.0020 to 0.0009 | met |

The block is 32a in each direction and held at its base, so it is not a half-space. Differences between nearby points hardly feel that; a settlement itself would be about 2 % too small, by an estimate. The factors have three digits, which is up to 0.4 % of the
smallest. The table's last row, used for the corner, is for a depth of 500 times the side. The full ladder takes 100 s. The test stops at 5,000 nodes and allows 1 %.

## Heat

### NAFEMS T2: a bar that radiates from its end

A 0.1 m bar (k = 55.6 W/(m K)) is held at 1000 K at one end. The other end radiates to 300 K with emissivity 0.98, and the
sides are insulated. **Compared with the NAFEMS target 927 K quoted by the Abaqus Benchmarks Guide 2016, 4.3.2.**

`solve_steady_heat` with `radiation` gives 927.004 K on 5, 10 and 20 elements. The temperature is linear along the bar, so
every mesh gives the same number and it is the root of the end's heat balance.

| Criterion, fixed before the run | Measured | Verdict |
|---|---|---|
| T1-a: within 0.5 K of 927 K | 0.004 K | met |
| T1-b: within 1e-6 K of the root of k (1000 − T)/L = ε σ (T⁴ − 300⁴) | 2e-12 K | met |

The same problem is also a `simcase` document. On the same mesh it gives the temperature of the script to 10⁻⁹ or better, which a test checks:

```sh
simcase run examples/simcase/verification_radiating_bar.json
```

The test runs the full case.

### NAFEMS T3: a bar with an oscillating end temperature

A 0.1 m bar (k = 35, ρ = 7200, c = 440.5) starts at 0 °C. One end stays at 0 °C and the other follows 100 sin(π t/40) °C.
**Compared with the NAFEMS target 36.60 °C at 0.08 m after 32 s, quoted by the Abaqus Benchmarks Guide 2016, 4.3.3.**

| Elements | Time step | Temperature | Difference from 36.60 °C | Difference from the exact series |
|---|---|---|---|---|
| 20 | 0.4 s | 36.5954 °C | −0.0046 K | −0.0078 K |
| 40 | 0.1 s | 36.6006 °C | +0.0006 K | −0.0025 K |
| 80 | 0.025 s | 36.6024 °C | +0.0024 K | −0.0007 K |

The series solution of the same problem gives 36.6031 °C, which rounds to the published value.

| Criterion, fixed before the run | Measured | Verdict |
|---|---|---|
| T2-a: within 0.2 K | 0.0024 K | met |
| T2-b: order in the mesh size at least 1.7 on the last two levels | 1.89 against the exact series, 1.50 from the three values alone | **not decidable as registered** |

The criterion did not say how to measure the order, and the two usual ways fall on either side of the bound. The errors against the
exact series give 1.62, then 1.89. The three values alone, without the exact answer, give 1.50. Choosing one after seeing the results
would not be a judgement, so there is no verdict. The test runs the full case and asserts T2-a. It also checks the order against the
series, as a guard against later changes, not as a verdict.

### NAFEMS axisymmetric transient: a cylinder heated at its surface

A steel cylinder of radius 0.3 m and height 0.4 m (k = 52, ρ = 7850, c = 460) starts at 0 °C, and its surface jumps to
1000 °C. **Compared with the NAFEMS target 186.5 °C at r = 0.1 m, z = 0.3 m after 190 s, quoted by the COMSOL 6.4 model
document "Axisymmetric Transient Heat Transfer".**

| Element size | Time step | Temperature | Difference |
|---|---|---|---|
| 20 mm | 4 s | 189.311 °C | +2.81 K |
| 10 mm | 1 s | 187.139 °C | +0.64 K |
| 5 mm | 0.25 s | 186.643 °C | +0.14 K |

| Criterion, fixed before the run | Measured | Verdict |
|---|---|---|
| T3-a: within 1.0 K | 0.14 K | met |
| T3-b: order at least 1.5 | 2.13 from the three values, 2.16 from the errors against 186.5 °C | met |

`solve_transient_heat` wants one temperature per node at the start, so the surface nodes start at 1000 °C. The test runs the
first two sizes and allows 4 K. The finest size takes about 40 s. Solving the same rectangle as a planar section, a
deliberate mistake, gives 182.9 °C.

### NAFEMS axisymmetric steady: an annulus with a heated band

An annulus spans r = 0.02 to 0.1 m and z = 0 to 0.14 m (k = 52 W/(m K)). A flux of 5·10⁵ W/m² enters the bore between
z = 0.04 and 0.1 m; the rest of the bore is insulated and the other faces are at 0 °C. **Compared with the NAFEMS target
59.82 °C at r = z = 0.04 m, quoted by the COMSOL 6.2 model document "Steady-State 2D Axisymmetric Heat Transfer with
Conduction".**

| Element size | Temperature | Difference |
|---|---|---|
| 4 mm | 59.695 °C | −0.125 K |
| 2 mm | 59.789 °C | −0.031 K |
| 1 mm | 59.813 °C | −0.007 K |

| Criterion, fixed before the run | Measured | Verdict |
|---|---|---|
| T4-a: within 0.2 K | 0.007 K | met |
| T4-b: the change falls with the mesh size | 0.094, then 0.024 K | met |

The test runs the full case.

### Moisture uptake of a plate

A plate 4 mm thick (D = 10⁻¹² m²/s) takes up moisture through both faces. **Compared with Crank, The Mathematics of Diffusion (1975), eq. 4.17 and 4.18, as evaluated by the Ansys Verification Manual 2026 R1, VM150.** `solve_transient_moisture_3d` solves the same equation as heat conduction.

| Cells through the thickness, time steps | Concentration half-way to the middle, kg/m³ | Share of the final uptake |
|---|---|---|
| 8, 40 | 0.170953 | 0.86413 |
| 16, 160 | 0.171026 | 0.86315 |
| 32, 640 | 0.171046 | 0.86291 |
| published | 0.17105 | 0.8628 |

| Criterion, fixed before the run | Measured on the finest | Verdict |
|---|---|---|
| W1-a: concentration within 0.5 % | 0.003 % | met |
| W1-b: share of the final uptake within 0.5 % | 0.013 % | met |
| W1-c: the change falls at every refinement | yes | met |

The manual prints a mass, 0.17257·10⁻⁵ kg. That is the share above times the whole final content; the uptake itself starts from the initial 0.01 kg/m³ and is 5 % smaller. We compare the share. The test runs the first two meshes with the bounds of the criteria.

## Flow

### A skewed lid-driven cavity

The cavity is a rhombus with unit sides, leaning at 30° or 45°. Its top wall moves along itself with speed 1, and Re = 1/ν.
**Compared with the smallest stream function and its place computed by Erturk and Dursun (2007) on 513 × 513 points**
([arXiv:physics/0505121](https://arxiv.org/abs/physics/0505121), Table 2; read from the paper itself).

| Angle | Re | ψ published | n = 32 | n = 64 | n = 128 | Difference | Place published | Place, n = 128 |
|---|---|---|---|---|---|---|---|---|
| 30° | 100 | −0.053139 | −0.053082 | −0.053094 | −0.053134 | −0.01 % | (1.1680, 0.3789) | (1.1683, 0.3789) |
| 30° | 1000 | −0.038544 | −0.038460 | −0.038512 | −0.038547 | +0.01 % | (1.4562, 0.4111) | (1.4568, 0.4110) |
| 45° | 100 | −0.070232 | −0.070334 | −0.070206 | −0.070232 | +0.00 % | (1.1119, 0.5455) | (1.1113, 0.5454) |
| 45° | 1000 | −0.053423 | −0.053438 | −0.053470 | −0.053476 | +0.10 % | (1.3148, 0.5745) | (1.3142, 0.5744) |

| Criterion, fixed before the run | Measured at n = 128 | Verdict |
|---|---|---|
| F1-a: ψ within 1 % at Re = 100 and 1.5 % at Re = 1000 | 0.01 % and 0.10 % at most | met |
| F1-b: the place within 0.01 in x and y | 0.0006 at most | met |
| F1-c: every change falls with the mesh size | no: ψ at 30°, Re = 100 changes by 1.1·10⁻⁵, then 4.0·10⁻⁵; y at 30°, Re = 1000 by 1.0·10⁻⁴, then 2.1·10⁻⁴; the other ten fall | **registered, not met** |

*Post hoc*, for ψ at 30° and Re = 100: the way the script reads the minimum is uneven. It fits a parabola to the few vertices around the lowest one, and
the reading jumps from mesh to mesh (−0.053094 at n = 64, −0.053137 at n = 72). A smooth fit over a disc of fixed radius 0.12 gives
−0.052867, −0.053057 and −0.053117 at n = 16, 32 and 64, whose changes fall. We did not repeat it at n = 128, nor look into y at Re = 1000. The
verdict stays with the reading of the script.

`solve_navier_stokes` returns the velocity; the script finds ψ from the flow through every element edge. A solve at n = 128 needs several
gigabytes of memory. The test runs 45°, Re = 100 at n = 16 and 32 and allows 3 %.

### A triangular lid-driven cavity

The cavity is the equilateral triangle with corners (−√3, 1), (√3, 1) and (0, −2). Its top side moves with speed 1, and Re = 1/ν.
**Compared with the main eddy computed by Erturk and Gokcol (2007) on a 512 × 512 grid**
([arXiv:physics/0502149](https://arxiv.org/abs/physics/0502149), Table 1; read from the paper itself).

| Re | ψ published | n = 32 | n = 64 | n = 128 | Difference | Place published | Place, n = 128 |
|---|---|---|---|---|---|---|---|
| 100 | −0.2482 | −0.24845 | −0.24843 | −0.24843 | +0.09 % | (0.3315, 0.3555) | (0.3334, 0.3573) |
| 500 | −0.2774 | −0.28079 | −0.27791 | −0.27781 | +0.15 % | (0.1319, 0.2207) | (0.1323, 0.2177) |

| Criterion, fixed before the run | Measured at n = 128 | Verdict |
|---|---|---|
| F3-a: ψ within 1.5 % | 0.15 % at most | met |
| F3-b: the place within 0.02 in x and y | 0.0030 at most | met |
| F3-c: every change of ψ falls with the mesh size | yes | met |

With 16 elements per side Newton's method does not converge at Re = 500, so meshes below 32 run Re = 100 only. The test runs Re = 100
at n = 16 and 32 and allows 3 %.

### Flow over a backward-facing step at Re = 800

A channel is 1 high and 30 long. The flow enters through the upper half of the left end with u = 24 y (0.5 − y), and the lower half
is the step. Re = 800 with the channel height and the mean inflow speed. **Compared with the eddy lengths of Gartling (1990) quoted in
[arXiv:2511.18820](https://arxiv.org/abs/2511.18820), Table 3.**

| Length | Quoted | 10 rows | 20 rows | 40 rows | Difference |
|---|---|---|---|---|---|
| x1, end of the lower eddy | 6.10 | 5.990 | 6.087 | 6.093 | −0.12 % |
| x2, start of the upper eddy | 4.85 | 4.743 | 4.845 | 4.849 | −0.01 % |
| x3, end of the upper eddy | 10.48 | 10.459 | 10.480 | 10.479 | −0.01 % |

| Criterion, fixed before the run | Measured with 40 rows | Verdict |
|---|---|---|
| F2-a: each length within 1 % | 0.12 % at most | met |
| F2-b: every change falls with the mesh size | yes | met |

The eddies end where the wall shear changes sign. The Reynolds number rises in steps from 100 to 800; larger steps failed on the coarse
mesh. The outflow is free of traction at x = 30. The test runs 10 rows and allows 5 %; it was planned with 20 rows as well, which we dropped after
seeing that they take 80 s.

## Electromagnetics

### Resonances of the thick L-shape

A microwave cavity with perfectly conducting walls: the square (−1, 1)² without its quarter [0, 1]², one unit deep. **Compared with the
eigenvalues k² = (2π f/c)² in [M. Durufle's table](https://math.u-bordeaux.fr/~durufle/eigenvalue.php) for M. Dauge's Maxwell benchmarks**; the
domain is as in [arXiv:2512.15314](https://arxiv.org/abs/2512.15314), section 6.2. Dauge's own page did not open.

| Mode | Published k² | 4 per unit | 8 | 12 | Difference |
|---|---|---|---|---|---|
| 1 | 9.63972 | 9.8207 | 9.7260 | 9.6920 | +0.542 % |
| 2 | 11.34523 | 10.9700 | 11.2227 | 11.2817 | −0.560 % |
| 3 | 13.40364 | 13.3873 | 13.4023 | 13.4031 | −0.004 % |
| 4 | 15.19725 | 14.9433 | 15.1362 | 15.1705 | −0.176 % |
| 5 | 19.50933 | 19.3531 | 19.6009 | 19.5755 | +0.339 % |

| Criterion, fixed before the run | Measured with 12 | Verdict |
|---|---|---|
| E1-a: every value within 1.5 % | 0.56 % at most | met |
| E1-b: every error falls with the mesh size | yes | met |

The electric field is infinite at the inner edge, so a value can approach from either side and slowly. The test runs 4 elements per unit and
allows 6 % for the first mode.

### Resonances of a cavity with a Fichera corner

The cavity is the cube (−1, 1)³ without its eighth [0, 1]³, with perfectly conducting walls; three inner edges meet in one inner corner. No
exact values are known. **Compared with the values k² = (2π f/c)² that M. Durufle computed for M. Dauge's Maxwell benchmarks, as listed on
[Durufle's page](https://math.u-bordeaux.fr/~durufle/eigenvalue.php) and in [arXiv:2512.15314](https://arxiv.org/abs/2512.15314), Table 1.** They
give the first with four reliable digits.

| Mode | Published k² | 4 per unit | 8 | 12 | Difference |
|---|---|---|---|---|---|
| 1 | 3.2199 | 2.9948 | 3.1323 | 3.1695 | −1.564 % |
| 2 | 5.88042 | 5.9047 | 5.8863 | 5.8830 | +0.044 % |
| 3 | 5.88042 | 5.9047 | 5.8863 | 5.8830 | +0.044 % |
| 4 | 10.6854 | 10.7123 | 10.7053 | 10.6987 | +0.125 % |
| 5 | 10.6938 | 10.8110 | 10.7606 | 10.7353 | +0.388 % |
| 6 | 10.6938 | 10.8110 | 10.7606 | 10.7353 | +0.388 % |

| Criterion, fixed before the run | Measured with 12 | Verdict |
|---|---|---|
| E2-a: the first within 3 %, the others within 1.5 % | 1.56 % and 0.39 % | met |
| E2-b: every error falls with the mesh size | yes | met |
| E2-c: the double values split by less than 0.1 % | to rounding | met |

The first mode is the most singular and converges the slowest, from below. The test runs 4 elements per unit and allows 10 % for it.

### Variant of TEAM problem 6: a hollow sphere in a uniform field

A sphere shell between 50 and 55 mm with 5·10⁸ S/m stands in a field of 1 T at 50 Hz. The [TEAM workshop](https://www.compumag.org/wp/team/)
document of problem 6 describes the problem and gives no results. **Compared with this example's own closed form, not with a published number.**

**This is a variant.** The axisymmetric eddy-current solver had no input for an applied field when this case was set up; it has one now
(`applied_magnetic_flux_density`). A thin spherical layer of current at 0.5 m, growing
like sin θ, makes the uniform field instead, inside a flux wall at 0.55 m. The closed form includes both. In open space, as in the document, it
gives a loss of 10 061.5 W, a current of 130 771 A and 0.054235 T at the centre.

| Quantity | Closed form | 2 elements in the shell | 4 | 8 | Difference |
|---|---|---|---|---|---|
| loss | 10 080.0 W | 10 760.8 | 10 287.1 | 10 134.4 | +0.54 % |
| total current | 130 892 A | 132 526 | 131 317 | 130 996 | +0.08 % |
| phase of the current | 176.863° | 177.244° | 176.994° | 176.900° | +0.04° |
| field at the centre | 0.054285 T | 0.060350 | 0.055770 | 0.054655 | +0.68 % |
| phase of the field | 130.074° | 136.244° | 131.754° | 130.502° | +0.43° |

| Criterion, fixed before the run | Measured with 8 | Verdict |
|---|---|---|
| E3-a: loss and current within 1 % | 0.54 % and 0.08 % | met |
| E3-a: field at the centre, as a complex number, within 2 % of its size | 1.01 % | met |
| E3-b: order at least 1.5 on the last levels | loss 1.93, current 2.03 from the errors against the closed form; 1.63 and 1.91 from the three values | met |

The closed form agrees with the solid sphere of `refsol.eddy_current_3d` to 10⁻⁸ when the hole shrinks. The skin depth is 3.2 mm, so the shell keeps out
95 % of the field. The test runs the first two meshes and allows 5 %.

### TEAM problem 30: a three-phase induction motor

A steel rotor core in an aluminium sleeve turns in a stator with six 45° coil sides carrying 310 A/cm² at 60 Hz; the steels have μ_r = 30.
**Compared with Table I of K. Davey, "Induction Motor Analyses", [TEAM workshop](https://www.compumag.org/wp/team/) problem 30**, read from the document. Values are per
metre of length.

**The current is our reading.** The document does not say whether 310 A/cm² is a peak or an rms value. We took it as rms because the closed form of the
layered motor, computed without `galerkin`, then gives the published table to about 3·10⁻⁴; as a peak value it gives half of it.

The columns give the nodes on the air-gap circle. The first model has its outer wall, A = 0, at 0.12 m; the later one, *post hoc*, at 0.6 m.

| Speed | Quantity | Published | First model, 96 | 192 | 384 | Difference | Later model, 96 | 192 | 384 | Difference |
|---|---|---|---|---|---|---|---|---|---|---|
| 0 rad/s | torque | 3.82586 N m | 3.7491 | 3.7523 | 3.7531 | −1.90 % | 3.8184 | 3.8223 | 3.8232 | −0.07 % |
| 0 rad/s | rotor loss | 1455.64 W | 1434.9 | 1429.6 | 1428.2 | −1.88 % | 1461.2 | 1456 | 1454.7 | −0.07 % |
| 0 rad/s | steel loss | 17.4054 W | 17.216 | 17.109 | 17.082 | −1.86 % | 17.532 | 17.426 | 17.399 | −0.04 % |
| 200 rad/s | torque | 6.50501 N m | 6.3592 | 6.3551 | 6.3543 | −2.32 % | 6.5033 | 6.5002 | 6.4996 | −0.08 % |
| 200 rad/s | rotor loss | 1179.54 W | 1158 | 1154 | 1153 | −2.25 % | 1183.5 | 1179.7 | 1178.7 | −0.07 % |
| 200 rad/s | steel loss | 16.9861 W | 16.633 | 16.603 | 16.595 | −2.30 % | 17.005 | 16.977 | 16.97 | −0.10 % |

| Criterion, fixed before the run | First model, 384 | Verdict | Later model, *post hoc* |
|---|---|---|---|
| E4-a: torque and rotor loss within 2 % at both speeds | 2.32 % at most | **registered, not met** | 0.08 % at most |
| E4-b: steel loss within 5 % | 2.30 % at most | met | 0.10 % at most |
| E4-c: every change falls with the mesh size | yes | met | yes |

**Why the first model misses.** Its wall is too close. The motor stands in open space, and the criteria did not say where the model ends. The first runs,
with 96 and 192 nodes, gave torques 1.9 % and 2.3 % low; then we moved the wall to 0.6 m. The closed form with a wall at 0.12 m is low by the same
amount, and with one at 0.6 m by 0.1 %. The verdict stays with the first model, whose 384 column was computed later to complete the ladder
(`solve(384, air=FIRST_AIR)`).

`solve_rotating_machine` steps in time from rest. The script runs six periods and averages over the last; the period before differs by
0.12 % at most. The test runs the later model with 96 nodes at standstill and allows 10 %.

### TEAM problem 6 as posed: a hollow sphere in an applied field

The hollow sphere of the variant above, now as the document poses it: a uniform field of 1 T peak at 50 Hz is an input of the solver
(`applied_magnetic_flux_density`), carried by a flux wall at 0.5 m. TEAM problem 6 gives no results that we could read. **Compared with our own closed form in open
space.**

| Quantity | Closed form | 2 elements through the shell | 4 | 8 | Difference |
|---|---|---|---|---|---|
| loss | 10061.5 W | 10788.5 | 10298.4 | 10141.8 | +0.80 % |
| current | 130771 A | 132688 | 131388 | 131043 | +0.21 % |
| field at the centre | 0.054235 T | 0.060427 | 0.055801 | 0.054675 | +0.81 % |

| Criterion, fixed before the run | Measured on 8 elements | Verdict |
|---|---|---|
| E6-a: loss, current and field at the centre within 1 % | 0.81 % at most | met |
| E6-b: the change falls at every refinement | yes | met |

A part of the difference is the wall, not the mesh: by the closed form a wall at 0.5 m adds 0.25 % to the loss and 0.12 % to the current and the field. The test runs 2 and 4
elements and allows 4 %.

### TEAM problem 30 fed by voltage through a circuit

The induction motor above, but the terminal voltage is given and the current is an answer. Every phase is a winding in a lumped circuit
with a voltage source (`solve_circuit_rotating_machine`). **Compared with Table I of TEAM problem 30 (K. Davey)**, read in the problem document: 0.637157 V per turn and metre at standstill and
0.845368 V at 200 rad/s belong to 2045.175 A.

| Speed | Quantity per metre | Published | n = 96 | n = 192 | Difference |
|---|---|---|---|---|---|
| 0 | current, rms | 2045.2 A | 2046.0 | 2046.0 | +0.04 % |
| 0 | torque | 3.8259 N m | 3.8217 | 3.8253 | −0.02 % |
| 0 | rotor loss | 1455.6 W | 1462.4 | 1457.1 | +0.10 % |
| 200 rad/s | current, rms | 2045.2 A | 2040.5 | 2044.9 | −0.02 % |
| 200 rad/s | torque | 6.5050 N m | 6.4720 | 6.4969 | −0.12 % |
| 200 rad/s | rotor loss | 1179.5 W | 1178.1 | 1179.3 | −0.02 % |

| Criterion, fixed before the run | Measured at n = 192 | Verdict |
|---|---|---|
| E5-a: rms current within 1 % | 0.04 % at most | met |
| E5-b: torque and rotor loss within 2 % | 0.12 % at most | met |
| E5-c: the last two periods differ by at most 0.5 % | less than 10⁻⁵ % | met |
| E5-d: n = 192 is not farther from the table than n = 96 | true for all six | met |

- **Is the voltage rms?** The document does not say. Before the first run we computed the voltage of the layered closed form for an rms current of 2045.175 A. Its rms value agrees
  with the table to 0.011 % or better at all seven speeds, so the table's voltage is rms.
- **Starting an ideal source.** A sudden sine leaves a constant flux that nothing damps. The script lets the flux grow smoothly over three periods and takes the voltage as its
  derivative.

The test runs n = 96 with the bounds of the criteria.

### Stability of a quadrupole mass filter

Ions of 40 u fly between four rods with a constant and a 4 MHz voltage. **Compared with Syed et al., J. Am. Soc. Mass Spectrom. 24 (2013) 1493:** the first stability region ends at a = 0.23699, q = 0.70600. The field is that of ideal rods, a
function of place and time. Two ions traced over one period tell whether the motion stays bounded.

| Quantity | Reference | 50 steps per period | 100 | 200 | Difference |
|---|---|---|---|---|---|
| a at the tip | 0.23699 | 0.237001 | 0.236996 | 0.236994 | +0.002 % |
| q at the tip | 0.70600 | 0.705556 | 0.705886 | 0.705969 | −0.004 % |
| lower end of the window on a/q = 0.2/0.7 | 0.59251 (our own) | 0.591717 | 0.592311 | 0.592460 | −0.008 % |
| upper end | 0.73046 (our own) | 0.730102 | 0.730368 | 0.730434 | −0.003 % |

| Criterion, fixed before the run | Measured | Verdict |
|---|---|---|
| Q1-a: a and q of the tip within 0.05 % | 0.002 and 0.004 % | met |
| Q1-b: order in the step 2 ± 0.1 | 2.00 for both, against 0.236994, 0.705996 | met |
| Q1-c: ends of the window within 0.1 % of Mathieu's equation | 0.008 and 0.003 % | met |
| Q1-d: of 100 ions, none left after 40 periods at q = 0.5 and 0.8, all at 0.66 | 0, 0 and 100, at every step size | met |

The values marked "our own", and the more precise tip used for the order, are an integration of Mathieu's equation without `galerkin`. The COMSOL application library reads a window "between q = 0.6 and q = 0.75" on the same line from its plot, for round rods
and a finite flight. The test runs 50 and 100 steps.

## Acoustics

### A rigid cavity with a half-height wall

A cavity 236 mm long and 113 mm high has a rigid wall, 10 mm thick, at mid-length up to half the height. The gas has density
1 kg/m³ and bulk modulus 0.1183 MPa. **Compared with the frequencies measured by Petyt et al. (1977), quoted by the Abaqus Benchmarks
Guide 2016, 2.4.1.** The guide also quotes the frequencies those authors calculated.

| Mode | Measured (quoted) | Calculated (quoted) | 10 mm | 5 mm | 2.5 mm | Difference from measured |
|---|---|---|---|---|---|---|
| 1 | 570 Hz | 577 Hz | 582.3 | 577.1 | 575.1 | +0.90 % |
| 2 | 1470 Hz | 1450 Hz | 1481.2 | 1478.1 | 1477.1 | +0.48 % |
| 3 | 1534 Hz | 1550 Hz | 1534.5 | 1530.9 | 1529.8 | −0.27 % |
| 4 | 1555 Hz | 1610 Hz | 1561.6 | 1554.9 | 1552.8 | −0.14 % |
| 5 | 1840 Hz | 1860 Hz | 1865.2 | 1853.8 | 1850.1 | +0.55 % |
| 6 | 2120 Hz | 2160 Hz | 2145.3 | 2131.4 | 2127.3 | +0.35 % |

| Criterion, fixed before the run | Measured at 2.5 mm | Verdict |
|---|---|---|
| A1-a: every mode within 4 % of the measured value | 0.90 % at most | met |
| A1-b: every last change at most 0.5 % | 0.35 % at most | met |

The modes are two-dimensional; `solve_acoustic_modes_3d` runs on one layer of elements. The test runs the full case.

### An L-shaped cavity with pressure-release sides

The cross-section is the square (−1, 1)² without its quarter [0, 1]², with p = 0 on its sides and rigid ends. The lowest modes do not
vary along the depth, so k² = (2π f/c)² are the eigenvalues of the Laplacian of the L. **Compared with the eigenvalues listed in
[arXiv:2512.15314](https://arxiv.org/abs/2512.15314), section 6.2.** The third one is 2π², a smooth mode; the first is
singular at the inner corner.

| Mode | Published k² | 8 per m | 16 per m | 32 per m | Difference |
|---|---|---|---|---|---|
| 1 | 9.63972384 | 9.96466 | 9.74072 | 9.67294 | +0.345 % |
| 2 | 15.19725193 | 15.5538 | 15.2877 | 15.2200 | +0.150 % |
| 3 | 19.73920880 | 20.4931 | 19.9289 | 19.7867 | +0.241 % |

| Criterion, fixed before the run | Measured | Verdict |
|---|---|---|
| A3-a: every value within 1 % | 0.35 % at most | met |
| A3-b: every error falls with the mesh size | yes | met |
| A3-c: order of the third, smooth mode at least 1.8 | 2.00 from the errors against 2π², 1.99 from the three values | met |

The first mode converges with order 1.6, as expected at the corner. The test runs the first two meshes and allows 5 %.

### End correction of a flanged pipe

A sound wave leaves a pipe of radius a through its open end into the half space in front of a rigid wall. The pipe acts as if it were longer
by l. **Compared with the low-frequency value l/a = 0.8216 of Norris and Sheng (1989), quoted in [arXiv:2612.01816](https://arxiv.org/abs/2612.01816).**
Here ka = 0.05.

| Elements along the radius | l/a | Difference | Resistance over (ka)²/2 |
|---|---|---|---|
| 4 | 0.7558 | −8.01 % | 1.0118 |
| 8 | 0.8028 | −2.29 % | 1.0027 |
| 16 | 0.8161 | −0.67 % | 1.0003 |

| Criterion, fixed before the run | Measured with 16 | Verdict |
|---|---|---|
| A2-a: within 1.5 % | 0.67 % | met |
| A2-b: the change falls with the mesh size | 0.0470, then 0.0133 | met |

The last column is a check of its own: at low frequency a flanged opening radiates like (ka)²/2. The mesh opens from the flat mouth to a
sphere of radius 10a along oblate spheroidal coordinates, which crowd the elements at the sharp rim. The test runs the first two meshes and allows 4 %.

### Added mass of an oscillating cube

A small rigid cube swings in an unbounded fluid. The fluid that has to move aside acts as extra mass. **Compared with the polarizability −1.638415712936517 of a cube of zero
permittivity by Helsing and Perfekt, arXiv:1203.5997, Table 1**, which is the same potential problem: the added mass is 0.638416 times the mass of the displaced
fluid. Only the surface is meshed (`acoustics3d_boundary`, ka = 0.02).

| Cells on an edge | Added mass / displaced mass | Difference |
|---|---|---|
| 4 | 0.60570 | −5.12 % |
| 8 | 0.62683 | −1.81 % |
| 16 | 0.63416 | −0.67 % |
| 24 | 0.63602 | −0.38 % |
| extrapolated | 0.63830 | −0.02 % |

| Criterion, fixed before the run | Measured | Verdict |
|---|---|---|
| A4-a: within 2 % on 24 cells | 0.38 % | met |
| A4-b: extrapolated within 0.5 % | 0.02 % | met |
| A4-c: order at least 1 | 1.47 | met |

The velocity of the flow is singular at the edges of the cube, which keeps the order below 2. The full ladder takes about 90 seconds. The test runs 4 and 8 cells and allows 3 %.

## Coupled

### NAFEMS T1: thermal stress around a hot spot

A disc of radius 1 mm at the centre of a 20 × 20 mm plate has a thermal strain of 10⁻³; the plate around it has none
(E = 100 GPa, ν = 0.3, plane stress). **Compared with the NAFEMS target σ_yy = 50.0 MPa at D = (1 mm, 0), just outside the disc,
quoted by the Abaqus Benchmarks Guide 2016, 4.3.1.**

The stress of `solve_thermoelasticity` is constant on each triangle and jumps across the disc's edge, so the value at D is a linear fit
of the triangles just outside.

| Elements on the quarter arc | σ_yy at D | Difference |
|---|---|---|
| 8 | 46.355 MPa | −7.3 % |
| 16 | 50.015 MPa | +0.03 % |
| 32 | 50.308 MPa | +0.62 % |
| 64 | 50.359 MPa | +0.72 % |

| Criterion, fixed before the run | Measured | Verdict |
|---|---|---|
| C2-a: within 2 % | 0.72 % | met |
| C2-b: the change falls with the mesh size | 3.66, 0.29, 0.05 MPa | met |

The values settle near 50.4 MPa, not at 50.0. In an unbounded plate the exact value is E ε/2 = 50 MPa. The
difference is the finite size of the plate: an independent review solved the free 20 × 20 mm plate by a series and found 50.446 MPa, and there the script
gives 50.450 MPa at 128 and 256 elements. The test runs the first three meshes and allows 5 %.

### NAFEMS fracture test 1.2: a crack opened by temperature

A plate 200 mm wide and 500 mm high has a 20 mm crack at its centre and the temperature 0.01 x² (x in mm from the crack's
centre; E = 207 GPa, ν = 0.3, α = 1.35·10⁻⁵ 1/K, plane stress). The hot edges pull the cold middle and open the crack.
**Compared with the NAFEMS R0020 target K_I/K0 = 1.000 quoted by the Abaqus Benchmarks Guide 2016, 4.7.2**, with
K0 = E α T0/c² (b²/3 − a²/2) √(π a), T0 = 100, c = 100 mm.

| Element at the crack tip | K_I/K0 | Difference |
|---|---|---|
| a/20 | 1.0017 | +0.17 % |
| a/40 | 1.0042 | +0.42 % |
| a/80 | 1.0053 | +0.53 % |

| Criterion, fixed before the run | Measured at a/80 | Verdict |
|---|---|---|
| C4-a: within 1.5 % | 0.53 % | met |
| C4-b: two integration rings agree to 0.5 % | 0.001 % | met |

The whole plate is refined together with the crack tip. The test runs the first two meshes and allows 3 %.

### Resonance of a piezoelectric cube

A 20 mm cube of PZT-4, poled along z, has electrodes over its two z faces. With shorted electrodes it vibrates at its resonance
frequencies, with one left open at its antiresonance frequencies. **Compared with the first two breathing modes measured by Boucher et al. (1981), as
quoted by the Abaqus Benchmarks Guide 2016, 1.8.1.** The guide also gives values it computed with 128 twenty-node bricks and the same
material data; they are listed as a second reference.

| Frequency in kHz | Measured (quoted) | Computed (guide) | 2 per half edge | 4 | 6 | From measured | From the guide's |
|---|---|---|---|---|---|---|---|
| shorted, mode 1 | 66.6 | 65.1 | 65.15 | 65.11 | 65.10 | −2.25 % | +0.00 % |
| shorted, mode 2 | 88.0 | 88.2 | 89.32 | 88.26 | 88.17 | +0.19 % | −0.04 % |
| open, mode 1 | 81.6 | 80.1 | 80.25 | 79.85 | 79.82 | −2.18 % | −0.35 % |
| open, mode 2 | 93.4 | 93.7 | 94.43 | 93.67 | 93.60 | +0.21 % | −0.11 % |

| Criterion, fixed before the run | Measured with 6 | Verdict |
|---|---|---|
| C3-a: within 4 % of the measured values | 2.25 % at most | met |
| C3-b: within 1 % of the guide's computed values | 0.35 % at most | met |
| C3-c: every last change at most 0.3 % | 0.11 % at most | met |

`solve_piezoelectric_modes_3d` runs with quadratic elements on a quarter of the cube. The body has many other modes; the script keeps those that
are symmetric under the exchange of x and y and odd in u_z about the mid-plane. The density, 7500 kg/m³, is not in the guide's text; it is
from the guide's input file. The test runs 2 elements and allows 6 %.

### Buoyant air in a square cavity

The left wall of a square cavity is hot, the right wall cold, and the other two are insulated; Pr = 0.71. **Compared with the solution
of de Vahl Davis (1983), Int. J. Numer. Meth. Fluids 3, 249–264, Table V** (read from a scan of the paper).

`galerkin` has no buoyancy coupling between flow and heat. The script couples `solve_navier_stokes` and `solve_conjugate_heat` itself: the
temperature gives the body force, the flow carries the heat, and the two repeat until the temperature changes by less than 10⁻⁸ of the
difference between the walls. Anderson's method chooses each next temperature; this takes 6, 11 and 46 rounds at n = 64.

| Ra | Quantity | Published | n = 16 | n = 32 | n = 64 | Difference |
|---|---|---|---|---|---|---|
| 10³ | mean Nusselt number | 1.118 | 1.1178 | 1.1178 | 1.1178 | −0.02 % |
| 10³ | largest u on the vertical midline | 3.649 | 3.6482 | 3.6496 | 3.6494 | +0.01 % |
| 10³ | largest w on the horizontal midline | 3.697 | 3.6991 | 3.6973 | 3.6974 | +0.01 % |
| 10⁴ | mean Nusselt number | 2.243 | 2.2447 | 2.2448 | 2.2448 | +0.08 % |
| 10⁴ | largest u on the vertical midline | 16.178 | 16.193 | 16.182 | 16.183 | +0.03 % |
| 10⁴ | largest w on the horizontal midline | 19.617 | 19.655 | 19.626 | 19.628 | +0.05 % |
| 10⁵ | mean Nusselt number | 4.519 | 4.5202 | 4.5216 | 4.5216 | +0.06 % |
| 10⁵ | largest u on the vertical midline | 34.73 | 34.762 | 34.735 | 34.741 | +0.03 % |
| 10⁵ | largest w on the horizontal midline | 68.59 | 68.929 | 68.601 | 68.641 | +0.07 % |

| Criterion, fixed before the run | Measured at n = 64 | Verdict |
|---|---|---|
| C1-a: Nu within 1 % | 0.08 % at most | met |
| C1-b: both velocities within 1.5 % | 0.07 % at most | met |
| C1-c: Nu at the hot and the cold wall agree to 0.5 % | to rounding | met |

An independent scikit-fem program on the same mesh (n = 16, all unknowns in one Newton solve, no stabilization) gives Nu = 2.2447167 at
Ra = 10⁴; the loop gives the same 2.2447167 without the heat solver's stabilization and 2.2447119 with it, the default. A trial at Ra = 10⁶ on n = 32, outside the criteria, stopped because the
flow solver did not converge. The test runs
Ra = 10³ and 10⁴ at n = 16 and allows 4 %.

### A thermoelectric cooler and generator

A cooler with two legs of 1 cm³ keeps its cold side at 0 °C against 54 °C with 28.7 A. A generator with two legs works between 327 and 27 °C into a load of 3.92 mΩ. **Compared with the design values of Angrist,
Direct Energy Conversion (1976), quoted by the Ansys Coupled-Field Guide (2024 R2), 2.2.3 and 2.2.4.**

| Quantity | Quoted | Design equations | 2 cells a leg | 4 | 8 | Difference from the quoted value |
|---|---|---|---|---|---|---|
| cooler, cooling rate | 0.74 W | 0.754 | 0.7306 | 0.7302 | 0.7301 | −1.34 % |
| cooler, power | 2.35 W | 2.253 | 2.2762 | 2.2766 | 2.2767 | −3.12 % |
| cooler, coefficient of performance | 0.32 | 0.335 | 0.3210 | 0.3207 | 0.3207 | +0.21 % |
| generator, heat input | 13.04 W | 13.03 | 13.029 | 13.029 | 13.029 | −0.09 % |
| generator, current | 19.2 A | 19.08 | 19.083 | 19.083 | 19.083 | −0.61 % |
| generator, power | 1.44 W | 1.428 | 1.4275 | 1.4275 | 1.4275 | −0.87 % |
| generator, efficiency | 10.95 % | 10.96 | 10.957 | 10.957 | 10.957 | +0.06 % |

| Criterion, fixed before the run | Measured with 8 cells | Verdict |
|---|---|---|
| T5-a: cooler within 5 % of the quoted values | 3.12 % at most | met |
| T5-b: cooler with an ideal strap within 1 % of the design equations | 2·10⁻⁶ at most | met |
| T5-c: generator within 1.5 % | 0.87 % at most | met |

The third column evaluates the equations that the guide prints with its own data. For the cooler they miss the quoted values by up to 4.5 %, so those cannot be met more closely by solving these equations. The copper strap of the
cooler (1 mm) adds resistance and accounts for the difference between our result and the equations. The test runs 4 cells with the bounds of the criteria, and the equations to 10⁻⁴.

### A thermoelectric leg between copper electrodes

A leg of bismuth telluride (1 × 1 × 6 mm with 0.1 mm of copper on each end) stands on a face at 0 °C and carries 0.7 A from its insulated top. The Peltier effect cools the top to −60.9 °C, and
this difference adds to the voltage. **Compared with the voltage of about 49.1 mV in the COMSOL Application Gallery (Thermoelectric Leg, version 5.6), after Jaegle (2008).**

| Cells along the leg | Voltage, mV | Difference |
|---|---|---|
| 8 | 49.0900 | −0.02 % |
| 16 | 49.0900 | −0.02 % |
| 32 | 49.0900 | −0.02 % |

| Criterion, fixed before the run | Measured with 32 cells | Verdict |
|---|---|---|
| T6-a: within 1 % | 0.02 % | met |
| T6-b: the change falls at every refinement | 2.6·10⁻⁵, then 1.8·10⁻⁶ mV | met |

The document does not list the copper's conductivities; we took 400 W/(m K) and 5.998·10⁷ S/m, which hardly matter. The test runs 8 and 16 cells and allows 1 %.

### A thermoelectric generator with temperature-dependent properties

The generator above, now with resistivity, conductivity and Seebeck coefficient tabulated at 14 temperatures. **Compared with table 2.9 of the Ansys Coupled-Field Guide 2026 R1. That is another program's solution, not a measurement;** the
properties are those of Angrist (1976), appendix C, as printed in the guide's listing.

| Quantity | Ansys | 4 cells along a leg | 8 | 16 | Difference |
|---|---|---|---|---|---|
| heat input | 11.07 W | 11.110 | 11.097 | 11.093 | +0.21 % |
| current | 16.37 A | 16.411 | 16.389 | 16.382 | +0.08 % |
| power | 1.05 W | 1.0558 | 1.0529 | 1.0521 | +0.20 % |
| efficiency | 9.49 % | 9.503 | 9.488 | 9.484 | −0.07 % |

| Criterion, fixed before the run | Measured with 16 cells | Verdict |
|---|---|---|
| G1-a: heat, current and efficiency within 1 %, power within 1.5 % | 0.21 % at most | met |
| G1-b: the change falls at every refinement | yes | met |

With constant properties at the mean temperature the same generator gives 13.03 W and 1.43 W (above): the change of the properties costs a quarter of the power. The test runs 8 cells with the bounds of the criteria.

### Supercooling of a Peltier couple by a current pulse

Two bismuth telluride legs, 5.8 mm long, hold a copper foil cold with 0.675 A. For 4 s the current is 2.5 times larger: the foil first gets colder than any steady current can hold it, then the Joule heat arrives. **Compared with the
measurement of Snyder et al. (2002), as printed in the listing of the Ansys Coupled-Field Guide 2026 R1, 2.2.5.** The paper itself was not read.

| Quantity | Measured | 8 cells, 0.1 s | 16, 0.05 s | 32, 0.025 s | Difference |
|---|---|---|---|---|---|
| steady, °C | −63 | −63.40 | −63.38 | −63.37 | −0.4 K |
| lowest, °C | −72 | −71.74 | −72.05 | −72.17 | −0.2 K |
| time of the lowest after the start, s | 1 | 0.90 | 0.90 | 0.875 | −0.125 s |
| highest, °C | −41 | −40.88 | −40.67 | −40.57 | +0.4 K |

| Criterion, fixed before the run | Measured on the finest | Verdict |
|---|---|---|
| G2-a: steady within 2 K | 0.4 K | met |
| G2-b: lowest within 3 K, between 0.5 and 1.5 s | 0.2 K, 0.875 s | met |
| G2-c: highest within 5 K | 0.4 K | met |
| G2-d: the change of the lowest temperature falls | 0.31, then 0.12 K | met |

The guide adjusted the Seebeck coefficient so that the steady temperature fits, so the first row checks only the set-up. The pulse was not fitted. The measured numbers are whole degrees at whole seconds. The test runs the first two meshes with the bounds of the criteria.

### A microresonator pulled by an electrode

A polysilicon beam, 45 µm long and 2 µm thick, is held at both ends 0.1985 µm above an electrode under its middle 20 µm. **Compared with another program's solution:** the COMSOL application library 6.4, "biased resonator 2D", the same plane-strain problem.

| Quantity | COMSOL | Mesh 1 | Mesh 2 | Mesh 4 | Difference |
|---|---|---|---|---|---|
| pull-in voltage, V | 63.3 | 63.360 | 63.396 | 63.413 | +0.18 % |
| travel at pull-in, share of the gap | 0.37 | 0.3713 | 0.3712 | 0.3712 | +0.001 |
| deflection at 35 V, nm | 11 | 11.159 | 11.141 | 11.134 | +1.2 % |
| mode 1, MHz | 8.5 | 8.549 | 8.539 | 8.538 | +0.4 % |
| mode 1 at 45 V, MHz | 7.7 | 7.666 | 7.658 | 7.658 | −0.5 % |
| mode 2, MHz | 23 | 23.254 | 23.159 | 23.149 | +0.6 % |
| mode 3, MHz | 44 | 44.667 | 44.447 | 44.425 | +1.0 % |

| Criterion, fixed before the run | Measured on mesh 4 | Verdict |
|---|---|---|
| R1-a: pull-in within 1 %, at 0.37 ± 0.01 of the gap | 0.18 %, 0.371 | met |
| R1-b: deflection within 5 % | 1.2 % | met |
| R1-c: 8.5 and 7.7 MHz within 1 %, 23 MHz within 2.5 %, 44 MHz within 1.5 % | 0.4, 0.5, 0.6, 1.0 % | met |
| R1-d: the change of the pull-in voltage falls, the last below 0.2 % | 0.036, then 0.017 V (0.03 %) | met |

- **The bounds were written after a calculation by hand had been seen.** Beam elements with shear gave 63.30 V, 11.17 nm and 8.54 MHz.
- **The material is our reading.** The reference names polysilicon without its constants. 160 GPa, 0.22 and 2320 kg/m³ come from another paper that uses the program and lists them for polysilicon: L. Pasqualetto Cassinis,
  "Feasibility Study of Thermal Actuators for MEMS Variable Emittance Radiators Using COMSOL Multiphysics", table 2, read at comsol.com/paper/download/357091. An independent reviewer could not open that paper.
- The reference prints two or three digits, so most of the differences are within its rounding. The full ladder takes three minutes. The test runs the first two meshes with the bounds of the criteria.

### Thermal expansion of an alloy filled with ceramic spheres

The aluminium alloy AlSi12 holds stiff spheres that expand less. **Compared with another program's solution:** arXiv:2605.10957, tables 2 and 3, finite elements on cells with 50 spheres at random, the most even packing. **The arrangements differ:** here one sphere
sits in the middle of a cube.

| Filler | Expansion there, 10⁻⁶/K | 8 elements per side | 16 | 24 | Extrapolated | Difference | Bulk modulus there, GPa | Extrapolated | Difference |
|---|---|---|---|---|---|---|---|---|---|
| Al₂O₃, 10 % | 21.592 | 21.305 | 21.502 | 21.551 | 21.591 | −0.01 % | 84.580 | 84.584 | +0.01 % |
| Al₂O₃, 20 % | 19.586 | 19.322 | 19.513 | 19.556 | 19.589 | +0.02 % | 92.259 | 92.242 | −0.02 % |
| Al₂O₃, 30 % | 17.664 | 17.419 | 17.595 | 17.632 | 17.662 | −0.01 % | 101.044 | 101.055 | +0.01 % |
| SiC, 30 % | 16.883 | 16.630 | 16.810 | 16.849 | 16.879 | −0.02 % | 98.228 | 98.242 | +0.01 % |

| Criterion, fixed before the run | Measured | Verdict |
|---|---|---|
| T1-a: extrapolated expansion within 0.5 % | 0.02 % at most | met |
| T1-b: extrapolated bulk modulus within 0.5 % | 0.02 % at most | met |
| T1-c: expansion on 24 elements within 1.5 % | 0.20 % at most | met |
| T1-d: bulk modulus of every mesh at or above the Hashin–Shtrikman lower bound | in all twelve | met |
| T1-e: the changes fall | in all eight rows of values | met |

**How much the arrangement matters.** A second regular array, face-centred cubic, was solved for comparison only: 21.588, 19.591, 17.683 and 16.903 · 10⁻⁶/K. The two arrays differ by 0.01 % at 10 and 20 % and by 0.12 and 0.14 % at 30 %. In the paper,
evenly and closely packed random cells differ by up to 0.8 %. So the agreement above is closer than the arrangement allows one to claim; it supports about 0.1 % at 30 %, not 0.02 %.

**The bound of 0.5 % is weak.** Two formulas without any finite elements also meet it: the Hashin–Shtrikman lower bound (100.910 GPa for Al₂O₃ at 30 %) and Levin's relation with it (17.691 · 10⁻⁶/K) lie 0.13 % and 0.15 % from the paper's values.

The expansion and the bulk modulus are not independent: Levin's exact relation ties them. The full ladder takes 14 minutes, nearly all of it on 24 elements. The test runs Al₂O₃ at 30 % on 8 and 16 elements and allows 1.5 % on the expansion.

## Optics

### Focal length of a Cooke triplet

Three lenses with six spherical surfaces focus light that comes in parallel to the axis. **Compared with the focal length 49.99978 mm of the sample lens in the documentation of
Optiland**, at 0.55 µm. The rays run through a tetrahedral mesh of the lenses; the normals are those of the exact spheres. For rays far from the axis the script
follows the same ray from sphere to sphere without a mesh.

| Ray | Quantity | Reference | 8 cells across | 16 | 32 |
|---|---|---|---|---|---|
| 0.001 mm from the axis | focal length | 49.99978 mm | 49.999775 | 49.999781 | 49.999783 |
| 1 mm | axis crossing behind the last lens | 42.4011 mm | 42.4055 | 42.3995 | 42.3997 |
| 3 mm | axis crossing behind the last lens | 42.3008 mm | 42.2664 | 42.2899 | 42.3007 |

| Criterion, fixed before the run | Measured on 32 cells | Verdict |
|---|---|---|
| O1-a: focal length within 10⁻⁶ | 5·10⁻⁸ | met |
| O1-b: within 10⁻⁷ of our own ray matrices | 1·10⁻⁸ | met |
| O1-c: the crossings within 10⁻⁴ of the focal length of the sequential trace, with a difference that falls | 3·10⁻⁵ and 2·10⁻⁶ | met |

The last two rows show what flat faces cost: the normal is exact, but the ray meets the flat face and not the sphere. The refractive indices, 1.6226085614 and 1.6236551229, follow from
the glass data that the documentation names. The test runs 16 cells and allows 5·10⁻⁴ for the crossings.

### Focal lengths of an achromatic doublet

Newport's lens PAC052 joins an N-BK7 and an N-SF5 lens. **Compared with the manufacturer's design data:** focal length 100 mm, back focal length 96.5 mm, front focal length 98.8 mm. The indices follow from Schott's coefficients as listed by
refractiveindex.info. The manufacturer prints no paraxial values and no colour shift; those marked "our own" were computed without `galerkin`. Rays 0.5 mm from the axis pass a mesh whose layers follow the three spheres.

| Length at 589 nm, mm | Design data | Paraxial (our own) | 4 cells | 8 | 16 |
|---|---|---|---|---|---|
| focal length | 100 | 100.0244 | 100.0217 | 100.0230 | 100.0229 |
| back focal length | 96.5 | 96.5548 | 96.5545 | 96.5546 | 96.5546 |
| front focal length | 98.8 | 98.8442 | 98.8343 | 98.8375 | 98.8375 |

| Criterion, fixed before the run | Measured with 16 cells | Verdict |
|---|---|---|
| O1-a: within 0.1 % of the design data | 0.023, 0.057, 0.038 % | met |
| O1-b: within 0.03 % of our own paraxial trace | 0.0015, 0.0003, 0.0067 % | met |
| O1-c: back focal length, 656.3 minus 486.1 nm, within 0.01 mm of our own paraxial 0.064 mm | 0.06396 mm | met |
| O1-d: the errors against the paraxial trace fall | focal length 0.00146 mm with 8 cells, 0.00148 with 16 | **registered, not met** |

The errors stop falling because the rays run 0.5 mm from the axis, not along it: that distance alone shortens the lengths by up to 0.007 mm. No change is planned: against an exact trace of the same rays, made afterwards, the errors fall at every
refinement, to 0.00002 mm. The catalogue rounds the back focal length by more than any of our errors. The test runs 4 and 8 cells with the bounds of a to c.
