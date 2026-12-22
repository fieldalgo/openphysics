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

## All problems by field

"This page" links to a section below; the others are on the [public-reference benchmarks](public_benchmarks.md) page.

| Field | Problem | Script |
|---|---|---|
| Structure | [NAFEMS fracture tests 1.1, 2.1 and 3: cracks in plates](#nafems-fracture-tests-11-21-and-3-cracks-in-plates) (this page) | [`verification_plate_cracks.py`](../../../examples/galerkin/verification_plate_cracks.py) |
| Structure | [NAFEMS LE6: a skew plate under pressure](#nafems-le6-a-skew-plate-under-pressure) (this page) | [`verification_skew_plate.py`](../../../examples/galerkin/verification_skew_plate.py) |
| Structure | [MacNeal–Harder twisted beam](#macnealharder-twisted-beam) (this page) | [`verification_twisted_beam.py`](../../../examples/galerkin/verification_twisted_beam.py) |
| Structure | [NAFEMS test 21: frequencies of a thick plate](#nafems-test-21-frequencies-of-a-thick-plate) (this page) | [`verification_thick_plate_modes.py`](../../../examples/galerkin/verification_thick_plate_modes.py) |
| Structure | [NAFEMS tests 5, 5H and 5T: vibration of a deep beam](#nafems-tests-5-5h-and-5t-vibration-of-a-deep-beam) (this page) | [`verification_deep_beam_vibration.py`](../../../examples/galerkin/verification_deep_beam_vibration.py) |
| Structure | [NAFEMS LE1: elliptic membrane](public_benchmarks.md) | — |
| Structure | [NAFEMS LE10: thick plate](public_benchmarks.md) | — |
| Structure | [Measured warpage of a silicon strip with copper](public_benchmarks.md) | — |
| Heat | [NAFEMS T2: a bar that radiates from its end](#nafems-t2-a-bar-that-radiates-from-its-end) (this page) | [`verification_radiating_bar.py`](../../../examples/galerkin/verification_radiating_bar.py) |
| Heat | [NAFEMS T3: a bar with an oscillating end temperature](#nafems-t3-a-bar-with-an-oscillating-end-temperature) (this page) | [`verification_transient_bar.py`](../../../examples/galerkin/verification_transient_bar.py) |
| Heat | [NAFEMS axisymmetric transient: a cylinder heated at its surface](#nafems-axisymmetric-transient-a-cylinder-heated-at-its-surface) (this page) | [`verification_cylinder_heating.py`](../../../examples/galerkin/verification_cylinder_heating.py) |
| Heat | [NAFEMS axisymmetric steady: an annulus with a heated band](#nafems-axisymmetric-steady-an-annulus-with-a-heated-band) (this page) | [`verification_heated_annulus.py`](../../../examples/galerkin/verification_heated_annulus.py) |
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
| Acoustics | [A rigid cavity with a half-height wall](#a-rigid-cavity-with-a-half-height-wall) (this page) | [`verification_baffled_cavity.py`](../../../examples/galerkin/verification_baffled_cavity.py) |
| Acoustics | [An L-shaped cavity with pressure-release sides](#an-l-shaped-cavity-with-pressure-release-sides) (this page) | [`verification_l_cavity_acoustics.py`](../../../examples/galerkin/verification_l_cavity_acoustics.py) |
| Acoustics | [End correction of a flanged pipe](#end-correction-of-a-flanged-pipe) (this page) | [`verification_flanged_pipe.py`](../../../examples/galerkin/verification_flanged_pipe.py) |
| Coupled | [NAFEMS T1: thermal stress around a hot spot](#nafems-t1-thermal-stress-around-a-hot-spot) (this page) | [`verification_hot_spot.py`](../../../examples/galerkin/verification_hot_spot.py) |
| Coupled | [NAFEMS fracture test 1.2: a crack opened by temperature](#nafems-fracture-test-12-a-crack-opened-by-temperature) (this page) | [`verification_thermal_crack.py`](../../../examples/galerkin/verification_thermal_crack.py) |
| Coupled | [Resonance of a piezoelectric cube](#resonance-of-a-piezoelectric-cube) (this page) | [`verification_piezoelectric_cube.py`](../../../examples/galerkin/verification_piezoelectric_cube.py) |
| Coupled | [Buoyant air in a square cavity](#buoyant-air-in-a-square-cavity) (this page) | [`verification_natural_convection.py`](../../../examples/galerkin/verification_natural_convection.py) |
| Coupled | [Timoshenko bimetal strip](public_benchmarks.md) | — |
| Coupled | [NAFEMS LE11: thermal stress in a solid](public_benchmarks.md) | — |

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

With 16 elements per side Newton's method does not converge at Re = 500, so meshes below 32 run Re = 100 only. The script puts the nodes of the
lid at exactly y = 1: with prescribed velocity on the whole boundary, the solver refuses a lid that rounding leaves uneven by 10⁻¹⁶. The test runs Re = 100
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

**This is a variant.** The axisymmetric eddy-current solver has no input for an applied field. A thin spherical layer of current at 0.5 m, growing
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
