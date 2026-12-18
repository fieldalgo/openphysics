# Public-reference benchmarks and a measured case

**English** | [한국어](../../locales/ko/pages/packages/galerkin/public_benchmarks.md)

Problems whose answers are published and can be checked by anyone. The first two
(a bimetal strip and NAFEMS T4) are below; NAFEMS LE1 and LE10, the Schäfer–Turek
2D-1 cylinder flow and a measured warpage follow in
[Published values](#published-values-nafems-le1-nafems-le10-schäferturek-2d-1-and-a-measured-warpage).
The first two are solved
with the existing `galerkin` steady heat and prescribed-temperature mechanical
stages and compared with exact references and mesh refinement. No engine code
changed; the references are the new modules `refsol.bimetal` and
`refsol.thermal_convection`, which import no engine code. The gates are in
`tests/galerkin/test_public_benchmarks.py`; the picture is drawn by
`examples/galerkin/public_benchmarks.py`.

![Bimetal strip, NAFEMS T4 and mesh convergence](../../gallery/public_benchmarks.png)

## Bimetal strip (Timoshenko 1925)

**Reference.** S. Timoshenko, "Analysis of Bi-Metal Thermostats",
J. Opt. Soc. Am. 11(3), 233-255 (1925),
[doi:10.1364/JOSA.11.000233](https://doi.org/10.1364/JOSA.11.000233). Two
bonded layers of thickness t1, t2 (moduli E1, E2, expansions alpha1, alpha2)
heated uniformly by dT bend with the curvature

    kappa = 6 (alpha2 - alpha1) dT (1+m)^2 / (h [3 (1+m)^2 + (1+m n)(m^2 + 1/(m n))]),
    m = t1/t2, n = E1/E2, h = t1 + t2.

`refsol.bimetal.curvature` derives kappa from the zero axial force and zero
bending moment of the beam cross section (any number of layers);
`timoshenko_curvature` is the closed form above, `villarceau_curvature` the
equivalent form printed in the Wikipedia article
[Bimetallic strip](https://en.wikipedia.org/wiki/Bimetallic_strip) (accessed
2026-10-22, attributed there to Villarceau 1863), and
`stoney_uniaxial_curvature` the beam form of Stoney's relation
kappa = 6 sigma_f t_f/(E_s t_s^2) (G. G. Stoney, Proc. R. Soc. Lond. A 82,
172-175 (1909), [doi:10.1098/rspa.1909.0021](https://doi.org/10.1098/rspa.1909.0021)).
`tests/refsol/test_bimetal_reference.py` checks that the three forms agree to
1e-10 on random layer data, that the thin-film limit tends to Stoney's form,
and that `strip_fields` carries no section force or moment, is continuous at
the interface, has the plane-stress strains (finite differences) and the
closed-form curvature on its x = 0 face. The equibiaxial plate form of Stoney's
relation with (1 - nu_s) is a plate result and is not represented here.

**Why the beam formula is an exact 2D reference.** The beam field
eps_yy = a + b x, sigma_yy = E_i (a + b x - alpha_i dT), sigma_xx = sigma_xy = 0
satisfies equilibrium, compatibility, interface continuity and the traction-free
faces exactly in plane stress. On the end faces it leaves a self-equilibrated
axial stress. With that stress applied as the end traction the beam field is the
exact plane-stress solution, so the P1 solution must converge to it at the
usual rates. With traction-free ends it is the Saint-Venant solution: the
difference is confined to a few thicknesses from each end.

**Case.** Layer 1: 0.5 mm, E 200 GPa, nu 0.3, alpha 12e-6 1/K (steel-like);
layer 2: 0.5 mm, E 70 GPa, nu 0.33, alpha 23e-6 1/K (aluminium-like); length
20 mm (20 thicknesses); dT = +100 K from Tref = 293.15 K; plane stress;
handbook-type example constants, not certified data. kappa = 1.53425 1/m
(radius 0.652 m). Mesh `layered_rectangle_mesh([t1, h], L, [n, n], 40 n)`:
2n square cells across the thickness, 40n along the strip. Supports fix u at
(0, 0) and u_x at (0, L); the reference uses the same rigid-body choice. The
curvature of the solution is -2 times the quadratic coefficient of a parabola
fitted to u_x on the x = 0 face nodes (whole face with the exact end traction,
central half with free ends).

Exact end traction (`test_bimetal_strip_converges_to_the_timoshenko_field`,
`slow`), local run 2026-10-22 (macOS, Python 3.12, numpy 2.5.4, scipy 1.18.1):

| n | triangles | displacement L2, relative | order | stress L2, relative | order | curvature error |
|---|---|---|---|---|---|---|
| 1 | 160 | 4.96e-1 | | 1.03 | | -51.2 % |
| 2 | 640 | 2.01e-1 | 1.30 | 6.85e-1 | 0.58 | -20.8 % |
| 4 | 2 560 | 5.97e-2 | 1.75 | 3.81e-1 | 0.85 | -6.15 % |
| 8 | 10 240 | 1.57e-2 | 1.93 | 1.97e-1 | 0.96 | -1.61 % |
| 16 | 40 960 | 3.98e-3 | 1.98 | 9.91e-2 | 0.99 | -0.41 % |

Gates (n = 1, 2, 4, 8): displacement and curvature orders >= 1.6 and stress
order >= 0.8 on the last two intervals; curvature error and displacement error
at n = 8 <= 2.5e-2; support reactions <= 1e-9 E alpha dT h. The quick test
(`test_bimetal_closed_form_and_quick_mesh`, n = 4, both end conditions) gates
the central-half curvature at 8e-2. The coarse meshes are far off because P1
triangles are stiff in bending (two elements across the thickness at n = 1);
the error falls at second order, as the figure shows.

Free ends (`test_free_ended_strip_has_the_timoshenko_curvature_away_from_the_ends`,
`slow`): the central-half curvature of the free-ended strip equals that of the
exact-traction strip to 2e-10 relative at n = 4 and 8 (gate 1e-4), so on this
20-thickness strip the end effect does not reach the central half; its error
against the closed form is the same -6.15 % and -1.61 %. The whole-face fit and
the global L2 errors of the free-ended strip do see the end zones (displacement
L2 5.8e-3 instead of 4.0e-3 at n = 16) and are reported, not gated.

## NAFEMS T4: two-dimensional heat transfer with convection

**Reference.** A 0.6 m by 1.0 m rectangle, conductivity 52 W/(m K), no source;
the edge y = 0 at 100 °C, the edge x = 0 insulated, the edges x = 0.6 m and
y = 1.0 m convecting with h = 750 W/(m² K) to 0 °C; target temperature 18.3 °C
at (0.6, 0.2) m. The statement and target are reproduced from two public
benchmark documents that cite NAFEMS: DIANA FEA,
[Two-Dimensional Heat Transfer with Convection](https://tutorials.dianafea.com/2DHeatTransferConvection.pdf)
(citing NAFEMS, *The Standard NAFEMS Benchmarks*, 1990) and FEATool
Multiphysics [ex_heattransfer4.m](https://www.featool.com/doc/ex__heattransfer4_8m)
(citing A. D. Cameron, J. A. Casey and G. B. Simpson, *Benchmark Tests for
Thermal Analysis*, NAFEMS, 1986); both accessed 2026-10-22. Only the published
numbers are reproduced ([NOTICE](../../../packages/galerkin-refsol/NOTICE)).
The target is quoted to 0.1 °C.

`refsol.thermal_convection.series` is the separation-of-variables solution of
the same boundary-value problem: cos(lam_n x) with lam_n tan(lam_n W) = h/k,
the y dependence satisfying the top Robin condition, coefficients from the hot
edge. It gives T(0.6, 0.2) = 18.2538 °C, inside the quoted precision of the
NAFEMS value. `tests/refsol/test_thermal_convection_reference.py` checks the
eigenvalue equation, Laplace's equation and Fourier's law by finite
differences, the Robin, insulated and hot-edge conditions, geometric
convergence of the interior values, and linearity in the temperature offset.

**Case.** `rectangle_mesh(0.6, 1.0, 6n, 10n)`, square cells of 0.1 m / n; hot
edge as Dirichlet 373.15 K; `convection={'right': (750, 273.15), 'top': (750, 273.15)}`;
the untagged left edge is insulated by default. The target point is a mesh node
for every n.

| n | triangles | T(0.6, 0.2), °C | error vs series, °C | order | L2 error, relative (whole) | order | L2 error, relative (y >= 0.1 m) | order |
|---|---|---|---|---|---|---|---|---|
| 1 | 120 | 17.2813 | -0.972 | | 1.85e-2 | | 7.53e-3 | |
| 2 | 480 | 18.0048 | -0.249 | 1.97 | 6.12e-3 | 1.59 | 1.97e-3 | 1.93 |
| 4 | 1 920 | 18.1936 | -0.0602 | 2.05 | 1.95e-3 | 1.65 | 5.02e-4 | 1.97 |
| 8 | 7 680 | 18.2389 | -0.0149 | 2.02 | 6.00e-4 | 1.70 | 1.26e-4 | 1.99 |
| 16 | 30 720 | 18.2500 | -0.00371 | 2.00 | 1.79e-4 | 1.74 | 3.15e-5 | 2.00 |
| 32 | 122 880 | 18.2528 | -0.00093 | 2.00 | 5.30e-5 | 1.76 | 7.89e-6 | 2.00 |

Gates (`test_nafems_t4_converges_at_second_order_away_from_the_hot_corner`,
`slow`, n = 2, 4, 8, 16): point and far-field L2 orders >= 1.8 and whole-domain
L2 order >= 1.5 on the last two intervals; point error at n = 16 <= 1e-2 °C and
far-field L2 error <= 1e-4. The quick test (n = 8) gates the point value at
2.5e-2 °C from the series and at the quoted precision 0.1 °C from the NAFEMS
value. The whole-domain L2 rate stays below two because of the corner at
(0.6, 0), where the 100 °C edge meets the convecting edge; away from the hot
edge the rate is two.

## Published values: NAFEMS LE1, NAFEMS LE10, Schäfer–Turek 2D-1, and a measured warpage

Four more cases, added on 2026-12-18. Each reference value, quantity, mesh ladder, tolerance and
expected convergence order was registered before any of them was computed, and the verdicts below
are those of the registered criteria. A criterion that was not met is reported with its numbers
and is not asserted by the tests. The cases, meshes and point recovery are in
`tests/galerkin/published_benchmark_cases.py`, and the gates are in
`tests/galerkin/test_public_benchmarks_published.py`. No engine code changed. Only the published
numbers are quoted; no figure, table or text of the documents is reproduced.

Judgement run: 2026-12-18, Linux x86_64, 4 cores, 15 GB, Python 3.12 with the pinned
`tools/requirements-py312-linux.txt` (NumPy 2.5.4, SciPy 1.18.1).

### Sources

The NAFEMS documents are sold, and nafems.org gives no terms for quoting them. So the two NAFEMS
values are taken from published documents that quote them. The original source and the document
actually read are listed separately.

| Case | Original source (not read) | Read, as quoted in | Accessed |
|---|---|---|---|
| LE1 | NAFEMS, *The Standard NAFEMS Benchmarks*, TNSB Rev. 3 (1990), test LE1; G. A. O. Davies, R. T. Fenner, R. W. Lewis, *Background to Benchmarks*, NAFEMS (1993), p. 5 | COMSOL, "Stress Analysis of an Elliptic Membrane" (COMSOL 6.4 Application Library documentation, PDF: geometry p. 2, material and loads p. 3, target p. 6); Abaqus Benchmarks Guide 4.2.1, "LE1: Plane stress elements—elliptic membrane" | 2026-12-18 |
| LE10 | NAFEMS TNSB Rev. 3 (1990), test LE10; *Background to Benchmarks* (1993), p. 77 | COMSOL, "Thick Plate Stress Analysis" (COMSOL 6.4 Application Library documentation, PDF: geometry and loads p. 2, constraints and target p. 3); Abaqus Benchmarks Guide 4.2.10, "LE10: Thick plate under pressure" | 2026-12-18 |
| 2D-1 | M. Schäfer, S. Turek, "Benchmark computations of laminar flow around a cylinder", Notes Numer. Fluid Mech. 52, 547–566 (1996); reference values from M. Nabh, Heidelberg preprint 42/98 (1998) | FeatFlow, [DFG flow around cylinder benchmark 2D-1](https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark1_re20.html) | 2026-12-18 |
| Measured | M. Calabretta, A. Sitta, S. M. Oliveri, G. Sequenzia, "Warpage Behavior on Silicon Semiconductor Device: The Impact of Thick Copper Metallization", Appl. Sci. 11, 5140 (2021), [doi:10.3390/app11115140](https://doi.org/10.3390/app11115140), CC BY 4.0 | the article itself: sample in section 2, Table 1 (materials), Table 2 (measured warpage) | 2026-12-18 |

### NAFEMS LE1: elliptic membrane (plane stress)

**Problem.** The quarter ring between the ellipses (x/2)² + y² = 1 and
(x/3.25)² + (y/2.75)² = 1 (m), x, y ≥ 0. Plane stress with E = 210 GPa and ν = 0.3. A uniform
outward normal traction of 10 MPa acts on the outer ellipse. The symmetry conditions are u_x = 0 on
x = 0 and u_y = 0 on y = 0. The target is σ_yy = **92.7 MPa** at D = (2, 0), quoted to three digits.

**Case.** `solve_elasticity(..., plane="stress", element_order=2)` on straight-sided P2 triangles
(`curved_edges` takes circles only). The mapped mesh uses 3n equal steps of the elliptic angle and
2n equal steps on the straight line from the inner to the outer ellipse, with each cell split on one
diagonal. Every boundary node lies on its ellipse. The P2 result gives stresses at triangle
centroids, so σ at D is the value at D of a linear least-squares fit to the centroid stresses of the
8 triangles in the 2 × 2 cells at D.

| n | triangles | σ_yy(D), MPa | error vs 92.7, MPa | order | σ_xx(D), MPa | τ_xy(D), MPa |
|---|---|---|---|---|---|---|
| 4 | 192 | 78.234 | −14.466 | | 8.668 | −10.254 |
| 8 | 768 | 88.180 | −4.520 | 1.68 | 3.088 | −5.174 |
| 16 | 3 072 | 91.486 | −1.214 | 1.90 | 0.861 | −1.911 |
| 32 | 12 288 | 92.373 | −0.327 | 1.89 | 0.216 | −0.588 |
| 64 | 49 152 | 92.590 | −0.110 | 1.57 | 0.053 | −0.164 |

Richardson extrapolation from n = 16, 32 and 64 (observed order 2.03) gives **92.660 MPa**. The
exact σ_xx and τ_xy at D are zero; the fit's values fall by factors of 3 to 4 per refinement.

| Criterion | Registered | Measured | Verdict |
|---|---|---|---|
| LE1-a | \|σ(64) − 92.7\| ≤ 0.5 % | −0.12 % | met |
| LE1-b | Richardson value within ±0.10 MPa of 92.7 | 92.660 (−0.040) | met |
| LE1-c | last order ≥ 1.5 | 1.57 | met |

The last order is measured against the three-digit target. The extrapolated value lies 0.04 MPa
below it, so the order against 92.7 falls on the finest meshes. The COMSOL document reports
92.65817 MPa as the value its own convergence study approaches. That is another code's number:
it is reported here and is not a criterion. Required CI (`slow`) runs n = 8, 16, 32 and asserts
an error of at most 1 % at n = 32 (measured 0.35 %) and an order of at least 1.5 from 16 to 32
(1.89).

### NAFEMS LE10: thick plate under pressure (3D)

**Problem.** The LE1 quarter ring extruded over 0 ≤ z ≤ 0.6 m, with E = 210 GPa and ν = 0.3. A
pressure of 1 MPa acts on the top face z = 0.6. The supports are:

- u_x = 0 on x = 0 and u_y = 0 on y = 0;
- u_x = u_y = 0 on the outer elliptic face;
- u_z = 0 on the line of that face at mid-thickness, z = 0.3.

The target is σ_yy = **−5.38 MPa** at D = (2, 0, 0.6), on the top face at the hole.

**Case.** `solve_elasticity_3d` on `QuadraticMesh3D.from_mesh` (ten-node tetrahedra,
straight-sided). The plan is the LE1 map with 3n × 2n cells, with 2n equal layers in z. Each
hexahedron is split into six tetrahedra along its main diagonal. σ at D is the mean, over the
tetrahedra that have D as a vertex, of the stress from the quadratic displacement field evaluated
at D.

| n | ten-node tetrahedra | unknowns | σ_yy(D), MPa | change, MPa | seconds |
|---|---|---|---|---|---|
| 2 | 576 | 3 159 | −5.0699 | | 0.1 |
| 3 | 1 944 | 9 633 | −5.1576 | (reported only) | 1.1 |
| 4 | 4 608 | 21 675 | −5.2167 | −0.1468 from n = 2 | 5.8 |
| 6 | 15 552 | 69 375 | −5.2849 | (reported only) | 76 |
| 8 | 36 864 | 160 083 | −5.3197 | −0.1030 from n = 4 | 229 |

| Criterion | Registered | Measured | Verdict |
|---|---|---|---|
| LE10-a | \|σ(8) + 5.38\| ≤ 2 % | 1.12 % | met |
| LE10-b | Richardson value (n = 2, 4, 8) within 1 % of −5.38 | −5.562 MPa (3.4 %), order 0.51 | **registered, not met** |
| LE10-c | \|σ(8) − σ(4)\| ≤ 0.6 \|σ(4) − σ(2)\| | 0.1030 > 0.0881 MPa (ratio 0.70) | **registered, not met** |

The point value converges slowly: the observed order is about 0.5, against the 1 to 2 that was
expected, and the n = 3 and 6 values follow the same curve. A possible cause, identified after the
results and not verified: D lies on the 90° edge where the pressure-loaded top face meets the free
hole face. The applied traction jumps there, so the stress near the edge need not be smooth, and the
value at the edge itself converges slowly or not at all. Whether the NAFEMS figure is the limit of
this sequence is therefore not established here. The finest value, −5.32 MPa, is within 1.1 % of
it. Required CI (`slow`, 248 s) runs the judgement ladder and asserts LE10-a only. The other two
criteria are printed with their values.

### Schäfer–Turek 2D-1: steady flow past a cylinder at Re = 20

**Problem.** The channel [0, 2.2] × [0, 0.41] minus the disk of radius 0.05 at (0.2, 0.2), with
ρ = 1 and ν = 0.001. The inflow is u = (4U y (0.41 − y)/0.41², 0) with U = 0.3, so the mean inflow
is 0.2. The walls and the cylinder are no-slip, and the outflow is do-nothing in the gradient form
ν ∂_n u − p n = 0. The quantities and their references are:

- C_D = 2 F_D/(0.2² · 0.1) = **5.57953523384**;
- C_L = **0.010618948146**;
- Δp = p(0.15, 0.2) − p(0.25, 0.2) = **0.11752016697**.

**Case.** `solve_navier_stokes(..., mass_density=1, dynamic_viscosity=1e-3)`, Taylor–Hood P2/P1 on
straight-sided triangles. The mesh at level m is:

- an O-grid between the circle (4m segments) and the square [0, 0.41]², with m layers stretched
  towards the cylinder;
- a 3m × m grid on the downstream rectangle.

The forces come from the discrete momentum residual with the weight e_x or e_y on every velocity
location of the cylinder. Δp is the difference of the P1 pressure at the two vertices.

galerkin's natural outflow condition is the symmetric-stress traction (−p I + 2μ ε(u)) n. The
gradient-form condition equals it plus the traction μ (∇u)ᵀ n. For a fully developed outflow, that
traction is (0, μ u′(y)) with the inflow parabola. That is what the registered case prescribes on
x = 2.2, so the substitution is exact only if the outflow is fully developed. As a sensitivity check
(reported only), m = 32 was also solved with zero traction. C_D changed by 8 × 10⁻¹⁰, C_L by
2.4 × 10⁻⁹ and Δp by 1.1 × 10⁻¹¹.

| m | triangles | unknowns | C_D | C_D error | order | C_L | C_L error | Δp | Δp error | seconds |
|---|---|---|---|---|---|---|---|---|---|---|
| 8 | 896 | 4 312 | 5.557884 | −2.17e-2 | | 0.0114780 | +8.6e-4 | 0.1178015 | +2.8e-4 | 1.2 |
| 16 | 3 584 | 16 688 | 5.574317 | −5.22e-3 | 2.05 | 0.0105036 | −1.2e-4 | 0.1175929 | +7.3e-5 | 5.2 |
| 32 | 14 336 | 65 632 | 5.578248 | −1.29e-3 | 2.02 | 0.0105997 | −1.9e-5 | 0.1175385 | +1.8e-5 | 28 |
| 64 | 57 344 | 260 288 | 5.579214 | −3.22e-4 | 2.00 | 0.0106152 | −3.8e-6 | 0.1175247 | +4.5e-6 | 211 |

| Criterion | Registered | Measured (m = 64) | Verdict |
|---|---|---|---|
| ST1-a | \|C_D − ref\|/ref ≤ 1e-3 | 5.8e-5 | met |
| ST1-b | \|C_L − ref\| ≤ 2e-4 | 3.8e-6 | met |
| ST1-c | \|Δp − ref\|/ref ≤ 1e-3 | 3.8e-5 | met |
| ST1-d | C_D order 32 → 64 ≥ 1.5 | 2.00 | met |

Newton took 7 steps at every level. Required CI (`slow`, 33 s) runs m = 8, 16, 32 and asserts, at
m = 32:

- C_D within 5e-3 relative (measured 2.3e-4);
- C_L within 1e-3 absolute (1.9e-5);
- Δp within 5e-3 relative (1.5e-4);
- a C_D order of at least 1.5 from 16 to 32 (2.02).

### Measured case: warpage of a silicon strip with a 20 µm copper film

**Measurement.** Calabretta et al. measured the warpage of 50 × 10 mm slices by phase-shift
projection moiré while heating them. The slices are 730 µm of silicon with a 20 µm
electro-deposited copper film; TiW 0.3 µm and a 0.2 µm seed layer lie between them. In the linear
range of the second heating, 50–90 °C, the measured warpage changes by **0.700 µm/°C** (their
Table 2).

**Same problem.** This follows the paper's own elastic model. The strip is 50 × 10 mm, silicon
730 µm plus copper 20 µm, bonded, with the TiW and seed layers neglected. The materials are the
temperature-independent values of their Table 1:

- silicon: E 120 GPa, α 2.5 ppm/K, ν 0.28;
- copper: E 77.5 GPa, α 16.4 ppm/K, ν 0.364.

The strip is stress-free at 50 °C, uniformly at 90 °C, and free to expand.
`solve_thermoelasticity_3d` runs on ten-node tetrahedra over a quarter model with symmetry planes
and one vertical support. The in-plane grid is 10k × 2k, with 2k layers through the silicon and k
through the copper. The model warpage is the peak-to-valley of u_z on the copper surface along the
50 mm centre line, divided by 40 K.

| k | ten-node tetrahedra | unknowns | warpage, µm/°C | seconds |
|---|---|---|---|---|
| 1 | 360 | 2 205 | 0.678015 | 0.05 |
| 2 | 2 880 | 14 391 | 0.678056 | 1.4 |
| 4 | 23 040 | 103 275 | 0.678079 | 170 |

| Criterion | Registered | Measured | Verdict |
|---|---|---|---|
| M-a | \|δ(4) − δ(2)\| ≤ 0.5 % of δ(4) | 3.3e-5 | met |
| M-b | \|δ(4) − 0.700\| ≤ 10 % of 0.700 | 0.6781, −3.1 % | met |

Against the same measurement, for comparison:

| Method | µm/°C | vs 0.700 |
|---|---|---|
| This model (k = 4) | 0.6781 | −3.1 % |
| Bimetal beam closed form (`refsol.bimetal`, moduli E) | 0.6045 | −13.6 % |
| Same closed form with plate moduli E/(1 − ν) | 0.6781 | −3.1 % |
| Paper's own FE model | 0.660 | −5.7 % |
| Paper's Timoshenko / Stoney values | 0.605 / 0.632 | −13.6 % / −9.7 % |

The thermal mismatch is equal in both in-plane directions, so the strip bends almost spherically
and the model lands on the plate form of the closed form. The paper states no measurement
uncertainty, so the 10 % band is our own registered choice, not a published error bar. Several
things are not verified:

- whether the measured cutline spans the full 50 mm;
- the effect of the neglected 0.5 µm of TiW and seed copper;
- the uncertainty of the Table 1 values.

A met criterion here is evidence for this strip under this elastic temperature step only. It says
nothing about the annealing, plasticity or grain growth that the same paper reports outside
50–90 °C. Required CI (`slow`, 167 s) runs k = 1, 2, 4 and asserts both criteria.

## Scope and limits

- Plane stress, small strain, uniform temperature, P1 triangles; the strip
  reference is a beam field and holds for plane stress only.
- The NAFEMS target is a published number quoted to 0.1 °C; the acceptance
  gates use the exact series of the stated problem, and the published value is
  checked at its quoted precision.
- LE1 and LE10 use straight-sided quadratic elements on curved boundaries; the
  2D-1 cylinder is a polygon. Point values come from the recoveries stated above.
- Agreement with these references is evidence for the heat, mechanical and
  flow stages on these problems. It says nothing about temperature-dependent
  materials, contact, plasticity, creep or any lifetime quantity.

## Reproduce

```bash
python -m pytest -q tests/refsol/test_bimetal_reference.py tests/refsol/test_thermal_convection_reference.py tests/galerkin/test_public_benchmarks.py
python examples/galerkin/public_benchmarks.py out-dir        # figure and numbers; --quick for coarse meshes
python -m pytest -q tests/galerkin/test_public_benchmarks_published.py -s   # LE1, LE10, 2D-1, measured case
python tests/galerkin/published_benchmark_cases.py out.json  # full judgement ladders (about 15 minutes)
```
