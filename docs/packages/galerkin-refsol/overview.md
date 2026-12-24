# galerkin-refsol — reference solutions for validating galerkin

**English** | [한국어](../../locales/ko/pages/packages/galerkin-refsol/overview.md)

[Suite documentation](https://github.com/fieldalgo/openphysics/blob/main/docs/README.md)

Closed-form solutions and published high-accuracy benchmarks used as the
answer key for the [galerkin](https://github.com/fieldalgo/openphysics/blob/main/packages/galerkin/README.md)
FEM engine. It is a separate package in the same monorepo;
the grader never imports the code it grades. It depends only on numpy and scipy;
`refsol.bent_slab` alone needs the optional `mpmath` when called.

A numerical solver is software that can be plausibly wrong. This package is
the part that does not depend on the discretization.

The Python package name is `refsol` (`from refsol import fiber`).

## What is in it

| module | contents | self-checks |
|---|---|---|
| `refsol.thermoelasticity` | Prescribed-Kelvin uniform free/constrained, compatible and sine fields; out-of-plane stress and physical elastic energy | Original three-dimensional law, no FEM imports |
| `refsol.thermal` | Kelvin slab and steady sine manufactured fields; heat flux W/m^2 and source W/m^3 | Direct analytic derivatives, no engine imports |
| `refsol.thermal_boundary` | Steady slabs and a sine field with a prescribed inward heat flux and Robin convection | Closed forms, no engine imports |
| `refsol.transient_heat` | Uniform insulated heating, moving affine field, manufactured sine solution; small dense P1 matrices and backward-Euler modal references | Analytic forms and dense eigenproblems, no engine imports |
| `refsol.thermal_multilayer` | Steady conduction through layered walls with piecewise-constant conductivity and a uniform source per layer: series slab and concentric composite cylinder, temperature and normal flux continuous at the interfaces | Boundary values and series resistance without source, interface continuity, Fourier's law and energy balance by finite differences, textbook single layer; no engine imports |
| `refsol.plug_flow_wall` | A plug flow over a thin lumped wall after an inlet temperature step (`PlugFlowWall`): the bulk temperature history at a station by a Laplace transform in t and x, the delay form of s + U p, the inversion in s done exactly and one numerical inversion (fixed Talbot, or de Hoog with a quotient-difference continued fraction); the model's validity numbers | Known transforms, the two inversions against each other (5.3e-13), the beta -> 0 and long-time limits, the t'/beta scaling, and an independent finite-volume run of the same model in characteristic variables (1.4e-5 at its finest grid, order 2.0); no engine imports |
| `refsol.transient_heat_multilayer` | Transient conduction through a layered wall by an eigenfunction series (`LayeredWall`): eigenvalues by bisection on the exact Pruefer zero count, so none is skipped; fixed end temperatures, given initial amplitudes or source-driven starts | Single-layer sine series, two-layer characteristic equation, independent fine finite-element eigenvalues, c-weighted orthogonality and interface conditions, PDE/boundary/initial residuals, steady long-time limit; no engine imports |
| `refsol.elasticity_multilayer` | Perfectly bonded layered isotropic solids in plane stress or strain: axial laminate with free faces, series bar under uniform axial stress (matched lateral strain only) and a concentric composite cylinder under pressure with a per-layer logarithmic temperature change | Traction-free faces and the elastic law, Lamé single shell, Timoshenko thermal stresses, stress-free uniform heating, equilibrium with interface and boundary conditions; no engine imports |
| `refsol.thermoelastic_traction` | Combined thermal-strain and traction fields, polynomial manufactured solutions and `traction_from_stress` from the original 3D law | NumPy/stdlib only, no engine imports |
| `refsol.elasticity_traction` | Plane stress/strain uniaxial and shear fields, Cartesian sigma*n and polynomial traction resultants | Closed forms and direct differentiation, no FEM imports |
| `refsol.elasticity` | Homogeneous isotropic plane stress/strain: affine fields, closed-form stress and a smooth manufactured solution | Material coefficients, engineering shear and independent force differentiation |
| `refsol.elasticity3d` | closed-form 3D linear elasticity ([page](elasticity3d.md)): Lame thick spherical shell and thick cylinder (plane strain, open and closed ends) under pressure, Kelvin's point force, Boussinesq's normal point load; displacement, gradient, strain, stress | Fields rewritten in mpmath and differenced (Navier equation, Hooke's law), boundary tractions, resultants over spheres and hemispheres by quadrature, the plane-strain cylinder against elasticity_multilayer; no engine imports |
| `refsol.axisymmetric_tm0` | axisymmetric TM0 references in `exp(-i omega t)` ([page](axisymmetric_tm0.md)): coax TEM cascade S (T1, T2), TM0n cutoffs and a coaxial step by mode matching with its static shunt capacitance (T3), radial parallel-plate line with the exact Hankel DtN, matched or shorted (T4), spherical TM_l0 multipoles with radiated power and DtN (T6) | Fabry-Perot form, Lommel overlaps by quadrature, unitarity and reciprocity, mode-count convergence, static vs dynamic step C, Maxwell by finite differences, power flux through spheres; no engine imports |
| `refsol.slab` | planar dielectric waveguide TE/TM modes, symmetric or asymmetric; TE field profile | mode count vs cutoff formula, even-mode equation, interface continuity |
| `refsol.lossy_slab` | multilayer slab with complex permittivity, public values in `exp(-i omega t)` (the transfer matrix computes in `exp(+i omega t - i beta z)` and converts once): transfer-matrix characteristic function, bound absorbing modes continued from the lossless `slab` roots, substrate-leaky modes on the outgoing sheet, field profiles | lossless limit equals `slab`, normalized residual ≤ 1e-12, first-order perturbation theory (TE confinement factor, TM vector formula) to O(n''^2), interface and layer equations by finite differences, exp(-2 k0 gamma gap) tunnelling rate, path-independent continuation |
| `refsol.fiber` | step-index fiber: scalar LP modes (Gloge), exact vector modes TE/TM/HE/EH, and exact vector group index by implicit differentiation (`vector_group_index`, indices frozen at the wavelength) and exact vector mode fields (`vector_mode_field`, public values in `exp(-i omega t)`: computed in galerkin's kernel frame and converted once); keyword-only SI registry names (`radius` the core radius, `refractive_index` the pair (core, cladding), `vacuum_wavelength`, `points` (Q,2)), lossless | LP count vs Bessel cutoffs, LP11 cutoff at 2.4048, HE11 ≈ LP01 in weak guidance, LP11 group degeneracy, Rudolph–Neumann approximation; group index vs Richardson-extrapolated refined roots (with material dispersion through the tests' internal form), residual partials vs central differences; field continuity singular at the root, interface conditions (E_phi, E_z, n^2 E_r), `div E = 0` with `+i beta E_z` |
| `refsol.metallic` | rectangular waveguide cutoffs (`rect_waveguide_cutoffs(*, box_size, n_max=5, include_tm=False)`, the cross-section (a, b) in m, since L3 commit 11e), rectangular cavity resonances (`rect_cavity_resonances(*, box_size, n_max=3)`, the box (a, b, d) in m, since L3 commit 12), coaxial potential and field (`coax_potential(points, *, position, prescribed_electric_potential)`, SI registry names since L3 commit 10) | closed forms |
| `refsol.eddy_current_3d` | closed-form 3D quasi-static eddy currents ([page](eddy_current_3d.md)) in `exp(-i omega t)`: conducting sphere (fields, dipole moment, absorbed power; Landau-Lifshitz in SI) and infinite cylinder in a uniform AC field; DC mutual inductance of coaxial loops (elliptic) and self-inductance of a round-wire loop (quadrature) | Landau-Lifshitz, Maxwell by finite differences, loss by quadrature and surface flux, low-frequency and skin limits, Neumann integral, two quadratures of the loop L; no engine imports |
| `refsol.eddy_current_axisymmetric` | axisymmetric eddy-current coil impedances in `exp(-i omega t)`, one turn ([page](eddy_current_axisymmetric.md)): a coil wound on a long conducting cylinder (closed form with fields) and a coil above a layered plate (Dodd–Deeds integral, own layer recursion; source grade: secondary transcription LLNL-TR-830542) | Field integrals of R and L, Maxwell by finite differences, DC and skin limits, the transcribed Dodd–Deeds Eqs. (1)/(6), elliptic-integral air and mirror-coil inductances, two quadratures; no engine imports |
| `refsol.electroquasistatic` | closed-form electroquasistatics in `exp(-i omega t)`: admittance of lossy layers in series and of two concentric lossy shells; the step response of two layers (Maxwell-Wagner) and of two shells (interface potential, interface charge, delivered charge); a lossy sphere in a ball held at `-E0 z`, at one frequency and after a step | the interface charge equations integrated by DOP853 to 1e-10, the shells by quadrature, the sphere by its interface and boundary conditions; no engine imports |
| `refsol.electrostatics` | coaxial-line capacitance `2 pi eps0 eps_r / ln(b/a)` and two-layer parallel-plate series capacitance per metre of depth (`capacitance_per_depth`), real or complex `relative_permittivity` (`exp(-i omega t)`, loss `Im >= 0`); keyword-only SI registry names (`position` for the radii, `thickness` and `relative_permittivity` per layer, `length`); re-exports the coaxial potential | closed forms; the plate case is exact in P1 |
| `refsol.eddy_current` | closed-form 2D eddy-current series impedance per metre ([page](eddy_current.md)): round wire (internal `Z = q I0/(2 pi a sigma I1)`, alone or inside an ideal return), coax with skin-affected inner and outer conductors, bar in a slot behind a gap (`q coth(qt)/(sigma w) + i omega mu0 g/w`); `A`, `B`, `H`, `J` phasors at points; public `exp(-i omega t)` (`Z = R - i omega L`) with real R and L | PDE, curl and current equation by finite differences, interfaces and boundaries, loss and inductance by `scipy.integrate`, DC limits against `refsol.magnetostatics`, surface-impedance limits; no engine imports |
| `refsol.magnetostatics_nonlinear` | closed-form nonlinear B-H magnetostatics ([page](magnetostatics_nonlinear.md)): the Froehlich curve with closed-form H(B), energy and coenergy densities; layered slab (N1), coax with a nonlinear ring (N2) and solenoid with a nonlinear core (N3) where Ampère fixes H: fields, W, W' and flux linkage | Quadrature of the curve and of every integral, `W + W' = integral B.H`, `dW'/dI = Lambda`, finite-difference curl, linear limits against `refsol.magnetostatics`; no engine imports |
| `refsol.poroelasticity` | closed-form quasi-static Biot consolidation ([page](poroelasticity.md)): Terzaghi's confined column and Mandel's plane-strain specimen (pore pressure, displacements, settlement, consolidation coefficients) | Undrained and drained limits, Terzaghi's half-space and one-mode asymptotes, column and plate equilibrium from u and p, Mandel's root identity and the Mandel–Cryer peak; no engine imports |
| `refsol.stokes` | closed-form steady Stokes flows ([page](stokes.md)): Couette-Poiseuille channel, Hagen-Poiseuille pipe, Taylor-Couette between rotating cylinders (with the report-only Navier-Stokes pressure) and Kovasznay's flow with its Stokes body force; velocity, zero-mean pressure, flow rates, wall shear stresses and moments | Fields rewritten in mpmath and differenced (momentum and continuity), wall values, flow rates, shear stresses and moments by mpmath quadrature and differentiation, zero-mean pressure; no engine imports |
| `refsol.stokes3d` | closed-form steady 3D Stokes flows ([page](stokes3d.md)): rectangular-duct Poiseuille series with truncation bounds, flow rate and wall shear; elliptic-pipe Poiseuille; the Ethier-Steinman Beltrami field with its Stokes body force | Fields rewritten in mpmath and differenced (momentum, continuity, Navier-Stokes balance), truncation bounds against N and 4N terms, flow rates by quadrature, perimeter force balance, circular-pipe limit; no engine imports |
| `refsol.mhd_duct` | fully developed liquid-metal flow in a transverse magnetic field: Hartmann's channel in closed form, a rectangular duct as a series (insulating side walls with any Hartmann walls, or perfectly conducting Hartmann walls with any side walls), solid Hartmann walls of finite thickness, with flow rate and side-wall potential difference; a circular pipe with a thin wall up to Hartmann number 20 | Table I of Smolentsev et al. (2015) within one unit of its last digit, the two series against each other, the wide duct against the channel, the Poiseuille duct and pipe without a field, thick walls against thin ones, the pipe against its equations and finite differences |
| `refsol.piezoelectric` | closed-form linear piezoelectric statics ([page](piezoelectric.md)): laterally clamped thickness-mode plate (open, short, voltage), uniform and manufactured plane-strain fields with edge tractions and charges, strain-charge to e-form conversion, PZT-5H and PZT-4 data, report-only thickness-mode resonance | Fields rewritten in mpmath and differenced (equilibrium and Gauss), constitutive law substituted back, k_t^2 three ways, conversion round trip, plane-strain reduction against the full 3D law; no engine imports |
| `refsol.reacting_species` | closed forms for diluted species with reactions ([page](reacting_species.md)): Danckwerts axial-dispersion reactor, Thiele slab and cylinder, linear networks in a slab, Fisher–KPP front speed, Taylor–Aris dispersion, rotating Gaussian, steep outflow layer | SciPy `solve_bvp` and `quad` on the dimensionless problems, a SymPy PDE residual, the exact Taylor–Aris integral; no engine imports |
| `refsol.participating_radiation` | grey radiation in a participating slab or square: isothermal fluxes (exponential integral, chord integral), radiative equilibrium and conduction with radiation in a slab with grey walls | the ten-figure table of Rutily, Chevallier and Pelkowski (2006), the textbook fluxes of Howell et al., and the conducting and radiating limits ([values](../galerkin/participating_radiation.md#validation)) |
| `refsol.permanent_magnet_3d` | closed-form 3D permanent-magnet fields, forces and torques ([page](permanent_magnet_3d.md)): uniformly magnetized sphere (linear recoil, optional uniform applied field), its energy, the sphere in a spherical flux wall, two rigid spheres, a rigid sphere above an infinitely permeable plane (image dipole), torque in a uniform field | Fields rewritten in mpmath and differenced (div B, curl H, curl A), interface conditions, forces and torques against co-energy derivatives and the Maxwell stress, energies against volume quadrature; no engine imports |
| `refsol.acoustics` | closed-form time-harmonic linear acoustics ([page](acoustics.md)): rigid-box modes, a tube with a velocity source and an impedance end (reflection coefficient, input impedance), a pulsating sphere in free space and in a truncated shell, P1 and P2 dispersion on a uniform 1D mesh with the leading-term prediction | Fields rewritten in mpmath and differenced (Helmholtz and momentum), boundary values, brute-force mode enumeration and Rayleigh quotients, intensity conservation, the shell reproducing the free field, Bloch eigenvalues of the assembled cell; no engine imports |
| `refsol.homogenization` | effective properties of periodic 2D composites ([page](homogenization.md)): laminate conductivity and plane stiffness, the checkerboard, Wiener and Hashin–Shtrikman bounds, the Rayleigh multipole solution for the square array of circles, Voigt/Reuss and Hill's equal-shear stiffness | one material, ν = 0 decoupling, bound nesting, lattice sums against direct sums, Rayleigh against the Perrins approximant and Maxwell Garnett; no engine imports |
| `refsol.view_factors_2d` | closed-form 2D diffuse view factors ([page](view_factors_2d.md)): concentric cylinders and arcs, a cylinder in an eccentric circle, parallel cylinders, cylinder and strip or plane, parallel and offset strips, wedges, and two strips occluded by a cylinder; `ViewFactors` matrices with openings (rows sum to 1) and `PairViewFactor` pairs | Howell catalogue formulas, reciprocity and row sums, an independent double integral with exact visibility split at shadow boundaries, limits; no engine imports |
| `refsol.magnetostatics` | closed-form 2D magnetostatics ([page](magnetostatics.md)): planar coax (P1), thick-outer coax (P2), layered slab (P3), sine manufactured (P4); axisymmetric uniform-B patch (X1), long thick-wound solenoid with a permeable core (X2), manufactured `A_phi` (X3); `A`, `B`, `H`, `J` at points, energy (J/m planar, J axisymmetric) and inductance; keyword-only SI registry names, real `relative_permeability > 0` | PDE and curl by finite differences, interface and boundary conditions, energy by `scipy.integrate` of `B.H/2` and `1/2 A J`, inductance rederived as `2W/I^2`; no engine imports |
| `refsol.cavity` | every vacuum PEC box mode up to a frequency ceiling, with polarization and geometric degeneracy: `rectangular_cavity_modes(*, box_size, frequency_limit)` (the box (a, b, c) in m, the ceiling in Hz), each mode's real `frequency` (Hz) and `wavenumber_squared` (1/m^2) | independent Cartesian enumeration, no solver or mesh |
| `refsol.material_cavity` | complex resonances and Q of a PEC box uniformly filled or loaded by a lossy dielectric/magnetic slab (TE/TM-to-z transcendental roots); public values in `exp(-i omega t)` (passive `Im >= 0`, decaying `Im resonant_frequency < 0`, `Q = Re f / (-2 Im f)`; the formulas compute in `exp(+j*omega*t)` and convert once); keyword-only SI registry names (`box_size`, `thickness`, `frequency_limit`, `relative_permittivity` and `relative_permeability` as (slab, background) pairs for the slab, `wavenumber_squared`, `resonant_frequency`, `loss_tangent`) | vacuum limit equals the Cartesian spectrum, identical layers equal uniform rescaling, small-loss Q equals the energy filling factor |
| `refsol.wall_loss` | first-order conductor-loss Q of rectangular cavity modes per wall, split degenerate polarizations, uniform filling: `wall_loss_modes(*, box_size, frequency_limit, electrical_conductivity, relative_permittivity=1.0, relative_permeability=1.0)` and `pozar_te101_quality_factor(*, box_size, electrical_conductivity)` (m, Hz, S/m per wall or for all); each mode's complex `resonant_frequency` in `exp(-i omega t)` (`Im < 0` on a lossy wall) | Pozar TE101, numerical quadrature of a finite-difference curl, per-wall additivity, sqrt(sigma) scaling |
| `refsol.scattering` | plane wave on a circular cylinder: PEC (TM/TE) and dielectric, partial-wave series; scattering width (m); `exp(-i omega t)` as written (nothing converted); keyword-only SI registry names after `points` (`vacuum_angular_wavenumber`, `radius` the cylinder radius, `refractive_index`, `kind`, `terms`) | boundary conditions satisfied to 1e-9, interface continuity, geometric-optics limit; outgoing `exp(+i k r)` and absorption `>= 0` for `Im n >= 0` |
| `refsol.beams` | closed-form Timoshenko beams ([page](beams.md)): the end-loaded cantilever, the uniformly loaded simple span, and the natural frequencies of pinned–pinned (the exact quadratic) and clamped–free (Huang's characteristic determinant) beams | The determinant route reproduces the pinned–pinned closed form to 1e-12 and both reduce to Euler–Bernoulli in the slender limit; no engine imports |
| `refsol.buckling` | closed-form elastic buckling ([page](buckling.md)): Euler columns with four end conditions, shear-deformable columns in the Engesser and Haringx forms (characteristic equations, modes, `mode_symmetry` for clamped-clamped), Cowper shear correction factors, simply supported rectangular plates under uniaxial or biaxial load (Bryan: N_x,cr, k, half-waves) | Modes rebuilt in mpmath with fourth-order differences of the original equations, boundary-matrix singularity, Chebyshev collocation eigen solve refined in 50 digits, classic values, Euler limit and the second-order Haringx-Engesser difference; no engine imports |
| `refsol.mindlin_plate` | exact plate bending fields ([page](mindlin_plate.md)): hard simply supported rectangles (Mindlin w_K + M_K/(kGt) by Lévy series), clamped and simply supported circular plates, Kirchhoff Navier series for uniform and point loads | Lévy against Navier double series, central differences of the Mindlin equations and supports, classic centre values; no engine imports |
| `refsol.laminated_plate` | laminate stiffness and exact laminated-plate fields ([page](laminated_plate.md)): A, B, D, A_s of isotropic and orthotropic stacks, simply supported cross-ply FSDT and CLT Navier solutions under pressure and temperature, free-plate thermal bending | A printed [0/90] stiffness example, central differences of the plate equations, the Mindlin single layer and Timoshenko's bimetal curvature; no engine imports |
| `refsol.anisotropic_elasticity` | closed-form 3D fields of orthotropic and anisotropic solids ([page](anisotropic_elasticity.md)): tension, pure bending, a Stroh exponential field, a cylindrically orthotropic tube |
| `refsol.moisture` | closed-form Fickian moisture in one and two layers ([page](moisture.md)): uptake series, steady flow, the bending of a layer exposed on one face |
| `refsol.bimetal` | Timoshenko (1925) bimetal thermostat: curvature from force/moment balance, the published closed forms (Timoshenko, Villarceau, uniaxial Stoney limit) and the exact plane-stress strip field with its end traction | Three closed forms agree on random data, Stoney limit, section force/moment zero, interface continuity, finite-difference strains |
| `refsol.thermal_convection` | NAFEMS T4 rectangle (hot edge, insulated edge, two convecting edges): separation-of-variables series and the published target 18.3 °C with its provenance, read in SI (K) through `nafems_t4()` and `nafems_t4_target()` | Eigenvalue equation, Laplace and Fourier by finite differences, Robin/insulated/hot-edge conditions, geometric convergence, linearity |
| `refsol.joule_slab` | steady 1D Joule heating with `sigma = sigma0 (1 + alpha (T - T0))` between fixed potentials and temperatures: closed form in erf/erfi (`voltage_driven`), the constant-conductivity limit, current-driven states on both sides of the metal-like fold (`current_driven`, `fold_current`), temperature range for bounded conductivity models | integrated conservation laws (`J = -sigma V'`, `k (T'(0) - T'(x)) = J (V_a - V(x))`), quadrature of the module's own derivatives, finite differences, O(alpha) approach to the constant-sigma closed form, symmetry and reflection, power balance, one-parameter symmetric equation |
| `refsol.bent_slab` | constant-radius bent slab poles by complex-order Bessel/Hankel matching (inner `J`, film `J`/`Y`, outgoing `H^(2)`), `n_eff` referred to the inner radius, public values in `exp(-i omega t)` (matched in `exp(+i omega t)`, converted once); needs the optional `mpmath` at call time | residual ≤ 1e-12, straight-slab limit at first order in 1/R (Richardson), super-exponentially vanishing loss at large radius, loss growing as the radius shrinks, TE better confined than TM, ImportError without mpmath |
| `refsol.thermal3d` | Steady 3D heat: sine-product manufactured field on a box (temperature, flux, source) and series conduction through a layered slab along z | Flux and source against finite differences, slab against the series-resistance formula, NumPy only |
| `refsol.benchmarks` | Hadley (2002) rib-waveguide n_eff table (±3e-6) and dielectric-corner cases (±1e-8), fully specified geometry; stored as published in a private module, read in SI through `rib_waveguides()`, `rib_neff(*, thickness)` and `dielectric_corners()` | — |

## Usage

Explicitly import `refsol.thermoelasticity` for the prescribed-temperature
mechanical-stage reference fields. Coordinates/displacement use m, T and Tref
absolute K, signed alpha 1/K, E/stress Pa and energy density J/m^3. The original
3D elastic law retains the plane-strain out-of-plane stress and energy; a free
uniform plane-strain field can have zero in-plane stress and nonzero energy.
This module is automatically included in sdists and wheels, with byte checks.
It does not solve heat or certify a sequential heat-to-mechanics workflow.

For steady heat, explicitly import `refsol.thermal`; `slab` returns temperature,
heat flux and heat source for metre coordinates, Kelvin and conductivity W/(m K).
For boundary-loaded elasticity, explicitly import `refsol.elasticity_traction`.
Its traction vectors use global Cartesian Pa; integrated mechanical load is N/m
of out-of-plane thickness. Both modules are automatically included as Python
code in sdists and wheels. The installed distribution checks verify their bytes
and public imports. They do not implement a coupled thermoelastic model.

For static 2D elasticity, explicitly import `refsol.elasticity`. Its coordinates
and displacement use metres, E and stress use Pa, body force uses N/m^3, and
strain is ordered `(epsilon_xx, epsilon_yy, gamma_xy)` with engineering shear.
For example, uniaxial extension with free lateral traction in plane stress:

```python
from refsol.elasticity import affine

field = affine([[0., 0.], [1., 1.]],
               displacement_gradient=[[1e-3, 0.], [0., -0.3e-3]], displacement=(0., 0.),
               youngs_modulus=70e9, poisson_ratio=0.3, plane="stress")
print(field.displacement)  # metres
print(field.stress)        # [70e6, 0, 0] Pa at each point (up to roundoff)
```

The reference module is included in both the sdist and wheel. It imports no FEM
engine. The separate [engine contract](../galerkin/elasticity2d.md)
describes boundary constraints, per-thickness loads and locking limitations.

```python
import numpy as np
from refsol import fiber, slab, lossy_slab, scattering, benchmarks

# exact HE11 effective index of a step-index fiber: core radius 4 um, indices (core, cladding), lengths in m
n_eff = fiber.fundamental_neff(radius=4e-6, refractive_index=(1.45, 1.44), vacuum_wavelength=1.55e-6)

# all guided TE modes of a 220 nm SOI slab: layers (substrate, film, cover), lengths in m
slab.modes(refractive_index=(1.444, 3.48, 1.444), thickness=0.22e-6, vacuum_wavelength=1.55e-6, pol="TE")

# complex TE0 of the same slab with an absorbing film n = 3.48 + 0.01i (exp(-i omega t): Im n_eff > 0)
lossy_slab.three_layer_modes(refractive_index=(1.444, 3.48 + 0.01j, 1.444), thickness=0.22e-6,
                             vacuum_wavelength=1.55e-6, pol="TE")[0]

# substrate-leaky TE0: 0.22 um film over a 0.25 um low-index gap on silicon, outgoing sheet;
# layers (cover, film, gap material, substrate), thickness the pair (film, gap)
lossy_slab.substrate_leaky_mode(refractive_index=(1.444, 3.48, 1.444, 3.48), thickness=(0.22e-6, 0.25e-6),
                                vacuum_wavelength=1.55e-6)

# scattered field of a PEC cylinder of radius 1 um at k0 = 3.14 rad/um, at points (Q, 2) in m
points = np.array([[2e-6, 0.0], [0.0, 3e-6]])
u_s = scattering.scattered(points, vacuum_angular_wavenumber=3.14e6, radius=1e-6, kind="pec_tm")

# published reference: quasi-TE n_eff of the Hadley rib waveguide, slab thickness 0.3 um
benchmarks.rib_neff(thickness=0.3e-6)   # 3.412492
```

`refsol.lossy_slab` solves the planar multilayer stack with complex permittivity.
Its public values follow `exp(-i omega t)` (galerkin step, L3 commit 11c): a
passive material has `Im eps >= 0` (index `n' + i n''`) and an attenuated mode
`Im n_eff > 0`. The transfer matrix computes in the `exp(+i omega t - i beta z)`
convention of the galerkin mode kernels, unchanged; each function converts its
complex inputs once with `refsol._conventions.to_kernel` and returns the
conjugate of the result (`to_public`), so the sheet rules below are stated in that
internal convention and read with the opposite sign of `Im` on the public side.
The functions take keyword-only SI registry names: `relative_permittivity` (one
per layer), `thickness` (one per interior layer, m), `vacuum_wavelength` (m),
`effective_index`, `target_effective_index`, `refractive_index` (the layers of
`three_layer_modes` and `substrate_leaky_mode`), `mode_count`, `mode_index`,
`subdivision_count`, `relative_tolerance` and `iteration_limit`; the lengths only
enter through `k0 d`, so any consistent scale gives the same index. `characteristic` is the analytic transfer-matrix function whose
zeros are the modes; `solve` refines a guess (scipy root on real and imaginary
parts, then complex Newton) and rejects a result whose normalized residual
exceeds `1e-12`; `continued_root` follows a root along a path of structures.
`three_layer_modes` starts every mode of an absorbing slab from the lossless
`slab` root on the decaying sheet (`Im Q <= 0`, exterior fields decay);
`substrate_leaky_mode` starts from the bound mode of the isolated slab and
shrinks the gap to a high-index substrate on the outgoing sheet (`Re Q >= 0`;
the leaky mode has `Im Q_sub > 0`, a transversally growing improper substrate
field, the pole a complex-coordinate PML solver converges to). `field` returns
`E_y` (TE) or `H_y` (TM). The self-checks compare the lossless limit with `slab`,
the small-loss limit with first-order perturbation theory (relative error of
`Im n_eff` 2.6e-8 at `n'' = 1e-3` falling 100-fold at `1e-4`), the fields with
the interface and layer equations and the leakage rate with the tunnelling law
`exp(-2 k0 gamma gap)`. `tests/galerkin/test_lossy_slab_modes.py` grades
galerkin's scalar and vector solvers against these roots in a closed strip
(absorbing film) and with the complex-coordinate PML (leaky slab): the complex
error falls at second order (orders 1.97-2.00 on the finest pair) to
3.9e-4 to 6.8e-4 at a 0.01 um step, where `Im n_eff` agrees to 3e-4 (TE) and
4e-3 (TM) relative.

`refsol.thermal_boundary` provides independent closed forms for a prescribed
inward heat flux and Robin boundaries. Coordinates are m, temperature K,
conductivity W/(m K), inward heat flux W/m^2 (positive enters the body) and
convection h W/(m^2 K).

Since the galerkin step (L2 commit 6) the heat references (`refsol.thermal`,
`thermal3d`, `thermal_boundary`, `thermal_convection`, `thermal_multilayer`,
`transient_heat`, `transient_heat_multilayer`, `transient_heat_robin`) take
keyword-only SI arguments under registry names (after a leading `points`), with
no dimensional defaults: `thermal_conductivity`, `prescribed_temperature` (a pair
for the two ends), `heat_source_density`, `inward_heat_flux`, `position` (the
layer boundaries, first face included), `time`, `initial_temperature` and
`temperature_difference`; their fields carry the same names. A text value
raises `TypeError`. The NAFEMS T4 data, published in °C, are kept as published
in a private module and converted to kelvin when read.

Since L2 commit 8 the mechanics references (`refsol.elasticity`,
`elasticity_traction`, `elasticity_multilayer`, `thermoelasticity`,
`thermoelastic_traction`, `bimetal`) do the same after their leading `points`
(and `normals` for a traction): `youngs_modulus`, `poisson_ratio`, `plane`,
`linear_expansion_coefficient`, `stress_free_temperature`, `temperature`,
`temperature_change`, `temperature_gradient`, `displacement`,
`displacement_gradient`, `strain`, `stress`, `stress_xx`, `stress_xy`,
`strain_xx`, `gauge_pressure` (the inner/outer pair), `position` (the layer
boundaries, first face or inner radius included), `thickness` (one per layer),
`length`. Former defaults are written out by the caller, and the fields carry
the registry names (`stress_zz`, `strain_zz`, `strain_energy_density`,
`body_force_density`, `displacement_gradient`, `strain_yy`, ...).

`refsol.transient_heat` provides `uniform_insulated`, `moving_affine`,
`sine_manufactured`, small dense `p1_matrices`, `smallest_dirichlet_mode` and
`backward_euler_amplitude`. Coordinates/time/temperature are m/s/K,
conductivity W/(m K), volumetric heat capacity J/(m³ K), source W/m³ and flux
W/m². The dense matrices and modes target small reference meshes; a
semidiscrete backward-Euler product is distinct from a continuum PDE solution.
These references do not certify physical temperature validity or a maximum
principle. The transient engine is documented in the galerkin
[transient heat contract](../galerkin/transient_heat.md).

`refsol.thermoelastic_traction` provides `uniform_combined`,
`polynomial_manufactured`, `parent_state` and `traction_from_stress` from the
original 3D constitutive law. Coordinates/displacement are m, temperature K,
stress/total traction Pa, body force N/m^3, force/reaction N/m and physical
energy J/m. It supplies prescribed-temperature mechanical references, not a heat
solve or source authentication.

`refsol.bent_slab` (optional, `python -m pip install mpmath`) solves the
constant-radius bent slab: a film `R <= r <= R + d` between cladding regions,
matched with Bessel and Hankel functions of complex order `nu = k0 R n_eff`
(`J` inside, `J`/`Y` in the film, outgoing `H^(2)` outside under
`exp(+i omega t)`), so `n_eff` is referred to the inner radius `R` as in the
galerkin bend solver. `mode` starts a secant iteration from the straight
`slab` root and accepts a pole only when its normalized `residual` is at most
`1e-12`; `mpmath` is imported when a function is called and a missing package
raises `ImportError` naming it, so `import refsol` and the rest of the package
work without it. It takes `refractive_index` (the regions `(cladding, film,
cladding)` by increasing radius), `thickness`, `bend_radius`, `vacuum_wavelength`,
`effective_index`, `target_effective_index`, `mode_index` and `relative_tolerance`,
and its public values follow `exp(-i omega t)` (L3 commit 11c): the matching above
runs in `exp(+i omega t)` and the result is conjugated once. The self-checks skip without `mpmath` and verify the residual,
`Im n_eff > 0`, the straight-slab limit at first order in `1/R` (the
Richardson-extrapolated R = 40/80 um values recover the straight root to
5.8e-6 against a 3.9e-3 shift), the super-exponential vanishing of the loss at
large radius and its growth as the radius shrinks. The poles coincide with the
independent oracle of `tests/galerkin/test_pml_modes.py`, which grades the
galerkin bend solver against the same equation.

`refsol.joule_slab` solves the coupled steady equations `(sigma(T) V')' = 0`,
`k T'' + sigma(T) V'^2 = 0` on a slab `0 <= x <= L` with fixed face potentials and
temperatures and the linear isotropic model `sigma = sigma0 (1 + alpha (T - T0))`,
the form a galerkin `ConductivityModel` callback evaluates. Units are SI (m, K,
V, S/m, W/(m K), A/m^2). The functions take keyword-only registry names: `length`,
the face pairs `prescribed_electric_potential` and `prescribed_temperature`,
`reference_conductivity` (sigma0), `conductivity_temperature_coefficient` (alpha),
`reference_temperature` (T0), `thermal_conductivity`, and for `current_driven`
`current_density` and `prescribed_electric_potential` (V(0), required); a `str`
raises `TypeError`. `alpha > 0` is a conductivity rising with temperature,
`alpha < 0` metal-like, `alpha = 0` the parabolic constant-conductivity closed
form. With `u = sigma/sigma0` the heat equation is `u'' = -c/u`,
`c = alpha J^2/(k sigma0)`, whose first integral gives `u` and `x` in closed
form through `erf` (`alpha > 0`) or `erfi` (`alpha < 0`) of the scaled slope; the
voltage drop fixes both face slopes independently of `J`, so `voltage_driven`
is explicit, evaluated with `erfcx`/`dawsn` so that nearly linear solutions do
not overflow. `current_driven` finds the drop carrying a prescribed `J`; for
`alpha < 0` the current-voltage curve folds at `fold_current` and both branches
are available. Each `JouleSlab` carries its inputs under the same names, evaluates
`temperature`, `temperature_gradient`, `heat_flux`, `electric_potential`,
`electric_field`, `electrical_conductivity` and `joule_power_density` at the x
coordinates `points`, and holds `current_density`, the private `_joule_power` (per
face area, `J (V_a - V_b) = k (T'(0) - T'(L))`; no registry name, rule R(2)) and
`temperature_range`, the interval a bounded model must cover. `tests/galerkin/test_joule_slab_reference.py` grades
`solve_temperature_joule_heat` on a 1 m x 0.25 m rectangle (Picard, relaxation
1): the RMS temperature error over the three-point triangle rule falls at second
order (orders 2.00-2.02) to 3.5e-4 and 4.1e-4 K (`alpha = 0.5` /K, 2 V,
symmetric and 300/304 K faces) and 2.1e-3 and 2.0e-3 K (`alpha = -0.004` /K,
5 V) at 32 cells, with the dissipated power within 1.9e-4 relative; the
`alpha = 0` run matches the constant-conductivity closed form.

All reference modules ship in the sdist and wheel. None of them implements a
coupled model, and independent acceptance tests derive their own expected values.

## Run the self-checks

```bash
# From the repository root
python -m pip install pytest -e packages/galerkin-refsol
python -m pytest -q tests/refsol
```

## Use from galerkin

```bash
# From the repository root
python -m pip install -e packages/galerkin-refsol
```

Suggested validation order for a vector mode solver: step-index fiber
(exact, so the convergence rate can be measured) → Hadley dielectric corners
(±1e-8, structured mesh is enough) → Hadley rib waveguide (±3e-6, needs an
unstructured mesh).

Every module carries tests that check the implementation against independent
physics (cutoff conditions, limiting cases, boundary conditions) rather than
against itself, so a passing suite means the references can be trusted as
graders for another solver.

## Conventions

- Time dependence `exp(-i omega t)`; incident plane waves travel toward +x.
- Lengths in metres under SI registry names (galerkin step); the waveguide and scattering references depend only on k0 times a length, so a problem written in another consistent scale gives the same indices and fields.
- Effective index `n_eff = beta / k0`.
- `refsol.lossy_slab` and `refsol.bent_slab` follow `exp(-i omega t)` like galerkin's public mode functions (galerkin step, L3 commit 11c): passive `Im eps >= 0`, attenuated or radiating `Im n_eff > 0`. Their formulas are written in `exp(+i omega t)` and convert once in `refsol._conventions`; a galerkin test that compares them with a mode kernel (exp(+i omega t)) conjugates once at the comparison.
- `refsol.fiber.vector_mode_field` follows `exp(-i omega t)` (galerkin step, L3 commit 11d): a forward mode varies as `exp(i (beta z - omega t))`, so `dEx/dx + dEy/dy + i beta E_z = 0`. The field is computed in galerkin's kernel frame `exp(+i omega t - i beta z)` and converted once in `refsol._conventions`; a test that compares it with a mode kernel conjugates once at the comparison. The fiber's other values are real.
- `refsol.material_cavity` and `refsol.wall_loss` follow `exp(-i omega t)` like galerkin's public cavity solvers (galerkin step, L3 commit 12): passive `Im eps >= 0` (likewise `mu_r`), decaying resonance `Im f < 0` and `Im k0^2 < 0`, `Q = Re f / (-2 Im f)`. Their formulas are written in `exp(+j omega t)` and convert once in `refsol._conventions`; the quality factors and the lossless roots are real.
- `refsol.electrostatics` follows `exp(-i omega t)` like galerkin's public electrostatics (galerkin step, L3 commit 10): passive `Im eps_r >= 0` gives `Im C >= 0`. Its closed forms are the same formula in either convention, so nothing is converted.

## References

- D. Gloge, "Weakly guiding fibers," Appl. Opt. 10, 2252 (1971).
- A. W. Snyder and J. D. Love, *Optical Waveguide Theory* (Chapman & Hall, 1983).
- K. Okamoto, *Fundamentals of Optical Waveguides*, 2nd ed. (Academic Press, 2006).
- G. R. Hadley, "High-accuracy finite-difference equations for dielectric waveguide
  analysis II: dielectric corners," J. Lightwave Technol. 20, 1210 (2002).
- D. Marcuse, *Theory of Dielectric Optical Waveguides* (Academic Press, 1974).
- J. Hu and C. R. Menyuk, "Understanding leaky modes: slab waveguide revisited,"
  Adv. Opt. Photon. 1, 58 (2009).
- W. C. Chew, *Waves and Fields in Inhomogeneous Media* (IEEE Press, 1995).
- D. Marcuse, "Curvature loss formula for optical fibers," J. Opt. Soc. Am. 66, 216 (1976).
- K. R. Hiremath, M. Hammer, R. Stoffer, L. Prkna and J. Čtyroký, "Analytic approach to
  dielectric optical bent slab waveguides," Opt. Quantum Electron. 37, 37 (2005).
- H. S. Carslaw and J. C. Jaeger, *Conduction of Heat in Solids*, 2nd ed. (Oxford, 1959).
- A. C. Fowler, I. Frigaard and S. D. Howison, "Temperature surges in current-limiting
  circuit devices," SIAM J. Appl. Math. 52, 998 (1992).
- Benchmark values are Hadley's published results, cross-checked against the same
  table in the femwell project's benchmark documentation (GPL-3.0). Only the
  numerical values are reproduced; see NOTICE.

## License

Apache License 2.0 - see [LICENSE](../../../packages/galerkin-refsol/LICENSE) and [NOTICE](../../../packages/galerkin-refsol/NOTICE).

Copyright 2026 Yongha Kim (FieldAlgo)

The benchmark values that `refsol.benchmarks` reads are numerical results published by
Hadley (2002), and the NAFEMS T4 target in `refsol.thermal_convection` is a published
benchmark number; see [NOTICE](../../../packages/galerkin-refsol/NOTICE) for their provenance.
