# Linear viscoelasticity on linear tetrahedra (private)

[한국어](../../locales/ko/pages/packages/galerkin/viscoelastic.md)

`galerkin._viscoelastic3d` computes quasistatic histories of a small-strain, isotropic, linear
viscoelastic solid on a `Mesh3D` of linear tetrahedra. The solid relaxes through Prony series in shear
and in bulk, and temperature shifts its time scale (time–temperature superposition). The module is
**private**: no public solver or `simcase` key calls it yet, and it may change without notice.

> **Bent parts are far too stiff here unless the cells are small in both directions.** This solver uses linear tetrahedra only. A clamped bar ten times as
> long as thick deflects about `1/(1 + 2.4 h^1.7 + 1.15 l^2)` of beam theory, with `h` the cell size through the thickness and `l` along the bar, both over
> the thickness (fitted to 32 meshes, within 0.03). Measured:
>
> | cells through the thickness | cells t/8 long | t/4 | t/2 | t | 5 t |
> |---|---|---|---|---|---|
> | 1 | 0.29 | 0.29 | 0.27 | 0.22 | 0.04 |
> | 2 | 0.59 | 0.57 | 0.50 | 0.35 | 0.04 |
> | 4 | 0.82 | 0.79 | 0.67 | 0.43 | 0.04 |
> | 8 | 0.92 | 0.88 | 0.74 | 0.45 | 0.04 |
>
> Use at least 8 cells through the thickness, no longer than a quarter of it (about 12 % remains), and compare two meshes. The curvature of the bonded bilayer below is off by
> up to 45 %, 18 % and 7 % with 2, 4 and 8 cells through each layer (W1).
> `ViscoelasticLayerWarning` names the part, its cells and the deflection to expect below 0.86; it does not change the result. It judges every connected
> body that bends and is at least twice as long as thick (shorter ones deflect mostly in shear), measured along the normals of its own
> faces, so a turned part counts too. In a bonded stack the whole is judged, and by itself only the layer that holds at least 80 % of the sum of E t³, so a
> film of one cell on a well-meshed substrate is rightly silent. A part that is not one straight bar or plate, a ring or
> a bracket, is reported without numbers when it bends across its smallest extent, and not judged when it bends in its own
> plane. Not judged either: a stiff layer between softer ones that holds less than that share. Uniform stretching and shear
> are not affected.

## Constitutive law

Small strain, isotropic and thermorheologically simple, in SI units:

- mechanical strain e = ε − α (T − T_sf) I, with a constant expansion coefficient α;
- deviatoric stress s(t) = 2 ∫ G(ξ(t) − ξ(t′)) d(dev e)/dt′ dt′;
- mean stress p(t) = ∫ K(ξ(t) − ξ(t′)) d(tr e)/dt′ dt′, and σ = s + p I;
- shear relaxation G(ξ) = G∞ + Σᵢ Gᵢ exp(−ξ/τᵢ);
- bulk relaxation K(ξ) = K∞ + Σⱼ Kⱼ exp(−ξ/κⱼ). Either series may be empty, which makes that part elastic;
- reduced time ξ(t) = ∫₀ᵗ dt′ / a_T(T(t′)).

| Input | Field | Unit | Range |
|---|---|---|---|
| G∞, K∞ | `shear_modulus`, `bulk_modulus` | Pa | > 0 |
| (Gᵢ, τᵢ), (Kⱼ, κⱼ) | `shear_terms`, `bulk_terms` | (Pa, s) | each > 0 |
| α | `linear_expansion_coefficient` | 1/K | real |
| T_sf | `stress_free_temperature` | K | > 0 |
| shift | `WLFShift(c1, c2, reference_temperature)`, `ArrheniusShift(activation_energy, reference_temperature)` or `None` | — | — |

- WLF: log₁₀ a_T = −c₁ (T − T_r)/(c₂ + T − T_r). A temperature history with c₂ + T − T_r ≤ 0 is refused.
- Arrhenius: ln a_T = (Q/R)(1/T − 1/T_r), with R = 8.314462618 J/(mol K).
- Without a shift, a_T = 1.

## Time integration

Each Prony term keeps one hereditary strain per element: a deviatoric 6-vector for a shear term and a
scalar for a bulk term. The mechanical strain is taken as linear in reduced time over the step:

    h ← exp(−Δξ/τ) h + γ Δe,   γ = τ (1 − exp(−Δξ/τ)) / Δξ

- **Exact and stable.** The update is exact for strain that is piecewise linear in reduced time, and
  second order otherwise. Both factors lie in (0, 1] for every Δξ > 0, so it is unconditionally stable.
- **The first instant.** At time[0] the state is the instantaneous (glassy) elastic response, with each
  hereditary strain equal to the strain there.
- **Reduced-time step.** Δξ = Δt (b₁ − b₀)/ln(b₁/b₀), where b = 1/a_T at the two instants, or Δt·b when the
  two are equal. This is exact when ln a_T is linear in time. A trapezoid is not used because a_T can
  change by decades within a few kelvin.
- **Temperature.** Each element takes the mean of its four nodal temperatures.
- **One solve per step.** The law is linear in the displacement, so each step is one sparse direct solve with
  the step tangent: 2(G∞ + Σ Gᵢγᵢ) on the deviatoric part and (K∞ + Σ Kⱼγⱼ) on the volumetric part.
  - The factorisation is reused while every element's Δξ is unchanged.
  - The free-residual norms before and after the solve are returned in `residual_history`.

## Inputs and outputs

`solve_viscoelastic_history_3d(mesh, *, time, temperature, material, prescribed_displacement,
element_material=None, tied=None, body_force_density=None, traction=None, load_factor=None)`

- `material` is one `ViscoelasticMaterial`, or a sequence of them with `element_material`, one index per
  element. Several materials let an elastic layer (no Prony terms) sit beside a viscoelastic one.
- The constraints and loads are those of [3D creep](creep.md#3d-creep-on-linear-tetrahedra-galerkin_creep3d-private):
  - prescribed displacement components with a value per instant;
  - `tied` groups that share one unknown for one Cartesian component;
  - body force and traction scaled by `load_factor`;
  - nodal temperature per instant.
- The result `ViscoelasticHistory` holds, per instant:
  - displacement;
  - element strain and stress (Mandel);
  - element reduced time;
  - reactions on the constrained components;
  - the residual pairs.

Both 3D history solvers take their strain operator and constraint numbering from the private module
`galerkin._history3d`. Moving them there left every 3D creep result bit-identical; this was checked by
hashing every history field of the creep test cases before and after the move.

## Validation

The criteria were registered before the code. `tests/galerkin/test_viscoelastic3d.py` checks them on
homogeneous fields, which P1 represents exactly, so each case tests the material and its time
integration.

- Materials:
  - SLS: G∞ = 1 GPa, one shear term (3 GPa, 1 s), elastic K = 8 GPa;
  - M3: two shear terms, one bulk term.
- The uniaxial closed forms follow from sÊ(s) = 9 sK̂ sĜ / (3 sK̂ + sĜ). For the SLS they give
  τ_E = τ₁(3K+G₀)/(3K+G∞) = 1.12 s for relaxation and τ_c = τ₁G₀/G∞ = 4 s for creep.

| Criterion | Check | Measured | Registered |
|---|---|---|---|
| V1 | M3 shear relaxation after a step | 4.1e-16 of G₀γ₀ | ≤ 1e-12 |
| V2 | M3 bulk relaxation | 2.3e-16 | ≤ 1e-12 |
| V3 | M3 shear ramp, then hold | 1.2e-15 | ≤ 1e-12 |
| V4 | SLS uniaxial relaxation, Δt = τ_E/50; order to τ_E/100 | 1.1e-6 of E₀ε₀; order 2.000 | ≤ 1e-3; ≥ 1.8 |
| V5 | SLS uniaxial creep, Δt = τ_c/50 | 9.5e-5 of J₀σ₀ | ≤ 1e-3 |
| V6 | SLS constant strain rate | 5.0e-7 | ≤ 1e-3 |
| V7 | storage and loss moduli at ωτ_E = 0.1, 1 and 10, 128 steps per period | largest 5.4e-4 of \|E*\| (storage, ωτ_E = 0.1) | ≤ 1e-3 each |
| V8 | creep step halving τ_c/10 → τ_c/80 | orders 1.996, 1.999, 2.000 | last ≥ 1.8 |
| V9a | M3 shear relaxation at 410 K and 390 K, WLF and Arrhenius, against G(t/a_T) | 7.0e-16 | ≤ 1e-12 |
| V9b | SLS creep at 410 K on the grid a_T·s against 400 K on s | 3.1e-15 | ≤ 1e-12 |
| V9c | restrained bar under a 410 → 390 K WLF ramp, against a quadrature of the hereditary integral | 6.2e-5 at 400 steps; orders 1.999, 2.000 | ≤ 1e-3; ≥ 1.8 |
| V10 | 1e6 τ steps | creep within 5.4e-7 of J∞σ₀; relaxation within 1.5e-17 of G∞γ₀; **not strictly monotone** | ≤ 1e-5, ≤ 1e-12, monotone |
| V11 | no Prony terms, against `solve_creep_history_3d` with law None on a nonhomogeneous field | 2.6e-15 displacement, 4.4e-15 stress | ≤ 1e-12 |

- **V10 is registered, not met.** The creep strain reaches the long-term value, but in its last steps it moves
  by about 1e-18 either way. That is rounding: 4.6e-16 relative. The criterion asked for monotone. The test
  asserts the long-term parts and only measures monotonicity.
- **Kernels.** The criteria at 1e-12 gave the same verdicts with OpenBLAS kernels Haswell and SkylakeX.
- **No independent tool.** No permissively licensed FE package known to us implements Prony
  viscoelasticity, and an implementation of this same recursion in another FE code would not be
  independent of it. The references are closed forms and a quadrature.

## Bilayer warpage (validation)

`tests/galerkin/test_viscoelastic3d_warpage.py` places a mold compound on an elastic substrate:
- a quarter plate of 5 mm with 0.5 mm of silicon under 0.5 mm of mold compound;
- the mold has two shear terms and an Arrhenius shift;
- the temperature history is uniform.

The curvature is the least-squares paraboloid of the bottom face within half the plate. The criteria were
registered before the results.
- **Elastic reference.** Classical laminate theory. In the interior of a free layered plate under uniform
  temperature, this field is an exact 3D solution.
- **Viscoelastic reference.** The correspondence principle in reduced time. The test inverts the transform
  by partial fractions. A separate study checked them against two numerical Laplace inversions (Talbot and
  de Hoog, mpmath), which agree to 1.3e-14.
- **Why an envelope.** Linear tetrahedra are stiff in bending, so the transient cases are judged against
  the envelope of the elastic errors on the same mesh, plus 5e-3.

| Criterion | Check | Measured | Registered |
|---|---|---|---|
| W1 | elastic plate (glassy and relaxed mold) against the laminate on meshes 10×10×4, 20×20×8, 40×40×16 | errors 0.284, 0.089, 0.022 (glassy) and 0.452, 0.180, 0.066 (relaxed); Richardson 0.0119 and 0.0169 | monotone; finest ≤ 5e-2; Richardson ≤ 1e-2: **not met** |
| W2 | relaxation after a cooling step to 398 K, 20×20×8 | 0.207 against the envelope 0.185; shape 0.032 | ≤ envelope; shape ≤ 1e-2: **not met** |
| W2t | reduced-time step halving, 10×10×4 | order 1.997 | ≥ 1.8 |
| W3 | thermal cycle 448 → 298 → 398 → 298 K, 20×20×8 | 0.091 of max\|κ\| | ≤ 0.185 |
| W3t | thermal-cycle step halving, 10×10×4 | order 1.896 | ≥ 1.8 |

- **W1 and W2 are registered, not met.** Their numbers are measured and reported, not asserted.
- **W1.** The P1 error falls with the mesh, but on these meshes it is still pre-asymptotic, with observed
  orders 1.55 and 1.25.
- **W2.** The excess over the envelope falls with the mesh, at the same reduced time, and the time
  integration has converged. So the excess is spatial. Locked bending distorts the stiffness ratio that
  sets the plate's relaxation time scale, and the transient leaves the envelope of its two elastic end
  states.
- **Test rows.** By default the test runs the 10×10×4 forms. The 20×20×8 rows of W2 and W3 run with
  `OPENPHYSICS_VISCOELASTIC_FULL=1`. The finest mesh needs about 6.5 GB and runs outside the suite.

## Limits

- Small strain and linear viscoelasticity only.
- A constant expansion coefficient: no glass transition in α, and no cure shrinkage.
- Linear tetrahedra only, so bending of thin parts locks, as in 3D creep: at least 8 cells through a part, no longer than a quarter of its thickness (top of the page).
- No public API and no physmat registry names.
