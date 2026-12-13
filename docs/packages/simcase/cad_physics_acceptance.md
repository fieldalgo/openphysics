# CAD transient heat and Joule heating acceptance (pre-registration)

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_physics_acceptance.md)

[CAD analysis meshes and steady heat acceptance](cad_analysis_acceptance.md) · [CAD part modelling and STEP acceptance](cad_part_acceptance.md) · [Transient Joule heating on a 3D component](joule_transient3d.md) · [Validation](../../validation/index.md)

## Status and scope

This page fixes the acceptance criteria and the case corpus for the first part of Studio CAD's sixth
stage (6a): transient conduction, and electric conduction with Joule heating, on CAD models through the
same materials, face selection and mesh as the stage 4 steady conduction. Linear structures (6b) and
parameter studies and export (6c) are out of scope.

The corpus was registered on 2026-12-13 against `main` at `a62456c7e` (stage 5d landed), before any
stage 6 code and before contract version 10 was drafted. Its names were then aligned with the version 10
draft (`claude/cad6a-contract` at `1a2d7f64`: materials, studies of kind `transient_heat`, `electric` and
`joule` with `time` `{end_s, steps, save_every}`, the electric condition `potential`, and the record
values `stored_j`, `conditions.<id>.a`, `interfaces.<tag>.a`, `power_w`, `outward_w`) in a commit of its own
that changed no value or tolerance. Expected values are not weakened later.

The corpus is [`tests/simcase/cad_physics_cases.json`](../../../tests/simcase/cad_physics_cases.json)
with 14 cases, all **registered** until a runner is wired. Its closed forms and error bounds
are [`tests/simcase/cad_physics_oracle.py`](../../../tests/simcase/cad_physics_oracle.py);
[`test_cad_physics_corpus.py`](../../../tests/simcase/test_cad_physics_corpus.py) recomputes every
registered value and bound from it and checks the oracle against forms derived apart from it (the method
of images, quadrature of its profiles, the exact slab with convecting faces, explicit stepping, the Joule
bar's equation).

## Independent values

- **Closed forms.** The Fourier series of a slab held at one face and insulated at the other; lumped
  capacity for a Biot number of 0.01 or less; the semi-infinite solid's erf profile and the heat it lets
  in; a prism's and a cylinder's resistance; the Joule bar's parabola; two conductors in series.
- **Error bounds** written as oracle functions of each case's parameters, fixed before any run:
  backward Euler's exact factor on each mode, P1's first-order eigenvalue shift lam (c h)^2 / 12 with
  c = 2 for an unstructured mesh, and a margin of 2; for lumped capacity also the model's own error,
  exp(Bi lam t / 3) - 1 relative (the slab's first eigenvalue is Bi - Bi^2 / 3 + ...). The time order is
  read from successive differences of an output at halving steps on one mesh, which cancel the mesh's
  own error.
- **Exact discrete identities** where P1 holds the solution exactly (a linear potential, uniform
  heating) or the quantity is a balance of the discrete scheme: 1e-9 relative.
- **An independent solver on the route's own mesh** (IV1): a numpy-only P1 assembly that imports
  nothing of the solvers it checks, written and checked against the closed forms before the route is
  wired.
- **Curved bodies**: the mesh's volume and area are held to the stage 4 chord bounds, and results that
  depend on them are compared with the closed form evaluated with the mesh's own volume and area.

## Materials

Every case uses k = 10 W/(m K), density 2000 kg/m3 and specific heat 500 J/(kg K) (rho c 1e6 J/(m3 K),
alpha 1e-5 m2/s), and sigma = 1e5 S/m (5e4 S/m for the second body of EJ5).

**Criteria.**

1. Transient conduction on a CAD model meets closed forms (Fourier series, lumped capacity, semi-infinite solid).
2. Time stepping converges at backward Euler's order and keeps the discrete heat balance at every step.
3. On curved bodies the error the inscribed mesh adds is bounded by the stage 4 chord bounds of its volume and area.
4. Electric conduction gives the resistance, current, potential and Joule power of closed forms.
5. Joule heating couples one way into conduction: the heat out equals I^2 R, the temperature converges.
6. Current is continuous across a bonded contact between bodies of different conductivity.
7. A change of shape invalidates a result and the rerun follows the new shape.
8. An independent solver on the route's own mesh gives the same discrete solution.

## Cases

| ID | Status | Title | Expected |
|---|---|---|---|
| TH1 | registered | A slab warmed from one face follows the Fourier series | The 20 x 10 x 5 mm plate (k 10 W/(m K), density 2000 kg/m3, specific heat 500 J/(kg K): rho c 1e6 J/(m3 K), alpha 1e-5 m2/s) from 300 K, its face z = 0 (start) held at 400 K from t = 0, every other face insulated: a slab of thickness L = 5 mm, T = T1 + (T0 - T1) sum (2 / mu_n) sin(mu_n z / L) exp(-mu_n^2 alpha t / L^2), mu_n = (2n + 1) pi / 2; L^2 / alpha = 2.5 s. Run at h = 1 mm with backward Euler steps of 0.05, 0.025, 0.0125 and 0.00625 s to 2.5 s. At t = 0.5, 1.25 and 2.5 s: every node of the insulated face (end, z = L) and the stored heat rho c int (T - T0) dV (slab_stored_heat, rho c A L (T1 - T0) (1 - sum 2 / mu_n^2 exp(...))) against the series; the step order from successive differences (the mesh's own error cancels), log2(|u(dt3) - u(dt2)| / |u(dt4) - u(dt3)|), at least 0.9 for each output (backward Euler is of order 1); at the finest step each output within slab_temperature_bound or slab_stored_heat_bound (backward Euler's exact factor on each mode plus P1's first-order eigenvalue shift lam (c h)^2 / 12, c = 2 for an unstructured mesh's elements across the slab, times a margin of 2); and at every step the stored heat equals the heat let in through the held face, summed over the steps, within 1e-9 relative (backward Euler's discrete balance). *Notes:* Open findings before implementation (2026-12-13, the independent reference): at 0.5 s the registered steps 0.05 to 0.00625 s give an order of 0.86 for the insulated face with an exact backward Euler, below 0.9; the modal P1 term of the bounds misses the space error of the start's step change about 24 times (h 1 mm, 0.5 s: 0.35 K against 0.014 K); and its finest level, 400 steps to 2.5 s, exceeds version 10's 199 steps per study. Kept as registered; TH1b and TH1c are added beside it. |
| TH2 | registered | A small body cooling by convection decays as one lumped capacity | The plate (V 1,000 mm3, A 700 mm2, the TH1 material) from 400 K, every face convecting with 10 W/(m2 K) to 300 K: Biot number 10 x 0.01 / 10 = 0.01 with its largest half-dimension 10 mm, so it cools as one capacity, T = 300 + 100 exp(-t / tau), tau = rho c V / (h A) = 142.857 s. Run at h = 2 mm with steps tau/50, tau/100, tau/200 and tau/400 to 2 tau. At t = tau/2, tau and 2 tau the body's volume-mean temperature: the step order from successive differences at least 0.9; at the finest step within lumped_temperature_bound (the lumped model's own error, Bi/3 on the decay rate, plus backward Euler's exact factor, times a margin of 2); the heat balance as TH1 (stored heat equals the convected heat summed over the steps, 1e-9 relative). *Notes:* Open finding before implementation (2026-12-13): its finer levels, 200, 400 and 800 steps to 2 tau, exceed contract version 10's 199 steps per study, so they cannot be requested; kept as registered. |
| TH3 | registered | A long bar warmed at one end is a semi-infinite solid at short times | The plate along x (20 mm; cross-section 10 x 5 mm, A = 50 mm2), the TH1 material, from 300 K, its face x = 0 (side/left) held at 400 K, every other face insulated. To t = 2 s heat reaches 2 sqrt(alpha t) = 8.9 mm, so the bar is a semi-infinite solid: the heat let in is 2 k (T1 - T0) A sqrt(t / (pi alpha)) (semi_infinite_heat). Run at h = 0.5 mm with steps 0.02, 0.01, 0.005 and 0.0025 s. At t = 0.5, 1 and 2 s the stored heat: the step order from successive differences at least 0.9; at the finest step within the slab bound of a 20 mm slab (slab_stored_heat_bound, c = 2, margin 2) plus the slab's own distance from the semi-infinite form (at most the far end's image, below 1e-9 J here); the heat balance as TH1. *Notes:* Open findings before implementation (2026-12-13): its finest level, 800 steps to 2 s, exceeds version 10's 199 steps per study, and its bound uses TH1's modal P1 term (see TH1). Kept as registered; TH3c is added beside it. |
| TH4 | registered | A cylinder cooling by convection keeps its mesh's volume and area in its time constant | The cylinder r 5 mm, 10 mm long (V 250 pi mm3, A 150 pi mm2), the TH1 material, from 400 K, every face convecting with 10 W/(m2 K) to 300 K: Bi 0.005 (half-dimension 5 mm), tau = rho c V / (h A) = 166.667 s. Run at h = 1 mm, curve tolerance 0.01 mm, step tau/200, to 2 tau. The mesh's volume V_h and convecting area A_h differ from the CAD values by the chord bounds of stage 4 (a curved body's own error); the discrete solution decays with rho c V_h / (h A_h). At t = tau and 2 tau the volume-mean temperature equals lumped_temperature evaluated with the mesh's V_h and A_h (from the run's record; volume_and_area mesh) within lumped_temperature_bound (margin 2), and V_h, A_h are within the chord bounds of the CAD V and A (1e-6 V + s A_curved, 1e-6 A + s chord factors, s the run's largest deviation_mm), which bound what the curved body adds to the error against the CAD values; the heat balance as TH1. *Notes:* Open finding before implementation (2026-12-13): its 400 steps to 2 tau exceed contract version 10's 199 steps per study, so it cannot be requested; kept as registered. |
| EJ1 | registered | A bar between two terminals has the resistance L / (sigma A) | The plate as a conductor along x (L 20 mm, A 50 mm2, sigma 1e5 S/m), 0.1 V on x = 0 (side/left) and 0 V on x = 20 mm (side/right), the other faces insulated: R = L / (sigma A) = 4e-3 ohm, I = 25 A into side/left and out of side/right, P = V^2 / R = 2.5 W. The potential is linear, which P1 holds exactly on any mesh, so the currents and the power within 1e-9 relative and every node's potential within 1e-9 V of V (1 - x / L). |
| EJ2 | registered | Steady Joule heating in the bar gives a quadratic temperature | EJ1's bar with both terminal faces also held at 300 K, the other faces insulated: q = sigma (V / L)^2 = 2.5e+06 W/m3 uniformly, T = 300 + q x (L - x) / (2 k), 312.5 K at the middle. Run at h = 2, 1 and 0.5 mm: at each level the Joule power 2.5 W (1e-9 relative, the potential being exact) and the heat out through the two terminal faces equal to it (1e-9 relative); the nodal maximum error of T against the parabola decreasing, of order at least 1.5 between 1 and 0.5 mm, and at most twice P1's interpolation error q h^2 / (8 k) at 0.5 mm. |
| EJ3 | registered | An insulated bar under current warms uniformly at q / (rho c) | EJ1's bar with every face thermally insulated, from 300 K, the current on: the Joule density q = 2.5e6 W/m3 is uniform and no heat leaves, so T = 300 + q t / (rho c) = 300 + 2.5 t everywhere, which backward Euler with consistent capacity reproduces exactly at every step. At t = 1, 2 and 4 s every node within 1e-9 relative; the stored heat at 4 s equals P t = 10 J and the balance holds (1e-9 relative). |
| EJ4 | registered | A cylinder conductor carries the current of its mesh's cross-section | The cylinder (r 5 mm, 10 mm long, sigma 1e5 S/m) between 0.01 V on z = 0 and 0 V on z = 10 mm: R = L / (sigma pi r^2) = 1.273e-3 ohm, I = 7.854 A. The field is uniform, E = V / L, which P1 holds exactly, so the current is sigma E V_h / L with V_h the mesh's volume: that within 1e-9 relative, and against the CAD value within the relative volume bound of stage 4 (1e-6 + s A_curved / V, s the run's largest deviation_mm): a curved body's inscribed mesh carries the current of its own cross-section. Run at h = 1 mm, curve tolerance 0.01 mm. |
| EJ5 | registered | Current crosses a bonded contact between two conductors in series | The two stacked plates (each 20 x 10 x 5 mm, bonded over 200 mm2), body3 sigma 1e5 S/m and body7 5e4 S/m, 0.01 V on body3's z = 0 face and 0 V on body7's z = 10 mm face: R = L1 / (sigma1 A) + L2 / (sigma2 A) = 7.5e-4 ohm, I = 13.333 A, the contact at 6.667e-3 V. The potential is linear in each body and continuous across the shared contact nodes, which P1 holds exactly: the terminal current, the current across the contact from body3 to body7 (equal to it: continuity) and the power V I within 1e-9 relative; every contact node within 1e-11 V of the contact potential. |
| EJ6 | registered | Changing the shape invalidates the result and the rerun follows the new shape | EJ1's bar, run, then its extrusion made 10 mm deep (cross-section 100 mm2) and run again: the first record is history for the changed document (contract version 10 section 10), the mesh key differs, and the rerun's current is 50 A, twice the first (1e-9 relative), as R halves. |
| IV1 | registered | An independent P1 assembly on the route's own mesh gives the same discrete solution | The runs of TH1 (to 0.5 s, step 0.05 s), EJ2 and EJ3 (to 2 s) at h = 2 mm, each solved again by an independent P1 assembly on the very mesh the route used (cad_physics_reference.py: numpy only, stiffness, consistent capacity, convection facets, Dirichlet rows, the electric problem and its Joule density, backward Euler; it imports nothing of the solvers it checks): the route's nodal temperatures within 1e-9 of the run's temperature span, potentials within 1e-12 V and terminal currents within 1e-9 relative. The same discrete problem solved twice: this checks that the CAD route hands the solver the model's materials, faces and conditions, independently of the accuracy cases above. The reference is written and checked against the closed forms before the route is wired. |
| TH1b | registered | The slab's time order at backward Euler's order within the study step limit | TH1's slab, three studies ending at 0.5, 1.25 and 2.5 s, each run with 20, 40, 80 and 160 steps (within version 10's 199) at h = 1 mm: the insulated face's nodes and the stored heat at the end, the order from successive differences of the last three at least 0.9, and the balance at every step (1e-9 relative). Added beside TH1 (whose steps 0.05 to 0.00625 s give 0.86 at 0.5 s with an exact backward Euler); the independent reference on a structured mesh gives 0.931, 0.987 and 0.996 here (T at the face) and 1.002, 0.988, 0.996 (stored heat). Whether it replaces TH1 is the user's decision. |
| TH1c | registered | The slab's error falls at P1's order and within the reference's bound | TH1's slab to t = 0.5 s with 100 steps (0.005 s) at h = 1, 0.5 and 0.25 mm: the order from successive differences over h at that step (the shared time error cancels) at least 1.5 for the insulated face and the stored heat (the reference gives 1.96 and 2.01), and at h = 0.25 mm each output's error against the series within 2 |time part| + 4 |space part| of the independent reference's error on a structured mesh at the same h and step (time part: 100 steps against 1000; space part: 1000 steps against the series): 0.186 K and 0.152 J. The margins were set before any route run: 2 on the time part, which hardly depends on the mesh, 4 on the space part for P1's element constants on an unstructured mesh. Added beside TH1, whose modal P1 estimate misses the start's step change by about 24 times; whether it replaces TH1 is the user's decision. |
| TH3c | registered | The semi-infinite solid's heat converges at P1's order within the reference's bound | TH3's bar to t = 0.5 s with 100 steps at h = 1, 0.5 and 0.25 mm: the stored heat's order from successive differences over h at least 1.5 (the reference gives 2.0), and at h = 0.25 mm within 2 |time part| + 4 |space part| of the reference (as TH1c): 0.0346 J of 12.616 J. Added beside TH3 (whose 800 steps exceed version 10's 199 per study); whether it replaces TH3 is the user's decision. |
