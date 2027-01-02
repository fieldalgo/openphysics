# Registered criteria not met or not decidable

**English** | [한국어](../locales/ko/pages/validation/registered-not-met.md)

[Documentation home](../README.md) · [Validation and benchmarks](index.md)

Validation pages register their criteria before the results. A criterion measured outside
its gate is recorded as **registered, not met**; one the run could not settle is recorded
as **not decidable**. Both stay on the source page with their numbers and are reported, not
asserted. This page lists every such item of the documentation in one place, so that a reader
can see how far each result goes before relying on it. It adds no result, and the source page
stays canonical: follow its link before quoting a number.

Each entry gives:

- **Item**: the section of the source page and the item's text, copied from the page (a paragraph
  or list item as written; a table row as `Header: cell; ...`), so its numbers are the page's own.
- **Cause** and **Next action**: a quotation from the same section of the source page, or "not
  documented" when the section gives none. Nothing is inferred.
- **Impact**: what the item leaves not established, as `<page>: not established: "<part of the
  item>"`. Do not rely on that part of the page's results beyond what the page itself states.

Marked passages that describe the convention instead of recording a result are listed at the end
with the reason. `tools/check_registered_not_met.py --check` runs in the required validation
workflow and fails when this page and the documentation disagree in either direction; see
[Documentation map](../development/documentation.md#registered-criteria-not-met).

<!-- register:begin -->

## docs

### [development.md](../development.md)

- **Item** ([Full suite on newer Pythons (manual)](../development.md#full-suite-on-newer-pythons-manual)): Run: 50966776324; Commit: `6d1eb8ba3`; 3.12.14: 28,575 passed, 0 failed, 814 skipped; 3.13.18: 28,571 passed, 4 failed, 814 skipped; 3.14.6: 28,571 passed, 4 failed, 814 skipped; Verdict: **registered, not met** on 3.13 and 3.14
  - **Cause:** "which meshio 5.3.5 cannot read from CPython 3.13.13 and 3.14.4 (gh-145264)"
  - **Next action:** "Those readings became stored values made on CPython 3.12"
  - **Impact:** Development and validation: not established: "3.13.18: 28,571 passed, 4 failed, 814 skipped"

## galerkin

### [acoustic_ports.md](../packages/galerkin/acoustic_ports.md)

- **Item** ([Validation](../packages/galerkin/acoustic_ports.md#validation)): Check: P1 its phase: second round pair; Threshold: the same; Measured: 4.8e-2, **3.1e-2, 1.7e-2, not met**
  - **Cause:** "from the straight rim and from meshes with three cells across"
  - **Next action:** not documented
  - **Impact:** Duct ports for 3D sound: not established: "P1 its phase: second round pair"
- **Item** ([Validation](../packages/galerkin/acoustic_ports.md#validation)): Check: P1m phase with the mesh's own cut-on, at 1.02, 1.05; at 1.2; Threshold: 1e-3 rad; Measured: 2.9e-4; **1.6e-3, not met**
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Duct ports for 3D sound: not established: "P1m phase with the mesh's own cut-on, at 1.02, 1.05; at 1.2"
- **Item** ([Validation](../packages/galerkin/acoustic_ports.md#validation)): Check: P1c order of the returning wave and of the phase, quadratic; linear; Threshold: 3; 1.8; Measured: 3.6, 3.8 (**2.2 on the coarsest pair, not met**); **1.1**, 1.9 (**not met**)
  - **Cause:** "from the straight rim and from meshes with three cells across"
  - **Next action:** not documented
  - **Impact:** Duct ports for 3D sound: not established: "P1c order of the returning wave and of the phase, quadratic; linear"
- **Item** ([Validation](../packages/galerkin/acoustic_ports.md#validation)): Check: P1n a mode at 0.98 of its cut-on dies out as it should: three modes; second round pair; Threshold: 5e-3; Measured: 3.7e-3; **4.5e-2, not met**
  - **Cause:** "from the straight rim and from meshes with three cells across"
  - **Next action:** not documented
  - **Impact:** Duct ports for 3D sound: not established: "second round pair"
- **Item** ([Validation](../packages/galerkin/acoustic_ports.md#validation)): Check: P3 the same above it, 4500 to 7300 Hz; Threshold: 1e-2; Measured: **4.5e-2, 5.9e-2, 0.36, not met**
  - **Cause:** "on the cells fixed beforehand (2 to 12 mm)"
  - **Next action:** "Finer cells bring them down"
  - **Impact:** Duct ports for 3D sound: not established: "P3 the same above it, 4500 to 7300 Hz"
- **Item** ([Validation](../packages/galerkin/acoustic_ports.md#validation)): Check: P3h held-out chamber, 900, 1500, 2300 Hz; 3700 Hz; Threshold: 1e-2; Measured: 3.3e-3; **3.3e-2, not met**
  - **Cause:** "on the cells fixed beforehand (2 to 12 mm)"
  - **Next action:** "Finer cells bring them down"
  - **Impact:** Duct ports for 3D sound: not established: "P3h held-out chamber, 900, 1500, 2300 Hz; 3700 Hz"
- **Item** ([Validation](../packages/galerkin/acoustic_ports.md#validation)): - **Registered, not met: the cases above the pipes' cut-on**, on the cells fixed beforehand (2 to 12 mm). Finer cells bring them down: 5.9 to 1.6 % with 8 mm in the square chamber, 28 to 8 to 3 % with 12, 8 and 6 mm in the round one. With 12 mm the solver warns in all three chambers. The code reviewer's own mode matching agrees with the reference in the held-out chamber.
  - **Cause:** "on the cells fixed beforehand (2 to 12 mm)"
  - **Next action:** "Finer cells bring them down"
  - **Impact:** Duct ports for 3D sound: not established: "the cases above the pipes' cut-on"
- **Item** ([Validation](../packages/galerkin/acoustic_ports.md#validation)): - Registered, not met: the second round pair and P1c, from the straight rim and from meshes with three cells across.
  - **Cause:** "from the straight rim and from meshes with three cells across"
  - **Next action:** not documented
  - **Impact:** Duct ports for 3D sound: not established: "the second round pair and P1c"

### [acoustic_sample3d.md](../packages/galerkin/acoustic_sample3d.md)

- **Item** ([Validation](../packages/galerkin/acoustic_sample3d.md#validation)): Check: B4 power through the far side, scattered field: 20 mm elements; Threshold: 1e-3; Measured: **1.5e-3, not met**
  - **Cause:** "The error is that of the flux as the test takes it, from the gradient in the last elements, and falls with the square of their size."
  - **Next action:** not documented
  - **Impact:** A finite absorber sample on a 3D mesh: not established: "B4 power through the far side, scattered field: 20 mm elements"
- **Item** ([Validation](../packages/galerkin/acoustic_sample3d.md#validation)): Check: B5 the same, 25 to 12.5 mm; Threshold: 1.8; Measured: **1.48, not met**
  - **Cause:** "The corner at the rim, where hard floor meets absorber, limits the order."
  - **Next action:** not documented
  - **Impact:** A finite absorber sample on a 3D mesh: not established: "B5 the same, 25 to 12.5 mm"
- **Item** ([Validation](../packages/galerkin/acoustic_sample3d.md#validation)): - **Registered, not met: the order B5 on the finest pair, 1.48 against 1.8.** The corner at the rim, where hard floor meets absorber, limits the order. The error there is 4·10⁻⁴.
  - **Cause:** "The corner at the rim, where hard floor meets absorber, limits the order."
  - **Next action:** not documented
  - **Impact:** A finite absorber sample on a 3D mesh: not established: "the order B5 on the finest pair, 1.48 against 1.8."
- **Item** ([Validation](../packages/galerkin/acoustic_sample3d.md#validation)): - Registered, not met: B4 through the far side with 20 mm elements, 1.5·10⁻³ against 10⁻³. The error is that of the flux as the test takes it, from the gradient in the last elements, and falls with the square of their size.
  - **Cause:** "The error is that of the flux as the test takes it, from the gradient in the last elements, and falls with the square of their size."
  - **Next action:** not documented
  - **Impact:** A finite absorber sample on a 3D mesh: not established: "B4 through the far side with 20 mm elements, 1.5·10⁻³ against 10⁻³."
- **Item** ([Validation](../packages/galerkin/acoustic_sample3d.md#validation)): - Registered, not met: for foam beside wool the absorption from opposite sides was to differ by more than 5 %; it differs by 0.9 %. The two pockets of B11 replaced that sample; there the two sides differ by a factor of 2.
  - **Cause:** not documented
  - **Next action:** "The two pockets of B11 replaced that sample; there the two sides differ by a factor of 2."
  - **Impact:** A finite absorber sample on a 3D mesh: not established: "for foam beside wool the absorption from opposite sides was to differ by more than 5 %; it differs by 0.9 %."

### [acoustics3d.md](../packages/galerkin/acoustics3d.md)

- **Item** ([Discretization](../packages/galerkin/acoustics3d.md#discretization)): The largest measured differences, relative to the largest pressure, are 8.2e-11 in the tests, except the narrow ducts of R3-C5 on their finest meshes at 1 kHz: 1.0e-9 with the rigid end and 2.3e-10 with the anechoic one in P2, 3.8e-10 with the rigid end in P1. The criterion registered for the change, 1e-10, is **registered, not met** there. Those meshes sit on the rounding floor of the previous solve (below): against an iteratively refined solution the previous one is off by 1.0e-9, 2.1e-10 and 3.8e-10, the new one by 3.1e-11, 1.4e-11 and 5.5e-12.
  - **Cause:** "Those meshes sit on the rounding floor of the previous solve"
  - **Next action:** not documented
  - **Impact:** Time-harmonic 3D acoustics: not established: "1.0e-9 with the rigid end and 2.3e-10 with the anechoic one in P2, 3.8e-10 with the rigid end in P1"
- **Item** ([Validation](../packages/galerkin/acoustics3d.md#validation)): Criterion: (b) tube 1 × 0.1 × 0.1 m, f = 343 Hz, Z = ρc, 2ρc, ρc(0.5 + 0.5i); Reference: p = A e^{ikx} + B e^{−ikx}; Threshold: nodal L2 order P1 2 ± 0.2 (N 80 → 160), P2 ≥ 2.7 (N 40 → 80); Result: **not met**: P1 1.12, 1.41, 1.18; P2 2.50, 2.57, 2.47
  - **Cause:** "That variation decays only as h, so it caps the observed order of (b) and the P2 ratios of (d)."
  - **Next action:** not documented
  - **Impact:** Time-harmonic 3D acoustics: not established: "(b) tube 1 × 0.1 × 0.1 m, f = 343 Hz, Z = ρc, 2ρc, ρc(0.5 + 0.5i); Reference: p = A e^{ikx} + B e^{−ikx}; Threshold: nodal L2 order P1 2 ± 0.2 (N 80 → 160), P2 ≥ 2.7 (N 40 → 80)"
- **Item** ([Validation](../packages/galerkin/acoustics3d.md#validation)): Criterion: (d) pollution, tube Z = ρc, kh fixed (P1 2π/16, P2 element 2π/8), k = 2π·1, 2, 4; Reference: —; Threshold: error grows with k, each ratio > 1.5 (2 ± 0.4 reported); Result: P1 met: ratios 1.89, 1.76; **P2 not met**: 1.35, 1.62
  - **Cause:** "That variation decays only as h, so it caps the observed order of (b) and the P2 ratios of (d)."
  - **Next action:** not documented
  - **Impact:** Time-harmonic 3D acoustics: not established: "(d) pollution, tube Z = ρc, kh fixed (P1 2π/16, P2 element 2π/8), k = 2π·1, 2, 4; Reference: —; Threshold: error grows with k, each ratio > 1.5 (2 ± 0.4 reported)"
- **Item** ([Second registration R2: the tube criteria on refined cross-sections](../packages/galerkin/acoustics3d.md#second-registration-r2-the-tube-criteria-on-refined-cross-sections)): Criterion: R2-d same, P2; Threshold: each ratio > 1.5; Result: **not met**: 1.07, 1.56. The first ratio, on the one-cell cross-section N = 8, was flagged at risk before running
  - **Cause:** "The first ratio, on the one-cell cross-section N = 8, was flagged at risk before running"
  - **Next action:** not documented
  - **Impact:** Time-harmonic 3D acoustics: not established: "Criterion: R2-d same, P2; Threshold: each ratio > 1.5"
- **Item** ([Beside a resonance](../packages/galerkin/acoustics3d.md#beside-a-resonance)): Check: Metres and millimetres; Criterion: same decision; Measured: **registered, not met**: 3 of 3168 pairs differ (4 and 2 in two earlier runs)
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Time-harmonic 3D acoustics: not established: "same decision"
- **Item** ([Iterative solver (GMRES)](../packages/galerkin/acoustics3d.md#iterative-solver-gmres)): Check: A2 mesh dependence, room R at 3 wavelengths across x; Gate: iterations per halving of h ≤ 1.5; Measured: P1 (8, 16, 32 elements per wavelength): 137, 151, 192 — 1.10, 1.27, met. P2 (4, 8, 16), single V-cycle (2026-12-19): 194, 261, 424 — 1.35, then **1.62: registered, not met**; P2 two-level cycle (2026-12-20): 115, 142, 154 — 1.23, 1.08, **met**
  - **Cause:** "smoothed aggregation built directly on the P2 node graph (edge midpoints as nodes) coarsened poorly"
  - **Next action:** "With the two-level cycle the room R at 16 elements per wavelength (346,969 nodes) takes 154 iterations and 52 s"
  - **Impact:** Time-harmonic 3D acoustics: not established: "P2 (4, 8, 16), single V-cycle (2026-12-19): 194, 261, 424 — 1.35, then **1.62: registered, not met**"
- **Item** ([Criteria and results](../packages/galerkin/acoustics3d.md#criteria-and-results)): C5; Criterion: 3D duct (10 × 0.4 × 0.4 mm, one cell across, circle r = 0.2 mm) against the exact 1D solution with the same fluid, 1 and 10 kHz, rigid and anechoic end; Bound: P2 order ≥ 2.8 and error(n = 32) ≤ 1e-4; P1 order ≥ 1.8; Measured: P2 error ≤ 4.2e-6, order 2.14–2.17; P1 order 0.85–1.13; Verdict: **order: registered, not met**; P2 error: met
  - **Cause:** "The meshes refine along the duct only, with one cell across, and the lossless solve shows the same orders on them (P2 about 2.3, P1 about 1)"
  - **Next action:** "Next step: register the orders again on duct meshes refined in all three directions"
  - **Impact:** Time-harmonic 3D acoustics: not established: "P2 order ≥ 2.8 and error(n = 32) ≤ 1e-4; P1 order ≥ 1.8"
- **Item** ([Criteria and results](../packages/galerkin/acoustics3d.md#criteria-and-results)): **C5, not met.** The meshes refine along the duct only, with one cell across, and the lossless solve shows the same orders on them (P2 about 2.3, P1 about 1). The error across the section, fixed by the single transverse cell, dominates.
  - **Cause:** "The meshes refine along the duct only, with one cell across, and the lossless solve shows the same orders on them (P2 about 2.3, P1 about 1)"
  - **Next action:** "Next step: register the orders again on duct meshes refined in all three directions"
  - **Impact:** Time-harmonic 3D acoustics: not established: "The meshes refine along the duct only, with one cell across"
- **Item** ([Transient criteria and results](../packages/galerkin/acoustics3d.md#transient-criteria-and-results)): C1-a; Criterion: order of rel on the last pair; Bound: ≥ 1.8 (P1 and P2); Measured: P1 1.17, 1.34; P2 1.46, 1.25; Verdict: **registered, not met**
  - **Cause:** "The registered pulse sin²(πt/τ) has a jump in its second derivative at t = 0 and τ"
  - **Next action:** "Next step: register the duct ladders again with a pulse whose third derivative is continuous"
  - **Impact:** Time-harmonic 3D acoustics: not established: "C1-a; Criterion: order of rel on the last pair"
- **Item** ([Transient criteria and results](../packages/galerkin/acoustics3d.md#transient-criteria-and-results)): C3-a; Criterion: order of rel on the last pair; Bound: ≥ 1.8; Measured: 0.88, 1.28; Verdict: **registered, not met**
  - **Cause:** "At dt = h/(2c) the trapezoidal phase error dominates"
  - **Next action:** "Next step: register the box again with a time step that resolves the phase, dt = h/(8c), and a finer level, m = 16"
  - **Impact:** Time-harmonic 3D acoustics: not established: "C3-a; Criterion: order of rel on the last pair"
- **Item** ([Transient criteria and results](../packages/galerkin/acoustics3d.md#transient-criteria-and-results)): C3-b; Criterion: rel at m = 8; Bound: ≤ 2e-2; Measured: 0.39; Verdict: **registered, not met**
  - **Cause:** "At dt = h/(2c) the trapezoidal phase error dominates"
  - **Next action:** "Next step: register the box again with a time step that resolves the phase, dt = h/(8c), and a finer level, m = 16"
  - **Impact:** Time-harmonic 3D acoustics: not established: "C3-b; Criterion: rel at m = 8"
- **Item** ([Transient criteria and results](../packages/galerkin/acoustics3d.md#transient-criteria-and-results)): C5-a; Criterion: transfer function against the frequency solve at ω̃, record until \|p\| < 1e-14 of its peak; Bound: rel ≤ 1e-6; Measured: the record cannot reach 1e-14 (2.3e-4 of the peak at 0.3 s); rel 8.1e-7 … 5.0e-6 (dt = 4 µs), 5.9e-7 … 3.3e-6 (2 µs); Verdict: **registered, not met**
  - **Cause:** "transverse modes trapped between the rigid side walls touch the absorbing end only through its small area"
  - **Next action:** "Next step: register the identity again on the duct with absorbing side walls"
  - **Impact:** Time-harmonic 3D acoustics: not established: "C5-a; Criterion: transfer function against the frequency solve at ω̃"
- **Item** ([Transient criteria and results](../packages/galerkin/acoustics3d.md#transient-criteria-and-results)): **C1-a, not met.** The registered pulse sin²(πt/τ) has a jump in its second derivative at t = 0 and τ. Its spectrum falls only as k⁻³. The phase errors of the space and time discretizations, which grow with k, then add up to a max-norm error close to first order in h at these resolutions. The P2 error bound (C1-b) holds.
  - **Cause:** "The registered pulse sin²(πt/τ) has a jump in its second derivative at t = 0 and τ"
  - **Next action:** "Next step: register the duct ladders again with a pulse whose third derivative is continuous"
  - **Impact:** Time-harmonic 3D acoustics: not established: "a max-norm error close to first order in h at these resolutions"
- **Item** ([Transient criteria and results](../packages/galerkin/acoustics3d.md#transient-criteria-and-results)): **C3, not met.** At dt = h/(2c) the trapezoidal phase error dominates. The Gaussian's significant wavenumbers reach about 3/σ, where ωdt ≈ 0.6 at m = 8, and after 1 ms that phase error is of order one.
  - **Cause:** "At dt = h/(2c) the trapezoidal phase error dominates"
  - **Next action:** "Next step: register the box again with a time step that resolves the phase, dt = h/(8c), and a finer level, m = 16"
  - **Impact:** Time-harmonic 3D acoustics: not established: "after 1 ms that phase error is of order one"
- **Item** ([Transient criteria and results](../packages/galerkin/acoustics3d.md#transient-criteria-and-results)): **C5-a, not met.** With the registered anechoic end alone, transverse modes trapped between the rigid side walls touch the absorbing end only through its small area. They keep |p| near 2e-4 of its peak after 0.3 s, so the premise "record until |p| < 1e-14 of its peak" cannot be met and the truncated record limits the identity to 5.0e-6.
  - **Cause:** "transverse modes trapped between the rigid side walls touch the absorbing end only through its small area"
  - **Next action:** "Next step: register the identity again on the duct with absorbing side walls"
  - **Impact:** Time-harmonic 3D acoustics: not established: "the truncated record limits the identity to 5.0e-6"
- **Item** ([Third registration R3: the unmet criteria with a documented next step](../packages/galerkin/acoustics3d.md#third-registration-r3-the-unmet-criteria-with-a-documented-next-step)): - **R3-C3, the box.** As C3, at dt = h/(8c), with m = 4, 8, 16. R3-C3-b is rel at m = 16 ≤ 2e-2. It asks a different question from C3-b: C3-b (m = 8) stays not met, at 4.8e-2 even with the smaller step, and R3-C3-b asks whether one more refinement reaches 2e-2. m = 16 is a study run, not a repository test: the factorization of its step matrix alone takes about 24 minutes and 11.9 GB.
  - **Cause:** "At m = 8 the mesh alone leaves 5.7e-2 (h/(64c)), above the 2e-2 of C3-b."
  - **Next action:** "R3-C3-b asks whether one more refinement reaches 2e-2"
  - **Impact:** Time-harmonic 3D acoustics: not established: "C3-b (m = 8) stays not met"
- **Item** ([Third registration R3: the unmet criteria with a documented next step](../packages/galerkin/acoustics3d.md#third-registration-r3-the-unmet-criteria-with-a-documented-next-step)): R3-C5; Criterion: P2 order on k = 4 → 8; rel at k = 8; Bound: ≥ 2.8; ≤ 1e-4; Measured: 10 kHz: 2.99 (rigid), 2.98 (anechoic); 1 kHz: −3.94, −0.19; rel at most 1.6e-8; Verdict: **R3-C5 registered, not met** (the P2 order at 1 kHz); met at 10 kHz; the error bound met
  - **Cause:** "Post hoc evidence points to the solve's rounding floor"
  - **Next action:** not documented
  - **Impact:** Time-harmonic 3D acoustics: not established: "P2 order on k = 4 → 8"
- **Item** ([Third registration R3: the unmet criteria with a documented next step](../packages/galerkin/acoustics3d.md#third-registration-r3-the-unmet-criteria-with-a-documented-next-step)): R3-C5; Criterion: P1 order on k = 8 → 16; Bound: ≥ 1.8; Measured: 1.74 (1 kHz rigid), 1.72 (1 kHz anechoic), 1.72 (10 kHz rigid), 1.74 (10 kHz anechoic); Verdict: **registered, not met**
  - **Cause:** "At that corner the P1 error falls as h² ln(1/h), not as h²"
  - **Next action:** not documented
  - **Impact:** Time-harmonic 3D acoustics: not established: "P1 order on k = 8 → 16"
- **Item** ([Third registration R3: the unmet criteria with a documented next step](../packages/galerkin/acoustics3d.md#third-registration-r3-the-unmet-criteria-with-a-documented-next-step)): R3-C3-a; Criterion: order on m = 8 → 16; Bound: ≥ 1.8; Measured: 2.79 (4 → 8), then 1.74 (rel 0.334, 4.81e-2, 1.44e-2); Verdict: **R3-C3-a registered, not met**
  - **Cause:** "The exact field then has a kink that travels from the walls, and elements across a kink converge slowly."
  - **Next action:** not documented
  - **Impact:** Time-harmonic 3D acoustics: not established: "order on m = 8 → 16"
- **Item** ([Third registration R3: the unmet criteria with a documented next step](../packages/galerkin/acoustics3d.md#third-registration-r3-the-unmet-criteria-with-a-documented-next-step)): **R3-C5, not met.** Two clauses miss, for two different reasons.
  - **Cause:** "Post hoc evidence points to the solve's rounding floor"
  - **Next action:** not documented
  - **Impact:** Time-harmonic 3D acoustics: not established: "Two clauses miss"
- **Item** ([Third registration R3: the unmet criteria with a documented next step](../packages/galerkin/acoustics3d.md#third-registration-r3-the-unmet-criteria-with-a-documented-next-step)): **R3-C3-a, not met: the initial pressure breaks the wall condition.** The order falls from 2.79 (4 → 8) to 1.74 (8 → 16) while R3-C3-b is met. The Gaussian (σ = 0.03 m, centred 0.05 m from the walls z = 0 and 0.1 m) does not vanish at those walls: it is 0.062 of its peak there, and its slope towards the wall, which a rigid wall holds at 0, is 0.21 of the peak per σ. The exact field then has a kink that travels from the walls, and elements across a kink converge slowly. Measured 2026-12-25, post hoc, with the steps solved by conjugate gradients instead of a factorization (they give the registered 0.334, 4.81e-2 and 1.44e-2 again):
  - **Cause:** "The exact field then has a kink that travels from the walls, and elements across a kink converge slowly."
  - **Next action:** not documented
  - **Impact:** Time-harmonic 3D acoustics: not established: "The order falls from 2.79 (4 → 8) to 1.74 (8 → 16)"

### [acoustics3d_boundary.md](../packages/galerkin/acoustics3d_boundary.md)

- **Item** ([Wrong answers without a warning](../packages/galerkin/acoustics3d_boundary.md#wrong-answers-without-a-warning)): Check: wrong answers that are silent; Registered: at most 5 %; First round, 203 compared: 5 of 22: **registered, not met**; Second round, 203 compared: 4 of 25: **registered, not met**
  - **Cause:** "8 to 21 % off because their volume is not the sphere's"
  - **Next action:** "The warning for few triangles on a round body was made after it"
  - **Impact:** Exterior 3D acoustics by boundary elements: not established: "wrong answers that are silent"
- **Item** ([Wrong answers without a warning](../packages/galerkin/acoustics3d_boundary.md#wrong-answers-without-a-warning)): Check: answers within 1 % that a new warning names; Registered: at most 5 %; First round, 203 compared: 4 of 79: **registered, not met**; Second round, 203 compared: 0 of 68: met
  - **Cause:** not documented
  - **Next action:** "The limit for sides 30 to 40 degrees from parallel was narrowed between the rounds."
  - **Impact:** Exterior 3D acoustics by boundary elements: not established: "answers within 1 % that a new warning names"
- **Item** ([Wrong answers without a warning](../packages/galerkin/acoustics3d_boundary.md#wrong-answers-without-a-warning)): Check: wrong answers that are silent, round bodies included; Registered: at most 5 %; Third round, 266 compared, limit 6.5 %: 5 of 63: **registered, not met** (32 without the warning for round bodies)
  - **Cause:** "The five were cylinders drawn with 11 to 13 sides, 5.2 to 6.0 % off."
  - **Next action:** "its limits are 2.5 % and 3.5 % instead of 6.5 %"
  - **Impact:** Exterior 3D acoustics by boundary elements: not established: "wrong answers that are silent, round bodies included"
- **Item** ([Wrong answers without a warning](../packages/galerkin/acoustics3d_boundary.md#wrong-answers-without-a-warning)): Check: wrong answers that are silent, all kinds; Registered: at most 5 %; Fourth round, 304 compared: 7 of 98: **registered, not met** (68 without this warning)
  - **Cause:** "they are off by more than their missing volume tells"
  - **Next action:** not documented
  - **Impact:** Exterior 3D acoustics by boundary elements: not established: "wrong answers that are silent, all kinds"

### [adaptive2d.md](../packages/galerkin/adaptive2d.md)

- **Item** ([Validation](../packages/galerkin/adaptive2d.md#validation)): Criterion: B-P, B-W adaptive / uniform error at the adaptive N_end; Registered: <= 0.5 (P), <= 0.8 (W); Measured: registered, not decidable: the adaptive runs end at N 188312 and 144183, past the last uniform mesh (131585), and the rule does not extrapolate. Reported after the result: at N = 131585 the ratios are 0.119 (P) and 0.520 (W)
  - **Cause:** "the adaptive runs end at N 188312 and 144183, past the last uniform mesh (131585), and the rule does not extrapolate"
  - **Next action:** not documented
  - **Impact:** Adaptive 2D steady heat (a posteriori error estimate and remeshing): not established: "B-P, B-W adaptive / uniform error at the adaptive N_end; Registered: <= 0.5 (P), <= 0.8 (W)"

### [adaptive3d.md](../packages/galerkin/adaptive3d.md)

- **Item** ([Validation](../packages/galerkin/adaptive3d.md#validation)): Criterion: U three bisection sweeps of box_mesh(n) give box_mesh(2n)'s tetrahedra; Registered: identical sets; Measured (Linux x86-64, Python 3.12, one thread): registered, not met: the same nodes and tetrahedra congruent to box_mesh(2n)'s, but arranged as the reflected Kuhn triangulation (the registration's expectation was wrong; in 2D, bisection of the "criss" triangulation likewise gives "union jack")
  - **Cause:** "the registration's expectation was wrong"
  - **Next action:** "U′ (**post hoc**, written after U failed; U's verdict stands)"
  - **Impact:** Adaptive 3D steady heat (a posteriori error estimate and newest-vertex bisection): not established: "U three bisection sweeps of box_mesh(n) give box_mesh(2n)'s tetrahedra; Registered: identical sets"
- **Item** ([Validation](../packages/galerkin/adaptive3d.md#validation)): Criterion: B-E′ uniform E slope (theory -2/9); Registered: in [-0.26, -0.18]; Measured: registered, not decidable: the uniform rule (three sweeps per step until N >= 2e5) ends at N = 815425, leaving 2 meshes in the window (registered: 4). Reported after the result: their slope is -0.225
  - **Cause:** "the uniform rule (three sweeps per step until N >= 2e5) ends at N = 815425, leaving 2 meshes in the window (registered: 4)"
  - **Next action:** not documented
  - **Impact:** Adaptive 3D steady heat (a posteriori error estimate and newest-vertex bisection): not established: "B-E′ uniform E slope (theory -2/9); Registered: in [-0.26, -0.18]"

### [ale_navier_stokes.md](../packages/galerkin/ale_navier_stokes.md)

- **Item** ([Validation](../packages/galerkin/ale_navier_stokes.md#validation)): **Input refusals (I).** The following are refused with messages that name the argument (met): a `mesh_displacement` of the wrong shape, a non-finite one, a motion that inverts a triangle (the triangle and the time index are named), and text. The registered refusal of a motion that moves a node of a prescribed-velocity boundary "without a matching boundary velocity" is **registered, not met**. It is not implemented: a mesh may slide along a no-slip wall, so the mesh and fluid velocities may legitimately differ there. A correct rule would compare the normal components only, and is left for the coupling stage.
  - **Cause:** "It is not implemented: a mesh may slide along a no-slip wall, so the mesh and fluid velocities may legitimately differ there"
  - **Next action:** "A correct rule would compare the normal components only, and is left for the coupling stage"
  - **Impact:** 2D Navier–Stokes flow on a moving mesh (arbitrary Lagrangian–Eulerian): not established: "a motion that moves a node of a prescribed-velocity boundary"

### [axisymmetric_tm0.md](../packages/galerkin/axisymmetric_tm0.md)

- **Item** ([Validation](../packages/galerkin/axisymmetric_tm0.md#validation)): Case: L1 axis patch, V = z, f = 1 Hz to 1 GHz; Gate: after the `omega^2` extrapolation ≤ 1e-8; direct ≤ 2 (kL)^2 + 1e-8; Measured: 3.6e-15 to 3.7e-12 up to 100 MHz; **registered, not met: 3.7e-8 > 1e-8 at 1 GHz** (the O((kL)^4) remainder of the field); direct within the bound everywhere
  - **Cause:** "the O((kL)^4) remainder of the field"
  - **Next action:** not documented
  - **Impact:** Axisymmetric TM0 in the frequency domain: not established: "L1 axis patch, V = z, f = 1 Hz to 1 GHz; Gate: after the `omega^2` extrapolation ≤ 1e-8"
- **Item** ([Validation](../packages/galerkin/axisymmetric_tm0.md#validation)): Case: Refusal `kappa_1 eps > 1e-3`; Gate: predicted for the E formulation: 1 MHz accepted, 100 kHz and 10 kHz refused; Measured: all three refused (`kappa_1` 2.2e14, 2.2e16, 1.5e22): **registered, not met: at 1 MHz refused, `kappa_1 eps` about 4.9e-2 > 1e-3, where acceptance was predicted** (not asserted); the estimate is about 200 times the measured error there; A–φ: `kappa_1 eps` ≤ 5.2e-7, nothing refused
  - **Cause:** "the estimate is of the unscaled matrix, whose rows and columns differ in scale"
  - **Next action:** "A scaled estimate would need a new registration."
  - **Impact:** Axisymmetric TM0 in the frequency domain: not established: "at 1 MHz refused, `kappa_1 eps` about 4.9e-2 > 1e-3, where acceptance was predicted"
- **Item** ([Validation](../packages/galerkin/axisymmetric_tm0.md#validation)): Two registered clauses are not met:
  - **Cause:** "The tangential trace of edge elements is constant on each arc edge, so its multipole coefficients decay only algebraically, and the truncation is part of the mesh error. On the T6 patch the relative change of the field from doubling is 5.7e-4, 5.7e-5, 1.5e-5, 4.0e-6 and 1.1e-6 at levels 0 to 4. Adding degrees until the terms fall below 1e-12 (the registered rule for N) still changed the field by 1e-2 at 10,048 degrees. The clause stays recorded as not met. The test that checks the difference shrinks is a post hoc check, added after the results, not a replacement for the gate. - **T6 convergence order.** For the open coax, the largest change of S11 between levels is 0.063, 0.023, 0.0086 and 0.0033 (observed order 1.40). The re-entrant edges of the inner conductor and the flange cause this."
  - **Next action:** not documented
  - **Impact:** Axisymmetric TM0 in the frequency domain: not established: "Two registered clauses"
- **Item** ([Validation](../packages/galerkin/axisymmetric_tm0.md#validation)): - **Criterion 3, truncation.** The registration asked that doubling the multipole count change the result by ≤ 1e-10. Registered, not met: 5.7e-4 > 1e-10 (level 0) down to 1.1e-6 > 1e-10 (level 4), and it is not asserted. The tangential trace of edge elements is constant on each arc edge, so its multipole coefficients decay only algebraically, and the truncation is part of the mesh error. On the T6 patch the relative change of the field from doubling is 5.7e-4, 5.7e-5, 1.5e-5, 4.0e-6 and 1.1e-6 at levels 0 to 4. Adding degrees until the terms fall below 1e-12 (the registered rule for N) still changed the field by 1e-2 at 10,048 degrees. The clause stays recorded as not met. The test that checks the difference shrinks is a post hoc check, added after the results, not a replacement for the gate.
  - **Cause:** "The tangential trace of edge elements is constant on each arc edge, so its multipole coefficients decay only algebraically, and the truncation is part of the mesh error."
  - **Next action:** not documented
  - **Impact:** Axisymmetric TM0 in the frequency domain: not established: "**Criterion 3, truncation.** The registration asked that doubling the multipole count change the result by ≤ 1e-10"
- **Item** ([Frequency sweeps by model reduction](../packages/galerkin/axisymmetric_tm0.md#frequency-sweeps-by-model-reduction)): - Blind stored values from an independent scikit-fem 12.0.2 axisymmetric Nédélec sweep of the level-2 coax section (41 frequencies): the reduced model 1.6e-9 and 1.3e-9 (criterion 1e-6). The public direct solve differs by 4.0e-9 and 3.5e-9 over the 41 frequencies (1.4e-9 and 1.1e-9 at the three the test solves); the registered 1e-9 is **not met** and is reported, not asserted (the public solver goes through the a–φ gauge, the generator solves for the edge values directly; the cause of the difference was not measured).
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Axisymmetric TM0 in the frequency domain: not established: "The public direct solve differs by 4.0e-9 and 3.5e-9 over the 41 frequencies (1.4e-9 and 1.1e-9 at the three the test solves); the registered 1e-9 is **not met**"
- **Item** ([Frequency sweeps by model reduction](../packages/galerkin/axisymmetric_tm0.md#frequency-sweeps-by-model-reduction)): - Run time and memory (open flange, level 3, 99,776 triangles, 401 frequencies, one run each in a fresh process, one thread): reduced model 1151 s and peak 1130 MiB, per-frequency solver 3070 s and 5821 MiB, a ratio of 2.7; the registered ratio of at least 5 is **not met**. The two agree within 1.2e-8.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Axisymmetric TM0 in the frequency domain: not established: "Run time and memory (open flange, level 3, 99,776 triangles, 401 frequencies, one run each in a fresh process, one thread): reduced model 1151 s and peak 1130 MiB, per-frequency solver 3070 s and 5821 MiB, a ratio of 2.7; the registered ratio of at least 5"

### [buckling3d.md](../packages/galerkin/buckling3d.md)

- **Item** ([Validation](../packages/galerkin/buckling3d.md#validation)): Case: Clamped-free column, same meshes; Reference: Engesser; Result: within +0.22 % and +0.12 %, tail ≤ 7.6e-5, mode within 7.4e-4; **order registered, not met: 2.138 and 2.215 (L/b = 20), 2.103 and 2.175 (L/b = 40) < 3**
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Linear buckling of 3D solids: not established: "order registered, not met: 2.138 and 2.215 (L/b = 20), 2.103 and 2.175 (L/b = 40) < 3"
- **Item** ([Validation](../packages/galerkin/buckling3d.md#validation)): Case: Simply supported square plate (soft support: w = 0 on the edge faces), t/b = 0.02 and 0.05, m = 8, 16, 32; Reference: Bryan's load reduced by a Mindlin estimate; Result: one half wave each way; **registered, not met: −1.107 % > 0.5 % and −2.945 % > 1 % in magnitude; order 2.754 and 2.214 < 3**
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Linear buckling of 3D solids: not established: "Simply supported square plate (soft support: w = 0 on the edge faces), t/b = 0.02 and 0.05, m = 8, 16, 32; Reference: Bryan's load reduced by a Mindlin estimate"

### [buoyant_flow.md](../packages/galerkin/buoyant_flow.md)

- **Item** ([Convergence of the velocity and the temperature](../packages/galerkin/buoyant_flow.md#convergence-of-the-velocity-and-the-temperature)): Check: V2: more solves per Newton run; Threshold: at most 2; Before: ; Now: 5 of 200 steady runs took more (3, 3, 3, 4 and 21), and 3 of 507 transient steps (3, 3 and 4): registered, not met (see below)
  - **Cause:** "The bound was set from the first look, where two solves were enough."
  - **Next action:** "It is kept, and the iteration limit bounds the cost."
  - **Impact:** Buoyant flow in 2D: steady laminar natural convection (Boussinesq): not established: "at most 2"
- **Item** ([Convergence of the velocity and the temperature](../packages/galerkin/buoyant_flow.md#convergence-of-the-velocity-and-the-temperature)): - **V2, registered, not met.** Four of the five steady runs stopped 3e-3 to 3e-6 off before and needed the third or fourth solve to reach 1e-8. In the fifth, a slit of 1.6e-5, the factorization is so inaccurate that the residual rises above 1e-10 again after most solves, and only a state that meets it is judged. The bound was set from the first look, where two solves were enough. It is kept, and the iteration limit bounds the cost.
  - **Cause:** "The bound was set from the first look, where two solves were enough."
  - **Next action:** "It is kept, and the iteration limit bounds the cost."
  - **Impact:** Buoyant flow in 2D: steady laminar natural convection (Boussinesq): not established: "needed the third or fourth solve to reach 1e-8"
- **Item** ([Separate fluid parts](../packages/galerkin/buoyant_flow.md#separate-fluid-parts)): Check: P4; Case: heat through the three layers, Ra 1e4; Threshold: balance ≤ 1e-10; hot = cold within it; the pane's heat (its region's balance) within 1e-10 of the hot wall's; Measured: balance 9.2e-14, hot = cold to that; pane −9.6e-5: registered, not met (see below)
  - **Cause:** "The Taylor–Hood velocity is divergence-free against P1 functions only (4e-16 here), and the gap's P2 temperature is not P1."
  - **Next action:** "Post hoc, the pane's heat equals the hot wall's less gap 1's advective rows to 1e-10."
  - **Impact:** Buoyant flow in 2D: steady laminar natural convection (Boussinesq): not established: "pane −9.6e-5"
- **Item** ([Separate fluid parts](../packages/galerkin/buoyant_flow.md#separate-fluid-parts)): Check: Injections; Case: (a) only the first part's pressure node held; (b) the second part not shifted to zero mean; (c) the parts' dof maps swapped; (d) one zero mean over both parts; (e) one residual scale for all parts (reported only); Threshold: (a)–(d) each caught by P2–P6; Measured: (a) not caught by P2–P6: registered, not met (see below), caught by P8 (the held node at 7.8e2 instead of 0); (b) P3 p 0.32; (c) P3 u 2.8e-2; (d) P3 p 0.38; (e) not caught (gap 2 3.2e-11 either way)
  - **Cause:** "SuperLU still factors it (a rounding-level pivot), and the zero-mean shift then removes the constant, so no field changes"
  - **Next action:** "P8 (amendment 2, added after this result) sees it"
  - **Impact:** Buoyant flow in 2D: steady laminar natural convection (Boussinesq): not established: "(a) not caught by P2–P6"
- **Item** ([Separate fluid parts](../packages/galerkin/buoyant_flow.md#separate-fluid-parts)): - **P4, registered, not met.** The pane's heat differs from the hot wall's by 9.6e-5 of it. The difference is gap 1's advective rows, int u · grad T = −int T div u over the gap (8.5e-5 W/m). The Taylor–Hood velocity is divergence-free against P1 functions only (4e-16 here), and the gap's P2 temperature is not P1. Gap 2's rows are the opposite by the case's point symmetry, so the whole balance still closes. The term vanishes in a single gap with two uniform wall temperatures only by symmetry: T minus its mean is odd about the centre and div u_h even. With a non-uniform wall temperature (0.3 + 0.4 y² on one wall) a single gap has 1.8e-4 W/m and a relative energy balance of 1.6e-4. P3's scikit-fem solution of the same discretization agrees with this one to 1.2e-10, so it has the same difference. Post hoc, the pane's heat equals the hot wall's less gap 1's advective rows to 1e-10. The amendment's section integral of −k dT/dx across the pane (x = 1 + 1/22) differs from the hot wall's heat by 4.8e-3: the error of the P2 gradient on a line. It is reported; no threshold was registered.
  - **Cause:** "The Taylor–Hood velocity is divergence-free against P1 functions only (4e-16 here), and the gap's P2 temperature is not P1."
  - **Next action:** "Post hoc, the pane's heat equals the hot wall's less gap 1's advective rows to 1e-10."
  - **Impact:** Buoyant flow in 2D: steady laminar natural convection (Boussinesq): not established: "The pane's heat differs from the hot wall's by 9.6e-5 of it"
- **Item** ([Separate fluid parts](../packages/galerkin/buoyant_flow.md#separate-fluid-parts)): - **Injection (a), registered, not met.** With the second part's pressure node not held, its constant pressure is free and the Jacobian singular. SuperLU still factors it (a rounding-level pivot), and the zero-mean shift then removes the constant, so no field changes: P3's misfit stays at the honest run's. P8 (amendment 2, added after this result) sees it: the second part's first pressure node is then a free unknown, at 7.8e2 before the shift instead of exactly 0.
  - **Cause:** "SuperLU still factors it (a rounding-level pivot), and the zero-mean shift then removes the constant, so no field changes"
  - **Next action:** "P8 (amendment 2, added after this result) sees it"
  - **Impact:** Buoyant flow in 2D: steady laminar natural convection (Boussinesq): not established: "With the second part's pressure node not held, its constant pressure is free"
- **Item** ([Temperature-dependent properties](../packages/galerkin/buoyant_flow.md#temperature-dependent-properties)): - **V2a and injection (d), registered, not met.** As first written the check took |J d − difference| over the largest |J d| of all rows at once. In these SI units the heat rows are about 1e6 times the momentum rows, so with dmu/dT left out the misfit stayed at 9.3e-9, below 1e-6. Post hoc the misfit is taken per group of rows (momentum, continuity, heat): the honest Jacobian gives 1.8e-10 either way, the injection 5.1e-2 per group, so (d) is now caught by V2a in this form, post hoc. The per-group form is the test that runs; the all-rows value is reported. V2b catches the injection as registered (order 1.04).
  - **Cause:** "In these SI units the heat rows are about 1e6 times the momentum rows"
  - **Next action:** "so (d) is now caught by V2a in this form, post hoc"
  - **Impact:** Buoyant flow in 2D: steady laminar natural convection (Boussinesq): not established: "with dmu/dT left out the misfit stayed at 9.3e-9, below 1e-6"

### [buoyant_flow3d.md](../packages/galerkin/buoyant_flow3d.md)

- **Item** ([Validation](../packages/galerkin/buoyant_flow3d.md#validation)): Check: G1 orders, fluid + solid layer; Case: the same with a solid above z = 1/2 (k_s 4, rho_c 0), both stabilizations; Threshold: as above; Measured: u L2 2.68, u H1 1.60 (gates 2.8, 1.8): registered, not met; T 3.08 and 1.91, p 3.01 met
  - **Cause:** "The fluid layer is half the height with u ∝ sin²(2πz), still preasymptotic at n = 8."
  - **Next action:** "Post hoc, on n = 8 → 12, the orders are u L2 2.99, u H1 1.90, T L2 3.09, T H1 1.94 and p L2 2.91"
  - **Impact:** Buoyant flow in 3D: steady laminar natural convection (Boussinesq): not established: "u L2 2.68, u H1 1.60 (gates 2.8, 1.8)"
- **Item** ([Validation](../packages/galerkin/buoyant_flow3d.md#validation)): Check: G11 growth; Case: mean FGMRES iterations per linear solve of the side-heated cube; Threshold: it(n = 16) / it(n = 8) ≤ 1.5 at Ra 1e4; it(Ra 1e5) / it(Ra 1e3) ≤ 3 at n = 12; Measured: 280.8 / 123.4 = 2.28: registered, not met; Ra 1e5 at n = 12 did not converge (a linear solve at the 1,000 cap, true relative residual 3.9e-10 against 1.5e-12): registered, not met
  - **Cause:** "The iterations grow with n, as the registration predicted for the flow block, so the larger meshes stall."
  - **Next action:** not documented
  - **Impact:** Buoyant flow in 3D: steady laminar natural convection (Boussinesq): not established: "it(n = 16) / it(n = 8) ≤ 1.5 at Ra 1e4"
- **Item** ([Validation](../packages/galerkin/buoyant_flow3d.md#validation)): Check: G4 side-heated cube; Case: Ra 1e3, 1e4, 1e5 at n = 8 to 24; Threshold: at n = 24, hot-wall Nu within 0.3 % of the range Lo et al. to Tric et al.; the last difference at most half the one before; Measured: no n = 24 row converged (Ra 1e3: a linear solve at the 1,000 cap at g/128 after 49 min; Ra 1e4: not run, predicted over 3 h; Ra 1e5: a linear solve at the cap at g/128 after 51 min): registered, not met at all three; [Long rows](../packages/galerkin/buoyant_flow3d.md#long-rows)
  - **Cause:** "The `"gmres"` iterations grow with n until a linear solve reaches the 1,000-iteration cap"
  - **Next action:** not documented
  - **Impact:** Buoyant flow in 3D: steady laminar natural convection (Boussinesq): not established: "no n = 24 row converged"
- **Item** ([Validation](../packages/galerkin/buoyant_flow3d.md#validation)): Check: G13 thermal-layer warning; Case: calibrated on the side-heated cube at Ra 1e5 (n = 2, 6, 12 and a wall-graded n = 8); tested on n = 4, 8, a tangentially refined n = 8 and the cube heated from below at Ra 2e4; Threshold: no silent bad mesh (Nu more than 2 % off) on the test set; Measured: c = 2.6674; n = 8 (3.0 % low) and the tangential mesh (2.4 % low) silent: registered, not met; from below only n = 6 solved (table below)
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Buoyant flow in 3D: steady laminar natural convection (Boussinesq): not established: "n = 8 (3.0 % low) and the tangential mesh (2.4 % low) silent"
- **Item** ([Validation](../packages/galerkin/buoyant_flow3d.md#validation)): - **G1 with a solid layer, registered, not met.** The velocity orders on n = 4 → 8 are u L2 2.68 and u H1 1.60 against 2.8 and 1.8, with both stabilizations; the temperature and pressure orders are met. The fluid layer is half the height with u ∝ sin²(2πz), still preasymptotic at n = 8. The slow test holds each missed order within 0.05 of its recorded value, so a change either way is noticed. Post hoc, on n = 8 → 12, the orders are u L2 2.99, u H1 1.90, T L2 3.09, T H1 1.94 and p L2 2.91 (`"none"`; `"supg"` within 0.01), all above the bounds; the registered n = 4 → 8 gate stays not met.
  - **Cause:** "The fluid layer is half the height with u ∝ sin²(2πz), still preasymptotic at n = 8."
  - **Next action:** "Post hoc, on n = 8 → 12, the orders are u L2 2.99, u H1 1.90, T L2 3.09, T H1 1.94 and p L2 2.91"
  - **Impact:** Buoyant flow in 3D: steady laminar natural convection (Boussinesq): not established: "The velocity orders on n = 4 → 8 are u L2 2.68 and u H1 1.60 against 2.8 and 1.8"
- **Item** ([Long rows](../packages/galerkin/buoyant_flow3d.md#long-rows)): G4 is registered, not met at all three Rayleigh numbers: no n = 24 row converged, and a row that does not solve is a miss. The `"gmres"` iterations grow with n until a linear solve reaches the 1,000-iteration cap (see G11 below); at Ra 1e5 that happens from n = 16. Where rows converged, Ra 1e3 is within the range at n = 8 and 12 and above it by 0.004 % at n = 16 and 0.006 % at n = 20 (1.07107), with differences 8.8e-5 (n = 12 → 16) and 2.6e-5 (16 → 20); Ra 1e4 is 0.31 % below the range at n = 8, 0.025 % below at n = 12 and 0.010 % above at n = 16 (2.05441); Ra 1e5 is 0.48 % below 4.3329 at n = 12, its finest converged mesh.
  - **Cause:** "The `"gmres"` iterations grow with n until a linear solve reaches the 1,000-iteration cap"
  - **Next action:** not documented
  - **Impact:** Buoyant flow in 3D: steady laminar natural convection (Boussinesq): not established: "no n = 24 row converged"
- **Item** ([Long rows](../packages/galerkin/buoyant_flow3d.md#long-rows)): Both growth gates are registered, not met: it(n = 16) / it(n = 8) at Ra 1e4 is 2.28 against 1.5, and Ra 1e5 at n = 12 did not converge (amendment: a row stopped by the cap misses the gate it serves), where Ra 1e3 needed 156.0. The iterations grow with n, as the registration predicted for the flow block, so the larger meshes stall.
  - **Cause:** "The iterations grow with n, as the registration predicted for the flow block, so the larger meshes stall."
  - **Next action:** not documented
  - **Impact:** Buoyant flow in 3D: steady laminar natural convection (Boussinesq): not established: "it(n = 16) / it(n = 8) at Ra 1e4 is 2.28 against 1.5"
- **Item** ([Long rows](../packages/galerkin/buoyant_flow3d.md#long-rows)): c* = 2.9638 (n = 6), so c = 0.9 c* = 2.6674. The gate is registered, not met: two bad test meshes, n = 8 and the tangentially refined one, are silent. The cube heated from below could not be judged: its roll start (the one-roll body force of size rho beta dT \|g\|, solved once) did not converge at n = 4, 8, 12 or for the n = 16 reference, so no reference Nu exists. No false alarm on the test set.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Buoyant flow in 3D: steady laminar natural convection (Boussinesq): not established: "two bad test meshes, n = 8 and the tangentially refined one, are silent"
- **Item** ([Limits](../packages/galerkin/buoyant_flow3d.md#limits)): - **Hydrostatic load.** The momentum rows' convergence scale contains every term of those rows, the pressure and the load included. With a uniform temperature and a load that the pressure balances (the weight rho g given as `body_force_density`), that scale is far above the flow's own terms, and a slow flow can be accepted too early. This known limit is warned ("hydrostatic load:"). Lid-driven mercury cube, 0.2 m, n = 3, lid 4e-5 m/s, rho g as a body force: ratio 1.3e9; the warning states 1.3e-1. Before the converged-state check Newton stopped after 1 iteration instead of 4, the velocity 6.3 % off; the check takes it on to 5 iterations and 1.5e-6 off the unloaded case, the rounding of rows that the load fills. The registered aim for a load-balanced scale is 1e-6 of the unloaded case: 1.5e-6 is above it, and that aim stays not decidable until the scale itself leaves the load out. The test holds 1e-5 as a post hoc regression bound, not as evidence. The scale itself is unchanged, so the warning stays. Ordinary cases (the cavities, the air cube, the chimney, the manufactured case) have ratios of 1.0 to 4.3. Leave the hydrostatic part out of `body_force_density`: `gravitational_acceleration` acts through beta (T − T_ref) only.
  - **Cause:** "The momentum rows' convergence scale contains every term of those rows, the pressure and the load included."
  - **Next action:** "that aim stays not decidable until the scale itself leaves the load out."
  - **Impact:** Buoyant flow in 3D: steady laminar natural convection (Boussinesq): not established: "a slow flow can be accepted too early"
- **Item** ([Limits](../packages/galerkin/buoyant_flow3d.md#limits)): - **Thermal layer.** The thermal-layer warning compares only the wall cells' thickness with L Ra^(-1/4). A mesh whose wall cells pass it can still give a wall heat several per cent off: the side-heated cube at Ra 1e5 was 3.0 % low at n = 8 and 2.4 % low with 8 cells across and 16 along the walls, both without the warning (G13, registered, not met).
  - **Cause:** "The thermal-layer warning compares only the wall cells' thickness with L Ra^(-1/4)."
  - **Next action:** not documented
  - **Impact:** Buoyant flow in 3D: steady laminar natural convection (Boussinesq): not established: "the side-heated cube at Ra 1e5 was 3.0 % low at n = 8 and 2.4 % low with 8 cells across and 16 along the walls, both without the warning"

### [chaboche_plasticity3d.md](../packages/galerkin/chaboche_plasticity3d.md)

- **Item** ([Validation](../packages/galerkin/chaboche_plasticity3d.md#validation)): T3; Check: Newton order estimated from three successive residuals, sphere n = 4; Criterion: ≥ 90 % with order ≥ 1.8; Measured: 50 % of 24, smallest 1.64; **registered, not met**
  - **Cause:** "With a factor near or above 1 the registered estimate reaches 2 only when the residual is already tiny"
  - **Next action:** "The threshold is kept"
  - **Impact:** 3D Chaboche cyclic plasticity: not established: "≥ 90 % with order ≥ 1.8"

### [circuit_eddy_current.md](../packages/galerkin/circuit_eddy_current.md)

- **Item** ([Validation of diodes and switches](../packages/galerkin/circuit_eddy_current.md#validation-of-diodes-and-switches)): Id: W5; Check: E current, 1,200 steps per period; slope as in W3; Gate: ≤ 2e-4; ≥ 1.7; Measured: 1.1e-4; **slope 1.69: registered, not met**
  - **Cause:** "The largest error follows a turn-on, where the field enters the core in a thin layer that the coarser of the seven step counts do not resolve."
  - **Next action:** not documented
  - **Impact:** Circuits coupled to 2D transient eddy currents: not established: "slope as in W3"
- **Item** ([Validation of diodes and switches](../packages/galerkin/circuit_eddy_current.md#validation-of-diodes-and-switches)): Id: W9; Check: A cut primary, its flux taken over by the secondary: the energy lost against `½ L₁ I² (1 − k²)`; order in the step at 4e-3, 2e-3 and 1e-3 of the secondary's time constant; Gate: ≤ 1e-2; ≥ 0.9; Measured: 9.1e-5; **orders 0.79, −0.43: registered, not met**
  - **Cause:** "The open switch's blocking resistance passes a current that grows as the step shrinks."
  - **Next action:** not documented
  - **Impact:** Circuits coupled to 2D transient eddy currents: not established: "order in the step at 4e-3, 2e-3 and 1e-3"
- **Item** ([Validation of diodes and switches](../packages/galerkin/circuit_eddy_current.md#validation-of-diodes-and-switches)): Id: W11; Check: The exact power identity of every step, by its own scheme (H, F, K, X); smallest dissipation; Gate: ≤ 1e-11; ≥ −1e-14; Measured: 6.2e-13; **−5.1e-14: registered, not met**
  - **Cause:** "The dissipation is a difference of much larger numbers, and its rounding is about 5e-14 of the stored energy"
  - **Next action:** not documented
  - **Impact:** Circuits coupled to 2D transient eddy currents: not established: "smallest dissipation"

### [circuit_eddy_current_3d.md](../packages/galerkin/circuit_eddy_current_3d.md)

- **Item** ([Validation](../packages/galerkin/circuit_eddy_current_3d.md#validation)): Id: V5; Check: The exact power identity of every step, W, T, A2, both schemes; Gate: ≤ 1e-11 of the largest energy; Measured: W, T 8.6e-14; **A2 2.9e-10: registered, not met**
  - **Cause:** "The rest is the rounding of the small circuit system."
  - **Next action:** not documented
  - **Impact:** Circuits coupled to 3D transient eddy currents: not established: "The exact power identity of every step, W, T, A2, both schemes"
- **Item** ([Validation](../packages/galerkin/circuit_eddy_current_3d.md#validation)): Id: V7; Check: A current that ramped walls drive, cut, `L/R` of 1/10 step; 1/100 step; Gate: refused; accepted; Measured: **both accepted: registered, not met**
  - **Cause:** "The field counts as one group, and the walls' own field is most of its energy."
  - **Next action:** not documented
  - **Impact:** Circuits coupled to 3D transient eddy currents: not established: "A current that ramped walls drive, cut, `L/R` of 1/10 step"
- **Item** ([Validation](../packages/galerkin/circuit_eddy_current_3d.md#validation)): Id: V8; Check: `"one"` against `"two"`, W with switch and diode: currents; identity; Gate: ≤ 1e-10; ≤ 1e-11; Measured: wire 2.1e-11, **resistor and diode 2.8e-10; 3.5e-11: registered, not met**
  - **Cause:** "In V8 the node voltages across a resistance of 1.7e-7 Ohm round"
  - **Next action:** not documented
  - **Impact:** Circuits coupled to 3D transient eddy currents: not established: "`"one"` against `"two"`, W with switch and diode: currents; identity"
- **Item** ([Validation](../packages/galerkin/circuit_eddy_current_3d.md#validation)): Id: V16a; Check: Poor conductors, 1,817 random problems, two processor settings: the vector potential against a reference in extended precision, or a warning; Gate: ≤ 1e-6 of the largest; Measured: 1,684 of 1,687 answered; **three up to 1.8e-5: registered, not met**
  - **Cause:** "the digits are lost in the curl-curl part."
  - **Next action:** not documented
  - **Impact:** Circuits coupled to 3D transient eddy currents: not established: "Poor conductors, 1,817 random problems, two processor settings: the vector potential against a reference in extended precision, or a warning"
- **Item** ([Validation](../packages/galerkin/circuit_eddy_current_3d.md#validation)): Id: V16b; Check: The same: terminal currents and magnetic energy against those before the change; Gate: ≤ 1e-7; Measured: **currents 8.1e-5, energy a factor of 4: registered, not met**
  - **Cause:** "currents differ because those before the change were wrong; the new ones are within 2e-11 of the reference."
  - **Next action:** not documented
  - **Impact:** Circuits coupled to 3D transient eddy currents: not established: "The same: terminal currents and magnetic energy against those before the change"
- **Item** ([Validation](../packages/galerkin/circuit_eddy_current_3d.md#validation)): Id: V16c; Check: The same: net current into each node of the conductors, at every instant; Joule power; Gate: ≤ 1e-9 of its terms; ≤ 1e-6; Measured: **above 1e-6 at an instant of 104 problems, 9.1e-9 of the largest of the run; 1.4e-6: registered, not met**
  - **Cause:** "are off where the electric field has nearly died out and is the rounding of the difference of two potentials."
  - **Next action:** not documented
  - **Impact:** Circuits coupled to 3D transient eddy currents: not established: "The same: net current into each node of the conductors, at every instant; Joule power"

### [circuit_rotating_machine.md](../packages/galerkin/circuit_rotating_machine.md)

- **Item** ([Validation](../packages/galerkin/circuit_rotating_machine.md#validation)): Id: M4; Check: Phase currents against the lumped machine in 64 times finer steps, N = 192, second period, largest difference over the peak: S6; G3; Gate: ≤ 3e-2; Measured: 8.9e-3; **G3 0.40: registered, not met**
  - **Cause:** "The capacitor rings with the windings at a period of 0.69 ms, 3.3 steps at N = 192. The step does not resolve it."
  - **Next action:** "Compare the period of `sqrt(L C)` with the step before you trust the ripple of a rectifier."
  - **Impact:** Circuits coupled to a 2D rotating machine: not established: "Phase currents against the lumped machine in 64 times finer steps, N = 192, second period, largest difference over the peak: S6; G3"
- **Item** ([Validation](../packages/galerkin/circuit_rotating_machine.md#validation)): Id: M7; Check: Sum of `numerical_dissipation` over the heat, second period, N = 192, BDF2: G1; G3; Gate: ≤ 1e-2; Measured: 2.2e-3; **G3 1.7e-2: registered, not met**
  - **Cause:** "The capacitor rings with the windings at a period of 0.69 ms, 3.3 steps at N = 192. The step does not resolve it."
  - **Next action:** "Compare the period of `sqrt(L C)` with the step before you trust the ripple of a rectifier."
  - **Impact:** Circuits coupled to a 2D rotating machine: not established: "Sum of `numerical_dissipation` over the heat, second period, N = 192, BDF2: G1; G3"
- **Item** ([Validation](../packages/galerkin/circuit_rotating_machine.md#validation)): Id: M9; Check: A current that rises while an unrelated switch opens: accepted, and equal to the run in which that switch stays closed; Gate: ≤ 1e-10; Measured: backward Euler 7.6e-16; **BDF2 2.6e-2: registered, not met**
  - **Cause:** "The registration overlooked that an opening switch restarts BDF2 with a backward-Euler step."
  - **Next action:** not documented
  - **Impact:** Circuits coupled to a 2D rotating machine: not established: "equal to the run in which that switch stays closed"

### [cohesive_zone2d.md](../packages/galerkin/cohesive_zone2d.md)

- **Item** ([Validation results](../packages/galerkin/cohesive_zone2d.md#validation-results)): Criterion: D3 DCB propagation vs same-mesh LEFM, n_t = 8/16; Registered: ≤ 2 %; Result: 2.25 % / 0.57 %; Verdict: registered, not met (n_t = 8)
  - **Cause:** "At 15 elements per zone (n_t = 8) the propagation curve saws: 2.25 % against the 2 % registered for it, and the ENF peak falls 11 % below LEFM (N2)."
  - **Next action:** "Use about 30 interface elements per estimated cohesive-zone length."
  - **Impact:** Cohesive-zone delamination of planar elastic bodies: not established: "D3 DCB propagation vs same-mesh LEFM, n_t = 8/16; Registered: ≤ 2 %"
- **Item** ([Validation results](../packages/galerkin/cohesive_zone2d.md#validation-results)): Criterion: L LEFM limit, n_t = 16, N = 15/30/60 MPa; Registered: e_peak decreasing; e3(60) ≤ e3(15); e_peak(60) ≤ 4 %; Result: e_peak 11.7 / 7.5 / 4.5 %; e3 0.48 / 0.57 / 0.70 %; Verdict: registered, not met (e3(60) > e3(15); e_peak(60) 4.5 % > 4 %)
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Cohesive-zone delamination of planar elastic bodies: not established: "L LEFM limit, n_t = 16, N = 15/30/60 MPa; Registered: e_peak decreasing; e3(60) ≤ e3(15); e_peak(60) ≤ 4 %"
- **Item** ([Validation results](../packages/galerkin/cohesive_zone2d.md#validation-results)): Criterion: N1 ENF first-step compliance vs tied LEFM, n_t = 4/8/16; vs SBT at 16; Registered: ≤ 0.5 %; ≤ 3 %; Result: +0.014 / +0.018 % / not decidable (damage at the first step); +0.51 %; Verdict: met where decidable
  - **Cause:** "damage at the first step"
  - **Next action:** not documented
  - **Impact:** Cohesive-zone delamination of planar elastic bodies: not established: "N1 ENF first-step compliance vs tied LEFM, n_t = 4/8/16; vs SBT at 16; Registered: ≤ 0.5 %; ≤ 3 %"
- **Item** ([Validation results](../packages/galerkin/cohesive_zone2d.md#validation-results)): Criterion: N2 ENF P_max / P_c,LEFM(a₀), n_t = 8/16; vs SBT; Registered: [0.90, 1.02]; [0.88, 1.03]; Result: 0.890 / 0.901; 0.901; Verdict: registered, not met (n_t = 8)
  - **Cause:** "The peak loads lie 7–11 % below LEFM because the process zone forms before the peak (D2, N2)."
  - **Next action:** "Use about 30 interface elements per estimated cohesive-zone length."
  - **Impact:** Cohesive-zone delamination of planar elastic bodies: not established: "N2 ENF P_max / P_c,LEFM(a₀), n_t = 8/16; vs SBT; Registered: [0.90, 1.02]; [0.88, 1.03]"
- **Item** ([Validation results](../packages/galerkin/cohesive_zone2d.md#validation-results)): Criterion: N4 ENF load-point deflection drops after the peak, n_t = 4/8/16; Registered: ≥ 0.5 %; Result: 0.78 / 0.20 / 0.10 % (LEFM: 3.8 / 2.2 / 1.8 %); Verdict: registered, not met (n_t = 8, 16)
  - **Cause:** "the 7 mm mode-II process zone rounds it off (N4)"
  - **Next action:** not documented
  - **Impact:** Cohesive-zone delamination of planar elastic bodies: not established: "N4 ENF load-point deflection drops after the peak, n_t = 4/8/16; Registered: ≥ 0.5 %"
- **Item** ([Validation results](../packages/galerkin/cohesive_zone2d.md#validation-results)): Criterion: I irreversibility under unloading and reloading, n_t = 8; Registered: I1–I4 (I3: \|P(0)\| ≤ 1e-6 P_max); Result: the run stopped at its first reload step from δ = 0; post hoc to δ = 0: \|P(0)\| = 1.05e-4 P_max; Verdict: registered, not decidable (I3's second clause would be registered, not met)
  - **Cause:** "the run stopped at its first reload step from δ = 0"
  - **Next action:** not documented
  - **Impact:** Cohesive-zone delamination of planar elastic bodies: not established: "I irreversibility under unloading and reloading, n_t = 8"
- **Item** ([Validation results](../packages/galerkin/cohesive_zone2d.md#validation-results)): Criterion: C every registered run finishes; Registered: —; Result: all but the unloading run; dissipation-controlled substeps: DCB n_t = 4/8 60/48, DCB n_t = 16 at 60 MPa 468, step-halving run 128, others 0; Verdict: registered, not met
  - **Cause:** "the first engine did not converge when reloading from the fully unloaded state; with the fix it does"
  - **Next action:** "On 2026-12-22 the solve with the damage held fixed (above) was added, and the criteria I and C were judged again as registered"
  - **Impact:** Cohesive-zone delamination of planar elastic bodies: not established: "C every registered run finishes"
- **Item** ([Validation results](../packages/galerkin/cohesive_zone2d.md#validation-results)): Criterion: I3, force at δ = 0; Registered: ≤ 1e-6 P_max; Result: 1.05e-4 P_max, the closing band's force; Verdict: registered, not met
  - **Cause:** "1.05e-4 P_max, the closing band's force"
  - **Next action:** not documented
  - **Impact:** Cohesive-zone delamination of planar elastic bodies: not established: "I3, force at δ = 0; Registered: ≤ 1e-6 P_max"
- **Item** ([Validation results](../packages/galerkin/cohesive_zone2d.md#validation-results)): Criterion: The same, sequence over 1, 2, 4, 8 steps; Registered: never increases; Result: DCB falls; ENF 0.117, 0.117, 0.127, 0.117 %, as in the run never unloaded; Verdict: registered, not met (ENF)
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Cohesive-zone delamination of planar elastic bodies: not established: "The same, sequence over 1, 2, 4, 8 steps; Registered: never increases"
- **Item** ([Dissipation control that left the path](../packages/galerkin/cohesive_zone2d.md#dissipation-control-that-left-the-path)): Run (dissipation-controlled substeps): The same: D3 (registered ≤ 2 %); Before: 2.25 %; After: 2.07 %, still not met
  - **Cause:** "the sawing of the propagation curve at 15 elements per cohesive zone"
  - **Next action:** "use about 30 of them."
  - **Impact:** Cohesive-zone delamination of planar elastic bodies: not established: "D3 (registered ≤ 2 %)"
- **Item** ([Dissipation control that left the path](../packages/galerkin/cohesive_zone2d.md#dissipation-control-that-left-the-path)): The registered table above keeps the first engine's numbers. The 60 MPa run (n_t = 16), solved again after the correction of the dissipated energy, gives e_peak 4.5 % as before and e3 0.68 % (0.70 % in the table): L is still not met. The runs at 15 and 30 MPa were not repeated.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Cohesive-zone delamination of planar elastic bodies: not established: "gives e_peak 4.5 % as before and e3 0.68 % (0.70 % in the table): L is still not met"
- **Item** ([A crack that the mesh cannot show](../packages/galerkin/cohesive_zone2d.md#a-crack-that-the-mesh-cannot-show)): Check: U2 told where the true ratio is below 0.7, 2D; Threshold: none; Measured: 1 of 23: **registered, not met**
  - **Cause:** "Such arms are too stiff: in U2, at the same displacement the force was 42 % and the ratio 1.8 times too large"
  - **Next action:** "refine the arms before reading a ratio between 1 and 2"
  - **Impact:** Cohesive-zone delamination of planar elastic bodies: not established: "U2 told where the true ratio is below 0.7, 2D"
- **Item** ([A crack that the mesh cannot show](../packages/galerkin/cohesive_zone2d.md#a-crack-that-the-mesh-cannot-show)): Check: M2 two cracks, told where the true ratio is below 0.7, 2D; Threshold: none; Measured: 1 of 16: **registered, not met**
  - **Cause:** "The false alarm of M2 has 1.1 triangles through each arm, that of U2 1.8. Such arms are too stiff"
  - **Next action:** "refine the arms before reading a ratio between 1 and 2"
  - **Impact:** Cohesive-zone delamination of planar elastic bodies: not established: "M2 two cracks, told where the true ratio is below 0.7, 2D"

### [cohesive_zone3d.md](../packages/galerkin/cohesive_zone3d.md)

- **Item** ([Double cantilever beam and end-notched flexure](../packages/galerkin/cohesive_zone3d.md#double-cantilever-beam-and-end-notched-flexure)): Criterion: D1 DCB first-step compliance against fracture mechanics, meshes A, B; Registered: ≤ 2 %, 1 % if undamaged; Result: the first step already damages 10 and 32 elements ahead of the crack; Verdict: registered, not decidable
  - **Cause:** "the first step already damages 10 and 32 elements ahead of the crack"
  - **Next action:** not documented
  - **Impact:** Cohesive-zone delamination of 3D elastic bodies: not established: "D1 DCB first-step compliance against fracture mechanics, meshes A, B"
- **Item** ([Double cantilever beam and end-notched flexure](../packages/galerkin/cohesive_zone3d.md#double-cantilever-beam-and-end-notched-flexure)): Criterion: D5 bow of the front between mid-width and 0.8 of the half width, mesh B, ν = 0.3, at three crack lengths, over the reference's 0.53–0.58 mm; Registered: [0.7, 1.3]; Result: 1.35 at each; Verdict: registered, not met
  - **Cause:** "compares the mean over a strip of the interface with the reference at a point"
  - **Next action:** not documented
  - **Impact:** Cohesive-zone delamination of 3D elastic bodies: not established: "D5 bow of the front between mid-width and 0.8 of the half width"
- **Item** ([Double cantilever beam and end-notched flexure](../packages/galerkin/cohesive_zone3d.md#double-cantilever-beam-and-end-notched-flexure)): Criterion: N1 ENF first-step compliance, meshes A, C; Registered: ≤ 1.5 %, 3 % if undamaged; Result: the first step already damages 20 and 6 elements; Verdict: registered, not decidable
  - **Cause:** "the first step already damages 20 and 6 elements"
  - **Next action:** not documented
  - **Impact:** Cohesive-zone delamination of 3D elastic bodies: not established: "N1 ENF first-step compliance, meshes A, C"
- **Item** ([Double cantilever beam and end-notched flexure](../packages/galerkin/cohesive_zone3d.md#double-cantilever-beam-and-end-notched-flexure)): Criterion: E1 the same, ENF mesh A; Registered: ≤ 0.5 %; Result: 0.53 %; Verdict: registered, not met
  - **Cause:** "most of it comes from the large steps before the crack grows"
  - **Next action:** "Begin with a step that stays elastic and take small steps until the crack grows when you need the work."
  - **Impact:** Cohesive-zone delamination of 3D elastic bodies: not established: "E1 the same, ENF mesh A"
- **Item** ([Double cantilever beam and end-notched flexure](../packages/galerkin/cohesive_zone3d.md#double-cantilever-beam-and-end-notched-flexure)): Criterion: E4 the same at 0.05 mm with a law that does not depend on the mode mixity; Registered: ≤ 0.5 %; Result: 0.61 %; Verdict: registered, not met
  - **Cause:** "most of it comes from the large steps before the crack grows"
  - **Next action:** "Begin with a step that stays elastic and take small steps until the crack grows when you need the work."
  - **Impact:** Cohesive-zone delamination of 3D elastic bodies: not established: "E4 the same at 0.05 mm with a law that does not depend on the mode mixity"
- **Item** ([Size and time](../packages/galerkin/cohesive_zone3d.md#size-and-time)): T2 (registered: reusing a factorization must leave load and damage within 1e-8) was measured and not adopted. GMRES preconditioned by an earlier factorization needed 54 factorizations instead of 148 on mesh B and 17 min instead of 27, but 1.8 GB instead of 1.1, and changed the damage by up to 2.6e-8 (registered, not met); on mesh A it saved no time.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Cohesive-zone delamination of 3D elastic bodies: not established: "reusing a factorization must leave load and damage within 1e-8"

### [compressible_flow.md](../packages/galerkin/compressible_flow.md)

- **Item** ([Axisymmetric flow](../packages/galerkin/compressible_flow.md#axisymmetric-flow)): Id: R2; Case: Conical nozzle (inlet radius 0.15 m, throat 0.10 m with a 0.10 m arc, exit 0.15 m), p0 5 bar, T0 300 K, a supersonic exit, started at 0.9 p0 at rest, marched to 6.80 ms; h 10 and 5 mm; Measured: mass flow +22.4 % and +16.3 % of the choked value; exit Mach number 0.54 and 0.49 against 2.33; Verdict: **registered, not met**: the run ends during the start-up (below)
  - **Cause:** "the run ends during the start-up"
  - **Next action:** "Start from a low pressure"
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "mass flow +22.4 % and +16.3 %"
- **Item** ([Axisymmetric flow](../packages/galerkin/compressible_flow.md#axisymmetric-flow)): Id: R2b; Case: After the start-up (20.4 ms): a nozzle with a throat of 0.09 m and an exit of 0.13 m (not run before), h 10 and 5 mm; Measured: mass flow +0.05 % and −0.38 %; exit Mach number −0.96 % and −0.46 % (2.245 from the area–Mach relation); settled; Verdict: within 2 %: met; the two meshes' exit Mach numbers differ by 0.51 % against 0.5 %: **registered, not met**
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "the two meshes' exit Mach numbers differ by 0.51 %"
- **Item** ([Axisymmetric flow](../packages/galerkin/compressible_flow.md#axisymmetric-flow)): Id: R3; Case: Taylor–Maccoll cones at Mach 2 and 3, 15° and 20°, R_base/20 and /40; Measured: at /40: shock angle −0.13° to +0.11°, cone pressure −0.45 % to −0.98 %; Verdict: met but for one clause: at Mach 3, 15° the shock-angle error grows from 0.097° to 0.114° with refinement (**registered, not met**)
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "the shock-angle error grows from 0.097° to 0.114°"
- **Item** ([Axisymmetric flow](../packages/galerkin/compressible_flow.md#axisymmetric-flow)): Id: R4; Case: A sphere at 10 bar in 1 bar, centred on the axis, h 5 mm, against a 1D spherical solution; Measured: density L1 2.27 % (along the axis), 0.85 % (45°), 0.87 % (radius); shock radius within 2 h; spread between the directions 2.40 %; Verdict: per direction met; **the spread registered, not met (2 % limit)**
  - **Cause:** "the axis analogue of wall heating"
  - **Next action:** not documented
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "spread between the directions 2.40 %"
- **Item** ([Axisymmetric flow](../packages/galerkin/compressible_flow.md#axisymmetric-flow)): Id: A1; Criterion: every wrong blunt run warned, over the first runs that give 6 wrong ones (M 2.4–4.5, face radius 0.08–0.12 m, h 21–42 mm); Measured: 6 wrong in 9 runs. Warned: −22 %, −14 %, −27 %. **Not warned:** −9.3 % (M 4.5, 33 mm), −7.3 % (M 3.8, 0.08 m, 28 mm), −5.6 % (M 3.6, 21 mm). A 10th run, queued early and not counted: −7.5 %, not warned; Verdict: **registered, not met**
  - **Cause:** "they missed coarse faces"
  - **Next action:** not documented
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "−9.3 % (M 4.5, 33 mm)"
- **Item** ([Axisymmetric flow](../packages/galerkin/compressible_flow.md#axisymmetric-flow)): Id: A2; Criterion: no warning on at least 10 correct runs, 5 of them planar; Measured: 3 correct runs, all quiet: the nozzle example (mass flow −0.86 %), a planar nozzle at a 3.5 bar back pressure (−0.89 %), a blunt face at M 4 and 13 mm (−0.36 %). The rest were not within 1 %: the cone example −6.8 % next to its tip; blunt faces −1.2 to −2.1 %; two planar steps whose inflow the step chokes (W-INFLOW-SHOCKED). Two planar wedges, measured again after a fault in the measuring script was fixed (the solve unchanged): +2.3 % and −13.4 % at their worst wall cell; Verdict: **registered, not met** (too few correct runs)
  - **Cause:** "The rest were not within 1 %"
  - **Next action:** not documented
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "3 correct runs, all quiet"
- **Item** ([Axisymmetric flow](../packages/galerkin/compressible_flow.md#axisymmetric-flow)): Id: A3; Criterion: each warned run, rerun at the advised size: within 5 % or warned again; Measured: M 3.5 at 9.2 mm −8.0 % and M 2.8 at 12 mm −10.5 %, each warned only with W-NOT-STEADY; the 0.09 m face at 10.8 mm −18 %, warned again (5.4 mm advised; at 5.4 mm −16.7 %, warned again, 2.7 mm advised); planar M 4 at 7 mm −2.3 %; Verdict: **registered, not met**: two reruns are more than 5 % off and carry only W-NOT-STEADY
  - **Cause:** "the bubble stayed at h 10.8 and 5.4 mm"
  - **Next action:** not documented
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "M 3.5 at 9.2 mm −8.0 %"
- **Item** ([Axisymmetric flow](../packages/galerkin/compressible_flow.md#axisymmetric-flow)): Id: A4; Criterion: a second branch: a shock layer thinner than 4 of the face's elements is warned; 20 new faces (12 axisymmetric, 8 planar); Measured: 14 wrong runs: 8 warned by W-STAGNATION-LOW (3 of them by the layer branch), 4 by other codes only (W-NOT-STEADY, W-EXTRAPOLATED-INFLOW), **2 by nothing** (M 3.7, 0.12 m, 22 mm: −7.1 %, layer 4.2 elements; planar M 3.6, 0.08 m, 28 mm: −7.5 %, 5.0 elements). The one correct run (+0.6 %) was warned by the layer branch. The 4 layer-warned runs rerun at the stand-off over 5: −0.6 %, +4.1 %, −3.8 % (warned again), −13 % (warned again, bubble); Verdict: **registered, not met** (2 silent wrong runs); the reruns met
  - **Cause:** "they missed coarse faces"
  - **Next action:** not documented
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "2 by nothing"
- **Item** ([Axisymmetric flow](../packages/galerkin/compressible_flow.md#axisymmetric-flow)): Id: A5; Criterion: the stagnation point against the pitot pressure (±3 %, the slowest head-on cell and the axis cell); 20 new blunt faces and 8 out-of-scope bodies; Measured: 12 wrong runs, 12 warned. 1 correct run (quiet), 3 were asked. Of the 8 out-of-scope bodies, a face behind a front disc was warned (−70 %; its upstream line passed beside the disc); cones, wedges, a spike, a cone–flare and a subsonic stream stayed quiet; Verdict: wrong runs met; **registered, not met** (a false warning; too few correct runs)
  - **Cause:** "its upstream line passed beside the disc"
  - **Next action:** not documented
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "1 correct run (quiet), 3 were asked"
- **Item** ([Axisymmetric flow](../packages/galerkin/compressible_flow.md#axisymmetric-flow)): Id: C1; Criterion: a short nozzle with a shock in its diverging part runs (the example nozzle, a subsonic outflow at 2.7–3.6 bar, h 22 and 28 mm); Measured: 6 of 8 stop with E-SOLVE-STOPPED (the flow breaks up after gas entered through the outlet); 3.4 bar at 22 mm and 3.6 bar at 28 mm run (mass flow −0.85 %, −0.86 %); Verdict: **registered, not met**: not fixed (a reservoir state for the entering gas changed 19 stored planar solves and stopped 6 that had run)
  - **Cause:** "not fixed (a reservoir state for the entering gas changed 19 stored planar solves and stopped 6 that had run)"
  - **Next action:** not documented
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "6 of 8 stop with E-SOLVE-STOPPED"
- **Item** ([Axisymmetric flow](../packages/galerkin/compressible_flow.md#axisymmetric-flow)): Id: C3; Criterion: a straight pipe of 0.9 m (6 exit radii) after the exit gives an answer at 2.8, 3.2 and 3.6 bar (h 28 mm); Measured: 3.6 bar steady, mass flow −0.93 %; 2.8 and 3.2 bar stop (at 52 and 36 ms); Verdict: **registered, not met**: the words do not advise it
  - **Cause:** "A 0.9 m pipe after the exit helped at"
  - **Next action:** not documented
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "2.8 and 3.2 bar stop"
- **Item** ([Axisymmetric flow](../packages/galerkin/compressible_flow.md#axisymmetric-flow)): Id: B2; Criterion: no warning on at least 10 correct runs whose side the shock does not reach; Measured: 7 such runs (six cones with the side moved out, the cone example), all quiet; Verdict: **registered, not met** (7 runs, not 10)
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "7 such runs"
- **Item** ([Validation](../packages/galerkin/compressible_flow.md#validation)): Id: K1; Case: Quirk's odd–even test: Mach-6 shock down a channel of 200 × 20 split squares, centreline nodes moved by ±1e-6 h; Gate: with the remedy, max \|v\| / shock speed ≤ 1e-3; Measured: **0.244 with the remedy (0.078 with pure HLLC): registered, not met**
  - **Cause:** "On structured split-square triangles the moving Mach-6 shock drives a transverse velocity of its own near the walls"
  - **Next action:** not documented
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "with the remedy, max \|v\| / shock speed ≤ 1e-3"
- **Item** ([Validation](../packages/galerkin/compressible_flow.md#validation)): Id: X1; Case: Lax–Liu configuration 3 against stored Clawpack 5.15.0 values (HLLE, 1200 × 1200), our n = 50, 100, 200 split squares; Gate: L1 rel(ρ) difference at n = 200 ≤ 3.0e-2; decreasing over the ladder; Measured: **6.9e-2, 6.4e-2, 6.3e-2 (decreasing): registered, not met**
  - **Cause:** "On split squares the boundary triangle's average sits h/3 along the wall from the triangle that would be across the edge, so an extrapolated ghost is not exact for a flow uniform along the inward normal"
  - **Next action:** "Prescribe the state (`SupersonicInflow`) where gas enters."
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "L1 rel(ρ) difference at n = 200 ≤ 3.0e-2"
- **Item** ([Validation](../packages/galerkin/compressible_flow.md#validation)): Id: O3; Case: The backflow warning on the ducts of O1 at 8 and 8.5, and on a backward-facing step whose vortex reaches the outflow (the outflow 1.0 step lengths behind it); Gate: quiet on the ducts below the limit and given on the step: a share of entering gas that separates them; Measured: the duct at 8 warned: 238 edge-stages, all while the shock settles (40 × 4), an entering share of 0.0183 of the outflow (80 × 8); at 8.5 a share of 0.187 (gas entering until 0.079 s); the step 0.0038, its answer 10.8 % apart between a short and a long duct. **Registered, not met**: no share separates them; the warning is kept for any entering gas, and its words say that the answer depends on that gas
  - **Cause:** "no share separates them"
  - **Next action:** "the warning is kept for any entering gas, and its words say that the answer depends on that gas"
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "quiet on the ducts below the limit and given on the step: a share of entering gas that separates them"
- **Item** ([Validation](../packages/galerkin/compressible_flow.md#validation)): **K1, not met.** On structured split-square triangles the moving Mach-6 shock drives a transverse velocity of its own near the walls (the front runs ahead along the top wall, where the diagonals meet it), so the registered measure does not isolate the odd–even instability it was meant to catch. First-order HLLE gives 0.075–0.09 at nx = 100 too. *Post hoc*: the same runs without the ±1e-6 h perturbation differ from the perturbed ones by at most 2.8e-7 of the shock speed with the remedy and 9.2e-8 without, so the perturbation does not grow; the tests assert that (≤ 1e-5) as a regression guard. The hybrid flux makes the wall effect larger (0.244 against 0.078), not smaller.
  - **Cause:** "On structured split-square triangles the moving Mach-6 shock drives a transverse velocity of its own near the walls"
  - **Next action:** not documented
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "the registered measure does not isolate the odd–even instability it was meant to catch"
- **Item** ([Validation](../packages/galerkin/compressible_flow.md#validation)): **X1, not met.** The cause was found *post hoc*. Clawpack's own solution is converged to 0.55 % (its 400 × 400 run against the stored 1200 × 1200 one), and our HLLE flux gives the same difference as HLLC (6.1e-2 at n = 200). The difference sits where gas enters through the extrapolated left and bottom sides: across y = 0.5 at x = 0.1 the exact solution is a single shock at y ≈ 0.38 (Clawpack has it), while ours has a smeared plateau over y = 0.28–0.64. On split squares the boundary triangle's average sits h/3 along the wall from the triangle that would be across the edge, so an extrapolated ghost is not exact for a flow uniform along the inward normal (on a Cartesian grid it is), and where the inflow is supersonic the flux is that ghost's. A 1D problem in y with extrapolated sides goes 2D (a spread of 2.1 across x) at first order too; with periodic sides it stays 1D to 1e-14. On the domain [−0.5, 1.5]², whose sides are too far for that disturbance to reach the unit square by t = 0.3, the difference inside [0, 1]² is 1.6e-2 (n = 50) and 8.0e-3 (n = 100). Neither a tangentially reconstructed nor a fully reconstructed ghost helped (the latter is unstable). Prescribe the state (`SupersonicInflow`) where gas enters.
  - **Cause:** "On split squares the boundary triangle's average sits h/3 along the wall from the triangle that would be across the edge, so an extrapolated ghost is not exact for a flow uniform along the inward normal"
  - **Next action:** "Prescribe the state (`SupersonicInflow`) where gas enters."
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "The difference sits where gas enters through the extrapolated left and bottom sides"
- **Item** ([Viscous validation (stage 2)](../packages/galerkin/compressible_flow.md#viscous-validation-stage-2)): Id: N2; Case: Couette flow with viscous heating (M 0.5 on the wall sound speed), both plates isothermal, ny = 8, 16, 32; started from the exact solution and marched to t = 5, about 3 % of the viscous time H²/ν (so it checks that the discrete steady state stays near the exact one, not the approach to it); Gate: u, T within 1e-3 at ny = 32; order ≥ 1.8; wall heat flux within 1 %; Measured: T 8.6e-3, 1.8e-3, 4.4e-4 of the rise (orders 2.22, 2.06); heat 2.1e-4; u 3e-5 at every level (the exact u is linear, so its order is not decidable): met
  - **Cause:** "the exact u is linear, so its order is not decidable"
  - **Next action:** not documented
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "u 3e-5 at every level"
- **Item** ([Viscous validation (stage 2)](../packages/galerkin/compressible_flow.md#viscous-validation-stage-2)): Id: N4; Case: Flat plate, M 0.2, Re_L 1e4, adiabatic, constant μ, k; plate from x = 0 to the outlet at x = L; dy_wall 8e-3, 4e-3, 2e-3 L (aspect ratio 10); Gate: c_f √Re_x within 3 % over 0.4 ≤ x/L ≤ 0.8 at the finest level, errors falling (0.2–0.4 reported); Measured: **4.9 %, 2.8 %, 3.1 % (0.2–0.8: 8.8 %, 4.3 %, 3.1 %): registered, not met**
  - **Cause:** "the registered plate runs to the outlet"
  - **Next action:** "Keep the outlet behind the wall you measure."
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "c_f √Re_x within 3 % over 0.4 ≤ x/L ≤ 0.8 at the finest level, errors falling"
- **Item** ([Viscous validation (stage 2)](../packages/galerkin/compressible_flow.md#viscous-validation-stage-2)): Id: N5; Case: Flat plates, M 2 and 5, Re_L 1e5, Sutherland, Pr 0.72, adiabatic and isothermal (T_w = T∞); dy_wall 4e-3, 2e-3, 1e-3 L; Gate: over 0.2–0.8 at the finest level, errors falling: c_f √Re_x within 3 %; adiabatic wall temperature within 1 %; isothermal Stanton √Re_x within 5 %; Measured: **c_f 7.9 % (M 2 adiabatic), 8.2 % (M 2 isothermal), 11.5 % (M 5 adiabatic), 8.7 % (M 5 isothermal); Stanton 7.0 % and 7.4 %: registered, not met.** Wall temperature: M 2 4.0 %, 3.1 %, 0.84 %: met; M 5 4.5 %, 1.3 %, 1.06 %: **registered, not met**
  - **Cause:** "the registered plate runs to the outlet"
  - **Next action:** "Put the outlet at least 0.8 of the measured length behind the last point you measure."
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "c_f √Re_x within 3 %; adiabatic wall temperature within 1 %; isothermal Stanton √Re_x within 5 %"
- **Item** ([Viscous validation (stage 2)](../packages/galerkin/compressible_flow.md#viscous-validation-stage-2)): Id: N6; Case: Cylinder, Re 20, M 0.1, against `galerkin.navier_stokes` on the same mesh (wall cell 0.1 D, 2,249 triangles), t = 40 D/U; Gate: C_D within 2 %, recirculation length within 3 %; Measured: **C_D 1.969 against 2.307 (−14.6 %), L_r 0.775 D against 0.901 D (−14.0 %): registered, not met**
  - **Cause:** "an inlet that fixes the totals is not the same flow as one that fixes the velocity"
  - **Next action:** "For drag at low Mach numbers, prescribe the same inflow in both models"
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "C_D within 2 %, recirculation length within 3 %"
- **Item** ([Viscous validation (stage 2)](../packages/galerkin/compressible_flow.md#viscous-validation-stage-2)): Id: N11; Case: Injected defects: (a) edge-normal correction dropped; (b) viscous work missing; (c) k with Pr inverted; (d) wall velocity not mirrored; Gate: each detected by N0–N3; Measured: Couette T error at ny = 8 (baseline 8.2e-3): (a) 4.5e-2, (b) 0.113, (c) 0.204, (d) 3.3e-2 (seen through T, not u): all detected. After the review's wall-flux change (below), (d) leaves the T error at 8.36e-3 against 8.23e-3: **(d) registered, not met**. After the edge-normal fix (below): baseline 8.62e-3; (a) 4.5e-2, (b) 0.112, (c) 0.203, (d) 8.75e-3
  - **Cause:** "(d) leaves the T error at 8.36e-3 against 8.23e-3"
  - **Next action:** not documented
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "(d) registered, not met"
- **Item** ([Viscous validation (stage 2)](../packages/galerkin/compressible_flow.md#viscous-validation-stage-2)): Id: N12; Case: Cylinder, Re 40, on N6's mesh: C_D at M 0.2 and 0.1, extrapolated in M² to M → 0, against `galerkin.navier_stokes` (amendment 2); Gate: within 2 %; Measured: **1.5259 and 1.5196, so 1.5175 at M → 0, against 1.7013 (−10.8 %): registered, not met.** L_r 1.947 D against 1.983 D (−1.8 %, reported)
  - **Cause:** "an inlet that fixes the totals is not the same flow as one that fixes the velocity"
  - **Next action:** "For drag at low Mach numbers, prescribe the same inflow in both models"
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "within 2 %"
- **Item** ([Viscous validation (stage 2)](../packages/galerkin/compressible_flow.md#viscous-validation-stage-2)): **N4 and N5, not met.** The cause was found *post hoc*: the registered plate runs to the outlet. With the plate continued to x = 1.6 L (Re_L and the windows unchanged) the errors fall with the mesh and, at the finest level, are:
  - **Cause:** "the registered plate runs to the outlet"
  - **Next action:** "Keep the outlet behind the wall you measure."
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "The cause was found *post hoc*: the registered plate runs to the outlet."
- **Item** ([Viscous validation (stage 2)](../packages/galerkin/compressible_flow.md#viscous-validation-stage-2)): **N6 and N12, not met: mostly the inlet.** The compressible `SubsonicInflow` holds the free stream's total pressure and temperature, and with the cylinder's blockage its inlet speed falls to 0.88–0.95 U, while the incompressible run prescribes U. Given the compressible run's inlet profile, the incompressible engine gives the following:
  - **Cause:** "an inlet that fixes the totals is not the same flow as one that fixes the velocity"
  - **Next action:** "For drag at low Mach numbers, prescribe the same inflow in both models"
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "The compressible `SubsonicInflow` holds the free stream's total pressure"
- **Item** ([Velocity inlet validation](../packages/galerkin/compressible_flow.md#velocity-inlet-validation)): Id: VI4; Case: Re 40 cylinder, mesh A (wall cell 0.1 D, 2,249 triangles), M 0.2 and 0.1, t = 40 D/U, both forms; the verdict with the velocity form (amendments 1 and 2); Gate: X(0) = (4 X(0.1) − X(0.2))/3: C_D within 2 % of 1.7013; L_r within 3 % of 1.983 D; Measured: **C_D 1.8036 and 1.9256, so 1.9663 (+15.6 %): registered, not met.** L_r 2.089 and 2.047 D (+5.3 % and +3.2 % at each M), so 2.034 D at M → 0 (+2.5 %): met; the extrapolation of values at one instant of an oscillation of ±10 % does not measure the scheme (below) Reported below: the fluctuation, the mass-flux form, the time mean
  - **Cause:** "With the velocity inlet (+1) and the pressure outlet (−1) the box rings"
  - **Next action:** not documented
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "C_D 1.8036 and 1.9256, so 1.9663 (+15.6 %): registered, not met."
- **Item** ([Velocity inlet validation](../packages/galerkin/compressible_flow.md#velocity-inlet-validation)): Id: VI8; Case: Injected defects: (a) J+ sign flipped; (b) the temperature ignored; (c) the tangential velocity dropped; (d) the given T used for c*; (e) the direction check removed; Gate: each detected by its named gate; Measured: (a) VI2 R −0.84; (b) VI3 T error 0.091; (d) the ghost check fails; (e) the outward velocity runs: detected. **(c) registered, not met: VI1 does not see it** (deviation 1.0e-15), because its stream runs along its channel, normal to the inlet, with no tangential part. Post hoc: a free stream at 30° across the inlet with periodic sides sees it (0.26; 2.5e-16 without the defect)
  - **Cause:** "because its stream runs along its channel, normal to the inlet, with no tangential part"
  - **Next action:** not documented
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "(c) registered, not met: VI1 does not see it"
- **Item** ([Velocity inlet validation](../packages/galerkin/compressible_flow.md#velocity-inlet-validation)): **VI4, not met: the resonator.** The judged mesh is mesh A (amendment 2: on mesh B neither Mach number fits 30 minutes, 0.0253 and 0.0268 s per step alone, 2,290 and 3,320 s predicted to t = 40). The four mesh A runs took 591, 890, 636 and 920 s (the first three beside test runs, load about 2; the fourth alone). What they show:
  - **Cause:** "With the velocity inlet (+1) and the pressure outlet (−1) the box rings"
  - **Next action:** not documented
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "VI4, not met: the resonator."
- **Item** ([Velocity inlet validation](../packages/galerkin/compressible_flow.md#velocity-inlet-validation)): Id: VI4m; Case: VI4's case (mesh A, velocity form, M 0.2 and 0.1), to t = 80 D/U; the mean of C_D and L_r over the last 20 D/U, outputs every 0.2 D/U, extrapolated in M² (amendment 3; not a replacement for VI4); Gate: C_D within 2 % of 1.7013; L_r within 3 % of 1.983 D; Measured: **C_D 1.8318 and 1.8029, so 1.7933 (+5.4 %); L_r 2.147 and 2.105 D, so 2.091 D (+5.5 %): registered, not met.** Predicted: C_D about +5.8 %, not met; L_r +2–3 %, met (wrong). 1,080 and 1,423 s; the first run had test runs beside it for 8 minutes
  - **Cause:** "the error of the mean is mostly the mesh"
  - **Next action:** "a relaxed pressure outlet is the next registration (before any code)"
  - **Impact:** 2D compressible flow: the Euler and Navier–Stokes equations of an ideal gas: not established: "so 1.7933 (+5.4 %)"

### [conjugate_heat.md](../packages/galerkin/conjugate_heat.md)

- **Item** ([Validation](../packages/galerkin/conjugate_heat.md#validation)): Case: V2a uniform wall flux between plates, exact quartic profile, `ny = 8, 16, 32`; Criterion: nodal order P1 `>= 1.9`, P2 `>= 2.9`; Nusselt number at mid-length within `1e-3` (P1) / `1e-5` (P2) of 140/17; Measured: P1 none 1.97, P2 none 2.95, P2 SUPG 3.11; Nu `8.0e-4` (P1), `4.2e-6` (P2); **P1 SUPG order 1.22: not met**
  - **Cause:** "The error therefore arises at the outlet flux condition. Why it arises there was not tested."
  - **Next action:** "a documented limit (P1 SUPG with an outlet flux condition loses the order at the outlet, Limits)"
  - **Impact:** 2D steady conjugate heat transfer (advection–diffusion): not established: "V2a uniform wall flux between plates, exact quartic profile, `ny = 8, 16, 32`; Criterion: nodal order P1 `>= 1.9`"
- **Item** ([Validation](../packages/galerkin/conjugate_heat.md#validation)): Case: V2b the same with solid walls (k 200), exact linear solid field; Criterion: as V2a, and the interface error at the same orders; Measured: P1 none 1.94 (interface 2.47), P2 none 2.96 (3.83), P2 SUPG 2.93 (3.91); Nu as V2a; **P1 SUPG 1.22: not met**
  - **Cause:** "The error therefore arises at the outlet flux condition. Why it arises there was not tested."
  - **Next action:** "a documented limit (P1 SUPG with an outlet flux condition loses the order at the outlet, Limits)"
  - **Impact:** 2D steady conjugate heat transfer (advection–diffusion): not established: "P1 SUPG 1.22: not met"
- **Item** ([Validation](../packages/galerkin/conjugate_heat.md#validation)): Case: V2b with the velocity of `solve_navier_stokes` on the fluid (do-nothing outlet); Criterion: temperatures equal those with the exact profile to `1e-8` of the span; Measured: **not met: 1.3e-2**
  - **Cause:** "The deviation from Poiseuille flow is confined to the last two channel heights."
  - **Next action:** "Give a developed channel outlet the traction of the developed flow, not the do-nothing condition"
  - **Impact:** 2D steady conjugate heat transfer (advection–diffusion): not established: "V2b with the velocity of `solve_navier_stokes` on the fluid (do-nothing outlet); Criterion: temperatures equal those with the exact profile to `1e-8` of the span"
- **Item** ([Validation](../packages/galerkin/conjugate_heat.md#validation)): Case: V2c-2 P1 SUPG at Pe 1 to 200, `nx = 4, 8, 20`; Criterion: nodally exact (`<= 1e-9`) and `0 <= T <= 1`; Measured: **not met**: errors `3.1e-5` (Pe 1) to `0.23` (Pe 200); undershoot to `-0.18`
  - **Cause:** "With exact data on the top and bottom, P1 SUPG is nodally exact and bounded at every Péclet number of V2c-2."
  - **Next action:** "a documented limit (P1 SUPG is nodally exact for a 1D layer only away from insulated edges parallel to the flow, Limits)"
  - **Impact:** 2D steady conjugate heat transfer (advection–diffusion): not established: "V2c-2 P1 SUPG at Pe 1 to 200, `nx = 4, 8, 20`; Criterion: nodally exact (`<= 1e-9`) and `0 <= T <= 1`"
- **Item** ([Validation](../packages/galerkin/conjugate_heat.md#validation)): Case: V6 P1 and P2 chip temperature rise on the finest mesh; Criterion: within 1%; Measured: **not met: 1.31%**
  - **Cause:** "P1 converges from below."
  - **Next action:** "a setup change (level 3) for the 1% criterion, met"
  - **Impact:** 2D steady conjugate heat transfer (advection–diffusion): not established: "V6 P1 and P2 chip temperature rise on the finest mesh; Criterion: within 1%"
- **Item** ([Validation](../packages/galerkin/conjugate_heat.md#validation)): **Not met: P1 SUPG order (V2a, V2b).** SUPG on linear elements drops `-k lap T` from its residual. The exact quartic profile has `lap T != 0`, and at cell Péclet numbers near 3 that inconsistency costs an order. With P2, where `lap T` is kept, the order is met.
  - **Cause:** "The error therefore arises at the outlet flux condition. Why it arises there was not tested."
  - **Next action:** "a documented limit (P1 SUPG with an outlet flux condition loses the order at the outlet, Limits)"
  - **Impact:** 2D steady conjugate heat transfer (advection–diffusion): not established: "Not met: P1 SUPG order (V2a, V2b)"
- **Item** ([Validation](../packages/galerkin/conjugate_heat.md#validation)): **Not met: Navier–Stokes velocity equals the exact profile (V2b).** In the symmetric-gradient form of `galerkin.navier_stokes`, the do-nothing outlet condition `sigma n = 0` does not admit Poiseuille flow: the shear `mu du/dy` is not zero there. The flow near the outlet deviates, and the temperatures differ by `1.3e-2` of the span. A post hoc check (added after the results) gives the outlet the traction of Poiseuille flow; the temperatures then agree to `4e-14`.
  - **Cause:** "The deviation from Poiseuille flow is confined to the last two channel heights."
  - **Next action:** "Give a developed channel outlet the traction of the developed flow, not the do-nothing condition"
  - **Impact:** 2D steady conjugate heat transfer (advection–diffusion): not established: "Not met: Navier–Stokes velocity equals the exact profile (V2b)"
- **Item** ([Validation](../packages/galerkin/conjugate_heat.md#validation)): **Not met: P1 SUPG nodally exact (V2c-2).** The registration expected the 1D argument (SUPG with this `tau` is nodally exact in 1D) to carry over. On `rectangle_mesh` it holds in the interior rows, but the rows of the insulated top and bottom edges are one-sided. The field becomes `y`-dependent there, with the largest error at the outflow corners. A polynomial solution in the discrete space is reproduced to `1e-15` with the same insulated edges at any Péclet number, so the scheme is consistent; the deviation belongs to the exponential layer.
  - **Cause:** "With exact data on the top and bottom, P1 SUPG is nodally exact and bounded at every Péclet number of V2c-2."
  - **Next action:** "a documented limit (P1 SUPG is nodally exact for a 1D layer only away from insulated edges parallel to the flow, Limits)"
  - **Impact:** 2D steady conjugate heat transfer (advection–diffusion): not established: "Not met: P1 SUPG nodally exact (V2c-2)"
- **Item** ([Validation](../packages/galerkin/conjugate_heat.md#validation)): **Not met: P1 and P2 within 1% (V6).** The P1 chip temperature rise is still converging from below (ratio 3.8); 1.31% remains on the 0.25 mm mesh.
  - **Cause:** "P1 converges from below."
  - **Next action:** "a setup change (level 3) for the 1% criterion, met"
  - **Impact:** 2D steady conjugate heat transfer (advection–diffusion): not established: "Not met: P1 and P2 within 1% (V6)"
- **Item** ([Causes of the criteria not met](../packages/galerkin/conjugate_heat.md#causes-of-the-criteria-not-met)): Experiment: D1 ratios over levels 1, 2, 3; Rule or criterion: `>= 2` (P1) / `>= 3` (P2) for the chip rise and the outlet bulk temperature; Result: P1 chip 4.5, P2 bulk 6.6: met; **registered, not met: P2 chip rise ratio 2.76** (211.29, 211.91, 212.14 K) **and P1 bulk ratio 0.52**: its differences, `2.3e-12` and `4.5e-12` K, are rounding
  - **Cause:** "why the ratio fell below 3 was not tested"
  - **Next action:** not documented
  - **Impact:** 2D steady conjugate heat transfer (advection–diffusion): not established: "registered, not met: P2 chip rise ratio 2.76"

### [conjugate_heat3d.md](../packages/galerkin/conjugate_heat3d.md)

- **Item** ([Validation](../packages/galerkin/conjugate_heat3d.md#validation)): Case: V2a uniform-flux plates (exact quartic, Nu = 140/17), box cells `(4n, n, 1)`, `n = 4, 8, 16`; Criterion: nodal order P1 none `>= 1.85`, P2 `>= 2.8`; Nu within `2e-3` (P1) / `2e-5` (P2); Measured: **not met**: orders P1 1.10, P2 2.33 (none), 2.52 (SUPG); Nu `3.1e-3` (P1), `1.5e-4` (P2)
  - **Cause:** "Refining the depth with `y` restores the P1 orders of both slabs and the P2 orders of V2a."
  - **Next action:** "a setup change (depth refined with `y`) for the P1 orders, met"
  - **Impact:** 3D steady conjugate heat transfer (advection–diffusion): not established: "V2a uniform-flux plates (exact quartic, Nu = 140/17), box cells `(4n, n, 1)`, `n = 4, 8, 16`; Criterion: nodal order P1 none `>= 1.85`, P2 `>= 2.8`; Nu within `2e-3` (P1) / `2e-5` (P2)"
- **Item** ([Validation](../packages/galerkin/conjugate_heat3d.md#validation)): Case: V2b the same with 0.5 mm solid walls (k 200); Criterion: as V2a, interface error at the same orders; Measured: P2 interface orders 3.37 / 3.57 and Nu `5.6e-7` / `2.1e-7`: met; **not met**: nodal orders P1 0.97, P2 2.69 (none), 2.79 (SUPG); P1 interface 1.72
  - **Cause:** "V2b's P2 nodal order is 2.66 with refined depth and 2.69 with one cell in depth, so the stretched cells do not account for it."
  - **Next action:** "The P2 order of the conjugate slab and the Nusselt numbers are a documented limit at these mesh sizes."
  - **Impact:** 3D steady conjugate heat transfer (advection–diffusion): not established: "V2b the same with 0.5 mm solid walls (k 200); Criterion: as V2a, interface error at the same orders"
- **Item** ([Validation](../packages/galerkin/conjugate_heat3d.md#validation)): Case: V2e the same with 0.25 mm walls, `k_s / k = 1e4`; Criterion: Nu between 3.091 and 3.608 and within 3% of 3.608 (H1); Measured: **not met: 3.736 (+3.6%)**
  - **Cause:** "At 7 mm in the 8 mm duct the bulk gradient is within `0.06%` of the developed value and Nu is within `0.05%` of 3.608."
  - **Next action:** "a setup change (8 mm duct) for clause (ii), met"
  - **Impact:** 3D steady conjugate heat transfer (advection–diffusion): not established: "V2e the same with 0.25 mm walls, `k_s / k = 1e4`; Criterion: Nu between 3.091 and 3.608 and within 3% of 3.608 (H1)"
- **Item** ([Validation](../packages/galerkin/conjugate_heat3d.md#validation)): Case: V3c P2 on the V6 velocity; Criterion: divergence term `<= 1e-3` of the throughput on the finest mesh and shrinking; Measured: **not met (mesh refused, below)**; measured `1.65e-3`, `6.0e-4` on levels 0, 1; V6′ below
  - **Cause:** "the limit was the cause"
  - **Next action:** "a setup change (the GMRES flow), met for the chip ratios and V3c"
  - **Impact:** 3D steady conjugate heat transfer (advection–diffusion): not established: "V3c P2 on the V6 velocity; Criterion: divergence term `<= 1e-3` of the throughput on the finest mesh and shrinking"
- **Item** ([Validation](../packages/galerkin/conjugate_heat3d.md#validation)): Case: V6 heated chip in a duct, Navier–Stokes flow at Re 20, box cells `(16, 4, 4) × 2^l`, `l = 0, 1, 2`; Criterion: chip rise and outlet bulk differences shrink by `>= 2` (P1) / `>= 3` (P2); P1 and P2 chip rise within 2% on `l = 2`; Measured: **not met (mesh refused)**: the `l = 2` flow has 423,328 unknowns, above the 300,000 limit; chip rise P1 84.8, 125.9 K, P2 136.8, 149.5 K on `l = 0, 1`
  - **Cause:** "the limit was the cause"
  - **Next action:** "a setup change (the GMRES flow), met for the chip ratios and V3c"
  - **Impact:** 3D steady conjugate heat transfer (advection–diffusion): not established: "V6 heated chip in a duct, Navier–Stokes flow at Re 20, box cells `(16, 4, 4) × 2^l`, `l = 0, 1, 2`; Criterion: chip rise and outlet bulk differences shrink by `>= 2` (P1) / `>= 3` (P2); P1 and P2 chip rise within 2% on `l = 2`"
- **Item** ([Validation](../packages/galerkin/conjugate_heat3d.md#validation)): Case: V6′ (registered after the V6 refusal, on a geometry not run before): chip 1 mm tall, box cells `(8, 2, 2) × 2^l`, `l = 0, 1, 2`; same criteria; Criterion: as V6, and V3c on `l = 2`; Measured: P1 outlet bulk ratio 11.6: met; V3a, V3b: met; **not met**: chip rise ratio P1 0.53 (64.4, 100.7, 168.9 K), P2 1.33 (127.8, 178.5, 216.7 K); P2 bulk ratio 2.70 (23.77, 26.11, 25.24 K); P1 and P2 chip rise on `l = 2` 22% apart; V3c `2.18e-3` (`1.28e-2`, `4.5e-3`, `2.2e-3`)
  - **Cause:** "Both point the stated way, but the gap stays above the registered 11%."
  - **Next action:** "a documented limit (the chip rise of V6′ is not converged on these meshes)"
  - **Impact:** 3D steady conjugate heat transfer (advection–diffusion): not established: "V6′ (registered after the V6 refusal, on a geometry not run before): chip 1 mm tall, box cells `(8, 2, 2) × 2^l`, `l = 0, 1, 2`; same criteria; Criterion: as V6, and V3c on `l = 2`"
- **Item** ([Validation](../packages/galerkin/conjugate_heat3d.md#validation)): **Not met: the slab orders and Nusselt numbers (V2a, V2b).** The registered slab meshes keep one 1 mm cell in depth while x and y refine, so the Kuhn tetrahedra become more and more stretched and lose the order. Post hoc (not part of the verdict), refining the depth with y (`dz = dy`) gives P1 1.98 and P2 2.85 on V2a. The interface orders of the P2 conjugate slab and its Nusselt number are met.
  - **Cause:** "V2b's P2 nodal order is 2.66 with refined depth and 2.69 with one cell in depth, so the stretched cells do not account for it."
  - **Next action:** "The P2 order of the conjugate slab and the Nusselt numbers are a documented limit at these mesh sizes."
  - **Impact:** 3D steady conjugate heat transfer (advection–diffusion): not established: "Not met: the slab orders and Nusselt numbers (V2a, V2b)"
- **Item** ([Validation](../packages/galerkin/conjugate_heat3d.md#validation)): **Not met: the conjugate duct (V2e).** The peripheral wall temperature is uniform to `1e-3` K, as H1 assumes, but the registered 4 mm duct is not thermally developed with walls this conductive: Nu falls along it (5.31, 4.03, 3.74 at 1, 2, 3 mm) and the bulk gradient is 9511 K/m against 10,000 K/m developed. Post hoc, an 8 mm duct gives `+0.38%` at 5 mm and `+0.05%` at 7 mm. An independent finite-difference solve of the fully developed cross-section gives `Nu_H1 = 3.6079`, confirming the reference and the Nusselt definition.
  - **Cause:** "At 7 mm in the 8 mm duct the bulk gradient is within `0.06%` of the developed value and Nu is within `0.05%` of 3.608."
  - **Next action:** "a setup change (8 mm duct) for clause (ii), met"
  - **Impact:** 3D steady conjugate heat transfer (advection–diffusion): not established: "Not met: the conjugate duct (V2e)"
- **Item** ([Validation](../packages/galerkin/conjugate_heat3d.md#validation)): **Not met: V6 and V3c (mesh refused), and V6′.** As registered, the refused V6 is recorded and not replaced. V6′ was registered afterwards on a geometry nobody had run (a 1 mm chip, so that its faces lie on cell faces at every level of the coarser cells; the original V6 levels 0 and 1 had already been measured and are the cells of V6′'s levels 1 and 2 for the 0.5 mm chip). On it the outlet bulk temperature agrees with the energy balance (about 24 K for 4 W over `rho_c U_m A` = 0.167 W/K), but the chip temperature rise is still far from converged on cells of 0.25 mm: it depends on the thermal boundary layer in the water, which these meshes do not resolve.
  - **Cause:** "the limit was the cause"
  - **Next action:** "a setup change (the GMRES flow), met for the chip ratios and V3c"
  - **Impact:** 3D steady conjugate heat transfer (advection–diffusion): not established: "the chip temperature rise is still far from converged on cells of 0.25 mm"
- **Item** ([Causes of the criteria not met](../packages/galerkin/conjugate_heat3d.md#causes-of-the-criteria-not-met)): Experiment: E1 V2a on box cells `(4n, n, n)`, `n = 4, 8, 16` (re-registered with the result known); Rule or criterion: nodal order P1 none `>= 1.85`, P2 `>= 2.8`; Nu within `2e-3` (P1) / `2e-5` (P2); Result: orders P1 1.99, P2 2.88 (none), 3.15 (SUPG): met; **registered, not met: Nu `3.2e-3` (P1), `3.4e-5` / `3.2e-5` (P2)**
  - **Cause:** "The Nusselt numbers converge at second order (P1 `5.3e-2`, `1.3e-2`, `3.2e-3` on V2a) but are still above the bound at `n = 16`."
  - **Next action:** "The P2 order of the conjugate slab and the Nusselt numbers are a documented limit at these mesh sizes."
  - **Impact:** 3D steady conjugate heat transfer (advection–diffusion): not established: "registered, not met: Nu `3.2e-3` (P1), `3.4e-5` / `3.2e-5` (P2)"
- **Item** ([Causes of the criteria not met](../packages/galerkin/conjugate_heat3d.md#causes-of-the-criteria-not-met)): Experiment: E1 V2b on the same cells; Rule or criterion: as V2a, and the interface error at the same orders; Result: P1 2.02 (interface 2.46), Nu P2 `3.7e-7`: met; **registered, not met: P2 nodal order 2.66 (none); Nu P1 `3.2e-3`**; P2 SUPG at `n = 16` not evaluated (the LU ran out of a 13 GiB limit; `n = 4, 8` give 2.21, interface 3.59)
  - **Cause:** "V2b's P2 nodal order is 2.66 with refined depth and 2.69 with one cell in depth, so the stretched cells do not account for it."
  - **Next action:** "The P2 order of the conjugate slab and the Nusselt numbers are a documented limit at these mesh sizes."
  - **Impact:** 3D steady conjugate heat transfer (advection–diffusion): not established: "registered, not met: P2 nodal order 2.66 (none); Nu P1 `3.2e-3`"
- **Item** ([Causes of the criteria not met](../packages/galerkin/conjugate_heat3d.md#causes-of-the-criteria-not-met)): Experiment: F1 V2e with an 8 mm duct, P2 on cells `(32, 8)` (re-registered with the result known); Rule or criterion: Nu at 7 mm: (i) between 3.091 and 3.608; (ii) within 3% of 3.608; Result: 3.6096 (none), 3.6097 (SUPG): (ii) met; **registered, not met: clause (i), `+0.044%` above 3.608**, as written before the run
  - **Cause:** "Whether a conjugate duct's Nu can exceed the H1 value at this wall conductivity was not tested."
  - **Next action:** "Clause (i)'s upper bound is a separate question, recorded here."
  - **Impact:** 3D steady conjugate heat transfer (advection–diffusion): not established: "registered, not met: clause (i), `+0.044%` above 3.608"
- **Item** ([Causes of the criteria not met](../packages/galerkin/conjugate_heat3d.md#causes-of-the-criteria-not-met)): Experiment: G1 V6 on `l = 0, 1, 2` with the flow of `solve_navier_stokes_3d(..., solver="gmres")`; Rule or criterion: chip rise and outlet bulk differences shrink by `>= 2` (P1) / `>= 3` (P2); Result: chip P1 84.8, 125.9, 145.5 K (2.10), P2 136.8, 149.5, 151.3 K (6.9), bulk P1 11.32, 11.91, 11.96 K (12.9): met; **registered, not met: P2 bulk ratio 0.17** (12.33, 12.28, 12.02 K)
  - **Cause:** "P1's bulk follows the energy balance, so the P2 bulk's differences mix two contributions of opposite sign"
  - **Next action:** not documented
  - **Impact:** 3D steady conjugate heat transfer (advection–diffusion): not established: "registered, not met: P2 bulk ratio 0.17"
- **Item** ([Causes of the criteria not met](../packages/galerkin/conjugate_heat3d.md#causes-of-the-criteria-not-met)): Experiment: G1, the 2% criterion; Rule or criterion: P1 and P2 chip rise within 2% on `l = 2`; Result: **registered, not met: `3.85%`**
  - **Cause:** "The P1 chip rise converges from below (ratio 2.10)"
  - **Next action:** not documented
  - **Impact:** 3D steady conjugate heat transfer (advection–diffusion): not established: "registered, not met: `3.85%`"

### [contact2d.md](../packages/galerkin/contact2d.md)

- **Item** ([Validation of friction](../packages/galerkin/contact2d.md#validation-of-friction)): Criterion: Stick half-width; Registered: within 1.5 h at k ≥ 1, steps 2–4; Result: **registered, not met**: 1.63 h at k = 4, step 3; all others ≤ 1.31 h
  - **Cause:** "With the upper mesh matching the lower one, the stick half-width error at k = 4, step 3 falls from 1.63 h to 0.63 h."
  - **Next action:** not documented
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "Stick half-width; Registered: within 1.5 h at k ≥ 1, steps 2–4"
- **Item** ([Validation of friction](../packages/galerkin/contact2d.md#validation-of-friction)): Criterion: Tangential traction L2 order, last two pairs; Registered: ≥ 0.85, steps 2–4; Result: **registered, not met**: step 2 0.794 / 0.235, step 3 1.277 / 0.394, step 4 1.221 / 0.724
  - **Cause:** "The exact traction there is zero, but on these nonmatching meshes the stuck nodes carry a spurious friction traction."
  - **Next action:** not documented
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "Tangential traction L2 order, last two pairs; Registered: ≥ 0.85, steps 2–4"
- **Item** ([Validation of the dual multipliers](../packages/galerkin/contact2d.md#validation-of-the-dual-multipliers)): Check: M2 tangential traction L2 order, last two pairs; Registered: ≥ 0.85, steps 2–4; Result: **registered, not met**: step 2 1.005 / 0.619, step 3 0.633 / 1.233, step 4 1.134 / 1.110
  - **Cause:** "The stick–slip boundary falls between nodes and moves by a node from one level to the next, which makes the observed orders uneven"
  - **Next action:** not documented
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "M2 tangential traction L2 order, last two pairs; Registered: ≥ 0.85, steps 2–4"
- **Item** ([Validation of the dual multipliers](../packages/galerkin/contact2d.md#validation-of-the-dual-multipliers)): The traction order criterion M2 remains not met in steps 2 and 3. The stick–slip boundary falls between nodes and moves by a node from one level to the next, which makes the observed orders uneven, although the k = 4 errors are 2.1 to 2.6 times smaller than with the standard multipliers. Tests: `tests/galerkin/test_contact2d_friction_dual.py` (default unchanged, exact patch, exact incline) and `test_crosscheck_skfem_contact2d_friction_dual.py`.
  - **Cause:** "The stick–slip boundary falls between nodes and moves by a node from one level to the next, which makes the observed orders uneven"
  - **Next action:** not documented
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "The traction order criterion M2 remains not met in steps 2 and 3"
- **Item** ([Traction order on aligned meshes (M2′)](../packages/galerkin/contact2d.md#traction-order-on-aligned-meshes-m2)): Check (dual multipliers, aligned nested slave mesh): M3′ pressure L2 order, step 3; Registered: ≥ 0.85; Result: **registered, not met**: 0.805 / 0.960
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "M3′ pressure L2 order, step 3; Registered: ≥ 0.85"
- **Item** ([Traction order on aligned meshes (M2′)](../packages/galerkin/contact2d.md#traction-order-on-aligned-meshes-m2)): **Limit.** An aligned mesh needs the analytical ±c in advance. M2′ is the method's order separated from where the singular points fall. On general meshes the order (M2) is not met.
  - **Cause:** "The reason is that ±c, where the traction has a square-root end, falls at a different fraction of an element on each level."
  - **Next action:** "A new check, M2′, keeps M2's problem, multipliers, error measure and threshold (≥ 0.85 over the last two pairs, steps 2–4)."
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "On general meshes the order (M2) is not met"
- **Item** ([Traction order on aligned meshes (M2′)](../packages/galerkin/contact2d.md#traction-order-on-aligned-meshes-m2)): - **Stick half-width.** It is within 0.83 h at k ≥ 3, but 1.19 h at k = 2, step 4. Expected: ≤ 1 h; not met at k = 2.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "Stick half-width"
- **Item** ([Traction order on aligned meshes (M2′)](../packages/galerkin/contact2d.md#traction-order-on-aligned-meshes-m2)): - **Discrete over interpolation error.** The ratio is 5–13 at k ≥ 1. Expected: 1.0–1.6; not met. The interpolation error on the aligned mesh is much smaller than on the uniform one, while the discrete error, set by where the discrete stick boundary lands, is not.
  - **Cause:** "The interpolation error on the aligned mesh is much smaller than on the uniform one, while the discrete error, set by where the discrete stick boundary lands, is not."
  - **Next action:** not documented
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "**Discrete over interpolation error.** The ratio is 5–13 at k ≥ 1. Expected: 1.0–1.6"
- **Item** ([Limits of large sliding](../packages/galerkin/contact2d.md#limits-of-large-sliding)): - **The bulk and the contact measure lengths differently.** The bulk is linearised on the reference mesh, so the exact small-strain solution transmits the same traction per reference length on both sides of the interface. The pairing in the current configuration transmits the same force per current length. When the two surfaces stretch by different amounts, the two differ by the relative stretch (1 + ε_master)/(1 + ε_slave). The relative error of the transmitted traction is therefore up to |ε_t,master − ε_t,slave|, the difference of the two surfaces' tangential strains, which is of the order of the strains themselves. For the two materials of the patch test below that is 3.1e-4 (measured: multipliers 2.6e-4, displacement 3.5e-5), and the patch is not reproduced to 1e-9 (P1, registered, not met). With equal surface strains the patch is exact.
  - **Cause:** "When the two surfaces stretch by different amounts, the two differ by the relative stretch (1 + ε_master)/(1 + ε_slave)."
  - **Next action:** not documented
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "the patch is not reproduced to 1e-9"
- **Item** ([Validation of large sliding](../packages/galerkin/contact2d.md#validation-of-large-sliding)): Criterion: P1 displacement, stress and multipliers exact; Registered: 1e-9 at every T, path and single step, 0° and 30°; Result: **registered, not met**: displacement 3.5e-5, stress 2.7e-4, multipliers 2.6e-4 (against P/(1 + ε_xx,slave))
  - **Cause:** "The displacement error is at most 3.5e-5 of the largest displacement, which is below the relative stretch mismatch of the two surfaces, 3.1e-4."
  - **Next action:** not documented
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "P1 displacement, stress and multipliers exact; Registered: 1e-9 at every T, path and single step, 0° and 30°"
- **Item** ([Validation of friction with large sliding](../packages/galerkin/contact2d.md#validation-of-friction-with-large-sliding)): Criterion: F2 small-sliding limit, registered datum (contact-free solution); Registered: same sets at every σ; difference ≤ 10·max\|u\|/h; ≥ 5× per decade; Result: **registered, not met**: sets differ at every σ; displacement 4.2e-3, 5.4e-3, 5.6e-3, normal multipliers 4.3e-2, 4.9e-2, 4.9e-2 (bounds 5.9, 0.59, 0.059 met); no fall
  - **Cause:** "the two agree only when the contact-free solution moves the contact surface by nothing tangentially"
  - **Next action:** "The rule was then changed to the reference configuration."
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "F2 small-sliding limit, registered datum (contact-free solution)"
- **Item** ([Validation of friction with large sliding](../packages/galerkin/contact2d.md#validation-of-friction-with-large-sliding)): Criterion: F3 total Q/N = μ; Registered: 1e-9; Result: **registered, not met**: 2.1e-6 (in the slave edges' frame: 1.1e-16)
  - **Cause:** "which separate the Coulomb law from the projection on fixed axes: 1.1e-16 for F3"
  - **Next action:** not documented
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "F3 total Q/N = μ"
- **Item** ([Validation of friction with large sliding](../packages/galerkin/contact2d.md#validation-of-friction-with-large-sliding)): Criterion: F5a k = 4 force ratio; Registered: \|Q_h/P_h − μ\| ≤ 1e-9; Result: **registered, not met**: −7.78e-4 at every step, about −0.077·a/R (post hoc a/R study below); every contact node slips, on the bound to round-off
  - **Cause:** "Both are first order in a/R: about −0.92·(a/R)·a and −0.077·a/R."
  - **Next action:** not documented
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "F5a k = 4 force ratio"
- **Item** ([Validation of friction with large sliding](../packages/galerkin/contact2d.md#validation-of-friction-with-large-sliding)): Criterion: F5b pressure L2 order, k = 0..4; Registered: ≥ 0.85 at every step; Result: **registered, not met**: 0.749–0.907. Pairwise 0.65, 0.86, 1.60, 0.19: the error levels off at k = 4 (5.2e3 → 4.5e3 Pa)
  - **Cause:** "The same kind of mesh-independent part is the likely reason why the pressure L2 error levels off at k = 4 (F5b)."
  - **Next action:** not documented
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "F5b pressure L2 order, k = 0..4"
- **Item** ([Validation of friction with large sliding](../packages/galerkin/contact2d.md#validation-of-friction-with-large-sliding)): Criterion: F5c pressure centroid against −(8/3)γa; Registered: ≤ 0.25 h, k ≥ 1; k = 4 negative and within 30 %; Result: **registered, not met** for ≤ 0.25 h: 0.32 h at k = 4 (≤ 0.15 h at k ≤ 3); met for the sign and 30 %: −0.0822a … −0.0825a against −0.0726a
  - **Cause:** "They do not fall with h, so the centroid error, measured in h, grows with refinement: 0.15 h at k = 3 and 0.32 h at k = 4."
  - **Next action:** not documented
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "F5c pressure centroid against −(8/3)γa"
- **Item** ([Validation of friction with large sliding](../packages/galerkin/contact2d.md#validation-of-friction-with-large-sliding)): Criterion: F6 dissipation = μN × total slip; Registered: 1e-9; Result: **registered, not met**: 1.7e-7 (node by node, μΣλ_N\|ĝ_T\|: exact)
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "F6 dissipation = μN × total slip"
- **Item** ([Validation of friction with large sliding](../packages/galerkin/contact2d.md#validation-of-friction-with-large-sliding)): Criterion: C dissipation ≥ −1e-15 of μ·max λ·max\|u\|; Registered: registered; Result: **registered, not met**: −1.8e-14, the round-off slip of stuck nodes (within their 1e-12·max\|u\| bound) times their traction
  - **Cause:** "the round-off slip of stuck nodes (within their 1e-12·max\|u\| bound) times their traction"
  - **Next action:** not documented
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "C dissipation ≥ −1e-15 of μ·max λ·max\|u\|"
- **Item** ([Validation of friction with large sliding](../packages/galerkin/contact2d.md#validation-of-friction-with-large-sliding)): Criterion: E injected errors E1–E6, each failing a registered test; E1, E2, E5 failing F3 or F4; Registered: each; Result: **registered, not met for E5** (E1–E4 and E6 met). E5 passes every registered test; a post hoc test catches it
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "E injected errors E1–E6, each failing a registered test; E1, E2, E5 failing F3 or F4"
- **Item** ([Validation of friction with large sliding](../packages/galerkin/contact2d.md#validation-of-friction-with-large-sliding)): **Amendment (after results, before the final runs).** The registration measured the first step's slip "from the contact-free solution (as `solve_frictional_contact_2d` measures from zero)". The sentence contradicts itself: the small-sliding solver measures from the reference configuration, and the two agree only when the contact-free solution moves the contact surface by nothing tangentially. F2 showed it, because the block's sides carry a prescribed field. A diagnostic run, from a temporary copy of the module with only that rule changed, behaved as registered. The rule was then changed to the reference configuration. F2's registered verdict stays not met. Every other result here is from the corrected engine.
  - **Cause:** "The sentence contradicts itself"
  - **Next action:** "The rule was then changed to the reference configuration."
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "F2's registered verdict stays not met"
- **Item** ([A stiff body under a small press](../packages/galerkin/contact2d.md#a-stiff-body-under-a-small-press)): - 97 answer (54 before): registered, not met, since the limit was 95 %. All 80 without friction answer. Of the 40 with friction 23 stop: 21 have settled, with the contact conditions held only to 1e-10 to 2e-7 by the last digit of the coordinates, and 2 have not converged.
  - **Cause:** "with the contact conditions held only to 1e-10 to 2e-7 by the last digit of the coordinates"
  - **Next action:** not documented
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "Of the 40 with friction 23 stop"
- **Item** ([Validation of finite strain](../packages/galerkin/contact2d.md#validation-of-finite-strain)): Criterion: B2, against hyperelasticity3d; Registered: displacements to 1e-9 on a Kuhn extrusion; Result: **registered, not met**: 1.7e-2 for a clamped block sheared by its top; a design error of the criterion (a Kuhn split is not mirror symmetric through the thickness, so the 3D discrete solution of a non-uniform state differs between the layers). Post hoc: the lifted force and tangent summed through the thickness equal the 2D ones (1e-12); a uniform state agrees to 1e-9
  - **Cause:** "a Kuhn split is not mirror symmetric through the thickness"
  - **Next action:** not documented
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "displacements to 1e-9 on a Kuhn extrusion"
- **Item** ([Validation of finite strain](../packages/galerkin/contact2d.md#validation-of-finite-strain)): Criterion: Q2, rate; Registered: order ≥ 1.8 over residual triples above 1e3 × tolerance; Result: met on P_f (smallest 2.21), Cattaneo–Mindlin (3.98) and Hertz (2.77); **registered, not met** on R1 with friction: in its rotation steps the full-step tail stalls (1.40e-4, 1.42e-4, then 1.2e-9), observed orders −979 and −30; cause not established. Post hoc: a pair without end crossings gives ≥ 1.8. Without the geometric stiffness (E1) P_f stops converging and the orders fall to 0.6–1.5
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "order ≥ 1.8 over residual triples above 1e3 × tolerance"
- **Item** ([Validation of finite strain](../packages/galerkin/contact2d.md#validation-of-finite-strain)): Criterion: H1; Registered: at 0.001 R within 1 % of plane-strain Hertz; Result: **registered, not met** on the H1 meshes: 7.8 % at k = 3 (5 active nodes across the 0.19 mm contact). Post hoc, a fine zone only around the contact: 3.2 % (h = 31 µm), 0.58 % (h = 16 µm). The Hertz force is taken from the second moment of the contact force, P = π E* a²/(4R) with a² = 4 Σ x² f / Σ f (how a is obtained was not registered)
  - **Cause:** "5 active nodes across the 0.19 mm contact"
  - **Next action:** not documented
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "at 0.001 R within 1 % of plane-strain Hertz"
- **Item** ([Validation of finite strain](../packages/galerkin/contact2d.md#validation-of-finite-strain)): Criterion: S1; Registered: energy balance W − ΔE = D to 1e-3 per step; Result: **registered, not met**: 0.68 % median, 0.73 % largest after the first slide step (18.7 % there, the stick-to-slip transition), at k = 2. Cause: the step discretisation of the work and dissipation; with twice the steps (k = 0) the median halves (0.77 % to 0.35 %)
  - **Cause:** "the step discretisation of the work and dissipation"
  - **Next action:** not documented
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "energy balance W − ΔE = D to 1e-3 per step"
- **Item** ([Validation of finite strain](../packages/galerkin/contact2d.md#validation-of-finite-strain)): Criterion: S1; Registered: steady force: max − min ≤ 1 % at k = 2; Result: **registered, not met**: 1.9 % (tangential), 1.4 % (normal), a monotone drift of the force towards the end of the slide (k = 0: 194.4 to 191.6 N/m); likely the front of the contact reaching the graded mesh (the fine zone ends 4 mm ahead of the final position); not established
  - **Cause:** "likely the front of the contact reaching the graded mesh"
  - **Next action:** not documented
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "steady force: max − min ≤ 1 % at k = 2"
- **Item** ([Validation of finite strain](../packages/galerkin/contact2d.md#validation-of-finite-strain)): Criterion: K1, rolling (registered after the result); Registered: T/N at the end and half way within 10 % of an independent reference, and the two choices of the slave within 10 % of each other; Result: **registered, not met**: with a first step that turns the wheel by 0.3 rad and slides it 0.3 m in contact, −0.179 (−0.197) at 60 × 8 cells, while the two independent references of that case differ, −0.125 (−0.098) and −0.047 (+0.049), and the slave choices give −0.148 (−0.180) and −0.014 (+0.068). Cause: the slip of a step with a large rotation depends on its frame. With the wheel turned before it touches: within 4 % (9 % half way) of the node-to-plane reference at 120 × 16, met; the two choices of the slave 15 % apart, not met
  - **Cause:** "Cause: the slip of a step with a large rotation depends on its frame."
  - **Next action:** not documented
  - **Impact:** Frictionless contact of planar elastic bodies: not established: "K1, rolling (registered after the result); Registered: T/N at the end and half way within 10 % of an independent reference, and the two choices of the slave within 10 % of each other"

### [contact3d.md](../packages/galerkin/contact3d.md)

- **Item** ([Validation](../packages/galerkin/contact3d.md#validation)): All meet the registered minimums over the last two pairs. The pressure order alternates because the refinement ratios alternate (1.5, 1.33). The contact radius `sqrt(4A/π)` is within 0.35 h of a at every level (registered: 2 h). At N = 24 the force (0.57 %, registered 2 %) and the approach δ (0.08 %, registered 1 %) meet their criteria; **the peak pressure does not: 6.7 % against the registered 3 % (registered, not met)**. The peak multiplier converges slowly from above (34.6 %, 17.6 %, 10.6 %, 8.2 %, 6.7 %); no remedy was tried after the result.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Frictionless contact of tetrahedral elastic bodies: not established: "the peak pressure does not: 6.7 % against the registered 3 % (registered, not met)"
- **Item** ([Validation of friction](../packages/galerkin/contact3d.md#validation-of-friction)): Criterion: CM1 stick radius `sqrt(2A/π)`; Registered: within 1.5 h at N ≥ 9, steps 2–5; Result: **registered, not met**: 1.56 h at N = 18, step 4; all others ≤ 1.36 h
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Frictionless contact of tetrahedral elastic bodies: not established: "CM1 stick radius `sqrt(2A/π)`; Registered: within 1.5 h at N ≥ 9, steps 2–5"
- **Item** ([Validation of friction](../packages/galerkin/contact3d.md#validation-of-friction)): Criterion: CM2 forces at N = 18; Registered: P within 2 % (steps 1–5); Q within 3 % (steps 2–4); step 5 \|Q\| ≤ 3 % of μP; Result: **registered, not met**: Q 3.03 % at step 2 (1.52 % and 2.31 % at steps 3, 4); P ≤ 0.74 %; step 5 0.35 %
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Frictionless contact of tetrahedral elastic bodies: not established: "CM2 forces at N = 18; Registered: P within 2 % (steps 1–5); Q within 3 % (steps 2–4); step 5 \|Q\| ≤ 3 % of μP"
- **Item** ([Validation of friction](../packages/galerkin/contact3d.md#validation-of-friction)): Criterion: CM3 L2 orders (least squares, N = 6–18); Registered: pressure ≥ 0.85 (steps 1, 3); tangential traction ≥ 0.7 (steps 2–5); Result: **registered, not met**: pressure 1.08 and 1.08; traction 0.47, 0.85, 0.65, 0.41
  - **Cause:** "In step 1, where the exact traction is zero, the stuck nodes already carry a friction traction of up to 0.6 μp0 at N = 18, and its L2 error falls only at order 0.62."
  - **Next action:** not documented
  - **Impact:** Frictionless contact of tetrahedral elastic bodies: not established: "CM3 L2 orders (least squares, N = 6–18); Registered: pressure ≥ 0.85 (steps 1, 3); tangential traction ≥ 0.7 (steps 2–5)"
- **Item** ([Validation of large sliding](../packages/galerkin/contact3d.md#validation-of-large-sliding)): Criterion: Q2 after the last set or topology change, with full steps; Registered: at the tolerance in ≤ 5 iterations; observed order ≥ 1.8; Result: **registered, not met**: 1.14 (S, k = 0) and 1.78 (S, k = 1), both in the approach step, and 1.60 (P_r rotated, frictional, the step into slip), each the first triple after the last change from a residual of 3e-4 to 0.4; all other measured orders 2.1 to 5.4; at most 4 iterations after the last change
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Frictionless contact of tetrahedral elastic bodies: not established: "Q2 after the last set or topology change, with full steps; Registered: at the tolerance in ≤ 5 iterations; observed order ≥ 1.8"
- **Item** ([Validation of large sliding](../packages/galerkin/contact3d.md#validation-of-large-sliding)): Criterion: G2 derivatives away from the topology changes; Registered: consecutive derivatives within 1e-6; Result: **registered, not met**: 2.4e-2 at N = 500 to 3.1e-3 at N = 4000, falling as 1/N, the same at the changes
  - **Cause:** "The values and their derivatives are continuous there: the derivative differences scale with the step, and at the changes they differ no more than elsewhere."
  - **Next action:** not documented
  - **Impact:** Frictionless contact of tetrahedral elastic bodies: not established: "G2 derivatives away from the topology changes; Registered: consecutive derivatives within 1e-6"
- **Item** ([Validation of large sliding](../packages/galerkin/contact3d.md#validation-of-large-sliding)): Criterion: G2 topology changes found; Registered: equal to those predicted from the geometry; Result: **registered, not met**: every predicted change found (71 at N = 500, 80 at N ≥ 1000), with 221, 409, 915 and 1365 more at N = 500 to 4000
  - **Cause:** "Round-off then decides whether zero-area pieces exist, so the code finds many more topology intervals than the geometry predicts."
  - **Next action:** not documented
  - **Impact:** Frictionless contact of tetrahedral elastic bodies: not established: "G2 topology changes found; Registered: equal to those predicted from the geometry"
- **Item** ([Validation of large sliding](../packages/galerkin/contact3d.md#validation-of-large-sliding)): Criterion: P_d1 full slip along the 13-step path; Registered: 1e-9; Result: **registered, not met**: 1.94e-5
  - **Cause:** "Each later step starts from that history, and its slip direction, hence its traction direction, keeps it."
  - **Next action:** not documented
  - **Impact:** Frictionless contact of tetrahedral elastic bodies: not established: "P_d1 full slip along the 13-step path; Registered: 1e-9"
- **Item** ([Validation of large sliding](../packages/galerkin/contact3d.md#validation-of-large-sliding)): Criterion: S2 force ratio; Registered: \|Q_h/P_h − μ\| ≤ 1e-9 at every judged step; Result: **registered, not met**: 4.3e-4 at k = 0, 1, 2. The total forces along fixed axes mix in the tangential component of the pressure on the deformed surface (as in 2D). For reference only, the ratio of the friction traction alone is within 2.9e-6, and every slipping node is on the Coulomb bound to 5.7e-14
  - **Cause:** "The total forces along fixed axes mix in the tangential component of the pressure on the deformed surface (as in 2D)."
  - **Next action:** not documented
  - **Impact:** Frictionless contact of tetrahedral elastic bodies: not established: "S2 force ratio; Registered: \|Q_h/P_h − μ\| ≤ 1e-9 at every judged step"
- **Item** ([Validation of large sliding](../packages/galerkin/contact3d.md#validation-of-large-sliding)): Criterion: S4 every active node slips; traction against the relative velocity; Registered: within 1e-9 rad; Result: **registered, not met** at k = 1 only: 4.0e-9 rad at one step (all others ≤ 5e-11); met at k = 0 (1.2e-12) and k = 2 (3.7e-11)
  - **Cause:** "The stop rule is relative to the largest multiplier, so the converged residual (3.0e-13) becomes a direction error of about 3.0e-13 / 1.13e-4 = 2.7e-9 rad at that node."
  - **Next action:** not documented
  - **Impact:** Frictionless contact of tetrahedral elastic bodies: not established: "S4 every active node slips; traction against the relative velocity; Registered: within 1e-9 rad"
- **Item** ([Validation of large sliding](../packages/galerkin/contact3d.md#validation-of-large-sliding)): Criterion: S6 pressure L2 order; Registered: ≥ 0.8; Result: **registered, not met**: 0.761 (0.754 without friction)
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Frictionless contact of tetrahedral elastic bodies: not established: "S6 pressure L2 order; Registered: ≥ 0.8"
- **Item** ([Validation of large sliding](../packages/galerkin/contact3d.md#validation-of-large-sliding)): Criterion: T1 stick radius √(A_stick/π); Registered: \|c_h − c\| ≤ 0.5 h at k = 1, 2; Result: **registered, not met**: 0.53–0.81 h (k = 1), 0.58–1.05 h (k = 2), the computed stick zone smaller than in theory; post hoc, the radius between the outermost stuck and the innermost slipping node is within 0.01–0.46 h (k = 1) and 0.02–0.21 h (k = 2) of c: the area of the stuck nodes' weights undercounts the stick zone (see below)
  - **Cause:** "The registered measure √(A_stick/π) adds the weights ∫ φ_j dA of the stuck nodes, so the ring of nodes on the stick–slip boundary, which slip, takes away about half an element from the radius."
  - **Next action:** not documented
  - **Impact:** Frictionless contact of tetrahedral elastic bodies: not established: "T1 stick radius √(A_stick/π); Registered: \|c_h − c\| ≤ 0.5 h at k = 1, 2"
- **Item** ([Validation of large sliding](../packages/galerkin/contact3d.md#validation-of-large-sliding)): Criterion: T3 tangential traction L2 order; Registered: ≥ 0.8; Result: **registered, not met**: 0.365–0.794
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Frictionless contact of tetrahedral elastic bodies: not established: "T3 tangential traction L2 order; Registered: ≥ 0.8"
- **Item** ([Validation of large sliding](../packages/galerkin/contact3d.md#validation-of-large-sliding)): Criterion: T4 both placements; Registered: both meet T1–T3; c_h within 0.5 h; Result: **registered, not met** (T1, T3); c_h within 0.13 h (k = 2) and 0.22 h (k = 1): met
  - **Cause:** "The registered measure √(A_stick/π) adds the weights ∫ φ_j dA of the stuck nodes, so the ring of nodes on the stick–slip boundary, which slip, takes away about half an element from the radius."
  - **Next action:** not documented
  - **Impact:** Frictionless contact of tetrahedral elastic bodies: not established: "T4 both placements; Registered: both meet T1–T3; c_h within 0.5 h"
- **Item** ([Validation of large sliding](../packages/galerkin/contact3d.md#validation-of-large-sliding)): Criterion: Z2 force ratio; Registered: Q/P = μ to 1e-9; Result: **registered, not met**: 7.7e-4, the same in the 2D solver (7.7e-4): the contact surface is tilted in the current configuration
  - **Cause:** "the contact surface is tilted in the current configuration"
  - **Next action:** not documented
  - **Impact:** Frictionless contact of tetrahedral elastic bodies: not established: "Z2 force ratio; Registered: Q/P = μ to 1e-9"
- **Item** ([Validation of large sliding](../packages/galerkin/contact3d.md#validation-of-large-sliding)): Criterion: C every step of every run; Registered: as registered; Result: met, except one step: **registered, not met**: dissipation −1.04e-15 against ≥ −1e-15 relative (S, k = 2, the approach step)
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Frictionless contact of tetrahedral elastic bodies: not established: "C every step of every run; Registered: as registered"
- **Item** ([Validation of large sliding](../packages/galerkin/contact3d.md#validation-of-large-sliding)): Criterion: O tractions; Registered: unchanged to 1e-10; Result: **registered, not met**: P_d tangential 1.29e-10 (pressure 3.1e-11); end of T 6.8e-13
  - **Cause:** "The P_d step before the translation stopped at its round-off floor (2.3e-11): its positions are held to the last bit of a 0.9 m slide."
  - **Next action:** not documented
  - **Impact:** Frictionless contact of tetrahedral elastic bodies: not established: "O tractions; Registered: unchanged to 1e-10"

### [core_loss.md](../packages/galerkin/core_loss.md)

- **Item** ([Validation](../packages/galerkin/core_loss.md#validation)): C5 under time reversal: registered, not met. Reversing a random waveform changes its loss by up to 8.6e-2 > 1e-11 in this sample (median 1.7e-2), because a minor loop closes on the return to the value it left, so another piece of the reversed path closes it. The expectation was wrong and the rule was kept. Waveforms without minor loops and the Bertotti hysteresis part do not depend on the direction.
  - **Cause:** "The expectation was wrong and the rule was kept."
  - **Next action:** not documented
  - **Impact:** Core loss of a magnetic field solve: not established: "Reversing a random waveform changes its loss by up to 8.6e-2 > 1e-11 in this sample (median 1.7e-2)"

### [crack_growth.md](../packages/galerkin/crack_growth.md)

- **Item** ([Validation](../packages/galerkin/crack_growth.md#validation)): Registered, not met: ΔK_ref = 1 in place of 1e6, and no warning in right inputs. In this sample the cracks without a warning never start, so ΔK_ref is not used and the answer is right. Counting only cracks that grow, which was decided after the result, it came in all 6741.
  - **Cause:** "In this sample the cracks without a warning never start, so ΔK_ref is not used and the answer is right."
  - **Next action:** not documented
  - **Impact:** Fatigue crack growth life by the Paris law: not established: "ΔK_ref = 1 in place of 1e6"

### [creep.md](../packages/galerkin/creep.md)

- **Item** ([Validation](../packages/galerkin/creep.md#validation)): **Global Newton on the six-tetrahedron cube: registered, not met.** One step (Δt = 600 s) gives residuals 226, 4.52, 1.81e-2, 2.82e-5 and 3.74e-11 N, so the last two observed orders are 1.17 and 2.09 against ≥ 1.8: 1.17 < 1.8. The case is measured and reported, not asserted, and the criterion is unchanged. After the result was seen, the assembled tangent was compared with central differences of the residual and agreed to 3.9e-11 relative, which points to a pre-asymptotic iterate. That diagnosis does not replace the criterion.
  - **Cause:** "After the result was seen, the assembled tangent was compared with central differences of the residual and agreed to 3.9e-11 relative, which points to a pre-asymptotic iterate."
  - **Next action:** not documented
  - **Impact:** Garofalo creep at a material point (first step, private): not established: "Global Newton on the six-tetrahedron cube: registered, not met"
- **Item** ([Anand viscoplasticity (`galerkin._anand`, private)](../packages/galerkin/creep.md#anand-viscoplasticity-galerkin_anand-private)): Check: A3 two cycles of strain and temperature; Reference: Radau, split at the kinks; Threshold: order 1 ± 0.05, ≤ 1e-3; Result: **registered, not met**: orders 0.78, 0.87, 0.92, 0.95 outside 1 ± 0.05; finest 9.70e-5 meets 1e-3
  - **Cause:** "Its orders rise toward 1 with refinement, which points to a pre-asymptotic range"
  - **Next action:** not documented
  - **Impact:** Garofalo creep at a material point (first step, private): not established: "A3 two cycles of strain and temperature; Reference: Radau, split at the kinks; Threshold: order 1 ± 0.05"
- **Item** ([Anand viscoplasticity (`galerkin._anand`, private)](../packages/galerkin/creep.md#anand-viscoplasticity-galerkin_anand-private)): A3 is registered, not met; it is measured and reported, not asserted, and the criterion is unchanged. Its orders rise toward 1 with refinement, which points to a pre-asymptotic range, but that diagnosis does not replace the criterion.
  - **Cause:** "Its orders rise toward 1 with refinement, which points to a pre-asymptotic range"
  - **Next action:** not documented
  - **Impact:** Garofalo creep at a material point (first step, private): not established: "A3 is registered, not met"
- **Item** ([3D creep on linear tetrahedra (`galerkin._creep3d`, private)](../packages/galerkin/creep.md#3d-creep-on-linear-tetrahedra-galerkin_creep3d-private)): Check: B2 (a) elastic 1D reference; Reference: Timoshenko, generalized plane strain; Threshold: ≤ 1e-8; Result: **registered, not met**: 3.3e-6 > 1e-8 (diagnosis after the result: the P2 reference error is O(h²), so 1e-8 was out of reach at 400 elements)
  - **Cause:** "the P2 reference error is O(h²), so 1e-8 was out of reach at 400 elements"
  - **Next action:** not documented
  - **Impact:** Garofalo creep at a material point (first step, private): not established: "B2 (a) elastic 1D reference; Reference: Timoshenko, generalized plane strain; Threshold: ≤ 1e-8"
- **Item** ([3D creep on linear tetrahedra (`galerkin._creep3d`, private)](../packages/galerkin/creep.md#3d-creep-on-linear-tetrahedra-galerkin_creep3d-private)): Check: B2 1D reference, 200 vs 400 elements; Reference: —; Threshold: ≤ 1e-6; Result: **registered, not met**: 2.5e-5 (Garofalo), 7.1e-5 (Anand) > 1e-6
  - **Cause:** "the exactness check missed, the cause is not formally confirmed by the study's own rule."
  - **Next action:** "1e-6 between two halvings needs about 800 elements without creep and more than 1600 with it."
  - **Impact:** Garofalo creep at a material point (first step, private): not established: "B2 1D reference, 200 vs 400 elements; Reference: —; Threshold: ≤ 1e-6"
- **Item** ([3D creep on linear tetrahedra (`galerkin._creep3d`, private)](../packages/galerkin/creep.md#3d-creep-on-linear-tetrahedra-galerkin_creep3d-private)): Check: B2 (b) quarter cylinder, nr = 8, 16, 32, thermal cycling; Reference: 1D axisymmetric reference on the same time grid; Threshold: order ≥ 0.9, ≤ 2e-2 at nr = 32; Result: **registered, not met**: 0.239, 0.155, 0.0908 (orders 0.62, 0.77) Garofalo; 0.596, 0.420, 0.275 (orders 0.51, 0.61) Anand
  - **Cause:** "So the P1 discretization on these meshes, not the creep coupling, sets the slow pre-asymptotic rate."
  - **Next action:** "A separate study was registered before its results to answer one question."
  - **Impact:** Garofalo creep at a material point (first step, private): not established: "B2 (b) quarter cylinder, nr = 8, 16, 32, thermal cycling; Reference: 1D axisymmetric reference on the same time grid; Threshold: order ≥ 0.9, ≤ 2e-2 at nr = 32"
- **Item** ([3D creep on linear tetrahedra (`galerkin._creep3d`, private)](../packages/galerkin/creep.md#3d-creep-on-linear-tetrahedra-galerkin_creep3d-private)): Check: B3 (b, c) global Newton; Reference: last observed order; e_{k+1}/e_k²; Threshold: ≥ 1.8; ≤ 1e3; Result: Garofalo met; **Anand registered, not met**: last order 1.783 < 1.8
  - **Cause:** "the Anand Newton order 1.783: cause not established"
  - **Next action:** not documented
  - **Impact:** Garofalo creep at a material point (first step, private): not established: "**Anand registered, not met**: last order 1.783 < 1.8"
- **Item** ([3D creep on linear tetrahedra (`galerkin._creep3d`, private)](../packages/galerkin/creep.md#3d-creep-on-linear-tetrahedra-galerkin_creep3d-private)): Check: B7 dissipation; energy balance under halving; Reference: work − elastic energy − dissipation; Threshold: ≥ 0 and nondecreasing; order 1 ± 0.1; Result: dissipation met; **order registered, not met**: 1.79, 1.42, 1.31, 1.20 (Garofalo), 1.12, 1.19, 1.31, 1.37 (Anand)
  - **Cause:** "Per step, the residual of the balance is −½ Δσ:Δε_c V, the energy defect of backward Euler"
  - **Next action:** not documented
  - **Impact:** Garofalo creep at a material point (first step, private): not established: "order 1 ± 0.1"
- **Item** ([Causes of three B misses (study after the results)](../packages/galerkin/creep.md#causes-of-three-b-misses-study-after-the-results)): - An exactness check: with a temperature linear in r (exact u_r quadratic, which P2 represents), the reference at 100, 200 and 400 elements agrees to 1.74e-12 and 2.95e-12 (Haswell), 1.22e-12 and 4.93e-13 (SkylakeX). That check's registered bound, ≤ 1e-12, is registered, not met, by up to a factor of 3 at rounding level. Its values change with the BLAS kernel.
  - **Cause:** "Its values change with the BLAS kernel."
  - **Next action:** not documented
  - **Impact:** Garofalo creep at a material point (first step, private): not established: "is registered, not met, by up to a factor of 3"
- **Item** ([Why B2(b) converges slowly (registered study C1–C3)](../packages/galerkin/creep.md#why-b2b-converges-slowly-registered-study-c1c3)): Check: C3 B2 with Garofalo, nr = 8–64; Threshold: order ≥ 0.9 at 32 → 64; Result: **registered, not met**: errors 0.239, 0.155, 0.0908, 0.0492; orders 0.62, 0.77, 0.885
  - **Cause:** "By the reading registered with the criteria, C1 (a) and (b) both met means the cause is (i): P1's pre-asymptotic range, not a model difference."
  - **Next action:** not documented
  - **Impact:** Garofalo creep at a material point (first step, private): not established: "C3 B2 with Garofalo, nr = 8–64; Threshold: order ≥ 0.9 at 32 → 64"
- **Item** ([Why B2(b) converges slowly (registered study C1–C3)](../packages/galerkin/creep.md#why-b2b-converges-slowly-registered-study-c1c3)): By the reading registered with the criteria, C1 (a) and (b) both met means the cause is (i): P1's pre-asymptotic range, not a model difference. C3 stays registered, not met. Observation after the result, which does not replace the criterion: C3's orders rise toward 1 (0.62, 0.77, 0.885). The half cylinder of C2 is the half x ≥ 0 (−90 to 90°). The registration's "0–180°, symmetry x = 0" was inconsistent and was corrected before the results; the two are equivalent by a rotation.
  - **Cause:** "By the reading registered with the criteria, C1 (a) and (b) both met means the cause is (i): P1's pre-asymptotic range, not a model difference."
  - **Next action:** not documented
  - **Impact:** Garofalo creep at a material point (first step, private): not established: "C3 stays registered, not met"

### [cyclic_symmetry3d.md](../packages/galerkin/cyclic_symmetry3d.md)

- **Item** ([Validation](../packages/galerkin/cyclic_symmetry3d.md#validation)): Case: The same with two and with seven waves; Criterion: 1e-2, order ≥ 1.7; Measured: not met, see below
  - **Cause:** "their tetrahedra became more and more stretched"
  - **Next action:** not documented
  - **Impact:** Cyclic symmetry: a wheel from one sector: not established: "The same with two and with seven waves"
- **Item** ([Validation](../packages/galerkin/cyclic_symmetry3d.md#validation)): **Registered, not met:** a heat flux with two and with seven waves around the rim was to converge with order 1.7 to within 1 %. Two waves reached 0.12 % with order 1.31, seven waves 2.2 % with order 1.23. The registered meshes were refined in the plane but kept one axial cell 0.1 thick, so their tetrahedra became more and more stretched. The whole wheel, assembled independently on the same mesh, has the same error to 6e-15, so it does not come from the cyclic symmetry. With a thickness that falls with the cells (chosen after the result) the orders were 2.00 and 1.94 and the errors 0.05 % and 0.97 %. **Refine through the thickness too**: a single layer of cells that stays thick while the plane is refined costs most of an order.
  - **Cause:** "their tetrahedra became more and more stretched"
  - **Next action:** "Refine through the thickness too"
  - **Impact:** Cyclic symmetry: a wheel from one sector: not established: "a heat flux with two and with seven waves around the rim was to converge with order 1.7 to within 1 %"

### [drucker_prager3d.md](../packages/galerkin/drucker_prager3d.md)

- **Item** ([Validation](../packages/galerkin/drucker_prager3d.md#validation)): P5; Check: both angles 1e-6 rad against von Mises perfect plasticity; Criterion: ≤ 1e-5; Measured: uniaxial stress 2.8e-6; simple shear with every node held: stress 2.2e-5, other fields ≤ 2.3e-6; **registered, not met** (shear stress)
  - **Cause:** "The registered angle was too large for the registered threshold"
  - **Next action:** "Both are kept"
  - **Impact:** 3D Drucker–Prager plasticity: not established: "simple shear with every node held: stress 2.2e-5"
- **Item** ([Validation](../packages/galerkin/drucker_prager3d.md#validation)): T3; Check: Newton order estimated from three successive residuals, sphere n = 4; Criterion: ≥ 90 % with order ≥ 1.8; Measured: 78 % of 18, smallest 0.85; **registered, not met**
  - **Cause:** "the set of yielding points still changes"
  - **Next action:** "The threshold is kept"
  - **Impact:** 3D Drucker–Prager plasticity: not established: "≥ 90 % with order ≥ 1.8"

### [duct_heat.md](../packages/galerkin/duct_heat.md)

- **Item** ([The entry](../packages/galerkin/duct_heat.md#the-entry)): Gate: E9; Check: The same falls as Pe grows from 20 over 50 to 200: **registered, not met**; Measured: 5.4e-4, 2.9e-3, 2.6e-4; Limit: falling
  - **Cause:** "at Pe 20 the temperature is already developed one diameter behind the inlet, and conduction along the duct does not change a developed profile; at Pe 50 it is still developing there."
  - **Next action:** not documented
  - **Impact:** Heat in liquid-metal flow: not established: "The same falls as Pe grows from 20 over 50 to 200"

### [eddy_current.md](../packages/galerkin/eddy_current.md)

- **Item** ([Applied field](../packages/galerkin/eddy_current.md#applied-field)): F17 on P2 triangles: registered, not met. The vacuum field differs from the given complex vector by 1.3e-12 > 1e-12, the rounding of the direct solve. P1 (`1.9e-13`) and the axisymmetric solver (`4.4e-15`) meet it.
  - **Cause:** "the rounding of the direct solve"
  - **Next action:** not documented
  - **Impact:** 2D eddy currents and series impedance: not established: "The vacuum field differs from the given complex vector by 1.3e-12 > 1e-12"

### [eddy_current_3d.md](../packages/galerkin/eddy_current_3d.md)

- **Item** ([Validation](../packages/galerkin/eddy_current_3d.md#validation)): Case: E2, a/delta = 3; Reference: as above; Meshes: s = 1 → 0.18; Finest error: R' 3.2e-4; L' -2.5e-4; Observed orders: R 2.13, 2.37, 1.52, **0.40**; X **1.35, 1.30, 1.20, 1.36**; Extrapolated: R 3.1e-4; X 1.5e-4; Criterion: ≤ 1e-2, order ≥ 1.5, ≤ 2e-3; Verdict: final and extrapolation met; **order not met** (R levels off near 3e-4; the 2D solver on the same cross-section levels off at 2.7e-4, so the floor is the polygonal circle, not the 3D formulation)
  - **Cause:** "R levels off near 3e-4; the 2D solver on the same cross-section levels off at 2.7e-4, so the floor is the polygonal circle, not the 3D formulation"
  - **Next action:** not documented
  - **Impact:** 3D eddy currents and impedance: not established: "Observed orders: R 2.13, 2.37, 1.52, **0.40**; X **1.35, 1.30, 1.20, 1.36**"
- **Item** ([Stranded coils and current drive](../packages/galerkin/eddy_current_3d.md#stranded-coils-and-current-drive)): Case: S2 toroid Z22; Reference: `j omega L'_t`, `L'_t = mu0 N^2/(2 pi) int f^2/r dr`; Finest error: 4.3e-3 (all three); Last orders: **0.48, 1.13**; Extrapolated (reported): no fit; Criterion: ≤ 1e-2, orders ≥ 1.0; Verdict: final met; **orders not met**
  - **Cause:** "its order miss is a property of the discretised winding shells (0.005 m thick, coarse against `h_f = 0.005 s`), not of the eddy currents"
  - **Next action:** not documented
  - **Impact:** 3D eddy currents and impedance: not established: "Last orders: **0.48, 1.13**"
- **Item** ([Moving conductors](../packages/galerkin/eddy_current_3d.md#moving-conductors)): Case: Plate, v = 0.01, 0.03 w: drag; Criterion: finest ≤ 3e-2, order ≥ 0.8; Measured: 3.4e-4, 4.2e-4; orders erratic (the error changes sign); Verdict: finest met; **order not met**
  - **Cause:** "orders erratic (the error changes sign)"
  - **Next action:** not documented
  - **Impact:** 3D eddy currents and impedance: not established: "Plate, v = 0.01, 0.03 w: drag"
- **Item** ([Moving conductors](../packages/galerkin/eddy_current_3d.md#moving-conductors)): Case: Plate, v = 0.01, 0.03 w: lift (0.8–2.3 % of the drag); Criterion: finest ≤ 3e-2; Measured: −71 %, −29 % (0.54, 0.66 % of the drag); Verdict: **not met**
  - **Cause:** "is a second-order quantity (0.8–2.3 % of the drag)"
  - **Next action:** not documented
  - **Impact:** 3D eddy currents and impedance: not established: "lift (0.8–2.3 % of the drag)"
- **Item** ([Moving conductors](../packages/galerkin/eddy_current_3d.md#moving-conductors)): Case: Plate, v/w = 1.4–2.6 (Pe ≤ 0.96): lift/drag; the drag maximum; Criterion: ≤ 3e-2; ≤ 5e-2; Measured: −17 … −61 %; 1.59 w against 1.95 w; Verdict: **not met**
  - **Cause:** "truncation and the mesh at Pe near 1 contribute."
  - **Next action:** "Leave the faces where a moving body leaves the domain natural."
  - **Impact:** 3D eddy currents and impedance: not established: "Plate, v/w = 1.4–2.6"
- **Item** ([Moving conductors](../packages/galerkin/eddy_current_3d.md#moving-conductors)): Case: Strip, steady (v = w): drag, lift, loss; B_z on a line; Criterion: finest ≤ 1e-2, order ≥ 0.8; Measured: +0.48, −0.85, +0.48 %; 2.2e-2; orders 0.10–0.27; Verdict: values met; **line and orders not met**
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D eddy currents and impedance: not established: "Strip, steady (v = w)"
- **Item** ([Moving conductors](../packages/galerkin/eddy_current_3d.md#moving-conductors)): Case: Strip, AC (d/δ = 1): lift, loss; drag (3 % of the lift); Criterion: finest ≤ 1e-2, order ≥ 0.8; Measured: −0.66, +0.78 %; +10.3 %; Verdict: lift, loss met; **drag and orders not met**
  - **Cause:** "The same holds for the strip's AC drag."
  - **Next action:** not documented
  - **Impact:** 3D eddy currents and impedance: not established: "Strip, AC (d/δ = 1)"
- **Item** ([Moving conductors](../packages/galerkin/eddy_current_3d.md#moving-conductors)): Case: Sphere, a/δ = 0.5: loss; Criterion: finest ≤ 3e-2, order ≥ 0.8; Measured: +0.41, +0.27, +0.23 %; orders 2.11, 0.78; Verdict: finest met; **second order not met**
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D eddy currents and impedance: not established: "Sphere, a/δ = 0.5"
- **Item** ([Moving conductors](../packages/galerkin/eddy_current_3d.md#moving-conductors)): Case: Sphere, a/δ = 2 (Pe 0.66–0.95): loss; Criterion: finest ≤ 3e-2; Measured: +7.0, +6.0, +5.3 %; Verdict: **not met**
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D eddy currents and impedance: not established: "Sphere, a/δ = 2"
- **Item** ([Moving conductors](../packages/galerkin/eddy_current_3d.md#moving-conductors)): Case: TEAM 9b: \|V(v)\|/\|V(0)\| and the phase change; Criterion: ≤ 5e-2, ≤ 3°; Measured: μr = 1: 0.90 … 0.21 against 1.10 … 10.45; μr = 50 (5, 10, 20 m/s): 0.66, 0.44, 0.20 against 1.37, 1.86, 3.38; Verdict: **not met**
  - **Cause:** "so Fig. 2's direction was read the wrong way round"
  - **Next action:** not documented
  - **Impact:** 3D eddy currents and impedance: not established: "TEAM 9b"
- **Item** ([Moving conductors](../packages/galerkin/eddy_current_3d.md#moving-conductors)): Case: Rotating permeable sphere in a cubic box (±2a), μr = 10, 50, a/δ = 0.5 (a third amendment, before its runs): loss; in-phase moment; Criterion: finest ≤ 3e-2, order ≥ 0.8; Measured: loss −20.7, −25.0 %; moment −11.4, −13.9 %; orders 0.14–0.32; Verdict: **not met**
  - **Cause:** "the box's flux walls, 2a from the sphere's centre, image it"
  - **Next action:** "A permeable body"
  - **Impact:** 3D eddy currents and impedance: not established: "Rotating permeable sphere in a cubic box"
- **Item** ([Moving conductors](../packages/galerkin/eddy_current_3d.md#moving-conductors)): Case: The same, quadrature moment (0.3 % of the in-phase one at μr = 50); Criterion: finest ≤ 3e-2, order ≥ 0.8; Measured: −0.60, −2.73, −4.70 %; orders at μr 10: 2.98, 0.79; at μr 50: 7.5, −3.45; Verdict: μr = 1 met; **μr = 10, 50 not met**
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D eddy currents and impedance: not established: "The same, quadrature moment"
- **Item** ([Moving conductors](../packages/galerkin/eddy_current_3d.md#moving-conductors)): Case: The same: steel / rotor loss, torque / rotor loss, V(Ω)/V(0) against Table I (ratios free of the unstated peak or rms reading); Criterion: finest ≤ 3e-2 at each speed; Measured: ≤ 0.65 % at 0, 200, 600 … 1200 rad/s; at 400 rad/s +0.56 %, −4.94 %, −3.66 %; Verdict: six speeds met; **400 rad/s not met** (torque, voltage)
  - **Cause:** "the voltage ratio is −3.6 % on every mesh"
  - **Next action:** not documented
  - **Impact:** 3D eddy currents and impedance: not established: "The same: steel / rotor loss, torque / rotor loss, V(Ω)/V(0) against Table I"
- **Item** ([Moving conductors](../packages/galerkin/eddy_current_3d.md#moving-conductors)): Case: The same, Table II′ at 200 rad/s: Br(x)/Br(r3), Hθ μ0/\|Br(r3)\|; Criterion: finest ≤ 3e-2; Measured: 3.2 %, 3.1 % (5.7, 4.0 % and 4.1, 4.0 % on the coarser meshes); Verdict: **not met**
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D eddy currents and impedance: not established: "The same, Table II′ at 200 rad/s"
- **Item** ([Moving conductors](../packages/galerkin/eddy_current_3d.md#moving-conductors)): Case: The same, layer thickness t against 2t (the 2D assumption); Criterion: ≤ 1e-3; Measured: 5.8e-4 at Ω = 0; steel loss 2.0e-3 at 200 rad/s; Verdict: Ω = 0 met; **200 rad/s not met**
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D eddy currents and impedance: not established: "The same, layer thickness t against 2t"
- **Item** ([Moving conductors](../packages/galerkin/eddy_current_3d.md#moving-conductors)): Case: A disc brake: copper disc (R 0.1 m, d 2 mm) rotating under a circular pole (a 20 mm, centre c 60 mm) between flux walls 1 mm off each face, Rm 1e-3, steady, n_θ 96, 136, 192 (registered before its runs): torque against a 2D thin-sheet solve (scikit-fem P2) on the 3D solve's own mid-plane field; Criterion: finest ≤ 1e-2, decreasing; Measured: +3.83, +2.33, +1.22 %; Verdict: decreasing; **finest not met**
  - **Cause:** "the pole's edge on the walls is"
  - **Next action:** not documented
  - **Impact:** 3D eddy currents and impedance: not established: "A disc brake: copper disc"
- **Item** ([Boundary faces that share no nodes](../packages/galerkin/eddy_current_3d.md#boundary-faces-that-share-no-nodes)): - The check costs about 66 ms per 140,000–150,000 tetrahedra, one thread, against a registered 5 % of building the mesh. On the rotating sphere of 136,325 tetrahedra built through simcase in 18 s it is 0.37 % (met). On the structured TEAM 30a mesh of 152,928 tetrahedra built in 0.18 s it is 36 %: **registered, not met**, because that builder is far cheaper than the check. A direct solve of an 18,000-tetrahedron mesh takes about 1 s, against 3–4 ms for the check.
  - **Cause:** "builder is far cheaper than the check"
  - **Next action:** not documented
  - **Impact:** 3D eddy currents and impedance: not established: "structured TEAM 30a mesh of 152,928 tetrahedra built in 0.18 s it is 36 %"
- **Item** ([Factorization order](../packages/galerkin/eddy_current_3d.md#factorization-order)): The other results changed by rounding: by at most 5.8e-11 of the largest value in the tests, except a conductor around a void at 1e-3 rad/s, close to the static problem that has no solution there. Its potential, electric field and impedance differ by 6.3e-10 and its flux density by 3.5e-9: the criterion registered for the change, 1e-10, is **registered, not met** there. Against an iteratively refined solution the previous factor is off by up to 7.7e-10 in the potential and 2.7e-9 in the flux density, the new one by 2.4e-10 and 9.6e-10.
  - **Cause:** "close to the static problem that has no solution there"
  - **Next action:** not documented
  - **Impact:** 3D eddy currents and impedance: not established: "potential, electric field and impedance differ by 6.3e-10 and its flux density by 3.5e-9"

### [eddy_current_axisymmetric.md](../packages/galerkin/eddy_current_axisymmetric.md)

- **Item** ([Validation](../packages/galerkin/eddy_current_axisymmetric.md#validation)): **Registered, not met** (measured and reported, not asserted; the post hoc gates above pass and are the ones the tests assert). X-E1 on the registered four levels, `mu_r = 100` at `delta/a` = 3 and 1: registered, not met: `R` 6.39e-3 and 5.88e-3 > 2e-3, `L` 3.07e-3 and 2.65e-3 > 2e-3:
  - **Cause:** not documented
  - **Next action:** "X-E1 uses five levels"
  - **Impact:** Axisymmetric eddy currents and coil impedance: not established: "X-E1 on the registered four levels, `mu_r = 100` at `delta/a` = 3 and 1: registered, not met: `R` 6.39e-3 and 5.88e-3 > 2e-3, `L` 3.07e-3 and 2.65e-3 > 2e-3"
- **Item** ([Validation](../packages/galerkin/eddy_current_axisymmetric.md#validation)): (the other X-E1 cases pass on four levels too.) X-E2 with the registered-design 40 mm box: registered, not met: the `Delta L` change on doubling to 80 mm is 1.46e-3 to 1.97e-2 > 1e-3, and the `Delta L` error at `delta/c = 3` is 2.22e-2 (1 mm plate) and 8.20e-3 (half-space) > 5e-3. Finest level, `Delta L` (`R` passes: errors `<= 8.4e-4`, box change `<= 5.8e-4`):
  - **Cause:** not documented
  - **Next action:** "X-E2 uses a 160 mm box"
  - **Impact:** Axisymmetric eddy currents and coil impedance: not established: "X-E2 with the registered-design 40 mm box: registered, not met: the `Delta L` change on doubling to 80 mm is 1.46e-3 to 1.97e-2 > 1e-3"

### [elasticity3d.md](../packages/galerkin/elasticity3d.md)

- **Item** ([Optional AMG preconditioner](../packages/galerkin/elasticity3d.md#optional-amg-preconditioner)): The iterations drop by 10 to 25 times, but one V-cycle costs about as much as 20 to 25 diagonal iterations here, so the AMG solve is faster than the diagonal one only from about 200,000 unknowns on; its peak memory is that of the diagonal iteration within 1 % on the cubes from 24^3 on. The AMG count grows with the mesh more slowly than the diagonal one (56, 77, 83, 94, 106 from 13,872 to 345,744 unknowns, a factor of 1.89, against 2.9 for the diagonal) but is not constant: the preregistered weak-scaling criterion, at most 1.6 from 16^3 to 48^3, is **not met**. Over OpenBLAS's Haswell, SkylakeX, Sandybridge and Nehalem kernels with one and four threads the counts differ by at most one; `test_elasticity3d_amg.py` holds them to `ceil(1.1 x` the largest`)`.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Three-dimensional small-strain elasticity: not established: "the preregistered weak-scaling criterion, at most 1.6 from 16^3 to 48^3, is **not met**"
- **Item** ([Rounding in slender bodies](../packages/galerkin/elasticity3d.md#rounding-in-slender-bodies)): Linear tetrahedra were never refused. The criterion that nothing up to 3000 is refused is **registered, not met** at a Poisson ratio of 0.49 and, with more than one cell across, below it too (with one cell across it holds up to 0.45), and the criterion that metres and millimetres are decided alike is **registered, not met** beyond the lengths of the table. An earlier version of this page gave 5000 as the reliable length; that was wrong: at 5000, 54 of 192 solves on second-order cells were refused, and the accepted ones were up to 6.0e-5 off.
  - **Cause:** "Where the correction settles depends on the factor, hence on the unit and the processor, and on the Poisson ratio."
  - **Next action:** not documented
  - **Impact:** Three-dimensional small-strain elasticity: not established: "nothing up to 3000 is refused"

### [elasticity_p2.md](../packages/galerkin/elasticity_p2.md)

- **Item** ([Closed forms and a manufactured solution](../packages/galerkin/elasticity_p2.md#closed-forms-and-a-manufactured-solution)): Gate: G-1; Threshold: curved: L2 order ≥ 2.7 and H1 order ≥ 1.8 over the last two level pairs, both planes; Result: met for E-1 and E-3; E-2: L2 met (3.26, 3.42; 3.26, 3.39), H1 **registered, not met** for the pair (8, 16): 1.76 (strain), 1.75 (stress); (16, 32) gives 1.91
  - **Cause:** "On the Kirsch plate both solves are still before their asymptotic rates at these levels"
  - **Next action:** not documented
  - **Impact:** Quadratic (P2) plane elasticity, straight-sided or curved: not established: "H1 **registered, not met** for the pair (8, 16): 1.76 (strain), 1.75 (stress)"
- **Item** ([Closed forms and a manufactured solution](../packages/galerkin/elasticity_p2.md#closed-forms-and-a-manufactured-solution)): Gate: G-3; Threshold: finest curved L2 at least 10 times below straight's, last order 0.5 higher; Result: met for E-1 (42 and 42 times); order part met everywhere; ratio **registered, not met** for E-2 (2.7, 2.9 times) and E-3 (5.9, 4.8 times)
  - **Cause:** "their ratio about doubles with each level, and the level where it passes 10 depends on the case"
  - **Next action:** not documented
  - **Impact:** Quadratic (P2) plane elasticity, straight-sided or curved: not established: "ratio **registered, not met** for E-2 (2.7, 2.9 times) and E-3 (5.9, 4.8 times)"

### [elastohydrodynamic_point.md](../packages/galerkin/elastohydrodynamic_point.md)

- **Item** ([Validation](../packages/galerkin/elastohydrodynamic_point.md#validation)): Gate: P6 case A, `D` = 0.125, (221.6, 12.74); Bound: 3 % of 1.268 and 1.436 µm; Result: **registered, not met**: 1.330 and 1.518 µm, 4.9 and 5.7 % higher
  - **Cause:** "the published grid starts 2.5 half widths upstream, which starves this contact of oil"
  - **Next action:** not documented
  - **Impact:** Elastohydrodynamic lubrication: the point contact: not established: "P6 case A, `D` = 0.125, (221.6, 12.74)"
- **Item** ([Validation](../packages/galerkin/elastohydrodynamic_point.md#validation)): Gate: P7, the row `L` = 0, constant viscosity; Bound: 5 %; Result: **registered, not decidable**: 0.2 to 1.7 % off at the wall speed used for the line contact, 4.3 to 5.8 % at that of `L` = 2
  - **Cause:** "the registration did not fix the wall speed that sets it"
  - **Next action:** not documented
  - **Impact:** Elastohydrodynamic lubrication: the point contact: not established: "P7, the row `L` = 0, constant viscosity"
- **Item** ([Validation](../packages/galerkin/elastohydrodynamic_point.md#validation)): Gate: P9, order of the smallest film; Bound: 1.5; Result: **registered, not met**: 1.33
  - **Cause:** "the smallest film is taken at a node, and the nodes do not fall on its place in the same way on every grid"
  - **Next action:** not documented
  - **Impact:** Elastohydrodynamic lubrication: the point contact: not established: "P9, order of the smallest film"
- **Item** ([Validation](../packages/galerkin/elastohydrodynamic_point.md#validation)): Gate: P13.1, bilinear pressure at 65 nodes, (30, 2), (100, 5), (30, 10), and (100, 5) with `D` = 0.2; Bound: 1e-3 of the approach; Result: **registered, not met**: 1.4e-3, 1.8e-3, 5.8e-3, 1.5e-3
  - **Cause:** "It contains the error of the solver's own rule, a uniform pressure in each cell"
  - **Next action:** "below 1e-3 at 129 nodes for three of the four contacts"
  - **Impact:** Elastohydrodynamic lubrication: the point contact: not established: "P13.1, bilinear pressure at 65 nodes"
- **Item** ([Validation](../packages/galerkin/elastohydrodynamic_point.md#validation)): Gate: P13.2, order of the flow left over, (100, 5) and (30, 10); Bound: 1.50, 0.8 of P9's order; Result: **registered, not met**: 1.46 and 1.32
  - **Cause:** "at (30, 10) the spike is steep on a uniform grid"
  - **Next action:** not documented
  - **Impact:** Elastohydrodynamic lubrication: the point contact: not established: "P13.2, order of the flow left over"
- **Item** ([Validation](../packages/galerkin/elastohydrodynamic_point.md#validation)): Gate: A1, 257 nodes along and 129 across bring the films of the contacts that warn within 3 % of the reference; Bound: 90 % of the 19 contacts judged; Result: **registered, not met**: 9 of 19, 47 %
  - **Cause:** "it lies at the sides of the contact, where the nodes across count"
  - **Next action:** "The advice stays at 257 nodes both ways"
  - **Impact:** Elastohydrodynamic lubrication: the point contact: not established: "257 nodes along and 129 across bring the films of the contacts that warn within 3 % of the reference"
- **Item** ([Validation](../packages/galerkin/elastohydrodynamic_point.md#validation)): Gate: A2, on that grid every contact still more than 3 % off warns; Bound: all 10; Result: **registered, not met**: 8 of 10; the other two were 3.2 and 5.6 % off, with a `grid_error` of 1.3 and 1.7 %
  - **Cause:** not documented
  - **Next action:** "The advice stays at 257 nodes both ways"
  - **Impact:** Elastohydrodynamic lubrication: the point contact: not established: "on that grid every contact still more than 3 % off warns"

### [electric_steady3d.md](../packages/galerkin/electric_steady3d.md)

- **Item** ([Conductors that no terminal touches](../packages/galerkin/electric_steady3d.md#conductors-that-no-terminal-touches)): The memory of a solve that is not corrected was to stay within 1.10 times (registered 2026-12-24): with 343 conductors it is 1.11 times. **Registered, not met.**
  - **Cause:** "the conductances across the surface of every conductor are held beside the potential"
  - **Next action:** not documented
  - **Impact:** Steady 3D DC electric conduction: not established: "with 343 conductors it is 1.11 times"

### [electrochemistry.md](../packages/galerkin/electrochemistry.md)

- **Item** ([Formulation](../packages/galerkin/electrochemistry.md#formulation)): - **Iterations of the new start and the rounding floor: registered, not met.** "No call takes more iterations" holds for the calls above only. In the porous electrode tests, `test_ep6b_manufactured_three_ions` takes 3 → 4 iterations in each of its five steady calls (the start; results within 1.58e-10 relative), and `test_ep2_tafel_limit` at 1.0 takes 14 → 17 and 11 → 18 (the rounding floor; within 9.8e-13); `test_ep4_current_split_and_conservation` changes by at most 1.0e-13 in the same iterations. In ep2 the floor raises the scale that also weights the line search, which then accepts shorter steps while the iterate is far from the solution; the stopping test does not delay the stop. Weighting the line search by the rows' own scales instead stopped two other cells at their first iteration, so the line search was not changed.
  - **Cause:** "the floor raises the scale that also weights the line search, which then accepts shorter steps while the iterate is far from the solution"
  - **Next action:** not documented
  - **Impact:** 2D electrochemical current distributions: not established: "No call takes more iterations"
- **Item** ([Validation](../packages/galerkin/electrochemistry.md#validation)): Id: j6; Case: Electroneutrality written with \|z_i\|; Gate: EC5b or EC7c fails; Measured: **both pass: registered, not met.** For any two-ion electrolyte, \|z_i\|/\|z_S\| equals −z_i/z_S, and every registered case has two ions.
  - **Cause:** "every registered case has two ions"
  - **Next action:** "`test_electroneutrality_with_two_anions` now guards it"
  - **Impact:** 2D electrochemical current distributions: not established: "EC5b or EC7c fails"
- **Item** ([Convection (CV1–CV6)](../packages/galerkin/electrochemistry.md#convection-cv1cv6)): Id: CV1; Case: Monotonicity, 0 ≤ c_h ≤ c_b at every node; Gate: exact; Measured: **registered, not met** at Pe = 50 on nx = 400: one node at c_b + 1.20e-13. Pe = 1 and 10 on every level, and Pe = 50 on nx = 50 to 200, are exactly monotone.
  - **Cause:** "It is rounding in the assembled matrix entries"
  - **Next action:** "None planned: the gate stays exact"
  - **Impact:** 2D electrochemical current distributions: not established: "0 ≤ c_h ≤ c_b at every node"

### [electroquasistatic.md](../packages/galerkin/electroquasistatic.md)

- **Item** ([Spheres under refinement (C4a)](../packages/galerkin/electroquasistatic.md#spheres-under-refinement-c4a)): - C4a, axisymmetric finest error at h = 0.035 m: 1.091e-3 at `omega tau = 10` against the bound 1e-3: **registered, not met**. The mesh sets this error: `galerkin.electrostatics` is off by 1.093e-3 on the same mesh. A post hoc mesh of h = 0.025 m gives 5.35e-4, and the test applies the unchanged bound there.
  - **Cause:** "The mesh sets this error: `galerkin.electrostatics` is off by 1.093e-3 on the same mesh."
  - **Next action:** "A post hoc mesh of h = 0.025 m gives 5.35e-4, and the test applies the unchanged bound there."
  - **Impact:** Electroquasistatics: charge relaxation and lossy dielectrics: not established: "axisymmetric finest error at h = 0.035 m"

### [electrostatic_actuation.md](../packages/galerkin/electrostatic_actuation.md)

- **Item** ([Motions of the body](../packages/galerkin/electrostatic_actuation.md#motions-of-the-body)): Check: G1, change of the limit when the elements are halved; Registered: ≤ 2 %; Measured: post 2 wide 0.5 %, 3 wide 0.8 %, 1 wide 4.9 % (1.7 % on the next mesh; 2.4 % with `arc_step` 0.004); Verdict: **registered, not met**
  - **Cause:** "This is also the larger part of the 4.9 % of G1."
  - **Next action:** not documented
  - **Impact:** Electrostatic actuation and pull-in (2D): not established: "change of the limit when the elements are halved"
- **Item** ([Motions of the body](../packages/galerkin/electrostatic_actuation.md#motions-of-the-body)): Check: H2, their limit on the coarse mesh against that with the elements halved; Registered: at most 5 % higher; Measured: at most 2.7 %, but 5.2 % for a plate between two thin beams (5.0 % in the 3D engine too); Verdict: **registered, not met**
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Electrostatic actuation and pull-in (2D): not established: "their limit on the coarse mesh against that with the elements halved"
- **Item** ([Motions of the body](../packages/galerkin/electrostatic_actuation.md#motions-of-the-body)): Check: H3, two plates over one ground against the weaker one alone; Registered: 1 %; Measured: +6.5 and +8.4 %; Verdict: **registered, not met**
  - **Cause:** "alone, with more air on one side, it leans from the start"
  - **Next action:** not documented
  - **Impact:** Electrostatic actuation and pull-in (2D): not established: "two plates over one ground against the weaker one alone"
- **Item** ([Motions of the body](../packages/galerkin/electrostatic_actuation.md#motions-of-the-body)): Check: J2, no warning on the engine's earlier models, with the first bound, 0.9; Registered: none; Measured: one, an uneven layer (0.70 to 0.81); Verdict: **registered, not met**
  - **Cause:** "one, an uneven layer (0.70 to 0.81)"
  - **Next action:** "with the bound 0.5, chosen after that result"
  - **Impact:** Electrostatic actuation and pull-in (2D): not established: "no warning on the engine's earlier models, with the first bound, 0.9"
- **Item** ([Motions of the body](../packages/galerkin/electrostatic_actuation.md#motions-of-the-body)): Check: L4, 60 random layers with g/H 0.1 to 0.5; Registered: no warning on meshes with 3 or more cells in the gap; Measured: one, on a distorted mesh (g/H 0.34); finer distorted meshes warn there too; Verdict: **registered, not met**
  - **Cause:** "In L4 the limit was right and the warning false: at g/H below 0.4 a layer does not ripple before the maximum, but the distorted cells had given way at 0.78 of it."
  - **Next action:** "Keep the cells undistorted: refining alone does not remove this warning. With nodes moved by up to a quarter of a cell 6 of 9 meshes at g/H 0.34 warned, the finest too; none of 12 regular ones did."
  - **Impact:** Electrostatic actuation and pull-in (2D): not established: "L4, 60 random layers with g/H 0.1 to 0.5"
- **Item** ([The ripple limit](../packages/galerkin/electrostatic_actuation.md#the-ripple-limit)): Check: R8, added time of a run, clamped beam and g = H layer; Registered: ≤ 10 %; Measured: beams 3 to 11 %, layer 8 to 20 %, by run; Verdict: **registered, not met**
  - **Cause:** "a rippling layer takes longer because the limit over all motions of the mesh is located as well"
  - **Next action:** "No change is planned: seeing both limits is worth the time."
  - **Impact:** Electrostatic actuation and pull-in (2D): not established: "added time of a run"
- **Item** ([Natural frequencies](../packages/galerkin/electrostatic_actuation.md#natural-frequencies)): Check: Time of the new fast tests; Registered: ≤ 10 s; Measured: 11 to 15 s; Verdict: **registered, not met**
  - **Cause:** "The tests that hold each fault in the fast part were kept"
  - **Next action:** "no change is planned"
  - **Impact:** Electrostatic actuation and pull-in (2D): not established: "Time of the new fast tests"

### [electrostatic_actuation3d.md](../packages/galerkin/electrostatic_actuation3d.md)

- **Item** ([Validation](../packages/galerkin/electrostatic_actuation3d.md#validation)): Check: T14, all new fast tests together, those of the frequencies included; Criterion: ≤ 30 s; Result: 51 to 68 s; Verdict: registered, not met
  - **Cause:** "The registered 30 s left too little for the frequencies"
  - **Next action:** not documented
  - **Impact:** Electrostatic actuation and pull-in in 3D: not established: "all new fast tests together"

### [electrostatics_3d_open.md](../packages/galerkin/electrostatics_3d_open.md)

- **Item** ([Validation](../packages/galerkin/electrostatics_3d_open.md#validation)): Id: K7; Case: disk a = 0.5 (zero thickness) in R = 1, h = 0.1, 0.07, 0.05, vs 8 eps0 a; Criterion: h = 0.1 < 5e-2; decreasing; order > 0.5; Measured: 7.26e-2, 4.96e-2, 3.50e-2; order 1.04 (0.07 to 0.05); Verdict: h = 0.1: registered, not met; decreasing and order: met
  - **Cause:** "the charge density of a thin disk is singular at its rim (like `r^-1/2` in the distance to the edge), so on a uniform mesh the energy, and with it the capacitance, converges at about first order in `h` instead of second"
  - **Next action:** not documented
  - **Impact:** 3D electrostatics in open space: not established: "K7; Case: disk a = 0.5 (zero thickness) in R = 1, h = 0.1, 0.07, 0.05, vs 8 eps0 a; Criterion: h = 0.1 < 5e-2"
- **Item** ([Validation (half space)](../packages/galerkin/electrostatics_3d_open.md#validation-half-space)): Id: H4; Case: sphere a = 0.5 at height 1.0, R = 1.6, h = 0.1, grounded; Criterion: < 1.5e-2; `; Measured: charge["infinity"]; Verdict: < 2e-2; C; `; 4.75e-3; 0.279; first met; second registered, not met (wrong premise: the infinity term is not a physical charge over a grounded plane, see above)
  - **Cause:** "the infinity term is not a physical charge over a grounded plane"
  - **Next action:** not documented
  - **Impact:** 3D electrostatics in open space: not established: "H4; Case: sphere a = 0.5 at height 1.0, R = 1.6, h = 0.1, grounded; Criterion: < 1.5e-2; `; Measured: charge["infinity"]; Verdict: < 2e-2"
- **Item** ([Validation (half space)](../packages/galerkin/electrostatics_3d_open.md#validation-half-space)): Id: H6; Case: two spheres a = 0.3 at (±0.45, 0, 0.6) over a grounded plane, R = 1.5, h = 0.1, 0.07, vs Bempp-cl; Criterion: h = 0.1 each entry < 2e-2; symmetric to 5e-3; C12 < 0; positive definite; decreasing; Measured: 2.03e-2, 8.01e-3; 6.1e-4; Verdict: level at h = 0.1: registered, not met; the rest met
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D electrostatics in open space: not established: "H6; Case: two spheres a = 0.3 at (±0.45, 0, 0.6) over a grounded plane, R = 1.5, h = 0.1, 0.07, vs Bempp-cl; Criterion: h = 0.1 each entry < 2e-2"
- **Item** ([Validation (half space)](../packages/galerkin/electrostatics_3d_open.md#validation-half-space)): Id: H7; Case: disk a = 0.5 at height 0.25 over a grounded plane, R = 1.2, h = 0.1, 0.07, 0.05, vs Love; Criterion: decreasing, order (0.07 to 0.05) > 0.5, h = 0.05 < 5e-2 (h = 0.1 recorded only); Measured: 1.12e-1, 7.46e-2, 5.18e-2; order 1.08; Verdict: level at h = 0.05: registered, not met; decreasing and order met
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D electrostatics in open space: not established: "H7; Case: disk a = 0.5 at height 0.25 over a grounded plane, R = 1.2, h = 0.1, 0.07, 0.05, vs Love; Criterion: decreasing, order (0.07 to 0.05) > 0.5, h = 0.05 < 5e-2 (h = 0.1 recorded only)"

### [electrostatics_p2.md](../packages/galerkin/electrostatics_p2.md)

- **Item** ([Curved edges](../packages/galerkin/electrostatics_p2.md#curved-edges-1)): - **Vertex-ordered mesh hash (H-ord)** — registered, not met at all 16 levels (curved and straight). galerkin turns every triangle counter-clockwise while the registered polar rule (and the stored records) list them clockwise, so the engine's element order is (0, 2, 1) of the registered one; the registration described the mesh builder's order, not the engine's. The stored H-ord equals the hash of the registered order at every level and the order-free hash matches, so the meshes are the same.
  - **Cause:** "the registration described the mesh builder's order, not the engine's"
  - **Next action:** not documented
  - **Impact:** Quadratic (P2) electrostatics: not established: "**Vertex-ordered mesh hash (H-ord)** — registered, not met at all 16 levels (curved and straight)"
- **Item** ([Curved edges](../packages/galerkin/electrostatics_p2.md#curved-edges-1)): - **6 x 6 Gauss-Duffy rule** — the rule collapses at local vertex 1, so on curved triangles, whose integrand is rational, the two vertex orders sample different points. On the coarsest curved spherical capacitor (n = 2) only: registered, not met: capacitance 1.38e-10 > 1e-10 and vertex potential 2.3e-9 V > 1e-10 V. From n = 4 the same case gives 2.3e-15 and 7.4e-12 V, and straight-sided triangles (polynomial integrand) agree to rounding at every level.
  - **Cause:** "the rule collapses at local vertex 1, so on curved triangles, whose integrand is rational, the two vertex orders sample different points"
  - **Next action:** not documented
  - **Impact:** Quadratic (P2) electrostatics: not established: "On the coarsest curved spherical capacitor (n = 2) only: registered, not met: capacitance 1.38e-10 > 1e-10 and vertex potential 2.3e-9 V > 1e-10 V"

### [enclosure_radiation.md](../packages/galerkin/enclosure_radiation.md)

- **Item** ([Validation](../packages/galerkin/enclosure_radiation.md#validation)): Gate: V5; Case and reference: A 10-gon off the centre of a 30-gon wall at 900 K and 400 K against `sigma (T1^4 - T2^4) L1 / (1/e1 + (L1/L2)(1/e2 - 1))`; Measured: (1, 1): 1.3e-16; **(0.8, 0.3): 2.60e-4 and (0.1, 0.9): 7.76e-6, NOT MET**; the exchange sums to zero within 4.2e-15; Gate value: 1e-10
  - **Cause:** "On the registered case the wall radiosity spreads by 4.1%, and the solve resolves it patch by patch, so the formula is not a valid check there"
  - **Next action:** "A separate post-hoc test uses concentric regular polygons with the same number of sides, where symmetry makes each surface's radiosity uniform"
  - **Impact:** Radiation exchange between surfaces (2D enclosures): not established: "V5; Case and reference: A 10-gon off the centre of a 30-gon wall at 900 K and 400 K against `sigma (T1^4 - T2^4) L1 / (1/e1 + (L1/L2)(1/e2 - 1))`"
- **Item** ([Validation](../packages/galerkin/enclosure_radiation.md#validation)): Gate: V10; Case and reference: Grey plates (emissivity 0.6, 0.8; gap g = 1 cm) open to 300 K, plate 1's net heat against a 256-point Nyström solution of the radiosity integral equation, 8–64 patches; Measured: w/g = 2, 4, 8: finest 1.0e-6, 3.6e-6, 8.4e-6, orders ≥ 1.92, Richardson ≤ 1.7e-8; **w/g = 16: orders 1.522, 1.926, 1.991, NOT MET** (finest 1.7e-5, Richardson 1.4e-7); Gate value: finest 2e-3; orders ≥ 1.8; Richardson 2e-4
  - **Cause:** "The 8 coarsest patches are 2g long, coarser than the kernel width g"
  - **Next action:** not documented
  - **Impact:** Radiation exchange between surfaces (2D enclosures): not established: "**w/g = 16: orders 1.522, 1.926, 1.991, NOT MET**"

### [enclosure_radiation_3d.md](../packages/galerkin/enclosure_radiation_3d.md)

- **Item** ([Validation](../packages/galerkin/enclosure_radiation_3d.md#validation)): Gate: W5; Case and reference: Reciprocity of the cube before symmetrization, relative to the largest A F; Measured: **4.08e-6, NOT MET**; Gate value: 1e-8
  - **Cause:** "the outer quadrature of a pair sharing an edge stops at the depth limit, so the two directions differ there"
  - **Next action:** not documented
  - **Impact:** Radiation exchange between surfaces (3D enclosures): not established: "Reciprocity of the cube before symmetrization, relative to the largest A F; Measured: **4.08e-6, NOT MET**; Gate value: 1e-8"
- **Item** ([Validation](../packages/galerkin/enclosure_radiation_3d.md#validation)): Gate: W10; Case and reference: Grey (0.8, 0.3) and (0.1, 0.9) against the two-sphere formula with the spheres' areas; Measured: 7.1e-2 → **1.87e-2, 1.88e-2, NOT MET** (decreasing); Gate value: finest 1e-2, decreasing
  - **Cause:** "the polyhedral areas differ from the spheres' by O(h²), and the error falls at an order of about 1.9"
  - **Next action:** not documented
  - **Impact:** Radiation exchange between surfaces (3D enclosures): not established: "W10; Case and reference: Grey (0.8, 0.3) and (0.1, 0.9) against the two-sphere formula with the spheres' areas"
- **Item** ([Validation](../packages/galerkin/enclosure_radiation_3d.md#validation)): Gate: W12; Case and reference: Net exchange of W11, sum over sum of magnitudes; Measured: **1.11e-3 at level 1, NOT MET**; 1.95e-4 at level 2; 8.5e-5 at level 3; Gate value: 1e-3
  - **Cause:** "the open fraction of the outer faces, which reaches the 320 K surroundings, is the first-order error of the hidden row sums (W7)"
  - **Next action:** not documented
  - **Impact:** Radiation exchange between surfaces (3D enclosures): not established: "W12; Case and reference: Net exchange of W11, sum over sum of magnitudes; Measured: **1.11e-3 at level 1, NOT MET**"
- **Item** ([Validation](../packages/galerkin/enclosure_radiation_3d.md#validation)): Gate: W14; Case and reference: W11 with k = 3 exp(1e-3 (T − 300 K)) against the Kirchhoff-transform solution; Measured: 9.08e-2, **2.42e-2 at level 2, NOT MET**; 6.15e-3 at level 3 (heavy tier); orders 1.910, 1.974; exchange 1.14e-3 (**NOT MET**), 2.0e-4, 8.7e-5; 6 Newton iterations, order 2.0; Gate value: W11–W13 gates
  - **Cause:** not documented
  - **Next action:** "With level 3 (`OPENPHYSICS_ENCLOSURE3D_GATES=1`) W14's finest error, 6.15e-3, is within the gate"
  - **Impact:** Radiation exchange between surfaces (3D enclosures): not established: "W14; Case and reference: W11 with k = 3 exp(1e-3 (T − 300 K)) against the Kirchhoff-transform solution; Measured: 9.08e-2, **2.42e-2 at level 2, NOT MET**"

### [explicit_dynamics3d.md](../packages/galerkin/explicit_dynamics3d.md)

- **Item** ([Validation](../packages/galerkin/explicit_dynamics3d.md#validation)): C11; Check: cost; Criterion: non-slow tests ≤ 60 s; slow ladders ≤ 20 min in total; one step at 10⁵ tetrahedra ≤ 0.5 s; Measured: non-slow 13 s; one step 0.34 s at 105,456 tetrahedra; slow: **registered, not met**, 43.5 min of process time; post hoc, after the speed-up, 25.1 min and 0.14 s (below)
  - **Cause:** "The registration's cost table underestimated the steps per second: C1 at n = 160 was estimated at 1–2 min."
  - **Next action:** "The next action is to run the slow cases in parallel processes, as here, or to move C3's time ladder to n = 4."
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "43.5 min of process time; post hoc, after the speed-up, 25.1 min"
- **Item** ([Validation](../packages/galerkin/explicit_dynamics3d.md#validation)): **C11, registered, not met.** The judged slow runs took 43.5 min of process time in total, against 20 min: C3 17.2 min (the space ladder at n = 16, 8.0 min, and the time ladder at n = 8, 7.4 min), C1 8.8 min (n = 160, 4.6 and 3.9 min), C6 with C7-c 8.7 min (n = 80, 5.2 min explicit and 2.9 min implicit) and C2, C4, C5, C12 and C13 8.5 min (C2 at n = 80, 6.1 min). In four processes they took 17.2 min of wall time. The registration's cost table underestimated the steps per second: C1 at n = 160 was estimated at 1–2 min. The next action is to run the slow cases in parallel processes, as here, or to move C3's time ladder to n = 4.
  - **Cause:** "The registration's cost table underestimated the steps per second: C1 at n = 160 was estimated at 1–2 min."
  - **Next action:** "The next action is to run the slow cases in parallel processes, as here, or to move C3's time ladder to n = 4."
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "43.5 min of process time"
- **Item** ([Validation](../packages/galerkin/explicit_dynamics3d.md#validation)): **C11 after the speed-up (post hoc).** The review asked for a faster force kernel and step estimate. They are described under [Speed](../packages/galerkin/explicit_dynamics3d.md#speed). With them, the single judged rerun took 25.1 min of process time against 20 min, so C11 stays registered, not met. The groups took: C3 13.2 min (space ladder at n = 16, 5.0 min; time ladder at n = 8, 7.3 min), C1 4.5 min, C6 with C7-c 4.3 min, and C2, C4, C5, C12 and C13 3.2 min. In four processes the rerun took 13.2 min of wall time. One step at 105,456 tetrahedra took 0.14 s, with three other test processes running on the 4-core machine.
  - **Cause:** "The registration's cost table underestimated the steps per second: C1 at n = 160 was estimated at 1–2 min."
  - **Next action:** "The next action is to run the slow cases in parallel processes, as here, or to move C3's time ladder to n = 4."
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "25.1 min of process time against 20 min"
- **Item** ([Validation of contact](../packages/galerkin/explicit_dynamics3d.md#validation-of-contact)): K1; Check: the C1 bar at −1 m/s against a fixed wall 1 µm in front of x = 0, n = 40, 80, 160; Criterion: a: contact time within 1.5 % of 2L/c, decreasing with n; b: contact stress ρcV within 2 %; c: rebound V within 1 %; d: strain energy after release ≤ 1 %; e: energy balance ≤ 1e-3 of ½MV²; Measured (judged): a: +2.0, +1.25, +0.75 %; b: 1.0010; c: 0.9930; d: **registered, not met**, 1.30 %; e: **registered, not met**, 1.8e-3, 2.5e-3, 4.7e-3; Default contact step cap, measured after the judgement: a: +2.25, +1.0, +0.5 %; b: 0.9956; c: 0.9921; d: 1.19 %; e: 5.6e-4, **1.5e-3**, 2.3e-4
  - **Cause:** "The end-face nodes chatter in and out of contact at the penalty frequency."
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "1.8e-3, 2.5e-3, 4.7e-3"
- **Item** ([Validation of contact](../packages/galerkin/explicit_dynamics3d.md#validation-of-contact)): K2; Check: Hertz: a rigid sphere R = 0.1 m pressed to δ = 2.5e-4 m into a graded quarter block (E = 1e6 Pa, ν = 0.3) at h_min = a/3, a/6, a/12; Criterion: a: force at δ/2 and δ within 5 % on the finest mesh; b: decreasing with refinement; d: energy ≤ 2e-3 of W_s; Measured (judged): a: **registered, not met**, +11.7 % and +10.5 % on the finest mesh; b: +29.6, +20.1, +11.7 % (δ/2) and +15.2, +11.4, +10.5 % (δ), decreasing; c (reported): contact radius 1.10, 0.78, 0.95 a; d: 2.9e-8; Default contact step cap, measured after the judgement: a: +12.0 % and +10.3 % on the finest mesh; b: decreasing; d: 2.8e-9; the finest takes 40 min against 15
  - **Cause:** "The finite block gives about half: +4.6 % at δ."
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "+11.7 % and +10.5 % on the finest mesh"
- **Item** ([Validation of contact](../packages/galerkin/explicit_dynamics3d.md#validation-of-contact)): K4; Check: a block 0.1 × 0.1 × 0.05 m (E = 1e7 Pa) sliding at 1 m/s on a plane, μ = 0.3, gravity ramped over 0.05 s; Criterion: a: stop time and distance within 1 %; b: D_f within 1 % of ½mv₀²; c: energy ≤ 1e-3; d: drift after the stop ≤ 1e-3; Measured (judged): a: **registered, not met**, +14.5 %, +1.45 %; b: +0.42 %; c: **registered, not met**, 4.2e-3; d: 7.9e-5; Default contact step cap, measured after the judgement: a: +10.1 %, +0.89 %; b: +0.004 %; c: 1.3e-4; d: 4.5e-5
  - **Cause:** "Steady Coulomb sliding of the elastic block is dynamically unstable in this model, and the integrator is not the cause."
  - **Next action:** "With the default contact step cap they measure 1.3e-4, +0.71 % and 5.9e-5, within their bounds."
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "+14.5 %, +1.45 %"
- **Item** ([Validation of contact](../packages/galerkin/explicit_dynamics3d.md#validation-of-contact)): K5; Check: the block on an incline, μ = 0.3; Criterion: a: stick at tan θ = 0.2, slide ≤ 1e-3 of its size; b: slip at tan θ = 0.5, acceleration within 1 %; Measured (judged): a: 5.6e-6; b: **registered, not met**, +1.40 %; Default contact step cap, measured after the judgement: a: 5.6e-6; b: +0.71 %
  - **Cause:** "Steady Coulomb sliding of the elastic block is dynamically unstable in this model, and the integrator is not the cause."
  - **Next action:** "With the default contact step cap they measure 1.3e-4, +0.71 % and 5.9e-5, within their bounds."
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "+1.40 %"
- **Item** ([Validation of contact](../packages/galerkin/explicit_dynamics3d.md#validation-of-contact)): K6; Check: a plane at x = 0 driving the C1 pulse into the bar, n = 80; Criterion: a: rel against d'Alembert ≤ 1.2 × the stage-1 C1 value (0.0316); b: W_s within 2 % of the stage-1 work; c: energy ≤ 1e-3; Measured (judged): a: **registered, not met**, 0.0480 (1.52 ×); b: −0.05 %; c: 1.9e-4; Default contact step cap, measured after the judgement: a: 0.0490; b: −0.04 %; c: 4.7e-5
  - **Cause:** "Through the penalty compliance, the moving plane transmits the pulse as a slightly smoothed version of the prescribed one"
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "0.0480 (1.52 ×)"
- **Item** ([Validation of contact](../packages/galerkin/explicit_dynamics3d.md#validation-of-contact)): K7; Check: the C5 bar and cube pressed onto a plane (all contact nodes closed); Criterion: a: Δt_est ≤ Δt_true of (K + C, M), ≥ 0.5 Δt_true; b: at 0.99 Δt_true the conserved energy rises ≤ 1e-4; at 1.01, as replaced post hoc (below), the top mode grows within 10 % of the scheme's rate over at least one decade with every contact node closed; c: Weyl's bound with two planes on a node; Measured (judged): a: 0.880, 0.824; b: rise 9.1e-6, 5.3e-8, every contact node closed; 1.01: the bar 1.32713 per step against 1.32658 (rate +0.15 %) over 1.4 decades; the cube **registered, not met**: its contact nodes stay closed for 47 steps only, and the stated fit window is empty; c: 0.822, 0.838; Default contact step cap, measured after the judgement: unchanged (fixed steps; the estimate does not include the cap)
  - **Cause:** "its contact nodes open after 47 steps, a growth of 5.8 decades"
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "the stated fit window is empty"
- **Item** ([Validation of contact](../packages/galerkin/explicit_dynamics3d.md#validation-of-contact)): K11; Check: cost; Criterion: see below; Measured (judged): non-slow contact tests 4 s; slow: **registered, not met**, about 33 min of process time against 20 min; K2 finest 17.1 min against 12; post hoc, with the finest K1 and K2 runs moved to a study, the three files take 8.4 min; Default contact step cap, measured after the judgement: the three contact files take about 10 min with the cap (fast tests 4 s, ladders 397 s, Hertz 200 s)
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "about 33 min of process time against 20 min"
- **Item** ([Validation of contact](../packages/galerkin/explicit_dynamics3d.md#validation-of-contact)): K12; Check: the block at rest on a plane moving along x at 0.5 m/s, μ = 0.3; Criterion: a: time to reach the plane's speed and relative slide within 1 %; b: D_f within 1 % of ½mV_p²; c: W_s within 1 % of mV_p²; d: energy ≤ 1e-3; e: velocity after sticking within 1e-3; Measured (judged): a: **registered, not met**, +20.6 %, +1.44 %; b: +0.33 %; c: −1.9e-5; d: **registered, not met**, 3.3e-3; e: 5.5e-4; Default contact step cap, measured after the judgement: a: +14.5 %, +1.06 %; b: −0.003 %; c: +4.6e-5; d: 5.9e-5; e: 5.2e-4
  - **Cause:** "Steady Coulomb sliding of the elastic block is dynamically unstable in this model, and the integrator is not the cause."
  - **Next action:** "With the default contact step cap they measure 1.3e-4, +0.71 % and 5.9e-5, within their bounds."
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "+20.6 %, +1.44 %"
- **Item** ([Validation of contact](../packages/galerkin/explicit_dynamics3d.md#validation-of-contact)): - **The first test, stated in advance, missed.** On the same mesh at μ = 0.1, the swing of the total normal force grows at 7.90 1/s with a floor of 0.02 mg (11 % low) and 7.32 1/s with a floor of 0.01 mg (18 % low), against 8.89 1/s. So the 10 % agreement is not met by that measure. The swing mixes many modes and the windows' floor, so it does not isolate the growing mode.
  - **Cause:** "so it does not isolate the growing mode"
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "11 % low"
- **Item** ([Validation of contact](../packages/galerkin/explicit_dynamics3d.md#validation-of-contact)): - **Two cases stated before they were run (post hoc): registered, not met.** The cases are (A) 8 × 8 × 4 cells at μ = 0.1, predicted 47.53 1/s, and (B) 4 × 4 × 2 cells at μ = 0.3, predicted 138.83 1/s. The measure stated before the runs was the projection of the state on the left eigenvector of the fastest mode. It gave no fit window in either case, because the forced response to gravity dominates it until the first node opens.
  - **Cause:** "because the forced response to gravity dominates it until the first node opens"
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "It gave no fit window in either case"
- **Item** ([Validation of contact](../packages/galerkin/explicit_dynamics3d.md#validation-of-contact)): - The rigid-block closed forms of K4, K5-b and K12 therefore hold only to a few per cent. Their registered 1 % bounds stay registered, not met, with this cause.
  - **Cause:** "Steady Coulomb sliding of the elastic block is dynamically unstable in this model, and the integrator is not the cause."
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "hold only to a few per cent"
- **Item** ([Validation of plasticity](../packages/galerkin/explicit_dynamics3d.md#validation-of-plasticity)): P1-b; Check: uniaxial stress of a cube to a log strain of 0.3, against tau = sigma_f(ep), ln λ = tau/E + ep; Criterion: 1e-3 of the largest stress; Measured: linear 5.6e-4; **registered, not met** for Voce (1.04e-3) and the table (1.63e-3)
  - **Cause:** "The error is that of the dynamic loading, not of the law"
  - **Next action:** "Next: a slower driver for Voce and the table, registered as a new criterion before it is run."
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "Voce (1.04e-3) and the table (1.63e-3)"
- **Item** ([Validation of plasticity](../packages/galerkin/explicit_dynamics3d.md#validation-of-plasticity)): P4; Check: uniaxial-strain plastic waves, a steel bar 0.5 m long at 20 m/s on a rigid plane, h = 2.5, 1.25, 0.625 mm; Criterion: plateau within 1 %, both wave speeds within 2 % on the finest; each error decreasing; Measured: plateau +0.047 %, c_e −0.25 %, c_p +0.13 %; c_e decreasing (−0.77, −0.45, −0.25 %); **registered, not met** for the decrease of the plateau (−0.025, −0.0008, +0.047 %) and c_p (−0.27, −0.015, +0.13 %)
  - **Cause:** "Against the small-strain reference, the plateau and c_p errors are already inside that correction, so they do not decrease monotonically."
  - **Next action:** "Next: register the finite-strain solution as the reference of a later P4."
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "the decrease of the plateau (−0.025, −0.0008, +0.047 %) and c_p (−0.27, −0.015, +0.13 %)"
- **Item** ([Validation of plasticity](../packages/galerkin/explicit_dynamics3d.md#validation-of-plasticity)): P7; Check: the estimate at plastic states against the finite-difference tangent (with the closed contact springs); Criterion: Δt_est ≤ Δt_true and ≥ 0.4 Δt_true; the frozen map bounded at 0.99, growing at 1.01; Measured: cylinder at collapse 0.412; Taylor bar at 40 µs **registered, not met**, 0.367; both bounded at 0.99 and growing at 1.01
  - **Cause:** "the bound uses the elastic deviatoric tangent, and plastic flow has made the material softer"
  - **Next action:** "Next: a bound with the plastic tangent would be closer; it is not planned while the estimate stays on the safe side."
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "Taylor bar at 40 µs"
- **Item** ([Validation of plasticity](../packages/galerkin/explicit_dynamics3d.md#validation-of-plasticity)): P9; Check: seven injected defects; Criterion: each caught by its criterion; Measured: five caught; **registered, not met** for (d) and (e), below
  - **Cause:** "without its volumetric part the bound is still above the true top frequency"
  - **Next action:** "Post hoc, after the judgement, two checks catch them:"
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "five caught"
- **Item** ([Validation of plasticity](../packages/galerkin/explicit_dynamics3d.md#validation-of-plasticity)): P11; Check: cost; Criterion: non-slow tests ≤ 60 s; slow ≤ 15 min, files ≤ 900 s; one step at 1e5 tetrahedra ≤ 1 s; Measured: non-slow 9.8 s; slow **registered, not met**, 1,100 s against 900 s in total; each file within 900 s (411 s, 688 s); one step at 104,544 tetrahedra: met on average (0.71 to 0.84 s; corrected after a review, first reported as 0.58 s); **registered, not met** for the step that carries the step estimate (5.1 s)
  - **Cause:** "The rest is the elastic Hencky tangent of the 9 × 9 bound, evaluated on every element"
  - **Next action:** "Next: a tighter bound of the material part, which dominates on uniform meshes."
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "1,100 s against 900 s in total"
- **Item** ([Validation of plasticity](../packages/galerkin/explicit_dynamics3d.md#validation-of-plasticity)): - On a uniform mesh the element values lie within that factor of each other, so the bound rules out none: 3.2 s at 105,456 tetrahedra, **registered, not met** against 1.0 s (CB3). On a graded cube (cells about 50 times apart) it evaluates 1,024 of 105,456 elements: 0.31 s.
  - **Cause:** "On a uniform mesh the element values lie within that factor of each other, so the bound rules out none"
  - **Next action:** "Next: a tighter bound of the material part, which dominates on uniform meshes."
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "3.2 s at 105,456 tetrahedra"
- **Item** ([Validation of plasticity](../packages/galerkin/explicit_dynamics3d.md#validation-of-plasticity)): - The registered injection, the bound times 0.9, leaves a valid bound (smallest ratio 1.12), so neither CB1 nor CB2 can catch it: **registered, not met** (CB4); a factor below about 0.8 is caught by CB1.
  - **Cause:** "The registered injection, the bound times 0.9, leaves a valid bound (smallest ratio 1.12), so neither CB1 nor CB2 can catch it"
  - **Next action:** "a factor below about 0.8 is caught by CB1"
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "the bound times 0.9"
- **Item** ([Bodies that meet where no contact is declared](../packages/galerkin/explicit_dynamics3d.md#bodies-that-meet-where-no-contact-is-declared)): UW8; case: faults injected; criterion: each fails a named test; result: 8 of 9: the limit at 0, the margin never running out and the depth taken to every body's faces fail UW1; formed pairs not left out and a release not measured fail the let-go test (a cube's bottom nodes 2 mm deep, held by pairs, then let go in place); a starting depth never reset fails the leave-and-return test (added with the review's rule: bottom nodes 0.9 limits deep at the start, lifted clear, sunk again to 1.2 limits); and from the code review, a release outside that takes no margin fails the let-go-outside test (a cube's bottom nodes held 0.009 deep, drawn 0.0002 out, let go and pushed back: 2 steps late), and the margin taken from the nearest face's limit fails two of 200 seeded throws into a block graded from 0.05 to 0.5 (seeds 131 and 194, one step late); both compare the skip with a check at every step. **Registered, not met**: own body included is not caught: an exterior node lies on its own body's surface, so its depth there is 0, and leaving the body out only saves cost
  - **Cause:** "an exterior node lies on its own body's surface, so its depth there is 0"
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "own body included is not caught"
- **Item** ([Use and refusals](../packages/galerkin/explicit_dynamics3d.md#use-and-refusals)): XW1; case: two plates 40 × 40 × 4 mm one element thick crossing at right angles, the upper falling at 1 m/s; 1, 2 and 4 cells across, the crossing 0, 0.25, 0.5 and 0.75 of a cell off a node line; as a pair and as self-contact; criterion: all 24 warn before the plates have passed by 2 mm; result: 18 warn, at 1.1 to 1.2 ms. **Registered, not met**: the 6 at offset 0, where a node line of each plate lies on the other's face: those nodes pair, the edges at them are not checked, and the plates go 1.4 to 1.8 mm into each other carried by the pairs
  - **Cause:** "those nodes pair, the edges at them are not checked"
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "the 6 at offset 0"
- **Item** ([Use and refusals](../packages/galerkin/explicit_dynamics3d.md#use-and-refusals)): XW2; case: a square bar of one cell (5 mm, 10 cells long) at 1 m/s into a block 30 mm in 6³ cells, 20 seeded placements, as a pair and as self-contact; criterion: every run that starts warns before the tip has passed 5 mm; result: **registered, not met as a test of the warning**: contact stops the bar in all 40 runs (its tip stays 0.7 to 1.5 mm above the block), so nothing passes and the silence is right. Post hoc: a bar 3 × 3 mm of one element along its 50 mm standing through the block with both ends outside, moving sideways, warns in 40 of 40 runs (the check before XW also: 40 of 40)
  - **Cause:** "contact stops the bar in all 40 runs"
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "contact stops the bar in all 40 runs"
- **Item** ([Use and refusals](../packages/galerkin/explicit_dynamics3d.md#use-and-refusals)): XW3; case: (a) the pair tests D1 to D7, D3, the tipping and table cases, V1; (b) SC1 to SC9 and HO; (c) the review's correct runs: coarse/fine at cell ratios 5 and 8, above and below; drops of a 4³-cell cube flat, at 45, 80 and 88 degrees, tilted 3 and 2 degrees and on a corner; slides over an edge and side-on; three loose sheets pressed together; a sheet's bent corner; criterion: silent; the bent corner silent unless a run at twice the cells shows a bent skin node inside the flat part deeper than 0.25 of the reference length; result: (a) silent; (c) silent, pair and self-contact; the bent corner warns, and at 24 cells a bent node lies 0.73 mm inside the flat part (above 0.375 mm): the warning is right. **Registered, not met** for (b): SC3(e), dished and domed, warns at 33 and 35 outputs (its coarse face's edges lie 1.35 mm inside the fine block, a contact pressed deeper than a fine cell on purpose), and SC5(b) at one output before its stop (the arms passing through each other)
  - **Cause:** "a contact pressed deeper than a fine cell on purpose"
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "SC3(e), dished and domed"
- **Item** ([Use and refusals](../packages/galerkin/explicit_dynamics3d.md#use-and-refusals)): XW5; case: the check's cost; criterion: at most 1.5 times the check before XW on D17a and on D1 at 40 cells; at most 10 % of D1; result: D1: 1.56 against 1.35 s (1.16 times), 8.3 % of the run. **Registered, not met**: D17a 3.92 against 1.44 s (2.7 times; 0.8 % of the run), measured with another run beside it. Measured beyond the registration: on self-contact over a whole skin the check is far dearer, 4.0 of 9.8 s on SC4's tube (41 %), since most skin edges near the contact have a chord. With the skip added after (Cost, above): D1 0.52 s, 4 % of the run; the tube unchanged; after the review's per-axis search (Cost, above), measured four runs at a time: D1 0.74 s, 3.8 % of the run; D17a 1.94 s, 0.4 % of the run (1.35 times the check before XW; the registered result stands); the tube 2.36 of 7.8 s (30 %)
  - **Cause:** "measured with another run beside it"
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "D17a 3.92 against 1.44 s"
- **Item** ([Validation of contact between deformable bodies](../packages/galerkin/explicit_dynamics3d.md#validation-of-contact-between-deformable-bodies)): D2; Check: Hertz impact of two equal elastic quarter balls, R = 1, approaching at 1e-3 c_0, graded toward the poles at a*/h = 4, 8 and 16; Criterion: finest: t_c within 3 % of 2.868 (m^2/(R* E*^2 V))^(1/5), 4 times the quarter peak within 5 % of 1.283 (E*^2 R* m^3 V^6)^(1/5), both errors decreasing; Measured: **registered, not met**: a*/h = 4: −35.8 % and +40.8 %; 8: −29.6 % and +41.1 %; 16: −18.5 % and +21.0 %; from 8 to 16 both errors decrease, from 4 to 8 the peak's does not; energy ≤ 5.4e-7 of the impact energy, restitution 0.991 to 1.001
  - **Cause:** "the elastic field under the contact is likely under-resolved, which stiffens it"
  - **Next action:** "Next: a mesh fine and uniform up to about 5 a* around the pole, graded beyond."
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "16: −18.5 % and +21.0 %"
- **Item** ([Validation of contact between deformable bodies](../packages/galerkin/explicit_dynamics3d.md#validation-of-contact-between-deformable-bodies)): D4; Check: the contact patch test: two stacked blocks under a uniform pressure, started from the exact state; P_zz and the traction abs(sum of pair forces) over tributary area; Criterion: on 3 x 3 on 4 x 4, 4 x 4 on 6 x 6 and 6 x 6 on 9 x 9 cells: stress within 6 %, traction RMS within 8 %; matching meshes within 1e-6; Measured: 5.4 % and 4.3 %; **registered, not met** for the stress on 4 x 4 on 6 x 6, 6.39 % (traction 7.5 %); 4.0 % and 7.1 %; matching 3.6e-8 and 8.2e-8
  - **Cause:** "the half-weight passes load the other side at interpolated points, which is not the exact load"
  - **Next action:** "Next: a mortar formulation is the remedy the literature gives (Puso and Laursen 2004); it is not planned now."
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "6.39 %"
- **Item** ([Validation of contact between deformable bodies](../packages/galerkin/explicit_dynamics3d.md#validation-of-contact-between-deformable-bodies)): D8; Check: a rigid sphere smaller than the faces (0.1 m cube, 0.05 m cells, R = 0.02 m pressed 0.02 m); Criterion: a: the force within 25 % of the node-resolved mesh (0.05/8 m cells); b: no ContactResolutionWarning; Measured: a: **registered, not met**, 2,693 N against 913 N; b: met (faces are checked; the warning is removed)
  - **Cause:** "one face point carries the whole indentation"
  - **Next action:** "Next: refine the faces to edges of at most half the radius, as Limits says."
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "2,693 N against 913 N"
- **Item** ([Validation of contact between deformable bodies](../packages/galerkin/explicit_dynamics3d.md#validation-of-contact-between-deformable-bodies)): D11; Check: seven injected defects; Criterion: each caught by its criterion; Measured: five caught; **registered, not met** for (d) and (f), below
  - **Cause:** "without the pair term the injected run's step is not cut, and at D7's instant no pair is closed, so D7 sees only the element bound"
  - **Next action:** "Next: judge D7 at an instant with closed pairs chosen from the run, and give D3 a corner impact."
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "five caught"
- **Item** ([Validation of contact between deformable bodies](../packages/galerkin/explicit_dynamics3d.md#validation-of-contact-between-deformable-bodies)): - Under amendment 3 the gate (n = 4, kappa = 1: <= 5e-3 K0, not growing as the step is refined) is **registered, not met**: 4.45, 4.44 and 4.48 % at steps 1, 1/2 and 1/4. The hold removes the losses (0.06 % of K0 left) and uncovers late first detections: nodes off the footprint and below the other face's plane slide under its rim as the faces spread and arrive penetrated (+4.6 %). Reported: 2.90 % (n = 2), 3.20 % (n = 8), 0.11 % (kappa = 0.25), 3.66 % (kappa = 4).
  - **Cause:** "The hold removes the losses (0.06 % of K0 left) and uncovers late first detections"
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "4.45, 4.44 and 4.48 % at steps 1, 1/2 and 1/4"
- **Item** ([Validation of contact between deformable bodies](../packages/galerkin/explicit_dynamics3d.md#validation-of-contact-between-deformable-bodies)): - D16, a block sliding off a table's edge under gravity: support force +0.58 % of m g while its centre of mass is over the table (bound 2 %; +0.22 % without the hysteresis), free fall after the last pair to 5e-12, balance 1.9e-5 of the work of gravity, three pairs released with 1.1e-6 J. The registered sentence for b was ambiguous: read as "no force once the footprints overlap by at most RELEASE", forces of up to 1.9 N remain while the block pivots on the edge (not met; 2.2 N without the hysteresis); read as "no force once the footprints are apart by more than RELEASE", it is met (the last force at 0.757 s, as the trailing edge clears the table's edge).
  - **Cause:** "The registered sentence for b was ambiguous"
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "forces of up to 1.9 N remain while the block pivots on the edge"
- **Item** ([Validation of contact between deformable bodies](../packages/galerkin/explicit_dynamics3d.md#validation-of-contact-between-deformable-bodies)): - Slow tests, 211 s in all: D1 66 s (budget 240 s), D6 59 s (120 s), D7 18 s (60 s); **registered, not met** for D4 with D4-g, 68 s against 30 s.
  - **Cause:** "The D4 test relaxes five mesh pairs for 60 axial transit times each"
  - **Next action:** "Next: fewer relaxation transits for D4 once the relaxation on its unlike meshes is measured"
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "68 s against 30 s"
- **Item** ([Validation of contact between deformable bodies](../packages/galerkin/explicit_dynamics3d.md#validation-of-contact-between-deformable-bodies)): - D2: **registered, not met**, 147 s, 580 s and 2,435 s against 300 s; the finest runs as a study.
  - **Cause:** "D2 needs thousands of steps on a mesh whose smallest cell is a*/16"
  - **Next action:** "Next: fewer relaxation transits for D4 once the relaxation on its unlike meshes is measured; for D2, the mesh named in its note."
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "147 s, 580 s and 2,435 s against 300 s"
- **Item** ([Self-contact](../packages/galerkin/explicit_dynamics3d.md#self-contact)): - **Held out** (HO, registered after the review and before any run, not used to set the constants; among the slow tests since the depth check (XW) lengthened the others): a 10 mm cube in 2 × 2 × 2 cells dropped at 1 m/s onto a block 30 × 30 × 10 mm as one tag, against the declared pair (the cube's skin, the block's top); its final velocity within 0.03 m/s of the pair's (HO-a), both energy errors at most 1e-2 (HO-b), both rebounding (HO-c), the cube gone from the block at the end. The review amended the case after its first run: the cube 1.3 mm in x and 0.7 mm in y off the centre, where its nodes had lain on the block's, and HO-c and the end condition added. The first run: flat 0.038 m/s, tilted 0.0048 (energy 2.4e-2), edge 0.0147, corner 0.0002. As amended: flat 0.0076 m/s, edge 0.0036, corner 0.0012, every energy error at most 2.1e-3, all rebounding and gone from the block. **Registered, not met**: tilted, 0.0325 m/s (0.881 against 0.849).
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "0.0325 m/s"
- **Item** ([Self-contact](../packages/galerkin/explicit_dynamics3d.md#self-contact)): SC4; case: a tube (r 10 mm, wall 1 mm, 3,072 tetrahedra, E 1e5 Pa) thrown flat at 3 m/s per half, kappa 4, safety_factor 0.5; criterion: the inner walls above 1.5 times a slab pair's gap; no crossing warning; energy 1e-2; the control beyond 5 times the bound; one step's approach at most 0.5 `FIRST_DEPTH` of the reference length; result: −105 µm against −138 µm; none; 7.5e-3; −2.58 mm (18.7 times); **registered, not met**: 75 µm against 62 µm (the case is not changed)
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "75 µm against 62 µm"
- **Item** ([Self-contact](../packages/galerkin/explicit_dynamics3d.md#self-contact)): SC6; case: the cost; criterion: SC2's tag at most 2 times its pair per step; the cantilever at most 2 times no contact; 1e5 tetrahedra reported; result: **registered, not met**: 2.1 to 2.5 over repeated medians of three (a first measurement gave 1.55 with the pair timed cold); **registered, not met**: 3.83 (the reviewer expected it); 234 against 163 ms/step on 100,800 tetrahedra (1.44)
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "3.83"
- **Item** ([Self-contact](../packages/galerkin/explicit_dynamics3d.md#self-contact)): SC8; case: the V2 crossing beams as one tag; as one body, joined by a post; criterion: warns; result: warns (6 edges at 3 ms); **registered, not met, not built**: the beams' far ends are 50 mm apart in x and in y, which a straight post cannot join
  - **Cause:** "the beams' far ends are 50 mm apart in x and in y, which a straight post cannot join"
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "not built"
- **Item** ([Self-contact](../packages/galerkin/explicit_dynamics3d.md#self-contact)): - **Limits.** No edge-to-edge self-contact; a crossing between the nodes is named by `EdgeCrossingWarning` (above), except at a node that pairs (XW1, registered, not met). A node does not pair with a triangle that contains it, nor with one it does not look toward (-n_v . n_T below 0.05): the flanks of a fold sharper than a cell at a vertex, or of a notch that meets at its root, are not seen. The facing and beside tolerances are fixed numbers, set on the cases above. Next to the root of a fold the element holding a node can share a vertex with the node's own neighbours, and then the nearest of them may be taken.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "except at a node that pairs"
- **Item** ([Validation of bulk viscosity](../packages/galerkin/explicit_dynamics3d.md#validation-of-bulk-viscosity)): BV2; Check: 400 m/s, 100, 200, 400 cells; Bound: within 3 % on 400 cells; errors decreasing; Result: **registered, not met**: +13.4, +5.8, +3.44 % (decreasing); without the option +29.7, +17.0, +10.1 %
  - **Cause:** "The error on 400 cells is 3.44 % against 3 %, and the front is 7 cells wide: the defaults widen it more than registered."
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "+13.4, +5.8, +3.44 %"
- **Item** ([Validation of bulk viscosity](../packages/galerkin/explicit_dynamics3d.md#validation-of-bulk-viscosity)): BV3; Check: width of the front, 400 cells, 400 m/s; Bound: 10-90 % rise over 3 to 5 cells; Result: **registered, not met**: 7 cells (5 without the option)
  - **Cause:** "The error on 400 cells is 3.44 % against 3 %, and the front is 7 cells wide: the defaults widen it more than registered."
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "7 cells (5 without the option)"
- **Item** ([Validation of bulk viscosity](../packages/galerkin/explicit_dynamics3d.md#validation-of-bulk-viscosity)): BV4; Check: smooth elastic pulse, 20 cells per wavelength, 10 wavelengths; Bound: amplitude loss < 1 %; arrival within 1 %; Result: **registered, not met**: 0.829 of the peak, arrival +1.13 %; without the option 0.905 and +1.35 %
  - **Cause:** "Without the option the scheme keeps only 0.905 of the pulse (its dispersion at 20 cells per wavelength), so a 1 % bound cannot be met with any viscosity."
  - **Next action:** "Use it for shocks, not to carry waves."
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "0.829 of the peak"
- **Item** ([Stress output](../packages/galerkin/explicit_dynamics3d.md#stress-output)): ST3; case: a thick cylinder a = 10, b = 20 mm in plane strain (ν = 0.3), inner pressure ramped over 30 transits and held for 30; (nr, nt) = (2, 24), (4, 48), (8, 96); criterion: the rms of (σ − Lamé at each element's centroid radius)/p at most 5 % on the finest mesh, decreasing; the nodal average decreasing; result: decreasing, the nodal average too (rr 0.352, 0.159, 0.065; tt 0.210, 0.081, 0.032). **Registered, not met**: on the finest mesh σ_rr 7.4 % and σ_θθ 10.2 % of p (24.9, 13.9, 7.4 % and 32.7, 19.3, 10.2 %: first order, as P1 stresses are). The rms is over all elements: the band 1.5 ± 0.1 named first has no centroid on the coarsest mesh. In the review's band 1.5 ± 0.25 (144, 576 and 2,304 elements): rr 13.1, 10.9, 5.9 % and tt 22.3, 14.6, 7.7 %, also above 5 %
  - **Cause:** "first order, as P1 stresses are"
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "on the finest mesh σ_rr 7.4 % and σ_θθ 10.2 % of p"
- **Item** ([Stress output](../packages/galerkin/explicit_dynamics3d.md#stress-output)): ST5; case: (a) the ST2 bar with J2 and linear hardening (σ_y = 0.01 E, H = 0.1 E); (b) the Taylor bar; criterion: (a) at rest, J_n × von Mises within 1 % of σ_y + H ep in the yielded elements; (b) J_n × von Mises at most σ_y + H ep + 1e-6 σ_y; result: (b) met (J_n × von Mises within 1e-15 of the flow stress; largest 1/J_n 1.0255), and the flowing elements lie on it. Amended: judged with J_n, not the element's J (above). **Registered, not met** for (a): K/W is 1.4e-6 at the end, against 1e-6, and J_n × von Mises lies 0.908 to 1.000 of the flow stress. The elements unloaded elastically while the damping took out the ramp's overshoot; every element is yielded, and none lies above
  - **Cause:** "The elements unloaded elastically while the damping took out the ramp's overshoot"
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "K/W is 1.4e-6 at the end, against 1e-6, and J_n × von Mises lies 0.908 to 1.000 of the flow stress"
- **Item** ([Stress output](../packages/galerkin/explicit_dynamics3d.md#stress-output)): ST7; case: the cost; criterion: (a) 56 B per element per snapshot; (b) a snapshot's stress at most one internal-force evaluation (48,000 tetrahedra); (c) a history at 10 points at most 5 % of C1 at n = 160; (d) the output off is free; result: (a) met; (c) met (80.2 s against 81.4 and 79.4 s); (d) met (the digests). **Registered, not met** for (b): elastic 1.07 times, plastic 0.02
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "elastic 1.07 times"
- **Item** ([Limits](../packages/galerkin/explicit_dynamics3d.md#limits)): - **Waves shorter than the mesh carries.** With linear elements and a lumped mass a short wave falls behind a long one, so that a pulse spreads and its peak falls: in a bar of 200 elements a smooth pulse 6, 10 and 16 elements long kept 0.52, 0.78 and 0.97 of its peak, and one that enters a slower material becomes shorter there. A run gives a `WavelengthWarning` when a wave of the middle frequency of a load or a prescribed motion (half of the spectral energy of its history lies above it) falls behind by more than 0.05 rad on one way through the body, (k h)²/24 · k L summed over the regions. The wave speed is that of a bar, √(E/ρ). It is the slower shear speed √(G/ρ) when more than a tenth of the drive's square is along the face it acts on (a body force: along the held faces), about 18° from the normal. A pulse or vibration that stands on a steadier load is looked at by itself, its lag times its part of the load. A uniform body force counts by the velocity that it gives while a wave crosses the body and returns, and only in directions that a face is held in. In 40 random bars of one or two materials all 16 whose peak was more than 10 % off were reported, and 3 of the 16 within 3 %; two of those three arrived late, with the right peak. In 36 random blocks of 8 to 14 elements a side, loaded on one face along its normal, across it or slanted and compared with elements of half the size, 13 of the 17 whose peak differed by more than 10 % were reported, and 1 of the 7 within 3 %. The 4 not reported (by 11 to 25 %) all had a load with sudden edges: the middle frequency follows the length of a load, not how fast it comes on. None with a smooth pulse or a few cycles was missed. A `mechanics.explicit_dynamics3d` document says of such a load that [its front rings](../packages/simcase/mechanics_explicit3d.md#step-fronts-ring). **Registered criterion not met:** at most 10 % of the bars right within 3 % were to be reported, and none of the blocks off by more than 10 % missed. In 40 new random bars with a pulse, a burst or a vibration on a steady traction all 4 off by more than 10 % were reported, and with 20 held bars under such body forces 1 of the 28 whose whole history was right within 5 %. A steady load, however suddenly applied, is not reported, though its front is smeared all the same. Impacts, initial velocities, moving rigid surfaces and later reflections are not looked at: there, compare two meshes.
  - **Cause:** "the middle frequency follows the length of a load, not how fast it comes on"
  - **Next action:** "there, compare two meshes"
  - **Impact:** 3D explicit finite-strain dynamics (central difference, lumped mass): not established: "at most 10 % of the bars right within 3 % were to be reported, and none of the blocks off by more than 10 % missed"

### [fatigue.md](../packages/galerkin/fatigue.md)

- **Item** ([Validation](../packages/galerkin/fatigue.md#validation)): Registered, not met: the 1e-14 relative criterion for a shifted map a·x + c. Rounding the mapped input gives a range error of up to 9.9e-13 (relative) on a nearly cancelling range at a = 3.7, c = −40. The counted reversal pairs and counts stay identical. Every range and mean stays within 2.1e-16 × (|a| max|x| + |c|), and a post hoc test bounds this at 1e-15.
  - **Cause:** "Rounding the mapped input gives a range error of up to 9.9e-13 (relative) on a nearly cancelling range at a = 3.7, c = −40."
  - **Next action:** "a post hoc test bounds this at 1e-15"
  - **Impact:** Fatigue life from a load history: not established: "the 1e-14 relative criterion for a shifted map a·x + c"

### [finite_strain_plasticity3d.md](../packages/galerkin/finite_strain_plasticity3d.md)

- **Item** ([Validation](../packages/galerkin/finite_strain_plasticity3d.md#validation)): F1; Check: uniaxial stress on a 2 × 2 × 2 block, rollers, stretch 1 → 1.5 then elastic unloading, and 1 → 0.7; H = 0 and 10 GPa; P1, full, MD; against R2; Criterion: displacement, Cauchy stress, ep, Cp^-1, reaction ≤ 1e-10; Measured: ≤ 5.0e-11 on SkylakeX; on Haswell the Cauchy stress of MD, H = 0, tension is 2.0e-10, every other value ≤ 1e-10; **registered, not met** (one case on Haswell)
  - **Cause:** "K/sigma_y ≈ 1300 turns the last digits of the displacement into the stress"
  - **Next action:** not documented
  - **Impact:** 3D finite-strain J2 (von Mises) plasticity: not established: "on Haswell the Cauchy stress of MD, H = 0, tension is 2.0e-10"
- **Item** ([Validation](../packages/galerkin/finite_strain_plasticity3d.md#validation)): F4; Check: small-strain limit against `solve_j2_plasticity_3d` (H = 10 GPa; full P2): uniaxial block (P1), pure shear (P2), sphere n = 4 (curved P2); amplitudes 16, 8, 4, 2 εy; Criterion: d ≤ 10 × the largest strain; log₂ of each consecutive ratio in [0.8, 1.2]; Measured: bound: met for every case (largest d/strain 8.5, pure-shear stress); order: met for the displacement (uniaxial 1.01–1.08, sphere 0.90–0.95) and the sphere stress (1.03–1.10); not met for the pure-shear stress (1.73–1.87) and ep (0.69–1.85), the uniaxial stress (0.63–1.33) and ep (0.41–0.89) and the sphere ep (0.55–0.85); the pure-shear displacement is identical to rounding; **registered, not met** (order clause, 5 of 9)
  - **Cause:** "The pure-shear stress differs at second order"
  - **Next action:** "The test asserts the bound for every case and the order for the three pairs where it holds."
  - **Impact:** 3D finite-strain J2 (von Mises) plasticity: not established: "not met for the pure-shear stress (1.73–1.87)"
- **Item** ([Validation](../packages/galerkin/finite_strain_plasticity3d.md#validation)): F5c; Check: Newton order estimates q on the sphere n = 4 G1 paths (P1, full, MD): triples of scaled residuals in (1.24e-10, 1e-1]; Criterion: ≥ 90 % with q ≥ 1.8; ≥ 10 triples; Measured: 231 triples; q ≥ 1.8: full 98 %, P1 36 %, MD 53 % (pooled 60 %); **registered, not met** (share)
  - **Cause:** "reaches 2 only asymptotically"
  - **Next action:** not documented
  - **Impact:** 3D finite-strain J2 (von Mises) plasticity: not established: "q ≥ 1.8: full 98 %, P1 36 %, MD 53 % (pooled 60 %)"
- **Item** ([Validation](../packages/galerkin/finite_strain_plasticity3d.md#validation)): B; Check: both OpenBLAS kernels, Haswell and SkylakeX; Criterion: the same verdicts; Measured: F1 differs (above); **registered, not met**
  - **Cause:** "so it is rounding, not convergence"
  - **Next action:** not documented
  - **Impact:** 3D finite-strain J2 (von Mises) plasticity: not established: "F1 differs (above)"
- **Item** ([Coarse meshes in bending](../packages/galerkin/finite_strain_plasticity3d.md#coarse-meshes-in-bending)): A bar one element thick also moves sideways when it is only pulled, by up to 0.57 of its largest displacement (alternating diagonals, Poisson ratio 0.45), and neither this measure (at most 0.056 there) nor the warning of documents sees it. **Registered, not met:** a warning for it was to catch 95 % of the wrong answers with at most 5 % false ones; the best of three candidates caught 80 % of 231 on bars 3 and 5 times as long as thick, so there is none.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D finite-strain J2 (von Mises) plasticity: not established: "the best of three candidates caught 80 % of 231"

### [fracture2d.md](../packages/galerkin/fracture2d.md)

- **Item** ([Validation](../packages/galerkin/fracture2d.md#validation)): Not met, and reported rather than asserted:
  - **Cause:** not documented
  - **Next action:** "A second registration, also made before its results, checked by `tests/galerkin/test_fracture2d_thermal_retry.py`, does not replace the two unmet rows"
  - **Impact:** Crack-tip J-integral and stress intensity factors (2D): not established: "Not met, and reported rather than asserted"
- **Item** ([Validation](../packages/galerkin/fracture2d.md#validation)): - loads that add (not met): with the shear reversed so the thermal and shear K_II add, J against (K_I² + K_II²)/E′ is 2.51e-3 (plane strain) and 3.92e-3 (plane stress), within 2e-2, but a doubled thermal term in plane strain moves it only to 9.47e-3, not above 2e-2, so this check does not detect that fault
  - **Cause:** "doubling the thermal terms raises J by 0.620 and (K_I² + K_II²)/E′ by 0.633 of the correct J, so their difference hardly moves"
  - **Next action:** "The same fault is caught by the first registration's checks"
  - **Impact:** Crack-tip J-integral and stress intensity factors (2D): not established: "loads that add (not met)"

### [fracture3d.md](../packages/galerkin/fracture3d.md)

- **Item** ([Accuracy against closed forms](../packages/galerkin/fracture3d.md#accuracy-against-closed-forms)): Registered, not met on the unstructured mesh: K of the circular crack in shear with h = a/10 is 2.61 % off (limit 2 %). The main cause is the irregular arrangement of the elements around the front: with the elements within 0.35 a of the front repeated along it and the rest of the mesh left free, the error fell from 2.56 to 0.87 % (mean of five Gmsh meshes).
  - **Cause:** "The main cause is the irregular arrangement of the elements around the front"
  - **Next action:** "Repeat the elements along the front if you can."
  - **Impact:** J-integral and stress intensity factors along a 3D crack front: not established: "K of the circular crack in shear with h = a/10 is 2.61 % off (limit 2 %)"

### [frame3d.md](../packages/galerkin/frame3d.md)

- **Item** ([Validation of the nonlinear solve](../packages/galerkin/frame3d.md#validation-of-the-nonlinear-solve)): gate: G10; case: Newton order on the bend, 8 elements, 6 steps, the last iteration triple above 100 times the rounding floor F; registered threshold: ≥ 1.8 in every step; measured (the larger of the two kernels): **registered, not met**: 0.33, −4.67, −0.19, −0.03, 0.12, 0.26; verdict: not met
  - **Cause:** "No triple above the floor lies in that last phase, so the estimate measures the pre-asymptotic iterations"
  - **Next action:** "a convergence-order measure that does not rest on the pre-asymptotic residual, registered before it is used"
  - **Impact:** 3D frames: beams and truss bars: not established: "Newton order on the bend, 8 elements, 6 steps"
- **Item** ([Validation of the nonlinear solve](../packages/galerkin/frame3d.md#validation-of-the-nonlinear-solve)): **G10 is registered, not met.** The order estimate needs three successive scaled residuals above 100 F.
  - **Cause:** "No triple above the floor lies in that last phase, so the estimate measures the pre-asymptotic iterations"
  - **Next action:** "a convergence-order measure that does not rest on the pre-asymptotic residual, registered before it is used"
  - **Impact:** 3D frames: beams and truss bars: not established: "The order estimate needs three successive scaled residuals above 100 F"
- **Item** ([Validation of plastic hinges](../packages/galerkin/frame3d.md#validation-of-plastic-hinges)): check: P8; case: the span warning: the propped cantilever under uniform q warns at every n; its ratio falls with n; result: warns at every n; ratio 1.04, 1.04125, 1.00925, 1.0031, 1.00036 for n = 2, 4, 8, 16, 32: **registered, not met** from 2 to 4. Both n put the span hinge at the node L/2 (the best node at both), so the moment diagram at collapse is the same and the stations of n = 4 sample nearer its peak
  - **Cause:** "Both n put the span hinge at the node L/2 (the best node at both), so the moment diagram at collapse is the same and the stations of n = 4 sample nearer its peak"
  - **Next action:** not documented
  - **Impact:** 3D frames: beams and truss bars: not established: "its ratio falls with n"
- **Item** ([Validation](../packages/galerkin/frame3d.md#validation)): check: S9; case: cantilever, L/h = 1000, against Euler–Bernoulli; result: **registered, not met**: 1.9e-7 (gate 1e-9). The difference is exactly the shear term E/(4κG)(h/L)², which a correct Timoshenko element keeps. Against the Timoshenko closed form: 4e-16 and 5e-13 with 1 and 10 elements (post hoc)
  - **Cause:** "The difference is exactly the shear term E/(4κG)(h/L)², which a correct Timoshenko element keeps"
  - **Next action:** not documented
  - **Impact:** 3D frames: beams and truss bars: not established: "cantilever, L/h = 1000, against Euler–Bernoulli"
- **Item** ([Validation](../packages/galerkin/frame3d.md#validation)): check: E1; case: the faster assembly (one COO build, shared element matrices, a symmetric ordering of the sparse factorization) against the earlier engine on nine frames, per family; result: ≤ 1e-12 on eight of them; the 9 × 9 × 6 space grid's mode shapes **registered, not met**: 2.6e-12 (gate 1e-12), its frequencies 1.1e-13. The stiffness matrices differ by 1.3e-16 and the eigenvectors of close modes amplify that (post hoc: the earlier engine moved by 1.8e-13 with its members reordered). Measured once, when the change was made, against the engine of commit 4e0991443. Next: the comparison is not repeated; `tests/galerkin/test_frame3d_assembly_speed.py` checks every assembled matrix against a member-by-member sum (1e-14) and a sparse grid's nodal equilibrium
  - **Cause:** "The stiffness matrices differ by 1.3e-16 and the eigenvectors of close modes amplify that"
  - **Next action:** "the comparison is not repeated; `tests/galerkin/test_frame3d_assembly_speed.py` checks every assembled matrix against a member-by-member sum (1e-14) and a sparse grid's nodal equilibrium"
  - **Impact:** 3D frames: beams and truss bars: not established: "the 9 × 9 × 6 space grid's mode shapes"
- **Item** ([Validation](../packages/galerkin/frame3d.md#validation)): check: E2; case: time of a 16 × 16-bay, 10-storey space grid of 8,330 members with line loads on its beams, one thread (before the faster assembly: static 30.2 s, six modes 31.9 s); result: static **registered, not met**: median 5.1 s over eight runs, 4.1 to 6.0 s (gate 5 s); six modes median 9.1 s, 8.1 to 10.9 s (gate 10 s). The sparse factorization is about half of the static time. Next: the factorization is revisited after the study of a compiled direct solver
  - **Cause:** "The sparse factorization is about half of the static time"
  - **Next action:** "the factorization is revisited after the study of a compiled direct solver"
  - **Impact:** 3D frames: beams and truss bars: not established: "time of a 16 × 16-bay, 10-storey space grid of 8,330 members"
- **Item** ([Validation](../packages/galerkin/frame3d.md#validation)): check: M-S1; case: cantilever L/h = 10, h/b = 5, against [`buckling3d`](../packages/galerkin/buckling3d.md) (P2, extrapolated); result: 2 %: **4.0 %: registered, not met**
  - **Cause:** "the clamp of the solid keeps its end section from warping, which the beam leaves free."
  - **Next action:** "There is no plan to add warping stiffness."
  - **Impact:** 3D frames: beams and truss bars: not established: "cantilever L/h = 10, h/b = 5, against"
- **Item** ([Validation](../packages/galerkin/frame3d.md#validation)): check: M-I1; case: injected faults seen by M-L1, M-L2 or M-L5 at 10 times their gates; result: shear terms left out and rotations per member: seen; **sign of the moments: registered, not met** (these cases do not depend on it; M-L3 is off by 0.9 and M-L6 by 33 %)
  - **Cause:** "these three cases are the same for either sign of the moments, so they were the wrong ones to register"
  - **Next action:** "no change is planned."
  - **Impact:** 3D frames: beams and truss bars: not established: "sign of the moments"

### [fsi.md](../packages/galerkin/fsi.md)

- **Item** ([Solid dynamics](../packages/galerkin/fsi.md#solid-dynamics)): - The frequency (bound 0.5 %) is **registered, not met**. Our frequency over the last period on B3 is 1.0911 Hz.
  - **Cause:** "The start from rest excites higher modes besides the first, so a frequency taken from one period carries that spread"
  - **Next action:** not documented
  - **Impact:** 2D fluid–structure interaction: not established: "The frequency (bound 0.5 %) is **registered, not met**"
- **Item** ([Generalized-α](../packages/galerkin/fsi.md#generalized-α)): Check: D2, the highest mode of a clamped bar (linear amplitude), started from rest with a wrong acceleration, ωΔt = 1000; Registered: over 20 steps, consecutive ratios of the modal acceleration within ±0.03 of −ρ∞ at ρ∞ = 0.8 and 0.5; Measured: from −2.24 to 1.00 (ρ∞ = 0.8) and from −1.25 to 1.00 (ρ∞ = 0.5); Verdict: **not met**
  - **Cause:** "D2 misses because generalized-α places all three roots of a stiff mode near −ρ∞"
  - **Next action:** not documented
  - **Impact:** 2D fluid–structure interaction: not established: "consecutive ratios of the modal acceleration within ±0.03 of −ρ∞"
- **Item** ([Validation](../packages/galerkin/fsi.md#validation-1)): Check: E, order; Registered: δ falls with order ≥ 1.5 over Δt = 0.01, 0.005, 0.0025; Registered method: **not met**: 2.44e-3, 2.30e-3, 2.55e-3; With restarts: **not met**, the same
  - **Cause:** "its cause at small Δt is not established"
  - **Next action:** not documented
  - **Impact:** 2D fluid–structure interaction: not established: "δ falls with order ≥ 1.5 over Δt = 0.01, 0.005, 0.0025"
- **Item** ([Validation](../packages/galerkin/fsi.md#validation-1)): Check: T; Registered: order ≥ 1.7 of the tip u_y at 0.5 s over Δt down to 0.00125; Registered method: **not decidable**: the Δt = 0.00125 run fails at t = 0.344 s (solid Newton); With restarts: **not decidable**: the same, after 2 restarts
  - **Cause:** "The registered failures are of the coupling at its default tolerance: an iterate loads the solid beyond what its Newton step converges from"
  - **Next action:** not documented
  - **Impact:** 2D fluid–structure interaction: not established: "order ≥ 1.7 of the tip u_y at 0.5 s"
- **Item** ([Validation](../packages/galerkin/fsi.md#validation-1)): Check: M; Registered: frequency within 2 % of Re ω at p = 1, Δt = 0.004; Registered method: **not met**: the coupling fails at t = 0.252 s; With restarts: **not met**: fails at t = 0.172 s
  - **Cause:** "The registered failures are of the coupling at its default tolerance: an iterate loads the solid beyond what its Newton step converges from"
  - **Next action:** not documented
  - **Impact:** 2D fluid–structure interaction: not established: "frequency within 2 % of Re ω at p = 1, Δt = 0.004"
- **Item** ([Validation](../packages/galerkin/fsi.md#validation-1)): Check: M′; Registered: IQN-ILS converges at every step, and needs fewer iterations than Aitken; Registered method: **not met**; Aitken fails at t = 0.012 s; With restarts: **not met**; Aitken fails at t = 0.008 s
  - **Cause:** "The registered failures are of the coupling at its default tolerance: an iterate loads the solid beyond what its Newton step converges from"
  - **Next action:** not documented
  - **Impact:** 2D fluid–structure interaction: not established: "IQN-ILS converges at every step, and needs fewer iterations than Aitken"
- **Item** ([Validation](../packages/galerkin/fsi.md#validation-1)): Check: S; Registered: FSI1 from rest with a ramped inflow, Δt = 0.5, to 30 s, equals the steady result to 1e-4; Registered method: **not met**: u_x(A) +2.0e-3, u_y(A) −2.9e-4, drag −1.6e-6, lift +1.8e-3; With restarts: —
  - **Cause:** "S misses because Newmark's average-acceleration rule has no numerical damping"
  - **Next action:** not documented
  - **Impact:** 2D fluid–structure interaction: not established: "equals the steady result to 1e-4"
- **Item** ([Limits](../packages/galerkin/fsi.md#limits)): - **Refining the time step can make the result worse.** On E with the recommended settings, the energy defect is about 1.4e-3 of the start energy at Δt 0.01, 0.005 and 0.0025. At Δt 0.00125 the energy grows from t ≈ 0.34 s, although no work enters from outside. By t = 0.5 s the energy held plus that dissipated is about 290 times the start energy; the energy held, mostly in the solid, is about 270 times. The tip's time order is therefore not met (0.65). The cause is the transfer at the interface edge midpoints. The fluid's interface edges are straight, so the fluid sees only the motion of the solid's interface vertices, while the solid's P2 edge midpoints receive the fluid's midpoint force. The work of that force on the bowing of an edge enters the solid with no counterpart in the fluid. Below a critical Δt that high-frequency mode grows; numerical damping on either side (ρ∞ = 0, or backward Euler in the fluid) only moves the critical step. In a diagnostic run, sending each midpoint force half to each end vertex removed the growth down to Δt 0.000625. That is the transpose of the velocity interpolation, an energy-consistent transfer, and it is being validated as the fix. Until it lands, check the energy balance of a run (`interface_power_solid` against `interface_power_fluid`) when you refine Δt.
  - **Cause:** "The cause is the transfer at the interface edge midpoints."
  - **Next action:** "Until it lands, check the energy balance of a run (`interface_power_solid` against `interface_power_fluid`) when you refine Δt."
  - **Impact:** 2D fluid–structure interaction: not established: "The tip's time order is therefore not met (0.65)"

### [fsi3d.md](../packages/galerkin/fsi3d.md)

- **Item** ([Validation](../packages/galerkin/fsi3d.md#validation)): Check: the extension of an affine motion held on the boundary, on a Kuhn grid with its interior nodes moved at random (volumes 0.26 to 1 of the largest); Registered: reproduced within 1e-12; Measured: uniform stiffness 3.8e-16; default 1/volume stiffness 2.5e-2; Verdict: uniform stiffness: met (3.8e-16); default 1/volume stiffness: 2.5e-2, **registered, not met**
  - **Cause:** "which do not cancel there"
  - **Next action:** not documented
  - **Impact:** 3D steady fluid–structure interaction: not established: "default 1/volume stiffness: 2.5e-2, **registered, not met**"
- **Item** ([Validation](../packages/galerkin/fsi3d.md#validation)): Check: S-a, B1: u_x(A), u_y(A), drag, lift against 2D; Registered: each within 1 %; Measured: u_x +0.14 %, u_y −1.84 %, drag −0.007 %, lift −0.11 % (with Tᵀ: +0.46 %, −1.81 %, −0.008 %, −0.12 %); Verdict: u_x, drag, lift met; u_y **registered, not met** (1.84 %; cause: the flow's load on the bar, whose lift is 0.85 % lower on the slab)
  - **Cause:** "The difference is in the flow's load on the bar on the split prisms, a discretization error."
  - **Next action:** not documented
  - **Impact:** 3D steady fluid–structure interaction: not established: "u_y **registered, not met** (1.84 %"
- **Item** ([Validation](../packages/galerkin/fsi3d.md#validation)): Check: S-b, the 3D–2D difference at B2 against B1, each quantity; Registered: smaller at B2; Measured: no B2 state; Verdict: **not decidable**: the iterative solve stalls on this mesh (edge ratio 43.6; the engine is validated to 4)
  - **Cause:** "the iterative solve stalls on this mesh (edge ratio 43.6; the engine is validated to 4)"
  - **Next action:** not documented
  - **Impact:** 3D steady fluid–structure interaction: not established: "S-b, the 3D–2D difference at B2 against B1, each quantity"
- **Item** ([Validation](../packages/galerkin/fsi3d.md#validation)): Check: S-c, max \|u_z\| / max \|u\| of the fluid; Registered: ≤ 1e-2 at B1 and B2, smaller at B2; Measured: B1 1.55e-3; no B2 state; Verdict: B1 met; B2 part **not decidable**: the iterative solve stalls on this mesh (edge ratio 43.6; the engine is validated to 4)
  - **Cause:** "the iterative solve stalls on this mesh (edge ratio 43.6; the engine is validated to 4)"
  - **Next action:** not documented
  - **Impact:** 3D steady fluid–structure interaction: not established: "B2 part **not decidable**"
- **Item** ([Validation](../packages/galerkin/fsi3d.md#validation)): At B2 (140,696 flow unknowns) the registered linear solver, "gmres" (fixed in advance because "direct" took 49 min and 9.2 GiB at 115,700 unknowns in the 3D Navier–Stokes record), does not converge: in the first flow solve of the first coupling iteration GMRES reaches its 1000 iterations at a relative residual of 1.4e-8 against the inexact Newton target 6.7e-11, after 21 minutes. The slab's cells are stretched: the depth 0.05 m against edges of about 1 mm near the body gives an edge ratio of 43.6 (20.6 on B1), and `solve_navier_stokes_3d` does not validate "gmres" above 4. "direct" there is estimated at about 14 GiB, beyond the registered 4 GB. So S-b and the B2 part of S-c are not decidable as registered; the 2D reference at B2 (u_x 2.26923e-5, u_y 8.13825e-4, drag 14.28984, lift 0.764612) was computed. A second registration, made after the B1 results, asked for the B2 footprint extruded into enough layers that every tetrahedron's edge ratio is at most 4, within 4 GB. A check of the mesh alone, before any solve, shows that no number of equal layers reaches it: the footprint's edges range from 1.1 mm to 54 mm, so a layer thickness suits only part of it; the smallest edge ratio, 7.25, comes with layers of about 7.6 mm, and 6 or 7 layers (edge ratio 7.8, 7.7) give 600,000 to 700,000 flow unknowns. It was not run. `solve_fsi_steady_3d` now warns before the first solve when "gmres" meets an edge ratio above 4.
  - **Cause:** "The slab's cells are stretched"
  - **Next action:** "`solve_fsi_steady_3d` now warns before the first solve when "gmres" meets an edge ratio above 4."
  - **Impact:** 3D steady fluid–structure interaction: not established: "So S-b and the B2 part of S-c are not decidable as registered"
- **Item** ([Limits](../packages/galerkin/fsi3d.md#limits)): - S-a for u_y(A) is registered and not met at B1 (−1.84 % against 1 %). It is the fluid mesh's discretization error: halving the near-body cell size reduces the bar lift difference from −1.29 % to −0.38 % (post hoc). S-b, which was to show that difference fall on B2, is not decidable: the iterative solve stalls on the B2 slab (edge ratio 43.6; the engine is validated to 4), and "direct" would need about 14 GiB. Equal layers cannot bring a footprint whose edges range by a factor of 47 to an edge ratio of 4 (the best is 7.25). A thin slab with a graded footprint needs "direct".
  - **Cause:** "It is the fluid mesh's discretization error"
  - **Next action:** "A thin slab with a graded footprint needs "direct"."
  - **Impact:** 3D steady fluid–structure interaction: not established: "S-a for u_y(A) is registered and not met at B1"
- **Item** ([Limits](../packages/galerkin/fsi3d.md#limits)): - The default 1/volume mesh stiffness does not reproduce an affine motion on unequal element volumes (2.5e-2 on a perturbed grid; registered, not met, see Validation); `mesh_stiffness="uniform"` does.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D steady fluid–structure interaction: not established: "The default 1/volume mesh stiffness does not reproduce an affine motion on unequal element volumes"

### [fsi3d_transient.md](../packages/galerkin/fsi3d_transient.md)

- **Item** ([Validation](../packages/galerkin/fsi3d_transient.md#validation)): Check: U-dyn, energy: the same run, 100 steps; Registered: the quadratic energy ½vᵀMv + ½uᵀK₀u constant to 1e-8; Measured: 5.7e-8; the St. Venant–Kirchhoff energy W + ½vᵀMv is constant to 9.1e-12; Verdict: **registered, not met** (5.7e-8): the quadratic energy is not an invariant of the nonlinear solid; its variation is of the order of the strain
  - **Cause:** "the quadratic energy is not an invariant of the nonlinear solid"
  - **Next action:** not documented
  - **Impact:** 3D transient fluid–structure interaction: not established: "the quadratic energy ½vᵀMv + ½uᵀK₀u constant to 1e-8"
- **Item** ([Validation](../packages/galerkin/fsi3d_transient.md#validation)): Check: U-M3q: the plug column below, Δt 0.004, 6 steps, tied and untied; Registered: the face displacement of every step equals the one-degree-of-freedom reduction of the scheme within 1e-4 of d(0); Measured: untied 3.51e-4, tied 2.89e-4; Verdict: **registered, not met** (3.51e-4, 2.89e-4): the reduction lumps the block's mass at its face; a P2 rod with its distributed mass in the same scheme differs from it by 2.8e-4 (3.1e-4 as the rod is refined), and the tied run equals that rod to about 1e-5. The untied run adds an alternating midpoint mode of about 1e-4 (see [Limits](../packages/galerkin/fsi3d_transient.md#limits))
  - **Cause:** "the reduction lumps the block's mass at its face"
  - **Next action:** not documented
  - **Impact:** 3D transient fluid–structure interaction: not established: "the face displacement of every step equals the one-degree-of-freedom reduction of the scheme within 1e-4 of d(0)"
- **Item** ([Validation](../packages/galerkin/fsi3d_transient.md#validation)): Check: M3-b: the order of the error in f over Δt 0.004, 0.002, 0.001; Registered: ≥ 1.7; Measured: tied 1.97, 2.01; untied: the 0.001 run fails; Verdict: tied met; untied **not decidable**
  - **Cause:** "the 0.001 run fails"
  - **Next action:** not documented
  - **Impact:** 3D transient fluid–structure interaction: not established: "untied: the 0.001 run fails"
- **Item** ([Validation](../packages/galerkin/fsi3d_transient.md#validation)): Check: M3-c: f against the reduced scheme; Registered: within 1e-3 at each Δt; Measured: ≤ 5.4e-5 except untied Δt 0.002: 6.9e-2; Verdict: met except untied Δt 0.002: **registered, not met** (6.9e-2; a growing mode)
  - **Cause:** "a growing mode"
  - **Next action:** not documented
  - **Impact:** 3D transient fluid–structure interaction: not established: "except untied Δt 0.002: 6.9e-2"
- **Item** ([Validation](../packages/galerkin/fsi3d_transient.md#validation)): Check: M3-E: no energy growth, λ_E within 10 % of the scheme; Registered: E ≤ (1 + 1e-6) E(0); 10 %; Measured: 1.0; −0.27 % to +0.18 % except untied Δt 0.002: E 188.7 E(0); Verdict: met except untied Δt 0.002: **registered, not met** (E 188.7 E(0))
  - **Cause:** "the signature of the alternating midpoint mode"
  - **Next action:** not documented
  - **Impact:** 3D transient fluid–structure interaction: not established: "untied Δt 0.002: E 188.7 E(0)"
- **Item** ([Validation](../packages/galerkin/fsi3d_transient.md#validation)): Check: M3-h: f on the 2 × 2 cross-section against 1 × 1, Δt 0.004; Registered: within 1e-5; Measured: 1.13e-4; Verdict: **registered, not met** (1.13e-4)
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D transient fluid–structure interaction: not established: "1.13e-4"
- **Item** ([Validation](../packages/galerkin/fsi3d_transient.md#validation)): Check: M3-1D: transverse fluid velocity; the face's uniformity; Registered: 1e-10 of the axial; 1e-8; Measured: 2.9e-5 to 0.52; 3.7e-6 to 24.9; Verdict: **registered, not met** (2.9e-5 at the best): on the Kuhn grid the discrete solution of the x-dependent dynamics is not x-only
  - **Cause:** "on the Kuhn grid the discrete solution of the x-dependent dynamics is not x-only"
  - **Next action:** not documented
  - **Impact:** 3D transient fluid–structure interaction: not established: "2.9e-5 to 0.52"
- **Item** ([Validation](../packages/galerkin/fsi3d_transient.md#validation)): Check: M3-tie: f tied against untied; Registered: within 1e-8; Measured: −5.9e-5 (Δt 0.004), −6.4e-2 (Δt 0.002); Verdict: **registered, not met** (5.9e-5): the untied runs carry the alternating midpoint mode
  - **Cause:** "the untied runs carry the alternating midpoint mode"
  - **Next action:** not documented
  - **Impact:** 3D transient fluid–structure interaction: not established: "−5.9e-5 (Δt 0.004)"
- **Item** ([Validation](../packages/galerkin/fsi3d_transient.md#validation)): Registered: all four within 1e-4. u_x(A) and the drag are; u_y(A) and u_z(A) are **registered, not met** (8.6e-4, 5.9e-4): they are the small components (0.6 % and 1.7 % of |u(A)|), their differences 3.1e-8 m and 5.7e-8 m are 5.5e-6 and 1.0e-5 of |u(A)|, and the largest change of the solid's displacement over the last 5 steps is still 2.7e-5 of its largest value, so the run had not settled to that level at 30 s. 3.7 coupling iterations a step (at most 9), one restart (step 6, an overshoot above the attempt's first residual, so the same under either rule), largest Green–Lagrange strain 0.026, smallest moved fluid cell 0.85 of its volume, 2.6 h, 1.0 GB.
  - **Cause:** "the run had not settled to that level at 30 s"
  - **Next action:** not documented
  - **Impact:** 3D transient fluid–structure interaction: not established: "u_y(A) and u_z(A) are"

### [hexahedra.md](../packages/galerkin/hexahedra.md)

- **Item** ([Validation](../packages/galerkin/hexahedra.md#validation)): Case (length over thickness): Plate 5, 8 nodes; Registered: field, derivative: 1.8, 0.9; Regular: 1.94, 0.95; Warped: 1.76, 0.88 (**registered, not met**)
  - **Cause:** "The layer interfaces stay plane, so the coarse mesh is less distorted than the fine one and the pair understates the order."
  - **Next action:** not documented
  - **Impact:** Hexahedral meshes: heat, elasticity, thermal stress and frequencies: not established: "1.76, 0.88 (**registered, not met**)"
- **Item** ([Validation](../packages/galerkin/hexahedra.md#validation)): Case (length over thickness): Plate 20, 8 nodes; Registered: field, derivative: 1.8, 0.9; Regular: 1.88, 0.899 (**the stress order is registered, not met**); Warped: 1.41, 0.59 (**registered, not met**)
  - **Cause:** "The layer interfaces stay plane, so the coarse mesh is less distorted than the fine one and the pair understates the order."
  - **Next action:** not documented
  - **Impact:** Hexahedral meshes: heat, elasticity, thermal stress and frequencies: not established: "1.41, 0.59 (**registered, not met**)"
- **Item** ([Validation](../packages/galerkin/hexahedra.md#validation)): Case (length over thickness): Slab 20, 8 nodes; Registered: field, derivative: 1.8, 0.9; Regular: 2.04, 1.01; Warped: 1.82, 0.84 (**the flux order is registered, not met**)
  - **Cause:** "The layer interfaces stay plane, so the coarse mesh is less distorted than the fine one and the pair understates the order."
  - **Next action:** not documented
  - **Impact:** Hexahedral meshes: heat, elasticity, thermal stress and frequencies: not established: "1.82, 0.84 (**the flux order is registered, not met**)"
- **Item** ([Validation](../packages/galerkin/hexahedra.md#validation)): Check: Displacement against the former factor, 213 random problems on each setting (boxes to 300:1, moduli to 10^6.5:1, Poisson ratio to 0.4999) and the meshes above; Registered: 1e-9 of the largest; Measured: 9.4e-9 (**registered, not met**)
  - **Cause:** "The change against the former factor lies within the 1e-8 to which the solve itself accepts a correction."
  - **Next action:** not documented
  - **Impact:** Hexahedral meshes: heat, elasticity, thermal stress and frequencies: not established: "Displacement against the former factor, 213 random problems on each setting (boxes to 300:1, moduli to 10^6.5:1, Poisson ratio to 0.4999) and the meshes above"
- **Item** ([Validation](../packages/galerkin/hexahedra.md#validation)): Check: Backward error against the former iteration's, 2 cubes on each setting; Registered: no larger; Measured: 3.9e-16 against 2.1e-16 on one (**registered, not met**), the others no larger
  - **Cause:** "The larger backward error is about one rounding of the arithmetic."
  - **Next action:** not documented
  - **Impact:** Hexahedral meshes: heat, elasticity, thermal stress and frequencies: not established: "Backward error against the former iteration's, 2 cubes on each setting"
- **Item** ([Validation](../packages/galerkin/hexahedra.md#validation)): Check: Distance from an answer refined in extended precision, 84 problems on each setting; Registered: at most 2 times the former factor's; Measured: 1.3e-7 against 6.4e-8 (**registered, not met**); 7.8e-8 against 7.7e-8
  - **Cause:** "The distances from the refined answer are largest in problems that leave the former factor's answer as uncertain, to within a factor of about two."
  - **Next action:** not documented
  - **Impact:** Hexahedral meshes: heat, elasticity, thermal stress and frequencies: not established: "Distance from an answer refined in extended precision, 84 problems on each setting"
- **Item** ([Validation of thermal stress and frequencies](../packages/galerkin/hexahedra.md#validation-of-thermal-stress-and-frequencies)): Element: 8 nodes; Registered: 1 %; First: 0.040 %; Second: 0.36 %; Third: 1.007 % (**registered, not met**)
  - **Cause:** "The errors are the elements' known dispersion, (kh)²/24 and (kh)⁴/1440, to 3 %"
  - **Next action:** not documented
  - **Impact:** Hexahedral meshes: heat, elasticity, thermal stress and frequencies: not established: "1.007 % (**registered, not met**)"
- **Item** ([Validation of thermal stress and frequencies](../packages/galerkin/hexahedra.md#validation-of-thermal-stress-and-frequencies)): Element: 27 nodes; Registered: 1e-5; First: 6.4e-8; Second: 5.2e-6; Third: 4.0e-5 (**registered, not met**)
  - **Cause:** "The errors are the elements' known dispersion, (kh)²/24 and (kh)⁴/1440, to 3 %"
  - **Next action:** not documented
  - **Impact:** Hexahedral meshes: heat, elasticity, thermal stress and frequencies: not established: "4.0e-5 (**registered, not met**)"
- **Item** ([Validation of thermal stress and frequencies](../packages/galerkin/hexahedra.md#validation-of-thermal-stress-and-frequencies)): Case (length over thickness): 20, 8 nodes; Mesh: (16, 4); Registered: 5e-3; Regular: 1.2e-3; Warped: 7.91e-2 (**registered, not met**)
  - **Cause:** "Flat, warped 8-node cells are too stiff in bending, as in the elastic solve."
  - **Next action:** not documented
  - **Impact:** Hexahedral meshes: heat, elasticity, thermal stress and frequencies: not established: "7.91e-2 (**registered, not met**)"
- **Item** ([Validation of thermal stress and frequencies](../packages/galerkin/hexahedra.md#validation-of-thermal-stress-and-frequencies)): Case (length over thickness): 5, 8 nodes; Registered: 1.8, 0.9; Regular: 1.97, 0.96; Warped: 1.93, 0.877 (**the stress order is registered, not met**)
  - **Cause:** "so the fine mesh is more distorted"
  - **Next action:** not documented
  - **Impact:** Hexahedral meshes: heat, elasticity, thermal stress and frequencies: not established: "1.93, 0.877 (**the stress order is registered, not met**)"
- **Item** ([Validation of thermal stress and frequencies](../packages/galerkin/hexahedra.md#validation-of-thermal-stress-and-frequencies)): Case (length over thickness): 10, 8 nodes; Registered: 1.8, 0.9; Regular: 1.96, 0.99; Warped: 1.87, 0.82 (**the stress order is registered, not met**)
  - **Cause:** "so the fine mesh is more distorted"
  - **Next action:** not documented
  - **Impact:** Hexahedral meshes: heat, elasticity, thermal stress and frequencies: not established: "1.87, 0.82 (**the stress order is registered, not met**)"
- **Item** ([Validation of thermal stress and frequencies](../packages/galerkin/hexahedra.md#validation-of-thermal-stress-and-frequencies)): Case (length over thickness): 20, 8 nodes; Registered: 1.8, 0.9; Regular: 1.96, 1.01; Warped: 1.86, 0.86 (**the stress order is registered, not met**)
  - **Cause:** "so the fine mesh is more distorted"
  - **Next action:** not documented
  - **Impact:** Hexahedral meshes: heat, elasticity, thermal stress and frequencies: not established: "1.86, 0.86 (**the stress order is registered, not met**)"
- **Item** ([Limits](../packages/galerkin/hexahedra.md#limits)): - The rounding of static solves is corrected, reported and refused as for tetrahedra ([rounding in slender bodies](../packages/galerkin/elasticity3d.md#rounding-in-slender-bodies)): bars 3000 times as long as thick keep the ratio to beam theory they have at 1000 within 5e-5 (Poisson ratio 0). Double precision ends at a length that depends on the cells, the supports, the unit, the processor and the Poisson ratio. In one sample of random lengths with six OpenBLAS kernels ([a second one](../packages/galerkin/elasticity3d.md#rounding-in-slender-bodies) has shorter ones) the shortest bar of 27-node cells refused was 4187 times as long as thick at a Poisson ratio of 0 to 0.45 and 2787 at 0.49; of 8-node cells, 8878 at 0, 7474 at 0.3, 5966 at 0.45 and 3995 at 0.49. For 27-node cells at 0.49 the criterion that nothing up to 3000 is refused is **registered, not met**, and beyond these lengths so is the criterion that metres and millimetres are decided alike. Accepted answers were up to 6.6e-5 off.
  - **Cause:** "Double precision ends at a length that depends on the cells, the supports, the unit, the processor and the Poisson ratio."
  - **Next action:** not documented
  - **Impact:** Hexahedral meshes: heat, elasticity, thermal stress and frequencies: not established: "nothing up to 3000 is refused"

### [homogenization.md](../packages/galerkin/homogenization.md)

- **Item** ([Validation](../packages/galerkin/homogenization.md#validation)): H4; case: circles f = 0.2, 0.5, k_i/k_m = 10, 0.1, h = 0.04–0.005; criterion: inside the Hashin–Shtrikman bounds at every level; measured: **registered, not met** at f = 0.2: h = 0.04, 0.02 (k = 10) and h = 0.04–0.01 (k = 0.1) lie outside by 2.5e-5 to 2.0e-3 (relative); met at f = 0.5 and at h = 0.005
  - **Cause:** "The meshes approximate each circle by an inscribed polygon, so the inclusion is smaller by O(h²) (0.49920 instead of 0.5 at h = 0.04)."
  - **Next action:** not documented
  - **Impact:** Periodic unit cells: effective conductivity and plane stiffness: not established: "inside the Hashin–Shtrikman bounds at every level; measured: **registered, not met** at f = 0.2"
- **Item** ([Validation](../packages/galerkin/homogenization.md#validation)): H4b; case: registered 2026-12-23, before its runs: circles f = 0.2, 0.3, 0.5, k_i/k_m = 10, 0.1, h = 0.04–0.005; criterion: inside the Hashin–Shtrikman bounds at the fraction the mesh holds, at every level; measured: **registered, not met** at f = 0.2, k = 0.1: h = 0.04 and 0.02 lie above the upper bound by 6.5e-4 and 7.7e-5 (relative); met in the other 22 of 24 runs
  - **Cause:** "P1 temperatures overestimate the conductivity, and there the exact value lies within 1.1e-4 of the upper bound"
  - **Next action:** "It closes with the mesh: h = 0.01 and 0.005 are inside."
  - **Impact:** Periodic unit cells: effective conductivity and plane stiffness: not established: "inside the Hashin–Shtrikman bounds at the fraction the mesh holds, at every level"
- **Item** ([Thermal expansion](../packages/galerkin/homogenization.md#thermal-expansion)): E8; case: centred cube, equal μ = 1 GPa, λ = 1 and 10 GPa, α = 5 and 40 ppm/K, against Hill's bulk modulus in Levin's relation, n = 8, 16; criterion: isotropic to 1e-11; error decreasing; n = 16 within 5e-3; measured: 4.6e-14; +4.36e-2, +1.51e-2: **registered, not met** at n = 16
  - **Cause:** "The bound was taken from T4 without that factor."
  - **Next action:** "Next action: compare two meshes on your own cell before you use the expansion."
  - **Impact:** Periodic unit cells: effective conductivity and plane stiffness: not established: "n = 16 within 5e-3"

### [hyperelasticity3d.md](../packages/galerkin/hyperelasticity3d.md)

- **Item** ([Validation](../packages/galerkin/hyperelasticity3d.md#validation)): H4c; Check: Newton on the cantilever with traction (0, 0, -4e3) Pa, 5 steps; Criterion: ln e_(k+1) / ln e_k ≥ 1.8 with full steps for every pair with e_k ≤ 1e-2, e_(k+1) ≥ 1e-12; Measured: **registered, not met**: pairs ending on the rounding floor give 1.00–1.40 (below)
  - **Cause:** "The registered cut at 1e-12 sits at the floor"
  - **Next action:** "a post hoc test checks the pairs that end above 1e-10"
  - **Impact:** 3D hyperelastic large deformation (compressible Neo-Hookean, Mooney–Rivlin, Ogden): not established: "H4c; Check: Newton on the cantilever with traction (0, 0, -4e3) Pa, 5 steps; Criterion: ln e_(k+1) / ln e_k ≥ 1.8 with full steps for every pair with e_k ≤ 1e-2, e_(k+1) ≥ 1e-12"
- **Item** ([Mooney–Rivlin and Ogden](../packages/galerkin/hyperelasticity3d.md#mooneyrivlin-and-ogden)): S5; Check: Newton on the H4c cantilever, 5 steps; Criterion: ln e_(k+1) / ln e_k ≥ 1.8 with full steps for every pair with e_k ≤ 0.1, e_(k+1) ≥ 1e-10; Measured: MR P1 ≥ 1.801, OG P1 ≥ 2.270, OG P2 ≥ 1.862; **MR P2 registered, not met**: 1.660, 1.439, 1.351 (below)
  - **Cause:** "The predictor of each step raises e to 31–41 and the first Newton update brings it to 0.05–0.08, where the iteration is not yet in its quadratic range for this material and mesh."
  - **Next action:** "a post hoc test checks the pairs with e_k ≤ 2e-2 and pins the three below"
  - **Impact:** 3D hyperelastic large deformation (compressible Neo-Hookean, Mooney–Rivlin, Ogden): not established: "S5; Check: Newton on the H4c cantilever, 5 steps; Criterion: ln e_(k+1) / ln e_k ≥ 1.8 with full steps for every pair with e_k ≤ 0.1, e_(k+1) ≥ 1e-10"
- **Item** ([Stability](../packages/galerkin/hyperelasticity3d.md#stability)): Check: HYe time, from 5,000 unknowns on; Criterion: at most 10 % of the solve; Measured: 10 load steps: 1.9 to 3.4 %; **1 load step: registered, not met**, 27 to 39 %
  - **Cause:** "A solve in one load step makes only three or four, so its share is large there"
  - **Next action:** "Next: nothing is planned"
  - **Impact:** 3D hyperelastic large deformation (compressible Neo-Hookean, Mooney–Rivlin, Ogden): not established: "at most 10 % of the solve"

### [induction_heating.md](../packages/galerkin/induction_heating.md)

- **Item** ([Validation](../packages/galerkin/induction_heating.md#validation)): Criterion: H1(b) temperature in the cylinder / `(T(0) - T(a))`; `mu_r` 1, `delta/a` 0.3: `4.512e-2`, 2.006; 1, 1: `2.206e-3`, 2.005; 100, 0.3: `8.727e-2`, 1.996; Registered: `<= 2e-3`, `>= 1.8`: **not met** (order met)
  - **Cause:** "At `delta/a = 0.3` the cylinder is nearly isothermal (0.033 K across it of a 21.4 K rise), and its error is mostly the offset that the total-loss error (I4) carries through the low-conductivity gap"
  - **Next action:** not documented
  - **Impact:** Induction heating: eddy-current loss density to steady heat: not established: "H1(b) temperature in the cylinder / `(T(0) - T(a))`"
- **Item** ([Validation](../packages/galerkin/induction_heating.md#validation)): H1(b) is registered, not met. At `delta/a = 0.3` the cylinder is nearly isothermal (0.033 K across it of a 21.4 K rise), and its error is mostly the offset that the total-loss error (I4) carries through the low-conductivity gap: `7e-5` of 21.4 K is 1.6 mK, 5 % of the in-cylinder span. The bound was registered without that scale in mind; it is unchanged.
  - **Cause:** "At `delta/a = 0.3` the cylinder is nearly isothermal (0.033 K across it of a 21.4 K rise), and its error is mostly the offset that the total-loss error (I4) carries through the low-conductivity gap"
  - **Next action:** not documented
  - **Impact:** Induction heating: eddy-current loss density to steady heat: not established: "H1(b) is registered, not met."

### [induction_heating_3d.md](../packages/galerkin/induction_heating_3d.md)

- **Item** ([Validation](../packages/galerkin/induction_heating_3d.md#validation)): Criterion: L1 element-mean loss density, relative L2; X-E1 `mu_r` 1, `delta/a` 0.3: `1.197e-2`, 1.007; 1, 1: `3.296e-4`, 1.087; 100, 0.3: `1.197e-2`, 1.007; W: `1.357e-2`, 1.008; Registered: `<= 5e-3`, `>= 1.8`: **not met** (value met for `delta/a` 1 only; order not met in any case)
  - **Cause:** "Lowest-order Whitney fields are not constant on a tetrahedron, and their element means of `|E|^2` carry an `O(h)` error that does not cancel element by element."
  - **Next action:** not documented
  - **Impact:** 3D induction heating: eddy-current loss density to 3D heat: not established: "L1 element-mean loss density, relative L2"
- **Item** ([Validation](../packages/galerkin/induction_heating_3d.md#validation)): Criterion: A(b) ring-mean temperature vs the axisymmetric engine / `(T(0) - T_D)`; X-E1 `mu_r` 1, `delta/a` 0.3: `2.225e-4`; 1, 1: `9.411e-5`; 100, 0.3: `1.044e-3`; W: —; Registered: `<= 1e-3`: **not met** for `mu_r` 100 (met for the others)
  - **Cause:** "The two engines' loss errors have opposite signs there (3D `+5.4e-4`, axisymmetric `-5.3e-4`), so their difference is about the sum of the two."
  - **Next action:** not documented
  - **Impact:** 3D induction heating: eddy-current loss density to 3D heat: not established: "A(b) ring-mean temperature vs the axisymmetric engine / `(T(0) - T_D)`"
- **Item** ([Validation](../packages/galerkin/induction_heating_3d.md#validation)): **L1 is registered, not met.** Its order is 1, not 2, in every case. A post hoc diagnosis rules out the solve and the coupling: the Nédélec interpolant of the exact field, with no solve at all, gives the same first-order element means on X-E1 (`1, 0.3`): `9.50e-2`, `4.77e-2` and `2.39e-2` on levels 0–2, against `1.04e-1`, `4.90e-2` and `2.41e-2` from the solve. Lowest-order Whitney fields are not constant on a tetrahedron, and their element means of `|E|^2` carry an `O(h)` error that does not cancel element by element. Integrated quantities (L3, H1, A) converge at second order. The registration carried over the axisymmetric bound, where the P1 potential's element means converge at second order. The bound is unchanged.
  - **Cause:** "Lowest-order Whitney fields are not constant on a tetrahedron, and their element means of `|E|^2` carry an `O(h)` error that does not cancel element by element."
  - **Next action:** not documented
  - **Impact:** 3D induction heating: eddy-current loss density to 3D heat: not established: "**L1 is registered, not met.** Its order is 1, not 2, in every case."
- **Item** ([Validation](../packages/galerkin/induction_heating_3d.md#validation)): **A(b) for `mu_r = 100` is registered, not met** by `4.4 %`: `1.044e-3 > 1e-3`, at order 1.99. The two engines' loss errors have opposite signs there (3D `+5.4e-4`, axisymmetric `-5.3e-4`), so their difference is about the sum of the two. The bound is unchanged.
  - **Cause:** "The two engines' loss errors have opposite signs there (3D `+5.4e-4`, axisymmetric `-5.3e-4`), so their difference is about the sum of the two."
  - **Next action:** not documented
  - **Impact:** 3D induction heating: eddy-current loss density to 3D heat: not established: "**A(b) for `mu_r = 100` is registered, not met** by `4.4 %`: `1.044e-3 > 1e-3`"

### [laminate_crack_band.md](../packages/galerkin/laminate_crack_band.md)

- **Item** ([The method](../packages/galerkin/laminate_crack_band.md#the-method)): Case: Strip in shear with clamped ends, weak row along the mesh lines, 0.5 and 0.25 mm; Criterion: D/(G w t) within 2 % of 1; Result: **registered, not met: 1.009, 1.756**; cracks open at the clamped corners
  - **Cause:** "cracks open at the clamped corners"
  - **Next action:** not documented
  - **Impact:** Laminate damage with fracture energies: not established: "Strip in shear with clamped ends, weak row along the mesh lines"
- **Item** ([The method](../packages/galerkin/laminate_crack_band.md#the-method)): Case: Strip in pure shear (movement across it held), weak row along the mesh lines, 0.5 and 0.25 mm; Criterion: D/(G w t) within 2 % of 1; Result: **registered, not met: 1.000, 1.023**
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Laminate damage with fracture energies: not established: "Strip in pure shear (movement across it held), weak row along the mesh lines"
- **Item** ([The method](../packages/galerkin/laminate_crack_band.md#the-method)): Case: Strip, weak row at 45° to the mesh lines, tension on matrix, 0.5 and 0.25 mm; Criterion: D/(G w t) within 10 % of 1; Result: **registered, not met: 1.119, 1.043**
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Laminate damage with fracture energies: not established: "Strip, weak row at 45° to the mesh lines, tension on matrix"
- **Item** ([The method](../packages/galerkin/laminate_crack_band.md#the-method)): Case: Strip in shear with clamped ends, weak row at 45° to the mesh lines, 0.5 and 0.25 mm; Criterion: D/(G w t) within 10 % of 1; Result: **registered, not met: 1.92, 2.00**
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Laminate damage with fracture energies: not established: "Strip in shear with clamped ends, weak row at 45° to the mesh lines"
- **Item** ([The method](../packages/galerkin/laminate_crack_band.md#the-method)): Case: Strip in pure shear, weak row at 45° to the mesh lines, 0.5 and 0.25 mm; Criterion: D/(G w t) within 10 % of 1; Result: **registered, not met: 6.37, 7.26**; the zigzag crack stretches the fibres, and the mesh locks
  - **Cause:** "the zigzag crack stretches the fibres, and the mesh locks"
  - **Next action:** not documented
  - **Impact:** Laminate damage with fracture energies: not established: "Strip in pure shear, weak row at 45° to the mesh lines"
- **Item** ([The method](../packages/galerkin/laminate_crack_band.md#the-method)): Case: Notched strip, changes of the peak load from one tooth count to the next; Criterion: falling; Result: **registered, not met: 2.5, 1.0, 1.2 %**
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Laminate damage with fracture energies: not established: "Notched strip, changes of the peak load from one tooth count to the next"
- **Item** ([The method](../packages/galerkin/laminate_crack_band.md#the-method)): Case: Notched strip, dissipated energy, change between 0.25 and 0.125 mm; Criterion: 5 %; Result: **registered, not met: 5.8 %**
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Laminate damage with fracture energies: not established: "Notched strip, dissipated energy, change between 0.25 and 0.125 mm"
- **Item** ([The method](../packages/galerkin/laminate_crack_band.md#the-method)): Case: Centre crack, peak load at 0.125 mm; Criterion: linear elastic fracture mechanics within 10 %; Result: **registered, not met: 1.106 times it**; falling with the mesh: 1.262, 1.128, 1.106
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Laminate damage with fracture energies: not established: "Centre crack, peak load at 0.125 mm"
- **Item** ([Open holes, against tests](../packages/galerkin/laminate_crack_band.md#open-holes-against-tests)): Hole: 6 mm; Element: 0.4 mm; Calculated, 10 teeth: 534.6 MPa; Against the test: **registered, not met: +21.9 %**; With enough teeth: not run
  - **Cause:** "The cause is not established; delamination is not modelled."
  - **Next action:** not documented
  - **Impact:** Laminate damage with fracture energies: not established: "Hole: 6 mm; Element: 0.4 mm"
- **Item** ([Open holes, against tests](../packages/galerkin/laminate_crack_band.md#open-holes-against-tests)): Hole: 6 mm; Element: 0.2 mm; Calculated, 10 teeth: 521.9 MPa; Against the test: **registered, not met: +19.0 %**; With enough teeth: not run
  - **Cause:** "The cause is not established; delamination is not modelled."
  - **Next action:** not documented
  - **Impact:** Laminate damage with fracture energies: not established: "Hole: 6 mm; Element: 0.2 mm"
- **Item** ([Open holes, against tests](../packages/galerkin/laminate_crack_band.md#open-holes-against-tests)): Hole: 10 mm; Element: 0.4 mm; Calculated, 10 teeth: 476.8 MPa; Against the test: **registered, not met: +27.6 %**; With enough teeth: not run
  - **Cause:** "The cause is not established; delamination is not modelled."
  - **Next action:** not documented
  - **Impact:** Laminate damage with fracture energies: not established: "Hole: 10 mm; Element: 0.4 mm"
- **Item** ([Open holes, against tests](../packages/galerkin/laminate_crack_band.md#open-holes-against-tests)): - **The size effect is too weak.** The strength falls with the hole, as it should, but the 10 mm coupon keeps 0.818 of the 2 mm strength where the tests keep 0.672: **registered, not met: 0.818 (0.672 ± 0.05)**. The error grows with the hole and is on the unsafe side. Do not use this method for the strength of a laminate with larger holes without tests of your own. The cause is not established; delamination is not modelled.
  - **Cause:** "The cause is not established; delamination is not modelled."
  - **Next action:** not documented
  - **Impact:** Laminate damage with fracture energies: not established: "the 10 mm coupon keeps 0.818 of the 2 mm strength where the tests keep 0.672"
- **Item** ([Open holes, against tests](../packages/galerkin/laminate_crack_band.md#open-holes-against-tests)): - **All of these were run with the registered 10 teeth and are too low because of it.** The verdicts stand as registered. The same 2 mm coupon as a [document](../packages/simcase/mechanics_laminate_damage2d.md#teeth) rises from 592 to 656 MPa with 80 teeth and to about 668 in the end, 13 % more. The estimates in the last column apply that factor to the 2 mm rows; none of them was rerun, and by them the 2 mm rows would be 18 to 24 % above the test and not met either.
  - **Cause:** "The cause is not established; delamination is not modelled."
  - **Next action:** not documented
  - **Impact:** Laminate damage with fracture energies: not established: "rows would be 18 to 24 % above the test"

### [laminate_failure.md](../packages/galerkin/laminate_failure.md)

- **Item** ([Validation](../packages/galerkin/laminate_failure.md#validation)): Case: Reserve factor beside a held thermal stress, 20 000 random states; Reference: the index is 1 there and nowhere below; Result: within 1e-10 for four criteria; **registered, not met for Hashin: 7 of 14 173 states**, because the index passes 1 in the jump at s11 = 0 and never equals it
  - **Cause:** "because the index passes 1 in the jump at s11 = 0 and never equals it"
  - **Next action:** not documented
  - **Impact:** Failure of composite laminates: not established: "the index is 1 there and nowhere below"
- **Item** ([Validation](../packages/galerkin/laminate_failure.md#validation)): Case: Hashin's 1980 envelope, same figure; Reference: as above; Result: **registered, not met: 2.86 MPa (bound 1.0)**, because the figure draws the matrix mode alone while the whole criterion at s11 = 0 caps the shear stress at S. Post hoc: the matrix mode alone is within 0.58 MPa
  - **Cause:** "because the figure draws the matrix mode alone while the whole criterion at s11 = 0 caps the shear stress at S"
  - **Next action:** not documented
  - **Impact:** Failure of composite laminates: not established: "Hashin's 1980 envelope, same figure"
- **Item** ([Validation](../packages/galerkin/laminate_failure.md#validation)): Case: Ply stresses at the centroids of a simply supported cross-ply plate under pressure, n = 16 to 32; Reference: exact Navier field, `refsol.laminated_plate`; Result: **registered, not met: order 1.10 and 2.2 % at n = 32 (bounds 1.7 and 1 %)**; the plate element's own moments converge at first order and the recovery adds 1e-16
  - **Cause:** "the plate element's own moments converge at first order and the recovery adds 1e-16"
  - **Next action:** not documented
  - **Impact:** Failure of composite laminates: not established: "Ply stresses at the centroids of a simply supported cross-ply plate under pressure, n = 16 to 32"

### [laminated_plate.md](../packages/galerkin/laminated_plate.md)

- **Item** ([Shear stiffness from the equilibrium of the plies](../packages/galerkin/laminated_plate.md#shear-stiffness-from-the-equilibrium-of-the-plies)): - **Registered, not met:** for angle-ply the result depends a little on the axes. Turning a stack and its axes together was to turn A_s to 1e-12; the entries differ by 5 % (median) and at most 19 %, because which derivatives of M vanish is an assumption about the axes. The deflections stayed within 3.1 % of 3D elasticity either way. Stacks of isotropic plies are not affected.
  - **Cause:** "which derivatives of M vanish is an assumption about the axes"
  - **Next action:** not documented
  - **Impact:** Laminated plates and thermal bending: not established: "the entries differ by 5 % (median) and at most 19 %"
- **Item** ([Validation](../packages/galerkin/laminated_plate.md#validation)): Case: One isotropic ply against `galerkin.mindlin_plate`, t = 0.1 and 1e-3; Reference: the same mesh and loads; Result: identical at t = 0.1; **registered, not met at t = 1e-3: 6.8e-11 (bound 1e-12)**, rounding of the thin-plate shear cancellation in a different operation order
  - **Cause:** "rounding of the thin-plate shear cancellation in a different operation order"
  - **Next action:** not documented
  - **Impact:** Laminated plates and thermal bending: not established: "One isotropic ply against `galerkin.mindlin_plate`, t = 0.1 and 1e-3; Reference: the same mesh and loads"
- **Item** ([Validation](../packages/galerkin/laminated_plate.md#validation)): Case: Simply supported (SS-1) cross-ply [0/90] and [0/90/90/0], a/h = 10, 100, 1000, sinusoidal and uniform pressure; Reference: exact FSDT Navier fields; Result: orders e_w 1.93–1.98, e_β 0.96–0.99, e_u ([0/90]) 1.99–2.00; e_w and e_β vary at most 1.8 and 1.2 times over a/h (no locking); centre at n = 64: [0/90] 7.8e-4 to 9.2e-4; **registered, not met: [0/90/90/0] 2.4e-3, 4.1e-3, 3.9e-3 (bound 2e-3)**, converging at order 2
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Laminated plates and thermal bending: not established: "**registered, not met: [0/90/90/0] 2.4e-3, 4.1e-3, 3.9e-3 (bound 2e-3)**"
- **Item** ([Validation](../packages/galerkin/laminated_plate.md#validation)): Case: Free bimetal (steel-like 0.6 mm on aluminium-like 0.4 mm, ν equal and 0.3/0.33) on a meshine square and disk, ΔT = 100 K; Reference: Timoshenko's curvature (`refsol.bimetal`) and the exact free-plate solution; Result: **registered, not met: κ within 2.6e-10 to 1.2e-9 (bound 1e-10), κ_xy 1.4e-10 to 4.8e-10 (bound 1e-12), N, M, Q within 2.1e-8 (bound 1e-9)** on a/h = 1000: rounding. Post hoc row: the same bimetal at a/h = 10 is within 1.7e-13 and κ_xy 7e-14
  - **Cause:** "on a/h = 1000: rounding"
  - **Next action:** not documented
  - **Impact:** Laminated plates and thermal bending: not established: "κ within 2.6e-10 to 1.2e-9 (bound 1e-10), κ_xy 1.4e-10 to 4.8e-10 (bound 1e-12), N, M, Q within 2.1e-8 (bound 1e-9)"
- **Item** ([Validation](../packages/galerkin/laminated_plate.md#validation)): Case: Same tool: a clamped bimetal (60 mm on 40 mm) under ΔT = 100·x K; Reference: as above; Result: **registered, not met: 1.8e-2 at n = 64 (bound 5e-3)**; the solver converges to the stored value at order 2 (1.6e-2 at n = 64, 4.1e-3 at n = 128, post hoc)
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Laminated plates and thermal bending: not established: "Same tool: a clamped bimetal (60 mm on 40 mm) under ΔT = 100·x K; Reference: as above; Result: **registered, not met: 1.8e-2 at n = 64 (bound 5e-3)**"
- **Item** ([Validation](../packages/galerkin/laminated_plate.md#validation)): Case: Same, whole solves: such films on a plate, a tilted flat shell and a cylinder panel, h/L = 0.1 and 0.01, 8 × 8 cells: 112 frequency, buckling and static answers; Reference: the same equations and section in 80-bit arithmetic; Result: within 1e-6: met, 3.4e-7 (5e-5 before). Within twice `rounding_error_estimate` + 1e-9: **registered, not met in 10 of 112**, all at a modulus ratio of 1e12, at most 6.3e-9 off: the estimate does not see what the section still loses
  - **Cause:** "the estimate does not see what the section still loses"
  - **Next action:** not documented
  - **Impact:** Laminated plates and thermal bending: not established: "registered, not met in 10 of 112"
- **Item** ([Validation](../packages/galerkin/laminated_plate.md#validation)): Case: Same: A, B, D and thermal resultants of 2,000 random laminates of 1 to 40 plies; Reference: same, relative to the sum of the plies' shares; Result: **registered, not met: 1.004e-14 (bound 1e-14)**, one moment of a through-thickness gradient; the others within 8.1e-15
  - **Cause:** "one moment of a through-thickness gradient"
  - **Next action:** not documented
  - **Impact:** Laminated plates and thermal bending: not established: "1.004e-14 (bound 1e-14)"
- **Item** ([Validation](../packages/galerkin/laminated_plate.md#validation)): Case: Same: static, frequency and buckling answers of eight real laminates before and after the change, h/L = 0.05 and 0.01; Reference: the earlier answers; Result: **registered, not met: 40 of 96 differ by more than 1e-12**, at most 2e-9 (a steel film on rubber). Post hoc: changes of the section in the last bit move the answers as much; the static answers of all but that laminate agree within 2e-15
  - **Cause:** "changes of the section in the last bit move the answers as much"
  - **Next action:** not documented
  - **Impact:** Laminated plates and thermal bending: not established: "40 of 96 differ by more than 1e-12"

### [level_set.md](../packages/galerkin/level_set.md)

- **Item** ([Validation](../packages/galerkin/level_set.md#validation)): Id: L4; Case: Single vortex with time reversal (T = 4), redistancing every 4 steps; Gate: area ≤ 1e-2 at n = 128; shape order 64 → 128 ≥ 1; Measured: **area 1.4e-1, 4.8e-2, 2.6e-2 (n = 32, 64, 128); shape 1.6e-2, 5.8e-3, 3.1e-3, orders 1.48, 0.90: registered, not met**
  - **Cause:** "The geometric redistancing loses the area, a little each time it is applied"
  - **Next action:** not documented
  - **Impact:** 2D level sets and two-phase flow with surface tension: not established: "area ≤ 1e-2 at n = 128; shape order 64 → 128 ≥ 1"
- **Item** ([Validation](../packages/galerkin/level_set.md#validation)): Id: L5; Case: Static bubble, R = 0.25, σ = 1, ρ = 1, μ = 0.1, dt = 0.01, 10 steps: jump against σ/R = 4; capillary number (largest speed × μ/σ); Gate: jump ≤ 2e-2 at n = 40, order 40 → 80 ≥ 0.8; Ca ≤ 5e-3 at n = 40; Measured: **jump 9.2e-3, 5.7e-1, 1.15 (n = 20, 40, 80); Ca 1.7e-2, 1.0e-1, 1.3e-1: registered, not met**
  - **Cause:** "The registered dt is 6 and 18 times the capillary bound at n = 40 and 80"
  - **Next action:** "A semi-implicit surface tension, which relaxes the step limit for short runs, came with"
  - **Impact:** 2D level sets and two-phase flow with surface tension: not established: "jump ≤ 2e-2 at n = 40, order 40 → 80 ≥ 0.8; Ca ≤ 5e-3 at n = 40"
- **Item** ([Validation](../packages/galerkin/level_set.md#validation)): Id: L10; Case: Injections: (i) surface-tension sign; (ii) δ doubled; (iii) backward Euler in the advection; (iv) gravity reversed in L7 to t = 0.5; (v) redistancing shifted by h/4; Gate: each fails its gate by the factor; Measured: (i) 0.87 (≥ 0.2), (ii) 0.82 (≥ 0.1): detected, but the unperturbed L5 run already fails; (iii) order 0.97 (< 1.5): met; (iv) y_c(0.5) = 0.447 (< 0.5): met; **(v) 8.1e-3, 4.0× the L2 gate: detected, but the registered 10× is not met**
  - **Cause:** "which is only 3.9 times the L2 gate of 2e-3"
  - **Next action:** not documented
  - **Impact:** 2D level sets and two-phase flow with surface tension: not established: "each fails its gate by the factor"
- **Item** ([Stage 2: semi-implicit surface tension, interface-preserving redistancing, reused Jacobian](../packages/galerkin/level_set.md#stage-2-semi-implicit-surface-tension-interface-preserving-redistancing-reused-jacobian)): Id: G2; Case: The same at n = 40, dt = 0.05 (about 30 times the capillary bound), 100 steps; Gate: Ca ≤ 5e-3 at every step; jump ≤ 2e-2 at t = 5; Measured: **Ca grows from 1.8e-4 to 0.13; jump 0.73: registered, not met**
  - **Cause:** "does not suppress the slow growth of spurious currents over long runs at steps above the explicit bound"
  - **Next action:** "A surface-tension coupling that stays stable over long runs at steps above the capillary bound is the"
  - **Impact:** 2D level sets and two-phase flow with surface tension: not established: "Ca ≤ 5e-3 at every step; jump ≤ 2e-2 at t = 5"
- **Item** ([Stage 2: semi-implicit surface tension, interface-preserving redistancing, reused Jacobian](../packages/galerkin/level_set.md#stage-2-semi-implicit-surface-tension-interface-preserving-redistancing-reused-jacobian)): Id: G3; Case: Capillary oscillation, mode 2, semi-implicit, dt = T/100; Gate: period within 3% of 0.49085 s; Measured: **no period: registered, not met.** The second moment crosses zero at t = 0.120 (T/4 = 0.123) but then grows to −8.2e-4, 3.3 times its initial 2.45e-4, instead of returning; it crosses again only at t = 0.830, so only 2 of the 4 crossings occur in 2 T. dt = 4.9e-3 is 3.1 times the capillary bound (1.9 h)
  - **Cause:** "The miss agrees with G2"
  - **Next action:** "G2, G3 and G11 (iv) are judged again with it"
  - **Impact:** 2D level sets and two-phase flow with surface tension: not established: "period within 3% of 0.49085 s"
- **Item** ([Stage 2: semi-implicit surface tension, interface-preserving redistancing, reused Jacobian](../packages/galerkin/level_set.md#stage-2-semi-implicit-surface-tension-interface-preserving-redistancing-reused-jacobian)): Id: G5b; Case: Cost per step at h = 1/40; Gate: reused ≥ 2× faster; Measured: **1.57× (9.03 against 5.76 s/step): registered, not met**. Old main with the stage-1 defaults, measured the same way afterwards: 10.04 s/step, so `reused` with the new options is 1.74× faster than before
  - **Cause:** "Reusing the Jacobian removes only the repeated factorizations, so the speedup is bounded by the share of the rest."
  - **Next action:** "A profile after the batched rewrite is the next step for"
  - **Impact:** 2D level sets and two-phase flow with surface tension: not established: "reused ≥ 2× faster"
- **Item** ([Stage 2: semi-implicit surface tension, interface-preserving redistancing, reused Jacobian](../packages/galerkin/level_set.md#stage-2-semi-implicit-surface-tension-interface-preserving-redistancing-reused-jacobian)): Id: G7; Case: Rising bubble, case 2, h = 1/40; Gate: first rise-velocity maximum within 3% and its time within 0.03; y_c(3) within 1.5%; minimum circularity reported; Measured: 0.2500 (−0.97%) at t = 0.7325 (−0.0007): met. **y_c(3) 1.1073 (−2.7%): registered, not met**. Minimum circularity 0.487 at t = 3 (reported)
  - **Cause:** "The paper's own codes at h = 1/40 give final centroids from 1.0843 (FreeLIFE) to 1.1303 (TP2D)."
  - **Next action:** "Test case 2 at h = 1/80 is the next run for its centroid (G7)."
  - **Impact:** 2D level sets and two-phase flow with surface tension: not established: "y_c(3) within 1.5%"
- **Item** ([Stage 2: semi-implicit surface tension, interface-preserving redistancing, reused Jacobian](../packages/galerkin/level_set.md#stage-2-semi-implicit-surface-tension-interface-preserving-redistancing-reused-jacobian)): Id: G8; Case: Single vortex without area correction, interface-preserving; Gate: area ≤ 1e-2 at n = 128; shape order 64 → 128 ≥ 1.5; Measured: area 2.3e-2, 1.3e-3, 5.8e-3 (n = 32, 64, 128); shape 1.0e-2, 3.3e-3, 1.3e-3, orders 1.59 and **1.37: registered, not met** (stage-1 geometric: 2.6e-2, order 0.90). Registered budget of 6 h exceeded (6.9 h)
  - **Cause:** "the cause of its drop at n = 128 is not determined"
  - **Next action:** "The single vortex at n = 256 would"
  - **Impact:** 2D level sets and two-phase flow with surface tension: not established: "shape order 64 → 128 ≥ 1.5"
- **Item** ([Stage 2: semi-implicit surface tension, interface-preserving redistancing, reused Jacobian](../packages/galerkin/level_set.md#stage-2-semi-implicit-surface-tension-interface-preserving-redistancing-reused-jacobian)): Id: G11; Case: Injections: (i) flipped semi-implicit sign; (ii) a single reused solve; (iii) geometric instead of interface-preserving; (iv) σ × 4 in G3; Gate: each detected; Measured: (i) Newton fails at step 3; (ii) 1.8e-5 (≥ 1e-6); (iii) area change 1.6e-4 (≥ 1e-6): detected; (iv) **not decidable**: the run with σ × 4 fails at step 49 (t = 0.24 s, Newton residual 2.9e-10), but the uninjected G3 gives no period either, so the rule (period error ≥ 10 times the gate) cannot be applied
  - **Cause:** "the uninjected G3 gives no period either"
  - **Next action:** "G2, G3 and G11 (iv) are judged again with it"
  - **Impact:** 2D level sets and two-phase flow with surface tension: not established: "(iv) σ × 4 in G3"
- **Item** ([Stage 2: semi-implicit surface tension, interface-preserving redistancing, reused Jacobian](../packages/galerkin/level_set.md#stage-2-semi-implicit-surface-tension-interface-preserving-redistancing-reused-jacobian)): - **Stage-1 defaults.** Stage 2 registered that the stage-1 defaults stay byte-identical. That is **registered, not met**: their results change by up to 6e-13 relative, because the two-phase element integrals are now summed in a different order (batched products). Added after that measurement: the stage-1 pins still hold at their 1e-8 tolerance, and no pin was regenerated.
  - **Cause:** "summed in a different order (batched products)"
  - **Next action:** not documented
  - **Impact:** 2D level sets and two-phase flow with surface tension: not established: "Stage 2 registered that the stage-1 defaults stay byte-identical"
- **Item** ([Which redistancing for which flow](../packages/galerkin/level_set.md#which-redistancing-for-which-flow)): Check: Area of the same bubbles; Registered: at most 10 % worse; Measured: **not decidable**: the two references differ too much
  - **Cause:** "the two references differ too much"
  - **Next action:** not documented
  - **Impact:** 2D level sets and two-phase flow with surface tension: not established: "Area of the same bubbles"
- **Item** ([Which redistancing for which flow](../packages/galerkin/level_set.md#which-redistancing-for-which-flow)): Check: Second moment of 7 oscillating drops; Registered: at most 10 % worse; Measured: **not decidable**: the two references differ too much
  - **Cause:** "the two references differ too much"
  - **Next action:** not documented
  - **Impact:** 2D level sets and two-phase flow with surface tension: not established: "Second moment of 7 oscillating drops"
- **Item** ([Which redistancing for which flow](../packages/galerkin/level_set.md#which-redistancing-for-which-flow)): Check: Largest speed of 7 drops at rest (La 12 to 2,293) after 150 steps; Registered: at most 10 % worse; Measured: **4 of 7 worse, all from La = 339 on, by up to 9.7 times: registered, not met**
  - **Cause:** "the other keeps what advection made of it, and the surface tension reads its normal there"
  - **Next action:** "a redistancing that restores the distance beside the interface without moving it"
  - **Impact:** 2D level sets and two-phase flow with surface tension: not established: "Largest speed of 7 drops at rest (La 12 to 2,293) after 150 steps"
- **Item** ([Which redistancing for which flow](../packages/galerkin/level_set.md#which-redistancing-for-which-flow)): Check: Pressure jump of the same drops; Registered: at most 10 % worse; Measured: **1 of 7 worse (La = 2,293), 6 better: registered, not met**
  - **Cause:** "the other keeps what advection made of it, and the surface tension reads its normal there"
  - **Next action:** "a redistancing that restores the distance beside the interface without moving it"
  - **Impact:** 2D level sets and two-phase flow with surface tension: not established: "Pressure jump of the same drops"
- **Item** ([Which redistancing for which flow](../packages/galerkin/level_set.md#which-redistancing-for-which-flow)): Check: Shape of the same drops; Registered: at most 10 % worse; Measured: **1 of 7 worse (La = 2,293), 6 better: registered, not met**
  - **Cause:** "the other keeps what advection made of it, and the surface tension reads its normal there"
  - **Next action:** "a redistancing that restores the distance beside the interface without moving it"
  - **Impact:** 2D level sets and two-phase flow with surface tension: not established: "Shape of the same drops"
- **Item** ([Stage 3: balanced force, redistancing to the P2 curve, the step bound](../packages/galerkin/level_set.md#stage-3-balanced-force-redistancing-to-the-p2-curve-the-step-bound)): Id: B8; Case: The curvature guard; Gate: load finite and in the band; κ_h within 50% of 1/R in the band; Measured: first two parts met; **κ_h R in the band from 0.54 to 2.28: registered, not met**. The gate takes 1/R, while the level curves inside the band have curvature 1/(R ± ε)
  - **Cause:** "The gate takes 1/R, while the level curves inside the band have curvature 1/(R ± ε)"
  - **Next action:** not documented
  - **Impact:** 2D level sets and two-phase flow with surface tension: not established: "κ_h within 50% of 1/R in the band"
- **Item** ([Stage 3: balanced force, redistancing to the P2 curve, the step bound](../packages/galerkin/level_set.md#stage-3-balanced-force-redistancing-to-the-p2-curve-the-step-bound)): Id: D1; Case: Oscillating drop at half the bound, 2 periods, redistancing every step ("always") or never, n = 40, 56, 80; Gate: the decay-rate error shrinks with n; Measured: never: −83.6, −63.8, −43.2%: shrinks (met, though large). **Always: −8.3, −13.5, −4.7%: registered, not met** (it grows from 40 to 56). Period errors 0.8 to 5.0%. On this release's engine, n = 40 only: **always −15.1%** (period 3.4%), never −83.7% (period 5.0%). **n = 56 and 80: registered, not judged on this engine** (about 18 h of runs, not made)
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 2D level sets and two-phase flow with surface tension: not established: "the decay-rate error shrinks with n"
- **Item** ([Wetting and thermocapillary (Marangoni) flow](../packages/galerkin/level_set.md#wetting-and-thermocapillary-marangoni-flow)): - Checked on new runs at n = 32, registered before them: it warned at the break step in all six that broke (90° → 45° at step 19, 90° → 120° at 11, 120° → 135° at 35, 90° → 128° at 9, caps at rest of 130° at 9 and 150° at 39). It stayed quiet in all eight that did not break, two separate drops among them. Only four of those eight kept their area within 1e-3, against six registered: **the quiet side is registered, not met** (the others changed their area by 0.105–0.28% while keeping their shape within 1.2%).
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 2D level sets and two-phase flow with surface tension: not established: "the quiet side is registered, not met"
- **Item** ([Wetting and thermocapillary (Marangoni) flow](../packages/galerkin/level_set.md#wetting-and-thermocapillary-marangoni-flow)): Id: MA2b; Case: The same, μ1/μ2 = 2, k1/k2 = 0.5; Gate: as MA2a; Measured: u∞ −0.19%: met. **L2 at 64 5.62%, order 0.35: registered, not met**
  - **Cause:** "Its reference assumes a flat interface that no fluid crosses."
  - **Next action:** not documented
  - **Impact:** 2D level sets and two-phase flow with surface tension: not established: "as MA2a"
- **Item** ([Wetting and thermocapillary (Marangoni) flow](../packages/galerkin/level_set.md#wetting-and-thermocapillary-marangoni-flow)): Id: MA2d; Case: MA2b's cell with σ0 = 100 (the interface balance reached), n = 32, t_end = 0.1 s; Gate: ratios at y = ∓0.5 within 2% of 1; L2 ≤ 3.5%; Measured: 1.0041 and 0.9986: met. **L2 4.24%: registered, not met**. On this engine: 1.0026 and 1.0001, met; **L2 4.41%, not met**
  - **Cause:** "the miss is the first-order mesh convergence of the smoothed interface"
  - **Next action:** "the gate would need about n = 40"
  - **Impact:** 2D level sets and two-phase flow with surface tension: not established: "L2 ≤ 3.5%"
- **Item** ([Wetting and thermocapillary (Marangoni) flow](../packages/galerkin/level_set.md#wetting-and-thermocapillary-marangoni-flow)): Id: W-a spreading (WA2, WA3), WB2; Case: a semicircle moving to 60° and 120°; the same with Navier slip; Gate: b and H within 2% of the cap at R/h = 20; Measured: WA2 at R/h = 10, 60°, on the engine with the wall value below: over its 3 h budget at step 20 of 630, not evaluated. The rest not run. **Drops that change angle break up at the wall: registered, not met**
  - **Cause:** "drop breaks without the ray as well"
  - **Next action:** not documented
  - **Impact:** 2D level sets and two-phase flow with surface tension: not established: "b and H within 2% of the cap at R/h = 20"
- **Item** ([Wetting and thermocapillary (Marangoni) flow](../packages/galerkin/level_set.md#wetting-and-thermocapillary-marangoni-flow)): Id: W-a wall value (amendment 3, item 3); Case: n · n_w = −cos θ_e only where the closest point is a contact point or on its ray; Gate: to be used for every W-a run; Measured: tried: stopped no break, and broken runs changed their area by up to +14%. **Not taken: registered, not met**
  - **Cause:** "it stopped no break"
  - **Next action:** not documented
  - **Impact:** 2D level sets and two-phase flow with surface tension: not established: "to be used for every W-a run"
- **Item** ([Wetting and thermocapillary (Marangoni) flow](../packages/galerkin/level_set.md#wetting-and-thermocapillary-marangoni-flow)): Id: Sag limit 0.02 h (post hoc); Case: the sag warning before the break; Gate: quiet on whole runs, before every break; Measured: before the breaks seen, but the review's whole runs reached 0.019 h. **No margin: registered, not met**; the limit stays 0.1 h
  - **Cause:** "leaves no margin over the whole runs"
  - **Next action:** not documented
  - **Impact:** 2D level sets and two-phase flow with surface tension: not established: "quiet on whole runs, before every break"

### [lithium_ion.md](../packages/galerkin/lithium_ion.md)

- **Item** ([Validation](../packages/galerkin/lithium_ion.md#validation)): Check: V1b; Case: order of the last three Newton residuals above the 1e-12 floor of the solves giving those states; Registered threshold: ≥ 1.8; Measured: t = 0: 1.96 (λ = 1), 2.01 (λ = 1e3), met; 10 s: 1.54, 1.15 and 1800 s: 1.42, 1.38: **registered, not met** (a step's first residual is mostly in the linear particle rows, so the estimate from three residuals reads low)
  - **Cause:** "a step's first residual is mostly in the linear particle rows"
  - **Next action:** not documented
  - **Impact:** Lithium-ion cell, porous-electrode (P2D) model: not established: "10 s: 1.54, 1.15 and 1800 s: 1.42, 1.38"
- **Item** ([Validation](../packages/galerkin/lithium_ion.md#validation)): Check: V3c; Case: c_s(r) at x = 0 and L against D1 with the uniform flux, 1800 s, λ = 1e4; Registered threshold: ≤ 1e-4 q R/D; Measured: **registered, not met**: 5.6e-4, largest at the particle centre; the radial P1 error there (the particle alone: 5.5e-4 at n_r 40, 1.6e-4 at n_r 80; 1.7e-5 at the surface)
  - **Cause:** "largest at the particle centre; the radial P1 error there"
  - **Next action:** not documented
  - **Impact:** Lithium-ion cell, porous-electrode (P2D) model: not established: "5.6e-4, largest at the particle centre"
- **Item** ([Validation](../packages/galerkin/lithium_ion.md#validation)): Check: V4; Case: λ (c − c_e,0) against D4, constant-D, at 600 and 1800 s, level 4, n_r 20, 5 s steps; Registered threshold: ≤ 5e-4 of D4's range at λ = 1000; error(10)/error(100) ≥ 5; Measured: 1.0e-5, 5.0e-6; ratios 10.5, 6.3: met. Default size (level 2, n_r 10, 10 s): ratios 12.1 and 1.9: the 1800 s ratio **registered, not met** (λ = 100 sits at level 2's discretization error, 2.2e-5)
  - **Cause:** "λ = 100 sits at level 2's discretization error, 2.2e-5"
  - **Next action:** not documented
  - **Impact:** Lithium-ion cell, porous-electrode (P2D) model: not established: "ratios 12.1 and 1.9"
- **Item** ([Validation](../packages/galerkin/lithium_ion.md#validation)): Check: V8; Case: charge: Σ_n w a j = I, Σ_p w a j = −I, collector current = I, every state of every run; Registered threshold: ≤ 1e-9 relative (absolute at I = 0); Measured: met, except the start of the zero-current relaxation runs (V5), absolute and at the solid rows' rounding floor: up to 1.34e-9 A/m², **registered, not met**; **an identity of the scheme, not counted as validation**
  - **Cause:** "absolute and at the solid rows' rounding floor"
  - **Next action:** not documented
  - **Impact:** Lithium-ion cell, porous-electrode (P2D) model: not established: "up to 1.34e-9 A/m²"
- **Item** ([Validation](../packages/galerkin/lithium_ion.md#validation)): Check: V11 t; Case: dt 20 … 1.25 s from the consistent start, level 4, n_r 20; Registered threshold: order ≥ 0.9 on V at 60, 600, 1800 s and on t_end; estimate at 1.25 s ≤ 5e-5 V at 60 s, ≤ 1e-5 V at 600 and 1800 s; Measured: orders 0.99, 1.03, 1.00, 1.00; 8.3e-7 and 1.5e-7 V at 600 and 1800 s: met; 1.26e-4 V at 60 s: **registered, not met** (the backward-Euler error of the first seconds, see the step estimate)
  - **Cause:** "the backward-Euler error of the first seconds"
  - **Next action:** not documented
  - **Impact:** Lithium-ion cell, porous-electrode (P2D) model: not established: "1.26e-4 V at 60 s"
- **Item** ([PyBaMM reference (V12)](../packages/galerkin/lithium_ion.md#pybamm-reference-v12)): Case: 1C; V (V): 2.56e-5; t_end: 9.1e-7; c_e: 0.191; φ_e − φ_e(0) (V): 1.60e-5 (reference not converged: 1.5e-5); c_ss n, p: 0.122, 0.111; c_s(r): **2.01: registered, not met**; post hoc: our radial error at the particle centre (n_r 80: 0.59)
  - **Cause:** "they are our radial P1 error at the centre (V3c)"
  - **Next action:** "give more radial elements than the default: with n_r 80 the particle-centre difference to PyBaMM fell to 0.59 mol/m³ at 1C"
  - **Impact:** Lithium-ion cell, porous-electrode (P2D) model: not established: "**2.01: registered, not met**"
- **Item** ([PyBaMM reference (V12)](../packages/galerkin/lithium_ion.md#pybamm-reference-v12)): Case: 2C; V (V): **5.05e-5: registered, not met**; post hoc: our time step in the first seconds (1 s steps: 2.46e-5); t_end: 4.6e-7; c_e: 0.378 (reference not converged: 0.38); φ_e − φ_e(0) (V): 3.18e-5 (reference not converged: 3.1e-5); c_ss n, p: 0.223, 0.225; c_s(r): **4.09: registered, not met**; post hoc: our radial error at the particle centre (n_r 80: 1.22)
  - **Cause:** "falls mainly with our time step (1 s steps: 2.5e-5 V)"
  - **Next action:** "At 2C, take steps graded from 1 ms to 1 s and then 1 s steps to the end"
  - **Impact:** Lithium-ion cell, porous-electrode (P2D) model: not established: "**5.05e-5: registered, not met**"
- **Item** ([PyBaMM reference (V12)](../packages/galerkin/lithium_ion.md#pybamm-reference-v12)): **Default size** (level 4, n_r 20, graded to 5 s, no halving; registered V ≤ 5e-4 V, t_end ≤ 1e-3): t_end 1.3e-5: met; V: **registered, not met**, 7.0e-4 V at 25 s, the backward-Euler error of the 5 s steps while the electrolyte polarises (5.2e-4 V at 10 s, 3.8e-5 V at 300 s, 1.2e-5 V and less after 600 s).
  - **Cause:** "the backward-Euler error of the 5 s steps while the electrolyte polarises"
  - **Next action:** not documented
  - **Impact:** Lithium-ion cell, porous-electrode (P2D) model: not established: "7.0e-4 V at 25 s"
- **Item** ([Step estimate (S1–S11)](../packages/galerkin/lithium_ion.md#step-estimate-s1s11)): Case: S11; Times: 1C, 5 s steps to 1800 s; True error (mV): 1.10; Largest estimate (mV): 0.98; Warned: **no: registered, not met**
  - **Cause:** "whose first step's error (1.10 mV) is above the limit and its estimate (0.98 mV) just below the threshold"
  - **Next action:** not documented
  - **Impact:** Lithium-ion cell, porous-electrode (P2D) model: not established: "Warned: **no: registered, not met**"
- **Item** ([Step estimate (S1–S11)](../packages/galerkin/lithium_ion.md#step-estimate-s1s11)): Every reference converged (uncertainties 0.0002–0.025 mV). P1: **registered, not met** for S11, whose first step's error (1.10 mV) is above the limit and its estimate (0.98 mV) just below the threshold; met for S1–S6. P2 met (S7, S8, S10 below 0.5 mV, no false warning; S9 between 0.5 and 1 mV, not counted). P4 met (the example: 0.41 mV, no warning). At judged first steps the estimate is 0.9 to 1.4 times the true error; at later judged steps it is local and far below the error carried from earlier steps, as the warning's words say.
  - **Cause:** "whose first step's error (1.10 mV) is above the limit and its estimate (0.98 mV) just below the threshold"
  - **Next action:** not documented
  - **Impact:** Lithium-ion cell, porous-electrode (P2D) model: not established: "P1: **registered, not met** for S11"
- **Item** ([Radial estimate](../packages/galerkin/lithium_ion.md#radial-estimate)): Criterion: R1; Registered: largest estimate over largest true error in [0.5, 2], surface and inside, per electrode; C1: met: 0.86–1.00 on 58 (2 with the reference not converged); C2: **registered, not met**: 0.13–1.67, 20 of 58 outside (the surface early, 0.13–0.50); C3': —
  - **Cause:** "C2 underestimates the early surface error, which falls like 1/n_r there"
  - **Next action:** not documented
  - **Impact:** Lithium-ion cell, porous-electrode (P2D) model: not established: "0.13–1.67, 20 of 58 outside"
- **Item** ([Radial estimate](../packages/galerkin/lithium_ion.md#radial-estimate)): Criterion: R2a; Registered: every case above 1 mV warns; C1: met on Q14, Q15 (the cases whose uncertainty is within 0.02 mV); C2: **registered, not met** (Q15: 0.44 mV); C3': met on Q14, Q15
  - **Cause:** "C2 underestimates the early surface error, which falls like 1/n_r there"
  - **Next action:** not documented
  - **Impact:** Lithium-ion cell, porous-electrode (P2D) model: not established: "(Q15: 0.44 mV)"
- **Item** ([Radial estimate](../packages/galerkin/lithium_ion.md#radial-estimate)): Criterion: R2b; Registered: at least three judged cases below 0.5 mV, at most one warns; C1: **registered, not met**: no judged case below 0.5 mV (Q10, Q11 have uncertainties 0.080 and 0.041 mV); met in the follow-up below (6 admitted, none warns); C2: **registered, not met**; C3': **registered, not met**
  - **Cause:** "because the judging cases hold too few small errors that the references resolve"
  - **Next action:** "met in the follow-up below (6 admitted, none warns)"
  - **Impact:** Lithium-ion cell, porous-electrode (P2D) model: not established: "no judged case below 0.5 mV"
- **Item** ([Radial estimate](../packages/galerkin/lithium_ion.md#radial-estimate)): Criterion: R2c; Registered: voltage effectivity in [0.33, 3] above 0.1 mV; C1: met: 0.78, 0.87, 0.79 (Q13–Q15); C2: **registered, not met**: 0.47, 0.29, 0.23; C3': —
  - **Cause:** "C2 underestimates the early surface error, which falls like 1/n_r there"
  - **Next action:** not documented
  - **Impact:** Lithium-ion cell, porous-electrode (P2D) model: not established: "0.47, 0.29, 0.23"
- **Item** ([Radial estimate](../packages/galerkin/lithium_ion.md#radial-estimate)): **By the registered selection rule no candidate is chosen**: the rule asks for R2a and R2b, and R2b is not met by any candidate, because the judging cases hold too few small errors that the references resolve. **C1 is implemented post hoc**: it meets every other criterion, and with a voltage uncertainty bound of one fifth of each judgement's own threshold (0.2 mV for R2a, 0.1 mV for R2b, chosen after the results, post hoc) it meets R2a on all eight cases above 1 mV that the bound admits (Q1–Q3, Q5, Q6, Q12, Q14, Q15) with no false warning, R2b still holding only two cases below 0.5 mV (Q10, Q11, neither warned). C2 underestimates the early surface error, which falls like 1/n_r there, as expected before the runs. C3' warns on every case above 1 mV and on none below 0.5 mV, but is a bound (1.27–1.95 times the true error) and is not implemented; as a hand check of the early error it is 1.3 to 2 times too large. The registered interior warning (above 1 % of c_max) is not raised: by the registered rule it is dropped because no judging case at usual settings (n_r ≥ 10, 2C or less) reached it (largest 0.62 %, Q9); the interior estimate is in the fields and the summary.
  - **Cause:** "because the judging cases hold too few small errors that the references resolve"
  - **Next action:** "R2b is met and C1 stays by the follow-up's rule"
  - **Impact:** Lithium-ion cell, porous-electrode (P2D) model: not established: "By the registered selection rule no candidate is chosen"
- **Item** ([Radial estimate](../packages/galerkin/lithium_ion.md#radial-estimate)): C1: R1 0.89–0.95 on 16 judgements (met); it warns on all four cases, every one above 1 mV, with 0.82–0.92 of the true voltage error; R2a and R2c admit no held-out case at the 0.02 mV bound (not decidable; post hoc, at 0.2 mV, H1 and H2 are admitted and met); no case lies below 0.5 mV. C2: R1 0.39–1.23, 6 of 16 outside (**registered, not met**), and it warns on H4 only.
  - **Cause:** "C2 underestimates the early surface error, which falls like 1/n_r there"
  - **Next action:** not documented
  - **Impact:** Lithium-ion cell, porous-electrode (P2D) model: not established: "R1 0.39–1.23, 6 of 16 outside"
- **Item** ([Radial estimate](../packages/galerkin/lithium_ion.md#radial-estimate)): Injection: (r8) C3' with h = R; Registered check: R2b; Caught: false warnings on Q10 and Q11 (12.6 and 6.0 mV); R2b itself not met, as above
  - **Cause:** "R2b itself not met, as above"
  - **Next action:** not documented
  - **Impact:** Lithium-ion cell, porous-electrode (P2D) model: not established: "false warnings on Q10 and Q11"
- **Item** ([Radial estimate](../packages/galerkin/lithium_ion.md#radial-estimate)): Injection: (r9) the voltage share not at the step nearest t*; Registered check: R2a on Q13–Q15; Caught: **registered, not met**: Q13–Q15 still warn or keep their estimate (the first output is a judged step there); in the follow-up below, on a case whose judged steps miss the early peak, the t* step is needed
  - **Cause:** "the first output is a judged step there"
  - **Next action:** "in the follow-up below, on a case whose judged steps miss the early peak, the t* step is needed"
  - **Impact:** Lithium-ion cell, porous-electrode (P2D) model: not established: "Q13–Q15 still warn or keep their estimate"

### [low_mach_buoyant_flow.md](../packages/galerkin/low_mach_buoyant_flow.md)

- **Item** ([Validation](../packages/galerkin/low_mach_buoyant_flow.md#validation)): Check: V2; Case: (a) J d against central differences in 20 random directions, per row group (momentum, continuity, heat, mass) with the P_k column, T2 at Ra 1e4, 8 × 8, none; (b) the order of the last three Newton residuals: 8 × 8 and 16 × 16 at Ra 1e4, and T2 at Ra 1e5 on 32 × 32 (slow); Threshold: (a) 1e-6; (b) ≥ 1.8; with SUPG reported; Measured: (a) 6.2e-11, 1.2e-10, 1.7e-10, 1.0e-9; (b) on the triple before the last residual (post hoc, see the notes) 1.70 and 1.51, registered, not met (the last triple 1.97 and 2.25); 32 × 32: 1.47, registered, not met; SUPG 0.87 and 1.15; the C564 table law 2.01 (reported)
  - **Cause:** "the last is at the rounding of the rows"
  - **Next action:** not documented
  - **Impact:** Low-Mach buoyant flow in 2D: natural convection of a gas with variable density: not established: "1.70 and 1.51, registered, not met"
- **Item** ([Validation](../packages/galerkin/low_mach_buoyant_flow.md#validation)): Check: V5; Case: small ε, Ra 1e4, 16 × 16, none: Sutherland at ε 0.02, 0.01, 0.005 against `galerkin.buoyant_flow` with rho_0, mu(T_0), k(T_0), beta = 1/T_0, T_ref = T_0 on the same mesh; Threshold: (a) the field difference (u in alpha_0/L, T in ΔT): order in ε 0.9–1.1; (b) the departures of the mean Nu and of P_k/P_fill − 1: order 1.8–2.2; Measured: (a) 0.999, 0.990; (b) P_k 2.000, 2.000; Nu −0.78, −0.15, registered, not met (see the notes); constant properties against constant laws (reported): order 0.987
  - **Cause:** "whose divergence is zero against P1 functions only"
  - **Next action:** not documented
  - **Impact:** Low-Mach buoyant flow in 2D: natural convection of a gas with variable density: not established: "Nu −0.78, −0.15"
- **Item** ([Validation](../packages/galerkin/low_mach_buoyant_flow.md#validation)): Check: V6; Case: T1 and T2, Ra 1e6, 1/16, 1/32, 1/64 (slow); Threshold: on 1/64: Nu (hot and cold) within 5e-4 of the reference; P_k/P_0 within 5e-5; the successive differences of Nu shrink (ratio ≥ 2); Measured: the table below. T1: Nu met (−1.23e-4, −7.9e-5), P/P_0 +7.9e-5, registered, not met; T2: Nu −1.03e-3 and −7.4e-4, P/P_0 +6.6e-4, registered, not met; ratios 13.7, 18.6 (T1) and 4.15, 4.18 (T2), met
  - **Cause:** "so T2 on these uniform meshes is not in its asymptotic range"
  - **Next action:** "what is missing is resolution: a finer or graded mesh, which the uniform 1/64 ladder does not reach"
  - **Impact:** Low-Mach buoyant flow in 2D: natural convection of a gas with variable density: not established: "P/P_0 +7.9e-5, registered, not met; T2: Nu −1.03e-3 and −7.4e-4, P/P_0 +6.6e-4"
- **Item** ([Validation](../packages/galerkin/low_mach_buoyant_flow.md#validation)): Check: V16; Case: T1 at Ra 1e6, 1/32, vented: (a) P_k prescribed as the mass-constrained run's; (b) P_k = 0.856338 P_0 (slow); Threshold: (a) u, p, T within 1e-10 of range of the mass-constrained run, the returned mass within 1e-12 of m_k; (b) the same within 2e-5; Measured: (a) 3.1e-15, mass 8.9e-16; (b) fields 9.5e-4, mass 1.29e-3, registered, not met (see the notes)
  - **Cause:** "it is 1.29e-3 away (0.8574457)"
  - **Next action:** not documented
  - **Impact:** Low-Mach buoyant flow in 2D: natural convection of a gas with variable density: not established: "(b) fields 9.5e-4, mass 1.29e-3"
- **Item** ([Validation](../packages/galerkin/low_mach_buoyant_flow.md#validation)): - **V6, registered, not met.** On 1/64 T1's P/P_0 is 7.9e-5 from the reference (5e-5) while its Nu is within 1.3e-4; T2's Nu is 1.03e-3 (hot) and 7.4e-4 (cold) from the reference and its P/P_0 6.6e-4. The successive differences shrink by 13.7 to 18.6 for T1 but only by about 4 for T2, so T2 on these uniform meshes is not in its asymptotic range: its two walls' Richardson values (8.7019 and 8.6919) disagree by 1e-3, and the cold wall's smallest local Nu is 0.238 on 1/16 against 0.7575. The cold layer at 240 K is the thinnest (nu about 5 times smaller than at 600 K). P is not the far smaller error the threshold assumed: it follows the mean of 1/T, and its error is of the size of the energy balance on each mesh (T2: 2.1e-2, 5.9e-3, 6.6e-4 against balances 2.4e-2, 4.8e-3, 2.9e-4). The discretization is the one registered (V12 matches an independent assembly to 4e-15, V3 converges at the element orders), so what is missing is resolution: a finer or graded mesh, which the uniform 1/64 ladder does not reach.
  - **Cause:** "so T2 on these uniform meshes is not in its asymptotic range"
  - **Next action:** "what is missing is resolution: a finer or graded mesh, which the uniform 1/64 ladder does not reach"
  - **Impact:** Low-Mach buoyant flow in 2D: natural convection of a gas with variable density: not established: "T2's Nu is 1.03e-3 (hot) and 7.4e-4 (cold) from the reference"
- **Item** ([Validation](../packages/galerkin/low_mach_buoyant_flow.md#validation)): - **V5, registered, not met.** The departure of the mean Nu from the Boussinesq engine does not fall as ε²: 1.25e-5, 2.14e-5, 2.38e-5 at ε 0.02, 0.01, 0.005 (orders −0.78, −0.15). The fields (order 0.99) and P_k (2.000) do. Post hoc: the −(2/3) mu div u div v term acts on the discrete Taylor–Hood velocity, whose divergence is zero against P1 functions only, so on one mesh the ε → 0 limit is not the Boussinesq engine's discrete system. With that term left out (a diagnosis, not the model) the departures are 1.24e-5, 3.48e-6, 1.05e-6. The registered "the same mesh cancels the discretization error" does not hold for this term; the offset 2.4e-5 is of the discretization's size. Measured post hoc at the smallest ε, 0.005, on two meshes: the departure falls from 2.38e-5 on 1/16 to 1.45e-6 on 1/32, an observed order of 4.0 in h, and it does not fall with ε (order 0 in ε): a discretization floor, not a model departure. Without the term it is 1.05e-6 and 6.9e-7. On 1/32 the ε ladder gives 8.58e-6, 5.6e-7, 1.45e-6, not monotone: there the floor is still of the size of the ε² departure at the smallest ε, with the opposite sign. To close V5 the floor must lie well below the ε² departure: a finer mesh than 1/32 at these ε, or larger ε.
  - **Cause:** "the −(2/3) mu div u div v term acts on the discrete Taylor–Hood velocity"
  - **Next action:** "To close V5 the floor must lie well below the ε² departure: a finer mesh than 1/32 at these ε, or larger ε."
  - **Impact:** Low-Mach buoyant flow in 2D: natural convection of a gas with variable density: not established: "The departure of the mean Nu from the Boussinesq engine does not fall as ε²"
- **Item** ([Validation](../packages/galerkin/low_mach_buoyant_flow.md#validation)): - **V2b on 32 × 32, registered, not met.** The last three residuals 4.2e-6, 3.2e-10, 2.7e-16 give 1.47: the last is at the rounding of the rows, which a quadratic step from 3.2e-10 would undershoot. The triple before gives 1.70. The Jacobian is exact to V2a's 1e-9. Post hoc, the default 8 × 8 and 16 × 16 checks take the triple before the last residual, because the last (2.2e-16, 2.6e-16) is at rounding and moves with the BLAS kernel: 4.5e-3, 2.8e-5, 5.2e-9 give 1.70 and 3.1e-3, 1.9e-5, 8.5e-9 give 1.51, below 1.8, so V2b is not met there either. Newton reaches its quadratic phase only in the last steps; the last triple gives 1.97 and 2.25.
  - **Cause:** "Newton reaches its quadratic phase only in the last steps"
  - **Next action:** not documented
  - **Impact:** Low-Mach buoyant flow in 2D: natural convection of a gas with variable density: not established: "The last three residuals 4.2e-6, 3.2e-10, 2.7e-16 give 1.47"
- **Item** ([Validation](../packages/galerkin/low_mach_buoyant_flow.md#validation)): - **V16 (b), registered, not met.** With P_k = 0.856338 P_0 the fields move 9.5e-4 of their range and the mass 1.29e-3 from the mass-constrained 1/32 run. The threshold assumed that run's P within V6's 5e-5 band of the reference; it is 1.29e-3 away (0.8574457), so the prescribed reference pressure is a different state by that much. (a) shows the two formulations are the same discrete system: 3.1e-15 and a mass of 8.9e-16.
  - **Cause:** "it is 1.29e-3 away (0.8574457)"
  - **Next action:** not documented
  - **Impact:** Low-Mach buoyant flow in 2D: natural convection of a gas with variable density: not established: "With P_k = 0.856338 P_0 the fields move 9.5e-4 of their range"
- **Item** ([Validation](../packages/galerkin/low_mach_buoyant_flow.md#validation)): - **V7, not decidable.** 1/32 and 1/64 ran; 1/128, the mesh the thresholds judge, was not run. The 1/64 run peaked at 3.95 GB for about 54,000 unknowns, and the growth from 1/32 (0.60 GB) projects 1/128 well above the 8 GB a single study process may use here, so no verdict is given. Measured (relative to the reference): 1/32 Nu hot 15.61499 (−3.85e-2), cold 15.99291 (−1.53e-2), P/P_0 0.9407646 (+1.97e-2), 119 s; 1/64 Nu 16.12347 (−7.24e-3) and 16.18859 (−3.23e-3), P/P_0 0.9271295 (+4.88e-3), balance 4.0e-3, 1216 s, factor fill 29.0; the mass held to 6.2e-14. Against Part 2's Vierendeels column on 1/64 (reported): Nu(y = 0.5) 13.100 (−6.7e-3) and 15.745 (+1.5e-2), Numax 45.783 (−1.3e-2) and 34.214 (−1.7e-3), Numin 1.441 (−8.8e-3) and 1.131 (+3.8e-2); the largest u on x = L/2 167.006 alpha_0/L at y = 0.828 L, the largest v on y = L/2 720.716 at x = 0.031 L. The path, chosen after the solver's continuation alone stalled on 1/64 between g/4 and g/2 (a trial temperature leaving the law's range): 12 gravity steps up to g/4, then g × √2 per solve from the last (post hoc). The memory is mostly the assembly at the 36 quadrature points, not the factor (an estimate, not measured separately); a 1/128 run needs a machine with more memory or an assembly in blocks of triangles.
  - **Cause:** "projects 1/128 well above the 8 GB a single study process may use here"
  - **Next action:** "a 1/128 run needs a machine with more memory or an assembly in blocks of triangles"
  - **Impact:** Low-Mach buoyant flow in 2D: natural convection of a gas with variable density: not established: "1/128, the mesh the thresholds judge, was not run"

### [magnetostatics.md](../packages/galerkin/magnetostatics.md)

- **Item** ([Formulation](../packages/galerkin/magnetostatics.md#formulation)): - Registered, not met: no answer that was right moves by more than 1e-9. Of the 3,057 that were right to 1 %, 770 moved more.
  - **Cause:** "The 770 were themselves farther than 1e-9 from the reference"
  - **Next action:** not documented
  - **Impact:** 2D magnetostatics: not established: "no answer that was right moves by more than 1e-9"
- **Item** ([Formulation](../packages/galerkin/magnetostatics.md#formulation)): - Registered, not met: no answer ends farther from the reference than before. 9 of the 3,057 did, the largest from 8.2e-7 to 4.5e-6, all at ratios above 7e6.
  - **Cause:** "Most of the 9 are driven by currents whose last digit already moves the field that much."
  - **Next action:** not documented
  - **Impact:** 2D magnetostatics: not established: "no answer ends farther from the reference than before"
- **Item** ([Formulation](../packages/galerkin/magnetostatics.md#formulation)): - Registered, not met: no answer that was right is refused. None of the 3,200 is, but 1 of the 2,663 is, at a ratio of 1e11.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 2D magnetostatics: not established: "no answer that was right is refused"
- **Item** ([Force validation](../packages/galerkin/magnetostatics.md#force-validation)): Case: F3 magnet over a `mu = inf` plane (natural boundary, image); Measured (finest error; last two orders; Richardson): `4.2e-5`; 2.00/2.00; `4.6e-8`; shells `2.0e-7` (difference at the meshes' noise: order clause not met, reported)
  - **Cause:** "difference at the meshes' noise"
  - **Next action:** not documented
  - **Impact:** 2D magnetostatics: not established: "shells `2.0e-7` (difference at the meshes' noise: order clause not met, reported)"

### [magnetostatics_3d.md](../packages/galerkin/magnetostatics_3d.md)

- **Item** ([Validation](../packages/galerkin/magnetostatics_3d.md#validation)): Case: T1 toroid, rectangular section, `J = curl(Pi T)`, Kuhn box n = 14, 28, 42; Reference: `mu0/(2 pi) F (h + 2t/3)`, exact; no box error; Finest error: -1.116e-2; Observed orders: 1.77, 1.88; Extrapolated: +1.6e-3 (p = 1.71); Criterion: final ≤ 1e-2, order ≥ 1.0, extrapolated ≤ 3e-3; Verdict: final **not met** (1.116e-2); order and extrapolation met
  - **Cause:** "The T1 error is an ordinary discretization error whose constant is larger than the registration assumed"
  - **Next action:** not documented
  - **Impact:** 3D magnetostatics and the inductance matrix: not established: "T1 toroid, rectangular section, `J = curl(Pi T)`, Kuhn box n = 14, 28, 42; Reference: `mu0/(2 pi) F (h + 2t/3)`, exact; no box error; Finest error: -1.116e-2"
- **Item** ([Nonlinear B–H](../packages/galerkin/magnetostatics_3d.md#nonlinear-bh)): Case: M1, I3 = 1580259.8 A (2.5 T); Reference: as above; Meshes: as above; Finest error: Λ -6.44e-3; Observed orders: 1.14, **0.88**, 3.66; Extrapolated: **no fit** (no root of the three-point model); Criterion: as above; Verdict: final met; **order and extrapolation not met**
  - **Cause:** "At I3 the saturated core passes 15.7 % of I Λ to the air, which makes the anomaly visible in Λ"
  - **Next action:** not documented
  - **Impact:** 3D magnetostatics and the inductance matrix: not established: "Observed orders: 1.14, **0.88**, 3.66; Extrapolated: **no fit** (no root of the three-point model)"
- **Item** ([Nonlinear B–H](../packages/galerkin/magnetostatics_3d.md#nonlinear-bh)): Case: M2(a) coax with Froehlich sleeve, I = 20114.2 A; Reference: exact Λ′; Meshes: clmax 0.1 → 0.025; Finest error: 3D -4.6e-4; 2D -2.4e-3; Observed orders: 3D 2.55, 0.83, 2.18; Extrapolated: no fit; Criterion: 3D final ≤ 5e-3; 3D − 2D ≤ the larger error on every mesh; Verdict: 3D final met; **3D − 2D not met at clmax 0.05** (1.73e-3 > 1.30e-3), met on the other three
  - **Cause:** "the anomaly sits in the iron sleeve, whose error changes sign at clmax 0.05"
  - **Next action:** not documented
  - **Impact:** 3D magnetostatics and the inductance matrix: not established: "**3D − 2D not met at clmax 0.05** (1.73e-3 > 1.30e-3)"
- **Item** ([Nonlinear B–H](../packages/galerkin/magnetostatics_3d.md#nonlinear-bh)): Consistency (M3, every mesh): `dLambda/dI` by the tangent against a Richardson central difference (steps 1e-3 I and 5e-4 I) ≤ 7.8e-9 and `dW'/dI = Lambda` ≤ 9.0e-9 (bound 1e-6); the pointwise identity `w + w* = H B` ≤ 1.1e-15; the two-conductor incremental matrix symmetric to 1e-17 and its L21 against a difference ≤ 2.5e-12. `I Lambda = W + W'` (bound 1e-10): met except M1 I1 at s = 0.8, **1.5e-10**, where `a^T r / a^T b` is the same 1.5e-10 — the stop's residual, not the material. Newton (M4): at most 8 iterations, no damped step in any registered solve; the registered order estimate `log r_(k+1) / log r_k` on the last pair with `r_(k+1) ≥ 1e3 eps_floor` (eps_floor = 2.03e-16, measured before results) is **1.25–1.85, below the registered 1.8** except one mesh; the residual sequence is quadratic with a large constant (`r_(k+1) / r_k^2` about 2e5), which that estimate reads as a lower order. Post-hoc diagnostic only: the three-point order `log(r_(k+1)/r_k) / log(r_k/r_(k-1))` on the same pair is 1.81–2.07 (1.62–1.73 at I3). A linear curve converges in one iteration with linkage equal to stage 1 to ≤ 9.3e-13 (met); its **B differs by up to 3.6e-11, above the registered 1e-12**: the post-hoc check B difference ≤ the B of the unapplied last step (3.5e-11 to 2.8e-10) holds, both being rounding of the two solves at a 1000:1 permeability contrast. The registered judgements that were not met are asserted unchanged in `tests/galerkin/test_magnetostatics3d_nonlinear_registered.py`, kept out of batches.
  - **Cause:** "the residual sequence is quadratic with a large constant (`r_(k+1) / r_k^2` about 2e5), which that estimate reads as a lower order"
  - **Next action:** not documented
  - **Impact:** 3D magnetostatics and the inductance matrix: not established: "the registered order estimate `log r_(k+1) / log r_k` on the last pair with `r_(k+1) ≥ 1e3 eps_floor` (eps_floor = 2.03e-16, measured before results) is **1.25–1.85, below the registered 1.8**"
- **Item** ([Permanent magnets and force](../packages/galerkin/magnetostatics_3d.md#permanent-magnets-and-force)): Case: P2 two spheres 0.35 m apart, force on sphere 2 (shell 0.03 / 0.06 m); Reference: dipole–dipole `grad(m2 . B1)`, -639.73 N; Finest error: -9.24e-3 / -5.96e-3; Last orders: **30.0, -25.8 / 4.41, -2.16**; Extrapolated: **-1.35e-2 / no fit**; Criterion: ≤ 2e-2, ≥ 1.0, ≤ 5e-3; Verdict: final met; **orders and extrapolation not met** (values -598, -659, -640, -634 N: not monotone)
  - **Cause:** "The cause is mesh-realization noise in the discrete energy"
  - **Next action:** not documented
  - **Impact:** 3D magnetostatics and the inductance matrix: not established: "Last orders: **30.0, -25.8 / 4.41, -2.16**; Extrapolated: **-1.35e-2 / no fit**"
- **Item** ([Permanent magnets and force](../packages/galerkin/magnetostatics_3d.md#permanent-magnets-and-force)): Case: P3 sphere 0.2 m over a `mu = inf` plane (natural face), F_z; Reference: image dipole, -375.00 N; Finest error: -1.27e-3 / -3.73e-3; Last orders: 2.75, 11.6 / 4.16, 2.44; Extrapolated: **no fit / no fit**; Criterion: as P2; Verdict: final and orders met; **extrapolation not met**
  - **Cause:** "The cause of the P3 extrapolation failure is not identified"
  - **Next action:** not documented
  - **Impact:** 3D magnetostatics and the inductance matrix: not established: "Extrapolated: **no fit / no fit**"
- **Item** ([Permanent magnets and force](../packages/galerkin/magnetostatics_3d.md#permanent-magnets-and-force)): Shell difference (finest mesh, criterion ≤ 2e-2): P2 3.3e-3, P3 2.5e-3, P4 8.6e-5 (met; on the coarsest meshes 2.9e-2, 1.1e-2, 1.7e-5). Components that vanish by symmetry, finest: P2 8.9e-3, P3 4.8e-3 of |F|, P4 force 1.1e-4 of |tau|/a (≤ 1e-2, met). Load against the independent surface-current path `int (M x n) . W dS` (three-point face rule): ≤ 4.3e-15 on every mesh; compatibility ≤ 3.8e-16. Virtual work (s = 1, steps 1e-4 a and 5e-5 a, Richardson, ≤ 1e-6): P2 force 2.5e-9 and moment 5.6e-8 (met), P4 moment 3.8e-10 (met), **P4 force 1.6e-6 (not met)** — a force that is zero by symmetry (|F| = 9.1 N against |tau|/a = 2e4 N), so the relative measure divides by a discretisation residue. Post hoc (after the first results): the first difference harness rotated the mesh but not the body's B_r, which is not the motion the moment is the derivative of (it gave 0.136 and 0.9994 relative); the harness now turns B_r with the body. P5 (reported only): with `n x A = 0` walls the mean-field shift is -2.3e-2, -6.8e-3, -2.9e-3 at box half-widths 0.3, 0.45, 0.6 m, exponent 3.00 in a/L (the dipole's). The registered judgements not met are asserted in `tests/galerkin/test_magnet_force3d_registered.py`, kept out of batches.
  - **Cause:** "a force that is zero by symmetry (|F| = 9.1 N against |tau|/a = 2e4 N), so the relative measure divides by a discretisation residue"
  - **Next action:** not documented
  - **Impact:** 3D magnetostatics and the inductance matrix: not established: "**P4 force 1.6e-6 (not met)**"
- **Item** ([Iterative solve (hx-pcg)](../packages/galerkin/magnetostatics_3d.md#iterative-solve-hx-pcg)): Case: H2 S1 solenoid with sigma = 0, no flux walls, s = 1, 0.8, 0.63, 0.5; Free edges: 22,549 – 80,740; dB: —; dL linkage / energy: —; Iterations (corrections, AMG levels, Laplacian): first iteration stops after 18, 7, 30, 32; hx-pcg time, memory: —; direct time, memory: 0.3 – 1.1 s; Verdict: **(c) not met**: direct fallback on every mesh (B and L are then the direct solve's)
  - **Cause:** "on the H2 meshes the recursive residual drifts into the kernel (its kernel measure grew from 1e-15 to 1e-1 near the target), so the iteration loses consistency"
  - **Next action:** "Two registered fixes followed, each pre-registered with its own gates before code and results."
  - **Impact:** 3D magnetostatics and the inductance matrix: not established: "Verdict: **(c) not met**: direct fallback on every mesh"
- **Item** ([Iterative solve (hx-pcg)](../packages/galerkin/magnetostatics_3d.md#iterative-solve-hx-pcg)): - **Projected iteration.** The diagnosis above was revised: on the H2 meshes the recursive residual drifts into the kernel (its kernel measure grew from 1e-15 to 1e-1 near the target), so the iteration loses consistency. Projecting the residual and the preconditioner output each iteration kept every earlier mesh on the hx-pcg path, but the held-out T1 toroid without flux walls, n = 24, fell back: the first iteration converged in 31 iterations, and the residual projection before the correction stopped at rounding level (8.1e-16 to 9.1e-16) above the load's own measure (3.6e-16). Criterion not met.
  - **Cause:** "the residual projection before the correction stopped at rounding level (8.1e-16 to 9.1e-16) above the load's own measure (3.6e-16)"
  - **Next action:** "The acceptance target of that projection became the larger of the load's measure and `64 * 2**-52`."
  - **Impact:** 3D magnetostatics and the inductance matrix: not established: "the held-out T1 toroid without flux walls, n = 24, fell back"
- **Item** ([Large permeabilities](../packages/galerkin/magnetostatics_3d.md#large-permeabilities)): Gate: every accepted answer within 1e-10 of the reference in B; Result: **registered, not met** at `mu_r` = 1e6: 1.01e-10 and 1.81e-10 in two of 7; at most 1.8e-11 up to 1e5
  - **Cause:** "The error grows as about 2e-16 times the ratio, the rounding of the load and of the flux density, so a smaller correction does not lower it."
  - **Next action:** not documented
  - **Impact:** 3D magnetostatics and the inductance matrix: not established: "every accepted answer within 1e-10 of the reference in B"
- **Item** ([Derivatives (JAX, PyTorch)](../packages/galerkin/magnetostatics_3d.md#derivatives-jax-pytorch)): Check: Layered boxes against their closed forms; Criterion: 1e-10, if κε·100 ≤ 1e-10; Measured: κ = 6.7e4 and 1.1e5: not decidable (errors ≤ 1.7e-15); Verdict: not decidable
  - **Cause:** "The registered case, contrast 50 on 6³, therefore sits 15 to 25 times above the limit"
  - **Next action:** not documented
  - **Impact:** 3D magnetostatics and the inductance matrix: not established: "Layered boxes against their closed forms; Criterion: 1e-10, if κε·100 ≤ 1e-10; Measured: κ = 6.7e4 and 1.1e5"
- **Item** ([Factorization order](../packages/galerkin/magnetostatics_3d.md#factorization-order)): The results of the larger meshes changed by rounding: by at most 3.5e-11 of the largest value in the tests, and their derivatives there by at most 2.4e-12 of the largest input-scaled one, except for a permeability ratio of 1e6 on the T1 toroid. There the potential differs by up to 8.6e-7 and the flux density by up to 4.4e-7: the criterion registered for the change, 1e-10, is **registered, not met** there. That block is ill-conditioned, so neither factor reaches 1e-10. Against an iteratively refined solution (residuals in extended precision):
  - **Cause:** "That block is ill-conditioned, so neither factor reaches 1e-10"
  - **Next action:** not documented
  - **Impact:** 3D magnetostatics and the inductance matrix: not established: "the potential differs by up to 8.6e-7 and the flux density by up to 4.4e-7"

### [maxwell3d.md](../packages/galerkin/maxwell3d.md)

- **Item** ([Second order](../packages/galerkin/maxwell3d.md#second-order)): Criterion: (a), (b) E L2 and curl relative errors; Threshold (last order, m = 4 → 8): 2 ± 0.3; Result (orders 2 → 4, 4 → 8): **not met as run**: 1.00–1.01 for each (see below)
  - **Cause:** "As first run, the error helper evaluated the order-2 basis at points in sorted-vertex order but placed the physical points in the original vertex order."
  - **Next action:** not documented
  - **Impact:** Driven 3D time-harmonic electric field: not established: "(a), (b) E L2 and curl relative errors; Threshold (last order, m = 4 → 8): 2 ± 0.3"
- **Item** ([Ports of different size](../packages/galerkin/maxwell3d.md#ports-of-different-size)): - The lost power at a step should stay at or below 1e-3. **Registered, not met:** 1.04e-3 in the first case. The port takes in the decaying modes of the step: on 2.5 mm elements 9.0e-4 is left with ports 20 mm away and 7e-5 with ports 30 mm away.
  - **Cause:** "The port takes in the decaying modes of the step"
  - **Next action:** not documented
  - **Impact:** Driven 3D time-harmonic electric field: not established: "The lost power at a step should stay at or below 1e-3."
- **Item** ([Frequency sweeps by model reduction](../packages/galerkin/maxwell3d.md#frequency-sweeps-by-model-reduction)): Criterion: lossless coax C1: \|1 − Σ\|S\|²\|; Threshold: 1e-8; Result: **registered, not met**: 1.2e-5, the same value as the direct solve and the independent scikit-fem sweep
  - **Cause:** "the discrete model does not conserve the projected power exactly, so the registered criterion assumed an identity that does not hold"
  - **Next action:** not documented
  - **Impact:** Driven 3D time-harmonic electric field: not established: "lossless coax C1: \|1 − Σ\|S\|²\|; Threshold: 1e-8"
- **Item** ([Frequency sweeps by model reduction](../packages/galerkin/maxwell3d.md#frequency-sweeps-by-model-reduction)): Criterion: resonances of C1 (9.48, 18.96 GHz); Threshold: 5e-3 relative; Result: **registered, not met**: 8.0e-3 and 1.4e-2; the direct solve has its minimum at the same frequency (discretization, not reduction)
  - **Cause:** "the direct solve has its minimum at the same frequency (discretization, not reduction)"
  - **Next action:** not documented
  - **Impact:** Driven 3D time-harmonic electric field: not established: "resonances of C1 (9.48, 18.96 GHz); Threshold: 5e-3 relative"
- **Item** ([Frequency sweeps by model reduction](../packages/galerkin/maxwell3d.md#frequency-sweeps-by-model-reduction)): Criterion: error decrease from the first to the last model; Threshold: 4 decades; Result: met for W2 (11.3); **registered, not met** for C1 (2.3: the three-sample model is already at 4e-9)
  - **Cause:** "the three-sample model is already at 4e-9"
  - **Next action:** not documented
  - **Impact:** Driven 3D time-harmonic electric field: not established: "error decrease from the first to the last model; Threshold: 4 decades"
- **Item** ([Iterative solver (GMRES)](../packages/galerkin/maxwell3d.md#iterative-solver-gmres)): Check: M2 mesh dependence, empty guide at 1.5 f_c, m = 6, 12, 24; Gate: it(24)/it(12) ≤ 1.5; Measured: 157, 268.5, 929.5 iterations (mean of the two drives): 1.71, then **3.46: registered, not met** (predicted 1.6–2.0)
  - **Cause:** "on gradients the system acts with the opposite sign, so the preconditioned spectrum had a cluster at −1"
  - **Next action:** "Subtracting it moves that cluster to +1 and cuts the iterations at every level (table)"
  - **Impact:** Driven 3D time-harmonic electric field: not established: "Gate: it(24)/it(12) ≤ 1.5; Measured: 157, 268.5, 929.5 iterations (mean of the two drives): 1.71, then **3.46: registered, not met**"
- **Item** ([Iterative solver (GMRES)](../packages/galerkin/maxwell3d.md#iterative-solver-gmres)): Check: M2 with the gradient correction subtracted (2026-12-20); Gate: it(24)/it(12) ≤ 1.5; Measured: 123.5, 153, 271 iterations (mean of the two drives): 1.24, then **1.77: registered, not met** (predicted 1.6–1.8); fewer than before at every level
  - **Cause:** "The remaining growth follows the auxiliary-space approximation of (K + k0² M)⁻¹ itself"
  - **Next action:** not documented
  - **Impact:** Driven 3D time-harmonic electric field: not established: "Gate: it(24)/it(12) ≤ 1.5; Measured: 123.5, 153, 271 iterations (mean of the two drives): 1.24, then **1.77: registered, not met**"

### [mesh3d_format.md](../packages/galerkin/mesh3d_format.md)

- **Item** ([Round surfaces in a mesh file](../packages/galerkin/mesh3d_format.md#round-surfaces-in-a-mesh-file)): Check: the estimate from the angles, true loss 0.5 to 13 % (15 meshes); Bound: within 25 %; Result: 14 of 15 within 19 %; **registered, not met** on the coarsest cone: 5.8 % for 11.2 %
  - **Cause:** "Where neighbouring faces of a coarse mesh turn by more than 39° the estimate takes the bend for an edge"
  - **Next action:** not documented
  - **Impact:** Tetrahedral mesh format shared by the 3D solvers: not established: "the estimate from the angles, true loss 0.5 to 13 % (15 meshes)"

### [mhd.md](../packages/galerkin/mhd.md)

- **Item** ([API and units](../packages/galerkin/mhd.md#api-and-units)): In 633 random boxes in fields that vary, each solved in two units, the two answers of the 581 that both returned are within 0.5 % of each other. In an independent sample 460 of 462 were; the other two differed by 0.87 and 1.7 %. Of the 52 refused in at least one unit, 43 had differed by more than 1 %. None should have agreed within 1e-4, but one did (0.9e-4): registered, not met. A flow close to the limit can be refused in one unit and solved in another (14 of the 52).
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Liquid-metal flow in a magnetic field (2D and 3D): not established: "None should have agreed within 1e-4"
- **Item** ([API and units](../packages/galerkin/mhd.md#api-and-units)): Inertia is not counted. **With `mass_density` above 0, a flow that only a weak current holds can have several steady states**, and the one returned can depend on rounding. Of 626 accepted flows, each solved three times in different units, 9 such flows gave different answers or none, where all three should agree within 1e-3: registered, not met. With `mass_density=0` each of them has one answer. Compare such a result with that one (far apart, inertia decides the velocity and the answer may be the wrong state; inertia also moves a flow that has one state), or start from another `initial_velocity`. In 3 of 541 refused flows the inertia of the fluid that leaves would have set the answer.
  - **Cause:** "a flow that only a weak current holds can have several steady states"
  - **Next action:** "or start from another `initial_velocity`"
  - **Impact:** Liquid-metal flow in a magnetic field (2D and 3D): not established: "9 such flows gave different answers or none"
- **Item** ([API and units](../packages/galerkin/mhd.md#api-and-units)): **About one flow in six with several steady states passes without the warning.** In 1,200 random flows, each answer of this kind was solved from 15 further starts, and 125 of 219 had another steady state. The warning missed 20 of the 125 (16 %) and spoke up for 9 of the 94 others (9.6 %); at most 5 % was allowed for each: registered, not met. The former rule, with starts at −1, 0.5 and 2 times the velocity, missed 18 and spoke up for 12, in 1.4 times the added time; that the new one misses no more was registered too, not met. An independent review of the former rule, on other flows, found 22 of 125 missed and 9 of 89 false. In a sample whose other states were sought from fewer starts it had missed 3 of 42 and named all 18 flows whose answer changes with the units alone. No warning is therefore no proof of a single state.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Liquid-metal flow in a magnetic field (2D and 3D): not established: "The warning missed 20 of the 125 (16 %) and spoke up for 9 of the 94 others (9.6 %)"
- **Item** ([Validation](../packages/galerkin/mhd.md#validation)): Gate: F2; Case: Hartmann flow, Ha 10 and 100, spanwise field found or zero: largest error of the velocity over its maximum; Measured: **1.2e-3 to 1.6e-3, NOT MET** on the registered mesh; 1.8e-4 to 3.2e-4 refined once; Limit: 1e-3
  - **Cause:** "the registered mesh has cells of half a Hartmann layer at the wall"
  - **Next action:** "Refine the mesh once where local velocities matter."
  - **Impact:** Liquid-metal flow in a magnetic field (2D and 3D): not established: "**1.2e-3 to 1.6e-3, NOT MET**"
- **Item** ([Thin conducting walls](../packages/galerkin/mhd.md#thin-conducting-walls)): Gate: W5; Case: c = 1e-8 against no wall, 3D; Measured: **2.7e-4, NOT MET** (two opposite walls 1.0e-4); Limit: 1e-6
  - **Cause:** "a very poor wall is not the same discretisation as no wall"
  - **Next action:** "Leave out a wall that insulates, or give it 0."
  - **Impact:** Liquid-metal flow in a magnetic field (2D and 3D): not established: "**2.7e-4, NOT MET**"
- **Item** ([A duct that leaves a magnet (3D)](../packages/galerkin/mhd.md#a-duct-that-leaves-a-magnet-3d)): Gate: T2; Case: The same at Ha 50 on the registered 10 cells; Measured: **9.1e-3, NOT MET**; 4.3e-3 with 12 cells; Limit: 5e-3
  - **Cause:** "by an error two to three Hartmann layers from the wall"
  - **Next action:** "Put two more cells between the wall and the middle where such velocities matter (four for the insulating duct)."
  - **Impact:** Liquid-metal flow in a magnetic field (2D and 3D): not established: "**9.1e-3, NOT MET**"
- **Item** ([A duct that leaves a magnet (3D)](../packages/galerkin/mhd.md#a-duct-that-leaves-a-magnet-3d)): Gate: T3; Case: Its velocity; Measured: **1.1e-2, NOT MET**; 5.1e-3 with 12 cells, 3.3e-3 with 14; Limit: 5e-3
  - **Cause:** "by an error two to three Hartmann layers from the wall"
  - **Next action:** "Put two more cells between the wall and the middle where such velocities matter (four for the insulating duct)."
  - **Impact:** Liquid-metal flow in a magnetic field (2D and 3D): not established: "**1.1e-2, NOT MET**"
- **Item** ([Hartmann number 100 (3D)](../packages/galerkin/mhd.md#hartmann-number-100-3d)): Gate: G4; Case: The same, c = 0.1; Measured: **3.8e-2, NOT MET**; 1.8e-2 with 36 cells along; Limit: 2e-2
  - **Cause:** "The cells along the duct are too long there"
  - **Next action:** "Use at least 36 cells along where the velocity in the fringe matters"
  - **Impact:** Liquid-metal flow in a magnetic field (2D and 3D): not established: "**3.8e-2, NOT MET**"

### [mindlin_plate.md](../packages/galerkin/mindlin_plate.md)

- **Item** ([Validation](../packages/galerkin/mindlin_plate.md#validation)): Case: Pure-bending patch (quadratic w, β = ∇w, all edges prescribed), a disturbed 4 × 4 mesh and a meshine mesh, t = 0.1 and 1e-3; Reference: exact; Result: w, β within 2.3e-11, M within 1.8e-10 (bounds 1e-10, 1e-9); Q within 4.5e-13 of max M at t = 0.1. **Registered, not met: Q 5.6e-9 and 2.0e-9 of max M at t = 1e-3 (bound 1e-9).** The first run, before iterative refinement was added, also had M at 1.07e-9. Later, with OpenBLAS's Haswell kernels the working-precision refinement left β 1.10e-10 and M 1.4e-9 on the disturbed mesh at t = 1e-3 (2.3e-11 and 1.8e-10 with SkylakeX); the compensated residual gives β 1.0e-11, M 8.8e-11 and Q 2.9e-9 on every kernel (meshine mesh 1.4e-11, 1.3e-10, 3.0e-9)
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Reissner–Mindlin plates: not established: "**Registered, not met: Q 5.6e-9 and 2.0e-9 of max M at t = 1e-3 (bound 1e-9).**"
- **Item** ([Validation](../packages/galerkin/mindlin_plate.md#validation)): Case: Hard simply supported square, uniform p, t/a = 1e-1, 1e-2, 1e-3, 1e-4, n = 8 … 64; Reference: exact Mindlin field w_K + M_K/(kGt) (Lévy series); Result: orders e_w 2.00, e_β 0.99, e_M 1.00 at every t; e_Q order 1.00 at t ≥ 1e-2 (0.89 at t ≤ 1e-3, reported); at n = 64 e_w = 3.2e-4 to 3.3e-4 and e_β = 4.8e-2 for every t (ratios 1.01 and 1.0002: no locking); Kirchhoff limit t = 1e-3, centre 3.4e-4 from Navier. Reaction balance ≤ 4.6e-11 for t ≥ 1e-3; **registered, not met: 6.8e-9 at t = 1e-4 (bound 1e-10)**
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Reissner–Mindlin plates: not established: "Reaction balance"

### [mode_overlap.md](../packages/galerkin/mode_overlap.md)

- **Item** ([Validation](../packages/galerkin/mode_overlap.md#validation)): Gate: B1 TE: the `grad E_z` term is zero, so the routes agree ≤ 1e-12; Measured (scale 1, 2, 4): share of the `G` term in the power 3.61e-9, 1.55e-10, 8.83e-12; Order: 4.54, 4.13; Result: **not met** (8.8e-12 > 1e-12 at the finest mesh)
  - **Cause:** "the discrete TE mode has a small nonzero `ez`, because the Whitney interpolant of an x-invariant `E_x` is not exactly x-invariant and the second block row then gives `ez = -(K - k0^2 M)^{-1} G^T et != 0`."
  - **Next action:** "The test asserts, post hoc and labelled as such, only that the term converges (order ≥ 1.8)."
  - **Impact:** Mode power, overlap and coupling: not established: "B1 TE: the `grad E_z` term is zero, so the routes agree ≤ 1e-12"

### [moving_frame.md](../packages/galerkin/moving_frame.md)

- **Item** ([Validation](../packages/galerkin/moving_frame.md#validation)): - The bare face was registered at R = 10⁻⁹: not met, with 6.5e-6. That is rounding, the same as for a layer that thin on a rigid frame.
  - **Cause:** "That is rounding, the same as for a layer that thin on a rigid frame."
  - **Next action:** not documented
  - **Impact:** Porous absorbers whose frame moves: not established: "The bare face was registered at R = 10⁻⁹: not met, with 6.5e-6."

### [navier_stokes.md](../packages/galerkin/navier_stokes.md)

- **Item** ([Validation](../packages/galerkin/navier_stokes.md#validation)): **Registered criterion missed: Newton's quadratic convergence.** The registered measure `log r_{k+1} / log r_k >= 1.8` gave 1.57 and 1.77 on the last two judged steps. A post-result diagnosis, which does not replace the judgement, finds `r_{k+1} / r_k²` of 29.9, 20.8 and 12.8. That ratio stays bounded, as quadratic convergence requires. The log-ratio measure assumes that constant is near 1, and the residuals here are only `1e-3` to `1e-5`. The criterion is left as registered and recorded as missed. A second attempt, registered before it ran on a new case (a manufactured flow at Re 100 on a `24 × 24` mesh, Newton from the Stokes solution), judged `K_k = r_{k+1} / r_k²` over the steps with `1e-10 < r_k < 1e-2`: `max K / min K <= 10` and `K_max <= 10`. It measured `K` = 4.5, 24.1 and 14.5 (residuals `7.9e-3, 2.8e-4, 1.9e-6, 5.1e-11`): the spread 5.33 met, `K_max` 24.1 did not, so it is **not met** as well. Replacing the Jacobian by the Picard matrix made the spread `1.3e8`, so the measure does detect linear convergence. Neither attempt is asserted by the tests; the measured values are reported, and the criteria are not relaxed.
  - **Cause:** "The log-ratio measure assumes that constant is near 1, and the residuals here are only `1e-3` to `1e-5`."
  - **Next action:** "A second attempt, registered before it ran on a new case (a manufactured flow at Re 100 on a `24 × 24` mesh, Newton from the Stokes solution), judged `K_k = r_{k+1} / r_k²` over the steps with `1e-10 < r_k < 1e-2`: `max K / min K <= 10` and `K_max <= 10`."
  - **Impact:** 2D steady Navier–Stokes flow (Taylor–Hood): not established: "The registered measure `log r_{k+1} / log r_k >= 1.8` gave 1.57 and 1.77"
- **Item** ([Residual scales (2026-12-22)](../packages/galerkin/navier_stokes.md#residual-scales-2026-12-22)): Check: S3: continuity removed from the stop; Result: **registered, not met**: no S1 or S2 test fails; each linear solve leaves continuity at rounding level, so that part does not decide the stop in these cases. A unit test of the helper added after this (post hoc, `test_flow_residual_helper.py`) catches it
  - **Cause:** "each linear solve leaves continuity at rounding level, so that part does not decide the stop in these cases"
  - **Next action:** not documented
  - **Impact:** 2D steady Navier–Stokes flow (Taylor–Hood): not established: "continuity removed from the stop"
- **Item** ([Residual scales (2026-12-22)](../packages/galerkin/navier_stokes.md#residual-scales-2026-12-22)): Check: GMRES row weight, the transient 3D Couette started from its own steady solution; Result: **registered, not met**: refused before and after, at every mu including 1 (GMRES reaches 1,000 iterations at a relative residual of 0.2, target 1e-12): the step's right-hand side is at rounding level, and the forcing floor 1e-12 is relative to it
  - **Cause:** "the step's right-hand side is at rounding level, and the forcing floor 1e-12 is relative to it"
  - **Next action:** not documented
  - **Impact:** 2D steady Navier–Stokes flow (Taylor–Hood): not established: "the transient 3D Couette started from its own steady solution"
- **Item** ([Convergence of the velocity](../packages/galerkin/navier_stokes.md#convergence-of-the-velocity)): Check (registered 2026-12-23 before the measurements): The same; Criterion: none refused; at most three steps more; Measured: none; two: met. Registered, not met beyond these cases: a review's flows took up to 7 more, 17 non-Newtonian, and the first rule, which took one slow step for rounding, refused 22 of its 1,800 and let 2 of 240 go unconverged
  - **Cause:** "Before it converges quadratically, Newton may shrink the estimate slowly or even raise it for some steps"
  - **Next action:** "The estimate must also be no larger than what roundings of the usual size do to the velocity"
  - **Impact:** 2D steady Navier–Stokes flow (Taylor–Hood): not established: "none refused; at most three steps more"
- **Item** ([Convergence of the velocity](../packages/galerkin/navier_stokes.md#convergence-of-the-velocity)): Check (registered 2026-12-23 before the measurements): The five domains where the first rule had failed, 60 Reynolds numbers each; Criterion: the same; Measured: all accurate; **one flow registered, not met**: after 25 steps it is reported as not converged, with more it would converge. The first rule: 6 inaccurate, 48 falsely refused
  - **Cause:** "Before it converges quadratically, Newton may shrink the estimate slowly or even raise it for some steps"
  - **Next action:** not documented
  - **Impact:** 2D steady Navier–Stokes flow (Taylor–Hood): not established: "after 25 steps it is reported as not converged"
- **Item** ([Convergence of the velocity](../packages/galerkin/navier_stokes.md#convergence-of-the-velocity)): Check (registered 2026-12-23 before the measurements): CPU time added where no step is added: a 64×64 flow at Re 100, a 32×32 Carreau flow; Criterion: at most 3 %; Measured: registered, not decidable: alternating whole solves, the registered way, differ by 15 % from run to run. Timed inside the solve instead, a way chosen after that was seen: under 0.1 %
  - **Cause:** "alternating whole solves, the registered way, differ by 15 % from run to run"
  - **Next action:** "Timed inside the solve instead, a way chosen after that was seen: under 0.1 %"
  - **Impact:** 2D steady Navier–Stokes flow (Taylor–Hood): not established: "CPU time added where no step is added"

### [navier_stokes3d.md](../packages/galerkin/navier_stokes3d.md)

- **Item** ([Validation](../packages/galerkin/navier_stokes3d.md#validation)): Check: G2 mesh independence; Case: mean GMRES iterations per linear solve (Stokes start excluded), M rho = 20 and B rho = 10, n = 4, 8; Gate: `it(8)/it(4) <= 1.5`; Measured: **registered, not met**: 84.8/46.0 = 1.84 (M), 67.0/40.3 = 1.66 (B)
  - **Cause:** "the single smoothed-aggregation V-cycle on the P2 velocity block causes most of the growth"
  - **Next action:** not documented
  - **Impact:** 3D steady Navier–Stokes flow (Taylor–Hood tetrahedra): not established: "G2 mesh independence; Case: mean GMRES iterations per linear solve (Stokes start excluded), M rho = 20 and B rho = 10, n = 4, 8; Gate: `it(8)/it(4) <= 1.5`"
- **Item** ([Validation](../packages/galerkin/navier_stokes3d.md#validation)): Check: G4 discrimination; Case: the same ladder with `"pressure_mass"`; Gate: at Re 100, `it_lsc <= 0.5 it_pressure_mass`; Measured: **registered, not met**: 69.8 against 65.3
  - **Cause:** "In this Reynolds range the pressure-mass approximation did not degrade (69 iterations at Re 1, 65 at Re 100), so LSC showed no advantage."
  - **Next action:** not documented
  - **Impact:** 3D steady Navier–Stokes flow (Taylor–Hood tetrahedra): not established: "G4 discrimination; Case: the same ladder with `"pressure_mass"`; Gate: at Re 100, `it_lsc <= 0.5 it_pressure_mass`"
- **Item** ([Velocity-block variants tried after the single V-cycle](../packages/galerkin/navier_stokes3d.md#velocity-block-variants-tried-after-the-single-v-cycle)): Check: K2' it(8)/it(4); Gate: `<= 1.3`, manufactured and Beltrami; Inner GMRES: **not met**: 84/29 = 2.90, 55/29 = 1.90; P2 → P1 two-level: **not met**: 30/23 = 1.304, 35/32 = 1.09
  - **Cause:** "The velocity approximation degrades with h, and so does LSC itself"
  - **Next action:** "Tried after the inner variant missed the gate, with the same criteria."
  - **Impact:** 3D steady Navier–Stokes flow (Taylor–Hood tetrahedra): not established: "K2' it(8)/it(4); Gate: `<= 1.3`, manufactured and Beltrami"
- **Item** ([Velocity-block variants tried after the single V-cycle](../packages/galerkin/navier_stokes3d.md#velocity-block-variants-tried-after-the-single-v-cycle)): Check: K2' it(16)/it(8) (switch row); Gate: `<= 1.2`; Inner GMRES: not run; P2 → P1 two-level: **not met**: 49/30 = 1.63, 65/35 = 1.86
  - **Cause:** "The velocity approximation degrades with h, and so does LSC itself"
  - **Next action:** not documented
  - **Impact:** 3D steady Navier–Stokes flow (Taylor–Hood tetrahedra): not established: "K2' it(16)/it(8) (switch row); Gate: `<= 1.2`"
- **Item** ([Velocity-block variants tried after the single V-cycle](../packages/galerkin/navier_stokes3d.md#velocity-block-variants-tried-after-the-single-v-cycle)): Check: K4' lid cavity Re 400, LSC against pressure mass; Gate: `it_lsc <= 0.5 it_pm`; Inner GMRES: n = 8: **not met**, 48 against 77 (0.62); P2 → P1 two-level: n = 8: met, 46 against 146 (0.32); n = 16: **not met**, 76 against 144 (0.528)
  - **Cause:** "the n = 16 miss of the two-level variant follows from LSC's own growth with the mesh"
  - **Next action:** not documented
  - **Impact:** 3D steady Navier–Stokes flow (Taylor–Hood tetrahedra): not established: "K4' lid cavity Re 400, LSC against pressure mass; Gate: `it_lsc <= 0.5 it_pm`"
- **Item** ([Velocity block `"two_level"`](../packages/galerkin/navier_stokes3d.md#velocity-block-two_level)): Check: VB2 growth, n = 4 / 8 / 16 (duct 3 / 6 / 12); Gate: finest over coarsest `<= 2.0`, each halving `<= 1.5`; Measured: M 26.0 / 35.25 / 68.75: 1.36, 1.95, 2.64, **not met**; B 44.1 / 38.5 / 68.0: 0.87, 1.77, 1.54, **not met** (second halving); duct 32.0 / 46.4 / 61.4: 1.45, 1.32, 1.92, met; cavity 25.3 / 34.0 / 57.1: 1.34, 1.68, 2.26, **not met**
  - **Cause:** "Part of that growth is LSC's own"
  - **Next action:** not documented
  - **Impact:** 3D steady Navier–Stokes flow (Taylor–Hood tetrahedra): not established: "VB2 growth, n = 4 / 8 / 16 (duct 3 / 6 / 12); Gate: finest over coarsest `<= 2.0`, each halving `<= 1.5`"
- **Item** ([Velocity block `"two_level"`](../packages/galerkin/navier_stokes3d.md#velocity-block-two_level)): Check: VB4 setup and memory, M at n = 16 and 24; Gate: setup `<= 1 s` at n = 16; peak memory `<= 1.05` and wall time `<= 0.8` times the single V-cycle's; Measured: setup: 0.3 s per build, 1.48 s summed over the 5 builds of the solve, **not met** if summed; peak memory 2.18 against 2.18 GiB (1.00) at n = 16 and 6.84 against 7.19 GiB (0.95) at n = 24, met; wall time 186 s against 299 s (0.62) at n = 16, met, and 787 s against 909 s (0.87) at n = 24, **not met**
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D steady Navier–Stokes flow (Taylor–Hood tetrahedra): not established: "VB4 setup and memory, M at n = 16 and 24; Gate: setup `<= 1 s` at n = 16; peak memory `<= 1.05` and wall time `<= 0.8` times the single V-cycle's"
- **Item** ([Velocity block `"two_level"`](../packages/galerkin/navier_stokes3d.md#velocity-block-two_level)): Check: VB8 renumbering; Gate: M n = 8, nodes and tetrahedra permuted (fixed seed): solution within `1e-7`; mean iterations within 2; Measured: met: solution 4.5e-9 at most (pressure); mean iterations 35.25 against 35.5. First record, on earlier code: 31.5 against 36.8, **not met** (see below)
  - **Cause:** "The aggregation and the Gauss–Seidel sweeps follow the node numbering"
  - **Next action:** not documented
  - **Impact:** 3D steady Navier–Stokes flow (Taylor–Hood tetrahedra): not established: "VB8 renumbering; Gate: M n = 8, nodes and tetrahedra permuted (fixed seed): solution within `1e-7`; mean iterations within 2"
- **Item** ([Velocity block `"two_level"`](../packages/galerkin/navier_stokes3d.md#velocity-block-two_level)): - **What it does not give.** The counts still grow with the mesh, by 1.7 to 1.95 from n = 8 to 16 on three of the four cases. So the growth gate is not met and the option is not the default. Part of that growth is LSC's own: with `F` solved exactly it grows 1.5 times from n = 8 to 16 on M (see "Causes behind the missed K2', G2 and K4' gates").
  - **Cause:** "Part of that growth is LSC's own"
  - **Next action:** not documented
  - **Impact:** 3D steady Navier–Stokes flow (Taylor–Hood tetrahedra): not established: "- **What it does not give.** The counts still grow with the mesh, by 1.7 to 1.95 from n = 8 to 16 on three of the four cases. So the growth gate is not met and "
- **Item** ([Velocity block `"two_level"`](../packages/galerkin/navier_stokes3d.md#velocity-block-two_level)): - **VB8.** The aggregation and the Gauss–Seidel sweeps follow the node numbering, so a renumbered mesh gives the same solution with different counts. The first record, on code before the continuity-row weighting and the per-part residual scales, was 31.5 against 36.8: not met. The current code gives 35.25 against 35.5: met. Both changes alter the linear systems GMRES sees; why the gap between the two numberings closed is not identified.
  - **Cause:** "The aggregation and the Gauss–Seidel sweeps follow the node numbering"
  - **Next action:** not documented
  - **Impact:** 3D steady Navier–Stokes flow (Taylor–Hood tetrahedra): not established: "- **VB8.** The aggregation and the Gauss–Seidel sweeps follow the node numbering, so a renumbered mesh gives the same solution with different counts. The first "
- **Item** ([Rows CI does not run](../packages/galerkin/navier_stokes3d.md#rows-ci-does-not-run)): Row: G2 to n = 16, `"gmres"`; Gate: `it(16)/it(8) <= 1.3`; Measured: **registered, not met**: 124.8/84.8 = 1.47 (M), 124.3/67.0 = 1.86 (B)
  - **Cause:** "The G2 growth to n = 16 has the same two sources"
  - **Next action:** not documented
  - **Impact:** 3D steady Navier–Stokes flow (Taylor–Hood tetrahedra): not established: "G2 to n = 16, `"gmres"`; Gate: `it(16)/it(8) <= 1.3`"
- **Item** ([Limits](../packages/galerkin/navier_stokes3d.md#limits)): - `"direct"`: memory grows quickly with the mesh; above 300,000 unknowns the solver refuses. `"gmres"`: the iteration count grows with the mesh (the registered mesh-independence gate is not met), it is validated up to Re = 100, and it refuses above 1,000,000 unknowns. The growth comes from both the velocity V-cycle and LSC itself, each about 1.2 to 1.75 per halving of h (post hoc measurement, "Causes behind the missed K2', G2 and K4' gates").
  - **Cause:** "The growth comes from both the velocity V-cycle and LSC itself, each about 1.2 to 1.75 per halving of h"
  - **Next action:** not documented
  - **Impact:** 3D steady Navier–Stokes flow (Taylor–Hood tetrahedra): not established: "the registered mesh-independence gate is not met"

### [non_newtonian.md](../packages/galerkin/non_newtonian.md)

- **Item** ([Validation](../packages/galerkin/non_newtonian.md#validation)): Gate: G3; Check: plane Poiseuille against closed forms and 1D root solutions at ny = 32: ≤ 1e-4 (Carreau, Carreau–Yasuda, Cross, power law n = 1.5), ≤ 1e-3 (power law n = 0.5, Bingham, Herschel–Bulkley); wall shear ≤ 1e-3; plug half-width within H/32; Result: met except the power law n = 1.5 velocity: 1.78e-4 > 1e-4, **registered, not met** (its flow rate and wall shear meet theirs; the error sits at the centre line, and a mesh graded toward it lowers it to 2.9e-5)
  - **Cause:** "the error sits at the centre line, and a mesh graded toward it lowers it to 2.9e-5"
  - **Next action:** not documented
  - **Impact:** 2D non-Newtonian (generalized Newtonian) flow: not established: "the power law n = 1.5 velocity: 1.78e-4 > 1e-4"
- **Item** ([Validation](../packages/galerkin/non_newtonian.md#validation)): Gate: G5 (b); Check: quadratic convergence, last two ratios ≥ 1.8; Result: 1.743 and 1.935, **registered, not met** (full Newton steps; measured with a tighter tolerance, the ratios run 1.35, 1.74, 1.93 before rounding: the approach to the asymptotic rate)
  - **Cause:** "the approach to the asymptotic rate"
  - **Next action:** not documented
  - **Impact:** 2D non-Newtonian (generalized Newtonian) flow: not established: "quadratic convergence, last two ratios ≥ 1.8"
- **Item** ([Validation](../packages/galerkin/non_newtonian.md#validation)): Gate: G7; Check: lid-driven cavity Re 100 against Ghia et al. (1982), within 0.02 U; Result: n = 1 met (−0.2140 and −0.2091 against −0.2109 and −0.2058); n = 0.5 and 1.5 **registered, not met: no source** (no published table reachable)
  - **Cause:** "no published table reachable"
  - **Next action:** not documented
  - **Impact:** 2D non-Newtonian (generalized Newtonian) flow: not established: "n = 0.5 and 1.5 **registered, not met: no source**"
- **Item** ([Validation](../packages/galerkin/non_newtonian.md#validation)): Gate: G9; Check: Arrhenius: uniform T equals the rescaled law ≤ 1e-14; temperature across a channel ≤ 1e-4; Result: 3.49e-14 on Linux, **registered, not met** (rounding, estimated); 9.996e-5, met
  - **Cause:** "rounding, estimated"
  - **Next action:** not documented
  - **Impact:** 2D non-Newtonian (generalized Newtonian) flow: not established: "uniform T equals the rescaled law ≤ 1e-14"

### [panel_electrostatics.md](../packages/galerkin/panel_electrostatics.md)

- **Item** ([Grounded corner solve time](../packages/galerkin/panel_electrostatics.md#grounded-corner-solve-time)): The goal committed before these measurements, at most 0.5 times the previous time on each of the microstrip, the coupled microstrip and the 16 mm grounded coplanar line, was **not met** (the v1-box grounded coplanar line, SIPI's timing input, was measured afterwards); the bit-identity and memory (≤ 1.25×) criteria were met. Most of the remaining time is in the half-space pair integrals, which cannot be shortened further without changing the result's bits in one thread.
  - **Cause:** "Most of the remaining time is in the half-space pair integrals, which cannot be shortened further without changing the result's bits in one thread."
  - **Next action:** not documented
  - **Impact:** Panel electrostatics: the public SI API: not established: "at most 0.5 times the previous time on each of the microstrip, the coupled microstrip and the 16 mm grounded coplanar line"
- **Item** ([Worker threads](../packages/galerkin/panel_electrostatics.md#worker-threads)): The criteria committed before these measurements were met for bit identity and for one thread (at most 1.05 times), and **not met** at four threads: the time goal was at most 0.6 times and the memory limit 1.5 times. Most of the remaining time (power-panel pairs, the exact `math.fsum` residual sums) is Python-level work that threads do not shorten.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Panel electrostatics: the public SI API: not established: "**not met** at four threads: the time goal was at most 0.6 times and the memory limit 1.5 times"

### [participating_radiation.md](../packages/galerkin/participating_radiation.md)

- **Item** ([Validation](../packages/galerkin/participating_radiation.md#validation)): Gate: B2; Case and reference: The same at κL = 10, 32 × 32 cells; Measured: **7.5e-2, NOT MET**: the corner's boundary layer is thinner than the cells (1.4e-1 on 16 × 16); Gate value: 2e-2
  - **Cause:** "the corner's boundary layer is thinner than the cells"
  - **Next action:** not documented
  - **Impact:** Thermal radiation in participating media (2D): not established: "**7.5e-2, NOT MET**"
- **Item** ([Validation](../packages/galerkin/participating_radiation.md#validation)): Gate: D4; Case and reference: The other three: both at N = 1, and grey walls at N = 0.1; Measured: ≤ 3 steps, but **no order to observe at N = 1 and order 1.76 at N = 0.1, NOT MET**: the start is within 1e-4 and the solve reaches rounding in two or three steps; Gate value: ≥ 1.8
  - **Cause:** "the start is within 1e-4 and the solve reaches rounding in two or three steps"
  - **Next action:** not documented
  - **Impact:** Thermal radiation in participating media (2D): not established: "**no order to observe at N = 1 and order 1.76 at N = 0.1, NOT MET**"

### [perforated_plates.md](../packages/galerkin/perforated_plates.md)

- **Item** ([Friction at the hole ends](../packages/galerkin/perforated_plates.md#friction-at-the-hole-ends)): `computed_sharp_edge_end_resistance_factor(x)` = √(3.458² + (12.788/x)²) and `computed_sharp_edge_end_mass_factor(x, φ)` = 0.85ψ + 0.4708/[1 + (x/4.117)^1.502] fit the runs within 3 % and 2 %. They warn outside x = 0.3 to 30 and φ = 1 to 4 %; the runs had h/d = 0.5 to 2. The form registered beforehand, β∞ + c/x, was off by up to 17 % against 5 % (not met). The root form was found afterwards and then checked on six new cases (x 0.6 to 60, h/d 0.5 to 3, φ 0.5 to 8 %), where it is within 1.9 %.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Perforated and microperforated plates: not established: "The form registered beforehand, β∞ + c/x"
- **Item** ([Validation](../packages/galerkin/perforated_plates.md#validation)): Check: A2 a meshed loss-free hole with foam behind it, d 0.5, 1, 3 mm, φ 1, 4, 8 %, 500 and 2000 Hz: what the foam adds; Threshold: 10 %; Measured: **registered, not met**: 11.5 % at worst, over 10 % in 3 of 18 cases, all at 8 % and 500 Hz
  - **Cause:** "A2 as registered counts the spring of the gas in the hole as a part of the plate's impedance."
  - **Next action:** not documented
  - **Impact:** Perforated and microperforated plates: not established: "11.5 % at worst, over 10 % in 3 of 18 cases"
- **Item** ([Three dimensions](../packages/galerkin/perforated_plates.md#three-dimensions)): Check: G7a a 2D case drawn out along the third axis and turned in space, against the 2D solver: screens on two faces of a foam block, 2 kHz, 4 mm cells: pressure on the floor (L2) and the loss of each screen per depth; Threshold: 1e-3; Measured: **registered, not met**: pressure 2.1e-4, losses 6.5e-4 and 1.7e-3
  - **Cause:** "the two screens meet at an edge in the gas, and the two engines' losses there differ by a part of the mesh error, which falls with the cells."
  - **Next action:** not documented
  - **Impact:** Perforated and microperforated plates: not established: "the loss of each screen per depth"

### [phase_change.md](../packages/galerkin/phase_change.md)

- **Item** ([Validation](../packages/galerkin/phase_change.md#validation)): Gate: P1; Case: one phase, k = c = 1, L = 10 (St = 1), n = 25 … 400; Threshold: finest e_s, L2 ≤ 5e-3, max ≤ 2e-2; orders ≥ 0.8; Measured: e_s 3.1e-7, L2 1.3e-4, max 2.3e-4; e_s orders 1.56, 2.04, 0.789, 9.76; L2 orders 1.79, 0.38, −0.15, 1.41; **registered, not met**: orders 0.789 (e_s) and −0.154 (L2); the magnitudes pass
  - **Cause:** "**Staircase (P1, P2, P7): not decided for any of the three.**"
  - **Next action:** "No next action is established."
  - **Impact:** Phase change by the enthalpy method: not established: "orders 0.789 (e_s) and −0.154 (L2)"
- **Item** ([Validation](../packages/galerkin/phase_change.md#validation)): Gate: P2; Case: two phase, k_s 2, c_s 1.5, T_i 263.15 K, X = 4 m, n = 50 … 800; Threshold: as P1; wall heat within 1e-2; Measured: e_s 2.0e-3 (orders 1.21, 1.39), L2 1.8e-4 (orders 0.882, 0.789), max 2.1e-3, wall heat 1.2e-3; **registered, not met**: L2 order 0.789; the rest passes
  - **Cause:** "**Staircase (P1, P2, P7): not decided for any of the three.**"
  - **Next action:** "No next action is established."
  - **Impact:** Phase change by the enthalpy method: not established: "L2 order 0.789"
- **Item** ([Validation](../packages/galerkin/phase_change.md#validation)): Gate: P6; Case: P2, n = 400, mushy width δ = 0 … 1.6 K; Threshold: converges in ≤ 20; δ = 1e-9 within 1e-6 of δ = 0; D(δ) ≤ 1e-2 for δ ≤ 0.4 K; Measured: ≤ 5 corrections; 4.7e-7, 2.9e-11; D 2.6e-3, 4.9e-3, 8.2e-3, **1.32e-2** at 0.05, 0.1, 0.2, 0.4 K; **registered, not met** at 0.4 K
  - **Cause:** "The registered D(δ) at n = 400 is therefore largely a discretization error of the mushy front, not the continuous problem's response to δ."
  - **Next action:** "Keep δ at about 2 % of the driving temperature difference or less if 1 % on the front position matters."
  - **Impact:** Phase change by the enthalpy method: not established: "D(δ) ≤ 1e-2 for δ ≤ 0.4 K"
- **Item** ([Validation](../packages/galerkin/phase_change.md#validation)): Gate: P7; Case: P2 on a distorted 4 × 0.25 m strip (interior nodes moved up to 0.2 h), n_x = 64, 128, 256; Threshold: finest e_s, L2 ≤ 1e-2; orders ≥ 0.8; Measured: e_s 6.1e-3 (orders 3.16, −0.242), L2 3.1e-4 (orders 0.89, 2.19); **registered, not met**: e_s order −0.242
  - **Cause:** "**Staircase (P1, P2, P7): not decided for any of the three.**"
  - **Next action:** "No next action is established."
  - **Impact:** Phase change by the enthalpy method: not established: "**registered, not met**: e_s order −0.242"
- **Item** ([The conduction sum and the Newton failures](../packages/galerkin/phase_change.md#the-conduction-sum-and-the-newton-failures)): - Neither one more Newton step nor a tighter stopping test can remove it (registered, not met), and setting the diagonal to minus the off-diagonal sum does not either (1.4e-11 to 2.0e-11).
  - **Cause:** "The lost heat is the rounding of K1 u"
  - **Next action:** "The edge form above brings the loss to 6.6e-14 on both OpenBLAS kernels"
  - **Impact:** Phase change by the enthalpy method: not established: "Neither one more Newton step nor a tighter stopping test can remove it"
- **Item** ([The conduction sum and the Newton failures](../packages/galerkin/phase_change.md#the-conduction-sum-and-the-newton-failures)): **Newton failures on nearly uniform strips (registered, not met; corrected 2026-12-23).**
  - **Cause:** "The failures below were the iteration cap"
  - **Next action:** "With the cap raised to 1000 plus 8 per free node"
  - **Impact:** Phase change by the enthalpy method: not established: "Newton failures on nearly uniform strips"
- **Item** ([The conduction sum and the Newton failures](../packages/galerkin/phase_change.md#the-conduction-sum-and-the-newton-failures)): - The Newton method and its stopping test are unchanged (the last candidate was registered, not met). A run that does not converge raises `PhaseChangeConvergenceError` and returns nothing.
  - **Cause:** "it met every gate but one, a case meant to test a step that starts converged"
  - **Next action:** not documented
  - **Impact:** Phase change by the enthalpy method: not established: "the last candidate was registered, not met"
- **Item** ([Several material regions (registered 2026-12-22)](../packages/galerkin/phase_change.md#several-material-regions-registered-2026-12-22)): Gate: R3; Case: each step: the heat entering the substrate and the PCM sums to zero (100 cells, 200 steps); Threshold: ≤ 1e-12 of the step's largest region rate; Measured: first, from differences of the regions' stored-heat totals: 2.09e-12, **registered, not met** in that form; post hoc, from each region's per-node storage: 7.1e-14; see below
  - **Cause:** "Those totals are about 1e4 times a step's change, and every node's region enthalpy was rebuilt from T"
  - **Next action:** "A node inside one region now keeps its own enthalpy"
  - **Impact:** Phase change by the enthalpy method: not established: "first, from differences of the regions' stored-heat totals: 2.09e-12"
- **Item** ([Several material regions (registered 2026-12-22)](../packages/galerkin/phase_change.md#several-material-regions-registered-2026-12-22)): Gate: R4; Case: two inert layers with three-point k(T) tables between fixed walls, steady; Threshold: nodal max ≤ 1e-4 of the wall difference at n = 200; orders ≥ 1.8 at n = 50, 100, 200; Measured: 2.9e-10 at every n; orders −8.8e-5 and 8.1e-5; magnitude met; orders **registered, not met**
  - **Cause:** "P1 with each region's Kirchhoff function is nodally exact for layered steady conduction, so no order can be measured"
  - **Next action:** not documented
  - **Impact:** Phase change by the enthalpy method: not established: "orders −8.8e-5 and 8.1e-5"

### [phase_change3d.md](../packages/galerkin/phase_change3d.md)

- **Item** ([Gates](../packages/galerkin/phase_change3d.md#gates)): Gate: A4; Case: insulated `box_mesh` 4³, uniform source, solid to liquid in 60 steps; isothermal and 1 K range; Threshold: H̄ = H̄₀ + Q t_n within 1e-13 relative; spread ≤ 1e-13 of \|H̄\|; one correction per step; Measured: per step against \|H̄₀ + Q t_n\|: 1.40e-13 and 1.76e-13; spread 1.55e-13 and 2.05e-13; one correction; Verdict: **registered, not met** (see Limitations); one correction met
  - **Cause:** "the worst step is n = 20, where H̄₀ + Q t_n = −0.33 is near zero, and its error is the rounding of 20 Newton solves"
  - **Next action:** not documented
  - **Impact:** Phase change in 3D by the enthalpy method: not established: "H̄ = H̄₀ + Q t_n within 1e-13 relative"
- **Item** ([Gates](../packages/galerkin/phase_change3d.md#gates)): Gate: C1; Case: 2D strip against the Kuhn bars n × 1 × 1 and n × 2 × 2, both ends prescribed, cases (i) two-phase, (ii) one-phase St = 1, (iii) 0.4 K range and a liquid k(T) table; n = 50, 200; Threshold: rel(T), rel(H̄), max\|Δf\|, in-plane spread ≤ 1e-9; rel(T) against the one-material solve ≤ 1e-9; equal iteration counts on ≥ 95 % of the counted steps (fewer than 80 % counted: not decidable); Measured: every bar: rel(T) ≤ 1.7e-14, rel(H̄) ≤ 1.9e-14, max\|Δf\| ≤ 1.4e-13, spread ≤ 5.7e-15, one-material ≤ 1.7e-14; iterations equal on 100 % of the counted steps; counted: n = 50 (i) 85 % and 51 %, (ii) 54 % and 45 %, (iii) 82 % and 73 %; n = 200: 2 % to 5 %; Verdict: magnitudes met; iteration criterion met on (i) and (iii) n × 1 × 1 at n = 50, **not decidable** on the other bars
  - **Cause:** "the rounding floor of the stopping test becomes active once the front slows, so few steps count"
  - **Next action:** not documented
  - **Impact:** Phase change in 3D by the enthalpy method: not established: "**not decidable** on the other bars"
- **Item** ([Gates](../packages/galerkin/phase_change3d.md#gates)): Gate: E1; Case: every run of A, B at 64, C1, S at 8 and 16, R, from the stored rates; Threshold: each step ≤ 1e-12 of Σ\|rates\|; cumulative ≤ 1e-10; Measured: at most 1.8e-13 per step and 1.7e-14 cumulative, except A6: one step 3.35e-11 (others ≤ 6.1e-13), cumulative 2.0e-13; the heavy runs (B, S, H): at most 4.4e-15 per step; Verdict: met except A6: **registered, not met**
  - **Cause:** "the step stopped at 2.0e-13 of driving terms that are mostly conduction fluxes"
  - **Next action:** not documented
  - **Impact:** Phase change in 3D by the enthalpy method: not established: "except A6: one step 3.35e-11"
- **Item** ([Gates](../packages/galerkin/phase_change3d.md#gates)): Gate: G1; Case: S n = 8, 2 K range, radiation (0.9, 200 K) in place of the Dirichlet data, steps 5–15; Threshold: order of the last three residuals ≥ 1.5 on steps with an unchanged active set; ≥ 5 such steps; Measured: 10 qualifying steps; orders 0.67 to 1.23; Verdict: **registered, not met**; post hoc see Limitations
  - **Cause:** "the last of the last three residuals of each step is its rounding floor"
  - **Next action:** not documented
  - **Impact:** Phase change in 3D by the enthalpy method: not established: "orders 0.67 to 1.23"
- **Item** ([Injections](../packages/galerkin/phase_change3d.md#injections)): Injection: (d) radiation tangent left out of J; Caught by: G1; Measured under the injection: G1's registered orders 0.99–1.00 on 11 qualifying steps; but G1 in that form is not met without the injection either (above), so it does not tell them apart; Newton iterations 51 → 399; Verdict: **registered, not met** as a discriminating check; post hoc see Limitations
  - **Cause:** "G1's registered order is below 1.5 with and without the injection, so it does not separate them"
  - **Next action:** not documented
  - **Impact:** Phase change in 3D by the enthalpy method: not established: "does not tell them apart"
- **Item** ([Injections](../packages/galerkin/phase_change3d.md#injections)): Injection: (i) the summand rule without the radiation summands; Caught by: E3; Measured under the injection: every step still accepted; Verdict: **registered, not met**; post hoc see Limitations
  - **Cause:** "the convection summands of E3 cover the rounding without the radiation ones"
  - **Next action:** not documented
  - **Impact:** Phase change in 3D by the enthalpy method: not established: "every step still accepted"
- **Item** ([Bound warning](../packages/galerkin/phase_change3d.md#bound-warning)): Check: W4; Case: the other 3D cases of the default and slow tiers (A, C, E, G, R, S at 8 and 16); Expected: no warning; Measured: none, except S at n = 16: 1.5e-3 K above 273.1501 K, obtuse (7,269 positive entries); Verdict: **registered, not met** for S at 16; met elsewhere
  - **Cause:** "the mapped octant is not a Kuhn mesh; it has positive off-diagonal stiffness entries"
  - **Next action:** not documented
  - **Impact:** Phase change in 3D by the enthalpy method: not established: "**registered, not met** for S at 16"
- **Item** ([Limitations](../packages/galerkin/phase_change3d.md#limitations)): - **Registered, not met: A4** in its registered form. Read per step against |H̄₀ + Q t_n|, the uniform field is off by 1.40e-13 (isothermal) and 1.76e-13 (1 K range), spread 1.55e-13 and 2.05e-13, against 1e-13. The worst step is n = 20, where H̄₀ + Q t_n = −0.33 is near zero; the absolute error is the rounding of 20 steps of the Newton solve (the LU solve with K1's rows summing to zero only to rounding). Post hoc, relative to the run's largest |H̄|: at most 5.0e-15 and 8.1e-15.
  - **Cause:** "the absolute error is the rounding of 20 steps of the Newton solve"
  - **Next action:** not documented
  - **Impact:** Phase change in 3D by the enthalpy method: not established: "the uniform field is off by 1.40e-13 (isothermal) and 1.76e-13 (1 K range)"
- **Item** ([Limitations](../packages/galerkin/phase_change3d.md#limitations)): - **Registered, not met: E1 on A6.** One step of the radiating lumped body keeps its heat to 3.35e-11 of its rates, not 1e-12 (the other 199 steps at most 6.1e-13; cumulative 2.0e-13). The step stopped at a normalized residual of 2.0e-13 of its driving terms, which in a 1 cm body with k = 1000 W/(m K) are conduction fluxes far larger than the boundary rate; the engine's own balance rule (1e-10) accepts it.
  - **Cause:** "The step stopped at a normalized residual of 2.0e-13 of its driving terms"
  - **Next action:** not documented
  - **Impact:** Phase change in 3D by the enthalpy method: not established: "keeps its heat to 3.35e-11 of its rates, not 1e-12"
- **Item** ([Limitations](../packages/galerkin/phase_change3d.md#limitations)): - **Not decidable: C1's iteration criterion** on the n × 2 × 2 bars, on case (ii) and on every bar at n = 200: fewer than 80 % of the steps count, because the rounding floor of the stopping test (which holds |K||u| with in-plane entries) becomes active once the front slows. Where it was decidable it was met, and the magnitudes are met on every bar.
  - **Cause:** "because the rounding floor of the stopping test (which holds |K||u| with in-plane entries) becomes active once the front slows"
  - **Next action:** not documented
  - **Impact:** Phase change in 3D by the enthalpy method: not established: "fewer than 80 % of the steps count"
- **Item** ([Limitations](../packages/galerkin/phase_change3d.md#limitations)): - **Registered, not met: the same number of Newton iterations** after the change of the direct solves' order (2026-12-24). In 123 compared solves temperatures change by at most 1.4e-13 of the largest (registered: 1e-9, met), but four solves take one or two iterations more or fewer in a step, as they do when the last digit of the mesh changes.
  - **Cause:** "as they do when the last digit of the mesh changes"
  - **Next action:** not documented
  - **Impact:** Phase change in 3D by the enthalpy method: not established: "the same number of Newton iterations"
- **Item** ([Limitations](../packages/galerkin/phase_change3d.md#limitations)): - **Registered, not met: G1** in its registered form. The last of the last three residuals of every step is its rounding floor (about 1e-14), so the registered order is 0.67 to 1.23. Post hoc, the order of the last three residuals above 1e-13 is at least 1.85 where three exist (steps 6, 7, 10–15).
  - **Cause:** "The last of the last three residuals of every step is its rounding floor (about 1e-14)"
  - **Next action:** not documented
  - **Impact:** Phase change in 3D by the enthalpy method: not established: "the registered order is 0.67 to 1.23"
- **Item** ([Limitations](../packages/galerkin/phase_change3d.md#limitations)): - **Registered, not met: injection (d)** as a check of G1: G1 fails with and without it. Post hoc, the order above 1e-13 falls to 0.99 and the Newton iterations of G1's run grow from 51 to 399.
  - **Cause:** "G1 fails with and without it"
  - **Next action:** not documented
  - **Impact:** Phase change in 3D by the enthalpy method: not established: "as a check of G1"
- **Item** ([Limitations](../packages/galerkin/phase_change3d.md#limitations)): - **Registered, not met: injection (i).** E3 still accepts every step without the radiation summands, because its convection summands h A |T| are larger than the radiation summands and cover the rounding. Post hoc, the same body with radiation only is refused at its first step under the injection (without it all 20 steps are accepted), so the summands are needed there.
  - **Cause:** "because its convection summands h A |T| are larger than the radiation summands and cover the rounding"
  - **Next action:** not documented
  - **Impact:** Phase change in 3D by the enthalpy method: not established: "E3 still accepts every step without the radiation summands"

### [phase_field_ductile2d.md](../packages/galerkin/phase_field_ductile2d.md)

- **Item** ([Validation](../packages/galerkin/phase_field_ductile2d.md#validation)): D5; Check: ductile versus brittle failure of a double-edge-notched plate (plane strain, W/b = 6, b = 40 l, a crossed-triangle mesh, l/4 at the notch tips, graded; a quarter by symmetry, 25,908 triangles); limit load P_L = (2/√3)(1 + π/2) σ_y b; Criterion: before the gate: the same mesh without damage (Gc = 1e12 N/m) reaches P_L within 2 %, else D5 is not decidable; then: ductile branch (P_L < 0.7 brittle peak) peak within 5 % of P_L and the crack runs after it; brittle branch (P_L > 1.5 brittle peak) peak within 5 % of the brittle engine's; AT1 and AT2; Measured: the precheck (perfectly plastic, σ_y = 100 MPa, 240 steps to 60 σ_y H/E′, 739 s): the reaction rises to 0.80 P_L at 7.5 σ_y H/E′, 0.845 at 13, 0.850 at 25, **0.855 P_L** at 60 (still rising by about 1e-5 of P_L per step); P_L is not reached within 2 %; **not decidable** (the precheck misses 2 % by 14.5 %); the branches were not run. Cause, post hoc: P_L does not apply at W/b = 6 (see the notes below)
  - **Cause:** "Two engines' upper-bound solutions below P_L mean that the limit load of a W/b = 6 plate is below P_L: the Prandtl field does not fit at W/b = 6"
  - **Next action:** "A D5 at W/b = 12 is proposed, not run."
  - **Impact:** Phase-field brittle–ductile fracture of planar bodies: not established: "ductile branch (P_L < 0.7 brittle peak) peak within 5 % of P_L and the crack runs after it"
- **Item** ([Validation](../packages/galerkin/phase_field_ductile2d.md#validation)): D5a; Check: amendment 3 and 3a (before any run): the same plate at W/b = 12 (30,016 triangles), the references of the same mesh: P_h without damage, P_f with Gc = 1e12 N/m and the notch held, per model, the brittle engine's peak P_b per model on its own path; ductile branch σ_y with P_h/P_b = 0.25 on steps of 0.02 u_p to 2.5 u_p, brittle branch P_h/P_b = 10 (and 2, reported) on the brittle path; Criterion: ductile: peak within 5 % of P_f and not above it by more than 1e-3, and the reaction below 0.5 P_f by the path's end; brittle: peak within 5 % of P_b; Measured: P_f = 0.940 P_h (AT1), 0.903 P_h (AT2); P_b = 6.318e6 (AT1), 6.123e6 N/m (AT2), both at 5.1e-5 m. Ductile: AT1 peak **−4.29 %** of P_f at 0.20 u_p, below 0.5 P_f from 0.74 u_p; AT2 peak **−6.67 %** at 0.16 u_p, below 0.5 P_f from 0.54 u_p (the run stopped there by the early stop registered before it). The reaction falls before the no-damage plateau in both (0.957 and 0.933 P_f): at the peak's displacement the held plate without growth has reached only 0.980 P_f (AT1) and 0.973 P_f (AT2), and the coupled run lies 2.3 % and 4.1 % below that; about 2.7 of AT2's 6.7 points are the plateau not yet reached and 4.1 are damage growth; a ratio below 0.25 would delay the crack; a run with one would be a new registered run and would not replace this miss. Brittle r = 10: AT1 **−0.65 %**, AT2 **−0.29 %**. r = 2: 1.065 P_b (AT1), 0.949 P_b and no through crack at 1.5 u_b (AT2); ductile AT1 met; the limit load is approached, not reached; ductile AT2: peak **registered, not met**, crack part met; brittle AT1 and AT2 met
  - **Cause:** "at the peak's displacement the held plate without growth has reached only 0.980 P_f (AT1) and 0.973 P_f (AT2), and the coupled run lies 2.3 % and 4.1 % below that; about 2.7 of AT2's 6.7 points are the plateau not yet reached and 4.1 are damage growth"
  - **Next action:** "a ratio below 0.25 would delay the crack; a run with one would be a new registered run and would not replace this miss"
  - **Impact:** Phase-field brittle–ductile fracture of planar bodies: not established: "peak within 5 % of P_f and not above it by more than 1e-3"
- **Item** ([Validation](../packages/galerkin/phase_field_ductile2d.md#validation)): D5b; Check: the same plate's P_h against the Prandtl P_L (grading fixed before the run); Criterion: within 2 %; Measured: P_h = **1.0269 P_L** (the last 10 % of the path raised it by 7.1e-4); above P_L, as an upper bound converging from above; a finer grading at the notch tips with its convergence shown is proposed, not run; **registered, not met**
  - **Cause:** "above P_L, as an upper bound converging from above"
  - **Next action:** "a finer grading at the notch tips with its convergence shown is proposed, not run"
  - **Impact:** Phase-field brittle–ductile fracture of planar bodies: not established: "the same plate's P_h against the Prandtl P_L"
- **Item** ([Validation](../packages/galerkin/phase_field_ductile2d.md#validation)): D6; Check: convergence: the load–displacement curve of D4 at c = l/2, l/4, l/8; Criterion: the peak reaction converges: successive differences decreasing, ratio ≥ 1.5; Measured: as registered, stopped before its run: the engine refuses c = l/2 on the D4 mesh (right triangles, longest edge √2 c = 0.707 l, above the brittle engine's l/2 `RESOLUTION_LIMIT`). Amendment 2 (post hoc, approved and written before the run): c = l/4, l/8, l/16 on a smaller specimen in units of l, D4's plate with l = 0.06 (l/a = 0.2; 10,184, 33,782 and 120,150 triangles), AT1, σ_y = 34.9 MPa (Irwin a/10 at K_c), H = E/100, s U_c with s = 0.1 to 0.8 by 0.1, then by 0.05. Peak reactions 1.8733e7, 1.8507e7 and 1.8602e7 N/m, all at 0.90 U_c (the crack runs in the step to 0.95 U_c on every mesh); differences 2.26e5 and 0.95e5 N/m, decreasing, ratio **2.37** (the sign changes). The path resolves the peak to 0.05 U_c, so what converges is the reaction at 0.90 U_c, the last step before the run. 11 solves per mesh; 815, 626 and 819 staggered iterations; 176 s, 763 s and 4,833 s; met under amendment 2 (as registered, not decidable)
  - **Cause:** "the engine refuses c = l/2 on the D4 mesh (right triangles, longest edge √2 c = 0.707 l, above the brittle engine's l/2 `RESOLUTION_LIMIT`)"
  - **Next action:** "Amendment 2 (post hoc, approved and written before the run): c = l/4, l/8, l/16 on a smaller specimen in units of l"
  - **Impact:** Phase-field brittle–ductile fracture of planar bodies: not established: "the peak reaction converges"
- **Item** ([Validation](../packages/galerkin/phase_field_ductile2d.md#validation)): cost; Check: §6: one step of D4 at about 50,000 triangles with and without plasticity; Criterion: expected 1.2 to 2 times the brittle engine per staggered iteration; Measured: 1.91 s against 0.62 s per iteration, **3.1 times** (profiled: 3.2 times; the plastic displacement half-step takes 3.3 Newton factorisations where the brittle one takes one; see [Cost](../packages/galerkin/phase_field_ductile2d.md#cost)); **registered, not met**
  - **Cause:** "the plastic displacement half-step takes 3.3 Newton factorisations where the brittle one takes one"
  - **Next action:** not documented
  - **Impact:** Phase-field brittle–ductile fracture of planar bodies: not established: "expected 1.2 to 2 times the brittle engine per staggered iteration"

### [phase_field_fracture2d.md](../packages/galerkin/phase_field_fracture2d.md)

- **Item** ([Validation](../packages/galerkin/phase_field_fracture2d.md#validation)): G2b; Check: toughness of an opening crack: a bar 8 l × 20 l pulled apart from a d = 1 seed line, c = l/4, l/8, l/16; Criterion: Gc_eff/Gc − 1 in [0.5, 2.5] × c/(c_w l); successive halving ratio in [1.6, 2.4]; Measured: AT2: 0.1375, 0.0678, 0.0627 (ratios 1.10, 1.09, 2.01); AT1: 0.1054, 0.0499, 0.0470 (ratios 1.12, 1.06, 2.01); halving AT2 2.03, **1.08**; AT1 2.11, **1.06**; **registered, not met** for l/8 → l/16 in both models: at c = l/16 two element rows break (ratio 2.0); the first-order rule holds from l/4 to l/8 only
  - **Cause:** "at c = l/16 two element rows break (ratio 2.0); the first-order rule holds from l/4 to l/8 only"
  - **Next action:** not documented
  - **Impact:** Phase-field brittle fracture of planar bodies: not established: "successive halving ratio in [1.6, 2.4]"
- **Item** ([Validation](../packages/galerkin/phase_field_fracture2d.md#validation)): G2b; Check: the same: the last step's reaction; Criterion: ≤ 1e-6 of the peak (full separation); Measured: 3.2e-2 to 2.9e-1; **registered, not met**: the rest is the residual stiffness k of the broken row stretched by the whole opening (k E′ U/c ≈ 7e5 Pa of 1e6 Pa at c = l/4); with k = 1e-6 the condition cannot hold. Post hoc, c = l/4 (AT2): k = 1e-8 gives 3.2e-4 against 3.2e-2 at k = 1e-6 (8.0e3 → 80 N/m), the same with a damage tolerance of 1e-7, so it is the residual stiffness and not the irreversibility or an unsettled iteration; choose 1e-8 or less when the reaction after a break matters.
  - **Cause:** "it is the residual stiffness and not the irreversibility or an unsettled iteration"
  - **Next action:** "choose 1e-8 or less when the reaction after a break matters."
  - **Impact:** Phase-field brittle fracture of planar bodies: not established: "≤ 1e-6 of the peak (full separation)"
- **Item** ([Validation](../packages/galerkin/phase_field_fracture2d.md#validation)): G3; Check: the same: energy balance at every step; Criterion: \|E_el + E_frac − E_frac(0) − W\| ≤ 0.02 W; Measured: AT2: 4.4 % after the first step, at most 2.02 % for t ≥ 0.5, 0.74 % at the end; each step's increment balances to 0.23 %. AT1: 3.57 % after the first step, above 2 % up to t = 0.35, at most 1.69 % for t ≥ 0.5, 0.62 % at the end; each step's increment balances to 0.20 %. Reduced case 7.8 %; the first step jumps from zero to the full field, and the trapezoidal work misses the damage formed in it (0.26 of W at l = 0.1); after it each step balances to under 1 %. Post hoc: the first step split into 2 and 4 equal ramps of the field gives 2.05 % and 0.54 % after it (7.8 % in one; l = 0.1: 18.0, 4.6, 1.2 %), falling with the square of the ramp step, as the trapezoidal rule's error does. Load the first step in smaller ramps: 2 ramps gave 2.05 %, 4 ramps 0.54 %.; **registered, not met** (AT2: 4.4 % at the first step, 2.02 % in the window; AT1: 3.57 % at the first step, 1.69 % in the window)
  - **Cause:** "falling with the square of the ramp step, as the trapezoidal rule's error does"
  - **Next action:** "Load the first step in smaller ramps: 2 ramps gave 2.05 %, 4 ramps 0.54 %."
  - **Impact:** Phase-field brittle fracture of planar bodies: not established: "≤ 0.02 W"
- **Item** ([Validation](../packages/galerkin/phase_field_fracture2d.md#validation)): G9; Check: independent scikit-fem 12.0.2 implementation (stored values, own splits, Newton and L-BFGS-B bounds), damage change 1e-9; Criterion: damage ≤ 1e-5, reactions and energies ≤ 1e-6; Measured: bars: reaction 6.3e-9, damage 2.2e-9; strips: damage 3.6e-8, energy 4.8e-15; notched tension (AT2, spectral): reaction 6.0e-10, energies 4.2e-10, damage 7.1e-8; met for the cases run; the coarse shear case: **not run** (its generator run would take hours with L-BFGS-B), so G6(c) is not decidable
  - **Cause:** "its generator run would take hours with L-BFGS-B"
  - **Next action:** not documented
  - **Impact:** Phase-field brittle fracture of planar bodies: not established: "so G6(c) is not decidable"
- **Item** ([Validation](../packages/galerkin/phase_field_fracture2d.md#validation)): cost; Check: CI: the fast checks and the reduced G3 (l = 0.05, 30 steps) and G4 (l/a = 0.1); Criterion: ≤ 6 min in all; Measured: CI checks 86 s in all (G1, G2 to c = l/32, G2b at c = l/4, G5, G8, G9, G12, refusals and the Griffith bracket below); reduced G3 1300 s and G4 1623 s, so they are in the study script, not in CI; **registered, not met** (the reduced G3 and G4)
  - **Cause:** "reduced G3 1300 s and G4 1623 s, so they are in the study script, not in CI"
  - **Next action:** not documented
  - **Impact:** Phase-field brittle fracture of planar bodies: not established: "≤ 6 min in all"
- **Item** ([Against Griffith's load](../packages/galerkin/phase_field_fracture2d.md#against-griffiths-load)): - The 2 l was chosen after the first 24 runs; the 30 plates were run afterwards. The criterion registered for them, both models within 5 % in 90 % of the plates and 2 % in the mean, is **registered, not met**: 22 of 30, and 0.972 in the mean. The softening of the whole body is estimated too high. Next: nothing is planned.
  - **Cause:** "The softening of the whole body is estimated too high."
  - **Next action:** "Next: nothing is planned."
  - **Impact:** Phase-field brittle fracture of planar bodies: not established: "both models within 5 % in 90 % of the plates and 2 % in the mean"

### [phase_field_fracture3d.md](../packages/galerkin/phase_field_fracture3d.md)

- **Item** ([Validation](../packages/galerkin/phase_field_fracture3d.md#validation)): T1; Check: thin prism (t = 1e-3 h_min, uz = 0 at every node) against the planar engine in plane strain: a 40 × 40 plate with interior nodes moved by ±2 %, an edge crack to x = 0.3, l = 0.1; AT1 and AT2 with the splits none and spectral; two steps before the onset and three after; Criterion: reaction and energies per thickness ≤ 1e-6 relative, damage on both layers ≤ 1e-6, staggered iterations ±2; Measured: before the onset, all four cases: ≤ 1.9e-7 relative, damage ≤ 1.0e-6 (9.97e-7 AT2 spectral). After it: AT2 spectral 2.4e-7, damage 9.3e-7; AT2 none 3.5e-6; AT1 none 1.0e-4, damage 2.4e-6; AT1 spectral 8.1e-5, damage 1.8e-6. As the plate breaks the reaction falls by two to three orders (AT1 breaks along the held bottom edge) and its relative difference grows. The 3D solves stop 1 to 35 staggered iterations earlier; met before the onset and on the whole path for AT2 spectral; **registered, not met** after the onset for AT2 none, AT1 none and AT1 spectral, and for the iteration counts
  - **Cause:** "As the plate breaks the reaction falls by two to three orders (AT1 breaks along the held bottom edge) and its relative difference grows"
  - **Next action:** not documented
  - **Impact:** Phase-field brittle fracture of 3D bodies: not established: "reaction and energies per thickness ≤ 1e-6 relative"
- **Item** ([Validation](../packages/galerkin/phase_field_fracture3d.md#validation)): T4; Check: 3D toughness of an opening crack (bar 8 l × 2 l × 20 l, c = l/4, 122,880 tetrahedra, a broken element row held at d = 1, 200 steps); Criterion: reported only: Gc_eff/Gc − 1 (planar 0.1375 at c = l/4); Measured: the registered case measures no crack growth: with the row held broken, the fracture energy is that of the held row at every load (Gc_eff/Gc − 1 = 0.1275 AT2, 0.0957 AT1 on the same section, unchanged over 60 steps); replaced by amendment 4 (post hoc): a bar 2 l × l/2 × 10 l (3,840 tetrahedra, c = l/4), one node layer seeded at initial damage 0.9 that breaks under the load (peak 70–75 N, last reaction 0.3–0.4 % of it), 60 steps: Gc_eff/Gc − 1 = 0.149 (AT2), 0.116 (AT1), against the planar 0.1375 and 0.1054; AT1 gives 0.116 to 0.117 for seeds 0.5, 0.9 and 1; AT2 gives 0.225 with seed 0.5, whose higher peak (221 N) damages the whole bar first (`studies/phase_field_fracture3d_gates.py t4 --model AT2`, 30 s); **registered, not met** (the registered case measures no crack growth; replaced by amendment 4, reported: 1.149 and 1.116 Gc)
  - **Cause:** "with the row held broken, the fracture energy is that of the held row at every load"
  - **Next action:** "replaced by amendment 4 (post hoc)"
  - **Impact:** Phase-field brittle fracture of 3D bodies: not established: "Gc_eff/Gc − 1 (planar 0.1375 at c = l/4)"
- **Item** ([Validation](../packages/galerkin/phase_field_fracture3d.md#validation)): T5; Check: penny-shaped crack, 1/8 model, l/a = 0.1, against the compliance of the same body; Criterion: run only at or below 50,000 tetrahedra (amendment 2); AT1 within 10 %; Measured: the structured (r, θ, z) mesh with h = l/4 on a ≤ r ≤ a + 3 l, 0 ≤ z ≤ 2 l and the angular spacing that keeps the longest edge at l/2 has 226,560 tetrahedra (`studies/phase_field_fracture3d_gates.py t5mesh`); not run; **registered, not met** (mesh above the limit; no verdict on the load)
  - **Cause:** "has 226,560 tetrahedra"
  - **Next action:** not documented
  - **Impact:** Phase-field brittle fracture of 3D bodies: not established: "AT1 within 10 %"
- **Item** ([Validation](../packages/galerkin/phase_field_fracture3d.md#validation)): T5, post hoc; Check: amendment 5 (post hoc, above the 50,000 limit of amendment 2): AT1, l/a = 0.2, 1/8 of a cylinder of radius and height 2 a on the same (r, θ, z) rule, 72,900 tetrahedra (74,520 before the axis cells collapse), 38,684 free unknowns (direct); Criterion: the reference σ_c (compliance of the sharp crack on the same mesh mapped to a (1 ± 0.02), Gc_eff = 1.116 Gc from T4 amendment 4) within 3 % of Sneddon; then onset between 0.9 and 1.1 σ_c; Measured: reference σ_c = 0.682 GPa, 0.923 of Sneddon's 0.739 GPa: the body of 2 a is too small for the infinite-body value (the same rule gives 0.980 at 4 a, 93,636 tetrahedra, and 0.983 at 6 a); the probes were not run (`studies/phase_field_fracture3d_gates.py t5ref`, 11 s); not decidable (post hoc, above the 50,000 limit of amendment 2)
  - **Cause:** "the body of 2 a is too small for the infinite-body value"
  - **Next action:** not documented
  - **Impact:** Phase-field brittle fracture of 3D bodies: not established: "then onset between 0.9 and 1.1 σ_c"
- **Item** ([Validation](../packages/galerkin/phase_field_fracture3d.md#validation)): T5, post hoc, 4 a; Check: amendment 6 (post hoc, above the 50,000 limit of amendment 2): the same case and rule in a cylinder of radius and height 4 a, 93,636 tetrahedra, 49,364 free unknowns (direct), one load step per probe, a 12-hour limit per probe; Criterion: the reference within 3 % of Sneddon; no onset (front past a + 2 l) at 0.9 σ_c and onset at 1.1 σ_c; Measured: reference σ_c = 0.724 GPa, 0.979 of Sneddon (14 s). Every probe started and broke the body through in its one step: at 0.9 σ_c the front was at 2.59 a after 45 staggered iterations and at 4 a (the outer radius) when the step converged after 52 (1,361 s); 1.1 σ_c: 20 iterations; 1.0 σ_c (run as the rule asks): 28. The top stress after each step is the residual stiffness's (1.2, 0.7 and 0.9 MPa), so the onset stress is below 0.9 σ_c but not measured; the crack also ran into the coarse cells outside the refined ring (the resolution warning of every probe) (`studies/phase_field_fracture3d_gates.py t5probes --outer 4`, 4,179 s); **registered, not met** (post hoc, above the 50,000 limit of amendment 2): the crack starts below 0.9 σ_c
  - **Cause:** "Every probe started and broke the body through in its one step"
  - **Next action:** not documented
  - **Impact:** Phase-field brittle fracture of 3D bodies: not established: "no onset (front past a + 2 l) at 0.9 σ_c and onset at 1.1 σ_c"
- **Item** ([Validation](../packages/galerkin/phase_field_fracture3d.md#validation)): T7; Check: energy: (a) every half-step; (b) balance in stable growth; (c) brutal jumps; Criterion: (a) no increase beyond 1e-12; (b) ≤ 0.02 W; (c) measured; Measured: (a) no increase in any run (it would raise); (b) the notched block of T6: at most 1.2e-3 W (post hoc case); the registered growth of T4 and T5: T4 measures no growth, its amendment-4 bar breaks unstably, and T5 was not run; (c) not measured; (a) met; (b) not decidable for the registered cases
  - **Cause:** "T4 measures no growth, its amendment-4 bar breaks unstably, and T5 was not run"
  - **Next action:** not documented
  - **Impact:** Phase-field brittle fracture of 3D bodies: not established: "(b) ≤ 0.02 W"
- **Item** ([Limits](../packages/galerkin/phase_field_fracture3d.md#limits)): Where the table names no warning, the run is silent. On the tests' coarser block (cells of 0.1 mm, l = 0.4 mm, above a quarter of the body) the warnings are the same, except that spectral on the pressed edge crack also warns locking (0.024 of the energy near the crack) at 0.92 of the intact reaction: a false alarm, since its reaction is below the intact one (registered, not met). Volumetric-deviatoric keeps no traction across the opened and slid crack here (tr ε > 0 in the open band), unlike the irregular planar mesh.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Phase-field brittle fracture of 3D bodies: not established: "spectral on the pressed edge crack also warns locking (0.024 of the energy near the crack) at 0.92 of the intact reaction"
- **Item** ([Limits](../packages/galerkin/phase_field_fracture3d.md#limits)): Case: the block above, through crack pulled 100 nm; volumetric-deviatoric: 0.09 %; spectral: 13.2 %, warns: a false alarm (registered, not met)
  - **Cause:** "the norm over the prescribed degrees of freedom differs in their lateral components"
  - **Next action:** "compare the summed force of each named boundary instead of the force at each node"
  - **Impact:** Phase-field brittle fracture of 3D bodies: not established: "through crack pulled 100 nm"

### [piezoelectric.md](../packages/galerkin/piezoelectric.md)

- **Item** ([Validation](../packages/galerkin/piezoelectric.md#validation)): Case: Stored values of an independent scikit-fem mixed `(u, phi)` solve on the same mesh, P1 and P2 (a `20 mm × 2 mm` strip, a driven, a grounded and a floating electrode, traction and surface charge; `tests/galerkin/test_crosscheck_skfem_piezoelectric2d.py`); Criterion: displacement, potential, electrode charges, floating potential: `max; Measured: difference; / max; stored; <= 1e-10`; P1: `8.2e-11`, `3.3e-11`, `5.2e-13`, `5.4e-12`, met. P2: potential `5.4e-11`, charges `3.1e-12`, floating `6.8e-12`, met; **displacement `1.18e-10`, not met** (reported, not asserted)
  - **Cause:** "The round-off floors of the two solves, measured before the values were compared, sum to about `7.6e-11` for the P2 displacement, so the gate left a margin of 1.3 times."
  - **Next action:** "Registered next comparison on a new case: stored values of an independent scikit-fem solve of a `10 mm × 1 mm` PZT-5H bimorph"
  - **Impact:** 2D plane-strain piezoelectricity: not established: "**displacement `1.18e-10`, not met**"
- **Item** ([Validation](../packages/galerkin/piezoelectric.md#validation)): **Stored comparison, P2 displacement not met.** The registered gate was a fixed `1e-10`. The round-off floors of the two solves, measured before the values were compared, sum to about `7.6e-11` for the P2 displacement, so the gate left a margin of 1.3 times. The largest difference, `7.9e-16` m at the free corner against `max |u| = 6.7e-6` m, is of the size of that floor. This explanation came after the result and does not change the verdict: the gate stays `1e-10`, the stored values are unchanged, and the test reports the P2 displacement without asserting it.
  - **Cause:** "The round-off floors of the two solves, measured before the values were compared, sum to about `7.6e-11` for the P2 displacement, so the gate left a margin of 1.3 times."
  - **Next action:** "Registered next comparison on a new case: stored values of an independent scikit-fem solve of a `10 mm × 1 mm` PZT-5H bimorph"
  - **Impact:** 2D plane-strain piezoelectricity: not established: "Stored comparison, P2 displacement not met."

### [piezoelectric3d.md](../packages/galerkin/piezoelectric3d.md)

- **Item** ([Beside a resonance](../packages/galerkin/piezoelectric3d.md#beside-a-resonance)): Check: Error of displacement, potential and charge; Criterion: `<= 1e-6`; Measured: **registered, not met**: the 3832 accepted solves with a reference were within 1.9e-7 (127 more had none), but 4 of 2299 in an independent review were 1.1e-6 to 2.9e-6 off. The charge was judged on shorted electrodes; an open one has none. Where the parts of an electrode's charge nearly cancel, compare it with the sum of their sizes: against the small total it can be 0.3 % off. Before, 816 of the same displacements were more than 1 % off
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D piezoelectricity: not established: "`<= 1e-6`"
- **Item** ([Beside a resonance](../packages/galerkin/piezoelectric3d.md#beside-a-resonance)): Check: Solves of the existing tests; Criterion: none corrected; Measured: **registered, not met**: 9 of 1982, whose measured correction was 1.1e-8 to 2.0e-7, at a thousandth of the resonance
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D piezoelectricity: not established: "none corrected"
- **Item** ([Beside a resonance](../packages/galerkin/piezoelectric3d.md#beside-a-resonance)): Check: Metres and millimetres; Criterion: same decision; Measured: **registered, not met**: those refusals
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D piezoelectricity: not established: "same decision"
- **Item** ([Formulation](../packages/galerkin/piezoelectric3d.md#formulation)): The criterion registered for the change, a difference of at most 1e-10 between the two factors, is **registered, not met** on seven of the 28 meshes it was judged on, all thin plates. Their stiffness is ill-conditioned, so the former solution is not accurate to 1e-10 either (except on the second mesh, barely): the errors below are against an iteratively refined solution, for a right-hand side sin(1 + 1.3 k), relative to the largest entry. Neither factor is the better one throughout.
  - **Cause:** "Their stiffness is ill-conditioned"
  - **Next action:** not documented
  - **Impact:** 3D piezoelectricity: not established: "a difference of at most 1e-10 between the two factors"
- **Item** ([Validation](../packages/galerkin/piezoelectric3d.md#validation)): Row: S2; Case: quadratic patch with constant body force and free charge; Criterion: P2 `u`, `phi` `<= 1e-10`; P1 control error `> 1e-6`; Measured: P2 met (`7.4e-14`); P1 control (b) `0.23` met; **(a) `1.8e-16`, not met** (see below)
  - **Cause:** "The `3 × 2 × 2` Kuhn mesh has two interior vertices, and the constant-coefficient P1 stencil of this translation-invariant mesh reproduces the quadratic field there."
  - **Next action:** not documented
  - **Impact:** 3D piezoelectricity: not established: "P1 control error `> 1e-6`"
- **Item** ([Validation](../packages/galerkin/piezoelectric3d.md#validation)): Row: S4; Case: electrode bookkeeping: grounded bottom, a 50 V and a floating top electrode, side traction, P1 and P2; Criterion: floating potential exactly shared; floating charge and charge balance `<= 1e-10`; energy identity `<= 1e-9`; stored energy from the element fields `<= 1e-9`; Measured: met (`5.8e-16` or less); **the element-field energy on P2: `7.1e-2`, not met** (see below)
  - **Cause:** "The P2 element fields are volume means, and the mean of a product is not the product of the means, so the registered metric holds only for P1 (`4.1e-16`, met)."
  - **Next action:** not documented
  - **Impact:** 3D piezoelectricity: not established: "stored energy from the element fields `<= 1e-9`"
- **Item** ([Material loss (registered 2026-12-20)](../packages/galerkin/piezoelectric3d.md#material-loss-registered-2026-12-20)): **Registered, not met.** DT1 with `tan delta` alone at the resonance points. The errors at `f_r` and `f_a` are P2 `6.1e-3` and `1.1e-3` (gate `5e-4`) and P1 `0.64` and `0.15` (gate `5e-2`). They are reported by the test and not asserted; the gate is unchanged. The dielectric loss alone barely damps the resonance: the closed form's `|d ln(Q/V) / d ln f|` at `f_r` is about `1.3e4`, against about 200 with `eta = 0.01`. The discretization's frequency error is therefore amplified far beyond the `2/eta` the gate assumed. The P2 error at `f_r` falls at order 4.0 from `nz = 8` to `64`: `1.1e-1`, `6.1e-3`, `3.7e-4`, `2.3e-5`.
  - **Cause:** "The dielectric loss alone barely damps the resonance: the closed form's `|d ln(Q/V) / d ln f|` at `f_r` is about `1.3e4`, against about 200 with `eta = 0.01`."
  - **Next action:** not documented
  - **Impact:** 3D piezoelectricity: not established: "DT1 with `tan delta` alone at the resonance points."

### [plastic_steps.md](../packages/galerkin/plastic_steps.md)

- **Item** ([Validation](../packages/galerkin/plastic_steps.md#validation)): Criterion: Median time ≤ 40 % of the solve; 60 cases, 1 to 8 factors: **registered, not met**: 48 %; 600 cases that turn or come back, 1 to 4 factors for each part: **registered, not met**: 56 %
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Too few load factors on a plastic path: not established: "Median time ≤ 40 % of the solve"
- **Item** ([In documents](../packages/galerkin/plastic_steps.md#in-documents)): - **Registered, not met:** at most 1 % of the paths that go without the check are more than 5 % off. It was 3 of 408 above (0.7 %), 5 of 454 and 6 of 379 in the reviews, by up to 8 %: 14 of 1,241 (1.1 %). The check would have told 3 of the 14. From two plastic steps on it was 12 of 677 above (1.8 %).
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Too few load factors on a plastic path: not established: "at most 1 % of the paths that go without the check are more than 5 % off"
- **Item** ([In documents](../packages/galerkin/plastic_steps.md#in-documents)): - **Registered, not met:** at least 95 % of the checked paths more than 10 % off are told. There was none above; in the reviews 39 of 43 were told (91 %), and the four others were 10 to 11 % off.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Too few load factors on a plastic path: not established: "at least 95 % of the checked paths more than 10 % off are told"

### [plasticity3d.md](../packages/galerkin/plasticity3d.md)

- **Item** ([Residuals that stall at rounding](../packages/galerkin/plasticity3d.md#residuals-that-stall-at-rounding)): Registered: An actual error above 1e-12 is at most 10 times the estimate; Result: **registered, not met**: 8 answers, 1.5e-12 to 1.6e-11 off (up to 1.0e-10 in the review), had smaller estimates
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D J2 (von Mises) plasticity: not established: "An actual error above 1e-12 is at most 10 times the estimate"
- **Item** ([Residuals that stall at rounding](../packages/galerkin/plasticity3d.md#residuals-that-stall-at-rounding)): Registered: Forces with a random part of 1e-6 of the loads are refused; Result: **registered, not met** in slender bars: refused at 20 thicknesses; at 300 and 1000 the rounding is larger than that part, and the accepted answers were at most 4e-8 off
  - **Cause:** "at 300 and 1000 the rounding is larger than that part"
  - **Next action:** not documented
  - **Impact:** 3D J2 (von Mises) plasticity: not established: "Forces with a random part of 1e-6 of the loads are refused"
- **Item** ([Validation](../packages/galerkin/plasticity3d.md#validation)): Q2; Check: Hill's pressurised thick sphere, a = 0.1 m, b = 0.2 m, perfect plasticity, pressures for plastic radii 1.2a and 1.5a; mean radial displacement of the inner and outer surfaces; Criterion: at n = 16: P1 ≤ 1e-2, P2 ≤ 2e-3; falling with n = 4, 8, 16; Measured: at n = 16: P1 1.2e-2 to 3.0e-2, P2 5.1e-3 to 6.0e-3; u(a) at the higher pressure P1 0.19, 0.083, 0.030 and P2 0.070, 0.020, 0.0055 for n = 4, 8, 16 (every error falls); **registered, not met** (bound at n = 16); falling: met
  - **Cause:** "The registered bounds did not allow for the faceted surface"
  - **Next action:** "follow-up criteria C1–C5, registered before the curved geometry existed"
  - **Impact:** 3D J2 (von Mises) plasticity: not established: "Q2; Check: Hill's pressurised thick sphere, a = 0.1 m, b = 0.2 m, perfect plasticity, pressures for plastic radii 1.2a and 1.5a; mean radial displacement of the inner and outer surfaces; Criterion: at n = 16: P1 ≤ 1e-2, P2 ≤ 2e-3"
- **Item** ([Validation](../packages/galerkin/plasticity3d.md#validation)): Q3c; Check: Newton on the sphere, n = 8: pairs with e_k ≤ 1e-3, e_(k+1) ≥ 1e-10; Criterion: ≥ 90 % with ln-ratio ≥ 1.8, at least 10 pairs; Measured: every pair ≥ 1.88, but 5 (P1) and 6 (P2) pairs; **registered, not met** (count)
  - **Cause:** "Newton usually jumps from above 1e-3 to below 1e-10 in one update, so the registered window holds only 5 and 6 pairs."
  - **Next action:** "A test checks the ratio clause on n = 4."
  - **Impact:** 3D J2 (von Mises) plasticity: not established: "Q3c; Check: Newton on the sphere, n = 8: pairs with e_k ≤ 1e-3, e_(k+1) ≥ 1e-10; Criterion: ≥ 90 % with ln-ratio ≥ 1.8, at least 10 pairs"
- **Item** ([Validation](../packages/galerkin/plasticity3d.md#validation)): A4; Check: the tests catch five altered rules (cap removed, cap without the plastic term, cap from the iterate's plastic strain, rounding clause removed, floor without the elastic force); Criterion: each caught; Measured: four caught; **the cap without the plastic term is not caught**: on the registered path (0 → 2 → 0 → 1 eps_y) the residual is 0.19 of that smaller floor; **registered, not met** (one of five)
  - **Cause:** "on the registered path (0 → 2 → 0 → 1 eps_y) the residual is 0.19 of that smaller floor"
  - **Next action:** not documented
  - **Impact:** 3D J2 (von Mises) plasticity: not established: "the cap without the plastic term is not caught"

### [plate_shell_buckling.md](../packages/galerkin/plate_shell_buckling.md)

- **Item** ([Validation](../packages/galerkin/plate_shell_buckling.md#validation)): Case: B3 the two signs of the shear; Reference: each other; Criterion: 1e-9; Result: **registered, not met: 0.12 to 0.15 at n = 16.** `rectangle_mesh` has one diagonal direction, so the two are different discrete problems (0.9 % at n = 64). Post hoc, with alternating diagonals: 2e-12
  - **Cause:** "`rectangle_mesh` has one diagonal direction, so the two are different discrete problems (0.9 % at n = 64)."
  - **Next action:** not documented
  - **Impact:** Linear buckling of plates and shells: not established: "B3 the two signs of the shear; Reference: each other; Criterion: 1e-9"
- **Item** ([Validation](../packages/galerkin/plate_shell_buckling.md#validation)): Case: B7 same, h/a = 0.01; Reference: same; Criterion: same; Result: **registered, not met: 4.2e-3**, order 1.93. Post hoc: 1e-3 at n = 128, so the mesh is the cause
  - **Cause:** "Post hoc: 1e-3 at n = 128, so the mesh is the cause"
  - **Next action:** not documented
  - **Impact:** Linear buckling of plates and shells: not established: "B7 same, h/a = 0.01"
- **Item** ([Validation](../packages/galerkin/plate_shell_buckling.md#validation)): Case: B8 rigid rotation under a self-balanced prestress; Reference: K_σ r = 0; Criterion: 1e-10; Result: **registered, not met: 5e-4** on an unsymmetric laminate, whose prestress has transverse shear forces Q₀ that K_σ leaves out (an independent review derived this: the remainder equals the Q₀ term within 1.8 %, and refining does not remove it). Post hoc, a flat sheet without Q₀: 7e-5, 5e-6, 3e-7 at n = 8, 16, 32, in proportion to the drilling penalty (8e-11 at 1e-6 of it): the static solution balances N₀ together with that penalty
  - **Cause:** "whose prestress has transverse shear forces Q₀ that K_σ leaves out"
  - **Next action:** not documented
  - **Impact:** Linear buckling of plates and shells: not established: "B8 rigid rotation under a self-balanced prestress; Reference: K_σ r = 0; Criterion: 1e-10"

### [plate_shell_modes.md](../packages/galerkin/plate_shell_modes.md)

- **Item** ([Validation](../packages/galerkin/plate_shell_modes.md#validation)): Case: M4 [0/90/90/0], h/a = 0.01; Reference: same; Criterion: same; Result: **registered, not met: 8.4e-3**, order 1.85: the mode with two half waves along the outer fibres. Post hoc: 2e-3 at n = 128, so the mesh is the cause
  - **Cause:** "Post hoc: 2e-3 at n = 128, so the mesh is the cause"
  - **Next action:** not documented
  - **Impact:** Natural frequencies of plates and shells: not established: "M4 [0/90/90/0], h/a = 0.01"
- **Item** ([Validation](../packages/galerkin/plate_shell_modes.md#validation)): Case: M4 [0/90] and [0/90/90/0], h/a = 0.1; Reference: same; Criterion: same; Result: **registered, not met: 0.25 and 0.37.** The reference had left out the in-plane shear modes u_x(y) and u_y(x). Post hoc, with them: 8.0e-4 and 9.8e-4, order 1.92 and 1.97
  - **Cause:** "The reference had left out the in-plane shear modes u_x(y) and u_y(x)."
  - **Next action:** not documented
  - **Impact:** Natural frequencies of plates and shells: not established: "M4 [0/90] and [0/90/90/0], h/a = 0.1"
- **Item** ([Validation](../packages/galerkin/plate_shell_modes.md#validation)): Case: M6 same, L/R = 1, h/R = 0.02; Reference: same; Criterion: 1e-2 at 32 × 32, order ≥ 1.8; Result: **registered, not met: 2.4e-2**, order 1.91: twelve waves around the circumference. Post hoc: 4e-3 at 32 × 64, so the mesh is the cause
  - **Cause:** "Post hoc: 4e-3 at 32 × 64, so the mesh is the cause"
  - **Next action:** not documented
  - **Impact:** Natural frequencies of plates and shells: not established: "M6 same, L/R = 1, h/R = 0.02; Reference: same; Criterion: 1e-2 at 32 × 32, order ≥ 1.8"
- **Item** ([Validation](../packages/galerkin/plate_shell_modes.md#validation)): Case: M8 (similar seen) closed cylinder, h/R = 0.05, 16 × 64, twelve modes, axial motion held at one vertex; Reference: Navier solution, cosine and sine pairs; Criterion: 1.2e-2, pairs equal within 1e-3; Result: **registered, not met: 0.37 and 0.59.** The held vertex is a support (above): it adds a sliding mode, which shifts the order. Post hoc, held on the middle ring, eight modes with odd half waves: 5.5e-3 and 2e-13
  - **Cause:** "The held vertex is a support (above): it adds a sliding mode, which shifts the order."
  - **Next action:** not documented
  - **Impact:** Natural frequencies of plates and shells: not established: "M8 (similar seen) closed cylinder, h/R = 0.05, 16 × 64, twelve modes, axial motion held at one vertex"
- **Item** ([Validation](../packages/galerkin/plate_shell_modes.md#validation)): Case: M11 one-ply laminate, flat shell and turned flat shell against the plate, h/a = 0.1 and 0.001; Reference: each other; Criterion: 1e-9 and 1e-6; Result: laminate and all of h/a = 0.001 met (1.7e-8); **registered, not met: 0.15 for the shells at h/a = 0.1**, whose in-plane modes shifted the order. Post hoc, bending modes only: 3.2e-12
  - **Cause:** "whose in-plane modes shifted the order."
  - **Next action:** not documented
  - **Impact:** Natural frequencies of plates and shells: not established: "registered, not met: 0.15 for the shells at h/a = 0.1"
- **Item** ([Validation](../packages/galerkin/plate_shell_modes.md#validation)): Case: T2 the same with 48 other shapes and an earlier version of the method; Reference: same; Criterion: same; Result: **registered, not met: 30 of 768 solves refused**, four of them by an unnamed error, now a named one; no wrong value (three could not be judged, their reference had not settled). The method was changed (when the iteration stops, how the count is trusted) and judged on the new shapes of T1. Two of the refusals remain, those of the twisted strip above
  - **Cause:** not documented
  - **Next action:** "The method was changed (when the iteration stops, how the count is trusted) and judged on the new shapes of T1"
  - **Impact:** Natural frequencies of plates and shells: not established: "30 of 768 solves refused"
- **Item** ([Validation](../packages/galerkin/plate_shell_modes.md#validation)): Case: T3 mode shapes of T1 on the coarser meshes, 576 solves, separate modes up to sign, close ones as a space; Reference: same; Criterion: 1e-5; Result: **registered, not met: 1.9e-5** in one solve, by the plain solve, which was not changed; 4.6e-9 through the strains. Post hoc, since answers with an estimate above 1e-8 are solved again: 5.7e-7 in all 576, and the values of T1 within 9.9e-9
  - **Cause:** "by the plain solve, which was not changed"
  - **Next action:** "answers with an estimate above 1e-8 are solved again"
  - **Impact:** Natural frequencies of plates and shells: not established: "1.9e-5"

### [poroelasticity.md](../packages/galerkin/poroelasticity.md)

- **Item** ([Validation](../packages/galerkin/poroelasticity.md#validation)): Gate: B6; Check: fluid and force balances, every step, on T, M, the manufactured runs and SK; Bound: ≤ 1e-10 of the step's own absolute sum (registered); Measured: under the registered normalization T3's drained steps read 1.0 (every term at rounding): **registered, not met** for those steps, met everywhere else; with the run-wide normalization of `fluid_balance_residual`, chosen after this result (post hoc), all within the bound
  - **Cause:** "every term at rounding"
  - **Next action:** not documented
  - **Impact:** 2D quasi-static poroelasticity (Biot), plane strain: not established: "T3's drained steps read 1.0"
- **Item** ([Validation](../packages/galerkin/poroelasticity.md#validation)): - I2 the `alpha p` sign flipped, required to fail T1 or M1 by ≥ 10×: **registered, not met** (no factor measurable; caught by refusal: both T1 and M1 refuse the first step as singular).
  - **Cause:** "refuse the first step as singular"
  - **Next action:** not documented
  - **Impact:** 2D quasi-static poroelasticity (Biot), plane strain: not established: "no factor measurable"

### [public_benchmarks.md](../packages/galerkin/public_benchmarks.md)

- **Item** ([NAFEMS LE10: thick plate under pressure (3D)](../packages/galerkin/public_benchmarks.md#nafems-le10-thick-plate-under-pressure-3d)): Criterion: LE10-b; Registered: Richardson value (n = 2, 4, 8) within 1 % of −5.38; Measured: −5.562 MPa (3.4 %), order 0.51; Verdict: **registered, not met**
  - **Cause:** "The applied traction jumps there, so the stress near the edge need not be smooth, and the value at the edge itself converges slowly or not at all."
  - **Next action:** not documented
  - **Impact:** Public-reference benchmarks and a measured case: not established: "Richardson value (n = 2, 4, 8) within 1 % of −5.38"
- **Item** ([NAFEMS LE10: thick plate under pressure (3D)](../packages/galerkin/public_benchmarks.md#nafems-le10-thick-plate-under-pressure-3d)): Criterion: LE10-c; Registered: \|σ(8) − σ(4)\| ≤ 0.6 \|σ(4) − σ(2)\|; Measured: 0.1030 > 0.0881 MPa (ratio 0.70); Verdict: **registered, not met**
  - **Cause:** "The applied traction jumps there, so the stress near the edge need not be smooth, and the value at the edge itself converges slowly or not at all."
  - **Next action:** not documented
  - **Impact:** Public-reference benchmarks and a measured case: not established: "\|σ(8) − σ(4)\| ≤ 0.6 \|σ(4) − σ(2)\|"
- **Item** ([Schäfer–Turek 3D-1Z: steady flow past a cylinder in a square channel at Re = 20](../packages/galerkin/public_benchmarks.md#schäferturek-3d-1z-steady-flow-past-a-cylinder-in-a-square-channel-at-re--20)): Criterion: ST3-b; Registered: c_L in [0.008, 0.010]; Measured (m = 8): 0.0167; Verdict: **registered, not met**
  - **Cause:** "the tetrahedral split is not symmetric about the mid-plane z = 0.205, while the flow is"
  - **Next action:** not documented
  - **Impact:** Public-reference benchmarks and a measured case: not established: "Criterion: ST3-b; Registered: c_L in [0.008, 0.010]"

### [radiation3d.md](../packages/galerkin/radiation3d.md)

- **Item** ([Validation](../packages/galerkin/radiation3d.md#validation)): Id: B1; Criterion: D, g(L) = \|P_in − P_rad\|/P_rad: max(g(1.4), g(1.8)) ≤ 0.5 max(g(0.6), g(0.8)); Gate: as stated; Result: **B1 registered, not met (2026-12-18)**: 0.0435 > 0.0370; printed, not asserted
  - **Cause:** "g is the reflection of the first-order condition, whose phase at the source turns with the round trip kL."
  - **Next action:** "a boundary-distance criterion for the first-order condition samples L over at least one wavelength and bounds the envelope; the reflection itself is measured with the layer (P1)."
  - **Impact:** Radiated fields in 3D: far field, radiated power and the field at a distance: not established: "max(g(1.4), g(1.8)) ≤ 0.5 max(g(0.6), g(0.8))"
- **Item** ([Validation](../packages/galerkin/radiation3d.md#validation)): - **B1 registered, not met (2026-12-18):** max(g(1.4), g(1.8)) = 0.0435 > 0.5·max(g(0.6), g(0.8)) = 0.0370, with g = 0.0307, 0.0741, 0.0435 and 0.0243 at L = 0.6, 0.8, 1.4 and 1.8 m. The test prints the registered inequality and does not assert it; the verdict is recorded as not met, not relaxed. It asserts the four measured g values instead, as a post hoc pin of the measured values, not the B1 gate (relative tolerance 1e-6, six orders above the rounding differences between BLAS kernels).
  - **Cause:** "g is the reflection of the first-order condition, whose phase at the source turns with the round trip kL."
  - **Next action:** "a boundary-distance criterion for the first-order condition samples L over at least one wavelength and bounds the envelope; the reflection itself is measured with the layer (P1)."
  - **Impact:** Radiated fields in 3D: far field, radiated power and the field at a distance: not established: "max(g(1.4), g(1.8)) = 0.0435 > 0.5·max(g(0.6), g(0.8)) = 0.0370"
- **Item** ([Validation](../packages/galerkin/radiation3d.md#validation)): - g follows the phase of the first-order boundary reflection at the source, not a monotone decay. Its envelope falls but it oscillates, so the registered 2:1 form was not met.
  - **Cause:** "g is the reflection of the first-order condition, whose phase at the source turns with the round trip kL."
  - **Next action:** "a boundary-distance criterion for the first-order condition samples L over at least one wavelength and bounds the envelope; the reflection itself is measured with the layer (P1)."
  - **Impact:** Radiated fields in 3D: far field, radiated power and the field at a distance: not established: "the registered 2:1 form was not met"
- **Item** ([Perfectly matched layer](../packages/galerkin/radiation3d.md#perfectly-matched-layer)): Id: P2; Criterion: spread (max − min)/mean of P_in over L = 0.6, 0.8, 1.0 m; Gate: ≤ 5e-3; Result: **P2 registered, not met (2026-12-19)**: 2.17e-2
  - **Cause:** "The source's own discretization is ruled out as the cause of the spread."
  - **Next action:** "the spread at 0.05 m cells over L = 0.6, 0.8 and 1.0 m, which needs more than 12 GB with the direct solve."
  - **Impact:** Radiated fields in 3D: far field, radiated power and the field at a distance: not established: "spread (max − min)/mean of P_in over L = 0.6, 0.8, 1.0 m; Gate: ≤ 5e-3"
- **Item** ([Perfectly matched layer](../packages/galerkin/radiation3d.md#perfectly-matched-layer)): Id: M1p; Criterion: case M in a box with inner half side h = 0.45 m and the layer: e; Gate: ≤ 3.46e-2; Result: **M1p registered, not met (2026-12-19)**: 7.72e-2
  - **Cause:** "both the layer and the sphere mesh contribute."
  - **Next action:** "a layer of 0.7 m with a finer sphere mesh, judged against a gate set from the sphere mesh's own convergence, not from one first-order point."
  - **Impact:** Radiated fields in 3D: far field, radiated power and the field at a distance: not established: "case M in a box with inner half side h = 0.45 m and the layer: e; Gate: ≤ 3.46e-2"
- **Item** ([Perfectly matched layer](../packages/galerkin/radiation3d.md#perfectly-matched-layer)): Id: M2p; Criterion: σ_sca error, h = 0.45 m; Gate: ≤ 3.20e-2; Result: **M2p registered, not met**: 1.43e-1
  - **Cause:** "both the layer and the sphere mesh contribute."
  - **Next action:** "a layer of 0.7 m with a finer sphere mesh, judged against a gate set from the sphere mesh's own convergence, not from one first-order point."
  - **Impact:** Radiated fields in 3D: far field, radiated power and the field at a distance: not established: "σ_sca error, h = 0.45 m; Gate: ≤ 3.20e-2"
- **Item** ([Perfectly matched layer](../packages/galerkin/radiation3d.md#perfectly-matched-layer)): Id: M3p; Criterion: h = 0.6 m: e; σ_sca error; Gate: ≤ 3.46e-2; ≤ 3.20e-2; Result: **M3p registered, not met**: 6.75e-2; 5.64e-2
  - **Cause:** "both the layer and the sphere mesh contribute."
  - **Next action:** "a layer of 0.7 m with a finer sphere mesh, judged against a gate set from the sphere mesh's own convergence, not from one first-order point."
  - **Impact:** Radiated fields in 3D: far field, radiated power and the field at a distance: not established: "h = 0.6 m: e; σ_sca error; Gate: ≤ 3.46e-2; ≤ 3.20e-2"

### [rans.md](../packages/galerkin/rans.md)

- **Item** ([Step control and linear solves in the units of each block (2026-12-22)](../packages/galerkin/rans.md#step-control-and-linear-solves-in-the-units-of-each-block-2026-12-22)): Check: U2; Case: L × 1e-3; Registered: as above; Measured (default kernel): 23 steps; velocity 1.56e-8, ν̃ 7.6e-8; Verdict: registered, not met
  - **Cause:** "a decimal unit change perturbs the rounding of the iteration"
  - **Next action:** not documented
  - **Impact:** 2D RANS with the Spalart–Allmaras model: not established: "L × 1e-3"
- **Item** ([Step control and linear solves in the units of each block (2026-12-22)](../packages/galerkin/rans.md#step-control-and-linear-solves-in-the-units-of-each-block-2026-12-22)): Check: U2; Case: L × 1e3; Registered: as above; Measured (default kernel): 23 steps; velocity 1.54e-8, ν̃ 7.5e-8; Verdict: registered, not met
  - **Cause:** "a decimal unit change perturbs the rounding of the iteration"
  - **Next action:** not documented
  - **Impact:** 2D RANS with the Spalart–Allmaras model: not established: "L × 1e3"
- **Item** ([Step control and linear solves in the units of each block (2026-12-22)](../packages/galerkin/rans.md#step-control-and-linear-solves-in-the-units-of-each-block-2026-12-22)): Check: U2; Case: T × 1e-3; Registered: as above; Measured (default kernel): 24 steps; velocity 1.52e-8, ν̃ 7.4e-8; Verdict: registered, not met
  - **Cause:** "a decimal unit change perturbs the rounding of the iteration"
  - **Next action:** not documented
  - **Impact:** 2D RANS with the Spalart–Allmaras model: not established: "T × 1e-3"
- **Item** ([Step control and linear solves in the units of each block (2026-12-22)](../packages/galerkin/rans.md#step-control-and-linear-solves-in-the-units-of-each-block-2026-12-22)): Check: U2; Case: T × 1e3; Registered: as above; Measured (default kernel): 22 steps; velocity 1.39e-8, ν̃ 6.7e-8; Verdict: registered, not met
  - **Cause:** "a decimal unit change perturbs the rounding of the iteration"
  - **Next action:** not documented
  - **Impact:** 2D RANS with the Spalart–Allmaras model: not established: "T × 1e3"
- **Item** ([Second stage (2026-12-21)](../packages/galerkin/rans.md#second-stage-2026-12-21)): Check: V4, MS1 (Eça et al. 2007, Re = 1e6, n × 2n cells stretched to the wall y = 0, n = 8, 16, 32): L2 orders; Registered: u, v, ν̃ ≥ 2.0; errors fall; Measured: n = 16 does not converge from ν̃ = 0 (residual 0.46 after 400 steps); n = 8 converges; Verdict: registered, not met
  - **Cause:** "Neither registered signature (a second solution far from the exact one, or a stall above 1e-3) appears, so the cause is not decided beyond too few steps."
  - **Next action:** "Mesh sequencing, with V4 and V5 judged again under a new registration."
  - **Impact:** 2D RANS with the Spalart–Allmaras model: not established: "u, v, ν̃ ≥ 2.0; errors fall"
- **Item** ([Second stage (2026-12-21)](../packages/galerkin/rans.md#second-stage-2026-12-21)): Check: V5, MS1 wall drag on n = 32 against 16 ln 2 ν/√π = 6.2571e-6; Registered: within 1 %; its error falls; Measured: no converged n = 16 and n = 32 solutions; n = 8: 6.572e-6; Verdict: registered, not met
  - **Cause:** "Neither registered signature (a second solution far from the exact one, or a stall above 1e-3) appears, so the cause is not decided beyond too few steps."
  - **Next action:** "Mesh sequencing, with V4 and V5 judged again under a new registration."
  - **Impact:** 2D RANS with the Spalart–Allmaras model: not established: "within 1 %; its error falls"
- **Item** ([Second stage (2026-12-21)](../packages/galerkin/rans.md#second-stage-2026-12-21)): Check: T1, c_f against Coles–Fernholz at the computed Re_θ, M3; Registered: within 5 % at x = 0.5, 0.97, 1.5, 1.9; Measured: +16.8, +16.9, +13.2, +14.0 % (each one point on a ±3 % sawtooth, post hoc below); Verdict: registered, not met
  - **Cause:** "The post hoc diagnosis above (θ over the whole height) is unchanged, and the study claims no other cause."
  - **Next action:** "The next action for the plate is a finer mesh level and a corrected θ, registered again."
  - **Impact:** 2D RANS with the Spalart–Allmaras model: not established: "within 5 % at x = 0.5, 0.97, 1.5, 1.9"
- **Item** ([Second stage (2026-12-21)](../packages/galerkin/rans.md#second-stage-2026-12-21)): Check: T2, dθ/dx against c_f/2, M3; Registered: within 3 % at x = 0.5, 0.97, 1.5; Measured: +67, +179, +52 %; Verdict: registered, not met
  - **Cause:** "T2's registered value is dominated by the noise of the slope of θ at x = 1.5."
  - **Next action:** "The next action for the plate is a finer mesh level and a corrected θ, registered again."
  - **Impact:** 2D RANS with the Spalart–Allmaras model: not established: "within 3 % at x = 0.5, 0.97, 1.5"
- **Item** ([Second stage (2026-12-21)](../packages/galerkin/rans.md#second-stage-2026-12-21)): Check: T4, c_f(0.97) on M1, M2, M3; Registered: differences fall; \|M3 − M2\| ≤ 2 %; Measured: 2.677e-3, 2.720e-3, 2.795e-3: differences 4.3e-5 then 7.4e-5; 2.66 % (M3 one point on a ±3 % sawtooth, post hoc below); Verdict: registered, not met
  - **Cause:** "The cause of the failed T4 is that c_f still rises from M2 to M3."
  - **Next action:** "The next action for the plate is a finer mesh level and a corrected θ, registered again."
  - **Impact:** 2D RANS with the Spalart–Allmaras model: not established: "differences fall; \|M3 − M2\| ≤ 2 %"
- **Item** ([Second stage (2026-12-21)](../packages/galerkin/rans.md#second-stage-2026-12-21)): **Backward-facing step (registered, not attempted).** The registration made the separated Driver–Seegmiller step (reattachment length within 5 % of the SA reference 6.02 of Rumsey and Thomas, NASA 2008, and four further checks) conditional on N1 and T4 being met on the flat plate. T4 is not met, so the step was not run: registered, not met (gate).
  - **Cause:** "T4 is not met, so the step was not run: registered, not met (gate)."
  - **Next action:** "The next action for the plate is a finer mesh level and a corrected θ, registered again."
  - **Impact:** 2D RANS with the Spalart–Allmaras model: not established: "reattachment length within 5 % of the SA reference 6.02 of Rumsey and Thomas, NASA 2008, and four further checks"
- **Item** ([First stage (2026-12-20)](../packages/galerkin/rans.md#first-stage-2026-12-20)): Check: V1a, ν̃ = ν (19 + cos πx sin(πy + 0.3)) > 0, limiter and cap of r inactive; Registered: u, v, ν̃ ≥ 2.7; p ≥ 1.8; errors fall; Registered τ (first run): u 2.59, v 2.59, ν̃ 3.11, p 2.55; Amended τ: u 2.96, v 3.02, ν̃ 3.37, p 2.65; Verdict: met (amended τ); registered τ: u, v not met
  - **Cause:** "The low u and v orders come from the isotropic viscous length alone; the missing reaction term changes no order in the third digit."
  - **Next action:** "The verification rows were run with both forms and both are listed; the verdicts use the amended form."
  - **Impact:** 2D RANS with the Spalart–Allmaras model: not established: "u, v, ν̃ ≥ 2.7; p ≥ 1.8; errors fall"
- **Item** ([First stage (2026-12-20)](../packages/galerkin/rans.md#first-stage-2026-12-20)): Check: N1, every turbulent plate solve converges; Registered: normalized residual ≤ 1e-8 on M1–M3; Measured (amended τ): M1: 77 steps, 9.0e-9. M2: converges, but to reversed near-wall flow (u down to −0.04 to −0.06 next to the wall, c_f < 0 near x = 0.7–0.95). M3: not run; Verdict: registered, not met
  - **Cause:** "The M2 backflow was therefore caused by the missing penalty, and the first stage's proposed anisotropic SUPG is not needed for it."
  - **Next action:** "These checks were judged again by the second stage, above."
  - **Impact:** 2D RANS with the Spalart–Allmaras model: not established: "normalized residual ≤ 1e-8 on M1–M3"
- **Item** ([First stage (2026-12-20)](../packages/galerkin/rans.md#first-stage-2026-12-20)): Check: T1, c_f against Coles–Fernholz at the computed Re_θ, M3; Registered: within 5 % at x = 0.5, 0.97, 1.5, 1.9; Measured (amended τ): no valid M3 solution; Verdict: registered, not met
  - **Cause:** "The M2 backflow was therefore caused by the missing penalty, and the first stage's proposed anisotropic SUPG is not needed for it."
  - **Next action:** "These checks were judged again by the second stage, above."
  - **Impact:** 2D RANS with the Spalart–Allmaras model: not established: "within 5 % at x = 0.5, 0.97, 1.5, 1.9"
- **Item** ([First stage (2026-12-20)](../packages/galerkin/rans.md#first-stage-2026-12-20)): Check: T2, momentum integral dθ/dx against c_f/2, M3; Registered: within 3 % at x = 0.5, 0.97, 1.5; Measured (amended τ): no valid M3 solution; Verdict: registered, not met
  - **Cause:** "The M2 backflow was therefore caused by the missing penalty, and the first stage's proposed anisotropic SUPG is not needed for it."
  - **Next action:** "These checks were judged again by the second stage, above."
  - **Impact:** 2D RANS with the Spalart–Allmaras model: not established: "within 3 % at x = 0.5, 0.97, 1.5"
- **Item** ([First stage (2026-12-20)](../packages/galerkin/rans.md#first-stage-2026-12-20)): Check: T3a, viscous sublayer y⁺ ≤ 2, M3 (registered T3); Registered: \|u⁺/y⁺ − 1\| ≤ 2 % at x = 0.97; Measured (amended τ): no valid M3 solution; Verdict: registered, not met
  - **Cause:** "The M2 backflow was therefore caused by the missing penalty, and the first stage's proposed anisotropic SUPG is not needed for it."
  - **Next action:** "These checks were judged again by the second stage, above."
  - **Impact:** 2D RANS with the Spalart–Allmaras model: not established: "\|u⁺/y⁺ − 1\| ≤ 2 % at x = 0.97"
- **Item** ([First stage (2026-12-20)](../packages/galerkin/rans.md#first-stage-2026-12-20)): Check: T3b, log layer 50 ≤ y⁺ ≤ 300, M3 (registered T3); Registered: u⁺ against (1/0.41) ln y⁺ + 5.0 within 4 %; Measured (amended τ): no valid M3 solution; Verdict: registered, not met
  - **Cause:** "The M2 backflow was therefore caused by the missing penalty, and the first stage's proposed anisotropic SUPG is not needed for it."
  - **Next action:** "These checks were judged again by the second stage, above."
  - **Impact:** 2D RANS with the Spalart–Allmaras model: not established: "u⁺ against (1/0.41) ln y⁺ + 5.0 within 4 %"
- **Item** ([First stage (2026-12-20)](../packages/galerkin/rans.md#first-stage-2026-12-20)): Check: T4, c_f(0.97) on M1, M2, M3; Registered: differences fall; \|c_f(M3) − c_f(M2)\| ≤ 2 %; Measured (amended τ): M1 2.677e-3; M2 reversed flow; M3 not run; Verdict: registered, not met
  - **Cause:** "The M2 backflow was therefore caused by the missing penalty, and the first stage's proposed anisotropic SUPG is not needed for it."
  - **Next action:** "These checks were judged again by the second stage, above."
  - **Impact:** 2D RANS with the Spalart–Allmaras model: not established: "differences fall; \|c_f(M3) − c_f(M2)\| ≤ 2 %"
- **Item** ([First stage (2026-12-20)](../packages/galerkin/rans.md#first-stage-2026-12-20)): Check: T5, peak of ν_t/ν at x = 0.97, M3; Registered: between 0.1 and 0.9 δ99; Measured (amended τ): no valid M3 solution (M1: 0.38 δ99, reported only); Verdict: registered, not met
  - **Cause:** "The M2 backflow was therefore caused by the missing penalty, and the first stage's proposed anisotropic SUPG is not needed for it."
  - **Next action:** "These checks were judged again by the second stage, above."
  - **Impact:** 2D RANS with the Spalart–Allmaras model: not established: "between 0.1 and 0.9 δ99"

### [rans_sst.md](../packages/galerkin/rans_sst.md)

- **Item** ([Validation](../packages/galerkin/rans_sst.md#validation)): Check: C1 and C2, channel strip open at both ends, Re_τ 1000 and 5200, n = 64: bulk and centre velocity and largest k against 1D; Registered bound: 0.3 %; Measured: Re_τ 1000: +0.65 % or +2.20 % by the direction of the diagonals; Re_τ 5200: n = 16 did not converge; Verdict: registered, not met
  - **Cause:** "the registered strip gives no profile where the flow enters, so its answer is not determined"
  - **Next action:** "no further step is planned"
  - **Impact:** 2D RANS with the k-omega SST model: not established: "channel strip open at both ends"
- **Item** ([Validation](../packages/galerkin/rans_sst.md#validation)): Check: U2, P1 in units × 10^±3; Registered bound: same steps; 1e-8; Measured: mass within 7.6e-9 in 56 steps; length and time up to 3.0e-6 in 56 to 65 steps for 56 (with the step control before the last supplement); Verdict: registered, not met
  - **Cause:** "the iteration takes another path in units that"
  - **Next action:** "Next step: register P1 with a residual of 1e-11"
  - **Impact:** 2D RANS with the k-omega SST model: not established: "P1 in units × 10^±3"
- **Item** ([Validation](../packages/galerkin/rans_sst.md#validation)): Check: T6, P3: no negative c_f; smallest k over the largest; Registered bound: ≥ −1e-3; Measured: no negative c_f; −6.4e-3 at the outer edge of the layer (P1 −0.13, P2 −1.2e-2); Verdict: registered, not met
  - **Cause:** "the P2 field of k undershoots at the sharp outer edge of the layer"
  - **Next action:** "Next step: register a transport scheme for k that keeps it positive"
  - **Impact:** 2D RANS with the k-omega SST model: not established: "smallest k over the largest"
- **Item** ([Limits](../packages/galerkin/rans_sst.md#limits)): - The backward-facing step was registered behind a gate (N1, T1 and T4 on the plate). The gate is open. Of the three registered meshes the two coarser ones converge, with the reattachment at 6.66 H and 6.54 H. The finest does not converge to 1e-8: the iteration stops in the thin cells level with the top of the step. **The step's criteria (reattachment within 5 % on the finest mesh, last change at most 2 %) are therefore registered, not met**, and nothing is claimed for that flow. No further step is planned.
  - **Cause:** "the iteration stops in the thin cells level with the top of the step"
  - **Next action:** "No further step is planned"
  - **Impact:** 2D RANS with the k-omega SST model: not established: "reattachment within 5 % on the finest mesh"

### [ray_tracing.md](../packages/galerkin/ray_tracing.md)

- **Item** ([Limitations](../packages/galerkin/ray_tracing.md#limitations)): - With an index linear on each tetrahedron the gradient is constant there, which limits the accuracy to that of the mesh. With 4, 8 and 16 cells across a graded rod rays ended 137, 50 and 6 % of their amplitude off after 1.3 periods. A `RuntimeWarning` says when the gradient varies by more than 8 % within a tetrahedron. In 60 random rods it passed none more than 10 % off. **Registered criterion not met:** at most 10 % of the rods whose rays are right within 3 % were to be warned about; 9 of 13 are, because short rods hide a rough gradient. Refine, or give the index as a callable.
  - **Cause:** "short rods hide a rough gradient"
  - **Next action:** "Refine, or give the index as a callable"
  - **Impact:** Ray tracing through 3D regions of given index: not established: "at most 10 % of the rods whose rays are right within 3 % were to be warned about"
- **Item** ([Validation](../packages/galerkin/ray_tracing.md#validation)): Check: G6 layered index: n sin θ kept; Criterion: 1e-11; Measured: rms 3.0e-6 to 5.0e-5 for steps of 0.01 to 0.04 m: registered, not met
  - **Cause:** "because |p| = n holds only to that order"
  - **Next action:** "A shorter step reduces the error; no change of the method is planned"
  - **Impact:** Ray tracing through 3D regions of given index: not established: "G6 layered index: n sin θ kept; Criterion: 1e-11"
- **Item** ([Validation](../packages/galerkin/ray_tracing.md#validation)): G6 is not met as registered. The momentum along the layers is kept to 3.3e-16, but the direction and the index at the end of a ray give n sin θ only to the second order of the step, because |p| = n holds only to that order. The order measured on 60 rays is 1.94 to 2.09. A shorter step reduces the error; no change of the method is planned.
  - **Cause:** "because |p| = n holds only to that order"
  - **Next action:** "A shorter step reduces the error; no change of the method is planned"
  - **Impact:** Ray tracing through 3D regions of given index: not established: "the direction and the index at the end of a ray give n sin θ only to the second order of the step"

### [reduced_basis.md](../packages/galerkin/reduced_basis.md)

- **Item** ([Validation](../packages/galerkin/reduced_basis.md#validation)): R5; Case and criterion: pyMOR 2026.2.0 (BSD-2-Clause AND BSD-3-Clause), stored values from a separate process on the R1 operators. (a) POD singular values within 1e-8 for those ≥ 1e-6 of the largest. (b) Same basis: reduced solutions within 1e-10 and bounds within 1e-6. (c) pyMOR's own greedy: N within ±3, and its test error ≤ 1e-4; Result: (a) **registered, not met**: 5.1e-6 (below). (b) 1.4e-15 and 1.2e-7. Pass. (c) N 20 against 20, 1.8e-7. Pass
  - **Cause:** "Its rounding moves a singular value σ_i by about ε (σ₁/σ_i)² relative, which is 2e-6 at σ_i = 1e-5 σ₁."
  - **Next action:** "The test prints it and, post hoc, asserts the values at or above 1e-4 of the largest within 1e-8."
  - **Impact:** Reduced-basis steady heat (parameter sweeps over region conductivity): not established: "(a) POD singular values within 1e-8 for those ≥ 1e-6 of the largest"

### [response_spectrum3d.md](../packages/galerkin/response_spectrum3d.md)

- **Item** ([Validation](../packages/galerkin/response_spectrum3d.md#validation)): - Registered, not met: K-orthogonality of the residual to the included modes, |φᵢᵀ K u_r| ≤ 1e-10 ‖K φᵢ‖ ‖u_r‖. It measures 4.5e-10 (Haswell) and 2.6e-10 (SkylakeX). The residual u_r is the 2.4e-4 part of K⁻¹ M r a₀ that the modes do not cancel. The eigenvector error (eigenpair residuals up to 1.2e-10) is magnified by that cancellation. Against the uncancelled scale ‖K φᵢ‖ ‖K⁻¹ M r a₀‖, the orthogonality is 1.1e-13 at worst, and a post hoc test bounds it at 1e-12.
  - **Cause:** "The eigenvector error (eigenpair residuals up to 1.2e-10) is magnified by that cancellation."
  - **Next action:** "a post hoc test bounds it at 1e-12"
  - **Impact:** Response spectrum analysis of a supported 3D solid: not established: "K-orthogonality of the residual to the included modes"
- **Item** ([Limits](../packages/galerkin/response_spectrum3d.md#limits)): - Not met: the bound of the warning `W-RIGID-MODES`, at most 5 % of the runs that are more than 10 % too small without a word, in that range. It was set for the other samples, where it holds; there it is 51 of 498 (10 %) without the rigid response. No warning was added: the best indicator found spoke in 71 to 91 % of the cases, and no setting removes the difference.
  - **Cause:** "the largest value of a sum of slow and fast modes stands higher above its root mean square than those of the modes"
  - **Next action:** "Where such a part matters, compare with a time history."
  - **Impact:** Response spectrum analysis of a supported 3D solid: not established: "at most 5 % of the runs that are more than 10 % too small without a word, in that range"

### [richards.md](../packages/galerkin/richards.md)

- **Item** ([Validation](../packages/galerkin/richards.md#validation)): Gate: VG2D; Check: 2D Celia-soil box with a flux patch and free drainage, Newton against Picard, both without substeps; Bound: ≤ 1e-6 m; Measured: Picard needed 4 substeps; 0.095 m; Verdict: **registered, not met**
  - **Cause:** "modified Picard alternates between two states, with the patch nodes near +8 m and near −2 m, and does not converge in any number of iterations"
  - **Next action:** "the Picard default stays, and Newton is the option for strong flux into dry soil"
  - **Impact:** 2D variably saturated flow (Richards equation): not established: "Newton against Picard, both without substeps"
- **Item** ([VG2D](../packages/galerkin/richards.md#vg2d)): VG2D is **registered, not met.** On its first step (dt = 300 s, a flux of 0.1 Ks into soil at −2 m) modified Picard alternates between two states, with the patch nodes near +8 m and near −2 m, and does not converge in any number of iterations; the step is halved into 4 substeps, so the two runs no longer solve the same discrete equations, and their heads differ by up to 0.095 m. Newton converges in 5 to 8 iterations per step without substeps. The test prints the verdict and asserts only Newton's substeps; both runs keep M1 and M2 (≤ 1.7e-14). Run again on the engine after amendment 2, the numbers are those of the first run: Picard's first step alternates with the largest patch head at 7.99 m and −2.03 m, and is refused at an iteration limit of 100, 400 and 2000 alike; 4 substeps; 0.0954 m; Newton 5 to 8 iterations; M1 and M2 ≤ 1.7e-14 (first run 1.8e-14). VG2D stays registered, not met. Next action: not registered; the Picard default stays, and Newton is the option for strong flux into dry soil.
  - **Cause:** "modified Picard alternates between two states, with the patch nodes near +8 m and near −2 m, and does not converge in any number of iterations"
  - **Next action:** "the Picard default stays, and Newton is the option for strong flux into dry soil"
  - **Impact:** 2D variably saturated flow (Richards equation): not established: "their heads differ by up to 0.095 m"
- **Item** ([Amendment 2 (after the independent review)](../packages/galerkin/richards.md#amendment-2-after-the-independent-review)): Gate: WF (silence); Check: the front warning on every other transient gate run; Bound: silent (a miss is recorded with `front_resolution`; the threshold 0.5 stays); Measured: silent on the 13 other runs of the default file (largest 0.297, SY and ROT at nz = 25), SYs, the TR4 runs at dt = tau/100 and tau/200 (0.424, 0.493), DRN, DRNs, REST1, REST2, RED and FT1; it fires on the Tracy transient runs TR3 (0.546), TR3s (0.549) and TR4 at dt = tau/400 (the TR3 run); Verdict: **registered, not met**
  - **Cause:** "The cause is the first step: the initial state holds the top nodes at their boundary head over soil at `h_r`"
  - **Next action:** "the threshold 0.5 stays (amendment 2, 14.9)"
  - **Impact:** 2D variably saturated flow (Richards equation): not established: "the front warning on every other transient gate run"
- **Item** ([Amendment 2 (after the independent review)](../packages/galerkin/richards.md#amendment-2-after-the-independent-review)): **WF on the Tracy runs.** The front warning fires on the Tracy transient runs (TR3, TR3s and the TR4 run at dt = tau/400): WF's silence clause is **registered, not met**, with `front_resolution` 0.546 (TR3) and 0.549 (TR3s). The cause is the first step: the initial state holds the top nodes at their boundary head over soil at `h_r`, so the top elements already span 0.632 of the water-content range at index 0, and 0.546 after the first step of tau/400; from the second step on the measure is below 0.5 (0.481, and 0.262 after ten steps). These runs meet TR3 and TR3s. Next action: none registered; the threshold 0.5 stays (amendment 2, 14.9).
  - **Cause:** "The cause is the first step: the initial state holds the top nodes at their boundary head over soil at `h_r`"
  - **Next action:** "the threshold 0.5 stays (amendment 2, 14.9)"
  - **Impact:** 2D variably saturated flow (Richards equation): not established: "WF's silence clause is **registered, not met**"
- **Item** ([Amendment 3 (after the second independent review)](../packages/galerkin/richards.md#amendment-3-after-the-second-independent-review)): Gate: 15.1; Check: the review's infiltration: 2 m column, `h = 0` on top, free drainage, 12 h, Carsel–Parrish loam from −10, −3 and −1 m, silt from −1 m, clay from −3 m, at 20/20, 40/20 and 40/200 cells/steps, default solver; Bound: completes; M1 ≤ 1e-9; no NumPy message; Measured: 14 of 15 complete, M1 ≤ 1e-9 each; clay at 40/200 refused at t = 12521 s (residual 4.2e-9 against 7.7e-16). Since [the near-saturation step](../packages/galerkin/richards.md#the-near-saturation-step) (post hoc): 15 of 15, clay at 40/200 23.72 mm, M1 7.6e-14; Verdict: **registered, not met** (clay 40/200); met post hoc
  - **Cause:** "K falls by about 13 % between `h = 0` and −1e-10 m"
  - **Next action:** "For the clay it is an air-entry form of the law (Vogel et al. 2001), with its own registration"
  - **Impact:** 2D variably saturated flow (Richards equation): not established: "clay at 40/200 refused at t = 12521 s"
- **Item** ([Amendment 3 (after the second independent review)](../packages/galerkin/richards.md#amendment-3-after-the-second-independent-review)): Gate: 15.2 WF3; Check: held out: loam from −10 m, silt from −1 m, clay from −3 m, 5–160 cells; Bound: fires exactly above 5 %; Measured: 9 of 18 wrong under the first rule of 15.1: silt from −1 m missed at +57, +29, +14 and +7 % (its ratio cannot pass about 99); fires within 5 % on loam at 80 and 160 cells and clay at 10–40 cells. Under the exact K: 7 of the 14 completed runs wrong (the same silt and loam runs, and clay at 10 cells); clay at 20–160 cells refused. Since the near-saturation step (post hoc) clay completes at 5–160 cells (+18.9, +2.2, −2.0, −2.0, −1.6, −1.0 %; ratios 1443, 1308, 937, 422, 130, 44): 9 of the 18 runs wrong (the same silt and loam runs, and clay at 10, 20 and 40 cells), none refused; Verdict: **registered, not met**
  - **Cause:** "its ratio cannot pass about 99"
  - **Next action:** "For WF3 and WF the next action is an opt-in check on a refined mesh, registered as amendment 4; the front warning is withdrawn"
  - **Impact:** 2D variably saturated flow (Richards equation): not established: "9 of 18 wrong"
- **Item** ([Amendment 3 (after the second independent review)](../packages/galerkin/richards.md#amendment-3-after-the-second-independent-review)): Gate: WF (silence at nz = 100); Check: amendment 2's WF case under the new measure; Bound: silent; Measured: fires: ratio 4.3e4 (3.9e6 at nz = 10); Verdict: **registered, not met**
  - **Cause:** "K spans many decades, so the ratio stays high even at nz = 100"
  - **Next action:** "For WF3 and WF the next action is an opt-in check on a refined mesh, registered as amendment 4; the front warning is withdrawn"
  - **Impact:** 2D variably saturated flow (Richards equation): not established: "fires: ratio 4.3e4 (3.9e6 at nz = 10)"
- **Item** ([Amendment 3 (after the second independent review)](../packages/galerkin/richards.md#amendment-3-after-the-second-independent-review)): **The floor, then exact K (post hoc).** The registered fix added the rounding of K, over one rounding of `Se`, to the stopping floor. Under it every review case completed, but clay's M1 was 3.2e-6 against 1e-9, so it was replaced. The cause was in the evaluation: `1 − Se^(1/m)` cancelled near saturation, so for `n < 2` the computed K stayed at `Ks` and then jumped by about `eps^m` (5 % for clay). It is now evaluated exactly as `a^n/(1 + a^n)`, and the floor of amendment 2 is unchanged. Under the exact K the clay with `n = 1.09` is refused at some resolutions, because K falls by about 13 % between `h = 0` and −1e-10 m. Every refusal is loud. At 480 steps clay completes at 5, 10, 320 and 640 cells and is refused at 20 to 160. Since [the near-saturation step](../packages/galerkin/richards.md#the-near-saturation-step) (post hoc) it completes at all of them. The front measure of amendment 2 (`front_resolution` above 0.5) is reported, no longer warned on. On the runs of the default file the new measure is at most 22.6 (VG2D), and the Tracy runs that amendment 2 recorded as not met are now silent. On the sand from −100 m of WF, K spans many decades, so the ratio stays high even at nz = 100. For WF3 and WF the next action is an opt-in check on a refined mesh, registered as amendment 4; the front warning is withdrawn. For the clay it is an air-entry form of the law (Vogel et al. 2001), with its own registration.
  - **Cause:** "K falls by about 13 % between `h = 0` and −1e-10 m"
  - **Next action:** "For the clay it is an air-entry form of the law (Vogel et al. 2001), with its own registration"
  - **Impact:** 2D variably saturated flow (Richards equation): not established: "Under the exact K the clay with `n = 1.09` is refused at some resolutions"
- **Item** ([Air entry (`air_entry_head`)](../packages/galerkin/richards.md#air-entry-air_entry_head)): Gate: AE5; Check: `h_s → 0⁻`: `K_air/K − 1` against `S_c^(-l) N(S_c)^(-2) − 1`, decreasing; Bound: 1e-12 relative; Measured: clay within 7e-16 at every `h_s`; Celia within 2.3e-13 at −1e-4 m but 2.2e-11, 1.5e-9, 8.2e-8 and 3.9e-6 at −1e-6 to −1e-12 m; Verdict: **registered, not met** (Celia, `h_s` ≤ −1e-6 m)
  - **Cause:** "carries the rounding of two doubles, about eps over the excess"
  - **Next action:** not documented
  - **Impact:** 2D variably saturated flow (Richards equation): not established: "2.2e-11, 1.5e-9, 8.2e-8 and 3.9e-6"
- **Item** ([The atmospheric boundary and the water level](../packages/galerkin/richards.md#the-atmospheric-boundary-and-the-water-level)): Gate: AE1 (c), registered rung; Check: the order 40 → 80; Bound: ≥ 1.9; Measured: 1.896 (errors 6.339e-4 and 1.703e-4 m); Verdict: **registered, not met**
  - **Cause:** "The order approaches 2 slowly from below (1.795, 1.896, 1.904)"
  - **Next action:** "Amendment 1 kept the threshold 1.9 and moved the gate to the rung 80 → 160 (1.904)"
  - **Impact:** 2D variably saturated flow (Richards equation): not established: "Check: the order 40 → 80; Bound: ≥ 1.9"
- **Item** ([The atmospheric boundary and the water level](../packages/galerkin/richards.md#the-atmospheric-boundary-and-the-water-level)): AE1 (c) is **registered, not met** on its registered rung: the order of the largest error against (G2) between nz = 40 and 80 is 1.896, below the bound 1.9 (errors 6.339e-4 and 1.703e-4 m). The order approaches 2 slowly from below (1.795, 1.896, 1.904). Amendment 1 kept the threshold 1.9 and moved the gate to the rung 80 → 160 (1.904).
  - **Cause:** "The order approaches 2 slowly from below (1.795, 1.896, 1.904)"
  - **Next action:** "Amendment 1 kept the threshold 1.9 and moved the gate to the rung 80 → 160 (1.904)"
  - **Impact:** 2D variably saturated flow (Richards equation): not established: "the order of the largest error against (G2) between nz = 40 and 80 is 1.896, below the bound 1.9"
- **Item** ([The atmospheric boundary and the water level](../packages/galerkin/richards.md#the-atmospheric-boundary-and-the-water-level)): Id: F-A5; Fault: no start-of-step release of limited nodes; Gate: AE4 (e), AE5 (a); Result: **registered, not met**: AE4 (e) and AE5 (a) pass with the fault. In both the limited node gives water at its held head (`R_i < 0`), so the release after convergence frees it in the step's first pass, not kept at `h_crit` as section 9 predicted; only AE5 (b) fails, by 2.9e-11 m against 1e-12
  - **Cause:** "In both the limited node gives water at its held head (`R_i < 0`), so the release after convergence frees it in the step's first pass"
  - **Next action:** not documented
  - **Impact:** 2D variably saturated flow (Richards equation): not established: "AE4 (e) and AE5 (a) pass with the fault"
- **Item** ([The atmospheric boundary and the water level](../packages/galerkin/richards.md#the-atmospheric-boundary-and-the-water-level)): Id: F-A7; Fault: the lower limit without `b_i < 0`; Gate: AE5 (a); Result: **registered, not met**: AE5 passes with the fault (the rain lifts the surface above −150 m in its first iterate); the post-hoc AE5b fails with it (a node limited under rain)
  - **Cause:** "the rain lifts the surface above −150 m in its first iterate"
  - **Next action:** "the post-hoc AE5b fails with it (a node limited under rain)"
  - **Impact:** 2D variably saturated flow (Richards equation): not established: "AE5 passes with the fault"
- **Item** ([The step check](../packages/galerkin/richards.md#the-step-check)): Gate: SC2 false alarms; Bound: at most 20 % of good runs and 5 % of good quantities; Measured: 8 of 47 good runs (17.0 %); 15 of 288 good quantities (5.2 %); below 1 % error, 9 of 233; Verdict: registered, not met (by one quantity: the bound allows 14)
  - **Cause:** "The false alarms on good quantities came mostly from two runs"
  - **Next action:** "The thresholds are not changed after the held-out run."
  - **Impact:** 2D variably saturated flow (Richards equation): not established: "15 of 288 good quantities (5.2 %)"
- **Item** ([Limits](../packages/galerkin/richards.md#limits)): - 2D planar, isotropic scalar `K`, no hysteresis and no air entry. For `n < 2`, `dK/dh` is unbounded as `h → 0−` (Ippisch et al. 2006). For the clay with `n = 1.09`, Newton was refused at some resolutions (amendment 3: registered, not met); an air-entry form of the law is the proposed remedy and is not offered. Since the near-saturation step those runs complete; the steady loam column at 0.9 `K_s` stays refused (G2).
  - **Cause:** "For `n < 2`, `dK/dh` is unbounded as `h → 0−`"
  - **Next action:** "an air-entry form of the law is the proposed remedy and is not offered"
  - **Impact:** 2D variably saturated flow (Richards equation): not established: "Newton was refused at some resolutions"

### [richards3d.md](../packages/galerkin/richards3d.md)

- **Item** ([Validation](../packages/galerkin/richards3d.md#validation)): Gate: BAL (EX3); Check: the water table at rest; Bound: ≤ 1e-9; Measured: **not decidable**: the one tag's rate is rounding (6.6e-21 m³/s, 7e-17 of `K_s` × area), so the ratio is that rounding over itself, ±1; Verdict: **not decidable**
  - **Cause:** "a body that exchanges no water has no balance ratio"
  - **Next action:** "judge the balance only where the rates are above the rounding of `K_s` × area"
  - **Impact:** 3D variably saturated flow (Richards equation): not established: "the ratio is that rounding over itself"
- **Item** ([The near-saturation step](../packages/galerkin/richards3d.md#the-near-saturation-step)): Gate: N2; Check: those three under 200 flux changes of 6e-16 k m/s; Bound: every run solves; largest iteration count ≤ smallest + 5; heads within 1e-12 m; Measured: all solve in 17, 20 and 22 iterations each; head spread 1.4e-19, 2.0e-10 and 8.6e-10 m; Verdict: **registered, not met** (the head clause)
  - **Cause:** "the exact head moves with the flux"
  - **Next action:** "not registered; N2's iteration clause carries the rounding question"
  - **Impact:** 3D variably saturated flow (Richards equation): not established: "heads within 1e-12 m"
- **Item** ([The near-saturation step](../packages/galerkin/richards3d.md#the-near-saturation-step)): N2's head clause compared heads at fluxes up to 1.2e-13 m/s apart, and the exact head moves with the flux: `h*` itself moves by 1.99287e-10 and 8.55231e-10 m over the clay loam and silt loam changes, the solved spreads by 1.99286e-10 and 8.55232e-10 m. The clause is registered, not met. Post hoc, every head is within 3.8e-15 m of its own `h*`, and the test asserts that within N1's 1e-10 m. Next action: not registered; N2's iteration clause carries the rounding question.
  - **Cause:** "the exact head moves with the flux"
  - **Next action:** "not registered; N2's iteration clause carries the rounding question"
  - **Impact:** 3D variably saturated flow (Richards equation): not established: "The clause is registered, not met"

### [richards_solute.md](../packages/galerkin/richards_solute.md)

- **Item** ([Misses against the registered criteria](../packages/galerkin/richards_solute.md#misses-against-the-registered-criteria)): - TM1 (SM1 ≤ 1e-11): registered, not met on TE1 (5.28e-10) and on TX2 at nz 100 and 200 (1.03e-11, 1.57e-11 upwind; 1.30e-11 central at nz 200); the 100 eps floor does not move them.
  - **Cause:** "The defect of SM1 on a run that exchanges almost no solute is the rounding of the stored amount itself"
  - **Next action:** not documented
  - **Impact:** Solutes in variably saturated flow: not established: "SM1 ≤ 1e-11"
- **Item** ([Misses against the registered criteria](../packages/galerkin/richards_solute.md#misses-against-the-registered-criteria)): - TA1, TA2, TK1 with central advection at Courant 0.05: registered order ≥ 1.6, not met (1.33–1.39 at the first mark); with the substep proportional to h² the order is 2.03 (TA2c).
  - **Cause:** "backward Euler's error is first order in h and wins on fine meshes"
  - **Next action:** not documented
  - **Impact:** Solutes in variably saturated flow: not established: "registered order ≥ 1.6"
- **Item** ([Misses against the registered criteria](../packages/galerkin/richards_solute.md#misses-against-the-registered-criteria)): - TW1 upwind: registered order ≥ 0.8, not met (0.67 and 0.61); TW2: the two lateral spreads differ by 1.83, registered more than 3.78 (5 × the finest error), not met.
  - **Cause:** "The crosswind dispersion of the upwind scheme exceeds the small transverse dispersion of TW1 and TW2"
  - **Next action:** not documented
  - **Impact:** Solutes in variably saturated flow: not established: "registered order ≥ 0.8"
- **Item** ([Misses against the registered criteria](../packages/galerkin/richards_solute.md#misses-against-the-registered-criteria)): - TT1 (b): registered within 10 % of the run on 60 s flow steps, not met (−18.1 %, −14.7 %; that run has the larger time error).
  - **Cause:** "that run has the larger time error"
  - **Next action:** not documented
  - **Impact:** Solutes in variably saturated flow: not established: "registered within 10 % of the run on 60 s flow steps"
- **Item** ([Misses against the registered criteria](../packages/galerkin/richards_solute.md#misses-against-the-registered-criteria)): - H2 (the transverse ratio on cells twice as long along the flow): registered within 25 %, not met (−49 %).
  - **Cause:** "it depends on the elements' shape"
  - **Next action:** not documented
  - **Impact:** Solutes in variably saturated flow: not established: "registered within 25 %"

### [rotating_machine.md](../packages/galerkin/rotating_machine.md)

- **Item** ([Validation](../packages/galerkin/rotating_machine.md#validation)): Id: T2; Case: SL torque at 10 A over 24 angles against `T_max sin 2(theta - theta_0)` (`T_max` = 0.204 N m); Gate: max error / `T_max` ≤ 5e-3 at N = 192; error falls ≥ 3 times 192 → 384; Measured: 3.5e-2, **8.9e-3: registered, not met**, 2.2e-3; ratio 3.99: met
  - **Cause:** "The Arkkio torque carries an offset that depends on the mesh's orientation."
  - **Next action:** "Alternating-diagonal meshes remove the offset."
  - **Impact:** 2D rotating machines (magnetic transient with rotor motion): not established: "max error / `T_max` ≤ 5e-3 at N = 192"
- **Item** ([Validation](../packages/galerkin/rotating_machine.md#validation)): Id: T3; Case: Torque methods: Arkkio against (a) the shell virtual-work moment of `solve_magnetostatics` on the merged mesh and (b) the co-energy's central difference; Gate: (a) SL ≤ 1e-2 of `T_max`; CG ≤ 3e-2 of the peak at N = 384, smaller at 384 than at 192. (b) ≤ 1e-2; Measured: (a) **SL 1.5e-2; CG 7.4e-2 (192), 2.0e-1 (384): registered, not met**. (b) 7.9e-3: met. The co-energy difference is 1.1e-3 from the closed form
  - **Cause:** "The Arkkio torque carries an offset that depends on the mesh's orientation."
  - **Next action:** "Alternating-diagonal meshes remove the offset."
  - **Impact:** 2D rotating machines (magnetic transient with rotor motion): not established: "(a) SL ≤ 1e-2 of `T_max`; CG ≤ 3e-2 of the peak at N = 384"
- **Item** ([Validation](../packages/galerkin/rotating_machine.md#validation)): Id: T8; Case: CG cogging sweep. (a) periodicity over 15°; (b) odd symmetry about the aligned position; (c) mean over one period; (d) peak convergence; Gate: (a) ≤ 1e-8; (b), (c) ≤ 2e-2 of the peak; (d) the 384 → 768 change is smaller than the 192 → 384 change; Measured: (a) 5.0e-14: met. **(b) 0.70, (c) 0.34: registered, not met**. (d) 0.30 then 0.10: met (peaks 0.730, 0.431, 0.327 N m)
  - **Cause:** "The Arkkio torque carries an offset that depends on the mesh's orientation."
  - **Next action:** "Alternating-diagonal meshes remove the offset."
  - **Impact:** 2D rotating machines (magnetic transient with rotor motion): not established: "(b), (c) ≤ 2e-2 of the peak"
- **Item** ([Validation](../packages/galerkin/rotating_machine.md#validation)): Id: T10; Case: Energy balance of SL turning with the winding shorted through 1 Ω and a conducting sleeve: `int -T Omega dt = int R I^2 dt + int P dt + Delta W`; Gate: ≤ 1e-2 (BDF2); Measured: **−5.3e-2: registered, not met** (backward Euler −5.2e-2, reported)
  - **Cause:** "The Arkkio torque carries an offset that depends on the mesh's orientation."
  - **Next action:** "Alternating-diagonal meshes remove the offset."
  - **Impact:** 2D rotating machines (magnetic transient with rotor motion): not established: "≤ 1e-2 (BDF2)"

### [rotating_modes3d.md](../packages/galerkin/rotating_modes3d.md)

- **Item** ([Against CalculiX](../packages/galerkin/rotating_modes3d.md#against-calculix)): Axis: oblique to the block, off its centre (the registered case); Speed: 1000 rad/s; Largest frequency difference: 0.110 %; first shift 8.8 %; Criterion: **registered, not met: 0.110 % > 0.1 %, 8.8 % > 1 %**
  - **Cause:** "The cause is the static bending, 1.9 mm and 7.7 mm at the tip"
  - **Next action:** not documented
  - **Impact:** Natural frequencies and critical speeds of a spinning 3D solid: not established: "0.110 % > 0.1 %, 8.8 % > 1 %"
- **Item** ([Against CalculiX](../packages/galerkin/rotating_modes3d.md#against-calculix)): Axis: the same; Speed: 2000 rad/s; Largest frequency difference: 1.37 %; first shift 26 %; Criterion: **registered, not met: 1.37 % > 0.1 %, 26 % > 1 %**
  - **Cause:** "The cause is the static bending, 1.9 mm and 7.7 mm at the tip"
  - **Next action:** not documented
  - **Impact:** Natural frequencies and critical speeds of a spinning 3D solid: not established: "1.37 % > 0.1 %, 26 % > 1 %"
- **Item** ([Against CalculiX](../packages/galerkin/rotating_modes3d.md#against-calculix)): Axis: across, off its centre (added afterwards); Speed: 1000, 2000 rad/s; Largest frequency difference: 0.041 %, 0.16 % (the axial mode; the other five 0.066 %); Criterion: met; **not met** for the axial mode at 2000 rad/s
  - **Cause:** "The cause is the static bending, 1.9 mm and 7.7 mm at the tip"
  - **Next action:** not documented
  - **Impact:** Natural frequencies and critical speeds of a spinning 3D solid: not established: "for the axial mode at 2000 rad/s"
- **Item** ([Bent by the spin](../packages/galerkin/rotating_modes3d.md#bent-by-the-spin)): Check: the same: shifts from rest; Measured: bending and axial modes ≤ 0.96 %; torsion for the oblique axis at 2000 rad/s −2.62 Hz against −1.45 Hz; Criterion: **registered, not met: 81 % > 1 %**
  - **Cause:** "the torsional difference of 1.2 Hz (0.02 % of the frequency) is unexplained"
  - **Next action:** not documented
  - **Impact:** Natural frequencies and critical speeds of a spinning 3D solid: not established: "81 % > 1 %"
- **Item** ([Bent by the spin](../packages/galerkin/rotating_modes3d.md#bent-by-the-spin)): Check: Stored CalculiX values after a linear static step, reproduced by K_T at the linear displacement; Measured: 12.8 % and 92 % for the oblique axis at the two speeds; Criterion: **registered, not met: 92 % > 0.1 %**
  - **Cause:** "a linear displacement stretches a part that turns by θ by θ²/2, 0.29 % here, more than the true centrifugal strain"
  - **Next action:** not documented
  - **Impact:** Natural frequencies and critical speeds of a spinning 3D solid: not established: "92 % > 0.1 %"

### [semiconductor.md](../packages/galerkin/semiconductor.md)

- **Item** ([Limits](../packages/galerkin/semiconductor.md#limits)): - **Impact ionisation is Chynoweth's local-field model.** `alpha` follows the local field, with no dead space and no history of the field, and with no temperature dependence. In junctions narrower than about 0.1 µm, the distance a carrier needs to gain the ionisation energy is not small next to the depleted width, and the model overestimates the multiplication there. Past breakdown the solver can still converge, to a state whose current is limited by the series resistance and space charge: on the validation diode at -52 V, `I/I_0` was 1.9e8 after about 27,000–54,000 Newton iterations. The registered stop with an error there is not met (A5 under "Impact ionisation" below). Instead, a sweep warns once when a point's `multiplication_estimate` exceeds 1e3, and a bias point stops after `iteration_limit` Newton iterations (11,000 by default) with `DriftDiffusionIterationLimitError`, which holds the points solved before it.
  - **Cause:** "limited by the series resistance and space charge"
  - **Next action:** "a sweep warns once when a point's `multiplication_estimate` exceeds 1e3"
  - **Impact:** 2D semiconductor drift–diffusion (steady): not established: "The registered stop with an error there is not met"
- **Item** ([Validation](../packages/galerkin/semiconductor.md#validation)): Id: G6; Case: Resistor limit, uniform n bar, 0.01, 1, 10 V; Gate: within 1e-10; Measured: Newton 9.9e-15, 2.2e-16, 4.4e-16: met; Gummel 1.4e-12 at 0.01 V: met. **Gummel at 1 and 10 V: registered, not met (no convergence within 500 iterations).** On a meshine mesh, refused when first judged, Newton is within 1.1e-16, 1.1e-16 and 1.0e-14
  - **Cause:** "its decoupled iteration converges slowly"
  - **Next action:** "Newton is the default."
  - **Impact:** 2D semiconductor drift–diffusion (steady): not established: "Gummel at 1 and 10 V"
- **Item** ([Validation](../packages/galerkin/semiconductor.md#validation)): Id: G8; Case: scipy `solve_bvp` (tol 1e-8) on the same 1D equations, long diode (inputs chosen post hoc); Gate: current ≤ 1e-3, psi ≤ 1e-4 V, both falling; Measured: 0.3 V: 1.9e-5 and 2.4e-6 V, falling as h^2: met. **-2, 0, 0.6 V: registered, not met (solve_bvp does not reach tol 1e-8: residuals 1.5e-6, 7.8e-4, 0.96); against those solutions the differences still fall as h^2 (current 7.1e-6 at -2 V, 2.1e-5 at 0.6 V)**
  - **Cause:** "solve_bvp's collocation does not reach tol 1e-8 at -2, 0 and 0.6 V"
  - **Next action:** "A graded 1D finite-volume"
  - **Impact:** 2D semiconductor drift–diffusion (steady): not established: "current ≤ 1e-3, psi ≤ 1e-4 V, both falling"
- **Item** ([Validation](../packages/galerkin/semiconductor.md#validation)): Id: G10; Case: MOS capacitor, 10 nm oxide, eps_ox 3.9 and 11.7, phi_ms 0 and -0.9 V, against the Poisson–Boltzmann first integral; SRH lifetimes added post hoc; Gate: ≤ 1e-3 V on the finest mesh, falling; Measured: accumulation, depletion and weak inversion: 2.2e-7 to 9.6e-4 V, falling as h^2: met. **eps_ox 11.7 at -1 V: 1.6e-3 V, registered, not met. Strong inversion (gate 1 and 2 V; with phi_ms -0.9 V from 0.5 V): registered, not met** (it did not converge, also with the quasi-Fermi unknowns, Q1; with the symmetric elimination order it converges, and on these uniform meshes the finest level's error is 0.15–8.5 mV at 1 V and 1.9–15.9 mV at 2 V; met on a graded mesh, EO-Q1). Under A8 and 2.1 (post hoc): eps_ox 3.9 at 1 V, ramped from 0 V, converges with 2.2e-3, 6.0e-4, 1.5e-4 V (the finest by the floor rule), but ramped through -1, 0 and 0.5 V the finest level fails at 0.98 V (largest residual 129 eps); 2 V still fails from 0.98–1.27 V
  - **Cause:** "the cells do not resolve the inversion layer"
  - **Next action:** "met on a graded mesh"
  - **Impact:** 2D semiconductor drift–diffusion (steady): not established: "≤ 1e-3 V on the finest mesh, falling"
- **Item** ([Validation](../packages/galerkin/semiconductor.md#validation)): Id: J1–J6; Case: Injections; Gate: each fails its gate; Measured: J1 central differences: G9 fails (1.4e-1); J2 Einstein × 1.01: G1 fails; J3 hole recombination dropped: G4 fails; J4 log contact potential: G1 fails; J5 Delaunay check off: G11 fails. **J6 barycentric volumes: G9 passes (7.1e-7), registered, not met**; the A3 volume check catches it (post hoc)
  - **Cause:** "on the stored strip the barycentric and Voronoi volumes differ only per row"
  - **Next action:** "A strip with a spacing ratio of 1.5 in each layer would show the difference"
  - **Impact:** 2D semiconductor drift–diffusion (steady): not established: "each fails its gate"
- **Item** ([Validation](../packages/galerkin/semiconductor.md#validation)): Id: Q1, Q2; Case: Strong inversion (G10 at gate 1 and 2 V) and E2 at 2 V with the quasi-Fermi unknowns; Gate: as G10 and E2; Measured: **registered, not met**: the ramps stopped at the same biases as before (eps_ox 3.9, phi_ms 0: 1.25, 1.03, 0.97 V [1.36, 1.05, 1.00 V]). The cause was the elimination order; with it Q1 converges (see G10 and EO-Q1)
  - **Cause:** "The cause was the elimination order"
  - **Next action:** "with it Q1 converges"
  - **Impact:** 2D semiconductor drift–diffusion (steady): not established: "as G10 and E2"
- **Item** ([Validation](../packages/galerkin/semiconductor.md#validation)): Id: Q8; Case: Injections: (i) the two-product flux; (ii) delta replaced by plain phi; (iii) one weight × 1.01; Gate: (i), (ii) fail Q4; (iii) fails Q7; Measured: (i) spread 4.0e-2 and (iii): met. **(ii) registered, not met**: plain phi errs by 2.0e-2 at the biased contact, alike in every run, so the spread stays 3e-16. Its rounding scale catches it (post hoc): the current falls below its scale (0.07 of it, against 2e11 with delta)
  - **Cause:** "plain phi errs by 2.0e-2 at the biased contact, alike in every run, so the spread stays 3e-16"
  - **Next action:** "Its rounding scale catches it (post hoc)"
  - **Impact:** 2D semiconductor drift–diffusion (steady): not established: "(i), (ii) fail Q4; (iii) fails Q7"
- **Item** ([Validation](../packages/galerkin/semiconductor.md#validation)): Id: E1–E4; Case: A8 evidence (post hoc), with amendment 2.1; Gate: E1 1e-9 V, 1e-8, and a common +10 V offset to 1e-8; E2 1e-6; E3 refused for its residual; E4 1e-9; Measured: E1, E3, E4: met. E2 at 1.3 V: charge 1.7e-12, surface potential 1.3e-12 V: met. **E2 at 2.0 V: registered, not met (does not converge)**
  - **Cause:** "the cause was the sparse LU's elimination order"
  - **Next action:** "E2 at 2 V was not run again"
  - **Impact:** 2D semiconductor drift–diffusion (steady): not established: "E2 1e-6"
- **Item** ([Elimination order](../packages/galerkin/semiconductor.md#elimination-order)): Id: EO-Q4; Case: High-injection pn strip at 0.6 and 0.9 V, a 2D npn at V_BE 0.8 V and V_CE 0.1 V, the power diode to -150 V, the 20,301-node diode, both orders; Gate: currents within 1e-9 plus their rounding scales; iterations ≤ 1.5 ×; Measured: currents to 4.5e-16; iterations equal (1.0×, the power diode 713 and 875): met. **Wide-gap diode (ni 1e-4 m^-3), added at approval: registered, not met.** The default order's two contact currents disagree with each other (-1.13e-30 against 7.3e-31 A/m at -1 V, 4e-3 apart at 1 V); the symmetric order's agree to 1e-15
  - **Cause:** "The default order's two contact currents disagree with each other"
  - **Next action:** not documented
  - **Impact:** 2D semiconductor drift–diffusion (steady): not established: "currents within 1e-9 plus their rounding scales"
- **Item** ([Resolution check](../packages/galerkin/semiconductor.md#resolution-check)): Id: D1; Case: G10's four cases at -1, 0, 0.5, 1, 2 V on the uniform (2, 1, 0.5 nm) and graded (0.08–0.02 nm) strips; Gate: every point off by more than 1 mV warned; none of the graded finest level; Measured: **threshold 1 (registered): registered, not met.** Points of 1.2–4.2 mV are silent; errors above 1 mV start at ratio 0.38. Threshold 0.25 (amendment 2): met (graded finest at most 0.12)
  - **Cause:** "errors above 1 mV start at ratio 0.38"
  - **Next action:** "Threshold 0.25 (amendment 2): met"
  - **Impact:** 2D semiconductor drift–diffusion (steady): not established: "every point off by more than 1 mV warned"
- **Item** ([Impact ionisation](../packages/galerkin/semiconductor.md#impact-ionisation)): Id: A5; Case: Past breakdown; Gate: the ramp stops with an error; Measured: **registered, not met.** At -52 and -53 V the solver converges, to `I/I_0` of 1.9e8 and 8.1e8, after 53,645 and 24,209 iterations (then uncounted first phases left out). The n side's series resistance (about 1.1e-7 Ω m², 0.3 V at that current) and the space charge give a steady state past breakdown. Instead (post hoc): the warning and the iteration limit below
  - **Cause:** "give a steady state past breakdown"
  - **Next action:** "the warning and the iteration limit below"
  - **Impact:** 2D semiconductor drift–diffusion (steady): not established: "the ramp stops with an error"
- **Item** ([Impact ionisation](../packages/galerkin/semiconductor.md#impact-ionisation)): Prediction: P4; Case (×1 strip): the electrons' coefficients for holes, to -43.1612 V: raises before, naming ionisation and an estimate of at least 100; Measured: **raised, but by the limit, with an estimate of 1.013 at -10.1 V: not met.** The rerun without the predictor had reached the limit before the first run's failure point
  - **Cause:** "The rerun without the predictor had reached the limit before the first run's failure point"
  - **Next action:** "the first run's error is raised (it got further), with the rerun as a note"
  - **Impact:** 2D semiconductor drift–diffusion (steady): not established: "naming ionisation and an estimate of at least 100"
- **Item** ([Impact ionisation](../packages/galerkin/semiconductor.md#impact-ionisation)): Id: R4; Case: A square p+ corner (1e24 into 3e22) on the documents' tensor grid, h = 40, 20, 10 nm: `V_BR` from the 1/M line against the ionisation integral along the diagonal field line of the engine's psi; Gate: within 3e-2; mesh change under 1e-2; Measured: **registered, not met.** At 40 nm, 5.3e-2 (points at integral 0.8, 0.9, 0.95). With points at 0.97, 0.985, 0.995 (post hoc): 1.4e-2 at 40 nm, 5.6e-2 at 20 nm, 5.4e-2 at 10 nm. The engine's value is mesh-converged (-17.2515 and -17.2480 V at 20 and 10 nm); the integral's root moves to -16.369 V. See below
  - **Cause:** "only the worst line reaches the breakdown condition"
  - **Next action:** "its registration is written and has not been run"
  - **Impact:** 2D semiconductor drift–diffusion (steady): not established: "mesh change under 1e-2"

### [semiconductor_small_signal.md](../packages/galerkin/semiconductor_small_signal.md)

- **Item** ([Validation](../packages/galerkin/semiconductor_small_signal.md#validation)): Id: S8; Case: MOS low-frequency C–V against the first integral, three levels; Gate: within 1e-3 on the finest level, falling; Measured: met in five cases (1e-6 to 4.4e-4). **Registered, not met:** 3.9 / 0 at -1 V 1.0e-3 and 11.7 / 0 at -1 V 6.6e-3 (strong accumulation), 3.9 / -0.9 at 0 V 2.3e-3, all falling as h^2; 11.7 / -0.9 at 0 V 9.8e-3, not falling. These cells were 0.5 nm against a surface Debye length of 0.8–2 nm
  - **Cause:** "strong accumulation and the onset of inversion need finer cells at the interface"
  - **Next action:** "S8g shows that a graded interface mesh meets the gate in all nine cases"
  - **Impact:** 2D semiconductor drift–diffusion: small-signal AC analysis: not established: "within 1e-3 on the finest level, falling"
- **Item** ([Validation](../packages/galerkin/semiconductor_small_signal.md#validation)): Id: R1–R3; Case: The adjoint rounding scale (registered in three lines): R1 the wide-gap diode's two `Re Y_kk` above their scales and equal within them; R2 the new scale at most the old one on every case; R3 a 1e-6 relative error in `x` above every changed entry's scale; cost at most 1.2 times one AC solve; Gate: as stated; Measured: R1: 1.2e-21 against scales of 8.5e-23: met. **R2: registered, not met.** The gate assumed the adjoint bound never exceeds the harmonic share. It does where `abs(mu)` exceeds the weights: the bar 1.0005 times, the three-contact diode up to 1.50 times, the MOS 1.003 times, and the MOS gate row's old share was 0. R3: met. Cost 1.14: met
  - **Cause:** "The gate assumed the adjoint bound never exceeds the harmonic share"
  - **Next action:** not documented
  - **Impact:** 2D semiconductor drift–diffusion: small-signal AC analysis: not established: "R2 the new scale at most the old one on every case"
- **Item** ([Validation](../packages/galerkin/semiconductor_small_signal.md#validation)): Id: SJ1–SJ10; Case: Injections; Gate: each fails its gate; Measured: met, except: SJ1 (storage without its `psi` columns) fails S2 and S3 but **not S4c, registered, not met**: a gate's quasi-static capacitance does not involve the storage. **SJ8 (`C` from `Im Y / omega` at 1e-12 rad/s): registered, not met.** It does not fail S4b (1.5e-15 off), and with the adjoint scale `Im Y` (4.8e-24 S/m) is above its scale (2.7e-25), so nothing catches it: the value is right with this solver. The harmonic scale had flagged it. SJ9 (local density frozen) fails S9d at 11.7 (1.0e-2 off) but **not at 3.9 (2.1e-4 off), registered, not met**. SJ3 fails S2 or S3 on the graded diode; SJ7 and SJ10 fail S1
  - **Cause:** "a gate's quasi-static capacitance does not involve the storage"
  - **Next action:** not documented
  - **Impact:** 2D semiconductor drift–diffusion: small-signal AC analysis: not established: "each fails its gate"

### [shape_derivative.md](../packages/galerkin/shape_derivative.md)

- **Item** ([3D steady heat](../packages/galerkin/shape_derivative.md#3d-steady-heat)): Check: Order; Criterion: central-difference error orders at steps 1e-3, 5e-4, 2.5e-4 in [1.8, 2.2]; Result: weighted temperature: pass. Total convective rate: 1.996 and 2.301, **registered, not met: 2.301 > 2.2** (not asserted): the last step sits near the rounding of a rate computed as H T − hT∞A/3 (at steps 4e-3 to 5e-4 the orders are 2.000, 1.996, 1.994); its derivative is checked by the Richardson row
  - **Cause:** "the last step sits near the rounding of a rate computed as H T − hT∞A/3"
  - **Next action:** not documented
  - **Impact:** Shape derivatives: moving the mesh with a design parameter: not established: "Total convective rate: 1.996 and 2.301, **registered, not met: 2.301 > 2.2**"

### [shell.md](../packages/galerkin/shell.md)

- **Item** ([Validation](../packages/galerkin/shell.md#validation)): Case: Patch on a disturbed flat 4 × 4 mesh: constant membrane strain, constant curvature, drilling equal to the in-plane rotation, all boundary points prescribed; Reference: exact; Verdict and first-run result: **registered, not met: the displacement at all points within 1e-10 — 2.0e-2**: the interior midpoints' normal displacement is the vertex mean by construction (the registered criterion contradicts the registered tie). Vertex displacement 2.5e-15, rotations ≤ 7.8e-11, N 2.9e-14, M 8.1e-10; Post hoc (alternating diagonals): same
  - **Cause:** "the interior midpoints' normal displacement is the vertex mean by construction (the registered criterion contradicts the registered tie)"
  - **Next action:** not documented
  - **Impact:** Shells in space: not established: "the displacement at all points within 1e-10 — 2.0e-2"
- **Item** ([Validation](../packages/galerkin/shell.md#validation)): Case: Cylinder R = 1, h = 0.01, length 2, ν = 0.3, internal pressure, clamped ends (quarter model); Reference: Donnell's edge solution w_∞[1 − e^(−λx)(cos λx + sin λx)], w_∞ = (1 − ν²) p R²/(E h); Verdict and first-run result: **registered, not met** at n_x = 128, n_θ = 16: centre 4.5e-2 (bound 5e-3), boundary-layer profile 1.06e-1 (bound 2e-2), order in n_x 0.01 (bound 1.5); Post hoc (alternating diagonals): not met: centre 5.0e-3, layer 1.05e-1, order −0.004
  - **Cause:** "A radial displacement varying along the axis gives each flat facet opposite in-plane shear at its two long edges (about w′ Δθ/2), which a curved shell does not have; its membrane energy stiffens the bending layer."
  - **Next action:** not documented
  - **Impact:** Shells in space: not established: "Cylinder R = 1, h = 0.01, length 2, ν = 0.3, internal pressure, clamped ends (quarter model); Reference: Donnell's edge solution w_∞[1 − e^(−λx)(cos λx + sin λx)], w_∞ = (1 − ν²) p R²/(E h); Verdict and first-run result: **registered, not met** at n_x = 128, n_θ = 16: centre 4.5e-2 (bound 5e-3), boundary-layer profile 1.06e-1 (bound 2e-2), order in n_x 0.01 (bound 1.5)"
- **Item** ([Validation](../packages/galerkin/shell.md#validation)): Case: Sphere R = 1, h = 0.01, external pressure, octant on a (θ, φ) grid; Reference: membrane solution u_r = −p R² (1 − ν)/(2 E h); Verdict and first-run result: **registered, not met**: 1.11, 0.45, 1.1e-1 at n = 8, 16, 32 (bound 1e-2 at n = 32), order 2.0 (bound 1.5); Post hoc (alternating diagonals): not met: 1.10, 0.30, 7.4e-2, order 2.0
  - **Cause:** "So the cause is the flat-facet discretization, an error like (R/h) Δθ²"
  - **Next action:** not documented
  - **Impact:** Shells in space: not established: "Sphere R = 1, h = 0.01, external pressure, octant on a (θ, φ) grid; Reference: membrane solution u_r = −p R² (1 − ν)/(2 E h); Verdict and first-run result: **registered, not met**: 1.11, 0.45, 1.1e-1 at n = 8, 16, 32 (bound 1e-2 at n = 32)"
- **Item** ([Validation](../packages/galerkin/shell.md#validation)): Case: Faster assembly of the element stiffness (2026-12-23): 50 static, frequency and buckling solves of the tests, before and after; Reference: the earlier code, all fields relative to their largest value; Verdict and first-run result: **registered, not met: 1e-12 is exceeded in 18 of the 50 solves**, by the displacement at most 6.1e-10, rotation 6.4e-9, forces and moments that are not zero 2.1e-9, frequencies 1.4e-11, load factors 1.1e-10. The element stiffness itself changes by 3.3e-16, which thin shells amplify. Post hoc: a random change of the earlier stiffness in its last bit gives the same size (7.7e-10, 3.7e-9, 1.1e-9, 7.7e-11, 9.8e-11); Post hoc (alternating diagonals): not applicable
  - **Cause:** "The element stiffness itself changes by 3.3e-16, which thin shells amplify."
  - **Next action:** not documented
  - **Impact:** Shells in space: not established: "1e-12 is exceeded in 18 of the 50 solves"
- **Item** ([Validation](../packages/galerkin/shell.md#validation)): Case: Rounding of very thin plates and shells (2026-12-23): six shapes, n = 8, 16, 32, 1 nm to 1 km, span/thickness 1e2 to 1e8, 504 solves; Reference: the same equations with 80-bit residuals; displacement and rotation within 1e-6 down to h/L = 1e-5 and 1e-4 at 1e-6; Verdict and first-run result: met in 359 of the 360 solves of that range, none refused; **registered, not met: 1.7e-6 (bound 1e-6)** for the rotation of one tilted flat shell pulled in its plane at h/L = 1e-5. Post hoc: moving its nodes by one unit in the last place changes the rotation by 1.3e-6, so the nodes do not define the answer better; Post hoc (alternating diagonals): not applicable
  - **Cause:** "moving its nodes by one unit in the last place changes the rotation by 1.3e-6, so the nodes do not define the answer better"
  - **Next action:** not documented
  - **Impact:** Shells in space: not established: "1.7e-6 (bound 1e-6)"
- **Item** ([Validation](../packages/galerkin/shell.md#validation)): Case: The static solve through the tied, positive definite factorization against the whole matrix with pivoting: a curved cap of 8 × 8 cells, h = 1e-2, three kinds of support, isotropic and [0/90], on four kinds of processor (OpenBLAS kernels); Reference: the same answer, every field within 1e-12 of its largest value; Verdict and first-run result: met by the displacement, rotation, N, M, reactions and energy (at most 1.0e-13); **registered, not met: the shear force Q, 1.0496e-12** on Haswell and Zen, for the isotropic cap clamped on one side (7.0e-13 on SkylakeX, 5.8e-13 on Sandybridge). The shear strain there is what is left of rotations a thousand times as large, so the rounding of a rotation comes back about a thousand times larger in Q; more rounds of refinement do not lower it. The test compares Q with that rounding, 14 ε A_s max\|θ\|, counted from the 14 terms of its edge sum; Post hoc (alternating diagonals): not applicable
  - **Cause:** "The shear strain there is what is left of rotations a thousand times as large, so the rounding of a rotation comes back about a thousand times larger in Q"
  - **Next action:** not documented
  - **Impact:** Shells in space: not established: "the shear force Q, 1.0496e-12"
- **Item** ([Validation of laminated shells](../packages/galerkin/shell.md#validation-of-laminated-shells)): Case: [0/90] simply supported (w, β·τ, u·τ held) under sine pressure, z = 0; Reference: same; Verdict and first-run result: **registered, not met: w 1.6e-5, β 1.7e-4, u 8.8e-4 (bound 1e-9)**. The plate has no drilling term; the shell's θ·n is continuous while the facets' in-plane rotation is not, so the penalty adds membrane stiffness once B couples bending to stretching. Post hoc: the difference scales with the drilling modulus (5e-11 at ×1e-6) and falls at order 3 with the mesh (8.1e-3, 1.4e-3, 2.2e-4 for u at n = 8, 16, 32)
  - **Cause:** "The plate has no drilling term; the shell's θ·n is continuous while the facets' in-plane rotation is not, so the penalty adds membrane stiffness once B couples bending to stretching."
  - **Next action:** not documented
  - **Impact:** Shells in space: not established: "[0/90] simply supported (w, β·τ, u·τ held) under sine pressure, z = 0; Reference: same; Verdict and first-run result: **registered, not met: w 1.6e-5, β 1.7e-4, u 8.8e-4 (bound 1e-9)**"
- **Item** ([Validation of laminated shells](../packages/galerkin/shell.md#validation-of-laminated-shells)): Case: One isotropic ply against `solve_shell` (Scordelis–Lo n = 8, a clamped cylinder under varying pressure, a rotated plate); Reference: the isotropic shell; Verdict and first-run result: met for the two curved cases (all fields within 1.1e-11, bound 1e-10); **rotated plate registered, not met**: displacement, rotations, M and Q within 5.4e-12, but its membrane forces are zero up to rounding (3e-12 against M/h = 21), so their relative difference (1.6) is not a measure
  - **Cause:** "its membrane forces are zero up to rounding (3e-12 against M/h = 21), so their relative difference (1.6) is not a measure"
  - **Next action:** not documented
  - **Impact:** Shells in space: not established: "rotated plate registered, not met"
- **Item** ([Validation of laminated shells](../packages/galerkin/shell.md#validation-of-laminated-shells)): Case: Free thermal expansion of one isotropic ply (α ΔT = 1e-3, R/h = 100): cylinder, spherical patch, rotated plane; Reference: exact: u = α ΔT (x − x_A), θ = 0, N = M = Q = 0; Verdict and first-run result: **registered, not met**: u 1.7e-10 to 2.3e-9, θ 1.6e-10 to 2.1e-9 (bounds 1e-10); N, M, Q within 1.1e-11 (bound 1e-9). Rounding: a 1e-15 change of the load moves this nearly free shell's solution by 4e-9 (post hoc)
  - **Cause:** "a 1e-15 change of the load moves this nearly free shell's solution by 4e-9"
  - **Next action:** not documented
  - **Impact:** Shells in space: not established: "Free thermal expansion of one isotropic ply (α ΔT = 1e-3, R/h = 100): cylinder, spherical patch, rotated plane; Reference: exact: u = α ΔT (x − x_A), θ = 0, N = M = Q = 0; Verdict and first-run result: **registered, not met**: u 1.7e-10 to 2.3e-9, θ 1.6e-10 to 2.1e-9 (bounds 1e-10)"
- **Item** ([Validation of laminated shells](../packages/galerkin/shell.md#validation-of-laminated-shells)): Case: Free expansion of [0/90/90/0] with the material axis at 30° on the rotated plane; Reference: exact: u = ε_T x, ε_T = A⁻¹ N_T; Verdict and first-run result: **registered, not met**: u 4.0e-9, θ 4.3e-9 (bounds 1e-10); N, M within 9e-12
  - **Cause:** "The free expansion of [0/90/90/0] at 30° and the bimetal twist are limited by floating-point rounding"
  - **Next action:** not documented
  - **Impact:** Shells in space: not established: "Free expansion of [0/90/90/0] with the material axis at 30° on the rotated plane; Reference: exact: u = ε_T x, ε_T = A⁻¹ N_T; Verdict and first-run result: **registered, not met**: u 4.0e-9, θ 4.3e-9 (bounds 1e-10)"
- **Item** ([Validation of laminated shells](../packages/galerkin/shell.md#validation-of-laminated-shells)): Case: Free bimetal curvature on the rotated plane, a/h = 100 and 10; Reference: Timoshenko (`refsol.bimetal`); Verdict and first-run result: mean curvature within 1.2e-11 and 2.2e-13 (bound 1e-10); **registered, not met: twist κ_xy 4.7e-11 and 7.5e-12 of κ (bound 1e-12)**
  - **Cause:** "The free expansion of [0/90/90/0] at 30° and the bimetal twist are limited by floating-point rounding"
  - **Next action:** not documented
  - **Impact:** Shells in space: not established: "twist κ_xy 4.7e-11 and 7.5e-12 of κ (bound 1e-12)"
- **Item** ([Validation of laminated shells](../packages/galerkin/shell.md#validation-of-laminated-shells)): Case: [0/90/90/0] cylinder under internal pressure, symmetric ends (R/h = 100), n_x = 32; Reference: membrane state w = R ε_θ; Verdict and first-run result: **registered, not met: 6.3e-3 at n_θ = 32 (bound 2e-3)**; 1.6e-2, 1.1e-2 at n_θ = 8, 16. The registered ε_θ = N_θ A₁₁/(A₁₁A₂₂ − A₁₂²) is the N_x = 0 strain; with u_x held ε_x = 0 and w = pR²/A₂₂, 4e-4 away (5.9e-3 against it). Post hoc: at n_x = 64 the range is 0.998–1.0014, independent of the drilling modulus
  - **Cause:** "The [0/90/90/0] cylinder's cause is not established."
  - **Next action:** not documented
  - **Impact:** Shells in space: not established: "[0/90/90/0] cylinder under internal pressure, symmetric ends (R/h = 100), n_x = 32; Reference: membrane state w = R ε_θ; Verdict and first-run result: **registered, not met: 6.3e-3 at n_θ = 32 (bound 2e-3)**"
- **Item** ([Validation of laminated shells](../packages/galerkin/shell.md#validation-of-laminated-shells)): Case: A constant temperature as a callable against the scalar path; Reference: equal; Verdict and first-run result: **registered, not met: 4.3e-9 (bound 1e-13)**, the same rounding sensitivity
  - **Cause:** "the same rounding sensitivity"
  - **Next action:** not documented
  - **Impact:** Shells in space: not established: "A constant temperature as a callable against the scalar path; Reference: equal; Verdict and first-run result: **registered, not met: 4.3e-9 (bound 1e-13)**"

### [shell_path.md](../packages/galerkin/shell_path.md)

- **Item** ([Validation](../packages/galerkin/shell_path.md#validation)): Case: A1 five shells at 1e-6 of their buckling load (flat, cylinder, fold, moved fold, heated; [0/90] with coupling); Reference: the linear solver; Criterion: 1e-5; Result: **registered, not met: displacement up to 1.3e-5, membrane force up to 3.3e-4.** The two theories differ there by so much. The difference falls in proportion to the load, to 2e-9 at loads ten thousand times smaller
  - **Cause:** "The two theories differ there by so much"
  - **Next action:** not documented
  - **Impact:** Shells with large deflection, through buckling: not established: "Case: A1 five shells at 1e-6 of their buckling load"
- **Item** ([Validation](../packages/galerkin/shell_path.md#validation)): Case: A10 perfect plate; Reference: linear buckling load inside the reported bracket; Criterion: inside; Result: **registered, not met: bracket 1.0001 to 1.0002 of it.** Linear buckling leaves out the strain before buckling, which is of that size
  - **Cause:** "Linear buckling leaves out the strain before buckling, which is of that size"
  - **Next action:** not documented
  - **Impact:** Shells with large deflection, through buckling: not established: "Case: A10 perfect plate"
- **Item** ([Validation](../packages/galerkin/shell_path.md#validation)): Case: A11 NASA plates; Reference: below; Criterion: below; Result: **registered, not met: in part**, below
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Shells with large deflection, through buckling: not established: "Case: A11 NASA plates"
- **Item** ([Validation](../packages/galerkin/shell_path.md#validation)): Case: Fold of 2 mm plies, one edge turned by 1.5 rad, the other held in `uz`; Reference: balance of the supports; all of the turn; Criterion: 1e-8; arrives; Result: balance met, 4e-13. **Registered, not met: it stops at 0.83 to 0.88 of the turn**, with 5 % strain and 0.5 rad between a point and its facet, which the function refuses. Post hoc a fold of 0.4 mm arrives
  - **Cause:** "with 5 % strain and 0.5 rad between a point and its facet, which the function refuses"
  - **Next action:** not documented
  - **Impact:** Shells with large deflection, through buckling: not established: "Fold of 2 mm plies, one edge turned by 1.5 rad"
- **Item** ([NASA plates](../packages/galerkin/shell_path.md#nasa-plates)): Plate: A1 aluminium; Buckling load, lb: calculated: 1942; report's analysis (criterion 2 %): 1773: **registered, not met: +9.5 %**; test: 1872; Stiffness after buckling, 1000 lb/in: calculated: 339; test: 329; After over before: calculated: 0.477; test (criterion 15 %): 0.608: **registered, not met: −22 %**
  - **Cause:** "so its analysis used E = 10.0 million psi"
  - **Next action:** not documented
  - **Impact:** Shells with large deflection, through buckling: not established: "Plate: A1 aluminium"
- **Item** ([NASA plates](../packages/galerkin/shell_path.md#nasa-plates)): Plate: B1 [0]₂₀; Buckling load, lb: calculated: 9148; report's analysis (criterion 2 %): 9272: met, −1.3 %; test: 9256; Stiffness after buckling, 1000 lb/in: calculated: 703; test: 482; After over before: calculated: 0.346; test (criterion 15 %): 0.238: **registered, not met: +45 %**
  - **Cause:** "The criterion compares two different slopes."
  - **Next action:** not documented
  - **Impact:** Shells with large deflection, through buckling: not established: "Plate: B1 [0]₂₀"
- **Item** ([NASA plates](../packages/galerkin/shell_path.md#nasa-plates)): Plate: C1 [90]₂₀; Buckling load, lb: calculated: 2416; report's analysis (criterion 2 %): 2473: **registered, not met: −2.3 %**; test: 2292; Stiffness after buckling, 1000 lb/in: calculated: 71; test: 63; After over before: calculated: 0.402; test (criterion 15 %): 0.477, no criterion
  - **Cause:** "The mesh: post hoc 2442 lb with 72 × 24 cells and 2451 lb with 96 × 32, −0.9 %."
  - **Next action:** not documented
  - **Impact:** Shells with large deflection, through buckling: not established: "Plate: C1 [90]₂₀"

### [slender_solid3d.md](../packages/galerkin/slender_solid3d.md)

- **Item** ([Solids held by connections](../packages/galerkin/slender_solid3d.md#solids-held-by-connections)): Case: Two blocks joined by a spring of 0.01, 1 and 100 times E × length; Error at 2 / 4 / 6 elements across: −1 %, −32 %, −43 % at 2; Reported: no: **registered, not met** for the last two
  - **Cause:** "A spring joins nothing here, because a soft one lets the solids move apart; behind a stiff one the row goes unseen."
  - **Next action:** not documented
  - **Impact:** Slender and thin 3D solids: when tetrahedra are too few or too long: not established: "Two blocks joined by a spring of 0.01, 1 and 100 times E × length"
- **Item** ([Solids held by connections](../packages/galerkin/slender_solid3d.md#solids-held-by-connections)): Case: A block and half a block, bonded; Error at 2 / 4 / 6 elements across: −39 % at 2; Reported: no: **registered, not met**; shorter than 2 thicknesses
  - **Cause:** "shorter than 2 thicknesses"
  - **Next action:** not documented
  - **Impact:** Slender and thin 3D solids: when tetrahedra are too few or too long: not established: "A block and half a block, bonded"

### [species_transport.md](../packages/galerkin/species_transport.md)

- **Item** ([Solution](../packages/galerkin/species_transport.md#solution)): - **Measured (closed unit box, uniform source, amount added per unit area).** The pulse above, by the probe alone: 1.000000015 (86 steps cut); with breakpoints [5, 6]: 1 to 1e-15 and no cut, adaptive or fixed. With `time_step_limit=2`, which added 0 before the probe: 1.00000003. A source of 1 for 30 ≤ t ≤ 40 s in outputs [0, 100]: 9.9999995. Square waves of period h/8 and h/4 (h = `time_step_limit` = 0.125 s, mean 1/2) over [0, 2h]: the mean within 1.6e-7 and 4.7e-7 of it. sin² t over [0, 10] s at `time_step_limit` from 0.05 s to 10 s: no warning, and with both tolerances 1e-3 the amount within 6.5e-4 of exact (9.9e-4 without the probe). At the default tolerances the amount is 1.3e-6 to 1.0e-5 of exact, with the probe or without it: within the scheme's tolerance (`relative_tolerance` 1e-6) is **registered, not met** there; the step control bounds the local error of each step, not the run's accumulated one. 200 seeded pulses of 0.2-0.5 h at a uniform phase in a step of h = `time_step_limit` = 1 s: all 200 cut, the amount within 4.8e-7 of exact; of 200 pulses of 0.05-0.2 h, 176 were detected. The registered cost check on shipped transient examples has no case: every shipped species.transport2d example is steady. Measured instead (CPU time, minimum of 6 runs): constant data +0.4 % (median +1.0 %), a smooth callable source and flux ×1.075 (median ×1.066). A fixed run of 34 steps over the pulse above adds 0.88 and warns once.
  - **Cause:** "the step control bounds the local error of each"
  - **Next action:** not documented
  - **Impact:** 2D transport of diluted species with reactions: not established: "tolerances the amount is 1.3e-6 to 1.0e-5 of exact"
- **Item** ([Solution](../packages/galerkin/species_transport.md#solution)): - **Measured for the probe's amendment (same box, 4 × 4 cells unless said, outputs [0, 10] s).** Data that are zero up to rounding (`sin(t)**2 + cos(t)**2 - 1` and `exp(-t)*exp(t) - 1`, values 0 and a few 1e-16) never resolved against their own scale, so every step was halved to the floor (t = 5.7e-7 s after 20 s of wall time); now 0.1 s, no cut, no warning, adaptive or fixed. As the source of a species A beside 1 + 0.5 sin(0.5 t) on a species B: 0.6 s, B within 4.4e-6 of exact, no warning. For `sin(t)**2 + cos(t)**2 - 1` no warning there was first **registered, not met**: its sparse rounding spikes localize in one re-test after its 32-step window (4 cuts), which warned that it changed within [2.14, 5.47] s. It is met after addendum 3 (post hoc): such a re-test warns only when the step's unresolved part also exceeds the datum's tolerance; the P6 pulses, 1e-18 sin² t and the registered amounts are unchanged by it. Since the noise-window change above, such a re-test does not warn at all. 1e-18 sin² t (1 × 1 cell): no warning, −4.65e-4 of exact (−3.1e-3 without the probe). Square waves of 10 Hz and 1000 Hz warn that they switch often after 3.4 s and 3.9 s of wall time; the 10 Hz run goes on to its end in 18 s (11.8 s before), 1.96e-6 off. A pulse of 9 for 0.05 s in one region beside 1000 in the other: 34 cuts, the pulse's amount within 2.5e-5 (missed, −1, against one scale for the body). A flux pulse and a velocity pulse of 0.3 s (the latter in a 2 × 1 channel of 8 × 4 cells, c = 1 at its inlet): within 2.0e-7 and 2.3e-8 (73 and 49 cuts). Hourly outputs and a heater on from 9:00 (2 × 2 cells): the same amount to the bit with the breakpoint or without, 5e-15 of exact (both stopped at the floor before). Rounding noise and then 1 from t = 5 s, inside the noise's window: 3.4e-14, the jump's step leaving the window and the probe cutting for it (50 cuts), no warning (before that change: −4.6e-13 by the error control and one warning naming [0, 5.00001] s).
  - **Cause:** "its sparse rounding spikes localize in one re-test after its 32-step window (4 cuts)"
  - **Next action:** "It is met after addendum 3 (post hoc): such a re-test warns only when the step's unresolved part also exceeds the datum's tolerance"
  - **Impact:** 2D transport of diluted species with reactions: not established: "For `sin(t)**2 + cos(t)**2 - 1` no warning there was first **registered, not met**"
- **Item** ([Solution](../packages/galerkin/species_transport.md#solution)): - **Measured after the noise-window change (post hoc).** Rounding noise `sin(t)**2 + cos(t)**2 - 1` with a pulse of 1 for 2, 3 or 5 s at 12 positions from 20.3 s to 85.1 s, outputs [0, 100] s (4 × 4 cells): as one source, every pulse within 3.5e-7 (it was lost in 35 of 36 runs, without a warning), at most 103 cuts; with the noise in one region and the pulse in the other region of one source, within 1.7e-6, at most 163 cuts; noise alone: no cut, no warning. The only warnings are the step-floor ones that the same runs without the noise give too. As an inward flux of 1 on a tag the case is **registered, not met**: 33 of the 36 runs stop at the step floor with the probe's sentence, with the noise or without it (the flux into the boundary cells jumps by more than the error control accepts at the floor), and the other 3 are within 1.3e-8; a flux pulse of 1e-3 is within 8.4e-8 in all
  - **Cause:** "the flux into the boundary cells jumps by more than the error control accepts at the floor"
  - **Next action:** "What to do at that stop: declare the jump. With the pulse's two switching times as `breakpoint_times`, all"
  - **Impact:** 2D transport of diluted species with reactions: not established: "As an inward flux of 1 on a tag the case is **registered, not met**"
- **Item** ([Validation](../packages/galerkin/species_transport.md#validation)): Id: V8b; Case: Outflow layer, cell Péclet 10, 50 × 1 strip of square cells; Gate: SUPG: nodal values within [0, 1] by 1e-3, nodal error ≤ 1e-2; Galerkin: a node below 0 is the expected observation; Measured: SUPG: min −0.1375, max nodal error 0.1925: **registered, not met**; Galerkin min −1.392: observed as expected
  - **Cause:** "V8b cause: the nodal exactness of SUPG is a 1D property."
  - **Next action:** "Next action: a crosswind or element-diagonal-aware τ, registered as a stage-2 case"
  - **Impact:** 2D transport of diluted species with reactions: not established: "SUPG: min −0.1375, max nodal error 0.1925"

### [species_transport3d.md](../packages/galerkin/species_transport3d.md)

- **Item** ([Validation](../packages/galerkin/species_transport3d.md#validation)): Id: S3a; Case: (4, 8), without SUPG; Gate: L2 order in [1.85, 2.15]; Measured: A 2.155, B 1.790, C 2.271: **registered, not met** (H1 0.98, 0.94, 1.03: met)
  - **Cause:** "On (4, 8) the orders are pre-asymptotic"
  - **Next action:** "Next action: none for this registration; the band is met on the finer pair."
  - **Impact:** 3D transport of diluted species with reactions: not established: "A 2.155, B 1.790, C 2.271"
- **Item** ([Validation](../packages/galerkin/species_transport3d.md#validation)): Id: S3a; Case: (4, 8), with SUPG; Gate: L2 in [1.85, 2.15], H1 in [0.9, 1.1]; Measured: B: L2 1.814, H1 0.895: **registered, not met** (A and C met)
  - **Cause:** "On (4, 8) the orders are pre-asymptotic"
  - **Next action:** "Next action: none for this registration; the band is met on the finer pair."
  - **Impact:** 3D transport of diluted species with reactions: not established: "B: L2 1.814, H1 0.895"
- **Item** ([Validation](../packages/galerkin/species_transport3d.md#validation)): Id: S3c; Case: Transient spatial order with SUPG, one species, the S3b(ii) velocity, n = 4, 8, 16, Δt = T/(2n); Gate: L2 order ≥ 1.85 on both pairs; Measured: errors 1.592, 0.552, 0.435, orders 1.53 and 0.34: **registered, not met**
  - **Cause:** "In the advective form a flux condition at an inflow boundary is not coercive"
  - **Next action:** "Next action: a new registration of S3c with inlet values on the inflow faces."
  - **Impact:** 3D transport of diluted species with reactions: not established: "orders 1.53 and 0.34"
- **Item** ([Validation](../packages/galerkin/species_transport3d.md#validation)): Id: S6a; Case: Cell Péclet 100, the maximum; Gate: max ≤ 1.01 on every level; Measured: SUPG 1.0124 on (20, 2, 2) (1.004 and 0.9994 on the finer levels): **registered, not met**
  - **Cause:** "SUPG's nodal exactness is a 1D property"
  - **Next action:** "Next action: none for this registration"
  - **Impact:** 3D transport of diluted species with reactions: not established: "SUPG 1.0124 on (20, 2, 2)"
- **Item** ([Validation](../packages/galerkin/species_transport3d.md#validation)): Id: S7c; Case: n = 99 (1,000,000 unknowns) by GMRES (study); Gate: peak RSS ≤ 8 GB, time reported; Measured: the process was killed by the memory limit at 13.3 GB resident, before a result: **registered, not met** (no time)
  - **Cause:** "The engine keeps per-tetrahedron arrays for the whole mesh"
  - **Next action:** "Next action: assemble in blocks of elements without the stored per-element operators, then register S7c again."
  - **Impact:** 3D transport of diluted species with reactions: not established: "the process was killed by the memory limit at 13.3 GB resident"
- **Item** ([Validation](../packages/galerkin/species_transport3d.md#validation)): Id: R2; Case: The switching source and flux: the warnings; Gate: the same warnings as the 2D engine; Before: none in 3D; 2D: `LoadResolutionWarning`; Measured: none in 3D; 2D still warns: **registered, not met**
  - **Cause:** "Whether a step lands on the floor at a switch depends on where the steps fall, so the warning is not a property of the data."
  - **Next action:** "none for the engine; a registration of a warning that does not depend on where the steps fall would be one for both engines."
  - **Impact:** 3D transport of diluted species with reactions: not established: "none in 3D; 2D still warns"
- **Item** ([Validation](../packages/galerkin/species_transport3d.md#validation)): Injection: I1, the SUPG mass term dropped; Gate: S3b (ii) and S3c must fail; Outcome: S3b (ii): orders 2.07, 2.04, 2.03, the gate passes: **registered, not met** (not detected). S3c fails with and without it (with it: errors 0.656, 0.101, 0.175, orders 2.70, −0.80). Post hoc check P1 detects it (below)
  - **Cause:** "dropping the SUPG mass changes the spatial discretization, not the time order"
  - **Next action:** "Next action: run P1 in the study whenever SUPG's time terms change"
  - **Impact:** 3D transport of diluted species with reactions: not established: "S3b (ii): orders 2.07, 2.04, 2.03, the gate passes"
- **Item** ([Validation](../packages/galerkin/species_transport3d.md#validation)): Injection: I3, an ILU without fill (`fill_factor` 1); Gate: S7b's GMRES must miss the tolerance in the cap, or take ≥ 5× the time; Outcome: reached the tolerance in 3.6 s, against 6.9 s with the shipped ILU: **registered, not met** (not detected). No test guards it (below)
  - **Cause:** "so neither an iteration bound nor a time bound separates it from the shipped one"
  - **Next action:** "Next action: none; what I3 would break, the solution, is guarded by S7's equality to the direct solve."
  - **Impact:** 3D transport of diluted species with reactions: not established: "No test guards it"

### [stokes.md](../packages/galerkin/stokes.md)

- **Item** ([Units and thin domains](../packages/galerkin/stokes.md#units-and-thin-domains)): Check (registered 2026-12-23): Developed channel flow, length over gap `r` from 1 to `1e12`, viscosity over gap `1e-9` to `1e15 Pa s/m`, three kinds of ends; Criterion: velocity error at most `1e-15 r + 1e-12`, or refused; Measured: `3e-12` at `1e4`, `4e-10` at `1e6`, `3e-6` at `1e10`; mostly refused at `1e12`: met. **At `r = 1e8` and `1e7`: registered, not met** (up to `1.34e-7` against `1.00e-7`; the bound was set from a value rounded to one digit. At `1e7`, `1.15e-8` against `1.00e-8` with OpenBLAS's AVX2 kernels, `5.6e-9` with AVX-512)
  - **Cause:** "the bound was set from a value rounded to one digit"
  - **Next action:** not documented
  - **Impact:** 2D Stokes flow (Taylor–Hood): not established: "**At `r = 1e8` and `1e7`: registered, not met** (up to `1.34e-7` against `1.00e-7`"
- **Item** ([Error of the pressure](../packages/galerkin/stokes.md#error-of-the-pressure)): Check (registered 2026-12-23 before the implementation; the thresholds set knowing a prototype's measurements): 152 chosen regions (the first version, one residual): bulk with a channel in 2D and 3D, two layers, developed channels, Couette, hydrostatic and uniform flow, lid corners refined to `5e-5`, Navier–Stokes at Re 1 and 100, one step of a two-phase flow with ratios of 1000; Criterion: an error over `1e-3` of the scale always reported, one under `1e-6` never; Measured: none missed, none false: met. **Registered, not met beyond these**: two independent reviews found 9 of 3,990 random regions, and 19 of 547 renumberings of one mesh, missed. The four samples answer that
  - **Cause:** "One residual alone can be small by chance just where the system is sensitive."
  - **Next action:** "three roundings of the size every row can have (its sum of absolute terms times `2^-52`) with random signs"
  - **Impact:** 2D Stokes flow (Taylor–Hood): not established: "an error over `1e-3` of the scale always reported"
- **Item** ([Error of the pressure](../packages/galerkin/stokes.md#error-of-the-pressure)): Check (registered 2026-12-23 before the implementation; the thresholds set knowing a prototype's measurements): CPU time added to a 64×64 Stokes solve; Criterion: at most 1 %, with four samples at most 5 %; Measured: 3.8 % (median of 7): met. One residual: first 4.2 %, not met, then 0.86 %
  - **Cause:** "One residual: first 4.2 %, not met"
  - **Next action:** "with four samples at most 5 %"
  - **Impact:** 2D Stokes flow (Taylor–Hood): not established: "CPU time added to a 64×64 Stokes solve"
- **Item** ([Axisymmetric form](../packages/galerkin/stokes.md#axisymmetric-form)): Case: Injection: the axis condition off; Criterion: must break the manufactured case; Measured: **not met**: still converges at 2.90 and 2.98
  - **Cause:** "Its large quadrature value acts as a weak penalty on `u_r` at the axis, which explains why turning the condition off does not break the case."
  - **Next action:** "The same injection, registered next attempt on a new manufactured solution"
  - **Impact:** 2D Stokes flow (Taylor–Hood): not established: "Injection: the axis condition off; Criterion: must break the manufactured case"
- **Item** ([Axisymmetric form](../packages/galerkin/stokes.md#axisymmetric-form)): Case: The same injection, registered next attempt on a new manufactured solution (`psi = r² (1 - r²) cos(2 z)`, `n = 8, 16, 32`), with a threshold on the axis values of `u_r` derived from the hoop and viscous diagonals before the run; Criterion: the axis values of `u_r` or the H1 order must reveal the missing condition; Measured: **not met**: orders unchanged (L2 2.97 / 2.99, H1 1.99 / 2.00), largest axis `u_r` `6.5e-6` at `n = 32`, below its threshold
  - **Cause:** "Its large quadrature value acts as a weak penalty on `u_r` at the axis, which explains why turning the condition off does not break the case."
  - **Next action:** not documented
  - **Impact:** 2D Stokes flow (Taylor–Hood): not established: "the axis values of `u_r` or the H1 order must reveal the missing condition"
- **Item** ([Limits](../packages/galerkin/stokes.md#limits)): - Axisymmetric form: the convergence orders do not show a missing axis condition `u_r = 0`. Two registered injections that turn it off were not met: on these smooth cases the hoop term's large axis entries act as a penalty that holds `u_r` near zero by itself, so the condition and its absence give the same orders. The condition is always imposed; a test that reads `u_r` on the axis detects its absence. The registered sphere-drag order was not met on the first ladder (1.51) and met on the registered next ladder (1.82, 1.94); the first verdict stands.
  - **Cause:** "on these smooth cases the hoop term's large axis entries act as a penalty that holds `u_r` near zero by itself, so the condition and its absence give the same orders"
  - **Next action:** "a test that reads `u_r` on the axis detects its absence"
  - **Impact:** 2D Stokes flow (Taylor–Hood): not established: "Two registered injections that turn it off were not met"

### [stokes3d.md](../packages/galerkin/stokes3d.md)

- **Item** ([Limits](../packages/galerkin/stokes3d.md#limits)): - The pressure block is weakly felt: scaling `P_p` by 100 raised the count only 1.59 times (registered: at least 2 times, **not met**).
  - **Cause:** "Cause (post hoc, 2026-12-22): not identified."
  - **Next action:** not documented
  - **Impact:** 3D Stokes flow on Taylor–Hood tetrahedra: not established: "scaling `P_p` by 100 raised the count only 1.59 times (registered: at least 2 times, **not met**)"
- **Item** ([Limits](../packages/galerkin/stokes3d.md#limits)): - **Iteration growth with the first factor.** With the incomplete factor first registered (drop tolerance 1e-4, fill factor 10) the count grew faster than predicted: 118, 145 and 590 iterations for D2 at n = 4, 8 and 16 (registered: n = 16 at most 3 times n = 4, **not met**). A retry at drop 1e-6, fill 30 also failed on a duct of aspect 0.75 (3.62 times; gate 3). A diagnosis found that the incomplete factor stops resembling the scalar stiffness at n = 16, and the factor without dropping, registered next, meets the gate (see Validation). It is the default now.
  - **Cause:** "the incomplete factor stops resembling the scalar stiffness at n = 16"
  - **Next action:** "the factor without dropping, registered next, meets the gate (see Validation)"
  - **Impact:** 3D Stokes flow on Taylor–Hood tetrahedra: not established: "118, 145 and 590 iterations for D2 at n = 4, 8 and 16 (registered: n = 16 at most 3 times n = 4, **not met**)"
- **Item** ([Validation](../packages/galerkin/stokes3d.md#validation)): - **Flow rate.** At n = 16 the gate was ≤ 1e-4. The aspect-2 duct gives −1.17e-4, so **this clause is not met** (prediction about 1e-5). The failing assertion is kept in a separate commit outside the batch. The square duct at n = 16 is not evaluable, and neither is its wall-shear report.
  - **Cause:** "The flow-rate error converges fast but with a large constant"
  - **Next action:** not documented
  - **Impact:** 3D Stokes flow on Taylor–Hood tetrahedra: not established: "**Flow rate.** At n = 16 the gate was ≤ 1e-4. The aspect-2 duct gives −1.17e-4"
- **Item** ([Iterative solver (MINRES)](../packages/galerkin/stokes3d.md#iterative-solver-minres)): - **Injection checks.** An identity preconditioner raises the D2 n = 8 count from 145 to 4,298 (gate: at least 5 times, met). Scaling the pressure block by 100 raises it to 230 (1.59 times; gate: at least 2 times, **not met**; kept as a failing assertion in a separate commit outside the batch). A constant scale only moves the negative eigenvalue cluster of the preconditioned system toward zero, which MINRES barely feels. An injection registered after that failure scales the pressure block by 100 on the vertices with x < 0.5 only, which widens the cluster: 145 to 901 iterations (6.21 times; gate at least 2 times, met; predicted 3–10). A pressure block built with mu = 1 on the region table mu = (1, 3) raises the count only 1.40 times (reported), so such a bug is not caught.
  - **Cause:** "A constant scale only moves the negative eigenvalue cluster of the preconditioned system toward zero, which MINRES barely feels."
  - **Next action:** "An injection registered after that failure scales the pressure block by 100 on the vertices with x < 0.5 only"
  - **Impact:** 3D Stokes flow on Taylor–Hood tetrahedra: not established: "Scaling the pressure block by 100 raises it to 230 (1.59 times; gate: at least 2 times, **not met**"
- **Item** ([Iterative solver (MINRES)](../packages/galerkin/stokes3d.md#iterative-solver-minres)): - Iteration growth: 118, 145, 590 for n = 4, 8, 16 (gate: at most 3 times from n = 4 to 16, **not met**; kept as a failing assertion in a separate commit outside the batch).
  - **Cause:** "The cause is the fill cap, not the drop tolerance"
  - **Next action:** "Iteration growth with the factor without dropping (registered after the two failures above)."
  - **Impact:** 3D Stokes flow on Taylor–Hood tetrahedra: not established: "Iteration growth: 118, 145, 590 for n = 4, 8, 16 (gate: at most 3 times from n = 4 to 16, **not met**"

### [stress_recovery.md](../packages/galerkin/stress_recovery.md)

- **Item** ([In documents](../packages/galerkin/stress_recovery.md#in-documents)): Criterion: within 2 % and told: at most 5 %; 3D: 3 of 45: **registered, not met**; 2D: 0 of 176
  - **Cause:** "told for their `uneven_ratio`"
  - **Next action:** "Next: nothing is planned"
  - **Impact:** Too stiff linear cells (stress recovery): not established: "within 2 % and told: at most 5 %"

### [structural_connections3d.md](../packages/galerkin/structural_connections3d.md)

- **Item** ([Validation](../packages/galerkin/structural_connections3d.md#validation)): H1; Check: the same at ν = 0.45; Result: **registered, not met**: order 1.679 (force) and 1.627 (distributing), gate 1.7; 1.809 (moment) meets it. scikit-fem gives the same errors on the same meshes to 1e-9, so linear tetrahedra are not yet in their asymptotic range this close to incompressibility
  - **Cause:** "linear tetrahedra are not yet in their asymptotic range this close to incompressibility"
  - **Next action:** "Use ten-node tetrahedra when ν approaches 0.5."
  - **Impact:** Bolt preload, links and point springs of 3D solids: not established: "the same at ν = 0.45"
- **Item** ([Validation](../packages/galerkin/structural_connections3d.md#validation)): Q3; Check: the same: error of the worst of three modes at 16 divisions; Result: **registered, not met**: 9.5e-6 to 2.2e-5, gate 1e-5; three of the six cases are above it. At 32 divisions all are at most 1.4e-6
  - **Cause:** "The gate at 16 divisions was set too low for the third mode."
  - **Next action:** "Use 32 divisions where 1e-5 is needed."
  - **Impact:** Bolt preload, links and point springs of 3D solids: not established: "error of the worst of three modes at 16 divisions"

### [structural_harmonic3d.md](../packages/galerkin/structural_harmonic3d.md)

- **Item** ([Forced vibration of a supported 3D solid](../packages/galerkin/structural_harmonic3d.md#forced-vibration-of-a-supported-3d-solid)): On all but small and slender meshes the complex symmetric matrix of each frequency is factored with diagonal pivots in a nested-dissection order made once from the node positions, and every solve takes one step of iterative refinement: one frequency on 11,000 nodes went from 18 to 6.7 s and from 1.19 to 0.83 GB. A factor that fails its pivot test or a check solve is made again in SciPy's default ordering, as before 2026-12-24, and so is that of a system within 1e-12 of singular. The refusals at an undamped natural frequency were the same in 144 cases within 1e-9 of one. Results changed by rounding, by at most 7e-13 of the largest value on compact solids. On thin plates (thickness 0.002 to 0.03 of the length) they changed by up to 4.5e-7: the criterion registered for the change, 1e-10, is **registered, not met** there. Those systems are ill-conditioned: in 60 plate solves the previous factor was off by up to 5.0e-7 and the new one by up to 3.0e-7 from an iteratively refined solution, the new one closer in 37 and more than twice as far in 8 (on another processor kernel 35 and 11).
  - **Cause:** "Those systems are ill-conditioned"
  - **Next action:** not documented
  - **Impact:** Forced vibration of a supported 3D solid: not established: "On thin plates (thickness 0.002 to 0.03 of the length) they changed by up to 4.5e-7"
- **Item** ([Slender bodies](../packages/galerkin/structural_harmonic3d.md#slender-bodies)): Check: Range: 0, 0.5, 0.99, 1.01 and 2.5 times the first frequency; Criterion: no refusal; Measured: **registered, not met**: 12 of 840 refused as "numerically singular", an undamped cantilever of ratio 5000 at a Poisson ratio of 0.49 within 1 % of its resonance
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Forced vibration of a supported 3D solid: not established: "no refusal"
- **Item** ([Slender bodies](../packages/galerkin/structural_harmonic3d.md#slender-bodies)): Check: Estimate; Criterion: no error above 1e−12 is more than 10 times it; Measured: **registered, not met**: 2 of 372 corrected frequencies, errors 7.9e−12 and 3.9e−11 with estimates of 4.0e−13 and 5.7e−13
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Forced vibration of a supported 3D solid: not established: "no error above 1e−12 is more than 10 times it"
- **Item** ([Beside a resonance](../packages/galerkin/structural_harmonic3d.md#beside-a-resonance)): Check: Error of an accepted answer; Criterion: ≤ 1e−7 of the displacement; Measured: **registered, not met** by 71 of 6090 answers, all with a damping ratio of 1e−8 or 1e−6, from 300 thicknesses on and within 1e−6 of the resonance: up to 1.2e−6, each reported in `rounding_correction` to within a factor of 8.9. Undamped: at most 5.8e−8. Without a reported correction: at most 1.1e−8
  - **Cause:** "are the rounding of the element stresses themselves, multiplied by the resonance"
  - **Next action:** "Give the damping, or compare two meshes and two nearby frequencies."
  - **Impact:** Forced vibration of a supported 3D solid: not established: "≤ 1e−7 of the displacement"
- **Item** ([Beside a resonance](../packages/galerkin/structural_harmonic3d.md#beside-a-resonance)): Check: Refusals up to 1000 thicknesses, 1e−5 or more from the resonance; Criterion: none; Measured: **registered, not met**: 60 undamped solves, from 300 thicknesses on, refused as "numerically singular", as before
  - **Cause:** "It counts the rounding of the assembled matrices, although the correction could resolve many of these."
  - **Next action:** "Give the damping, or move the frequency."
  - **Impact:** Forced vibration of a supported 3D solid: not established: "none"
- **Item** ([Beside a resonance](../packages/galerkin/structural_harmonic3d.md#beside-a-resonance)): Check: Estimate; Criterion: no error above 1e−11 is more than 10 times it; Measured: **registered, not met**: 2 answers, errors of 6.2e−9 and 8.6e−9 with estimates of 5.5e−10 and 7.7e−10
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Forced vibration of a supported 3D solid: not established: "no error above 1e−11 is more than 10 times it"
- **Item** ([Beside a resonance](../packages/galerkin/structural_harmonic3d.md#beside-a-resonance)): Check: Metres and millimetres; Criterion: same decision; Measured: **registered, not met**: in 131 of 3360 pairs one is corrected and the other is not; no pair has one refused
  - **Cause:** "depends on the last digits of the coordinates, and so on the unit of length"
  - **Next action:** not documented
  - **Impact:** Forced vibration of a supported 3D solid: not established: "same decision"
- **Item** ([On ten-node tetrahedra and against the solver before](../packages/galerkin/structural_harmonic3d.md#on-ten-node-tetrahedra-and-against-the-solver-before)): - **registered, not met**: accepted answers right to 1e−6 on ten-node tetrahedra; 2 of 317 are not.
  - **Cause:** "are the rounding of the element stresses themselves, multiplied by the resonance"
  - **Next action:** "Give the damping, or move the frequency."
  - **Impact:** Forced vibration of a supported 3D solid: not established: "accepted answers right to 1e−6 on ten-node tetrahedra"
- **Item** ([On ten-node tetrahedra and against the solver before](../packages/galerkin/structural_harmonic3d.md#on-ten-node-tetrahedra-and-against-the-solver-before)): - **registered, not met**: no refusal up to 1000 thicknesses and 1e−4 or more from the resonance on ten-node tetrahedra; 20 of 205 undamped solves from 168 thicknesses on are "numerically singular". On linear tetrahedra there is none.
  - **Cause:** "counts the rounding of the assembled matrices, which is larger for ten-node tetrahedra"
  - **Next action:** "Give the damping, or move the frequency."
  - **Impact:** Forced vibration of a supported 3D solid: not established: "no refusal up to 1000 thicknesses and 1e−4 or more from the resonance on ten-node tetrahedra"
- **Item** ([On ten-node tetrahedra and against the solver before](../packages/galerkin/structural_harmonic3d.md#on-ten-node-tetrahedra-and-against-the-solver-before)): - **registered, not met**: no error more than 10 times its estimate; one of 1.6e−7 with an estimate of 8.1e−9. A review (1453 solves of eight other bodies) found 4 on one CPU kernel and 7 on another, up to 27 times, all with a damping ratio of at most 1e−8 and within 1e−5 of the resonance. Of all its answers 2 and 4 are off by more than 1e−6 without a warning, by 1.1e−6 and 3.1e−6 at most, within 1e−7 of it.
  - **Cause:** not documented
  - **Next action:** "Give the damping, or move the frequency."
  - **Impact:** Forced vibration of a supported 3D solid: not established: "no error more than 10 times its estimate"
- **Item** ([On ten-node tetrahedra and against the solver before](../packages/galerkin/structural_harmonic3d.md#on-ten-node-tetrahedra-and-against-the-solver-before)): - **registered, not met**: at most 10 % more time for a frequency without a correction. At 5,535 unknowns it took 10 to 21 % more, at 14,739 on linear tetrahedra 8 to 9 %, at 10,125 on ten-node ones it was within the scatter of 3 %: the added solve and element forces are a smaller part of a larger factorization.
  - **Cause:** "the added solve and element forces are a smaller part of a larger factorization"
  - **Next action:** not documented
  - **Impact:** Forced vibration of a supported 3D solid: not established: "at most 10 % more time for a frequency without a correction"

### [structural_modes3d.md](../packages/galerkin/structural_modes3d.md)

- **Item** ([Slender bodies](../packages/galerkin/structural_modes3d.md#slender-bodies)): **Registered, not met:** the estimate was to agree within 1e-3 when the same bar is solved in metres, millimetres and micrometres. It contains the residual that rounding happens to leave, and that differs: the estimates differ by up to 50 %, and at a ratio of 1000 by 0.85 % against 1.01 %, so that the warning can depend on the unit. No bar in the table was accepted in one unit and refused in another.
  - **Cause:** "It contains the residual that rounding happens to leave, and that differs"
  - **Next action:** not documented
  - **Impact:** Natural frequencies of a supported 3D solid: not established: "the estimate was to agree within 1e-3 when the same bar is solved in metres, millimetres and micrometres"

### [structural_state_space3d.md](../packages/galerkin/structural_state_space3d.md)

- **Item** ([Validation](../packages/galerkin/structural_state_space3d.md#validation)): Case: The same, beam with a tip mass; Reference: beam theory; Measured: 9 %; Criterion: 1e-2: not met, see below
  - **Cause:** "beam theory leaves out shear and the held cross-section"
  - **Next action:** not documented
  - **Impact:** State-space models of structures: not established: "The same, beam with a tip mass"
- **Item** ([Validation](../packages/galerkin/structural_state_space3d.md#validation)): **Registered, not met:** the response of the beam with a tip mass was to agree with beam theory within 1 % of its largest value. It is off by 9 % on 40 cells and 19 % on 20, at the first resonance. The first frequencies differ by 0.24 %, since beam theory leaves out shear and the held cross-section, and a resonance with 2 % damping amplifies that difference many times.
  - **Cause:** "beam theory leaves out shear and the held cross-section"
  - **Next action:** not documented
  - **Impact:** State-space models of structures: not established: "the response of the beam with a tip mass was to agree with beam theory within 1 % of its largest value"
- **Item** ([Validation](../packages/galerkin/structural_state_space3d.md#validation)): **Registered, not met:** a finer linear mesh of the pad, 20 × 50 × 50 cells at a Poisson ratio of 0.49 (about 164,000 components), was expected to give a `LockingWarning`. It gave none. The expectation was wrong: with that mesh the plate moves only 1.2 % less than with quadratic tetrahedra on 4 × 24 × 24 cells. With 4 × 16 × 16 linear cells it moves 11 % less, also without a warning (it gives one since the limit was lowered, see below); with 2 × 8 × 8 it moves 29 % less, with one. The large mesh was run once, outside the tests, without the error estimate, whose factors did not fit in 11 GB.
  - **Cause:** "The expectation was wrong"
  - **Next action:** not documented
  - **Impact:** State-space models of structures: not established: "With 4 × 16 × 16 linear cells it moves 11 % less, also without a warning"
- **Item** ([Linear tetrahedra](../packages/galerkin/structural_state_space3d.md#linear-tetrahedra)): **Registered, not met:** every case that is 10 % or more too stiff was to warn, also those held out. The pad at 0.47 is 12 % too stiff and gives no warning, since the estimate is 9 %. The limit was not moved after this result.
  - **Cause:** "since the estimate is 9 %"
  - **Next action:** not documented
  - **Impact:** State-space models of structures: not established: "every case that is 10 % or more too stiff was to warn"
- **Item** ([Very slender bodies](../packages/galerkin/structural_state_space3d.md#very-slender-bodies)): **Registered, not met:** no estimate was to become smaller when the lowest resonance was added. For the shipped arm with a limit of 30 kHz the largest fell from 2.2e-5 to 1.6e-5. The estimate is relative to the largest response, which is at that resonance and was not seen before.
  - **Cause:** "The estimate is relative to the largest response, which is at that resonance and was not seen before"
  - **Next action:** not documented
  - **Impact:** State-space models of structures: not established: "no estimate was to become smaller when the lowest resonance was added"
- **Item** ([Very slender bodies](../packages/galerkin/structural_state_space3d.md#very-slender-bodies)): **Registered, not met:** the responses of the shipped example `state_space_arm` were to stay within 1e-9 of those before this change. One differs by 1.2e-9 at the first resonance. The earlier result is itself 1.1e-9 away from the 80-bit one, the new one 2.9e-10.
  - **Cause:** "The earlier result is itself 1.1e-9 away from the 80-bit one"
  - **Next action:** not documented
  - **Impact:** State-space models of structures: not established: "were to stay within 1e-9 of those before this change"

### [structural_transient3d.md](../packages/galerkin/structural_transient3d.md)

- **Item** ([Too few time steps](../packages/galerkin/structural_transient3d.md#too-few-time-steps)): - **registered, not met**: at most 5 % of the histories off by more than 20 % stay silent. In an independent check on bodies in which several modes mix (angles, plates held on two edges, a bar with a heavy tip, frames; step loads, releases and initial velocities) 67 of 962 did (7 %), under step loads 20 of 273, off by up to 33 %. None of 170 within 10 % was told. The estimate has one period for the whole motion.
  - **Cause:** "The estimate has one period for the whole motion."
  - **Next action:** "Halve it once and compare."
  - **Impact:** Transient structural response in 3D: not established: "at most 5 % of the histories off by more than 20 % stay silent"
- **Item** ([Slender bodies](../packages/galerkin/structural_transient3d.md#slender-bodies)): Check: Estimate; Criterion: no error above 1e-12 is more than 10 times it; Measured: **registered, not met**: one of 329 corrected paths, an error of 2.0e-12 with an estimate of 1.9e-13
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Transient structural response in 3D: not established: "no error above 1e-12 is more than 10 times it"

### [submodel3d.md](../packages/galerkin/submodel3d.md)

- **Item** ([Validation](../packages/galerkin/submodel3d.md#validation)): **Registered, not met:** the flux error at the insulated hole was to fall at each refinement. With the cut at 1.5a it went 5.1e-4, 1.6e-4, 2.0e-4. The flux was averaged over the two sides of the plate, whose errors of about 0.7 % have opposite signs and nearly cancel, so the small remainder does not show the convergence. The worse side alone (a reading chosen after the result) falls at every refinement and stays within 1 % for all three cuts.
  - **Cause:** "whose errors of about 0.7 % have opposite signs and nearly cancel"
  - **Next action:** not documented
  - **Impact:** Submodelling: a fine piece of a coarse model: not established: "the flux error at the insulated hole was to fall at each refinement"
- **Item** ([Validation](../packages/galerkin/submodel3d.md#validation)): Case: The same with three earlier forms of the rule, a draw of 40 each; Criterion: no warning; Measured: **1 of 40 in each draw, not met**
  - **Cause:** "one false warning in 40 each, from a piece hardly finer than the global mesh and twice from a rule for body forces given twice, which is gone"
  - **Next action:** "With the final rule the earlier draws have no false warning either and miss nothing"
  - **Impact:** Submodelling: a fine piece of a coarse model: not established: "The same with three earlier forms of the rule, a draw of 40 each"

### [thermal3d.md](../packages/galerkin/thermal3d.md)

- **Item** ([API and SI units](../packages/galerkin/thermal3d.md#api-and-si-units)): - Registered, not met: the correction changes the flux alone. With the iteration, 5 of 783 answers changed their temperatures too.
  - **Cause:** "In those 5 the iteration did not accept the correction and the direct solve followed"
  - **Next action:** not documented
  - **Impact:** Steady heat conduction on tetrahedral meshes: not established: "the correction changes the flux alone"
- **Item** ([Iteration for the ten-node solve](../packages/galerkin/thermal3d.md#iteration-for-the-ten-node-solve)): `tests/galerkin/test_thermal3d_p2_g3prime.py` holds the registered balance gate G3': the iterated result's `relative_conservation_residual` is at most max(1e-11, 2 B_ex), B_ex being that of the same call with every system answered by the exact solution of the assembled system (the balance error's floor is the rounding of the free residual rates). CI runs Q1 (the harmonic field) and Q2 (two solids, conductivity ratio 1e8) at n = 14 with both preconditioners; every registered row (Q1 n = 14 to 26, Q2 ratio 1e4 and 1e8 at n = 14 and 18, Q3 a middle layer of ratio 1e8 at n = 16) runs with `OPENPHYSICS_P2_G3PRIME_ALL=1` (about 8 GB for the Q1 n = 26 reference). The registration's fault injection (refusals off, accepted iterates scaled by 1 + 1e-6) is asserted only where it is caught, Q1 n = 14. Registered, not met: G3' injection Q2r8-14 not caught (the injected run's balance 5.15e-15 is not above the threshold 1e-11; the exact solution's is 7.46e-15); it is not asserted.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Steady heat conduction on tetrahedral meshes: not established: "G3' injection Q2r8-14 not caught"

### [thermal_elastohydrodynamic.md](../packages/galerkin/thermal_elastohydrodynamic.md)

- **Item** ([Registered criteria not met](../packages/galerkin/thermal_elastohydrodynamic.md#registered-criteria-not-met)): Gate: T4, `U`/1e-11 = 5, 13.466 and 20: 0.9516, 0.9108, 0.8810; Bound: 0.02; Result: **registered, not met**: 0.9716, 0.8827, 0.8030
  - **Cause:** "No explanation was found"
  - **Next action:** not documented
  - **Impact:** Elastohydrodynamic lubrication: the line contact with heat: not established: "T4, `U`/1e-11 = 5, 13.466 and 20"
- **Item** ([Registered criteria not met](../packages/galerkin/thermal_elastohydrodynamic.md#registered-criteria-not-met)): Gate: T5b, 2.5 m/s, `S` = 1.5: largest rise 23.74 K, friction 0.022; Bound: 10 %; Result: **registered, not met**: 38.7 K, 0.029
  - **Cause:** "the paper disagrees with its own equations there"
  - **Next action:** not documented
  - **Impact:** Elastohydrodynamic lubrication: the line contact with heat: not established: "T5b, 2.5 m/s, `S` = 1.5: largest rise 23.74 K, friction 0.022"
- **Item** ([Registered criteria not met](../packages/galerkin/thermal_elastohydrodynamic.md#registered-criteria-not-met)): Gate: T5c, 0.5 m/s, `S` = 1.5: largest rise 12.60 K; Bound: 10 %; Result: **registered, not met**: 21.2 K
  - **Cause:** "the paper disagrees with its own equations there"
  - **Next action:** not documented
  - **Impact:** Elastohydrodynamic lubrication: the line contact with heat: not established: "T5c, 0.5 m/s, `S` = 1.5: largest rise 12.60 K"
- **Item** ([Registered criteria not met](../packages/galerkin/thermal_elastohydrodynamic.md#registered-criteria-not-met)): Gate: T5d, across the film at the largest pressure, 2.5 m/s, `S` = 1.5: 364, 376.5, 373.5 K; Bound: 2 K; Result: **registered, not met**: 369.8, 391.4, 385.4 K
  - **Cause:** "the paper disagrees with its own equations there"
  - **Next action:** not documented
  - **Impact:** Elastohydrodynamic lubrication: the line contact with heat: not established: "T5d, across the film at the largest pressure"
- **Item** ([Registered criteria not met](../packages/galerkin/thermal_elastohydrodynamic.md#registered-criteria-not-met)): Gate: T5e, 2.5 m/s, `S` = 0.25: hottest layer 360 K; Bound: 1 K; Result: **registered, not met**: 361.5 K
  - **Cause:** "1 K is tight between two calculations"
  - **Next action:** not documented
  - **Impact:** Elastohydrodynamic lubrication: the line contact with heat: not established: "hottest layer 360 K"
- **Item** ([Registered criteria not met](../packages/galerkin/thermal_elastohydrodynamic.md#registered-criteria-not-met)): Gate: T6, separate code, the contacts of G at `U`/1e-11 = 3 and above; Bound: 1 %; Result: **registered, not met**: 1.1 to 2.6 %
  - **Cause:** "much of the heat is made far upstream"
  - **Next action:** not documented
  - **Impact:** Elastohydrodynamic lubrication: the line contact with heat: not established: "T6, separate code, the contacts of G"
- **Item** ([Registered criteria not met](../packages/galerkin/thermal_elastohydrodynamic.md#registered-criteria-not-met)): Gate: T7, separate code, energy at the pressure spike, the contacts of G; Bound: 2 % of the largest term; Result: **registered, not met**: 3.8 to 37 %; 4 to 34 % after the change named below
  - **Cause:** "the spike of a Barus oil is a few columns wide, and the check takes differences across it"
  - **Next action:** "A finer grid at the spike is what this needs"
  - **Impact:** Elastohydrodynamic lubrication: the line contact with heat: not established: "energy at the pressure spike, the contacts of G"
- **Item** ([A thinning oil: tried and left out](../packages/galerkin/thermal_elastohydrodynamic.md#a-thinning-oil-tried-and-left-out)): Gate: F4, 12 unseen points: how many within 0.5 to 1.5 of the measured friction; rms; Without thinning: 11; 0.39; Bound: 9; 0.39; With thinning: **registered, not met**: 8; 0.63
  - **Cause:** "The gates judge the law together with Roelands' pressure law, on smooth disks"
  - **Next action:** "the solver offers no such option"
  - **Impact:** Elastohydrodynamic lubrication: the line contact with heat: not established: "F4, 12 unseen points"
- **Item** ([A thinning oil: tried and left out](../packages/galerkin/thermal_elastohydrodynamic.md#a-thinning-oil-tried-and-left-out)): Gate: F1, a second oil, 11 points: the same; Without thinning: 9; 0.41; Bound: 9; 0.41; With thinning: **registered, not met**: 7; 0.73
  - **Cause:** "The gates judge the law together with Roelands' pressure law, on smooth disks"
  - **Next action:** "the solver offers no such option"
  - **Impact:** Elastohydrodynamic lubrication: the line contact with heat: not established: "F1, a second oil, 11 points"
- **Item** ([A thinning oil: tried and left out](../packages/galerkin/thermal_elastohydrodynamic.md#a-thinning-oil-tried-and-left-out)): Gate: F2, friction against slip, 10 points: the same; Without thinning: 7; 0.71; Bound: 8; 0.35; With thinning: **registered, not met**: 9; 0.41
  - **Cause:** "The gates judge the law together with Roelands' pressure law, on smooth disks"
  - **Next action:** "the solver offers no such option"
  - **Impact:** Elastohydrodynamic lubrication: the line contact with heat: not established: "F2, friction against slip, 10 points"
- **Item** ([A thinning oil: tried and left out](../packages/galerkin/thermal_elastohydrodynamic.md#a-thinning-oil-tried-and-left-out)): Gate: F3, friction at 0.5 % slip over that at 5 %, 1.4 GPa, measured 0.47; Without thinning: 2.03; Bound: 0.25 to 0.75; With thinning: **registered, not met**: 0.97
  - **Cause:** "The gates judge the law together with Roelands' pressure law, on smooth disks"
  - **Next action:** "the solver offers no such option"
  - **Impact:** Elastohydrodynamic lubrication: the line contact with heat: not established: "F3, friction at 0.5 % slip over that at 5 %"
- **Item** ([A thinning oil: tried and left out](../packages/galerkin/thermal_elastohydrodynamic.md#a-thinning-oil-tried-and-left-out)): Gate: S2, flow between plates against quadrature, the limit of 16, 32 and 64 layers, 8 cases; Without thinning: ; Bound: 1e-6; With thinning: **registered, not met**: 1.4e-6 in one case, `n` = 0.3
  - **Cause:** "the miss lies in the extrapolation of the check"
  - **Next action:** "the solver offers no such option"
  - **Impact:** Elastohydrodynamic lubrication: the line contact with heat: not established: "S2, flow between plates against quadrature"

### [thermal_mechanical_workflow.md](../packages/galerkin/thermal_mechanical_workflow.md)

- **Item** ([Validation](../packages/galerkin/thermal_mechanical_workflow.md#validation)): Check: b = 1.2 with ω = 0.5, 40 × 8; Criterion: gap error ≤ 5e-5; increment ratios against 1 − ω(1 + b) = −0.1 within 1e-6; Result: gap 2.06e-5, met; ratios 1.3e-6 and 6.4e-6: registered, not met
  - **Cause:** "The relaxed factor −0.1 magnifies that about six times, so the deviations are 1.3e-6 and 6.4e-6. They fall with the mesh: 7.0e-6 and 3.5e-5 on 20 × 4, 1.8e-7 and 9.3e-7 on 80 × 16."
  - **Next action:** "The criterion stays as registered; changing it, for example to a finer mesh, is left to a decision of the user."
  - **Impact:** Explicit steady heat → thermoelastic mechanics: not established: "ratios 1.3e-6 and 6.4e-6"

### [thermal_nonlinear_conductivity.md](../packages/galerkin/thermal_nonlinear_conductivity.md)

- **Item** ([Validation](../packages/galerkin/thermal_nonlinear_conductivity.md#validation)): Gate: N1; Case: Kirchhoff slab 1 × 0.1 m, k = 10 (1 + 2e-3 (T − 300 K)), 300 → 600 K, (n, 2), n = 8 … 64; Threshold: finest ≤ 1e-6 ΔT and order ≥ 1.8, or ≤ 1e-9 ΔT at every n; Measured: 3.4e-6; orders 0.95, 0.92, 0.99; **registered, not met**: 3.4e-6 > 1e-6 ΔT and order 0.99 < 1.8
  - **Cause:** "the meshes limit them, not the solve."
  - **Next action:** "gates on a varying k use meshes refined in every direction, as M1–M3 and T2 do."
  - **Impact:** Temperature-dependent conductivity in steady heat: not established: "N1; Case: Kirchhoff slab 1 × 0.1 m, k = 10 (1 + 2e-3 (T − 300 K)), 300 → 600 K, (n, 2), n = 8 … 64; Threshold: finest ≤ 1e-6 ΔT and order ≥ 1.8, or ≤ 1e-9 ΔT at every n"
- **Item** ([Validation](../packages/galerkin/thermal_nonlinear_conductivity.md#validation)): Gate: N2; Case: the same slab, k = 10 exp(2e-3 (T − 300 K)); Threshold: finest ≤ 1e-5 ΔT, order ≥ 1.8; Measured: 2.4e-6; orders 1.52, 1.28, 1.13; **registered, not met**: order 1.13 < 1.8 (the magnitude passes)
  - **Cause:** "the meshes limit them, not the solve."
  - **Next action:** "gates on a varying k use meshes refined in every direction, as M1–M3 and T2 do."
  - **Impact:** Temperature-dependent conductivity in steady heat: not established: "order 1.13 < 1.8"
- **Item** ([Validation](../packages/galerkin/thermal_nonlinear_conductivity.md#validation)): Gate: N4; Case: axisymmetric shell r 0.5–1, z 0–0.1 m, (n, 2), the same log solution; Threshold: n = 64 ≤ 1e-3 ΔT, order ≥ 1.8; Measured: 1.06e-5; orders 1.51, 1.31, 1.17; **registered, not met**: order 1.17 < 1.8 (the magnitude passes)
  - **Cause:** "The registered meshes, not the solve, limit N1, N2 and N4."
  - **Next action:** "gates on a varying k use meshes refined in every direction, as M1–M3 and T2 do."
  - **Impact:** Temperature-dependent conductivity in steady heat: not established: "N4; Case: axisymmetric shell r 0.5–1, z 0–0.1 m, (n, 2), the same log solution; Threshold: n = 64 ≤ 1e-3 ΔT, order ≥ 1.8"
- **Item** ([Validation](../packages/galerkin/thermal_nonlinear_conductivity.md#validation)): Gate: N7; Case: the same on N1, N2, N5 with radiation; Threshold: as stated; Measured: constants up to 3650 (N1), 19 (radiation); **registered, not met**: 3650 > 10 (N1), 19 > 10 (N5 with radiation)
  - **Cause:** "every evaluated number fits an exact tangent, with the constant set by the residual's units."
  - **Next action:** "A quadratic-convergence gate is stated in temperature units, e_(k+1) ≤ C e_k² with C fixed in 1/ΔT."
  - **Impact:** Temperature-dependent conductivity in steady heat: not established: "N7; Case: the same on N1, N2, N5 with radiation; Threshold: as stated; Measured: constants up to 3650 (N1), 19 (radiation)"
- **Item** ([Steady 3D](../packages/galerkin/thermal_nonlinear_conductivity.md#steady-3d)): Gate: M7; Case: the same on M1 at m = 8; Threshold: as stated; Measured: 16084; **registered, not met**: 16084 > 1e4
  - **Cause:** "The tangent is exact: the Taylor slope is 2.000 on M1 at m = 1, 2, 4 and 8."
  - **Next action:** "a quadratic-convergence gate stated in temperature units, as for N7."
  - **Impact:** Temperature-dependent conductivity in steady heat: not established: "M7; Case: the same on M1 at m = 8; Threshold: as stated; Measured: 16084"
- **Item** ([Transient 2D](../packages/galerkin/thermal_nonlinear_conductivity.md#transient-2d)): Gate: T4; Case: the same constant model's corrections; Threshold: ≤ 2 per step; Measured: 3 in the first step (2.5e-1, 1.8e-16, 9.0e-17, 9.0e-17), 2 after; **registered, not met**: 3 > 2 in the first step
  - **Cause:** "the first step's third correction is the shared loop's stopping rule at the rounding floor"
  - **Next action:** "correction-count gates allow the rule's floor corrections, as X4 and X6 do."
  - **Impact:** Temperature-dependent conductivity in steady heat: not established: "T4; Case: the same constant model's corrections; Threshold: ≤ 2 per step"
- **Item** ([Transient 3D](../packages/galerkin/thermal_nonlinear_conductivity.md#transient-3d)): Gate: X3; Case: manufactured, T = 300 + 50 sin πx sin πy sin πz (1 + sin(t / 200 s)), n = 8, Δt = 400/8 … 400/64 s, the solver's midpoint source; Threshold: self-convergence orders ≥ 0.9; Measured: 0.28, 0.74; **registered, not met**: orders 0.28, 0.74 < 0.9
  - **Cause:** "the solver samples the source at each interval's midpoint, and on this solution that error and backward Euler's nearly cancel"
  - **Next action:** "a time-order gate with the midpoint source takes steps in the asymptotic range (here from Δt = 400/64 s), or samples the test source at the interval's end, as X2 does."
  - **Impact:** Temperature-dependent conductivity in steady heat: not established: "X3; Case: manufactured, T = 300 + 50 sin πx sin πy sin πz (1 + sin(t / 200 s)), n = 8, Δt = 400/8 … 400/64 s, the solver's midpoint source; Threshold: self-convergence orders ≥ 0.9"

### [thermal_p2.md](../packages/galerkin/thermal_p2.md)

- **Item** ([Closed forms and a manufactured solution](../packages/galerkin/thermal_p2.md#closed-forms-and-a-manufactured-solution)): Gate: G-3; Threshold: H-1b, H-2, H-3: finest curved L2 at least 10 times below straight's and its last order 0.5 higher; Result: met for H-1b (80 times; 2.95 against 2.02); **registered, not met** for the ratio of H-2 (9.7 times) and H-3 (1.5 times), whose order parts are met (2.96 against 1.97; 3.04 against 2.52)
  - **Cause:** "The ratio about doubles with each level, and the level where it passes 10 depends on the case"
  - **Next action:** not documented
  - **Impact:** Quadratic (P2) steady heat, straight-sided or curved: not established: "**registered, not met** for the ratio of H-2 (9.7 times) and H-3 (1.5 times)"
- **Item** ([Closed forms and a manufactured solution](../packages/galerkin/thermal_p2.md#closed-forms-and-a-manufactured-solution)): Gate: G-9; Threshold: free residual ≤ 1e-9 of the largest applied rate; the heat balance within 1e-10; Result: balance met everywhere (at most 4.4e-13); free residual met where heat is applied; **registered, not met** for H-1a and H-4, which apply no heat (the bound is 0): their free residual is 2.2e-12 to 4.2e-11 W/m, at most 3.4e-12 of the largest reaction
  - **Cause:** "which apply no heat (the bound is 0)"
  - **Next action:** not documented
  - **Impact:** Quadratic (P2) steady heat, straight-sided or curved: not established: "**registered, not met** for H-1a and H-4, which apply no heat (the bound is 0): their free residual is 2.2e-12 to 4.2e-11 W/m"
- **Item** ([Patch, Jacobian, unchanged P1, refusals](../packages/galerkin/thermal_p2.md#patch-jacobian-unchanged-p1-refusals)): Gate: G-4 spherical shell, curved: `T = 0.4 + 1.3z + 0.2r`; Threshold: as above; Result: **registered, not met as written**: this field solves the axisymmetric equation only with the source `Q = -0.2 k / r`, which the registration did not list (without it the errors are 2.2e-2 to 2.1e-1 of max; T; ). With that source, every unknown is within 1.8e-14 and the flux within 8.3e-14 (asserted, labelled an interpretation)
  - **Cause:** "this field solves the axisymmetric equation only with the source `Q = -0.2 k / r`, which the registration did not list"
  - **Next action:** not documented
  - **Impact:** Quadratic (P2) steady heat, straight-sided or curved: not established: "G-4 spherical shell, curved: `T = 0.4 + 1.3z + 0.2r`"
- **Item** ([Patch, Jacobian, unchanged P1, refusals](../packages/galerkin/thermal_p2.md#patch-jacobian-unchanged-p1-refusals)): Gate: G-6 every curved triangle on the 231-point lattice, n = 2 to 16; Threshold: `det J > 0`; Result: annulus 0.506, 0.804, 0.913, 0.959; shell 0.882, 0.952, 0.978, 0.990; two-layer annulus 0.334, 0.681, 0.843 for n = 4, 8, 16, **registered, not met** at n = 2 (−0.483, refused by the solve); a folded mesh (annulus 1..1.05, three 120° edges) is refused
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Quadratic (P2) steady heat, straight-sided or curved: not established: "G-6 every curved triangle on the 231-point lattice, n = 2 to 16; Threshold: `det J > 0`"

### [thermal_radiation.md](../packages/galerkin/thermal_radiation.md)

- **Item** ([Transient 3D with a conductivity model](../packages/galerkin/thermal_radiation.md#transient-3d-with-a-conductivity-model)): Check: B2; Case: manufactured slab T = 660 − 600 x + 200 (1 − e^(−t/1000 s)) φ(x/L), φ(u) = u(1 − u)², L = 0.1 m, k(T) = 5 (1 + 1e-3 (T − 300 K)), radiation ε = 0.7 on x1 to the matched constant 420.767 K, source per tetrahedron at its centroid and the interval midpoint; `box_mesh(0.1, 0.01, 0.01, nx, 1, 1)`, nx = 10, 20, 40 with 20, 80, 320 steps; Threshold: max nodal error at 2000 s over the amplitude 25.62 K: decreasing, order ≥ 1.8, finest ≤ 1e-2; Measured: 1.743e-2, 8.759e-3, 4.193e-3: decreasing and finest met; **order 0.99, 1.06: registered, not met**
  - **Cause:** "The cause is that the registered refinement kept the cross-section at one cell, so the cells grow more anisotropic with nx, not k(T) or the radiation."
  - **Next action:** "The registered retry B2′ refines the transient case the same way"
  - **Impact:** Surface radiation in heat conduction: not established: "**order 0.99, 1.06: registered, not met**"
- **Item** ([Transient 3D with a conductivity model](../packages/galerkin/thermal_radiation.md#transient-3d-with-a-conductivity-model)): Check: B2′ (registered retry); Case: the B2 case refined in x, y and z together: (nx, ny = nz) = (10, 1), (20, 2), (40, 4), (80, 8), h = 10 to 1.25 mm, with 20, 80, 320, 1280 steps; Threshold: as B2; Measured: 1.743e-2, 6.825e-3, 2.319e-3, 7.330e-4: decreasing and finest met; **orders 1.35, 1.56, 1.66: registered, not met** (the finest level, 6,561 nodes, took 460 s and 966 MiB; its row runs only when `OPENPHYSICS_RADIATION3D_KT_GATES=1` is set: the main-only job `galerkin-order-gates` runs it on main pushes and manual dispatch, inside the required `tests` check, and pull request CI runs the three coarser levels only)
  - **Cause:** "the largest nodal error of P1 tetrahedra is still before its asymptotic order there"
  - **Next action:** not documented
  - **Impact:** Surface radiation in heat conduction: not established: "**orders 1.35, 1.56, 1.66: registered, not met**"
- **Item** ([Transient 3D with a conductivity model](../packages/galerkin/thermal_radiation.md#transient-3d-with-a-conductivity-model)): B2's order clause, registered and not met, stays recorded. B2 does not exercise a time-varying radiated rate (φ has zero value and slope at x1, so the face sees a constant flux); B1 and B5 do. Post hoc (measured after the result, not gated): with k constant, a constant flux in place of the radiation, or a steady solve with a constant source and a quadratic solution, the largest nodal error on this one-cell-thick column is still first order at the x1 end. The cause is that the registered refinement kept the cross-section at one cell, so the cells grow more anisotropic with nx, not k(T) or the radiation. Refined in all directions, the steady quadratic case reaches orders 1.33 and 1.56 (0.01 m section) and 1.66 and 1.72 (0.1 m cube): the largest nodal error of P1 tetrahedra is still before its asymptotic order there. The registered retry B2′ refines the transient case the same way: its orders rise (1.35, 1.56, 1.66) but stay below 1.8 down to h = 1.25 mm.
  - **Cause:** "The cause is that the registered refinement kept the cross-section at one cell, so the cells grow more anisotropic with nx, not k(T) or the radiation."
  - **Next action:** "The registered retry B2′ refines the transient case the same way"
  - **Impact:** Surface radiation in heat conduction: not established: "B2's order clause, registered and not met"

### [thermoelectric3d.md](../packages/galerkin/thermoelectric3d.md)

- **Item** ([Registered and not met](../packages/galerkin/thermoelectric3d.md#registered-and-not-met)): - **Order of the largest nodal temperature error (B, D, E, M), gate 1.8: registered, not met.** 1.66 (B), 1.61 to 1.64 (D), 1.64 (E) and 1.61 (M). The main-branch heat solver shows the same 1.66 on the same meshes with a uniform source, so the cause is the P1 element at insulated ends, junctions and edges, not the coupling. The norm was missing from the registration; the L2 order was added knowing these results. The L2 errors fall at 1.95 (B), 1.93 to 1.94 (D), 1.96 (E) and 1.93 (M), and one mesh finer the largest errors of B and E fall at 1.72 and 1.71.
  - **Cause:** "the cause is the P1 element at insulated ends, junctions and edges, not the coupling"
  - **Next action:** not documented
  - **Impact:** 3D thermoelectric cooling and generation: not established: "Order of the largest nodal temperature error (B, D, E, M), gate 1.8"
- **Item** ([Registered and not met](../packages/galerkin/thermoelectric3d.md#registered-and-not-met)): - **Peak temperature at δ = 0.8 (N2), gate 0.1 K on 32 cells: registered, not met.** 0.113 K, order 1.96. Post hoc: 0.028 K on 64 cells.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D thermoelectric cooling and generation: not established: "Peak temperature at δ = 0.8 (N2), gate 0.1 K on 32 cells"
- **Item** ([Registered and not met](../packages/galerkin/thermoelectric3d.md#registered-and-not-met)): - **Block with cooled sides (T2), 16 × 8 × 8 cells: registered, not met.** Largest nodal temperature difference 1.29 K (gate 0.3 K), cold heat rate 1.6e-2 (gate 1e-2), rms orders 1.45 for the temperature and 1.50 for the potential (gate 1.8); the reference's own change from 8 to 16 cells, 0.024 K, exceeds a fifth of the finest error, 0.083 K. The difference sits on the edge where the two cooled sides approach the hot electrode, where the heat flux varies sharply. Post hoc: against P2 on 24 cells, which moves the 16-cell reference by 0.0016 K rms, the orders on common nodes are 1.73 and 1.84; on 32 × 16 × 16 cells the largest difference is 0.44 K and the cold heat rate 4e-3.
  - **Cause:** "where the heat flux varies sharply"
  - **Next action:** not documented
  - **Impact:** 3D thermoelectric cooling and generation: not established: "Block with cooled sides (T2), 16 × 8 × 8 cells"
- **Item** ([Registered and not met](../packages/galerkin/thermoelectric3d.md#registered-and-not-met)): - **Order in time against the series (U1), 32 cells, gate 0.9: registered, not met** at 0.02 and 0.1 τ: 0.69 and 0.87, against 0.99 and 1.07 at 0.5 and 2 τ. The comparison holds the error in space, 0.022 and 0.009 K there, which does not fall with the step. Post hoc: the differences between the runs on one mesh fall at 1.00, 0.99, 0.98 and 1.16.
  - **Cause:** "The comparison holds the error in space"
  - **Next action:** not documented
  - **Impact:** 3D thermoelectric cooling and generation: not established: "Order in time against the series (U1), 32 cells, gate 0.9"

### [thermoviscous_acoustics.md](../packages/galerkin/thermoviscous_acoustics.md)

- **Item** ([Validation](../packages/galerkin/thermoviscous_acoustics.md#validation)): Test: G1, G2 characteristic impedance at a/δ_v = 3; Threshold: 2e-3; Measured: **registered, not met**: 4.4e-3 (slit), 5.4e-3 (tube)
  - **Cause:** "Both come from the coarse registered mesh, four elements across the duct."
  - **Next action:** "register both again with eight elements across the duct"
  - **Impact:** Thermoviscous acoustics, planar and axisymmetric: not established: "characteristic impedance at a/δ_v = 3"
- **Item** ([Validation](../packages/galerkin/thermoviscous_acoustics.md#validation)): Test: G4 the same, tube: K; Threshold: 5e-5; Measured: **registered, not met**: 5.4e-5 (μ_B = 0), 5.3e-5 (0.6 μ)
  - **Cause:** "Both come from the coarse registered mesh, four elements across the duct."
  - **Next action:** "register both again with eight elements across the duct"
  - **Impact:** Thermoviscous acoustics, planar and axisymmetric: not established: "G4 the same, tube: K"

### [thin_film.md](../packages/galerkin/thin_film.md)

- **Item** ([When the thin-film assumption fails](../packages/galerkin/thin_film.md#when-the-thin-film-assumption-fails)): Check (registered before the judged runs): 900 new films against a fine grid (gaps that close obliquely, linearly, exponentially, as a parabola or a journal; wall- and pressure-driven, squeezed), those over 5 % with 12 or more elements along them: not warned of; Criterion: at most 3 %; Measured: 2 of 64, 5.9 and 6.0 %: **registered, not met**
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Thin-film flow by the Reynolds equation: not established: "2 of 64, 5.9 and 6.0 %"
- **Item** ([Validation](../packages/galerkin/thin_film.md#validation)): - **G11 at squeeze number 1000: registered, not met.** On the registered 64 × 64 uniform cells the damping is 1.06 % (square) and 2.05 % (2:1) low against a bound of 0.5 %; the stiffness meets it. The pressure falls to ambient within two cells of the edge. A graded mesh of the same size, chosen afterwards, meets the bound for both: grade the mesh towards vented edges when the squeeze number is large.
  - **Cause:** "The pressure falls to ambient within two cells of the edge."
  - **Next action:** "grade the mesh towards vented edges when the squeeze number is large"
  - **Impact:** Thin-film flow by the Reynolds equation: not established: "the damping is 1.06 % (square) and 2.05 % (2:1) low against a bound of 0.5 %"
- **Item** ([Validation](../packages/galerkin/thin_film.md#validation)): - **G9, plates that open and close: registered, not met.** The liquid balance holds to 1e-14 in every step, but with the registered 400 steps the front is more than 2 cells off at 3 of 285 instants and the centre pressure more than 1 % off at 37 of 96, by up to 7.7 %. Backward Euler takes the gap's rate half a step late, which shows when the film has just ruptured and when the plates come to rest. With 800 steps the front meets its bound and the largest pressure error halves: halve the step to check a transient result.
  - **Cause:** "Backward Euler takes the gap's rate half a step late, which shows when the film has just ruptured and when the plates come to rest."
  - **Next action:** "halve the step to check a transient result"
  - **Impact:** Thin-film flow by the Reynolds equation: not established: "with the registered 400 steps the front is more than 2 cells off at 3 of 285 instants and the centre pressure more than 1 % off at 37 of 96"

### [threads.md](../packages/galerkin/threads.md)

- **Item** ([Measured](../packages/galerkin/threads.md#measured)): The registered first run, with 65,536-tetrahedron chunks at every thread count, gave an assembly speedup of 1.37: **registered, not met**, against a gate of 1.4. The element matrices gained little there, because NumPy's 3×3 `inv` and `det` hold the global interpreter lock. Its elasticity peak at 4 threads was 1.6 GiB. Dividing the chunk among the threads afterwards (post hoc) gave the numbers above, at the same results bit for bit.
  - **Cause:** "The element matrices gained little there, because NumPy's 3×3 `inv` and `det` hold the global interpreter lock."
  - **Next action:** "Dividing the chunk among the threads afterwards (post hoc) gave the numbers above, at the same results bit for bit."
  - **Impact:** Worker threads: not established: "gave an assembly speedup of 1.37"

### [topology_optimization.md](../packages/galerkin/topology_optimization.md)

- **Item** ([Validation](../packages/galerkin/topology_optimization.md#validation)): id: T4; what: dC/dx against central differences (step 1e-6) on 12 triangles of a random design; dV/dx likewise; threshold: ≤ 1e-6; ≤ 1e-10; measured: 1.6e-4; 1.7e-7; verdict: **registered, not met**
  - **Cause:** "The registered step 1e-6 lies where rounding dominates"
  - **Next action:** "The tests check the sensitivity at step 1e-3 and the volume slope at step 0.5 as post hoc checks."
  - **Impact:** Topology optimization in 2D: minimum compliance: not established: "T4; what: dC/dx against central differences (step 1e-6) on 12 triangles of a random design; dV/dx likewise; threshold: ≤ 1e-6; ≤ 1e-10"
- **Item** ([Validation](../packages/galerkin/topology_optimization.md#validation)): id: T5; what: Against galerkin's existing derivative path: `solve_elasticity` with one region per triangle and a JAX region table of moduli, `jax.grad` of F · u; threshold: C ≤ 1e-12; dC/drho ≤ 1e-8; measured: 5.7e-12; 1.9e-11; verdict: **compliance part registered, not met**; sensitivity met
  - **Cause:** "The T5 compliance difference (5.7e-12) is of the same size as the agreement with scikit-fem (5.1e-12)"
  - **Next action:** "the tests hold it to 1e-10, a post hoc bound"
  - **Impact:** Topology optimization in 2D: minimum compliance: not established: "T5; what: Against galerkin's existing derivative path: `solve_elasticity` with one region per triangle and a JAX region table of moduli, `jax.grad` of F · u; threshold: C ≤ 1e-12"
- **Item** ([Validation](../packages/galerkin/topology_optimization.md#validation)): id: T9; what: The same: converges to a design change ≤ 1e-2 within 300 updates; threshold: both meshes; measured: 60 × 20: 244 updates; 120 × 40: not converged at 300; verdict: **registered, not met** (fine mesh)
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Topology optimization in 2D: minimum compliance: not established: "converges to a design change ≤ 1e-2 within 300 updates"
- **Item** ([Limitations](../packages/galerkin/topology_optimization.md#limitations)): - The optimality-criteria update with a fixed move limit can stop changing the compliance while the design still oscillates in gray regions (T9 not met on the 120 × 40 beam); raise `iteration_limit` or loosen `relative_tolerance`, and judge convergence on `compliance_per_depth` as well.
  - **Cause:** "The optimality-criteria update with a fixed move limit can stop changing the compliance while the design still oscillates in gray regions"
  - **Next action:** "raise `iteration_limit` or loosen `relative_tolerance`, and judge convergence on `compliance_per_depth` as well"
  - **Impact:** Topology optimization in 2D: minimum compliance: not established: "T9 not met on the 120 × 40 beam"

### [topology_optimization3d.md](../packages/galerkin/topology_optimization3d.md)

- **Item** ([Validation](../packages/galerkin/topology_optimization3d.md#validation)): id: Q1; what: The same on the box with graded node spacing (tetrahedron volumes differ by a factor above 3); threshold: ≤ 1e-12 relative; measured: 5.7e-12; verdict: **registered, not met**
  - **Cause:** "The smallest volume gradients on the graded box are about 3e-5, which puts 1e-12 relative below rounding."
  - **Next action:** "the test holds it to 4 eps"
  - **Impact:** Topology optimization in 3D: minimum compliance: not established: "The same on the box with graded node spacing (tetrahedron volumes differ by a factor above 3); threshold: ≤ 1e-12 relative"
- **Item** ([Validation](../packages/galerkin/topology_optimization3d.md#validation)): id: Q6c; what: The same: converges to a design change ≤ 1e-2 within 300 updates; threshold: 300 updates; measured: not converged: smallest change 0.0136 (update 235), 0.0150 at 300; verdict: **registered, not met**
  - **Cause:** "The design change of the cantilever was still about 0.015 after 300 updates, while the compliance changed by 5.6e-4 relative over the last 50."
  - **Next action:** not documented
  - **Impact:** Topology optimization in 3D: minimum compliance: not established: "converges to a design change ≤ 1e-2 within 300 updates"
- **Item** ([Validation](../packages/galerkin/topology_optimization3d.md#validation)): id: Q8; what: Q6 on 48 × 16 × 8 against 24 × 8 × 4 (r fixed); threshold: compliance ≤ 5e-2; mean abs cube-density difference ≤ 0.10; measured: 1.01e-1; 0.060; neither mesh converged within 300 updates (fine: smallest change 0.0162); verdict: **compliance part registered, not met**; density met
  - **Cause:** "Neither mesh converged, so the compliance difference compares two unconverged designs."
  - **Next action:** not documented
  - **Impact:** Topology optimization in 3D: minimum compliance: not established: "Q6 on 48 × 16 × 8 against 24 × 8 × 4 (r fixed); threshold: compliance ≤ 5e-2"
- **Item** ([Convergence and time (second registration)](../packages/galerkin/topology_optimization3d.md#convergence-and-time-second-registration)): id: R1b; what: Registered with R1a: products with the density filter in one update; threshold: fewer than the previous path; ≤ 3; measured: 4 against 56; verdict: fewer: met; **≤ 3 registered, not met**
  - **Cause:** "R1b's bound of 3 was registered too low"
  - **Next action:** not documented
  - **Impact:** Topology optimization in 3D: minimum compliance: not established: "fewer than the previous path; ≤ 3"
- **Item** ([Convergence and time (second registration)](../packages/galerkin/topology_optimization3d.md#convergence-and-time-second-registration)): id: R6; what: The two converged designs of R5 (r = 0.15 m); threshold: compliance ≤ 5e-2; mean cube-density difference ≤ 0.10; measured: fine/coarse − 1 = +1.02e-1; 0.062; verdict: **compliance part registered, not met**; density met
  - **Cause:** "R6's gap remains with both meshes converged, so it is mesh dependence: at r = 0.15 m the coarse mesh has only 1.2 cells across the filter radius."
  - **Next action:** "R7 repeats the comparison at a radius the coarse mesh resolves."
  - **Impact:** Topology optimization in 3D: minimum compliance: not established: "The two converged designs of R5 (r = 0.15 m); threshold: compliance ≤ 5e-2"
- **Item** ([Convergence and time (second registration)](../packages/galerkin/topology_optimization3d.md#convergence-and-time-second-registration)): id: R7; what: The same refinement at r = 0.3 m (2.4 coarse cells across r), `iteration_limit=1500`; a lab measurement; threshold: both converge; compliance ≤ 5e-2; density ≤ 0.10; measured: 24 × 8 × 4 converged at 753 (2,108.19 J); 48 × 16 × 8 not converged within 1,500 (smallest change 0.0150, last 0.0287; 2,259.75 J); fine/coarse − 1 = +7.19e-2; density 0.195; verdict: **registered, not met**
  - **Cause:** "There the fine mesh did not converge within 1,500 updates (36.6 min), so R7 does not settle whether the gap closes with a resolved radius."
  - **Next action:** not documented
  - **Impact:** Topology optimization in 3D: minimum compliance: not established: "The same refinement at r = 0.3 m (2.4 coarse cells across r), `iteration_limit=1500`; a lab measurement"
- **Item** ([Moving asymptotes (third registration)](../packages/galerkin/topology_optimization3d.md#moving-asymptotes-third-registration)): id: M4; what: The same on 48 × 16 × 8, cap 600; threshold: converged by the design change; with `optimality_tolerance=5e-3`, stops `optimal`; volume, rise; measured: not converged (smallest change 0.021, KKT 1.9e-3 at 600); `optimal` after 98 updates (1,214.79 J); held; verdict: **design-change part registered, not met**; the rest met
  - **Cause:** "On the fine mesh the design change stays above 1e-2 while the KKT residual is already 2e-3"
  - **Next action:** "`optimality_tolerance` is the better stop there."
  - **Impact:** Topology optimization in 3D: minimum compliance: not established: "The same on 48 × 16 × 8, cap 600; threshold: converged by the design change"
- **Item** ([Moving asymptotes (third registration)](../packages/galerkin/topology_optimization3d.md#moving-asymptotes-third-registration)): id: M5; what: M3's design against M4's `optimal` design (r = 0.15 m); threshold: compliance ≤ 5e-2; density ≤ 0.10; measured: +1.12e-1; 0.077; verdict: **compliance part registered, not met**; density met
  - **Cause:** "The R6 gap is mesh dependence, not the optimizer."
  - **Next action:** not documented
  - **Impact:** Topology optimization in 3D: minimum compliance: not established: "M3's design against M4's `optimal` design (r = 0.15 m); threshold: compliance ≤ 5e-2"
- **Item** ([Moving asymptotes (third registration)](../packages/galerkin/topology_optimization3d.md#moving-asymptotes-third-registration)): id: M6; what: r = 0.3 m, both meshes, cap 1,500, also with `optimality_tolerance=5e-3`; a lab measurement; threshold: each rule converges; compliance ≤ 5e-2; density ≤ 0.10; measured: converged by the design change at 344 and 783 updates, and `optimal` at 216 and 593; fine/coarse − 1 = +1.26e-1 (both rules); density 0.392 and 0.391; verdict: convergence met; **compliance and density parts registered, not met**
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Topology optimization in 3D: minimum compliance: not established: "r = 0.3 m, both meshes, cap 1,500, also with `optimality_tolerance=5e-3`; a lab measurement"
- **Item** ([Moving asymptotes (third registration)](../packages/galerkin/topology_optimization3d.md#moving-asymptotes-third-registration)): id: M9; what: The KKT residual: small at the convex bar optimum, large at the start, equal to an independent re-implementation; threshold: ≤ 5e-3; ≥ 0.5; 1e-12; measured: bar at M2's stop (design change ≤ 1e-3) 20 × 5 × 5 1.46e-2, 40 × 10 × 10 1.88e-2; start 0.84; equal; verdict: **registered, not met on both bars**; the rest met. With the stop at 3e-4, the 20 × 5 × 5 bar reaches 4.1e-3 after 346 updates
  - **Cause:** "Both bars stop because one update changed the design by at most 1e-3, while the residual was still falling"
  - **Next action:** "A stricter stop, 3e-4 instead of 1e-3, brings it to 4.1e-3"
  - **Impact:** Topology optimization in 3D: minimum compliance: not established: "20 × 5 × 5 1.46e-2, 40 × 10 × 10 1.88e-2"
- **Item** ([Limitations](../packages/galerkin/topology_optimization3d.md#limitations)): - **Convergence.** The optimality-criteria update with a fixed move limit converges slowly: a few gray elements drift for hundreds of updates while the compliance has nearly settled (Q6c not met at 300 updates; about 480 needed). Give `iteration_limit` about 600 for 3D, and judge convergence on `compliance` as well.
  - **Cause:** "The optimality-criteria update with a fixed move limit converges slowly: a few gray elements drift for hundreds of updates while the compliance has nearly settled"
  - **Next action:** "Give `iteration_limit` about 600 for 3D, and judge convergence on `compliance` as well."
  - **Impact:** Topology optimization in 3D: minimum compliance: not established: "Q6c not met at 300 updates"

### [transient_buoyant_flow.md](../packages/galerkin/transient_buoyant_flow.md)

- **Item** ([Validation](../packages/galerkin/transient_buoyant_flow.md#validation)): Check: T9; Case: the 8:1 cavity (below), graded 32 × 128, τ_ref/200, against Table III No. 31; Threshold: period ≤ 1e-3; mean Nu ≤ 1e-3; mean u1 ≤ 5e-3; mean θ1 ≤ 2e-3; peak-to-valley u1, θ1, Nu ≤ 3e-2; the level stationary before its measured periods; Measured: period 5.6e-4, Nu 2.5e-6, u1 1.2e-3, θ1 3.1e-5; amplitudes 9.2e-3, 8.8e-3, 8.1e-3; the level reached its 20-period cap without being stationary (lengths 9.7e-5 against 1e-5, amplitudes 8.0e-4 against 1e-4): registered, not met
  - **Cause:** "no level passed the registered stationarity test within the 20-period cap"
  - **Next action:** "Passing the test would need a longer cap than the registered one."
  - **Impact:** Transient buoyant flow in 2D: laminar natural convection in time (Boussinesq): not established: "registered, not met"
- **Item** ([The 8:1 cavity (T9–T12): the study](../packages/galerkin/transient_buoyant_flow.md#the-81-cavity-t9t12-the-study)): - **T9 is registered, not met.**
  - **Cause:** "no level passed the registered stationarity test within the 20-period cap"
  - **Next action:** "Passing the test would need a longer cap than the registered one."
  - **Impact:** Transient buoyant flow in 2D: laminar natural convection in time (Boussinesq): not established: "registered, not met"

### [transient_conjugate_heat.md](../packages/galerkin/transient_conjugate_heat.md)

- **Item** ([Time-dependent data](../packages/galerkin/transient_conjugate_heat.md#time-dependent-data)): Id: P4; Case: the same; Criterion: the heat within the scheme's tolerance of exact, read as `relative_tolerance`; Measured: `1e-6`: **registered, not met** (−5.0e-5 at the default bound, −6.2e-5 at 5 s, −2.0e-6 at 1 s); with both tolerances `1e-3`: −3.4e-4 at the default bound, −1.2e-3 at 50 s
  - **Cause:** "the probe accepts a step whose stage times resolve the source to `1e-2` of its scale, and the error control bounds the temperature, not the delivered heat"
  - **Next action:** "Next action: give a smaller `time_step_limit` when the delivered heat must be within a tolerance."
  - **Impact:** 2D transient conjugate heat transfer (advection–diffusion in time): not established: "−5.0e-5 at the default bound"
- **Item** ([Time-dependent data](../packages/galerkin/transient_conjugate_heat.md#time-dependent-data)): Id: GJ; Case: a flux of 1 W/m² on the right edge and a source of 1 W/m³, each on for 0.3, 1 and 3.6 h (`h` = 12.5 s), starting at 50 positions within one step; Criterion: the largest shortfall of a run without a `LoadResolutionWarning` below `1e-2`; Measured: **registered, not met**: up to 7.4 % short (flux, 0.3 h) and 12.8 % in excess (source, 0.3 h); 3.6 h: 2.8 % short
  - **Cause:** "samples inside one step cannot tell every pattern of jumps from a smooth curve"
  - **Next action:** "Next action: declare the jumps in the data: give their switching times as `breakpoint_times`."
  - **Impact:** 2D transient conjugate heat transfer (advection–diffusion in time): not established: "up to 7.4 % short (flux, 0.3 h) and 12.8 % in excess (source, 0.3 h)"
- **Item** ([Time-dependent data](../packages/galerkin/transient_conjugate_heat.md#time-dependent-data)): Id: GJ; Case: held out: pulses of 0.1, 0.55 and 2.3 h and a double pulse (on 0.2 h, off 0.25 h, on 0.15 h), 20 seeded phases each, both loads; Criterion: the same; Measured: **registered, not met**: 0.1 h: 5 of 20 missed whole, without a warning; the double pulse up to 21 % short (flux); 0.55 h up to 9.1 %, 2.3 h up to 2.8 %
  - **Cause:** "with several jumps in a step, or a pulse shorter than a gap between the samples, the same happens elsewhere"
  - **Next action:** "Next action: declare the jumps in the data: give their switching times as `breakpoint_times`."
  - **Impact:** 2D transient conjugate heat transfer (advection–diffusion in time): not established: "0.1 h: 5 of 20 missed whole, without a warning"
- **Item** ([Validation](../packages/galerkin/transient_conjugate_heat.md#validation)): Id: G1b; Case: the same, as first registered; Criterion: the same with factor 2; Measured: **registered, not met: `1.0959e-2` K against `1.0952e-2` K**
  - **Cause:** "Its measured order is 0.9985, and its error at `h/64` (`1.0771e-2` K, from TR-BDF2 at `h/64`) exceeds `1.0760e-2` K."
  - **Next action:** "Next action: the form with factor 3 (amendment 3), met."
  - **Impact:** 2D transient conjugate heat transfer (advection–diffusion in time): not established: "registered, not met: `1.0959e-2` K against `1.0952e-2` K"
- **Item** ([Validation](../packages/galerkin/transient_conjugate_heat.md#validation)): Id: G3a; Case: the same with the outlet left natural, as first registered (now a limit, reported); Criterion: max error `<= 1e-3` of the step; Measured: **P1 registered, not met: `0.080` K at `n = 16`**; P2 `8.4e-3` K
  - **Cause:** "The error is largest on the outflow wall; why it is largest there was not tested."
  - **Next action:** "Next action: a documented limit (Limits)."
  - **Impact:** 2D transient conjugate heat transfer (advection–diffusion in time): not established: "P1 registered, not met: `0.080` K at `n = 16`"
- **Item** ([Validation](../packages/galerkin/transient_conjugate_heat.md#validation)): Id: G3b; Case: the same at Pe = `4e3` (the station and the domain scale with Pe); Criterion: the norm at most half of that at Pe = `1e3`; Measured: **registered, not met: 0.15215 % against 0.15218 %**
  - **Cause:** "The error that is left (0.152 %) is the discretization's; the difference between the two finest meshes is of the same size (0.097 %)."
  - **Next action:** "Next action: none in the engine; a halving test needs a mesh error well below the model error."
  - **Impact:** 2D transient conjugate heat transfer (advection–diffusion in time): not established: "registered, not met: 0.15215 % against 0.15218 %"
- **Item** ([Validation](../packages/galerkin/transient_conjugate_heat.md#validation)): Id: A12; Case: adaptive steps on the G1b wall (P1 `n = 8`), `rtol = atol` (K) from `1e-4` to `1e-8`, against 2560 fixed steps (amendment 3, judged as chosen after the results at `1e-6` to `1e-8` were known); Criterion: the error falls on every pair; it stays within `10 × tol × (1 + max abs T)` at `1e-4` to `1e-6`; Measured: falls: met; within: met at `1e-4` to `1e-6` (0.08, 0.78, 5.6 ×); **registered, not met at `1e-7` and `1e-8` (13 ×, 29 ×)**
  - **Cause:** "The controller bounds the local error, and the global error grows with the number of steps (33 and 58 accepted steps)."
  - **Next action:** "Next action: a documented limit (Limits, with the table of tolerances and errors)."
  - **Impact:** 2D transient conjugate heat transfer (advection–diffusion in time): not established: "registered, not met at `1e-7` and `1e-8` (13 ×, 29 ×)"

### [transient_eddy_current.md](../packages/galerkin/transient_eddy_current.md)

- **Item** ([Validation](../packages/galerkin/transient_eddy_current.md#validation)): Id: T4; Case: Axisymmetric cylinder `r < a = 0.01 m`, flux step `A_phi(a) = B₀a/2`, against the `J₁` series (2,000 terms) at 0.2 tau; Gate: max nodal error ≤ 1e-3 of `B₀a/2` at n_r = 32; order 32 → 64 ≥ 1.8; Measured: 3.6e-5, 1.4e-5; **order 1.36: registered, not met**
  - **Cause:** "the cause of the slow order is not determined"
  - **Next action:** not documented
  - **Impact:** 2D transient eddy currents (time domain): not established: "order 32 → 64 ≥ 1.8"

### [transient_eddy_current_3d.md](../packages/galerkin/transient_eddy_current_3d.md)

- **Item** ([Validation](../packages/galerkin/transient_eddy_current_3d.md#validation)): Gate: F1; Check: change of a solve's edge values and circuit unknowns against partial pivoting, each relative to its largest; Criterion: ≤ 1e-10; Measured: 3.6e-10 and 2.3e-7; 2,421 and 2,391 solves above; Verdict: **registered, not met**
  - **Cause:** "F1 is missed where partial pivoting's own answer is as uncertain"
  - **Next action:** not documented
  - **Impact:** 3D transient eddy currents (time domain): not established: "change of a solve's edge values and circuit unknowns against partial pivoting, each relative to its largest"
- **Item** ([Saturable iron: validation](../packages/galerkin/transient_eddy_current_3d.md#saturable-iron-validation)): Gate: N6; Case and reference: energy balance ∫ Σ V I dt = W(T) + ∫ P dt (BDF2); Criterion: ≤ 1e-2; Measured: inrush −1.4e-3; conducting core −4.0e-4; current-driven iron wire −5.3e-3; **DC limit (a current step) −2.87e-2**; Verdict: **registered, not met** on the DC-limit case; met on the other three
  - **Cause:** "Both come from discretising a discontinuous current drive in time: the coil's air flux jumps at t = 0⁺."
  - **Next action:** not documented
  - **Impact:** 3D transient eddy currents (time domain): not established: "DC limit (a current step) −2.87e-2"
- **Item** ([A current step](../packages/galerkin/transient_eddy_current_3d.md#a-current-step)): Gate: C1; Check: energy balance with `source_work` and the trapezoid loss, `backward_euler_steps=2`; Criterion: ≤ 1e-2; Measured: RL 1.2e-14; wire −1.17e-3; **core +4.88e-2**; Verdict: **registered, not met** on the core; met on RL and the wire
  - **Cause:** "The eddy loss of a current step into a conducting saturating core is concentrated at t = 0⁺ and is not resolved in time at 300 steps."
  - **Next action:** not documented
  - **Impact:** 3D transient eddy currents (time domain): not established: "core +4.88e-2"
- **Item** ([A current step](../packages/galerkin/transient_eddy_current_3d.md#a-current-step)): "The voltage does not go negative" is therefore met on the linear cases and **registered, not met** on the saturating core with two start steps. There BDF2, which is not monotone, still undershoots by 2.3 % of the first voltage; C2b's tolerance was set after the probe. Where strict non-negativity matters, use `time_integration="backward_euler"` (C2c), which is first order.
  - **Cause:** "There BDF2, which is not monotone, still undershoots by 2.3 % of the first voltage; C2b's tolerance was set after the probe."
  - **Next action:** "Where strict non-negativity matters, use `time_integration="backward_euler"` (C2c), which is first order."
  - **Impact:** 3D transient eddy currents (time domain): not established: "on the saturating core with two start steps"
- **Item** ([Iterative solve (hx-pcg)](../packages/galerkin/transient_eddy_current_3d.md#iterative-solve-hx-pcg)): Case: R4 transformer; Largest difference (Haswell / SkylakeX): 5.6e-12 / 9.0e-12; voltage 7.2e-10 / 8.0e-10; Largest iterations per step: 43; ports 103–104; Gate 1e-10: **not met** (voltage)
  - **Cause:** "the direct solve itself moves by 7.6e-10 when σ changes by one part in 2^52"
  - **Next action:** "Read R4's voltage after the ramp to about 1e-9 of its peak."
  - **Impact:** 3D transient eddy currents (time domain): not established: "R4 transformer"

### [transient_navier_stokes.md](../packages/galerkin/transient_navier_stokes.md)

- **Item** ([Convergence of the velocity in a step](../packages/galerkin/transient_navier_stokes.md#convergence-of-the-velocity-in-a-step)): Check (registered 2026-12-23 before the measurements): 137 random runs from rest with a jump in the driving velocity: a bulk with a channel 1 to 100 long and `1e-3` to `1e-1` high, Re 0.1 to 32, 3 or 5 steps; 82 with this solver (2 on a moving mesh), 55 [two-phase](../packages/galerkin/level_set.md); Criterion: the velocity at every time within `1e-7`, or ten times the rounding, of three more Newton solves in every step; Measured: 136: met; **one two-phase flow registered, not met**: `1.6e-7`, each step within `1e-8` but growing from step to step in a fast interface. The residual alone: 31 outside, up to `3.7e-4`
  - **Cause:** "each step within `1e-8` but growing from step to step in a fast interface"
  - **Next action:** not documented
  - **Impact:** 2D transient Navier–Stokes flow (Taylor–Hood, BDF2): not established: "one two-phase flow registered, not met"

### [transient_navier_stokes3d.md](../packages/galerkin/transient_navier_stokes3d.md)

- **Item** ([Validation](../packages/galerkin/transient_navier_stokes3d.md#validation)): Case: Impulsively started smooth-lid cavity, Re 100, unit cube `n = 4`, 20 steps of `0.05`, against an independent scikit-fem solve; Criterion: velocity and vertex pressure at `t = 1` within `1e-10`; Measured: registered, not met: `4.3e-4` / `1.0e-3` against the first independent run, which under-integrated the convection term; post hoc, against the same tool's rerun with an exact rule: `4.0e-14` / `3.8e-14`
  - **Cause:** "which under-integrated the convection term"
  - **Next action:** not documented
  - **Impact:** 3D transient Navier–Stokes flow (Taylor–Hood tetrahedra, BDF2): not established: "Impulsively started smooth-lid cavity, Re 100, unit cube `n = 4`, 20 steps of `0.05`, against an independent scikit-fem solve; Criterion: velocity and vertex pressure at `t = 1` within `1e-10`"
- **Item** ([Iterative solver (GMRES)](../packages/galerkin/transient_navier_stokes3d.md#iterative-solver-gmres)): Check: T1 against the direct solve: TB n = 4 (8 steps of T/8), TB n = 8 (4 steps of T/16), K n = 4 (6 steps); Gate: every step `<= 1e-10`; velocity, pressure and wall-force max differences at every instant `<= 1e-8` of their scales; First form (2026-12-19): velocity `<= 1.1e-9`, wall force `<= 1.8e-9`; pressure K `5.6e-10`, **registered, not met** on TB: `1.2e-8` (n = 4), `1.7e-8` (n = 8); Correction form (2026-12-20): residuals `<= 5.2e-11`; velocity `<= 7.7e-10`; wall force `<= 8.3e-10`; pressure `1.0e-11` (TB n = 4), `1.1e-9` (TB n = 8), `7.3e-12` (K): **met**
  - **Cause:** "Each Newton system was solved for the whole new iterate from a zero start, with the tolerance relative to the full right side."
  - **Next action:** "Solving for the correction makes the tolerance relative to the current residual"
  - **Impact:** 3D transient Navier–Stokes flow (Taylor–Hood tetrahedra, BDF2): not established: "pressure K `5.6e-10`, **registered, not met** on TB: `1.2e-8` (n = 4), `1.7e-8` (n = 8)"
- **Item** ([Iterative solver (GMRES)](../packages/galerkin/transient_navier_stokes3d.md#iterative-solver-gmres)): - **Why the first form missed T1, and the fix (registered 2026-12-20 before the change).** Each Newton system was solved for the whole new iterate from a zero start, with the tolerance relative to the full right side. Near convergence the allowed linear error was far larger than the Newton correction and sat in the least well determined (pressure) directions. The direct path is not exact either (its final residuals reach about `7e-12`), but against a direct solve converged to `1e-13` it differs by `3.6e-11` (TB n = 4) and `4.2e-10` (n = 8), so the `1e-8` gate is sound. Solving for the correction makes the tolerance relative to the current residual: against that reference the GMRES path now differs by `3.9e-11` and `1.4e-9`. The registered effect gate asked for at least 100 times less than before; it is 322 times on n = 4 and **12 times on n = 8 (registered, not met)**, within the registered 10 times the direct path's own difference on both. The test now asserts the registered `1e-8`.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D transient Navier–Stokes flow (Taylor–Hood tetrahedra, BDF2): not established: "it is 322 times on n = 4 and **12 times on n = 8 (registered, not met)**"

### [turbulent_heat.md](../packages/galerkin/turbulent_heat.md)

- **Item** ([2D turbulent forced-convection heat transfer](../packages/galerkin/turbulent_heat.md#2d-turbulent-forced-convection-heat-transfer)): > **Experimental**, like the [RANS flow](../packages/galerkin/rans.md) it uses. Every call issues a `TurbulentHeatExperimentalWarning`. > On the validation flat plate's finest mesh, whose wall cells have an aspect ratio of order 1e4 (about 3e4) and a > first vertex at y⁺ ≈ 0.4, the friction and the heat transfer come out 3–7 % high; the registered comparisons T1–T3 > are not met (see [Validation](../packages/galerkin/turbulent_heat.md#validation)).
  - **Cause:** "the misses follow that mesh, not the heat model's equations"
  - **Next action:** "The next action is a registered study of whether the wall cells' aspect ratio and first spacing raise c_f on M3"
  - **Impact:** 2D turbulent forced-convection heat transfer: not established: "the friction and the heat transfer come out 3–7 % high"
- **Item** ([Flat plate (`tests/galerkin/test_turbulent_heat_plate.py`, slow)](../packages/galerkin/turbulent_heat.md#flat-plate-testsgalerkintest_turbulent_heat_platepy-slow)): Check: T1 Stanton number; Criterion: within ±11 % of Lienhard; Result (P2): +8.5, +10.9, +11.8, +10.9 %; Verdict: registered, not met
  - **Cause:** "the misses follow that mesh, not the heat model's equations"
  - **Next action:** "The next action is a registered study of whether the wall cells' aspect ratio and first spacing raise c_f on M3"
  - **Impact:** 2D turbulent forced-convection heat transfer: not established: "T1 Stanton number"
- **Item** ([Flat plate (`tests/galerkin/test_turbulent_heat_plate.py`, slow)](../packages/galerkin/turbulent_heat.md#flat-plate-testsgalerkintest_turbulent_heat_platepy-slow)): Check: T2 analogy factor s; Criterion: within ±3 % of the marching solution; Result (P2): +5.0, +4.3, +5.5, +3.0 %; Verdict: registered, not met
  - **Cause:** "the misses follow that mesh, not the heat model's equations"
  - **Next action:** "The next action is a registered study of whether the wall cells' aspect ratio and first spacing raise c_f on M3"
  - **Impact:** 2D turbulent forced-convection heat transfer: not established: "T2 analogy factor s"
- **Item** ([Flat plate (`tests/galerkin/test_turbulent_heat_plate.py`, slow)](../packages/galerkin/turbulent_heat.md#flat-plate-testsgalerkintest_turbulent_heat_platepy-slow)): Check: T3 grid convergence of St(0.97); Criterion: differences fall; last ≤ 2 %; Result (P2): −5.9 %, then +6.7 %; Verdict: registered, not met
  - **Cause:** "the misses follow that mesh, not the heat model's equations"
  - **Next action:** "The next action is a registered study of whether the wall cells' aspect ratio and first spacing raise c_f on M3"
  - **Impact:** 2D turbulent forced-convection heat transfer: not established: "T3 grid convergence of St(0.97)"

### [verification_collection.md](../packages/galerkin/verification_collection.md)

- **Item** ([NAFEMS fracture tests 1.1, 2.1 and 3: cracks in plates](../packages/galerkin/verification_collection.md#nafems-fracture-tests-11-21-and-3-cracks-in-plates)): Criterion, fixed before the run: S5-a, edge crack: within 1 %; Measured at a/80, first model: 1.54 %; Verdict: **registered, not met**; Corrected model, *post hoc*: unchanged
  - **Cause:** "Refining only the tip leaves the error of the coarse plate."
  - **Next action:** "with the whole plate refined too"
  - **Impact:** Verification collection: published problems to run yourself: not established: "S5-a, edge crack: within 1 %"
- **Item** ([NAFEMS fracture tests 1.1, 2.1 and 3: cracks in plates](../packages/galerkin/verification_collection.md#nafems-fracture-tests-11-21-and-3-cracks-in-plates)): Criterion, fixed before the run: S5-b, 67.5°: K_I within 0.015; Measured at a/80, first model: 0.0285; Verdict: **registered, not met**; Corrected model, *post hoc*: 0.0202
  - **Cause:** "On rollers the two crack tips differ, and the source does not say which one it means."
  - **Next action:** not documented
  - **Impact:** Verification collection: published problems to run yourself: not established: "S5-b, 67.5°: K_I within 0.015"
- **Item** ([NAFEMS fracture tests 1.1, 2.1 and 3: cracks in plates](../packages/galerkin/verification_collection.md#nafems-fracture-tests-11-21-and-3-cracks-in-plates)): Criterion, fixed before the run: S5-b, 67.5°: K_II within 0.015; Measured at a/80, first model: 0.0278; Verdict: **registered, not met**; Corrected model, *post hoc*: 0.0034
  - **Cause:** "The source holds that edge on rollers, so the model was wrong, and we saw that only after the first results."
  - **Next action:** "The corrected model, which the script now uses, would bring K_II at 67.5° inside its bound; K_I stays outside."
  - **Impact:** Verification collection: published problems to run yourself: not established: "S5-b, 67.5°: K_II within 0.015"
- **Item** ([NAFEMS LE6: a skew plate under pressure](../packages/galerkin/verification_collection.md#nafems-le6-a-skew-plate-under-pressure)): Criterion, fixed before the run: S1-a: within 2 % at n = 128; Measured: 2.19 %; Verdict: **registered, not met**
  - **Cause:** "This model and the target do not have the same answer."
  - **Next action:** not documented
  - **Impact:** Verification collection: published problems to run yourself: not established: "S1-a: within 2 % at n = 128"
- **Item** ([NAFEMS LE6: a skew plate under pressure](../packages/galerkin/verification_collection.md#nafems-le6-a-skew-plate-under-pressure)): Criterion, fixed before the run: S1-b: last change at most 0.7 of the one before; Measured: 1.13; Verdict: **registered, not met**
  - **Cause:** "This model and the target do not have the same answer."
  - **Next action:** not documented
  - **Impact:** Verification collection: published problems to run yourself: not established: "S1-b: last change at most 0.7 of the one before"
- **Item** ([MacNeal–Harder curved beam with hexahedra](../packages/galerkin/verification_collection.md#macnealharder-curved-beam-with-hexahedra)): Criterion, fixed before the run: H1-c: the change falls at every refinement, 27-node, both loads; Measured: across the plane 0.0072, 0.0194, 0.0008; Verdict: **registered, not met**
  - **Cause:** "our ladder changes the section at n = 24"
  - **Next action:** "Use at least two."
  - **Impact:** Verification collection: published problems to run yourself: not established: "H1-c: the change falls at every refinement, 27-node, both loads"
- **Item** ([NAFEMS R0031 test 2: a wrapped thick cylinder](../packages/galerkin/verification_collection.md#nafems-r0031-test-2-a-wrapped-thick-cylinder)): Criterion, fixed before the run: N2-a: the seven values within 2 %; Measured on 4 cells a layer: 2.06 % at most; Verdict: **registered, not met**; Quadratic reading, *post hoc*: 0.39 % at most
  - **Cause:** "In the winding the stress falls along a curve, so that reading stays about 1.6 % below the closed form on any mesh."
  - **Next action:** "A parabola, chosen after we had seen the result, follows it."
  - **Impact:** Verification collection: published problems to run yourself: not established: "N2-a: the seven values within 2 %"
- **Item** ([Plastic flow on a bent path of tension and shear](../packages/galerkin/verification_collection.md#plastic-flow-on-a-bent-path-of-tension-and-shear)): Criterion, fixed before the run: P1-b: kinematic hardening within 0.5 %; Measured at 100 steps: 1.86 % at most; Verdict: **registered, not met**
  - **Cause:** "the published strains carry the error of their steps"
  - **Next action:** "After a bend in the path, refine the load steps"
  - **Impact:** Verification collection: published problems to run yourself: not established: "P1-b: kinematic hardening within 0.5 %"
- **Item** ([NAFEMS FV2: a pin-ended double cross](../packages/galerkin/verification_collection.md#nafems-fv2-a-pin-ended-double-cross)): Criterion, fixed before the run: V2-a: all 16 frequencies within 1 %; Measured with 8 members an arm: 1.15 % at most; Verdict: **registered, not met**
  - **Cause:** "The quoted numbers are those of slender beams that do not bend in shear"
  - **Next action:** not documented
  - **Impact:** Verification collection: published problems to run yourself: not established: "V2-a: all 16 frequencies within 1 %"
- **Item** ([NAFEMS FV2: a pin-ended double cross](../packages/galerkin/verification_collection.md#nafems-fv2-a-pin-ended-double-cross)): Criterion, fixed before the run: V2-b: groups of 1, 7, 1 and 7 modes, each spread over at most 0.5 %; Measured with 8 members an arm: 0.16 % and 0.55 %; Verdict: **registered, not met**
  - **Cause:** "its hub can move because the arms stretch"
  - **Next action:** not documented
  - **Impact:** Verification collection: published problems to run yourself: not established: "V2-b: groups of 1, 7, 1 and 7 modes, each spread over at most 0.5 %"
- **Item** ([NAFEMS FV15, FV16 and FV22: vibration of plates](../packages/galerkin/verification_collection.md#nafems-fv15-fv16-and-fv22-vibration-of-plates)): Criterion, fixed before the run: P3-a: FV15 within 1.5 %; Measured on 32 × 32, first model: 4.79 % at most; Verdict: **registered, not met**; Short diagonal, *post hoc*: 2.25 % at most
  - **Cause:** "Our first mesh cut the rhombus along its long diagonal, so every triangle had an angle of 135°. For FV15 the bound itself also leaves almost no room for a mesh: a Ritz solution of the plate with shear, which needs none, converges to 7.900, 12.812, 17.838, 18.911, 23.660 and 27.590 Hz, up to 1.45 % below the quoted values."
  - **Next action:** "Cut along the short diagonal, the same number of unknowns gives half the error"
  - **Impact:** Verification collection: published problems to run yourself: not established: "P3-a: FV15 within 1.5 %"
- **Item** ([NAFEMS FV15, FV16 and FV22: vibration of plates](../packages/galerkin/verification_collection.md#nafems-fv15-fv16-and-fv22-vibration-of-plates)): Criterion, fixed before the run: P3-b: FV22 within 2 %; Measured on 32 × 32, first model: 2.30 % at most; Verdict: **registered, not met**; Short diagonal, *post hoc*: 1.12 % at most
  - **Cause:** "Our first mesh cut the rhombus along its long diagonal, so every triangle had an angle of 135°."
  - **Next action:** "Cut along the short diagonal, the same number of unknowns gives half the error"
  - **Impact:** Verification collection: published problems to run yourself: not established: "P3-b: FV22 within 2 %"
- **Item** ([Buckling of a laminated panel with a hole](../packages/galerkin/verification_collection.md#buckling-of-a-laminated-panel-with-a-hole)): Criterion, fixed before the run: L1-c: second and third load within 5 % of S9R5; Measured on 16 rings: 5.61 % and 4.14 %; Verdict: **registered, not met**
  - **Cause:** "The loads rise with the mesh, and 16 rings are not yet enough."
  - **Next action:** "No change is planned: the full ladder stays at 16 rings."
  - **Impact:** Verification collection: published problems to run yourself: not established: "L1-c: second and third load within 5 % of S9R5"
- **Item** ([Peeling of a 3D double cantilever beam](../packages/galerkin/verification_collection.md#peeling-of-a-3d-double-cantilever-beam)): Criterion, fixed before the run: I1-b: the two meshes differ by less than 1 %; Measured: 4.2 % at most; Verdict: **registered, not met**
  - **Cause:** "Elements of 1 mm are too long for this interface: the force rises and falls a little each time the crack passes a row of elements."
  - **Next action:** "No change is planned: the full ladder stays at 1 and 0.5 mm."
  - **Impact:** Verification collection: published problems to run yourself: not established: "I1-b: the two meshes differ by less than 1 %"
- **Item** ([NAFEMS T3: a bar with an oscillating end temperature](../packages/galerkin/verification_collection.md#nafems-t3-a-bar-with-an-oscillating-end-temperature)): Criterion, fixed before the run: T2-b: order in the mesh size at least 1.7 on the last two levels; Measured: 1.89 against the exact series, 1.50 from the three values alone; Verdict: **not decidable as registered**
  - **Cause:** "The criterion did not say how to measure the order, and the two usual ways fall on either side of the bound."
  - **Next action:** not documented
  - **Impact:** Verification collection: published problems to run yourself: not established: "T2-b: order in the mesh size at least 1.7 on the last two levels"
- **Item** ([A skewed lid-driven cavity](../packages/galerkin/verification_collection.md#a-skewed-lid-driven-cavity)): Criterion, fixed before the run: F1-c: every change falls with the mesh size; Measured at n = 128: no: ψ at 30°, Re = 100 changes by 1.1·10⁻⁵, then 4.0·10⁻⁵; y at 30°, Re = 1000 by 1.0·10⁻⁴, then 2.1·10⁻⁴; the other ten fall; Verdict: **registered, not met**
  - **Cause:** "the reading jumps from mesh to mesh"
  - **Next action:** not documented
  - **Impact:** Verification collection: published problems to run yourself: not established: "F1-c: every change falls with the mesh size"
- **Item** ([TEAM problem 30: a three-phase induction motor](../packages/galerkin/verification_collection.md#team-problem-30-a-three-phase-induction-motor)): Criterion, fixed before the run: E4-a: torque and rotor loss within 2 % at both speeds; First model, 384: 2.32 % at most; Verdict: **registered, not met**; Later model, *post hoc*: 0.08 % at most
  - **Cause:** "Its wall is too close."
  - **Next action:** "then we moved the wall to 0.6 m"
  - **Impact:** Verification collection: published problems to run yourself: not established: "E4-a: torque and rotor loss within 2 % at both speeds"
- **Item** ([Focal lengths of an achromatic doublet](../packages/galerkin/verification_collection.md#focal-lengths-of-an-achromatic-doublet)): Criterion, fixed before the run: O1-d: the errors against the paraxial trace fall; Measured with 16 cells: focal length 0.00146 mm with 8 cells, 0.00148 with 16; Verdict: **registered, not met**
  - **Cause:** "The errors stop falling because the rays run 0.5 mm from the axis, not along it"
  - **Next action:** "No change is planned: against an exact trace of the same rays, made afterwards, the errors fall at every refinement"
  - **Impact:** Verification collection: published problems to run yourself: not established: "O1-d: the errors against the paraxial trace fall"

### [vibroacoustics3d.md](../packages/galerkin/vibroacoustics3d.md)

- **Item** ([Validation](../packages/galerkin/vibroacoustics3d.md#validation)): Criterion: V1, P1; Reference: ; Threshold: order (48 → 96) ≥ 1.8; Result: **not met**: 1.04 / 1.26 anechoic, 1.29 / 1.15 rigid
  - **Cause:** "This is the cross-section error that [3D acoustics](../packages/galerkin/acoustics3d.md) already diagnosed for its own tube, so the coupling is not the cause."
  - **Next action:** not documented
  - **Impact:** Time-harmonic 3D vibro-acoustics: not established: "V1, P1; Reference: ; Threshold: order (48 → 96) ≥ 1.8; Result: **not met**: 1.04 / 1.26 anechoic, 1.29 / 1.15 rigid"
- **Item** ([Validation](../packages/galerkin/vibroacoustics3d.md#validation)): Criterion: V1, P2; Reference: ; Threshold: e(96) ≤ 1e-4, order ≥ 2.7; Result: **not met**: e_p 1.46e-4 and 1.40e-4; orders 2.09 / 2.14, 1.90 / 2.12
  - **Cause:** "This is the cross-section error that [3D acoustics](../packages/galerkin/acoustics3d.md) already diagnosed for its own tube, so the coupling is not the cause."
  - **Next action:** not documented
  - **Impact:** Time-harmonic 3D vibro-acoustics: not established: "V1, P2; Reference: ; Threshold: e(96) ≤ 1e-4, order ≥ 2.7; Result: **not met**: e_p 1.46e-4 and 1.40e-4; orders 2.09 / 2.14, 1.90 / 2.12"
- **Item** ([Validation](../packages/galerkin/vibroacoustics3d.md#validation)): Criterion: V1r, P1; Reference: ; Threshold: last order ≥ 1.8; Result: **registered, not met**: 1.71 / 1.77 anechoic, 1.87 / 1.77 rigid
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Time-harmonic 3D vibro-acoustics: not established: "Criterion: V1r, P1; Reference: ; Threshold: last order ≥ 1.8"
- **Item** ([Validation](../packages/galerkin/vibroacoustics3d.md#validation)): Criterion: V2 polymer shell 0.1 < r < 0.2 m in a water shell to 0.5 m, octant with symmetry planes, inner surface free, p = 1 Pa outside, 3400 Hz; (n, m) = (2s, 4s); Reference: radial closed form (below); Threshold: P1: order (s 2 → 4) ≥ 1.7, e(4) ≤ 5e-2, tangential ≤ 5e-2; Result: met: orders 2.12 / 2.12, e_u 4.15e-2, tangential 1.16e-2; **not met**: e_p 5.85e-2
  - **Cause:** "The straight facets bound both elements' order on the curved interface."
  - **Next action:** not documented
  - **Impact:** Time-harmonic 3D vibro-acoustics: not established: "**not met**: e_p 5.85e-2"
- **Item** ([Validation](../packages/galerkin/vibroacoustics3d.md#validation)): Criterion: V2, P2; Reference: ; Threshold: order (2 → 4) ≥ 1.7; errors below P1's at s = 4; tangential ≤ 5e-2; Result: met: u order 2.17, 2.76e-3 < 4.15e-2 and 5.59e-3 < 5.85e-2, tangential 1.93e-3; **not met**: p order 1.53
  - **Cause:** "The straight facets bound both elements' order on the curved interface."
  - **Next action:** not documented
  - **Impact:** Time-harmonic 3D vibro-acoustics: not established: "**not met**: p order 1.53"
- **Item** ([Validation](../packages/galerkin/vibroacoustics3d.md#validation)): Change of the answers at the tests' size: nonzero modes; Threshold: relative ≤ 1e-9; Result: **registered, not met**: 2.6e-9. The cause is the error of the earlier answers: against eigenpairs polished with 40 digits they were off by up to 3.1e-9, the present ones by 5.4e-12
  - **Cause:** "The cause is the error of the earlier answers"
  - **Next action:** not documented
  - **Impact:** Time-harmonic 3D vibro-acoustics: not established: "nonzero modes; Threshold: relative ≤ 1e-9"

### [vibroacoustics3d_exterior.md](../packages/galerkin/vibroacoustics3d_exterior.md)

- **Item** ([Validation](../packages/galerkin/vibroacoustics3d_exterior.md#validation)): Criterion: the same at ka = 2; Threshold: same; Measured: **not met**: 7.1e-2 and 7.2e-2, orders 2.96, 2.97. A resonance of degree 3 lies at ka = 1.906 with damping 0.022: see [limitations](../packages/galerkin/vibroacoustics3d_exterior.md#limitations)
  - **Cause:** "A resonance of degree 3 lies at ka = 1.906 with damping 0.022"
  - **Next action:** not documented
  - **Impact:** A solid vibrating in an unbounded fluid: not established: "the same at ka = 2"
- **Item** ([Validation](../packages/galerkin/vibroacoustics3d_exterior.md#validation)): Criterion: fed less dissipated power equals the radiated one; Threshold: ≤ 1e-8 of their sum; Measured: in water at most 1.3e-9. **Not met** for the free steel shell in air at ka ≤ 0.43 (6 of 61 frequencies, at most 4.0e-6), nor without damping in a fluid of 1e-9 kg/m³ (0.33): see [limitations](../packages/galerkin/vibroacoustics3d_exterior.md#limitations)
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** A solid vibrating in an unbounded fluid: not established: "fed less dissipated power equals the radiated one"
- **Item** ([Validation](../packages/galerkin/vibroacoustics3d_exterior.md#validation)): Criterion: P2 steel shell in water, plane wave, at an inner resonance of its surface, ka = 3.1778 (162 nodes): the uncoupled boundary equation against the solver; Threshold: at least 5 times the error, or the case does not decide; solver ≤ 1.1 times the mean error at 0.97 and 1.03 times the frequency; Measured: **not decidable**: 3.3 times; 0.94. The mesh error of the shell hides the difference between the equations. On a solid steel sphere, chosen after this result: 6.3 times; 1.00
  - **Cause:** "The mesh error of the shell hides the difference between the equations."
  - **Next action:** not documented
  - **Impact:** A solid vibrating in an unbounded fluid: not established: "P2 steel shell in water, plane wave, at an inner resonance of its surface, ka = 3.1778 (162 nodes)"
- **Item** ([Validation](../packages/galerkin/vibroacoustics3d_exterior.md#validation)): Criterion: the solid's mesh warning, P2, damping ratio 0.1, 18 cells of a block (0.03 to 3 GPa) and an L shape (500 to 4,000 Hz): displacement 20 % or more off without a warning; 2 % or less off with one; Threshold: none; none; Measured: **not met**: 3 of 18, all on the block with 3.9 to 7.8 edges per shear wavelength, off by 31 to 70 %; none. The coarse surface shifts a resonance in water: without the fluid's force the same three are off by 0.3 to 4.6 %. A stricter rule would warn on the example's mesh at 300 Hz, where the edges are 6.8 to a wavelength
  - **Cause:** "The coarse surface shifts a resonance in water"
  - **Next action:** not documented
  - **Impact:** A solid vibrating in an unbounded fluid: not established: "displacement 20 % or more off without a warning"

### [viscoelastic.md](../packages/galerkin/viscoelastic.md)

- **Item** ([Validation](../packages/galerkin/viscoelastic.md#validation)): - **V10 is registered, not met.** The creep strain reaches the long-term value, but in its last steps it moves by about 1e-18 either way. That is rounding: 4.6e-16 relative. The criterion asked for monotone. The test asserts the long-term parts and only measures monotonicity.
  - **Cause:** "That is rounding: 4.6e-16 relative."
  - **Next action:** not documented
  - **Impact:** Linear viscoelasticity on linear tetrahedra (private): not established: "**V10 is registered, not met.**"
- **Item** ([Bilayer warpage (validation)](../packages/galerkin/viscoelastic.md#bilayer-warpage-validation)): Criterion: W1; Check: elastic plate (glassy and relaxed mold) against the laminate on meshes 10×10×4, 20×20×8, 40×40×16; Measured: errors 0.284, 0.089, 0.022 (glassy) and 0.452, 0.180, 0.066 (relaxed); Richardson 0.0119 and 0.0169; Registered: monotone; finest ≤ 5e-2; Richardson ≤ 1e-2: **not met**
  - **Cause:** "on these meshes it is still pre-asymptotic, with observed orders 1.55 and 1.25"
  - **Next action:** not documented
  - **Impact:** Linear viscoelasticity on linear tetrahedra (private): not established: "W1; Check: elastic plate (glassy and relaxed mold) against the laminate on meshes 10×10×4, 20×20×8, 40×40×16"
- **Item** ([Bilayer warpage (validation)](../packages/galerkin/viscoelastic.md#bilayer-warpage-validation)): Criterion: W2; Check: relaxation after a cooling step to 398 K, 20×20×8; Measured: 0.207 against the envelope 0.185; shape 0.032; Registered: ≤ envelope; shape ≤ 1e-2: **not met**
  - **Cause:** "Locked bending distorts the stiffness ratio that sets the plate's relaxation time scale, and the transient leaves the envelope of its two elastic end states."
  - **Next action:** not documented
  - **Impact:** Linear viscoelasticity on linear tetrahedra (private): not established: "W2; Check: relaxation after a cooling step to 398 K, 20×20×8; Measured: 0.207 against the envelope 0.185; shape 0.032; Registered: ≤ envelope; shape ≤ 1e-2"

### [viscoelastic_flow2d.md](../packages/galerkin/viscoelastic_flow2d.md)

- **Item** ([Validation](../packages/galerkin/viscoelastic_flow2d.md#validation)): Gate: V1 (a); Check: Oldroyd-B channel, lambda = 1e-6 s, ny 16: velocity and pressure within 1e-10 of `solve_stokes` with eta_0; Result: velocity 5.2e-11, met; pressure 1.16e-8, **registered, not met** (the P1 Psi error in tau_p,xx of the exact outlet traction, O(Wi h²)); Run: this head (dc7424ca), 2026-12-23
  - **Cause:** "the P1 Psi error in tau_p,xx of the exact outlet traction, O(Wi h²)"
  - **Next action:** not documented
  - **Impact:** 2D steady viscoelastic flow (Oldroyd-B, Giesekus): not established: "pressure 1.16e-8"
- **Item** ([Validation](../packages/galerkin/viscoelastic_flow2d.md#validation)): Gate: V1 (a), amendment 3; Check: the same at lambda = 1e-8 s, ny 32; Result: velocity 2.5e-11, met; pressure 5.47e-10, **registered, not met** (does not fall with lambda: the inflow is given as c, so log c at the inlet keeps a rounding error of about 1e-16 that eta_p/lambda amplifies; post hoc, imposing the exact log c at the inflow lowers it to 1.19e-10, still above the bound, and leaves lambda 1e-6 unchanged); Run: this head (dc7424ca), 2026-12-23
  - **Cause:** "the inflow is given as c, so log c at the inlet keeps a rounding error of about 1e-16 that eta_p/lambda amplifies"
  - **Next action:** not documented
  - **Impact:** 2D steady viscoelastic flow (Oldroyd-B, Giesekus): not established: "pressure 5.47e-10"
- **Item** ([Validation](../packages/galerkin/viscoelastic_flow2d.md#validation)): Gate: V1 (b); Check: cylinder C1: d(Wi) = max \|u(Wi) − u(1e-6)\| / max \|u(1e-6)\| at Wi 1e-4, 1e-3, 1e-2; slope ≥ 1.8 and d(1e-4) ≤ 1e-8; Result: d = 8.1e-6, 8.2e-5, 8.1e-4, slope 1.00, **registered, not met** (the departure is O(Wi), coefficient 0.081); Run: 2026-12-24 on ca918f8f, files split by case (each case from the solver's start); the solver's files are the same on this head; values unchanged to 4e-13 relative
  - **Cause:** "the departure is O(Wi), coefficient 0.081"
  - **Next action:** not documented
  - **Impact:** 2D steady viscoelastic flow (Oldroyd-B, Giesekus): not established: "slope ≥ 1.8 and d(1e-4) ≤ 1e-8"
- **Item** ([Validation](../packages/galerkin/viscoelastic_flow2d.md#validation)): Gate: V1 (b), amendment 3; Check: slope between Wi 1e-3 and 1e-2 ≥ 1.8; a = d(1e-4)/1e-4 falls from C1 to C2; Result: slope 0.997, **registered, not met**; a = 0.0811 (C1), 0.0793 (C2): falls, as h^0.02 with h the cylinder-surface edge length (2πR/95, 2πR/240); Run: 2026-12-24 on ca918f8f, files split by case (each case from the solver's start); the solver's files are the same on this head; values unchanged to 4e-13 relative
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 2D steady viscoelastic flow (Oldroyd-B, Giesekus): not established: "slope 0.997"
- **Item** ([Validation](../packages/galerkin/viscoelastic_flow2d.md#validation)): Gate: V1 (e); Check: lid cavity, Wi 1e-6, n = 8, 16, 32: e(n) against `solve_stokes` falls, last order ≥ 1.8; Result: 4.35e-7, 8.71e-7, 1.74e-6 (order −1.0), **registered, not met**: the gate's premise (amendment 1: the P1-stress limit differs from Taylor–Hood Stokes) does not hold here. With eta_a = eta_p and the symmetric DEVSS-G term, Psi = lambda (G + G^T) + O(lambda²) in P1 cancels the G term, so the Wi → 0 limit is the Taylor–Hood Stokes solution to O(Wi); what is left is the O(Wi) departure at the lid corners, growing like 1/h (post hoc analysis); Run: this head (dc7424ca), 2026-12-23
  - **Cause:** "the gate's premise (amendment 1: the P1-stress limit differs from Taylor–Hood Stokes) does not hold here"
  - **Next action:** not documented
  - **Impact:** 2D steady viscoelastic flow (Oldroyd-B, Giesekus): not established: "4.35e-7, 8.71e-7, 1.74e-6 (order −1.0)"
- **Item** ([Validation](../packages/galerkin/viscoelastic_flow2d.md#validation)): Gate: V3; Check: Giesekus channel, alpha 0.1, 0.3, 0.5, Wi_wall 0.5, 2, 5, beta 0.59 and 1/9, ny 32: velocity and flow rate ≤ 1e-4, wall shear ≤ 1e-3, N1 and N2 ≤ 3 e_I, all falling; Result: 15 of 18 cases met; **registered, not met**: alpha 0.1, Wi 0.5, N2 4.64e-3 > 3.51e-3 (beta 0.59) and 5.01e-3 > 3.29e-3 (beta 1/9); alpha 0.1, Wi 5, beta 1/9, velocity 2.13e-4 > 1e-4 (N2 is small at alpha 0.1, N2/N1 ≈ −alpha/2; the velocity error falls with order 2.1); Run: this head (dc7424ca), 2026-12-23
  - **Cause:** "N2 is small at alpha 0.1, N2/N1 ≈ −alpha/2"
  - **Next action:** not documented
  - **Impact:** 2D steady viscoelastic flow (Oldroyd-B, Giesekus): not established: "alpha 0.1, Wi 0.5, N2 4.64e-3 > 3.51e-3"
- **Item** ([Validation](../packages/galerkin/viscoelastic_flow2d.md#validation)): Gate: V6 (b); Check: the error falls C1 → C2 → C3 at every Wi unless below 2e-4 at the coarser level; Result: met at Wi 0.1, 0.3, 0.6, 0.7; Wi 0.5 **registered, not met** (C2 4.10e-4, C3 4.62e-4); Run: 2026-12-24 on ca918f8f, files split by case (each case from the solver's start); the solver's files are the same on this head; values unchanged to 4e-13 relative
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 2D steady viscoelastic flow (Oldroyd-B, Giesekus): not established: "Wi 0.5 **registered, not met** (C2 4.10e-4, C3 4.62e-4)"
- **Item** ([Validation](../packages/galerkin/viscoelastic_flow2d.md#validation)): Gate: V8; Check: 4:1 contraction, beta 1/9, half domain ≤ 30k triangles, L_c against Niethammer et al. M5 within 0.02 (0.03 at Wi 1.5), decreasing; length check ≤ 0.005; Result: amendment 3 (L_c on the upstream horizontal wall; definition changed after the values were seen): definition check (Newtonian, `solve_stokes`) 1.496; L_c 1.446, 1.368, 1.274 at Wi 0.5, 1.0, 1.5 (references 1.445, 1.367, 1.275), decreasing; length check 0.0018; met. On the registered vertical wall: 2.981, 2.958, **registered, not met** (the wrong wall for the published length). References at Re = 0.01, solved at rho = 0; Run: this head (dc7424ca), 2026-12-23 to 2026-12-24; the definition check and the four L_c unchanged to the last digit; the length check's base-domain L_c at Wi 1.0 moved by 2.1e-14 (1.367512140819827 to 1.3675121408198063, rounding), the 1.5x domain unchanged, the difference 0.0018 unchanged
  - **Cause:** "the wrong wall for the published length"
  - **Next action:** not documented
  - **Impact:** 2D steady viscoelastic flow (Oldroyd-B, Giesekus): not established: "On the registered vertical wall: 2.981, 2.958"
- **Item** ([Validation](../packages/galerkin/viscoelastic_flow2d.md#validation)): Gate: V10; Check: blind scikit-fem implementation, same mesh and rule, ≤ max(1e-9, 10 floors): Giesekus channel; Oldroyd-B cylinder C1, Wi 0.3; Result: channel: velocity 4.1e-6, pressure 1.1e-4, Psi 8.2e-6; cylinder: 1.6e-3, 1.1e-3, 3.3e-3 (drag 2.3e-5); **registered, not met**: the registration left the DEVSS-G form open, and the blind code used the gradient form eta_a (grad u − G):grad v, this engine the symmetric form; Run: this head (dc7424ca), 2026-12-23
  - **Cause:** "the registration left the DEVSS-G form open, and the blind code used the gradient form eta_a (grad u − G):grad v, this engine the symmetric form"
  - **Next action:** "the same against blind records solved with the symmetric form, after the weak form was defined"
  - **Impact:** 2D steady viscoelastic flow (Oldroyd-B, Giesekus): not established: "channel: velocity 4.1e-6, pressure 1.1e-4, Psi 8.2e-6"

### [wave_cells.md](../packages/galerkin/wave_cells.md)

- **Item** ([Thin sheets](../packages/galerkin/wave_cells.md#thin-sheets)): Case (truth: closed forms, or 48 cells across): Sheets up to one skin depth thick in regular cells: estimate / true; Threshold: ≥ 0.9; Measured: **not met:** 0.94 to 1.02, but 0.61 to 0.84 with cells as long as the sheet is thick and 2 or 4 through it
  - **Cause:** "The direction of the current is read from the cells around, which is far off in cells as long as the sheet is thick"
  - **Next action:** not documented
  - **Impact:** Cells for waves and for the skin depth: not established: "but 0.61 to 0.84 with cells as long as the sheet is thick"
- **Item** ([Thin sheets](../packages/galerkin/wave_cells.md#thin-sheets)): Case (truth: closed forms, or 48 cells across): 40 sheets in irregular cells: between 0.6 and 1.6; Threshold: 38; Measured: **not met: 35.** The other five have more than twice the true loss, and 0.35 to 0.51; below a true error of 50 %, 1.05 to 1.25
  - **Cause:** "The direction of the current is read from the cells around, which is far off in cells as long as the sheet is thick"
  - **Next action:** not documented
  - **Impact:** Cells for waves and for the skin depth: not established: "The other five have more than twice the true loss"

### [weak_form.md](../packages/galerkin/weak_form.md)

- **Item** ([Validation](../packages/galerkin/weak_form.md#validation)): C6; Criterion: 2D P2 elasticity (a 2 x 0.5 cantilever, 8 x 3 cells) against `element_order=2`; Registered bound: rel ≤ 1e-12; Measured: **registered, not met: 1.02e-11**
  - **Cause:** "Under load, the difference is rounding amplified by the cantilever's conditioning"
  - **Next action:** "A post hoc test bounds the difference by 4 eps cond(K_ff)."
  - **Impact:** User-defined PDEs as weak forms: not established: "2D P2 elasticity (a 2 x 0.5 cantilever, 8 x 3 cells) against `element_order=2`"
- **Item** ([Validation](../packages/galerkin/weak_form.md#validation)): C11; Criterion: 3D elasticity, P1, n = 2, 4, 8; Registered bound: L2 ≥ 1.85, H1 ≥ 0.9; Measured: **registered, not met: L2 1.61** (H1 0.99)
  - **Cause:** "The n = 2, 4, 8 meshes are coarse"
  - **Next action:** "The slow test asserts the registered bounds on those meshes."
  - **Impact:** User-defined PDEs as weak forms: not established: "C11; Criterion: 3D elasticity, P1, n = 2, 4, 8; Registered bound: L2 ≥ 1.85, H1 ≥ 0.9; Measured: **registered, not met: L2 1.61**"

## galerkin-refsol

### [permanent_magnet_3d.md](../packages/galerkin-refsol/permanent_magnet_3d.md)

- **Item** ([Block checks](../packages/galerkin-refsol/permanent_magnet_3d.md#block-checks)): `tests/refsol/test_permanent_magnet_3d_cuboid.py` rewrites the face-charge formulas in mpmath (50 digits). The gates were fixed before the results. A first implementation that summed the corners in double precision missed K1 and K5(a)(b) (1.07e-11, 1.9e-12 and 2.2e-12 against 1e-13), and its K3 was undecidable under its quadrature rule. That record stands. In the revised implementation, the mpmath rewrite first confirmed that the formulas themselves are symmetric (Newton 2.1e-47, mirror 2.5e-47). The corner sums then moved to 32-digit mpmath, with the gates unchanged.
  - **Cause:** "A first implementation that summed the corners in double precision missed K1 and K5(a)(b) (1.07e-11, 1.9e-12 and 2.2e-12 against 1e-13)"
  - **Next action:** "The corner sums then moved to 32-digit mpmath, with the gates unchanged."
  - **Impact:** refsol.permanent_magnet_3d — closed-form 3D permanent-magnet fields, forces and torques: not established: "missed K1 and K5(a)(b) (1.07e-11, 1.9e-12 and 2.2e-12 against 1e-13), and its K3 was undecidable under its quadrature rule"

### [view_factors_2d.md](../packages/galerkin-refsol/view_factors_2d.md)

- **Item** ([Self-checks](../packages/galerkin-refsol/view_factors_2d.md#self-checks)): - **Small disc (measured, unmet registered check):** the registered check "the difference from the free strips at most halves when a halves" is not met. The measured ratios are 0.5105 and 0.5052, because the blocked measure is concave in a. The added check confirms the first-order term `a 2 atan(w/h)/w`: its relative correction halves with a (0.040, 0.020, 0.010).
  - **Cause:** "because the blocked measure is concave in a"
  - **Next action:** "The added check confirms the first-order term `a 2 atan(w/h)/w`"
  - **Impact:** refsol.view_factors_2d — closed-form 2D view factors: not established: "the registered check "the difference from the free strips at most halves when a halves" is not met"

## meshine

### [overview.md](../packages/meshine/overview.md)

- **Item** ([Self-checks](../packages/meshine/overview.md#self-checks)): On two inputs of `tests/meshine/test_refine_cost.py` the condition is registered, not met, because Qhull's triangulation already breaks it before smoothing (recorded post hoc). The strip 0.2 / 0.06 has 639 interior edges at worst -1.3e-10 of the largest cotangent with `smooth=0` (nearly cocircular points) and 6 at -6.5e-12 after smoothing. The short side edge of 1.4e-7 has 2 interior edges at -0.11 with `smooth=0`, below `QHULL_SAFE_FRACTION`, and 2 at -0.037 after smoothing. For those two the test configuration checks the measured behaviour instead: the smoothing neither creates nor deepens a violation. An earlier form of the acceptance let an edge that was already bad by rounding get worse (-1.3e-10 to -0.094 on the strip); a test fails on it.
  - **Cause:** "because Qhull's triangulation already breaks it before smoothing"
  - **Next action:** not documented
  - **Impact:** meshine — a small quality triangle mesher for multi-material planar domains: not established: "On two inputs of `tests/meshine/test_refine_cost.py` the condition is registered, not met"

## meshloom

### [acceptance.md](../packages/meshloom/acceptance.md)

- **Item** ([meshloom version 1 (polyhedral and builder inputs)](../packages/meshloom/acceptance.md#meshloom-version-1-polyhedral-and-builder-inputs)): ID: V14; Gate: benchmark; Status: `failed`; Evidence: graded 1M cube, 1,005,617 tetrahedra, 5 fresh processes, one thread: peak RSS 0.81 GiB (≤ 1 GiB holds); median 112.1 s on `42233693` (109.7 s on `0250f06ee`), so the ≤ 60 s bound is not met. Cause: most of the time is in the improvement passes (flips and smoothing). Next action: none planned; the bound stays. The time ratios to Gmsh, part (i), were not measured on this commit
  - **Cause:** "most of the time is in the improvement passes (flips and smoothing)"
  - **Next action:** "none planned; the bound stays"
  - **Impact:** meshloom acceptance record: not established: "median 112.1 s on `42233693` (109.7 s on `0250f06ee`), so the ≤ 60 s bound is not met"

## physmat

### [overview.md](../packages/physmat/overview.md)

- **Item** ([Structural alloys](../packages/physmat/overview.md#structural-alloys)): Two checks of the sources against their own printed values are registered, not met. Neither changes an entered value: Kim's Eq. (24) reproduces his Table 7 within half the last printed digit at 12 of 14 temperatures (0.561 digit off at 800 K, 0.500 at 1200 K; Table 7 was computed from densities and Eq. (24) fitted to it), and Pichler's Table 6 V/V0 is not D₀/D to 5×10⁻⁴ (up to 1.44×10⁻³ at 1000 K; the column rises linearly by 0.008 per 100 K).
  - **Cause:** "Table 7 was computed from densities and Eq. (24) fitted to it"
  - **Next action:** not documented
  - **Impact:** physmat — material properties for physics solvers: not established: "Pichler's Table 6 V/V0 is not D₀/D to 5×10⁻⁴"
- **Item** ([Further metals](../packages/physmat/overview.md#further-metals)): - Titanium c_p (alpha phase), 298.15–1100 K: NASA/TP-3287/REV1 Table III.46 against NIST-JANAF is registered, not met. The largest spread is 13.29 % at 1100 K, beyond twice the class tolerance (6 %); it is 3.28 % at 800 K and at most 1.91 % at the other eight temperatures. The registered range is not shortened after the comparison.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** physmat — material properties for physics solvers: not established: "The largest spread is 13.29 % at 1100 K, beyond twice the class tolerance (6 %)"
- **Item** ([Further metals](../packages/physmat/overview.md#further-metals)): - Iron thermal conductivity: registered, not met. The second source's equation (Hust & Lankford 1984) had to reproduce its report's own Table 4.4.1 within 0.5 W/(m K) at 30 points before any comparison; one misses (78.48 against 79 at 300 K, RRR 100). The pair with Ho, Powell & Liley was not compared.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** physmat — material properties for physics solvers: not established: "one misses (78.48 against 79 at 300 K, RRR 100)"
- **Item** ([Fluids at 1 atm](../packages/physmat/overview.md#fluids-at-1-atm)): - Air thermal conductivity, 200–600 K: Circular 564 Table 2-9 against TP-1906 is registered, not met. The largest spread is 4.85 % at 500 K, beyond twice the class tolerance (4 %) at 400–600 K; Circular 564 states its conductivity "within 4 percent".
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** physmat — material properties for physics solvers: not established: "The largest spread is 4.85 % at 500 K"
- **Item** ([Fluids at 1 atm](../packages/physmat/overview.md#fluids-at-1-atm)): Four checks of the sources against their own equations are registered, not met. None changes an entered value: Circular 564's viscosity equation misses its table by more than half the last printed digit at 20 of 65 entered temperatures (worst 1.3 digits at 780 K), its conductivity equation at 6 of 41 (worst 0.87 digit at 230 K); Bingham & Jackson's Eq. (10), in the form they print, misses their Table 6 at 42 of 91 entered points (worst 4.8 digits at 6 °C, 0.03 %); Osborne et al.'s equation misses their Table 6 at 3 of 91 points (by 0.51 digit).
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** physmat — material properties for physics solvers: not established: "Circular 564's viscosity equation misses its table"

## simcase

### [acoustic_bands.md](../packages/simcase/acoustic_bands.md)

- **Item** ([The warning, and what it misses](../packages/simcase/acoustic_bands.md#the-warning-and-what-it-misses)): - An earlier case of three side tubes, run before the rules on trust, was registered as no miss above 1.5 times the threshold and no warning below half of it: not met, with 20 to 40 misses in 960 bands. Run again with the rules it has no miss, but 4 warnings below half the threshold at 4 steps, so it stays not met. Halving the step instead of fitting missed 97, 61 and 51 bands of it.
  - **Cause:** not documented
  - **Next action:** "solve again with more frequencies per band and compare"
  - **Impact:** Transmission loss and absorption per one-third octave band: not established: "no warning below half of it"
- **Item** ([The warning, and what it misses](../packages/simcase/acoustic_bands.md#the-warning-and-what-it-misses)): - That the last rule costs under 12 % of the bands rightly called resolved was expected for every set: not met for the duct with side tubes and a film, where it is 13 to 17 %. They are "not judged" instead.
  - **Cause:** not documented
  - **Next action:** "solve again with more frequencies per band and compare"
  - **Impact:** Transmission loss and absorption per one-third octave band: not established: "costs under 12 % of the bands rightly called resolved"

### [buoyant_flow3d.md](../packages/simcase/buoyant_flow3d.md)

- **Item** ([Validation](../packages/simcase/buoyant_flow3d.md#validation)): Criterion: K11 rounding; Case: the cube at n = 2, at 593.15 K with wall differences of 1e-6 K and 1e-10 K, against the engine at 0 K with the same differences (a document refuses 0 K); Gate: 1e-6 K: within 1e-7, no warning; 1e-10 K: `W-ROUNDING-RESOLUTION` at `prescribed_temperature`, its stated resolution at least the measured velocity error; Measured: 1e-6 K: 1.1e-15, no warning (as at 0 K). 1e-10 K: registered, not met: the engine refuses the solve (eps T0 / dT = 1.3e-3, above its limit 1e-3), so the kind refuses it with `E-CONTRACT` at `prescribed_temperature`; post hoc, 3e-10 K (4.4e-4) gives the code, stated 4.4e-4 against 2.8e-11 measured
  - **Cause:** "the engine refuses the solve (eps T0 / dT = 1.3e-3, above its limit 1e-3)"
  - **Next action:** not documented
  - **Impact:** Natural convection in 3D documents (`thermal.buoyant3d`): not established: "1e-10 K: `W-ROUNDING-RESOLUTION` at `prescribed_temperature`, its stated resolution at least the measured velocity error"
- **Item** ([Telling the wrong answers (second registration, 2026-12-31)](../packages/simcase/buoyant_flow3d.md#telling-the-wrong-answers-second-registration-2026-12-31)): Criterion: R-A3 the corner's advice; Gate: a re-solve at the advised size is within 5 % or warns again; Measured: the advised sizes, 2.1, 1.6 and 1.2 mm, are above the kind's size limit (274,680 to 901,722 unknowns against 154,457) and are refused: registered, not met. No mesh stayed silent and wrong; halving the size moved the gravity-0 corner box from 69 % to 30 % high, and 3 mm and 2.5 mm to 11.9 %
  - **Cause:** "are above the kind's size limit (274,680 to 901,722 unknowns against 154,457) and are refused"
  - **Next action:** not documented
  - **Impact:** Natural convection in 3D documents (`thermal.buoyant3d`): not established: "the advised sizes, 2.1, 1.6 and 1.2 mm"
- **Item** ([Telling the wrong answers (second registration, 2026-12-31)](../packages/simcase/buoyant_flow3d.md#telling-the-wrong-answers-second-registration-2026-12-31)): Criterion: R-CD2 right meshes silent; Gate: at least 10 right meshes, none warned; Measured: 12 right meshes; 10 silent; the cube heated from below at Ra 2000 carries `W-REST-ABOVE-ONSET` on both its meshes: registered, not met (the warning's onset is the unbounded layer's 1708; a closed cube's lies near 3400)
  - **Cause:** "the warning's onset is the unbounded layer's 1708; a closed cube's lies near 3400"
  - **Next action:** not documented
  - **Impact:** Natural convection in 3D documents (`thermal.buoyant3d`): not established: "the cube heated from below at Ra 2000 carries `W-REST-ABOVE-ONSET` on both its meshes"
- **Item** ([Telling the wrong answers (second registration, 2026-12-31)](../packages/simcase/buoyant_flow3d.md#telling-the-wrong-answers-second-registration-2026-12-31)): Criterion: R-F2 a real rest; Gate: the cube heated from below at Ra 6000, left at rest, warns; at Ra 2000 silent; Measured: Ra 6000: max\|u\| L / alpha 0.33 and 0.043, warned; Ra 2000 warned too: registered, not met
  - **Cause:** "the warning's onset is the unbounded layer's 1708; a closed cube's lies near 3400"
  - **Next action:** not documented
  - **Impact:** Natural convection in 3D documents (`thermal.buoyant3d`): not established: "Ra 2000 warned too"
- **Item** ([Telling the wrong answers (second registration, 2026-12-31)](../packages/simcase/buoyant_flow3d.md#telling-the-wrong-answers-second-registration-2026-12-31)): Criterion: J1 square boxes A = 1, 2 and 2.5 (2.5 against its own onset, 1,872); Gate: at 0.85 no warning; at 1.15 `W-REST-ABOVE-ONSET` where the run ends at rest; Measured: 11 of 12 as required (max\|u\| L / alpha 0.016 to 0.22); A = 2.5 at 1.15 on 3.3 mm was refused (no convergence): not decidable
  - **Cause:** "was refused (no convergence)"
  - **Next action:** not documented
  - **Impact:** Natural convection in 3D documents (`thermal.buoyant3d`): not established: "A = 2.5 at 1.15 on 3.3 mm was refused (no convergence): not decidable"
- **Item** ([Telling the wrong answers (second registration, 2026-12-31)](../packages/simcase/buoyant_flow3d.md#telling-the-wrong-answers-second-registration-2026-12-31)): Criterion: J3 the cube with one side open at Ra 2500; Gate: still warned (1708); Measured: registered, not met: the open cube does not stay at rest (max\|u\| L / alpha 6.8, air entering through the open face), so the warning's condition is not reached; an engine test shows the 1708 for an open box (post hoc)
  - **Cause:** "the open cube does not stay at rest (max\|u\| L / alpha 6.8, air entering through the open face)"
  - **Next action:** "an engine test shows the 1708 for an open box (post hoc)"
  - **Impact:** Natural convection in 3D documents (`thermal.buoyant3d`): not established: "so the warning's condition is not reached"
- **Item** ([Telling the wrong answers (second registration, 2026-12-31)](../packages/simcase/buoyant_flow3d.md#telling-the-wrong-answers-second-registration-2026-12-31)): Criterion: K3 six shapes not in the table (A = 0.33, 0.6, 0.9, 1.25, 3.5, 5) at 0.85 and 1.15 of their own onsets, at H/5; Gate: silent below; warned above where at rest; Measured: 9 of 9 decided as required; A = 5 at H/5 above the size limit (both) and A = 3.5 at 1.15 not converged: not decidable. Post hoc at H/4: A = 3.5 at 1.15 warned, A = 5 at 0.85 silent, A = 5 at 1.15 not converged
  - **Cause:** "A = 5 at H/5 above the size limit (both) and A = 3.5 at 1.15 not converged"
  - **Next action:** "Post hoc at H/4: A = 3.5 at 1.15 warned, A = 5 at 0.85 silent, A = 5 at 1.15 not converged"
  - **Impact:** Natural convection in 3D documents (`thermal.buoyant3d`): not established: "not decidable"
- **Item** ([Telling the wrong answers (second registration, 2026-12-31)](../packages/simcase/buoyant_flow3d.md#telling-the-wrong-answers-second-registration-2026-12-31)): Criterion: L2 the cube side-heated by 1 mK at 16 mm; Gate: `W-MESH-CHANGE`; Measured: registered, not met: at 1 mK the cube conducts (Ra 0.8) and the check, which is made, measures 3.9e-7; a test holds that 1 mK is judged, not floored
  - **Cause:** "at 1 mK the cube conducts (Ra 0.8) and the check, which is made, measures 3.9e-7"
  - **Next action:** "a test holds that 1 mK is judged, not floored"
  - **Impact:** Natural convection in 3D documents (`thermal.buoyant3d`): not established: "at 1 mK the cube conducts (Ra 0.8)"
- **Item** ([Boxes of unequal widths (fourth registration, 2027-01-01)](../packages/simcase/buoyant_flow3d.md#boxes-of-unequal-widths-fourth-registration-2027-01-01)): Criterion: Q2 the same runs: no right rest warned; Gate: no `W-REST-ABOVE-ONSET`; Measured: registered, not met: 6 of 11 were warned. The reference failed, not the rule: released in one step, Newton went back to rest even at twice the onset, where the measured onset is half the Rayleigh number. Post hoc, releasing the force in steps (1, 0.5, 0.25, 0.1, 0.03, 0.01, 0) from rolls about as wide as the box is tall, all six move, 13 to 74 % off in their wall heat. So every warned run is wrong, and every right run (all at 0.85) is silent or carries `I-REST-BETWEEN-ONSETS`
  - **Cause:** "The reference failed, not the rule: released in one step, Newton went back to rest even at twice the onset"
  - **Next action:** "Post hoc, releasing the force in steps (1, 0.5, 0.25, 0.1, 0.03, 0.01, 0) from rolls about as wide as the box is tall, all six move, 13 to 74 % off in their wall heat"
  - **Impact:** Natural convection in 3D documents (`thermal.buoyant3d`): not established: "6 of 11 were warned"
- **Item** ([Boxes of unequal widths (fourth registration, 2027-01-01)](../packages/simcase/buoyant_flow3d.md#boxes-of-unequal-widths-fourth-registration-2027-01-01)): Criterion: Q the 80 × 20 × 40 mm box at 4 mm; Gate: decided; Measured: not decidable: all three refused with `E-CONTINUATION-STOPPED`. Post hoc at 5 mm: 0.85 silent and right; 1.15 warned and wrong (1.3 % by the registered reference, 9.4 % by the stepwise one); 2.0 warned and wrong (right by the registered reference, 61.5 % off by the stepwise one)
  - **Cause:** "all three refused with `E-CONTINUATION-STOPPED`"
  - **Next action:** "Post hoc at 5 mm: 0.85 silent and right; 1.15 warned and wrong (1.3 % by the registered reference, 9.4 % by the stepwise one)"
  - **Impact:** Natural convection in 3D documents (`thermal.buoyant3d`): not established: "not decidable"
- **Item** ([Coarse meshes without false warnings (sixth registration, 2027-01-01)](../packages/simcase/buoyant_flow3d.md#coarse-meshes-without-false-warnings-sixth-registration-2027-01-01)): Criterion: C1 at 1.2 and 1.6 of the true onset; Gate: every rest warned; Measured: 19 of 19 decided; 60 × 20 × 60 at 1.2 on 8 mm refused with `E-CONTINUATION-STOPPED` (not decidable)
  - **Cause:** "60 × 20 × 60 at 1.2 on 8 mm refused with `E-CONTINUATION-STOPPED` (not decidable)"
  - **Next action:** not documented
  - **Impact:** Natural convection in 3D documents (`thermal.buoyant3d`): not established: "not decidable"
- **Item** ([A lower limit on the extrapolation (tenth registration, 2027-01-01)](../packages/simcase/buoyant_flow3d.md#a-lower-limit-on-the-extrapolation-tenth-registration-2027-01-01)): The ninth registration's refined meshes were square boxes held at both faces, so the table decided them. Two refined meshes inside the band were added after it. One, a 2 x 2 x 1 box with a flux below and 4 layers in its first 15 % (1.06 cells along g, counted by volume), was at rest at 1.02 of its own onset and was only noted (`I-REST-BETWEEN-ONSETS`). Its own onset, 2,465, and that of the mesh split into eight, 2,172, extrapolate to 2,143; the true one is 1,703. That was registered, not met. The extrapolation is now used only from 1.8 cells along g (uniform meshes of nominally 2 cells read 1.99 to 2.06); below that no onset is read and the rest is warned as not measured. Judged on 0504d42349:
  - **Cause:** "Its own onset, 2,465, and that of the mesh split into eight, 2,172, extrapolate to 2,143; the true one is 1,703."
  - **Next action:** "The extrapolation is now used only from 1.8 cells along g"
  - **Impact:** Natural convection in 3D documents (`thermal.buoyant3d`): not established: "was at rest at 1.02 of its own onset and was only noted"

### [cad_analysis_acceptance.md](../packages/simcase/cad_analysis_acceptance.md)

- **Item** ([Tolerances](../packages/simcase/cad_analysis_acceptance.md#tolerances)): - **Convergence order:** P1 converges at order 2 in the L2 norm and in a reaction heat rate, and inscribed sampling adds an O(h²) geometric error when the sag follows h (**Q1**). The independent runs show 1.68 (Q) and 1.86 (RMS) between 1 and 0.5 mm on the ring and 1.89 to 1.99 on the disc, but below 1 on the coarse pair. So N1 and N2 require every error to decrease and an order of at least 1.5 on the finest pair only. N1 was registered with h = 2, 1 and 0.5 mm; its pair between 1 and 0.5 mm gave 1.44 on a mesh denser than its nominal size at 1 mm, so the registered criterion was not met, and on 2026-12-09, after the result, the user moved its finest pair to 0.5 and 0.25 mm (independent 1.75). The threshold 1.5 and the finest bounds are unchanged; the bounds now apply at 0.25 mm. The ring's 0.25 mm column above and its levels 0.7071 and 0.35 mm in the corpus come from a second independent run on that day.
  - **Cause:** "its pair between 1 and 0.5 mm gave 1.44 on a mesh denser than its nominal size at 1 mm"
  - **Next action:** "on 2026-12-09, after the result, the user moved its finest pair to 0.5 and 0.25 mm (independent 1.75)"
  - **Impact:** CAD analysis meshes and steady heat acceptance (pre-registration): not established: "N1 was registered with h = 2, 1 and 0.5 mm; its pair between 1 and 0.5 mm gave 1.44"
- **Item** ([5. Convergence and conservation](../packages/simcase/cad_analysis_acceptance.md#5-convergence-and-conservation)): ID: N1; Status: wired; Case: P1 convergence on the hollow cylinder at h = 2, 1, 0.5 and 0.25 mm; Expected: RMS error over the volume, divided by ΔT = 50 K: decreasing, observed order ≥ 1.5 between h = 0.5 and 0.25 mm, at most 2e-3 at 0.25 mm. Relative error of Q: decreasing, at most 7e-4 at 0.25 mm. Registered with h = 2, 1 and 0.5 mm and the order between 1 and 0.5 mm. Result, decided after the result by the user on 2026-12-09: the registered criterion was not met. On the mesh bundle at 3c579c2 (meshloom guard, Lawson flips on curved faces before they are locked), the RMS error over ΔT was 2.356e-3, 1.067e-3, 3.940e-4 and 1.136e-4 at h = 2, 1, 0.5 and 0.25 mm: decreasing, and at independent levels from h = 0.5 mm on (scikit-fem P1 on Gmsh: 3.944e-4, 1.174e-4). Its order between h = 1 and 0.5 was 1.44, below the registered 1.5. The run at h = 1 mm is better than the independent one (1.067e-3 against 1.432e-3) because its mesh is denser than the nominal size gives: 20,906 tetrahedra against 4,510, 80,217 against 31,250 at h = 0.5 and 331,196 against 237,360 at 0.25. Against the effective size (V/N)^(1/3) the orders are 2.22 and 2.63, so the low nominal order is a pre-asymptotic mesh-density effect, not a geometric floor: the sag followed h^2 (inner wall 4.437e-2, 1.110e-2, 2.940e-3 mm at h = 2, 1, 0.5 mm, measured on main e5f4134 with the guard) and the largest nodal error at h = 0.5 mm was 0.0501 K, near the inner wall (independent 0.0723 K). Before the Lawson flips, a cluster of points on the top cap gave a largest nodal error of 0.2303 K at h = 0.25 mm; after them, 0.0171 K (independent 0.0247 K). The threshold 1.5, the decreasing condition and both finest bounds are unchanged; the judged pair moved to h = 0.5 and 0.25 mm (order 1.79 there, independent 1.75), and the finest bounds now apply at 0.25 mm, which is stricter. Q there: 1.67e-4 and 6.72e-5 at h = 0.5 and 0.25 mm. (Q1) From stage 5c each level carries its curve tolerance, h^2 / (16 rho_min) with rho_min = 10 mm the inner wall's radius (0.025, 0.00625, 0.0015625 and 0.000390625 mm): the worker's default of 0.1 mm (contract version 9 section 7) does not shrink with h, so without it the study's geometric error would not fall with h; half the deviation the size alone allows (h^2 / (8 rho_min)), the tolerance binds on both walls at every level and the deviation falls as h^2. Measured on the stage 5b worker and on the meshing branch (7b647ef), the same on both: RMS over dT 2.479e-3, 1.247e-3, 4.245e-4, 1.163e-4 (order 1.87 on the finest pair), rate 1.845e-3, 8.490e-4, 2.940e-4, 8.259e-5; the bounds unchanged.
  - **Cause:** "the low nominal order is a pre-asymptotic mesh-density effect, not a geometric floor"
  - **Next action:** "the judged pair moved to h = 0.5 and 0.25 mm (order 1.79 there, independent 1.75)"
  - **Impact:** CAD analysis meshes and steady heat acceptance (pre-registration): not established: "Its order between h = 1 and 0.5 was 1.44, below the registered 1.5."

### [cad_document_v16.md](../packages/simcase/cad_document_v16.md)

- **Item** ([19.7 Registered cases](../packages/simcase/cad_document_v16.md#197-registered-cases)): - **SW1**: a hanging bar 10 × 10 × 100 mm, z up, its top face on a roller (`u_z = 0`) and rollers on x = 0 and y = 0, under `[0, 0, -g]`. Then `σ_zz = ρ g z` (z from the free end), every other stress 0, `u_z = ρ g (z² − L²) / (2E)`, the free end moves by `ρ g L² / (2E)` = 1.912e-9 m and the largest stress is `ρ g L` = 7 649 Pa. Exact at element order 2 (the displacement is quadratic); at order 1 the error falls at order 2 in h over three sizes. A clamped top is not exact, nor a roller with `ν` ≠ 0. Registered, not met at order 1: between h 2.5 and 1.25 mm the largest nodal error fell at order 1.24, not at least 1.8 (8.25e-4, 2.23e-4 and 9.47e-5 of the free end's movement at 5, 2.5 and 1.25 mm); at 0.625 mm, measured after the result, 2.58e-5, order 1.88 from 1.25 mm, so the 1.25 mm mesh's largest error is the outlier.
  - **Cause:** "the 1.25 mm mesh's largest error is the outlier"
  - **Next action:** not documented
  - **Impact:** CAD document version 16: imports, clean-up for analysis and regions: not established: "between h 2.5 and 1.25 mm the largest nodal error fell at order 1.24"

### [cad_document_v17.md](../packages/simcase/cad_document_v17.md)

- **Item** ([14. What passes between bodies that meet three or more at an edge](../packages/simcase/cad_document_v17.md#14-what-passes-between-bodies-that-meet-three-or-more-at-an-edge)): Gate: N1 every body balances; Registered: T, square and random assemblies, `electric` and `joule`, one way and coupled: what goes through a body's faces and contacts adds up to 0 within 1e-9 of its terms. Studio's reader keeps that limit for every body; Result: met on the T and the square, to 1e-14 for currents and 1e-11 for heat, one way, coupled, transient and on meshes of their own. Of 193 random assemblies 191 are read. **Registered, not met** on the other two: two conductors touch there along an edge only, and a current passes that is under 1 % or beside an electrode, so that no note of section 13 and no contact tells of it
  - **Cause:** "two conductors touch there along an edge only, and a current passes that is under 1 % or beside an electrode, so that no note of section 13 and no contact tells of it"
  - **Next action:** not documented
  - **Impact:** CAD document version 17: natural frequencies: not established: "Of 193 random assemblies 191 are read"

### [cavity3d.md](../packages/simcase/cavity3d.md)

- **Item** ([Is the mesh fine enough?](../packages/simcase/cavity3d.md#is-the-mesh-fine-enough)): Judged on 381 new random boxes (271 with conducting walls; ε_r 1 to 12; mode numbers 1 and 2; 1 to 11 cells an axis): 190 warned boxes solved again with the counts to try; Threshold: no warning, within 5 %; Measured: **not met**: 7 still warn, 6 are 7.5 to 28 % off
  - **Cause:** "because the mesh shifts both"
  - **Next action:** "ask for several modes (`mode_count`) and tell them apart by their fields"
  - **Impact:** Rectangular cavity document and results: not established: "190 warned boxes solved again with the counts to try"

### [compressible_flow2d.md](../packages/simcase/compressible_flow2d.md)

- **Item** ([Compressible flow documents (`flow.compressible2d`)](../packages/simcase/compressible_flow2d.md#compressible-flow-documents-flowcompressible2d)): - [`compressible_conical_nozzle.json`](../../examples/simcase/compressible_conical_nozzle.json): a conical converging–diverging nozzle (inlet radius 0.15 m, throat 0.10 m, exit 0.15 m), 5 bar and 300 K in, a supersonic exit, **started from 1 bar at rest** (from nearly the total pressure a nozzle starts slowly: see the engine page), 30 mm elements, 14.63 ms (10.3 acoustic transits); 45 s, settled. Its mass flow is 36.34 kg/s against the choked 36.65 kg/s (−0.86 %) and its exit Mach number 2.31 against 2.33. It reports two `I-STARTUP-MISUSE` (gas entered through the supersonic outflow and the inflow was clipped while the nozzle started, both before the last tenth): information, not warnings, and expected for a start-up. The study measured the 291 s and 2,589 s of its first, finer forms against a registered limit of 60 s (registered, not met), and this coarser form was chosen after that.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Compressible flow documents (`flow.compressible2d`): not established: "against a registered limit of 60 s"
- **Item** ([Misuse of the in- and outflow conditions](../packages/simcase/compressible_flow2d.md#misuse-of-the-in--and-outflow-conditions)): Of 1,304 random right flows (shock tubes, blasts, wedges, steps, corners, pistons, streams into gas of another density) the rule refused none. Of 120 subsonic channels with tall bumps near the outlet it refused 66 and 52 came back. None of those should have held a cell above twice the given total enthalpy, but two did (registered, not met), in 0.1 and 0.3 % of the mass; in an earlier sample of 54 it was three, and the highest pressure of one was 4.4 times the supply. They had broken up earlier and calmed down, and only a few hot cells were left, too little gas for the rule. All five carry `W-OUTFLOW-BACKFLOW` and `W-NOT-STEADY`: with both warnings, do not use the result.
  - **Cause:** "They had broken up earlier and calmed down, and only a few hot cells were left, too little gas for the rule."
  - **Next action:** not documented
  - **Impact:** Compressible flow documents (`flow.compressible2d`): not established: "None of those should have held a cell above twice the given total enthalpy"
- **Item** ([Validation](../packages/simcase/compressible_flow2d.md#validation)): Id: K11; Case: The wedge example alone, one thread; Gate: ≤ 60 s; Measured: 66.4–68.7 s in four runs, its CPU time equal to its wall time (the engine call alone 59.0 s): **registered, not met**
  - **Cause:** "The document mesher makes 4,713 triangles at h = 25 mm"
  - **Next action:** not documented
  - **Impact:** Compressible flow documents (`flow.compressible2d`): not established: "≤ 60 s"
- **Item** ([Validation](../packages/simcase/compressible_flow2d.md#validation)): **K11, not met.** The registration estimated 2,420 triangles (2A/h²) and 12–27 s. The document mesher makes 4,713 triangles at h = 25 mm, and the run took 2,405 steps at 5.9e-6 s per cell-step (the registration's rate 4.8e-6), so the wedge takes about 67 s on this machine, with other jobs running on its other cores. The example keeps the registered element size and end time.
  - **Cause:** "The document mesher makes 4,713 triangles at h = 25 mm"
  - **Next action:** not documented
  - **Impact:** Compressible flow documents (`flow.compressible2d`): not established: "the wedge takes about 67 s on this machine"

### [conjugate_heat.md](../packages/simcase/conjugate_heat.md)

- **Item** ([Validation](../packages/simcase/conjugate_heat.md#validation)): Check: K4; Case: `relative_energy_balance`, 3D example at 0.4 mm (P2), the finest of its registered ladder; Threshold: ≤ 1e-3; Measured: 5.25e-3: registered, not met
  - **Cause:** "the P2 balance follows the flow's discrete divergence, which shrinks slowly with h"
  - **Next action:** "Judge a 3D result by its energy balance and a second, finer mesh."
  - **Impact:** Conjugate heat transfer in a laminar flow (`thermal.conjugate2d`, `thermal.conjugate3d`): not established: "5.25e-3: registered, not met"
- **Item** ([Validation](../packages/simcase/conjugate_heat.md#validation)): Check: K5; Case: 2D example at 0.5, 0.25, 0.125 mm: the chip's largest temperature rise; Threshold: ratio ≥ 2; Measured: 4.6143, 4.6176, 4.6247 K (ratio 0.47): registered, not met since the inlet carries the flow rate it prescribes (see below)
  - **Cause:** "What is left in the chip's rise is small and not yet in its asymptotic range at 0.5 mm"
  - **Next action:** not documented
  - **Impact:** Conjugate heat transfer in a laminar flow (`thermal.conjugate2d`, `thermal.conjugate3d`): not established: "4.6143, 4.6176, 4.6247 K (ratio 0.47)"
- **Item** ([Validation](../packages/simcase/conjugate_heat.md#validation)): Check: K5; Case: 3D example at 1.6, 0.8, 0.4 mm, the same two values; Threshold: ratio ≥ 2; Measured: rise 16.161, 14.812, 16.830 K (ratio 0.67); mixing cup 2.766, 2.022, 1.585 K (ratio 1.70): registered, not met
  - **Cause:** "the 1.6 mm level has under two elements across the 2 mm duct, too coarse for the flow"
  - **Next action:** "Judge a 3D result by its energy balance and a second, finer mesh."
  - **Impact:** Conjugate heat transfer in a laminar flow (`thermal.conjugate2d`, `thermal.conjugate3d`): not established: "rise 16.161, 14.812, 16.830 K (ratio 0.67)"
- **Item** ([Validation](../packages/simcase/conjugate_heat.md#validation)): Check: K7; Case: injection (a): the fluid's ρc given to the solid; Threshold: caught by K1–K6; Measured: not caught: the temperature is identical bit for bit, since ρc multiplies u = 0 in a solid. Registered, not met
  - **Cause:** "The kind reads ρc only for fluid regions and u = 0 in a solid, so injection (a) changes nothing that a check could see"
  - **Next action:** "no check is added for it"
  - **Impact:** Conjugate heat transfer in a laminar flow (`thermal.conjugate2d`, `thermal.conjugate3d`): not established: "not caught: the temperature is identical bit for bit"

### [contact_without_area_currents.md](../packages/simcase/contact_without_area_currents.md)

- **Item** ([Validation](../packages/simcase/contact_without_area_currents.md#validation)): Gate: Time of the check as a share of the solve, the median of the sample; Limit: 5 %; Measured: 5.9 %, and 5.1 % after repeated work was taken out (post hoc; the same words in every document); **registered, not met**
  - **Cause:** "The time was missed because the lattices are small"
  - **Next action:** not documented
  - **Impact:** Contacts without an area in other currents: not established: "Time of the check as a share of the solve"

### [coupled_problems.md](../packages/simcase/coupled_problems.md)

- **Item** ([Not met](../packages/simcase/coupled_problems.md#not-met)): Criterion, fixed before the run: CB5: Nusselt number of the water-cooled conductor within 3 % of 3.608; Measured: 3.403, −5.7 %; Verdict: **registered, not met**; *Post hoc*: 3.416 from our own finite volumes for this conductor; the document is 0.4 % below
  - **Cause:** "The document is not the textbook's problem."
  - **Next action:** "No change of the software follows, and the verdict stays."
  - **Impact:** Coupled problems with published answers: current, heat, flow and stress: not established: "CB5: Nusselt number of the water-cooled conductor within 3 % of 3.608"
- **Item** ([Not met](../packages/simcase/coupled_problems.md#not-met)): Criterion, fixed before the run: Convergence: the change from mesh to mesh falls at every refinement; Measured: it does not for the axis of the rod, the Nusselt number and the inner stress of the heated tube, the inner and outer stress of the pressure tube, and both values of the conductor; Verdict: **registered, not met**; *Post hoc*: on the finest mesh each of these is at least as near to the published value as on the coarsest
  - **Cause:** "Each mesh is made anew, and its nodes lie elsewhere each time."
  - **Next action:** "Compare three meshes before you trust a digit, not two."
  - **Impact:** Coupled problems with published answers: current, heat, flow and stress: not established: "the change from mesh to mesh falls at every refinement"

### [crack_life.md](../packages/simcase/crack_life.md)

- **Item** ([Surface cracks: validation](../packages/simcase/crack_life.md#surface-cracks-validation)): Check: S3; Case: the same with Heun's method alone, as registered; Threshold: the same; Measured: **registered, not met**: c 1.0 and 2.3 %, life 0.85 and 2.0 %
  - **Cause:** not documented
  - **Next action:** "Integrating the path again on the solved K was added after S3 missed its threshold with Heun's method alone"
  - **Impact:** Fatigue life of a crack in a box (`results.crack_growth`): not established: "the same with Heun's method alone, as registered"

### [document_format.md](../packages/simcase/document_format.md)

- **Item** ([Properties that do not go together](../packages/simcase/document_format.md#properties-that-do-not-go-together)): Criterion: real materials told without need; Gate: ≤ 1 %; First list, 294 materials: 9, **3.1 %, not met**; After one amendment, new list of 461: 3, 0.65 %
  - **Cause:** "The amendment freed the strength of rubbers, very light solids and Kevlar"
  - **Next action:** "After one amendment, new list of 461"
  - **Impact:** Document format 0.3: the exact reader, the slot table and diagnostics: not established: "real materials told without need"

### [elastohydrodynamic_contact.md](../packages/simcase/elastohydrodynamic_contact.md)

- **Item** ([Measured disks](../packages/simcase/elastohydrodynamic_contact.md#measured-disks)): Gate: M1, smallest film with heat over the measured one, rolling, 1.0 GPa, 65 and 90 °C, three speeds; Bound: 0.6 to 1.4 at all 6; Result: **registered, not met**: 1.24, 1.52, 1.36; 1.17, 1.32, 1.25
  - **Cause:** "The contact was an ellipse about six times as long as wide"
  - **Next action:** not documented
  - **Impact:** Lubricated contact documents (`mechanics.elastohydrodynamic_contact`): not established: "M1, smallest film with heat over the measured one"
- **Item** ([Measured disks](../packages/simcase/elastohydrodynamic_contact.md#measured-disks)): Gate: M3, sliding part of the friction with heat, 8 points, 3.5 to 12 % sliding; Bound: not below the measured one at any; Result: **registered, not met**: 1.38 to 2.03 at 90 °C; the solver stopped at the four points at 65 °C
  - **Cause:** "the solver stopped at the four points at 65 °C"
  - **Next action:** "the solver was changed"
  - **Impact:** Lubricated contact documents (`mechanics.elastohydrodynamic_contact`): not established: "M3, sliding part of the friction with heat"

### [electric_joule.md](../packages/simcase/electric_joule.md)

- **Item** ([Meshes too coarse for the heat of the current](../packages/simcase/electric_joule.md#meshes-too-coarse-for-the-heat-of-the-current)): Gate: At most 5 % more time; Cases: 2D and 3D, up to 196,608 tetrahedra; Measured: 0.4 to 2.8 %, but up to 35 % in 3D with constant conductivities where the warning is near or given: **registered, not met**
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Electric and Joule heating documents: not established: "At most 5 % more time"
- **Item** ([No steady state (thermal runaway)](../packages/simcase/electric_joule.md#no-steady-state-thermal-runaway)): Gate: At most 1 % of the answers at 0.97 V\* or less warn, with convection along the sides; Cases: bars of one to three materials under a voltage, against the fin equation, 301 answers; Measured: 5 of 301 (1.7 %), all on one element and 30 to 69 % off: **registered, not met**
  - **Cause:** "all on one element and 30 to 69 % off"
  - **Next action:** not documented
  - **Impact:** Electric and Joule heating documents: not established: "At most 1 % of the answers at 0.97 V\* or less warn, with convection along the sides"
- **Item** ([No steady state (thermal runaway)](../packages/simcase/electric_joule.md#no-steady-state-thermal-runaway)): Gate: At most 10 % more time; Cases: documents near the end, and 3D bars of 1,248 to 11,520 tetrahedra; Measured: 1 to 10 % on the bars and 5 % in the median of the documents, but over 10 % on 35 % of them and up to 4.4 times the run: **registered, not met**
  - **Cause:** "Both need the quadratic elements: they are near the end."
  - **Next action:** not documented
  - **Impact:** Electric and Joule heating documents: not established: "At most 10 % more time"

### [electrochemistry2d.md](../packages/simcase/electrochemistry2d.md)

- **Item** ([Validation](../packages/simcase/electrochemistry2d.md#validation)): Check: T3; Case: Cottrell (a concentration step), dt ∝ h²; Threshold: ≤ 1e-3 at T on the finer level, order ≥ 1.8 at T and T/4; Measured: **at the levels first chosen (h = 0.02, 0.01 mm), 1.19e-3: registered, not met**; orders 2.13 and 2.09. Post hoc, h = 0.005 mm: 3.0e-4, orders 1.99 and 2.00
  - **Cause:** not documented
  - **Next action:** "Post hoc, h = 0.005 mm: 3.0e-4, orders 1.99 and 2.00"
  - **Impact:** 2D electrochemistry (`electrochemistry.secondary2d`, `electrochemistry.tertiary2d`): not established: "at the levels first chosen (h = 0.02, 0.01 mm), 1.19e-3"
- **Item** ([Validation](../packages/simcase/electrochemistry2d.md#validation)): - **G6, the overpotential written as φ − V_e + U: registered, not met.** The summary gives the largest |η|, so the sign changes no output and K1's check cannot see it. Post hoc, a test of the per-node η of `overpotentials` was added; it catches G6.
  - **Cause:** "The summary gives the largest |η|, so the sign changes no output and K1's check cannot see it."
  - **Next action:** "Post hoc, a test of the per-node η of `overpotentials` was added; it catches G6."
  - **Impact:** 2D electrochemistry (`electrochemistry.secondary2d`, `electrochemistry.tertiary2d`): not established: "the overpotential written as φ − V_e + U"
- **Item** ([A time step against two half steps](../packages/simcase/electrochemistry2d.md#a-time-step-against-two-half-steps)): - **G-a, every held-out run above 5 % warns: registered, not met (1 of 7).** A Nernst–Planck binary cell is silent, with an error of 11 % against the registered reference. That reference cuts the cell to 20 sqrt(D T) = 0.4 mm, which also cuts the electrolyte's ohmic resistance. Post hoc, against the uncut cell, its mesh error is 0.01 to 0.12 %: the run is right, and its silence is right.
  - **Cause:** "That reference cuts the cell to 20 sqrt(D T) = 0.4 mm, which also cuts the electrolyte's ohmic resistance."
  - **Next action:** not documented
  - **Impact:** 2D electrochemistry (`electrochemistry.secondary2d`, `electrochemistry.tertiary2d`): not established: "every held-out run above 5 % warns"

### [em_axisymmetric.md](../packages/simcase/em_axisymmetric.md)

- **Item** ([TM0 ports (`em.tm0_axisymmetric`)](../packages/simcase/em_axisymmetric.md#tm0-ports-emtm0_axisymmetric)): Judged on 150 random coaxial steps against mode matching (ports 0.05 to 3 gaps away, 0.05 to 0.95 of the cutoff): 61 warned steps solved again with the lengths to try; Threshold: no warning, off by ≤ 0.05; Measured: **not met**: 4 still warn, 1 is 0.065 off
  - **Cause:** "The one still off is a matter of its mesh, 0.074 off with the ports 4 gaps farther away. The lengths assume that the discontinuity sends out the same modes when the port moves"
  - **Next action:** "solve again, and a warning that stays names what is left"
  - **Impact:** Axisymmetric electromagnetic documents (`em.eddy_current_axisymmetric`, `em.tm0_axisymmetric`): not established: "4 still warn, 1 is 0.065 off"
- **Item** ([TM0 ports (`em.tm0_axisymmetric`)](../packages/simcase/em_axisymmetric.md#tm0-ports-emtm0_axisymmetric)): On 200 documents before these, 1 of 23 errors above 0.05 was silent, at 0.052, and 3 of 53 still warned at the size to try (**registered, not met**). The size then took the error to fall as h²; at the right-angled edge of a step it falls as h^(4/3), and the size now follows that.
  - **Cause:** "The size then took the error to fall as h²"
  - **Next action:** "at the right-angled edge of a step it falls as h^(4/3), and the size now follows that"
  - **Impact:** Axisymmetric electromagnetic documents (`em.eddy_current_axisymmetric`, `em.tm0_axisymmetric`): not established: "3 of 53 still warned at the size to try"
- **Item** ([TM0 ports (`em.tm0_axisymmetric`)](../packages/simcase/em_axisymmetric.md#tm0-ports-emtm0_axisymmetric)): **Registered, not met** on 120 documents before these, with the region's length taken as the plain mean of its edges: 1 of 47 errors above 0.05 was silent, at 0.053, and 2 of 58 warned documents ended without the warning at 0.053. The rule for the warning itself has not changed since.
  - **Cause:** "with the region's length taken as the plain mean of its edges"
  - **Next action:** not documented
  - **Impact:** Axisymmetric electromagnetic documents (`em.eddy_current_axisymmetric`, `em.tm0_axisymmetric`): not established: "2 of 58 warned documents ended without the warning at 0.053"
- **Item** ([Measured](../packages/simcase/em_axisymmetric.md#measured)): Check: D2 unchanged; Measured: `slot_table.json` keeps every earlier line in order, its header's kinds map gains the two kinds (the registered wording, "only added lines", is not met for the header line); the 35 earlier examples, run with `python -m simcase run` on the base and on this change: the same output files (the two new examples add theirs); every file identical after removing wall times and the output path; byte for byte, every file is identical except those that also differ between two runs of the base, and two `log.txt` files (`hadley_rib`, `vector_slab`) whose only difference is a wall time that two base runs happened to print alike (registered, not met in letter for those two files)
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Axisymmetric electromagnetic documents (`em.eddy_current_axisymmetric`, `em.tm0_axisymmetric`): not established: "D2 unchanged"

### [em_driven3d.md](../packages/simcase/em_driven3d.md)

- **Item** ([A matched layer: the guide goes on, or opens into space](../packages/simcase/em_driven3d.md#a-matched-layer-the-guide-goes-on-or-opens-into-space)): - In a layer 3 mm thick with one element through it, which no document gets, that failed. **Registered, not met:** the error was 0.105, and 2 `layer_return` + 0.01 was 0.078. The run warned.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Driven 3D guide documents (`em.driven3d`): not established: "In a layer 3 mm thick with one element through it, which no document gets, that failed."
- **Item** ([A matched layer: the guide goes on, or opens into space](../packages/simcase/em_driven3d.md#a-matched-layer-the-guide-goes-on-or-opens-into-space)): - **Open space is expensive here.** The last pair has 80,648 free unknowns, close to the [limit](../packages/simcase/em_driven3d.md#limits). A run was to take 120 s or less on one thread. **Registered, not met:** 137 s and 3.6 GiB, most of it for the two solves that measure what came back.
  - **Cause:** "most of it for the two solves that measure what came back"
  - **Next action:** not documented
  - **Impact:** Driven 3D guide documents (`em.driven3d`): not established: "A run was to take 120 s or less on one thread."
- **Item** ([Is the mesh fine enough?](../packages/simcase/em_driven3d.md#is-the-mesh-fine-enough)): Judged on new random guides (120 solved: hollow, one slab, two slabs, an absorbing end; ε_r 1 to 10): off by more than 0.05 without the warning; Threshold: none; Measured: **not met**: 3 of 36, off by 0.051 to 0.056
  - **Cause:** "on hollow guides the error scatters by a factor of 50 about it"
  - **Next action:** "halve `element_size` once more, or go to `element_order` 2, and compare"
  - **Impact:** Driven 3D guide documents (`em.driven3d`): not established: "off by more than 0.05 without the warning"
- **Item** ([Is the mesh fine enough?](../packages/simcase/em_driven3d.md#is-the-mesh-fine-enough)): Judged on new random guides (120 solved: hollow, one slab, two slabs, an absorbing end; ε_r 1 to 10): off by 0.01 or less with it; Threshold: ≤ 5 %; Measured: **not met**: 5 of 50
  - **Cause:** "on hollow guides the error scatters by a factor of 50 about it"
  - **Next action:** "halve `element_size` once more, or go to `element_order` 2, and compare"
  - **Impact:** Driven 3D guide documents (`em.driven3d`): not established: "off by 0.01 or less with it"
- **Item** ([Is the mesh fine enough?](../packages/simcase/em_driven3d.md#is-the-mesh-fine-enough)): Judged on new random guides (120 solved: hollow, one slab, two slabs, an absorbing end; ε_r 1 to 10): 53 of the 58 warned guides solved again at the size to try (the other 5 were refused, `E-MESH-COUNT`); Threshold: no warning, off by ≤ 0.05; Measured: **not met**: 3 still warn, the largest error is 0.105
  - **Cause:** "on hollow guides the error scatters by a factor of 50 about it"
  - **Next action:** "halve `element_size` once more, or go to `element_order` 2, and compare"
  - **Impact:** Driven 3D guide documents (`em.driven3d`): not established: "53 of the 58 warned guides solved again at the size to try"
- **Item** ([Is a port far enough from the dielectric?](../packages/simcase/em_driven3d.md#is-a-port-far-enough-from-the-dielectric)): Judged on 200 new random guides with a slab over a part of the width, against mode matching (136 solved; the 60 whose own mesh error is ≤ 0.02 count): largest error of S; Threshold: ≤ 0.03; Measured: **not met**: 1 of 60, 0.104 (0.302 before; 8 of 60 were above 0.03)
  - **Cause:** "The one guide above 0.03 has a narrow resonance, where 0.1 % of the frequency changes the exact S by 0.043"
  - **Next action:** "its error falls with the mesh, 0.111, 0.104 and 0.050"
  - **Impact:** Driven 3D guide documents (`em.driven3d`): not established: "1 of 60, 0.104"
- **Item** ([Is a port far enough from the dielectric?](../packages/simcase/em_driven3d.md#is-a-port-far-enough-from-the-dielectric)): Judged on 200 new random guides with a slab over a part of the width, against mode matching (136 solved; the 60 whose own mesh error is ≤ 0.02 count): change of S with the modes up to 8 π/a; Threshold: ≤ 0.005; Measured: **not met**: 1 of 175, 0.0079 on a mesh that is itself 1.0 off
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Driven 3D guide documents (`em.driven3d`): not established: "0.0079 on a mesh that is itself 1.0 off"
- **Item** ([Is a port far enough from the dielectric?](../packages/simcase/em_driven3d.md#is-a-port-far-enough-from-the-dielectric)): Judged on 200 new random guides with a slab over a part of the width, against mode matching (136 solved; the 60 whose own mesh error is ≤ 0.02 count): time and memory on four hollow guides; Threshold: ≤ 10 %, ≤ 5 %; Measured: **not met**: on seven guides 24 % less to 20 % more time, 3 % more to 20 % less memory ([table](../packages/simcase/em_driven3d.md#what-the-ports-cost))
  - **Cause:** "Each port solves once for each of its modes"
  - **Next action:** not documented
  - **Impact:** Driven 3D guide documents (`em.driven3d`): not established: "on seven guides 24 % less to 20 % more time"
- **Item** ([Is a port far enough from the dielectric?](../packages/simcase/em_driven3d.md#is-a-port-far-enough-from-the-dielectric)): for some driven port, with c the mode's amplitude on the port, gamma its own constant and beta that of TE10. The length that it advises is reckoned from the decay of the slowest mode left out. The limit was 0.03 first. On the 248 guides of this section and the next, it was to miss no S off by more than 0.05 (**registered, not met**: 1 of 7, at order 1 near the second cutoff), and a review found three more with metal 0.2 mm from a port. The limit of 0.02 was then judged on 208 new guides at order 2 with a block of metal or dielectric 0.01 to 0.03 widths from a port: it missed 0 of 16 off by more than 0.05 and was false in 1 of 105 off by less than 0.01 (bounds 0 and 5 %).
  - **Cause:** not documented
  - **Next action:** "The limit of 0.02 was then judged on 208 new guides at order 2"
  - **Impact:** Driven 3D guide documents (`em.driven3d`): not established: "it was to miss no S off by more than 0.05"

### [em_eddy_current2d.md](../packages/simcase/em_eddy_current2d.md)

- **Item** ([Validation](../packages/simcase/em_eddy_current2d.md#validation)): A5, a wire of 1 µm and of 1 m radius against 1 mm at the same δ/a to 1e-9: registered, not met. R′a² differs by up to 9e-4, because the mesher's rounding gives another mesh at these scales. Added after that result: both stay within P1's 5e-3 of the Bessel form (4.6e-3, 3.7e-3), and scales of 1/512 and 1024, where the mesh is the same, agree to 1e-9.
  - **Cause:** "the mesher's rounding gives another mesh at these scales"
  - **Next action:** not documented
  - **Impact:** 2D eddy currents at a frequency (`em.eddy_current2d`): not established: "a wire of 1 µm and of 1 m radius against 1 mm at the same δ/a to 1e-9"

### [em_electroquasistatic2d.md](../packages/simcase/em_electroquasistatic2d.md)

- **Item** ([Validation (2026-12-24)](../packages/simcase/em_electroquasistatic2d.md#validation-2026-12-24)): - K7, one potential at index 0: 0.56 V apart at 1 V of drive against the bound 1e-12: **registered, not met**. No conduction has happened yet at index 0, so this is what the model says, and the registration was wrong to include it. The test checks from the first step on (post hoc).
  - **Cause:** "No conduction has happened yet at index 0, so this is what the model says, and the registration was wrong to include it."
  - **Next action:** "The test checks from the first step on (post hoc)."
  - **Impact:** 2D electroquasistatics documents (`em.transient_electroquasistatic2d`, `em.electroquasistatic2d`): not established: "one potential at index 0"
- **Item** ([Validation (2026-12-24)](../packages/simcase/em_electroquasistatic2d.md#validation-2026-12-24)): - Warnings within 1 %, at most 5 % of them: **registered, not met** in the 579 documents, 6.6 %. In 9 of the 15 the warning names something smaller than 1 % of the largest that is 2.5 to 48 % off; the count leaves such small things out.
  - **Cause:** "In 9 of the 15 the warning names something smaller than 1 % of the largest that is 2.5 to 48 % off; the count leaves such small things out."
  - **Next action:** not documented
  - **Impact:** 2D electroquasistatics documents (`em.transient_electroquasistatic2d`, `em.electroquasistatic2d`): not established: "Warnings within 1 %, at most 5 % of them"
- **Item** ([Validation (2026-12-24)](../packages/simcase/em_electroquasistatic2d.md#validation-2026-12-24)): - The named mesh and steps leave at most 5 %: **registered, not met**: 3 of 344 element sizes left 5.2 to 6.2 %, and 2 of 335 divisions of the steps 5.3 and 5.6 %. Look at the warning again after the change.
  - **Cause:** not documented
  - **Next action:** "Look at the warning again after the change."
  - **Impact:** 2D electroquasistatics documents (`em.transient_electroquasistatic2d`, `em.electroquasistatic2d`): not established: "The named mesh and steps leave at most 5 %"
- **Item** ([Validation (2026-12-24)](../packages/simcase/em_electroquasistatic2d.md#validation-2026-12-24)): - The estimate takes at most as long as the solve: met in 2D; **registered, not met** in 3D, 1.1 times.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 2D electroquasistatics documents (`em.transient_electroquasistatic2d`, `em.electroquasistatic2d`): not established: "The estimate takes at most as long as the solve"
- **Item** ([Validation (2026-12-24)](../packages/simcase/em_electroquasistatic2d.md#validation-2026-12-24)): - Warnings within 1 %, at most 5 % of them, with sizes of their own: **registered, not met**, 7.4 %. In 4 of the 6 the warning names a loss below 1 % of the largest that is 3 to 4 % off; in the other two the estimate is too large, once 9 % for 0.1 %.
  - **Cause:** "In 4 of the 6 the warning names a loss below 1 % of the largest that is 3 to 4 % off; in the other two the estimate is too large, once 9 % for 0.1 %."
  - **Next action:** not documented
  - **Impact:** 2D electroquasistatics documents (`em.transient_electroquasistatic2d`, `em.electroquasistatic2d`): not established: "Warnings within 1 %, at most 5 % of them, with sizes of their own"

### [em_electroquasistatic3d.md](../packages/simcase/em_electroquasistatic3d.md)

- **Item** ([Validation (2026-12-24)](../packages/simcase/em_electroquasistatic3d.md#validation-2026-12-24)): - K7, one potential at index 0: 0.70 V apart at 1.5 V between the electrodes against the bound 1e-12: **registered, not met**. As in 2D, no conduction has happened yet at index 0. The test checks from the first step on (post hoc).
  - **Cause:** "As in 2D, no conduction has happened yet at index 0."
  - **Next action:** "The test checks from the first step on (post hoc)."
  - **Impact:** 3D electroquasistatics documents (`em.transient_electroquasistatic3d`, `em.electroquasistatic3d`): not established: "one potential at index 0"

### [em_electrostatic_actuation2d.md](../packages/simcase/em_electrostatic_actuation2d.md)

- **Item** ([Validation](../packages/simcase/em_electrostatic_actuation2d.md#validation)): Check: M10, new fast tests; Registered: ≤ 6 s; Measured: 10.5 s; Verdict: **registered, not met**
  - **Cause:** "the curve is followed once for most checks and that alone takes 4 s"
  - **Next action:** "no change is planned"
  - **Impact:** Electrostatic actuation documents (`em.electrostatic_actuation2d`): not established: "new fast tests"
- **Item** ([Validation](../packages/simcase/em_electrostatic_actuation2d.md#validation)): Corner check: limits more than 5 % too high that are not told; Registered: at most 5 %; First round, 25 compared: 2 of 20: **registered, not met**; Second round, 27 compared: 0 of 18, up to 27 % too high: met
  - **Cause:** "In the first round two were passed over because the second curve stopped"
  - **Next action:** "the wider splits and `W-CHECK-FAILED` were added and other beams judged"
  - **Impact:** Electrostatic actuation documents (`em.electrostatic_actuation2d`): not established: "limits more than 5 % too high that are not told"
- **Item** ([Validation](../packages/simcase/em_electrostatic_actuation2d.md#validation)): Corner check: limits within 1 % that are told; Registered: at most 5 %; First round, 25 compared: **registered, not decidable**: none was within 1 %; Second round, 27 compared: **registered, not decidable**: none was within 1 %
  - **Cause:** "none was within 1 %"
  - **Next action:** not documented
  - **Impact:** Electrostatic actuation documents (`em.electrostatic_actuation2d`): not established: "limits within 1 % that are told"
- **Item** ([Validation](../packages/simcase/em_electrostatic_actuation2d.md#validation)): Corner check: time added over that of the first run, median; Registered: at most 2 times; First round, 25 compared: 2.12 times: **registered, not met**; Second round, 27 compared: 2.07 times: **registered, not met**
  - **Cause:** "It takes 44 s more in the median beam of the second round."
  - **Next action:** not documented
  - **Impact:** Electrostatic actuation documents (`em.electrostatic_actuation2d`): not established: "time added over that of the first run, median"

### [em_electrostatics3d.md](../packages/simcase/em_electrostatics3d.md)

- **Item** ([Shared nodes: the order of `prescribed_electric_potential` decides](../packages/simcase/em_electrostatics3d.md#shared-nodes-the-order-of-prescribed_electric_potential-decides)): The gate registered for the division, equal values of two mirrored terminals within 0.1 %, is met in 2D (7e-5 at most). In 3D it is **registered, not met**: two mirrored electrodes differ by 0.46 % at 0.25 mm and 0.28 % at 0.125 mm (27 % and 9 % before), on a tetrahedral mesh that is not itself mirrored.
  - **Cause:** "on a tetrahedral mesh that is not itself mirrored"
  - **Next action:** not documented
  - **Impact:** 3D electrostatics documents (`em.electrostatics3d`): not established: "two mirrored electrodes differ by 0.46 % at 0.25 mm and 0.28 % at 0.125 mm (27 % and 9 % before)"
- **Item** ([Validation (2026-12-16)](../packages/simcase/em_electrostatics3d.md#validation-2026-12-16)): Check: ESM-3: where the error is over 1 %, the estimate is 0.5 to 2 times it in at least 85 % of the quantities; Conductors with a volume, and slabs: 343 of 407 (84.3 %), median 1.03 times: **registered, not met**; Flat electrodes: 74 of 183, median 0.47 times: **registered, not met**
  - **Cause:** "ESM-3 fails on flat electrodes because the field's singularity at their edge is not smooth from element to element, which the estimate assumes."
  - **Next action:** not documented
  - **Impact:** 3D electrostatics documents (`em.electrostatics3d`): not established: "where the error is over 1 %, the estimate is 0.5 to 2 times it in at least 85 % of the quantities"
- **Item** ([Validation (2026-12-16)](../packages/simcase/em_electrostatics3d.md#validation-2026-12-16)): Check: ESM-5: after an iteration the check takes at most 0.5 times the solve; Result: 0.09 to 0.24 with a matrix; without one 0.36 to 0.46 for two and three electrodes, but 0.47, 0.51 and 0.53 for seven: **registered, not met**
  - **Cause:** "ESM-5 fails because the passes over the elements take time beside the iterations, which alone are counted."
  - **Next action:** not documented
  - **Impact:** 3D electrostatics documents (`em.electrostatics3d`): not established: "after an iteration the check takes at most 0.5 times the solve"

### [em_induction_heating_axisymmetric.md](../packages/simcase/em_induction_heating_axisymmetric.md)

- **Item** ([Validation](../packages/simcase/em_induction_heating_axisymmetric.md#validation)): A5, the rod at 1 µm and 1 m radius against 1 mm at the same δ/a to 1e-9: registered, not met. Power and temperature rise differ by up to 1.1e-3, because the mesher's rounding gives another mesh at these scales. Added after that result: both scales stay within P3's 1.2e-2 of the closed forms (at most 7.8e-3), and scales of 1/64 and 1024, where the mesh is the same, agree to 1e-9.
  - **Cause:** "the mesher's rounding gives another mesh at these scales"
  - **Next action:** not documented
  - **Impact:** Induction heating of a body of revolution (`em.induction_heating_axisymmetric`): not established: "the rod at 1 µm and 1 m radius against 1 mm at the same δ/a to 1e-9"

### [em_magnetic3d.md](../packages/simcase/em_magnetic3d.md)

- **Item** ([Large models](../packages/simcase/em_magnetic3d.md#large-models)): The estimate, against 0.7 to 1.5 times the measured peak on documents it was not fitted to: registered, not met. A first formula gave 2.17 times the peak on a flat slab. One with the flatness of the body gave 0.64 to 1.25 times on eight documents, two of them below 0.7: the fill of the factor jumps between close sizes of one shape, which the number of edges does not show. So a solve can run out of memory after a note, or rarely without one. The note's limit of 0.6 was chosen after these results and has not been checked on new documents.
  - **Cause:** "the fill of the factor jumps between close sizes of one shape, which the number of edges does not show"
  - **Next action:** not documented
  - **Impact:** 3D magnetostatics and eddy currents (`em.magnetostatics3d`, `em.eddy_current3d`): not established: "against 0.7 to 1.5 times the measured peak on documents it was not fitted to"
- **Item** ([Is a conductor's mesh fine enough for its skin depth?](../packages/simcase/em_magnetic3d.md#is-a-conductors-mesh-fine-enough-for-its-skin-depth)): Judged on 160 new random rods, a wire between walls or a rod in a coil, 0.3 to 12 skin depths in radius: anything within 0.02 with it; Threshold: ≤ 5 %; Measured: **not met**: 3 of 24, two of them right by chance with 0.2 to 0.3 elements per skin depth
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D magnetostatics and eddy currents (`em.magnetostatics3d`, `em.eddy_current3d`): not established: "3 of 24, two of them right by chance with 0.2 to 0.3 elements per skin depth"
- **Item** ([Is a conductor's mesh fine enough for its skin depth?](../packages/simcase/em_magnetic3d.md#is-a-conductors-mesh-fine-enough-for-its-skin-depth)): Judged on 160 new random rods, a wire between walls or a rod in a coil, 0.3 to 12 skin depths in radius: 90 of the 92 warned rods solved again at the size to try (2 took over 170 s); Threshold: no warning, loss off by ≤ 0.05; Measured: **not met**: 1 still warns; the largest error is 0.047
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D magnetostatics and eddy currents (`em.magnetostatics3d`, `em.eddy_current3d`): not established: "1 still warns; the largest error is 0.047"
- **Item** ([Is a conductor's mesh fine enough for its skin depth?](../packages/simcase/em_magnetic3d.md#is-a-conductors-mesh-fine-enough-for-its-skin-depth)): Judged on 139 new documents with both warnings: plates and tubes against closed forms, square bars, spheres in a coil and blocks under a coil against fine solves: 87 warned documents solved again at the smaller size told, at most twice: off by more than 0.05 without a warning; Threshold: none; Measured: **not met**: 1 of 69, a block 0.067 and 0.159 off against the finest solve and its extrapolation
  - **Cause:** not documented
  - **Next action:** "compare two meshes there"
  - **Impact:** 3D magnetostatics and eddy currents (`em.magnetostatics3d`, `em.eddy_current3d`): not established: "87 warned documents solved again at the smaller size told, at most twice"
- **Item** ([Is a conductor's mesh fine enough for its skin depth?](../packages/simcase/em_magnetic3d.md#is-a-conductors-mesh-fine-enough-for-its-skin-depth)): Judged on 139 new documents with both warnings: plates and tubes against closed forms, square bars, spheres in a coil and blocks under a coil against fine solves: warned documents that do not end within two; Threshold: ≤ 15 %; Measured: **not met**: 18 of 87, 13 of them spheres, most of them iron
  - **Cause:** not documented
  - **Next action:** "compare two meshes there"
  - **Impact:** 3D magnetostatics and eddy currents (`em.magnetostatics3d`, `em.eddy_current3d`): not established: "warned documents that do not end within two"

### [em_magnetostatics2d.md](../packages/simcase/em_magnetostatics2d.md)

- **Item** ([Iron past saturation](../packages/simcase/em_magnetostatics2d.md#iron-past-saturation)): Gate: At most 1 % of the solve; Measured: 0.1 to 1.0 %, but 2.3 to 2.6 % (2 to 5 ms) for the two machine examples: not met
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 2D magnetostatics documents (`em.magnetostatics2d`): not established: "At most 1 % of the solve"
- **Item** ([Validation (2026-12-16)](../packages/simcase/em_magnetostatics2d.md#validation-2026-12-16)): Check: time of the check over that of the solve, median; Registered: at most 1; Measured: 1.30, at most 2.26; Verdict: **registered, not met**
  - **Cause:** "The check takes long because every conductor is assembled and factored anew."
  - **Next action:** not documented
  - **Impact:** 2D magnetostatics documents (`em.magnetostatics2d`): not established: "time of the check over that of the solve"

### [em_moving_conductor3d.md](../packages/simcase/em_moving_conductor3d.md)

- **Item** ([Validation](../packages/simcase/em_moving_conductor3d.md#validation)): Check: K4; Case: the sphere's loss against twice the closed-form loss of a sphere in a linear AC field at ω = Ω (a rotating field is two linear ones in quadrature); Gate: ≤ 2e-2 on L2, decreasing; Measured: −0.61, −1.18, −0.12 %; Verdict: value met; **registered, not met: not decreasing**
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 3D steady moving conductors (`em.moving_conductor3d`): not established: "the sphere's loss against twice the closed-form loss"
- **Item** ([Validation](../packages/simcase/em_moving_conductor3d.md#validation)): Check: K5; Case: the plate's drag against the moving-slab solution (an infinite slab; the winding as 16 × 16 loops); Gate: ≤ 5e-2 on L2, decreasing; Measured: +4.56, −2.29 %; L2 not run; Verdict: **registered, not met** (L2 needs more memory than the 15 GiB the run had)
  - **Cause:** "L2 needs more memory than the 15 GiB the run had"
  - **Next action:** not documented
  - **Impact:** 3D steady moving conductors (`em.moving_conductor3d`): not established: "the plate's drag against the moving-slab solution"
- **Item** ([Validation](../packages/simcase/em_moving_conductor3d.md#validation)): Check: K5t; Case: the plate's drag with the plate length and the box both 1.5 times larger, on L1; Gate: ≤ 1e-2; Measured: not run on L1 (out of memory); after the results, on L0: +0.65 %; Verdict: **registered, not met** (not run)
  - **Cause:** "not run on L1 (out of memory)"
  - **Next action:** not documented
  - **Impact:** 3D steady moving conductors (`em.moving_conductor3d`): not established: "the plate's drag with the plate length and the box both 1.5 times larger"
- **Item** ([Validation](../packages/simcase/em_moving_conductor3d.md#validation)): Check: K6; Case: the warnings and the `motion` block: (a) Pe ≈ 1.3 with `accept_peclet`, (b) flux walls on the exit faces, (c) the sphere with μr 50 and walls at 2a, (d) a skin layer under two cells, and the examples; Gate: the registered codes exactly; every `motion` number equal to the engine's; (a) without `accept_peclet` refused; Measured: (b), (d) and the refusal as registered; numbers equal; (a) also carries W-MOVING-SKIN-CELLS (1.67 cells); (c) is refused (Pe 7.8); the examples carried none when judged, and since W-MOVING-RESOLUTION (added later) the sphere example carries it once, acknowledged (3.8 skin cells at 40 mm); Verdict: **registered, not met** for (a) and (c); the examples part **registered, not met by the letter**: one acknowledged warning
  - **Cause:** "μr enters the Péclet number"
  - **Next action:** not documented
  - **Impact:** 3D steady moving conductors (`em.moving_conductor3d`): not established: "the warnings and the `motion` block"
- **Item** ([Validation](../packages/simcase/em_moving_conductor3d.md#validation)): Check: K8; Case: refusals: 16 by value or name; the engine's: a slab rotating, a plate on a conductor at rest (a shared face); Gate: code and path; Measured: all those run; Verdict: met for those run; **registered, not met**: a half cylinder cut by the boundary and a contact along an edge alone were not built (the document routes do not make them; the engine's own tests refuse both)
  - **Cause:** "the document routes do not make them"
  - **Next action:** not documented
  - **Impact:** 3D steady moving conductors (`em.moving_conductor3d`): not established: "a half cylinder cut by the boundary and a contact along an edge alone"
- **Item** ([Validation](../packages/simcase/em_moving_conductor3d.md#validation)): Injection: J1 the axis point not converted from mm; Registered gate: K4 off by ≥ 10 %; Result: **registered, not met: not detected**; the example's axis point is the origin
  - **Cause:** "the example's axis point is the origin"
  - **Next action:** not documented
  - **Impact:** 3D steady moving conductors (`em.moving_conductor3d`): not established: "J1 the axis point not converted from mm"
- **Item** ([A magnet falling through a copper pipe](../packages/simcase/em_moving_conductor3d.md#a-magnet-falling-through-a-copper-pipe)): Check: M1: the field in the pipe wall, by face flux, against the uniformly magnetized cylinder's closed form (n = 1, at rest); Gate: ≤ 3e-2; Measured: 3.97 % (r faces), 7.79 % (z faces); Verdict: **registered, not met**
  - **Cause:** "The same estimate puts M1's z-face miss mostly on the box too"
  - **Next action:** not documented
  - **Impact:** 3D steady moving conductors (`em.moving_conductor3d`): not established: "the field in the pipe wall, by face flux"
- **Item** ([A magnet falling through a copper pipe](../packages/simcase/em_moving_conductor3d.md#a-magnet-falling-through-a-copper-pipe)): Check: M2: the drag on three meshes, decreasing, the last two within 2e-2; Gate: as stated; Measured: 0.0743102 N (2.26 mm in the pipe), 0.0749263 N (1.6 mm), +0.83 %; 1.13 mm did not fit in memory; Verdict: **registered, not decidable**
  - **Cause:** "1.13 mm did not fit in memory"
  - **Next action:** not documented
  - **Impact:** 3D steady moving conductors (`em.moving_conductor3d`): not established: "the drag on three meshes, decreasing"
- **Item** ([A magnet falling through a copper pipe](../packages/simcase/em_moving_conductor3d.md#a-magnet-falling-through-a-copper-pipe)): Check: M3: v_pred against the measured speed, n = 1, 2, 3; Gate: each ≤ 15 %; Measured: −21.4, −14.4, −5.7 %; Verdict: **registered, not met** (n = 1)
  - **Cause:** "Most of the speed's miss is the uniformly magnetized model itself"
  - **Next action:** not documented
  - **Impact:** 3D steady moving conductors (`em.moving_conductor3d`): not established: "v_pred against the measured speed"
- **Item** ([A magnet falling through a copper pipe](../packages/simcase/em_moving_conductor3d.md#a-magnet-falling-through-a-copper-pipe)): Check: M8: F/v against the closed form σ∫B_r² dV over the wall (the free magnet); Gate: each ≤ 5 %; Measured: +3.4, +5.3, +7.0 %; Verdict: **registered, not met** (n = 2, 3)
  - **Cause:** "Most of the drag's excess comes from the box's side faces, 6 mm outside the pipe."
  - **Next action:** not documented
  - **Impact:** 3D steady moving conductors (`em.moving_conductor3d`): not established: "F/v against the closed form"

### [em_rotating_machine2d.md](../packages/simcase/em_rotating_machine2d.md)

- **Item** ([A mesh too coarse for the torque](../packages/simcase/em_rotating_machine2d.md#a-mesh-too-coarse-for-the-torque)): Gate, judged on new machines: At most 5 % of the wrong torques are not told; 178 at fixed angles: 0 of 79: met; 39 turning in time, half with eddy currents in the magnets: 0 of 18: not decidable, fewer than the 20 asked for
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 2D rotating machines (`em.rotating_machine2d`, `em.rotating_machine_static2d`): not established: "At most 5 % of the wrong torques are not told"
- **Item** ([A mesh too coarse for the torque](../packages/simcase/em_rotating_machine2d.md#a-mesh-too-coarse-for-the-torque)): Gate, judged on new machines: At most 5 % of the right ones are told; 178 at fixed angles: 0 of 61: met; 39 turning in time, half with eddy currents in the magnets: 0 of 12: not decidable
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 2D rotating machines (`em.rotating_machine2d`, `em.rotating_machine_static2d`): not established: "At most 5 % of the right ones are told"
- **Item** ([A mesh too coarse for the torque](../packages/simcase/em_rotating_machine2d.md#a-mesh-too-coarse-for-the-torque)): Gate, judged on new machines: Solved again as told, at most twice, at least 90 % end without the warning and within 5 %; 178 at fixed angles: 74 of 94, 79 %: **registered, not met**; 39 turning in time, half with eddy currents in the magnets: 20 of 23, 87 %: **registered, not met**
  - **Cause:** "the error falls only about as the 1.5th power of the element size"
  - **Next action:** not documented
  - **Impact:** 2D rotating machines (`em.rotating_machine2d`, `em.rotating_machine_static2d`): not established: "Solved again as told, at most twice, at least 90 % end without the warning and within 5 %"
- **Item** ([A mesh too coarse for the torque](../packages/simcase/em_rotating_machine2d.md#a-mesh-too-coarse-for-the-torque)): Gate, judged on new machines: At most 25 % more time in the median; 178 at fixed angles: 130 %, 0.4 s in the median and 2.2 s at most: **registered, not met**; 39 turning in time, half with eddy currents in the magnets: 84 %, 0.3 s in the median and 1.3 s at most: **registered, not met**
  - **Cause:** "The run solves a system four times as large at two angles"
  - **Next action:** not documented
  - **Impact:** 2D rotating machines (`em.rotating_machine2d`, `em.rotating_machine_static2d`): not established: "At most 25 % more time in the median"

### [em_transient_eddy2d.md](../packages/simcase/em_transient_eddy2d.md)

- **Item** ([Core loss](../packages/simcase/em_transient_eddy2d.md#core-loss)): E4, the ratio in `W-WAVEFORM-SAMPLING` against the ratio of the solved losses (200 steps per period as the reference) to 2e-2: registered, not met. With copper bars the square gave 0.525 against 0.556 at 20 steps and 0.693 against 0.720 at 40; the triangle stayed within 9e-3. Eddy currents in the bars round the edges of B. With bars of 1e5 S/m all four agree within 1e-3.
  - **Cause:** "Eddy currents in the bars round the edges of B."
  - **Next action:** not documented
  - **Impact:** 2D transient eddy currents (`em.transient_eddy2d`): not established: "the ratio in `W-WAVEFORM-SAMPLING` against the ratio of the solved losses"
- **Item** ([Validation](../packages/simcase/em_transient_eddy2d.md#validation)): - A sine with `backward_euler`, no wrong document silent and at most 10 % of the warned ones right: registered, not met. Two of 61 were silent, 5.0 and 5.5 % off at 48 and 40 steps, and 14 of 86 (16 %) were right. All 14 had a skin depth of 1.9 rod radii or more, where the phase error hardly changes the loss. The limit was 40 steps then, and only the loss was judged.
  - **Cause:** "All 14 had a skin depth of 1.9 rod radii or more, where the phase error hardly changes the loss."
  - **Next action:** not documented
  - **Impact:** 2D transient eddy currents (`em.transient_eddy2d`): not established: "no wrong document silent and at most 10 % of the warned ones right"
- **Item** ([Validation](../packages/simcase/em_transient_eddy2d.md#validation)): - First rule, a warning when the start is at least the largest later change per step, on 80 random documents: registered, not met. It was silent on 7 of the 79 wrong ones.
  - **Cause:** not documented
  - **Next action:** "Changed rule, a tenth of that change, on 80 new documents"
  - **Impact:** 2D transient eddy currents (`em.transient_eddy2d`): not established: "a warning when the start is at least the largest later change per step"
- **Item** ([Validation](../packages/simcase/em_transient_eddy2d.md#validation)): - Changed rule, a tenth of that change, on 80 new documents: none of the 45 wrong ones is silent, but the gate that at most 5 % of the right documents warn is registered, not met: 4 of 32 warn. Their starts are 0.12, 0.13, 0.14 and 1.25 of the largest change. A warning at any start other than 0 would have warned for 14 of the 32.
  - **Cause:** "Their starts are 0.12, 0.13, 0.14 and 1.25 of the largest change"
  - **Next action:** not documented
  - **Impact:** 2D transient eddy currents (`em.transient_eddy2d`): not established: "at most 5 % of the right documents warn"
- **Item** ([Validation](../packages/simcase/em_transient_eddy2d.md#validation)): - The rule for a later jump, on 80 new tables that start at 0: registered, not met on both gates. All 32 jumps and pulses warn, up to 100 % off. Of the 63 wrong documents 15 are silent, 14 of them ramps and bent tables, 5 to 16 % off; 2 of the 10 right ones warn. Without this rule all 63 were silent.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 2D transient eddy currents (`em.transient_eddy2d`): not established: "Of the 63 wrong documents 15 are silent"

### [em_transient_eddy3d.md](../packages/simcase/em_transient_eddy3d.md)

- **Item** ([Is the time step short enough?](../packages/simcase/em_transient_eddy3d.md#is-the-time-step-short-enough)): An earlier form of the rule counted a wire's voltage by its inside alone and missed 4 of 28 on its own 60 documents (**registered, not met**); the table is of the corrected rule on new ones.
  - **Cause:** "An earlier form of the rule counted a wire's voltage by its inside alone"
  - **Next action:** "the table is of the corrected rule on new ones"
  - **Impact:** 3D transient eddy currents (`em.transient_eddy3d`): not established: "missed 4 of 28 on its own 60 documents"
- **Item** ([Is the time step short enough?](../packages/simcase/em_transient_eddy3d.md#is-the-time-step-short-enough)): An independent review of 150 more linear documents found 0 of 42 wrong ones silent, and 9 of 53 right ones warned (≤ 5 %: **registered, not met**): the rule is an upper limit, and in a wire thin against the skin depth or a circuit of large resistance the resistance alone sets the answer. `accept` it there.
  - **Cause:** "in a wire thin against the skin depth or a circuit of large resistance the resistance alone sets the answer"
  - **Next action:** "`accept` it there"
  - **Impact:** 3D transient eddy currents (`em.transient_eddy3d`): not established: "9 of 53 right ones warned"
- **Item** ([Is the time step short enough?](../packages/simcase/em_transient_eddy3d.md#is-the-time-step-short-enough)): 24 new documents, a conducting iron rod in a coil, 8 to 300 steps a period, against 480 steps with `bdf2`: both within 0.01 with it; Threshold: ≤ 5 %; Measured: not decidable: none of the 24 was within 0.01
  - **Cause:** "none of the 24 was within 0.01"
  - **Next action:** not documented
  - **Impact:** 3D transient eddy currents (`em.transient_eddy3d`): not established: "both within 0.01 with it"
- **Item** ([Saturable iron: validation](../packages/simcase/em_transient_eddy3d.md#saturable-iron-validation)): Check: S4; Case: the two linear examples before and after; Threshold: arrays SHA-256 equal; summary: the old keys plus two, old values unchanged; Measured: arrays equal; **registered, not met** on the summary: `defaults_applied` lists `backward_euler_steps: 1` and the rod-step example, itself a 10 A current step from rest, now carries `W-CURRENT-STEP`; every other value is unchanged
  - **Cause:** "`defaults_applied` lists `backward_euler_steps: 1` and the rod-step example, itself a 10 A current step from rest, now carries `W-CURRENT-STEP`"
  - **Next action:** not documented
  - **Impact:** 3D transient eddy currents (`em.transient_eddy3d`): not established: "old values unchanged"
- **Item** ([Saturable iron: validation](../packages/simcase/em_transient_eddy3d.md#saturable-iron-validation)): Check: S11; Case: injected faults (J1 the curve not passed to the engine; J2 the peak over every tetrahedron); Threshold: each detected; Measured: J1 detected (λ error 0.92); J2 **registered, not met** on S6: on the example the rod holds the largest \|B\|, so both maxima coincide; detected by S6b (post hoc)
  - **Cause:** "on the example the rod holds the largest \|B\|, so both maxima coincide"
  - **Next action:** "detected by S6b (post hoc)"
  - **Impact:** 3D transient eddy currents (`em.transient_eddy3d`): not established: "J2 **registered, not met** on S6"
- **Item** ([Validation](../packages/simcase/em_transient_eddy3d.md#validation)): Injection: J2 the conductor's terminals swapped; Registered gate: K2 voltage error ≥ 1; Result: **registered, not met: K2 passes (3.1e-4)**. Swapping the terminals reverses both the current and the voltage of the port, so the impedance K2 compares is unchanged; K1 detects the swap (the arrays' SHA-256 differ), checked after the results
  - **Cause:** "Swapping the terminals reverses both the current and the voltage of the port, so the impedance K2 compares is unchanged"
  - **Next action:** not documented
  - **Impact:** 3D transient eddy currents (`em.transient_eddy3d`): not established: "J2 the conductor's terminals swapped"

### [fatigue_life.md](../packages/simcase/fatigue_life.md)

- **Item** ([Validation](../packages/simcase/fatigue_life.md#validation)): Criterion: no wrong life without the warning; Measured: **registered, not met**: 1 of 224 missed, at a factor of 1.254
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Fatigue life from a document's stress history (`results.fatigue`): not established: "no wrong life without the warning"
- **Item** ([Validation](../packages/simcase/fatigue_life.md#validation)): Criterion: the steps it names give a life within 1.25; Measured: **registered, not met**: 184 of 186, the other two 1.48 and 1.65 off; for 64 of 250 warnings they exceed 200 study times
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Fatigue life from a document's stress history (`results.fatigue`): not established: "the steps it names give a life within 1.25"
- **Item** ([Validation](../packages/simcase/fatigue_life.md#validation)): Criterion: added time at most that of the run's elastic solves; Measured: **registered, not met**: 0.9 times with 36 study times and 18,432 tetrahedra, 1.7 to 2.2 times with 7 to 11, about 6 times on small meshes
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Fatigue life from a document's stress history (`results.fatigue`): not established: "added time at most that of the run's elastic solves"

### [fit.md](../packages/simcase/fit.md)

- **Item** ([Validation](../packages/simcase/fit.md#validation)): Gate: F8; Check: what this piece adds to the default pytest run; any test over 30 s; Threshold: at most 60 s; marked slow; Measured: as first measured on a freshly started machine at one thread, `pgrep` 0 before and after: the four files of the single-curve tests 155.92 s (SkylakeX) and 152.30 s (Haswell), the four files of several curves 49.20 s and 48.54 s, with `-m "not slow"` 72.85 s and 40.87 s; no test over 30 s (longest 8.6 s): **registered, not met**. Post hoc: the fast tier of pull requests leaves out only the tests listed in the shard tables, not those marked slow (the marker is read by the workflows that run `-m "not slow"`); the tables list a test from 45 s, and none of the 447 slow tests takes 9 s, so none is listed and pull requests run them all: the eight files' 782 tests take 213.1 s (SkylakeX) and 209.9 s (Haswell) in the fast tier at one thread, the times in `tools/shards/added/simcase-parameter-fit-multi-p8.json`
  - **Cause:** "the tests that prove the review's fixes (the probe, the runs' warnings, the intervals beside undetermined parameters, the page) solve documents and fit many draws, and they stay in the default run"
  - **Next action:** not documented
  - **Impact:** Parameter fitting: not established: "at most 60 s"
- **Item** ([Validation](../packages/simcase/fit.md#validation)): Gate: F10; Check: m − n = 3, σ unknown: interval half-width / standard error; the standard errors against the closed form; Threshold: 3.182 ± 5e-4 (NIST/SEMATECH e-Handbook, 1.3.6.7.2); 1e-9; Measured: 3.18245; σ given 1.95996 (1.960); standard errors **2.02e-8, registered, not met** since the step at the optimum follows the value (round 5): a forward difference at √ε rounds to about 1.5e-8 relative at a value-sized step
  - **Cause:** "a forward difference at h = √ε rounds to about 1.5e-8 relative there"
  - **Next action:** not documented
  - **Impact:** Parameter fitting: not established: "standard errors **2.02e-8, registered, not met**"
- **Item** ([Validation](../packages/simcase/fit.md#validation)): Gate: F16; Check: y = a + b x, a ≥ 0 near its bound (truth 0.02), σ = 0.05, 200 draws; Threshold: b covered in at least 92 %; at the bound exactly when active; the reaches flag where it applies; Measured: **91.5 % (183 of 200), registered, not met**: a at its bound in 57 draws, where b covered 47 (the conditional interval is narrow); the bound and flag rules hold in every draw (126 flagged)
  - **Cause:** "with a at its bound b's interval is conditional on a = 0 and too narrow: it covered 47 of 57 such draws, the other draws 136 of 143."
  - **Next action:** not documented
  - **Impact:** Parameter fitting: not established: "b covered in at least 92 %"
- **Item** ([Validation](../packages/simcase/fit.md#validation)): Gate: F18; Check: the bar, 20 readings of its largest displacement in mm with 0.2 % noise and no σ, start 150 GPa; and the F1 model with `tolerance` 0.5; Threshold: converged, within 0.5 %, truth inside; the early stop `not_converged`; Measured: E = 200.07 GPa (+0.04 %), interval [199.91, 200.24], 12 runs (before the fix: E = 150 GPa after 2 runs, `converged`); the early stop: **converged within 0.1 standard error of the full fit, registered, not met** since the polish of amendment 4 finishes the search
  - **Cause:** "since the polish of amendment 4 finishes the search"
  - **Next action:** not documented
  - **Impact:** Parameter fitting: not established: "the early stop `not_converged`"
- **Item** ([Several curves and points left out](../packages/simcase/fit.md#several-curves-and-points-left-out)): Gate: M19; Check: the review's two curves of one truth, σ given: b capped at 0.8, an offset of 0.2 missing, σ understated 3 times; two disagreeing curves; three curves; Threshold: no curve blamed; the model fits none of the curves when each misfits; both named for two; Holm for three; Measured: as required, except the offset case: curve B alone fits (own probability 0.049; curve A 3.3e-4), so "fits none" is not said: **registered, not met** for that clause
  - **Cause:** "curve B alone fits within its own noise (own probability 0.049)"
  - **Next action:** not documented
  - **Impact:** Parameter fitting: not established: "the model fits none of the curves when each misfits"
- **Item** ([Several curves and points left out](../packages/simcase/fit.md#several-curves-and-points-left-out)): Gate: M22; Check: held out (`default_rng(1142)`): the constructions of M19 (a)–(c), (e) and M20 (n = 3); Threshold: the rules of M19 and M20; Measured: as required, except the offset case: curve A alone fits (own probability 0.0145; curve B 0.0015), so "fits none" is not said: **registered, not met** for that clause; no curve blamed, `disagreeing` empty
  - **Cause:** "curve A alone fits within its own noise (own probability 0.0145, above the 0.01 of `MISFIT_PROBABILITY`)"
  - **Next action:** not documented
  - **Impact:** Parameter fitting: not established: "the rules of M19 and M20"
- **Item** ([Several curves and points left out](../packages/simcase/fit.md#several-curves-and-points-left-out)): Gate: M4c; Check: one curve alone determines a parameter (added after the code): M4 with a curve of a alone and a curve of a and d; M2; a curve of a and b beside a curve of a + b; Threshold: named only when no direction shared with the other curves reaches it; Measured: d named (D), a and b not; t3 (B) and t4 (C) named, t2 not; **t1 now named at A (F = 24, fit amendment 6), registered, not met**; a and b not
  - **Cause:** "t1 now named at A (F = 24, fit amendment 6)"
  - **Next action:** not documented
  - **Impact:** Parameter fitting: not established: "named only when no direction shared with the other curves reaches it"
- **Item** ([Several curves and points left out](../packages/simcase/fit.md#several-curves-and-points-left-out)): Gate: S5; Check: the fit's command line with `--strict`; Threshold: files written before exit code 3; Measured: **registered, not decidable**: simcase has no fit command line
  - **Cause:** "simcase has no fit command line"
  - **Next action:** not documented
  - **Impact:** Parameter fitting: not established: "files written before exit code 3"
- **Item** ([Residuals correlated in row order](../packages/simcase/fit.md#residuals-correlated-in-row-order-1)): Gate: C12; Check: the time the default run of `test_fit_correlated.py` adds, one thread, measured alone on an idle machine; Threshold: at most 20 s per kernel; Measured (SkylakeX and Haswell alike): **registered, not met**: 30.55 s (SkylakeX) and 21.51 s (Haswell) with the defaults of amendment 4 (14.08 s and 14.28 s before them)
  - **Cause:** "the default checks of several curves with unequal noise (C15–C17), added for the review's blocker, take 10.5–12.1 s"
  - **Next action:** not documented
  - **Impact:** Parameter fitting: not established: "at most 20 s per kernel"
- **Item** ([Residuals correlated in row order](../packages/simcase/fit.md#residuals-correlated-in-row-order-1)): Gate: K59; Check: an injected fault: a parameter's column kept in the null's projection while it sits at its bound; Threshold: caught by C1b; Measured (SkylakeX and Haswell alike): **registered, not met**: C1b's bound configuration moves p by less than the Monte Carlo tolerance, so the fault is not caught
  - **Cause:** "in C1b's configuration with a parameter at its bound, keeping that parameter's column in the projection moves p by less than the Monte Carlo tolerance of the comparison"
  - **Next action:** not documented
  - **Impact:** Parameter fitting: not established: "caught by C1b"

### [flow2d.md](../packages/simcase/flow2d.md)

- **Item** ([Validation (2026-12-15)](../packages/simcase/flow2d.md#validation-2026-12-15)): Check: Q2: Stokes flow more than three diameters from the inlet has the Poiseuille pressure gradient at v A within 1e-4, three element sizes; Result: **registered, not met** as first measured: 1.2e-4 for the channel at 1.6 mm, every other case met. The window ended 1 H from the outlet, whose stress-free end turns the flow. Post hoc, in a longer channel with the window ending 2 H from the outlet: 1.5e-8
  - **Cause:** "The window ended 1 H from the outlet, whose stress-free end turns the flow."
  - **Next action:** not documented
  - **Impact:** Steady 2D flow documents (`flow.stokes2d`, `flow.navier_stokes2d`): not established: "gradient at v A within 1e-4, three element sizes"
- **Item** ([Validation (2026-12-15)](../packages/simcase/flow2d.md#validation-2026-12-15)): Check: Q3: a downstream gradient of a developing Navier–Stokes channel changes by half or less at each halving of the element, the last change under 1 %; Result: **registered, not met** at the first halving since the mesher keeps its triangles Delaunay while it smooths: 21.452, 21.327, 21.140, 21.081 Pa/m at 1, 0.5, 0.25, 0.125 mm, changes 0.125, 0.187, 0.059. The 1 mm mesh is now nearer the limit, so its change is small; from 0.5 mm on the criterion holds. On the earlier meshes it was met: 21.804, 21.329, 21.139, 21.080 Pa/m
  - **Cause:** "The 1 mm mesh is now nearer the limit, so its change is small"
  - **Next action:** not documented
  - **Impact:** Steady 2D flow documents (`flow.stokes2d`, `flow.navier_stokes2d`): not established: "a downstream gradient of a developing Navier–Stokes channel changes by half or less at each halving of the element"

### [flow3d.md](../packages/simcase/flow3d.md)

- **Item** ([Warnings](../packages/simcase/flow3d.md#warnings)): - **How good the estimate is.** On seven new Stokes shapes, rooms with long tubes, two rooms joined by a tube, a flat room, a folded channel and a box, it was 0.51 to 6.2 times the measured time and 0.8 to 2.7 times the memory; on two rooms with Navier–Stokes 5.9 and 1.9 times. The registered bounds, 0.5 to 4 and 0.7 to 2.2, were not met: the upper one of the time on four of the seven and of the memory on six. The law is that of a cube on an extruded mesh. A meshloom mesh costs less at the same number of unknowns, 2.9 times less in a cube, and all the shapes above the bounds have one. The law of the cube alone, used until 2026-12-25, was 1.2 to 78 times the time on the seven.
  - **Cause:** "A meshloom mesh costs less at the same number of unknowns"
  - **Next action:** not documented
  - **Impact:** Steady 3D flow documents (`flow.stokes3d`, `flow.navier_stokes3d`): not established: "The registered bounds, 0.5 to 4 and 0.7 to 2.2, were not met"
- **Item** ([Verification of the solver choice (2026-12-23)](../packages/simcase/flow3d.md#verification-of-the-solver-choice-2026-12-23)): Gate: V1a (R7): two equal layers of a 3 × 2 × 1 mm box (19,881 unknowns; first run on 24,273 unknowns: 1.3e-5, 1.8e-6, 1.7e-4), viscosity ratio r, `"minres-amg"` at the largest tolerance the rule allows, against direct; Bound: each ≤ 1e-4; Measured: r = 1e2: 1.0e-5; r = 1e4: 3.1e-6; r = 1e6: 2.1e-4, **registered, not met**
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Steady 3D flow documents (`flow.stokes3d`, `flow.navier_stokes3d`): not established: "r = 1e6: 2.1e-4"
- **Item** ([Verification of the solver choice (2026-12-23)](../packages/simcase/flow3d.md#verification-of-the-solver-choice-2026-12-23)): Gate: V3 (R7): a 0.25 mm cube 1e4 times more viscous in the duct, `"minres-amg"` at the default tolerance (slow); Bound: each ≤ 1e-4; Measured: refused: MINRES stops at 5,000 iterations (residual 1.8e-8 against 1e-9), `E-DOMAIN` at the solver; no wrong field returned. **Registered, not met**
  - **Cause:** "MINRES stops at 5,000 iterations (residual 1.8e-8 against 1e-9)"
  - **Next action:** not documented
  - **Impact:** Steady 3D flow documents (`flow.stokes3d`, `flow.navier_stokes3d`): not established: "a 0.25 mm cube 1e4 times more viscous in the duct"
- **Item** ([Pressure loss](../packages/simcase/flow3d.md#pressure-loss)): With a given stress at both ends the loss is not quite the difference of the two, because the flow changes its profile there. In a duct of 200 × 50 µm under 100 Pa it was 98.4 Pa at a length of 400 µm and 99.4 Pa at 1000 µm. The registered 1 % was not met at 400 µm. It is not the mesh: with elements of half the size it is 98.6 Pa, while the loss between two sections away from the ends, at 100 and 300 µm, agrees with the series for a rectangular duct within 0.2 % and then 0.01 %. **In a short duct look at the loss between sections.** A plane gives the mean over its cut through the body, in Python:
  - **Cause:** "because the flow changes its profile there"
  - **Next action:** "In a short duct look at the loss between sections."
  - **Impact:** Steady 3D flow documents (`flow.stokes3d`, `flow.navier_stokes3d`): not established: "The registered 1 % was not met at 400 µm"
- **Item** ([Pressure loss](../packages/simcase/flow3d.md#pressure-loss)): It is the solved pressure, with the part of a body force in it. A force along the duct changes the `pressure_loss` by less than 1e-6 of it. The same was registered for an oblique force and is not met: across a stress-free end the pressure is uniform where the weight is not, so the flow changes there, and the loss of a 1 × 1 × 2 mm duct is 3.2 % off (1.4 % on a finer mesh); between two sections inside it is 0.3 % and 0.01 %.
  - **Cause:** "across a stress-free end the pressure is uniform where the weight is not"
  - **Next action:** not documented
  - **Impact:** Steady 3D flow documents (`flow.stokes3d`, `flow.navier_stokes3d`): not established: "The same was registered for an oblique force and is not met"

### [frame3d.md](../packages/simcase/frame3d.md)

- **Item** ([What a run says about its own answer](../packages/simcase/frame3d.md#what-a-run-says-about-its-own-answer)): - **Registered criterion not met:** at most 1 % of the documents whose deflection is right within 1 % were to be warned about; 2 of 114 (1.8 %) are. One is the limit on a drawn-in end, added after a review, and one a column above the buckling load of its weak axis, which the plane reference does not see.
  - **Cause:** "a column above the buckling load of its weak axis, which the plane reference does not see"
  - **Next action:** not documented
  - **Impact:** 3D frames (`mechanics.frame3d`, `mechanics.frame_modes3d`, `mechanics.frame_buckling3d`): not established: "at most 1 % of the documents whose deflection is right within 1 % were to be warned about"
- **Item** ([Moments of members in compression](../packages/simcase/frame3d.md#moments-of-members-in-compression)): - **Registered criterion not met:** no miss at all was asked for in 600 single beams and columns as well; 4 of 261 were missed. In all four the linear moment of a part of the beam is exactly zero and the right one is below 1 % of the moment next to it.
  - **Cause:** "the linear moment of a part of the beam is exactly zero"
  - **Next action:** not documented
  - **Impact:** 3D frames (`mechanics.frame3d`, `mechanics.frame_modes3d`, `mechanics.frame_buckling3d`): not established: "no miss at all was asked for"

### [fsi2d.md](../packages/simcase/fsi2d.md)

- **Item** ([The mesh check](../packages/simcase/fsi2d.md#the-mesh-check)): Criterion, registered before the code: of the documents more than 10 % off, at most 10 % silent; none above 20 %; Measured: **registered, not met**: 1 of 6 silent, 11 % off; none of the 4 above 20 %
  - **Cause:** "it moves sideways by the small difference of the pressures on its two sides"
  - **Next action:** not documented
  - **Impact:** Fluid–structure documents (`fsi.steady2d`, `fsi.transient2d`): not established: "1 of 6 silent, 11 % off"
- **Item** ([The mesh check](../packages/simcase/fsi2d.md#the-mesh-check)): Criterion, registered before the code: of the documents within 1 %, at most 5 % told; Measured: **registered, not met**: 2 of 38, 5.3 %
  - **Cause:** "fluids at 0.41 and 0.38, just above the limit of 0.35"
  - **Next action:** not documented
  - **Impact:** Fluid–structure documents (`fsi.steady2d`, `fsi.transient2d`): not established: "of the documents within 1 %, at most 5 % told"
- **Item** ([Loads that cancel](../packages/simcase/fsi2d.md#loads-that-cancel)): Shape: Plates behind a cylinder, off the middle; Judged: 78; More than 10 % off: 6; Of these warned: **1: registered, not met** (at most 10 % silent)
  - **Cause:** "its displacement is the small difference of the two loads"
  - **Next action:** "halve the cells of the solid and of"
  - **Impact:** Fluid–structure documents (`fsi.steady2d`, `fsi.transient2d`): not established: "at most 10 % silent"
- **Item** ([Loads that cancel](../packages/simcase/fsi2d.md#loads-that-cancel)): Criterion, registered before the code: at least 90 % of the documents more than 10 % off without a warning get the note; Measured: **4 of 6: registered, not met.** The two without it are plates behind a cylinder, 19 and 13 % off. The review's own documents: 3 of 5
  - **Cause:** "its displacement is the small difference of the two loads"
  - **Next action:** "halve the cells of the solid and of"
  - **Impact:** Fluid–structure documents (`fsi.steady2d`, `fsi.transient2d`): not established: "19 and 13 % off"
- **Item** ([Validation](../packages/simcase/fsi2d.md#validation)): Case: K2: FSI1 (Turek, Hron, Razzaq, Wobker and Schäfer 2010, Table 2) on a document mesh of B1 size (2,096 triangles; the bar finer than B1's), the parabolic inflow given to the engine; Criterion: u_y(A) within 3 %, u_x(A) within 5 %, drag within 1.0 %, lift within 5 %; Measured: u_x −0.62 %, drag −0.08 %, lift −1.35 %; u_y +5.88 %, **registered, not met** (see below for the earlier −8.56 %)
  - **Cause:** "So the u_y miss on the B1-size mesh is a resolution effect of the coarser cylinder and channel."
  - **Next action:** not documented
  - **Impact:** Fluid–structure documents (`fsi.steady2d`, `fsi.transient2d`): not established: "u_y +5.88 %"
- **Item** ([Validation](../packages/simcase/fsi2d.md#validation)): Case: K7: the warning on built histories and on the engine's case M at p = 0.7; Criterion: fires on M; silent on K3; Measured: fires on M (D 0.87, A 0.74); on K3 it fires (D 5.6e-2, A 0.80): **registered, not met**. The post hoc measure E fires on M (0.853) and is silent on K3 (1.16e-2)
  - **Cause:** "The registered measure read the instantaneous powers, whose alternation cancels over steps."
  - **Next action:** not documented
  - **Impact:** Fluid–structure documents (`fsi.steady2d`, `fsi.transient2d`): not established: "on K3 it fires"
- **Item** ([Validation](../packages/simcase/fsi2d.md#validation)): Check: `W-LAMINAR-LIMIT`; Criterion: silent at Re 2,200, raised at 2,400 and 5,000; Measured: met. With a flap on the floor raised at 2,400; at 5,000 the steady flow past a flap 0.05 or 0.1 m high does not converge, each on two meshes: **registered, not met**
  - **Cause:** "at 5,000 the steady flow past a flap 0.05 or 0.1 m high does not converge, each on two meshes"
  - **Next action:** not documented
  - **Impact:** Fluid–structure documents (`fsi.steady2d`, `fsi.transient2d`): not established: "raised at 2,400 and 5,000"
- **Item** ([Validation](../packages/simcase/fsi2d.md#validation)): Check: The largest Reynolds number of a transient inflow that rises and falls; Criterion: within 1e-6 of the largest inflow's; Measured: met with a stiff floor (200 GPa). With a soft one (200 kPa) 1.4e-4 above, **registered, not met**: the moving floor pushes fluid out, and the outlet carries more than the inlet
  - **Cause:** "the moving floor pushes fluid out, and the outlet carries more than the inlet"
  - **Next action:** not documented
  - **Impact:** Fluid–structure documents (`fsi.steady2d`, `fsi.transient2d`): not established: "With a soft one (200 kPa) 1.4e-4 above"
- **Item** ([Validation](../packages/simcase/fsi2d.md#validation)): - **K7 on K3** is recorded as not met, with the registered measure's D (the largest |W_s − W_f| over the largest
  - **Cause:** "The registered measure read the instantaneous powers, whose alternation cancels over steps."
  - **Next action:** not documented
  - **Impact:** Fluid–structure documents (`fsi.steady2d`, `fsi.transient2d`): not established: "recorded as not met"
- **Item** ([Post-registration changes](../packages/simcase/fsi2d.md#post-registration-changes)): - The interface-power check reads the work exchanged (E > 5e-2), not the registered D and A, after K7 was not met on K3. The new measure, its threshold and the table above are post hoc. The summary's `interface_power_mismatch` and `interface_power_alternation` became `interface_work_mismatch`.
  - **Cause:** "after K7 was not met on K3"
  - **Next action:** not documented
  - **Impact:** Fluid–structure documents (`fsi.steady2d`, `fsi.transient2d`): not established: "The new measure, its threshold and the table above are post hoc"

### [homogenization.md](../packages/simcase/homogenization.md)

- **Item** ([Paired sides](../packages/simcase/homogenization.md#paired-sides)): Check: PM5; Case: the same six between runs, where the unmoved cell pairs by itself and keeps its own mesh; Threshold: the same; Measured: **not met in one of 6**: 8.3e-5, 8.9e-5, 2.0e-5; at most 2.0e-5 at 0.01
  - **Cause:** "The difference is what is left when errors 8 to 27 times larger cancel."
  - **Next action:** not documented
  - **Impact:** Effective properties of a periodic unit cell (homogenization documents): not established: "the same six between runs, where the unmoved cell pairs by itself and keeps its own mesh"
- **Item** ([The mesh warning](../packages/simcase/homogenization.md#the-mesh-warning)): Criterion: an entry more than 5 % off without the warning: at most 5 %, none above 20 %; Measured: first **registered, not met**: 2 of 35, both near 7 % with almost touching circles. The gap's share was then lowered from 0.15 to 0.07, and after an independent review the row was required to reach the next cell; on new 2D documents (153, and 93 with two circles) none of 33. None of the 19 in 3D
  - **Cause:** "both near 7 % with almost touching circles"
  - **Next action:** "The gap's share was then lowered from 0.15 to 0.07"
  - **Impact:** Effective properties of a periodic unit cell (homogenization documents): not established: "first **registered, not met**: 2 of 35"
- **Item** ([The mesh warning](../packages/simcase/homogenization.md#the-mesh-warning)): Criterion: the stated size of the error is within 0.5 to 2 times the true one in at least 85 %; Measured: **registered, not met** on the last documents: 15 of 18 where no gap is named (83.3 %), the three misses with a `poisson_ratio` of 0.499, where the error is up to five times the stated one. 87.5 % on each of the two earlier sets. Where the message names a gap it can be far too small
  - **Cause:** "the three misses with a `poisson_ratio` of 0.499, where the error is up to five times the stated one"
  - **Next action:** not documented
  - **Impact:** Effective properties of a periodic unit cell (homogenization documents): not established: "the stated size of the error is within 0.5 to 2 times the true one in at least 85 %"
- **Item** ([The mesh warning](../packages/simcase/homogenization.md#the-mesh-warning)): Criterion: the named element size gives at most 5 % in every one of 40 cells; Measured: **registered, not met**: at first 3 of 31, 6.2 to 6.4 % off. The size is now smaller (it aims at 1.5 %, not 2.5); on 29 new cells 22 were within 5 %, and 7, all with a `poisson_ratio` of 0.45 or more, 5.2 to 31 % off. All of those warned again
  - **Cause:** "7, all with a `poisson_ratio` of 0.45 or more, 5.2 to 31 % off"
  - **Next action:** "The size is now smaller (it aims at 1.5 %, not 2.5)"
  - **Impact:** Effective properties of a periodic unit cell (homogenization documents): not established: "the named element size gives at most 5 % in every one of 40 cells"
- **Item** ([The mesh warning](../packages/simcase/homogenization.md#the-mesh-warning)): Criterion: at most 5 % more solve time; Measured: **registered, not met** in 2D conductivity: 0.1 s, 5.3 and 9.3 % of a solve of 1.2 to 2.4 s (54,000 nodes); 2.7 % in 2D stiffness (78,000 nodes). Not measured in 3D
  - **Cause:** "0.1 s, 5.3 and 9.3 % of a solve of 1.2 to 2.4 s (54,000 nodes)"
  - **Next action:** not documented
  - **Impact:** Effective properties of a periodic unit cell (homogenization documents): not established: "at most 5 % more solve time"
- **Item** ([The mesh warning](../packages/simcase/homogenization.md#the-mesh-warning)): Criterion: at most 5 % of the time of runs of over 1 s; 18 cells, before: not measured; 60 round cells, after: **registered, not met**: 0.4 s of runs of 2.2 and 2.4 s, 15 and 16 %; 6 % of 13 s
  - **Cause:** "three estimates, one each for the stiffness, the conductivity and the expansion"
  - **Next action:** "Next is to average once and to look for the faces once"
  - **Impact:** Effective properties of a periodic unit cell (homogenization documents): not established: "at most 5 % of the time of runs of over 1 s"
- **Item** ([As three conductivities](../packages/simcase/homogenization.md#as-three-conductivities)): Check: HK8; Case: the written document is valid, or refused for the missing conductivity; Threshold: all; Measured: **not met in 40 of 42**: they refuse the `orthotropic` record instead
  - **Cause:** "The 40 types do not read an orthotropic record at all, and refused the entry for that before there were three values."
  - **Next action:** "Since then (post hoc) a stiffness result is refused for every type but the three that read a 3D solid's record, before a document is written."
  - **Impact:** Effective properties of a periodic unit cell (homogenization documents): not established: "the written document is valid, or refused for the missing conductivity"

### [joule_steady3d.md](../packages/simcase/joule_steady3d.md)

- **Item** ([Temperature-dependent conductivity](../packages/simcase/joule_steady3d.md#temperature-dependent-conductivity)): Gate: G-K1 meshloom route (a box); Threshold: as G-K1; Measured: 8.6e-4; orders 1.49, 1.91; **registered, not met: 1.49 < 1.8** (first order; not asserted)
  - **Cause:** "On the meshloom route the first pair (h = 1.25 mm on a 1 mm cross-section) looks pre-asymptotic (a guess)."
  - **Next action:** not documented
  - **Impact:** Steady Joule heating on a 3D component (`joule.steady3d`): not established: "G-K1 meshloom route (a box); Threshold: as G-K1"
- **Item** ([Temperature-dependent conductivity](../packages/simcase/joule_steady3d.md#temperature-dependent-conductivity)): Gate: G-K2 meshloom route; Threshold: as G-K2; Measured: 9.0e-5; orders 1.32, 1.81; **registered, not met: 1.32 < 1.8** (first order; not asserted)
  - **Cause:** "On the meshloom route the first pair (h = 1.25 mm on a 1 mm cross-section) looks pre-asymptotic (a guess)."
  - **Next action:** not documented
  - **Impact:** Steady Joule heating on a 3D component (`joule.steady3d`): not established: "G-K2 meshloom route; Threshold: as G-K2"
- **Item** ([Temperature-dependent conductivity](../packages/simcase/joule_steady3d.md#temperature-dependent-conductivity)): Gate: G-K3 a 4 × 4 × 2 mm block with a void hole, h = 0.5, 0.25 mm; Threshold: decreasing; ≤ 5e-3 θ_max at 0.25 mm; Measured: 1.6e-2, 6.92e-3; **registered, not met: 6.92e-3 > 5e-3** (not asserted)
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Steady Joule heating on a 3D component (`joule.steady3d`): not established: "≤ 5e-3 θ_max at 0.25 mm; Measured: 1.6e-2, 6.92e-3; **registered, not met: 6.92e-3 > 5e-3**"

### [mechanics2d.md](../packages/simcase/mechanics2d.md)

- **Item** ([Validation of the crack-tip values](../packages/simcase/mechanics2d.md#validation-of-the-crack-tip-values)): Gate: F1, a/b = 0.25; Criterion: the same; Measured: **registered, not met**: −1.59 % (strain), −1.61 % (stress); n = 64, 128 give −2.65 %, −1.59 %, converging at about first order
  - **Cause:** "The uniform grid limits the accuracy"
  - **Next action:** not documented
  - **Impact:** Linear elasticity and thermoelastic documents: not established: "F1, a/b = 0.25; Criterion: the same; Measured: **registered, not met**: −1.59 % (strain), −1.61 % (stress)"
- **Item** ([Validation of the crack-tip values](../packages/simcase/mechanics2d.md#validation-of-the-crack-tip-values)): Criterion: at most 5 % warnings among documents within 1 %; Measured: **registered, not met**: 2 of 29 are warned; 9 of 21 with the loads of the review below
  - **Cause:** "The part 0.4 × `sizes` of the estimate takes errors that cancel for larger than they are."
  - **Next action:** "Next: nothing is planned: the rule is kept because it misses none."
  - **Impact:** Linear elasticity and thermoelastic documents: not established: "at most 5 % warnings among documents within 1 %"
- **Item** ([Validation of the crack-tip values](../packages/simcase/mechanics2d.md#validation-of-the-crack-tip-values)): Criterion: no warning on this page's own cases where they are within 5 %; Measured: **registered, not met**: a/b = 0.25 at n = 32, 4.7 and 4.8 % off, and a/b = 0.5 at n = 32 with alternating diagonals, 4.7 % off, warn
  - **Cause:** "The estimate is not exact enough to part 4.7 % from 5 %, and an error above 5 % must not pass."
  - **Next action:** "Next: nothing is planned: the rule is kept because it misses none."
  - **Impact:** Linear elasticity and thermoelastic documents: not established: "no warning on this page's own cases where they are within 5 %"
- **Item** ([Validation of the crack-tip values](../packages/simcase/mechanics2d.md#validation-of-the-crack-tip-values)): Criterion: overlaps that pass without the warning: at most 2 %, none deeper than 5 %; Measured: **registered, not met**: 1 of 202, and that one is deep; of the sums 0.8 % (random) and 3.7 % (K_I near zero)
  - **Cause:** "The errors come from the grid: a coarse grid can turn the sign of a small K_I."
  - **Next action:** "Next: nothing is planned; warn too often rather than too seldom."
  - **Impact:** Linear elasticity and thermoelastic documents: not established: "overlaps that pass without the warning: at most 2 %, none deeper than 5 %"
- **Item** ([Validation of the crack-tip values](../packages/simcase/mechanics2d.md#validation-of-the-crack-tip-values)): Criterion: the same where only the faces behind the tip overlap; Measured: **registered, not met**: 193 of 1,545 random sums and 990 of 20,073 with K_I near zero pass; before the rule for the faces nearly all did
  - **Cause:** "The errors come from the grid: a coarse grid can turn the sign of a small K_I."
  - **Next action:** "Next: nothing is planned; warn too often rather than too seldom."
  - **Impact:** Linear elasticity and thermoelastic documents: not established: "the same where only the faces behind the tip overlap"
- **Item** ([Validation of the crack-tip values](../packages/simcase/mechanics2d.md#validation-of-the-crack-tip-values)): Criterion: open cracks that are warned: at most 2 %; Measured: **registered, not met**: 5 of 238 documents; of the sums 2.7 % (random) and 52 % (K_I near zero)
  - **Cause:** "The errors come from the grid: a coarse grid can turn the sign of a small K_I."
  - **Next action:** "Next: nothing is planned; warn too often rather than too seldom."
  - **Impact:** Linear elasticity and thermoelastic documents: not established: "open cracks that are warned: at most 2 %"

### [mechanics_buckling3d.md](../packages/simcase/mechanics_buckling3d.md)

- **Item** ([Validation](../packages/simcase/mechanics_buckling3d.md#validation)): Each injected fault was checked against these gates: the rise doubled before the engine (caught by BT2 and BT4), ten-node buckling given the vertex temperatures only (BT4), ten-node supports on the vertices only (BT1, BT2, BT4, BT5). **The mechanical loads dropped when a thermal prestress is given failed none of them** (registered, not met: no registered gate combines the two). A check added after that result (post hoc) runs the BT4 column with a 1 K rise and a body force of −1e7 N/m³ along z together against scikit-fem: within 1.5e-10 (P1) and 8.0e-11 (P2), and it catches that fault.
  - **Cause:** "no registered gate combines the two"
  - **Next action:** "A check added after that result (post hoc) runs the BT4 column with a 1 K rise and a body force of −1e7 N/m³ along z together against scikit-fem"
  - **Impact:** Linear buckling of a supported 3D component (`mechanics.buckling3d`): not established: "**The mechanical loads dropped when a thermal prestress is given failed none of them**"

### [mechanics_cohesive2d.md](../packages/simcase/mechanics_cohesive2d.md)

- **Item** ([Validation](../packages/simcase/mechanics_cohesive2d.md#validation)): Check: D1; Case: the same, both sizes; Threshold: the error at 0.125 mm no larger than at 0.25 mm; Measured: **registered, not met**: 4.74 % > 4.03 %
  - **Cause:** "where the crack has only begun to grow"
  - **Next action:** "compare the sizes from 0.9 mm on under a criterion registered before a new run, with 0.0625 mm as a third size"
  - **Impact:** Delamination of a 2D interface (`mechanics.cohesive2d`): not established: "the error at 0.125 mm no larger than at 0.25 mm"
- **Item** ([Warning: arms that are too stiff](../packages/simcase/mechanics_cohesive2d.md#warning-arms-that-are-too-stiff)): Check: C2 told although within 1 % in force and 3 % in growth; Threshold: ≤ 10 %; Measured: **not decidable**: no document was that close; of the 23 that are not wrong, 1 is told (3.8 % off)
  - **Cause:** "no document was that close"
  - **Next action:** "For C2 a sample of finer meshes is needed"
  - **Impact:** Delamination of a 2D interface (`mechanics.cohesive2d`): not established: "C2 told although within 1 % in force and 3 % in growth"
- **Item** ([Warning: arms that are too stiff](../packages/simcase/mechanics_cohesive2d.md#warning-arms-that-are-too-stiff)): Check: C4 time of the estimate over the solve; Threshold: ≤ 2 %; Measured: 0.3 % in the median, 2.2 % in 1 of 67 (6 ms of 0.25 s): **registered, not met**
  - **Cause:** not documented
  - **Next action:** "for C4 nothing is planned, as the excess is a millisecond"
  - **Impact:** Delamination of a 2D interface (`mechanics.cohesive2d`): not established: "C4 time of the estimate over the solve"

### [mechanics_connections3d.md](../packages/simcase/mechanics_connections3d.md)

- **Item** ([How accurate is a bolted joint?](../packages/simcase/mechanics_connections3d.md#how-accurate-is-a-bolted-joint)): - **Registered, not met.** The second judgement was to add at most 10 % to the time of galerkin's solve. It adds 11 % at 5 mm and 15 % at 2 mm on the example, about 3 % of the whole 2 mm run.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Bolts, joints, links and springs of a 3D component: not established: "It adds 11 % at 5 mm and 15 % at 2 mm on the example"
- **Item** ([How accurate is a bolted joint?](../packages/simcase/mechanics_connections3d.md#how-accurate-is-a-bolted-joint)): a loaded point moves more than 10 % wrong, silent; Threshold: 5 % of them, and none above 20 %; First limits (5 and 10 %): 9 of 52, 1; These limits (5 and 5 %), new documents: **registered, not met**: 5 of 59, 3
  - **Cause:** "the check, which weighs energy, does not see that"
  - **Next action:** not documented
  - **Impact:** Bolts, joints, links and springs of a 3D component: not established: "a loaded point moves more than 10 % wrong, silent"
- **Item** ([How accurate is a bolted joint?](../packages/simcase/mechanics_connections3d.md#how-accurate-is-a-bolted-joint)): time of the check over that of the solve, largest; Threshold: 5 %; First limits (5 and 10 %): 18.5 %; These limits (5 and 5 %), new documents: **registered, not met**: 14.9 % (median 1.7 %; at most 0.8 s)
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Bolts, joints, links and springs of a 3D component: not established: "time of the check over that of the solve, largest"
- **Item** ([Validation](../packages/simcase/mechanics_connections3d.md#validation)): - **Registered, not met.** With the shank glued to the bottom of a hole 5/16 in deep in the iron, at 6, 4 and 3 mm: the adjustment is 23.1, 23.5 and 26.4 % too large (limit 10 %), its change grows from mesh to mesh (required: shrinks), and the clamped parts are 45, 46 and 49 % softer than the nearer published value (limit 25 %).
  - **Cause:** "The glued end pulls on a disc of the shank's size; the cone formula has the load enter over 1.5 bolt diameters."
  - **Next action:** not documented
  - **Impact:** Bolts, joints, links and springs of a 3D component: not established: "With the shank glued to the bottom of a hole 5/16 in deep in the iron"

### [mechanics_contact2d.md](../packages/simcase/mechanics_contact2d.md)

- **Item** ([Validation](../packages/simcase/mechanics_contact2d.md#validation)): **D as registered is not met as worded.** The registered test row, "a cylinder translated so that its contact runs off the arc is refused", cannot be built: small sliding ignores a tangential translation, and large sliding moves the arc with the cylinder, so translating it never brings the contact to the arc's end; at this depth the contact is also less than one element wide, so a cylinder placed past the block's corner still runs at R·sin 60° − a. The test places the cylinder instead (post hoc): refused when the corner meets the arc h/20 short of its end, runs at 3a and at a. The refusal itself is met; the registered way of reaching it is not.
  - **Cause:** "small sliding ignores a tangential translation, and large sliding moves the arc with the cylinder"
  - **Next action:** not documented
  - **Impact:** Contact of planar bodies, small or large sliding (`mechanics.contact2d`): not established: "D as registered is not met as worded"

### [mechanics_contact3d.md](../packages/simcase/mechanics_contact3d.md)

- **Item** ([Validation](../packages/simcase/mechanics_contact3d.md#validation)): T3b; Check: a lower block 1e3, 1e4 and 1e5 times stiffer against the same upper body on a rigid plane by the engine's route: the difference falls 8 to 12 times per step, the last at most 1e-4; Criterion: as stated; Measured: **registered, not met**: the engine does not settle the first row at 1e4 and 1e5 (nor at 1e3 when the first row presses 2 µm), and 1e3 gives 6.3e-4 (μ 0.3: 6.5e-4). Post hoc, at 10, 100 and 1000 the difference falls 9.4 and 9.9 times (5.8e-2, 6.2e-3, 6.3e-4; with friction 6.1e-2, 6.5e-3, 6.5e-4), which a test asserts (8 to 12 times, the last below 1e-3)
  - **Cause:** "the engine scales its complementarity function by a constant c taken from the stiffest body's Young's modulus, so c grows with the stiffness ratio and the line search cycles"
  - **Next action:** "The next step is that engine change in galerkin, with its criteria registered on new cases before it is judged; T3b's record above stays as it is."
  - **Impact:** Contact of 3D bodies, frictionless or with Coulomb friction (`mechanics.contact3d`): not established: "the last at most 1e-4"

### [mechanics_crack3d.md](../packages/simcase/mechanics_crack3d.md)

- **Item** ([Validation](../packages/simcase/mechanics_crack3d.md#validation)): Check: C3; Case: the same, and falling with h; Threshold: falls; Measured: **registered, not met**: 0.45 % then 0.47 %
  - **Cause:** "the box explains only a part"
  - **Next action:** not documented
  - **Impact:** Stress intensity factors of a crack in a box (`mechanics.crack3d`): not established: "0.45 % then 0.47 %"
- **Item** ([Validation](../packages/simcase/mechanics_crack3d.md#validation)): **Ellipses in pure shear: registered, not met.** Of 15 (ν 0 to 0.49) none should be warned; 1 is, and with the limit of −1 % 3 were. It is at ν = 0.49, where the mesh alone gives an overlap of 2.2 % close behind the front, and 1.7 % with elements 1.25 times smaller. In a nearly incompressible material, repeat such a run with smaller elements before you believe the warning.
  - **Cause:** "the mesh alone gives an overlap of 2.2 % close behind the front"
  - **Next action:** "In a nearly incompressible material, repeat such a run with smaller elements before you believe the warning."
  - **Impact:** Stress intensity factors of a crack in a box (`mechanics.crack3d`): not established: "none should be warned"

### [mechanics_elasticity3d.md](../packages/simcase/mechanics_elasticity3d.md)

- **Item** ([Hexahedra](../packages/simcase/mechanics_elasticity3d.md#hexahedra)): - A static solve of order 2 above 73,000 unknowns may still be factored when its memory is estimated at 3 GiB or less. The estimate counts the smallest cross-section of the grid, so a board of 41 × 31 × 3 cells (80,463 unknowns) is solved in 14 s in all (other shapes near the limit took 17 to 116 s), where the iteration alone gave up after 80 s because of its flat cells. A first limit of 4 GiB was registered, not met: a grid of 22 × 22 × 9 cells took 4.54 GiB, above the 4,096 MiB it was to stay in. With 3 GiB six new shapes took 3.38 GiB at most.
  - **Cause:** not documented
  - **Next action:** "With 3 GiB six new shapes took 3.38 GiB at most."
  - **Impact:** Static stress under loads on a 3D component (`mechanics.elasticity3d`): not established: "a grid of 22 × 22 × 9 cells took 4.54 GiB"

### [mechanics_explicit3d.md](../packages/simcase/mechanics_explicit3d.md)

- **Item** ([Validation](../packages/simcase/mechanics_explicit3d.md#validation)): Check: G4; Case: a free 1000 × 50 × 50 mm steel bar at 1 m/s against a rigid wall, 12.5 mm mesh (13,704 tetrahedra); Threshold: contact time within 1.5 % of 2 L/c; rebound within 1 %; impulse over the contact within 1 % of ρcVA; Measured: +0.00 % / +0.00 % (output spacing 0.5 %); rebound **registered, not met** under the contact step cap: 0.98886 / 0.98934 (below); impulse **registered, not met**: −1.95 % / −1.93 % (below)
  - **Cause:** "That time is longer than the contact by up to two output spacings, here 1 % of 2 L/c."
  - **Next action:** "Post hoc, the same impulse over the measured contact duration gives −0.97 % (−0.95 % under Haswell), which the test asserts against 1 %."
  - **Impact:** 3D explicit dynamics (`mechanics.explicit_dynamics3d`): not established: "rebound within 1 %; impulse over the contact within 1 % of ρcVA"
- **Item** ([Validation](../packages/simcase/mechanics_explicit3d.md#validation)): **G4's impulse, registered, not met.** Amendment 1 took the impulse of the contact from the momentum change between the last output before contact and the first after it, divided by the time between those two outputs. That time is longer than the contact by up to two output spacings, here 1 % of 2 L/c. So the measure reads −1.68 % against a 1 % bound (−1.95 % under the contact step cap, −1.93 % under Haswell). It checks the momentum books, not the force. Post hoc, the same impulse over the measured contact duration gives −0.97 % (−0.95 % under Haswell), which the test asserts against 1 %. Both are at the edge of that bound; without the cap they were −0.69 % and −0.99 %.
  - **Cause:** "That time is longer than the contact by up to two output spacings, here 1 % of 2 L/c."
  - **Next action:** "Post hoc, the same impulse over the measured contact duration gives −0.97 % (−0.95 % under Haswell), which the test asserts against 1 %."
  - **Impact:** 3D explicit dynamics (`mechanics.explicit_dynamics3d`): not established: "G4's impulse"
- **Item** ([Validation](../packages/simcase/mechanics_explicit3d.md#validation)): **G4's rebound, registered, not met.** Under the engine's contact step cap (β = 0.5) the rebound is 0.98886 (0.98934 under Haswell) against |rebound − 1| ≤ 0.01; the threshold stays. Without the cap it was 0.9952, helped by the energy the switching contact made (0.11 of the energy scale). With the cap the step is converged: dt/2 and dt/4 give 0.989 to 0.990. The energy balance holds to 3e-4, so the missing 1 − 0.98886² = 2.2 % of the impact energy is in the bar after it leaves the wall, as vibration about its centre of mass (measured: 2.2 %). Two things can leave it there: the penalty contact, whose force pulse is not the continuum's rectangle, and the mesh's dispersion of the stress front (P1 tetrahedra with a lumped mass), which smears the release wave so that the face separates while part of it still travels. Checked after registering what each would show:
  - **Cause:** "The mesh's dispersion is the main cause; the rebound converges toward 1 as the mesh is refined."
  - **Next action:** "The next action is a new registration for the rebound: G4 at 6.25 mm as a slow check"
  - **Impact:** 3D explicit dynamics (`mechanics.explicit_dynamics3d`): not established: "G4's rebound"
- **Item** ([Validation](../packages/simcase/mechanics_explicit3d.md#validation)): - **Not caught, registered, not met:** K12, the step taken as 0.9 dt_est without dividing the median interval. Its step count is the same, so G3 cannot see it. The post hoc step check catches it.
  - **Cause:** "Its step count is the same, so G3 cannot see it."
  - **Next action:** "The post hoc step check catches it."
  - **Impact:** 3D explicit dynamics (`mechanics.explicit_dynamics3d`): not established: "K12, the step taken as 0.9 dt_est without dividing the median interval"

### [mechanics_laminate.md](../packages/simcase/mechanics_laminate.md)

- **Item** ([Soft cores: the shear stiffness of the layers](../packages/simcase/mechanics_laminate.md#soft-cores-the-shear-stiffness-of-the-layers)): - **Registered, not met: no document answered worse than with 5/6.** 25 of the 1200 are. 19 are thick plates, 0.09 to 0.19 of the span and mostly angle-ply, whose value is up to 4.9 % off where 5/6 was within 1.7 %. In the other 6 the core is so soft that plate theory fails with either: the deflection comes out 1.35 to 49 times too large where 5/6 gave 0.02 to 0.82 of it. `W-LAYER-SHEAR` sends all 6 to a 3D document, and all 93 of the soft cored ones whose deflection is more than 10 % off.
  - **Cause:** "In the other 6 the core is so soft that plate theory fails with either"
  - **Next action:** not documented
  - **Impact:** Laminates: named stacks, strengths and failure: not established: "25 of the 1200 are"
- **Item** ([Soft cores: the shear stiffness of the layers](../packages/simcase/mechanics_laminate.md#soft-cores-the-shear-stiffness-of-the-layers)): - **Registered, not met:** at most 5 % of the plates whose load is at most 2.5 % too low were to be told so. It was 4 of 54, 7.4 %: their load is at the shear stiffness too, and there the plates that lose little cannot be told from those that lose much.
  - **Cause:** "their load is at the shear stiffness too"
  - **Next action:** not documented
  - **Impact:** Laminates: named stacks, strengths and failure: not established: "It was 4 of 54, 7.4 %"
- **Item** ([Skins that wrinkle](../packages/simcase/mechanics_laminate.md#skins-that-wrinkle)): - **Registered, not met:** at most 5 % of the plates that agree with plate theory within 2.5 % were to be told. It was 1 of 96 with isotropic layers and 11 of 104 on honeycomb, because of the modulus assumed. The check was to add at most 1 s or half of the run in 95 % of the documents: 111 and 117 of 120 in two measurements, the longest 1.6 s.
  - **Cause:** "because of the modulus assumed"
  - **Next action:** not documented
  - **Impact:** Laminates: named stacks, strengths and failure: not established: "11 of 104 on honeycomb"
- **Item** ([Validation](../packages/simcase/mechanics_laminate.md#validation)): D5; Check: the same case's Ex, Ey, Gxy, νxy; Criterion: one unit of the fourth printed digit; Measured: **registered, not met**: Ex 4.156 against 4.157 Msi, νxy 0.4985 against 0.4989
  - **Cause:** "The two elastic misses vanish when the moduli are entered as rounded in the book (5.60, 1.20 and 0.60 Msi)."
  - **Next action:** not documented
  - **Impact:** Laminates: named stacks, strengths and failure: not established: "Ex 4.156 against 4.157 Msi, νxy 0.4985 against 0.4989"

### [mechanics_laminate_damage2d.md](../packages/simcase/mechanics_laminate_damage2d.md)

- **Item** ([Validation](../packages/simcase/mechanics_laminate_damage2d.md#validation)): D9; Check: half a coupon by `symmetry` against the whole one: force at the first damage, five meshes; Criterion: 2 %; Measured: **registered, not met: −7 to +6 %**
  - **Cause:** "The misses of D9 come from the mesh, not from the symmetry"
  - **Next action:** not documented
  - **Impact:** Experimental: a laminate pulled until it breaks (`mechanics.laminate_damage2d`): not established: "force at the first damage, five meshes"
- **Item** ([Validation](../packages/simcase/mechanics_laminate_damage2d.md#validation)): D9; Check: half a coupon by `symmetry` against the whole one: largest force; Criterion: 5 %; Measured: **registered, not met: 8.7 %** (2 × 2346 N against 5100 N)
  - **Cause:** "The misses of D9 come from the mesh, not from the symmetry"
  - **Next action:** not documented
  - **Impact:** Experimental: a laminate pulled until it breaks (`mechanics.laminate_damage2d`): not established: "against the whole one: largest force"
- **Item** ([Validation](../packages/simcase/mechanics_laminate_damage2d.md#validation)): D12; Check: coupon with a 2 mm hole as a document, 0.4 mm at the hole, against its test, 555.7 MPa; Criterion: 15 %; Measured: met with the registered 10 teeth: 592.4 MPa, +6.6 %. **Not met when converged (post hoc): 645 MPa, +16.0 %, with 40 teeth; 656 MPa, +18.1 %, with 80**
  - **Cause:** "The misses of D12 are the engine's"
  - **Next action:** not documented
  - **Impact:** Experimental: a laminate pulled until it breaks (`mechanics.laminate_damage2d`): not established: "coupon with a 2 mm hole as a document"
- **Item** ([Validation](../packages/simcase/mechanics_laminate_damage2d.md#validation)): D12; Check: the same, 6 mm hole, 438.7 MPa; Criterion: 15 %; Measured: **registered, not met: 510.1 MPa, +16.3 %**, as predicted, with 10 teeth; 525.3 MPa, +19.7 %, with 20 (post hoc)
  - **Cause:** "The misses of D12 are the engine's"
  - **Next action:** not documented
  - **Impact:** Experimental: a laminate pulled until it breaks (`mechanics.laminate_damage2d`): not established: "the same, 6 mm hole"
- **Item** ([Validation](../packages/simcase/mechanics_laminate_damage2d.md#validation)): D12; Check: the same, 10 mm hole, 373.7 MPa; Criterion: 15 %; Measured: **registered, not met: 475.5 MPa, +27.2 %**, as predicted, with 10 teeth; 494.1 MPa, +32.2 %, with 20 (post hoc)
  - **Cause:** "The misses of D12 are the engine's"
  - **Next action:** not documented
  - **Impact:** Experimental: a laminate pulled until it breaks (`mechanics.laminate_damage2d`): not established: "the same, 10 mm hole"

### [mechanics_phase_field_fracture2d.md](../packages/simcase/mechanics_phase_field_fracture2d.md)

- **Item** ([Run](../packages/simcase/mechanics_phase_field_fracture2d.md#run)): These cases stay silent and are recorded on the engine page as not met:
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Phase-field brittle fracture of a 2D component (`mechanics.phase_field_fracture2d`): not established: "These cases stay silent"
- **Item** ([A crack that runs between two load factors](../packages/simcase/mechanics_phase_field_fracture2d.md#a-crack-that-runs-between-two-load-factors)): Check: P3 told where no crack runs 2 l in small steps; Threshold: none; First: 1 of 14; Second: 3 of 21; Third, the rule as it is: 5 of 17: **registered, not met**
  - **Cause:** "P3 names the wrong plates: in the five of the third sample two cracks join over a short ligament, and the peak was 7 to 67 % above the stored one, so the notice is right there."
  - **Next action:** "read P3b in its place"
  - **Impact:** Phase-field brittle fracture of a 2D component (`mechanics.phase_field_fracture2d`): not established: "P3 told where no crack runs 2 l in small steps"
- **Item** ([A crack that runs between two load factors](../packages/simcase/mechanics_phase_field_fracture2d.md#a-crack-that-runs-between-two-load-factors)): Check: D4 told with a bound although the true peak is within 1 % of the stored one; Threshold: ≤ 20 %; Measured: 8 of 36, 22 %: **registered, not met**
  - **Cause:** not documented
  - **Next action:** "solve again with load factors between the two that are named"
  - **Impact:** Phase-field brittle fracture of a 2D component (`mechanics.phase_field_fracture2d`): not established: "D4 told with a bound although the true peak is within 1 % of the stored one"

### [mechanics_phase_field_fracture3d.md](../packages/simcase/mechanics_phase_field_fracture3d.md)

- **Item** ([Validation](../packages/simcase/mechanics_phase_field_fracture3d.md#validation)): S6; Check: the cost estimate against the measured time per staggered iteration; Criterion: within a factor 3; Measured: the example (12,288 tetrahedra, volumetric–deviatoric) 1.9 to 2.2 times the estimate; the S4 slab (16,178, `"none"`) 1.7 to 2.6 times: met. The small meshes the other tests solve: 3,072 tetrahedra (the 0.1 mm mesh) 4.8 times in one step (2.8 over 12 steps; over the two steps of the default run, 3.60 times, above the factor 3: a recorded measurement, not the registered case), 768 tetrahedra 5.6 to 7.9 times, the 192-tetrahedron bar 25 times: **registered, not met** for these. Not a test case: the example with the spectral split, 8.3 times
  - **Cause:** "on a few thousand tetrahedra the time per iteration is set by the per-iteration work outside the linear solve, which the table does not measure, so the estimate there is too small"
  - **Next action:** not documented
  - **Impact:** Phase-field brittle fracture of a 3D component (`mechanics.phase_field_fracture3d`): not established: "within a factor 3"

### [mechanics_prestressed_harmonic3d.md](../packages/simcase/mechanics_prestressed_harmonic3d.md)

- **Item** ([Validation](../packages/simcase/mechanics_prestressed_harmonic3d.md#validation)): Check: PH5; Case: 0 Hz at 0.9 of the buckling load, a 200 mm cantilever, against the static deflection of K + K_σ solved in extended precision; Threshold: ≤ 1e-9; Measured: **not met**: 5.4e-10, 7.8e-10, 1.2e-9 and 1.7e-9 with four BLAS kernels
  - **Cause:** "So slender a bar so close to buckling is at the limit of double precision"
  - **Next action:** "After that result the test was given a 100 mm bar, where the difference is at most 1.7e-10 with the same four kernels."
  - **Impact:** Harmonic response of a 3D component under static load (`mechanics.prestressed_harmonic3d`): not established: "0 Hz at 0.9 of the buckling load, a 200 mm cantilever"

### [mechanics_shell.md](../packages/simcase/mechanics_shell.md)

- **Item** ([A shelf: the supports decide the answer](../packages/simcase/mechanics_shell.md#a-shelf-the-supports-decide-the-answer)): - **How far off a thick plate of one material is.** The limit of 0.5 and the bound of 10 % were set before measuring, and the bound is registered, not met: of 200 random plates below the limit, on four supported sides under a sine load, one was 16 % off exact 3D elasticity (thickness 0.486 of the span, Poisson's ratio 0.446). The other 199 were within 10 %. In an independent sample 3 of 299 plates below the limit were 10.6 to 11.5 % off in the deflection of the middle surface, all too soft (thickness 0.44 to 0.46 of the span, Poisson's ratio 0.42 to 0.49). From a thickness equal to the span on, all of 200 were 18 % or more off; between the two, 0.5 to 0.6 of the span, up to 13 %. On a thick plate it matters which surface you mean: at 0.4 to 0.5 of the span the underside was 7 to 38 % off. Solve a plate near the limit as a body, with `mechanics.elasticity3d`.
  - **Cause:** not documented
  - **Next action:** "Solve a plate near the limit as a body, with `mechanics.elasticity3d`."
  - **Impact:** Plates and shells (`mechanics.plate2d`, `mechanics.shell3d`): not established: "one was 16 % off exact 3D elasticity"
- **Item** ([Plates: estimated in every run](../packages/simcase/mechanics_shell.md#plates-estimated-in-every-run)): - **Registered criteria not met:** set before measuring: no miss above 5 %, at most 2 % false warnings, advised counts within 2 %. The first rule missed 1 of 66 plates with mixed supports, warned about 2 of 22 good ones and advised too little for 2 of 85. The rule was changed after seeing this, and once more after new plates (1 of 55 missed, 3 of 72 counts short); the numbers above are the last rule's on further new plates, where the advised count still fell short once. 29 plates whose reference had not settled were left out.
  - **Cause:** not documented
  - **Next action:** "A thicker plate with free edges deserves a second look with a finer mesh."
  - **Impact:** Plates and shells (`mechanics.plate2d`, `mechanics.shell3d`): not established: "the advised count still fell short once"
- **Item** ([Plates: estimated in every run](../packages/simcase/mechanics_shell.md#plates-estimated-in-every-run)): - **With temperatures:** the estimate is less sure, because the parts of the deflection from the load and from the temperature may cancel. Of 43 laminates with a temperature change or gradient that were more than 5 % off it missed 5 (by up to 13 %), it warned about 2 of 3 that were right within 1 %, and the advised count left 3 of 40 between 2.0 and 3.1 % off. The registered criteria were not met here. Solve such a plate again on twice the cells.
  - **Cause:** "the parts of the deflection from the load and from the temperature may cancel"
  - **Next action:** "Solve such a plate again on twice the cells."
  - **Impact:** Plates and shells (`mechanics.plate2d`, `mechanics.shell3d`): not established: "Of 43 laminates with a temperature change or gradient that were more than 5 % off it missed 5"
- **Item** ([Curved shells: solved again where the cells are long](../packages/simcase/mechanics_shell.md#curved-shells-solved-again-where-the-cells-are-long)): - **Registered, not met:** all above 10 % told (the one missed was a frequency 10.4 % too low, whose cells were shorter than the limit); advised counts never more than 10 % off (68 of 74 were within 5 %, two were 11 and 14 % off); at most 5 s or six times the run added in 95 % of the documents (89 % of the isotropic ones, 72 % with layers). An earlier rule missed 1 of 61 and named the wrong side for 3; it was changed after seeing that, and the numbers above are from new documents.
  - **Cause:** "the one missed was a frequency 10.4 % too low, whose cells were shorter than the limit"
  - **Next action:** not documented
  - **Impact:** Plates and shells (`mechanics.plate2d`, `mechanics.shell3d`): not established: "two were 11 and 14 % off"
- **Item** ([Pressure on a thick curved shell](../packages/simcase/mechanics_shell.md#pressure-on-a-thick-curved-shell)): - **Registered, not met:** within 10 % after the factor, which was then named for outer pressure too (one of those was 11 % off; that factor was taken out after an independent review); nobody told whose displacement and stress are both within 5 % (1 of 34 was).
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Plates and shells (`mechanics.plate2d`, `mechanics.shell3d`): not established: "one of those was 11 % off"
- **Item** ([A temperature that buckles](../packages/simcase/mechanics_shell.md#a-temperature-that-buckles)): Check: TB2 cost; Case: the same; Threshold: 3 times the static solve; Measured: 1.5 times in the middle where nothing is said, **more than 3 times in 108, up to 78 times (1.6 s) near buckling, and 6.2 s at the most: registered, not met**
  - **Cause:** "a second mesh of at least four times the cells is solved"
  - **Next action:** not documented
  - **Impact:** Plates and shells (`mechanics.plate2d`, `mechanics.shell3d`): not established: "TB2 cost"
- **Item** ([The stress under a point force](../packages/simcase/mechanics_shell.md#the-stress-under-a-point-force)): - **Registered, not met:** the named step within 20 % of the measured one for 80 % of those told. It was 32 of 42: where another place has the largest stress at first, less is added. An earlier rule missed 7 of 45, whose largest stress was elsewhere on the first grid; it was changed after that. Of 40 new shells with a force along the surface the stress grew in 38, and all of them were told, and "about doubles" was right (1.6 to 2.2 times) for 28 of 35, just the 80 % registered (27 of 34 before an error in the cells' size was mended): a part of the force across the surface or a pressure beside it makes it less.
  - **Cause:** "where another place has the largest stress at first, less is added"
  - **Next action:** not documented
  - **Impact:** Plates and shells (`mechanics.plate2d`, `mechanics.shell3d`): not established: "It was 32 of 42"
- **Item** ([The stress at a side or a corner](../packages/simcase/mechanics_shell.md#the-stress-at-a-side-or-a-corner)): - **Registered, not met:** every layered document more than 10 % off is told, and at most 5 % of those within 3 %. 9 of 385 were missed, by 11 to 106 %: 6 at corners whose growth does not show on the document's grid and 3 at sides, one of them of a cylinder panel with 8 cells across. 5 of 45 that were right were told, and 4 of 21 of one material.
  - **Cause:** "6 at corners whose growth does not show on the document's grid and 3 at sides, one of them of a cylinder panel with 8 cells across"
  - **Next action:** not documented
  - **Impact:** Plates and shells (`mechanics.plate2d`, `mechanics.shell3d`): not established: "9 of 385 were missed, by 11 to 106 %"
- **Item** ([Validation](../packages/simcase/mechanics_shell.md#validation)): D3; Check: T1 and T2 of [the table](../packages/simcase/mechanics_shell.md#the-plates-grid), alternating; Criterion: 5e-3 at 64 cells, order ≥ 1.8; Measured: 3.3e-4 and 2.0e-3; T1 1.94 to 2.00; T2 1.89 and 1.95 from 16 cells on. **Registered, not met: order 1.75 for T2 from 8 to 16 cells.** The coarsest grid is not in the asymptotic range yet: the order rises with each refinement, and the default grid does the same (1.80, 1.91, 1.95)
  - **Cause:** "The coarsest grid is not in the asymptotic range yet"
  - **Next action:** not documented
  - **Impact:** Plates and shells (`mechanics.plate2d`, `mechanics.shell3d`): not established: "order 1.75 for T2 from 8 to 16 cells"

### [mechanics_thermoelastic3d.md](../packages/simcase/mechanics_thermoelastic3d.md)

- **Item** ([Temperature check](../packages/simcase/mechanics_thermoelastic3d.md#temperature-check)): - The time limit of 1.5 times the run is registered, not met: 1 run of 200, measured under load, took 2.2 times.
  - **Cause:** "measured under load"
  - **Next action:** not documented
  - **Impact:** Steady heat, then thermal stress, on a 3D component (`mechanics.thermoelastic3d`): not established: "The time limit of 1.5 times the run is registered, not met"
- **Item** ([Ten-node tetrahedra (element_order 2)](../packages/simcase/mechanics_thermoelastic3d.md#ten-node-tetrahedra-element_order-2)): Check: ; Gate: slope e_σ ≥ 1.7; Measured: L1 2.08 (extrude), **1.54 (meshloom, not met)**; L3 2.08, 2.35
  - **Cause:** "The meshloom route does not halve its tetrahedra between the sizes (1,646 to 10,872 dofs at P2 for L1 over the five), so its slopes rest on an irregular ladder"
  - **Next action:** "TQ9 to TQ11 repeat the checks without that mismatch and do not replace the rows above."
  - **Impact:** Steady heat, then thermal stress, on a 3D component (`mechanics.thermoelastic3d`): not established: "slope e_σ ≥ 1.7"
- **Item** ([Ten-node tetrahedra (element_order 2)](../packages/simcase/mechanics_thermoelastic3d.md#ten-node-tetrahedra-element_order-2)): Check: ; Gate: e_u(0.25 mm) ≤ 1e-3; Measured: L1 1.4e-5, 2.2e-5; **L3 1.49e-3, 2.05e-3 (not met)**
  - **Cause:** "In L3 the stiff copper and silicon sit on a soft middle layer"
  - **Next action:** "TQ9 to TQ11 repeat the checks without that mismatch and do not replace the rows above."
  - **Impact:** Steady heat, then thermal stress, on a 3D component (`mechanics.thermoelastic3d`): not established: "e_u(0.25 mm) ≤ 1e-3"
- **Item** ([Ten-node tetrahedra (element_order 2)](../packages/simcase/mechanics_thermoelastic3d.md#ten-node-tetrahedra-element_order-2)): Check: ; Gate: slope e_u ≥ 2.5; Measured: L1 2.91, **2.26 (meshloom, not met)**; L3 2.94, 2.76
  - **Cause:** "The meshloom route does not halve its tetrahedra between the sizes (1,646 to 10,872 dofs at P2 for L1 over the five), so its slopes rest on an irregular ladder"
  - **Next action:** "TQ9 to TQ11 repeat the checks without that mismatch and do not replace the rows above."
  - **Impact:** Steady heat, then thermal stress, on a 3D component (`mechanics.thermoelastic3d`): not established: "slope e_u ≥ 2.5"
- **Item** ([Ten-node tetrahedra (element_order 2)](../packages/simcase/mechanics_thermoelastic3d.md#ten-node-tetrahedra-element_order-2)): Check: TQ2 and TQ3, P1; Gate: slope e_σ ≥ 0.8; Measured: L1 0.97, **0.72 (meshloom, not met)**; L3 **0.75 (extrude, not met)**, 0.98
  - **Cause:** "a 1 mm layer has two elements at both 0.7 and 0.5 mm, so e_σ rises between those levels"
  - **Next action:** "TQ9 to TQ11 repeat the checks without that mismatch and do not replace the rows above."
  - **Impact:** Steady heat, then thermal stress, on a 3D component (`mechanics.thermoelastic3d`): not established: "slope e_σ ≥ 0.8"
- **Item** ([Ten-node tetrahedra (element_order 2)](../packages/simcase/mechanics_thermoelastic3d.md#ten-node-tetrahedra-element_order-2)): Check: ; Gate: slope e_u ≥ 1.7; Measured: L1 2.02, **1.62 (meshloom, not met)**; L3 1.78, 1.84
  - **Cause:** "The meshloom route does not halve its tetrahedra between the sizes (1,646 to 10,872 dofs at P2 for L1 over the five), so its slopes rest on an irregular ladder"
  - **Next action:** "TQ9 to TQ11 repeat the checks without that mismatch and do not replace the rows above."
  - **Impact:** Steady heat, then thermal stress, on a 3D component (`mechanics.thermoelastic3d`): not established: "slope e_u ≥ 1.7"
- **Item** ([Ten-node tetrahedra (element_order 2)](../packages/simcase/mechanics_thermoelastic3d.md#ten-node-tetrahedra-element_order-2)): Check: TQ9, registered 2026-12-23 before its runs: L1 on meshloom at 0.85, 0.6, 0.42, 0.3 and 0.21 mm, slopes against the mean tetrahedron size (cube root of the mean volume); Gate: P1 e_σ ≥ 0.8, e_u ≥ 1.7; P2 e_σ ≥ 1.7, e_u ≥ 2.5; Measured: P1 0.95, **1.65 (e_u, not met)**; P2 1.82, 2.56
  - **Cause:** "it is the largest nodal error on irregular meshes, and why it falls short was not isolated"
  - **Next action:** not documented
  - **Impact:** Steady heat, then thermal stress, on a 3D component (`mechanics.thermoelastic3d`): not established: "P1 e_σ ≥ 0.8, e_u ≥ 1.7"
- **Item** ([Buckling of a thin part](../packages/simcase/mechanics_thermoelastic3d.md#buckling-of-a-thin-part)): Check: TW3 cost where nothing is thin; Case: blocks and a strip 3 mm thick; Threshold: no second solve; 2 % of the run; Measured: no second solve; 0.2 to 0.4 % at `element_order` 2, **2.0 to 7.3 % (4 to 200 ms) with linear tetrahedra: registered, not met**
  - **Cause:** "follows a ray inwards from every outer face, which takes milliseconds"
  - **Next action:** not documented
  - **Impact:** Steady heat, then thermal stress, on a 3D component (`mechanics.thermoelastic3d`): not established: "TW3 cost where nothing is thin"

### [mechanics_transient_thermoelastic3d.md](../packages/simcase/mechanics_transient_thermoelastic3d.md)

- **Item** ([Validation](../packages/simcase/mechanics_transient_thermoelastic3d.md#validation)): Check: TT2: dt τ/20 … τ/160 at 0.2τ, extrude route; Gate: slope of e_T ≥ 0.8; slope of e_σ ≥ 0.8; Measured: e_T 0.96; **e_σ 0.26, registered, not met**
  - **Cause:** "At h = 0.25 mm the spatial error of linear tetrahedra (3.0e-2 at τ) is larger than the time error, so the slope measured against the closed form flattens."
  - **Next action:** not documented
  - **Impact:** Transient heat, then thermal stress at every time, on a 3D component (`mechanics.transient_thermoelastic3d`): not established: "TT2: dt τ/20 … τ/160 at 0.2τ, extrude route; Gate: slope of e_T ≥ 0.8; slope of e_σ ≥ 0.8"
- **Item** ([Validation](../packages/simcase/mechanics_transient_thermoelastic3d.md#validation)): Check: TT4: scikit-fem 12.0.2 P1 with its own backward Euler, then elasticity at every time, same mesh (card 1, case T); Gate: T, u, σ, reactions per time ≤ 1e-9; Measured: case T ≤ 1.1e-13; **card 1 1.0, registered, not met** (see below); post hoc ≤ 6.0e-13
  - **Cause:** "There the run's temperature rise is exactly 0 (the solve works on the rise), while scikit-fem's is 2e-12 K of rounding (it solves for the absolute 300 K), so those four times give 1.0."
  - **Next action:** "After that result a run-wide normalisation was added, by the largest reference value over all times (post hoc, gate 1e-9)."
  - **Impact:** Transient heat, then thermal stress at every time, on a 3D component (`mechanics.transient_thermoelastic3d`): not established: "TT4: scikit-fem 12.0.2 P1 with its own backward Euler, then elasticity at every time, same mesh (card 1, case T); Gate: T, u, σ, reactions per time ≤ 1e-9"

### [mesh_check.md](../packages/simcase/mesh_check.md)

- **Item** ([Validation](../packages/simcase/mesh_check.md#validation)): ; Gate: fillets of 1 and 3 mm: `elsewhere`; Result: as arcs 2 of 2. **As 24 straight sides, as registered, not met**: `at_point`, since the amendment lists every such corner
  - **Cause:** "since the amendment lists every such corner"
  - **Next action:** not documented
  - **Impact:** Is the mesh fine enough? Heat and elasticity documents (`results.mesh_check`): not established: "Gate: fillets of 1 and 3 mm: `elsewhere`"
- **Item** ([Validation](../packages/simcase/mesh_check.md#validation)): 3D G3; Gate: of the pairs that change by at most 5 %, none has e > 15 % and at least 95 % have e < 10 %; Result: none; **registered, not met**: 29 of 31 (93.5 %), the largest e 12.0 %. As registered for this case, the changes are numbers only
  - **Cause:** "Both misses of G3 are heat at a 270° edge with one face held and one insulated (L = 1/3)"
  - **Next action:** not documented
  - **Impact:** Is the mesh fine enough? Heat and elasticity documents (`results.mesh_check`): not established: "of the pairs that change by at most 5 %, none has e > 15 % and at least 95 % have e < 10 %"
- **Item** ([Validation](../packages/simcase/mesh_check.md#validation)): 3D G6; Gate: ten whole documents get the rule written by hand; Result: **registered, not met**: 8 of 10. A thin L prism and a clamped bar are at the right line, but their peak grew too little: `at_point` for `unbounded`, so they too are not sent to a finer mesh
  - **Cause:** "their peak grew too little"
  - **Next action:** not documented
  - **Impact:** Is the mesh fine enough? Heat and elasticity documents (`results.mesh_check`): not established: "ten whole documents get the rule written by hand"

### [mesh_file.md](../packages/simcase/mesh_file.md)

- **Item** ([Checks](../packages/simcase/mesh_file.md#checks)): - **Units:** the same body written in m, mm and um: coordinates to 1e-12, results to 1e-9. *Not met* by `nodal_diameter_share` of the cyclic modes, which follows the mode shapes of an iterative solver: 6e-7.
  - **Cause:** "follows the mode shapes of an iterative solver"
  - **Next action:** not documented
  - **Impact:** A mesh file as the geometry of a document (`geometry.mesh_file`): not established: "coordinates to 1e-12, results to 1e-9"
- **Item** ([Checks](../packages/simcase/mesh_file.md#checks)): - **Damaged files:** 200 files of random bytes, 100 with a true beginning, 40 with 20 spoiled bytes and 20 cuts of a 1 MB file, per format: refused in at most 0.4 s. *Not met* by one cut of 20 in Abaqus, at 99 % of the file: the format has no end mark.
  - **Cause:** "the format has no end mark"
  - **Next action:** not documented
  - **Impact:** A mesh file as the geometry of a document (`geometry.mesh_file`): not established: "refused in at most 0.4 s"

### [mhd2d.md](../packages/simcase/mhd2d.md)

- **Item** ([Mesh the layers](../packages/simcase/mhd2d.md#mesh-the-layers)): - **Registered, not met: at most 5 % of the documents 5 to 10 % off were to be silent; 3 of 14 were.** In all three only the largest sheet current of a thin wall was 5.2 to 5.9 % off, at Hartmann numbers of 3 to 5, and the flow rate, the voltage and the walls' loss were within 2.6 %. Compare the largest `wall_sheet_current_density` with a run on half the cells.
  - **Cause:** "In all three only the largest sheet current of a thin wall was 5.2 to 5.9 % off"
  - **Next action:** "Compare the largest `wall_sheet_current_density` with a run on half the cells."
  - **Impact:** Liquid-metal documents (`flow.mhd_duct2d`, `flow.mhd2d`): not established: "at most 5 % of the documents 5 to 10 % off were to be silent"

### [mhd3d.md](../packages/simcase/mhd3d.md)

- **Item** ([The length of the duct](../packages/simcase/mhd3d.md#the-length-of-the-duct)): Gate: L2; Check: No warning at T ≤ 1 % and in the long ducts; Measured: **registered, not met**: one of 13 long ducts warns, 5:1 and 1.2 m long, whose T is 0.6 %; Limit: none
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Liquid-metal duct in 3D (`flow.mhd3d`): not established: "No warning at T ≤ 1 % and in the long ducts"
- **Item** ([The length of the duct](../packages/simcase/mhd3d.md#the-length-of-the-duct)): Gate: L3; Check: A warned duct with the length it was told to add: quiet and T; Measured: ≤ 3.0 % for 17 ducts; **registered, not met** in two: 7.3 % (5:1), 16 % (reversed flow with inertia, whose 3D part is nearly 0: 0.14 % of the total); Limit: 5 %
  - **Cause:** "The 5:1 duct of L3 missed currents behind the magnet."
  - **Next action:** "The second condition of the warning is the answer to it"
  - **Impact:** Liquid-metal duct in 3D (`flow.mhd3d`): not established: "A warned duct with the length it was told to add: quiet and T"
- **Item** ([The length of the duct](../packages/simcase/mhd3d.md#the-length-of-the-duct)): Gate: L4; Check: The part said to lie beyond the planes over what was missing, at T ≥ 5 %; Measured: 0.9 to 3.3; **registered, not met** in the two cases of L3: 0.2, and 0.5 to 58; Limit: 0.7 to 4
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Liquid-metal duct in 3D (`flow.mhd3d`): not established: "The part said to lie beyond the planes over what was missing, at T ≥ 5 %"
- **Item** ([The length of the duct](../packages/simcase/mhd3d.md#the-length-of-the-duct)): Gate: L5; Check: A short duct in a uniform field gives no warning; Measured: **registered, not met** with inertia; the warning is now given for a magnet's end only; Limit: none
  - **Cause:** not documented
  - **Next action:** "the warning is now given for a magnet's end only"
  - **Impact:** Liquid-metal duct in 3D (`flow.mhd3d`): not established: "A short duct in a uniform field gives no warning"
- **Item** ([The length of the duct](../packages/simcase/mhd3d.md#the-length-of-the-duct)): Gate: L7; Check: Total and developed pressure drop of a document as before the change; Measured: the total in every bit; **registered, not met** for the developed part, which moved by less than 1e-8 with a correction, see below; Limit: equal
  - **Cause:** "its integral used 24 points over the whole length and missed the magnet's end"
  - **Next action:** "It is corrected, to 1e-6."
  - **Impact:** Liquid-metal duct in 3D (`flow.mhd3d`): not established: "Total and developed pressure drop of a document as before the change"

### [mhd_duct_heat2d.md](../packages/simcase/mhd_duct_heat2d.md)

- **Item** ([Validation](../packages/simcase/mhd_duct_heat2d.md#validation)): Gate: K3b; Check: The same counting `W-MHD-ENTRY-MESH` alone, as first registered: **registered, not met**; Measured: 1; Limit: 0
  - **Cause:** "a coarse mesh spoils the flow first, and then the layer warning of the flow comes"
  - **Next action:** not documented
  - **Impact:** Heat in liquid-metal ducts (`thermal.mhd_duct2d`): not established: "The same counting `W-MHD-ENTRY-MESH` alone"

### [moisture3d.md](../packages/simcase/moisture3d.md)

- **Item** ([The warnings of an unresolved exposure](../packages/simcase/moisture3d.md#the-warnings-of-an-unresolved-exposure)): Criterion: at most 10 % warnings where the error is below 2 %; Measured: **registered, not met**: 51 of 250 (20.4 %); below 1 %, 25 of 171
  - **Cause:** "In 35 of the 51 needless warnings both the mesh and the steps were too coarse and their errors offset each other"
  - **Next action:** not documented
  - **Impact:** Moisture and swelling stress on a 3D component (`moisture.transient3d`, `mechanics.hygrothermal3d`): not established: "at most 10 % warnings where the error is below 2 %"
- **Item** ([The warnings of an unresolved exposure](../packages/simcase/moisture3d.md#the-warnings-of-an-unresolved-exposure)): Criterion: the named element size, with 100 steps, gives at most 5 %; Measured: first **registered, not met**: 4 of 55 were 13 to 47 % off (two layers). The size then took the least diffusive region that matters; on 60 new documents all 50 that could be meshed were within 3.5 %
  - **Cause:** "13 to 47 % off (two layers)"
  - **Next action:** "The size then took the least diffusive region that matters"
  - **Impact:** Moisture and swelling stress on a 3D component (`moisture.transient3d`, `mechanics.hygrothermal3d`): not established: "4 of 55 were 13 to 47 % off (two layers)"
- **Item** ([The warnings of an unresolved exposure](../packages/simcase/moisture3d.md#the-warnings-of-an-unresolved-exposure)): Criterion: no new warning on this page's example; Measured: **registered, not met**: with its 0.25 mm elements the uptake was 7 % too high at 24 h; it now has 0.125 mm
  - **Cause:** "with its 0.25 mm elements the uptake was 7 % too high at 24 h"
  - **Next action:** "it now has 0.125 mm"
  - **Impact:** Moisture and swelling stress on a 3D component (`moisture.transient3d`, `mechanics.hygrothermal3d`): not established: "no new warning on this page's example"

### [multiphysics_document.md](../packages/simcase/multiphysics_document.md)

- **Item** ([Checks](../packages/simcase/multiphysics_document.md#checks)): Check: TF13 two materials in series, one constant, against a one-dimensional integration: temperature; Threshold: ≤ 1e-3; last order ≥ 1.8; Measured: 1.4e-3, 2.7e-4, 8.1e-5; orders 2.33, 1.73: **registered, not met: 1.73 < 1.8** (not asserted; the error is within its threshold)
  - **Cause:** "Its largest error is on the plane where the two materials meet."
  - **Next action:** not documented
  - **Impact:** Multiphysics documents: several physics on one geometry, and couplings: not established: "last order ≥ 1.8"
- **Item** ([A part that a fluid cools](../packages/simcase/multiphysics_document.md#a-part-that-a-fluid-cools)): Check: H3 stress, extrude; Case: a plate with a linear temperature (400 K below, 397.1 K above) on five rollers against σ_xx = σ_yy = −Eαθ(z)/(1 − ν); root mean square over the volume at 1, 0.5 and 0.25 mm; Threshold: order ≥ 0.9 on the last pair; Measured: 1.10e-2, 6.5e-3, 3.5e-3 (**0.88: registered, not met**)
  - **Cause:** "the mesh, not the coupling"
  - **Next action:** "its next pair (0.125 mm, run afterwards) has order 0.95"
  - **Impact:** Multiphysics documents: several physics on one geometry, and couplings: not established: "H3 stress, extrude"
- **Item** ([The force of the fluid on the part](../packages/simcase/multiphysics_document.md#the-force-of-the-fluid-on-the-part)): Check: P4 a thin strip, its order; Case: clamped ends, length / thickness 10, 2 bar, at 0.2, 0.1 and 0.05 mm (0.562, 0.817 and 0.928 of beam theory); Threshold: order ≥ 1.5 on the last pair; Measured: **1.20: registered, not met**
  - **Cause:** "the mesh, not the force"
  - **Next action:** "order 1.61 on the next pair (0.025 mm, run afterwards: 0.964 of beam theory)"
  - **Impact:** Multiphysics documents: several physics on one geometry, and couplings: not established: "P4 a thin strip, its order"
- **Item** ([A cooled part in 2D](../packages/simcase/multiphysics_document.md#a-cooled-part-in-2d)): Check: T3 stress; Case: the same, root mean square over the area; Threshold: order ≥ 0.9 on the last pair; Measured: 3.33e-3, 1.70e-3, 9.2e-4 (**0.88: registered, not met**); 4.54e-3, 2.15e-3, 1.16e-3 (**0.89**)
  - **Cause:** "the mesh. The order rises on the next pairs"
  - **Next action:** not documented
  - **Impact:** Multiphysics documents: several physics on one geometry, and couplings: not established: "T3 stress"
- **Item** ([A cooled part in 2D](../packages/simcase/multiphysics_document.md#a-cooled-part-in-2d)): Check: T4 a bent strip, its error; Case: the same at 0.0625 mm; Threshold: 2 %; Measured: **9.0 %; 8.6 %: registered, not met**
  - **Cause:** "the registered 2 % was too tight for linear triangles"
  - **Next action:** not documented
  - **Impact:** Multiphysics documents: several physics on one geometry, and couplings: not established: "T4 a bent strip, its error"
- **Item** ([A cooled part in 2D](../packages/simcase/multiphysics_document.md#a-cooled-part-in-2d)): Check: T9 the same part in 3D; Case: water drawn along by a moving lid over a heated block that fills the floor (this flow is exact in both), against the 3D chain of the same shape 0.25 mm deep: rollers on both faces for plane strain, one face free for plane stress; 0.25 and 0.125 mm; Threshold: mean rise and side reaction within 1 % at 0.125 mm in plane strain, 2 % in plane stress, and closer than at 0.25 mm; Measured: **4.2 %, in both: registered, not met**; closer than at 0.25 mm (5.1 %)
  - **Cause:** "the heated plate reaches the edge where the water enters at 300 K"
  - **Next action:** "Start the heated part behind the inlet"
  - **Impact:** Multiphysics documents: several physics on one geometry, and couplings: not established: "T9 the same part in 3D"
- **Item** ([A cooled part in 2D](../packages/simcase/multiphysics_document.md#a-cooled-part-in-2d)): Check: T10 the mesh, with a real flow; Case: the heated plate held along x at 0.25, 0.125 and 0.0625 mm, plane stress: the reaction on the outlet side; Threshold: successive differences shrink by ≥ 2; Measured: −93.98, −88.59, −85.74 kN/m (**1.88: registered, not met**)
  - **Cause:** "the heated plate reaches the edge where the water enters at 300 K"
  - **Next action:** "Start the heated part behind the inlet"
  - **Impact:** Multiphysics documents: several physics on one geometry, and couplings: not established: "T10 the mesh, with a real flow"
- **Item** ([A part that a current heats and a fluid cools](../packages/simcase/multiphysics_document.md#a-part-that-a-current-heats-and-a-fluid-cools)): Check: J4 the heat the air takes away; Case: the busbar at its 0.5 mm with 0.2, 0.5 and 1 m/s: generated heat − net enthalpy outflow − heat through outer faces; Threshold: 1e-3 of the heat; Measured: 1.9e-3, 4.2e-3, 6.9e-3 (**registered, not met**)
  - **Cause:** "the mesh of the flow, not the coupling"
  - **Next action:** not documented
  - **Impact:** Multiphysics documents: several physics on one geometry, and couplings: not established: "J4 the heat the air takes away"
- **Item** ([A part that a current heats and a fluid cools](../packages/simcase/multiphysics_document.md#a-part-that-a-current-heats-and-a-fluid-cools)): Check: J4 the outlet, 1 m/s; Case: the busbar at its 0.5 mm: mixing-cup rise over P/(ρcQ), Q the inlet speed times the section; Threshold: 5 %; Measured: +5.4 % (**registered, not met**)
  - **Cause:** "the mesh of the flow, not the coupling"
  - **Next action:** not documented
  - **Impact:** Multiphysics documents: several physics on one geometry, and couplings: not established: "J4 the outlet, 1 m/s"
- **Item** ([A part that a current heats and a fluid cools](../packages/simcase/multiphysics_document.md#a-part-that-a-current-heats-and-a-fluid-cools)): Check: J5 a neck, mean rise (slow); Case: two blocks joined by a neck half as wide, 6 × 4 × 1 mm, under water at 10 mm/s; 0.8, 0.4 and 0.2 mm (no independent value); Threshold: successive differences shrink by ≥ 2; Measured: 1.495, 1.457, 1.366 K (ratio 0.41: **registered, not met**)
  - **Cause:** "the heat into the moving water, not the current"
  - **Next action:** "judge such a result with a second mesh"
  - **Impact:** Multiphysics documents: several physics on one geometry, and couplings: not established: "J5 a neck, mean rise (slow)"
- **Item** ([A part that a current heats and a fluid cools](../packages/simcase/multiphysics_document.md#a-part-that-a-current-heats-and-a-fluid-cools)): Check: J5 a neck, push on the wall (slow); Case: two blocks joined by a neck half as wide, 6 × 4 × 1 mm, under water at 10 mm/s; 0.8, 0.4 and 0.2 mm (no independent value); Threshold: successive differences shrink by ≥ 2; Measured: 7.453, 7.080, 6.560 N (ratio 0.72: **registered, not met**)
  - **Cause:** "the heat into the moving water, not the current"
  - **Next action:** "judge such a result with a second mesh"
  - **Impact:** Multiphysics documents: several physics on one geometry, and couplings: not established: "J5 a neck, push on the wall (slow)"
- **Item** ([A cooled conductor whose conductivity follows the temperature](../packages/simcase/multiphysics_document.md#a-cooled-conductor-whose-conductivity-follows-the-temperature)): Check: K2 a bar, highest rise; Case: the same bar: how the error of the highest rise falls from 1 to 0.5 mm; Threshold: order ≥ 1.5; Measured: 1.01; 1.27 (**registered, not met**)
  - **Cause:** "the coarse meshes are better than their size"
  - **Next action:** not documented
  - **Impact:** Multiphysics documents: several physics on one geometry, and couplings: not established: "K2 a bar, highest rise"
- **Item** ([A cooled conductor whose conductivity follows the temperature](../packages/simcase/multiphysics_document.md#a-cooled-conductor-whose-conductivity-follows-the-temperature)): Check: K4 the heat the air takes away; Case: the busbar at 1.5 mV and 0.5 mm with 0.2, 0.5 and 1 m/s: generated heat − net enthalpy outflow − heat through outer faces; Threshold: 1e-3 of the heat; Measured: 1.9e-3, 4.2e-3, 6.9e-3 (**registered, not met**)
  - **Cause:** "the mesh of the flow, not the loop"
  - **Next action:** "Refine the mesh beside the wall, and compare two meshes."
  - **Impact:** Multiphysics documents: several physics on one geometry, and couplings: not established: "K4 the heat the air takes away"
- **Item** ([A cooled conductor whose conductivity follows the temperature](../packages/simcase/multiphysics_document.md#a-cooled-conductor-whose-conductivity-follows-the-temperature)): Check: K5 moving water, the mean rise; Case: the same plate at 0.5, 0.35 and 0.25 mm against 18.87 K of the finite volumes; Threshold: 5e-2 at 0.25 mm; Measured: 22.89, 21.36, 20.67 K, 9.6e-2 (**registered, not met**)
  - **Cause:** "the mesh of the flow, not the loop"
  - **Next action:** "Refine the mesh beside the wall, and compare two meshes."
  - **Impact:** Multiphysics documents: several physics on one geometry, and couplings: not established: "K5 moving water, the mean rise"
- **Item** ([A cooled conductor whose conductivity follows the temperature](../packages/simcase/multiphysics_document.md#a-cooled-conductor-whose-conductivity-follows-the-temperature)): Check: K6 the end, mesh by mesh; Case: the same bar at 2, 1 and 0.5 mm; Threshold: each end nearer to V\* than the one before; Measured: between 0.9953 and 0.9963, 0.9944 and 0.9963, 0.9953 and 0.9972 of V\*: not shown (**registered, not met**)
  - **Cause:** "at V\* this conductivity has no limit in the middle of the bar, and elements lose such a peak first"
  - **Next action:** not documented
  - **Impact:** Multiphysics documents: several physics on one geometry, and couplings: not established: "K6 the end, mesh by mesh"
- **Item** ([A cooled conductor whose conductivity follows the temperature](../packages/simcase/multiphysics_document.md#a-cooled-conductor-whose-conductivity-follows-the-temperature)): Check: K6 the warning; Case: the same bar at 0.9 V\* and at 0.998 of the mesh's own end, at 2 and 1 mm; Threshold: none; `W-THERMAL-RUNAWAY`; Measured: none; none (**registered, not met**): it comes at 0.994 V\*, 0.2 % below the mesh's own end
  - **Cause:** "was fixed from the closed form, in which it is 0.5 % below the end"
  - **Next action:** "Do not take a run without this warning as far from the end."
  - **Impact:** Multiphysics documents: several physics on one geometry, and couplings: not established: "K6 the warning"
- **Item** ([A cooled conductor whose conductivity follows the temperature](../packages/simcase/multiphysics_document.md#a-cooled-conductor-whose-conductivity-follows-the-temperature)): Check: K14 a neck, mean rise (slow); Case: the neck of J5 at 5 mV, α = 0.004, at 0.8, 0.4 and 0.2 mm (no independent value); Threshold: successive differences shrink by ≥ 2; Measured: 1.631, 1.594, 1.510 K (ratio 0.43: **registered, not met**)
  - **Cause:** "the mesh of the flow, not the loop"
  - **Next action:** "Refine the mesh beside the wall, and compare two meshes."
  - **Impact:** Multiphysics documents: several physics on one geometry, and couplings: not established: "K14 a neck, mean rise (slow)"

### [piezoelectric_static3d.md](../packages/simcase/piezoelectric_static3d.md)

- **Item** ([Validation](../packages/simcase/piezoelectric_static3d.md#validation)): Row: E2d; Check: a bimorph as wide as it is thick, 20 thicknesses long, within 3 % of the beam formula below; Result: **registered, not met**: 0.90; 0.996 where the formula's even field holds
  - **Cause:** "the formula takes the field as even through each layer"
  - **Next action:** not documented
  - **Impact:** Static piezoelectricity of a supported 3D component (`piezoelectric.static3d`): not established: "within 3 % of the beam formula below"

### [porous2d.md](../packages/simcase/porous2d.md)

- **Item** ([Wrong answers without a warning (2026-12-24)](../packages/simcase/porous2d.md#wrong-answers-without-a-warning-2026-12-24)): Criterion: at most 5 % of the documents within 1 % warn of long steps; 354 new documents: one and two layers, Darcy flow with gravity, flux and source, Biot columns, two-layer Biot, strip footings: **registered, not met**: 11 of 64. The estimate is too large at the first instant after a sudden change and where a boundary value turns
  - **Cause:** "The estimate is too large at the first instant after a sudden change and where a boundary value turns"
  - **Next action:** not documented
  - **Impact:** 2D porous media: Darcy flow and Biot consolidation (`flow.darcy2d`, `flow.darcy_transient2d`, `mechanics.poroelasticity2d`): not established: "at most 5 % of the documents within 1 % warn of long steps"
- **Item** ([Wrong answers without a warning (2026-12-24)](../packages/simcase/porous2d.md#wrong-answers-without-a-warning-2026-12-24)): Criterion: the named steps leave at most 5 %; 354 new documents: one and two layers, Darcy flow with gravity, flux and source, Biot columns, two-layer Biot, strip footings: **registered, not met**: 225 of 236. In the other 11 only the very first new instant is off, by 5 to 14 %; at the document's own times they are within 0.2 %
  - **Cause:** "only the very first new instant is off, by 5 to 14 %"
  - **Next action:** not documented
  - **Impact:** 2D porous media: Darcy flow and Biot consolidation (`flow.darcy2d`, `flow.darcy_transient2d`, `mechanics.poroelasticity2d`): not established: "the named steps leave at most 5 %"
- **Item** ([Wrong answers without a warning (2026-12-24)](../packages/simcase/porous2d.md#wrong-answers-without-a-warning-2026-12-24)): Criterion: the named first step leaves nothing more than 5 % outside; 354 new documents: one and two layers, Darcy flow with gravity, flux and source, Biot columns, two-layer Biot, strip footings: **registered, not met**: 51 of 52, one 8 %
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 2D porous media: Darcy flow and Biot consolidation (`flow.darcy2d`, `flow.darcy_transient2d`, `mechanics.poroelasticity2d`): not established: "the named first step leaves nothing more than 5 % outside"

### [published_problems.md](../packages/simcase/published_problems.md)

- **Item** ([Not met](../packages/simcase/published_problems.md#not-met)): Criterion, fixed before the run: M2: Nusselt number of the square duct within 3 % of 3.608; Measured: 4.198, +16.4 %, with a wall of 60 W/(m K); Verdict: **registered, not met**; *Post hoc*: 3.651, +1.2 %, with 15 W/(m K) on the fine mesh; 3.671, +1.7 %, before 2026-12-24
  - **Cause:** "The first document had a wall that conducted too well."
  - **Next action:** "No change of the software follows."
  - **Impact:** Published problems as documents: heat, flow, soils, fields, contact, impact and more: not established: "M2: Nusselt number of the square duct within 3 % of 3.608"
- **Item** ([Not met](../packages/simcase/published_problems.md#not-met)): Criterion, fixed before the run: M8: buckling of an L-shaped frame within 2 % of 1.088 N (pulled) and 0.680 N (pushed), Code_Aster V3.01.105 (SSLL105); Measured: refused, "no positive load factor"; 1.648 N; Verdict: **registered, not met**; *Post hoc*: 1.087 N and 0.680 N with the terms of bending and twisting moments
  - **Cause:** "The solver this was registered for left out the effect of bending moments, so it did not see a frame that buckles sideways and twists"
  - **Next action:** "The document `l_frame` is shipped and tested in both directions."
  - **Impact:** Published problems as documents: heat, flow, soils, fields, contact, impact and more: not established: "M8: buckling of an L-shaped frame within 2 %"
- **Item** ([Not met](../packages/simcase/published_problems.md#not-met)): Criterion, fixed before the run: M3: rms lift coefficient behind the square cylinder within 10 % of 0.153; Measured: 0.190, +24 %; Verdict: **registered, not met**; *Post hoc*: 0.188 on a finer mesh
  - **Cause:** "The reference value looks about 20 % low; ours holds."
  - **Next action:** "No change of the software follows, and the verdict stays."
  - **Impact:** Published problems as documents: heat, flow, soils, fields, contact, impact and more: not established: "M3: rms lift coefficient behind the square cylinder within 10 % of 0.153"
- **Item** ([Not met](../packages/simcase/published_problems.md#not-met)): Criterion, fixed before the run: N6: pressure between two cylinders at five places within 3 % of 9.351, 9.249, 8.937, 8.390, 7.558 MPa; Measured: +4.2, +4.5, +4.3, +4.8, +2.9 %; Verdict: **registered, not met**; *Post hoc*: +1.5, −0.1, +1.6, +1.7, +1.2 % with a finer mesh inside
  - **Cause:** "The registered meshes were too coarse inside the bodies."
  - **Next action:** "The shipped documents have 2048 sides and the finer inside, and no change of the software follows."
  - **Impact:** Published problems as documents: heat, flow, soils, fields, contact, impact and more: not established: "N6: pressure between two cylinders at five places within 3 %"
- **Item** ([Not met](../packages/simcase/published_problems.md#not-met)): Criterion, fixed before the run: N7: roller on a block, peak pressure within 3 % of 3585 MPa and half-width within 0.31 mm of 6.21 mm; Measured: 4028 MPa, +12.3 %; 5.82 mm; Verdict: **registered, not met**; *Post hoc*: 3634 MPa, +1.4 %; 5.97 mm with a finer mesh inside
  - **Cause:** "The registered meshes were too coarse inside the bodies."
  - **Next action:** "The shipped documents have 2048 sides and the finer inside, and no change of the software follows."
  - **Impact:** Published problems as documents: heat, flow, soils, fields, contact, impact and more: not established: "N7: roller on a block, peak pressure within 3 % of 3585 MPa"
- **Item** ([Not met](../packages/simcase/published_problems.md#not-met)): Criterion, fixed before the run: N9: elastic bar behind a cylinder, FSI1 of Turek and Hron, `fsi.steady2d`: displacements, drag and lift within 5, 3, 1.5 and 5 %; Measured: +3.5, −15.8, −3.4, −15.2 %, with the inlet moved 2.3 m upstream; Verdict: **registered, not met**; *Post hoc*: −0.2, +1.3, −0.01, +0.4 % with the parabola held where the benchmark holds it, through the Python interface, on a coarser mesh
  - **Cause:** "The registered document was not the benchmark."
  - **Next action:** "It has to wait until a document can prescribe a velocity profile."
  - **Impact:** Published problems as documents: heat, flow, soils, fields, contact, impact and more: not established: "N9: elastic bar behind a cylinder, FSI1 of Turek and Hron"
- **Item** ([Not met](../packages/simcase/published_problems.md#not-met)): Criterion, fixed before the run: Q5: excess pressure under a strip load within 0.04 of the table of VM260 at 26 places and times; Measured: 0.578 against 0.635, off by 0.057, at a depth of half the strip's half-width; every other value within 0.036; Verdict: **registered, not met**; *Post hoc*: the manual's second table gives 0.590 for that same place and time
  - **Cause:** "The manual prints the pressure twice, over depth and over time, and the two tables share one point: 0.635 in one, 0.590 in the other."
  - **Next action:** not documented
  - **Impact:** Published problems as documents: heat, flow, soils, fields, contact, impact and more: not established: "Q5: excess pressure under a strip load within 0.04 of the table of VM260"

### [richards2d.md](../packages/simcase/richards2d.md)

- **Item** ([Diagnostics](../packages/simcase/richards2d.md#diagnostics)): Criterion, registered first: at most 5 % of those 5 to 10 % off pass; Result: **registered, not met**: 5 of 66
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 2D variably saturated flow in soils (`flow.richards2d`): not established: "at most 5 % of those 5 to 10 % off pass"
- **Item** ([Diagnostics](../packages/simcase/richards2d.md#diagnostics)): Criterion, registered first: at most 10 % of those within 2 % are warned; Result: **registered, not met**: 42 of 155
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 2D variably saturated flow in soils (`flow.richards2d`): not established: "at most 10 % of those within 2 % are warned"
- **Item** ([Diagnostics](../packages/simcase/richards2d.md#diagnostics)): Criterion, registered first: the estimate is within a factor of 2 in 80 %, and of 3 in 95 %, of those more than 5 % off; Result: **registered, not met** for the first: 77 %; 96 %, met
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 2D variably saturated flow in soils (`flow.richards2d`): not established: "the estimate is within a factor of 2 in 80 %, and of 3 in 95 %, of those more than 5 % off"
- **Item** ([Diagnostics](../packages/simcase/richards2d.md#diagnostics)): Criterion: 5 to 10 % off: passed, at most 5 %; 198 columns whose head rises, jumps or falls on the way: **registered, not met**: 3 of 51; 126 with a water level on a side: 1 of 32: met
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 2D variably saturated flow in soils (`flow.richards2d`): not established: "5 to 10 % off: passed, at most 5 %"
- **Item** ([Diagnostics](../packages/simcase/richards2d.md#diagnostics)): Criterion: within 2 %: warned, at most 10 %; 198 columns whose head rises, jumps or falls on the way: **registered, not met**: 15 of 23; 126 with a water level on a side: **registered, not met**: 13 of 20
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 2D variably saturated flow in soils (`flow.richards2d`): not established: "within 2 %: warned, at most 10 %"
- **Item** ([Diagnostics](../packages/simcase/richards2d.md#diagnostics)): Criterion: more than 10 % off: passed without a warning; 146 crusts: **registered, not met**: 2 of 41; 99 of two layers: 0 of 4: met; 141 crusts of a third review: **registered, not met**: 3 of 36
  - **Cause:** "The share is read too small where the soil dries below the crust"
  - **Next action:** not documented
  - **Impact:** 2D variably saturated flow in soils (`flow.richards2d`): not established: "more than 10 % off: passed without a warning"
- **Item** ([Diagnostics](../packages/simcase/richards2d.md#diagnostics)): Criterion: 5 to 10 % off: passed, at most 5 %; 146 crusts: 1 of 25: met; 99 of two layers: **registered, not met**: 1 of 16; 141 crusts of a third review: **registered, not met**: 4 of 23
  - **Cause:** "The share is read too small where the soil dries below the crust"
  - **Next action:** not documented
  - **Impact:** 2D variably saturated flow in soils (`flow.richards2d`): not established: "5 to 10 % off: passed, at most 5 %"
- **Item** ([Diagnostics](../packages/simcase/richards2d.md#diagnostics)): Criterion: within 2 %: warned, at most 10 %; 146 crusts: **registered, not met**: 20 of 54; 99 of two layers: **registered, not met**: 12 of 64; 141 crusts of a third review: **registered, not met**: 7 of 43
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 2D variably saturated flow in soils (`flow.richards2d`): not established: "within 2 %: warned, at most 10 %"
- **Item** ([Diagnostics](../packages/simcase/richards2d.md#diagnostics)): Criterion: within a factor of 2 in 80 %, of 3 in 95 %, of those over 5 %; 146 crusts: **registered, not met**: 74 and 89 %; 99 of two layers: 80 %: met; **registered, not met** for the second: 90 %; 141 crusts of a third review: not judged
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 2D variably saturated flow in soils (`flow.richards2d`): not established: "of 3 in 95 %"
- **Item** ([Diagnostics](../packages/simcase/richards2d.md#diagnostics)): - Loam from −3 m is warned at 5 and 10 cells (+34, +19 %) and silent from 20 cells. At 20 cells it is +11.3 % off with a change of 4.5 %: **registered, not met**. Loam converges at an order near 0.7 there, so the change is only about 0.4 of the error.
  - **Cause:** "Loam converges at an order near 0.7 there"
  - **Next action:** not documented
  - **Impact:** 2D variably saturated flow in soils (`flow.richards2d`): not established: "At 20 cells it is +11.3 % off with a change of 4.5 %"
- **Item** ([Atmospheric boundary and water level (AK1–AK9)](../packages/simcase/richards2d.md#atmospheric-boundary-and-water-level-ak1ak9)): Gate: AK17; Cases: C1–C10: the storm, 20 mm/h for 13 h on daily and hourly steps, 30 mm/h for 30 min and two 10 min bursts in 6 h steps, 14 mm/h on the 45° hill, a forced 50 mm/h pulse, sand over loam, loam over clay loam, and (addendum 1, the rule edge by edge) one rain name over loam and clay loam side by side on 0.05 m elements (on 0.1 m its 6 min reference stalls in the engine); Criteria: (a) each case whose runoff differs from 6 min steps by more than 1 % of the rain (or whose ponding warning differs) is warned; (b) the hourly case is silent; Measured: (b) holds (error 0.33 %). (a) holds on C1, C2, C7 and C10 (errors 53 %, 40 %, the ponding warning, 12 %; C10 was silent under the largest `K_s` of the name); **registered, not met** on C6 and C9: errors 14.5 % and 15.4 %, silent (a body that fills during the step takes less than `K_s`, which no table part hides; C9 was predicted). C4 and C5 are warned with no runoff even on fine steps (the early infiltration capacity is above `K_s`)
  - **Cause:** "a body that fills during the step takes less than `K_s`, which no table part hides"
  - **Next action:** not documented
  - **Impact:** 2D variably saturated flow in soils (`flow.richards2d`): not established: "errors 14.5 % and 15.4 %, silent"

### [semiconductor2d.md](../packages/simcase/semiconductor2d.md)

- **Item** ([Validation](../packages/simcase/semiconductor2d.md#validation)): Check: S5; Case: the same: bottom-row x against the record's; Threshold: ≤ 1 ulp; Measured: **2 ulp: registered, not met.** 303 of 601 differ
  - **Cause:** "The record's 49 µm layer end is 4.9000000000000005e-05 m, 1 ulp above the nearest double, so the equal spacings inside the first layers round differently."
  - **Next action:** not documented
  - **Impact:** 2D semiconductor devices (`semiconductor.steady2d`): not established: "bottom-row x against the record's"
- **Item** ([Limitations](../packages/simcase/semiconductor2d.md#limitations)): - **No mesh-size setting.** The 50,000-node limit is fixed. A `max_nodes` setting (registered with a default of 50,000): registered, not met.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** 2D semiconductor devices (`semiconductor.steady2d`): not established: "A `max_nodes` setting"

### [species_transport2d.md](../packages/simcase/species_transport2d.md)

- **Item** ([Results](../packages/simcase/species_transport2d.md#results)): In 396 random documents compared with steps 32 times shorter, it named all 242 that were more than 5 % off, and `"adaptive"` brought 62 of the 63 that were run again within 1 %, all without the warning. It also spoke up for 5 of the 72 documents within 1 % (6.9 %, errors 0.5 to 0.9 %), where the criterion was at most 5 %: registered, not met. The step estimates are added without their signs, so the sum can be larger than the error.
  - **Cause:** "The step estimates are added without their signs, so the sum can be larger than the error."
  - **Next action:** not documented
  - **Impact:** Species transport documents (`species.transport2d`): not established: "5 of the 72 documents within 1 %"
- **Item** ([Validation](../packages/simcase/species_transport2d.md#validation)): Id: L1i; Case: The creeping-flow inertia of a `flow.stokes2d` block: its cost; Gate: added time below 1 % of the run; Measured: 415 ms of 10.3 s (4.0 %; about 290 ms of 11.5 s, 2.5 %, after the numbering below): **registered, not met**. Shipped all the same, a departure from the registration's "not met, not shipped": the check costs 0.05 to 0.4 s a run, and without it a Stokes block returns outflows up to 32 % off with no word. The P2 numbering is read from the solve's edges instead of being built again (the same integers)
  - **Cause:** "415 ms of 10.3 s (4.0 %; about 290 ms of 11.5 s, 2.5 %, after the numbering below)"
  - **Next action:** not documented
  - **Impact:** Species transport documents (`species.transport2d`): not established: "added time below 1 % of the run"
- **Item** ([The mesh warnings (2026-12-24)](../packages/simcase/species_transport2d.md#the-mesh-warnings-2026-12-24)): Id: R3; Criterion: solved again with the advised size: the warning gone in 90 %, at most 5 % off in 95 %; First sample (19,286): gone in 752 of 837: not met; 24 above 5 %; After the amendment, new sample (14,092): gone in 631 of 633; none above 5 %: met
  - **Cause:** "the advised size also respects D/u"
  - **Next action:** "The amendment, after the first sample"
  - **Impact:** Species transport documents (`species.transport2d`): not established: "gone in 752 of 837"
- **Item** ([The mesh warnings (2026-12-24)](../packages/simcase/species_transport2d.md#the-mesh-warnings-2026-12-24)): Id: R4; Criterion: `W-CONCENTRATION-RANGE` exactly where the solution leaves the range by 1 %, and the reference does not; First sample (19,286): rounding of uniform concentrations was reported: not met; After the amendment, new sample (14,092): 479, none missed: met
  - **Cause:** "a departure below 1e-6 of the concentration is rounding"
  - **Next action:** "The amendment, after the first sample"
  - **Impact:** Species transport documents (`species.transport2d`): not established: "rounding of uniform concentrations was reported"

### [studio_3d.md](../packages/simcase/studio_3d.md)

- **Item** ([Large-strain plasticity and the load-path curve](../packages/simcase/studio_3d.md#large-strain-plasticity-and-the-load-path-curve)): B1's last item, a check of the page in Korean, is **registered, not met**: the 3D model page shows the English word table for every kind (the Korean table is kept key for key, and L3 checks it), so there was no Korean page to check.
  - **Cause:** "the 3D model page shows the English word table for every kind"
  - **Next action:** not documented
  - **Impact:** 3D view in Studio (experimental): not established: "a check of the page in Korean"
- **Item** ([Steady flow (Stokes and Navier–Stokes)](../packages/simcase/studio_3d.md#steady-flow-stokes-and-navierstokes)): The boundary forces are the direct integral of the stress, which carries the discretization error of the stress (and, where an inlet meets a no-slip wall, its singular shear). Registered, not met (2026-12-22): the force balance of the shipped Stokes duct within 1e-8 of the largest force (measured 1.5e-3 at 0.25 mm); on 3D Couette flow the forces are the closed forms within 2.3e-15 and balance to 3.1e-15.
  - **Cause:** "The boundary forces are the direct integral of the stress, which carries the discretization error of the stress (and, where an inlet meets a no-slip wall, its singular shear)."
  - **Next action:** not documented
  - **Impact:** 3D view in Studio (experimental): not established: "the force balance of the shipped Stokes duct within 1e-8 of the largest force"

### [thermal_conductivity_table.md](../packages/simcase/thermal_conductivity_table.md)

- **Item** ([Tables that change steeply](../packages/simcase/thermal_conductivity_table.md#tables-that-change-steeply)): Gate: At least 90 % solve; Measured: 70 of 104: registered, not met
  - **Cause:** "The likely cause, not proved, is that an element's single conductivity jumps from one correction to the next."
  - **Next action:** "A conductivity averaged over each element's temperatures would remove the jump"
  - **Impact:** Temperature-dependent conductivity in heat documents (`temperature_table`): not established: "70 of 104"
- **Item** ([Tables that change steeply](../packages/simcase/thermal_conductivity_table.md#tables-that-change-steeply)): Gate: Within 5 % of the exact heat rate at the smallest elements, for changes over 30 K or more; Measured: at most 0.1 % off at 0.05 mm for ratios of 10 to 100; a ratio of 100 within 30 K does not solve at 0.25 mm or 0.1 mm: registered, not met
  - **Cause:** "The likely cause, not proved, is that an element's single conductivity jumps from one correction to the next."
  - **Next action:** "A conductivity averaged over each element's temperatures would remove the jump"
  - **Impact:** Temperature-dependent conductivity in heat documents (`temperature_table`): not established: "does not solve at 0.25 mm or 0.1 mm"
- **Item** ([Tables that change steeply](../packages/simcase/thermal_conductivity_table.md#tables-that-change-steeply)): Gate: No warning where the heat rate is less than 1 % off; Measured: 1 of 13 warned: registered, not met
  - **Cause:** "Errors of single elements can cancel in the total heat rate, which the measure does not see."
  - **Next action:** "The limit is kept low so that no large error is missed."
  - **Impact:** Temperature-dependent conductivity in heat documents (`temperature_table`): not established: "1 of 13 warned"
- **Item** ([Tables that change steeply](../packages/simcase/thermal_conductivity_table.md#tables-that-change-steeply)): - The share that solves is **registered, not met.** Smaller elements did not help: in 2D 4, 8 and 16 of 24 cases were refused at 1, 0.5 and 0.25 mm. The likely cause, not proved, is that an element's single conductivity jumps from one correction to the next. A conductivity averaged over each element's temperatures would remove the jump; it changes every result and is not done here.
  - **Cause:** "The likely cause, not proved, is that an element's single conductivity jumps from one correction to the next."
  - **Next action:** "A conductivity averaged over each element's temperatures would remove the jump"
  - **Impact:** Temperature-dependent conductivity in heat documents (`temperature_table`): not established: "Smaller elements did not help"
- **Item** ([Tables that change steeply](../packages/simcase/thermal_conductivity_table.md#tables-that-change-steeply)): - The false warning is **registered, not met.** Errors of single elements can cancel in the total heat rate, which the measure does not see. The limit is kept low so that no large error is missed.
  - **Cause:** "Errors of single elements can cancel in the total heat rate, which the measure does not see."
  - **Next action:** "The limit is kept low so that no large error is missed."
  - **Impact:** Temperature-dependent conductivity in heat documents (`temperature_table`): not established: "which the measure does not see"
- **Item** ([Tables that change steeply](../packages/simcase/thermal_conductivity_table.md#tables-that-change-steeply)): Gate: No refusal says *extend the table* where the exact solution stays inside it; Measured: 53 before, 7 now, all 3D with a heat flux: registered, not met
  - **Cause:** "A document with a heat flux or a source has no bound on its temperature"
  - **Next action:** "A bound for such documents would need a rule of its own"
  - **Impact:** Temperature-dependent conductivity in heat documents (`temperature_table`): not established: "53 before, 7 now"
- **Item** ([Tables that change steeply](../packages/simcase/thermal_conductivity_table.md#tables-that-change-steeply)): Gate: At most 5 % of wrong runs without the warning; Measured: 12 of 58 (20.7 %; 95 % interval 12.3 to 32.8 %): registered, not met
  - **Cause:** "a given flux puts the same error into the temperature, which the measure weighs differently"
  - **Next action:** "A measure of the temperature's error for documents driven by a flux would need a registration of its own."
  - **Impact:** Temperature-dependent conductivity in heat documents (`temperature_table`): not established: "12 of 58"
- **Item** ([Tables that change steeply](../packages/simcase/thermal_conductivity_table.md#tables-that-change-steeply)): - The silent wrong runs are **registered, not met.** The warning reads the last stored time: 5 of 33 wrong runs at steady state and 7 of 25 still moving were silent. A steep change that the elements span only during the run is not judged. Reading the measure over every stored time silenced 5 of 51 wrong runs of the registered dry run against 6 of 51, and is not done here. Found after the judging (post hoc): the 7 moving ones are as far off with a constant conductivity, so their error is that of the mesh or the time steps, which this warning does not measure. The 5 at steady state are 3D runs driven by a heat flux and judged by the heated face's temperature (measures 0.012 to 0.20, errors −48 % to +24 %). The limit was set on solves with prescribed temperatures, judged by the heat rate; a given flux puts the same error into the temperature, which the measure weighs differently (likely cause, not proved). Neither a lower limit nor the sums over the stored times closes the gap: at limits 0.10 to 0.25, 7 to 12 of the 58 stay silent. A measure of the temperature's error for documents driven by a flux would need a registration of its own.
  - **Cause:** "a given flux puts the same error into the temperature, which the measure weighs differently"
  - **Next action:** "A measure of the temperature's error for documents driven by a flux would need a registration of its own."
  - **Impact:** Temperature-dependent conductivity in heat documents (`temperature_table`): not established: "the 7 moving ones are as far off with a constant conductivity"
- **Item** ([Validation (2026-12-15)](../packages/simcase/thermal_conductivity_table.md#validation-2026-12-15)): Check: K3: a 10 mm slab, 300 K and 500 K at the ends, k = 10 (1 + 0.004 (T − 300)) W/(m K), against the Kirchhoff closed form; Result: h/2 error gate met; order gate **registered, not met** (below)
  - **Cause:** "so at these sizes the unstructured meshes are still pre-asymptotic"
  - **Next action:** not documented
  - **Impact:** Temperature-dependent conductivity in heat documents (`temperature_table`): not established: "order gate **registered, not met**"
- **Item** ([Validation (2026-12-15)](../packages/simcase/thermal_conductivity_table.md#validation-2026-12-15)): Check: K5: a narrow table (real input) → `E-DOMAIN` at the material; a stand-in Newton failure → the nonlinear refusal at `physics.<n>`; Result: met; the registration named `E-CONTRACT` for the Newton refusal, the existing nonlinear heat code `E-DOMAIN` is kept for consistency (**registered, not met** for the code)
  - **Cause:** "the existing nonlinear heat code `E-DOMAIN` is kept for consistency"
  - **Next action:** not documented
  - **Impact:** Temperature-dependent conductivity in heat documents (`temperature_table`): not established: "the registration named `E-CONTRACT` for the Newton refusal"
- **Item** ([Validation (2026-12-15)](../packages/simcase/thermal_conductivity_table.md#validation-2026-12-15)): The registered gate was error ≤ 1e-3 ΔT at h/2 (met) and order ≥ 1.8 between h and h/2 (not met: 1.07 and 0.59). The largest error is near the cold end; the order approaches 2 only below 0.5 mm (post hoc), so at these sizes the unstructured meshes are still pre-asymptotic. K1 shows that the document passes the model the engine is validated with.
  - **Cause:** "so at these sizes the unstructured meshes are still pre-asymptotic"
  - **Next action:** not documented
  - **Impact:** Temperature-dependent conductivity in heat documents (`temperature_table`): not established: "order ≥ 1.8 between h and h/2 (not met: 1.07 and 0.59)"
- **Item** ([Validation (2026-12-15)](../packages/simcase/thermal_conductivity_table.md#validation-2026-12-15)): Check: K5: a table the solve leaves (real input: the 2D example's insulation table stopping at 302 K; the 3D slab table stopping at 500 K) → `E-DOMAIN` at that material; a stand-in Newton failure, raised directly and inside the 2D step error → `E-DOMAIN` at `physics.<n>`; Result: met; code as in the steady kinds (**registered, not met** for the code)
  - **Cause:** "the existing nonlinear heat code `E-DOMAIN` is kept for consistency"
  - **Next action:** not documented
  - **Impact:** Temperature-dependent conductivity in heat documents (`temperature_table`): not established: "a stand-in Newton failure, raised directly and inside the 2D step error → `E-DOMAIN` at `physics.<n>`"
- **Item** ([Validation: one property from physmat (2026-12-22)](../packages/simcase/thermal_conductivity_table.md#validation-one-property-from-physmat-2026-12-22)): Check: R1: a whole-record reference in transient heat becomes `E-PROPERTY-MISSING`; Result: **registered, not met**: it stays the existing `E-CONTRACT`, now with a hint, so the existing tests run unchanged
  - **Cause:** "it stays the existing `E-CONTRACT`, now with a hint, so the existing tests run unchanged"
  - **Next action:** not documented
  - **Impact:** Temperature-dependent conductivity in heat documents (`temperature_table`): not established: "a whole-record reference in transient heat becomes `E-PROPERTY-MISSING`"

### [thermal_enclosure_radiation.md](../packages/simcase/thermal_enclosure_radiation.md)

- **Item** ([Validation (2026-12-15)](../packages/simcase/thermal_enclosure_radiation.md#validation-2026-12-15)): Check: Per-boundary outward rate in the summary (the registered result); Result: **registered, not met**: the total only, since galerkin's rate is nodal and a node may border two listed names
  - **Cause:** "since galerkin's rate is nodal and a node may border two listed names"
  - **Next action:** not documented
  - **Impact:** Radiation exchange between surfaces in heat documents (`enclosure_radiation`): not established: "Per-boundary outward rate in the summary (the registered result)"

### [thermal_phase_change2d.md](../packages/simcase/thermal_phase_change2d.md)

- **Item** ([Phase change (`thermal.phase_change2d`)](../packages/simcase/thermal_phase_change2d.md#phase-change-thermalphase_change2d)): - **Limits:** planar 2D, constant flux, convection and source, no radiation; the engine's registered, not met items apply (below, [front error](../packages/simcase/thermal_phase_change2d.md#front-error-mesh-and-time-step)).
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Phase change (`thermal.phase_change2d`): not established: "the engine's registered, not met items apply"
- **Item** ([Validation (2026-12-22)](../packages/simcase/thermal_phase_change2d.md#validation-2026-12-22)): Check: D8 one-step heat kept; Gate: ≤ 1e-12; Measured: 1.45e-11 (isothermal) and 1.77e-11 (mushy) on the engine it was registered on; 6.6e-14 with the engine's edge-form conduction (post hoc); **registered, not met** on the registered engine; met post hoc
  - **Cause:** "The one-step energy error was the rounding of the engine's conduction term K1 u"
  - **Next action:** "galerkin now evaluates that term edge by edge, which keeps the one-step runs to 6.6e-14"
  - **Impact:** Phase change (`thermal.phase_change2d`): not established: "1.45e-11 (isothermal) and 1.77e-11 (mushy) on the engine it was registered on"
- **Item** ([Validation (2026-12-22)](../packages/simcase/thermal_phase_change2d.md#validation-2026-12-22)): Check: D8 mushy strip in 200 steps; Gate: runs; Measured: with galerkin's cap of 50 iterations the step ending at 1980 s stopped; with the cap raised (post hoc) it converges (at most 173 iterations in a step) and keeps its heat to 2.3e-13; **registered, not met** with the registered engine; met post hoc
  - **Cause:** "with galerkin's cap of 50 iterations the step ending at 1980 s stopped"
  - **Next action:** "with the cap raised (post hoc) it converges"
  - **Impact:** Phase change (`thermal.phase_change2d`): not established: "D8 mushy strip in 200 steps"
- **Item** ([Validation (2026-12-22)](../packages/simcase/thermal_phase_change2d.md#validation-2026-12-22)): The mushy 200-step strip stopped at galerkin's cap of 50 Newton iterations while the step was still converging. Near the front the line search took short steps, and the residual fell about 1 % per iteration. An independent review found the same cap stopping an ordinary ice block. galerkin now allows 1000 iterations plus 8 per free node (post hoc, after this check had been recorded as unmet). The strip converges and keeps its heat to 2.3e-13. The earlier explanation, that nearly every node crosses the melting range in one step, was wrong for the converged steps. It holds only for the trial Newton steps inside an iteration ([the engine page](../packages/galerkin/phase_change.md#the-conduction-sum-and-the-newton-failures)).
  - **Cause:** "stopped at galerkin's cap of 50 Newton iterations"
  - **Next action:** "galerkin now allows 1000 iterations plus 8 per free node"
  - **Impact:** Phase change (`thermal.phase_change2d`): not established: "The strip converges and keeps its heat to 2.3e-13"

### [thermal_phase_change3d.md](../packages/simcase/thermal_phase_change3d.md)

- **Item** ([The time-step check](../packages/simcase/thermal_phase_change3d.md#the-time-step-check)): Criterion: H4 the advice; Threshold: on a bad run of case 4 or 5, of case 8 and of case 9, the advised uniform steps give no warning and E ≤ 5 %; Measured: no bad run in cases 4, 5, 8 or 9 (their largest E is 4.8 %, 3.4 %, 0.6 % and 4.6 %); Verdict: **registered, not met**: not decidable
  - **Cause:** "no bad run in cases 4, 5, 8 or 9"
  - **Next action:** not documented
  - **Impact:** Phase change in 3D (`thermal.phase_change3d`): not established: "the advised uniform steps give no warning and E ≤ 5 %"
- **Item** ([The time-step check](../packages/simcase/thermal_phase_change3d.md#the-time-step-check)): Criterion: H6 cost; Threshold: Newton iterations × unknowns over the run's ≤ 0.75 joined (M, n = 256, N = 32) and ≤ 2.25 split (ramp, same); Measured: 0.877 and 1.28; Verdict: **registered, not met**: joined 0.877
  - **Cause:** "longer steps take more Newton iterations"
  - **Next action:** not documented
  - **Impact:** Phase change in 3D (`thermal.phase_change3d`): not established: "≤ 0.75 joined"
- **Item** ([The time-step check](../packages/simcase/thermal_phase_change3d.md#the-time-step-check)): Criterion: H9 the warning goes away; Threshold: e(2N) ≤ e(N) + 0.25 / D for N = 16, 32; once silent at N ≥ 16, silent after (runs within 0.25 / D of 2 % left out); Measured: one miss: cycles n = 256, e 2.42, 1.66, 2.33 % at N = 16, 32, 64 (the rise 0.67 % against 0.55 %); left out: M n = 128 N = 32, F n = 512 N = 64, cycles n = 256 N = 16–64, case 9 n = 256 N = 16; Verdict: **registered, not met**: cycles n = 256
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Phase change in 3D (`thermal.phase_change3d`): not established: "e(2N) ≤ e(N) + 0.25 / D for N = 16, 32"
- **Item** ([Validation](../packages/simcase/thermal_phase_change3d.md#validation)): Criterion: K3 (b); Case: as (a), n = 128; Threshold: e_s ≤ 1.5e-2; Measured: refused before the solve: 151 × (10,449 + 3 × 49,152) = 23,843,655 saved values, over the 20,000,000 limit; Verdict: **registered, not met**: not runnable
  - **Cause:** "the registered limit counts the heat flux, so the registered case is over it"
  - **Next action:** not documented
  - **Impact:** Phase change in 3D (`thermal.phase_change3d`): not established: "e_s ≤ 1.5e-2"
- **Item** ([Validation](../packages/simcase/thermal_phase_change3d.md#validation)): Criterion: K3 (c); Case: as (b); Threshold: temperature L2 at 1100 s ≤ 1e-2 of (T_w − T_m); Measured: refused, as (b); Verdict: **registered, not met**: not runnable
  - **Cause:** "the registered limit counts the heat flux, so the registered case is over it"
  - **Next action:** not documented
  - **Impact:** Phase change in 3D (`thermal.phase_change3d`): not established: "temperature L2 at 1100 s ≤ 1e-2 of (T_w − T_m)"
- **Item** ([Validation](../packages/simcase/thermal_phase_change3d.md#validation)): Criterion: K3 (e); Case: (a) and (b); Threshold: e_s(128) < e_s(64); Measured: refused, as (b); Verdict: **registered, not met**: not runnable
  - **Cause:** "the registered limit counts the heat flux, so the registered case is over it"
  - **Next action:** not documented
  - **Impact:** Phase change in 3D (`thermal.phase_change3d`): not established: "e_s(128) < e_s(64)"
- **Item** ([Validation](../packages/simcase/thermal_phase_change3d.md#validation)): Criterion: K10 (a) count; Case: as above; Threshold: exactly one `W-PHASE-BOUNDS`, on the upper side; Measured: two: the upper side (28.48 K above) and the lower side (5.9e-3 K below 293.15 K at time index 5), as the engine itself warns on this mesh; Verdict: **registered, not met** (see Limitations)
  - **Cause:** "as the engine itself warns on this mesh"
  - **Next action:** not documented
  - **Impact:** Phase change in 3D (`thermal.phase_change3d`): not established: "exactly one `W-PHASE-BOUNDS`, on the upper side"
- **Item** ([Limitations](../packages/simcase/thermal_phase_change3d.md#limitations)): - The engine's own gates include items it records as **registered, not met** (G1 and injection (d) among them, see [its gates](../packages/galerkin/phase_change3d.md#gates)), and its [heavy tier](../packages/galerkin/phase_change3d.md#heavy-tier) (meshes of 36,000 to 1,000,000 nodes) is the engine's; this kind's tests do not rerun it.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Phase change in 3D (`thermal.phase_change3d`): not established: "G1 and injection (d) among them"
- **Item** ([Limitations](../packages/simcase/thermal_phase_change3d.md#limitations)): - **Registered, not met: K10 (a)'s count.** The engine's case W6 warns once, on the upper side, on its own `box_mesh`. Rebuilt as a document on the extrude route, the engine warns twice on the kind's mesh: the upper side (28.48 K above the ambient, convection named) and the lower side (5.9e-3 K below the start, at time index 5), with `obtuse` named too. The kind passes on both, as registered; only the expected count differs.
  - **Cause:** "the engine warns twice on the kind's mesh"
  - **Next action:** not documented
  - **Impact:** Phase change in 3D (`thermal.phase_change3d`): not established: "The engine's case W6 warns once, on the upper side, on its own `box_mesh`"
- **Item** ([Limitations](../packages/simcase/thermal_phase_change3d.md#limitations)): - **Registered, not met: the time-step check's H4, H6 and H9** ([above](../packages/simcase/thermal_phase_change3d.md#the-time-step-check)): no bad run to try the advice on in cases 4, 5, 8 or 9; the joined second solve costs 0.877 of the run against 0.75; on the cycling wall at n = 256 the estimate rises by 0.67 % from 32 to 64 steps against a quarter cell's 0.55 %.
  - **Cause:** "no bad run to try the advice on in cases 4, 5, 8 or 9"
  - **Next action:** not documented
  - **Impact:** Phase change in 3D (`thermal.phase_change3d`): not established: "the time-step check's H4, H6 and H9"

### [thermal_regions2d.md](../packages/simcase/thermal_regions2d.md)

- **Item** ([Heat generated in a thin layer](../packages/simcase/thermal_regions2d.md#heat-generated-in-a-thin-layer)): Gate: The bend is 0.3 to 1.5 times the error, where that is above 2 %; Cases: the 120 cases; Measured: 0.2 to 23 times: registered, not met
  - **Cause:** "A layer that loses its rise also shortens the temperature span the bend is measured against"
  - **Next action:** "The bend says that the mesh is too coarse, not by how much the temperatures are off."
  - **Impact:** Heat documents with material regions: not established: "0.2 to 23 times"
- **Item** ([Heat generated in a thin layer](../packages/simcase/thermal_regions2d.md#heat-generated-in-a-thin-layer)): - The last gate is **registered, not met.** A layer that loses its rise also shortens the temperature span the bend is measured against, so the largest errors read far too large. The bend says that the mesh is too coarse, not by how much the temperatures are off.
  - **Cause:** "A layer that loses its rise also shortens the temperature span the bend is measured against"
  - **Next action:** "The bend says that the mesh is too coarse, not by how much the temperatures are off."
  - **Impact:** Heat documents with material regions: not established: "the largest errors read far too large"
- **Item** ([A mesh that a finer one moves](../packages/simcase/thermal_regions2d.md#a-mesh-that-a-finer-one-moves)): Gate: The advised size gives less than 1 % in 95 %, and the rest is within 2.5 % or warns again; Cases: the 134 warned plates and corners; Measured: 96.3 %; one is 4.3 % high at the advised size and quiet: registered, not met
  - **Cause:** "The advised size is an estimate from the square law."
  - **Next action:** "the warning therefore asks to run again at that size."
  - **Impact:** Heat documents with material regions: not established: "one is 4.3 % high at the advised size and quiet"
- **Item** ([A mesh that a finer one moves](../packages/simcase/thermal_regions2d.md#a-mesh-that-a-finer-one-moves)): Gate: The same words in metres, with the heat of the other sign, turned and flipped; Cases: 909 documents; 400 pairs; 832 turned and flipped; Measured: the unit and the sign: met; 7 turned and 7 flipped estimates differ by more than 10 %: registered, not met
  - **Cause:** "A turned or flipped document is meshed anew, and the error itself changes with the mesh"
  - **Next action:** not documented
  - **Impact:** Heat documents with material regions: not established: "7 turned and 7 flipped estimates differ by more than 10 %"
- **Item** ([A mesh that a finer one moves](../packages/simcase/thermal_regions2d.md#a-mesh-that-a-finer-one-moves)): Gate: The arrays and summaries do not change; Cases: all 2,620; the 270 shipped examples; Measured: met; 265 examples are the same, and 5 differ between two runs of the same code: not decidable for those 5
  - **Cause:** "give other arrays each time they run, on the"
  - **Next action:** not documented
  - **Impact:** Heat documents with material regions: not established: "5 differ between two runs of the same code"
- **Item** ([A mesh that a finer one moves](../packages/simcase/thermal_regions2d.md#a-mesh-that-a-finer-one-moves)): Gate: The check costs at most half the run, or one second; Cases: all 2,620; Measured: 3 cost 0.52 to 0.97 of runs of 2 to 4 s: registered, not met
  - **Cause:** "Cutting twice costs more than half of a run of 2 to 4 s on three of the 2,620 documents."
  - **Next action:** not documented
  - **Impact:** Heat documents with material regions: not established: "3 cost 0.52 to 0.97 of runs of 2 to 4 s"
- **Item** ([A mesh that a finer one moves](../packages/simcase/thermal_regions2d.md#a-mesh-that-a-finer-one-moves)): Gate: The default tests take at most 60 s longer; Cases: the 122 test files that solve 2D heat; Measured: 100 s in the check over 6,850 solves, and 16 s of new tests: registered, not met
  - **Cause:** "Every 2D heat document the tests solve is checked: 6,850 solves cost 100 s together."
  - **Next action:** not documented
  - **Impact:** Heat documents with material regions: not established: "100 s in the check over 6,850 solves, and 16 s of new tests"
- **Item** ([Convection beside a fixed temperature](../packages/simcase/thermal_regions2d.md#convection-beside-a-fixed-temperature)): Gate: The same; Cases: 393 random plates, pads, slanted sides and inward corners with a source or a flux and T₀ within 1 to 10 K of T_amb; Measured: 137 of 138 warn; one at 7.1 % does not: **registered, not met**
  - **Cause:** "An estimate below 0.7 of the change stays silent at an error of 7 %."
  - **Next action:** not documented
  - **Impact:** Heat documents with material regions: not established: "137 of 138 warn; one at 7.1 % does not"
- **Item** ([Convection beside a fixed temperature](../packages/simcase/thermal_regions2d.md#convection-beside-a-fixed-temperature)): Gate: No warning where the error is below 3 %; Cases: the wedges and the fins; Measured: one wedge warns, at 2.0 %: **registered, not met**
  - **Cause:** "c and b were fitted to one material, and a corner where materials meet shares the change differently at the same p."
  - **Next action:** not documented
  - **Impact:** Heat documents with material regions: not established: "one wedge warns, at 2.0 %"
- **Item** ([Convection beside a fixed temperature](../packages/simcase/thermal_regions2d.md#convection-beside-a-fixed-temperature)): Gate: The same; Cases: the 393 with a source or a flux; Measured: 7 of 211 warn: **registered, not met**
  - **Cause:** "Otherwise the estimate is too large by one over the cosine between them."
  - **Next action:** not documented
  - **Impact:** Heat documents with material regions: not established: "7 of 211 warn"
- **Item** ([Convection beside a fixed temperature](../packages/simcase/thermal_regions2d.md#convection-beside-a-fixed-temperature)): Gate: The estimate is 0.6 to 1.6 times the change where the error is above 7 %; Cases: the wedges; Measured: 0.75 to 1.6 in 1,050 of 1,082, up to 2.1 in the others: **registered, not met**
  - **Cause:** "c and b were fitted to one material, and a corner where materials meet shares the change differently at the same p."
  - **Next action:** not documented
  - **Impact:** Heat documents with material regions: not established: "0.75 to 1.6 in 1,050 of 1,082, up to 2.1 in the others"
- **Item** ([Convection beside a fixed temperature](../packages/simcase/thermal_regions2d.md#convection-beside-a-fixed-temperature)): Gate: The same; Cases: the fins; Measured: 0.52 to 1.51, below 0.6 in three with h_c e/k ≥ 45: **registered, not met**
  - **Cause:** "b was fitted up to 20, where the change over h_c e is still growing"
  - **Next action:** not documented
  - **Impact:** Heat documents with material regions: not established: "0.52 to 1.51, below 0.6 in three with h_c e/k ≥ 45"
- **Item** ([Convection beside a fixed temperature](../packages/simcase/thermal_regions2d.md#convection-beside-a-fixed-temperature)): Gate: The same; Cases: the 393 with a source or a flux; Measured: 103 of 138; 0.53 to 3.1 in all: **registered, not met**
  - **Cause:** "Otherwise the estimate is too large by one over the cosine between them."
  - **Next action:** not documented
  - **Impact:** Heat documents with material regions: not established: "103 of 138; 0.53 to 3.1 in all"
- **Item** ([Convection beside a fixed temperature](../packages/simcase/thermal_regions2d.md#convection-beside-a-fixed-temperature)): Gate: Solved again with the recommended length, no warning and an error below 7 %; Cases: the wedges, 617 solved again; Measured: no error above 7 %; 4 warn once more: **registered, not met**
  - **Cause:** "Where the ratio on the new mesh is more than 1.25 times the present one, the new mesh warns again."
  - **Next action:** not documented
  - **Impact:** Heat documents with material regions: not established: "no error above 7 %; 4 warn once more"
- **Item** ([Convection beside a fixed temperature](../packages/simcase/thermal_regions2d.md#convection-beside-a-fixed-temperature)): Gate: The same; Cases: the 393 with a source or a flux, 169 solved again; Measured: two errors above 7 % (7.4 and 12.3 %), 5 warn once more: **registered, not met**
  - **Cause:** "takes the present ratio of the estimate for granted and aims at 4 %"
  - **Next action:** not documented
  - **Impact:** Heat documents with material regions: not established: "two errors above 7 % (7.4 and 12.3 %), 5 warn once more"
- **Item** ([Convection beside a fixed temperature](../packages/simcase/thermal_regions2d.md#convection-beside-a-fixed-temperature)): In 3D on coarse meshes, with one or two elements across the depth of a bar, two gates are **registered, not met**: the estimate is 0.54 to 0.58 times the change in four cases (errors of 8.7 to 56 %), and one of them, `thermal.transient3d` with an error of 8.7 % (estimate 4.4 %), gave no warning. On the finer 3D meshes the estimate is 0.7 to 1.2 times the change. Where two convective sides with different ambient temperatures meet, the same kind of error arises and is not counted.
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Heat documents with material regions: not established: "`thermal.transient3d` with an error of 8.7 % (estimate 4.4 %), gave no warning"

### [thermal_steady3d.md](../packages/simcase/thermal_steady3d.md)

- **Item** ([Independent reference: scikit-fem on the Studio 3D cards](../packages/simcase/thermal_steady3d.md#independent-reference-scikit-fem-on-the-studio-3d-cards)): Check: G1; Case: card 1 e(10 µm); Threshold: ≤ 1e-2 for q1–q4; Measured (Linux, 2026-11-29): **not met**: 3.9e-2, 4.0e-2, 1.7e-2, 3.9e-2
  - **Cause:** "The cause is the P1 resolution of the 10 µm oxide, which carries about 470 K of the rise."
  - **Next action:** "X2′ was registered after that result and before measuring."
  - **Impact:** Steady heat on a 3D component (`thermal.steady3d`): not established: "G1; Case: card 1 e(10 µm); Threshold: ≤ 1e-2 for q1–q4"
- **Item** ([Independent reference: scikit-fem on the Studio 3D cards](../packages/simcase/thermal_steady3d.md#independent-reference-scikit-fem-on-the-studio-3d-cards)): Check: G2; Case: card 1 e(10 µm) / e(40 µm); Threshold: ≤ 0.5 for q1–q4; Measured (Linux, 2026-11-29): **not met for q3**: 0.51, 0.50, 0.73, 0.50
  - **Cause:** "The cause is the P1 resolution of the 10 µm oxide, which carries about 470 K of the rise."
  - **Next action:** "X2′ was registered after that result and before measuring."
  - **Impact:** Steady heat on a 3D component (`thermal.steady3d`): not established: "G2; Case: card 1 e(10 µm) / e(40 µm); Threshold: ≤ 0.5 for q1–q4"
- **Item** ([Independent reference: scikit-fem on the Studio 3D cards](../packages/simcase/thermal_steady3d.md#independent-reference-scikit-fem-on-the-studio-3d-cards)): **X2′, the oxide refined (not met).** X2′ was registered after that result and before measuring. It runs the card with `mesh.controls` `element_size` h_ox on the region `SiO2` and the feature `via`, background 40 µm, at three sizes (1.25 µm is over the estimate limit), against the same L2 reference. The gates were e(1.7 µm) ≤ 1e-2 and e(1.7 µm) ≤ 0.5 e(3.4 µm). Both failed for q1, q2 and q4; q3 passed both. X1, G3 and G4 held on all three meshes. The test was removed afterwards (2026-11-29). Measured on Linux, one core. The estimate column gives the estimate when the meshes were built and the estimate of the current estimator, which counts the graded layer beside the refined oxide (the 3.4 µm document's 134,278 below):
  - **Cause:** "The rest is in the Si next to the via, which the controls leave at 40 µm and where heat converges into the via and spreads out of it."
  - **Next action:** not documented
  - **Impact:** Steady heat on a 3D component (`thermal.steady3d`): not established: "The gates were e(1.7 µm) ≤ 1e-2 and e(1.7 µm) ≤ 0.5 e(3.4 µm). Both failed for q1, q2 and q4"
- **Item** ([Convection (2026-12-07)](../packages/simcase/thermal_steady3d.md#convection-2026-12-07)): Check: C4; Case: source q = 1e9 W/m³ with C1's faces, T = T0 + a z − q z² / (2k); element sizes 0.25, 0.125, 0.0625 mm on a 1 × 1 mm footprint (10 × 10 mm registered, changed after running, post hoc: about 2.6 million tetrahedra at 0.0625 mm); Threshold: balance ≤ 1e-10; nodal error: when the finest exceeds 1e-10 of the rise, orders ≥ 1.8 and the finest ≤ 1e-3 of the rise; Measured: balance ≤ 3.6e-15; nodal error / rise 2.49e-2, 7.04e-3, 1.92e-3; orders 1.82, 1.87. **registered, not met: 1.92e-3 > 1e-3 of the rise**; not asserted ([limits](../packages/simcase/thermal_steady3d.md#limits))
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Steady heat on a 3D component (`thermal.steady3d`): not established: "**registered, not met: 1.92e-3 > 1e-3 of the rise**"
- **Item** ([Mesh check](../packages/simcase/thermal_steady3d.md#mesh-check)): - Judged, with the criteria registered first, on 90 new chips on a plate and 30 layered slabs (2027-01-01), against quadratic elements on the mesh and on one refined once more. Of the 45 runs more than 5 % off on meshes it checks, none went unwarned: this warning sounded on 22 (20 chips, 2 slabs), and `W-SOURCE-RESOLUTION` or `W-CONVECTION-CORNER` had warned first on the other 23. It warned on none of the 21 chips within 2 %; on 12 of them another warning had answered first, and the check's estimate there was at most 1.5 %. The judged code read the quadratic solve at the mesh vertices only; a review then found a peak between two vertices unseen (six layers 43.5 % low with no warning), and the check now reads every node, the mid-edge nodes too. Recounted with that fix (after the judging), the counts above are unchanged; on 40 new documents with two or more thin layers, registered before they were run, none of the 21 runs more than 5 % off went unwarned (this warning on 14, another warning first on 7), and none of the 11 within 2 % was warned. Those two sorts of the slabs and of the thin layers took the right answer from quadratic elements at h and h/2, while the check compares with quadratic elements at h: a miss was excluded there by construction (the chips' graded reference was not). Sorted again against quadratic elements at h/3, the band from h/2 (after the judging, 2027-01-02), the slabs keep no silent run of 3 more than 5 % off (28 of 30 sorted; 2 are too large for h/3), and the thin layers have 1 silent run of 24: its lowest temperature is 12 % of the span too high (15 % against h/5) where the check read 2.4 % of the other sign, as quadratic elements on that mesh are off the same way. Neither has a false alarm. Where quadratic elements on the mesh are wrong as well, this check does not see it. The advised size is registered, not met: run again at that size, 14 of 20 warned chips came within 5 % (the criterion was 90 %); the other six stayed 5.2 to 9.2 % low, because refining that region alone lowers the error more slowly than the size. The advised size is thus an estimate for that region alone, and about 3 runs in 10 stayed more than 5 % off at it; all six warned again, so where the warning stays after the rerun, refine once more. The place it names is where the quadratic solve moves most, not always where the error comes from: on Studio's via card at 40 µm alone (before its via mesh control) it named `Si (top)` at 9.6 µm, which removes the warning (3.1 % left) with 32,205 tetrahedra, while 4 to 8 µm on the via did it with 7,669 to 9,816. On the two warned layered slabs the advice named `mesh.controls`, which a lone `layers` feature refuses; it now names `mesh.element_size`, and the two reruns, made after the judging, came within 0.9 and 1.9 %. The cost on layered slabs is registered, not met: 4 of 26 checks took longer than both 1.5 times the run and 1 s, at most 1.95 s, as a slab's linear run takes a fraction of a second. On chips it was met: 0.26 times the run in the median, 0.73 at most, 412 MB more memory at most.
  - **Cause:** "the other six stayed 5.2 to 9.2 % low, because refining that region alone lowers the error"
  - **Next action:** "so where the warning stays after the rerun, refine once more."
  - **Impact:** Steady heat on a 3D component (`thermal.steady3d`): not established: "The advised size is registered, not met"
- **Item** ([Mesh check](../packages/simcase/thermal_steady3d.md#mesh-check)): - The time the region part adds is registered, not met: two separate runs under load put it at a median of 0.6 and 3.1 % of the check and up to 67 and 91 %. Timed alone afterwards, it is 0.5 to 0.9 %.
  - **Cause:** "two separate runs under load put it at a median of 0.6 and 3.1 %"
  - **Next action:** not documented
  - **Impact:** Steady heat on a 3D component (`thermal.steady3d`): not established: "The time the region part adds is registered, not met"

### [thermal_transient2d.md](../packages/simcase/thermal_transient2d.md)

- **Item** ([Time error of long steps](../packages/simcase/thermal_transient2d.md#time-error-of-long-steps)): Gate: BDF2 flow in a channel: 0.5 to 2 times the error of the velocity and the wall force; Measured: constant force 0.73 to 1.16; sudden inflow 0.77 to 2.9; inflow that changes with time 0.7 to 34: registered, not met
  - **Cause:** "The velocity follows a changing inflow almost at once, so the error does not add up over the steps as the estimate assumes."
  - **Next action:** "for a changing inflow compare with a run whose steps are half as long."
  - **Impact:** Headless transient heat in a rectangle: not established: "inflow that changes with time 0.7 to 34"
- **Item** ([Time error of long steps](../packages/simcase/thermal_transient2d.md#time-error-of-long-steps)): - The flow gate is **registered, not met.** The velocity follows a changing inflow almost at once, so the error does not add up over the steps as the estimate assumes. The [flow documents](../packages/simcase/transient_flow.md#results) use the estimate only without a prescribed flow through a boundary; for a changing inflow compare with a run whose steps are half as long.
  - **Cause:** "The velocity follows a changing inflow almost at once, so the error does not add up over the steps as the estimate assumes."
  - **Next action:** "for a changing inflow compare with a run whose steps are half as long."
  - **Impact:** Headless transient heat in a rectangle: not established: "The velocity follows a changing inflow almost at once"

### [thermal_transient3d.md](../packages/simcase/thermal_transient3d.md)

- **Item** ([Mesh check at the last time](../packages/simcase/thermal_transient3d.md#mesh-check-at-the-last-time)): - A warning on a run judged right is registered, not met: 1 of 38.
  - **Cause:** "found after the judging"
  - **Next action:** not documented
  - **Impact:** Transient heat on a 3D component (`thermal.transient3d`): not established: "A warning on a run judged right is registered, not met"
- **Item** ([Mesh check at the last time](../packages/simcase/thermal_transient3d.md#mesh-check-at-the-last-time)): - A warning on a run judged within 1 % is registered, not met: 1 of 30.
  - **Cause:** "found after the judging"
  - **Next action:** not documented
  - **Impact:** Transient heat on a 3D component (`thermal.transient3d`): not established: "A warning on a run judged within 1 % is registered, not met"
- **Item** ([Mesh check at the last time](../packages/simcase/thermal_transient3d.md#mesh-check-at-the-last-time)): - The time limit of 1.5 times the run is registered, not met: 1.57 on a layer stack whose run takes 0.09 s.
  - **Cause:** "on a layer stack whose run takes 0.09 s"
  - **Next action:** not documented
  - **Impact:** Transient heat on a 3D component (`thermal.transient3d`): not established: "The time limit of 1.5 times the run is registered, not met"

### [thermoelectric3d.md](../packages/simcase/thermoelectric3d.md)

- **Item** ([Long steps](../packages/simcase/thermoelectric3d.md#long-steps)): Gate: No warning below 1 %; 1 to 40 steps: 1 of 13 warned: **registered, not met**; 15 to 120 steps: 0 of 28 warned: met
  - **Cause:** "The one needless warning is a bar without cooling in a single step, whose uniform heating backward Euler takes exactly."
  - **Next action:** not documented
  - **Impact:** Thermoelectric coolers and generators on a 3D component: not established: "1 of 13 warned"
- **Item** ([Long steps](../packages/simcase/thermoelectric3d.md#long-steps)): Gate: The estimate is 0.5 to 2 times an error above 1 % in at least 85 %; 1 to 40 steps: 74 of 102: **registered, not met**; 15 to 120 steps: 66 of 72: met
  - **Cause:** "Every estimate outside the 0.5 to 2 is too large, most of them in runs, or in pieces between two switches, of one to three steps."
  - **Next action:** not documented
  - **Impact:** Thermoelectric coolers and generators on a 3D component: not established: "74 of 102"
- **Item** ([Long steps](../packages/simcase/thermoelectric3d.md#long-steps)): Gate: The advised step brings the error under 5 %; 1 to 40 steps: 10 of 87 stay above it, up to 11 %; all of them are warned again: **registered, not met**; 15 to 120 steps: not measured
  - **Cause:** "the error sits in the first three new steps, right after the start, and is at most 4.4 % after the fifth."
  - **Next action:** "Take shorter steps right after the start, and run again to see that the warning goes."
  - **Impact:** Thermoelectric coolers and generators on a 3D component: not established: "10 of 87 stay above it, up to 11 %"
- **Item** ([No steady state](../packages/simcase/thermoelectric3d.md#no-steady-state)): Gate: At most 5 % of the answers at 0.9 of it or less warn; Measured: 8 of 42: **registered, not met**; in 6 of the 8 the highest rise was 10 to 23 % off
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Thermoelectric coolers and generators on a 3D component: not established: "At most 5 % of the answers at 0.9 of it or less warn"
- **Item** ([No steady state](../packages/simcase/thermoelectric3d.md#no-steady-state)): Gate: At most 5 % of the answers at 0.9 of the largest drive or less warn, with convection along the sides; Measured: 4 of 44: **registered, not met**; the highest rise was 0.6 to 20 % off
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Thermoelectric coolers and generators on a 3D component: not established: "At most 5 % of the answers at 0.9 of the largest drive or less warn, with convection along the sides"
- **Item** ([No steady state](../packages/simcase/thermoelectric3d.md#no-steady-state)): Gate: At most 25 % more time; Measured: 33 to 60 % where the check runs, under 5 % elsewhere: **registered, not met**
  - **Cause:** not documented
  - **Next action:** not documented
  - **Impact:** Thermoelectric coolers and generators on a 3D component: not established: "At most 25 % more time"

### [tracing3d.md](../packages/simcase/tracing3d.md)

- **Item** ([Validation](../packages/simcase/tracing3d.md#validation)): Check: the creeping-flow inertia of a `"stokes"` flow: its cost; Limit: added time below 1 % of the run; Measured: 50 ms of 1.6 s (3.1 %): **registered, not met**. Shipped all the same, a departure from the registration's "not met, not shipped": the check costs 0.05 s a run, and without it a Stokes flow's paths move with no word
  - **Cause:** "50 ms of 1.6 s (3.1 %)"
  - **Next action:** not documented
  - **Impact:** 3D particle and ray tracing documents (`em.charged_particles3d`, `flow.particles3d`, `em.rays3d`): not established: "added time below 1 % of the run"

### [transient_buoyant_flow.md](../packages/simcase/transient_buoyant_flow.md)

- **Item** ([Validation](../packages/simcase/transient_buoyant_flow.md#validation)): Check: U11; Case: the estimate: a document beyond 24 h (3000 steps on 0.25 mm) and one beyond 8 GB (1500 saved instants) are refused before any solve; on a 32 × 32 cavity of 50 steps the estimate against the measured time (slow); Threshold: refused before the engine is called; within a factor of 3; Measured: refused as required; registered, not met: measured 305 s and 295 s against 96.8 s estimated (ratios 3.15 and 3.05), and 242 s in a third run (2.50); recorded here, not asserted (the slow test asserts the estimate's form and records the measured time)
  - **Cause:** "The model was measured with two Newton solves a step."
  - **Next action:** not documented
  - **Impact:** Natural convection in time in 2D documents (`thermal.transient_buoyant2d`): not established: "within a factor of 3"
- **Item** ([Validation](../packages/simcase/transient_buoyant_flow.md#validation)): Check: U13; Case: solids store heat: two solid slabs in series (8 mm each: k 1 and 0.25 W/(m K), ρc 2e6 J/(m³ K) given and 1000 kg/m³ × 500 J/(kg K)) and a 4 mm liquid layer at rest (gravity along x towards the cold side, stable; \|u\| about 1e-11 m/s), 20 × 2 mm, the face x = 0 stepped from 300 to 310 K, x = 20 mm held at 300 K; against 1D finite volumes with a node on each interface, integrated exactly in time (eigenvectors), Richardson-extrapolated from 40 and 80 cells per mm (it moves the interface by 1.7e-9 K from 20 and 40). The a-b interface temperature and the stored heat change at 5 and 10 s; Threshold: 1 mm, 40 steps of 0.25 s: interface within 2e-3 K, stored heat within 4e-4 relative (post hoc: about 2.5 times the measured error, BDF2's); orders: steps of 1, 0.5, 0.25 s at least 1.8; meshes 2, 1, 0.5 mm (differences, slow) at least 2.5; Measured: interface 8.0e-4 and 3.0e-4 K, stored heat 1.6e-4 and 4.1e-5; time orders: stored heat 2.01, 1.89 (5 s) and 1.94, 1.90 (10 s), interface 2.31, 2.04 (10 s), registered, not met: the interface at 5 s, 1.69 and 1.74; mesh orders 4.16, 4.06 (interface) and 4.70, 4.10 (stored heat)
  - **Cause:** "5 to 20 steps after the face is stepped the error has not settled to its order"
  - **Next action:** not documented
  - **Impact:** Natural convection in time in 2D documents (`thermal.transient_buoyant2d`): not established: "registered, not met: the interface at 5 s, 1.69 and 1.74"
- **Item** ([Validation](../packages/simcase/transient_buoyant_flow.md#validation)): Injection: the initial temperature in °C taken as K; Check: U3; U10; Measured: U3: T 27; U10 does not see it (registered, not met): both documents move by the same 273.15 K, 9.3e-16 and 1.7e-15
  - **Cause:** "both documents move by the same 273.15 K"
  - **Next action:** not documented
  - **Impact:** Natural convection in time in 2D documents (`thermal.transient_buoyant2d`): not established: "U10 does not see it"
- **Item** ([Validation](../packages/simcase/transient_buoyant_flow.md#validation)): - U13's time order at 5 s is not met for the interface temperature (1.69 and 1.74): 5 to 20 steps after the face is stepped the error has not settled to its order; at 10 s it has (2.31 and 2.04), and the stored heat meets it at both instants.
  - **Cause:** "5 to 20 steps after the face is stepped the error has not settled to its order"
  - **Next action:** not documented
  - **Impact:** Natural convection in time in 2D documents (`thermal.transient_buoyant2d`): not established: "U13's time order at 5 s is not met for the interface temperature"
- **Item** ([Validation](../packages/simcase/transient_buoyant_flow.md#validation)): - U11's factor is not met: the 32 × 32 cavity took about 6 s per step, three times the model's 1.9 s. The model was measured with two Newton solves a step. The factor is recorded on this page and in the register of criteria not met, and not asserted: the slow test on that cavity asserts the estimate's form (the model above, stated before the solve) and that the measured time is recorded in the result and its summary. The model is not changed by this record.
  - **Cause:** "The model was measured with two Newton solves a step."
  - **Next action:** not documented
  - **Impact:** Natural convection in time in 2D documents (`thermal.transient_buoyant2d`): not established: "U11's factor is not met"

### [transient_conjugate_heat.md](../packages/simcase/transient_conjugate_heat.md)

- **Item** ([Validation](../packages/simcase/transient_conjugate_heat.md#validation)): Criterion: TC2 the same, as first registered; Gate: every judged step ≤ 1e-9 of its largest term; Measured: **registered, not met**: 7.4e-8 at 2.81 s and 6.2e-9 at 2.69 s, where the net terms are 1.2e-3 and 1.2e-2 W/m against 1.3e4 W/m of gross enthalpy (the gap 7e-11 W/m is rounding)
  - **Cause:** "the gap 7e-11 W/m is rounding"
  - **Next action:** not documented
  - **Impact:** Transient conjugate heat transfer in a laminar flow (`thermal.transient_conjugate2d`): not established: "7.4e-8 at 2.81 s and 6.2e-9 at 2.69 s"

### [transient_flow.md](../packages/simcase/transient_flow.md)

- **Item** ([Results](../packages/simcase/transient_flow.md#results)): Where a table drives the flow the estimate is rougher: it takes a bend of the table for an error. Of 240 random ramps, pulses and sines it, or the warning below, named 141 of the 145 more than 5 % off, where at most 2 % should pass (the other four, slow ramps, were 6 to 8 % off): registered, not met. It spoke up for 5 of the 26 within 1 %, one of them with a moving wall, where none should: registered, not met.
  - **Cause:** "it takes a bend of the table for an error"
  - **Next action:** not documented
  - **Impact:** Transient flow documents (`flow.transient_navier_stokes2d`, `flow.transient_navier_stokes3d`): not established: "it, or the warning below, named 141 of the 145 more than 5 % off"
- **Item** ([Validation](../packages/simcase/transient_flow.md#validation)): The Schäfer–Turek 2D-2 benchmark (Re 100, flow around a cylinder) needs a parabolic inflow. A document can write it since 2026-12-23 (`fully_developed`); these runs were made before, through the engine API on the document mesh route, outside CI. On the registered mesh (element size 0.04 m, a 0.0125 m control on the wake, about 25 edges on the cylinder) the Strouhal number is inside its published range, but the force maxima fall below theirs (registered, not met). A post hoc run that only adds a fluid square with its own control around the cylinder (64 edges on it) brings the drag maximum inside its range and the lift maximum to within 0.004 of it:
  - **Cause:** "A post hoc run that only adds a fluid square with its own control around the cylinder (64 edges on it) brings the drag maximum inside its range and the lift maximum to within 0.004 of it"
  - **Next action:** "To refine near a wall, add a fluid feature around it with its own control"
  - **Impact:** Transient flow documents (`flow.transient_navier_stokes2d`, `flow.transient_navier_stokes3d`): not established: "the force maxima fall below theirs"

### [uncertainty.md](../packages/simcase/uncertainty.md)

- **Item** ([Validation](../packages/simcase/uncertainty.md#validation)): check: G6 Latin hypercube N = 256, R = 4; threshold: mean ≤ 0.01 σ, std ≤ 0.02, P(T > 322 K) ≤ 0.02; measured: 1.6e-3 σ; **0.0204, registered, not met**; 3.8e-3
  - **Cause:** "The miss is the estimate's random error at N = 256, R = 4, not a bias"
  - **Next action:** "This was measured after the registration; the verdict does not change, and the threshold stays."
  - **Impact:** Uncertainty and sensitivity analysis: not established: "std ≤ 0.02"
- **Item** ([Validation](../packages/simcase/uncertainty.md#validation)): G6's standard deviation is 0.0204 against the registered 0.02: registered, not met. The exact σ_Y was checked against 2e7 Monte Carlo samples, and the registered seed is kept. The miss is the estimate's random error at N = 256, R = 4, not a bias: `studies/uncertainty_g6_attribution.py` ran the slab's exact output as a callable with G6's design over 400 seeds. Seed 31 reproduces −0.0204. The estimate's bias is −0.0016 ± 0.0009 and its spread is 0.018 (one replicate's: 0.036), so 31.5 % of seeds miss 0.02. This was measured after the registration; the verdict does not change, and the threshold stays.
  - **Cause:** "The miss is the estimate's random error at N = 256, R = 4, not a bias"
  - **Next action:** "This was measured after the registration; the verdict does not change, and the threshold stays."
  - **Impact:** Uncertainty and sensitivity analysis: not established: "G6's standard deviation is 0.0204 against the registered 0.02"
- **Item** ([The surrogate and the ranking](../packages/simcase/uncertainty.md#the-surrogate-and-the-ranking)): Gate: P3s; Check: the same, sampling; the check; Threshold: ≤ 0.5 % at N = 4096, R = 8; ≤ 2 % at N = 512, R = 4; "disagrees" on both; Measured (both kernels): N = 4096: mean 4.6e-5, SD 3.3e-4, met; N = 512: mean met, **SD 0.0263, registered, not met**; disagrees on mean and std: met
  - **Cause:** "the estimate's random error at that size, 0.0263 with the registered seed"
  - **Next action:** not documented
  - **Impact:** Uncertainty and sensitivity analysis: not established: "≤ 2 % at N = 512, R = 4"
- **Item** ([The surrogate and the ranking](../packages/simcase/uncertainty.md#the-surrogate-and-the-ranking)): Gate: P6; Check: delta against samples where not flagged: P1, P4b, 20 unflagged P5 models; Threshold: no "disagrees"; Measured (both kernels): P1 and P4b none; **P5 seed 16 disagrees on the SD (ratio 0.920), registered, not met**
  - **Cause:** "P5's seed 16 has an off-diagonal B term that no axis step and not the output's direction see"
  - **Next action:** not documented
  - **Impact:** Uncertainty and sensitivity analysis: not established: "delta against samples where not flagged"
- **Item** ([The surrogate and the ranking](../packages/simcase/uncertainty.md#the-surrogate-and-the-ranking)): Gate: H1, H2, H3; Check: 300 held-out functions per group: A (random centres) and B (centres 0); Threshold: flagged gentle ≤ 0.10 N + 3 √(0.09 N); unflagged severe ≤ 0.05 N + 3 √(0.0475 N); middle reported; Measured (both kernels): A: gentle 4 of 85 flagged, severe 0 of 68 missed, middle 114 of 147 flagged: met. B: gentle 5 of 88 flagged, met; **H2: 11 of 69 severe missed against 8.88 (the 11 withheld count as missed), registered, not met**; middle 119 of 143
  - **Cause:** "all 11 withheld functions are in group B, with every term 1/(1 + x²). At centre 0 that term's slope is 0, so the linear SD is 0 and the surrogate is withheld, with no flag warning"
  - **Next action:** not documented
  - **Impact:** Uncertainty and sensitivity analysis: not established: "unflagged severe ≤ 0.05 N + 3 √(0.0475 N)"

### [verification_documents.md](../packages/simcase/verification_documents.md)

- **Item** ([The electron lens](../packages/simcase/verification_documents.md#the-electron-lens)): Criterion, fixed before the run: K12-b: focus within 3 % of 1.24 D from the middle; Measured, plates to ±1.5 D: 1.393 D, +12.4 %; Verdict: **registered, not met**; Plates to ±3 D, *post hoc*: 1.207 D, −2.7 %
  - **Cause:** "The plates were too short: the lens field between flat plates still reaches their ends at 1.5 D."
  - **Next action:** "No change of the software follows."
  - **Impact:** Published problems as documents: not established: "K12-b: focus within 3 % of 1.24 D from the middle"

### [waveguide_tutorial.md](../packages/simcase/waveguide_tutorial.md)

- **Item** ([What the run estimates](../packages/simcase/waveguide_tutorial.md#what-the-run-estimates)): Two guides that lost a mode of b below 0.02 were not told. The first count of possible modes took the width between planes of symmetry for that of the box and told 107 of 169 guides that had lost none (**registered, not met**).
  - **Cause:** "The first count of possible modes took the width between planes of symmetry for that of the box"
  - **Next action:** not documented
  - **Impact:** Tutorial: analyse your own waveguide: not established: "told 107 of 169 guides that had lost none"
- **Item** ([What the run estimates](../packages/simcase/waveguide_tutorial.md#what-the-run-estimates)): An independent review solved 118 guides of other shapes (ribs, two cores, a cover of a lower index, silicon wires) in small and large boxes. Of 38 right within 0.01, 2 were warned, both of two cores, and of 6 that had lost a mode 1, a silicon wire, was not told. Side walls close to a rib went unnoticed, so the rule for its slab above was added and judged on 100 new ribs: all 28 with b off by more than 0.05 were told (the earlier rule missed 10), and 2 of the 30 within 0.01 were warned, as by the earlier rule. A second review solved ribs of its own. Of 37 vector and scalar modes within 0.01, 6 were warned, all vector ones (**registered, not met**: at most 5 % warned in vain): noise in a component that the mode hardly has had been taken for a tail.
  - **Cause:** "noise in a component that the mode hardly has had been taken for a tail"
  - **Next action:** not documented
  - **Impact:** Tutorial: analyse your own waveguide: not established: "at most 5 % warned in vain"
- **Item** ([What the run estimates](../packages/simcase/waveguide_tutorial.md#what-the-run-estimates)): With the strip above, a new sample of vector ribs and other shapes was judged. Of 13 modes off by more than 0.05, 2 were not told, at 0.052 and 0.054 (**registered, not met**: none untold); the rule estimates the error from the field and has no margin at the threshold itself. 4 of the 104 within 0.01 were warned, and of 7 round fibres off by more than 0.05 all were told. Ribs alone are warned in vain more often: on 105 vector ribs of another sample all 9 that were off were told, and 5 of the 49 within 0.01 were warned (9 by the earlier rule).
  - **Cause:** "the rule estimates the error from the field and has no margin at the threshold itself"
  - **Next action:** not documented
  - **Impact:** Tutorial: analyse your own waveguide: not established: "none untold"

### [workspace.md](../packages/simcase/workspace.md)

- **Item** ([2D physics](../packages/simcase/workspace.md#2d-physics)): The boundary force is the direct integral of the stress on the edges. On an axisymmetric component the summary's `reaction_force` is the engine's consistent nodal reaction instead. The two differ in two ways: `reaction_force` counts a corner's held degrees of freedom in every name it belongs to, so their sums differ by definition; and where an inlet meets a no-slip wall the shear is singular, so the wall force does not converge as the mesh is refined (the shipped pipe's wall, direct integral: 5.62e-5 N at 0.4 mm, 5.83e-5 N at 0.2 mm, 5.95e-5 N at 0.1 mm, 6.16e-5 N at 0.05 mm). Registered, not met (2026-12-22, measured again on 2026-12-23 after the inlet flow correction): the force on each prescribed name of the shipped pipe against `reaction_force` within 1e-8 (measured 3.6e-2 at the inlet, 7.5e-2 at the wall, 0.24 at the outlet), and the equilibrium of the boundary forces within 1e-8 of the largest (measured 8.3e-3 for the channel past a post, 3.3e-3 for the pipe); for planar Couette flow the forces are the closed forms within 1e-15 and balance to 1e-16.
  - **Cause:** "`reaction_force` counts a corner's held degrees of freedom in every name it belongs to, so their sums differ by definition; and where an inlet meets a no-slip wall the shear is singular, so the wall force does not converge as the mesh is refined"
  - **Next action:** not documented
  - **Impact:** Experimental model workspace: not established: "against `reaction_force` within 1e-8"
- **Item** ([2D physics](../packages/simcase/workspace.md#2d-physics)): Registered, not met (2026-12-22): the Couette record fixture against its float32 maps within 1e-6 of each map's largest entry under the Haswell, Sandybridge, Nehalem and Prescott kernels (measured up to 1.3), because u_y and the pressure are exactly zero in the closed form and the record holds round-off only; against the flow's scales (the largest speed, μ U / L) it agrees within 2.2e-14.
  - **Cause:** "u_y and the pressure are exactly zero in the closed form and the record holds round-off only"
  - **Next action:** not documented
  - **Impact:** Experimental model workspace: not established: "the Couette record fixture against its float32 maps within 1e-6"
- **Item** ([Two runs compared on the 2D pages](../packages/simcase/workspace.md#two-runs-compared-on-the-2d-pages)): - Stokes flow with the inlet velocity doubled is linear: every boundary flow rate of b is twice a's within 1e-9. Registered, not met (2026-12-25): the difference field equal to a's field within 1e-9. The records keep fields in float32, so b − a of two float32 arrays differs from a's array by float32 rounding; post hoc, it agrees within 2^-23 of |a| + |b|.
  - **Cause:** "The records keep fields in float32, so b − a of two float32 arrays differs from a's array by float32 rounding"
  - **Next action:** not documented
  - **Impact:** Experimental model workspace: not established: "the difference field equal to a's field within 1e-9"
- **Item** ([Flow in time on the 2D page](../packages/simcase/workspace.md#flow-in-time-on-the-2d-page)): Registered, not met (2026-12-23): the record fixture's float64 numbers within 1e-9 of each value's own size under every kernel. The two normalized residuals (the Newton residual, about 1e-12, and the mass-balance residual, about 1e-16) are round-off, and under Haswell, Sandybridge, Nehalem and Prescott they differ from the fixture's (SkylakeX) by 1.0 to 3.25 times their own size; every other number agrees within 2.4e-14, the float32 maps within 5.6e-15. Measured against their normalization (1), post hoc, the residuals agree within 1.9e-12.
  - **Cause:** "The two normalized residuals (the Newton residual, about 1e-12, and the mass-balance residual, about 1e-16) are round-off"
  - **Next action:** not documented
  - **Impact:** Experimental model workspace: not established: "the record fixture's float64 numbers within 1e-9 of each value's own size under every kernel"
- **Item** ([3D frames](../packages/simcase/workspace.md#3d-frames)): - a space grid of 16 × 16 bays and 10 storeys split into 24 parts per member (199,920 galerkin members), four runs: the model is drawn a median 0.7 s after the check answers, and a pointer pick takes at most 3.1 ms. **Registered, not met**: the check takes a median 7.3 s, 6.8 to 9.6 s (bound 5 s), and opening to a drawn model 8.2 s (bound 5 s). On the server the check is 2.7 s of reading the document and 2.8 s of building the galerkin members; the rest is sending and reading its answer;
  - **Cause:** "On the server the check is 2.7 s of reading the document and 2.8 s of building the galerkin members"
  - **Next action:** not documented
  - **Impact:** Experimental model workspace: not established: "the check takes a median 7.3 s, 6.8 to 9.6 s (bound 5 s)"
- **Item** ([3D frames](../packages/simcase/workspace.md#3d-frames)): - at the registered run bound of 23,000, a grid of 25 × 24 bays and 12 storeys (22,788 members), four runs: **registered, not met**, a static run from **Run** to drawn results takes a median 61.4 s, 54.2 to 62.1 s (bound 60 s), of which the solve in its child process is 54.0 s; six modes take 104.7 s (bound 120 s); the results are drawn 2.0 s (static) and 1.8 s (modes) after the record arrives (bound 5 s). The run bound was set from runs through the route without the page (23,725 members in 55.0 s); the page adds the child's start, the polling and the drawing. After this measurement the bound was lowered to 21,000 (a choice made after it; the gate is not judged again). For information, through the page 21,900 members took a median 57.0 s, and the grid of 24 × 22 bays and 12 storeys (20,124 members) 50.7 s static and 86.7 s for six modes (three runs).
  - **Cause:** "the page adds the child's start, the polling and the drawing"
  - **Next action:** "the bound was lowered to 21,000 (a choice made after it; the gate is not judged again)"
  - **Impact:** Experimental model workspace: not established: "a static run from **Run** to drawn results takes a median 61.4 s"
- **Item** ([Particles and rays](../packages/simcase/workspace.md#particles-and-rays)): Registered, not met (2026-12-23): one move of the time slider within 100 ms (median) with 400,000 points drawn, on that machine. Seven sessions of 21 moves gave medians of 76 to 108 ms, two of them above 100 ms, and single moves up to 215 ms. Drawing the lines without a graphics card takes most of it; not measured with one.
  - **Cause:** "Drawing the lines without a graphics card takes most of it"
  - **Next action:** not documented
  - **Impact:** Experimental model workspace: not established: "one move of the time slider within 100 ms (median) with 400,000 points drawn"

## docs

### [reference-comparisons.md](../reference-comparisons.md)

- **Item** ([Studio 3D heat cards](../reference-comparisons.md#studio-3d-heat-cards)): Check: G1; Comparison: card 1 gap to the reference at h = 10 µm; Gate: 1e-2; Result: **not met** (1.7e-2 to 4.0e-2); now reported only
  - **Cause:** "G1 and G2 fail because the card's meshes resolve the 10 µm oxide with one or two tetrahedron layers."
  - **Next action:** not documented
  - **Impact:** Reference-tool comparisons: not established: "card 1 gap to the reference at h = 10 µm; Gate: 1e-2; Result: **not met** (1.7e-2 to 4.0e-2)"
- **Item** ([Studio 3D heat cards](../reference-comparisons.md#studio-3d-heat-cards)): Check: G2; Comparison: card 1 gap ratio e(10 µm) / e(40 µm); Gate: 0.5; Result: **not met** for one of four quantities (0.73); now reported only
  - **Cause:** "G1 and G2 fail because the card's meshes resolve the 10 µm oxide with one or two tetrahedron layers."
  - **Next action:** not documented
  - **Impact:** Reference-tool comparisons: not established: "card 1 gap ratio e(10 µm) / e(40 µm); Gate: 0.5; Result: **not met** for one of four quantities (0.73)"
- **Item** ([Studio 3D heat cards](../reference-comparisons.md#studio-3d-heat-cards)): Check: X2′; Comparison: card 1 with the oxide and via refined to 3.4, 2.4, 1.7 µm: e(1.7 µm) and e(1.7) / e(3.4); Gate: 1e-2; 0.5; Result: **not met** for three of four quantities (1.2e-2 to 1.3e-2; 0.62 to 0.65); test removed
  - **Cause:** "X2′ fails because the Si next to the via stays at 40 µm."
  - **Next action:** not documented
  - **Impact:** Reference-tool comparisons: not established: "card 1 with the oxide and via refined to 3.4, 2.4, 1.7 µm: e(1.7 µm) and e(1.7) / e(3.4); Gate: 1e-2; 0.5"

## validation

### [platform-tests.md](platform-tests.md)

- **Item** ([The platform's rounding](platform-tests.md#the-platforms-rounding)): Test: `tests/galerkin/test_transient_heat_relaxes_to_ambient.py::test_a_body_cooled_to_its_ambient_runs_through`; Platform: macOS; Registered criterion: step imbalance within 4 eps of the balance's own summands; Measured there: 6.8 eps at step 48 (2.4e5 s); Linux: 0.39 eps; Verdict: registered, not met (macOS)
  - **Cause:** "the test's bound leaves no room for the rounding of another BLAS, LAPACK or SuperLU build"
  - **Next action:** "such bounds and the first row's factor of 4 are still to be decided"
  - **Impact:** macOS and Windows test results: not established: "Measured there: 6.8 eps at step 48 (2.4e5 s)"
- **Item** ([The platform's rounding](platform-tests.md#the-platforms-rounding)): Test: `tests/galerkin/test_transient_heat_relaxes_to_ambient.py::test_short_steps_after_the_body_has_relaxed_run_through`; Platform: macOS; Registered criterion: the same run, then 20 short steps; Measured there: stops at step 48, as above; Linux: passes; Verdict: registered, not met (macOS)
  - **Cause:** "the test's bound leaves no room for the rounding of another BLAS, LAPACK or SuperLU build"
  - **Next action:** "such bounds and the first row's factor of 4 are still to be decided"
  - **Impact:** macOS and Windows test results: not established: "Measured there: stops at step 48, as above"
- **Item** ([The platform's rounding](platform-tests.md#the-platforms-rounding)): Test: `tests/galerkin/test_state_space_structure3d.py::test_d2_the_static_response_is_that_of_the_full_model`; Platform: macOS; Registered criterion: max relative difference <= 1e-9 (kappa eps = 8.9e-9, kappa = 4.0e7); Measured there: 2.39e-9; Linux: 2.85e-10; Verdict: registered, not met (macOS)
  - **Cause:** "the test's bound leaves no room for the rounding of another BLAS, LAPACK or SuperLU build"
  - **Next action:** "such bounds and the first row's factor of 4 are still to be decided"
  - **Impact:** macOS and Windows test results: not established: "Measured there: 2.39e-9"
- **Item** ([The platform's rounding](platform-tests.md#the-platforms-rounding)): Test: `tests/galerkin/test_magnetostatics3d_nonlinear.py::test_linear_curve_one_iteration_and_stage_one_linkage`; Platform: macOS; Registered criterion: two direct solves agree to 1e-12; Measured there: 1.29e-12; Linux: 6.2e-13; Verdict: registered, not met (macOS)
  - **Cause:** "the test's bound leaves no room for the rounding of another BLAS, LAPACK or SuperLU build"
  - **Next action:** "such bounds and the first row's factor of 4 are still to be decided"
  - **Impact:** macOS and Windows test results: not established: "Measured there: 1.29e-12"
- **Item** ([The platform's rounding](platform-tests.md#the-platforms-rounding)): Test: `tests/galerkin/test_stokes_direct_acceptance.py::test_a_long_thin_channel`; Platform: macOS; Registered criterion: error <= 1e-15 r + 1e-12 (1.0e-9 at r = 1e6); Measured there: 1.07e-9 and 1.72e-9; Linux: 0.7e-10 to 2.1e-10; Verdict: registered, not met (macOS)
  - **Cause:** "the test's bound leaves no room for the rounding of another BLAS, LAPACK or SuperLU build"
  - **Next action:** "such bounds and the first row's factor of 4 are still to be decided"
  - **Impact:** macOS and Windows test results: not established: "Measured there: 1.07e-9 and 1.72e-9"
- **Item** ([The platform's rounding](platform-tests.md#the-platforms-rounding)): Test: `tests/galerkin/test_substructuring3d.py::test_sound_parts_are_not_refused`; Platform: macOS; Registered criterion: rigid mass ratios 1 to rtol 1e-6; Measured there: 1.5e-6; Linux: 8.2e-7; Verdict: registered, not met (macOS)
  - **Cause:** "the test's bound leaves no room for the rounding of another BLAS, LAPACK or SuperLU build"
  - **Next action:** "such bounds and the first row's factor of 4 are still to be decided"
  - **Impact:** macOS and Windows test results: not established: "Measured there: 1.5e-6"
- **Item** ([The platform's rounding](platform-tests.md#the-platforms-rounding)): Test: `tests/galerkin/test_static_rounding3d.py::test_a_small_part_is_judged_by_its_own_strain`; Platform: macOS; Registered criterion: the unrefined error >= 1e-2 (the case shown); Measured there: 9.96e-3; Linux: 6.1e-2; Verdict: registered, not met (macOS)
  - **Cause:** "the test's bound leaves no room for the rounding of another BLAS, LAPACK or SuperLU build"
  - **Next action:** "such bounds and the first row's factor of 4 are still to be decided"
  - **Impact:** macOS and Windows test results: not established: "Measured there: 9.96e-3"
- **Item** ([The platform's rounding](platform-tests.md#the-platforms-rounding)): Test: `tests/galerkin/test_plate_shell_rounding.py::test_very_thin_plates_deflect_as_thin_ones_do`; Platform: macOS; Registered criterion: rounding estimate <= 1e-10; Measured there: 1.35e-10; Linux: 5.1e-11; Verdict: registered, not met (macOS)
  - **Cause:** "the test's bound leaves no room for the rounding of another BLAS, LAPACK or SuperLU build"
  - **Next action:** "such bounds and the first row's factor of 4 are still to be decided"
  - **Impact:** macOS and Windows test results: not established: "Measured there: 1.35e-10"
- **Item** ([The platform's rounding](platform-tests.md#the-platforms-rounding)): Test: `tests/galerkin/test_electrostatic_actuation.py::test_b9_units`; Platform: macOS; Registered criterion: unit-scaled path within 1e-9 of the largest; Measured there: 1.07e-9; Linux: 4.6e-11; Verdict: registered, not met (macOS)
  - **Cause:** "the test's bound leaves no room for the rounding of another BLAS, LAPACK or SuperLU build"
  - **Next action:** "such bounds and the first row's factor of 4 are still to be decided"
  - **Impact:** macOS and Windows test results: not established: "Measured there: 1.07e-9"
- **Item** ([The platform's rounding](platform-tests.md#the-platforms-rounding)): Test: `tests/galerkin/test_transient_buoyant_flow.py::test_kelvin_m_a_slow_phase_at_a_few_eps_is_no_rounding_stop`; Platform: macOS; Registered criterion: error <= 5 eps 300 / 3e-12 (0.111); Measured there: 0.192; Linux: within; Verdict: registered, not met (macOS)
  - **Cause:** "the test's bound leaves no room for the rounding of another BLAS, LAPACK or SuperLU build"
  - **Next action:** "such bounds and the first row's factor of 4 are still to be decided"
  - **Impact:** macOS and Windows test results: not established: "Measured there: 0.192"
- **Item** ([The platform's rounding](platform-tests.md#the-platforms-rounding)): Test: `tests/galerkin/test_axisymmetric_tm0_lowfreq.py::test_l1_static_field_on_the_axis_patch`; Platform: macOS; Registered criterion: field within 2 (kl)^2 + 1e-8 of (0, -1); Measured there: 2.03e-8: the held values differ from their gradient lift by a few ulp, which the curl part scales by 1/omega^2; Linux: 3.6e-15: there they agree; 1 ulp of difference gives 6.7e-9 at 1 Hz and 9.4e-5 at 0.01 Hz; Verdict: registered, not met (macOS)
  - **Cause:** "the test's bound leaves no room for the rounding of another BLAS, LAPACK or SuperLU build"
  - **Next action:** "such bounds and the first row's factor of 4 are still to be decided."
  - **Impact:** macOS and Windows test results: not established: "Measured there: 2.03e-8: the held values differ from their gradient lift by a few ulp, which the curl part scales by 1/omega^2"
- **Item** ([The platform's rounding](platform-tests.md#the-platforms-rounding)): Test: `tests/galerkin/test_amg_cycle.py::test_a_scalar_cycle_smooths_its_one_by_one_blocks_bit_for_bit`; Platform: macOS; Registered criterion: the sweep equals PyAMG's bit for bit; Measured there: last bits differ; Linux: equal; Verdict: registered, not met (macOS)
  - **Cause:** "the test's bound leaves no room for the rounding of another BLAS, LAPACK or SuperLU build"
  - **Next action:** "such bounds and the first row's factor of 4 are still to be decided"
  - **Impact:** macOS and Windows test results: not established: "Measured there: last bits differ"
- **Item** ([The platform's rounding](platform-tests.md#the-platforms-rounding)): Test: `tests/galerkin/test_amg_cycle.py::test_the_scalar_sweep_is_used_whatever_the_index_type`; Platform: macOS; Registered criterion: the same; Measured there: last bits differ; Linux: equal; Verdict: registered, not met (macOS)
  - **Cause:** "the test's bound leaves no room for the rounding of another BLAS, LAPACK or SuperLU build"
  - **Next action:** "such bounds and the first row's factor of 4 are still to be decided"
  - **Impact:** macOS and Windows test results: not established: "Measured there: last bits differ"
- **Item** ([The platform's rounding](platform-tests.md#the-platforms-rounding)): Test: `tests/galerkin/test_amg_cycle.py::test_the_heat_and_elastic_preconditioners_use_the_cycle`; Platform: macOS; Registered criterion: the same; Measured there: last bits differ; Linux: equal; Verdict: registered, not met (macOS)
  - **Cause:** "the test's bound leaves no room for the rounding of another BLAS, LAPACK or SuperLU build"
  - **Next action:** "such bounds and the first row's factor of 4 are still to be decided"
  - **Impact:** macOS and Windows test results: not established: "Measured there: last bits differ"
- **Item** ([The platform's rounding](platform-tests.md#the-platforms-rounding)): Test: `tests/simcase/test_thermoelectric_physmat_sigma.py::test_e1_copper_at_450_k`; Platform: macOS; Registered criterion: physmat's copper sigma at 450 K is 36416605.97232337 S/m; Measured there: 36416605.97232338; Linux: 36416605.97232337; Verdict: registered, not met (macOS)
  - **Cause:** "the test's bound leaves no room for the rounding of another BLAS, LAPACK or SuperLU build"
  - **Next action:** "such bounds and the first row's factor of 4 are still to be decided"
  - **Impact:** macOS and Windows test results: not established: "Measured there: 36416605.97232338"
- **Item** ([The platform's rounding](platform-tests.md#the-platforms-rounding)): Test: `tests/galerkin/test_semiconductor_small_signal.py::test_gate_2_the_adjoint_scale_against_the_harmonic_one`; Platform: Windows; Registered criterion: scale ratio <= 1.5; Measured there: 1.5297; Linux: 1.498; Verdict: registered, not met (Windows)
  - **Cause:** "the test's bound leaves no room for the rounding of another BLAS, LAPACK or SuperLU build"
  - **Next action:** "such bounds and the first row's factor of 4 are still to be decided"
  - **Impact:** macOS and Windows test results: not established: "Measured there: 1.5297"
- **Item** ([The platform's rounding](platform-tests.md#the-platforms-rounding)): Test: `tests/galerkin/test_state_space_structure3d.py::test_r1_a_model_that_rounding_has_taken_over_is_refused`; Platform: Windows; Registered criterion: at 1 MPa the model is built with an error estimate below 10; Measured there: refused at 24.4; Linux: below 10; Verdict: registered, not met (Windows)
  - **Cause:** "the test's bound leaves no room for the rounding of another BLAS, LAPACK or SuperLU build"
  - **Next action:** "such bounds and the first row's factor of 4 are still to be decided"
  - **Impact:** macOS and Windows test results: not established: "Measured there: refused at 24.4"
- **Item** ([The platform's rounding](platform-tests.md#the-platforms-rounding)): Test: `tests/simcase/test_studio_frame.py::test_f7_the_record_fixtures_hold`; Platform: Windows; Registered criterion: beam_modes' frequencies within the fixture's tolerance; Measured there: 1.07e-9 apart; Linux: within; Verdict: registered, not met (Windows)
  - **Cause:** "the test's bound leaves no room for the rounding of another BLAS, LAPACK or SuperLU build"
  - **Next action:** "such bounds and the first row's factor of 4 are still to be decided"
  - **Impact:** macOS and Windows test results: not established: "Measured there: 1.07e-9 apart"
- **Item** ([The platform's rounding](platform-tests.md#the-platforms-rounding)): Test: `tests/simcase/test_studio_shell.py::test_p2_p_the_route_is_simcase_run_and_its_record_the_result`; Platform: macOS; Registered criterion: the route within 20 s; Measured there: 21.7 s; Linux: within; Verdict: registered, not met (macOS)
  - **Cause:** "the test's bound leaves no room for the rounding of another BLAS, LAPACK or SuperLU build"
  - **Next action:** "such bounds and the first row's factor of 4 are still to be decided"
  - **Impact:** macOS and Windows test results: not established: "Measured there: 21.7 s"
- **Item** ([The mesher's rounding](platform-tests.md#the-meshers-rounding)): Test: `tests/simcase/test_mechanics_regions.py::test_r4_lame_thick_cylinder_converges_at_second_order`; Platform: macOS, Windows; Registered criterion: orders >= 1.8; Measured there: 1.73 (macOS), 1.75 (Windows); Linux: 1.89; Verdict: registered, not met (macOS, Windows)
  - **Cause:** "The mesh differs, and so do results that depend on it at the test's precision."
  - **Next action:** "These are measured again once meshes agree across platforms; until then they stay as they are."
  - **Impact:** macOS and Windows test results: not established: "Measured there: 1.73 (macOS), 1.75 (Windows)"
- **Item** ([The mesher's rounding](platform-tests.md#the-meshers-rounding)): Test: `tests/simcase/test_mechanics_connections3d.py::test_the_axial_frequency_of_a_rod_with_a_tip_mass_and_a_spring`; Platform: macOS; Registered criterion: orders >= 1.8; Measured there: 1.75; Linux: >= 1.8; Verdict: registered, not met (macOS)
  - **Cause:** "The mesh differs, and so do results that depend on it at the test's precision."
  - **Next action:** "These are measured again once meshes agree across platforms; until then they stay as they are."
  - **Impact:** macOS and Windows test results: not established: "Measured there: 1.75"
- **Item** ([The mesher's rounding](platform-tests.md#the-meshers-rounding)): Test: `tests/simcase/test_flow2d_prescribed_flow.py::test_q3_a_developing_channel_changes_by_less_than_a_percent`; Platform: macOS; Registered criterion: change < 1 %; Measured there: 1.43 %; Linux: 0.88 %; Verdict: registered, not met (macOS)
  - **Cause:** "The mesh differs, and so do results that depend on it at the test's precision."
  - **Next action:** "These are measured again once meshes agree across platforms; until then they stay as they are."
  - **Impact:** macOS and Windows test results: not established: "Measured there: 1.43 %"
- **Item** ([The mesher's rounding](platform-tests.md#the-meshers-rounding)): Test: `tests/simcase/test_mhd2d_user_findings.py::test_the_pressure_drop_between_two_applied_pressures`; Platform: macOS; Registered criterion: second error below half the first; Measured there: 0.0240 against 0.0223; Linux: below; Verdict: registered, not met (macOS)
  - **Cause:** "The mesh differs, and so do results that depend on it at the test's precision."
  - **Next action:** "These are measured again once meshes agree across platforms; until then they stay as they are."
  - **Impact:** macOS and Windows test results: not established: "Measured there: 0.0240 against 0.0223"
- **Item** ([The mesher's rounding](platform-tests.md#the-meshers-rounding)): Test: `tests/simcase/test_mhd2d_user_findings.py::test_an_inlet_beside_a_wall_says_that_its_mean_pressure_does_not_converge`; Platform: macOS; Registered criterion: 4.9e-4 within 20 %; Measured there: 7.8e-4; Linux: within; Verdict: registered, not met (macOS)
  - **Cause:** "The mesh differs, and so do results that depend on it at the test's precision."
  - **Next action:** "These are measured again once meshes agree across platforms; until then they stay as they are."
  - **Impact:** macOS and Windows test results: not established: "Measured there: 7.8e-4"
- **Item** ([The mesher's rounding](platform-tests.md#the-meshers-rounding)): Test: `tools/tests/test_warning_guide.py::test_the_skin_depth_run`; Platform: macOS; Registered criterion: 9.42 within 0.02; Measured there: 9.528; Linux: within; Verdict: registered, not met (macOS)
  - **Cause:** "The mesh differs, and so do results that depend on it at the test's precision."
  - **Next action:** "These are measured again once meshes agree across platforms; until then they stay as they are."
  - **Impact:** macOS and Windows test results: not established: "Measured there: 9.528"
- **Item** ([The mesher's rounding](platform-tests.md#the-meshers-rounding)): Test: `tools/tests/test_warning_guide.py::test_the_sliding_contact_run`; Platform: macOS; Registered criterion: 5.49 within 0.01; Measured there: 5.473; Linux: within; Verdict: registered, not met (macOS)
  - **Cause:** "The mesh differs, and so do results that depend on it at the test's precision."
  - **Next action:** "These are measured again once meshes agree across platforms; until then they stay as they are."
  - **Impact:** macOS and Windows test results: not established: "Measured there: 5.473"
- **Item** ([The mesher's rounding](platform-tests.md#the-meshers-rounding)): Test: `tools/tests/test_engine_guides.py::test_elastic_arm`; Platform: macOS; Registered criterion: 22.3 MPa within 1 %; Measured there: 23.08 MPa; Linux: within; Verdict: registered, not met (macOS)
  - **Cause:** "The mesh differs, and so do results that depend on it at the test's precision."
  - **Next action:** "These are measured again once meshes agree across platforms; until then they stay as they are."
  - **Impact:** macOS and Windows test results: not established: "Measured there: 23.08 MPa"
- **Item** ([The mesher's rounding](platform-tests.md#the-meshers-rounding)): Test: `tests/sipi/test_conductor.py::test_coupled_resistance_refinement_and_return_currents`; Platform: macOS; Registered criterion: coarse against fine < 5 %; Measured there: 5.05 %; Linux: 4.09 %; Verdict: registered, not met (macOS)
  - **Cause:** "The mesh differs, and so do results that depend on it at the test's precision."
  - **Next action:** "These are measured again once meshes agree across platforms; until then they stay as they are."
  - **Impact:** macOS and Windows test results: not established: "Measured there: 5.05 %"
- **Item** ([The mesher's rounding](platform-tests.md#the-meshers-rounding)): Test: `tests/sipi/test_roughness.py::test_coupled_r_and_internal_l_refinement`; Platform: macOS; Registered criterion: coarse against fine < 5 %; Measured there: 5.05 %; Linux: below; Verdict: registered, not met (macOS)
  - **Cause:** "The mesh differs, and so do results that depend on it at the test's precision."
  - **Next action:** "These are measured again once meshes agree across platforms; until then they stay as they are."
  - **Impact:** macOS and Windows test results: not established: "Measured there: 5.05 %"
- **Item** ([The mesher's rounding](platform-tests.md#the-meshers-rounding)): Test: `tests/simcase/test_em_electrostatic_actuation2d.py::test_a_soft_block_with_corners_keeps_its_limit_and_warns`; Platform: macOS; Registered criterion: its warning codes; Measured there: W-ACTUATION-EARLY-INSTABILITY as well: the loss of stability counted on a state before the voltage maximum; Linux: the loss at the voltage maximum, 1439.75 V, whose lowest stiffness eigenvalue is -3.4e-10 (1.4e-2 one state before); Verdict: registered, not met (macOS)
  - **Cause:** "The mesh differs, and so do results that depend on it at the test's precision."
  - **Next action:** "These are measured again once meshes agree across platforms; until then they stay as they are."
  - **Impact:** macOS and Windows test results: not established: "Measured there: W-ACTUATION-EARLY-INSTABILITY as well: the loss of stability counted on a state before the voltage maximum"
- **Item** ([The mesher's rounding](platform-tests.md#the-meshers-rounding)): Test: `tests/simcase/test_homogenization_mesh_warning.py::test_two_errors_that_cancel_are_told`; Platform: macOS; Registered criterion: the warning names the effective stiffness; Measured there: names the shear modulus yz; Linux: as registered; Verdict: registered, not met (macOS)
  - **Cause:** "The mesh differs, and so do results that depend on it at the test's precision."
  - **Next action:** "These are measured again once meshes agree across platforms; until then they stay as they are."
  - **Impact:** macOS and Windows test results: not established: "Measured there: names the shear modulus yz"
- **Item** ([The mesher's rounding](platform-tests.md#the-meshers-rounding)): Test: `tests/galerkin/test_cyclic_symmetry3d.py::test_a16_how_slender_a_ring_may_be`; Platform: Windows; Registered criterion: the slender ring warns; Measured there: refused instead; Linux: warns; Verdict: registered, not met (Windows)
  - **Cause:** "The mesh differs, and so do results that depend on it at the test's precision."
  - **Next action:** "These are measured again once meshes agree across platforms; until then they stay as they are."
  - **Impact:** macOS and Windows test results: not established: "Measured there: refused instead"
- **Item** ([The mesher's rounding](platform-tests.md#the-meshers-rounding)): Test: `tests/galerkin/test_frame3d_nonlinear_control.py::test_an_arch_bifurcation_is_placed_and_classified_on_coarse_steps`; Platform: Windows; Registered criterion: bifurcation within 1e-5; Measured there: 2.3e-5; Linux: within; Verdict: registered, not met (Windows)
  - **Cause:** "The mesh differs, and so do results that depend on it at the test's precision."
  - **Next action:** "These are measured again once meshes agree across platforms; until then they stay as they are."
  - **Impact:** macOS and Windows test results: not established: "Measured there: 2.3e-5"
- **Item** ([The mesher's rounding](platform-tests.md#the-meshers-rounding)): Test: `tests/meshine/test_refine_cost.py::test_the_old_implementations_give_the_same_mesh`; Platform: macOS, Windows; Registered criterion: conforming Delaunay (1000-gon in a box); Measured there: 1 edge over; Linux: 0; Verdict: registered, not met (macOS, Windows)
  - **Cause:** "The mesh differs, and so do results that depend on it at the test's precision."
  - **Next action:** "These are measured again once meshes agree across platforms; until then they stay as they are."
  - **Impact:** macOS and Windows test results: not established: "Measured there: 1 edge over"
- **Item** ([The mesher's rounding](platform-tests.md#the-meshers-rounding)): Test: `tests/meshine/test_delaunay_final_mesh.py::test_m3_m4_m5_counts_quality_and_unchanged_meshes`; Platform: macOS; Registered criterion: the holes mesh unchanged; Measured there: changed; Linux: unchanged; Verdict: registered, not met (macOS)
  - **Cause:** "The mesh differs, and so do results that depend on it at the test's precision."
  - **Next action:** "These are measured again once meshes agree across platforms; until then they stay as they are."
  - **Impact:** macOS and Windows test results: not established: "Measured there: changed"
- **Item** ([The mesher's rounding](platform-tests.md#the-meshers-rounding)): Test: `tests/galerkin/test_crosscheck_skfem_fracture2d.py::test_stored_skfem_crack_tip_integrals`; Platform: macOS, Windows; Registered criterion: the stored mesh's fingerprint; Measured there: 25174 (macOS), 25075 (Windows) nodes; Linux: 25083; Verdict: registered, not met (macOS, Windows)
  - **Cause:** "The mesh differs, and so do results that depend on it at the test's precision."
  - **Next action:** "These are measured again once meshes agree across platforms; until then they stay as they are."
  - **Impact:** macOS and Windows test results: not established: "Measured there: 25174 (macOS), 25075 (Windows) nodes"
- **Item** ([The mesher's rounding](platform-tests.md#the-meshers-rounding)): Test: `tests/galerkin/test_crosscheck_circuit_eddy_current3d.py::test_v9_getdp_on_the_same_mesh`; Platform: macOS; Registered criterion: wire current within 1e-8 of GetDP; Measured there: 3.2e-7 (another mesh); Linux: 4.7e-13; Verdict: registered, not met (macOS)
  - **Cause:** "The mesh differs, and so do results that depend on it at the test's precision."
  - **Next action:** "These are measured again once meshes agree across platforms; until then they stay as they are."
  - **Impact:** macOS and Windows test results: not established: "Measured there: 3.2e-7 (another mesh)"
- **Item** ([The mesher's rounding](platform-tests.md#the-meshers-rounding)): Test: `tests/simcase/test_richards2d_two_mesh_references.py::test_the_two_mesh_references_reproduce`; Platform: macOS; Registered criterion: the stored error to 1e-9; Measured there: 0.2273 against 0.2298; Linux: equal; Verdict: registered, not met (macOS)
  - **Cause:** "The mesh differs, and so do results that depend on it at the test's precision."
  - **Next action:** "These are measured again once meshes agree across platforms; until then they stay as they are."
  - **Impact:** macOS and Windows test results: not established: "Measured there: 0.2273 against 0.2298"
- **Item** ([The mesher's rounding](platform-tests.md#the-meshers-rounding)): Test: `tests/simcase/test_electrochemistry_step_halving.py::test_a2_a_long_step_after_a_short_first_step_is_judged_and_warns`; Platform: macOS; Registered criterion: its currents printed to 4 digits; Measured there: another 4th digit; Linux: as printed; Verdict: registered, not met (macOS)
  - **Cause:** "The mesh differs, and so do results that depend on it at the test's precision."
  - **Next action:** "These are measured again once meshes agree across platforms; until then they stay as they are."
  - **Impact:** macOS and Windows test results: not established: "Measured there: another 4th digit"
- **Item** ([The mesher's rounding](platform-tests.md#the-meshers-rounding)): Test: `tests/simcase/test_electrochemistry_step_halving.py::test_a5_a_coarse_unique_step_is_named_as_possibly_coarse`; Platform: macOS; Registered criterion: the same; Measured there: another 4th digit; Linux: as printed; Verdict: registered, not met (macOS)
  - **Cause:** "The mesh differs, and so do results that depend on it at the test's precision."
  - **Next action:** "These are measured again once meshes agree across platforms; until then they stay as they are."
  - **Impact:** macOS and Windows test results: not established: "Measured there: another 4th digit"
- **Item** ([Decisions pending](platform-tests.md#decisions-pending)): Test: `tests/simcase/test_richards2d_recheck_references.py::test_the_recheck_references_reproduce`; Platform: macOS; Registered criterion: C10's stored e; Measured there: 0.00979 against 0.1199; Linux: equal; Verdict: registered, not met (macOS)
  - **Cause:** "A product decision or other work is pending"
  - **Next action:** "Each is kept until the decision is made."
  - **Impact:** macOS and Windows test results: not established: "Measured there: 0.00979 against 0.1199"
- **Item** ([Decisions pending](platform-tests.md#decisions-pending)): Test: `tests/simcase/test_richards2d_review_atmospheric.py::test_ak21_the_stall_beside_clay_loam_names_air_entry_head`; Platform: macOS; Registered criterion: refused at the stall; Measured there: not refused; Linux: refused; Verdict: registered, not met (macOS)
  - **Cause:** "A product decision or other work is pending"
  - **Next action:** "Each is kept until the decision is made."
  - **Impact:** macOS and Windows test results: not established: "Measured there: not refused"
- **Item** ([Decisions pending](platform-tests.md#decisions-pending)): Test: `tests/simcase/test_richards2d_step_check.py::test_the_warning_comes_first_whatever_the_share`; Platform: macOS; Registered criterion: each large change's shares above the limit; Measured there: not all: the bottom inflow's estimate passes 0.03 with a share of 7e-9; Linux: all: the bottom inflow's estimate is 0.026 (share 7e-9), at the onset of drainage, which the coarse run's own halving decides; Verdict: registered, not met (macOS)
  - **Cause:** "A product decision or other work is pending"
  - **Next action:** "Each is kept until the decision is made."
  - **Impact:** macOS and Windows test results: not established: "Measured there: not all: the bottom inflow's estimate passes 0.03 with a share of 7e-9"
- **Item** ([Decisions pending](platform-tests.md#decisions-pending)): Test: `tests/simcase/test_electrochemistry_start_review.py::test_a_restart_that_reaches_a_clearly_negative_concentration_is_refused`; Platform: macOS; Registered criterion: the 10 s step from 0 V is refused; Measured there: warned (the first attempt converged); Linux: refused; Verdict: registered, not met (macOS)
  - **Cause:** "A product decision or other work is pending"
  - **Next action:** "Each is kept until the decision is made."
  - **Impact:** macOS and Windows test results: not established: "Measured there: warned (the first attempt converged)"
- **Item** ([Decisions pending](platform-tests.md#decisions-pending)): Test: `tests/simcase/test_thermoelectric3d_documents.py::test_k4_an_interval_of_thermal_runaway_is_named`; Platform: macOS; Registered criterion: E-OUTSIDE-VALID; Measured there: E-LOOP-DIVERGED: from Newton step 45 on, the longer trial steps leave the table and steps of 3e-5 to 6e-5 of the Newton step are taken, up to the limit of 50; Linux: E-OUTSIDE-VALID: at step 20 every halving, the shortest included, leaves the table; Verdict: registered, not met (macOS)
  - **Cause:** "A product decision or other work is pending"
  - **Next action:** "Each is kept until the decision is made."
  - **Impact:** macOS and Windows test results: not established: "Measured there: E-LOOP-DIVERGED: from Newton step 45 on, the longer trial steps leave the table and steps of 3e-5 to 6e-5 of the Newton step are taken, up to the limit of 50"
- **Item** ([Decisions pending](platform-tests.md#decisions-pending)): Test: `tests/simcase/test_studio_finite_plasticity3d.py::test_w1_the_p1_warning_at_the_element_order`; Platform: macOS; Registered criterion: two warnings; Measured there: one (rounding decides a halving); Linux: two; Verdict: registered, not met (macOS)
  - **Cause:** "A product decision or other work is pending"
  - **Next action:** "Each is kept until the decision is made."
  - **Impact:** macOS and Windows test results: not established: "Measured there: one (rounding decides a halving)"
- **Item** ([Decisions pending](platform-tests.md#decisions-pending)): Test: `tests/galerkin/test_compressible_flow_boundaries.py::test_a_shock_held_at_the_exit_is_warned_and_a_stop_at_the_inlet_says_why`; Platform: Windows; Registered criterion: the run stops and names the inlet; Measured there: runs to its end; Linux: stops at 0.858 s; Verdict: registered, not met (Windows)
  - **Cause:** "A product decision or other work is pending"
  - **Next action:** "Each is kept until the decision is made."
  - **Impact:** macOS and Windows test results: not established: "Measured there: runs to its end"
- **Item** ([Decisions pending](platform-tests.md#decisions-pending)): Test: `tests/simcase/test_studio_cad_memory.py::test_the_watchdog_refuses_a_child_that_allocates_past_its_limit`; Platform: macOS; Registered criterion: peak_mb within the watchdog's threshold + 55 MB; Measured there: 378.9 to 429 MB against 376; Linux: within; Verdict: registered, not met (macOS)
  - **Cause:** "A product decision or other work is pending"
  - **Next action:** "Each is kept until the decision is made."
  - **Impact:** macOS and Windows test results: not established: "Measured there: 378.9 to 429 MB against 376"
- **Item** ([Decisions pending](platform-tests.md#decisions-pending)): Test: `tests/simcase/test_cad_modes_corpus.py::test_corpus_is_what_its_builder_writes`; Platform: Windows; Registered criterion: the corpus as stored; Measured there: a backslash record path; Linux: equal; Verdict: registered, not met (Windows)
  - **Cause:** "A product decision or other work is pending"
  - **Next action:** "Each is kept until the decision is made."
  - **Impact:** macOS and Windows test results: not established: "Measured there: a backslash record path"
- **Item** ([Decisions pending](platform-tests.md#decisions-pending)): Test: `tools/tests/test_examples_smoke.py::test_example_runs[simcase/busbar_losses.py]`; Platform: macOS; Registered criterion: busbar_losses.py within 900 s; Measured there: above 900 s; Linux: 232 s; Verdict: registered, not met (macOS)
  - **Cause:** "A product decision or other work is pending"
  - **Next action:** "Each is kept until the decision is made."
  - **Impact:** macOS and Windows test results: not established: "Measured there: above 900 s"

## Lines that describe the convention

- **Line** ([Registered criteria not met](../development/documentation.md#registered-criteria-not-met)): A paragraph, list item or table row that records a criterion as not met or not decidable (it contains "not met", "not decidable", "undecidable" or "unmet"; on Korean pages also 미충족, 판정 불가, 미달 or 충족하지 못) must appear in the [register](registered-not-met.md) of its language, and the register may list nothing else. Required CI runs the check; when it fails, it names the page and line. Then run
  - **Why not an item:** Contributor instructions for keeping this register up to date; no result.
- **Line** ([Validation](../packages/galerkin/acoustics3d.md#validation)): `tests/galerkin/test_acoustics3d.py` holds the criteria that are met. The tests that assert the unmet ones as registered are in a separate commit.
  - **Why not an item:** Says where the met and unmet criteria are asserted in tests; the unmet outcomes are listed as their own items.
- **Line** ([Second registration R2: the tube criteria on refined cross-sections](../packages/galerkin/acoustics3d.md#second-registration-r2-the-tube-criteria-on-refined-cross-sections)): R1's (b) order and (d) P2 criteria are not met. They stay on the record and are asserted as registered in a separate commit. R2 is a new registration, made after R1's results. It checks R1's diagnosis of a one-cell cross-section by refining the cross-section too; its results do not turn R1 into a pass.
  - **Why not an item:** Introduces the outcomes listed as their own items.
- **Line** ([Second registration R2: the tube criteria on refined cross-sections](../packages/galerkin/acoustics3d.md#second-registration-r2-the-tube-criteria-on-refined-cross-sections)): The tests are `tests/galerkin/test_acoustics3d_r2.py`, with the unmet criterion in a separate commit.
  - **Why not an item:** Says which test file holds R2 and that the unmet criterion is asserted in a separate commit; the outcome is listed as its own item.
- **Line** ([Third registration R3: the unmet criteria with a documented next step](../packages/galerkin/acoustics3d.md#third-registration-r3-the-unmet-criteria-with-a-documented-next-step)): The criteria above that were registered as not met and named a next step were registered again, with the thresholds they had, before any of the new runs. The next steps had partly been run post hoc already. So each R3 verdict rests on a level not run before, and the values already known are not counted for or against it. The old verdicts above stand as they are; the R3 verdicts answer whether the named next step reaches the registered threshold.
  - **Why not an item:** Introduces the R3 registration; its outcomes are listed as their own items.
- **Line** ([Third registration R3: the unmet criteria with a documented next step](../packages/galerkin/acoustics3d.md#third-registration-r3-the-unmet-criteria-with-a-documented-next-step)): `tests/galerkin/test_acoustics3d_reregistration.py` asserts the met clauses, prints the unmet ones and pins the P1 errors and the C3 levels m = 4, 8 post hoc (not the gates). The study runs are not part of the repository. The R3 runs used OpenBLAS one thread on Linux.
  - **Why not an item:** Says which test file holds R3 and how the unmet clauses are handled; the outcomes are listed as their own items.
- **Line** ([Validation](../packages/galerkin/buckling3d.md#validation)): Steel, E = 200 GPa, ν = 0.3, α = 12e-6 1/K; criteria were fixed before the first run. Criteria marked "registered, not met" are measured and reported, not asserted, and stay as registered. Tests: `tests/galerkin/test_buckling3d*.py`.
  - **Why not an item:** Explains how criteria marked "registered, not met" are handled and where the tests are; the outcomes are listed as their own items.
- **Line** ([Viscous validation (stage 2)](../packages/galerkin/compressible_flow.md#viscous-validation-stage-2)): The tests assert the met clauses only; the assertions of the unmet ones are kept outside the test suite.
  - **Why not an item:** Says where the met and unmet criteria are asserted; the outcomes are listed as their own items.
- **Line** ([Validation](../packages/galerkin/conjugate_heat.md#validation)): The criteria V1–V6 were registered on 2026-12-15 before any run. The scikit-fem values of V5 were stored before this engine computed that case. A criterion that was not met is recorded below with its numbers and is not asserted by the tests; no threshold was changed. Tests: `tests/galerkin/test_conjugate_heat_manufactured.py`, `_plates.py`, `_exponential.py`, `_balance.py` and `_chip.py`, and `tests/galerkin/test_crosscheck_skfem_conjugate_heat.py` (stored scikit-fem values), with the cases in `tests/galerkin/conjugate_heat_cases.py`.
  - **Why not an item:** States how unmet criteria are recorded and where the tests are; the outcomes are listed as their own items.
- **Line** ([Validation](../packages/galerkin/conjugate_heat3d.md#validation)): The criteria V1–V7 were registered on 2026-12-15 before any heat run; the scikit-fem values of V5 were stored before this engine computed that case. A criterion that was not met is recorded with its numbers and is not asserted by the tests; no threshold was changed. Tests: `tests/galerkin/test_conjugate_heat3d_manufactured.py`, `_channels.py`, `_duct_flow.py`, `_balance.py` and `_chip.py`, and `tests/galerkin/test_crosscheck_skfem_conjugate_heat3d.py` (stored scikit-fem values), with the cases in `tests/galerkin/conjugate_heat3d_cases.py`.
  - **Why not an item:** States how unmet criteria are recorded and where the tests are; the outcomes are listed as their own items.
- **Line** ([3D creep on linear tetrahedra (`galerkin._creep3d`, private)](../packages/galerkin/creep.md#3d-creep-on-linear-tetrahedra-galerkin_creep3d-private)): Criteria B1–B7 were registered before the code, with meshes, step counts and the slow mark fixed in advance. `tests/galerkin/test_creep3d.py` checks them; `tests/galerkin/creep3d_cylinder_cases.py` holds the B2 cylinder runs, which assert nothing. Criteria marked "registered, not met" are measured and reported, not asserted, and stay as registered:
  - **Why not an item:** States when criteria B1–B7 were registered, where they are tested and how "registered, not met" is handled; the outcomes are listed as their own items.
- **Line** ([3D creep on linear tetrahedra (`galerkin._creep3d`, private)](../packages/galerkin/creep.md#3d-creep-on-linear-tetrahedra-galerkin_creep3d-private)): The criteria not met keep their registered thresholds; they are measured and reported, not asserted.
  - **Why not an item:** States how unmet criteria are handled (thresholds kept, reported, not asserted); the outcomes are listed as their own items.
- **Line** ([Why B2(b) converges slowly (registered study C1–C3)](../packages/galerkin/creep.md#why-b2b-converges-slowly-registered-study-c1c3)): A separate study was registered before its results to answer one question. Is the slow B2(b) rate the pre-asymptotic range of P1's first-order stress convergence, or a difference between the compared models? The analysis before the results found that, with the B2 supports, Timoshenko's field is an exact 3D solution. Only the polygonal face and the element-mean temperature differ, and both are O(h²) effects. `tests/galerkin/test_creep3d_b2_cause.py` checks it; C3 is registered, not met (measured and reported, not asserted):
  - **Why not an item:** Introduces the outcomes listed as their own items.
- **Line** ([Registered, not met (summary)](../packages/galerkin/creep.md#registered-not-met-summary)): Each criterion below was registered before its results and is not met. It is measured and reported here with its number, and it is not asserted by any test; the thresholds are unchanged.
  - **Why not an item:** Introduces the summary table and states how unmet criteria are handled; each outcome is recorded as its own item in the sections above.
- **Line** ([Stranded coils and current drive](../packages/galerkin/eddy_current_3d.md#stranded-coils-and-current-drive)): The criterion not met is asserted unchanged by `tests/galerkin/test_eddy_current3d_stranded_registered.py`, which fails on purpose and sits in its own commit at the tip of the branch.
  - **Why not an item:** Says where the unmet toroid order criterion is asserted in tests; the outcome itself is listed as its own item.
- **Line** ([Curved edges](../packages/galerkin/electrostatics_p2.md#curved-edges-1)): **Independent cross-check** (registered before the results, compared in C/eps0; `tests/galerkin/test_crosscheck_skfem_electrostatics_p2_curved.py`): stored scikit-fem MeshTri2 isoparametric P2 solves of the same polar meshes, midpoint rule and 6 x 6 Gauss-Duffy rule, for a planar coax (1 to 3) and an axisymmetric spherical capacitor (1 to 3), curved and straight-sided, n = 2, 4, 8, 16. The meshes are the same (order-free hash at every level). Capacitance and vertex potentials agree within the 1e-10 gates at every straight-sided level and every curved level from n = 4 (at most 5.5e-14 and 7.4e-12 V); the coarsest curved coax gives 8.8e-11 and 2.9e-11 V. Two registered gates are not met; they are recorded with their numbers and not asserted, and the gates are unchanged:
  - **Why not an item:** Introduces the outcomes listed as their own items.
- **Line** ([Validation](../packages/galerkin/enclosure_radiation.md#validation)): **V5 and V10 are not met as registered.** The failing comparisons are recorded in the test, not asserted. After the results (post hoc):
  - **Why not an item:** Introduces the outcomes listed as their own items.
- **Line** ([Validation](../packages/galerkin/enclosure_radiation_3d.md#validation)): **W5, W10, W12 at level 1 and W14's finest error in the default tier (level 2) are not met as registered.** With level 3 (`OPENPHYSICS_ENCLOSURE3D_GATES=1`) W14's finest error, 6.15e-3, is within the gate. The failing comparisons are recorded in the test, not asserted. W5: the outer quadrature of a pair sharing an edge stops at the depth limit, so the two directions differ there; the row sums pass. W10: the polyhedral areas differ from the spheres' by O(h²), and the error falls at an order of about 1.9. W12: the open fraction of the outer faces, which reaches the 320 K surroundings, is the first-order error of the hidden row sums (W7).
  - **Why not an item:** Introduces the outcomes listed as their own items.
- **Line** ([Validation](../packages/galerkin/fracture2d.md#validation)): A second registration, also made before its results, checked by `tests/galerkin/test_fracture2d_thermal_retry.py`, does not replace the two unmet rows:
  - **Why not an item:** Introduces a second registration and records no new outcome; the two unmet rows it mentions are covered by the entry for the list introduction above.
- **Line** ([Validation](../packages/galerkin/laminate_crack_band.md#validation)): The criteria were fixed before results, except where a row says post hoc; "registered, not met" marks a criterion measured and reported, not asserted. Tests: `tests/galerkin/test_laminate_crack_band.py`. The material is IM7/8552 with the moduli, strengths and energies of P. P. Camanho, P. Maimí and C. G. Dávila, NASA 20070035071. That report gives no energy for matrix compression; 1.309 kJ/m² is an **assumption**, its shear energy over cos 53°, the first term of eq. 43 of Maimí et al., NASA 20060008658. D is the dissipated energy, G the given one, w t the area of a straight crack.
  - **Why not an item:** Defines what "registered, not met" marks on the page; the unmet criteria are listed above.
- **Line** ([Validation](../packages/galerkin/laminate_failure.md#validation)): The criteria were fixed before results; "registered, not met" marks a criterion measured and reported, not asserted. Tests: `tests/galerkin/test_laminate_failure*.py`. Graphite/epoxy is E1 = 181, E2 = 10.3, G12 = 7.17 GPa, ν12 = 0.28, X = 1500, Yt = 40, Yc = 246, S = 68 MPa.
  - **Why not an item:** Defines what "registered, not met" marks in the table; the unmet criteria are listed above.
- **Line** ([Validation](../packages/galerkin/laminated_plate.md#validation)): The criteria were fixed before results; "registered, not met" marks a criterion measured and reported, not asserted, that stays as registered; "not applicable" marks a registered case found degenerate; "post hoc" marks a change made after a first result. Material M1: E2 = 1 MPa, E1 = 25 E2, G12 = G13 = 0.5 E2, G23 = 0.2 E2, ν12 = 0.25, α = (1, 3)·10⁻⁶ /K, equal plies, k = 5/6; unit square. Errors are relative L2 (w, u) and H1-seminorm (β) errors on a seven-point rule; orders from `rectangle_mesh` n = 32 → 64. Exact fields: `refsol.laminated_plate`. Tests: `tests/galerkin/test_laminated_plate*.py` (convergence rows with `OPENPHYSICS_LAMINATED_PLATE_FULL=1`), `tests/refsol/test_laminated_plate_reference.py`.
  - **Why not an item:** Defines what "registered, not met" marks in the table; the unmet criteria are listed as their own items.
- **Line** ([Validation](../packages/galerkin/level_set.md#validation)): The tests assert the met clauses only; the assertions of the unmet ones are kept outside the test suite.
  - **Why not an item:** Says where the met and unmet criteria are asserted; the outcomes are listed as their own items.
- **Line** ([Second order](../packages/galerkin/maxwell3d.md#second-order)): The E L2 and curl rows are not met as run. These are the tests that assert them as registered, in a separate commit.
  - **Why not an item:** Introduces the outcomes listed as their own items.
- **Line** ([Validation](../packages/galerkin/mindlin_plate.md#validation)): The criteria were fixed before results; "registered, not met" marks a criterion that was measured and is reported, not asserted, and stays as registered. "Post hoc" marks a change made after a first result. E = 1 MPa, ν = 0.3, k = 5/6, p = 1 Pa, P = 1 N, unit span. Errors: e_w = ‖w_h − w‖_L2/‖w‖_L2, e_β = |β_h − β|_H1/|β|_H1, e_M and e_Q relative L2 errors, all on a seven-point degree-5 rule; orders from n = 32 → 64 on `rectangle_mesh(1, 1, n, n)` and from meshine size 0.1 → 0.05 on the disk. Exact fields: `refsol.mindlin_plate`. Tests: `tests/galerkin/test_mindlin_plate*.py` (full tables with `OPENPHYSICS_MINDLIN_PLATE_FULL=1`), `tests/refsol/test_mindlin_plate_reference.py`.
  - **Why not an item:** Defines what "registered, not met" and "post hoc" mark in the table; the unmet criteria are listed as their own items.
- **Line** ([Validation](../packages/galerkin/mode_overlap.md#validation)): The references never use the module: `refsol.slab.field_te` and `refsol.fiber.vector_mode_field` integrated with `scipy.integrate.quad` or dense polar grids split at the core radius, edge-mass products assembled in the test, and brute-force centroid sums. The gates were fixed before the measurements and are kept as written; a gate that was not met is reported, not loosened. The tests print every value; the file runs in about 12 s.
  - **Why not an item:** Explains how unmet gates are handled (reported, not loosened); the unmet gate is listed as its own item.
- **Line** ([Validation](../packages/galerkin/navier_stokes3d.md#validation)): The GMRES rows are in `test_navier_stokes3d_krylov.py`, `_krylov_mesh.py`, `_krylov_reynolds.py`, `_krylov_pressure_mass.py`, `_krylov_orders.py` and `_krylov_orders_beltrami.py`. The two unmet gates are reported there without being asserted. A post hoc diagnosis, not part of the registered checks: with the velocity block solved exactly, the manufactured counts are 18.8 at n = 4 and 24.8 at n = 8 (1.32), so the single smoothed-aggregation V-cycle on the P2 velocity block causes most of the growth. In this Reynolds range the pressure-mass approximation did not degrade (69 iterations at Re 1, 65 at Re 100), so LSC showed no advantage. The direct solver's results are unchanged by the `solver` option (identical bytes on six cases).
  - **Why not an item:** Says where the two unmet GMRES gates are reported in the tests and adds a post hoc diagnosis; the outcomes (G2, G4) are listed as their own items.
- **Line** ([Validation](../packages/galerkin/non_newtonian.md#validation)): The tests are `tests/galerkin/test_non_newtonian_*.py` and `test_crosscheck_skfem_non_newtonian.py`. Where a gate is not met the test records "registered, not met" and pins the measured value (labelled post hoc).
  - **Why not an item:** Says which tests hold the gates and that an unmet gate is recorded with its pinned value; the outcomes are listed as their own items.
- **Line** ([Phase change by the enthalpy method](../packages/galerkin/phase_change.md#phase-change-by-the-enthalpy-method)): - **Validation:** one- and two-phase Stefan problems against the Neumann similarity solution, energy conservation, time and mesh convergence, the zero-latent-heat limit against [transient heat](../packages/galerkin/transient_heat.md), mushy-range smoothing and scikit-fem on the same discretization. Several registered convergence orders were **not met** (see [Validation](../packages/galerkin/phase_change.md#validation)).
  - **Why not an item:** Introduces the outcomes listed as their own items.
- **Line** ([Phase change in 3D by the enthalpy method](../packages/galerkin/phase_change3d.md#phase-change-in-3d-by-the-enthalpy-method)): - **Validation:** pre-registered on 2026-12-24 before the code. The reductions to 3D transient heat, a dense backward Euler, a uniform source and two lumped bodies, the exact equivalence with the 2D solver on an extruded bar, a freezing sphere against a front-tracking solution, heat balance, regions, solver behaviour and nine injected errors. Several items are **registered, not met**; the heavy tier (meshes of 36,000 to 1,000,000 nodes) meets every one of its gates ([Validation](../packages/galerkin/phase_change3d.md#validation)).
  - **Why not an item:** Summarizes the outcomes listed as their own items.
- **Line** ([Validation](../packages/galerkin/phase_change3d.md#validation)): Pre-registered on 2026-12-24 before any engine code, with its reference scripts run and their outputs stored first. Measured on Linux (Python 3.12, NumPy 2.5.4, SciPy 1.18.1, one thread, Intel Xeon at 2.10 GHz). Tests: `tests/galerkin/test_phase_change3d.py` (cases in `phase_change3d_cases.py`); the heavy tier is `studies/phase_change3d_heavy.py`. A gate that is met is asserted at its threshold; a gate registered, not met is computed, printed and recorded by the tests, not asserted. Notation: rel(X, Y) = max|X − Y| / (max Y − min Y); L2 is the lumped norm (Σ w e² / Σ w)^(1/2) over the stated temperature difference.
  - **Why not an item:** States how registered, not met gates are handled (computed and recorded, not asserted); the outcomes are listed as their own items.
- **Line** ([Validation](../packages/galerkin/piezoelectric3d.md#validation)): **Registered, not met.** Both misses are reported by the tests and not asserted; the gates are unchanged.
  - **Why not an item:** Introduces the list of misses and states they are reported, not asserted; the outcomes (S2(a), S4 on P2) are listed as their own items.
- **Line** ([Validation](../packages/galerkin/plate_shell_buckling.md#validation)): As for the [frequencies](../packages/galerkin/plate_shell_modes.md#validation): criteria fixed before the product's first run, *seen* marks rows whose values a prototype had shown, "registered, not met" is reported and not asserted, "post hoc" came after a first result. ν = 0.3, k = 5/6. The Navier and Ritz solutions are by the same author (the cylinder's equations were derived again in an independent review). Tests (registered meshes with `OPENPHYSICS_PLATE_SHELL_FULL=1`): `tests/galerkin/test_plate_shell_buckling.py`; tables: `studies/plate_shell_buckling.py`. "Classical" is E h²/(R √(3(1 − ν²))) per width.
  - **Why not an item:** States the page's convention for reporting criteria that are not met; the outcomes are listed as their own items.
- **Line** ([Validation](../packages/galerkin/plate_shell_modes.md#validation)): The criteria were fixed before the product's first run, after a prototype of the same element had shown the values of the rows marked *seen*; the other rows had not been computed. "Registered, not met" marks a criterion measured and reported, not asserted, that stays as registered; "post hoc" marks what was changed or added after a first result. The verdict is that of the first run. ν = 0.3, k = 5/6. Errors are relative errors of the frequencies. The Navier, Ritz and sphere solutions were derived for this work by the same author; an independent review derived the cylinder equations again and compared them with 3D elasticity. The tests run coarser meshes by default and the registered ones with `OPENPHYSICS_PLATE_SHELL_FULL=1`: `tests/galerkin/test_plate_shell_modes.py`, `tests/galerkin/test_reference_plate_shell_modes.py`; tables: `studies/plate_shell_modes.py`.
  - **Why not an item:** States the page's convention for reporting criteria that are not met; the outcomes are listed as their own items.
- **Line** ([Published values: NAFEMS LE1, NAFEMS LE10, Schäfer–Turek 2D-1, and a measured warpage](../packages/galerkin/public_benchmarks.md#published-values-nafems-le1-nafems-le10-schäferturek-2d-1-and-a-measured-warpage)): Four more cases, added on 2026-12-18. Each reference value, quantity, mesh ladder, tolerance and expected convergence order was registered before any of them was computed, and the verdicts below are those of the registered criteria. A criterion that was not met is reported with its numbers and is not asserted by the tests. The cases, meshes and point recovery are in `tests/galerkin/published_benchmark_cases.py`, and the gates are in `tests/galerkin/test_public_benchmarks_published.py`. No engine code changed. Only the published numbers are quoted; no figure, table or text of the documents is reproduced.
  - **Why not an item:** States the convention that unmet criteria are reported with their numbers and not asserted; the outcomes are listed as their own items.
- **Line** ([Published values: NAFEMS LE11, Schäfer–Turek 3D-1Z and the lid-driven cavity at Re = 1000](../packages/galerkin/public_benchmarks.md#published-values-nafems-le11-schäferturek-3d-1z-and-the-lid-driven-cavity-at-re--1000)): Three more cases, added on 2026-12-20. They cover 3D thermal stress, 3D flow and a recirculating 2D flow. Each reference value, quantity, mesh ladder, tolerance and convergence check was registered before any of them was computed. The verdicts below are those of the registered criteria. A criterion that was not met is reported with its numbers.
  - **Why not an item:** States the page's convention for reporting criteria that are not met; the outcomes are listed as their own items.
- **Line** ([Validation](../packages/galerkin/rotating_machine.md#validation)): **The unmet gates share one cause.** The Arkkio torque carries an offset that depends on the mesh's orientation. These polar meshes split every quadrilateral along the same diagonal, so they are not mirror-symmetric.
  - **Why not an item:** Explains the cause shared by the outcomes listed as their own items.
- **Line** ([Validation](../packages/galerkin/rotating_machine.md#validation)): The tests assert the met clauses only; the assertions of the unmet ones are kept outside the test suite.
  - **Why not an item:** Says where the met and unmet criteria are asserted; the outcomes are listed as their own items.
- **Line** ([Validation](../packages/galerkin/shell.md#validation)): The criteria were fixed before results; "registered, not met" marks a criterion measured and reported, not asserted, that stays as registered; "post hoc" marks a change made after a first result. The benchmark values below are the widely quoted ones of the two sources named; **the original papers were not checked for this work**. Tests: `tests/galerkin/test_shell.py`.
  - **Why not an item:** Explains what "registered, not met" and "post hoc" mark; the unmet cases are listed as their own items.
- **Line** ([Validation](../packages/galerkin/species_transport3d.md#validation)): The criteria S0–S9 and the injections I1–I5 were registered before the 3D code, with one amendment before any 3D code or run (corrections to S2a's reference, meshes for every finest level, S2's inlet, a new S4c, Newton at 1e-12 for the closure gates, I4, a transient spatial order S3c, adaptive stepping S3d, `MAX_DIRECT_UNKNOWNS` = 50,000 and the quadrature). Each gate was judged once on its registered case. The tests are `tests/galerkin/test_species_transport3d_*.py`, with the cases in `tests/galerkin/species_transport3d_cases.py`. The long cases (S2a and S2b on every level, S7c) are judged by hand with `studies/species_transport3d_long_cases.py`, outside required CI; the tests keep S2a at n = 8 as a regression check (miss ≤ 3.0%, set from the reviewer's measurement of 2.5%; not the judgment). S3b, S3c, S3d, S4 on the S3a, S3b and S3c runs, S4's surface-reaction case, S4c at n = 8 and S7b are marked slow, to keep the default run within its budget; their gates are unchanged. Criteria that are not met are reported by the tests, not asserted.
  - **Why not an item:** States the page's convention that criteria not met are reported by the tests and not asserted; the outcomes are listed as their own items.
- **Line** ([Linear solve](../packages/galerkin/thermal3d.md#linear-solve)): The iteration is not accepted when the cap is reached, when a number is not finite or a step is not a descent, when the correction test is not met, or when the result fails one of the solver's checks above (residual, heat balance). The solve is then the direct one, as below 10,000 free unknowns, and its result or refusal is final; it carries no correction test. So a document that the direct solve solves is solved, with the direct solve's numbers when the iteration is not accepted.
  - **Why not an item:** Uses "not met" for the solver's runtime correction test, which sends the solve to the direct path; it records no registered criterion's outcome.
- **Line** ([Validation](../packages/galerkin/transient_conjugate_heat.md#validation)): The criteria G0–G8 were registered on 2026-12-23 before any code, and amendment 1 before the first run. Amendment 2 is post hoc: it records what was found and changed after the first runs, and relaxes nothing. Amendment 3 answers the review of the registration. It was written before its gates ran, and each of them was run once. Where its thresholds come from the reviewer's measurements, or were chosen with earlier results known, the row says so. This page covers the 2D engine. G6, G7 and the 3D cases come later. A criterion that was not met is recorded with its numbers and is not asserted by the tests. Tests: `tests/galerkin/test_transient_conjugate_heat.py` and `tests/refsol/test_plug_flow_wall_reference.py` (G1b, G3a, G3b, G3c, the G5 space orders, the P1 G5 time order at a cell Péclet number above 5, the adaptive gate and the microkelvin room are marked slow).
  - **Why not an item:** States how this page records the criteria, amendments and unmet results; each result is its own item.
- **Line** ([Validation](../packages/galerkin/vibroacoustics3d.md#validation)): **Unmet criteria.** The registered criteria are unchanged. They are measured and reported in the tests, not asserted:
  - **Why not an item:** Introduces the list of unmet criteria and says they are reported in the tests, not asserted; the outcomes are listed as their own items.
- **Line** ([Bilayer warpage (validation)](../packages/galerkin/viscoelastic.md#bilayer-warpage-validation)): - **W1 and W2 are registered, not met.** Their numbers are measured and reported, not asserted.
  - **Why not an item:** Introduces the outcomes listed as their own items.
- **Line** ([Validation](../packages/galerkin/viscoelastic_flow2d.md#validation)): The tests are `tests/galerkin/test_viscoelastic_flow2d_*.py`, `test_log_conformation.py` and `test_crosscheck_skfem_viscoelastic_flow2d.py`; the cylinder, contraction and V7 tests are slow. Where a gate is not met the test records "registered, not met" and pins the measured value (labelled post hoc).
  - **Why not an item:** Says which tests hold the gates and that an unmet gate is recorded with its pinned value; the outcomes are listed as their own items.
- **Line** ([Validation](../packages/galerkin/weak_form.md#validation)): Notes on the two criteria that were not met:
  - **Why not an item:** Introduces the notes on C6 and C11; their outcomes are listed as their own items.
- **Line** ([Block checks](../packages/galerkin-refsol/permanent_magnet_3d.md#block-checks)): check: K3: field against the face-charge Coulomb integral by mpmath quadrature at 20 and 30 digits, 50 points; measured: 50 pass, 0 undecidable; identical doubles; gate: 1e-12
  - **Why not an item:** Records K3 as met with 0 undecidable points; no criterion here is unmet or undecidable.
- **Line** ([Block checks](../packages/galerkin-refsol/permanent_magnet_3d.md#block-checks)): check: K6(a): torque about either block's centre against the quadrature of (r − o) × sigma2 mu0 H1 over block 2's faces (K5(d)'s rule; 24 panels vs 48: 2.1e-13); measured: 1.3e-13; 40 pass, 0 undecidable; gate: 1e-10
  - **Why not an item:** Records K6(a) as met with 0 undecidable points; no criterion here is unmet or undecidable.
- **Line** ([Keys](../packages/simcase/joule_steady3d.md#keys)): - a balance was not met (`the joule.steady3d solve does not balance within its tolerance with these values (electric solve failed discrete power balance); check the material and boundary values for numbers far apart in size.`).
  - **Why not an item:** Quotes the refusal message for a solve whose power balance fails; it records no registered criterion's outcome.
- **Line** ([Validation](../packages/simcase/mechanics_laminate_damage2d.md#validation)): The criteria were registered before the first run; "registered, not met" marks one that was measured and is reported, not asserted. Tests: `tests/simcase/test_mechanics_laminate_damage2d.py`.
  - **Why not an item:** Defines what "registered, not met" marks on the page; the unmet criteria are listed above.
- **Line** ([Ten-node tetrahedra (element_order 2)](../packages/simcase/mechanics_thermoelastic3d.md#ten-node-tetrahedra-element_order-2)): Registered before the implementation (2026-12-15); `tests/simcase/test_mechanics_thermoelastic3d_p2.py` and `tests/simcase/test_crosscheck_skfem_thermoelastic3d_p2.py` hold them, and `studies/thermoelastic3d_p2.py` the three too large for a test file. A registered gate that was not met is printed by the test with its value, not asserted, and listed below with its number.
  - **Why not an item:** States the convention that an unmet registered gate is printed by the test, not asserted, and listed with its number; the outcomes are their own items.
- **Line** ([Keys](../packages/simcase/thermal_steady3d.md#keys)): - a solve that cannot use the document's values, at `physics.<n>`: `E-DOMAIN` when galerkin's sentence says the heat balance was not met (`the thermal.steady3d solve does not balance within its tolerance with these values (heat solve failed the normalized heat balance tolerance); check the material and boundary values for numbers far apart in size.`), and `E-CONTRACT` for any other refusal of the solve (`physics.<n>: the thermal.steady3d solve cannot use these inputs (<galerkin's sentence>).`).
  - **Why not an item:** Describes the refusal message for a solve whose heat balance fails; it records no registered criterion's outcome.
- **Line** ([Convection (2026-12-07)](../packages/simcase/thermal_steady3d.md#convection-2026-12-07)): `tests/simcase/test_thermal3d_convection.py`, registered before the results (C4 was registered with them; it is not met and is not asserted). A 10 × 10 × 1 mm plate, insulated sides, so the answer is 1D in z; T0 = 300 K on `z0`, convection h = 5000 W/(m² K), T∞ = 350 K on `z1`.
  - **Why not an item:** Introduces the outcomes listed as their own items.
- **Line** ([Validation and benchmarks](index.md#validation-and-benchmarks)): [Registered criteria not met or not decidable](registered-not-met.md) lists every such item of the package pages in one place, with links to their sections.
  - **Why not an item:** Links to the register of unmet and undecidable criteria; it records no outcome itself.

<!-- register:end -->

### [mechanics_crack3d.md](../packages/simcase/mechanics_crack3d.md)

- **Item** ([Validation](../packages/simcase/mechanics_crack3d.md#validation)): Check: C3; Case: the same, and falling with h; Threshold: falls; Measured: **registered, not met**: 0.45 % then 0.47 %
  - **Cause:** "Both errors are already near the influence of the box's finite size"
  - **Next action:** not documented
  - **Impact:** Stress intensity factors of a crack in a box (`mechanics.crack3d`): not established: "0.45 % then 0.47 %"

- **Item** ([Validation](../packages/simcase/mechanics_crack3d.md#validation)): Check: C3; Case: the same, and falling with h; Threshold: falls; Measured: **registered, not met**: 0.45 % then 0.47 %
  - **Cause:** "the box explains only a part"

- **Item** ([Validation](../packages/simcase/mechanics_prestressed_harmonic3d.md#validation)): Check: PH5; Case: 0 Hz at 0.9 of the buckling load, a 200 mm cantilever, against the static deflection of K + K_σ solved in extended precision; Threshold: ≤ 1e-9; Measured: **not met**: 5.4e-10, 7.8e-10, 1.2e-9 and 1.7e-9 with four BLAS kernels
  - **Cause:** "So slender a bar so close to buckling is at the limit of double precision"
  - **Next action:** "After that result the test was given a 100 mm bar, where the difference is at most 1.7e-10 with the same four kernels."
  - **Impact:** Harmonic response of a 3D component under static load (`mechanics.prestressed_harmonic3d`): not established: "0 Hz at 0.9 of the buckling load, a 200 mm cantilever"

### [mechanics_connections3d.md](../packages/simcase/mechanics_connections3d.md)

- **Item** ([Validation](../packages/simcase/mechanics_connections3d.md#validation)): - **Registered, not met.** With the shank glued to the bottom of a hole 5/16 in deep in the iron, at 6, 4 and 3 mm: the adjustment is 23.1, 23.5 and 26.4 % too large (limit 10 %), its change grows from mesh to mesh (required: shrinks), and the clamped parts are 45, 46 and 49 % softer than the nearer published value (limit 25 %).
  - **Cause:** "The glued end pulls on a disc of the shank's size; the cone formula has the load enter over 1.5 bolt diameters."
  - **Next action:** not documented
  - **Impact:** Bolts, joints, links and springs of a 3D component: not established: "With the shank glued to the bottom of a hole 5/16 in deep in the iron"

### [moisture3d.md](../packages/simcase/moisture3d.md)

- **Item** ([The warnings of an unresolved exposure](../packages/simcase/moisture3d.md#the-warnings-of-an-unresolved-exposure)): Criterion: no new warning on this page's example; Measured: **registered, not met**: with its 0.25 mm elements the uptake was 7 % too high at 24 h; it now has 0.125 mm
  - **Cause:** "with its 0.25 mm elements the uptake was 7 % too high at 24 h"
  - **Next action:** "it now has 0.125 mm"
  - **Impact:** Moisture and swelling stress on a 3D component (`moisture.transient3d`, `mechanics.hygrothermal3d`): not established: "no new warning on this page's example"
- **Item** ([The warnings of an unresolved exposure](../packages/simcase/moisture3d.md#the-warnings-of-an-unresolved-exposure)): Criterion: the named element size, with 100 steps, gives at most 5 %; Measured: first **registered, not met**: 4 of 55 were 13 to 47 % off (two layers). The size then took the least diffusive region that matters; on 60 new documents all 50 that could be meshed were within 3.5 %
  - **Cause:** "13 to 47 % off (two layers)"
  - **Next action:** "The size then took the least diffusive region that matters"
  - **Impact:** Moisture and swelling stress on a 3D component (`moisture.transient3d`, `mechanics.hygrothermal3d`): not established: "4 of 55 were 13 to 47 % off (two layers)"
- **Item** ([The warnings of an unresolved exposure](../packages/simcase/moisture3d.md#the-warnings-of-an-unresolved-exposure)): Criterion: at most 10 % warnings where the error is below 2 %; Measured: **registered, not met**: 51 of 250 (20.4 %); below 1 %, 25 of 171
  - **Cause:** "In 35 of the 51 needless warnings both the mesh and the steps were too coarse and their errors offset each other"
  - **Next action:** not documented
  - **Impact:** Moisture and swelling stress on a 3D component (`moisture.transient3d`, `mechanics.hygrothermal3d`): not established: "at most 10 % warnings where the error is below 2 %"

### [mhd2d.md](../packages/simcase/mhd2d.md)

- **Item** ([Mesh the layers](../packages/simcase/mhd2d.md#mesh-the-layers)): - **Registered, not met: at most 5 % of the documents 5 to 10 % off were to be silent; 3 of 14 were.** In all three only the largest sheet current of a thin wall was 5.2 to 5.9 % off, at Hartmann numbers of 3 to 5, and the flow rate, the voltage and the walls' loss were within 2.6 %. Compare the largest `wall_sheet_current_density` with a run on half the cells.
  - **Cause:** "In all three only the largest sheet current of a thin wall was 5.2 to 5.9 % off"
  - **Next action:** "Compare the largest `wall_sheet_current_density` with a run on half the cells."
  - **Impact:** Liquid-metal documents (`flow.mhd_duct2d`, `flow.mhd2d`): not established: "at most 5 % of the documents 5 to 10 % off were to be silent"
