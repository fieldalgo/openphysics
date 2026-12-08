# maxwell3d element_order = 2, E L2 and curl orders: retry registration (draft, before running)

Draft written before any run of the cases below. Engine unchanged (the order-2 commit of the
work chain). The first registration's E L2 and curl criteria stay not met as run; this retry
measures them on cases not yet seen and does not change that record.

## 0. Values already seen (not usable for this retry)

- Order 2, 10 GHz, cases (a) and (b) (ε_r 2.0 and 2.0 + 0.1i), m = 2, 4, 8: S, E L2 and curl,
  with the as-run and the corrected point pairing.
- Order 2, 10 GHz, case (b) lossy, m = 2, 4: E L2 and curl of the solution and of the L2
  projection, quadrature degrees 5 and 9 (post-hoc diagnosis).
- Order 2, case (c) near 8.03 GHz and case (d) (absorbing end) at 9, 10, 12 GHz, m = 2, 4, 8:
  S only. No field error was computed for (c) or (d).
- Order 1: all registered cases at m = 3, 6, 12 (S and fields), including 9 GHz with an
  absorbing end. No order-2 solve has been made on m = 3 or m = 6.

## 1. Cases (not yet seen)

- Frequency 9 GHz (k0 = 188.63 rad/m, β = 104.43 rad/m). Inside the single-mode band
  (7.49–14.99 GHz). The dielectric TE20 and TE01 cutoffs for ε_r = 2 are at 10.6 GHz, so the
  slab carries TE10 only. 12 GHz was not chosen because those modes would propagate in the
  slab (not excited by symmetry, but a source of risk unrelated to the criterion).
- Case (a′): empty guide, ports z0 (driven) and z1.
- Case (b′): ε_r = 2.0 + 0.1i in tetrahedra with centroid z in (0.01, 0.03), the same ports.
- Order 2 on meshes `box_mesh(0.02, 0.01, 0.04, 2m, m, 4m)` with m = 3 and m = 6, a level pair
  not yet used for order 2. "Order" is the single ratio 3 → 6. Risk recorded before running:
  at m = 3, k0 h ≈ 0.63, possibly pre-asymptotic.
- Canonical hashes (the same rule as before; these meshes were used for order 1 only):
  m = 3: b9f842ce29815049be614d9ea6626dffa4c3cc908c5562004d03fd6ae8bfe477;
  m = 6: 14d0a2e14441bc8da21400fef5c30d2712ba94e1a66cdab8e96b0b8857f63cfd.
  The test asserts them before any solve.

## 2. Measurement

- The corrected error helper of the post-hoc commit: the basis and the physical points both
  in sorted-vertex order, Grundmann–Möller degree 5. The helper's own check stays in force: a
  complete linear field projected onto the space must give an error ≤ 1e-12.
- Closed form as before: E = ŷ sin(πx/a) g(z), g and g′ continuous at the material planes.

## 3. Criteria (thresholds of the first registration, unchanged)

- (a′) E L2 relative error: order 2 ± 0.3. Curl relative error: order 2 ± 0.3.
- (b′) E L2 relative error: order 2 ± 0.3. Curl reported.
- Reported: S11, S21 errors and orders; reciprocity.

## 4. Injections (the test must catch each; expected sizes before running)

Each injection runs the same measurement on a deliberately wrong input and asserts that the
criterion fails. The real criterion is asserted only if every injection is caught.

1. As-run pairing (points in the original vertex order). Expected: E L2 order 1.0 ± 0.2 in
   both cases (the diagnosis found 1.00–1.02 at 10 GHz), so outside 2 ± 0.3.
2. Wrong wavenumber in the closed form: β → 1.01 β in every section. The phase error grows
   to about 0.01 β L ≈ 0.042 rad at z = L, giving a relative field error floor near 2e-2 that
   does not decrease with h. Expected: E L2 order below 1.0 in both cases.
3. Coefficient perturbation: each solution coefficient multiplied by (1 + 5e-2 r), r
   uniform in [−1, 1] with a fixed seed (0). Expected: an E L2 floor of about 2e-2 to 3e-2
   (5e-2/√3 before averaging over the basis), above the expected corrected errors at m = 6
   (a few 1e-3), so the order falls below 1.0.

## 5. Order of steps

1. This draft and the test file with the hashes are committed before any solve.
2. After approval and after the batch fast-forward: run, then report the output as read.
3. Met or not, the result is recorded as this retry's; it is not merged into the first
   registration's verdict.
