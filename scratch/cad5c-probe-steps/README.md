# Stage 5c probe bodies (scratch data, not to land)

STEP files of sweep, helix and loft bodies made directly by the pinned kernel (SolidCraft v0.55.0,
021f7159) with `stepout.rs`, for track C's measurements before the version 9 worker exists. They are
read through the worker's version 7 `import`. Face kinds can differ from a direct sweep: a helical
face (`other` when swept) is read back as `bspline`, and a two-circle loft wall (a spline when lofted)
as `cone`.

| File | Volume (mm³) | Faces as swept or lofted | Faces after import |
|---|---|---|---|
| helix_circle_R3_r0.5_p2_n2.step | 29.608813203 | other, plane, plane | bspline, plane, plane |
| helix_circle_R3_r0.5_p2_n20.step | 296.088132033 | other, plane, plane | bspline, plane, plane |
| helix_square_1_R3_p2_n2.step | 37.699111843 | 2 plane, 8 other, 8 cylinder | 2 plane, 8 bspline, 8 cylinder |
| loft_circle_r2_r1_h3.step | 21.991148575 (7π) | spline, plane, plane | cone, plane, plane |
| loft_smooth_squares_2_1_2.step | 3.733333333 | 2 plane, 4 spline | 2 plane, 4 bspline |
| loft_smooth_circles_5_3_5_h10.step | 433.539786195 | spline, plane, plane | bspline, plane, plane |
| sweep_arc90_R5_r1.step | 24.674011003 | plane, torus, plane | plane, torus, plane |

```
76dea227837fe34b484dfcd57423cff1c7660f4b007feb20e622d7fecf99a6c9  helix_circle_R3_r0.5_p2_n2.step
758d7a053e4a77fb10293261f8f9d6bab000a9ec9fdecd50f5d76b90f38454c7  helix_circle_R3_r0.5_p2_n20.step
aae699815d3d44db25a675dec8bc18d0512ccae47fe162a9749cd7fcdf50e933  helix_square_1_R3_p2_n2.step
093d59cf302d05bc9a99dbbd24c8c0799240d309f779a66b398ca614a7d56bd1  loft_circle_r2_r1_h3.step
78f80c6fdc8dfa6b1e92c0d6691b881726b49aab24cd49a1fec43f58f18460e1  loft_smooth_circles_5_3_5_h10.step
9efe3eeb2f7269b33f45de6aceaa407dcbaf44a99707fe3d2b45bd799ecb0ba1  loft_smooth_squares_2_1_2.step
f27faaa868eca05a4525b4486047f60d3533e95ae6a10251ea716426351c29ba  sweep_arc90_R5_r1.step
 59543 helix_circle_R3_r0.5_p2_n2.step
550096 helix_circle_R3_r0.5_p2_n20.step
 55386 helix_square_1_R3_p2_n2.step
  6824 loft_circle_r2_r1_h3.step
  7922 loft_smooth_circles_5_3_5_h10.step
 11003 loft_smooth_squares_2_1_2.step
  5288 sweep_arc90_R5_r1.step
696062 total
```
