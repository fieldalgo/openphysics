# Published problems as documents: heat, flow, devices and frames

**English** | [한국어](../../locales/ko/pages/packages/simcase/published_problems.md)

[Documentation home](../../README.md)

Each document below states a problem whose answer is published or follows from a closed form. Run it, compare, and change it into your own
model. The [verification collection](../galerkin/verification_collection.md) has more such problems as Python scripts.

```sh
simcase run examples/simcase/published_felix_brick.json -o brick          # one document
python examples/simcase/published_problems.py felix_brick                 # run it and print it beside the published values
python examples/simcase/published_problems.py felix_brick --fine          # the same on the fine mesh of this page
```

Without a name the script runs those that take less than five minutes. A document is shipped with a coarse mesh; `--fine` changes the mesh and nothing else.

## Results

The bounds were fixed before the first run, on the fine meshes. Differences are from the published value.

| Document (`published_….json`) | Type | Compared with | Published | Fine mesh | Difference | Bound |
|---|---|---|---|---|---|---|
| `conjugate_channel` | `thermal.conjugate2d` | Lienhard and Lienhard, *A Heat Transfer Textbook*, v6.00, eq. 7.63 | Nu = 5.385 | 5.412 | +0.5 % | 1 % |
| `conjugate_square_duct` | `thermal.conjugate3d` | the same book, table 7.4 | Nu = 3.608 | [see below](#not-met) | | 3 % |
| `square_cylinder_shedding` | `flow.transient_navier_stokes2d` | **computed** by Sohankar, Norberg and Davidson, Int. J. Numer. Meth. Fluids 26 (1998), table IV | St 0.146, C_D 1.478, rms C_L 0.153 | 0.1470, 1.511, 0.190 | +0.7, +2.3 %; [the last below](#not-met) | 3, 3, 10 % |
| `duct_startup` | `flow.transient_navier_stokes3d` | closed form, a double Fourier series | flow rate at 0.05, 0.1, 0.2 s: 0.02273, 0.03052, 0.03450 | 0.02257, 0.03070, 0.03488 | −0.7, +0.6, +1.1 % | 2 % |
| the same | | | centre velocity: 0.04314, 0.06226, 0.07209 | 0.04255, 0.06262, 0.07289 | −1.4, +0.6, +1.1 % | 2 % |
| `silicon_diode` | `semiconductor.steady2d` | Van Zeghbroeck, *Principles of Semiconductor Devices*, example 4.4, the ideal diode law | 40.7 µA | 39.96 | −1.8 % | 3 % |
| `felix_brick` | `em.transient_eddy3d` | TEAM problem 4: **thirteen computed solutions** in Argonne report ANL/FPP/TM-224, figure 10 | peak 3.45 kA at 11 ms, 2.7 kA at 20 ms | 3.488 kA at 10.8 ms, 2.731 kA | +1.1 %, −0.2 ms, +1.2 % | 4 %, 1.5 ms, 4 % |
| `portal_frame`, four loads | `mechanics.frame3d` | Code_Aster V3.01.014 (SSLL14), analytical | five values for each load | equal in four digits | 0.002 % at most | 0.1 % |
| `hinged_column` | `mechanics.frame_buckling3d` | Timoshenko (1956), quoted by the Ansys Verification Manual, VM127 | 38.553 lbf | 38.553 | −0.001 % | 0.1 % |
| `sway_frame` | `mechanics.frame_buckling3d` | closed form, k h tan(k h) = 6 | 199.20 kN | 198.97 | −0.1 % | 0.5 % |
| `l_frame`, pulled and pushed | `mechanics.frame_buckling3d` | Code_Aster V3.01.105 (SSLL105), the mean of eight programs | 1.088, 0.680 N | 1.0867, 0.6798 | −0.1, −0.03 %, [solved again](#not-met) | 2 % |

## Not met

| Criterion, fixed before the run | Measured | Verdict | *Post hoc* |
|---|---|---|---|
| M2: Nusselt number of the square duct within 3 % of 3.608 | 4.198, +16.4 %, with a wall of 60 W/(m K) | **registered, not met** | 3.671, +1.7 %, with 15 W/(m K) |
| M8: buckling of an L-shaped frame within 2 % of 1.088 N (pulled) and 0.680 N (pushed), Code_Aster V3.01.105 (SSLL105) | refused, "no positive load factor"; 1.648 N | **registered, not met** | 1.087 N and 0.680 N with the terms of bending and twisting moments |
| M3: rms lift coefficient behind the square cylinder within 10 % of 0.153 | 0.190, +24 % | **registered, not met** | 0.188 on a finer mesh |

**The duct.** The first document had a wall that conducted too well. Along a wall of 60 W/(m K) heat runs so far that the temperatures do not settle within the 28 mm of the duct, and the
flux that reaches the water at the place of comparison is 13 % less than the heat put into the wall there. The shipped document has 15 W/(m K). An own solution of the cross-section, made
without this software, gives 3.583 for that wall and 3.6085 for a perfect one. No change of the software follows.

**The L-shaped frame.** The solver this was registered for left out the effect of bending moments, so it did not see a frame that buckles sideways and twists: 1.65 N where 0.68 N is right.
The solver now has the terms of bending and twisting moments. The same document, unchanged, gives 1.0867 N (−0.1 %) and 0.6798 N (−0.03 %), inside the bound.
That is a new result beside the old one, and the verdict stays. The document `l_frame` is shipped and tested in both directions. What the solver still leaves out is on [the frame page](frame3d.md).

**The lift behind the square cylinder.** The reference value looks about 20 % low; ours holds. A separate finite-difference solution, written for the review without this software, gives 0.199, 0.187 and 0.187
with cells of 0.1, 0.05 and 0.025 m. Our own finer mesh, 0.06 m at the cylinder, gives 0.188, and half the time step changes 0.2061 to 0.2065 on the shipped mesh. For the same flow a table in
arXiv:2309.09197 quotes 0.188 (Sahu et al., 2009) and 0.193 (Sen et al., 2011) beside the 0.156 of an earlier run of our source, and computes 0.173 itself.
The bound was fixed without looking at this scatter. No change of the software follows, and the verdict stays.

## Notes

- **`conjugate_channel`:** water between two plates, heated through a steel plate below, insulated above, compared 45 mm from the inlet. The Nusselt number uses twice
  the gap. Halving the mesh changes it by 0.005 %; the rest of the difference is the end of the thermal entry length.
- **`duct_startup`:** the ends of the duct are open and free of stress, while the series is for an endless duct.
- **`silicon_diode`:** the formula has no voltage drop along the p side, 800 µm long. The document therefore gives that side a hole mobility of 10⁵ cm²/(V s), which the formula does not contain.
  With kT/q at 300 K the same formula gives 40.4 µA; the book's 40.7 µA does not follow exactly from this formula.
- **`felix_brick`:** an aluminium brick with a hole in a field of 0.1 T that decays with 11.9 ms. The document starts from rest with the field 1 − exp(−t/τ), which gives the same
  currents with the other sign. One eighth is solved inside a long solenoid. The published values were read by eye from a figure, to about 0.05 kA, in the bundle that holds most of its curves.
- **`portal_frame`:** two numbers of the manual's text do not fit its own results: the force at the ridge is 20 000 N, not 2000 N, and the line load is per metre of rafter. The test solves all four
  loads. Bending only: the sections have a very large area.
- **`sway_frame`:** equal members, columns 4 m high. The closed form was derived for this page and leaves out shear and shortening.
- **`square_cylinder_shedding`:** Re = 100. The source lets the fluid slide along the sides; a document cannot, so the sides move with the stream. It takes 20 minutes as shipped.

Where a source quotes another, we read only the one that quotes. No table or figure is copied. `tests/simcase/test_published_problems.py` runs the documents as shipped;
`duct_startup` and `square_cylinder_shedding` are marked `slow`.
