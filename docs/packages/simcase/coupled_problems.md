# Coupled problems with published answers: current, heat, flow and stress

**English** | [한국어](../../locales/ko/pages/packages/simcase/coupled_problems.md)

[Documentation home](../../README.md)

Five [multiphysics documents](multiphysics_document.md) whose answers are published or follow from a textbook formula. Run one, compare, and change it
into your own model. Problems of a single physics are in [published problems as documents](published_problems.md).

```sh
simcase run examples/simcase/coupled_necked_conductor.json -o neck        # one document
python examples/simcase/coupled_problems.py necked_conductor              # run it and print it beside the published values
python examples/simcase/coupled_problems.py necked_conductor --fine       # the same on the fine mesh of this page
```

The documents need `meshloom`, the 3D mesher that `pip install "openphysics[cad]"` adds. Without a name the script runs all five, in about a minute. The documents are shipped with coarse meshes; `--fine` changes the mesh and nothing else. The
two with flowing water then take about nine minutes each.

| Document (`coupled_….json`) | Coupling | Problem |
|---|---|---|
| `necked_conductor` | current ↔ heat, conductivity follows the temperature | copper with a narrow neck, 0.1 V between ends held at 293.15 K, sides insulated |
| `current_heated_rod` | current → heat → stress | a round rod whose surface is held at 300 K, ends that slide on rollers |
| `heated_tube` | flowing water → stress | slow water in a thick tube that is heated from outside |
| `pressure_tube` | pressure of the water → stress | a thick tube with water at 30 000 psi, ends free |
| `water_cooled_conductor` | current ↔ flowing water, conductivity follows the temperature | a nickel conductor with water in its square bore, 26 mV |

## Results

The bounds, at least three meshes and the way of reading the stress were fixed before the first run. The values are those of the finest mesh.

| Document | Compared with | Value | Published | Fine mesh | Difference | Bound |
|---|---|---|---|---|---|---|
| `necked_conductor`, neck of 1/2 | Kohlrausch's relation φ² = 2∫λρ dT, as in Falcon et al., arXiv:cond-mat/0407773, eq. 1 | rise of the hottest point | 144.94 K | 145.01 | +0.05 % | 1 % |
| the same, neck of 1/4 | | | 144.94 K | 144.98 | +0.03 % | 1 % |
| `current_heated_rod` | T. A. Jaeger, MIT OpenCourseWare 22.314, note M-12, eqs. 8b, 12a, 12b | rise of the axis | 41.667 K | | −0.02 % | 1 % |
| the same | | hoop stress at the surface, on the axis | 77.38, −38.69 MPa | | 0.00, −0.08 % | 3 % |
| `heated_tube` | Lienhard and Lienhard, *A Heat Transfer Textbook*, v6.00, eq. 7.22 | Nusselt number | 4.364 | 4.307 | −1.3 % | 2 % |
| the same | Timoshenko (1956), quoted by the Ansys Verification Manual, VM32 | hoop stress for each °C across the wall, inside and outside | 420.42, −194.58 psi | 432.1, −191.3 | +2.8, −1.7 % | 4 % |
| `pressure_tube` | the same source, VM25 | displacement of the bore | 0.0078666 in | | −0.24 % | 1 % |
| the same | | hoop stress at 4, 6, 8 in | 50 000, 27 778, 20 000 psi | | +0.17, −0.20, −0.52 % | 3 % |
| the same | | radial stress at 6 in | −7778 psi | | +42 psi | 900 psi |
| `water_cooled_conductor` | the textbook of the third problem, table 7.4 | Nusselt number | 3.608 | 3.403 | −5.7 %, [see below](#not-met) | 3 % |
| the same | **not published:** our own sum of that Nusselt number, the heat balance and ρ(T) | current | 68.05 A | 66.87 | −1.7 % | 2 % |

## Convergence

Differences from the published value, from the coarsest to the finest mesh, in %.

| Value | Element sizes, mm | Differences |
|---|---|---|
| neck of 1/2, hottest point | 2, 1, 0.5 | +0.58, +0.04, +0.05 |
| neck of 1/4, hottest point | 2, 1, 0.5, 0.25 | −0.78, +0.15, +0.02, +0.03 |
| rod, axis | 1.2, 0.6, 0.3 | +0.37, +0.28, −0.02 |
| rod, hoop stress at the surface | 1.2, 0.6, 0.3 | −0.76, −0.09, 0.00 |
| rod, hoop stress on the axis | 1.2, 0.6, 0.3 | −0.72, −0.11, −0.08 |
| heated tube, Nusselt number | 0.9, 0.6, 0.45, 0.35; in the water 0.5, 0.35, 0.25, 0.19 | −1.95, −1.48, −1.44, −1.31 |
| heated tube, hoop stress inside | the same | +6.2, +3.5, +3.5, +2.8 |
| heated tube, hoop stress outside | the same | −2.6, −1.0, −1.5, −1.7 |
| pressure tube, displacement | 32, 16, 8 | −1.04, −0.59, −0.24 |
| pressure tube, hoop stress inside | 32, 16, 8 | +0.37, +0.40, +0.17 |
| pressure tube, hoop stress half way | 32, 16, 8 | −0.60, −0.39, −0.20 |
| pressure tube, hoop stress outside | 32, 16, 8 | −1.45, −1.07, −0.52 |
| conductor, Nusselt number | 0.7, 0.5, 0.35, 0.25 | −6.3, −6.2, −5.8, −5.7 |
| conductor, current | 0.7, 0.5, 0.35, 0.25 | −2.4, −2.3, −1.9, −1.7 |

## Not met

| Criterion, fixed before the run | Measured | Verdict | *Post hoc* |
|---|---|---|---|
| CB5: Nusselt number of the water-cooled conductor within 3 % of 3.608 | 3.403, −5.7 % | **registered, not met** | 3.416 from our own finite volumes for this conductor; the document is 0.4 % below |
| Convergence: the change from mesh to mesh falls at every refinement | it does not for the axis of the rod, the Nusselt number and the inner stress of the heated tube, the inner and outer stress of the pressure tube, and both values of the conductor | **registered, not met** | on the finest mesh each of these is at least as near to the published value as on the coarsest |

**The water-cooled conductor.** The document is not the textbook's problem. The table holds for a heat flux that is the same all along the duct. Nickel, 90 W/(m K), carries heat along
the conductor, over about 7 mm here, and evens out its temperature; for a wall of one temperature the same table has 2.976. We judged this length too short to matter before the run, and it is not.
A separate finite-volume solution, written for this page without the software, gives 3.416 for this conductor and a current of 67.1 to 67.3 A, depending on its grid. For a long duct whose wall conducts badly it gives 3.620.
No change of the software follows, and the verdict stays.

**The changes that do not fall.** Each mesh is made anew, and its nodes lie elsewhere each time. A review measured this scatter by changing the element size by a few per cent: the axis of the rod then moves by 0.83 % at 1.2 mm and
0.42 % at 0.6 mm, and the inner stress of the pressure tube by 0.06 % at 16 mm, as much as the changes in question. For the outer stress of the pressure tube the scatter is only 0.10 % and does not explain changes of 0.38 and 0.55 %;
that cause is not known. The scatter of the heated tube and of the conductor was not measured.
Compare three meshes before you trust a digit, not two. No change of the software follows, and the verdict stays.

## Notes

- **`necked_conductor`:** the hottest point depends on the voltage and the material alone, not on the shape, if current and heat enter and leave through the same ends. That is what makes it a test of the coupling. Put in ρ = ρ₀(1 + 0.0039 θ)
  and λ = 390 W/(m K). The shipped neck is half as wide as the bar; for the other row change `ymin` and `ymax` of the neck to −1 and 1. The shipped mesh warns of its source (`W-SOURCE-RESOLUTION`).
- **`heated_tube`:** the tube is short, 16 mm, and its wall conducts heat along itself. The finite volumes give Nu = 4.316 for it and 4.361 for a tube of 64 mm, so the document is 0.2 % off what it should give.
  They also give 418.3 and −196.7 psi; the document is 3.3 % above the first and 2.7 % short of the second. The fit reaches to 4 mm from the free end, which the finite volumes leave out. In a tube held at two temperatures,
  the outer stress is 1 % larger when the fit lies 2 mm lower.
- **The inner stress of the heated tube is too high on every mesh.** Each element has one stress, and the temperature is steepest at the bore. The exact displacements and temperatures, put on the nodes of a tube with this bore, read
  too high in the same way, and the excess falls with the element size. Use small elements at a heated bore, and expect several per cent at 0.25 of its radius.
- **Reading a stress:** a fit of the solution's own shape to the elements far from the ends, weighted with their volume: {1, r²} for the rod, {1, ln r, 1/r²} for the heated tube, {1, 1/r²} for the pressure tube. The value of a
  single element at the surface is less exact.
- **Material of the tubes:** modulus, expansion and Poisson's ratio are those of VM32 and VM25. The conductivity of VM32 does not enter its stress; the document has 1 W/(m K), which keeps the heat flux even.
- **`water_cooled_conductor`:** the current has no published value. The water enters at 300 K beside a warm wall, which the document warns of (`W-INLET-TEMPERATURE`); the finite volumes are least certain there too.
- On their coarse meshes the two documents with flowing water also warn of the mesh, of the energy balance and of the temperature range of the water, whose properties are constants here.

**Not in the collection:** the thermal actuator of VM223 needs a conductivity and a film coefficient that follow tables over the temperature, and the measured polysilicon microbridge of Chiao and Lin (2000) needs shape
factors for its loss through the air and buckling. A document cannot state either one yet.

Only sources that we read are named. Where one quotes another, we read only the one that quotes. No figure, text or input file is copied. `tests/simcase/test_coupled_problems.py` runs the documents as shipped and holds the finite-volume solutions.
