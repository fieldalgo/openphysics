# Published problems as documents

**English** | [한국어](../../locales/ko/pages/packages/simcase/verification_documents.md)

[Documentation home](../../README.md)

Each document below states a problem with a published answer. Run it, compare, and change it into your own model. The
[verification collection](../galerkin/verification_collection.md) has more such problems as Python scripts.

```sh
simcase run examples/simcase/verification_slot_conductor.json -o slot            # one document
python examples/simcase/verification_documents.py slot_conductor                 # run it and print it beside the published values
python examples/simcase/verification_documents.py slot_conductor --fine          # the same on the fine mesh of this page
```

Without a name the script runs all of them, which takes about four minutes as shipped and twenty with `--fine`. A document is shipped
with a coarse mesh; `--fine` changes the mesh and nothing else.

## Results

The bounds were fixed before the first run of the documents, on the fine meshes. **The seven marked † were not blind:** the same solvers had
answered these problems before, called from Python, and we knew the results when we set the bounds. Differences are from the published value.

| Document (`verification_….json`) | Type | Compared with | Published | Fine mesh | Difference | Bound |
|---|---|---|---|---|---|---|
| `surface_crack_semi_ellipse`, a/c = a/t = 0.6 | `mechanics.crack3d` | finite elements of Newman and Raju, NASA TP-1578 (1979), table I | F = 1.142, 1.182, 1.218, 1.230 | 1.128, 1.162, 1.199, 1.213 | −1.7 % at most | 3 % |
| `surface_crack_half_circle`, a/c = 1, a/t = 0.4 | `mechanics.crack3d` | the same | F = 1.157, 1.104, 1.075, 1.062 | 1.160, 1.110, 1.088, 1.083 | +2.0 % at most | 3 % |
| `peeled_beam` † | `mechanics.cohesive3d` | Code_Aster V6.04.199, models E and F, **another program** | 6.891, 6.789, 5.834, 5.758, 5.065, 4.933 N | 6.895, 6.752, 5.822, 5.725, 5.063, 5.004 | +1.4 % at most | 4 %, last two 5 % |
| `rotating_blade_flapwise` † | `mechanics.rotating_modes3d` | Lindberg (1986), quoted by the Abaqus Benchmarks Guide 2016, 1.4.7 | 23.68, 41.74, 72.10, 104.27 Hz | 23.84, 41.85, 72.08, 103.87 | +0.7 % at most | 2 % |
| `rotating_blade_edgewise` † | `mechanics.rotating_modes3d` | the same | 23.68, 33.42, 51.95, 72.44 Hz | 23.84, 33.56, 51.90, 71.81 | −0.9 % at most | 2 % |
| `tensioned_microbeam`, 100 MPa | `mechanics.prestressed_modes3d` | Ansys values in Batra, Porfiri and Spinello, J. Sound Vib. 309 (2008), table 3, **another program** | 8.300 MHz | 8.369 | +0.8 % | 2 % |
| the same, 0 and −100 MPa | | the same | 7.000, 5.300 MHz | 6.989, 5.215 | −0.2, −1.6 % | 1.5, 3 % |
| `plate_shear_buckling`, a/b = 1.5 | `mechanics.plate_buckling2d` | Stein and Neff, NACA TN 1222 (1947), table 1 | k = 7.07, 7.97 | 7.068, 7.952 | −0.02, −0.2 % | 1 % |
| the same, a/b = 2.5 | | the same | k = 6.06, 6.29 | 6.032, 6.253 | −0.5, −0.6 % | 1 % |
| `long_cylinder_buckling` † | `mechanics.shell_buckling3d` | Timoshenko and Gere (1961), quoted by the Abaqus Benchmarks Guide 2016, 1.2.3 | 0.281 GPa | 0.2799 | −0.4 % | 2 % |
| `slot_conductor` | `em.eddy_current2d` | Konrad (1982), quoted by the Ansys Verification Manual, VM185 | 175 + j471 µΩ/m | 175.8 + j471.1 | +0.4, +0.02 % | 1 % |
| `graphite_crucible` | `em.induction_heating_axisymmetric` | Elmer tutorial "Induction heating of a graphite crucible", **another program** | 18.9 W | 18.69 | −1.1 % | 3 % |
| `thermoelectric_generator` † | `thermoelectric.steady3d` | Ansys Coupled-Field Guide, table 2.9, **another program** | 11.07 W, 16.37 A, 1.05 W, 9.49 % | 11.10, 16.39, 1.053, 9.493 | +0.3 % at most | 1 %, power 1.5 % |
| `peltier_pulse` † | `thermoelectric.transient3d` | **measured** by Snyder et al. (2002), as printed in the listing of the same guide | −63, −72, −41 °C; lowest about 1 s after the start | −63.6, −72.6, −41.2 °C; 0.9 s | −0.6, −0.6, −0.2 K | 2, 3, 5 K; 0.5 s |
| `moisture_plate` † | `moisture.transient3d` | Crank (1975), as evaluated by the Ansys Verification Manual, VM150 | 0.17105 kg/m³, share 0.8628 | 0.17083, 0.8619 | −0.1, −0.1 % | 0.5 % |
| `settling_spheres` | `flow.particles3d` | **measured** by Mordant and Pinton (2000), quoted by arXiv:1809.08170, table 3 | Re = 41.17, 362.70, 280.42 | 44.30, 371.7, 285.1 | +7.6, +2.5, +1.7 % | 10, 4, 4 % |
| `ball_lens` | `em.rays3d` | a maker's specification (Hangzhou Shalom EO, 5 mm N-BK7) | focal length 3.67, back focal length 1.17 mm | 3.636, 1.145 | −0.9 %, −0.025 mm | 1 %, 0.037 mm |
| `plate_lens` | `em.charged_particles3d` | Harting and Read (1976), quoted by the help of the CPO programs, stated accuracy 1 % | f = 2.67 D, F = 1.24 D | [see below](#the-electron-lens) | | 3 % |

No document answers [`mechanics.hygrothermal3d`](moisture3d.md): we found no source with numbers for swelling stress. Its diffusion is the solver of
`moisture_plate`.

## The electron lens

Two pairs of plates, D = 10 mm apart with a gap of 0.1 D, hold 100 V and 400 V. Electrons of 100 eV enter parallel to the middle plane.

| Criterion, fixed before the run | Measured, plates to ±1.5 D | Verdict | Plates to ±3 D, *post hoc* |
|---|---|---|---|
| K12-a: focal length within 3 % of 2.67 D | 2.743 D, +2.7 % | met | 2.613 D, −2.1 % |
| K12-b: focus within 3 % of 1.24 D from the middle | 1.393 D, +12.4 % | **registered, not met** | 1.207 D, −2.7 % |

The plates were too short: the lens field between flat plates still reaches their ends at 1.5 D. Our own plane solution, made without this
software, gives 2.836 and 1.434 D for plates that end at 1.5 D and 2.668 and 1.243 D for 3 D. The first pair is what the document should have
found, so its 2.743 D met the bound only because two errors partly cancel. The shipped document has the plates to ±3 D. No change of the software follows.

**Do not read a lens from one ray.** The solved field is constant in each tetrahedron. On the fine mesh, 0.31 mm, the strength of the lens seen by
single rays scatters by about 11 %, and the average of 20 rays still gave between 2.61 and 2.84 D when we changed the starting points and the slab's thickness. The shipped mesh, 0.5 mm, is off
by 5 and 9 %.

## Notes

- **`surface_crack_…`:** F in K = S √(πa/Q) F, with Q = 1 + 1.464 (a/c)^1.65, at 0.25, 0.5, 0.75 and 1 of a right angle from the free surface. The
  authors' own value at the surface is left out: [K has no meaning there](mechanics_crack3d.md#results).
- **`peeled_beam`:** half of the width, forces on an arm at 4.851, 5.008, 6.746, 6.973, 8.928 and 9.126 mm of its opening. The load is spread over the end of the arm, and the
  far end is held as a whole face; the reference loads the edge. The manual states a fracture energy of 0.9 N/mm and the document has 1.8: the
  manual's input gives its half model the full 0.9, so the whole interface has twice that.
- **`tensioned_microbeam`:** half of the width, so the sideways modes are missing. For the other rows replace the traction; for 0 MPa give
  `body_force_density` of zero instead. For a/b = 2.5 of **`plate_shear_buckling`** set `xmax` to 500 mm. Most of
  its −0.5 % lies in the reference, which used ten terms of its series: with many terms the same equations give 6.033 and 6.255.
- **`slot_conductor`:** the iron around the slot is a void, whose border is natural: the field meets it at a right angle.
- **`graphite_crucible`:** the text and the files of the tutorial give different currents and frequencies. We solved the four combinations with our own
  code: only 2.5·10⁵ A/m² at 50 kHz gives 18.9 W, and the document uses it. The coil's length differs too, 8 cm in the text and 12 cm in the
  files; the document has 12 cm. With 8 cm and the same current density the heat would be 10.6 W. The tutorial states no temperature, so only the heat is compared.
- **`peltier_pulse`:** one leg, with half of the copper foil as a layer of the same volume. **The steady −63 °C is not an independent
  comparison:** the guide adjusted the Seebeck coefficient to the measured steady temperature, and the document uses that coefficient. The lowest and the
  highest temperature of the pulse and its time were not fitted.
- **`moisture_plate`:** what is left of the difference comes from the time step, not from the mesh: on the fine mesh it falls from −0.13 to −0.003 % when the step
  falls from 18000 to 4500 s. The share 0.8628 follows from Crank's equation; the manual does not print it.
- **`settling_spheres`:** the difference is that of the drag law of Schiller and Naumann, not of the time steps. We knew it when we set the bounds. We did not read the paper of
  the measurement. The run warns that the added mass is not modelled, which leaves the steady speed as it is.
- **`ball_lens`:** the normals are interpolated from the mesh. The focal distance of such a ball was [measured before](tracing3d.md#validation) at 0.4 to 0.6 % on a
  slightly coarser mesh, and we knew that too. A round tube lens and a plano-convex lens cannot be written: the [curved shapes](geometry_engine3d.md#cylinders-and-spheres-in-builder-shapes-slice-3) of a
  document do not include them.

Where a source quotes another, we read only the one that quotes. No table or figure is copied. `tests/simcase/test_verification_documents.py` runs the documents as shipped with wider
bounds; the two that take longest, `peeled_beam` and `surface_crack_semi_ellipse`, are marked `slow`.
