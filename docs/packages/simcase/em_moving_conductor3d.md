# 3D steady moving conductors (`em.moving_conductor3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/em_moving_conductor3d.md)

[Documentation home](../../README.md)

`em.moving_conductor3d` solves the steady motion of conductors through a static magnetic field on one `3d`
component: a plate moving under a DC coil (an eddy-current brake), a body of revolution spinning in a uniform field.
The sources are at rest and the conductor carries J = σ(E + v × B). It calls
[`galerkin.eddy_current3d`](../galerkin/eddy_current_3d.md#moving-conductors) at `angular_frequency=0` with
`motion=`, on lowest-order Nédélec tetrahedra. The geometry, mesh routes, boundary names, materials, coils and flux
walls are those of [`em.eddy_current3d`](em_magnetic3d.md). Studio's 3D view opens and runs a document written as a file
([Studio: moving conductors](studio_3d.md#moving-conductors)); it edits none of its keys.

```python
from simcase import Document, run

brake = run(Document.load("examples/simcase/moving_conductor3d_plate_under_coil.json"))
brake.lorentz_force               # (entries, 3) N: int J x B on each moving body
brake.body_loss                   # (entries,) W; equal to -F . v
brake.summary()["motion"]         # the engine's Peclet number, flux-wall exits, skin cells, walls' image
spin = run(Document.load("examples/simcase/moving_conductor3d_rotating_sphere.json"))
spin.lorentz_torque               # (entries, 3) N m about the axis point
spin.current_density              # (T, 3) A/m^2, sigma (E + v x B) at the tetrahedra
```

[`moving_conductor3d_plate_under_coil.json`](../../../examples/simcase/moving_conductor3d_plate_under_coil.json) is a
10 mm aluminium plate (σ = 1e6 S/m) moving at 8 m/s along x under a 100-turn solenoid carrying 1 A (radii 6–14 mm,
5–15 mm above the plate), v/w = 0.05 with w = 2/(μ0σd); the plate runs through the x faces, which stay natural.
[`moving_conductor3d_rotating_sphere.json`](../../../examples/simcase/moving_conductor3d_rotating_sphere.json) is a
copper sphere (a = 100 mm) rotating about z at 0.686 rad/s in a uniform 1 mT field along x, a/δ = 0.5 with
δ = √(2/(μ0σΩ)), inside flux walls 3a from its centre; the ball and the air beside it have 17 mm elements, the
air farther out 40 mm. The sphere needs `meshloom`, the 3D mesher that `pip install "openphysics[cad]"`
adds ([which shapes need it](../../capabilities.md#3d-shapes-that-need-meshloom)); the plate's `layers` component
does not.
[`moving_conductor3d_falling_magnet.json`](../../../examples/simcase/moving_conductor3d_falling_magnet.json) is a
magnet falling through a copper pipe, seen from the magnet; it also needs `meshloom`, and its validation is
[below](#a-magnet-falling-through-a-copper-pipe).

## Keys

| Key | Meaning |
|---|---|
| `physics.<n>.motion` | `{name: entry}`, 1 to 8 entries. An entry is `{"region": r, "translation": {"velocity": [vx, vy, vz]}}` or `{"region": r, "rotation": {"axis_point": [x, y, z], "axis_direction": [dx, dy, dz], "angular_velocity": w}}` (a length; a direction, scaled to unit length; rad/s or deg/s, right-handed about the direction). Each names one conducting region, once. On the `layers` route the regions are the materials, so two layers of one material are one region; `region` may also name a layer, which moves that layer alone (a name that is both a layer and a material is refused). A region of several separate bodies, all moved with one motion, carries `W-MOVING-BODIES` at the entry's `region` with the count |
| `physics.<n>.coils` | stranded solenoids `{name: coil}` with the keys of [`em.eddy_current3d`'s coils](em_magnetic3d.md#keys) and a constant `"current"` (A) of either sign, its sign the winding's direction (side by side, two coils of opposite current brake harder than two of one direction: 1.007e-4 N against 6.59e-5 N on a 4 mm copper plate. Coaxial, one above the plate and one below, opposite currents nearly cancel: 2.46e-5 N against 3.61e-4 N); zero is refused; all of them are one excitation |
| `physics.<n>.applied_flux_density` | a uniform field `[Bx, By, Bz]` (T) imposed on the flux walls as n × A with A = ½ B × (x − c), c the centre of the mesh's bounding box; needs `flux_walls`; every other exterior face must be normal to the field (below) |
| `physics.<n>.flux_walls` | boundary names where n × A is given (0, or the applied field's), each named once. Every other outer face is natural (n × H = 0) |
| `physics.<n>.accept_peclet` | `false` (default) or `true`: run although an element magnetic Péclet number exceeds 1 |
| `physics.<n>.accept` | `{code: reason}`: acknowledges the run's `W-MOVING-*` and `W-COIL-RESOLUTION` warnings, so that `run --strict` passes them |
| `materials.<m>.electrical_conductivity` | S/m, ≥ 0, a constant; absent: 0 S/m. A moving region must conduct; a coil's region does not |
| `materials.<m>.relative_permeability` | real, > 0; absent: 1 |
| `study` | absent, or `{"type": "single"}`: one steady solve |
| `mesh.element_size` | required. A sphere alone in the background and the `layers` route take one size for the whole component; beside another feature the air's features and the background can have their own `element_size`, as in the rotating-sphere example |
| `mesh.cylinder_rings` | `"staggered"` (the default, also accepted by name) or `"aligned"`. It applies to z-axis cylinders. With `"aligned"`, each cylinder side is sampled with meshloom's `aligned_rings`: every side triangle is parallel to the axis, so a pipe or rod can translate along its axis. The tetrahedra near the side are less well shaped ([meshloom](../meshloom/overview.md)): when meshloom leaves tetrahedra with a smallest dihedral angle below 15°, the run carries `W-MESH-SLIVERS` at this key with their count (a rod of r 30 mm at 7 mm cells: 8 of 72,823), and the summary's `mesh` gives `slivers`. Never switched on for the document: adding a motion does not change the mesh. Refused when the component has no cylinder |

Give `coils` or `applied_flux_density`, not both: the engine returns the force, torque and loss per excitation, each
quadratic in its own field, so those of two excitations do not add.

Refused by name: `frequency` (time-harmonic motion is not in this kind), `conductors` (no voltage-driven conductors at
steady state), `bh_model` and `remanent_flux_density` (linear materials; the engine has no magnet input, see
[Limitations](#limitations)), `element_order`, `prescribed_temperature`, a coil's `voltage` or waveform, and a
conductivity or permeability on the physics entry. Refused by value before meshing: no motion entry or more than 8;
an entry with both or neither of `translation` and `rotation`; a zero axis direction; two entries moving one region; a
region that does not conduct; no source, or both; `applied_flux_density` without `flux_walls`; a flux wall named
twice; a study other than `single`. After meshing, before the solve: tetrahedra in a region the document does not
name (with their count and region ids; never a silent zero conductivity); with `applied_flux_density`, an exterior
face that is not a flux wall and is at an angle to the field (|n̂ × B̂| > 1e-6), at `flux_walls`, with the count and the
normals: a natural face holds n × H = 0, which a uniform field meets only where it is normal to the face, so the field
would not be the one written (with the plate's x faces natural, B = 1 T ẑ gave 0.49 T at rest; this is the same as
solving at rest, as the solution is unique); and the engine's refusals, at the motion
entry's path in the engine's words: a shape that changes under the motion (a translating body without a constant
cross-section along v that does not run through the domain boundary; a rotating body that is not of revolution about
its axis), a sliding contact (a moving body sharing a face, an edge or a node with another conductor or another
motion entry), and an element Péclet number above 1 without `accept_peclet` (at `accept_peclet`).

### Rules for μr ≠ 1 and for rotating bodies

- **A moving body with μr ≠ 1 is accepted.** Its force and torque are the Lorentz part ∫ J × B only, without the
  force on the magnetisation; every such run carries `W-MOVING-LORENTZ-ONLY` at the motion entry. When flux walls are
  close, χ(ρ/d)² > 0.03 with χ = (μr − 1)/(μr + 2), ρ the body's half-extent and d the distance from its centre to the
  nearest flux-wall node, the run also carries `W-MOVING-WALL-IMAGE` at `flux_walls`. The engine validates μr ≠ 1 in
  a narrow range only: μr up to 50, a rotating sphere, a concentric spherical flux wall
  ([engine limits](../galerkin/eddy_current_3d.md#limits)). μr enters the Péclet number, so a permeable body needs a
  finer mesh than a non-magnetic one at the same speed.
- **A rotating body** is accepted where the engine's shape check holds: a body of revolution about the given axis,
  within a faceting tolerance, not cut by the domain boundary. The check is a tolerance, not a proof of symmetry: an
  axis offset of 0.15 of the radius passed on a coarse mesh with the loss 8–14 % off. A coarse mesh of a curved body
  can fail it (the example's sphere is refused at a 60 mm element size and accepted at 40 mm). Its faceted side may
  lie on a flux wall without a warning.
- **A translating body** runs through the domain boundary with a constant cross-section along v. Where it leaves the
  domain through a flux wall the run carries `W-MOVING-FLUX-WALL-EXIT` with the face count: leave those faces
  natural. With `applied_flux_density` a natural exit face must be normal to the field (else the document is
  refused, above): keep the walls and read the result with the warning, or drive the field with coils.
- **A cylinder translating along its axis.** With the default rings, the side triangles of a cylinder slant against the axis
  (|v̂ · n| from 0.02 to 0.06 on the sides measured), and the engine refuses the motion.
  - When the face it names lies on a cylinder's side, the refusal names that cylinder and `mesh.cylinder_rings:
    "aligned"`.
  - A copper pipe (r 30–40 mm, 10 mm cells) translating along z is refused by default, and is accepted with the key.
- **A plate that reaches the flux walls in a uniform field is short-circuited by them.** Its drag is σ v B² V, as for
  an infinite plate. A 4 mm copper plate filling a 60 mm box, at 10 mT and 0.01 m/s, gave 8.352e-4 N, equal to
  σ v B² V.
- A skin layer of fewer than two cells carries `W-MOVING-SKIN-CELLS` at `mesh.element_size`; an accepted Péclet
  number above 1 carries `W-MOVING-PECLET` at `accept_peclet`.
- **Elements through a moving body.** Fewer than two elements through its thinnest axis carry `W-MOVING-THIN` at
  the motion entry, with the count (below).
  - For a document driven by `applied_flux_density` alone (no coils) it also fires when the potential's estimate
    says the loss is more than 5 % too high (below). The summary's motion entry then gives `potential_error`: the
    loss it removes and its `relative_excess`.
  - n = t / l: t is the body's smallest bounding-box extent, and l the median extent of its tetrahedra along that
    axis. n counts the elements through the thickness in the mesh, not the layers the document writes: on the
    `layers` route a layer thicker than the element size is already split (a 4 mm layer at 2.5 mm has two elements
    through it).
- Boundary faces that lie on other boundary faces without sharing their nodes (two bodies meshed with their own
  nodes on a common face, which the engine sees as a gap with n × H = 0) carry `W-MOVING-COINCIDENT-FACES` at the
  physics entry, with the engine's count, regions and box.
- `run --strict` ends with exit code 3 when the run raised any of these warnings unacknowledged (the results are
  written), as for every kind ([diagnostics](document_format.md#diagnostics)). Acknowledge one with
  `physics.<n>.accept: {"W-MOVING-FLUX-WALL-EXIT": "<reason>"}`. `accept_peclet` stays the switch that lets a solve
  above Péclet 1 run; its `W-MOVING-PECLET` is acknowledged with `accept` like the others.
- Each engine warning maps to its code by its first words. A warning in other words becomes `W-MOVING-ENGINE` at the
  physics entry, with the engine's text; the result is kept.

## Results

`em.moving_conductor3d-result-v1`, layout `em-moving-conductor3d-p1-tet-v1`, saved as `summary.json`, `fields.npz`,
`model.json` and `log.txt`.

| Array | Shape | Unit | |
|---|---|---|---|
| `node_coordinates`, `tetrahedra`, `tetrahedron_regions` | (N, 3), (T, 4), (T,) | m | the mesh |
| `relative_permeability`, `electrical_conductivity` | (T,) | 1, S/m | |
| `magnetic_flux_density`, `magnetic_field` | (T, 3) | T, A/m | per tetrahedron; H = B/(μ0 μr) |
| `current_density` | (T, 3) | A/m² | σ(E + v × B) at the centroids (stranded coil currents not included) |
| `velocity` | (T, 3) | m/s | at the centroids, 0 at rest |
| `joule_power_density` | (T,) | W/m³ | \|J\|²/σ at the centroids |
| `magnetic_peclet_number` | (T,) | 1 | μσ\|v\|h/2, h the tetrahedron's extent along its fastest vertex's velocity |

The summary gives per motion entry its region and motion, `lorentz_force` (N), `lorentz_torque` (N m, about the axis
point, or the origin for a translation), `lorentz_note` ("J × B; not the total force when μr ≠ 1") and `loss` (W);
the loss in all conductors; and a `motion` block that holds the engine's `motion_info` unchanged: `peclet_max`,
`peclet_above_one`, `peclet_accepted`, `interface_flux`, `formulation`, `flux_wall_exits`, `skin_cells` and
`wall_image`. These are written whether or not a warning fired, with `warnings` (the codes). The run's lines and
`log.txt` print the force and torque as "Lorentz force (J × B; not the total force when μr ≠ 1)" on every run.

**The lift is low on every case measured, with or without a warning.** The force component normal to a moving
plate (the lift of `lorentz_force`) came out 13 to 22 % below the exact slab on the plate under the coil with 5 mm
cells: −13.3 % at 8 m/s (Péclet 0.025, 11.8 skin cells), −21.9 % at 8 m/s with σ = 4 MS/m (Péclet 0.10, 5.9 cells),
−21.4 % at 120 m/s and −18.1 % at 223 m/s. Nothing warns about it. The drag was within 5 % at low speed. Do not read
the lift at the run's accuracy. A registered study (the gap meshed in 1, 2 and 4 layers; the walls three times
farther; the plate twice as wide) found no rule: on structured 5 mm meshes at 8 m/s the lift came out with the wrong
sign whatever was changed, where it is only 3 % of the drag, while the drag was within 1 %. The summary's
`normal_force_note` and a line of the log say so on every run with a translation. After the study (*post hoc*), with
the diagonals mirrored or alternated, the lift stayed wrong-signed (−217 %, −215 %) and the drag moved by up to 7 %,
so it is not a bias that the mirror reverses. Only the meshes this kind builds (meshine.extrude) gave a lift of the
right sign; prefer them to a structured mesh of your own.
The centroid fields are coarse in a thin skin layer: on the sphere's L0 mesh ∫\|J\|²/σ from them is 6.9 % below the
engine's loss, which integrates J exactly (four points per tetrahedron).

## Validation

`tests/simcase/test_em_moving_conductor3d.py` holds the checks registered before the implementation (2026-12-23)
that were met. The gates were blind (no probe). Meshes: the sphere at 40, 28.3 and 20 mm (19,095, 50,710 and 136,325
tetrahedra), the plate at 5, 3.54 and 2.5 mm (39,936, 129,024 and 319,488). Measured on Linux, one thread:

| Check | Case | Gate | Measured | Verdict |
|---|---|---|---|---|
| K1 | each example against the galerkin call made by the test (its own winding field, wall potential, walls and motion), and on the read-back mesh | SHA-256 equal | equal | met |
| K2 | the loss against −F · v (plate) and −T · Ω (sphere) | ≤ 1e-10 | 2.9e-15, 8.4e-16 | met |
| K3 | at rest: the plate against `em.magnetostatics3d` on the same mesh; the sphere against the uniform 1 mT | B ≤ 1e-10 | 4.0e-14, 2.4e-13 | met |
| K4 | the sphere's loss against twice the closed-form loss of a sphere in a linear AC field at ω = Ω (a rotating field is two linear ones in quadrature) | ≤ 2e-2 on L2, decreasing | −0.61, −1.18, −0.12 % | value met; **registered, not met: not decreasing** |
| K5 | the plate's drag against the moving-slab solution (an infinite slab; the winding as 16 × 16 loops) | ≤ 5e-2 on L2, decreasing | +4.56, −2.29 %; L2 not run | **registered, not met** (L2 needs more memory than the 15 GiB the run had) |
| K5t | the plate's drag with the plate length and the box both 1.5 times larger, on L1 | ≤ 1e-2 | not run on L1 (out of memory); after the results, on L0: +0.65 % | **registered, not met** (not run) |
| K6 | the warnings and the `motion` block: (a) Pe ≈ 1.3 with `accept_peclet`, (b) flux walls on the exit faces, (c) the sphere with μr 50 and walls at 2a, (d) a skin layer under two cells, and the examples | the registered codes exactly; every `motion` number equal to the engine's; (a) without `accept_peclet` refused | (b), (d) and the refusal as registered; numbers equal; (a) also carries W-MOVING-SKIN-CELLS (1.67 cells); (c) is refused (Pe 7.8); the examples carried none when judged, and since W-MOVING-RESOLUTION (added later) the sphere example carries it once, acknowledged (3.8 skin cells at 40 mm) | **registered, not met** for (a) and (c); the examples part **registered, not met by the letter**: one acknowledged warning |
| K7 | each example in m instead of mm, the rotation in deg/s | ≤ 1e-10 | 0 | met |
| K8 | refusals: 16 by value or name; the engine's: a slab rotating, a plate on a conductor at rest (a shared face) | code and path | all those run | met for those run; **registered, not met**: a half cylinder cut by the boundary and a contact along an edge alone were not built (the document routes do not make them; the engine's own tests refuse both) |
| K9 | `explain`, `fix`, the saved files, the Lorentz names and line | met | met | met |
| K11 | a flux wall named twice; two names of one face; overlapping motions; tetrahedra of an unnamed region; unnamed boundary faces | refused, the union once, refused, refused, natural | as registered | met |
| K12 | an engine warning of unknown words | one `W-MOVING-ENGINE` with the text, the arrays unchanged | as registered | met |

K4 at a/δ = 0.5: the error is not monotone (−0.61, −1.18, then −0.12 %), although the finest is 0.12 %; the cause
was not examined. K5's error also changes sign from L0 to L1. In K6, (a)'s speed
of 400 m/s thins the motional layer below two cells as well, and (c) was registered without noting that μr enters
the Péclet number: at μr = 50 the sphere's Péclet number is 7.8 on L0. Run with `accept_peclet` after the results,
(c) carries `W-MOVING-PECLET`, `W-MOVING-WALL-IMAGE` (0.23), `W-MOVING-SKIN-CELLS` and `W-MOVING-LORENTZ-ONLY`.

Seven faults were injected into the kind (K10):

| Injection | Registered gate | Result |
|---|---|---|
| J1 the axis point not converted from mm | K4 off by ≥ 10 % | **registered, not met: not detected**; the example's axis point is the origin |
| J2 an angular velocity in deg/s passed as rad/s | K4 and K7 fail | detected by K7 (the deg/s document is refused, Pe 9.3); K4's document is in rad/s |
| J3 the `motion` block dropped from the summary | K6 fails | detected |
| J4 `accept_peclet` defaulting to true | K6 (a)'s refusal fails | detected |
| J5 the velocity taken as zero in `current_density` | its loss off K2's by ≥ 10 % | detected (−18 %, against −6.9 % without the fault) |
| J6 a flux wall named twice kept | K11 fails | detected |
| J7 tetrahedra of an unnamed region given σ = 0 | K11 fails | detected |

The new tests run in 57 s by default (one thread); three that repeat a mesh are marked slow.

### A magnet falling through a copper pipe

[`moving_conductor3d_falling_magnet.json`](../../../examples/simcase/moving_conductor3d_falling_magnet.json) is the
classroom demonstration of Lenz's law, as measured by Y. Levin, F. L. da Silveira and F. B. Rizzato
(*Am. J. Phys.* 74, 815 (2006), DOI 10.1119/1.2203645): an NdFeB magnet (r = d = 6.35 mm, 6 g; n = 1, 2 or 3 stuck
together) falls through a copper pipe (inner radius 7.85 mm, wall 1.9 mm, 1.7 m long, 1.75e-8 Ω m) at 7.4, 6.4 and
7.2 cm/s. At that terminal speed the drag equals the weight, so the predicted speed is v_pred = v · n m g / F(v).

- **The model.** In the magnet's frame the pipe translates along its axis at the measured speed. This kind takes no
  permanent magnet, so the magnet is a solenoid of the same moment: a winding from 0.9 to 1.1 r carrying the N I of
  a uniformly magnetized cylinder with the measured face field (393, 501 and 516 mT). The box is ±16 mm across and
  ±45 mm along, all faces natural, with `mesh.cylinder_rings: aligned`, 1.6 mm cells in the pipe and 0.8 mm in the
  winding: 171,407 tetrahedra and 203,295 edges for n = 1.
- **The cost.** One solve takes about 50 s and 2.8 GB (Linux, one thread); until 2027-01-02 it took 7 to 13 minutes and 8.7 to 10.9 GB. Its mesh is above Studio's 170,000-edge
  bound, so it runs from Python or the command line only. A mesh with the pipe at 1.13 mm did not fit in 15 GB then, and has not been run since.
- **The fall in time.** The kind solves steady motion only.
  [`moving_conductor3d_falling_magnet_fall.py`](../../../examples/simcase/moving_conductor3d_falling_magnet_fall.py)
  integrates n m z'' = n m g − F(z') from rest to the pipe's end, with F the kind's drag at 0.25, 0.5, 1 and 2 times
  the measured speed. That holds while the wall's L/R time, 0.54 ms, is short against the 6–7 ms in which the speed
  settles.

**The drag is 3–7 % above a closed form, and the measured speeds are missed by 21, 14 and 6 %. The documents gave
no warning in any of these runs.** Most of the speed's miss is the uniformly magnetized model itself (its own closed
form misses by 19, 10 and −1 %). Most of the drag's excess comes from the box's side faces, 6 mm outside the pipe.
The checks were registered before the runs:

| n | \|F_z\| at v (N) | v_pred (cm/s) | measured | M3: v_pred − v (gate 15 %) | F/v (N s/m) | closed form | M8: kind − closed form (gate 5 %) |
|---|---|---|---|---|---|---|---|
| 1 | 0.074926 | 5.813 | 7.4 | **−21.4 %** | 1.01252 | 0.97895 | +3.4 % |
| 2 | 0.137514 | 5.479 | 6.4 | −14.4 % | 2.14866 | 2.04039 | **+5.3 %** |
| 3 | 0.187311 | 6.788 | 7.2 | −5.7 % | 2.60154 | 2.43097 | **+7.0 %** |

| Check | Gate | Measured | Verdict |
|---|---|---|---|
| M1: the field in the pipe wall, by face flux, against the uniformly magnetized cylinder's closed form (n = 1, at rest) | ≤ 3e-2 | 3.97 % (r faces), 7.79 % (z faces) | **registered, not met** |
| M2: the drag on three meshes, decreasing, the last two within 2e-2 | as stated | 0.0743102 N (2.26 mm in the pipe), 0.0749263 N (1.6 mm), +0.83 %; 1.13 mm did not fit in memory | **registered, not decidable** |
| M3: v_pred against the measured speed, n = 1, 2, 3 | each ≤ 15 % | −21.4, −14.4, −5.7 % | **registered, not met** (n = 1) |
| M4: against the paper's own model | reported | −20.4, −5.5, −1.6 % | reported |
| M5: F(2v)/F(v) − 2 | ≤ 1e-3 | −7.2e-5 | met |
| M6: v_pred(2)/v_pred(1) against the measured 0.865 | ≤ 10 % | 0.942, +9.0 % | met, through an error (below) |
| M7: the integrated fall with the linear drag F(v)/v, against the exact solution | ≤ 1e-6 | 1e-10 | met |
| M8: F/v against the closed form σ∫B_r² dV over the wall (the free magnet) | each ≤ 5 % | +3.4, +5.3, +7.0 % | **registered, not met** (n = 2, 3) |

The predicted fall times (reported, not judged) are 29.25, 31.03 and 25.05 s against the measured 22.9, 26.7 and
23.7 s.

- **What the met checks show.** Little about the kind. M5 is linearity at a Péclet number of 0.006, which the
  equations have almost by construction. M7 judges the time integration, not the drag. M6 is met only through the
  box's error: the free magnet's closed form gives v(2)/v(1) = 0.9596, +10.9 %, outside the gate. It is not support
  for the model or the kind.
- **Where the drag's excess comes from (*post hoc*, an estimate without a mesh).** The field of the magnet and of the
  winding inside a round cylinder with H_t = 0 at R = 17.26 mm (the ±16 mm square's conformal radius, so
  approximate), against the free magnet: the winding alone adds +1.4, +0.75 and +0.55 % of drag; the winding with the
  natural sides +5.3, +6.7 and +8.2 %. That gives the growth with n. The remainder, −1.2 to −1.9 %, is about the size
  of a mesh error. The same estimate puts M1's z-face miss mostly on the box too (8.6 % off, against 7.8 %
  measured).
- **Where the speed's miss comes from (*post hoc*).** The closed form alone gives n m g/(F/v) = 6.01, 5.77 and
  7.26 cm/s, −18.8, −9.9 and +0.9 % against the measurement. The magnetization is taken from one probe reading on the
  face, and the copper's conductivity is nominal. With a 0.5 mm probe offset the predicted speed moves by −14 to
  −15 %; with 90–100 % IACS copper, by −1.5 to +9.5 %.

`tests/simcase/test_em_moving_conductor3d_falling_magnet.py` recomputes M5 and M7 from the stored drags
(`tests/simcase/moving_conductor3d_falling_magnet_record.json`). M7 has a control: an exact solution with the drag
1e-5 off must break its gate. The tests also check the fall times with the fall script, that the page's M6 ratio is
the record's, and that the example validates and meshes to the recorded 203,295 edges. Together they take about
17 s. They solve nothing: run the example from the command line for that (about 50 s, 2.8 GB).

## Limitations

- **Iron past saturation.** A body of a constant `relative_permeability` of 100 or more that is above 2 T in 1 % or more of its volume gets `W-SATURATION` ([what the limit rests on](em_magnetostatics2d.md#iron-past-saturation)).
  This kind takes no B-H curve: the warning says how to [find a constant](em_magnetic3d.md#b-h-curves) that suits the field.
- Steady motion only: no time-harmonic or transient motion; DC coils or a uniform applied field, one at a time; no
  voltage-driven conductors.
- Linear materials; no saturable iron. No permanent-magnet input: a magnet is its equivalent current curl M, which
  this kind does not build (the engine takes it as a stranded coil with σ = 0 in its region).
- A moving conductor with μr ≠ 1 is validated by the engine in a narrow range only (μr up to 50, a rotating sphere, a
  concentric spherical flux wall); its force and torque are the Lorentz part only.
- No sliding contact: a moving body is separated from every other conductor by air.
- One element size for the component on the `layers` route and for a sphere alone in the background; the direct solve's memory limits the mesh
  (the plate's 319,488-tetrahedron mesh did not fit in 15 GiB).
- **Fast motion.** Above a largest element Péclet number of 0.25, or below 4 cells across the motional skin layer,
  a run carries `W-MOVING-RESOLUTION` at `mesh.element_size`. On the plate under the coil (5 mm) the drag was +10.8 %
  at Péclet 0.38 (120 m/s) and +21.5 % at 0.70 (223 m/s, 2.24 skin cells), against +4.6 % at 0.025 (8 m/s). The
  warning is a threshold, not a bound: at σ = 4 MS/m and 8 m/s (Péclet 0.10, 5.9 cells) the drag was +5.0 % without
  it. The rotating sphere has 3.8 skin cells at 40 mm throughout and carries it; its loss is
  0.61 % from the closed form on that mesh, and 0.14 % on the example's own.
- **Too few elements through a conductor.** The drag grows as the elements through a plate get fewer.
  - On a 4 mm copper plate under a coil, with 5 mm cells in the plane, it was +12.2 % with one element through, +3.6 %
    with two and +1.7 % with three, against the mesh-converged value. At 1 m/s it was +12.9 %, +3.7 % and +1.7 %.
  - Fewer than two elements carry `W-MOVING-THIN`. The limit is a count, not a bound, and was checked on six other
    cases.
  - **A body that spins in a field across its axis errs far more.** v × B then points through a disc, and the
    potential of the charge that cancels it is bilinear, which linear elements cannot follow inside the thickness.
    With one element through its thickness the loss can be up to about three to four times the right one, and it
    depends on the cell width too. A copper disc 10 mm thick (r 60 mm) spinning slowly in 1 mT across its axis had
    its loss +285 % with one element through, +74 % with two and +31 % with three, against an exact series of the
    slow limit; it needs about 8 elements through to be within 5 %. A cylinder of r 60 mm and 60 mm long with 15 mm
    cells (about 4.5 elements) was +15 %. `W-MOVING-THIN` quotes these numbers for such a body.
  - **The potential's estimate.** For a body in `applied_flux_density` alone, after the solve, a quadratic potential
    on the body alone is fitted to the discrete current. The exact current is orthogonal to every such gradient,
    so the loss it removes, G, is error, and γ = G / (P − G) is the relative excess of the loss P. The warning fires
    where γ > 5 %, and gives γ and the loss without that part.
    - Against the exact series on spinning discs, a ring and cylinders (n from 1 to 4.9), γ was within 3 % of the
      true error, for example 0.196 against +19.5 % and 0.123 against +12.3 %. Every held-out run above 6 % warned,
      and none at or below 4 % warned from γ.
    - It holds the potential's part of the error only, not the error of the field per element or of a faceted
      surface, so a small γ does not mean a small error. The 5 % is a choice.
    - Under coils it is not used: there it was about half the true error. The count rule alone then is silent from
      two elements on, where a 10 mm plate under a coil was +16.3 % with two and +8.2 % with three.
    - It is for the shape that is meshed: flat faces make a coarse round body smaller, so the estimate without the
      potential's error can lie below a round body's loss.
  - **Ties.** The count n is rounded to two decimals before it is compared with 2: a mesh made for two elements
    through (1.995 to 2.004 by the median) does not warn.
  - **The cure costs memory.** About 6 elements through a 10 mm disc of r 60 mm (1.67 mm cells) did not fit in
    15 GB.
  - **The rotating-sphere example** carries this warning, acknowledged. Its −0.61 % from the closed-form round sphere
    is two errors that cancel. Against the same faceted sphere meshed finer its loss is +6.4 % (γ 9.9 %). The faceted
    sphere's smaller volume makes up the rest: −6.6 % from the round one.
  - **The count misses thick plates.** A 10 mm copper plate with 5 mm cells (two elements through) was +16.3 %
    without the warning, and +8.2 % with three: elements as thick as the coil–plate gap are too coarse, whatever
    their count.
  - **It also warns where the error is small.** A 2 mm aluminium plate with one element was +3.8 %. On the meshloom
    route, a size of half the thickness gives a count of 1.987 to 1.998 by the median; it warned at +0.5 % to +3.5 % until the count was rounded (below), and now warns from 1.994 down.
  - **Other kinds.** With one element through a thin conductor, none of these warns, and how much their answers
    change was not measured:

    | Kind | Warns with one element through a 4 mm plate (a 3 mm one in 2D) |
    |---|---|
    | `em.moving_conductor3d` | `W-MOVING-THIN` |
    | `em.eddy_current3d` (300 Hz) | no |
    | `em.transient_eddy3d` | no |
    | `em.induction_heating3d` (300 Hz) | no |
    | `em.transient_eddy2d` | no |
- **An applied field along the spin axis gives a false loss.** It drives no current in a body of revolution, because
  v × B is then a gradient that the charges cancel, but the piecewise-linear potential cannot follow that gradient, which
  grows with the distance from the axis. The example's sphere in such a field loses 2.4e-5 W on the 40 mm mesh and
  1.3e-5 W on the 28.3 mm one, 22 % and 11 % of its 1.13e-4 W in a transverse field of the same strength, falling about
  as h². The false loss grows as the square of the axial field, and the torque about the axis with it. A run computes it
  from the mesh and the axial field that it solved in the body (up to three times the applied one in a sphere of high
  permeability), and where it is more than 5 % of the rest of the body's loss carries `W-MOVING-AXIAL-FIELD` at
  `physics.<n>.motion.<entry>`. Leave the axial part out of `applied_flux_density`: it changes neither the loss nor the
  torque about the axis. Only a uniform applied field is judged; the axial part of a coil's field is not.
- **Forces, torques and losses are those of the meshed bodies.** A model of half a body cut on a symmetry plane
  reports the half's force, torque and loss (the output says so); double them yourself, and only when the field and
  the motion are symmetric about that plane.
- **Close side faces add drag, without a warning.** A natural face is n × H = 0, which pulls the field's lines out
  to it. In the falling magnet, side faces 6 mm outside the pipe give an estimated +4 to +8 % of drag
  ([above](#a-magnet-falling-through-a-copper-pipe)). Put the box's faces several body sizes away, with coarse air.
- Studio runs this kind on at most 170,000 edges and edits none of its keys ([Studio](studio_3d.md#moving-conductors)).
